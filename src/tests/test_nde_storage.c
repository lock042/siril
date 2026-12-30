/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://siril.org
 *
 * Siril is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

/*
 * test_nde_storage — what the edit history stores beside undo, and that both
 * stay right whatever happens to the other one.
 *
 *   nde_storage_*   the first operation on an image (SPD-1, SPD-8)
 *   nde_maskjob_*   making a mask (SPD-3)
 *   nde_maskpin_*   operations through a mask (SPD-4)
 *
 * Suites that end in _cost judge how much is stored, written or allocated; the
 * others judge pixels, masks, places and the history.
 *
 * Expected images are calculated here from the original pixels, step by step
 * (struct model), never by a replay.  That undo, redo and edits must agree
 * with this calculation is NDE.rst: "Ctrl-Z is always bit-exact" and "the
 * image recomputed by replaying the log".  That one stored copy is enough for
 * undo's first entry and the starting state of the history is the maintainer's
 * decision on SPD-1/8; that is also what the version without a history stored.
 *
 * Storage is counted from outside, as open or named files in the swap folders,
 * each file once.  So it does not matter how a copy is shared.
 */

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stdio.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_swapdir.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 160
#define H 120
#define N (W * H)
#define LAYER_X 10	/* where the worked-on layer lies in a layered document */
#define LAYER_Y 5

/* ---- the session -------------------------------------------------------- */

static gchar *dir, *old_dir, *fast_dir, *disk_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	if (!g_str_has_prefix(msg, "Running command"))
		g_string_append(said, msg);
}

static void start(void) {
	flis_test_init_com();
	initialize_default_settings();
	dir = g_dir_make_tmp("siril-storage-XXXXXX", NULL);
	cr_assert(dir);
	fast_dir = g_build_filename(dir, "swap", NULL);
	disk_dir = g_strdup(fast_dir);
	g_mkdir(fast_dir, 0700);
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(fast_dir);
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(disk_dir);
	nde_swapdir_reset_for_tests();
	com.headless = FALSE;	/* no window, but undo works as in the window: */
	com.script = FALSE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 0;	/* no replay cache: it is not what is counted here */
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
}

static void remove_dir(const gchar *path) {
	GDir *d = g_dir_open(path, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d))) {
		gchar *p = g_build_filename(path, name, NULL);
		if (g_file_test(p, G_FILE_TEST_IS_DIR) && !g_file_test(p, G_FILE_TEST_IS_SYMLINK))
			remove_dir(p);
		else
			g_unlink(p);
		g_free(p);
	}
	if (d)
		g_dir_close(d);
	g_rmdir(path);
}

static void finish(void) {
	processing_system_shutdown();
	nde_swapdir_reset_for_tests();
	cr_assert_eq(g_chdir(old_dir), 0);
	remove_dir(fast_dir);	/* these two may lie elsewhere */
	remove_dir(disk_dir);
	remove_dir(dir);
}

#define SUITE(name) TestSuite(name, .init = start, .fini = finish, .timeout = 60)

/* Outside of a script a job goes on in the background, and its result is only
 * seen in what it did. */
static void wait_for_job(void) {
	waiting_for_thread();
	while (processing_is_job_active() || processing_is_reserved_for_replay())
		g_usleep(200);
	run_idles();
	waiting_for_thread();
}

static int run(const char *line) {
	int r = processcommand(line, TRUE);
	wait_for_job();
	return r;
}

static void user(const char *format, ...) {
	va_list a;
	va_start(a, format);
	gchar *line = g_strdup_vprintf(format, a);
	va_end(a);
	int r = run(line);
	cr_assert_eq(r, CMD_OK, "setup: \"%s\" failed with %d", line, r);
	g_free(line);
}

/* ---- what is measured --------------------------------------------------- */

static gint64 named_files(const gchar *path) {
	gint64 sum = 0;
	GDir *d = g_dir_open(path, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d))) {
		gchar *p = g_build_filename(path, name, NULL);
		struct stat st;
		if (!lstat(p, &st))
			sum += S_ISDIR(st.st_mode) ? named_files(p) : st.st_size;
		g_free(p);
	}
	if (d)
		g_dir_close(d);
	return sum;
}

/* Bytes in the swap folders, each file once: the anonymous files that this
 * process has open, and the named ones. */
static gint64 stored(void) {
	GHashTable *seen = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
	gint64 sum = named_files(fast_dir) + (strcmp(fast_dir, disk_dir) ? named_files(disk_dir) : 0);
	GDir *d = g_dir_open("/proc/self/fd", 0, NULL);
	if (!d)
		cr_skip_test("needs /proc");
	const gchar *name;
	while ((name = g_dir_read_name(d))) {
		gchar *p = g_build_filename("/proc/self/fd", name, NULL), *to = g_file_read_link(p, NULL);
		struct stat st;
		if (to && (g_str_has_prefix(to, fast_dir) || g_str_has_prefix(to, disk_dir)) && !stat(p, &st)
				&& S_ISREG(st.st_mode) && st.st_nlink == 0
				&& g_hash_table_add(seen, g_strdup_printf("%lu:%lu", (gulong)st.st_dev, (gulong)st.st_ino)))
			sum += st.st_size;
		g_free(to);
		g_free(p);
	}
	g_dir_close(d);
	g_hash_table_destroy(seen);
	return sum;
}

/* Bytes that this process has handed to write(), in all its threads */
static gint64 written(void) {
	gchar *s = NULL;
	fflush(NULL);
	if (!g_file_get_contents("/proc/self/io", &s, NULL, NULL))
		cr_skip_test("needs /proc/self/io");
	const char *p = strstr(s, "wchar:");
	cr_assert(p);
	gint64 n = g_ascii_strtoll(p + 6, NULL, 10);
	g_free(s);
	return n;
}

static gint64 image_bytes(const fits *f) {
	return (gint64)f->rx * f->ry * f->naxes[2] * (f->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD));
}

/* ---- the documents ------------------------------------------------------ */

/* 32 bits are RGB, 16 bits mono.  ADDED: the layer worked on was added from a
 * file, not promoted; its starting state is stored when it is added. */
enum { PLAIN = 0, LAYERED = 1, U16 = 2, ADDED = 4 };
static const int docs[] = { PLAIN, LAYERED, PLAIN | U16, LAYERED | U16, LAYERED | ADDED };
#define EACH_DOCUMENT(d) (int d##_ = 0, d; d##_ < G_N_ELEMENTS(docs) && (d = docs[d##_], TRUE); d##_++)

static const char *doc_name(int d) {
	static char n[50];
	g_snprintf(n, sizeof n, "%s, %d bits", d & ADDED ? "added layer" : d & LAYERED ? "layer" : "plain", d & U16 ? 16 : 32);
	return n;
}

static gint64 stored_at_start;	/* what the added layer has stored */
static gboolean from_file;		/* the document was saved and opened again */

/* smooth, noisy, no two rows, columns or channels alike */
static double original(int seed, int c, int i) {
	guint32 s = (guint32)(i + 1) * 2654435761u + (guint32)(seed * 3 + c) * 40503u;
	s ^= s >> 15;
	s *= 2246822519u;
	s ^= s >> 13;
	return 0.08 + 0.05 * seed + 0.03 * c + 0.2 * (i % W) / W + 0.3 * (i / W) / H + 0.02 * (s >> 8) / 16777216.;
}

static void write_image(const char *name, int seed, gboolean u16) {
	fits *f = NULL;
	int nb = u16 ? 1 : 3;
	cr_assert_eq(new_fit_image(&f, W, H, nb, u16 ? DATA_USHORT : DATA_FLOAT), 0);
	for (int c = 0; c < nb; c++)
		for (int i = 0; i < N; i++)
			if (u16)
				f->pdata[c][i] = (WORD)(original(seed, c, i) * 65535. + 0.5);
			else
				f->fpdata[c][i] = (float)original(seed, c, i);
	f->keywords.focal_length = 530.;
	f->focalkey = TRUE;
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static flis_layer_t *active(void) {
	return com.uniq && com.uniq->layers ? flis_active_layer() : NULL;
}

/* the one that is not worked on */
static flis_layer_t *other_layer(void) {
	flis_layer_t *first = com.uniq->layers->data;
	return strcmp(first->layer_name, "A") ? com.uniq->layers->next->data : first;
}

/* b.fit; as layer B it lies at LAYER_X, LAYER_Y, is active, and there is
 * another layer A made of a.fit */
static void open_document(int d) {
	from_file = FALSE;
	user(d & U16 ? "set16bits" : "set32bits");
	write_image("b.fit", 0, d & U16);
	if (d & LAYERED)
		write_image("a.fit", 1, d & U16);
	if (d & ADDED) {
		user("load a.fit");
		user("flis_promote -name=A");
		user("flis_addlayer b.fit -name=B");
	} else {
		user("load b.fit");
		if (d & LAYERED) {
			user("flis_promote -name=B");
			user("flis_addlayer a.fit -name=A");
		}
	}
	if (d & LAYERED) {
		user("flis_active_layer B");
		user("flis_setposition B %d %d", LAYER_X, LAYER_Y);
		cr_assert_eq(active()->position_x, LAYER_X);
		undo_flush();	/* the test begins here */
	}
	stored_at_start = stored();
	cr_assert_eq(stored_at_start, d & LAYERED ? image_bytes(gfit) : 0, "setup: %ld bytes are stored before the first operation", (long)stored_at_start);
}

/* ---- the calculated image ----------------------------------------------- */

typedef struct {
	int rx, ry, nb, x, y;	/* size, and place on the canvas */
	gboolean u16;
	double *px, *m;			/* m: the mask, 0 to 1, or NULL */
} model;

typedef struct {
	char kind;				/* m: fmul by v, x: mirrorx, n: neg, c: crop; k: mask from the first channel, i: mask inverted; 0: nothing */
	double v;
	gboolean masked;
	const double *given;	/* the mask is replaced by this one just before, without a step in the history */
} step;

#define CROP_X 8
#define CROP_Y 6
#define CROP_W 100
#define CROP_H 80

static model *model_new(int d) {
	model *q = g_new0(model, 1);
	q->rx = W;
	q->ry = H;
	q->nb = d & U16 ? 1 : 3;
	q->u16 = (d & U16) != 0;
	if (d & LAYERED) {
		q->x = LAYER_X;
		q->y = LAYER_Y;
	}
	q->px = g_new(double, N * q->nb);
	for (int c = 0; c < q->nb; c++)
		for (int i = 0; i < N; i++)
			q->px[c * N + i] = q->u16 ? floor(original(0, c, i) * 65535. + 0.5) : (float)original(0, c, i);
	return q;
}

static void model_free(model *q) {
	g_free(q->px);
	g_free(q->m);
	g_free(q);
}

static void model_set_mask(model *q, const double *m) {
	g_free(q->m);
	q->m = m ? g_memdup2(m, q->rx * q->ry * sizeof(double)) : NULL;
}

/* One plane after a mirror or a crop.  Rows are stored from the bottom up,
 * crop counts from the top. */
static double *moved(const double *a, int rx, int ry, char kind) {
	int w = kind == 'c' ? CROP_W : rx, h = kind == 'c' ? CROP_H : ry;
	double *b = g_new(double, w * h);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			b[y * w + x] = kind == 'x' ? a[(ry - 1 - y) * rx + x] : a[(ry - CROP_Y - CROP_H + y) * rx + CROP_X + x];
	return b;
}

static void model_do(model *q, step s) {
	int n = q->rx * q->ry;
	if (s.given)
		model_set_mask(q, s.given);
	if (s.kind == '0')
		return;
	if (s.kind == 'k') {	/* made with 32 bits */
		model_set_mask(q, q->px);
		for (int i = 0; q->u16 && i < n; i++)
			q->m[i] /= 65535.;
		return;
	}
	if (s.kind == 'i') {
		for (int i = 0; i < n; i++)
			q->m[i] = 1. - q->m[i];
		return;
	}
	if (s.kind == 'm' && q->u16) {	/* the product has 32 bits */
		for (int i = 0; i < n * q->nb; i++)
			q->px[i] /= 65535.;
		q->u16 = FALSE;
	}
	if (s.kind == 'm' || s.kind == 'n') {
		for (int i = 0; i < n * q->nb; i++) {
			double v = s.kind == 'n' ? (q->u16 ? 65535. : 1.) - q->px[i] : q->px[i] * (float)s.v;
			if (s.masked)
				v = q->px[i] * (1. - q->m[i % n]) + v * q->m[i % n];
			q->px[i] = q->u16 ? CLAMP(floor(v + 0.5), 0., 65535.) : v;
		}
		return;
	}
	int w = s.kind == 'c' ? CROP_W : q->rx, h = s.kind == 'c' ? CROP_H : q->ry;
	double *all = g_new(double, w * h * q->nb);
	for (int c = 0; c < q->nb; c++) {
		double *one = moved(q->px + c * n, q->rx, q->ry, s.kind);
		memcpy(all + c * w * h, one, w * h * sizeof(double));
		g_free(one);
	}
	g_free(q->px);
	q->px = all;
	if (q->m) {
		double *one = moved(q->m, q->rx, q->ry, s.kind);
		g_free(q->m);
		q->m = one;
	}
	if (s.kind == 'c') {	/* what is left stays at its place on the canvas */
		q->x += CROP_X;
		q->y += CROP_Y;
	}
	q->rx = w;
	q->ry = h;
}

static model *model_after(int d, const step *s, int n) {
	model *q = model_new(d);
	for (int i = 0; i < n; i++)
		model_do(q, s[i]);
	return q;
}

/* 32 bits: some rounding of single precision.  16 bits: one unit, as a mask
 * is applied in single precision; without a mask exact. */
static gchar *wrong(const fits *f, const model *q, gboolean has_place, gboolean masks) {
	if (f->rx != q->rx || f->ry != q->ry || f->naxes[2] != q->nb || (f->type == DATA_USHORT) != q->u16)
		return g_strdup_printf("the image is %ux%ux%ld, expected %dx%dx%d", f->rx, f->ry, f->naxes[2], q->rx, q->ry, q->nb);
	int n = q->rx * q->ry, bad = 0;
	double max = 0., tol = q->u16 ? (q->m ? 1. : 0.) : 2e-6;
	for (int i = 0; i < n * q->nb; i++) {
		double diff = fabs((q->u16 ? f->data[i] : f->fdata[i]) - q->px[i]);
		bad += !(diff <= tol);
		max = MAX(max, diff);
	}
	if (bad)
		return g_strdup_printf("%d of %d pixels are wrong, up to %.3g", bad, n * q->nb, max);
	if (has_place && active() && (active()->position_x != q->x || active()->position_y != q->y))
		return g_strdup_printf("the layer is at %d,%d, expected %d,%d", active()->position_x, active()->position_y, q->x, q->y);
	if (!from_file && f->keywords.focal_length != 530.)
		return g_strdup_printf("the focal length is %g, expected 530", f->keywords.focal_length);
	if (!masks)
		return NULL;
	const mask_t *m = f->mask;
	if (!m != !q->m)
		return g_strdup(q->m ? "the mask is missing" : "there is a mask, expected none");
	for (int i = 0; m && i < n; i++) {
		double v = m->bitpix == 32 ? ((float *)m->data)[i] : m->bitpix == 16 ? ((WORD *)m->data)[i] / 65535. : ((guint8 *)m->data)[i] / 255.;
		if (!(fabs(v - q->m[i]) < 1e-6))
			return g_strdup_printf("the mask is wrong at %d: %g, expected %g", i, v, q->m[i]);
	}
	return NULL;
}

/* The image is what these steps give, and the other layer is untouched */
static void check(int d, const step *s, int n, const char *format, ...) {
	va_list a;
	va_start(a, format);
	gchar *when = g_strdup_vprintf(format, a);
	va_end(a);
	model *q = model_after(d, s, n);
	gchar *e = wrong(gfit, q, d & LAYERED, TRUE);
	cr_assert_null(e, "%s, %s: %s", doc_name(d), when, e);
	model_free(q);
	if (d & LAYERED) {
		const fits *f = other_layer()->fit;
		cr_assert_neq(f, gfit);
		for (int i = 0; i < N * f->naxes[2]; i++) {
			double v = original(1, i / N, i % N);
			cr_assert(f->type == DATA_USHORT ? f->data[i] == (WORD)(v * 65535. + 0.5) : f->fdata[i] == (float)v,
					"%s, %s: the other layer changed", doc_name(d), when);
		}
	}
	g_free(when);
}

/* ---- the user ----------------------------------------------------------- */

static int mask_bits = 32;			/* of the masks that a script gives */
static gboolean mask_in_place;		/* it writes into the present mask, as the polygon tools do */

static double quantized(double v) {
	double top = mask_bits == 8 ? 255. : 65535.;
	return mask_bits == 32 ? (float)v : floor(v * top + 0.5) / top;
}

/* What set_image_mask() of a script and the polygon tools do to the image:
 * the mask has other content, and no step of the history says so. */
static void give_mask(const double *m) {
	gboolean keep = mask_in_place && gfit->mask && gfit->mask->data && gfit->mask->bitpix == mask_bits;
	if (!keep) {
		if (gfit->mask)
			free_mask(gfit->mask);
		gfit->mask = calloc(1, sizeof(mask_t));
		gfit->mask->bitpix = mask_bits;
		gfit->mask->data = malloc(gfit->rx * gfit->ry * (mask_bits / 8));
	}
	for (guint i = 0; i < gfit->rx * gfit->ry; i++) {
		if (mask_bits == 32)
			((float *)gfit->mask->data)[i] = m[i];
		else if (mask_bits == 16)
			((WORD *)gfit->mask->data)[i] = m[i] * 65535. + 0.5;
		else
			((guint8 *)gfit->mask->data)[i] = m[i] * 255. + 0.5;
	}
	gfit->mask_active = TRUE;
}

static void do_step(step s) {
	if (s.given)
		give_mask(s.given);
	const char *mask = s.masked ? " -mask" : "";
	gchar v[G_ASCII_DTOSTR_BUF_SIZE];
	switch (s.kind) {
	case 'm': user("fmul %s%s", g_ascii_dtostr(v, sizeof v, s.v), mask); break;
	case 'n': user("neg%s", mask); break;
	case 'x': user("mirrorx"); break;
	case 'k': user("mask_from_channel -channel=0 -bitdepth=32"); break;
	case 'i': user("mask_invert"); break;
	case '0': break;
	case 'c': user("crop %d %d %d %d", CROP_X, CROP_Y, CROP_W, CROP_H); break;
	default: cr_assert_fail("setup");
	}
}

/* The pixel steps of the history of the worked-on image, first to last */
static int pixel_steps(gint64 *ids, int max) {
	int n = 0, item = active() ? active()->item_id : -1;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (r->target_item_id == item && !g_str_has_prefix(r->op_id, "layer.") && !g_str_has_prefix(r->op_id, "image.")
				&& !g_str_has_prefix(r->op_id, "mask.") && n < max)
			ids[n++] = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	return n;
}

/* The whole history as text; the edit commands outside of a script do not
 * return whether they could do it */
static gchar *history(void) {
	GString *t = g_string_new(NULL);
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		g_string_append_printf(t, "%ld %s %s\n", (long)r->record_id, r->op_id, r->params ? r->params : "");
	}
	if (a)
		g_ptr_array_unref(a);
	return g_string_free(t, FALSE);
}

static void undo(void) { cr_assert_eq(undo_display_data(UNDO), 0, "undo failed"); }
static void redo(void) { cr_assert_eq(undo_display_data(REDO), 0, "redo failed"); }
static int undos(void) { return com.uniq ? g_list_length(com.uniq->undo_stack) : 0; }

#define ANOTHER 0.7	/* the factor that an edit gives */

/* The user gives step k, an fmul, another factor, or deletes step k (v 0).
 * s is changed with it.  may_refuse: if the program says no and leaves all as
 * it was, that is right too.  Returns whether it was done; the caller checks
 * the image then. */
static gboolean edit(int d, step *s, int *n, int k, double v, gboolean may_refuse, const char *when) {
	gint64 id[20];
	int have = pixel_steps(id, 20), want = 0, at = 0;
	for (int i = 0; i < *n; i++) {
		gboolean of_mask = s[i].kind == 'k' || s[i].kind == 'i';
		want += !of_mask;
		at += !of_mask && i < k;
	}
	cr_assert_eq(have, want, "%s, %s: the history has %d steps, expected %d", doc_name(d), when, have, want);
	gchar *line, f[G_ASCII_DTOSTR_BUF_SIZE];
	if (v != 0.)
		line = g_strdup_printf("flis_amend %ld coeff=%s", (long)id[at], g_ascii_dtostr(f, sizeof f, v));
	else
		line = g_strdup_printf("flis_hist_delete %ld", (long)id[at]);
	model *q = model_after(d, s, *n);
	g_string_truncate(said, 0);
	gchar *before = history();
	run(line);
	gchar *after = history();
	gboolean done = strcmp(before, after) != 0;
	g_free(before);
	g_free(after);
	if (!done) {
		cr_assert(may_refuse, "%s, %s: \"%s\" was refused: %s", doc_name(d), when, line, said->str);
		cr_assert(said->len, "%s, %s: \"%s\" was refused and nothing was said", doc_name(d), when, line);
		gchar *e = wrong(gfit, q, d & LAYERED, TRUE);
		cr_assert_null(e, "%s, %s: \"%s\" was refused, but %s", doc_name(d), when, line, e);
	} else if (v != 0.)
		s[k].v = v;
	else {
		memmove(s + k, s + k + 1, (*n - k - 1) * sizeof(step));
		(*n)--;
	}
	model_free(q);
	g_free(line);
	return done;
}

/* Every step can be edited and gives the calculated image, in memory, then
 * again in the saved and reopened file */
static void check_edits(int d, const step *steps, int n, const char *when) {
	step s[20];
	memcpy(s, steps, n * sizeof(step));
	for (int reopened = 0; reopened < 2; reopened++) {
		for (int k = 0; k < n; k++) {
			if (s[k].kind != 'm')
				continue;
			double old = s[k].v;
			edit(d, s, &n, k, ANOTHER, FALSE, when);
			check(d, s, n, "%s, step %d edited%s", when, k + 1, reopened ? " in the file" : "");
			edit(d, s, &n, k, old, FALSE, when);
			check(d, s, n, "%s, step %d edited back%s", when, k + 1, reopened ? " in the file" : "");
		}
		if (reopened)
			break;
		user("save saved.fit -flis");
		int id = active() ? active()->item_id : 0;
		user("load saved.fit");
		from_file = TRUE;
		if (id)
			user("flis_active_layer %d", id);
		/* a plain image comes back as a document of one layer, at 0, 0 */
		model *q = model_after(d, s, n);
		gchar *e = wrong(gfit, q, d & LAYERED, TRUE);
		cr_assert_null(e, "%s, %s, reopened: %s", doc_name(d), when, e);
		model_free(q);
	}
}

/* ======================================================================== */
/* SPD-1, SPD-8: correctness                                                */
/* ======================================================================== */

SUITE(nde_storage);

/* Every order of six undos and redos over three steps; then an edit */
static void all_orders(int d, char first) {
	const step steps[] = { { first, 0.5 }, { 'm', 1.25 }, { 'x' } };
	for (int walk = 0; walk < 64; walk++) {
		open_document(d);
		for (int i = 0; i < 3; i++)
			do_step(steps[i]);
		int at = 3;
		for (int i = 0; i < 6; i++) {
			gboolean back = !(walk >> i & 1);
			if (back ? at == 0 : at == 3)
				continue;
			if (back)
				undo();
			else
				redo();
			at += back ? -1 : 1;
			check(d, steps, at, "order %d, move %d", walk, i);
			gint64 id[20];
			cr_assert_eq(pixel_steps(id, 20), at, "order %d, move %d: the history does not follow", walk, i);
		}
		if (at)
			check_edits(d, steps, at, "after undo and redo");
	}
}
Test(nde_storage, undo_and_redo_in_every_order_plain, .timeout = 120) { all_orders(PLAIN, 'm'); }
Test(nde_storage, undo_and_redo_in_every_order_layer, .timeout = 120) { all_orders(LAYERED, 'm'); }
Test(nde_storage, undo_and_redo_in_every_order_16bit, .timeout = 120) { all_orders(PLAIN | U16, 'm'); }
Test(nde_storage, undo_and_redo_in_every_order_layer_16bit, .timeout = 120) { all_orders(LAYERED | U16, 'm'); }
/* undo of a geometry step on a layer also gives back its place */
Test(nde_storage, undo_and_redo_in_every_order_crop_first, .timeout = 120) { all_orders(LAYERED, 'c'); }

/* After undoing the first operation the user goes on with another one, whose
 * starting state is the same image. */
Test(nde_storage, another_first_operation_after_undo) {
	for EACH_DOCUMENT(d) {
		open_document(d);
		const step a[] = { { 'm', 0.5 }, { 'm', 1.25 }, { 'x' } };
		do_step(a[0]);
		undo();
		check(d, a, 0, "undone");
		do_step(a[1]);	/* the redo entry goes */
		check(d, a + 1, 1, "another operation");
		do_step(a[2]);
		undo();
		undo();
		check(d, a, 0, "undone again");
		redo();
		redo();
		check(d, a + 1, 2, "done again");
		check_edits(d, a + 1, 2, "another first operation");
	}
}

/* Undo loses its entries while the history still needs the starting state */
Test(nde_storage, the_history_outlives_undo) {
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'm', 0.5 }, { 'x' }, { 'm', 1.25 } };
		open_document(d);
		for (int i = 0; i < 3; i++)
			do_step(a[i]);
		undo_flush();
		check(d, a, 3, "undo emptied");
		check_edits(d, a, 3, "undo emptied");
	}
}

/* The history loses its starting state while undo still needs it: the pixels
 * that Ctrl-Z gives do not depend on the history. */
Test(nde_storage, undo_outlives_the_history) {
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'm', 0.5 }, { 'x' } };
		open_document(d);
		do_step(a[0]);
		do_step(a[1]);
		nde_checkpoint_drop(active() ? active()->item_id : -1);
		undo();
		check(d, a, 1, "one undo");
		undo();
		check(d, a, 0, "two undos");
		redo();
		redo();
		check(d, a, 2, "two redos");
	}
}

/* NDE.rst, "There is no meta-undo": an edit empties undo.  The history goes on
 * from the same starting state, also for operations after it. */
Test(nde_storage, edits_and_operations_in_turn) {
	for EACH_DOCUMENT(d) {
		step a[20] = { { 'm', 0.5 }, { 'm', 1.25 } };
		int n = 2;
		open_document(d);
		do_step(a[0]);
		do_step(a[1]);
		edit(d, a, &n, 0, 0.6, FALSE, "first edit");
		check(d, a, n, "first edit");
		do_step(a[n++] = (step){ 'x' });
		undo();
		check(d, a, n - 1, "undo after the edit");
		redo();
		edit(d, a, &n, 0, 0., FALSE, "first step deleted");
		check(d, a, n, "first step deleted");
		do_step(a[n++] = (step){ 'm', 0.9 });
		check_edits(d, a, n, "edits and operations");
	}
}

/* A step that moves the layer's corner: its starting place is a part of the
 * starting state (nde_checkpoint.h), and undo's copy has to serve for it. */
Test(nde_storage, the_place_of_a_layer) {
	for EACH_DOCUMENT(d)
		for (int first = d & LAYERED ? 0 : 2; first < 2; first++) {
			step a[20] = { { first ? 'c' : 'm', 0.5 }, { first ? 'm' : 'c', 0.5 }, { 'm', 1.25 } };
			int n = 3;
			open_document(d);
			for (int i = 0; i < 3; i++)
				do_step(a[i]);
			check(d, a, 3, "with a crop");
			edit(d, a, &n, 2, ANOTHER, FALSE, "crop, later step");
			check(d, a, n, "later step edited");
			edit(d, a, &n, first ? 1 : 0, ANOTHER, FALSE, "crop, other step");
			check(d, a, n, "other step edited");
			edit(d, a, &n, first ? 0 : 1, 0., FALSE, "crop deleted");
			check(d, a, n, "crop deleted");
		}
}

/* The first operation is done on a plain image, which then becomes a layer:
 * undo's copy of it was made before there was a canvas. */
Test(nde_storage, a_plain_image_becomes_a_layer) {
	for (int u = 0; u <= U16; u += U16) {
		step a[20] = { { 'm', 0.5 }, { 'm', 1.25 }, { 'c' } };
		int n = 3;
		open_document(PLAIN | u);
		do_step(a[0]);
		do_step(a[1]);
		undo();
		redo();
		user("flis_promote -name=B");
		do_step(a[2]);
		for (int k = 0; k < 2; k++) {
			edit(PLAIN | u, a, &n, k, 0.6, FALSE, "promoted");
			check(PLAIN | u, a, n, "promoted, step %d edited", k + 1);
			cr_assert_eq(active()->position_x, CROP_X);
			cr_assert_eq(active()->position_y, CROP_Y);
		}
		edit(PLAIN | u, a, &n, 2, 0., FALSE, "crop deleted");
		check(PLAIN | u, a, n, "promoted, crop deleted");
		cr_assert_eq(active()->position_x, 0);
		cr_assert_eq(active()->position_y, 0);
	}
}

/* Each layer has its own starting state; a layer that is removed takes its own
 * away and nothing else. */
Test(nde_storage, two_layers) {
	for (int u = 0; u <= U16; u += U16)
		for (int removed = 0; removed < 2; removed++) {
			int d = LAYERED | u, n = 2;
			step a[20] = { { 'm', 0.5 }, { 'x' } };
			open_document(d);
			do_step(a[0]);
			user("flis_active_layer A");
			user("fmul 0.75");
			user("mirrorx");
			user("flis_active_layer B");
			do_step(a[1]);
			for (int i = 0; i < 3; i++)
				undo();	/* mirrorx on B, both on A */
			user("flis_active_layer B");
			check(d, a, 1, "undone on both layers");
			undo();
			check(d, a, 0, "all undone");
			for (int i = 0; i < 4; i++)
				redo();
			if (removed) {
				flis_layer_t *lay = other_layer();
				flis_undo_purge_layer(lay->item_id);	/* as the layers window does */
				cr_assert_eq(flis_layer_remove(lay), 0);
			}
			user("flis_active_layer B");
			model *q = model_after(d, a, n);
			gchar *e = wrong(gfit, q, TRUE, TRUE);
			cr_assert_null(e, "redone: %s", e);
			model_free(q);
			if (removed)
				for (; undos(); n--)
					undo();
			else
				edit(d, a, &n, 0, ANOTHER, FALSE, "two layers");
			q = model_after(d, a, n);
			e = wrong(gfit, q, TRUE, TRUE);
			cr_assert_null(e, "at the end, %d steps: %s", n, e);
			cr_assert(removed ? n == 0 : n == 2);
			model_free(q);
		}
}

/* The state of everything, to compare before and after */
static gchar *all_of_it(void) {
	gchar *h = history(), *t = g_strdup_printf("%sundo %u, redo %u", h, g_list_length(com.uniq->undo_stack), g_list_length(com.uniq->redo_stack));
	g_free(h);
	return t;
}

/* The swap folder is full, wholly or for the next write only.  Decision of the
 * maintainer: "if the state save fails because the disk is full then the
 * operation should never be carried out", so image, history, undo and redo are
 * what they were, and the reason is said.  An operation that finds another
 * place for its state is done as always.  With space again, all of it works:
 * the operation, undo, redo and edits of every step. */
Test(nde_storage, a_full_swap_folder, .timeout = 120) {
	const guint failures[] = { 1, 2, 3, 4, 1000000 };
	for EACH_DOCUMENT(d)
		for (int at = 0; at < 3; at++)	/* full during the first, second or third operation */
			for (int i = 0; i < G_N_ELEMENTS(failures); i++) {
				step a[20] = { { 'm', 0.5 }, { 'm', 1.25 }, { 'x' } };
				const char *lines[] = { "fmul 0.5", "fmul 1.25", "mirrorx" };
				int n = 3;
				open_document(d);
				for (int k = 0; k < 3; k++) {
					if (k == at) {
						gchar *before = all_of_it();
						const int had = undos();
						g_string_truncate(said, 0);
						nde_swap_inject_write_failure_for_tests(ENOSPC, failures[i]);
						run(lines[k]);
						nde_swap_inject_write_failure_for_tests(0, 0);
						if (undos() > had) {	/* done, with everything */
							check(d, a, k + 1, "full (%u writes), step %d done", failures[i], k + 1);
							g_free(before);
							continue;
						}
						check(d, a, k, "full (%u writes), step %d refused", failures[i], k + 1);
						gchar *after = all_of_it();
						cr_assert_str_eq(after, before, "%s, full (%u writes), step %d refused, but history or undo changed:\n%s\nbefore:\n%s",
								doc_name(d), failures[i], k + 1, after, before);
						cr_assert(strstr(said->str, "space") || strstr(said->str, "swap"), "%s, step %d refused without the reason: %s",
								doc_name(d), k + 1, said->str);
						g_free(before);
						g_free(after);
					}
					do_step(a[k]);
					check(d, a, k + 1, "full (%u writes), step %d", failures[i], k + 1);
				}
				for (int have = 3; have > 0; have--) {
					undo();
					check(d, a, have - 1, "full (%u writes), undo to %d", failures[i], have - 1);
				}
				for (int have = 0; have < 3;) {
					redo();
					check(d, a, ++have, "full (%u writes), redo", failures[i]);
				}
				for (int k = 0; k < 2; k++) {
					edit(d, a, &n, k, ANOTHER, FALSE, "after a full swap folder");
					check(d, a, n, "full (%u writes), step %d edited", failures[i], k + 1);
				}
			}
}

/* The swap folder is in RAM: starting states then go to another place than
 * undo's entries (nde_swapdir.h). */
static gboolean swap_in_ram(void) {
	gchar *ram = g_strdup("/dev/shm/siril-storage-XXXXXX");
	if (!g_mkdtemp(ram))
		return FALSE;
	g_free(fast_dir);
	fast_dir = ram;
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(ram);
	nde_swapdir_reset_for_tests();
	return nde_swapdir_two_tiers() && nde_swapdir_fast_is_ram();
}

Test(nde_storage, swap_folder_in_ram) {
	if (!swap_in_ram())
		cr_skip_test("no folder in RAM here");
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'm', 0.5 }, { 'm', 1.25 }, { 'x' } };
		open_document(d);
		for (int i = 0; i < 3; i++)
			do_step(a[i]);
		for (int i = 2; i >= 0; i--) {
			undo();
			check(d, a, i, "in RAM, undo");
		}
		for (int i = 1; i <= 3; i++) {
			redo();
			check(d, a, i, "in RAM, redo");
		}
		check_edits(d, a, 3, "swap folder in RAM");
	}
}

/* An operation that fails leaves nothing behind, and the next one is a first one */
static int failing_hook(struct generic_img_args *args, fits *fit, int threads) {
	return 1;
}
static const op_descriptor op_fails = { .id = "test.fails", .version = 1, .image_hook = failing_hook, .description = "Fails" };

Test(nde_storage, a_failed_first_operation) {
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'm', 0.5 }, { 'm', 1.25 } };
		open_document(d);
		struct generic_img_args *args = calloc(1, sizeof(*args));
		args->fit = gfit;
		args->op = &op_fails;
		args->command = TRUE;
		cr_assert(start_in_new_thread(generic_image_worker, args));
		wait_for_job();
		check(d, a, 0, "failed");
		cr_assert_eq(undos(), 0);
		cr_assert_eq(stored(), stored_at_start, "%s: the failed operation leaves %ld bytes", doc_name(d), (long)stored());
		do_step(a[0]);
		do_step(a[1]);
		undo();
		undo();
		check(d, a, 0, "undone");
		redo();
		redo();
		check_edits(d, a, 2, "after a failed one");
	}
}

/* A script has no undo; its result and the history in the file it saves are
 * right.  Whether a starting state is kept in the meantime is not judged. */
Test(nde_storage, a_script_saves_a_right_history) {
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'm', 0.5 }, { 'm', 1.25 }, { 'x' } };
		com.script = TRUE;
		open_document(d);
		for (int i = 0; i < 3; i++)
			do_step(a[i]);
		check(d, a, 3, "script");
		cr_assert_eq(undos(), 0);
		user("save script.fit -flis");
		int id = active() ? active()->item_id : 0;
		user("close");
		com.script = FALSE;
		user("load script.fit");
		from_file = TRUE;
		if (id)
			user("flis_active_layer %d", id);
		step b[20];
		int n = 3;
		memcpy(b, a, sizeof a);
		for (int k = 0; k < 2; k++) {
			edit(d, b, &n, k, ANOTHER, FALSE, "file of a script");
			model *q = model_after(d, b, n);
			gchar *e = wrong(gfit, q, d & LAYERED, TRUE);
			cr_assert_null(e, "%s, file of a script, step %d edited: %s", doc_name(d), k + 1, e);
			model_free(q);
		}
	}
}

/* Everything is given back: when the image is closed, when another one is
 * opened, with entries in undo, in redo, or in both. */
Test(nde_storage, closing_frees_the_storage) {
	for EACH_DOCUMENT(d)
		for (int back = 0; back < 4; back++)
			for (int how = 0; how < 2; how++) {
				open_document(d);
				user("fmul 0.5");
				user("mirrorx");
				user("fmul 1.25");
				for (int i = 0; i < back; i++)
					undo();
				cr_assert_gt(stored(), 0);
				user(how ? "load b.fit" : "close");
				cr_assert_eq(stored(), 0, "%s, %d undone: %ld bytes stay after %s", doc_name(d), back, (long)stored(), how ? "opening another image" : "closing");
			}
}

/* ======================================================================== */
/* SPD-1, SPD-8: cost                                                       */
/* ======================================================================== */

SUITE(nde_storage_cost);

/* n operations need n copies: the image before each of them.  A tenth of a
 * copy is allowed for whatever else is written. */
static void one_copy_for_each(int d, char first) {
	open_document(d);
	const step a[] = { { first, 0.5 }, { 'm', 1.25 }, { 'n' } };
	gint64 one = image_bytes(gfit), sum = 0;
	for (int i = 0; i < 3; i++) {
		gint64 size = image_bytes(gfit), before = written();
		sum += size;
		do_step(a[i]);
		gint64 w = written() - before, s = stored() - stored_at_start;
		cr_expect_leq(w, size + one / 10, "%s, first '%c', operation %d writes %.2f times the image", doc_name(d), first, i + 1, (double)w / size);
		cr_expect_leq(s, sum + one / 10, "%s, first '%c': after %d operations %ld bytes are stored, the images before them have %ld",
				doc_name(d), first, i + 1, (long)s, (long)sum);
		/* the added layer had the first of them from the beginning */
		cr_expect_geq(s, sum - (d & ADDED ? one : 0), "setup: this does not count the storage");
	}
}
Test(nde_storage_cost, multiplication) { for EACH_DOCUMENT(d) one_copy_for_each(d, 'm'); }
Test(nde_storage_cost, negative) { for EACH_DOCUMENT(d) one_copy_for_each(d, 'n'); }
Test(nde_storage_cost, mirror) { for EACH_DOCUMENT(d) one_copy_for_each(d, 'x'); }
Test(nde_storage_cost, crop) { for EACH_DOCUMENT(d) one_copy_for_each(d, 'c'); }
Test(nde_storage_cost, swap_folder_in_ram) {
	if (!swap_in_ram())
		cr_skip_test("no folder in RAM here");
	for EACH_DOCUMENT(d)
		one_copy_for_each(d, 'm');
}

/* The history keeps the one copy when undo is emptied, and undo when the
 * history goes; nobody keeps it when both are gone. */
Test(nde_storage_cost, the_copy_lives_as_long_as_it_is_needed) {
	for EACH_DOCUMENT(d)
		for (int undo_first = 0; undo_first < 2; undo_first++) {
			open_document(d);
			gint64 one = image_bytes(gfit), s;	/* fmul gives 32 bits */
			user("fmul 0.5");
			int item = active() ? active()->item_id : -1;
			for (int i = 0; i < 2; i++) {
				if (i == !undo_first)
					undo_flush();
				else
					nde_checkpoint_drop(item);
				s = stored() - (d & ADDED ? 0 : stored_at_start);	/* what layer A has */
				if (i == 0)
					cr_expect(s >= one && s <= one + one / 10, "%s: %.2f images are stored, expected 1", doc_name(d), (double)s / one);
				else
					cr_expect_eq(s, 0, "%s: %.2f images stay", doc_name(d), (double)s / one);
			}
		}
}

/* ======================================================================== */
/* SPD-3: making a mask                                                     */
/* ======================================================================== */

SUITE(nde_maskjob);

static void *pixels_of(const fits *f) {
	return g_memdup2(f->type == DATA_FLOAT ? (void *)f->fdata : (void *)f->data, image_bytes(f));
}

/* No mask command touches the image, neither with undo nor in a script; a
 * later step through the mask and its undo are right.  Each has one undo entry,
 * in a script none (decision of the maintainer, question 8). */
Test(nde_maskjob, masks_leave_the_image_alone) {
	const char *const commands[] = { "mask_from_channel -channel=0 -bitdepth=8", "mask_from_channel -channel=0 -bitdepth=16 -autostretch",
			"mask_from_lum -bitdepth=32", "mask_from_lum -invert -bitdepth=8", "mask_from_color -cr=0.2 -cg=0.25 -cb=0.3 -tol=0.2", "mask_blur -r=2",
			"mask_feather -dist=3", "mask_fmul 0.5", "mask_threshold -lo=0.2 -hi=0.6", "mask_bitpix 32", "mask_autostretch", "mask_invert", "clear_mask", NULL };
	for EACH_DOCUMENT(d)
		for (int script = 0; script < 2; script++) {
			com.script = script;
			open_document(d);
			gsize size = image_bytes(gfit);
			void *before = pixels_of(gfit);
			for (const char *const *c = commands; *c; c++) {
				if ((d & U16) && strstr(*c, "color"))
					continue;	/* needs colours */
				const int u = undos();
				user("%s", *c);
				cr_assert_eq(undos(), script ? 0 : u + 1, "%s: %s: %d undo entries, there were %d%s", doc_name(d), *c, undos(), u, script ? ", in a script" : "");
				cr_assert(gfit->type == DATA_FLOAT ? !memcmp(gfit->fdata, before, size) : !memcmp(gfit->data, before, size), "%s: %s changes the image", doc_name(d), *c);
				cr_assert_eq(gfit->fpdata[0], gfit->type == DATA_FLOAT ? gfit->fdata : gfit->fpdata[0]);
				cr_assert_eq(!gfit->mask, !strcmp(*c, "clear_mask"), "%s", *c);
			}
			g_free(before);
		}
}

/* The mask is right, also as the input of a step, of undo and of an edit.
 * Each mask command has an undo entry (decision of the maintainer, question 8). */
Test(nde_maskjob, a_mask_is_used) {
	for EACH_DOCUMENT(d) {
		const step a[] = { { 'k' }, { 'm', 0.5, TRUE }, { 'i' }, { 'm', 0.8, TRUE } };
		open_document(d);
		for (int i = 0; i < 4; i++) {
			do_step(a[i]);
			check(d, a, i + 1, "mask step %d", i + 1);
			cr_assert_eq(undos(), i + 1, "%s: %d undo entries after %d steps", doc_name(d), undos(), i + 1);
		}
		for (int i = 3; i >= 0; i--) {
			undo();
			cr_assert_eq(undos(), i, "%s: %d undo entries, expected %d", doc_name(d), undos(), i);
			check(d, a, i, "undo of step %d", i + 1);
		}
		for (int i = 0; i < 4; i++) {
			redo();
			cr_assert_eq(undos(), i + 1, "%s: %d undo entries, expected %d", doc_name(d), undos(), i + 1);
			check(d, a, i + 1, "redo of step %d", i + 1);
		}
		step b[20];
		int n = 4;
		memcpy(b, a, sizeof a);
		edit(d, b, &n, 3, ANOTHER, FALSE, "masked");
		check(d, b, n, "last masked step edited");
		/* the masks were made from the image before it, so the first one stays right too */
		edit(d, b, &n, 1, ANOTHER, FALSE, "masked");
		check(d, b, n, "first masked step edited");
	}
}

/* ---- a mask job as the dialogs start it, with a hook of the test */

enum { SUCCEED, FAIL_AT_ONCE, SPOIL_AND_FAIL };
static struct {
	int what;
	gboolean other_can_read;
	int switch_to;	/* layer index, or -1 */
	GThread *thread;
} job;

static gpointer try_to_read(gpointer p) {
	fits *f = p;
	if (!g_rw_lock_reader_trylock(&f->rwlock))
		return NULL;
	g_rw_lock_reader_unlock(&f->rwlock);
	return p;
}

static gpointer switch_layer(gpointer p) {
	uniq_set_active_layer(com.uniq, job.switch_to);
	return NULL;
}

static int mask_hook(struct generic_mask_args *args) {
	fits *fit = args->fit;
	job.other_can_read = g_thread_join(g_thread_new("reader", try_to_read, gfit)) != NULL;
	if (job.switch_to >= 0) {
		job.thread = g_thread_new("switch", switch_layer, NULL);
		g_usleep(200000);	/* done by then, unless it has to wait for this job */
	}
	if (job.what == FAIL_AT_ONCE)
		return 1;
	if (fit->mask)
		free_mask(fit->mask);
	fit->mask = calloc(1, sizeof(mask_t));
	fit->mask->bitpix = 8;
	fit->mask->data = malloc(fit->rx * fit->ry);
	memset(fit->mask->data, job.what == SUCCEED ? 51 : 77, fit->rx * fit->ry);
	return job.what != SUCCEED;
}

static gint job_target;	/* the layer whose layer mask is made, or 0: the processing mask */

static void run_mask_job(int what, int switch_to) {
	job.what = what;
	job.switch_to = switch_to;
	job.thread = NULL;
	struct generic_mask_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->mask_hook = mask_hook;
	args->description = "Mask of the test";
	args->mask_creation = TRUE;
	args->target_layer_id = job_target;
	cr_assert(start_in_new_thread(generic_mask_worker, args));
	wait_for_job();
	if (job.thread)
		g_thread_join(job.thread);
}

static double *constant(double v) {
	double *m = g_new(double, N);
	for (int i = 0; i < N; i++)
		m[i] = v;
	return m;
}

/* A job that fails changes nothing, even if it had begun with the mask; it
 * leaves no undo entry.  One that succeeds can be undone. */
Test(nde_maskjob, failure_and_undo) {
	double *old = constant(0.4), *new = constant(0.2);
	mask_bits = 8;
	for EACH_DOCUMENT(d)
		for (int with = 0; with < 2; with++) {	/* an earlier mask */
			const step a[] = { { 'm', 0.5, FALSE, with ? old : NULL } };
			open_document(d);
			do_step(a[0]);
			int u = undos();
			gint64 s = stored();
			for (int what = FAIL_AT_ONCE; what <= SPOIL_AND_FAIL; what++) {
				run_mask_job(what, -1);
				check(d, a, 1, "a mask job failed (%d)", what);
				cr_assert_eq(undos(), u, "a failed job leaves an undo entry");
				cr_assert_eq(stored(), s, "a failed job leaves storage");
			}
			run_mask_job(SUCCEED, -1);
			cr_assert(job.other_can_read, "the image cannot be shown while a mask is made");
			const step b[] = { a[0], { '0', 0, FALSE, new } };
			check(d, b, 2, "mask made");
			undo();
			check(d, a, 1, "undo of the mask");
			redo();
			check(d, b, 2, "redo of the mask");
			undo();
			undo();
			check(d, (step[]){ { '0', 0, FALSE, with ? old : NULL } }, 1, "all undone");
		}
	g_free(old);
	g_free(new);
}

/* A job that makes a layer mask: only that changes, and undo takes it away. */
Test(nde_maskjob, a_layer_mask) {
	for EACH_DOCUMENT(d) {
		if (!(d & LAYERED))
			continue;
		const step a[] = { { 'm', 0.5 } };
		open_document(d);
		do_step(a[0]);
		job_target = active()->item_id;
		for (int what = SPOIL_AND_FAIL; what >= SUCCEED; what--) {
			run_mask_job(what, -1);
			check(d, a, 1, "layer mask, job %d", what);
			cr_assert_eq(active()->lmask != NULL, what == SUCCEED);
		}
		cr_assert_eq(((guint8 *)active()->lmask->data)[N - 1], 51);
		undo();
		check(d, a, 1, "layer mask undone");
		cr_assert_null(active()->lmask);
		redo();
		cr_assert_not_null(active()->lmask);
		user("flis_clearmask B");
		user("mask_from_channel -channel=0 -bitdepth=8 -layermask=B");
		cr_assert_not_null(active()->lmask);
		check(d, a, 1, "layer mask by a command");
	}
}

/* The user selects another layer meanwhile.  Its mask and both images stay as
 * they are; the mask goes to the layer it was started for, or nowhere. */
Test(nde_maskjob, another_layer_is_selected_meanwhile) {
	for EACH_DOCUMENT(d) {
		if (!(d & LAYERED))
			continue;
		open_document(d);
		flis_layer_t *a = other_layer(), *b = active();
		gsize size = image_bytes(a->fit);
		void *pa = pixels_of(a->fit), *pb = pixels_of(b->fit);
		run_mask_job(SUCCEED, flis_layer_get_index(a));
		cr_assert_eq(active(), a);
		cr_assert_eq(gfit, a->fit);
		cr_assert_null(a->fit->mask, "the mask is on the wrong layer");
		cr_assert(!b->fit->mask || ((guint8 *)b->fit->mask->data)[N - 1] == 51);
		void *qa = pixels_of(a->fit), *qb = pixels_of(b->fit);
		cr_assert(!memcmp(pa, qa, size) && !memcmp(pb, qb, size), "an image changed");
		g_free(pa); g_free(pb); g_free(qa); g_free(qb);
		user("fmul 0.5");
		cr_assert_float_eq(a->fit->type == DATA_FLOAT ? a->fit->fdata[7] : a->fit->data[7] / 65535., 0.5 * original(1, 0, 7), 2e-5);
	}
}

SUITE(nde_maskjob_cost);

/* The most memory in use since the last call with reset, in bytes */
static gint64 peak_memory(gboolean reset) {
	const char *key = "VmHWM:";
	if (reset) {
#ifdef __GLIBC__
		malloc_trim(0);	/* so that freed memory is not used again unnoticed */
#endif
		FILE *f = fopen("/proc/self/clear_refs", "w");
		if (!f || fputs("5", f) < 0 || fclose(f))
			cr_skip_test("needs /proc/self/clear_refs");
		key = "VmRSS:";
	}
	gchar *s = NULL;
	cr_assert(g_file_get_contents("/proc/self/status", &s, NULL, NULL));
	gint64 kb = g_ascii_strtoll(strstr(s, key) + strlen(key), NULL, 10);
	g_free(s);
	return kb * 1024;
}

/* A mask of 8 bits is a twelfth of an RGB image of 32 bits.  The mask worker
 * has no use for more than that and some rows (causes in SPD-3: the version
 * before had no copy). */
Test(nde_maskjob_cost, a_mask_needs_no_copy_of_the_image) {
	fits *f = NULL;
	const int w = 1500, h = 1000;
	cr_assert_eq(new_fit_image(&f, w, h, 3, DATA_FLOAT), 0);
	for (int i = 0; i < w * h * 3; i++)
		f->fdata[i] = (i % 1009) / 1009.f;
	cr_assert_eq(savefits("big.fit", f), 0);
	clearfits(f);
	free(f);
	user("load big.fit");
	user("mask_from_channel -channel=1 -bitdepth=8");	/* once before, so that all code and threads are there */
	for (int layered = 0; layered < 2; layered++) {
		if (layered)
			user("flis_promote -name=A");
		for (int edit_it = 0; edit_it < 2; edit_it++) {
			gint64 before = peak_memory(TRUE);
			user(edit_it ? "mask_invert" : "mask_from_channel -channel=1 -bitdepth=8");
			gint64 more = peak_memory(FALSE) - before;
			cr_expect_leq(more, image_bytes(gfit) / 3, "%s, %s a mask takes %.2f images of memory", layered ? "layer" : "plain image",
					edit_it ? "inverting" : "making", (double)more / image_bytes(gfit));
		}
		cr_assert_eq(((guint8 *)gfit->mask->data)[5], 255 - (guint8)((w * h + 5) % 1009 / 1009. * 255. + 0.5));
	}
}

/* ======================================================================== */
/* SPD-4: operations through a mask                                         */
/* ======================================================================== */

/* Two masks, all in all alike or not */
enum { ACROSS, UP, ONE_PIXEL, ROWS_SWAPPED, N_MASKS };
static double *make_mask(int which) {
	double *m = g_new(double, N);
	for (int i = 0; i < N; i++)
		m[i] = quantized(which == UP ? pow((i / W) / (H - 1.), 2) : (i % W) / (W - 1.) * (i / W % 2 ? 0.5 : 1.));
	if (which == ONE_PIXEL)
		m[N - 1] = quantized(0.9);	/* was 0.5 */
	if (which == ROWS_SWAPPED)
		for (int i = 0; i < W; i++) {
			double v = m[i];
			m[i] = m[W + i];
			m[W + i] = v;
		}
	return m;
}

SUITE(nde_maskpin);

/* Steps, each with its own mask, that came without a step of its own.  The
 * image is right at once, after undo and redo, and after each edit; an edit
 * of a step before a mask was replaced may be refused (the mask is then an
 * input that the history does not know), the last step can be edited. */
static void given_masks(const step *steps, int n_steps) {
	for EACH_DOCUMENT(d)
		for (int file = 0; file < 2; file++) {
			step a[20];
			int n = n_steps, ops = 0;
			memcpy(a, steps, n * sizeof(step));
			open_document(d);
			for (int i = 0; i < n; i++) {
				do_step(a[i]);
				check(d, a, i + 1, "%d bits, step %d", mask_bits, i + 1);
				ops += a[i].kind != 'k' && a[i].kind != 'i';
			}
			if (file) {
				int id = active() ? active()->item_id : 0;
				user("save masked.fit -flis");
				user("load masked.fit");
				from_file = TRUE;
				if (id)
					user("flis_active_layer %d", id);
			}
			int last = TRUE;
			for (int k = n - 1; k >= 0; k--) {
				if (a[k].kind != 'm')
					continue;
				double old = a[k].v;
				gchar *when = g_strdup_printf("%d bits%s%s, step %d edited", mask_bits, mask_in_place ? ", in place" : "", file ? ", from a file" : "", k + 1);
				if (edit(d, a, &n, k, ANOTHER, !last, when)) {
					check(d, a, n, "%s", when);
					edit(d, a, &n, k, old, !last, when);
					check(d, a, n, "%s back", when);
				}
				last = FALSE;
				g_free(when);
			}
		}
}

/* made: the mask before these two comes from a mask command */
static void replaced_by(int other, gboolean made) {
	const int bits[] = { 8, 16, 32 };
	for (int b = 0; b < 3; b++) {
		mask_bits = bits[b];
		double *m1 = make_mask(ACROSS), *m2 = make_mask(other);
		for (mask_in_place = 0; mask_in_place < 2; mask_in_place++) {
			given_masks((step[]){ { made ? 'k' : 'm', 0.9 }, { 'm', 1.5, TRUE, m1 }, { 'm', 0.8, TRUE, m2 } }, 3);
		}
		g_free(m1);
		g_free(m2);
	}
}
#define REPLACED(name, other) \
	Test(nde_maskpin, name##_after_a_mask_step, .timeout = 120) { replaced_by(other, TRUE); } \
	Test(nde_maskpin, name##_no_mask_step, .timeout = 120) { replaced_by(other, FALSE); }
REPLACED(another_mask, UP)
REPLACED(one_pixel_differs, ONE_PIXEL)
REPLACED(rows_swapped, ROWS_SWAPPED)

/* The first mask comes back, after one step through the other, or two through each */
static void comes_back(gboolean made) {
	double *m1 = make_mask(ACROSS), *m2 = make_mask(UP);
	given_masks((step[]){ { made ? 'k' : 'm', 0.9 }, { 'm', 1.5, TRUE, m1 }, { 'm', 0.8, TRUE, m2 }, { 'm', 1.2, TRUE, m1 } }, 4);
	given_masks((step[]){ { made ? 'k' : 'm', 0.9 }, { 'm', 1.5, TRUE, m1 }, { 'm', 1.1, TRUE }, { 'm', 0.8, TRUE, m2 }, { 'm', 1.2, TRUE } }, 5);
	g_free(m1);
	g_free(m2);
}
Test(nde_maskpin, the_first_mask_comes_back_after_a_mask_step, .timeout = 120) { comes_back(TRUE); }
Test(nde_maskpin, the_first_mask_comes_back_no_mask_step, .timeout = 120) { comes_back(FALSE); }

/* The mask is replaced after the only step that used the first one was undone:
 * only the second mask matters then. */
static void replaced_after_undo(gboolean made_by_a_step) {
	double *m1 = make_mask(ACROSS), *m2 = make_mask(UP);
	for EACH_DOCUMENT(d) {
		step a[20] = { { made_by_a_step ? 'k' : 'm', 0.9 }, { 'm', 1.5, TRUE, m1 } };
		int n = 2;
		open_document(d);
		do_step(a[0]);
		do_step(a[1]);
		undo();
		a[1] = (step){ 'm', 0.8, TRUE, m2 };
		do_step(a[1]);
		check(d, a, 2, "another mask after undo");
		edit(d, a, &n, 1, ANOTHER, FALSE, "another mask after undo");
		check(d, a, 2, "another mask after undo, edited");
	}
	g_free(m1);
	g_free(m2);
}
Test(nde_maskpin, another_mask_after_undo) { replaced_after_undo(TRUE); }
Test(nde_maskpin, another_mask_after_undo_no_mask_step) { replaced_after_undo(FALSE); }

/* The usual cases: one mask for several steps, and masks changed by steps.
 * Every edit is possible. */
Test(nde_maskpin, one_mask_for_several_steps, .timeout = 120) {
	double *m1 = make_mask(ACROSS);
	const step cases[][5] = {
		{ { 'k' }, { 'm', 1.5, TRUE }, { 'm', 0.8, TRUE }, { 'm', 1.2, TRUE }, { 'm', 0.9 } },
		{ { 'm', 0.9 }, { 'm', 1.5, TRUE, m1 }, { 'm', 0.8, TRUE }, { 'm', 1.2, TRUE }, { 'm', 0.75 } },
		{ { 'k' }, { 'm', 1.5, TRUE }, { 'i' }, { 'm', 0.8, TRUE }, { 'm', 1.2, TRUE } },
	};
	for EACH_DOCUMENT(d)
		for (int c = 0; c < G_N_ELEMENTS(cases); c++) {
			open_document(d);
			for (int i = 0; i < 5; i++)
				do_step(cases[c][i]);
			check(d, cases[c], 5, "case %d", c);
			gchar *when = g_strdup_printf("one mask, case %d", c);
			check_edits(d, cases[c], 5, when);
			g_free(when);
		}
	g_free(m1);
}

SUITE(nde_maskpin_cost);

/* An unchanged mask is stored once.  In a script nothing else is written for
 * an operation, so all that three more of them may write is less than the
 * mask, had it one byte for each pixel. */
Test(nde_maskpin_cost, an_unchanged_mask_is_not_stored_again) {
	const int bits[] = { 8, 16, 32 };
	com.script = TRUE;
	for EACH_DOCUMENT(d)
		for (int b = 0; b < 3; b++)
			for (int made = 0; made < 2; made++) {
				mask_bits = bits[b];
				double *m = make_mask(ACROSS);
				open_document(d);
				if (made)
					user("mask_from_channel -channel=0 -bitdepth=%d", mask_bits);
				do_step((step){ 'm', 1.1, TRUE, made ? NULL : m });
				gint64 w = written(), s = stored();
				do_step((step){ 'm', 0.9, TRUE });
				do_step((step){ 'n', 0, TRUE });
				do_step((step){ 'm', 0.8, TRUE });
				w = written() - w;
				cr_expect_leq(w, N, "%s, mask of %d bits %s: three more operations write %ld bytes, a mask has %d", doc_name(d), mask_bits,
						made ? "made by a command" : "of a script", (long)w, N * mask_bits / 8);
				cr_expect_leq(stored(), s, "the storage grows");
				g_free(m);
			}
}

/* With undo each operation writes the image and the mask for undo, as the
 * version before the history did, and nothing more. */
Test(nde_maskpin_cost, with_undo) {
	for EACH_DOCUMENT(d) {
		open_document(d);
		user("mask_from_channel -channel=0 -bitdepth=8");
		user("fmul 1.1 -mask");
		for (int i = 0; i < 3; i++) {
			gint64 w = written(), s = stored();
			user("fmul 0.9 -mask");
			w = written() - w;
			s = stored() - s;
			cr_expect_leq(w, image_bytes(gfit) + N + N / 2, "%s: %ld bytes written, the image and its mask have %ld", doc_name(d), (long)w, (long)image_bytes(gfit) + N);
			cr_expect_leq(s, image_bytes(gfit) + N + N / 2, "%s: %ld bytes more are stored", doc_name(d), (long)s);
		}
	}
}

/* The masks go with the document */
Test(nde_maskpin, closing_frees_the_masks) {
	double *m1 = make_mask(ACROSS), *m2 = make_mask(UP);
	for EACH_DOCUMENT(d) {
		open_document(d);
		do_step((step){ 'm', 1.1, TRUE, m1 });
		do_step((step){ 'm', 0.9, TRUE, m2 });
		do_step((step){ 'i' });
		do_step((step){ 'm', 0.9, TRUE });
		undo();
		user("close");
		cr_assert_eq(stored(), 0, "%s: %ld bytes stay", doc_name(d), (long)stored());
	}
	g_free(m1);
	g_free(m2);
}
