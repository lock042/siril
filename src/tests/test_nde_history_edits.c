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
 * test_nde_history_edits — editing the history: what an edit has to give, and
 * what it must leave alone.
 *
 * Source of nearly every expectation here: NDE.rst, "for operations that can
 * be serialized [the history] can be edited, deleted or reordered after the
 * fact, with the image recomputed by replaying the log".  An edited history
 * therefore gives the pixels, masks, positions and header that the remaining
 * steps give when they are carried out with the ordinary commands on the
 * original file.  That is made here; it is never what a replay returns, and
 * flis_replay_check is not used for it: it compares the program with itself.
 * Where an expectation has another source, it is given at the case.
 *
 * An edit that is not possible is refused with a reason, and then nothing at
 * all has changed ("Any failure here leaves both pixels and log untouched",
 * NDE.rst).  Cases marked REFUSAL_OK accept that too.
 *
 * The edits name a step by its operation and its rank: "amend arith.fmul 2
 * coeff=0.4" is the second fmul of the history.  "also ..." is something the
 * user does between the edits that is no edit.
 *
 * The part before the first suite comes from test_nde_from_scratch.c.
 */

#include <fitsio.h>
#include <math.h>
#include <stdio.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "algos/siril_random.h"
#include "algos/statistics.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 200
#define H 150
#define SUBDIR "other folder"

/* ---- the images --------------------------------------------------------- */

static gchar *dir, *old_dir;
static GString *said;		/* the errors and warnings since it was last emptied */
static GString *heard;		/* everything the user was told since then */

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	g_string_append(heard, msg);
	/* what is an error or a warning; the log also reports each command, in salmon */
	if (color && (!strcmp(color, "red") || !strcmp(color, "salmon")) && !g_str_has_prefix(msg, "Running command"))
		g_string_append(said, msg);
}

static double noise(guint32 *s) {
	*s = *s * 1664525u + 1013904223u;
	return (*s >> 8) / 16777216.0 - 0.5;
}

/* A star field on a slope.  (dx, dy) shifts the stars, (cx, cy) additionally
 * those of each further channel.  Two bright stars are alone in their
 * surroundings: STAR, shifted like the others, and FIXED, at the same place in
 * all the channels and images. */
#define STAR_X 100
#define STAR_Y 75
#define FIXED_X 32
#define FIXED_Y 32
/* selections around them, in display coordinates (y from the top), 25 pixels wide */
#define ON_STAR "boxselect 90 60 25 25"
#define ON_FIXED "boxselect 20 105 25 25"
static void write_image(const char *name, int nb, data_type type, int dx, int dy, int cx, int cy, double level) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, type), 0);
	guint32 s = 7;
	for (int c = 0; c < nb; c++) {
		guint32 p = 12345;
		double *im = g_new0(double, W * H);
		for (int i = 0; i < W * H; i++)
			im[i] = level + 0.02 * c + 0.1 * (i % W) / W + 0.05 * (i / W) / H + 0.004 * noise(&s);
		for (int k = 0; k < 47; k++) {
			double x = 12 + (W - 24) * (noise(&p) + 0.5), y = 12 + (H - 24) * (noise(&p) + 0.5);
			double a = (0.1 + 0.4 * (noise(&p) + 0.5)) * (1. - 0.15 * c);
			if (k >= 45) {
				x = k == 45 ? STAR_X : FIXED_X;
				y = k == 45 ? STAR_Y : FIXED_Y;
				a = 0.6;
			} else if (hypot(x - STAR_X, y - STAR_Y) < 24 || hypot(x - FIXED_X, y - FIXED_Y) < 24)
				continue;
			if (k < 46) {
				x += dx + c * cx;
				y += dy + c * cy;
			}
			for (int v = MAX(0, y - 9); v < MIN(H, y + 10); v++)
				for (int u = MAX(0, x - 9); u < MIN(W, x + 10); u++)
					im[v * W + u] += a * exp(-((u - x) * (u - x) + (v - y) * (v - y)) / 4.);
		}
		for (int i = 0; i < W * H; i++) {
			double v = CLAMP(im[i], 0.001, 0.95);
			if (type == DATA_FLOAT)
				f->fpdata[c][i] = (float)v;
			else
				f->pdata[c][i] = (WORD)(v * 65535. + 0.5);
		}
		g_free(im);
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* the disk cache of the history lies in dir and goes when the process ends */
static void remove_dir(void) {
	g_rmdir(dir);
}

static void setup(void) {
	/* a folder of its own, for the temporary files too: those of the wavelets
	 * have fixed names, and tests run at the same time */
	const char *tmp = g_getenv("TMPDIR");	/* g_get_tmp_dir() would keep its first answer */
	dir = g_build_filename(tmp && *tmp ? tmp : "/tmp", "siril-edits-XXXXXX", NULL);
	cr_assert(g_mkdtemp(dir));
	atexit(remove_dir);
	g_setenv("TMPDIR", dir, TRUE);
	old_dir = g_get_current_dir();
	cr_assert_eq(g_chdir(dir), 0);
	cr_assert_eq(g_mkdir(SUBDIR, 0700), 0);
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(dir);
	com.headless = FALSE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 256;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	siril_initialize_rng();
	processing_system_init();
	said = g_string_new(NULL);
	heard = g_string_new(NULL);
	gui_iface.log_message = listen;
	com.wd = g_strdup(dir);
}

static void teardown(void) {
	processing_system_shutdown();
	cr_assert_eq(g_chdir(dir), 0);
	g_rmdir(SUBDIR);
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d)))
		g_unlink(name);
	if (d)
		g_dir_close(d);
	cr_assert_eq(g_chdir(old_dir), 0);
	g_rmdir(dir);
}

/* ---- what is compared --------------------------------------------------- */

typedef struct {
	int id, x, y;
	long rx, ry, nb;
	data_type type;
	void *px;
	guint8 mbits, lbits;
	gsize mlen, llen;
	void *mask, *lmask;
} layer_state;

typedef struct {
	int n;
	guint cw, ch;
	layer_state l[4];
	GString *history;
} state;

static void *copy_mask(const void *data, guint8 bitpix, gsize n, gsize *len) {
	*len = data ? n * (bitpix / 8) : 0;
	return data ? g_memdup2(data, *len) : NULL;
}

static state *look(void) {
	state *s = g_new0(state, 1);
	GSList one = { NULL, NULL };
	flis_layer_t plain = { 0 };
	gboolean layered = com.uniq && com.uniq->layers;
	plain.item_id = -1;
	plain.fit = gfit;
	one.data = &plain;
	if (layered) {
		s->cw = com.uniq->canvas_w;
		s->ch = com.uniq->canvas_h;
	}
	for (GSList *q = layered ? com.uniq->layers : &one; q; q = q->next) {
		flis_layer_t *lay = q->data;
		const fits *f = lay->fit;
		layer_state *l = &s->l[s->n++];
		l->id = lay->item_id;
		l->x = lay->position_x;
		l->y = lay->position_y;
		l->rx = f->rx;
		l->ry = f->ry;
		l->nb = f->naxes[2];
		l->type = f->type;
		gsize n = f->rx * f->ry;
		l->px = f->type == DATA_FLOAT ? g_memdup2(f->fdata, n * l->nb * sizeof(float)) : g_memdup2(f->data, n * l->nb * sizeof(WORD));
		if (f->mask) {
			l->mbits = f->mask->bitpix;
			l->mask = copy_mask(f->mask->data, f->mask->bitpix, n, &l->mlen);
		}
		if (lay->lmask) {
			l->lbits = lay->lmask->bitpix;
			l->lmask = copy_mask(lay->lmask->data, lay->lmask->bitpix, lay->lmask->w * lay->lmask->h, &l->llen);
		}
	}
	s->history = g_string_new(NULL);
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		g_string_append_printf(s->history, "%ld %s %s\n", (long)r->record_id, r->op_id, r->params ? r->params : "");
	}
	if (a)
		g_ptr_array_unref(a);
	return s;
}

static void forget(state *s) {
	for (int i = 0; i < s->n; i++) {
		g_free(s->l[i].px);
		g_free(s->l[i].mask);
		g_free(s->l[i].lmask);
	}
	g_string_free(s->history, TRUE);
	g_free(s);
}

/* Two single precision steps of a value near 1: less than anything a user
 * could see, more than what another order of the same roundings gives (the
 * existing tests of the cascades allow it too).  16 bits: exact. */
#define TOLERANCE 2.4e-7

/* A mask is stored as 32-bit floats in a file, whatever its depth was: after a
 * file only its values are compared. */
static gboolean any_depth;

static double mask_value(const void *m, gsize i, guint8 bits) {
	return bits == 8 ? ((const guint8 *)m)[i] / 255. : bits == 16 ? ((const WORD *)m)[i] / 65535. : ((const float *)m)[i];
}

static gchar *mask_difference(const char *what, const void *a, gsize na, guint8 ba, const void *b, gsize nb, guint8 bb) {
	if (any_depth && ba && bb && ba != bb && na / (ba / 8) == nb / (bb / 8)) {
		gsize n = na / (ba / 8), bad = 0;
		for (gsize i = 0; i < n; i++)
			bad += !(fabs(mask_value(a, i, ba) - mask_value(b, i, bb)) <= 1e-6);
		return bad ? g_strdup_printf("%s: %zu pixels differ", what, bad) : NULL;
	}
	if (na != nb || ba != bb)
		return g_strdup_printf("%s of %zu bytes with %d bits, expected %zu with %d", what, na, ba, nb, bb);
	gsize bad = 0;
	for (gsize i = 0; i < na / MAX(1, ba / 8); i++)
		bad += ba == 32 ? !(fabsf(((const float *)a)[i] - ((const float *)b)[i]) <= TOLERANCE)
		                : memcmp((const char *)a + i * (ba / 8), (const char *)b + i * (ba / 8), ba / 8) != 0;
	return bad ? g_strdup_printf("%s: %zu pixels differ", what, bad) : NULL;
}

/* NULL if equal, otherwise the first difference in words. */
static gchar *difference(const state *a, const state *want, gboolean places, gboolean masks) {
	if (a->n != want->n)
		return g_strdup_printf("%d layers, expected %d", a->n, want->n);
	for (int i = 0; i < a->n; i++) {
		const layer_state *l = &a->l[i], *w = &want->l[i];
		if (l->rx != w->rx || l->ry != w->ry || l->nb != w->nb || l->type != w->type)
			return g_strdup_printf("layer %d is %ldx%ldx%ld (type %d), expected %ldx%ldx%ld (type %d)",
					i, l->rx, l->ry, l->nb, l->type, w->rx, w->ry, w->nb, w->type);
		if (places && (l->x != w->x || l->y != w->y))
			return g_strdup_printf("layer %d is at %d,%d, expected %d,%d", i, l->x, l->y, w->x, w->y);
		gsize n = l->rx * l->ry * l->nb, bad = 0;
		double max = 0.;
		for (gsize k = 0; k < n; k++) {
			double d = l->type == DATA_FLOAT ? fabs((double)((float *)l->px)[k] - ((float *)w->px)[k])
			                                 : abs(((WORD *)l->px)[k] - ((WORD *)w->px)[k]) / 65535.;
			if (!(d <= (l->type == DATA_FLOAT ? TOLERANCE : 0.))) {
				bad++;
				max = MAX(max, d);
			}
		}
		if (bad)
			return g_strdup_printf("layer %d: %zu of %zu pixels differ, up to %.3g", i, bad, n, max);
		if (masks) {
			gchar *m = mask_difference("the mask", l->mask, l->mlen, l->mbits, w->mask, w->mlen, w->mbits);
			if (!m)
				m = mask_difference("the layer mask", l->lmask, l->llen, l->lbits, w->lmask, w->llen, w->lbits);
			if (m)
				return m;
		}
	}
	if (places && (a->cw != want->cw || a->ch != want->ch))
		return g_strdup_printf("the canvas is %ux%u, expected %ux%u", a->cw, a->ch, want->cw, want->ch);
	return NULL;
}

/* ---- running ------------------------------------------------------------ */

static void do_command(const char *line) {
	int r = processcommand(line, TRUE);
	cr_assert_eq(r, CMD_OK, "setup: \"%s\" failed with %d", line, r);
}

/* "!<operation> <parameters>": an operation that only a dialog starts, run by
 * the worker the dialog uses, with the parameters the dialog hands over. */
static void do_dialog(const char *line) {
	gchar **w = g_strsplit(line + 1, " ", 2);
	const op_descriptor *op = op_descriptor_by_id(w[0]);
	cr_assert(op && op->deserialize, "setup: no operation %s", w[0]);
	struct generic_img_args *a = calloc(1, sizeof(*a));
	a->fit = gfit;
	a->op = op;
	a->max_threads = com.max_thread;
	a->user = op->deserialize(w[1], op->version);
	cr_assert(a->user, "setup: %s", line);
	a->command = TRUE;
	a->command_updates_gfit = TRUE;
	cr_assert(start_in_new_thread(generic_image_worker, a));
	cr_assert_eq(GPOINTER_TO_INT(waiting_for_thread()), 0, "setup: %s", line);
	g_strfreev(w);
}

static void do_steps(const char *const *steps, const char *geometry) {
	for (; *steps; steps++) {
		const char *line = !strcmp(*steps, "GEOMETRY") ? geometry : *steps;
		if (*line == '!')
			do_dialog(line);
		else
			do_command(line);
	}
}

static gint64 record_of(const char *op_id, int rank) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (!strcmp(r->op_id, op_id) && --rank == 0)
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	return id;
}

static gint64 step_id(const char *op_id, const char *rank) {
	gint64 id = record_of(op_id, atoi(rank));
	cr_assert_neq(id, 0, "setup: the history has no %s number %s", op_id, rank);
	return id;
}

/* The parameters of this step with one of them changed, as a command */
static gchar *changed(gint64 id, const char *setting) {
	GString *line = g_string_new(NULL);
	gchar **k = g_strsplit(setting, "=", 2);
	gboolean found = FALSE;
	GPtrArray *a = nde_history_snapshot(NULL);
	g_string_printf(line, "flis_amend %ld \"", (long)id);
	for (guint i = 0; i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (r->record_id != id)
			continue;
		gchar **p = g_strsplit(r->params, ";", -1);
		for (int j = 0; p[j]; j++) {
			gboolean this = g_str_has_prefix(p[j], k[0]) && p[j][strlen(k[0])] == '=';
			found |= this;
			g_string_append_printf(line, "%s%s", j ? ";" : "", this ? setting : p[j]);
		}
		cr_assert(found, "setup: no \"%s\" in %s", k[0], r->params);
		g_strfreev(p);
	}
	g_ptr_array_unref(a);
	g_strfreev(k);
	return g_string_free(g_string_append_c(line, '"'), FALSE);
}

static void do_edit(const char *edit) {
	gchar *line = NULL;
	gchar **w = g_strsplit(edit, " ", 6);
	if (!strcmp(w[0], "amend"))
		line = g_strdup_printf("flis_amend %ld \"%s\"", (long)step_id(w[1], w[2]), w[3]);
	else if (!strcmp(w[0], "delete"))
		line = g_strdup_printf("flis_hist_delete %ld", (long)step_id(w[1], w[2]));
	else if (!strcmp(w[0], "move"))	/* move <op> <rank> -before|-after <op> <rank> */
		line = g_strdup_printf("flis_hist_move %ld %s=%ld", (long)step_id(w[1], w[2]), w[3], (long)step_id(w[4], w[5]));
	else if (!strcmp(w[0], "insert")) {	/* insert <op> <rank> <command>: the command before that step */
		gchar **i = g_strsplit(edit, " ", 4);
		gchar *at = g_strdup_printf("flis_editat %ld", (long)step_id(i[1], i[2]));
		if (processcommand(at, TRUE) == CMD_OK) {
			processcommand(i[3], TRUE);
			line = g_strdup("flis_editat done");
		} else
			line = g_strdup("flis_editat cancel");
		g_free(at);
		g_strfreev(i);
	}
	else if (!strcmp(w[0], "change"))	/* change <op> <rank> <key>=<value>: only this value */
		line = changed(step_id(w[1], w[2]), w[3]);
	else if (!strcmp(w[0], "also")) {	/* not an edit: what the user does in between */
		const char *what = edit + strlen("also ");
		if (!strcmp(what, "!other m.fit"))
			write_image("m.fit", 1, DATA_FLOAT, 5, 5, 0, 0, 0.3);
		else if (!strcmp(what, "!no m.fit"))
			cr_assert_eq(g_unlink("m.fit"), 0);
		else if (!strcmp(what, "!other op.fit"))
			write_image("op.fit", gfit->naxes[2], gfit->type, 5, 5, 0, 0, 0.3);
		else if (!strcmp(what, "!no op.fit"))
			cr_assert_eq(g_unlink("op.fit"), 0);
		else
			do_command(what);
		g_strfreev(w);
		return;
	}
	else if (!strcmp(w[0], "select"))	/* not an edit: the user selects something else */
		line = g_strdup(!strcmp(w[1], "nothing") ? "boxselect -clear" : edit + strlen("select "));
	else
		line = g_strdup(edit);
	processcommand(line, TRUE);	/* a refusal is judged by what was said */
	g_strfreev(w);
	g_free(line);
}

/* ---- the documents ------------------------------------------------------ */

enum { PLAIN = 1, LAYERED = 2, MONO = 4, RGB = 8, REOPENED = 16, U16 = 32 };
enum { REFUSAL_OK = 1, ONLY_LAYERED = 2, ONLY_PLAIN = 4, ONLY_RGB = 8, ONLY_U16 = 16, NO_REOPEN = 32, ONLY_32 = 128, ONLY_MONO = 256, MASK_MAY_GO = 512,
	FEW = 1024,		/* five of the 16 documents: each property of a document occurs */
	HEADER = 2048,		/* the images have the usual keywords, and those are compared too */
	BACK = 4096,		/* the edits end where they began: compared with the image before them */
	FILES = 8192,	/* the edits change files on the disk: write them again */
	NO_OPTICS = 16384 };	/* do not compare the focal length and the pixel size */

static const char *doc_name(int d) {
	static char b[80];
	g_snprintf(b, sizeof b, "%s, %s, %d bits%s", d & PLAIN ? "plain" : "layered", d & RGB ? "RGB" : "mono",
			d & U16 ? 16 : 32, d & REOPENED ? ", history from a file" : "");
	return b;
}

static void write_images(int d) {
	int nb = d & RGB ? 3 : 1;
	data_type t = d & U16 ? DATA_USHORT : DATA_FLOAT;
	write_image("a.fit", nb, t, 0, 0, 0, 0, 0.06);
	write_image("b.fit", nb, t, 3, 2, 2, -1, 0.09);
	write_image("shifted.fit", nb, t, 0, 0, 3, -2, 0.06);
	write_image("m.fit", 1, DATA_FLOAT, 0, 0, 0, 0, 0.2);
	write_image("op.fit", nb, t, 1, 1, 0, 0, 0.12);
	cr_assert(g_file_set_contents("list.lst", "P 20 20 H\nP 60 70 C\n", -1, NULL));
}

/* What a camera and a plate solver write */
static void add_keywords(const char *name, const char *row_order) {
	fitsfile *f = NULL;
	int st = 0;
	double focal = 500., px = 3.76, ra = 83.8, dec = -5.4, scale = -px / focal * 180. / M_PI / 1000., ma = -scale, x = 90., y = 60., rot = 0.1, one = 1., exp = 120.;
	double minus = -rot;
	fits_open_diskfile(&f, name, READWRITE, &st);
	fits_update_key(f, TDOUBLE, "FOCALLEN", &focal, NULL, &st);
	fits_update_key(f, TDOUBLE, "XPIXSZ", &px, NULL, &st);
	fits_update_key(f, TDOUBLE, "YPIXSZ", &px, NULL, &st);
	fits_update_key(f, TDOUBLE, "EXPTIME", &exp, NULL, &st);
	fits_update_key(f, TSTRING, "OBJECT", "M 42", NULL, &st);
	fits_update_key(f, TSTRING, "FILTER", "Ha", NULL, &st);
	fits_update_key(f, TSTRING, "TELESCOP", "Refractor", NULL, &st);
	fits_update_key(f, TSTRING, "DATE-OBS", "2026-01-02T03:04:05.000", NULL, &st);
	if (row_order)
		fits_update_key(f, TSTRING, "ROWORDER", (void *)row_order, NULL, &st);
	fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN", NULL, &st);
	fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN", NULL, &st);
	fits_update_key(f, TSTRING, "CUNIT1", "deg", NULL, &st);
	fits_update_key(f, TSTRING, "CUNIT2", "deg", NULL, &st);
	fits_update_key(f, TDOUBLE, "CRPIX1", &x, NULL, &st);
	fits_update_key(f, TDOUBLE, "CRPIX2", &y, NULL, &st);
	fits_update_key(f, TDOUBLE, "CRVAL1", &ra, NULL, &st);
	fits_update_key(f, TDOUBLE, "CRVAL2", &dec, NULL, &st);
	fits_update_key(f, TDOUBLE, "CDELT1", &scale, NULL, &st);
	fits_update_key(f, TDOUBLE, "CDELT2", &ma, NULL, &st);
	fits_update_key(f, TDOUBLE, "PC1_1", &one, NULL, &st);
	fits_update_key(f, TDOUBLE, "PC1_2", &minus, NULL, &st);
	fits_update_key(f, TDOUBLE, "PC2_1", &rot, NULL, &st);
	fits_update_key(f, TDOUBLE, "PC2_2", &one, NULL, &st);
	fits_close_file(f, &st);
	cr_assert_eq(st, 0, "setup: keywords of %s: %d", name, st);
}

/* The headers of a saved document: of the file and of each layer, without what
 * says when and how it was written.  The keys are "<layer> <keyword>". */
static GHashTable *header(const char *name) {
	static const char *const skip[] = { "DATE", "HISTORY", "COMMENT", "", "CHECKSUM", "DATASUM", "PIXHASH", "EXTEND", NULL };
	fitsfile *f = NULL;
	int st = 0, hdus = 0, layer = 0;
	GHashTable *t = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);
	fits_open_diskfile(&f, name, READONLY, &st);
	fits_get_num_hdus(f, &hdus, &st);
	for (int h = 1; h <= hdus && !st; h++) {
		char type[FLEN_VALUE] = "";
		int n = 0;
		fits_movabs_hdu(f, h, NULL, &st);
		fits_read_key(f, TSTRING, "FLIS_TYPE", type, NULL, &st);
		if (st == KEY_NO_EXIST)
			st = 0;
		if (h > 1 && strcmp(type, "LAYER"))
			continue;
		fits_get_hdrspace(f, &n, NULL, &st);
		for (int i = 1; i <= n && !st; i++) {
			char key[FLEN_KEYWORD], value[FLEN_VALUE], comment[FLEN_COMMENT];
			fits_read_keyn(f, i, key, value, comment, &st);
			if (!g_strv_contains(skip, key))
				g_hash_table_insert(t, h == 1 ? g_strdup(key) : g_strdup_printf("layer %d %s", layer, key), g_strdup(value));
		}
		layer += h > 1;
	}
	fits_close_file(f, &st);
	cr_assert_eq(st, 0, "setup: header of %s: %d", name, st);
	return t;
}

static gboolean same_value(const char *a, const char *b) {
	char *ea, *eb;
	if (!a || !b)
		return a == b;
	double x = g_ascii_strtod(a, &ea), y = g_ascii_strtod(b, &eb);
	return !strcmp(a, b) || (ea != a && eb != b && !*g_strchug(ea) && !*g_strchug(eb) &&
			fabs(x - y) <= 1e-9 + 1e-6 * MAX(fabs(x), fabs(y)));
}

/* NULL if both are the same, else what differs */
static gchar *header_difference(const char *name, const char *wanted, gboolean canvas, gboolean optics) {
	GHashTable *a = header(name), *b = header(wanted);
	for (int i = 0; !canvas && i < 2; i++) {
		static const char *const size[2][2] = { { "CANVASW", "CANVASH" }, { "FLISSIZX", "FLISSIZY" } };
		for (int j = 0; j < 2; j++) {
			g_hash_table_remove(a, size[i][j]);
			g_hash_table_remove(b, size[i][j]);
		}
	}
	for (int i = 0; !optics && i < 12; i++) {
		static const char *const keys[] = { "FOCALLEN", "XPIXSZ", "YPIXSZ" };
		gchar *key = g_strdup_printf("layer %d %s", i / 3, keys[i % 3]);
		g_hash_table_remove(a, key);
		g_hash_table_remove(b, key);
		g_free(key);
	}
	GString *out = g_string_new(NULL);
	GHashTableIter i;
	gpointer k, v;
	g_hash_table_iter_init(&i, b);
	while (g_hash_table_iter_next(&i, &k, &v)) {
		const char *have = g_hash_table_lookup(a, k);
		if (!same_value(have, v))
			g_string_append_printf(out, " %s is %s, expected %s;", (char *)k, have ? have : "missing", (char *)v);
	}
	g_hash_table_iter_init(&i, a);
	while (g_hash_table_iter_next(&i, &k, &v))
		if (!g_hash_table_contains(b, k))
			g_string_append_printf(out, " %s is %s, expected none;", (char *)k, (char *)v);
	g_hash_table_unref(a);
	g_hash_table_unref(b);
	return g_string_free(out, !out->len);
}

/* a.fit alone, or a.fit below b.fit with b.fit active */
static void open_document(int d, const char *file) {
	memset(&com.selection, 0, sizeof com.selection);
	gchar *cd = g_strdup_printf("cd \"%s\"", dir);
	do_command(cd);
	g_free(cd);
	do_command("setfindstar reset");
	do_command("setcpu 2");
	do_command(d & U16 ? "set16bits" : "set32bits");
	gchar *load = g_strdup_printf("load %s", file ? file : "a.fit");
	do_command(load);
	g_free(load);
	if (d & LAYERED) {
		do_command("flis_promote -name=A");
		do_command("flis_addlayer b.fit -name=B");
		do_command("flis_active_layer B");
	}
}

static void reopen(const char *name) {
	gchar *save = g_strdup_printf("save %s -flis", name), *load = g_strdup_printf("load %s", name);
	int active = com.uniq->layers ? flis_active_layer()->item_id : 0;
	do_command(save);
	do_command(load);
	if (active) {
		gchar *a = g_strdup_printf("flis_active_layer %d", active);
		do_command(a);
		g_free(a);
	}
	g_free(save);
	g_free(load);
}

typedef struct {
	const char *file;			/* the image of a plain document, default a.fit */
	const char *const *steps;	/* what the user did; "GEOMETRY" stands for each of geometries */
	const char *const *edits;	/* what the user then changes in the history */
	const char *const *want;	/* the steps that this history means; NULL: the original ones */
	const char *const *geometries;
	int flags;
	const char *row_order;		/* keyword ROWORDER of the images, with HEADER */
} edit_case;

#define LIST(...) (const char *const[]) { __VA_ARGS__, NULL }

/* One case on one document; NULL if right */
static gchar *run_one(const edit_case *c, int d, const char *geometry) {
	any_depth = (d & REOPENED) != 0;
	gboolean plain_file = (d & PLAIN) && (d & REOPENED);	/* a plain image comes back as a document of one layer */
	if (c->flags & FILES)
		write_images(d);
	open_document(d, d & PLAIN ? c->file : NULL);
	do_steps(c->steps, geometry);
	state *before = look();
	if (d & REOPENED) {
		reopen("before.fit");
		state *s = look();
		gchar *e = difference(s, before, !plain_file, FALSE);
		if (e)
			return g_strdup_printf("setup: the file gives another image: %s", e);
		forget(before);
		before = s;
	}

	gboolean refused = FALSE, edited = FALSE;
	GString *all = g_string_new(NULL);
	for (const char *const *e = c->edits; *e && !refused; e++) {
		state *s = look();
		g_string_truncate(said, 0);
		do_edit(*e);
		g_string_append(all, said->str);
		state *t = look();
		if (!g_str_has_prefix(*e, "also") && !g_str_has_prefix(*e, "select") && !g_str_has_prefix(*e, "flis_active_layer") && !strcmp(s->history->str, t->history->str)) {
			/* an edit that changes nothing in the history was refused */
			refused = TRUE;
			gchar *r = difference(t, s, TRUE, TRUE);
			if (r)
				return g_strdup_printf("\"%s\" was not done, but the image changed: %s", *e, r);
			if (!said->len)
				return g_strdup_printf("\"%s\" was not done and nothing was said", *e);
			if (edited)	/* the image is neither the first one nor what the history should give */
				return g_strdup_printf("\"%s\" was refused after another edit was done: %s", *e, g_strstrip(said->str));
			if (!(c->flags & REFUSAL_OK))
				return g_strdup_printf("\"%s\" was refused: %s", *e, g_strstrip(said->str));
			printf("REFUSED (allowed): %s: %s\n", *e, said->str);
		} else if (strcmp(s->history->str, t->history->str))
			edited = TRUE;
		forget(s);
		forget(t);
	}
	if (refused)	/* pixels and history are those of before this edit, checked above */
		return NULL;

	state *got = look();
	if (c->flags & BACK) {
		gchar *w = difference(got, before, TRUE, TRUE);
		if (w)
			return w;
		reopen("after.fit");
		w = difference(look(), before, !(d & PLAIN), FALSE);
		return w ? g_strdup_printf("in the saved file: %s", w) : NULL;
	}
	if (c->flags & FILES)
		write_images(d);
	open_document(d, d & PLAIN ? c->file : NULL);
	do_steps(c->want ? c->want : c->steps, geometry);
	state *want = look();
	if (c->flags & HEADER)
		do_command("save want.fit -flis");
	gchar *e = difference(got, want, !plain_file, FALSE);
	if (e)
		return e;
	/* The masks that remain.  An edit that changes the size of the image may
	 * remove them with a message, see nde_commit_drop_masks(). */
	e = difference(got, want, !plain_file, TRUE);
	if (e && !((c->flags & MASK_MAY_GO) && !got->l[got->n - 1].mask && strstr(all->str, "has been removed")))
		return e;

	/* and all this again through a file */
	if (c->flags & FILES)
		write_images(d);
	open_document(d, d & PLAIN ? c->file : NULL);
	do_steps(c->steps, geometry);
	if (d & REOPENED)
		reopen("before.fit");
	for (const char *const *q = c->edits; *q; q++)
		do_edit(*q);
	reopen("after.fit");
	state *file = look();
	e = difference(file, want, !(d & PLAIN), FALSE);
	if (!e && (c->flags & HEADER))
		e = header_difference("after.fit", "want.fit", !plain_file, !(c->flags & NO_OPTICS));
	forget(file);
	forget(got);
	forget(want);
	forget(before);
	return e ? g_strdup_printf("in the saved file: %s", e) : NULL;
}

static void run_case(const edit_case *c) {
	static const char *const none[] = { "", NULL };
	int bad = 0, total = 0;
	GString *report = g_string_new(NULL);
	for (int kind = 0; kind < 16; kind++) {
		int d = (kind & 1 ? LAYERED : PLAIN) | (kind & 2 ? RGB : MONO) | (kind & 4 ? U16 : 0) | (kind & 8 ? REOPENED : 0);
		if (((c->flags & ONLY_LAYERED) && (d & PLAIN)) || ((c->flags & ONLY_PLAIN) && (d & LAYERED)) ||
				((c->flags & ONLY_RGB) && (d & MONO)) || ((c->flags & ONLY_MONO) && (d & RGB)) || ((c->flags & ONLY_U16) && !(d & U16)) ||
				((c->flags & FEW) && !strchr("abflo", 'a' + kind)) || ((c->flags & ONLY_32) && (d & U16)) || ((c->flags & NO_REOPEN) && (d & REOPENED)))
			continue;
		write_images(d);
		if (c->flags & HEADER) {
			add_keywords("a.fit", c->row_order);
			add_keywords("b.fit", c->row_order);
		}
		for (const char *const *g = c->geometries ? c->geometries : none; *g; g++) {
			gchar *e = run_one(c, d, *g);
			total++;
			if (e) {
				bad++;
				g_string_append_printf(report, "\n  %s%s%s: %s", doc_name(d), **g ? ", " : "", *g, e);
			}
		}
	}
	cr_assert_eq(bad, 0, "%d of %d documents are wrong:%s", bad, total, report->str);
}

#define CASE(suite, name, ...) \
	Test(suite, name) { \
		const edit_case c = { __VA_ARGS__ }; \
		run_case(&c); \
	}

/* Ten seconds on a loaded machine are not enough for the slowest; a case that
 * hangs must not stop the suite. */
#define SUITE(name) TestSuite(name, .init = setup, .fini = teardown, .timeout = 100)

#define MASK "mask_from_lum -bitdepth=32"
#define MASK8 "mask_from_channel -channel=0 -bitdepth=8"
#define ALL_GEOMETRIES LIST("mirrorx", "mirrory", "crop 20 15 150 110", "rotatePi", "rotate 90", "binxy 2", "resample 0.5")
#define FEW_GEOMETRIES LIST("mirrorx", "crop 20 15 150 110", "rotate 90")

#define OTHER_STARS "setfindstar -sigma=0.5 -radius=5 -roundness=0.6 -relax=on"
#define STRICT_STARS "setfindstar -sigma=20 -roundness=0.9 -minbeta=5 -moffat"
#define BARRIER "wavelet 3 1", "wrecons 1.2 1 1"		/* cannot be repeated: "permanently" Tier B, NDE.rst */

/* ---- RPL-9: a geometry step before one that moves the layers with the canvas */
/* The help of the canvas commands: "every layer's centre is rotated around the
 * old canvas centre", "every layer's vertical position is reflected across the
 * canvas centre".  Where the layer lands depends on its size at that moment, so
 * the from-scratch result of the general rule is also what the help says. */
SUITE(nde_edits_canvas);

#define PLACED "flis_setposition B 30 20"
#define CANVAS_STEPS LIST("flis_canvas_rotate 90", "flis_canvas_rotate 180", "flis_canvas_rotate 270", "flis_canvas_mirrorx", "flis_canvas_mirrory")
#define ON_LAYERS (ONLY_LAYERED | FEW)

CASE(nde_edits_canvas, delete_a_crop,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(PLACED, "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, change_the_size_of_a_crop,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=10;y=5;w=91;h=72"),
	.want = LIST(PLACED, "crop 10 5 91 72", "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, change_the_place_of_a_crop,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=61;y=45;w=50;h=30"),
	.want = LIST(PLACED, "crop 61 45 50 30", "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, crop_there_and_back,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=10;y=5;w=91;h=72", "amend geometry.crop 1 x=20;y=15;w=50;h=30"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, insert_a_crop,
	.steps = LIST(PLACED, "fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("insert arith.fmul 1 crop 20 15 50 30"),
	.want = LIST(PLACED, "crop 20 15 50 30", "fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS | REFUSAL_OK)	/* it is refused today, with a reason */

CASE(nde_edits_canvas, delete_a_resampling,
	.steps = LIST(PLACED, "resample 0.5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.resample 1"),
	.want = LIST(PLACED, "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, delete_a_binning,
	.steps = LIST(PLACED, "binxy 2", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.binning 1"),
	.want = LIST(PLACED, "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, delete_a_rotation_of_the_layer,
	.steps = LIST(PLACED, "rotate 90", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.rotation 1"),
	.want = LIST(PLACED, "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, two_canvas_steps_after_the_crop,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "flis_canvas_mirrorx", "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(PLACED, "GEOMETRY", "flis_canvas_mirrorx", "fmul 0.8"),
	.geometries = LIST("flis_canvas_rotate 90", "flis_canvas_mirrory", "flis_canvas_crop 10 5 150 120"), .flags = ON_LAYERS)

CASE(nde_edits_canvas, a_crop_before_and_one_after,
	.steps = LIST(PLACED, "crop 20 15 90 60", "GEOMETRY", "crop 5 6 40 30"),
	.edits = LIST("amend geometry.crop 1 x=10;y=5;w=101;h=72"),
	.want = LIST(PLACED, "crop 10 5 101 72", "GEOMETRY", "crop 5 6 40 30"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, the_bottom_layer,
	.steps = LIST(PLACED, "flis_active_layer A", "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(PLACED, "flis_active_layer A", "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, with_a_layer_mask,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "mask_from_lum -bitdepth=8 -layermask=B"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(PLACED, "GEOMETRY", "mask_from_lum -bitdepth=8 -layermask=B"),
	.geometries = LIST("flis_canvas_rotate 90", "flis_canvas_mirrorx"), .flags = ON_LAYERS)

/* right today, to stay so */
CASE(nde_edits_canvas, control_cropped_and_resized_canvas,
	.steps = LIST(PLACED, "crop 20 15 50 30", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=10;y=5;w=91;h=72"),
	.want = LIST(PLACED, "crop 10 5 91 72", "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("flis_canvas_crop 10 5 150 120", "flis_canvas_resize -w=300 -h=250 -dx=11 -dy=7"), .flags = ON_LAYERS)

/* the same corner: whether the typed place or the move is kept when the corner changes is not settled */
CASE(nde_edits_canvas, control_a_place_typed_after_the_crop,
	.steps = LIST(PLACED, "crop 20 15 50 30", "flis_setposition B 5 6", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=20;y=15;w=91;h=72"),
	.want = LIST(PLACED, "crop 20 15 91 72", "flis_setposition B 5 6", "fmul 0.8"), .flags = ON_LAYERS)

CASE(nde_edits_canvas, control_only_pixels_before_it,
	.steps = LIST(PLACED, "fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(PLACED, "fmul 0.5", "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, control_a_flip_before_it,
	.steps = LIST(PLACED, "mirrorx", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete geometry.mirrorx 1"),
	.want = LIST(PLACED, "GEOMETRY", "fmul 0.8"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

CASE(nde_edits_canvas, control_a_crop_after_it,
	.steps = LIST(PLACED, "GEOMETRY", "crop 20 15 50 30"),
	.edits = LIST("amend geometry.crop 1 x=10;y=5;w=91;h=72"),
	.want = LIST(PLACED, "GEOMETRY", "crop 10 5 91 72"),
	.geometries = CANVAS_STEPS, .flags = ON_LAYERS)

/* ---- RPL-10: the registration of the layers is deleted ------------------ */
/* Without the registration the layers are where they were before it, and the
 * canvas has the size it had.  Mono, as in the registration tests of batch 3. */
SUITE(nde_edits_registration);

#define REG(how) "flis_register_layers -method=" how
#define ON_MONO_LAYERS (ONLY_LAYERED | ONLY_MONO)
#define METHODS LIST(REG("global -ref=A"), REG("2pass -ref=A"), REG("dft -ref=A"))
#define PATTERN "boxselect 60 40 64 64"

CASE(nde_edits_registration, delete_it,
	.steps = LIST("fmul 0.9", PATTERN, "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST("fmul 0.9", "fmul 0.8"),
	.geometries = METHODS, .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_as_the_last_step,
	.steps = LIST(PATTERN, "GEOMETRY"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST(PATTERN),
	.geometries = METHODS, .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_with_a_layer_that_had_a_place,
	.steps = LIST("crop 20 15 150 110", "flis_setposition B 27 19", REG("global -ref=A"), "fmul 0.8"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST("crop 20 15 150 110", "flis_setposition B 27 19", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_where_the_other_layer_moved,
	.steps = LIST("fmul 0.9", PATTERN, REG("dft -ref=B"), "fmul 0.8"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST("fmul 0.9", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_with_the_reference_active,
	.steps = LIST("fmul 0.9", REG("global -ref=A"), "flis_active_layer A", "fmul 0.8"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST("fmul 0.9", "flis_active_layer A", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_with_a_crop_after_it,
	.steps = LIST(REG("global -ref=A"), "crop 20 15 150 110"),
	.edits = LIST("delete flis.register 1"),
	.want = LIST("crop 20 15 150 110"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, delete_it_and_change_a_step,
	.steps = LIST("fmul 0.9", REG("global -ref=A"), "fmul 0.8"),
	.edits = LIST("delete flis.register 1", "amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, control_delete_the_step_after_it,
	.steps = LIST("fmul 0.9", REG("global -ref=A"), "fmul 0.8"),
	.edits = LIST("delete arith.fmul 2"),
	.want = LIST("fmul 0.9", REG("global -ref=A")), .flags = ON_MONO_LAYERS)

CASE(nde_edits_registration, control_delete_the_step_before_it,
	.steps = LIST("fmul 0.9", REG("global -ref=A"), "fmul 0.8"),
	.edits = LIST("delete arith.fmul 1"),
	.want = LIST(REG("global -ref=A"), "fmul 0.8"), .flags = ON_MONO_LAYERS)

/* ---- RPL-11, RPL-22: the header ----------------------------------------- */
SUITE(nde_edits_header);

#define WITH_HEADER (HEADER | FEW)

CASE(nde_edits_header, amend,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "fmul 0.8"), .flags = WITH_HEADER)

CASE(nde_edits_header, delete,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("delete arith.fmul 2"),
	.want = LIST("fmul 0.9"), .flags = WITH_HEADER)

CASE(nde_edits_header, move,
	.steps = LIST("asinh 5", "gauss 1"),
	.edits = LIST("move filters.gauss 1 -before stretch.asinh 1"),
	.want = LIST("gauss 1", "asinh 5"), .flags = WITH_HEADER)

CASE(nde_edits_header, insert,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("insert arith.fmul 2 gauss 1"),
	.want = LIST("fmul 0.9", "gauss 1", "fmul 0.8"), .flags = WITH_HEADER)

CASE(nde_edits_header, amend_twice,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5", "amend arith.fmul 2 coeff=0.7"),
	.want = LIST("fmul 0.5", "fmul 0.7"), .flags = WITH_HEADER)

CASE(nde_edits_header, amend_with_a_mask,
	.steps = LIST("fmul 0.9", MASK8, "fmul 0.8 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", MASK8, "fmul 0.8 -mask"), .flags = WITH_HEADER)

/* not from the file but from the user; update_key makes no step of the history */
CASE(nde_edits_header, keywords_typed_by_the_user,
	.steps = LIST("fmul 0.9", "update_key FOCALLEN 750", "update_key XPIXSZ 2.9", "update_key YPIXSZ 2.9", "update_key OBJECT M43", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "update_key FOCALLEN 750", "update_key XPIXSZ 2.9", "update_key YPIXSZ 2.9", "update_key OBJECT M43", "fmul 0.8"),
	.flags = WITH_HEADER)

CASE(nde_edits_header, amend_before_a_geometry_step,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("mirrorx", "mirrory", "rotatePi", "rotate 90", "crop 20 15 150 110", "binxy 2", "resample 0.5"), .flags = WITH_HEADER)

CASE(nde_edits_header, amend_after_a_geometry_step,
	.steps = LIST("GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("GEOMETRY", "fmul 0.5"),
	.geometries = LIST("mirrorx", "mirrory", "rotatePi", "rotate 90", "crop 20 15 150 110", "binxy 2", "resample 0.5"), .flags = WITH_HEADER)

CASE(nde_edits_header, delete_a_binning_and_the_pixel_size,
	.steps = LIST("fmul 0.9", "binxy 2", "fmul 0.8"),
	.edits = LIST("delete geometry.binning 1"),
	.want = LIST("fmul 0.9", "fmul 0.8"), .flags = WITH_HEADER)

/* From here on without focal length and pixel size, so that RPL-11 does not
 * hide what the other keywords say: RPL-22, ROWORDER; and those of a geometry step. */
#define REST_OF_HEADER (WITH_HEADER | NO_OPTICS)
#define DELETE_GEOMETRY(name, op, command, order) \
	CASE(nde_edits_header, name, \
		.steps = LIST("fmul 0.9", command, "fmul 0.8"), .edits = LIST("delete " op " 1"), .want = LIST("fmul 0.9", "fmul 0.8"), \
		.flags = REST_OF_HEADER, .row_order = order)
DELETE_GEOMETRY(delete_a_flip, "geometry.mirrorx", "mirrorx", NULL)
DELETE_GEOMETRY(delete_a_flip_top_down, "geometry.mirrorx", "mirrorx", "TOP-DOWN")
DELETE_GEOMETRY(delete_a_flip_bottom_up, "geometry.mirrorx", "mirrorx", "BOTTOM-UP")
DELETE_GEOMETRY(delete_a_flip_that_makes_bottom_up, "geometry.mirrorx", "mirrorx -bottomup", "TOP-DOWN")
DELETE_GEOMETRY(delete_a_mirror, "geometry.mirrory", "mirrory", NULL)
DELETE_GEOMETRY(delete_half_a_turn, "geometry.rotation", "rotatePi", NULL)
DELETE_GEOMETRY(delete_a_quarter_turn, "geometry.rotation", "rotate 90", NULL)
DELETE_GEOMETRY(delete_a_crop, "geometry.crop", "crop 20 15 150 110", NULL)
DELETE_GEOMETRY(delete_a_binning, "geometry.binning", "binxy 2", NULL)
DELETE_GEOMETRY(delete_a_resampling, "geometry.resample", "resample 0.5", NULL)

CASE(nde_edits_header, amend_with_every_geometry_step,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5", "amend arith.fmul 2 coeff=0.7"),
	.want = LIST("fmul 0.5", "GEOMETRY", "fmul 0.7"),
	.geometries = LIST("mirrorx", "mirrory", "rotatePi", "rotate 90", "rotate 20", "crop 20 15 150 110", "binxy 2", "resample 0.5"), .flags = REST_OF_HEADER)

CASE(nde_edits_header, delete_one_of_two_flips,
	.steps = LIST("mirrorx", "fmul 0.9", "mirrorx"),
	.edits = LIST("delete geometry.mirrorx 1"),
	.want = LIST("fmul 0.9", "mirrorx"), .flags = REST_OF_HEADER)

CASE(nde_edits_header, amend_before_a_flip_top_down,
	.steps = LIST("fmul 0.9", "mirrorx", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "mirrorx", "fmul 0.8"), .flags = REST_OF_HEADER, .row_order = "TOP-DOWN")

CASE(nde_edits_header, amend_before_a_flip_bottom_up,
	.steps = LIST("fmul 0.9", "mirrorx", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", "mirrorx", "fmul 0.8"), .flags = REST_OF_HEADER, .row_order = "BOTTOM-UP")

CASE(nde_edits_header, insert_a_flip,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("insert arith.fmul 2 mirrorx"),
	.want = LIST("fmul 0.9", "mirrorx", "fmul 0.8"), .flags = REST_OF_HEADER | REFUSAL_OK, .row_order = "TOP-DOWN")

/* the comparison itself: without an edit the saved headers are the same, and
 * they have what this suite is about */
Test(nde_edits_header, control_without_an_edit) {
	for (int layered = 0; layered < 2; layered++) {
		int d = (layered ? LAYERED : PLAIN) | MONO;
		write_images(d);
		add_keywords("a.fit", "TOP-DOWN");
		for (int i = 0; i < 2; i++) {
			open_document(d, NULL);
			do_steps(LIST("fmul 0.9", "mirrory"), NULL);
			do_command(i ? "save two.fit -flis" : "save one.fit -flis");
		}
		gchar *e = header_difference("two.fit", "one.fit", TRUE, TRUE);
		cr_assert_null(e, "%s", e);
		GHashTable *h = header("one.fit");
		static const char *const keys[] = { "layer 0 FOCALLEN", "layer 0 XPIXSZ", "layer 0 YPIXSZ", "layer 0 OBJECT", "layer 0 CRVAL1", "layer 0 CRPIX1", "layer 0 ROWORDER", NULL };
		for (int i = 0; keys[i]; i++)
			cr_assert(g_hash_table_contains(h, keys[i]), "%s: no %s", doc_name(d), keys[i]);
	}
}

/* ---- RPL-13: a step of the mask is deleted ------------------------------ */
SUITE(nde_edits_mask_deleted);

#define LAST_MASK_STEP(name, op, command) \
	CASE(nde_edits_mask_deleted, name, .steps = LIST(MASK, command, "fmul 2 -mask", "fmul 0.9"), .edits = LIST("delete " op " 1"), \
		.want = LIST(MASK, "fmul 2 -mask", "fmul 0.9"), .flags = FEW)
LAST_MASK_STEP(the_last_one_invert, "mask.invert", "mask_invert")
LAST_MASK_STEP(the_last_one_blur, "mask.blur", "mask_blur -r=3")
LAST_MASK_STEP(the_last_one_multiply, "mask.multiply", "mask_fmul 0.5")
LAST_MASK_STEP(the_last_one_threshold, "mask.threshold", "mask_threshold -lo=0.2 -hi=0.5")
LAST_MASK_STEP(the_last_one_feather, "mask.feather", "mask_feather -dist=3")
LAST_MASK_STEP(the_last_one_bitpix, "mask.bitpix", "mask_bitpix 8")

CASE(nde_edits_mask_deleted, the_last_one_and_then_other_edits,
	.steps = LIST(MASK, "mask_invert", "fmul 2 -mask", "fmul 0.9"),
	.edits = LIST("delete mask.invert 1", "amend arith.fmul 1 coeff=1.5", "delete arith.fmul 2"),
	.want = LIST(MASK, "fmul 1.5 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, two_steps_one_after_the_other,
	.steps = LIST(MASK, "mask_blur -r=2", "mask_invert", "fmul 2 -mask"),
	.edits = LIST("delete mask.invert 1", "delete mask.blur 1"),
	.want = LIST(MASK, "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, the_last_one_of_an_8_bit_mask,
	.steps = LIST("fmul 0.9", MASK8, "mask_invert", "fmul 2 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST("fmul 0.9", MASK8, "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, one_between_two_uses,
	.steps = LIST(MASK, "fmul 2 -mask", "mask_invert", "fmul 1.5 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST(MASK, "fmul 2 -mask", "fmul 1.5 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, the_last_one_before_a_geometry_step,
	.steps = LIST(MASK, "mask_invert", "mirrorx", "fmul 2 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST(MASK, "mirrorx", "fmul 2 -mask"), .flags = FEW)

/* the masked step then has no mask; what the command does without one, or a refusal */
CASE(nde_edits_mask_deleted, the_step_that_made_the_mask,
	.steps = LIST("fmul 0.9", MASK, "fmul 2 -mask"),
	.edits = LIST("delete mask.from_luminance 1"),
	.want = LIST("fmul 0.9", "fmul 2 -mask"), .flags = FEW | REFUSAL_OK)

CASE(nde_edits_mask_deleted, a_layer_mask,
	.steps = LIST("mask_from_lum -bitdepth=8 -layermask=B", "fmul 0.9"),
	.edits = LIST("delete mask.from_luminance 1"),
	.want = LIST("fmul 0.9"), .flags = FEW | ONLY_LAYERED | REFUSAL_OK)

CASE(nde_edits_mask_deleted, control_one_in_the_middle,
	.steps = LIST(MASK, "mask_invert", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST(MASK, "mask_blur -r=2", "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, control_one_after_the_last_use,
	.steps = LIST(MASK, "fmul 2 -mask", "mask_invert"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST(MASK, "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_mask_deleted, control_amended_instead,
	.steps = LIST(MASK, "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=5"),
	.want = LIST(MASK, "mask_blur -r=5", "fmul 2 -mask"), .flags = FEW)

/* ---- RPL-14: what depends on the edited step is behind a barrier -------- */
/* NDE.rst, "Barriers": "replay begins there instead of the baseline, so
 * everything after it stays editable". */
SUITE(nde_edits_barrier);

CASE(nde_edits_barrier, a_step_of_the_mask,
	.steps = LIST(BARRIER, MASK, "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=6"),
	.want = LIST(BARRIER, MASK, "mask_blur -r=6", "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_barrier, a_deleted_step_of_the_mask,
	.steps = LIST(BARRIER, MASK, "mask_invert", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST(BARRIER, MASK, "mask_blur -r=2", "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_barrier, a_step_of_the_mask_there_and_back,
	.steps = LIST("fmul 0.9", BARRIER, MASK, "mask_blur -r=2", "fmul 2 -mask", "fmul 0.8"),
	.edits = LIST("amend mask.blur 1 radius=6", "amend mask.blur 1 radius=2"), .flags = FEW)

CASE(nde_edits_barrier, a_barrier_and_a_step_before_the_mask,
	.steps = LIST(BARRIER, "fmul 0.9", MASK, "fmul 2 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(BARRIER, "fmul 0.5", MASK, "fmul 2 -mask"), .flags = FEW)

#define TINTS "flis_settint A 1 0 0", "flis_settint B 0 0 1"
#define BARRIER_ON_A "flis_active_layer A", BARRIER, "flis_active_layer B"

CASE(nde_edits_barrier, layers_match_with_a_barrier_on_the_other_layer,
	.steps = LIST(TINTS, BARRIER_ON_A, "fmul 0.9", "flis_layers_match", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(TINTS, BARRIER_ON_A, "fmul 0.5", "flis_layers_match", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_barrier, layers_match_with_a_barrier_on_the_edited_layer,
	.steps = LIST(TINTS, BARRIER, "fmul 0.9", "flis_layers_match", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(TINTS, BARRIER, "fmul 0.5", "flis_layers_match", "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_barrier, registration_with_a_barrier_on_the_other_layer,
	.steps = LIST(BARRIER_ON_A, "crop 20 15 150 110", REG("global -ref=B"), "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=8;y=10;w=170;h=125"),
	.want = LIST(BARRIER_ON_A, "crop 8 10 170 125", REG("global -ref=B"), "fmul 0.8"), .flags = ON_MONO_LAYERS)

CASE(nde_edits_barrier, flattened_with_a_barrier_on_the_other_layer,
	.steps = LIST(BARRIER_ON_A, "fmul 0.9", "flis_setblend B SCREEN", "flis_flatten", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(BARRIER_ON_A, "fmul 0.5", "flis_setblend B SCREEN", "flis_flatten", "fmul 0.8"), .flags = ON_LAYERS)

CASE(nde_edits_barrier, control_a_step_after_it,
	.steps = LIST(BARRIER, "fmul 0.9", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(BARRIER, "fmul 0.5", "fmul 0.8"), .flags = FEW)

CASE(nde_edits_barrier, control_layers_match_without_a_barrier,
	.steps = LIST(TINTS, "fmul 0.9", "flis_layers_match", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(TINTS, "fmul 0.5", "flis_layers_match", "fmul 0.8"), .flags = ON_MONO_LAYERS)

/* "Records before the last barrier are frozen" */
CASE(nde_edits_barrier, control_a_step_before_it_is_refused,
	.steps = LIST("fmul 0.9", BARRIER, "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("fmul 0.5", BARRIER, "fmul 0.8"), .flags = FEW | REFUSAL_OK)

/* ---- RPL-15: the mask comes from a file --------------------------------- */
SUITE(nde_edits_mask_file);

#define FROM_FILE LIST("mask_from_channel -channel=0 -filename=m.fit", "mask_from_lum -filename=m.fit", "mask_from_lum -filename=m.fit -bitdepth=32")

CASE(nde_edits_mask_file, amend_a_step_of_the_mask,
	.steps = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=6"),
	.want = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=6", "fmul 2 -mask"),
	.geometries = FROM_FILE, .flags = FEW)

CASE(nde_edits_mask_file, delete_a_step_of_the_mask,
	.steps = LIST("GEOMETRY", "fmul 2 -mask", "mask_invert", "mask_blur -r=2", "fmul 1.5 -mask"),
	.edits = LIST("delete mask.invert 1"),
	.want = LIST("GEOMETRY", "fmul 2 -mask", "mask_blur -r=2", "fmul 1.5 -mask"),
	.geometries = FROM_FILE, .flags = FEW)

CASE(nde_edits_mask_file, after_a_crop,
	.steps = LIST("crop 0 0 200 150", "GEOMETRY", "mask_blur -r=2", "mirrorx", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=6"),
	.want = LIST("crop 0 0 200 150", "GEOMETRY", "mask_blur -r=6", "mirrorx", "fmul 2 -mask"),
	.geometries = FROM_FILE, .flags = FEW)

CASE(nde_edits_mask_file, there_and_back,
	.steps = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=6", "amend arith.fmul 1 coeff=0.5", "amend mask.blur 1 radius=2", "amend arith.fmul 1 coeff=0.9"),
	.geometries = FROM_FILE, .flags = FEW)

/* NDE.rst, Serializer conventions, 1: "A reference image that was edited since
 * must fail loudly, not replay wrongly".  The right result, from a kept copy of
 * the mask, is accepted too. */
CASE(nde_edits_mask_file, the_file_was_changed,
	.steps = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("also !other m.fit", "amend mask.blur 1 radius=6"),
	.want = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=6", "fmul 2 -mask"),
	.geometries = FROM_FILE, .flags = FEW | FILES | REFUSAL_OK)

CASE(nde_edits_mask_file, the_file_is_gone,
	.steps = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("also !no m.fit", "amend mask.blur 1 radius=6"),
	.want = LIST("fmul 0.9", "GEOMETRY", "mask_blur -r=6", "fmul 2 -mask"),
	.geometries = FROM_FILE, .flags = FEW | FILES | REFUSAL_OK)

CASE(nde_edits_mask_file, control_amend_steps_of_the_image,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 2 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5", "amend arith.fmul 2 coeff=1.5"),
	.want = LIST("fmul 0.5", "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FROM_FILE, .flags = FEW)

CASE(nde_edits_mask_file, control_a_mask_of_the_image,
	.steps = LIST("fmul 0.9", MASK, "mask_blur -r=2", "fmul 2 -mask"),
	.edits = LIST("amend mask.blur 1 radius=6"),
	.want = LIST("fmul 0.9", MASK, "mask_blur -r=6", "fmul 2 -mask"), .flags = FEW)

/* ---- RPL-16: the size changes before the mask is made ------------------- */
/* The mask is made from the image by a recorded step: from scratch it has the
 * new size, and nothing prevents that.  Not REFUSAL_OK for this reason. */
SUITE(nde_edits_size_before_mask);

#define SIZE_CASE(name, step, edit, after) \
	CASE(nde_edits_size_before_mask, name, \
		.steps = LIST("fmul 0.9", step, "GEOMETRY", "fmul 2 -mask", "fmul 0.8"), .edits = LIST(edit), \
		.want = LIST("fmul 0.9", after "GEOMETRY", "fmul 2 -mask", "fmul 0.8"), .geometries = LIST(MASK, MASK8), .flags = FEW)
#define COMMA ,
SIZE_CASE(delete_a_crop, "crop 20 15 150 110", "delete geometry.crop 1", )
SIZE_CASE(change_the_size_of_a_crop, "crop 20 15 150 110", "amend geometry.crop 1 x=10;y=12;w=100;h=90", "crop 10 12 100 90" COMMA)
SIZE_CASE(delete_a_binning, "binxy 2", "delete geometry.binning 1", )
SIZE_CASE(delete_a_resampling, "resample 0.5", "delete geometry.resample 1", )
SIZE_CASE(delete_a_quarter_turn, "rotate 90", "delete geometry.rotation 1", )
CASE(nde_edits_size_before_mask, insert_a_crop,
	.steps = LIST("asinh 5", MASK, "fmul 2 -mask"),
	.edits = LIST("insert stretch.asinh 1 crop 10 12 100 90"),
	.want = LIST("crop 10 12 100 90", "asinh 5", MASK, "fmul 2 -mask"), .flags = FEW | REFUSAL_OK)

CASE(nde_edits_size_before_mask, control_insert_a_crop_without_a_mask,
	.steps = LIST("asinh 5", "fmul 2"),
	.edits = LIST("insert stretch.asinh 1 crop 10 12 100 90"),
	.want = LIST("crop 10 12 100 90", "asinh 5", "fmul 2"), .flags = FEW | REFUSAL_OK)

CASE(nde_edits_size_before_mask, insert_a_flip,
	.steps = LIST("asinh 5", MASK, "fmul 2 -mask"),
	.edits = LIST("insert stretch.asinh 1 mirrorx"),
	.want = LIST("mirrorx", "asinh 5", MASK, "fmul 2 -mask"), .flags = FEW | REFUSAL_OK)

CASE(nde_edits_size_before_mask, a_mask_from_stars_or_color,
	.steps = LIST("crop 20 15 150 110", "GEOMETRY", "fmul 2 -mask"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST("GEOMETRY", "fmul 2 -mask"),
	.geometries = LIST("mask_from_stars 0 -r=2", "mask_from_color -cr=0.3 -cg=0.3 -cb=0.4 -tol=0.2"), .flags = FEW | ONLY_RGB)

CASE(nde_edits_size_before_mask, more_steps_of_the_mask,
	.steps = LIST("crop 20 15 150 110", MASK, "mask_blur -r=2", "fmul 2 -mask", "mask_invert", "fmul 1.5 -mask"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(MASK, "mask_blur -r=2", "fmul 2 -mask", "mask_invert", "fmul 1.5 -mask"), .flags = FEW)

CASE(nde_edits_size_before_mask, crop_there_and_back,
	.steps = LIST("crop 20 15 150 110", MASK, "fmul 2 -mask"),
	.edits = LIST("amend geometry.crop 1 x=10;y=12;w=100;h=90", "amend geometry.crop 1 x=20;y=15;w=150;h=110"), .flags = FEW)

CASE(nde_edits_size_before_mask, a_mask_that_no_step_uses,
	.steps = LIST("crop 20 15 150 110", MASK, "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(MASK, "fmul 0.8"), .flags = FEW)

CASE(nde_edits_size_before_mask, a_layer_mask,
	.steps = LIST("crop 20 15 150 110", "mask_from_lum -bitdepth=8 -layermask=B", "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST("mask_from_lum -bitdepth=8 -layermask=B", "fmul 0.8"), .flags = ON_LAYERS)

/* the file has the size of the cropped image only: from scratch the mask cannot be made */
Test(nde_edits_size_before_mask, a_mask_from_a_file_of_the_old_size) {
	for (int layered = 0; layered < 2; layered++) {
		int d = (layered ? LAYERED : PLAIN) | MONO;
		write_images(d);
		do_command("load m.fit");
		do_command("crop 20 15 150 110");
		do_command("save m.fit -fits");
		open_document(d, NULL);
		do_steps(LIST("fmul 0.9", "crop 20 15 150 110", "mask_from_lum -filename=m.fit", "fmul 2 -mask"), NULL);
		state *a = look();
		g_string_truncate(said, 0);
		do_edit("delete geometry.crop 1");
		state *b = look();
		cr_assert_str_eq(b->history->str, a->history->str, "%s: the crop was deleted", doc_name(d));
		gchar *e = difference(b, a, TRUE, TRUE);
		cr_assert_null(e, "%s: refused, but %s", doc_name(d), e);
		cr_assert(said->len, "%s: refused without a reason", doc_name(d));
	}
}

CASE(nde_edits_size_before_mask, control_change_the_place_of_a_crop,
	.steps = LIST("fmul 0.9", "crop 20 15 150 110", MASK, "fmul 2 -mask"),
	.edits = LIST("amend geometry.crop 1 x=5;y=30;w=150;h=110"),
	.want = LIST("fmul 0.9", "crop 5 30 150 110", MASK, "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_size_before_mask, control_delete_a_flip,
	.steps = LIST("fmul 0.9", "mirrorx", MASK, "fmul 2 -mask"),
	.edits = LIST("delete geometry.mirrorx 1"),
	.want = LIST("fmul 0.9", MASK, "fmul 2 -mask"), .flags = FEW)

CASE(nde_edits_size_before_mask, control_a_crop_without_a_mask,
	.steps = LIST("fmul 0.9", "crop 20 15 150 110", "fmul 2"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST("fmul 0.9", "fmul 2"), .flags = FEW)

/* ---- RPL-17: the settings of the star finder ---------------------------- */
/* NDE.rst, Serializer conventions, 2: "DELEGATED pins the finder parameters so
 * replay re-detects".  A step that finds stars is repeated with the settings it
 * ran with, whatever they are now; they are part of .steps where they are not
 * the default ones. */
SUITE(nde_edits_star_settings);

#define STAR_CASE(name, before, now, image, set, ...) \
	CASE(nde_edits_star_settings, name, .file = image, \
		.steps = LIST(before, "fmul 0.9", "GEOMETRY", "fmul 0.8"), \
		.edits = LIST("also " now, "amend arith.fmul 1 coeff=0.7"), \
		.want = LIST(before, "fmul 0.7", "GEOMETRY", "fmul 0.8"), .geometries = set, __VA_ARGS__)
#define DEFAULT_STARS "setfindstar reset"
STAR_CASE(rgbalign_relaxed_settings_now, DEFAULT_STARS, OTHER_STARS, "shifted.fit", LIST("rgbalign -global"), .flags = FEW | ONLY_RGB)
STAR_CASE(rgbalign_strict_settings_now, DEFAULT_STARS, STRICT_STARS, "shifted.fit", LIST("rgbalign -global"), .flags = FEW | ONLY_RGB)
STAR_CASE(rgbalign_ran_with_own_settings, OTHER_STARS, DEFAULT_STARS, "shifted.fit", LIST("rgbalign -global"), .flags = FEW | ONLY_RGB)
/* the registration is solved again only when the geometry before it changes */
#define REGISTER_CASE(name, before, now) \
	CASE(nde_edits_star_settings, name, \
		.steps = LIST(before, "crop 20 15 150 110", REG("global -ref=A"), "fmul 0.8"), \
		.edits = LIST("also " now, "amend geometry.crop 1 x=8;y=10;w=170;h=125"), \
		.want = LIST(before, "crop 8 10 170 125", REG("global -ref=A"), "fmul 0.8"), .flags = ON_MONO_LAYERS)
REGISTER_CASE(register_relaxed_settings_now, DEFAULT_STARS, OTHER_STARS)
REGISTER_CASE(register_strict_settings_now, DEFAULT_STARS, STRICT_STARS)
REGISTER_CASE(register_ran_with_own_settings, OTHER_STARS, DEFAULT_STARS)
REGISTER_CASE(control_register_with_the_same_settings, OTHER_STARS, OTHER_STARS)
STAR_CASE(synthstar_unclip_unpurple_relaxed_settings_now, DEFAULT_STARS, OTHER_STARS, NULL, LIST("synthstar", "unclipstars", "unpurple -starmask"), .flags = FEW | ONLY_RGB)
STAR_CASE(synthstar_unclip_unpurple_strict_settings_now, DEFAULT_STARS, STRICT_STARS, NULL, LIST("synthstar", "unclipstars", "unpurple -starmask"), .flags = FEW | ONLY_RGB)
STAR_CASE(synthstar_unclip_ran_with_own_settings, OTHER_STARS, DEFAULT_STARS, NULL, LIST("synthstar", "unclipstars"), .flags = FEW | ONLY_RGB)
STAR_CASE(control_mask_from_stars, DEFAULT_STARS, OTHER_STARS, NULL, LIST("mask_from_stars 0 -r=2"), .flags = FEW)
STAR_CASE(control_rgbalign_with_the_same_settings, OTHER_STARS, OTHER_STARS, "shifted.fit", LIST("rgbalign -global"), .flags = FEW | ONLY_RGB)

#define ONE_STAR(name, before, now) \
	CASE(nde_edits_star_settings, name, .file = "shifted.fit", \
		.steps = LIST(before, "fmul 0.9", ON_STAR, "rgbalign -psf", "fmul 0.8"), \
		.edits = LIST("also " now, "amend arith.fmul 1 coeff=0.7"), \
		.want = LIST(before, "fmul 0.7", ON_STAR, "rgbalign -psf", "fmul 0.8"), .flags = FEW | ONLY_RGB)
ONE_STAR(one_star_relaxed_settings_now, DEFAULT_STARS, OTHER_STARS)
ONE_STAR(one_star_strict_settings_now, DEFAULT_STARS, STRICT_STARS)
ONE_STAR(one_star_ran_with_own_settings, STRICT_STARS, DEFAULT_STARS)

/* they belong to the user, also after an edit that uses others */
Test(nde_edits_star_settings, the_settings_of_the_user_are_kept) {
	int d = PLAIN | RGB;
	write_images(d);
	open_document(d, "shifted.fit");
	do_steps(LIST("fmul 0.9", "rgbalign -global"), NULL);
	do_edit("also " OTHER_STARS);
	const star_finder_params before = com.pref.starfinder_conf;
	do_edit("amend arith.fmul 1 coeff=0.7");
	cr_assert(!memcmp(&before, &com.pref.starfinder_conf, sizeof before), "the settings of the star finder were changed");
}

/* ---- RPL-20: a step gives the same when it is repeated ------------------ */
/* NDE.rst, Serializer conventions: "replay must be deterministic"; "with
 * unchanged input, replay must give exactly the original result". */
SUITE(nde_edits_repeatable);

#define THERE_AND_BACK "amend arith.fmul 1 coeff=0.5", "amend arith.fmul 1 coeff=0.9"
CASE(nde_edits_repeatable, denoise_with_other_threads,
	.steps = LIST("setcpu 1", "fmul 0.9", "denoise", "fmul 0.8"),
	.edits = LIST("also setcpu 3", THERE_AND_BACK), .flags = FEW | BACK)

CASE(nde_edits_repeatable, denoise_with_fewer_threads,
	.steps = LIST("setcpu 3", "fmul 0.9", "denoise -nocosmetic -mod=0.7", "fmul 0.8"),
	.edits = LIST("also setcpu 1", THERE_AND_BACK), .flags = FEW | BACK)

CASE(nde_edits_repeatable, background_with_dither,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST(THERE_AND_BACK),
	.geometries = LIST("subsky 1 -dither", "subsky -rbf -dither"), .flags = FEW | BACK)

CASE(nde_edits_repeatable, control_background_without_dither,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST(THERE_AND_BACK),
	.geometries = LIST("subsky 1", "subsky 1 -random", "subsky -rbf"), .flags = FEW | BACK)

CASE(nde_edits_repeatable, control_denoise_with_the_same_threads,
	.steps = LIST("setcpu 2", "fmul 0.9", "denoise", "fmul 0.8"),
	.edits = LIST(THERE_AND_BACK), .flags = FEW | BACK)

CASE(nde_edits_repeatable, control_others_with_other_threads,
	.steps = LIST("setcpu 1", "fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("also setcpu 3", THERE_AND_BACK),
	.geometries = LIST("gauss 1.5", "clahe 2 8", "fmedian 5 0.8", "epf -d=3"), .flags = FEW | BACK)

/* ---- RPL-21: files of a step, the document opened from another folder --- */
/* NDE.rst, Serializer conventions, 1: the file is pinned by its path, size and
 * checksum.  It is where it was and has not changed: the working folder of
 * Siril is no part of that. */
SUITE(nde_edits_operands);

#define OPERANDS LIST("iadd op.fit", "isub op.fit", "fdiv op.fit 0.5", "linear_match op.fit 0 0.92", "epf -guided -d=5 -si=0.02 -guideimage=op.fit", "cosme list.lst")
#define IN_SUB "also cd \"" SUBDIR "\""
CASE(nde_edits_operands, from_another_folder,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST(IN_SUB, "amend arith.fmul 1 coeff=0.7", "also cd .."),
	.want = LIST("fmul 0.7", "GEOMETRY", "fmul 0.8"),
	.geometries = OPERANDS, .flags = FEW | ONLY_32)

CASE(nde_edits_operands, a_mask_from_another_folder,
	.steps = LIST("mask_from_lum -filename=m.fit", "mask_blur -r=2", "fmul 0.8 -mask"),
	.edits = LIST(IN_SUB, "amend mask.blur 1 radius=5", "also cd .."),
	.want = LIST("mask_from_lum -filename=m.fit", "mask_blur -r=5", "fmul 0.8 -mask"), .flags = FEW | ONLY_32)

CASE(nde_edits_operands, control_from_the_same_folder,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", "GEOMETRY", "fmul 0.8"),
	.geometries = OPERANDS, .flags = FEW | ONLY_32)

CASE(nde_edits_operands, control_the_file_was_changed,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("also !other op.fit", "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("iadd op.fit", "fdiv op.fit 0.5"), .flags = FEW | ONLY_32 | FILES | REFUSAL_OK)

CASE(nde_edits_operands, control_the_file_is_gone,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("also !no op.fit", "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("iadd op.fit", "fdiv op.fit 0.5"), .flags = FEW | ONLY_32 | FILES | REFUSAL_OK)

/* ---- RPL-25: automatic stretches after an edit -------------------------- */
/* Decided: unlinked and linked auto-stretch both recalculate, as the white
 * balance does (ROADMAP.md, RPL-25; NDE.rst, Serializer conventions, 3: "when
 * an earlier step changes, the factors must be worked out again"). */
SUITE(nde_edits_autostretch);

#define STRETCHES LIST("autostretch", "autostretch -linked", "autostretch -2 0.3", "autostretch -linked -2 0.3", "autoghs 0 3", "autoghs -linked 0 3")
#define ASINH(b) "beta=" b ";offset=0;human=0;clip_mode=2"
CASE(nde_edits_autostretch, amend_a_step_before,
	.steps = LIST("asinh 5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 " ASINH("20")),
	.want = LIST("asinh 20", "GEOMETRY", "fmul 0.8"),
	.geometries = STRETCHES, .flags = FEW)

CASE(nde_edits_autostretch, delete_a_step_before,
	.steps = LIST("asinh 5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("delete stretch.asinh 1"),
	.want = LIST("GEOMETRY", "fmul 0.8"),
	.geometries = STRETCHES, .flags = FEW)

CASE(nde_edits_autostretch, insert_a_step_before,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("insert arith.fmul 1 asinh 20"),
	.want = LIST("asinh 20", "fmul 0.9", "GEOMETRY", "fmul 0.8"),
	.geometries = STRETCHES, .flags = FEW)

CASE(nde_edits_autostretch, masked,
	.steps = LIST("asinh 5", MASK, "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 " ASINH("20")),
	.want = LIST("asinh 20", MASK, "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("autostretch -mask", "autostretch -linked -mask", "autoghs -linked 0 3 -mask"), .flags = FEW)

CASE(nde_edits_autostretch, there_and_back,
	.steps = LIST("asinh 5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 " ASINH("20"), "amend stretch.asinh 1 " ASINH("5")),
	.geometries = STRETCHES, .flags = FEW)

CASE(nde_edits_autostretch, control_a_step_after,
	.steps = LIST("asinh 5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("asinh 5", "GEOMETRY", "fmul 0.5"),
	.geometries = STRETCHES, .flags = FEW)

/* values that the user typed stay */
CASE(nde_edits_autostretch, control_typed_values,
	.steps = LIST("asinh 5", "GEOMETRY", "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 " ASINH("20")),
	.want = LIST("asinh 20", "GEOMETRY", "fmul 0.8"),
	.geometries = LIST("mtf 0.05 0.3 1", "ght -D=2 -B=1 -SP=0.1", "linstretch -BP=0.02"), .flags = FEW)

/* ---- RPL-18: parameters out of range ------------------------------------ */
/* Source: the commands.  A value that the command of the operation refuses is
 * no value for the history either; the test checks that the command does refuse
 * it.  With NULL the command takes the value, or crashes with it (gauss nan),
 * but no usable image comes of it: it is not finite, or the filter fails. */
SUITE(nde_edits_range);

static void range(const char *step, const char *op, const char *command, const char *setting) {
	for (int layered = 0; layered < 2; layered++) {
		int d = (layered ? LAYERED : PLAIN) | RGB;
		write_images(d);
		if (command) {
			open_document(d, NULL);
			do_steps(LIST(MASK), NULL);
			state *a = look();
			cr_assert_neq(processcommand(command, TRUE), CMD_OK, "setup: \"%s\" is accepted", command);
			gchar *e = difference(look(), a, TRUE, TRUE);
			cr_assert_null(e, "setup: \"%s\" changed the image: %s", command, e);
		}
		open_document(d, NULL);
		do_steps(LIST(MASK, step, "fmul 0.8"), NULL);
		state *a = look();
		gchar *edit = g_strdup_printf("change %s 1 %s", op, setting);
		g_string_truncate(said, 0);
		do_edit(edit);
		state *b = look();
		cr_assert_str_eq(b->history->str, a->history->str, "%s, %s: %s was accepted", doc_name(d), step, setting);
		gchar *e = difference(b, a, TRUE, TRUE);
		cr_assert_null(e, "%s, %s: %s was refused, but %s", doc_name(d), step, setting, e);
		cr_assert(said->len, "%s, %s: %s was refused without a reason", doc_name(d), step, setting);
	}
}

#define REFUSED(name, ...) Test(nde_edits_range, name) { range(__VA_ARGS__); }
REFUSED(median_ksize_4, "fmedian 5 0.8", "filters.median", "fmedian 4 1", "ksize=4")
REFUSED(median_ksize_1, "fmedian 5 0.8", "filters.median", "fmedian 1 1", "ksize=1")
REFUSED(median_ksize_0, "fmedian 5 0.8", "filters.median", "fmedian 0 1", "ksize=0")
REFUSED(median_ksize_minus_3, "fmedian 5 0.8", "filters.median", "fmedian -3 1", "ksize=-3")
REFUSED(median_amount_2, "fmedian 5 0.8", "filters.median", "fmedian 5 2", "amount=2")
REFUSED(median_amount_minus_1, "fmedian 5 0.8", "filters.median", "fmedian 5 -1", "amount=-1")
REFUSED(median_amount_nan, "fmedian 5 0.8", "filters.median", NULL, "amount=nan")
REFUSED(fmul_coeff_0, "fmul 0.9", "arith.fmul", "fmul 0", "coeff=0")
REFUSED(fmul_coeff_minus_1, "fmul 0.9", "arith.fmul", "fmul -1", "coeff=-1")
REFUSED(fmul_coeff_nan, "fmul 0.9", "arith.fmul", NULL, "coeff=nan")
REFUSED(fmul_coeff_inf, "fmul 0.9", "arith.fmul", NULL, "coeff=inf")
REFUSED(gauss_sigma_0, "gauss 1.5", "filters.gauss", "gauss 0", "sigma=0")
REFUSED(gauss_sigma_minus_3, "gauss 1.5", "filters.gauss", "gauss -3", "sigma=-3")
REFUSED(gauss_sigma_nan, "gauss 1.5", "filters.gauss", NULL, "sigma=nan")
REFUSED(gauss_sigma_inf, "gauss 1.5", "filters.gauss", NULL, "sigma=inf")
REFUSED(gauss_sigma_1e9, "gauss 1.5", "filters.gauss", NULL, "sigma=1e9")
REFUSED(unsharp_sigma_minus_1, "unsharp 1.5 0.5", "filters.unsharp", "unsharp -1 0.5", "sigma=-1")
REFUSED(unsharp_sigma_nan, "unsharp 1.5 0.5", "filters.unsharp", NULL, "sigma=nan")
REFUSED(asinh_beta_minus_5, "asinh 5", "stretch.asinh", "asinh -5", "beta=-5")
REFUSED(clahe_clip_0, "clahe 2 8", "filters.clahe", "clahe 0 8", "clip=0")
REFUSED(clahe_tilesize_0, "clahe 2 8", "filters.clahe", "clahe 2 0", "tileSize=0")
REFUSED(clahe_tilesize_minus_4, "clahe 2 8", "filters.clahe", "clahe 2 -4", "tileSize=-4")
REFUSED(saturation_background_factor_minus_1, "satu 0.5", "color.saturation", "satu 0.5 -1", "background_factor=-1")
REFUSED(saturation_coeff_nan, "satu 0.5", "color.saturation", NULL, "coeff=nan")
REFUSED(offset_level_nan, "offset 300", "arith.offset", "offset nan", "level=nan")
REFUSED(offset_level_inf, "offset 300", "arith.offset", "offset inf", "level=inf")
REFUSED(epf_d_minus_2, "epf -d=5 -si=0.02", "filters.epf", "epf -d=-2", "d=-2")
REFUSED(epf_mod_2, "epf -d=5 -si=0.02", "filters.epf", "epf -d=5 -mod=2", "mod=2")
REFUSED(epf_mod_minus_1, "epf -d=5 -si=0.02", "filters.epf", "epf -d=5 -mod=-1", "mod=-1")
REFUSED(mtf_p_mid_2, "mtf 0.05 0.3 1", "stretch.mtf", "mtf 0.05 2 1", "p_mid=2")
REFUSED(mtf_p_mid_minus_1, "mtf 0.05 0.3 1", "stretch.mtf", "mtf 0.05 -1 1", "p_mid=-1")
REFUSED(mtf_p_shadows_minus_1, "mtf 0.05 0.3 1", "stretch.mtf", "mtf -1 0.3 1", "p_shadows=-1")
REFUSED(mtf_p_mid_nan, "mtf 0.05 0.3 1", "stretch.mtf", NULL, "p_mid=nan")
REFUSED(ghs_d_minus_0_5, "ght -D=2 -B=1 -SP=0.1", "stretch.ghs", "ght -D=-2 -B=1 -SP=0.1", "D=-0.5")
REFUSED(ghs_d_nan, "ght -D=2 -B=1 -SP=0.1", "stretch.ghs", "ght -D=nan -B=1 -SP=0.1", "D=nan")
REFUSED(ghs_b_50, "ght -D=2 -B=1 -SP=0.1", "stretch.ghs", "ght -D=2 -B=50 -SP=0.1", "B=50")
REFUSED(ghs_sp_3, "ght -D=2 -B=1 -SP=0.1", "stretch.ghs", "ght -D=2 -B=1 -SP=3", "SP=3")
REFUSED(ghs_lp_0_5, "ght -D=2 -B=1 -SP=0.1", "stretch.ghs", "ght -D=2 -B=1 -SP=0.1 -LP=0.5", "LP=0.5")
REFUSED(rotation_angle_inf, "rotate 13", "geometry.rotation", "rotate inf", "angle=inf")
REFUSED(resample_tox_0, "resample 0.5", "geometry.resample", "resample -width=0", "toX=0")
REFUSED(resample_tox_minus_1, "resample 0.5", "geometry.resample", "resample -1", "toX=-1")
REFUSED(crop_x_minus_5, "crop 20 15 150 110", "geometry.crop", "crop -5 15 150 110", "x=-5")
REFUSED(crop_w_0, "crop 20 15 150 110", "geometry.crop", "crop 20 15 0 110", "w=0")
REFUSED(crop_w_9999, "crop 20 15 150 110", "geometry.crop", "crop 20 15 9999 110", "w=9999")
REFUSED(crop_x_90, "crop 20 15 150 110", "geometry.crop", "crop 90 15 150 110", "x=90")
REFUSED(binning_factor_0, "binxy 2", "geometry.binning", "binxy 0", "factor=0")
REFUSED(binning_factor_minus_2, "binxy 2", "geometry.binning", "binxy -2", "factor=-2")
REFUSED(binning_factor_1000, "binxy 2", "geometry.binning", "binxy 1000", "factor=1000")
REFUSED(rgradient_xc_500, "rgradient 100 75 1 1", "filters.rgradient", "rgradient 500 75 1 1", "xc=500")
REFUSED(rgradient_xc_nan, "rgradient 100 75 1 1", "filters.rgradient", NULL, "xc=nan")
REFUSED(banding_amount_9, "fixbanding 1 1", "filters.banding", "fixbanding 9 1", "amount=9")
REFUSED(banding_sigma_minus_1, "fixbanding 1 1", "filters.banding", "fixbanding 1 -1", "sigma=-1")
REFUSED(banding_amount_nan, "fixbanding 1 1", "filters.banding", NULL, "amount=nan")
REFUSED(thresh_lo_minus_5, "thresh 300 30000", "arith.thresh", "thresh -5 30000", "lo=-5")
REFUSED(thresh_hi_70000, "thresh 300 30000", "arith.thresh", "thresh 300 70000", "hi=70000")
REFUSED(thresh_lo_30001, "thresh 300 30000", "arith.thresh", "thresh 30001 30000", "lo=30001")
REFUSED(nozero_level_minus_1, "nozero 5", "arith.nozero", "nozero -1", "level=-1")
REFUSED(nozero_level_70000, "nozero 5", "arith.nozero", "nozero 70000", "level=70000")
REFUSED(denoise_modulation_2, "denoise -mod=0.6", "filters.denoise", "denoise -mod=2", "modulation=2")
REFUSED(denoise_modulation_minus_1, "denoise -mod=0.6", "filters.denoise", "denoise -mod=-1", "modulation=-1")
REFUSED(denoise_modulation_nan, "denoise -mod=0.6", "filters.denoise", NULL, "modulation=nan")
REFUSED(cosmetic_sigma0_minus_1, "find_cosme 3 3", "filters.cosmetic", "find_cosme -1 3", "sigma0=-1")
REFUSED(autoghs_unlinked_b_100, "autoghs 0 3", "stretch.autoghs_unlinked", "autoghs 0 3 -b=100", "b=100")
REFUSED(ccm_m00_nan, "ccm 1 0 0 0 1 0 0 0 1", "color.ccm", NULL, "m00=nan")
REFUSED(scnr_type_9, "rmgreen 0", "filters.scnr", "rmgreen 9", "type=9")
REFUSED(fill_x_190, "fill 300 10 10 20 20", "arith.fill", "fill 300 190 10 20 20", "x=190")
REFUSED(fill_x_minus_5, "fill 300 10 10 20 20", "arith.fill", "fill 300 -5 10 20 20", "x=-5")
REFUSED(fill_level_70000, "fill 300 10 10 20 20", "arith.fill", "fill 70000 10 10 20 20", "level=70000")
REFUSED(linear_match_low_0_95, "linear_match op.fit 0 0.9", "color.linear_match", "linear_match op.fit 0.95 0.9", "low=0.95")
REFUSED(blur_radius_minus_2, "mask_blur -r=2", "mask.blur", "mask_blur -r=-2", "radius=-2")
REFUSED(blur_radius_0, "mask_blur -r=2", "mask.blur", "mask_blur -r=0", "radius=0")
REFUSED(feather_distance_minus_3, "mask_feather -dist=3", "mask.feather", "mask_feather -dist=-3", "distance=-3")
REFUSED(multiply_factor_minus_1, "mask_fmul 0.5", "mask.multiply", "mask_fmul -1", "factor=-1")
REFUSED(bitpix_bitpix_12, "mask_bitpix 16", "mask.bitpix", "mask_bitpix 12", "bitpix=12")
REFUSED(threshold_min_val_0_8, "mask_threshold -lo=0.2 -hi=0.5", "mask.threshold", "mask_threshold -lo=0.8 -hi=0.5", "min_val=0.8")

/* values that the commands take: the ends of the ranges must not be refused */
CASE(nde_edits_range, control_median, .steps = LIST("fmedian 5 0.8"), .edits = LIST("change filters.median 1 ksize=3"), .want = LIST("fmedian 3 0.8"), .flags = FEW)
CASE(nde_edits_range, control_median_large, .steps = LIST("fmedian 5 0.8"), .edits = LIST("change filters.median 1 ksize=15"), .want = LIST("fmedian 15 0.8"), .flags = FEW)
CASE(nde_edits_range, control_multiply_strongly, .steps = LIST("fmul 0.9"), .edits = LIST("change arith.fmul 1 coeff=1000"), .want = LIST("fmul 1000"), .flags = FEW)
CASE(nde_edits_range, control_blur, .steps = LIST("gauss 1.5"), .edits = LIST("change filters.gauss 1 sigma=0.1"), .want = LIST("gauss 0.1"), .flags = FEW)
CASE(nde_edits_range, control_blur_strongly, .steps = LIST("gauss 1.5"), .edits = LIST("change filters.gauss 1 sigma=25"), .want = LIST("gauss 25"), .flags = FEW)
CASE(nde_edits_range, control_asinh, .steps = LIST("asinh 5"), .edits = LIST("change stretch.asinh 1 beta=2000"), .want = LIST("asinh 2000"), .flags = FEW)

/* ---- RPL-19: the listing of the history is complete --------------------- */
/* Help of flis_history: it "prints ... parameters"; help of flis_amend: "the
 * full replacement parameter blob in the same form that flis_history prints". */
SUITE(nde_edits_listing);

static void complete_listing(const char *command) {
	const char *const *steps = LIST("fmul 0.9", "subsky 2 -samples=30", "makepsf manual -gaussian -fwhm=3 -ks=31", "rl -iters=2", "fmul 0.8");
	for (int layered = 0; layered < 2; layered++) {
		int d = (layered ? LAYERED : PLAIN) | RGB;
		write_images(d);
		open_document(d, NULL);
		do_steps(steps, NULL);
		g_string_truncate(heard, 0);
		do_command(command);
		gsize longest = 0;
		int cut = 0, n = 0;
		GPtrArray *a = nde_history_snapshot(NULL);
		for (guint i = 0; i < a->len; i++) {
			const nde_record *r = a->pdata[i];
			if (!r->params)
				continue;
			n++;
			longest = MAX(longest, strlen(r->params));
			cut += !strstr(heard->str, r->params);
		}
		cr_assert_gt(longest, 3000, "setup: no long parameters");
		cr_assert_eq(cut, 0, "%s: the parameters of %d of %d steps are not complete", doc_name(d), cut, n);
		for (guint i = 0; i < a->len; i++) {
			gchar *id = g_strdup_printf(g_str_has_suffix(command, "csv") ? "\n%ld," : "\n#%ld ", (long)((nde_record *)a->pdata[i])->record_id);
			cr_assert(strstr(heard->str, id), "%s: step %d is not listed on a line of its own", doc_name(d), i + 1);
		}
		if (g_str_has_suffix(command, "csv")) {	/* each row ends with the quoted inputs */
			gchar **l = g_strsplit(g_strchomp(heard->str), "\n", -1);
			for (int i = 0; l[i]; i++)
				cr_assert(!g_ascii_isdigit(l[i][0]) || g_str_has_suffix(l[i], "\""), "%s: the row \"%.40s...\" is cut", doc_name(d), l[i]);
		}
	}
}
Test(nde_edits_listing, text) { complete_listing("flis_history"); }
Test(nde_edits_listing, csv) { complete_listing("flis_history -format=csv"); }

/* ---- RPL-24: the reason that is given ----------------------------------- */
SUITE(nde_edits_reasons);

/* Runs one edit that is refused, or gives the wanted image; returns what was said */
static const char *reason(int d, const char *const *steps, const char *edit, const char *const *want) {
	open_document(d, NULL);
	do_steps(steps, NULL);
	state *a = look();
	g_string_truncate(said, 0);
	do_edit(edit);
	state *b = look();
	gchar *text = g_strdup(said->str);
	if (!strcmp(a->history->str, b->history->str)) {
		gchar *e = difference(b, a, TRUE, TRUE);
		cr_assert_null(e, "%s: refused, but %s", doc_name(d), e);
		cr_assert(*text, "%s: refused without a reason", doc_name(d));
	} else {
		open_document(d, NULL);
		do_steps(want, NULL);
		gchar *e = difference(b, look(), TRUE, TRUE);
		cr_assert_null(e, "%s: %s", doc_name(d), e);
	}
	return text;
}

#define BOTH_DOCS(d) for (int d = PLAIN | MONO; d; d = d == (PLAIN | MONO) ? LAYERED | MONO : 0)

/* The checkpoint is there and can be read: this is not the reason.  Whether
 * steps of a mask can be moved is left open. */
Test(nde_edits_reasons, a_step_of_the_mask_is_moved) {
	BOTH_DOCS(d) {
		write_images(d);
		const char *t = reason(d, LIST(MASK, "mask_blur -r=3", "mask_fmul 0.5", "fmul 2 -mask"), "move mask.blur 1 -after mask.multiply 1",
				LIST(MASK, "mask_fmul 0.5", "mask_blur -r=3", "fmul 2 -mask"));
		cr_assert(!strstr(t, "baseline checkpoint"), "%s: %s", doc_name(d), t);
	}
}

/* clear_mask leaves no mask: that is what the history says, no reason to warn */
Test(nde_edits_reasons, a_mask_that_was_cleared) {
	BOTH_DOCS(d) {
		write_images(d);
		const char *t = reason(d, LIST("fmul 0.9", MASK, "fmul 2 -mask", "clear_mask", "fmul 0.7"), "amend arith.fmul 1 coeff=0.4",
				LIST("fmul 0.4", MASK, "fmul 2 -mask", "clear_mask", "fmul 0.7"));
		cr_assert(!strstr(t, "empty"), "%s: warned about a cleared mask: %s", doc_name(d), t);
	}
}

/* One value of a saved history is changed, as another version of Siril would write it */
static void change_record(const char *file, const char *op, const char *column, int number, char *text) {
	fitsfile *f = NULL;
	int st = 0, col, ops;
	long rows = 0;
	gboolean found = FALSE;
	fits_open_diskfile(&f, file, READWRITE, &st);
	fits_movnam_hdu(f, BINARY_TBL, "FLIS_HIST", 0, &st);
	fits_get_num_rows(f, &rows, &st);
	fits_get_colnum(f, CASEINSEN, "OP_ID", &ops, &st);
	fits_get_colnum(f, CASEINSEN, (char *)column, &col, &st);
	for (long i = 1; i <= rows && !st; i++) {
		char value[1000] = "", *v = value;
		fits_read_col(f, TSTRING, ops, i, 1, 1, "", &v, NULL, &st);
		if (strcmp(g_strchomp(value), op))
			continue;
		found = TRUE;
		if (text)
			fits_write_col(f, TSTRING, col, i, 1, 1, &text, &st);
		else
			fits_write_col(f, TINT, col, i, 1, 1, &number, &st);
	}
	fits_close_file(f, &st);
	cr_assert(found && !st, "setup: %s of %s in %s: %d", column, op, file, st);
}

/* NDE.rst, "Operation descriptors": such a record "is not replayable by this
 * build, and saying so is the honest answer". */
static void foreign_record(const char *op, const char *column, int number, char *text, const char *const *words) {
	BOTH_DOCS(d) {
		write_images(d);
		open_document(d, NULL);
		do_steps(LIST("fmul 0.9", MASK, "gauss 1.2 -mask", "offset 300"), NULL);
		do_command("save old.fit -flis");
		change_record("old.fit", op, column, number, text);
		do_command("load old.fit");
		if (d & LAYERED)
			do_command("flis_active_layer B");
		state *a = look();
		gchar *id = g_strdup_printf("flis_amend %ld \"%s\"", (long)record_of(op, 1),
				!strcmp(op, "arith.fmul") ? "coeff=0.5" : !strcmp(op, "filters.gauss") ? "sigma=2" : "radius=3");
		g_string_truncate(said, 0);
		do_edit(id);
		state *b = look();
		if (strcmp(a->history->str, b->history->str))
			continue;	/* new parameters replaced the bad ones: nothing to explain */
		gchar *e = difference(b, a, TRUE, TRUE);
		cr_assert_null(e, "%s: refused, but %s", doc_name(d), e);
		cr_assert(!strstr(said->str, "later opaque step"), "%s: the step is the problem itself, but: %s", doc_name(d), said->str);
		gboolean named = FALSE;
		for (int i = 0; words[i]; i++)
			named |= strstr(said->str, words[i]) != NULL;
		cr_assert(named, "%s: the reason does not say what is wrong: %s", doc_name(d), said->str);
	}
}
#define VERSION_WORDS LIST("version", "newer", "more recent")
#define PARAMETER_WORDS LIST("parameter", "setting", "invalid", "cannot be read")
Test(nde_edits_reasons, a_step_of_a_newer_version) { foreign_record("arith.fmul", "OP_VER", 99, NULL, VERSION_WORDS); }
Test(nde_edits_reasons, a_masked_step_of_a_newer_version) { foreign_record("filters.gauss", "OP_VER", 99, NULL, VERSION_WORDS); }
Test(nde_edits_reasons, a_step_of_the_mask_of_a_newer_version) { foreign_record("mask.from_luminance", "OP_VER", 99, NULL, VERSION_WORDS); }
Test(nde_edits_reasons, a_step_with_bad_parameters) { foreign_record("filters.gauss", "PARAMS", 0, "nonsense=1", PARAMETER_WORDS); }

/* a barrier behind the step is the reason there: this message stays */
Test(nde_edits_reasons, control_a_barrier_after_the_step) {
	BOTH_DOCS(d) {
		write_images(d);
		const char *t = reason(d, LIST("fmul 0.9", BARRIER, "fmul 0.8"), "amend arith.fmul 1 coeff=0.4", LIST("fmul 0.4", BARRIER, "fmul 0.8"));
		cr_assert(strstr(t, "opaque"), "%s: %s", doc_name(d), t);
	}
}

/* ---- flis_replay_check: what it says ------------------------------------ */
/* Its help: "Small numerical differences, up to 0.0001 ... are not an error";
 * "A larger deviation ... makes the command fail". */
SUITE(nde_edits_replay_check);

static void check_after(double change, gboolean good) {
	BOTH_DOCS(d) {
		write_images(d);
		open_document(d, NULL);
		do_steps(LIST("fmul 0.9", "fmul 0.8"), NULL);
		gfit->fdata[W * H / 2 + 50] += change;
		g_string_truncate(said, 0);
		g_string_truncate(heard, 0);
		processcommand("flis_replay_check", TRUE);
		cr_assert(strstr(heard->str, "deviation"), "%s: no deviation: %s", doc_name(d), heard->str);
		if (good)
			cr_assert_eq(said->len, 0, "%s: complains about a deviation of %g: %s", doc_name(d), change, said->str);
		else {
			cr_assert(said->len, "%s: no error for a deviation of %g", doc_name(d), change);
			cr_assert(!strstr(heard->str, "success"), "%s: a deviation of %g is called a success: %s", doc_name(d), change, heard->str);
		}
	}
}
Test(nde_edits_replay_check, a_large_deviation_is_no_success) { check_after(0.3, FALSE); }
Test(nde_edits_replay_check, a_deviation_above_the_limit_is_no_success) { check_after(0.0003, FALSE); }
Test(nde_edits_replay_check, control_no_deviation) { check_after(0., TRUE); }
Test(nde_edits_replay_check, control_a_deviation_below_the_limit) { check_after(0.00003, TRUE); }
