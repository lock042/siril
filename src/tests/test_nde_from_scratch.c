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
 * test_nde_from_scratch — an edited history gives the image that the same final
 * list of steps gives when it is carried out on the original file.
 *
 * Source of this expectation: NDE.rst, "for operations that can be serialized
 * [the history] can be edited, deleted or reordered after the fact, with the
 * image recomputed by replaying the log".  The expected image is therefore
 * made here by the ordinary commands on a freshly loaded file, without any
 * history edit; it is never what a replay returns, and flis_replay_check is
 * not used: it compares the program with itself.
 *
 * Every case runs on plain and layered images, mono and RGB, 16 and 32 bits,
 * both in memory and after the history went through a file.  The result is
 * also saved and loaded again.  Everything is done by the commands of a user.
 *
 * A case marked REFUSAL_OK also passes when the program says that the edit is
 * not possible and leaves the pixels and the history as they were ("Any
 * failure here leaves both pixels and log untouched", NDE.rst).
 *
 * The edits name a step by its operation and its rank: "amend arith.fmul 2
 * coeff=0.4" is the second fmul of the history.
 */

#include <math.h>
#include <stdio.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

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

/* ---- the images --------------------------------------------------------- */

static gchar *dir, *old_dir;
static GString *said;		/* what the user was told since say_reset() */

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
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

static void setup(void) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.headless = FALSE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 256;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-scratch-XXXXXX", NULL);
	cr_assert(dir);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
}

static void teardown(void) {
	processing_system_shutdown();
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

static gchar *mask_difference(const char *what, const void *a, gsize na, guint8 ba, const void *b, gsize nb, guint8 bb) {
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
enum { REFUSAL_OK = 1, ONLY_LAYERED = 2, ONLY_PLAIN = 4, ONLY_RGB = 8, ONLY_U16 = 16, NO_REOPEN = 32, ONLY_32 = 128, ONLY_MONO = 256, MASK_MAY_GO = 512 };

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
}

/* a.fit alone, or a.fit below b.fit with b.fit active */
static void open_document(int d, const char *file) {
	memset(&com.selection, 0, sizeof com.selection);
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
} edit_case;

#define LIST(...) (const char *const[]) { __VA_ARGS__, NULL }

/* One case on one document; NULL if right */
static gchar *run_one(const edit_case *c, int d, const char *geometry) {
	gboolean plain_file = (d & PLAIN) && (d & REOPENED);	/* a plain image comes back as a document of one layer */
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
		if (!g_str_has_prefix(*e, "select") && !g_str_has_prefix(*e, "flis_active_layer") && !strcmp(s->history->str, t->history->str)) {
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
	open_document(d, d & PLAIN ? c->file : NULL);
	do_steps(c->want ? c->want : c->steps, geometry);
	state *want = look();
	gchar *e = difference(got, want, !plain_file, FALSE);
	if (e)
		return e;
	/* The masks that remain.  An edit that changes the size of the image may
	 * remove them with a message, see nde_commit_drop_masks(). */
	e = difference(got, want, !plain_file, TRUE);
	if (e && !((c->flags & MASK_MAY_GO) && !got->l[got->n - 1].mask && strstr(all->str, "has been removed")))
		return e;

	/* and all this again through a file */
	open_document(d, d & PLAIN ? c->file : NULL);
	do_steps(c->steps, geometry);
	if (d & REOPENED)
		reopen("before.fit");
	for (const char *const *q = c->edits; *q; q++)
		do_edit(*q);
	reopen("after.fit");
	state *file = look();
	e = difference(file, want, !(d & PLAIN), FALSE);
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
				((c->flags & ONLY_32) && (d & U16)) || ((c->flags & NO_REOPEN) && (d & REOPENED)))
			continue;
		if (!c->file || g_strcmp0(c->file, "own.fit"))
			write_images(d);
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
#define SUITE(name) TestSuite(name, .init = setup, .fini = teardown, .timeout = 60)

#define MASK "mask_from_lum -bitdepth=32"
#define MASK8 "mask_from_channel -channel=0 -bitdepth=8"
#define ALL_GEOMETRIES LIST("mirrorx", "mirrory", "crop 20 15 150 110", "rotatePi", "rotate 90", "binxy 2", "resample 0.5")
#define FEW_GEOMETRIES LIST("mirrorx", "crop 20 15 150 110", "rotate 90")

/* ---- RPL-2: one mask, used before and after a geometry step ------------- */
/* NDE.rst, "Barriers": what a masked step needs is "the mask in effect at
 * capture"; with another one it would be applied "through the wrong mask".
 * The step before the crop ran with the whole mask, the one after it with the
 * cropped one.  Not REFUSAL_OK: both masks come from recorded steps, and that
 * such a history can never be edited again is a part of the finding. */
SUITE(nde_scratch_mask_used_twice);

CASE(nde_scratch_mask_used_twice, amend_the_first_use_there_and_back,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7", "amend arith.fmul 1 coeff=2"),
	.geometries = ALL_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, amend_the_first_use,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "fmul 1.7 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, amend_a_step_before_the_mask,
	.steps = LIST("fmul 0.9", MASK8, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.6"),
	.want = LIST("fmul 0.6", MASK8, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, amend_a_step_of_the_mask,
	.steps = LIST(MASK, "mask_blur -r=2", "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend mask.blur 1 radius=5"),
	.want = LIST(MASK, "mask_blur -r=5", "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, delete_the_first_use,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("delete arith.fmul 1"),
	.want = LIST(MASK, "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, three_uses_and_two_geometry_steps,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask", "mirrory", "fmul 0.7 -mask"),
	.edits = LIST("amend arith.fmul 2 coeff=1.2", "amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "fmul 1.7 -mask", "GEOMETRY", "fmul 1.2 -mask", "mirrory", "fmul 0.7 -mask"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, the_mask_is_changed_after_the_geometry_step_too,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5 -mask", "mask_invert", "fmul 0.7 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "fmul 1.7 -mask", "GEOMETRY", "fmul 1.5 -mask", "mask_invert", "fmul 0.7 -mask"),
	.geometries = FEW_GEOMETRIES)

/* The ordinary commands themselves, which all the other cases rely on, against
 * the definition calculated here: a masked multiplication gives x (1 + (k-1) m). */
Test(nde_scratch_mask_used_twice, control_the_steps_mean_what_they_say) {
	int d = PLAIN | MONO;
	write_images(d);
	open_document(d, NULL);
	state *in = look();
	do_steps(LIST(MASK, "fmul 2 -mask", "mirrorx", "fmul 1.5 -mask"), NULL);
	state *out = look();
	const float *x = in->l[0].px, *y = out->l[0].px;
	for (int v = 0; v < H; v++)
		for (int u = 0; u < W; u++) {
			double m = x[v * W + u];	/* the mask is the image */
			cr_assert_float_eq(y[(H - 1 - v) * W + u], m * (1. + m) * (1. + 0.5 * m), 1e-6, "pixel %d, %d", u, v);
		}
}

/* right today, to stay so */
CASE(nde_scratch_mask_used_twice, control_changed_between_two_uses,
	.steps = LIST(MASK, "fmul 2 -mask", "mask_invert", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "fmul 1.7 -mask", "mask_invert", "fmul 1.5 -mask"))

CASE(nde_scratch_mask_used_twice, control_used_only_before,
	.steps = LIST(MASK, "fmul 2 -mask", "GEOMETRY", "fmul 1.5"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "fmul 1.7 -mask", "GEOMETRY", "fmul 1.5"),
	.geometries = FEW_GEOMETRIES)

CASE(nde_scratch_mask_used_twice, control_used_only_after,
	.steps = LIST(MASK, "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=1.7"),
	.want = LIST(MASK, "GEOMETRY", "fmul 1.7 -mask"),
	.geometries = FEW_GEOMETRIES)

/* ---- RPL-3: a mask rebuilt because a step before it changed ------------- */
/* NDE.rst, "Invalidation runs both ways": "editing the image must re-derive
 * the mask; and a mask consumed by later steps must then push those forward". */
SUITE(nde_scratch_derived_mask);

CASE(nde_scratch_derived_mask, amend_a_step_before_the_mask,
	.steps = LIST("fmul 0.9", MASK, "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", MASK, "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = ALL_GEOMETRIES, .flags = REFUSAL_OK)

CASE(nde_scratch_derived_mask, amend_there_and_back,
	.steps = LIST("fmul 0.9", MASK, "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4", "amend arith.fmul 1 coeff=0.9"),
	.geometries = FEW_GEOMETRIES, .flags = REFUSAL_OK)

CASE(nde_scratch_derived_mask, delete_a_step_before_the_mask,
	.steps = LIST("fmul 0.9", MASK8, "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("delete arith.fmul 1"),
	.want = LIST(MASK8, "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES, .flags = REFUSAL_OK)

CASE(nde_scratch_derived_mask, amend_a_step_of_the_mask,
	.steps = LIST(MASK, "mask_blur -r=2", "GEOMETRY", "fmul 1.5 -mask"),
	.edits = LIST("amend mask.blur 1 radius=5"),
	.want = LIST(MASK, "mask_blur -r=5", "GEOMETRY", "fmul 1.5 -mask"),
	.geometries = FEW_GEOMETRIES, .flags = REFUSAL_OK)

CASE(nde_scratch_derived_mask, the_mask_that_remains_is_transformed_too,
	.steps = LIST("fmul 0.9", MASK, "GEOMETRY", "fmul 1.5"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", MASK, "GEOMETRY", "fmul 1.5"),
	.geometries = FEW_GEOMETRIES, .flags = REFUSAL_OK)

/* the same with the layer mask, which changes the composite */
CASE(nde_scratch_derived_mask, layer_mask,
	.steps = LIST("fmul 0.9", "mask_from_lum -bitdepth=8 -layermask=B", "GEOMETRY", "fmul 1.5"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", "mask_from_lum -bitdepth=8 -layermask=B", "GEOMETRY", "fmul 1.5"),
	.geometries = FEW_GEOMETRIES, .flags = REFUSAL_OK | ONLY_LAYERED)

CASE(nde_scratch_derived_mask, layer_mask_then_flattened,
	.steps = LIST("fmul 0.9", "mask_from_lum -bitdepth=8 -layermask=B", "GEOMETRY", "flis_flatten"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", "mask_from_lum -bitdepth=8 -layermask=B", "GEOMETRY", "flis_flatten"),
	.geometries = LIST("mirrorx", "rotatePi"), .flags = REFUSAL_OK | ONLY_LAYERED)

CASE(nde_scratch_derived_mask, control_without_geometry,
	.steps = LIST("fmul 0.9", MASK, "fmul 1.5 -mask"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", MASK, "fmul 1.5 -mask"))

CASE(nde_scratch_derived_mask, control_geometry_without_mask,
	.steps = LIST("fmul 0.9", "GEOMETRY", "fmul 1.5"),
	.edits = LIST("amend arith.fmul 1 coeff=0.4"),
	.want = LIST("fmul 0.4", "GEOMETRY", "fmul 1.5"),
	.geometries = ALL_GEOMETRIES)

/* ---- RPL-3, second part: the geometry step after the mask is edited ----- */
SUITE(nde_scratch_geometry_after_mask);

CASE(nde_scratch_geometry_after_mask, delete_a_flip,
	.steps = LIST("fmul 0.9", MASK, "mirrorx", "fmul 1.5 -mask"),
	.edits = LIST("delete geometry.mirrorx 1"),
	.want = LIST("fmul 0.9", MASK, "fmul 1.5 -mask"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, delete_a_rotation,
	.steps = LIST("fmul 0.9", MASK8, "rotatePi", "fmul 1.5 -mask"),
	.edits = LIST("delete geometry.rotation 1"),
	.want = LIST("fmul 0.9", MASK8, "fmul 1.5 -mask"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, delete_a_crop,
	.steps = LIST("fmul 0.9", MASK, "crop 20 15 150 110", "fmul 1.5 -mask"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST("fmul 0.9", MASK, "fmul 1.5 -mask"), .flags = REFUSAL_OK | MASK_MAY_GO)

CASE(nde_scratch_geometry_after_mask, change_the_place_of_a_crop,
	.steps = LIST("fmul 0.9", MASK, "crop 20 15 150 110", "fmul 1.5 -mask"),
	.edits = LIST("amend geometry.crop 1 x=5;y=30;w=150;h=110"),
	.want = LIST("fmul 0.9", MASK, "crop 5 30 150 110", "fmul 1.5 -mask"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, change_the_size_of_a_crop,
	.steps = LIST("fmul 0.9", MASK, "crop 20 15 150 110", "fmul 1.5 -mask"),
	.edits = LIST("amend geometry.crop 1 x=5;y=30;w=90;h=80"),
	.want = LIST("fmul 0.9", MASK, "crop 5 30 90 80", "fmul 1.5 -mask"), .flags = REFUSAL_OK | MASK_MAY_GO)

CASE(nde_scratch_geometry_after_mask, delete_one_of_two,
	.steps = LIST(MASK, "mirrory", "crop 20 15 150 110", "fmul 1.5 -mask"),
	.edits = LIST("delete geometry.mirrory 1"),
	.want = LIST(MASK, "crop 20 15 150 110", "fmul 1.5 -mask"), .flags = REFUSAL_OK)

/* only the mask is left to be wrong: no step uses it yet, the next one will */
CASE(nde_scratch_geometry_after_mask, delete_a_flip_before_the_mask_is_used,
	.steps = LIST(MASK, "mirrorx", "fmul 1.5"),
	.edits = LIST("delete geometry.mirrorx 1", "fmul 0.7 -mask"),
	.want = LIST(MASK, "fmul 1.5", "fmul 0.7 -mask"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, move_a_flip_before_a_masked_step,
	.steps = LIST(MASK, "fmul 1.5 -mask", "mirrorx", "fmul 0.7"),
	.edits = LIST("move geometry.mirrorx 1 -before arith.fmul 1"),
	.want = LIST(MASK, "mirrorx", "fmul 1.5 -mask", "fmul 0.7"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, move_a_flip_after_a_masked_step,
	.steps = LIST(MASK, "mirrorx", "fmul 1.5 -mask", "fmul 0.7"),
	.edits = LIST("move geometry.mirrorx 1 -after arith.fmul 2"),
	.want = LIST(MASK, "fmul 1.5 -mask", "fmul 0.7", "mirrorx"), .flags = REFUSAL_OK)

CASE(nde_scratch_geometry_after_mask, control_delete_a_flip_without_mask,
	.steps = LIST("fmul 0.9", "mirrorx", "fmul 1.5"),
	.edits = LIST("delete geometry.mirrorx 1"),
	.want = LIST("fmul 0.9", "fmul 1.5"))

CASE(nde_scratch_geometry_after_mask, control_change_a_crop_without_mask,
	.steps = LIST("fmul 0.9", "crop 20 15 150 110", "fmul 1.5"),
	.edits = LIST("amend geometry.crop 1 x=5;y=30;w=90;h=80"),
	.want = LIST("fmul 0.9", "crop 5 30 90 80", "fmul 1.5"))

/* ---- RPL-4: a geometry step before the registration of the layers ------- */
/* From the comments of nde_joint.c: the registration is solved again when the
 * geometry before it changes.  Mono: colour layers are not registered (LAY-05). */
SUITE(nde_scratch_register);

#define REGISTER "flis_register_layers -method=global -ref=A"
#define REG_FLAGS (ONLY_LAYERED | ONLY_MONO)

CASE(nde_scratch_register, delete_a_crop,
	.steps = LIST("crop 20 15 150 110", REGISTER, "fmul 0.8"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(REGISTER, "fmul 0.8"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, amend_a_crop,
	.steps = LIST("crop 20 15 150 110", REGISTER, "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=8;y=10;w=170;h=125"),
	.want = LIST("crop 8 10 170 125", REGISTER, "fmul 0.8"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, amend_a_crop_there_and_back,
	.steps = LIST("crop 20 15 150 110", REGISTER, "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=8;y=10;w=170;h=125", "amend geometry.crop 1 x=20;y=15;w=150;h=110"),
	.flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, delete_one_of_two_flips,
	.steps = LIST("mirrorx", "mirrorx", REGISTER, "fmul 0.8"),
	.edits = LIST("delete geometry.mirrorx 2"),
	.want = LIST("mirrorx", REGISTER, "fmul 0.8"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, delete_a_flip,
	.steps = LIST("rotatePi", REGISTER, "fmul 0.8"),
	.edits = LIST("delete geometry.rotation 1"),
	.want = LIST(REGISTER, "fmul 0.8"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, delete_a_crop_of_the_reference_layer,
	.steps = LIST("flis_active_layer A", "crop 20 15 150 110", "flis_active_layer B", REGISTER, "fmul 0.8", "flis_active_layer A"),
	.edits = LIST("delete geometry.crop 1"),
	.want = LIST(REGISTER, "fmul 0.8", "flis_active_layer A"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, amend_a_crop_with_the_pattern_method,
	.steps = LIST("crop 20 15 150 110", "boxselect 40 30 64 64", "flis_register_layers -method=dft -ref=A", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=8;y=10;w=170;h=125"),
	.want = LIST("crop 8 10 170 125", "boxselect 40 30 64 64", "flis_register_layers -method=dft -ref=A", "fmul 0.8"),
	.flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, insert_a_crop_before_the_registration,
	.steps = LIST("gauss 0.8", REGISTER, "fmul 0.8"),
	.edits = LIST("insert filters.gauss 1 crop 8 10 170 125"),
	.want = LIST("crop 8 10 170 125", "gauss 0.8", REGISTER, "fmul 0.8"), .flags = REG_FLAGS | REFUSAL_OK)

CASE(nde_scratch_register, control_amend_pixels_before_the_registration,
	.steps = LIST("crop 20 15 150 110", "fmul 0.9", REGISTER, "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.7"),
	.want = LIST("crop 20 15 150 110", "fmul 0.7", REGISTER, "fmul 0.8"), .flags = REG_FLAGS)

CASE(nde_scratch_register, control_amend_after_the_registration,
	.steps = LIST("crop 20 15 150 110", REGISTER, "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("crop 20 15 150 110", REGISTER, "fmul 0.5"), .flags = REG_FLAGS)

CASE(nde_scratch_register, control_amend_a_crop_after_the_registration,
	.steps = LIST(REGISTER, "crop 20 15 150 110", "fmul 0.8"),
	.edits = LIST("amend geometry.crop 1 x=8;y=10;w=170;h=125"),
	.want = LIST(REGISTER, "crop 8 10 170 125", "fmul 0.8"), .flags = REG_FLAGS)

/* ---- RPL-5: automatic colour calibration -------------------------------- */
/* Sources: the documents do not agree about an edit BEFORE the calibration.
 * NDE.rst (Serializer conventions, 3) and colors.h: "Serialize the computed
 * values and re-apply them; never re-run the derivation".  The serializer of
 * version 2 (commit 9983cdb57) and test_nde_serializers.c: recompute from the
 * recorded selections.  Both are accepted where the pixels before the step
 * changed.  Where they did not, both give the original image. */
SUITE(nde_scratch_calibration);

/* What the dialog hands to the worker: no factors yet */
#define CALIBRATE(white) "!color.calibration kw0=0;bg0=0;kw1=0;bg1=0;kw2=0;bg2=0;auto_replay=1;manual=0;" white \
	";bkg_x=150;bkg_y=5;bkg_w=30;bkg_h=30;low=0;high=0.9"
#define CALIBRATE_LARGE CALIBRATE("white_x=60;white_y=40;white_w=80;white_h=60")
#define CALIBRATE_SMALL CALIBRATE("white_x=96;white_y=70;white_w=8;white_h=8")

CASE(nde_scratch_calibration, amend_a_step_before_there_and_back,
	.steps = LIST("asinh 5", CALIBRATE_LARGE, "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 beta=20;offset=0;human=0;clip_mode=2", "amend stretch.asinh 1 beta=5;offset=0;human=0;clip_mode=2"),
	.flags = ONLY_RGB)

CASE(nde_scratch_calibration, small_area_there_and_back,
	.steps = LIST("asinh 5", CALIBRATE_SMALL),
	.edits = LIST("amend stretch.asinh 1 beta=20;offset=0;human=0;clip_mode=2", "amend stretch.asinh 1 beta=5;offset=0;human=0;clip_mode=2"),
	.flags = ONLY_RGB)

CASE(nde_scratch_calibration, delete_the_step_after_it,
	.steps = LIST("asinh 5", CALIBRATE_LARGE, "fmul 0.8"),
	.edits = LIST("delete arith.fmul 1"),
	.want = LIST("asinh 5", CALIBRATE_LARGE), .flags = ONLY_RGB)

CASE(nde_scratch_calibration, amend_the_step_after_it,
	.steps = LIST(CALIBRATE_LARGE, "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST(CALIBRATE_LARGE, "fmul 0.5"), .flags = ONLY_RGB)

CASE(nde_scratch_calibration, a_step_inserted_after_it,
	.steps = LIST("asinh 5", CALIBRATE_LARGE, "fmul 0.8"),
	.edits = LIST("insert arith.fmul 1 gauss 1"),
	.want = LIST("asinh 5", CALIBRATE_LARGE, "gauss 1", "fmul 0.8"), .flags = ONLY_RGB)

#define CALIBRATE_MANUAL "!color.calibration kw0=1;bg0=0;kw1=1.25;bg1=0;kw2=0.8;bg2=0;manual=1;" \
	"white_x=0;white_y=0;white_w=0;white_h=0;bkg_x=0;bkg_y=0;bkg_w=0;bkg_h=0;low=0;high=1"
CASE(nde_scratch_calibration, control_manual,
	.steps = LIST("asinh 5", CALIBRATE_MANUAL, "fmul 0.8"),
	.edits = LIST("amend stretch.asinh 1 beta=20;offset=0;human=0;clip_mode=2"),
	.want = LIST("asinh 20", CALIBRATE_MANUAL, "fmul 0.8"), .flags = ONLY_RGB)

static int up(const void *a, const void *b) {
	double d = *(const double *)a - *(const double *)b;
	return (d > 0) - (d < 0);
}

/* The definition, calculated here: white is the mean of the area between the
 * limits, black the median of the other area, the brightest channel keeps 1. */
static void factors(const layer_state *l, rectangle w, rectangle b, double high, double kw[3], double bg[3]) {
	double white[3], best = 0.;
	for (int c = 0; c < 3; c++) {
		const float *px = (const float *)l->px + c * l->rx * l->ry;
		double sum = 0., *v = g_new(double, b.w * b.h);
		int n = 0, m = 0;
		for (int y = 0; y < l->ry; y++)
			for (int x = 0; x < l->rx; x++) {
				double p = px[(l->ry - 1 - y) * l->rx + x];
				if (x >= w.x && x < w.x + w.w && y >= w.y && y < w.y + w.h && p > 0. && p < high) {
					sum += p;
					n++;
				}
				if (x >= b.x && x < b.x + b.w && y >= b.y && y < b.y + b.h)
					v[m++] = p;
			}
		qsort(v, m, sizeof(double), up);
		bg[c] = (v[m / 2 - 1] + v[m / 2]) / 2.;
		white[c] = fabs(sum / n - bg[c]);
		best = MAX(best, white[c]);
		g_free(v);
	}
	for (int c = 0; c < 3; c++)
		kw[c] = best / white[c];
}

static double off_factors(const layer_state *from, const layer_state *to, const double kw[3], const double bg[3]) {
	double max = 0.;
	gsize n = from->rx * from->ry;
	for (int c = 0; c < 3; c++)
		for (gsize i = 0; i < n; i++)
			max = MAX(max, fabs((((float *)from->px)[c * n + i] - bg[c]) * kw[c] + bg[c] - ((float *)to->px)[c * n + i]));
	return max;
}

/* An edit before the calibration, against factors that are calculated here,
 * either from the new pixels or from those of the first run */
Test(nde_scratch_calibration, an_edit_before_it_uses_the_new_or_the_recorded_factors) {
	const rectangle w = { 96, 70, 8, 8 }, b = { 150, 5, 30, 30 };
	int d = PLAIN | RGB;
	double kw[3], bg[3], kw2[3], bg2[3];
	write_images(d);
	open_document(d, NULL);
	do_steps(LIST("asinh 5"), NULL);
	state *in = look();
	do_steps(LIST(CALIBRATE_SMALL), NULL);
	state *out = look();
	factors(&in->l[0], w, b, 0.9, kw, bg);
	/* the first run is right today; the program and this file round the median differently, by about 2e-4 */
	cr_assert_leq(off_factors(&in->l[0], &out->l[0], kw, bg), 1e-3, "the first calibration is wrong by %g",
			off_factors(&in->l[0], &out->l[0], kw, bg));
	do_edit("amend stretch.asinh 1 beta=60;offset=0;human=0;clip_mode=2");
	state *got = look();
	open_document(d, NULL);
	do_steps(LIST("asinh 60"), NULL);
	state *in2 = look();
	factors(&in2->l[0], w, b, 0.9, kw2, bg2);
	double fresh = off_factors(&in2->l[0], &got->l[0], kw2, bg2), kept = off_factors(&in2->l[0], &got->l[0], kw, bg);
	cr_assert_gt(off_factors(&in2->l[0], &out->l[0], kw, bg), 1e-2, "setup: the edit changes too little");
	cr_assert(fresh < 1e-3 || kept < 1e-3,
			"factors from the new pixels %.4f %.4f %.4f: off by %.3g; recorded factors %.4f %.4f %.4f: off by %.3g",
			kw2[0], kw2[1], kw2[2], fresh, kw[0], kw[1], kw[2], kept);
}

/* ---- RPL-6: alignment of the channels on one star ----------------------- */
/* align_rgb.c: "the recorded area stands in for the live selection". */
SUITE(nde_scratch_rgbalign);

CASE(nde_scratch_rgbalign, one_star_with_another_selection,
	.file = "shifted.fit",
	.steps = LIST("fmul 0.9", ON_STAR, "rgbalign -psf", "fmul 0.8"),
	.edits = LIST("select " ON_FIXED, "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", ON_STAR, "rgbalign -psf", "fmul 0.8"), .flags = ONLY_RGB)

CASE(nde_scratch_rgbalign, one_star_there_and_back_with_another_selection,
	.file = "shifted.fit",
	.steps = LIST("fmul 0.9", ON_STAR, "rgbalign -psf"),
	.edits = LIST("select " ON_FIXED, "amend arith.fmul 1 coeff=0.7", "amend arith.fmul 1 coeff=0.9"),
	.flags = ONLY_RGB)

CASE(nde_scratch_rgbalign, one_star_without_a_selection,
	.file = "shifted.fit",
	.steps = LIST("fmul 0.9", ON_STAR, "rgbalign -psf", "fmul 0.8"),
	.edits = LIST("select nothing", "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", ON_STAR, "rgbalign -psf", "fmul 0.8"), .flags = ONLY_RGB)

CASE(nde_scratch_rgbalign, one_star_amend_the_step_after_it_without_a_selection,
	.file = "shifted.fit",
	.steps = LIST(ON_STAR, "rgbalign -psf", "fmul 0.8"),
	.edits = LIST("select nothing", "amend arith.fmul 1 coeff=0.5"),
	.want = LIST(ON_STAR, "rgbalign -psf", "fmul 0.5"), .flags = ONLY_RGB)

CASE(nde_scratch_rgbalign, control_one_star_with_the_same_selection,
	.file = "shifted.fit",
	.steps = LIST("fmul 0.9", ON_STAR, "rgbalign -psf", "fmul 0.8"),
	.edits = LIST("select " ON_STAR, "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", ON_STAR, "rgbalign -psf", "fmul 0.8"), .flags = ONLY_RGB)

CASE(nde_scratch_rgbalign, control_pattern_with_another_selection,
	.file = "shifted.fit",
	.steps = LIST("fmul 0.9", "boxselect 60 40 64 64", "rgbalign -dft", "fmul 0.8"),
	.edits = LIST("select " ON_FIXED, "amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", "boxselect 60 40 64 64", "rgbalign -dft", "fmul 0.8"), .flags = ONLY_RGB)

/* The selection belongs to the user: an edit of the history leaves it alone.
 * And the alignment is checked without the program: the channels of
 * shifted.fit are 3 and 2 pixels apart, afterwards the star is at one place. */
static double centre(const layer_state *l, int c, gboolean vertical) {
	double sum = 0., m = 0.;
	for (int y = STAR_Y - 12; y <= STAR_Y + 12; y++)
		for (int x = STAR_X - 12; x <= STAR_X + 12; x++) {
			double p = MAX(0., ((float *)l->px)[c * l->rx * l->ry + y * l->rx + x] - 0.25);
			sum += p;
			m += p * (vertical ? y : x);
		}
	return m / sum;
}

Test(nde_scratch_rgbalign, the_star_is_aligned_and_the_selection_kept) {
	int d = PLAIN | RGB;
	write_images(d);
	open_document(d, "shifted.fit");
	state *in = look();
	cr_assert_float_eq(centre(&in->l[0], 1, FALSE) - centre(&in->l[0], 0, FALSE), 3., 0.1, "setup");
	do_steps(LIST("fmul 0.9", ON_STAR, "rgbalign -psf"), NULL);
	do_edit("select " ON_FIXED);
	const rectangle before = com.selection;
	do_edit("amend arith.fmul 1 coeff=1");
	state *out = look();
	cr_assert(!memcmp(&before, &com.selection, sizeof before), "the selection was changed");
	for (int c = 1; c < 3; c++)
		for (int v = 0; v < 2; v++)
			cr_assert_float_eq(centre(&out->l[0], c, v), centre(&out->l[0], 0, v), 0.15,
					"channel %d is %.2f pixels off in %c", c, centre(&out->l[0], c, v) - centre(&out->l[0], 0, v), v ? 'y' : 'x');
}

/* ---- RPL-7: commands that change the image without a record ------------- */
/* NDE.rst: "Every operation that changes pixels is recorded".  Such a step may
 * be opaque: then an edit before it may be refused, but the steps after it
 * "stay editable" (Barriers). */
SUITE(nde_scratch_unrecorded);

CASE(nde_scratch_unrecorded, ssr_amend_a_step_before_there_and_back,
	.steps = LIST("fmul 0.9", "ssr", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5", "amend arith.fmul 1 coeff=0.9"), .flags = REFUSAL_OK)

CASE(nde_scratch_unrecorded, ssr_amend_a_step_before,
	.steps = LIST("fmul 0.9", "ssr", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.7"),
	.want = LIST("fmul 0.7", "ssr", "fmul 0.8"), .flags = REFUSAL_OK)

CASE(nde_scratch_unrecorded, ssr_amend_a_step_after,
	.steps = LIST("fmul 0.9", "ssr -0.5", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 2 coeff=0.5"),
	.want = LIST("fmul 0.9", "ssr -0.5", "fmul 0.5"))

CASE(nde_scratch_unrecorded, ssr_delete_a_step_after,
	.steps = LIST("fmul 0.9", "ssr", "fmul 0.8"),
	.edits = LIST("delete arith.fmul 2"),
	.want = LIST("fmul 0.9", "ssr"))

CASE(nde_scratch_unrecorded, ssr_inserted,
	.steps = LIST("fmul 0.9", "fmul 0.8"),
	.edits = LIST("insert arith.fmul 2 ssr"),
	.want = LIST("fmul 0.9", "ssr", "fmul 0.8"), .flags = REFUSAL_OK)

CASE(nde_scratch_unrecorded, ssr_as_the_first_step,
	.steps = LIST("ssr", "fmul 0.9", "fmul 0.8"),
	.edits = LIST("amend arith.fmul 1 coeff=0.5"),
	.want = LIST("ssr", "fmul 0.5", "fmul 0.8"))

/* gps reads the time from the first row of a camera image and crops it away. */
static void write_gps_image(void) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, 1, DATA_USHORT), 0);
	guint32 s = 3;
	for (int i = 0; i < W * H; i++)
		f->data[i] = 3000 + 4000 * noise(&s) + i / W * 10;
	guint8 h[44] = { 0, 0, 0, 1, 0, 0, 200, 0, 150 };	/* number, dimensions; the position is 0, 0 */
	const guint32 start = GUINT32_TO_BE(892554211u), end = GUINT32_TO_BE(892554213u);
	h[17] = h[25] = h[33] = 0x33;
	memcpy(h + 18, &start, 4);
	memcpy(h + 26, &end, 4);
	memcpy(h + 34, &end, 4);
	memcpy(f->data, h, sizeof h);
	f->keywords.exposure = 2.;
	cr_assert_eq(savefits("own.fit", f), 0);
	clearfits(f);
	free(f);
}

static void gps_case(edit_case c) {
	write_gps_image();
	c.file = "own.fit";
	c.flags |= ONLY_PLAIN | ONLY_U16 | ONLY_MONO;
	run_case(&c);
}

Test(nde_scratch_unrecorded, gps_amend_a_step_before_there_and_back) {
	gps_case((edit_case) {
		.steps = LIST("fill 9000 50 50 20 20", "gps", "fmul 0.8"),
		.edits = LIST("amend arith.fmul 1 coeff=0.5", "amend arith.fill 1 level=30000;x=50;y=50;w=20;h=20", "amend arith.fill 1 level=9000;x=50;y=50;w=20;h=20", "amend arith.fmul 1 coeff=0.8"),
		.flags = REFUSAL_OK });
}

Test(nde_scratch_unrecorded, gps_amend_a_step_after) {
	gps_case((edit_case) {
		.steps = LIST("fill 9000 50 50 20 20", "gps -crop=3", "fmul 0.8"),
		.edits = LIST("amend arith.fmul 1 coeff=0.5"),
		.want = LIST("fill 9000 50 50 20 20", "gps -crop=3", "fmul 0.5") });
}

Test(nde_scratch_unrecorded, control_gps_as_the_first_step) {
	gps_case((edit_case) {
		.steps = LIST("gps", "fmul 0.8"),
		.edits = LIST("amend arith.fmul 1 coeff=0.5"),
		.want = LIST("gps", "fmul 0.5") });
}
