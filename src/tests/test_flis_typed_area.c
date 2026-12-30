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
 * test_flis_typed_area — coordinates typed as arguments of a command win over
 * an active selection.
 *
 * Decision of the maintainer: "typed coordinates should win over a selection".
 * Those of crop, fill and ffill are of the active layer, those of flis_crop and
 * flis_canvas_crop of the canvas.  Where the selection is makes no difference,
 * also when nothing of it is on the layer.  Without typed coordinates the
 * selection applies.  Typed coordinates that are not valid are an error, the
 * selection is not used instead.  The command leaves the selection as it was.
 *
 * Expected values: fill and crop are calculated here; all of them are compared
 * with the file of the layer opened alone, the same area selected in it and the
 * command given without coordinates.
 *
 * Sequences (seqpsf -at=), siril-cli and Python:
 * _audit/fix/acceptance/batch5/t_typed.py.
 */

#include <math.h>
#include <stdio.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define CW 120		/* the canvas */
#define CH 90

static gchar *dir, *old_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	(void)color;
	fputs(msg, stdout);
	g_string_append(said, msg);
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
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = .9;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-typ-XXXXXX", NULL);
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

TestSuite(flis_typed_area, .init = setup, .fini = teardown, .timeout = 90);

static void do_command(const char *line) {
	com.script = TRUE;
	int r = processcommand(line, TRUE);
	cr_assert_eq(r, 0, "setup: \"%s\" failed with %d", line, r);
}

/* ---- images; all coordinates count from the top left --------------------- */

static double noise(guint32 *s) {
	*s = *s * 1664525u + 1013904223u;
	return (*s >> 8) / 16777216.0 - 0.5;
}

/* w x h pixels, a slope, so that no two areas have the same values, and stars
 * at (20,20) and every 40 pixels from there, and at (9,10) */
static void write_image(const char *name, int w, int h, int nb, double level) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, w, h, nb, DATA_FLOAT), 0);
	guint32 s = 7;
	for (int c = 0; c < nb; c++)
		for (int y = 0; y < h; y++)
			for (int x = 0; x < w; x++) {
				double v = level + .002 * x + .001 * y + .01 * c + .001 * noise(&s);
				double dx = remainder(x - 20 - c, 40), dy = remainder(y - 20, 40), ex = x - 9 - c, ey = y - 10;
				double a = .2 + .05 * (x / 40) + .08 * (y / 40);
				v += a * exp(-(dx * dx + dy * dy) / 5.) + .15 * exp(-(ex * ex + ey * ey) / 3.);
				f->fpdata[c][(h - 1 - y) * w + x] = v;
			}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

typedef struct { const char *name; int x, y, w, h; } place;
static const place SMALL = { "a layer smaller than the canvas", 30, 20, 60, 50 };
static const place LARGE = { "a layer larger than the canvas", -25, -15, 200, 160 };
static void layer_file(const place *p, int nb) {
	write_image("layer.fit", p->w, p->h, nb, .05);
}

/* base.fit with layer.fit above it, active, at its place */
static void open_layered(const place *p) {
	memset(&com.selection, 0, sizeof com.selection);
	write_image("base.fit", CW, CH, 1, .3);
	do_command("load base.fit");
	do_command("flis_addlayer layer.fit -name=S");
	gchar *line = g_strdup_printf("flis_setposition S %d %d", p->x, p->y);
	do_command(line);
	g_free(line);
	do_command("flis_active_layer S");
	cr_assert_eq(gfit->rx, p->w);
	cr_assert_eq(flis_canvas_rx(), CW);
	cr_assert_eq(flis_canvas_ry(), CH);
}

static void open_alone(void) {
	memset(&com.selection, 0, sizeof com.selection);
	do_command("load layer.fit");
}

/* ---- what a command did -------------------------------------------------- */

typedef struct {
	int ret, w, h, nb;
	float *px;
	gchar **lines;
	int x, y;
	guint steps;
} outcome;

/* interactive: not in a script file but with cmd() of a Python script, as when
 * typed in the window: a few commands use the selection only then */
static gboolean interactive;

static outcome run(const char *line) {
	outcome o = { 0 };
	com.script = !interactive;
	com.python_command = interactive;	/* waits for the end of the command */
	g_string_truncate(said, 0);
	guint before = nde_history_live_count();
	o.ret = processcommand(line, TRUE);
	int worker = GPOINTER_TO_INT(waiting_for_thread());
	if (interactive && !o.ret)
		o.ret = worker;
	com.script = TRUE;
	com.python_command = FALSE;
	o.steps = nde_history_live_count() - before;
	o.w = gfit->rx;
	o.h = gfit->ry;
	o.nb = gfit->naxes[2];
	o.px = g_memdup2(gfit->fdata, (gsize)o.w * o.h * o.nb * sizeof(float));
	o.lines = g_strsplit(said->str, "\n", -1);
	if (com.uniq->layers) {
		o.x = flis_active_layer()->position_x;
		o.y = flis_active_layer()->position_y;
	}
	return o;
}

static gchar *px_difference(const outcome *a, const outcome *want) {
	if (a->w != want->w || a->h != want->h || a->nb != want->nb)
		return g_strdup_printf("%dx%dx%d, expected %dx%dx%d", a->w, a->h, a->nb, want->w, want->h, want->nb);
	gsize bad = 0, n = (gsize)a->w * a->h * a->nb;
	int x0 = a->w, y0 = a->h;
	for (gsize i = 0; i < n; i++)
		if (a->px[i] != want->px[i]) {
			bad++;
			int x = i % a->w, y = a->h - 1 - (i / a->w) % a->h;
			x0 = MIN(x0, x);
			y0 = MIN(y0, y);
		}
	return bad ? g_strdup_printf("%zu of %zu pixels are not as expected, from %d,%d", bad, n, x0, y0) : NULL;
}

/* ---- the cases ------------------------------------------------------------ */

typedef struct {
	const place *p;		/* NULL: an ordinary image, of the size of SMALL */
	rectangle typed;	/* in coordinates of the layer */
	rectangle selection;	/* on the canvas */
	const char *what;
} typed_case;

static const typed_case cases[] = {
	{ NULL, { 10, 5, 20, 16 }, { 0, 0, 0, 0 }, "no selection" },
	{ NULL, { 10, 5, 20, 16 }, { 35, 28, 20, 20 }, "selection elsewhere" },
	{ NULL, { 10, 5, 20, 16 }, { 20, 10, 30, 20 }, "overlapping selection" },
	{ NULL, { 10, 5, 20, 16 }, { 0, 0, 60, 50 }, "everything selected" },
	{ &SMALL, { 10, 5, 20, 16 }, { 0, 0, 0, 0 }, "no selection" },
	{ &SMALL, { 30, 25, 20, 16 }, { 35, 28, 20, 20 }, "selection elsewhere on the layer, near its corner" },
	{ &SMALL, { 10, 5, 20, 16 }, { 65, 45, 20, 20 }, "selection elsewhere on the layer" },
	{ &SMALL, { 10, 5, 20, 16 }, { 45, 30, 30, 20 }, "overlapping selection" },
	{ &SMALL, { 10, 5, 20, 16 }, { 10, 5, 20, 16 }, "the same numbers on the canvas" },
	{ &SMALL, { 10, 5, 20, 16 }, { 75, 50, 40, 35 }, "selection partly on the layer" },
	{ &SMALL, { 10, 5, 20, 16 }, { 95, 72, 20, 15 }, "selection not on the layer" },
	{ &SMALL, { 10, 5, 20, 16 }, { 4, 2, 20, 14 }, "selection not on the layer, but within its size" },
	{ &LARGE, { 110, 70, 20, 16 }, { 5, 5, 20, 20 }, "selection elsewhere on the layer" },
	{ &LARGE, { 110, 70, 20, 16 }, { 80, 50, 30, 30 }, "overlapping selection" },
	{ &LARGE, { 1, 2, 20, 10 }, { 5, 5, 20, 20 }, "typed area off the canvas, but on the layer" },
};

static void open_case(const typed_case *k, int nb) {
	layer_file(k->p ? k->p : &SMALL, nb);
	if (k->p)
		open_layered(k->p);
	else
		open_alone();
}

static float *copy_of(const fits *f) {
	return g_memdup2(f->fdata, (gsize)f->rx * f->ry * f->naxes[2] * sizeof(float));
}

/* calculated: what fill 5000 or crop make of the image */
static outcome calculated(const float *px, int w, int h, int nb, rectangle a, gboolean crop) {
	outcome o = { .w = crop ? a.w : w, .h = crop ? a.h : h, .nb = nb };
	o.px = g_new(float, (gsize)o.w * o.h * nb);
	for (int c = 0; c < nb; c++)
		for (int y = 0; y < o.h; y++)
			for (int x = 0; x < o.w; x++) {
				int u = crop ? x + a.x : x, v = crop ? y + a.y : y;
				gboolean in = u >= a.x && u < a.x + a.w && v >= a.y && v < a.y + a.h;
				o.px[((gsize)c * o.h + o.h - 1 - y) * o.w + x] = in && !crop ? 5000.f / 65535.f : px[((gsize)c * h + h - 1 - v) * w + u];
			}
	return o;
}

enum { COMPUTED = 1, CROPS = 2, MASKED = 4 };

/* before: the words up to the coordinates, after: those behind them */
static void typed_wins(const char *before, const char *after, int flags, int nb, gboolean from_python) {
	for (size_t i = 0; i < G_N_ELEMENTS(cases); i++) {
		const typed_case *k = &cases[i];
		const rectangle *t = &k->typed, *s = &k->selection;
		interactive = FALSE;
		gchar *line = g_strdup_printf("%s %d %d %d %d%s", before, t->x, t->y, t->w, t->h, after);
		gchar *plain = g_strdup_printf("%s%s", before, after);
#define WHERE2 "\"%s\", %s, %s: "
#define THERE2 line, k->p ? k->p->name : "an ordinary image", k->what
		layer_file(k->p ? k->p : &SMALL, nb);
		open_alone();
		if (flags & MASKED)
			do_command("mask_from_lum");
		com.selection = *t;
		outcome want = run(plain);
		cr_assert_eq(want.ret, 0, "setup: \"%s\" on a selection failed", plain);
		open_case(k, nb);
		if (flags & MASKED)
			do_command("mask_from_lum");
		float *px = copy_of(gfit);
		int w = gfit->rx, h = gfit->ry;
		com.selection = *s;
		interactive = from_python;
		outcome have = run(line);
		cr_expect_eq(have.ret, 0, WHERE2 "failed with %d", THERE2, have.ret);
		if (have.ret)
			continue;
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, WHERE2 "%s", THERE2, d);
		if (flags & COMPUTED) {
			outcome calc = calculated(px, w, h, nb, *t, (flags & CROPS) != 0);
			d = px_difference(&have, &calc);
			cr_expect_null(d, WHERE2 "not as calculated: %s", THERE2, d);
		}
		if (k->p) {
			int dx = flags & CROPS ? t->x : 0, dy = flags & CROPS ? t->y : 0;
			cr_expect(have.x == k->p->x + dx && have.y == k->p->y + dy, WHERE2 "the layer is at %d,%d", THERE2, have.x, have.y);
		}
		cr_expect_eq(have.steps, 1u, WHERE2 "%u steps were recorded", THERE2, have.steps);
		/* an ordinary image that was cropped may no longer have the selected area */
		gboolean same = !memcmp(&com.selection, s, sizeof(rectangle));
		cr_expect(same || (!k->p && flags & CROPS && !com.selection.w), WHERE2 "the selection became %d %d %d %d", THERE2,
				com.selection.x, com.selection.y, com.selection.w, com.selection.h);
	}
}

#define TYPED(name, before, after, flags) \
	Test(flis_typed_area, name ## _in_a_script) { typed_wins(before, after, flags, 1, FALSE); } \
	Test(flis_typed_area, name ## _in_a_script_colour) { typed_wins(before, after, flags, 3, FALSE); } \
	Test(flis_typed_area, name ## _from_python) { typed_wins(before, after, flags, 1, TRUE); }

TYPED(crop, "crop", "", COMPUTED | CROPS)
TYPED(fill, "fill 5000", "", COMPUTED)
TYPED(ffill, "ffill 5000", "", 0)
TYPED(fill_with_mask, "fill 5000", " -mask", MASKED)
TYPED(ffill_with_mask, "ffill 5000", " -mask", MASKED)

/* ---- coordinates that are not valid --------------------------------------- */

static void invalid_is_refused(const char *before, gboolean selected) {
	static const char *bad[] = { "10 5", "10 5 20", "a b c d", "10 5 20 x", "-1 5 20 16", "10 -5 20 16", "10 5 -20 16",
		"10 5 0 16", "10 5 20 0", "50 40 20 16", "0 0 61 50", "70 10 5 5", "10 5 20 16 3" };
	static const rectangle sels[] = { { 45, 30, 20, 20 }, { 95, 72, 20, 15 }, { 20, 10, 25, 20 } };
	interactive = FALSE;
	for (int layered = 0; layered < 2; layered++)
		for (size_t i = 0; i < G_N_ELEMENTS(bad); i++)
			for (size_t j = 0; j < (selected ? G_N_ELEMENTS(sels) : 1); j++) {
				if (g_str_has_prefix(before, "fill") && i == G_N_ELEMENTS(bad) - 1)
					continue;	/* fill has always ignored more than four numbers: not decided */
				const typed_case k = { layered ? &SMALL : NULL };
				rectangle s = { 0 };
				if (selected)	/* an ordinary image has 60x50 pixels */
					s = layered ? sels[j] : (rectangle){ 5 + 10 * (int)j, 8, 20, 20 };
				open_case(&k, 1);
				outcome was = { .w = gfit->rx, .h = gfit->ry, .nb = 1, .px = copy_of(gfit) };
				com.selection = s;
				gchar *line = g_strdup_printf("%s %s", before, bad[i]);
				outcome have = run(line);
				gchar *what = g_strdup_printf("\"%s\", %s, selection %d %d %d %d", line, layered ? SMALL.name : "an ordinary image", s.x, s.y, s.w, s.h);
				cr_expect_neq(have.ret, 0, "%s: accepted", what);
				gchar *d = px_difference(&have, &was);
				cr_expect_null(d, "%s: the image was changed: %s", what, d);
				cr_expect_eq(have.steps, 0u, "%s: a step was recorded", what);
				cr_expect_arr_eq(&com.selection, &s, sizeof(rectangle), "%s: the selection was changed", what);
			}
}
Test(flis_typed_area, crop_invalid_with_a_selection) { invalid_is_refused("crop", TRUE); }
Test(flis_typed_area, fill_invalid_with_a_selection) { invalid_is_refused("fill 5000", TRUE); }
Test(flis_typed_area, ffill_invalid_with_a_selection) { invalid_is_refused("ffill 5000", TRUE); }
Test(flis_typed_area, crop_invalid_without_a_selection) { invalid_is_refused("crop", FALSE); }
Test(flis_typed_area, fill_invalid_without_a_selection) { invalid_is_refused("fill 5000", FALSE); }
Test(flis_typed_area, ffill_invalid_without_a_selection) { invalid_is_refused("ffill 5000", FALSE); }

/* ---- without coordinates the selection applies ----------------------------- */

Test(flis_typed_area, without_coordinates_the_selection_applies) {
	const rectangle s = { 10, 5, 20, 16 };
	static const char *lines[] = { "crop", "fill 5000" };
	interactive = FALSE;
	for (int nb = 1; nb <= 3; nb += 2)
		for (int i = 0; i < 2; i++) {
			layer_file(&SMALL, nb);
			open_alone();
			outcome calc = calculated(gfit->fdata, gfit->rx, gfit->ry, nb, s, i == 0);
			com.selection = s;
			outcome have = run(lines[i]);
			cr_expect_eq(have.ret, 0);
			gchar *d = px_difference(&have, &calc);
			cr_expect_null(d, "%s, %d channels: %s", lines[i], nb, d);
		}
}

/* ---- the history has the typed area ---------------------------------------- */

static void amend_first(const char *op, const char *params) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len && !id; i++) {
		nde_record *r = a->pdata[i];
		if (!strcmp(r->op_id, op))
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert_neq(id, 0, "setup: no step %s", op);
	gchar *line = g_strdup_printf("flis_amend %ld \"%s\"", (long)id, params);
	do_command(line);
	g_free(line);
}

static void history_has_the_typed_area(const char *before) {
	const rectangle t = { 10, 5, 20, 16 };
	interactive = FALSE;
	gchar *line = g_strdup_printf("%s 10 5 20 16", before);
	for (int i = 0; i < 2; i++) {
		layer_file(&SMALL, 1);
		open_alone();
		do_command("fmul 0.5");
		com.selection = t;
		outcome want = run(before);
		cr_assert_eq(want.ret, 0, "setup");
		open_layered(&SMALL);
		do_command("fmul 0.8");
		com.selection = i ? (rectangle){ 4, 2, 20, 14 } : (rectangle){ 35, 28, 20, 20 };	/* beside the layer, elsewhere on it */
		outcome have = run(line);
		cr_expect_eq(have.ret, 0, "\"%s\" failed", line);
		if (have.ret)
			continue;
		amend_first("arith.fmul", "coeff=0.5");
		have.w = gfit->rx;
		have.h = gfit->ry;
		have.px = gfit->fdata;
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, "\"%s\", after an earlier step was edited: %s", line, d);
	}
}
Test(flis_typed_area, crop_is_repeated_on_the_typed_area) { history_has_the_typed_area("crop"); }
Test(flis_typed_area, fill_is_repeated_on_the_typed_area) { history_has_the_typed_area("fill 5000"); }
Test(flis_typed_area, ffill_is_repeated_on_the_typed_area) { history_has_the_typed_area("ffill 5000"); }

/* ---- the commands of the canvas --------------------------------------------- */

/* The typed area 35 25 50 40 is inside SMALL, which is at 30,20. */
static void canvas_typed(const char *cmd, gboolean pixels) {
	static const rectangle sels[] = { { 0 }, { 0, 0, 20, 15 }, { 40, 30, 60, 50 }, { 95, 72, 20, 15 }, { 0, 0, CW, CH } };
	static const char *bad[] = { "35 25", "35 25 50", "a b c d", "-1 25 50 40", "35 25 0 40", "100 25 50 40", "35 25 50 40 3" };
	interactive = FALSE;
	for (size_t i = 0; i < G_N_ELEMENTS(sels); i++)
		for (int python = 0; python < 2; python++) {
			const rectangle *s = &sels[i];
			layer_file(&SMALL, 1);
			open_layered(&SMALL);
			com.selection = *s;
			interactive = python;
			gchar *line = g_strdup_printf("%s 35 25 50 40", cmd);
			outcome o = run(line);
			interactive = FALSE;
			cr_expect_eq(o.ret, 0, "%s, selection %d %d %d %d: failed", line, s->x, s->y, s->w, s->h);
			flis_layer_t *base = com.uniq->layers->data;
			cr_expect(flis_canvas_rx() == 50 && flis_canvas_ry() == 40, "%s, selection %d %d %d %d: the canvas is %dx%d", line,
					s->x, s->y, s->w, s->h, (int)flis_canvas_rx(), (int)flis_canvas_ry());
			cr_expect(o.w == (pixels ? 50 : 60) && o.h == (pixels ? 40 : 50) && o.x == (pixels ? 0 : -5) && o.y == (pixels ? 0 : -5),
					"%s, selection %d %d %d %d: the small layer has %dx%d at %d,%d", line, s->x, s->y, s->w, s->h, o.w, o.h, o.x, o.y);
			cr_expect(base->position_x == (pixels ? 0 : -35) && base->position_y == (pixels ? 0 : -25), "%s: the large layer is at %d,%d",
					line, base->position_x, base->position_y);
		}
	for (size_t i = 0; i < G_N_ELEMENTS(bad); i++) {
		layer_file(&SMALL, 1);
		open_layered(&SMALL);
		com.selection = (rectangle){ 40, 30, 20, 20 };
		gchar *line = g_strdup_printf("%s %s", cmd, bad[i]);
		cr_expect_neq(run(line).ret, 0, "%s with a selection: accepted", line);
		cr_expect(flis_canvas_rx() == CW && flis_canvas_ry() == CH && gfit->rx == 60, "%s with a selection: something was cropped", line);
	}
}
Test(flis_typed_area, flis_crop) { canvas_typed("flis_crop", TRUE); }
Test(flis_typed_area, flis_canvas_crop) { canvas_typed("flis_canvas_crop", FALSE); }
