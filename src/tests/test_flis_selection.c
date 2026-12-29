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
 * test_flis_selection — the area selected on the canvas of a layered image is
 * the area that is measured or changed in the active layer.
 *
 * The rules are the maintainer's (audit findings LAY-03 and LAY-04):
 *  - the selection is on the canvas, boxselect sets it, the canvas is its limit;
 *  - a command that works on the active layer uses the part of the selection
 *    that is on it, and says so when that is not all of it;
 *  - without any part on the layer it is refused and nothing changes; it never
 *    works on the whole layer instead;
 *  - the history repeats a step on the area that was really used;
 *  - the selection itself is not changed by this;
 *  - coordinates typed as arguments of such a command are of the layer.
 *
 * The expected values come from the file of the layer opened alone, as an
 * ordinary image, with the same area selected there in its own coordinates.
 * That way does not involve any layer.  fill, crop and the median are also
 * calculated here.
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
	com.headless = TRUE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 256;
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = .9;
	com.pref.phot_set.inner = 6.;	/* the ring around a star fits in the areas below */
	com.pref.phot_set.outer = 9.;
	com.pref.phot_set.force_radius = TRUE;
	com.pref.phot_set.aperture = 4.;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-sel-XXXXXX", NULL);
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

TestSuite(flis_selection, .init = setup, .fini = teardown, .timeout = 90);
TestSuite(flis_layerboxselect, .init = setup, .fini = teardown, .timeout = 60);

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
static const place EDGE = { "a layer partly off the canvas", 80, 60, 60, 50 };
static const place WHOLE = { "a layer as large as the canvas", 0, 0, CW, CH };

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

/* ---- the areas ----------------------------------------------------------- */

typedef struct {
	const place *p;
	rectangle canvas;	/* selected */
	rectangle local;	/* the part on the layer, in its coordinates; w 0: none */
	gboolean clipped;
} area;

static const area areas[] = {
	{ &SMALL, { 40, 30, 20, 20 }, { 10, 10, 20, 20 }, FALSE },
	{ &SMALL, { 30, 20, 60, 50 }, { 0, 0, 60, 50 }, FALSE },
	{ &SMALL, { 20, 10, 30, 30 }, { 0, 0, 20, 20 }, TRUE },	/* its corner */
	{ &SMALL, { 0, 0, CW, CH }, { 0, 0, 60, 50 }, TRUE },	/* everything */
	{ &SMALL, { 75, 55, 40, 30 }, { 45, 35, 15, 15 }, TRUE },
	{ &LARGE, { 85, 55, 20, 20 }, { 110, 70, 20, 20 }, FALSE },
	{ &LARGE, { 0, 0, 30, 30 }, { 25, 15, 30, 30 }, FALSE },
	{ &EDGE, { 90, 65, 20, 25 }, { 10, 5, 20, 25 }, FALSE },
	{ &EDGE, { 70, 50, 30, 30 }, { 0, 0, 20, 20 }, TRUE },
	{ &WHOLE, { 50, 10, 20, 20 }, { 50, 10, 20, 20 }, FALSE },
};
static const area nothing[] = {
	{ &SMALL, { 95, 72, 20, 15 } },	/* in both directions, and not in the layer's size either */
	{ &SMALL, { 5, 5, 20, 12 } },	/* but within the layer's size */
	{ &SMALL, { 90, 30, 20, 20 } },	/* touches it */
	{ &EDGE, { 10, 10, 20, 20 } },
};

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

/* Lines that say nothing about the result: the command itself, times; and
 * places of stars, whose coordinates are the maintainer's to choose. */
static gboolean is_result(const char *l) {
	static const char *not[] = { "Running command", "xecution", "time", "x0=", "y0=", "X0=", "Y0=", "(x,y)", "enter", "RA", "coordinate" };
	for (size_t i = 0; i < G_N_ELEMENTS(not); i++)
		if (strstr(l, not[i]))
			return FALSE;
	return strpbrk(l, "0123456789") != NULL;
}

static gboolean has_line(gchar **lines, const char *l) {
	return g_strv_contains((const gchar *const *)lines, l);
}

/* a line without its numbers */
static gchar *kind(const char *l) {
	GString *s = g_string_new(NULL);
	for (; *l; l++)
		if (!strchr("0123456789.,-+", *l))
			g_string_append_c(s, *l);
	return g_string_free(s, FALSE);
}

/* a message that there is not in the run on the same area of the layer alone */
static gboolean says_more(gchar **a, gchar **b) {
	for (; *a; a++) {
		gchar *k = kind(*a);
		gboolean found = !*k;
		for (gchar **q = b; *q && !found; q++) {
			gchar *z = kind(*q);
			found = !strcmp(k, z);
			g_free(z);
		}
		g_free(k);
		if (!found)
			return TRUE;
	}
	return FALSE;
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

enum { MEASURES = 1, MOVES = 2, INTERACTIVE = 4, RGB_ONLY = 8 };

/* The command on the selection, on the canvas and on the layer alone. */
static void selection_is_used(const char *line, int flags) {
	int tried = 0;
	for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
		const area *a = &areas[i];
		interactive = (flags & INTERACTIVE) != 0;
		layer_file(a->p, flags & RGB_ONLY ? 3 : 1);
		open_alone();
		com.selection = a->local;
		outcome want = run(line);
		if (want.ret || strstr(said->str, "failed with error"))
			continue;	/* the area is no good for this command in any image */
		tried++;
		open_layered(a->p);
		com.selection = a->canvas;
		outcome have = run(line);
		const rectangle *c = &a->canvas;
#define WHERE "\"%s\", %s at %d,%d, selection %d %d %d %d: "
#define THERE line, a->p->name, a->p->x, a->p->y, c->x, c->y, c->w, c->h
		cr_expect_eq(have.ret, 0, WHERE "failed with %d", THERE, have.ret);
		if (have.ret)
			continue;
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, WHERE "%s", THERE, d);
		for (gchar **l = want.lines; *l; l++)
			if (flags & MEASURES && is_result(*l) && !has_line(have.lines, *l))
				cr_expect_fail(WHERE "expected \"%s\"", THERE, *l);
		if (a->clipped)
			cr_expect(says_more(have.lines, want.lines), WHERE "no message that a part is not on the layer", THERE);
		if (flags & MOVES)
			cr_expect(have.x == a->p->x + a->local.x && have.y == a->p->y + a->local.y, WHERE "the result is at %d,%d", THERE, have.x, have.y);
		else {
			cr_expect(have.x == a->p->x && have.y == a->p->y, WHERE "the layer moved", THERE);
			cr_expect_arr_eq(&com.selection, c, sizeof(rectangle), WHERE "the selection was changed", THERE);
		}
	}
	cr_assert_geq(tried, 3, "setup: only %d areas are good for \"%s\"", tried, line);
}

/* Nothing of the selection on the layer: refused, nothing changes. */
static void nothing_is_refused(const char *line, int flags) {
	for (size_t i = 0; i < G_N_ELEMENTS(nothing); i++) {
		const area *a = &nothing[i];
		const rectangle *c = &a->canvas;
		interactive = (flags & INTERACTIVE) != 0;
		layer_file(a->p, flags & RGB_ONLY ? 3 : 1);
		open_layered(a->p);
		outcome before = { .w = gfit->rx, .h = gfit->ry, .nb = gfit->naxes[2] };
		before.px = g_memdup2(gfit->fdata, (gsize)before.w * before.h * before.nb * sizeof(float));
		com.selection = *c;
		outcome have = run(line);
		cr_expect_neq(have.ret, 0, WHERE "not refused", THERE);
		gchar *d = px_difference(&have, &before);
		cr_expect_null(d, WHERE "the layer was changed: %s", THERE, d);
		cr_expect_eq(have.steps, 0u, WHERE "a step was recorded", THERE);
		cr_expect_arr_eq(&com.selection, c, sizeof(rectangle), WHERE "the selection was changed", THERE);
	}
}

#define COMMAND(name, line, flags) \
	Test(flis_selection, name ## _uses_the_selection) { selection_is_used(line, flags); } \
	Test(flis_selection, name ## _refuses_a_selection_off_the_layer) { nothing_is_refused(line, flags); }

COMMAND(fill, "fill 5000", 0)
COMMAND(ffill, "ffill 5000", 0)
COMMAND(crop, "crop", MOVES)
COMMAND(stat, "stat", MEASURES)
COMMAND(stat_main, "stat main", MEASURES)
COMMAND(bg, "bg", MEASURES)
COMMAND(entropy, "entropy", MEASURES)
COMMAND(psf, "psf 0", MEASURES)
COMMAND(setmag, "setmag 5", MEASURES | INTERACTIVE)
COMMAND(findstar, "findstar", MEASURES | INTERACTIVE)
COMMAND(rgbalign_dft, "rgbalign -dft", RGB_ONLY)
COMMAND(rgbalign_psf, "rgbalign -psf", RGB_ONLY)

/* rotate changes the size: only the pixels are compared, its place on the
 * canvas is tested with the geometry */
static void rotation(const char *line) {
	for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
		const area *a = &areas[i];
		const rectangle *c = &a->canvas;
		layer_file(a->p, 1);
		open_alone();
		com.selection = a->local;
		outcome want = run(line);
		cr_assert_eq(want.ret, 0, "setup");
		open_layered(a->p);
		com.selection = *c;
		outcome have = run(line);
		cr_expect_eq(have.ret, 0, WHERE "failed", THERE);
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, WHERE "%s", THERE, d);
		if (a->clipped)
			cr_expect(says_more(have.lines, want.lines), WHERE "no message that a part is not on the layer", THERE);
	}
}
Test(flis_selection, rotate_by_a_right_angle_uses_the_selection) { rotation("rotate 90"); }
Test(flis_selection, rotate_uses_the_selection) { rotation("rotate 10"); }
Test(flis_selection, rotate_refuses_a_selection_off_the_layer) { nothing_is_refused("rotate 10", 0); }

/* ---- calculated here ------------------------------------------------------ */

static int by_value(const void *a, const void *b) { return (*(float *)a > *(float *)b) - (*(float *)a < *(float *)b); }

Test(flis_selection, fill_and_median_as_calculated) {
	for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
		const area *a = &areas[i];
		const rectangle *c = &a->canvas, *l = &a->local;
		const char *line = "stat, fill 5000";
		layer_file(a->p, 1);
		open_layered(a->p);
		float *px = g_memdup2(gfit->fdata, gfit->rx * gfit->ry * sizeof(float));
		int w = gfit->rx, h = gfit->ry, n = 0, bad = 0;
		float *in = g_new(float, l->w * l->h);
		for (int y = l->y; y < l->y + l->h; y++)
			for (int x = l->x; x < l->x + l->w; x++)
				in[n++] = px[(h - 1 - y) * w + x];
		qsort(in, n, sizeof(float), by_value);
		double median = n % 2 ? in[n / 2] : (in[n / 2 - 1] + in[n / 2]) / 2.;
		com.selection = *c;
		outcome o = run("stat");	/* takes the median from a histogram, which is not exact */
		double found = -1.;
		for (gchar **q = o.lines; *q; q++) {
			const char *m = strstr(*q, "Median: ");
			if (m)
				found = g_ascii_strtod(m + 8, NULL);
		}
		cr_expect_float_eq(found, median * 65535., 12., WHERE "the median is %.1f, expected %.1f", THERE, found, median * 65535.);
		com.selection = *c;
		cr_expect_eq(processcommand("fill 5000", TRUE), 0);
		for (int k = 0; k < w * h; k++) {
			int x = k % w, y = h - 1 - k / w;
			gboolean inside = x >= l->x && x < l->x + l->w && y >= l->y && y < l->y + l->h;
			bad += fabs(gfit->fdata[k] - (inside ? 5000. / 65535. : px[k])) > 1e-7;
		}
		cr_expect_eq(bad, 0, WHERE "%d pixels are wrong after fill", THERE, bad);
		g_free(in);
		g_free(px);
	}
}

/* ---- the history --------------------------------------------------------- */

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

/* The step is repeated on the area that was used, whatever is selected then,
 * and wherever the layer was moved: the same steps on the layer alone. */
static void history_uses_the_same_area(const char *line) {
	for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
		const area *a = &areas[i];
		const rectangle *c = &a->canvas;
		layer_file(a->p, 1);
		open_alone();
		do_command("fmul 0.5");
		com.selection = a->local;
		outcome want = run(line);
		cr_assert_eq(want.ret, 0, "setup");
		open_layered(a->p);
		do_command("fmul 0.8");
		com.selection = *c;
		outcome have = run(line);
		cr_expect_eq(have.ret, 0, WHERE "failed", THERE);
		if (have.ret)
			continue;
		do_command("flis_setposition S 3 4");
		com.selection = (rectangle){ 4, 5, 12, 12 };
		amend_first("arith.fmul", "coeff=0.5");
		have.w = gfit->rx;
		have.h = gfit->ry;
		have.px = gfit->fdata;
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, WHERE "after an earlier step was edited: %s", THERE, d);
	}
}
Test(flis_selection, fill_is_repeated_on_its_area) { history_uses_the_same_area("fill 5000"); }
Test(flis_selection, ffill_is_repeated_on_its_area) { history_uses_the_same_area("ffill 5000"); }
Test(flis_selection, crop_is_repeated_on_its_area) { history_uses_the_same_area("crop"); }
Test(flis_selection, rotate_is_repeated_on_its_area) { history_uses_the_same_area("rotate 10"); }

/* ---- typed coordinates are of the layer ---------------------------------- */

static void typed_coordinates(const char *line, const char *without, gboolean moves) {
	const rectangle l = { 10, 5, 40, 30 };
	layer_file(&SMALL, 1);
	open_alone();
	com.selection = l;
	outcome want = run(without);
	cr_assert_eq(want.ret, 0, "setup");
	open_layered(&SMALL);
	outcome have = run(line);
	cr_assert_eq(have.ret, 0);
	gchar *d = px_difference(&have, &want);
	cr_assert_null(d, "\"%s\": %s", line, d);
	cr_assert_eq(have.x, moves ? 40 : 30);	/* the remaining pixels stay at their place on the canvas */
	cr_assert_eq(have.y, moves ? 25 : 20);
}
Test(flis_selection, crop_with_typed_coordinates) { typed_coordinates("crop 10 5 40 30", "crop", TRUE); }
Test(flis_selection, fill_with_typed_coordinates) { typed_coordinates("fill 5000 10 5 40 30", "fill 5000", FALSE); }
Test(flis_selection, ffill_with_typed_coordinates) { typed_coordinates("ffill 5000 10 5 40 30", "ffill 5000", FALSE); }
Test(flis_selection, typed_coordinates_outside_the_layer_are_refused) {
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	cr_expect_neq(processcommand("crop 40 30 40 30", TRUE), 0);
	cr_expect_neq(processcommand("fill 5000 40 30 40 30", TRUE), 0);
	cr_expect_neq(processcommand("ffill 5000 40 30 40 30", TRUE), 0);
	cr_expect_eq(gfit->rx, 60);
}

/* ---- boxselect: the canvas is the limit ----------------------------------- */

static void expect_selection(int x, int y, int w, int h, const char *what) {
	const rectangle *s = &com.selection;
	cr_expect(s->x == x && s->y == y && s->w == w && s->h == h, "%s: the selection is %d %d %d %d, expected %d %d %d %d",
			what, s->x, s->y, s->w, s->h, x, y, w, h);
}

Test(flis_selection, boxselect_is_limited_by_the_canvas) {
	static const place *places[] = { &SMALL, &LARGE, &EDGE, &WHOLE };
	static const rectangle good[] = { { 0, 0, CW, CH }, { 100, 70, 20, 20 }, { 5, 5, 10, 10 }, { 60, 40, 60, 50 } };
	static const rectangle bad[] = { { 0, 0, CW + 1, 20 }, { 0, 0, 20, CH + 1 }, { 110, 80, 11, 5 }, { 110, 80, 5, 11 }, { 130, 20, 20, 20 } };
	for (size_t k = 0; k < G_N_ELEMENTS(places); k++) {
		layer_file(places[k], 1);
		open_layered(places[k]);
		for (size_t i = 0; i < G_N_ELEMENTS(good) + G_N_ELEMENTS(bad); i++) {
			gboolean ok = i < G_N_ELEMENTS(good);
			rectangle r = ok ? good[i] : bad[i - G_N_ELEMENTS(good)];
			com.selection = (rectangle){ 1, 2, 3, 4 };
			gchar *line = g_strdup_printf("boxselect %d %d %d %d", r.x, r.y, r.w, r.h);
			gchar *what = g_strdup_printf("%s, %s", places[k]->name, line);
			int ret = processcommand(line, TRUE);
			cr_expect_eq(!ret, ok, "%s: %s", what, ret ? "refused" : "accepted");
			if (ok)
				expect_selection(r.x, r.y, r.w, r.h, what);
			else
				expect_selection(1, 2, 3, 4, what);
			g_free(what);
			g_free(line);
		}
	}
}

/* Another layer becomes active, or a command runs that does not need it. */
Test(flis_selection, a_selection_on_the_canvas_is_kept) {
	static const char *lines[] = { "fmul 0.9", "flis_active_layer 1", "flis_active_layer S", "flis_setopacity S 0.5", "asinh 5", "flis_layer_list" };
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	com.selection = (rectangle){ 95, 72, 20, 15 };
	for (size_t i = 0; i < G_N_ELEMENTS(lines); i++) {
		cr_expect_eq(processcommand(lines[i], TRUE), 0, "%s failed", lines[i]);
		expect_selection(95, 72, 20, 15, lines[i]);
	}
}

/* flis_crop and flis_canvas_crop work on the canvas. */
static void canvas_command(const char *line) {
	static const place *places[] = { &SMALL, &LARGE, &EDGE };
	for (size_t k = 0; k < G_N_ELEMENTS(places); k++) {
		layer_file(places[k], 1);
		open_layered(places[k]);
		com.selection = (rectangle){ 95, 65, 25, 20 };
		cr_expect_eq(processcommand(line, TRUE), 0, "%s, %s: refused", places[k]->name, line);
		cr_expect(flis_canvas_rx() == 25 && flis_canvas_ry() == 20, "%s, %s: the canvas is %dx%d",
				places[k]->name, line, (int)flis_canvas_rx(), (int)flis_canvas_ry());
	}
}
Test(flis_selection, flis_crop_uses_any_selection) { canvas_command("flis_crop"); }
Test(flis_selection, flis_canvas_crop_uses_any_selection) { canvas_command("flis_canvas_crop"); }

/* An image without layers: as before, and as in the reference build. */
Test(flis_selection, without_layers_nothing_changes) {
	layer_file(&SMALL, 1);
	open_alone();
	do_command("boxselect 10 10 50 40");
	expect_selection(10, 10, 50, 40, "boxselect");
	cr_expect_neq(processcommand("boxselect 10 10 51 40", TRUE), 0);
	expect_selection(10, 10, 50, 40, "a refused boxselect");
	do_command("boxselect");
	do_command("boxselect -clear");
	expect_selection(0, 0, 0, 0, "boxselect -clear");
	do_command("boxselect 40 30 20 20");
	do_command("resample 0.5");
	do_command("stat");
	expect_selection(0, 0, 0, 0, "a selection outside the smaller image");
}

/* ---- layerboxselect, a new command ---------------------------------------- */

static gboolean printed(const char *numbers) {
	return strstr(said->str, numbers) != NULL;
}

Test(flis_layerboxselect, sets_the_same_selection) {
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	cr_assert_eq(processcommand("layerboxselect 10 5 40 30", TRUE), 0);
	expect_selection(40, 25, 40, 30, "layerboxselect 10 5 40 30 on a layer at 30,20");
	g_string_truncate(said, 0);
	cr_expect_eq(processcommand("layerboxselect", TRUE), 0);
	cr_expect(printed(": 10 5 40 30\n"), "not printed in coordinates of the layer: %s", said->str);
	g_string_truncate(said, 0);
	cr_expect_eq(processcommand("boxselect", TRUE), 0);
	cr_expect(printed(": 40 25 40 30\n"));
	outcome o = run("crop");
	cr_expect(o.ret == 0 && o.w == 40 && o.h == 30 && o.x == 40 && o.y == 25);
}

Test(flis_layerboxselect, prints_like_boxselect) {
	layer_file(&SMALL, 1);
	open_alone();
	static const char *args[] = { "", " 10 5 40 30", "", " 1 2 3 4", " -clear", "", " -clear 3", " 1 2 3", " a b c d", " 1 1 0 5" };
	for (size_t i = 0; i < G_N_ELEMENTS(args); i++) {	/* an image without layers: the same command */
		rectangle before = com.selection, after;
		gchar *a = g_strdup_printf("boxselect%s", args[i]), *b = g_strdup_printf("layerboxselect%s", args[i]);
		outcome want = run(a);
		after = com.selection;
		com.selection = before;
		outcome have = run(b);
		cr_expect_eq(have.ret, want.ret, "%s: %d instead of %d", b, have.ret, want.ret);
		cr_expect_arr_eq(&com.selection, &after, sizeof(rectangle), "%s: another selection", b);
		for (gchar **l = want.lines; *l; l++)
			if (**l && !strstr(*l, "boxselect") && !has_line(have.lines, *l))
				cr_expect_fail("%s: does not say \"%s\"", b, *l);
		com.selection = after;
	}
}

Test(flis_layerboxselect, clears_the_selection) {
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	com.selection = (rectangle){ 40, 25, 40, 30 };
	cr_expect_eq(processcommand("layerboxselect -clear", TRUE), 0);
	expect_selection(0, 0, 0, 0, "layerboxselect -clear");
}

Test(flis_layerboxselect, the_layer_is_its_limit) {
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	cr_expect_eq(processcommand("layerboxselect 0 0 60 50", TRUE), 0, "the whole layer is refused");
	expect_selection(30, 20, 60, 50, "the whole layer");
	static const char *bad[] = { "layerboxselect 0 0 61 50", "layerboxselect 0 0 60 51", "layerboxselect 30 20 60 50", "layerboxselect 60 0 5 5" };
	for (size_t i = 0; i < G_N_ELEMENTS(bad); i++) {
		cr_expect_neq(processcommand(bad[i], TRUE), 0, "%s: accepted", bad[i]);
		expect_selection(30, 20, 60, 50, bad[i]);
	}
}

/* What is off the canvas cannot be selected. */
Test(flis_layerboxselect, is_clipped_to_the_canvas) {
	layer_file(&LARGE, 1);
	open_layered(&LARGE);
	outcome part = run("layerboxselect 0 0 100 100");
	cr_expect_eq(part.ret, 0);
	expect_selection(0, 0, 75, 85, "the part on the canvas");
	outcome all = run("layerboxselect 30 20 50 50");
	cr_expect_eq(all.ret, 0);
	expect_selection(5, 5, 50, 50, "an area on the canvas");
	cr_expect(says_more(part.lines, all.lines), "no message that a part is off the canvas");
	cr_expect_neq(processcommand("layerboxselect 0 0 20 10", TRUE), 0, "nothing of it is on the canvas: accepted");
	cr_expect_neq(processcommand("layerboxselect 150 110 20 20", TRUE), 0, "nothing of it is on the canvas: accepted");
	expect_selection(5, 5, 50, 50, "after a refusal");
}

/* The selection of the canvas in coordinates of the layer: they can be
 * negative, or more than its size. */
Test(flis_layerboxselect, prints_a_selection_off_the_layer) {
	layer_file(&SMALL, 1);
	open_layered(&SMALL);
	com.selection = (rectangle){ 20, 10, 100, 80 };
	g_string_truncate(said, 0);
	cr_expect_eq(processcommand("layerboxselect", TRUE), 0);
	cr_expect(printed(": -10 -10 100 80\n"), "%s", said->str);
	com.selection = (rectangle){ 95, 72, 20, 15 };
	g_string_truncate(said, 0);
	cr_expect_eq(processcommand("layerboxselect", TRUE), 0);
	cr_expect(printed(": 65 52 20 15\n"), "%s", said->str);
	expect_selection(95, 72, 20, 15, "after printing it");
}

/* ---- registration of the layers ------------------------------------------- */

/* Stars at the places of a pattern of 64x64 pixels with its corner at (x,y) of
 * the image; the first one is the brightest. */
static const int pattern[][2] = { { 30, 28 }, { 15, 14 }, { 47, 18 }, { 20, 46 }, { 45, 45 }, { 33, 12 } };
static void add_pattern(fits *f, int x, int y, double scale) {
	for (size_t k = 0; k < G_N_ELEMENTS(pattern); k++)
		for (int j = -7; j <= 7; j++)
			for (int i = -7; i <= 7; i++) {
				int u = x + pattern[k][0] + i, v = y + pattern[k][1] + j;
				if (u >= 0 && v >= 0 && u < f->rx && v < f->ry)
					f->fdata[(f->ry - 1 - v) * f->rx + u] += scale * (k ? .15 + .02 * k : .5) * exp(-(i * i + j * j) / 5.);
			}
}

static fits *sky(int w, int h, guint32 seed) {
	fits *f = flis_test_make_mono_fits(w, h, .1f);
	for (int i = 0; i < w * h; i++)
		f->fdata[i] += .002 * noise(&seed);
	return f;
}

/* where the brightest star of a layer is on the canvas */
static void brightest(const flis_layer_t *l, int *x, int *y) {
	size_t m = 0;
	for (size_t i = 0; i < l->fit->rx * l->fit->ry; i++)
		if (l->fit->fdata[i] > l->fit->fdata[m])
			m = i;
	*x = l->position_x + m % l->fit->rx;
	*y = l->position_y + l->fit->ry - 1 - m / l->fit->rx;
}

/* The second layer has its corner at (at.x,at.y) and the size at.w x at.h.  The
 * selected part of the canvas has the pattern in both layers, displaced by
 * (5,-3) in the second one.  The pixels of the second layer that have the same
 * numbers as that part, taken for its own coordinates, show the pattern with
 * another displacement, if it has an offset.  Correct is when the stars of the
 * selected part coincide. */
static void register_on(const char *method, rectangle at, rectangle part, rectangle selection, gboolean second_is_reference) {
	fits *a = sky(320, 240, 1), *b = sky(at.w, at.h, 2);
	add_pattern(a, part.x, part.y, 1.);
	add_pattern(b, part.x - at.x + 5, part.y - at.y - 3, 1.);
	if (at.x || at.y)
		add_pattern(b, part.x - 9, part.y + 7, .8);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	flis_test_add_layer(a, "a");
	flis_layer_t *second = flis_test_add_layer(b, "b");
	second->position_x = at.x;
	second->position_y = at.y;
	com.uniq->canvas_w = 320;
	com.uniq->canvas_h = 240;
	uniq_set_active_layer(com.uniq, 0);
	com.selection = selection;
	com.script = TRUE;
	gchar *line = g_strdup_printf("flis_register_layers -method=%s -ref=%s", method, second_is_reference ? "b" : "a");
	cr_assert_eq(processcommand(line, TRUE), 0, "%s was refused or failed", line);
	int x0, y0, x1, y1;
	brightest(com.uniq->layers->data, &x0, &y0);
	brightest(com.uniq->layers->next->data, &x1, &y1);
	cr_assert(abs(x1 - x0) <= 1 && abs(y1 - y0) <= 1, "%s: the star of the selected area is at %d,%d in one layer and at %d,%d in the other",
			line, x0, y0, x1, y1);
	expect_selection(selection.x, selection.y, selection.w, selection.h, "after the registration");
}

static const rectangle PART = { 150, 100, 64, 64 };
/* a selection of 96x96 of which 64x64 are on both layers, at the corner of the second */
static const rectangle CORNER = { 70, 40, 64, 64 }, AROUND = { 38, 8, 96, 96 };
static const rectangle AT_0 = { 0, 0, 320, 240 }, AT_70_10 = { 70, 10, 320, 240 }, AT_70_40 = { 70, 40, 320, 240 },
	SMALL_AT_0 = { 0, 0, 240, 190 }, SMALL_AT_70_10 = { 70, 10, 240, 190 };
Test(flis_selection, register_dft_uses_the_area) { register_on("dft", AT_70_10, PART, PART, FALSE); }
Test(flis_selection, register_dft_uses_the_area_of_a_smaller_layer) { register_on("dft", SMALL_AT_70_10, PART, PART, FALSE); }
Test(flis_selection, register_dft_uses_the_common_part) { register_on("dft", AT_70_40, CORNER, AROUND, FALSE); }
Test(flis_selection, register_kombat_uses_the_area) { register_on("kombat", AT_70_10, PART, PART, TRUE); }
Test(flis_selection, register_kombat_uses_the_part_on_the_reference) { register_on("kombat", AT_70_40, CORNER, AROUND, TRUE); }
/* the same without an offset */
Test(flis_selection, register_dft_control) { register_on("dft", AT_0, PART, PART, FALSE); }
Test(flis_selection, register_dft_control_corner) { register_on("dft", AT_0, CORNER, CORNER, FALSE); }
Test(flis_selection, register_dft_control_smaller) { register_on("dft", SMALL_AT_0, PART, PART, FALSE); }
Test(flis_selection, register_kombat_control) { register_on("kombat", AT_0, PART, PART, TRUE); }
Test(flis_selection, register_kombat_control_corner) { register_on("kombat", AT_0, CORNER, CORNER, TRUE); }
/* Not about the selection, and not in the audit: a layer smaller than the
 * reference, the area inside both.  Pixels outside the smaller one were read. */
Test(flis_selection, register_kombat_of_a_smaller_layer) { register_on("kombat", SMALL_AT_0, PART, PART, FALSE); }
Test(flis_selection, register_without_a_common_part_is_refused) {
	fits *a = sky(320, 240, 1), *b = sky(100, 80, 2);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	flis_test_add_layer(a, "a");
	flis_layer_t *second = flis_test_add_layer(b, "b");
	second->position_x = 10;
	second->position_y = 10;
	com.uniq->canvas_w = 320;
	com.uniq->canvas_h = 240;
	uniq_set_active_layer(com.uniq, 0);
	com.selection = (rectangle){ 200, 100, 64, 64 };
	cr_expect_neq(processcommand("flis_register_layers -method=dft -ref=a", TRUE), 0);
	cr_expect_neq(processcommand("flis_register_layers -method=kombat -ref=b", TRUE), 0);
	cr_expect_eq(a->rx, 320u);
	cr_expect_eq(b->rx, 100u);
	cr_expect_eq(second->position_x, 10);
	cr_expect_eq(nde_history_live_count(), 0u);
	expect_selection(200, 100, 64, 64, "after a refusal");
}
