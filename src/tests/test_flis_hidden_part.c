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
 * test_flis_hidden_part — a warning when a part of the layer is left out because
 * it is outside the canvas.
 *
 * Decision of the maintainer: "Select all" selects the canvas; if an operation
 * that changes or removes pixels then leaves out a part of the layer, which would
 * show when the layer is moved, "at least a warning should be emitted".
 *
 * Rule: the area comes from the selection, the selection reaches an edge of the
 * canvas and the active layer goes on beyond that edge: one warning
 * (siril_log_warning()) for each operation, which is carried out nevertheless.
 * No warning in all other cases.  The wording is not tested: a warning counts
 * when the same command does not give it in a control case, numbers left aside.
 *
 * Expected pixels: the file of the layer opened alone, with the visible part of
 * the layer selected in it.
 *
 * "Select all" itself and the menu: _audit/fix/acceptance/batch5/t_hidden.py.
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
static GPtrArray *warned;	/* the warnings since the last command was started */

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	g_string_append(said, msg);
	if (!g_strcmp0(color, "salmon")) {	/* siril_log_warning() */
		/* the numbers of a message differ from case to case */
		gchar *w = g_strdup(msg);
		for (gchar *c = w; *c; c++)
			if (g_ascii_isdigit(*c))
				*c = '#';
		g_ptr_array_add(warned, w);
	}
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
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	warned = g_ptr_array_new();
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-hid-XXXXXX", NULL);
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

TestSuite(flis_hidden_part, .init = setup, .fini = teardown, .timeout = 90);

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
/* beyond one edge of the canvas only */
static const place RIGHT = { "a layer that goes on to the right", 0, 0, 160, 90 };
static const place LEFT = { "a layer that goes on to the left", -40, 0, 160, 90 };
static const place TOP = { "a layer that goes on above", 0, -30, 120, 120 };
static const place BOTTOM = { "a layer that goes on below", 0, 0, 120, 120 };
/* beyond two edges, and not at the others */
static const place EDGE = { "a layer over the corner", 80, 60, 60, 50 };
static const place CORNER = { "a layer that ends at the edges", 60, 40, 60, 50 };
static const place WHOLE = { "a layer of the size of the canvas", 0, 0, CW, CH };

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
	g_ptr_array_set_size(warned, 0);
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

/* ---- the commands that change only what is selected ------------------------ */

static const char *commands[] = { "fill 5000", "ffill 5000", "crop", "rotate 90", "rotate 30" };
enum { FILL, FFILL, CROP, ROTATE90, ROTATE30 };

/* p NULL: an ordinary image */
static outcome on_place(const place *p, rectangle selection, const char *line) {
	interactive = FALSE;
	layer_file(p ? p : &WHOLE, 1);
	if (p)
		open_layered(p);
	else
		open_alone();
	com.selection = selection;
	return run(line);
}

static void remember(GHashTable *known) {
	for (guint i = 0; i < warned->len; i++)
		g_hash_table_add(known, warned->pdata[i]);
}

/* the warnings that are not among the known ones */
static int new_warnings(GHashTable *known) {
	int n = 0;
	for (guint i = 0; i < warned->len; i++)
		n += !g_hash_table_contains(known, warned->pdata[i]);
	return n;
}

typedef struct {
	const place *p;
	rectangle selection;
	rectangle control;	/* also partly off the layer, but at no edge of the canvas */
} hidden_case;

static const hidden_case left_out[] = {
	{ &LARGE, { 0, 0, CW, CH } },
	{ &LARGE, { 0, 20, 40, 40 } },
	{ &LARGE, { 80, 20, 40, 40 } },
	{ &LARGE, { 40, 0, 40, 40 } },
	{ &LARGE, { 40, 50, 40, 40 } },
	{ &LARGE, { 80, 50, 40, 40 } },
	{ &RIGHT, { 0, 0, CW, CH } },
	{ &RIGHT, { 80, 20, 40, 40 } },
	{ &LEFT, { 0, 0, CW, CH } },
	{ &LEFT, { 0, 20, 40, 40 } },
	{ &TOP, { 0, 0, CW, CH } },
	{ &TOP, { 40, 0, 40, 40 } },
	{ &BOTTOM, { 0, 0, CW, CH } },
	{ &BOTTOM, { 40, 50, 40, 40 } },
	{ &EDGE, { 0, 0, CW, CH }, { 64, 46, 40, 36 } },
};

static const hidden_case nothing_left_out[] = {
	{ &LARGE, { 40, 30, 40, 40 } },
	{ &LARGE, { 1, 1, CW - 2, CH - 2 } },
	{ &RIGHT, { 0, 0, 80, CH } },
	{ &LEFT, { 40, 0, 80, CH } },
	{ &TOP, { 0, 40, CW, 50 } },
	{ &BOTTOM, { 0, 0, CW, 50 } },
	{ &WHOLE, { 0, 0, CW, CH } },
	{ NULL, { 0, 0, CW, CH } },
	{ NULL, { 0, 0, 40, 40 } },
	{ NULL, { 80, 50, 40, 40 } },
};

/* the selection reaches the edges, the layer does not go beyond them */
static const hidden_case inside_the_canvas[] = {
	{ &SMALL, { 0, 0, CW, CH }, { 14, 6, 40, 36 } },
	{ &CORNER, { 0, 0, CW, CH }, { 50, 30, 40, 40 } },
};

static GHashTable *control_warnings(const hidden_case *k, const char *line) {
	GHashTable *known = g_hash_table_new(g_str_hash, g_str_equal);
	on_place(NULL, (rectangle){ 40, 30, 40, 40 }, line);
	remember(known);
	if (k && k->control.w) {
		on_place(k->p, k->control, line);
		remember(known);
	}
	return known;
}

static void count_warnings(int c, const hidden_case *k, size_t n, int expected) {
	for (; n; n--, k++) {
		GHashTable *known = control_warnings(k, commands[c]);
		outcome o = on_place(k->p, k->selection, commands[c]);
		int have = new_warnings(known);
		const rectangle *s = &k->selection;
		cr_expect_eq(o.ret, 0, "\"%s\", %s, selected %d %d %d %d: failed with %d", commands[c], k->p ? k->p->name : "an ordinary image", s->x, s->y, s->w, s->h, o.ret);
		cr_expect_eq(have, expected, "\"%s\", %s, selected %d %d %d %d: %d new warnings, expected %d", commands[c],
				k->p ? k->p->name : "an ordinary image", s->x, s->y, s->w, s->h, have, expected);
	}
}

/* only the visible part is changed: the same as if it is selected in the file of the layer */
static void visible_part_only(int c) {
	for (size_t i = 0; i < G_N_ELEMENTS(left_out); i++) {
		const hidden_case *k = &left_out[i];
		const place *p = k->p;
		const rectangle *s = &k->selection;
		rectangle a = { MAX(s->x, p->x) - p->x, MAX(s->y, p->y) - p->y };
		a.w = MIN(s->x + s->w, p->x + p->w) - p->x - a.x;
		a.h = MIN(s->y + s->h, p->y + p->h) - p->y - a.y;
		layer_file(p, 1);
		open_alone();
		com.selection = a;
		outcome want = run(commands[c]);
		cr_assert_eq(want.ret, 0, "setup");
		outcome have = on_place(p, *s, commands[c]);
		cr_expect_eq(have.ret, 0, "\"%s\", %s, selected %d %d %d %d: failed with %d", commands[c], p->name, s->x, s->y, s->w, s->h, have.ret);
		if (have.ret)
			continue;
		/* the layer is moved into the canvas */
		memset(&com.selection, 0, sizeof com.selection);
		do_command("flis_setposition S 0 0");
		have.px = gfit->fdata;
		gchar *d = px_difference(&have, &want);
		cr_expect_null(d, "\"%s\", %s, selected %d %d %d %d, then moved: %s", commands[c], p->name, s->x, s->y, s->w, s->h, d);
	}
}

#define TESTS(name, c) \
	Test(flis_hidden_part, name ## _warns_when_a_part_is_left_out) { count_warnings(c, left_out, G_N_ELEMENTS(left_out), 1); } \
	Test(flis_hidden_part, name ## _does_not_warn_otherwise) { count_warnings(c, nothing_left_out, G_N_ELEMENTS(nothing_left_out), 0); } \
	Test(flis_hidden_part, name ## _does_not_warn_inside_the_canvas) { count_warnings(c, inside_the_canvas, G_N_ELEMENTS(inside_the_canvas), 0); } \
	Test(flis_hidden_part, name ## _changes_the_visible_part) { visible_part_only(c); }

TESTS(fill, FILL)
TESTS(ffill, FFILL)
TESTS(crop, CROP)
TESTS(rotate_90, ROTATE90)
TESTS(rotate_30, ROTATE30)

/* the area selected with the command, and the operation started by Python */
static void selected_by_command(int c) {
	for (int python = 0; python < 2; python++) {
		GHashTable *known = control_warnings(NULL, commands[c]);
		layer_file(&LARGE, 1);
		open_layered(&LARGE);
		do_command("boxselect 0 0 120 90");
		cr_expect(com.selection.x == 0 && com.selection.y == 0 && com.selection.w == CW && com.selection.h == CH);
		interactive = python;
		outcome o = run(commands[c]);
		interactive = FALSE;
		int have = new_warnings(known);
		cr_expect_eq(o.ret, 0);
		cr_expect_eq(have, 1, "\"%s\" after boxselect 0 0 120 90%s: %d new warnings, expected 1", commands[c], python ? ", from Python" : "", have);
	}
}
Test(flis_hidden_part, fill_after_boxselect) { selected_by_command(FILL); }
Test(flis_hidden_part, ffill_after_boxselect) { selected_by_command(FFILL); }
Test(flis_hidden_part, crop_after_boxselect) { selected_by_command(CROP); }
Test(flis_hidden_part, rotate_after_boxselect) { selected_by_command(ROTATE90); }

Test(flis_hidden_part, each_operation_warns_once) {
	GHashTable *known = control_warnings(NULL, "fill 5000");
	on_place(&LARGE, (rectangle){ 0, 0, CW, CH }, "fill 5000");
	int first = new_warnings(known);
	com.selection = (rectangle){ 0, 0, CW, CH };
	run("fill 6000");
	int second = new_warnings(known);
	cr_expect(first == 1 && second == 1, "%d and %d new warnings, expected 1 and 1", first, second);
}

/* The other layer goes on beyond the canvas, the active one does not. */
Test(flis_hidden_part, only_the_active_layer_counts) {
	for (size_t c = 0; c < G_N_ELEMENTS(commands); c++) {
		GHashTable *known = control_warnings(NULL, commands[c]);
		layer_file(&LARGE, 1);
		open_layered(&LARGE);
		do_command("flis_active_layer 1");
		com.selection = (rectangle){ 0, 0, CW, CH };
		outcome o = run(commands[c]);
		cr_expect_eq(o.ret, 0);
		cr_expect_eq(new_warnings(known), 0, "\"%s\": a warning about a layer that is not active", commands[c]);
	}
}

/* ---- typed coordinates, no selection, measuring ---------------------------- */

Test(flis_hidden_part, no_warning_for_typed_coordinates) {
	/* in the layer: up to the edges of the canvas; across them; the whole layer */
	static const char *areas[] = { "25 15 120 90", "10 5 60 60", "0 0 200 160" };
	static const char *cmds[] = { "fill 5000", "ffill 5000", "crop" };
	for (size_t c = 0; c < G_N_ELEMENTS(cmds); c++) {
		GHashTable *known = control_warnings(NULL, cmds[c]);
		for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
			gchar *line = g_strdup_printf("%s %s", cmds[c], areas[i]);
			outcome o = on_place(&LARGE, (rectangle){ 0 }, line);
			cr_expect_eq(o.ret, 0, "\"%s\" failed", line);
			cr_expect_eq(new_warnings(known), 0, "\"%s\": a warning", line);
		}
	}
}

/* typed coordinates win: the selection, all of the canvas, is not used */
Test(flis_hidden_part, no_warning_for_typed_coordinates_with_a_selection) {
	static const char *cmds[] = { "fill 5000", "ffill 5000", "crop" };
	for (size_t c = 0; c < G_N_ELEMENTS(cmds); c++) {
		GHashTable *known = control_warnings(NULL, cmds[c]);
		gchar *line = g_strdup_printf("%s 60 50 30 20", cmds[c]);
		outcome o = on_place(&LARGE, (rectangle){ 0, 0, CW, CH }, line);
		cr_expect_eq(o.ret, 0, "\"%s\" failed", line);
		cr_expect_eq(new_warnings(known), 0, "\"%s\": a warning", line);
	}
}

/* Without a selection the whole layer is processed, also what is not visible. */
Test(flis_hidden_part, without_a_selection_the_whole_layer) {
	static const char *cmds[] = { "fill 5000", "rotate 90", "rotate 30" };
	static const place *places[] = { &LARGE, &RIGHT, &LEFT, &TOP, &BOTTOM, &EDGE };
	for (size_t c = 0; c < G_N_ELEMENTS(cmds); c++)
		for (size_t i = 0; i < G_N_ELEMENTS(places); i++) {
			layer_file(places[i], 1);
			open_alone();
			outcome want = run(cmds[c]);
			GHashTable *known = g_hash_table_new(g_str_hash, g_str_equal);
			remember(known);
			outcome have = on_place(places[i], (rectangle){ 0 }, cmds[c]);
			cr_expect_eq(new_warnings(known), 0, "\"%s\", %s, nothing selected: a warning", cmds[c], places[i]->name);
			gchar *d = px_difference(&have, &want);
			cr_expect_null(d, "\"%s\", %s, nothing selected: %s", cmds[c], places[i]->name, d);
			if (c == 0)
				for (gsize n = 0; n < (gsize)have.w * have.h; n++)
					if (have.px[n] != 5000.f / 65535.f) {
						cr_expect(FALSE, "%s: a part of the layer was not filled", places[i]->name);
						break;
					}
		}
}

Test(flis_hidden_part, no_warning_when_only_measured) {
	static const char *cmds[] = { "stat", "bg", "entropy" };
	for (size_t c = 0; c < G_N_ELEMENTS(cmds); c++) {
		GHashTable *known = control_warnings(NULL, cmds[c]);
		outcome o = on_place(&LARGE, (rectangle){ 0, 0, CW, CH }, cmds[c]);
		cr_expect_eq(o.ret, 0, "\"%s\" failed", cmds[c]);
		cr_expect_eq(new_warnings(known), 0, "\"%s\": a warning", cmds[c]);
	}
}
