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
 * test_rgb_align_undo — the alignment of the colour channels, undo and history.
 *
 * Source of the expectations: NDE.rst ("your capture site must record
 * provenance only after the mutation" has succeeded); the comment at
 * align_activate() in siril_actions.c ("the undo state must only be pushed once
 * the prerequisites are known to be met, otherwise an aborted alignment leaves a
 * no-op entry on the undo stack"); and what every other operation does: one that
 * fails or is cancelled has not happened.  So after it the pixels, the undo and
 * the redo list, the history and the cards are what they were; a successful one
 * is one undo entry and one step, and undo and redo restore exactly.
 *
 * The alignment is started with its command, so that nothing here depends on
 * how the functions below it are divided.  The menu entries are tested in the
 * window (_audit/fix/acceptance/batch11).
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define S 160

typedef enum { STARS, BLOB, FLAT } content;

/* three channels that are shifted against each other */
static void write_image(const char *name, content what) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, S, S, 3, DATA_FLOAT), 0);
	for (int c = 0; c < 3; c++) {
		guint32 s = 7 + c, p = 4711;
		#define RND(x) ((x = x * 1664525u + 1013904223u) >> 8) / 16777216.f
		for (int i = 0; i < S * S; i++)
			f->fpdata[c][i] = 0.1f + (what == FLAT ? 0.f : 0.002f * RND(s));
		const int nb = what == STARS ? 45 : what == BLOB ? 1 : 0;
		for (int k = 0; k < nb; k++) {
			float x = 12 + (S - 24) * RND(p), y = 12 + (S - 24) * RND(p), a = 0.2f + 0.5f * RND(p), w = 5.f;
			if (what == BLOB) {
				x = y = S / 2;
				a = 0.6f;
				w = 60.f;
			}
			x += 2 * c;
			y -= 1.5f * c;
			for (int v = 0; v < S; v++)
				for (int u = 0; u < S; u++) {
					float d = (u - x) * (u - x) + (v - y) * (v - y);
					if (d < 12 * w)
						f->fpdata[c][v * S + u] += a * expf(-d / w);
				}
		}
		for (int i = 0; i < S * S; i++)
			f->fpdata[c][i] = CLAMP(f->fpdata[c][i], 0.f, 1.f);
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static int progress_calls, cancel_at;
static void progress(double fraction, const char *msg) {
	if (g_atomic_int_add(&progress_calls, 1) + 1 == cancel_at)
		processing_request_cancel();
}

static void setup(void) {
	session_begin(FALSE);
	write_image("stars.fit", STARS);
	write_image("blob.fit", BLOB);
	write_image("flat.fit", FLAT);
	cancel_at = -1;
	gui_iface.set_progress = progress;
}
TestSuite(rgb_align_undo, .init = setup, .fini = session_end, .timeout = 120);

/* ---- everything that must stay, or come back ------------------------------ */

typedef struct {
	float *px;
	size_t n;
	GString *lists;
} state;

static state look(void) {
	state s = { .lists = g_string_new("undo:") };
	s.px = pixels_now(&s.n);
	for (GList *l = undo_get_stack(UNDO); l; l = l->next)
		g_string_append_printf(s.lists, " [%s]", ((historic *)l->data)->history);
	g_string_append(s.lists, "\nredo:");
	for (GList *l = undo_get_stack(REDO); l; l = l->next)
		g_string_append_printf(s.lists, " [%s]", ((historic *)l->data)->history);
	guint live = 0;
	GPtrArray *a = nde_history_snapshot_all(&live);
	g_string_append_printf(s.lists, "\nhistory, %u steps in use:", live);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		g_string_append_printf(s.lists, " %ld:%s(%s)", (long)r->record_id, r->op_id, r->params ? r->params : "");
	}
	if (a)
		g_ptr_array_unref(a);
	g_string_append(s.lists, "\ncards:");
	for (GSList *l = gfit->history; l; l = l->next)
		g_string_append_printf(s.lists, " [%s]", (char *)l->data);
	return s;
}

static void forget(state *s) {
	g_free(s->px);
	g_string_free(s->lists, TRUE);
}

static void expect_same(state got, state want, const char *what) {
	cr_assert_eq(got.n, want.n);
	cr_expect(!memcmp(got.px, want.px, got.n * sizeof(float)), "%s: the pixels changed by up to %.3g", what, largest_difference(got.px, want.px, got.n));
	cr_expect_str_eq(got.lists->str, want.lists->str, "%s, now:\n%s\n-- expected:\n%s", what, got.lists->str, want.lists->str);
}

/* An image with something to undo and something to redo */
static void open_image(const char *name, gboolean layered) {
	gchar *load = g_strdup_printf("load %s", name);
	DO(load);
	g_free(load);
	if (layered)
		DO("flis_promote -name=A");
	DO("fmul 0.9");
	DO("fmul 0.8");
	cr_assert_eq(undo_display_data(UNDO), 0);
	cr_assert(is_undo_available() && is_redo_available(), "setup: nothing to undo and redo");
	com.selection = (rectangle){ 0 };
}

/* ---- it fails -------------------------------------------------------------- */

static void fails(const char *image, gboolean layered, rectangle sel, const char *line) {
	open_image(image, layered);
	com.selection = sel;
	state before = look();
	cr_assert_neq(do_command(line), CMD_OK, "setup: the alignment did not fail");
	state after = look();
	expect_same(after, before, line);
	/* and the entries still work */
	cr_assert_eq(undo_display_data(REDO), 0);
	cr_assert_eq(undo_display_data(UNDO), 0);
	state again = look();
	cr_expect(!memcmp(again.px, before.px, again.n * sizeof(float)), "redo and undo after the failure: other pixels");
	forget(&before); forget(&after); forget(&again);
}

#define NOWHERE (rectangle){ 0 }
Test(rgb_align_undo, fails_no_stars_plain) { fails("flat.fit", FALSE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, fails_no_stars_layered) { fails("flat.fit", TRUE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, fails_no_star_in_the_selection_plain) { fails("flat.fit", FALSE, (rectangle){ 20, 20, 40, 40 }, "rgbalign -psf"); }
Test(rgb_align_undo, fails_no_star_in_the_selection_layered) { fails("flat.fit", TRUE, (rectangle){ 20, 20, 40, 40 }, "rgbalign -psf"); }

/* refused before anything starts: these work already */
Test(rgb_align_undo, control_no_selection_plain) { fails("stars.fit", FALSE, NOWHERE, "rgbalign -psf"); }
Test(rgb_align_undo, control_no_selection_layered) { fails("stars.fit", TRUE, NOWHERE, "rgbalign -dft"); }
Test(rgb_align_undo, control_wrong_argument) { fails("stars.fit", FALSE, NOWHERE, "rgbalign -other"); }

/* ---- it is cancelled -------------------------------------------------------- */

/* The user can press Stop at any moment: here at each report of progress in
 * turn.  Either the alignment is made or nothing has happened. */
static void cancelled(gboolean layered, rectangle sel, const char *line) {
	open_image("stars.fit", layered);
	com.selection = sel;
	progress_calls = 0;
	cr_assert_eq(do_command(line), CMD_OK, "setup: %s", said->str);
	const int calls = progress_calls;
	cr_assert_gt(calls, 2, "setup: no progress is reported");
	int stopped = 0, bad = 0;
	GString *report = g_string_new(NULL);
	const int step = MAX(1, calls / 25);
	for (int k = 1; k <= calls; k += step) {
		open_image("stars.fit", layered);
		com.selection = sel;
		state before = look();
		progress_calls = 0;
		cancel_at = k;
		int r = do_command(line);
		cancel_at = -1;
		if (r != CMD_OK) {
			stopped++;
			state after = look();
			const gboolean px = memcmp(before.px, after.px, before.n * sizeof(float)) != 0;
			if (px || strcmp(before.lists->str, after.lists->str)) {
				if (!bad++)
					g_string_append_printf(report, "stopped at report %d of %d:%s\n%s\n-- expected:\n%s\n", k, calls,
							px ? " other pixels" : "", after.lists->str, before.lists->str);
				else if (px)
					g_string_append_printf(report, "stopped at report %d: other pixels\n", k);
			}
			forget(&after);
		}
		forget(&before);
	}
	cr_assert_gt(stopped, 0, "setup: the alignment cannot be cancelled");
	cr_expect_eq(bad, 0, "%d of %d cancelled alignments changed something\n%s", bad, stopped, report->str);
	g_string_free(report, TRUE);
}

Test(rgb_align_undo, cancelled_global_plain) { cancelled(FALSE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, cancelled_global_layered) { cancelled(TRUE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, cancelled_dft_plain) { cancelled(FALSE, (rectangle){ 16, 16, 128, 128 }, "rgbalign -dft"); }

/* ---- it succeeds ------------------------------------------------------------ */

static guint steps_in_use(void) {
	guint live = 0;
	GPtrArray *a = nde_history_snapshot_all(&live);
	if (a)
		g_ptr_array_unref(a);
	return live;
}

static void succeeds(const char *image, gboolean layered, rectangle sel, const char *line) {
	open_image(image, layered);
	com.selection = sel;
	state before = look();
	const guint undo = g_list_length(undo_get_stack(UNDO)), steps = steps_in_use();
	cr_assert_eq(do_command(line), CMD_OK, "%s: %s", line, said->str);
	state after = look();
	cr_expect_gt(largest_difference(before.px, after.px, after.n), 0.01, "nothing was aligned");
	cr_expect_eq(g_list_length(undo_get_stack(UNDO)), undo + 1, "%u undo entries, expected %u", g_list_length(undo_get_stack(UNDO)), undo + 1);
	cr_expect(!is_redo_available(), "a new operation ends what could be redone");
	cr_expect_eq(steps_in_use(), steps + 1, "%u steps, expected %u", steps_in_use(), steps + 1);
	step_id("color.rgb_align");
	cr_assert_eq(undo_display_data(UNDO), 0);
	state undone = look();
	cr_expect(!memcmp(undone.px, before.px, before.n * sizeof(float)), "undo: the pixels differ by up to %.3g", largest_difference(undone.px, before.px, before.n));
	cr_expect_eq(steps_in_use(), steps);
	cr_expect_eq(g_list_length(undo_get_stack(UNDO)), undo);
	cr_assert_eq(undo_display_data(REDO), 0);
	state redone = look();
	expect_same(redone, after, "redo");
	forget(&before); forget(&after); forget(&undone); forget(&redone);
}

Test(rgb_align_undo, control_success_global_plain) { succeeds("stars.fit", FALSE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, control_success_global_layered) { succeeds("stars.fit", TRUE, NOWHERE, "rgbalign -global"); }
Test(rgb_align_undo, control_success_dft_plain) { succeeds("blob.fit", FALSE, (rectangle){ 16, 16, 128, 128 }, "rgbalign -dft"); }
Test(rgb_align_undo, control_success_dft_layered) { succeeds("blob.fit", TRUE, (rectangle){ 16, 16, 128, 128 }, "rgbalign -dft"); }
Test(rgb_align_undo, control_success_kombat_plain) { succeeds("blob.fit", FALSE, (rectangle){ 50, 50, 60, 60 }, "rgbalign -kombat"); }

/* In a script the step is recorded, too */
Test(rgb_align_undo, control_success_in_a_script) {
	open_image("stars.fit", FALSE);
	com.script = TRUE;
	const guint steps = steps_in_use();
	DO("rgbalign -global");
	com.script = FALSE;
	cr_expect_eq(steps_in_use(), steps + 1);
}
