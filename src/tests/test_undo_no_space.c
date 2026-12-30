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
 * test_undo_no_space — undo and redo, and opening a layered file, when the
 * swap folder is full.
 *
 * The maintainer on operations (answer 3): "if the state save fails because the
 * disk is full then the operation should never be carried out".  Undo stores
 * the present state for redo, and redo the one for undo, so the same holds for
 * them (default of the coordinator):
 *  - they are refused with the reason and change nothing if something would be
 *    lost;
 *  - else they work, and the way back is there;
 *  - and with space again both work.
 * A file is opened all the same, with a warning: nothing is lost by looking.
 */

#include <errno.h>
#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/nde/nde_snapstore.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	write_start_image("c.fit", 2, 3);
	write_start_image("m.fit", 3, 1);
}
TestSuite(undo_no_space, .init = setup, .fini = session_end, .timeout = 120);

#define FOR_GOOD 1000000
static const guint failures[] = { 1, 2, 3, FOR_GOOD };	/* so many writes find no space, then there is some again */

enum { PLAIN = 1, LAYERED = 2, BOTH = 3 };

static void no_space(guint n) { nde_swap_inject_write_failure_for_tests(n ? ENOSPC : 0, n); }

static gboolean gives_the_reason(void) {
	gchar *t = g_ascii_strdown(said->str, -1);
	gboolean r = strstr(t, "space") || strstr(t, "swap") || strstr(t, "disk is full");
	g_free(t);
	return r;
}

static void open_document(int kind, const char *before) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	DO("load a.fit");
	if (kind == LAYERED) {
		DO("flis_promote -name=A");
		DO("flis_addlayer b.fit -name=B");
	}
	gchar **l = g_strsplit(before, ";", -1);
	for (int i = 0; l[i]; i++)
		if (*l[i])
			DO("%s", l[i]);
	g_strfreev(l);
}

static int step(int dir) {
	g_string_truncate(said, 0);
	int r = undo_display_data(dir);
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
	return r;
}

/* Undo or redo of the last of the steps @before;@what, without space */
static void lacks_space(const char *before, const char *what, int docs) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		if (!(docs & kind))
			continue;
		open_document(kind, before);
		gchar *without = document_text();
		const guint had = undos();
		DO("%s", what);
		cr_assert_eq(undos(), had + 1, "setup: \"%s\" cannot be undone", what);
		gchar *with = document_text();
		cr_assert_str_neq(without, with, "setup: \"%s\" changes nothing", what);
		for (int dir = 0; dir < 2; dir++)
			for (int i = 0; i < G_N_ELEMENTS(failures); i++) {
				open_document(kind, before);
				DO("%s", what);
				if (dir)
					cr_assert_eq(step(UNDO), 0, "setup: undo of \"%s\": %s", what, said->str);
				gchar *title = g_strdup_printf("%s of %s, %s image, %d writes without space", dir ? "redo" : "undo", what,
						kind == PLAIN ? "plain" : "layered", failures[i]);
				gchar *old = everything();
				const guint u = undos(), r = redos();
				no_space(failures[i]);
				const int rc = step(dir ? REDO : UNDO);
				no_space(0);
				gchar *now = everything();
				if (rc || !strcmp(old, now)) {
					cr_expect_str_eq(now, old, "%s: refused, but not all is as before.\nbefore:\n%snow:\n%s", title, old, now);
					cr_expect(gives_the_reason(), "%s: refused without the reason: %s", title, said->str);
					cr_expect_eq(step(dir ? REDO : UNDO), 0, "%s: with space again it does not work: %s", title, said->str);
				} else
					cr_expect(undos() == (dir ? u + 1 : u - 1) && redos() == (dir ? r - 1 : r + 1), "%s: done, but undo has %u entries and redo %u; there were %u and %u",
							title, undos(), redos(), u, r);
				/* there, back and there again */
				for (int k = 0; k < 3; k++) {
					const gboolean done = dir ^ (k == 1);
					if (k)
						cr_expect_eq(step(done ? REDO : UNDO), 0, "%s: then %s does not work: %s", title, done ? "redo" : "undo", said->str);
					gchar *d = document_text();
					cr_expect_str_eq(d, done ? with : without, "%s: %s the wrong image:\n%sexpected:\n%s", title,
							!k ? "it gives" : k == 1 ? "the way back gives" : "the third time gives", d, done ? with : without);
					g_free(d);
				}
				g_free(old);
				g_free(now);
				g_free(title);
			}
		g_free(without);
		g_free(with);
	}
}

#define UNDO_REDO(name, before, what, docs) Test(undo_no_space, name) { lacks_space(before, what, docs); }

UNDO_REDO(first_step, "", "fmul 0.5", BOTH)
UNDO_REDO(second_step, "fmul 0.9", "fmul 0.5", BOTH)
UNDO_REDO(blur, "fmul 0.9", "gauss 1.5", BOTH)
UNDO_REDO(mirror, "fmul 0.9", "mirrorx", BOTH)
UNDO_REDO(crop, "fmul 0.9", "crop 4 3 30 20", BOTH)
UNDO_REDO(step_with_a_mask, "fmul 0.9;mask_from_lum", "fmul 0.5 -mask", BOTH)
UNDO_REDO(mirror_with_a_mask, "fmul 0.9;mask_from_lum", "mirrorx", BOTH)
UNDO_REDO(layer_mask, "fmul 0.9", "flis_setmask B m.fit", LAYERED)
UNDO_REDO(layer_mask_removed, "flis_setmask B m.fit", "flis_clearmask B", LAYERED)
UNDO_REDO(crop_of_all_layers, "fmul 0.9", "flis_crop 4 3 30 20", LAYERED)

/* What stores nothing is done: undo and redo of the opacity */
Test(undo_no_space, control_opacity) {
	open_document(LAYERED, "fmul 0.9");
	DO("flis_setopacity B 0.5");
	no_space(FOR_GOOD);
	cr_expect_eq(step(UNDO), 0, "undo: %s", said->str);
	cr_expect_float_eq(flis_active_layer()->opacity, 1., 1e-6);
	cr_expect_eq(step(REDO), 0, "redo: %s", said->str);
	cr_expect_float_eq(flis_active_layer()->opacity, 0.5, 1e-6);
	no_space(0);
}

/* ---- opening ------------------------------------------------------------- */

#define WORK "fmul 0.9;mask_from_lum;fmul 0.8 -mask;flis_setmask B m.fit"

static void write_file(void) {
	open_document(LAYERED, WORK);
	DO("save doc -flis");
	DO("close");
}

Test(undo_no_space, control_opened_with_space) {
	write_file();
	DO("load doc.fit");
	cr_expect_not(gives_the_reason(), "a warning although there is space: %s", said->str);
}

Test(undo_no_space, opened) {
	write_file();
	DO("load doc.fit");
	gchar *want = document_text();
	for (int i = 0; i < G_N_ELEMENTS(failures); i++) {
		DO("close");
		no_space(failures[i]);
		g_string_truncate(said, 0);
		const int r = do_and_wait("load doc.fit");
		no_space(0);
		cr_assert_eq(r, 0, "%d writes without space: not opened: %s", failures[i], said->str);
		cr_expect(gives_the_reason(), "%d writes without space: opened without a warning: %s", failures[i], said->str);
		gchar *now = document_text();
		cr_expect_str_eq(now, want, "%d writes without space: opened as\n%sinstead of\n%s", failures[i], now, want);
		g_free(now);
	}
	g_free(want);
}

/* Work goes on when there is space again: the pixels are those of a file that
 * was opened with space, and undo gives back what was opened */
Test(undo_no_space, opened_then_space_again) {
	write_file();
	DO("load doc.fit");
	gchar *start = document_text();
	DO("fmul 0.5");
	gchar *want = document_text();
	for (int i = 0; i < G_N_ELEMENTS(failures); i++) {
		DO("close");
		no_space(failures[i]);
		DO("load doc.fit");
		no_space(0);
		DO("fmul 0.5");
		gchar *now = document_text();
		cr_expect_str_eq(now, want, "%d writes without space: a step gives\n%sinstead of\n%s", failures[i], now, want);
		g_free(now);
		cr_expect_eq(step(UNDO), 0, "%s", said->str);
		now = document_text();
		cr_expect_str_eq(now, start, "%d writes without space: undo gives\n%sinstead of\n%s", failures[i], now, start);
		g_free(now);
	}
	g_free(start);
	g_free(want);
}
