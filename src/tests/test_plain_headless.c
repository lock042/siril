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
 * test_plain_headless — siril-cli and a plain image: no states, no history.
 *
 * Decision of the maintainer (batch 15 of the final audit): without a window a
 * plain image stores no states and records no history, so siril-cli works with
 * a full swap folder.  The history starts when the image becomes one with
 * layers (flis_promote, flis_addlayer, save -flis) or gets a mask: the image of
 * that moment is its starting copy, and what was done before is only in the
 * HISTORY cards.  From then on an operation whose state cannot be stored is
 * refused.  The expected pixels are calculated here.
 */

#include <errno.h>
#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/nde/nde_snapstore.h"
#include "io/conversion.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(TRUE);	/* as siril-cli: com.headless and com.script */
	com.headless = TRUE;
	g_free(initialize_converters());	/* names without extension */
	initialize_profiles_and_transforms();
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
}
static void finish(void) {
	nde_swap_inject_write_failure_for_tests(0, 0);
	session_end();
}
TestSuite(plain_headless, .init = setup, .fini = finish, .timeout = 60);

static void swap_is_full(gboolean full) {
	nde_swap_inject_write_failure_for_tests(full ? ENOSPC : 0, full ? 1000000 : 0);
}

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		DO("%s", l[i]);
	g_strfreev(l);
}

/* steps of the user in the history; how the image came to be is none */
static int steps(void) {
	int n = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		n += !g_str_has_prefix(r->op_id, "image.") && !g_str_has_prefix(r->op_id, "layer.");
	}
	if (a)
		g_ptr_array_unref(a);
	return n;
}

/* ---- a plain image --------------------------------------------------------- */

static const char *const ops[] = { "fmul 0.5", "gauss 1.5", "autostretch", "mirrorx", "crop 4 3 30 20", "isub b", "rotate 10", "icc_assign rec2020" };

Test(plain_headless, works_with_a_full_swap_folder) {
	for (int i = 0; i < G_N_ELEMENTS(ops); i++) {
		DO("load a");
		DO("%s", ops[i]);
		DO("offset 100");
		gchar *want = document_text();
		DO("load a");
		swap_is_full(TRUE);
		int r = do_and_wait(ops[i]), r2 = do_and_wait("offset 100"), saved = do_and_wait("save out");
		swap_is_full(FALSE);
		cr_expect(!r && !r2 && !saved, "%s: results %d, %d, %d: %s", ops[i], r, r2, saved, said->str);
		gchar *is = document_text();
		cr_expect_str_eq(is, want, "%s: not the image that there is with enough space", ops[i]);
		g_free(is);
		if (!saved) {
			DO("load out");
			is = document_text();
			cr_expect_str_eq(is, want, "%s: the saved image is another one", ops[i]);
			g_free(is);
		}
		g_free(want);
	}
}

Test(plain_headless, has_no_history) {
	for (int i = 0; i < G_N_ELEMENTS(ops); i++) {
		DO("load a");
		DO("%s", ops[i]);
		cr_expect_eq(steps(), 0, "%s: the history has a step", ops[i]);
		cr_expect_eq(undos(), 0, "%s: there is an undo entry", ops[i]);
	}
}

/* ---- the ways to a history -------------------------------------------------- */

static const char *const ways[] = { "flis_promote", "flis_addlayer b.fit -name=B;flis_active_layer 1", "mask_from_lum", "save way -flis;load way" };

static void expect_times(const float *start, size_t n, double factor, const char *way, const char *when) {
	size_t m;
	float *is = pixels_now(&m);
	cr_assert_eq(m, n, "%s, %s: another size", way, when);
	double worst = 0.;
	for (size_t i = 0; i < n; i++)
		worst = MAX(worst, fabs(is[i] - start[i] * factor));
	cr_expect_leq(worst, 1e-6, "%s, %s: wrong by up to %g", way, when, worst);
	g_free(is);
}

/* how often @card is in the file, and where it is first */
static int count_card(const char *file, const char *card, int *first) {
	int count = 0, n = 0, status = 0;
	char s[FLEN_CARD];
	fitsfile *f;
	*first = 0;
	fits_open_diskfile(&f, file, READONLY, &status);
	fits_get_hdrspace(f, &n, NULL, &status);
	for (int i = 1; i <= n; i++) {
		fits_read_record(f, i, s, &status);
		if (g_str_has_prefix(s, "HISTORY ") && strstr(s, card) && !count++)
			*first = i;
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup");
	return count;
}

static void history_starts(int w) {
	const char *way = ways[w];
	size_t n;
	run("load a;fmul 0.5;offset 1000");
	float *start = pixels_now(&n);
	run(way);
	cr_expect_eq(steps() - (w == 2), 0, "%s: what was done before is a step", way);	/* making the mask may be one */
	run("fmul 0.8;fmul 0.9");
	expect_times(start, n, 0.72, way, "two steps");
	gint64 id = step_of("arith.fmul", 0, 1);
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.6", id);
	expect_times(start, n, 0.54, way, "the first step after it changed");
	DO("save flat -fits");
	static const char *const cards[] = { "factor 0.500000", "Offset: 1000", "factor 0.600000", "factor 0.900000" };
	for (int i = 0, last = 0, at; i < 4; i++, last = at) {
		int c = count_card("flat.fit", cards[i], &at);
		cr_expect_eq(c, 1, "%s: the card \"%s\" is there %d times", way, cards[i], c);
		cr_expect_gt(at, last, "%s: the card \"%s\" is not at its place", way, cards[i]);
	}
	/* the starting copy is in the file, too */
	run("save doc -flis;load doc");
	if (w == 1)
		DO("flis_active_layer 1");
	expect_times(start, n, 0.54, way, "saved and loaded");
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.7", step_of("arith.fmul", 0, 1));
	expect_times(start, n, 0.63, way, "saved, loaded and changed");
	g_free(start);
}
Test(plain_headless, history_starts_with_promote) { history_starts(0); }
Test(plain_headless, history_starts_with_addlayer) { history_starts(1); }
Test(plain_headless, history_starts_with_a_mask) { history_starts(2); }
Test(plain_headless, history_starts_with_save_flis) { history_starts(3); }

/* Then the rule is the one of images with layers: a step without space is refused
 * and nothing changes, or it is done and can be repeated (its starting copy is
 * there already).  @full_before: the space ends before the history starts, which
 * may be refused as well.  With space again all works. */
static void then_stored_or_refused(int w, gboolean full_before) {
	const char *way = ways[w];
	size_t n;
	run("load a;offset 1000");
	float *start = pixels_now(&n);
	gchar *plain = document_text();
	int r = 0;
	if (full_before) {
		gchar **l = g_strsplit(way, ";", -1);
		swap_is_full(TRUE);
		for (int i = 0; l[i] && !r; i++)
			r = do_and_wait(l[i]);
		g_strfreev(l);
	} else
		run(way);
	if (!r) {
		gchar *old = everything();
		swap_is_full(TRUE);
		r = do_and_wait("fmul 0.8");
		swap_is_full(FALSE);
		if (r) {
			gchar *is = everything();
			cr_expect_str_eq(is, old, "%s: the step is refused, but not all is as before.\nbefore:\n%snow:\n%s", way, old, is);
			g_free(is);
			DO("fmul 0.8");
		}
		g_free(old);
	} else {
		swap_is_full(FALSE);
		gchar *is = document_text();
		cr_expect_str_eq(is, plain, "%s: refused, but the image has changed", way);
		g_free(is);
		run(way);
		DO("fmul 0.8");
	}
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.6", step_of("arith.fmul", 0, 1));
	expect_times(start, n, 0.6, way, "the step changed");
	DO("save doc -flis");
	g_free(plain);
	g_free(start);
}
Test(plain_headless, then_full_after_promote) { then_stored_or_refused(0, FALSE); }
Test(plain_headless, then_full_after_addlayer) { then_stored_or_refused(1, FALSE); }
Test(plain_headless, then_full_after_a_mask) { then_stored_or_refused(2, FALSE); }
Test(plain_headless, then_full_after_save_flis) { then_stored_or_refused(3, FALSE); }
Test(plain_headless, full_before_promote) { then_stored_or_refused(0, TRUE); }
Test(plain_headless, full_before_addlayer) { then_stored_or_refused(1, TRUE); }
Test(plain_headless, full_before_a_mask) { then_stored_or_refused(2, TRUE); }
