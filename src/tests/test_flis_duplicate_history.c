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
 * test_flis_duplicate_history — a duplicate of a layer and the history.
 *
 * When a step from before "Duplicate layer" is edited, the documentation does
 * not say what happens to the duplicate.  Either it keeps its pixels (it "starts
 * from" what it was made with), or it follows, as if the edited step had been
 * done like this in the first place.  These tests accept both, but
 *  - it is one of the two, completely, with the steps of the duplicate on top
 *    (NDE.rst: the live records "describe the current pixels");
 *  - it does not change its mind: a later edit of a step of the duplicate, or a
 *    file saved and opened in between, gives the same choice again;
 *  - flis_replay_check, which recomputes a layer from its history, finds what is
 *    on screen, for both layers;
 *  - the source layer always follows (control cases).
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define W 48
#define H 36
#define N (W * H)
#define SRC 0.5
#define NEW_SRC 0.25

/* An edit of the history goes on after its command, outside of a script */
static int do_and_wait(const char *line) {
	int r = do_command(line);
	while (processing_is_reserved_for_replay() || processing_is_job_active())
		g_usleep(300);
	return r;
}
#undef DO
#define DO(line) do { \
		int r_ = do_and_wait(line); \
		cr_assert_eq(r_, CMD_OK, "setup: \"%s\" failed (%d): %s", line, r_, said->str); \
	} while (0)

static float start[N];
static int source, copy;

/* A layer with a multiplication by SRC, and its duplicate */
static void duplicate_after_a_step(void) {
	long naxes[2] = { W, H };
	int status = 0;
	fitsfile *f;
	for (int i = 0; i < N; i++)
		start[i] = 0.2f + 0.6f * ((i * 13) % N) / N;
	fits_create_file(&f, "a.fit", &status);
	fits_create_img(f, FLOAT_IMG, 2, naxes, &status);
	fits_write_img(f, TFLOAT, 1, N, start, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0);
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("fmul 0.5");
	source = flis_active_layer()->item_id;
	flis_layer_t *d = flis_layer_duplicate_recorded(flis_active_layer());
	cr_assert_not_null(d);
	copy = d->item_id;
}

static void setup(void) { session_begin(FALSE); }
TestSuite(flis_duplicate_history, .init = setup, .fini = session_end, .timeout = 60);

static void activate(int item) {
	gchar *line = g_strdup_printf("flis_active_layer %d", item);
	DO(line);
	g_free(line);
	cr_assert_eq(flis_active_layer()->item_id, item);
}

/* The last multiplication of a layer */
static gint64 fmul_of(int item) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (r->target_item_id == item && !strcmp(r->op_id, "arith.fmul"))
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: layer %d has no multiplication", item);
	return id;
}

static void amend(int item, double coeff) {
	char c[G_ASCII_DTOSTR_BUF_SIZE];
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=%s", fmul_of(item), g_ascii_dtostr(c, sizeof c, coeff));
	DO(line);
	g_free(line);
}

/* How far a layer is from the start multiplied by @factor */
static double off(int item, double factor) {
	const fits *f = flis_layer_get_by_id(item)->fit;
	double worst = 0.;
	cr_assert_eq(f->type, DATA_FLOAT);
	for (int i = 0; i < N; i++)
		worst = MAX(worst, fabs(f->fdata[i] - start[i] * factor));
	return worst;
}

/* TRUE if the duplicate follows its source; its own steps multiply by @own */
static gboolean follows(double own, const char *when) {
	const double kept = off(copy, SRC * own), followed = off(copy, NEW_SRC * own);
	cr_assert(kept < 1e-5 || followed < 1e-5, "%s the duplicate is neither what it was (differs by %.4f) nor what the edited step gives (%.4f)",
			when, kept, followed);
	return followed < 1e-5;
}

static void expect_replay_agrees(const char *when) {
	const int items[] = { source, copy };
	for (int i = 0; i < 2; i++) {
		activate(items[i]);
		do_and_wait("flis_replay_check");
		const char *d = strstr(said->str, "max deviation ");
		cr_expect(d, "%s flis_replay_check of the %s compares nothing: %s", when, i ? "duplicate" : "source", said->str);
		if (d)
			cr_expect_leq(g_ascii_strtod(d + strlen("max deviation "), NULL), 1e-5, "%s the %s: %s", when, i ? "duplicate" : "source", said->str);
	}
}

Test(flis_duplicate_history, control_without_an_edit) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	cr_expect_lt(off(source, SRC), 1e-5);
	cr_expect_lt(off(copy, SRC * .8), 1e-5);
	expect_replay_agrees("without an edit,");
}

Test(flis_duplicate_history, control_the_source_follows_its_step) {
	duplicate_after_a_step();
	amend(source, NEW_SRC);
	cr_expect_lt(off(source, NEW_SRC), 1e-5);
	follows(1., "after the edit");
}

Test(flis_duplicate_history, duplicate_with_a_step_of_its_own) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	amend(source, NEW_SRC);
	cr_expect_lt(off(source, NEW_SRC), 1e-5);
	follows(.8, "after the edit");
	expect_replay_agrees("after the edit,");
}

Test(flis_duplicate_history, a_step_after_the_edit) {
	duplicate_after_a_step();
	amend(source, NEW_SRC);
	const gboolean before = follows(1., "after the edit");
	activate(copy);
	DO("fmul 0.8");
	cr_expect_eq(follows(.8, "with a step after it"), before);
	expect_replay_agrees("with a step after the edit,");
	amend(copy, .6);
	cr_expect_eq(follows(.6, "after the edit of that step"), before, "the duplicate %s before", before ? "followed its source" : "kept its pixels");
	cr_expect_lt(off(source, NEW_SRC), 1e-5);
}

Test(flis_duplicate_history, its_own_step_is_edited_afterwards) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	amend(source, NEW_SRC);
	const gboolean before = follows(.8, "after the edit");
	amend(copy, .6);
	cr_expect_eq(follows(.6, "after the second edit"), before, "the duplicate %s before", before ? "followed its source" : "kept its pixels");
	expect_replay_agrees("after two edits,");
}

static void saved_and_opened(gboolean edit_first) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	gboolean before = FALSE;
	if (edit_first) {
		amend(source, NEW_SRC);
		before = follows(.8, "after the edit");
	}
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	if (edit_first)
		cr_expect_eq(follows(.8, "in the file"), before);
	else
		amend(source, NEW_SRC);
	before = follows(.8, "after opening the file");
	expect_replay_agrees("after opening the file,");
	amend(copy, .6);
	cr_expect_eq(follows(.6, "after an edit in the opened file"), before, "the duplicate %s before", before ? "followed its source" : "kept its pixels");
}
Test(flis_duplicate_history, edited_then_saved_and_opened) { saved_and_opened(TRUE); }
Test(flis_duplicate_history, saved_and_opened_then_edited) { saved_and_opened(FALSE); }

Test(flis_duplicate_history, the_step_of_the_source_is_deleted) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, fmul_of(source));
	DO(line);
	g_free(line);
	cr_expect_lt(off(source, 1.), 1e-5);
	const double kept = off(copy, SRC * .8), followed = off(copy, .8);
	cr_expect(kept < 1e-5 || followed < 1e-5, "the duplicate is wrong by %.4f or %.4f", kept, followed);
	activate(copy);
	do_and_wait("flis_replay_check");
	cr_expect(strstr(said->str, "max deviation "), "%s", said->str);
}
