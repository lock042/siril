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
 * Decision of the maintainer (answer 27): "The source layer should keep its
 * previous undo history; the duplicate layer should simply be pixels with no
 * prior history except 'generated from'.  If the source's prior history is
 * changed, the duplicate should be updated."  So:
 *  - when a step of the source from before "Duplicate layer" is edited, deleted
 *    or moved, the duplicate is what it would be if the source had been so in
 *    the first place, with the steps of the duplicate itself on top; a step of
 *    the source from after the duplication does not change it;
 *  - the same after a file was saved and opened in between;
 *  - flis_replay_check, which recomputes a layer from its history, finds what is
 *    on screen, for both layers (NDE.rst: the live records "describe the current
 *    pixels");
 *  - duplicating leaves the undo entries of the source alone.  Whether undo of
 *    an older step of the source changes the duplicate is not decided: the tests
 *    ask only that pixels and history agree afterwards.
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

/* The duplicate has what the edited step gives, times @own of its own steps */
static void expect_follows(double own, const char *when) {
	const double kept = off(copy, SRC * own), followed = off(copy, NEW_SRC * own);
	cr_expect(followed < 1e-5, "%s the duplicate does not follow its source: differs by %.4f%s", when, followed,
			kept < 1e-5 ? ", it has kept its old pixels" : " and is not what it was either");
}

static void expect_replay_agrees(const char *when) {
	const int items[] = { source, copy };
	for (int i = 0; i < 2; i++) {
		activate(items[i]);
		do_and_wait("flis_replay_check");
		if (strstr(said->str, "nothing to check"))	/* no steps: it is what it started from */
			continue;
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
}

Test(flis_duplicate_history, duplicate_without_a_step) {
	duplicate_after_a_step();
	amend(source, NEW_SRC);
	expect_follows(1., "after the edit");
	expect_replay_agrees("after the edit,");
}

Test(flis_duplicate_history, duplicate_with_a_step_of_its_own) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	amend(source, NEW_SRC);
	cr_expect_lt(off(source, NEW_SRC), 1e-5);
	expect_follows(.8, "after the edit");
	expect_replay_agrees("after the edit,");
}

Test(flis_duplicate_history, a_step_after_the_edit) {
	duplicate_after_a_step();
	amend(source, NEW_SRC);
	expect_follows(1., "after the edit");
	activate(copy);
	DO("fmul 0.8");
	expect_follows(.8, "with a step after it");
	expect_replay_agrees("with a step after the edit,");
	amend(copy, .6);
	expect_follows(.6, "after the edit of that step");
	cr_expect_lt(off(source, NEW_SRC), 1e-5);
}

Test(flis_duplicate_history, its_own_step_is_edited_afterwards) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	amend(source, NEW_SRC);
	amend(copy, .6);
	expect_follows(.6, "after the second edit");
	expect_replay_agrees("after two edits,");
}

static void saved_and_opened(gboolean edit_first) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	if (edit_first)
		amend(source, NEW_SRC);
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	if (!edit_first)
		amend(source, NEW_SRC);
	expect_follows(.8, "after opening the file");
	expect_replay_agrees("after opening the file,");
	amend(copy, .6);
	expect_follows(.6, "after an edit in the opened file");
}
Test(flis_duplicate_history, edited_then_saved_and_opened) { saved_and_opened(TRUE); }
Test(flis_duplicate_history, saved_and_opened_then_edited) { saved_and_opened(FALSE); }

static void delete_step(gint64 id) {
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, id);
	DO(line);
	g_free(line);
}

Test(flis_duplicate_history, the_step_of_the_source_is_deleted) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	delete_step(fmul_of(source));
	cr_expect_lt(off(source, 1.), 1e-5);
	cr_expect_lt(off(copy, .8), 1e-5, "the duplicate differs by %.4f from the source without the step", off(copy, .8));
	expect_replay_agrees("after deleting,");
}

/* 1 - v SRC becomes (1 - v) SRC: the order makes a difference */
Test(flis_duplicate_history, a_step_of_the_source_is_moved) {
	duplicate_after_a_step();
	activate(source);
	DO("neg");
	DO("flis_duplicate A");
	const int second = flis_active_layer()->item_id;
	cr_assert(second != source && second != copy, "setup: no second duplicate");
	DO("fmul 0.8");
	gint64 neg = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (r->target_item_id == source && strcmp(r->op_id, "arith.fmul") && g_str_has_prefix(r->op_id, "arith."))
			neg = r->record_id;
	}
	g_ptr_array_unref(a);
	cr_assert(neg, "setup: the negative is not in the history");
	gchar *line = g_strdup_printf("flis_hist_move %" G_GINT64_FORMAT " -before=%" G_GINT64_FORMAT, neg, fmul_of(source));
	DO(line);
	g_free(line);
	double ds = 0., dc = 0.;
	const float *ps = flis_layer_get_by_id(source)->fit->fdata, *pc = flis_layer_get_by_id(second)->fit->fdata;
	for (int i = 0; i < N; i++) {
		ds = MAX(ds, fabs(ps[i] - (1. - start[i]) * SRC));
		dc = MAX(dc, fabs(pc[i] - (1. - start[i]) * SRC * .8));
	}
	cr_assert_lt(ds, 1e-5, "setup: the source is not what the moved step gives, by %.4f: %s", ds, said->str);
	cr_expect_lt(dc, 1e-5, "the duplicate does not follow the moved step, by %.4f", dc);
}

Test(flis_duplicate_history, a_duplicate_of_the_duplicate) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	gchar *line = g_strdup_printf("flis_duplicate %d", copy);
	DO(line);
	g_free(line);
	const int first = copy;
	copy = flis_active_layer()->item_id;
	cr_assert_neq(copy, first);
	DO("fmul 0.9");
	amend(source, NEW_SRC);
	expect_follows(.72, "a duplicate of the duplicate:");
	copy = first;
	expect_follows(.8, "with a duplicate of its own");
}

/* What the source gets after the duplication is not in the duplicate */
Test(flis_duplicate_history, control_a_later_step_of_the_source) {
	duplicate_after_a_step();
	activate(source);
	DO("fmul 0.6");
	amend(source, 0.7);	/* the last one */
	cr_expect_lt(off(source, SRC * .7), 1e-5);
	cr_expect_lt(off(copy, SRC), 1e-5);
	delete_step(fmul_of(source));
	cr_expect_lt(off(source, SRC), 1e-5);
	cr_expect_lt(off(copy, SRC), 1e-5);
	expect_replay_agrees("after edits of a later step,");
}

/* ---- undo --------------------------------------------------------------- */

static guint undos(void) { return g_list_length(com.uniq->undo_stack); }

static void undo_entries_stay(gboolean by_command) {
	duplicate_after_a_step();
	activate(source);
	DO("fmul 0.8");
	DO("fmul 0.9");
	const guint n = undos();
	cr_assert_geq(n, 2);
	if (by_command)
		DO("flis_duplicate A");
	else
		cr_assert_not_null(flis_layer_duplicate_recorded(flis_active_layer()));
	cr_assert_eq(g_slist_length(com.uniq->layers), 3);
	cr_assert_geq(undos(), n, "%u of %u undo entries are left after the duplication", undos(), n);
	activate(source);
	cr_expect_eq(undo_display_data(UNDO), 0);
	cr_expect_lt(off(source, SRC * .8), 1e-5, "undo on the source is wrong by %.4f", off(source, SRC * .8));
	expect_replay_agrees("after undo of the source,");
	activate(source);
	cr_expect_eq(undo_display_data(UNDO), 0);
	cr_expect_lt(off(source, SRC), 1e-5);
	expect_replay_agrees("after undo of two steps of the source,");
	activate(source);
	cr_expect_eq(undo_display_data(REDO), 0);
	cr_expect_eq(undo_display_data(REDO), 0);
	cr_expect_lt(off(source, SRC * .72), 1e-5, "redo on the source is wrong by %.4f", off(source, SRC * .72));
	expect_replay_agrees("after redo of the source,");
}
Test(flis_duplicate_history, undo_of_the_source_is_kept) { undo_entries_stay(FALSE); }
Test(flis_duplicate_history, undo_of_the_source_is_kept_by_the_command) { undo_entries_stay(TRUE); }

/* The steps of the duplicate are its own: undo ends where it began */
Test(flis_duplicate_history, control_undo_of_the_duplicate) {
	duplicate_after_a_step();
	DO("fmul 0.8");
	DO("fmul 0.9");
	cr_expect_eq(undo_display_data(UNDO), 0);
	cr_expect_eq(undo_display_data(UNDO), 0);
	cr_expect_lt(off(copy, SRC), 1e-5);
	cr_expect_lt(off(source, SRC), 1e-5);
	expect_replay_agrees("after undo of the duplicate,");
}
