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
 * Decision of the maintainer (answer 27 and its later change).  A duplicate is
 *  - SEPARATE, the default: "treated as a brand new set of pixels that don't
 *    change if the source's prior history changes".  Edit, delete, move, undo
 *    and redo in the source do not touch it;
 *  - or LINKED ("flis_duplicate A -linked"): "linked to its source's prior
 *    history".  When a step of the source from before the duplication is
 *    edited, deleted, moved, undone or redone, the duplicate is what it would
 *    be if the source had been so in the first place, with its own steps on
 *    top.  Steps of the source from after the duplication do not change it.
 * For both: the source keeps its undo entries; the first entry in the history
 * of the duplicate says that it was duplicated and from which layer; a layer
 * mask is copied and is of the same kind as the pixels; the kind is the same
 * after saving and opening; pixels and history agree: flis_replay_check, which
 * recomputes a layer from its history, finds what is on screen (NDE.rst: the
 * live records "describe the current pixels").
 * "flis_unlink B" separates a linked duplicate and leaves its pixels.  A source
 * that is removed or merged leaves a separate duplicate, with a message.  A
 * change of the source is refused as a whole when a linked duplicate is locked
 * or its own steps cannot be computed again.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/op_descriptor.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

#define N (SW * SH)
#define SRC 0.5
#define NEW_SRC 0.25
#define EPS 1e-5
enum { SEPARATE, LINKED };

static int source, copy;

static void setup(void) {
	session_begin(FALSE);
	write_start_image("below.fit", 3, 1);
	write_start_image("a.fit", 0, 1);
	write_start_image("m.fit", 1, 1);
}
TestSuite(flis_duplicate_history, .init = setup, .fini = session_end, .timeout = 60);

static void duplicate(int kind, int item) {
	const guint n = g_slist_length(com.uniq->layers);
	DO("flis_duplicate %d%s", item, kind == LINKED ? " -linked" : "");
	copy = flis_active_layer()->item_id;
	cr_assert(copy != item && g_slist_length(com.uniq->layers) == n + 1, "setup: no duplicate");
}

static void activate(int item) {
	DO("flis_active_layer %d", item);
	cr_assert_eq(flis_active_layer()->item_id, item);
}

static void start(void) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	DO("load below.fit");
	DO("flis_promote -name=Below");
	DO("flis_addlayer a.fit -name=Nebula");
	source = flis_active_layer()->item_id;
}

/* A layer with a multiplication by SRC, and its duplicate */
static void duplicate_after_a_step(int kind) {
	start();
	DO("fmul 0.5");
	duplicate(kind, source);
}

/* The last multiplication of a layer */
static gint64 fmul_of(int item) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		if (r->target_item_id == item && !strcmp(r->op_id, "arith.fmul"))
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: layer %d has no multiplication", item);
	return id;
}

static gchar *amend_line(int item, double coeff) {
	char c[G_ASCII_DTOSTR_BUF_SIZE];
	return g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=%s", fmul_of(item), g_ascii_dtostr(c, sizeof c, coeff));
}

static void amend(int item, double coeff) {
	gchar *line = amend_line(item, coeff);
	DO("%s", line);
	g_free(line);
}

/* How far a layer is from the start multiplied by @factor */
static double off(int item, double factor) {
	const flis_layer_t *l = flis_layer_get_by_id(item);
	double worst = 0.;
	cr_assert_not_null(l, "layer %d is gone", item);
	cr_assert_eq(l->fit->type, DATA_FLOAT);
	for (int i = 0; i < N; i++)
		worst = MAX(worst, fabs(l->fit->fdata[i] - start_value(0, 0, i) * factor));
	return worst;
}

#define EXPECT(item, factor, ...) do { \
		gchar *w_ = g_strdup_printf(__VA_ARGS__); \
		double d_ = off(item, factor); \
		cr_expect_lt(d_, EPS, "%s: the %s is wrong by %.4f", w_, (item) == source ? "source" : "duplicate", d_); \
		g_free(w_); \
	} while (0)

/* The pixels of the duplicate after the source got NEW_SRC, @own: its steps */
static double after_edit(int kind, double own) { return (kind == LINKED ? NEW_SRC : SRC) * own; }

static void expect_replay_agrees(const char *when) {
	const int items[] = { source, copy };
	for (int i = 0; i < 2; i++) {
		if (!flis_layer_get_by_id(items[i]))
			continue;
		activate(items[i]);
		do_and_wait("flis_replay_check");
		if (strstr(said->str, "nothing to check"))	/* no steps: it is what it started from */
			continue;
		const char *d = strstr(said->str, "max deviation ");
		cr_expect(d, "%s: flis_replay_check of the %s compares nothing: %s", when, i ? "duplicate" : "source", said->str);
		if (d)
			cr_expect_leq(g_ascii_strtod(d + strlen("max deviation "), NULL), 1e-5, "%s, %s: %s", when, i ? "duplicate" : "source", said->str);
	}
}

static void delete_step(gint64 id) { DO("flis_hist_delete %" G_GINT64_FORMAT, id); }

/* One test for each kind */
#define KINDS(name) \
	static void name(int kind); \
	Test(flis_duplicate_history, separate_##name) { name(SEPARATE); } \
	Test(flis_duplicate_history, linked_##name) { name(LINKED); } \
	static void name(int kind)

/* ---- the duplicate itself ------------------------------------------------ */

KINDS(without_an_edit) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	EXPECT(source, SRC, "without an edit");
	EXPECT(copy, SRC * .8, "without an edit");
	expect_replay_agrees("without an edit");
}

/* "simply pixels with no prior history except 'generated from'" */
KINDS(first_entry_names_the_source) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	GPtrArray *a = nde_history_snapshot(NULL);
	const nde_record *first = NULL;
	guint n = 0;
	for (guint i = 0; i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		if (r->target_item_id != copy)
			continue;
		if (!first)
			first = r;
		n++;
	}
	cr_assert_not_null(first, "the duplicate has no entry");
	cr_expect_eq(n, 2, "%u entries instead of the duplication and one step", n);
	gchar *low = g_ascii_strdown(first->summary ? first->summary : "", -1);
	cr_expect(strstr(low, "duplicat"), "the first entry does not say that it was duplicated: \"%s\"", first->summary);
	cr_expect(strstr(low, "nebula"), "the first entry does not name the source: \"%s\"", first->summary);
	g_free(low);
	g_ptr_array_unref(a);
}

Test(flis_duplicate_history, control_other_arguments_are_refused) {
	start();
	gchar *before = everything();
	const char *lines[] = { "flis_duplicate Nebula -other", "flis_duplicate Nebula -linked -linked", "flis_duplicate Nobody", "flis_unlink Nobody" };
	for (int i = 0; i < G_N_ELEMENTS(lines); i++) {
		cr_expect_neq(do_and_wait(lines[i]), CMD_OK, "\"%s\" is accepted", lines[i]);
		gchar *after = everything();
		cr_expect_str_eq(after, before, "\"%s\" changed something", lines[i]);
		g_free(after);
	}
	g_free(before);
}

/* ---- edits of the source ------------------------------------------------- */

KINDS(source_edited) {
	duplicate_after_a_step(kind);
	amend(source, NEW_SRC);
	EXPECT(source, NEW_SRC, "after the edit");
	EXPECT(copy, after_edit(kind, 1.), "after the edit");
	expect_replay_agrees("after the edit");
	activate(copy);
	DO("fmul 0.8");
	EXPECT(copy, after_edit(kind, .8), "with a step after the edit");
	amend(copy, .6);
	EXPECT(copy, after_edit(kind, .6), "after the edit of that step");
	EXPECT(source, NEW_SRC, "after an edit of the duplicate");
	expect_replay_agrees("after both edits");
}

KINDS(with_a_step_of_its_own_source_edited) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	amend(source, NEW_SRC);
	EXPECT(copy, after_edit(kind, .8), "after the edit");
	expect_replay_agrees("after the edit");
	amend(copy, .6);
	EXPECT(copy, after_edit(kind, .6), "after the second edit");
	expect_replay_agrees("after two edits");
}

KINDS(source_step_deleted) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	delete_step(fmul_of(source));
	EXPECT(source, 1., "after deleting");
	EXPECT(copy, kind == LINKED ? .8 : SRC * .8, "after deleting");
	expect_replay_agrees("after deleting");
}

/* 1 - v SRC becomes (1 - v) SRC: the order makes a difference */
KINDS(source_step_moved) {
	start();
	DO("fmul 0.5");
	DO("neg");
	duplicate(kind, source);
	DO("fmul 0.8");
	DO("flis_hist_move %" G_GINT64_FORMAT " -before=%" G_GINT64_FORMAT, step_of("arith.neg", source, 1), fmul_of(source));
	double ds = 0., dc = 0.;
	const float *ps = flis_layer_get_by_id(source)->fit->fdata, *pc = flis_layer_get_by_id(copy)->fit->fdata;
	for (int i = 0; i < N; i++) {
		const double v = start_value(0, 0, i), moved = (1. - v) * SRC;
		ds = MAX(ds, fabs(ps[i] - moved));
		dc = MAX(dc, fabs(pc[i] - (kind == LINKED ? moved : 1. - v * SRC) * .8));
	}
	cr_assert_lt(ds, EPS, "setup: the source is not what the moved step gives, by %.4f: %s", ds, said->str);
	cr_expect_lt(dc, EPS, "the duplicate is wrong by %.4f after a step of the source was moved", dc);
	expect_replay_agrees("after moving");
}

/* What the source gets after the duplication is in neither kind */
KINDS(later_step_of_the_source) {
	duplicate_after_a_step(kind);
	activate(source);
	DO("fmul 0.6");
	EXPECT(copy, SRC, "after a later step of the source");
	amend(source, 0.7);	/* the last one */
	EXPECT(source, SRC * .7, "after the edit of a later step");
	EXPECT(copy, SRC, "after the edit of a later step");
	delete_step(fmul_of(source));
	EXPECT(source, SRC, "after deleting a later step");
	EXPECT(copy, SRC, "after deleting a later step");
	expect_replay_agrees("after edits of a later step");
}

/* ---- saved and opened ---------------------------------------------------- */

static void saved_and_opened(int kind, gboolean edit_first) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	if (edit_first)
		amend(source, NEW_SRC);
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	if (edit_first)
		EXPECT(copy, after_edit(kind, .8), "in the opened file");
	amend(source, edit_first ? .3 : NEW_SRC);
	EXPECT(copy, kind == LINKED ? (edit_first ? .3 : NEW_SRC) * .8 : SRC * .8, "after an edit of the source in the opened file");
	expect_replay_agrees("after opening the file");
	amend(copy, .6);
	EXPECT(copy, kind == LINKED ? (edit_first ? .3 : NEW_SRC) * .6 : SRC * .6, "after an edit of the duplicate in the opened file");
}
KINDS(edited_then_saved_and_opened) { saved_and_opened(kind, TRUE); }
KINDS(saved_and_opened_then_edited) { saved_and_opened(kind, FALSE); }

/* ---- undo ---------------------------------------------------------------- */

KINDS(source_keeps_its_undo) {
	start();
	DO("fmul 0.5");
	DO("fmul 0.8");
	DO("fmul 0.9");
	const guint n = undos();
	cr_assert_geq(n, 3);
	duplicate(kind, source);
	cr_assert_geq(undos(), n, "%u of %u undo entries are left after the duplication", undos(), n);
	const double full = SRC * .72, factor[] = { SRC * .8, SRC };
	for (int i = 0; i < 2; i++) {
		activate(source);
		cr_expect_eq(undo_display_data(UNDO), 0);
		EXPECT(source, factor[i], "after undo %d", i + 1);
		EXPECT(copy, kind == LINKED ? factor[i] : full, "after undo %d", i + 1);
		expect_replay_agrees("after undo of the source");
	}
	for (int i = 1; i >= 0; i--) {
		activate(source);
		cr_expect_eq(undo_display_data(REDO), 0);
		EXPECT(source, i ? SRC * .8 : full, "after redo %d", 2 - i);
		EXPECT(copy, kind == LINKED && i ? SRC * .8 : full, "after redo %d", 2 - i);
		expect_replay_agrees("after redo of the source");
	}
}

/* Undo goes back over the steps of the duplicate, then over those of the source */
KINDS(undo_of_the_duplicate_then_of_the_source) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	DO("fmul 0.9");
	cr_expect_eq(undo_display_data(UNDO), 0);
	EXPECT(copy, SRC * .8, "after undo of a step of the duplicate");
	cr_expect_eq(undo_display_data(UNDO), 0);
	EXPECT(copy, SRC, "after undo of both steps");
	EXPECT(source, SRC, "after undo of the duplicate");
	expect_replay_agrees("after undo of the duplicate");
	cr_assert_geq(undos(), 1, "the step of the source has no undo entry any more");
	cr_expect_eq(undo_display_data(UNDO), 0);
	EXPECT(source, 1., "after undo of all");
	EXPECT(copy, kind == LINKED ? 1. : SRC, "after undo of all");
	expect_replay_agrees("after undo of all");
	for (int i = 0; i < 3; i++)
		cr_expect_eq(undo_display_data(REDO), 0);
	EXPECT(source, SRC, "after redo of all");
	EXPECT(copy, SRC * .72, "after redo of all");
	expect_replay_agrees("after redo of all");
}

/* ---- the layer mask ------------------------------------------------------ */

static gchar *mask_of(int item) {
	const layermask_t *m = flis_layer_get_by_id(item)->lmask;
	return checksum_of(m ? m->data : NULL, m ? (size_t)m->w * m->h * m->bitpix / 8 : 0);
}

KINDS(layer_mask) {
	start();
	DO("flis_setmask %d m.fit", source);
	gchar *upright = mask_of(source);
	cr_assert_str_neq(upright, "none", "setup: no layer mask");
	activate(source);
	DO("mirrorx");
	gchar *mirrored = mask_of(source);
	cr_assert_str_neq(upright, mirrored, "setup: the mask is not mirrored");
	duplicate(kind, source);
	gchar *m = mask_of(copy);
	cr_expect_str_eq(m, mirrored, "the mask is not copied");
	g_free(m);
	delete_step(step_of("geometry.mirrorx", source, 1));
	/* whether the edit turns the mask of the source back is another question */
	gchar *now = mask_of(source);
	m = mask_of(copy);
	cr_expect_str_eq(m, kind == LINKED ? now : mirrored, "after an edit of the source the mask is %s", kind == LINKED ? "not that of the source" : "changed");
	g_free(m);
	g_free(now);
	gchar *ps = pixels_checksum(flis_layer_get_by_id(source)->fit), *pc = pixels_checksum(flis_layer_get_by_id(copy)->fit);
	cr_expect_eq(!strcmp(ps, pc), kind == LINKED, "the pixels are not %s", kind == LINKED ? "made again" : "left alone");
	g_free(ps);
	g_free(pc);
	/* a mask that the source gets now is a later step */
	DO("flis_setmask %d below.fit", source);
	gchar *own = mask_of(source);
	m = mask_of(copy);
	cr_expect_str_neq(m, own, "the duplicate has the later mask of the source");
	g_free(m);
	g_free(own);
	g_free(upright);
	g_free(mirrored);
}

/* ---- chains -------------------------------------------------------------- */

/* source, first duplicate with .8, duplicate of that with .9 */
static int chain(int kind, int second_kind) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	const int first = copy;
	duplicate(second_kind, first);
	DO("fmul 0.9");
	return first;
}

Test(flis_duplicate_history, linked_chain) {
	const int first = chain(LINKED, LINKED);
	amend(source, NEW_SRC);
	EXPECT(first, NEW_SRC * .8, "the first of a chain");
	EXPECT(copy, NEW_SRC * .72, "the second of a chain");
	expect_replay_agrees("a chain");
	amend(first, .6);
	EXPECT(source, NEW_SRC, "after an edit in the middle of a chain");
	EXPECT(first, NEW_SRC * .6, "after an edit in the middle of a chain");
	EXPECT(copy, NEW_SRC * .54, "the second, after an edit in the middle of a chain");
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	amend(source, .3);
	EXPECT(first, .18, "the first, after opening");
	EXPECT(copy, .162, "the second, after opening");
}

Test(flis_duplicate_history, linked_chain_with_a_separate_member) {
	int first = chain(SEPARATE, LINKED);
	amend(source, NEW_SRC);
	EXPECT(first, SRC * .8, "a separate one of the source");
	EXPECT(copy, SRC * .72, "linked to a separate one");
	amend(first, .6);
	EXPECT(copy, SRC * .54, "linked to a separate one that was edited");
	first = chain(LINKED, SEPARATE);
	amend(source, NEW_SRC);
	EXPECT(first, NEW_SRC * .8, "a linked one");
	EXPECT(copy, SRC * .72, "a separate one of a linked one");
}

/* Two linked duplicates of the same layer, from different places */
Test(flis_duplicate_history, linked_two_of_one_source) {
	duplicate_after_a_step(LINKED);
	const int first = copy;
	activate(source);
	DO("fmul 0.8");
	duplicate(LINKED, source);
	amend(source, .4);	/* the later one */
	EXPECT(first, SRC, "duplicated before the edited step");
	EXPECT(copy, SRC * .4, "duplicated after the edited step");
	delete_step(step_of("arith.fmul", source, 1));
	EXPECT(first, 1., "after deleting the first step");
	EXPECT(copy, .4, "after deleting the first step");
}

/* ---- separating ---------------------------------------------------------- */

Test(flis_duplicate_history, linked_then_separated) {
	duplicate_after_a_step(LINKED);
	DO("fmul 0.8");
	DO("flis_unlink %d", copy);
	EXPECT(copy, SRC * .8, "after separating");
	expect_replay_agrees("after separating");
	amend(source, NEW_SRC);
	EXPECT(source, NEW_SRC, "after separating and an edit");
	EXPECT(copy, SRC * .8, "after separating and an edit of the source");
	amend(copy, .6);
	EXPECT(copy, SRC * .6, "after separating and an edit of its own");
	expect_replay_agrees("after separating and edits");
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	delete_step(fmul_of(source));
	EXPECT(copy, SRC * .6, "separated, saved and opened, source edited");
	expect_replay_agrees("separated, saved and opened");
}

/* Separated after the source was edited: from then on it stays as it is */
Test(flis_duplicate_history, linked_followed_then_separated) {
	duplicate_after_a_step(LINKED);
	amend(source, NEW_SRC);
	DO("flis_unlink %d", copy);
	amend(source, .3);
	EXPECT(copy, NEW_SRC, "separated after an edit");
	expect_replay_agrees("separated after an edit");
}

Test(flis_duplicate_history, separate_or_no_duplicate_cannot_be_separated) {
	duplicate_after_a_step(SEPARATE);
	const int items[] = { source, copy };
	for (int i = 0; i < 2; i++) {
		gchar *before = everything(), *line = g_strdup_printf("flis_unlink %d", items[i]);
		cr_expect_neq(do_and_wait(line), CMD_OK, "separating a layer that is not linked is accepted");
		cr_expect(!strstr(said->str, "nknown command"), "there is no command flis_unlink");
		gchar *after = everything();
		cr_expect_str_eq(after, before);
		g_free(before);
		g_free(after);
		g_free(line);
	}
}

/* ---- the source goes ----------------------------------------------------- */

/* It is separate now: its own steps can be edited, also in the saved file */
static void expect_separate_now(const char *line, const char *what) {
	gchar *name = g_strdup(flis_layer_get_by_id(copy)->layer_name);
	DO("%s", line);
	cr_expect(strstr(said->str, name), "%s: no message names the duplicate \"%s\": %s", what, name, said->str);
	EXPECT(copy, SRC * .8, "%s", what);
	expect_replay_agrees(what);
	amend(copy, .6);
	EXPECT(copy, SRC * .6, "%s, then an edit of the duplicate", what);
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	EXPECT(copy, SRC * .6, "%s, saved and opened", what);
	amend(copy, .7);
	EXPECT(copy, SRC * .7, "%s, saved, opened and edited", what);
	gchar *unlink = g_strdup_printf("flis_unlink %d", copy);
	cr_expect_neq(do_and_wait(unlink), CMD_OK, "%s: it is still linked", what);
	g_free(unlink);
	g_free(name);
}

Test(flis_duplicate_history, linked_source_removed) {
	duplicate_after_a_step(LINKED);
	DO("fmul 0.8");
	gchar *line = g_strdup_printf("flis_removelayer %d", source);
	expect_separate_now(line, "the source is removed");
	g_free(line);
}

Test(flis_duplicate_history, linked_source_merged) {
	duplicate_after_a_step(LINKED);
	DO("fmul 0.8");
	gchar *line = g_strdup_printf("flis_mergedown %d", source);	/* into "Below" */
	expect_separate_now(line, "the source is merged");
	g_free(line);
}

Test(flis_duplicate_history, separate_source_removed) {
	duplicate_after_a_step(SEPARATE);
	DO("fmul 0.8");
	DO("flis_removelayer %d", source);
	EXPECT(copy, SRC * .8, "the source is removed");
	amend(copy, .6);
	EXPECT(copy, SRC * .6, "the source is removed, then an edit");
}

/* The other way round: the duplicate goes, the source does not notice */
KINDS(duplicate_removed) {
	duplicate_after_a_step(kind);
	DO("fmul 0.8");
	DO("flis_removelayer %d", copy);
	amend(source, NEW_SRC);
	EXPECT(source, NEW_SRC, "the duplicate is removed, then an edit");
}

/* ---- refused as a whole -------------------------------------------------- */

static int opaque_hook(struct generic_img_args *args, fits *fit, int threads) {
	for (size_t i = 0; i < fit->rx * fit->ry; i++)
		fit->fdata[i] = 1.f - fit->fdata[i] * fit->fdata[i];
	return 0;
}
static const op_descriptor op_opaque = { .id = "test.opaque", .version = 1, .image_hook = opaque_hook, .description = "Opaque step of the test" };

/* A step that cannot be computed again: only its result is stored */
static void opaque_step(void) {
	struct generic_img_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->op = &op_opaque;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	cr_assert(start_in_new_thread(generic_image_worker, args), "setup: the step does not start");
	cr_assert_eq(GPOINTER_TO_INT(waiting_for_thread()), 0);
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
}

static void expect_refused(const char *line, const char *why) {
	gchar *before = everything();
	do_and_wait(line);
	gchar *text = g_strdup(said->str), *after = everything();
	cr_expect(!strcmp(before, after), "%s, but \"%s\" changed something.  Before:\n%safter:\n%s", why, line, before, after);
	const char *name = flis_layer_get_by_id(copy)->layer_name;
	cr_expect(strstr(text, name), "%s: the refusal of \"%s\" does not name the duplicate \"%s\": %s", why, line, name, text);
	g_free(before);
	g_free(after);
	g_free(text);
}

/* Undo cannot come here: it takes back the lock or the step of the duplicate first */
static void refused(gboolean locked) {
	const char *why = locked ? "a linked duplicate is locked" : "a step of the linked duplicate cannot be computed again";
	duplicate_after_a_step(LINKED);
	if (locked)
		DO("flis_setlocked %d on", copy);
	else
		opaque_step();
	activate(source);
	gchar *a = amend_line(source, NEW_SRC), *d = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, fmul_of(source));
	expect_refused(a, why);
	expect_refused(d, why);
	g_free(a);
	g_free(d);
	if (locked) {	/* it was only the lock */
		DO("flis_setlocked %d off", copy);
		amend(source, NEW_SRC);
		EXPECT(copy, NEW_SRC, "unlocked again");
	}
}
Test(flis_duplicate_history, linked_and_locked_edit_is_refused) { refused(TRUE); }
Test(flis_duplicate_history, linked_with_an_opaque_step_edit_is_refused) { refused(FALSE); }

/* A separate one never hinders the source */
Test(flis_duplicate_history, separate_locked_or_opaque_does_not_hinder) {
	for (int locked = 0; locked < 2; locked++) {
		duplicate_after_a_step(SEPARATE);
		if (locked)
			DO("flis_setlocked %d on", copy);
		else
			opaque_step();
		gchar *before = pixels_checksum(flis_layer_get_by_id(copy)->fit);
		amend(source, NEW_SRC);
		EXPECT(source, NEW_SRC, "with a separate duplicate");
		gchar *after = pixels_checksum(flis_layer_get_by_id(copy)->fit);
		cr_expect_str_eq(after, before, "the separate duplicate is changed");
		g_free(before);
		g_free(after);
	}
}
