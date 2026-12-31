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
 * Linked duplicates of layers, written after they were made (nde_duplicate.h);
 * what was asked for is in test_flis_duplicate_history.c.  Here: geometry and
 * places, masks, layers that depend on a duplicate or that a source depends on,
 * undo when the duplicate has steps without an undo entry, insertion, and no
 * space for the states.
 *
 * The rule for all: after an edit, an undo or a redo in the source, the
 * document is the one that is made if the source had been so from the start.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_snapstore.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static int source, copy;

static void setup(void) {
	session_begin(FALSE);
	com.headless = TRUE;	/* waits for the replay of the linked duplicates; all images have layers */
	write_start_image("below.fit", 3, 1);
	write_start_image("a.fit", 0, 1);
	write_start_image("m.fit", 1, 1);
}
TestSuite(flis_duplicate_follow, .init = setup, .fini = session_end, .timeout = 60);

/* Commands separated by ';'.  $S and $C are the source and its duplicate, a line
 * that begins with '!' runs as in a script: without an undo entry. */
static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++) {
		gchar *s = g_strdup_printf("%d", source), *c = g_strdup_printf("%d", copy);
		GString *line = g_string_new(g_strstrip(l[i]));
		g_string_replace(line, "$S", s, 0);
		g_string_replace(line, "$C", c, 0);
		if (line->str[0] == '!') {
			com.script = TRUE;
			DO("%s", line->str + 1);
			com.script = FALSE;
		} else if (line->len) {
			DO("%s", line->str);
		}
		if (strstr(line->str, "flis_duplicate"))
			copy = flis_active_layer()->item_id;
		g_string_free(line, TRUE);
		g_free(s);
		g_free(c);
	}
	g_strfreev(l);
}

/* A layer with some steps, the duplicate, and what is done then */
static void make(const char *steps, const char *after) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	run("load below.fit; flis_promote -name=Below; flis_addlayer a.fit -name=Nebula");
	source = flis_active_layer()->item_id;
	run(steps);
	run("flis_duplicate $S -linked");
	run(after);
}

/* All but the names, the numbers and which layer is active */
static gchar *picture(void) {
	GString *s = g_string_new(NULL);
	g_string_append_printf(s, "canvas %u x %u\n", com.uniq->canvas_w, com.uniq->canvas_h);
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const flis_layer_t *y = l->data;
		gchar *m = mask_checksum(y->fit->mask, y->fit->rx * y->fit->ry),
			*lm = checksum_of(y->lmask ? y->lmask->data : NULL, y->lmask ? (size_t)y->lmask->w * y->lmask->h * y->lmask->bitpix / 8 : 0);
		g_string_append_printf(s, "%ux%u at %d,%d mask %s layer mask %s\n", y->fit->rx, y->fit->ry, y->position_x, y->position_y, m, lm);
		g_free(m);
		g_free(lm);
	}
	return g_string_free(s, FALSE);
}

struct seen { gchar *text; int n; float *pix[8]; size_t len[8]; };

static struct seen look(void) {
	struct seen s = { .text = picture() };
	for (GSList *l = com.uniq->layers; l; l = l->next, s.n++) {
		const flis_layer_t *y = l->data;
		s.len[s.n] = y->fit->rx * y->fit->ry * y->fit->naxes[2];
		s.pix[s.n] = g_memdup2(y->fit->fdata, s.len[s.n] * sizeof(float));
	}
	return s;
}

static void expect_same(struct seen *is, struct seen *wanted, const char *when) {
	cr_expect_str_eq(is->text, wanted->text, "%s:\n%sinstead of\n%s", when, is->text, wanted->text);
	for (int i = 0; i < is->n && i < wanted->n; i++) {
		cr_expect_eq(is->len[i], wanted->len[i], "%s: size of layer %d", when, i);
		if (is->len[i] == wanted->len[i]) {
			const double d = largest_difference(is->pix[i], wanted->pix[i], is->len[i]);
			cr_expect_lt(d, 1e-5, "%s: layer %d is wrong by %g", when, i, d);
		}
	}
	for (int i = 0; i < is->n; i++)
		g_free(is->pix[i]);
	g_free(is->text);
}

static void replay_agrees(const char *when) {
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		DO("flis_active_layer %d", ((flis_layer_t *)l->data)->item_id);
		cr_expect_eq(do_and_wait("flis_replay_check"), 0, "%s: %s", when, said->str);
	}
}

/* @edit of the source with @steps must give what @other steps give, also in a
 * file that was saved and opened before the edit */
static void edit_gives(const char *steps, const char *after, const char *op, const char *edit, const char *other) {
	make(other, after);
	struct seen wanted = look();
	for (int saved = 0; saved < 2; saved++) {
		const char *when = saved ? "saved, opened and edited" : "edited";
		make(steps, after);
		if (saved)
			run("save doc -flis; close; load doc.fit");
		const gint64 id = step_of(op, 0, 1);
		if (edit)
			DO("flis_amend %" G_GINT64_FORMAT " %s", id, edit);
		else
			DO("flis_hist_delete %" G_GINT64_FORMAT, id);
		struct seen is = look();
		expect_same(&is, &wanted, when);
		replay_agrees(when);
	}
}

/* Undo of the last step of @steps, then redo, and the same again */
static void undo_gives(const char *steps, const char *after, const char *without) {
	make(without, after);
	struct seen wanted = look();
	make(steps, after);
	struct seen with = look();
	for (int i = 0; i < 2; i++) {
		cr_expect_eq(undo_display_data(UNDO), 0);
		struct seen is = look();
		expect_same(&is, &wanted, "undone");
		replay_agrees("undone");
		cr_expect_eq(undo_display_data(REDO), 0);
		is = look();
		expect_same(&is, &with, "redone");
		replay_agrees("redone");
	}
}

/* ---- geometry and places ------------------------------------------------- */

Test(flis_duplicate_follow, crop_deleted) {
	edit_gives("fmul 0.8; crop 5 4 30 20", "mirrorx; fmul 0.9", "geometry.crop", NULL, "fmul 0.8");
}
Test(flis_duplicate_follow, crop_deleted_no_own_steps) {
	edit_gives("fmul 0.8; crop 5 4 30 20", "", "geometry.crop", NULL, "fmul 0.8");
}
Test(flis_duplicate_follow, crop_deleted_the_duplicate_was_moved) {
	/* as for the source: what remained of it stays where it was put */
	make("crop 5 4 30 20", "flis_setposition $S 12 9; flis_setposition $C 12 9");
	DO("flis_hist_delete %" G_GINT64_FORMAT, step_of("geometry.crop", source, 1));
	const flis_layer_t *s = flis_layer_get_by_id(source), *c = flis_layer_get_by_id(copy);
	cr_expect_eq(c->fit->rx, SW);
	cr_expect_eq(c->position_x, s->position_x, "at %d, the source at %d", c->position_x, s->position_x);
	cr_expect_eq(c->position_y, s->position_y, "at %d, the source at %d", c->position_y, s->position_y);
	replay_agrees("edited");
}
Test(flis_duplicate_follow, crop_deleted_the_canvas_has_changed) {
	edit_gives("crop 5 4 30 20", "flis_canvas_resize -w=60 -h=50 -dx=3 -dy=2; mirrorx", "geometry.crop", NULL, "");
}
Test(flis_duplicate_follow, crop_undone) {
	undo_gives("fmul 0.8; crop 5 4 30 20", "", "fmul 0.8");
}
Test(flis_duplicate_follow, rotation_undone) {
	undo_gives("rotatepi; rotate 90", "", "rotatepi");
}

/* All undone and all done again, the own steps of the duplicate too; written after the fix */
static void all_undone_and_redone(const char *steps, const char *after) {
	make(steps, after);
	struct seen with = look();
	const double pixel = flis_layer_get_by_id(copy)->fit->keywords.pixel_size_x;
	const int n = g_list_length(com.uniq->undo_stack);
	for (int i = 0; i < n; i++) {
		cr_assert_eq(undo_display_data(UNDO), 0);
		replay_agrees("undone");
	}
	for (int i = 0; i < n; i++) {
		cr_assert_eq(undo_display_data(REDO), 0);
		replay_agrees("redone");
	}
	struct seen is = look();
	expect_same(&is, &with, "all redone");
	cr_expect_float_eq(flis_layer_get_by_id(copy)->fit->keywords.pixel_size_x, pixel, 1e-6);
	cr_expect_eq(nde_duplicate_linked_to(copy), source, "it is separate");
}
Test(flis_duplicate_follow, all_undone_a_move_and_a_binning) {
	all_undone_and_redone("fmul 0.8; flis_setposition $S 4 7", "binxy 2");
}
Test(flis_duplicate_follow, all_undone_a_canvas_step_after_the_duplication) {
	all_undone_and_redone("crop 1 1 20 18", "flis_canvas_rotate 90; rotate 7");
}
Test(flis_duplicate_follow, all_undone_a_resampling) {
	all_undone_and_redone("binxy 2; resample -width=30", "");
}
Test(flis_duplicate_follow, all_undone_a_mask_that_became_a_layer_mask) {
	all_undone_and_redone("mask_from_channel -channel=0; mask_from_lum -layermask=$S", "");
}
/* it is separated on the way: what it had then cannot be done again */
static void own_steps_of_a_separated_duplicate(const char *steps, const char *after) {
	make(steps, after);
	while (com.uniq->undo_stack)
		cr_assert_eq(undo_display_data(UNDO), 0);
	cr_expect_eq(nde_duplicate_linked_to(copy), 0);
	while (com.uniq->redo_stack)
		cr_assert_eq(undo_display_data(REDO), 0);
	replay_agrees("redone");
}
Test(flis_duplicate_follow, own_steps_of_a_separated_duplicate_turned) {
	own_steps_of_a_separated_duplicate("flis_setmask $S m.fit; flis_canvas_rotate 90 -layers", "asinh 3");
}
Test(flis_duplicate_follow, own_steps_of_a_separated_duplicate_moved) {
	own_steps_of_a_separated_duplicate("flis_setmask $S m.fit; flis_canvas_rotate 90", "resample 0.7 -interp=ne");
}

/* ---- masks --------------------------------------------------------------- */

Test(flis_duplicate_follow, layer_mask_with_own_steps) {
	edit_gives("mask_from_channel -channel=0 -layermask=$S; mirrorx", "mirrory; fmul 0.9", "geometry.mirrorx", NULL,
	           "mask_from_channel -channel=0 -layermask=$S");
}
Test(flis_duplicate_follow, layer_mask_undone) {
	undo_gives("fmul 0.8; mask_from_channel -channel=0 -layermask=$S", "", "fmul 0.8");
}
/* no step of the history made it, so there is nothing to follow */
Test(flis_duplicate_follow, layer_mask_from_a_file_undone) {
	make("fmul 0.8; flis_setmask $S m.fit", "");
	const flis_layer_t *c = flis_layer_get_by_id(copy);
	gchar *was = checksum_of(c->lmask->data, c->lmask->w * c->lmask->h * c->lmask->bitpix / 8);
	cr_expect_eq(undo_display_data(UNDO), 0);
	cr_expect_null(flis_layer_get_by_id(source)->lmask);
	cr_assert(c->lmask);
	gchar *is = checksum_of(c->lmask->data, c->lmask->w * c->lmask->h * c->lmask->bitpix / 8);
	cr_expect_str_eq(is, was);
	g_free(is);
	g_free(was);
	cr_expect_eq(undo_display_data(UNDO), 0);
	replay_agrees("undone");
}
Test(flis_duplicate_follow, processing_mask) {
	edit_gives("fmul 0.8; mask_from_channel -channel=0", "mask_invert; fmul 0.9 -mask", "arith.fmul", "coeff=0.5",
	           "fmul 0.5; mask_from_channel -channel=0");
}
Test(flis_duplicate_follow, mirror_with_a_processing_mask_undone) {
	undo_gives("mask_from_channel -channel=0; mirrorx", "", "mask_from_channel -channel=0");
}

/* ---- others that depend on it -------------------------------------------- */

Test(flis_duplicate_follow, merged_duplicate) {
	edit_gives("fmul 0.8", "fmul 0.9; flis_movelayer $C -above=Below; flis_mergedown $C", "arith.fmul", "coeff=0.5", "fmul 0.5");
}
Test(flis_duplicate_follow, merged_duplicate_source_undone) {
	make("", "flis_movelayer $C -above=Below; flis_mergedown $C");
	struct seen wanted = look();
	make("fmul 0.8", "!flis_movelayer $C -above=Below; !flis_mergedown $C");
	if (!undos())
		return;		/* nothing to undo is right too */
	cr_expect_eq(undo_display_data(UNDO), 0);
	struct seen is = look();
	expect_same(&is, &wanted, "undone after the merge of the duplicate");
}
Test(flis_duplicate_follow, source_calibrated_with_others) {
	edit_gives("fmul 0.8; flis_settint $S 1 0.4 0.3; flis_settint Below 0.3 0.6 1; flis_layers_match; flis_active_layer $S", "fmul 0.9", "arith.fmul", "coeff=0.5",
	           "fmul 0.5; flis_settint $S 1 0.4 0.3; flis_settint Below 0.3 0.6 1; flis_layers_match; flis_active_layer $S");
}

/* ---- inserted before ----------------------------------------------------- */

Test(flis_duplicate_follow, step_inserted_into_the_source) {
	make("neg; fmul 0.5", "fmul 0.9");
	struct seen wanted = look();
	make("fmul 0.5", "fmul 0.9");
	run("flis_active_layer $S");
	com.script = TRUE;
	DO("flis_editat %" G_GINT64_FORMAT, step_of("arith.fmul", source, 1));
	com.script = FALSE;
	run("!neg; !flis_editat done");
	struct seen is = look();
	expect_same(&is, &wanted, "inserted");
	replay_agrees("inserted");
}

/* ---- undo with steps that have no entry ---------------------------------- */

Test(flis_duplicate_follow, undo_with_a_step_of_a_script) {
	make("", "fmul 0.9");
	struct seen wanted = look();
	make("fmul 0.5", "!fmul 0.9");
	if (!undos())
		cr_skip_test("a script leaves nothing to undo");
	cr_expect_eq(undo_display_data(UNDO), 0);
	struct seen is = look();
	expect_same(&is, &wanted, "undone");
	replay_agrees("undone");
	cr_expect_gt(nde_duplicate_linked_to(copy), 0, "it is not linked any more");
}

/* With a window the caller must not wait: it is the main thread */
Test(flis_duplicate_follow, undo_with_a_step_of_a_script_does_not_wait) {
	make("", "fmul 0.9");
	struct seen wanted = look();
	make("fmul 0.5", "!fmul 0.9");
	cr_assert(undos());
	com.headless = FALSE;
	cr_expect_eq(undo_display_data(UNDO), 0);
	for (int i = 0; i < 10000 && processing_is_reserved_for_replay(); i++)
		g_usleep(1000);
	com.headless = TRUE;
	struct seen is = look();
	expect_same(&is, &wanted, "undone");
	cr_expect_gt(nde_duplicate_linked_to(copy), 0, "it is not linked any more");
}

Test(flis_duplicate_follow, undo_is_refused_if_the_duplicate_is_locked) {
	make("fmul 0.5", "");
	run("flis_active_layer $S");
	flis_layer_get_by_id(copy)->locked = TRUE;
	for (int redo = 0; redo < 2; redo++) {
		gchar *before = everything();
		g_string_truncate(said, 0);
		cr_expect_neq(undo_display_data(redo ? REDO : UNDO), 0);
		gchar *after = everything();
		cr_expect_str_eq(after, before);
		cr_expect(strstr(said->str, flis_layer_get_by_id(copy)->layer_name), "%s", said->str);
		g_free(before);
		g_free(after);
		flis_layer_get_by_id(copy)->locked = FALSE;
		cr_expect_eq(undo_display_data(redo ? REDO : UNDO), 0);
		flis_layer_get_by_id(copy)->locked = TRUE;
	}
}

/* ---- refused ------------------------------------------------------------- */

Test(flis_duplicate_follow, no_space_for_the_new_start) {
	make("fmul 0.5", "fmul 0.9");
	gchar *before = document_text(), *steps = history_text();
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.3", step_of("arith.fmul", source, 1));
	nde_swap_inject_write_failure_for_tests(ENOSPC, 1000);
	do_and_wait(line);
	cr_expect(strstr(said->str, flis_layer_get_by_id(copy)->layer_name), "it is not named: %s", said->str);
	nde_swap_inject_write_failure_for_tests(0, 0);
	gchar *after = document_text(), *steps2 = history_text();
	cr_expect_str_eq(after, before);
	cr_expect_str_eq(steps2, steps);
	cr_expect_eq(do_and_wait(line), 0);
	g_free(line);
	g_free(before);
	g_free(after);
	g_free(steps);
	g_free(steps2);
}

/* The properties of the source are not those of the duplicate */
Test(flis_duplicate_follow, opacity_of_the_source_with_a_locked_duplicate) {
	make("fmul 0.5; flis_setopacity $S 0.7", "flis_setlocked $C on");
	DO("flis_amend %" G_GINT64_FORMAT " opacity=0.4", step_of("layer.set_opacity", source, 1));
	cr_expect_float_eq(flis_layer_get_by_id(source)->opacity, .4, 1e-6);
	cr_expect_float_eq(flis_layer_get_by_id(copy)->opacity, .7, 1e-6);
}

/* ---- separated ----------------------------------------------------------- */

/* The steps that it got while it was linked stay editable */
static void separated_with_a_mask(const char *flags) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	run("load below.fit; flis_promote -name=Below; flis_addlayer a.fit -name=Nebula");
	source = flis_active_layer()->item_id;
	run("mask_from_channel -channel=0");
	DO("flis_duplicate %d%s", source, flags);
	copy = flis_active_layer()->item_id;
	run("mask_invert; fmul 0.9 -mask");
	if (*flags)
		run("flis_unlink $C");
}
Test(flis_duplicate_follow, separated_with_a_mask_used_by_its_steps) {
	int result[2];
	struct seen is[2];
	for (int linked = 0; linked < 2; linked++) {
		separated_with_a_mask(linked ? " -linked" : "");
		result[linked] = do_and_wait("flis_replay_check");
		gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.5", step_of("arith.fmul", copy, 1));
		do_and_wait(line);
		g_free(line);
		is[linked] = look();
	}
	cr_expect_eq(result[0], result[1], "replay: %d for a separate one, %d for a separated one", result[0], result[1]);
	expect_same(&is[1], &is[0], "separated and edited");
}
