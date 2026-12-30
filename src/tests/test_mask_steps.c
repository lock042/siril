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
 * test_mask_steps — processing masks made or changed by commands: undo, and
 * what their steps in the history allow.
 *
 * Decisions of the maintainer.  Answer 8: a processing mask made by a command
 * gets an undo entry, "as image operations done by commands do"; so there is
 * one entry for a command that changed the mask, none for one that failed, and
 * none in a script (.ssf), where image operations have none either.  Undo and
 * redo change the mask only, exactly, and the history goes with them
 * (NDE.rst: the live records "describe the current pixels").
 * Answer 14: "mask creation steps should be deletable and the subsequent
 * operations that used the mask now replay unmasked".  (There is no other way
 * to take a mask from the steps that used it: the history window and
 * flis_amend offer none.)  Whether an edit of the history can be undone is not
 * decided here, NDE.rst says "There is no meta-undo"; if undo does something
 * afterwards, it brings back all of what was there.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/masks.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

enum { PLAIN, LAYERED };

static void setup(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	write_start_image("m.fit", 2, 1);
}
TestSuite(mask_steps, .init = setup, .fini = session_end, .timeout = 60);

/* b.fit is worked on, as image or as the upper layer */
static void open_document(int kind) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	if (kind == PLAIN)
		DO("load b.fit");
	else {
		DO("load a.fit");
		DO("flis_promote -name=A");
		DO("flis_addlayer b.fit -name=B");
	}
}

#define expect_same(a, b, ...) do { \
		gchar *t_ = g_strdup_printf(__VA_ARGS__); \
		cr_expect_str_eq(a, b, "%s.\nexpected:\n%sthere is:\n%s", t_, b, a); \
		g_free(t_); \
	} while (0)

/* ---- undo of a mask command ---------------------------------------------- */

/* @first: a command before it, or NULL */
static void can_be_undone(const char *first, const char *what) {
	for (int kind = PLAIN; kind <= LAYERED; kind++)
		for (int steps = 0; steps < 2; steps++) {	/* with an operation on the image before, and one to redo */
			const char *doc = kind == PLAIN ? "plain image" : "layer";
			open_document(kind);
			if (steps)
				DO("fmul 0.9");
			if (first)
				DO("%s", first);
			if (steps) {
				DO("fmul 0.8");
				cr_assert_eq(undo_display_data(UNDO), 0);
				cr_assert_eq(redos(), 1);
			}
			gchar *image = document_text(), *history = history_text();
			const guint n = undos();
			DO("%s", what);
			gchar *new_image = document_text(), *new_history = history_text();
			cr_assert_str_neq(image, new_image, "setup: \"%s\" changes no mask", what);
			cr_expect_eq(undos(), n + 1, "%s, \"%s\": %u new undo entries, expected 1", doc, what, undos() - n);
			cr_expect_eq(redos(), 0, "%s, \"%s\": the redo entries are still there", doc, what);
			if (undos() == n + 1) {
				cr_expect_eq(undo_display_data(UNDO), 0, "%s: undo of \"%s\" fails", doc, what);
				gchar *i = document_text(), *h = history_text();
				expect_same(i, image, "%s, undo of \"%s\", image and mask", doc, what);
				expect_same(h, history, "%s, undo of \"%s\", history", doc, what);
				g_free(i);
				g_free(h);
				cr_expect_eq(undo_display_data(REDO), 0, "%s: redo of \"%s\" fails", doc, what);
				i = document_text();
				h = history_text();
				expect_same(i, new_image, "%s, redo of \"%s\", image and mask", doc, what);
				expect_same(h, new_history, "%s, redo of \"%s\", history", doc, what);
				g_free(i);
				g_free(h);
			}
			g_free(image);
			g_free(history);
			g_free(new_image);
			g_free(new_history);
		}
}

#define UNDO_OF(name, first, what) Test(mask_steps, undo_##name) { can_be_undone(first, what); }
UNDO_OF(from_luminance, NULL, "mask_from_lum")
UNDO_OF(from_luminance_over_a_mask, "mask_from_channel -channel=0", "mask_from_lum -invert")
UNDO_OF(from_a_channel, NULL, "mask_from_channel -channel=1")
UNDO_OF(from_a_colour, NULL, "mask_from_color -cr=0.4 -cg=0.4 -cb=0.4 -tol=0.3")
UNDO_OF(from_a_file, NULL, "mask_from_lum -filename=m.fit")
UNDO_OF(invert, "mask_from_lum", "mask_invert")
UNDO_OF(multiply, "mask_from_lum", "mask_fmul 0.5")
UNDO_OF(blur, "mask_from_lum", "mask_blur -r=2")
UNDO_OF(feather, "mask_from_lum", "mask_feather -dist=3")
UNDO_OF(threshold, "mask_from_lum", "mask_threshold -lo=0.3 -hi=0.6")
UNDO_OF(stretch, "mask_from_lum", "mask_autostretch")
UNDO_OF(depth, "mask_from_lum", "mask_bitpix 16")
UNDO_OF(clear, "mask_from_lum", "clear_mask")

/* The rules that image operations by commands follow already */
Test(mask_steps, control_undo_of_an_image_operation) { can_be_undone("mask_from_lum", "fmul 0.5 -mask"); }

/* A mask, a step through it, another mask: back and forth over all of it */
Test(mask_steps, undo_and_redo_of_masks_and_steps) {
	static const char *const steps[] = { "fmul 0.9", "mask_from_lum", "fmul 0.5 -mask", "mask_invert", "fmul 0.7 -mask", "clear_mask", "fmul 1.1" };
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		gchar *was[G_N_ELEMENTS(steps) + 1];
		open_document(kind);
		undo_flush();
		was[0] = document_text();
		for (int i = 0; i < G_N_ELEMENTS(steps); i++) {
			DO("%s", steps[i]);
			was[i + 1] = document_text();
		}
		cr_assert_eq(undos(), G_N_ELEMENTS(steps), "%u undo entries for %d commands", undos(), (int)G_N_ELEMENTS(steps));
		for (int i = G_N_ELEMENTS(steps); i-- > 0; ) {
			cr_assert_eq(undo_display_data(UNDO), 0);
			gchar *now = document_text();
			expect_same(now, was[i], "undo of \"%s\"", steps[i]);
			g_free(now);
		}
		for (int i = 0; i < G_N_ELEMENTS(steps); i++) {
			cr_assert_eq(undo_display_data(REDO), 0);
			gchar *now = document_text();
			expect_same(now, was[i + 1], "redo of \"%s\"", steps[i]);
			g_free(now);
		}
		for (int i = 0; i <= G_N_ELEMENTS(steps); i++)
			g_free(was[i]);
	}
}

Test(mask_steps, control_a_mask_command_that_fails) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		open_document(kind);
		DO("fmul 0.9");
		DO("fmul 0.8");
		cr_assert_eq(undo_display_data(UNDO), 0);
		gchar *old = everything();
		do_and_wait("mask_from_lum -filename=there_is_no_such_file.fit");
		cr_assert(strstr(said->str, "failed"), "setup: %s", said->str);
		gchar *now = everything();
		expect_same(now, old, "a mask command that fails");
		g_free(old);
		g_free(now);
	}
}

Test(mask_steps, control_no_undo_in_a_script) {
	com.script = TRUE;
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		open_document(kind);
		const guint n = undos();
		DO("fmul 0.9");
		DO("mask_from_lum");
		DO("mask_invert");
		cr_expect_eq(undos(), n);
	}
}

/* ---- the step that made a mask is deleted -------------------------------- */

/* @steps with the step @delete (the @nth called so) deleted must be @want.
 * Both lists are separated by ";". */
static void run_list(const char *steps) {
	gchar **l = g_strsplit(steps, ";", -1);
	for (int i = 0; l[i]; i++)
		DO("%s", l[i]);
	g_strfreev(l);
}

static void deleted(const char *steps, const char *op, int nth, const char *want, gboolean saved) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		const char *doc = kind == PLAIN ? "plain image" : "layer";
		size_t n;
		open_document(kind);
		run_list(want);
		float *right = pixels_now(&n);
		gboolean mask = gfit->mask != NULL;
		open_document(kind);
		run_list(steps);
		if (saved) {
			DO("save doc -flis");
			DO("close");
			DO("load doc.fit");
			if (kind == LAYERED)
				DO("flis_active_layer B");
		}
		gchar *before = everything();
		float *old = pixels_now(&n);
		cr_assert_gt(largest_difference(old, right, n), 1e-3, "setup: the mask makes no difference");
		gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_of(op, 0, nth));
		gchar *steps_before = history_text();
		int r = do_and_wait(line);	/* outside of a script it is 0 for an edit that is refused, too */
		g_free(line);
		gchar *steps_after = history_text();
		if (r || !strcmp(steps_before, steps_after)) {
			gchar *now = everything();
			cr_expect(FALSE, "%s, %s: deleting step %d of %s is refused: %s", doc, steps, nth, op, said->str);
			expect_same(now, before, "%s: refused, but not all is as before", doc);
			g_free(now);
		} else {
			float *now = pixels_now(&n);
			double d = largest_difference(now, right, n);
			cr_expect_leq(d, 2e-6, "%s, %s, step %d of %s deleted: other pixels than \"%s\", by %g", doc, steps, nth, op, want, d);
			cr_expect_eq(gfit->mask != NULL, mask, "%s: there is %s mask", doc, mask ? "no" : "still a");
			g_free(now);
			do_and_wait("flis_replay_check");
			const char *m = strstr(said->str, "max deviation ");
			cr_expect(m && g_ascii_strtod(m + strlen("max deviation "), NULL) <= 1e-5, "%s: flis_replay_check says: %s", doc, said->str);
			gchar *steps_now = steps_text(FALSE);
			DO("save after -flis");
			DO("load after.fit");
			gchar *in_file = steps_text(FALSE);
			expect_same(in_file, steps_now, "%s: the steps in the file", doc);
			g_free(in_file);
			g_free(steps_now);
		}
		g_free(steps_before);
		g_free(steps_after);
		g_free(old);
		g_free(right);
		g_free(before);
	}
}

#define DELETED(name, steps, op, nth, want) \
	Test(mask_steps, deleted_##name) { deleted(steps, op, nth, want, FALSE); } \
	Test(mask_steps, deleted_##name##_in_a_file) { deleted(steps, op, nth, want, TRUE); }

#define LUM "mask.from_luminance"
DELETED(mask_with_one_user, "fmul 0.9;mask_from_lum;fmul 0.5 -mask;fmul 0.7", LUM, 1, "fmul 0.9;fmul 0.5;fmul 0.7")
DELETED(mask_with_two_users, "mask_from_lum;fmul 0.5 -mask;gauss 1.5 -mask", LUM, 1, "fmul 0.5;gauss 1.5")
DELETED(mask_that_was_cleared, "mask_from_lum;fmul 0.5 -mask;clear_mask;fmul 0.7", LUM, 1, "fmul 0.5;fmul 0.7")
/* The image was masked twice; without the second mask the first one is there */
DELETED(control_second_mask, "mask_from_lum;fmul 0.5 -mask;mask_from_channel -channel=0;fmul 0.6 -mask", "mask.from_channel", 1, "mask_from_lum;fmul 0.5 -mask;fmul 0.6 -mask")

/* A mask with several steps: a later one can be deleted today, the rest of the
 * mask stays. */
DELETED(control_a_later_step_of_the_mask, "mask_from_lum;mask_invert;fmul 0.5 -mask", "mask.invert", 1, "mask_from_lum;fmul 0.5 -mask")
DELETED(control_the_step_that_used_it, "fmul 0.9;mask_from_lum;fmul 0.5 -mask;fmul 0.7", "arith.fmul", 2, "fmul 0.9;mask_from_lum;fmul 0.7")

/* The mask was changed after it was made.  Without its first step there is
 * nothing to change: the edit is refused and changes nothing, or the image is
 * calculated without a mask. */
Test(mask_steps, control_deleted_first_step_of_several) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		size_t n;
		open_document(kind);
		run_list("fmul 0.9;fmul 0.5");
		float *right = pixels_now(&n);
		open_document(kind);
		run_list("fmul 0.9;mask_from_lum;mask_invert;fmul 0.5 -mask");
		gchar *before = everything();
		gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_of(LUM, 0, 1));
		gchar *steps_before = history_text();
		int r = do_and_wait(line);
		g_free(line);
		gchar *now = everything(), *steps_after = history_text();
		float *p = pixels_now(&n);
		if (r || !strcmp(steps_before, steps_after)) {
			expect_same(now, before, "refused, but not all is as before");
			cr_expect(strstr(said->str, "mask"), "refused without a reason: %s", said->str);
		} else
			cr_expect_leq(largest_difference(p, right, n), 2e-6, "the step is deleted, but the image is not what it is without a mask");
		g_free(p);
		g_free(right);
		g_free(before);
		g_free(now);
		g_free(steps_before);
		g_free(steps_after);
	}
}

/* Undo after such an edit: nothing, or everything as it was */
Test(mask_steps, deleted_then_undo) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		open_document(kind);
		run_list("fmul 0.9;mask_from_lum;fmul 0.5 -mask");
		gchar *image = document_text(), *history = history_text();
		DO("flis_hist_delete %" G_GINT64_FORMAT, step_of(LUM, 0, 1));
		gchar *after = history_text();
		cr_expect_str_neq(after, history, "the step cannot be deleted: %s", said->str);
		g_free(after);
		if (undos()) {
			cr_expect_eq(undo_display_data(UNDO), 0);
			gchar *i = document_text(), *h = history_text();
			expect_same(i, image, "undo of the edit, image");
			expect_same(h, history, "undo of the edit, history");
			g_free(i);
			g_free(h);
		}
		g_free(image);
		g_free(history);
	}
}

/* A layer mask that a merge used, and the steps of a mask before the merge */
Test(mask_steps, control_a_mask_used_by_a_merge) {
	open_document(LAYERED);
	DO("mask_from_lum -layermask=B");
	gchar *before = document_text();
	DO("flis_mergedown B");
	gchar *merged = everything(), *steps = history_text();
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_of(LUM, 0, 1));
	int r = do_and_wait(line);
	g_free(line);
	gchar *now = everything(), *steps_now = history_text();
	if (r || !strcmp(steps, steps_now))
		expect_same(now, merged, "refused, but not all is as before");
	else {	/* the merge without the mask */
		DO("flis_replay_check");
	}
	g_free(now);
	g_free(before);
	g_free(merged);
	g_free(steps);
	g_free(steps_now);
}
