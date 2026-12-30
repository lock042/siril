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
 * test_nde_merge_masks — the masks of merged layers that the merge itself does not
 * use (the processing mask, a layer mask that is switched off) come back when the
 * merge is undone in the history.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include <errno.h>
#include <unistd.h>
#include <sys/syscall.h>
#include "core/nde/nde_composite.h"
#include "core/nde/nde_replay.h"
#include "core/processing_thread.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static gboolean no_space;
#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__)
#define CAN_FAIL 1
ssize_t write(int fd, const void *p, size_t n) {
	if (fd > 2 && no_space) {
		errno = ENOSPC;
		return -1;
	}
	return syscall(SYS_write, fd, p, n);
}
#else
#define CAN_FAIL 0
#endif

static void setup(void) {
	no_space = FALSE;
	session_begin(FALSE);
	write_start_image("below.fit", 3, 1);
	write_start_image("a.fit", 0, 1);
	write_start_image("m.fit", 1, 1);
}
TestSuite(nde_merge_masks, .init = setup, .fini = session_end, .timeout = 60);

static int below, above;

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		if (*g_strstrip(l[i]))
			DO("%s", l[i]);
	g_strfreev(l);
}

static void two_layers(void) {
	run("load below.fit; flis_promote -name=Below");
	below = flis_active_layer()->item_id;
	run("flis_addlayer a.fit -name=Above");
	above = flis_active_layer()->item_id;
}

static gchar *layer_text(int item) {
	const flis_layer_t *y = flis_layer_get_by_id(item);
	cr_assert_not_null(y, "layer %d is not there", item);
	const size_t n = y->fit->rx * y->fit->ry;
	gchar *p = pixels_checksum(y->fit), *m = mask_checksum(y->fit->mask, n),
	      *lm = checksum_of(y->lmask ? y->lmask->data : NULL, y->lmask ? n * y->lmask->bitpix / 8 : 0);
	gchar *s = g_strdup_printf("pixels %s\nmask %d %s %s\nlayer mask %d %s %s\n", p,
			y->fit->mask ? y->pmask_item_id : 0, m, y->fit->mask && y->fit->mask_active ? "on" : "off",
			y->lmask ? y->lmask_item_id : 0, lm, y->lmask && y->lmask_active ? "on" : "off");
	g_free(p);
	g_free(m);
	g_free(lm);
	return s;
}

static gint64 the_merge(void) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gint64 id = 0;
	for (guint i = 0; log && i < log->len; i++)
		if (nde_composite_is_op(((nde_record *)g_ptr_array_index(log, i))->op_id))
			id = ((nde_record *)g_ptr_array_index(log, i))->record_id;
	g_ptr_array_unref(log);
	return id;
}

static void undo_merge(void) {
	gchar *err = NULL;
	cr_assert(reserve_thread());
	const gboolean ok = nde_composite_undo_execute(the_merge(), &err);
	unreserve_thread();
	cr_assert(ok, "%s", err);
}

static void expect_layer(int item, const gchar *wanted, const char *when) {
	gchar *is = layer_text(item);
	cr_expect_str_eq(is, wanted, "%s: layer %d is\n%sinstead of\n%s", when, item, is, wanted);
	g_free(is);
}

/* The masks are there as before, also after the file was saved and opened */
static void masks_come_back(const char *masks, const char *merge) {
	for (int saved = 0; saved < 3; saved++) {
		const char *when = saved ? saved > 1 ? "undone, saved and opened" : "saved, opened and undone" : "undone";
		if (single_image_is_loaded())
			DO("close");
		two_layers();
		run(masks);
		/* a file has the masks as 32-bit ones: the same start for all cases */
		run("save doc -flis; close; load doc.fit");
		gchar *b = layer_text(below), *a = layer_text(above);
		DO(merge, above);
		if (saved == 1)
			run("save doc -flis; close; load doc.fit");
		cr_expect_eq(do_and_wait("flis_replay_check"), 0, "%s", said->str);
		undo_merge();
		if (saved == 2)
			run("save doc -flis; close; load doc.fit");
		expect_layer(below, b, when);
		expect_layer(above, a, when);
		g_free(a);
		g_free(b);
	}
}

#define GIVEN_MASKS "mask_from_channel -channel=0 -filename=m.fit; flis_active_layer Below; mask_from_lum; flis_active_layer Above"
Test(nde_merge_masks, merge_down) {
	masks_come_back(GIVEN_MASKS, "flis_mergedown %d");
}
Test(nde_merge_masks, flatten) {
	masks_come_back(GIVEN_MASKS, "flis_flatten");
}
Test(nde_merge_masks, with_layer_masks) {
	masks_come_back(GIVEN_MASKS "; flis_setmask Above m.fit; flis_setmask Below m.fit; flis_setmaskactive Above off",
			"flis_mergedown %d");
}

Test(nde_merge_masks, inactive_mask_stays_inactive) {
	two_layers();
	run("mask_from_channel -channel=0");
	flis_layer_get_by_id(above)->fit->mask_active = FALSE;
	gchar *a = layer_text(above);
	DO("flis_mergedown %d", above);
	undo_merge();
	expect_layer(above, a, "undone");
	g_free(a);
}

Test(nde_merge_masks, no_space_for_the_mask) {
	if (!CAN_FAIL)
		cr_skip_test("writing cannot fail here");
	two_layers();
	run("fmul 0.9; flis_active_layer Below; fmul 0.9; flis_active_layer Above");	/* the layers are stored */
	flis_layer_t *lay = flis_layer_get_by_id(above);
	lay->fit->mask = calloc(1, sizeof(mask_t));
	lay->fit->mask->bitpix = 8;
	lay->fit->mask->data = calloc(SW * SH, 1);
	lay->fit->mask_active = TRUE;
	gchar *a = layer_text(above);
	gchar *line = g_strdup_printf("flis_mergedown %d", above);
	no_space = TRUE;
	do_and_wait(line);
	no_space = FALSE;
	g_free(line);
	cr_expect_eq(flis_layer_count(), 2, "merged without its mask");
	lay->pmask_item_id = 0;
	expect_layer(above, a, "refused");
	g_free(a);
}

/* An edit of the step that made the mask, after the merge */
static void edited(const char *before, const char *params, const char *wanted) {
	two_layers();
	run(wanted);
	gchar *a = layer_text(above);
	run("close");
	two_layers();
	run(before);
	DO("flis_mergedown %d", above);
	const gint64 id = step_of("mask.from_channel", 0, 1);
	if (params)
		DO("flis_amend %" G_GINT64_FORMAT " %s", id, params);
	else
		DO("flis_hist_delete %" G_GINT64_FORMAT, id);
	cr_expect_eq(do_and_wait("flis_replay_check"), 0, "%s", said->str);
	run("save doc -flis; close; load doc.fit");
	undo_merge();
	expect_layer(above, a, "edited and undone");
	g_free(a);
}
Test(nde_merge_masks, step_of_the_mask_amended) {
	edited("mask_from_channel -channel=0 -bitdepth=32; fmul 0.8 -mask",
	       "channel=0;autostretch=0;invert=1;bitpix=32", "mask_from_channel -channel=0 -bitdepth=32 -invert; fmul 0.8 -mask");
}
Test(nde_merge_masks, unused_mask_amended) {
	edited("mask_from_channel -channel=0 -bitdepth=32",
	       "channel=0;autostretch=0;invert=1;bitpix=32", "mask_from_channel -channel=0 -bitdepth=32 -invert");
}
Test(nde_merge_masks, step_of_the_mask_deleted) {
	edited("mask_from_channel -channel=0 -bitdepth=32; fmul 0.8 -mask", NULL, "fmul 0.8");
}
Test(nde_merge_masks, earlier_step_amended) {
	two_layers();
	run("fmul 0.8; mask_from_channel -channel=0 -bitdepth=32");
	DO("flis_mergedown %d", above);
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.5", step_of("arith.fmul", 0, 1));
	undo_merge();
	const flis_layer_t *lay = flis_layer_get_by_id(above);
	cr_assert_not_null(lay->fit->mask);
	const double d = largest_difference(lay->fit->mask->data, lay->fit->fdata, SW * SH);
	cr_expect_lt(d, 1e-5, "the mask is not made from the changed layer: %g", d);
}

/* The mask of a linked duplicate goes with the step that made that of its source;
 * the layer mask of the other merged layer stays */
Test(nde_merge_masks, mask_of_a_merged_duplicate_deleted) {
	two_layers();
	run("flis_setmask Below m.fit; mask_from_channel -channel=0");
	DO("flis_duplicate %d -linked", above);
	const int copy = flis_active_layer()->item_id;
	DO("flis_movelayer %d -below=%d", copy, above);
	flis_layer_lmask_id(flis_layer_get_by_id(below));	/* it gets its number when it is first used */
	gchar *b = layer_text(below);
	DO("flis_mergedown %d", copy);
	DO("flis_hist_delete %" G_GINT64_FORMAT, step_of("mask.from_channel", 0, 1));
	cr_expect_null(flis_layer_get_by_id(above)->fit->mask);
	run("save doc -flis; close; load doc.fit");
	undo_merge();
	cr_expect_null(flis_layer_get_by_id(copy)->fit->mask, "the duplicate has the deleted mask");
	expect_layer(below, b, "undone");
	g_free(b);
}

/* No step made this mask, so it cannot follow another crop */
Test(nde_merge_masks, crop_before_a_painted_mask) {
	two_layers();
	run("crop 2 3 30 20");
	flis_layer_t *lay = flis_layer_get_by_id(above);
	lay->fit->mask = calloc(1, sizeof(mask_t));
	lay->fit->mask->bitpix = 8;
	lay->fit->mask->data = calloc(30 * 20, 1);
	lay->fit->mask_active = TRUE;
	DO("flis_mergedown %d", above);
	gchar *was = everything();
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_of("geometry.crop", 0, 1));
	do_and_wait(line);
	g_free(line);
	gchar *now = everything();
	cr_expect_str_eq(now, was, "%s", said->str);
	g_free(now);
	g_free(was);
	undo_merge();
	cr_expect_not_null(flis_layer_get_by_id(above)->fit->mask);
}
