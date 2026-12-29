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
 * test_nde_checkpoint — the in-session baseline checkpoint store (P2.B):
 *   - ensure/get round-trip is pixel-EXACT for ushort and float
 *   - ensure is idempotent (first pre-op pixels win, later ones ignored)
 *   - exists / drop / purge behave
 *   - ensure-after-first-record ordering: the baseline reflects the pixels
 *     handed to the FIRST ensure, not a later state
 */

#include <criterion/criterion.h>
#include <glib.h>
#include <glib/gstdio.h>

#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/siril.h"
#include "io/image_format_fits.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static void setup(void) {
	memset(&com, 0, sizeof(com));
	com.uniq = g_new0(single, 1);
	com.max_thread = 1;
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());   /* one tier, never ~/.cache */
}

static void teardown(void) {
	nde_checkpoint_purge();
	g_clear_pointer(&com.uniq, g_free);
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = NULL;
	g_clear_pointer(&com.pref.nde_disk_dir, g_free);
}

TestSuite(nde_checkpoint, .init = setup, .fini = teardown);

/* ---- fixtures ---------------------------------------------------------- */

static fits *make_float(int rx, int ry, int nch, float base) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, rx, ry, nch, DATA_FLOAT), 0);
	size_t n = (size_t)rx * ry * nch;
	for (size_t i = 0; i < n; i++)
		f->fdata[i] = base + (float)i * 1e-4f;
	return f;
}

static fits *make_ushort(int rx, int ry, int nch, WORD base) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, rx, ry, nch, DATA_USHORT), 0);
	size_t n = (size_t)rx * ry * nch;
	for (size_t i = 0; i < n; i++)
		f->data[i] = (WORD)(base + (WORD)(i * 7));
	return f;
}

static void free_fit(fits *f) {
	if (f) { clearfits(f); free(f); }
}

/* ---- tests ------------------------------------------------------------- */

Test(nde_checkpoint, roundtrip_float_exact) {
	fits *src = make_float(17, 13, 3, 0.25f);
	nde_checkpoint_baseline_ensure(src, 4);
	cr_assert(nde_checkpoint_baseline_exists(4));

	fits *got = nde_state_release(nde_checkpoint_baseline_get(4));
	cr_assert_not_null(got);
	cr_assert_eq(got->rx, src->rx);
	cr_assert_eq(got->ry, src->ry);
	cr_assert_eq(got->naxes[2], src->naxes[2]);
	cr_assert_eq(got->type, DATA_FLOAT);
	size_t n = (size_t)src->rx * src->ry * src->naxes[2];
	for (size_t i = 0; i < n; i++)
		cr_assert_eq(got->fdata[i], src->fdata[i],
		             "float pixel %zu mismatch: %g != %g", i, got->fdata[i], src->fdata[i]);
	free_fit(got);
	free_fit(src);
}

Test(nde_checkpoint, roundtrip_ushort_exact) {
	fits *src = make_ushort(9, 11, 1, 100);
	nde_checkpoint_baseline_ensure(src, -1);   /* plain image key */
	cr_assert(nde_checkpoint_baseline_exists(-1));

	fits *got = nde_state_release(nde_checkpoint_baseline_get(-1));
	cr_assert_not_null(got);
	cr_assert_eq(got->type, DATA_USHORT);
	size_t n = (size_t)src->rx * src->ry * src->naxes[2];
	for (size_t i = 0; i < n; i++)
		cr_assert_eq(got->data[i], src->data[i],
		             "ushort pixel %zu mismatch: %u != %u", i, got->data[i], src->data[i]);
	free_fit(got);
	free_fit(src);
}

Test(nde_checkpoint, ensure_is_idempotent) {
	fits *first = make_float(8, 8, 1, 0.1f);
	fits *later = make_float(8, 8, 1, 0.9f);
	nde_checkpoint_baseline_ensure(first, 7);   /* wins */
	nde_checkpoint_baseline_ensure(later, 7);   /* ignored */

	fits *got = nde_state_release(nde_checkpoint_baseline_get(7));
	cr_assert_not_null(got);
	/* Baseline must reflect the FIRST ensure's pixels. */
	cr_assert_eq(got->fdata[0], first->fdata[0]);
	cr_assert_neq(got->fdata[0], later->fdata[0]);
	free_fit(got);
	free_fit(first);
	free_fit(later);
}

Test(nde_checkpoint, adopt_overwrites) {
	fits *a = make_float(8, 8, 1, 0.1f);
	fits *b = make_float(8, 8, 1, 0.9f);
	nde_checkpoint_baseline_ensure(a, 3);
	nde_checkpoint_baseline_adopt(&(nde_state){ .pix = b }, 3);   /* load path */

	fits *got = nde_state_release(nde_checkpoint_baseline_get(3));
	cr_assert_not_null(got);
	cr_assert_eq(got->fdata[0], b->fdata[0]);
	free_fit(got);
	free_fit(a);
	free_fit(b);
}

Test(nde_checkpoint, drop_and_purge) {
	fits *f1 = make_float(4, 4, 1, 0.2f);
	fits *f2 = make_float(4, 4, 1, 0.3f);
	nde_checkpoint_baseline_ensure(f1, 1);
	nde_checkpoint_baseline_ensure(f2, 2);
	cr_assert(nde_checkpoint_baseline_exists(1));
	cr_assert(nde_checkpoint_baseline_exists(2));

	nde_checkpoint_drop(1);
	cr_assert_not(nde_checkpoint_baseline_exists(1));
	cr_assert(nde_checkpoint_baseline_exists(2));

	nde_checkpoint_purge();
	cr_assert_not(nde_checkpoint_baseline_exists(2));
	cr_assert_null(nde_state_release(nde_checkpoint_baseline_get(2)));
	free_fit(f1);
	free_fit(f2);
}

Test(nde_checkpoint, get_absent_is_null) {
	cr_assert_not(nde_checkpoint_baseline_exists(42));
	cr_assert_null(nde_state_release(nde_checkpoint_baseline_get(42)));
}

/* Ordering: ensure captures the pre-FIRST-op pixels even though the source
 * buffer is subsequently mutated in place (mirrors the worker `orig` being
 * reused/cleared after append). */
Test(nde_checkpoint, captures_pre_first_op_state) {
	fits *pre = make_float(6, 6, 1, 0.4f);
	float saved0 = pre->fdata[0];
	nde_checkpoint_baseline_ensure(pre, 5);
	/* Mutate the source AFTER ensure — the swap copy must be independent. */
	size_t n = (size_t)pre->rx * pre->ry;
	for (size_t i = 0; i < n; i++)
		pre->fdata[i] = 0.99f;

	fits *got = nde_state_release(nde_checkpoint_baseline_get(5));
	cr_assert_not_null(got);
	cr_assert_eq(got->fdata[0], saved0);
	cr_assert_neq(got->fdata[0], pre->fdata[0]);
	free_fit(got);
	free_fit(pre);
}

/* ======================================================================= */
/* F1: a baseline is only ever created for an item with no pixel history   */
/* ======================================================================= */

/* A FLIS document, so layer items and joint records are real.  The history is
 * dropped before the layers (attach(NULL) also purges the checkpoints). */
static void guard_setup(void) {
	flis_test_init_com();
}

static void guard_teardown(void) {
	nde_history_attach(NULL);
	flis_test_cleanup_com();
}

TestSuite(nde_baseline_guard, .init = guard_setup, .fini = guard_teardown);

/* Both storage tiers, or the second would quietly catch what the first
 * refuses.  The disk tier's real value is kept in a static: one break at a
 * time. */
static gchar *real_disk_dir;

static gchar *break_swap_dir(void) {
	gchar *real = com.pref.swap_dir;
	com.pref.swap_dir = g_build_filename(real, "nde-no-such-dir-XXXXXX-gone", NULL);
	real_disk_dir = com.pref.nde_disk_dir;
	com.pref.nde_disk_dir = g_strdup(com.pref.swap_dir);
	return real;
}

static void restore_swap_dir(gchar *real) {
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = real;
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = real_disk_dir;
	real_disk_dir = NULL;
}

/* A replayable-looking Tier-A record on @item (LAYER scope), or a JOINT one
 * when @outputs names its participants. */
static gint64 append_layer_record(const char *op_id, gint item,
                                  const gint *outputs, guint n_outputs) {
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup(op_id);
	rec->op_version = 1;
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = item;
	for (guint i = 0; i < n_outputs; i++)
		nde_record_add_output(rec, "image", outputs[i]);
	return nde_history_append(rec);
}

Test(nde_baseline_guard, flis_layer_failed_first_baseline) {
	flis_layer_t *lay = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "L");
	cr_assert_not_null(lay);
	gint item = lay->item_id;

	/* Op A: the baseline write fails, the record is appended regardless. */
	gchar *real = break_swap_dir();
	nde_checkpoint_baseline_ensure(lay->fit, item);
	restore_swap_dir(real);
	cr_assert_not(nde_checkpoint_baseline_exists(item));
	append_layer_record("filters.asinh", item, NULL, 0);

	/* Op B: the pixels now contain A — they are not this layer's origin. */
	nde_checkpoint_baseline_ensure(lay->fit, item);
	cr_assert_not(nde_checkpoint_baseline_exists(item));
}

Test(nde_baseline_guard, joint_participants_failed_first_baseline) {
	flis_layer_t *l1 = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "A");
	flis_layer_t *l2 = flis_test_add_layer(make_float(8, 8, 1, 0.3f), "B");
	gint parts[2] = { l1->item_id, l2->item_id };

	/* A joint op whose participants' baselines could not be written: one
	 * record, anchored on the first, writing both (image_format_flis.c). */
	gchar *real = break_swap_dir();
	nde_checkpoint_baseline_ensure(l1->fit, parts[0]);
	nde_checkpoint_baseline_ensure(l2->fit, parts[1]);
	restore_swap_dir(real);
	append_layer_record("flis.layers_match", parts[0], parts, 2);

	/* The NON-anchor participant's history is the joint record too. */
	nde_checkpoint_baseline_ensure(l1->fit, parts[0]);
	nde_checkpoint_baseline_ensure(l2->fit, parts[1]);
	cr_assert_not(nde_checkpoint_baseline_exists(parts[0]));
	cr_assert_not(nde_checkpoint_baseline_exists(parts[1]));
}

/* Compositing state is not pixel history: a tinted layer still shows its
 * original pixels, and those may become its baseline. */
Test(nde_baseline_guard, compositing_only_history_still_seeds) {
	flis_layer_t *lay = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "L");
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup("layer.set_tint");
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = lay->item_id;
	nde_history_append(rec);
	cr_assert_not(nde_item_has_pixel_history(lay->item_id));

	nde_checkpoint_baseline_ensure(lay->fit, lay->item_id);
	cr_assert(nde_checkpoint_baseline_exists(lay->item_id));
}

/* Another layer's history is not this one's. */
Test(nde_baseline_guard, other_items_history_does_not_block) {
	flis_layer_t *l1 = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "A");
	flis_layer_t *l2 = flis_test_add_layer(make_float(8, 8, 1, 0.3f), "B");
	append_layer_record("filters.asinh", l1->item_id, NULL, 0);
	nde_checkpoint_baseline_ensure(l2->fit, l2->item_id);
	cr_assert(nde_checkpoint_baseline_exists(l2->item_id));
}

/* An item born of a merge has the merge as its first record; its origin is
 * the merge's inputs, so it never acquires a baseline afterwards. */
Test(nde_baseline_guard, composite_born_item_gets_no_baseline) {
	flis_layer_t *lay = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "M");
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup("layer.merge_down");
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_DOCUMENT;
	rec->target_item_id = lay->item_id;
	nde_history_append(rec);
	cr_assert(nde_item_has_pixel_history(lay->item_id));
	nde_checkpoint_baseline_ensure(lay->fit, lay->item_id);
	cr_assert_not(nde_checkpoint_baseline_exists(lay->item_id));
}

/* The loader's adopt is the on-disk baseline and stays unconditional. */
Test(nde_baseline_guard, adopt_ignores_history) {
	flis_layer_t *lay = flis_test_add_layer(make_float(8, 8, 1, 0.2f), "L");
	append_layer_record("filters.asinh", lay->item_id, NULL, 0);
	nde_checkpoint_baseline_adopt(&(nde_state){ .pix = lay->fit }, lay->item_id);
	cr_assert(nde_checkpoint_baseline_exists(lay->item_id));
}
