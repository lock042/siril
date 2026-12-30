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
 * test_flis_roundtrip — full save/load round-trip of a synthetic FLIS,
 * verifying that metadata, pixel data, layer ordering, and FLIS-specific
 * keys (LAYER_COLOR tint, blend modes, opacities, group membership,
 * unknown METADATA entries) are preserved byte-for-byte through one
 * save_flis → load_flis cycle.
 */

#include <unistd.h>

#include <criterion/criterion.h>

#include "core/icc_profile.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static char *tmpdir = NULL;
static char *tmppath = NULL;

static void setup(void) {
	flis_test_init_com();
	tmpdir = g_dir_make_tmp("flis-rt-XXXXXX", NULL);
	tmppath = g_build_filename(tmpdir, "test.fit", NULL);
}

static void teardown(void) {
	if (tmppath) { g_unlink(tmppath); g_free(tmppath); tmppath = NULL; }
	if (tmpdir)  { g_rmdir(tmpdir);   g_free(tmpdir);   tmpdir  = NULL; }
	flis_test_cleanup_com();
}

TestSuite(flis_roundtrip, .init = setup, .fini = teardown);

/* Smallest possible round-trip: 1 layer with default everything.  Validates
 * the core save → load path independently of any FLIS-specific feature. */
Test(flis_roundtrip, single_layer_minimal) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	cr_assert_not_null(l);
	cr_assert_eq(save_flis(tmppath), 0, "save_flis failed");

	/* Tear down the in-memory state and reload from disk */
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0, "load_flis failed");
	cr_assert_eq(flis_layer_count(), 1);

	flis_layer_t *reloaded = (flis_layer_t *)com.uniq->layers->data;
	cr_assert_str_eq(reloaded->layer_name, "base");
	cr_assert_eq(reloaded->fit->rx, 8);
	cr_assert_eq(reloaded->fit->ry, 8);
	cr_assert_eq(reloaded->fit->naxes[2], 1);
	cr_assert_float_eq(reloaded->fit->fdata[0], 0.25f, 1e-5);
}

/* Two-layer round-trip with non-default blend mode and opacity on top.
 * Verifies that blend_mode + opacity + visibility serialise correctly. */
Test(flis_roundtrip, two_layers_with_blend_and_opacity) {
	flis_layer_t *base = flis_test_add_layer(flis_test_make_rgb_fits(4, 4, 0.1f, 0.2f, 0.3f), "OSC");
	flis_layer_t *top  = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.7f), "Ha");
	cr_assert_eq(flis_layer_set_blend_mode(top, FLIS_BLEND_SCREEN), 0);
	cr_assert_eq(flis_layer_set_opacity(top, 0.8f), 0);

	/* Snapshot IDs before save/free — `base` and `top` become dangling
	 * pointers after flis_free_layers and must not be dereferenced. */
	gint base_id = base->item_id;
	gint top_id  = top->item_id;

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	cr_assert_eq(flis_layer_count(), 2);

	flis_layer_t *r_base = (flis_layer_t *)com.uniq->layers->data;
	flis_layer_t *r_top  = (flis_layer_t *)com.uniq->layers->next->data;

	cr_assert_str_eq(r_base->layer_name, "OSC");
	cr_assert_eq(r_base->fit->naxes[2], 3);
	cr_assert_float_eq(r_base->fit->fpdata[0][0], 0.1f, 1e-5);
	cr_assert_float_eq(r_base->fit->fpdata[1][0], 0.2f, 1e-5);
	cr_assert_float_eq(r_base->fit->fpdata[2][0], 0.3f, 1e-5);

	cr_assert_str_eq(r_top->layer_name, "Ha");
	cr_assert_eq(r_top->fit->naxes[2], 1);
	cr_assert_float_eq(r_top->fit->fdata[0], 0.7f, 1e-5);
	cr_assert_eq(r_top->blend_mode, FLIS_BLEND_SCREEN);
	cr_assert_float_eq(r_top->opacity, 0.8f, 1e-5);

	/* base layer item_id should be preserved */
	cr_assert_eq(r_base->item_id, base_id);
	cr_assert_eq(r_top->item_id, top_id);
}

Test(flis_roundtrip, mono_layer_tint_round_trips) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.0f), "base");
	flis_layer_t *ha = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "Ha");
	cr_assert_eq(flis_layer_set_tint(ha, 1.0, 0.2, 0.1), 0);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	flis_layer_t *r_ha = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert(r_ha->has_tint, "tint should survive round-trip");
	cr_assert_float_eq(r_ha->layer_tint.r, 1.0, 1e-5);
	cr_assert_float_eq(r_ha->layer_tint.g, 0.2, 1e-5);
	cr_assert_float_eq(r_ha->layer_tint.b, 0.1, 1e-5);
}

Test(flis_roundtrip, locked_flag_survives) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.0f), "base");
	cr_assert_eq(flis_layer_set_locked(l, TRUE), 0);
	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	flis_layer_t *r = (flis_layer_t *)com.uniq->layers->data;
	cr_assert(r->locked);
}

Test(flis_roundtrip, group_membership_survives) {
	flis_layer_t *base = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.0f), "base");
	flis_layer_t *top  = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 1.0f), "narrow");
	flis_group_t *g = flis_group_add("Narrowband");
	cr_assert_not_null(g);
	cr_assert_eq(flis_layer_set_group(top, g->item_id), 0);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	flis_free_groups(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	cr_assert_eq(flis_group_count(), 1);
	flis_layer_t *r_base = (flis_layer_t *)com.uniq->layers->data;
	flis_layer_t *r_top  = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_eq(r_base->group_id, 0);
	cr_assert_neq(r_top->group_id, 0);

	flis_group_t *r_g = (flis_group_t *)com.uniq->groups->data;
	cr_assert_str_eq(r_g->name, "Narrowband");
	cr_assert_eq(r_top->group_id, r_g->item_id);
	(void)base;  /* unused after free */
}

Test(flis_roundtrip, layer_order_preserved) {
	/* Add three layers, then save/load: the order they come back in must
	 * match (the lowest layer_order is at the head of com.uniq->layers). */
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.1f), "first");
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.2f), "second");
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.3f), "third");

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	GSList *l = com.uniq->layers;
	cr_assert_str_eq(((flis_layer_t *)l->data)->layer_name, "first");
	l = l->next;
	cr_assert_str_eq(((flis_layer_t *)l->data)->layer_name, "second");
	l = l->next;
	cr_assert_str_eq(((flis_layer_t *)l->data)->layer_name, "third");
}

Test(flis_roundtrip, position_offset_survives) {
	flis_test_add_layer(flis_test_make_mono_fits(16, 16, 0.0f), "canvas");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.5f), "patch");
	top->position_x = 4;
	top->position_y = 3;

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	flis_layer_t *r_top = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_eq(r_top->position_x, 4);
	cr_assert_eq(r_top->position_y, 3);
}

/* §6.3 forward-compat: any METADATA key the loader does not recognise
 * (e.g. attributes added by a future Siril release) is stashed on the
 * layer / group and re-emitted on save so the round-trip is lossless. */
Test(flis_roundtrip, unknown_layer_metadata_round_trips) {
	flis_layer_t *base = flis_test_add_layer(
	    flis_test_make_mono_fits(8, 8, 0.5f), "base");
	/* Simulate a future-version key that this build doesn't understand. */
	base->unknown_metadata = g_strdup("FUTURE_KEY=hello world;ANOTHER=42");

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	flis_layer_t *r = (flis_layer_t *)com.uniq->layers->data;
	cr_assert_not_null(r->unknown_metadata,
	    "unknown metadata must be preserved across save/load");
	/* The exact ordering matches the build/parse contract: known keys
	 * first, then unknown.  Pair order within unknown is preserved. */
	cr_assert(strstr(r->unknown_metadata, "FUTURE_KEY=hello world") != NULL,
	    "FUTURE_KEY value preserved (got: %s)", r->unknown_metadata);
	cr_assert(strstr(r->unknown_metadata, "ANOTHER=42") != NULL,
	    "ANOTHER value preserved (got: %s)", r->unknown_metadata);
}

Test(flis_roundtrip, unknown_group_metadata_round_trips) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.5f), "base");
	flis_group_t *grp = flis_group_add("g1");
	cr_assert_not_null(grp);
	grp->unknown_metadata = g_strdup("FUTURE_GROUP_KEY=alpha;BLEND_PROFILE=lab");

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	flis_free_groups(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	cr_assert_not_null(com.uniq->groups);
	flis_group_t *r_grp = (flis_group_t *)com.uniq->groups->data;
	cr_assert_not_null(r_grp->unknown_metadata);
	cr_assert(strstr(r_grp->unknown_metadata, "FUTURE_GROUP_KEY=alpha") != NULL);
	cr_assert(strstr(r_grp->unknown_metadata, "BLEND_PROFILE=lab") != NULL);
}

/* Embedded ICC profile survives a save → load cycle (C1 regression: the
 * loader freed the file profile handle before copying it into com.uniq —
 * a use-after-free that meant the profile never round-tripped). */
Test(flis_roundtrip, embedded_icc_profile_survives) {
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 0.2f, 0.4f, 0.6f), "base");
	com.uniq->icc_profile = cmsCreate_sRGBProfile();
	cr_assert_not_null(com.uniq->icc_profile);
	com.uniq->color_managed = TRUE;
	com.pref.fits_save_icc = TRUE;

	cr_assert_eq(save_flis(tmppath), 0, "save_flis failed");

	flis_free_layers(com.uniq);
	cmsCloseProfile(com.uniq->icc_profile);
	com.uniq->icc_profile = NULL;
	com.uniq->color_managed = FALSE;

	cr_assert_eq(load_flis(tmppath), 0, "load_flis failed");
	cr_assert(com.uniq->color_managed,
	          "reloaded FLIS must be colour-managed");
	cr_assert_not_null(com.uniq->icc_profile,
	                   "embedded profile must be reinstalled on load");
	/* The reloaded handle must be a live lcms object — probing it via the
	 * lcms API would crash / return garbage on a dangling copy. */
	cr_assert_eq(cmsGetColorSpace(com.uniq->icc_profile), cmsSigRgbData,
	             "reloaded profile is not a valid RGB profile");
}

/* ---------------- graph step 3: real item ids for masks ---------------- */

static layermask_t *make_lmask(size_t w, size_t h, uint8_t v) {
	layermask_t *m = calloc(1, sizeof(layermask_t));
	m->w = w; m->h = h; m->bitpix = 8;
	m->data = malloc(w * h);
	memset(m->data, v, w * h);
	return m;
}

static void attach_pmask(flis_layer_t *lay, float v) {
	size_t n = (size_t)lay->fit->rx * lay->fit->ry;
	mask_t *pm = calloc(1, sizeof(mask_t));
	pm->bitpix = 32;
	pm->data = malloc(n * sizeof(float));
	for (size_t i = 0; i < n; i++)
		((float *)pm->data)[i] = v;
	lay->fit->mask = pm;
	lay->fit->mask_active = TRUE;
}

Test(flis_roundtrip, mask_ids_are_allocated_not_synthesised) {
	flis_layer_t *base = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top  = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 128)), 0);
	attach_pmask(top, 0.5f);

	/* no id until asked for, then one from the document's own counter */
	cr_assert_eq(top->lmask_item_id, 0);
	gint lm_id = flis_layer_lmask_id(top);
	gint pm_id = flis_layer_pmask_id(top);
	cr_assert_neq(lm_id, 0);
	cr_assert_neq(pm_id, lm_id);
	cr_assert_neq(lm_id, top->item_id + 10000, "the +10000 convention is retired");
	cr_assert_neq(pm_id, top->item_id + 20000, "the +20000 convention is retired");
	cr_assert(lm_id > base->item_id && lm_id > top->item_id,
	          "mask ids come from next_item_id, so they follow the layers");
	cr_assert_eq(flis_layer_lmask_id(top), lm_id, "the id is stable once allocated");

	/* a layer with no mask in that slot has no id to give */
	cr_assert_eq(flis_layer_lmask_id(base), 0);
	cr_assert_eq(flis_layer_pmask_id(base), 0);
}

Test(flis_roundtrip, mask_ids_round_trip) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 200)), 0);
	attach_pmask(top, 0.25f);
	gint lm_id = flis_layer_lmask_id(top);
	gint pm_id = flis_layer_pmask_id(top);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);

	flis_layer_t *r_top = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_not_null(r_top->lmask);
	cr_assert_not_null(r_top->fit->mask);
	cr_assert_eq(r_top->lmask_item_id, lm_id, "the layer mask keeps its id");
	cr_assert_eq(r_top->pmask_item_id, pm_id, "the processing mask keeps its id");
	/* and the counter is seeded past them, so nothing collides next */
	cr_assert(com.uniq->next_item_id > lm_id);
	cr_assert(com.uniq->next_item_id > pm_id);
}

Test(flis_roundtrip, mask_ids_survive_a_second_save) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 90)), 0);

	cr_assert_eq(save_flis(tmppath), 0);
	gint lm_id = top->lmask_item_id;
	cr_assert_neq(lm_id, 0, "saving allocates the id it writes");
	cr_assert_eq(save_flis(tmppath), 0);
	cr_assert_eq(top->lmask_item_id, lm_id, "a second save must not renumber");
}

Test(flis_roundtrip, item_lookup_resolves_every_kind) {
	flis_layer_t *base = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top  = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 30)), 0);
	attach_pmask(top, 0.75f);
	flis_group_t *grp = flis_group_add("g");
	cr_assert_not_null(grp);

	flis_layer_t *owner = NULL;
	cr_assert_eq(flis_item_lookup(base->item_id, &owner), FLIS_ITEM_LAYER);
	cr_assert_eq(owner, base);
	cr_assert_eq(flis_item_lookup(grp->item_id, &owner), FLIS_ITEM_GROUP);
	cr_assert_null(owner);
	cr_assert_eq(flis_item_lookup(flis_layer_lmask_id(top), &owner), FLIS_ITEM_LMASK);
	cr_assert_eq(owner, top);
	cr_assert_eq(flis_item_lookup(flis_layer_pmask_id(top), &owner), FLIS_ITEM_MASK);
	cr_assert_eq(owner, top);
	cr_assert_eq(flis_item_lookup(4242, &owner), FLIS_ITEM_NONE);
	cr_assert_eq(flis_item_lookup(0, &owner), FLIS_ITEM_NONE);

	/* removing the mask ends the item: the id resolves to nothing and is
	 * released rather than left dangling */
	gint gone = top->lmask_item_id;
	cr_assert_eq(flis_layer_remove_lmask(top), 0);
	cr_assert_eq(top->lmask_item_id, 0);
	cr_assert_eq(flis_item_lookup(gone, &owner), FLIS_ITEM_NONE);
}

Test(flis_roundtrip, moving_a_layer_mask_moves_its_id) {
	flis_layer_t *base = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top  = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 77)), 0);
	gint id = flis_layer_lmask_id(top);

	cr_assert_eq(flis_layer_move_lmask(top, base), 0);
	cr_assert_eq(base->lmask_item_id, id, "the mask is the same item on its new layer");
	cr_assert_eq(top->lmask_item_id, 0);
	flis_layer_t *owner = NULL;
	cr_assert_eq(flis_item_lookup(id, &owner), FLIS_ITEM_LMASK);
	cr_assert_eq(owner, base);
}

Test(flis_roundtrip, replacing_a_layer_mask_keeps_its_id) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 10)), 0);
	gint id = flis_layer_lmask_id(top);
	/* editing a mask replaces the buffer; the slot — and so its history —
	 * carries on, unlike clearing it */
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 250)), 0);
	cr_assert_eq(top->lmask_item_id, id);
}

Test(flis_roundtrip, legacy_mask_ids_are_renumbered_on_load) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "top");
	cr_assert_eq(flis_layer_set_lmask(top, make_lmask(4, 4, 60)), 0);
	attach_pmask(top, 0.5f);
	/* Forge what older builds wrote: ids synthesised from the parent rather
	 * than allocated.  Saving stores them verbatim, so the file is a
	 * faithful legacy file. */
	top->lmask_item_id = top->item_id + 10000;
	top->pmask_item_id = top->item_id + 20000;
	cr_assert_eq(save_flis(tmppath), 0);

	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	flis_layer_t *r_top = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_not_null(r_top->lmask);
	cr_assert_not_null(r_top->fit->mask);
	cr_assert_eq(r_top->lmask_item_id, 0, "a synthesised id is not an allocation");
	cr_assert_eq(r_top->pmask_item_id, 0);
	/* and the counter is not dragged past 20000 by a convention */
	cr_assert(com.uniq->next_item_id < 10000,
	          "next_item_id was %d", com.uniq->next_item_id);
	/* the next save allocates real ids, converting the file */
	cr_assert_eq(save_flis(tmppath), 0);
	cr_assert(r_top->lmask_item_id > 0 && r_top->lmask_item_id < 10000);
	cr_assert(r_top->pmask_item_id > 0 && r_top->pmask_item_id < 10000);
}

/* A successful save leaves exactly the document behind: the temporary file
 * the save writes through is renamed into place, not left beside it. */
Test(flis_roundtrip, save_leaves_no_temporary_file) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	cr_assert_eq(save_flis(tmppath), 0);
	gchar *part = g_strdup_printf("%s.part", tmppath);
	cr_assert(g_file_test(tmppath, G_FILE_TEST_IS_REGULAR));
	cr_assert(!g_file_test(part, G_FILE_TEST_EXISTS),
	          "the temporary save file was left behind");
	g_free(part);
}

/* A save that fails must not touch the file it was asked to replace.  The
 * failure is forced by occupying the temporary path with a directory, so the
 * new document cannot even be created; the previous save has to survive
 * byte-for-byte and still load. */
Test(flis_roundtrip, failed_save_keeps_the_previous_file) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	cr_assert_not_null(l);
	cr_assert_eq(save_flis(tmppath), 0);

	gchar *before = NULL, *after = NULL;
	gsize before_len = 0, after_len = 0;
	cr_assert(g_file_get_contents(tmppath, &before, &before_len, NULL));

	gchar *part = g_strdup_printf("%s.part", tmppath);
	cr_assert_eq(g_mkdir(part, 0700), 0);

	l->fit->fdata[0] = 0.75f;   /* a change the failed save must not land */
	cr_assert_neq(save_flis(tmppath), 0, "save_flis should have failed");

	cr_assert(g_file_get_contents(tmppath, &after, &after_len, NULL),
	          "the previous file is gone");
	cr_assert_eq(before_len, after_len);
	cr_assert_eq(memcmp(before, after, before_len), 0,
	             "the previous file was modified by a failed save");

	g_rmdir(part);
	g_free(part);
	g_free(before);
	g_free(after);

	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	flis_layer_t *reloaded = (flis_layer_t *)com.uniq->layers->data;
	cr_assert_float_eq(reloaded->fit->fdata[0], 0.25f, 1e-5);
}

/* ---------------- pixel payloads other than float layers ---------------- */

/* A 16-bit layer survives the file with its values intact.  The loader may
 * hand it back as 16-bit or promote it to float depending on preferences, so
 * the comparison is made in whichever representation came back. */
Test(flis_roundtrip, ushort_layer_pixels_round_trip) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, 4, 4, 1, DATA_USHORT), 0);
	for (int i = 0; i < 16; i++)
		f->data[i] = (WORD)(1000 + 4000 * i);
	cr_assert_not_null(flis_test_add_layer(f, "sixteen"));
	cr_assert_eq(save_flis(tmppath), 0);

	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	fits *r = ((flis_layer_t *)com.uniq->layers->data)->fit;
	cr_assert_eq(r->rx, 4);
	cr_assert_eq(r->ry, 4);
	for (int i = 0; i < 16; i++) {
		const float expect = 1000.f + 4000.f * i;
		const float got = (r->type == DATA_USHORT) ? (float)r->data[i]
		                                           : r->fdata[i] * USHRT_MAX_SINGLE;
		cr_assert_float_eq(got, expect, 0.5f, "pixel %d: got %g, expected %g",
		                   i, got, expect);
	}
}

/* Mask PIXELS round-trip, not only their ids, and the layers stored after a
 * masked layer still load their own pixels.  FLIS_META addresses every data
 * HDU by a pre-computed index, so a mask HDU that went missing or was written
 * out of step would hand the top layer the wrong HDU. */
Test(flis_roundtrip, mask_pixels_round_trip_and_later_layers_keep_their_hdu) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.1f), "base");
	flis_layer_t *mid = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.4f), "mid");
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.9f), "top");

	layermask_t *lm = make_lmask(4, 4, 0);
	for (int i = 0; i < 16; i++)
		((uint8_t *)lm->data)[i] = (uint8_t)(i * 16);
	cr_assert_eq(flis_layer_set_lmask(mid, lm), 0);
	attach_pmask(mid, 0.f);
	for (int i = 0; i < 16; i++)
		((float *)mid->fit->mask->data)[i] = i / 16.f;

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	cr_assert_eq(flis_layer_count(), 3);

	flis_layer_t *r_mid = flis_layer_get_by_name("mid");
	flis_layer_t *r_top = flis_layer_get_by_name("top");
	cr_assert_not_null(r_mid);
	cr_assert_not_null(r_top);
	cr_assert_not_null(r_mid->lmask);
	cr_assert_eq(r_mid->lmask->w, 4);
	cr_assert_eq(r_mid->lmask->h, 4);
	cr_assert_eq(r_mid->lmask->bitpix, 8);
	cr_assert_not_null(r_mid->fit->mask);
	cr_assert_eq(r_mid->fit->mask->bitpix, 32);
	for (int i = 0; i < 16; i++) {
		cr_assert_eq(((uint8_t *)r_mid->lmask->data)[i], (uint8_t)(i * 16),
		             "layer mask pixel %d", i);
		cr_assert_float_eq(((float *)r_mid->fit->mask->data)[i], i / 16.f, 1e-6,
		                   "processing mask pixel %d", i);
	}
	cr_assert_float_eq(r_mid->fit->fdata[0], 0.4f, 1e-5);
	cr_assert_float_eq(r_top->fit->fdata[0], 0.9f, 1e-5,
	                   "the layer after the masks loaded another HDU's pixels");
	cr_assert_null(r_top->lmask);
}

/* A layer mask is stored at its own depth.  8 bits is the default for new
 * masks; a deeper one must come back with the same numbers. */
Test(flis_roundtrip, a_16bit_layer_mask_keeps_its_depth_and_values) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "base");
	layermask_t *m = flis_test_make_const_lmask(4, 4, 16, 0.5);
	for (int i = 0; i < 16; i++)
		((uint16_t *)m->data)[i] = (uint16_t)(i * 4369 - (i == 15));
	cr_assert_eq(flis_layer_set_lmask(l, m), 0);
	cr_assert_eq(save_flis(tmppath), 0);

	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(tmppath), 0);
	flis_layer_t *r = (flis_layer_t *)com.uniq->layers->data;
	cr_assert_not_null(r->lmask);
	cr_assert_eq(r->lmask->bitpix, 16, "the mask has %d bits", r->lmask->bitpix);
	for (int i = 0; i < 16; i++)
		cr_assert_eq(((uint16_t *)r->lmask->data)[i], i * 4369 - (i == 15), "mask pixel %d", i);
}

/* ---- Save format: the default rule and flis_save_document ---------------
 * One rule decides what a FITS save writes by default — a FLIS when the
 * document has more than one layer or any mask, a standard FITS image
 * otherwise — and one function writes either format. */

Test(flis_roundtrip, save_default_is_standard_fits_for_one_unmasked_layer) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	cr_assert(!flis_document_has_mask());
	cr_assert(!flis_save_default_is_flis());
}

Test(flis_roundtrip, save_default_is_flis_for_two_layers) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.50f), "top");
	cr_assert(!flis_document_has_mask());
	cr_assert(flis_save_default_is_flis());
}

Test(flis_roundtrip, save_default_is_flis_for_one_layer_with_a_layer_mask) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	cr_assert_eq(flis_layer_set_lmask(l, make_lmask(8, 8, 60)), 0);
	cr_assert(flis_document_has_mask());
	cr_assert(flis_save_default_is_flis());
}

Test(flis_roundtrip, save_default_is_flis_for_one_layer_with_a_processing_mask) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	attach_pmask(l, 0.5f);
	cr_assert(flis_document_has_mask());
	cr_assert(flis_save_default_is_flis());
}

/* Saving a layered document as a standard FITS image writes a flattened
 * copy: the file is not a FLIS, and the open document keeps its layers. */
Test(flis_roundtrip, save_document_as_standard_fits_flattens_a_copy) {
	com.pref.ext = g_strdup(".fit");
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.50f), "top");
	uniq_set_active_layer(com.uniq, 0);
	com.uniq->file_is_flis = TRUE;

	cr_assert_eq(flis_save_document(tmppath, FALSE), 0);
	cr_assert(g_file_test(tmppath, G_FILE_TEST_IS_REGULAR));
	cr_assert(!is_flis_file(tmppath), "a standard FITS save wrote a FLIS");
	cr_assert_eq(flis_layer_count(), 2, "the open document lost its layers");
	cr_assert(!com.uniq->file_is_flis);
	cr_assert(com.uniq->fileexist);
	cr_assert_str_eq(com.uniq->filename, tmppath);
	g_free(com.pref.ext);
	com.pref.ext = NULL;
}

/* Saving as FLIS keeps the layers, records the file as a FLIS, and gives a
 * name without a FITS extension the preferred one — never ".flis". */
Test(flis_roundtrip, save_document_as_flis_keeps_layers_and_uses_a_fits_extension) {
	com.pref.ext = g_strdup(".fit");
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.50f), "top");
	uniq_set_active_layer(com.uniq, 0);

	gchar *stem = g_strdup(tmppath);
	gchar *dot = strrchr(stem, '.');
	cr_assert_not_null(dot);
	*dot = '\0';
	gchar *expected = g_strdup_printf("%s.fit", stem);

	cr_assert_eq(flis_save_document(stem, TRUE), 0);
	cr_assert_str_eq(com.uniq->filename, expected);
	cr_assert(is_flis_file(expected));
	cr_assert(com.uniq->file_is_flis);

	flis_free_layers(com.uniq);
	cr_assert_eq(load_flis(expected), 0);
	cr_assert_eq(flis_layer_count(), 2);
	cr_assert(com.uniq->file_is_flis, "a loaded FLIS is recorded as one");

	g_unlink(expected);
	g_free(expected);
	g_free(stem);
	g_free(com.pref.ext);
	com.pref.ext = NULL;
}

/* ---- exports write the picture, not the active layer ------------------ */

Test(flis_roundtrip, export_image_is_the_flattened_document) {
	flis_test_add_layer(flis_test_make_rgb_fits(4, 4, .2f, .4f, .6f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(2, 2, 1.f), "top");
	com.uniq->canvas_w = com.uniq->canvas_h = 4;
	uniq_set_active_layer(com.uniq, 1);
	gfit = top->fit;
	current_image_set_icc_profile(cmsCreate_sRGBProfile());
	com.uniq->color_managed = TRUE;

	fits *image = flis_export_image_new();
	cr_assert_not_null(image);
	cr_assert_neq(image, gfit);
	cr_assert_eq(image->rx, 4);
	cr_assert_eq(image->naxes[2], 3);
	cr_assert_float_eq(image->fpdata[2][0], .6f, 1e-5);
	cr_assert_not_null(fit_get_icc_profile(image), "exports convert from the document profile");
	flis_export_image_free(image);
	cr_assert_eq(flis_layer_count(), 2);
}

Test(flis_roundtrip, export_image_of_a_plain_layer_is_the_layer) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(4, 4, .2f), "only");
	com.uniq->canvas_w = com.uniq->canvas_h = 4;
	gfit = l->fit;
	fits *image = flis_export_image_new();
	cr_assert_eq(image, gfit, "no reason to turn it into a float RGB copy");
	flis_export_image_free(image);
	cr_assert_eq(gfit->fdata[0], .2f);
}

/* ---- duplicating a layer --------------------------------------------- */

/* The copy sits directly above its source under an order of its own: with two
 * layers on one order, moving them past each other does nothing and the file
 * no longer says which is on top. */
Test(flis_roundtrip, duplicates_get_an_order_of_their_own) {
	flis_layer_t *a = flis_test_add_layer(flis_test_make_mono_fits(4, 4, .1f), "a");
	flis_layer_t *b = flis_test_add_layer(flis_test_make_mono_fits(4, 4, .2f), "b");
	for (int i = 0; i < 12; i++)
		cr_assert_not_null(flis_layer_duplicate(a));
	cr_assert_eq(flis_layer_get_index(a), 0);
	cr_assert_eq(flis_layer_get_index(b), 13);
	for (GSList *l = com.uniq->layers; l->next; l = l->next)
		cr_assert_lt(((flis_layer_t *)l->data)->layer_order,
		             ((flis_layer_t *)l->next->data)->layer_order);
}

Test(flis_roundtrip, a_duplicate_keeps_its_mask_switched_off) {
	flis_layer_t *a = flis_test_add_layer(flis_test_make_mono_fits(4, 4, .1f), "a");
	cr_assert_eq(flis_layer_set_lmask(a, flis_test_make_const_lmask(4, 4, 8, 0.0)), 0);
	a->lmask_active = FALSE;
	flis_layer_t *d = flis_layer_duplicate(a);
	cr_assert_not_null(d->lmask);
	cr_assert(!d->lmask_active);
}
