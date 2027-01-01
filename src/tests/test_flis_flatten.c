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
 * test_flis_flatten — black-box tests of the flatten and merge-down
 * pipelines.  These exercise the same compositing arithmetic as
 * test_flis_compose, but through the user-visible flis_flatten_all
 * and flis_merge_down_layer entry points — so they catch bugs in the
 * flatten/merge plumbing (layer deletion, base preservation, mask
 * consumption, undo purge) on top of the kernel.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "core/gui_iface.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

TestSuite(flis_flatten, .init = flis_test_init_com, .fini = flis_test_cleanup_com);

/* Sparse layer flatten: top covers only a subrect of the canvas.  Pixels
 * inside the rect blend per mode; pixels outside are base unchanged.
 *
 * Note on coordinates: position_y is in FITS convention (origin
 * bottom-left), so the kernel maps a patch with position_y=2 + lH=2 on
 * an H=8 canvas into top-down canvas rows oy=H−py−lH=4, covering rows
 * [4, 6) — not rows [2, 4) as a naive reading would suggest. */
Test(flis_flatten, sparse_layer_outside_extent_preserved) {
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 0.1f, 0.1f, 0.1f), "canvas");
	flis_layer_t *patch = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.0f, 1.0f, 1.0f), "patch");
	patch->position_x = 2;
	patch->position_y = 2;   /* maps to top-down rows [4, 6) */
	flis_layer_set_blend_mode(patch, FLIS_BLEND_NORMAL);

	cr_assert_eq(flis_flatten_all(), 0);
	fits *fit = ((flis_layer_t *)com.uniq->layers->data)->fit;

	/* Row 0 col 0: outside patch — base */
	cr_assert_float_eq(fit->fpdata[0][0 * 8 + 0], 0.1f, 1e-5);
	/* Row 4 col 2: inside patch — fully replaced with top */
	cr_assert_float_eq(fit->fpdata[0][4 * 8 + 2], 1.0f, 1e-5);
	cr_assert_float_eq(fit->fpdata[0][5 * 8 + 3], 1.0f, 1e-5);
	/* Row 7 col 7: outside — base */
	cr_assert_float_eq(fit->fpdata[0][7 * 8 + 7], 0.1f, 1e-5);
	/* Row 3 col 3: just outside patch in y — base */
	cr_assert_float_eq(fit->fpdata[0][3 * 8 + 3], 0.1f, 1e-5);
}

/* ---- merge-down must not bake the surviving layer's own params */

Test(flis_flatten, merge_down_bottom_params_not_baked) {
	flis_layer_t *bottom = flis_test_add_layer(
	    flis_test_make_rgb_fits(2, 2, 0.5f, 0.5f, 0.5f), "bottom");
	cr_assert_eq(flis_layer_set_blend_mode(bottom, FLIS_BLEND_MULTIPLY), 0);
	cr_assert_eq(flis_layer_set_opacity(bottom, 0.5f), 0);
	flis_layer_t *top = flis_test_add_layer(
	    flis_test_make_rgb_fits(2, 2, 1.0f, 1.0f, 1.0f), "top");
	cr_assert_eq(flis_layer_set_opacity(top, 0.5f), 0);

	cr_assert_eq(flis_merge_down_layer(top), 0);
	cr_assert_eq(flis_layer_count(), 1);
	flis_layer_t *merged = (flis_layer_t *)com.uniq->layers->data;

	/* Bottom painted RAW (its MULTIPLY/0.5 are retained, not baked);
	 * top blends NORMAL at 0.5 over it: 0.5 + (1.0-0.5)*0.5 = 0.75.
	 * The old path composited the bottom with its own mode/opacity
	 * against the background first (MULTIPLY vs black → black). */
	cr_assert_float_eq(merged->fit->fpdata[0][0], 0.75f, 1e-4,
	                   "merge must paint the surviving layer raw");
	cr_assert_eq(merged->blend_mode, FLIS_BLEND_MULTIPLY,
	             "surviving layer retains its blend mode");
	cr_assert_float_eq(merged->opacity, 0.5f, 1e-5,
	                   "surviving layer retains its opacity");
	cr_assert_eq(merged->position_x, 0);
	cr_assert_eq(merged->position_y, 0);
	cr_assert(!merged->has_tint, "tint is baked into the merged RGB pixels");
}

/* ---- merge-down must not destroy what it does not render ------------- */

Test(flis_flatten, merge_down_refuses_hidden_and_locked_layers) {
	flis_layer_t *bottom = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .2f, .2f, .2f), "bottom");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .7f, .7f, .7f), "top");
	bottom->visible = FALSE;
	cr_assert_neq(flis_merge_down_layer(top), 0);
	bottom->visible = TRUE;
	top->visible = FALSE;
	cr_assert_neq(flis_merge_down_layer(top), 0);
	top->visible = TRUE;
	bottom->locked = TRUE;
	cr_assert_neq(flis_merge_down_layer(top), 0);
	bottom->locked = FALSE;
	cr_assert_eq(flis_layer_count(), 2);
	cr_assert_float_eq(bottom->fit->fpdata[0][0], .2f, 1e-6);
	cr_assert_eq(flis_merge_down_layer(top), 0);
}

/* The bottom layer loses its mask, so what the mask hid must be gone too. */
Test(flis_flatten, merge_down_applies_the_bottom_mask) {
	flis_layer_t *bottom = flis_test_add_layer(flis_test_make_rgb_fits(4, 1, .8f, .8f, .8f), "bottom");
	fits *patch = flis_test_make_rgb_fits(1, 1, .3f, .3f, .3f);
	flis_layer_t *top = flis_test_add_layer(patch, "top");
	com.uniq->canvas_w = 4;
	com.uniq->canvas_h = 1;
	layermask_t *lm = flis_test_make_const_lmask(4, 1, 8, 1.0);
	((uint8_t *)lm->data)[0] = ((uint8_t *)lm->data)[1] = 0;
	cr_assert_eq(flis_layer_set_lmask(bottom, lm), 0);
	bottom->lmask_active = TRUE;
	cr_assert_eq(flis_merge_down_layer(top), 0);
	const float *px = ((flis_layer_t *)com.uniq->layers->data)->fit->fpdata[0];
	cr_assert_float_eq(px[0], .3f, 1e-5, "the top layer is not masked");
	cr_assert_float_eq(px[1], 0.f, 1e-6, "hidden pixels stay hidden");
	cr_assert_float_eq(px[2], .8f, 1e-5);
}

/* The group's opacity is in the flattened pixels; applying it again would
 * change the picture. */
Test(flis_flatten, flatten_leaves_the_base_ungrouped) {
	flis_layer_t *a = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .8f, .8f, .8f), "a");
	flis_layer_t *b = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .6f, .6f, .6f), "b");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	g->opacity = 0.5f;
	a->group_id = b->group_id = g->item_id;
	fits *before = flis_render_layers(com.uniq->layers);
	cr_assert_eq(flis_flatten_all(), 0);
	fits *after = flis_render_layers(com.uniq->layers);
	cr_assert_float_eq(after->fpdata[0][0], before->fpdata[0][0], 1e-5);
	clearfits(before); free(before);
	clearfits(after); free(after);
}

/* The merged layer takes over the opacity of the group, which is gone */
Test(flis_flatten, a_merged_group_keeps_its_opacity) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .2f, .2f, .2f), "base");
	flis_layer_t *a = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .8f, .8f, .8f), "a");
	flis_layer_t *b = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .6f, .6f, .6f), "b");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	g->opacity = 0.5f;
	a->group_id = b->group_id = g->item_id;
	fits *before = flis_render_layers(com.uniq->layers);
	cr_assert_float_eq(before->fpdata[0][0], .4f, 1e-5);
	cr_assert_eq(flis_merge_group(g), 0);
	cr_assert_eq(flis_layer_count(), 2);
	fits *after = flis_render_layers(com.uniq->layers);
	cr_assert_float_eq(after->fpdata[0][0], .4f, 1e-5);
	clearfits(before); free(before);
	clearfits(after); free(after);
}

/* Merges @g, which is above one other layer.  The picture has to stay as it is, and nobody is told otherwise */
static const flis_layer_t *merge_group_and_compare(flis_group_t *g) {
	fits *before = flis_render_layers(com.uniq->layers);
	cr_expect(!flis_group_merge_changes_picture(g), "a change of the picture is announced");
	cr_assert_eq(flis_merge_group(g), 0);
	cr_assert_eq(flis_layer_count(), 2);
	cr_assert_null(com.uniq->groups);
	fits *after = flis_render_layers(com.uniq->layers);
	for (size_t i = 0; i < 3 * before->rx * before->ry; i++)
		cr_expect_float_eq(after->fdata[i], before->fdata[i], 1e-5, "value %zu: %g, not %g", i, after->fdata[i], before->fdata[i]);
	clearfits(before); free(before);
	clearfits(after); free(after);
	return com.uniq->layers->next->data;
}

static flis_layer_t *add_member(fits *f, const char *name, flis_group_t *g, flis_blend_mode_t mode) {
	flis_layer_t *l = flis_test_add_layer(f, name);
	l->blend_mode = mode;
	l->group_id = g->item_id;
	return l;
}

/* Tinted channels that are combined with Screen, and the group gives its colour to a luminance */
Test(flis_flatten, a_merged_group_keeps_its_mode_and_name) {
	flis_test_add_layer(flis_test_make_rgb_fits(4, 2, .5f, .5f, .5f), "L");
	flis_group_t *g = flis_group_add("RGB");
	g->blend_mode = FLIS_BLEND_CHROMA;
	static const char *names[] = { "R", "G", "B" };
	for (int c = 0; c < 3; c++) {
		fits *f = flis_test_make_mono_fits(4, 2, .2f + .2f * c);
		f->fdata[c] = 0.f;	/* the edge of a registered channel */
		flis_layer_set_tint(add_member(f, names[c], g, FLIS_BLEND_SCREEN), c == 0, c == 1, c == 2);
	}
	const flis_layer_t *l = merge_group_and_compare(g);
	cr_expect_eq(l->blend_mode, FLIS_BLEND_CHROMA, "the mode is %d", l->blend_mode);
	cr_expect_str_eq(l->layer_name, "RGB");
}

/* Also if the group is Normal and its lowest layer is not */
Test(flis_flatten, a_merged_normal_group_is_normal) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .5f, .5f, .5f), "base");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	add_member(flis_test_make_rgb_fits(2, 2, .2f, .3f, .4f), "a", g, FLIS_BLEND_MULTIPLY);
	add_member(flis_test_make_rgb_fits(2, 2, .6f, .5f, .4f), "b", g, FLIS_BLEND_SCREEN);
	cr_expect_eq(merge_group_and_compare(g)->blend_mode, FLIS_BLEND_NORMAL);
}

/* Each member is blended with what is below it, so the order of the merges matters */
Test(flis_flatten, a_merged_group_with_several_modes) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .5f, .5f, .5f), "base");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_SCREEN;
	add_member(flis_test_make_rgb_fits(2, 2, .8f, .7f, .6f), "a", g, FLIS_BLEND_NORMAL);
	add_member(flis_test_make_rgb_fits(2, 2, .5f, .4f, .3f), "b", g, FLIS_BLEND_MULTIPLY)->opacity = .5f;
	add_member(flis_test_make_rgb_fits(2, 2, .1f, .9f, .2f), "c", g, FLIS_BLEND_NORMAL)->opacity = .25f;
	cr_expect_eq(merge_group_and_compare(g)->blend_mode, FLIS_BLEND_SCREEN);
}

/* Pass Through is no mode of a layer: then the lowest member has the say */
Test(flis_flatten, a_merged_pass_through_group_keeps_the_mode_of_its_lowest_layer) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, .5f, .5f, .5f), "base");
	flis_group_t *g = flis_group_add("g");
	add_member(flis_test_make_rgb_fits(2, 2, .2f, .3f, .4f), "a", g, FLIS_BLEND_SCREEN);
	add_member(flis_test_make_rgb_fits(2, 2, .6f, .5f, .4f), "b", g, FLIS_BLEND_SCREEN);
	cr_assert_eq(flis_merge_group(g), 0);
	const flis_layer_t *l = com.uniq->layers->next->data;
	cr_expect_eq(l->blend_mode, FLIS_BLEND_SCREEN);
	cr_expect_str_eq(l->layer_name, "g");
}

/* ---- one layer alone ---- */

/* Its properties are in the pixels then */
Test(flis_flatten, flatten_of_one_layer_with_a_tint_and_an_opacity) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.6f), "only");
	flis_layer_set_tint(l, 1.0, 0.5, 0.25);
	flis_layer_set_opacity(l, 0.5f);
	cr_assert_eq(flis_flatten_all(), 0);
	l = com.uniq->layers->data;
	cr_assert_eq(l->fit->naxes[2], 3);
	cr_expect_float_eq(l->opacity, 1.f, 1e-6);
	const float wanted[3] = { 0.3f, 0.15f, 0.075f };	/* half of it over a black canvas */
	for (int c = 0; c < 3; c++)
		cr_expect_float_eq(l->fit->fpdata[c][9], wanted[c], 1e-5, "channel %d is %g", c, l->fit->fpdata[c][9]);
}

/* A match gives an offset to pixels with data only, and leaves none of these without */
Test(flis_flatten, an_offset_leaves_pixels_without_data) {
	fits *f = flis_test_make_mono_fits(8, 8, 0.5f);
	f->fdata[0] = 0.f;
	f->fdata[1] = 0.05f;
	flis_affine_layer_pixels(f, 1.0, -0.1);
	cr_expect_eq(f->fdata[0], 0.f);
	cr_expect(f->fdata[1] > 0.f && f->fdata[1] < 1e-6f, "a dark pixel is %g", f->fdata[1]);
	cr_expect_float_eq(f->fdata[2], 0.4f, 1e-6);
	flis_affine_layer_pixels(f, 1.0, 0.1);
	cr_expect_eq(f->fdata[0], 0.f, "the pixel without data is %g", f->fdata[0]);
	clearfits(f);
	free(f);
}

/* Where the lower layer has no data, a half transparent upper one is mixed with the background.  The merged layer is not transparent and
 * cannot show that: either the picture stays, or the user is told before */
Test(flis_flatten, merge_down_says_if_the_picture_changes) {
	for (int holes = 0; holes < 2; holes++) {
		flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.8f, 0.8f, 0.8f), "background");
		fits *f = flis_test_make_rgb_fits(2, 2, 0.2f, 0.2f, 0.2f);
		for (int c = 0; c < 3 && holes; c++)
			f->fpdata[c][1] = 0.f;
		flis_test_add_layer(f, "middle");
		flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.6f, 0.6f, 0.6f), "top");
		cr_assert_eq(flis_layer_set_opacity(top, 0.5f), 0);
		fits *before = flis_render_layers(com.uniq->layers);
		const gboolean told = flis_merge_changes_picture(top);
		cr_assert_eq(flis_merge_down_layer(top), 0);
		fits *after = flis_render_layers(com.uniq->layers);
		float d = 0.f;
		for (int i = 0; i < 12; i++)
			d = fmaxf(d, fabsf(before->fdata[i] - after->fdata[i]));
		cr_expect(told || d < 1e-5f, "%s: the picture changes by %g and nothing says so", holes ? "with holes" : "without holes", d);
		clearfits(before); free(before);
		clearfits(after); free(after);
		flis_test_cleanup_com();
		flis_test_init_com();
	}
}
