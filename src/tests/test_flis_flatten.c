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

/* W3C reference formulas — duplicated from test_flis_compose so the
 * flatten tests are self-contained. */
static float ref_normal(float s, float d)    { (void)d; return s; }
static float ref_multiply(float s, float d)  { return s * d; }
static float ref_screen(float s, float d)    { return s + d - s * d; }
static float ref_darken(float s, float d)    { return fminf(s, d); }
static float ref_lighten(float s, float d)   { return fmaxf(s, d); }
static float ref_difference(float s, float d){ return fabsf(d - s); }
static float ref_exclusion(float s, float d) { return d + s - 2.f * d * s; }

/* Build a 2-layer FLIS with constant base + top, run flis_flatten_all,
 * and return the (now-1-layer) com.uniq's base layer's fits.  Caller
 * does NOT free — flis_test_cleanup_com handles it. */
static fits *do_flatten(float br, float bg, float bb,
                        float tr, float tg, float tb,
                        flis_blend_mode_t mode, float opacity) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, br, bg, bb), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, tr, tg, tb), "top");
	flis_layer_set_blend_mode(top, mode);
	flis_layer_set_opacity(top, opacity);
	int rv = flis_flatten_all();
	cr_assert_eq(rv, 0, "flis_flatten_all returned %d", rv);
	cr_assert_eq(flis_layer_count(), 1, "flatten should leave exactly 1 layer");
	return ((flis_layer_t *)com.uniq->layers->data)->fit;
}

/* Per-blend-mode flatten test: pixels match the reference formula. */
#define FLATTEN_BLEND(name, mode_enum, ref_fn)                                 \
Test(flis_flatten, mode_##name) {                                              \
	float br = 0.2f, bg = 0.4f, bb = 0.6f;                                     \
	float tr = 0.7f, tg = 0.3f, tb = 0.5f;                                     \
	fits *fit = do_flatten(br, bg, bb, tr, tg, tb, mode_enum, 1.0f);           \
	cr_assert_float_eq(fit->fpdata[0][0], ref_fn(tr, br), 1e-4);               \
	cr_assert_float_eq(fit->fpdata[1][0], ref_fn(tg, bg), 1e-4);               \
	cr_assert_float_eq(fit->fpdata[2][0], ref_fn(tb, bb), 1e-4);               \
}

FLATTEN_BLEND(normal,     FLIS_BLEND_NORMAL,     ref_normal)
FLATTEN_BLEND(multiply,   FLIS_BLEND_MULTIPLY,   ref_multiply)
FLATTEN_BLEND(screen,     FLIS_BLEND_SCREEN,     ref_screen)
FLATTEN_BLEND(darken,     FLIS_BLEND_DARKEN,     ref_darken)
FLATTEN_BLEND(lighten,    FLIS_BLEND_LIGHTEN,    ref_lighten)
FLATTEN_BLEND(difference, FLIS_BLEND_DIFFERENCE, ref_difference)
FLATTEN_BLEND(exclusion,  FLIS_BLEND_EXCLUSION,  ref_exclusion)

/* Opacity-scan flatten: result is a Porter-Duff interpolation between
 * base and full-blend at intermediate opacities. */
Test(flis_flatten, multiply_opacity_scan) {
	for (float opa = 0.f; opa <= 1.0001f; opa += 0.25f) {
		fits *fit = do_flatten(0.3f, 0.3f, 0.3f, 0.9f, 0.9f, 0.9f,
		                       FLIS_BLEND_MULTIPLY, opa);
		float blended = ref_multiply(0.9f, 0.3f);  /* = 0.27 */
		float expected = blended * opa + 0.3f * (1.f - opa);
		cr_assert_float_eq(fit->fpdata[0][0], expected, 1e-4,
		                   "opacity %g: got %g expected %g",
		                   opa, fit->fpdata[0][0], expected);
		flis_free_layers(com.uniq);
		com.uniq->next_item_id = 1;
	}
}

/* Invisible top is skipped — base preserved unchanged. */
Test(flis_flatten, invisible_layer_skipped) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.4f, 0.5f, 0.6f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.f, 1.f, 1.f), "top");
	flis_layer_set_visible(top, FALSE);
	cr_assert_eq(flis_flatten_all(), 0);
	cr_assert_eq(flis_layer_count(), 1);
	fits *fit = ((flis_layer_t *)com.uniq->layers->data)->fit;
	cr_assert_float_eq(fit->fpdata[0][0], 0.4f, 1e-5);
	cr_assert_float_eq(fit->fpdata[1][0], 0.5f, 1e-5);
	cr_assert_float_eq(fit->fpdata[2][0], 0.6f, 1e-5);
}

/* Tinted mono top in Screen mode over RGB base — exercises the
 * mono-broadcast-with-tint path through the flatten pipeline. */
Test(flis_flatten, tinted_mono_screen) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.1f, 0.1f, 0.1f), "base");
	flis_layer_t *ha = flis_test_add_layer(flis_test_make_mono_fits(2, 2, 0.5f), "Ha");
	flis_layer_set_blend_mode(ha, FLIS_BLEND_SCREEN);
	flis_layer_set_tint(ha, 1.0, 0.2, 0.1);

	cr_assert_eq(flis_flatten_all(), 0);
	fits *fit = ((flis_layer_t *)com.uniq->layers->data)->fit;
	/* effective source: (0.5*1.0, 0.5*0.2, 0.5*0.1) = (0.5, 0.1, 0.05) */
	cr_assert_float_eq(fit->fpdata[0][0], ref_screen(0.5f,  0.1f), 1e-4);
	cr_assert_float_eq(fit->fpdata[1][0], ref_screen(0.1f,  0.1f), 1e-4);
	cr_assert_float_eq(fit->fpdata[2][0], ref_screen(0.05f, 0.1f), 1e-4);
}

/* Post-flatten state: exactly one layer remains, base has NORMAL blend /
 * full opacity / visible, masks cleared.  This is the "did flatten clean
 * up correctly" sanity check. */
Test(flis_flatten, post_state_single_layer_reset) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.0f, 0.0f, 0.0f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.0f, 0.0f, 0.0f), "red");
	flis_layer_set_blend_mode(top, FLIS_BLEND_SCREEN);
	flis_layer_set_opacity(top, 0.5f);

	cr_assert_eq(flis_flatten_all(), 0);
	cr_assert_eq(flis_layer_count(), 1);

	flis_layer_t *result = (flis_layer_t *)com.uniq->layers->data;
	cr_assert_eq(result->blend_mode, FLIS_BLEND_NORMAL,
	             "post-flatten base blend mode should be NORMAL");
	cr_assert_float_eq(result->opacity, 1.0f, 1e-6,
	                   "post-flatten base opacity should be 1.0");
	cr_assert(result->visible, "post-flatten base must be visible");
	cr_assert_null(result->lmask, "post-flatten base lmask cleared");
	cr_assert(!result->fit->mask || !result->fit->mask->data,
	          "post-flatten base pmask cleared");
}

/* Merge-down between two layers: behaves identically to a 2-layer
 * flatten for the colour math, and consumes the top layer. */
Test(flis_flatten, merge_down_per_blend_mode_normal) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.2f, 0.4f, 0.6f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.7f, 0.3f, 0.5f), "top");
	flis_layer_set_blend_mode(top, FLIS_BLEND_NORMAL);

	cr_assert_eq(flis_merge_down_layer(top), 0);
	cr_assert_eq(flis_layer_count(), 1);
	fits *fit = ((flis_layer_t *)com.uniq->layers->data)->fit;
	cr_assert_float_eq(fit->fpdata[0][0], 0.7f, 1e-4);
	cr_assert_float_eq(fit->fpdata[1][0], 0.3f, 1e-4);
	cr_assert_float_eq(fit->fpdata[2][0], 0.5f, 1e-4);
}

Test(flis_flatten, merge_down_per_blend_mode_multiply) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.5f, 0.5f, 0.5f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.4f, 0.6f, 0.8f), "top");
	flis_layer_set_blend_mode(top, FLIS_BLEND_MULTIPLY);

	cr_assert_eq(flis_merge_down_layer(top), 0);
	cr_assert_eq(flis_layer_count(), 1);
	fits *fit = ((flis_layer_t *)com.uniq->layers->data)->fit;
	cr_assert_float_eq(fit->fpdata[0][0], 0.5f * 0.4f, 1e-4);
	cr_assert_float_eq(fit->fpdata[1][0], 0.5f * 0.6f, 1e-4);
	cr_assert_float_eq(fit->fpdata[2][0], 0.5f * 0.8f, 1e-4);
}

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

/* ---- merge-down must not bake the surviving layer's own params (M-F6) */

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

/* =====================================================================
 * A mono document that flattens to colour must say so.
 *
 * Action sensitivity is keyed to gfit: isrgb(gfit) gates Saturation,
 * Remove Green Noise and the colour-calibration tools, and it is
 * recomputed by the reconciler uniq_set_active_layer() fires.  That fired
 * on a change of the gfit POINTER only — but flatten and merge-down
 * install their RGB result into the surviving layer's existing fits, so a
 * document goes mono -> colour with gfit standing still.  The menu then
 * kept describing the mono image and those tools stayed greyed out on a
 * colour result.  Reported as "after composing and flattening, saturation
 * is unavailable where it should be available (also Remove Green Noise)".
 * ===================================================================== */

static int reconcile_calls;
static void count_reconcile(void) { reconcile_calls++; }

/* Install the counting stub for the duration of one op. */
#define WITH_RECONCILE_COUNTER(body) do {                                      \
	void (*saved)(void) = gui_iface.on_active_layer_changed;                   \
	gui_iface.on_active_layer_changed = count_reconcile;                       \
	reconcile_calls = 0;                                                       \
	body                                                                       \
	gui_iface.on_active_layer_changed = saved;                                 \
} while (0)

/* Mono base + tinted mono top, the LRGB-document shape. */
static void two_mono_layers(void) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.2f), "Background");
	flis_layer_t *ha = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "Ha");
	cr_assert_eq(flis_layer_set_blend_mode(ha, FLIS_BLEND_SCREEN), 0);
	cr_assert_eq(flis_layer_set_tint(ha, 1.0, 0.0, 0.0), 0);
	uniq_set_active_layer(com.uniq, 0);
	cr_assert_eq(gfit->naxis, 2, "fixture should start mono");
}

Test(flis_flatten, flatten_to_colour_reconciles_gfit_state) {
	two_mono_layers();
	WITH_RECONCILE_COUNTER({
		cr_assert_eq(flis_flatten_all(), 0);
	});
	cr_assert_eq(gfit->naxis, 3, "flatten should produce a colour image");
	cr_assert_eq(com.uniq->chans, 3);
	cr_assert(reconcile_calls > 0,
	          "mono -> colour flatten did not fire the active-layer "
	          "reconciler, so isrgb-gated actions stay greyed out");
}

Test(flis_flatten, merge_down_to_colour_reconciles_gfit_state) {
	two_mono_layers();
	flis_layer_t *top = (flis_layer_t *)g_slist_nth_data(com.uniq->layers, 1);
	WITH_RECONCILE_COUNTER({
		cr_assert_eq(flis_merge_down_layer(top), 0);
	});
	cr_assert_eq(gfit->naxis, 3, "merge down should produce a colour image");
	cr_assert_eq(com.uniq->chans, 3);
	cr_assert(reconcile_calls > 0,
	          "mono -> colour merge down did not fire the active-layer "
	          "reconciler, so isrgb-gated actions stay greyed out");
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
