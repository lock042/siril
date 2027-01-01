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
 * test_flis_compose — white-box tests of the compositing kernel
 * (flis_render_layers).  For each blend mode, feed two
 * constant-colour layers and compare the output to a W3C reference
 * formula evaluated at the test colours.  This is the canonical
 * correctness oracle for the FLIS compositing arithmetic; the
 * flatten / merge-down tests exercise the same arithmetic through
 * the user-visible pipelines, and the display test exercises
 * it through the GPU snapshot path — all three must agree.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "tests/flis_test_helpers.h"
#include "tests/w3c_blend.h"

cominfo com;
fits *gfit;

TestSuite(flis_compose, .init = flis_test_init_com, .fini = flis_test_cleanup_com);

/* W3C compositing reference formulas (Compositing and Blending Level 1,
 * <https://www.w3.org/TR/compositing-1/>).  Inputs are linear-light [0,1]. */
static float ref_normal(float s, float d)     { (void)d; return s; }
static float ref_multiply(float s, float d)   { return s * d; }
static float ref_screen(float s, float d)     { return s + d - s * d; }
static float ref_overlay(float s, float d)    {
	return (d <= 0.5f) ? 2.f * s * d : 1.f - 2.f * (1.f - s) * (1.f - d);
}
static float ref_darken(float s, float d)     { return fminf(s, d); }
static float ref_lighten(float s, float d)    { return fmaxf(s, d); }
static float ref_hard_light(float s, float d) {
	return (s <= 0.5f) ? 2.f * s * d : 1.f - 2.f * (1.f - s) * (1.f - d);
}
static float ref_soft_light(float s, float d) {
	float D = (d <= 0.25f) ? ((16.f * d - 12.f) * d + 4.f) * d : sqrtf(d);
	return (s <= 0.5f) ? d - (1.f - 2.f * s) * d * (1.f - d)
	                   : d + (2.f * s - 1.f) * (D - d);
}
static float ref_difference(float s, float d) { return fabsf(d - s); }
static float ref_exclusion(float s, float d)  { return d + s - 2.f * d * s; }

/* Helper: build a constant-colour FLIS with two layers and a chosen blend
 * mode + opacity on top, run the kernel, return the float RGB output.
 * Caller frees the returned fits.  Base and top are RGB (so per-channel
 * blend modes apply uniformly). */
static fits *run_compose_two(float br, float bg, float bb,
                             float tr, float tg, float tb,
                             flis_blend_mode_t mode, float opacity) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, br, bg, bb), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, tr, tg, tb), "top");
	flis_layer_set_blend_mode(top, mode);
	flis_layer_set_opacity(top, opacity);
	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *result = flis_render_layers(sorted);
	g_slist_free(sorted);
	return result;
}

/* ---- non-separable modes -------------------------------------------------
 * HUE / SATURATION / COLOR / LUMINOSITY are the W3C modes, as FLIS.rst says and
 * as GSK draws them on the screen: luminosity 0.3 R + 0.59 G + 0.11 B, ClipColor,
 * SetLum and SetSat (w3c_blend.h).  First with results worked out by hand, so
 * that the reference is tested too. */
static const float NS_BASE[3] = { 0.20f, 0.40f, 0.60f };
static const float NS_TOP[3]  = { 0.70f, 0.30f, 0.50f };

static void check_colours(flis_blend_mode_t mode, const float base[3], const float top[3], const float expect[3]) {
	float ref[3];
	w3c_blend(mode, 1., top, base, ref);
	fits *out = run_compose_two(base[0], base[1], base[2], top[0], top[1], top[2], mode, 1.0f);
	cr_assert_not_null(out, "compose returned NULL");
	for (int c = 0; c < 3; c++) {
		cr_assert_float_eq(ref[c], expect[c], 1e-4, "the reference itself: channel %d is %g, expected %g", c, ref[c], expect[c]);
		cr_assert_float_eq(out->fpdata[c][0], expect[c], 1e-4,
		                   "mode %d, channel %d: got %g, expected %g", (int)mode,
		                   c, out->fpdata[c][0], expect[c]);
	}
	clearfits(out); free(out);
	flis_free_layers(com.uniq);
}
#define C3(r, g, b) (const float[3]){ r, g, b }

/* luminosity 0.362 below, 0.502 above; saturation 0.4 and 0.6 */
#define BELOW C3(0.2f, 0.4f, 0.6f)
#define ABOVE C3(0.9f, 0.3f, 0.5f)
Test(flis_compose, blend_hue)        { check_colours(FLIS_BLEND_HUE,        BELOW, ABOVE, C3(0.627333f, 0.227333f, 0.360667f)); }
Test(flis_compose, blend_saturation) { check_colours(FLIS_BLEND_SATURATION, BELOW, ABOVE, C3(0.119f, 0.419f, 0.719f)); }
Test(flis_compose, blend_color)      { check_colours(FLIS_BLEND_COLOR,      BELOW, ABOVE, C3(0.76f, 0.16f, 0.36f)); }
Test(flis_compose, blend_luminosity) { check_colours(FLIS_BLEND_LUMINOSITY, BELOW, ABOVE, C3(0.34f, 0.54f, 0.74f)); }

/* ClipColor: above 1 and below 0 the colour moves towards its luminosity */
Test(flis_compose, blend_luminosity_clips_above_one) {
	check_colours(FLIS_BLEND_LUMINOSITY, C3(0.1f, 0.2f, 0.95f), C3(0.9f, 0.9f, 0.9f), C3(0.878136f, 0.892473f, 1.f));
}
Test(flis_compose, blend_luminosity_clips_below_zero) {
	check_colours(FLIS_BLEND_LUMINOSITY, C3(0.9f, 0.2f, 0.1f), C3(0.1f, 0.1f, 0.1f), C3(0.267559f, 0.033445f, 0.f));
}

/* Grey has neither hue nor saturation.  Under a saturation layer it stays grey
 * whatever the colour above is; in HSL it became red. */
Test(flis_compose, saturation_of_a_colour_over_grey_stays_grey) {
	const float grey[] = { 0.f, 0.25f, 0.5f, 0.8f, 1.f };
	for (int i = 0; i < G_N_ELEMENTS(grey); i++) {
		const float *g = C3(grey[i], grey[i], grey[i]);
		check_colours(FLIS_BLEND_SATURATION, g, C3(0.f, 0.f, 1.f), g);
		check_colours(FLIS_BLEND_SATURATION, g, C3(0.9f, 0.3f, 0.5f), g);
		check_colours(FLIS_BLEND_HUE, g, C3(0.f, 0.f, 1.f), g);
	}
}

/* CHROMA (LRGB): the top layer's colour scaled to the base's BT.709 luma. */
Test(flis_compose, blend_chroma_takes_colour_from_top_and_luma_from_base) {
	const float w[3] = { 0.2126f, 0.7152f, 0.0722f };
	float lb = 0.f, lt = 0.f;
	for (int c = 0; c < 3; c++) { lb += w[c] * NS_BASE[c]; lt += w[c] * NS_TOP[c]; }

	fits *out = run_compose_two(NS_BASE[0], NS_BASE[1], NS_BASE[2],
	                            NS_TOP[0], NS_TOP[1], NS_TOP[2],
	                            FLIS_BLEND_CHROMA, 1.0f);
	cr_assert_not_null(out);
	float lo = 0.f;
	for (int c = 0; c < 3; c++) {
		const float expect = NS_TOP[c] * lb / lt;
		cr_assert_float_eq(out->fpdata[c][0], expect, 1e-4,
		                   "channel %d: got %g, expected %g",
		                   c, out->fpdata[c][0], expect);
		lo += w[c] * out->fpdata[c][0];
	}
	cr_assert_float_eq(lo, lb, 1e-4, "the base's luma was not preserved");
	clearfits(out); free(out);
}

/* ---- the same modes over a whole image -----------------------------------
 * The kernel works on several pixels at a time, picks between the branches of
 * each formula without branching and handles the end of a row separately, so
 * one colour in a 2x2 image says little.  Here every pixel has other colours,
 * among them the values where the formulas switch branch or divide by 0. */
#define VW 77
#define VH 9

static float varied(int i, int salt) {
	static const float special[] = { 0.f, 1.f, 0.5f, 0.25f, 1e-7f, 0.75f };
	const unsigned v = (unsigned)(i * 7919 + salt * 104729) * 2654435761u;
	const unsigned pick = (v >> 8) % 24;
	return pick < G_N_ELEMENTS(special) ? special[pick] : (float)(v >> 16) / 65535.f;
}

static fits *varied_fits(int salt) {
	fits *f = flis_test_make_rgb_fits(VW, VH, 0.f, 0.f, 0.f);
	for (int i = 0; i < VW * VH; i++) {
		for (int c = 0; c < 3; c++)
			f->fpdata[c][i] = varied(i, salt + c);
		if (i % 19 == 0)      /* no data */
			f->fpdata[0][i] = f->fpdata[1][i] = f->fpdata[2][i] = 0.f;
		else if (i % 23 == 0) /* grey: no hue */
			f->fpdata[1][i] = f->fpdata[2][i] = f->fpdata[0][i];
	}
	return f;
}

static float ref_c01(float v) { return v > 0.f ? (v < 1.f ? v : 1.f) : 0.f; }
static float ref_dodge_pure(float s, float d) { return s >= 1.f ? 1.f : fminf(d / (1.f - s), 1.f); }
static float ref_burn_pure(float s, float d)  { return s <= 0.f ? 0.f : 1.f - fminf((1.f - d) / s, 1.f); }

static void ref_pixel(flis_blend_mode_t mode, float a, const float s[3],
                      const float d[3], float o[3]) {
	static const float w[3] = { 0.2126f, 0.7152f, 0.0722f };
	float (*fn)(float, float) = NULL;
	switch (mode) {
		case FLIS_BLEND_NORMAL:      fn = ref_normal; break;
		case FLIS_BLEND_MULTIPLY:    fn = ref_multiply; break;
		case FLIS_BLEND_SCREEN:      fn = ref_screen; break;
		case FLIS_BLEND_OVERLAY:     fn = ref_overlay; break;
		case FLIS_BLEND_SOFT_LIGHT:  fn = ref_soft_light; break;
		case FLIS_BLEND_HARD_LIGHT:  fn = ref_hard_light; break;
		case FLIS_BLEND_COLOR_DODGE: fn = ref_dodge_pure; break;
		case FLIS_BLEND_COLOR_BURN:  fn = ref_burn_pure; break;
		case FLIS_BLEND_DARKEN:      fn = ref_darken; break;
		case FLIS_BLEND_LIGHTEN:     fn = ref_lighten; break;
		case FLIS_BLEND_DIFFERENCE:  fn = ref_difference; break;
		case FLIS_BLEND_EXCLUSION:   fn = ref_exclusion; break;
		default: break;
	}
	if (fn) {
		for (int c = 0; c < 3; c++)
			o[c] = ref_c01(fn(s[c], d[c]) * a + d[c] * (1.f - a));
		return;
	}
	const float ls = w[0] * s[0] + w[1] * s[1] + w[2] * s[2];
	const float ld = w[0] * d[0] + w[1] * d[1] + w[2] * d[2];
	if (mode == FLIS_BLEND_CHROMA) {
		for (int c = 0; c < 3; c++) {
			const float b = ls < 1e-6f ? d[c] : ref_c01(s[c] * ld / ls);
			o[c] = ref_c01(b * a + d[c] * (1.f - a));
		}
		return;
	}
	w3c_blend(mode, a, s, d, o);
}

static void check_whole_image(flis_blend_mode_t mode, float opacity, gboolean masked) {
	fits *base = varied_fits(1), *top = varied_fits(11);
	flis_test_add_layer(base, "base");
	flis_layer_t *lay = flis_test_add_layer(top, "top");
	flis_layer_set_blend_mode(lay, mode);
	flis_layer_set_opacity(lay, opacity);
	if (masked) {
		lay->lmask = flis_test_make_const_lmask(VW, VH, 32, 0.);
		for (int i = 0; i < VW * VH; i++)
			((float *)lay->lmask->data)[i] = varied(i, 31);
		lay->lmask_active = TRUE;
	}
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	for (int i = 0; i < VW * VH; i++) {
		float s[3], d[3], o[3];
		for (int c = 0; c < 3; c++) {
			s[c] = top->fpdata[c][i];
			d[c] = base->fpdata[c][i];
		}
		if (w3c_non_separable(mode) && (w3c_unstable(s) || w3c_unstable(d)))
			continue;
		float a = s[0] + s[1] + s[2] > 0.f ? opacity : 0.f;
		if (masked)
			a *= varied(i, 31);
		ref_pixel(mode, a, s, d, o);
		for (int c = 0; c < 3; c++)
			cr_assert_float_eq(out->fpdata[c][i], o[c], 2e-4,
			                   "mode %d opacity %g mask %d pixel %d channel %d "
			                   "(%g,%g,%g over %g,%g,%g): got %g, expected %g",
			                   (int)mode, opacity, masked, i, c, s[0], s[1], s[2],
			                   d[0], d[1], d[2], out->fpdata[c][i], o[c]);
	}
	clearfits(out); free(out);
	flis_free_layers(com.uniq);
}

static void check_modes(gboolean non_separable) {
	for (int mode = FLIS_BLEND_NORMAL; mode <= FLIS_BLEND_CHROMA; mode <<= 1) {
		if (w3c_non_separable(mode) != non_separable)
			continue;
		check_whole_image(mode, 1.f, FALSE);
		check_whole_image(mode, 0.6f, FALSE);
		check_whole_image(mode, 0.8f, TRUE);
	}
}
Test(flis_compose, separable_modes_and_chroma_over_a_whole_image) { check_modes(FALSE); }
Test(flis_compose, non_separable_modes_over_a_whole_image) { check_modes(TRUE); }

/* A stretch can leave values outside of [0,1], and a division a NaN: neither
 * may reach the screen or a flattened file as something else than a colour. */
Test(flis_compose, no_mode_lets_a_wild_value_through) {
	for (int mode = FLIS_BLEND_NORMAL; mode <= FLIS_BLEND_CHROMA; mode <<= 1) {
		fits *base = varied_fits(1), *top = varied_fits(11);
		for (int i = 0; i < VW * VH; i++) {
			base->fpdata[i % 3][i] = i % 5 ? 3.f * varied(i, 41) - 1.f : base->fpdata[i % 3][i];
			top->fpdata[(i + 1) % 3][i] = i % 7 ? 3.f * varied(i, 42) - 1.f : NAN;
		}
		flis_test_add_layer(base, "base");
		flis_layer_set_blend_mode(flis_test_add_layer(top, "top"), mode);
		fits *out = flis_render_layers(com.uniq->layers);
		cr_assert_not_null(out);
		for (int i = 0; i < 3 * VW * VH; i++)
			cr_assert(out->fdata[i] >= 0.f && out->fdata[i] <= 1.f,
			          "mode %d value %d: %g", mode, i, out->fdata[i]);
		clearfits(out); free(out);
		flis_free_layers(com.uniq);
	}
}

/* A NaN in one pixel of a layer changes no other pixel, wherever it is in the
 * row: the kernel works on several at a time. */
static void check_nan(gboolean non_separable) {
	for (int mode = FLIS_BLEND_NORMAL; mode <= FLIS_BLEND_CHROMA; mode <<= 1) {
		if (w3c_non_separable(mode) != non_separable)
			continue;
		fits *base = varied_fits(1), *top = varied_fits(11);
		for (int i = 5; i < VW * VH; i += 29)
			top->fpdata[i % 3][i] = NAN;
		flis_test_add_layer(base, "base");
		flis_layer_set_blend_mode(flis_test_add_layer(top, "top"), mode);
		fits *out = flis_render_layers(com.uniq->layers);
		cr_assert_not_null(out);
		for (int i = 0; i < VW * VH; i++) {
			float s[3], d[3], o[3];
			for (int c = 0; c < 3; c++) {
				s[c] = top->fpdata[c][i];
				d[c] = base->fpdata[c][i];
				cr_assert(out->fpdata[c][i] >= 0.f && out->fpdata[c][i] <= 1.f, "mode %d pixel %d: %g", mode, i, out->fpdata[c][i]);
			}
			if (i % 29 == 5 || (w3c_non_separable(mode) && (w3c_unstable(s) || w3c_unstable(d))))
				continue;
			ref_pixel(mode, s[0] + s[1] + s[2] > 0.f ? 1.f : 0.f, s, d, o);
			for (int c = 0; c < 3; c++)
				cr_assert_float_eq(out->fpdata[c][i], o[c], 2e-4, "mode %d pixel %d channel %d: got %g, expected %g", mode, i, c, out->fpdata[c][i], o[c]);
		}
		clearfits(out); free(out);
		flis_free_layers(com.uniq);
	}
}

Test(flis_compose, a_nan_stays_where_it_is_separable_modes_and_chroma) { check_nan(FALSE); }
Test(flis_compose, a_nan_stays_where_it_is_non_separable_modes) { check_nan(TRUE); }

/* A grey layer with a tint is a coloured one, also in the modes that need all
 * three channels. */
Test(flis_compose, tint_with_the_non_separable_modes) {
	const flis_blend_mode_t modes[] = { FLIS_BLEND_HUE, FLIS_BLEND_SATURATION, FLIS_BLEND_COLOR, FLIS_BLEND_LUMINOSITY };
	for (int m = 0; m < 4; m++) {
		flis_test_add_layer(flis_test_make_rgb_fits(3, 3, 0.2f, 0.4f, 0.6f), "base");
		flis_layer_t *top = flis_test_add_layer(flis_test_make_mono_fits(3, 3, 0.8f), "Ha");
		flis_layer_set_blend_mode(top, modes[m]);
		flis_layer_set_opacity(top, 0.7f);
		flis_layer_set_tint(top, 1.0, 0.25, 0.5);
		fits *out = flis_render_layers(com.uniq->layers);
		cr_assert_not_null(out);
		float o[3];
		w3c_blend(modes[m], 0.7, C3(0.8f, 0.2f, 0.4f), C3(0.2f, 0.4f, 0.6f), o);
		for (int c = 0; c < 3; c++)
			cr_assert_float_eq(out->fpdata[c][4], o[c], 1e-4, "mode %d channel %d: got %g, expected %g", (int)modes[m], c, out->fpdata[c][4], o[c]);
		clearfits(out); free(out);
		flis_free_layers(com.uniq);
	}
}

/* Opacity test: at opacity=0 the composite equals the base; at opacity=1
 * it equals the per-mode blend formula; intermediate values are a linear
 * Porter-Duff interpolation between the two. */
Test(flis_compose, opacity_interpolates_blend_with_base) {
	float br = 0.3f, bg = 0.3f, bb = 0.3f;
	float tr = 0.9f, tg = 0.9f, tb = 0.9f;

	for (float opa = 0.f; opa <= 1.0001f; opa += 0.25f) {
		fits *out = run_compose_two(br, bg, bb, tr, tg, tb, FLIS_BLEND_MULTIPLY, opa);
		cr_assert_not_null(out);
		float blended = ref_multiply(tr, br);  /* same per channel: 0.27 */
		float expected = blended * opa + br * (1.f - opa);
		cr_assert_float_eq(out->fpdata[0][0], expected, 1e-4,
		                   "opacity=%g: got %g, expected %g",
		                   opa, out->fpdata[0][0], expected);
		clearfits(out); free(out);
		flis_free_layers(com.uniq);
	}
}

/* Invisible top layer should be skipped entirely, regardless of blend mode. */
Test(flis_compose, invisible_top_layer_skipped) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.4f, 0.4f, 0.4f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.f, 0.f, 0.f), "top");
	flis_layer_set_visible(top, FALSE);

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);
	cr_assert_float_eq(out->fpdata[0][0], 0.4f, 1e-5);
	cr_assert_float_eq(out->fpdata[1][0], 0.4f, 1e-5);
	cr_assert_float_eq(out->fpdata[2][0], 0.4f, 1e-5);
	clearfits(out); free(out);
}

/* Mono layer with no tint: pixel value broadcasts uniformly to all three
 * RGB channels (the default). */
Test(flis_compose, mono_top_no_tint_broadcasts_to_rgb) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.1f, 0.2f, 0.3f), "base");
	flis_layer_t *mono = flis_test_add_layer(flis_test_make_mono_fits(2, 2, 0.5f), "mono");
	flis_layer_set_blend_mode(mono, FLIS_BLEND_SCREEN);

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);

	/* screen(0.5, base[c]) per channel — same source 0.5 broadcast everywhere. */
	cr_assert_float_eq(out->fpdata[0][0], ref_screen(0.5f, 0.1f), 1e-4);
	cr_assert_float_eq(out->fpdata[1][0], ref_screen(0.5f, 0.2f), 1e-4);
	cr_assert_float_eq(out->fpdata[2][0], ref_screen(0.5f, 0.3f), 1e-4);
	clearfits(out); free(out);
}

/* Mono with LAYER_COLOR tint: pixel value is multiplied by the tint vector
 * before blending.  Ha red tint (1.0, 0.2, 0.1) on a mono
 * value of 0.5 produces RGB (0.5, 0.1, 0.05) as the effective source. */
Test(flis_compose, mono_top_with_layer_color_tint) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.0f, 0.0f, 0.0f), "base");
	flis_layer_t *ha = flis_test_add_layer(flis_test_make_mono_fits(2, 2, 0.5f), "Ha");
	flis_layer_set_blend_mode(ha, FLIS_BLEND_NORMAL);
	flis_layer_set_tint(ha, 1.0, 0.2, 0.1);

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);

	cr_assert_float_eq(out->fpdata[0][0], 0.5f, 1e-5);
	cr_assert_float_eq(out->fpdata[1][0], 0.1f, 1e-5);
	cr_assert_float_eq(out->fpdata[2][0], 0.05f, 1e-5);
	clearfits(out); free(out);
}

/* ---- NORMAL-group sub-composite semantics --------- */

/* The bottom member of an isolated (NORMAL) group has no blend target
 * inside the group buffer, so its blend mode is rightly ignored — but
 * its opacity must still apply.  The old base-copy path dropped it. */
Test(flis_compose, group_bottom_member_opacity_applies) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.2f, 0.2f, 0.2f), "base");
	flis_layer_t *m = flis_test_add_layer(
	    flis_test_make_rgb_fits(2, 2, 1.0f, 1.0f, 1.0f), "member");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	m->group_id = g->item_id;
	cr_assert_eq(flis_layer_set_opacity(m, 0.5f), 0);
	com.uniq->canvas_w = 2;
	com.uniq->canvas_h = 2;

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);
	/* The group holds white at alpha 0.5, so half the base shows through:
	 * 0.5 * 1.0 + 0.5 * 0.2 = 0.6, the same as the layer without a group.
	 * Treating the group composite as opaque gave 0.5: the member faded to
	 * black instead of to what is below the group. */
	cr_assert_float_eq(out->fpdata[0][0], 0.6f, 1e-4,
	                   "bottom group member's opacity must apply inside the group");
	free(out->fdata); free(out);
}

/* Same for the layer mask: a fully-zero lmask on the bottom (sole)
 * member makes its contribution transparent — the base must show. */
Test(flis_compose, group_bottom_member_lmask_applies) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.2f, 0.2f, 0.2f), "base");
	flis_layer_t *m = flis_test_add_layer(
	    flis_test_make_rgb_fits(2, 2, 1.0f, 1.0f, 1.0f), "member");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	m->group_id = g->item_id;
	layermask_t *lm = flis_test_make_const_lmask(2, 2, 8, 0.0);
	cr_assert_eq(flis_layer_set_lmask(m, lm), 0);
	m->lmask_active = TRUE;
	com.uniq->canvas_w = 2;
	com.uniq->canvas_h = 2;

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);
	cr_assert_float_eq(out->fpdata[0][0], 0.2f, 1e-4,
	                   "a zero lmask on the bottom group member must hide it");
	free(out->fdata); free(out);
}

/* ---- single-layer pass-through (display fast path) ----------------------
 * flis_compose_passthrough_layer() lets the display skip the canvas-sized
 * composite when one layer's own pixels already ARE the composite.  Each
 * test below changes exactly one condition from the trivial case; any one of
 * them must send the display back through the compositor. */

/* A hidden bottom member must not take the rest of its group with it. */
Test(flis_compose, group_with_hidden_bottom_member_still_shows) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.2f, 0.2f, 0.2f), "base");
	flis_layer_t *lo = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.f, 1.f, 1.f), "lo");
	flis_layer_t *up = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.7f, 0.7f, 0.7f), "up");
	flis_group_t *g = flis_group_add("g");
	g->blend_mode = FLIS_BLEND_NORMAL;
	lo->group_id = up->group_id = g->item_id;
	lo->visible = FALSE;
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	cr_assert_float_eq(out->fpdata[0][0], 0.7f, 1e-4);
	clearfits(out); free(out);
}

/* The mask buffer is indexed with the layer's dimensions: one of another size
 * is left out instead of being read out of bounds. */
Test(flis_compose, layer_mask_of_another_size_is_ignored) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_rgb_fits(32, 32, 0.5f, 0.5f, 0.5f), "l");
	l->lmask = flis_test_make_const_lmask(4, 4, 8, 0.0);
	l->lmask_active = TRUE;
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	cr_assert_float_eq(out->fpdata[0][32 * 32 - 1], 0.5f, 1e-4);
	clearfits(out); free(out);
}

/* Only a pixel that is 0 in all channels has no data, not one whose channels add up to 0 */
Test(flis_compose, channels_with_a_sum_of_zero_are_data) {
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 0.5f, 0.6f, 0.7f), "base");
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 0.5f, -0.25f, -0.25f), "top");
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	cr_expect_float_eq(out->fpdata[0][9], 0.5f, 1e-5);
	cr_expect_leq(out->fpdata[1][9], 0.f, "the layer below is seen: %g", out->fpdata[1][9]);
	clearfits(out);
	free(out);
}
