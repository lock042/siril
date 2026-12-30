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
 * (flis_render_layers).  For each spec §5 blend mode, feed two
 * constant-colour layers and compare the output to a W3C reference
 * formula evaluated at the test colours.  This is the canonical
 * correctness oracle for the FLIS compositing arithmetic; the §1.2
 * flatten / merge-down tests exercise the same arithmetic through
 * the user-visible pipelines, and the §3.5 display test exercises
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
static float ref_color_dodge(float s, float d) {
	if (d <= 0.f) return 0.f;
	if (s >= 1.f) return 1.f;
	return fminf(d / (1.f - s), 1.f);
}
static float ref_color_burn(float s, float d) {
	if (d >= 1.f) return 1.f;
	if (s <= 0.f) return 0.f;
	return 1.f - fminf((1.f - d) / s, 1.f);
}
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

/* Per-blend-mode parameterised test: one Test() per mode, asserting all
 * three channels of the (2x2) composite match the reference formula. */
#define BLEND_TEST(name, mode_enum, ref_fn)                                      \
Test(flis_compose, blend_##name) {                                               \
	float br = 0.2f, bg = 0.4f, bb = 0.6f;                                       \
	float tr = 0.7f, tg = 0.3f, tb = 0.5f;                                       \
	fits *out = run_compose_two(br, bg, bb, tr, tg, tb, mode_enum, 1.0f);        \
	cr_assert_not_null(out, "compose returned NULL");                            \
	cr_assert_eq(out->naxes[2], 3);                                              \
	float exp_r = ref_fn(tr, br);                                                \
	float exp_g = ref_fn(tg, bg);                                                \
	float exp_b = ref_fn(tb, bb);                                                \
	cr_assert_float_eq(out->fpdata[0][0], exp_r, 1e-4,                           \
	                   "R: got %g, expected %g", out->fpdata[0][0], exp_r);      \
	cr_assert_float_eq(out->fpdata[1][0], exp_g, 1e-4,                           \
	                   "G: got %g, expected %g", out->fpdata[1][0], exp_g);     \
	cr_assert_float_eq(out->fpdata[2][0], exp_b, 1e-4,                           \
	                   "B: got %g, expected %g", out->fpdata[2][0], exp_b);     \
	clearfits(out); free(out);                                                   \
}

BLEND_TEST(normal,      FLIS_BLEND_NORMAL,      ref_normal)
BLEND_TEST(multiply,    FLIS_BLEND_MULTIPLY,    ref_multiply)
BLEND_TEST(screen,      FLIS_BLEND_SCREEN,      ref_screen)
BLEND_TEST(overlay,     FLIS_BLEND_OVERLAY,     ref_overlay)
BLEND_TEST(darken,      FLIS_BLEND_DARKEN,      ref_darken)
BLEND_TEST(lighten,     FLIS_BLEND_LIGHTEN,     ref_lighten)
BLEND_TEST(color_dodge, FLIS_BLEND_COLOR_DODGE, ref_color_dodge)
BLEND_TEST(color_burn,  FLIS_BLEND_COLOR_BURN,  ref_color_burn)
BLEND_TEST(hard_light,  FLIS_BLEND_HARD_LIGHT,  ref_hard_light)
BLEND_TEST(soft_light,  FLIS_BLEND_SOFT_LIGHT,  ref_soft_light)
BLEND_TEST(difference,  FLIS_BLEND_DIFFERENCE,  ref_difference)
BLEND_TEST(exclusion,   FLIS_BLEND_EXCLUSION,   ref_exclusion)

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
Test(flis_compose, grey_over_a_colour_leaves_its_luminosity) {
	const float *l = C3(0.362f, 0.362f, 0.362f), *grey = C3(0.7f, 0.7f, 0.7f);
	check_colours(FLIS_BLEND_HUE, BELOW, grey, l);
	check_colours(FLIS_BLEND_SATURATION, BELOW, grey, l);
	check_colours(FLIS_BLEND_COLOR, BELOW, grey, l);
	check_colours(FLIS_BLEND_LUMINOSITY, BELOW, C3(1.f, 1.f, 1.f), C3(1.f, 1.f, 1.f));
}
/* blue: luminosity 0.11, of which ClipColor makes 0.5 */
Test(flis_compose, color_of_a_primary_over_grey) {
	check_colours(FLIS_BLEND_COLOR, C3(0.5f, 0.5f, 0.5f), C3(0.f, 0.f, 1.f), C3(0.438202f, 0.438202f, 1.f));
}

/* A non-separable mode at zero opacity leaves the base untouched. */
Test(flis_compose, blend_color_at_zero_opacity_is_the_base) {
	fits *out = run_compose_two(NS_BASE[0], NS_BASE[1], NS_BASE[2],
	                            NS_TOP[0], NS_TOP[1], NS_TOP[2],
	                            FLIS_BLEND_COLOR, 0.0f);
	cr_assert_not_null(out);
	for (int c = 0; c < 3; c++)
		cr_assert_float_eq(out->fpdata[c][0], NS_BASE[c], 1e-4);
	clearfits(out); free(out);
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
 * RGB channels (spec §6.5 default behaviour). */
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
 * before blending (spec §6.5).  Ha red tint (1.0, 0.2, 0.1) on a mono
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

/* Layer mask test: an all-white lmask should produce the same result as
 * no mask; an all-mid-grey lmask is equivalent to opacity 0.5. */
Test(flis_compose, lmask_constant_grey_equivalent_to_opacity) {
	flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 0.0f, 0.0f, 0.0f), "base");
	flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(2, 2, 1.0f, 1.0f, 1.0f), "top");
	flis_layer_set_blend_mode(top, FLIS_BLEND_NORMAL);
	flis_layer_set_lmask(top, flis_test_make_const_lmask(2, 2, 8, 0.5));

	GSList *sorted = g_slist_copy(com.uniq->layers);
	fits *out = flis_render_layers(sorted);
	g_slist_free(sorted);
	cr_assert_not_null(out);

	/* effective alpha = opacity (1.0) * mask (~0.5) → result ≈ 0.5
	 * The 0.5 mask comes from value*255 rounded; 0.5*255=127.5→128, mask
	 * value back to float = 128/255 ≈ 0.50196.  Tolerance accounts for it. */
	cr_assert_float_eq(out->fpdata[0][0], 0.5f, 5e-3);
	clearfits(out); free(out);
}

/* ---- NORMAL-group sub-composite semantics (M-F7 regression) --------- */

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

/* ---- when a stack counts as coloured ----------------------------------- */

/* flis_composite_is_chromatic() is what decides whether the GUI offers R/G/B/
 * RGB viewports or a single B&W one.  The composite buffer is always three
 * channels, so it cannot answer the question — an all-mono, untinted stack
 * fills all three identically and should still present as mono.  A mono layer
 * carrying a primary tint is the case that used to be missed by the caller
 * rather than by this predicate: nothing re-asked it after a tint was set, so
 * an LRGB stack stayed stubbornly black-and-white until it was reloaded. */
Test(flis_compose, an_untinted_mono_stack_is_not_coloured) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "L");
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.25f), "R");
	cr_assert(!flis_composite_is_chromatic(),
	          "three channels of the same thing is still mono");
}

Test(flis_compose, a_mono_layer_with_a_primary_tint_makes_the_stack_coloured) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "L");
	flis_layer_t *r = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.25f), "R");
	cr_assert_not_null(r);
	cr_assert(!flis_composite_is_chromatic(), "not yet");
	r->has_tint = TRUE;
	r->layer_tint.r = 1.0; r->layer_tint.g = 0.0; r->layer_tint.b = 0.0;
	cr_assert(flis_composite_is_chromatic(),
	          "a red-tinted mono layer puts colour in the composite");
}

/* A tint whose components are equal is a brightness scalar wearing a colour
 * picker, and must not promote the stack. */
Test(flis_compose, a_grey_tint_is_only_a_brightness_scale) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "L");
	cr_assert_not_null(l);
	l->has_tint = TRUE;
	l->layer_tint.r = l->layer_tint.g = l->layer_tint.b = 0.5;
	cr_assert(!flis_composite_is_chromatic(),
	          "an equal-component tint adds no chroma");
}

Test(flis_compose, clearing_the_last_tint_makes_the_stack_mono_again) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "L");
	flis_layer_t *r = flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.25f), "R");
	r->has_tint = TRUE;
	r->layer_tint.r = 0.0; r->layer_tint.g = 0.0; r->layer_tint.b = 1.0;
	cr_assert(flis_composite_is_chromatic());
	r->has_tint = FALSE;
	cr_assert(!flis_composite_is_chromatic(),
	          "the viewports have to be able to collapse again too");
}

/* An RGB layer brings chromaticity whatever the tints say. */
Test(flis_compose, one_rgb_layer_is_enough) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "L");
	flis_test_add_layer(flis_test_make_rgb_fits(4, 4, 0.2f, 0.4f, 0.6f), "colour");
	cr_assert(flis_composite_is_chromatic());
}

/* ---- single-layer pass-through (display fast path) ----------------------
 * flis_compose_passthrough_layer() lets the display skip the canvas-sized
 * composite when one layer's own pixels already ARE the composite.  Each
 * test below changes exactly one condition from the trivial case; any one of
 * them must send the display back through the compositor. */

static flis_layer_t *add_trivial_mono(void) {
	flis_layer_t *lay = flis_test_add_layer(flis_test_make_mono_fits(4, 3, 0.25f), "only");
	cr_assert_not_null(lay);
	return lay;
}

Test(flis_compose, passthrough_single_mono) {
	flis_layer_t *lay = add_trivial_mono();
	cr_assert_eq(flis_compose_passthrough_layer(com.uniq->layers, NULL), lay,
	             "a lone plain mono layer is its own composite");
}

Test(flis_compose, passthrough_single_rgb) {
	flis_layer_t *lay = flis_test_add_layer(
		flis_test_make_rgb_fits(4, 3, 0.1f, 0.2f, 0.3f), "only");
	cr_assert_eq(flis_compose_passthrough_layer(com.uniq->layers, NULL), lay);
}

Test(flis_compose, passthrough_matches_compositor) {
	/* The claim the fast path rests on: for the trivial case the composite
	 * holds nothing the layer does not — mono broadcast to R=G=B. */
	flis_layer_t *lay = add_trivial_mono();
	cr_assert_not_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	size_t n = (size_t)lay->fit->rx * lay->fit->ry;
	for (int c = 0; c < 3; c++)
		for (size_t i = 0; i < n; i++)
			cr_assert(flis_test_approx_eq(out->fpdata[c][i], lay->fit->fdata[i], 1e-6f));
	clearfits(out);
	free(out);
}

Test(flis_compose, passthrough_refuses_two_layers) {
	add_trivial_mono();
	add_trivial_mono();
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

Test(flis_compose, passthrough_refuses_hidden) {
	flis_layer_set_visible(add_trivial_mono(), FALSE);
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

Test(flis_compose, passthrough_refuses_opacity) {
	flis_layer_set_opacity(add_trivial_mono(), 0.5f);
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

Test(flis_compose, passthrough_refuses_blend_mode) {
	flis_layer_set_blend_mode(add_trivial_mono(), FLIS_BLEND_SCREEN);
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

Test(flis_compose, passthrough_tint) {
	flis_layer_t *lay = add_trivial_mono();
	flis_layer_set_tint(lay, 1.0, 1.0, 1.0);
	cr_assert_eq(flis_compose_passthrough_layer(com.uniq->layers, NULL), lay,
	             "a unit tint changes nothing");
	flis_layer_set_tint(lay, 0.2, 0.8, 1.0);
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

Test(flis_compose, passthrough_refuses_active_lmask) {
	flis_layer_t *lay = add_trivial_mono();
	flis_layer_set_lmask(lay, flis_test_make_const_lmask(4, 3, 8, 0.5));
	lay->lmask_active = TRUE;
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
	lay->lmask_active = FALSE;
	cr_assert_eq(flis_compose_passthrough_layer(com.uniq->layers, NULL), lay,
	             "an inactive layer mask does not take part");
}

Test(flis_compose, passthrough_refuses_offset_or_size) {
	flis_layer_t *lay = add_trivial_mono();
	lay->position_x = 1;
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
	lay->position_x = 0;
	flis_render_ctx ctx = { .canvas_w = 8, .canvas_h = 3 };
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, &ctx),
	               "a layer smaller than the canvas leaves background showing");
}

Test(flis_compose, passthrough_refuses_canvas_bg) {
	add_trivial_mono();
	flis_render_ctx ctx = { .canvas_w = 4, .canvas_h = 3, .bg_g = 0.5 };
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, &ctx),
	               "zero pixels are no-data and would show the background");
}

Test(flis_compose, passthrough_group) {
	flis_layer_t *lay = add_trivial_mono();
	flis_group_t *grp = flis_group_add("g");
	cr_assert_not_null(grp);
	cr_assert_eq(flis_layer_set_group(lay, grp->item_id), 0);
	cr_assert_eq(flis_compose_passthrough_layer(com.uniq->layers, NULL), lay);
	grp->opacity = 0.5f;
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
	grp->opacity = 1.f;
	grp->visible = FALSE;
	cr_assert_null(flis_compose_passthrough_layer(com.uniq->layers, NULL));
}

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
