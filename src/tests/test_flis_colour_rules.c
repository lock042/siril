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
 * test_flis_colour_rules — what the composite and the operations on several
 * layers do with colours (LAY-09, LAY-18, LAY-21, LAY-22) and with a lock
 * (LAY-07).
 *
 * Source of the expectations:
 *  - LAY-09: FLIS.rst, "16 W3C modes".  The formulas below are those of W3C
 *    Compositing and Blending Level 1, section 10.2, written from there.
 *    test_flis_compose has the same four modes with HSL formulas: the two
 *    cannot both be right, which is the finding.
 *  - LAY-21: user guide, "source pixels whose channels are all exactly 0 are
 *    treated as no data".
 *  - LAY-22: help of flis_flatten, "Composites all visible layers of the
 *    loaded FLIS into a single base layer".
 *  - LAY-18: by the same no-data rule a pixel of 0 stays one; a scaled 16-bit
 *    value is the nearest whole number.
 *  - LAY-07: decided by the maintainer: a locked layer refuses changes of its
 *    properties; the group is one.
 * Tests with "control" in the name pass before the fix.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

TestSuite(flis_colour_rules, .init = flis_test_init_com, .fini = flis_test_cleanup_com, .timeout = 30);

/* ---- W3C, non-separable modes ------------------------------------------- */

static double lum(const double c[3]) { return 0.3 * c[0] + 0.59 * c[1] + 0.11 * c[2]; }
static double max3(const double c[3]) { return fmax(c[0], fmax(c[1], c[2])); }
static double min3(const double c[3]) { return fmin(c[0], fmin(c[1], c[2])); }
static double sat(const double c[3]) { return max3(c) - min3(c); }

static void set_lum(const double c[3], double l, double out[3]) {
	const double d = l - lum(c);
	for (int i = 0; i < 3; i++) out[i] = c[i] + d;
	const double L = lum(out), n = min3(out), x = max3(out);
	if (n < 0.0) for (int i = 0; i < 3; i++) out[i] = L + (out[i] - L) * L / (L - n);
	if (x > 1.0) for (int i = 0; i < 3; i++) out[i] = L + (out[i] - L) * (1.0 - L) / (x - L);
}

static void set_sat(const double c[3], double s, double out[3]) {
	const double mn = min3(c), d = sat(c);
	for (int i = 0; i < 3; i++) out[i] = d > 0.0 ? (c[i] - mn) * s / d : 0.0;
}

static const double COLOURS[][2][3] = {	/* below, on top */
	{ { 0.20, 0.50, 0.70 }, { 0.60, 0.30, 0.40 } },
	{ { 0.80, 0.60, 0.10 }, { 0.25, 0.30, 0.90 } },
	{ { 0.45, 0.30, 0.65 }, { 0.50, 0.75, 0.20 } },
	{ { 0.10, 0.90, 0.30 }, { 0.90, 0.10, 0.10 } },
};

static void check_mode(flis_blend_mode_t mode, double opacity) {
	for (guint k = 0; k < G_N_ELEMENTS(COLOURS); k++) {
		const double *b = COLOURS[k][0], *s = COLOURS[k][1];
		double t[3], want[3];
		switch (mode) {
			case FLIS_BLEND_HUE:        set_sat(s, sat(b), t); set_lum(t, lum(b), want); break;
			case FLIS_BLEND_SATURATION: set_sat(b, sat(s), t); set_lum(t, lum(b), want); break;
			case FLIS_BLEND_COLOR:      set_lum(s, lum(b), want); break;
			default:                    set_lum(b, lum(s), want); break;
		}
		flis_layer_t *base = flis_test_add_layer(flis_test_make_rgb_fits(8, 8, b[0], b[1], b[2]), "base");
		flis_layer_t *top = flis_test_add_layer(flis_test_make_rgb_fits(8, 8, s[0], s[1], s[2]), "top");
		cr_assert_not_null(base);
		cr_assert_not_null(top);
		cr_assert_eq(flis_layer_set_blend_mode(top, mode), 0);
		cr_assert_eq(flis_layer_set_opacity(top, (gfloat)opacity), 0);
		fits *out = flis_render_layers(com.uniq->layers);
		cr_assert_not_null(out);
		for (int c = 0; c < 3; c++) {
			const double w = (1.0 - opacity) * b[c] + opacity * want[c];
			cr_expect_float_eq(out->fpdata[c][27], w, 2e-4, "colours %u, channel %d: %g, W3C gives %g",
			                   k, c, out->fpdata[c][27], w);
		}
		clearfits(out);
		free(out);
		flis_free_layers(com.uniq);
	}
}

Test(flis_colour_rules, hue_is_w3c)                { check_mode(FLIS_BLEND_HUE, 1.0); }
Test(flis_colour_rules, saturation_is_w3c)         { check_mode(FLIS_BLEND_SATURATION, 1.0); }
Test(flis_colour_rules, color_is_w3c)              { check_mode(FLIS_BLEND_COLOR, 1.0); }
Test(flis_colour_rules, luminosity_is_w3c)         { check_mode(FLIS_BLEND_LUMINOSITY, 1.0); }
Test(flis_colour_rules, hue_at_half_is_w3c)        { check_mode(FLIS_BLEND_HUE, 0.5); }
Test(flis_colour_rules, saturation_at_half_is_w3c) { check_mode(FLIS_BLEND_SATURATION, 0.5); }
Test(flis_colour_rules, color_at_half_is_w3c)      { check_mode(FLIS_BLEND_COLOR, 0.5); }
Test(flis_colour_rules, luminosity_at_half_is_w3c) { check_mode(FLIS_BLEND_LUMINOSITY, 0.5); }

/* ---- no data ------------------------------------------------------------- */

static void check_top_pixel(float r, float g, float b, gboolean transparent) {
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 0.5f, 0.6f, 0.7f), "base");
	flis_test_add_layer(flis_test_make_rgb_fits(8, 8, r, g, b), "top");
	fits *out = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(out);
	const float base[3] = { 0.5f, 0.6f, 0.7f }, top[3] = { r, g, b };
	for (int c = 0; c < 3; c++) {
		/* a value below 0 may be kept or cut at 0: not settled */
		const float v = out->fpdata[c][9], w = transparent ? base[c] : top[c];
		cr_expect(fabsf(v - w) < 1e-4f || (w < 0.f && fabsf(v) < 1e-4f), "channel %d: %g instead of %g", c, v, w);
	}
	clearfits(out);
	free(out);
}

Test(flis_colour_rules, control_three_zeros_are_no_data)       { check_top_pixel(0.f, 0.f, 0.f, TRUE); }
Test(flis_colour_rules, control_one_value_above_zero_is_data)  { check_top_pixel(0.f, 0.2f, 0.f, FALSE); }
Test(flis_colour_rules, channels_with_a_sum_of_zero_are_data)  { check_top_pixel(0.5f, -0.25f, -0.25f, FALSE); }
Test(flis_colour_rules, channels_with_a_sum_below_zero_are_data) { check_top_pixel(0.3f, -0.2f, -0.2f, FALSE); }

/* ---- flatten ------------------------------------------------------------- */

/* The document looks the same afterwards, and the layer has no properties left */
static void check_flatten(gboolean tint, float opacity, int x, int y) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.6f), "only");
	cr_assert_not_null(l);
	if (tint) cr_assert_eq(flis_layer_set_tint(l, 1.0, 0.5, 0.25), 0);
	cr_assert_eq(flis_layer_set_opacity(l, opacity), 0);
	l->position_x = x;
	l->position_y = y;
	fits *before = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(before);
	cr_assert_eq(flis_flatten_all(), 0, "refused");
	cr_assert_eq(g_slist_length(com.uniq->layers), 1);
	l = com.uniq->layers->data;
	cr_expect_float_eq(l->opacity, 1.f, 1e-6, "the opacity is still %g", l->opacity);
	cr_expect(!l->has_tint || (l->layer_tint.r == 1.0 && l->layer_tint.g == 1.0 && l->layer_tint.b == 1.0), "the tint is still there");
	cr_expect(l->position_x == 0 && l->position_y == 0, "the layer is still at %d,%d", l->position_x, l->position_y);
	fits *after = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(after);
	cr_assert(before->rx == after->rx && before->ry == after->ry && before->naxes[2] == after->naxes[2], "the size changes");
	const size_t n = before->rx * before->ry * before->naxes[2];
	float worst = 0.f;
	for (size_t i = 0; i < n; i++) worst = fmaxf(worst, fabsf(before->fdata[i] - after->fdata[i]));
	cr_expect(worst < 1e-4f, "the picture changes by up to %g", worst);
	clearfits(before); free(before);
	clearfits(after);  free(after);
}

Test(flis_colour_rules, flatten_one_layer_applies_the_opacity)  { check_flatten(FALSE, 0.5f, 0, 0); }
Test(flis_colour_rules, flatten_one_layer_applies_the_tint)     { check_flatten(TRUE, 1.f, 0, 0); }
Test(flis_colour_rules, flatten_one_layer_applies_the_position) { check_flatten(FALSE, 1.f, 3, 2); }

/* ---- operations on several layers ---------------------------------------- */

/* Pixels without data in a layer that gets an offset by a colour calibration */
Test(flis_colour_rules, calibration_offset_leaves_pixels_without_data) {
	static const double tint[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
	flis_layer_t *l[3];
	for (int i = 0; i < 3; i++) {
		fits *f = flis_test_make_mono_fits(8, 8, 0.2f + 0.1f * i);
		cr_assert_not_null(f);
		for (int k = 0; k < 8; k++) f->fdata[k] = 0.f;	/* a row without data */
		l[i] = flis_test_add_layer(f, i == 0 ? "R" : i == 1 ? "G" : "B");
		cr_assert_not_null(l[i]);
		cr_assert_eq(flis_layer_set_tint(l[i], tint[i][0], tint[i][1], tint[i][2]), 0);
	}
	const double K[3] = { 1.0, 1.0, 1.0 }, O[3] = { 0.05, 0.05, 0.05 };
	cr_assert_eq(flis_group_apply_channel_calibration(com.uniq->layers, K, O, "test"), 0);
	gboolean moved = FALSE;
	for (int i = 0; i < 3; i++) {
		if (fabsf(l[i]->fit->fdata[20] - (0.2f + 0.1f * i)) > 1e-3f) moved = TRUE;
		cr_expect(l[i]->fit->fdata[3] == 0.f, "layer %d: a pixel without data becomes %g", i, l[i]->fit->fdata[3]);
	}
	cr_assert(moved, "setup: the calibration changes nothing");
}

Test(flis_colour_rules, scaled_16_bit_values_are_rounded) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, 8, 8, 1, DATA_USHORT), 0);
	for (int i = 0; i < 64; i++) f->data[i] = (WORD)(1000 + 37 * i);
	flis_affine_layer_pixels(f, 1.4943, 0.0);
	double worst = 0.0;
	for (int i = 0; i < 64; i++) worst = fmax(worst, fabs(f->data[i] - (1000 + 37 * i) * 1.4943));
	cr_expect(worst <= 0.51, "a value is %.2f from the exact one", worst);
	clearfits(f);
	free(f);
}

/* ---- lock ---------------------------------------------------------------- */

static void check_group(gboolean locked) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.2f), "base");
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.4f), "top");
	flis_group_t *g = flis_group_add("G");
	cr_assert(l && g);
	cr_assert_eq(flis_layer_set_locked(l, locked), 0);
	const int rc = flis_layer_set_group(l, g->item_id);
	if (locked) {
		cr_expect_neq(rc, 0, "no error for a locked layer");
		cr_expect_eq(l->group_id, 0, "the locked layer went into the group");
	} else {
		cr_expect_eq(rc, 0);
		cr_expect_eq(l->group_id, g->item_id);
	}
}

Test(flis_colour_rules, a_locked_layer_keeps_its_group) { check_group(TRUE); }
Test(flis_colour_rules, control_an_unlocked_layer_joins_a_group) { check_group(FALSE); }
