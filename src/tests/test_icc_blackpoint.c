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
 * test_icc_blackpoint — the setting "Black point compensation".
 *
 * Source of the expectations: the settings dialog ("Enable BPC for rendering.
 * [...] may be useful if an image has a malformed source profile") and the
 * help of the setting gui.icc_rendering_bpc ("enable rendering BPC").  What
 * the compensation gives is calculated here with lcms2 itself, from the same
 * pixels, with and without cmsFLAGS_BLACKPOINTCOMPENSATION.  lcms2 has its own
 * rule for the absolute intent: never.
 *
 * The profile of the tests has a black that is not black (5 % of the light),
 * so that the compensation is visible.  The intent is always given or set to
 * "relative": for "perceptual", lcms2 compensates profiles of version 4 without
 * being asked.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/proto.h"
#include "tests/command_session.h"

#define W 64
#define H 48
#define RELATIVE INTENT_RELATIVE_COLORIMETRIC

static cmsHPROFILE lifted_profile(int chans) {
	cmsFloat32Number t[4096];
	for (int i = 0; i < 4096; i++)
		t[i] = 0.05f + 0.95f * powf(i / 4095.f, 2.2f);
	cmsToneCurve *g = cmsBuildTabulatedToneCurveFloat(NULL, 4096, t), *trc[3] = { g, g, g };
	cmsCIExyY d65 = { 0.3127, 0.3290, 1.0 };
	cmsCIExyYTRIPLE prim = { { 0.64, 0.33, 1 }, { 0.30, 0.60, 1 }, { 0.15, 0.06, 1 } };
	cmsHPROFILE p = chans == 3 ? cmsCreateRGBProfile(&d65, &prim, trc) : cmsCreateGrayProfile(cmsD50_xyY(), g);
	/* a table of 16 bits, as in the file that Siril reads */
	cmsSetProfileVersion(p, 2.4);
	cmsFreeToneCurve(g);
	return p;
}

/* dark to bright, the channels not equal */
static void write_image(const char *name, int nb, data_type type) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, type), 0);
	for (int c = 0; c < nb; c++)
		for (int i = 0; i < W * H; i++) {
			float v = 0.02f + 0.9f * powf(((i * (c + 3)) % (W * H)) / (float)(W * H), 2.f);
			if (type == DATA_FLOAT)
				f->fpdata[c][i] = v;
			else
				f->pdata[c][i] = (WORD)(v * 65535.f + 0.5f);
		}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static void setup(void) {
	session_begin(TRUE);
	cmsHPROFILE p = lifted_profile(3);
	cr_assert(cmsSaveProfileToFile(p, "lifted.icc"));
	cmsCloseProfile(p);
	p = lifted_profile(1);
	cr_assert(cmsSaveProfileToFile(p, "liftedgray.icc"));
	cmsCloseProfile(p);
	write_image("rgb.fit", 3, DATA_FLOAT);
	write_image("rgb16.fit", 3, DATA_USHORT);
	write_image("gray.fit", 1, DATA_FLOAT);
	com.pref.force_16bit = FALSE;
}

TestSuite(icc_blackpoint, .init = setup, .fini = session_end, .timeout = 60);

/* once in each test, as Siril does when it starts */
static void start_with(gboolean bpc) {
	com.pref.icc.rendering_bpc = bpc;
	com.pref.icc.rendering_intent = RELATIVE;
	com.pref.icc.processing_intent = RELATIVE;
	com.pref.icc.export_intent = RELATIVE;
	initialize_profiles_and_transforms();
}

/* what lcms2 makes of the pixels */
static float *by_lcms(const float *px, size_t n, const char *from, const char *to, cmsUInt32Number intent, gboolean bpc) {
	cmsHPROFILE a = !strcmp(from, "srgb") ? srgb_trc() : !strcmp(from, "graysrgb") ? gray_srgbtrc() : cmsOpenProfileFromFile(from, "r");
	cmsHPROFILE b = !strcmp(to, "srgb") ? srgb_trc() : !strcmp(to, "graysrgb") ? gray_srgbtrc() : cmsOpenProfileFromFile(to, "r");
	cr_assert(a && b);
	const int chans = cmsChannelsOf(cmsGetColorSpace(a));
	cmsUInt32Number type = chans == 3 ? TYPE_RGB_FLT : TYPE_GRAY_FLT;
	cmsHTRANSFORM t = cmsCreateTransform(a, type, b, type, intent, cmsFLAGS_NOOPTIMIZE | (bpc ? cmsFLAGS_BLACKPOINTCOMPENSATION : 0));
	cr_assert(t);
	float *out = g_new(float, n);
	const size_t np = n / chans;
	for (size_t i = 0; i < np; i++) {
		float in[3], o[3];
		for (int c = 0; c < chans; c++)
			in[c] = px[c * np + i];
		cmsDoTransform(t, in, o, 1);
		for (int c = 0; c < chans; c++)
			out[c * np + i] = o[c];
	}
	cmsDeleteTransform(t);
	cmsCloseProfile(a);
	cmsCloseProfile(b);
	return out;
}

/* outside 0..1 the ways of lcms2 (with and without its fast plugin) differ */
static double differ(const float *a, const float *b, size_t n) {
	double max = 0.;
	for (size_t i = 0; i < n; i++)
		max = fmax(max, fabs(CLAMP(a[i], 0.f, 1.f) - CLAMP(b[i], 0.f, 1.f)));
	return max;
}

/* Siril uses the "fast float" plugin of lcms2.  With the compensation its results
 * are up to 0.0085 away from those of lcms2 alone for these profiles (measured
 * without Siril); the opposite setting is 0.24 away. */
#define TOL 0.012

/* Converts @image, which has the profile @from, and compares */
static void expect_conversion(const char *image, gboolean layered, const char *from, const char *to, const char *intent, gboolean bpc) {
	gchar *load = g_strdup_printf("load %s", image), *assign = g_strdup_printf("icc_assign %s", from);
	gchar *conv = g_strdup_printf("icc_convert_to %s %s", to, intent);
	const cmsUInt32Number i = !strcmp(intent, "absolute") ? INTENT_ABSOLUTE_COLORIMETRIC : RELATIVE;
	size_t n, m;
	DO(load);
	if (layered)
		DO("flis_promote -name=A");
	DO(assign);
	float *before = pixels_now(&n);
	float *want = by_lcms(before, n, from, to, i, bpc), *other = by_lcms(before, n, from, to, i, !bpc);
	if (i == RELATIVE)
		cr_assert_gt(differ(want, other, n), 0.1, "setup: the compensation does not matter here");
	DO(conv);
	float *got = pixels_now(&m);
	cr_assert_eq(n, m);
	double d = differ(got, want, n);
	cr_expect_leq(d, TOL, "%s, %s to %s, %s, compensation %s: up to %.3g away from lcms2; %.3g from the opposite setting",
			image, from, to, intent, bpc ? "on" : "off", d, differ(got, other, n));
	g_free(before); g_free(want); g_free(other); g_free(got);
	g_free(load); g_free(assign); g_free(conv);
}

/* ---- conversions, setting valid when Siril starts ------------------------ */

#define BOTH(name, ...) \
	Test(icc_blackpoint, name##_on) { start_with(TRUE); expect_conversion(__VA_ARGS__, TRUE); } \
	Test(icc_blackpoint, control_##name##_off) { start_with(FALSE); expect_conversion(__VA_ARGS__, FALSE); }

BOTH(malformed_source, "rgb.fit", FALSE, "lifted.icc", "srgb", "relative")
BOTH(malformed_target, "rgb.fit", FALSE, "srgb", "lifted.icc", "relative")
BOTH(image_of_16_bits, "rgb16.fit", FALSE, "lifted.icc", "srgb", "relative")
BOTH(gray_image, "gray.fit", FALSE, "liftedgray.icc", "graysrgb", "relative")
BOTH(layered_image, "rgb.fit", TRUE, "lifted.icc", "srgb", "relative")
BOTH(intent_of_the_settings, "rgb.fit", FALSE, "lifted.icc", "srgb", "")

/* lcms2 never compensates for this intent, asked or not */
Test(icc_blackpoint, control_absolute_intent) {
	start_with(TRUE);
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "absolute", FALSE);
}

/* ---- the setting changes while Siril runs --------------------------------- */

Test(icc_blackpoint, switched_on_and_off_and_on_by_command) {
	start_with(FALSE);
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "relative", FALSE);
	DO("set gui.icc_rendering_bpc=true");
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "relative", TRUE);
	DO("set gui.icc_rendering_bpc=false");
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "relative", FALSE);
	DO("set gui.icc_rendering_bpc=true");
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "relative", TRUE);
}

/* passes as long as the compensation never applies: it guards the fix */
Test(icc_blackpoint, switched_off_by_command) {
	start_with(TRUE);
	DO("set gui.icc_rendering_bpc=false");
	expect_conversion("rgb.fit", FALSE, "lifted.icc", "srgb", "relative", FALSE);
}

/* ---- the flags ------------------------------------------------------------ */

/* Not only this flag is kept there */
static void flags(gboolean bpc) {
	com.icc.rendering_flags = cmsFLAGS_NOCACHE;
	start_with(bpc);
	cr_expect(com.icc.rendering_flags & cmsFLAGS_NOCACHE);
	cr_expect(com.gui_icc.proofing_flags & cmsFLAGS_SOFTPROOFING);
}
Test(icc_blackpoint, control_other_flags_are_kept_on) { flags(TRUE); }
Test(icc_blackpoint, control_other_flags_are_kept_off) { flags(FALSE); }

/* ---- the display ---------------------------------------------------------- */

static void expect_display(gboolean bpc) {
	start_with(bpc);
	DO("load rgb.fit");
	DO("icc_assign lifted.icc");
	com.gui_icc.monitor = srgb_trc();
	cmsHTRANSFORM t = initialize_proofing_transform();
	cr_assert(t);
	cmsHPROFILE from = cmsOpenProfileFromFile("lifted.icc", "r");
	double got_err[2] = { 0., 0. };
	for (int b = 0; b < 2; b++) {
		cmsHTRANSFORM u = cmsCreateProofingTransform(from, TYPE_RGB_8_PLANAR, com.gui_icc.monitor, TYPE_RGB_8_PLANAR, com.gui_icc.monitor,
				RELATIVE, com.pref.icc.proofing_intent, cmsFLAGS_SOFTPROOFING | (b ? cmsFLAGS_BLACKPOINTCOMPENSATION : 0));
		cr_assert(u);
		for (int v = 0; v < 256; v++) {
			BYTE in[3] = { v, v, v }, x[3], y[3];
			cmsDoTransform(t, in, x, 1);
			cmsDoTransform(u, in, y, 1);
			for (int c = 0; c < 3; c++)
				got_err[b] = fmax(got_err[b], abs(x[c] - y[c]));
		}
		cmsDeleteTransform(u);
	}
	cr_assert_gt(got_err[0] + got_err[1], 5, "setup: the compensation does not matter here");
	cr_expect_leq(got_err[bpc], 2, "compensation %s: up to %g of 255 away from lcms2, %g from the opposite setting", bpc ? "on" : "off", got_err[bpc], got_err[!bpc]);
	cmsCloseProfile(from);
	cmsDeleteTransform(t);
}

Test(icc_blackpoint, display_on) { expect_display(TRUE); }
Test(icc_blackpoint, control_display_off) { expect_display(FALSE); }

/* ---- the history ----------------------------------------------------------- */

/* NDE.rst: a step stores what is needed to run it again.  So a conversion made
 * with the compensation is computed again with it, whatever the setting is
 * then; as test_nde_preferences expects it of the other settings. */
static void replay(gboolean then, gboolean later) {
	size_t n, m;
	start_with(then);
	DO("load rgb.fit");
	DO("icc_assign lifted.icc");
	DO("fmul 0.6");
	float *start = pixels_now(&n), *want = by_lcms(start, n, "lifted.icc", "srgb", RELATIVE, then);
	DO("load rgb.fit");
	DO("icc_assign lifted.icc");
	DO("fmul 0.9");
	DO("icc_convert_to srgb relative");
	if (later != then)
		DO(later ? "set gui.icc_rendering_bpc=true" : "set gui.icc_rendering_bpc=false");
	gchar *amend = g_strdup_printf("flis_amend %ld coeff=0.6", (long)step_id("arith.fmul"));
	DO(amend);
	float *got = pixels_now(&m);
	cr_assert_eq(n, m);
	double d = differ(got, want, n);
	cr_expect_leq(d, TOL, "made with compensation %s, computed again with the setting %s: up to %.3g away", then ? "on" : "off", later ? "on" : "off", d);
	g_free(amend); g_free(start); g_free(want); g_free(got);
}

Test(icc_blackpoint, step_made_with_it_unchanged_setting) { replay(TRUE, TRUE); }
Test(icc_blackpoint, step_made_with_it_then_off) { replay(TRUE, FALSE); }
/* passes as long as the compensation never applies: it guards the fix */
Test(icc_blackpoint, step_made_without_it_then_on) { replay(FALSE, TRUE); }
Test(icc_blackpoint, control_step_made_without_it) { replay(FALSE, FALSE); }
