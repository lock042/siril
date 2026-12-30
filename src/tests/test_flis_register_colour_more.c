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
 * test_flis_register_colour_more — what the views of the green channel must
 * not touch.  Written after the fix of LAY-29, beside test_flis_register_colour.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "core/icc_profile.h"
#include "registration/flis_register.h"
#include "registration/registration.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 400
#define H 300

static void setup(void) {
	flis_test_init_com();
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.9;
	com.pref.starfinder_conf.radius = 10;
	com.pref.starfinder_conf.sigma = 1.0;
	com.pref.starfinder_conf.roundness = 0.5;
	com.pref.starfinder_conf.convergence = 1;
	com.pref.starfinder_conf.profile = PSF_GAUSSIAN;
	com.pref.starfinder_conf.min_beta = 1.5;
	com.pref.starfinder_conf.max_r = 1.0;
	com.pref.debayer.use_bayer_header = TRUE;
	com.max_thread = 2;
	com.wd = g_strdup(g_get_tmp_dir());
}

TestSuite(flis_register_colour_more, .init = setup, .fini = flis_test_cleanup_com, .timeout = 60);

static double sigma = 2.;

/* 40 stars on a grid with irregular steps, moved by @dx, @dy */
static fits *stars(int chans, double dx, double dy) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, chans, DATA_FLOAT), 0);
	for (int i = 0; i < W * H * chans; i++)
		f->fdata[i] = 0.04f + 0.001f * (i % 9973 * 7919 % 101) / 101.f;
	for (int k = 0; k < 40; k++) {
		const double x = 40 + k % 8 * 44 + k * 37 % 23 + dx, y = 40 + k / 8 * 50 + k * 53 % 19 + dy;
		for (int c = 0; c < chans; c++)
			for (int j = (int)y - 9; j <= (int)y + 9; j++)
				for (int i = (int)x - 9; i <= (int)x + 9; i++)
					f->fpdata[c][j * W + i] += (0.2 + 0.015 * k) * exp(-((i - x) * (i - x) + (j - y) * (j - y)) / (2. * sigma * sigma));
	}
	return f;
}

static int run(void) {
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	selection_type sel;
	transformation_type tx;
	registration_function method = flis_register_resolve_method(FLIS_REG_GLOBAL, &sel, &tx);
	return flis_register_layers(NULL, NULL, method, sel, tx, OPENCV_LANCZOS4, TRUE, FLIS_REG_GLOBAL);
}

/* the stars cannot be matched: the layers keep their pixels, not copies */
Test(flis_register_colour_more, failure_keeps_the_layers) {
	fits *f[2] = { stars(3, 0., 0.), flis_test_make_rgb_fits(W, H, 0.1f, 0.2f, 0.3f) };
	float *pixels[2] = { f[0]->fdata, f[1]->fdata };
	flis_test_add_layer(f[0], "stars");
	flis_test_add_layer(f[1], "empty");
	cr_assert_neq(run(), 0);
	for (int n = 0; n < 2; n++) {
		cr_expect_eq(((flis_layer_t *)g_slist_nth_data(com.uniq->layers, n))->fit, f[n]);
		cr_expect_eq(f[n]->fdata, pixels[n]);
		cr_expect_eq(f[n]->fpdata[BLAYER], pixels[n] + 2 * W * H);
		cr_expect_eq(f[n]->naxes[2], 3);
	}
	cr_expect_eq(f[1]->fpdata[BLAYER][W * H - 1], 0.3f);
}

/* the document keeps its profile, the layer its keywords */
Test(flis_register_colour_more, profile_and_keywords_are_kept) {
	fits *first = stars(3, 0., 0.);
	first->keywords.exposure = 120.;
	first->keywords.date_obs = g_date_time_new_utc(2026, 1, 2, 3, 4, 5.);
	flis_test_add_layer(first, "first");
	flis_test_add_layer(stars(1, 6., -4.), "second");
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
	current_image_set_icc_profile(cmsCreate_sRGBProfile());
	current_image_color_manage(TRUE);
	cr_assert_eq(run(), 0);
	cr_expect_not_null(current_icc_profile());
	cr_expect(current_image_color_managed());
	cr_expect_eq(first->keywords.exposure, 120.);
	cr_expect_not_null(first->keywords.date_obs);
	cr_expect_eq(first->naxis, 3);
}

/* a colour image can still have the keyword of its filter pattern: its green
 * channel has a value for each pixel and must not be interpolated */
Test(flis_register_colour_more, pattern_keyword_of_a_colour_layer) {
	float *pixels[2][2];
	sigma = 0.9;	/* small stars, interpolation changes their places */
	size_t size[2][2];
	for (int n = 0; n < 2; n++) {
		fits *f[2] = { stars(3, 0., 0.), stars(3, 6.3, -4.6) };
		for (int k = 0; k < 2; k++) {
			if (n)
				strcpy(f[k]->keywords.bayer_pattern, "RGGB");
			flis_test_add_layer(f[k], k ? "second" : "first");
		}
		cr_assert_eq(run(), 0);
		for (int k = 0; k < 2; k++) {
			size[n][k] = f[k]->naxes[0] * f[k]->naxes[1] * 3 * sizeof(float);
			pixels[n][k] = g_memdup2(f[k]->fdata, size[n][k]);
			if (n)
				cr_expect_str_eq(f[k]->keywords.bayer_pattern, "RGGB");
		}
		if (!n) {
			flis_test_cleanup_com();
			setup();
		}
	}
	for (int k = 0; k < 2; k++) {
		cr_assert_eq(size[0][k], size[1][k]);
		cr_expect_eq(memcmp(pixels[0][k], pixels[1][k], size[0][k]), 0, "layer %d differs", k);
		g_free(pixels[0][k]);
		g_free(pixels[1][k]);
	}
}
