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

/* kombat_find_template() with each type of image.  Written after the fix. */

#include <criterion/criterion.h>
#include <math.h>

#include "core/siril.h"
#include "io/image_format_fits.h"
#include "registration/registration.h"
#include "opencv/kombat/kombat.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

#define W 120
#define H 100
#define TW 40
#define TH 30
#define X 47
#define Y 33

/* a smooth pattern between 0 and 1 that does not repeat */
static double pattern(int x, int y) {
	return 0.5 + 0.2 * sin(x * 0.31 + y * 0.07) + 0.15 * cos(y * 0.23 - x * 0.05) + 0.1 * sin(x * y * 0.004);
}

/* the part at @x0, @y0; colour images have the pattern in the green channel only */
static fits *make(int x0, int y0, int w, int h, int chans, data_type type, double scale) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, w, h, chans, type), 0);
	for (int c = 0; c < chans; c++)
		for (int i = 0; i < w * h; i++) {
			double v = chans == 3 && c != GLAYER ? (i * 7919 % 101) / 101. : pattern(x0 + i % w, y0 + i / w);
			if (type == DATA_FLOAT)
				f->fpdata[c][i] = v * scale;
			else f->pdata[c][i] = (WORD)(v * scale + 0.5);
		}
	return f;
}

static void find(fits *templ, fits *image) {
	struct registration_args args = { .percent_moved = 0.5f };
	reg_kombat found = { 0 }, again = { 0 };
	void *cache = NULL;
	cr_assert_eq(kombat_find_template(0, &args, templ, image, &found, NULL, NULL), 0);
	cr_expect(found.dx == X && found.dy == Y, "found at %g, %g", found.dx, found.dy);
	for (int i = 0; i < 2; i++) {
		cr_assert_eq(kombat_find_template(1, &args, templ, image, &again, &found, &cache), 0);
		cr_expect(again.dx == X && again.dy == Y, "found at %g, %g around the expected place", again.dx, again.dy);
	}
	kombat_done(&cache);
	clearfits(templ);
	free(templ);
	clearfits(image);
	free(image);
}

static void find_type(int chans, data_type type, double scale) {
	find(make(X, Y, TW, TH, chans, type, scale), make(0, 0, W, H, chans, type, scale));
}

Test(kombat, image_of_8_bits) { find_type(1, DATA_USHORT, 255.); }
Test(kombat, image_of_16_bits) { find_type(1, DATA_USHORT, 65535.); }
Test(kombat, dark_image_of_16_bits) { find_type(1, DATA_USHORT, 2000.); }
Test(kombat, image_of_32_bits) { find_type(1, DATA_FLOAT, 1.); }
Test(kombat, dark_image_of_32_bits) { find_type(1, DATA_FLOAT, 0.01); }

Test(kombat, dark_pattern_in_a_brighter_image) {
	find(make(X, Y, TW, TH, 1, DATA_USHORT, 250.), make(0, 0, W, H, 1, DATA_USHORT, 1000.));
}

Test(kombat, pixels_that_are_not_numbers) {
	fits *image = make(0, 0, W, H, 1, DATA_FLOAT, 1.);
	for (int i = 0; i < W; i++)
		image->fdata[i] = NAN;
	find(make(X, Y, TW, TH, 1, DATA_FLOAT, 1.), image);
}

Test(kombat, colour_images_keep_their_pixels) {
	find_type(3, DATA_USHORT, 65535.);
	find_type(3, DATA_FLOAT, 1.);
	fits *templ = make(X, Y, TW, TH, 3, DATA_FLOAT, 1.), *image = make(0, 0, W, H, 3, DATA_FLOAT, 1.);
	struct registration_args args = { .percent_moved = 0.5f };
	reg_kombat found;
	float *pixels = image->fdata;
	kombat_find_template(0, &args, templ, image, &found, NULL, NULL);
	cr_expect_eq(image->fdata, pixels);
	cr_expect_eq(image->fpdata[BLAYER], pixels + 2 * W * H);
	clearfits(templ);
	free(templ);
	clearfits(image);
	free(image);
}
