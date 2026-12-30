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
 * test_opencv_failure — an image that OpenCV could not transform is unchanged.
 *
 * Source of the expectation: the functions return an error and their callers go
 * on with the image: an operation that failed has not happened.  Images of one
 * channel already behave so.
 *
 * The failures: a result that does not fit into the memory, and a kind of
 * interpolation that OpenCV refuses, that is before and during the transform.
 */

#include <criterion/criterion.h>
#include <string.h>

#include "core/siril.h"
#include "core/proto.h"
#include "io/image_format_fits.h"
#include "opencv/opencv.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 40
#define H 30
#define HUGE_SIDE 1500000	/* 2 million million pixels, more than any machine has */
#define NO_SUCH_INTERPOLATION 6	/* for warping */
#define NO_SUCH_RESIZING 12

static void setup(void) {
	flis_test_init_com();
	com.headless = TRUE;
}
TestSuite(opencv_failure, .init = setup, .timeout = 60);

typedef int (*transform)(fits *f);

static int warp_huge(fits *f) {
	Homography h = { 0 };
	cvGetEye(&h);
	return cvTransformImage(f, HUGE_SIDE, HUGE_SIDE, h, 1.f, OPENCV_LINEAR, FALSE, NULL);
}
static int warp_refused(fits *f) {
	Homography h = { 0 };
	cvGetEye(&h);
	return cvTransformImage(f, W + 5, H + 5, h, 1.f, NO_SUCH_INTERPOLATION, FALSE, NULL);
}
static int resize_huge(fits *f) { return cvResizeGaussian(f, HUGE_SIDE, HUGE_SIDE, OPENCV_LINEAR, FALSE); }
static int resize_refused(fits *f) { return cvResizeGaussian(f, 2 * W, 2 * H, NO_SUCH_RESIZING, FALSE); }

static void check(transform t, int nb, data_type type) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, type), 0);
	const size_t n = W * H * nb, bytes = n * (type == DATA_FLOAT ? sizeof(float) : sizeof(WORD));
	for (size_t i = 0; i < n; i++) {
		if (type == DATA_FLOAT)
			f->fdata[i] = i / (float)n;
		else
			f->data[i] = i;
	}
	void *want = malloc(bytes);
	memcpy(want, type == DATA_FLOAT ? (void *)f->fdata : (void *)f->data, bytes);
	cr_assert_neq(t(f), 0, "setup: the transform did not fail");
	cr_expect(f->rx == W && f->ry == H && f->naxes[0] == W && f->naxes[1] == H && f->naxes[2] == nb && f->type == type,
			"the image is now %ux%u with %ld channels", f->rx, f->ry, f->naxes[2]);
	void *now = type == DATA_FLOAT ? (void *)f->fdata : (void *)f->data;
	cr_assert_not_null(now, "the image has no pixels any more");
	cr_expect(!memcmp(now, want, bytes), "the pixels changed");
	for (int c = 0; c < nb; c++) {
		if (type == DATA_FLOAT)
			cr_expect_eq(f->fpdata[c], f->fdata + c * W * H, "channel %d is not where it belongs", c);
		else
			cr_expect_eq(f->pdata[c], f->data + c * W * H, "channel %d is not where it belongs", c);
	}
	free(want);
	clearfits(f);
	free(f);
}

#define ALL(name) \
	Test(opencv_failure, name##_colour_float) { check(name, 3, DATA_FLOAT); } \
	Test(opencv_failure, name##_colour_16bit) { check(name, 3, DATA_USHORT); } \
	Test(opencv_failure, control_##name##_mono_float) { check(name, 1, DATA_FLOAT); } \
	Test(opencv_failure, control_##name##_mono_16bit) { check(name, 1, DATA_USHORT); }
ALL(warp_huge)
ALL(warp_refused)
ALL(resize_huge)
ALL(resize_refused)

/* what a transform that works gives, so that a fix does not disturb it */
static void moves(int nb, data_type type) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, type), 0);
	for (int c = 0; c < nb; c++)
		for (int i = 0; i < W * H; i++) {
			if (type == DATA_FLOAT)
				f->fpdata[c][i] = (c + 1) * i / 10000.f;
			else
				f->pdata[c][i] = (c + 1) * i;
		}
	Homography h = { 0 };
	cvGetEye(&h);
	h.h02 = 3.;		/* 3 pixels to the right, room for them */
	cr_assert_eq(cvTransformImage(f, W + 3, H, h, 1.f, OPENCV_NEAREST, FALSE, NULL), 0);
	cr_assert(f->rx == W + 3 && f->ry == H && f->naxes[0] == W + 3);
	for (int c = 0; c < nb; c++)
		for (int y = 0; y < H; y++)
			for (int x = 0; x < W; x++) {
				const size_t to = y * (W + 3) + x + 3;
				const int v = (c + 1) * (y * W + x);
				if (type == DATA_FLOAT)
					cr_assert_float_eq(f->fpdata[c][to], v / 10000.f, 1e-6);
				else
					cr_assert_eq(f->pdata[c][to], v);
			}
	clearfits(f);
	free(f);
}
Test(opencv_failure, control_success_colour_float) { moves(3, DATA_FLOAT); }
Test(opencv_failure, control_success_colour_16bit) { moves(3, DATA_USHORT); }
Test(opencv_failure, control_success_mono_float) { moves(1, DATA_FLOAT); }
