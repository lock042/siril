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

/* Checks that unclipstars rebuilds the core of clipped stars: a field of stars
 * of known profile is clipped, repaired and compared to the original. */

#include <criterion/criterion.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "core/siril.h"
#include "core/gui_iface.h"
#include "algos/PSF.h"
#include "filters/synthstar.h"
#include "io/image_format_fits.h"

cominfo com;
fits *gfit;

#define BACKGROUND 0.05
#define NOISE 0.0005

/* The time depends mostly on the number of stars, all the unclipped ones being
 * used to measure the profile: 25 are enough to have one of each amplitude. */
static int size = 250, spacing = 50;
#define GRID (size / spacing)

typedef struct {
	double fwhm, ratio, angle;	// ratio >= 1
	double beta;			// 0 for a gaussian
	double clip;
	int nb_channels;
	gboolean ushort;	// the input is a 16-bit image
	gboolean free_centre;	// no star at the centre
} field;

static void no_progress(double fraction, const char *msg) { }

static void init(void) {
	memset(&com, 0, sizeof com);
	com.headless = TRUE;
	com.max_thread = 2;
	com.pref.starfinder_conf.radius = 5;
	com.pref.starfinder_conf.sigma = 1.;
	com.pref.starfinder_conf.roundness = 0.5;
	com.pref.starfinder_conf.convergence = 1;
	com.pref.starfinder_conf.profile = PSF_GAUSSIAN;
	com.pref.starfinder_conf.min_beta = 1.5;
	com.pref.starfinder_conf.max_r = 1.;
	gui_iface.set_progress = no_progress;
}

TestSuite(unclip, .init = init);

/* reproducible noise */
static double gauss(unsigned int *seed) {
	double s = 0.;
	for (int i = 0; i < 12; i++) {
		*seed = *seed * 1664525u + 1013904223u;
		s += (*seed >> 8) / 16777216.;
	}
	return s - 6.;
}

/* one star out of 5 is clipped, up to 10 times above the clipping level */
static double amplitude(int n) {
	const double clipped[] = { 1.3, 2., 3.5, 6., 10. };
	if (n % 5 == 2)
		return clipped[(n / 5) % 5];
	return 0.05 + 0.6 * ((n * 37) % 100) / 100.;
}

static double colour(int channel) {
	return 1. - 0.15 * channel;
}

static void position(int n, double *x, double *y) {
	*x = (n % GRID + 0.5) * spacing + ((n * 7) % 10) / 10.;
	*y = (n / GRID + 0.5) * spacing + ((n * 3) % 10) / 10.;
}

static void make_field(const field *f, float *truth) {
	double c = cos(f->angle), s = sin(f->angle);
	double wx = f->fwhm * sqrt(f->ratio), wy = f->fwhm / sqrt(f->ratio);
	unsigned int seed = 1234;
	for (int k = 0; k < f->nb_channels; k++) {
		float *t = truth + k * size * size;
		for (int i = 0; i < size * size; i++)
			t[i] = BACKGROUND + NOISE * gauss(&seed);
		for (int n = 0; n < GRID * GRID; n++) {
			double x0, y0, A = amplitude(n) * colour(k) * f->clip;
			if (f->free_centre && n == GRID * GRID / 2)
				continue;
			position(n, &x0, &y0);
			for (int y = max(0, (int) y0 - 45); y < min(size, (int) y0 + 45); y++) {
				for (int x = max(0, (int) x0 - 45); x < min(size, (int) x0 + 45); x++) {
					double dx = x + 0.5 - x0, dy = y + 0.5 - y0;
					double u = (dx * c + dy * s) / wx, v = (-dx * s + dy * c) / wy;
					double r2 = u * u + v * v;
					t[y * size + x] += A * (f->beta > 0. ?
						pow(1. + 4. * r2 * (pow(2., 1. / f->beta) - 1.), -f->beta) : exp(-4. * M_LN2 * r2));
				}
			}
		}
	}
}

static void check_field(const field *f) {
	const size_t n = size * size, ndata = n * f->nb_channels;
	float *truth = malloc(ndata * sizeof(float)), *result = malloc(ndata * sizeof(float));
	make_field(f, truth);

	fits fit = { 0 };
	fits *pfit = &fit;
	cr_assert_eq(new_fit_image(&pfit, size, size, f->nb_channels, f->ushort ? DATA_USHORT : DATA_FLOAT), 0);
	for (size_t i = 0; i < ndata; i++) {
		float v = fminf(truth[i], f->clip);
		if (f->ushort)
			fit.data[i] = (WORD) lroundf(v * USHRT_MAX_SINGLE);
		else fit.fdata[i] = v;
	}
	cr_assert_eq(unclip_image_hook(NULL, &fit, 2), 0);
	cr_assert_eq(fit.type, DATA_FLOAT);
	cr_assert_eq(fit.bitpix, FLOAT_IMG);
	cr_assert_null(fit.data);

	// the result is divided by its maximum, use the background to undo it
	double sum = 0., sumref = 0.;
	for (size_t i = 0; i < ndata; i++) {
		result[i] = fit.fdata[i];
		if (truth[i] < 0.1 * f->clip + BACKGROUND) {
			sum += result[i];
			sumref += truth[i];
		}
	}
	double scale = sumref / sum;

	for (int k = 0; k < f->nb_channels; k++) {
		for (int s = 0; s < GRID * GRID; s++) {
			double x0, y0, top = 0., ref = 0., diff = 0., total = 0.;
			int clipped = 0;
			position(s, &x0, &y0);
			for (int y = (int) y0 - 8; y <= (int) y0 + 8; y++) {
				for (int x = (int) x0 - 8; x <= (int) x0 + 8; x++) {
					size_t i = k * n + y * size + x;
					double v = result[i] * scale - BACKGROUND, t = truth[i] - BACKGROUND;
					top = fmax(top, v);
					ref = fmax(ref, t);
					diff += fabs(v - t);
					total += t;
					if (truth[i] > f->clip)
						clipped++;
				}
			}
			double ratio = amplitude(s) * colour(k);
			// with less than 4 pixels it is not certain that a star is clipped
			if (clipped >= 4) {
				cr_expect_float_eq(top / ref, 1., 0.12, "peak of the star %d of channel %d, clipped at 1/%.1f: %f instead of %f", s, k, ratio, top, ref);
				cr_expect(diff / total < 0.1, "star %d of channel %d, clipped at 1/%.1f: difference %f", s, k, ratio, diff / total);
			} else if (clipped == 0 && !f->ushort) {
				cr_expect_float_eq(top / ref, 1., 0.01, "the star %d of channel %d is not clipped: %f instead of %f", s, k, top, ref);
			}
		}
	}
	free(truth);
	free(result);
	clearfits(&fit);
}

Test(unclip, gaussian) {
	check_field(&(field) { 4., 1., 0., 0., 1., 1, FALSE });
}

Test(unclip, moffat_elongated) {
	check_field(&(field) { 4.5, 1.25, 0.6, 3., 1., 1, FALSE });
}

Test(unclip, small_stars) {
	check_field(&(field) { 2.8, 1.1, 2., 4., 1., 1, FALSE });
}

Test(unclip, large_stars) {
	check_field(&(field) { 6.5, 1.1, 1.2, 4., 1., 1, FALSE });
}

Test(unclip, clipped_below_white) {
	check_field(&(field) { 4., 1.1, 0.3, 3.5, 0.7, 1, FALSE });
}

Test(unclip, colour) {
	check_field(&(field) { 4., 1.1, 0.3, 3.5, 1., 3, FALSE });
}

Test(unclip, ushort) {
	check_field(&(field) { 4., 1.1, 0.3, 3.5, 1., 1, TRUE });
}

/* a 16-bit image becomes a 32-bit one even if the preferences ask for 16 bits */
Test(unclip, ushort_colour_forced) {
	com.pref.force_16bit = TRUE;
	check_field(&(field) { 4., 1.1, 0.3, 3.5, 1., 3, TRUE });
	com.pref.force_16bit = FALSE;
}

/* a larger field with the same number of stars, for the wings of an object */
static void set_object_field(void) {
	size = 500;
	spacing = 100;
}

/* adds an object of profile (1 + (r / r0)²)^-beta at the centre of the image */
static void add_object(float *t, double A, double r0, double beta) {
	for (int y = 0; y < size; y++) {
		for (int x = 0; x < size; x++) {
			double dx = x + 0.5 - size / 2, dy = y + 0.5 - size / 2;
			t[y * size + x] += A * pow(1. + (dx * dx + dy * dy) / (r0 * r0), -beta);
		}
	}
}

/* The peak of a very bright star is thousands of times above the white level:
 * only its far wings are visible. The image must not be divided by this. */
Test(unclip, very_bright_star) {
	set_object_field();
	const double A = 2000., beta = 2., r0 = 4. / (2. * sqrt(sqrt(2.) - 1.));
	field f = { 4., 1., 0., beta, 1., 1, FALSE, TRUE };
	float *truth = malloc(size * size * sizeof(float));
	make_field(&f, truth);
	add_object(truth, A, r0, beta);
	fits fit = { 0 };
	fits *pfit = &fit;
	cr_assert_eq(new_fit_image(&pfit, size, size, 1, DATA_FLOAT), 0);
	for (size_t i = 0; i < size * size; i++)
		fit.fdata[i] = fminf(truth[i], 1.f);
	cr_assert_eq(unclip_image_hook(NULL, &fit, 2), 0);

	const float *row = fit.fdata + size / 2 * size, *ref = truth + size / 2 * size;
	double scale = ref[10] / row[10];
	cr_expect_float_eq(scale, 10., 0.1, "the image is divided by %f", scale);
	int nb = 0;
	for (int x = size / 2; x < size / 2 + 60; x++) {
		// in the clipped area, but not in the range that is compressed
		if (ref[x] > 1.f && ref[x] < 4.f) {
			cr_expect_float_eq(row[x] * scale / ref[x], 1., 0.15, "pixel %d: %f instead of %f", x, row[x] * scale, ref[x]);
			nb++;
		}
		if (ref[x] > 1.f)
			cr_expect(row[x] >= row[x + 1], "the profile is not decreasing at %d", x);
	}
	cr_expect(nb > 3);
	float maximum = 0.f;
	for (size_t i = 0; i < size * size; i++)
		maximum = fmaxf(maximum, fit.fdata[i]);
	cr_expect_float_eq(maximum, 1.f, 1.e-5);
	cr_expect_float_eq(row[size / 2], 1.f, 0.05, "the centre of the star is at %f", row[size / 2]);
	free(truth);
	clearfits(&fit);
}

/* The core of a galaxy is not a star, even if it is clipped */
Test(unclip, galaxy) {
	set_object_field();
	field f = { 4., 1.1, 0.3, 3.5, 1., 1, FALSE, TRUE };
	float *truth = malloc(size * size * sizeof(float));
	make_field(&f, truth);
	add_object(truth, 2., 7., 1.);
	fits fit = { 0 };
	fits *pfit = &fit;
	cr_assert_eq(new_fit_image(&pfit, size, size, 1, DATA_FLOAT), 0);
	for (size_t i = 0; i < size * size; i++)
		fit.fdata[i] = fminf(truth[i], 1.f);
	cr_assert_eq(unclip_image_hook(NULL, &fit, 2), 0);
	double scale = truth[size + 10] / fit.fdata[size + 10];
	cr_expect(scale > 5., "the stars are not repaired");
	double centre = fit.fdata[size / 2 * size + size / 2] * scale;
	cr_expect_float_eq(centre, 1., 0.05, "the centre of the galaxy is at %f", centre);
	free(truth);
	clearfits(&fit);
}

/* nothing to do if no star is clipped */
Test(unclip, unclipped_image) {
	field f = { 4., 1.1, 0.3, 3.5, 20., 1, FALSE };
	float *truth = malloc(size * size * sizeof(float));
	make_field(&f, truth);
	fits fit = { 0 };
	fits *pfit = &fit;
	cr_assert_eq(new_fit_image(&pfit, size, size, 1, DATA_FLOAT), 0);
	for (size_t i = 0; i < size * size; i++)
		truth[i] = fit.fdata[i] = truth[i] / 250.f;
	cr_assert_eq(unclip_image_hook(NULL, &fit, 2), 0);
	for (size_t i = 0; i < size * size; i++)
		cr_assert_eq(fit.fdata[i], truth[i], "pixel %zu has changed", i);
	free(truth);
	clearfits(&fit);
}
