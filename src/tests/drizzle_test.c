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
 *
 * Siril is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Siril. If not, see <http://www.gnu.org/licenses/>.
 */

/* Levels and weights of the drizzle kernels, and the pixel map. */

#include <criterion/criterion.h>
#include <math.h>
#include <string.h>

#include "core/siril.h"
#include "core/siril_alloc.h"
#include "drizzle/cdrizzlebox.h"
#include "drizzle/cdrizzlemap.h"
#include "drizzle/cdrizzleutil.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

#define W 80
#define H 60

static const float scales[] = { 0.5f, 1.f, 1.5f, 2.f, 3.f };

static fits float_image(int rx, int ry, int nb) {
	fits f = { 0 };
	f.rx = f.naxes[0] = rx;
	f.ry = f.naxes[1] = ry;
	f.naxes[2] = nb;
	f.type = DATA_FLOAT;
	f.fdata = calloc((size_t)rx * ry * nb, sizeof(float));
	cr_assert_not_null(f.fdata);
	return f;
}

/* Drizzle with a rotation of 3 degrees and a shift */
static void drizzle(fits *in, enum e_kernel_t kernel, float scale, float pixfrac, gboolean cfa,
		double shift, fits *out, fits *counts) {
	const double a = 3. * M_PI / 180., cx = (W - 1) / 2., cy = (H - 1) / 2.;
	Homography h = { 0 };
	h.h00 = cos(a); h.h01 = -sin(a);
	h.h10 = sin(a); h.h11 = cos(a);
	h.h22 = 1.;
	h.h02 = cx - h.h00 * cx - h.h01 * cy + shift;
	h.h12 = cy - h.h10 * cx - h.h11 * cy + .2;

	const int rx = (int)roundf(W * scale), ry = (int)roundf(H * scale);
	*out = float_image(rx, ry, cfa ? 3 : 1);
	*counts = float_image(rx, ry, cfa ? 3 : 1);

	struct driz_error_t error = { 0 };
	struct driz_param_t p;
	imgmap_t map = { .rx = W, .ry = H };
	driz_param_init(&p);
	driz_error_init(&error);
	p.error = &error;
	p.kernel = kernel;
	p.scale = scale;
	p.pixel_fraction = pixfrac;
	p.xmin = p.ymin = 0;
	p.xmax = W - 1;
	p.ymax = H - 1;
	p.threads = 1;
	p.pixmap = &map;
	if (cfa) {
		const BYTE rggb[4] = { 0, 1, 1, 2 };
		memcpy(p.cfa, rggb, sizeof(rggb));
		p.cfadim = 2;
	}
	p.data = in;
	p.output_data = out;
	p.output_counts = counts;
	cr_assert_eq(map_image_coordinates_h(in, h, &map, rx, ry, scale, NULL, 1), 0);
	cr_assert_eq(dobox(&p), 0, "%s", error.last_message);
	siril_free(map.xmap);
}

static double mean_weight(const fits *counts, float scale) {
	double sum = 0.;
	int nb = 0;
	for (int y = 20 * scale; y < 40 * scale; y++) {
		for (int x = 20 * scale; x < 60 * scale; x++) {
			sum += counts->fdata[y * counts->rx + x];
			nb++;
		}
	}
	return sum / nb;
}

/* The levels are the same as in the input at any scale, edges included */
Test(drizzle, levels) {
	fits in = float_image(W, H, 1);
	for (int i = 0; i < W * H; i++)
		in.fdata[i] = 0.1f;
	for (int k = 0; k < kernel_LAST; k++) {
		for (int cfa = 0; cfa <= !is_lanczos_kernel(k); cfa++) {
			for (int s = 0; s < G_N_ELEMENTS(scales); s++) {
				fits out, counts;
				drizzle(&in, k, scales[s], 1.f, cfa, .3, &out, &counts);
				size_t covered = 0, nb = (size_t)out.rx * out.ry * out.naxes[2];
				for (size_t i = 0; i < nb; i++) {
					if (counts.fdata[i] == 0.f) {
						cr_assert_eq(out.fdata[i], 0.f);
						continue;
					}
					covered++;
					cr_assert_float_eq(out.fdata[i], 0.1f, 1e-5, "kernel %d scale %g cfa %d: %g",
							k, scales[s], cfa, out.fdata[i]);
				}
				// the point kernel covers 1/9 of the pixels at 3x, a third of that per CFA channel
				cr_assert_gt(covered, nb / 40);
				free(out.fdata);
				free(counts.fdata);
			}
		}
	}
	free(in.fdata);
}

/* The weights of the kernels are comparable: one input pixel has a total weight of 1 */
Test(drizzle, weights) {
	fits in = float_image(W, H, 1);
	for (int i = 0; i < W * H; i++)
		in.fdata[i] = 0.1f;
	const float fractions[] = { 0.7f, 1.f };
	for (int s = 0; s < G_N_ELEMENTS(scales); s++) {
		for (int f = 0; f < 2; f++) {
			double weights[2];
			for (int k = 0; k < 2; k++) {
				fits out, counts;
				drizzle(&in, k ? kernel_turbo : kernel_square, scales[s], fractions[f], FALSE, .3, &out, &counts);
				weights[k] = mean_weight(&counts, scales[s]);
				free(out.fdata);
				free(counts.fdata);
			}
			const double expected = 1. / (scales[s] * scales[s]);
			cr_assert_float_eq(weights[0], expected, 0.02 * expected, "square, scale %g: %g", scales[s], weights[0]);
			cr_assert_float_eq(weights[1], expected, 0.02 * expected, "turbo, scale %g: %g", scales[s], weights[1]);
		}
	}
	free(in.fdata);
}

/* The Lanczos kernels do not give values far from the input, with noise, at the edges
 * and around missing data */
Test(drizzle, lanczos_range) {
	fits in = float_image(W, H, 1);
	srand(1);
	for (int y = 0; y < H; y++) {
		for (int x = 0; x < W; x++) {
			gboolean hole = (x >= 30 && x < 37 && y >= 20 && y < 31) || (x == 60 && y == 40);
			in.fdata[y * W + x] = hole ? 0.f : 0.1f + 0.01f * ((float)rand() / RAND_MAX - 0.5f);
		}
	}
	for (int k = kernel_lanczos2; k <= kernel_lanczos3; k++) {
		for (int s = 0; s < G_N_ELEMENTS(scales); s++) {
			fits out, counts;
			drizzle(&in, k, scales[s], 1.f, FALSE, .3, &out, &counts);
			size_t nb = (size_t)out.rx * out.ry;
			for (size_t i = 0; i < nb; i++) {
				cr_assert_geq(counts.fdata[i], 0.f);
				if (counts.fdata[i] == 0.f)
					cr_assert_eq(out.fdata[i], 0.f);
				else cr_assert_float_eq(out.fdata[i], 0.1f, 0.05, "kernel %d scale %g: %g", k, scales[s], out.fdata[i]);
			}
			free(out.fdata);
			free(counts.fdata);
		}
	}
	free(in.fdata);
}

/* An image out of the output frame is not an error */
Test(drizzle, no_overlap) {
	fits in = float_image(W, H, 1);
	for (int i = 0; i < W * H; i++)
		in.fdata[i] = 0.1f;
	for (int k = 0; k < kernel_LAST; k++) {
		fits out, counts;
		drizzle(&in, k, 1.f, 1.f, FALSE, 1000., &out, &counts);
		for (int i = 0; i < out.rx * out.ry; i++)
			cr_assert_eq(counts.fdata[i], 0.f);
		free(out.fdata);
		free(counts.fdata);
	}
	free(in.fdata);
}

/* With a distortion map, the result does not depend on the number of threads */
Test(drizzle, distortion_map_threads) {
	fits in = float_image(W, H, 1);
	float *xmap = malloc(W * H * sizeof(float)), *ymap = malloc(W * H * sizeof(float));
	for (int y = 0; y < H; y++) {
		for (int x = 0; x < W; x++) {
			xmap[y * W + x] = x + 1e-4f * x * y;
			ymap[y * W + x] = y - 1e-4f * x * x;
		}
	}
	disto_data disto = { .dtype = DISTO_MAP_S2D, .xmap = xmap, .ymap = ymap };
	Homography h = { 0 };
	h.h00 = h.h11 = .99; h.h01 = -.05; h.h10 = .05; h.h02 = 3.; h.h12 = -2.; h.h20 = 1e-5; h.h22 = 1.;
	imgmap_t maps[2] = { { .rx = W, .ry = H }, { .rx = W, .ry = H } };
	for (int i = 0; i < 2; i++)
		cr_assert_eq(map_image_coordinates_h(&in, h, &maps[i], 2 * W, 2 * H, 2.f, &disto, i ? 4 : 1), 0);
	cr_assert_eq(memcmp(maps[0].xmap, maps[1].xmap, W * H * sizeof(float)), 0);
	cr_assert_eq(memcmp(maps[0].ymap, maps[1].ymap, W * H * sizeof(float)), 0);
	cr_assert_neq(maps[0].xmap[1], maps[0].xmap[W + 1]);
	for (int i = 0; i < 2; i++)
		siril_free(maps[i].xmap);
	free(xmap);
	free(ymap);
	free(in.fdata);
}
