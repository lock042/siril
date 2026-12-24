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

/* test_display_remap — the inner loops of the display, against the plainest way
 * to write them, and the quick median and MAD of the autostretch against
 * sorting. */

#include <math.h>
#include <stdlib.h>

#include <criterion/criterion.h>

#include "core/display_remap.h"
#include "core/proto.h"
#include "core/siril.h"
#include "algos/statistics.h"
#include "filters/mtf.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

TestSuite(display_remap, .init = flis_test_init_com, .fini = flis_test_cleanup_com);

#define W 611
#define H 97

static double uniform(void) { return rand() / (RAND_MAX + 1.); }
static double gaussian(void) {
	return sqrt(-2. * log(1. - uniform())) * cos(2. * G_PI * uniform());
}

/* Values out of range and NaN included */
static fits *noisy_fits(data_type type) {
	fits *f = flis_test_make_rgb_fits(W, H, 0.f, 0.f, 0.f);
	srand(5);
	for (int i = 0; i < 3 * W * H; i++)
		f->fdata[i] = i % 101 == 0 ? NAN : i % 53 == 0 ? -3.f : i % 59 == 0 ? 1e9f
			: (float)(1.2 * uniform() - 0.1);
	if (type == DATA_USHORT) {
		WORD *data = malloc(3 * W * H * sizeof(WORD));
		for (int i = 0; i < 3 * W * H; i++)
			data[i] = (WORD)(rand() & 0xFFFF);
		free(f->fdata);
		f->fdata = f->fpdata[0] = f->fpdata[1] = f->fpdata[2] = NULL;
		f->data = data;
		for (int c = 0; c < 3; c++)
			f->pdata[c] = data + (size_t)c * W * H;
		f->type = DATA_USHORT;
		f->bitpix = f->orig_bitpix = USHORT_IMG;
	}
	return f;
}

static BYTE plain(const fits *f, int c, size_t i, const display_curve *curve) {
	guint k;
	if (f->type == DATA_USHORT)
		k = f->pdata[c][i];
	else {
		const float v = f->fpdata[c][i];
		k = isnan(v) || v <= 0.f ? 0 : v >= 1.f ? curve->lut_max
			: (guint)(v * curve->lut_max + 0.5f);
	}
	const BYTE b = curve->lut[c][k];
	return curve->negative ? 255 - b : b;
}

static void check_blocks(data_type type, guint lut_max) {
	fits *f = noisy_fits(type);
	BYTE *lut[3];
	for (int c = 0; c < 3; c++) {
		lut[c] = malloc(lut_max + 1);
		for (guint i = 0; i <= lut_max; i++)
			lut[c][i] = (BYTE)((i * (c + 1)) >> 3);
	}
	static const int areas[][4] = { /* x0, y0, w, h */
		{ 0, 0, W, H }, { 13, 7, 200, 64 }, { W - 3, 0, 3, H }, { 5, H - 5, 77, 5 }, { 9, 9, 1, 1 }
	};
	for (int neg = 0; neg < 2; neg++) {
		const display_curve curve = { { lut[0], lut[1], lut[2] }, lut_max, neg };
		for (guint a = 0; a < G_N_ELEMENTS(areas); a++) {
			const int x0 = areas[a][0], y0 = areas[a][1], w = areas[a][2], h = areas[a][3];
			void *scratch = malloc(DISPLAY_BLOCK_SCRATCH(w));
			for (int mip = 0; mip < 6; mip++) {
				const int step = 1 << mip, ow = MAX(1, w >> mip), oh = MAX(1, h >> mip);
				BYTE *out = malloc(ow);
				for (int row = 0; row < oh; row++) {
					const int c = row % 3;
					display_remap_block_row(f, c, x0, y0, w, h, row, mip, &curve, scratch, out);
					for (int ox = 0; ox < ow; ox++) {
						guint sum = 0, n = 0;
						for (int y = row * step; y < MIN(h, (row + 1) * step); y++)
							for (int x = ox * step; x < MIN(w, (ox + 1) * step); x++, n++)
								sum += plain(f, c, (size_t)(H - 1 - y0 - y) * W + x0 + x, &curve);
						cr_assert_eq(out[ox], sum / n,
						             "area %u mip %d at %d,%d: got %d, expected %u",
						             a, mip, ox, row, out[ox], sum / n);
					}
				}
				free(out);
			}
			free(scratch);
		}
	}
	for (int c = 0; c < 3; c++)
		free(lut[c]);
	clearfits(f); free(f);
}

Test(display_remap, blocks_of_float)     { check_blocks(DATA_FLOAT, USHRT_MAX); }
Test(display_remap, blocks_of_float_hd)  { check_blocks(DATA_FLOAT, 1 << 20); }
Test(display_remap, blocks_of_ushort)    { check_blocks(DATA_USHORT, USHRT_MAX); }

Test(display_remap, pixels_are_packed_in_order) {
	const BYTE r[3] = { 1, 255, 0 }, g[3] = { 2, 0, 128 }, b[3] = { 3, 7, 255 };
	guint32 out[3];
	display_pack_rgb(r, g, b, out, 3);
	cr_assert_eq(out[0], 0x010203);
	cr_assert_eq(out[1], 0xFF0007);
	cr_assert_eq(out[2], 0x0080FF);
	display_pack_grey(r, out, 3);
	cr_assert_eq(out[1], 0xFFFFFF);
	cr_assert_eq(out[0], 0x010101);
}

static int cmp_double(const void *a, const void *b) {
	const double x = *(const double *)a, y = *(const double *)b;
	return (x > y) - (x < y);
}

static void sorted_median_and_mad(const fits *f, double *median, double *mad) {
	const size_t n = (size_t)f->rx * f->ry;
	double *v = malloc(n * sizeof(double));
	size_t m = 0;
	for (size_t i = 0; i < n; i++)
		if (f->fdata[i] != 0.f && !isnan(f->fdata[i]))
			v[m++] = f->fdata[i];
	qsort(v, m, sizeof(double), cmp_double);
	*median = 0.5 * (v[(m - 1) / 2] + v[m / 2]);
	for (size_t i = 0; i < m; i++)
		v[i] = fabs(v[i] - *median);
	qsort(v, m, sizeof(double), cmp_double);
	*mad = 0.5 * (v[(m - 1) / 2] + v[m / 2]);
	free(v);
}

/* From the narrow background of a deep linear stack to a stretched image */
Test(display_remap, median_and_mad_of_float) {
	static const double level[][2] = { /* background, noise */
		{ 0.0008, 0.00001 }, { 0.002, 0.0001 }, { 0.03, 0.004 }, { 0.25, 0.05 }, { 0.8, 0.01 }
	};
	for (guint k = 0; k < G_N_ELEMENTS(level); k++) {
		fits *f = flis_test_make_mono_fits(700, 500, 0.f);
		srand(k + 1);
		for (int i = 0; i < 700 * 500; i++) {
			f->fdata[i] = (float)(level[k][0] + level[k][1] * gaussian());
			if (i % 40 == 0) f->fdata[i] = (float)uniform();   /* stars */
			if (i % 9 == 0)  f->fdata[i] = 0.f;                /* no data */
			if (i % 997 == 0) f->fdata[i] = NAN;
		}
		double median, mad;
		sorted_median_and_mad(f, &median, &mad);
		for (int threads = 1; threads < 5; threads += 3) {
			float m, d;
			cr_assert(display_median_and_mad(f, 0, threads, &m, &d));
			cr_assert_float_eq(m, median, 0.02 * mad, "%g: median %g, expected %g",
			                   level[k][0], m, median);
			cr_assert_float_eq(d, mad, 0.02 * mad, "%g: MAD %g, expected %g",
			                   level[k][0], d, mad);
		}
		clearfits(f); free(f);
	}
}

/* It must say so rather than return something */
Test(display_remap, median_and_mad_that_cannot_be_told) {
	fits *f = flis_test_make_mono_fits(64, 64, 0.f);
	float m, d;
	cr_assert_not(display_median_and_mad(f, 0, 1, &m, &d), "no data");
	for (int i = 0; i < 64 * 64; i++)
		f->fdata[i] = 5.f + i;
	cr_assert_not(display_median_and_mad(f, 0, 1, &m, &d), "above 1");
	for (int i = 0; i < 64 * 64; i++)
		f->fdata[i] = -0.5f - i;
	cr_assert_not(display_median_and_mad(f, 0, 1, &m, &d), "below 0");
	clearfits(f); free(f);
}

/* 16-bit data: exactly what the statistics give */
Test(display_remap, median_and_mad_of_ushort_are_those_of_the_statistics) {
	fits *f = noisy_fits(DATA_USHORT);
	for (int c = 0; c < 3; c++) {
		for (size_t i = 0; i < W * H; i++)
			f->pdata[c][i] = i % 11 ? (WORD)(900 * (c + 1) + (f->pdata[c][i] & 127)) : 0;
		for (int even = 0; even < 2; even++) {
			if (even)
				f->pdata[c][1] = 0;
			invalidate_stats_from_fit(f);
			imstats *stat = statistics(NULL, -1, f, c, NULL, STATS_BASIC | STATS_MAD, SINGLE_THREADED);
			cr_assert_not_null(stat);
			float m, d;
			cr_assert(display_median_and_mad(f, c, 3, &m, &d));
			cr_assert_eq(m, (float)stat->median / (float)stat->normValue);
			cr_assert_eq(d, (float)stat->mad / (float)stat->normValue);
			free_stats(stat);
		}
	}
	clearfits(f); free(f);
}

/* and so the stretch is the same */
Test(display_remap, autostretch_for_display_is_the_autostretch) {
	fits *f = flis_test_make_rgb_fits(700, 500, 0.f, 0.f, 0.f);
	srand(3);
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < 700 * 500; i++)
			f->fpdata[c][i] = (float)(0.02 * (c + 1) + 0.002 * gaussian());
	for (int inverted = 0; inverted < 2; inverted++) {
		if (inverted)
			for (int i = 0; i < 3 * 700 * 500; i++)
				f->fdata[i] = 1.f - f->fdata[i];
		for (int linked = 0; linked < 2; linked++) {
			struct mtf_params quick[3], full[3];
			const int n = linked ? 1 : 3;
			invalidate_stats_from_fit(f);
			cr_assert_eq(find_midtones_balance_for_display(f, linked,
			             AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, quick), 0);
			cr_assert_eq(linked ? find_linked_midtones_balance_default(f, full)
			                    : find_unlinked_midtones_balance_default(f, full), 0);
			for (int c = 0; c < n; c++) {
				cr_assert_float_eq(quick[c].shadows, full[c].shadows, 1e-4);
				cr_assert_float_eq(quick[c].midtones, full[c].midtones, 1e-4);
				cr_assert_float_eq(quick[c].highlights, full[c].highlights, 1e-4);
			}
		}
	}
	clearfits(f); free(f);
}
