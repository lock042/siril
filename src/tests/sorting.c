/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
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

#include <stdlib.h>
#include <time.h>

#include <criterion/criterion.h>

#include "algos/PSF.h"
#include "algos/sorting.h"
#include "algos/statistics.h"
#include "core/siril.h"
#include "core/proto.h"
#include "io/image_format_fits.h"

/* This program tests the new implementation of the quickselect from Emmanuel
 * and the old from statistics.
 * It compares the results with the quicksort*/

#define NBTRIES 200	// for result checking, unit test of implementations

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

double median_from_sorted_array(WORD *arr, int size)
{
	if (size % 2)
		return arr[(size-1)/2];
	int sum = (int)arr[(size-1)/2] + (int)arr[size/2];
	return (double)sum/2.0;
}

int compare_median_algos(int datasize, int threads)
{
	WORD *data, *data_backup;
	double result_qsel1, result_qsel2, result_qsort;
	int i, retval = 0;

	data = malloc(datasize * sizeof(WORD));
	data_backup = malloc(datasize * sizeof(WORD));
	for (i=0; i<datasize; i++) {
		int val = rand() % USHRT_MAX;
		data[i] = (WORD)val;
		data_backup[i] = (WORD)val;
	}

	quicksort_s(data, datasize);
	result_qsort = median_from_sorted_array(data, datasize);
	memcpy(data_backup, data, datasize * sizeof(WORD));

	result_qsel1 = quickmedian(data, datasize);
	memcpy(data_backup, data, datasize * sizeof(WORD));

	result_qsel2 = histogram_median(data, datasize, threads);
	memcpy(data_backup, data, datasize * sizeof(WORD));

	if (result_qsel1 != result_qsort || result_qsel2 != result_qsort) {
		cr_log_error("got %g (quickmedian), %g (histogram_median) and %g (qsort)\n",
					 result_qsel1, result_qsel2, result_qsort);
		retval = 1;
	}

	free(data);
	free(data_backup);
	return retval;
}

void common_setup()
{
	srand(time(NULL));
	com.max_thread = g_get_num_processors();
}

TestSuite(Sorting, .init=common_setup);

Test(Sorting, Median)
{
	int size = 1;
	for (int i = 0; i < NBTRIES; i++, size++) {
		cr_assert(compare_median_algos(size, 1) == 0, "Failed at size=%u", size);
	}

	for (int i = 0; i < NBTRIES; i++, size++) {
		cr_assert(compare_median_algos(size, 2) == 0, "Failed at size=%u", size);
	}
}

/* The MAD must not depend on which median is used for the number of values */
Test(Sorting, MadUshort)
{
	static const int levels[] = { 1, 3, 50, USHRT_MAX };
	WORD data[600], sorted[600];
	for (int size = 1; size <= 600; size++) {
		for (int l = 0; l < 4; l++) {
			for (int i = 0; i < size; i++)
				sorted[i] = data[i] = (WORD)(rand() % levels[l]);
			quicksort_s(sorted, size);
			const double median = median_from_sorted_array(sorted, size);
			const int centre = round_to_int(median);
			for (int i = 0; i < size; i++)
				sorted[i] = (WORD)abs(data[i] - centre);
			quicksort_s(sorted, size);
			const float expected = (float)median_from_sorted_array(sorted, size);
			const float mad = siril_stats_ushort_mad(data, size, median, SINGLE_THREADED);
			cr_assert(mad == expected, "size=%d levels=%d: got %g, expected %g",
					size, levels[l], mad, expected);
		}
	}
}

/* Areas are given from the top of the image, but rows are stored from the
 * bottom.  The robust median has to look at the same pixels as statistics(). */
#define AREA_RX 12
#define AREA_RY 16
Test(Statistics, RobustMedianArea) {
	WORD wdata[AREA_RX * AREA_RY];
	float fdata[AREA_RX * AREA_RY];
	rectangle area = { .x = 3, .y = 2, .w = 5, .h = 4 };
	for (int y = 0; y < AREA_RY; y++) {
		for (int x = 0; x < AREA_RX; x++) {
			int from_top = AREA_RY - 1 - y;
			gboolean inside = x >= area.x && x < area.x + area.w &&
				from_top >= area.y && from_top < area.y + area.h;
			wdata[y * AREA_RX + x] = inside ? 1000 : 5000;
			fdata[y * AREA_RX + x] = inside ? 0.1f : 0.5f;
		}
	}
	com.max_thread = 1;

	fits fit = { 0 };
	fit.rx = fit.naxes[0] = AREA_RX;
	fit.ry = fit.naxes[1] = AREA_RY;
	fit.naxes[2] = 1;
	fit.naxis = 2;
	gfit = &fit;

	fit.type = DATA_USHORT;
	fit.bitpix = fit.orig_bitpix = USHORT_IMG;
	fit.data = fit.pdata[0] = fit.pdata[1] = fit.pdata[2] = wdata;
	imstats *stat = statistics(NULL, -1, &fit, 0, &area, STATS_BASIC, SINGLE_THREADED);
	cr_assert(stat);
	cr_expect_float_eq(stat->median, 1000., 1e-6);
	free_stats(stat);
	cr_expect_float_eq(robust_median_w(&fit, &area, 0, 0.f, 65535.f), 1000., 1.,
			"16-bit: the median is not that of the area");

	fit.type = DATA_FLOAT;
	fit.bitpix = fit.orig_bitpix = FLOAT_IMG;
	fit.fdata = fit.fpdata[0] = fit.fpdata[1] = fit.fpdata[2] = fdata;
	stat = statistics(NULL, -1, &fit, 0, &area, STATS_BASIC, SINGLE_THREADED);
	cr_assert(stat);
	cr_expect_float_eq(stat->median, 0.1, 1e-4);
	free_stats(stat);
	cr_expect_float_eq(robust_median_f(&fit, &area, 0, 0.f, 1.f), 0.1, 1e-3,
			"32-bit: the median is not that of the area");
}

/* The selection is on the canvas of a layered image: it can be outside the
 * active layer, which the tools must refuse without reading or writing there. */
Test(Statistics, AreaOutsideTheImage) {
	com.max_thread = 1;
	static const rectangle outside[] = {
		{ 2000, 3000, 5, 4 }, { 10, 2, 5, 4 }, { 3, 14, 5, 4 }, { -1, 2, 5, 4 },
		{ 3, -3, 5, 4 }, { 0, 0, AREA_RX + 1, AREA_RY }, { 0, 0, AREA_RX, AREA_RY + 1 } };
	const rectangle inside = { AREA_RX - 5, AREA_RY - 4, 5, 4 };
	for (int type = 0; type < 2; type++) {
		fits *fit = NULL;
		cr_assert_eq(new_fit_image(&fit, AREA_RX, AREA_RY, 1, type ? DATA_FLOAT : DATA_USHORT), 0);
		gfit = fit;
		const size_t n = AREA_RX * AREA_RY;
		for (size_t i = 0; i < n; i++)
			if (type) fit->fdata[i] = 0.1f; else fit->data[i] = 1000;
		for (size_t k = 0; k < G_N_ELEMENTS(outside); k++) {
			rectangle area = outside[k];
			cr_expect_null(statistics(NULL, -1, fit, 0, &area, STATS_BASIC, SINGLE_THREADED), "area %zu", k);
			double roundness;
			cr_expect_eq(psf_get_fwhm(fit, 0, &area, &roundness), 0.0, "area %zu", k);
			cr_expect_neq(fill(fit, 7, &area), 0, "area %zu", k);
		}
		for (size_t i = 0; i < n; i++)
			cr_assert(type ? fit->fdata[i] == 0.1f : fit->data[i] == 1000, "pixel %zu was changed", i);
		cr_expect_eq(fill(fit, 7, &inside), 0);
		cr_expect(type ? fit->fdata[AREA_RX - 1] != 0.1f : fit->data[AREA_RX - 1] == 7);
		gfit = NULL;
		clearfits(fit);
		free(fit);
	}
}
