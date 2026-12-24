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

#include <math.h>
#include <string.h>

#include "core/siril.h"
#include "core/proto.h"
#include "core/display_remap.h"

#ifdef _OPENMP
#include <omp.h>
#define OMP_SIMD _Pragma("omp simd")
#else
#define OMP_SIMD
#endif

/* The table lookups are not vectorised, but the rest is, provided that it is
 * in loops of its own. */
#define CHUNK 512

void display_remap_row(const fits *fit, int chan, size_t start, size_t n,
		const display_curve *curve, BYTE *restrict out) {
	const BYTE *lut = curve->lut[chan];
	if (fit->type == DATA_USHORT) {
		const WORD *in = fit->pdata[chan] + start;
		for (size_t i = 0; i < n; i++)
			out[i] = lut[in[i]];
	} else {
		const float *in = fit->fpdata[chan] + start;
		const float max = (float)curve->lut_max;
		gint32 idx[CHUNK];
		for (size_t done = 0; done < n; done += CHUNK) {
			const int m = (int)min(CHUNK, n - done);
			OMP_SIMD
			for (int i = 0; i < m; i++) {
				float v = in[done + i] * max + 0.5f;
				v = v > 0.f ? v : 0.f;	// and so is a NaN
				v = v < max ? v : max;
				idx[i] = (gint32)v;
			}
			for (int i = 0; i < m; i++)
				out[done + i] = lut[idx[i]];
		}
	}
	if (curve->negative) {
		OMP_SIMD
		for (size_t i = 0; i < n; i++)
			out[i] = UCHAR_MAX - out[i];
	}
}

void display_pack_grey(const BYTE *restrict v, guint32 *restrict out, size_t n) {
	OMP_SIMD
	for (size_t i = 0; i < n; i++)
		out[i] = (guint32)v[i] * 0x010101u;
}

void display_pack_rgb(const BYTE *restrict r, const BYTE *restrict g,
		const BYTE *restrict b, guint32 *restrict out, size_t n) {
	OMP_SIMD
	for (size_t i = 0; i < n; i++)
		out[i] = (guint32)r[i] << 16 | (guint32)g[i] << 8 | (guint32)b[i];
}

void display_remap_block_row(const fits *fit, int chan, int x0, int y0, int w, int h,
		int row, int mip, const display_curve *curve, void *scratch, BYTE *restrict out) {
	const int step = 1 << mip;
	const int first = row * step;
	const int rows = min(step, h - first);
	const size_t img_w = fit->rx;
	/* display row y is image row ry - 1 - y */
	const size_t start = (size_t)(fit->ry - 1 - y0 - first) * img_w + x0;
	if (mip == 0) {
		display_remap_row(fit, chan, start, w, curve, out);
		return;
	}

	guint32 *restrict sum = scratch;
	guint32 *restrict half = sum + w;
	BYTE *restrict line = (BYTE *)(half + w);
	memset(sum, 0, w * sizeof(guint32));
	for (int y = 0; y < rows; y++) {
		display_remap_row(fit, chan, start - y * img_w, w, curve, line);
		OMP_SIMD
		for (int x = 0; x < w; x++)
			sum[x] += line[x];
	}

	if (w < step) {
		guint32 total = 0;
		for (int x = 0; x < w; x++)
			total += sum[x];
		out[0] = (BYTE)(total / (guint32)(w * rows));
		return;
	}
	int n = w;
	for (int i = 0; i < mip; i++) {
		n >>= 1;
		guint32 *restrict to = half;
		const guint32 *restrict from = sum;
		OMP_SIMD
		for (int x = 0; x < n; x++)
			to[x] = from[2 * x] + from[2 * x + 1];
		half = sum;
		sum = to;
	}
	if (rows == step) {
		OMP_SIMD
		for (int x = 0; x < n; x++)
			out[x] = (BYTE)(sum[x] >> (2 * mip));
	} else {
		const guint32 count = (guint32)(step * rows);
		for (int x = 0; x < n; x++)
			out[x] = (BYTE)(sum[x] / count);
	}
}

/************************* median and MAD *************************/

static void count_values(const fits *fit, int chan, int threads, guint32 *histo, int nbins,
		int (*fill)(const fits *, int, size_t, size_t, guint32 *)) {
	const size_t n = (size_t)fit->rx * fit->ry;
#ifdef _OPENMP
	/* each thread has a table to clear and to add up */
	threads = max(1, min(threads, (int)(n / (4 * (size_t)nbins)) + 1));
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
	{
		int t = 0, nt = 1;
#ifdef _OPENMP
		t = omp_get_thread_num();
		nt = omp_get_num_threads();
#endif
		guint32 *own = nt == 1 ? histo : g_new0(guint32, nbins);
		fill(fit, chan, n * t / nt, n * (t + 1) / nt, own);
		if (nt > 1) {
#ifdef _OPENMP
#pragma omp critical (display_histogram)
#endif
			for (int i = 0; i < nbins; i++)
				histo[i] += own[i];
			g_free(own);
		}
	}
}

static int fill_ushort(const fits *fit, int chan, size_t from, size_t to, guint32 *histo) {
	const WORD *in = fit->pdata[chan];
	for (size_t i = from; i < to; i++)
		histo[in[i]]++;
	return 0;
}

/* Floats are counted by their first bits, i.e. in bins whose width is
 * proportional to the value: BINS_PER_OCTAVE of them between 2^-k and
 * 2^-(k-1).  The background of a linear image can be very narrow and close to
 * 0, where bins of the same width everywhere would be too coarse. */
#define OCTAVE_BITS 13
#define OCTAVES 20
#define BINS_PER_OCTAVE (1 << OCTAVE_BITS)
#define FLOAT_BINS (OCTAVES * BINS_PER_OCTAVE)
#define SHIFT (23 - OCTAVE_BITS)
/* 2^-OCTAVES; what is smaller goes to the first bin of the table, what is 1 or
 * more to the last, zeros and NaN to the one after */
#define FIRST_BITS ((127 - OCTAVES) << 23)
#define BELOW 0
#define ABOVE (FLOAT_BINS + 1)
#define IGNORED (FLOAT_BINS + 2)

static int fill_float(const fits *fit, int chan, size_t from, size_t to, guint32 *histo) {
	const float *in = fit->fpdata[chan];
	gint32 idx[CHUNK];
	for (size_t i = from; i < to; i += CHUNK) {
		const int m = (int)min(CHUNK, to - i);
		gint32 bits[CHUNK];
		memcpy(bits, in + i, m * sizeof(float));
		OMP_SIMD
		for (int j = 0; j < m; j++) {
			/* As integers, positive floats compare like floats, and the
			 * negative ones are negative.  NaN are above infinity. */
			const gint32 b = bits[j], mag = b & 0x7fffffff;
			gint32 k = ((gint32)((guint32)b - FIRST_BITS) >> SHIFT) + 1;
			k = b < FIRST_BITS ? BELOW : k;
			k = b >= (127 << 23) ? ABOVE : k;
			k = (mag == 0) | (mag > 0x7f800000) ? IGNORED : k;
			idx[j] = k;
		}
		for (int j = 0; j < m; j++)
			histo[idx[j]]++;
	}
	return 0;
}

/* Lower edge of bin i >= 1 */
static double bin_edge(int i) {
	union { gint32 i; float f; } v = { .i = ((i - 1) << SHIFT) + FIRST_BITS };
	return v.f;
}

/* Number of values below v; cum[i] is the count of those before bin i */
static double count_below(const guint64 *cum, double v) {
	if (v <= bin_edge(1))
		return v <= 0. ? 0. : cum[1] * v / bin_edge(1);
	if (v >= 1.)
		return cum[ABOVE];
	union { float f; gint32 i; } u = { .f = (float)v };
	const int i = min(((u.i - FIRST_BITS) >> SHIFT) + 1, FLOAT_BINS);
	const double lo = bin_edge(i), hi = bin_edge(i + 1);
	return cum[i] + (cum[i + 1] - cum[i]) * CLAMP((v - lo) / (hi - lo), 0., 1.);
}

static gboolean median_and_mad_float(const fits *fit, int chan, int threads,
		float *median, float *mad) {
	guint32 *histo = g_new0(guint32, IGNORED + 1);
	guint64 *cum = g_new(guint64, IGNORED + 1);
	count_values(fit, chan, threads, histo, IGNORED + 1, fill_float);
	cum[0] = 0;
	for (int i = 0; i < IGNORED; i++)
		cum[i + 1] = cum[i] + histo[i];
	const guint64 total = cum[IGNORED];
	const double half = total * 0.5;
	/* the values that were not told apart must not matter */
	gboolean ok = total > 0 && cum[1] < half && histo[ABOVE] < half;
	if (ok) {
		int lo = 1, hi = FLOAT_BINS;	// the bin the median is in
		while (lo < hi) {
			const int mid = (lo + hi) / 2;
			if (cum[mid + 1] >= half) hi = mid;
			else lo = mid + 1;
		}
		const double a = bin_edge(lo), b = bin_edge(lo + 1);
		const double m = a + (b - a) * (half - cum[lo]) / histo[lo];

		/* half of the values are within the MAD of the median */
		double d0 = 0., d1 = 1.;
		for (int i = 0; i < 40; i++) {
			const double d = 0.5 * (d0 + d1);
			if (count_below(cum, m + d) - count_below(cum, m - d) >= half) d1 = d;
			else d0 = d;
		}
		*median = (float)m;
		*mad = (float)d1;
		/* below 0 or above 1, count_below() does not know */
		ok = (m - d1 >= 0. || cum[1] == 0) && (m + d1 <= 1. || histo[ABOVE] == 0);
	}
	g_free(cum);
	g_free(histo);
	return ok;
}

/* Mean of the two middle values, or the middle one */
static double middle_of(const guint32 *histo, int nbins, guint64 total) {
	guint64 count = 0;
	int i = 0;
	while (i < nbins && count + histo[i] <= (total - 1) / 2)
		count += histo[i++];
	int j = i;
	while (j < nbins && count + histo[j] <= total / 2)
		count += histo[j++];
	return 0.5 * (i + j);
}

static gboolean median_and_mad_ushort(const fits *fit, int chan, int threads,
		float *median, float *mad) {
	const float norm = fit->orig_bitpix == BYTE_IMG ? UCHAR_MAX_SINGLE : USHRT_MAX_SINGLE;
	guint32 *histo = g_new0(guint32, USHRT_MAX + 1);
	count_values(fit, chan, threads, histo, USHRT_MAX + 1, fill_ushort);
	histo[0] = 0;
	const guint64 total = (guint64)fit->rx * fit->ry;
	guint64 good = 0;
	for (int i = 1; i <= USHRT_MAX; i++)
		good += histo[i];
	if (good > 0 && good <= total) {
		const double m = middle_of(histo, USHRT_MAX + 1, good);
		const int center = round_to_int(m);	// like siril_stats_ushort_mad()
		guint32 *dev = g_new0(guint32, USHRT_MAX + 1);
		for (int i = 1; i <= USHRT_MAX; i++)
			dev[abs(i - center)] += histo[i];
		*median = (float)m / norm;
		*mad = (float)middle_of(dev, USHRT_MAX + 1, good) / norm;
		g_free(dev);
	}
	g_free(histo);
	return good > 0;
}

gboolean display_median_and_mad(const fits *fit, int chan, int threads,
		float *median, float *mad) {
	if (fit->type == DATA_USHORT)
		return median_and_mad_ushort(fit, chan, threads, median, mad);
	if (fit->type == DATA_FLOAT)
		return median_and_mad_float(fit, chan, threads, median, mad);
	return FALSE;
}
