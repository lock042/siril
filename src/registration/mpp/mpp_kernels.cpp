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

#include <algorithm>
#include <cmath>
#include <vector>

#include "registration/mpp/mpp_kernels_priv.hpp"

/* Plain loops marked for vectorisation by the compiler, whatever the target.
 * Inner loops run over a fixed count of 8 where possible, which suits 4 and 8
 * float registers alike. */

namespace mpp {

namespace {

constexpr int TABLE_STEPS = 1024;

struct LanczosTable {
	float w[TABLE_STEPS + 1][8];
	LanczosTable() {
		for (int i = 0; i <= TABLE_STEPS; ++i)
			lanczos4_weights((double) i / TABLE_STEPS, w[i]);
	}
};

const LanczosTable &lanczos_table() {
	static const LanczosTable table;
	return table;
}

}  // namespace

void lanczos4_weights(double f, float w[8]) {
	// pi is not standard C++ and MinGW leaves it out with -std=c++17
	constexpr double pi = 3.14159265358979323846;
	double v[8], sum = 0.0;
	for (int k = 0; k < 8; ++k) {
		const double d = f + 3.0 - k;
		if (std::abs(d) < 1e-9)
			v[k] = 1.0;
		else if (std::abs(d) >= 4.0)
			v[k] = 0.0;
		else
			v[k] = 4.0 * std::sin(pi * d) * std::sin(pi * d / 4.0)
			     / (pi * pi * d * d);
		sum += v[k];
	}
	for (int k = 0; k < 8; ++k)
		w[k] = (float) (v[k] / sum);
}

void lanczos4_shift_add(const float *src, size_t src_step, int rows, int cols,
                        int channels, double x0, double y0,
                        float *dst, size_t dst_step, int w, int h, float weight) {
	if (w <= 0 || h <= 0 || rows <= 0 || cols <= 0)
		return;
	const int xi = (int) std::floor(x0), yi = (int) std::floor(y0);
	float kx[8], ky[8];
	lanczos4_weights(x0 - xi, kx);
	lanczos4_weights(y0 - yi, ky);
	for (float &k : ky)
		k *= weight;

	const int first = xi - 3, needed = w + 7;   /* source columns read */
	const bool pad = first < 0 || first + needed > cols;
	const size_t len = (size_t) w * channels;
	thread_local std::vector<float> lines, padded;
	lines.resize(len * (h + 7));
	if (pad)
		padded.resize((size_t) needed * channels);

	for (int j = 0; j < h + 7; ++j) {
		const float *row = src + (size_t) std::clamp(yi - 3 + j, 0, rows - 1) * src_step;
		const float *start;
		if (pad) {
			for (int i = 0; i < needed; ++i) {
				const float *p = row + (size_t) std::clamp(first + i, 0, cols - 1) * channels;
				for (int c = 0; c < channels; ++c)
					padded[(size_t) i * channels + c] = p[c];
			}
			start = padded.data();
		} else {
			start = row + (size_t) first * channels;
		}
		const float *in[8];
		for (int t = 0; t < 8; ++t)
			in[t] = start + t * channels;
		float *out = &lines[j * len];
#ifdef _OPENMP
#pragma omp simd
#endif
		for (size_t i = 0; i < len; ++i)
			out[i] = in[0][i] * kx[0] + in[1][i] * kx[1]
			       + in[2][i] * kx[2] + in[3][i] * kx[3]
			       + in[4][i] * kx[4] + in[5][i] * kx[5]
			       + in[6][i] * kx[6] + in[7][i] * kx[7];
	}
	for (int j = 0; j < h; ++j) {
		const float *in[8];
		for (int t = 0; t < 8; ++t)
			in[t] = &lines[(j + t) * len];
		float *out = dst + j * dst_step;
#ifdef _OPENMP
#pragma omp simd
#endif
		for (size_t i = 0; i < len; ++i)
			out[i] += in[0][i] * ky[0] + in[1][i] * ky[1]
			        + in[2][i] * ky[2] + in[3][i] * ky[3]
			        + in[4][i] * ky[4] + in[5][i] * ky[5]
			        + in[6][i] * ky[6] + in[7][i] * ky[7];
	}
}

void lanczos4_sample_row(const float *const *planes, int channels, size_t step,
                         int rows, int cols, const float *mapx, const float *mapy,
                         float *const *out, int n) {
	const LanczosTable &table = lanczos_table();
	const float xmax = (float) (cols - 1), ymax = (float) (rows - 1);
	for (int i = 0; i < n; ++i) {
		/* Written so that a NaN becomes 0. */
		float x = mapx[i] > 0.f ? mapx[i] : 0.f;
		float y = mapy[i] > 0.f ? mapy[i] : 0.f;
		if (x > xmax) x = xmax;
		if (y > ymax) y = ymax;
		const int xi = (int) x, yi = (int) y;
		const float *kx = table.w[(int) ((x - xi) * TABLE_STEPS + 0.5f)];
		const float *ky = table.w[(int) ((y - yi) * TABLE_STEPS + 0.5f)];
		const ptrdiff_t origin = (ptrdiff_t) (yi - 3) * (ptrdiff_t) step + xi - 3;
		for (int c = 0; c < channels; ++c) {
			const float *p = planes[c] + origin;
			float sum = 0.f;
#ifdef _OPENMP
#pragma omp simd reduction(+:sum)
#endif
			for (int k = 0; k < 8; ++k)
				sum += kx[k] * (p[k] * ky[0] + p[k + step] * ky[1]
				              + p[k + 2 * step] * ky[2] + p[k + 3 * step] * ky[3]
				              + p[k + 4 * step] * ky[4] + p[k + 5 * step] * ky[5]
				              + p[k + 6 * step] * ky[6] + p[k + 7 * step] * ky[7]);
			out[c][i] = sum;
		}
	}
}

void correlation_sums(const float *img, size_t img_step,
                      const float *tmpl, size_t tmpl_step, int w, int h,
                      int nx, int ny, CorrSums *out) {
	for (int j = 0; j < ny; ++j) {
		for (int i = 0; i < nx; ++i) {
			double it = 0.0, si = 0.0, ii = 0.0;
			/* Four rows at a time, as the lanes of the vector registers have
			 * to be added together at the end of each loop over x. Partial
			 * sums are in single precision, totals in double. */
			int y = 0;
			for (; y + 4 <= h; y += 4) {
				const float *t0 = tmpl + y * tmpl_step, *t1 = t0 + tmpl_step;
				const float *t2 = t1 + tmpl_step, *t3 = t2 + tmpl_step;
				const float *p0 = img + (y + j) * img_step + i, *p1 = p0 + img_step;
				const float *p2 = p1 + img_step, *p3 = p2 + img_step;
				float a = 0.f, b = 0.f, c = 0.f;
#ifdef _OPENMP
#pragma omp simd reduction(+:a,b,c)
#endif
				for (int x = 0; x < w; ++x) {
					a += t0[x] * p0[x] + t1[x] * p1[x] + t2[x] * p2[x] + t3[x] * p3[x];
					b += p0[x] + p1[x] + p2[x] + p3[x];
					c += p0[x] * p0[x] + p1[x] * p1[x] + p2[x] * p2[x] + p3[x] * p3[x];
				}
				it += (double) a;
				si += (double) b;
				ii += (double) c;
			}
			for (; y < h; ++y) {
				const float *t = tmpl + y * tmpl_step;
				const float *p = img + (y + j) * img_step + i;
				for (int x = 0; x < w; ++x) {
					it += (double) t[x] * p[x];
					si += (double) p[x];
					ii += (double) p[x] * p[x];
				}
			}
			out[j * nx + i] = {it, si, ii};
		}
	}
}

}  // namespace mpp
