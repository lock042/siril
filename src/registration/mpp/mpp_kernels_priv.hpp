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
#ifndef SRC_REGISTRATION_MPP_KERNELS_PRIV_HPP_
#define SRC_REGISTRATION_MPP_KERNELS_PRIV_HPP_

/*
 * Inner loops shared by the multipoint shift measurement and both stacking
 * engines.
 */

#include <cstddef>

namespace mpp {

/* Lanczos-4 weights of the eight samples at -3..+4 around a position with
 * fractional part f in [0, 1], normalised to a sum of 1. */
void lanczos4_weights(double f, float w[8]);

/* Adds `weight` times a w x h block of `src`, resampled at the constant
 * position (x0 + i, y0 + j), to `dst`. The fractional parts of x0 and y0 are
 * the same for the whole block, so it is resampled along x and then along y:
 * 16 samples per pixel instead of 64. Steps are in floats, `channels` are
 * interleaved, and samples outside `src` repeat its edge. */
void lanczos4_shift_add(const float *src, size_t src_step, int rows, int cols,
                        int channels, double x0, double y0,
                        float *dst, size_t dst_step, int w, int h, float weight);

/* Padding needed around the planes given to lanczos4_sample_row(). */
constexpr int LANCZOS4_PAD = 4;

/* Samples n arbitrary positions (mapx[i], mapy[i]) of `channels` separate
 * planes of cols x rows pixels. `planes[c]` points at pixel (0, 0) of a plane
 * surrounded by LANCZOS4_PAD pixels on every side. Positions are clamped to
 * the plane. Writes out[c][i]. */
void lanczos4_sample_row(const float *const *planes, int channels, size_t step,
                         int rows, int cols, const float *mapx, const float *mapy,
                         float *const *out, int n);

/* Sums over a w x h template placed at (x, y) in an image. */
struct CorrSums {
	double it;   /* image x template */
	double i;    /* image */
	double ii;   /* image squared */
};
/* Computes out[y * nx + x] for all ny x nx placements. Values should be
 * centred near zero for the single precision partial sums to be accurate. */
void correlation_sums(const float *img, size_t img_step,
                      const float *tmpl, size_t tmpl_step, int w, int h,
                      int nx, int ny, CorrSums *out);

}  // namespace mpp

#endif  /* SRC_REGISTRATION_MPP_KERNELS_PRIV_HPP_ */
