/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2023 team free-astro (see more in AUTHORS file)
 * Reference site is https://free-astro.org/index.php/Siril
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

#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_ops.hpp"
#include "core/siril.h"

// Regularization terms for gradient based algorithms. A term is the direction that decreases a
// penalty on the image u, i.e. minus the gradient of the penalty:
// - total variation: sum of |grad(u)|, term div(grad(u) / |grad(u)|). It can be smoothed, see below.
// - Hessian: sum of the Frobenius norm of the Hessian matrix H(u) = (uxx uxy, uxy uyy),
//   term -(dxx(uxx / |H|) + dyy(uyy / |H|) + 2 dxy(uxy / |H|))
// Derivatives across the image borders are zero, and the outer operators are the exact adjoints of
// the inner ones. Each term is computed in a single pass, holding a few rows of derivatives.
namespace regularization {
    // The term has the same strength however small the gradient is. Adding weight * step * term to u
    // overshoots where gradients are smaller than that, and makes u oscillate instead of smoothing
    // it. The scheme is stable if gradients are measured as sqrt(|grad(u)|^2 + s^2) with s at least
    // 4 * weight * step. This s is given as relative * u + absolute, as the step of multiplicative
    // algorithms is proportional to u.
    template <typename T>
    void total_variation(img_t<T>& out, const img_t<T>& u, T relative = T(0), T absolute = T(0)) {
        assert(u.d == 1 && out.size == u.size);
        const int w = u.w, h = u.h;
        absolute += std::numeric_limits<T>::epsilon();

        // grad(u) / |grad(u)| on a row
        auto directions = [&](int y, T *gx, T *gy) {
            const T *row = &u[y * w];
            const T *next = y < h - 1 ? row + w : row;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 0; x < w - 1; x++) {
                const T dx = row[x + 1] - row[x], dy = next[x] - row[x];
                const T s = relative * std::max(T(0), row[x]) + absolute;
                const T inv = T(1) / std::sqrt(dx * dx + dy * dy + s * s);
                gx[x] = dx * inv;
                gy[x] = dy * inv;
            }
            const T dy = next[w - 1] - row[w - 1], s = relative * std::max(T(0), row[w - 1]) + absolute;
            gx[w - 1] = T(0);
            gy[w - 1] = dy / std::sqrt(dy * dy + s * s);
        };

        imgops::for_each_band(h, [&](int start, int end) {
            std::vector<T> gx(w), gy(w), gy_above(w, T(0));
            if (start > 0)
                directions(start - 1, gx.data(), gy_above.data());
            for (int y = start; y < end; y++) {
                directions(y, gx.data(), gy.data());
                T *dst = &out[y * w];
                dst[0] = gx[0] + gy[0] - gy_above[0];
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int x = 1; x < w; x++)
                    dst[x] = gx[x] - gx[x - 1] + gy[x] - gy_above[x];
                std::swap(gy, gy_above);
            }
        });
    }

    template <typename T>
    void hessian(img_t<T>& out, const img_t<T>& u) {
        assert(u.d == 1 && out.size == u.size);
        const int w = u.w, h = u.h;
        const T eps2 = std::numeric_limits<T>::epsilon() * std::numeric_limits<T>::epsilon();

        // H(u) / |H(u)| on a row, with a column of zeros on both sides. xy is already doubled.
        struct row_t {
            std::vector<T> xx, yy, xy;
            explicit row_t(int w) : xx(w + 2, T(0)), yy(w + 2, T(0)), xy(w + 2, T(0)) {}
        };
        auto directions = [&](int y, row_t& r) {
            if (y < 0 || y >= h) {
                std::fill(r.xx.begin(), r.xx.end(), T(0));
                std::fill(r.yy.begin(), r.yy.end(), T(0));
                std::fill(r.xy.begin(), r.xy.end(), T(0));
                return;
            }
            const T *row = &u[y * w];
            const T *above = y > 0 ? row - w : row, *below = y < h - 1 ? row + w : row;
            const T has_yy = y > 0 && y < h - 1 ? T(1) : T(0);
            T *xx = r.xx.data() + 1, *yy = r.yy.data() + 1, *xy = r.xy.data() + 1;
            auto set = [=](int x, T dxx, T dyy, T dxy) {
                const T inv = T(1) / std::sqrt(dxx * dxx + dyy * dyy + T(2) * dxy * dxy + eps2);
                xx[x] = dxx * inv;
                yy[x] = dyy * inv;
                xy[x] = T(2) * dxy * inv;
            };
            auto dyy = [=](int x) { return has_yy * (below[x] - T(2) * row[x] + above[x]); };
            auto dxy = [=](int x) { return below[x + 1] - row[x + 1] - below[x] + row[x]; };
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 1; x < w - 1; x++)
                set(x, row[x + 1] - T(2) * row[x] + row[x - 1], dyy(x), dxy(x));
            if (w > 1)
                set(0, T(0), dyy(0), dxy(0));
            set(w - 1, T(0), dyy(w - 1), T(0));
        };

        imgops::for_each_band(h, [&](int start, int end) {
            row_t above(w), current(w), below(w);
            directions(start - 1, above);
            directions(start, current);
            for (int y = start; y < end; y++) {
                directions(y + 1, below);
                const T *xx = current.xx.data() + 1, *yy = current.yy.data() + 1, *xy = current.xy.data() + 1;
                const T *yy_above = above.yy.data() + 1, *xy_above = above.xy.data() + 1, *yy_below = below.yy.data() + 1;
                T *dst = &out[y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int x = 0; x < w; x++)
                    dst[x] = -(xx[x - 1] - T(2) * xx[x] + xx[x + 1]
                            + yy_above[x] - T(2) * yy[x] + yy_below[x]
                            + xy[x] - xy[x - 1] - xy_above[x] + xy_above[x - 1]);
                std::swap(above, current);
                std::swap(current, below);
            }
        });
    }

    // Regularization of Richardson-Lucy by the significance of the residual (Starck and Murtagh).
    // The residual, i.e. the difference between the observed image and the blurred estimate, is
    // split into wavelet scales, and what is below the noise at each scale is removed from it. The
    // algorithm then doesn't fit the noise, whatever the number of iterations.
    // The detail of a star is a bright core with a negative surround, which is weaker. Keeping only the
    // core adds light to faint stars at each iteration. With keep_flux, details are also kept close to a
    // significant one, unless they are very weak, and the light of what is removed goes to the next scale.
    // This leaves more noise and slight dark marks around stars.
    template <typename T>
    class significant_residual {
    public:
        static constexpr int SCALES = 5;
        // standard deviation of each scale for a noise with a standard deviation of 1
        static constexpr double noise[SCALES] = { 0.889, 0.200, 0.0857, 0.0413, 0.0204 };

    private:
        const bool keep_flux;
        const std::vector<img_t<T>> *limits; // for each scale and pixel, or null
        img_t<T> residual, smoothed, removed; // the last one is only used by keep_flux, like the next line
        std::vector<uint8_t> significant; // for each pixel: is there a significant detail close to it on its row?

        // Convolution by the B3 spline (1 4 6 4 1) / 16 in both directions, with holes: its points
        // are step pixels apart. Calls use_row(y, row) with the rows of the result.
    public:
        template <typename F>
        static void smooth(const img_t<T>& in, int step, F use_row) {
            const int w = in.w, h = in.h, margin = 2 * step;
            auto mirror = [](int i, int n) {
                if (i < 0)
                    i = -i;
                if (i >= n)
                    i = 2 * (n - 1) - i;
                return std::min(std::max(i, 0), n - 1);
            };
            imgops::for_each_band(h, [&](int start, int end) {
                std::vector<T> buffer(w + 2 * margin), result(w);
                T *column = buffer.data() + margin, *dst = result.data();
                for (int y = start; y < end; y++) {
                    const T *row = &in[y * w];
                    const T *up1 = &in[mirror(y - step, h) * w], *down1 = &in[mirror(y + step, h) * w];
                    const T *up2 = &in[mirror(y - margin, h) * w], *down2 = &in[mirror(y + margin, h) * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++)
                        column[x] = T(0.375) * row[x] + T(0.25) * (up1[x] + down1[x]) + T(0.0625) * (up2[x] + down2[x]);
                    for (int x = 1; x <= margin; x++) {
                        column[-x] = column[mirror(-x, w)];
                        column[w - 1 + x] = column[mirror(w - 1 + x, w)];
                    }
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++)
                        dst[x] = T(0.375) * column[x] + T(0.25) * (column[x - step] + column[x + step])
                            + T(0.0625) * (column[x - margin] + column[x + margin]);
                    use_row(y, dst);
                }
            });
        }

    private:
        // Threshold of a row: its own values if limits is not null, or the same one everywhere
        static const T *row_limits(const img_t<T> *limits, int y, T factor, std::vector<T>& buffer) {
            if (limits)
                for (int x = 0; x < limits->w; x++)
                    buffer[x] = (*limits)[y * limits->w + x] * factor;
            return buffer.data();
        }

        // Splits in into out, which is smoother, and details. Adds what is significant in them to sum.
        static void split_scale(const img_t<T>& in, img_t<T>& out, img_t<T>& sum, int step, T threshold, const img_t<T> *limits) {
            const int w = in.w;
            smooth(in, step, [&](int y, const T *smooth_row) {
                thread_local std::vector<T> buffer;
                buffer.assign(w, threshold);
                const T *limit = row_limits(limits, y, T(1), buffer);
                const T *row = &in[y * w];
                T *dst = &out[y * w], *acc = &sum[y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int x = 0; x < w; x++) {
                    const T detail = row[x] - smooth_row[x];
                    dst[x] = smooth_row[x];
                    acc[x] += std::abs(detail) > limit[x] ? detail : T(0);
                }
            });
        }

        // The same with keep_flux. Also adds the light of the other details to out.
        void split_scale_keep_flux(const img_t<T>& in, img_t<T>& out, img_t<T>& sum, int step, T threshold, const img_t<T> *limits) {
            const int w = in.w, h = in.h, margin = 2 * step;
            smooth(in, step, [&](int y, const T *smooth_row) {
                const T *row = &in[y * w];
                thread_local std::vector<T> buffer;
                buffer.assign(w, threshold);
                const T *limit = row_limits(limits, y, KEEP_FLUX_FACTOR, buffer);
                T *dst = &out[y * w], *detail = &removed[y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int x = 0; x < w; x++) {
                    dst[x] = smooth_row[x];
                    detail[x] = row[x] - smooth_row[x];
                }
                uint8_t *near = &significant[(size_t) y * w];
                std::fill(near, near + w, 0);
                for (int x = 0, done = 0; x < w; x++) {
                    if (std::abs(detail[x]) > limit[x]) {
                        const int end = std::min(w, x + margin + 1);
                        for (int i = std::max(done, x - margin); i < end; i++)
                            near[i] = 1;
                        done = end;
                    }
                }
            });
            const T weak = T(1) / (T(2.5) * KEEP_FLUX_FACTOR); // of the threshold: the noise level with the default one
            imgops::for_each_band(h, [&](int start, int end) {
                // for each column: the number of rows with something significant, from y - margin to y + margin
                std::vector<int> count(w, 0);
                std::vector<T> buffer(w, threshold);
                auto add_row = [&](int y, int sign) {
                    if (y < 0 || y >= h)
                        return;
                    const uint8_t *near = &significant[(size_t) y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++)
                        count[x] += sign * near[x];
                };
                for (int y = start - margin; y < start + margin; y++)
                    add_row(y, 1);
                for (int y = start; y < end; y++) {
                    add_row(y + margin, 1);
                    T *detail = &removed[y * w], *acc = &sum[y * w];
                    const T *limit = row_limits(limits, y, KEEP_FLUX_FACTOR, buffer);
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++) {
                        const T kept = (count[x] > 0) & (std::abs(detail[x]) > limit[x] * weak) ? detail[x] : T(0);
                        acc[x] += kept;
                        detail[x] -= kept;
                    }
                    add_row(y - margin, -1);
                }
            });
            smooth(removed, step, [&](int y, const T *light) {
                T *dst = &out[y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int x = 0; x < w; x++)
                    dst[x] += light[x];
            });
        }

    public:
        // keep_flux needs a higher threshold for the same noise in the background
        static constexpr T KEEP_FLUX_FACTOR = T(1.4);

        // limits: thresholds for each scale and pixel, used instead of the one given to ratio()
        significant_residual(const img_t<T>& f, bool keep_flux, const std::vector<img_t<T>> *limits = nullptr) :
                keep_flux(keep_flux), limits(limits), residual(f.w, f.h), smoothed(f.w, f.h) {
            assert(f.d == 1);
            if (keep_flux) {
                removed.resize(f.w, f.h);
                significant.resize(f.size);
            }
        }

        // Replaces blurred, the blurred estimate, by its ratio with the observed image f without the
        // residuals below threshold, which is the noise level times the wanted significance.
        // tmp is a temporary image.
        void ratio(img_t<T>& blurred, const img_t<T>& f, img_t<T>& tmp, T threshold) {
            residual.map(f - blurred);
            tmp.set_value(T(0));
            img_t<T> *in = &residual, *out = &smoothed;
            for (int scale = 0; scale < SCALES; scale++) {
                const img_t<T> *own = limits ? &(*limits)[scale] : nullptr;
                if (keep_flux)
                    split_scale_keep_flux(*in, *out, tmp, 1 << scale, T(noise[scale]) * threshold * KEEP_FLUX_FACTOR, own);
                else
                    split_scale(*in, *out, tmp, 1 << scale, T(noise[scale]) * threshold, own);
                std::swap(in, out);
            }
            // don't amplify what is left where there is no signal
            const T lowest = std::max(keep_flux ? threshold * KEEP_FLUX_FACTOR : threshold, T(1.e-9));
            blurred.map(img::max(T(0), T(1) + (tmp + *in) / img::max(lowest, blurred)));
        }
    };
}
