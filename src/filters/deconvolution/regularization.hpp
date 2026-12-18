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
#include <limits>
#include <utility>
#include <vector>

#include "algos/img_t/image.hpp"
#include "core/siril.h"

// Regularization terms for gradient based algorithms. A term is the direction that decreases a
// penalty on the image u, i.e. minus the gradient of the penalty:
// - total variation: sum of |grad(u)|, term div(grad(u) / |grad(u)|)
// - Hessian: sum of the Frobenius norm of the Hessian matrix H(u) = (uxx uxy, uxy uyy),
//   term -(dxx(uxx / |H|) + dyy(uyy / |H|) + 2 dxy(uxy / |H|))
// Derivatives across the image borders are zero, and the outer operators are the exact adjoints of
// the inner ones. Each term is computed in a single pass, holding a few rows of derivatives.
namespace regularization {
    // Calls process(first row, last row + 1) on bands of rows, in parallel
    template <typename F>
    void for_each_band(int h, F process) {
        const int nb_bands = std::min(h, std::max(1, com.max_thread));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nb_bands) if (nb_bands > 1)
#endif
        for (int band = 0; band < nb_bands; band++)
            process((int) ((long) h * band / nb_bands), (int) ((long) h * (band + 1) / nb_bands));
    }

    template <typename T>
    void total_variation(img_t<T>& out, const img_t<T>& u) {
        assert(u.d == 1 && out.size == u.size);
        const int w = u.w, h = u.h;
        const T eps2 = std::numeric_limits<T>::epsilon() * std::numeric_limits<T>::epsilon();

        // grad(u) / |grad(u)| on a row
        auto directions = [&](int y, T *gx, T *gy) {
            const T *row = &u[y * w];
            const T *next = y < h - 1 ? row + w : row;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 0; x < w - 1; x++) {
                const T dx = row[x + 1] - row[x], dy = next[x] - row[x];
                const T inv = T(1) / std::sqrt(dx * dx + dy * dy + eps2);
                gx[x] = dx * inv;
                gy[x] = dy * inv;
            }
            const T dy = next[w - 1] - row[w - 1];
            gx[w - 1] = T(0);
            gy[w - 1] = dy / std::sqrt(dy * dy + eps2);
        };

        for_each_band(h, [&](int start, int end) {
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

        for_each_band(h, [&](int start, int end) {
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
}
