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
#include <limits>
#include <utility>
#include <vector>

#include "algos/img_t/image.hpp"
#include "core/siril.h"
#include "filters/deconvolution/fft.hpp"

// Regularization terms for gradient based algorithms. A term is the direction that decreases a
// penalty on the image u, i.e. minus the gradient of the penalty:
// - total variation: sum of |grad(u)|, term div(grad(u) / |grad(u)|). It can be smoothed, see below.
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

    // Standard deviation of the noise of an image, from the differences between close pixels
    template <typename T>
    double noise_level(const img_t<T>& f) {
        std::vector<T> diffs;
        const int step = std::max(1, f.size / 1000000);
        diffs.reserve(f.size / step + 1);
        for (int i = 0; i + 2 < f.size; i += step) {
            const T diff = std::abs(f[i + 2] - f[i]);
            if (diff > T(0)) // ignore blank areas
                diffs.push_back(diff);
        }
        if (diffs.empty())
            return 0.0;
        std::nth_element(diffs.begin(), diffs.begin() + diffs.size() / 2, diffs.end());
        return 1.4826 / std::sqrt(2.0) * diffs[diffs.size() / 2];
    }

    // Standard deviation of the noise of an image blurred by K. Unlike noise_level(), details of the image
    // don't count as noise: it is measured in the power spectrum of tiles, at frequencies that the PSF
    // has removed from the image. The lowest of these are used, as the noise of registered and stacked
    // images is correlated: the highest frequencies would underestimate it. With very sharp PSFs that
    // remove nothing, only the highest frequencies are left.
    // Returns the median of the tiles, weighted by their brightness to represent the subject.
    inline double noise_level_beyond_psf(const img_t<float>& f, const img_t<float>& K) {
        assert(f.d == 1);
        static constexpr int TILE = 256, MAX_TILES = 8; // at most, in each direction
        static constexpr double REMOVED = 1e-4; // on the power spectrum
        static constexpr double LN2 = 0.6931471805599453; // median of the power of unit noise
        const int n = std::min(TILE, std::min(f.w, f.h) / 2 * 2);
        if (n < 32 || K.w > n || K.h > n)
            return noise_level(f);
        const int hn = n / 2 + 1;
        img_t<float> tile(n, n);
        img_t<std::complex<float>> freq(hn, n);
        const fft::real_plan plan(tile, freq, FFTW_ESTIMATE, 1);

        // Frequencies to use. The axes are contaminated by sharp image borders
        struct bin { int index; double radius, response; };
        std::vector<bin> bins;
        tile.padcirc(K);
        plan.forward(tile, freq);
        const double Ksum = K.sum();
        for (int y = 0; y < n; y++) {
            const double fy = (y <= n / 2 ? y : n - y) / (double) n;
            for (int x = 0; x < hn; x++) {
                const double fx = x / (double) n;
                if (fx > 0.02 && fy > 0.02 && fx < 0.49)
                    bins.push_back({ y * hn + x, std::hypot(fx, fy), std::norm(freq(x, y)) / (Ksum * Ksum) });
            }
        }
        const size_t total = bins.size(), fewest = total / 20;
        const auto removed = std::partition(bins.begin(), bins.end(),
                [](const bin& b) { return b.response < REMOVED && b.radius < 0.5; });
        if ((size_t) (removed - bins.begin()) >= fewest) {
            bins.erase(removed, bins.end());
            std::sort(bins.begin(), bins.end(), [](const bin& a, const bin& b) { return a.radius < b.radius; });
            bins.resize(std::min(bins.size(), total / 10));
        } else {
            std::sort(bins.begin(), bins.end(), [](const bin& a, const bin& b) { return a.response < b.response; });
            bins.resize(fewest);
        }

        std::vector<float> window(n);
        double power = 0.0;
        for (int i = 0; i < n; i++) {
            window[i] = 0.5 - 0.5 * std::cos(2.0 * M_PI * i / n);
            power += window[i] * window[i];
        }

        const int nx = std::min(MAX_TILES, std::max(1, (f.w + n / 2) / n));
        const int ny = std::min(MAX_TILES, std::max(1, (f.h + n / 2) / n));
        std::vector<std::pair<double, double>> levels; // level and weight
        std::vector<float> values(bins.size());
        for (int t = 0; t < nx * ny; t++) {
            const int x0 = nx > 1 ? (long) (f.w - n) * (t % nx) / (nx - 1) : (f.w - n) / 2;
            const int y0 = ny > 1 ? (long) (f.h - n) * (t / nx) / (ny - 1) : (f.h - n) / 2;
            double mean = 0.0;
            for (int y = 0; y < n; y++)
                for (int x = 0; x < n; x++)
                    mean += f(x0 + x, y0 + y);
            mean /= n * n;
            for (int y = 0; y < n; y++)
                for (int x = 0; x < n; x++)
                    tile(x, y) = (f(x0 + x, y0 + y) - mean) * window[x] * window[y];
            plan.forward(tile, freq);
            for (size_t i = 0; i < bins.size(); i++)
                values[i] = std::norm(freq[bins[i].index]);
            std::nth_element(values.begin(), values.begin() + values.size() / 2, values.end());
            const double level = std::sqrt(values[values.size() / 2] / LN2) / power;
            if (level > 1e-7) // ignore blank areas, which only have rounding errors
                levels.emplace_back(level, std::max(mean, 1e-6));
        }
        if (levels.empty())
            return 0.0;
        std::sort(levels.begin(), levels.end());
        double sum = 0.0, cumulated = 0.0;
        for (const auto& l : levels)
            sum += l.second;
        for (const auto& l : levels) {
            cumulated += l.second;
            if (cumulated >= sum / 2)
                return l.first;
        }
        return levels.back().first;
    }

    // Regularization of Richardson-Lucy by the significance of the residual (Starck and Murtagh).
    // The residual, i.e. the difference between the observed image and the blurred estimate, is
    // split into wavelet scales, and what is below the noise at each scale is removed from it. The
    // algorithm then doesn't fit the noise, whatever the number of iterations.
    template <typename T>
    class significant_residual {
        static constexpr int SCALES = 5;
        img_t<T> residual, smoothed;

        // Convolution by the B3 spline (1 4 6 4 1) / 16 in both directions, with holes: its points
        // are step pixels apart. Adds what it removes to sum, where that is above the threshold.
        static void split_scale(const img_t<T>& in, img_t<T>& out, img_t<T>& sum, int step, T threshold) {
            const int w = in.w, h = in.h, margin = 2 * step;
            auto mirror = [](int i, int n) {
                if (i < 0)
                    i = -i;
                if (i >= n)
                    i = 2 * (n - 1) - i;
                return std::min(std::max(i, 0), n - 1);
            };
            for_each_band(h, [&](int start, int end) {
                std::vector<T> buffer(w + 2 * margin);
                T *column = buffer.data() + margin;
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
                    T *dst = &out[y * w], *acc = &sum[y * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++) {
                        dst[x] = T(0.375) * column[x] + T(0.25) * (column[x - step] + column[x + step])
                            + T(0.0625) * (column[x - margin] + column[x + margin]);
                        const T detail = row[x] - dst[x];
                        acc[x] += std::abs(detail) > threshold ? detail : T(0);
                    }
                }
            });
        }

    public:
        explicit significant_residual(const img_t<T>& f) : residual(f.w, f.h), smoothed(f.w, f.h) {
            assert(f.d == 1);
        }

        // Replaces blurred, the blurred estimate, by its ratio with the observed image f without the
        // residuals below threshold, which is the noise level times the wanted significance.
        // tmp is a temporary image.
        void ratio(img_t<T>& blurred, const img_t<T>& f, img_t<T>& tmp, T threshold) {
            // standard deviation of each scale for a noise with a standard deviation of 1
            static constexpr double noise[SCALES] = { 0.889, 0.200, 0.0857, 0.0413, 0.0204 };
            residual.map(f - blurred);
            tmp.set_value(T(0));
            img_t<T> *in = &residual, *out = &smoothed;
            for (int scale = 0; scale < SCALES; scale++) {
                split_scale(*in, *out, tmp, 1 << scale, T(noise[scale]) * threshold);
                std::swap(in, out);
            }
            // don't amplify what is left where there is no signal
            const T lowest = std::max(threshold, T(1.e-9));
            blurred.map(img::max(T(0), T(1) + (tmp + *in) / img::max(lowest, blurred)));
        }
    };
}
