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
#include <utility>
#include <vector>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_fft.hpp"

// Noise estimation
namespace imgops {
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
}
