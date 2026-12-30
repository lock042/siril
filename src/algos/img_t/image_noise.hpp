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
#include "algos/img_t/image_ops.hpp"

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

    // Variance of the noise as a function of the level of the image, relative to that of the sky: shot noise makes
    // it a linear function
    struct noise_growth {
        double sky = 0.0, slope = 0.0; // slope for a unit level
        double variance(double level) const { return 1.0 + slope * std::max(0.0, level - sky); }
    };

    // Measured with second differences, in the flattest places of each range of levels. Structures can only add to
    // these differences, and in star fields they do nearly everywhere above the sky: the lowest slope is the right one.
    inline noise_growth measure_noise_growth(const img_t<float>& f) {
        assert(f.d == 1);
        static constexpr int BOX = 2, REACH = 5, MARGIN = REACH + BOX, NB_RANGES = 16;
        // the first range starts at FIRST sigmas: closer to the sky the growth is within the error of the measure
        static constexpr double FIRST = 6.0, RATIO = 1.6, FLAT_PART = 0.01;
        static constexpr size_t FEWEST = 300, MOST = 2000000;
        noise_growth result;
        const int w = f.w, h = f.h;
        const double sigma = noise_level(f);
        if (w < 64 || h < 64 || !(sigma > 0.0))
            return result;
        img_t<float> mean(w, h);
        mean.set_value(0.f);
        for_each_band(h - 2 * BOX, [&](int start, int end) {
            std::vector<float> column(w);
            for (int y = start + BOX; y < end + BOX; y++) {
                std::fill(column.begin(), column.end(), 0.f);
                for (int j = -BOX; j <= BOX; j++)
                    for (int x = 0; x < w; x++)
                        column[x] += f(x, y + j);
                for (int x = BOX; x < w - BOX; x++)
                    mean(x, y) = (column[x - 2] + column[x - 1] + column[x] + column[x + 1] + column[x + 2]) / 25.f;
            }
        });
        std::vector<float> levels;
        const int step = std::max(1, f.size / 1000000);
        for (int i = 0; i < f.size; i += step)
            if (f[i] != 0.f) // ignore blank areas
                levels.push_back(f[i]);
        std::nth_element(levels.begin(), levels.begin() + levels.size() / 2, levels.end());
        const double sky = levels[levels.size() / 2];

        struct sample { float unevenness, level, dx, dy; };
        std::vector<std::vector<sample>> ranges(NB_RANGES + 1); // the first one is the sky
        for (int y = MARGIN; y < h - MARGIN; y++)
            for (int x = MARGIN; x < w - MARGIN; x++) {
                const double level = (mean(x, y) - sky) / sigma;
                int range = 0;
                if (level >= FIRST)
                    range = 1 + (int) (std::log(level / FIRST) / std::log(RATIO));
                else if (std::fabs(level) > 1.0 || (y * w + x) % step)
                    continue;
                if (range > NB_RANGES || ranges[range].size() >= MOST || f(x, y) == 0.f)
                    continue;
                const float left = mean(x - REACH, y), right = mean(x + REACH, y), up = mean(x, y - REACH), down = mean(x, y + REACH);
                const float centre = 2.f * mean(x, y);
                const float unevenness = std::max({ std::fabs(right - left), std::fabs(down - up),
                        std::fabs(left + right - centre), std::fabs(up + down - centre) });
                ranges[range].push_back({ unevenness, mean(x, y), std::fabs(f(x - 2, y) - 2.f * f(x, y) + f(x + 2, y)),
                        std::fabs(f(x, y - 2) - 2.f * f(x, y) + f(x, y + 2)) });
            }
        double reference = 0.0, slope = -1.0;
        for (int k = 0; k <= NB_RANGES; k++) {
            std::vector<sample>& r = ranges[k];
            const size_t n = std::max(std::min(r.size(), FEWEST), (size_t) (r.size() * FLAT_PART));
            if (n < FEWEST) {
                if (k == 0)
                    return result;
                continue;
            }
            std::nth_element(r.begin(), r.begin() + n, r.end(), [](const sample& a, const sample& b) { return a.unevenness < b.unevenness; });
            r.resize(n);
            double level = 0.0;
            for (const sample& s : r)
                level += s.level / n;
            std::nth_element(r.begin(), r.begin() + n / 2, r.end(), [](const sample& a, const sample& b) { return a.dx < b.dx; });
            const double dx = r[n / 2].dx;
            std::nth_element(r.begin(), r.begin() + n / 2, r.end(), [](const sample& a, const sample& b) { return a.dy < b.dy; });
            const double deviation = std::min(dx, (double) r[n / 2].dy), variance = deviation * deviation;
            if (k == 0) {
                if (!(variance > 0.0))
                    return result;
                reference = variance;
                continue;
            }
            // with the error of the variance, for ranges that have few pixels not to be favoured
            const double highest = variance / reference * (1.0 + 2.4 / std::sqrt((double) n));
            const double s = std::max(0.0, highest - 1.0) / (level - sky);
            if (slope < 0.0 || s < slope)
                slope = s;
        }
        result.sky = sky;
        result.slope = std::max(0.0, slope);
        return result;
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
