/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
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
#include <vector>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_fft.hpp"
#include "algos/img_t/image_noise.hpp"
#include "algos/img_t/image_ops.hpp"

// Extension of images for filters that use FFTs, like deconvolution. These see the image as periodic: without a transition
// between opposite borders, these cause strong artefacts. Pixels are added around the image, and given
// the values that are the most likely for an image blurred by the PSF, with the spectral
// pre-adaptation of C. Dong, F. Sroubek and J. Portilla, "Spectral Pre-Adaptation for Restoring Real-World
// Blurred Images using Standard Deconvolution Methods", IPOL 12 (2022), https://doi.org/10.5201/ipol.2022.385
// This is an independent implementation, from the equations of the article. It differs in that:
// - only strips along the borders are used, in independent sections, instead of the whole image: pixels
//   further away than the width of the PSF have very little influence on the added ones,
// - the contrast of the model is that of the image instead of a constant.
namespace boundary {
    // Standard deviations of the noise and of the image
    struct image_model {
        double noise, contrast;
    };

    inline image_model measure(const img_t<float>& f, const img_t<float>& K) {
        std::vector<double> sums(f.h), squares(f.h);
        imgops::for_each_band(f.h, [&](int start, int end) {
            for (int y = start; y < end; y++) {
                for (int x = 0; x < f.w; x++) {
                    const double v = f(x, y);
                    sums[y] += v;
                    squares[y] += v * v;
                }
            }
        });
        double sum = 0.0, square = 0.0;
        for (int y = 0; y < f.h; y++) {
            sum += sums[y];
            square += squares[y];
        }
        const double mean = sum / f.size;
        return { imgops::noise_level_beyond_psf(f, K), std::sqrt(std::max(0.0, square / f.size - mean * mean)) };
    }

    // Smallest size with at least gap more pixels for which FFTs are fast
    inline int extended_size(int size, int gap) {
        size += gap;
        while (!fft::is_optimal_size(size))
            size++;
        return size;
    }

    // Sum of value(0) to value(n - 1), with vector instructions
    template <typename F>
    double sum_values(int n, F value) {
        double sum = 0.0;
#ifdef _OPENMP
#pragma omp simd reduction(+:sum)
#endif
        for (int i = 0; i < n; i++)
            sum += value(i);
        return sum;
    }

    // Fills the gap between the end and the start of periodic lines of pixels. at(t, s) accesses pixel t
    // of line s. Lines have length pixels, of which count from start are known. periodic_lines tells if
    // the lines are also periodic in the other direction.
    // Lines are processed in sections, with more lines on each side for context. Each section uses a
    // single thread: FFTs of this size are too small for several, and alternating between FFTs and loops
    // with different numbers of threads is extremely slow. The sections don't depend on the number of threads.
    template <typename Pixel, typename Kernel>
    void fill_gap(Pixel at, int length, int start, int count, int lines, bool periodic_lines,
            Kernel kernel, int ks, const image_model& model, float lowest, float highest) {
        constexpr int ITERATIONS = 50; // more is not better: the model is only an approximation
        constexpr double LOG2_RHO = 0.18557487; // squared log of the correlation of neighbour pixels, 0.65
        const int gap = length - count;
        const int band = std::min(count, std::max(ks, 32));
        // A strip is the end of the lines, the gap, the start of the lines and another gap for
        // the strip itself to be periodic, which is not used
        const int begin_known = band + gap, end_known = begin_known + band;
        const int w = extended_size(end_known, 2 * ks), far = w - end_known;

        const int section = std::max(256, 8 * ks), context = 2 * ks;
        const bool single = lines <= section + 2 * context;
        const int nb_sections = single ? 1 : (lines + section - 1) / section;
        // Lines of a section, then a margin for the section to be periodic unless the lines are already
        const int most_lines = single ? lines : (lines + nb_sections - 1) / nb_sections + 2 * context;
        const int h = single && periodic_lines ? lines : extended_size(most_lines, 2 * ks);

        auto fade = [](int i, int n) { return 0.5 - 0.5 * std::cos(M_PI * (i + 0.5) / n); };
        std::vector<float> gap_fade(gap), far_fade(far);
        for (int i = 0; i < gap; i++)
            gap_fade[i] = fade(i, gap);
        for (int i = 0; i < far; i++)
            far_fade[i] = fade(i, far);

        // The likelihood of an image is given by its power spectrum divided by the expected one,
        // P = |F(K)|^2 Px + noise^2. Px is the one of an image whose pixels have correlation
        // 0.65^(|dx| + |dy|). The inverse is scaled by noise^2, and by the size for the inverse transform.
        const bool solve = model.contrast > 0.0;
        const int hw = w / 2 + 1;
        img_t<float> plan_buffer(w, h), inverse(hw, h);
        img_t<std::complex<float>> plan_freq(hw, h);
        const fft::real_plan plan(plan_buffer, plan_freq, FFTW_ESTIMATE, 1);
        if (solve) {
            img_t<float> K(ks, ks);
            double Ksum = 0.0;
            for (int y = 0; y < ks; y++)
                for (int x = 0; x < ks; x++)
                    Ksum += K(x, y) = kernel(x, y);
            plan_buffer.padcirc(K);
            plan.forward(plan_buffer, plan_freq);
            auto line_spectrum = [](int i, int n) {
                const double f = 2.0 * M_PI * std::min(i, n - i) / n;
                return 2.0 * std::sqrt(LOG2_RHO) / (LOG2_RHO + f * f);
            };
            const double noise = std::max(model.noise, 1e-3 * model.contrast);
            const double snr = model.contrast * model.contrast / (noise * noise * Ksum * Ksum);
            for (int y = 0; y < h; y++) {
                const double py = snr * line_spectrum(y, h);
                for (int x = 0; x < hw; x++)
                    inverse(x, y) = 1.0 / ((std::norm(plan_freq(x, y)) * py * line_spectrum(x, w) + 1.0) * w * h);
            }
        }

        auto process_section = [&](int index) {
            // first and last line of the result, then with the context
            const int first = (long) lines * index / nb_sections, last = (long) lines * (index + 1) / nb_sections;
            int from = first, to = last;
            if (!single) {
                from -= context;
                to += context;
                if (!periodic_lines) {
                    from = std::max(from, 0);
                    to = std::min(to, lines);
                }
            }
            const int used = to - from, margin = h - used;

            // Start with mirrored pixels of one side fading to those of the other
            img_t<float> strip(w, h);
            for (int y = 0; y < used; y++) {
                const int line = (from + y + lines) % lines;
                auto end = [&](int i) { return at(start + count - 1 - std::min(i, count - 1), line); };
                auto begin = [&](int i) { return at(start + std::min(i, count - 1), line); };
                float *out = &strip[y * w];
                for (int x = 0; x < band; x++) {
                    out[x] = end(band - 1 - x);
                    out[begin_known + x] = begin(x);
                }
                for (int i = 0; i < gap; i++)
                    out[band + i] = (1.f - gap_fade[i]) * end(i + 1) + gap_fade[i] * begin(gap - i);
                for (int i = 0; i < far; i++)
                    out[end_known + i] = (1.f - far_fade[i]) * out[begin_known + std::max(0, band - 2 - i)]
                            + far_fade[i] * out[std::min(band - 1, far - i)];
            }
            for (int i = 0; i < margin; i++) {
                const float t = fade(i, margin);
                const float *above = &strip[std::max(0, used - 2 - i) * w], *below = &strip[std::min(used - 1, margin - i) * w];
                float *out = &strip[(used + i) * w];
                for (int x = 0; x < w; x++)
                    out[x] = (1.f - t) * above[x] + t * below[x];
            }

            double mean = 0.0;
            if (solve) {
                for (int y = 0; y < h; y++) {
                    const float *row = &strip[y * w];
                    mean += sum_values(band, [row](int x) { return (double) row[x]; });
                    mean += sum_values(band, [row, begin_known](int x) { return (double) row[begin_known + x]; });
                }
                mean /= (double) 2 * band * h;

                const int size = w * h, freq_size = hw * h;
                img_t<float> buffer(w, h), residual(w, h), direction(w, h);
                img_t<std::complex<float>> freq(hw, h);
                float *z = &strip[0], *b = &buffer[0], *r = &residual[0], *d = &direction[0];
                // buffer = inverse spectrum * buffer, on the unknown pixels
                auto apply = [&]() {
                    plan.forward(buffer, freq);
                    float *c = reinterpret_cast<float*>(&freq[0]);
                    const float *scale = &inverse[0];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int i = 0; i < freq_size; i++) {
                        c[2 * i] *= scale[i];
                        c[2 * i + 1] *= scale[i];
                    }
                    plan.backward(freq, buffer);
                    for (int y = 0; y < h; y++) {
                        std::fill_n(b + y * w, band, 0.f);
                        std::fill_n(b + y * w + begin_known, band, 0.f);
                    }
                };

                // Conjugate gradient on the unknown pixels, known ones being constant
                const float offset = mean;
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int i = 0; i < size; i++)
                    b[i] = z[i] -= offset;
                apply();
#ifdef _OPENMP
#pragma omp simd
#endif
                for (int i = 0; i < size; i++)
                    r[i] = d[i] = -b[i];
                double norm = sum_values(size, [r](int i) { return (double) r[i] * r[i]; });
                const double smallest = norm * 1e-12;
                for (int iter = 0; iter < ITERATIONS && norm > smallest; iter++) {
                    std::copy_n(d, size, b);
                    apply();
                    const double curvature = sum_values(size, [d, b](int i) { return (double) d[i] * b[i]; });
                    if (!(curvature > 0.0))
                        break;
                    const float step = norm / curvature;
                    const double next = sum_values(size, [=](int i) {
                        z[i] += step * d[i];
                        r[i] -= step * b[i];
                        return (double) r[i] * r[i];
                    });
                    const float ratio = next / norm;
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int i = 0; i < size; i++)
                        d[i] = r[i] + ratio * d[i];
                    norm = next;
                }
            }
            for (int line = first; line < last; line++)
                for (int i = 0; i < gap; i++)
                    at((start + count + i) % length, line) =
                            std::min(highest, std::max(lowest, (float) (strip(band + i, line - from) + mean)));
        };
        const int nb_threads = std::min(nb_sections, std::max(1, com.max_thread));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nb_threads) if (nb_threads > 1)
#endif
        for (int index = 0; index < nb_sections; index++)
            process_section(index);
    }

    // Returns the image with at least margin more pixels on each side, the image itself starting at (left, top).
    inline img_t<float> extend(const img_t<float>& f, const img_t<float>& K, const image_model& model,
            int margin, int& left, int& top) {
        assert(f.d == 1 && K.d == 1 && K.w == K.h && K.w % 2);
        const int w = extended_size(f.w, 2 * margin), h = extended_size(f.h, 2 * margin);
        const int x0 = left = (w - f.w) / 2, y0 = top = (h - f.h) / 2;
        img_t<float> out(w, h);
        std::vector<float> lowest(f.h), highest(f.h);
        imgops::for_each_band(f.h, [&](int start, int end) {
            for (int y = start; y < end; y++) {
                const float *row = &f[y * f.w];
                std::copy(row, row + f.w, &out(x0, y0 + y));
                const auto range = std::minmax_element(row, row + f.w);
                lowest[y] = *range.first;
                highest[y] = *range.second;
            }
        });
        // overshoots could be a problem for algorithms that need positive images
        const float low = *std::min_element(lowest.begin(), lowest.end());
        const float high = *std::max_element(highest.begin(), highest.end());
        // left and right first, for the rows of the image, then top and bottom
        fill_gap([&out, y0](int t, int s) -> float& { return out(t, y0 + s); }, w, x0, f.w, f.h, false,
                [&K](int x, int y) { return K(x, y); }, K.w, model, low, high);
        fill_gap([&out](int t, int s) -> float& { return out(s, t); }, h, y0, f.h, w, true,
                [&K](int x, int y) { return K(y, x); }, K.w, model, low, high);
        return out;
    }
}
