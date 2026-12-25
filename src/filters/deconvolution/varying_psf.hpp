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

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_fft.hpp"
#include "algos/img_t/image_noise.hpp"
#include "core/settings.h" // for get_fftw_planner_flags()
#include "filters/deconvolution/star_psf.hpp"

// PSF that changes across the image: at the nodes of a regular grid that covers it, and interpolated between
// them. Rows are those of the image data. Kernels have a sum of 1.
struct psf_field {
    std::atomic<int> references{ 1 };
    int w = 0, h = 0, channels = 0; // of the image
    int nx = 0, ny = 0; // nodes: the first and last ones are on the borders of the image
    int ks = 0, profile_size = 0;
    std::vector<float> kernels; // channel, node row, node column, then the pixels of the kernel
    std::vector<float> profiles; // average star of each channel
    // What all of this is computed from, see psf_field_export(): step, then the model of each channel
    std::vector<double> source;
    bool flipped = false; // since it was computed

    double step_x() const { return std::max(1.0, (w - 1.0) / (nx - 1)); }
    double step_y() const { return std::max(1.0, (h - 1.0) / (ny - 1)); }
    float *kernel(int c, int i, int j) { return &kernels[(size_t) ((c * ny + j) * nx + i) * ks * ks]; }
    const float *kernel(int c, int i, int j) const { return const_cast<psf_field *>(this)->kernel(c, i, j); }
    img_t<float> profile(int c) const {
        img_t<float> result(profile_size, profile_size);
        std::copy_n(&profiles[(size_t) c * profile_size * profile_size], result.size, &result[0]);
        return result;
    }
    void set_grid(int width, int height, int nb_channels, double step) {
        w = width;
        h = height;
        channels = nb_channels;
        nx = std::max(1, (int) std::lround(w / step)) + 1;
        ny = std::max(1, (int) std::lround(h / step)) + 1;
    }
    // Follows a vertical flip of the image
    void flip() {
        flipped = !flipped;
        auto flip_rows = [](float *data, size_t row, int count) {
            for (int j = 0; j < count / 2; j++)
                std::swap_ranges(data + j * row, data + (j + 1) * row, data + (count - 1 - j) * row);
        };
        const size_t pixels = (size_t) ks * ks;
        for (int c = 0; c < channels; c++)
            flip_rows(kernel(c, 0, 0), nx * pixels, ny);
        for (size_t k = 0; k < kernels.size(); k += pixels)
            flip_rows(&kernels[k], ks, ks);
        for (int c = 0; c < channels; c++)
            flip_rows(&profiles[(size_t) c * profile_size * profile_size], profile_size, profile_size);
    }
};

// Model of the profile of stars at any position of an image, for PSFs that vary. Moffat profiles with parameters
// that vary do not describe the corners of images well enough: the error on the result is more than doubled. Here
// each pixel of the profile is a polynomial of the position in the image, from all its stars.
namespace star_psf {
    static constexpr int MAX_ORDER = 4;

    inline int nb_terms(int order) { return (order + 1) * (order + 2) / 2; }

    // Solves a symmetric positive definite system of size n, in place. Only the lower half of N is used
    inline void solve_cholesky(std::vector<double>& N, double *b, int n) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j <= i; j++) {
                double sum = N[i * n + j];
                for (int k = 0; k < j; k++)
                    sum -= N[i * n + k] * N[j * n + k];
                N[i * n + j] = i == j ? std::sqrt(std::max(sum, 1e-30)) : sum / N[j * n + j];
            }
        for (int i = 0; i < n; i++) {
            for (int k = 0; k < i; k++)
                b[i] -= N[i * n + k] * b[k];
            b[i] /= N[i * n + i];
        }
        for (int i = n - 1; i >= 0; i--) {
            for (int k = i + 1; k < n; k++)
                b[i] -= N[k * n + i] * b[k];
            b[i] /= N[i * n + i];
        }
    }

    // Size of a profile, from the area where it is above half of its maximum
    struct extent {
        double fwhm, elongation;
    };
    inline extent measure_profile(const float *profile, int size) {
        static constexpr int SUB = 6; // subpixels
        const int r = size / 2;
        const float half = 0.5f * *std::max_element(profile, profile + size * size);
        double n = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
        for (int j = 0; j < (size - 1) * SUB; j++)
            for (int i = 0; i < (size - 1) * SUB; i++) {
                const int x = i / SUB, y = j / SUB;
                const float u = (i % SUB + 0.5f) / SUB, v = (j % SUB + 0.5f) / SUB;
                const float *p = profile + y * size + x;
                if ((1.f - v) * ((1.f - u) * p[0] + u * p[1]) + v * ((1.f - u) * p[size] + u * p[size + 1]) <= half)
                    continue;
                const double dx = x + u - r, dy = y + v - r;
                n++;
                sx += dx;
                sy += dy;
                sxx += dx * dx;
                syy += dy * dy;
                sxy += dx * dy;
            }
        if (n < 1.0)
            return { 0.0, 1.0 };
        const double a = sxx / n - sx * sx / (n * n), c = syy / n - sy * sy / (n * n), b = sxy / n - sx * sy / (n * n);
        const double mean = 0.5 * (a + c), delta = std::hypot(0.5 * (a - c), b);
        return { 2.0 * std::sqrt(n / M_PI) / SUB, std::sqrt((mean + delta) / std::max(mean - delta, 1e-6)) };
    }

    class profile_model {
        struct star {
            double x, y; // from -1 to 1 in the image
            double weight; // relative
        };
        int r, size, order = 0;
        std::vector<star> stars;
        std::vector<float> pixels; // of the stars, one after the other, with a sum of 1 for their cores
        std::vector<double> coefficients; // by pixel, then by term
        std::array<double, 4> limits; // of the positions of stars: polynomials diverge quickly outside of them

        double radius(int i) const { return std::hypot(i % size - r, i / size - r); }

        static void terms(double x, double y, int order, double *out) {
            for (int total = 0; total <= order; total++)
                for (int i = total; i >= 0; i--)
                    *out++ = std::pow(x, i) * std::pow(y, total - i);
        }

        // Pixels around a star, for it to be exactly at the centre, without the background. Returns false if
        // it has close neighbours
        bool extract(const img_t<float>& f, const candidate& s, double fwhm, float *out) const {
            static constexpr int LOBES = 5; // Lanczos interpolation: shorter ones make small stars wider
            static constexpr double NEIGHBOUR = 0.15;
            const int cx = std::lround(s.x), cy = std::lround(s.y);
            const double dx = s.x - cx, dy = s.y - cy;
            auto weights = [](double shift) {
                std::array<double, 2 * LOBES + 1> w;
                double sum = 0.0;
                for (int i = -LOBES; i <= LOBES; i++) {
                    const double t = M_PI * (i - shift);
                    w[i + LOBES] = std::fabs(t) < 1e-9 ? 1.0 : std::fabs(t) >= M_PI * LOBES ? 0.0 :
                            std::sin(t) * std::sin(t / LOBES) * LOBES / (t * t);
                    sum += w[i + LOBES];
                }
                for (double& v : w)
                    v /= sum;
                return w;
            };
            const auto wx = weights(dx), wy = weights(dy);
            const int rows = size + 2 * LOBES;
            std::vector<double> lines((size_t) rows * size);
            for (int y = 0; y < rows; y++)
                for (int x = 0; x < size; x++) {
                    double sum = 0.0;
                    for (int i = -LOBES; i <= LOBES; i++)
                        sum += wx[i + LOBES] * f(cx - r + x + i, cy - r - LOBES + y);
                    lines[(size_t) y * size + x] = sum;
                }
            std::vector<float> border;
            for (int y = 0; y < size; y++)
                for (int x = 0; x < size; x++) {
                    double sum = 0.0;
                    for (int i = 0; i <= 2 * LOBES; i++)
                        sum += wy[i] * lines[(size_t) (y + i) * size + x];
                    out[y * size + x] = sum;
                    if (radius(y * size + x) > r - 3)
                        border.push_back(sum);
                }
            const double background = median(border);
            double core = 0.0;
            for (int i = 0; i < size * size; i++) {
                out[i] -= background;
                if (radius(i) < 0.4 * r)
                    core += out[i];
            }
            if (!(core > 0.0))
                return false;
            for (int y = 1; y < size - 1; y++)
                for (int x = 1; x < size - 1; x++) {
                    const float *p = out + y * size + x;
                    if (radius(y * size + x) > 2.5 * fwhm && p[0] + p[-1] + p[1] + p[-size] + p[size] > 5.0 * NEIGHBOUR * s.peak)
                        return false;
                }
            for (int i = 0; i < size * size; i++)
                out[i] /= core;
            return true;
        }

        // Robust fit of a pixel of the profile to the stars for which use(index) is true
        template <typename F>
        void fit_pixel(int pixel, int order, const std::vector<double>& basis, int stride, const F& use, double *out) const {
            static constexpr int ITERATIONS = 6;
            static constexpr double OUTLIER = 2.5; // standard deviations
            const int n = nb_terms(order), nb = stars.size(), npixels = size * size;
            std::vector<double> weight(nb), N(n * n);
            std::vector<float> deviations;
            std::vector<double> residuals(nb);
            for (int s = 0; s < nb; s++)
                weight[s] = use(s) ? stars[s].weight : 0.0;
            for (int iter = 0; iter < ITERATIONS; iter++) {
                std::fill(N.begin(), N.end(), 0.0);
                std::fill_n(out, n, 0.0);
                for (int s = 0; s < nb; s++) {
                    if (weight[s] == 0.0)
                        continue;
                    const double *b = &basis[(size_t) s * stride];
                    const double value = pixels[(size_t) s * npixels + pixel];
                    for (int k = 0; k < n; k++) {
                        const double wb = weight[s] * b[k];
                        out[k] += wb * value;
                        for (int l = 0; l <= k; l++)
                            N[k * n + l] += wb * b[l];
                    }
                }
                for (int k = 0; k < n; k++)
                    N[k * n + k] += 1e-7 * N[0];
                solve_cholesky(N, out, n);
                if (iter == ITERATIONS - 1)
                    break;
                deviations.clear();
                for (int s = 0; s < nb; s++) {
                    if (!use(s))
                        continue;
                    residuals[s] = pixels[(size_t) s * npixels + pixel] - std::inner_product(out, out + n, &basis[(size_t) s * stride], 0.0);
                    deviations.push_back(std::fabs(residuals[s]));
                }
                const double scale = OUTLIER * (1.4826 * median(deviations) + 1e-12);
                for (int s = 0; s < nb; s++)
                    if (use(s))
                        weight[s] = stars[s].weight / std::pow(1.0 + std::pow(residuals[s] / scale, 2.0), 2.0);
            }
        }

        // The order that best predicts the profile of stars that were not used, the lowest one if others are not better
        int best_order(const std::vector<double>& basis, int stride) const {
            static constexpr int FOLDS = 5;
            static constexpr double TOLERANCE = 1.01;
            std::vector<int> core;
            for (int i = 0; i < size * size; i++)
                if (radius(i) < 0.333 * r)
                    core.push_back(i);
            std::vector<double> errors;
            for (int order = 0; order <= MAX_ORDER && (int) stars.size() >= 5 * nb_terms(order); order++) {
                std::vector<double> error(core.size() * FOLDS, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
                for (size_t task = 0; task < error.size(); task++) {
                    const int pixel = core[task / FOLDS], fold = task % FOLDS, n = nb_terms(order);
                    double a[(MAX_ORDER + 1) * (MAX_ORDER + 2) / 2];
                    fit_pixel(pixel, order, basis, stride, [fold](int s) { return s % FOLDS != fold; }, a);
                    for (int s = fold; s < (int) stars.size(); s += FOLDS)
                        error[task] += std::fabs(pixels[(size_t) s * size * size + pixel] - std::inner_product(a, a + n, &basis[(size_t) s * stride], 0.0));
                }
                errors.push_back(std::accumulate(error.begin(), error.end(), 0.0));
            }
            if (errors.empty())
                return 0;
            const double limit = TOLERANCE * *std::min_element(errors.begin(), errors.end());
            return std::find_if(errors.begin(), errors.end(), [limit](double e) { return e <= limit; }) - errors.begin();
        }

    public:
        static constexpr int MIN_STARS = 20;

        static int best_radius(double fwhm) {
            return std::min(40, std::max(15, (int) std::ceil(3.3 * fwhm)));
        }

        // positions need to be within 3 pixels of stars, whose approximate FWHM is given
        profile_model(const img_t<float>& f, const std::vector<position>& positions, double fwhm) :
                r(best_radius(fwhm)), size(2 * r + 1) {
            const double noise = std::max(imgops::noise_level(f), 1e-7), maximum = f.max();
            const int npixels = size * size;
            std::vector<candidate> found(positions.size());
            std::vector<char> usable(positions.size(), 0);
            std::vector<float> cutouts(positions.size() * npixels);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
            for (size_t i = 0; i < positions.size(); i++)
                usable[i] = locate(f, positions[i], fwhm, r + 2, noise, maximum, found[i]) && !found[i].bright
                        && extract(f, found[i], fwhm, &cutouts[i * npixels]);

            // Galaxies and others: too different from the median star
            std::vector<size_t> kept;
            for (size_t i = 0; i < positions.size(); i++)
                if (usable[i])
                    kept.push_back(i);
            if (kept.empty())
                return;
            std::vector<double> difference(kept.size(), 0.0);
            std::vector<float> values(kept.size());
            for (int p = 0; p < npixels; p++) {
                if (radius(p) >= 0.27 * r)
                    continue;
                for (size_t k = 0; k < kept.size(); k++)
                    values[k] = cutouts[kept[k] * npixels + p];
                const double m = median(values);
                for (size_t k = 0; k < kept.size(); k++)
                    difference[k] += std::fabs(cutouts[kept[k] * npixels + p] - m);
            }
            std::vector<float> sorted(difference.begin(), difference.end());
            const double limit = 4.0 * median(sorted);
            limits = { 1.0, -1.0, 1.0, -1.0 };
            for (size_t k = 0; k < kept.size(); k++) {
                if (difference[k] > limit)
                    continue;
                const candidate& c = found[kept[k]];
                const float *cutout = &cutouts[kept[k] * npixels];
                // the brightness was divided by the sum of the core: get it back from the peak
                const double relative_noise = noise / c.peak * *std::max_element(cutout, cutout + npixels);
                stars.push_back({ 2.0 * c.x / std::max(1, f.w - 1) - 1.0, 2.0 * c.y / std::max(1, f.h - 1) - 1.0,
                        5e-8 / (relative_noise * relative_noise + 5e-8) });
                pixels.insert(pixels.end(), cutout, cutout + npixels);
                limits = { std::min(limits[0], stars.back().x), std::max(limits[1], stars.back().x),
                        std::min(limits[2], stars.back().y), std::max(limits[3], stars.back().y) };
            }
            if (!valid())
                return;

            const int stride = nb_terms(MAX_ORDER);
            std::vector<double> basis(stars.size() * stride);
            for (size_t s = 0; s < stars.size(); s++)
                terms(stars[s].x, stars[s].y, MAX_ORDER, &basis[s * stride]);
            order = best_order(basis, stride);
            const int n = nb_terms(order);
            coefficients.resize((size_t) npixels * n);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
            for (int p = 0; p < npixels; p++)
                fit_pixel(p, order, basis, stride, [](int) { return true; }, &coefficients[(size_t) p * n]);
        }

        // From the values written by save(). in is moved after them, and is NULL if they are not valid. It can only evaluate
        profile_model(const double *&in, const double *end) : r(0), size(0) {
            const double *header = in;
            in = NULL;
            if (end - header < 6 || !std::all_of(header, end, [](double v) { return std::isfinite(v); }))
                return;
            if (header[0] < 1.0 || header[0] > 100.0 || header[1] < 0.0 || header[1] > MAX_ORDER)
                return;
            r = header[0];
            size = 2 * r + 1;
            order = header[1];
            std::copy_n(header + 2, 4, limits.begin());
            const std::ptrdiff_t count = (std::ptrdiff_t) size * size * nb_terms(order);
            if (end - header - 6 < count)
                return;
            coefficients.assign(header + 6, header + 6 + count);
            in = header + 6 + count;
        }
        void save(std::vector<double>& out) const {
            out.push_back(r);
            out.push_back(order);
            out.insert(out.end(), limits.begin(), limits.end());
            out.insert(out.end(), coefficients.begin(), coefficients.end());
        }

        bool valid() const { return stars.size() >= MIN_STARS; }
        int nb_stars() const { return stars.size(); }
        int get_order() const { return order; }
        int get_size() const { return size; }

        // Profile at a position, from -1 to 1 in the image, with a sum of 1
        void evaluate(double x, double y, float *out) const {
            const int n = nb_terms(order);
            double b[(MAX_ORDER + 1) * (MAX_ORDER + 2) / 2];
            terms(std::min(limits[1], std::max(limits[0], x)), std::min(limits[3], std::max(limits[2], y)), order, b);
            std::vector<float> border;
            for (int i = 0; i < size * size; i++) {
                out[i] = std::inner_product(b, b + n, &coefficients[(size_t) i * n], 0.0);
                if (radius(i) > r - 2 && radius(i) <= r)
                    border.push_back(out[i]);
            }
            const float background = median(border);
            double sum = 0.0;
            for (int i = 0; i < size * size; i++) {
                const double t = std::min(1.0, std::max(0.0, (r - radius(i)) / 4.0)); // no step at the edge
                out[i] = std::max(0.f, out[i] - background) * t * t * (3.0 - 2.0 * t);
                sum += out[i];
            }
            for (int i = 0; i < size * size; i++)
                out[i] /= sum;
        }
    };

    // Replaces a profile by the positive kernel that, convolved by a Gaussian of the given FWHM, gives this profile:
    // the PSF that makes stars look like this Gaussian. This is Richardson-Lucy deconvolution of the profile.
    inline void profile_to_kernel(float *profile, int size, double fwhm) {
        static constexpr int ITERATIONS = 300;
        const double sigma = fwhm / 2.354820045;
        const int r = std::min(size / 2, (int) std::ceil(4.0 * sigma)), n = size * size;
        std::vector<float> gauss(r + 1), tmp(n), blurred(n), ratio(n), kernel(profile, profile + n);
        double sum = 0.0;
        for (int i = -r; i <= r; i++)
            sum += gauss[std::abs(i)] = std::exp(-0.5 * i * i / (sigma * sigma));
        for (float& g : gauss)
            g /= sum;
        // zero outside
        auto smooth = [&](const std::vector<float>& in, std::vector<float>& out) {
            std::fill(tmp.begin(), tmp.end(), 0.f);
            std::fill(out.begin(), out.end(), 0.f);
            for (int y = 0; y < size; y++)
                for (int i = std::max(-r, -y); i <= std::min(r, size - 1 - y); i++) {
                    const float g = gauss[std::abs(i)], *src = &in[(y + i) * size];
                    float *dst = &tmp[y * size];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < size; x++)
                        dst[x] += g * src[x];
                }
            for (int i = -r; i <= r; i++) {
                const float g = gauss[std::abs(i)];
                const int start = std::max(0, -i), end = std::min(size, size - i);
                for (int y = 0; y < size; y++) {
                    const float *src = tmp.data() + y * size + i;
                    float *dst = &out[y * size];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = start; x < end; x++)
                        dst[x] += g * src[x];
                }
            }
        };
        for (float& k : kernel)
            k += 1e-9f;
        for (int iter = 0; iter < ITERATIONS; iter++) {
            smooth(kernel, blurred);
            for (int i = 0; i < n; i++)
                ratio[i] = profile[i] / std::max(blurred[i], 1e-9f);
            smooth(ratio, blurred);
            for (int i = 0; i < n; i++)
                kernel[i] *= blurred[i];
        }
        sum = std::accumulate(kernel.begin(), kernel.end(), 0.0);
        for (int i = 0; i < n; i++)
            profile[i] = kernel[i] / sum;
    }

    struct field_summary {
        double smallest, median, largest; // FWHM of stars
        double elongation; // highest
        double target; // FWHM of the result
    };

    // Sets the grid and sizes of a field, whose ks is set, for an image and the models of its channels
    inline void init_field(psf_field& field, int width, int height, double step, const std::vector<profile_model>& models) {
        field.set_grid(width, height, models.size(), step);
        field.profile_size = models[0].get_size();
        field.kernels.resize((size_t) field.ks * field.ks * field.nx * field.ny * field.channels);
        field.profiles.resize((size_t) field.profile_size * field.profile_size * field.channels);
        field.source = { step };
        for (const profile_model& model : models)
            model.save(field.source);
    }

    // Fills a channel of the field, whose grid and sizes are set. Stars get the same size everywhere, relative to where
    // they are the smallest.
    inline field_summary fill_field(psf_field& field, int channel, const profile_model& model) {
        static constexpr double TARGET = 0.75, SMALLEST_TARGET = 1.6;
        const int size = model.get_size(), npixels = size * size, nodes = field.nx * field.ny;
        std::vector<float> profiles((size_t) nodes * npixels);
        std::vector<extent> extents(nodes);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
        for (int node = 0; node < nodes; node++) {
            float *profile = &profiles[(size_t) node * npixels];
            model.evaluate(2.0 * (node % field.nx) / (field.nx - 1) - 1.0, 2.0 * (node / field.nx) / (field.ny - 1) - 1.0, profile);
            extents[node] = measure_profile(profile, size);
        }
        std::vector<double> widths;
        field_summary summary = {};
        for (const extent& e : extents) {
            widths.push_back(e.fwhm);
            summary.elongation = std::max(summary.elongation, e.elongation);
        }
        std::sort(widths.begin(), widths.end());
        summary.smallest = widths.front();
        summary.median = widths[nodes / 2];
        summary.largest = widths.back();
        summary.target = std::max(SMALLEST_TARGET, TARGET * widths[nodes / 20]);

        std::vector<double> average(npixels, 0.0);
        for (int node = 0; node < nodes; node++)
            for (int i = 0; i < npixels; i++)
                average[i] += profiles[(size_t) node * npixels + i] / nodes;
        std::copy(average.begin(), average.end(), &field.profiles[(size_t) channel * npixels]);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
        for (int node = 0; node < nodes; node++) {
            float *profile = &profiles[(size_t) node * npixels];
            profile_to_kernel(profile, size, summary.target);
            // crop, or pad, to the size of kernels
            const int ks = field.ks, shift = (size - ks) / 2;
            float *kernel = field.kernel(channel, node % field.nx, node / field.nx);
            double sum = 0.0;
            for (int y = 0; y < ks; y++)
                for (int x = 0; x < ks; x++) {
                    const int u = x + shift, v = y + shift;
                    sum += kernel[y * ks + x] = u >= 0 && v >= 0 && u < size && v < size ? profile[v * size + u] : 0.f;
                }
            for (int i = 0; i < ks * ks; i++)
                kernel[i] /= sum;
        }
        return summary;
    }
}

namespace deconvolve {
    // Convolution of an image by the PSF
    template <typename T>
    class blur_operator {
    public:
        virtual ~blur_operator() = default;
        // in and out can be the same image
        virtual void convolve(const img_t<T>& in, img_t<T>& out) = 0;
        // Convolution by the flipped PSF, the exact adjoint
        virtual void correlate(const img_t<T>& in, img_t<T>& out) = 0;
    };

    // Same PSF everywhere
    template <typename T>
    class uniform_blur : public blur_operator<T> {
        img_t<std::complex<T>> freq;
        const fft::real_plan plan;
        img_t<std::complex<T>> K_otf; // The OTF of the flipped kernel is its conjugate

    public:
        // buffer has the size of images. It is overwritten
        uniform_blur(const img_t<T>& K, img_t<T>& buffer) : freq(buffer.w / 2 + 1, buffer.h, buffer.d),
                plan(buffer, freq, get_fftw_planner_flags()), K_otf(freq.w, freq.h, freq.d) {
            buffer.padcirc(K);
            // includes the normalisation of the inverse transform
            buffer.map(buffer * (T(K.d) / (K.sum() * T(buffer.w) * T(buffer.h))));
            plan.forward(buffer, K_otf);
        }
        void convolve(const img_t<T>& in, img_t<T>& out) override {
            plan.forward(in, freq);
            freq.map(freq * K_otf);
            plan.backward(freq, out);
        }
        void correlate(const img_t<T>& in, img_t<T>& out) override {
            plan.forward(in, freq);
            freq.map(freq * img::conj(K_otf));
            plan.backward(freq, out);
        }
    };

    // PSF that varies: the result is the sum of the images weighted around each node and then convolved by its
    // kernel. Interpolating before the convolution instead of after keeps the brightness of stars, and gives them
    // the right shape between nodes. The image is processed in blocks between nodes, where only 4 of them have an
    // influence: these are combined in Fourier space. Like with FFTs of the whole image, borders are periodic.
    template <typename T>
    class varying_blur : public blur_operator<T> {
        // Pixels of a row or column between two nodes
        struct span {
            int start, count;
            int nodes[2]; // the same one outside of the image: only the first weight is used
            std::vector<T> weights[2];
            int parts() const { return nodes[0] == nodes[1] ? 1 : 2; }
        };
        struct block {
            const span *x, *y;
        };
        const int w, h, r, nx;
        int tw = 0, th = 0; // size of the transforms
        std::vector<span> columns, rows;
        std::vector<block> blocks;
        std::vector<img_t<std::complex<T>>> otfs; // by node, empty if not used
        std::vector<img_t<T>> buffers; // results of the last blocks
        std::unique_ptr<fft::real_plan> plan;
        img_t<T> result;

        static int wrap(int i, int n) { return ((i % n) + n) % n; }

        // Blocks for size pixels from origin in the image
        static std::vector<span> split(int origin, int size, int nodes, double step) {
            std::vector<span> spans;
            for (int start = 0; start < size; ) {
                const int i = std::floor((origin + start) / step);
                int end = start + 1;
                while (end < size && std::floor((origin + end) / step) == i)
                    end++;
                span s = { start, end - start, { std::min(nodes - 1, std::max(0, i)), std::min(nodes - 1, std::max(0, i + 1)) }, {} };
                for (int p = start; p < end; p++) {
                    const double t = (origin + p) / step - i;
                    s.weights[0].push_back(s.parts() == 1 ? 1.0 : 1.0 - t);
                    s.weights[1].push_back(t);
                }
                spans.push_back(std::move(s));
                start = end;
            }
            return spans;
        }

        // sum += in * otf, or in * conj(otf)
        static void multiply_add(const img_t<std::complex<T>>& in, const img_t<std::complex<T>>& otf, bool conjugate, img_t<std::complex<T>>& sum) {
            const T *a = reinterpret_cast<const T*>(&in[0]), *b = reinterpret_cast<const T*>(&otf[0]);
            T *c = reinterpret_cast<T*>(&sum[0]);
            const T sign = conjugate ? T(-1) : T(1);
            const int n = in.size;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i = 0; i < n; i++) {
                const T re = b[2 * i], im = sign * b[2 * i + 1];
                c[2 * i] += a[2 * i] * re - a[2 * i + 1] * im;
                c[2 * i + 1] += a[2 * i] * im + a[2 * i + 1] * re;
            }
        }

        // Calls op(position in the image, position in the block, count) for parts of rows of the block with a margin of r
        template <typename F>
        void for_each_run(const span& s, const F& op) const {
            for (int x = 0, at = wrap(s.start - r, w), left = s.count + 2 * r; left > 0;) {
                const int n = std::min(left, w - at);
                op(at, x, n);
                x += n;
                left -= n;
                at = 0;
            }
        }

        // in weighted around each node, convolved, with a margin of r
        void convolve_block(const img_t<T>& in, const block& b, img_t<T>& buffer, img_t<std::complex<T>>& freq, img_t<std::complex<T>>& sum) const {
            sum.set_value(std::complex<T>(0));
            for (int j = 0; j < b.y->parts(); j++)
                for (int i = 0; i < b.x->parts(); i++) {
                    buffer.set_value(T(0));
                    const T *wx = b.x->weights[i].data();
                    for (int y = 0; y < b.y->count; y++) {
                        const T *src = &in[(size_t) (b.y->start + y) * w + b.x->start], wy = b.y->weights[j][y];
                        T *dst = &buffer[(size_t) y * tw];
                        for (int x = 0; x < b.x->count; x++)
                            dst[x] = src[x] * (wx[x] * wy);
                    }
                    plan->forward(buffer, freq);
                    multiply_add(freq, otfs[b.y->nodes[j] * nx + b.x->nodes[i]], false, sum);
                }
            plan->backward(sum, buffer);
        }

        // Adjoint: directly adds to the result, as only this block writes there
        void correlate_block(const img_t<T>& in, const block& b, img_t<T>& buffer, img_t<std::complex<T>>& freq, img_t<std::complex<T>>& sum) {
            buffer.set_value(T(0));
            for (int y = 0; y < b.y->count + 2 * r; y++) {
                const T *src = &in[(size_t) wrap(b.y->start - r + y, h) * w];
                T *dst = &buffer[(size_t) y * tw];
                for_each_run(*b.x, [&](int at, int x, int n) { std::copy_n(src + at, n, dst + x); });
            }
            plan->forward(buffer, freq);
            for (int j = 0; j < b.y->parts(); j++)
                for (int i = 0; i < b.x->parts(); i++) {
                    sum.set_value(std::complex<T>(0));
                    multiply_add(freq, otfs[b.y->nodes[j] * nx + b.x->nodes[i]], true, sum);
                    plan->backward(sum, buffer);
                    const T *wx = b.x->weights[i].data();
                    for (int y = 0; y < b.y->count; y++) {
                        const T *src = &buffer[(size_t) y * tw], wy = b.y->weights[j][y];
                        T *dst = &result[(size_t) (b.y->start + y) * w + b.x->start];
                        for (int x = 0; x < b.x->count; x++)
                            dst[x] += src[x] * (wx[x] * wy);
                    }
                }
        }

        void apply(const img_t<T>& in, img_t<T>& out, bool adjoint) {
            assert(in.w == w && in.h == h && in.d == 1);
            result.resize(w, h);
            const int nb_blocks = blocks.size(), batch = buffers.size();
#ifdef _OPENMP
#pragma omp parallel num_threads(com.max_thread) if (com.max_thread > 1)
#endif
            {
                img_t<std::complex<T>> freq(tw / 2 + 1, th), sum(tw / 2 + 1, th);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int y = 0; y < h; y++)
                    std::fill_n(&result[(size_t) y * w], w, T(0));
                if (adjoint) {
                    img_t<T> buffer(tw, th);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
                    for (int k = 0; k < nb_blocks; k++)
                        correlate_block(in, blocks[k], buffer, freq, sum);
                } else {
                    for (int first = 0; first < nb_blocks; first += batch) {
                        const int count = std::min(batch, nb_blocks - first);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
                        for (int k = 0; k < count; k++)
                            convolve_block(in, blocks[first + k], buffers[k], freq, sum);
                        // Always add blocks in the same order: the result doesn't depend on the number of threads
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                        for (int line = 0; line < h; line++) {
                            T *dst = &result[(size_t) line * w];
                            for (int k = 0; k < count; k++) {
                                const block& b = blocks[first + k];
                                for (int y = wrap(line - b.y->start + r, h); y < b.y->count + 2 * r; y += h) {
                                    const T *src = &buffers[k][(size_t) y * tw];
                                    for_each_run(*b.x, [&](int at, int x, int n) {
                                        for (int i = 0; i < n; i++)
                                            dst[at + i] += src[x + i];
                                    });
                                }
                            }
                        }
                    }
                }
            }
            out.resize(w, h);
            std::swap(out.data, result.data);
        }

    public:
        // (x0, y0) is the position in the image of the first pixel of the images to convolve, of size width x height
        varying_blur(const psf_field& field, int channel, int width, int height, int x0, int y0) :
                w(width), h(height), r(field.ks / 2), nx(field.nx), columns(split(x0, w, field.nx, field.step_x())),
                rows(split(y0, h, field.ny, field.step_y())), otfs(field.nx * field.ny) {
            for (const span& s : columns)
                tw = std::max(tw, s.count + 2 * r);
            for (const span& s : rows)
                th = std::max(th, s.count + 2 * r);
            while (!fft::is_optimal_size(tw))
                tw++;
            while (!fft::is_optimal_size(th))
                th++;
            std::vector<char> used(otfs.size(), 0);
            for (const span& y : rows)
                for (const span& x : columns) {
                    blocks.push_back({ &x, &y });
                    for (int k = 0; k < 4; k++)
                        used[y.nodes[k / 2] * nx + x.nodes[k % 2]] = 1;
                }
            const int threads = std::max(1, com.max_thread);
            buffers.resize(std::min<size_t>(blocks.size(), 4 * threads), img_t<T>(tw, th));
            {
                img_t<T> real(tw, th);
                img_t<std::complex<T>> freq(tw / 2 + 1, th);
                // small and used very often: worth the time to measure the best plan
                plan = std::make_unique<fft::real_plan>(real, freq, FFTW_MEASURE, 1);
            }
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
            {
                img_t<T> buffer(tw, th);
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
                for (int k = 0; k < (int) otfs.size(); k++) {
                    if (!used[k])
                        continue;
                    const float *K = field.kernel(channel, k % nx, k / nx);
                    const T scale = T(1) / (T(tw) * T(th)); // the inverse transform is unnormalised
                    buffer.set_value(T(0));
                    // centred on (r, r): the results, or what is correlated, start r pixels before blocks
                    for (int y = 0; y < field.ks; y++)
                        for (int x = 0; x < field.ks; x++)
                            buffer(x, y) = K[y * field.ks + x] * scale;
                    otfs[k].resize(tw / 2 + 1, th);
                    plan->forward(buffer, otfs[k]);
                }
            }
        }
        varying_blur(const varying_blur&) = delete;

        void convolve(const img_t<T>& in, img_t<T>& out) override { apply(in, out, false); }
        void correlate(const img_t<T>& in, img_t<T>& out) override { apply(in, out, true); }
    };
}
