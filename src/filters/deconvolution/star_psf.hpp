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
#include <cmath>
#include <vector>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_noise.hpp"
#include "filters/deconvolution/regularization.hpp"

// PSF for the deconvolution of star fields, from the profile of the stars of an image.
//
// Deconvolution by the exact profile of stars tries to make them points. Pixels can't represent that, and the
// faint wings of stars are never known well enough: dark holes and ripples form around all but the faintest stars.
// Instead, the PSF is what makes stars of a smaller but finite size look like the observed ones: a Gaussian, that
// is narrower than stars. The halo of bright stars remains, as it is not part of it.
namespace star_psf {
    struct position { double x, y; }; // in the rows and columns of the image data

    // Moffat profile: (1 + a x^2 + 2 b x y + c y^2)^-beta
    struct moffat {
        double a, b, c, beta;
        int nb_stars = 0; // used to measure it, 0 if it could not be

        double operator()(double x, double y) const {
            return std::pow(1.0 + a * x * x + 2.0 * b * x * y + c * y * y, -beta);
        }
        bool valid() const {
            return a > 0.0 && c > 0.0 && a * c > b * b && std::isfinite(a + c + beta);
        }
        // squares of the inverse of the largest and smallest radii, where the quadratic form is 1
        double smallest() const { return 0.5 * (a + c) - std::hypot(0.5 * (a - c), b); }
        double largest() const { return 0.5 * (a + c) + std::hypot(0.5 * (a - c), b); }
        double fwhm_max() const { return 2.0 * std::sqrt((std::pow(2.0, 1.0 / beta) - 1.0) / smallest()); }
        double fwhm_min() const { return 2.0 * std::sqrt((std::pow(2.0, 1.0 / beta) - 1.0) / largest()); }
        // of the longest axis, in degrees, with the sign convention of the angle of stars
        double angle() const { return -90.0 / M_PI * std::atan2(-2.0 * b, c - a); }
        // circular profile with the same area
        void make_symmetric() {
            a = c = std::sqrt(a * c - b * b);
            b = 0.0;
        }
    };

    // Gaussian PSF to make stars with the given profile smaller. In colour images, the size of stars decreases in the
    // same proportion in all channels, which keeps their colours.
    struct gaussian {
        // Relative to the FWHM of stars. With more than that, rings form around stars without much of a halo,
        // whatever their size
        static constexpr double WIDTH = 0.8;
        double longest, shortest, direction; // FWHM of the axes, angle of the longest one

        explicit gaussian(const moffat& stars) : longest(WIDTH * stars.fwhm_max()), shortest(WIDTH * stars.fwhm_min()),
                direction(0.5 * std::atan2(-2.0 * stars.b, stars.c - stars.a)) {}
        // Odd size of the kernel needed
        int kernel_size() const {
            return 2 * (int) std::ceil(1.7 * longest) + 1;
        }
        // Fills a size x size kernel with a sum of 1
        void fill(float *kernel, int size) const {
            static constexpr double FACTOR = 2.772588722239781; // 4 ln(2)
            const int r = size / 2;
            const double cosine = std::cos(direction), sine = std::sin(direction);
            double sum = 0.0;
            for (int y = -r, i = 0; y <= r; y++)
                for (int x = -r; x <= r; x++, i++) {
                    const double u = (x * cosine + y * sine) / longest, v = (y * cosine - x * sine) / shortest;
                    kernel[i] = std::exp(-FACTOR * (u * u + v * v));
                    sum += kernel[i];
                }
            for (int i = 0; i < size * size; i++)
                kernel[i] /= sum;
        }
    };

    struct candidate {
        double x, y, peak;
        bool bright; // close to the maximum of the image: maybe saturated
    };

    inline double median(std::vector<float>& v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    }

    // Finds the exact centre of a star from an approximate position. Returns false if it can't be used.
    inline bool locate(const img_t<float>& f, position p, double fwhm, int radius, double noise, double maximum, candidate& star) {
        static constexpr int SEARCH = 3; // pixels
        static constexpr double CONTRAST = 30.0, SATURATION = 0.8;
        int cx = std::lround(p.x), cy = std::lround(p.y);
        const int margin = radius + SEARCH + 2;
        if (cx < margin || cy < margin || cx >= f.w - margin || cy >= f.h - margin)
            return false;
        // brightest 3x3 square, not to be misled by noise or hot pixels
        double best = -1e30;
        int bx = cx, by = cy;
        for (int y = cy - SEARCH; y <= cy + SEARCH; y++)
            for (int x = cx - SEARCH; x <= cx + SEARCH; x++) {
                double sum = 0.0;
                for (int j = -1; j <= 1; j++)
                    for (int i = -1; i <= 1; i++)
                        sum += f(x + i, y + j);
                if (sum > best) {
                    best = sum;
                    bx = x;
                    by = y;
                }
            }
        std::vector<float> border;
        for (int y = -radius; y <= radius; y++)
            for (int x = -radius; x <= radius; x++) {
                const double r2 = x * x + y * y;
                if (r2 <= radius * radius && r2 > 0.64 * radius * radius)
                    border.push_back(f(bx + x, by + y));
            }
        const double background = median(border);
        // centroid weighted by a Gaussian of about the size of the star
        const double s2 = 2.0 * std::pow(fwhm / 2.3548, 2.0);
        const int box = std::min(radius, (int) std::ceil(1.5 * fwhm));
        double x0 = bx, y0 = by;
        for (int iter = 0; iter < 20; iter++) {
            double sum = 0.0, dx = 0.0, dy = 0.0;
            for (int y = by - box; y <= by + box; y++)
                for (int x = bx - box; x <= bx + box; x++) {
                    const double u = x - x0, v = y - y0;
                    const double weighted = std::exp(-(u * u + v * v) / s2) * (f(x, y) - background);
                    sum += weighted;
                    dx += weighted * u;
                    dy += weighted * v;
                }
            if (!(sum > 0.0))
                return false;
            x0 += 2.0 * dx / sum;
            y0 += 2.0 * dy / sum;
            if (!(std::hypot(x0 - bx, y0 - by) < 2.0))
                return false;
            if (std::hypot(dx, dy) < 1e-4 * sum)
                break;
        }
        double top = 0.0;
        for (int y = -1; y <= 1; y++)
            for (int x = -1; x <= 1; x++)
                top = std::max(top, (double) f(bx + x, by + y));
        star = { x0, y0, top - background, top > SATURATION * maximum };
        return star.peak > CONTRAST * noise;
    }

    // Normal equations of a star for the changes of a, b, c and beta, after eliminating its brightness and background
    struct equations {
        std::array<double, 16> matrix;
        std::array<double, 4> vector;
        double cost;
    };

    inline equations accumulate(const img_t<float>& f, const candidate& star, const moffat& model, const moffat& reference, int radius, double noise) {
        static constexpr double ACCURACY = 0.05; // of the model, relative to it: the PSF is not exactly a Moffat profile
        static constexpr double OUTLIER = 2.0; // neighbours, in standard deviations
        const int cx = std::lround(star.x), cy = std::lround(star.y);
        const int side = 2 * radius + 1;
        std::vector<double> m(side * side);
        std::vector<double> weight(side * side, 0.0);
        const double n2 = std::pow(noise / star.peak, 2.0);
        auto for_each = [&](auto op) {
            for (int j = 0, i = 0; j < side; j++)
                for (int k = 0; k < side; k++, i++) {
                    const int x = k - radius, y = j - radius;
                    if (x * x + y * y <= radius * radius)
                        op(i, cx + x - star.x, cy + y - star.y, f(cx + x, cy + y) / star.peak);
                }
        };
        for_each([&](int i, double x, double y, double) {
            m[i] = model(x, y);
            weight[i] = 1.0 / (n2 + std::pow(ACCURACY * reference(x, y), 2.0));
        });
        const std::vector<double> variance(weight);
        // brightness and background, ignoring neighbours
        double amplitude = 1.0, background = 0.0, cost = 0.0;
        for (int iter = 0; iter < 10; iter++) {
            double s = 0.0, sm = 0.0, smm = 0.0, sd = 0.0, smd = 0.0;
            for_each([&](int i, double, double, double d) {
                s += weight[i];
                sm += weight[i] * m[i];
                smm += weight[i] * m[i] * m[i];
                sd += weight[i] * d;
                smd += weight[i] * m[i] * d;
            });
            const double det = s * smm - sm * sm;
            if (det > 0.0) {
                amplitude = (s * smd - sm * sd) / det;
                background = (smm * sd - sm * smd) / det;
            }
            cost = 0.0;
            for_each([&](int i, double, double, double d) {
                const double r = d - background - amplitude * m[i];
                const double outlier = 1.0 + r * r * variance[i] / (OUTLIER * OUTLIER);
                weight[i] = variance[i] / outlier;
                cost += OUTLIER * OUTLIER * std::log(outlier);
            });
        }
        double N[6][6] = { { 0.0 } }, g[6] = { 0.0 };
        for_each([&](int i, double x, double y, double d) {
            const double q = std::pow(m[i], -1.0 / model.beta); // 1 + quadratic form
            const double slope = -amplitude * model.beta * m[i] / q;
            const double J[6] = { slope * x * x, slope * 2.0 * x * y, slope * y * y, -amplitude * m[i] * std::log(q), m[i], 1.0 };
            const double r = d - background - amplitude * m[i];
            for (int k = 0; k < 6; k++) {
                g[k] += weight[i] * J[k] * r;
                for (int l = 0; l < 6; l++)
                    N[k][l] += weight[i] * J[k] * J[l];
            }
        });
        // eliminate the last two unknowns
        for (int p = 5; p >= 4; p--)
            for (int k = 0; k < p; k++) {
                const double factor = N[k][p] / N[p][p];
                g[k] -= factor * g[p];
                for (int l = 0; l < p; l++)
                    N[k][l] -= factor * N[p][l];
            }
        equations result;
        for (int k = 0; k < 4; k++) {
            result.vector[k] = g[k];
            for (int l = 0; l < 4; l++)
                result.matrix[4 * k + l] = N[k][l];
        }
        result.cost = cost;
        return result;
    }

    // Solves the 4 x 4 symmetric system with Levenberg's damping, relative to the diagonal
    inline std::array<double, 4> solve(const equations& e, double damping) {
        double M[4][5];
        for (int k = 0; k < 4; k++) {
            for (int l = 0; l < 4; l++)
                M[k][l] = e.matrix[4 * k + l] * (k == l ? 1.0 + damping : 1.0);
            M[k][4] = e.vector[k];
        }
        for (int p = 0; p < 4; p++) // positive definite: no pivoting needed
            for (int k = 0; k < 4; k++) {
                if (k == p)
                    continue;
                const double factor = M[k][p] / M[p][p];
                for (int l = p; l < 5; l++)
                    M[k][l] -= factor * M[p][l];
            }
        return { M[0][4] / M[0][0], M[1][4] / M[1][1], M[2][4] / M[2][2], M[3][4] / M[3][3] };
    }

    // Fits the profile to the stars of a single channel image. positions need to be within 3 pixels of stars,
    // whose approximate FWHM is given. The result has no stars if none could be used.
    inline moffat fit(const img_t<float>& f, const std::vector<position>& positions, double fwhm) {
        static constexpr size_t MAX_STARS_USED = 200;
        static constexpr double LOWEST_BETA = 1.3, HIGHEST_BETA = 20.0; // close to a Gaussian
        assert(f.d == 1);
        fwhm = std::min(15.0, std::max(1.5, fwhm));
        const int radius = std::max(8, (int) std::ceil(5.0 * fwhm));
        const double noise = std::max(imgops::noise_level(f), 1e-7), maximum = f.max();

        std::vector<candidate> stars;
        for (const position& p : positions) {
            candidate star;
            if (locate(f, p, fwhm, radius, noise, maximum, star))
                stars.push_back(star);
        }
        // saturated stars have the wrong profile. If there is nothing else, they are only the brightest ones
        const auto usable = std::stable_partition(stars.begin(), stars.end(), [](const candidate& s) { return !s.bright; });
        if (usable != stars.begin())
            stars.erase(usable, stars.end());
        std::sort(stars.begin(), stars.end(), [](const candidate& s, const candidate& t) { return s.peak > t.peak; });
        if (stars.size() > MAX_STARS_USED)
            stars.resize(MAX_STARS_USED);

        moffat model = { 0.0, 0.0, 0.0, 3.0 };
        model.a = model.c = 4.0 * (std::pow(2.0, 1.0 / model.beta) - 1.0) / (fwhm * fwhm);
        if (stars.empty())
            return model;

        std::vector<equations> parts(stars.size());
        moffat reference = model; // for the weights of pixels, which must not change while minimising
        auto evaluate = [&](const moffat& trial) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
            for (size_t i = 0; i < stars.size(); i++)
                parts[i] = accumulate(f, stars[i], trial, reference, radius, noise);
            equations total = parts[0];
            for (size_t i = 1; i < parts.size(); i++) {
                for (int k = 0; k < 16; k++)
                    total.matrix[k] += parts[i].matrix[k];
                for (int k = 0; k < 4; k++)
                    total.vector[k] += parts[i].vector[k];
                total.cost += parts[i].cost;
            }
            return total;
        };
        for (int round = 0; round < 3; round++) {
            reference = model;
            equations current = evaluate(model);
            double damping = 1e-3;
            for (int iter = 0; iter < 30 && damping < 1e6; iter++) {
                const std::array<double, 4> step = solve(current, damping);
                moffat trial = model;
                trial.a += step[0];
                trial.b += step[1];
                trial.c += step[2];
                trial.beta = std::min(HIGHEST_BETA, std::max(LOWEST_BETA, trial.beta + step[3]));
                const equations next = trial.valid() ? evaluate(trial) : current;
                if (!trial.valid() || !(next.cost <= current.cost)) {
                    damping *= 10.0;
                    continue;
                }
                const bool converged = std::fabs(trial.beta - model.beta) < 1e-4 * model.beta && std::fabs(step[0]) < 1e-4 * model.a
                        && std::fabs(step[1]) < 1e-4 * model.a && std::fabs(step[2]) < 1e-4 * model.c;
                model = trial;
                current = next;
                damping = std::max(1e-6, damping * 0.1);
                if (converged)
                    break;
            }
        }
        model.nb_stars = stars.size();
        return model;
    }
}
