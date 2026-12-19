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
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

#include "algos/img_t/image.hpp"
#include "core/gui_iface.h"
#include "core/processing.h" // for processing_should_continue()
#include "core/siril.h"
#include "core/siril_log.h" // for siril_log_message()
#include "filters/deconvolution/deconvolution.h"
#include "filters/deconvolution/fft.hpp"
#include "filters/deconvolution/regularization.hpp"

namespace deconvolve {
    // Wiener filter, for a constant ratio sigma between the power spectra of the noise and of the image.
    // It is scaled to keep the brightness of the image: the gain is 1 at the zero frequency.
    // Single channel. x and f can be the same image.
    template <typename T>
    void wiener_deconvolve(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T sigma) {
        assert(f.d == 1);
        assert(K.w % 2); // kernel must be odd in both dimensions
        assert(K.h % 2);
        const double sliceprogress = (double) f.slices_complete / f.total_slices;
        const int w = f.w, h = f.h, hw = w / 2 + 1;

        img_t<T> buffer(w, h);
        img_t<std::complex<T>> K_otf(hw, h), freq(hw, h);
        const fft::real_plan plan(buffer, freq, get_fftw_planner_flags());

        buffer.padcirc(K);
        buffer.map(buffer * (T(1) / K.sum()));
        plan.forward(buffer, K_otf);
        if (sequence_is_running == 0)
            gui_iface.set_progress(std::min(1.0, sliceprogress + 0.33 / f.total_slices), _("Wiener deconvolution..."));

        plan.forward(f, freq);
        if (sequence_is_running == 0)
            gui_iface.set_progress(std::min(1.0, sliceprogress + 0.67 / f.total_slices), _("Wiener deconvolution..."));

        const T scale = (T(1) + sigma) / (T(w) * T(h)); // the inverse transform is unnormalised
        regularization::for_each_band(h, [&](int start, int end) {
            for (int i = start * hw; i < end * hw; i++) {
                // never zero, even without noise
                const T denom = std::max(std::norm(K_otf[i]) + sigma, std::numeric_limits<T>::min());
                freq[i] *= std::conj(K_otf[i]) * (scale / denom);
            }
        });
        x.resize(f);
        plan.backward(freq, x);
        if (sequence_is_running == 0)
            gui_iface.set_progress(std::min(1.0, sliceprogress + 1.0 / f.total_slices), _("Wiener deconvolution..."));
    }

    // Number of pixels of the PSF above half of its maximum
    template <typename T>
    int half_maximum_area(const img_t<T>& K) {
        const T half = K.max() / T(2);
        int area = 0;
        for (int i = 0; i < K.size; i++)
            area += K[i] > half;
        return area;
    }

    // Distance up to which rings form: a bit more than twice the FWHM of the PSF
    template <typename T>
    int ring_radius(const img_t<T>& K) {
        return std::min(64, std::max(4, (int) std::lround(2.25 * 2.0 * std::sqrt(half_maximum_area(K) / 3.14159265))));
    }

            // Minimum (or maximum) of the (2r+1)x(2r+1) neighbourhood of each pixel
            template <typename T, typename Op>
            void local_extremum(const img_t<T>& in, img_t<T>& tmp, img_t<T>& out, int r, Op op) {
                const int w = in.w, h = in.h;
#ifdef _OPENMP
#pragma omp parallel num_threads(com.max_thread) if (com.max_thread > 1)
#endif
                {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                    for (int y = 0; y < h; y++) {
                        const T *src = &in[y * w];
                        T *dst = &tmp[y * w];
                        std::copy(src, src + w, dst);
                        for (int k = 1; k <= std::min(r, w - 1); k++) {
                            for (int x = 0; x < w - k; x++)
                                dst[x] = op(dst[x], src[x + k]);
                            for (int x = k; x < w; x++)
                                dst[x] = op(dst[x], src[x - k]);
                        }
                    }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                    for (int y = 0; y < h; y++) {
                        T *dst = &out[y * w];
                        std::copy(&tmp[y * w], &tmp[y * w] + w, dst);
                        for (int j = std::max(0, y - r); j <= std::min(h - 1, y + r); j++) {
                            const T *src = &tmp[j * w];
                            for (int x = 0; x < w; x++)
                                dst[x] = op(dst[x], src[x]);
                        }
                    }
                }
            }

    // Convolution by a Gaussian. in and out can be the same image
    template <typename T>
    void smooth(const img_t<T>& in, img_t<T>& out, double sigma) {
        const int w = in.w, h = in.h, r = std::max(1, (int) std::ceil(3.0 * sigma));
        std::vector<T> weights(r + 1);
        double sum = 0.0;
        for (int k = 0; k <= r; k++)
            sum += (k ? 2.0 : 1.0) * std::exp(-k * k / (2.0 * sigma * sigma));
        for (int k = 0; k <= r; k++)
            weights[k] = std::exp(-k * k / (2.0 * sigma * sigma)) / sum;
        img_t<T> tmp(w, h);
        regularization::for_each_band(h, [&](int start, int end) {
            for (int y = start; y < end; y++) {
                const T *src = &in[y * w];
                T *dst = &tmp[y * w];
                for (int x = 0; x < w; x++)
                    dst[x] = weights[0] * src[x];
                for (int k = 1; k <= r; k++) {
                    const T *above = &in[std::max(0, y - k) * w], *below = &in[std::min(h - 1, y + k) * w];
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++)
                        dst[x] += weights[k] * (above[x] + below[x]);
                }
            }
        });
        regularization::for_each_band(h, [&](int start, int end) {
            std::vector<T> buffer(w + 2 * r);
            T *row = buffer.data() + r;
            for (int y = start; y < end; y++) {
                const T *src = &tmp[y * w];
                T *dst = &out[y * w];
                std::copy(src, src + w, row);
                std::fill(buffer.begin(), buffer.begin() + r, src[0]);
                std::fill(buffer.end() - r, buffer.end(), src[w - 1]);
                for (int x = 0; x < w; x++)
                    dst[x] = weights[0] * row[x];
                for (int k = 1; k <= r; k++) {
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int x = 0; x < w; x++)
                        dst[x] += weights[k] * (row[x - k] + row[x + k]);
                }
            }
        });
    }

    // Detection of ringing for the Richardson-Lucy stopping criterion. Deconvolution artefacts
    // show as dark rings around stars and other sharp, bright structures, darker than anything
    // the observed image has nearby. Count the pixels where an estimate has such a dip, as a
    // percentage of the pixels that are close to high contrast structures. Pixels that were
    // already among the darkest of their neighbourhood are left out: these are genuine dark
    // details, for example on planets, that deconvolution is expected to deepen.
    template <typename T>
    class ringing_monitor {
        // thresholds, in units of the background noise
        static constexpr double DIP = 3.0, CONTRAST = 40.0, HEIGHT = 20.0;
        img_t<T> floor; // value under which a pixel is in a dip, lowest() where it is not checked
        long nb_reference = 0;

    public:
        typedef typename img_t<T>::SliceRegion region;

        // Only the pixels of the given region are counted. noise is the standard deviation of the noise
        ringing_monitor(const img_t<T>& f, const img_t<T>& K, double noise, const region& counted) {
            assert(f.d == 1);
            floor.resize(f);
            img_t<T> tmp(f.w, f.h), high(f.w, f.h);
            const int r = ring_radius(K);
            local_extremum(f, tmp, floor, r, [](T a, T b) { return b < a ? b : a; });
            local_extremum(f, tmp, high, r, [](T a, T b) { return b > a ? b : a; });
            const double sigma = std::max(noise, 1e-6); // images are normalised to 1: not below rounding errors
            const T dip = DIP * sigma, contrast = CONTRAST * sigma, height = HEIGHT * sigma;
            long count = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) reduction(+:count) if (com.max_thread > 1)
#endif
            for (int i = 0; i < f.size; i++) {
                const T low = floor[i];
                const int x = i % f.w - counted.x, y = i / f.w - counted.y;
                const bool reference = high[i] - low > contrast && x >= 0 && x < counted.w && y >= 0 && y < counted.h;
                count += reference;
                floor[i] = reference && f[i] - low > height ? low - dip : std::numeric_limits<T>::lowest();
            }
            nb_reference = count;
        }

        // Number of pixels close to high contrast structures
        long nb_references() const {
            return nb_reference;
        }

        // Number of these that are in a dip
        long nb_dips(const img_t<T>& est) const {
            if (nb_reference == 0)
                return 0;
            long count = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) reduction(+:count) if (com.max_thread > 1)
#endif
            for (int i = 0; i < est.size; i++)
                count += est[i] < floor[i];
            return count;
        }

        // Percentage of the pixels close to high contrast structures that are in a dip
        double percentage(const img_t<T>& est) const {
            return nb_reference > 0 ? 100.0 * nb_dips(est) / nb_reference : 0.0;
        }
    };

    // Prevention of dark rings around stars: close to high contrast structures, the estimate is not allowed to
    // be darker than the local background, which is the smoothed local minimum of the observed image. Without
    // rings, the light that they would take is not added to brighter rings around them either.
    // Surfaces of planets have genuine details that are darker than that: it only suits star fields.
    template <typename T>
    class star_protection {
        // in units of the background noise
        static constexpr double CONTRAST = 40.0, HEIGHT = 1.0, FADE = 3.0, TEXTURE = 2.5;
        double sigma;
        img_t<T> background, weight;
        std::vector<int> saturated; // indices of the pixels

        // Finds the cores of saturated stars: areas close to the maximum of the image, 1, that are too large to be
        // the top of an unsaturated star, but not too large to be a star. With a margin of one pixel, whose value
        // is also wrong in stacked images.
        void find_saturated(const img_t<T>& f, const img_t<T>& K) {
            static constexpr double CLOSE = 0.8;
            const int w = f.w, h = f.h, r = 4 * ring_radius(K);
            const size_t smallest = std::max(6, half_maximum_area(K)), largest = 3 * r * r;
            std::vector<char> visited(f.size, 0);
            std::vector<int> area;
            for (int start = 0; start < f.size; start++) {
                if (visited[start] || !(f[start] > T(CLOSE)))
                    continue;
                area.assign(1, start);
                visited[start] = 1;
                for (size_t i = 0; i < area.size(); i++) {
                    const int x = area[i] % w, y = area[i] / w;
                    for (int v = std::max(0, y - 1); v <= std::min(h - 1, y + 1); v++)
                        for (int u = std::max(0, x - 1); u <= std::min(w - 1, x + 1); u++) {
                            const int j = v * w + u;
                            if (!visited[j] && f[j] > T(CLOSE)) {
                                visited[j] = 1;
                                area.push_back(j);
                            }
                        }
                }
                if (area.size() >= smallest && area.size() <= largest) {
                    for (int i : area)
                        for (int v = std::max(0, i / w - 1); v <= std::min(h - 1, i / w + 1); v++)
                            for (int u = std::max(0, i % w - 1); u <= std::min(w - 1, i % w + 1); u++)
                                saturated.push_back(v * w + u);
                }
            }
        }

        static double background_sigma(int r) {
            return r / 2.0;
        }

    public:
        // Distance of the furthest pixels of the observed image that have an influence on a pixel
        static int reach(const img_t<T>& K) {
            const int r = ring_radius(K);
            return r + 1 + (int) std::ceil(3.0 * background_sigma(r)) + 5;
        }

        // noise is the standard deviation of the noise
        star_protection(const img_t<T>& f, const img_t<T>& K, double noise) :
                sigma(std::max(noise, 1e-6)), background(f.w, f.h), weight(f.w, f.h) {
            assert(f.d == 1);
            const int r = ring_radius(K);
            img_t<T> smoothed(f.w, f.h), tmp(f.w, f.h);
            smooth(f, smoothed, 1.5);
            local_extremum(smoothed, tmp, background, r + 1, [](T a, T b) { return b < a ? b : a; });
            smooth(background, background, background_sigma(r));
            local_extremum(f, tmp, weight, r, [](T a, T b) { return b > a ? b : a; });
            const T scale = 1.0 / sigma;
            // progressive limits, not to leave visible edges
            weight.map(img::max(T(0), img::min(T(1), (weight - background) * T(scale / CONTRAST) - T(0.5)))
                * img::max(T(0), img::min(T(1), ((smoothed - background) * scale - T(HEIGHT)) * T(1.0 / FADE))));
            local_extremum(weight, tmp, smoothed, 1, [](T a, T b) { return b > a ? b : a; });
            smooth(smoothed, weight, 1.0);
            find_saturated(f, K);
        }

        // The real brightness of saturated pixels is at least the observed one: the estimate convolved by the PSF
        // is not wrong if it is brighter. Otherwise dark rings form in and around the core of these stars.
        void allow_saturation(img_t<T>& blurred, const img_t<T>& f) const {
            for (int i : saturated)
                blurred[i] = std::min(blurred[i], f[i]);
        }

        void apply(img_t<T>& est) const {
            est.map(est + weight * img::max(T(0), background - est));
        }

        // Where the estimate is held at the local background it is perfectly smooth, which shows as discs around
        // stars. Gives it the noise of the observed image f there. blurred is the estimate convolved by the PSF.
        void add_texture(img_t<T>& est, const img_t<T>& f, const img_t<T>& blurred) const {
            const T limit = TEXTURE * sigma, fade = 1.0 / (FADE * sigma);
            est.map(est + img::max(-limit, img::min(limit, f - blurred)) * weight
                * img::max(T(0), img::min(T(1), T(1) - (est - background) * fade)));
        }
    };

    // Stopping criterion of Richardson-Lucy: the percentage of ringing pixels in the whole image. If it is
    // processed in slices, these must all do the same number of iterations, otherwise they would look
    // different. Ringing pixels are then added up over slices for each iteration, so the number of iterations
    // can only decrease from a slice to the next, down to the right one after the last slice.
    template <typename T>
    struct ringing_criterion {
        double limit; // percentage
        double noise;
        int iterations; // number to do, as known so far
        long nb_reference = -1; // of the whole image, set by the solver if it is processed at once
        bool stopped = false; // the limit was exceeded
        typename img_t<T>::SliceRegion counted;
        int done = 0; // by the last slice
        std::vector<long> nb_dips; // by iteration

        // Adds the ringing pixels of a slice. Returns true if the limit is exceeded at this iteration.
        bool add(int iter, long count) {
            if ((int) nb_dips.size() <= iter)
                nb_dips.resize(iter + 1);
            nb_dips[iter] += count;
            return nb_reference > 0 && 100.0 * nb_dips[iter] / nb_reference > limit;
        }
    };

    inline void log_ringing_stop(int iteration) {
        siril_log_message("%s %d\n", _("Richardson-Lucy halted early by the stopping criterion after iteration"), iteration);
    }

    // Returns true if iterations must stop because of ringing, after reverting est to the
    // previous estimate, which was within the limit. The first iteration is always kept.
    template <typename T>
    bool stop_on_ringing(const ringing_monitor<T>& monitor, img_t<T>& est, const img_t<T>& previous, ringing_criterion<T>& criterion, int iter) {
        criterion.done = iter + 1;
        if (!criterion.add(iter, monitor.nb_dips(est)))
            return false;
        if (iter > 0)
            est.map(previous);
        criterion.done = criterion.iterations = std::max(iter, 1);
        criterion.stopped = true;
        return true;
    }

    template <typename T>
    void rl_deconvolve_fft(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T lambda, int maxiter, regtype_t regtype, float stepsize, T noise_threshold = T(0), ringing_criterion<T> *ringing = nullptr, double protection_noise = -1.0) {
        assert(K.w % 2);
        assert(K.h % 2);
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        // Protection of stars from ringing, unless the noise level given for it is negative
        std::unique_ptr<const star_protection<T>> protection;
        if (protection_noise >= 0.0)
            protection = std::make_unique<const star_protection<T>>(f, K, protection_noise);
        // The monitor is created before other images: it needs two more temporary images, but then keeps only one
        std::unique_ptr<const ringing_monitor<T>> monitor;
        if (ringing) {
            monitor = std::make_unique<const ringing_monitor<T>>(f, K, ringing->noise, ringing->counted);
            if (ringing->nb_reference < 0)
                ringing->nb_reference = monitor->nb_references();
            maxiter = std::min(maxiter, ringing->iterations);
        }
        const bool keep_previous = ringing != nullptr;
        const bool tv = regtype == REG_TV_GRAD || regtype == REG_TV_MULT;
        const bool fh = regtype == REG_FH_GRAD || regtype == REG_FH_MULT;
        const bool wavelet = regtype == REG_WAVELET_GRAD || regtype == REG_WAVELET_MULT;

        img_t<T> ratio(f.w, f.h, f.d);
        img_t<std::complex<T>> ratio_ft(f.w / 2 + 1, f.h, f.d);
        const fft::real_plan plan(ratio, ratio_ft, get_fftw_planner_flags());

        // Generate OTF of kernel. The OTF of the flipped kernel is its conjugate.
        // It includes the normalisation of the inverse transform.
        img_t<std::complex<T>> K_otf(f.w / 2 + 1, f.h, f.d);
        ratio.padcirc(K);
        ratio.map(ratio * (T(K.d) / (K.sum() * T(f.w) * T(f.h))));
        plan.forward(ratio, K_otf);

        img_t<T> est(f.w, f.h, f.d);
        est.map(f);
        img_t<T> w, previous;
        if (tv || fh || wavelet)
            w.resize(f);
        std::unique_ptr<regularization::significant_residual<T>> significant;
        if (wavelet)
            significant = std::make_unique<regularization::significant_residual<T>>(f);
        if (keep_previous)
            previous.resize(f);

        float reallambda = 1.f / lambda; // For consistency with other algorithms
        // smoothing that makes total variation stable: the step is the estimate, or a constant
        const bool multiplicative = regtype >= REG_TV_MULT;
        const T tv_relative = multiplicative ? T(4) * reallambda : T(0);
        const T tv_absolute = multiplicative ? T(0) : T(4) * reallambda * T(stepsize);
        for (int iter = 0 ; iter < maxiter ; iter++) {
            if (!processing_should_continue())
                break;
            // Richardson-Lucy iteration
            plan.forward(est, ratio_ft);
            ratio_ft.map(ratio_ft * K_otf); // convolve
            plan.backward(ratio_ft, ratio); // denominator
            if (protection)
                protection->allow_saturation(ratio, f);
            if (wavelet) {
                significant->ratio(ratio, f, w, noise_threshold);
            } else {
                ratio.sanitize();
                ratio.map(f / ratio); // divide
            }
            plan.forward(ratio, ratio_ft);
            ratio_ft.map(ratio_ft * img::conj(K_otf)); // correlate (convolve with flip)
            plan.backward(ratio_ft, ratio);
            if (tv || wavelet)
                regularization::total_variation(w, est, tv_relative, tv_absolute);
            else if (fh)
                regularization::hessian(w, est);
            if (keep_previous)
                previous.map(est);
            const T dt = T(stepsize);
            switch (regtype) {
                case REG_NONE_MULT:
                    est.map(ratio * est); // Basic multiplicative R-L: multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_FH_MULT:
                case REG_TV_MULT:
                case REG_WAVELET_MULT:
                    // The limit keeps the estimate positive with extreme regularization
                    est.map(ratio * est / img::max(T(0.5), T(1) - reallambda * w));
                    break;
                case REG_NONE_GRAD:
                    est.map(est + dt * (T(-1) + ratio)); // Basic additive gradient-descent form, no regularization
                    break;
                case REG_FH_GRAD:
                case REG_TV_GRAD:
                case REG_WAVELET_GRAD:
                    est.map(est + dt * (T(-1) + (reallambda * w) + ratio));
                    break;
                default:
                    break;
            }
            if (protection)
                protection->apply(est);
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + ((static_cast<float>(iter + 1) / static_cast<float>(maxiter))/f.total_slices)), _("Richardson-Lucy deconvolution..."));
            if (monitor && stop_on_ringing(*monitor, est, previous, *ringing, iter))
                break;
        }
        if (protection) {
            plan.forward(est, ratio_ft);
            ratio_ft.map(ratio_ft * K_otf);
            plan.backward(ratio_ft, ratio);
            protection->add_texture(est, f, ratio);
        }
        x.resize(f);
        x.map(est);
    }

    template <typename T>
    void rl_deconvolve_naive(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T lambda, int maxiter, regtype_t regtype, float stepsize, T noise_threshold = T(0), ringing_criterion<T> *ringing = nullptr, double protection_noise = -1.0) {
        assert(K.w % 2);
        assert(K.h % 2);
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        // Protection of stars from ringing, unless the noise level given for it is negative
        std::unique_ptr<const star_protection<T>> protection;
        if (protection_noise >= 0.0)
            protection = std::make_unique<const star_protection<T>>(f, K, protection_noise);
        // The monitor is created before other images: it needs two more temporary images, but then keeps only one
        std::unique_ptr<const ringing_monitor<T>> monitor;
        if (ringing) {
            monitor = std::make_unique<const ringing_monitor<T>>(f, K, ringing->noise, ringing->counted);
            if (ringing->nb_reference < 0)
                ringing->nb_reference = monitor->nb_references();
            maxiter = std::min(maxiter, ringing->iterations);
        }
        const bool keep_previous = ringing != nullptr;
        // Callers pass the same image as x and f, and x is updated in place: keep the observed image
        const img_t<T> observed(f);
        x.resize(f);
        x.map(observed);
        const bool tv = regtype == REG_TV_GRAD || regtype == REG_TV_MULT;
        const bool fh = regtype == REG_FH_GRAD || regtype == REG_FH_MULT;
        const bool wavelet = regtype == REG_WAVELET_GRAD || regtype == REG_WAVELET_MULT;
        img_t<T> w;
        if (tv || fh || wavelet)
            w.resize(f);
        std::unique_ptr<regularization::significant_residual<T>> significant;
        if (wavelet)
            significant = std::make_unique<regularization::significant_residual<T>>(f);
        float reallambda = 1.f / lambda; // For consistency with other algorithms
        // smoothing that makes total variation stable: the step is the estimate, or a constant
        const bool multiplicative = regtype >= REG_TV_MULT;
        const T tv_relative = multiplicative ? T(4) * reallambda : T(0);
        const T tv_absolute = multiplicative ? T(0) : T(4) * reallambda * T(stepsize);

        // conv2() does not flip the kernel: it convolves when given the flipped one, and correlates with K
        img_t<T> Kf(K.w, K.h, K.d);
        Kf.flip(K);
        img_t<T> ratio(f.w, f.h, f.d);
        img_t<T> previous;
        if (keep_previous)
            previous.resize(f);
        for (int iter = 0 ; iter < maxiter ; iter++) {
            if (!processing_should_continue())
                continue;
            // Richardson-Lucy iteration
            ratio.conv2(x, Kf); // convolve with kernel to get denominator
            if (protection)
                protection->allow_saturation(ratio, observed);
            if (wavelet) {
                significant->ratio(ratio, observed, w, noise_threshold);
            } else {
                ratio.sanitize(); // Avoid div/0
                ratio.map(observed / ratio); // divide the observed image by denominator
            }
            ratio.map(img::max(T(1.e-9), ratio));
            ratio.conv2(ratio, K); // correlate (convolve with flip)
            if (tv || wavelet)
                regularization::total_variation(w, x, tv_relative, tv_absolute);
            else if (fh)
                regularization::hessian(w, x);
            if (keep_previous)
                previous.map(x);
            T dt = T(stepsize);
            switch (regtype) {
                case REG_NONE_MULT:
                    x.map(ratio * x); // Basic multiplicative R-L: multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_FH_MULT:
                case REG_TV_MULT:
                case REG_WAVELET_MULT:
                    x.map(ratio * x / img::max(T(0.5), T(1) - reallambda * w));
                    break;
                case REG_NONE_GRAD:
                    x.map(x + dt * (T(-1) + ratio)); // Basic additive gradient-descent form, no regularization
                    break;
                case REG_FH_GRAD: // FH, additive gradient descent
                case REG_TV_GRAD:
                case REG_WAVELET_GRAD:
                    x.map(x + dt * (T(-1) + (reallambda * w) + ratio)); // TV, additive gradient-descent form
                    break;
                default:
                    break;
            }
            if (protection)
                protection->apply(x);
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + ((static_cast<float>(iter + 1) / static_cast<float>(maxiter))/f.total_slices)), _("Richardson-Lucy deconvolution..."));
            if (monitor && stop_on_ringing(*monitor, x, previous, *ringing, iter))
                break;
        }
        if (protection) {
            ratio.conv2(x, Kf);
            protection->add_texture(x, observed, ratio);
        }
    }

    // Total variation deconvolution: minimizes |grad(u)| + lambda/2 |K*u - f|^2. The gradient is replaced by a variable w, with a penalty beta/2 |w - grad(u)|^2
    // that increases from b_0 to max_beta. w and u alternately have a direct solution, iters times for
    // each beta. This is the continuation scheme of split Bregman methods, without Bregman variables.
    // Single channel. x and f can be the same image.
    template <typename T>
    void sb_deconvolve(img_t<T>& x, const img_t<T>& f, const img_t<T>& K,
                            T lambda, T b_0, T b_factor, T max_beta, const int iters) {
        assert(f.d == 1);
        assert(K.w % 2);
        assert(K.h % 2);
        const double sliceprogress = (double) f.slices_complete / f.total_slices;
        const int total_slices = f.total_slices;
        const int w = f.w, h = f.h, hw = w / 2 + 1;

        img_t<T> buffer(w, h), ksq(hw, h);
        img_t<std::complex<T>> freq(hw, h), Ktf(hw, h);
        const fft::real_plan plan(buffer, freq, get_fftw_planner_flags());

        // Terms that don't change: |F(K)|^2 and conj(F(K)).F(f)
        buffer.padcirc(K);
        buffer.map(buffer * (T(1) / K.sum()));
        plan.forward(buffer, Ktf);
        plan.forward(f, freq);
        regularization::for_each_band(h, [&](int start, int end) {
            for (int i = start * hw; i < end * hw; i++) {
                ksq[i] = std::norm(Ktf[i]);
                Ktf[i] = std::conj(Ktf[i]) * freq[i];
            }
        });
        // and |F(grad)|^2, as the sum of a function of x and one of y
        auto derivative = [](int size, int count) {
            std::vector<T> power(count);
            for (int i = 0; i < count; i++)
                power[i] = 2.0 - 2.0 * std::cos(2.0 * M_PI * i / size);
            return power;
        };
        const std::vector<T> dx2 = derivative(w, hw), dy2 = derivative(h, h);
        const T scale = T(1) / (T(w) * T(h)); // the inverse transform is unnormalised

        if (&x != &f)
            x = f;
        for (T beta = b_0; beta < max_beta; beta *= b_factor) {
            const T gamma = beta / lambda;
            for (int inner = 0; inner < iters; inner++) {
                if (!processing_should_continue())
                    return;
                // Shrink the gradient of x by 1 / beta to get w, and put -div(w) in buffer
                regularization::for_each_band(h, [&](int start, int end) {
                    std::vector<T> above(w, T(0)), current(w);
                    auto shrink_row = [&](int y, std::vector<T>& wy, T *out) {
                        const T *row = &x[y * w];
                        const T *next = y < h - 1 ? row + w : row;
                        T left = T(0);
                        for (int i = 0; i < w; i++) {
                            const T gx = i < w - 1 ? row[i + 1] - row[i] : T(0);
                            const T gy = next[i] - row[i];
                            const T shrink = T(1) - T(1) / std::max(T(1), beta * std::sqrt(gx * gx + gy * gy));
                            wy[i] = gy * shrink;
                            if (out)
                                out[i] = left - gx * shrink;
                            left = gx * shrink;
                        }
                    };
                    if (start > 0)
                        shrink_row(start - 1, above, nullptr);
                    for (int y = start; y < end; y++) {
                        T *out = &buffer[y * w];
                        shrink_row(y, current, out);
                        for (int i = 0; i < w; i++)
                            out[i] += above[i] - current[i];
                        std::swap(above, current);
                    }
                });
                plan.forward(buffer, freq);
                regularization::for_each_band(h, [&](int start, int end) {
                    for (int y = start; y < end; y++) {
                        for (int i = 0; i < hw; i++) {
                            const int k = y * hw + i;
                            freq[k] = (Ktf[k] + gamma * freq[k]) * (scale / (ksq[k] + gamma * (dx2[i] + dy2[y])));
                        }
                    }
                });
                plan.backward(freq, x);
            }
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + std::min(T(1), (beta * b_factor - b_0) / (max_beta - b_0)) / total_slices), _("Split Bregman deconvolution..."));
        }
    }
}
