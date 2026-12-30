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

#include <algorithm>
#include <functional>
#include <iostream>
#include <random>

#include "core/OS_utils.h"
#include "algos/img_t/image_extension.hpp"
#include "filters/deconvolution/deconvolve.hpp"

// Pixels that slices share with their neighbours, on each side, for seams not to be visible: pixels
// beyond the borders of a slice are unknown, which deconvolution spreads by about the width of the PSF.
// The largest scale of the wavelet regularization reaches 62 pixels away. To keep the flux it smooths twice
// and looks for significant details 32 pixels away, which makes 156.
static int slice_overlap(int kernelsize, bool wavelet = false, bool keep_flux = false) {
    return std::max(2 * kernelsize, wavelet ? (keep_flux ? 160 : 64) : 0);
}

// Multiplicative Richardson-Lucy multiplies the estimate by positive numbers: it diverges if some
// pixels are negative, as is common after background subtraction. Returns an offset to remove from the
// result, after adding it to the image. It is limited for outliers not to lower the contrast of
// everything else: these are clipped. Clipping all negative pixels would make the background brighter.
static float make_positive(img_t<float>& f) {
    const float min = f.min();
    if (!(min < 0.f))
        return 0.f;
    const float offset = std::min(-min, 5.f * (float) imgops::noise_level(f));
    f.map(img::max(0.f, f + offset));
    return offset;
}

// Deconvolves f into u, in slices if it doesn't fit in memory. solve(x, counted) deconvolves x in place: a
// slice extended by at least margin pixels on each side, whose region counted goes to u.
template <typename F>
static void process_extended(img_t<float>& f, img_t<float>& u, const img_t<float>& K, const boundary::image_model& model,
        int margin, int num_copies, int overlap, const F& solve, const std::function<bool(img_t<float>&, const img_t<float>::SliceRegion&)>& skip = nullptr) {
    typedef img_t<float>::SliceRegion region;
    f.process_in_slices(get_available_memory(), num_copies, u, overlap, [&](img_t<float>& slice, const region& output) {
        if (skip && skip(slice, output))
            return;
        const int w = slice.w, h = slice.h;
        int left, top;
        img_t<float> x = boundary::extend(slice, K, model, margin, left, top);
        x.total_slices = slice.total_slices; // for progress
        x.slices_complete = slice.slices_complete;
        slice = img_t<float>(); // free its memory
        solve(x, region{ left + output.x, top + output.y, output.w, output.h, output.image_x, output.image_y });
        slice.resize(w, h);
        imgops::for_each_band(h, [&](int start, int end) {
            for (int y = start; y < end; y++)
                std::copy(&x(left, top + y), &x(left, top + y) + w, &slice(0, y));
        });
    });
}

static void log_channel(unsigned c, unsigned nchans) {
    if (nchans > 1 && sequence_is_running == 0)
        siril_log_message(_("Deconvolution of channel #%u...\n"), c);
}

static double log_alpha(double noise, double alpha) {
    if (sequence_is_running == 0)
        siril_log_message(_("Noise level %.2e, using alpha = %.0f\n"), noise, alpha);
    return alpha;
}

// The best alpha for Split Bregman is inversely proportional to the noise of the image, whose maximum
// is 1. The limit only matters for very clean images, where higher values bring little and noise may be
// underestimated.
static double split_bregman_alpha(double noise) {
    static constexpr double NOISE_FACTOR = 2.0, MAX_ALPHA = 10000.0;
    return log_alpha(noise, std::min(MAX_ALPHA, std::max(1.0, NOISE_FACTOR / std::max(noise, 1e-9))));
}

// The best alpha for the Wiener filter depends a lot on the PSF too. The error of the result is estimated
// from the power spectrum of the image: the details that are lost, plus the noise that is amplified.
// Where the spectrum of the image is below the noise, it is extrapolated with a power law.
// This is only right if the PSF is exact. It never is, and high values then cover the image in ripples,
// even without noise: the limit prefers a slightly soft result.
static double wiener_alpha(const img_t<float>& f, const img_t<float>& K, double noise) {
    static constexpr double MAX_ALPHA = 100.0;
    static constexpr int TILE = 256, MAX_TILES = 8; // at most, in each direction
    const int n = std::min(TILE, std::min(f.w, f.h) / 2 * 2);
    if (n < 32 || K.w > n || K.h > n)
        return log_alpha(noise, std::min(MAX_ALPHA, std::max(1.0, 0.03 / std::max(noise, 1e-9))));
    const int hn = n / 2 + 1, nb_radii = n / 2;
    img_t<float> tile(n, n);
    img_t<std::complex<float>> freq(hn, n);
    const fft::real_plan plan(tile, freq, FFTW_ESTIMATE, 1);

    // Averages at each distance from the zero frequency
    std::vector<double> count(nb_radii), image(nb_radii), response(nb_radii);
    auto accumulate = [&](std::vector<double>& sums, double scale) {
        for (int y = 0; y < n; y++) {
            for (int x = 0; x < hn; x++) {
                const int radius = std::lround(std::hypot(x, std::min(y, n - y)));
                if (radius < nb_radii)
                    sums[radius] += scale * std::norm(freq(x, y));
            }
        }
    };
    for (int y = 0; y < n; y++)
        for (int x = 0; x < hn; x++)
            freq(x, y) = 1.f;
    accumulate(count, 1.0);
    tile.padcirc(K);
    const double Ksum = K.sum();
    plan.forward(tile, freq);
    accumulate(response, 1.0 / (Ksum * Ksum));

    std::vector<float> window(n);
    double power = 0.0;
    for (int i = 0; i < n; i++) {
        window[i] = 0.5 - 0.5 * std::cos(2.0 * M_PI * i / n);
        power += window[i] * window[i];
    }
    const int nx = std::min(MAX_TILES, std::max(1, (f.w + n / 2) / n));
    const int ny = std::min(MAX_TILES, std::max(1, (f.h + n / 2) / n));
    for (int t = 0; t < nx * ny; t++) {
        const int x0 = nx > 1 ? (long) (f.w - n) * (t % nx) / (nx - 1) : (f.w - n) / 2;
        const int y0 = ny > 1 ? (long) (f.h - n) * (t / nx) / (ny - 1) : (f.h - n) / 2;
        double mean = 0.0;
        for (int y = 0; y < n; y++)
            for (int x = 0; x < n; x++)
                mean += f(x0 + x, y0 + y);
        mean /= (double) n * n;
        for (int y = 0; y < n; y++)
            for (int x = 0; x < n; x++)
                tile(x, y) = (f(x0 + x, y0 + y) - mean) * window[x] * window[y];
        plan.forward(tile, freq);
        accumulate(image, 1.0 / (power * power * nx * ny)); // noise^2 for white noise
    }

    // Power of the sharp image, up to the radius where the noise dominates
    const double variance = noise * noise;
    std::vector<double> sharp(nb_radii);
    int end = 0;
    for (int r = 0; r < nb_radii; r++) {
        image[r] /= count[r];
        response[r] = std::max(response[r] / count[r], 1e-12);
        sharp[r] = std::max(image[r] - variance, 0.0) / response[r];
        if (end == 0 && r >= 5 && image[r] < 2.0 * variance)
            end = r;
    }
    if (end == 0)
        end = nb_radii;
    double s = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (int r = std::max(2, end / 3); r < end; r++) {
        const double x = std::log(r), y = std::log(std::max(sharp[r], 1e-30));
        s += count[r];
        sx += count[r] * x;
        sy += count[r] * y;
        sxx += count[r] * x * x;
        sxy += count[r] * x * y;
    }
    const double slope = (s * sxy - sx * sy) / (s * sxx - sx * sx), level = (sy - slope * sx) / s;
    for (int r = end; r < nb_radii; r++)
        sharp[r] = std::exp(level + slope * std::log(r));

    double best = 1.0, least = std::numeric_limits<double>::max();
    for (int i = 0; i <= 40; i++) {
        const double alpha = std::pow(MAX_ALPHA, i / 40.0), ratio = 1.0 / alpha;
        double error = 0.0;
        for (int r = 1; r < nb_radii; r++) {
            const double gain = (1.0 + ratio) / (response[r] + ratio), lost = 1.0 - response[r] * gain;
            error += count[r] * (lost * lost * sharp[r] + response[r] * gain * gain * variance);
        }
        if (error < least) {
            least = error;
            best = alpha;
        }
    }
    return log_alpha(noise, best);
}

// sigma is 1 / alpha, or 0 to set alpha from the noise of each channel
extern "C" int wienerdec(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float sigma, int max_threads) try {
    // slice, image, 2 half spectra and FFTW's work buffer
    const int num_copies_required = 5;
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        log_channel(c, nchans);
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max <= 0.f)
            continue; // blank channel
        if (max != 1.0f)
            f.map(f / max);
        // measured on the whole image to be the same for all slices
        const boundary::image_model model = boundary::measure(f, K);
        const float ratio = sigma > 0.f ? sigma : 1.0 / wiener_alpha(f, K, model.noise);
        process_extended(f, u, K, model, kernelsize, num_copies_required, slice_overlap(kernelsize),
                [&K, ratio](img_t<float>& x, const img_t<float>::SliceRegion&) {
            deconvolve::wiener_deconvolve(x, x, K, ratio);
        });
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
} CATCH_OUT_OF_MEMORY(1)

extern "C" int fft_richardson_lucy(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int maxiter, float stopcriterion, int max_threads, regtype_t regtype, float stepsize, int stopcriterion_active, float noise_threshold, int keep_flux, int protect_stars, const psf_field *field, int field_x, int field_y, int noise_growth) try {
    const bool varying = field && field->channels == (int) nchans;
    const bool regularized = regtype != REG_NONE_GRAD && regtype != REG_NONE_MULT;
    const bool wavelet = regtype == REG_WAVELET_GRAD || regtype == REG_WAVELET_MULT;
    // slice, est, ratio, 2 half spectra and FFTW's work buffer, then the buffers of the regularisation, stopping criterion and protection of stars
    // A PSF that varies needs the spectra of blocks and temporary images
    const bool use_limits = wavelet && noise_growth;
    const int num_copies_required = 6 + (use_limits ? 6 : 0) + (varying ? 3 : 0) + (regularized ? 1 : 0) + (wavelet ? (keep_flux ? 4 : 2) : 0) + (stopcriterion_active == 1 ? 2 : 0) + (protect_stars ? 2 : 0);
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    const size_t npixels = (size_t) rx * ry;
    // Deconvolves a channel of the observed image, with the stopping criterion if stop_early. Returns the number of iterations
    auto process_channel = [&](unsigned c, const float *observed, int max_iterations, bool stop_early) {
        img_t<float> f(rx, ry);
        std::copy_n(observed, npixels, f.data.begin());
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max <= 0.f)
            return max_iterations; // blank channel
        if (max != 1.0f)
            f.map(f / max);
        const float offset = regtype >= REG_TV_MULT ? make_positive(f) : 0.f;
        // measured on the whole image to be the same for all slices
        const boundary::image_model model = boundary::measure(f, K);
        const double noise = imgops::noise_level(f);
        const img_t<float> ring_psf = varying ? field->profile(c) : K; // for the size of rings
        const float threshold = wavelet ? noise_threshold * noise : 0.f;
        imgops::noise_growth growth;
        if (use_limits) {
            growth = imgops::measure_noise_growth(f);
            if (sequence_is_running == 0)
                siril_log_message(_("The variance of the noise doubles %.0f standard deviations above the sky\n"), growth.slope > 0.0 ? 1.0 / (growth.slope * noise) : INFINITY);
        }

        typedef img_t<float>::SliceRegion region;
        const double protection_noise = protect_stars ? noise : -1.0;
        double sky = 0.0;
        if (protect_stars) {
            std::vector<float> values(f.data.begin(), f.data.end());
            std::nth_element(values.begin(), values.begin() + values.size() / 2, values.end());
            sky = values[values.size() / 2];
        }
        const int overlap = std::max(slice_overlap(kernelsize, wavelet, keep_flux), protect_stars ? deconvolve::star_protection<float>::reach(ring_psf) : 0);
        deconvolve::ringing_criterion<float> ringing = { stopcriterion, noise, max_iterations };
        auto solve = [&](img_t<float>& x, const region& counted, int iterations, deconvolve::ringing_criterion<float> *criterion) {
            std::unique_ptr<deconvolve::blur_operator<float>> blur;
            std::vector<img_t<float>> limits;
            if (use_limits)
                limits = deconvolve::detail_limits<float>(x, noise_threshold, noise, growth, ring_psf);
            if (varying)
                blur = std::make_unique<deconvolve::varying_blur<float>>(*field, c, x.w, x.h,
                        field_x + counted.image_x - counted.x, field_y + counted.image_y - counted.y);
            deconvolve::rl_deconvolve_fft<float>(x, x, ring_psf, 2.f / lambda, iterations, regtype, stepsize, threshold, criterion, protection_noise, std::move(blur), keep_flux, sky, use_limits ? &limits : nullptr);
        };
        if (stop_early) {
            // The limit is relative to the whole image: if there are slices, start by measuring all of them
            long nb_reference = 0;
            bool sliced = false;
            process_extended(f, u, K, model, kernelsize, num_copies_required, overlap, [&](img_t<float>& x, const region& counted) {
                nb_reference += deconvolve::ringing_monitor<float>(x, ring_psf, noise, counted).nb_references();
                sliced = true;
            }, [](img_t<float>& slice, const region&) { return slice.total_slices == 1; });
            if (sliced)
                ringing.nb_reference = nb_reference;
        }
        std::vector<int> done; // iterations of each slice
        process_extended(f, u, K, model, kernelsize, num_copies_required, overlap, [&](img_t<float>& x, const region& counted) {
            ringing.counted = counted;
            solve(x, counted, max_iterations, stop_early ? &ringing : nullptr);
            done.push_back(ringing.done);
        });
        if (ringing.stopped && (sequence_is_running || processing_should_continue())) {
            deconvolve::log_ringing_stop(ringing.iterations);
            // Start again with the right number of iterations for the slices that did more
            const int last = ringing.iterations;
            if (std::any_of(done.begin(), done.end(), [last](int n) { return n != last; })) {
                size_t index = 0;
                process_extended(f, u, K, model, kernelsize, num_copies_required, overlap, [&](img_t<float>& x, const region& counted) {
                    solve(x, counted, last, nullptr);
                }, [&](img_t<float>& slice, const region& output) {
                    if (done[index++] != last)
                        return false;
                    for (int y = 0; y < output.h; y++) // keep its result
                        std::copy_n(&u(output.image_x, output.image_y + y), output.w, &slice(output.x, output.y + y));
                    return true;
                });
            }
        }

        if (offset != 0.f)
            u.map(u - offset);
        if (max != 1.0f)
            u.map(u * max);
        std::copy(u.data.begin(), u.data.end(), fdata + c * npixels);
        return ringing.iterations;
    };
    const bool stop_early = stopcriterion_active == 1;
    // All channels must do the same number of iterations, otherwise stars would have coloured edges
    std::vector<float> original;
    if (stop_early && nchans > 1)
        original.assign(fdata, fdata + nchans * npixels);
    std::vector<int> iterations(nchans, maxiter);
    int fewest = maxiter;
    for (unsigned c = 0; c < nchans; c++) {
        log_channel(c, nchans);
        iterations[c] = process_channel(c, original.empty() ? fdata + c * npixels : &original[c * npixels], fewest, stop_early);
        fewest = std::min(fewest, iterations[c]);
    }
    for (unsigned c = 0; c < nchans; c++) {
        if (iterations[c] > fewest && (sequence_is_running || processing_should_continue())) {
            siril_log_message(_("Channel #%u: going back to iteration %d, for all channels to have the same number\n"), c, fewest);
            process_channel(c, &original[c * npixels], fewest, false);
        }
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
} CATCH_OUT_OF_MEMORY(1)

// lambda is 1 / alpha, or 0 to set alpha from the noise of each channel
extern "C" int split_bregman(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int iters, int max_threads) try {
    // slice, image, 2 half spectra, half an image for the PSF and FFTW's work buffer
    const int num_copies_required = 6;
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        log_channel(c, nchans);
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max <= 0.f)
            continue; // blank channel
        if (max != 1.0f)
            f.map(f / max);
        // measured on the whole image to be the same for all slices
        const boundary::image_model model = boundary::measure(f, K);
        const float inv_alpha = lambda > 0.f ? lambda : 1.0 / split_bregman_alpha(model.noise);
        process_extended(f, u, K, model, kernelsize, num_copies_required, slice_overlap(kernelsize),
                [&K, inv_alpha, iters](img_t<float>& x, const img_t<float>::SliceRegion&) {
            deconvolve::sb_deconvolve(x, x, K, 2.f / inv_alpha, 1.f, 2.f * std::sqrt(2.f), 256.f, iters);
        });
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
} CATCH_OUT_OF_MEMORY(1)
