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

#include <iostream>
#include <random>

#include "core/OS_utils.h"
#include "filters/deconvolution/deconvolve.hpp"
#include "filters/deconvolution/edgetaper.hpp"
#include "filters/deconvolution/utils.hpp"

// Pixels that slices share with their neighbours, on each side, for seams not to be visible. The edge
// taper changes a band as wide as the PSF, and deconvolution spreads these changes by about as much.
// The largest scale of the wavelet regularization reaches 62 pixels away.
static int slice_overlap(int kernelsize, bool wavelet = false) {
    return std::max(2 * kernelsize, wavelet ? 64 : 0);
}

// Multiplicative Richardson-Lucy multiplies the estimate by positive numbers: it diverges if some
// pixels are negative, as is common after background subtraction. Returns an offset to remove from the
// result, after adding it to the image. It is limited for outliers not to lower the contrast of
// everything else: these are clipped. Clipping all negative pixels would make the background brighter.
static float make_positive(img_t<float>& f) {
    const float min = f.min();
    if (!(min < 0.f))
        return 0.f;
    const float offset = std::min(-min, 5.f * (float) regularization::noise_level(f));
    f.map(img::max(0.f, f + offset));
    return offset;
}

extern "C" int wienerdec(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float sigma, int max_threads) {
    // slice, then the buffers of the edge taper: 2 images, 2 half spectra and FFTW's work buffer
    const int num_copies_required = 6;
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max != 0.0f && max != 1.0f)
            f.map(f / max);
        f = utils::add_padding(f, K);
        f.process_in_slices(get_available_memory(), num_copies_required, u, slice_overlap(kernelsize), [&K, sigma](img_t<float>& slice) {
            edgetaper(slice, slice, K, 3);
            deconvolve::wiener_deconvolve(slice, slice, K, sigma);
        });
        u = utils::remove_padding(u, K);
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
}

extern "C" int fft_richardson_lucy(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int maxiter, float stopcriterion, int max_threads, regtype_t regtype, float stepsize, int stopcriterion_active, float noise_threshold) {
    // slice, est, ratio, 2 half spectra and FFTW's work buffer, then the regularisation and stopping criterion buffers
    const bool regularized = regtype != REG_NONE_GRAD && regtype != REG_NONE_MULT;
    const bool wavelet = regtype == REG_WAVELET_GRAD || regtype == REG_WAVELET_MULT;
    const int num_copies_required = 6 + (regularized ? 1 : 0) + (wavelet ? 2 : 0) + (stopcriterion_active == 1 ? 2 : 0);
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max == 0.0f)
            return 1;
        if (max != 1.0f)
            f.map(f / max);
        const float offset = regtype >= REG_TV_MULT ? make_positive(f) : 0.f;
        // measured on the whole image to be the same for all slices
        const float threshold = wavelet ? noise_threshold * regularization::noise_level(f) : 0.f;
        f = utils::add_padding(f, K);
        f.process_in_slices(get_available_memory(), num_copies_required, u, slice_overlap(kernelsize, wavelet), [&K, lambda, maxiter, stopcriterion, regtype, stepsize, stopcriterion_active, threshold](img_t<float>& slice) {
            edgetaper(slice, slice, K, 3);
            deconvolve::rl_deconvolve_fft(slice, slice, K, 2.f / lambda, maxiter, stopcriterion, regtype, stepsize, stopcriterion_active, threshold);
        });

        u = utils::remove_padding(u, K);
        if (offset != 0.f)
            u.map(u - offset);
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
}

extern "C" int naive_richardson_lucy(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int maxiter, float stopcriterion, int max_threads, regtype_t regtype, float stepsize, int stopcriterion_active, float noise_threshold) {
    const bool wavelet = regtype == REG_WAVELET_GRAD || regtype == REG_WAVELET_MULT;
    const int num_copies_required = 5 + (wavelet ? 2 : 0) + (stopcriterion_active == 1 ? 2 : 0);
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max == 0.0f)
            return 1;
        if (max != 1.0f)
            f.map(f / max);
        const float offset = regtype >= REG_TV_MULT ? make_positive(f) : 0.f;
        f = utils::add_padding(f, 2*K.w, 2*K.w);
        // measured on the whole image to be the same for all slices
        const float threshold = wavelet ? noise_threshold * regularization::noise_level(f) : 0.f;
        f.process_in_slices(get_available_memory(), num_copies_required, u, slice_overlap(kernelsize, wavelet), [&K, lambda, maxiter, stopcriterion, regtype, stepsize, stopcriterion_active, threshold](img_t<float>& slice) {
            edgetaper(slice, slice, K, 3);
            deconvolve::rl_deconvolve_naive(slice, slice, K, 2.f / lambda, maxiter, stopcriterion, regtype, stepsize, stopcriterion_active, threshold);
        });

        u = utils::remove_padding(u, 2*K.w, 2*K.w);
        if (offset != 0.f)
            u.map(u - offset);
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
}

// lambda is 1 / alpha, or 0 to set alpha from the noise of each channel: the best alpha is inversely
// proportional to it, for both lunar and solar images. The limit only matters for very clean images,
// where higher values bring little and noise may be underestimated.
extern "C" int split_bregman(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int iters, int max_threads) {
    // slice, image, 2 half spectra, half an image for the PSF and FFTW's work buffer
    const int num_copies_required = 6;
    static constexpr double NOISE_FACTOR = 2.0, MAX_ALPHA = 10000.0;
    const bool automatic = lambda <= 0.f;
    img_t<float>::use_threading(max_threads);
    img_t<float> u;
    for (unsigned c = 0 ; c < nchans ; c++) {
        unsigned kc = (c < kchans ? c : 0);
        img_t<float> f(rx, ry, 1, fdata + c * rx * ry);
        img_t<float> K(kernelsize, kernelsize, 1, kernel + kc * kernelsize * kernelsize);
        K.map(K / K.sum());
        float max = f.max();
        if (max == 0.0f)
            return 1;
        if (max != 1.0f)
            f.map(f / max);
        float inv_alpha = lambda;
        if (automatic) {
            // measured on the whole image to be the same for all slices
            const double noise = regularization::noise_level_beyond_psf(f, K);
            const double alpha = std::min(MAX_ALPHA, std::max(1.0, NOISE_FACTOR / std::max(noise, 1e-9)));
            if (sequence_is_running == 0)
                siril_log_message(_("Split Bregman: noise level %.2e, using alpha = %.0f\n"), noise, alpha);
            inv_alpha = 1.0 / alpha;
        }
        f = utils::add_padding(f, K);
        f.process_in_slices(get_available_memory(), num_copies_required, u, slice_overlap(kernelsize), [&K, inv_alpha, iters](img_t<float>& slice) {
            edgetaper(slice, slice, K, 3);
            deconvolve::sb_deconvolve(slice, slice, K, 2.f / inv_alpha, 1.f, 2.f * std::sqrt(2.f), 256.f, iters);
        });

        u = utils::remove_padding(u, K);
        if (max != 1.0f)
            u.map(u * max);
        memcpy(fdata + c * rx * ry, u.data.data(), u.data.size() * sizeof(float));
    }
    if (sequence_is_running == 0)
        gui_iface.set_progress(0., "Ready.");
    return 0;
}
