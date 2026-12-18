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

#include <cstdio>

#include "algos/img_t/image.hpp"
#include "core/gui_iface.h"
#include "core/processing.h" // for processing_should_continue()
#include "core/siril.h"
#include "core/siril_log.h" // for siril_log_message()
#include "filters/deconvolution/deconvolution.h"
#include "filters/deconvolution/fft.hpp"
#include "filters/deconvolution/optimization.hpp"

namespace deconvolve {
    template <typename T>
    void wiener_deconvolve(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T sigma) {
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        // sigma is the noise modelling parameter. This assumes the noise is Gaussian i.e. its power spectrum is
        // constant. To extend this to other noise models, if needed, replace T sigma by const
        // img_t<std::complex<T>> sigma where the img_t contains the 2D noise power spectrum.

        assert(K.w % 2); // kernel must be odd in both dimensions
        assert(K.h % 2);
        x = f;

        // Initialize img_ts
        img_t<std::complex<T>> H(f.w, f.h, f.d);
        img_t<std::complex<T>> denom(f.w, f.h, f.d);
        img_t<std::complex<T>> G(f.w, f.h, f.d);

        // Generate OTF of kernel
        H.padcirc(K);
        H.map(H * std::complex<T>(K.d) / K.sum());
        H.fft(H);

        // Generate |H^2| = H * complex conjugate of H
        denom.map((img::conj(H) * H) + sigma);
        denom.sanitize(); // Avoid NaNs and zeros in the denominator
        gui_iface.set_progress(std::min(1.0, (sliceprogress + 0.33 / f.total_slices)), _("Wiener deconvolution..."));
        // The std::min() call is used because on completion rounding errors can take the value marginally above 1.0 and cause an assert fail in set_progress_bar_data()
        // Similarly for other calls to this function

        // Take the FFT of the image f, call this G
        G.map(f);
        G.fft(G);
        gui_iface.set_progress(std::min(1.0, (sliceprogress + 0.67 / f.total_slices)), _("Wiener deconvolution..."));

        // Apply the Wiener filter
        G.map((G * img::conj(H)) / denom);
        G.ifft(G);
        gui_iface.set_progress(std::min(1.0, (sliceprogress + 1.0 / f.total_slices)), _("Wiener deconvolution..."));

        x.map(img::real(G));
    }

    // Size of the update between two successive Richardson-Lucy estimates, for the
    // stopping criterion: iterations stop when it falls below a given fraction of the
    // first update. Being relative to the first update, the criterion doesn't depend on
    // the step size, and little on the noise or the level of the image. Being an RMS, it
    // follows the structures being restored rather than the sky: the main ones converge
    // first, then further iterations mostly amplify noise and ringing.
    template <typename T>
    double rms_change(const img_t<T>& previous, const img_t<T>& current) {
        double sum = 0.0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) reduction(+:sum) if (com.max_thread > 1)
#endif
        for (int i = 0; i < current.size; i++) {
            const double change = current[i] - previous[i];
            sum += change * change;
        }
        return std::sqrt(sum / current.size);
    }

    template <typename T>
    void rl_deconvolve_fft(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T lambda, int maxiter, T stopcriterion, regtype_t regtype, float stepsize, int stopcriterion_active) {
        assert(K.w % 2);
        assert(K.h % 2);
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        const bool tv = regtype == REG_TV_GRAD || regtype == REG_TV_MULT;
        const bool fh = regtype == REG_FH_GRAD || regtype == REG_FH_MULT;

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
        img_t<T> w, dx, dy, previous;
        if (tv || fh)
            w.resize(f);
        if (tv) {
            dx.resize(f);
            dy.resize(f);
        }
        double first_change = 0.0;
        if (stopcriterion_active == 1)
            previous.resize(f);

        float reallambda = 1.f / lambda; // For consistency with other algorithms
        for (int iter = 0 ; iter < maxiter ; iter++) {
            if (!processing_should_continue())
                break;
            if (tv) {
                // Calculate TV weighting
                dx.map(gradientx(est));
                dy.map(gradienty(est));
                auto mag = img::hypot(dx, dy) + std::numeric_limits<T>::epsilon();
                w.map(divergence((dx / mag), (dy / mag))); // w now holds div(grad(est) / |grad(est)|)
            } else if (fh) {
                // Calculate Frobenius-Hessian weighting
                w.map(img::pow(gradientxx(est), T(2)));
                w.map(w + img::pow(gradientyy(est), T(2)));
                w.map(img::sqrt(w + T(2) * img::pow(gradientxy(est), T(2))));
                w.sanitize();
            }
            // Richardson-Lucy iteration
            plan.forward(est, ratio_ft);
            ratio_ft.map(ratio_ft * K_otf); // convolve
            plan.backward(ratio_ft, ratio); // denominator
            ratio.sanitize();
            ratio.map(f / ratio); // divide
            plan.forward(ratio, ratio_ft);
            ratio_ft.map(ratio_ft * img::conj(K_otf)); // correlate (convolve with flip)
            plan.backward(ratio_ft, ratio);
            if (stopcriterion_active == 1)
                previous.map(est);
            const T dt = T(stepsize);
            switch (regtype) {
                case REG_NONE_MULT:
                    est.map(ratio * est); // Basic multiplicative R-L: multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_FH_MULT:
                case REG_TV_MULT:
                    est.map(ratio * est * (T(1) / (T(1) - reallambda * w))); // Multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_NONE_GRAD:
                    est.map(est + dt * (T(-1) + ratio)); // Basic additive gradient-descent form, no regularization
                    break;
                case REG_FH_GRAD:
                case REG_TV_GRAD:
                    est.map(est + dt * (T(-1) + (reallambda * w) + ratio));
                    break;
                default:
                    break;
            }
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + ((static_cast<float>(iter + 1) / static_cast<float>(maxiter))/f.total_slices)), _("Richardson-Lucy deconvolution..."));
            if (stopcriterion_active == 1) {
                const double change = rms_change(previous, est);
                if (iter == 0) {
                    first_change = change;
                } else if (change < stopcriterion * first_change) {
                    siril_log_message("%s %d\n", _("Richardson-Lucy halted early by the stopping criterion after iteration"), iter + 1);
                    break;
                }
            }
        }
        x.resize(f);
        x.map(est);
    }

    template <typename T>
    void rl_deconvolve_naive(img_t<T>& x, const img_t<T>& f, const img_t<T>& K, T lambda, int maxiter, T stopcriterion, regtype_t regtype, float stepsize, int stopcriterion_active) {
        assert(K.w % 2);
        assert(K.h % 2);
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        // Callers pass the same image as x and f, and x is updated in place: keep the observed image
        const img_t<T> observed(f);
        x.resize(f);
        x.map(observed);
        img_t<T> w(f.w, f.h, f.d);
        float reallambda = 1.f / lambda; // For consistency with other algorithms

        // conv2() does not flip the kernel: it convolves when given the flipped one, and correlates with K
        img_t<T> Kf(K.w, K.h, K.d);
        Kf.flip(K);
        img_t<T> ratio(f.w, f.h, f.d);
        img_t<T> gxx(f.w, f.h, f.d);
        img_t<T> gxy(f.w, f.h, f.d);
        img_t<T> gyy(f.w, f.h, f.d);
        img_t<T> previous;
        double first_change = 0.0;
        if (stopcriterion_active == 1)
            previous.resize(f);
        for (int iter = 0 ; iter < maxiter ; iter++) {
            if (!processing_should_continue())
                continue;
            // Regularization calcs
            w.map(x);
            if (regtype == 0 || regtype == 3) {
                // Calculate TV regularization weighting
                gxx.gradientx(w); // Use gxx, the name isn't quite appropriate but it
                                 // saves having to make img_ts within the loop
                gxx.sanitize(); // Avoid div/0
                gyy.gradienty(w);
                gyy.sanitize(); // Avoid div/0
                w.map(img::hypot(gxx, gyy)); // |grad(w)|
                gxx.map(gxx / w); // Together these 2 lines make gx, gy hold the
                gyy.map(gyy / w); // components of grad(est)
                w.divergence(gxx, gyy); // w now holds div(grad(est) / |grad(est)|)
            } else if (regtype == 1 || regtype == 4) {
                // Calculate Frobenius-Hessian weighting
                gxx.gradientxx(w);
                auto sanitizexxsq = img::pow(img::max(1.e-9f, gxx), T(2)); // Avoid div/0
                gxy.gradientxy(w);
                auto twosanitizexysq = T(2) * (img::pow(img::max(1.e-9f, gxy), T(2)));
                gyy.gradientyy(w);
                auto sanitizeyysq = img::pow(img::max(1.e-9f, gyy), T(2));
                auto sumgrads = (sanitizexxsq + (twosanitizexysq + sanitizeyysq));
                w.map(img::pow(sumgrads, T(0.5)));
            }

            // Richardson-Lucy iteration
            ratio.conv2(x, Kf); // convolve with kernel to get denominator
            ratio.sanitize(); // Avoid div/0
            ratio.map(observed / ratio); // divide the observed image by denominator
            ratio.map(img::max(T(1.e-9), ratio));
            ratio.conv2(ratio, K); // correlate (convolve with flip)
            if (stopcriterion_active == 1)
                previous.map(x);
            T dt = T(stepsize);
            switch (regtype) {
                case REG_NONE_MULT: // 5 and 4 are multiplicative RL with FH and TV reg
                    x.map(ratio * x); // Basic multiplicative R-L: multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_FH_MULT:
                case REG_TV_MULT:
                    x.map(ratio * x * (T(1) / (T(1) - reallambda * w))); // Multiply old estimate by ratio and regularization factor to get new estimate
                    break;
                case REG_NONE_GRAD:
                    x.map(x + dt * (T(-1) + ratio)); // Basic additive gradient-descent form, no regularization
                    break;
                case REG_FH_GRAD: // FH, additive gradient descent
                case REG_TV_GRAD:
                    x.map(x + dt * (T(-1) + (reallambda * w) + ratio)); // TV, additive gradient-descent form
                    break;
                default:
                    break;
            }
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + ((static_cast<float>(iter + 1) / static_cast<float>(maxiter))/f.total_slices)), _("Richardson-Lucy deconvolution..."));
            if (stopcriterion_active == 1) {
                const double change = rms_change(previous, x);
                if (iter == 0) {
                    first_change = change;
                } else if (change < stopcriterion * first_change) {
                    siril_log_message("%s %d\n", _("Richardson-Lucy halted early by the stopping criterion after iteration"), iter + 1);
                    break;
                }
            }
        }
    }

    template <typename T>
    void sb_deconvolve(img_t<T>& x, const img_t<T>& f, const img_t<T>& K,
                            T lambda, T b_0, T b_factor, T max_beta, const int iters) {
        assert(K.w % 2);
        assert(K.h % 2);
        double sliceprogress = (double) f.slices_complete / f.total_slices;
        optimization::operators::gradient<T> gradient(f);
        using gradtype = typename decltype(gradient)::out_type;
        img_t<gradtype> w(f.w, f.h, f.d);
        img_t<std::complex<T>> f_ft(f.w, f.h, f.d);
        f_ft.map(f);
        f_ft.fft(f_ft);

        if (!processing_should_continue())
            return;

        img_t<std::complex<T>> dx_otf(f.w, f.h, f.d);
        {
            img_t<T> dx(3, 3, f.d);
            for (int c = 0; c < f.d; c++) {
                dx(0, 1, c) = 0; dx(1, 1, c) = -1; dx(2, 1, c) = 1;
            }
            dx_otf.padcirc(dx);
        }
        dx_otf.fft(dx_otf);

        if (!processing_should_continue())
            return;

        img_t<std::complex<T>> dy_otf(f.w, f.h, f.d);
        {
            img_t<T> dy(3, 3, f.d);
            for (int c = 0; c < f.d; c++) {
                dy(1, 0, c) = 0; dy(1, 1, c) = -1; dy(1, 2, c) = 1;
            }
            dy_otf.padcirc(dy);
        }
        dy_otf.fft(dy_otf);

        if (!processing_should_continue())
            return;

        img_t<std::complex<T>> K_otf(f.w, f.h, f.d);
        K_otf.padcirc(K);
        K_otf.map(K_otf * std::complex<T>(K.d) / K.sum());
        K_otf.fft(K_otf);

        if (!processing_should_continue())
            return;

        auto Kf = img::conj(K_otf) * f_ft;

        img_t<T> ksq(f.w, f.h, f.d);
        ksq.map(img::pow(img::abs(K_otf), T(2)));

        auto dxdysq = (img::pow(img::abs(dx_otf), T(2)) + img::pow(img::abs(dy_otf), T(2)));

        T beta = b_0;
        x = f;
        img_t<std::complex<T>> w1_ft(f.w, f.h, f.d);
        img_t<std::complex<T>> x_ft(f.w, f.h, f.d);
        while (beta < max_beta) {
            if (!processing_should_continue())
                break;
            T gamma = beta / lambda;
            auto denom = ksq + gamma * dxdysq;

            for (int inner = 0; inner < iters; inner++) {
                if (!processing_should_continue())
                    break;
                auto grad = gradient.direct(x);
                w.map(grad * (T(1) - T(1) / (img::max(T(1), beta * img::hypot(grad)))));

                w1_ft.map(gradient.adjoint(w));
                w1_ft.fft(w1_ft);
                auto num = Kf + gamma * w1_ft;
                x_ft.map(num / denom);
                x_ft.ifft(x_ft);
                x.map(img::real(x_ft));
            }
            beta *= b_factor;
            if (sequence_is_running == 0)
                gui_iface.set_progress(std::min(1.0, sliceprogress + ((beta - b_0) / (max_beta - b_0))/f.total_slices), "Split Bregman deconvolution...");
        }
    }
}
