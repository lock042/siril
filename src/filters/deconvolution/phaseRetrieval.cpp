/*
MIT License

Copyright (c) 2018 Jérémy Anger, Gabriele Facciolo, Mauricio Delbracio

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#include <cmath>
#include <complex>
#include <cassert>
#include <limits>
#include <memory>
#include "algos/siril_random.h"
#include "core/processing.h" // for processing_should_continue()

#ifndef M_PI
#define M_PI 3.14159265358979323846  /* pi */
#endif

#include "algos/img_t/image.hpp"
#include "deconvBregman.hpp"
#include "utils.hpp"
#include "edgetaper.hpp"
#include "algos/img_t/image_fft.hpp"

/// Algorithm 6
/// The magnitude is symmetric, so all the spectra are those of real images and only half of
/// them is needed. The plan is for images of its size. The random phases are given by the caller.
template <typename T>
static void singlePhaseRetrieval(img_t<T>& kernel, const img_t<T>& magnitude, const T *phases,
                                 const fft::real_plan& plan, int kernelSize, int nbIterations)
{
    using complex = std::complex<T>;

    kernel.ensure_size(kernelSize, kernelSize);
    kernel.set_value(0);

    const T alpha = 0.95;
    const T beta0 = 0.75;

    const int w = magnitude.w;
    const int h = magnitude.h;
    const int hw = w / 2 + 1;
    const T scale = T(1.) / magnitude.size; // the inverse transform is unnormalised
    img_t<complex> gft(hw, h);
    img_t<T> g(w, h);
    img_t<T> g2(w, h);
    img_t<T> halfMagnitude(hw, h);

    for (int y = 0; y < h; y++) {
        for (int x = 0; x < hw; x++) {
            // keep only the real part of the inverse transform: average with the conjugate of the opposite frequency
            const int i = x + y * w;
            const int opposite = (w - x) % w + (h - y) % h * w;
            gft(x, y) = complex(magnitude[i] * std::cos(phases[i]) + magnitude[opposite] * std::cos(phases[opposite]),
                                magnitude[i] * std::sin(phases[i]) - magnitude[opposite] * std::sin(phases[opposite])) * (scale / 2);
            halfMagnitude(x, y) = alpha * scale * magnitude[i];
        }
    }
    plan.backward(gft, g);

    for (int m = 0; m < nbIterations; m++) {
        T beta = beta0 + (T(1.) - beta0) * (T(1.) - std::exp(- std::pow(m / T(7.), T(3.))));

        plan.forward(g, gft);

        // bring the magnitude closer to the expected one, keeping the phase
        T *ft = reinterpret_cast<T*>(&gft[0]);
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i = 0; i < gft.size; i++) {
            const T mag = std::sqrt(ft[2*i] * ft[2*i] + ft[2*i+1] * ft[2*i+1]);
            const T ratio = halfMagnitude[i] / std::max(mag, std::numeric_limits<T>::min()) + (T(1.) - alpha) * scale;
            ft[2*i] *= ratio;
            ft[2*i+1] *= ratio;
        }

        plan.backward(gft, g2);

        for (int y = 0; y < h; y++) {
            T *pg = &g(0, y);
            const T *pg2 = &g2(0, y);
            // the kernel must be positive, and zero outside of its support
            const int support = y < kernelSize ? kernelSize : 0;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 0; x < w; x++) {
                const bool omega = x >= support || T(2.) * pg2[x] - pg[x] < T(0.);
                pg[x] = omega ? beta * pg[x] + (T(1.) - T(2.)*beta) * pg2[x] : pg2[x];
            }
        }
    }

    for (int y = 0; y < kernelSize; y++)
        for (int x = 0; x < kernelSize; x++)
            kernel(x, y) = g2(x, y) >= T(0.) ? g2(x, y) : T(0.);
    kernel.normalize();

    // apply the thresholding of 1/255
    for (int i = 0; i < kernel.size; i++) {
        kernel[i] = kernel[i] < T(1./255.) ? T(0.) : kernel[i];
    }
    kernel.normalize();
}

/// center the kernel at the center of the image
template <typename T>
static void centerKernel(img_t<T>& kernel)
{
    // compute its barycenter
    float dx = 0.f;
    float dy = 0.f;
    for (int y = 0; y < kernel.h; y++) {
        for (int x = 0; x < kernel.w; x++) {
            dx += kernel(x, y) * x;
            dy += kernel(x, y) * y;
        }
    }
    dx = std::round(dx);
    dy = std::round(dy);

    // center the kernel
    img_t<T> copy(kernel);
    for (int y = 0; y < kernel.h; y++) {
        for (int x = 0; x < kernel.w; x++) {
            int nx = (x + (int)dx + (kernel.w/2+1)) % kernel.w;
            int ny = (y + (int)dy + (kernel.h/2+1)) % kernel.h;
            kernel(x, y) = copy(nx, ny);
        }
    }
}

/// evaluate a kernel on a given blurry subimage
template <typename T>
static T evaluateKernel(const img_t<T>& kernel, const img_t<T>& blurredPatch, T deconvLambda)
{
    assert(blurredPatch.d == 1);

    // pad and deconvolve the patch
    img_t<T> paddedBlurredPatch;

    img_t<T> intermediateBlurredPatch;
    intermediateBlurredPatch = utils::add_padding(blurredPatch, kernel);
    edgetaper(paddedBlurredPatch, intermediateBlurredPatch, kernel, 4);

    img_t<T> deconvPadded;
    deconvBregman(deconvPadded, paddedBlurredPatch, kernel, 10, deconvLambda);
    img_t<T> deconv;

    deconv = utils::remove_padding(deconvPadded, kernel);

    // compute the l1 and l2 norm of the gradient of the deconvolved patch
    T normL1 = 0.;
    T normL2p2 = 0.;
    for (int y = 1; y < deconv.h; y++) {
        for (int x = 1; x < deconv.w; x++) {
            T dx = deconv(x, y) - deconv(x - 1, y);
            T dy = deconv(x, y) - deconv(x, y - 1);
            T norm = std::sqrt(dx*dx + dy*dy);
            normL1 += norm;
            normL2p2 += norm*norm;
        }
    }

    // returns the score of the kernel
    return normL1 / std::sqrt(normL2p2);
}

/// Algorithm 5
template <typename T>
void phaseRetrieval(img_t<T>& outkernel, const img_t<T>& blurredPatch,
                    const img_t<T>& powerSpectrum, int kernelSize,
                    const options& opts)
{
    img_t<T> magnitude(powerSpectrum.w, powerSpectrum.h);
    for (int i = 0; i < powerSpectrum.size; i++)
        magnitude[i] = std::sqrt(powerSpectrum[i]);
    magnitude.ifftshift(); // unshift the magnitude

    // Draw all the random phases here: the random number generator can't be used by several
    // threads, and the result must not depend on how the tries are shared between them
    img_t<T> phases(magnitude.w, magnitude.h, opts.Ntries);
    for (int i = 0; i < phases.size; i++)
        phases[i] = (siril_templated_random<T>() / siril_templated_random_max<T>()) * M_PI * 2 - M_PI;

    std::unique_ptr<const fft::real_plan> plan;
    {
        img_t<T> real(magnitude.w, magnitude.h);
        img_t<std::complex<T>> freq(magnitude.w / 2 + 1, magnitude.h);
        plan = std::make_unique<const fft::real_plan>(real, freq, get_fftw_planner_flags(), 1);
    }

    T globalCurrentScore = std::numeric_limits<T>::max();
    int globalBestTry = opts.Ntries;
#ifdef _OPENMP
#pragma omp parallel num_threads(com.fftw_max_thread)
    {
#endif
        img_t<T> kernel;
        img_t<T> kernel_mirror;
        T currentScore = std::numeric_limits<T>::max();
        int bestTry = opts.Ntries;
        img_t<T> bestKernel;
#ifdef _OPENMP
#pragma omp for schedule(dynamic) nowait
#endif
        for (int k = 0; k < opts.Ntries; k++) {

            if (!processing_should_continue()) continue;

            // retrieve one possible kernel
            singlePhaseRetrieval(kernel, magnitude, &phases(0, 0, k), *plan, kernelSize, opts.Ninner);
            centerKernel(kernel);

            // mirror the kernel (because the phase retrieval can't distinguish between the kernel and its mirror)
            kernel_mirror.ensure_size(kernel.w, kernel.h);
            for (int y = 0; y < kernel.h; y++) {
                for (int x = 0; x < kernel.w; x++) {
                    kernel_mirror(x, y) = kernel(kernel.w-1 - x, kernel.h-1 - y);
                }
            }

            // evaluate the two kernels
            img_t<T>* kernels[2] = {&kernel, &kernel_mirror};
            T scores[2];
            for (int i = 0; i < 2; i++) {
                scores[i] = evaluateKernel(*(kernels[i]), blurredPatch, opts.intermediateDeconvolutionWeight);
            }

            // keep the best one
            if (scores[1] < scores[0]) {
                scores[0] = scores[1];
                kernels[0] = kernels[1];
            }

            // if the best of two is better than the current best, keep it
            // (each thread runs its tries in order)
            if (scores[0] < currentScore) {
                currentScore = scores[0];
                bestTry = k;
                bestKernel = *(kernels[0]);
            }
        }

        // aggregate results by keeping the best kernel, the first one if several are as good
#ifdef _OPENMP
#pragma omp critical
        {
#endif
            if (currentScore < globalCurrentScore || (currentScore == globalCurrentScore && bestTry < globalBestTry)) {
                globalCurrentScore = currentScore;
                globalBestTry = bestTry;
                outkernel = std::move(bestKernel);
            }
#ifdef _OPENMP
        }
    }
#endif
}

