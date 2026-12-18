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
#pragma once

#include <algorithm>
#include <cassert>
#include <complex>

#ifndef IMG_NO_FFTW
#include <fftw3.h>
#endif

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_expr.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fft {

    // Number of threads used by the plans created from now on. To be called in the fftw critical section.
    inline void set_planner_threads(int threads) {
#ifdef HAVE_FFTW3F_MULTITHREAD
        fftwf_plan_with_nthreads(threads);
#endif
    }

    // Real <-> half-spectrum plans for images of a given size. The spectrum of a
    // w x h x d image is (w / 2 + 1) x h x d. Buffers come from img_t so they all
    // share FFTW's alignment, and one plan pair serves any buffers of that size.
    class real_plan {
    public:
        // Planning may overwrite both buffers: create the plan before filling them.
        // effort is the planner flag used when there is no wisdom for this size.
        // By default use the threads set for FFTW, but only one when already in a parallel region.
        real_plan(img_t<float>& real, img_t<std::complex<float>>& freq, unsigned effort, int threads = 0) {
            assert(freq.w == real.w / 2 + 1 && freq.h == real.h && freq.d == real.d);
            int n[] = {real.h, real.w};
            float *r = &real[0];
            fftwf_complex *c = reinterpret_cast<fftwf_complex*>(&freq[0]);
            const int rdist = real.w * real.h, cdist = freq.w * freq.h;
#ifdef _OPENMP
            if (threads == 0 && omp_in_parallel())
                threads = 1; // don't multiply the threads
#endif
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                if (threads > 0)
                    set_planner_threads(threads);
                for (unsigned flags : { (unsigned) FFTW_WISDOM_ONLY, effort }) {
                    if (!forward_plan)
                        forward_plan = fftwf_plan_many_dft_r2c(2, n, real.d, r, nullptr, 1, rdist,
                                                               c, nullptr, 1, cdist, flags);
                    if (!backward_plan)
                        backward_plan = fftwf_plan_many_dft_c2r(2, n, real.d, c, nullptr, 1, cdist,
                                                                r, nullptr, 1, rdist, flags);
                }
                if (threads > 0)
                    set_planner_threads(std::max(1, com.fftw_max_thread));
            }
        }

        ~real_plan() {
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                fftwf_destroy_plan(forward_plan);
                fftwf_destroy_plan(backward_plan);
            }
        }

        real_plan(const real_plan&) = delete;
        real_plan& operator=(const real_plan&) = delete;

        // Preserves real
        void forward(const img_t<float>& real, img_t<std::complex<float>>& freq) const {
            fftwf_execute_dft_r2c(forward_plan, const_cast<float*>(&real[0]),
                                  reinterpret_cast<fftwf_complex*>(&freq[0]));
        }

        // Destroys freq. Unnormalised: the result is scaled by w * h.
        void backward(img_t<std::complex<float>>& freq, img_t<float>& real) const {
            fftwf_execute_dft_c2r(backward_plan, reinterpret_cast<fftwf_complex*>(&freq[0]),
                                  &real[0]);
        }

    private:
        fftwf_plan forward_plan = nullptr;
        fftwf_plan backward_plan = nullptr;
    };

    // Sizes for which FFTW is fast: products of 2, 3, 5 and 7, and at most one 11 or 13
    inline bool is_optimal_size(int size) {
        for (int factor : { 2, 3, 5, 7 }) {
            while (size % factor == 0)
                size /= factor;
        }
        return size == 1 || size == 11 || size == 13;
    }

    inline int get_optimal_size_down(int size) {
        while (size > 1 && !is_optimal_size(size))
            size--;
        return size;
    }

    template <typename T>
    void psf2otf(img_t<std::complex<T>>& out, const img_t<T>& k, int w, int h, int d=1)
    {
        out.resize(w, h, d);
        out.padcirc(k);
        out = c2c(out);
    }

}
