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
    //
    // With several threads, the transform is split here in 1D transforms of rows and of groups of
    // columns, instead of using FFTW's threads. For some sizes, like 6125 x 4050, FFTW starts several
    // parallel regions per row: that is much slower than a single thread, and it can take minutes per
    // transform when OpenMP has to create the threads each time.
    class real_plan {
    public:
        // Planning may overwrite both buffers: create the plan before filling them.
        // effort is the planner flag used when there is no wisdom for this size.
        // By default use the threads set for FFTW, but only one when already in a parallel region.
        real_plan(img_t<float>& real, img_t<std::complex<float>>& freq, unsigned effort, int nb_threads = 0)
                : w(real.w), h(real.h), d(real.d), hw(real.w / 2 + 1) {
            assert(freq.w == hw && freq.h == h && freq.d == d);
#ifdef _OPENMP
            threads = nb_threads > 0 ? nb_threads : omp_in_parallel() ? 1 : std::max(1, com.fftw_max_thread);
#endif
            // small images are faster with a single thread
            if ((long) w * h * d < 65536)
                threads = 1;
            img_t<float> line(threads > 1 ? w : 1, 1);
            img_t<std::complex<float>> line_ft(threads > 1 ? hw : 1, 1), columns(GROUP, threads > 1 ? h : 1);
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                set_planner_threads(1);
                for (unsigned flags : { (unsigned) FFTW_WISDOM_ONLY, effort }) {
                    if (threads > 1) {
                        fftwf_complex *l = to_fftw(&line_ft[0]), *c = to_fftw(&columns[0]);
                        if (!forward_plan)
                            forward_plan = fftwf_plan_dft_r2c_1d(w, &line[0], l, flags);
                        if (!backward_plan)
                            backward_plan = fftwf_plan_dft_c2r_1d(w, l, &line[0], flags);
                        if (!forward_columns)
                            forward_columns = fftwf_plan_many_dft(1, &h, GROUP, c, nullptr, GROUP, 1,
                                                                  c, nullptr, GROUP, 1, FFTW_FORWARD, flags);
                        if (!backward_columns)
                            backward_columns = fftwf_plan_many_dft(1, &h, GROUP, c, nullptr, GROUP, 1,
                                                                   c, nullptr, GROUP, 1, FFTW_BACKWARD, flags);
                    } else {
                        const int n[] = {h, w};
                        fftwf_complex *c = to_fftw(&freq[0]);
                        if (!forward_plan)
                            forward_plan = fftwf_plan_many_dft_r2c(2, n, d, &real[0], nullptr, 1, w * h,
                                                                   c, nullptr, 1, hw * h, flags);
                        if (!backward_plan)
                            backward_plan = fftwf_plan_many_dft_c2r(2, n, d, c, nullptr, 1, hw * h,
                                                                    &real[0], nullptr, 1, w * h, flags);
                    }
                }
                set_planner_threads(std::max(1, com.fftw_max_thread));
            }
        }

        ~real_plan() {
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                for (fftwf_plan plan : { forward_plan, backward_plan, forward_columns, backward_columns })
                    if (plan)
                        fftwf_destroy_plan(plan);
            }
        }

        real_plan(const real_plan&) = delete;
        real_plan& operator=(const real_plan&) = delete;

        // Preserves real
        void forward(const img_t<float>& real, img_t<std::complex<float>>& freq) const {
            if (threads == 1) {
                fftwf_execute_dft_r2c(forward_plan, const_cast<float*>(&real[0]), to_fftw(&freq[0]));
                return;
            }
            const int nb_rows = h * d;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
            {
                // FFTW needs aligned buffers, which rows are not
                img_t<float> line(w, 1);
                img_t<std::complex<float>> line_ft(hw, 1);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int y = 0; y < nb_rows; y++) {
                    std::copy_n(&real[(size_t) y * w], w, &line[0]);
                    fftwf_execute_dft_r2c(forward_plan, &line[0], to_fftw(&line_ft[0]));
                    std::copy_n(&line_ft[0], hw, &freq[(size_t) y * hw]);
                }
                transform_columns(forward_columns, freq);
            }
        }

        // Destroys freq. Unnormalised: the result is scaled by w * h.
        void backward(img_t<std::complex<float>>& freq, img_t<float>& real) const {
            if (threads == 1) {
                fftwf_execute_dft_c2r(backward_plan, to_fftw(&freq[0]), &real[0]);
                return;
            }
            const int nb_rows = h * d;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
            {
                transform_columns(backward_columns, freq);
                img_t<float> line(w, 1);
                img_t<std::complex<float>> line_ft(hw, 1);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int y = 0; y < nb_rows; y++) {
                    std::copy_n(&freq[(size_t) y * hw], hw, &line_ft[0]);
                    fftwf_execute_dft_c2r(backward_plan, to_fftw(&line_ft[0]), &line[0]);
                    std::copy_n(&line[0], w, &real[(size_t) y * w]);
                }
            }
        }

    private:
        static constexpr int GROUP = 16; // columns transformed together, for the CPU cache

        static fftwf_complex *to_fftw(std::complex<float> *c) {
            return reinterpret_cast<fftwf_complex*>(c);
        }

        // To be called by all the threads of a parallel region
        void transform_columns(fftwf_plan plan, img_t<std::complex<float>>& freq) const {
            img_t<std::complex<float>> columns(GROUP, h);
            columns.set_value(std::complex<float>(0.f)); // the last group can have unused columns
            const int nb_groups = (hw + GROUP - 1) / GROUP;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (int group = 0; group < nb_groups * d; group++) {
                const int x = group % nb_groups * GROUP, count = std::min(GROUP, hw - x);
                std::complex<float> *first = &freq[(size_t) (group / nb_groups) * hw * h + x];
                for (int y = 0; y < h; y++)
                    std::copy_n(first + (size_t) y * hw, count, &columns[y * GROUP]);
                fftwf_execute_dft(plan, to_fftw(&columns[0]), to_fftw(&columns[0]));
                for (int y = 0; y < h; y++)
                    std::copy_n(&columns[y * GROUP], count, first + (size_t) y * hw);
            }
        }

        const int w, h, d, hw;
        int threads = 1;
        fftwf_plan forward_plan = nullptr, backward_plan = nullptr; // of rows if there are several threads
        fftwf_plan forward_columns = nullptr, backward_columns = nullptr;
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
