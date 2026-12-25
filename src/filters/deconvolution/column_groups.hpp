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
#include <cmath>
#include <complex>
#include <vector>

#include <fftw3.h>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_fft.hpp"

#ifndef M_PI
#define M_PI 3.14159265358979323846  /* pi */
#endif

namespace fft {

    // 2D real FFTs of a single channel image, for iterative solvers that alternate between
    // the spatial and the frequency domains. The transform is split in its row and column
    // passes, and the caller's work is done on each row and on each group of columns while
    // they are in the CPU cache, instead of in separate passes over the whole images.
    //
    // Only the w / 2 + 1 columns of the half-spectrum are computed. They are stored in groups
    // of GROUP columns: a spectrum is a GROUP x h x nb_groups image, whose element (i, y, g)
    // is the frequency (g * GROUP + i, y). The columns padding the last group are zeros in the
    // output of rows_forward(), and are ignored by rows_backward().
    class column_groups {
    public:
        static constexpr int GROUP = 8;
        using complex = std::complex<float>;
        using spectrum = img_t<complex>;
        const int w, h, nb_groups;

        column_groups(int w, int h, int threads) : w(w), h(h),
                nb_groups((w / 2 + GROUP) / GROUP),
                // small images are faster with fewer threads
                threads(std::max(1, std::min(threads, w * h / 8192))) {
            img_t<float> line(w, 1);
            spectrum line_ft(nb_groups * GROUP, 1), columns(GROUP, h);
            fftwf_complex *c = reinterpret_cast<fftwf_complex*>(&columns[0]);
            fftwf_complex *l = reinterpret_cast<fftwf_complex*>(&line_ft[0]);
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                // the threads are used to run several 1D transforms in parallel
                set_planner_threads(1);
                for (unsigned flags : { (unsigned) FFTW_WISDOM_ONLY, get_fftw_planner_flags() }) {
                    if (!row_r2c)
                        row_r2c = fftwf_plan_dft_r2c_1d(w, &line[0], l, flags);
                    if (!row_c2r)
                        row_c2r = fftwf_plan_dft_c2r_1d(w, l, &line[0], flags);
                    if (!column_fwd)
                        column_fwd = fftwf_plan_many_dft(1, &this->h, GROUP, c, nullptr, GROUP, 1,
                                                         c, nullptr, GROUP, 1, FFTW_FORWARD, flags);
                    if (!column_bwd)
                        column_bwd = fftwf_plan_many_dft(1, &this->h, GROUP, c, nullptr, GROUP, 1,
                                                         c, nullptr, GROUP, 1, FFTW_BACKWARD, flags);
                }
                set_planner_threads(std::max(1, threads));
            }
            // |F(\partial_x)|^2 and |F(\partial_y)|^2 for circular forward differences
            dx2.resize(nb_groups * GROUP);
            for (int x = 0; x < nb_groups * GROUP; x++)
                dx2[x] = 2.0 - 2.0 * std::cos(2.0 * M_PI * x / w);
            dy2.resize(h);
            for (int y = 0; y < h; y++)
                dy2[y] = 2.0 - 2.0 * std::cos(2.0 * M_PI * y / h);
        }

        ~column_groups() {
#ifdef _OPENMP
#pragma omp critical (fftw)
#endif
            {
                fftwf_destroy_plan(row_r2c);
                fftwf_destroy_plan(row_c2r);
                fftwf_destroy_plan(column_fwd);
                fftwf_destroy_plan(column_bwd);
            }
        }

        column_groups(const column_groups&) = delete;
        column_groups& operator=(const column_groups&) = delete;

        // Squared magnitude of the transfer function of the gradient, for the frequencies of
        // row y of a group: gradient_x(g)[i] + gradient_y(y)
        const float *gradient_x(int group) const { return &dx2[group * GROUP]; }
        float gradient_y(int y) const { return dy2[y]; }

        // Transform rows: each thread calls make_source() to get a function that will be
        // called as source(y, float *row), with increasing y, to provide the rows.
        template <typename F>
        void rows_forward(spectrum& out, const F& make_source) const {
            out.resize(GROUP, h, nb_groups);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
            {
                img_t<float> line(w, 1);
                spectrum line_ft(nb_groups * GROUP, 1);
                auto source = make_source();
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int y = 0; y < h; y++) {
                    source(y, &line[0]);
                    row_forward(line, line_ft);
                    for (int g = 0; g < nb_groups; g++)
                        std::copy_n(&line_ft[g * GROUP], GROUP, &out(0, y, g));
                }
            }
        }

        // Transform all the rows of an image
        void rows_forward(spectrum& out, const img_t<float>& in) const {
            assert(in.w == w && in.h == h && in.d == 1);
            rows_forward(out, [&in] {
                return [&in](int y, float *row) { std::copy_n(&in(0, y), in.w, row); };
            });
        }

        // Run op(group, complex *columns) for each group, columns having h rows of GROUP
        // elements, after the forward transform of the columns and before the backward one.
        template <typename F>
        void columns(spectrum& freq, bool backward, const F& op) const {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1)
#endif
            for (int g = 0; g < nb_groups; g++) {
                complex *c = &freq(0, 0, g);
                execute(column_fwd, c);
                op(g, c);
                if (backward)
                    execute(column_bwd, c);
            }
        }

        // Unnormalised: the result of the whole backward transform is scaled by w * h.
        void rows_backward(const spectrum& freq, img_t<float>& out) const {
            out.resize(w, h);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
            {
                img_t<float> line(w, 1);
                spectrum line_ft(nb_groups * GROUP, 1);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int y = 0; y < h; y++) {
                    for (int g = 0; g < nb_groups; g++)
                        std::copy_n(&freq(0, y, g), GROUP, &line_ft[g * GROUP]);
                    row_backward(line_ft, line);
                    std::copy_n(&line[0], w, &out(0, y));
                }
            }
        }

        // Transform a kernel, centered on the origin, run op(group, complex *columns) on each
        // group of columns of its spectrum, then transform back only the pixels of the kernel.
        // The spectrum is never stored. If backward is false the kernel isn't modified.
        // Like above, the backward transform is unnormalised.
        template <typename F>
        void kernel(img_t<float>& k, bool backward, const F& op) const {
            const int cx = k.w / 2, cy = k.h / 2;
            auto wrap = [](int i, int n) { return ((i % n) + n) % n; };
            img_t<float> line(w, 1);
            spectrum line_ft(nb_groups * GROUP, 1);
            spectrum rows(GROUP, k.h, nb_groups);
            for (int y = 0; y < k.h; y++) {
                line.set_value(0.f);
                for (int x = 0; x < k.w; x++)
                    line[wrap(x - cx, w)] += k(x, y);
                row_forward(line, line_ft);
                for (int g = 0; g < nb_groups; g++)
                    std::copy_n(&line_ft[g * GROUP], GROUP, &rows(0, y, g));
            }
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (threads > 1)
#endif
            {
                spectrum c(GROUP, h);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
                for (int g = 0; g < nb_groups; g++) {
                    c.set_value(complex(0.f));
                    for (int y = 0; y < k.h; y++) {
                        complex *row = &c(0, wrap(y - cy, h));
                        for (int i = 0; i < GROUP; i++)
                            row[i] += rows(i, y, g);
                    }
                    execute(column_fwd, &c[0]);
                    op(g, &c[0]);
                    if (!backward)
                        continue;
                    execute(column_bwd, &c[0]);
                    for (int y = 0; y < k.h; y++)
                        std::copy_n(&c(0, wrap(y - cy, h)), GROUP, &rows(0, y, g));
                }
            }
            if (!backward)
                return;
            for (int y = 0; y < k.h; y++) {
                for (int g = 0; g < nb_groups; g++)
                    std::copy_n(&rows(0, y, g), GROUP, &line_ft[g * GROUP]);
                row_backward(line_ft, line);
                for (int x = 0; x < k.w; x++)
                    k(x, y) = line[wrap(x - cx, w)];
            }
        }

    private:
        const int threads;
        fftwf_plan row_r2c = nullptr, row_c2r = nullptr, column_fwd = nullptr, column_bwd = nullptr;
        std::vector<float> dx2, dy2;

        static void execute(fftwf_plan plan, complex *c) {
            fftwf_execute_dft(plan, reinterpret_cast<fftwf_complex*>(c), reinterpret_cast<fftwf_complex*>(c));
        }

        void row_forward(img_t<float>& line, spectrum& line_ft) const {
            fftwf_execute_dft_r2c(row_r2c, &line[0], reinterpret_cast<fftwf_complex*>(&line_ft[0]));
        }

        void row_backward(spectrum& line_ft, img_t<float>& line) const {
            fftwf_execute_dft_c2r(row_c2r, reinterpret_cast<fftwf_complex*>(&line_ft[0]), &line[0]);
        }
    };

}
