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
#include <memory>
#include <vector>
#include "algos/img_t/image.hpp"
#include "column_groups.hpp"
#include "algos/img_t/image_fft.hpp"
#include "utils.hpp"
#include "edgetaper.hpp"
#include "core/processing.h"
#include "core/siril_log.h"

// downsample an image with Gaussian filtering
void gaussian_downsample(img_t<float>& out, const img_t<float>& _in, float factor, float sigma=1.6f) {
    img_t<float> in = _in; // copy input
    if (factor == 1) {
        out = std::move(in);
        return;
    }

    out.resize(std::ceil(in.w/factor), std::ceil(in.h/factor), in.d);

    img_t<float> tmpout(out.w, out.h, 1);
    img_t<float> tmpin(in.w, in.h, 1);
    // process channel by channel
    for (int d = 0; d < in.d; d++) {
        for (int i = 0; i < in.w * in.h; i++) {
            tmpin[i] = in[i + d * in.w * in.h];
        }
        shrink((float*) &tmpout[0], (float*) &tmpin[0], (int) tmpout.w, (int) tmpout.h, (int) tmpin.w, (int) tmpin.h, (float) factor, (float) sigma);
        for (int i = 0; i < out.w * out.h; i++) {
            out[i + d * out.w * out.h] = tmpout[i];
        }
    }
}

struct estimate_kernel_options {
    bool verbose;
    int ks;
    float lambda;
    float lambda_ratio;
    float lambda_min;
    float gamma;
    int iterations;
    bool multiscale;
    float scalefactor;
    float kernel_threshold_max;
    bool remove_isolated;
    bool better_kernel;
    bool warmg;
    bool warmk;
    float upscaleblur;
    float downscaleblur;
    float k_l1;
};

using fft::column_groups;

// Spectra of the fixed part of a least squares problem: the correlation of its input with the
// observed image, and the power spectrum of its input
struct normal_equations {
    column_groups::spectrum corr;
    img_t<float> power;

    void resize(const column_groups& fft) {
        corr.resize(column_groups::GROUP, fft.h, fft.nb_groups);
        power.resize(column_groups::GROUP, fft.h, fft.nb_groups);
    }

    // Set to conj(a).b and |a|^2, or add them, for a group of columns
    void set(int group, const column_groups::complex *a, const column_groups::spectrum& b_ft, bool add = false) {
        const int n = column_groups::GROUP * corr.h;
        const float *af = reinterpret_cast<const float*>(a);
        const float *bf = reinterpret_cast<const float*>(&b_ft(0, 0, group));
        float *cf = reinterpret_cast<float*>(&corr(0, 0, group));
        float *pf = &power(0, 0, group);
        const float keep = add ? 1.f : 0.f;
        if (!add) {
            std::fill_n(cf, 2 * n, 0.f);
            std::fill_n(pf, n, 0.f);
        }
#ifdef _OPENMP
#pragma omp simd
#endif
        for (int i = 0; i < n; i++) {
            const float ar = af[2*i], ai = af[2*i+1], br = bf[2*i], bi = bf[2*i+1];
            cf[2*i] = keep * cf[2*i] + ar * br + ai * bi;
            cf[2*i+1] = keep * cf[2*i+1] + ar * bi - ai * br;
            pf[i] = keep * pf[i] + ar * ar + ai * ai;
        }
    }

    // Replace x by scale.(corr + a.x) / (power + b + c.|F(gradient)|^2) for a group of columns
    void solve(const column_groups& fft, int group, column_groups::complex *x, float scale, float a, float b, float c) const {
        constexpr int N = column_groups::GROUP;
        const float *dx2 = fft.gradient_x(group);
        for (int y = 0; y < fft.h; y++) {
            float *xf = reinterpret_cast<float*>(x + y * N);
            const float *cf = reinterpret_cast<const float*>(&corr(0, y, group));
            const float *pf = &power(0, y, group);
            const float dy2 = fft.gradient_y(y);
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i = 0; i < N; i++) {
                const float s = scale / (pf[i] + b + c * (dx2[i] + dy2));
                xf[2*i] = (cf[2*i] + a * xf[2*i]) * s;
                xf[2*i+1] = (cf[2*i+1] + a * xf[2*i+1]) * s;
            }
        }
    }
};

// estimates the sharp image from the blurry image v and a kernel, with a L0 prior on its gradient
class L0ImagePredictor {
    const column_groups& fft;
    column_groups::spectrum fv, freq;
    normal_equations eq;

    // Provides the rows of the divergence of the hard-thresholded gradient of an image, with
    // circular boundaries. Keeps the vertical component for the next row.
    class shrunk_divergence {
        const img_t<float>& u;
        const float threshold;
        int next_y = -1;
        std::vector<float> gx, gy, gy_above;

        void gradient(int y, std::vector<float>& gx, std::vector<float>& gy) const {
            const int w = u.w;
            const float *row = &u(0, y), *below = &u(0, y + 1 < u.h ? y + 1 : 0);
            const float th = threshold;
            float *px = gx.data(), *py = gy.data();
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 0; x < w - 1; x++) {
                const float dx = row[x + 1] - row[x], dy = below[x] - row[x];
                const bool zero = dx * dx + dy * dy < th;
                px[x] = zero ? 0.f : dx;
                py[x] = zero ? 0.f : dy;
            }
            const float dx = row[0] - row[w - 1], dy = below[w - 1] - row[w - 1];
            const bool zero = dx * dx + dy * dy < th;
            px[w - 1] = zero ? 0.f : dx;
            py[w - 1] = zero ? 0.f : dy;
        }

    public:
        shrunk_divergence(const img_t<float>& u, float threshold) : u(u), threshold(threshold),
                gx(u.w), gy(u.w), gy_above(u.w) {
        }

        void operator()(int y, float *out) {
            if (y != next_y)
                gradient(y > 0 ? y - 1 : u.h - 1, gx, gy_above);
            gradient(y, gx, gy);
            const float *px = gx.data(), *py = gy.data(), *above = gy_above.data();
            out[0] = px[0] - px[u.w - 1] + py[0] - above[0];
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int x = 1; x < u.w; x++)
                out[x] = px[x] - px[x - 1] + py[x] - above[x];
            std::swap(gy, gy_above);
            next_y = y + 1;
        }
    };

public:
    L0ImagePredictor(const column_groups& fft, const img_t<float>& v) : fft(fft) {
        fft.rows_forward(fv, v);
        fft.columns(fv, false, [](int, column_groups::complex*) {});
        eq.resize(fft);
    }

    void solve(img_t<float>& u, const img_t<float>& K,
               float lambda, float beta_init, float beta_rate, float beta_max) {
        assert(K.w % 2);
        assert(K.h % 2);

        // compute conj(F(k)).F(v) and |F(k)|^2
        img_t<float> k(K);
        fft.kernel(k, false, [this](int group, const column_groups::complex *k_ft) {
            eq.set(group, k_ft, fv);
        });

        const float scale = 1.f / ((float) fft.w * fft.h); // the inverse transform is unnormalised
        for (float beta = beta_init; beta < beta_max; beta *= beta_rate) {
            // solve the 'g' update (hard-thresholding of the gradient of u), and get its divergence
            const float threshold = lambda / beta;
            fft.rows_forward(freq, [&u, threshold] { return shrunk_divergence(u, threshold); });

            // solve the 'u' update
            fft.columns(freq, true, [this, scale, beta](int group, column_groups::complex *div) {
                eq.solve(fft, group, div, scale, -beta, 0.f, beta);
            });
            fft.rows_backward(freq, u);
        }
    }
};

class KernelEstimator {
public:
    virtual void solve(img_t<float>& k, const img_t<float>& u, const estimate_kernel_options& opts) = 0;
    virtual ~KernelEstimator() {}

protected:
    const column_groups& fft;
    const int ks;
    const float scale; // normalisation of the inverse transform

    KernelEstimator(const column_groups& fft, int ks) : fft(fft), ks(ks), scale(1.f / ((float) fft.w * fft.h)) {}

    // Clean, center and normalize an estimated kernel
    static void finish(img_t<float>& k, const estimate_kernel_options& opts) {
        // threshold the kernel at some percentage of the max value
        if (opts.kernel_threshold_max > 0.f) {
            float th = k.max() * opts.kernel_threshold_max;
            for (int i = 0; i < k.size; i++)
                k[i] = k[i] < th ? 0.f : k[i];
        }

        // remove isolated connected components
        if (opts.remove_isolated) {
            utils::remove_isolated_cc(k);
        }

        // center the kernel
        utils::center_kernel(k);

        // renormalize after centering since some values can be lost
        float sum = k.sum();
        if (sum > 1e-6) {
            for (int i = 0; i < k.size; i++)
                k[i] /= sum;
        } else {
            // reset the kernel
            k.set_value(0.f);
            k(k.w/2, k.h/2) = 1.f;
        }
    }
};

class FourierKernelEstimator : public KernelEstimator {
    column_groups::spectrum fgv[2], freq;
    normal_equations eq;

    // Transform the rows of a component of the gradient, without circular boundaries
    void gradient_rows(column_groups::spectrum& out, const img_t<float>& u, bool vertical) const {
        fft.rows_forward(out, [&u, vertical] {
            return [&u, vertical](int y, float *out) {
                const float *row = &u(0, y);
                if (vertical) {
                    const float *below = &u(0, std::min(y + 1, u.h - 1));
                    for (int x = 0; x < u.w; x++)
                        out[x] = below[x] - row[x];
                } else {
                    for (int x = 0; x < u.w - 1; x++)
                        out[x] = row[x + 1] - row[x];
                    out[u.w - 1] = 0.f;
                }
            };
        });
    }

public:
    FourierKernelEstimator(const column_groups& fft, const img_t<float>& v, int ks) : KernelEstimator(fft, ks) {
        // precomputes F(\partial_x v) and F(\partial_y v)
        for (int i = 0; i < 2; i++) {
            gradient_rows(fgv[i], v, i == 1);
            fft.columns(fgv[i], false, [](int, column_groups::complex*) {});
        }
        eq.resize(fft);
    }

    // implements Algorithm 3
    void solve(img_t<float>& k, const img_t<float>& u, const estimate_kernel_options& opts) override {
        // solves the Equation (28)
        for (int i = 0; i < 2; i++) {
            gradient_rows(freq, u, i == 1);
            fft.columns(freq, false, [this, i](int group, const column_groups::complex *fgu) {
                eq.set(group, fgu, fgv[i], i == 1);
            });
        }
        k.resize(ks, ks);
        k.set_value(0.f);
        fft.kernel(k, true, [this, &opts](int group, column_groups::complex *k_ft) {
            eq.solve(fft, group, k_ft, scale, 0.f, opts.gamma, 0.f);
        });

        // enforce positivity of the kernel
        for (int i = 0; i < k.size; i++)
            k[i] = std::max(0.f, k[i]);
        finish(k, opts);
    }
};

class IterativeFourierKernelEstimator : public KernelEstimator {
    column_groups::spectrum fv, freq;
    normal_equations eq;

public:
    IterativeFourierKernelEstimator(const column_groups& fft, const img_t<float>& v, int ks) : KernelEstimator(fft, ks) {
        fft.rows_forward(fv, v);
        fft.columns(fv, false, [](int, column_groups::complex*) {});
        eq.resize(fft);
    }

    void solve(img_t<float>& k, const img_t<float>& u, const estimate_kernel_options& opts) override {
        k.resize(ks, ks);
        if (!opts.warmk)
            k.set_value(1.f / (ks * ks));

        fft.rows_forward(freq, u);
        fft.columns(freq, false, [this](int group, const column_groups::complex *fu) {
            eq.set(group, fu, fv);
        });

        for (float gamma = 1.f; gamma < 1e3f; gamma *= 2.f) {
            // solve the linear system
            fft.kernel(k, true, [this, gamma, &opts](int group, column_groups::complex *k_ft) {
                eq.solve(fft, group, k_ft, scale, gamma, gamma, opts.gamma);
            });

            // enforce positivity of the kernel + prox l1
            const float l1_thresh = opts.k_l1 / gamma;
            for (int i = 0; i < k.size; i++)
                k[i] = std::max(0.f, k[i] - l1_thresh);
        }
        finish(k, opts);
    }
};

// implements the inner loop of Algorithm 1
// estimates the sharp image and the kernel from a blurry image and an initialization of u
inline void l0_kernel_estimation(img_t<float>& k, img_t<float>& u, const img_t<float>& v,
                                 const img_t<float>& initu, estimate_kernel_options& opts) {
    const column_groups fft(v.w, v.h, com.fftw_max_thread);
    L0ImagePredictor sharp_predictor(fft, v);
    std::unique_ptr<KernelEstimator> kernel_estimator;
    if (opts.better_kernel)
        kernel_estimator = std::make_unique<IterativeFourierKernelEstimator>(fft, v, opts.ks);
    else
        kernel_estimator = std::make_unique<FourierKernelEstimator>(fft, v, opts.ks);

    u = initu;

    // make sure lambda is not lower than lambda_min
    // in case the user changed lambda_min but not lambda
    opts.lambda = std::max(opts.lambda, opts.lambda_min);

    // estimate the kernel (Algorithm 3)
    kernel_estimator->solve(k, u, opts);

    // alternate between estimating k and u, while decreasing lambda
    for (int i = 0; i < opts.iterations; i++) {
        if (!processing_should_continue())
            break;
        if (opts.verbose) {
            printf("Iteration %d/%d: lambda=%f\n", i+1, opts.iterations, opts.lambda);
        }

        // estimate the sharp image (Algorithm 2)
        {
            float betainit = 2*opts.lambda;
            float betascale = 2;
            if (i != 0 && opts.warmg) {
                // fine tune previous estimation
                betainit = 0.05;
                betascale = 5;
            } else {
                u = v;
            }
            sharp_predictor.solve(u, k, opts.lambda, betainit, betascale, 1e5f);
        }

        kernel_estimator->solve(k, u, opts);

        // update the lambda (decay with a lower bound)
        opts.lambda = std::max(opts.lambda * opts.lambda_ratio, opts.lambda_min);
    }
}

// implements Algorithm 1
// it assumes that the image was previously processed by preprocess_image
// the inner loop is implemented in l0_kernel_estimation
template <typename T>
void multiscale_l0_kernel_estimation(img_t<T>& k, img_t<T>& u, const img_t<T>& v, struct estimate_kernel_options& opts) {
    std::vector<img_t<T>> vs;
    std::vector<int> kernelSizes;
    printf("Multiscale kernel estimation...\n");
    // compute the subsampled versions of v and kernel sizes
    int ks = opts.ks;
    img_t<T> vv = v;
    do {
        // store the downsampled image and kernel size
        vs.push_back(vv);
        kernelSizes.push_back(ks);

        // downsample blurry image
        gaussian_downsample(vv, vv, 1/opts.scalefactor, opts.downscaleblur);

        ks = ks * opts.scalefactor;
        // make the kernel odd-sized
        ks += (ks+1)%2;
    } while (vv.w > 1 && vv.h > 1 && ks >= 3);

    int Nscales = vs.size();
    for (int s = Nscales - 1; s >= 0; s--) {
        int ks = kernelSizes[s];
        const img_t<T>& v = vs[s];
        if (s == Nscales - 1) {
            u = vs[s];
        }

        if (opts.verbose) {
            printf("Estimation at scale %dx%d, kernel size=%d\n", v.w, v.h, ks);
        }

        opts.ks = ks;
        l0_kernel_estimation(k, u, v, u, opts);

        if (s > 0) {
            img_t<T>& nextv = vs[s-1];
            utils::upsample(u, u, 1/opts.scalefactor, nextv.w, nextv.h);
            if (opts.upscaleblur > 0.f) {
                img_t<T> c(u);
                utils::blur(u, c, opts.upscaleblur);
            }
        }
    }
}

// preprocess the input blurry image as describe in Section 2.1
template <typename T>
void preprocess_image(img_t<T>& out, const img_t<T>& _v, struct estimate_kernel_options& opts) {
    img_t<T> v(_v.w, _v.h);

    // convert to grayscale
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
    for (int i = 0; i < v.size; i++) {
        T sum = 0;
        for (int d = 0; d < _v.d; d++) {
            sum += _v[i + d * v.size];
        }
        v[i] = sum / _v.d;
    }

    // normalize the input between 0 and 1
    const T min = std::min(T(0), v.min()); // the strength of the priors depends on it: keep a positive background
    const T max = v.max() - min;
    if (!max) {
        siril_log_error(_("Error: zero input maximum\n"));
        out = std::move(v);
        return;
    }
    v.map((v - min) / max);

    // crop the blurry image so that ffts are faster (at least for the finest scale)
    img_t<T> copy = v;
    int w = v.w;
    int h = v.h;
    int nw = fft::get_optimal_size_down(v.w);
    int nh = fft::get_optimal_size_down(v.h);
    int offx = (w - nw) / 2;
    int offy = (h - nh) / 2;
    v.resize(nw, nh);
    for (int y = 0; y < nh; y++) {
        for (int x = 0; x < nw; x++) {
            v(x, y) = copy(x + offx, y + offy);
        }
    }
    if (opts.verbose && (w != nw || h != nh)) {
        printf("Blurry image cropped from %dx%d to %dx%d.\n", w, h, nw, nh);
    }

    // apply an edgetaper to limit boundary condition errors
    if (!getenv("NOEDGETAPER")) {
        img_t<T> k(opts.ks, opts.ks);
        k.set_value(1./(opts.ks*opts.ks));
        edgetaper(v, v, k);
    }

    out = std::move(v);
}

