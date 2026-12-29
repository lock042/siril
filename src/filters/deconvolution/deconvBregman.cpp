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
#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_fft.hpp"

/// Total variation deconvolution with the split Bregman method of Goldstein and Osher:
/// minimizes |grad(u)| + lambda/2 |K*u - f|^2, beta being the weight of the constraint d = grad(u).
/// Single channel only, for small images: it doesn't use threads.
/// Boundaries are circular and have to be handled elsewhere.
template <typename T>
void deconvBregman(img_t<T>& u, const img_t<T>& f, const img_t<T>& K,
                  int numIter, T lambda, T beta)
{
    assert(f.d == 1);
    assert(K.w % 2 && K.h % 2);
    using complex = std::complex<T>;
    const int w = f.w;
    const int h = f.h;
    const int hw = w / 2 + 1;
    const T weight = lambda / beta;
    const T scale = T(1) / (T(w) * h); // the inverse transform is unnormalised
    const T threshold = T(1) / beta;

    img_t<T> rhs(w, h);
    img_t<complex> freq(hw, h), Ktf(hw, h), K_ft(hw, h);
    const fft::real_plan plan(rhs, freq, FFTW_ESTIMATE, 1);

    rhs.padcirc(K);
    plan.forward(rhs, K_ft);
    plan.forward(f, Ktf);
    const T Ksum = K.sum();

    // terms that don't change: weight * conj(F(K)).F(f), and the inverse of weight * |F(K)|^2 + |F(grad)|^2
    img_t<T> inverse(hw, h);
    for (int y = 0; y < h; y++) {
        for (int x = 0; x < hw; x++) {
            const complex k = K_ft(x, y) / Ksum;
            const T DtD = 4. - 2. * std::cos(2. * M_PI * x / w) - 2. * std::cos(2. * M_PI * y / h);
            Ktf(x, y) *= weight * std::conj(k);
            inverse(x, y) = scale / std::max(weight * std::norm(k) + DtD, T(1e-12));
        }
    }

    // d - b, where d is the shrunk gradient and b the Bregman variable, and b
    img_t<T> vx(w, h), vy(w, h), bx(w, h), by(w, h);
    bx.set_value(0);
    by.set_value(0);
    img_t<T> result(f);
    for (int iter = 0; iter < numIter; iter++) {
        for (int y = 0; y < h; y++) {
            const T *row = &result(0, y), *below = &result(0, y + 1 < h ? y + 1 : 0);
            for (int x = 0; x < w; x++) {
                // shrink gradient + b to get d, and what is left is the new b
                const T gx = row[x + 1 < w ? x + 1 : 0] - row[x] + bx(x, y);
                const T gy = below[x] - row[x] + by(x, y);
                const T mag = std::sqrt(gx * gx + gy * gy);
                const T shrink = mag > threshold ? T(1) - threshold / mag : T(0);
                bx(x, y) = gx - shrink * gx;
                by(x, y) = gy - shrink * gy;
                vx(x, y) = shrink * gx - bx(x, y);
                vy(x, y) = shrink * gy - by(x, y);
            }
        }
        for (int y = 0; y < h; y++) {
            const int above = y > 0 ? y - 1 : h - 1;
            for (int x = 0; x < w; x++)
                rhs(x, y) = vx(x > 0 ? x - 1 : w - 1, y) - vx(x, y) + vy(x, above) - vy(x, y);
        }
        plan.forward(rhs, freq);
        for (int i = 0; i < freq.size; i++)
            freq[i] = (Ktf[i] + freq[i]) * inverse[i];
        plan.backward(freq, result);
    }
    u = std::move(result);
}
