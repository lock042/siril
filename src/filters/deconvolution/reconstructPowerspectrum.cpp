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

#include <cstdlib>
#include <cmath>
#include <complex>
#include <algorithm>
#include <cassert>
#include <memory>
#include "algos/img_t/image.hpp"
#include "core/settings.h"
#include "algos/img_t/image_fft.hpp"
#include "angleSet.hpp"

/// reconstruct the power spectrum from a set of autocorrelations of projections
/// each projection is used to reconstruct one or more coefficients
template <typename T>
void reconstructPowerspectrum(img_t<T>& powerSpectrum, const img_t<T>& acProjections,
                              const std::vector<angle_t>& angleSet, int psSize)
{
    powerSpectrum.ensure_size(psSize*2+1, psSize*2+1);
    powerSpectrum.set_value(0.);

    const int w = acProjections.w;
    std::unique_ptr<const fft::real_plan> plan;
    {
        img_t<T> real(w, 1);
        img_t<std::complex<T>> freq(w / 2 + 1, 1);
        plan = std::make_unique<const fft::real_plan>(real, freq, get_fftw_planner_flags(), 1);
    }

#ifdef _OPENMP
    #pragma omp parallel num_threads(com.max_thread) if (com.max_thread > 1)
#endif
    {
        img_t<T> autocorrelation(w, 1);
        img_t<std::complex<T>> ftAutocorrelation(w / 2 + 1, 1);

#ifdef _OPENMP
        #pragma omp for schedule(static)
#endif
        for (int j = 0; j < (int) angleSet.size(); j++) {
            // compute the discrete Fourier transform of the autocorrelation
            // (= power spectrum by the Wiener-Khinchin theorem)
            std::copy_n(&acProjections(0, j), w, &autocorrelation[0]);
            plan->forward(autocorrelation, ftAutocorrelation);
            const T normalize = std::abs(ftAutocorrelation[0]);

            // extract and place back the coefficient that intersect the grid
            // (no other angle has a sample at these positions)
            for (int i = 1; i < psSize + 1; i++) {
                int xOffset = i * angleSet[j].x;
                int yOffset = i * angleSet[j].y;
                if (std::abs(xOffset) > psSize || std::abs(yOffset) > psSize)
                    break;

                // place the sample in the 2D power spectrum
                int sliceOffset = std::max(std::abs(xOffset), std::abs(yOffset));
                const T power = std::abs(ftAutocorrelation[sliceOffset]) / normalize;
                powerSpectrum(psSize + xOffset, psSize + yOffset) = power;
                powerSpectrum(psSize - xOffset, psSize - yOffset) = power;
            }
        }
    }

    // the DC value of the kernel is 1
    powerSpectrum(psSize, psSize) = 1.;
}
