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

#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <algorithm>

#ifndef M_PI
#define M_PI 3.14159265358979323846  /* pi */
#endif

#include "algos/img_t/image.hpp"
#include "utils.hpp"

/// project the gradients by shearing + accumulation
template <typename T>
void projectImage(img_t<T>& projections, const img_t<T>& u_x, const img_t<T>& u_y,
                const std::vector<angle_t>& angleSet)
{
    assert(u_x.w == u_y.w);
    assert(u_x.h == u_y.h);

    const int maxSize = u_x.w + u_x.h;
    const int nbAngles = angleSet.size();

    projections.ensure_size(maxSize, nbAngles);

    // The images are larger than the CPU caches: accumulate them by tiles for several
    // angles at once, instead of reading them from the main memory for each angle
    const int ANGLES = 16, TILE_W = 1024, TILE_H = 16;

    // Process the angles sheared along rows, then the others with the transposed images
    for (bool horizontalShear : { true, false }) {
        std::vector<int> selection;
        for (int a = 0; a < nbAngles; a++) {
            const bool horizontal = angleSet[a].angle >= -M_PI/4 && angleSet[a].angle <= M_PI/4;
            if (horizontal == horizontalShear)
                selection.push_back(a);
        }

        img_t<T> transposed_x, transposed_y;
        if (!horizontalShear) {
            utils::transpose(transposed_x, u_x);
            utils::transpose(transposed_y, u_y);
        }
        const img_t<T>& gx = horizontalShear ? u_x : transposed_x;
        const img_t<T>& gy = horizontalShear ? u_y : transposed_y;
        const int w = gx.w;
        const int h = gx.h;

#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
        for (int first = 0; first < (int) selection.size(); first += ANGLES) {
            const int n = std::min(ANGLES, (int) selection.size() - first);
            struct { T cos, sin; T *line; std::vector<int> offsets; } proj[ANGLES];
            for (int i = 0; i < n; i++) {
                const int a = selection[first + i];
                const double angle = angleSet[a].angle;
                const double factor = horizontalShear ? std::tan(angle) : 1. / std::tan(angle);
                const int start = (maxSize - w - factor*h) / 2;
                proj[i].cos = std::cos(angle);
                proj[i].sin = std::sin(angle);
                proj[i].line = &projections(0, a);
                proj[i].offsets.resize(h);
                for (int y = 0; y < h; y++)
                    proj[i].offsets[y] = start + round(factor * y);

                // Values that won't get any samples are replaced by NAN. The offset changes
                // by one at most between two rows, so there are no gaps.
                const auto ends = std::minmax(proj[i].offsets.front(), proj[i].offsets.back());
                std::fill_n(proj[i].line, maxSize, T(NAN));
                std::fill(proj[i].line + ends.first, proj[i].line + ends.second + w, T(0.));
            }

            for (int y0 = 0; y0 < h; y0 += TILE_H) {
                for (int x0 = 0; x0 < w; x0 += TILE_W) {
                    const int x1 = std::min(x0 + TILE_W, w);
                    for (int i = 0; i < n; i++) {
                        const T cos = proj[i].cos, sin = proj[i].sin;
                        for (int y = y0; y < std::min(y0 + TILE_H, h); y++) {
                            T *line = proj[i].line + proj[i].offsets[y];
                            const T *px = &gx(0, y), *py = &gy(0, y);
#ifdef _OPENMP
                            #pragma omp simd
#endif
                            for (int x = x0; x < x1; x++)
                                line[x] += px[x] * cos + py[x] * sin;
                        }
                    }
                }
            }
        }
    }
}

/// project the intensity by shearing + accumulation
template <typename T>
void projectImage(img_t<T>& projections, const img_t<T>& u,
                const std::vector<angle_t>& angleSet)
{
    int w = u.w;
    int h = u.h;
    int maxSize = w + h;

    projections.ensure_size(maxSize, angleSet.size());

    // Transpose the image outside the parallel region
    img_t<T> ut = u;
    ut.transpose();

#ifdef _OPENMP
    #pragma omp parallel
    {
#endif
        std::vector<T> accumulationLine(maxSize);
        std::vector<int> countLine(maxSize);

#ifdef _OPENMP
        #pragma omp for schedule(dynamic)
#endif
        for (unsigned a = 0; a < angleSet.size(); a++) {
            // Reset the accumulators
            std::fill(accumulationLine.begin(), accumulationLine.end(), 0.);
            std::fill(countLine.begin(), countLine.end(), 0);

            double factor;
            bool horizontalShear;
            if (angleSet[a].angle >= -M_PI/4 && angleSet[a].angle <= M_PI/4) {
                factor = std::tan(angleSet[a].angle);
                horizontalShear = true;
            } else {
                factor = 1. / std::tan(angleSet[a].angle);
                horizontalShear = false;
            }

            if (horizontalShear) {
                int start = (maxSize - w - factor*h) / 2;
                for (int y = 0; y < h; y++) {
                    int offset = start + round(factor * y);
                    for (int x = 0; x < w; x++) {
                        accumulationLine[x + offset] += u(x, y);
                        countLine[x + offset]++;
                    }
                }
            } else {
                int start = (maxSize - h - factor*w) / 2;
                for (int x = 0; x < w; x++) {
                    int offset = start + round(factor * x);
                    for (int y = 0; y < h; y++) {
                        accumulationLine[y + offset] += ut(y, x);
                        countLine[y + offset]++;
                    }
                }
            }

            // Replace values that didn't get any samples by NAN
            for (int i = 0; i < maxSize; i++) {
                if (!countLine[i])
                    accumulationLine[i] = NAN;
            }

            // Copy to the resulting image
            std::copy(accumulationLine.begin(), accumulationLine.end(), &projections(0, a));
        }
#ifdef _OPENMP
    }
#endif
}
