/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://siril.org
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

#include <cmath>
#include <cstdint>
#include <vector>

#include <criterion/criterion.h>

#include "filters/deconvolution/deconvolve.hpp"

// from filters/synthstar.h, which can't be included from C++
extern "C" {
void makegaussian(float *psf, int size, float fwhm, float lum, float xoffset, float yoffset, float ratio, float angle);
void makemoffat(float *psf, const int size, const float fwhm, const float lum, const float xoff, const float yoff, const float beta, float ratio, float angle);
}

cominfo com;
int sequence_is_running = 1; // no progress updates
fits *gfit = nullptr;

static void setup(void) {
	com.max_thread = 2;
	com.fftw_max_thread = 1;
}

TestSuite(deconvolution, .init = setup);

// odd and even sizes both matter for the half spectrum
static const int W = 61, H = 48;

static img_t<float> make_image() {
	img_t<float> f(W, H);
	for (int y = 0; y < H; y++)
		for (int x = 0; x < W; x++)
			f(x, y) = 0.05f + 0.01f * ((x * 7 + y * 13) % 5)
				+ 0.8f * std::exp(-((x - 30) * (x - 30) + (y - 22) * (y - 22)) / 8.f);
	return f;
}

static img_t<float> make_psf(bool symmetric) {
	img_t<float> K(7, 7);
	for (int y = 0; y < 7; y++)
		for (int x = 0; x < 7; x++)
			K(x, y) = std::exp(-((x - 3) * (x - 3) + (y - 3) * (y - 3)) / 3.f)
				+ (symmetric ? 0.f : 0.1f * x + 0.05f * y);
	K.map(K / K.sum());
	return K;
}

// Circular convolution (dir = 1) or correlation (dir = -1) with a centred kernel
static img_t<float> circular(const img_t<float>& in, const img_t<float>& K, int dir) {
	img_t<float> out(in.w, in.h);
	for (int y = 0; y < in.h; y++)
		for (int x = 0; x < in.w; x++) {
			double v = 0.0;
			for (int j = -3; j <= 3; j++)
				for (int i = -3; i <= 3; i++)
					v += K(i + 3, j + 3) * in((x - dir * i + in.w) % in.w, (y - dir * j + in.h) % in.h);
			out(x, y) = v;
		}
	return out;
}

static double max_diff(const img_t<float>& a, const img_t<float>& b, int margin = 0) {
	double d = 0.0;
	for (int y = margin; y < a.h - margin; y++)
		for (int x = margin; x < a.w - margin; x++) {
			const double v = std::fabs(a(x, y) - b(x, y));
			if (!(v <= d)) // also catches NaN
				d = v;
		}
	return d;
}

// The callers pass the same image as input and output, so do the same here
static img_t<float> run(bool fft, const img_t<float>& f, const img_t<float>& psf, int iters, regtype_t reg, float stop = -1.f, float step = 0.01f) {
	img_t<float> x(f), K(psf);
	if (fft)
		deconvolve::rl_deconvolve_fft(x, x, K, 0.001f, iters, stop, reg, step, stop >= 0.f);
	else
		deconvolve::rl_deconvolve_naive(x, x, K, 0.001f, iters, stop, reg, step, stop >= 0.f);
	return x;
}

Test(deconvolution, rl_fft_asymmetric_psf) {
	const img_t<float> f = make_image(), K = make_psf(false);
	img_t<float> est(f);
	for (int i = 0; i < 5; i++) {
		img_t<float> ratio = circular(est, K, 1);
		ratio.map(f / ratio);
		ratio = circular(ratio, K, -1);
		est.map(est * ratio);
	}
	const double d = max_diff(est, run(true, f, K, 5, REG_NONE_MULT));
	cr_assert(d < 1e-5, "differs from direct convolution by %g", d);
}

Test(deconvolution, rl_naive_matches_fft) {
	const img_t<float> f = make_image();
	// the two differ in their boundary conditions: 2 iterations of 2 convolutions spread that over 12 pixels
	for (bool symmetric : { true, false }) {
		const img_t<float> K = make_psf(symmetric);
		for (regtype_t reg : { REG_NONE_MULT, REG_NONE_GRAD }) {
			const double d = max_diff(run(true, f, K, 2, reg), run(false, f, K, 2, reg), 13);
			cr_assert(d < 1e-5, "regtype %d, symmetric %d: naive and FFT differ by %g", reg, symmetric, d);
		}
	}
}

// A star on a noisy background, blurred, and a blank border as in registered images
static img_t<float> make_star_image(const img_t<float>& K) {
	const int w = 80, h = 72;
	img_t<float> sharp(w, h);
	sharp.set_value(0.05f);
	sharp(45, 36) = 10.f;
	img_t<float> f = circular(sharp, K, 1);
	uint32_t state = 1;
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++) {
			float noise = 0.f;
			for (int i = 0; i < 4; i++) {
				state = state * 1664525u + 1013904223u;
				noise += (state >> 8) / 16777216.f - 0.5f;
			}
			f(x, y) = x < 12 ? 0.f : f(x, y) + 2e-4f * noise;
		}
	f.map(f / f.max());
	return f;
}

static img_t<float> make_gaussian_psf(float sigma) {
	img_t<float> K(7, 7);
	for (int y = 0; y < 7; y++)
		for (int x = 0; x < 7; x++)
			K(x, y) = std::exp(-((x - 3) * (x - 3) + (y - 3) * (y - 3)) / (2.f * sigma * sigma));
	K.map(K / K.sum());
	return K;
}

Test(deconvolution, rl_stopping_criterion) {
	const img_t<float> f = make_star_image(make_gaussian_psf(1.2f));
	const img_t<float> K = make_gaussian_psf(1.6f); // too wide: rings
	const deconvolve::ringing_monitor<float> monitor(f, K);
	const double limit = 0.5;
	const int iters = 15;
	cr_assert(monitor.percentage(f) == 0.0, "ringing found in the observed image");
	for (bool fft : { true, false }) {
		// last iteration within the limit
		int expected = 1;
		while (expected < iters && monitor.percentage(run(fft, f, K, expected + 1, REG_NONE_MULT)) <= limit)
			expected++;
		cr_assert(expected < iters, "fft %d: no ringing to detect", fft);
		const img_t<float> full = run(fft, f, K, iters, REG_NONE_MULT);
		cr_assert(std::isfinite(full.sum()), "fft %d: blank areas are not handled", fft);
		cr_assert(max_diff(run(fft, f, K, expected, REG_NONE_MULT), run(fft, f, K, iters, REG_NONE_MULT, limit)) == 0.0,
				"fft %d: did not stop at iteration %d", fft, expected);
		// cannot be above 100%: never stop
		cr_assert(max_diff(full, run(fft, f, K, iters, REG_NONE_MULT, 100.f)) == 0.0, "fft %d: stopped early", fft);
		// small gradient descent steps don't cause ringing
		cr_assert(max_diff(run(fft, f, K, iters, REG_NONE_GRAD, -1.f, 1e-5f),
					run(fft, f, K, iters, REG_NONE_GRAD, limit, 1e-5f)) == 0.0, "fft %d: stopped because of a small step", fft);
	}
}

/* The profile must be at half its peak half a FWHM away from the centre, on both axes */
static void check_fwhm(const std::vector<float>& psf, int size, const char *name, float beta) {
	const int c = size / 2;
	const float peak = psf[c + c * size];
	// FWHM of 6 pixels on x, 6 / 0.75 = 8 on y
	cr_assert_float_eq(psf[c + 3 + c * size] / peak, 0.5f, 1e-4, "%s, beta %g: wrong width on x", name, beta);
	cr_assert_float_eq(psf[c + (c + 4) * size] / peak, 0.5f, 1e-4, "%s, beta %g: wrong width on y", name, beta);
}

Test(deconvolution, psf_fwhm) {
	const int size = 31;
	std::vector<float> psf(size * size);
	makegaussian(psf.data(), size, 6.f, 1.f, 0.5f, -0.5f, 0.75f, 0.f);
	check_fwhm(psf, size, "Gaussian", 0.f);
	for (float beta : { 1.5f, 2.f, 3.f, 5.f, 10.f }) {
		makemoffat(psf.data(), size, 6.f, 1.f, 0.5f, -0.5f, beta, 0.75f, 0.f);
		check_fwhm(psf, size, "Moffat", beta);
	}
}
