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

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

#ifdef __linux__
#include <fstream>
#include <sys/resource.h>
#include <unistd.h>
#endif

#include <criterion/criterion.h>

#include "algos/img_t/image_extension.hpp"
#include "filters/deconvolution/column_groups.hpp"
#include "filters/deconvolution/deconvolve.hpp"
#include "filters/deconvolution/deconvBregman.hpp"
#include "filters/deconvolution/regularization.hpp"
#include "filters/deconvolution/star_psf.hpp"

extern "C" {
#include "algos/statistics.h"
#include "algos/PSF.h"
// from filters/synthstar.h, which can't be included from C++
void makegaussian(float *psf, int size, float fwhm, float lum, float xoffset, float yoffset, float ratio, float angle);
void makemoffat(float *psf, const int size, const float fwhm, const float lum, const float xoff, const float yoff, const float beta, float ratio, float angle);
// from core/arithm.h
void gaussblur(float *y, float *x, int w, int h, float sigma);
// from io/image_format_fits.h
int new_fit_image(fits **fit, int width, int height, int nblayer, data_type type);
void clearfits(fits *fit);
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
	const int r = K.w / 2;
	for (int y = 0; y < in.h; y++)
		for (int x = 0; x < in.w; x++) {
			double v = 0.0;
			for (int j = -r; j <= r; j++)
				for (int i = -r; i <= r; i++)
					v += K(i + r, j + r) * in((x - dir * i + in.w) % in.w, (y - dir * j + in.h) % in.h);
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
// The default regularization is strong
static img_t<float> run(const img_t<float>& f, const img_t<float>& psf, int iters, regtype_t reg, float stop = -1.f, float step = 0.01f, float noise = 0.f, float alpha = 50.f, bool keep_flux = false) {
	img_t<float> x(f), K(psf);
	deconvolve::ringing_criterion<float> ringing = { stop, imgops::noise_level(f), iters };
	ringing.counted = { 0, 0, f.w, f.h, 0, 0 };
	deconvolve::rl_deconvolve_fft<float>(x, x, K, 2.f * alpha, iters, reg, step, noise, stop >= 0.f ? &ringing : nullptr, -1.0, nullptr, keep_flux);
	return x;
}

// The solver must give the same results as direct convolutions, also with an asymmetric PSF
Test(deconvolution, rl_matches_direct_convolution) {
	const img_t<float> f = make_image();
	const float step = 0.01f, weight = 0.01f; // the ones of run() by default
	for (bool symmetric : { true, false }) {
		const img_t<float> K = make_psf(symmetric);
		for (regtype_t reg : { REG_NONE_MULT, REG_NONE_GRAD, REG_TV_MULT, REG_TV_GRAD, REG_FH_MULT, REG_FH_GRAD }) {
			const bool multiplicative = reg >= REG_TV_MULT;
			img_t<float> est(f), term(W, H);
			for (int i = 0; i < 5; i++) {
				img_t<float> ratio = circular(est, K, 1);
				ratio.map(f / ratio);
				ratio = circular(ratio, K, -1);
				if (reg == REG_TV_MULT || reg == REG_TV_GRAD)
					regularization::total_variation(term, est, multiplicative ? 4.f * weight : 0.f, multiplicative ? 0.f : 4.f * weight * step);
				else if (reg == REG_FH_MULT || reg == REG_FH_GRAD)
					regularization::hessian(term, est);
				if (multiplicative)
					est.map(est * ratio / img::max(0.5f, 1.f - weight * term));
				else
					est.map(est + step * (ratio - 1.f + weight * term));
			}
			const double d = max_diff(est, run(f, K, 5, reg));
			cr_assert(d < 1e-5, "regtype %d, symmetric %d: differs from direct convolution by %g", reg, symmetric, d);
		}
	}
}

// Penalties that the regularization terms must decrease
static double total_variation_penalty(const img_t<double>& u) {
	double sum = 0.0;
	for (int y = 0; y < u.h; y++)
		for (int x = 0; x < u.w; x++)
			sum += std::hypot(x < u.w - 1 ? u(x + 1, y) - u(x, y) : 0.0, y < u.h - 1 ? u(x, y + 1) - u(x, y) : 0.0);
	return sum;
}

static double hessian_penalty(const img_t<double>& u) {
	double sum = 0.0;
	for (int y = 0; y < u.h; y++)
		for (int x = 0; x < u.w; x++) {
			const bool right = x < u.w - 1, bottom = y < u.h - 1;
			const double xx = x > 0 && right ? u(x + 1, y) - 2 * u(x, y) + u(x - 1, y) : 0.0;
			const double yy = y > 0 && bottom ? u(x, y + 1) - 2 * u(x, y) + u(x, y - 1) : 0.0;
			const double xy = right && bottom ? u(x + 1, y + 1) - u(x + 1, y) - u(x, y + 1) + u(x, y) : 0.0;
			sum += std::sqrt(xx * xx + yy * yy + 2 * xy * xy);
		}
	return sum;
}

// A regularization term is minus the gradient of its penalty: compare it with finite differences,
// for all pixels including borders, with several numbers of threads, hence of bands of rows
Test(deconvolution, regularization_terms) {
	const double step = 1e-6;
	for (int threads : { 1, 3, 40 }) {
		com.max_thread = threads;
		for (int h : { 1, 2, 3, 17 }) {
			img_t<double> u(13, h), tv(13, h), fh(13, h);
			for (int i = 0; i < u.size; i++)
				u[i] = 0.5 + 0.3 * std::sin(1.7 * i * i + 0.3); // irregular: no flat or straight parts
			regularization::total_variation(tv, u);
			regularization::hessian(fh, u);
			for (int i = 0; i < u.size; i++) {
				img_t<double> more(u), less(u);
				more[i] += step;
				less[i] -= step;
				const double expected_tv = (total_variation_penalty(less) - total_variation_penalty(more)) / (2 * step);
				const double expected_fh = (hessian_penalty(less) - hessian_penalty(more)) / (2 * step);
				cr_assert(std::fabs(tv[i] - expected_tv) < 1e-4, "TV, %d rows, pixel %d: %g instead of %g", h, i, tv[i], expected_tv);
				cr_assert(std::fabs(fh[i] - expected_fh) < 1e-4, "Hessian, %d rows, pixel %d: %g instead of %g", h, i, fh[i], expected_fh);
			}
		}
	}
}

// With a noise threshold of 0 the wavelet regularization keeps all the residual: same as TV
Test(deconvolution, wavelet_keeps_everything) {
	const img_t<float> f = make_image(), K = make_psf(false);
	cr_assert(max_diff(run(f, K, 5, REG_WAVELET_MULT), run(f, K, 5, REG_TV_MULT)) < 1e-5, "multiplicative");
	cr_assert(max_diff(run(f, K, 5, REG_WAVELET_GRAD), run(f, K, 5, REG_TV_GRAD)) < 1e-5, "gradient descent");
}

// A blurred star on a noisy background, with blank borders as in registered images
static img_t<float> make_noisy_star() {
	img_t<float> f(128, 120);
	unsigned seed = 1;
	auto random = [&seed] { return (seed = seed * 1103515245u + 12345u, (seed >> 16) % 1000 / 999.f - 0.5f); };
	for (int y = 0; y < f.h; y++)
		for (int x = 0; x < f.w; x++)
			f(x, y) = x < 10 || y >= 112 ? 0.f : 0.1f + 0.002f * (random() + random() + random() + random())
				+ 0.5f * std::exp(-((x - 64) * (x - 64) + (y - 60) * (y - 60)) / 8.f);
	return f;
}

static double background_deviation(const img_t<float>& f) {
	double sum = 0.0, sum2 = 0.0;
	int n = 0;
	for (int y = 10; y < 40; y++)
		for (int x = 20; x < 110; x++, n++) {
			sum += f(x, y);
			sum2 += (double) f(x, y) * f(x, y);
		}
	return std::sqrt(sum2 / n - sum / n * sum / n);
}

// The wavelet regularization must not amplify the noise, and sharpen stars as much as without it
Test(deconvolution, wavelet_noise) {
	const img_t<float> f = make_noisy_star(), K = make_psf(true);
	const double noise = background_deviation(f);
	const double level = imgops::noise_level(f);
	cr_assert(std::fabs(level / noise - 1.0) < 0.15, "noise level %g instead of %g", level, noise);
	const img_t<float> none = run(f, K, 30, REG_NONE_MULT);
	const img_t<float> wavelet = run(f, K, 30, REG_WAVELET_MULT, -1.f, 0.01f, 3.f * level, 3000.f);
	cr_assert(background_deviation(none) > noise, "noise not amplified without regularization");
	cr_assert(background_deviation(wavelet) < 0.7 * noise, "noise %g, was %g", background_deviation(wavelet), noise);
	cr_assert(wavelet(64, 60) > 0.9f * none(64, 60), "star peak %g, %g without regularization", wavelet(64, 60), none(64, 60));
	for (int i = 0; i < wavelet.size; i++)
		cr_assert(wavelet[i] >= 0.f && wavelet[i] < 5.f, "value %g at %d", wavelet[i], i);
}

// The growth of the noise with the brightness must be found, and stars not be taken for it
Test(deconvolution, noise_growth) {
	const int size = 1000;
	const double sigma = 1e-3, sky = 0.05;
	for (double growth : { 0.0, 0.1 }) { // of the variance, for each standard deviation above the sky
		std::mt19937 generator(3);
		std::normal_distribution<float> gaussian;
		img_t<float> f(size, size);
		f.set_value(sky);
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const double nebula = 30.0 * sigma * std::exp(-(std::pow(x - 500.0, 2.0) + std::pow(y - 500.0, 2.0)) / (2.0 * 120.0 * 120.0));
				const int u = x % 50 - 25, v = y % 50 - 25; // a star in each square of 50 pixels
				f(x, y) += nebula + 0.2 * std::exp(-(u * u + v * v) / 4.0);
				f(x, y) += sigma * std::sqrt(1.0 + growth * (f(x, y) - sky) / sigma) * gaussian(generator);
			}
		const double found = imgops::measure_noise_growth(f).slope * sigma;
		cr_assert(std::fabs(found - growth) < 0.04, "growth %g instead of %g", found, growth);
	}
}

// Without growth, thresholds for each pixel are the same as a single one
Test(deconvolution, detail_limits) {
	const img_t<float> f = make_noisy_star();
	const auto limits = deconvolve::detail_limits<float>(f, 2.5, 0.001, imgops::noise_growth(), make_psf(true));
	cr_assert(limits.size() == 5);
	for (int scale = 0; scale < 5; scale++) {
		const float expected = 2.5 * 0.001 * regularization::significant_residual<float>::noise[scale];
		for (int i = 0; i < f.size; i++)
			cr_assert(std::fabs(limits[scale][i] / expected - 1.f) < 1e-3f);
	}
	// they grow where the background is brighter, but not on stars
	img_t<float> g = f;
	const int right = g.w / 2;
	for (int y = 0; y < g.h; y++)
		for (int x = right; x < g.w; x++)
			g(x, y) += 0.05f;
	const imgops::noise_growth growth = { 0.1, 100.0 }; // sky and slope
	const auto star = deconvolve::detail_limits<float>(f, 2.5, 0.001, growth, make_psf(true));
	const auto nebula = deconvolve::detail_limits<float>(g, 2.5, 0.001, growth, make_psf(true));
	cr_assert(std::fabs(star[0](64, 60) / limits[0](64, 60) - 1.f) < 0.15f);
	cr_assert(nebula[0](g.w - 3, 15) > 2.f * limits[0](g.w - 3, 15));
	cr_assert(std::fabs(nebula[0](3, 15) / limits[0](3, 15) - 1.f) < 0.15f);
}

// Strong total variation must smooth the noise instead of making the image oscillate
Test(deconvolution, total_variation_is_stable) {
	const img_t<float> f = make_noisy_star(), K = make_psf(true);
	const double noise = imgops::noise_level(f), result = imgops::noise_level(run(f, K, 30, REG_TV_MULT));
	cr_assert(result < 0.5 * noise, "noise %g, was %g", result, noise);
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

// The wavelet regularization must be able to keep the flux of stars that are not much brighter than the noise
Test(deconvolution, wavelet_flux) {
	const int size = 256, spacing = 32;
	img_t<float> K(15, 15);
	for (int y = 0; y < 15; y++)
		for (int x = 0; x < 15; x++)
			K(x, y) = std::exp(-((x - 7) * (x - 7) + (y - 7) * (y - 7)) / (2.f * 1.7f * 1.7f));
	const img_t<float> star = K;
	// like the PSFs that Siril makes, narrower than stars
	for (int i = 0; i < K.size; i++)
		K[i] = std::pow(star[i], 1.f / (0.8f * 0.8f));
	K.map(K / K.sum());
	const float level = 0.001f, peak = 10.f * level;
	std::mt19937 generator(5);
	std::normal_distribution<float> gaussian(0.f, level);
	img_t<float> f(size, size);
	for (int i = 0; i < f.size; i++)
		f[i] = 0.05f + gaussian(generator);
	double flux = 0.0;
	for (int y = spacing / 2; y < size; y += spacing)
		for (int x = spacing / 2; x < size; x += spacing)
			for (int j = -7; j <= 7; j++)
				for (int i = -7; i <= 7; i++) {
					const float v = peak * star(i + 7, j + 7);
					f(x + i, y + j) += v;
					flux += v;
				}
	const img_t<float> result = run(f, K, 30, REG_WAVELET_MULT, -1.f, 0.01f, 2.5f * level, 1000.f, true);
	double change = 0.0;
	for (int y = spacing / 2; y < size; y += spacing)
		for (int x = spacing / 2; x < size; x += spacing)
			for (int j = -5; j <= 5; j++)
				for (int i = -5; i <= 5; i++)
					change += result(x + i, y + j) - f(x + i, y + j);
	cr_assert(std::abs(change / flux) < 0.1, "flux of stars changed by %g%%", 100.0 * change / flux);
}

Test(deconvolution, rl_stopping_criterion) {
	const img_t<float> f = make_star_image(make_gaussian_psf(1.2f));
	const img_t<float> K = make_gaussian_psf(1.6f); // too wide: rings
	const deconvolve::ringing_monitor<float> monitor(f, K, imgops::noise_level(f), { 0, 0, f.w, f.h, 0, 0 });
	const double limit = 0.5;
	const int iters = 15;
	cr_assert(monitor.percentage(f) == 0.0, "ringing found in the observed image");
	// last iteration within the limit
	int expected = 1;
	while (expected < iters && monitor.percentage(run(f, K, expected + 1, REG_NONE_MULT)) <= limit)
		expected++;
	cr_assert(expected < iters, "no ringing to detect");
	const img_t<float> full = run(f, K, iters, REG_NONE_MULT);
	cr_assert(std::isfinite(full.sum()), "blank areas are not handled");
	cr_assert(max_diff(run(f, K, expected, REG_NONE_MULT), run(f, K, iters, REG_NONE_MULT, limit)) == 0.0,
			"did not stop at iteration %d", expected);
	// cannot be above 100%: never stop
	cr_assert(max_diff(full, run(f, K, iters, REG_NONE_MULT, 100.f)) == 0.0, "stopped early");
	// small gradient descent steps don't cause ringing
	cr_assert(max_diff(run(f, K, iters, REG_NONE_GRAD, -1.f, 1e-5f),
				run(f, K, iters, REG_NONE_GRAD, limit, 1e-5f)) == 0.0, "stopped because of a small step");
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

// The transforms done by groups of columns must do circular convolutions, for whole images and for kernels
Test(deconvolution, column_groups) {
	const img_t<float> f = make_image(), K = make_psf(false);
	for (int threads : { 1, 2 }) {
		const fft::column_groups fft(W, H, threads);
		const float scale = 1.f / (W * H);
		const int n = fft.GROUP * H;
		fft::column_groups::spectrum K_ft(fft.GROUP, H, fft.nb_groups), freq;
		img_t<float> k(K), out;
		fft.kernel(k, false, [&](int group, const fft::column_groups::complex *c) {
			std::copy_n(c, n, &K_ft(0, 0, group));
		});
		fft.rows_forward(freq, f);
		fft.columns(freq, true, [&](int group, fft::column_groups::complex *c) {
			for (int i = 0; i < n; i++)
				c[i] *= K_ft[i + group * n] * scale;
		});
		fft.rows_backward(freq, out);
		double d = max_diff(circular(f, K, 1), out);
		cr_assert(d < 1e-6, "convolution differs by %g", d);

		fft.kernel(k, true, [&](int, fft::column_groups::complex *c) {
			for (int i = 0; i < n; i++)
				c[i] *= scale;
		});
		d = max_diff(K, k);
		cr_assert(d < 1e-7, "kernel differs by %g after a round trip", d);

		// circular gradient, of a pixel: the power is the transform of the autocorrelation
		img_t<float> laplacian(3, 3);
		laplacian.set_value(0.f);
		fft.kernel(laplacian, true, [&](int group, fft::column_groups::complex *c) {
			for (int y = 0; y < H; y++)
				for (int i = 0; i < fft.GROUP; i++)
					c[i + y * fft.GROUP] = (fft.gradient_x(group)[i] + fft.gradient_y(y)) * scale;
		});
		cr_assert_float_eq(laplacian(1, 1), 4.f, 1e-5);
		cr_assert_float_eq(laplacian(0, 1), -1.f, 1e-5);
		cr_assert_float_eq(laplacian(1, 2), -1.f, 1e-5);
		cr_assert_float_eq(laplacian(0, 0), 0.f, 1e-5);
	}
}

Test(deconvolution, gaussblur) {
	img_t<float> in(40, 31), out(40, 31);
	in.set_value(0.f);
	in(20, 15) = 1.f;
	const float sigma = 1.6f;
	gaussblur(&out[0], &in[0], in.w, in.h, sigma);
	cr_assert_float_eq(out.sum(), 1.f, 1e-5);
	const double peak = 1.0 / (3.14159265 * sigma * sigma);
	cr_assert_float_eq(out(20, 15), peak, 1e-4);
	cr_assert_float_eq(out(22, 14), peak * std::exp(-5.0 / (sigma * sigma)), 1e-4);
	// circular boundaries
	in.set_value(0.f);
	in(0, 0) = 1.f;
	gaussblur(&out[0], &in[0], in.w, in.h, sigma);
	cr_assert_float_eq(out(39, 30), peak * std::exp(-2.0 / (sigma * sigma)), 1e-4);
}

// An image made of sharp edges
static img_t<float> make_edges() {
	img_t<float> sharp(160, 144);
	sharp.set_value(0.2f);
	uint32_t state = 1;
	auto random = [&state](int n) { state = state * 1664525u + 1013904223u; return (int) ((state >> 16) % n); };
	for (int i = 0; i < 40; i++) {
		const int x0 = random(150), y0 = random(134), rw = 6 + random(30), rh = 6 + random(30);
		const float v = 0.1f + random(90) / 100.f;
		for (int y = y0; y < std::min(y0 + rh, sharp.h); y++)
			for (int x = x0; x < std::min(x0 + rw, sharp.w); x++)
				sharp(x, y) = v;
	}
	return sharp;
}

// Spectral irregularity: candidate kernels are compared by the sparsity of the gradients of the
// image deconvolved with them. The right one must win against its mirror image and no deconvolution.
Test(deconvolution, kernel_scoring) {
	const img_t<float> sharp = make_edges();
	img_t<float> K(7, 7), mirror(7, 7), delta(7, 7);
	for (int y = 0; y < 7; y++)
		for (int x = 0; x < 7; x++)
			K(x, y) = std::exp(-((x - 2) * (x - 2) + (y - 2) * (y - 2)) / 1.5f)
				+ 0.4f * std::exp(-((x - 5) * (x - 5) + (y - 4) * (y - 4)) / 2.f);
	K.map(K / K.sum());
	mirror.flip(K);
	delta.set_value(0.f);
	delta(3, 3) = 1.f;
	const img_t<float> f = circular(sharp, K, 1);
	auto score = [&f](const img_t<float>& kernel, img_t<float>& u) {
		deconvBregman(u, f, kernel, 10, 3000.f, 400.f);
		double l1 = 0.0, l2 = 0.0;
		for (int y = 1; y < u.h; y++)
			for (int x = 1; x < u.w; x++) {
				const double norm = std::hypot(u(x, y) - u(x - 1, y), u(x, y) - u(x, y - 1));
				l1 += norm;
				l2 += norm * norm;
			}
		return l1 / std::sqrt(l2);
	};
	img_t<float> u, unused;
	const double right = score(K, u), mirrored = score(mirror, unused), none = score(delta, unused);
	cr_assert(right < 0.95 * mirrored && right < 0.95 * none, "scores: right %g, mirrored %g, none %g", right, mirrored, none);
	double before = 0.0, after = 0.0;
	for (int i = 0; i < f.size; i++) {
		before += (f[i] - sharp[i]) * (f[i] - sharp[i]);
		after += (u[i] - sharp[i]) * (u[i] - sharp[i]);
	}
	cr_assert(after < 0.25 * before, "deconvolution: squared error %g, was %g", after, before);
}

// Blind estimation of the PSF of an image made of sharp edges
Test(deconvolution, l0_kernel_estimation) {
	const img_t<float> K = make_psf(true);
	img_t<float> f = circular(make_edges(), K, 1);
	for (int better_kernel : { 0, 1 }) {
		for (int multiscale : { 0, 1 }) {
			estk_data args = {};
			args.rx = f.w;
			args.ry = f.h;
			args.nchans = 1;
			args.fdata = &f[0];
			args.ks = 7;
			args.lambda = 1e-2f;
			args.lambda_ratio = 1 / 1.1f;
			args.lambda_min = 1e-3f;
			args.gamma = 20.f;
			args.iterations = 5;
			args.multiscale = multiscale;
			args.scalefactor = 0.5f;
			args.better_kernel = better_kernel;
			args.downscaleblur = 1.6f;
			args.k_l1 = 0.5f;
			float *k = estimate_kernel(&args, 1);
			double error = 0.0, norm = 0.0;
			for (int i = 0; i < K.size; i++) {
				error += (k[i] - K[i]) * (k[i] - K[i]);
				norm += K[i] * K[i];
			}
			free(k);
			error = std::sqrt(error / norm);
			printf("better_kernel %d, multiscale %d: error %g\n", better_kernel, multiscale, error);
			cr_assert(error < 0.25, "better_kernel %d, multiscale %d: error %g", better_kernel, multiscale, error);
		}
	}
}

// The Wiener filter solves (K'K + sigma) x = (1 + sigma) K'f, K' being the correlation with K
Test(deconvolution, wiener) {
	const float sigma = 0.01f;
	for (int width : { W, W + 1 }) {
		img_t<float> f(width, H), K = make_psf(false);
		for (int y = 0; y < H; y++)
			for (int x = 0; x < width; x++)
				f(x, y) = 0.3f + 0.01f * ((x * 7 + y * 13) % 5) + (x > 20 && x < 35 && y > 12 && y < 30 ? 0.5f : 0.f);
		img_t<float> x(f), expected = circular(f, K, -1);
		deconvolve::wiener_deconvolve(x, x, K, sigma);
		img_t<float> left = circular(circular(x, K, 1), K, -1);
		left.map(left + sigma * x);
		expected.map(expected * (1.f + sigma));
		const double d = max_diff(left, expected);
		cr_assert(d < 1e-5, "not the solution: %g", d);
		cr_assert(std::fabs(x.sum() / f.sum() - 1.f) < 1e-5, "brightness changed by %g", x.sum() / f.sum());
	}
}

// Its scheme converges to the same total variation problem as the split Bregman method with Bregman variables
Test(deconvolution, split_bregman) {
	const float lambda = 200.f;
	const img_t<float> K = make_psf(false);
	for (int width : { 64, 63 }) {
		img_t<float> sharp(width, H);
		for (int y = 0; y < H; y++)
			for (int x = 0; x < width; x++)
				sharp(x, y) = 0.2f + (x > 20 && x < 35 && y > 12 && y < 30 ? 0.5f : 0.f);
		img_t<float> f = circular(sharp, K, 1);
		for (int i = 0; i < f.size; i++)
			f[i] += 0.004f * ((i * 7919) % 11 - 5);
		img_t<float> x(f), reference(f);
		deconvolve::sb_deconvolve(x, x, K, lambda, 1.f, 2.f * std::sqrt(2.f), 256.f, 20);
		deconvBregman(reference, f, K, 300, lambda, 10.f);
		auto objective = [&](const img_t<float>& u) {
			const img_t<float> blurred = circular(u, K, 1);
			img_t<double> v(u.w, u.h);
			double residual = 0.0;
			for (int i = 0; i < u.size; i++) {
				v[i] = u[i];
				residual += (blurred[i] - f[i]) * (blurred[i] - f[i]);
			}
			return total_variation_penalty(v) + lambda / 2 * residual;
		};
		const double best = objective(reference), found = objective(x), start = objective(f);
		cr_assert(found < best + 0.05 * (start - best), "objective %g, should be %g, from %g", found, best, start);
		cr_assert(std::fabs(x.sum() / f.sum() - 1.f) < 1e-5);
		double error = 0.0, initial = 0.0;
		for (int i = 0; i < f.size; i++) {
			error += (x[i] - sharp[i]) * (x[i] - sharp[i]);
			initial += (f[i] - sharp[i]) * (f[i] - sharp[i]);
		}
		cr_assert(error < 0.5 * initial, "squared error %g, from %g", error, initial);
	}
}

static img_t<float> make_noise(int w, int h, float sigma) {
	std::mt19937 generator(1);
	std::normal_distribution<float> normal(0.f, sigma);
	img_t<float> noise(w, h);
	for (int i = 0; i < noise.size; i++)
		noise[i] = normal(generator);
	return noise;
}

// Without alpha, the Wiener filter must be close to its best result up to the limit of 100, whatever the noise
Test(deconvolution, wiener_automatic_alpha) {
	const int w = 192, h = 160, ks = 11;
	img_t<float> sharp(w, h), K(ks, ks);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			sharp(x, y) = 0.2f + ((x / 12 + y / 16) % 3) * 0.2f;
	gaussblur(&sharp[0], &sharp[0], w, h, 1.f);
	for (int y = 0; y < ks; y++)
		for (int x = 0; x < ks; x++)
			K(x, y) = std::exp(-((x - 5) * (x - 5) + (y - 5) * (y - 5)) / 4.f);
	K.map(K / K.sum());
	const img_t<float> blurred = circular(sharp, K, 1);
	for (float sigma : { 0.0005f, 0.015f }) {
		const img_t<float> noise = make_noise(w, h, sigma);
		auto error = [&](float inv_alpha) {
			img_t<float> x(w, h);
			x.map(blurred + noise);
			if (inv_alpha >= 0.f)
				wienerdec(&x[0], w, h, 1, &K[0], ks, 1, inv_alpha, 1);
			double sum = 0.0;
			for (int y = ks; y < h - ks; y++)
				for (int i = ks; i < w - ks; i++)
					sum += (x(i, y) - sharp(i, y)) * (x(i, y) - sharp(i, y));
			return std::sqrt(sum);
		};
		const double initial = error(-1.f), found = error(0.f); // not deconvolved, and with the automatic alpha
		double best = initial;
		for (float alpha : { 1.f, 3.f, 10.f, 30.f, 100.f })
			best = std::min(best, error(1.f / alpha));
		cr_assert(found < 1.1 * best, "noise %g: error %g, best %g", sigma, found, best);
		cr_assert(found < initial, "noise %g: error %g, from %g", sigma, found, initial);
	}
}

// The noise must be measured accurately in images full of details, with any PSF
Test(deconvolution, noise_level_beyond_psf) {
	for (float fwhm : { 2.f, 3.5f, 7.f }) {
		const int w = 600, h = 400;
		img_t<float> f(w, h), K(21, 21);
		makegaussian(&K[0], 21, fwhm, 1.f, 0.f, 0.f, 1.f, 0.f);
		for (int y = 0; y < h; y++)
			for (int x = 0; x < w; x++)
				f(x, y) = 0.3f + 0.2f * (((x / 9) * 7 + (y / 7) * 13) % 5 > 2);
		const float sigma = fwhm / 2.3548f;
		gaussblur(&f[0], &f[0], w, h, sigma);
		const img_t<float> noise = make_noise(w, h, 0.002f);
		f.map(f + noise);
		const double level = imgops::noise_level_beyond_psf(f, K);
		cr_assert(level > 0.0017 && level < 0.0025, "FWHM %g: noise level %g", fwhm, level);
	}
	// black images and images smaller than the PSF must not be a problem
	img_t<float> black(300, 300), small(20, 10), K(21, 21);
	black.set_value(0.f);
	small.set_value(0.5f);
	K.set_value(1.f);
	cr_assert(imgops::noise_level_beyond_psf(black, K) == 0.0);
	cr_assert(imgops::noise_level_beyond_psf(small, K) == 0.0);
}

// Background-subtracted images have negative pixels
Test(deconvolution, rl_negative_pixels) {
	const int w = 80, h = 70, ks = 7;
	img_t<float> f(w, h), K(ks, ks);
	makegaussian(&K[0], ks, 3.f, 1.f, 0.f, 0.f, 1.f, 0.f);
	const img_t<float> noise = make_noise(w, h, 0.01f);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			f(x, y) = std::exp(-((x - 40) * (x - 40) + (y - 35) * (y - 35)) / 8.f) + noise(x, y);
	f(10, 10) = -0.5f; // an outlier
	for (regtype_t reg : { REG_NONE_MULT, REG_TV_MULT, REG_FH_MULT, REG_WAVELET_MULT }) {
		img_t<float> x(f);
		cr_assert(fft_richardson_lucy(&x[0], w, h, 1, &K[0], ks, 1, 1.f / 1000.f, 60, 0.f, 1, reg, 0.001f, 0, 2.5f, 0, 0, nullptr, 0, 0, 0) == 0);
		cr_assert(x.min() > -0.2f && x.max() < 6.f, "regularization %d: from %g to %g", reg, x.min(), x.max());
		cr_assert(std::fabs(x.sum() - f.sum()) < 0.05f * f.sum() + 1.f, "regularization %d: sum %g instead of %g", reg, x.sum(), f.sum());
	}
}

// The tests of slices are meaningless if the image is processed as a whole
static int count_slices(const img_t<float>& f, int overlap) {
	int count = 0;
	img_t<float> in(f), out;
	in.process_in_slices((size_t) 1 << 32, 6, out, overlap, [&count](img_t<float>&) { count++; });
	return count;
}

// Slices that are not modified must give the same image, also if their overlap is large for their size
Test(deconvolution, slice_geometry) {
	const int max_slice_size = com.pref.max_slice_size;
	com.pref.max_slice_size = 512;
	const img_t<float> f = make_noise(600, 520, 1.f); // both above the maximum slice size
	for (int overlap : { 14, 270 }) {
		img_t<float> in(f), out;
		int count = 0;
		in.process_in_slices((size_t) 1 << 32, 6, out, overlap, [&count](img_t<float>&) { count++; });
		cr_assert(count > 1, "overlap %d: not in slices", overlap);
		cr_assert(out.w == f.w && out.h == f.h && max_diff(out, f) == 0.0, "overlap %d: different image", overlap);
	}
	com.pref.max_slice_size = max_slice_size;
}

// Processing in slices, as when memory is short, must not leave seams
Test(deconvolution, slices) {
	const int w = 520, h = 520, ks = 7; // both above the maximum slice size
	const int max_slice_size = com.pref.max_slice_size;
	img_t<float> f(w, h), K(ks, ks);
	makegaussian(&K[0], ks, 2.f, 1.f, 0.f, 0.f, 1.f, 0.f);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			f(x, y) = 0.3f + 0.2f * (((x / 19) * 7 + (y / 17) * 13) % 5 > 2);
	gaussblur(&f[0], &f[0], w, h, 0.85f);
	const img_t<float> noise = make_noise(w, h, 0.002f);
	f.map(f + noise);
	for (int method = 0; method < 3; method++) {
		img_t<float> results[2];
		for (int sliced = 0; sliced < 2; sliced++) {
			img_t<float>& x = results[sliced];
			x = f;
			com.pref.max_slice_size = sliced ? 512 : 0;
			cr_assert((count_slices(f, 2 * ks) > 1) == (sliced > 0), "wrong number of slices");
			if (method == 0)
				wienerdec(&x[0], w, h, 1, &K[0], ks, 1, 1.f / 500.f, 1);
			else if (method == 1)
				split_bregman(&x[0], w, h, 1, &K[0], ks, 1, 0.f, 3, 1);
			else
				fft_richardson_lucy(&x[0], w, h, 1, &K[0], ks, 1, 1.f / 1000.f, 5, 0.f, 1,
						REG_WAVELET_MULT, 0.001f, 0, 2.5f, 0, 0, nullptr, 0, 0, 0);
		}
		// the borders of the image depend on its opposite side
		const double d = max_diff(results[0], results[1], 2 * ks);
		cr_assert(d < 0.01, "method %d: seams of %g", method, d);
		cr_assert(max_diff(results[0], f) > 0.02, "method %d did nothing", method);
	}
	com.pref.max_slice_size = max_slice_size;
}

// A scene that is larger than the images of it: what is beyond their borders is known
static img_t<float> make_scene(int size) {
	img_t<float> scene(size, size);
	for (int y = 0; y < size; y++)
		for (int x = 0; x < size; x++)
			scene(x, y) = 0.4f + 0.1f * std::sin(x * 0.11f + y * 0.05f) + 0.1f * std::cos(y * 0.13f - x * 0.07f)
				+ 0.2f * (((x / 23) * 7 + (y / 19) * 13) % 5 > 2);
	return scene;
}

static img_t<float> crop(const img_t<float>& in, int x0, int y0, int w, int h) {
	img_t<float> out(w, h);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			out(x, y) = in(x0 + x, y0 + y);
	return out;
}

// Error of an image in the band of given width along its borders
static double border_error(const img_t<float>& a, const img_t<float>& b, int width) {
	double sum = 0.0;
	long count = 0;
	for (int y = 0; y < a.h; y++)
		for (int x = 0; x < a.w; x++)
			if (x < width || y < width || x >= a.w - width || y >= a.h - width) {
				sum += (a(x, y) - b(x, y)) * (a(x, y) - b(x, y));
				count++;
			}
	return std::sqrt(sum / count);
}

// Deconvolution must work up to the borders of the image
Test(deconvolution, borders) {
	const int size = 200, x0 = 35, y0 = 40, w = 131, h = 120, ks = 11;
	const img_t<float> scene = make_scene(size), noise = make_noise(size, size, 0.001f);
	img_t<float> K(ks, ks), blurred(size, size);
	makegaussian(&K[0], ks, 4.f, 1.f, 0.f, 0.f, 0.6f, 30.f);
	K.map(K / K.sum());
	{
		img_t<std::complex<float>> a(size / 2 + 1, size), b(size / 2 + 1, size);
		const fft::real_plan plan(blurred, a, FFTW_ESTIMATE);
		blurred.padcirc(K);
		plan.forward(blurred, a);
		plan.forward(scene, b);
		a.map(a * b * (1.f / (size * size)));
		plan.backward(a, blurred);
		blurred.map(blurred + noise);
	}
	const img_t<float> f = crop(blurred, x0, y0, w, h), sharp = crop(scene, x0, y0, w, h);

	// the image itself must not change
	int left, top;
	const img_t<float> extended = boundary::extend(f, K, boundary::measure(f, K), ks, left, top);
	cr_assert(left >= ks && top >= ks && extended.w - w - left >= ks && extended.h - h - top >= ks);
	cr_assert(max_diff(crop(extended, left, top, w, h), f) == 0.0);
	const auto range = std::minmax_element(f.data.begin(), f.data.end());
	const auto extended_range = std::minmax_element(extended.data.begin(), extended.data.end());
	cr_assert(*extended_range.first >= *range.first && *extended_range.second <= *range.second);

	for (int method = 0; method < 3; method++) {
		auto solve = [&](const img_t<float>& in) {
			img_t<float> x(in);
			if (method == 0)
				wienerdec(&x[0], x.w, x.h, 1, &K[0], ks, 1, 1.f / 500.f, 1);
			else if (method == 1)
				split_bregman(&x[0], x.w, x.h, 1, &K[0], ks, 1, 1.f / 2000.f, 3, 1);
			else
				fft_richardson_lucy(&x[0], x.w, x.h, 1, &K[0], ks, 1, 1.f, 30, 0.f, 1, REG_NONE_MULT, 0.f, 0, 0.f, 0, 0, nullptr, 0, 0, 0);
			return x;
		};
		const double best = border_error(crop(solve(blurred), x0, y0, w, h), sharp, ks / 2);
		const double error = border_error(solve(f), sharp, ks / 2);
		cr_assert(error < 1.4 * best, "method %d: error %g at the borders, %g if what is beyond was known, %g before deconvolution",
				method, error, best, border_error(f, sharp, ks / 2));
	}

	// images smaller than the PSF, or constant
	img_t<float> small = crop(f, 0, 0, 13, 9), flat(40, 30);
	flat.set_value(0.25f);
	wienerdec(&small[0], small.w, small.h, 1, &K[0], ks, 1, 1.f / 500.f, 1);
	wienerdec(&flat[0], flat.w, flat.h, 1, &K[0], ks, 1, 1.f / 500.f, 1);
	cr_assert(std::isfinite(small.sum()) && small.max() < 2.f, "small image: sum %g, maximum %g", small.sum(), small.max());
	for (int i = 0; i < flat.size; i++)
		cr_assert(std::fabs(flat[i] - 0.25f) < 1e-5, "flat image: %g", flat[i]);
}

// All slices must stop at the same iteration, the one of the whole image
Test(deconvolution, stopping_criterion_slices) {
	const int w = 600, h = 520, ks = 11; // both above the maximum slice size
	const int max_slice_size = com.pref.max_slice_size;
	img_t<float> f(w, h), K(ks, ks);
	f.set_value(0.02f);
	// stars, brighter on the right: the first slice has less ringing, and must start again
	std::mt19937 generator(3);
	for (int i = 0; i < 110; i++) {
		const int x0 = 20 + generator() % (w - 40), y0 = 20 + generator() % (h - 40);
		const float peak = x0 < 400 ? 0.08f : 0.9f;
		for (int y = -12; y <= 12; y++)
			for (int x = -12; x <= 12; x++)
				f(x0 + x, y0 + y) += peak * std::exp(-(x * x + y * y) / (2.f * 1.2f * 1.2f));
	}
	const img_t<float> noise = make_noise(w, h, 0.0005f);
	f.map(f + noise);
	makegaussian(&K[0], ks, 1.5f * 2.3548f, 1.f, 0.f, 0.f, 1.f, 0.f); // too wide: rings
	img_t<float> results[3]; // whole, slices, and slices without the criterion
	for (int i = 0; i < 3; i++) {
		results[i] = f;
		com.pref.max_slice_size = i ? 512 : 0;
		cr_assert((count_slices(f, 2 * ks) > 1) == (i > 0), "wrong number of slices");
		fft_richardson_lucy(&results[i][0], w, h, 1, &K[0], ks, 1, 1.f, 12, 1.f, 1, REG_NONE_MULT, 0.f, i < 2, 0.f, 0, 0, nullptr, 0, 0, 0);
	}
	const double d = max_diff(results[0], results[1], 2 * ks);
	cr_assert(d < 0.01, "slices differ from the whole image by %g", d);
	cr_assert(max_diff(results[1], results[2]) > 0.05, "no ringing to detect");
	// exactly the result of doing the same number of iterations in all slices, whether they were
	// stopped early, already right or processed again
	bool same = false;
	for (int iterations = 1; iterations < 12 && !same; iterations++) {
		img_t<float> x(f);
		fft_richardson_lucy(&x[0], w, h, 1, &K[0], ks, 1, 1.f, iterations, 1.f, 1, REG_NONE_MULT, 0.f, 0, 0.f, 0, 0, nullptr, 0, 0, 0);
		same = max_diff(x, results[1]) == 0.0;
	}
	cr_assert(same, "slices have different numbers of iterations");
	com.pref.max_slice_size = max_slice_size;
}

// No dark rings around stars with their protection, nor seams if there are slices, and no change elsewhere
Test(deconvolution, star_protection) {
	const int w = 520, h = 520, ks = 11; // both above the maximum slice size
	const int max_slice_size = com.pref.max_slice_size;
	const float background = 0.02f, sigma = 0.0005f;
	img_t<float> f(w, h), K(ks, ks), distance(w, h);
	f.set_value(background);
	distance.set_value(1000.f);
	std::mt19937 generator(5);
	for (int i = 0; i < 40; i++) {
		const int x0 = 30 + generator() % (w - 60), y0 = 30 + generator() % (h - 60);
		for (int y = -30; y <= 30; y++)
			for (int x = -30; x <= 30; x++) {
				f(x0 + x, y0 + y) += 0.5f * std::exp(-(x * x + y * y) / (2.f * 1.2f * 1.2f));
				distance(x0 + x, y0 + y) = std::min(distance(x0 + x, y0 + y), std::hypot((float) x, (float) y));
			}
	}
	const img_t<float> noise = make_noise(w, h, sigma);
	f.map(f + noise);
	makegaussian(&K[0], ks, 1.4f * 2.3548f, 1.f, 0.f, 0.f, 1.f, 0.f); // too wide: rings
	img_t<float> results[3]; // without protection, with it, and with it in slices
	double depth[3] = { 0.0 }, flux[3] = { 0.0 };
	for (int i = 0; i < 3; i++) {
		results[i] = f;
		com.pref.max_slice_size = i == 2 ? 512 : 0;
		cr_assert((count_slices(f, 2 * ks) > 1) == (i == 2), "wrong number of slices");
		fft_richardson_lucy(&results[i][0], w, h, 1, &K[0], ks, 1, 1.f / 1000.f, 8, 0.f, 1, REG_WAVELET_MULT, 0.f, 0, 2.5f, 0, i > 0, nullptr, 0, 0, 0);
		long count = 0;
		for (int j = 0; j < f.size; j++) {
			flux[i] += results[i][j] - background;
			if (distance[j] < 8.f) {
				const double dip = std::max(0.f, background - results[i][j]) / sigma;
				depth[i] += dip * dip;
				count++;
			}
		}
		depth[i] = std::sqrt(depth[i] / count);
	}
	com.pref.max_slice_size = max_slice_size;
	cr_assert(depth[0] > 4.0, "no rings to prevent (%g)", depth[0]);
	cr_assert(depth[1] < 0.4 * depth[0], "rings of %g, %g without protection", depth[1], depth[0]);
	cr_assert(std::fabs(flux[1] / flux[0] - 1.0) < 0.05, "flux changed from %g to %g", flux[0], flux[1]);
	const double d = max_diff(results[1], results[2], 2 * ks);
	cr_assert(d < 0.01, "seams of %g", d);
	const double peak = results[0].max();
	double far = 0.0, sharpest = 0.0;
	for (int j = 0; j < f.size; j++) {
		if (distance[j] > 25.f)
			far = std::max(far, (double) std::fabs(results[1][j] - results[0][j]));
		sharpest = std::max(sharpest, (results[0][j] - results[1][j]) / peak);
	}
	cr_assert(far < sigma, "background changed by %g", far);
	cr_assert(sharpest < 0.05, "stars are less sharp, by %g", sharpest);
}

// The profile of stars must be measured with saturated stars, close neighbours and approximate positions, and the
// PSF made from it must make stars smaller without dark rings, for any size and profile
Test(deconvolution, psf_from_stars) {
	const int w = 300, h = 280, r = 45, ks = 15;
	const float angle = 30.f * M_PI / 180.f, background = 0.02f, sigma = 0.0003f, beta = 2.2f, fwhm = 2.6f;
	const float alpha = 0.5f * fwhm / std::sqrt(std::pow(2.f, 1.f / beta) - 1.f);
	img_t<float> f(w, h);
	f.set_value(background);
	std::mt19937 generator(7);
	std::uniform_real_distribution<float> uniform;
	std::vector<star_psf::position> positions, centres;
	for (int i = 0; i < 30; i++) {
		const float x0 = uniform(generator) * w, y0 = uniform(generator) * h;
		const float peak = i < 3 ? 4.f : 0.6f * std::pow(uniform(generator), 2.f) + 0.005f;
		centres.push_back({ x0, y0 });
		positions.push_back({ x0 + uniform(generator) * 2.f - 1.f, y0 + uniform(generator) * 2.f - 1.f });
		for (int y = std::max(0, (int) y0 - r); y < std::min(h, (int) y0 + r); y++)
			for (int x = std::max(0, (int) x0 - r); x < std::min(w, (int) x0 + r); x++) {
				const float dx = x - x0, dy = y - y0;
				const float u = (dx * std::cos(angle) + dy * std::sin(angle)) / 1.1f, v = (dy * std::cos(angle) - dx * std::sin(angle)) * 1.1f;
				f(x, y) += peak * std::pow(1.f + (u * u + v * v) / (alpha * alpha), -beta);
			}
	}
	const img_t<float> noise = make_noise(w, h, sigma);
	f.map(img::min(1.f, f + noise));
	star_psf::moffat found = star_psf::fit(f, positions, fwhm * 1.15);
	cr_assert(found.nb_stars > 10, "%d stars", found.nb_stars);
	cr_assert(std::fabs(found.fwhm_max() / (1.1 * fwhm) - 1.0) < 0.05 && std::fabs(found.fwhm_min() / (fwhm / 1.1) - 1.0) < 0.05,
			"FWHM %g x %g instead of %g x %g", found.fwhm_max(), found.fwhm_min(), 1.1 * fwhm, fwhm / 1.1);
	cr_assert(std::fabs(found.beta / beta - 1.0) < 0.15, "beta %g instead of %g", found.beta, beta);

	const star_psf::gaussian psf(found);
	cr_assert(psf.kernel_size() % 2 == 1 && psf.kernel_size() <= ks, "size %d", psf.kernel_size());
	cr_assert(psf.longest > psf.shortest && psf.longest < 0.85 * found.fwhm_max());
	img_t<float> K(ks, ks), exact(ks, ks);
	psf.fill(&K[0], ks);
	for (int i = 0; i < exact.size; i++)
		exact[i] = found(i % ks - ks / 2, i / ks - ks / 2);
	// longest along the same direction as stars
	cr_assert(K(ks / 2 + 2, ks / 2 + 1) > K(ks / 2 + 2, ks / 2 - 1), "wrong orientation");
	// pixels darker than the background, except around saturated stars, with the PSF and with the exact profile
	long dark[2] = { 0 };
	for (int k = 0; k < 2; k++) {
		img_t<float> x(f);
		fft_richardson_lucy(&x[0], w, h, 1, k ? &exact[0] : &K[0], ks, 1, 1.f / 1000.f, 30, 0.f, 1, REG_WAVELET_MULT, 0.f, 0, 2.5f, 0, 0, nullptr, 0, 0, 0);
		cr_assert(x.max() > 1.2f, "stars were not sharpened");
		for (int y = 0; y < h; y++)
			for (int i = 0; i < w; i++) {
				bool saturated = false;
				for (int s = 0; s < 3; s++)
					saturated |= std::hypot(centres[s].x - i, centres[s].y - y) < 25.0;
				dark[k] += !saturated && x(i, y) < background - 6.f * sigma;
			}
	}
	cr_assert(dark[1] > 200, "beta %g, FWHM %g: no rings to avoid (%ld pixels)", beta, fwhm, dark[1]);
	cr_assert(dark[0] < 0.1 * dark[1], "beta %g, FWHM %g: %ld pixels in dark rings, %ld with the exact profile", beta, fwhm, dark[0], dark[1]);

	found.make_symmetric();
	cr_assert(std::fabs(found.fwhm_max() / found.fwhm_min() - 1.0) < 1e-6);
	cr_assert(std::fabs(found.fwhm_max() / fwhm - 1.0) < 0.05, "FWHM %g instead of %g", found.fwhm_max(), fwhm);
	const img_t<float> empty = make_noise(200, 200, 0.001f);
	cr_assert_eq(star_psf::fit(empty, { { 100.0, 100.0 } }, 3.0).nb_stars, 0);
}

// Stars that are already detected have positions from the top of the image, and each channel gets its own PSF
Test(deconvolution, psf_from_detected_stars) {
	const int w = 300, h = 240, size = w * h;
	const float fwhm[3] = { 2.5f, 3.f, 4.f };
	fits *fit = nullptr;
	cr_assert_eq(new_fit_image(&fit, w, h, 3, DATA_FLOAT), 0);
	const int x0[4] = { 60, 200, 110, 240 }, y0[4] = { 50, 60, 130, 150 }; // rows of the data, not symmetric
	for (int c = 0; c < 3; c++) {
		const img_t<float> noise = make_noise(w, h, 0.0003f);
		const float alpha = 0.5f * fwhm[c] / std::sqrt(std::pow(2.f, 1.f / 3.f) - 1.f);
		for (int i = 0; i < size; i++) {
			fit->fdata[c * size + i] = 0.02f + noise[i];
			for (int s = 0; s < 4; s++) {
				const float x = i % w - x0[s], y = i / w - y0[s];
				fit->fdata[c * size + i] += 0.1f * (s + 1) * std::pow(1.f + (x * x + y * y) / (alpha * alpha), -3.f);
			}
		}
	}
	psf_star stars[4] = {}, *list[5] = { nullptr };
	for (int s = 0; s < 4; s++) {
		stars[s].xpos = x0[s];
		stars[s].ypos = h - 1 - y0[s];
		stars[s].fwhmx = stars[s].fwhmy = 3.2;
		list[s] = &stars[s];
	}
	estk_data args = {};
	args.fit = fit;
	args.fdata = fit->fdata;
	args.rx = w;
	args.ry = h;
	args.nchans = 3;
	args.ks = 5;
	args.recalc_ks = TRUE;
	gfit = fit;
	com.stars = list;
	sequence_is_running = 0;
	float *kernel = estimate_kernel_from_stars(&args, 3);
	sequence_is_running = 1;
	com.stars = nullptr;
	gfit = nullptr;
	cr_assert(kernel != nullptr, "stars not found");
	cr_assert(args.ks > 5 && args.ks % 2 == 1, "size %d", args.ks);
	const int npixels = args.ks * args.ks;
	for (int c = 0; c < 3; c++) {
		cr_assert(std::fabs(args.star_fwhm[c] / fwhm[c] - 1.f) < 0.04f, "channel %d: FWHM %g instead of %g", c, args.star_fwhm[c], fwhm[c]);
		const double sum = std::accumulate(kernel + c * npixels, kernel + (c + 1) * npixels, 0.0);
		cr_assert(std::fabs(sum - 1.0) < 1e-4, "channel %d: sum %g", c, sum);
	}
	free(kernel);
	clearfits(fit);
	free(fit);
}

// The stopping criterion must not give different numbers of iterations to the channels of an image, and blank
// channels must not prevent the processing of others
Test(deconvolution, channels) {
	const int w = 160, h = 140, size = w * h, ks = 11;
	std::vector<float> image(3 * size), K(3 * ks * ks);
	const float widths[3] = { 1.5f, 1.2f, 1.6f }; // of the PSFs, for stars with a sigma of 1.2: some make rings
	for (int c = 0; c < 3; c++) {
		const img_t<float> noise = make_noise(w, h, 0.0005f);
		for (int i = 0; i < size; i++)
			image[c * size + i] = 0.02f + noise[i];
		for (int s = 0; s < 12; s++)
			for (int y = -12; y <= 12; y++)
				for (int x = -12; x <= 12; x++)
					image[c * size + (25 + 40 * (s / 4) + y) * w + 20 + 35 * (s % 4) + x] += 0.5f * std::exp(-(x * x + y * y) / (2.f * 1.2f * 1.2f));
		makegaussian(&K[c * ks * ks], ks, widths[c] * 2.3548f, 1.f, 0.f, 0.f, 1.f, 0.f);
	}
	auto solve = [&](std::vector<float> x, int iterations, bool stop) {
		fft_richardson_lucy(x.data(), w, h, 3, K.data(), ks, 3, 1.f, iterations, 1.f, 1, REG_NONE_MULT, 0.f, stop, 0.f, 0, 0, nullptr, 0, 0, 0);
		return x;
	};
	const std::vector<float> stopped = solve(image, 15, true);
	bool same = false;
	for (int iterations = 1; iterations < 15 && !same; iterations++)
		same = solve(image, iterations, false) == stopped;
	cr_assert(same, "channels have different numbers of iterations, or were not stopped");

	std::vector<float> blank(image);
	std::fill_n(blank.begin(), size, 0.f);
	const std::vector<float> result = solve(blank, 5, false), expected = solve(image, 5, false);
	cr_assert(std::all_of(result.begin(), result.begin() + size, [](float v) { return v == 0.f; }));
	cr_assert(std::equal(result.begin() + size, result.end(), expected.begin() + size), "channels after a blank one were not processed");
}

// With the protection of stars, saturated cores must not cause dark dips inside stars
Test(deconvolution, saturated_stars) {
	const int w = 160, h = 140, ks = 11;
	img_t<float> f(w, h), K(ks, ks);
	f.set_value(0.02f);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++) {
			f(x, y) += 12.f * std::exp(-(std::pow(x - 50.f, 2.f) + std::pow(y - 70.f, 2.f)) / (2.f * 1.4f * 1.4f));
			f(x, y) += 0.6f * std::exp(-(std::pow(x - 110.f, 2.f) + std::pow(y - 70.f, 2.f)) / (2.f * 1.4f * 1.4f));
		}
	const img_t<float> noise = make_noise(w, h, 0.0005f);
	f.map(img::min(1.f, f + noise));
	makegaussian(&K[0], ks, 1.4f * 2.3548f, 1.f, 0.f, 0.f, 1.f, 0.f);
	img_t<float> results[2];
	for (int i = 0; i < 2; i++) {
		results[i] = f;
		fft_richardson_lucy(&results[i][0], w, h, 1, &K[0], ks, 1, 1.f / 1000.f, 20, 0.f, 1, REG_WAVELET_MULT, 0.f, 0, 2.5f, 0, i, nullptr, 0, 0, 0);
	}
	// brightness of the centre relatively to the brightest pixel of the star
	double centre[2];
	for (int i = 0; i < 2; i++) {
		double brightest = 0.0;
		for (int y = 62; y <= 78; y++)
			for (int x = 42; x <= 58; x++)
				brightest = std::max(brightest, (double) results[i](x, y));
		centre[i] = results[i](50, 70) / brightest;
	}
	cr_assert(centre[0] < 0.9, "no dip to prevent (%g, %g)", centre[0], centre[1]);
	cr_assert(centre[1] > 0.75 && centre[1] > centre[0] + 0.1, "centre %g, %g without protection", centre[1], centre[0]);
	cr_assert(std::fabs(results[1](110, 70) / results[0](110, 70) - 1.f) < 0.05f, "the other star changed from %g to %g", results[0](110, 70), results[1](110, 70));
}

// Without any bright star the sky is close to the maximum of the image: it must not be taken for saturated
// stars, whose brightness is allowed to increase
Test(deconvolution, no_bright_star) {
	const int size = 256, spacing = 32, ks = 15;
	const float sky = 0.05f, sigma = 0.001f;
	img_t<float> K(ks, ks);
	makegaussian(&K[0], ks, 0.8f * 1.7f * 2.3548f, 1.f, 0.f, 0.f, 1.f, 0.f);
	const img_t<float> noise = make_noise(size, size, sigma);
	for (float peak : { 10.f, 15.f, 20.f, 30.f }) { // in units of the noise
		img_t<float> f(size, size);
		f.set_value(sky);
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				const int dx = x % spacing - spacing / 2, dy = y % spacing - spacing / 2;
				f(x, y) += peak * sigma * std::exp(-(dx * dx + dy * dy) / (2.f * 1.7f * 1.7f));
			}
		f.map(f + noise);
		double flux[2] = { 0.0 };
		for (int i = 0; i < 2; i++) { // without protection of stars, and with it
			img_t<float> x(f);
			fft_richardson_lucy(&x[0], size, size, 1, &K[0], ks, 1, 1.f / 1000.f, 30, 0.f, 1, REG_NONE_MULT, 0.f, 0, 0.f, 0, i, nullptr, 0, 0, 0);
			for (int j = 0; j < x.size; j++) {
				const int dx = j % size % spacing - spacing / 2, dy = j / size % spacing - spacing / 2;
				if (dx * dx + dy * dy <= 64)
					flux[i] += x[j] - sky;
			}
		}
		cr_expect(std::fabs(flux[1] / flux[0] - 1.0) < 0.03, "flux of stars of %g sigma changed by %g%%", peak, 100.0 * (flux[1] / flux[0] - 1.0));
	}
}

// FFTs split over threads must give the same results as FFTW alone, for any size
Test(deconvolution, threaded_fft) {
	const int sizes[][3] = { { 640, 480, 1 }, { 625, 405, 1 }, { 513, 300, 3 }, { 31, 4001, 1 }, { 4001, 31, 1 } };
	for (auto& size : sizes) {
		const int w = size[0], h = size[1], d = size[2];
		img_t<float> in(w, h, d), out(w, h, d), buffer(w, h, d);
		img_t<std::complex<float>> expected(w / 2 + 1, h, d), freq(w / 2 + 1, h, d);
		const fft::real_plan single(buffer, expected, FFTW_ESTIMATE, 1), threaded(buffer, freq, FFTW_ESTIMATE, 4);
		std::mt19937 generator(5);
		std::normal_distribution<float> normal;
		for (int i = 0; i < in.size; i++)
			in[i] = normal(generator);
		const img_t<float> copy(in);
		single.forward(in, expected);
		threaded.forward(in, freq);
		cr_assert(max_diff(in, copy) == 0.0, "%dx%dx%d: input modified", w, h, d);
		double error = 0.0;
		for (int i = 0; i < freq.size; i++)
			error = std::max(error, (double) std::abs(freq[i] - expected[i]));
		cr_assert(error < 1e-4 * std::sqrt((double) w * h), "%dx%dx%d: spectrum error %g", w, h, d, error);
		threaded.backward(freq, out);
		out.map(out * (1.f / ((float) w * h)));
		cr_assert(max_diff(in, out) < 1e-5, "%dx%dx%d: round trip error %g", w, h, d, max_diff(in, out));
	}
}

// Elongated kernel that depends on the position
static void fill_kernel(float *kernel, int ks, double x, double y) {
	const int r = ks / 2;
	double sum = 0.0;
	for (int j = -r, i = 0; j <= r; j++)
		for (int k = -r; k <= r; k++, i++) {
			const double u = k + 0.4 * j * x - 0.3 * x, v = j * (1.0 + 0.5 * y) + 0.2 * y;
			sum += kernel[i] = std::exp(-(u * u + v * v) / (2.0 + x));
		}
	for (int i = 0; i < ks * ks; i++)
		kernel[i] /= sum;
}

static void fill_test_field(psf_field& field, int w, int h, int ks, double step, bool constant) {
	field.set_grid(w, h, 1, step);
	field.ks = field.profile_size = ks;
	field.kernels.resize((size_t) field.nx * field.ny * ks * ks);
	field.profiles.resize(ks * ks);
	fill_kernel(&field.profiles[0], ks, 0.5, 0.5);
	for (int j = 0; j < field.ny; j++)
		for (int i = 0; i < field.nx; i++)
			fill_kernel(field.kernel(0, i, j), ks, constant ? 0.5 : i / (field.nx - 1.0), constant ? 0.5 : j / (field.ny - 1.0));
}

Test(deconvolution, varying_blur) {
	const int w = 223, h = 190, ks = 9, r = ks / 2;
	const img_t<float> f = make_noise(w, h, 1.f), g = make_noise(w, h, 2.f);
	auto dot = [](const img_t<float>& a, const img_t<float>& b) {
		return std::inner_product(a.data.begin(), a.data.end(), b.data.begin(), 0.0);
	};
	{ // the same PSF everywhere
		psf_field field;
		fill_test_field(field, w, h, ks, 60.0, true);
		img_t<float> a(w, h), b(w, h);
		const img_t<float> K = field.profile(0);
		deconvolve::uniform_blur<float> uniform(K, a);
		deconvolve::varying_blur<float> varying(field, 0, w, h, 0, 0);
		uniform.convolve(f, a);
		varying.convolve(f, b);
		cr_assert(max_diff(a, b) < 1e-5, "convolution: %g", max_diff(a, b));
		uniform.correlate(f, a);
		varying.correlate(f, b);
		cr_assert(max_diff(a, b) < 1e-5, "correlation: %g", max_diff(a, b));
	}
	psf_field field;
	fill_test_field(field, w, h, ks, 60.0, false);
	deconvolve::varying_blur<float> blur(field, 0, w, h, 0, 0);
	img_t<float> Hf(w, h), Hg(w, h);
	blur.convolve(f, Hf);
	blur.correlate(g, Hg);
	const double scale = std::sqrt(dot(f, f) * dot(g, g));
	cr_assert(std::fabs(dot(Hf, g) - dot(f, Hg)) < 1e-6 * scale, "not the adjoint: %g", (dot(Hf, g) - dot(f, Hg)) / scale);

	// points at and between nodes: sum of 1, and the shape of the nodes around them
	for (int i : { 0, 1 }) {
		const int x0 = i ? 82 : std::lround(field.step_x()), y0 = std::lround(field.step_y());
		img_t<float> point(w, h), out(w, h);
		point.set_value(0.f);
		point(x0, y0) = 1.f;
		blur.convolve(point, out);
		cr_assert(std::fabs(std::accumulate(out.data.begin(), out.data.end(), 0.0) - 1.0) < 1e-5);
		const double tx = x0 / field.step_x() - 1.0, ty = y0 / field.step_y() - 1.0;
		for (int y = -r; y <= r; y++)
			for (int x = -r; x <= r; x++) {
				const int k = (y + r) * ks + x + r;
				const double left = tx < 0 ? 0.0 : 1.0 - tx;
				double expected = 0.0;
				expected += left * field.kernel(0, 1, 1)[k] + (tx < 0 ? 1.0 : tx) * field.kernel(0, tx < 0 ? 1 : 2, 1)[k];
				cr_assert(std::fabs(out(x0 + x, y0 + y) - expected) < 3e-3 + std::fabs(ty) * 0.05, "(%d, %d): %g instead of %g", x, y, out(x0 + x, y0 + y), expected);
			}
	}

	// the result must not depend on the number of threads
	com.max_thread = 5;
	deconvolve::varying_blur<float> threaded(field, 0, w, h, 0, 0);
	img_t<float> other(w, h);
	threaded.convolve(f, other);
	cr_assert(max_diff(Hf, other) == 0.0);
	threaded.correlate(g, other);
	cr_assert(max_diff(Hg, other) == 0.0);

	// A part of the image, as with slices, and the same one from a flipped image, as with ROIs
	const int x0 = 35, y0 = 48, pw = 120, ph = 95;
	const img_t<float> part = crop(f, x0, y0, pw, ph), expected = crop(Hf, x0, y0, pw, ph);
	img_t<float> out(pw, ph);
	deconvolve::varying_blur<float>(field, 0, pw, ph, x0, y0).convolve(part, out);
	cr_assert(max_diff(out, expected, ks) < 1e-5, "part: %g", max_diff(out, expected, ks));
	auto flip = [](const img_t<float>& in) {
		img_t<float> flipped(in.w, in.h);
		for (int y = 0; y < in.h; y++)
			std::copy_n(&in[(size_t) y * in.w], in.w, &flipped[(size_t) (in.h - 1 - y) * in.w]);
		return flipped;
	};
	field.flip();
	deconvolve::varying_blur<float>(field, 0, pw, ph, x0, h - y0 - ph).convolve(flip(part), out);
	cr_assert(max_diff(flip(out), expected, ks) < 1e-5, "flipped part: %g", max_diff(flip(out), expected, ks));
}

// Stars that are larger and elongated on one side must become round and of the same size
Test(deconvolution, varying_psf_from_stars) {
	const int w = 450, h = 350, r = 24;
	const float background = 0.02f, sigma = 0.0002f;
	com.max_thread = 4;
	img_t<float> f(w, h);
	f.set_value(background);
	std::mt19937 generator(11);
	std::uniform_real_distribution<float> uniform;
	std::vector<star_psf::position> positions;
	auto width = [&](double x) { return 3.0 + 2.5 * x / w; }; // along x, 3 along y
	for (int i = 0; i < 80; i++) {
		const float x0 = uniform(generator) * w, y0 = uniform(generator) * h;
		const float peak = 0.5f * std::pow(uniform(generator), 2.f) + 0.02f;
		positions.push_back({ x0, y0 });
		const float ax = width(x0) / 2.f / std::sqrt(std::pow(2.f, 1.f / 3.f) - 1.f), ay = width(0) / 2.f / std::sqrt(std::pow(2.f, 1.f / 3.f) - 1.f);
		for (int y = std::max(0, (int) y0 - r); y < std::min(h, (int) y0 + r); y++)
			for (int x = std::max(0, (int) x0 - r); x < std::min(w, (int) x0 + r); x++)
				f(x, y) += peak * std::pow(1.f + std::pow((x - x0) / ax, 2.f) + std::pow((y - y0) / ay, 2.f), -3.f);
	}
	f.map(img::min(1.f, f + make_noise(w, h, sigma)));
	const star_psf::profile_model model(f, positions, 3.8);
	cr_assert(model.valid(), "%d stars", model.nb_stars());
	cr_assert(model.get_order() >= 1 && model.get_order() <= 3, "order %d", model.get_order());
	psf_field field;
	field.set_grid(w, h, 1, 110.0);
	field.ks = field.profile_size = model.get_size();
	field.kernels.resize((size_t) field.nx * field.ny * field.ks * field.ks);
	field.profiles.resize(field.ks * field.ks);
	const star_psf::field_summary summary = star_psf::fill_field(field, 0, model);
	cr_assert(std::fabs(summary.smallest - 3.0) < 0.2 && std::fabs(summary.elongation - width(w) / 3.0) < 0.2,
			"smallest %g, elongation %g", summary.smallest, summary.elongation);

	std::vector<float> average(field.ks * field.ks, 0.f);
	for (size_t i = 0; i < field.kernels.size(); i++)
		average[i % average.size()] += field.kernels[i] / (field.nx * field.ny);
	img_t<float> x[2] = { f, f };
	for (int k = 0; k < 2; k++)
		fft_richardson_lucy(&x[k][0], w, h, 1, average.data(), field.ks, 1, 1.f / 1000.f, 40, 0.f, 1, REG_WAVELET_MULT, 0.f, 0, 2.5f, 0, 1, k ? &field : nullptr, 0, 0, 0);
	double elongation[3];
	for (int k = 0; k < 3; k++) {
		const star_psf::profile_model result(k < 2 ? x[k] : f, positions, k < 2 ? 2.5 : 3.8);
		cr_assert(result.valid());
		std::vector<float> profile(result.get_size() * result.get_size());
		result.evaluate(0.9, 0.0, profile.data());
		elongation[k] = star_psf::measure_profile(profile.data(), result.get_size()).elongation;
	}
	cr_assert(elongation[1] - 1.0 < 0.5 * (elongation[2] - 1.0) && elongation[1] - 1.0 < 0.75 * (elongation[0] - 1.0), "elongation of stars %g, with the same PSF everywhere %g, varying %g", elongation[2], elongation[0], elongation[1]);

	const star_psf::profile_model empty(f, { { 100.0, 100.0 } }, 3.0);
	cr_assert_not(empty.valid());
}

#ifdef _OPENMP
// Statistics use nested parallel regions. If these stay enabled in the thread, FFTW uses them too, and
// deconvolution becomes extremely slow.
Test(deconvolution, statistics_nesting) {
	const int max_levels = omp_get_max_active_levels();
	com.max_thread = 4;
	fits *fit = nullptr;
	cr_assert_eq(new_fit_image(&fit, 64, 48, 3, DATA_FLOAT), 0);
	for (int i = 0; i < 64 * 48 * 3; i++)
		fit->fdata[i] = (i % 101) / 101.f;
	imstats *stats[3] = { nullptr };
	cr_assert_eq(compute_all_channels_statistics_single_image(fit, STATS_BASIC, MULTI_THREADED, stats), 0);
	cr_assert_eq(omp_get_max_active_levels(), max_levels, "nested parallel regions changed");
	for (int i = 0; i < 3; i++)
		free_stats(stats[i]);
	clearfits(fit);
	free(fit);
}
#endif

// Running out of memory must be reported as an error, not crash
Test(deconvolution, out_of_memory) {
	bool thrown = false;
	try {
		fftw_alloc<float>().allocate((size_t) 1 << 56);
	} catch (const std::bad_alloc&) {
		thrown = true;
	}
	cr_assert(thrown);
#if defined(__linux__) && !defined(__SANITIZE_ADDRESS__)
	com.max_thread = 1;
	const int w = 2048, h = 2048, ks = 5;
	std::vector<float> image((size_t) w * h, 0.5f), kernel(ks * ks, 0.04f);
	size_t pages = 0;
	std::ifstream("/proc/self/statm") >> pages;
	const rlim_t limit = (rlim_t) pages * sysconf(_SC_PAGESIZE) + 25 * 1024 * 1024; // less than two images
	const rlimit memory = { limit, limit };
	cr_assert_eq(setrlimit(RLIMIT_AS, &memory), 0);
	cr_assert_neq(wienerdec(image.data(), w, h, 1, kernel.data(), ks, 1, 0.01f, 1), 0);
	cr_assert_neq(split_bregman(image.data(), w, h, 1, kernel.data(), ks, 1, 0.01f, 1, 1), 0);
	cr_assert_neq(fft_richardson_lucy(image.data(), w, h, 1, kernel.data(), ks, 1, 0.01f, 2, 0.f, 1, REG_NONE_MULT, 0.f, 0, 0.f, 0, 0, nullptr, 0, 0, 0), 0);
	cr_assert_eq(image[12345], 0.5f, "the image must not be modified");
#endif
}
