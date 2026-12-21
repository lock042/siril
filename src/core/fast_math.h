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
#ifndef SRC_CORE_FAST_MATH_H_
#define SRC_CORE_FAST_MATH_H_

/* Single precision math for per-pixel loops, in plain C that compilers can
 * vectorize for any architecture.
 *
 * GCC compiles fmaxf() and fminf() to library calls unless told to ignore NaN,
 * and has no vector version of logf(), expf() or powf() without -ffast-math.
 * One such call is enough to keep a whole loop from being vectorized.
 *
 * In a loop that isn't vectorized, the functions of the C library are faster
 * than fast_logf(), fast_expf() and fast_powf(). */

#include <math.h>
#include <stdint.h>
#include <string.h>

/* If a is NaN the result is b, as with fminf() and fmaxf(). */
static inline float fast_minf(float a, float b) {
	return a < b ? a : b;
}

static inline float fast_maxf(float a, float b) {
	return a > b ? a : b;
}

/* Same as fmaxf(0.f, fminf(1.f, x)), including 1 for NaN. */
static inline float clamp01f(float x) {
	x = x < 1.f ? x : 1.f;
	return x > 0.f ? x : 0.f;
}

static inline float fast_bits_to_float(int32_t i) {
	float f;
	memcpy(&f, &i, sizeof f);
	return f;
}

static inline int32_t fast_float_to_bits(float f) {
	int32_t i;
	memcpy(&i, &f, sizeof i);
	return i;
}

/* Natural logarithm of a normal, positive, finite number (at least FLT_MIN), to
 * about 1 ulp. For other arguments, subnormal ones included, the result is
 * meaningless but not a trap. Cephes polynomial.
 * Handling subnormal numbers would slow the stretches by 6-8%, and they don't
 * need it: the arguments are computed from the pixel values and the stretch
 * parameters, and are at least 1e-7, whatever the pixel values (see
 * ght_log_arguments_are_normal in src/tests/stretch_test.c). */
static inline float fast_logf(float x) {
	/* x = m * 2^e with m in [sqrt(1/2), sqrt(2)[ */
	const int32_t ix = (int32_t) ((uint32_t) fast_float_to_bits(x) - 0x3f3504f3u);
	const float e = (float) (ix >> 23);
	const float f = fast_bits_to_float((ix & 0x007fffff) + 0x3f3504f3) - 1.f;
	const float z = f * f;
	float p = 7.0376836292e-2f;
	p = p * f - 1.1514610310e-1f;
	p = p * f + 1.1676998740e-1f;
	p = p * f - 1.2420140846e-1f;
	p = p * f + 1.4249322787e-1f;
	p = p * f - 1.6668057665e-1f;
	p = p * f + 2.0000714765e-1f;
	p = p * f - 2.4999993993e-1f;
	p = p * f + 3.3333331174e-1f;
	return f + (f * z * p - e * 2.12194440e-4f - 0.5f * z) + e * 0.693359375f;
}

/* Exponential, to about 1 ulp. x is limited to [-87, 88], so the result
 * neither overflows nor reaches zero. Cephes polynomial. */
static inline float fast_expf(float x) {
	x = x > -87.f ? x : -87.f;
	x = x < 88.f ? x : 88.f;
	/* k = round(x / log(2)): adding 1.5 * 2^23 rounds to an integer, which
	 * is then in the low bits. Cheaper than converting to an integer. */
	const float kf = x * 1.44269504088896341f + 12582912.f;
	const int32_t k = fast_float_to_bits(kf) - 0x4B400000;
	const float n = kf - 12582912.f;
	const float r = x - n * 0.693359375f + n * 2.12194440e-4f;
	float p = 1.9875691500e-4f;
	p = p * r + 1.3981999507e-3f;
	p = p * r + 8.3334519073e-3f;
	p = p * r + 4.1665795894e-2f;
	p = p * r + 1.6666665459e-1f;
	p = p * r + 5.0000001201e-1f;
	p = p * r * r + r + 1.f;
	return p * fast_bits_to_float((k + 127) << 23);
}

/* x^y for x > 0. The relative error grows with |y ln x|, by about 6e-8 times it. */
static inline float fast_powf(float x, float y) {
	return fast_expf(y * fast_logf(x));
}

/* Inverse hyperbolic sine for 0 <= x < 1e19, accurate also near 0. */
static inline float fast_asinhf(float x) {
	const float x2 = x * x;
	const float u = x + x2 / (1.f + sqrtf(1.f + x2));
	/* log(1 + u), compensating for the rounding of 1 + u */
	const float w = 1.f + u;
	return fast_logf(w) + (u - (w - 1.f)) / w;
}

#endif /* SRC_CORE_FAST_MATH_H_ */
