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

/* The stretches are evaluated by loops written for vectorization: check them
 * against the plain scalar formulas. */

#include <criterion/criterion.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>

#include "core/siril.h"
#include "core/fast_math.h"
#include "filters/asinh.h"
#include "filters/ght.h"

cominfo com;
fits *gfit = NULL;

#define N 5000	/* not a multiple of the block size */

static float *make_ramp(int nchans) {
	float *v = malloc(N * nchans * sizeof(float));
	for (int c = 0; c < nchans; c++)
		for (int i = 0; i < N; i++)
			v[c * N + i] = (float) ((i * (c + 1)) % N) / (N - 1);
	return v;
}

Test(stretch, fast_math_accuracy) {
	for (float x = 1e-30f; x < 1e30f; x *= 1.0137f) {
		const float e = fabsf(fast_logf(x) - logf(x));
		cr_assert(e <= 3e-7f * fmaxf(1.f, fabsf(logf(x))), "log(%g)", x);
	}
	for (float x = -86.f; x < 88.f; x += 0.0173f)
		cr_assert(fabsf(fast_expf(x) / expf(x) - 1.f) < 3e-7f, "exp(%g)", x);
	for (float x = 1e-20f; x < 1e15f; x *= 1.0137f)
		cr_assert(fabsf(fast_asinhf(x) / asinhf(x) - 1.f) < 5e-7f, "asinh(%g)", x);
	cr_assert_eq(fast_asinhf(0.f), 0.f);
	cr_assert(isfinite(fast_logf(0.f)) && isfinite(fast_logf(-1.f)));
	cr_assert(isfinite(fast_expf(1e30f)) && isfinite(fast_expf(-1e30f)));
}

Test(stretch, clamp) {
	cr_assert_eq(clamp01f(-1.f), 0.f);
	cr_assert_eq(clamp01f(0.25f), 0.25f);
	cr_assert_eq(clamp01f(2.f), 1.f);
	cr_assert_eq(clamp01f(NAN), fmaxf(0.f, fminf(1.f, NAN)));
}

static void check_ght(ght_params p) {
	float *in = make_ramp(3), *out = malloc(3 * N * sizeof(float));
	ght_compute_params c = { 0 };
	GHTsetup(&c, p.B, p.D, p.LP, p.SP, p.HP, p.stretchtype);

	p.payne_colourstretchmodel = COL_INDEP;
	apply_linked_ght_to_fbuf_indep(in, out, N, 3, &p, FALSE);
	for (int i = 0; i < 3 * N; i++) {
		const float ref = GHTp(in[i], &p, &c);
		cr_assert(fabsf(out[i] - ref) < 2e-6f + 2e-6f * fabsf(ref),
		          "type %d B %g D %g LP %g SP %g HP %g: f(%g) = %.8g, expected %.8g",
		          p.stretchtype, p.B, p.D, p.LP, p.SP, p.HP, in[i], out[i], ref);
	}

	if (p.stretchtype != STRETCH_LINEAR) {
		/* luminance, clipped, with the green channel left alone */
		fits f = { 0 }, t = { 0 };
		f.type = t.type = DATA_FLOAT;
		f.rx = t.rx = f.naxes[0] = t.naxes[0] = N;
		f.ry = t.ry = f.naxes[1] = t.naxes[1] = 1;
		f.naxes[2] = t.naxes[2] = 3;
		f.fdata = in;
		t.fdata = out;
		p.payne_colourstretchmodel = COL_EVENLUM;
		p.clip_mode = CLIP;
		p.do_green = FALSE;
		apply_linked_ght_to_fits(&f, &t, &p, FALSE);
		for (int i = 0; i < N; i++) {
			const float lum = 0.5f * in[i] + 0.5f * in[2 * N + i];
			const float k = GHTp(lum, &p, &c) / fmaxf(lum, FLT_MIN);
			const float ref = fminf(1.f, fmaxf(0.f, in[i] * k));
			cr_assert(fabsf(out[i] - ref) < 4e-6f, "type %d B %g D %g: %.8g, expected %.8g",
			          p.stretchtype, p.B, p.D, out[i], ref);
			cr_assert_eq(out[N + i], in[N + i]);
		}
	}
	free(in);
	free(out);
}

Test(stretch, ght_matches_scalar_formula) {
	const float Bs[] = { -5.f, -1.5f, -1.f, -0.5f, 0.f, 0.5f, 5.f, 15.f };
	const float Ds[] = { 0.5f, 5.f, 50.f };
	com.max_thread = 1;
	for (int type = STRETCH_PAYNE_NORMAL; type <= STRETCH_LINEAR; type++)
		for (int b = 0; b < 8; b++)
			for (int d = 0; d < 3; d++)
				for (int region = 0; region < 2; region++) {
					ght_params p = { .B = Bs[b], .D = Ds[d], .stretchtype = type,
						.do_red = TRUE, .do_green = TRUE, .do_blue = TRUE };
					p.LP = region ? 0.05f : 0.f;
					p.SP = region ? 0.2f : 0.f;
					p.HP = region ? 0.8f : 1.f;
					p.BP = type == STRETCH_LINEAR ? 0.1f : 0.f;
					check_ght(p);
				}
}

Test(stretch, ght_without_stretch_is_identity) {
	com.max_thread = 1;
	float *in = make_ramp(3), *out = malloc(3 * N * sizeof(float));
	ght_params p = { .HP = 1.f, .do_red = TRUE, .do_green = TRUE, .do_blue = TRUE };
	apply_linked_ght_to_fbuf_indep(in, out, N, 3, &p, FALSE);
	cr_assert_arr_eq(in, out, 3 * N * sizeof(float));
	free(in);
	free(out);
}

Test(stretch, asinh_matches_scalar_formula) {
	com.max_thread = 1;
	const float beta = 100.f, offset = 0.05f;
	float *in = make_ramp(3), *buf = malloc(3 * N * sizeof(float));
	memcpy(buf, in, 3 * N * sizeof(float));
	fits f = { 0 };
	f.type = DATA_FLOAT;
	f.rx = f.naxes[0] = N;
	f.ry = f.naxes[1] = 1;
	f.naxes[2] = 3;
	f.fdata = buf;
	for (int c = 0; c < 3; c++)
		f.fpdata[c] = buf + c * N;
	cr_assert_eq(asinhlut(&f, beta, offset, TRUE, CLIP), 0);
	for (int i = 0; i < N; i++) {
		float p[3];
		for (int c = 0; c < 3; c++)
			p[c] = fmaxf(0.f, (in[c * N + i] - offset) / (1.f - offset));
		const float x = 0.2126f * p[0] + 0.7152f * p[1] + 0.0722f * p[2];
		const float k = x == 0.f ? 0.f : asinhf(beta * x) / (x * asinhf(beta));
		for (int c = 0; c < 3; c++)
			cr_assert_float_eq(buf[c * N + i], fminf(1.f, p[c] * k), 2e-6f);
	}

	/* RGBBLEND: the same where nothing is clipped, otherwise a mix of the
	 * stretches of the luminance and of the channels that reaches 1 */
	int blended = 0;
	memcpy(buf, in, 3 * N * sizeof(float));
	cr_assert_eq(asinhlut(&f, beta, offset, TRUE, RGBBLEND), 0);
	for (int i = 0; i < N; i++) {
		float p[3], sf[3], tf[3], sfmax = 0.f, tfmax = 0.f, outmax = 0.f;
		for (int c = 0; c < 3; c++)
			p[c] = fmaxf(0.f, (in[c * N + i] - offset) / (1.f - offset));
		const float x = 0.2126f * p[0] + 0.7152f * p[1] + 0.0722f * p[2];
		const float k = x == 0.f ? 0.f : asinhf(beta * x) / (x * asinhf(beta));
		for (int c = 0; c < 3; c++) {
			sf[c] = p[c] * k;
			tf[c] = asinhf(beta * p[c]) / asinhf(beta);
			sfmax = fmaxf(sfmax, sf[c]);
			tfmax = fmaxf(tfmax, tf[c]);
			outmax = fmaxf(outmax, buf[c * N + i]);
		}
		const float mix = sfmax > 1.f ? (1.f - tfmax) / (sfmax - tfmax) : 1.f;
		for (int c = 0; c < 3; c++)
			cr_assert_float_eq(buf[c * N + i], mix * sf[c] + (1.f - mix) * tf[c], 4e-6f);
		if (sfmax > 1.f) {
			cr_assert_float_eq(outmax, 1.f, 1e-6f);
			blended++;
		}
	}
	cr_assert_gt(blended, N / 20);
	free(in);
	free(buf);
}
