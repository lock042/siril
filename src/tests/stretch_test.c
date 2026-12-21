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
	cr_assert(isfinite(fast_logf(0.f)) && isfinite(fast_logf(-1.f)) && isfinite(fast_logf(1e-44f)));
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

/* fast_logf() and fast_powf() need normal arguments: check that the stretches
 * never give them anything smaller, whatever the pixel values, over the whole
 * range of D (up to e^10 - 1). The inverse stretch with B = 0, whose arguments
 * can be far smaller, works in logarithms instead. */
Test(stretch, ght_log_arguments_are_normal) {
	const float Bs[] = { -5.f, -1.5f, -1.f, -0.5f, 0.5f, 1.f, 5.f, 15.f }, lnDs[] = { 0.01f, 0.5f, 3.f, 6.f, 8.f, 10.f };
	const float LPs[] = { 0.f, 0.05f, 0.3f }, SPs[] = { 0.f, 0.001f, 0.2f, 0.5f, 0.99f, 1.f }, HPs[] = { 0.8f, 1.f };
	for (int type = STRETCH_PAYNE_NORMAL; type <= STRETCH_PAYNE_INVERSE; type++)
	for (int b = 0; b < 8; b++) for (int d = 0; d < 6; d++)
	for (int l = 0; l < 3; l++) for (int s = 0; s < 6; s++) for (int h = 0; h < 2; h++) {
		const float B = Bs[b], D = expm1f(lnDs[d]), LP = LPs[l], SP = SPs[s], HP = HPs[h];
		if (LP > SP || SP > HP || (type == STRETCH_PAYNE_INVERSE && B == -1.f))
			continue;	/* the last one uses exp */
		ght_compute_params c = { 0 };
		GHTsetup(&c, B, D, LP, SP, HP, type);
		const float T1 = type ? c.LPT : LP, T2 = type ? c.SPT : SP, T3 = type ? c.HPT : HP;
		for (int i = 0; i <= 10000; i++) {
			const float x = i / 10000.f;
			if (x < T1 || x >= T3)
				continue;
			const float arg = x < T2 ? c.c2 + c.d2 * x : c.c3 + c.d3 * x;
			cr_assert(arg >= FLT_MIN, "type %d B %g D %g LP %g SP %g HP %g x %g: %g",
			          type, B, D, LP, SP, HP, x, arg);
		}
	}
}

/* The inverse stretch undoes the stretch with the same parameters, within
 * the precision of floats, over the whole range of D. Where the stretch is
 * nearly flat, x can't be found from the stretched value: there it must only
 * give the same stretched value back. Black and white stay as they are. */
Test(stretch, ght_inverse_undoes_stretch) {
	com.max_thread = 1;
	enum { M = 2001 };
	float *x = malloc(M * sizeof(float)), *y = malloc(M * sizeof(float)), *z = malloc(M * sizeof(float));
	for (int i = 0; i < M; i++)
		x[i] = (float) i / (M - 1);
	const float Bs[] = { -5.f, -1.f, -0.5f, 0.f, 0.5f, 1.f, 5.f, 15.f }, lnDs[] = { 0.5f, 3.f, 6.f, 9.f, 10.f };
	const float LPs[] = { 0.f, 0.02f, 0.2f }, SPs[] = { 0.f, 0.1f, 0.5f, 0.99f, 1.f }, HPs[] = { 0.7f, 1.f };
	for (int b = 0; b < 8; b++) for (int d = 0; d < 5; d++)
	for (int l = 0; l < 3; l++) for (int s = 0; s < 5; s++) for (int h = 0; h < 2; h++) {
		ght_params p = { .B = Bs[b], .D = expm1f(lnDs[d]), .LP = LPs[l], .SP = SPs[s], .HP = HPs[h],
			.stretchtype = STRETCH_PAYNE_NORMAL, .do_red = TRUE, .do_green = TRUE, .do_blue = TRUE,
			.payne_colourstretchmodel = COL_INDEP };
		if (p.LP > p.SP || p.SP > p.HP)
			continue;
		ght_params q = p;
		q.stretchtype = STRETCH_PAYNE_INVERSE;
		ght_compute_params cp = { 0 }, cq = { 0 };
		GHTsetup(&cp, p.B, p.D, p.LP, p.SP, p.HP, p.stretchtype);
		GHTsetup(&cq, q.B, q.D, q.LP, q.SP, q.HP, q.stretchtype);
		apply_linked_ght_to_fbuf_indep(x, y, M, 1, &p, FALSE);
		apply_linked_ght_to_fbuf_indep(y, z, M, 1, &q, FALSE);
		for (int i = 0; i < M; i++) {
			const float slope = (i + 1 < M ? y[i + 1] - y[i] : y[i] - y[i - 1]) * (M - 1);
			const float again = GHTp(z[i], &p, &cp);
			const float scalar = GHTp(fminf(1.f, y[i]), &q, &cq);
			cr_assert(isfinite(z[i]) && z[i] >= 0.f && z[i] <= 1.f, "B %g D %g LP %g SP %g HP %g: x %g -> %g",
			          p.B, p.D, p.LP, p.SP, p.HP, x[i], z[i]);
			cr_assert(fabsf(z[i] - x[i]) <= 1e-5f + 3e-7f / fmaxf(slope, 1e-30f) ||
			          fabsf(again - y[i]) <= 4e-7f * y[i] + 5e-7f * slope + 1e-12f,
			          "B %g D %g LP %g SP %g HP %g: x %.8g -> %.8g -> %.8g", p.B, p.D, p.LP, p.SP, p.HP, x[i], y[i], z[i]);
			cr_assert(fabsf(scalar - z[i]) <= 2e-6f + 2e-6f * z[i] + 3e-7f / fmaxf(slope, 1e-30f),
			          "B %g D %g LP %g SP %g HP %g: inverse of %.8g: %.8g, scalar %.8g", p.B, p.D, p.LP, p.SP, p.HP, y[i], z[i], scalar);
		}
		float ends[2] = { 0.f, 1.f }, ends_out[2], ends_back[2];
		apply_linked_ght_to_fbuf_indep(ends, ends_out, 2, 1, &p, FALSE);
		apply_linked_ght_to_fbuf_indep(ends, ends_back, 2, 1, &q, FALSE);
		cr_assert(ends_out[0] == 0.f && ends_back[0] == 0.f, "B %g D %g LP %g SP %g HP %g: black gives %g and %g",
		          p.B, p.D, p.LP, p.SP, p.HP, ends_out[0], ends_back[0]);
		cr_assert(fabsf(ends_out[1] - 1.f) < 2e-6f && fabsf(ends_back[1] - 1.f) < 2e-6f, "B %g D %g LP %g SP %g HP %g: white gives %.8g and %.8g",
		          p.B, p.D, p.LP, p.SP, p.HP, ends_out[1], ends_back[1]);
	}
	free(x);
	free(y);
	free(z);
}

/* Blocks of values all below the start or all above the end of the stretched
 * part take a shortcut: check them. */
Test(stretch, ght_linear_parts) {
	com.max_thread = 1;
	float *in = malloc(3 * 1024 * sizeof(float)), *out = malloc(3 * 1024 * sizeof(float));
	for (int type = STRETCH_PAYNE_NORMAL; type <= STRETCH_INVASINH; type++) {
		ght_params p = { .B = 5.f, .D = 5.f, .LP = 0.1f, .SP = 0.2f, .HP = 0.7f, .stretchtype = type,
			.do_red = TRUE, .do_green = TRUE, .do_blue = TRUE, .payne_colourstretchmodel = COL_INDEP };
		ght_compute_params c = { 0 };
		GHTsetup(&c, p.B, p.D, p.LP, p.SP, p.HP, p.stretchtype);
		const gboolean inverse = type == STRETCH_PAYNE_INVERSE || type == STRETCH_INVASINH;
		const float T1 = inverse ? c.LPT : p.LP, T3 = inverse ? c.HPT : p.HP;
		for (int i = 0; i < 1024; i++) {
			in[i] = T1 * i / 1024.f;		/* all below */
			in[1024 + i] = T3 + (1.f - T3) * i / 1023.f;	/* all above */
			in[2048 + i] = (float) i / 1023.f;	/* all */
		}
		apply_linked_ght_to_fbuf_indep(in, out, 1024, 3, &p, FALSE);
		for (int i = 0; i < 3 * 1024; i++) {
			const float ref = GHTp(in[i], &p, &c);
			cr_assert(fabsf(out[i] - ref) < 2e-6f + 2e-6f * fabsf(ref),
			          "type %d: f(%g) = %.8g, expected %.8g", type, in[i], out[i], ref);
		}
	}
	free(in);
	free(out);
}

/* With a channel left alone, it must not limit the stretch of the others, and
 * black must stay black. */
Test(stretch, ght_luminance_ignores_channels_left_alone) {
	com.max_thread = 1;
	float *in = make_ramp(3), *out = malloc(3 * N * sizeof(float));
	/* black in the selected channels, white in the other one */
	in[0] = in[2 * N] = 0.f;
	in[N] = 1.f;
	for (int mode = CLIP; mode <= RESCALEGLOBAL; mode++) {
		ght_params p = { .B = 5.f, .D = 5.f, .SP = 0.1f, .HP = 1.f, .stretchtype = STRETCH_PAYNE_NORMAL,
			.do_red = TRUE, .do_green = FALSE, .do_blue = TRUE,
			.payne_colourstretchmodel = COL_EVENLUM, .clip_mode = mode };
		ght_compute_params c = { 0 };
		GHTsetup(&c, p.B, p.D, p.LP, p.SP, p.HP, p.stretchtype);
		fits fi = { 0 }, fo = { 0 };
		fi.type = fo.type = DATA_FLOAT;
		fi.rx = fo.rx = fi.naxes[0] = fo.naxes[0] = N;
		fi.ry = fo.ry = fi.naxes[1] = fo.naxes[1] = 1;
		fi.naxes[2] = fo.naxes[2] = 3;
		fi.fdata = in;
		fo.fdata = out;
		apply_linked_ght_to_fits(&fi, &fo, &p, FALSE);
		float outmax = 0.f;
		for (int i = 0; i < N; i++) {
			const float lum = 0.5f * in[i] + 0.5f * in[2 * N + i];
			const float k = lum > 0.f ? GHTp(lum, &p, &c) / lum : 0.f;
			cr_assert_eq(out[N + i], in[N + i]);
			outmax = fmaxf(outmax, fmaxf(out[i], out[2 * N + i]));
			if (mode == RESCALEGLOBAL)
				continue;
			const float m = fmaxf(in[i] * k, in[2 * N + i] * k);
			const float scale = mode == RESCALE && m > 1.f ? 1.f / m : 1.f;
			for (int ch = 0; ch < 3; ch += 2) {
				const float ref = mode == RGBBLEND && m > 1.f ? out[ch * N + i] : fminf(1.f, in[ch * N + i] * k * scale);
				cr_assert(fabsf(out[ch * N + i] - ref) < 4e-6f, "mode %d: %.8g, expected %.8g", mode, out[ch * N + i], ref);
			}
		}
		cr_assert_eq(out[0], 0.f, "mode %d", mode);
		cr_assert_eq(out[2 * N], 0.f, "mode %d", mode);
		cr_assert(outmax > 0.999f && outmax < 1.000001f, "mode %d: largest value %g", mode, outmax);

		/* the same in 16 bits */
		WORD *win = malloc(3 * N * sizeof(WORD)), *wout = malloc(3 * N * sizeof(WORD));
		for (int i = 0; i < 3 * N; i++)
			win[i] = (WORD) (in[i] * USHRT_MAX_SINGLE + 0.5f);
		fi.type = fo.type = DATA_USHORT;
		fi.data = win;
		fo.data = wout;
		for (int ch = 0; ch < 3; ch++) {
			fi.pdata[ch] = win + ch * N;
			fo.pdata[ch] = wout + ch * N;
		}
		apply_linked_ght_to_fits(&fi, &fo, &p, FALSE);
		WORD wmax = 0;
		for (int i = 0; i < N; i++) {
			cr_assert_eq(wout[N + i], win[N + i]);
			wmax = max(wmax, max(wout[i], wout[2 * N + i]));
		}
		cr_assert_eq(wout[0], 0, "mode %d", mode);
		cr_assert_eq(wout[2 * N], 0, "mode %d", mode);
		cr_assert(wmax >= 65500, "mode %d: largest value %d", mode, wmax);
		free(win);
		free(wout);
	}
	free(in);
	free(out);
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
	 * stretches of the luminance and of the channels that reaches 1. The
	 * first two blocks are dark, to check the blocks that have no clipping. */
	int blended = 0;
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < 2048; i++)
			in[c * N + i] = offset + 0.01f * in[c * N + i];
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
