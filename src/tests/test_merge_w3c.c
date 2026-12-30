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
 */

/*
 * test_merge_w3c — what the user gets from layers with the modes Hue,
 * Saturation, Color and Luminosity: merged down, flattened, exported, and when a
 * step before the merge is changed in the history.  Always the W3C modes, which
 * FLIS.rst names and the screen shows (w3c_blend.h).  The compositor itself is
 * in test_flis_compose, the screen in test_flis_gpu_compose_cache.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/proto.h"
#include "tests/command_session.h"
#include "tests/w3c_blend.h"

#define N (40 * 30)
#define OPACITY 0.7

static const flis_blend_mode_t modes[] = { FLIS_BLEND_HUE, FLIS_BLEND_SATURATION, FLIS_BLEND_COLOR, FLIS_BLEND_LUMINOSITY };
static const char *names[] = { "HUE", "SATURATION", "COLOR", "LUMINOSITY" };

/* far from grey, no channel at 0 */
static float value(int image, int c, int i) {
	const guint32 v = (guint32)(i * 7919 + image * 104729 + 1) * 2654435761u;
	const int k = (c + (v >> 29)) % 3;
	return 0.05f + 0.3f * k + 0.25f * ((v >> (4 + 5 * k)) & 255) / 255.f;
}

static void setup(void) {
	session_begin(TRUE);
	for (int k = 0; k < 2; k++) {
		fits *f = flis_test_make_rgb_fits(40, 30, 0.f, 0.f, 0.f);
		for (int c = 0; c < 3; c++)
			for (int i = 0; i < N; i++)
				f->fpdata[c][i] = value(k, c, i);
		cr_assert_eq(savefits(k ? "top.fit" : "base.fit", f), 0);
		clearfits(f);
		free(f);
	}
}
TestSuite(merge_w3c, .init = setup, .fini = session_end, .timeout = 60);

/* the document: the upper layer multiplied with @factor, then @mode */
static void layers(int m, const char *factor) {
	gchar *blend = g_strdup_printf("flis_setblend B %s", names[m]), *opacity = g_strdup_printf("flis_setopacity B %g", OPACITY), *mul = g_strdup_printf("fmul %s", factor);
	DO("load base.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer top.fit -name=B");
	DO("flis_active_layer B");
	DO(mul);
	DO(blend);
	DO(opacity);
	g_free(blend); g_free(opacity); g_free(mul);
}

static void expect_pixels(const float *got, int m, float factor, const char *what) {
	double max = 0.;
	for (int i = 0; i < N; i++) {
		float s[3], d[3], o[3];
		for (int c = 0; c < 3; c++) {
			s[c] = value(1, c, i) * factor;
			d[c] = value(0, c, i);
		}
		w3c_blend(modes[m], OPACITY, s, d, o);
		for (int c = 0; c < 3; c++)
			max = fmax(max, fabs(o[c] - got[c * N + i]));
	}
	cr_expect_leq(max, 2e-4, "%s, %s: up to %.3g away from the W3C mode", names[m], what, max);
}

static void expect_gfit(int m, float factor, const char *what) {
	size_t n;
	float *p = pixels_now(&n);
	cr_assert_eq(n, 3 * N);
	expect_pixels(p, m, factor, what);
	g_free(p);
}

static void merge_down(void) {
	cr_assert_eq(flis_merge_down_layer(com.uniq->layers->next->data), 0);
	cr_assert_eq(flis_layer_count(), 1);
}

Test(merge_w3c, merged_down) {
	for (int m = 0; m < 4; m++) {
		layers(m, "0.9");
		merge_down();
		expect_gfit(m, 0.9f, "merged down");
	}
}

Test(merge_w3c, flattened) {
	for (int m = 0; m < 4; m++) {
		layers(m, "0.9");
		DO("flis_flatten");
		expect_gfit(m, 0.9f, "flattened");
	}
}

Test(merge_w3c, exported) {
	for (int m = 0; m < 4; m++) {
		layers(m, "0.9");
		DO("save out -fits");
		fits f = { 0 };
		cr_assert_eq(readfits("out.fit", &f, NULL, TRUE), 0);
		cr_assert_eq(f.naxes[2], 3);
		expect_pixels(f.fdata, m, 0.9f, "exported");
		clearfits(&f);
	}
}

/* The step of the upper layer is changed after the merge and changed back */
static void changed_later(gboolean flatten) {
	for (int m = 0; m < 4; m++) {
		size_t n;
		layers(m, "0.9");
		if (flatten)
			DO("flis_flatten");
		else merge_down();
		float *first = pixels_now(&n);
		const gint64 id = step_id("arith.fmul");
		gchar *change = g_strdup_printf("flis_amend %ld coeff=0.6", (long)id), *back = g_strdup_printf("flis_amend %ld coeff=0.9", (long)id);
		DO(change);
		expect_gfit(m, 0.6f, "after a change in the history");
		DO(back);
		float *again = pixels_now(&n);
		cr_expect(!memcmp(first, again, n * sizeof(float)), "%s: the history does not give the pixels of the merge, up to %.3g away", names[m], largest_difference(first, again, n));
		g_free(first); g_free(again); g_free(change); g_free(back);
	}
}
Test(merge_w3c, merge_in_the_history) { changed_later(FALSE); }
Test(merge_w3c, flatten_in_the_history) { changed_later(TRUE); }

/* Controls: the same way with a mode that does not change, and the replay alone */
Test(merge_w3c, control_multiply) {
	size_t n;
	DO("load base.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer top.fit -name=B");
	DO("flis_setblend B MULTIPLY");
	merge_down();
	float *p = pixels_now(&n);
	double max = 0.;
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < N; i++)
			max = fmax(max, fabs(p[c * N + i] - value(0, c, i) * value(1, c, i)));
	cr_expect_leq(max, 1e-5);
	g_free(p);
}

Test(merge_w3c, control_the_history_repeats_a_merge) {
	for (int m = 0; m < 4; m++) {
		size_t n;
		layers(m, "0.9");
		merge_down();
		float *first = pixels_now(&n);
		gchar *change = g_strdup_printf("flis_amend %ld coeff=0.6", (long)step_id("arith.fmul"));
		gchar *back = g_strdup_printf("flis_amend %ld coeff=0.9", (long)step_id("arith.fmul"));
		DO(change);
		DO(back);
		float *again = pixels_now(&n);
		cr_expect(!memcmp(first, again, n * sizeof(float)), "%s", names[m]);
		g_free(first); g_free(again); g_free(change); g_free(back);
	}
}
