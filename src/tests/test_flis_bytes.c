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
 * test_flis_bytes — an 8-bit image keeps its brightness when it becomes a layer.
 *
 * Source of the expectations: a plain 8-bit image is shown, saved and exported
 * with 255 as white, so a pixel v is v / 255 of white, and a layer that is not
 * seen (opacity 0) or that covers half of it does not change what v means.
 * The control cases have the same picture in 16 bits, v * 257, and in 32.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define W 48
#define H 36
#define N (W * H)

static float want[3 * N];

/* The same picture in a file of @bitpix, and grey.fit, all of it 0.5 */
static void write_files(int bitpix) {
	long naxes[3] = { W, H, 3 };
	int status = 0;
	fitsfile *f;
	BYTE *b = g_malloc(3 * N);
	WORD *w = g_new(WORD, 3 * N);
	float *grey = g_new(float, 3 * N);
	for (int i = 0; i < 3 * N; i++) {
		b[i] = 40 + (i * 7) % 200;
		w[i] = b[i] * 257;
		want[i] = b[i] / 255.f;
		grey[i] = 0.5f;
	}
	fits_create_file(&f, "picture.fit", &status);
	fits_create_img(f, bitpix, 3, naxes, &status);
	fits_write_img(f, bitpix == BYTE_IMG ? TBYTE : bitpix == USHORT_IMG ? TUSHORT : TFLOAT, 1, 3 * N,
			bitpix == BYTE_IMG ? (void *)b : bitpix == USHORT_IMG ? (void *)w : (void *)want, &status);
	fits_close_file(f, &status);
	fits_create_file(&f, "grey.fit", &status);
	fits_create_img(f, FLOAT_IMG, 3, naxes, &status);
	fits_write_img(f, TFLOAT, 1, 3 * N, grey, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the files could not be written");
	g_free(b);
	g_free(w);
	g_free(grey);
}

static void setup(void) { session_begin(TRUE); }
TestSuite(flis_bytes, .init = setup, .fini = session_end, .timeout = 60);

/* The document, made into one image, is @part of the picture plus @plus */
static void expect_picture(float part, float plus) {
	DO("flis_flatten");
	size_t n;
	float *p = pixels_now(&n);
	cr_assert_eq(n, 3 * N);
	double worst = 0.;
	for (size_t i = 0; i < n; i++)
		worst = MAX(worst, fabs(p[i] - (part * want[i] + plus)));
	cr_expect_leq(worst, 3e-5, "the picture is wrong by up to %.4f of white (a pixel is %.4f, not %.4f)",
			worst, p[0], part * want[0] + plus);
	g_free(p);
}

static void opened(int bitpix, gboolean force_16bit, const char *opacity, float part, float plus) {
	com.pref.force_16bit = force_16bit;
	write_files(bitpix);
	DO("load picture.fit");
	DO("flis_addlayer grey.fit -name=G");
	gchar *line = g_strdup_printf("flis_setopacity G %s", opacity);
	DO(line);
	g_free(line);
	expect_picture(part, plus);
}

Test(flis_bytes, opened_below_a_hidden_layer_with_16_bits_forced) { opened(BYTE_IMG, TRUE, "0", 1.f, 0.f); }
Test(flis_bytes, opened_below_a_half_opaque_layer) { opened(BYTE_IMG, FALSE, "0.5", .5f, .25f); }

static void added(int bitpix, gboolean force_16bit) {
	com.pref.force_16bit = force_16bit;
	write_files(bitpix);
	DO("load grey.fit");
	DO("flis_addlayer picture.fit -name=P");
	DO("flis_setopacity P 0.5");
	expect_picture(.5f, .25f);
}

Test(flis_bytes, added_with_16_bits_forced) { added(BYTE_IMG, TRUE); }

/* The history of an image of 8 bits that became a layer of 16 */
static void expect_layer(gboolean mirrored, const char *when) {
	cr_assert_eq(gfit->type, DATA_USHORT, "%s", when);
	int bad = 0;
	for (int i = 0; i < 3 * N; i++) {
		const int in = i % N, from = mirrored ? i - in + (H - 1 - in / W) * W + in % W : i;
		bad += gfit->data[i] != 257 * (40 + (from * 7) % 200);
	}
	cr_expect_eq(bad, 0, "%s: %d of %d values are wrong", when, bad, 3 * N);
}

Test(flis_bytes, history_edited_saved_and_opened) {
	com.pref.force_16bit = TRUE;
	write_files(BYTE_IMG);
	DO("load picture.fit");
	DO("mirrorx");
	DO("mirrory");
	DO("flis_promote");
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_id("geometry.mirrory"));
	DO(line);
	expect_layer(TRUE, "the second step deleted");
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	expect_layer(TRUE, "opened");
	g_free(line);
	line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_id("geometry.mirrorx"));
	DO(line);
	expect_layer(FALSE, "all steps deleted");
	g_free(line);
}
