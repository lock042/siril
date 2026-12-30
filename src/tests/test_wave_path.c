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
 * test_wave_path - the files of the wavelet planes, with names of any length.
 *
 * Expected: what was written under a name is read under this name, with ".wave"
 * added if it is missing, and the sum of the planes is the image (a trous
 * algorithm).  Two names are two files, wherever they differ.
 */

#include <math.h>
#include <string.h>

#include <criterion/criterion.h>
#include <glib.h>
#include <glib/gstdio.h>

#include "algos/Def_Wavelet.h"
#include "core/siril.h"

cominfo com;
fits *gfit;

#define W 80
#define H 64
#define PLANES 4

static gchar *top;

/* A name that is cut leaves its file somewhere in the folder. */
static void remove_all(const char *folder) {
	GDir *d = g_dir_open(folder, 0, NULL);
	for (const char *n; d && (n = g_dir_read_name(d));) {
		gchar *f = g_build_filename(folder, n, NULL);
		if (g_file_test(f, G_FILE_TEST_IS_DIR))
			remove_all(f);
		else
			g_remove(f);
		g_free(f);
	}
	if (d)
		g_dir_close(d);
	g_rmdir(folder);
}

static void init(void) {
	com.headless = TRUE;
	com.max_thread = 1;
	top = g_dir_make_tmp("wXXXXXX", NULL);
	cr_assert_not_null(top);
}

static void fini(void) {
	remove_all(top);
	g_free(top);
}

TestSuite(wave_path, .init = init, .fini = fini, .timeout = 10);

static void image(float *a, float level) {
	for (int i = 0; i < W * H; i++)
		a[i] = level + .1f * sinf(i * .37f) + .05f * cosf(i * .011f);
}

/* The largest difference between @a and the image in the file, or -1. */
static float compare(char *name, const float *a) {
	float coef[7] = { 1.f, 1.f, 1.f, 1.f, 1.f, 1.f, 1.f }, max = 0.f;
	float *b = g_new0(float, W * H);
	if (wavelet_reconstruct_file_float(name, coef, NULL, b, 1))
		max = -1.f;
	for (int i = 0; i < W * H && max >= 0.f; i++)
		max = MAX(max, fabsf(a[i] - b[i]));
	g_free(b);
	return max;
}

/* A folder so that the name of a file with @rest characters in it has @length. */
static gchar *folder(int length, int rest) {
	int n = length - (int) strlen(top) - 2 - rest;
	if (n < 1)
		return NULL;
	gchar *x = g_strnfill(n, 'x'), *d = g_build_filename(top, x, NULL);
	g_free(x);
	cr_assert_eq(g_mkdir(d, 0700), 0);
	return d;
}

static void one_length(int length, const char *file, const char *real) {
	gchar *d = folder(length, strlen(file));
	if (!d)
		return;
	gchar *name = g_build_filename(d, file, NULL), *on_disk = g_build_filename(d, real, NULL);
	cr_assert_eq((int) strlen(name), length);
	float *a = g_new(float, W * H);
	image(a, .4f);
	cr_expect_eq(wavelet_transform_file_float(a, H, W, name, TO_PAVE_BSPLINE, PLANES, 0, 1), 0,
			"%d characters: not written", length);
	cr_expect(g_file_test(on_disk, G_FILE_TEST_EXISTS), "%d characters: no file of this name", length);
	int nl = 0, nc = 0, planes = 0;
	cr_expect_eq(wave_io_read_header(name, &nl, &nc, &planes), 0, "%d characters: header not read", length);
	cr_expect(nl == H && nc == W && planes == PLANES, "%d characters: header %d %d %d", length, nl, nc, planes);
	float diff = compare(name, a);
	cr_expect(diff >= 0.f && diff < 1e-5f, "%d characters: difference %g (-1: not read)", length, diff);
	remove_all(d);
	g_free(a);
	g_free(name);
	g_free(on_disk);
	g_free(d);
}

Test(wave_path, short_names) {
	one_length(40, "r_rawdata.wave", "r_rawdata.wave");
	one_length(78, "r_rawdata.wave", "r_rawdata.wave");
}

Test(wave_path, names_of_80_characters_and_more) {
	for (int n = 79; n < 100; n++)
		one_length(n, "r_rawdata.wave", "r_rawdata.wave");
}

Test(wave_path, long_names) {
	one_length(150, "r_rawdata.wave", "r_rawdata.wave");
	one_length(250, "r_rawdata.wave", "r_rawdata.wave");
}

Test(wave_path, extension_added) {
	one_length(50, "planes", "planes.wave");
}

Test(wave_path, extension_added_to_a_long_name) {
	for (int n = 70; n < 90; n++)
		one_length(n, "planes", "planes.wave");
	one_length(200, "planes", "planes.wave");
}

/* The three channels of an image: their names differ late. */
Test(wave_path, long_names_are_different_files) {
	const char *files[] = { "r_rawdata.wave", "g_rawdata.wave", "b_rawdata.wave" };
	for (int length = 80; length < 130; length += 7) {
		gchar *d = folder(length, 14), *name[3];
		float *a[3];
		for (int c = 0; c < 3; c++) {
			name[c] = g_build_filename(d, files[c], NULL);
			a[c] = g_new(float, W * H);
			image(a[c], .2f * (c + 1));
			cr_expect_eq(wavelet_transform_file_float(a[c], H, W, name[c], TO_PAVE_BSPLINE, PLANES, 0, 1), 0,
					"%d characters: channel %d not written", length, c);
		}
		for (int c = 0; c < 3; c++) {
			float diff = compare(name[c], a[c]);
			cr_expect(diff >= 0.f && diff < 1e-5f, "%d characters, channel %d: difference %g (-1: not read)", length, c, diff);
			g_free(name[c]);
			g_free(a[c]);
		}
		remove_all(d);
		g_free(d);
	}
}
