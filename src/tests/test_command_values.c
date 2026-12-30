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
 * test_command_values — a value that a command cannot use is refused, or the
 * command ends in time with an image of numbers.
 *
 * Source of this expectation: the purpose of a command.  No picture can be
 * blurred by "nan" pixels, and the user must not lose the open image with the
 * program for a slip of the keyboard.  Accepted: an error and the image as it
 * was, or success, finite pixels, and for a blur nothing darker or brighter
 * than the image had.  Every value is a test of its own: a crash or a hang
 * fails only itself.  All these faults are older than the edit history.
 */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 100
#define H 70

static gchar *dir, *old_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	g_string_append(said, msg);
}

static double noise(guint32 *s) {
	*s = *s * 1664525u + 1013904223u;
	return (*s >> 8) / 16777216.0 - 0.5;
}

/* stars on a slope */
static void write_image(const char *name, int nb) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, DATA_FLOAT), 0);
	guint32 s = 7;
	for (int c = 0; c < nb; c++) {
		guint32 p = 12345;
		for (int i = 0; i < W * H; i++)
			f->fpdata[c][i] = 0.08 + 0.03 * c + 0.05 * (i % W) / W + 0.004 * noise(&s);
		for (int k = 0; k < 40; k++) {
			double x = 12 + (W - 24) * (noise(&p) + 0.5), y = 12 + (H - 24) * (noise(&p) + 0.5), a = 0.1 + 0.5 * (noise(&p) + 0.5);
			for (int v = MAX(0, y - 9); v < MIN(H, y + 10); v++)
				for (int u = MAX(0, x - 9); u < MIN(W, x + 10); u++)
					f->fpdata[c][v * W + u] += a * exp(-((u - x) * (u - x) + (v - y) * (v - y)) / 4.);
		}
		for (int i = 0; i < W * H; i++)
			f->fpdata[c][i] = CLAMP(f->fpdata[c][i], 0.001f, 0.95f);
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static void setup(void) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.headless = TRUE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 256;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-prefs-XXXXXX", NULL);
	cr_assert(dir);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
	write_image("mono.fit", 1);
	write_image("rgb.fit", 3);
}

static void teardown(void) {
	processing_system_shutdown();
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d)))
		g_unlink(name);
	if (d)
		g_dir_close(d);
	cr_assert_eq(g_chdir(old_dir), 0);
	g_rmdir(dir);
}

TestSuite(command_values, .init = setup, .fini = teardown, .timeout = 20);

static void try_value(const char *image, const char *line, gboolean must_work) {
	gchar *load = g_strdup_printf("load %s", image);
	cr_assert_eq(processcommand(load, TRUE), CMD_OK);
	g_free(load);
	gsize n = gfit->rx * gfit->ry * gfit->naxes[2];
	float *was = g_memdup2(gfit->fdata, n * sizeof(float)), lo = 1.f, hi = 0.f;
	for (gsize i = 0; i < n; i++) {
		lo = MIN(lo, was[i]);
		hi = MAX(hi, was[i]);
	}
	g_string_truncate(said, 0);
	int r = processcommand(line, TRUE);
	gpointer t = waiting_for_thread();
	cr_assert_eq(gfit->type, DATA_FLOAT);
	cr_assert_eq(gfit->rx * gfit->ry * gfit->naxes[2], n);
	gboolean same = !memcmp(was, gfit->fdata, n * sizeof(float));
	if (r != CMD_OK || t) {
		cr_assert(!must_work, "%s: %s", line, said->str);
		cr_assert(same, "\"%s\" was refused, but the image changed", line);
		return;
	}
	gsize bad = 0, out = 0;
	for (gsize i = 0; i < n; i++) {
		bad += !isfinite(gfit->fdata[i]);
		out += gfit->fdata[i] < lo - 1e-4 || gfit->fdata[i] > hi + 1e-4;
	}
	cr_assert_eq(bad, 0, "\"%s\" succeeded, and %zu of %zu pixels are not a number", line, bad, n);
	cr_assert(!g_str_has_prefix(line, "gauss") || !out, "\"%s\": %zu pixels are outside the range of the image", line, out);
	cr_assert(!must_work || !same, "\"%s\" did nothing", line);
	g_free(was);
}

Test(command_values, gauss_colour_1) { try_value("rgb.fit", "gauss nan", FALSE); }
Test(command_values, gauss_colour_2) { try_value("rgb.fit", "gauss inf", FALSE); }
Test(command_values, gauss_colour_3) { try_value("rgb.fit", "gauss 1e9", FALSE); }
Test(command_values, gauss_colour_4) { try_value("rgb.fit", "gauss 1e300", FALSE); }
Test(command_values, gauss_colour_5) { try_value("rgb.fit", "gauss 1e5", FALSE); }
Test(command_values, gauss_mono_1) { try_value("mono.fit", "gauss nan", FALSE); }
Test(command_values, gauss_mono_2) { try_value("mono.fit", "gauss inf", FALSE); }
Test(command_values, gauss_mono_3) { try_value("mono.fit", "gauss 1e9", FALSE); }
Test(command_values, gauss_mono_4) { try_value("mono.fit", "gauss 1e300", FALSE); }
Test(command_values, gauss_mono_5) { try_value("mono.fit", "gauss 1e5", FALSE); }
Test(command_values, unsharp_colour_1) { try_value("rgb.fit", "unsharp nan 1", FALSE); }
Test(command_values, unsharp_colour_2) { try_value("rgb.fit", "unsharp inf 1", FALSE); }
Test(command_values, unsharp_colour_3) { try_value("rgb.fit", "unsharp 1e9 1", FALSE); }
Test(command_values, unsharp_colour_4) { try_value("rgb.fit", "unsharp 1e5 1", FALSE); }
Test(command_values, unsharp_mono_1) { try_value("mono.fit", "unsharp nan 1", FALSE); }
Test(command_values, unsharp_mono_2) { try_value("mono.fit", "unsharp 1e9 1", FALSE); }
Test(command_values, unsharp_mono_3) { try_value("mono.fit", "unsharp 1e5 1", FALSE); }
Test(command_values, denoise_sos_1) { try_value("mono.fit", "denoise -sos=1e9", FALSE); }
Test(command_values, denoise_sos_2) { try_value("mono.fit", "denoise -sos=-1", FALSE); }
Test(command_values, wavelet_layers_1) { try_value("mono.fit", "wavelet 0 1", FALSE); }
Test(command_values, profile_width_1) { try_value("mono.fit", "profile -from=5,5 -to=50,30 -width=nan -filename=o.dat", FALSE); }
Test(command_values, profile_width_2) { try_value("mono.fit", "profile -from=5,5 -to=50,30 -width=inf -filename=o.dat", FALSE); }
Test(command_values, profile_width_3) { try_value("mono.fit", "profile -from=5,5 -to=50,30 -width=1e9 -filename=o.dat", FALSE); }
Test(command_values, profile_width_4) { try_value("mono.fit", "profile -from=5,5 -to=50,30 -width=1e-300 -filename=o.dat", FALSE); }
Test(command_values, profile_width_5) { try_value("mono.fit", "profile -from=5,5 -to=50,30 -width=0 -filename=o.dat", FALSE); }
Test(command_values, not_a_number_1) { try_value("mono.fit", "fmul nan", FALSE); }
Test(command_values, not_a_number_2) { try_value("mono.fit", "fmul inf", FALSE); }
Test(command_values, not_a_number_3) { try_value("mono.fit", "fdiv mono.fit nan", FALSE); }
Test(command_values, not_a_number_4) { try_value("mono.fit", "mtf 0 nan 1", FALSE); }
Test(command_values, not_a_number_5) { try_value("mono.fit", "invmtf 0 nan 1", FALSE); }
Test(command_values, not_a_number_6) { try_value("mono.fit", "ght -D=1 -SP=nan", FALSE); }
Test(command_values, not_a_number_7) { try_value("mono.fit", "modasinh -D=1 -SP=nan", FALSE); }
Test(command_values, not_a_number_8) { try_value("mono.fit", "autoghs -2 nan", FALSE); }
Test(command_values, not_a_number_9) { try_value("mono.fit", "autostretch nan", FALSE); }
Test(command_values, not_a_number_10) { try_value("mono.fit", "atrous 3 1 nan 1 1", FALSE); }
Test(command_values, not_a_number_11) { try_value("mono.fit", "denoise -mod=nan", FALSE); }
Test(command_values, not_a_number_12) { try_value("mono.fit", "epf -si=nan", FALSE); }
Test(command_values, not_a_number_13) { try_value("mono.fit", "fixbanding nan 1", FALSE); }
Test(command_values, not_a_number_14) { try_value("mono.fit", "fmedian 3 nan", FALSE); }
Test(command_values, not_a_number_15) { try_value("mono.fit", "rgradient 30 20 nan 1", FALSE); }
Test(command_values, not_a_number_16) { try_value("mono.fit", "unsharp 2 inf", FALSE); }
Test(command_values, ordinary_1) { try_value("mono.fit", "autostretch 0", FALSE); }
Test(command_values, ordinary_2) { try_value("mono.fit", "autoghs -2 -1", FALSE); }

/* controls: ordinary values work and do something */
Test(command_values, control_1) { try_value("rgb.fit", "gauss 2", TRUE); }
Test(command_values, control_2) { try_value("mono.fit", "gauss 40", TRUE); }
Test(command_values, control_3) { try_value("rgb.fit", "unsharp 2 1", TRUE); }
Test(command_values, control_4) { try_value("mono.fit", "denoise -sos=2", TRUE); }
Test(command_values, control_5) { try_value("mono.fit", "fmul 0.5", TRUE); }
Test(command_values, control_6) { try_value("mono.fit", "autostretch", TRUE); }
Test(command_values, control_7) { try_value("mono.fit", "autoghs -2 5", TRUE); }
Test(command_values, control_8) { try_value("mono.fit", "mtf 0 0.3 1", TRUE); }
