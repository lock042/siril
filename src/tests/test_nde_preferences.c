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
 * test_nde_preferences — a change of the history does not carry the settings
 * of today into the steps of yesterday.
 *
 * Source of this expectation: NDE.rst: a recorded step stores "what is needed
 * to run it again"; an edited history gives the image that the same list of
 * steps gives.  A setting that decides what a step does to the image is a part
 * of that step, like its parameters.  So each case records a history with
 * certain settings, changes the settings, edits an earlier step, and expects
 * the image that the edited list gives on the original file with the settings
 * that were valid when the steps were made.  The expected image is made by the
 * ordinary commands, never by a replay.
 *
 * The control of each case is the same edit with unchanged settings.  Each
 * case first makes sure that the setting matters for the step at all.
 */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/nde/nde_history.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 160
#define H 120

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

/* stars on a slope, with a pixel size of 3.76 */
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
	f->keywords.pixel_size_x = f->keywords.pixel_size_y = 3.76;
	f->pixelkey = TRUE;
	f->keywords.binning_x = f->keywords.binning_y = 1;
	/* the replay takes over the keywords only of an image that has some */
	g_strlcpy(f->keywords.instrume, "camera", FLEN_VALUE);
	g_strlcpy(f->keywords.row_order, "BOTTOM-UP", FLEN_VALUE);
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* A colour profile whose white is not the one of the reference space: only the
 * absolute intent shows it.  Of the class "output", because lcms ignores the
 * white of the simple monitor profiles. */
static void write_profile(const char *name) {
	cmsCIExyY d50 = { 0.3457, 0.3585, 1.0 };
	cmsCIExyYTRIPLE prim = { { 0.64, 0.33, 1 }, { 0.30, 0.60, 1 }, { 0.15, 0.06, 1 } };
	cmsToneCurve *g = cmsBuildGamma(NULL, 1.8), *trc[3] = { g, g, g };
	cmsHPROFILE p = cmsCreateRGBProfile(&d50, &prim, trc);
	cmsCIEXYZ paper = { 0.80, 0.85, 0.60 };
	cmsSetProfileVersion(p, 2.4);
	cmsSetDeviceClass(p, cmsSigOutputClass);
	cr_assert(cmsWriteTag(p, cmsSigMediaWhitePointTag, &paper));
	cr_assert(cmsSaveProfileToFile(p, name));
	cmsCloseProfile(p);
	cmsFreeToneCurve(g);
}

static void setup(void) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.headless = FALSE;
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

TestSuite(nde_prefs, .init = setup, .fini = teardown, .timeout = 90);

/* ---- what is compared --------------------------------------------------- */

typedef struct {
	size_t n;
	data_type type;
	float *px;
	double size;
	unsigned int bin;
} result;

static result look(void) {
	result r = { gfit->rx * gfit->ry * gfit->naxes[2], gfit->type, NULL, gfit->keywords.pixel_size_x, gfit->keywords.binning_x };
	r.px = g_new(float, r.n);
	for (size_t i = 0; i < r.n; i++)
		r.px[i] = gfit->type == DATA_FLOAT ? gfit->fdata[i] : gfit->data[i] / 65535.f;
	return r;
}

static gchar *difference(result a, result b, double tol) {
	if (a.n != b.n || a.type != b.type)
		return g_strdup_printf("%zu values of %d bits, expected %zu of %d", a.n, a.type == DATA_FLOAT ? 32 : 16, b.n, b.type == DATA_FLOAT ? 32 : 16);
	if (a.bin != b.bin || fabs(a.size - b.size) > 1e-3)
		return g_strdup_printf("binning %u and pixels of %.2f um, expected %u and %.2f um", a.bin, a.size, b.bin, b.size);
	double max = 0.;
	for (size_t i = 0; i < a.n; i++) {
		double d = fabs((double)a.px[i] - b.px[i]);
		if (!(d <= max))
			max = d;
	}
	return max <= tol ? NULL : g_strdup_printf("the pixels differ by up to %.3g", max);
}

static void run_steps(const char *const *steps, const char *image, gboolean layered) {
	gchar *load = g_strdup_printf("load %s", image);
	cr_assert_eq(processcommand(load, TRUE), CMD_OK);
	g_free(load);
	if (layered)
		cr_assert_eq(processcommand("flis_promote -name=A", TRUE), CMD_OK);
	for (; *steps; steps++)
		cr_assert_eq(processcommand(*steps, TRUE), CMD_OK, "setup: \"%s\" failed: %s", *steps, said->str);
}

static gint64 step_id(const char *op, int rank) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (!strcmp(r->op_id, op) && --rank == 0)
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: the history has no %s", op);
	return id;
}

typedef void (*settings)(void);
typedef struct {
	const char *image;
	const char *const *steps;
	const char *edit;		/* with %ld for the step */
	const char *op;
	int rank;
	const char *const *want;	/* the steps that the edited history means */
	settings before, after;
	double tol;
} pref_case;
#define LIST(...) (const char *const[]) { __VA_ARGS__, NULL }

/* Documents @from to @to: a plain and a layered image, and the layered one after it went through a file */
static void run_case(const pref_case *c, gboolean change, int from, int to) {
	GString *report = g_string_new(NULL);
	static const char *const doc[] = { "plain", "layered", "layered, history from a file" };
	for (int d = from; d <= to; d++) {
		c->before();
		run_steps(c->want, c->image, d > 0);
		result want = look();
		if (c->after != c->before) {
			c->after();
			run_steps(c->want, c->image, d > 0);
			gchar *same = difference(look(), want, c->tol);
			cr_assert(same, "setup: the setting does not change what the steps do");
			c->before();
		}
		run_steps(c->steps, c->image, d > 0);
		result first = look();
		gchar *e = difference(first, want, c->tol);
		cr_assert(e, "setup: the edit would not change the image");
		if (d == 2) {
			cr_assert_eq(processcommand("save doc.fit -flis", TRUE), CMD_OK);
			cr_assert_eq(processcommand("load doc.fit", TRUE), CMD_OK);
		}
		if (change)
			c->after();
		gchar *line = g_strdup_printf(c->edit, (long)step_id(c->op, c->rank));
		g_string_truncate(said, 0);
		int r = processcommand(line, TRUE);
		waiting_for_thread();
		if (r != CMD_OK)
			g_string_append_printf(report, "\n  %s: \"%s\" was refused: %s", doc[d], line, said->str);
		else if ((e = difference(look(), want, c->tol)))
			g_string_append_printf(report, "\n  %s: %s", doc[d], e);
		g_free(line);
	}
	cr_assert_eq(report->len, 0, "wrong after the edit:%s", report->str);
}

/* reopened_: with unchanged settings, but the history comes from a file.  A
 * fault of its own: the first state in the file does not know the pixel size,
 * the binning then starts with "-999".  reopened_changed_: both together. */
#define CASE(name, ...) \
	Test(nde_prefs, name) { const pref_case c = { __VA_ARGS__ }; run_case(&c, TRUE, 0, 1); } \
	Test(nde_prefs, control_##name) { const pref_case c = { __VA_ARGS__ }; run_case(&c, FALSE, 0, 1); } \
	Test(nde_prefs, reopened_##name) { const pref_case c = { __VA_ARGS__ }; run_case(&c, FALSE, 2, 2); } \
	Test(nde_prefs, reopened_changed_##name) { const pref_case c = { __VA_ARGS__ }; run_case(&c, TRUE, 2, 2); }

/* ---- binning: "the pixel size in the header is the one without binning" -- */

static void unbinned(void) { com.pref.binning_update = TRUE; }
static void real_size(void) { com.pref.binning_update = FALSE; }

CASE(binning_real_size_earlier_step, "mono.fit", LIST("fmul 0.9", "binxy 2"), "flis_amend %ld coeff=0.6", "arith.fmul", 1,
	LIST("fmul 0.6", "binxy 2"), real_size, unbinned, 1e-6)
CASE(binning_unbinned_earlier_step, "mono.fit", LIST("fmul 0.9", "binxy 2"), "flis_amend %ld coeff=0.6", "arith.fmul", 1,
	LIST("fmul 0.6", "binxy 2"), unbinned, real_size, 1e-6)
CASE(binning_real_size_other_binning_deleted, "mono.fit", LIST("binxy 2", "fmul 0.9", "binxy 2"), "flis_hist_delete %ld", "geometry.binning", 2,
	LIST("binxy 2", "fmul 0.9"), real_size, unbinned, 1e-6)
CASE(binning_unbinned_other_binning_deleted, "mono.fit", LIST("binxy 2", "fmul 0.9", "binxy 2"), "flis_hist_delete %ld", "geometry.binning", 2,
	LIST("binxy 2", "fmul 0.9"), unbinned, real_size, 1e-6)
CASE(binning_real_size_other_factor, "mono.fit", LIST("binxy 2"), "flis_amend %ld factor=4;mean=1", "geometry.binning", 1,
	LIST("binxy 4"), real_size, unbinned, 1e-6)
CASE(binning_unbinned_other_factor, "mono.fit", LIST("binxy 2"), "flis_amend %ld factor=4;mean=1", "geometry.binning", 1,
	LIST("binxy 4"), unbinned, real_size, 1e-6)

/* ---- images of 16 bits only --------------------------------------------- */

static void bits16(void) { com.pref.force_16bit = TRUE; }
static void bits32(void) { com.pref.force_16bit = FALSE; }
#define PSF "makepsf manual -gaussian -fwhm=2.5"

CASE(synthstar_32_then_16, "mono.fit", LIST("mirrory", "synthstar", "mirrorx"), "flis_hist_delete %ld", "geometry.mirrory", 1,
	LIST("synthstar", "mirrorx"), bits32, bits16, 1e-5)
CASE(synthstar_16_then_32, "mono.fit", LIST("synthstar", "mirrorx", "mirrory"), "flis_hist_delete %ld", "geometry.mirrory", 1,
	LIST("synthstar", "mirrorx"), bits16, bits32, 1e-5)
CASE(deconvolution_32_then_16, "mono.fit", LIST("fmul 0.9", PSF, "rl -iters=3", "mirrorx"), "flis_amend %ld coeff=0.6", "arith.fmul", 1,
	LIST("fmul 0.6", PSF, "rl -iters=3", "mirrorx"), bits32, bits16, 1e-5)
CASE(deconvolution_16_then_32, "mono.fit", LIST("mirrory", PSF, "rl -iters=3", "mirrorx"), "flis_hist_delete %ld", "geometry.mirrory", 1,
	LIST(PSF, "rl -iters=3", "mirrorx"), bits16, bits32, 2e-5)

/* ---- the rendering intent of a colour conversion ------------------------ */

/* The intent is what the user chose for this conversion: with the command, or
 * else with the setting of that moment.  The other intents of the settings
 * belong to the display.  Only a plain image can convert as a step that is
 * computed again; for layers this is a step that cannot be replayed. */
static void intents(cmsUInt32Number i) {
	com.pref.icc.export_intent = i;
	com.pref.icc.processing_intent = i;
	com.pref.icc.rendering_intent = i;
}
static void relative(void) { intents(INTENT_RELATIVE_COLORIMETRIC); }
static void absolute(void) { intents(INTENT_ABSOLUTE_COLORIMETRIC); }

static result convert(double factor, const char *line) {
	gchar *f = g_strdup_printf("fmul %g", factor);
	run_steps(LIST("icc_assign srgb", f, line), "rgb.fit", FALSE);
	g_free(f);
	return look();
}

static void icc_case(const char *line, settings before, settings after) {
	write_profile("paper.icc");
	initialize_profiles_and_transforms();
	before();
	result want = convert(0.6, line), first = convert(0.9, line);
	cr_assert(difference(want, first, 1e-5), "setup: no difference");
	after();
	gchar *amend = g_strdup_printf("flis_amend %ld coeff=0.6", (long)step_id("arith.fmul", 1));
	int r = processcommand(amend, TRUE);
	waiting_for_thread();
	cr_assert_eq(r, CMD_OK, "refused: %s", said->str);
	gchar *e = difference(look(), want, 1e-5);
	cr_assert_null(e, "%s", e);
}

Test(nde_prefs, icc_intent_of_the_settings_relative_then_absolute) { icc_case("icc_convert_to paper.icc", relative, absolute); }
Test(nde_prefs, icc_intent_of_the_settings_absolute_then_relative) { icc_case("icc_convert_to paper.icc", absolute, relative); }
Test(nde_prefs, icc_intent_of_the_command_relative) { icc_case("icc_convert_to paper.icc relative", relative, absolute); }
Test(nde_prefs, icc_intent_of_the_command_absolute) { icc_case("icc_convert_to paper.icc absolute", absolute, relative); }
Test(nde_prefs, control_icc_relative) { icc_case("icc_convert_to paper.icc", relative, relative); }
Test(nde_prefs, control_icc_absolute) { icc_case("icc_convert_to paper.icc absolute", absolute, absolute); }

/* The help of icc_convert_to: "A second argument may be provided to specify the
 * color transform intent": it decides, not the setting. */
Test(nde_prefs, icc_intent_of_the_command_is_used) {
	write_profile("paper.icc");
	initialize_profiles_and_transforms();
	absolute();
	result want = convert(0.9, "icc_convert_to paper.icc");
	relative();
	result other = convert(0.9, "icc_convert_to paper.icc");
	cr_assert(difference(want, other, 1e-5), "setup: the setting does not matter");
	gchar *e = difference(convert(0.9, "icc_convert_to paper.icc absolute"), want, 1e-5);
	cr_assert_null(e, "with \"absolute\" as argument: %s", e);
}
