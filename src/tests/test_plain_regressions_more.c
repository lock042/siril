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
 * test_plain_regressions_more — written after the fixes that
 * test_plain_regressions judges, for what they touch besides: how a line with
 * quotes is split into words, the profile that a fits has while it is read, and
 * CIE L*a*b* of a colour layer in a document with a grey profile.
 */

#include <string.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "algos/demosaicing.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/icc_profile.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static gchar *dir, *old_dir;

static void setup(void) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.headless = TRUE;
	com.max_thread = 2;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	initialize_profiles_and_transforms();
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-more-XXXXXX", NULL);
	cr_assert(dir);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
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

TestSuite(plain_regressions_more, .init = setup, .fini = teardown, .timeout = 60);

/* ---- words ---------------------------------------------------------------- */

static void words_are(const char *line, int n, const char **want) {
	char buf[256];
	int nb = 0;
	g_strlcpy(buf, line, sizeof buf);
	parse_line(buf, strlen(buf), &nb);
	cr_assert_eq(nb, n, "%s: %d words instead of %d", line, nb, n);
	for (int i = 0; i < n; i++)
		cr_assert_str_eq(word[i], want[i], "%s: word %d is <%s> instead of <%s>", line, i, word[i], want[i]);
}
#define WORDS(line, ...) do { const char *w[] = { __VA_ARGS__ }; words_are(line, G_N_ELEMENTS(w), w); } while (0)

Test(plain_regressions_more, words_of_a_line) {
	WORDS("a -n=\"two words\" b", "a", "-n=\"two words\"", "b");
	WORDS("a -n='two words' b\n", "a", "-n='two words'", "b");
	WORDS("a -n=\"it's two\" b", "a", "-n=\"it's two\"", "b");
	WORDS("a -n=\"=64*\"$OFFSET b", "a", "-n=\"=64*\"$OFFSET", "b");
	WORDS("a -n=\"\" b", "a", "-n=\"\"", "b");
	WORDS("a -n=\"=\" b", "a", "-n=\"=\"", "b");
	WORDS("a k=\"b c\";l=\"d e\" f", "a", "k=\"b c\";l=\"d e\"", "f");
	/* quotes around the whole word are removed */
	WORDS("a \"-n=two words\" 'b c'", "a", "-n=two words", "b c");
	WORDS("a \"-n=\" b", "a", "-n=", "b");
	/* and those elsewhere are ordinary characters */
	WORDS("a it's b'c d", "a", "it's", "b'c", "d");
}

/* ---- the profile of a fits that is read ----------------------------------- */

static gpointer has_profile(gpointer fit) {
	return GINT_TO_POINTER(fit_get_icc_profile(fit) != NULL || icc_fit_is_load_target(fit));
}

Test(plain_regressions_more, own_profile) {
	fits *f = flis_test_make_mono_fits(8, 8, .5f), *other = flis_test_make_mono_fits(8, 8, .5f);
	struct icc_own_profile own;
	cr_assert_not(icc_profile_attach_from_load(f, gray_linear()));
	icc_own_profile_begin(&own, f);
	cr_assert_null(fit_get_icc_profile(f));
	cr_assert(icc_profile_attach_from_load(f, gray_linear()));
	cr_assert(fit_get_icc_profile(f) && fit_get_color_managed(f));
	cr_assert_null(fit_get_icc_profile(other));
	cr_assert_null(current_icc_profile(), "it went to the current image");
	cr_assert_not(GPOINTER_TO_INT(g_thread_join(g_thread_new("other", has_profile, f))), "another thread sees it");
	icc_own_profile_end(&own);
	cr_assert_null(fit_get_icc_profile(f));
	cr_assert_not(fit_get_color_managed(f));
	clearfits(f); free(f);
	clearfits(other); free(other);
}

static void debayer_removes_the_profile_of(fits *f) {
	for (int i = 0; i < 32 * 32; i++)	/* a constant image is refused */
		f->fdata[i] = i / 1024.f;
	cr_assert(icc_profile_attach_from_load(f, gray_linear()));
	cr_assert_not_null(fit_get_icc_profile(f));
	cr_assert_eq(debayer(f, BAYER_BILINEAR, BAYER_FILTER_RGGB), 0);
	cr_assert_eq(f->naxes[2], 3);
	cr_assert_null(fit_get_icc_profile(f), "an image with three channels has a grey profile");
	cr_assert_not(fit_get_color_managed(f));
}

Test(plain_regressions_more, own_profile_is_removed_by_debayering) {
	fits *f = flis_test_make_mono_fits(32, 32, .5f);
	struct icc_own_profile own;
	icc_own_profile_begin(&own, f);
	debayer_removes_the_profile_of(f);
	icc_own_profile_end(&own);
	clearfits(f); free(f);
}

Test(plain_regressions_more, pending_profile_is_removed_by_debayering) {
	fits *f = flis_test_make_mono_fits(32, 32, .5f);
	icc_profile_set_pending_fit(f);
	debayer_removes_the_profile_of(f);
	icc_profile_set_pending_fit(NULL);
	clearfits(f); free(f);
}

/* ---- split -lab of a colour layer above a grey image with a profile ------- */

static void do_command(const char *line) {
	int r = processcommand(line, TRUE);
	cr_assert_eq(r, 0, "\"%s\" failed with %d", line, r);
}

static void write_image(const char *name, int nb) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, 20, 10, nb, DATA_FLOAT), 0);
	for (int c = 0; c < nb; c++)
		for (int i = 0; i < 200; i++)
			f->fpdata[c][i] = .2f + .2f * c + .002f * i;
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f); free(f);
}

Test(plain_regressions_more, lab_of_a_colour_layer_with_a_grey_profile) {
	write_image("grey.fit", 1);
	write_image("rgb.fit", 3);
	do_command("set32bits");
	do_command("load rgb.fit");
	do_command("split l1 a1 b1 -lab");	/* no profile: taken as sRGB */
	do_command("load grey.fit");
	do_command("icc_assign sRGB");
	do_command("flis_addlayer rgb.fit -name=\"a colour\"");
	do_command("flis_active_layer \"a colour\"");
	do_command("split l2 a2 b2 -lab");
	const char *names[3][2] = { { "l1.fit", "l2.fit" }, { "a1.fit", "a2.fit" }, { "b1.fit", "b2.fit" } };
	for (int k = 0; k < 3; k++) {
		fits a = { 0 }, b = { 0 };
		cr_assert_eq(readfits(names[k][0], &a, NULL, FALSE), 0);
		cr_assert_eq(readfits(names[k][1], &b, NULL, FALSE), 0);
		for (int i = 0; i < 200; i++)
			cr_assert_float_eq(a.fdata[i], b.fdata[i], 1e-4, "%s, pixel %d: %g instead of %g", names[k][1], i, b.fdata[i], a.fdata[i]);
		clearfits(&a);
		clearfits(&b);
	}
}
