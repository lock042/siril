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
 * test_icc_in_file — the target profile of a colour conversion in the history.
 *
 * Decided by the maintainer: "ICC profiles are small and have traditionally
 * been saved in a FITS": a conversion step holds the profile itself, not a
 * path, for a profile of up to 1 MiB, also when it was chosen as a file.  Then
 * no path is in the FLIS, and the step can be computed again after the file of
 * the profile is gone or the folder was moved.  A larger one is a reference,
 * by its name only when it lies beside the FLIS, as decided for the other
 * files of steps (test_operand_paths).  Built-in profiles stay names.
 *
 * What is judged is the history, the saved file and what an edit gives.  The
 * dialog: _audit/fix/acceptance/batch12, part icc.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include <lcms2.h>
#include "tests/command_session.h"
#include "tests/session_state.h"

#define MIB (1024 * 1024)

/* Not sRGB; at least @size bytes, by a text that no conversion reads */
static gint64 write_profile(const char *name, size_t size) {
	cmsCIExyY white = { 0.3457, 0.3585, 1. };
	cmsCIExyYTRIPLE colours = { { 0.70, 0.29, 1. }, { 0.20, 0.72, 1. }, { 0.14, 0.05, 1. } };
	cmsToneCurve *g = cmsBuildGamma(NULL, 1.8), *curves[3] = { g, g, g };
	cmsHPROFILE p = cmsCreateRGBProfile(&white, &colours, curves);
	if (size) {
		char *text = g_malloc(size);
		memset(text, 'x', size - 1);
		text[size - 1] = '\0';
		cmsMLU *m = cmsMLUalloc(NULL, 1);
		cmsMLUsetASCII(m, cmsNoLanguage, cmsNoCountry, text);
		cr_assert(cmsWriteTag(p, cmsSigCharTargetTag, m), "setup: the text");
		cmsMLUfree(m);
		g_free(text);
	}
	g_unlink(name);
	cr_assert(cmsSaveProfileToFile(p, name));
	cmsCloseProfile(p);
	cmsFreeToneCurve(g);
	GStatBuf st;
	cr_assert_eq(g_stat(name, &st), 0);
	return st.st_size;
}

static void setup(void) {
	session_begin(TRUE);
	initialize_profiles_and_transforms();
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	cr_assert_eq(g_mkdir("profiles", 0700) | g_mkdir("moved", 0700), 0);
}
static void teardown(void) {
	const char *files[] = { "profiles/paper.icc", "moved/doc.fit", "moved/paper.icc" };
	for (int i = 0; i < G_N_ELEMENTS(files); i++)
		g_unlink(files[i]);
	g_rmdir("profiles");
	g_rmdir("moved");
	session_end();
}
TestSuite(icc_in_file, .init = setup, .fini = teardown, .timeout = 60);

/* The parameters of the conversion */
static gchar *conversion(void) {
	gchar *p = NULL;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		if (strstr(r->op_id, "icc"))
			p = g_strdup(r->params ? r->params : "");
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert_not_null(p, "setup: no conversion in the history");
	return p;
}

static gboolean file_has(const char *file, const char *text, gsize *size) {
	gchar *data;
	gsize n;
	cr_assert(g_file_get_contents(file, &data, &n, NULL), "setup: %s is not saved", file);
	const gboolean has = memmem(data, n, text, strlen(text)) != NULL;
	if (size)
		*size = n;
	g_free(data);
	return has;
}

static void convert(const char *profile, const char *factor) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	DO("load a.fit");
	DO("icc_assign srgb");
	DO("fmul %s", factor);
	DO("icc_convert_to %s", profile);
}

static void expect_edit(const float *want, size_t n, const char *when) {
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.6", step_of("arith.fmul", 0, 1));
	const int r = do_and_wait(line);
	g_free(line);
	cr_expect_eq(r, CMD_OK, "%s: an edit before the conversion is refused: %.300s", when, said->str);
	size_t m;
	float *now = pixels_now(&m);
	cr_assert_eq(n, m);
	const double d = largest_difference(now, want, n);
	cr_expect_lt(d, 1e-5, "%s: after an edit the image is wrong by %.4f", when, d);
	g_free(now);
}

static float *wanted(const char *profile, size_t *n) {
	convert(profile, "0.6");
	float *want = pixels_now(n);
	convert("srgblinear", "0.6");
	size_t m;
	float *other = pixels_now(&m);
	cr_assert_gt(largest_difference(want, other, m), 1e-3, "setup: the profile makes no difference");
	g_free(other);
	return want;
}

/* A profile of a file, of about @size bytes: saved, then the file is gone */
static void chosen_as_a_file(size_t size, gboolean quoted_full_path) {
	const gint64 bytes = write_profile("profiles/paper.icc", size);
	cr_assert_leq(bytes, MIB, "setup: too large");
	gchar *arg = quoted_full_path ? g_strdup_printf("\"%s/profiles/paper.icc\"", session_dir) : g_strdup("profiles/paper.icc");
	size_t n;
	float *want = wanted(arg, &n);
	convert(arg, "0.9");
	gchar *p = conversion();
	cr_expect(!strstr(p, "paper.icc"), "the step names the file: %.200s", p);
	g_free(p);
	DO("save moved/doc -flis");
	cr_expect(!file_has("moved/doc.fit", "paper.icc", NULL), "the name of the profile is in the FLIS");
	cr_expect(!file_has("moved/doc.fit", session_dir, NULL), "the folder is in the FLIS");
	g_unlink("profiles/paper.icc");
	expect_edit(want, n, "the file of the profile is gone");
	DO("close");
	DO("load moved/doc.fit");
	expect_edit(want, n, "saved and opened, the file of the profile is gone");
	g_free(want);
	g_free(arg);
}
Test(icc_in_file, small_profile) { chosen_as_a_file(0, FALSE); }
Test(icc_in_file, small_profile_with_full_path) { chosen_as_a_file(0, TRUE); }
Test(icc_in_file, profile_of_100_kilobytes) { chosen_as_a_file(100 * 1024, TRUE); }
Test(icc_in_file, profile_just_below_1_mebibyte) { chosen_as_a_file(MIB - 8192, TRUE); }

/* The file of the profile gets other content: the step has the old one */
Test(icc_in_file, small_profile_is_replaced) {
	write_profile("profiles/paper.icc", 0);
	size_t n;
	float *want = wanted("profiles/paper.icc", &n);
	convert("profiles/paper.icc", "0.9");
	cr_assert(g_file_set_contents("profiles/paper.icc", "something else", -1, NULL));
	expect_edit(want, n, "the file of the profile has other content");
	g_free(want);
}

/* On layers the conversion is one step of all; its record is not judged except
 * that no path is saved */
Test(icc_in_file, control_small_profile_layers) {
	write_profile("profiles/paper.icc", 0);
	DO("load a.fit");
	DO("icc_assign srgb");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	DO("icc_convert_to \"%s/profiles/paper.icc\"", session_dir);
	DO("save moved/doc -flis");
	cr_expect(!file_has("moved/doc.fit", "paper.icc", NULL), "the name of the profile is in the FLIS");
	cr_expect(!file_has("moved/doc.fit", session_dir, NULL), "the folder is in the FLIS");
}

/* The table of the history has one width for all rows of a column: a large
 * profile must not be paid for by each of the other steps */
Test(icc_in_file, large_value_does_not_widen_every_row) {
	const gint64 bytes = write_profile("profiles/paper.icc", MIB - 8192);
	gsize without, with;
	for (int large = 0; large < 2; large++) {
		convert(large ? "profiles/paper.icc" : "srgblinear", "0.9");
		for (int i = 0; i < 30; i++)
			DO("fmul 1.01");
		DO("save moved/doc -flis");
		file_has("moved/doc.fit", "FLIS_HIST", large ? &with : &without);
	}
	/* base64 takes 4/3; the profile is also the one of the image, once more */
	cr_expect_lt((gint64)(with - without), 4 * bytes, "the file has grown by %" G_GSIZE_FORMAT " bytes for a profile of %" G_GINT64_FORMAT, with - without, bytes);
	DO("close");
	DO("load moved/doc.fit");
	cr_expect(step_of("arith.fmul", 0, 31) > 0);
	gchar *p = conversion();
	cr_expect(*p, "the conversion has lost its parameters");
	cr_expect_gt(strlen(p), (size_t)bytes, "the conversion does not hold the profile");
	g_free(p);
}

/* ---- above 1 MiB: a reference -------------------------------------------- */

Test(icc_in_file, large_profile_beside_the_file_by_name) {
	const gint64 bytes = write_profile("moved/paper.icc", MIB + 8192);
	cr_assert_gt(bytes, MIB);
	gchar *arg = g_strdup_printf("\"%s/moved/paper.icc\"", session_dir);
	size_t n;
	float *want = wanted(arg, &n);
	convert(arg, "0.9");
	DO("save moved/doc -flis");
	cr_expect(file_has("moved/doc.fit", "paper.icc", NULL), "the reference has no name of the file");
	cr_expect(!file_has("moved/doc.fit", session_dir, NULL), "the folder is in the FLIS");
	DO("close");
	/* the folder is moved */
	cr_assert_eq(g_rename("moved", "elsewhere"), 0);
	const int r = do_command("load elsewhere/doc.fit");
	cr_expect_eq(r, CMD_OK);
	expect_edit(want, n, "large profile beside the file, folder moved");
	cr_assert_eq(g_rename("elsewhere", "moved"), 0);
	g_free(want);
	g_free(arg);
}

Test(icc_in_file, control_large_profile_elsewhere) {
	write_profile("profiles/paper.icc", MIB + 8192);
	gchar *arg = g_strdup_printf("\"%s/profiles/paper.icc\"", session_dir);
	size_t n;
	float *want = wanted(arg, &n);
	convert(arg, "0.9");
	gchar *p = conversion();
	cr_expect_lt(strlen(p), 65536, "the step holds a profile of more than 1 MiB");
	cr_expect(strstr(p, "paper.icc"), "the step does not name the file: %.200s", p);
	g_free(p);
	DO("save moved/doc -flis");
	DO("close");
	DO("load moved/doc.fit");
	expect_edit(want, n, "large profile elsewhere");
	g_free(want);
	g_free(arg);
	/* without the file: refused, and named */
	g_unlink("profiles/paper.icc");
	DO("load moved/doc.fit");
	gchar *before = everything(), *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.6", step_of("arith.fmul", 0, 1));
	do_and_wait(line);
	cr_expect(strstr(said->str, "paper.icc"), "the missing file is not named: %.300s", said->str);
	gchar *after = everything();
	cr_expect(!strcmp(before, after), "an edit without the file of the profile changed something");
	g_free(before);
	g_free(after);
	g_free(line);
}

/* ---- built-in ------------------------------------------------------------ */

Test(icc_in_file, control_built_in_stays_a_name) {
	const char *names[] = { "srgblinear", "rec2020", "rec2020linear" };
	for (int i = 0; i < G_N_ELEMENTS(names); i++) {
		gchar *want = g_strdup_printf("builtin:%s", names[i]);
		convert(names[i], "0.9");
		gchar *p = conversion();
		cr_expect(strstr(p, want), "%s: %.200s", names[i], p);
		g_free(p);
		g_free(want);
	}
}
