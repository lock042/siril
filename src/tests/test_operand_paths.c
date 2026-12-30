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
 * test_operand_paths — where the history of a saved FLIS says that the file of
 * a step is (image arithmetic, guide image, list of bad pixels, mask from a
 * file).
 *
 * Decided by the maintainer: a file that lies in the folder of the FLIS is saved
 * with its name only, so that a file which is passed on does not tell the names
 * of folders and the whole folder can be moved; a file elsewhere keeps its full
 * path.  The step finds its file in both cases, also after "save as" into another
 * folder, and in files written before with full paths.  Without the file the
 * edit is refused and names it (NDE.rst, Serializer conventions, 1).
 *
 * What is judged is the saved table FLIS_HIST and what an edit gives.  How the
 * step is kept in memory is free.  In particular before the first save, when
 * nobody knows where the FLIS will be: then only the edit has to work.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/proto.h"
#include "tests/command_session.h"

#define W 60
#define H 40

static const char *ops[][2] = {
	{ "iadd op.fit", "arith.imoper" }, { "fdiv op.fit 0.5", "arith.fdiv" },
	{ "linear_match op.fit 0 0.92", "color.linear_match" }, { "epf -guided -d=5 -si=0.02 -guideimage=op.fit", "filters.epf" },
	{ "cosme list.lst", "filters.cosme" },
};
#define EACH_OP(i) for (int i = 0; i < G_N_ELEMENTS(ops); i++)
#define EACH_KIND(l) for (int l = 0; l < 2; l++)

static void image(const char *name, int seed) {
	fits *f = flis_test_make_rgb_fits(W, H, 0.f, 0.f, 0.f);
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < W * H; i++)
			f->fpdata[c][i] = 0.1f + 0.05f * seed + 0.002f * (i % W) + 0.02f * c + 0.03f * (((guint32)(i * 7919 + c + seed * 31) * 2654435761u) >> 24) / 255.f;
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* the folders: one (the document and its files), two, and one/sub */
static void setup(void) {
	session_begin(TRUE);
	cr_assert_eq(g_mkdir("one", 0700) | g_mkdir("two", 0700) | g_mkdir("one/sub", 0700), 0);
	image("one/a.fit", 0);
	image("one/b.fit", 1);
	image("one/op.fit", 2);
	image("two/other.fit", 3);
	image("one/sub/deep.fit", 3);
	cr_assert(g_file_set_contents("one/list.lst", "P 30 20 H\nP 40 30 C\n", -1, NULL));
}

static void remove_below(const char *dir) {
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d))) {
		gchar *p = g_build_filename(dir, name, NULL);
		if (g_file_test(p, G_FILE_TEST_IS_DIR))
			remove_below(p);
		g_remove(p);
		g_free(p);
	}
	if (d)
		g_dir_close(d);
}

static void teardown(void) {
	remove_below(session_dir);
	session_end();
}
TestSuite(operand_paths, .init = setup, .fini = teardown, .timeout = 120);

static void DOF(const char *format, ...) G_GNUC_PRINTF(1, 2);
static void DOF(const char *format, ...) {
	va_list a;
	va_start(a, format);
	gchar *line = g_strdup_vprintf(format, a);
	va_end(a);
	DO(line);
	g_free(line);
}
#define IN(folder) DOF("cd \"%s/%s\"", session_dir, folder)

static void start(gboolean layered) {
	DO("load a.fit");
	if (layered) {
		DO("flis_promote -name=A");
		DO("flis_addlayer b.fit -name=B");
		DO("flis_active_layer B");
	}
}

static void open_saved(const char *path, gboolean layered) {
	DOF("load \"%s/%s\"", session_dir, path);
	if (layered)
		DO("flis_active_layer B");
}

/* in folder one: the steps, saved as @save */
static void make(gboolean layered, const char *step, const char *save) {
	IN("one");
	start(layered);
	DO("fmul 0.9");
	DO(step);
	DOF("save \"%s\" -flis", save);
}

static float *from_scratch(gboolean layered, const char *step, size_t *n) {
	IN("one");
	start(layered);
	DO("fmul 0.6");
	DO(step);
	return pixels_now(n);
}

/* changes the step before the one with the file; the result must be the one from scratch */
static void expect_edit(const float *want, size_t n, const char *what, const char *step, gboolean layered) {
	gchar *line = g_strdup_printf("flis_amend %ld coeff=0.6", (long)step_id("arith.fmul"));
	int r = do_command(line);
	g_free(line);
	cr_expect_eq(r, CMD_OK, "%s, %s, %s: the edit is refused: %s", what, step, layered ? "layer" : "plain image", said->str);
	if (r != CMD_OK)
		return;
	size_t m;
	float *got = pixels_now(&m);
	cr_assert_eq(m, n);
	double d = largest_difference(got, want, n);
	cr_expect_leq(d, 2e-5, "%s, %s, %s: other pixels, up to %.3g", what, step, layered ? "layer" : "plain image", d);
	g_free(got);
}

/* ---- the saved table ------------------------------------------------------- */

/* The parameters of the last step @op in the file.  @replace: written instead. */
static gchar *saved_params(const char *path, const char *op, const char *replace) {
	fitsfile *f = NULL;
	int status = 0, cop, cpar, hdu = BINARY_TBL;
	long rows = 0, width = 0, row = 0;
	gchar *full = g_build_filename(session_dir, path, NULL), *out = NULL;
	fits_open_diskfile(&f, full, replace ? READWRITE : READONLY, &status);
	fits_movnam_hdu(f, hdu, "FLIS_HIST", 0, &status);
	fits_get_num_rows(f, &rows, &status);
	fits_get_colnum(f, CASEINSEN, "OP_ID", &cop, &status);
	fits_get_colnum(f, CASEINSEN, "PARAMS", &cpar, &status);
	fits_get_coltype(f, cpar, NULL, &width, NULL, &status);
	cr_assert_eq(status, 0, "setup: no history in %s", path);
	char name[200], *pname = name, *params = calloc(width + 1, 1);
	for (long i = 1; i <= rows; i++) {
		fits_read_col(f, TSTRING, cop, i, 1, 1, "", &pname, NULL, &status);
		if (!strcmp(name, op))
			row = i;
	}
	cr_assert(row, "setup: %s has no step %s", path, op);
	fits_read_col(f, TSTRING, cpar, row, 1, 1, "", &params, NULL, &status);
	out = g_strdup(params);
	if (replace) {
		char *p = (char *)replace;
		if ((long)strlen(replace) > width)
			fits_modify_vector_len(f, cpar, strlen(replace), &status);
		fits_write_col(f, TSTRING, cpar, row, 1, 1, &p, &status);
		fits_write_chksum(f, &status);
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %d with %s", status, path);
	free(params);
	g_free(full);
	return out;
}

static void expect_saved(const char *path, const char *op, const char *want, const char *what) {
	gchar *params = saved_params(path, op, NULL);
	GHashTable *kv = nde_kv_parse(params);
	const char *got = nde_kv_get_str(kv, "operand_path");
	cr_expect_str_eq(got ? got : "(nothing)", want, "%s, %s: the file of the step is '%s', expected '%s'", what, op, got ? got : "(nothing)", want);
	cr_expect(nde_kv_get_str(kv, "operand_sha256"), "%s: without the checksum", op);
	g_hash_table_unref(kv);
	g_free(params);
}

static gchar *absolute(const char *path) { return g_build_filename(session_dir, path, NULL); }

/* as files were written before: with the full path @was */
static void make_old(const char *path, const char *op, const char *was) {
	gchar *params = saved_params(path, op, NULL), *full = absolute(was);
	GString *kv = g_string_new(NULL);
	gchar **parts = g_strsplit(params, ";", -1);
	for (gchar **p = parts; *p; p++) {
		if (!**p)
			continue;
		if (g_str_has_prefix(*p, "operand_path="))
			nde_kv_add_str(kv, "operand_path", full);
		else g_string_append_printf(kv, "%s%s", kv->len ? ";" : "", *p);
	}
	g_free(saved_params(path, op, kv->str));
	expect_saved(path, op, full, "setup, old file");
	g_string_free(kv, TRUE);
	g_strfreev(parts);
	g_free(params);
	g_free(full);
}

static const char *file_of(int i) { return strstr(ops[i][0], "list.lst") ? "list.lst" : "op.fit"; }

/* ---- beside the FLIS: the name only ----------------------------------------- */

Test(operand_paths, a_file_beside_is_saved_with_its_name) {
	EACH_KIND(l) EACH_OP(i) {
		make(l, ops[i][0], "doc");
		expect_saved("one/doc.fit", ops[i][1], file_of(i), l ? "layer" : "plain image");
	}
}

Test(operand_paths, a_mask_file_beside_is_saved_with_its_name) {
	EACH_KIND(l) {
		make(l, "mask_from_lum -filename=op.fit", "doc");
		expect_saved("one/doc.fit", "mask.from_luminance", "op.fit", "mask");
		make(l, "mask_from_channel -channel=1 -filename=op.fit", "doc");
		expect_saved("one/doc.fit", "mask.from_channel", "op.fit", "mask");
	}
	IN("one");
	start(TRUE);
	DO("mask_from_lum -filename=op.fit -layermask=B");
	DO("save doc -flis");
	expect_saved("one/doc.fit", "mask.from_luminance", "op.fit", "layer mask");
}

/* However the names of the file and of the FLIS are given */
Test(operand_paths, saved_from_another_working_folder) {
	gchar *step = g_strdup_printf("iadd \"%s/one/op.fit\"", session_dir), *step2 = g_strdup("iadd one/op.fit");
	const char *steps[] = { step, step2 };
	for (int k = 0; k < 2; k++) {
		IN("");
		DO("load one/a.fit");
		DO("fmul 0.9");
		DO(steps[k]);
		DO("save one/doc -flis");
		expect_saved("one/doc.fit", "arith.imoper", "op.fit", steps[k]);
		DOF("save \"%s/one/doc2\" -flis", session_dir);
		expect_saved("one/doc2.fit", "arith.imoper", "op.fit", steps[k]);
	}
	g_free(step);
	g_free(step2);
}

/* ---- elsewhere: the full path ------------------------------------------------ */

Test(operand_paths, control_a_file_elsewhere_keeps_its_path) {
	EACH_KIND(l) {
		const char *steps[] = { "iadd ../two/other.fit", "iadd sub/deep.fit" }, *files[] = { "two/other.fit", "one/sub/deep.fit" };
		for (int k = 0; k < 2; k++) {
			size_t n;
			float *want = from_scratch(l, steps[k], &n);
			make(l, steps[k], "doc");
			gchar *full = absolute(files[k]);
			expect_saved("one/doc.fit", "arith.imoper", full, steps[k]);
			IN("two");
			open_saved("one/doc.fit", l);
			expect_edit(want, n, "file elsewhere", steps[k], l);
			g_free(full);
			g_free(want);
		}
	}
}

/* Another file of the same name lies beside the FLIS: it is not the one */
Test(operand_paths, control_another_file_of_the_same_name_is_beside) {
	image("two/op.fit", 5);
	EACH_KIND(l) {
		size_t n;
		float *want = from_scratch(l, "iadd ../two/op.fit", &n);
		make(l, "iadd ../two/op.fit", "doc");
		gchar *full = absolute("two/op.fit");
		expect_saved("one/doc.fit", "arith.imoper", full, "same name beside");
		IN("one");
		open_saved("one/doc.fit", l);
		expect_edit(want, n, "same name beside", "iadd", l);
		g_free(full);
		g_free(want);
	}
}

/* ---- the file is found again ------------------------------------------------- */

/* The whole folder is moved, then opened with another working folder; saved
 * there again it still holds the name only */
Test(operand_paths, control_the_folder_was_moved) {
	EACH_KIND(l) EACH_OP(i) {
		size_t n;
		float *want = from_scratch(l, ops[i][0], &n);
		make(l, ops[i][0], "doc");
		IN("two");
		cr_assert_eq(g_rename("../one", "../moved"), 0);
		open_saved("moved/doc.fit", l);
		expect_edit(want, n, "folder moved", ops[i][0], l);
		IN("two");
		cr_assert_eq(g_rename("../moved", "../one"), 0);
		g_free(want);
	}
}

Test(operand_paths, control_a_mask_after_the_folder_was_moved) {
	EACH_KIND(l) {
		size_t n, m;
		IN("one");
		start(l);
		DO("mask_from_lum -filename=op.fit");
		DO("mask_blur -r=5");
		DO("fmul 0.8 -mask");
		float *want = pixels_now(&n);
		start(l);
		DO("mask_from_lum -filename=op.fit");
		DO("mask_blur -r=2");
		DO("fmul 0.8 -mask");
		DO("save doc -flis");
		IN("two");
		cr_assert_eq(g_rename("../one", "../moved"), 0);
		open_saved("moved/doc.fit", l);
		DOF("flis_amend %ld radius=5", (long)step_id("mask.blur"));
		float *got = pixels_now(&m);
		cr_expect_leq(largest_difference(got, want, n), 2e-5);
		IN("two");
		cr_assert_eq(g_rename("../moved", "../one"), 0);
		g_free(want); g_free(got);
	}
}

Test(operand_paths, saved_again_after_the_folder_was_moved) {
	EACH_KIND(l) {
		make(l, "iadd op.fit", "doc");
		IN("two");
		cr_assert_eq(g_rename("../one", "../moved"), 0);
		open_saved("moved/doc.fit", l);
		DOF("save \"%s/moved/again\" -flis", session_dir);
		expect_saved("moved/again.fit", "arith.imoper", "op.fit", "saved again where it is now");
		IN("two");
		cr_assert_eq(g_rename("../moved", "../one"), 0);
	}
}

/* The same session goes on after the save, with another working folder */
Test(operand_paths, control_edit_after_the_save) {
	EACH_KIND(l) EACH_OP(i) {
		size_t n;
		float *want = from_scratch(l, ops[i][0], &n);
		make(l, ops[i][0], "doc");
		IN("two");
		expect_edit(want, n, "after the save", ops[i][0], l);
		g_free(want);
	}
}

/* Before the first save */
Test(operand_paths, control_edit_before_the_first_save) {
	EACH_KIND(l) EACH_OP(i) {
		size_t n;
		float *want = from_scratch(l, ops[i][0], &n);
		start(l);
		DO("fmul 0.9");
		DO(ops[i][0]);
		IN("two");
		expect_edit(want, n, "before the first save", ops[i][0], l);
		g_free(want);
	}
}

/* ---- save as, into another folder ---------------------------------------------- */

/* @reopen: before the save as; @decoy: another file of that name is there */
static void save_as(gboolean reopen, gboolean decoy) {
	if (decoy)
		image("two/op.fit", 5);
	EACH_KIND(l) {
		size_t n;
		float *want = from_scratch(l, "iadd op.fit", &n);
		make(l, "iadd op.fit", "doc");
		IN("two");
		if (reopen)
			open_saved("one/doc.fit", l);
		DO("save copy -flis");
		gchar *full = absolute("one/op.fit");
		expect_saved("two/copy.fit", "arith.imoper", full, "saved into another folder");
		expect_edit(want, n, "after save as", "iadd", l);
		open_saved("two/copy.fit", l);
		expect_edit(want, n, "the copy opened", "iadd", l);
		g_free(full);
		g_free(want);
	}
}
Test(operand_paths, control_save_as) { save_as(FALSE, FALSE); }
Test(operand_paths, control_save_as_after_opening) { save_as(TRUE, FALSE); }
Test(operand_paths, control_save_as_beside_another_file_of_the_name) { save_as(FALSE, TRUE); }
Test(operand_paths, control_save_as_after_opening_beside_another_file_of_the_name) { save_as(TRUE, TRUE); }

/* and back: the file is beside the FLIS again */
Test(operand_paths, save_as_back_into_the_folder) {
	EACH_KIND(l) {
		size_t n;
		float *want = from_scratch(l, "iadd op.fit", &n);
		make(l, "iadd op.fit", "doc");
		IN("two");
		DO("save copy -flis");
		open_saved("two/copy.fit", l);
		DO("save ../one/back -flis");
		expect_saved("one/back.fit", "arith.imoper", "op.fit", "back in the folder");
		open_saved("one/back.fit", l);
		expect_edit(want, n, "back in the folder", "iadd", l);
		g_free(want);
	}
}

/* ---- old files -------------------------------------------------------------------- */

Test(operand_paths, control_old_file_with_the_full_path) {
	EACH_KIND(l) EACH_OP(i) {
		size_t n;
		float *want = from_scratch(l, ops[i][0], &n);
		make(l, ops[i][0], "doc");
		gchar *was = g_strdup_printf("one/%s", file_of(i));
		make_old("one/doc.fit", ops[i][1], was);
		IN("two");
		open_saved("one/doc.fit", l);
		expect_edit(want, n, "old file", ops[i][0], l);
		/* and in a folder that has another name now */
		was[0] = 'O';
		make_old("one/doc.fit", ops[i][1], was);
		open_saved("one/doc.fit", l);
		expect_edit(want, n, "old file, folder renamed", ops[i][0], l);
		g_free(was);
		g_free(want);
	}
}

Test(operand_paths, old_file_saved_again) {
	EACH_KIND(l) {
		make(l, "iadd op.fit", "doc");
		make_old("one/doc.fit", "arith.imoper", "one/op.fit");
		open_saved("one/doc.fit", l);
		DO("save again -flis");
		expect_saved("one/again.fit", "arith.imoper", "op.fit", "old file saved again");
	}
}

/* ---- the file is not there -------------------------------------------------------- */

/* @old: with a full path.  @other: there is a file of the name, but another one */
static void refused(gboolean old, gboolean other) {
	EACH_KIND(l) {
		size_t n, m;
		make(l, "iadd op.fit", "doc");
		if (old)
			make_old("one/doc.fit", "arith.imoper", "one/op.fit");
		cr_assert_eq(g_rename("op.fit", "hidden.fit"), 0);
		if (other)
			image("op.fit", 6);
		open_saved("one/doc.fit", l);
		float *before = pixels_now(&n);
		gchar *line = g_strdup_printf("flis_amend %ld coeff=0.6", (long)step_id("arith.fmul"));
		int r = do_command(line);
		cr_expect_neq(r, CMD_OK, "the edit is not refused");
		cr_expect(strstr(said->str, "op.fit"), "the refusal does not name the file: %s", said->str);
		float *after = pixels_now(&m);
		cr_expect(m == n && !memcmp(before, after, n * sizeof(float)), "a refused edit changed the pixels");
		g_unlink("op.fit");
		cr_assert_eq(g_rename("hidden.fit", "op.fit"), 0);
		g_free(line); g_free(before); g_free(after);
	}
}
Test(operand_paths, control_refused_without_the_file) { refused(FALSE, FALSE); }
Test(operand_paths, control_refused_without_the_file_old) { refused(TRUE, FALSE); }
Test(operand_paths, control_refused_with_another_file) { refused(FALSE, TRUE); }
Test(operand_paths, control_refused_with_another_file_old) { refused(TRUE, TRUE); }

/* ---- the step with the file is itself changed --------------------------------------- */

/* Help of flis_amend: "in the same form that flis_history prints" */
Test(operand_paths, control_the_step_itself_is_changed) {
	EACH_KIND(l) {
		size_t n, m;
		IN("one");
		start(l);
		DO("fmul 0.9");
		DO("fdiv op.fit 0.25");
		float *want = pixels_now(&n);
		make(l, "fdiv op.fit 0.5", "doc");
		IN("two");
		cr_assert_eq(g_rename("../one", "../moved"), 0);
		open_saved("moved/doc.fit", l);
		const gint64 id = step_id("arith.fdiv");
		gchar *params = NULL;
		GPtrArray *a = nde_history_snapshot(NULL);
		for (guint i = 0; i < a->len; i++)
			if (((nde_record *)a->pdata[i])->record_id == id)
				params = g_strdup(((nde_record *)a->pdata[i])->params);
		g_ptr_array_unref(a);
		gchar *at = strstr(params, "norm=0.5");
		cr_assert(at, "setup: %s", params);
		gchar *changed = g_strdup_printf("%.*snorm=0.25%s", (int)(at - params), params, at + strcspn(at, ";"));
		DOF("flis_amend %ld \"%s\"", (long)id, changed);
		float *got = pixels_now(&m);
		cr_assert_eq(m, n);
		cr_expect_leq(largest_difference(got, want, n), 2e-5);
		IN("two");
		cr_assert_eq(g_rename("../moved", "../one"), 0);
		g_free(changed); g_free(params); g_free(want); g_free(got);
	}
}
