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
 * test_plain_files — files and commands of plain images, and what is told when
 * a file with layers is damaged (batch 15 of the final audit).  The source of
 * each expectation is said at each group.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "algos/statistics.h"
#include "io/conversion.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(TRUE);
	com.headless = TRUE;
	g_free(initialize_converters());	/* names without extension */
	initialize_profiles_and_transforms();
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
}
TestSuite(plain_files, .init = setup, .fini = session_end, .timeout = 60);

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		DO("%s", l[i]);
	g_strfreev(l);
}

static gboolean exists(const char *file) { return g_file_test(file, G_FILE_TEST_EXISTS); }

/* ---- save: an unknown -option warns, a stray word is an error (decision) ----- */

Test(plain_files, save_with_an_unknown_option) {
	DO("load a");
	gchar *want = document_text();
	cr_expect_eq(do_and_wait("save one -ext=fit"), 0, "not saved: %s", said->str);
	cr_expect(strstr(said->str, "-ext=fit"), "no warning names the option: %s", said->str);
	cr_assert(exists("one.fit"));
	cr_expect_eq(do_and_wait("save two -nothing -flis"), 0, "not saved: %s", said->str);
	cr_assert(exists("two.fit"));
	cr_expect(is_flis_file("two.fit"), "the known option has no effect");
	DO("load one");
	gchar *is = document_text();
	cr_expect_str_eq(is, want);
	g_free(want);
	g_free(is);
}

Test(plain_files, control_save_with_a_stray_word) {
	DO("load a");
	cr_expect_neq(do_and_wait("save my file"), 0);
	cr_expect_neq(do_and_wait("save my 0 -chksum"), 0);
	cr_expect_neq(do_and_wait("save my -flis -fits"), 0);
	cr_expect(!exists("my.fit"));
	DO("save my -chksum");
	cr_expect(exists("my.fit"));
}

/* ---- imul with 8 bits -------------------------------------------------------
 * White times white is white: a * b / 255.  So it is with set32bits, and so the
 * version before saved it with set16bits (7c761ced3; it cut off, hence 1.5). */

static int pic(int i) { return 20 + i * 7 % 80; }
static int factor(int i) { return 1 + i * 13 % 200; }

static void write_8bit(const char *name, int (*value)(int), gboolean as_float) {
	const int n = SW * SH;
	long naxes[2] = { SW, SH };
	int status = 0;
	float p[SW * SH];
	fitsfile *f;
	for (int i = 0; i < n; i++)
		p[i] = value(i) / (as_float ? 255.f : 1.f);
	fits_create_file(&f, name, &status);
	fits_create_img(f, as_float ? FLOAT_IMG : BYTE_IMG, 2, naxes, &status);
	fits_write_img(f, TFLOAT, 1, n, p, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup");
}

Test(plain_files, imul_of_an_8bit_image) {
	static const char *const operands[] = { "f8", "f32" };
	write_8bit("p8.fit", pic, FALSE);
	write_8bit("f8.fit", factor, FALSE);
	write_8bit("f32.fit", factor, TRUE);
	for (int depth = 16; depth <= 32; depth += 16)
		for (int k = 0; k < 2; k++) {
			DO("set%dbits", depth);
			DO("load p8");
			DO("imul %s", operands[k]);
			DO("save out");
			fits o = { 0 };
			cr_assert_eq(readfits("out.fit", &o, NULL, TRUE), 0);
			double worst = 0.;
			for (int i = 0; i < SW * SH; i++)
				worst = MAX(worst, fabs(o.fdata[i] * 255. - pic(i) * factor(i) / 255.));
			cr_expect_leq(worst, 1.5, "set%dbits, imul %s: the saved image is wrong by up to %.1f of 255", depth, operands[k], worst);
			clearfits(&o);
		}
}

/* ---- bg of an empty channel: 0, and the script goes on (as 7c761ced3) -------- */

Test(plain_files, bg_of_an_empty_channel) {
	for (int all = 0; all < 2; all++) {
		DO("load a");
		for (int c = 0; c < 3; c++)
			if (all || c == 1)
				memset(gfit->fpdata[c], 0, SW * SH * sizeof(float));
		invalidate_stats_from_fit(gfit);
		DO("save dark");
		DO("load dark");
		cr_expect_eq(do_and_wait("bg"), 0, "%s: bg fails: %s", all ? "all channels" : "the green channel", said->str);
	}
	com.selection = (rectangle){ 0, 0, 0, 0 };
}

/* ---- damaged files with layers ----------------------------------------------- */

static gchar *normal;	/* what is said when the undamaged file is opened and saved */

/* Two layers with steps and a profile; doc.fit */
static void make_doc(void) {
	run("load a;flis_promote -name=A;icc_assign rec2020;fmul 0.5;flis_addlayer b.fit -name=B;fmul 0.7;save doc;load doc");
	GString *s = g_string_new(said->str);
	DO("save doc");
	g_string_append(s, said->str);
	normal = g_string_free(s, FALSE);
	DO("close");
}

/* TRUE if something was said that is not said for the undamaged file */
static gboolean told(void) {
	gboolean t = FALSE;
	gchar **l = g_strsplit(said->str, "\n", -1);
	for (int i = 0; l[i]; i++)
		t |= strlen(l[i]) > 3 && !strstr(normal, l[i]) && !strstr(l[i], "Running command");
	g_strfreev(l);
	return t;
}

/* The place of the header of the HDU called @hdu, or of "PRIMARY", and of its card @card */
static char *find_card(char *raw, gsize len, const char *hdu, const char *card, char **start) {
	gchar *name = g_strdup_printf("EXTNAME = '%s", hdu), *key = g_strdup_printf("%-8s", card);
	char *at = NULL;
	const gboolean first = !strcmp(hdu, "PRIMARY");
	for (gsize h = first ? 0 : 2880; h < len && !at; h += 2880)
		if (first || !strncmp(raw + h, "XTENSION", 8)) {
			gboolean this = first;
			char *found = NULL;
			for (char *c = raw + h; c < raw + len && strncmp(c, "END     ", 8); c += 80) {
				this |= !strncmp(c, name, strlen(name));
				if (!strncmp(c, key, 8))
					found = c;
			}
			if (this) {
				at = found;
				*start = raw + h;
			}
		}
	cr_assert_not_null(at, "setup: no %s in %s", card, hdu);
	g_free(name);
	g_free(key);
	return at;
}

/* @value: of the card, NULL: the file ends before this HDU */
static void damage(const char *hdu, const char *card, const char *value) {
	gchar *raw;
	gsize len;
	char *start;
	cr_assert(g_file_get_contents("doc.fit", &raw, &len, NULL));
	char *at = find_card(raw, len, hdu, card, &start);
	if (value) {
		gchar *v = g_strdup_printf("%-8s= %20s", card, value), *full = g_strdup_printf("%-80s", v);
		memcpy(at, full, 80);
		g_free(v);
		g_free(full);
	} else
		len = start - raw;
	cr_assert(g_file_set_contents("doc.fit", raw, len, NULL));
	g_free(raw);
}

/* Decision: a file whose table of layers is damaged is not replaced by its
 * preview without a word.  Without a window opening it, or saving over it, is
 * refused; or all layers are there. */
static void layers_not_lost(const char *hdu, const char *card, const char *value) {
	gchar *before, *after;
	gsize n, m;
	make_doc();
	damage(hdu, card, value);
	cr_assert(g_file_get_contents("doc.fit", &before, &n, NULL));
	int r = do_and_wait("load doc");
	cr_expect(told(), "%s of %s damaged: nothing is said on opening", card, hdu);
	if (r)
		do_and_wait("load a");	/* what a script could go on with */
	int saved = r ? 1 : do_and_wait("save doc");
	cr_assert(g_file_get_contents("doc.fit", &after, &m, NULL));
	const gboolean same = n == m && !memcmp(before, after, n);
	if (saved)
		cr_expect(same, "refused, but the file has changed");
	else {
		int again = do_and_wait("load doc");
		cr_expect(!again && com.uniq && g_slist_length(com.uniq->layers) == 2,
				"%s of %s damaged: opened and saved without an error, and the layers are gone from the file", card, hdu);
	}
	g_free(before);
	g_free(after);
}
Test(plain_files, damaged_table_bitpix) { layers_not_lost("FLIS_META", "BITPIX", "abc"); }
Test(plain_files, damaged_table_name) { layers_not_lost("FLIS_META", "EXTNAME", "'XXXXXXXX'"); }
Test(plain_files, damaged_table_kind) { layers_not_lost("FLIS_META", "XTENSION", "7"); }
Test(plain_files, damaged_table_column) { layers_not_lost("FLIS_META", "TTYPE5", "'XXXXXXXX'"); }
Test(plain_files, damaged_profile_before_the_table) { layers_not_lost("ICCProfile", "NAXIS1", "abc"); }

/* A size that leads behind the end of the file: the layers are not lost either */
Test(plain_files, damaged_size_of_the_preview) { layers_not_lost("PRIMARY", "NAXIS3", "2000000000"); }
Test(plain_files, damaged_size_of_the_profile) { layers_not_lost("ICCProfile", "NAXIS1", "900516"); }

/* PLN-8 (5921ab863): a plain image with the keywords of a FLIS that another
 * program kept is opened, and saved over */
Test(plain_files, control_plain_image_with_the_keywords) {
	for (int profile = 0; profile < 2; profile++) {
		fitsfile *f;
		int status = 0, yes = 1, w = SW, h = SH;
		DO("load a");
		if (profile)
			DO("icc_assign rec2020");
		DO("save kept -fits");
		gchar *want = document_text();
		fits_open_diskfile(&f, "kept.fit", READWRITE, &status);
		fits_update_key(f, TLOGICAL, "FLIS", &yes, "", &status);
		fits_update_key(f, TSTRING, "FLISVER", FLIS_VERSION_STRING, "", &status);
		fits_update_key(f, TINT, "FLISSIZX", &w, "", &status);
		fits_update_key(f, TINT, "FLISSIZY", &h, "", &status);
		fits_update_key(f, TLOGICAL, "FLISICC", &profile, "", &status);
		fits_update_key(f, TLOGICAL, "FLISNDE", &yes, "", &status);
		fits_close_file(f, &status);
		cr_assert_eq(status, 0, "setup");
		cr_expect_eq(do_and_wait("load kept"), 0, "not opened: %s", said->str);
		gchar *is = document_text();
		cr_expect_str_eq(is, want);
		cr_expect_eq(do_and_wait("save kept"), 0, "not saved: %s", said->str);
		DO("load kept");
		g_free(want);
		g_free(is);
	}
}

/* The same if something that is no FITS follows the image, whatever its
 * length: the FITS standard has readers ignore what comes after the last HDU
 * (section 3.5, special records), and c7dc97cc0 opened such files */
Test(plain_files, plain_image_with_the_keywords_and_other_bytes_after_it) {
	static const struct { char byte; int n; const char *text; } after[] = {
		{ 0, 2880, "zeros" }, { ' ', 2880, "blanks" }, { 'x', 5000, "text" }, { 'x', 7, "a short text" } };
	fitsfile *f;
	int status = 0, yes = 1;
	DO("load a");
	gchar *want = document_text(), *image;
	gsize len;
	DO("save kept -fits");
	fits_open_diskfile(&f, "kept.fit", READWRITE, &status);
	fits_update_key(f, TLOGICAL, "FLIS", &yes, "", &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup");
	cr_assert(g_file_get_contents("kept.fit", &image, &len, NULL));
	for (int i = 0; i < G_N_ELEMENTS(after); i++) {
		gchar *b = g_malloc(len + after[i].n);
		memcpy(b, image, len);
		memset(b + len, after[i].byte, after[i].n);
		cr_assert(g_file_set_contents("kept.fit", b, len + after[i].n, NULL));
		cr_expect_eq(do_and_wait("load kept"), 0, "%s after its end: not opened: %s", after[i].text, said->str);
		gchar *is = document_text();
		cr_expect_str_eq(is, want, "%s after its end", after[i].text);
		g_free(is);
		g_free(b);
	}
	g_free(image);
	g_free(want);
}

/* Decision of batch 8 (question 2): opening a file incompletely and saving over
 * it warns.  Here the lost part is one of the history. */
static void loss_is_told(const char *hdu, const char *card, const char *value) {
	make_doc();
	damage(hdu, card, value);
	if (do_and_wait("load doc"))
		return;
	cr_expect(told(), "%s of %s %s: nothing is said on opening", card, hdu, value ? "damaged" : "and all after it is gone");
	do_and_wait("save doc");
	cr_expect(told(), "%s of %s %s: nothing is said on saving over the file", card, hdu, value ? "damaged" : "and all after it is gone");
}
Test(plain_files, lost_starting_copy) { loss_is_told("NDE_BASE", "BITPIX", "abc"); }
Test(plain_files, lost_end_of_the_file) { loss_is_told("NDE_BASE", "XTENSION", NULL); }
Test(plain_files, lost_rows_of_the_history) { loss_is_told("FLIS_HIST", "NAXIS2", "0"); }
Test(plain_files, lost_last_rows_of_the_history) { loss_is_told("FLIS_HIST", "NAXIS2", "2"); }
/* the HDU is there, and cannot be read or belongs to nothing */
Test(plain_files, lost_starting_copy_of_no_layer) { loss_is_told("NDE_BASE", "FLIS_ID", "77"); }
Test(plain_files, lost_starting_copy_of_no_kind) { loss_is_told("NDE_BASE", "XTENSION", "'abc     '"); }

/* the number of rows is right, there is nothing in them */
Test(plain_files, lost_contents_of_the_history) {
	gchar *raw;
	gsize len;
	char *start;
	make_doc();
	cr_assert(g_file_get_contents("doc.fit", &raw, &len, NULL));
	int row = atoi(find_card(raw, len, "FLIS_HIST", "NAXIS1", &start) + 10), rows = atoi(find_card(raw, len, "FLIS_HIST", "NAXIS2", &start) + 10);
	char *end = start;
	while (strncmp(end, "END     ", 8))
		end += 80;
	memset(start + ((end - start) / 2880 + 1) * 2880, 0, (size_t)row * rows);
	cr_assert(g_file_set_contents("doc.fit", raw, len, NULL));
	g_free(raw);
	if (do_and_wait("load doc"))
		return;
	cr_expect(told(), "nothing is said on opening");
	do_and_wait("save doc");
	cr_expect(told(), "nothing is said on saving over the file");
}

/* A merge adds HDUs to the history: they are counted, and have checksums if asked for.
 * The last one has no data. */
Test(plain_files, lost_last_state_of_a_merge) {
	make_doc();
	run("load doc;flis_mergedown B;save doc;load doc");
	cr_expect(!strstr(said->str, "damaged"), "control: %s", said->str);
	g_free(normal);
	normal = g_strdup(said->str);
	DO("save doc -chksum");
	fitsfile *f;
	int status = 0, nb = 0;
	fits_open_diskfile(&f, "doc.fit", READWRITE, &status);
	fits_get_num_hdus(f, &nb, &status);
	for (int i = 1; i <= nb; i++) {
		int data = 0, all = 0;
		char name[FLEN_VALUE] = "", none[FLEN_VALUE];
		fits_movabs_hdu(f, i, NULL, &status);
		fits_read_key(f, TSTRING, "EXTNAME", name, NULL, &status);
		status = 0;
		cr_expect(!fits_read_key(f, TSTRING, "CHECKSUM", none, NULL, &status), "HDU %d of %d, %s, has no CHECKSUM", i, nb, name);
		status = 0;
		fits_verify_chksum(f, &data, &all, &status);
		cr_expect(data != -1 && all != -1, "HDU %d, %s, has a wrong checksum", i, name);
	}
	char last[FLEN_VALUE] = "";
	fits_read_key(f, TSTRING, "EXTNAME", last, NULL, &status);
	cr_assert(g_str_has_prefix(last, "NDE_"), "setup: the last HDU is %s", last);
	fits_delete_hdu(f, NULL, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup");
	if (!do_and_wait("load doc"))
		cr_expect(told(), "the last HDU of the history, %s, is missing: nothing is said on opening", last);
}

/* FLIS.rst: what a program does not know in the METADATA of a layer is kept */
static void long_metadata(int n) {
	run("load a;flis_promote -name=A");
	gchar *a = g_strnfill(n, 'a'), *want = g_strconcat("NOTE=", a, NULL);
	g_free(flis_active_layer()->unknown_metadata);
	flis_active_layer()->unknown_metadata = g_strdup(want);
	for (int i = 0; i < 2; i++) {
		run("save doc;load doc");
		const gchar *is = flis_active_layer()->unknown_metadata;
		cr_expect_str_eq(is ? is : "", want, "%d characters were saved, %zu are left", n + 5, is ? strlen(is) : 0);
	}
	g_free(a);
	g_free(want);
}
Test(plain_files, control_metadata_1000) { long_metadata(1000); }
Test(plain_files, metadata_8000) { long_metadata(8000); }
Test(plain_files, metadata_60000) { long_metadata(60000); }

/* ---- the check of an operand file --------------------------------------------
 * XXH64 replaces SHA-256 as for the pixels in the file; what was recorded with
 * SHA-256 stays valid (decision). */

static gchar *sha_of(const char *file, gsize *size) {
	gchar *raw;
	cr_assert(g_file_get_contents(file, &raw, size, NULL));
	gchar *s = g_compute_checksum_for_data(G_CHECKSUM_SHA256, (guchar *)raw, *size);
	g_free(raw);
	return s;
}

Test(plain_files, operand_checked_with_the_fast_hash) {
	gsize size;
	gchar *sha = sha_of("b.fit", &size);
	run("load a;flis_promote;imul b;fmul 0.9");
	gchar *h = history_text();
	cr_expect(!strstr(h, sha), "the step has the SHA-256 of the file");
	/* and a change is found: another file of the same size */
	DO("flis_replay_check");
	write_start_image("b.fit", 2, 3);
	gchar *before = everything();

	int check = do_and_wait("flis_replay_check");
	cr_expect_neq(check, 0, "the changed operand file is not noticed");
	gchar *after = everything();
	cr_expect_str_eq(after, before);
	g_free(before);
	g_free(after);
	g_free(h);
	g_free(sha);
}

Test(plain_files, control_operand_recorded_with_sha256) {
	gsize size;
	gchar *sha = sha_of("b.fit", &size), *err = NULL, *path = g_build_filename(session_dir, "b.fit", NULL);
	gchar *params = g_strdup_printf("oper=2;operand_path=%s;operand_sha256=%s;operand_size=%" G_GSIZE_FORMAT ";", path, sha, size);
	gchar *r = nde_operand_resolve(params, &err);
	cr_expect(r && !err, "an operand recorded with SHA-256 is refused: %s", err);
	write_start_image("b.fit", 2, 3);
	g_free(r);
	g_clear_pointer(&err, g_free);
	r = nde_operand_resolve(params, &err);
	cr_expect(!r && err, "a changed operand recorded with SHA-256 is accepted");
	g_free(r);
	g_free(err);
	g_free(params);
	g_free(path);
	g_free(sha);
}

/* ---- flis_replay_check of a file saved with lossy compression ----------------
 * Decision of the maintainer: it "should be a warning, not an error, for FLIS
 * saved with lossy compression".  Rice, and gzip with a quantization other than
 * 0, round the pixels of images of 32 bits; gzip with 0 does not, and pixels of
 * 16 bits are integers, which are always stored as they are (cfitsio manual).
 * The usual 16 rounds this image by just more than the limit of the check, 0.0001;
 * 4 is coarser. */

static GString *warnings, *errors;

static void listen_to_colours(const char *msg, const char *color) {
	session_listen(msg, color);
	if (color && !strcmp(color, "salmon"))
		g_string_append(warnings, msg);
	else if (color && !strcmp(color, "red"))
		g_string_append(errors, msg);
}

static void write_16bit(const char *name) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, SW, SH, 1, DATA_USHORT), 0);
	for (int i = 0; i < SW * SH; i++)
		f->data[i] = 5000 + i * 7919 % 30000;
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* the document is saved with this compression, NULL: none, and opened again */
static void saved_and_opened(const char *compression) {
	if (compression)
		DO("setcompress 1 -type=%s", compression);
	DO("save doc -flis");
	DO("setcompress 0");
	DO("close");
	cr_assert(exists(compression ? "doc.fit.fz" : "doc.fit"));
	DO("load %s", compression ? "doc.fit.fz" : "doc.fit");
}

static double deviation(void) {
	const char *d = strstr(said->str, "max deviation ");
	cr_assert(d, "setup: nothing was compared: %s", said->str);
	return g_ascii_strtod(d + strlen("max deviation "), NULL);
}

enum { NOTHING_SAID, A_WARNING, AN_ERROR };
static void check_says(int what, const char *when) {
	warnings = g_string_new(NULL);
	errors = g_string_new(NULL);
	gui_iface.log_message = listen_to_colours;
	int r = do_and_wait("flis_replay_check");
	gui_iface.log_message = session_listen;
	gchar *w = g_ascii_strdown(warnings->str, -1);
	if (what == AN_ERROR)
		cr_expect_neq(r, 0, "%s: no error: %s", when, said->str);
	else {
		cr_expect_eq(r, 0, "%s: an error: %s", when, said->str);
		cr_expect_eq(errors->len, 0, "%s: an error is said: %s", when, errors->str);
	}
	if (what == A_WARNING)
		cr_expect(strstr(w, "compress"), "%s: no warning names the compression: %s", when, said->str);
	else
		cr_expect(!strstr(w, "compress"), "%s: a warning of a compression: %s", when, warnings->str);
	g_free(w);
	g_string_free(warnings, TRUE);
	g_string_free(errors, TRUE);
}

static void lossy(const char *compression) {
	run("load a;flis_promote;fmul 0.9;fmul 0.8");
	saved_and_opened(compression);
	check_says(A_WARNING, compression);
	cr_assert_gt(deviation(), 1e-4, "setup: %s changed too little", compression);
	DO("fmul 0.95");
	check_says(A_WARNING, "after a further step");
	cr_assert_gt(deviation(), 1e-4, "setup");
}
Test(plain_files, check_after_lossy_rice) { lossy("rice 4"); }
Test(plain_files, check_after_lossy_gzip) { lossy("gzip2 4"); }

static void lossless(const char *image, const char *steps, const char *compression) {
	DO("load %s", image);
	run("flis_promote");
	run(steps);
	saved_and_opened(compression);
	check_says(NOTHING_SAID, compression ? compression : "not compressed");
	DO("mirrorx");
	check_says(NOTHING_SAID, "after a further step");
}
Test(plain_files, control_check_without_compression) { lossless("a", "fmul 0.9;fmul 0.8", NULL); }
Test(plain_files, control_check_after_lossless_gzip) { lossless("a", "fmul 0.9;fmul 0.8", "gzip2 0"); }
Test(plain_files, control_check_after_rice_of_16_bits) {
	write_16bit("w.fit");
	DO("set16bits");
	lossless("w", "offset 500;mirrory", "rice 4");	/* fmul would give 32 bits */
	cr_assert_eq(gfit->type, DATA_USHORT, "setup");
}

static void other_pixels(const char *compression) {
	run("load a;flis_promote;fmul 0.9;fmul 0.8");
	saved_and_opened(compression);
	gfit->fdata[SW * SH / 2 + 3] += 0.3f;
	check_says(AN_ERROR, compression ? compression : "not compressed");
}
Test(plain_files, control_check_of_other_pixels) { other_pixels(NULL); }
Test(plain_files, control_check_of_other_pixels_after_lossless_gzip) { other_pixels("gzip2 0"); }

Test(plain_files, control_check_after_lossy_without_the_operand) {
	run("load a;flis_promote;imul b;fmul 0.9");
	saved_and_opened("rice 4");
	g_unlink("b.fit");
	check_says(AN_ERROR, "the operand file is missing");
}

/* one layer of 32 bits, which is rounded, and one of 16 bits, which is not */
static void two_depths(void) {
	write_16bit("w.fit");
	write_start_image("m.fit", 1, 1);
	run("load w;flis_promote -name=W;offset 500;flis_addlayer m.fit -name=F;flis_active_layer F;fmul 0.9");
	saved_and_opened("rice 4");
}
Test(plain_files, check_of_the_lossy_layer) {
	two_depths();
	DO("flis_active_layer F");
	cr_assert_eq(gfit->type, DATA_FLOAT, "setup");
	check_says(A_WARNING, "the layer of 32 bits");
}
Test(plain_files, control_check_of_the_layer_beside_a_lossy_one) {
	two_depths();
	DO("flis_active_layer W");
	cr_assert_eq(gfit->type, DATA_USHORT, "setup");
	check_says(NOTHING_SAID, "the layer of 16 bits");
	gfit->data[SW * SH / 2 + 3] += 9000;
	check_says(AN_ERROR, "other pixels in the layer of 16 bits");
}

/* Saved with a loss, opened, saved again without compression: the pixels still
 * carry the rounding, so it is still a warning (decided by the coordinator after
 * the decision above). */
Test(plain_files, check_after_lossy_saved_again_without_compression) {
	run("load a;flis_promote;fmul 0.9;fmul 0.8");
	saved_and_opened("rice 4");
	static const char *const when[] = { "saved again without compression", "saved a second time without compression" };
	for (int i = 0; i < 2; i++) {
		saved_and_opened(NULL);
		check_says(A_WARNING, when[i]);
		cr_assert_gt(deviation(), 1e-4, "setup");
	}
}

Test(plain_files, check_of_the_lossy_layer_saved_again_without_compression) {
	two_depths();
	saved_and_opened(NULL);
	DO("flis_active_layer F");
	cr_assert_eq(gfit->type, DATA_FLOAT, "setup");
	check_says(A_WARNING, "the layer of 32 bits");
	cr_assert_gt(deviation(), 1e-4, "setup");
}

Test(plain_files, control_check_of_the_other_layer_saved_again_without_compression) {
	two_depths();
	saved_and_opened(NULL);
	DO("flis_active_layer W");
	cr_assert_eq(gfit->type, DATA_USHORT, "setup");
	check_says(NOTHING_SAID, "the layer of 16 bits");
	gfit->data[SW * SH / 2 + 3] += 9000;
	check_says(AN_ERROR, "other pixels in the layer of 16 bits");
}

/* A factor of flis_layers_match that comes from the pixels of a lossy layer: the
 * same warning.  Three grades of the compression, because cfitsio rounds in another way each time. */
static double matched(const char *compression) {
	write_start_image("m.fit", 1, 1);
	write_start_image("n.fit", 2, 1);
	write_start_image("o.fit", 0, 1);
	run("load o;flis_promote -name=A;fmul 0.9;flis_settint A 1 0 0");
	saved_and_opened(compression);
	run("flis_addlayer m.fit -name=B;fmul 1.1;flis_settint B 0 1 0;flis_addlayer n.fit -name=C;fmul 1.1;flis_settint C 0 0 1;flis_layers_match;flis_active_layer C");
	do_and_wait("flis_replay_check");
	return deviation();
}
Test(plain_files, check_of_a_layer_matched_to_a_lossy_one) {
	static const char *const grade[] = { "rice 1", "rice 0.5", "rice 0.2" };
	int nb = 0;
	for (int i = 0; i < G_N_ELEMENTS(grade); i++)
		if (matched(grade[i]) > 1e-4) {
			check_says(A_WARNING, grade[i]);
			nb++;
		}
	cr_assert_gt(nb, 0, "setup: the compression changed too little");
}
Test(plain_files, control_check_of_a_matched_layer) {
	cr_expect_lt(matched(NULL), 1e-6);
	check_says(NOTHING_SAID, "not compressed");
	gfit->fdata[SW * SH / 2 + 3] += 0.3f;
	check_says(AN_ERROR, "other pixels");
}
