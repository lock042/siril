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
 * test_flis_files — FLIS files that another program wrote, changed or
 * damaged, and what a save must not lose.
 *
 * Expected results come from the FLIS specification (FLIS_ID says which HDU
 * belongs to an item, 4.3; HDUs and rows of unknown types are preserved, 4.4
 * and 12.2; unknown metadata keys are preserved, 8; the preview is the
 * flattened composite, 6.5), from NDE.rst (PIXHASH) and from the FITS
 * standard (CHECKSUM and DATASUM).  Decisions of the maintainer: only the names
 * of the specification are written, the old ones stay readable; layer masks are
 * stored at their own depth.  Files are changed here with cfitsio only.
 */

#include <math.h>
#include <string.h>
#include <unistd.h>

#include <criterion/criterion.h>
#include <fitsio.h>

#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static char *dir, *path, *path2;

static void setup(void) {
	flis_test_init_com();
	com.pref.force_16bit = FALSE;
	dir = g_dir_make_tmp("flis-files-XXXXXX", NULL);
	path = g_build_filename(dir, "a.fit", NULL);
	path2 = g_build_filename(dir, "b.fit", NULL);
}

static void teardown(void) {
	nde_history_attach(NULL);
	g_unlink(path);
	g_unlink(path2);
	g_rmdir(dir);
	g_free(path);
	g_free(path2);
	g_free(dir);
	flis_test_cleanup_com();
}

TestSuite(flis_files, .init = setup, .fini = teardown, .timeout = 60);

/* ---- helpers -------------------------------------------------------------- */

#define W 24
#define H 16

static flis_layer_t *add(const char *name, float value) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(W, H, value), name);
	cr_assert_not_null(l);
	return l;
}

static void forget(void) {
	flis_free_layers(com.uniq);
	flis_free_groups(com.uniq);
	nde_history_attach(NULL);
}

static void reload(const char *file) {
	forget();
	cr_assert_eq(load_flis(file), 0, "%s does not open", file);
}

static float first_pixel(const flis_layer_t *l) {
	return l->fit->type == DATA_FLOAT ? l->fit->fdata[0] : l->fit->data[0] / 65535.f;
}

static flis_layer_t *by_name(const char *name) {
	for (GSList *i = com.uniq->layers; i; i = i->next) {
		flis_layer_t *l = i->data;
		if (!g_strcmp0(l->layer_name, name))
			return l;
	}
	return NULL;
}

static fitsfile *edit(const char *file) {
	fitsfile *f = NULL;
	int status = 0;
	cr_assert_eq(fits_open_file(&f, file, READWRITE, &status), 0);
	return f;
}

static void done(fitsfile *f, int status) {
	int s = 0;
	cr_assert_eq(status, 0, "the test could not change the file: %d", status);
	fits_close_file(f, &s);
	cr_assert_eq(s, 0);
}

/* Moves to the HDU with this extension name; returns FALSE if there is none */
static gboolean to_hdu(fitsfile *f, const char *name) {
	int status = 0;
	return !fits_movnam_hdu(f, ANY_HDU, (char *)name, 0, &status);
}

/* Puts an image of another program directly behind the primary HDU */
static void insert_foreign_image(const char *file) {
	fitsfile *f = edit(file);
	int status = 0;
	long naxes[2] = { W, H };
	float *px = g_new(float, W * H);
	for (int i = 0; i < W * H; i++)
		px[i] = 0.875f;
	fits_movabs_hdu(f, 1, NULL, &status);
	fits_insert_img(f, FLOAT_IMG, 2, naxes, &status);
	fits_write_key(f, TSTRING, "EXTNAME", "WEIGHTS", NULL, &status);
	fits_write_key(f, TSTRING, "OWNER", "another program", NULL, &status);
	fits_write_img(f, TFLOAT, 1, W * H, px, &status);
	g_free(px);
	done(f, status);
}

static gint64 append_step(const char *op, const char *params, gint target) {
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup(op);
	rec->op_version = 1;
	rec->params = g_strdup(params);
	rec->summary = g_strdup(op);
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = target;
	rec->timestamp = nde_iso8601_now();
	rec->impl = nde_impl_string();
	return nde_history_append(rec);
}

/* ---- which HDU belongs to a layer --------------------------------- */

Test(flis_files, layers_are_found_by_id_when_an_hdu_was_inserted) {
	add("base", 0.25f);
	flis_layer_t *b = add("top", 0.5f);
	b->lmask = flis_test_make_const_lmask(W, H, 8, 0.2);
	cr_assert_eq(save_flis(path), 0);
	insert_foreign_image(path);
	reload(path);
	cr_assert_eq(flis_layer_count(), 2);
	cr_assert_not_null(by_name("base"));
	cr_assert_not_null(by_name("top"));
	cr_expect_float_eq(first_pixel(by_name("base")), 0.25f, 1e-6);
	cr_expect_float_eq(first_pixel(by_name("top")), 0.5f, 1e-6);
	cr_assert_not_null(by_name("top")->lmask);
	cr_expect_eq(((uint8_t *)by_name("top")->lmask->data)[0], 51);
}

/* ---- the names of the specification ------------------------------- */

Test(flis_files, the_canvas_is_written_with_the_keywords_of_the_specification) {
	add("base", 0.25f);
	cr_assert_eq(flis_canvas_resize(40, 30, 3, 2), 0);
	cr_assert_eq(save_flis(path), 0);
	fitsfile *f = edit(path);
	int status = 0;
	long w = 0, h = 0;
	fits_movabs_hdu(f, 1, NULL, &status);
	fits_read_key(f, TLONG, "FLISSIZX", &w, NULL, &status);
	fits_read_key(f, TLONG, "FLISSIZY", &h, NULL, &status);
	int found = status, none_w = 0, none_h = 0;
	long old = 0;
	fits_read_key(f, TLONG, "CANVASW", &old, NULL, &none_w);
	fits_read_key(f, TLONG, "CANVASH", &old, NULL, &none_h);
	done(f, 0);
	cr_expect_eq(none_w, KEY_NO_EXIST, "CANVASW is written");
	cr_expect_eq(none_h, KEY_NO_EXIST, "CANVASH is written");
	cr_assert_eq(found, 0, "no FLISSIZX and FLISSIZY");
	cr_expect_eq(w, 40);
	cr_expect_eq(h, 30);
}

/* ---- nothing of another program gets lost ------------------------- */

Test(flis_files, an_image_without_keywords_of_flis_is_kept) {
	add("base", 0.25f);
	add("top", 0.5f);
	cr_assert_eq(save_flis(path), 0);
	insert_foreign_image(path);
	reload(path);
	cr_assert_eq(save_flis(path2), 0);
	fitsfile *f = edit(path2);
	int status = 0;
	gboolean found = to_hdu(f, "WEIGHTS");
	float px = 0.f;
	char owner[FLEN_VALUE] = "";
	if (found) {
		fits_read_img(f, TFLOAT, W * H, 1, NULL, &px, NULL, &status);
		fits_read_key(f, TSTRING, "OWNER", owner, NULL, &status);
	}
	done(f, status);
	cr_assert(found, "the image of another program is lost");
	cr_expect_float_eq(px, 0.875f, 1e-7);
	cr_expect_str_eq(owner, "another program");
}

/* ---- another bit depth than in memory ----------------------------- */

Test(flis_files, a_history_survives_saving_with_16_bits) {
	flis_layer_t *a = add("base", 0.123456f);
	add("top", 0.654321f);
	append_step("fmul", "coeff=0.5", a->item_id);
	for (GSList *i = com.uniq->layers; i; i = i->next)
		((flis_layer_t *)i->data)->fit->bitpix = USHORT_IMG;
	cr_assert_eq(save_flis(path), 0);
	reload(path);
	cr_expect_float_eq(first_pixel(by_name("base")), 0.123456f, 0.51 / 65535.);
	cr_assert_eq(nde_history_live_count(), 1);
	cr_expect_not(nde_history_is_stale(), "nobody changed the file");
}

/* ---- a history that does not match stays marked ------------------- */

Test(flis_files, a_marked_history_is_still_marked_after_a_save) {
	flis_layer_t *a = add("base", 0.25f);
	append_step("fmul", "coeff=0.5", a->item_id);
	cr_assert_eq(save_flis(path), 0);
	fitsfile *f = edit(path);
	int status = 0;
	float v = 0.9f;
	cr_assert(to_hdu(f, "base"));
	fits_write_img(f, TFLOAT, 3, 1, &v, &status);
	done(f, status);
	reload(path);
	cr_assert(nde_history_is_stale(), "setup: the changed file is not marked");
	cr_assert_eq(save_flis(path2), 0);
	reload(path2);
	/* the specification also allows to leave the history out */
	cr_expect(nde_history_is_stale() || nde_history_live_count() == 0,
	          "the history looks valid again, but does not lead to these pixels");
}

/* ---- layer masks at their own depth -------------------------------- */

/* Every pixel has another value, which 8 bits cannot hold */
static layermask_t *fine_mask(guint8 bits) {
	layermask_t *m = flis_test_make_const_lmask(W, H, bits, 0.);
	for (int i = 0; i < W * H; i++) {
		if (bits == 8)
			((uint8_t *)m->data)[i] = (uint8_t)(i * 7);
		else if (bits == 16)
			((uint16_t *)m->data)[i] = (uint16_t)(i * 169 + 1);
		else
			((float *)m->data)[i] = (i + 0.3f) / (W * H);
	}
	return m;
}

static void expect_mask(const flis_layer_t *l, guint8 bits, const char *when) {
	cr_assert_not_null(l);
	cr_assert_not_null(l->lmask, "%s: no mask", when);
	cr_assert_eq(l->lmask->w, W);
	cr_assert_eq(l->lmask->h, H);
	cr_assert_eq(l->lmask->bitpix, bits, "%s: the mask has %d bits", when, l->lmask->bitpix);
	layermask_t *want = fine_mask(bits);
	cr_expect_arr_eq(l->lmask->data, want->data, W * H * bits / 8, "%s: other values", when);
	layermask_free(want);
}

/* With compression the file may get another name */
static void save_and_open(const char *file) {
	gchar *packed = g_strconcat(file, ".fz", NULL);
	cr_assert_eq(save_flis(file), 0);
	reload(g_file_test(packed, G_FILE_TEST_EXISTS) ? packed : file);
	g_unlink(packed);
	g_free(packed);
}

static void two_rounds(guint8 bits, gboolean pack) {
	com.pref.comp.fits_enabled = pack;
	com.pref.comp.fits_method = RICE_COMP;
	com.pref.comp.fits_quantization = 16.;
	add("base", 0.25f);
	cr_assert_eq(flis_layer_set_lmask(add("top", 0.5f), fine_mask(bits)), 0);
	save_and_open(path);
	expect_mask(by_name("top"), bits, "first round");
	save_and_open(path2);
	expect_mask(by_name("top"), bits, "second round");
	cr_expect_null(by_name("base")->lmask);
}

Test(flis_files, a_layer_mask_of_32_bits_is_exact) { two_rounds(32, FALSE); }
Test(flis_files, a_layer_mask_of_16_bits_is_exact_with_compression) { two_rounds(16, TRUE); }

/* ---- states before the history of every layer a step wrote -------- */

static int count_bases(const char *file, gint id) {
	fitsfile *f = edit(file);
	int status = 0, n = 0, found = 0;
	fits_get_num_hdus(f, &n, &status);
	for (int i = 2; i <= n; i++) {
		char name[FLEN_VALUE] = "";
		int s = 0, item = -1;
		fits_movabs_hdu(f, i, NULL, &status);
		fits_read_key(f, TSTRING, "EXTNAME", name, NULL, &s);
		if (s || strcmp(name, "NDE_BASE"))
			continue;
		fits_read_key(f, TINT, "FLIS_ID", &item, NULL, &s);
		found += !s && item == id;
	}
	done(f, status);
	return found;
}

Test(flis_files, the_baseline_of_every_written_layer_comes_back) {
	flis_layer_t *a = add("a", 0.25f), *b = add("b", 0.5f);
	gint ia = a->item_id, ib = b->item_id;
	nde_checkpoint_baseline_ensure(a->fit, ia);
	nde_checkpoint_baseline_ensure(b->fit, ib);
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup("future.two_outputs");
	rec->op_version = 1;
	rec->params = g_strdup("");
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = ia;
	nde_record_add_output(rec, "second", ib);	/* written, but not read by the step */
	rec->timestamp = nde_iso8601_now();
	rec->impl = nde_impl_string();
	nde_history_append(rec);
	cr_assert_eq(save_flis(path), 0);
	cr_assert_eq(count_bases(path, ia), 1);
	cr_assert_eq(count_bases(path, ib), 1);
	forget();
	nde_checkpoint_purge();
	cr_assert_eq(load_flis(path), 0);
	cr_expect(nde_checkpoint_baseline_exists(ia));
	cr_expect(nde_checkpoint_baseline_exists(ib), "the state of the second layer was not read");
	cr_assert_eq(save_flis(path2), 0);
	cr_expect_eq(count_bases(path2, ia), 1);
	cr_expect_eq(count_bases(path2, ib), 1, "saving again loses the state of the second layer");
}
