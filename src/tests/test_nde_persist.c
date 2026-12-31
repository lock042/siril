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
 * test_nde_persist — FLIS_HIST persistence round-trips:
 *   - save with history → load → record field equality, ids + FLISHSEQ kept
 *   - parameters, pinned inputs and the catalogue of a calibration
 *   - only the live prefix persists (dead tail dropped)
 *   - PIXHASH: match → not stale; tampered layer HDU → stale;
 *     compressed save (hashes skipped) → not stale
 *   - starting states and checkpoints: their pixels, depth and place
 */

#include <unistd.h>

#include <criterion/criterion.h>
#include <fitsio.h>

#include "core/nde/nde_cat.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static char *tmpdir = NULL;
static char *tmppath = NULL;

static void setup(void) {
	flis_test_init_com();
	tmpdir = g_dir_make_tmp("nde-persist-XXXXXX", NULL);
	tmppath = g_build_filename(tmpdir, "test.flis", NULL);
}

static void teardown(void) {
	nde_history_attach(NULL);
	if (tmppath) { g_unlink(tmppath); g_free(tmppath); tmppath = NULL; }
	if (tmpdir)  { g_rmdir(tmpdir);   g_free(tmpdir);   tmpdir  = NULL; }
	flis_test_cleanup_com();
}

TestSuite(nde_persist, .init = setup, .fini = teardown);

/* Append a fully-populated record; returns its id. */
static gint64 append_full(const char *op_id, int version, const char *params,
                          const char *summary, gint tier, gint scope,
                          gint target, gboolean mask_active) {
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup(op_id);
	rec->op_version = version;
	rec->params = g_strdup(params);
	rec->summary = g_strdup(summary);
	rec->tier = tier;
	rec->scope = scope;
	rec->target_item_id = target;
	rec->mask_active = mask_active;
	rec->timestamp = nde_iso8601_now();
	rec->impl = nde_impl_string();
	return nde_history_append(rec);
}

Test(nde_persist, history_roundtrip_field_equality) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	gint lid = l->item_id;
	gint64 id1 = append_full("stretch.mtf", 1, "linked=1;lo=0.001;mid=0.25;hi=1",
	                         "Midtone Transfer Function", NDE_TIER_A,
	                         NDE_SCOPE_LAYER, lid, TRUE);
	/* unknown op id + escaped params must survive the trip verbatim */
	gint64 id2 = append_full("future.shiny_op", 99, "text=semi\\;colon;w=\\=x\\\\y",
	                         "an op from the future", NDE_TIER_B,
	                         NDE_SCOPE_CANVAS, -1, FALSE);
	cr_assert_eq(id1, 1);
	cr_assert_eq(id2, 2);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);

	cr_assert_eq(nde_history_live_count(), 2);
	cr_assert(!nde_history_is_stale(), "clean reload must not be stale");
	gint64 next_id = 0;
	GPtrArray *snap = nde_history_snapshot(&next_id);
	cr_assert_eq(next_id, 3, "FLISHSEQ must preserve the id sequence");

	nde_record *r1 = g_ptr_array_index(snap, 0);
	cr_assert_eq(r1->record_id, 1);
	cr_assert_str_eq(r1->op_id, "stretch.mtf");
	cr_assert_eq(r1->op_version, 1);
	cr_assert_str_eq(r1->params, "linked=1;lo=0.001;mid=0.25;hi=1");
	cr_assert_str_eq(r1->summary, "Midtone Transfer Function");
	cr_assert_eq(r1->tier, NDE_TIER_A);
	cr_assert_eq(r1->scope, NDE_SCOPE_LAYER);
	cr_assert_eq(r1->target_item_id, lid);
	cr_assert(r1->mask_active);
	cr_assert_not_null(r1->timestamp);
	cr_assert_not_null(r1->impl);
	cr_assert_null(r1->mask_ref);

	nde_record *r2 = g_ptr_array_index(snap, 1);
	cr_assert_eq(r2->record_id, 2);
	cr_assert_str_eq(r2->op_id, "future.shiny_op");
	cr_assert_eq(r2->op_version, 99);
	cr_assert_str_eq(r2->params, "text=semi\\;colon;w=\\=x\\\\y");
	cr_assert_eq(r2->tier, NDE_TIER_B);
	cr_assert_eq(r2->scope, NDE_SCOPE_CANVAS);
	cr_assert_eq(r2->target_item_id, -1);
	cr_assert(!r2->mask_active);
	g_ptr_array_unref(snap);

	/* new records continue the sequence — ids are never reused */
	cr_assert_eq(append_full("a.b", 1, NULL, "x", NDE_TIER_B,
	                         NDE_SCOPE_LAYER, -1, FALSE), 3);
}

/* A recorded PSF is much longer than what cfitsio accepts in a fixed-width column */
Test(nde_persist, very_long_params_round_trip) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	const size_t lengths[] = { 20, 28799, 28800, 1500000, 16384, 16385 };
	gchar *params[G_N_ELEMENTS(lengths)];
	for (guint i = 0; i < G_N_ELEMENTS(lengths); i++) {
		params[i] = g_malloc(lengths[i] + 1);
		for (size_t k = 0; k < lengths[i]; k++)
			params[i][k] = 'A' + (k * 7 + k / 26 + i) % 26;
		params[i][lengths[i]] = '\0';
		append_full("filters.deconvolve", 2, params[i], "deconvolution", NDE_TIER_A,
		            NDE_SCOPE_LAYER, l->item_id, FALSE);
	}
	append_full("a.b", 1, NULL, "no parameters", NDE_TIER_B, NDE_SCOPE_LAYER, l->item_id, FALSE);
	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);
	GPtrArray *snap = nde_history_snapshot(NULL);
	cr_assert_eq(snap->len, G_N_ELEMENTS(lengths) + 1);
	for (guint i = 0; i < G_N_ELEMENTS(lengths); i++) {
		nde_record *rec = g_ptr_array_index(snap, i);
		cr_expect(!g_strcmp0(rec->params, params[i]), "params of length %zu", lengths[i]);
		cr_expect_str_eq(rec->summary, "deconvolution");
		g_free(params[i]);
	}
	cr_expect_null(((nde_record *)g_ptr_array_index(snap, G_N_ELEMENTS(lengths)))->params);
	g_ptr_array_unref(snap);
}

/* Build a small catalogue the way a PCC/SPCC run leaves one in memory. */
static siril_catalogue *make_test_catalogue(gboolean with_spectra) {
	siril_catalogue *cat = siril_catalog_new(CAT_LOCAL_GAIA_XPSAMP);
	cat->center_ra = 123.456;
	cat->center_dec = -54.321;
	cat->radius = 42.5;
	cat->limitmag = 17.25;
	cat->phot = TRUE;
	cat->columns = (1 << CAT_FIELD_RA) | (1 << CAT_FIELD_DEC) |
	               (1 << CAT_FIELD_MAG) | (1 << CAT_FIELD_BMAG) |
	               (1 << CAT_FIELD_TEFF);
	cat->nbitems = 2;
	cat->cat_items = calloc(2, sizeof(cat_item));
	for (int i = 0; i < 2; i++) {
		cat_item *it = &cat->cat_items[i];
		it->ra = 123.4 + i * 0.01;
		it->dec = -54.3 - i * 0.01;
		it->pmra = 1.5 * (i + 1);
		it->pmdec = -0.75 * (i + 1);
		it->mag = 12.5f + i;
		it->bmag = 13.25f + i;
		it->e_mag = 0.01f;
		it->e_bmag = 0.02f;
		it->teff = 5500.0f + 100 * i;
		it->gaiasourceid = 4000000000000000000ULL + i;
		it->name = g_strdup_printf("star%d", i);
		it->included = TRUE;
	}
	if (with_spectra) {
		cat->columns |= 1 << CAT_FIELD_XPSAMP;
		cat->cat_items[0].xp_sampled = malloc(XPSAMPLED_LEN * sizeof(double));
		for (int k = 0; k < XPSAMPLED_LEN; k++)
			cat->cat_items[0].xp_sampled[k] = 0.5 * k + 0.125;
	}
	return cat;
}

/* An SPCC record's embedded star catalogue survives save → load: the file
 * is self-contained, so the recompute runs offline on any machine. */
Test(nde_persist, embedded_catalogue_roundtrip) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	gint64 rid = append_full("color.photometric_cc", 2,
	                         "catalog=102;spcc=1;auto_replay=1", "SPCC",
	                         NDE_TIER_A, NDE_SCOPE_LAYER, l->item_id, FALSE);
	cr_assert(rid > 0);
	nde_cat_register(rid, make_test_catalogue(TRUE));
	cr_assert(nde_cat_has(rid));

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);   /* purges the registry too */
	cr_assert(!nde_cat_has(rid), "attach must purge the catalogue registry");
	cr_assert_eq(load_flis(tmppath), 0);

	siril_catalogue *back = nde_cat_get_copy(rid);
	cr_assert_not_null(back, "the embedded catalogue must reload");
	cr_assert_eq(back->cat_index, CAT_LOCAL_GAIA_XPSAMP);
	cr_assert_float_eq(back->center_ra, 123.456, 1e-9);
	cr_assert_float_eq(back->center_dec, -54.321, 1e-9);
	cr_assert_float_eq(back->radius, 42.5, 1e-9);
	cr_assert_float_eq(back->limitmag, 17.25, 1e-9);
	cr_assert(back->phot);
	cr_assert(has_field(back, XPSAMP));
	cr_assert_eq(back->nbitems, 2);
	const cat_item *it = &back->cat_items[0];
	cr_assert_float_eq(it->ra, 123.4, 1e-9);
	cr_assert_float_eq(it->pmdec, -0.75, 1e-9);
	cr_assert_float_eq(it->mag, 12.5f, 1e-6);
	cr_assert_float_eq(it->bmag, 13.25f, 1e-6);
	cr_assert_float_eq(it->teff, 5500.0f, 1e-3);
	cr_assert_eq(it->gaiasourceid, 4000000000000000000ULL);
	cr_assert_str_eq(it->name, "star0");
	cr_assert_not_null(it->xp_sampled, "the flux spectrum must survive the trip");
	double expect[XPSAMPLED_LEN];
	for (int k = 0; k < XPSAMPLED_LEN; k++)
		expect[k] = 0.5 * k + 0.125;
	cr_assert(memcmp(it->xp_sampled, expect, sizeof(expect)) == 0,
	          "spectra must round-trip bit-exactly");
	cr_assert_null(back->cat_items[1].xp_sampled,
	               "a star without a spectrum must stay without one");
	siril_catalog_free(back);
}

Test(nde_persist, only_live_prefix_persists) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "base");
	append_full("a.a", 1, NULL, "a", NDE_TIER_B, NDE_SCOPE_LAYER, -1, FALSE);
	gint64 id2 = append_full("b.b", 1, NULL, "b", NDE_TIER_B, NDE_SCOPE_LAYER, -1, FALSE);
	nde_history_on_undo(id2);
	cr_assert_eq(nde_history_live_count(), 1);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);

	cr_assert_eq(nde_history_live_count(), 1, "dead tail must not be persisted");
	gint64 next_id = 0;
	GPtrArray *snap = nde_history_snapshot(&next_id);
	cr_assert_str_eq(((nde_record *)g_ptr_array_index(snap, 0))->op_id, "a.a");
	cr_assert_eq(next_id, 3, "the undone record's id must stay burned");
	g_ptr_array_unref(snap);
}

Test(nde_persist, tampered_layer_pixels_set_stale) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	append_full("a.a", 1, NULL, "a", NDE_TIER_B, NDE_SCOPE_LAYER, -1, FALSE);
	cr_assert_eq(save_flis(tmppath), 0);

	/* Rewrite one pixel of the layer HDU behind the history's back.  With
	 * no ICC HDU the layout is: 1 thumbnail, 2 FLIS_META, 3 layer. */
	int status = 0;
	fitsfile *fptr = NULL;
	fits_open_diskfile(&fptr, tmppath, READWRITE, &status);
	cr_assert_eq(status, 0);
	fits_movabs_hdu(fptr, 3, NULL, &status);
	float poked = 0.75f;
	fits_write_img(fptr, TFLOAT, 1, 1, &poked, &status);
	fits_close_file(fptr, &status);
	cr_assert_eq(status, 0);

	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);
	cr_assert_eq(nde_history_live_count(), 1, "records must load even when stale");
	cr_assert(nde_history_is_stale(), "externally modified pixels must mark the history stale");
}

static void reload(void) {
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);
}

/* The number of @key cards in the layer HDU (3: no ICC profile) */
static int count_cards(const char *key) {
	int status = 0, nkeys = 0, count = 0;
	fitsfile *fptr = NULL;
	fits_open_diskfile(&fptr, tmppath, READONLY, &status);
	fits_movabs_hdu(fptr, 3, NULL, &status);
	fits_get_hdrspace(fptr, &nkeys, NULL, &status);
	for (int i = 1; i <= nkeys; i++) {
		char name[FLEN_KEYWORD], value[FLEN_VALUE];
		fits_read_keyn(fptr, i, name, value, NULL, &status);
		count += !strcmp(name, key);
	}
	fits_close_file(fptr, &status);
	cr_assert_eq(status, 0);
	return count;
}

Test(nde_persist, a_second_session_is_not_an_outside_edit) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	append_full("a.a", 1, NULL, "a", NDE_TIER_B, NDE_SCOPE_LAYER, -1, FALSE);
	cr_assert_eq(save_flis(tmppath), 0);
	for (int session = 0; session < 3; session++) {
		reload();
		cr_assert(!nde_history_is_stale(), "session %d", session);
		flis_layer_t *l = com.uniq->layers->data;
		l->fit->fdata[5] += 0.125f;
		cr_assert_eq(save_flis(tmppath), 0);
	}
	reload();
	cr_assert(!nde_history_is_stale());
	const char *keys[] = { "FLIS_ID", "FLIS_TYPE", "EXTNAME", "PIXXH64" };
	for (int i = 0; i < 4; i++)
		cr_assert_eq(count_cards(keys[i]), 1, "%s", keys[i]);
}

/* The layers follow the compression settings while the baselines are always
 * lossless, and cfitsio mixes them up when one handle reads both.  Two layers
 * and masks, as the first image read may be right and the next one not. */
static void check_compressed_roundtrip(int type_index, int nch, int method, double quantization) {
	const gboolean is_float = type_index == 1;
	enum { W = 80, H = 60 };
	const size_t n = (size_t)W * H * nch;
	fits *in[2];
	float *want[2];
	for (int l = 0; l < 2; l++) {
		in[l] = NULL;
		cr_assert_eq(new_fit_image(&in[l], W, H, nch, is_float ? DATA_FLOAT : DATA_USHORT), 0);
		want[l] = malloc(n * sizeof(float));
		for (size_t i = 0; i < n; i++) {
			/* a slope and noise, so that cfitsio can quantise it */
			float v = 0.05f * (l + 1) + 0.1f * (i % W) / W + ((i * 7919 + l) % 1000) * 1e-5f;
			if (is_float)
				in[l]->fdata[i] = v;
			else
				in[l]->data[i] = (WORD)(v * USHRT_MAX_SINGLE + 0.5f);
			want[l][i] = is_float ? v : in[l]->data[i];
		}
		flis_layer_t *layer = flis_test_add_layer(in[l], l ? "top" : "base");
		in[l]->mask = calloc(1, sizeof(mask_t));
		in[l]->mask->bitpix = 32;
		in[l]->mask->data = malloc(W * H * sizeof(float));
		memcpy(in[l]->mask->data, is_float ? in[l]->fdata : want[l], W * H * sizeof(float));
		if (!is_float)
			for (size_t i = 0; i < W * H; i++)
				((float *)in[l]->mask->data)[i] /= USHRT_MAX_SINGLE;
		nde_checkpoint_baseline_ensure(in[l], layer->item_id);
		append_full("a.a", 1, NULL, "a", NDE_TIER_A, NDE_SCOPE_LAYER, layer->item_id, FALSE);
	}
	com.pref.comp.fits_enabled = TRUE;
	com.pref.comp.fits_method = method;
	com.pref.comp.fits_quantization = quantization;
	int rc = save_flis(tmppath);
	com.pref.comp.fits_enabled = FALSE;
	cr_assert_eq(rc, 0);

	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);
	cr_assert_eq(g_slist_length(com.uniq->layers), 2);
	/* A quantised pixel is within a fraction of the noise, 0.003 here */
	const float tol = quantization > 0. ? 1e-3f : 0.f;
	for (int l = 0; l < 2; l++) {
		fits *got = ((flis_layer_t *)g_slist_nth_data(com.uniq->layers, l))->fit;
		cr_assert_eq(got->type, is_float ? DATA_FLOAT : DATA_USHORT);
		cr_assert_not_null(got->mask);
		for (size_t i = 0; i < n; i++)
			cr_assert_float_eq(is_float ? got->fdata[i] : got->data[i], want[l][i], is_float ? tol : 0.f,
					"type %d, %d channels, method %d, q %g: layer %d, pixel %zu", type_index, nch, method, quantization, l, i);
		for (size_t i = 0; i < W * H; i++)
			cr_assert_float_eq(((float *)got->mask->data)[i], is_float ? want[l][i] : want[l][i] / USHRT_MAX_SINGLE,
					tol + 1e-7f, "mask of layer %d, pixel %zu", l, i);
		free(want[l]);
	}
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
}

Test(nde_persist, compressed_layers_round_trip_beside_lossless_baselines) {
	for (int type = 0; type < 2; type++)
		for (int nch = 1; nch <= 3; nch += 2) {
			check_compressed_roundtrip(type, nch, RICE_COMP, 16.);
			check_compressed_roundtrip(type, nch, GZIP1_COMP, 16.);
			check_compressed_roundtrip(type, nch, GZIP1_COMP, 0.);
			check_compressed_roundtrip(type, nch, GZIP2_COMP, 16.);
			check_compressed_roundtrip(type, nch, GZIP2_COMP, 0.);
		}
}

/* ---- NDE_BASE baseline persistence ------------------------ */

/* Build a float fits with a per-pixel ramp so bit-exactness is meaningful. */
static fits *ramp_float(int rx, int ry, int nch, float base) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, rx, ry, nch, DATA_FLOAT), 0);
	size_t n = (size_t)rx * ry * nch;
	for (size_t i = 0; i < n; i++)
		f->fdata[i] = base + (float)i * 3.1e-4f;
	return f;
}

static fits *ramp_ushort(int rx, int ry, int nch, WORD base) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, rx, ry, nch, DATA_USHORT), 0);
	size_t n = (size_t)rx * ry * nch;
	for (size_t i = 0; i < n; i++)
		f->data[i] = (WORD)(base + (WORD)(i * 13));
	return f;
}

/* Assert two float fits are pixel-identical. */
static void assert_float_exact(const fits *a, const fits *b) {
	cr_assert_not_null(a);
	cr_assert_not_null(b);
	cr_assert_eq(a->rx, b->rx);
	cr_assert_eq(a->ry, b->ry);
	cr_assert_eq(a->naxes[2], b->naxes[2]);
	cr_assert_eq(a->type, DATA_FLOAT);
	cr_assert_eq(b->type, DATA_FLOAT);
	size_t n = (size_t)a->rx * a->ry * a->naxes[2];
	for (size_t i = 0; i < n; i++)
		cr_assert_eq(a->fdata[i], b->fdata[i],
		             "float baseline pixel %zu: %g != %g", i, a->fdata[i], b->fdata[i]);
}

/* Decision 4: the baseline must round-trip LOSSLESSLY even when the user has
 * enabled (lossy) tile compression for ordinary layer HDUs. */
Test(nde_persist, baseline_lossless_under_user_compression) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(16, 16, 0.25f), "base");
	gint lid = l->item_id;
	fits *seed = ramp_float(16, 16, 1, 0.42f);
	nde_checkpoint_baseline_ensure(seed, lid);
	append_full("stretch.asinh", 1, "beta=5;offset=0", "Asinh",
	            NDE_TIER_A, NDE_SCOPE_LAYER, lid, FALSE);

	/* Lossy compression for the layer HDUs; the baseline must ignore it. */
	com.pref.comp.fits_enabled = TRUE;
	com.pref.comp.fits_method = 0;          /* RICE */
	com.pref.comp.fits_quantization = 16.0;
	int rc = save_flis(tmppath);
	com.pref.comp.fits_enabled = FALSE;
	cr_assert_eq(rc, 0);

	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);

	cr_assert(nde_checkpoint_baseline_exists(lid));
	fits *got = nde_state_release(nde_checkpoint_baseline_get(lid));
	/* Bit-exact despite fits_enabled — GZIP + quantize 0.0 on NDE_BASE. */
	assert_float_exact(got, seed);
	clearfits(got); free(got);
	clearfits(seed); free(seed);
}

/* ---- NDE_CKPT output-checkpoint persistence --------------- */

/* A pinned 8-bit mask travels as a 16-bit checkpoint, and only orig_bitpix
 * records that its content is really 8-bit — BITPIX cannot say so.  Without
 * FLIS_OBPX the reader inferred 16-bit and fits_to_mask rebuilt the wrong
 * depth, so a saved mask came back a different kind of mask from the one
 * saved. */
Test(nde_persist, an_eight_bit_checkpoint_reloads_as_eight_bit) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.5f), "base");
	gint lid = l->item_id;
	gint64 bid = append_full("mask.blur", 1, NULL, "Blur mask",
	                         NDE_TIER_A, NDE_SCOPE_LAYER, lid, FALSE);
	fits *post = ramp_ushort(8, 8, 1, 2000);
	post->orig_bitpix = BYTE_IMG;
	nde_checkpoint_output_store(post, bid, lid);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);

	fits *got = nde_state_release(nde_checkpoint_output_get(bid));
	cr_assert_not_null(got);
	cr_assert_eq(got->orig_bitpix, BYTE_IMG,
	             "an 8-bit mask must not come back as a 16-bit one");
	cr_assert_eq(memcmp(got->data, post->data, 64 * sizeof(WORD)), 0,
	             "its values must not be scaled again");
	clearfits(got); free(got);
	clearfits(post); free(post);
}

/* ---- input pins ---------------------------------------- */

Test(nde_persist, input_pins_round_trip) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "base");
	gint64 id = append_full("filters.gauss", 1, "sigma=2", "blur",
	                        NDE_TIER_A, NDE_SCOPE_LAYER, 1, TRUE);
	cr_assert_eq(id, 1);
	/* Reach into the live record: capture sites add pins before append, but
	 * the fixture appends first, so add through a snapshot-free path. */
	GPtrArray *live = nde_history_snapshot(NULL);
	cr_assert_eq(live->len, 1);
	g_ptr_array_unref(live);

	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup("filters.unsharp");
	rec->op_version = 1;
	rec->params = g_strdup("sigma=1;amount=0.5");
	rec->summary = g_strdup("unsharp");
	rec->tier = NDE_TIER_A;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = 1;
	rec->timestamp = nde_iso8601_now();
	rec->impl = nde_impl_string();
	nde_record_add_input(rec, "mask", 7, 3);
	nde_record_add_input(rec, "overlay", -2, 0);   /* 0 = that item's baseline */
	cr_assert(nde_history_append(rec) > 0);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);

	GPtrArray *snap = nde_history_snapshot(NULL);
	cr_assert_eq(snap->len, 2);
	const nde_record *plain = g_ptr_array_index(snap, 0);
	cr_assert_null(plain->inputs, "a record with no pins must load none");
	const nde_record *pinned = g_ptr_array_index(snap, 1);
	cr_assert_not_null(pinned->inputs);
	cr_assert_eq(pinned->inputs->len, 2);
	const nde_pin *m = nde_record_input(pinned, "mask");
	cr_assert_not_null(m);
	cr_assert_eq(m->item_id, 7);
	cr_assert_eq(m->record_id, 3);
	const nde_pin *o = nde_record_input(pinned, "overlay");
	cr_assert_not_null(o);
	cr_assert_eq(o->item_id, -2);
	cr_assert_eq(o->record_id, 0);
	cr_assert_null(nde_record_input(pinned, "nosuchrole"));
	g_ptr_array_unref(snap);
}

/* A layer's replay value is pixels AND its position, so the position has to
 * travel with the checkpoint — otherwise a geometry chain becomes a blocker
 * the moment the file is reopened. */
Test(nde_persist, baseline_layer_offset_round_trips) {
	flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.25f), "base");
	gint lid = l->item_id;
	fits *seed = ramp_float(8, 8, 1, 0.5f);
	/* Where the layer stands when the baseline is taken IS the baseline's
	 * position — there is nothing separate to record.  Seeded before the
	 * crop is recorded, as a capture site does: a baseline is the origin. */
	l->position_x = 17;
	l->position_y = 23;
	nde_checkpoint_baseline_ensure(seed, lid);
	append_full("geometry.crop", 1, "x=1;y=2;w=4;h=4", "crop", NDE_TIER_A,
	            NDE_SCOPE_CANVAS, lid, FALSE);

	cr_assert_eq(save_flis(tmppath), 0);
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	nde_checkpoint_purge();
	cr_assert(!nde_checkpoint_baseline_has_position(lid));

	cr_assert_eq(load_flis(tmppath), 0);
	gint x = 0, y = 0;
	cr_assert(nde_checkpoint_baseline_position(lid, &x, &y),
	          "the baseline's position must survive the save");
	cr_assert_eq(x, 17);
	cr_assert_eq(y, 23);
	clearfits(seed); free(seed);
}

/* cfitsio formats a numeric cell read as text to its display width, however
 * small the column's repeat count: a file whose SUMMARY column is numeric must
 * not overflow a buffer sized from that count. */
Test(nde_persist, a_numeric_column_where_text_belongs_is_safe) {
	flis_test_add_layer(flis_test_make_mono_fits(4, 4, 0.5f), "base");
	append_full("stretch.mtf", 1, "lo=0.1", "mtf", NDE_TIER_A,
	            NDE_SCOPE_LAYER, 1, FALSE);
	cr_assert_eq(save_flis(tmppath), 0);

	int status = 0, nhdus = 0;
	fitsfile *fptr = NULL;
	fits_open_diskfile(&fptr, tmppath, READWRITE, &status);
	fits_get_num_hdus(fptr, &nhdus, &status);
	cr_assert_eq(status, 0);
	gboolean crafted = FALSE;
	for (int h = 2; h <= nhdus && !crafted; h++) {
		char extname[FLEN_VALUE] = { 0 };
		fits_movabs_hdu(fptr, h, NULL, &status); status = 0;
		fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
		if (g_ascii_strcasecmp(extname, "FLIS_HIST"))
			continue;
		int col = 0;
		fits_get_colnum(fptr, CASEINSEN, "SUMMARY", &col, &status);
		fits_delete_col(fptr, col, &status);
		fits_insert_col(fptr, col, "SUMMARY", "1D", &status);
		double v = -1.2345678901234e-200;
		fits_write_col(fptr, TDOUBLE, col, 1, 1, 1, &v, &status);
		cr_assert_eq(status, 0, "fixture: %d", status);
		crafted = TRUE;
	}
	fits_close_file(fptr, &status);
	cr_assert(crafted);

	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
	cr_assert_eq(load_flis(tmppath), 0);
	GPtrArray *snap = nde_history_snapshot(NULL);
	cr_assert_not_null(snap);
	cr_assert_null(((nde_record *)g_ptr_array_index(snap, 0))->summary);
	g_ptr_array_unref(snap);
}
