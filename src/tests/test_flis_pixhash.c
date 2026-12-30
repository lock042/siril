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
 * test_flis_pixhash — a file whose pixels were changed by another program is
 * noticed, in files with the SHA-256 of the first builds and in those with its
 * faster successor; an unchanged one never is.
 *
 * Sources: NDE.rst, PIXHASH ("a per-layer-HDU SHA-256 of the raw in-memory
 * pixel buffer, checked on load. A mismatch — or hashes present on some layers
 * but not others — sets the history's stale flag", "skipped entirely when tile
 * compression is enabled"), and the maintainer's decision on its replacement:
 * the old ones are still checked, the next save leaves only the new one.
 *
 * The keyword and the value of the new hash are not known here.  A card that
 * holds 16 or more hexadecimal digits in a row is taken for a hash, one with 64
 * for the old one.  Files of the first builds are made here from a saved one:
 * hashes out, own SHA-256 in.
 */

#include <ctype.h>
#include <math.h>

#include <criterion/criterion.h>
#include <fitsio.h>

#include "core/nde/nde_history.h"
#include "core/op_descriptor.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 24
#define H 16
#define LAYERS 3

static char *dir, *path;

static void setup(void) {
	flis_test_init_com();
	dir = g_dir_make_tmp("flis-pixhash-XXXXXX", NULL);
	path = g_build_filename(dir, "test.fit", NULL);
}

static void teardown(void) {
	nde_history_attach(NULL);
	g_unlink(path);
	g_rmdir(dir);
	flis_test_cleanup_com();
}

TestSuite(flis_pixhash, .init = setup, .fini = teardown);

/* ---- documents ---------------------------------------------------------- */

typedef struct { int nb; data_type type; } kind;
static const kind kinds[] = { { 1, DATA_FLOAT }, { 3, DATA_FLOAT }, { 1, DATA_USHORT }, { 3, DATA_USHORT } };

static const char *kind_name(kind k) {
	return k.nb == 3 ? k.type == DATA_FLOAT ? "RGB, 32 bits" : "RGB, 16 bits" : k.type == DATA_FLOAT ? "mono, 32 bits" : "mono, 16 bits";
}

/* all pixels of a document are different */
static double value(int layer, int i) {
	return (layer * 1200 + i + 100) / 4000.;
}

static gsize bytes_of(const fits *f) {
	return f->rx * f->ry * f->naxes[2] * (f->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD));
}
static void *buffer_of(const fits *f) {
	return f->type == DATA_FLOAT ? (void *)f->fdata : (void *)f->data;
}

static void close_document(void) {
	flis_free_layers(com.uniq);
	nde_history_attach(NULL);
}

static fits *image(kind k, int layer) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, k.nb, k.type), 0);
	for (int i = 0; i < W * H * k.nb; i++)
		if (k.type == DATA_FLOAT)
			f->fdata[i] = value(layer, i);
		else
			f->data[i] = (WORD)(value(layer, i) * 65535.);
	return f;
}

static void add_step(void) {
	nde_record *rec = nde_record_new();
	rec->op_id = g_strdup("a.a");
	rec->op_version = 1;
	rec->summary = g_strdup("a");
	rec->tier = NDE_TIER_B;
	rec->scope = NDE_SCOPE_LAYER;
	rec->target_item_id = -1;
	nde_history_append(rec);
}

static void new_document(kind k, int layers) {
	close_document();
	for (int l = 0; l < layers; l++)
		cr_assert(flis_test_add_layer(image(k, l), "layer"));
	add_step();
}

static gchar *sha[LAYERS];	/* of the layers as they were saved last, by their order in the file */

static void save(void) {
	int l = 0;
	for (GSList *q = com.uniq->layers; q; q = q->next, l++) {
		const fits *f = ((flis_layer_t *)q->data)->fit;
		g_free(sha[l]);
		sha[l] = g_compute_checksum_for_data(G_CHECKSUM_SHA256, buffer_of(f), bytes_of(f));
	}
	cr_assert_eq(save_flis(path), 0);
}

static gboolean stale_after_load(void) {
	close_document();
	cr_assert_eq(load_flis(path), 0);
	cr_assert_eq(nde_history_live_count(), 1, "setup: the history was not read");
	return nde_history_is_stale();
}

/* ---- the file, seen from outside ---------------------------------------- */

static fitsfile *file_open(int mode) {
	int status = 0;
	fitsfile *f = NULL;
	fits_open_diskfile(&f, path, mode, &status);
	cr_assert_eq(status, 0);
	return f;
}

static void file_close(fitsfile *f, int status) {
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: cfitsio error %d", status);
}

/* the HDU of the @layer-th layer from the bottom */
static void go_to_layer(fitsfile *f, int layer) {
	int n = 0;
	fits_get_num_hdus(f, &n, &(int){ 0 });
	for (int i = 1; i <= n; i++) {
		int status = 0;
		char type[FLEN_VALUE];
		fits_movabs_hdu(f, i, NULL, &status);
		if (!fits_read_key(f, TSTRING, "FLIS_TYPE", type, NULL, &status) && !strcmp(type, "LAYER") && layer-- == 0)
			return;
	}
	cr_assert_fail("setup: the file has no such layer");
}

/* The most hexadecimal digits in a row in the value of a card */
static int hex_digits(const char *card) {
	int n = 0, best = 0;
	if (strncmp(card + 8, "= ", 2))
		return 0;
	for (const char *p = card + 10; *p && *p != '/'; p++) {
		n = isxdigit(*p) ? n + 1 : 0;
		best = MAX(best, n);
	}
	return best;
}

/* The place of the n-th hash card in the current HDU, or 0 */
static int find_hash(fitsfile *f, int n, char *card) {
	int keys = 0, status = 0;
	fits_get_hdrspace(f, &keys, NULL, &status);
	for (int i = 1; i <= keys; i++)
		if (!fits_read_record(f, i, card, &status) && hex_digits(card) >= 16 && n-- == 0)
			return i;
	return 0;
}

static void remove_hashes(fitsfile *f, int *status) {
	char card[FLEN_CARD];
	for (int i; (i = find_hash(f, 0, card)); )
		fits_delete_record(f, i, status);
}

static void old_card(char *card, const char *hash) {
	g_snprintf(card, FLEN_CARD, "PIXHASH = '%s'", hash);
}

enum {
	NEW,		/* as this build saves it */
	OLD,		/* as the first builds did */
	DOUBLED,	/* theirs saved again: with the cards, and the hash, of the session before (FMT-02) */
	CARRIED,	/* a file of this build, changed and saved again by an older one, which keeps the
				 * card it does not know, before its own ones, with the hash of the former pixels */
	N_STYLES
};
static const char *style_name[] = { "new file", "old file", "old file with doubled cards", "new file saved by an older build" };

/* Gives the just saved @layer the header that another build writes.
 * @former: a hash card that is right for other pixels. */
static void restyle(int layer, int style, const char *former) {
	if (style == NEW)
		return;
	int status = 0, keys, at;
	char card[FLEN_CARD], id[FLEN_CARD];
	fitsfile *f = file_open(READWRITE);
	go_to_layer(f, layer);
	remove_hashes(f, &status);
	if (style != OLD) {
		fits_read_card(f, "FLIS_ID", id, &status);
		fits_get_hdrpos(f, &keys, &at, &status);
		fits_insert_record(f, --at, style == DOUBLED ? id : former, &status);
		if (style == DOUBLED) {
			old_card(card, "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef");
			fits_insert_record(f, at + 1, card, &status);
		}
	}
	old_card(card, sha[layer]);
	fits_write_record(f, card, &status);
	file_close(f, status);
}

/* ---- changes that another program makes --------------------------------- */

typedef struct { const char *name; int step; } change;	/* step: what is exchanged, in pixels; else see change_layer() */
enum { LAST_BIT = -1, MIRROR_ROWS = -2, MIRROR_COLUMNS = -3, CHANNELS = -4, LAST_PIXEL = -5, ADD_ONE_TAKE_ONE = -6, ZERO = -7 };
static const change changes[] = {
	{ "the last bit of one pixel", LAST_BIT }, { "the last pixel", LAST_PIXEL }, { "rows mirrored", MIRROR_ROWS },
	{ "columns mirrored", MIRROR_COLUMNS }, { "channels exchanged", CHANNELS }, { "two neighbours exchanged", 1 },
	{ "two groups of 2 exchanged", 2 }, { "two groups of 4 exchanged", 4 }, { "two groups of 8 exchanged", 8 }, { "two groups of 16 exchanged", 16 },
	{ "one pixel up, another down", ADD_ONE_TAKE_ONE }, { "all zero", ZERO },
};

static void change_layer(int layer, kind k, int what) {
	const int n = W * H * k.nb, type = k.type == DATA_FLOAT ? TFLOAT : TUSHORT, size = k.type == DATA_FLOAT ? 4 : 2;
	int status = 0;
	char *a = g_malloc(n * size), *b = g_malloc(n * size);
	fitsfile *f = file_open(READWRITE);
	go_to_layer(f, layer);
	fits_read_img(f, type, 1, n, NULL, a, NULL, &status);
	memcpy(b, a, n * size);
	for (int i = 0; i < n; i++) {
		int x = i % W, y = i / W % H, c = i / (W * H), from = i;
		if (what == MIRROR_ROWS)
			from = c * W * H + (H - 1 - y) * W + x;
		else if (what == MIRROR_COLUMNS)
			from = i - x + W - 1 - x;
		else if (what == CHANNELS)
			from = i + (c == 0 ? 2 : c == 2 ? -2 : 0) * W * H;
		else if (what > 0 && i < 2 * what)
			from = i < what ? i + what : i - what;
		memcpy(b + i * size, a + from * size, size);
	}
	if (what == ZERO)
		memset(b, 0, n * size);
	if (what == LAST_BIT)
		b[(n / 2) * size] ^= 1;	/* cfitsio takes the numbers of this machine; any byte is good */
	if (what == LAST_PIXEL || what == ADD_ONE_TAKE_ONE)
		b[(n - 1) * size] ^= 1;
	if (what == ADD_ONE_TAKE_ONE)
		b[(n - 2) * size] ^= 1;
	cr_assert(memcmp(a, b, n * size), "setup: nothing is changed");
	fits_write_img(f, type, 1, n, b, &status);
	file_close(f, status);
	g_free(a);
	g_free(b);
}

/* The hash card that this build writes for other pixels */
static void former_card(kind k, int layers, char *card) {
	new_document(k, layers);
	memset(buffer_of(((flis_layer_t *)com.uniq->layers->data)->fit), 0, W * H * sizeof(WORD));
	save();
	fitsfile *f = file_open(READONLY);
	go_to_layer(f, 0);
	cr_assert(find_hash(f, 0, card), "no checksum is recognized in a saved layer");
	file_close(f, 0);
}

/* Every kind of image in every style: unchanged, then with each change */
static void check_style(int style) {
	for (int i = 0; i < G_N_ELEMENTS(kinds); i++) {
		kind k = kinds[i];
		char former[FLEN_CARD];
		former_card(k, 2, former);
		for (int c = -1; c < (int)G_N_ELEMENTS(changes); c++) {
			if (c >= 0 && changes[c].step == CHANNELS && k.nb == 1)
				continue;
			new_document(k, 2);
			save();
			for (int l = 0; l < 2; l++)
				restyle(l, style, former);
			if (c >= 0)
				change_layer(c % 2, k, changes[c].step);
			gboolean stale = stale_after_load();
			if (c < 0)
				cr_expect(!stale, "%s, %s: reported, but nothing was changed", style_name[style], kind_name(k));
			else
				cr_expect(stale, "%s, %s: %s in layer %d, not reported", style_name[style], kind_name(k), changes[c].name, c % 2);
		}
	}
}
Test(flis_pixhash, new_files) { check_style(NEW); }
Test(flis_pixhash, old_files) { check_style(OLD); }
Test(flis_pixhash, old_files_with_doubled_cards) { check_style(DOUBLED); }
Test(flis_pixhash, new_files_saved_by_an_older_build) { check_style(CARRIED); }

/* The images of two layers are exchanged, and nothing else */
Test(flis_pixhash, two_layers_exchanged) {
	for (int style = 0; style < N_STYLES; style++) {
		kind k = kinds[0];
		char former[FLEN_CARD];
		former_card(k, 2, former);
		new_document(k, 2);
		save();
		for (int l = 0; l < 2; l++)
			restyle(l, style, former);
		int status = 0;
		float px[2][W * H];
		fitsfile *f = file_open(READWRITE);
		for (int l = 0; l < 2; l++) {
			go_to_layer(f, l);
			fits_read_img(f, TFLOAT, 1, W * H, NULL, px[l], NULL, &status);
		}
		for (int l = 0; l < 2; l++) {
			go_to_layer(f, l);
			fits_write_img(f, TFLOAT, 1, W * H, px[!l], &status);
		}
		file_close(f, status);
		cr_expect(stale_after_load(), "%s: not reported", style_name[style]);
	}
}

/* What is in the header of @layer: how many hashes, how many of them old */
static void count_hashes(int layer, int *all, int *old) {
	char card[FLEN_CARD];
	fitsfile *f = file_open(READONLY);
	go_to_layer(f, layer);
	for (*all = *old = 0; find_hash(f, *all, card); (*all)++)
		*old += hex_digits(card) == 64;
	file_close(f, 0);
}

/* After a save each layer has one hash, and it is not an old one, whatever the
 * file had before; and it is right. */
Test(flis_pixhash, a_save_leaves_only_the_new_one) {
	for (int style = 0; style < N_STYLES; style++)
		for (int i = 0; i < G_N_ELEMENTS(kinds); i++) {
			char former[FLEN_CARD];
			former_card(kinds[i], 2, former);
			new_document(kinds[i], 2);
			save();
			for (int l = 0; l < 2; l++)
				restyle(l, style, former);
			cr_expect(!stale_after_load());
			save();
			for (int l = 0; l < 2; l++) {
				int all, old;
				count_hashes(l, &all, &old);
				cr_expect_eq(all, 1, "%s, %s: layer %d has %d hashes after a save", style_name[style], kind_name(kinds[i]), l, all);
				cr_expect_eq(old, 0, "%s, %s: layer %d has %d SHA-256 after a save", style_name[style], kind_name(kinds[i]), l, old);
			}
			cr_expect(!stale_after_load(), "%s, %s: reported after a save", style_name[style], kind_name(kinds[i]));
			save();
			change_layer(1, kinds[i], LAST_BIT);
			cr_expect(stale_after_load(), "%s, %s: a change after a save is not reported", style_name[style], kind_name(kinds[i]));
		}
}

/* Several sessions that change the image are no outside edit, for a file that
 * began as an old one either. */
Test(flis_pixhash, sessions) {
	for (int style = NEW; style <= DOUBLED; style++) {
		new_document(kinds[1], 2);
		save();
		for (int l = 0; l < 2; l++)
			restyle(l, style, NULL);
		for (int session = 0; session < 4; session++) {
			cr_expect(!stale_after_load(), "%s, session %d: reported", style_name[style], session);
			((flis_layer_t *)com.uniq->layers->data)->fit->fdata[5] += 0.125f;
			save();
		}
	}
}

/* Three layers of which some have no hash: "hashes present on some layers but
 * not others" is an outside edit.  None at all is not.  A change is reported
 * wherever it is, as long as there is a hash somewhere. */
Test(flis_pixhash, only_some_layers_have_a_hash) {
	kind k = kinds[1];
	for (int style = NEW; style <= DOUBLED; style++)
		for (int without = 0; without < 1 << LAYERS; without++)
			for (int changed = -1; changed < LAYERS; changed++) {
				new_document(k, LAYERS);
				save();
				for (int l = 0; l < LAYERS; l++) {
					restyle(l, style, NULL);
					if (without >> l & 1) {
						int status = 0;
						fitsfile *f = file_open(READWRITE);
						go_to_layer(f, l);
						remove_hashes(f, &status);
						file_close(f, status);
					}
				}
				if (changed >= 0)
					change_layer(changed, k, MIRROR_ROWS);
				gboolean want = without == 7 ? FALSE : without || changed >= 0;
				cr_expect_eq(stale_after_load(), want, "%s, layers without a hash: %d, changed: %d: %sreported", style_name[style], without, changed, want ? "not " : "");
			}
}

/* Old and new ones side by side, each right: not an outside edit */
Test(flis_pixhash, layers_of_different_builds) {
	kind k = kinds[1];
	for (int old = 1; old < (1 << LAYERS) - 1; old++)
		for (int changed = -1; changed < LAYERS; changed++) {
			new_document(k, LAYERS);
			save();
			for (int l = 0; l < LAYERS; l++)
				restyle(l, old >> l & 1 ? OLD : NEW, NULL);
			if (changed >= 0)
				change_layer(changed, k, LAST_BIT);
			cr_expect_eq(stale_after_load(), changed >= 0, "old: %d, changed: %d", old, changed);
		}
}

/* Hashes that cannot be right are not taken for right ones. */
Test(flis_pixhash, damaged_hashes) {
	const char *const values[] = { "''", "'0'", "'xyz'", "0", NULL };	/* NULL: the right form, all digits 0 */
	for (int i = 0; i < G_N_ELEMENTS(values); i++) {
		new_document(kinds[0], 1);
		save();
		int status = 0;
		char card[FLEN_CARD], with[FLEN_CARD];
		fitsfile *f = file_open(READWRITE);
		go_to_layer(f, 0);
		int at = find_hash(f, 0, card);
		cr_assert(at);
		g_strlcpy(with, card, sizeof with);
		if (values[i])
			g_snprintf(with, sizeof with, "%.10s%s", card, values[i]);
		else
			for (char *p = with + 10; *p && *p != '/'; p++)
				if (isxdigit(*p) && (isxdigit(p[1]) || isxdigit(p[-1])))
					*p = '0';
		fits_modify_record(f, at, with, &status);
		file_close(f, status);
		close_document();
		cr_assert_eq(load_flis(path), 0, "the file cannot be opened");
		if (!values[i])
			cr_expect(nde_history_is_stale(), "a wrong hash is accepted");
	}
}

/* NDE.rst: compressed files have none and are not reported, also when the
 * image came from a file that had one. */
Test(flis_pixhash, compressed_files) {
	for (int style = NEW; style <= DOUBLED; style++)
		for (int i = 0; i < G_N_ELEMENTS(kinds); i++) {
			new_document(kinds[i], 2);
			save();
			for (int l = 0; l < 2; l++)
				restyle(l, style, NULL);
			cr_expect(!stale_after_load());
			com.pref.comp.fits_enabled = TRUE;
			com.pref.comp.fits_method = 0;
			com.pref.comp.fits_quantization = 16.;
			save();
			com.pref.comp.fits_enabled = FALSE;
			for (int l = 0; l < 2; l++) {
				int all, old;
				count_hashes(l, &all, &old);
				cr_expect_eq(all, 0, "%s, %s: a compressed layer has %d hashes", style_name[style], kind_name(kinds[i]), all);
			}
			cr_expect(!stale_after_load(), "%s, %s: a compressed file is reported", style_name[style], kind_name(kinds[i]));
			save();	/* and uncompressed again */
			cr_expect(!stale_after_load());
			save();
			change_layer(0, kinds[i], LAST_BIT);
			cr_expect(stale_after_load(), "%s, %s: a change is not reported in a file that was compressed", style_name[style], kind_name(kinds[i]));
		}
}

/* Numbers that are equal but not alike, and none at all, are no change */
Test(flis_pixhash, special_values) {
	for (int style = NEW; style <= DOUBLED; style++) {
		new_document(kinds[0], 1);
		float *px = ((flis_layer_t *)com.uniq->layers->data)->fit->fdata;
		px[0] = -0.f;
		px[1] = 0.f;
		px[2] = 1e-42f;
		px[3] = INFINITY;
		px[4] = -3.f;
		px[5] = 70000.f;
		save();
		restyle(0, style, NULL);
		cr_expect(!stale_after_load(), "%s: reported, but nothing was changed", style_name[style]);
	}
}

/* Sizes that are no multiple of what a fast hash takes at once: the last
 * pixels count as well. */
Test(flis_pixhash, every_size) {
	for (int w = 1; w <= 40; w++)
		for (int changed = 0; changed < 2; changed++) {
			close_document();
			fits *f = NULL;
			cr_assert_eq(new_fit_image(&f, w, 1, 1, DATA_USHORT), 0);
			for (int i = 0; i < w; i++)
				f->data[i] = 1000 + 7 * i;
			flis_test_add_layer(f, "layer");
			add_step();
			save();
			if (changed) {
				int status = 0;
				WORD other = 1;
				fitsfile *q = file_open(READWRITE);
				go_to_layer(q, 0);
				fits_write_img(q, TUSHORT, w, 1, &other, &status);
				file_close(q, status);
			}
			cr_expect_eq(stale_after_load(), changed, "%d pixels", w);
		}
}

/* Without a history there is nothing that could be out of step. */
Test(flis_pixhash, no_history) {
	new_document(kinds[0], 2);
	nde_history_attach(NULL);
	save();
	change_layer(0, kinds[0], LAST_BIT);
	close_document();
	cr_assert_eq(load_flis(path), 0);
	cr_assert(!nde_history_is_stale());
}
