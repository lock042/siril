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
 * test_flis_damaged — a layered file with damaged contents (audit findings
 * FMT-06, FMT-07 and FMT-09) does not crash the program.
 *
 * Expected: the file is refused, or it opens with a message and everything in
 * it is valid: an opacity is from 0 to 1 (help of flis_setopacity), a layer has
 * pixels and one or three channels.  Then it can be used, saved and checked.
 * More kinds of damage: _audit/fix/acceptance/batch5/t_damage.py.
 */

#include <math.h>
#include <stdio.h>

#include <criterion/criterion.h>
#include <fitsio.h>
#include <glib/gstdio.h>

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

static gchar *dir, *old_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	(void)color;
	fputs(msg, stdout);
	g_string_append(said, msg);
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
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = .9;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-dam-XXXXXX", NULL);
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

TestSuite(flis_damaged, .init = setup, .fini = teardown, .timeout = 60);

#define W 40
#define H 30

static void do_command(const char *line) {
	com.script = TRUE;
	int r = processcommand(line, TRUE);
	cr_assert_eq(r, 0, "setup: \"%s\" failed with %d", line, r);
}

static void write_image(const char *name, int nb) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, DATA_FLOAT), 0);
	for (int i = 0; i < W * H * nb; i++)
		f->fdata[i] = .1f + .0001f * i;
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* Two layers, A with three channels and B with one, and a history */
static fitsfile *good_file(void) {
	fitsfile *f = NULL;
	int status = 0;
	write_image("A.fit", 3);
	write_image("B.fit", 1);
	do_command("load A.fit");
	do_command("fmul 0.5");
	do_command("flis_addlayer B.fit -name=B");
	do_command("fmul 0.5");
	do_command("save doc -flis");
	do_command("close");
	cr_assert_eq(fits_open_diskfile(&f, "doc.fit", READWRITE, &status), 0);
	return f;
}

/* the n-th HDU, from 0, with this FLIS_TYPE or this name */
static void move_to(fitsfile *f, const char *kind, int n) {
	int nb = 0, status = 0;
	fits_get_num_hdus(f, &nb, &status);
	for (int i = 2; i <= nb; i++) {
		char type[FLEN_VALUE] = "", name[FLEN_VALUE] = "";
		status = 0;
		fits_movabs_hdu(f, i, NULL, &status);
		fits_read_key(f, TSTRING, "FLIS_TYPE", type, NULL, &status);
		status = 0;
		fits_read_key(f, TSTRING, "EXTNAME", name, NULL, &status);
		if ((!strcmp(type, kind) || !strcmp(name, kind)) && n-- == 0)
			return;
	}
	cr_assert_fail("setup: no %s in the file", kind);
}

static void close_file(fitsfile *f, int status) {
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the file could not be changed, error %d of cfitsio", status);
}

static void open_and_use(void) {
	g_string_truncate(said, 0);
	if (processcommand("load doc.fit", TRUE)) {
		cr_assert_neq(said->len, 0u);
		return;
	}
	int nb = 0;
	for (GSList *l = com.uniq->layers; l; l = l->next, nb++) {
		flis_layer_t *y = l->data;
		cr_assert(y->opacity >= 0. && y->opacity <= 1., "layer %s has the opacity %g", y->layer_name, y->opacity);
		cr_assert_not_null(y->fit);
		cr_assert(y->fit->rx > 0 && y->fit->ry > 0, "layer %s has no pixels", y->layer_name);
		cr_assert(y->fit->naxes[2] == 1 || y->fit->naxes[2] == 3, "layer %s has %ld channels", y->layer_name, y->fit->naxes[2]);
		cr_assert_not_null(y->fit->fdata);
	}
	cr_assert_gt(nb, 0);
	processcommand("flis_replay_check", TRUE);	/* may say that it cannot be done */
	cr_expect_eq(processcommand("save flat -fits", TRUE), 0, "the image cannot be saved");
	cr_expect_eq(processcommand("save again -flis", TRUE), 0, "the document cannot be saved");
	cr_expect_eq(processcommand("load again.fit", TRUE), 0, "the saved document cannot be opened");
}

static void opacity(float v, int row) {
	fitsfile *f = good_file();
	int status = 0, col = 0;
	move_to(f, "FLIS_META", 0);
	fits_get_colnum(f, CASEINSEN, "OPACITY", &col, &status);
	fits_write_col(f, TFLOAT, col, row, 1, 1, &v, &status);
	close_file(f, status);
	open_and_use();
}

static void shape(const char *kind, int n, int naxis, long a, long b, long c, long d) {
	fitsfile *f = good_file();
	int status = 0;
	long naxes[4] = { a, b, c, d };
	move_to(f, kind, n);
	if (!fits_is_compressed_image(f, &status)) {
		fits_resize_img(f, FLOAT_IMG, naxis, naxes, &status);
	} else {	/* the starting states are: another HDU at the end, with the same keywords of the document */
		int nb;
		char card[FLEN_CARD];
		GPtrArray *cards = g_ptr_array_new_with_free_func(g_free);
		fits_get_hdrspace(f, &nb, NULL, &status);
		for (int i = 1; i <= nb; i++) {
			fits_read_record(f, i, card, &status);
			if (g_str_has_prefix(card, "FLIS") || g_str_has_prefix(card, "NDE") || g_str_has_prefix(card, "EXTNAME") || g_str_has_prefix(card, "HIERARCH"))
				g_ptr_array_add(cards, g_strdup(card));
		}
		fits_delete_hdu(f, NULL, &status);
		fits_get_num_hdus(f, &nb, &status);
		fits_movabs_hdu(f, nb, NULL, &status);
		fits_create_img(f, FLOAT_IMG, naxis, naxes, &status);
		for (guint i = 0; i < cards->len; i++)
			fits_write_record(f, cards->pdata[i], &status);
		g_ptr_array_unref(cards);
	}
	close_file(f, status);
	open_and_use();
}

Test(flis_damaged, control_undamaged) {
	close_file(good_file(), 0);
	open_and_use();
	cr_assert_eq(g_slist_length(com.uniq->layers), 2u);
}
Test(flis_damaged, control_opacity) { opacity(.25f, 2); cr_assert_eq(g_slist_length(com.uniq->layers), 2u); }
Test(flis_damaged, opacity_nan) { opacity(NAN, 1); }
Test(flis_damaged, opacity_nan_of_the_second_layer) { opacity(NAN, 2); }
Test(flis_damaged, opacity_infinite) { opacity(INFINITY, 2); }
Test(flis_damaged, opacity_above_one) { opacity(7.5f, 2); }
Test(flis_damaged, opacity_negative) { opacity(-2.f, 2); }
Test(flis_damaged, layer_with_one_axis) { shape("LAYER", 0, 1, W, 0, 0, 0); }
Test(flis_damaged, layer_without_pixels) { shape("LAYER", 0, 0, 0, 0, 0, 0); }
Test(flis_damaged, layer_with_two_planes) { shape("LAYER", 0, 3, W, H, 2, 0); }
Test(flis_damaged, layer_with_four_planes) { shape("LAYER", 0, 3, W, H, 4, 0); }
Test(flis_damaged, layer_with_four_axes) { shape("LAYER", 0, 4, W, H, 3, 2); }
Test(flis_damaged, second_layer_with_one_axis) { shape("LAYER", 1, 1, W, 0, 0, 0); }
Test(flis_damaged, second_layer_without_pixels) { shape("LAYER", 1, 0, 0, 0, 0, 0); }
Test(flis_damaged, second_layer_with_two_planes) { shape("LAYER", 1, 3, W, H, 2, 0); }
Test(flis_damaged, second_layer_with_four_planes) { shape("LAYER", 1, 3, W, H, 4, 0); }
Test(flis_damaged, control_starting_state) { shape("NDE_BASE", 0, 3, W, H, 3, 0); cr_assert_eq(g_slist_length(com.uniq->layers), 2u); }
Test(flis_damaged, starting_state_with_four_planes) { shape("NDE_BASE", 0, 3, W, H, 4, 0); }
Test(flis_damaged, starting_state_with_two_planes) { shape("NDE_BASE", 0, 3, W, H, 2, 0); }
Test(flis_damaged, starting_state_with_one_axis) { shape("NDE_BASE", 0, 1, W, 0, 0, 0); }
Test(flis_damaged, starting_state_without_pixels) { shape("NDE_BASE", 0, 0, 0, 0, 0, 0); }
