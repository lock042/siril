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
 *
 * Siril is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Siril. If not, see <http://www.gnu.org/licenses/>.
 */

/* Undo and redo must restore everything the operations have changed, not only
 * the pixels. */

#include <criterion/criterion.h>
#include <stdlib.h>
#include <string.h>

#include "core/siril.h"
#include "core/undo.h"
#include "core/masks.h"
#include "algos/geometry.h"
#include "io/image_format_fits.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

static fits image;
static single uniq;

static void setup(void) {
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	com.pref.debayer.use_bayer_header = TRUE;
	com.max_thread = 1;
	gfit = &image;
	fits *fit = gfit;
	cr_assert_eq(new_fit_image(&fit, 8, 6, 1, DATA_USHORT), 0);
	for (int i = 0; i < 48; i++)
		gfit->data[i] = i;
	strcpy(gfit->keywords.bayer_pattern, "RGGB");
	strcpy(gfit->keywords.row_order, "TOP-DOWN");
	gfit->keywords.pixel_size_x = gfit->keywords.pixel_size_y = 3.76;
	gfit->keywords.binning_x = gfit->keywords.binning_y = 1;
	uniq.fit = gfit;
	uniq.nb_layers = 1;
	uniq.filename = "test";
	com.uniq = &uniq;
}

static void teardown(void) {
	undo_flush();
	clearfits(gfit);
	com.uniq = NULL;
	g_free(com.pref.swap_dir);
}

TestSuite(undo, .init = setup, .fini = teardown);

Test(undo, pattern) {
	char mirrored[FLEN_VALUE];
	cr_assert_eq(undo_save_state(gfit, "mirror"), 0);
	mirrory(gfit, FALSE);
	strcpy(mirrored, gfit->keywords.bayer_pattern);
	int offset = gfit->keywords.bayer_xoffset;
	cr_assert(strcmp(mirrored, "RGGB") || offset);

	undo_display_data(UNDO);
	cr_expect_eq(gfit->data[1], 1);
	cr_expect_str_eq(gfit->keywords.bayer_pattern, "RGGB");
	cr_expect_str_eq(gfit->keywords.row_order, "TOP-DOWN");
	cr_expect_eq(gfit->keywords.bayer_xoffset, 0);

	undo_display_data(REDO);
	cr_expect_eq(gfit->data[1], 6);
	cr_expect_str_eq(gfit->keywords.bayer_pattern, mirrored);
	cr_expect_eq(gfit->keywords.bayer_xoffset, offset);
}

Test(undo, binning) {
	com.pref.binning_update = FALSE;
	cr_assert_eq(undo_save_state(gfit, "binning"), 0);
	cr_assert_eq(fits_binning(gfit, 2, TRUE), 0);
	cr_assert_eq(gfit->rx, 4);
	cr_assert_float_eq(gfit->keywords.pixel_size_x, 7.52, 1e-6);

	undo_display_data(UNDO);
	cr_expect_eq(gfit->rx, 8);
	cr_expect_float_eq(gfit->keywords.pixel_size_x, 3.76, 1e-6);
	cr_expect_float_eq(gfit->keywords.pixel_size_y, 3.76, 1e-6);
	cr_expect_eq(gfit->keywords.binning_x, 1);
	cr_expect_eq(gfit->keywords.binning_y, 1);
}

Test(undo, mask) {
	cr_assert_eq(mask_create_test(gfit, 8), 0);
	cr_assert(gfit->mask_active);
	cr_assert_eq(undo_save_state(gfit, "clear"), 0);
	free_mask(gfit->mask);
	gfit->mask = NULL;
	set_mask_active(gfit, FALSE);

	undo_display_data(UNDO);
	cr_assert_not_null(gfit->mask);
	cr_expect(gfit->mask_active);
	undo_display_data(REDO);
	cr_expect_null(gfit->mask);
	cr_expect_not(gfit->mask_active);
}
