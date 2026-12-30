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
 * test_undone_binning — a step that is deleted leaves nothing in the keywords,
 * also in an image that had none.
 *
 * Source of the expectations: NDE.rst: a step can be "edited, deleted or
 * reordered after the fact, with the image recomputed by replaying the log".
 * So after the deletion the image is as if the step had never been made: the
 * same size, the same binning, the same pixel size, the same row order.  The
 * expected values are those of the image before the step, or those that the
 * remaining steps give on the same image.
 *
 * An image that does not come from a file (the command "new", a stack, an image
 * of a Python script) has no binning, row order, Bayer pattern or camera name.
 * The control cases have one of them, or come from a file.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define W 48
#define H 36

typedef struct {
	unsigned int rx, ry, bin_x, bin_y;
	double size_x, size_y;
	char rows[FLEN_VALUE], bayer[FLEN_VALUE], camera[FLEN_VALUE];
} keys;

static void setup(void) { session_begin(TRUE); }
TestSuite(undone_binning, .init = setup, .fini = session_end, .timeout = 60);

/* Binning: 0 and 1 both mean "not binned".  Pixel size: 0 in a new image and
 * -999 in one from a file both mean "not known". */
static keys look(void) {
	const fkeywords *k = &gfit->keywords;
	keys r = { gfit->rx, gfit->ry, MAX(k->binning_x, 1), MAX(k->binning_y, 1), MAX(k->pixel_size_x, 0.), MAX(k->pixel_size_y, 0.) };
	g_strlcpy(r.rows, k->row_order, FLEN_VALUE);
	g_strlcpy(r.bayer, k->bayer_pattern, FLEN_VALUE);
	g_strlcpy(r.camera, k->instrume, FLEN_VALUE);
	return r;
}

static void expect_same(keys got, keys want, const char *when) {
	cr_expect(got.rx == want.rx && got.ry == want.ry, "%s: %ux%u, expected %ux%u", when, got.rx, got.ry, want.rx, want.ry);
	cr_expect(got.bin_x == want.bin_x && got.bin_y == want.bin_y, "%s: binning %ux%u, expected %ux%u", when, got.bin_x, got.bin_y, want.bin_x, want.bin_y);
	cr_expect(fabs(got.size_x - want.size_x) < 1e-4 && fabs(got.size_y - want.size_y) < 1e-4,
			"%s: pixels of %g x %g um, expected %g x %g", when, got.size_x, got.size_y, want.size_x, want.size_y);
	cr_expect_str_eq(got.rows, want.rows, "%s: row order '%s', expected '%s'", when, got.rows, want.rows);
	cr_expect_str_eq(got.bayer, want.bayer);
	cr_expect_str_eq(got.camera, want.camera);
}

typedef enum { FROM_NEW, FROM_NEW_CAMERA, FROM_FILE } origin;

static void open_new(origin from, double size, gboolean layered) {
	com.script = FALSE;		/* "new" is not for scripts */
	DO("new 48 36 1 made");
	com.script = TRUE;
	for (int i = 0; i < W * H; i++) {
		if (gfit->type == DATA_FLOAT)
			gfit->fdata[i] = 0.1f + 0.5f * i / (W * H);
		else
			gfit->data[i] = 5000 + 10 * i;
	}
	gfit->keywords.pixel_size_x = gfit->keywords.pixel_size_y = size;
	gfit->pixelkey = size > 0.;
	if (from == FROM_NEW_CAMERA)
		g_strlcpy(gfit->keywords.instrume, "camera", FLEN_VALUE);
	if (from == FROM_FILE) {
		DO("save made.fit");
		DO("load made.fit");
	} else {
		cr_assert_eq(gfit->keywords.binning_x, 0, "setup: the image has a binning");
		cr_assert_eq(gfit->keywords.row_order[0], '\0', "setup: the image has a row order");
	}
	if (layered)
		DO("flis_promote -name=A");
}

static void delete_step(const char *op) {
	gchar *line = g_strdup_printf("flis_hist_delete %ld", (long)step_id(op));
	DO(line);
	g_free(line);
}

/* @steps, then @deleted is taken out, with @want remaining */
static void run(origin from, double size, gboolean layered, gboolean reopened, gboolean real_size, const char *const *steps, const char *deleted, const char *const *want) {
	com.pref.binning_update = !real_size;	/* FALSE: the pixel size grows with the binning */
	open_new(from, size, layered);
	for (; *want; want++)
		DO(*want);
	keys expected = look();
	open_new(from, size, layered);
	for (; *steps; steps++)
		DO(*steps);
	keys before = look();
	cr_assert(memcmp(&before, &expected, sizeof(keys)), "setup: the step changes nothing");
	if (reopened) {
		DO("save doc.fit -flis");
		DO("load doc.fit");
		expect_same(look(), before, "opened again");
	}
	delete_step(deleted);
	expect_same(look(), expected, "after the deletion");
	/* and in the file that is written then */
	DO("save after.fit -fits");
	fits f = { 0 };
	cr_assert_eq(readfits("after.fit", &f, NULL, FALSE), 0);
	cr_expect_eq(MAX(f.keywords.binning_x, 1), expected.bin_x, "in the saved file: binning %u, expected %u", f.keywords.binning_x, expected.bin_x);
	clearfits(&f);
}

#define L(...) (const char *const[]) { __VA_ARGS__, NULL }
#define NOTHING (const char *const[]) { NULL }
#define CASES(name, layered, reopened) \
	Test(undone_binning, binning_##name) { run(FROM_NEW, 0., layered, reopened, FALSE, L("binxy 2"), "geometry.binning", NOTHING); } \
	Test(undone_binning, binning_with_pixel_size_##name) { run(FROM_NEW, 3.76, layered, reopened, TRUE, L("binxy 2"), "geometry.binning", NOTHING); } \
	Test(undone_binning, binning_then_another_step_##name) { run(FROM_NEW, 3.76, layered, reopened, TRUE, L("binxy 3", "fmul 0.5"), "geometry.binning", L("fmul 0.5")); } \
	Test(undone_binning, mirror_##name) { run(FROM_NEW, 0., layered, reopened, FALSE, L("mirrorx", "fmul 0.5"), "geometry.mirrorx", L("fmul 0.5")); } \
	Test(undone_binning, control_camera_name_##name) { run(FROM_NEW_CAMERA, 3.76, layered, reopened, TRUE, L("binxy 2"), "geometry.binning", NOTHING); } \
	Test(undone_binning, control_from_a_file_##name) { run(FROM_FILE, 3.76, layered, reopened, TRUE, L("binxy 2"), "geometry.binning", NOTHING); }

CASES(plain, FALSE, FALSE)
CASES(layered, TRUE, FALSE)
CASES(plain_reopened, FALSE, TRUE)
CASES(layered_reopened, TRUE, TRUE)

/* The first of two binnings stays: its result has a binning */
#define TWO(name, layered, reopened) \
	Test(undone_binning, name) { run(FROM_NEW, 3.76, layered, reopened, TRUE, L("binxy 2", "fmul 0.5", "binxy 3"), "geometry.binning", L("binxy 2", "fmul 0.5")); }
TWO(control_second_of_two_plain, FALSE, FALSE)
TWO(control_second_of_two_layered, TRUE, FALSE)
TWO(second_of_two_plain_reopened, FALSE, TRUE)
TWO(second_of_two_layered_reopened, TRUE, TRUE)
