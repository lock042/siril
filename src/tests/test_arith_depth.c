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
 * test_arith_depth — image arithmetic between an 8-bit and a 16-bit image.
 *
 * Decision of the maintainer (question 71: "An 8-bit operand in image
 * arithmetic counts at full brightness (255 = white) with 16-bit images"):
 * "OK, and the result is 16-bit".  This holds whichever of the two is the open
 * image.  So an 8-bit image with a 16-bit operand becomes what the same picture
 * in 16 bits (v * 257, both have white at the end of their range) gives with
 * this operand: calculated here, to one unit of 16 bits.  It is saved with 16
 * bits, undo gives the 8-bit image back, and the step gives the same when the
 * history is replayed.  Two 8-bit images give an 8-bit one, and with
 * set32bits everything has 32 bits, as before.  A layer is never 8-bit.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/masks.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

#define N (SW * SH)

static int picture8(int x, int y) { return 20 + (x * 5 + y * 3) % 200; }
static int operand(int i) { return 3000 + i * 37 % 9000; }
static int small(int i) { return 1 + i % 3; }
static int reference(int i) { return (int)floor(257. * picture8(i % SW, i / SW) * 0.5 + 1235.); }
#define FDIV_NORM 9000.

static void write_image(const char *name, int bitpix, int (*value)(int)) {
	long naxes[2] = { SW, SH };
	int status = 0;
	fitsfile *f;
	WORD w[N];
	for (int i = 0; i < N; i++)
		w[i] = value(i);
	g_unlink(name);
	fits_create_file(&f, name, &status);
	fits_create_img(f, bitpix, 2, naxes, &status);
	fits_write_img(f, TUSHORT, 1, N, w, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s cannot be written", name);
}
static int as8(int i) { return picture8(i % SW, i / SW); }
static int as16(int i) { return 257 * as8(i); }

static void setup(void) {
	session_begin(FALSE);
	com.pref.force_16bit = TRUE;	/* set16bits */
	write_image("p8.fit", BYTE_IMG, as8);
	write_image("p16.fit", USHORT_IMG, as16);
	write_image("operand.fit", USHORT_IMG, operand);
	write_image("small.fit", USHORT_IMG, small);
	write_image("reference.fit", USHORT_IMG, reference);
}
TestSuite(arith_depth, .init = setup, .fini = session_end, .timeout = 60);

/* The operations: @a is the open image in 16 bits, @i the pixel of the operand */
static double add(double a, int i) { return a + operand(i); }
static double sub(double a, int i) { return a - operand(i); }
static double mul(double a, int i) { return a * small(i); }
static double divide(double a, int i) { return a / small(i); }
static double divide_norm(double a, int i) { return a / operand(i) * FDIV_NORM; }
static double larger(double a, int i) { return MAX(a, operand(i)); }
static double match(double a, int i) { return a * 0.5 + 1235.; }

typedef struct { const char *command; double (*f)(double, int); } operation;
static const operation ops[] = {
	{ "iadd operand.fit", add },
	{ "isub operand.fit", sub },
	{ "imul small.fit", mul },
	{ "idiv small.fit", divide },
	{ "fdiv operand.fit 9000", divide_norm },
	{ "addmax operand.fit", larger },
	{ "linear_match reference.fit 0 1", match },
};
enum { ADD, SUB, MUL, DIV, FDIV, ADDMAX, LINEAR_MATCH };

/* What is expected: the picture, mirrored or not, with the operation or not */
static double wanted(const operation *o, gboolean mirrored, int i) {
	const int row = i / SW;
	const double a = 257. * picture8(i % SW, mirrored ? SH - 1 - row : row);
	return o ? CLAMP(o->f(a, i), 0., 65535.) : a;
}

static void expect16(const operation *o, gboolean mirrored, const char *when) {
	cr_assert_eq(gfit->type, DATA_USHORT, "%s: not an image of integers", when);
	cr_expect(gfit->bitpix == USHORT_IMG && gfit->orig_bitpix == USHORT_IMG, "%s: the depth is %d (of the file %d), expected 16 bits",
			when, gfit->bitpix, gfit->orig_bitpix);
	double worst = 0.;
	int at = 0;
	for (int i = 0; i < N; i++) {
		const double d = fabs(gfit->data[i] - wanted(o, mirrored, i));
		if (d > worst) {
			worst = d;
			at = i;
		}
	}
	cr_expect_leq(worst, 1.01, "%s: pixel %d is %d, expected %.1f", when, at, gfit->data[at], wanted(o, mirrored, at));
}

static void expect8(gboolean mirrored, const char *when) {
	cr_assert_eq(gfit->type, DATA_USHORT, "%s", when);
	cr_expect_eq(gfit->orig_bitpix, BYTE_IMG, "%s: the depth is %d, expected 8 bits", when, gfit->orig_bitpix);
	int bad = 0;
	for (int i = 0; i < N; i++)
		bad += gfit->data[i] != wanted(NULL, mirrored, i) / 257.;
	cr_expect_eq(bad, 0, "%s: %d of %d pixels are wrong", when, bad, N);
}

static void expect_file(const char *name, int bits, const operation *o, const char *when) {
	fitsfile *f;
	int status = 0, type = 0;
	WORD w[N];
	fits_open_file(&f, name, READONLY, &status);
	fits_get_img_equivtype(f, &type, &status);
	fits_read_img(f, TUSHORT, 1, N, NULL, w, NULL, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "%s: the file cannot be read", when);
	cr_expect_eq(type, bits, "%s: the file has the type %d, expected %d", when, type, bits);
	double worst = 0.;
	for (int i = 0; o && i < N; i++)
		worst = MAX(worst, fabs(w[i] - wanted(o, FALSE, i)));
	cr_expect_leq(worst, 1.01, "%s: the file is wrong by up to %.1f", when, worst);
}

/* ---- the result, the file, undo and redo --------------------------------- */

static void result(const char *image, int k) {
	const operation *o = &ops[k];
	const gboolean bytes = !strcmp(image, "p8.fit");
	DO("load %s", image);
	bytes ? expect8(FALSE, "setup") : expect16(NULL, FALSE, "setup");
	DO("%s", o->command);
	expect16(o, FALSE, o->command);
	DO("save out");
	expect_file("out.fit", USHORT_IMG, o, "saved");
	cr_expect_eq(undo_display_data(UNDO), 0);
	bytes ? expect8(FALSE, "undone") : expect16(NULL, FALSE, "undone");
	cr_expect_eq(undo_display_data(REDO), 0);
	expect16(o, FALSE, "redone");
	cr_expect_eq(undo_display_data(UNDO), 0);
	DO("save back");
	expect_file("back.fit", bytes ? BYTE_IMG : USHORT_IMG, NULL, "undone and saved");
}

/* An earlier step is deleted: the operation is made again from the history.  The
 * match is to the reference pixel by pixel, so there it is a negative and not a
 * mirror: both have a linear relation to the reference. */
static void replayed(const char *image, int k) {
	const operation *o = &ops[k];
	DO("load %s", image);
	const gboolean mirror = k != LINEAR_MATCH;
	DO(mirror ? "mirrorx" : "neg");
	DO("%s", o->command);
	expect16(o, mirror, "setup, or the result");
	DO("flis_hist_delete %" G_GINT64_FORMAT, step_of(mirror ? "geometry.mirrorx" : "arith.neg", -1, 1));
	expect16(o, FALSE, "made again without the step before it");
}

/* As a layer afterwards */
static void promoted(const char *image, int k) {
	const operation *o = &ops[k];
	DO("load %s", image);
	DO("%s", o->command);
	DO("flis_promote");
	expect16(o, FALSE, "promoted");
	com.script = TRUE;	/* waits for it */
	do_and_wait("flis_replay_check");
	com.script = FALSE;
	const char *d = strstr(said->str, "max deviation ");
	cr_expect(d && g_ascii_strtod(d + strlen("max deviation "), NULL) == 0., "%s", said->str);
}

#define OPERATION(name, k) \
	Test(arith_depth, name) { result("p8.fit", k); } \
	Test(arith_depth, name##_replayed) { replayed("p8.fit", k); } \
	Test(arith_depth, name##_then_a_layer) { promoted("p8.fit", k); } \
	Test(arith_depth, control_16_bits_##name) { result("p16.fit", k); } \
	Test(arith_depth, control_16_bits_##name##_replayed) { replayed("p16.fit", k); }

OPERATION(iadd, ADD)
OPERATION(isub, SUB)
OPERATION(imul, MUL)
OPERATION(idiv, DIV)
OPERATION(fdiv, FDIV)
OPERATION(addmax, ADDMAX)
OPERATION(linear_match, LINEAR_MATCH)

/* The part that the mask keeps is the old picture, in the range of 16 bits */
static void masked(const char *image) {
	DO("load %s", image);
	DO("mask_from_channel -channel=0 -bitdepth=32");
	cr_assert(gfit->mask && gfit->mask->bitpix == 32, "setup: no mask");
	float m[N];
	memcpy(m, gfit->mask->data, sizeof m);
	DO("iadd operand.fit -mask");
	cr_assert_eq(gfit->type, DATA_USHORT);
	cr_expect_eq(gfit->orig_bitpix, USHORT_IMG, "the depth is %d", gfit->orig_bitpix);
	double worst = 0.;
	for (int i = 0; i < N; i++)
		worst = MAX(worst, fabs(gfit->data[i] - (m[i] * wanted(&ops[ADD], FALSE, i) + (1. - m[i]) * wanted(NULL, FALSE, i))));
	cr_expect_leq(worst, 2.01, "wrong by up to %.1f", worst);
}
Test(arith_depth, iadd_with_a_mask) { masked("p8.fit"); }
Test(arith_depth, control_16_bits_iadd_with_a_mask) { masked("p16.fit"); }

/* ---- controls ------------------------------------------------------------ */

static int dark(int i) { return 3 + i % 30; }

/* Two 8-bit images: the result has 8 bits */
Test(arith_depth, control_both_have_8_bits) {
	write_image("dark.fit", BYTE_IMG, dark);
	const char *lines[] = { "iadd dark.fit", "isub dark.fit", "addmax dark.fit" };
	for (int k = 0; k < G_N_ELEMENTS(lines); k++) {
		DO("load p8.fit");
		DO("%s", lines[k]);
		cr_expect_eq(gfit->orig_bitpix, BYTE_IMG, "%s: the depth is %d", lines[k], gfit->orig_bitpix);
		int bad = 0;
		for (int i = 0; i < N; i++) {
			const int a = as8(i), b = dark(i);
			bad += gfit->data[i] != (k == 0 ? MIN(a + b, 255) : k == 1 ? MAX(a - b, 0) : MAX(a, b));
		}
		cr_expect_eq(bad, 0, "%s: %d pixels are wrong", lines[k], bad);
		DO("save out");
		expect_file("out.fit", BYTE_IMG, NULL, lines[k]);
	}
	const char *more[] = { "imul dark.fit", "idiv dark.fit", "fdiv dark.fit 20", "linear_match dark.fit 0 1" };
	for (int k = 0; k < G_N_ELEMENTS(more); k++) {
		DO("load p8.fit");
		DO("%s", more[k]);
		cr_expect_eq(gfit->orig_bitpix, BYTE_IMG, "%s: the depth is %d", more[k], gfit->orig_bitpix);
	}
}

/* The open image has 16 bits, the operand 8: 16 bits, v * 257 */
Test(arith_depth, control_the_operand_has_8_bits) {
	const char *lines[] = { "iadd p8.fit", "isub p8.fit", "addmax p8.fit" };
	for (int k = 0; k < G_N_ELEMENTS(lines); k++) {
		DO("load operand.fit");
		DO("%s", lines[k]);
		cr_expect_eq(gfit->orig_bitpix, USHORT_IMG, "%s: the depth is %d", lines[k], gfit->orig_bitpix);
		int bad = 0;
		for (int i = 0; i < N; i++) {
			const int a = operand(i), b = as16(i);
			bad += abs(gfit->data[i] - (k == 0 ? MIN(a + b, 65535) : k == 1 ? MAX(a - b, 0) : MAX(a, b))) > 1;
		}
		cr_expect_eq(bad, 0, "%s: %d pixels are wrong", lines[k], bad);
	}
}

/* set32bits: all of them are float, and so is the result */
Test(arith_depth, control_32_bits) {
	com.pref.force_16bit = FALSE;
	const char *images[] = { "p8.fit", "p16.fit" };
	for (int j = 0; j < 2; j++) {
		DO("load %s", images[j]);
		DO("iadd operand.fit");
		cr_assert_eq(gfit->type, DATA_FLOAT, "%s", images[j]);
		double worst = 0.;
		for (int i = 0; i < N; i++)
			worst = MAX(worst, fabs(gfit->fdata[i] - wanted(&ops[ADD], FALSE, i) / 65535.));
		cr_expect_leq(worst, 2e-6, "%s: wrong by up to %g", images[j], worst);
		DO("save out");
		expect_file("out.fit", FLOAT_IMG, NULL, images[j]);
	}
}

/* An 8-bit image that is a layer has 16 bits already */
Test(arith_depth, control_layer) {
	for (int k = 0; k < G_N_ELEMENTS(ops); k++) {
		DO("load p8.fit");
		DO("flis_promote");
		expect16(NULL, FALSE, "setup: a layer");
		DO("%s", ops[k].command);
		expect16(&ops[k], FALSE, ops[k].command);
		cr_expect_eq(undo_display_data(UNDO), 0);
		expect16(NULL, FALSE, "undone");
		DO("close");
	}
}
