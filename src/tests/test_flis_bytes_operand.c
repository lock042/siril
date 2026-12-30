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
 */

/*
 * test_flis_bytes_operand — arithmetic between an 8-bit and a 16-bit image.
 * WRITTEN AFTER THE FIX, by its author: the result has 16 bits whichever of the
 * two is open, and is what comes out when the 8-bit one is saved with 16 bits
 * before; with undo, redo, a mask, history edits, and after saving.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/arithm.h"
#include "tests/command_session.h"

#define W 48
#define H 36
#define N (W * H)

static void image(const char *name, int bitpix, int factor, int a, int b, int offset) {
	long naxes[2] = { W, H };
	int status = 0;
	fitsfile *f;
	WORD p[N];
	for (int i = 0; i < N; i++)
		p[i] = (20 + ((i % W) * a + (i / W) * b) % 200) * factor + offset;
	fits_create_file(&f, name, &status);
	fits_create_img(f, bitpix, 2, naxes, &status);
	fits_write_img(f, TUSHORT, 1, N, p, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0);
}

static void setup(void) {
	session_begin(FALSE);
	com.pref.force_16bit = TRUE;
	image("bytes.fit", BYTE_IMG, 1, 5, 3, 0);
	image("twin.fit", USHORT_IMG, 257, 5, 3, 0);	/* the same picture */
	image("words.fit", USHORT_IMG, 200, 2, 7, 31);
	image("other.fit", BYTE_IMG, 1, 2, 7, 0);
}
TestSuite(flis_bytes_operand, .init = setup, .fini = session_end, .timeout = 120);

static const char *const OPS[] = { "iadd %s", "isub %s", "imul %s", "idiv %s", "fdiv %s 0.5",
	"addmax %s", "linear_match %s 0 1" };
static const char *const MASKED[] = { "iadd %s -mask", "isub %s -mask", "addmax %s -mask" };

static void run(const char *op, const char *operand) {
	gchar *line = g_strdup_printf(op, operand);
	DO(line);
	g_free(line);
}

static WORD *words(void) {
	cr_assert_eq(gfit->type, DATA_USHORT);
	return g_memdup2(gfit->data, N * sizeof(WORD));
}

static void expect(const WORD *want, int depth, const char *op, const char *when) {
	int bad = 0;
	cr_assert_eq(gfit->type, DATA_USHORT, "%s, %s", op, when);
	cr_expect_eq(gfit->orig_bitpix, depth, "%s, %s: the depth is %d", op, when, gfit->orig_bitpix);
	cr_expect_eq(gfit->bitpix, depth, "%s, %s: it would be saved with %d", op, when, gfit->bitpix);
	for (int i = 0; i < N; i++)
		bad += gfit->data[i] != want[i];
	cr_expect_eq(bad, 0, "%s, %s: %d of %d pixels are wrong (the first is %d, not %d)", op, when, bad, N,
			gfit->data[0], want[0]);
}

static void expect_replay(const char *op) {
	com.script = TRUE;	/* waits for it */
	do_command("flis_replay_check");
	com.script = FALSE;
	const char *d = strstr(said->str, "max deviation ");
	cr_expect(d && g_ascii_strtod(d + strlen("max deviation "), NULL) == 0., "%s: %s", op, said->str);
}

static void open_bytes(const char *op, const char *mask) {
	DO("load twin.fit");
	if (mask)
		DO(mask);
	run(op, "words.fit");
	WORD *want = words();
	DO("close");

	DO("load bytes.fit");
	if (mask)
		DO(mask);
	WORD *before = words();
	gfit->keywords.lo = 3;
	gfit->keywords.hi = 200;
	run(op, "words.fit");
	expect(want, USHORT_IMG, op, "done");
	cr_expect_eq(gfit->keywords.hi, 200 * 257, "%s: the limit is %d", op, gfit->keywords.hi);
	expect_replay(op);
	undo_display_data(UNDO);
	expect(before, BYTE_IMG, op, "undone");
	cr_expect_eq(gfit->keywords.lo, 3, "%s, undone: the limit is %d", op, gfit->keywords.lo);
	cr_expect_eq(gfit->keywords.hi, 200, "%s, undone: the limit is %d", op, gfit->keywords.hi);
	undo_display_data(REDO);
	expect(want, USHORT_IMG, op, "redone");
	cr_expect_eq(gfit->keywords.hi, 200 * 257, "%s, redone: the limit is %d", op, gfit->keywords.hi);
	expect_replay(op);
	if (!mask) {
		DO("save out");
		DO("close");
		DO("load out.fit");
		expect(want, USHORT_IMG, op, "saved and loaded");
	}
	DO("close");
	g_free(want);
	g_free(before);
}

Test(flis_bytes_operand, the_open_image_has_8_bits) {
	for (int i = 0; i < G_N_ELEMENTS(OPS); i++)
		open_bytes(OPS[i], NULL);
}

Test(flis_bytes_operand, with_a_mask) {
	for (int i = 0; i < G_N_ELEMENTS(MASKED); i++)
		open_bytes(MASKED[i], "mask_from_lum -filename=other.fit");
}

Test(flis_bytes_operand, the_operand_has_8_bits) {
	for (int i = 0; i < G_N_ELEMENTS(OPS); i++) {
		DO("load words.fit");
		run(OPS[i], "twin.fit");
		WORD *want = words();
		DO("close");
		DO("load words.fit");
		run(OPS[i], "bytes.fit");
		expect(want, USHORT_IMG, OPS[i], "done");
		DO("close");
		g_free(want);
	}
}

Test(flis_bytes_operand, both_have_8_bits) {
	for (int i = 0; i < G_N_ELEMENTS(OPS); i++) {
		DO("load bytes.fit");
		run(OPS[i], "other.fit");
		cr_expect_eq(gfit->orig_bitpix, BYTE_IMG, "%s: the depth is %d", OPS[i], gfit->orig_bitpix);
		for (int p = 0; p < N; p++)
			cr_assert_leq(gfit->data[p], 255, "%s: brighter than white", OPS[i]);
		DO("close");
	}
}

/* The step that widened the image is deleted: 8 bits again, but not in a layer */
static void delete_step(gboolean layer) {
	DO("load bytes.fit");
	WORD *want = words();
	run("iadd %s", "words.fit");
	if (layer) {
		DO("flis_promote");
		expect_replay("promoted");
		for (int i = 0; i < N; i++)
			want[i] *= 257;
	}
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_id("arith.imoper"));
	com.script = TRUE;	/* waits for it */
	DO(line);
	com.script = FALSE;
	g_free(line);
	expect(want, layer ? USHORT_IMG : BYTE_IMG, "iadd", "deleted");
	g_free(want);
}
Test(flis_bytes_operand, step_deleted) { delete_step(FALSE); }
Test(flis_bytes_operand, step_deleted_in_a_layer) { delete_step(TRUE); }

/* The limits of the display */
Test(flis_bytes_operand, limits) {
	static const int T[][6] = {	/* was and is an 8-bit image, before, after */
		{ TRUE, FALSE, 0, 255, 0, 65535 }, { TRUE, FALSE, 3, 200, 771, 51400 },
		{ TRUE, FALSE, 0, 65535, 0, 65535 }, { FALSE, TRUE, 771, 51400, 3, 200 },
		{ FALSE, TRUE, 0, 65535, 0, 255 }, { TRUE, TRUE, 3, 200, 3, 200 }, { FALSE, FALSE, 3, 200, 3, 200 } };
	for (int i = 0; i < G_N_ELEMENTS(T); i++) {
		WORD lo = T[i][2], hi = T[i][3];
		display_limits_follow(T[i][0], T[i][1], &lo, &hi);
		cr_expect(lo == T[i][4] && hi == T[i][5], "case %d: %d to %d", i, lo, hi);
	}
}
