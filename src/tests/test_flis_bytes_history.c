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
 * test_flis_bytes_history — an 8-bit image with steps in its history becomes a
 * layer.  WRITTEN AFTER THE FIX, by its author: the layer has the range of 16
 * bits, whatever is undone, redone, edited, saved and loaded afterwards.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define W 48
#define H 36
#define N (W * H)

static int value(int x, int y) { return 20 + (x * 5 + y * 3) % 200; }

static void setup(void) {
	session_begin(FALSE);
	com.pref.force_16bit = TRUE;
	long naxes[2] = { W, H };
	int status = 0;
	fitsfile *f;
	BYTE b[N];
	for (int i = 0; i < N; i++)
		b[i] = value(i % W, i / W);
	fits_create_file(&f, "picture.fit", &status);
	fits_create_img(f, BYTE_IMG, 2, naxes, &status);
	fits_write_img(f, TBYTE, 1, N, b, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0);
}
TestSuite(flis_bytes_history, .init = setup, .fini = session_end, .timeout = 60);

/* The layer is the picture turned as said, in 16 bits */
static void expect_layer(gboolean mx, gboolean my, const char *when) {
	int bad = 0;
	cr_assert_eq(gfit->type, DATA_USHORT, "%s", when);
	cr_expect_eq(gfit->orig_bitpix, USHORT_IMG, "%s: the depth is %d", when, gfit->orig_bitpix);
	for (int i = 0; i < N; i++)
		bad += gfit->data[i] != 257 * value(my ? W - 1 - i % W : i % W, mx ? H - 1 - i / W : i / W);
	cr_expect_eq(bad, 0, "%s: %d of %d pixels are wrong (the first is %d)", when, bad, N, gfit->data[0]);
}

static void expect_replay(const char *when) {
	com.script = TRUE;	/* waits for it */
	do_command("flis_replay_check");
	com.script = FALSE;
	const char *d = strstr(said->str, "max deviation ");
	cr_expect(d && g_ascii_strtod(d + strlen("max deviation "), NULL) == 0., "%s: %s", when, said->str);
}

static void edit(const char *command, gint64 id) {
	gchar *line = g_strdup_printf("%s %" G_GINT64_FORMAT, command, id);
	com.script = TRUE;	/* waits for it */
	DO(line);
	com.script = FALSE;
	g_free(line);
}

static void start(void) {
	DO("load picture.fit");
	DO("mirrorx");
	DO("mirrory");
	cr_assert_eq(gfit->orig_bitpix, BYTE_IMG, "setup: not an 8-bit image");
	DO("flis_promote");
	expect_layer(TRUE, TRUE, "promoted");
	expect_replay("promoted");
}

Test(flis_bytes_history, undo_and_redo) {
	start();
	undo_display_data(UNDO);
	expect_layer(TRUE, FALSE, "one step undone");
	expect_replay("one step undone");
	undo_display_data(UNDO);
	expect_layer(FALSE, FALSE, "both undone");
	undo_display_data(REDO);
	expect_layer(TRUE, FALSE, "one redone");
	expect_replay("one redone");
	undo_display_data(REDO);
	expect_layer(TRUE, TRUE, "both redone");
	expect_replay("both redone");
}

Test(flis_bytes_history, edit_save_and_load) {
	start();
	edit("flis_hist_delete", step_id("geometry.mirrorx"));
	expect_layer(FALSE, TRUE, "first step deleted");
	expect_replay("first step deleted");
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	expect_layer(FALSE, TRUE, "loaded");
	expect_replay("loaded");
	edit("flis_hist_delete", step_id("geometry.mirrory"));
	expect_layer(FALSE, FALSE, "all steps deleted");
}

Test(flis_bytes_history, the_conversion_stays) {
	start();
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_id("arith.precision"));
	com.script = TRUE;
	cr_expect_neq(do_command(line), CMD_OK, "a layer cannot have the range of 8 bits");
	com.script = FALSE;
	g_free(line);
	expect_layer(TRUE, TRUE, "refused");
}

Test(flis_bytes_history, no_step_without_a_history) {
	DO("load picture.fit");
	DO("flis_promote");
	expect_layer(FALSE, FALSE, "promoted");
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++)
		cr_expect_neq(strcmp(((nde_record *)a->pdata[i])->op_id, "arith.precision"), 0);
	if (a)
		g_ptr_array_unref(a);
}
