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

/* Only single images can be layered.  A sequence is made of plain images: one
 * that contains a FLIS file is neither created nor opened, no frame turns into
 * a layered image, and what is made from a sequence is never a FLIS. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <string.h>
#include <unistd.h>

#include "core/siril.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/processing.h"
#include "core/proto.h"
#include "io/conversion.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 16
#define H 12

static gchar *dir, *old_dir;

static void setup(void) {
	memset(&com, 0, sizeof(com));
	com.max_thread = 1;
	com.max_images = 1;
	com.headless = TRUE;
	com.pref.ext = g_strdup(".fit");
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.5;
	initialize_sequence(&com.seq, FALSE);
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-flisseq-XXXXXX", NULL);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
	gfit = calloc(1, sizeof(fits));
}

static void teardown(void) {
	close_sequence(FALSE);
	release_current_single();
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d)))
		g_unlink(name);
	if (d)
		g_dir_close(d);
	cr_assert_eq(g_chdir(old_dir), 0);
	g_rmdir(dir);
	g_free(dir);
	g_free(old_dir);
}

TestSuite(flis_sequence, .init = setup, .fini = teardown);

static void write_plain(const char *name) {
	fits *f = flis_test_make_mono_fits(W, H, 0.25f);
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* The preview of a mono FLIS is a readable image of the size of the frames,
 * so that nothing but its being a FLIS gets it refused */
static void write_flis(const char *name) {
	fits *old = gfit;
	cr_assert_null(com.uniq);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.5f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.75f), "top");
	uniq_set_active_layer(com.uniq, 0);
	cr_assert_eq(save_flis(name), 0);
	release_current_single();
	free(gfit);
	gfit = old;
	cr_assert(is_flis_file(name));
}

static void write_frames(int flis_index) {
	for (int i = 1; i <= 3; i++) {
		gchar *name = g_strdup_printf("s_%05d.fit", i);
		if (i == flis_index)
			write_flis(name);
		else
			write_plain(name);
		g_free(name);
	}
}

static void replace_by_flis(const char *name) {
	g_unlink(name);
	write_flis(name);
}

static gboolean exists(const char *name) {
	return g_file_test(name, G_FILE_TEST_EXISTS);
}

/* ---- creating ---- */

Test(flis_sequence, plain_frames_make_a_sequence) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_null(com.uniq);
}

Test(flis_sequence, a_flis_file_prevents_creation) {
	for (int i = 1; i <= 3; i++) {
		write_frames(i);
		cr_expect(!create_one_seq("s_", SEQ_REGULAR), "FLIS file %d", i);
		cr_expect(check_seq() != 0, "FLIS file %d", i);
		cr_expect(!exists("s_.seq"));
		for (int j = 1; j <= 3; j++) {
			gchar *name = g_strdup_printf("s_%05d.fit", j);
			g_unlink(name);
			g_free(name);
		}
	}
}

static int convert(gboolean link, sequence_type type) {
	struct _convert_data *args = calloc(1, sizeof(struct _convert_data));
	args->list = g_new0(gchar *, 3);
	args->list[0] = g_build_filename(dir, "a.fit", NULL);
	args->list[1] = g_build_filename(dir, "b.fit", NULL);
	args->total = 2;
	args->start = 1;
	args->destroot = strdup(type == SEQ_FITSEQ ? "out.fit" : "out_");
	args->output_type = type;
	args->make_link = link;
	cr_assert(reserve_thread());
	int retval = GPOINTER_TO_INT(convert_thread_worker(args));
	unreserve_thread();
	return retval;
}

Test(flis_sequence, converting_plain_images) {
	write_plain("a.fit");
	write_plain("b.fit");
	cr_expect_eq(convert(FALSE, SEQ_REGULAR), 0);
	cr_expect(exists("out_00001.fit") && exists("out_00002.fit"));
}

Test(flis_sequence, converting_a_flis_fails) {
	write_plain("a.fit");
	write_flis("b.fit");
	cr_expect_neq(convert(FALSE, SEQ_REGULAR), 0);
	cr_expect_neq(convert(TRUE, SEQ_REGULAR), 0, "link");
	cr_expect_neq(convert(FALSE, SEQ_FITSEQ), 0);
	cr_expect(!exists("out_00001.fit") && !exists("out_00002.fit") && !exists("out.fit"),
			"something was written");
	cr_expect(exists("a.fit") && is_flis_file("b.fit"));
}

/* ---- opening ---- */

Test(flis_sequence, opening_a_sequence_whose_file_became_a_flis) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	for (int known = 0; known < 2; known++) {
		cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
		if (known)	/* with the image size in the .seq file */
			writeseqfile(&com.seq);
		close_sequence(FALSE);
		com.seq.current = -1;
		replace_by_flis("s_00002.fit");
		cr_expect_eq(set_seq((gpointer)"s_"), TRUE);
		cr_expect(!sequence_is_loaded());
		cr_expect_null(com.uniq);
		cr_expect_null(load_sequence("s_", NULL));
		g_unlink("s_00002.fit");
		write_plain("s_00002.fit");
	}
}

/* ---- reading frames ---- */

Test(flis_sequence, no_frame_is_read_from_a_flis) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	replace_by_flis("s_00002.fit");

	fits f = { 0 };
	const rectangle area = { 1, 1, 4, 4 };
	cr_expect_neq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), 0);
	clearfits(&f);
	cr_expect_neq(seq_read_frame_part(&com.seq, 0, 1, &f, &area, FALSE, -1), 0);
	clearfits(&f);
	cr_expect_neq(seq_read_frame_metadata(&com.seq, 1, &f), 0);
	clearfits(&f);
	cr_expect_neq(seq_open_image(&com.seq, 1), 0);
	cr_expect_eq(seq_read_frame(&com.seq, 2, &f, FALSE, -1), 0, "the others still are");
	clearfits(&f);

	fits *shown = gfit;
	cr_expect_neq(seq_load_image(&com.seq, 1, TRUE), 0);
	cr_expect_eq(gfit, shown);
	cr_expect_null(com.uniq, "layers in a sequence");
	cr_expect(!is_current_image_flis());
}

/* ---- layers and output ---- */

Test(flis_sequence, a_frame_cannot_become_layered) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_assert_not_null(gfit->fdata);
	cr_expect_neq(flis_promote_from_gfit(NULL), 0);
	cr_expect_null(flis_layer_add(gfit, "layer"));
	cr_expect_neq(flis_save_document("frame.fit", TRUE), 0);
	cr_expect(!exists("frame.fit"));
	cr_expect_null(com.uniq);

	word[0] = "save"; word[1] = "frame"; word[2] = "-flis"; word[3] = NULL;
	cr_expect_neq(process_save(3), CMD_OK);
	cr_expect(!exists("frame.fit"));
	word[2] = NULL;
	cr_expect_eq(process_save(2), CMD_OK);
	cr_expect(exists("frame.fit") && !is_flis_file("frame.fit"));
}

/* A plain image made from the preview of a FLIS used to inherit its keywords,
 * and passed for a FLIS once saved */
Test(flis_sequence, a_plain_image_does_not_inherit_the_flis_keywords) {
	write_flis("doc.fit");
	fits f = { 0 };
	cr_assert_eq(readfits("doc.fit", &f, NULL, FALSE), 0);
	cr_assert_eq(savefits("plain.fit", &f), 0);
	clearfits(&f);
	cr_expect(!is_flis_file("plain.fit"));
	cr_assert_eq(readfits("doc.fit", gfit, NULL, FALSE), 0, "the FLIS itself still opens");
	cr_expect_eq(flis_layer_count(), 2);
	cr_expect_eq(com.uniq->canvas_w, W);
}
