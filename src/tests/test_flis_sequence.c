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

/* Only single images can be layered.  A sequence is made of plain images: no
 * conversion puts a FLIS file in one, a frame found to be one when it is selected
 * is excluded from the sequence and not displayed, no frame turns into a layered
 * image, and what is made from a sequence is never a FLIS.
 *
 * Where the expectations come from:
 * [D] the maintainer's decision: the frame is unselected and Siril refuses to switch
 *     to it. Nothing is removed or renumbered, because a script may be using the
 *     indices of the frames; the others can still be processed.
 * [S] what Siril does with a plain image in the same situation, for instance the
 *     reference is never left on a frame that gets excluded if another is included
 *     (exclude_include_single_frame(), select_unselect()).
 * [F] siril-contrib-doc, FLIS.rst, "Sequences are FLIS-free". */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <string.h>
#include <unistd.h>

#include "core/siril.h"
#include "algos/siril_random.h"
#include "algos/statistics.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/proto.h"
#include "core/sequence_filtering.h"
#include "io/conversion.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"
#include "registration/mpp.h"
#include "registration/mpp/mpp_frames.h"
#include "stacking/stacking.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 16
#define HEIGHT 12

static gchar *dir, *old_dir;
static int flis_warnings;	// coloured messages about a FLIS

static void count_warnings(const char *msg, const char *color) {
	if (color && strstr(msg, "FLIS"))
		flis_warnings++;
}

static void setup(void) {
	memset(&com, 0, sizeof(com));
	gui_iface.log_message = count_warnings;
	flis_warnings = 0;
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

TestSuite(flis_sequence, .init = setup, .fini = teardown, .timeout = 60);

/* The value of the pixels tells which image is displayed or processed */
#define FRAME_VALUE(index) (0.05f * ((index) + 1))

static void write_plain_value(const char *name, float value) {
	fits *f = flis_test_make_mono_fits(W, HEIGHT, value);
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static void write_plain(const char *name) {
	write_plain_value(name, 0.25f);
}

/* The preview of a mono FLIS is a readable image of the size of the frames,
 * so that nothing but its being a FLIS gets it refused */
static void write_flis(const char *name) {
	fits *old = gfit;
	cr_assert_null(com.uniq);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = HEIGHT;
	flis_test_add_layer(flis_test_make_mono_fits(W, HEIGHT, 0.5f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(W, HEIGHT, 0.75f), "top");
	uniq_set_active_layer(com.uniq, 0);
	cr_assert_eq(save_flis(name), 0);
	release_current_single();
	free(gfit);
	gfit = old;
	cr_assert(is_flis_file(name));
}

static void write_n_frames(int nb, int flis_index) {
	for (int i = 1; i <= nb; i++) {
		gchar *name = g_strdup_printf("s_%05d.fit", i);
		g_unlink(name);
		if (i == flis_index)
			write_flis(name);
		else
			write_plain_value(name, FRAME_VALUE(i - 1));
		g_free(name);
	}
}

static void write_frames(int flis_index) {
	write_n_frames(3, flis_index);
}

static void replace_by_flis(const char *name) {
	g_unlink(name);
	write_flis(name);
}

static gboolean exists(const char *name) {
	return g_file_test(name, G_FILE_TEST_EXISTS);
}

/* ---- what is checked after each operation ---- */

#define MAX_FRAMES 8

typedef struct {
	int number, selnum, beg, end, current;
	int reference;	// the one that is used, even if none was chosen
	int filenum[MAX_FRAMES];
	gboolean incl[MAX_FRAMES];
} seq_state;

static seq_state get_state(sequence *seq) {
	seq_state s = { .number = seq->number, .selnum = seq->selnum, .beg = seq->beg,
		.end = seq->end, .current = seq->current };
	cr_assert_leq(seq->number, MAX_FRAMES);
	for (int i = 0; i < seq->number; i++) {
		s.filenum[i] = seq->imgparam[i].filenum;
		s.incl[i] = !!seq->imgparam[i].incl;
	}
	s.reference = sequence_find_refimage(seq);
	return s;
}

static gchar *digest(const char *name) {
	gchar *data = NULL;
	gsize size;
	cr_assert(g_file_get_contents(name, &data, &size, NULL), "cannot read %s", name);
	gchar *sum = g_compute_checksum_for_data(G_CHECKSUM_SHA256, (guchar *)data, size);
	g_free(data);
	return sum;
}

#define EXPECT_SAME_FILE(name, before, ...) do { \
	gchar *now = digest(name); \
	cr_expect_str_eq(now, before, "" __VA_ARGS__); \
	g_free(now); \
} while (0)

static void expect_same_state(const seq_state *is, const seq_state *was, const char *when) {
	cr_expect_eq(is->number, was->number, "%s: %d images, not %d", when, is->number, was->number);
	if (is->number != was->number)
		return;	// nothing else can be compared
	cr_expect_eq(is->selnum, was->selnum, "%s: %d included, not %d", when, is->selnum, was->selnum);
	cr_expect_eq(is->reference, was->reference, "%s: reference %d, not %d", when, is->reference, was->reference);
	cr_expect_eq(is->current, was->current, "%s: current %d, not %d", when, is->current, was->current);
	cr_expect(is->beg == was->beg && is->end == was->end, "%s: beg or end", when);
	for (int i = 0; i < was->number; i++) {
		cr_expect_eq(is->filenum[i], was->filenum[i], "%s: image %d is file %d", when, i, is->filenum[i]);
		cr_expect_eq(is->incl[i], was->incl[i], "%s: image %d included: %d", when, i, is->incl[i]);
	}
}

static void expect_reloaded(const seq_state *expected, const char *when) {
	sequence *seq = readseqfile("s_.seq");
	cr_assert_not_null(seq);
	seq_state saved = get_state(seq);
	saved.current = expected->current;	// not in the file
	gchar *what = g_strdup_printf("%s, in the .seq", when);
	expect_same_state(&saved, expected, what);
	g_free(what);
	free_sequence(seq, TRUE);
}

/* The .seq has what is in memory. The numbers are read from the file itself, because
 * loading it can correct them. */
static void expect_saved(const seq_state *expected, const char *when) {
	gchar *text = NULL;
	int beg = -1, number = -1, selnum = -1;
	cr_assert(g_file_get_contents("s_.seq", &text, NULL, NULL));
	const char *line = strstr(text, "\nS '");
	cr_assert(line && sscanf(line, "\nS 's_' %d %d %d", &beg, &number, &selnum) == 3);
	g_free(text);
	cr_expect(beg == expected->beg && number == expected->number, "%s: saved with %d images", when, number);
	if (number != expected->number)
		return;
	cr_expect_eq(selnum, expected->selnum, "%s: saved with %d included", when, selnum);
	expect_reloaded(expected, when);
}

/* [D] what excluding a FLIS changes: its inclusion, the number of included images, and
 * [S] the reference if it was that image and another one is included */
static void expect_excluded(sequence *seq, const seq_state *before, int flis, const char *when) {
	seq_state expected = *before, after = get_state(seq);
	expected.incl[flis] = FALSE;
	expected.selnum = 0;
	for (int i = 0; i < before->number; i++)
		expected.selnum += expected.incl[i];
	if (before->reference == flis) {
		if (expected.selnum > 0)
			cr_expect(after.reference != flis && expected.incl[after.reference],
					"%s: the reference is image %d", when, after.reference);
		expected.reference = after.reference;
	}
	expect_same_state(&after, &expected, when);
	expect_saved(&expected, when);
	cr_assert_eq(after.number, before->number, "%s: the images were renumbered", when);
}

static void expect_shown(int index, const char *when) {
	cr_assert_not_null(gfit->fdata, "%s: nothing is displayed", when);
	cr_expect_float_eq(gfit->fdata[0], FRAME_VALUE(index), 1e-4, "%s: %g is displayed", when, gfit->fdata[0]);
	cr_expect_null(com.uniq);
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

/* The first image read is the reference image, the next included one that is valid
 * replaces it [D] */
Test(flis_sequence, opening_a_sequence_whose_first_images_are_flis) {
	write_n_frames(5, 1);
	replace_by_flis("s_00002.fit");
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	sequence *seq = readseqfile("s_.seq");
	cr_assert_not_null(seq);
	seq->imgparam[2].incl = FALSE;	// valid, but not to be used
	seq->selnum = 4;
	writeseqfile(seq);
	seq_state expected = get_state(seq);
	free_sequence(seq, TRUE);
	gchar *file1 = digest("s_00001.fit"), *file2 = digest("s_00002.fit");

	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	expected.incl[0] = expected.incl[1] = FALSE;
	expected.selnum = 2;
	expected.reference = expected.current = 3;
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &expected, "opened");
	expect_saved(&expected, "opened");
	expect_shown(3, "opened");
	cr_expect_gt(flis_warnings, 0, "no warning");
	EXPECT_SAME_FILE("s_00001.fit", file1);
	EXPECT_SAME_FILE("s_00002.fit", file2);
	g_free(file1);
	g_free(file2);
}

static gchar *frame_name(int index) {
	return g_strdup_printf("s_%05d.fit", index + 1);
}

/* ---- selecting frames ---- */

static void open_frames(int nb) {
	write_n_frames(nb, 0);
	g_unlink("s_.seq");
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_assert_eq(com.seq.current, 0);
}

typedef int (*select_function)(sequence *, int);

static int select_frame(sequence *seq, int index) {
	return seq_load_image(seq, index, TRUE);
}

/* the first is behind all selections, the second is what the lists and the scroll call */
static const select_function select_functions[] = { select_frame, seq_load_image_or_ref };

/* [D] point 1, for a FLIS that is the first, a middle and the last image, and that was
 * included or not */
Test(flis_sequence, selecting_a_flis_excludes_it_and_keeps_the_current_frame) {
	enum { N = 5 };
	const int positions[] = { 0, 2, N - 1 };
	for (int test = 0; test < 12; test++) {
		const int flis = positions[test % 3];
		const gboolean excluded = (test / 3) % 2;
		const int current = flis == 2 ? 3 : 1;
		gchar *when = g_strdup_printf("image %d, %s, function %d", flis,
				excluded ? "excluded" : "included", test / 6);
		gchar *name = frame_name(flis);
		open_frames(N);
		com.seq.reference_image = 1;
		com.seq.imgparam[flis].incl = !excluded;
		com.seq.selnum = N - excluded;
		writeseqfile(&com.seq);
		cr_assert_eq(seq_load_image(&com.seq, current, TRUE), 0);
		replace_by_flis(name);
		gchar *file = digest(name);
		const float *pixels = gfit->fdata;
		gfit->fdata[5] = 0.875f;	// not saved
		com.selection = (rectangle){ 1, 2, 3, 4 };
		com.stars = new_fitted_stars(1);
		psf_star **stars = com.stars;
		const seq_state before = get_state(&com.seq);

		for (int again = 0; again < 2; again++) {
			flis_warnings = 0;
			cr_expect_neq(select_functions[test / 6](&com.seq, flis), 0, "%s: not refused", when);
			cr_expect_gt(flis_warnings, 0, "%s: no warning", when);
			expect_excluded(&com.seq, &before, flis, when);
			cr_expect_eq(gfit->fdata, pixels, "%s: loaded again", when);
			cr_expect_eq(gfit->fdata[5], 0.875f, "%s: pixels lost", when);
			expect_shown(current, when);
			cr_expect_eq(com.selection.w, 3);
			cr_expect_eq(com.stars, stars, "%s: the stars of the displayed frame are lost", when);
		}
		EXPECT_SAME_FILE(name, file, "%s: the FLIS was changed", when);

		/* the others can be selected, with the same indices */
		for (int i = 0; i < N && i < com.seq.number; i++) {
			if (i == flis)
				continue;
			cr_expect_eq(select_functions[test / 6](&com.seq, i), 0);
			cr_expect_eq(com.seq.current, i);
			expect_shown(i, when);
		}
		close_sequence(FALSE);
		g_free(file);
		g_free(name);
		g_free(when);
	}
}

/* ---- the commands that take the numbers of images ---- */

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

/* ---- python ---- */

#ifndef _WIN32
#include <fcntl.h>
#include <sys/socket.h>

/* The decision was made for this: the user selects a FLIS while a script is running */
#endif

/* Its preview is no input for a new file, and must never replace it */
Test(flis_sequence, a_command_on_a_file_leaves_a_flis_alone) {
	write_flis("doc.fit");
	gchar *before = NULL, *after = NULL;
	gsize len = 0, len2 = 0;
	cr_assert(g_file_get_contents("doc.fit", &before, &len, NULL));
	word[0] = "mirrorx_single"; word[1] = "doc.fit"; word[2] = NULL;
	cr_expect_neq(process_mirrorx_single(2), CMD_OK);
	cr_assert(g_file_get_contents("doc.fit", &after, &len2, NULL));
	cr_expect(len == len2 && !memcmp(before, after, len), "the file was changed");
	g_free(before);
	g_free(after);

	fits f = { 0 };
	cr_expect_neq(readfits_plain("doc.fit", &f, FALSE), 0);
	cr_expect_null(f.data);
	write_plain("plain.fit");
	cr_expect_eq(readfits_plain("plain.fit", &f, FALSE), 0);
	clearfits(&f);
	word[1] = "plain.fit";
	cr_expect_eq(process_mirrorx_single(2), CMD_OK);
}
