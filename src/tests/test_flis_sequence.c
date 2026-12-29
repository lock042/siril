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

/* ---- creating ---- */

Test(flis_sequence, plain_frames_make_a_sequence) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_null(com.uniq);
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

/* The files are not opened to make a sequence of them, the FLIS is found when
 * it is used */
Test(flis_sequence, a_flis_file_is_found_when_it_is_read) {
	write_frames(2);
	cr_expect(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_null(com.uniq);
	const seq_state before = get_state(&com.seq);
	fits f = { 0 };
	cr_expect_neq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), 0);
	clearfits(&f);
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &before, "only read");
	cr_expect_neq(seq_load_image(&com.seq, 1, TRUE), 0);
	expect_excluded(&com.seq, &before, 1, "selected");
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

/* The list of inputs that are FITS sequences comes from the check for FLIS files */
Test(flis_sequence, converting_a_fits_sequence) {
	write_plain("a.fit");
	write_plain("b.fit");
	cr_assert_eq(convert(FALSE, SEQ_FITSEQ), 0);
	cr_assert(exists("out.fit"));
	g_unlink("a.fit");
	cr_assert_eq(g_rename("out.fit", "a.fit"), 0);
	cr_expect_eq(convert(FALSE, SEQ_REGULAR), 0);
	cr_expect(exists("out_00001.fit") && exists("out_00002.fit") && exists("out_00003.fit"));
	cr_expect(!exists("out_00004.fit"));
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

static void write_sequence_with_reference(int nb, int reference) {
	write_n_frames(nb, 0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	com.seq.reference_image = reference;
	writeseqfile(&com.seq);	// with the number of layers
	close_sequence(FALSE);
}

static gchar *frame_name(int index) {
	return g_strdup_printf("s_%05d.fit", index + 1);
}

/* [D] for the reference as first, middle and last image, when the sequence is opened
 * and when a command loads it */
Test(flis_sequence, opening_a_sequence_whose_reference_became_a_flis) {
	enum { N = 4 };
	const int positions[] = { 0, 1, N - 1 };
	for (int p = 0; p < 3; p++) {
		for (int command = 0; command < 2; command++) {
			const int flis = positions[p];
			gchar *name = frame_name(flis);
			gchar *when = g_strdup_printf("image %d, %s", flis, command ? "command" : "opened");
			g_unlink("s_.seq");
			write_sequence_with_reference(N, flis);
			replace_by_flis(name);
			gchar *file = digest(name);
			sequence *seq = readseqfile("s_.seq");
			cr_assert_not_null(seq);
			seq_state before = get_state(seq);
			free_sequence(seq, TRUE);
			cr_assert_eq(before.reference, flis);
			if (command) {
				seq = load_sequence("s_", NULL);
				cr_assert_not_null(seq, "%s: loading failed", when);
				before.current = seq->current;
				expect_excluded(seq, &before, flis, when);
				cr_expect_eq(seq->rx, W);
				free_sequence(seq, TRUE);
			} else {
				cr_assert_eq(set_seq((gpointer)"s_"), FALSE, "%s: loading failed", when);
				before.current = sequence_find_refimage(&com.seq);
				expect_excluded(&com.seq, &before, flis, when);
				expect_shown(before.current, when);
				close_sequence(FALSE);
			}
			EXPECT_SAME_FILE(name, file, "%s: the FLIS was changed", when);
			g_free(file);
			g_free(name);
			g_free(when);
		}
	}
}

/* [S] sequence_find_refimage() uses the best registered image if none was chosen */
Test(flis_sequence, opening_a_sequence_whose_best_image_is_a_flis) {
	write_sequence_with_reference(4, -1);
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	check_or_allocate_regparam(&com.seq, 0);
	const float fwhm[] = { 4.f, 2.f, 3.f, 1.f };	// best: 3, then 1
	for (int i = 0; i < 4; i++)
		com.seq.regparam[0][i].fwhm = fwhm[i];
	writeseqfile(&com.seq);
	seq_state before = get_state(&com.seq);
	cr_assert_eq(before.reference, 3);
	close_sequence(FALSE);
	replace_by_flis("s_00004.fit");
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	before.current = 1;
	expect_excluded(&com.seq, &before, 3, "opened");
	cr_expect_eq(sequence_find_refimage(&com.seq), 1);
	expect_shown(1, "opened");
	cr_assert_not_null(com.seq.regparam);
	for (int i = 0; i < 4; i++)
		cr_expect_eq(com.seq.regparam[0][i].fwhm, fwhm[i]);
}

/* [D] point 8: a FLIS that is not read when the sequence is opened changes nothing */
Test(flis_sequence, opening_a_sequence_does_not_look_for_a_flis) {
	write_sequence_with_reference(4, 1);
	replace_by_flis("s_00001.fit");
	replace_by_flis("s_00004.fit");
	gchar *seqfile = digest("s_.seq");
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 4);
	cr_expect_eq(com.seq.selnum, 4);
	expect_shown(1, "opened");
	EXPECT_SAME_FILE("s_.seq", seqfile);
	g_free(seqfile);
}

Test(flis_sequence, opening_a_sequence_of_flis_files_fails) {
	write_frames(1);
	replace_by_flis("s_00002.fit");
	replace_by_flis("s_00003.fit");
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	gchar *seqfile = digest("s_.seq");
	cr_expect_eq(set_seq((gpointer)"s_"), TRUE);
	cr_expect(!sequence_is_loaded());
	cr_expect_null(com.uniq);
	EXPECT_SAME_FILE("s_.seq", seqfile, "opened");
	cr_expect_null(load_sequence("s_", NULL));
	EXPECT_SAME_FILE("s_.seq", seqfile, "command");
	g_free(seqfile);
	/* it is a failure to open this sequence only */
	g_unlink("s_.seq");
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_expect_eq(set_seq((gpointer)"s_"), FALSE);
	expect_shown(0, "plain images");
}

/* The included images are FLIS, the only valid one is excluded. Whether it can be
 * opened is not decided. Either it is refused and nothing is changed, or the valid image
 * is displayed. It must not be included, nor a FLIS displayed. */
Test(flis_sequence, opening_a_sequence_whose_valid_image_is_excluded) {
	write_n_frames(3, 0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	sequence *seq = readseqfile("s_.seq");
	cr_assert_not_null(seq);
	seq->imgparam[1].incl = FALSE;
	seq->selnum = 2;
	writeseqfile(seq);
	free_sequence(seq, TRUE);
	replace_by_flis("s_00001.fit");
	replace_by_flis("s_00003.fit");
	gchar *seqfile = digest("s_.seq");
	if (set_seq((gpointer)"s_")) {
		cr_expect(!sequence_is_loaded());
		EXPECT_SAME_FILE("s_.seq", seqfile);
	} else {
		cr_assert_eq(com.seq.number, 3);
		cr_expect_eq(com.seq.current, 1);
		expect_shown(1, "opened");
		cr_expect(!com.seq.imgparam[1].incl);
		for (int i = 0; i < 3; i++)
			cr_expect_eq(com.seq.imgparam[i].filenum, i + 1);
	}
	g_free(seqfile);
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

/* Each is excluded in turn */
Test(flis_sequence, selecting_several_flis) {
	open_frames(4);
	cr_assert_eq(seq_load_image(&com.seq, 2, TRUE), 0);
	replace_by_flis("s_00002.fit");
	replace_by_flis("s_00004.fit");
	const seq_state before = get_state(&com.seq);
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 1), 0);
	expect_excluded(&com.seq, &before, 1, "first");
	const seq_state between = get_state(&com.seq);
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 3), 0);
	expect_excluded(&com.seq, &between, 3, "second");
	expect_shown(2, "second");
}

/* [D] point 6 */
Test(flis_sequence, a_flis_can_be_included_again_and_is_refused_again) {
	open_frames(4);
	replace_by_flis("s_00003.fit");
	const seq_state before = get_state(&com.seq);
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 2), 0);
	expect_excluded(&com.seq, &before, 2, "first time");
	word[0] = "select"; word[1] = "s_"; word[2] = word[3] = "3"; word[4] = NULL;
	cr_expect_eq(process_select(4), CMD_OK, "including it by hand is allowed");
	const seq_state included = get_state(&com.seq);
	expect_same_state(&included, &before, "included by hand");
	expect_saved(&before, "included by hand");
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 2), 0);
	expect_excluded(&com.seq, &before, 2, "second time");
	expect_shown(0, "second time");
}

/* The marker is in the first HDU, that must be the one where the frame is opened */
Test(flis_sequence, a_compressed_flis_is_recognised) {
	open_frames(3);
	com.pref.comp.fits_enabled = TRUE;
	com.pref.comp.fits_method = 0;	/* Rice */
	com.pref.comp.fits_quantization = 16.f;
	replace_by_flis("s_00002.fit");
	com.pref.comp.fits_enabled = FALSE;
	cr_assert(is_flis_file("s_00002.fit"));
	const seq_state before = get_state(&com.seq);
	fits f = { 0 };
	cr_expect_neq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), 0);
	clearfits(&f);
	cr_expect_neq(seq_read_frame_metadata(&com.seq, 1, &f), 0);
	clearfits(&f);
	cr_expect_neq(seq_load_image(&com.seq, 1, TRUE), 0);
	expect_excluded(&com.seq, &before, 1, "compressed");
	expect_shown(0, "compressed");
}

/* [S] Any other failure still ends on the reference image. If that one is a FLIS too, the
 * image that replaces it as reference is displayed, as when a sequence is opened [D] */
Test(flis_sequence, a_missing_frame_is_replaced_by_the_reference) {
	open_frames(4);
	com.seq.reference_image = 1;
	g_unlink("s_00004.fit");
	seq_state before = get_state(&com.seq);
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 3), 0);
	before.current = 1;
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &before, "missing");	// it stays included, as before
	expect_shown(1, "missing");

	replace_by_flis("s_00002.fit");
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 3), 0);
	cr_expect_neq(com.seq.current, 1);
	before.current = com.seq.current;
	expect_excluded(&com.seq, &before, 1, "missing, and the reference is a FLIS");
	cr_assert(com.seq.current >= 0 && com.seq.current < com.seq.number);
	expect_shown(com.seq.current, "missing, and the reference is a FLIS");
}

/* [D] What is displayed is what the file was before, and stays */
Test(flis_sequence, the_displayed_frame_became_a_flis) {
	const int positions[] = { 0, 1, 2 };
	for (int p = 0; p < 3; p++) {
		const int flis = positions[p];
		gchar *name = frame_name(flis), *when = g_strdup_printf("image %d displayed", flis);
		open_frames(3);
		cr_assert_eq(seq_load_image(&com.seq, flis, TRUE), 0);
		replace_by_flis(name);
		const float *pixels = gfit->fdata;
		const seq_state before = get_state(&com.seq);
		cr_expect_neq(seq_load_image(&com.seq, flis, TRUE), 0);
		expect_excluded(&com.seq, &before, flis, when);
		cr_expect_eq(gfit->fdata, pixels);
		expect_shown(flis, when);
		cr_expect_eq(seq_load_image(&com.seq, (flis + 1) % 3, TRUE), 0, "%s: another is selected", when);
		cr_expect_neq(seq_load_image(&com.seq, flis, TRUE), 0);
		expect_shown((flis + 1) % 3, when);
		close_sequence(FALSE);
		g_free(name);
		g_free(when);
	}
}

Test(flis_sequence, the_only_included_frame_is_a_flis) {
	const int positions[] = { 0, 1, 2 };
	for (int p = 0; p < 3; p++) {
		const int flis = positions[p], current = (flis + 1) % 3;
		gchar *name = frame_name(flis), *when = g_strdup_printf("only image %d", flis);
		open_frames(3);
		for (int i = 0; i < 3; i++)
			com.seq.imgparam[i].incl = i == flis;
		com.seq.selnum = 1;
		cr_assert_eq(seq_load_image(&com.seq, current, TRUE), 0);
		replace_by_flis(name);
		const seq_state before = get_state(&com.seq);
		cr_expect_neq(seq_load_image_or_ref(&com.seq, flis), 0);
		expect_excluded(&com.seq, &before, flis, when);
		cr_expect_eq(com.seq.selnum, 0);
		expect_shown(current, when);
		close_sequence(FALSE);
		g_free(name);
		g_free(when);
	}
}

/* [D] The frame is refused and nothing is changed. The thread is held by a processing or
 * by a script. */
Test(flis_sequence, nothing_is_changed_during_a_processing) {
	const int positions[] = { 0, 1, 2 };
	for (int test = 0; test < 6; test++) {
		const int flis = positions[test % 3], current = (flis + 1) % 3;
		const gboolean python = test / 3;
		gchar *name = frame_name(flis), *when = g_strdup_printf("image %d, %s", flis, python ? "script" : "processing");
		open_frames(3);
		cr_assert_eq(seq_load_image(&com.seq, current, TRUE), 0);
		replace_by_flis(name);
		writeseqfile(&com.seq);
		gchar *seqfile = digest("s_.seq"), *file = digest(name);
		const seq_state before = get_state(&com.seq);
		if (python)
			cr_assert_eq(claim_thread_for_python(), 0);
		else
			cr_assert(reserve_thread());
		cr_expect_neq(seq_load_image_or_ref(&com.seq, flis), 0, "%s: not refused", when);
		const seq_state during = get_state(&com.seq);
		expect_same_state(&during, &before, when);
		expect_shown(current, when);
		EXPECT_SAME_FILE("s_.seq", seqfile, "%s: saved", when);
		if (python) {
			cr_expect(processing_is_reserved_for_python(), "the reservation was lost");
			python_releases_thread();
		} else {
			cr_expect(processing_is_job_active(), "the reservation was lost");
			unreserve_thread();
		}
		cr_expect_neq(seq_load_image_or_ref(&com.seq, flis), 0);
		expect_excluded(&com.seq, &before, flis, when);
		cr_expect(!processing_is_job_active());
		EXPECT_SAME_FILE(name, file);
		close_sequence(FALSE);
		g_free(seqfile);
		g_free(file);
		g_free(name);
		g_free(when);
	}
}

/* [D] Everything that is indexed by image stays where it is, that of the FLIS too: the
 * registration, the statistics, the photometry and the multipoint registration */
Test(flis_sequence, the_data_of_the_frames_is_kept) {
	enum { N = 5 };
	const int positions[] = { 0, 2, N - 1 };
	for (int p = 0; p < 3; p++) {
		const int flis = positions[p];
		open_frames(N);
		sequence *seq = &com.seq;
		seq->reference_image = 3;
		check_or_allocate_regparam(seq, 0);
		seq->photometry[0] = calloc(N, sizeof(psf_star *));
		seq->photometry[1] = calloc(N, sizeof(psf_star *));
		seq->ostats = alloc_ostats(seq->nb_layers, N);
		for (int i = 0; i < N; i++) {
			seq->regparam[0][i].fwhm = i + 1.f;
			seq->regparam[0][i].H.h02 = i;
			seq->photometry[0][i] = new_psf_star();
			seq->photometry[0][i]->mag = i;
			seq->photometry[1][i] = new_psf_star();
			seq->photometry[1][i]->mag = 10 + i;
			seq->regparam[0][i].fwhm_data = seq->photometry[0][i];	/* shared, as seqpsf does */
			seq->imgparam[i].date_obs = g_date_time_new_utc(2026, 1, i + 1, 0, 0, 0);
			imstats *stat = NULL;
			allocate_stats(&stat);
			stat->mean = i;
			add_stats_to_seq(seq, i, 0, stat);
			free_stats(stat);
			cr_assert_eq(seq_open_image(seq, i), 0);
			for (int j = i + 1; j < N; j++) {
				if (i == 0 && j == 4)
					continue;	/* not computed */
				overlap_stats_t *o = &seq->ostats[0][get_ijth_pair_index(N, i, j)];
				o->i = i;
				o->j = j;
				o->Nij = 10 * i + j;
			}
		}
		fitsfile *fptr[N];
		memcpy(fptr, seq->fptr, sizeof(fptr));
		mpp_run_t *run = mpp_run_alloc();
		run->num_frames = N;
		mpp_set_cached_run(run);

		gchar *name = frame_name(flis);
		replace_by_flis(name);
		g_free(name);
		cr_expect_neq(seq_load_image(seq, flis, TRUE), 0);
		cr_assert_eq(seq->number, N, "images were removed");
		cr_expect_eq(seq->selnum, N - 1);
		cr_expect_eq(seq->reference_image, 3);
		cr_expect_eq(mpp_get_cached_run(), run, "it matches the images");
		for (int i = 0; i < N; i++) {
			cr_expect_eq(seq->imgparam[i].filenum, i + 1);
			cr_expect_eq(!!seq->imgparam[i].incl, i != flis);
			cr_expect_eq(g_date_time_get_day_of_month(seq->imgparam[i].date_obs), i + 1);
			cr_expect_eq(seq->regparam[0][i].fwhm, i + 1.f);
			cr_expect_eq(seq->regparam[0][i].H.h02, i);
			cr_assert_not_null(seq->photometry[0][i]);
			cr_expect_eq(seq->regparam[0][i].fwhm_data, seq->photometry[0][i]);
			cr_expect_eq(seq->photometry[0][i]->mag, i);
			cr_assert_not_null(seq->photometry[1][i]);
			cr_expect_eq(seq->photometry[1][i]->mag, 10 + i);
			cr_assert_not_null(seq->stats[0][i]);
			cr_expect_eq(seq->stats[0][i]->mean, i);
			if (i != flis)
				cr_expect_eq(seq->fptr[i], fptr[i]);
			for (int j = i + 1; j < N; j++) {
				overlap_stats_t *o = &seq->ostats[0][get_ijth_pair_index(N, i, j)];
				if (i == 0 && j == 4)
					cr_expect_eq(o->i, -1);
				else {
					cr_expect(o->i == i && o->j == j);
					cr_expect_eq(o->Nij, 10 * i + j);
				}
			}
		}
		sequence *saved = readseqfile("s_.seq");
		cr_assert_not_null(saved);
		cr_assert_eq(saved->number, N);
		cr_assert(saved->regparam && saved->regparam[0] && saved->stats && saved->stats[0]);
		for (int i = 0; i < N; i++) {
			cr_expect_eq(saved->regparam[0][i].fwhm, i + 1.f, "saved registration of %d", i);
			cr_expect_eq(saved->regparam[0][i].H.h02, i);
			cr_assert_not_null(saved->stats[0][i]);
			cr_expect_eq(saved->stats[0][i]->mean, i, "saved statistics of %d", i);
		}
		free_sequence(saved, TRUE);
		close_sequence(FALSE);
	}
}

/* [S] excluding the reference gives another one */
Test(flis_sequence, the_reference_frame_is_excluded) {
	open_frames(4);
	com.seq.reference_image = 2;
	com.seq.imgparam[0].incl = FALSE;
	com.seq.selnum = 3;
	replace_by_flis("s_00003.fit");
	const seq_state before = get_state(&com.seq);
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 2), 0);
	expect_excluded(&com.seq, &before, 2, "reference");
	cr_expect_eq(sequence_find_refimage(&com.seq), 1, "the first that is included");
	expect_shown(0, "reference");
}

/* ---- the commands that take the numbers of images ---- */

static int setref(const char *number) {
	word[0] = "setref"; word[1] = "s_"; word[2] = (char *)number; word[3] = NULL;
	return process_set_ref(3);
}

static int include(gboolean incl, const char *from, const char *to) {
	word[0] = incl ? "select" : "unselect"; word[1] = "s_";
	word[2] = (char *)from; word[3] = (char *)to; word[4] = NULL;
	return incl ? process_select(4) : process_unselect(4);
}

/* [D] point 3. It is not decided if setref excludes a FLIS that was included, so this is
 * not tested; it must not include one. */
static void expect_setref_refused(sequence *seq, const seq_state *before, int flis, const char *when) {
	seq_state after = get_state(seq), expected = *before;
	expected.incl[flis] = before->incl[flis] && after.number > flis && after.incl[flis];
	expected.selnum -= before->incl[flis] - expected.incl[flis];
	expect_same_state(&after, &expected, when);
	expect_saved(&expected, when);
	cr_assert_eq(after.number, before->number, "%s: the images were renumbered", when);
}

Test(flis_sequence, setref_on_the_loaded_sequence) {
	const int positions[] = { 0, 2, 3 };
	for (int test = 0; test < 12; test++) {
		const int flis = positions[test % 3];
		const gboolean script = (test / 3) % 2, excluded = test / 6;
		gchar *name = frame_name(flis), *number = g_strdup_printf("%d", flis + 1);
		gchar *when = g_strdup_printf("image %d, %s, %s", flis, script ? "script" : "GUI",
				excluded ? "excluded" : "included");
		open_frames(4);
		cr_expect_eq(setref("2"), CMD_OK);
		cr_expect_eq(com.seq.reference_image, 1);
		cr_expect_eq(com.seq.current, 1);
		com.seq.imgparam[flis].incl = !excluded;
		com.seq.selnum = 4 - excluded;
		writeseqfile(&com.seq);
		replace_by_flis(name);
		gchar *file = digest(name);
		const seq_state before = get_state(&com.seq);
		const float *pixels = gfit->fdata;
		com.script = script;
		cr_expect_neq(setref(number), CMD_OK, "%s: no error", when);
		com.script = FALSE;
		cr_expect_eq(com.seq.reference_image, 1, "%s: reference %d", when, com.seq.reference_image);
		expect_setref_refused(&com.seq, &before, flis, when);
		cr_expect_eq(gfit->fdata, pixels);
		expect_shown(1, when);
		EXPECT_SAME_FILE(name, file);
		close_sequence(FALSE);
		g_free(file);
		g_free(name);
		g_free(number);
		g_free(when);
	}
}

Test(flis_sequence, setref_on_another_sequence) {
	const int positions[] = { 0, 2, 3 };
	for (int test = 0; test < 12; test++) {
		const int flis = positions[test % 3];
		const gboolean script = (test / 3) % 2, excluded = test / 6;
		gchar *name = frame_name(flis), *number = g_strdup_printf("%d", flis + 1);
		gchar *when = g_strdup_printf("image %d, %s, %s", flis, script ? "script" : "GUI",
				excluded ? "excluded" : "included");
		write_sequence_with_reference(4, 1);
		sequence *seq = readseqfile("s_.seq");
		cr_assert_not_null(seq);
		seq->imgparam[flis].incl = !excluded;
		seq->selnum = 4 - excluded;
		writeseqfile(seq);
		const seq_state before = get_state(seq);
		free_sequence(seq, TRUE);
		replace_by_flis(name);
		com.script = script;
		cr_expect_neq(setref(number), CMD_OK, "%s: no error", when);
		com.script = FALSE;
		seq = readseqfile("s_.seq");
		cr_assert_not_null(seq);
		expect_setref_refused(seq, &before, flis, when);
		free_sequence(seq, TRUE);
		g_unlink("s_.seq");
		g_free(name);
		g_free(number);
		g_free(when);
	}
}

/* [S] neighbouring case that works: an ordinary frame is included by setref */
Test(flis_sequence, setref_includes_a_plain_image) {
	open_frames(4);
	com.seq.imgparam[2].incl = FALSE;
	com.seq.selnum = 3;
	writeseqfile(&com.seq);
	seq_state expected = get_state(&com.seq);
	cr_expect_eq(setref("3"), CMD_OK);
	expected.incl[2] = TRUE;
	expected.selnum = 4;
	expected.reference = expected.current = 2;
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &expected, "setref");
	expect_reloaded(&expected, "setref");
	expect_shown(2, "setref");
}

/* [D] point 7: the numbers mean the same images after a FLIS was excluded */
Test(flis_sequence, numbers_mean_the_same_images_after_an_exclusion) {
	const int positions[] = { 0, 1, 5 };
	for (int test = 0; test < 6; test++) {
		const int flis = positions[test % 3];
		const gboolean loaded = test / 3;
		gchar *name = frame_name(flis);
		gchar *when = g_strdup_printf("image %d, %s", flis, loaded ? "loaded" : "not loaded");
		open_frames(6);
		cr_assert_eq(seq_load_image(&com.seq, 2, TRUE), 0);
		replace_by_flis(name);
		seq_state expected = get_state(&com.seq);
		cr_expect_neq(seq_load_image_or_ref(&com.seq, flis), 0);
		expect_excluded(&com.seq, &expected, flis, when);
		expected = get_state(&com.seq);
		if (!loaded)
			close_sequence(FALSE);

		cr_expect_eq(include(FALSE, "4", "5"), CMD_OK, "%s: unselect", when);
		expected.incl[3] = expected.incl[4] = FALSE;
		expected.selnum = 3;
		expect_saved(&expected, when);
		cr_expect_eq(include(TRUE, "5", "5"), CMD_OK, "%s: select", when);
		expected.incl[4] = TRUE;
		expected.selnum = 4;
		expect_saved(&expected, when);
		cr_expect_eq(setref("5"), CMD_OK, "%s: setref", when);
		expected.reference = 4;
		expect_saved(&expected, when);
		if (loaded) {
			expected.current = 4;
			const seq_state after = get_state(&com.seq);
			expect_same_state(&after, &expected, when);
			expect_shown(4, when);
			close_sequence(FALSE);
		}
		g_free(name);
		g_free(when);
	}
}

/* [D] point 7: loading the sequence for the command excludes the FLIS, which is no reason
 * to refuse the numbers */
Test(flis_sequence, a_command_that_excludes_a_flis_is_executed) {
	const int positions[] = { 0, 1, 5 };
	for (int test = 0; test < 9; test++) {
		const int flis = positions[test % 3], command = test / 3;
		gchar *name = frame_name(flis);
		gchar *when = g_strdup_printf("image %d, command %d", flis, command);
		write_sequence_with_reference(6, flis);
		sequence *seq = readseqfile("s_.seq");
		cr_assert_not_null(seq);
		seq->imgparam[2].incl = FALSE;
		seq->selnum = 5;
		writeseqfile(seq);
		seq_state expected = get_state(seq);
		free_sequence(seq, TRUE);
		replace_by_flis(name);
		expected.incl[flis] = FALSE;
		expected.selnum = 4;
		if (command == 0) {
			cr_expect_eq(include(FALSE, "4", "5"), CMD_OK, "%s", when);
			expected.incl[3] = expected.incl[4] = FALSE;
			expected.selnum = 2;
		} else if (command == 1) {
			cr_expect_eq(include(TRUE, "3", "3"), CMD_OK, "%s", when);
			expected.incl[2] = TRUE;
			expected.selnum = 5;
		} else {
			cr_expect_eq(setref("5"), CMD_OK, "%s", when);
			expected.reference = 4;
		}
		seq = readseqfile("s_.seq");
		cr_assert_not_null(seq);
		if (command != 2) {
			expected.reference = sequence_find_refimage(seq);
			cr_expect(expected.reference != flis && expected.incl[expected.reference],
					"%s: the reference is image %d", when, expected.reference);
		}
		free_sequence(seq, TRUE);
		expect_saved(&expected, when);
		g_unlink("s_.seq");
		g_free(name);
		g_free(when);
	}
}

/* [D] points 2 and 3: the reference was a FLIS, and is asked for again */
Test(flis_sequence, setref_on_a_reference_that_became_a_flis) {
	write_sequence_with_reference(4, 2);
	replace_by_flis("s_00003.fit");
	com.script = TRUE;
	for (int again = 0; again < 2; again++) {
		cr_expect_neq(setref("3"), CMD_OK);
		sequence *seq = readseqfile("s_.seq");
		cr_assert_not_null(seq);
		cr_assert_eq(seq->number, 4, "images were removed");
		cr_expect(!seq->imgparam[2].incl);
		cr_expect_eq(seq->selnum, 3);
		cr_expect_neq(sequence_find_refimage(seq), 2);
		free_sequence(seq, TRUE);
	}
}

/* [D] point 7, for the sequence that is loaded, when the file of its reference became a FLIS.
 * The command works on what is loaded and the .seq must match it at the end. The FLIS can
 * have been excluded on the way or not, nothing else can. */
Test(flis_sequence, a_command_on_the_loaded_sequence_whose_reference_became_a_flis) {
	for (int command = 0; command < 2; command++) {
		open_frames(4);
		cr_assert_eq(seq_load_image(&com.seq, 1, TRUE), 0);
		replace_by_flis("s_00001.fit");
		if (command)
			cr_expect_eq(setref("3"), CMD_OK, "setref");
		else
			cr_expect_eq(include(FALSE, "3", "3"), CMD_OK, "unselect");
		const seq_state after = get_state(&com.seq);
		cr_assert_eq(after.number, 4);
		cr_expect_eq(after.incl[2], command);
		cr_expect(after.incl[1] && after.incl[3]);
		cr_expect_eq(after.selnum, after.incl[0] + after.incl[1] + after.incl[2] + after.incl[3]);
		if (command)
			cr_expect_eq(after.reference, 2);
		expect_saved(&after, command ? "setref" : "unselect");
		expect_shown(command ? 2 : 1, command ? "setref" : "unselect");
		close_sequence(FALSE);
	}
}

/* ---- processing ---- */

typedef struct {
	int nb;
	int index[MAX_FRAMES];
	float value[MAX_FRAMES];
} processed;

static int read_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	processed *p = (processed *)args->user;
	p->index[o] = i;
	p->value[o] = fit->fdata[W + 1];
	p->nb++;
	return 0;
}

static int process_sequence(gboolean included_only, processed *result) {
	memset(result, 0, sizeof(*result));
	struct generic_seq_args *args = create_default_seqargs(&com.seq);
	args->filtering_criterion = included_only ? seq_filter_included : seq_filter_all;
	args->nb_filtered_images = -1;	// not known
	args->image_hook = read_hook;
	args->force_float = TRUE;
	args->already_in_a_thread = TRUE;
	args->stop_on_error = TRUE;
	args->description = "test";
	args->user = result;
	cr_assert(reserve_thread());
	int retval = GPOINTER_TO_INT(generic_sequence_worker(args));
	unreserve_thread();
	free(args);
	return retval;
}

/* [D] point 5. The result is the one of the same sequence with a plain image, excluded, at
 * the place of the FLIS */
Test(flis_sequence, processing_the_included_frames_after_an_exclusion) {
	enum { N = 5 };
	const int positions[] = { 0, 2, N - 1 };
	for (int p = 0; p < 3; p++) {
		const int flis = positions[p];
		gchar *name = frame_name(flis);
		processed expected, result;
		open_frames(N);
		com.seq.imgparam[flis].incl = FALSE;
		com.seq.selnum = N - 1;
		cr_assert_eq(process_sequence(TRUE, &expected), 0);
		cr_assert_eq(expected.nb, N - 1);
		close_sequence(FALSE);

		open_frames(N);
		cr_assert_eq(seq_load_image(&com.seq, 1, TRUE), 0);
		replace_by_flis(name);
		const seq_state before = get_state(&com.seq);
		cr_expect_neq(process_sequence(FALSE, &result), 0, "all the images: no error");
		cr_expect_neq(process_sequence(TRUE, &result), 0, "the FLIS is still included: no error");
		seq_state after = get_state(&com.seq);
		expect_same_state(&after, &before, "failed processing");

		cr_expect_neq(seq_load_image_or_ref(&com.seq, flis), 0);
		cr_expect_eq(process_sequence(TRUE, &result), 0, "image %d", flis);
		cr_expect_eq(result.nb, N - 1);
		for (int i = 0; i < N - 1; i++) {
			cr_expect_eq(result.index[i], expected.index[i]);
			cr_expect_eq(result.value[i], expected.value[i]);
		}
		cr_expect_neq(process_sequence(FALSE, &result), 0, "all the images: no error");
		expect_excluded(&com.seq, &before, flis, "processed");
		close_sequence(FALSE);
		g_free(name);
	}
}

/* ---- reading frames ---- */

Test(flis_sequence, no_frame_is_read_from_a_flis) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	replace_by_flis("s_00002.fit");

	const seq_state before = get_state(&com.seq);
	fits f = { 0 };
	const rectangle area = { 1, 1, 4, 4 };
	cr_expect_neq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), 0);
	clearfits(&f);
	cr_expect_neq(seq_read_frame_part(&com.seq, 0, 1, &f, &area, FALSE, -1), 0);
	clearfits(&f);
	cr_expect_neq(seq_read_frame_metadata(&com.seq, 1, &f), 0);
	clearfits(&f);
	cr_expect_neq(seq_open_image(&com.seq, 1), 0);
	cr_expect_neq(mpp_seq_read_frame(&com.seq, 1, &f, FALSE, -1, FALSE), 0);
	clearfits(&f);
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &before, "a processing uses the indices");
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

/* ---- python ---- */

#ifndef _WIN32
#include <fcntl.h>
#include <sys/socket.h>

static Connection conn;
static int script_fd;

static void connect_python(void) {
	int fd[2];
	siril_initialize_rng();	/* names of the shared memories */
	cr_assert_eq(socketpair(AF_UNIX, SOCK_STREAM, 0, fd), 0);
	conn.client_fd = fd[0];
	script_fd = fd[1];
	fcntl(script_fd, F_SETFL, O_NONBLOCK);
	g_mutex_init(&conn.g_shm_mutex);
	conn.g_shm_initialized = TRUE;
}

static int request(uint8_t command, const void *payload, uint32_t length, int32_t *value) {
	char buffer[4096], answer[4096];
	CommandHeader header = { .command = command, .length = GUINT32_TO_BE(length) };
	memcpy(buffer, &header, sizeof(header));
	memcpy(buffer + sizeof(header), payload, length);
	process_connection(&conn, buffer, sizeof(header) + length);
	ssize_t n = read(script_fd, answer, sizeof(answer));
	cr_assert_geq(n, (ssize_t)sizeof(ResponseHeader), "no answer");
	ResponseHeader *response = (ResponseHeader *)answer;
	cr_assert_eq((size_t)n, sizeof(ResponseHeader) + GUINT32_FROM_BE(response->length));
	if (value) {
		memcpy(value, answer + sizeof(ResponseHeader), 4);
		*value = GINT32_FROM_BE(*value);
	}
	return response->status;
}

/* [D] point 4: an error, and the sequence does not change, a script loops on the frames */
Test(flis_sequence, python_gets_an_error_for_a_flis_frame) {
	open_frames(3);
	connect_python();
	replace_by_flis("s_00002.fit");
	writeseqfile(&com.seq);
	gchar *seqfile = digest("s_.seq");
	const seq_state before = get_state(&com.seq);
	const char header[4] = { 0, 0, 0, 1 };
	const char pixels[6] = { 0, 0, 0, 0, 0, 1 }, preview[6] = { 1, 0, 0, 0, 0, 1 };
	const char image[7] = { 0, 0, 0, 1, 1, 0, 0 }, metadata[7] = { 0, 0, 0, 1, 0, 0, 0 };
	const char image8[7] = { 0, 0, 0, 1, 1, 1, 0 };
	cr_expect_eq(request(CMD_GET_SEQ_FRAME_HEADER, header, 4, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_PIXELDATA, pixels, 6, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_PIXELDATA, preview, 6, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_IMAGE, image, 7, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_IMAGE, image8, 7, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_IMAGE, metadata, 7, NULL), STATUS_ERROR);
	const seq_state after = get_state(&com.seq);
	expect_same_state(&after, &before, "read by a script");
	EXPECT_SAME_FILE("s_.seq", seqfile);
	g_free(seqfile);
	const char other[4] = { 0, 0, 0, 2 };
	cr_expect_eq(request(CMD_GET_SEQ_FRAME_HEADER, other, 4, NULL), STATUS_OK);
}

/* [D] point 4 for setref, the command that selects a frame. Unlike in the GUI the sequence
 * is left as it is, included or not. */
Test(flis_sequence, python_gets_an_error_when_selecting_a_flis_frame) {
	connect_python();
	const int positions[] = { 0, 1, 3 };
	for (int test = 0; test < 6; test++) {
		const int flis = positions[test % 3];
		const gboolean excluded = test / 3;
		gchar *name = frame_name(flis), *command = g_strdup_printf("setref s_ %d", flis + 1);
		gchar *when = g_strdup_printf("image %d, %s", flis, excluded ? "excluded" : "included");
		open_frames(4);
		com.seq.reference_image = 2;
		com.seq.imgparam[flis].incl = !excluded;
		com.seq.selnum = 4 - excluded;
		cr_assert_eq(seq_load_image(&com.seq, 2, TRUE), 0);
		writeseqfile(&com.seq);
		replace_by_flis(name);
		gchar *seqfile = digest("s_.seq"), *file = digest(name);
		const seq_state before = get_state(&com.seq);
		int32_t value = CMD_OK;
		cr_expect_eq(request(CMD_SEND_COMMAND, command, strlen(command), &value), STATUS_OK);
		cr_expect_neq(value, CMD_OK, "%s: cmd() raises the error from this value", when);
		const seq_state after = get_state(&com.seq);
		expect_same_state(&after, &before, when);
		EXPECT_SAME_FILE("s_.seq", seqfile, "%s: the .seq was changed", when);
		EXPECT_SAME_FILE(name, file);
		expect_shown(2, when);
		close_sequence(FALSE);
		g_free(seqfile);
		g_free(file);
		g_free(name);
		g_free(command);
		g_free(when);
	}
}

/* The reload of the displayed frame for a script reports the error */
Test(flis_sequence, the_reload_for_a_script_reports_a_flis) {
	open_frames(3);
	replace_by_flis("s_00003.fit");
	int index = 2;
	seq_load_image_in_thread(&index);
	cr_expect_neq(index, 0);
	cr_expect_eq(com.seq.number, 3, "images were removed");
	expect_shown(0, "refused");
	index = 0;
	seq_load_image_in_thread(&index);
	cr_expect_eq(index, 0);
}

/* The decision was made for this: the user selects a FLIS while a script is running */
Test(flis_sequence, the_indices_of_a_script_stay_right) {
	open_frames(4);
	connect_python();
	replace_by_flis("s_00002.fit");
	cr_expect_neq(seq_load_image_or_ref(&com.seq, 1), 0);
	for (int i = 0; i < 4; i++) {
		char answer[1024] = "";
		const char index[4] = { 0, 0, 0, i };
		CommandHeader header = { .command = CMD_GET_SEQ_FRAME_FILENAME, .length = GUINT32_TO_BE(4) };
		char buffer[sizeof(header) + 4];
		memcpy(buffer, &header, sizeof(header));
		memcpy(buffer + sizeof(header), index, 4);
		process_connection(&conn, buffer, sizeof(buffer));
		ssize_t n = read(script_fd, answer, sizeof(answer) - 1);
		cr_assert_gt(n, (ssize_t)sizeof(ResponseHeader));
		gchar *name = frame_name(i);
		cr_expect(strstr(answer + sizeof(ResponseHeader), name), "image %d is %s", i,
				answer + sizeof(ResponseHeader));
		g_free(name);
	}
}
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
