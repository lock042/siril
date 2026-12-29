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
 * is removed from the sequence, no frame turns into a layered image, and what is
 * made from a sequence is never a FLIS. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <string.h>
#include <unistd.h>

#include "core/siril.h"
#include "algos/siril_random.h"
#include "algos/statistics.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/processing.h"
#include "core/proto.h"
#include "io/conversion.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"
#include "registration/mpp/mpp_frames.h"
#include "stacking/stacking.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 16
#define HEIGHT 12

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
	fits *f = flis_test_make_mono_fits(W, HEIGHT, 0.25f);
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
			write_plain(name);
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

/* checks the .seq file: the numbers of the files in the sequence, and its reference */
static void expect_saved(int reference, int nb, const int *filenums) {
	sequence *seq = readseqfile("s_.seq");
	cr_assert_not_null(seq);
	cr_expect_eq(seq->number, nb, "%d images saved", seq->number);
	cr_expect_eq(seq->selnum, nb);
	cr_expect_eq(seq->reference_image, reference, "reference %d saved", seq->reference_image);
	for (int i = 0; i < nb && i < seq->number; i++)
		cr_expect_eq(seq->imgparam[i].filenum, filenums[i]);
	free_sequence(seq, TRUE);
}
#define EXPECT_SAVED(reference, ...) do { \
	const int nums[] = { __VA_ARGS__ }; \
	expect_saved(reference, G_N_ELEMENTS(nums), nums); \
} while (0)

/* The files are not opened to make a sequence of them, the FLIS is found when
 * it is used */
Test(flis_sequence, a_flis_file_is_found_when_it_is_read) {
	write_frames(2);
	cr_expect(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_null(com.uniq);
	fits f = { 0 };
	cr_expect_eq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), FITS_IS_FLIS);
	clearfits(&f);
	cr_expect_eq(com.seq.number, 3, "only a selection removes it");
	cr_expect_eq(seq_load_image(&com.seq, 1, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 2);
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

/* The first image read is the reference image, the next valid one replaces it */
Test(flis_sequence, opening_a_sequence_whose_first_image_is_a_flis) {
	write_n_frames(4, 1);
	replace_by_flis("s_00002.fit");
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 2);
	cr_expect_eq(com.seq.current, 0);
	cr_expect_eq(com.seq.imgparam[0].filenum, 3);
	cr_expect_not_null(gfit->fdata);
	cr_expect_null(com.uniq);
	EXPECT_SAVED(-1, 3, 4);
	cr_expect(is_flis_file("s_00001.fit") && is_flis_file("s_00002.fit"), "the files are kept");
}

Test(flis_sequence, opening_a_sequence_whose_reference_became_a_flis) {
	for (int command = 0; command < 2; command++) {
		write_frames(0);
		cr_assert(create_one_seq("s_", SEQ_REGULAR));
		cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
		com.seq.reference_image = 1;
		writeseqfile(&com.seq);	/* with the number of layers */
		close_sequence(FALSE);
		replace_by_flis("s_00002.fit");
		if (command) {
			sequence *seq = load_sequence("s_", NULL);
			cr_assert_not_null(seq);
			cr_expect_eq(seq->number, 2);
			cr_expect_eq(seq->rx, W);
			free_sequence(seq, TRUE);
		} else {
			cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
			cr_expect_eq(com.seq.number, 2);
			cr_expect_eq(com.seq.current, 0);
			close_sequence(FALSE);
		}
		EXPECT_SAVED(0, 1, 3);
	}
}

Test(flis_sequence, opening_a_sequence_of_flis_files_fails) {
	write_frames(1);
	replace_by_flis("s_00002.fit");
	replace_by_flis("s_00003.fit");
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_expect_eq(set_seq((gpointer)"s_"), TRUE);
	cr_expect(!sequence_is_loaded());
	cr_expect_null(com.uniq);
	cr_expect_null(load_sequence("s_", NULL));
	EXPECT_SAVED(-1, 1, 2, 3);
}

/* The .seq of a loaded sequence is not changed behind its back */
Test(flis_sequence, a_command_does_not_change_the_loaded_sequence) {
	write_frames(0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	replace_by_flis("s_00001.fit");
	cr_expect_null(load_sequence("s_", NULL));
	cr_expect_eq(com.seq.number, 3);
	EXPECT_SAVED(-1, 1, 2, 3);
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_expect_eq(com.seq.number, 2);
}

/* ---- selecting frames ---- */

static void open_frames(int nb) {
	write_n_frames(nb, 0);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_assert_eq(com.seq.current, 0);
}

Test(flis_sequence, selecting_a_flis_keeps_the_current_frame) {
	open_frames(4);
	cr_assert_eq(seq_load_image(&com.seq, 2, TRUE), 0);
	replace_by_flis("s_00002.fit");
	replace_by_flis("s_00004.fit");
	const float *pixels = gfit->fdata;
	gfit->fdata[5] = 0.875f;	/* not saved */
	com.selection = (rectangle){ 1, 2, 3, 4 };

	cr_expect_eq(seq_load_image_or_ref(&com.seq, 1), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_eq(com.seq.current, 1);
	cr_expect_eq(com.seq.imgparam[com.seq.current].filenum, 3);
	EXPECT_SAVED(-1, 1, 3, 4);
	cr_expect_eq(seq_load_image_or_ref(&com.seq, 2), FITS_IS_FLIS);
	cr_expect_eq(com.seq.current, 1);
	cr_expect_eq(com.seq.end, 3);
	EXPECT_SAVED(-1, 1, 3);

	cr_expect_eq(gfit->fdata, pixels);
	cr_expect_eq(gfit->fdata[5], 0.875f);
	cr_expect_eq(com.selection.w, 3);
	cr_expect(is_flis_file("s_00002.fit") && is_flis_file("s_00004.fit"));
	cr_expect_eq(seq_load_image_or_ref(&com.seq, 0), 0, "the others can be selected");
	cr_expect_eq(com.seq.current, 0);
	cr_expect_null(com.uniq);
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
	fits f = { 0 };
	cr_expect_eq(seq_read_frame(&com.seq, 1, &f, FALSE, -1), FITS_IS_FLIS);
	cr_expect_eq(seq_read_frame_metadata(&com.seq, 1, &f), FITS_IS_FLIS);
	clearfits(&f);
	cr_expect_eq(seq_load_image(&com.seq, 1, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 2);
}

/* Any other failure still ends on the reference image */
Test(flis_sequence, a_missing_frame_is_replaced_by_the_reference) {
	open_frames(4);
	com.seq.reference_image = 1;
	g_unlink("s_00004.fit");
	cr_expect_eq(seq_load_image_or_ref(&com.seq, 3), 1);
	cr_expect_eq(com.seq.current, 1);
	cr_expect_eq(com.seq.number, 4);
	replace_by_flis("s_00002.fit");
	cr_expect_eq(seq_load_image_or_ref(&com.seq, 3), 1);
	cr_expect_eq(com.seq.number, 3, "the reference was a FLIS");
	cr_expect_eq(com.seq.current, com.seq.reference_image);
	cr_expect_not_null(gfit->fdata);
}

Test(flis_sequence, the_displayed_frame_became_a_flis) {
	open_frames(3);
	cr_assert_eq(seq_load_image(&com.seq, 2, TRUE), 0);
	replace_by_flis("s_00003.fit");
	cr_expect_eq(seq_load_image(&com.seq, 2, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 2);
	cr_expect_eq(com.seq.current, 1, "the frame next to it is displayed");
	cr_expect_not_null(gfit->fdata);
}

Test(flis_sequence, the_last_image_is_not_removed) {
	open_frames(2);
	replace_by_flis("s_00002.fit");
	cr_expect_eq(seq_load_image(&com.seq, 1, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 1);
	replace_by_flis("s_00001.fit");
	const float *pixels = gfit->fdata;
	cr_expect_eq(seq_load_image(&com.seq, 0, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 1);
	cr_expect_eq(com.seq.current, 0);
	cr_expect_eq(gfit->fdata, pixels);
	EXPECT_SAVED(-1, 1);
}

Test(flis_sequence, nothing_is_removed_during_a_processing) {
	open_frames(3);
	replace_by_flis("s_00002.fit");
	cr_assert(reserve_thread());
	cr_expect_eq(seq_load_image(&com.seq, 1, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 3);
	cr_expect_eq(com.seq.current, 0);
	cr_expect(processing_is_job_active(), "the reservation was lost");
	unreserve_thread();
	cr_expect_eq(seq_load_image(&com.seq, 1, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.number, 2);
	cr_expect(!processing_is_job_active());
}

/* Everything that is indexed by image follows */
Test(flis_sequence, the_data_of_the_other_frames_is_kept) {
	enum { N = 5, REMOVED = 2 };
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

	replace_by_flis("s_00003.fit");
	cr_expect_eq(seq_load_image(seq, REMOVED, TRUE), FITS_IS_FLIS);
	cr_assert_eq(seq->number, N - 1);
	cr_expect_eq(seq->selnum, N - 1);
	cr_expect_eq(seq->reference_image, 2);
	for (int i = 0; i < N - 1; i++) {
		int old = i < REMOVED ? i : i + 1;
		cr_expect_eq(seq->imgparam[i].filenum, old + 1);
		cr_expect_eq(g_date_time_get_day_of_month(seq->imgparam[i].date_obs), old + 1);
		cr_expect_eq(seq->regparam[0][i].fwhm, old + 1.f);
		cr_expect_eq(seq->regparam[0][i].H.h02, old);
		cr_expect_eq(seq->regparam[0][i].fwhm_data, seq->photometry[0][i]);
		cr_expect_eq(seq->photometry[0][i]->mag, old);
		cr_expect_eq(seq->photometry[1][i]->mag, 10 + old);
		cr_expect_eq(seq->stats[0][i]->mean, old);
		cr_expect_eq(seq->fptr[i], fptr[old]);
		for (int j = i + 1; j < N - 1; j++) {
			int oldj = j < REMOVED ? j : j + 1;
			overlap_stats_t *o = &seq->ostats[0][get_ijth_pair_index(N - 1, i, j)];
			if (old == 0 && oldj == 4)
				cr_expect_eq(o->i, -1);
			else {
				cr_expect(o->i == i && o->j == j);
				cr_expect_eq(o->Nij, 10 * old + oldj);
			}
		}
	}
	EXPECT_SAVED(2, 1, 2, 4, 5);
}

Test(flis_sequence, the_reference_frame_is_removed) {
	open_frames(4);
	com.seq.reference_image = 2;
	com.seq.imgparam[0].incl = FALSE;
	com.seq.selnum = 3;
	replace_by_flis("s_00003.fit");
	cr_expect_eq(seq_load_image(&com.seq, 2, TRUE), FITS_IS_FLIS);
	cr_expect_eq(com.seq.reference_image, 1, "the first that is included");
	cr_expect_eq(com.seq.selnum, 2);
	cr_expect_eq(com.seq.current, 0);
}

/* ---- the setref command ---- */

static int setref(const char *number) {
	word[0] = "setref"; word[1] = "s_"; word[2] = (char *)number; word[3] = NULL;
	return process_set_ref(3);
}

Test(flis_sequence, setref_on_the_loaded_sequence) {
	for (int script = 0; script < 2; script++) {
		open_frames(4);
		cr_expect_eq(setref("2"), CMD_OK);
		cr_expect_eq(com.seq.reference_image, 1);
		cr_expect_eq(com.seq.current, 1);
		replace_by_flis("s_00001.fit");
		com.script = script;
		cr_expect_neq(setref("1"), CMD_OK);
		com.script = FALSE;
		cr_expect_eq(com.seq.number, 3);
		cr_expect_eq(com.seq.reference_image, 0, "still the same image");
		cr_expect_eq(com.seq.current, 0);
		EXPECT_SAVED(0, 2, 3, 4);
		close_sequence(FALSE);
	}
}

Test(flis_sequence, setref_on_another_sequence) {
	write_n_frames(4, 3);
	cr_assert(create_one_seq("s_", SEQ_REGULAR));
	com.script = TRUE;
	cr_expect_neq(setref("3"), CMD_OK);
	EXPECT_SAVED(-1, 1, 2, 4);
	cr_expect_eq(setref("3"), CMD_OK);
	EXPECT_SAVED(2, 1, 2, 4);
	/* loading it for the command changes the numbers, which are not those that were meant */
	replace_by_flis("s_00004.fit");
	cr_expect_neq(setref("2"), CMD_OK);
	EXPECT_SAVED(0, 1, 2);
	cr_expect_eq(setref("2"), CMD_OK);
	EXPECT_SAVED(1, 1, 2);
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
	cr_expect_neq(mpp_seq_read_frame(&com.seq, 1, &f, FALSE, -1, FALSE), 0);
	clearfits(&f);
	cr_expect_eq(com.seq.number, 3, "a processing uses the indices");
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

/* Reading does not renumber the frames, a script loops on them */
Test(flis_sequence, python_gets_an_error_for_a_flis_frame) {
	open_frames(3);
	connect_python();
	replace_by_flis("s_00002.fit");
	const char header[4] = { 0, 0, 0, 1 };
	const char pixels[6] = { 0, 0, 0, 0, 0, 1 }, preview[6] = { 1, 0, 0, 0, 0, 1 };
	const char image[7] = { 0, 0, 0, 1, 1, 0, 0 }, metadata[7] = { 0, 0, 0, 1, 0, 0, 0 };
	cr_expect_eq(request(CMD_GET_SEQ_FRAME_HEADER, header, 4, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_PIXELDATA, pixels, 6, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_PIXELDATA, preview, 6, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_IMAGE, image, 7, NULL), STATUS_ERROR);
	cr_expect_eq(request(CMD_GET_SEQ_IMAGE, metadata, 7, NULL), STATUS_ERROR);
	cr_expect_eq(com.seq.number, 3);
	const char other[4] = { 0, 0, 0, 2 };
	cr_expect_eq(request(CMD_GET_SEQ_FRAME_HEADER, other, 4, NULL), STATUS_OK);
}

Test(flis_sequence, python_gets_an_error_when_selecting_a_flis_frame) {
	open_frames(3);
	connect_python();
	replace_by_flis("s_00002.fit");
	const char *command = "setref s_ 2";
	int32_t value = CMD_OK;
	cr_expect_eq(request(CMD_SEND_COMMAND, command, strlen(command), &value), STATUS_OK);
	cr_expect_neq(value, CMD_OK, "cmd() raises the error from this value");
	cr_expect_eq(com.seq.number, 2);
	cr_expect_eq(com.seq.current, 0);

	int index = 1;
	replace_by_flis("s_00003.fit");
	seq_load_image_in_thread(&index);
	cr_expect_eq(index, FITS_IS_FLIS);
	index = 0;
	seq_load_image_in_thread(&index);
	cr_expect_eq(index, 0);
}
#endif
