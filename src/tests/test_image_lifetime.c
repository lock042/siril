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

/* What belongs to an image goes with it.  The undo and redo stacks, the history
 * and its stored states hang off com.uniq: they must not survive in the image
 * that replaces it, whichever way it is replaced, and nothing that leaves the
 * image alone may touch them. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <math.h>
#include <string.h>
#include <unistd.h>

#include "core/siril.h"
#include "algos/noise.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "stacking/stacking.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 16
#define H 12
#define LABEL "a step of the open image"

static gchar *dir, *old_dir;

static void setup(void) {
	memset(&com, 0, sizeof(com));
	com.max_thread = 1;
	com.max_images = 1;
	com.headless = FALSE;
	com.pref.ext = g_strdup(".fit");
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.pref.nde_cache_mb = 256;
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.5;
	initialize_sequence(&com.seq, FALSE);
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-lifetime-XXXXXX", NULL);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
	gfit = calloc(1, sizeof(fits));
}

static void teardown(void) {
	close_sequence(FALSE);
	release_current_single();
	if (gfit) {
		clearfits(gfit);
		free(gfit);
		gfit = NULL;
	}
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

TestSuite(image_lifetime, .init = setup, .fini = teardown);

static void fill_pixels(fits *fit, WORD value) {
	for (size_t i = 0; i < fit->naxes[0] * fit->naxes[1] * fit->naxes[2]; i++)
		fit->data[i] = value + i % 7;
}

static void fill_gfit(WORD value) {
	clearfits(gfit);
	cr_assert_eq(new_fit_image(&gfit, W, H, 1, DATA_USHORT), 0);
	fill_pixels(gfit, value);
}

static void open_image(WORD value) {
	fill_gfit(value);
	cr_assert_eq(create_uniq_from_gfit(strdup("open image"), FALSE, "generated"), 0);
}

/* What an operation does: baseline, undo state, pixels, record */
static void process(int offset) {
	nde_checkpoint_baseline_ensure(gfit, NDE_ITEM_IMAGE);
	cr_assert_eq(undo_save_state(gfit, LABEL), 0);
	for (size_t i = 0; i < W * H; i++)
		gfit->data[i] += offset;
	nde_capture_req req = { .op_id = "test.offset", .version = 1, .tier = NDE_TIER_A,
		.scope = NDE_SCOPE_LAYER, .target_item = NDE_ITEM_IMAGE,
		.params = g_strdup("offset=1"), .summary = LABEL };
	gint64 id = nde_capture(&req);
	cr_assert(id > 0);
	undo_tag_top_nde_record(id);
}

static WORD baseline_value(void) {
	fits *f = nde_state_release(nde_checkpoint_baseline_get(NDE_ITEM_IMAGE));
	cr_assert_not_null(f);
	WORD v = f->data[0];
	clearfits(f);
	free(f);
	return v;
}

static void assert_no_past(void) {
	cr_expect(!is_undo_available(), "undo states of the previous image are left");
	cr_expect(!is_redo_available(), "redo states of the previous image are left");
	cr_expect(!nde_checkpoint_baseline_exists(NDE_ITEM_IMAGE),
			"the starting state of the previous image is left");
}

/* The image is the only one with a past, and it is the right one */
static void assert_new_image(WORD value) {
	assert_no_past();
	cr_expect_eq(nde_history_live_count(), 1, "only the origin of the new image");
	process(5);
	cr_expect_eq(baseline_value(), value, "history would restart from other pixels");
	undo_display_data(UNDO);
	cr_expect_eq(gfit->data[0], value);
	cr_expect(!is_undo_available());
}

static void write_sequence(const char *name, WORD value) {
	for (int i = 1; i <= 3; i++) {
		fits *f = NULL;
		cr_assert_eq(new_fit_image(&f, W, H, 1, DATA_USHORT), 0);
		fill_pixels(f, value * i);
		gchar *file = g_strdup_printf("%s%05d.fit", name, i);
		cr_assert_eq(savefits_unrelated(file, f), 0);
		g_free(file);
		clearfits(f);
		free(f);
	}
	cr_assert(create_one_seq(name, SEQ_REGULAR));
}

static gboolean has_label(const char *file) {
	fits f = { 0 };
	cr_assert_eq(readfits(file, &f, NULL, FALSE), 0, "%s", file);
	gboolean found = FALSE;
	for (GSList *l = f.history; l; l = l->next)
		found |= strstr(l->data, LABEL) != NULL;
	clearfits(&f);
	return found;
}

/* ---- no image ---- */

Test(image_lifetime, without_an_image_there_is_no_past) {
	open_image(100);
	historic *h = NULL;
	cr_assert_eq(undo_prepare_state(gfit, FLIS_UNDO_LAYER_AUTO, LABEL, &h), 0);
	cr_assert_not_null(h);
	release_current_single();

	cr_assert_null(com.uniq);
	undo_commit(h);		/* the image was closed in the meantime */
	assert_no_past();
	cr_assert_null(undo_get_stack(UNDO));
	undo_flush();
	undo_drop_redo();
	undo_tag_top_nde_record(1);
	undo_set_top_icc(NULL, FALSE);
	flis_undo_purge_layer(1);
	cr_assert_eq(undo_display_data(UNDO), 0);
	cr_assert_eq(undo_display_data(REDO), 0);
	reset_current_single();
	release_current_single();
}

Test(image_lifetime, two_images_have_their_own_stacks) {
	open_image(100);
	process(1);
	process(1);
	single *first = com.uniq;

	com.uniq = calloc(1, sizeof(single));
	com.uniq->fit = gfit;
	com.uniq->chans = 1;
	single *second = com.uniq;
	assert_no_past();
	cr_assert_eq(undo_save_state(gfit, "second"), 0);
	gfit->data[0] = 4242;
	nde_checkpoint_baseline_ensure(gfit, NDE_ITEM_IMAGE);
	cr_expect_eq(baseline_value(), 4242);
	cr_expect_eq(g_list_length(undo_get_stack(UNDO)), 1);

	com.uniq = first;
	cr_expect_eq(g_list_length(undo_get_stack(UNDO)), 2);
	cr_expect_eq(baseline_value(), 100);
	release_current_single();
	com.uniq = second;
	cr_expect_eq(baseline_value(), 4242);
	cr_expect_eq(g_list_length(undo_get_stack(UNDO)), 1);
}

/* A sequence frame has no document: what an operation on it would store must
 * not wait for the next image */
Test(image_lifetime, nothing_is_stored_without_an_image) {
	fill_gfit(300);
	nde_state st = { .pix = gfit };
	nde_checkpoint_baseline_ensure(gfit, NDE_ITEM_IMAGE);
	nde_checkpoint_baseline_adopt(&st, NDE_ITEM_IMAGE);
	nde_checkpoint_output_store(gfit, 3, NDE_ITEM_IMAGE);
	nde_checkpoint_output_drop(3);
	nde_checkpoint_drop(NDE_ITEM_IMAGE);
	nde_checkpoint_rebind_item(NDE_ITEM_IMAGE, 1);
	nde_checkpoint_place_item(1, 0, 0);
	nde_checkpoint_purge();
	cr_expect_eq(nde_checkpoint_bytes(), 0);
	cr_expect_null(nde_checkpoint_baseline_get(NDE_ITEM_IMAGE));
	cr_expect_null(nde_checkpoint_output_get(3));

	open_image(100);
	cr_expect(!nde_checkpoint_output_exists(3));
	assert_new_image(100);
}

/* ---- ways an image is replaced ---- */

Test(image_lifetime, creating_an_image_over_another) {
	open_image(100);
	process(1);
	undo_display_data(UNDO);	/* something to redo as well */
	process(1);
	process(1);
	undo_display_data(UNDO);
	cr_assert(is_undo_available() && is_redo_available());
	single *before = com.uniq;

	open_image(5000);
	cr_expect_eq(com.uniq, before, "the main thread may be reading it");
	assert_new_image(5000);
}

/* Pixel math on the active layer of a FLIS keeps the document */
Test(image_lifetime, replacing_the_pixels_of_a_layer) {
	clearfits(gfit);
	free(gfit);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.5f), "base");
	uniq_set_active_layer(com.uniq, 0);
	cr_assert_eq(undo_save_state(gfit, LABEL), 0);
	cr_assert(is_undo_available());
	cr_assert_eq(create_uniq_from_gfit(strdup("Pixel Math result"), FALSE, "generated"), 0);
	cr_expect(!is_undo_available());
	cr_expect_eq(flis_layer_count(), 1);
}

static int fake_stack(struct stacking_args *args) {
	fits *result = &args->result;
	cr_assert_eq(new_fit_image(&result, W, H, 1, DATA_USHORT), 0);
	fill_pixels(result, 7000);
	return ST_OK;
}

Test(image_lifetime, stacking_over_another_image) {
	write_sequence("s_", 1000);
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	com.seq.current = RESULT_IMAGE;
	open_image(100);
	process(1);
	single *before = com.uniq;

	struct stacking_args *args = calloc(1, sizeof(struct stacking_args));
	init_stacking_args(args);
	args->method = fake_stack;
	args->seq = &com.seq;
	args->ref_image = 0;
	args->nb_images_to_stack = 3;
	args->description = strdup("fake");
	args->output_filename = "result.fit";
	com.headless = TRUE;	/* there is no window to show the result in */
	stack_function_handler(args);
	bgnoise_await();
	com.headless = FALSE;
	cr_assert_eq(args->retval, ST_OK);

	cr_expect_eq(com.uniq, before, "the main thread may be reading it");
	cr_expect(!has_label("result.fit"), "steps of the previous image in the stack");
	assert_new_image(7000);
	free(args->description);
	g_free(args->output_parsed_filename);
	free(args);
}

Test(image_lifetime, opening_a_sequence_over_an_image) {
	write_sequence("s_", 1000);
	open_image(100);
	process(1);
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	cr_assert(sequence_is_loaded());
	cr_expect_null(com.uniq);
	assert_no_past();
}

/* The multipoint reference frame is an image shown over a loaded sequence */
Test(image_lifetime, stepping_to_a_frame_from_an_overlay) {
	write_sequence("s_", 1000);
	cr_assert_eq(set_seq((gpointer)"s_"), FALSE);
	open_image(100);
	process(1);
	cr_assert(com.seq.current >= 0);
	cr_assert_eq(seq_load_image(&com.seq, 1, TRUE), 0);
	cr_expect_null(com.uniq);
	assert_no_past();
	cr_expect_eq(gfit->data[0], 2000);
}

Test(image_lifetime, releasing_a_flis_leaves_gfit_usable) {
	clearfits(gfit);
	free(gfit);
	com.uniq = calloc(1, sizeof(single));
	com.uniq->next_item_id = 1;
	flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.5f), "base");
	flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.25f), "top");
	uniq_set_active_layer(com.uniq, 1);
	fits *active = gfit;
	release_current_single();
	cr_assert_null(com.uniq);
	cr_assert_eq(gfit, active);
	cr_expect_float_eq(gfit->fdata[W * H - 1], 0.25f, 1e-6);
}

/* ---- things that leave it alone ---- */

Test(image_lifetime, freeing_a_sequence_keeps_the_image) {
	write_sequence("s_", 1000);
	open_image(100);
	process(1);
	sequence *seq = readseqfile("s_");
	cr_assert_not_null(seq);
	free_sequence(seq, TRUE);
	cr_assert(is_undo_available(), "the undo states of the open image are gone");
	undo_display_data(UNDO);
	cr_expect_eq(gfit->data[0], 100);
}

Test(image_lifetime, rgb_alignment_can_be_undone) {
	const int size = 128;
	clearfits(gfit);
	cr_assert_eq(new_fit_image(&gfit, size, size, 3, DATA_FLOAT), 0);
	for (int c = 0; c < 3; c++)
		for (int y = 0; y < size; y++)
			for (int x = 0; x < size; x++) {
				float dx = x - 60.f - 3 * c, dy = y - 66.f + 2 * c;
				gfit->fpdata[c][y * size + x] = 0.1f + 0.8f * expf(-(dx * dx + 2 * dy * dy) / 120.f);
			}
	cr_assert_eq(create_uniq_from_gfit(strdup("rgb"), FALSE, "generated"), 0);
	const size_t bytes = size * size * 3 * sizeof(float);
	float *before = malloc(bytes);
	memcpy(before, gfit->fdata, bytes);
	com.selection = (rectangle){ 0, 0, size, size };

	/* with the command: who saves the undo state is not the subject here */
	char line[] = "rgbalign -dft";
	cr_assert_eq(processcommand(line, TRUE), CMD_OK);
	cr_assert(memcmp(before, gfit->fdata, bytes), "nothing was aligned");
	cr_assert_eq(g_list_length(undo_get_stack(UNDO)), 1);
	undo_display_data(UNDO);
	cr_expect(!memcmp(before, gfit->fdata, bytes));
	free(before);
}

/* ---- the steps written to files ---- */

static int copy_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	return 0;
}

static void run_on_sequence(const char *prefix, gboolean fitseq) {
	sequence *seq = readseqfile("s_");
	cr_assert_not_null(seq);
	cr_assert(seq_check_basic_data(seq, FALSE) >= 0);
	struct generic_seq_args *args = create_default_seqargs(seq);
	args->image_hook = copy_hook;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = seq_finalize_hook;
	args->has_output = TRUE;
	args->output_type = DATA_USHORT;
	args->force_fitseq_output = fitseq;
	args->new_seq_prefix = strdup(prefix);
	args->load_new_sequence = FALSE;
	args->already_in_a_thread = TRUE;
	args->stop_on_error = TRUE;
	args->description = "copy";
	cr_assert(reserve_thread());
	cr_assert_eq(GPOINTER_TO_INT(generic_sequence_worker(args)), 0);
	unreserve_thread();
}

Test(image_lifetime, steps_are_written_only_where_they_belong) {
	write_sequence("s_", 1000);
	open_image(100);
	process(1);

	cr_assert_eq(savefits("image.fit", gfit), 0);
	cr_expect(has_label("image.fit"));
	fits copy = { 0 };
	cr_assert_eq(copyfits(gfit, &copy, CP_ALLOC | CP_FORMAT | CP_COPYA, -1), 0);
	cr_assert_eq(savefits("derived.fit", &copy), 0);
	cr_expect(has_label("derived.fit"), "a file made from the image");
	clearfits(&copy);

	/* twice: the first run must not be what makes the second one right */
	run_on_sequence("a_", FALSE);
	run_on_sequence("b_", FALSE);
	cr_expect(!has_label("a_s_00001.fit"));
	cr_expect(!has_label("b_s_00002.fit"));
	run_on_sequence("c_", TRUE);
	cr_expect(!has_label("c_s_.fit"), "written by the writer thread");

	cr_assert_eq(savefits("image2.fit", gfit), 0);
	cr_expect(has_label("image2.fit"), "the exclusion must end");
}

/* ---- threads ---- */

static gint stop_readers;

static gpointer reader(gpointer arg) {
	(void)arg;
	while (!g_atomic_int_get(&stop_readers)) {
		GPtrArray *all = nde_history_snapshot_all(NULL);
		if (all)
			g_ptr_array_unref(all);
		nde_checkpoint_baseline_exists(NDE_ITEM_IMAGE);
		nde_checkpoint_bytes();
	}
	return NULL;
}

Test(image_lifetime, readers_during_a_replacement) {
	open_image(100);
	GThread *threads[3];
	g_atomic_int_set(&stop_readers, 0);
	for (int i = 0; i < 3; i++)
		threads[i] = g_thread_new("reader", reader, NULL);
	for (int i = 0; i < 300; i++) {
		process(1);
		open_image(100 + i);
	}
	g_atomic_int_set(&stop_readers, 1);
	for (int i = 0; i < 3; i++)
		g_thread_join(threads[i]);
	assert_new_image(399);
}
