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

/* Steps of Python scripts in the history, core/nde/nde_script_scope.c: cases that
 * test_nde_scripts_together.c leaves out.  Written after the code.  The scripts are
 * only identities here, given to the thread of the test. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command_line_processor.h"
#include "core/masks.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_script_scope.h"
#include "core/processing.h"
#include "core/siril.h"
#include "core/undo.h"
#include "io/image_format_flis.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static int A, B, C;       /* their addresses are the connections */
static gchar *dir, *file;

static void setup(void) {
	flis_test_init_com();
	com.pref.nde_cache_mb = 256;
	com.pref.ext = g_strdup(".fit");
	com.headless = TRUE;
	com.script = FALSE;     /* undo works */
	processing_system_init();
	for (int k = 1; k <= 2; k++)
		cr_assert_eq(flis_test_add_layer(flis_test_make_mono_fits(16, 12, 0.1f * k), "layer")->item_id, k);
	uniq_set_active_layer(com.uniq, 1);
	dir = g_dir_make_tmp("siril_steps_XXXXXX", NULL);
	file = g_build_filename(dir, "tool.py", NULL);
	cr_assert(g_file_set_contents(file, "pass\n", -1, NULL));
	nde_script_open(&A, file);
}

static void teardown(void) {
	processing_mark_python_comm_thread_of(NULL);
	nde_script_end(&A);
	nde_script_end(&B);
	nde_script_end(&C);
	processing_system_shutdown();
	flis_test_cleanup_com();
	g_unlink(file);
	g_rmdir(dir);
}

TestSuite(nde_script_steps, .init = setup, .fini = teardown, .timeout = 30);

static void as(gpointer who) {
	processing_mark_python_comm_thread_of(who);
}

/* A script writes: every pixel becomes @value */
static void writes(gpointer who, float value) {
	as(who);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), TRUE));
	g_rw_lock_writer_lock(&gfit->rwlock);
	for (int i = 0; i < 16 * 12; i++)
		gfit->fdata[i] = value;
	g_rw_lock_writer_unlock(&gfit->rwlock);
	as(NULL);
}

static void tells(gpointer who, const char *args) {
	as(who);
	nde_script_scope_record_args(args);
	as(NULL);
}

/* The steps in the history: "2b" is an opaque one on layer 2, "1c" can be repeated */
static void expect_steps(const char *expected) {
	GString *s = g_string_new(NULL);
	GPtrArray *log = nde_history_snapshot(NULL);
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		g_string_append_printf(s, "%s%d%c", i ? " " : "", r->target_item_id, "abc"[r->tier == NDE_TIER_A ? 0 : r->tier == NDE_TIER_B ? 1 : 2]);
	}
	if (log)
		g_ptr_array_unref(log);
	cr_expect_str_eq(s->str, expected);
	g_string_free(s, TRUE);
}

Test(nde_script_steps, copies_of_one_script_and_a_third_one) {
	nde_script_open(&B, file);
	nde_script_open(&C, NULL);
	writes(&A, 0.5f);
	writes(&B, 0.6f);
	writes(&C, 0.7f);
	writes(&A, 0.8f);
	nde_script_end(&B);
	expect_steps("2b 2b 2b");
	nde_script_end(&A);
	expect_steps("2b 2b 2b 2b");
}

Test(nde_script_steps, saving_has_the_step_and_does_not_split_it) {
	gchar *name = g_build_filename(dir, "saved.fit", NULL);
	writes(&A, 0.5f);
	cr_assert_eq(save_flis(name), 0);
	expect_steps("2b");
	writes(&A, 0.6f);
	nde_script_step_close();
	expect_steps("2b");
	writes(&A, 0.2f);       /* as at the beginning */
	nde_script_end(&A);
	expect_steps("");
	cr_expect_eq(load_flis(name), 0);
	expect_steps("2b");
	g_unlink(name);
	g_free(name);
}

Test(nde_script_steps, the_document_is_replaced) {
	writes(&A, 0.5f);
	nde_history_attach(NULL);       /* as when an image is loaded */
	nde_script_end(&A);
	expect_steps("");
}

Test(nde_script_steps, a_layer_is_gone) {
	writes(&A, 0.5f);
	as(NULL);
	flis_layer_remove(com.uniq->layers->next->data);
	nde_script_end(&A);
	expect_steps("");
}

/* Its own undo entry: undoing it is a part of what it does */
Test(nde_script_steps, the_undo_entry_of_the_script) {
	as(&A);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), TRUE));
	cr_assert_eq(undo_save_state(gfit, "before the script"), 0);
	undo_tag_top_script_step(nde_script_step_number());
	writes(&A, 0.5f);
	undo_display_data(UNDO);
	cr_expect_float_eq(gfit->fdata[0], 0.2f, 1e-6);
	nde_script_step_close();
	expect_steps("");
}

Test(nde_script_steps, redo_of_the_undo_entry_of_the_script) {
	as(&A);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), TRUE));
	cr_assert_eq(undo_save_state(gfit, "before the script"), 0);
	undo_tag_top_script_step(nde_script_step_number());
	writes(&A, 0.5f);
	undo_display_data(UNDO);
	undo_display_data(REDO);
	cr_expect_float_eq(gfit->fdata[0], 0.5f, 1e-6);
	nde_script_end(&A);
	expect_steps("2b");
}

/* Only the mask changes: this is a step, whatever the pixels are */
Test(nde_script_steps, a_mask) {
	as(&A);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), FALSE));
	nde_script_step_note_mask();
	as(NULL);
	nde_script_end(&A);
	expect_steps("2b");
}

Test(nde_script_steps, a_mask_that_could_not_be_made) {
	as(&A);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), FALSE));
	as(NULL);
	writes(&A, 0.5f);
	nde_script_end(&A);
	expect_steps("2b");
}

/* A record that did not announce itself, with the image before it */
Test(nde_script_steps, someone_else_without_notice) {
	writes(&A, 0.5f);
	fits *before = flis_test_make_mono_fits(16, 12, 0.5f);
	for (int i = 0; i < 16 * 12; i++)
		gfit->fdata[i] = 0.9f;
	nde_state pre = { .pix = before };
	nde_capture_req req = { .op_id = "test.other", .version = 1, .summary = "other",
		.tier = NDE_TIER_B, .scope = NDE_SCOPE_LAYER, .target_item = 2, .pre = &pre, .post = gfit };
	cr_assert_gt(nde_capture(&req), 0);
	nde_script_end(&A);
	expect_steps("2b 2b");
	clearfits(before);
	free(before);
}

/* Running the script again does what the arguments tell, no more */
Test(nde_script_steps, arguments_for_one_step) {
	writes(&A, 0.5f);
	tells(&A, "x");
	nde_script_step_close();
	writes(&A, 0.6f);
	tells(&A, "y");
	nde_script_end(&A);
	expect_steps("2c 2c");
}

Test(nde_script_steps, arguments_for_two_layers) {
	writes(&A, 0.5f);
	uniq_set_active_layer(com.uniq, 0);
	writes(&A, 0.6f);
	tells(&A, "x");
	nde_script_step_close();
	expect_steps("2b 1b");
	writes(&A, 0.7f);
	tells(&A, "y");
	nde_script_end(&A);
	expect_steps("2b 1b 1c");
}

Test(nde_script_steps, arguments_after_an_operation_that_records_itself) {
	as(&A);
	nde_script_step_close_for_record();
	writes(&A, 0.5f);
	tells(&A, "x");
	nde_script_end(&A);
	expect_steps("2b");
}

/* ---- someone else looks or works while the script has the image: these were
 * written before the code that they test ---- */

static void look_at_history(void) {
	GPtrArray *all = nde_history_snapshot_all(NULL);
	if (all)
		g_ptr_array_unref(all);
}

/* image_lock(), and the step that is opened before the first change */
static void has_image(gpointer who) {
	as(who);
	cr_assert_eq(claim_thread_for_python(), 0);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), TRUE));
	as(NULL);
}

static void gives_back(gpointer who) {
	as(who);
	python_releases_thread();
	as(NULL);
}

static void put_all(float value) {
	g_rw_lock_writer_lock(&gfit->rwlock);
	for (int i = 0; i < 16 * 12; i++)
		gfit->fdata[i] = value;
	g_rw_lock_writer_unlock(&gfit->rwlock);
}

Test(nde_script_steps, history_shown_just_before_the_change) {
	has_image(&A);
	look_at_history();
	put_all(0.5f);
	gives_back(&A);
	nde_script_end(&A);
	expect_steps("2b");
}

Test(nde_script_steps, step_closed_just_before_the_change) {
	has_image(&A);
	nde_script_step_close();      /* as a preview does */
	put_all(0.5f);
	gives_back(&A);
	nde_script_end(&A);
	expect_steps("2b");
}

Test(nde_script_steps, saved_between_two_changes_of_one_access) {
	has_image(&A);
	put_all(0.5f);
	nde_script_step_close();
	expect_steps("2b");
	put_all(0.6f);
	gives_back(&A);
	nde_script_end(&A);
	expect_steps("2b");
}

Test(nde_script_steps, history_shown_before_the_arguments_are_told) {
	writes(&A, 0.5f);
	look_at_history();
	expect_steps("2b");
	tells(&A, "x");
	nde_script_end(&A);
	expect_steps("2c");
}

Test(nde_script_steps, history_shown_twice_before_the_arguments_are_told) {
	writes(&A, 0.5f);
	look_at_history();
	writes(&A, 0.6f);
	look_at_history();
	tells(&A, "x");
	nde_script_end(&A);
	expect_steps("2c");
}

Test(nde_script_steps, history_shown_and_two_layers_before_the_arguments) {
	writes(&A, 0.5f);
	look_at_history();
	uniq_set_active_layer(com.uniq, 0);
	writes(&A, 0.6f);
	look_at_history();
	tells(&A, "x");
	nde_script_end(&A);
	expect_steps("2b 1b");
}

/* The mask is set under the lock of the image; the other one waits for that lock */
static gpointer closes(gpointer p) {
	(void)p;
	nde_script_step_close();
	return NULL;
}

Test(nde_script_steps, mask_set_while_someone_waits_for_the_image) {
	has_image(&A);
	as(&A);
	g_rw_lock_writer_lock(&gfit->rwlock);
	GThread *other = g_thread_new("other", closes, NULL);
	g_usleep(300000);
	cr_expect(nde_script_is_origin());
	nde_script_step_note_mask();
	g_rw_lock_writer_unlock(&gfit->rwlock);
	g_thread_join(other);
	gives_back(&A);
	nde_script_end(&A);
	expect_steps("2b");
}

/* A script that can be repeated writes pixels, then uses a command, then tells its
 * arguments: one step, whether or not the window has drawn the history between
 * the first two.  (A script that can be repeated is run as a whole, NDE.rst.) */
static void writes_then_command(gboolean drawn) {
	com.headless = FALSE;
	as(&A);
	nde_script_scope_declare_replayable("k:float");
	as(NULL);
	writes(&A, 0.5f);
	if (drawn) {
		GPtrArray *shown = nde_history_snapshot_all(NULL);	/* as the History window */
		if (shown)
			g_ptr_array_unref(shown);
	}
	as(&A);
	cr_assert_eq(processcommand("mtf 0 0.3 1", TRUE), 0);
	waiting_for_thread();
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
	as(NULL);
	tells(&A, "k=0.5");
	nde_script_end(&A);
	com.headless = TRUE;
	cr_expect_float_eq(gfit->fdata[0], 0.7f, 1e-5);	/* (m - 1) x / ((2 m - 1) x - m) */
	expect_steps("2c");
}
Test(nde_script_steps, control_pixels_and_command_of_a_repeatable_script) { writes_then_command(FALSE); }
Test(nde_script_steps, history_drawn_between_pixels_and_command_of_a_repeatable_script) { writes_then_command(TRUE); }
