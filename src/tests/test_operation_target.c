/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://siril.org
 *
 * Siril is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

/*
 * test_operation_target — another layer is asked for while an operation runs
 * (findings A1, A3, A4, A6, A7b, A9, A10 of the final audit).
 *
 * Where the expectations come from:
 *  - Maintainer, 2026-12-30: selecting another layer is refused during every
 *    operation; flis_active_layer from another script or typed during a job fails
 *    with an error, and a script may use it inside its own image_lock().
 *  - The result, the undo entry, the step of the history, the mask and the
 *    position belong to the layer on which the operation was started.  So with
 *    the attempt the document, its history and its undo entries are the same as
 *    in a run without it, also after the undo.  That run is made here each time.
 *
 * The attempt comes at a chosen moment: a job that waits before it enters the
 * worker, a lock that the worker needs, a hook that waits.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "algos/geometry.h"
#include "core/masks.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void open_layers(void) {
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	DO("flis_active_layer A");
}
static void setup(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 1);
	write_start_image("b.fit", 1, 1);
	open_layers();
}
static void setup_plain(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 1);
	DO("load a.fit");
}
TestSuite(operation_target, .init = setup, .fini = session_end, .timeout = 20);
TestSuite(operation_target_plain, .init = setup_plain, .fini = session_end, .timeout = 20);

static gint begun, may_go;

static void pause_here(void) {
	g_atomic_int_set(&begun, 1);
	for (int i = 0; i < 100000 && !g_atomic_int_get(&may_go); i++)
		g_usleep(100);
}

static void wait_begun(void) {
	for (int i = 0; i < 50000 && !g_atomic_int_get(&begun); i++)
		g_usleep(100);
	cr_assert(g_atomic_int_get(&begun), "setup: the operation does not start");
}

static void wait_end(void) {
	g_atomic_int_set(&may_go, 1);
	waiting_for_thread();
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
	g_usleep(2000);
}

/* ---- operations that wait at a chosen moment */

static int halve(struct generic_img_args *args, fits *fit, int threads) {
	for (size_t i = 0; i < fit->rx * fit->ry; i++)
		fit->fdata[i] *= 0.5f;
	return 0;
}
static int pause_and_halve(struct generic_img_args *args, fits *fit, int threads) {
	pause_here();
	return halve(args, fit, threads);
}
static const op_descriptor op_halve = { .id = "test.halve", .version = 1, .image_hook = halve, .description = "Halve" };
static const op_descriptor op_pause_halve = { .id = "test.halve", .version = 1, .image_hook = pause_and_halve, .description = "Halve" };

static gpointer image_worker_later(gpointer p) { pause_here(); return generic_image_worker(p); }
static gpointer mask_worker_later(gpointer p) { pause_here(); return generic_mask_worker(p); }

static struct generic_img_args *image_args(const op_descriptor *op) {
	struct generic_img_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->op = op;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	return args;
}

static void start_before_worker(void) {
	cr_assert(start_in_new_thread(image_worker_later, image_args(&op_halve)));
	wait_begun();
}

static void start_crop_before_worker(void) {
	struct crop_args *crop = new_crop_args();
	crop->area = (rectangle){ 5, 4, 30, 20 };
	struct generic_img_args *args = image_args(&op_desc_crop);
	args->user = crop;
	args->geometry_changing = TRUE;
	cr_assert(start_in_new_thread(image_worker_later, args));
	wait_begun();
}

static void start_masked_in_hook(void) {
	struct generic_img_args *args = image_args(&op_pause_halve);
	args->mask_aware = TRUE;
	cr_assert(start_in_new_thread(generic_image_worker, args));
	wait_begun();
}

/* The upper half of the mask is set, the rest not */
static int half_mask(struct generic_mask_args *args) {
	fits *f = args->fit;
	const size_t n = f->rx * f->ry;
	if (f->mask)
		free_mask(f->mask);
	f->mask = calloc(1, sizeof(mask_t));
	f->mask->bitpix = 8;
	f->mask->data = calloc(1, n);
	memset(f->mask->data, 255, n / 2);
	return 0;
}
static const op_descriptor op_half_mask = { .id = "test.half_mask", .version = 1, .mask_hook = half_mask, .description = "Half mask" };

static struct generic_mask_args *mask_args(void) {
	struct generic_mask_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->op = &op_half_mask;
	args->command = TRUE;
	args->mask_creation = TRUE;
	return args;
}

static void make_mask(void) {
	cr_assert(start_in_new_thread(generic_mask_worker, mask_args()));
	wait_end();
	cr_assert(gfit->mask && gfit->mask_active, "setup: no mask");
}

static void start_mask_before_worker(void) {
	cr_assert(start_in_new_thread(mask_worker_later, mask_args()));
	wait_begun();
}

/* The worker takes this lock before it copies the image */
static void start_command_before_copy(const char *line) {
	g_rw_lock_writer_lock(&com.pref_rwlock);
	cr_assert_eq(processcommand(line, FALSE), CMD_OK);
	g_usleep(50000);
}
static void start_fmul_before_copy(void) { start_command_before_copy("fmul 0.5"); }
static void start_crop_before_copy(void) { start_command_before_copy("crop 5 4 30 20"); }

/* ---- the comparison */

static void run(void (*start)(void), gboolean locked, gboolean attempt, gchar **done, gchar **undone) {
	begun = may_go = 0;
	start();
	if (attempt)
		processcommand("flis_active_layer B", FALSE);
	if (locked)
		g_rw_lock_writer_unlock(&com.pref_rwlock);
	wait_end();
	DO("flis_active_layer A");
	*done = everything();
	undo_display_data(UNDO);
	DO("flis_active_layer A");
	gchar *d = document_text();	/* the redo stack is judged by the first text */
	*undone = d;
}

/* anew: makes the document again for the second run, where an operation done again after an
 * undo gives another number: a mask is a new item then, with or without an attempt */
static void same_as_without_attempt_in(void (*anew)(void), void (*start)(void), gboolean locked) {
	gchar *before = document_text(), *done, *undone, *done2, *undone2;
	run(start, locked, FALSE, &done, &undone);
	cr_assert_str_neq(done, before, "setup: the operation does nothing");
	cr_assert_str_eq(undone, before, "setup: the undo does not give the document from before");
	if (anew) {
		anew();
		gchar *again = document_text();
		cr_assert_str_eq(again, before, "setup: not the same document");
		g_free(again);
	}
	run(start, locked, TRUE, &done2, &undone2);
	cr_expect_str_eq(done2, done, "with the attempt to select B the operation on A gives:\n%s\ninstead of:\n%s", done2, done);
	cr_expect_str_eq(undone2, before, "undo gives:\n%s\ninstead of:\n%s", undone2, before);
	g_free(before); g_free(done); g_free(undone); g_free(done2); g_free(undone2);
}
static void same_as_without_attempt(void (*start)(void), gboolean locked) {
	same_as_without_attempt_in(NULL, start, locked);
}

/* A3 */
Test(operation_target, before_the_worker) { same_as_without_attempt(start_before_worker, FALSE); }
Test(operation_target, before_the_worker_crop) { same_as_without_attempt(start_crop_before_worker, FALSE); }
/* A4 */
Test(operation_target, before_the_copy) { same_as_without_attempt(start_fmul_before_copy, TRUE); }
Test(operation_target, before_the_copy_crop) { same_as_without_attempt(start_crop_before_copy, TRUE); }
/* A6 */
Test(operation_target, mask_operation) { same_as_without_attempt_in(open_layers, start_mask_before_worker, FALSE); }
/* A1; where the mask is 0 the pixels stay, calculated here too */
Test(operation_target, blend_with_the_mask) {
	make_mask();
	same_as_without_attempt(start_masked_in_hook, FALSE);
	DO("flis_active_layer A");
	gchar *done, *undone;
	run(start_masked_in_hook, FALSE, TRUE, &done, &undone);
	g_free(done); g_free(undone);
	undo_display_data(REDO);
	const float *p = flis_layer_get_by_id(1)->fit->fdata;
	for (int i = 0; i < SW * SH; i++)
		cr_assert_float_eq(p[i], start_value(0, 0, i) * (i < SW * SH / 2 ? .5f : 1.f), 1e-6, "pixel %d is %g", i, p[i]);
}

/* ---- flis_active_layer */

Test(operation_target, refused_while_an_operation_runs) {
	begun = may_go = 0;
	cr_assert(start_in_new_thread(generic_image_worker, image_args(&op_pause_halve)));
	wait_begun();
	g_string_truncate(said, 0);
	const int r = processcommand("flis_active_layer B", FALSE);
	const gint active = flis_active_layer()->item_id;
	cr_expect_neq(r, CMD_OK, "flis_active_layer is accepted while an operation runs");
	cr_expect_eq(active, 1, "layer %d is active while an operation runs", active);
	cr_expect_gt(said->len, 60, "refused without a reason: %s", said->str);
	/* what is active may be asked */
	cr_expect_eq(processcommand("flis_active_layer", FALSE), CMD_OK);
	wait_end();
	cr_expect_eq(flis_active_layer()->item_id, 1);
	DO("flis_active_layer B");
	cr_expect_eq(gfit, flis_layer_get_by_id(2)->fit);
}

static int one, two;	/* their addresses stand for two Python scripts */
struct script_command { gpointer script; const char *line; gint result, returned; };

static gpointer script_command(gpointer p) {
	struct script_command *c = p;
	processing_mark_python_comm_thread_of(c->script);
	c->result = processcommand(c->line, FALSE);
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

Test(operation_target, refused_for_a_script_while_an_operation_runs) {
	begun = may_go = 0;
	cr_assert(start_in_new_thread(generic_image_worker, image_args(&op_pause_halve)));
	wait_begun();
	struct script_command c = { &one, "flis_active_layer B" };
	g_thread_join(g_thread_new("one", script_command, &c));
	cr_expect_neq(c.result, CMD_OK, "accepted while an operation of the user runs");
	cr_expect_eq(flis_active_layer()->item_id, 1);
	wait_end();
	g_thread_join(g_thread_new("one", script_command, &c));
	cr_expect_eq(c.result, CMD_OK, "refused although nothing runs any more");
	cr_expect_eq(flis_active_layer()->item_id, 2);
}

Test(operation_target, a_script_selects_under_its_own_lock) {
	processing_mark_python_comm_thread_of(&one);
	cr_assert_eq(claim_thread_for_python(), 0);
	cr_expect_eq(processcommand("flis_active_layer B", FALSE), CMD_OK);
	cr_expect_eq(flis_active_layer()->item_id, 2);
	cr_expect_eq(gfit, flis_layer_get_by_id(2)->fit);
	python_releases_thread();
	/* another script waits for the end of the lock, or is refused */
	cr_assert_eq(claim_thread_for_python(), 0);
	struct script_command c = { &two, "flis_active_layer A" };
	GThread *t = g_thread_new("two", script_command, &c);
	g_usleep(60000);
	cr_expect_eq(flis_active_layer()->item_id, 2, "script 2 has changed the layer under the lock of script 1");
	python_releases_thread();
	g_thread_join(t);
	cr_expect_eq(flis_active_layer()->item_id, c.result == CMD_OK ? 1 : 2);
}

/* A7b: a command waits for the lock of another script, which selects another
 * layer meanwhile.  The command may be refused, or go to the layer that was active
 * when it was given or when its turn comes: but to one layer, with step and undo. */
static void waiting_command(gboolean other_layer) {
	gchar *before = document_text(), *steps0 = history_text();
	const guint undos0 = undos();
	processing_mark_python_comm_thread_of(&one);
	cr_assert_eq(claim_thread_for_python(), 0);
	struct script_command c = { &two, "fmul 0.5" };
	GThread *t = g_thread_new("two", script_command, &c);
	g_usleep(60000);
	if (other_layer)
		cr_assert_eq(processcommand("flis_active_layer B", FALSE), CMD_OK);
	python_releases_thread();
	g_thread_join(t);
	processing_mark_python_comm_thread_of(NULL);
	wait_end();
	int changed = 0;
	for (int id = 1; id <= 2; id++)
		if (flis_layer_get_by_id(id)->fit->fdata[7] != start_value(id - 1, 0, 7))
			changed += id;
	nde_script_step_close();
	if (!changed)
		cr_expect_neq(c.result, CMD_OK, "the command has done nothing and says that it worked");
	else {
		cr_assert_lt(changed, 3, "both layers have changed");
		gchar *steps = history_text(), *item = g_strdup_printf("item %d: ", changed);
		cr_assert(g_str_has_prefix(steps, steps0));
		const gchar *more = steps + strlen(steps0), *end = strchr(more, '\n');
		cr_expect(g_str_has_prefix(more, item) && end && !end[1],
				"layer %d has changed, new in the history: '%s'", changed, more);
		cr_expect_eq(undos(), undos0 + 1, "%u new undo entries", undos() - undos0);
		g_free(steps); g_free(item);
		undo_display_data(UNDO);
	}
	DO("flis_active_layer A");
	gchar *now = document_text();
	cr_expect_str_eq(now, before, "after undo:\n%s\ninstead of:\n%s", now, before);
	g_free(now); g_free(before); g_free(steps0);
}
Test(operation_target, a_waiting_command_of_another_script) { waiting_command(TRUE); }
Test(operation_target, control_a_waiting_command_and_the_same_layer) { waiting_command(FALSE); }

/* ---- the editor of a history step (finding A6 of the second audit) */

static gint editor_open;
static gboolean dialog_open(void) { return editor_open; }
static void editor_ready(gboolean ok, gpointer user) {
	cr_assert(ok, "setup: the step cannot be edited: %s", said->str);
	editor_open = 1;	/* here the program opens its dialog */
}

/* The replay has ended and the dialog is not open yet, because the main loop is
 * busy; what it handles next is a click on another layer.  Expected: refused, as
 * during an operation and with a processing dialog open (decision of the
 * maintainer, 2026-12-30), and possible again when the editor was closed. */
Test(operation_target, layer_change_between_the_replay_and_the_editor_of_a_step) {
	GMainContext *loop = g_main_context_default();
	DO("fmul 0.5");
	gui_iface.is_dialog_open = dialog_open;
	cr_assert(g_main_context_acquire(loop));	/* this thread is the user interface */
	cr_assert(nde_amend_preview_start(step_id("arith.fmul"), editor_ready, NULL), "setup: %s", said->str);
	while (processing_is_reserved_for_replay())
		g_usleep(300);
	cr_assert(!editor_open, "setup: the editor is open already");
	const gint a = flis_active_layer()->item_id;
	cr_expect_not_null(flis_switch_active_layer_gui(1), "the layer was changed while a step of another one is edited");
	cr_expect_eq(flis_active_layer()->item_id, a);
	while (!editor_open)
		g_main_context_iteration(loop, FALSE);
	cr_expect_not_null(flis_switch_active_layer_gui(1), "the layer was changed while the editor is open");
	cr_expect_eq(flis_active_layer()->item_id, a);
	nde_amend_preview_end(FALSE, NULL);
	editor_open = 0;
	while (nde_amend_preview_active() || processing_is_reserved_for_replay())
		g_main_context_iteration(loop, FALSE);
	run_idles();
	cr_expect_null(flis_switch_active_layer_gui(1), "refused after the editor was closed");
	cr_expect_neq(flis_active_layer()->item_id, a);
	g_main_context_release(loop);
}

/* ---- commands that replace the image or make layers of it; plain image */

/* A9: refused, or the new image is empty and has nothing of the old one */
Test(operation_target_plain, new_image_while_an_operation_runs) {
	begun = may_go = 0;
	cr_assert(start_in_new_thread(generic_image_worker, image_args(&op_pause_halve)));
	wait_begun();
	const int r = processcommand("new 20 10 1", FALSE);
	wait_end();
	if (r == CMD_OK) {
		cr_expect(gfit->rx == 20 && gfit->ry == 10, "%ux%u", gfit->rx, gfit->ry);
		for (int i = 0; i < 200; i++)
			cr_assert_eq(gfit->fdata[i], 0.f, "the new image is not empty");
		cr_expect_eq(undos(), 0, "the new image has an undo entry of the old one");
		cr_expect_eq(nde_history_live_count(), 0, "the new image has a step of the old one");
	} else {
		cr_expect_eq(gfit->rx, SW);
		cr_expect_float_eq(gfit->fdata[7], start_value(0, 0, 7) * .5f, 1e-6);
		cr_expect_eq(undos(), 1);
	}
}

/* A10: refused, or the step belongs to the layer that the image has become */
Test(operation_target_plain, promotion_while_an_operation_runs) {
	begun = may_go = 0;
	cr_assert(start_in_new_thread(generic_image_worker, image_args(&op_pause_halve)));
	wait_begun();
	const int r = processcommand("flis_promote -name=A", FALSE);
	wait_end();
	gchar *steps = history_text();
	gchar *want = g_strdup_printf("item %d: test.halve", r == CMD_OK ? 1 : NDE_ITEM_IMAGE);
	cr_expect_not_null(strstr(steps, want), "flis_promote returns %d, the history says '%s'", r, steps);
	cr_expect_float_eq(gfit->fdata[7], start_value(0, 0, 7) * .5f, 1e-6);
	g_free(steps); g_free(want);
	if (r != CMD_OK)
		DO("flis_promote -name=A");
	cr_expect(is_current_image_flis());
}
