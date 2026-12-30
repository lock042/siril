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

/* The rules of undo and redo, with the commands as from the console.
 *
 * Undo gives the state before an action, redo the one after it; an action has one
 * entry; one that changes nothing leaves both stacks alone (core/undo.h, "a failed
 * or aborted operation then leaves no no-op entry and keeps the redo branch"); one
 * that has no entry ends the redo branch (undo_drop_redo()); and the live records
 * of the history describe the image (NDE.rst, "live_count and the dead tail").
 * Where an action has no undo entry the tests do not ask for one. */

#include <criterion/criterion.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/siril.h"
#include "core/undo.h"
#include "io/image_format_flis.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;
char *word[MAX_COMMAND_WORDS];

#define W 16
#define H 12

static flis_layer_t *a, *b;       /* 0.2 and 0.4 everywhere; b is active */

static void setup(void) {
	flis_test_init_com();
	com.pref.nde_cache_mb = 256;
	com.pref.ext = g_strdup(".fit");
	com.pref.default_mask_bitpix = 8;
	com.headless = TRUE;
	com.script = FALSE;     /* undo works */
	processing_system_init();
	a = flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.2f), "A");
	b = flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.4f), "B");
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	uniq_set_active_layer(com.uniq, 1);
	gfit = flis_active_layer_fit();
}

static void teardown(void) {
	processing_system_shutdown();
	nde_history_attach(NULL);
	flis_test_cleanup_com();
}

TestSuite(undo_steps, .init = setup, .fini = teardown, .timeout = 30);

/* Until the operation has ended, with what it leaves for the main loop */
static void settle(void) {
	waiting_for_thread();
	const gint64 end = g_get_monotonic_time() + 5 * G_USEC_PER_SEC;
	do {
		while (g_main_context_iteration(NULL, FALSE)) ;
		if (!processing_is_job_active())
			return;
		g_usleep(500);
	} while (g_get_monotonic_time() < end);
	cr_assert_fail("the operation does not end");
}

/* Runs a command; words are separated by spaces */
static int run(int (*command)(int), const char *line) {
	gchar **w = g_strsplit(line, " ", -1);
	int n = g_strv_length(w);
	for (int i = 0; i <= n; i++)
		word[i] = w[i];
	int ret = command(n);
	settle();
	g_strfreev(w);
	return ret;
}

static void multiply(const char *factor) {
	gchar *line = g_strdup_printf("fmul %s", factor);
	cr_assert_eq(run(process_fmul, line) & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	g_free(line);
}

static void activate(flis_layer_t *l) {
	uniq_set_active_layer(com.uniq, flis_layer_get_index(l));
	gfit = flis_active_layer_fit();
}

static guint undos(void) { return g_list_length(com.uniq->undo_stack); }
static guint redos(void) { return g_list_length(com.uniq->redo_stack); }
static const char *label(void) { return ((historic *)com.uniq->undo_stack->data)->history; }

#define expect_value(layer, value) \
	cr_expect_float_eq((layer)->fit->fdata[5], value, 1e-5, "%s is %f instead of %f", (layer)->layer_name, (layer)->fit->fdata[5], (double)(value))

/* The live records of a layer that begin with @op */
static int recorded(const char *op, gint id) {
	int n = 0;
	GPtrArray *log = nde_history_snapshot(NULL);
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		n += r->target_item_id == id && g_str_has_prefix(r->op_id, op);
	}
	if (log)
		g_ptr_array_unref(log);
	return n;
}

/* ---- control ------------------------------------------------------------- */

Test(undo_steps, control_two_steps_back_and_forth) {
	multiply("0.5");
	multiply("0.5");
	cr_assert_eq(undos(), 2);
	for (int k = 0; k < 2; k++) {
		cr_expect_eq(undo_display_data(UNDO), 0);
		expect_value(b, 0.2);
		cr_expect_eq(recorded("arith.fmul", b->item_id), 1);
		cr_expect_eq(undo_display_data(UNDO), 0);
		expect_value(b, 0.4);
		cr_expect_eq(recorded("arith.fmul", b->item_id), 0);
		cr_expect_eq(undo_display_data(REDO), 0);
		cr_expect_eq(undo_display_data(REDO), 0);
		expect_value(b, 0.1);
		cr_expect_eq(recorded("arith.fmul", b->item_id), 2);
	}
	expect_value(a, 0.2);
}

/* ---- UND-06: the entries of a removed layer -------------------------------
 * FLIS.rst: "flis_undo_purge_layer(item_id) removes that layer's entries from both
 * stacks - call it before the layer is destroyed".  These are controls: what is left
 * works.  That the panel does so is tested in the window. */

static void remove_b(void) {
	flis_undo_purge_layer(b->item_id);
	cr_assert_eq(flis_layer_remove(b), 0);
}

Test(undo_steps, control_a_layer_with_steps_is_removed) {
	activate(a);
	multiply("0.5");
	activate(b);
	multiply("0.5");
	cr_assert_eq(undos(), 2);
	remove_b();
	for (int k = 0; k < 3 && undos(); k++)
		undo_display_data(UNDO);
	expect_value(a, 0.2);
	cr_expect_eq(undos(), 0, "%u entries cannot be reached", undos());
}

Test(undo_steps, control_a_layer_with_an_undone_step_is_removed) {
	activate(a);
	multiply("0.5");
	activate(b);
	multiply("0.5");
	undo_display_data(UNDO);
	undo_display_data(UNDO);
	cr_assert_eq(redos(), 2);
	remove_b();
	/* the redo branch may end here; if not, it has to work */
	const guint left = redos();
	for (int k = 0; k < 3 && redos(); k++)
		undo_display_data(REDO);
	cr_expect_eq(redos(), 0, "%u entries cannot be reached", redos());
	expect_value(a, left ? 0.1 : 0.2);
}

/* ---- UND-08: a change without an entry after an undo ----------------------- */

static void changed_by_a_script(int (*command)(int), const char *line) {
	multiply("0.5");
	multiply("0.5");
	undo_display_data(UNDO);
	cr_assert_eq(redos(), 1);
	com.script = TRUE;
	cr_assert_eq(run(command, line) & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	com.script = FALSE;
	cr_expect_eq(redos(), 0, "there is still something to redo");
	undo_display_data(REDO);
}

Test(undo_steps, a_script_multiplies_after_an_undo) {
	changed_by_a_script(process_fmul, "fmul 0.1");
	expect_value(b, 0.02);
	cr_expect_eq(recorded("arith.fmul", b->item_id), 2);
}

Test(undo_steps, a_script_sets_an_opacity_after_an_undo) {
	changed_by_a_script(process_flis_setopacity, "flis_setopacity A 0.5");
	expect_value(b, 0.2);
	cr_expect_float_eq(a->opacity, 0.5, 1e-5);
}

Test(undo_steps, a_script_sets_a_position_after_an_undo) {
	changed_by_a_script(process_flis_setposition, "flis_setposition B 3 4");
	expect_value(b, 0.2);
	cr_expect_eq(b->position_x, 3);
}

/* ---- UND-07: records of what an undo does not take back --------------------- */

Test(undo_steps, a_step_of_a_script_outlives_the_undo_of_an_older_one) {
	multiply("0.5");
	com.script = TRUE;
	cr_assert_eq(run(process_flis_setopacity, "flis_setopacity A 0.5") & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	com.script = FALSE;
	cr_assert_eq(recorded("layer.set_opacity", a->item_id), 1);
	if (undos())
		undo_display_data(UNDO);
	cr_expect_eq(recorded("layer.set_opacity", a->item_id), a->opacity < 0.9, "opacity %f, %d records of it",
			a->opacity, recorded("layer.set_opacity", a->item_id));
	cr_expect_eq(recorded("arith.fmul", b->item_id), b->fit->fdata[5] < 0.3f, "value %f, %d records", b->fit->fdata[5], recorded("arith.fmul", b->item_id));
}

/* ---- UND-09, UND-16: the property commands --------------------------------- */

static void property(int (*command)(int), const char *line, const char *op) {
	multiply("0.5");
	const guint n = undos(), records = nde_history_live_count();
	cr_assert_eq(run(command, line) & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	cr_assert_eq(undos(), n + 1);
	cr_expect_not(g_str_has_prefix(label(), "flis_"), "the label is \"%s\"", label());
	const guint after = nde_history_live_count();
	if (op)
		cr_expect_eq(recorded(op, b->item_id), 1);
	undo_display_data(UNDO);
	cr_expect_eq(nde_history_live_count(), records, "after undo: %u records instead of %u", (guint)nde_history_live_count(), records);
	undo_display_data(REDO);
	cr_expect_eq(nde_history_live_count(), after);
	undo_display_data(UNDO);
	undo_display_data(UNDO);
	expect_value(b, 0.4);
}

Test(undo_steps, command_opacity) {
	property(process_flis_setopacity, "flis_setopacity B 0.5", "layer.set_opacity");
	cr_expect_float_eq(b->opacity, 1.0, 1e-5);
}

Test(undo_steps, command_blend_mode) {
	property(process_flis_setblend, "flis_setblend B screen", "layer.set_blend");
}

Test(undo_steps, command_visibility) {
	property(process_flis_setvisible, "flis_setvisible B off", "layer.set_visible");
	cr_expect(b->visible);
}

Test(undo_steps, command_tint) {
	property(process_flis_settint, "flis_settint B 1 0.5 0.2", "layer.set_tint");
	cr_expect_not(b->has_tint);
}

/* ---- UND-13: undo of one property ------------------------------------------ */

Test(undo_steps, undo_of_an_opacity_keeps_what_was_set_after_it) {
	cr_assert_eq(run(process_flis_setopacity, "flis_setopacity B 0.5") & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	com.script = TRUE;
	run(process_flis_setposition, "flis_setposition B 3 4");
	run(process_flis_setname, "flis_setname B New");
	com.script = FALSE;
	if (!undos())
		return;     /* it may also end the undo steps */
	undo_display_data(UNDO);
	cr_expect_float_eq(b->opacity, 1.0, 1e-5);
	cr_expect_eq(b->position_x, 3, "the position is %d", b->position_x);
	cr_expect_str_eq(b->layer_name, "New");
}

/* ---- UND-10, UND-14: nothing happens ---------------------------------------- */

static guint undos_before;
static void one_step_to_redo(void) {
	multiply("0.5");
	multiply("0.5");
	undo_display_data(UNDO);
	undos_before = undos();
	cr_assert_eq(redos(), 1);
}
static void expect_nothing_happened(void) {
	cr_expect_eq(undos(), undos_before, "%u new undo entries", undos() - undos_before);
	cr_expect_eq(redos(), 1, "the redo step is gone");
}

static int move_mask(flis_layer_t *from, flis_layer_t *to) {
	struct flis_movemask_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_movemask_args_free;
	payload->to_layer_id = to->item_id;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook = flis_movemask_hook;
	args->user = payload;
	args->command = TRUE;
	args->description = g_strdup("Move layer mask");
	args->invalidate_item_id = from->item_id;
	return GPOINTER_TO_INT(generic_layer_worker(args));
}

Test(undo_steps, a_mask_is_not_moved_to_a_locked_layer) {
	cr_assert_eq(flis_layer_set_lmask(b, flis_test_make_const_lmask(W, H, 8, 0.5)), 0);
	one_step_to_redo();
	a->locked = TRUE;
	move_mask(b, a);
	cr_assert_not_null(b->lmask);
	expect_nothing_happened();
}

Test(undo_steps, control_a_mask_is_moved) {
	cr_assert_eq(flis_layer_set_lmask(b, flis_test_make_const_lmask(W, H, 8, 0.5)), 0);
	cr_assert_eq(move_mask(b, a), 0);
	cr_assert_eq(undos(), 1);
	cr_assert(a->lmask && !b->lmask);
	undo_display_data(UNDO);
	cr_expect(b->lmask && !a->lmask);
	undo_display_data(REDO);
	cr_expect(a->lmask && !b->lmask);
}

Test(undo_steps, layers_match_that_fails) {
	cr_assert_eq(flis_layer_set_tint(a, 0, 0, 0), 0);
	one_step_to_redo();
	b->locked = a->locked = TRUE;     /* not earlier: a locked layer cannot be multiplied */
	const float value = a->fit->fdata[5];
	const int ret = run(process_flis_layers_match, "flis_layers_match -subset=A");
	cr_assert_neq(ret, CMD_OK);
	expect_value(a, value);
	expect_nothing_happened();
}

Test(undo_steps, control_refused_opacity) {
	one_step_to_redo();
	cr_assert_neq(run(process_flis_setopacity, "flis_setopacity B 7"), CMD_OK);
	expect_nothing_happened();
}

/* ---- a layer mask made by a mask command ------------------------------------- */

Test(undo_steps, layer_mask_from_luminance) {
	cr_assert_eq(run(process_mask_from_lum, "mask_from_lum -layermask=A") & ~CMD_NOTIFY_GFIT_MODIFIED, CMD_OK);
	cr_assert_not_null(a->lmask);
	cr_assert_eq(undos(), 1, "%u undo entries", undos());
	undo_display_data(UNDO);
	cr_expect_null(a->lmask);
	undo_display_data(REDO);
	cr_expect_not_null(a->lmask);
}
