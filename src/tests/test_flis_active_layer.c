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
 */

/*
 * test_flis_active_layer: moving, adding or removing layers must not change
 * which layer is worked on.  (Audit finding UND-01.)
 *
 * Where the expectations come from:
 *  - FLIS.rst, "The active layer and gfit": gfit is the fits of the active
 *    layer, and every tool works on the active layer.  So after any change of
 *    the stack, flis_active_layer(), com.uniq->fit and gfit name one layer.
 *  - An operation changes the pixels of the layer it is recorded against, and
 *    of no other.
 *  - NDE.rst, "What changed in undo": Ctrl-Z is always bit-exact.  Redo is
 *    its inverse.
 *  - NDE.rst, amend: changing a recorded step gives the pixels that the
 *    changed step would have given.  Computed here from the original pixels.
 * Each document is changed as the layers panel does it, by the same hooks on
 * the processing thread, and edited by the same commands as in the console.
 *
 * The timeouts matter: a wrong layer can leave a lock held, and the next undo
 * or redo then never returns.
 */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <gsl/gsl_errno.h>

#include "algos/siril_random.h"
#include "core/command_line_processor.h"
#include "core/icc_profile.h"
#include "core/initfile.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/undo.h"
#include "io/sequence.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 32
#define H 24
/* Centred, so that it does not matter from which side rows are counted */
#define CROP "crop 8 4 16 16"
#define CROP_X 8
#define CROP_Y 4
#define CROP_W 16
#define CROP_H 16
#define TIMEOUT 8
#define MAX_LAYERS 8

/* The layers of the test document, bottom to top. */
enum { A = 1, B, C, D };

static void setup(void) {
	flis_test_init_com();
	siril_initialize_rng();
	gsl_set_error_handler_off();
	com.headless = TRUE;
	com.script = FALSE;             /* as from the console: undo is saved */
	com.pref.ext = g_strdup(".fit");
	com.pref.nde_cache_mb = 256;
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.5;
	com.wd = g_strdup(g_get_tmp_dir());
	initialize_sequence(&com.seq, TRUE);
	processing_system_init();
	com.uniq->filename = g_strdup("document");
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	const char *names[] = { "A", "B", "C", "D" };
	for (int k = 0; k < 4; k++) {
		fits *f = flis_test_make_mono_fits(W, H, 0.f);
		for (int i = 0; i < W * H; i++)
			f->fdata[i] = 0.1f * (k + 1) + 0.0001f * i;
		flis_layer_t *lay = flis_test_add_layer(f, names[k]);
		cr_assert_eq(lay->item_id, k + 1);
	}
}

static void teardown(void) {
	processing_system_shutdown();
	flis_test_cleanup_com();
}

TestSuite(flis_active_layer, .init = setup, .fini = teardown, .timeout = TIMEOUT);

/* The value that the setup gave to pixel (x, y) of layer @id */
static float original(gint id, int x, int y) {
	return 0.1f * id + 0.0001f * (y * W + x);
}

/* ---- the state of the document --------------------------------------- */

struct layer_state {
	gint id, order, group, x, y;
	guint rx, ry;
	float opacity;
	float *pixels;
};
struct state {
	int n;
	struct layer_state lay[MAX_LAYERS];
};

static struct state *take_state(void) {
	struct state *s = g_new0(struct state, 1);
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		flis_layer_t *y = l->data;
		cr_assert_lt(s->n, MAX_LAYERS);
		s->lay[s->n++] = (struct layer_state){ y->item_id, y->layer_order, y->group_id,
			y->position_x, y->position_y, y->fit->rx, y->fit->ry, y->opacity,
			g_memdup2(y->fit->fdata, y->fit->rx * y->fit->ry * y->fit->naxes[2] * sizeof(float)) };
	}
	return s;
}

static const struct layer_state *of_layer(const struct state *s, gint id) {
	for (int i = 0; i < s->n; i++)
		if (s->lay[i].id == id)
			return &s->lay[i];
	return NULL;
}

/* The document is as in @s; layer @except may differ (0: none may). */
static void expect_state(const struct state *s, gint except, const char *when) {
	struct state *now = take_state();
	cr_expect_eq(now->n, s->n, "%s: %d layers instead of %d", when, now->n, s->n);
	for (int i = 0; i < s->n; i++) {
		const struct layer_state *a = &s->lay[i], *b = of_layer(now, a->id);
		cr_expect_not_null(b, "%s: layer %d is gone", when, a->id);
		if (!b)
			continue;
		cr_expect_eq(b->order, a->order, "%s: the order of layer %d changed", when, a->id);
		if (a->id == except)
			continue;
		cr_expect(a->rx == b->rx && a->ry == b->ry, "%s: layer %d is %ux%u instead of %ux%u",
				when, a->id, b->rx, b->ry, a->rx, a->ry);
		cr_expect(a->x == b->x && a->y == b->y && a->group == b->group && a->opacity == b->opacity,
				"%s: the properties of layer %d changed", when, a->id);
		if (a->rx == b->rx && a->ry == b->ry)
			cr_expect(!memcmp(a->pixels, b->pixels, a->rx * a->ry * sizeof(float)),
					"%s: the pixels of layer %d are not the ones they should be", when, a->id);
	}
}

/* ---- the user's actions ---------------------------------------------- */

static void wait_for_job(void) {
	while (processing_is_job_active() || processing_is_reserved_for_replay())
		g_usleep(500);
	waiting_for_thread();
	while (g_main_context_iteration(NULL, FALSE));
}

static void command(const char *line) {
	cr_assert_eq(processcommand(line, TRUE), 0, "'%s' failed", line);
	wait_for_job();
}

static int run_hook(int (*hook)(struct generic_layer_args *), gint item_id, void *user) {
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook = hook;
	args->user = user;
	args->description = g_strdup("stack operation");
	args->invalidate_flags = FLIS_INV_ALL;
	args->invalidate_item_id = item_id;
	args->command = TRUE;
	cr_assert(start_in_new_thread(generic_layer_worker, args));
	wait_for_job();
	return 0;
}

static flis_layer_t *layer(gint id) {
	flis_layer_t *lay = flis_layer_get_by_id(id);
	cr_assert_not_null(lay, "no layer %d", id);
	return lay;
}

/* What the panel does when a row is clicked: nothing if it is the active one */
static void click(gint id) {
	gint index = flis_layer_get_index(layer(id));
	if (index != com.uniq->active_layer)
		flis_switch_active_layer_gui(index);
}

static void reorder(gint src, gint target, gboolean above, gboolean ungroup) {
	struct flis_reorder_args *r = calloc(1, sizeof(*r));
	r->destroy_fn = flis_reorder_args_free;
	r->target_id = target;
	r->place_above = above;
	r->force_ungroup = ungroup;
	run_hook(flis_reorder_hook, src, r);
}

static void group_layers(gint a, gint b) {
	flis_group_t *grp = flis_group_add("group");
	flis_layer_set_group(layer(a), grp->item_id);
	flis_layer_set_group(layer(b), grp->item_id);
}

static gint group_id(void) {
	return ((flis_group_t *)com.uniq->groups->data)->item_id;
}

static void move_group(gboolean up) {
	struct flis_group_reorder_args *r = calloc(1, sizeof(*r));
	r->destroy_fn = flis_group_reorder_args_free;
	r->direction_up = up;
	run_hook(flis_group_reorder_hook, group_id(), r);
}

static void set_group(gint id, gint group) {
	struct flis_setgroup_args *r = calloc(1, sizeof(*r));
	r->destroy_fn = flis_setgroup_args_free;
	r->group_id = group;
	run_hook(flis_setgroup_hook, id, r);
}

static int up_hook(struct generic_layer_args *a) { return flis_layer_move_up(layer(a->invalidate_item_id)); }
static int down_hook(struct generic_layer_args *a) { return flis_layer_move_down(layer(a->invalidate_item_id)); }
static int remove_hook(struct generic_layer_args *a) { return flis_layer_remove(layer(a->invalidate_item_id)); }
static int duplicate_hook(struct generic_layer_args *a) { return !flis_layer_duplicate(layer(a->invalidate_item_id)); }
static int merge_hook(struct generic_layer_args *a) { return flis_merge_down_layer(layer(a->invalidate_item_id)); }
static int ungroup_hook(struct generic_layer_args *a) { return flis_group_remove(flis_group_get_by_id(a->invalidate_item_id)); }
static int remove_group_hook(struct generic_layer_args *a) { return flis_group_delete_with_layers(flis_group_get_by_id(a->invalidate_item_id)); }

/* ---- the checks ------------------------------------------------------ */

/* gfit, the layer index and com.uniq->fit name one layer; returns its id */
static gint expect_one_active_layer(const char *when) {
	flis_layer_t *act = flis_active_layer();
	cr_assert_not_null(act, "%s: no active layer", when);
	cr_expect_eq(gfit, act->fit, "%s: layer %d is active but the tools work on another one",
			when, act->item_id);
	cr_expect_eq(com.uniq->fit, act->fit, "%s: com.uniq->fit is another layer", when);
	return act->item_id;
}

static void expect_active(gint id, const char *when) {
	gint now = expect_one_active_layer(when);
	cr_expect_eq(now, id, "%s: the active layer is %d instead of %d", when, now, id);
	cr_expect_eq(gfit, layer(id)->fit, "%s: the tools do not work on layer %d", when, id);
}

static gint64 last_record(gint expected_target, const char *what) {
	guint live = 0;
	GPtrArray *all = nde_history_snapshot_all(&live);
	cr_assert(all && live, "%s is not in the history", what);
	const nde_record *rec = g_ptr_array_index(all, live - 1);
	cr_expect_eq(rec->target_item_id, expected_target, "%s is recorded for layer %d instead of %d",
			what, rec->target_item_id, expected_target);
	gint64 id = rec->record_id;
	g_ptr_array_unref(all);
	return id;
}

/* Two operations on layer @id, one that keeps the size and one that does not:
 * right layer, right record, exact undo and redo, twice. */
static void expect_edits_go_to(gint id) {
	struct state *s0 = take_state();
	command("fmul 0.5");
	last_record(id, "the multiplication");
	expect_state(s0, id, "after the multiplication");
	struct state *s1 = take_state();
	const struct layer_state *before = of_layer(s0, id), *after = of_layer(s1, id);
	for (guint i = 0; i < before->rx * before->ry; i++)
		cr_assert_float_eq(after->pixels[i], before->pixels[i] * 0.5f, 1e-7,
				"layer %d was not multiplied", id);

	command(CROP);
	last_record(id, "the crop");
	expect_state(s1, id, "after the crop");
	struct state *s2 = take_state();
	const struct layer_state *cut = of_layer(s2, id);
	cr_assert(cut->rx == CROP_W && cut->ry == CROP_H, "layer %d is %ux%u after the crop", id, cut->rx, cut->ry);
	for (int y = 0; y < CROP_H; y++)
		for (int x = 0; x < CROP_W; x++)
			cr_assert_eq(cut->pixels[y * CROP_W + x],
					after->pixels[(y + CROP_Y) * before->rx + x + CROP_X], "wrong area");

	for (int round = 0; round < 2; round++) {
		cr_assert_eq(undo_display_data(UNDO), 0);
		expect_state(s1, 0, "undo of the crop");
		expect_active(id, "undo of the crop");
		cr_assert_eq(undo_display_data(UNDO), 0);
		expect_state(s0, 0, "undo of the multiplication");
		expect_active(id, "undo of the multiplication");
		cr_assert_eq(undo_display_data(REDO), 0);
		expect_state(s1, 0, "redo of the multiplication");
		cr_assert_eq(undo_display_data(REDO), 0);
		expect_state(s2, 0, "redo of the crop");
		expect_active(id, "redo of the crop");
	}
	last_record(id, "the crop, after undo and redo,");
}

/* Change the parameters of a recorded step of layer @id, which holds its
 * original pixels: it is computed again from them, and no other layer is. */
static void expect_history_belongs_to(gint id) {
	command("fmul 0.5");
	gint64 record = last_record(id, "the multiplication");
	command(CROP);
	struct state *s = take_state();
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.25", record);
	command(line);
	g_free(line);
	expect_state(s, id, "after the change in the history");
	fits *f = layer(id)->fit;
	cr_assert(f->rx == CROP_W && f->ry == CROP_H);
	for (int y = 0; y < CROP_H; y++)
		for (int x = 0; x < CROP_W; x++)
			cr_assert_float_eq(f->fdata[y * CROP_W + x],
					0.25f * original(id, x + CROP_X, y + CROP_Y), 1e-6,
					"the history of layer %d gives other pixels", id);
	expect_active(id, "after the change in the history");
}

/* Three tests for a change of the stack: PREPARE is done first, then layer
 * ACTIVE is made active, then CHANGE is done; ACTIVE remains active. */
#define STACK_CHANGE(name, prepare, active, change) \
Test(flis_active_layer, name) { \
	prepare; click(active); change; \
	expect_active(active, "after the change of the stack"); \
} \
Test(flis_active_layer, name##_then_edit_and_undo) { \
	prepare; click(active); change; \
	expect_edits_go_to(active); \
} \
Test(flis_active_layer, name##_then_edit_the_history) { \
	prepare; click(active); change; \
	expect_history_belongs_to(active); \
}

/* The buttons Move up and Move down, and a row dropped on another one */
STACK_CHANGE(move_up,                 , B, reorder(B, C, TRUE, FALSE))
STACK_CHANGE(move_down,               , C, reorder(C, B, FALSE, FALSE))
STACK_CHANGE(move_to_the_top,         , A, reorder(A, D, TRUE, TRUE))
STACK_CHANGE(move_to_the_bottom,      , D, reorder(D, A, FALSE, TRUE))
STACK_CHANGE(move_another_layer_past, , C, reorder(A, D, TRUE, FALSE))
/* Not past the active layer: worked before, must go on doing so */
STACK_CHANGE(move_other_layers,       , A, reorder(B, C, TRUE, FALSE))

/* The functions behind flis_layer_move_up and _down, which save undo */
STACK_CHANGE(move_up_function,         , B, run_hook(up_hook, B, NULL))
STACK_CHANGE(move_down_function,       , C, run_hook(down_hook, C, NULL))
STACK_CHANGE(move_another_up_function, , C, run_hook(up_hook, B, NULL))
STACK_CHANGE(move_another_down_function, , A, run_hook(down_hook, B, NULL))

/* Groups */
STACK_CHANGE(move_into_a_group,       group_layers(C, D), A, reorder(A, C, TRUE, FALSE))
STACK_CHANGE(move_out_of_a_group,     group_layers(B, C), C, reorder(C, A, FALSE, TRUE))
STACK_CHANGE(put_in_a_group,          group_layers(C, D), B, set_group(B, group_id()))
STACK_CHANGE(take_out_of_a_group,     group_layers(B, C), B, set_group(B, 0))
STACK_CHANGE(move_its_group_up,       group_layers(A, B), B, move_group(TRUE))
STACK_CHANGE(move_its_group_down,     group_layers(C, D), D, move_group(FALSE))
STACK_CHANGE(move_a_group_past,       group_layers(A, B), C, move_group(TRUE))
STACK_CHANGE(remove_the_group_only,   group_layers(A, B), B, run_hook(ungroup_hook, group_id(), NULL))

/* Removal of layers that are not active: there is no reason to leave the
 * active one, which still exists. */
STACK_CHANGE(remove_a_layer_below,    , C, run_hook(remove_hook, A, NULL))
STACK_CHANGE(remove_a_layer_above,    , A, run_hook(remove_hook, C, NULL))
STACK_CHANGE(remove_a_group_below,    group_layers(A, B), D, run_hook(remove_group_hook, group_id(), NULL))

/* ---- changes after which another layer may become active -------------- */

/* Which one is not tested, only that everybody agrees on it, and that it is a
 * layer that makes sense: @either or @or (0: any). */
static void expect_usable(gint either, gint or) {
	gint id = expect_one_active_layer("after the change of the stack");
	if (either)
		cr_expect(id == either || id == or, "layer %d is active, not %d or %d", id, either, or);
	expect_edits_go_to(id);
}

static gint newest(void) {
	gint id = 0;
	for (GSList *l = com.uniq->layers; l; l = l->next)
		id = MAX(id, ((flis_layer_t *)l->data)->item_id);
	return id;
}

Test(flis_active_layer, remove_the_active_layer) {
	click(C);
	run_hook(remove_hook, C, NULL);
	expect_usable(0, 0);
}

Test(flis_active_layer, remove_the_active_bottom_layer) {
	click(A);
	run_hook(remove_hook, A, NULL);
	expect_usable(0, 0);
}

Test(flis_active_layer, duplicate_the_active_layer) {
	click(B);
	run_hook(duplicate_hook, B, NULL);
	expect_usable(B, newest());
}

Test(flis_active_layer, duplicate_a_layer_below) {
	click(C);
	run_hook(duplicate_hook, A, NULL);
	expect_usable(C, newest());
}

Test(flis_active_layer, add_a_layer) {
	click(B);
	gchar *file = g_strdup_printf("%s/siril-active-layer-%d.fit", g_get_tmp_dir(), (int)getpid());
	fits *f = flis_test_make_mono_fits(W, H, 0.3f);
	cr_assert_eq(savefits(file, f), 0);
	clearfits(f);
	free(f);
	struct flis_addlayer_args *r = calloc(1, sizeof(*r));
	r->destroy_fn = flis_addlayer_args_free;
	r->filename = g_strdup(file);
	run_hook(flis_addlayer_hook, 0, r);
	g_unlink(file);
	g_free(file);
	cr_assert_eq(flis_layer_count(), 5);
	expect_usable(B, newest());
}

Test(flis_active_layer, merge_the_active_layer_down) {
	click(C);
	run_hook(merge_hook, C, NULL);
	cr_assert_eq(flis_layer_count(), 3);
	expect_one_active_layer("after the merge");
}

/* The result of a merge is colour, so only the marks are checked above; here
 * the active layer is not one of the merged ones. */
Test(flis_active_layer, merge_layers_below_the_active_one) {
	click(D);
	run_hook(merge_hook, B, NULL);
	cr_assert_eq(flis_layer_count(), 3);
	gint id = expect_one_active_layer("after the merge");
	cr_expect(id == D || id == newest(), "layer %d is active, not the former one or the result", id);
	click(D);
	expect_active(D, "after a click on it");
	expect_edits_go_to(D);
}

/* ---- the order of a move and an edit, the other way round ------------- */

/* An edit made before the move is undone and redone after it.  The move itself
 * has no undo step.  Only pixels are compared: whether undo also takes back
 * the move in the history is another finding (UND-07). */
static void edit_move_undo_redo(void (*move)(void)) {
	click(B);
	float *before = g_memdup2(layer(B)->fit->fdata, W * H * sizeof(float));
	float *others = g_memdup2(layer(C)->fit->fdata, W * H * sizeof(float));
	command("fmul 0.5");
	float *after = g_memdup2(layer(B)->fit->fdata, W * H * sizeof(float));
	move();
	for (int round = 0; round < 2; round++) {
		cr_assert_eq(undo_display_data(UNDO), 0);
		cr_expect(!memcmp(layer(B)->fit->fdata, before, W * H * sizeof(float)), "not undone");
		cr_expect(!memcmp(layer(C)->fit->fdata, others, W * H * sizeof(float)), "another layer changed");
		expect_active(B, "after undo");
		cr_assert_eq(undo_display_data(REDO), 0);
		cr_expect(!memcmp(layer(B)->fit->fdata, after, W * H * sizeof(float)), "not redone");
		cr_expect(!memcmp(layer(C)->fit->fdata, others, W * H * sizeof(float)), "another layer changed");
		expect_active(B, "after redo");
	}
}

static void past_by_row(void) { reorder(B, C, TRUE, FALSE); }
static void other_by_row(void) { reorder(A, D, TRUE, FALSE); }
static void remove_below(void) { run_hook(remove_hook, A, NULL); }

Test(flis_active_layer, edit_then_move_then_undo) { edit_move_undo_redo(past_by_row); }
Test(flis_active_layer, edit_then_move_another_then_undo) { edit_move_undo_redo(other_by_row); }
Test(flis_active_layer, edit_then_remove_another_then_undo) { edit_move_undo_redo(remove_below); }

/* A property has its own kind of undo step, which also sorts the layers.
 * (Audit reproduction s8: the redo never returned.) */
Test(flis_active_layer, property_then_move_then_undo) {
	click(D);
	cr_assert_eq(undo_save_flis_layer_props(layer(B), "opacity"), 0);
	layer(B)->opacity = 0.4f;
	reorder(B, D, TRUE, FALSE);
	cr_assert_eq(undo_display_data(UNDO), 0);
	cr_expect_float_eq(layer(B)->opacity, 1.f, 1e-6);
	expect_active(D, "after undo");
	cr_assert_eq(undo_display_data(REDO), 0);
	cr_expect_float_eq(layer(B)->opacity, 0.4f, 1e-6);
	expect_active(D, "after redo");
	expect_edits_go_to(D);
}

/* Undoing a move that can be undone leaves the active layer alone too */
Test(flis_active_layer, undo_of_a_move) {
	click(B);
	struct state *s0 = take_state();
	run_hook(up_hook, B, NULL);
	struct state *s1 = take_state();
	expect_active(B, "after the move");
	cr_assert_eq(undo_display_data(UNDO), 0);
	expect_state(s0, 0, "undo of the move");
	expect_active(B, "undo of the move");
	cr_assert_eq(undo_display_data(REDO), 0);
	expect_state(s1, 0, "redo of the move");
	expect_active(B, "redo of the move");
	expect_edits_go_to(B);
}

/* A click on a row selects it, whatever was moved before (reproduction s28) */
Test(flis_active_layer, click_on_the_neighbour_after_a_move) {
	click(B);
	reorder(B, C, TRUE, FALSE);
	click(C);
	expect_active(C, "after the click");
	expect_edits_go_to(C);
}

/* Several moves in a row, with edits of two layers in between */
Test(flis_active_layer, moves_and_edits_in_turn) {
	click(B);
	reorder(B, D, TRUE, TRUE);
	command("fmul 0.5");
	last_record(B, "the first multiplication");
	click(A);
	reorder(A, C, TRUE, FALSE);
	reorder(D, A, FALSE, FALSE);
	command("fmul 0.5");
	last_record(A, "the second multiplication");
	for (int id = A; id <= D; id++)
		for (int i = 0; i < W * H; i++)
			cr_assert_float_eq(layer(id)->fit->fdata[i],
					original(id, i, 0) * (id <= B ? 0.5f : 1.f), 1e-6, "layer %d", id);
	cr_assert_eq(undo_display_data(UNDO), 0);
	cr_assert_eq(undo_display_data(UNDO), 0);
	for (int id = A; id <= D; id++)
		for (int i = 0; i < W * H; i++)
			cr_assert_eq(layer(id)->fit->fdata[i], original(id, i, 0), "layer %d", id);
	expect_active(A, "after undo");
}
