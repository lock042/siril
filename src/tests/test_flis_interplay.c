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
 * test_flis_interplay — locks, undo, the history, previews, merges, turns of the
 * canvas and registration with each other.  Written after the fix.
 */

#include <criterion/criterion.h>
#include <math.h>
#include <string.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay.h"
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

TestSuite(flis_interplay, .init = setup, .fini = teardown, .timeout = 60);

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

/* Deterministic star field: gaussian spots from an LCG, content offset by
 * (sx, sy) in FITS buffer coordinates.  Same generator as
 * test_flis_register_nde.c — the DFT shift method needs real structure to
 * correlate on, and constant fixtures give it none. */
static fits *make_star_field(int w, int h, double sx, double sy) {
	fits *f = flis_test_make_mono_fits(w, h, 0.02f);
	if (!f) return NULL;
	guint32 lcg = 42;
	for (int s = 0; s < 40; s++) {
		lcg = lcg * 1103515245u + 12345u;
		double cx = 30.0 + (lcg >> 8) % (w - 60) + sx;
		lcg = lcg * 1103515245u + 12345u;
		double cy = 30.0 + (lcg >> 8) % (h - 60) + sy;
		lcg = lcg * 1103515245u + 12345u;
		double amp = 0.3 + 0.6 * ((lcg >> 8) % 1000) / 1000.0;
		for (int y = (int)cy - 6; y <= (int)cy + 6; y++) {
			if (y < 0 || y >= h) continue;
			for (int x = (int)cx - 6; x <= (int)cx + 6; x++) {
				if (x < 0 || x >= w) continue;
				double d2 = (x - cx) * (x - cx) + (y - cy) * (y - cy);
				float v = f->fdata[(size_t)y * w + x]
				          + (float)(amp * exp(-d2 / (2.0 * 2.0 * 2.0)));
				f->fdata[(size_t)y * w + x] = v > 1.f ? 1.f : v;
			}
		}
	}
	return f;
}


static gint64 last_id(const char *op) {
	gint64 id = 0;
	GPtrArray *log = nde_history_snapshot(NULL);
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		if (!strcmp(r->op_id, op))
			id = r->record_id;
	}
	if (log)
		g_ptr_array_unref(log);
	return id;
}

static gint64 first_id(const char *op) {
	gint64 id = 0;
	GPtrArray *log = nde_history_snapshot(NULL);
	for (guint i = 0; log && i < log->len && !id; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		if (!strcmp(r->op_id, op))
			id = r->record_id;
	}
	if (log)
		g_ptr_array_unref(log);
	return id;
}

static int ok(int (*command)(int), const char *line) {
	return (run(command, line) & ~CMD_NOTIFY_GFIT_MODIFIED) == CMD_OK;
}

/* A call that starts an edit of the history, with its end */
#define edit(call) ({ com.script = TRUE; const gboolean good_ = (call); com.script = FALSE; settle(); good_; })

/* An edit of the history, to its end */
static void amend(gint64 id, const char *params) {
	cr_assert(edit(nde_amend_start(id, params)));
}

static void delete(gint64 id) {
	cr_assert(edit(nde_delete_start(id)));
}

/* The same as in the window, where the end is a function of the main loop */
static void wait_for_replay(void) {
	const gint64 end = g_get_monotonic_time() + 20 * G_USEC_PER_SEC;
	int quiet = 0;
	while (quiet < 20) {
		cr_assert_lt(g_get_monotonic_time(), end, "the edit does not end");
		while (g_main_context_iteration(NULL, FALSE)) quiet = 0;
		quiet = processing_is_reserved_for_replay() ? 0 : quiet + 1;
		g_usleep(1000);
	}
}
#define live(call) ({ com.headless = FALSE; const gboolean good_ = (call); wait_for_replay(); com.headless = TRUE; good_; })

/* ---- a locked layer ---------------------------------------------------------- */

struct state { guint undos, redos; int live; float a, b; };

static struct state now(void) {
	return (struct state){ undos(), redos(), nde_history_live_count(), a->fit->fdata[5], b->fit->fdata[5] };
}

static void expect_same(struct state s, const char *what) {
	const struct state n = now();
	cr_expect(n.undos == s.undos && n.redos == s.redos && n.live == s.live && n.a == s.a && n.b == s.b,
	          "%s: undo %u %u, redo %u %u, records %d %d, values %f %f, %f %f", what, s.undos, n.undos,
	          s.redos, n.redos, s.live, n.live, s.a, n.a, s.b, n.b);
}

/* The lock is a step like others: undo goes behind it and back */
Test(flis_interplay, undo_goes_behind_a_lock) {
	multiply("0.5");
	cr_assert(ok(process_flis_setlocked, "flis_setlocked B on"));
	for (int k = 0; k < 2; k++) {
		const struct state s = now();
		run(process_fmul, "fmul 0.5");
		expect_same(s, "refused");
		cr_expect_eq(undo_display_data(UNDO), 0);
		cr_expect_not(b->locked);
		cr_expect_eq(undo_display_data(UNDO), 0);
		expect_value(b, 0.4);
		cr_expect_eq(undo_display_data(REDO), 0);
		cr_expect_eq(undo_display_data(REDO), 0);
		cr_expect(b->locked);
		expect_value(b, 0.2);
	}
}

/* What is refused leaves the redo branch alone, whatever it is */
Test(flis_interplay, refused_for_a_lock_keeps_the_redo_branch) {
	flis_group_t *g = flis_group_add("G");
	b->group_id = g->item_id;
	cr_assert_eq(flis_layer_set_lmask(b, flis_test_make_const_lmask(W, H, 8, 0.5)), 0);
	multiply("0.5");
	multiply("0.5");
	undo_display_data(UNDO);
	cr_assert_eq(redos(), 1);
	b->locked = TRUE;
	const struct { int (*command)(int); const char *line; } c[] = {
		{ process_flis_removelayer, "flis_removelayer B" },
		{ process_flis_mergedown, "flis_mergedown B" },
		{ process_flis_mergegroup, "flis_mergegroup G" },
		{ process_flis_removegroup, "flis_removegroup G" },
		{ process_flis_removegroup, "flis_removegroup G -layers" },
		{ process_flis_movemask, "flis_movemask B A" },
		{ process_flis_setmaskactive, "flis_setmaskactive B off" },
		{ process_flis_setopacity, "flis_setopacity B 0.5" },
		{ process_flis_setposition, "flis_setposition B 3 4" },
		{ process_flis_canvas_rotate, "flis_canvas_rotate 90 -layers" },
		{ process_flis_canvas_rotate, "flis_canvas_rotate 90" },
		{ process_flis_layers_match, "flis_layers_match" },
		{ process_flis_clearmask, "flis_clearmask B" },
		{ process_mask_from_lum, "mask_from_lum -layermask=B" },
		{ process_flis_flatten, "flis_flatten" },
	};
	const struct state s = now();
	for (guint i = 0; i < G_N_ELEMENTS(c); i++) {
		run(c[i].command, c[i].line);   /* a job reports its refusal later */
		expect_same(s, c[i].line);
	}
	cr_expect_eq(b->group_id, g->item_id);
	cr_expect(b->lmask && b->lmask_active && !a->lmask);
}

static int ready;
static void on_ready(gboolean good, gpointer user) { ready = good ? 1 : -1; }

Test(flis_interplay, history_of_a_locked_layer) {
	multiply("0.5");
	multiply("0.25");
	const gint64 first = first_id("arith.fmul"), last = last_id("arith.fmul");
	undo_display_data(UNDO);
	undo_display_data(REDO);
	b->locked = TRUE;
	const struct state s = now();
	cr_expect_not(edit(nde_amend_start(first, "coeff=0.1")));
	cr_expect_not(edit(nde_amend_start(first, "coeff=-1")));
	cr_expect_not(edit(nde_delete_start(last)));
	cr_expect_not(edit(nde_reorder_start(first, last, TRUE)));
	cr_expect_not(edit(nde_amend_preview_start(first, on_ready, NULL)));
	cr_expect_not(edit(nde_edit_at_start(last, on_ready, NULL)));
	settle();
	expect_same(s, "edits");
	cr_expect_not(nde_amend_preview_active());
	cr_expect_eq(ready, 0);
	b->locked = FALSE;
	/* values out of range are refused, and nothing is changed */
	cr_expect_not(edit(nde_amend_start(first, "coeff=-1")));
	expect_same(s, "value out of range");
	delete(last);
	expect_value(b, 0.2);
}

/* The end of an edit changes the layer: no lock is set until then */
Test(flis_interplay, no_lock_during_an_edit) {
	multiply("0.5");
	multiply("0.25");
	const gint64 first = first_id("arith.fmul"), last = last_id("arith.fmul");
	cr_assert(live(nde_amend_preview_start(first, on_ready, NULL)));
	cr_assert_eq(ready, 1);
	run(process_flis_setlocked, "flis_setlocked B on");
	cr_expect_not(b->locked);
	live(nde_amend_preview_end(TRUE, "coeff=0.1"));
	cr_expect_not(nde_amend_preview_active());
	expect_value(b, 0.01);
	cr_assert(live(nde_edit_at_start(last, on_ready, NULL)));
	multiply("0.5");
	run(process_flis_setlocked, "flis_setlocked B on");
	cr_expect_not(b->locked);
	live(nde_edit_at_end(TRUE));
	expect_value(b, 0.005);
	cr_assert(ok(process_flis_setlocked, "flis_setlocked B on"));
	cr_expect(b->locked);
}

/* Other layers can be edited beside a locked one */
Test(flis_interplay, history_beside_a_locked_layer) {
	multiply("0.5");
	activate(a);
	multiply("0.5");
	b->locked = TRUE;
	amend(last_id("arith.fmul"), "coeff=0.1");
	expect_value(a, 0.02);
	expect_value(b, 0.2);
}

/* With a processing mask and a layer mask */
Test(flis_interplay, masks_of_a_locked_layer) {
	cr_assert(ok(process_mask_from_lum, "mask_from_lum"));
	cr_assert_not_null(b->fit->mask);
	cr_assert(ok(process_fmul, "fmul 0.5 -mask"));
	const float masked = b->fit->fdata[5];
	const struct state before = now();
	b->locked = TRUE;
	run(process_fmul, "fmul 0.5 -mask");
	run(process_mask_from_lum, "mask_from_lum");
	run(process_invert_mask, "mask_invert");
	run(process_mask_from_lum, "mask_from_lum -layermask=B");
	expect_same(before, "with masks");
	b->locked = FALSE;
	undo_display_data(UNDO);
	expect_value(b, 0.4);
	undo_display_data(REDO);
	expect_value(b, masked);
	cr_expect_not_null(b->fit->mask);
}

/* ---- merges --------------------------------------------------------------------- */

/* A merge has no undo entry; its step can be deleted, and the layers are back */
Test(flis_interplay, merge_down_and_back) {
	multiply("0.5");
	undo_display_data(UNDO);
	undo_display_data(REDO);
	activate(a);
	multiply("0.5");
	undo_display_data(UNDO);
	cr_assert_eq(redos(), 1);
	const gint id_a = a->item_id, id_b = b->item_id;
	cr_assert_eq(flis_layer_set_opacity(b, 0.5f), 0);
	cr_assert(ok(process_flis_mergedown, "flis_mergedown B"));
	cr_expect_eq(flis_layer_count(), 1);
	cr_expect_eq(redos(), 0);
	flis_layer_t *m = com.uniq->layers->data;
	const float merged = m->fit->fdata[5];
	cr_expect_float_eq(merged, 0.2, 1e-4);
	/* what is left to undo must not disturb it */
	for (int k = 0; k < 5 && undos(); k++)
		undo_display_data(UNDO);
	m = com.uniq->layers->data;
	cr_expect_float_eq(m->fit->fdata[5], merged, 1e-6);
	const gint64 merge = last_id("layer.merge_down");
	cr_assert(merge > 0);
	cr_assert(edit(nde_composite_undo_start(merge)));
	cr_assert_eq(flis_layer_count(), 2);
	a = flis_layer_get_by_id(id_a);
	b = flis_layer_get_by_id(id_b);
	cr_assert(a && b);
	expect_value(a, 0.2);
	expect_value(b, 0.2);
	cr_expect_float_eq(b->opacity, 0.5, 1e-6);
	/* the steps before are there, and undo works for new ones */
	amend(first_id("arith.fmul"), "coeff=0.25");
	expect_value(b, 0.1);
	activate(b);
	multiply("0.5");
	undo_display_data(UNDO);
	expect_value(b, 0.1);
}

/* The undo entry and the baseline of the history share their pixels; the merge
 * takes the layer away, which must not take the pixels of the other */
Test(flis_interplay, shared_states_and_a_merge) {
	flis_layer_t *c = flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.6f), "C");
	activate(a);
	multiply("0.5");
	activate(b);
	multiply("0.5");
	activate(c);
	multiply("0.5");
	cr_assert(ok(process_flis_mergedown, "flis_mergedown C"));
	undo_display_data(UNDO);
	expect_value(a, undos() ? 0.1 : 0.2);
	activate(a);
	multiply("0.5");
	const float value = a->fit->fdata[5];
	undo_display_data(UNDO);
	undo_display_data(REDO);
	expect_value(a, value);
	cr_assert(edit(nde_composite_undo_start(last_id("layer.merge_down"))));
	cr_assert_eq(flis_layer_count(), 3);
	for (GSList *l = com.uniq->layers; l; l = l->next)
		if (!strcmp(((flis_layer_t *)l->data)->layer_name, "C"))
			expect_value((flis_layer_t *)l->data, 0.3);
}

/* ---- the canvas turned with the layers ------------------------------------------- */

struct place { gint x, y; guint w, h, cw, ch; };
static struct place place(const flis_layer_t *l) {
	return (struct place){ l->position_x, l->position_y, l->fit->rx, l->fit->ry, com.uniq->canvas_w, com.uniq->canvas_h };
}
#define expect_place(l, p, what) do { const struct place q = place(l); \
	cr_expect(!memcmp(&q, &(p), sizeof q), "%s, %s: at %d,%d %ux%u on %ux%u, not %d,%d %ux%u on %ux%u", what, (l)->layer_name, \
	          q.x, q.y, q.w, q.h, q.cw, q.ch, (p).x, (p).y, (p).w, (p).h, (p).cw, (p).ch); } while (0)

static void turned(const char *line) {
	flis_layer_t *c = flis_test_add_layer(flis_test_make_mono_fits(6, 4, 0.8f), "C");
	c->position_x = 7;
	c->position_y = 1;
	activate(c);
	multiply("0.5");
	const struct place a0 = place(a), c0 = place(c);
	cr_assert(ok(process_flis_canvas_rotate, line));
	const struct place a1 = place(a), c1 = place(c);
	cr_assert(memcmp(&c0, &c1, sizeof c0));
	const int live = nde_history_live_count();
	undo_display_data(UNDO);
	expect_place(a, a0, "undone");
	expect_place(c, c0, "undone");
	undo_display_data(REDO);
	expect_place(a, a1, "redone");
	expect_place(c, c1, "redone");
	cr_expect_eq(nde_history_live_count(), live);
	/* replayed */
	amend(last_id("arith.fmul"), "coeff=0.25");
	expect_place(a, a1, "after an edit");
	expect_place(c, c1, "after an edit");
	cr_expect_float_eq(c->fit->fdata[c->fit->rx * (c->fit->ry / 2) + c->fit->rx / 2], 0.2, 1e-3);
	/* and a second one on top */
	cr_assert(ok(process_flis_canvas_rotate, line));
	const struct place a2 = place(a), c2 = place(c);
	amend(last_id("arith.fmul"), "coeff=0.5");
	expect_place(a, a2, "two turns");
	expect_place(c, c2, "two turns");
}

Test(flis_interplay, quarter_turn_with_layers) { turned("flis_canvas_rotate 90 -layers"); }
Test(flis_interplay, small_turn_with_layers) { turned("flis_canvas_rotate 20 -layers"); }
Test(flis_interplay, quarter_turn_of_the_canvas) { turned("flis_canvas_rotate 90"); }

/* ---- registration of layers that are moved before and after --------------------- */

Test(flis_interplay, registration_between_moves, .timeout = 120) {
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.9;
	flis_layer_t *r = flis_test_add_layer(make_star_field(400, 300, 0, 0), "R");
	flis_layer_t *s = flis_test_add_layer(make_star_field(400, 300, 15, 9), "S");
	com.uniq->layers = g_slist_remove(g_slist_remove(com.uniq->layers, a), b);
	com.uniq->canvas_w = 420;
	com.uniq->canvas_h = 310;
	activate(s);
	multiply("0.9");
	cr_assert(ok(process_flis_setposition, "flis_setposition S 4 6"));
	cr_assert(ok(process_flis_setposition, "flis_setposition R 10 5"));
	const struct place r0 = place(r), s0 = place(s);
	com.selection = (rectangle){ 120, 80, 128, 128 };
	cr_assert(ok(process_flis_register_layers, "flis_register_layers -method=dft -ref=R"));
	const struct place r1 = place(r), s1 = place(s);
	expect_place(r, r0, "the reference");
	cr_expect(s1.x - r1.x == -15 && s1.y - r1.y == 9, "S is at %d,%d from R", s1.x - r1.x, s1.y - r1.y);
	undo_display_data(UNDO);
	expect_place(s, s0, "undone");
	undo_display_data(REDO);
	expect_place(s, s1, "redone");
	cr_assert(ok(process_flis_setposition, "flis_setposition S 100 50"));
	const struct place s2 = place(s);
	amend(last_id("arith.fmul"), "coeff=0.8");
	expect_place(r, r1, "after an edit");
	expect_place(s, s2, "after an edit");
	delete(last_id("flis.register"));
	expect_place(r, r0, "without the registration");
	cr_expect(s->position_x == s0.x + 100 - s1.x && s->position_y == s0.y + 50 - s1.y,
	          "S is at %d,%d", s->position_x, s->position_y);
	cr_expect(s->fit->rx == s0.w && com.uniq->canvas_w == 420 && com.uniq->canvas_h == 310);
	flis_layer_free(a);
	flis_layer_free(b);
}

/* ---- removing a group with its layers ---------------------------------------------- */

Test(flis_interplay, removed_group_is_in_the_history) {
	flis_layer_t *c = flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.6f), "C");
	flis_group_t *g = flis_group_add("G");
	b->group_id = c->group_id = g->item_id;
	const gint id_b = b->item_id, id_c = c->item_id;
	activate(a);
	multiply("0.5");
	multiply("0.5");
	undo_display_data(UNDO);
	cr_assert_eq(redos(), 1);
	cr_assert(ok(process_flis_removegroup, "flis_removegroup G -layers"));
	cr_expect_eq(redos(), 0);
	cr_expect_eq(recorded("layer.remove", id_b), 1);
	cr_expect_eq(recorded("layer.remove", id_c), 1);
	cr_expect_eq(flis_layer_count(), 1);
	undo_display_data(UNDO);
	expect_value(a, 0.2);
}

/* With a step being inserted into one of its layers all of it stays */
Test(flis_interplay, group_with_an_insertion_is_kept) {
	flis_layer_t *c = flis_test_add_layer(flis_test_make_mono_fits(W, H, 0.6f), "C");
	flis_group_t *g = flis_group_add("G");
	b->group_id = c->group_id = g->item_id;
	activate(c);
	multiply("0.5");
	cr_assert(live(nde_edit_at_start(last_id("arith.fmul"), on_ready, NULL)));
	cr_assert_eq(ready, 1);
	const struct state s = now();
	run(process_flis_removegroup, "flis_removegroup G -layers");
	expect_same(s, "insertion");
	cr_expect_eq(flis_layer_count(), 3);
	cr_expect_eq(b->group_id, g->item_id);
	live(nde_edit_at_end(FALSE));
	expect_value(c, 0.3);
}

/* ---- pixels that become 0 ------------------------------------------------------- */

Test(flis_interplay, dark_pixels_stay_opaque) {
	a->fit->fdata[0] = 0.f;         /* without data */
	a->fit->fdata[1] = 0.05f;
	flis_affine_layer_pixels(a->fit, 1.0, -0.1);
	cr_expect_eq(a->fit->fdata[0], 0.f);
	cr_expect(a->fit->fdata[1] > 0.f && a->fit->fdata[1] < 1e-6f);
	expect_value(a, 0.1);
	WORD px[3] = { 0, 1, 1000 };
	fits f = { .rx = 3, .ry = 1, .naxes = { 3, 1, 1 }, .type = DATA_USHORT, .data = px, .pdata = { px, px, px } };
	flis_affine_layer_pixels(&f, 0.4, 0.0);
	cr_expect(px[0] == 0 && px[1] == 1 && px[2] == 400, "%d %d %d", px[0], px[1], px[2]);
}

Test(flis_interplay, depth_of_an_export_without_the_base) {
	a->fit->bitpix = FLOAT_IMG;
	b->fit->bitpix = USHORT_IMG;
	for (int k = 0; k < 4; k++) {
		a->visible = k & 1;
		b->visible = k & 2;
		fits *flat = flis_export_image_new();
		cr_assert_not_null(flat);
		cr_expect_eq(flat->bitpix, k == 2 ? USHORT_IMG : FLOAT_IMG, "%d: %d", k, flat->bitpix);
		flis_export_image_free(flat);
	}
}

/* The question before a merge does not wait for an operation, and does not say
 * that the picture is kept when it could not look */
Test(flis_interplay, question_during_an_operation) {
	cr_assert(!flis_merge_changes_picture(b));
	flis_stack_writer_lock();
	cr_expect(flis_merge_changes_picture(b));
	flis_stack_writer_unlock();
	g_rw_lock_writer_lock(&a->fit->rwlock);
	cr_expect(flis_merge_changes_picture(b));
	g_rw_lock_writer_unlock(&a->fit->rwlock);
	cr_expect(!flis_merge_changes_picture(b));
	/* all locks are free again */
	flis_stack_writer_lock();
	flis_stack_writer_unlock();
	cr_expect(g_rw_lock_writer_trylock(&a->fit->rwlock) && g_rw_lock_writer_trylock(&b->fit->rwlock));
}

/* The options of a save are those of the active layer, whichever it is */
Test(flis_interplay, options_of_an_export) {
	gfit->checksum = TRUE;
	fits *flat = flis_export_image_new();
	cr_assert_not_null(flat);
	cr_expect(flat->checksum);
	flis_export_image_free(flat);
}
