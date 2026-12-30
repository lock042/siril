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
 * test_flis_gpu_compose_cache — the GPU compose path's render tree and its
 * tile cache.  No display is needed: building a GtkSnapshot is plain data, and
 * GSK draws the finished node onto a Cairo image surface.  The source is
 * included to look at the cache.
 */

#include <criterion/criterion.h>

#include "../gui-gtk4/flis_gpu_compose.c"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;
guiinfo gui;

static void setup(void) {
	flis_test_init_com();
	com.max_thread = 4;
	com.pref.gui.flis_tile_budget_mb = FLIS_CACHE_BUDGET_MIN_MB;
	for (int i = 0; i <= USHRT_MAX; i++)
		gui.remap_index[0][i] = (BYTE)(i >> 8);
	gui.lo = 0;
	gui.hi = USHRT_MAX;
}

static void teardown(void) {
	flis_gpu_compose_drain();
	flis_gpu_compose_free_all();
	flis_test_cleanup_com();
}

TestSuite(flis_gpu_cache, .init = setup, .fini = teardown);

/* Render the document at @zoom, all of it visible. */
static GskRenderNode *render(guint w, guint h, float zoom) {
	com.uniq->canvas_w = w;
	com.uniq->canvas_h = h;
	const graphene_rect_t dst = GRAPHENE_RECT_INIT(0.f, 0.f, w * zoom, h * zoom);
	const graphene_rect_t visible = GRAPHENE_RECT_INIT(0.f, 0.f, w, h);
	GtkSnapshot *snapshot = gtk_snapshot_new();
	cr_assert(flis_gpu_compose_render(snapshot, com.uniq->layers, w, h, &dst,
	                                  &visible, GSK_SCALING_FILTER_NEAREST));
	return gtk_snapshot_free_to_node(snapshot);
}

/* Wait for the bake thread to run out of work. */
static void settle(void) {
	for (int i = 0; i < 10000; i++) {
		g_mutex_lock(&g_cache_mutex);
		const gboolean running = g_bake_running;
		g_mutex_unlock(&g_cache_mutex);
		if (!running) return;
		g_usleep(1000);
	}
	cr_assert_fail("the bake thread does not finish");
}

/* Render, let the tiles become ready, and render again: what the user ends up
 * looking at. */
static GskRenderNode *render_settled(guint w, guint h, float zoom) {
	gsk_render_node_unref(render(w, h, zoom));
	settle();
	return render(w, h, zoom);
}

/* Largest difference, in 1/255, between the GPU tree and the CPU compositor. */
static int difference_to_cpu(guint w, guint h) {
	GskRenderNode *node = render_settled(w, h, 1.f);
	cr_assert_not_null(node);
	cairo_surface_t *surface = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, w, h);
	cairo_t *cr = cairo_create(surface);
	gsk_render_node_draw(node, cr);
	cairo_destroy(cr);
	cairo_surface_flush(surface);
	gsk_render_node_unref(node);

	fits *cpu = flis_render_layers(com.uniq->layers);
	cr_assert_not_null(cpu);
	int worst = 0;
	for (guint y = 0; y < h; y++) {
		const guint32 *row = (const guint32 *)(cairo_image_surface_get_data(surface)
				+ (size_t)y * cairo_image_surface_get_stride(surface));
		for (guint x = 0; x < w; x++) {
			for (int c = 0; c < 3; c++) {
				const int gpu = (row[x] >> (16 - 8 * c)) & 0xff;
				const int ref = gui.remap_index[0][roundf_to_WORD(cpu->fpdata[c][(size_t)(h - 1 - y) * w + x]
				                                   * USHRT_MAX_SINGLE)];
				worst = MAX(worst, abs(gpu - ref));
			}
		}
	}
	clearfits(cpu);
	free(cpu);
	cairo_surface_destroy(surface);
	return worst;
}

static int resident_tiles(gint item_id) {
	const struct cache_slot *s = find_slot(item_id);
	int n = 0;
	for (int i = 0; s && s->tiles && i < s->tile_cols * s->tile_rows; i++)
		n += s->tiles[i] != NULL;
	return n;
}

static flis_layer_t *add_word_layer(int w, int h) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, w, h, 1, DATA_USHORT), 0);
	for (size_t i = 0; i < (size_t)w * h; i++)
		f->data[i] = 30000;
	return flis_test_add_layer(f, "layer");
}

/* Two layers, the upper one with holes.  @masked: 50% layer mask.  @grouped: in
 * a NORMAL group of its own. */
static int two_layers_difference(gboolean masked, gboolean grouped, float opacity) {
	flis_test_add_layer(flis_test_make_rgb_fits(16, 16, 0.6f, 0.4f, 0.2f), "base");
	fits *holes = flis_test_make_rgb_fits(16, 16, 0.2f, 0.7f, 0.9f);
	for (int c = 0; c < 3; c++)
		memset(holes->fpdata[c], 0, 100 * sizeof(float));
	flis_layer_t *top = flis_test_add_layer(holes, "top");
	cr_assert_eq(flis_layer_set_opacity(top, opacity), 0);
	if (masked) {
		cr_assert_eq(flis_layer_set_lmask(top, flis_test_make_const_lmask(16, 16, 8, 0.5)), 0);
		top->lmask_active = TRUE;
	}
	if (grouped) {
		flis_group_t *g = flis_group_add("g");
		g->blend_mode = FLIS_BLEND_NORMAL;
		top->group_id = g->item_id;
	}
	return difference_to_cpu(16, 16);
}

/* With a straight display curve the two ways to compose must agree. */
Test(flis_gpu_cache, no_data_shows_the_layer_below) {
	const int d = two_layers_difference(FALSE, FALSE, 1.f);
	cr_assert(d <= 2, "differs by %d", d);
}

Test(flis_gpu_cache, opacity_matches_the_cpu_compositor) {
	const int d = two_layers_difference(FALSE, FALSE, 0.5f);
	cr_assert(d <= 2, "differs by %d", d);
}

Test(flis_gpu_cache, layer_mask_matches_the_cpu_compositor) {
	const int d = two_layers_difference(TRUE, FALSE, 1.f);
	cr_assert(d <= 2, "differs by %d", d);
}

Test(flis_gpu_cache, masked_group_member_matches_the_cpu_compositor) {
	const int d = two_layers_difference(TRUE, TRUE, 0.7f);
	cr_assert(d <= 2, "differs by %d", d);
}

Test(flis_gpu_cache, group_matches_the_cpu_compositor) {
	const int d = two_layers_difference(FALSE, TRUE, 0.5f);
	cr_assert(d <= 2, "differs by %d", d);
}

/* The blend modes as GSK draws them, against the compositor that merging and
 * exporting use.  The colours are whole numbers of 1/255 and far from grey, so
 * that 8 bits are enough. */
static void modes_difference(gboolean non_separable, float opacity, gboolean masked) {
	for (int mode = FLIS_BLEND_NORMAL; mode < FLIS_BLEND_CHROMA; mode <<= 1) {
		const gboolean ns = mode == FLIS_BLEND_HUE || mode == FLIS_BLEND_SATURATION ||
				mode == FLIS_BLEND_COLOR || mode == FLIS_BLEND_LUMINOSITY;
		if (ns != non_separable)
			continue;
		fits *f[2];
		guint32 r = 12345;
		for (int k = 0; k < 2; k++) {
			f[k] = flis_test_make_rgb_fits(16, 16, 0.f, 0.f, 0.f);
			for (int i = 0; i < 256; i++) {
				r = r * 1664525u + 1013904223u;
				const int v[3] = { 13 + (r >> 8) % 60, 100 + (r >> 14) % 50, 180 + (r >> 20) % 60 };
				for (int c = 0; c < 3; c++)
					f[k]->fpdata[c][i] = v[(c + (r >> 27)) % 3] / 255.f;
			}
		}
		flis_test_add_layer(f[0], "base");
		flis_layer_t *top = flis_test_add_layer(f[1], "top");
		cr_assert_eq(flis_layer_set_blend_mode(top, mode), 0);
		cr_assert_eq(flis_layer_set_opacity(top, opacity), 0);
		if (masked) {
			cr_assert_eq(flis_layer_set_lmask(top, flis_test_make_const_lmask(16, 16, 8, 0.4)), 0);
			top->lmask_active = TRUE;
		}
		const int d = difference_to_cpu(16, 16);
		/* these two divide, which enlarges the rounding to 8 bits on the screen */
		const int allowed = mode == FLIS_BLEND_COLOR_DODGE || mode == FLIS_BLEND_COLOR_BURN ? 4 : 2;
		cr_expect(d <= allowed, "mode %d, opacity %g, mask %d: screen and compositor differ by %d of 255", mode, opacity, masked, d);
		flis_gpu_compose_drain();
		flis_gpu_compose_free_all();
		flis_free_layers(com.uniq);
	}
}
Test(flis_gpu_cache, separable_modes_match_the_cpu_compositor) { modes_difference(FALSE, 1.f, FALSE); }
Test(flis_gpu_cache, separable_modes_with_opacity_match_the_cpu_compositor) { modes_difference(FALSE, 0.6f, FALSE); }
Test(flis_gpu_cache, separable_modes_with_a_mask_match_the_cpu_compositor) { modes_difference(FALSE, 1.f, TRUE); }
Test(flis_gpu_cache, non_separable_modes_match_the_cpu_compositor) { modes_difference(TRUE, 1.f, FALSE); }
Test(flis_gpu_cache, non_separable_modes_with_opacity_match_the_cpu_compositor) { modes_difference(TRUE, 0.6f, FALSE); }
Test(flis_gpu_cache, non_separable_modes_with_a_mask_match_the_cpu_compositor) { modes_difference(TRUE, 1.f, TRUE); }

Test(flis_gpu_cache, hidden_layers_leave_the_background) {
	flis_layer_t *a = flis_test_add_layer(flis_test_make_rgb_fits(8, 8, 1.f, 1.f, 1.f), "a");
	a->visible = FALSE;
	com.uniq->canvas_bg_r = 0.5;
	const int d = difference_to_cpu(8, 8);
	cr_assert(d <= 1, "differs by %d", d);
}

/* A mask the compositor ignores for its size must not hide anything here. */
Test(flis_gpu_cache, mask_of_another_size_is_ignored) {
	flis_layer_t *a = flis_test_add_layer(flis_test_make_rgb_fits(8, 8, .5f, .5f, .5f), "a");
	a->lmask = flis_test_make_const_lmask(4, 4, 8, 0.0);
	a->lmask_active = TRUE;
	const int d = difference_to_cpu(8, 8);
	cr_assert(d <= 1, "differs by %d", d);
}

/* What is on screen exceeds the budget at a zoom that needs full resolution:
 * all of it stays, and a second frame bakes nothing. */
Test(flis_gpu_cache, visible_tiles_are_not_evicted) {
	flis_layer_t *l[3];
	for (int i = 0; i < 3; i++)
		l[i] = add_word_layer(4096, 4096);
	gsk_render_node_unref(render_settled(4096, 4096, 1.f));
	cr_assert(g_cache_bytes > flis_cache_budget_bytes(), "fixture is too small");
	GdkTexture *before[3][4];
	for (int i = 0; i < 3; i++) {
		cr_assert_eq(resident_tiles(l[i]->item_id), 4, "layer %d", i);
		for (int t = 0; t < 4; t++)
			before[i][t] = g_object_ref(find_slot(l[i]->item_id)->tiles[t]);
	}
	gsk_render_node_unref(render_settled(4096, 4096, 1.f));
	for (int i = 0; i < 3; i++)
		for (int t = 0; t < 4; t++) {
			cr_assert_eq(find_slot(l[i]->item_id)->tiles[t], before[i][t],
			             "layer %d tile %d was baked again", i, t);
			g_object_unref(before[i][t]);
		}
}

/* Zooming out: full-resolution tiles give way when they no longer fit the
 * budget together, and stay while they do. */
Test(flis_gpu_cache, zooming_out_returns_to_the_budget) {
	flis_layer_t *a = add_word_layer(4096, 4096);
	gsk_render_node_unref(render_settled(4096, 4096, 1.f));
	gsk_render_node_unref(render_settled(4096, 4096, 0.4f));
	cr_assert_eq(slot_finest_mip(find_slot(a->item_id)), 1, "one layer fits: keep it");
	for (int i = 0; i < 2; i++)
		add_word_layer(4096, 4096);
	gsk_render_node_unref(render_settled(4096, 4096, 1.f));
	gsk_render_node_unref(render_settled(4096, 4096, 0.4f));
	cr_assert_eq(slot_finest_mip(find_slot(a->item_id)), 2);
	cr_assert(g_cache_bytes <= flis_cache_budget_bytes());
}

/* A frame does not wait for full-resolution tiles: a missing one is drawn
 * coarse, and replaced by the bake thread. */
Test(flis_gpu_cache, missing_tiles_are_drawn_coarse_then_refined) {
	flis_layer_t *a = add_word_layer(4096, 4096);
	gui.suppress_drawarea_redraw = 1;   /* hold the bake thread back */
	gsk_render_node_unref(render(4096, 4096, 1.f));
	const struct cache_slot *s = find_slot(a->item_id);
	cr_assert_eq(resident_tiles(a->item_id), 4);
	cr_assert_eq(slot_finest_mip(s), 4);
	cr_assert_not(g_bake_running);
	gui.suppress_drawarea_redraw = 0;
	gsk_render_node_unref(render_settled(4096, 4096, 1.f));
	for (int i = 0; i < 4; i++)
		cr_assert(tile_is_current(s, i) && s->tile_mip[i] == 1, "tile %d", i);
}

/* After an edit the old tile stays until the new one is there. */
Test(flis_gpu_cache, outdated_tiles_stay_until_replaced) {
	flis_layer_t *a = add_word_layer(3000, 3000);
	flis_layer_t *b = add_word_layer(3000, 3000);
	gsk_render_node_unref(render_settled(3000, 3000, 1.f));
	const struct cache_slot *sa = find_slot(a->item_id), *sb = find_slot(b->item_id);
	GdkTexture *old_a = g_object_ref(sa->tiles[0]), *old_b = g_object_ref(sb->tiles[0]);
	flis_gpu_compose_invalidate_layer(a->item_id);
	cr_assert_eq(sa->tiles[0], old_a);
	cr_assert_not(tile_is_current(sa, 0));
	gui.suppress_drawarea_redraw = 1;
	gsk_render_node_unref(render(3000, 3000, 1.f));
	cr_assert_eq(sa->tiles[0], old_a, "replaced by a coarse tile");
	gui.suppress_drawarea_redraw = 0;
	gsk_render_node_unref(render_settled(3000, 3000, 1.f));
	cr_assert(sa->tiles[0] != old_a && tile_is_current(sa, 0));
	cr_assert_eq(sb->tiles[0], old_b, "the other layer was baked again");
	g_object_unref(old_a);
	g_object_unref(old_b);
}

/* The result must be the new pixels, not just a new texture. */
Test(flis_gpu_cache, edited_pixels_reach_the_screen) {
	flis_layer_t *a = add_word_layer(600, 600);
	cr_assert(difference_to_cpu(600, 600) <= 1);
	for (size_t i = 0; i < 600 * 600; i++)
		a->fit->data[i] = 60000;
	flis_gpu_compose_invalidate_layer(a->item_id);
	cr_assert(difference_to_cpu(600, 600) <= 1);
}

static GskRenderNode *render_part(guint w, guint h, float zoom, float x, float y, float vw, float vh) {
	com.uniq->canvas_w = w;
	com.uniq->canvas_h = h;
	const graphene_rect_t dst = GRAPHENE_RECT_INIT(0.f, 0.f, w * zoom, h * zoom);
	const graphene_rect_t visible = GRAPHENE_RECT_INIT(x, y, vw, vh);
	GtkSnapshot *snapshot = gtk_snapshot_new();
	cr_assert(flis_gpu_compose_render(snapshot, com.uniq->layers, w, h, &dst,
	                                  &visible, GSK_SCALING_FILTER_NEAREST));
	return gtk_snapshot_free_to_node(snapshot);
}

/* Panning by a tile finds the surrounding ring ready. */
Test(flis_gpu_cache, tiles_around_the_screen_are_prepared) {
	com.pref.gui.flis_tile_budget_mb = 1024;
	flis_layer_t *a = add_word_layer(8192, 4096);
	gsk_render_node_unref(render_part(8192, 4096, 1.f, 100.f, 100.f, 1000.f, 1000.f));
	settle();
	const struct cache_slot *s = find_slot(a->item_id);
	cr_assert(tile_is_current(s, 0) && tile_is_current(s, 1) && tile_is_current(s, 4) && tile_is_current(s, 5));
	cr_assert_null(s->tiles[2]);
	cr_assert_eq(s->tile_mip[5], 1);
}

/* With room to spare, the next zoom in finds its tiles ready, and a zoom level
 * that has settled asks for nothing more. */
Test(flis_gpu_cache, next_finer_mip_is_prepared_if_it_fits) {
	com.pref.gui.flis_tile_budget_mb = 1024;
	flis_layer_t *a = add_word_layer(4096, 4096);
	gsk_render_node_unref(render_settled(4096, 4096, 0.2f));
	const struct cache_slot *s = find_slot(a->item_id);
	cr_assert_eq(s->mip_stride, 4);
	for (int i = 0; i < 4; i++)
		cr_assert_eq(s->tile_mip[i], 2, "tile %d", i);
	cr_assert_not(g_bake_running, "nothing should be left to do");
	GdkTexture *ready = s->tiles[0];
	gsk_render_node_unref(render(4096, 4096, 0.4f));
	cr_assert_eq(s->tiles[0], ready);
	cr_assert(tile_is_current(s, 0));
}

/* Without room, it is not: that would only drive out visible tiles. */
Test(flis_gpu_cache, next_finer_mip_is_not_prepared_beyond_the_budget) {
	flis_layer_t *l[4];
	for (int i = 0; i < 4; i++)
		l[i] = add_word_layer(4096, 4096);
	gsk_render_node_unref(render_settled(4096, 4096, 0.4f));
	for (int i = 0; i < 4; i++)
		cr_assert_eq(slot_finest_mip(find_slot(l[i]->item_id)), 2);
	cr_assert(g_cache_bytes <= flis_cache_budget_bytes());
}

/* An image being written to is left alone, and drain() does not wait for it. */
Test(flis_gpu_cache, bakes_do_not_wait_for_a_writer, .timeout = 20) {
	flis_layer_t *a = add_word_layer(3000, 3000);
	g_rw_lock_writer_lock(&a->fit->rwlock);
	gsk_render_node_unref(render(3000, 3000, 1.f));
	settle();
	cr_assert_not(tile_is_current(find_slot(a->item_id), 0));
	flis_gpu_compose_drain();
	g_rw_lock_writer_unlock(&a->fit->rwlock);
	gsk_render_node_unref(render_settled(3000, 3000, 1.f));
	cr_assert(tile_is_current(find_slot(a->item_id), 0));
}

/* Layers are edited and removed while the bake thread is at work. */
Test(flis_gpu_cache, layers_change_during_bakes) {
	for (int i = 0; i < 40; i++) {
		flis_layer_t *a = add_word_layer(2500, 2500);
		flis_layer_t *b = add_word_layer(2500, 2500);
		gsk_render_node_unref(render(2500, 2500, 1.f));
		g_usleep(500 * (i % 8));
		g_rw_lock_writer_lock(&a->fit->rwlock);
		memset(a->fit->data, i, 2500 * 2500 * sizeof(WORD));
		g_rw_lock_writer_unlock(&a->fit->rwlock);
		flis_gpu_compose_invalidate_layer(a->item_id);
		gsk_render_node_unref(render(2500, 2500, 1.f));
		if (i % 2) {
			flis_gpu_compose_drain();
			cr_assert_not(g_bake_running);
			flis_layer_remove(b);
			flis_layer_remove(a);
		} else {
			flis_stack_writer_lock();
			flis_layer_remove(b);
			flis_layer_remove(a);
			flis_stack_writer_unlock();
		}
	}
}

Test(flis_gpu_cache, slots_of_deleted_layers_are_released) {
	flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.5f), "base");
	for (int i = 0; i < 2 * FLIS_CACHE_MAX; i++) {
		flis_layer_t *l = flis_test_add_layer(flis_test_make_mono_fits(8, 8, 0.5f), "x");
		gsk_render_node_unref(render(8, 8, 1.f));
		cr_assert_eq(flis_layer_remove(l), 0);
	}
	gsk_render_node_unref(render(8, 8, 1.f));
	int used = 0;
	for (int i = 0; i < FLIS_CACHE_MAX; i++)
		used += g_cache[i].item_id != 0;
	cr_assert_eq(used, 1);
}
