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
 * test_flis_merge_picture — a merge keeps the picture, or
 * flis_merge_changes_picture() has said before that it may not (LAY-06); and
 * the recorded step gives the same pixels.  Random documents of three or four
 * layers with masks, offsets, empty pixels, modes, opacities and groups.
 * Written after the fix.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

TestSuite(flis_merge_picture, .init = flis_test_init_com, .fini = flis_test_cleanup_com, .timeout = 60);

#define W 9
#define H 7

static gboolean chance(GRand *r, double p) { return g_rand_double(r) < p; }

static void random_document(GRand *r) {
	static const flis_blend_mode_t modes[] = { FLIS_BLEND_MULTIPLY, FLIS_BLEND_SCREEN, FLIS_BLEND_OVERLAY };
	const int n = 3 + chance(r, 0.4);
	for (int k = 0; k < n; k++) {
		const gboolean small = chance(r, 0.3);
		const int w = small ? 5 : W, h = small ? 4 : H;
		fits *f = flis_test_make_rgb_fits(w, h, .5f, .5f, .5f);
		const gboolean holes = chance(r, 0.3);
		for (int i = 0; i < w * h; i++) {
			const gboolean hole = holes && chance(r, 0.3);
			for (int c = 0; c < 3; c++)
				f->fpdata[c][i] = hole ? 0.f : (float)g_rand_double_range(r, 0.05, 0.95);
		}
		flis_layer_t *l = flis_test_add_layer(f, "layer");
		if (small) {
			l->position_x = g_rand_int_range(r, -2, 6);
			l->position_y = g_rand_int_range(r, -2, 5);
		}
		if (chance(r, 0.3)) l->opacity = (float)g_rand_double_range(r, 0.2, 0.9);
		if (chance(r, 0.25)) l->blend_mode = modes[g_rand_int_range(r, 0, 3)];
		if (chance(r, 0.3)) {
			layermask_t *m = flis_test_make_const_lmask(w, h, 8, 1.0);
			const gboolean soft = chance(r, 0.5);
			for (int i = 0; i < w * h; i++)
				((uint8_t *)m->data)[i] = soft ? g_rand_int_range(r, 0, 256) : chance(r, 0.5) ? 255 : 0;
			cr_assert_eq(flis_layer_set_lmask(l, m), 0);
			l->lmask_active = TRUE;
		}
	}
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	if (chance(r, 0.3)) com.uniq->canvas_bg_g = 0.2;
	const int groups = g_rand_int_range(r, 0, 3);
	for (int g = 0; g < groups; g++) {
		flis_group_t *grp = flis_group_add("G");
		if (chance(r, 0.5)) grp->blend_mode = chance(r, 0.7) ? FLIS_BLEND_NORMAL : modes[g_rand_int_range(r, 0, 3)];
		if (chance(r, 0.5)) grp->opacity = 0.6f;
		for (GSList *l = com.uniq->layers; l; l = l->next)
			if (chance(r, 0.45)) ((flis_layer_t *)l->data)->group_id = grp->item_id;
	}
}

static double difference(const fits *a, const fits *b) {
	double d = 0.0;
	for (int i = 0; i < W * H * 3; i++) d = fmax(d, fabs(a->fdata[i] - b->fdata[i]));
	return d;
}

static void drop(fits *f) { clearfits(f); free(f); }

static void run(gboolean whole_group) {
	int kept = 0, warned = 0, done = 0;
	com.pref.nde_cache_mb = 256;
	for (guint32 seed = 0; seed < 600; seed++) {
		GRand *r = g_rand_new_with_seed(seed);
		random_document(r);
		flis_layer_t *top = g_slist_nth_data(com.uniq->layers, g_rand_int_range(r, 1, 3));
		flis_group_t *grp = com.uniq->groups ? com.uniq->groups->data : NULL;
		fits *before = flis_render_layers(com.uniq->layers);
		const gboolean changes = whole_group ? flis_group_merge_changes_picture(grp)
		                                     : flis_merge_changes_picture(top);
		const int rc = whole_group ? (grp ? flis_merge_group(grp) : 1) : flis_merge_down_layer(top);
		fits *after = flis_render_layers(com.uniq->layers);
		const double d = difference(before, after);
		if (rc) {
			cr_expect(d == 0.0, "seed %u: a refused merge changes the picture", seed);
		} else {
			done++;
			if (changes) warned++; else kept++;
			cr_expect(changes || d < 2e-6, "seed %u: the picture changes by %.3f and nothing said so", seed, d);
			flis_layer_t *m = com.uniq->layers->data;
			for (GSList *l = com.uniq->layers; l; l = l->next)
				if (((flis_layer_t *)l->data)->item_id > m->item_id) m = l->data;
			nde_chain *chain = nde_chain_build(m->item_id);
			cr_assert(chain && chain->replayable, "seed %u: the merge cannot be replayed", seed);
			cr_assert(reserve_thread());
			gchar *err = NULL;
			fits *again = nde_chain_replay(chain, &err);
			unreserve_thread();
			cr_assert_not_null(again, "seed %u: %s", seed, err ? err : "?");
			cr_expect(difference(again, m->fit) < 2e-6, "seed %u: the replay differs", seed);
			drop(again);
			nde_chain_free(chain);
		}
		drop(before);
		drop(after);
		g_rand_free(r);
		flis_test_cleanup_com();
		flis_test_init_com();
		com.pref.nde_cache_mb = 256;
	}
	cr_log_info("%d merges, %d keep the picture, %d warned", done, kept, warned);
	cr_assert(kept > 20 && warned > 20, "setup: %d kept, %d warned of %d", kept, warned, done);
}

Test(flis_merge_picture, merge_down) { run(FALSE); }
Test(flis_merge_picture, merge_group) { run(TRUE); }
