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

/*
 * NDE checkpoint tables of the loaded image (com.uniq->nde_checkpoints, freed
 * with it; no image, no tables) — baselines per layer item and barrier output
 * checkpoints per record.  The pixel payloads live in the shared
 * refcounted snapshot store (nde_snapstore.[ch]); this module only OWNS
 * references and keys them.
 *
 * Locking: cp_mutex guards the tables, and com.uniq while they are looked up
 * (hence nde_checkpoint_attach_current() and _detach_current()), and is a strict LEAF — but
 * nde_snap_unref() may take the snapstore's own leaf mutex, so releases
 * follow the STEAL-THEN-UNREF pattern: detach the reference under
 * cp_mutex, unref after unlocking.  Snapshot creation/reading (swap I/O)
 * always runs outside cp_mutex.  Table lookups take a reference with the
 * atomic nde_snap_ref() (no snapstore lock) before unlocking.
 *
 * Tagging: baselines register in the snapstore tag registry as
 * POST(record 0) of their item; barrier outputs as POST(record_id).  The
 * registry is how the search for a cached restart finds them alongside
 * undo-owned and pool snapshots — one lookup path for every source.
 */

#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_retention.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_state.h"
#include "core/pixel_hash.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"

/* ======================================================================= */
/* Tables (LEAF lock; steal-then-unref for releases)                       */
/* ======================================================================= */

static GMutex      cp_mutex;

struct nde_checkpoints {
	GHashTable *baselines;  /* item_id (GINT_TO_POINTER) -> nde_snap* (ref held) */
	GHashTable *outputs;    /* gint64* (owned key) -> nde_snap* (ref held) */
	GHashTable *masks;      /* struct mask_key* (owned) -> nde_snap* (ref held) */
	/* Items whose baseline could not be stored and the user has been told so —
	 * once per item per document, not once per operation (every later
	 * operation on the item retries and fails the same way, or is refused by
	 * the history guard). */
	GHashTable *warned;     /* item_id (GINT_TO_POINTER) set */
	/* What could not be stored although the history needs it: saving would
	 * lose it for good, so save_flis() refuses. */
	GHashTable *lost_baselines;  /* item_id (GINT_TO_POINTER) set */
	GHashTable *lost_outputs;    /* gint64* (owned key) -> item_id */
	GHashTable *headers;    /* item_id (GINT_TO_POINTER) -> fits* without pixels */
};

static void header_free(gpointer header) {
	if (!header)
		return;
	clearfits(header);
	free(header);
}

/* A stored mask: the item and its last record, as the pins name them, and the
 * content.  Several contents can belong to one record, because a geometry step
 * of the image transforms its masks too. */
struct mask_key {
	gint64  record_id;
	guint64 state;
	gint    item_id;
};

static guint mask_key_hash(gconstpointer p) {
	const struct mask_key *k = p;
	return g_int64_hash(&k->state) ^ (guint)k->item_id;
}

static gboolean mask_key_equal(gconstpointer a, gconstpointer b) {
	const struct mask_key *k = a, *l = b;
	return k->state == l->state && k->record_id == l->record_id && k->item_id == l->item_id;
}

/* Any of the masks stored for a record */
static nde_snap *mask_of_record_locked(gint64 record_id) {
	struct nde_checkpoints *t = com.uniq ? com.uniq->nde_checkpoints : NULL;
	GHashTableIter it;
	gpointer k, v;
	if (!t || !record_id)
		return NULL;
	g_hash_table_iter_init(&it, t->masks);
	while (g_hash_table_iter_next(&it, &k, &v))
		if (((const struct mask_key *)k)->record_id == record_id)
			return v;
	return NULL;
}

/* The loaded image's tables; NULL when it has none, or when there is no image. */
static struct nde_checkpoints *tables_locked(void) {
	return com.uniq ? com.uniq->nde_checkpoints : NULL;
}

/* Same, created if missing; NULL only when there is no image. */
static struct nde_checkpoints *tables_ensure_locked(void) {
	if (!com.uniq)
		return NULL;
	if (!com.uniq->nde_checkpoints) {
		struct nde_checkpoints *t = g_new0(struct nde_checkpoints, 1);
		t->baselines = g_hash_table_new(g_direct_hash, g_direct_equal);
		t->outputs = g_hash_table_new_full(g_int64_hash, g_int64_equal, g_free, NULL);
		t->masks = g_hash_table_new_full(mask_key_hash, mask_key_equal, g_free, NULL);
		/* the values of all are unref'd by hand, outside the lock */
		t->warned = g_hash_table_new(g_direct_hash, g_direct_equal);
		t->lost_baselines = g_hash_table_new(g_direct_hash, g_direct_equal);
		t->lost_outputs = g_hash_table_new_full(g_int64_hash, g_int64_equal, g_free, NULL);
		t->headers = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL, header_free);
		com.uniq->nde_checkpoints = t;
	}
	return com.uniq->nde_checkpoints;
}

static nde_snap *baseline_locked(gint item_id) {
	struct nde_checkpoints *t = tables_locked();
	return t ? g_hash_table_lookup(t->baselines, GINT_TO_POINTER(item_id)) : NULL;
}

/* What an edit is going to replace baselines by, seen by its thread only */
static GHashTable *trial_starts;
static GThread *trial_thread;

void nde_checkpoint_overlay_baselines(GHashTable *starts) {
	g_mutex_lock(&cp_mutex);
	trial_starts = starts;
	trial_thread = starts ? g_thread_self() : NULL;
	g_mutex_unlock(&cp_mutex);
}

static const nde_start *trial_start_locked(gint item_id) {
	return trial_starts && trial_thread == g_thread_self() ?
			g_hash_table_lookup(trial_starts, GINT_TO_POINTER(item_id)) : NULL;
}

static nde_snap *output_locked(gint64 record_id) {
	struct nde_checkpoints *t = tables_locked();
	return t ? g_hash_table_lookup(t->outputs, &record_id) : NULL;
}

/* Takes the tables out of the loaded image; for tables_free() once unlocked. */
static struct nde_checkpoints *tables_steal_locked(void) {
	struct nde_checkpoints *t = tables_locked();
	if (t)
		com.uniq->nde_checkpoints = NULL;
	return t;
}

static void tables_free(struct nde_checkpoints *t) {
	if (!t)
		return;
	GHashTableIter it;
	gpointer v;
	g_hash_table_iter_init(&it, t->baselines);
	while (g_hash_table_iter_next(&it, NULL, &v))
		nde_snap_unref(v);
	g_hash_table_iter_init(&it, t->outputs);
	while (g_hash_table_iter_next(&it, NULL, &v))
		nde_snap_unref(v);
	g_hash_table_iter_init(&it, t->masks);
	while (g_hash_table_iter_next(&it, NULL, &v))
		nde_snap_unref(v);
	g_hash_table_destroy(t->baselines);
	g_hash_table_destroy(t->outputs);
	g_hash_table_destroy(t->masks);
	g_hash_table_destroy(t->warned);
	g_hash_table_destroy(t->lost_baselines);
	g_hash_table_destroy(t->lost_outputs);
	g_hash_table_destroy(t->headers);
	g_free(t);
}

/* @pix as the value of @item_id AS THINGS STAND: where the layer is right now
 * is where these pixels belong.  True of every caller here — a baseline is
 * seeded before the operation that will move the layer runs, and an output
 * checkpoint is stored after it, when the layer has already arrived.  The one
 * caller for which it is not true is provenance capture, which happens after
 * the hook but describes the state before it; that one snapshots the position
 * itself and passes the whole value to _ensure_at.
 *
 * A borrowing state (nde_state.h): the pixels stay the caller's. */
static nde_state state_here(const fits *pix, gint item_id) {
	nde_state st = { .pix = (fits *)pix };
	flis_layer_t *lay = (pix && item_id >= 0) ? flis_layer_get_by_id(item_id) : NULL;
	if (lay) {
		st.pos_x   = lay->position_x;
		st.pos_y   = lay->position_y;
		st.has_pos = TRUE;
	}
	return st;
}

/* ======================================================================= */
/* Baselines                                                               */
/* ======================================================================= */

static void baseline_failed(gint item_id) {
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	gboolean first = t && g_hash_table_add(t->warned, GINT_TO_POINTER(item_id));
	if (t)
		g_hash_table_add(t->lost_baselines, GINT_TO_POINTER(item_id));
	g_mutex_unlock(&cp_mutex);
	if (!first)
		return;
	flis_layer_t *lay = item_id >= 0 ? flis_layer_get_by_id(item_id) : NULL;
	if (lay && lay->layer_name)
		siril_log_warning(_("The starting state of layer '%s' could not be stored: "
		                    "its edit history will not be editable, and it cannot be saved with it.\n"),
		                  lay->layer_name);
	else
		siril_log_warning(_("The starting state of this image could not be stored: "
		                    "its edit history will not be editable, and it cannot be saved with it.\n"));
}

void nde_checkpoint_notice_reset(void) {
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t)
		g_hash_table_remove_all(t->warned);
	g_mutex_unlock(&cp_mutex);
}

void nde_checkpoint_baseline_ensure(const fits *pre, gint item_id) {
	nde_state st = state_here(pre, item_id);
	nde_checkpoint_baseline_ensure_at(&st, item_id);
}

enum { BASELINE_FAILED = -1, BASELINE_NOT_NEEDED, BASELINE_NEW };

/* Is the baseline of @item_id, which has no pixel step now, that of a step which was
 * undone or deleted, from before other things were undone or done? */
static gboolean baseline_is_outdated(const nde_state *pre, gint item_id) {
	g_mutex_lock(&cp_mutex);
	nde_snap *s = baseline_locked(item_id);
	if (s)
		nde_snap_ref(s);
	g_mutex_unlock(&cp_mutex);
	if (!s)
		return FALSE;
	gboolean outdated = nde_snap_keywords_differ(s, pre->pix);
	nde_state st = { .pix = pre->pix };
	if (!outdated && pre->has_pos && nde_snap_position(s, &st.pos_x, &st.pos_y)) {
		GPtrArray *log = nde_history_snapshot(NULL);
		nde_canvas_moves(log, item_id, 0, 0, &st);
		outdated = st.pos_x != pre->pos_x || st.pos_y != pre->pos_y;
		if (log)
			g_ptr_array_unref(log);
	}
	nde_snap_unref(s);
	return outdated;
}

/* @old: gets an outdated baseline that was replaced, for a baseline_withdraw().
 * NULL: an outdated one is not replaced, @pre may have less than the image had.
 * @anew: it is known to be outdated. */
static int baseline_store(const nde_state *pre, gint item_id, nde_snap **old, gboolean anew) {
	if (!pre || !pre->pix || !nde_history_is_kept())
		return BASELINE_NOT_NEEDED;
	/* Fast path: bail without any copy if a baseline already exists, or if
	 * there is no image (a sequence frame) and so nowhere to keep one. */
	g_mutex_lock(&cp_mutex);
	const gboolean have = baseline_locked(item_id) != NULL;
	const gboolean done = !com.uniq || (have && !old);
	g_mutex_unlock(&cp_mutex);
	if (done)
		return BASELINE_NOT_NEEDED;

	/* A baseline is the item's ORIGIN: only pixels with no history behind
	 * them qualify.  Without this, a first attempt that failed (full swap
	 * directory, short write) let the next operation store pixels that
	 * already contain the first one, the chain then reported replayable, and
	 * a replay applied that first record twice.  Likewise a loaded document
	 * whose file holds records but no baseline, and an item born of a merge,
	 * whose origin is the merge's inputs.  Every capture site calls this
	 * before appending its own record, so a genuine first operation passes;
	 * undone records are not live, so "undo all, then a new op" does too.
	 * Pixel history, not any record: a layer whose only records are
	 * compositing state still shows its original pixels.  No lock is held
	 * here, and the predicate takes only the history leaf. */
	if (nde_item_has_pixel_history(item_id) || (have && !anew && !baseline_is_outdated(pre, item_id)))
		return BASELINE_NOT_NEEDED;

	/* Prepare the (expensive) snapshot OUTSIDE the lock.  The undo entry of
	 * this operation usually has the pixels already; scripts have none. */
	nde_snap *s = com.script && !nde_script_is_origin() ? nde_snap_create_as(pre, NDE_SNAP_PIN)
	                         : nde_snap_create_shared(pre, NDE_SNAP_PIN);
	if (!s)
		return BASELINE_FAILED;
	nde_snap_set_keywords_known(s);
	nde_snap_set_tag(s, item_id, 0, TRUE);   /* baseline = POST(0) */

	/* Re-check under the lock: first writer keeps its snapshot — the
	 * baseline must reflect the pre-FIRST-op pixels. */
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	if (!t || (!have && baseline_locked(item_id))) {
		g_mutex_unlock(&cp_mutex);
		nde_snap_unref(s);
		return BASELINE_NOT_NEEDED;
	}
	if (have)
		*old = baseline_locked(item_id);
	g_hash_table_insert(t->baselines, GINT_TO_POINTER(item_id), s);
	g_hash_table_remove(t->lost_baselines, GINT_TO_POINTER(item_id));
	g_mutex_unlock(&cp_mutex);

	/* its place is that after all the canvas steps until now */
	if (have)
		nde_history_replace_placed(0, item_id, "");
	nde_retention_enforce();   /* outside the lock; reclaims cache only */
	return BASELINE_NEW;
}

void nde_checkpoint_baseline_ensure_at(const nde_state *pre, gint item_id) {
	if (baseline_store(pre, item_id, NULL, FALSE) == BASELINE_FAILED)
		baseline_failed(item_id);
}

struct new_baseline {
	gint      item_id;
	nde_snap *old;
};

/* A baseline of an item without a step; the one before, which a redo needs, is back */
static void baseline_withdraw(struct new_baseline *b) {
	nde_snap *s = NULL;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t && (s = baseline_locked(b->item_id))) {
		g_hash_table_steal(t->baselines, GINT_TO_POINTER(b->item_id));
		if (b->old)
			g_hash_table_insert(t->baselines, GINT_TO_POINTER(b->item_id), g_steal_pointer(&b->old));
	}
	g_mutex_unlock(&cp_mutex);
	nde_snap_unref(s);
}

static gboolean store_baseline(nde_stored *s, const nde_state *pre, gint item_id, gboolean anew) {
	struct new_baseline b = { .item_id = item_id };
	const int r = baseline_store(pre, item_id, &b.old, anew);
	if (r == BASELINE_NEW) {
		if (!s->baselines)
			s->baselines = g_array_new(FALSE, FALSE, sizeof b);
		g_array_append_val(s->baselines, b);
	}
	return r != BASELINE_FAILED;
}

gboolean nde_store_baseline_at(nde_stored *s, const nde_state *pre, gint item_id) {
	return store_baseline(s, pre, item_id, FALSE);
}

gboolean nde_store_baseline_anew(nde_stored *s, const fits *now, gint item_id) {
	nde_state st = state_here(now, item_id);
	return !nde_checkpoint_baseline_exists(item_id) || store_baseline(s, &st, item_id, TRUE);
}

gboolean nde_store_baseline(nde_stored *s, const fits *pre, gint item_id) {
	nde_state st = state_here(pre, item_id);
	return nde_store_baseline_at(s, &st, item_id);
}

gboolean nde_store_mask(nde_stored *s, const fits *mfit, gint item_id, gint64 record_id) {
	if (!s->masks)
		nde_mask_states_hold(TRUE);
	s->masks = TRUE;
	const nde_pin pin = { .item_id = item_id, .record_id = record_id,
		.state = nde_mask_state_store(mfit, item_id, record_id) };
	return !pin.state || nde_mask_state_exists(&pin);
}

gboolean nde_store_mask_of(nde_stored *s, const fits *fit, gint item_id) {
	if (!item_id || !fit || !fit->mask || !fit->mask->data || !fit->mask_active)
		return TRUE;
	fits *mfit = mask_to_fits((fits *)fit);
	if (!mfit)
		return FALSE;
	const gboolean r = nde_store_mask(s, mfit, item_id, nde_history_last_record_for_item(item_id));
	clearfits(mfit);
	free(mfit);
	return r;
}

gboolean nde_store_result(nde_stored *s, const fits *post) {
	const nde_state st = { .pix = (fits *)post };
	nde_snap_unref(s->result);
	s->result = NULL;
	if (!nde_history_is_kept())
		return TRUE;
	s->result = nde_script_is_origin() ? nde_snap_create_shared(&st, NDE_SNAP_PIN)
	                                   : nde_snap_create_as(&st, NDE_SNAP_PIN);
	return s->result != NULL;
}

gboolean nde_store_result_again(nde_stored *s, const nde_snap *snap, const fits *post) {
	if (!snap)
		return nde_store_result(s, post);
	s->result = nde_snap_dup(snap);
	return TRUE;
}

void nde_stored_done(nde_stored *s) {
	nde_snap_unref(s->result);
	if (s->masks) {
		nde_mask_states_hold(FALSE);
		nde_mask_states_collect();
	}
	for (guint i = 0; s->baselines && i < s->baselines->len; i++)
		nde_snap_unref(g_array_index(s->baselines, struct new_baseline, i).old);
	if (s->baselines)
		g_array_unref(s->baselines);
	*s = (nde_stored){ 0 };
}

void nde_stored_withdraw(nde_stored *s) {
	for (guint i = 0; s->baselines && i < s->baselines->len; i++)
		baseline_withdraw(&g_array_index(s->baselines, struct new_baseline, i));
	nde_stored_done(s);
}

/* Rebind every checkpoint tagged for @from_item to @to_item — the plain →
 * FLIS promote moves the whole flat-image history onto the new base layer.
 * Retagging takes the snapstore's own leaf lock, so gather the snaps under
 * cp_mutex and retag outside it (same discipline as everywhere else in this
 * file).  Promote runs synchronously on the main thread with no jobs
 * active, so the gathered pointers cannot be dropped concurrently. */
void nde_checkpoint_rebind_item(gint from_item, gint to_item) {
	GPtrArray *retag = g_ptr_array_new();
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t) {
		nde_snap *s = baseline_locked(from_item);
		if (s && !baseline_locked(to_item)) {
			g_hash_table_steal(t->baselines, GINT_TO_POINTER(from_item));
			g_hash_table_insert(t->baselines, GINT_TO_POINTER(to_item), s);
			g_ptr_array_add(retag, s);
		}
		if (g_hash_table_remove(t->lost_baselines, GINT_TO_POINTER(from_item)))
			g_hash_table_add(t->lost_baselines, GINT_TO_POINTER(to_item));
		GHashTableIter lost;
		gpointer item;
		g_hash_table_iter_init(&lost, t->lost_outputs);
		while (g_hash_table_iter_next(&lost, NULL, &item))
			if (item == GINT_TO_POINTER(from_item))
				g_hash_table_iter_replace(&lost, GINT_TO_POINTER(to_item));
		GHashTableIter it;
		gpointer k, v;
		g_hash_table_iter_init(&it, t->outputs);
		while (g_hash_table_iter_next(&it, &k, &v))
			g_ptr_array_add(retag, v);
		GPtrArray *moved = g_ptr_array_new();
		g_hash_table_iter_init(&it, t->masks);
		while (g_hash_table_iter_next(&it, &k, &v)) {
			struct mask_key *key = k;
			if (key->item_id != from_item)
				continue;
			g_ptr_array_add(retag, v);
			g_ptr_array_add(moved, key);
			g_ptr_array_add(moved, v);
			g_hash_table_iter_steal(&it);
		}
		for (guint i = 0; i < moved->len; i += 2) {
			struct mask_key *key = g_ptr_array_index(moved, i);
			key->item_id = to_item;
			g_hash_table_insert(t->masks, key, g_ptr_array_index(moved, i + 1));
		}
		g_ptr_array_unref(moved);
	}
	g_mutex_unlock(&cp_mutex);

	for (guint i = 0; i < retag->len; i++) {
		nde_snap *s = g_ptr_array_index(retag, i);
		gint item = 0;
		gint64 rid = 0;
		gboolean post = FALSE;
		if (nde_snap_tag_get(s, &item, &rid, &post) && item == from_item)
			nde_snap_set_tag(s, to_item, rid, post);
	}
	g_ptr_array_unref(retag);
}

/* The baseline and the outputs of @item_id, each with a reference */
static GPtrArray *snaps_of_item(gint item_id) {
	GPtrArray *snaps = g_ptr_array_new_with_free_func((GDestroyNotify)nde_snap_unref);
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t) {
		nde_snap *s = baseline_locked(item_id);
		if (s)
			g_ptr_array_add(snaps, nde_snap_ref(s));
		GHashTableIter it;
		gpointer v;
		gint item;
		g_hash_table_iter_init(&it, t->outputs);
		while (g_hash_table_iter_next(&it, NULL, &v))
			if (nde_snap_tag_get(v, &item, NULL, NULL) && item == item_id)
				g_ptr_array_add(snaps, nde_snap_ref(v));
	}
	g_mutex_unlock(&cp_mutex);
	return snaps;
}

void nde_checkpoint_shift_item(gint item_id, gint dx, gint dy) {
	GPtrArray *snaps = snaps_of_item(item_id);
	for (guint i = 0; i < snaps->len; i++)
		nde_snap_shift(g_ptr_array_index(snaps, i), dx, dy);
	g_ptr_array_unref(snaps);
	nde_snapstore_invalidate_from(item_id, 0);
}

void nde_checkpoint_shift_results(gint item_id, gint64 after_id, gint dx, gint dy) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gboolean after = FALSE, any = FALSE;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (after && rec->target_item_id == item_id) {
			g_mutex_lock(&cp_mutex);
			nde_snap *s = output_locked(rec->record_id);
			if (s)
				nde_snap_ref(s);
			g_mutex_unlock(&cp_mutex);
			if (s) {
				nde_snap_shift(s, dx, dy);
				any = TRUE;
			}
			nde_snap_unref(s);
		}
		after = after || rec->record_id == after_id;
	}
	if (log)
		g_ptr_array_unref(log);
	if (any)
		nde_snapstore_invalidate_from(item_id, 0);
}

void nde_checkpoint_place_item(gint item_id, gint pos_x, gint pos_y) {
	/* Outside cp_mutex, as the rebind above: the snapstore takes its own lock */
	GPtrArray *snaps = snaps_of_item(item_id);
	for (guint i = 0; i < snaps->len; i++)
		nde_snap_place_if_unplaced(g_ptr_array_index(snaps, i), pos_x, pos_y);
	g_ptr_array_unref(snaps);
}

void nde_checkpoint_baseline_replace(nde_snap *s, gint item_id) {
	nde_snap_set_tag(s, item_id, 0, TRUE);
	nde_snap *old = s;   /* dropped if there is no image to keep it */
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	if (t) {
		old = baseline_locked(item_id);
		g_hash_table_insert(t->baselines, GINT_TO_POINTER(item_id), s);
		g_hash_table_remove(t->lost_baselines, GINT_TO_POINTER(item_id));
	}
	g_mutex_unlock(&cp_mutex);
	nde_snap_unref(old);
}

void nde_checkpoint_baseline_adopt(const nde_state *src, gint item_id) {
	if (!src || !src->pix)
		return;
	nde_snap *s = nde_snap_create_as(src, NDE_SNAP_PIN);   /* outside the lock */
	if (!s) {
		baseline_failed(item_id);
		return;
	}
	nde_checkpoint_baseline_replace(s, item_id);   /* on-disk baseline is authoritative on load */
}

/* A copy of the pixels and of the header */
static nde_state *state_copy(const nde_state *src) {
	nde_state *out = nde_state_new(calloc(1, sizeof(fits)));
	if (!out)
		return NULL;
	if (copyfits(src->pix, out->pix, CP_ALLOC | CP_COPYA | CP_FORMAT, -1)) {
		nde_state_free(out);
		return NULL;
	}
	copy_fits_metadata(src->pix, out->pix);
	out->pos_x = src->pos_x;
	out->pos_y = src->pos_y;
	out->has_pos = src->has_pos;
	return out;
}

nde_state *nde_checkpoint_baseline_get(gint item_id) {
	g_mutex_lock(&cp_mutex);
	const nde_start *trial = trial_start_locked(item_id);
	nde_snap *s = trial ? trial->snap : baseline_locked(item_id);
	if (s)
		nde_snap_ref(s);   /* atomic — no snapstore lock */
	g_mutex_unlock(&cp_mutex);
	if (!s)
		return trial ? state_copy(trial->state) : NULL;
	nde_state *out = nde_snap_read(s);   /* I/O outside the lock */
	nde_snap_unref(s);
	return out;
}

/* Where the baseline says the layer was, WITHOUT reading its pixels back off
 * the swap file — the chain builder asks this of every geometry record, and it
 * wants the answer, not several megabytes.  A projection of the one stored
 * value, not a second thing to keep in step with it. */
gboolean nde_checkpoint_baseline_position(gint item_id, gint *pos_x, gint *pos_y) {
	g_mutex_lock(&cp_mutex);
	const nde_start *trial = trial_start_locked(item_id);
	nde_snap *s = trial ? trial->snap : baseline_locked(item_id);
	gboolean has = s ? nde_snap_position(s, pos_x, pos_y) : trial && trial->state->has_pos;
	if (has && !s) {
		if (pos_x)
			*pos_x = trial->state->pos_x;
		if (pos_y)
			*pos_y = trial->state->pos_y;
	}
	g_mutex_unlock(&cp_mutex);
	return has;
}

gboolean nde_checkpoint_baseline_has_position(gint item_id) {
	return nde_checkpoint_baseline_position(item_id, NULL, NULL);
}

gboolean nde_checkpoint_baseline_is_8bit(gint item_id) {
	g_mutex_lock(&cp_mutex);
	const gboolean is = nde_snap_is_8bit(baseline_locked(item_id));
	g_mutex_unlock(&cp_mutex);
	return is;
}

gboolean nde_checkpoint_baseline_exists(gint item_id) {
	g_mutex_lock(&cp_mutex);
	gboolean e = trial_start_locked(item_id) || baseline_locked(item_id);
	g_mutex_unlock(&cp_mutex);
	return e;
}

gboolean nde_checkpoint_baseline_lost(gint item_id) {
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	gboolean lost = t && g_hash_table_contains(t->lost_baselines, GINT_TO_POINTER(item_id));
	g_mutex_unlock(&cp_mutex);
	return lost;
}

/* ======================================================================= */
/* Output checkpoints (barriers)                                           */
/* ======================================================================= */

/* Take out the masks for which @wanted returns TRUE, for unref_all() */
static GPtrArray *masks_steal_locked(struct nde_checkpoints *t,
                                     gboolean (*wanted)(const struct mask_key *, gconstpointer),
                                     gconstpointer user) {
	GPtrArray *out = NULL;
	GHashTableIter it;
	gpointer k, v;
	g_hash_table_iter_init(&it, t->masks);
	while (g_hash_table_iter_next(&it, &k, &v)) {
		if (!wanted(k, user))
			continue;
		if (!out)
			out = g_ptr_array_new_with_free_func((GDestroyNotify)nde_snap_unref);
		g_ptr_array_add(out, v);
		g_hash_table_iter_steal(&it);
		g_free(k);
	}
	return out;
}

static void unref_all(GPtrArray *snaps) {
	if (snaps)
		g_ptr_array_unref(snaps);
}

static gboolean is_mask_of_record(const struct mask_key *key, gconstpointer record_id) {
	return key->record_id == *(const gint64 *)record_id;
}

static gboolean is_mask_of_item(const struct mask_key *key, gconstpointer item_id) {
	return key->item_id == *(const gint *)item_id;
}

static gboolean is_unused_mask(const struct mask_key *key, gconstpointer used) {
	return !g_hash_table_contains((GHashTable *)used, key);
}

/* Takes @s over */
static void output_insert_snap(nde_snap *s, gint64 record_id, gint item_id) {
	gint64 *key = g_new(gint64, 1);
	*key = record_id;
	nde_snap_set_tag(s, item_id, record_id, TRUE);
	nde_snap *old = NULL;
	gpointer old_key = NULL;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	if (t) {
		g_hash_table_steal_extended(t->outputs, &record_id, &old_key, (gpointer *)&old);
		g_hash_table_insert(t->outputs, key, s);
		g_hash_table_remove(t->lost_outputs, &record_id);
	} else {   /* no image to keep it */
		old_key = key;
		old = s;
	}
	g_mutex_unlock(&cp_mutex);
	g_free(old_key);
	nde_snap_unref(old);   /* NULL-safe */

	/* Protect what was just stored: over a budget this small, keeping the
	 * newest checkpoint beats storing it and dropping it again. */
	nde_retention_enforce();
}

/* @live: @src is what the document has now, not a state from a file */
static void output_insert(const nde_state *src, gint64 record_id, gint item_id, gboolean live) {
	if (!src || !src->pix || record_id <= 0)
		return;
	nde_snap *s = nde_snap_create_as(src, NDE_SNAP_PIN);   /* outside the lock */
	if (!s) {
		gint64 *key = g_new(gint64, 1);
		*key = record_id;
		g_mutex_lock(&cp_mutex);
		struct nde_checkpoints *t = tables_ensure_locked();
		if (t)
			g_hash_table_insert(t->lost_outputs, key, GINT_TO_POINTER(item_id));
		else
			g_free(key);
		g_mutex_unlock(&cp_mutex);
		return;
	}
	if (live)
		nde_snap_set_keywords_known(s);
	output_insert_snap(s, record_id, item_id);
}

void nde_checkpoint_output_store(const fits *post, gint64 record_id, gint item_id) {
	nde_state st = state_here(post, item_id);
	output_insert(&st, record_id, item_id, TRUE);
}

void nde_checkpoint_output_take(nde_snap *snap, gint64 record_id, gint item_id) {
	const flis_layer_t *lay = item_id >= 0 ? flis_layer_get_by_id(item_id) : NULL;
	nde_snap_set_keywords_known(snap);
	if (lay)
		nde_snap_place_if_unplaced(snap, lay->position_x, lay->position_y);
	output_insert_snap(snap, record_id, item_id);
}

void nde_checkpoint_output_replace(nde_snap *snap, gint64 record_id, gint item_id) {
	output_insert_snap(snap, record_id, item_id);
}

void nde_checkpoint_output_adopt(const nde_state *src, gint64 record_id, gint item_id) {
	output_insert(src, record_id, item_id, FALSE);
}

nde_state *nde_checkpoint_output_get(gint64 record_id) {
	g_mutex_lock(&cp_mutex);
	nde_snap *s = output_locked(record_id);
	if (!s)
		s = mask_of_record_locked(record_id);
	if (s)
		nde_snap_ref(s);
	g_mutex_unlock(&cp_mutex);
	if (!s)
		return NULL;
	nde_state *out = nde_snap_read(s);
	nde_snap_unref(s);
	return out;
}

fits *nde_checkpoint_start_header(gint item_id, gint64 record_id) {
	g_mutex_lock(&cp_mutex);
	nde_snap *s = record_id ? output_locked(record_id) : baseline_locked(item_id);
	if (s)
		nde_snap_ref(s);
	g_mutex_unlock(&cp_mutex);
	fits *header = s ? nde_snap_read_header(s) : NULL;
	nde_snap_unref(s);
	return header;
}

gboolean nde_checkpoint_output_exists(gint64 record_id) {
	g_mutex_lock(&cp_mutex);
	gboolean e = output_locked(record_id) != NULL;
	g_mutex_unlock(&cp_mutex);
	return e;
}

gboolean nde_checkpoint_output_lost(gint64 record_id) {
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	gboolean lost = t && g_hash_table_contains(t->lost_outputs, &record_id);
	g_mutex_unlock(&cp_mutex);
	return lost;
}

/* ---- pin coordinates (see the header) ----------------------------------- */

nde_state *nde_checkpoint_get_at(gint item_id, gint64 record_id) {
	if (record_id && !nde_checkpoint_output_exists(record_id))
		return NULL;       /* a stored mask is not at the old place */
	return record_id ? nde_checkpoint_output_get(record_id)
	                 : nde_checkpoint_baseline_get(item_id);
}

gboolean nde_checkpoint_exists_at(gint item_id, gint64 record_id) {
	return record_id ? nde_checkpoint_output_exists(record_id)
	                 : nde_checkpoint_baseline_exists(item_id);
}

void nde_checkpoint_result_drop(gint64 record_id) {
	nde_snap *old = NULL;
	gpointer old_key = NULL;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t) {
		g_hash_table_steal_extended(t->outputs, &record_id, &old_key, (gpointer *)&old);
		g_hash_table_remove(t->lost_outputs, &record_id);
	}
	g_mutex_unlock(&cp_mutex);
	g_free(old_key);
	nde_snap_unref(old);
}

void nde_checkpoint_output_drop(gint64 record_id) {
	nde_checkpoint_result_drop(record_id);
	GPtrArray *masks = NULL;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t && record_id)
		masks = masks_steal_locked(t, is_mask_of_record, &record_id);
	g_mutex_unlock(&cp_mutex);
	unref_all(masks);
}

/* ---- stored masks -------------------------------------------------------- */

guint64 nde_mask_state_of(const fits *mfit) {
	guint64 v[2] = { 0, 0 };
	if (!mfit || !fits_pixel_hash(mfit, &v[0]))
		return 0;
	v[1] = (guint64)(gint64)mfit->orig_bitpix;
	const guint64 h = siril_xxh64(v, sizeof v, 1);
	return h ? h : 1;
}

static gint holds;   /* see nde_mask_states_hold() */

static nde_snap *mask_locked(const struct mask_key *key) {
	struct nde_checkpoints *t = tables_locked();
	return t ? g_hash_table_lookup(t->masks, key) : NULL;
}

guint64 nde_mask_state_store(const fits *mfit, gint item_id, gint64 record_id) {
	struct mask_key key = { record_id, nde_mask_state_of(mfit), item_id };
	if (!key.state)
		return 0;
	g_mutex_lock(&cp_mutex);
	const gboolean have = mask_locked(&key) != NULL;
	g_mutex_unlock(&cp_mutex);
	if (have)
		return key.state;
	const nde_state st = { .pix = (fits *)mfit };
	nde_snap *s = nde_snap_create_as(&st, NDE_SNAP_PIN);   /* outside the lock */
	if (!s) {
		/* It is known, but not there: save_flis() refuses while a step names
		 * it.  An edit says itself that it cannot be done. */
		if (!g_atomic_int_get(&holds))
			siril_log_warning(_("The mask of a step of the history could not be stored: the step "
			                    "will not be editable, and the image cannot be saved with it.\n"));
		return key.state;
	}
	nde_snap_set_tag(s, item_id, record_id, TRUE);
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	if (t && !mask_locked(&key)) {
		g_hash_table_insert(t->masks, g_memdup2(&key, sizeof key), s);
		s = NULL;
	}
	g_mutex_unlock(&cp_mutex);
	nde_snap_unref(s);
	nde_retention_enforce();
	return key.state;
}

nde_state *nde_mask_state_get(const nde_pin *pin) {
	if (!pin || pin->unsure)
		return NULL;
	if (!pin->state)
		return nde_checkpoint_get_at(pin->item_id, pin->record_id);
	const struct mask_key key = { pin->record_id, pin->state, pin->item_id };
	g_mutex_lock(&cp_mutex);
	nde_snap *s = mask_locked(&key);
	if (s)
		nde_snap_ref(s);
	g_mutex_unlock(&cp_mutex);
	if (!s)
		return NULL;
	nde_state *out = nde_snap_read(s);
	nde_snap_unref(s);
	if (out && nde_mask_state_of(out->pix) != pin->state) {
		siril_log_debug("nde: a stored mask has another content than its checksum says\n");
		nde_state_free(out);
		return NULL;
	}
	return out;
}

gboolean nde_mask_state_exists(const nde_pin *pin) {
	if (!pin)
		return FALSE;
	if (!pin->state)
		return nde_checkpoint_exists_at(pin->item_id, pin->record_id);
	const struct mask_key key = { pin->record_id, pin->state, pin->item_id };
	g_mutex_lock(&cp_mutex);
	const gboolean e = mask_locked(&key) != NULL;
	g_mutex_unlock(&cp_mutex);
	return e;
}

void nde_mask_states_hold(gboolean hold) {
	g_atomic_int_add(&holds, hold ? 1 : -1);
}

void nde_mask_states_collect(void) {
	if (g_atomic_int_get(&holds))
		return;
	GPtrArray *pins = nde_history_mask_pins();
	GHashTable *used = g_hash_table_new_full(mask_key_hash, mask_key_equal, g_free, NULL);
	for (guint i = 0; i < pins->len; i++) {
		const nde_pin *pin = g_ptr_array_index(pins, i);
		const struct mask_key key = { pin->record_id, pin->state, pin->item_id };
		g_hash_table_add(used, g_memdup2(&key, sizeof key));
	}
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	GPtrArray *doomed = t ? masks_steal_locked(t, is_unused_mask, used) : NULL;
	g_mutex_unlock(&cp_mutex);
	unref_all(doomed);
	g_hash_table_destroy(used);
	g_ptr_array_unref(pins);
}

/* ======================================================================= */
/* Retention (driven by nde_retention.c)                                   */
/* ======================================================================= */

gint64 nde_checkpoint_bytes(void) {
	gint64 total = 0;
	g_mutex_lock(&cp_mutex);
	GHashTableIter it;
	gpointer k, v;
	struct nde_checkpoints *t = tables_locked();
	if (t) {
		g_hash_table_iter_init(&it, t->baselines);
		while (g_hash_table_iter_next(&it, &k, &v))
			total += nde_snap_size(v);
		g_hash_table_iter_init(&it, t->outputs);
		while (g_hash_table_iter_next(&it, &k, &v))
			total += nde_snap_size(v);
		g_hash_table_iter_init(&it, t->masks);
		while (g_hash_table_iter_next(&it, &k, &v))
			total += nde_snap_size(v);
	}
	g_mutex_unlock(&cp_mutex);
	return total;
}

/* ======================================================================= */
/* Drop / purge                                                            */
/* ======================================================================= */

fits *nde_checkpoint_header_copy(const fits *fit) {
	fits *header = calloc(1, sizeof(fits));
	if (!header || copyfits((fits *)fit, header, CP_FORMAT | CP_METADATA_HEAP, -1)) {
		PRINT_ALLOC_ERR;
		header_free(header);
		return NULL;
	}
	return header;
}

gboolean nde_checkpoint_header_store(const fits *fit, gint item_id) {
	fits *header = nde_checkpoint_header_copy(fit), *old = NULL;
	if (!header)
		return FALSE;
	gpointer key;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_ensure_locked();
	if (t) {
		g_hash_table_steal_extended(t->headers, GINT_TO_POINTER(item_id), &key, (gpointer *)&old);
		g_hash_table_insert(t->headers, GINT_TO_POINTER(item_id), header);
	} else {
		old = header;
	}
	g_mutex_unlock(&cp_mutex);
	header_free(old);
	return TRUE;
}

gboolean nde_checkpoint_header_get(gint item_id, fits **out) {
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	const fits *header = t ? g_hash_table_lookup(t->headers, GINT_TO_POINTER(item_id)) : NULL;
	*out = header ? nde_checkpoint_header_copy(header) : NULL;
	const gboolean ok = *out || !header;
	g_mutex_unlock(&cp_mutex);
	return ok;
}

static gboolean is_of_item(gpointer record_id, gpointer item, gpointer wanted) {
	(void)record_id;
	return item == wanted;
}

void nde_checkpoint_drop(gint item_id) {
	GPtrArray *doomed = g_ptr_array_new();
	GPtrArray *doomed_keys = g_ptr_array_new_with_free_func(g_free);
	GPtrArray *masks = NULL;
	fits *header = NULL;
	gpointer key;
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_locked();
	if (t) {
		g_hash_table_steal_extended(t->headers, GINT_TO_POINTER(item_id), &key, (gpointer *)&header);
		masks = masks_steal_locked(t, is_mask_of_item, &item_id);
		nde_snap *s = baseline_locked(item_id);
		if (s) {
			g_hash_table_steal(t->baselines, GINT_TO_POINTER(item_id));
			g_ptr_array_add(doomed, s);
		}
		g_hash_table_remove(t->lost_baselines, GINT_TO_POINTER(item_id));
		g_hash_table_foreach_remove(t->lost_outputs, is_of_item, GINT_TO_POINTER(item_id));
		/* Output checkpoints of the dying layer die with it.  The owning
		 * item is carried in the snapstore tag, set before insertion and
		 * immutable afterwards — safe to read here. */
		GHashTableIter it;
		gpointer k, v;
		g_hash_table_iter_init(&it, t->outputs);
		while (g_hash_table_iter_next(&it, &k, &v)) {
			nde_snap *s = v;
			gint tag_item;
			if (nde_snap_tag_get(s, &tag_item, NULL, NULL) && tag_item == item_id) {
				g_ptr_array_add(doomed, s);
				g_ptr_array_add(doomed_keys, k);
				g_hash_table_iter_steal(&it);
			}
		}
	}
	g_mutex_unlock(&cp_mutex);
	for (guint i = 0; i < doomed->len; i++)
		nde_snap_unref(g_ptr_array_index(doomed, i));
	g_ptr_array_unref(doomed);
	g_ptr_array_unref(doomed_keys);   /* frees the stolen gint64 keys */
	unref_all(masks);
	header_free(header);
}

void nde_checkpoint_purge(void) {
	/* A new document explains itself once; it must not stay silent because a
	 * previous one already hit the limit. */
	nde_retention_notice_reset();
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_steal_locked();
	g_mutex_unlock(&cp_mutex);
	tables_free(t);
}

void nde_checkpoint_attach_current(single *uniq) {
	g_mutex_lock(&cp_mutex);
	com.uniq = uniq;
	g_mutex_unlock(&cp_mutex);
}

single *nde_checkpoint_detach_current(void) {
	nde_script_document_changed();
	g_mutex_lock(&cp_mutex);
	struct nde_checkpoints *t = tables_steal_locked();
	single *uniq = com.uniq;
	com.uniq = NULL;
	g_mutex_unlock(&cp_mutex);
	tables_free(t);
	return uniq;
}

gint nde_checkpoint_active_item_id(void) {
	/* One answer to "which item does this capture belong to", shared with the
	 * record-capture sites: nde_capture_target_item() consults the borrowed
	 * item first, so a baseline seeded while an insertion has borrowed the
	 * display files against the item whose pixels are actually shown — where
	 * baseline_ensure's first-writer-wins makes it a no-op (a merge input
	 * always got its baseline at capture time) — instead of seeding the
	 * ACTIVE layer with another item's pixels.  Answering this with a second,
	 * borrowed-blind body was the defect class the 5262b1bd5 audit removed
	 * from the other capture sites. */
	return nde_capture_target_item();
}
