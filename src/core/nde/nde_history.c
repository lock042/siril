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
 * Nondestructive-editing operation log — see nde_history.h for the design
 * contract.
 */

#include "core/gui_iface.h"
#include "core/nde/nde_cat.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_script_consent.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"    /* nde_item_is_retained_input() */
#include "core/nde/nde_snapstore.h"
#include "core/op_descriptor.h"
#include "core/pixel_hash.h"
#include "core/processing_thread.h"   /* processing_is_reserved_for_replay() */
#include "core/proto.h"               /* stat_file() */
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/image_format_flis.h"

/* Leaf lock guarding the CURRENT document's log (com.uniq->nde_history and
 * the fields inside it).  Nothing else is ever acquired while this is held —
 * keep it that way. */
static GMutex nde_mutex;

/* Log generation: bumped under the mutex by every mutating entry point, and
 * conservatively — a failed edit bumps too, costing at most a spurious cache
 * miss.  Consumers (the joint-record factor cache, nde_joint.c) treat equal
 * generations as "the log has not changed since I computed this".  Never
 * reset: a new document keeps counting, so a cache entry can never collide
 * with a value from a previous document. */
static guint64 nde_generation = 1;

/* nde_history_overlay(): the history that one thread sees in place of the real one */
static GPtrArray *overlay;
static GThread *overlay_thread;

static GPtrArray *copy_records(const GPtrArray *records, guint n) {
	GPtrArray *out = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
	for (guint i = 0; i < n; i++)
		g_ptr_array_add(out, nde_record_copy(g_ptr_array_index(records, i)));
	return out;
}

/* ======================================================================= */
/* Record lifecycle                                                        */
/* ======================================================================= */

nde_record *nde_record_new(void) {
	nde_record *rec = g_new0(nde_record, 1);
	rec->target_item_id = -1;
	rec->cards_before = G_MAXUINT;
	return rec;
}

nde_pin *nde_pin_new(const char *role, gint item_id, gint64 record_id) {
	nde_pin *pin = g_new0(nde_pin, 1);
	pin->role = g_strdup(role);
	pin->item_id = item_id;
	pin->record_id = record_id;
	return pin;
}

void nde_pin_free(nde_pin *pin) {
	if (!pin)
		return;
	g_free(pin->role);
	g_free(pin);
}

static GPtrArray *pins_new(void) {
	return g_ptr_array_new_with_free_func((GDestroyNotify)nde_pin_free);
}

void nde_record_add_input(nde_record *rec, const char *role,
                          gint item_id, gint64 record_id) {
	g_return_if_fail(rec != NULL && role != NULL);
	if (!rec->inputs)
		rec->inputs = pins_new();
	for (guint i = 0; i < rec->inputs->len; i++) {
		nde_pin *p = g_ptr_array_index(rec->inputs, i);
		if (!g_strcmp0(p->role, role)) {
			p->item_id = item_id;
			p->record_id = record_id;
			return;
		}
	}
	g_ptr_array_add(rec->inputs, nde_pin_new(role, item_id, record_id));
}

const nde_pin *nde_record_input(const nde_record *rec, const char *role) {
	if (!rec || !rec->inputs || !role)
		return NULL;
	for (guint i = 0; i < rec->inputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(rec->inputs, i);
		if (!g_strcmp0(p->role, role))
			return p;
	}
	return NULL;
}

const nde_pin *nde_record_input_by_item(const nde_record *rec, gint item_id) {
	if (!rec || !rec->inputs)
		return NULL;
	for (guint i = 0; i < rec->inputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(rec->inputs, i);
		if (p->item_id == item_id)
			return p;
	}
	return NULL;
}

void nde_record_add_output(nde_record *rec, const char *role, gint item_id) {
	g_return_if_fail(rec != NULL && role != NULL);
	if (!rec->outputs) {
		rec->outputs = pins_new();
		/* Output 0 is the target, always (nde_history.h).  Seeding it here
		 * rather than asking callers to list it first means a caller can name
		 * its outputs in whatever order reads best at the call site and still
		 * cannot break the invariant every older reader depends on. */
		if (item_id != rec->target_item_id)
			g_ptr_array_add(rec->outputs, nde_pin_new(NDE_OUT_ROLE_PRIMARY,
			                                          rec->target_item_id, 0));
	}
	for (guint i = 0; i < rec->outputs->len; i++) {
		nde_pin *p = g_ptr_array_index(rec->outputs, i);
		if (p->item_id == item_id) {
			/* At most one output per item: this is the seeded primary being
			 * given the name its producer actually calls it by. */
			g_free(p->role);
			p->role = g_strdup(role);
			return;
		}
	}
	g_ptr_array_add(rec->outputs, nde_pin_new(role, item_id, 0));
}

gboolean nde_record_writes_item(const nde_record *rec, gint item_id) {
	if (!rec)
		return FALSE;
	if (!rec->outputs || !rec->outputs->len)
		return rec->target_item_id == item_id;
	for (guint i = 0; i < rec->outputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(rec->outputs, i);
		if (p->item_id == item_id)
			return TRUE;
	}
	return FALSE;
}

guint nde_record_output_count(const nde_record *rec) {
	if (!rec)
		return 0;
	return (rec->outputs && rec->outputs->len) ? rec->outputs->len : 1;
}

const nde_pin *nde_record_output(const nde_record *rec, guint i) {
	if (!rec || !rec->outputs || i >= rec->outputs->len)
		return NULL;
	return g_ptr_array_index(rec->outputs, i);
}

nde_record *nde_record_copy(const nde_record *rec) {
	if (!rec)
		return NULL;
	nde_record *copy = g_new0(nde_record, 1);
	*copy = *rec;
	copy->op_id     = g_strdup(rec->op_id);
	copy->params    = g_strdup(rec->params);
	copy->summary   = g_strdup(rec->summary);
	copy->cards     = g_strdup(rec->cards);
	copy->timestamp = g_strdup(rec->timestamp);
	copy->impl      = g_strdup(rec->impl);
	copy->mask_ref  = g_strdup(rec->mask_ref);
	copy->inputs    = NULL;
	copy->outputs   = NULL;
	for (guint i = 0; rec->inputs && i < rec->inputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(rec->inputs, i);
		nde_record_add_input(copy, p->role, p->item_id, p->record_id);
		nde_pin *q = (nde_pin *)nde_record_input(copy, p->role);
		q->state = p->state;
		q->origin = p->origin;
		q->unsure = p->unsure;
	}
	for (guint i = 0; rec->outputs && i < rec->outputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(rec->outputs, i);
		nde_record_add_output(copy, p->role, p->item_id);
	}
	return copy;
}

gboolean nde_pin_is_mask(const nde_pin *pin) {
	return pin && pin->role && g_str_has_prefix(pin->role, "mask");
}

gboolean nde_pin_is_kept_mask(const nde_pin *pin) {
	return pin && pin->role && g_str_has_prefix(pin->role, NDE_ROLE_KEPT_MASK);
}

void nde_record_drop_mask(nde_record *rec) {
	for (guint i = rec->inputs ? rec->inputs->len : 0; i > 0; i--)
		if (nde_pin_is_mask(g_ptr_array_index(rec->inputs, i - 1)))
			g_ptr_array_remove_index(rec->inputs, i - 1);
	rec->mask_active = FALSE;
}

void nde_record_drop_input(nde_record *rec, const char *role) {
	for (guint i = rec->inputs ? rec->inputs->len : 0; i > 0; i--)
		if (!g_strcmp0(((nde_pin *)g_ptr_array_index(rec->inputs, i - 1))->role, role))
			g_ptr_array_remove_index(rec->inputs, i - 1);
}

void nde_record_copy_mask_pins(const nde_record *from, nde_record *to) {
	if (to->mask_active && !from->mask_active)
		nde_record_drop_mask(to);
	for (guint i = 0; from->inputs && i < from->inputs->len; i++) {
		const nde_pin *p = g_ptr_array_index(from->inputs, i);
		nde_pin *q = nde_pin_is_mask(p) ? (nde_pin *)nde_record_input_by_item(to, p->item_id) : NULL;
		if (!q || !nde_pin_is_mask(q))
			continue;
		q->record_id = p->record_id;
		q->state = p->state;
		q->origin = p->origin;
		q->unsure = p->unsure;
	}
}

void nde_record_free(nde_record *rec) {
	if (!rec)
		return;
	g_free(rec->op_id);
	g_free(rec->params);
	g_free(rec->summary);
	g_free(rec->cards);
	g_free(rec->timestamp);
	g_free(rec->impl);
	g_free(rec->mask_ref);
	if (rec->inputs)
		g_ptr_array_unref(rec->inputs);
	if (rec->outputs)
		g_ptr_array_unref(rec->outputs);
	g_free(rec);
}

/* ---- pin list codec ---------------------------------------------------- */

gchar *nde_pins_serialize(GPtrArray *pins) {
	if (!pins || !pins->len)
		return NULL;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "n", pins->len);
	for (guint i = 0; i < pins->len; i++) {
		const nde_pin *p = g_ptr_array_index(pins, i);
		gchar key[32];
		g_snprintf(key, sizeof(key), "role%u", i);
		nde_kv_add_str(kv, key, p->role ? p->role : "");
		g_snprintf(key, sizeof(key), "item%u", i);
		nde_kv_add_int(kv, key, p->item_id);
		g_snprintf(key, sizeof(key), "rec%u", i);
		nde_kv_add_int(kv, key, p->record_id);
		if (p->state) {
			gchar val[17];
			g_snprintf(key, sizeof(key), "state%u", i);
			g_snprintf(val, sizeof(val), "%016" G_GINT64_MODIFIER "x", p->state);
			nde_kv_add_str(kv, key, val);
		}
		if (p->origin) {
			g_snprintf(key, sizeof(key), "origin%u", i);
			nde_kv_add_int(kv, key, p->origin);
		}
		if (p->unsure) {
			g_snprintf(key, sizeof(key), "unsure%u", i);
			nde_kv_add_bool(kv, key, TRUE);
		}
	}
	return nde_kv_end(kv);
}

GPtrArray *nde_pins_parse(const char *blob) {
	if (!blob || !*blob)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 n = 0;
	GPtrArray *out = NULL;
	if (nde_kv_get_int(kv, "n", &n) && n > 0) {
		for (gint64 i = 0; i < n; i++) {
			gchar key[32];
			g_snprintf(key, sizeof(key), "role%" G_GINT64_FORMAT, i);
			const char *role = nde_kv_get_str(kv, key);
			g_snprintf(key, sizeof(key), "item%" G_GINT64_FORMAT, i);
			gint64 item = 0;
			gboolean have_item = nde_kv_get_int(kv, key, &item);
			g_snprintf(key, sizeof(key), "rec%" G_GINT64_FORMAT, i);
			gint64 src = 0;
			nde_kv_get_int(kv, key, &src);   /* absent = baseline */
			/* Skip an incomplete pin rather than inventing one: a pin that
			 * names no role or no source item points nowhere. */
			if (!role || !*role || !have_item)
				continue;
			if (!out)
				out = pins_new();
			nde_pin *pin = nde_pin_new(role, (gint)item, src);
			g_snprintf(key, sizeof(key), "state%" G_GINT64_FORMAT, i);
			const char *state = nde_kv_get_str(kv, key);
			if (state)
				pin->state = g_ascii_strtoull(state, NULL, 16);
			g_snprintf(key, sizeof(key), "origin%" G_GINT64_FORMAT, i);
			gint64 origin = 0;
			if (nde_kv_get_int(kv, key, &origin) &&
			    (origin == NDE_MASK_DERIVED || origin == NDE_MASK_GIVEN))
				pin->origin = (gint)origin;
			g_snprintf(key, sizeof(key), "unsure%" G_GINT64_FORMAT, i);
			nde_kv_get_bool(kv, key, &pin->unsure);
			g_ptr_array_add(out, pin);
		}
	}
	g_hash_table_unref(kv);
	return out;
}

gchar *nde_pins_to_string(GPtrArray *pins) {
	if (!pins || !pins->len)
		return NULL;
	GString *s = g_string_new(NULL);
	for (guint i = 0; i < pins->len; i++) {
		const nde_pin *p = g_ptr_array_index(pins, i);
		if (i)
			g_string_append(s, ", ");
		if (p->record_id)
			g_string_append_printf(s, "%s@%d:%" G_GINT64_FORMAT,
			                       p->role ? p->role : "?", p->item_id,
			                       p->record_id);
		else
			g_string_append_printf(s, "%s@%d:baseline",
			                       p->role ? p->role : "?", p->item_id);
	}
	return g_string_free(s, FALSE);
}

/* ======================================================================= */
/* Canonical log                                                           */
/* ======================================================================= */

static nde_history *nde_history_new(void) {
	nde_history *h = g_new0(nde_history, 1);
	h->records = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
	h->next_record_id = 1;
	h->ins_ids = g_array_new(FALSE, FALSE, sizeof(gint64));
	h->ins_stash = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
	return h;
}

void nde_history_free(nde_history *h) {
	if (!h)
		return;
	g_ptr_array_unref(h->records);
	if (h->ins_ids)
		g_array_unref(h->ins_ids);
	if (h->ins_stash)
		g_ptr_array_unref(h->ins_stash);
	g_free(h);
}

/* Drop records beyond live_count.  Mutex held by caller.  The ids of the
 * dropped records are collected into @dropped (when non-NULL) so the caller
 * can release their output checkpoints AFTER unlocking — nde_checkpoint's
 * lock is a separate leaf and must never nest inside this one. */
static void truncate_dead_locked(nde_history *h, GArray *dropped) {
	while (h->records->len > h->live_count) {
		if (dropped) {
			nde_record *rec = g_ptr_array_index(h->records, h->records->len - 1);
			g_array_append_val(dropped, rec->record_id);
		}
		g_ptr_array_remove_index(h->records, h->records->len - 1);
	}
}

/* Release the output checkpoints AND cache-pool entries of dropped
 * records; consumes @ids. */
static void drop_output_checkpoints(GArray *ids) {
	if (!ids)
		return;
	for (guint i = 0; i < ids->len; i++) {
		gint64 id = g_array_index(ids, gint64, i);
		nde_checkpoint_result_drop(id);
		nde_snapstore_evict_record(id);
	}
	if (ids->len)
		nde_mask_states_collect();
	g_array_unref(ids);
}

static gint find_index_locked(nde_history *h, gint64 record_id);

/* Does @rec belong in the armed insertion point's item chain?  Anything that
 * nde_chain_build() would call a member of ins_item's chain qualifies, because
 * membership is exactly "this record's pixels are part of that lineage":
 * LAYER-scope records targeting the item, plus — on a plain image, where the
 * image IS the layer — CANVAS-scope geometry.  Mutex held. */
static gboolean insert_qualifies_locked(const nde_history *h, const nde_record *rec) {
	if (rec->scope == NDE_SCOPE_LAYER)
		return rec->target_item_id == h->ins_item;
	if (rec->scope == NDE_SCOPE_CANVAS)
		return h->ins_item < 0;   /* plain image */
	return FALSE;
}

/* Records the insertion cannot survive.  The end path restores the true
 * pixels before replaying forward, which silently undoes any pixel change the
 * insertion did not account for — so a record that changed the target's
 * pixels WITHOUT qualifying for insertion leaves the log describing something
 * the image no longer shows.  Callers refuse these operations up front
 * (nde_edit_at_refuses_op); this flag is the backstop for a path that does
 * not, and it makes the insertion abandon rather than lie.  Mutex held. */
static gboolean insert_disturbs(const nde_history *h, const nde_record *rec) {
	const nde_op_class *cls = nde_op_class_for(rec->op_id);
	return (rec->scope == NDE_SCOPE_CANVAS && h->ins_item >= 0) ||
	       (cls->traits & NDE_OPT_INSERT_DISTURBS) ||
	       /* Removing the insertion's own item deletes the image the armed
	        * insertion describes — the end path would have nothing to restore
	        * into.  The GUI refuses it up front (op_hook); this is the
	        * backstop.  Other structural ops (add / duplicate / reorder, and
	        * removing an UNRELATED layer) stay harmless appends, as the
	        * qualification tests document. */
	       ((cls->traits & NDE_OPT_DELETES_ITEM) &&
	        rec->target_item_id == h->ins_item);
}

gint64 nde_history_append(nde_record *rec) {
	g_return_val_if_fail(rec != NULL, 0);
	/* A joint record's participants are its outputs; turn them into edges here,
	 * so that the three capture sites that build one say it once, in the params
	 * they were already writing, and nothing downstream re-reads that blob. */
	nde_joint_sync_outputs(rec);
	if (!com.uniq) {
		/* No single image (sequence frame or nothing loaded): provenance
		 * has no document to attach to. */
		nde_record_free(rec);
		return 0;
	}
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	if (!com.uniq->nde_history)
		com.uniq->nde_history = nde_history_new();
	nde_history *h = com.uniq->nde_history;
	gint insert_at = -1;
	if (h->ins_before) {
		if (insert_qualifies_locked(h, rec)) {
			insert_at = find_index_locked(h, h->ins_before);
			if (insert_at < 0)
				/* The anchor vanished under us (unreachable: history edits
				 * are refused while the point is armed).  Fall back to an
				 * ordinary append and let the pixel side abandon. */
				h->ins_disturbed = TRUE;
		} else if (insert_disturbs(h, rec)) {
			h->ins_disturbed = TRUE;
		}
	}
	rec->record_id = h->next_record_id++;
	gint64 id = rec->record_id;
	if (insert_at >= 0) {
		truncate_dead_locked(h, dropped);
		/* A new step supersedes anything undone at this point, exactly as an
		 * ordinary append discards the dead tail. */
		for (guint i = 0; i < h->ins_stash->len; i++) {
			nde_record *dead = g_ptr_array_index(h->ins_stash, i);
			g_array_append_val(dropped, dead->record_id);
		}
		g_ptr_array_set_size(h->ins_stash, 0);
		g_ptr_array_insert(h->records, insert_at, rec);
		h->live_count++;
		g_array_append_val(h->ins_ids, id);
	} else {
		truncate_dead_locked(h, dropped);
		g_ptr_array_add(h->records, rec);
		h->live_count = h->records->len;
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	/* a new change: what was undone before it cannot be done again */
	undo_drop_redo();
	return id;
}

/* Index of the record with @record_id, or -1.  Mutex held by caller. */
static gint find_index_locked(nde_history *h, gint64 record_id) {
	for (guint i = 0; i < h->records->len; i++) {
		nde_record *rec = g_ptr_array_index(h->records, i);
		if (rec->record_id == record_id)
			return (gint)i;
	}
	return -1;
}

/* Undo/redo while an insertion point is armed.  live_count still counts the
 * WHOLE log, so the ordinary "move live_count back to idx" rule would declare
 * every record after the insertion dead — the lineage after the anchor is not
 * being undone, one inserted step is.  Instead the inserted record is lifted
 * out of the log and stashed, and redo puts it back at the anchor.  Undo is
 * LIFO, so the stash is a stack and only the last inserted id can be undone.
 * Returns TRUE when the event was handled here.  Mutex held. */
static gboolean insert_on_undo_locked(nde_history *h, gint64 record_id) {
	if (!h->ins_before)
		return FALSE;
	guint n = h->ins_ids->len;
	if (n && g_array_index(h->ins_ids, gint64, n - 1) == record_id) {
		gint idx = find_index_locked(h, record_id);
		if (idx >= 0) {
			g_ptr_array_add(h->ins_stash, g_ptr_array_steal_index(h->records, idx));
			h->live_count--;
			g_array_set_size(h->ins_ids, n - 1);
		}
		return TRUE;
	}
	/* Not one of ours (or not the newest): the pre-anchor state was swapped
	 * in wholesale and undo was flushed when the point was armed, so nothing
	 * else on the stack describes this log.  Ignore rather than corrupt
	 * live_count. */
	siril_log_debug("nde: undo of record %" G_GINT64_FORMAT " ignored while inserting\n",
	                record_id);
	return TRUE;
}

static gboolean insert_on_redo_locked(nde_history *h, gint64 record_id) {
	if (!h->ins_before)
		return FALSE;
	guint n = h->ins_stash->len;
	nde_record *top = n ? g_ptr_array_index(h->ins_stash, n - 1) : NULL;
	if (top && top->record_id == record_id) {
		gint at = find_index_locked(h, h->ins_before);
		if (at >= 0) {
			g_ptr_array_insert(h->records, at, g_ptr_array_steal_index(h->ins_stash, n - 1));
			h->live_count++;
			g_array_append_val(h->ins_ids, record_id);
		}
		return TRUE;
	}
	siril_log_debug("nde: redo of record %" G_GINT64_FORMAT " ignored while inserting\n",
	                record_id);
	return TRUE;
}

void nde_history_on_undo(gint64 record_id) {
	if (!record_id || !com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	if (h && !insert_on_undo_locked(h, record_id)) {
		gint idx = find_index_locked(h, record_id);
		if (idx < 0)
			siril_log_debug("nde: undo of unknown record %" G_GINT64_FORMAT "\n", record_id);
		else if (h->live_count > (guint)idx)
			h->live_count = (guint)idx;
	}
	g_mutex_unlock(&nde_mutex);
	nde_history_notify_panel();
}

/* Rebind every record targeting @from_item to @to_item.  Used by the plain
 * image → FLIS promote: the whole flat-image history (target -1) now
 * describes the new single base layer, so the chain stays one editable
 * lineage across the promote instead of splitting at the save point. */
void nde_history_rebind_item(gint from_item, gint to_item) {
	if (!com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	if (h) {
		for (guint i = 0; i < h->records->len; i++) {
			nde_record *rec = g_ptr_array_index(h->records, i);
			/* The steps that read the item (a mask built from the image)
			 * have to find it under its new id as well. */
			for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
				nde_pin *pin = g_ptr_array_index(rec->inputs, k);
				if (pin->item_id == from_item)
					pin->item_id = to_item;
			}
			for (guint k = 0; rec->outputs && k < rec->outputs->len; k++) {
				nde_pin *pin = g_ptr_array_index(rec->outputs, k);
				if (pin->item_id == from_item)
					pin->item_id = to_item;
			}
			if (rec->target_item_id != from_item)
				continue;
			rec->target_item_id = to_item;
			/* Geometry on a plain image is scope CANVAS, but there the
			 * image IS the canvas: the step changed pixels and moved
			 * nothing.  Left as CANVAS on the layer the image has just
			 * become, it would read as a move of that layer — one with no
			 * starting position, which froze every step of the promoted
			 * history, and which a replay would have applied to the
			 * layer's offset.  As a layer's step it is a pixel step. */
			if (from_item == NDE_ITEM_IMAGE && rec->scope == NDE_SCOPE_CANVAS)
				rec->scope = NDE_SCOPE_LAYER;
		}
	}
	g_mutex_unlock(&nde_mutex);
	nde_history_notify_panel();
}

void nde_history_on_redo(gint64 record_id) {
	if (!record_id || !com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	if (h && !insert_on_redo_locked(h, record_id)) {
		gint idx = find_index_locked(h, record_id);
		if (idx < 0)
			siril_log_debug("nde: redo of unknown record %" G_GINT64_FORMAT "\n", record_id);
		else if (h->live_count < (guint)idx + 1)
			h->live_count = (guint)idx + 1;
	}
	g_mutex_unlock(&nde_mutex);
	nde_history_notify_panel();
}

gint64 nde_history_next_id(void) {
	gint64 id = 1;
	g_mutex_lock(&nde_mutex);
	if (com.uniq && com.uniq->nde_history)
		id = com.uniq->nde_history->next_record_id;
	g_mutex_unlock(&nde_mutex);
	return id;
}

static gboolean is_inserted(const nde_history *h, gint64 record_id) {
	for (guint i = 0; h->ins_ids && i < h->ins_ids->len; i++)
		if (g_array_index(h->ins_ids, gint64, i) == record_id)
			return TRUE;
	return FALSE;
}

/* The records that go get the number @number; returns how many there are */
static guint take_back(nde_history *h, gint64 first, gint64 last, gint64 next_id,
                       nde_record_pred reverted, gpointer data, guint number) {
	gint from = first ? find_index_locked(h, first) : -1;
	gint to = last ? find_index_locked(h, last) : from;
	GPtrArray *taken = g_ptr_array_new();
	for (guint i = 0, at = 0; at < h->live_count; at++) {
		nde_record *rec = g_ptr_array_index(h->records, i);
		const gboolean own = from >= 0 && (gint)at >= from && (gint)at <= to;
		if (!own && !(rec->record_id >= next_id && !is_inserted(h, rec->record_id) && reverted(rec, data))) {
			i++;
			continue;
		}
		rec->taken = number;
		rec->taken_from = at;
		g_ptr_array_add(taken, g_ptr_array_steal_index(h->records, i));
	}
	const guint n = taken->len;
	h->live_count -= n;
	for (guint i = 0; i < n; i++)
		g_ptr_array_insert(h->records, h->live_count + i, g_ptr_array_index(taken, i));
	g_ptr_array_unref(taken);
	return n;
}

static void put_back(nde_history *h, guint taken) {
	for (guint i = h->live_count; i < h->records->len; i++) {
		nde_record *rec = g_ptr_array_index(h->records, i);
		if (rec->taken != taken)
			continue;
		rec->taken = 0;
		g_ptr_array_steal_index(h->records, i);
		g_ptr_array_insert(h->records, MIN(rec->taken_from, h->live_count), rec);
		h->live_count++;
	}
}

/* A copy to try something on, NULL if there is nothing or while steps are being
 * inserted; ends with copy_live() */
static nde_history *copy_to_try(void) {
	nde_history *copy = NULL;
	g_mutex_lock(&nde_mutex);
	const nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	if (h && !h->ins_before) {
		copy = g_new0(nde_history, 1);
		copy->records = copy_records(h->records, h->records->len);
		copy->live_count = h->live_count;
	}
	g_mutex_unlock(&nde_mutex);
	return copy;
}

static GPtrArray *copy_live(nde_history *copy) {
	GPtrArray *live = g_ptr_array_ref(copy->records);
	g_ptr_array_set_size(live, copy->live_count);
	nde_history_free(copy);
	return live;
}

GPtrArray *nde_history_as_taken_back(gint64 first, gint64 last, gint64 next_id,
                                     nde_record_pred reverted, gpointer data) {
	nde_history *copy = copy_to_try();
	if (!copy)
		return NULL;
	take_back(copy, first, last, next_id, reverted, data, 0);
	return copy_live(copy);
}

GPtrArray *nde_history_as_put_back(guint taken) {
	nde_history *copy = copy_to_try();
	if (!copy)
		return NULL;
	if (taken)
		put_back(copy, taken);
	return copy_live(copy);
}

gboolean nde_history_has_links(void) {
	gboolean found = FALSE;
	g_mutex_lock(&nde_mutex);
	const nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	for (guint i = 0; h && i < h->live_count && !found; i++)
		found = nde_duplicate_source(g_ptr_array_index(h->records, i)) != NULL;
	g_mutex_unlock(&nde_mutex);
	return found;
}

void nde_history_drop_inputs(gint64 record_id, const char *role) {
	if (!com.uniq)
		return;
	GPtrArray *old = NULL;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	const gint idx = h ? find_index_locked(h, record_id) : -1;
	if (idx >= 0) {
		nde_generation++;
		nde_record *rec = g_ptr_array_index(h->records, idx);
		if (role)
			nde_record_drop_input(rec, role);
		else
			old = g_steal_pointer(&rec->inputs);
	}
	g_mutex_unlock(&nde_mutex);
	if (old)
		g_ptr_array_unref(old);
	nde_history_notify_panel();
}

guint nde_history_take_back(gint64 first, gint64 last, gint64 next_id,
                            nde_record_pred reverted, gpointer data) {
	static guint last_taken;
	if (!com.uniq)
		return 0;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	guint n = 0;
	if (h && h->ins_before) {
		/* an inserted step waits for its redo elsewhere, another one, of a mask,
		 * the canvas or another layer, at the end as usual; the inserted steps stay */
		if (is_inserted(h, first))
			insert_on_undo_locked(h, first);
		else
			n = take_back(h, first, last, next_id, reverted, data, ++last_taken);
	} else if (h) {
		last_taken++;
		n = take_back(h, first, last, next_id, reverted, data, last_taken);
	}
	const guint number = n ? last_taken : 0;
	g_mutex_unlock(&nde_mutex);
	nde_history_notify_panel();
	return number;
}

void nde_history_put_back(guint taken) {
	if (!com.uniq || !taken)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	if (h)
		put_back(h, taken);
	g_mutex_unlock(&nde_mutex);
	nde_history_notify_panel();
}

GPtrArray *nde_history_snapshot(gint64 *next_id_out) {
	if (next_id_out)
		*next_id_out = 1;
	if (!com.uniq)
		return NULL;
	GPtrArray *out = NULL;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	if (overlay && overlay_thread == g_thread_self())
		out = overlay->len ? copy_records(overlay, overlay->len) : NULL;
	else if (h && h->live_count > 0)
		out = copy_records(h->records, h->live_count);
	if (h && next_id_out)
		*next_id_out = h->next_record_id;
	g_mutex_unlock(&nde_mutex);
	return out;
}

gboolean nde_history_has(nde_record_pred pred, gpointer data) {
	gboolean found = FALSE;
	g_mutex_lock(&nde_mutex);
	const nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	const gboolean overlaid = com.uniq && overlay && overlay_thread == g_thread_self();
	const GPtrArray *records = overlaid ? overlay : h ? h->records : NULL;
	const guint n = overlaid ? overlay->len : h ? h->live_count : 0;
	for (guint i = 0; i < n && !found; i++)
		found = pred(g_ptr_array_index(records, i), data);
	g_mutex_unlock(&nde_mutex);
	return found;
}

void nde_history_overlay(GPtrArray *log) {
	g_mutex_lock(&nde_mutex);
	/* what was calculated for one is not valid for the other */
	nde_generation++;
	overlay = log;
	overlay_thread = log ? g_thread_self() : NULL;
	g_mutex_unlock(&nde_mutex);
}

gboolean nde_history_is_overlaid(void) {
	g_mutex_lock(&nde_mutex);
	const gboolean r = overlay && overlay_thread == g_thread_self();
	g_mutex_unlock(&nde_mutex);
	return r;
}

void nde_history_set_mask_pins(const GPtrArray *records) {
	if (!com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	for (guint i = 0; com.uniq->nde_history && records && i < records->len; i++) {
		const nde_record *from = g_ptr_array_index(records, i);
		const gint idx = find_index_locked(com.uniq->nde_history, from->record_id);
		if (idx < 0)
			continue;
		nde_record_copy_mask_pins(from, g_ptr_array_index(com.uniq->nde_history->records, idx));
	}
	g_mutex_unlock(&nde_mutex);
}

GPtrArray *nde_history_snapshot_all(guint *live_count_out) {
	if (live_count_out)
		*live_count_out = 0;
	if (!com.uniq)
		return NULL;
	/* with what a script that is still open has done */
	nde_script_step_close_to_show();
	GPtrArray *out = NULL;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	if (h && h->records->len > 0) {
		out = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
		for (guint i = 0; i < h->records->len; i++)
			g_ptr_array_add(out, nde_record_copy(g_ptr_array_index(h->records, i)));
		if (live_count_out)
			*live_count_out = h->live_count;
	}
	g_mutex_unlock(&nde_mutex);
	return out;
}

/* @record_id: -1 for any state of it */
static gboolean is_pinned(gint item_id, gint64 record_id) {
	if (!com.uniq)
		return FALSE;
	gboolean pinned = FALSE;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	/* Whole log again: an undone consumer still counts — redo revives it. */
	for (guint i = 0; !pinned && h && i < h->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(h->records, i);
		for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
			const nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (pin->item_id == item_id && (record_id < 0 || pin->record_id == record_id)) {
				pinned = TRUE;
				break;
			}
		}
	}
	g_mutex_unlock(&nde_mutex);
	return pinned;
}

gboolean nde_history_item_is_pinned(gint item_id) {
	return is_pinned(item_id, -1);
}

gboolean nde_history_step_is_pinned(gint item_id, gint64 record_id) {
	return is_pinned(item_id, record_id);
}

gboolean nde_history_needs_layer(gint item_id, gint lmask, gint pmask) {
	gboolean needed = FALSE;
	g_mutex_lock(&nde_mutex);
	const nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	for (guint i = 0; !needed && h && i < h->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(h->records, i);
		const gint target = rec->target_item_id;
		if (nde_joint_is_op(rec->op_id)) {
			needed = nde_record_writes_item(rec, item_id);
		} else if (target != item_id && (!target || (target != lmask && target != pmask)) &&
				!nde_duplicate_source(rec)) {
			needed = nde_record_input_by_item(rec, item_id) != NULL;
		}
	}
	g_mutex_unlock(&nde_mutex);
	return needed;
}

guint nde_history_forget_item(gint item_id) {
	if (!com.uniq)
		return 0;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq->nde_history;
	guint removed = 0;
	for (guint i = h ? h->records->len : 0; i-- > 0; ) {
		nde_record *rec = g_ptr_array_index(h->records, i);
		if (rec->target_item_id != item_id)
			continue;
		gint64 id = rec->record_id;
		g_array_append_val(dropped, id);
		g_ptr_array_remove_index(h->records, i);   /* frees the record */
		if (i < h->live_count)
			h->live_count--;
		removed++;
	}
	g_mutex_unlock(&nde_mutex);
	/* Checkpoint and pool entries outside the mutex — separate leaves. */
	for (guint i = 0; i < dropped->len; i++) {
		gint64 id = g_array_index(dropped, gint64, i);
		nde_checkpoint_result_drop(id);
		nde_snapstore_evict_record(id);
	}
	if (dropped->len)
		nde_mask_states_collect();
	g_array_unref(dropped);
	return removed;
}

GPtrArray *nde_history_mask_pins(void) {
	GPtrArray *out = pins_new();
	if (!com.uniq)
		return out;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	/* with those that were undone, which redo brings back */
	GPtrArray *lists[] = { h ? h->records : NULL, h ? h->ins_stash : NULL };
	for (guint l = 0; l < G_N_ELEMENTS(lists); l++)
		for (guint i = 0; lists[l] && i < lists[l]->len; i++) {
			const nde_record *rec = g_ptr_array_index(lists[l], i);
			for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
				const nde_pin *pin = g_ptr_array_index(rec->inputs, k);
				if (!pin->state)
					continue;
				nde_pin *copy = nde_pin_new(pin->role, pin->item_id, pin->record_id);
				copy->state = pin->state;
				g_ptr_array_add(out, copy);
			}
		}
	g_mutex_unlock(&nde_mutex);
	return out;
}

void nde_history_mask_pin_coords(GHashTable *record_ids, GHashTable *baseline_items) {
	if (!com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	/* The whole log, not just the live prefix: an undone masked step's pin
	 * matters again the moment it is redone, and the dead tail is short-lived
	 * either way (truncated by the next capture). */
	for (guint i = 0; h && i < h->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(h->records, i);
		if (!rec->inputs)
			continue;
		for (guint k = 0; k < rec->inputs->len; k++) {
			const nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (!pin->role || strncmp(pin->role, "mask", 4))
				continue;
			if (pin->record_id) {
				if (record_ids) {
					gint64 *key = g_new(gint64, 1);
					*key = pin->record_id;
					g_hash_table_add(record_ids, key);
				}
			} else if (baseline_items) {
				g_hash_table_add(baseline_items,
				                 GINT_TO_POINTER(pin->item_id));
			}
		}
	}
	g_mutex_unlock(&nde_mutex);
}

gint64 nde_history_last_record_for_item(gint item_id) {
	gint64 id = 0;
	/* Over a snapshot rather than under the leaf mutex: nothing may be
	 * allocated while it is held, and the snapshot is what iterating a
	 * record's outputs is safe over. */
	GPtrArray *live = nde_history_snapshot(NULL);
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		/* WRITES, not targets.  A JOINT record (nde_joint.h) targets its
		 * anchor but rescales every participant: it is the participant's
		 * latest state too.  Without this, a composite or mask captured
		 * after a joint calibration pinned each non-anchor input BEFORE
		 * the joint record, and the positional replay of that pin
		 * resolved the input without the rescale. */
		if (nde_record_writes_item(rec, item_id))
			id = rec->record_id;   /* last one wins: records are in order */
	}
	if (live)
		g_ptr_array_unref(live);
	return id;
}

guint64 nde_history_generation(void) {
	g_mutex_lock(&nde_mutex);
	guint64 gen = nde_generation;
	g_mutex_unlock(&nde_mutex);
	return gen;
}

gboolean nde_history_is_live(gint64 record_id) {
	if (!com.uniq)
		return FALSE;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	const gint idx = h ? find_index_locked(h, record_id) : -1;
	const gboolean live = idx >= 0 && (guint)idx < h->live_count;
	g_mutex_unlock(&nde_mutex);
	return live;
}

guint nde_history_live_count(void) {
	if (!com.uniq)
		return 0;
	g_mutex_lock(&nde_mutex);
	guint n = com.uniq->nde_history ? com.uniq->nde_history->live_count : 0;
	g_mutex_unlock(&nde_mutex);
	return n;
}

gint nde_history_max_item_id(const nde_history *h) {
	gint max = 0;
	if (!h || !h->records)
		return 0;
	for (guint i = 0; i < h->records->len; i++) {
		const nde_record *r = g_ptr_array_index(h->records, i);
		if (r->target_item_id > max)
			max = r->target_item_id;
		for (guint p = 0; r->inputs && p < r->inputs->len; p++) {
			const nde_pin *pin = g_ptr_array_index(r->inputs, p);
			if (pin->item_id > max)
				max = pin->item_id;
		}
		/* the masks of a duplicate have no layer any more if it was removed, and
		 * the groups of a merge can be gone, too */
		if (!g_strcmp0(r->op_id, "layer.duplicate")) {
			max = MAX(max, nde_duplicate_mask_item(r, TRUE));
			max = MAX(max, nde_duplicate_mask_item(r, FALSE));
		}
		nde_composite_state *st = nde_composite_is_op(r->op_id) ? nde_composite_state_parse(r->params) : NULL;
		for (guint k = 0; st && k < st->groups->len; k++)
			max = MAX(max, g_array_index(st->groups, nde_composite_group, k).item_id);
		nde_composite_state_free(st);
	}
	return max;
}

void nde_history_attach(nde_history *h) {
	/* The document's log is being replaced (load / close / new document),
	 * so its in-session baselines and cached intermediate states no longer
	 * describe anything — drop them.  The FLIS loader adopts fresh
	 * NDE_BASE baselines AFTER this call.  Purges take separate LEAF
	 * locks, outside the nde history mutex. */
	nde_checkpoint_purge();
	nde_snapstore_pool_purge();
	nde_cat_purge();
	nde_script_consent_purge();
	nde_script_document_changed();
	if (!com.uniq) {
		nde_history_free(h);
		return;
	}
	/* A joint record written before OUTPUTS existed says who it wrote in its
	 * params and nowhere else.  Derive the edges once, here, so the runtime
	 * never meets a joint record without them and the legacy case lives in one
	 * line rather than in every membership test. */
	for (guint i = 0; h && h->records && i < h->records->len; i++)
		nde_joint_sync_outputs(g_ptr_array_index(h->records, i));
	nde_history *old;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	old = com.uniq->nde_history;
	com.uniq->nde_history = h;
	g_mutex_unlock(&nde_mutex);
	nde_history_free(old);
	nde_history_notify_panel();
}

/* Shared head of amend/delete: find the record and enforce the LIVE
 * contract (plus Tier A when @require_tier_a — amend needs editable
 * params; delete may remove opaque records, whose removal never requires
 * replaying them).  Mutex held by the caller.  Returns the index or -1
 * with *err set. */
static gint find_mutable_locked(nde_history *h, gint64 record_id,
                                gboolean require_tier_a, gchar **err) {
	gint idx = h ? find_index_locked(h, record_id) : -1;
	if (idx < 0) {
		*err = g_strdup_printf(_("no record with id %" G_GINT64_FORMAT), record_id);
		return -1;
	}
	if ((guint)idx >= h->live_count) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " has been undone — redo it first"), record_id);
		return -1;
	}
	nde_record *rec = g_ptr_array_index(h->records, idx);
	if (require_tier_a && rec->tier != NDE_TIER_A) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is opaque and cannot be edited"),
		                       record_id, rec->op_id ? rec->op_id : "?");
		return -1;
	}
	return idx;
}

/* Log-side commit shared by both amend flavours (descriptor-validated ops and
 * compositing-state records): swap in the new params, refresh timestamp/impl,
 * optionally replace the summary, and truncate the dead tail.  @new_summary is
 * owned by this function (freed or transferred).  Params are validated by the
 * CALLER — by here the edit is known good. */
guint nde_history_drop_mask_input(gint64 record_id, gint mask_item_id) {
	if (!com.uniq || !com.uniq->nde_history || mask_item_id <= 0)
		return 0;
	/* The params transform runs OUTSIDE the mutex (no allocation-heavy
	 * work under the leaf lock), so read the blob, rewrite it, then swap. */
	gchar *old_params = NULL;
	g_mutex_lock(&nde_mutex);
	{
		nde_history *h = com.uniq->nde_history;
		for (guint i = 0; i < h->live_count; i++) {
			nde_record *rec = g_ptr_array_index(h->records, i);
			if (rec->record_id == record_id) {
				old_params = g_strdup(rec->params);
				break;
			}
		}
	}
	g_mutex_unlock(&nde_mutex);
	if (!old_params)
		return 0;
	gchar *new_params = nde_composite_params_drop_mask(old_params, mask_item_id);
	g_free(old_params);
	if (!new_params)
		return 0;

	guint changed = 0;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		for (guint i = 0; i < h->live_count; i++) {
			nde_record *rec = g_ptr_array_index(h->records, i);
			if (rec->record_id != record_id)
				continue;
			g_free(rec->params);
			rec->params = new_params;   /* ownership transferred */
			new_params = NULL;
			for (guint p = 0; rec->inputs && p < rec->inputs->len; p++) {
				const nde_pin *pin = g_ptr_array_index(rec->inputs, p);
				if (pin->item_id == mask_item_id) {
					g_ptr_array_remove_index(rec->inputs, p);
					break;
				}
			}
			changed = 1;
			break;
		}
	}
	g_mutex_unlock(&nde_mutex);
	g_free(new_params);   /* no-op when it was transferred */
	if (changed)
		nde_history_notify_panel();
	return changed;
}

void nde_history_place_input(gint64 record_id, gint item_id, gint x, gint y) {
	/* as above, outside the mutex */
	GPtrArray *live = nde_history_snapshot(NULL);
	gchar *params = NULL;
	for (guint i = 0; live && i < live->len && !params; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id == record_id)
			params = nde_composite_params_place(rec->params, item_id, x, y);
	}
	if (live)
		g_ptr_array_unref(live);
	if (!params)
		return;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	const gint idx = h ? find_index_locked(h, record_id) : -1;
	if (idx >= 0) {
		nde_record *rec = g_ptr_array_index(h->records, idx);
		g_free(rec->params);
		rec->params = g_steal_pointer(&params);
	}
	g_mutex_unlock(&nde_mutex);
	g_free(params);
}

static gboolean amend_commit(gint64 record_id, const gchar *new_params, int op_version,
                             gchar *new_summary, gchar *new_cards, GPtrArray *new_pins,
                             GPtrArray *new_outputs, gchar **err) {
	/* Strings prepared before locking (no allocation under the mutex).  @new_pins and
	 * @new_outputs (owned by this function, NULL = keep) replace the record's
	 * edges — the JOINT subset amend re-derives both alongside the params, so
	 * that chain membership, the graph and provenance all track the new
	 * participant list. */
	gchar *params_copy = g_strdup(new_params);
	gchar *ts = nde_iso8601_now();
	gchar *impl = nde_impl_string();

	gboolean ok = FALSE;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		gint idx = find_mutable_locked(h, record_id, TRUE, err);
		if (idx >= 0) {
			nde_record *rec = g_ptr_array_index(h->records, idx);
			g_free(rec->params);
			rec->params = params_copy;
			rec->op_version = op_version;
			g_free(rec->timestamp);
			rec->timestamp = ts;
			g_free(rec->impl);
			rec->impl = impl;
			if (new_summary) {
				g_free(rec->summary);
				rec->summary = new_summary;   /* ownership transferred */
				new_summary = NULL;
			}
			/* those of the commands of a script have the old values */
			g_free(rec->cards);
			rec->cards = g_steal_pointer(&new_cards);
			if (new_pins) {
				if (rec->inputs)
					g_ptr_array_unref(rec->inputs);
				rec->inputs = new_pins;   /* ownership transferred */
				new_pins = NULL;
			}
			if (new_outputs) {
				if (rec->outputs)
					g_ptr_array_unref(rec->outputs);
				rec->outputs = new_outputs;   /* ownership transferred */
				new_outputs = NULL;
			}
			truncate_dead_locked(h, dropped);
			ok = TRUE;
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	if (new_pins)
		g_ptr_array_unref(new_pins);
	if (new_outputs)
		g_ptr_array_unref(new_outputs);
	if (!ok) {
		g_free(params_copy);
		g_free(ts);
		g_free(impl);
		g_free(new_summary);
		g_free(new_cards);
		return FALSE;
	}
	nde_history_notify_panel();
	return TRUE;
}

gboolean nde_history_amend(gint64 record_id, const gchar *new_params, gboolean serialized, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	if (!com.uniq || !com.uniq->nde_history) {
		*err = g_strdup(_("no edit history"));
		return FALSE;
	}

	/* Validate the new params OUTSIDE the leaf mutex (deserializers may
	 * allocate freely).  The op id is read under the mutex first. */
	gchar *op_id = NULL, *old_params = NULL;
	int op_version = 0;
	gint target_item = -1;
	g_mutex_lock(&nde_mutex);
	{
		gint idx = find_mutable_locked(com.uniq->nde_history, record_id, TRUE, err);
		if (idx >= 0) {
			nde_record *rec = g_ptr_array_index(com.uniq->nde_history->records, idx);
			op_id = g_strdup(rec->op_id);
			old_params = g_strdup(rec->params);
			op_version = rec->op_version;
			target_item = rec->target_item_id;
		}
	}
	g_mutex_unlock(&nde_mutex);
	if (!op_id) {
		g_free(old_params);
		return FALSE;
	}

	/* An ordinary op's params are a STRUCT, and the amend deserializes them —
	 * both to validate the blob and because the same struct regenerates the
	 * summary further down.  The descriptor-less families have no struct: a
	 * composite's blob IS its recorded state, a compositing record's is one
	 * value, and neither has a summary that the values can stale.  So they are
	 * validated by the registry, which knows how each family checks itself, and
	 * their amend is the log change and nothing else. */
	const op_descriptor *op = op_descriptor_by_id(op_id);
	if (!op || !op->deserialize) {
		gboolean ok = nde_op_class_params_valid(op_id, op_version, old_params,
		                                        new_params, err);
		g_free(op_id);
		g_free(old_params);
		return ok ? amend_commit(record_id, new_params, op_version, NULL, NULL, NULL, NULL, err)
		          : FALSE;
	}
	if (serialized)
		op_version = op->version;
	gpointer trial = op->deserialize(new_params, op_version);
	if (!trial) {
		*err = g_strdup_printf(_("the new parameters for '%s' failed to parse"), op_id);
		g_free(op_id);
		g_free(old_params);
		return FALSE;
	}

	/* A JOINT amend that changes the participant list re-derives its edges
	 * alongside the params (nde_joint.h): each new participant pinned as an
	 * INPUT at its last record BEFORE the joint record's log position — the
	 * same coordinate the original capture used — and as an OUTPUT, since the
	 * operation writes every layer it reads.  Both prepared here rather than
	 * in amend_commit because nothing may be allocated under the history mutex.
	 * NULL for every other amend. */
	GPtrArray *new_pins = NULL, *new_outputs = NULL;
	if (nde_joint_is_op(op_id) &&
	    !nde_joint_params_same_participants(old_params, new_params)) {
		new_outputs = nde_joint_output_pins(op_id, new_params, target_item);
		guint jn = 0;
		gint *jitems = nde_joint_params_participants(new_params, &jn);
		if (jitems) {
			GPtrArray *snap = nde_history_snapshot(NULL);
			gint jpos = -1;
			for (guint i = 0; snap && i < snap->len; i++) {
				const nde_record *r = g_ptr_array_index(snap, i);
				if (r->record_id == record_id) {
					jpos = (gint)i;
					break;
				}
			}
			new_pins = pins_new();
			for (guint k = 0; k < jn; k++) {
				gint64 src = 0;
				for (gint i = 0; snap && i < jpos; i++) {
					const nde_record *r = g_ptr_array_index(snap, i);
					if (r->target_item_id == jitems[k])
						src = r->record_id;
				}
				gchar role[16];
				g_snprintf(role, sizeof(role), "in%u", k);
				g_ptr_array_add(new_pins,
				                nde_pin_new(role, jitems[k], src));
			}
			if (snap)
				g_ptr_array_unref(snap);
			g_free(jitems);
		}
	}
	g_free(old_params);
	/* Regenerate the human summary from the NEW params while the deserialized
	 * struct is still alive, so the panel row and log stop showing the
	 * pre-amend values (params and pixels are already updated by the amend —
	 * only the label lagged).  log_hook(SUMMARY) formats the params struct and
	 * is param-pure for the amendable ops.  Ops without a log_hook captured a
	 * param-independent description that does not go stale, so leave theirs
	 * untouched (new_summary == NULL). */
	gchar *new_summary = op->log_hook ? op->log_hook(trial, SUMMARY) : NULL;
	gchar *new_cards = op->log_hook && !nde_joint_is_op(op_id) ? op->log_hook(trial, DETAILED) : NULL;
	/* destructor-first convention */
	void (*destroy)(void *) = *(void (**)(void *))trial;
	if (destroy)
		destroy(trial);
	else
		free(trial);
	g_free(op_id);

	return amend_commit(record_id, new_params, op_version, new_summary, new_cards, new_pins,
	                    new_outputs, err);
}

gboolean nde_history_delete(gint64 record_id, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	if (!com.uniq || !com.uniq->nde_history) {
		*err = g_strdup(_("no edit history"));
		return FALSE;
	}
	gboolean ok = FALSE;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		gint idx = find_mutable_locked(h, record_id, FALSE, err);
		if (idx >= 0) {
			g_array_append_val(dropped, record_id);  /* its own checkpoint */
			g_ptr_array_remove_index(h->records, idx);  /* free func frees it */
			h->live_count--;
			truncate_dead_locked(h, dropped);
			ok = TRUE;
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	if (ok)
		nde_history_notify_panel();
	return ok;
}

gboolean nde_history_reorder(gint64 record_id, gint64 before_id, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	if (!com.uniq || !com.uniq->nde_history) {
		*err = g_strdup(_("no edit history"));
		return FALSE;
	}
	gboolean ok = FALSE;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		gint idx = find_mutable_locked(h, record_id, FALSE, err);
		gint dest = -1;
		if (idx >= 0) {
			if (before_id == 0) {
				dest = (gint)h->live_count;
			} else {
				dest = find_index_locked(h, before_id);
				if (dest < 0 || (guint)dest >= h->live_count) {
					*err = g_strdup_printf(_("no live record with id %" G_GINT64_FORMAT " to move before"),
					                       before_id);
					dest = -1;
				} else if (before_id == record_id) {
					*err = g_strdup(_("cannot move a record before itself"));
					dest = -1;
				}
			}
		}
		if (idx >= 0 && dest >= 0) {
			nde_record *rec = g_ptr_array_steal_index(h->records, idx);
			if (dest > idx)
				dest--;   /* removal shifted the target left */
			g_ptr_array_insert(h->records, dest, rec);
			truncate_dead_locked(h, dropped);
			ok = TRUE;
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	if (ok)
		nde_history_notify_panel();
	return ok;
}

/* ---- edit-at insertion point ---------------------------- */

gboolean nde_history_insert_point_set(gint64 before_id, gint item_id, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	if (!com.uniq || !com.uniq->nde_history) {
		*err = g_strdup(_("no edit history"));
		return FALSE;
	}
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	gboolean ok = FALSE;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		if (!h->ins_ids)
			h->ins_ids = g_array_new(FALSE, FALSE, sizeof(gint64));
		if (!h->ins_stash)
			h->ins_stash = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
		if (before_id == 0) {
			h->ins_before = 0;
			ok = TRUE;
		} else if (find_mutable_locked(h, before_id, FALSE, err) >= 0) {
			/* The dead tail goes now, not at the first insert: the mode
			 * flushes undo, so its redo lineage is unreachable from here
			 * on and leaving it would confuse the local liveness model. */
			truncate_dead_locked(h, dropped);
			h->ins_before = before_id;
			h->ins_item = item_id;
			h->ins_disturbed = FALSE;
			g_array_set_size(h->ins_ids, 0);
			g_ptr_array_set_size(h->ins_stash, 0);
			ok = TRUE;
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	return ok;
}

gint64 nde_history_insert_point(void) {
	if (!com.uniq)
		return 0;
	g_mutex_lock(&nde_mutex);
	gint64 id = com.uniq->nde_history ? com.uniq->nde_history->ins_before : 0;
	g_mutex_unlock(&nde_mutex);
	return id;
}

gboolean nde_history_insert_point_target(gint *item_out) {
	if (!com.uniq)
		return FALSE;
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq->nde_history;
	gboolean armed = h && h->ins_before != 0;
	if (armed && item_out)
		*item_out = h->ins_item;
	g_mutex_unlock(&nde_mutex);
	return armed;
}

gboolean nde_history_insert_point_disturbed(void) {
	if (!com.uniq)
		return FALSE;
	g_mutex_lock(&nde_mutex);
	gboolean d = com.uniq->nde_history && com.uniq->nde_history->ins_disturbed;
	g_mutex_unlock(&nde_mutex);
	return d;
}

GArray *nde_history_insert_point_clear(void) {
	GArray *out = g_array_new(FALSE, FALSE, sizeof(gint64));
	if (!com.uniq)
		return out;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		if (h) {
			h->ins_before = 0;
			h->ins_disturbed = FALSE;
			if (h->ins_ids) {
				for (guint i = 0; i < h->ins_ids->len; i++) {
					gint64 id = g_array_index(h->ins_ids, gint64, i);
					g_array_append_val(out, id);
				}
				g_array_set_size(h->ins_ids, 0);
			}
			/* Stashed records were undone and never redone: they are gone
			 * for good, so release what they own. */
			if (h->ins_stash) {
				for (guint i = 0; i < h->ins_stash->len; i++) {
					nde_record *r = g_ptr_array_index(h->ins_stash, i);
					g_array_append_val(dropped, r->record_id);
				}
				g_ptr_array_set_size(h->ins_stash, 0);
			}
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	return out;
}

void nde_history_replace_placed(gint64 after_id, gint item_id, const gchar *by) {
	const gchar key[] = ";placed=";
	gchar *id = g_strdup_printf("%d", item_id);
	g_mutex_lock(&nde_mutex);
	nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	const gint from = h && after_id ? find_index_locked(h, after_id) : -1;
	for (guint i = from + 1; h && (from >= 0 || !after_id) && i < h->live_count; i++) {
		nde_record *rec = g_ptr_array_index(h->records, i);
		gchar *at = rec->scope == NDE_SCOPE_CANVAS && rec->params ? strstr(rec->params, key) : NULL;
		if (!at)
			continue;
		at += strlen(key);
		const size_t len = strcspn(at, ";");
		gchar *list = g_strndup(at, len), **ids = g_strsplit(list, ",", -1);
		GString *s = g_string_new_len(rec->params, at - rec->params);
		gboolean first = TRUE;
		for (gchar **p = ids; *p; p++) {
			const gchar *put = strcmp(*p, id) ? *p : by;
			if (*put)
				g_string_append_printf(s, "%s%s", first ? "" : ",", put);
			first = first && !*put;
		}
		g_string_append(s, at + len);
		g_strfreev(ids);
		g_free(list);
		g_free(rec->params);
		rec->params = g_string_free(s, FALSE);
	}
	nde_generation++;
	g_mutex_unlock(&nde_mutex);
	g_free(id);
}

void nde_history_drop_records(GArray *ids) {
	if (!ids || !ids->len || !com.uniq)
		return;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	gboolean any = FALSE;
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	{
		nde_history *h = com.uniq->nde_history;
		for (guint i = 0; h && i < ids->len; i++) {
			gint64 id = g_array_index(ids, gint64, i);
			gint idx = find_index_locked(h, id);
			if (idx < 0 || (guint)idx >= h->live_count)
				continue;
			g_array_append_val(dropped, id);
			g_ptr_array_remove_index(h->records, idx);
			h->live_count--;
			any = TRUE;
		}
	}
	g_mutex_unlock(&nde_mutex);
	drop_output_checkpoints(dropped);
	if (any)
		nde_history_notify_panel();
}

void nde_history_truncate_dead(void) {
	if (!com.uniq)
		return;
	GArray *dropped = g_array_new(FALSE, FALSE, sizeof(gint64));
	g_mutex_lock(&nde_mutex);
	nde_generation++;
	if (com.uniq->nde_history)
		truncate_dead_locked(com.uniq->nde_history, dropped);
	g_mutex_unlock(&nde_mutex);
	gboolean any = dropped->len > 0;
	drop_output_checkpoints(dropped);
	if (any)
		nde_history_notify_panel();
}

void nde_history_set_stale(gboolean stale) {
	if (!com.uniq)
		return;
	g_mutex_lock(&nde_mutex);
	if (com.uniq->nde_history)
		com.uniq->nde_history->stale = stale;
	g_mutex_unlock(&nde_mutex);
}

gboolean nde_history_is_stale(void) {
	if (!com.uniq)
		return FALSE;
	g_mutex_lock(&nde_mutex);
	gboolean stale = com.uniq->nde_history && com.uniq->nde_history->stale;
	g_mutex_unlock(&nde_mutex);
	return stale;
}

void nde_history_notify_panel(void) {
	/* Never called with the leaf mutex held.  The GUI implementation
	 * schedules ONE coalesced async idle that snapshots the log and
	 * rebuilds the panel's main-thread mirror; headless is a stub. */
	gui_iface.nde_history_changed();
}

/* ======================================================================= */
/* Capture-site helpers                                                    */
/* ======================================================================= */

/* TRUE when @rec is a barrier: a live chain-member record that cannot be
 * replayed — Tier B, or Tier A whose mask was not kept.  A masked record with a RESOLVABLE pin is not a barrier:
 * the replay puts the stored mask back and reproduces the op — the same rule
 * the generic worker's capture applies (processing.c).  Barriers store their
 * POST-op pixels as an output checkpoint so everything after them stays
 * editable. */
static gboolean record_is_barrier(const nde_record *rec) {
	return rec->tier == NDE_TIER_B ||
	       rec->tier == NDE_TIER_C ||   /* checkpointed: restart point for the tail */
	       (rec->tier == NDE_TIER_A && rec->mask_active
	        && !nde_mask_pin_resolvable(rec));
}

/* Shared tail for the one-call capture helpers: fill timestamp/impl, append
 * (which takes ownership and assigns the id) and notify the panel.  @rec is
 * fully owned; on no-document the append frees it and returns 0.  When @post
 * is non-NULL and the record is a barrier, store its POST-op pixels as the
 * record's output checkpoint — done AFTER append so the id
 * is assigned, and OUTSIDE the history mutex (append has already unlocked). */
static gint64 capture_finish(nde_record *rec, const char *summary,
                             const fits *post, nde_stored *stored) {
	rec->summary   = g_strdup(summary);
	rec->timestamp = nde_iso8601_now();
	rec->impl      = nde_impl_string();
	gboolean barrier   = record_is_barrier(rec);
	gint     target_id = rec->target_item_id;
	gchar   *op_copy   = g_strdup(rec->op_id);
	gint64 id = nde_history_append(rec);   /* takes ownership */
	/* A restart point is a layer VALUE, not pixels: the store records where
	 * @target_id's layer is standing along with them, so a tail replay
	 * starting here has its anchor (nde_state.h). */
	if (id > 0 && barrier && stored && stored->result)
		nde_checkpoint_output_take(g_steal_pointer(&stored->result), id, target_id);
	else if (id > 0 && barrier && post)
		nde_checkpoint_output_store(post, id, target_id);
	/* Claim (or discard as stale) any star catalogue the photometric
	 * pipeline stashed for this capture (nde_cat.h). */
	nde_cat_adopt_pending(id, op_copy);
	g_free(op_copy);
	nde_history_notify_panel();
	return id;
}

/* Whose history a capture belongs to.  There were two answers to this in two
 * files — the generic worker's and this one's — and they disagreed the moment
 * an insertion borrowed the display for an item a merge had consumed: the
 * worker's captures went to the borrowed item and the dialogs' captures went
 * to the active layer, so a stretch aimed at a merge input landed after the
 * merge.  One answer now, in one place. */
gint nde_capture_target_item(void) {
	gint borrowed = nde_edit_at_borrowed_item();
	if (borrowed)
		return borrowed;
	if (!is_current_image_flis())
		return -1;
	flis_layer_t *lay = flis_active_layer();
	return lay ? lay->item_id : -1;
}

/* Whether anything but the origin of the image is in its history */
static gboolean history_has_begun(void) {
	gboolean begun = FALSE;
	g_mutex_lock(&nde_mutex);
	const nde_history *h = com.uniq ? com.uniq->nde_history : NULL;
	for (guint i = 0; h && !begun && i < h->records->len; i++)
		begun = g_strcmp0(((const nde_record *)g_ptr_array_index(h->records, i))->op_id, NDE_OP_IMAGE_ORIGIN) != 0;
	g_mutex_unlock(&nde_mutex);
	return begun;
}

gboolean nde_history_is_kept(void) {
	return !com.headless || is_current_image_flis() || (gfit && gfit->mask)
		|| nde_script_step_is_open() || history_has_begun();
}

fits *nde_image_with_cards(void) {
	if (!com.uniq)
		return NULL;
	return nde_true_image(is_current_image_flis() ? ((flis_layer_t *)com.uniq->layers->data)->fit : gfit);
}

guint nde_image_cards_count(void) {
	const fits *fit = nde_image_with_cards();
	return fit ? g_slist_length(fit->history) : 0;
}

gint64 nde_capture(const nde_capture_req *req) {
	g_return_val_if_fail(req != NULL, 0);
	const op_descriptor *op = req->op;
	if (!nde_history_is_kept() && g_strcmp0(req->op_id, NDE_OP_IMAGE_ORIGIN)) {
		g_free(req->params);
		return 0;
	}
	const gint target = req->target_item != NDE_TARGET_AUTO ? req->target_item
	                                                       : nde_capture_target_item();
	/* The step of a script comes before this one.  The properties of the layers
	 * are not a matter of order with it. */
	if (op || req->tier != NDE_TIER_A)
		nde_script_step_close_late(target, req->pre ? req->pre->pix : NULL);
	nde_record *rec = nde_record_new();

	rec->op_id      = g_strdup(op ? op->id : (req->op_id ? req->op_id
	                                                     : "opaque.unknown"));
	rec->op_version = op ? op->version : req->version;
	rec->tier       = req->tier != NDE_DERIVE ? req->tier
	                : (op && op->serialize   ? NDE_TIER_A : NDE_TIER_B);
	/* A pre-serialized blob wins over the descriptor's serializer: the caller
	 * that has one needed to look inside it before capturing. */
	rec->params     = req->params ? req->params
	                : (rec->tier == NDE_TIER_A && op && op->serialize
	                   ? op->serialize(req->user) : NULL);
	rec->scope      = req->scope != NDE_DERIVE ? req->scope
	                : ((op && (op->flags & OP_GEOMETRY_CHANGING))
	                   ? NDE_SCOPE_CANVAS : NDE_SCOPE_LAYER);
	rec->target_item_id = target;
	/* The summary of an operation on several layers names them */
	if (req->cards)
		rec->cards = g_strdup(req->cards);
	else if (op && op->log_hook && req->user && !nde_joint_is_op(op->id))
		rec->cards = op->log_hook((gpointer)req->user, DETAILED);
	rec->cards_before = nde_image_cards_count();

	for (guint i = 0; i < req->n_pins; i++) {
		nde_record_add_input(rec, req->pins[i].role, req->pins[i].item_id,
		                     req->pins[i].record_id);
		((nde_pin *)nde_record_input(rec, req->pins[i].role))->state = req->pins[i].state;
	}
	for (guint i = 0; i < req->n_outputs; i++)
		nde_record_add_output(rec, req->outputs[i].role,
		                      req->outputs[i].item_id);

	/* The mask is a real INPUT, not a flag.  mask_active only ever said
	 * "something was masking this"; the pin says WHICH mask and in what state,
	 * which is what a replay needs to reproduce the op rather than refuse it. */
	rec->mask_active = req->mask_active;
	if (rec->mask_active) {
		gint mask_item = req->mask_item;
		if (mask_item == NDE_MASK_LIVE)
			mask_item = is_current_image_flis() ?
					flis_layer_pmask_id(flis_active_layer()) :
					NDE_ITEM_PLAIN_MASK;
		if (mask_item != 0) {
			nde_record_add_input(rec, "mask", mask_item,
			                     nde_history_last_record_for_item(mask_item));
			/* Keep the pinned mask's pixels while we still have them, and
			 * before append takes ownership of rec.  Operations with the same
			 * mask share the stored copy (nde_checkpoint.h). */
			if (req->mask_src)
				nde_mask_pin_store(rec, req->mask_src);
		}
	}

	/* Baseline checkpoint: the pre-op pixels are what replaying
	 * this item's chain starts from.  Cheap no-op if one already exists, and
	 * the offset below is a no-op unless this call actually created it. */
	if (req->pre)
		nde_checkpoint_baseline_ensure_at(req->pre, rec->target_item_id);
	return capture_finish(rec, req->summary, req->post, req->stored);
}

gint64 nde_capture_structural(const char *op_id, gint scope,
                              gint target_item_id, gchar *params,
                              const char *summary) {
	return nde_capture_structural_pinned(op_id, scope, target_item_id, params,
	                                     summary, NULL, 0);
}

gint64 nde_capture_image_origin(const char *kind, const char *src,
                                const char *summary) {
	if (!com.uniq || com.uniq->nde_history)
		return 0;
	if (processing_is_reserved_for_replay())
		return 0;
	GString *kv = nde_kv_start();
	nde_kv_add_str(kv, "kind", kind ? kind : "generated");
	nde_kv_add_str(kv, "src", src ? src : "");
	return nde_capture_structural(NDE_OP_IMAGE_ORIGIN, NDE_SCOPE_DOCUMENT,
	                              NDE_ITEM_IMAGE, nde_kv_end(kv), summary);
}

gint64 nde_capture_structural_pinned(const char *op_id, gint scope,
                                     gint target_item_id, gchar *params,
                                     const char *summary,
                                     const nde_pin_spec *pins, guint n_pins) {
	/* Structural records are not barriers and take no output checkpoint
	 * (post == NULL): an unpinned one is not a chain member at all, and a
	 * pinned composite re-runs from its inputs rather than from a stored
	 * copy of its result (nde_composite.h). */
	/* A compositing record carries the state its layer started in, so the
	 * fold has somewhere to start from once this session's memory of it is
	 * gone (nde_compositing.h). */
	if (nde_compositing_is_op(op_id))
		params = nde_compositing_params_with_base(params, target_item_id);
	nde_capture_req req = {
		.op_id       = op_id,
		.version     = 1,
		.params      = params,      /* ownership transferred */
		.summary     = summary,
		.tier        = NDE_TIER_A,
		.scope       = scope,
		.target_item = target_item_id,
		.pins        = pins,
		.n_pins      = n_pins,
	};
	return nde_capture(&req);
}

gint64 nde_capture_opaque(const char *op_id, gint scope,
                          gint target_item_id, const char *summary,
                          const fits *post) {
	nde_capture_req req = {
		.op_id       = op_id,
		.version     = 1,
		.summary     = summary,
		.tier        = NDE_TIER_B,
		.scope       = scope,
		.target_item = target_item_id,
		.post        = post,
	};
	return nde_capture(&req);
}

gint64 nde_capture_script(const char *op_id, gint scope,
                          gint target_item_id, gchar *params,
                          const char *summary, const fits *post) {
	nde_capture_req req = {
		.op_id       = op_id,
		.version     = 1,
		.params      = params,      /* ownership transferred (may be NULL) */
		.summary     = summary,
		.tier        = NDE_TIER_C,
		.scope       = scope,
		.target_item = target_item_id,
		.post        = post,
	};
	return nde_capture(&req);
}

gint64 nde_capture_from_descriptor(const op_descriptor *op,
                                   gconstpointer params, const char *summary,
                                   const fits *post, gboolean mask_aware) {
	g_return_val_if_fail(op != NULL, 0);
	/* @mask_aware is the caller saying whether its worker run blended through
	 * the mask (missedasinh.png).  This used to read the flag off gfit alone,
	 * which was wrong twice over: a dialog whose op IGNORED the mask captured
	 * mask_active anyway — freezing its chain over a mask that never touched
	 * the pixels — and a dialog whose op USED it recorded neither WHICH mask
	 * nor its pixels, so the record was an unreplayable barrier and the graph
	 * showed no mask edge. */
	nde_capture_req req = {
		.op          = op,
		.user        = params,
		.summary     = summary,
		.tier        = NDE_DERIVE,
		.scope       = NDE_DERIVE,
		.target_item = NDE_TARGET_AUTO,
		.post        = post,
		.mask_active = mask_aware && gfit && gfit->mask && gfit->mask_active,
		.mask_item   = NDE_MASK_LIVE,
		.mask_src    = gfit,
	};
	return nde_capture(&req);
}

gint64 nde_capture_from_descriptor_for_item(const op_descriptor *op,
                                            gconstpointer params,
                                            const char *summary,
                                            const fits *post, gint item_id) {
	return nde_capture_from_descriptor_pinned(op, params, summary, post,
	                                          item_id, NULL, 0);
}

gint64 nde_capture_from_descriptor_pinned(const op_descriptor *op,
                                          gconstpointer params,
                                          const char *summary,
                                          const fits *post, gint item_id,
                                          const nde_pin_spec *pins,
                                          guint n_pins) {
	g_return_val_if_fail(op != NULL, 0);
	nde_capture_req req = {
		.op          = op,
		.user        = params,
		.summary     = summary,
		.tier        = NDE_DERIVE,
		.scope       = NDE_SCOPE_LAYER,   /* explicit: a per-layer record */
		.target_item = item_id,
		.post        = post,
		.pins        = pins,
		.n_pins      = n_pins,
	};
	return nde_capture(&req);
}

gchar *nde_iso8601_now(void) {
	GDateTime *now = g_date_time_new_now_utc();
	gchar *s = g_date_time_format_iso8601(now);
	g_date_time_unref(now);
	return s;
}

gchar *nde_impl_string(void) {
	return g_strdup_printf("Siril-%s-flis-gtk4", VERSION);
}

/* ======================================================================= */
/* key=value params codec                                                  */
/* ======================================================================= */

static gboolean key_is_valid(const char *key) {
	if (!key || !*key)
		return FALSE;
	for (const char *p = key; *p; p++) {
		if (!g_ascii_isalnum(*p) && *p != '_')
			return FALSE;
	}
	return TRUE;
}

/* Escape ';', '=', '\' and newline in @val, appending to @out. */
static void append_escaped(GString *out, const char *val) {
	for (const char *p = val; *p; p++) {
		switch (*p) {
		case ';':  g_string_append(out, "\\;");  break;
		case '=':  g_string_append(out, "\\=");  break;
		case '\\': g_string_append(out, "\\\\"); break;
		case '\n': g_string_append(out, "\\n");  break;
		default:   g_string_append_c(out, *p);   break;
		}
	}
}

GString *nde_kv_start(void) {
	return g_string_new(NULL);
}

void nde_kv_add_str(GString *kv, const char *key, const char *val) {
	g_return_if_fail(kv != NULL);
	g_return_if_fail(key_is_valid(key));
	if (kv->len)
		g_string_append_c(kv, ';');
	g_string_append(kv, key);
	g_string_append_c(kv, '=');
	if (val)
		append_escaped(kv, val);
}

void nde_kv_add_int(GString *kv, const char *key, gint64 val) {
	gchar buf[32];
	g_snprintf(buf, sizeof(buf), "%" G_GINT64_FORMAT, val);
	nde_kv_add_str(kv, key, buf);
}

void nde_kv_add_bool(GString *kv, const char *key, gboolean val) {
	nde_kv_add_str(kv, key, val ? "1" : "0");
}

void nde_kv_add_float(GString *kv, const char *key, float val) {
	gchar buf[G_ASCII_DTOSTR_BUF_SIZE];
	g_ascii_formatd(buf, sizeof(buf), "%.9g", (double)val);
	nde_kv_add_str(kv, key, buf);
}

void nde_kv_add_double(GString *kv, const char *key, double val) {
	gchar buf[G_ASCII_DTOSTR_BUF_SIZE];
	g_ascii_formatd(buf, sizeof(buf), "%.17g", val);
	nde_kv_add_str(kv, key, buf);
}

gchar *nde_kv_end(GString *kv) {
	g_return_val_if_fail(kv != NULL, NULL);
	return g_string_free(kv, FALSE);
}

GHashTable *nde_kv_parse(const char *blob) {
	GHashTable *kv = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);
	if (!blob || !*blob)
		return kv;
	GString *key = g_string_new(NULL);
	GString *val = g_string_new(NULL);
	GString *cur = key;   /* filling the key until an unescaped '=' */
	const char *p = blob;
	for (;;) {
		char c = *p;
		if (c == '\\' && p[1]) {
			/* Unescape: "\n" is newline, anything else is the literal
			 * next character ("\;", "\=", "\\"). */
			g_string_append_c(cur, p[1] == 'n' ? '\n' : p[1]);
			p += 2;
			continue;
		}
		if (c == '=' && cur == key) {
			cur = val;
			p++;
			continue;
		}
		if (c == ';' || c == '\0') {
			if (cur == val)
				g_hash_table_replace(kv, g_strdup(key->str), g_strdup(val->str));
			else if (key->len)
				siril_log_debug("nde: skipping malformed params pair '%s'\n", key->str);
			if (c == '\0')
				break;
			g_string_truncate(key, 0);
			g_string_truncate(val, 0);
			cur = key;
			p++;
			continue;
		}
		g_string_append_c(cur, c);
		p++;
	}
	g_string_free(key, TRUE);
	g_string_free(val, TRUE);
	return kv;
}

const char *nde_kv_get_str(GHashTable *kv, const char *key) {
	return kv ? g_hash_table_lookup(kv, key) : NULL;
}

gboolean nde_kv_get_int(GHashTable *kv, const char *key, gint64 *out) {
	const char *s = nde_kv_get_str(kv, key);
	if (!s || !*s)
		return FALSE;
	gchar *end = NULL;
	gint64 v = g_ascii_strtoll(s, &end, 10);
	if (!end || *end)
		return FALSE;
	*out = v;
	return TRUE;
}

gboolean nde_kv_get_bool(GHashTable *kv, const char *key, gboolean *out) {
	gint64 v;
	if (!nde_kv_get_int(kv, key, &v))
		return FALSE;
	*out = (v != 0);
	return TRUE;
}

gboolean nde_kv_get_double(GHashTable *kv, const char *key, double *out) {
	const char *s = nde_kv_get_str(kv, key);
	if (!s || !*s)
		return FALSE;
	gchar *end = NULL;
	double v = g_ascii_strtod(s, &end);
	if (!end || *end)
		return FALSE;
	*out = v;
	return TRUE;
}

gboolean nde_kv_get_float(GHashTable *kv, const char *key, float *out) {
	double v;
	if (!nde_kv_get_double(kv, key, &v))
		return FALSE;
	*out = (float)v;
	return TRUE;
}

/* ======================================================================= */
/* External-input operands                                                 */
/* ======================================================================= */

gchar *nde_file_sha256(const char *path, gint64 *size_out) {
	if (!path || !*path)
		return NULL;
	FILE *f = g_fopen(path, "rb");
	if (!f)
		return NULL;
	GChecksum *ck = g_checksum_new(G_CHECKSUM_SHA256);
	if (!ck) {
		fclose(f);
		return NULL;
	}
	guchar buf[64 * 1024];
	gint64 total = 0;
	size_t n;
	gboolean io_error = FALSE;
	while ((n = fread(buf, 1, sizeof buf, f)) > 0) {
		g_checksum_update(ck, buf, n);
		total += (gint64)n;
	}
	if (ferror(f))
		io_error = TRUE;
	fclose(f);
	if (io_error) {
		g_checksum_free(ck);
		return NULL;
	}
	gchar *hex = g_strdup(g_checksum_get_string(ck));
	g_checksum_free(ck);
	if (size_out)
		*size_out = total;
	return hex;
}

/* The parameters that name a file: the operand of a step, and a colour profile
 * that is too large to be in the step itself.  Steps of older versions have the
 * SHA-256 of an operand, not its XXH64. */
static const struct {
	const char *key, *prefix, *sha_key, *xxh_key, *size_key;
} file_params[] = {
	{ "operand_path",   "",      "operand_sha256", "operand_xxh64", "operand_size" },
	{ "profile_source", "file:", "profile_sha256", NULL,            NULL },
};

/* Whether @path is the file of parameter @f as it was recorded */
static gboolean file_matches(const char *path, GHashTable *kv, guint f) {
	GStatBuf st;
	gint64 size = 0;
	if (g_stat(path, &st))
		return FALSE;
	/* the file is read only if it has the right size */
	if (file_params[f].size_key) {
		nde_kv_get_int(kv, file_params[f].size_key, &size);
		if (st.st_size != size)
			return FALSE;
	}
	const char *xxh = file_params[f].xxh_key ? nde_kv_get_str(kv, file_params[f].xxh_key) : NULL;
	const char *sha = nde_kv_get_str(kv, file_params[f].sha_key);
	if (xxh && *xxh) {
		guint64 value;
		return siril_xxh64_file(path, &value) && value == g_ascii_strtoull(xxh, NULL, 16);
	}
	gchar *is = nde_file_sha256(path, NULL);
	const gboolean ok = is && (!sha || !*sha || !g_ascii_strcasecmp(is, sha));
	g_free(is);
	return ok;
}

static gboolean operand_matches(const char *path, GHashTable *kv) {
	return file_matches(path, kv, 0);
}

/* The file that parameter @f of @kv names, or NULL */
static const char *file_param(GHashTable *kv, guint f) {
	const char *v = nde_kv_get_str(kv, file_params[f].key);
	return v && g_str_has_prefix(v, file_params[f].prefix) ? v + strlen(file_params[f].prefix) : NULL;
}

/* @params with @path in the place of the file that parameter @f has.  Takes @params */
static gchar *params_with_file(gchar *params, guint f, const char *path) {
	const char *key = file_params[f].key;
	const size_t len = strlen(key);
	gchar *value = g_strconcat(file_params[f].prefix, path, NULL);
	GString *kv = nde_kv_start();
	gboolean done = FALSE;
	for (const char *p = params; *p; ) {
		const char *end = p;
		while (*end && *end != ';')
			end += *end == '\\' && end[1] ? 2 : 1;
		if (strncmp(p, key, len) || p[len] != '=') {
			if (kv->len)
				g_string_append_c(kv, ';');
			g_string_append_len(kv, p, end - p);
		} else if (!done) {
			nde_kv_add_str(kv, key, value);
			done = TRUE;
		}
		p = *end ? end + 1 : end;
	}
	g_free(value);
	g_free(params);
	return nde_kv_end(kv);
}

static gboolean same_folder(const char *a, const char *b) {
	GStatBuf sa, sb;
	return !strcmp(a, b) || (!g_stat(a, &sa) && !g_stat(b, &sb) && sa.st_ino &&
			sa.st_ino == sb.st_ino && sa.st_dev == sb.st_dev);
}

static gboolean may_name_a_file(const char *params) {
	return params && (strstr(params, "operand_path=") || strstr(params, "profile_source=file:"));
}

gchar *nde_operand_to_file(const char *params, const char *flis) {
	gchar *out = g_strdup(params);
	if (!may_name_a_file(params))
		return out;
	GHashTable *kv = nde_kv_parse(params);
	gchar *full = g_canonicalize_filename(flis, NULL), *dir = g_path_get_dirname(full);
	for (guint f = 0; f < G_N_ELEMENTS(file_params); f++) {
		const char *path = file_param(kv, f);
		if (!path || !g_path_is_absolute(path))
			continue;
		gchar *of = g_path_get_dirname(path);
		gchar *name = g_path_get_basename(path), *beside = g_build_filename(dir, name, NULL);
		/* or it was moved together with the image since it was recorded */
		if (same_folder(dir, of) || (!g_file_test(path, G_FILE_TEST_EXISTS) &&
				file_matches(beside, kv, f)))
			out = params_with_file(out, f, name);
		g_free(beside);
		g_free(name);
		g_free(of);
	}
	g_free(dir);
	g_free(full);
	g_hash_table_unref(kv);
	return out;
}

gchar *nde_operand_from_file(gchar *params, const char *flis) {
	if (!may_name_a_file(params))
		return params;
	GHashTable *kv = nde_kv_parse(params);
	gchar *full = g_canonicalize_filename(flis, NULL), *dir = g_path_get_dirname(full);
	for (guint f = 0; f < G_N_ELEMENTS(file_params); f++) {
		const char *path = file_param(kv, f);
		if (!path || !*path || strpbrk(path, "/\\"))
			continue;
		gchar *beside = g_build_filename(dir, path, NULL);
		params = params_with_file(params, f, beside);
		g_free(beside);
	}
	g_free(dir);
	g_free(full);
	g_hash_table_unref(kv);
	return params;
}

gchar *nde_operand_resolve(const char *params, gchar **err) {
	GHashTable *kv = nde_kv_parse(params);
	const char *path = nde_kv_get_str(kv, "operand_path");
	gchar *resolved = NULL;
	if (!path || !*path || operand_matches(path, kv)) {
		resolved = g_strdup(params ? params : "");
	} else {
		/* the folder of the image was moved */
		if (com.uniq && com.uniq->filename) {
			gchar *dir = g_path_get_dirname(com.uniq->filename);
			gchar *name = g_path_get_basename(path);
			gchar *beside = g_build_filename(dir, name, NULL);
			if (operand_matches(beside, kv)) {
				/* the last one of a name counts */
				GString *found = g_string_new(params);
				nde_kv_add_str(found, "operand_path", beside);
				resolved = nde_kv_end(found);
			}
			g_free(beside);
			g_free(name);
			g_free(dir);
		}
		if (!resolved)
			*err = g_strdup_printf(_("operand file missing or changed: %s"), path);
	}
	g_hash_table_unref(kv);
	return resolved;
}

void nde_kv_add_operand(GString *kv, const char *path) {
	/* Commands take names without extension: record the file that is read. */
	image_type type;
	char *real = NULL;
	if (path && *path && !stat_file(path, &type, &real) && real && *real)
		path = real;
	/* The working folder may be another one when the step is repeated */
	gchar *full = path && *path ? g_canonicalize_filename(path, NULL) : g_strdup("");
	nde_kv_add_str(kv, "operand_path", full);
	g_free(full);
	GStatBuf st;
	guint64 value;
	if (path && *path && !g_stat(path, &st) && siril_xxh64_file(path, &value)) {
		gchar *hex = g_strdup_printf("%016" G_GINT64_MODIFIER "x", value);
		nde_kv_add_str(kv, "operand_xxh64", hex);
		nde_kv_add_int(kv, "operand_size", st.st_size);
		g_free(hex);
	}
	free(real);
}

const char *nde_operand_get(GHashTable *kv) {
	const char *path = nde_kv_get_str(kv, "operand_path");
	return path && *path ? path : NULL;
}
