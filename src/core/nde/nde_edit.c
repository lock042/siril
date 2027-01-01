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
 * NDE history editing: amend, delete, reorder, and undoing a composite.
 *
 * An edit changes what the log says, replays the item from a restart point to
 * get the pixels the new log describes, commits both, and then chases down
 * everything that was derived from the old ones.  The replay itself is
 * nde_replay.c's; what is here is deciding what to replay, committing the
 * result, and the cascade.
 */

#include <math.h>

#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/fits_region.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_snapstore.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/single_image.h"

static void cascade_joint_targets(GArray *targets);
#include "core/nde/nde_replay_internal.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/siril_pythonmodule.h"

static void cascade_joint_targets(GArray *targets);

/* ======================================================================= */
/* Amend-and-replay commit machinery                                       */
/* ======================================================================= */

/* Find the LATEST usable cached restart for an edit of
 * record @edit_id on the (trial) @chain, at-or-before the edit boundary.
 * Candidate states for restarting at member index j (state embodying
 * members [0..j-1]) are PRE(boundary id) and POST(members[j-1].id); for a
 * DELETE, PRE-states of members positioned after the deleted record embody
 * the deleted op and are invalid — bounding the j==e candidate by @edit_id
 * itself (its own PRE) covers both edit kinds.  Falls back to the chain's
 * restart (barrier checkpoint or baseline) at tail_start.
 * Returns the restart state (caller owns) and *start_idx, or NULL+@err. */
nde_state *nde_edit_restart_state(const nde_chain *chain, guint e,
                                  gint64 boundary_pre_id,
                                  guint *start_idx, gchar **err) {
	/* @e is the POSITIONAL edit boundary in @chain (callers know it: the
	 * amended member's index, the deleted member's former index, or the
	 * earliest affected index of a reorder).  Position, not id — after a
	 * committed reorder chain member ids are no longer monotonic in array
	 * order.  @boundary_pre_id is the id whose PRE-state marks boundary e
	 * (the edit record itself for amend/delete; the first affected member
	 * of the ORIGINAL order for a reorder). */
	for (guint j = e; j > chain->tail_start; j--) {
		gint64 pre_id = (j == e) ? boundary_pre_id :
				((const nde_record *)g_ptr_array_index(chain->records, j))->record_id;
		nde_state *state = nde_snapstore_lookup(chain->item_id, pre_id, FALSE);
		if (!state) {
			const nde_record *prev = g_ptr_array_index(chain->records, j - 1);
			state = nde_snapstore_lookup(chain->item_id, prev->record_id, TRUE);
		}
		if (state) {
			/* A cached entry is a whole value, position included, so a chain
			 * that moves the layer can restart from one — it could not while
			 * the cache held pixels alone and geometry had nothing to anchor
			 * to.  But only from one that DOES say where the layer was: undo's
			 * PRE-states carry no position, and neither does anything
			 * deposited before this chain gained a geometry member.  Restarting
			 * from those would anchor the moves that follow to the baseline
			 * position, which is where the layer was before the FIRST op, not
			 * before this one.  Keep looking further back. */
			if (chain->has_geometry && !state->has_pos) {
				nde_state_free(state);
				continue;
			}
			*start_idx = j;
			return state;
		}
	}
	/* Fall back to the restart point. */
	nde_state *start = nde_replay_chain_restart_state(chain, err);
	if (!start && *err)
		return NULL;
	*start_idx = chain->tail_start;
	return start;
}

/* ---- reverse invalidation --------------------------------
 * An input pin points one way, from consumer to source, because that is the
 * direction provenance is captured in.  Propagation runs the other way: when
 * a source changes, everything pinned to it is stale.  There is no reverse
 * index to maintain — the pins are few and the log is short, so the consumers
 * are found by scanning it, which cannot go out of date.                    */

gint nde_chain_recompute_start(const nde_chain *chain) {
	if (chain->replayable)
		return 0;
	if (!chain->tail_replayable || !chain->tail_start)
		return -1;
	const nde_record *barrier = g_ptr_array_index(chain->records, chain->tail_start - 1);
	return nde_trial_keeps_steps_until(chain->item_id, barrier->record_id) ? (gint)chain->tail_start : -1;
}

gboolean nde_commit_result(gint item_id, nde_state *result) {
	fits *target = nde_edit_target_fits(item_id);
	if (target) {
		gboolean quiesced = nde_commit_lock(target);
		nde_commit_pixels(target, result->pix);
		nde_commit_unlock(target, quiesced);
		nde_trial_install_masks(item_id, result->pix);
		nde_commit_drop_masks(item_id, target, result->pix);
		nde_commit_restore_metadata(item_id, target, result->pix);
		nde_commit_layer_position(item_id, result);
		invalidate_stats_from_fit(target);
	}
	nde_state_free(result);
	return target != NULL;
}

/* Why the images that depend on the edited one cannot be calculated.  While looking
 * ahead (nde_trial.h) the first failure ends it. */
static gchar *ahead_error = NULL;
static gboolean cascade_reanchors = FALSE;

/* The end of looking ahead: TRUE if all could be calculated */
static gboolean end_look_ahead(nde_trial *t, gchar **err) {
	nde_trial_looked_ahead(t);
	const gboolean ok = !ahead_error;
	if (ok)
		return TRUE;
	g_free(*err);
	*err = g_strdup_printf(_("an image that depends on this one cannot be calculated again: %s"), ahead_error);
	g_clear_pointer(&ahead_error, g_free);
	return FALSE;
}

/* Recompute an item's pixels from its (unchanged) log and commit them.  For
 * when something the item DEPENDS ON changed: the log is already right, only
 * the pixels are stale.  They are calculated while looking ahead, before the edit is
 * committed, and only put in place afterwards. */
static gboolean recompute_item(gint item_id, gchar **err) {
	const gboolean ahead = nde_trial_looks_ahead();
	nde_state *ready = NULL;
	if (ahead && (ahead_error || nde_trial_has_result(item_id, cascade_reanchors)))
		return !ahead_error;
	if (!ahead && nde_trial_take_result(item_id, &ready)) {
		if (!ready || nde_commit_result(item_id, ready))
			return TRUE;
		*err = g_strdup(_("the target layer no longer exists"));
		return FALSE;
	}
	nde_chain *chain = nde_chain_build(item_id);
	const gint start_at = nde_chain_recompute_start(chain);
	if (start_at < 0) {
		GString *m = g_string_new(chain->reasons->len ? NULL : _("a later step of it is opaque"));
		for (guint i = 0; i < chain->reasons->len; i++) {
			if (i)
				g_string_append(m, "; ");
			g_string_append(m, g_ptr_array_index(chain->reasons, i));
		}
		*err = g_string_free(m, FALSE);
		nde_chain_free(chain);
		return FALSE;
	}
	const guint from = (guint)start_at;
	/* An item born of a merge or flatten has no baseline: its first record IS
	 * its origin, and the replay starts by rendering that composite's inputs
	 * (nde_chain_replay does the same). */
	nde_state *start = from ? nde_replay_chain_restart_state(chain, err)
	                 : chain->from_composite ? NULL : nde_checkpoint_baseline_get(item_id);
	if (!start && (from || !chain->from_composite)) {
		if (!*err)
			*err = g_strdup(_("failed to load the baseline checkpoint"));
		if (ahead)
			ahead_error = g_strdup(*err);
		nde_chain_free(chain);
		return FALSE;
	}
	if (ahead) {
		nde_trial_forget_states(item_id);
		nde_trial_keep_result(item_id, NULL, FALSE);
	}
	nde_replay_arm_position(start, chain, from);
	nde_snapstore_invalidate_from(item_id, 0);
	nde_state *result = nde_replay_apply_records(start, chain, from,
	                                             chain->records->len, err);
	nde_replay_settle_position(result, chain, chain->records->len, 0);
	nde_chain_free(chain);
	if (ahead && result)
		nde_trial_keep_result(item_id, result, cascade_reanchors);
	else if (ahead)
		ahead_error = g_strdup(*err ? *err : "?");
	if (!result || ahead)
		return result != NULL;

	if (nde_commit_result(item_id, result))
		return TRUE;
	*err = g_strdup(_("the target layer no longer exists"));
	return FALSE;
}

/* Does the result of the merge @rec depend on this item? */
static gboolean merges_item(const nde_record *rec, gint item_id) {
	const nde_pin *pin = nde_record_input_by_item(rec, item_id);
	return pin && !nde_pin_is_kept_mask(pin);
}

/* TRUE when @item_id names nothing in the document any more but IS still an
 * input to a composite — a RETAINED INPUT.  Its records are
 * live and editable; what an edit to them recomputes is not its own value,
 * which has nowhere to go, but every composite downstream of it.
 *
 * "Names nothing" rather than "has no layer": a layer consumed by a composite
 * takes its layer mask with it, and that mask item is retained on exactly the
 * same terms — the composite pins it too. */
gboolean nde_item_is_retained_input(gint item_id) {
	if (item_id < 0 || flis_item_lookup(item_id, NULL) != FLIS_ITEM_NONE)
		return FALSE;
	GPtrArray *live = nde_history_snapshot(NULL);
	gboolean found = FALSE;
	for (guint i = 0; !found && live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (!nde_composite_record_replayable(rec))
			continue;
		/* The composite's own target still has a layer to commit into, so it
		 * is not what makes an input retained. */
		found = rec->target_item_id != item_id && merges_item(rec, item_id);
	}
	if (live)
		g_ptr_array_unref(live);
	return found;
}

/* Propagate a change to @item_id across composite edges: recompute every item
 * whose chain composites it in.  Unlike the mask cascade there is no stored
 * copy to refresh first — a composite resolves its inputs by replay, so the
 * consumer's own recompute picks the new state up (nde_composite.h).  A
 * consumer that cannot be recomputed is named rather than left silently
 * stale. */
static void cascade_composite_consumers(gint item_id) {
	GPtrArray *live = nde_history_snapshot(NULL);
	GHashTable *seen = g_hash_table_new(g_direct_hash, g_direct_equal);
	GQueue *frontier = g_queue_new();
	g_queue_push_tail(frontier, GINT_TO_POINTER(item_id));
	g_hash_table_add(seen, GINT_TO_POINTER(item_id));

	guint redone = 0;
	while (!g_queue_is_empty(frontier)) {
		gint src = GPOINTER_TO_INT(g_queue_pop_head(frontier));
		for (guint i = 0; live && i < live->len; i++) {
			const nde_record *rec = g_ptr_array_index(live, i);
			if (rec->target_item_id == src ||
			    !nde_composite_record_replayable(rec) ||
			    !merges_item(rec, src))
				continue;
			gint consumer = rec->target_item_id;
			if (!g_hash_table_add(seen, GINT_TO_POINTER(consumer)))
				continue;
			/* The composite reads its inputs by replay, so anything cached for
			 * the consumer at or after this record describes the OLD input. */
			nde_trial_forget_states(consumer);
			/* A consumer that was itself composited away has no layer to commit
			 * into: nothing shows its pixels, and what has to be recomputed is
			 * whatever consumed IT.  Merging a group is exactly this — a run of
			 * merge-downs, each one's survivor consumed by the next. */
			if (nde_item_is_retained_input(consumer)) {
				g_queue_push_tail(frontier, GINT_TO_POINTER(consumer));
				continue;
			}
			gchar *cerr = NULL;
			if (recompute_item(consumer, &cerr)) {
				redone++;
			} else if (!nde_trial_looks_ahead()) {
				siril_log_warning(_("The layer this was merged into could not be recomputed, so it still shows the old result: %s\n"),
				                  cerr ? cerr : "?");
			}
			g_free(cerr);
		}
	}
	g_queue_free(frontier);
	g_hash_table_destroy(seen);
	if (live)
		g_ptr_array_unref(live);
	if (redone && !nde_trial_looks_ahead()) {
		gui_iface.flis_invalidate_composite();
		siril_log_info(_("Change applied to %u merged image(s)\n"), redone);
	}
}

/* Delete @record_id, the one step that built the layer mask @mask_item, when a
 * composite is the only thing still holding that mask.  There is no mask left
 * to commit anywhere, so what changes is the composites: each stops applying
 * it, and each is recomputed.
 *
 * The stored copy needs no explicit drop — it lives at the deleted record's
 * own coordinate, so nde_history_delete takes it with the record. */
static gboolean delete_retained_mask(gint64 record_id, gint mask_item, gchar **err) {
	GArray *layers = g_array_new(FALSE, FALSE, sizeof(gint));   /* masked inputs */
	GArray *merges = g_array_new(FALSE, FALSE, sizeof(gint64));
	GPtrArray *names = g_ptr_array_new_with_free_func(g_free);
	GPtrArray *live = nde_history_snapshot(NULL);
	nde_trial *t = nde_trial_new(0);
	nde_trial_delete(t, record_id);
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (!nde_composite_is_op(rec->op_id) ||
		    !nde_record_input_by_item(rec, mask_item))
			continue;
		nde_composite_state *st = nde_composite_state_parse(rec->params);
		if (!st)
			continue;
		for (guint k = 0; k < st->inputs->len; k++) {
			const nde_composite_input *in =
					&g_array_index(st->inputs, nde_composite_input, k);
			if (in->mask_item_id != mask_item)
				continue;
			nde_trial_merge_has_no_mask(t, rec->record_id, mask_item);
			g_array_append_val(merges, rec->record_id);
			g_ptr_array_add(names, g_strdup(in->name ? in->name : "?"));
			g_array_append_val(layers, in->item_id);
		}
		nde_composite_state_free(st);
	}
	if (live)
		g_ptr_array_unref(live);

	/* Recompute through the LAYER the mask was applied to: that is the pin the
	 * composites still carry, and it reaches the retained and transitive cases
	 * the same way any other upstream change does. */
	nde_trial_look_ahead(t, NULL);
	for (guint i = 0; i < layers->len; i++)
		cascade_composite_consumers(g_array_index(layers, gint, i));
	const gboolean ok = end_look_ahead(t, err) && nde_history_delete(record_id, err);
	if (ok) {
		for (guint i = 0; i < merges->len; i++)
			if (nde_history_drop_mask_input(g_array_index(merges, gint64, i), mask_item))
				siril_log_message(_("The layer mask no longer applies to '%s' in "
				                    "step %" G_GINT64_FORMAT "\n"),
				                  (const char *)g_ptr_array_index(names, i), g_array_index(merges, gint64, i));
		nde_trial_installs_results(t);
		for (guint i = 0; i < layers->len; i++)
			cascade_composite_consumers(g_array_index(layers, gint, i));
	}
	nde_trial_free(t);
	g_array_free(layers, TRUE);
	g_array_free(merges, TRUE);
	g_ptr_array_unref(names);
	if (ok)
		nde_edit_finish(NULL, _("Edit history updated"));
	return ok;
}

/* A removed layer whose history other layers still need: it has no pixels to change */
static gboolean is_removed(gint item_id) {
	return item_id >= 0 && flis_item_lookup(item_id, NULL) == FLIS_ITEM_NONE && !nde_item_is_retained_input(item_id);
}

/* The steps of other images that ran through a mask which is another one now
 * (nde_trial.h): recompute these images, and what uses them.  @done was already
 * recomputed. */
static void cascade_stale_masks(nde_trial *t, gint done) {
	gint *items;
	const guint n = nde_trial_stale_items(t, &items);
	guint redone = 0;
	for (guint i = 0; i < n; i++) {
		if (items[i] == done || is_removed(items[i]))
			continue;
		/* A consumer that was itself composited away has no pixels of its own
		 * to write; what shows the change is whatever consumed IT. */
		if (nde_item_is_retained_input(items[i])) {
			nde_trial_forget_states(items[i]);
			cascade_composite_consumers(items[i]);
			continue;
		}
		gchar *err = NULL;
		if (recompute_item(items[i], &err)) {
			redone++;
			cascade_composite_consumers(items[i]);
			/* The host's pixels changed, so a joint record it participates
			 * in derives new factors for its siblings (nde_joint.h). */
			GArray *jt = nde_edit_joint_targets(items[i], 0, FALSE);
			cascade_joint_targets(jt);
			g_array_unref(jt);
		} else if (!nde_trial_looks_ahead()) {
			siril_log_warning(_("Item %d used this mask but could not be recomputed, so it still shows the old result: %s\n"),
			                  items[i], err ? err : "?");
		}
		g_free(err);
	}
	if (redone && !nde_trial_looks_ahead())
		siril_log_info(_("Mask change applied to %u image(s)\n"), redone);
}

/* ---- joint-record cascade (nde_joint.h) ---------------------------------
 * A joint record scales EVERY participant from one shared analysis, so a
 * change to any participant — its pixels upstream of the record, or its tint
 * — changes what the record derives for all the OTHERS.  The cascade
 * recomputes them from their (unchanged) logs: the factors come from the
 * generation cache, so however many layers replay, the analysis runs once.
 *
 * Collection happens BEFORE the log commit (the edited record's position is
 * still measurable, and a deleted joint record's participants are still
 * readable), execution AFTER it (the recomputes must read the amended log).*/

/* Every OTHER participant of every live joint record naming @item_id at or
 * after @from_record_id's log position, closed transitively over joint edges
 * (a rescaled sibling may itself feed a later joint record).  A
 * @from_record_id of 0 — or one the log no longer holds — means "anywhere".
 * @include_self additionally lists @item_id itself when a qualifying record
 * names it: for the compositing-state (tint) edits, whose cheap path never
 * replays the item's own chain, though the joint member on it now derives a
 * different factor.  Caller g_array_unref()s. */
GArray *nde_edit_joint_targets(gint item_id, gint64 from_record_id,
                                     gboolean include_self) {
	GArray *out = g_array_new(FALSE, FALSE, sizeof(gint));
	GPtrArray *live = nde_history_snapshot(NULL);
	if (!live)
		return out;
	gint from_pos = -1;
	if (from_record_id) {
		for (guint i = 0; i < live->len; i++) {
			const nde_record *r = g_ptr_array_index(live, i);
			if (r->record_id == from_record_id) {
				from_pos = (gint)i;
				break;
			}
		}
	}
	GHashTable *seen = g_hash_table_new(g_direct_hash, g_direct_equal);
	GQueue *frontier = g_queue_new();
	g_hash_table_add(seen, GINT_TO_POINTER(item_id));
	g_queue_push_tail(frontier, GINT_TO_POINTER(item_id));
	gboolean self_named = FALSE;
	while (!g_queue_is_empty(frontier)) {
		gint src = GPOINTER_TO_INT(g_queue_pop_head(frontier));
		for (guint i = 0; i < live->len; i++) {
			const nde_record *rec = g_ptr_array_index(live, i);
			if (!nde_joint_is_op(rec->op_id))
				continue;
			/* The positional filter applies only to the edited item: a joint
			 * record BEFORE the edit read a prefix the edit does not touch.
			 * Propagated items carry no position — their whole value moved. */
			if (src == item_id && from_pos >= 0 && (gint)i < from_pos)
				continue;
			if (!nde_record_writes_item(rec, src))
				continue;
			if (src == item_id)
				self_named = TRUE;
			guint n = 0;
			gint *parts = nde_joint_record_participants(rec, &n);
			for (guint k = 0; parts && k < n; k++) {
				if (parts[k] == src)
					continue;
				if (!g_hash_table_add(seen, GINT_TO_POINTER(parts[k])))
					continue;
				g_array_append_val(out, parts[k]);
				g_queue_push_tail(frontier, GINT_TO_POINTER(parts[k]));
			}
			g_free(parts);
		}
	}
	if (include_self && self_named)
		g_array_append_val(out, item_id);
	g_queue_free(frontier);
	g_hash_table_destroy(seen);
	g_ptr_array_unref(live);
	return out;
}

/* Can the joint records from number @from of the history on that write one of @items
 * still be calculated?  Asked in the trial history, before the edit is committed: the
 * recomputation of their layers would fail afterwards. */
static gboolean joint_steps_work(const GArray *items, guint from, gchar **err) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gboolean ok = TRUE;
	for (guint i = from; log && i < log->len && ok; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (!nde_joint_is_op(rec->op_id) || nde_joint_is_geometric_op(rec->op_id))
			continue;
		gboolean concerned = FALSE;
		for (guint k = 0; k < items->len && !concerned; k++)
			concerned = nde_record_writes_item(rec, g_array_index(items, gint, k));
		if (!concerned)
			continue;
		double *a = NULL, *b = NULL;
		ok = nde_joint_factors(rec, NULL, 0, &a, &b, err);
		g_free(a);
		g_free(b);
	}
	if (log)
		g_ptr_array_unref(log);
	return ok;
}

static guint position_in_history(gint64 record_id) {
	GPtrArray *log = record_id ? nde_history_snapshot(NULL) : NULL;
	guint i = 0;
	while (log && i < log->len && ((nde_record *)g_ptr_array_index(log, i))->record_id != record_id)
		i++;
	if (log)
		g_ptr_array_unref(log);
	return i;
}

/* A subset amend ADDS participants the pre-commit collection could not see
 * (they were not named by any live record then): merge a post-commit
 * collection into @targets, deduplicated. */
static void joint_merge_post_commit_targets(GArray *targets, gint item_id,
                                            gint64 record_id) {
	GArray *fresh = nde_edit_joint_targets(item_id, record_id, FALSE);
	for (guint i = 0; i < fresh->len; i++) {
		gint p = g_array_index(fresh, gint, i);
		gboolean seen = FALSE;
		for (guint j = 0; j < targets->len && !seen; j++)
			seen = g_array_index(targets, gint, j) == p;
		if (!seen)
			g_array_append_val(targets, p);
	}
	g_array_unref(fresh);
}

/* Guard against mutual recursion: a recomputed participant's derived-mask
 * and composite cascades can wind back into another joint cascade, and the
 * generation cache already guarantees a nested pass would derive the same
 * factors — so a nested cascade recomputes nothing new and is skipped. */
static gboolean joint_cascading = FALSE;

static void cascade_joint_targets(GArray *targets) {
	if (!targets || !targets->len || joint_cascading)
		return;
	joint_cascading = TRUE;
	guint redone = 0;
	for (guint i = 0; i < targets->len; i++) {
		gint p = g_array_index(targets, gint, i);
		/* Everything cached for the participant may embody the old factor. */
		nde_trial_forget_states(p);
		if (is_removed(p))
			continue;
		if (nde_item_is_retained_input(p)) {
			cascade_composite_consumers(p);
			redone++;
			continue;
		}
		gchar *cerr = NULL;
		if (recompute_item(p, &cerr)) {
			redone++;
			cascade_composite_consumers(p);
		} else if (!nde_trial_looks_ahead()) {
			siril_log_warning(_("A jointly calibrated layer could not be recomputed, so it still shows the old scaling: %s\n"),
			                  cerr ? cerr : "?");
		}
		g_free(cerr);
	}
	joint_cascading = FALSE;
	if (redone && !nde_trial_looks_ahead()) {
		gui_iface.flis_invalidate_composite();
		siril_log_info(_("Change applied to %u jointly calibrated layer(s)\n"), redone);
	}
}

/* The items @rec writes, added to @items */
static void add_written_items(GHashTable *items, const nde_record *rec) {
	g_hash_table_add(items, GINT_TO_POINTER(rec->target_item_id));
	for (guint i = 0; rec->outputs && i < rec->outputs->len; i++)
		g_hash_table_add(items, GINT_TO_POINTER(((const nde_pin *)g_ptr_array_index(rec->outputs, i))->item_id));
}

static gboolean uses_an_item(GHashTable *items, const nde_record *rec) {
	if (g_hash_table_contains(items, GINT_TO_POINTER(rec->target_item_id)))
		return TRUE;
	for (guint i = 0; rec->outputs && i < rec->outputs->len; i++)
		if (g_hash_table_contains(items, GINT_TO_POINTER(((const nde_pin *)g_ptr_array_index(rec->outputs, i))->item_id)))
			return TRUE;
	for (guint i = 0; rec->inputs && i < rec->inputs->len; i++)
		if (g_hash_table_contains(items, GINT_TO_POINTER(((const nde_pin *)g_ptr_array_index(rec->inputs, i))->item_id)))
			return TRUE;
	return FALSE;
}

gboolean nde_edit_refused_by_lock(gint64 record_id, gint64 other_id) {
	GPtrArray *live = is_current_image_flis() ? nde_history_snapshot(NULL) : NULL;
	if (!live)
		return FALSE;
	/* The items that get another value: what the step writes, and what later
	 * steps make of it */
	GHashTable *changed = g_hash_table_new(g_direct_hash, g_direct_equal);
	gboolean pixels = TRUE, copies = TRUE;
	guint first = live->len;
	for (guint i = 0; i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id == record_id) {
			add_written_items(changed, rec);
			/* a calibration of several layers depends on their tint only */
			pixels = !nde_compositing_is_op(rec->op_id) || !g_strcmp0(rec->op_id, "layer.set_tint");
			/* what a duplicate starts from has no such properties */
			copies = !nde_compositing_is_op(rec->op_id);
		}
		if (rec->record_id == record_id || (other_id && rec->record_id == other_id))
			first = MIN(first, i);
	}
	for (guint i = first; i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (!uses_an_item(changed, rec) || (!pixels && nde_joint_is_op(rec->op_id))
				|| (!copies && nde_duplicate_source(rec)))
			continue;
		copies = copies || nde_joint_is_op(rec->op_id);
		add_written_items(changed, rec);
	}
	gboolean refused = FALSE;
	GHashTableIter it;
	gpointer id;
	g_hash_table_iter_init(&it, changed);
	while (!refused && g_hash_table_iter_next(&it, &id, NULL)) {
		flis_layer_t *lay = NULL;
		flis_item_lookup(GPOINTER_TO_INT(id), &lay);
		refused = flis_lock_refuses_op(lay, _("Editing the history"));
	}
	g_hash_table_destroy(changed);
	g_ptr_array_unref(live);
	return refused;
}

/* The linked duplicates that the edit @t changed: put them in place, before
 * anything that uses them is calculated, and then do this too */
static void cascade_copies(nde_trial *t) {
	if (!nde_trial_looks_ahead())
		nde_trial_commit_copies(t);
	guint n = 0;
	for (gint item; (item = nde_trial_copy(t, n)); n++) {
		cascade_composite_consumers(item);
		GArray *jt = nde_edit_joint_targets(item, 0, FALSE);
		cascade_joint_targets(jt);
		g_array_unref(jt);
	}
	if (n && !nde_trial_looks_ahead()) {
		gui_iface.flis_invalidate_composite();
		siril_log_info(_("Change applied to %u linked duplicate(s)\n"), n);
	}
}

gboolean nde_follow_execute(nde_trial *t) {
	gchar *err = NULL;
	gboolean ok = nde_trial_prepare(t, &err);
	if (ok) {
		nde_trial_look_ahead(t, NULL);
		cascade_copies(t);
		ok = end_look_ahead(t, &err);
	}
	if (ok) {
		nde_trial_commit(t);
		nde_trial_installs_results(t);
		cascade_copies(t);
		nde_trial_install_other_masks(t);
		nde_trial_separate_unknown(t);
	} else {
		siril_log_error("%s\n", err);
		nde_trial_separate_copies(t);
	}
	nde_trial_put_own_masks(t);
	g_free(err);
	nde_trial_free(t);
	return ok;
}

/* ---- the shared tail of every history edit ------------------------------ */
/*
 * An edit that changed @item_id's pixels has these consequences, and they are
 * taken in this order because each reads the results of the one before:
 *
 *   0. the linked duplicates that start from its pixels, or from those of an item
 *      that depends on them, are put in place (@t has them already),
 *   1. images with steps that ran through a mask which the edit changed are
 *      recomputed (@t has the masks already),
 *   2. composites that CONSUMED the item are recomputed (they resolve their
 *      inputs by replay, so this picks the new pixels up),
 *   3. joint records the item participates in re-derive their siblings'
 *      factors (its contribution changed).
 *
 * @joint_targets is collected before the
 * commit too — the participants of a deleted joint record are gone from the
 * log afterwards — and stays the caller's to free.
 *
 * Runs twice.  nde_look_ahead() does it BEFORE the pixel and log commits, in the new
 * history that is not there yet: it only calculates the images, and if one cannot be
 * calculated, for lack of memory for instance, the edit is refused and nothing has changed.
 * nde_cascade_from() runs after the commits and puts them in place.  An image whose later
 * steps are opaque is an exception: it is known before that it cannot follow, and it stays as it
 * is with a warning.
 */
static void recompute_dependents(gint item_id, nde_trial *t,
                                 GArray *joint_targets, gboolean joint_reanchor) {
	cascade_copies(t);
	cascade_stale_masks(t, item_id);
	cascade_composite_consumers(item_id);
	nde_replay_set_joint_reanchor(joint_reanchor);
	cascade_reanchors = joint_reanchor;
	cascade_joint_targets(joint_targets);
	cascade_reanchors = FALSE;
	nde_replay_set_joint_reanchor(FALSE);
}

/* The same for a step that changes properties of the layer only: @retained, it was merged */
static void recompute_after_compositing(gint item_id, gboolean retained, nde_trial *t, GArray *joint_targets) {
	if (retained)
		cascade_composite_consumers(item_id);
	if (joint_targets->len) {
		cascade_copies(t);
		cascade_stale_masks(t, 0);
	}
	cascade_joint_targets(joint_targets);
}

gboolean nde_look_ahead(gint item_id, nde_trial *t, const nde_state *result,
                        GArray *joint_targets, gboolean joint_reanchor, gchar **err) {
	nde_trial_look_ahead(t, result);
	recompute_dependents(item_id, t, joint_targets, joint_reanchor);
	return end_look_ahead(t, err);
}

void nde_cascade_from(gint item_id, nde_trial *t,
                         GArray *joint_targets, gboolean joint_reanchor) {
	nde_trial_installs_results(t);
	recompute_dependents(item_id, t, joint_targets, joint_reanchor);
	nde_trial_install_other_masks(t);
	nde_trial_settle_canvas(t);
}

/* Commit a replayed value: pixels first, then the log, and put the pixels back
 * if the log refuses.  @log_commit is what the caller's kind of edit does to
 * the history — amend, delete, reorder — or NULL when the log already says
 * what these pixels are (an insertion's records are written as they run).
 *
 * On failure nothing is changed and @err is set.  Success leaves the cascade
 * (nde_cascade_from) and the display (nde_edit_finish) to the caller, because what to
 * cascade was collected before the commit and what to say afterwards differs.
 */
gboolean nde_commit_replayed(nde_commit_ctx *c,
                                gboolean (*log_commit)(gpointer, gchar **),
                                gpointer log_user, gchar **err) {
	if (c->retained) {
		/* A retained input has no layer to swap into: the replay was run to
		 * prove the edited chain still applies, and its pixels are an
		 * intermediate value only the composite consumes.  Commit the log and
		 * let the cascade recompute the consumers — they resolve this item by
		 * replaying it again, now from the amended log. */
		g_clear_pointer(&c->result, nde_state_free);
		if (log_commit && !log_commit(log_user, err))
			return FALSE;
		nde_trial_commit(c->trial);
		return TRUE;
	}
	if (!c->target) {
		*err = g_strdup(_("the record's target layer no longer exists"));
		g_clear_pointer(&c->result, nde_state_free);
		return FALSE;
	}

	/* Atomic commit: swap pixels, then the log.  `result` holds the OLD
	 * pixels after the swap, so a log-commit failure can restore them. */
	gboolean quiesced = nde_commit_lock(c->target);
	nde_commit_pixels(c->target, c->result->pix);
	nde_commit_unlock(c->target, quiesced);

	if (log_commit && !log_commit(log_user, err)) {
		/* Should be unreachable (everything was validated, we own the
		 * slot); restore the old pixels so nothing is half-committed. */
		quiesced = nde_commit_lock(c->target);
		nde_commit_pixels(c->target, c->result->pix);
		nde_commit_unlock(c->target, quiesced);
		g_clear_pointer(&c->result, nde_state_free);
		return FALSE;
	}
	nde_trial_commit(c->trial);
	nde_trial_install_masks(c->item_id, c->result->pix);
	nde_commit_drop_masks(c->item_id, c->target, c->result->pix);
	nde_commit_restore_metadata(c->item_id, c->target, c->result->pix);
	nde_commit_layer_position(c->item_id, c->result);
	g_clear_pointer(&c->result, nde_state_free);   /* pre-edit pixels — superseded */
	return TRUE;
}

/* Why a history edit is refused right now.  Both modes install a synthesized
 * state over the target's real pixels, so a second edit would compute against
 * something that is not the committed image. */
static const char *edit_in_progress_reason(void) {
	return nde_edit_at_active() ?
			_("an insertion point is open — finish or cancel it first") :
			_("another history step is being edited — close its dialog first");
}

gchar *nde_edit_refused_stale(void) {
	return nde_history_is_stale() ?
			g_strdup(_("the image was modified outside the recorded history, which does not lead to these pixels any more")) : NULL;
}

/* The log change an amend or a delete makes: they differ only in whether there
 * are new params to write, so both edits carry one of these to nde_commit_replayed
 * rather than repeating the choice at every commit point. */
typedef struct {
	gint64       record_id;
	const gchar *new_params;   /* NULL = delete */
	gboolean     serialized;   /* see nde_history_amend() */
} edit_log_change;

static gboolean edit_log_commit(gpointer user, gchar **err) {
	const edit_log_change *l = user;
	return l->new_params ? nde_history_amend(l->record_id, l->new_params, l->serialized, err)
	                     : nde_history_delete(l->record_id, err);
}

/* @new_params of a binning with the setting that the step was made with, if they
 * do not say another one: it is no parameter of the command (heap string) */
static gchar *carry_binning_setting(const nde_record *rec, const gchar *new_params) {
	static const char key[] = "keep_pixel_size";
	GHashTable *okv = nde_kv_parse(rec->params), *nkv = nde_kv_parse(new_params);
	gboolean keep;
	GString *kv = NULL;
	if (nde_kv_get_bool(okv, key, &keep) && !g_hash_table_contains(nkv, key)) {
		kv = g_string_new(new_params);
		nde_kv_add_bool(kv, key, keep);
	}
	g_hash_table_unref(okv);
	g_hash_table_unref(nkv);
	return kv ? g_string_free(kv, FALSE) : g_strdup(new_params);
}

/* Delete the step number @first of @log, which built the mask @mask_item from
 * nothing earlier.  The steps that change this mask have nothing to change then and
 * go with it, up to the next one that builds a mask.  What ran through the mask runs
 * without one (nde_trial_mask_is_gone()).  The same for the masks that linked
 * duplicates have from it. */
static gboolean delete_mask(GPtrArray *log, guint first, gint mask_item, gchar **err) {
	GArray *ids = g_array_new(FALSE, FALSE, sizeof(gint64)), *links = g_array_new(FALSE, FALSE, sizeof(gint64));
	nde_trial *trial = nde_trial_new(mask_item);
	GHashTable *gone = g_hash_table_new(g_direct_hash, g_direct_equal);  /* at this place of the history */
	g_hash_table_add(gone, GINT_TO_POINTER(mask_item));
	nde_trial_mask_is_gone(trial, mask_item);
	for (guint i = first; i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (nde_duplicate_source(rec)) {
			const gint copy = nde_duplicate_mask_item(rec, FALSE);
			const nde_pin *source = nde_duplicate_mask_source(rec, copy);
			if (!source || !g_hash_table_contains(gone, GINT_TO_POINTER(source->item_id)))
				continue;
			g_array_append_val(links, rec->record_id);
			nde_trial_copies_no_mask(trial, rec->record_id);
			nde_trial_mask_is_gone(trial, copy);
			g_hash_table_add(gone, GINT_TO_POINTER(copy));
			continue;
		}
		if (!g_hash_table_contains(gone, GINT_TO_POINTER(rec->target_item_id)))
			continue;
		if (i > first && nde_record_builds_a_mask(rec)) {
			g_hash_table_remove(gone, GINT_TO_POINTER(rec->target_item_id));
			continue;
		}
		g_array_append_val(ids, rec->record_id);
		nde_trial_delete(trial, rec->record_id);
	}
	g_hash_table_destroy(gone);
	gui_iface.set_progress(0.f, _("Recomputing edit history..."));
	gboolean ok = nde_trial_prepare(trial, err) && nde_look_ahead(mask_item, trial, NULL, NULL, FALSE, err);
	for (guint i = 0; ok && i < ids->len; i++)
		ok = nde_history_delete(g_array_index(ids, gint64, i), err);
	if (ok) {
		for (guint i = 0; i < links->len; i++)
			nde_history_drop_inputs(g_array_index(links, gint64, i), "source_pmask");
		nde_trial_commit(trial);
		nde_cascade_from(mask_item, trial, NULL, FALSE);
		if (ids->len > 1)
			siril_log_message(_("%u later steps that changed this mask were deleted with it\n"), ids->len - 1);
	}
	nde_trial_free(trial);
	g_array_unref(ids);
	g_array_unref(links);
	if (ok)
		nde_edit_finish(NULL, _("Edit history updated"));
	else
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
	return ok;
}

/* The number of the step @record_id in @log if there is no mask @mask_item before
 * it and it builds one, or -1 */
static gint origin_of_mask(GPtrArray *log, gint64 record_id, gint mask_item) {
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (nde_duplicate_mask_source(rec, mask_item))
			return -1;      /* the one of its source */
		if (rec->target_item_id == mask_item)
			return rec->record_id == record_id && nde_record_builds_a_mask(rec) ? (gint)i : -1;
	}
	return -1;
}

/* Also that of a linked duplicate of its layer */
static gboolean is_layer_mask(GPtrArray *log, gint item_id) {
	for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l; l = l->next)
		if (((flis_layer_t *)l->data)->lmask_item_id == item_id)
			return TRUE;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_pin *source = nde_duplicate_source(g_ptr_array_index(log, i)) ?
				nde_record_input(g_ptr_array_index(log, i), "source_lmask") : NULL;
		if (source && source->item_id == item_id &&
				is_layer_mask(log, nde_duplicate_mask_item(g_ptr_array_index(log, i), TRUE)))
			return TRUE;
	}
	return FALSE;
}

gboolean nde_edit_execute(gint64 record_id, const gchar *new_params, gboolean serialized, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	edit_log_change log_change = { record_id, new_params, serialized };

	if (nde_amend_preview_installed()) {
		*err = g_strdup(edit_in_progress_reason());
		return FALSE;
	}
	if ((*err = nde_edit_refused_stale()))
		return FALSE;
	nde_masks_settle();

	/* Locate the record among the LIVE records and pre-check it, for
	 * user-facing errors before any heavy work.  (nde_history_amend/delete
	 * re-validate under the mutex at commit time.) */
	gint item_id = 0;
	g_autofree gchar *comp_params = NULL;   /* new_params + the carried base */
	g_autofree gchar *bin_params = NULL;
	gboolean found = FALSE, is_compositing = FALSE, is_joint = FALSE;
	gboolean is_joint_geometry = FALSE;
	GPtrArray *live = nde_history_snapshot(NULL);
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id == record_id) {
			found = TRUE;
			item_id = rec->target_item_id;
			is_compositing = nde_compositing_is_op(rec->op_id);
			is_joint = nde_joint_is_op(rec->op_id);
			is_joint_geometry = nde_joint_is_geometric_op(rec->op_id);
			if (new_params && !g_strcmp0(rec->op_id, "geometry.binning"))
				log_change.new_params = new_params = bin_params =
					carry_binning_setting(rec, new_params);
			if (new_params && is_compositing) {
				/* The dialog builds the new params from scratch; the state
				 * the layer started in rides along (nde_compositing.h). */
				comp_params = nde_compositing_carry_base(rec->params, new_params);
				log_change.new_params = comp_params;
				/* These take the cheap path below and never reach the
				 * amend's own validation, so check the params here.  The
				 * registry knows how this family checks itself
				 * (nde_op_class.h). */
				gchar *why = NULL;
				if (!nde_op_class_params_valid(rec->op_id, rec->op_version,
				                               rec->params, new_params, &why))
					*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): %s"),
					                       record_id, rec->op_id, why ? why : "?");
				g_free(why);
			} else if (new_params && !nde_record_amendable(rec)) {
				/* Amend needs editable params.  DELETE does not: removing
				 * an opaque record is well-defined — the trial chain never
				 * replays the deleted step, so deleting the one opaque
				 * record in a chain regains editability around it. */
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is opaque and cannot be edited"),
				                       record_id, rec->op_id ? rec->op_id : "?");
			} else if (!new_params && !nde_record_deletable(rec)) {
				/* Structural (DOCUMENT scope) steps cannot resurrect what
				 * they destroyed or un-create a layer. */
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is a structural step and cannot be deleted"),
				                       record_id, rec->op_id ? rec->op_id : "?");
			} else if (!is_joint && nde_record_output_count(rec) > 1) {
				/* Everything below resolves ONE item and replays ONE chain.
				 * A record with several outputs would need all of them
				 * replayed and committed together or not at all, which is a
				 * larger change than the model this step landed — and one
				 * worth designing against a real operation rather than a
				 * hypothetical one.  Joint records already have their own
				 * working multi-participant edit path and keep it. */
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) produces more than one image; editing it is not supported yet"),
				                       record_id, rec->op_id ? rec->op_id : "?");
			}
			break;
		}
	}
	if (live)
		g_ptr_array_unref(live);
	if (!found) {
		*err = g_strdup_printf(_("no live record with id %" G_GINT64_FORMAT), record_id);
		return FALSE;
	}
	if (*err)
		return FALSE;

	/* Compositing-state edits take the cheap path: these records are inputs to
	 * the COMPOSITOR, not to any pixel chain, so there is nothing to replay —
	 * commit the log, re-fold the layer's properties, re-render.  No chain
	 * build (they are not members, so the freeze check below would reject them
	 * as "does not affect this image's pixels"), no pixel swap, no snapstore
	 * invalidation.  Undo is still flushed: the coupled props-only entries
	 * would redo the pre-edit value (nde_compositing.h). */
	const guint position = position_in_history(record_id);
	if (is_compositing) {
		if (item_id >= 0 && !flis_layer_get_by_id(item_id) && !nde_item_is_retained_input(item_id)) {
			*err = g_strdup(_("the record's target layer no longer exists"));
			return FALSE;
		}
		/* Collected while the edited record's position is still measurable:
		 * a tint edit changes what every joint record downstream of it
		 * derives, for ALL participants including this layer itself (whose
		 * own chain this cheap path never replays). */
		GArray *jt = nde_edit_joint_targets(item_id, record_id, TRUE);
		/* the masks made from the layers that a joint record calibrates, and
		 * whether these layers can be calculated again */
		nde_trial *t = nde_trial_new(0);
		if (new_params)
			nde_trial_amend(t, record_id, log_change.new_params, serialized);
		else
			nde_trial_delete(t, record_id);
		gboolean ok = !jt->len || nde_trial_prepare(t, err);
		/* a merged layer changes the steps of the merge, too */
		const gboolean retained = item_id >= 0 && !flis_layer_get_by_id(item_id);
		if (ok && (jt->len || retained)) {
			nde_joint_cache_invalidate();
			nde_trial_look_ahead(t, NULL);
			if (retained)
				nde_composite_refresh_input_state_in(nde_trial_log(t), item_id);
			ok = joint_steps_work(jt, position, err);
			if (ok)
				recompute_after_compositing(item_id, retained, t, jt);
			ok = end_look_ahead(t, err) && ok;
		}
		if (!ok) {
			nde_joint_cache_invalidate();
			nde_trial_free(t);
			g_array_unref(jt);
			return FALSE;
		}
		if (!edit_log_commit(&log_change, err)) {
			nde_joint_cache_invalidate();
			nde_trial_free(t);
			g_array_unref(jt);
			return FALSE;
		}
		if (retained) {
			/* The layer was consumed by a composite (flatten / merge), so
			 * there is nothing live to re-fold onto — but its recorded
			 * compositing state lives on inside the consuming composite's
			 * params, which is what the re-render reads.  Patch that from
			 * the amended log, then recompute every consumer: the edit
			 * flows through the composite boundary instead of failing
			 * with "the target layer no longer exists". */
			if (!nde_composite_refresh_input_state(item_id, err)) {
				nde_trial_free(t);
				g_array_unref(jt);
				return FALSE;
			}
		} else if (!nde_compositing_recompute(item_id, err)) {
			nde_trial_free(t);
			g_array_unref(jt);
			return FALSE;
		}
		if (jt->len) {
			nde_trial_commit(t);
			if (retained)
				nde_joint_cache_invalidate();
			else
				nde_joint_cache_renew();
		}
		nde_trial_installs_results(t);
		recompute_after_compositing(item_id, retained, t, jt);
		g_array_unref(jt);
		nde_trial_install_other_masks(t);
		nde_trial_free(t);
		undo_flush();
		gui_iface.set_progress(PROGRESS_DONE, _("Edit history updated"));
		return TRUE;
	}

	/* Position/freeze check on the CURRENT chain (barrier model):
	 * edits are permitted only in the editable tail — records strictly
	 * after the last freeze cause — plus the delete of the last barrier
	 * itself.  Everything earlier is hard-frozen: recomputing it would
	 * require recomputing a later opaque step, which is impossible. */
	nde_chain *pos = nde_chain_build(item_id);
	gint pos_idx = -1;
	for (guint i = 0; i < pos->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(pos->records, i);
		if (rec->record_id == record_id) {
			pos_idx = (gint)i;
			break;
		}
	}
	if (pos_idx < 0) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " does not affect this image's pixels"),
		                       record_id);
		nde_chain_free(pos);
		return FALSE;
	}
	gboolean in_tail = (guint)pos_idx >= pos->tail_start;
	gboolean is_last_barrier = !new_params && pos->tail_start > 0 &&
			(guint)pos_idx == pos->tail_start - 1 &&
			(g_array_index(pos->member_flags, guint8, pos_idx) & NDE_CHAIN_MEMBER_BARRIER);
	if (!in_tail && !is_last_barrier) {
		*err = nde_chain_lock_reason(pos, (guint)pos_idx);
		nde_chain_free(pos);
		return FALSE;
	}
	/* Deleting the ONE step a mask was built by would leave a mask item with no
	 * history to rebuild it from.  Caught here because the trial chain below is
	 * empty in that case, and an empty chain cannot be recognised as a mask's
	 * (that test reads the first member's op) — so it fell through to the image
	 * path and failed with "failed to load the baseline checkpoint", about an
	 * item the user never named. */
	guint own = 0;	/* not the geometry steps of the image */
	for (guint i = 0; i < pos->records->len; i++)
		own += ((nde_record *)g_ptr_array_index(pos->records, i))->target_item_id == item_id ||
				nde_duplicate_source(g_ptr_array_index(pos->records, i));
	if (!new_params && pos->is_mask && !nde_item_is_retained_input(item_id)) {
		GPtrArray *log = nde_history_snapshot(NULL);
		const gint first = is_layer_mask(log, item_id) ? -1 : origin_of_mask(log, record_id, item_id);
		const gboolean ok = first >= 0 && delete_mask(log, (guint)first, item_id, err);
		if (log)
			g_ptr_array_unref(log);
		if (first >= 0) {
			nde_chain_free(pos);
			return ok;
		}
	}
	if (!new_params && pos->is_mask && own == 1) {
		nde_chain_free(pos);
		/* A mask a composite kept a copy of: deleting the step that built it
		 * means those composites composite WITHOUT that mask, which is what
		 * deleting it asks for.  Recorded rather than inferred — the consumers
		 * lose the mask from their params, so the log says plainly that none
		 * applies instead of leaving an input pointing at an item with no
		 * history and hoping the replay reads that as "no mask" rather than
		 * "lost". */
		if (nde_item_is_retained_input(item_id))
			return delete_retained_mask(record_id, item_id, err);
		*err = g_strdup(_("this is the step that built the mask — remove the mask "
		                  "itself from the Layers panel instead of deleting it here"));
		return FALSE;
	}
	nde_chain_free(pos);

	/* A JOINT record is a member of EVERY participant's chain (nde_joint.h):
	 * editing it recomputes them all, so the freeze rule must hold on each —
	 * a later opaque step on ANY participant locks the record, not just one
	 * on the anchor's chain. */
	if (is_joint) {
		GPtrArray *jsnap = nde_history_snapshot(NULL);
		guint jn = 0;
		gint *jparts = NULL;
		gchar *jold_params = NULL;
		for (guint i = 0; jsnap && i < jsnap->len; i++) {
			const nde_record *r = g_ptr_array_index(jsnap, i);
			if (r->record_id == record_id) {
				jparts = nde_joint_record_participants(r, &jn);
				jold_params = g_strdup(r->params);
				break;
			}
		}
		if (jsnap)
			g_ptr_array_unref(jsnap);
		/* A SUBSET amend (participant list changed): the commit re-derives
		 * the pins (nde_history_amend), removed participants revert through
		 * the pre-commit cascade collection, added ones through a second
		 * post-commit pass.  Two rules first: the anchor must stay a
		 * participant (its chain hosts the record), and a brand-new
		 * participant needs a replay starting point — while it has no
		 * records its current pixels ARE its original state, so a baseline
		 * is taken from them now. */
		if (new_params && jparts &&
		    !nde_joint_params_same_participants(jold_params, new_params)) {
			guint nn = 0;
			gint *nparts = nde_joint_params_participants(new_params, &nn);
			gboolean anchor_kept = FALSE;
			for (guint k = 0; nparts && k < nn; k++)
				anchor_kept = anchor_kept || nparts[k] == item_id;
			if (!anchor_kept) {
				*err = nparts ?
					g_strdup(_("the layer this step is recorded on must stay a participant — delete the step and re-run the operation instead")) :
					g_strdup(_("the new parameters name no readable participant list"));
				g_free(nparts);
				g_free(jold_params);
				g_free(jparts);
				return FALSE;
			}
			for (guint k = 0; k < nn && !*err; k++) {
				gboolean was = FALSE;
				for (guint j = 0; j < jn; j++)
					was = was || jparts[j] == nparts[k];
				if (was)
					continue;
				flis_layer_t *lay = flis_layer_get_by_id(nparts[k]);
				if (!lay || !lay->fit) {
					*err = g_strdup_printf(_("layer %d cannot join this step — it is not in the document"),
					                       nparts[k]);
				} else {
					/* Pixel-CHAIN membership, not any record: a layer whose
					 * only history is compositing state (a tint) still shows
					 * its original pixels, and those are its baseline. */
					nde_chain *pc = nde_chain_build(nparts[k]);
					gboolean no_pixel_history = pc->records->len == 0;
					nde_chain_free(pc);
					nde_stored stored = { 0 };
					if (no_pixel_history && !nde_store_baseline(&stored, lay->fit, nparts[k]))
						*err = g_strdup_printf(_("the starting state of layer '%s' could not be stored: "
						                         "is there space in the swap folder?"),
						                       lay->layer_name ? lay->layer_name : "?");
					nde_stored_done(&stored);
				}
			}
			g_free(nparts);
			if (*err) {
				g_free(jold_params);
				g_free(jparts);
				return FALSE;
			}
		}
		g_free(jold_params);
		if (!jparts) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): parameters failed to parse"),
			                       record_id, "flis joint");
			return FALSE;
		}
		for (guint k = 0; k < jn && !*err; k++) {
			if (jparts[k] == item_id)
				continue;   /* the anchor chain was checked above */
			nde_chain *pc = nde_chain_build(jparts[k]);
			gint pidx = -1;
			for (guint i = 0; i < pc->records->len; i++) {
				const nde_record *r = g_ptr_array_index(pc->records, i);
				if (r->record_id == record_id) {
					pidx = (gint)i;
					break;
				}
			}
			if (pidx >= 0 && (guint)pidx < pc->tail_start) {
				flis_layer_t *play = flis_layer_get_by_id(jparts[k]);
				gchar *cause = nde_chain_lock_cause(pc);
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " is locked by a later opaque step on layer '%s'%s%s"),
				                       record_id,
				                       play && play->layer_name ? play->layer_name : "?",
				                       cause ? ": " : "", cause ? cause : "");
				g_free(cause);
			}
			nde_chain_free(pc);
		}
		g_free(jparts);
		if (*err)
			return FALSE;
	}

	/* For a delete, build the TRIAL chain: the deleted record is excluded
	 * from membership AND from the blockers, so its own opaqueness/mask
	 * state cannot veto its removal.  (Deleting the last barrier makes the
	 * trial's restart point fall back to the previous barrier/baseline.) */
	nde_chain *chain = nde_chain_build_excluding(item_id, new_params ? 0 : record_id);
	if (!chain->tail_replayable) {
		GString *s = g_string_new(_("the history is not replayable: "));
		for (guint i = 0; i < chain->reasons->len; i++) {
			if (i)
				g_string_append(s, "; ");
			g_string_append(s, g_ptr_array_index(chain->reasons, i));
		}
		*err = g_string_free(s, FALSE);
		nde_chain_free(chain);
		return FALSE;
	}

	/* Amend: substitute the record's params in the trial chain.  (Delete
	 * needs no edit here — nde_chain_build_excluding already omitted it.)
	 * Track the POSITIONAL boundary for the restart resolver: the amended
	 * member's index, or — for a delete — the index the removed member
	 * used to occupy, which equals its surviving-prefix length. */
	guint boundary = chain->records->len;
	if (new_params) {
		nde_record *target_rec = NULL;
		for (guint i = chain->tail_start; i < chain->records->len; i++) {
			nde_record *rec = g_ptr_array_index(chain->records, i);
			if (rec->record_id == record_id) {
				target_rec = rec;
				boundary = i;
				break;
			}
		}
		if (!target_rec) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " does not affect this image's pixels"),
			                       record_id);
			nde_chain_free(chain);
			return FALSE;
		}
		/* Validate the new params before replaying — one question, whatever
		 * family this record belongs to (nde_op_class.h). */
		const op_descriptor *op = serialized ? op_descriptor_by_id(target_rec->op_id) : NULL;
		if (op)
			target_rec->op_version = op->version;
		if (!nde_op_class_params_valid(target_rec->op_id, target_rec->op_version,
		                               target_rec->params, new_params, err)) {
			nde_chain_free(chain);
			return FALSE;
		}
		g_free(target_rec->params);
		target_rec->params = g_strdup(new_params);
	}

	nde_trial *trial = nde_trial_new(item_id);
	if (new_params)
		nde_trial_amend(trial, record_id, new_params, serialized);
	else
		nde_trial_delete(trial, record_id);

	/* A mask item's value is a mask, not an image: it is rebuilt from the
	 * image its first member read rather than from a baseline, and it lands
	 * in a mask slot rather than in a fits.  Everything before this point —
	 * policy, freeze position, the trial chain, the parameter substitution —
	 * is the same for both. */
	if (chain->is_mask) {
		gui_iface.set_progress(0.f, _("Rebuilding the mask..."));
		/* the present mask, if there is one, and those that steps ran through */
		gboolean ok = nde_trial_prepare(trial, err);
		if (ok && !nde_trial_made_mask(trial, item_id)) {
			/* The mask was cleared, or the layer it belonged to was merged:
			 * only see whether the edited steps can be done. */
			nde_trial_enter(trial);
			fits *built = nde_mask_chain_replay(chain, chain->records->len, err);
			nde_trial_leave(trial);
			ok = built != NULL;
			if (built) {
				nde_fits_free(built);
			}
		}
		nde_chain_free(chain);
		ok = ok && nde_look_ahead(item_id, trial, NULL, NULL, FALSE, err) && edit_log_commit(&log_change, err);
		if (!ok) {
			nde_trial_free(trial);
			gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
			return FALSE;
		}
		nde_trial_commit(trial);
		/* Anything that used the mask is now showing a result built from the
		 * old one.  AFTER the log commit, because the consumers are
		 * recomputed from the log. */
		nde_cascade_from(item_id, trial, NULL, FALSE);
		nde_trial_free(trial);
		nde_edit_finish(NULL, _("Edit history updated"));
		return TRUE;
	}

	gui_iface.set_progress(0.f, _("Recomputing edit history..."));
	if (!nde_trial_prepare(trial, err)) {
		nde_trial_free(trial);
		nde_chain_free(chain);
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}
	nde_trial_update_chain(trial, chain);
	if (!new_params)
		boundary = (guint)pos_idx;   /* the deleted member's former index */
	/* The pool floor is POSITIONAL: ids are not ordered by position (an
	 * earlier reorder or insertion leaves members after the edit with smaller
	 * ids), so the edited record's own id would let some of them survive.
	 * The smallest id among every member at-or-after the boundary, and the
	 * edited record itself (for a delete it is no longer a member). */
	const gint64 inval_floor = nde_chain_invalidation_floor(chain, boundary, record_id);
	/* Invalidation, BEFORE replay: pool states at-or-after
	 * the edit describe the OLD chain and must not survive (they are never
	 * consulted as restarts for THIS edit, but they would be stale for the
	 * next one).  The replay below re-deposits fresh states as it goes.
	 * Joint factors likewise: the trial replays against a log that is not
	 * yet committed, so factors cached before it must not leak in — and the
	 * ones the trial caches must not survive a failed commit (below). */
	nde_snapstore_invalidate_from(item_id, inval_floor);
	nde_joint_cache_invalidate();
	/* Restart from the LATEST cached state at-or-before the edit (undo/redo
	 * entries, prior deposits, barrier checkpoints) rather than always the
	 * tail start — the frozen prefix's effect is embodied in the restart
	 * pixels either way. */
	guint start_idx = 0;
	/* Collected while the edited record is still live: an amend or delete
	 * of anything on this chain changes what every joint record at-or-after
	 * it derives for its OTHER participants (a deleted joint record's own
	 * participants included — post-commit its list is gone). */
	GArray *joint_targets = nde_edit_joint_targets(item_id, record_id, FALSE);
	nde_trial_enter(trial);
	nde_state *start = nde_edit_restart_state(chain, boundary, record_id, &start_idx, err);
	nde_replay_arm_position(start, chain, start_idx);
	/* A NULL restart state is not always a failure: an item born of a merge
	 * restarts from no state at all, its first member rendering its own
	 * inputs.  nde_edit_restart_state distinguishes the two by whether it set
	 * @err, and only returns NULL-without-error at start_idx 0. */
	nde_state *result = (!start && *err) ? NULL :
			nde_replay_apply_records(start, chain, start_idx,
			                         chain->records->len, err);
	nde_replay_settle_position(result, chain, chain->records->len, 0);
	/* A subset amend may have ADDED participants that no live record names yet */
	if (is_joint && new_params)
		joint_merge_post_commit_targets(joint_targets, item_id, record_id);
	if (result && !joint_steps_work(joint_targets, position, err))
		g_clear_pointer(&result, nde_state_free);
	nde_trial_leave(trial);
	/* Participants of a GEOMETRIC joint record are sitting where its warp put
	 * them, so their recompute has to re-anchor from the baseline — the chain
	 * it replays may no longer contain anything that moves them (deleting the
	 * registration is exactly that case). */
	if (result && !nde_look_ahead(item_id, trial, result, joint_targets, is_joint_geometry, err))
		g_clear_pointer(&result, nde_state_free);
	nde_chain_free(chain);
	if (!result) {
		nde_trial_free(trial);
		g_array_unref(joint_targets);
		/* Deposits made by a failed replay describe an uncommitted chain —
		 * drop them along with anything else at-or-after the edit.  Factors
		 * the trial cached describe the uncommitted params — same fate. */
		nde_snapstore_invalidate_from(item_id, inval_floor);
		nde_joint_cache_invalidate();
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}
	/* The trial's factors were computed against the uncommitted log; the
	 * commit bumps the generation, so post-commit cascades recompute from
	 * the committed state.  Drop the trial's entries outright — a failed
	 * log commit below would otherwise leave them poisoning the still-
	 * current generation. */
	nde_joint_cache_invalidate();

	/* Resolve the target fits.  gfit for plain images; the layer's fit for
	 * FLIS (identical pointer when it is the active layer). */
	fits *target = gfit;
	gboolean retained = FALSE;
	if (item_id >= 0) {
		flis_layer_t *lay = flis_layer_get_by_id(item_id);
		target = lay ? lay->fit : NULL;
		retained = nde_item_is_retained_input(item_id);   /* implies !lay */
	}
	nde_commit_ctx commit = {
		.item_id  = item_id,
		.target   = target,
		.result   = result,
		.retained = retained,
		.trial    = trial,
	};
	if (!nde_commit_replayed(&commit, edit_log_commit, &log_change, err)) {
		nde_trial_free(trial);
		g_array_unref(joint_targets);
		/* The trial succeeded but was not committed: its deposits describe a
		 * chain the log does not hold. */
		nde_snapstore_invalidate_from(item_id, inval_floor);
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}

	nde_cascade_from(item_id, trial, joint_targets, is_joint_geometry);
	nde_trial_free(trial);
	g_array_unref(joint_targets);

	/* NULL for a retained input — nothing live to drop statistics for. */
	nde_edit_finish(target, _("Edit history updated"));
	return TRUE;
}

gboolean nde_amend_execute(gint64 record_id, const gchar *new_params, gchar **err) {
	g_return_val_if_fail(new_params != NULL, FALSE);
	return nde_edit_execute(record_id, new_params, FALSE, err);
}

/* ======================================================================= */
/* Undoing a composite: bringing the consumed layers back                  */
/* ======================================================================= */

static gboolean moves_layer(const nde_record *rec, gint item) {
	if (g_strcmp0(rec->op_id, "canvas.move_layer"))
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gint64 layer = 0;
	const gboolean moves = nde_kv_get_int(kv, "layer", &layer) && layer == item;
	g_hash_table_unref(kv);
	return moves;
}

/* Everything the log holds against @item at or after @from_pos, plus anything
 * held against that item's masks — all of it describes an image that is about
 * to stop existing.  Positions, because ids do not order the log. */
static GArray *records_from(GPtrArray *snap, guint from_pos, gint item) {
	GArray *ids = g_array_new(FALSE, FALSE, sizeof(gint64));
	gint lmask = 0, pmask = 0;
	flis_layer_t *lay = flis_layer_get_by_id(item);
	if (lay) {
		lmask = lay->lmask_item_id;
		pmask = lay->pmask_item_id;
	}
	for (guint i = from_pos; i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		if (r->target_item_id == item || moves_layer(r, item) ||
		    (lmask && r->target_item_id == lmask) ||
		    (pmask && r->target_item_id == pmask))
			g_array_append_val(ids, r->record_id);
	}
	return ids;
}

/* The steps that go with the merge at @pos when it is undone.  NULL + @err if one of
 * them was also done to layers that stay. */
static GArray *unmerged_steps(GPtrArray *snap, guint pos, gint produced, gchar **err) {
	const gboolean alone = flis_layer_count() == 1;
	gboolean turned = FALSE;
	for (guint i = pos + 1; i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		if (alone)
			break;
		if (nde_joint_is_op(r->op_id) && nde_record_writes_item(r, produced)) {
			*err = g_strdup_printf(_("step %" G_GINT64_FORMAT " (%s) was done to the result and to other "
			                         "layers together: delete it first"), r->record_id,
			                       r->summary ? r->summary : r->op_id);
			return NULL;
		}
		if (nde_canvas_turns_layers(r)) {
			*err = g_strdup(_("the canvas was rotated afterwards with all its layers, "
			                  "and there are other layers now"));
			return NULL;
		}
	}
	GArray *ids = records_from(snap, pos, produced);
	/* The layers that come back are not turned, so the canvas gets back to what it was
	 * before the rotation, too. */
	for (guint i = pos + 1; alone && i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		turned = turned || nde_canvas_turns_layers(r);
		if ((turned && nde_is_canvas_record(r) && !moves_layer(r, produced)) ||
		    (nde_joint_is_op(r->op_id) && r->target_item_id != produced && nde_record_writes_item(r, produced)))
			g_array_append_val(ids, r->record_id);
	}
	return ids;
}

/* The layers that come back are next to each other, where the lowest of them was:
 * what was above it gets above all of them. */
static void make_room_for(const nde_composite_state *st) {
	gint lowest = G_MAXINT, highest = 0, next = G_MAXINT;
	for (guint i = 0; i < st->inputs->len; i++) {
		const gint order = g_array_index(st->inputs, nde_composite_input, i).layer_order;
		if (!order)
			return;
		lowest = MIN(lowest, order);
		highest = MAX(highest, order);
	}
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const gint order = ((flis_layer_t *)l->data)->layer_order;
		if (order >= lowest)
			next = MIN(next, order);
	}
	for (GSList *l = com.uniq->layers; l && next <= highest; l = l->next) {
		flis_layer_t *lay = l->data;
		if (lay->layer_order >= lowest)
			lay->layer_order += highest + 1 - next;
	}
}

static layermask_t *lmask_from_fits(fits *mfit) {
	mask_t *m = fits_to_mask(mfit);
	layermask_t *lm = m ? calloc(1, sizeof(layermask_t)) : NULL;
	if (lm) {
		lm->w      = mfit->rx;
		lm->h      = mfit->ry;
		lm->bitpix = m->bitpix;
		lm->data   = m->data;   /* moved */
		free(m);
	} else if (m) {
		free_mask(m);
	}
	return lm;
}

/* Locate the composite and check that undoing it is possible at all.  Every
 * refusal here names what is in the way: the whole point of offering this is
 * that the alternative was silence. */
static const nde_record *composite_undo_check(GPtrArray *snap, gint64 record_id,
                                              guint *pos, nde_composite_state **out_st,
                                              gchar **err) {
	const nde_record *rec = NULL;
	for (guint i = 0; i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		if (r->record_id == record_id) {
			rec = r;
			*pos = i;
			break;
		}
	}
	if (!rec) {
		*err = g_strdup(_("that step is no longer in the history"));
		return NULL;
	}
	if (!nde_composite_is_op(rec->op_id)) {
		*err = g_strdup(_("only a merge or a flatten can be undone this way"));
		return NULL;
	}
	nde_composite_state *st = nde_composite_state_parse(rec->params);
	if (!st) {
		*err = g_strdup(_("this step predates the format that records what it "
		                  "consumed, so the layers it merged cannot be "
		                  "reconstructed"));
		return NULL;
	}
	const gint produced = rec->target_item_id;
	if (!flis_layer_get_by_id(produced)) {
		nde_composite_state_free(st);
		*err = nde_item_is_retained_input(produced) ?
			g_strdup(_("a later merge or flatten consumed the image this step "
			           "produced — undo that one first")) :
			g_strdup(_("the image this step produced is no longer in the document"));
		return NULL;
	}
	/* Every consumed layer has to be rebuildable from its own history, or the
	 * undo would bring a layer back holding pixels that are not what was
	 * merged — worse than not offering it. */
	for (guint i = 0; i < st->inputs->len; i++) {
		const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		nde_chain *c = nde_chain_build(in->item_id);
		gboolean ok = c->replayable ||
		              (c->records->len == 0 && nde_checkpoint_baseline_exists(in->item_id));
		if (!ok) {
			*err = g_strdup_printf(_("'%s' cannot be rebuilt, so undoing this step "
			                         "would bring it back with the wrong pixels: %s"),
			                       in->name ? in->name : _("a consumed layer"),
			                       c->reasons->len ?
			                           (char *)g_ptr_array_index(c->reasons, 0) :
			                           _("its original pixels were not kept"));
			nde_chain_free(c);
			nde_composite_state_free(st);
			return NULL;
		}
		nde_chain_free(c);
	}
	*out_st = st;
	return rec;
}

gchar *nde_composite_undo_describe(gint64 record_id, guint *n_layers,
                                   guint *n_discarded, gchar **err) {
	g_return_val_if_fail(err != NULL, NULL);
	*err = NULL;
	if (n_layers) *n_layers = 0;
	if (n_discarded) *n_discarded = 0;
	GPtrArray *snap = nde_history_snapshot(NULL);
	if (!snap) {
		*err = g_strdup(_("no edit history"));
		return NULL;
	}
	guint pos = 0;
	nde_composite_state *st = NULL;
	const nde_record *rec = composite_undo_check(snap, record_id, &pos, &st, err);
	if (!rec) {
		g_ptr_array_unref(snap);
		return NULL;
	}
	GArray *doomed = unmerged_steps(snap, pos, rec->target_item_id, err);
	if (!doomed) {
		nde_composite_state_free(st);
		g_ptr_array_unref(snap);
		return NULL;
	}
	GString *s = g_string_new(NULL);
	for (guint i = 0; i < doomed->len; i++) {
		const gint64 id = g_array_index(doomed, gint64, i);
		for (guint j = 0; j < snap->len; j++) {
			const nde_record *r = g_ptr_array_index(snap, j);
			if (r->record_id != id)
				continue;
			g_string_append_printf(s, "  • %s\n",
			                       r->summary ? r->summary : r->op_id);
			break;
		}
	}
	if (n_layers) *n_layers = st->inputs->len;
	if (n_discarded) *n_discarded = doomed->len;
	g_array_unref(doomed);
	nde_composite_state_free(st);
	g_ptr_array_unref(snap);
	return g_string_free(s, FALSE);
}

gboolean nde_composite_undo_execute(gint64 record_id, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	if ((*err = nde_edit_refused_stale()))
		return FALSE;
	nde_masks_settle();
	GPtrArray *snap = nde_history_snapshot(NULL);
	if (!snap) {
		*err = g_strdup(_("no edit history"));
		return FALSE;
	}
	guint pos = 0;
	nde_composite_state *st = NULL;
	const nde_record *rec = composite_undo_check(snap, record_id, &pos, &st, err);
	if (!rec) {
		g_ptr_array_unref(snap);
		return FALSE;
	}
	const gint produced = rec->target_item_id;
	GArray *doomed = unmerged_steps(snap, pos, produced, err);
	if (!doomed) {
		nde_composite_state_free(st);
		g_ptr_array_unref(snap);
		return FALSE;
	}

	/* Rebuild every consumed layer's pixels — and fetch every recorded layer
	 * mask's stored copy — BEFORE touching the document, so a failure half
	 * way leaves the image exactly as it was.  The mask is a pinned copy, not
	 * a replay (nde_composite.h); a recorded copy that is no longer stored
	 * refuses the undo the same way an unbuildable layer does, because
	 * restoring the layer without its mask would not restore the document. */
	guint n = st->inputs->len;
	nde_state **back_as = g_new0(nde_state *, n);
	layermask_t **lmasks = g_new0(layermask_t *, n);
	mask_t **pmasks = g_new0(mask_t *, n);
	gboolean ok = TRUE;
	for (guint i = 0; i < n && ok; i++) {
		nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		fits *header = NULL;
		back_as[i] = nde_replay_resolve_before(in->item_id, record_id, err);
		ok = back_as[i] && nde_checkpoint_header_get(in->item_id, &header);
		if (!ok && !*err)
			*err = g_strdup_printf(_("'%s' could not be rebuilt"),
			                       in->name ? in->name : _("a consumed layer"));
		if (header) {
			/* a replay gives only a few of the keywords, and an older solution
			 * if the layer was solved again before the merge */
			free_wcs(back_as[i]->pix);
			nde_commit_restore_metadata(in->item_id, back_as[i]->pix, header);
			clearfits(header);
			free(header);
		}
		if (ok && back_as[i]->has_pos) {
			/* an edit can have changed its place, as in composite_apply() */
			in->position_x = back_as[i]->pos_x;
			in->position_y = back_as[i]->pos_y;
		}
		if (ok && in->mask_item_id) {
			const nde_pin *mp = nde_record_input_by_item(rec, in->mask_item_id);
			nde_state *mask = nde_mask_state_get(mp);
			lmasks[i] = mask ? lmask_from_fits(mask->pix) : NULL;
			nde_state_free(mask);
			ok = lmasks[i] && lmasks[i]->w == back_as[i]->pix->rx && lmasks[i]->h == back_as[i]->pix->ry;
			if (!ok)
				*err = g_strdup_printf(_("the stored layer mask of '%s' is no "
				                         "longer available"),
				                       in->name ? in->name : _("a consumed layer"));
		}
		if (ok && in->pmask_item_id) {
			nde_state *mask = nde_mask_state_get(nde_record_input_by_item(rec, in->pmask_item_id));
			ok = mask && mask->pix->rx == back_as[i]->pix->rx && mask->pix->ry == back_as[i]->pix->ry &&
			     (pmasks[i] = fits_to_mask(mask->pix));
			nde_state_free(mask);
			if (!ok)
				*err = g_strdup_printf(_("the stored mask of '%s' is no longer available"),
				                       in->name ? in->name : _("a consumed layer"));
		}
	}
	if (!ok) {
		for (guint i = 0; i < n; i++) {
			nde_state_free(back_as[i]);
			layermask_free(lmasks[i]);
			if (pmasks[i])
				free_mask(pmasks[i]);
		}
		g_free(back_as);
		g_free(lmasks);
		g_free(pmasks);
		g_array_unref(doomed);
		nde_composite_state_free(st);
		g_ptr_array_unref(snap);
		return FALSE;
	}

	/* The steps that stay.  The canvas is as they left it. */
	GPtrArray *log = g_ptr_array_new();
	gboolean canvas_changed = FALSE;
	for (guint i = 0; i < snap->len; i++) {
		nde_record *r = g_ptr_array_index(snap, i);
		gboolean goes = FALSE;
		for (guint k = 0; k < doomed->len && !goes; k++)
			goes = g_array_index(doomed, gint64, k) == r->record_id;
		/* the merge itself is where they come back */
		if (goes && i != pos)
			continue;
		g_ptr_array_add(log, r);
		canvas_changed = canvas_changed || (i > pos &&
				(nde_is_canvas_record(r) || nde_joint_is_geometric_op(r->op_id)));
	}

	/* The document: out with the flattened layer, back with the ones it ate. */
	gui_iface.set_suppress_redraws(TRUE);
	gui_iface.drain_tile_workers();
	flis_layer_t *flat = flis_layer_get_by_id(produced);
	if (com.uniq) {
		gint w = st->canvas_w, h = st->canvas_h;
		if (canvas_changed)
			nde_canvas_size_at(log, G_MAXUINT, &w, &h);
		com.uniq->canvas_w = w ? w : com.uniq->canvas_w;
		com.uniq->canvas_h = h ? h : com.uniq->canvas_h;
		com.uniq->canvas_bg_r = st->bg_r;
		com.uniq->canvas_bg_g = st->bg_g;
		com.uniq->canvas_bg_b = st->bg_b;
	}
	GHashTable *group_map = g_hash_table_new(g_direct_hash, g_direct_equal);
	for (guint i = 0; i < st->groups->len; i++) {
		const nde_composite_group *g = &g_array_index(st->groups, nde_composite_group, i);
		/* A flatten/merge only frees the layers it consumed, never the group
		 * objects — those still live in com.uniq->groups.  Blindly re-adding
		 * every recorded group would therefore append a duplicate flis_group_t
		 * with the same item_id (writing duplicate rows on save, a doubled
		 * entry in "Move to group", and a leaked per-render sub-composite).
		 * So reuse the survivor when it exists and only reissue its recorded
		 * properties; add a fresh group only when none is present. */
		flis_group_t *grp = flis_group_get_by_id(g->item_id);
		if (grp) {
			if (g->name) {
				g_free(grp->name);
				grp->name = g_strdup(g->name);
			}
		} else {
			grp = flis_group_add(g->name ? g->name : _("Group"));
			if (!grp)
				continue;
			grp->item_id = g->item_id;   /* the id its members were recorded with */
		}
		grp->blend_mode = (flis_blend_mode_t)g->blend_mode;
		grp->opacity    = (gfloat)g->opacity;
		grp->visible    = g->visible;
		g_hash_table_insert(group_map, GINT_TO_POINTER(g->item_id), grp);
	}
	for (guint i = 0; i < n; i++) {
		const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		fits *pix = nde_state_release(back_as[i]);
		flis_layer_t *lay = flis_layer_add(pix, in->name ? in->name : _("Layer"));
		/* The identity is restored, not reissued: the layer's own history is
		 * keyed on it and would otherwise be orphaned by its own undo. */
		lay->item_id     = in->item_id;
		lay->blend_mode  = (flis_blend_mode_t)in->blend_mode;
		lay->opacity     = (gfloat)in->opacity;
		nde_state place = { .pix = pix, .pos_x = in->position_x, .pos_y = in->position_y };
		nde_canvas_moves(log, -1, record_id, 0, &place);
		lay->position_x  = place.pos_x;
		lay->position_y  = place.pos_y;
		lay->visible     = in->visible;
		/* The tint was recorded with the rest of the input state but never
		 * restored — an undone flatten/merge came back untinted. */
		lay->has_tint    = in->has_tint;
		lay->layer_tint.r = in->tint_r;
		lay->layer_tint.g = in->tint_g;
		lay->layer_tint.b = in->tint_b;
		if (in->group_id && g_hash_table_contains(group_map, GINT_TO_POINTER(in->group_id)))
			flis_layer_set_group(lay, in->group_id);
		/* Reinstall the layer mask from its stored copy — same unwrapping as
		 * nde_composite_render — and re-link the mask ITEM, so records that
		 * target it name a mask a layer carries again. */
		if (lmasks[i] && !flis_layer_set_lmask(lay, lmasks[i])) {
			lay->lmask_item_id = in->mask_item_id;
			lay->lmask_active  = !in->mask_off;
		}
		if (pmasks[i]) {
			if (pix->mask)
				free_mask(pix->mask);
			pix->mask = pmasks[i];
			pix->mask_active = in->pmask_active;
			lay->pmask_item_id = in->pmask_item_id;
		}
		/* The layer took the fits POINTER (flis_layer_new: layer->fit = fit),
		 * so there is nothing here left to free — freeing it left the layer
		 * pointing at released memory, which only showed up as a crash in the
		 * test teardown under MALLOC_PERTURB_. */
	}
	g_hash_table_destroy(group_map);
	g_free(back_as);
	g_free(lmasks);
	g_free(pmasks);
	g_ptr_array_unref(log);
	if (flat)
		flis_layer_remove(flat);
	/* Back into their recorded stacking slots, not on top of layers the
	 * composite never consumed: that would change the render.  An older record
	 * has no order: then they stay at the top. */
	make_room_for(st);
	for (guint i = 0; i < n; i++) {
		const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		flis_layer_t *lay = flis_layer_get_by_id(in->item_id);
		if (lay && in->layer_order)
			lay->layer_order = in->layer_order;
	}
	flis_sort_layer_stack();

	/* The log last, so a failure above leaves it describing what is there. */
	GString *placed = g_string_new(NULL);
	for (guint i = 0; i < n; i++) {
		const gint id = g_array_index(st->inputs, nde_composite_input, i).item_id;
		if (nde_item_starts_at_place(id))
			g_string_append_printf(placed, "%s%d", placed->len ? "," : "", id);
	}
	nde_history_replace_placed(record_id, produced, placed->str);
	g_string_free(placed, TRUE);
	nde_history_drop_records(doomed);
	guint discarded = doomed->len;
	g_array_unref(doomed);

	/* Activate a layer the undo actually brought back — the first input (the
	 * merge's survivor) — not whatever happens to sit at the bottom of the
	 * stack. */
	flis_layer_t *back = flis_layer_get_by_id(
	    g_array_index(st->inputs, nde_composite_input, 0).item_id);
	gint back_idx = back ? g_slist_index(com.uniq->layers, back) : -1;
	nde_composite_state_free(st);
	g_ptr_array_unref(snap);

	uniq_set_active_layer(com.uniq, back_idx >= 0 ? back_idx : 0);
	gfit = flis_active_layer_fit();
	gui_iface.set_suppress_redraws(FALSE);
	undo_flush();
	gui_iface.flis_invalidate_composite();
	/* the dialogs may be using the histograms in the GTK thread */
	g_mutex_lock(&com.histogram_mutex);
	gui_iface.invalidate_histogram();
	g_mutex_unlock(&com.histogram_mutex);
	siril_log_message(_("The merge was undone: %u layer(s) came back and "
	                    "%u step(s) after it were discarded\n"),
	                  n, discarded);
	return TRUE;
}

gboolean nde_delete_execute(gint64 record_id, gchar **err) {
	return nde_edit_execute(record_id, NULL, FALSE, err);
}

/* Where a reorder puts the moved record: before @before_id, or last when 0. */
typedef struct {
	gint64 record_id;
	gint64 before_id;
} reorder_log_change;

static gboolean reorder_log_commit(gpointer user, gchar **err) {
	const reorder_log_change *l = user;
	return nde_history_reorder(l->record_id, l->before_id, err);
}

gboolean nde_reorder_execute(gint64 record_id, gint64 anchor_id, gboolean after, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;
	if (nde_amend_preview_installed()) {
		*err = g_strdup(edit_in_progress_reason());
		return FALSE;
	}
	if ((*err = nde_edit_refused_stale()))
		return FALSE;
	nde_masks_settle();
	if (anchor_id <= 0 || record_id == anchor_id) {
		*err = g_strdup(_("invalid move target"));
		return FALSE;
	}

	/* Locate + policy-check the moved record among the LIVE records. */
	gint item_id = 0;
	gboolean found = FALSE;
	GPtrArray *live = nde_history_snapshot(NULL);
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id == record_id) {
			found = TRUE;
			item_id = rec->target_item_id;
			if (!nde_record_amendable(rec) || !nde_record_deletable(rec))
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) cannot be reordered"),
				                       record_id, rec->op_id ? rec->op_id : "?");
			else if (nde_joint_is_op(rec->op_id))
				/* One log position shared by every participant's chain: a
				 * sound multi-chain move semantics is not defined (v1). */
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) spans several layers and cannot be reordered"),
				                       record_id, rec->op_id);
			break;
		}
	}
	if (live)
		g_ptr_array_unref(live);
	if (!found) {
		*err = g_strdup_printf(_("no live record with id %" G_GINT64_FORMAT), record_id);
		return FALSE;
	}
	if (*err)
		return FALSE;

	/* Member positions come from the chain — position, not id, is the
	 * order (ids stop being monotonic after the first reorder). */
	nde_chain *chain = nde_chain_build(item_id);
	gint i_old = -1, i_anchor_member = -1;
	for (guint i = 0; i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (rec->record_id == record_id)
			i_old = (gint)i;
		if (rec->record_id == anchor_id)
			i_anchor_member = (gint)i;
	}
	if (i_old < 0) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " does not affect this image's pixels"),
		                       record_id);
		nde_chain_free(chain);
		return FALSE;
	}
	if (i_anchor_member < 0) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " is not part of the same editable history"),
		                       anchor_id);
		nde_chain_free(chain);
		return FALSE;
	}
	gint i_insert = i_anchor_member + (after ? 1 : 0);   /* pre-removal coords */
	gint dest = (i_insert > i_old) ? i_insert - 1 : i_insert;
	if (dest == i_old) {
		nde_chain_free(chain);
		return TRUE;   /* no-op move */
	}
	if (chain->is_mask) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is a step of a mask: the order of these cannot be changed yet"),
		                       record_id, ((const nde_record *)g_ptr_array_index(chain->records, i_old))->op_id);
		nde_chain_free(chain);
		return FALSE;
	}
	/* An item born of a merge has no state before that merge: member 0 IS its
	 * origin, rendering the composite's inputs where every other chain starts
	 * from a baseline (nde_replay.h).  Move something in front of it and the
	 * replay has an ordinary op to run against no state at all, which it duly
	 * dereferenced.  Only this direction needs stating: the composite itself
	 * can never be the record being moved, the reorderable-record check above
	 * having refused it already. */
	if (chain->from_composite && dest == 0) {
		*err = g_strdup(_("this image was produced by that merge, so nothing "
		                  "can come before it — move the step within one of "
		                  "the layers the merge consumed instead"));
		nde_chain_free(chain);
		return FALSE;
	}
	guint min_idx = (guint)MIN(i_old, dest);
	if (min_idx < chain->tail_start) {
		*err = nde_chain_lock_reason(chain, min_idx);
		nde_chain_free(chain);
		return FALSE;
	}
	if (!chain->tail_replayable) {
		GString *rs = g_string_new(_("the history is not replayable: "));
		for (guint i = 0; i < chain->reasons->len; i++) {
			if (i)
				g_string_append(rs, "; ");
			g_string_append(rs, g_ptr_array_index(chain->reasons, i));
		}
		*err = g_string_free(rs, FALSE);
		nde_chain_free(chain);
		return FALSE;
	}

	/* Restart boundary: the first affected position of the ORIGINAL order;
	 * conservative invalidation floor: the smallest id among affected
	 * members (over-eviction is safe — the pool is cache). */
	gint64 boundary_pre_id =
			((const nde_record *)g_ptr_array_index(chain->records, min_idx))->record_id;
	const gint64 inval_min = nde_chain_invalidation_floor(chain, min_idx, boundary_pre_id);

	/* Log-side target: a GLOBAL before-id for nde_history_reorder — the
	 * live record right after the anchor for an 'after' move (0 = end). */
	gint64 log_before_id = anchor_id;
	if (after) {
		log_before_id = 0;
		GPtrArray *snap2 = nde_history_snapshot(NULL);
		for (guint i = 0; snap2 && i < snap2->len; i++) {
			const nde_record *rec = g_ptr_array_index(snap2, i);
			if (rec->record_id == anchor_id) {
				if (i + 1 < snap2->len)
					log_before_id = ((const nde_record *)g_ptr_array_index(snap2, i + 1))->record_id;
				break;
			}
		}
		if (snap2)
			g_ptr_array_unref(snap2);
	}

	/* Permute the trial chain in place (records + parallel flags). */
	nde_record *moved = g_ptr_array_steal_index(chain->records, (guint)i_old);
	g_ptr_array_insert(chain->records, dest, moved);
	guint8 fl = g_array_index(chain->member_flags, guint8, i_old);
	g_array_remove_index(chain->member_flags, (guint)i_old);
	g_array_insert_val(chain->member_flags, (guint)dest, fl);
	/* ... and the log it is a view of, which says where the canvas changed. */
	guint from_pos = 0, to_pos = chain->snapshot->len;
	for (guint i = 0; i < chain->snapshot->len; i++) {
		const nde_record *r = g_ptr_array_index(chain->snapshot, i);
		if (r == moved)
			from_pos = i;
		if (r->record_id == log_before_id)
			to_pos = i;
	}
	g_ptr_array_insert(chain->snapshot, (gint)(to_pos > from_pos ? to_pos - 1 : to_pos),
	                   g_ptr_array_steal_index(chain->snapshot, from_pos));

	gui_iface.set_progress(0.f, _("Recomputing edit history..."));
	nde_trial *trial = nde_trial_new(item_id);
	nde_trial_move(trial, record_id, log_before_id);
	if (!nde_trial_prepare(trial, err)) {
		nde_trial_free(trial);
		nde_chain_free(chain);
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}
	nde_trial_update_chain(trial, chain);
	/* A move across a joint member changes the prefix it reads — collected
	 * pre-commit, like every other joint disturbance. */
	GArray *joint_targets = nde_edit_joint_targets(item_id, boundary_pre_id, FALSE);
	const guint position = position_in_history(boundary_pre_id);
	nde_trial_enter(trial);
	nde_snapstore_invalidate_from(item_id, inval_min);
	nde_joint_cache_invalidate();
	guint start_idx = 0;
	nde_state *start = nde_edit_restart_state(chain, min_idx, boundary_pre_id,
	                                          &start_idx, err);
	nde_replay_arm_position(start, chain, start_idx);
	/* A NULL restart state is not always a failure: an item born of a merge
	 * restarts from no state at all, its first member rendering its own
	 * inputs.  nde_edit_restart_state distinguishes the two by whether it set
	 * @err, and only returns NULL-without-error at start_idx 0. */
	nde_state *result = (!start && *err) ? NULL :
			nde_replay_apply_records(start, chain, start_idx,
			                         chain->records->len, err);
	nde_replay_settle_position(result, chain, chain->records->len, 0);
	if (result && !joint_steps_work(joint_targets, position, err))
		g_clear_pointer(&result, nde_state_free);
	nde_trial_leave(trial);
	if (result && !nde_look_ahead(item_id, trial, result, joint_targets, FALSE, err))
		g_clear_pointer(&result, nde_state_free);
	nde_chain_free(chain);
	if (!result) {
		nde_trial_free(trial);
		g_array_unref(joint_targets);
		nde_snapstore_invalidate_from(item_id, inval_min);
		nde_joint_cache_invalidate();
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}
	/* Same trial-cache discipline as nde_edit_execute: the factors above were
	 * derived from the permuted-but-uncommitted order. */
	nde_joint_cache_invalidate();

	/* Atomic commit — the same tail as nde_edit_execute, including its retained
	 * branch: an item a merge consumed has no layer to swap into, and the
	 * replay above was run to prove the reordered chain still applies rather
	 * than to produce pixels anyone keeps.  Without this, reordering a step
	 * on a consumed layer failed with "the record's target layer no longer
	 * exists" — true, and beside the point. */
	fits *target = gfit;
	gboolean retained = FALSE;
	if (item_id >= 0) {
		flis_layer_t *lay = flis_layer_get_by_id(item_id);
		target = lay ? lay->fit : NULL;
		retained = nde_item_is_retained_input(item_id);   /* implies !lay */
	}
	reorder_log_change log_change = { record_id, log_before_id };
	nde_commit_ctx commit = {
		.item_id  = item_id,
		.target   = target,
		.result   = result,
		.retained = retained,
		.trial    = trial,
	};
	if (!nde_commit_replayed(&commit, reorder_log_commit, &log_change, err)) {
		nde_trial_free(trial);
		/* The replay deposited states for the permuted order, which is not
		 * what the log now says. */
		nde_snapstore_invalidate_from(item_id, inval_min);
		g_array_unref(joint_targets);
		gui_iface.set_progress(PROGRESS_RESET, _("Edit failed — nothing was changed"));
		return FALSE;
	}

	/* A mask built from these pixels read a prefix the move may have
	 * reordered; a joint record reads the participant's changed prefix. */
	nde_cascade_from(item_id, trial, joint_targets, FALSE);
	nde_trial_free(trial);
	g_array_unref(joint_targets);

	nde_edit_finish(target, _("Edit history updated"));
	return TRUE;
}
