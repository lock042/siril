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
 * The asynchronous, GUI-facing half of NDE editing: the off-worker conductor
 * every history edit runs on, the amend preview and edit-at state machine it
 * drives, and the region-scoped tail replay that keeps a preview cheap.
 *
 * These share one piece of state — the `apv` block — and one rule: a preview
 * has the target's real pixels swapped out, so nothing else may commit while
 * one is installed.  Keeping them together is what makes that rule checkable.
 */

#include <math.h>

#include "algos/astrometry_solver.h"
#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/fits_region.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_script_consent.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_solution.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "io/siril_pythonmodule.h"

/* ---- off-worker conductor ---------------------------------------------- */
/*
 * Every history edit (amend / delete / reorder / preview) runs on a dedicated
 * conductor thread rather than the processing worker.  This is the single
 * replay path: a chain may contain a Tier-C step whose script must drive gfit
 * via cmd() on the (now free) worker while the conductor blocks on it, and a
 * thread cannot free the worker it is itself running on.  Pure Tier-A chains
 * take the same path — one code path, always exercised.
 *
 * The conductor holds SLOT_REPLAY for its whole run so GUI actions and other
 * scripts cannot steal the worker between the replayed script's commands; the
 * reservation gate admits the conductor's own submissions and those of the one
 * script it launches (see processing_thread.c).  Tier-A records still run
 * inline via generic_image_worker — its nde_replay path is thread-agnostic
 * (no idles, no worker-TLS use), so off-worker execution is equivalent.
 */
static gpointer conductor_trampoline(gpointer p) {
	GThreadFunc fn = ((gpointer *)p)[0];
	gpointer data = ((gpointer *)p)[1];
	processing_set_script_kind(GPOINTER_TO_INT(((gpointer *)p)[2]));
	g_free(p);
	replay_bind_conductor();
	/* what a script did until now is a step of the history that is changed */
	nde_script_step_close();
	gpointer result = fn(data);   /* owns data; posts its own completion idle */
	replay_release_slot();
	/* After the release, so the slot is free the moment the pointer says it
	 * is — and after fn queued its completion idle, so the two land in that
	 * order and the cursor clears onto a redrawn image rather than a stale
	 * one (both go through g_idle_add at the same priority). */
	gui_iface.set_busy(FALSE);
	return result;
}

/* Reserve the slot and run @fn on a fresh off-worker conductor thread.  Returns
 * FALSE (reserving nothing) if the slot is busy or reserved — the caller then
 * reports the failure and must free @data itself.
 *
 * In a command-script / CLI / python-command context the call BLOCKS until the
 * conductor finishes, preserving the "each command completes before the next
 * one runs" contract (a scripted flis_amend followed by save/flis_replay_check
 * must see the committed result, not race the replay).  A GUI panel action
 * returns immediately and the completion idle refreshes the display.
 *
 * @ok, when non-NULL, receives whether @fn succeeded (returned 0) if the call
 * waited for it, for the command to report; TRUE if it did not wait. */
static gboolean replay_conductor_try_start(GThreadFunc fn, gpointer data, gboolean *ok) {
	if (ok)
		*ok = TRUE;
	if (!replay_reserve_slot())
		return FALSE;
	/* Replaying a chain re-runs every step of an item's history, which on a
	 * long one is the slowest thing the panel can ask for and shows nothing
	 * while it happens: the conductor runs off the worker, so the window stays
	 * responsive and looks idle.  Set once here rather than at each of the
	 * eight dispatch sites, and cleared by the trampoline, so the two cannot
	 * drift apart — and after the reservation, so a refused start leaves the
	 * pointer alone. */
	gui_iface.set_busy(TRUE);
	const script_kind_t kind = processing_script_kind();
	gpointer *ctx = g_new(gpointer, 3);
	ctx[0] = (gpointer)fn;
	ctx[1] = data;
	ctx[2] = GINT_TO_POINTER(kind);
	GThread *t = g_thread_new("nde-replay", conductor_trampoline, ctx);
	if (kind != NOT_A_SCRIPT) {
		gpointer result = g_thread_join(t);     /* synchronous: caller waits for the commit */
		if (ok)
			*ok = GPOINTER_TO_INT(result) == 0;
	} else {
		g_thread_unref(t);    /* async: completion handled via idle */
	}
	return TRUE;
}

static gboolean replay_conductor_start(GThreadFunc fn, gpointer data, gboolean *ok) {
	if (replay_conductor_try_start(fn, data, ok))
		return TRUE;
	if (processing_script_refuses(_("Changing the edit history")))
		return FALSE;
	siril_log_error(_("The processing thread is busy; try again when the "
	                  "current operation has finished\n"));
	return FALSE;
}

/* ---- job wrappers ------------------------------------------------------ */

struct nde_edit_job {
	gint64 record_id;
	gchar *new_params;   /* NULL = delete or reorder */
	gboolean serialized; /* see nde_history_amend() */
	gint64 anchor_id;    /* != 0 = reorder */
	gboolean after;
};

static gboolean nde_edit_done_idle(gpointer p) {
	(void)p;
	/* The notify calls made DURING the edit ran on the conductor with the
	 * job slot held, and notify_gfit_data_modified skips its remap in
	 * that state (single_image.c's mid-job guard) — so the view buffers
	 * still hold the pre-edit pixels.  Remap here, on the main thread
	 * with the pixel work finished, or the recomputed result stays
	 * invisible until the next incidental remap (the "recompute runs but
	 * nothing changes on screen" report). */
	g_mutex_lock(&com.histogram_mutex);
	gui_iface.invalidate_histogram();
	g_mutex_unlock(&com.histogram_mutex);
	if (is_current_image_flis())
		gui_iface.flis_invalidate_composite();
	gui_iface.remap_all_vports();
	gui_iface.redraw_image(REDRAW_ALL);
	gui_iface.flis_gui_update();
	gui_iface.on_precision_changed();
	/* The edit flushed the undo stacks (no meta-undo) — refresh the
	 * undo/redo buttons or they stay sensitive over an empty stack. */
	gui_iface.update_menu_item();
	/* No end_generic: the conductor is not a worker job and frees the slot
	 * itself via replay_release_slot (calling stop_processing_thread here
	 * would set cancel_flag and poison the next operation). */
	return G_SOURCE_REMOVE;
}

static gpointer nde_edit_worker(gpointer p) {
	struct nde_edit_job *job = p;
	gchar *errmsg = NULL;
	gui_iface.preview_op_begin();
	gboolean ok = job->anchor_id ?
			nde_reorder_execute(job->record_id, job->anchor_id, job->after, &errmsg) :
			nde_edit_execute(job->record_id, job->new_params, job->serialized, &errmsg);
	gui_iface.preview_op_end(ok);
	if (!ok)
		siril_log_error(_("Edit history change failed: %s\n"), errmsg ? errmsg : "?");
	g_free(errmsg);
	g_free(job->new_params);
	g_free(job);
	siril_add_idle(nde_edit_done_idle, NULL);
	return GINT_TO_POINTER(ok ? 0 : 1);
}

/* flis_replay_check worker (on the conductor thread): builds
 * and replays the chain, logging validation reasons or the deviation report.
 * Runs under SLOT_REPLAY so Tier-C script re-runs behave exactly as they do
 * in the edit paths (capture/undo suppressed, script commands admitted).
 *
 * Having nothing to replay is a success; a history that cannot be replayed, or
 * gives another image, is a failure.  Deviations up to CHECK_TOLERANCE of the
 * range of the pixels are not: the threads can add numbers in another order,
 * and integer images are rounded.  Nor are those of a Python script, which may
 * be repeated with another version of itself or of its models; those of pixels from
 * a file with lossy compression give a warning, as the stored starting copies are
 * exact. */
#define CHECK_TOLERANCE 1e-4

static gpointer replay_check_worker(gpointer p) {
	gint item_id = GPOINTER_TO_INT(p);
	gboolean failed = FALSE;
	gui_iface.preview_op_begin();
	nde_chain *chain = nde_chain_build(item_id);
	gchar *stale = nde_edit_refused_stale();
	if (chain->records->len == 0) {
		siril_log_info(_("No replayable records — nothing to check\n"));
	} else if (stale) {
		failed = TRUE;
		siril_log_error(_("The history cannot be verified: %s\n"), stale);
	} else if (!chain->replayable && !chain->tail_replayable) {
		failed = TRUE;
		siril_log_warning(_("History is not replayable:\n"));
		for (guint i = 0; i < chain->reasons->len; i++)
			siril_log_message("  - %s\n", (char *)g_ptr_array_index(chain->reasons, i));
	} else if (!chain->replayable && chain->records->len == chain->tail_start) {
		/* barrier-last: nothing beyond its checkpoint to verify */
		siril_log_info(_("%u step(s) are frozen behind an opaque barrier and the last step is the barrier itself — nothing to verify\n"),
		               chain->tail_start);
	} else {
		guint frozen = chain->replayable ? 0 : chain->tail_start;
		if (frozen)
			siril_log_info(_("%u step(s) are frozen behind an opaque barrier; verifying the last %u step(s) from its checkpoint\n"),
			               frozen, chain->records->len - frozen);
		gchar *errmsg = NULL;
		fits *result = chain->replayable ? nde_chain_replay(chain, &errmsg)
		                                 : nde_chain_replay_tail(chain, &errmsg);
		if (!result) {
			failed = TRUE;
			siril_log_error(_("Replay failed: %s\n"), errmsg ? errmsg : "?");
		} else {
			fits *current = gfit;
			if (item_id >= 0) {
				flis_layer_t *lay = flis_layer_get_by_id(item_id);
				current = lay ? lay->fit : NULL;
			}
			if (!current) {
				failed = TRUE;
				siril_log_error(_("Cannot locate the current pixels to compare against\n"));
			} else {
				g_rw_lock_reader_lock(&current->rwlock);
				if (result->rx != current->rx || result->ry != current->ry
				    || result->naxes[2] != current->naxes[2]
				    || result->type != current->type) {
					failed = TRUE;
					siril_log_warning(_("Replayed %u record(s), but the result geometry differs from the current image (%ux%ux%ld vs %ux%ux%ld)\n"),
					                  chain->records->len - (chain->replayable ? 0 : chain->tail_start),
					                  result->rx, result->ry, result->naxes[2],
					                  current->rx, current->ry, current->naxes[2]);
				} else {
					size_t n = (size_t)current->rx * current->ry
					           * (current->naxes[2] ? current->naxes[2] : 1);
					double max_dev = 0.0, sum_dev = 0.0;
					double range = current->type == DATA_FLOAT ? 1.0 : USHRT_MAX_DOUBLE;
					for (size_t i = 0; i < n; i++) {
						double a, b;
						if (current->type == DATA_FLOAT) {
							a = result->fdata[i];
							b = current->fdata[i];
						} else {
							a = result->data[i];
							b = current->data[i];
						}
						if (isnan(a) && isnan(b))
							continue;
						double d = isnan(a) || isnan(b) ? INFINITY : fabs(a - b);
						if (isfinite(b) && fabs(b) > range) range = fabs(b);
						if (d > max_dev) max_dev = d;
						sum_dev += d;
					}
					const gboolean deviates = max_dev > CHECK_TOLERANCE * range;
					siril_log_info(deviates ? _("Replayed %u record(s): max deviation %.3g, mean %.3g\n") :
							_("Replayed %u record(s) successfully: max deviation %.3g, mean %.3g (small numerical drift is expected)\n"),
					               chain->records->len - (chain->replayable ? 0 : chain->tail_start),
					               max_dev, sum_dev / n);
					gboolean has_script = FALSE;
					for (guint i = frozen; i < chain->records->len; i++) {
						const nde_record *r = g_ptr_array_index(chain->records, i);
						has_script |= r->tier == NDE_TIER_C;
					}
					if (deviates) {
						if (has_script) {
							siril_log_message(_("The deviation is larger than %.3g, which can happen as the history has a step of a Python script\n"),
							                  CHECK_TOLERANCE * range);
						} else if (flis_layer_was_lossy(item_id)) {
							siril_log_warning(_("The history does not give the current image exactly: the deviation is %.3g. The file was saved with lossy compression, which is the likely reason\n"),
							                  max_dev);
						} else {
							failed = TRUE;
							siril_log_error(_("The history does not give the current image: the deviation is larger than %.3g\n"),
							                CHECK_TOLERANCE * range);
						}
					}
				}
				g_rw_lock_reader_unlock(&current->rwlock);
			}
			nde_fits_free(result);
		}
		g_free(errmsg);
	}
	g_free(stale);
	nde_chain_free(chain);
	gui_iface.preview_op_end(FALSE);
	/* No end_generic / completion idle: nothing was modified, and the
	 * conductor frees the slot itself via replay_release_slot. */
	return GINT_TO_POINTER(failed ? 1 : 0);
}

gboolean nde_replay_check_start(gint item_id) {
	if (!nde_script_consent_ask_item(item_id))
		return FALSE;
	gboolean ok;
	return replay_conductor_start(replay_check_worker, GINT_TO_POINTER(item_id), &ok) && ok;
}

/* What refuses an edit whatever it changes: before the user is asked for the
 * consent to repeat scripts.  FALSE if nothing does. */
static gboolean edit_refused(gint64 record_id, gint64 other_id) {
	gchar *stale = nde_edit_refused_stale();
	if (stale) {
		siril_log_error(_("Edit history change failed: %s\n"), stale);
		g_free(stale);
		return TRUE;
	}
	return nde_edit_refused_by_lock(record_id, other_id);
}

static gboolean nde_edit_start(gint64 record_id, const gchar *new_params, gboolean serialized) {
	if (edit_refused(record_id, 0))
		return FALSE;
	if (!nde_script_consent_ask(record_id, 0, new_params != NULL))
		return FALSE;
	struct nde_edit_job *job = g_new0(struct nde_edit_job, 1);
	job->record_id = record_id;
	job->new_params = g_strdup(new_params);
	job->serialized = serialized;
	gboolean ok;
	if (!replay_conductor_start(nde_edit_worker, job, &ok)) {
		g_free(job->new_params);
		g_free(job);
		return FALSE;
	}
	return ok;
}

/* Undoing a composite runs on the conductor like every other history edit:
 * it replays each consumed layer's chain, which needs the job slot. */
static gpointer nde_composite_undo_worker(gpointer p) {
	gint64 record_id = *(gint64 *)p;
	g_free(p);
	gchar *errmsg = NULL;
	gui_iface.preview_op_begin();
	const gboolean ok = nde_composite_undo_execute(record_id, &errmsg);
	gui_iface.preview_op_end(ok);
	if (!ok)
		siril_log_error(_("The merge could not be undone: %s\n"),
		                errmsg ? errmsg : "?");
	g_free(errmsg);
	siril_add_idle(nde_edit_done_idle, NULL);
	return GINT_TO_POINTER(ok ? 0 : 1);
}

static gpointer nde_follow_worker(gpointer p) {
	gui_iface.preview_op_begin();
	const gboolean ok = nde_follow_execute(p);
	gui_iface.preview_op_end(ok);
	siril_add_idle(nde_edit_done_idle, NULL);
	return GINT_TO_POINTER(ok ? 0 : 1);
}

void nde_follow_undo(nde_trial *t) {
	if (!t)
		return;
	if (nde_trial_follow_source(t)) {
		nde_trial_put_own_masks(t);
		nde_trial_free(t);
		return;
	}
	if (!replay_conductor_start(nde_follow_worker, t, NULL)) {
		nde_trial_separate_copies(t);
		nde_trial_put_own_masks(t);
		nde_trial_free(t);
		return;
	}
	/* there is no window to keep alive, and the caller goes on with the image */
	while (com.headless && processing_is_reserved_for_replay())
		g_usleep(1000);
}

gboolean nde_composite_undo_start(gint64 record_id) {
	if (edit_refused(record_id, 0))
		return FALSE;
	if (!nde_script_consent_ask(record_id, 0, FALSE))
		return FALSE;
	gint64 *id = g_new(gint64, 1);
	*id = record_id;
	gboolean ok;
	if (!replay_conductor_start(nde_composite_undo_worker, id, &ok)) {
		g_free(id);
		return FALSE;
	}
	return ok;
}

gboolean nde_amend_start(gint64 record_id, const gchar *new_params) {
	g_return_val_if_fail(new_params != NULL, FALSE);
	return nde_edit_start(record_id, new_params, FALSE);
}

gboolean nde_amend_start_serialized(gint64 record_id, const gchar *new_params) {
	g_return_val_if_fail(new_params != NULL, FALSE);
	return nde_edit_start(record_id, new_params, TRUE);
}

gboolean nde_delete_start(gint64 record_id) {
	return nde_edit_start(record_id, NULL, FALSE);
}

gboolean nde_reorder_start(gint64 record_id, gint64 anchor_id, gboolean after) {
	if (edit_refused(record_id, anchor_id))
		return FALSE;
	if (!nde_script_consent_ask(record_id, anchor_id, TRUE))
		return FALSE;
	struct nde_edit_job *job = g_new0(struct nde_edit_job, 1);
	job->record_id = record_id;
	job->anchor_id = anchor_id;
	job->after = after;
	gboolean ok;
	if (!replay_conductor_start(nde_edit_worker, job, &ok)) {
		g_free(job);
		return FALSE;
	}
	return ok;
}

/* ======================================================================= */
/* Amend preview                                                           */
/* ======================================================================= */

/* Single instance.  While `installed`, the record's target fits holds the
 * synthesized pre-K state and `saved` holds the true pixels, swapped out
 * wholesale with nde_commit_pixels — the restore is the reverse swap, bit-exact
 * including metadata.  The mask slot stays put through both, as it does for
 * every other commit: the mask is a different item, and a preview of these
 * pixels says nothing about it.  (Unless the size differs: the mask is then
 * swapped out with the true pixels.  The LAYER mask, which knows its size,
 * stays on the layer and is not applied meanwhile.)  The heavy transitions (begin/end
 * _execute) run on the replay conductor holding SLOT_REPLAY, so the
 * reservation serializes them; apv_mutex is a leaf guard for the flag reads
 * that happen on other threads (GUI enablement, the nde_edit_execute guard). */
static GMutex apv_mutex;
struct layer_props { gint item_id; flis_layer_props_t p; };
static struct {
	gboolean active;     /* start accepted, until end / failed begin */
	gboolean installed;  /* pre-K currently swapped into the target */
	gboolean insert;     /* edit-at mode: new steps are inserted before K */
	gboolean ending;     /* the end was requested, and has not run yet */
	guint    session;    /* changes when a session is over, never reset */
	/* The item has no layer of its own — a merge or flatten consumed it — so
	 * its pre-K state is shown on the DISPLAY instead, and captures made
	 * while the mode is open are stamped with the borrowed item rather than
	 * with whatever layer happens to be active.  Nothing is committed to a
	 * layer on the way out; the composites that consume the item are
	 * recomputed instead. */
	gboolean borrowed;
	gint     host;       /* the layer whose pixels are away meanwhile, 0: a plain image */
	/* A region tail replay failed once; stop attempting it for the rest of
	 * this preview (nde_region_tail_apply). */
	gboolean tail_failed;
	gint64   record_id;
	gint     item_id;
	gchar   *op_id;
	gint     op_version;
	gchar   *params;     /* the record's current kv blob, for pre-fill */
	fits    *saved;      /* true pixels while installed (owned) */
	mask_t  *mask;       /* insert: copy of the mask those pixels had (owned) */
	gboolean mask_active;
	gboolean masked;     /* not insert: the step was made under a mask */
	fits    *step_mask;  /* that mask, not the one the image has now (owned) */
	GArray  *props;      /* insert: of struct layer_props, before it (owned) */
	gint64   next_id;    /* insert: of the first step that is recorded in it */
	nde_amend_preview_ready_fn on_ready;
	gpointer on_ready_user;
} apv;

gboolean nde_amend_preview_installed(void) {
	g_mutex_lock(&apv_mutex);
	gboolean r = apv.installed;
	g_mutex_unlock(&apv_mutex);
	return r;
}

gboolean nde_amend_preview_active(void) {
	g_mutex_lock(&apv_mutex);
	gboolean r = apv.active;
	g_mutex_unlock(&apv_mutex);
	return r;
}

gboolean nde_amend_preview_ending(void) {
	g_mutex_lock(&apv_mutex);
	gboolean r = apv.active && apv.ending;
	g_mutex_unlock(&apv_mutex);
	return r;
}

/* The image that shows the earlier state.  For a borrowed item it is that of the layer that was
 * the active one: another one can be added or selected before the insertion ends. */
static fits *apv_target(gboolean borrowed, gint host, gint item_id) {
	if (!borrowed)
		return nde_edit_target_fits(item_id);
	const flis_layer_t *lay = host ? flis_layer_get_by_id(host) : NULL;
	return !host ? gfit : lay ? lay->fit : NULL;
}

gboolean nde_edit_at_borrows_layer(gint layer_id) {
	g_mutex_lock(&apv_mutex);
	const gboolean r = apv.active && apv.insert && apv.borrowed && apv.host == layer_id;
	g_mutex_unlock(&apv_mutex);
	return r;
}

fits *nde_edit_at_borrowed_image(gint item_id) {
	g_mutex_lock(&apv_mutex);
	const gboolean r = apv.active && apv.insert && apv.borrowed && apv.item_id == item_id;
	const gint host = apv.host;
	g_mutex_unlock(&apv_mutex);
	return r ? apv_target(TRUE, host, item_id) : NULL;
}

/* The item a capture must be stamped with while an insertion is open on an
 * item that has no layer: without this the record would carry whatever layer
 * is active, which is how an insertion aimed at a merge input used to end up
 * appended to the merged result instead.  0 when not borrowing. */
gint nde_edit_at_borrowed_item(void) {
	g_mutex_lock(&apv_mutex);
	gint id = (apv.active && apv.insert && apv.borrowed) ? apv.item_id : 0;
	const gint host = apv.host;
	g_mutex_unlock(&apv_mutex);
	/* another layer can be selected meanwhile, which has its own history */
	const flis_layer_t *active = id && host ? flis_active_layer() : NULL;
	return active && active->item_id != host ? 0 : id;
}

fits *nde_true_image(fits *fit) {
	g_mutex_lock(&apv_mutex);
	fits *saved = apv.installed ? apv.saved : NULL;
	const gboolean borrowed = apv.borrowed;
	const gint item_id = apv.item_id, host = apv.host;
	g_mutex_unlock(&apv_mutex);
	return saved && fit == apv_target(borrowed, host, item_id) ? saved : fit;
}

gint64       nde_amend_preview_record_id(void)  { return apv.record_id; }
const gchar *nde_amend_preview_op_id(void)      { return apv.op_id; }
gint         nde_amend_preview_op_version(void) { return apv.op_version; }
const gchar *nde_amend_preview_params(void)     { return apv.params; }

/* Swap @incoming into @target under the display-quiesce + writer-lock
 * discipline of the commit path, then refresh the derived state.  After
 * the call @incoming holds what @target held before. */
static void apv_swap_into_target(fits *target, fits *incoming) {
	gboolean is_display = (target == gfit);
	if (is_display)
		gui_iface.set_suppress_redraws(TRUE);
	g_rw_lock_writer_lock(&target->rwlock);
	nde_commit_pixels(target, incoming);
	g_rw_lock_writer_unlock(&target->rwlock);
	if (is_display)
		gui_iface.set_suppress_redraws(FALSE);
	invalidate_stats_from_fit(target);
	/* the dialogs may be using the histograms in the GTK thread */
	g_mutex_lock(&com.histogram_mutex);
	gui_iface.invalidate_histogram();
	g_mutex_unlock(&com.histogram_mutex);
	if (is_current_image_flis())
		gui_iface.flis_invalidate_composite();
	if (is_display)
		notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
}

/* Give @state, an earlier one of the item @item_id, the header of the image: that of
 * @target or, if this is NULL, the one kept for a layer that a merge consumed.  Its plate
 * solution can be newer than that of @state.  If the pixels @moves later, @back takes it
 * to where they are in @state; NULL: this is not known.  @resampled: the size of a pixel
 * is that of @state.  FALSE if there is no memory. */
static gboolean keep_header(const fits *target, gint item_id, gboolean moves, gboolean resampled, Homography *back, fits *state) {
	fits *header = NULL;
	if (!target) {
		if (!nde_checkpoint_header_get(item_id, &header))
			return FALSE;
	} else if (!(header = nde_checkpoint_header_copy(target))) {
		return FALSE;
	}
	if (header) {
		if (moves && !back) {
			free_wcs(header);
			reset_wcsdata(header);
		} else {
			free_wcs(state);
			if (moves) {
				header->rx = header->naxes[0] = state->rx;
				header->ry = header->naxes[1] = state->ry;
				reframe_astrometry_data(header, back);
			}
		}
		if (resampled && state->keywords.pixel_size_x > 0.) {
			header->keywords.pixel_size_x = state->keywords.pixel_size_x;
			header->keywords.pixel_size_y = state->keywords.pixel_size_y;
		}
		nde_commit_restore_metadata(item_id, state, header);
		nde_fits_free(header);
	}
	update_fits_header(state);
	return TRUE;
}

static void apv_clear_state_locked(void) {
	apv.active = FALSE;
	apv.installed = FALSE;
	apv.insert = FALSE;
	apv.ending = FALSE;
	apv.session++;
	apv.borrowed = FALSE;
	apv.host = 0;
	apv.tail_failed = FALSE;
	apv.record_id = 0;
	apv.item_id = -1;
	g_free(apv.op_id);    apv.op_id = NULL;
	g_free(apv.params);   apv.params = NULL;
	apv.op_version = 0;
	apv.saved = NULL;
	apv.mask = NULL;
	apv.mask_active = FALSE;
	apv.masked = FALSE;
	if (apv.step_mask)
		nde_fits_free(apv.step_mask);
	apv.step_mask = NULL;
	apv.props = NULL;
	apv.next_id = 0;
}

void nde_amend_preview_discard(void) {
	g_mutex_lock(&apv_mutex);
	fits *saved = apv.saved;
	mask_t *mask = apv.mask;
	GArray *props = apv.props;
	if (apv.active)
		apv_clear_state_locked();
	else
		saved = NULL, mask = NULL, props = NULL;
	g_mutex_unlock(&apv_mutex);
	if (props)
		g_array_unref(props);
	if (saved) {
		nde_fits_free(saved);
	}
	if (mask)
		free_mask(mask);
}

/* An independent copy of @fit's mask, or NULL. */
static mask_t *copy_mask(const fits *fit) {
	if (!fit->mask || !fit->mask->data)
		return NULL;
	mask_t *m = calloc(1, sizeof(mask_t));
	const size_t size = (size_t)fit->rx * fit->ry * (fit->mask->bitpix / 8);
	if (m)
		m->data = malloc(size);
	if (!m || !m->data) {
		PRINT_ALLOC_ERR;
		free(m);
		return NULL;
	}
	m->bitpix = fit->mask->bitpix;
	memcpy(m->data, fit->mask->data, size);
	return m;
}

/* Make @mask (consumed, may be NULL) @target's mask. */
static void put_mask(fits *target, mask_t *mask, gboolean active) {
	gboolean quiesced = nde_commit_lock(target);
	mask_t *old = target->mask;
	target->mask = mask;
	target->mask_active = mask && active;
	nde_commit_unlock(target, quiesced);
	if (old)
		free_mask(old);
	gui_iface.on_mask_state_changed();
	if (target == gfit)
		gui_iface.update_mask_enable(mask && active);
}

static GArray *properties_of_layers(void) {
	GArray *props = g_array_new(FALSE, TRUE, sizeof(struct layer_props));
	flis_stack_reader_lock();
	for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l; l = l->next) {
		struct layer_props e = { .item_id = ((flis_layer_t *)l->data)->item_id };
		flis_layer_capture_props(l->data, &e.p);
		g_array_append_val(props, e);
	}
	flis_stack_reader_unlock();
	return props;
}

/* Give the layer @item_id the properties that are recorded as steps as they were in
 * @props.  One that was added since has those that the history tells. */
static void put_properties_back(const GArray *props, gint item_id) {
	flis_layer_props_t p = { 0 };
	gboolean found = FALSE;
	for (guint i = 0; i < props->len && !found; i++) {
		const struct layer_props *e = &g_array_index(props, struct layer_props, i);
		found = e->item_id == item_id;
		if (found)
			p = e->p;
	}
	if (!found) {
		gint blend;
		double tint[3];
		nde_compositing_fold(item_id, &p.opacity, &blend, &p.visible, &p.has_tint, tint);
		p.blend_mode = blend;
		p.tint = (flis_tint_t){ tint[0], tint[1], tint[2] };
	}
	flis_stack_writer_lock();
	flis_layer_t *lay = flis_layer_get_by_id(item_id);
	if (lay) {
		lay->opacity = p.opacity;
		lay->blend_mode = p.blend_mode;
		lay->visible = p.visible;
		lay->has_tint = p.has_tint;
		lay->layer_tint = p.tint;
	}
	flis_stack_writer_unlock();
}

/* The @inserted steps go, and so do the properties of all layers that were recorded as
 * steps since @next_id: those of the other layers are at the end of the history. */
static void drop_insertion(GArray *inserted, const GArray *props, gint64 next_id) {
	GArray *ids = g_array_new(FALSE, FALSE, sizeof(gint64)), *items = g_array_new(FALSE, FALSE, sizeof(gint));
	GPtrArray *log = nde_history_snapshot(NULL);
	g_array_append_vals(ids, inserted->data, inserted->len);
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (rec->record_id >= next_id && nde_compositing_is_op(rec->op_id)) {
			g_array_append_val(ids, rec->record_id);
			g_array_append_val(items, rec->target_item_id);
		}
	}
	if (log)
		g_ptr_array_unref(log);
	nde_history_drop_records(ids);
	for (guint i = 0; i < items->len; i++)
		put_properties_back(props, g_array_index(items, gint, i));
	g_array_unref(ids);
	g_array_unref(items);
}

/* TRUE when one of the @inserted steps resized, moved or flipped the image. */
static gboolean inserted_geometry(const GArray *inserted) {
	gboolean found = FALSE;
	GPtrArray *log = nde_history_snapshot(NULL);
	for (guint i = 0; log && i < log->len && !found; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		for (guint k = 0; k < inserted->len && !found; k++)
			found = rec->record_id == g_array_index(inserted, gint64, k) &&
			        rec->scope == NDE_SCOPE_CANVAS;
	}
	if (log)
		g_ptr_array_unref(log);
	return found;
}

/* Install the state just BEFORE record @record_id into its target image.
 * Shared by the two modes that need it: amend preview (@insert FALSE — the
 * record's own dialog reopens against the pre-K state) and edit-at (@insert
 * TRUE — ordinary operations run there and are inserted before the record). */
static gboolean apv_begin_execute(gint64 record_id, gboolean insert, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;

	if (nde_amend_preview_installed()) {
		*err = g_strdup(_("another history step is already being edited"));
		return FALSE;
	}
	if (gui_iface.is_preview_active()) {
		/* Some dialog's preview backup is armed — its backup/restore
		 * cycle and this install would fight over the same pixels. */
		*err = g_strdup(_("close the open preview dialog first"));
		return FALSE;
	}
	if ((*err = nde_edit_refused_stale()))
		return FALSE;
	nde_masks_settle();

	/* Locate + policy-check the record among the LIVE records. */
	gint item_id = 0;
	const gchar *op_id = NULL, *params = NULL;
	gint op_version = 0;
	gboolean found = FALSE;
	GPtrArray *live = nde_history_snapshot(NULL);
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id == record_id) {
			found = TRUE;
			item_id = rec->target_item_id;
			op_id = rec->op_id;
			op_version = rec->op_version;
			params = rec->params;
			/* Edit-at only needs the record as a POSITION: nothing about it
			 * is re-run, so an opaque anchor is fine. */
			if (!insert && (!nde_record_amendable(rec) || !rec->params))
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is opaque and cannot be edited"),
				                       record_id, rec->op_id ? rec->op_id : "?");
			break;
		}
	}
	fits *step_mask = NULL;
	gchar *op_id_copy = op_id ? g_strdup(op_id) : NULL;
	gchar *params_copy = params ? g_strdup(params) : NULL;
	if (live)
		g_ptr_array_unref(live);
	if (!found) {
		*err = g_strdup_printf(_("no live record with id %" G_GINT64_FORMAT), record_id);
		goto fail_free;
	}
	if (*err)
		goto fail_free;

	/* The dialog's preview pipeline works on the DISPLAYED image; refuse a
	 * record targeting a non-active FLIS layer rather than previewing one
	 * image while showing another.  An item a merge or flatten consumed is the
	 * exception that proves it: there is no layer to make active, so the
	 * display is LENT to it for the duration — for an insertion and for an
	 * amend preview alike.  The amend used to be refused here, on the grounds
	 * that the History could edit the step without a preview; what that meant
	 * in practice was that flattening a document demoted every one of its
	 * stretches to the raw key/value grid. */
	gboolean borrow = FALSE;
	if (item_id != nde_checkpoint_active_item_id()) {
		if (nde_item_is_retained_input(item_id)) {
			borrow = TRUE;
		} else {
			*err = g_strdup(_("this step targets another layer — make that layer active first"));
			goto fail_free;
		}
	}

	/* Position/freeze check + synthesis on the CURRENT chain. */
	nde_chain *chain = nde_chain_build(item_id);
	gint e = -1;
	for (guint i = 0; i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (rec->record_id == record_id) {
			e = (gint)i;
			break;
		}
	}
	if (e < 0) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " does not affect this image's pixels"),
		                       record_id);
		nde_chain_free(chain);
		goto fail_free;
	}
	if ((guint)e < chain->tail_start) {
		/* Two ways to be outside the tail, and for an insertion the second
		 * one is worth naming: the anchor is ITSELF the opaque step, so the
		 * refusal is not "something later locked you" but "you could not be
		 * re-run over what you inserted". */
		gboolean self_barrier = insert &&
				(g_array_index(chain->member_flags, guint8, e) & NDE_CHAIN_MEMBER_BARRIER);
		*err = self_barrier ?
			g_strdup_printf(_("record %" G_GINT64_FORMAT " is an opaque step: it cannot be recomputed, so nothing can be inserted before it"),
			                record_id) :
			nde_chain_lock_reason(chain, (guint)e);
		nde_chain_free(chain);
		goto fail_free;
	}
	/* The forward replay would have to restart from the layer's position
	 * just before the anchor, and the live position already embodies every
	 * record after it.  Nothing records the intermediate positions, so refuse
	 * rather than replay from a position that is not the right one. */
	if (insert && chain->has_geometry) {
		*err = g_strdup(_("this image's history moves the layer on the canvas; "
		                  "steps cannot be inserted into it yet"));
		nde_chain_free(chain);
		goto fail_free;
	}
	/* Edit-at ends by replaying members [e..end] forward over the inserted
	 * work, so refuse up front if that replay could not run — the check is
	 * cheap here and there is no way back once pixels have changed. */
	if (insert && !chain->tail_replayable) {
		GString *s = g_string_new(_("the steps after this one cannot be recomputed: "));
		for (guint i = 0; i < chain->reasons->len; i++) {
			if (i)
				g_string_append(s, "; ");
			g_string_append(s, g_ptr_array_index(chain->reasons, i));
		}
		*err = g_string_free(s, FALSE);
		nde_chain_free(chain);
		goto fail_free;
	}

	/* Synthesize pre-K: latest cached state at-or-before K, then apply the
	 * members between it and K.  The deposits made along the way are valid
	 * for the CURRENT chain (nothing has been edited yet) and make the
	 * eventual amend's tail replay restart adjacent to K. */
	guint start_idx = 0;
	nde_state *start = nde_edit_restart_state(chain, (guint)e, record_id,
	                                          &start_idx, err);
	/* Preview only: the true pixels — and the layer's real position — come
	 * back untouched on exit, so nothing is committed and nothing is carried. */
	if (start)
		start->has_pos = FALSE;
	/* A NULL restart with no error means the item was born of a composite and
	 * starts from no state at all — the same convention nde_edit_execute and
	 * nde_reorder_execute follow.  At K == 0 that leaves nothing to synthesize:
	 * there IS no state before an item's own origin, and saying so beats
	 * failing with an empty reason, which is what this did. */
	if (!start && !*err && e == 0)
		*err = g_strdup(_("this step is what produced this image — there is no "
		                  "earlier state of it to edit against"));
	fits *pre_k = (!start && *err) ? NULL :
			nde_state_release(nde_replay_apply_records(start, chain, start_idx,
			                                           (guint)e, err));
	gboolean moves = FALSE, resampled = FALSE;
	for (guint i = e; i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		resampled = resampled || !strcmp(rec->op_id, op_desc_resample.id);
		moves = moves || nde_record_is_geometry_of(rec, item_id) || nde_record_is_script_geometry(rec) || nde_step_moves_somehow(rec);
	}
	Homography back = { 0 };
	gboolean goes_back = FALSE;
	if (moves) {
		guint pos = 0;
		while (pos < chain->snapshot->len && ((nde_record *)g_ptr_array_index(chain->snapshot, pos))->record_id != record_id)
			pos++;
		nde_path now, then;
		nde_path_get(&now, chain->snapshot, chain->snapshot->len, item_id, FALSE);
		nde_path_get(&then, chain->snapshot, pos, item_id, FALSE);
		goes_back = nde_path_change(&now, &then, &back);
		nde_path_clear(&now);
		nde_path_clear(&then);
	}
	const nde_pin *mask_pin = insert ? NULL : nde_record_input(g_ptr_array_index(chain->records, e), "mask");
	const gboolean masked = mask_pin != NULL;
	if (pre_k && masked)
		step_mask = nde_state_release(nde_mask_state_get(mask_pin));
	if (pre_k && masked && !step_mask) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): its mask is no longer stored"),
		                       record_id, op_id_copy ? op_id_copy : "?");
		nde_fits_free(pre_k);
		pre_k = NULL;
	}
	nde_chain_free(chain);
	if (!pre_k) {
		if (!*err)
			*err = g_strdup(_("the state before this step could not be rebuilt"));
		goto fail_free;
	}

	/* A borrowed item has no fits of its own; the display holds its state for
	 * the duration and gives it back on the way out. */
	const gint host = borrow && is_current_image_flis() && flis_active_layer() ? flis_active_layer()->item_id : 0;
	fits *target = apv_target(borrow, host, item_id);
	if (!target) {
		*err = g_strdup(_("the record's target layer no longer exists"));
		nde_fits_free(pre_k);
		goto fail_free;
	}

	/* A replayed state has only the keywords that the steps change */
	if (!keep_header(borrow ? NULL : target, item_id, moves, resampled, goes_back ? &back : NULL, pre_k)) {
		*err = g_strdup(_("out of memory"));
		nde_fits_free(pre_k);
		goto fail_free;
	}

	/* Arm the log BEFORE installing the pixels: once the pre-K state is on
	 * screen the user can start an operation, and a capture that arrived
	 * before the point was armed would append to the end instead. */
	if (insert) {
		if (!nde_history_insert_point_set(record_id, item_id, err)) {
			nde_fits_free(pre_k);
			goto fail_free;
		}
		/* The undo stack describes the true lineage, which is about to leave
		 * the screen; Ctrl-Z against the pre-K state would restore pixels
		 * nothing in the log describes.  (Every other history edit flushes
		 * undo too, there is no meta-undo.) */
		undo_flush();
	}
	GArray *props = insert ? properties_of_layers() : NULL;
	const gint64 next_id = nde_history_next_id();

	/* A geometry step inserted here transforms the mask in place. */
	mask_t *mask = insert ? copy_mask(target) : NULL;
	const gboolean mask_active = target->mask_active;

	/* Install: after the swap pre_k holds the TRUE pixels — that is the
	 * stash the end path restores from. */
	apv_swap_into_target(target, pre_k);

	g_mutex_lock(&apv_mutex);
	apv.active = TRUE;
	apv.installed = TRUE;
	apv.insert = insert;
	apv.borrowed = borrow;
	apv.host = host;
	apv.record_id = record_id;
	apv.item_id = item_id;
	apv.op_id = op_id_copy;
	apv.op_version = op_version;
	apv.params = params_copy;
	apv.saved = pre_k;
	apv.mask = mask;
	apv.mask_active = mask_active;
	apv.masked = masked;
	apv.step_mask = step_mask;
	apv.props = props;
	apv.next_id = next_id;
	g_mutex_unlock(&apv_mutex);
	return TRUE;

fail_free:
	if (step_mask)
		nde_fits_free(step_mask);
	g_free(op_id_copy);
	g_free(params_copy);
	return FALSE;
}

gboolean nde_amend_preview_begin_execute(gint64 record_id, gchar **err) {
	return apv_begin_execute(record_id, FALSE, err);
}

gboolean nde_amend_preview_end_execute(gboolean apply, const gchar *new_params, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;

	g_mutex_lock(&apv_mutex);
	if (!apv.active || apv.insert) {
		gboolean wrong_mode = apv.insert;
		g_mutex_unlock(&apv_mutex);
		if (apply) {
			*err = g_strdup(wrong_mode ? _("an insertion point is open — finish it instead")
			                           : _("no amend preview is active"));
			return FALSE;
		}
		return TRUE;   /* tolerated: defensive cancels from destroy handlers */
	}
	gint64 record_id = apv.record_id;
	gint item_id = apv.item_id;
	gboolean borrowed = apv.borrowed;
	const gint host = apv.host;
	fits *saved = apv.saved;
	apv_clear_state_locked();
	g_mutex_unlock(&apv_mutex);

	/* Restore the true pixels FIRST (the plan's ordering contract): gfit
	 * must hold the real image again before any amend runs, so a failed
	 * amend changes nothing.  `saved` receives the pre-K/preview pixels
	 * from the swap — superseded either way.  A borrowed item has no fits of
	 * its own: the display held its state and takes its own back here, and
	 * what carries the amend to the image is the composite recompute the
	 * edit does. */
	if (saved) {
		fits *target = apv_target(borrowed, host, item_id);
		if (target) {
			apv_swap_into_target(target, saved);
		} else {
			/* The layer vanished under the preview (should be unreachable:
			 * edits are blocked while installed).  Nothing to restore into. */
			siril_log_error(_("Amend preview: the target layer no longer exists\n"));
		}
		nde_fits_free(saved);
	}

	if (apply)
		return nde_edit_execute(record_id, new_params, TRUE, err);
	return TRUE;
}

/* ======================================================================= */
/* Region-scoped tail replay                                               */
/* ======================================================================= */

/* Taken once per preview run.  The halo the crop is grown by and the records
 * replayed into that crop MUST come from the same list, or the tail runs with
 * less context than it was measured to need — hence a plan object rather than
 * two independent queries. */
struct nde_region_tail {
	nde_chain *chain;
	guint      from;   /* first tail member index (== len ⇒ empty tail) */
	int        halo;   /* Σ of the tail's declared halos */
};

/* Why @rec cannot be recomputed on a rectangle — a translated heap string —
 * or NULL when it can, in which case *halo_out receives its declared halo.
 *
 * The op's own description is preferred to its id for the message: this is
 * shown in the amend banner, and "Asinh transformation" is what the user
 * clicked, whereas "colors.asinh" is what we called it. */
static gchar *region_tail_member_reason(const nde_record *rec, guint8 flags,
                                        int *halo_out) {
	const nde_op_class *cls = nde_op_class_for(rec->op_id);
	const op_descriptor *op = cls->desc;
	const gchar *name = cls->label ? _(cls->label)
	                  : (rec->op_id ? rec->op_id : "?");

	if (flags & NDE_CHAIN_MEMBER_BARRIER)
		return g_strdup_printf(_("\"%s\" cannot be recomputed"), name);
	if (rec->tier != NDE_TIER_A)
		return g_strdup_printf(_("\"%s\" is not a replayable step"), name);
	/* Composites and joint records read OTHER items, at full size.  A
	 * composite would also be caught by the descriptor test below (it has
	 * none), but naming both separately is what makes the banner's reason
	 * useful. */
	if (cls->family == NDE_OPC_COMPOSITE || cls->family == NDE_OPC_JOINT)
		return g_strdup_printf(_("\"%s\" combines several images"), name);
	/* A multi-output step run on a crop would produce N region results and the
	 * tail would keep one, silently — so the tail would be replaying a
	 * different computation than the full chain does.  The honest version
	 * carries all N region states forward, which is only worth building
	 * against a real multi-output operation. */
	if (nde_record_output_count(rec) > 1)
		return g_strdup_printf(_("\"%s\" produces more than one image"), name);
	if (!op || !op->deserialize)
		return g_strdup_printf(_("\"%s\" is not a known operation"), name);
	if (cls->traits & NDE_OPT_GEOMETRIC)
		return g_strdup_printf(_("\"%s\" changes the image geometry"), name);
	if (!op_descriptor_is_roi_capable(op))
		return g_strdup_printf(_("\"%s\" cannot be computed on a region"), name);
	/* Parameter-completeness, in the one form the code can actually test for:
	 * replay_pre exists so a record can re-derive something from the image it
	 * is about to run on (background extraction refits from its recorded
	 * sample positions), and a crop is not that image. */
	if (op->replay_pre)
		return g_strdup_printf(_("\"%s\" re-derives its settings from the whole image"), name);
	GHashTable *kv = nde_kv_parse(rec->params);
	gboolean automatic = FALSE;
	nde_kv_get_bool(kv, "auto_replay", &automatic);
	g_hash_table_unref(kv);
	if (automatic)
		return g_strdup_printf(_("\"%s\" re-derives its settings from the whole image"), name);

	gpointer user = op->deserialize(rec->params, rec->op_version);
	if (!user)
		return g_strdup_printf(_("\"%s\": its settings could not be read"), name);
	*halo_out = op_descriptor_roi_halo(op, user);
	destroy_any_args(user);
	return NULL;
}

/* Build the plan, or NULL.  @editing NULL asks only "what is the regime?" —
 * the banner's question — and skips the op match. */
static nde_region_tail *region_tail_plan(const op_descriptor *editing,
                                         gchar **why) {
	if (why)
		*why = NULL;

	g_mutex_lock(&apv_mutex);
	/* insert mode has no "record being edited" to sit in front of the tail:
	 * what is hidden there is [anchor..head], replayed forward over inserted
	 * work at the end, and the ops that produce that work are ordinary
	 * full-image runs.  A later step. */
	gboolean applies  = apv.installed && !apv.insert && !apv.tail_failed;
	gboolean borrowed = apv.borrowed;
	gint64   record_id = apv.record_id;
	gint     item_id   = apv.item_id;
	gboolean op_match = !editing || (editing->id && apv.op_id
	                                 && !g_strcmp0(editing->id, apv.op_id));
	g_mutex_unlock(&apv_mutex);

	if (!applies || !op_match)
		return NULL;
	if (borrowed) {
		/* A merge or a flatten consumed this item, and the refusal is about
		 * the CHAIN BOUNDARY, not about coordinates — the composite record
		 * does keep the input's canvas position (nde_composite_input), so an
		 * offset is not what is missing.
		 *
		 * What is missing is everything past the boundary.  Chain membership
		 * is target_item_id, and the composite targets the item it PRODUCED,
		 * so nde_chain_build(input) stops where the input was consumed: the
		 * composite and every step built on its result sit on another item's
		 * chain and this scan cannot see them.  It would therefore report a
		 * replayable tail — truthfully, about the input in isolation — while
		 * the user is looking at a display fed through a composite that is not
		 * being replayed at all, and the banner would promise "the whole
		 * chain".
		 *
		 * The composite could not be replayed on a rectangle anyway: it reads
		 * its other inputs at full size.  Making it able to is exactly the
		 * windowed composite, which is
		 * why that is where this belongs and not in a coordinate patch. */
		if (why)
			*why = g_strdup(_("this image was merged into another, so only the "
			                  "step being edited can be previewed"));
		return NULL;
	}

	nde_chain *chain = nde_chain_build(item_id);
	gint e = -1;
	for (guint i = 0; i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (rec->record_id == record_id) {
			e = (gint)i;
			break;
		}
	}
	if (e < 0) {
		nde_chain_free(chain);
		return NULL;
	}

	int halo = 0;
	gchar *reason = NULL;
	for (guint i = (guint)e + 1; i < chain->records->len && !reason; i++) {
		int h = 0;
		reason = region_tail_member_reason(g_ptr_array_index(chain->records, i),
		                                   g_array_index(chain->member_flags, guint8, i),
		                                   &h);
		halo += h;
	}
	if (reason) {
		nde_chain_free(chain);
		if (why)
			*why = reason;
		else
			g_free(reason);
		return NULL;
	}

	nde_region_tail *plan = g_new0(nde_region_tail, 1);
	plan->chain = chain;
	plan->from  = (guint)e + 1;
	plan->halo  = halo;
	return plan;
}

nde_region_tail *nde_region_tail_begin(const op_descriptor *editing, int *halo) {
	nde_region_tail *plan = region_tail_plan(editing, NULL);
	if (plan && halo)
		*halo = plan->halo;
	return plan;
}

gboolean nde_region_tail_available(int *halo, gchar **why) {
	nde_region_tail *plan = region_tail_plan(NULL, why);
	if (!plan)
		return FALSE;
	if (halo)
		*halo = plan->halo;
	nde_region_tail_free(plan);
	return TRUE;
}

void nde_region_tail_free(nde_region_tail *plan) {
	if (!plan)
		return;
	nde_chain_free(plan->chain);
	g_free(plan);
}

/* nde_mask_pin_install for a crop: the pinned mask is item-sized, so it is cropped
 * to the same rectangle the pixels were.  Masking is per-pixel, so this is
 * exact — a masked record needs no halo of its own beyond the op's. */
static gboolean region_mask_pin_install(fits *region, const nde_record *rec,
                                        const rectangle *rect, gchar **err) {
	const nde_pin *pin = nde_record_input(rec, "mask");
	if (!pin)
		return TRUE;
	fits *mfit = nde_state_release(nde_mask_state_get(pin));
	if (!mfit) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): its mask is no longer stored"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
		return FALSE;
	}
	gboolean ok = FALSE;
	fits cropped = { 0 };
	if (rect->x >= 0 && rect->y >= 0
	    && rect->x + rect->w <= (int)mfit->rx
	    && rect->y + rect->h <= (int)mfit->ry
	    && !crop_fits_region(mfit, rect, &cropped)) {
		mask_t *m = fits_to_mask(&cropped);
		if (m) {
			region->mask = m;
			region->mask_active = TRUE;
			ok = TRUE;
		}
	}
	clearfits(&cropped);
	clearfits(mfit);
	free(mfit);
	if (!ok)
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): its mask does not fit the image"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
	return ok;
}

gboolean nde_amend_preview_mask(const op_descriptor *op, const rectangle *rect,
                                fits *work, gboolean *masked) {
	g_mutex_lock(&apv_mutex);
	if (!apv.installed || apv.insert || !op || !(op->flags & OP_MASK_CAPABLE)
			|| g_strcmp0(op->id, apv.op_id)) {
		g_mutex_unlock(&apv_mutex);
		return FALSE;
	}
	work->mask = NULL;
	work->mask_active = FALSE;
	*masked = apv.masked;
	if (apv.masked) {
		const rectangle all = { 0, 0, (int)work->rx, (int)work->ry };
		fits cropped = { 0 };
		if (!rect)
			rect = &all;
		if (rect->x >= 0 && rect->y >= 0
			&& rect->x + rect->w <= (int)apv.step_mask->rx
			&& rect->y + rect->h <= (int)apv.step_mask->ry
			&& !crop_fits_region(apv.step_mask, rect, &cropped))
			work->mask = fits_to_mask(&cropped);
		clearfits(&cropped);
		work->mask_active = work->mask != NULL;
	}
	g_mutex_unlock(&apv_mutex);
	return TRUE;
}

/* Has this run been superseded?
 *
 * Cancellation here is ROUTINE, not a fault: notify_update cancels the running
 * preview whenever a newer tick arrives (a slider drag, a moved rectangle), so
 * it fires constantly in ordinary use.  It must neither disarm the feature nor
 * say anything — the tick that superseded us is about to redraw the rectangle.
 *
 * The worker-thread test is what makes the question answerable at all.  A LIVE
 * preview runs generic_image_worker SYNCHRONOUSLY on the GTK main thread
 * (asinh.c and every other live-preview dialog), never through the job queue —
 * so nothing clears cancel_flag for it, and it still holds the 1 that the last
 * queued job's stop_processing_thread() left behind.  Polling it there reported
 * "cancelled" on every tick after the first, which silently reduced the
 * rectangle to the edited step alone.  Off the processing thread the flag says
 * nothing about us, and a tail bounded by the rectangle is short enough that
 * running it to completion is the right answer anyway. */
static gboolean region_tail_cancelled(void) {
	return processing_in_worker_thread() && !processing_should_continue();
}

gboolean nde_region_tail_apply(nde_region_tail *plan, fits *region,
                               const rectangle *rect, int max_threads) {
	g_return_val_if_fail(plan != NULL && region != NULL && rect != NULL, FALSE);

	/* The crop carries the IMAGE's own processing mask, copied by
	 * crop_fits_region.  The tail's records carry their own pinned ones, and
	 * nde_mask_pin_clear frees whatever it finds — so put the crop's aside and
	 * give it back untouched, leaving this function non-destructive of its
	 * input's mask.  (The hook for record K has already run, under that mask,
	 * before we get here.) */
	mask_t  *own_mask   = region->mask;
	gboolean own_active = region->mask_active;
	region->mask = NULL;
	region->mask_active = FALSE;

	gchar *err = NULL;
	gboolean cancelled = FALSE;
	for (guint i = plan->from; i < plan->chain->records->len && !err; i++) {
		const nde_record *rec = g_ptr_array_index(plan->chain->records, i);
		if (region_tail_cancelled()) {
			cancelled = TRUE;
			break;
		}
		/* Vetted by region_tail_member_reason when the plan was built. */
		const op_descriptor *op = op_descriptor_by_id(rec->op_id);
		gpointer user = op->deserialize(rec->params, rec->op_version);
		if (!user) {
			err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): parameters failed to parse"),
			                      rec->record_id, rec->op_id);
			break;
		}
		if (!region_mask_pin_install(region, rec, rect, &err)) {
			destroy_any_args(user);
			break;
		}
		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		if (!args) {
			destroy_any_args(user);
			nde_mask_pin_clear(region);
			err = g_strdup(_("out of memory"));
			break;
		}
		args->fit         = region;     /* PRIVATE fits, as every replay demands */
		args->op          = op;
		args->user        = user;
		args->nde_replay  = TRUE;
		args->mask_aware  = (region->mask != NULL);
		args->max_threads = max_threads;
		gint64 outer = nde_replay_current_record_id();
		nde_replay_set_current_record(rec->record_id);
		int rc = GPOINTER_TO_INT(generic_image_worker(args));
		nde_replay_set_current_record(outer);
		free_generic_img_args(args);    /* frees user through its destructor */
		nde_mask_pin_clear(region);
		invalidate_stats_from_fit(region);	/* the next step may calculate with them */
		/* NO nde_snapstore_deposit here, deliberately: these are region-sized
		 * intermediates and depositing one would let a later FULL replay
		 * restart from a rectangle.
		 *
		 * The rule for whoever teaches the replay to carry N results: a
		 * multi-output record's secondary outputs get deposited so a later
		 * replay of THAT item hits the cache — and that deposit belongs on the
		 * full-image path only, for the same reason as this one.  Today the
		 * question cannot arise, because a multi-output record is refused from
		 * a tail outright (region_tail_member_reason).  That refusal is the
		 * temporary half; this rule is the permanent one. */
		if (rc) {
			/* A hook that polls the cancel flag reports failure when a newer
			 * tick supersedes this one; same routine cancellation, one layer
			 * down. */
			if (region_tail_cancelled())
				cancelled = TRUE;
			else
				err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) failed to apply"),
				                      rec->record_id, rec->op_id);
			break;
		}
	}

	region->mask = own_mask;
	region->mask_active = own_active;

	if (cancelled)
		return FALSE;
	if (!err)
		return TRUE;

	/* Sticky degrade: say it once, then stop trying.  The alternative is this
	 * message on every slider tick, which buries itself. */
	g_mutex_lock(&apv_mutex);
	gboolean first = !apv.tail_failed;
	apv.tail_failed = TRUE;
	g_mutex_unlock(&apv_mutex);
	if (first)
		siril_log_error(_("Region preview: the later steps could not be recomputed "
		                  "(%s); showing this step alone.\n"), err);
	g_free(err);
	return FALSE;
}

/* ======================================================================= */
/* Edit at / insert before K                                               */
/* ======================================================================= */

/* Same install as the amend preview, but the exit verb differs: instead of
 * re-running the anchor with new parameters, the operations the user ran
 * against the pre-anchor state are already IN the log (nde_history_append
 * inserted them before the anchor), and finishing replays the anchor and
 * everything after it forward over them.
 *
 * Note what is NOT replayed: the inserted steps themselves.  Their result is
 * the pixels sitting in the target, so their tier is irrelevant — inserting
 * an opaque python write is as legal as inserting a Tier-A op, it just
 * freezes everything before it for future edits, which is the ordinary
 * barrier rule.  What must be replayable is [anchor..end], and that is
 * checked when the point is armed, before anything changes. */

gboolean nde_edit_at_begin_execute(gint64 record_id, gchar **err) {
	return apv_begin_execute(record_id, TRUE, err);
}

gboolean nde_edit_at_end_execute(gboolean apply, gchar **err) {
	g_return_val_if_fail(err != NULL, FALSE);
	*err = NULL;

	g_mutex_lock(&apv_mutex);
	if (!apv.active || !apv.insert) {
		g_mutex_unlock(&apv_mutex);
		if (apply) {
			*err = g_strdup(_("no insertion point is open"));
			return FALSE;
		}
		return TRUE;   /* tolerated: defensive cancels from destroy handlers */
	}
	gint64 anchor_id = apv.record_id;
	gint item_id = apv.item_id;
	gboolean borrowed = apv.borrowed;
	const gint host = apv.host;
	fits *saved = apv.saved;
	mask_t *mask = apv.mask;
	gboolean mask_active = apv.mask_active;
	g_autoptr(GArray) props = apv.props;
	const gint64 next_id = apv.next_id;
	apv_clear_state_locked();
	g_mutex_unlock(&apv_mutex);

	gboolean disturbed = nde_history_insert_point_disturbed();
	GArray *inserted = nde_history_insert_point_clear();

	/* Restore the true pixels and metadata first, exactly as the amend
	 * preview does.  `saved` comes back holding the pre-anchor state PLUS
	 * whatever was inserted — the starting point for the forward replay. */
	fits *target = apv_target(borrowed, host, item_id);
	/* With them goes the mask, which an inserted geometry step has transformed:
	 * that one is kept aside for the result. */
	mask_t *new_mask = NULL;
	guint new_rx = 0, new_ry = 0;
	if (target && inserted_geometry(inserted)) {
		new_rx = target->rx;
		new_ry = target->ry;
		new_mask = copy_mask(target);
		apv_swap_into_target(target, saved);
		put_mask(target, mask, mask_active);
		/* the steps are replayed on @saved: each installs the mask it needs */
		if (saved->mask)
			free_mask(saved->mask);
		saved->mask = NULL;
		saved->mask_active = FALSE;
	} else {
		if (target)
			apv_swap_into_target(target, saved);
		else
			siril_log_error(_("Edit at: the target layer no longer exists\n"));
		if (mask)
			free_mask(mask);
	}

	gboolean commit = apply && target && inserted->len > 0 && !disturbed;
	if (!commit) {
		if (new_mask)
			free_mask(new_mask);
		nde_fits_free(saved);
		/* Nothing is committed, so the inserted records describe pixels that
		 * no longer exist anywhere.  Drop them.  If there is none to apply, only
		 * other layers were changed: they stay so. */
		if (!apply || inserted->len > 0)
			drop_insertion(inserted, props, next_id);
		/* one that was set for the image at the point; with steps to apply, the
		 * new pixels do this */
		flis_stack_writer_lock();
		for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l; l = l->next)
			flis_layer_drop_unfitting_lmask(l->data);
		flis_stack_writer_unlock();
		gboolean abandoned = apply && disturbed && inserted->len > 0;
		g_array_unref(inserted);
		undo_flush();
		gui_iface.set_progress(PROGRESS_RESET,
		                       abandoned ? _("Insertion abandoned")
		                                 : _("Insertion point closed"));
		if (abandoned) {
			*err = g_strdup(_("an operation changed the document while the "
			                  "insertion point was open — the inserted steps "
			                  "were discarded"));
			return FALSE;
		}
		return TRUE;
	}

	gint64 first_inserted = g_array_index(inserted, gint64, 0);
	nde_trial *trial = nde_trial_new(item_id);
	nde_trial_is_done(trial, inserted);
	GPtrArray *old_pins = nde_history_snapshot(NULL);
	const gboolean masks_ok = nde_trial_prepare(trial, err);
	if (masks_ok)
		nde_trial_commit(trial);

	/* Replay the anchor and everything after it over the inserted work. */
	nde_chain *chain = nde_chain_build(item_id);
	gint k = -1;
	for (guint i = 0; i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (rec->record_id == anchor_id) {
			k = (gint)i;
			break;
		}
	}
	/* The pool floor for this edit, by POSITION: the inserted records took
	 * the largest ids in the log while landing mid-chain, so first_inserted
	 * as a floor would evict nothing positioned after the insertion.  From
	 * the earliest inserted member (or the anchor, if none of them is a
	 * member); from 0 — the whole item's pool — if neither can be found. */
	gint64 inval_floor = 0;
	{
		guint from = k >= 0 ? (guint)k : G_MAXUINT;
		for (guint i = 0; i < chain->records->len && i < from; i++) {
			const nde_record *rec = g_ptr_array_index(chain->records, i);
			for (guint j = 0; j < inserted->len; j++) {
				if (rec->record_id == g_array_index(inserted, gint64, j)) {
					from = i;
					break;
				}
			}
		}
		if (from != G_MAXUINT)
			inval_floor = nde_chain_invalidation_floor(chain, from, first_inserted);
	}
	nde_state *result = NULL;
	/* The mask that the inserted steps transformed was the present one: that
	 * is right for a mask the history cannot make, if no later step changes
	 * the geometry again. */
	gboolean last_geometry = TRUE;
	for (guint i = MAX(k, 0); i < chain->records->len; i++)
		last_geometry = last_geometry && !nde_record_is_geometry_of(g_ptr_array_index(chain->records, i), item_id);
	if (new_mask && (!masks_ok || !last_geometry ||
	                 !nde_trial_offer_mask(trial, item_id, new_rx, new_ry, new_mask)))
		free_mask(new_mask);
	if (!masks_ok) {
		/* said in @err */
	} else if (k < 0) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " is no longer part of this image's history"),
		                       anchor_id);
	} else if ((guint)k < chain->tail_start || !chain->tail_replayable) {
		/* An inserted opaque step became a barrier that swallowed the anchor
		 * (it has no output checkpoint, or one of the later steps cannot
		 * replay from it). */
		*err = g_strdup(_("the steps after the insertion point can no longer be recomputed"));
	} else if (borrowed) {
		/* The item has no layer to receive a result: what the insertion
		 * changed reaches the image only through the composites that consumed
		 * it, exactly as an AMEND on the same item does.  The display already
		 * holds its true pixels again, and the cascade overwrites them with
		 * the recomputed merge. */
		gui_iface.set_progress(0.f, _("Recomputing edit history..."));
		nde_snapstore_invalidate_from(item_id, inval_floor);
		nde_fits_free(saved);
		saved = NULL;
		/* Joint records after the insertion read this item's changed prefix —
		 * their other participants need recomputing too. */
		GArray *jt = nde_edit_joint_targets(item_id, first_inserted, FALSE);
		const gboolean ok = nde_look_ahead(item_id, trial, NULL, jt, FALSE, err);
		if (ok) {
			nde_cascade_from(item_id, trial, jt, FALSE);
			nde_trial_free(trial);
			nde_chain_free(chain);
			if (old_pins)
				g_ptr_array_unref(old_pins);
			g_array_unref(inserted);
			nde_edit_finish(NULL, _("Insertion applied"));
		}
		g_array_unref(jt);
		if (ok)
			return TRUE;
	} else {
		gui_iface.set_progress(0.f, _("Recomputing edit history..."));
		/* Cached states at or after the insertion describe the pre-insert
		 * lineage; the replay re-deposits fresh ones as it goes. */
		nde_snapstore_invalidate_from(item_id, inval_floor);
		/* A positionless state: a chain that moves the layer is refused an
		 * insertion point in the first place (apv_begin_execute), so there is
		 * no position to restart from — and the layer's current one is not it,
		 * embodying as it does every record after the anchor. */
		result = nde_replay_apply_records(nde_state_new(saved), chain, (guint)k,
		                                  chain->records->len, err);
		saved = NULL;   /* consumed either way */
	}
	/* Joint records after the insertion read the changed prefix. */
	GArray *jt = nde_edit_joint_targets(item_id, first_inserted, FALSE);
	if (result && !nde_look_ahead(item_id, trial, result, jt, FALSE, err))
		g_clear_pointer(&result, nde_state_free);
	nde_chain_free(chain);

	if (!result) {
		if (saved) {
			nde_fits_free(saved);
		}
		nde_snapstore_invalidate_from(item_id, inval_floor);
		/* The target already holds the true pixels; take the log back to
		 * match them so the two never disagree. */
		drop_insertion(inserted, props, next_id);
		nde_history_set_mask_pins(old_pins);
		if (old_pins)
			g_ptr_array_unref(old_pins);
		nde_trial_free(trial);
		g_array_unref(jt);
		g_array_unref(inserted);
		undo_flush();
		gui_iface.set_progress(PROGRESS_RESET, _("Insertion failed — nothing was changed"));
		return FALSE;
	}
	g_array_unref(inserted);
	if (old_pins)
		g_ptr_array_unref(old_pins);

	/* No log commit: the inserted records were written to the log as they ran,
	 * so it already says what these pixels are. */
	nde_commit_ctx cc = {
		.item_id = item_id,
		.target  = target,
		.result  = result,
		.trial   = trial,
	};
	if (!nde_commit_replayed(&cc, NULL, NULL, err)) {
		nde_trial_free(trial);
		g_array_unref(jt);
		gui_iface.set_progress(PROGRESS_RESET, _("Insertion failed — nothing was changed"));
		return FALSE;
	}

	nde_cascade_from(item_id, trial, jt, FALSE);
	nde_trial_free(trial);
	g_array_unref(jt);

	nde_edit_finish(target, _("Edit history updated"));
	return TRUE;
}

gboolean nde_edit_at_refuses_op(const char *what) {
	g_mutex_lock(&apv_mutex);
	gboolean open = apv.active && apv.insert;
	g_mutex_unlock(&apv_mutex);
	if (!open)
		return FALSE;
	siril_log_error(_("%s cannot be done while a step is being inserted into the "
	                  "edit history — finish or cancel the insertion first\n"),
	                what ? what : _("This operation"));
	return TRUE;
}

gboolean nde_amend_refuses_op(const char *what) {
	if (processing_is_reserved_for_replay())
		return FALSE;
	if (processing_script_refuses(what))
		return TRUE;
	g_mutex_lock(&apv_mutex);
	gboolean open = apv.active && !apv.insert;
	g_mutex_unlock(&apv_mutex);
	if (!open)
		return FALSE;
	siril_log_error(_("%s cannot be done while a history step is being edited "
	                  "— apply or close its dialog first\n"),
	                what ? what : _("This operation"));
	return TRUE;
}

gboolean nde_history_edit_refuses_op(const char *what) {
	return nde_edit_at_refuses_op(what) || nde_amend_refuses_op(what);
}

gboolean nde_edit_at_active(void) {
	g_mutex_lock(&apv_mutex);
	gboolean r = apv.active && apv.insert;
	g_mutex_unlock(&apv_mutex);
	return r;
}

void nde_edit_at_warn_not_kept(const char *what) {
	if (nde_edit_at_active())
		siril_log_warning(_("%s: the result can be used while steps are being inserted into the edit "
		                    "history, but it is not kept when the insertion is finished or cancelled\n"), what);
}

gint64 nde_edit_at_record_id(void) {
	g_mutex_lock(&apv_mutex);
	gint64 id = (apv.active && apv.insert) ? apv.record_id : 0;
	g_mutex_unlock(&apv_mutex);
	return id;
}

/* ---- GUI wrappers (job spawning + main-thread ready callback) ---------- */

static gboolean apv_ready_idle(gpointer p) {
	gboolean ok = (GPOINTER_TO_INT(p) == 0);
	nde_amend_preview_ready_fn cb = apv.on_ready;
	gpointer user = apv.on_ready_user;
	apv.on_ready = NULL;
	apv.on_ready_user = NULL;
	gui_iface.redraw_image(REDRAW_ALL);
	/* The conductor already released SLOT_REPLAY before this idle ran, so the
	 * slot is free: the dialog the callback opens can run its preview jobs
	 * immediately. */
	if (cb)
		cb(ok, user);
	return G_SOURCE_REMOVE;
}

static gpointer apv_begin_worker(gpointer p) {
	gint64 record_id = *(gint64 *)p;
	g_free(p);
	gchar *errmsg = NULL;
	gboolean ok = nde_amend_preview_begin_execute(record_id, &errmsg);
	if (!ok)
		siril_log_error(_("Cannot edit this history step: %s\n"), errmsg ? errmsg : "?");
	g_free(errmsg);
	siril_add_idle(apv_ready_idle, GINT_TO_POINTER(ok ? 0 : 1));
	return GINT_TO_POINTER(ok ? 0 : 1);
}

gboolean nde_amend_preview_start(gint64 record_id,
                                 nde_amend_preview_ready_fn on_ready,
                                 gpointer user) {
	if (nde_amend_preview_active()) {
		siril_log_error(_("Another history step is already being edited\n"));
		return FALSE;
	}
	if (edit_refused(record_id, 0))
		return FALSE;
	/* Asked now for the end as well, which replays the later steps. */
	if (!nde_script_consent_ask(record_id, 0, TRUE))
		return FALSE;
	apv.on_ready = on_ready;
	apv.on_ready_user = user;
	gint64 *id = g_new(gint64, 1);
	*id = record_id;
	if (!replay_conductor_start(apv_begin_worker, id, NULL)) {
		apv.on_ready = NULL;
		apv.on_ready_user = NULL;
		g_free(id);
		return FALSE;
	}
	return TRUE;
}

struct apv_end_job {
	gboolean apply;
	gchar *new_params;
	guint session;   /* the one to end */
};

static void apv_end_job_free(struct apv_end_job *job) {
	g_free(job->new_params);
	g_free(job);
}

static gpointer apv_end_worker(gpointer p) {
	struct apv_end_job *job = p;
	gchar *errmsg = NULL;
	gboolean ok = nde_amend_preview_end_execute(job->apply, job->new_params, &errmsg);
	if (!ok)
		siril_log_error(_("Edit history change failed: %s\n"), errmsg ? errmsg : "?");
	g_free(errmsg);
	apv_end_job_free(job);
	siril_add_idle(nde_edit_done_idle, NULL);
	return GINT_TO_POINTER(ok ? 0 : 1);
}

/* Start the end as soon as the slot is free. */
static gboolean apv_end_retry(gpointer p) {
	struct apv_end_job *job = p;
	g_mutex_lock(&apv_mutex);
	gboolean over = !apv.active || apv.session != job->session;
	g_mutex_unlock(&apv_mutex);
	if (over) {
		apv_end_job_free(job);
		return G_SOURCE_REMOVE;
	}
	return replay_conductor_try_start(apv_end_worker, job, NULL) ?
			G_SOURCE_REMOVE : G_SOURCE_CONTINUE;
}

gboolean nde_amend_preview_end(gboolean apply, const gchar *new_params) {
	/* Without the GUI there is no main loop to wait with */
	const gboolean can_wait = !com.headless && processing_script_kind() == NOT_A_SCRIPT;
	g_mutex_lock(&apv_mutex);
	if (!apv.active || apv.ending) {
		g_mutex_unlock(&apv_mutex);
		return !apply;
	}
	struct apv_end_job *job = g_new0(struct apv_end_job, 1);
	job->apply = apply;
	job->new_params = g_strdup(new_params);
	job->session = apv.session;
	apv.ending = TRUE;
	g_mutex_unlock(&apv_mutex);

	if (can_wait) {
		if (!replay_conductor_try_start(apv_end_worker, job, NULL)) {
			siril_log_message(_("The history step will be updated when the "
			                    "current operation has finished\n"));
			g_timeout_add(50, apv_end_retry, job);
		}
		return TRUE;
	}
	gboolean ok;
	if (!replay_conductor_start(apv_end_worker, job, &ok)) {
		apv_end_job_free(job);
		g_mutex_lock(&apv_mutex);
		apv.ending = FALSE;
		g_mutex_unlock(&apv_mutex);
		return FALSE;
	}
	return ok;
}

static gpointer edit_at_begin_worker(gpointer p) {
	gint64 record_id = *(gint64 *)p;
	g_free(p);
	gchar *errmsg = NULL;
	gui_iface.preview_op_begin();
	gboolean ok = nde_edit_at_begin_execute(record_id, &errmsg);
	gui_iface.preview_op_end(ok);
	if (!ok)
		siril_log_error(_("Cannot insert before this history step: %s\n"),
		                errmsg ? errmsg : "?");
	g_free(errmsg);
	siril_add_idle(apv_ready_idle, GINT_TO_POINTER(ok ? 0 : 1));
	return GINT_TO_POINTER(ok ? 0 : 1);
}

gboolean nde_edit_at_start(gint64 record_id,
                           nde_amend_preview_ready_fn on_ready, gpointer user) {
	if (nde_amend_preview_active()) {
		siril_log_error(_("Another history step is already being edited\n"));
		return FALSE;
	}
	if (edit_refused(record_id, 0))
		return FALSE;
	/* Asked now for the end as well, which replays the later steps. */
	if (!nde_script_consent_ask(record_id, 0, TRUE))
		return FALSE;
	apv.on_ready = on_ready;
	apv.on_ready_user = user;
	gint64 *id = g_new(gint64, 1);
	*id = record_id;
	gboolean ok;
	if (!replay_conductor_start(edit_at_begin_worker, id, &ok)) {
		apv.on_ready = NULL;
		apv.on_ready_user = NULL;
		g_free(id);
		return FALSE;
	}
	return ok;
}

static gpointer edit_at_end_worker(gpointer p) {
	gboolean apply = (GPOINTER_TO_INT(p) != 0);
	gchar *errmsg = NULL;
	gui_iface.preview_op_begin();
	gboolean ok = nde_edit_at_end_execute(apply, &errmsg);
	gui_iface.preview_op_end(ok);
	if (!ok)
		siril_log_error(_("Edit history change failed: %s\n"), errmsg ? errmsg : "?");
	g_free(errmsg);
	siril_add_idle(nde_edit_done_idle, NULL);
	return GINT_TO_POINTER(ok ? 0 : 1);
}

gboolean nde_edit_at_end(gboolean apply) {
	if (!nde_edit_at_active())
		return !apply;
	gboolean ok;
	return replay_conductor_start(edit_at_end_worker, GINT_TO_POINTER(apply ? 1 : 0), &ok) && ok;
}
