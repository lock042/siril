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
#ifndef _NDE_CHECKPOINT_H_
#define _NDE_CHECKPOINT_H_

/**
 * \file nde_checkpoint.h
 * \brief In-session baseline pixel-snapshot store for nondestructive editing.
 *
 * Replay rebuilds a document's pixels from a per-item BASELINE
 * checkpoint through the recorded op chain.  This module keeps that baseline:
 * the pre-op pixels of the FIRST operation captured against a layer item_id
 * (−1 = plain single image), snapshotted to a delete-on-close swap file so
 * the working set stays out of RAM, exactly like the undo swap cache.
 *
 * The checkpoints belong to the loaded image (com.uniq) and go with it.  When
 * there is none — a sequence frame is displayed — storing does nothing.
 *
 * Keyed by layer item_id.  A baseline is taken ONCE, at the first capture
 * touching that item — later ensure() calls are cheap no-ops, so the stored
 * pixels always reflect the pre-FIRST-op state (never a later intermediate).
 *
 * Threading: guarded by an internal GMutex that is a strict LEAF in the lock
 * order — it acquires no other lock and never blocks while held.  Fits copies
 * and swap-file I/O are performed OUTSIDE the lock (the registry only holds
 * swap-file handles, never pixel work).  It must NEVER be held together with
 * the nde history mutex.  All public functions are callable from any thread.
 *
 * Lifetime coupling: the swap-file
 * storage is deliberately FACTORED (a clean write/read pair) so it can later
 * become the shared refcounted snapshot store that undo and NDE both draw on.
 * Nothing here may assume checkpoints and undo entries have independent
 * lifetimes.
 */

#include <glib.h>

#include "core/nde/nde_state.h"
#include "core/siril.h"

struct nde_pin;     /* nde_history.h */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Snapshot @pre (PRE-op pixels) as the baseline for @item_id if none is
 * recorded yet; a cheap no-op when one already exists.  The fits is
 * deep-copied to a delete-on-close swap file OUTSIDE the registry lock, so
 * this may be called from a worker thread while other locks are held.
 * @pre must be a fully-populated single image (DATA_USHORT or DATA_FLOAT).
 * A NULL @pre or a fits with no pixel buffer is ignored.
 *
 * Only an item with NO pixel history gets one (nde_item_has_pixel_history):
 * pixels that already contain a recorded step are not an origin, and storing
 * them would make a replay apply that step twice.  Call it before appending
 * the operation's own record.  The guard takes the history leaf mutex, so the
 * caller must hold neither it nor cp_mutex.  When the snapshot cannot be
 * written the item is announced once per document (reset by
 * nde_retention_notice_reset()) as having a history that cannot be edited.
 *
 * A layer's value includes where it sits (nde_state.h), and this records the
 * position @item_id's layer has AT THE MOMENT OF THE CALL — which is the
 * position the pre-op pixels go with, because the operation that will move the
 * layer has not run yet.  So there is nothing extra for a caller to pass, and
 * nothing to forget: seed the baseline before you operate and the position
 * comes with it.
 */
void nde_checkpoint_baseline_ensure(const fits *pre, gint item_id);

/**
 * Same, for pixels whose position was snapshotted EARLIER.  Provenance capture
 * runs after the hook, by which time a geometry op has already moved the
 * layer, so it carries the pre-op state (pixels and position together) from
 * job start and hands the whole of it over here.
 */
void nde_checkpoint_baseline_ensure_at(const nde_state *pre, gint item_id);

/* ---- before an operation changes something ------------------------------- *
 * An operation is carried out only if what the history needs of it could be
 * stored.  So it stores this first, adding it up in an nde_stored = { 0 }; if one
 * of these functions returns FALSE, or the operation fails for another reason,
 * nde_stored_withdraw() removes it again and nothing may be changed.  Afterwards
 * nde_stored_done().  The record finds the starting state and the mask where they
 * are; the result is handed over by nde_capture_req.stored. */
struct nde_snap;
typedef struct nde_stored {
	GArray          *baselines;     /* that are new, struct new_baseline */
	struct nde_snap *result;
	gboolean         masks;         /* nde_mask_states_hold() */
} nde_stored;

/** What a replay of @item_id starts from, if there is nothing yet: @pre. */
gboolean nde_store_baseline_at(nde_stored *s, const nde_state *pre, gint item_id);
gboolean nde_store_baseline(nde_stored *s, const fits *pre, gint item_id);
/** If @item_id has a starting state, but no step: something else changed the image,
 *  and this state is @now instead. */
gboolean nde_store_baseline_anew(nde_stored *s, const fits *now, gint item_id);
/** The mask @mfit (as from mask_to_fits()) that the operation goes through. */
gboolean nde_store_mask(nde_stored *s, const fits *mfit, gint item_id, gint64 record_id);
/** The same of the processing mask of @fit, if it is active.  @item_id: 0 for none. */
gboolean nde_store_mask_of(nde_stored *s, const fits *fit, gint item_id);
/** The result, for a step that cannot be calculated again. */
gboolean nde_store_result(nde_stored *s, const fits *post);
/** The same if @snap has it already; NULL: then it is @post. */
gboolean nde_store_result_again(nde_stored *s, const struct nde_snap *snap, const fits *post);
void nde_stored_withdraw(nde_stored *s);
void nde_stored_done(nde_stored *s);

/**
 * Load @item_id's baseline value (caller nde_state_free()s), or NULL when none
 * is recorded.  Pixel-exact with what was passed to ensure()/adopt() —
 * baselines round-trip losslessly.
 */
nde_state *nde_checkpoint_baseline_get(gint item_id);

/** The keywords, header text and HISTORY of a layer that a merge consumes, for its
 *  return: a replay gives the pixels and a few keywords only.  Stored as @fit without
 *  its pixels; FALSE without memory.  _get() gives a copy that the caller clears and
 *  frees, or NULL if there is none. */
gboolean nde_checkpoint_header_store(const fits *fit, gint item_id);
gboolean nde_checkpoint_header_get(gint item_id, fits **out);
/** Such a copy of the header of @fit; NULL without memory. */
fits *nde_checkpoint_header_copy(const fits *fit);

/** TRUE when a baseline is recorded for @item_id. */
gboolean nde_checkpoint_baseline_exists(gint item_id);
/** The baseline of @item_id or, if @record_id is not 0, the output of that step without the
 *  pixels (nde_snap_read_header()).  NULL if there is none. */
fits *nde_checkpoint_start_header(gint item_id, gint64 record_id);
/** TRUE when it is that of an 8-bit image, whatever the image is now. */
gboolean nde_checkpoint_baseline_is_8bit(gint item_id);

/** TRUE when there should be one, but it could not be stored (no space in the
 *  swap folder).  A file saved without it could never be edited again. */
gboolean nde_checkpoint_baseline_lost(gint item_id);

/** Where @item_id's baseline says the layer was, without reading its pixels
 *  back.  A geometry chain cannot be replayed without one — see nde_state.h.
 *  @pos_x / @pos_y may be NULL; the predicate spelling reads better where only
 *  the answer is wanted. */
gboolean nde_checkpoint_baseline_position(gint item_id, gint *pos_x, gint *pos_y);
gboolean nde_checkpoint_baseline_has_position(gint item_id);

/** Record (@pos_x, @pos_y) as the position of every checkpoint of @item_id
 *  that has none — its baseline and its barrier outputs.  The plain → FLIS
 *  promote calls this for the new base layer: checkpoints taken of a plain
 *  image carry no position, because a plain image has no canvas, and without
 *  one no geometry step of the layer could be replayed afterwards. */
void nde_checkpoint_place_item(gint item_id, gint pos_x, gint pos_y);
/** All stored states of @item_id move: a canvas step before them was undone or redone. */
void nde_checkpoint_shift_item(gint item_id, gint dx, gint dy);
/** The same if a replay repeats that step, the record @after_id: only what later steps stored
 *  as their results moves. */
void nde_checkpoint_shift_results(gint item_id, gint64 after_id, gint dx, gint dy);

/**
 * Adopt @src as the baseline for @item_id, replacing any existing one.  Used
 * by the FLIS loader to install persisted NDE_BASE HDUs, which carry the
 * position they were saved with.  Deep-copies @src to a swap file; @src is NOT
 * taken over (caller keeps ownership).  Unlike ensure(), adopt overwrites —
 * the on-disk baseline is authoritative on load.
 */
void nde_checkpoint_baseline_adopt(const nde_state *src, gint item_id);

/** Replace the baseline of @item_id by @s, whose reference is taken over. */
struct nde_snap;
void nde_checkpoint_baseline_replace(struct nde_snap *s, gint item_id);

/** What an edit is going to replace a baseline by: stored already, or in memory. */
typedef struct {
	struct nde_snap *snap;
	nde_state       *state;    /* if @snap is NULL */
} nde_start;

/** Let the calling thread, until it calls this with NULL, find these baselines
 *  (item_id -> nde_start*) in place of the real ones: nde_trial.h. */
void nde_checkpoint_overlay_baselines(GHashTable *starts);

/** Drop the baseline AND output checkpoints for @item_id (layer removed). */
void nde_checkpoint_drop(gint item_id);

/** Drop every checkpoint (document closed / new document loaded). */
void nde_checkpoint_purge(void);

/** Set com.uniq, which must be NULL, to a newly allocated image, so that a thread
 *  looking a checkpoint up sees either no image or a complete one. */
void nde_checkpoint_attach_current(single *uniq);

/** Drop every checkpoint and set com.uniq to NULL, in one step with respect to
 *  the threads that may be looking a checkpoint up.  Returns what com.uniq was,
 *  for release_current_single() to free: nobody else should call this. */
single *nde_checkpoint_detach_current(void);

/** Forget which items were told their baseline could not be stored, so the
 *  next document warns afresh.  Called from nde_retention_notice_reset(). */
void nde_checkpoint_notice_reset(void);

/* ---- output checkpoints (barriers) ----------
 * A barrier record's POST-op pixels, keyed by record_id: the restart point
 * that lets everything after the barrier stay editable.  Same lossless /
 * leaf-lock discipline as baselines; a checkpoint dies with its record
 * (delete, dead-tail truncation), its layer (drop) or the document
 * (purge).                                                                */

/** Store @post as the output checkpoint of @record_id (overwrites), together
 *  with where @item_id's layer is standing — which, this being the POST-op
 *  state, is where the operation just left it. */
void nde_checkpoint_output_store(const fits *post, gint64 record_id, gint item_id);

/**
 * Adopt @src as the output checkpoint of @record_id (owning layer @item_id),
 * replacing any existing one.  Used by the FLIS loader to install persisted
 * NDE_CKPT HDUs.  Deep-copies @src to a swap file; @src is NOT taken over
 * (caller keeps ownership).  Mirrors nde_checkpoint_baseline_adopt.
 */
void nde_checkpoint_output_adopt(const nde_state *src, gint64 record_id, gint item_id);

/** Load a copy of @record_id's output checkpoint (caller nde_state_free()s). */
nde_state *nde_checkpoint_output_get(gint64 record_id);

/** nde_checkpoint_output_store() of a snapshot, which is taken over. */
void nde_checkpoint_output_take(struct nde_snap *snap, gint64 record_id, gint item_id);

/** The same for a result that an edit has calculated again.  @snap has the position that
 *  belongs to it, if there is one. */
void nde_checkpoint_output_replace(struct nde_snap *snap, gint64 record_id, gint item_id);

gboolean nde_checkpoint_output_exists(gint64 record_id);

/** As nde_checkpoint_baseline_lost(), for an output checkpoint. */
gboolean nde_checkpoint_output_lost(gint64 record_id);

/** Drop one output checkpoint, with the masks that the record made. */
void nde_checkpoint_output_drop(gint64 record_id);

/** The same for a record that was deleted or truncated.  The masks stay: another step
 *  can still use them (nde_mask_states_collect). */
void nde_checkpoint_result_drop(gint64 record_id);

/* ---- pin coordinates ----------------------------------------------------
 * An input pin names {item, record}, where record 0 means "that item's
 * baseline" and anything else means that record's output (nde_history.h).
 * These three wrap the choice so the convention lives in one place rather
 * than at every pin-resolving site.                                        */

nde_state *nde_checkpoint_get_at(gint item_id, gint64 record_id);
gboolean   nde_checkpoint_exists_at(gint item_id, gint64 record_id);

/* ---- stored masks -------------------------------------------------------
 * The mask that an operation ran through, for its replay.  The place in the
 * history of the mask does not say its content (see nde_pin), so the content
 * has a number, a checksum, and the pin has this number.  An unchanged mask is
 * stored once. */

/** The number of the content of @mfit, a mask as mask_to_fits() gives it; 0 if
 *  it has none. */
guint64 nde_mask_state_of(const fits *mfit);

/** Store @mfit, unless it is there; @record_id is the last record of the mask
 *  @item_id.  Returns the number for the pin, also if there was no space. */
guint64 nde_mask_state_store(const fits *mfit, gint item_id, gint64 record_id);

/** The mask that a pin names, NULL (FALSE) if it is not there.  It is not given
 *  out if it is not certain that it is the right one: nde_masks_settle(). */
nde_state *nde_mask_state_get(const struct nde_pin *pin);
gboolean   nde_mask_state_exists(const struct nde_pin *pin);

/** Free the masks that no pin of the history names any more. */
void nde_mask_states_collect(void);

/** Between TRUE and FALSE nothing is freed that way: an edit stores masks before
 *  the history names them. */
void nde_mask_states_hold(gboolean hold);

/* Plain → FLIS promote: move the baseline and every output checkpoint
 * tagged for @from_item onto @to_item (see flis_promote_from_gfit). */
void nde_checkpoint_rebind_item(gint from_item, gint to_item);

/* ---- retention (policy lives in nde_retention.c) --------
 * Checkpoints are EDITABILITY PINS, not cache: dropping one does not cost
 * time, it removes something the user could do.  So they are evicted only
 * after the cache pool is exhausted, and never silently.
 */

/** Payload bytes held by the baseline and output-checkpoint tables. */
gint64 nde_checkpoint_bytes(void);



/**
 * Active FLIS layer item_id for baseline targeting, or −1 for a plain image.
 * The single idiom shared by every capture site (is_current_image_flis() ?
 * active layer item_id : −1).
 */
gint nde_checkpoint_active_item_id(void);

#ifdef __cplusplus
}
#endif

#endif /* _NDE_CHECKPOINT_H_ */
