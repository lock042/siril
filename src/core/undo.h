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
#ifndef UNDO_H_
#define UNDO_H_

#include "core/siril.h"

#define UNDO		-1
#define REDO		 1

/* Sentinel value for historic_struct fields that hold a FLIS layer item_id,
 * indicating that the state was saved from a plain FITS image (not a FLIS
 * layer).  Distinguishes "no layer" from item_id 0, which would be invalid
 * but might be confused with "unset" if 0 were the sentinel. */
#define FLIS_UNDO_LAYER_NONE (-1)

/* The undo (@dir UNDO) or redo (REDO) stack of the loaded image, most recent
 * entry first; NULL when it is empty or when no single image is loaded. */
GList *undo_get_stack(int dir);
gboolean is_undo_available();
gboolean is_redo_available();
int undo_display_data(int dir);
int undo_save_state(fits *fit, const char *message, ...);
/* Variant of undo_save_state for callers whose ICC state changed alongside
 * the pixels (stretch tools): the entry's ICC snapshot is taken from
 * @pre_icc (copied; NULL = pre-op state had no profile) instead of the
 * live image, so one entry — and one Ctrl-Z — reverts pixels and profile
 * together. */
int undo_save_state_with_icc(fits *fit, cmsHPROFILE pre_icc,
                             const char *message, ...);
/* Variant of undo_save_state that takes the FLIS layer attribution
 * explicitly instead of resolving it from @fit's pointer identity.  For
 * callers (the generic image worker) whose @fit is a private pre-op
 * snapshot rather than a live layer fit: pointer resolution never matches
 * a snapshot, and re-reading the active layer at push time races a layer
 * switch that landed during processing.  @flis_layer_id is the layer's
 * item_id captured when the job STARTED, or FLIS_UNDO_LAYER_NONE for a
 * plain (non-FLIS) image. */
int undo_save_state_for_layer(fits *fit, gint flis_layer_id,
                              const char *message, ...);
/* Record in the newest undo entry the colour profile the document had before
 * the operation, so that undoing it puts the profile back too.  For callers
 * that saved a private copy of the image: undo_save_state() can only record
 * the profile by itself when it is given the live image.  @profile is copied;
 * NULL means the document had none. */
void undo_set_top_icc(cmsHPROFILE profile, gboolean managed);
/* Empties both stacks of the loaded image, if any.  To be called wherever its
 * pixels are replaced by some that its undo states do not lead to. */
int	undo_flush();

/* ---- prepare / commit ---------------------------------------------------
 * The undo entry for an operation is BUILT before the operation runs and
 * PUSHED only after it has succeeded: a failed or aborted operation then
 * leaves no no-op entry and keeps the redo branch.  An undo_prepare_*()
 * touches neither stack; it returns 0 with *out set (or *out NULL when there
 * is nothing to save — no image loaded, or a headless FLIS save), and
 * non-zero when the state could not be stored.  Every prepared entry goes to
 * exactly one of undo_commit() (clears redo, pushes) or undo_discard(). */

/* undo_prepare_state()'s @flis_layer_id value meaning "resolve the layer from
 * @fit's pointer identity" — correct when @fit is a live layer fit. */
#define FLIS_UNDO_LAYER_AUTO (-2)

int  undo_prepare_state(fits *fit, gint flis_layer_id, const char *label,
                        historic **out);
int  undo_prepare_flis_layer_full(fits *fit_snapshot, flis_layer_t *lay,
                                  layermask_t *lmask_snapshot,
                                  const flis_layer_props_t *props_snapshot,
                                  const char *label, historic **out);
int  undo_prepare_processing_mask(fits *fit, const char *label, historic **out);
/* Of an operation that changes the processing mask of @fit as well */
int  undo_prepared_add_processing_mask(historic *h, fits *fit);
int  undo_prepare_flis_lmask(flis_layer_t *layer, const char *label, historic **out);
int  undo_prepare_flis_lmask_move(flis_layer_t *source, flis_layer_t *dest,
                                  const char *label, historic **out);

/* What an operation changes besides pixels and masks: undo puts back only that,
 * and keeps what was changed since without an entry. */
typedef enum {
	UNDO_BLEND        = 1 << 0,
	UNDO_OPACITY      = 1 << 1,
	UNDO_VISIBLE      = 1 << 2,
	UNDO_LOCKED       = 1 << 3,
	UNDO_TINT         = 1 << 4,
	UNDO_LMASK_ACTIVE = 1 << 5,
	UNDO_NAME         = 1 << 6,
	UNDO_POSITION     = 1 << 7,
	UNDO_ORDER        = 1 << 8,
	UNDO_CANVAS       = 1 << 9,   /* its size */
	UNDO_PIXELS       = 1 << 10,  /* nothing of the above */
} undo_change;

/* One entry for all of @layers: the ones also in @pixel_layers with their pixels
 * and masks, all with those properties that are in @changes (0: all of them). */
int  undo_prepare_flis_layers(GSList *layers, GSList *pixel_layers, guint changes,
                              const char *label, historic **out);
/* The label is often only known once the operation has run (log_hook). */
void undo_prepared_set_label(historic *h, const char *label);
/* undo_set_top_icc() for an entry not pushed yet: the colour profile the
 * document has before the operation.  @profile is copied; NULL means none. */
void undo_prepared_set_icc(historic *h, cmsHPROFILE profile, gboolean managed);
/* The operation converts all the layers from @profile to another one.  The undo does
 * it with those that were made later. @intent, @flags: for lcms2 */
void undo_prepared_set_conversion(historic *h, cmsHPROFILE profile, cmsUInt32Number intent, cmsUInt32Number flags);
void undo_prepared_set_changes(historic *h, guint changes);
/* What of @before is different in @now: undo_change flags */
guint undo_props_changed(const flis_layer_props_t *before, const flis_layer_t *now);
void undo_commit(historic *h);
/* undo_commit(), coupled to what the history recorded since @h was prepared;
 * nothing if @h is NULL */
void undo_commit_recorded(historic *h);
/* The end of an operation on the pixels of several layers that returned @ret: 0,
 * positive if it changed nothing, negative if it failed on the way. */
void undo_conclude_layers(historic *h, int ret);
/* The plain image has become the layer @base, and so have its saved states */
void undo_rebind_plain(const flis_layer_t *base);
void undo_discard(historic *h);
/* For an operation that goes ahead WITHOUT an entry: the redo branch no
 * longer applies either way. */
void undo_drop_redo(void);
/* The same after a change of the user that has no entry; says so if @what, its
 * name, is given. */
void undo_changed_without(const char *what);
/* After a change without entry the saved states do not all fit any more.  Drop
 * those of the layer @item_id, those that put layers back at their places on the
 * canvas, or all; with a compound one also the older ones. */
void undo_forget_layer(gint item_id);
/* Is the linked duplicate of the step @link_id at another place now because older steps
 * are undone? */
gboolean undo_moved_copy(gint64 link_id);
/* What was undone of @item_id does not fit its present state */
void undo_forget_redo_of_layer(gint item_id);
/* @layer gets pixels of another size without an entry: call it before its layer
 * mask is changed or dropped, for the undo of the step before. */
void undo_layer_resized(flis_layer_t *layer, gint dx, gint dy);
void undo_forget_placement(void);
void undo_forget_all(void);

/* An operation is only carried out if everything that undo and the history need could
 * be stored before.  For @what that was not so: tells the user.  Always TRUE. */
gboolean undo_storage_refused(const char *what);

/* The state of the image or of the layer that has @fit, whose lock is held, to go
 * back to it with undo_put_back(), without lock, if the result of a step cannot be
 * stored; else undo_discard().  Also in scripts.  NULL if there is no space. */
historic *undo_keep_state(fits *fit);
/* An undo entry that brings back this state, for the step @step of a script, which is
 * recorded as @record_id or not yet (0).  Nothing is stored again.  NULL on failure. */
historic *undo_entry_from_state(const historic *kept, const char *label, gint64 step, gint64 record_id);
void undo_put_back(historic *h);
/* The step of a script ends.  @taken_back: its undo entries go, and what could be
 * done again before it comes back. */
void undo_script_step_ends(gint64 step, gboolean taken_back);
/* Before @layer gets pixels of another size without an entry: its layer mask is
 * stored for the undo of the step before.  FALSE if there is no space. */
gboolean undo_keep_lmask(const flis_layer_t *layer);

/* undo_display_data() for a script, called in its thread.  FALSE if it is refused,
 * as in the menu, because something else is being done. */
gboolean undo_by_script(int dir);

/**
 * undo_tag_top_nde_record:
 * Couple the newest undo entry to NDE provenance record @record_id (sketch
 * §13.3).  Called by the capture site immediately after a successful
 * undo_save_* for the same operation, on the same thread.  No-op for
 * record_id 0 or an empty stack.
 */
void undo_tag_top_nde_record(gint64 record_id);
/* The entry just saved belongs to this step of a script (nde_script_step_number()),
 * if it does not know its step */
void undo_tag_top_script_step(gint64 step);
/* Whether there is an entry of this step to undo; @on_top: and it is the next one */
gboolean undo_has_script_step(gint64 step, gboolean on_top);
/* The pixels of @fit, whose lock is held, are going to change in this step of a script.
 * If its entry has only the mask from before the step, it gets the pixels too.
 * FALSE: there is no space for them. */
gboolean undo_script_step_needs_pixels(gint64 step, fits *fit);
/* The geometry of the layer is going to change in this step: if its entry has only the
 * pixels, it gets the layer mask, the place and the properties too.  @start is the layer
 * at the start of the step, NULL if the present one is the same but for the pixels.
 * FALSE: there is no space for them. */
gboolean undo_script_step_needs_layer(gint64 step, const historic *start);
/* This step is in the history now, as @record_id */
void undo_couple_script_step(gint64 step, gint64 record_id);
/* This step ended with the pixels that it began with, and @fit is the image: its entry
 * goes, if it would not bring anything else back, and what could be done again before
 * the step can be again. */
void undo_script_step_was_nothing(gint64 step, const fits *fit);
/* Its entry belongs to the step @next, which goes on from the same image */
void undo_script_step_goes_on(gint64 step, gint64 next);

/**
 * undo_tag_top_nde_record_range:
 * Range variant for multi-layer operations that capture one consecutive NDE
 * record per affected layer under a single compound undo entry (layers
 * match, group colour calibration).  Undoing the entry rewinds live_count
 * to before @first_id; redoing advances it to include @last_id.
 */
void undo_tag_top_nde_record_range(gint64 first_id, gint64 last_id);

/* ----------------------------------------------------------------------- */
/* FLIS undo API — added at stage 1.4.  All functions below save undo      */
/* state for FLIS layer mutations.  They are no-ops in a script file        */
/* (com.script == TRUE); the gate lives in the worker layer in stage 1.5   */
/* but each save function also short-circuits if no single image is loaded.*/
/* All functions return 0 on success, non-zero on failure.                  */
/* ----------------------------------------------------------------------- */

/**
 * flis_undo_purge_layer:
 * @item_id: stable item_id of the layer being removed.
 *
 * Purges all undo/redo entries belonging to the specified layer from both
 * stacks.  For compound (multi-layer) entries, only the matching layer's
 * entry is removed; if that leaves the compound entry empty it is removed
 * altogether.  Call BEFORE the layer is destroyed so item_id is still valid.
 */
void flis_undo_purge_layer(gint item_id);

/**
 * undo_save_flis_layer_props:
 * Save a property-only undo entry for @layer.  No swap file is written;
 * only blend mode, opacity, visibility, lock, tint, position, and name are
 * stored.  Call BEFORE the mutation so the saved state is the pre-change.
 */
int undo_save_flis_layer_props(flis_layer_t *layer, const char *message, ...);

/**
 * undo_save_flis_layer_props_snapshot:
 * Variant of undo_save_flis_layer_props that takes a pre-built snapshot
 * rather than reading the live layer.  Used by the opacity-drag-end path
 * to record the pre-drag state without per-tick undo entries.
 */
int undo_save_flis_layer_props_snapshot(gint item_id,
                                        const flis_layer_props_t *props,
                                        const char *message);

/**
 * undo_save_flis_lmask:
 * Save the current layer-mask state of @layer.  Used for add/remove/move
 * operations.  Empty mask → "no mask" marker; existing mask → swap file.
 * Call BEFORE the mutation.
 */
int undo_save_flis_lmask(flis_layer_t *layer, const char *message);

/**
 * undo_save_flis_lmask_move:
 * Atomic undo entry for a mask move from @source to @dest.  A single
 * entry captures both layer IDs; undo reverses the move in one step.
 * Call BEFORE the move.
 */
int undo_save_flis_lmask_move(flis_layer_t *source, flis_layer_t *dest,
                              const char *message);

/**
 * undo_save_flis_layer_reorder:
 * Atomic undo entry for a layer-order swap of @layer_a and @layer_b.
 * Records both layers' layer_order so undo restores them simultaneously.
 * Call BEFORE the swap.
 */
int undo_save_flis_layer_reorder(flis_layer_t *layer_a, flis_layer_t *layer_b,
                                 const char *message);

/**
 * undo_save_flis_multi_layer:
 * Atomic compound undo entry covering every layer in @layers.  Each layer
 * gets a pixel + pmask + props snapshot stored in one historic entry; a
 * single undo step reverts all layers.  Used for registration and other
 * multi-layer operations.  Returns non-zero on any swap-file failure (in
 * which case nothing is pushed and partial files are cleaned up).
 */
int undo_save_flis_multi_layer(GSList *layers, const char *message, ...);

/**
 * undo_save_flis_multi_layer_props:
 * Compound props-only variant — no pixel swap files.  Used for group
 * drag-moves that update position_x/y on every group member at once.
 */
int undo_save_flis_multi_layer_props(GSList *layers, const char *message, ...);

/**
 * undo_save_flis_multi_layer_mixed:
 * Compound entry over @layers in which only those also in @pixel_layers get
 * the pixel + mask snapshot; the rest are props-only.  For an operation that
 * moves every layer but rewrites the pixels of some.
 */
int undo_save_flis_multi_layer_mixed(GSList *layers, GSList *pixel_layers,
                                     const char *message, ...);

/**
 * undo_save_processing_mask:
 * Save the processing mask state of @fit only (no pixel data).  Analogous
 * to undo_save_flis_lmask but for fit->mask.  Used by operations that
 * create / modify / delete a processing mask without touching pixels.
 */
int undo_save_processing_mask(fits *fit, const char *message, ...);

/**
 * undo_save_icc_state:
 * Save com.uniq->icc_profile + com.uniq->color_managed only — no
 * pixel/mask swap files.  Used by the ICC dialog (Assign, Convert,
 * Remove) and by icc_auto_assign_or_convert.  Restore re-installs the
 * snapshot via the current_image_* accessors so the gfit/FLIS-base
 * mirrors are kept consistent.
 */
int undo_save_icc_state(const char *message, ...);

/**
 * undo_save_flis_layer_full:
 * Save a complete single-layer state: pixels (from @fit_snapshot), processing
 * mask, layer mask (@lmask_snapshot, or NULL if @lay had none), and the
 * @props_snapshot.  Used for geometry-changing operations (rotate, mirror,
 * crop, binning, resample) so all aspects of the layer are reverted together.
 * @lmask_snapshot ownership is NOT transferred — caller frees after this call.
 */
int undo_save_flis_layer_full(fits *fit_snapshot,
                              flis_layer_t *lay,
                              layermask_t *lmask_snapshot,
                              const flis_layer_props_t *props_snapshot,
                              const char *message, ...);

#endif /* UNDO_H_ */
