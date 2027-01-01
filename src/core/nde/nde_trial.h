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
#ifndef SRC_CORE_NDE_NDE_TRIAL_H_
#define SRC_CORE_NDE_NDE_TRIAL_H_

#include <glib.h>

#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"

/* The history that an edit is going to make, before it is made.
 *
 * An edit replays the steps of one image.  Steps can also depend on the
 * changed one through something else: a registration of the layers on the
 * geometry steps before it, and an operation on the mask that it ran through,
 * which was made from the image, or which a geometry step has transformed.
 * All that is worked out here first, with the new history in place of the real
 * one (nde_history_overlay), so that an edit that cannot be done is refused
 * before anything has changed.
 *
 * Masks.  The history keeps the mask that each step ran through.  This is
 * always the one that belongs to the step in the present history: an edit that
 * changes what a mask depends on makes it again, by a replay of its own steps
 * up to there.  This is possible only if these steps give the mask, which is
 * checked once with the unchanged history (nde_mask_origin).  A mask that a
 * script set is kept if the edit does not change the geometry of the image
 * before it, otherwise the edit is refused.  The masks that the layers have now
 * are treated in the same way, but one that cannot be made again is removed,
 * and the user is told so.
 *
 * All this runs in the thread of the edit, one edit at a time. */
typedef struct nde_trial nde_trial;

/** Start with the present history. @item_id: the edited image or mask. */
nde_trial *nde_trial_new(gint item_id);
void nde_trial_free(nde_trial *t);

/** The change.  @serialized: see nde_history_amend(). */
void nde_trial_amend(nde_trial *t, gint64 record_id, const gchar *new_params, gboolean serialized);
void nde_trial_delete(nde_trial *t, gint64 record_id);
/** The step that built the mask @mask_item is deleted: the steps that ran through
 *  this mask, and have no other one from steps before it now, run without a mask. */
void nde_trial_mask_is_gone(nde_trial *t, gint mask_item);
/** With it: the source of the linked duplicate made by the step @record_id had no
 *  processing mask then.  The mask of the duplicate is gone too. */
void nde_trial_copies_no_mask(nde_trial *t, gint64 record_id);
void nde_trial_move(nde_trial *t, gint64 record_id, gint64 before_id);
/** Instead: the present history is the new one.  It differs from the old one by
 *  the records @inserted. */
void nde_trial_is_done(nde_trial *t, const GArray *inserted);

/** Work out the masks.  FALSE with @err if the edit is not possible. */
gboolean nde_trial_prepare(nde_trial *t, gchar **err);

/** Between these two, the calling thread sees the new history. */
void nde_trial_enter(nde_trial *t);
void nde_trial_leave(nde_trial *t);
/** @chain was made before nde_trial_prepare(): give its records the new masks. */
void nde_trial_update_chain(const nde_trial *t, nde_chain *chain);

/** The history has been changed: write the new masks of its steps into it. */
void nde_trial_commit(nde_trial *t);
/** Give the image @item_id, whose pixels are new, its new masks. @old: the
 *  pixels that it had, to forget a mask that went there because of its size. */
void nde_trial_install_masks(gint item_id, fits *old);
/** The same for all the images that did not get theirs. */
void nde_trial_install_other_masks(nde_trial *t);
/** Are all the steps of @item_id up to @barrier_id, an opaque one, left alone by
 *  the running edit?  Then its stored result is a valid start. */
gboolean nde_trial_keeps_steps_until(gint item_id, gint64 barrier_id);
/** The plate solution of @item_id in the running edit.  Solving is no step of the history,
 *  so what a replay gives can be older.  TRUE: the image keeps the one that it has now, or
 *  none, and once it has its new pixels, nde_trial_settle_solution() makes this one right for
 *  them.  FALSE: it takes the one of the replay (@replayed). */
gboolean nde_trial_keeps_solution(gint item_id, const fits *replayed);
void nde_trial_settle_solution(gint item_id, fits *fit, const fits *replayed);
/** For a step that uses the solution (calibration): give @state, what a replay has of @item_id
 *  just before the step @record_id, the present solution of the image, where the pixels are
 *  then.  None if that is not known.  The one of the replay is left if a later step removed it, or
 *  if the image was not solved again.  With or without a running edit. */
void nde_trial_give_solution(gint item_id, gint64 record_id, fits *state);
/** Does the running edit change by how much @item_id was resampled? */
gboolean nde_trial_changes_scale(gint item_id);
/** A registration gives the canvas the size of the lowest layer: do it again, or undo it, if
 *  the edit changed the registration.  The canvas of a single image that filled it follows the image. */
void nde_trial_settle_canvas(nde_trial *t);
/** @mask (consumed if TRUE) is the present mask of @item_id with the inserted
 *  geometry steps applied: take it if it cannot be made from the history. */
gboolean nde_trial_offer_mask(nde_trial *t, gint item_id, guint rx, guint ry, mask_t *mask);

/** Linked duplicates (nde_duplicate.h).  nde_trial_prepare() has worked out which
 *  of them start from other pixels in the new history, and made these and what
 *  their own steps give: it refuses an edit for which one of them cannot be made.
 *  Once the history is changed, put all that in place. */
void nde_trial_commit_copies(nde_trial *t);
/** The duplicate number @i of these, 0 after the last one. */
gint nde_trial_copy(const nde_trial *t, guint i);

/** Undo and redo put stored pixels back, and only the duplicates have to be
 *  worked out.  Before one that will make the history @after (taken): NULL if
 *  no duplicate can change, or with @err if one that has to cannot.  @next_id: that
 *  of the entry; the duplicates that were recorded since follow the source. */
nde_trial *nde_trial_of_undo(GPtrArray *after, gint64 next_id, gboolean redo, GArray *own_masks, gchar **err);
/** For @own_masks (taken, may be NULL), nde_own_mask: masks that the duplicates had in the state that is
 *  put back, and which are not those of their sources: a script file changed them, or those of the source,
 *  without an entry.  They get them when all is done, instead of those of the source. */
typedef struct {
	gint         item_id;
	gboolean     lmask, active;
	layermask_t *mask;          /* or none; also a processing mask */
	gint         mask_item;
} nde_own_mask;
void nde_own_mask_clear(gpointer own);
/** Has the linked duplicate made by @rec another mask than its source now? */
gboolean nde_duplicate_has_own_mask(const nde_record *rec, gboolean lmask);
void nde_trial_put_own_masks(nde_trial *t);
/** The undo has moved the duplicate @item_id with its source: back again if it turns out that
 *  it stays as it is.  @t can be NULL. */
void nde_trial_moved_copy(nde_trial *t, gint item_id, gint dx, gint dy);
/** When it is done, and the duplicates are at their new places: copy what the source is
 *  now into them.  No step is replayed.  FALSE, and nothing is changed, if that is not
 *  enough because one has own steps now: then nde_trial_prepare() and the rest are
 *  needed.  One that cannot follow stays as it is and is separated, with a message. */
gboolean nde_trial_follow_source(nde_trial *t);
/** After the rest that is needed: separate those whose source has another mask now that
 *  the history does not have. */
void nde_trial_separate_unknown(nde_trial *t);
/** Do either of these, on the conductor if steps have to be replayed: the caller,
 *  which may be the main thread, does not wait for it.  Takes @t, may be NULL. */
void nde_follow_undo(nde_trial *t);
/** If it fails, the undo is done already. */
void nde_trial_separate_copies(nde_trial *t);

/** The other images that change with the edited one, through a merge, a calibration or a
 *  mask: they are calculated in the new history before anything is changed, so that an
 *  edit for which there is no memory is refused.  Between the first two of these the calling thread
 *  sees the new history; @result (nullable) is what the edited image will be. */
void nde_trial_look_ahead(nde_trial *t, const nde_state *result);
void nde_trial_looked_ahead(nde_trial *t);
gboolean nde_trial_looks_ahead(void);
/** The merge @record_id no longer applies the mask @mask_item to one of its layers. */
void nde_trial_merge_has_no_mask(nde_trial *t, gint64 record_id, gint mask_item);
/** The new history, to be completed before it is entered. */
GPtrArray *nde_trial_log(nde_trial *t);
/** What the cache has of @item_id describes its old input.  Once the edit is done this was
 *  cleared already while looking ahead. */
void nde_trial_forget_states(gint item_id);
/** The result of @item_id (taken), after nde_trial_forget_states(); @reanchor: it was made
 *  with nde_replay_set_joint_reanchor().  FALSE from the second: there is none that is still right. */
void nde_trial_keep_result(gint item_id, nde_state *result, gboolean reanchor);
gboolean nde_trial_has_result(gint item_id, gboolean reanchor);
/** A replay has run the script of @rec again, which gave @state.  If this is for the running
 *  edit, it becomes the stored result of the step once the edit is done: a later edit starts
 *  from there if the script cannot be run.  FALSE with @err if it cannot be stored. */
gboolean nde_trial_keep_step_result(const nde_record *rec, const nde_state *state, gchar **err);
/** The history has been changed: these results are true, and so are the states that
 *  their replays left in the cache. */
void nde_trial_installs_results(nde_trial *t);
/** FALSE if @item_id was not calculated; NULL in @result if it was, and is in place. */
gboolean nde_trial_take_result(gint item_id, nde_state **result);
/** While looking ahead: what will be there in place of the image @item_id, or NULL. */
const nde_state *nde_trial_result_of(gint item_id);

/** The images with steps whose mask is another one now. */
guint nde_trial_stale_items(const nde_trial *t, gint **items);
/** Whether the mask @item_id was made again */
gboolean nde_trial_made_mask(const nde_trial *t, gint item_id);

/** Whether a replay may leave intermediate states of @item_id in the cache: not
 *  those of a history that may never be, except of the edited image, for which
 *  the edit cleans up. */
gboolean nde_trial_may_deposit(gint item_id);

/** A file of an older version has been loaded: its masks are stored under the
 *  last step of the mask, one for all the operations that used it.  Those before
 *  the last one may have run through another mask (nde_pin.unsure). */
void nde_masks_adopt_legacy(void);
/** At the start of an edit, find out about these: if a replay with the stored
 *  masks, or with those that the history gives, makes the present images, then
 *  these are the right ones. */
void nde_masks_settle(void);

#endif /* SRC_CORE_NDE_NDE_TRIAL_H_ */
