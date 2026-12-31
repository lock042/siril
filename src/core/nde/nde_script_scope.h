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

#ifndef SIRIL_CORE_NDE_SCRIPT_SCOPE_H
#define SIRIL_CORE_NDE_SCRIPT_SCOPE_H

#include <glib.h>

#include "core/siril.h"

/*
 * Python scripts in the edit history.
 *
 * What a script does to an image is recorded as steps of this script.  A step
 * is OPEN from just before the script's first change until something else happens
 * to the image; all that the script changes meanwhile is one step.  When it is
 * closed, the image is compared with what it was when the step was opened, and
 * the step goes in the history only if there is a difference: a script that only
 * reads, or puts back what it previewed, leaves nothing.
 *
 *   - declared by the script as repeatable, script file known
 *        -> Tier C (script path + sha256 + args), with the result as checkpoint;
 *   - otherwise -> Tier B, opaque, with the result as checkpoint.
 *
 * Several scripts can be connected at once, and the user can work meanwhile.
 * There is at most one open step in all: a step belongs to one script and one
 * layer (or the plain image).  It is closed before the same script changes another
 * layer, before anyone else changes the image or its history, before the document
 * is saved or its history is shown, and when the script ends.  So the steps are in
 * the order of the changes, on the layers that were changed.  If nobody else
 * changed the layer after an opaque step of the script, the script's next one there
 * takes its place, or removes it if the image is again as it was before it.
 *
 * Commands that change several layers or the document record themselves, also when
 * a script runs them, and so do those that do not use the generic undo.
 *
 * A script is known by its connection, which processing_origin() gives.
 *
 * Locks: these functions take the reader lock of the image, and then what a
 * capture takes.  The caller holds no lock of an image nor of the layer stack.
 */

/* A script is launched; @owner is its connection.  @script_path is its file, or
 * NULL if there is none that could be run again: then it cannot be Tier C. */
void     nde_script_open(gpointer owner, const char *script_path);

/* The script has ended and its connection does nothing any more: closes its step.
 * Does nothing if @owner was not opened (a script run again for the history). */
void     nde_script_end(gpointer owner);

/* TRUE if the calling job or thread works for an open script. */
gboolean nde_script_is_origin(void);

/* The calling script is going to change @item_id (nde_capture_target_item()): open
 * a step, or go on with the one that is open.  @pixels: its pixels, and not only
 * its mask.  Returns FALSE if the caller does not work for an open script; it then
 * records the change itself.  Also if no history is kept (nde_history_is_kept()),
 * which a mask starts. */
gboolean nde_script_step_begin(gint item_id, gboolean pixels);

/* After this, and before each change: stores the image as it was before the step, for
 * the history and to go back to it if the result of the step cannot be stored when it
 * ends.  FALSE if there is no space, or the step was taken back for that reason: the
 * user was told that @what is not carried out. */
gboolean nde_script_step_store_start(const char *what);

/* Whether a step of any script is open */
gboolean nde_script_step_is_open(void);

/* Whether a step of the calling script is open */
gboolean nde_script_step_is_mine(void);

/* A command of the calling script works on the image from now on: nobody else ends
 * its step, which would lose what the command does.  @is_working FALSE: it is ready.
 * Needed for those that do not run in the processing thread. */
void     nde_script_command_works(gboolean is_working);

/* What the calling script did, for the HISTORY cards: @card, or NULL if the script
 * changed something itself, of which its name tells.  It is kept with the open step.
 * Without a step it goes to the cards of @fit, which the caller has locked to write;
 * @fit NULL: FALSE then. */
gboolean nde_script_add_card(fits *fit, const char *card);

/* The same with what the script itself says that it is going to do, instead of its name */
void     nde_script_add_label(const char *label);

/* The cards of the open step, one in each line; NULL: none. */
gchar   *nde_script_step_cards(void);

/* The same if it is one of the calling script, which gets @cards (owned) for them: it
 * undoes or redoes a part of its step */
gchar   *nde_script_step_swap_cards(gchar *cards);

/* Something that is no step but has a card is going to happen: what the script did
 * before becomes a step of its own, so that the cards are in order.  Not if it can be
 * repeated: two steps could not. */
void     nde_script_step_before_card(void);

/* The calling script changed something that is not in the pixels, the mask: the
 * open step is recorded whatever the pixels are. */
void     nde_script_step_note_mask(void);
/* The calling script gave its layer pixels in colour, and the tint went with it: this
 * will be recorded with the step.  FALSE: it has no step open. */
gboolean nde_script_step_note_lost_tint(void);
/* The calling script is going to change the geometry of the layer in the open step, as
 * the operation @what: its undo entry gets all that this can change.  FALSE, and the user
 * is told, if there is no space for that. */
gboolean nde_script_step_covers_layer(const char *what);
/* A geometry operation is a part of the open step */
void     nde_script_step_note_geometry(void);

/* Something other than the open step is going to change the image or its history,
 * or to save it: record what the script has done until now.  FALSE if the result
 * cannot be stored: the image is then what it was before the step. */
gboolean nde_script_step_close(void);

/* The same before an operation that records itself, also when a script runs it.
 * That script cannot be Tier C for what it did together with this: running it again
 * would do both. */
void     nde_script_step_close_for_record(void);

/* The same when a record of @item_id is about to be appended, for what did not
 * announce itself; @pre: the image before that change, or NULL.  May be called
 * with locks. */
void     nde_script_step_close_late(gint item_id, const fits *pre);

/* The same for someone who shows the history, if it can be done without waiting.
 * May be called with locks. */
void     nde_script_step_close_to_show(void);

/* If a step is closed by someone else while its script has the image, what the script
 * did so far is recorded and another step begins. */

/* The document has been replaced or closed: the open step is void. */
void     nde_script_document_changed(void);

/* The calling script is going to save an undo entry in the step that it has begun:
 * what it did before in this step becomes a step of its own.  So undoing the entry
 * takes back exactly one step.  FALSE if there is no step of it. */
gboolean nde_script_step_before_undo_save(void);

/* The same for a command that the script runs: TRUE if an entry has to be saved,
 * because undoing the step would not bring back the image otherwise. */
gboolean nde_script_step_needs_undo(void);

/* If so, after nde_script_step_store_start(): a script that can be repeated may have
 * changed the image in this step before, without an entry.  Then this one is not made
 * of the present image, but takes back the whole step.  FALSE: it is made as usual.
 * @out NULL: it cannot be made. */
gboolean nde_script_step_undo_from_start(const char *label, historic **out);

/* Number of the open step, 0 if there is none.  An undo entry that is saved during a
 * step carries it.  If the script undoes that during the step, this is a part of the
 * step; anyone else undoes the step. */
gint64   nde_script_step_number(void);

/* Replay declaration (CMD_DECLARE_REPLAYABLE / CMD_RECORD_REPLAY_ARGS), of the
 * calling script.  record_args is its commit intent, with the values of the
 * arguments; a well-behaved script calls it on Apply, never for a preview.  It
 * is about what the script did since the previous call: if that is not exactly
 * one step, the step is opaque. */
void     nde_script_scope_declare_replayable(const char *schema);
void     nde_script_scope_record_args(const char *args_kv);

/* For use without a connection, on one thread: begin opens a script and its step
 * at once, so that the changes can be told after they are made.  Can be nested. */
void     nde_script_scope_begin(const char *script_path);
void     nde_script_scope_end(void);
gboolean nde_script_scope_active(void);
void     nde_script_scope_mark_pixels_dirty(void);
void     nde_script_scope_mark_nonpixel_dirty(void);

#endif /* SIRIL_CORE_NDE_SCRIPT_SCOPE_H */
