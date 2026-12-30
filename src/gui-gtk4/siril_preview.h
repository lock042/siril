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
#ifndef SRC_GUI_SIRIL_PREVIEW_H_
#define SRC_GUI_SIRIL_PREVIEW_H_

#include <gtk/gtk.h>

#include "core/siril.h"

typedef struct update_preview_struct {
	gboolean show_preview;
	int (*update_preview_fn)(void);
} update_image;

void copy_gfit_icc_to_backup();
void copy_gfit_to_backup();
int copy_backup_to_gfit();
/* Report what a completed job changed in gfit relative to the live preview
 * backup, so the next copy_backup_to_gfit() can be scoped to it.  @region is
 * the rectangle a region preview wrote, or NULL for "assume the whole image".
 * Reporting nothing is always safe; reporting a wrong rectangle is not. */
void preview_note_gfit_change(const rectangle *region);
fits *get_preview_gfit_backup();
/* The pre-operation pixels of the displayed image: the preview backup when one
 * is live AND belongs to the current gfit, gfit itself otherwise. */
fits *get_preop_gfit();
/* Identity of the fits the live backup was taken from (NULL when no
 * preview is active).  gfit != owner means an active-layer switch
 * happened under the preview and the backup must be re-armed. */
fits *get_preview_backup_owner(void);
gboolean is_preview_active();
/* TRUE if gfit holds a preview and not the image */
gboolean siril_preview_is_shown(void);
/* Around everything that reads or changes the image and is not a preview:
 * operations, edits of the history, saving.  In between, gfit is the image
 * without preview.  @changed: the image may not be the same any more.  Neither
 * may be called with gfit or the layers locked.  Any thread, can be nested. */
void preview_op_begin(void);
void preview_op_end(gboolean changed);
/* Around a dialog working on gfit outside of the processing thread, writing a
 * result that it kept for example: no operation starts in between, gfit is
 * locked for writing and the backup does not change.  FALSE if an operation is
 * running, or has ended and the dialogs don't know it yet: then nothing may be
 * done, and the preview is shown again when it is over if it still fits.
 * @is_base: gfit is not a preview but the new image below the previews.
 * GTK main thread only. */
gboolean siril_preview_write_begin(void);
void siril_preview_write_end(gboolean is_base);
/* Around the Apply of a dialog that keeps its preview as the result: until it is
 * recorded and the backup dropped, no operation of another thread starts; one that
 * comes meanwhile waits, and works on the result.  gfit is not locked.  FALSE, with
 * a message, if one is running or has just ended: then nothing may be applied.  Can
 * be nested; between them no dialog may run and nobody be waited for.
 * GTK main thread only. */
gboolean siril_preview_commit_begin(void);
void siril_preview_commit_end(void);
/* gfit has become another layer.  Any thread, any lock. */
void siril_preview_note_new_layer(void);
/* After any of these, bring the backup and the dialogs up to date.  This comes
 * by itself from the main loop, the dialogs only need it before they use what
 * they keep of the image; siril_preview_stop() and siril_preview_finish() do it.
 * GTK main thread only. */
void siril_preview_settle(void);
/* For a dialog that puts results into the image which are not in the history
 * yet: @original is the image without them.  It must stay valid until this is
 * called again, with NULL when they are recorded or dropped. */
void siril_preview_set_unrecorded(fits *original);
/* Some dialogs need an image with values in [0, 1].  Opening one brings them into
 * this range, which only is a step of the history when something is applied.
 * GTK main thread only.  Returns FALSE when out of memory. */
gboolean siril_preview_limit_values(void);
/* Before something is applied: make it a step.  FALSE if that is not possible, which
 * the user was told: then nothing may be applied. */
gboolean siril_preview_record_limits(void);
/* when the dialog is closed: put the values back if it is no step */
void siril_preview_drop_limits(void);
/* For a dialog that has assigned a colour profile to an image without one, and
 * will take it back if it is closed without being applied: TRUE when it has done
 * so, FALSE when it is applied or closed.  Meanwhile operations find the image
 * without it. */
void siril_preview_set_provisional_icc(gboolean is_provisional);
/* When it is applied: the profile that it has assigned belongs to the image */
void siril_preview_keep_icc(void);
/* The profile of the image, which an operation may be replacing in another thread */
cmsHPROFILE siril_preview_copy_icc(void);
void clear_backup();

void siril_preview_hide();

void cancel_pending_update();
/* Drop the queued preview, cancel the one the processing thread is running for
 * us and wait until it is over.  Jobs that are not previews are left alone.
 * Dialogs must call this before they apply, cancel, reset or hide a preview,
 * or it could land in gfit afterwards.  GTK main thread only.
 *
 * Events are processed during the wait, so another handler may run meanwhile:
 * it gets FALSE, and must return without doing anything. */
gboolean siril_preview_stop(void);
/* Same, but let the previews finish, including the queued one: for dialogs
 * that apply by keeping the preview, which must then be up to date. */
gboolean siril_preview_finish(void);
/* For a Reset button, after siril_preview_stop(): put the original image back,
 * and make sure that a preview can start even if it was switched off, which
 * discards the backup. */
void siril_preview_rearm(void);
/* For the handler of the preview check button: stops the previews and hides
 * them or prepares for a new one.  Returns TRUE if a preview must be requested
 * now. */
gboolean siril_preview_toggled(GtkWidget *button);
void set_notify_block(gboolean value);
void notify_update(gpointer user_data);

#endif /* SRC_GUI_SIRIL_PREVIEW_H_ */
