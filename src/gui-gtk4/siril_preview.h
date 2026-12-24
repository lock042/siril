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
