/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
 * Reference site is https://free-astro.org/index.php/Siril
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

#include "algos/statistics.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/siril.h"
#include "filters/unpurple.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "io/image_format_fits.h"
#include "io/single_image.h"

static double mod_b = 1.0, thresh = 0.0, old_thresh = 0.0;
static fits starmask = {0};
/* TRUE between unpurple_startup() and unpurple_close().  The dialog is closed by
 * its "hide" signal too, which every way to close it triggers. */
static gboolean unpurple_started = FALSE;

static GtkSpinButton *unpurple_spin_mod_b = NULL;
static GtkSpinButton *unpurple_spin_thresh = NULL;
static GtkCheckButton *unpurple_stars_btn = NULL;
static GtkCheckButton *unpurple_preview_btn = NULL;

static void unpurple_init_statics(void) {
	if (unpurple_spin_mod_b) return;
	unpurple_spin_mod_b = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_unpurple_mod_b"));
	unpurple_spin_thresh = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_unpurple_thresh"));
	unpurple_stars_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "unpurple_stars"));
	unpurple_preview_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "unpurple_preview"));
}

/* Helper function to get current widget values */
static void get_unpurple_values(double *mod_b_out, double *thresh_out, gboolean *withstarmask_out) {
	if (mod_b_out)
		*mod_b_out = gtk_spin_button_get_value(unpurple_spin_mod_b);
	if (thresh_out)
		*thresh_out = gtk_spin_button_get_value(unpurple_spin_thresh);
	if (withstarmask_out)
		*withstarmask_out = siril_toggle_get_active(GTK_WIDGET(unpurple_stars_btn));
}

/* Detecting the stars is long, so the star mask is made in the processing thread,
 * before the operation itself.  If it can't be made, the operation fails. */
static gpointer unpurple_worker(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	struct unpurpleargs *params = (struct unpurpleargs *)args->user;
	if (params->withstarmask) {
		if (args->for_preview && starmask.naxis != 0 && old_thresh == params->thresh) {
			/* For preview, reuse existing starmask if valid */
			params->starmask = &starmask;
		} else {
			params->starmask = calloc(1, sizeof(fits));
			params->starmask_needs_freeing = TRUE;
			if (!params->starmask) {
				PRINT_ALLOC_ERR;
			} else if (generate_binary_starmask(params->fit, &params->starmask, params->thresh,
						&params->stars_blob, &params->star_auto, &params->star_conf, NULL)
					|| (args->for_preview && !processing_should_continue())) {
				/* (the detection stops early when a preview is cancelled) */
				clearfits(params->starmask);
				free(params->starmask);
				params->starmask = NULL;
			} else if (args->for_preview) {
				/* Update static starmask for preview reuse */
				clearfits(&starmask);
				if (!copyfits(params->starmask, &starmask, CP_ALLOC | CP_COPYA | CP_FORMAT, -1))
					old_thresh = params->thresh;
				else clearfits(&starmask);
			}
		}
	}
	return generic_image_worker(args);
}

/* Create and launch unpurple processing */
static int unpurple_process_with_worker(gboolean for_preview) {
	// Allocate parameters
	struct unpurpleargs *params = new_unpurple_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return 1;
	}

	// Get current values from widgets
	gboolean withstarmask;
	get_unpurple_values(&params->mod_b, &params->thresh, &withstarmask);
	params->withstarmask = withstarmask;
	params->fit = gfit;
	params->verbose = !for_preview;
	params->applying = !for_preview;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_unpurple_args(params);
		return 1;
	}

	// Set the fit based on whether ROI is active
	args->fit = gfit;
	args->op = &op_desc_unpurple;
	args->idle_function = NULL;
	args->verbose = !for_preview;
	args->user = params;
	args->max_threads = com.max_thread;
	args->mask_aware = TRUE;
	args->for_preview = for_preview;

	if (!start_in_new_thread(unpurple_worker, args)) {
		free_generic_img_args(args);
		return 1;
	}
	return 0;
}

static int unpurple_update_preview() {
	if (siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn))) {
		copy_backup_to_gfit();
		return unpurple_process_with_worker(TRUE);
	}
	return 0;
}

void unpurple_change_between_roi_and_image() {
	// If we are showing the preview, update it after the ROI change.
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = unpurple_update_preview;
	param->show_preview = siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn));
	notify_update((gpointer)param);
}

static void unpurple_startup() {
	unpurple_started = TRUE;
	copy_gfit_to_backup();
	add_roi_callback(unpurple_change_between_roi_and_image);
	roi_declare_op(&op_desc_unpurple);
}

/* No preview may be running */
static void unpurple_close(gboolean revert) {
	unpurple_started = FALSE;
	set_cursor_waiting(TRUE);
	roi_declare_op(NULL);
	remove_roi_callback(unpurple_change_between_roi_and_image);
	clearfits(&starmask);
	if (revert)
		siril_preview_hide();
	clear_backup();
	set_cursor_waiting(FALSE);
}

void apply_unpurple_cancel() {
	if (!siril_preview_stop())
		return;
	if (!unpurple_started)
		return;
	unpurple_close(TRUE);
	siril_close_dialog("unpurple_dialog");
}

/*** callbacks **/

void on_unpurple_dialog_show(GtkWidget *widget, gpointer user_data) {
	unpurple_init_statics();
	unpurple_startup();
	clearfits(&starmask);

	mod_b = 1.0;
	thresh = 0.0;

	set_notify_block(TRUE);
	gtk_spin_button_set_value(unpurple_spin_mod_b, mod_b);
	gtk_spin_button_set_value(unpurple_spin_thresh, thresh);
	siril_toggle_set_active(GTK_WIDGET(unpurple_preview_btn), FALSE);
	set_notify_block(FALSE);
}

void on_unpurple_cancel_clicked(GtkButton *button, gpointer user_data) {
	apply_unpurple_cancel();
}

void on_unpurple_apply_clicked(GtkButton *button, gpointer user_data) {
	if (!siril_preview_stop())
		return;
	if (!check_ok_if_cfa())
		return;

	// If preview is on, need to copy backup to gfit first
	if (siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn))) {
		copy_backup_to_gfit();
	}

	// Always process full image when Apply is clicked
	if (unpurple_process_with_worker(FALSE))
		return;

	unpurple_close(FALSE);	/* the worker saves the undo state itself */
	siril_close_dialog("unpurple_dialog");
}

void on_unpurple_undo_clicked(GtkButton *button, gpointer user_data) {
	if (!siril_preview_stop())
		return;
	mod_b = 1.0;
	thresh = 0.0;

	set_notify_block(TRUE);
	gtk_spin_button_set_value(unpurple_spin_mod_b, mod_b);
	gtk_spin_button_set_value(unpurple_spin_thresh, thresh);
	siril_toggle_set_active(GTK_WIDGET(unpurple_preview_btn), TRUE);
	set_notify_block(FALSE);

	siril_preview_rearm();

	/* default parameters transform image, we need to update preview */
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = unpurple_update_preview;
	param->show_preview = siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn));
	notify_update((gpointer)param);
}

/*** adjusters **/
void on_spin_unpurple_mod_b_value_changed(GtkSpinButton *button, gpointer user_data) {
	mod_b = gtk_spin_button_get_value(button);
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = unpurple_update_preview;
	param->show_preview = siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn));
	notify_update((gpointer)param);
}

void on_spin_unpurple_thresh_value_changed(GtkSpinButton *button, gpointer user_data) {
	thresh = gtk_spin_button_get_value(button);
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = unpurple_update_preview;
	param->show_preview = siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn));
	notify_update((gpointer)param);
}

void on_unpurple_preview_toggled(GtkCheckButton *button, gpointer user_data) {
	if (siril_preview_toggled(GTK_WIDGET(unpurple_preview_btn))) {
		update_image *param = malloc(sizeof(update_image));
		param->update_preview_fn = unpurple_update_preview;
		param->show_preview = TRUE;
		notify_update((gpointer)param);
	}
}

void on_unpurple_stars_toggled(GtkCheckButton *button, gpointer user_data) {
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = unpurple_update_preview;
	param->show_preview = siril_toggle_get_active(GTK_WIDGET(unpurple_preview_btn));
	notify_update((gpointer)param);
}
