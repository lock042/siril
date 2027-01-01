/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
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

#include "algos/statistics.h"
#include "core/nde/nde_replay.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "filters/nlbayes/call_nlbayes.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/denoisegui.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/nde_editors.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "io/single_image.h"

// Widgets
GtkAdjustment *denoise_modulation_adjustment = NULL, *denoise_rho_adjustment = NULL, *denoise_sos_adjustment = NULL;
GtkButton *denoise_cancel = NULL, *denoise_roi_preview = NULL, *denoise_apply = NULL;
GtkWindow *denoise_dialog = NULL;
GtkFrame *denoise_artefact_control = NULL, *sos_advanced_options = NULL;
GtkCheckButton *radio_denoise_nosecondary = NULL, *radio_denoise_vst = NULL, *radio_denoise_da3d = NULL, *radio_denoise_sos = NULL;
GtkScale *slide_denoise_modulation = NULL;
GtkSpinButton *spin_sos_iters = NULL, *spin_rho = NULL, *spin_denoise_modulation = NULL;
GtkCheckButton *check_denoise_cosmetic = NULL, *check_denoise_suppress_artefacts = NULL;
static GtkWidget *denoise_amend_note = NULL;

/* Amend mode: the dialog edits an existing history record.
 * gfit holds the pre-record state installed by nde_amend_preview_start; the
 * backup is armed with it so the ROI-preview path still works.  Apply/Cancel
 * route through nde_amend_preview_end instead of a worker run + undo save.
 * There is no live full-image preview here (NL-Bayes is slow); the display
 * shows the pre-record state until the user hits the ROI preview button. */
static gboolean denoise_amend_mode = FALSE;

/* TRUE between denoise_startup() and the end of the dialog.  It is closed by its
 * "hide" signal too, which every way to close it triggers. */
static gboolean denoise_started = FALSE;
/* TRUE when gfit may hold the preview of a region */
static gboolean denoise_previewed = FALSE;
/* TRUE while the operation runs, the dialog stays open meanwhile */
static gboolean denoise_applying = FALSE;

// Statics init
static void denoise_dialog_init_statics() {
	if (denoise_modulation_adjustment == NULL) {
		// GtkAdjustment
		denoise_modulation_adjustment = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "denoise-modulation-adjustment"));
		denoise_rho_adjustment = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "denoise-rho-adjustment"));
		denoise_sos_adjustment = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "denoise_sos_adjustment"));
		// GtkButton
		denoise_cancel = GTK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_cancel"));
		denoise_roi_preview = GTK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_roi_preview"));
		denoise_apply = GTK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_apply"));
		// GtkWindow (was GtkDialog before the deprecation pass)
		denoise_dialog = GTK_WINDOW(gtk_builder_get_object(gui.builder, "denoise_dialog"));
		// GtkFrame
		denoise_artefact_control = GTK_FRAME(gtk_builder_get_object(gui.builder, "denoise_artefact_control"));
		sos_advanced_options = GTK_FRAME(gtk_builder_get_object(gui.builder, "sos_advanced_options"));
		// GtkRadioButton
		radio_denoise_nosecondary = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radio_denoise_nosecondary"));
		radio_denoise_vst = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radio_denoise_vst"));
		radio_denoise_da3d = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radio_denoise_da3d"));
		radio_denoise_sos = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radio_denoise_sos"));
		// GtkScale
		slide_denoise_modulation = GTK_SCALE(gtk_builder_get_object(gui.builder, "slide_denoise_modulation"));
		// GtkSpinButton
		spin_sos_iters = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_sos_iters"));
		spin_rho = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_rho"));
		spin_denoise_modulation = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_denoise_modulation"));
		// GtkToggleButton
		check_denoise_cosmetic = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "check_denoise_cosmetic"));
		check_denoise_suppress_artefacts = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "check_denoise_suppress_artefacts"));
		denoise_amend_note = GTK_WIDGET(gtk_builder_get_object(gui.builder, "denoise_amend_note"));
	}
}

/* Fill the widgets from the amended record's current parameters through the
 * op's own deserializer — the same struct get_denoise_values builds.  The
 * mutually-exclusive secondary-stage radios are reverse-mapped from the
 * da3d / sos / do_anscombe fields. */
static void denoise_prefill_from_amend(void) {
	struct denoise_args *p = op_desc_denoise.deserialize(nde_amend_preview_params(),
	                                                    nde_amend_preview_op_version());
	if (!p)
		return;
	nde_editor_set_value(spin_denoise_modulation, p->modulation);
	nde_editor_set_value(spin_rho, p->rho);
	nde_editor_set_value(spin_sos_iters, p->sos > 1 ? p->sos : 1);
	siril_toggle_set_active(GTK_WIDGET(check_denoise_cosmetic), p->do_cosme);
	siril_toggle_set_active(GTK_WIDGET(check_denoise_suppress_artefacts), p->suppress_artefacts);
	if (p->do_anscombe)
		siril_toggle_set_active(GTK_WIDGET(radio_denoise_vst), TRUE);
	else if (p->da3d)
		siril_toggle_set_active(GTK_WIDGET(radio_denoise_da3d), TRUE);
	else if (p->sos > 1)
		siril_toggle_set_active(GTK_WIDGET(radio_denoise_sos), TRUE);
	else
		siril_toggle_set_active(GTK_WIDGET(radio_denoise_nosecondary), TRUE);
	/* mirror update_sos: the SOS advanced options track the sos radio */
	gtk_widget_set_visible(GTK_WIDGET(sos_advanced_options),
			siril_toggle_get_active(GTK_WIDGET(radio_denoise_sos)));
	if (p->destroy_fn)
		p->destroy_fn(p);
	else
		free(p);
}

/* Helper function to get current widget values */
static void get_denoise_values(struct denoise_args *params) {
	if (!params)
		return;

	params->modulation = (float)gtk_spin_button_get_value(spin_denoise_modulation);
	params->da3d = siril_toggle_get_active(GTK_WIDGET(radio_denoise_da3d));
	params->sos = siril_toggle_get_active(GTK_WIDGET(radio_denoise_sos)) ?
	              gtk_spin_button_get_value(spin_sos_iters) : 1;
	params->rho = gtk_spin_button_get_value(spin_rho);
	params->do_anscombe = siril_toggle_get_active(GTK_WIDGET(radio_denoise_vst));
	params->do_cosme = siril_toggle_get_active(GTK_WIDGET(check_denoise_cosmetic));
	params->suppress_artefacts = siril_toggle_get_active(GTK_WIDGET(check_denoise_suppress_artefacts));
}

/* Validate parameter combinations */
static gboolean validate_denoise_params(struct denoise_args *params) {
	if (params->modulation <= 0.f || params->modulation > 1.f) {
		siril_log_message(_("Error: modulation must be > 0.0 and <= 1.0.\n"));
		return FALSE;
	}

	if (params->rho == 1.f) {
		siril_log_message(_("Warning: rho = 1 will cause SOS to do nothing. Adjusting to 0.99...\n"));
		params->rho = 0.99f;
		gtk_spin_button_set_value(spin_rho, 0.99);
	}

	if (params->rho == 0.f) {
		siril_log_message(_("Warning: rho = 0 means SOS will never converge. Adjusting to 0.01...\n"));
		params->rho = 0.01f;
		gtk_spin_button_set_value(spin_rho, 0.01);
	}

	if (params->do_anscombe && (params->sos != 1 || params->da3d)) {
		siril_log_error(_("Error: will not carry out DA3D or SOS iterations with Anscombe transform VST selected.\n"));
		return FALSE;
	}

	if (params->da3d && params->sos != 1) {
		siril_log_message(_("Will not carry out both DA3D and SOS. SOS iterations set to 1.\n"));
		params->sos = 1;
	}

	return TRUE;
}

/* Create and launch denoising processing */
static int denoise_process_with_worker(gboolean for_preview) {
	// Allocate parameters
	struct denoise_args *params = new_denoise_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return 1;
	}

	// Get current values from widgets
	get_denoise_values(params);

	// Validate parameters
	if (!validate_denoise_params(params)) {
		free_denoise_args(params);
		return 1;
	}

	params->previewing = for_preview;

	// Log what we're doing
	if (!for_preview) {
		if (params->do_anscombe)
			siril_log_message(_("Will apply generalised Anscombe variance stabilising transform.\n"));
		if (params->da3d)
			siril_log_message(_("Will carry out final stage DA3D denoising.\n"));
	}

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_denoise_args(params);
		return 1;
	}

	// Set the fit based on whether ROI is active
	args->fit = gfit;
	args->op = &op_desc_denoise;
	args->idle_function = for_preview ? denoise_preview_idle : denoise_apply_idle;
	args->verbose = !for_preview;
	args->user = params;
	args->max_threads = com.max_thread;
	args->mask_aware = TRUE;
	args->for_preview = for_preview;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return 1;
	}
	return 0;
}

/* Runs from the button only, but as the previews of the other dialogs do */
static int denoise_update_preview(void) {
	copy_backup_to_gfit();
	denoise_previewed = TRUE;
	return denoise_process_with_worker(TRUE);
}

/* No preview may be running */
static void denoise_restore(void) {
	if (!denoise_previewed)
		return;
	denoise_previewed = FALSE;
	copy_backup_to_gfit();
	notify_gfit_data_modified();
	gfit_modified_update_gui();
}

void denoise_change_between_roi_and_image() {
	gtk_widget_set_visible(GTK_WIDGET(denoise_roi_preview), gui.roi.active);
	if (denoise_applying)
		return;
	// Restore original image first
	if (siril_preview_stop())
		denoise_restore();
}

static void denoise_startup() {
	denoise_started = TRUE;
	denoise_previewed = FALSE;
	copy_gfit_to_backup();
	add_roi_callback(denoise_change_between_roi_and_image);
	roi_declare_op(&op_desc_denoise);
}

/* No preview may be running */
static void denoise_close_internal(gboolean revert) {
	denoise_started = FALSE;
	set_cursor_waiting(TRUE);
	if (revert)
		denoise_restore();
	roi_declare_op(NULL);
	remove_roi_callback(denoise_change_between_roi_and_image);
	clear_backup();
	set_cursor_waiting(FALSE);
}

void denoise_roi_callback() {
	if (denoise_roi_preview)
		gtk_widget_set_visible(GTK_WIDGET(denoise_roi_preview), gui.roi.active);
}

void on_denoise_dialog_show(GtkWidget *widget, gpointer user_data) {
	denoise_dialog_init_statics();
	nde_amend_note_update(denoise_amend_note, denoise_amend_mode,
	                      &op_desc_denoise);

	if (denoise_amend_mode) {
		/* gfit already shows the pre-record state; denoise_startup() arms the
		 * backup with it and keeps the ROI available.  No full-image preview
		 * is forced — NL-Bayes is slow, the user tunes then applies — which
		 * is exactly the case a region preview exists for, and the worker
		 * replays the record's successors inside the rectangle
		 * (nde_replay.h). */
		denoise_startup();   /* ROI callback + descriptor + backup := pre-K */

		set_notify_block(TRUE);
		denoise_prefill_from_amend();
		set_notify_block(FALSE);

		gtk_widget_set_visible(GTK_WIDGET(denoise_artefact_control), (gfit->naxes[2] == 3));
		gtk_widget_set_visible(GTK_WIDGET(denoise_roi_preview), gui.roi.active);
		return;
	}

	denoise_startup();

	set_notify_block(TRUE);
	gtk_spin_button_set_value(spin_denoise_modulation, 1.0);
	siril_toggle_set_active(GTK_WIDGET(radio_denoise_nosecondary), TRUE);
	siril_toggle_set_active(GTK_WIDGET(check_denoise_cosmetic), TRUE);
	siril_toggle_set_active(GTK_WIDGET(check_denoise_suppress_artefacts), FALSE);
	gtk_spin_button_set_value(spin_rho, 0.2);
	gtk_spin_button_set_value(spin_sos_iters, 1);
	set_notify_block(FALSE);

	gtk_widget_set_visible(GTK_WIDGET(denoise_artefact_control), (gfit->naxes[2] == 3));
	gtk_widget_set_visible(GTK_WIDGET(sos_advanced_options), FALSE);
	gtk_widget_set_visible(GTK_WIDGET(denoise_roi_preview), gui.roi.active);
}

/* Common amend-mode exit: tear down the backup without touching the pixels
 * (preview_end restores the true pixels wholesale), then leave amend mode. */
static void denoise_amend_exit(gboolean apply, gchar *blob) {
	denoise_close_internal(FALSE);
	nde_amend_preview_end(apply, blob);
	denoise_amend_mode = FALSE;
	siril_close_dialog("denoise_dialog");
}

void close_denoise() {
	if (!siril_preview_stop())
		return;
	if (!denoise_started)
		return;
	if (denoise_amend_mode) {
		denoise_amend_exit(FALSE, NULL);
		return;
	}
	denoise_close_internal(TRUE);
	siril_close_dialog("denoise_dialog");
}

void on_denoise_cancel_clicked(GtkButton *button, gpointer user_data) {
	close_denoise();
}

void update_sos(GtkCheckButton *button, gpointer user_data) {
	if (siril_toggle_get_active(GTK_WIDGET(radio_denoise_sos)))
		gtk_widget_set_visible(GTK_WIDGET(sos_advanced_options), TRUE);
	else
		gtk_widget_set_visible(GTK_WIDGET(sos_advanced_options), FALSE);
}

/*****************************************************************************
 *      I D L E   F U N C T I O N S                                         *
 ****************************************************************************/

/* Idle function for preview updates */
gboolean denoise_preview_idle(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	stop_processing_thread();
	if (args->retval == 0) {
		gfit_modified_update_gui();
	}
	free_generic_img_args(args);
	return FALSE;
}

/* Idle function for final application */
gboolean denoise_apply_idle(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	stop_processing_thread();
	denoise_applying = FALSE;
	const gboolean success = args->retval == 0;
	free_generic_img_args(args);
	if (success) {
		gfit_modified_update_gui();
		// Close dialog after successful apply
		if (denoise_started) {
			denoise_close_internal(FALSE);
			siril_close_dialog("denoise_dialog");
		}
	} else if (denoise_started) {
		copy_gfit_to_backup();
	}
	return FALSE;
}

void on_denoise_apply_clicked(GtkButton *button, gpointer user_data) {
	if (denoise_amend_mode && button != denoise_roi_preview) {
		/* Serialize the widget state through the SAME struct and serializer
		 * the normal apply uses (after the same validation), then route it
		 * through the amend path.
		 *
		 * The button test is load-bearing: this handler serves Apply AND
		 * "Preview ROI", and amend mode used to hide the latter.  Now that a
		 * region preview replays the record's successors it is the whole
		 * point of the mode here — NL-Bayes is far too slow to preview
		 * full-image — so a preview click must fall through to the ordinary
		 * path rather than commit the amend. */
		struct denoise_args applied = { 0 };
		get_denoise_values(&applied);
		if (!siril_preview_stop())
			return;
		if (!validate_denoise_params(&applied))
			return;
		if (applied.modulation == 0.f) {
			siril_log_message(_("Modulation is zero: doing nothing.\n"));
			return;
		}
		/* not in the dialog: the threads that cut the image into tiles */
		struct denoise_args *recorded = op_desc_denoise.deserialize(nde_amend_preview_params(),
				nde_amend_preview_op_version());
		if (recorded) {
			applied.tiles = recorded->tiles;
			recorded->destroy_fn(recorded);
		}
		gchar *blob = op_desc_denoise.serialize(&applied);
		denoise_amend_exit(TRUE, blob);
		g_free(blob);
		return;
	}

	if (!check_ok_if_cfa())
		return;

	// Check if modulation is zero
	float mod = (float)gtk_spin_button_get_value(spin_denoise_modulation);
	if (mod == 0.f) {
		siril_log_message(_("Modulation is zero: doing nothing.\n"));
		return;
	}

	control_window_switch_to_tab(OUTPUT_LOGS);

	// Determine if this is a preview operation
	gboolean is_preview = (button == denoise_roi_preview);

	if (is_preview) {
		// For ROI preview, just process the ROI
		update_image *param = malloc(sizeof(update_image));
		param->update_preview_fn = denoise_update_preview;
		param->show_preview = TRUE;
		notify_update((gpointer) param);
	} else {
		if (!siril_preview_stop())
			return;
		if (processing_is_job_active()) {
			PRINT_ANOTHER_THREAD_RUNNING;
			return;
		}
		denoise_restore();
		/* Nothing may put the original image back once the result is there */
		clear_backup();
		// Process the full image (not ROI, not preview).  The worker saves the
		// undo state.
		denoise_applying = !denoise_process_with_worker(FALSE);
		if (!denoise_applying)
			copy_gfit_to_backup();
	}
}

/* ---- amend-mode entry (nde_editors registry) --------------------------- */

static void denoise_amend_ready(gboolean ok, gpointer user) {
	(void)user;
	if (!ok)
		return;   /* the core logged the reason; nothing was changed */
	denoise_amend_mode = TRUE;
	siril_open_dialog("denoise_dialog");
}

gboolean denoise_open_amend(gint64 record_id) {
	/* The dialog opens from the ready callback, once the pre-record state
	 * has been synthesized and installed. */
	nde_amend_preview_start(record_id, denoise_amend_ready, NULL);
	return TRUE;
}

