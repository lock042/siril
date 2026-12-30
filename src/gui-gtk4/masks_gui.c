/*
* This file is part of Siril, an astronomy image processor.
* Copyright (C) 2005-2023 Free Software Foundation, Inc.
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

#include <gtk/gtk.h>

#include "core/masks.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/siril.h"
#include "core/undo.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/file_browser.h"
#include "gui-gtk4/histogram.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/image_interactions.h"
#include "gui-gtk4/masks_gui.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/utils.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "opencv/opencv.h"

/* Static widget pointers */
static GtkWidget *combo_mask_from_image_type = NULL;
static GtkWidget *combo_mask_luminance_type = NULL;
static GtkWidget *combo_mask_from_image_bitdepth = NULL;
static GtkWidget *mask_luminance_grid = NULL;
static GtkWidget *mask_channel_grid = NULL;
static GtkWidget *mask_file_chooser_box = NULL;
static GtkWidget *mask_method_box = NULL;
static GtkWidget *entry_mask_filename = NULL;
static GtkSpinButton *spin_mask_lr = NULL;
static GtkSpinButton *spin_mask_lg = NULL;
static GtkSpinButton *spin_mask_lb = NULL;
static GtkSpinButton *spin_mask_channel = NULL;
static GtkWidget *toggle_mask_autostretch = NULL;
static GtkWidget *toggle_mask_invert = NULL;

/* Static widget pointers for mask from stars dialog */
static GtkWidget *combo_mask_from_stars_bitdepth = NULL;
static GtkSpinButton *spin_mask_star_radius = NULL;
static GtkSpinButton *spin_mask_feather = NULL;
static GtkWidget *toggle_mask_stars_invert = NULL;

/* State for mask from image dialog */
static gboolean mask_from_file_mode = FALSE;
static gchar *selected_mask_filename = NULL;

/* §5.2 mask-target combo, injected procedurally into each mask
 * creation dialog so the user can route the result to an FLIS layer's
 * lmask instead of the processing mask.  One static per dialog because
 * each lives in its own window; the parallel GArray maps a dropdown
 * index to the layer's stable item_id (or 0 for "Processing mask"). */
static GtkWidget *combo_mask_target_image = NULL;
static GtkWidget *combo_mask_target_stars = NULL;
static GtkWidget *combo_mask_target_color = NULL;
static GArray    *target_ids_image = NULL;
static GArray    *target_ids_stars = NULL;
static GArray    *target_ids_color = NULL;

/* Static widget pointers for color mask dialog */
static GtkWidget *combo_color_mask_bitdepth = NULL;
static GtkWidget *drawing_area_color_display = NULL;
static GtkScale *scale_color_tolerance = NULL;
static GtkScale *scale_lum_min = NULL;
static GtkScale *scale_lum_max = NULL;
static GtkSpinButton *spin_color_feather = NULL;
static GtkWidget *toggle_color_mask_invert = NULL;
static GtkWidget *toggle_color_mask_cleanup = NULL;

/* Store the selected color RGB values */
static float selected_color_r = 1.0f;
static float selected_color_g = 0.39f;
static float selected_color_b = 0.39f;

/* Static widget pointers for mask thresholding */
static GtkWidget *threshold_mask_close = NULL;
static GtkWidget *threshold_mask_apply = NULL;
static GtkSpinButton *spin_mask_threshold_range = NULL;
static GtkSpinButton *spin_mask_threshold_min = NULL;
static GtkSpinButton *spin_mask_threshold_max = NULL;
static GtkAdjustment *adj_mask_thresh_min_float = NULL;
static GtkAdjustment *adj_mask_thresh_max_float = NULL;
static GtkAdjustment *adj_mask_thresh_min_8bit = NULL;
static GtkAdjustment *adj_mask_thresh_max_8bit = NULL;
static GtkAdjustment *adj_mask_thresh_min_16bit = NULL;
static GtkAdjustment *adj_mask_thresh_max_16bit = NULL;
static GtkAdjustment *adj_thresh_feather_float = NULL;
static GtkAdjustment *adj_thresh_feather_8bit = NULL;
static GtkAdjustment *adj_thresh_feather_16bit = NULL;
static GtkWindow *masks_dialog_window = NULL;
static GtkSpinButton *spin_blur_radius = NULL;
static GtkSpinButton *spin_feather_distance = NULL;
static GtkDropDown *combo_feather_type = NULL;
static GtkSpinButton *spin_multiply_factor = NULL;

/* ----------------------------------------------------------------------
 * §5.2 — mask-target combo, shared across the three creation dialogs.
 *
 * On first call we synthesise a "Target: [dropdown]" row and prepend it
 * to the dialog's content area.  Every subsequent call refreshes the
 * dropdown's contents to reflect the current FLIS state (or hides the
 * row entirely when no FLIS is loaded).  The parallel GArray maps a
 * dropdown index back to the layer's stable item_id, so the dialog's
 * Apply handler can read it without re-resolving by name.
 *
 * Index 0 is always "(Processing mask)" → item_id 0 = no routing.
 * Item ids start at 1 by the FLIS data model, so 0 is unambiguous.
 * --------------------------------------------------------------------- */
static void refresh_mask_target_combo(const char *dialog_id,
                                      GtkWidget **out_combo,
                                      GArray   **out_ids) {
	GtkWidget *dialog = GTK_WIDGET(
	    gtk_builder_get_object(gui.builder, dialog_id));
	if (!dialog) return;
	/* These dialogs are plain GtkWindows with a vertical GtkBox child
	 * (see the mask_from_*.ui files).  The previous code called the
	 * deprecated gtk_dialog_get_content_area() on them — which was also
	 * wrong: they are not GtkDialogs, so the call failed its type check,
	 * returned NULL, and the Target row was silently never built. */
	GtkWidget *area = gtk_window_get_child(GTK_WINDOW(dialog));
	if (!area || !GTK_IS_BOX(area)) return;

	gboolean is_flis = is_current_image_flis() && com.uniq && com.uniq->layers;

	if (!*out_combo) {
		/* Lazy build: one row containing a label + dropdown. */
		GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
		GtkWidget *label = gtk_label_new(_("Target:"));
		gtk_widget_set_halign(label, GTK_ALIGN_START);
		*out_combo = gtk_drop_down_new(NULL, NULL);
		gtk_widget_set_hexpand(*out_combo, TRUE);
		gtk_widget_set_tooltip_text(*out_combo,
		    _("Where to store the generated mask.  Layer mask requires "
		      "a FLIS image; the chosen layer must match the active "
		      "layer's dimensions."));
		gtk_box_append(GTK_BOX(row), label);
		gtk_box_append(GTK_BOX(row), *out_combo);
		gtk_box_prepend(GTK_BOX(area), row);
	}
	/* What the user had chosen, by item id: the rebuild below renumbers the
	 * rows, so restoring the INDEX would silently retarget the mask. */
	gint keep_id = 0;
	if (*out_ids) {
		guint sel = gtk_drop_down_get_selected(GTK_DROP_DOWN(*out_combo));
		if (sel < (*out_ids)->len)
			keep_id = g_array_index(*out_ids, gint, sel);
	}
	if (!*out_ids)
		*out_ids = g_array_new(FALSE, FALSE, sizeof(gint));
	g_array_set_size(*out_ids, 0);

	GtkWidget *row = gtk_widget_get_parent(*out_combo);
	gtk_widget_set_visible(row, is_flis);

	siril_drop_down_clear_strings(GTK_DROP_DOWN(*out_combo));
	siril_drop_down_append_text(GTK_DROP_DOWN(*out_combo),
	                            _("Processing mask"));
	gint zero = 0;
	g_array_append_val(*out_ids, zero);

	if (is_flis) {
		for (GSList *l = com.uniq->layers; l; l = l->next) {
			flis_layer_t *lay = (flis_layer_t *)l->data;
			if (!lay) continue;
			gchar *label_txt = g_strdup_printf(
			    _("Layer mask of %s"),
			    lay->layer_name ? lay->layer_name : "?");
			siril_drop_down_append_text(GTK_DROP_DOWN(*out_combo),
			                            label_txt);
			g_free(label_txt);
			g_array_append_val(*out_ids, lay->item_id);
		}
	}
	guint restore = 0;
	for (guint i = 0; keep_id && i < (*out_ids)->len; i++) {
		if (g_array_index(*out_ids, gint, i) == keep_id) {
			restore = i;
			break;
		}
	}
	gtk_drop_down_set_selected(GTK_DROP_DOWN(*out_combo), restore);
}

void masks_gui_refresh_target_combos(void) {
	if (combo_mask_target_image)
		refresh_mask_target_combo("mask_from_image_dialog",
		                          &combo_mask_target_image, &target_ids_image);
	if (combo_mask_target_stars)
		refresh_mask_target_combo("mask_from_stars_dialog",
		                          &combo_mask_target_stars, &target_ids_stars);
	if (combo_mask_target_color)
		refresh_mask_target_combo("mask_from_color_dialog",
		                          &combo_mask_target_color, &target_ids_color);
}

/* Reads the dropdown's current selection and resolves to the target
 * layer item_id, or 0 when "Processing mask" is selected (the default
 * code path).  Safe to call with a NULL combo (returns 0). */
static gint read_mask_target_id(GtkWidget *combo, GArray *ids) {
	if (!combo || !ids) return 0;
	guint idx = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo));
	if (idx >= ids->len) return 0;
	return g_array_index(ids, gint, idx);
}

/* Sync the mask-enable toggle button without triggering its signal handler.
 * The button is a GtkCheckButton (created via gtk_check_button_new_with_label
 * in callbacks.c::initialize_mask_tab_label), so casting to GtkToggleButton
 * via GTK_TOGGLE_BUTTON would emit a runtime "invalid cast" warning in GTK4
 * where GtkCheckButton no longer derives from GtkToggleButton.  Hold a
 * GtkWidget* and route through the polymorphic siril_toggle_* shim. */
gboolean set_mask_active_idle(gpointer p) {
	gboolean state = GPOINTER_TO_INT(p);
	GtkWidget *button = GTK_WIDGET(gtk_builder_get_object(gui.builder, "mask_enable_check"));
	if (!button) return FALSE;
	g_signal_handlers_block_by_func(button, on_mask_enable_toggled, NULL);
	siril_toggle_set_active(button, state);
	g_signal_handlers_unblock_by_func(button, on_mask_enable_toggled, NULL);
	return FALSE;
}


static void masks_gui_init_statics(void) {
	if (combo_mask_from_image_type) return;
	combo_mask_from_image_type = GTK_WIDGET(gtk_builder_get_object(gui.builder, "combo_mask_from_image_type"));
	combo_mask_luminance_type = GTK_WIDGET(gtk_builder_get_object(gui.builder, "combo_mask_luminance_type"));
	combo_mask_from_image_bitdepth = GTK_WIDGET(gtk_builder_get_object(gui.builder, "combo_mask_from_image_bitdepth"));
	mask_luminance_grid = GTK_WIDGET(gtk_builder_get_object(gui.builder, "mask_luminance_grid"));
	mask_channel_grid = GTK_WIDGET(gtk_builder_get_object(gui.builder, "mask_channel_grid"));
	mask_file_chooser_box = GTK_WIDGET(gtk_builder_get_object(gui.builder, "mask_file_chooser_box"));
	mask_method_box = GTK_WIDGET(gtk_builder_get_object(gui.builder, "mask_method_box"));
	entry_mask_filename = GTK_WIDGET(gtk_builder_get_object(gui.builder, "entry_mask_filename"));
	spin_mask_lr = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_lr"));
	spin_mask_lg = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_lg"));
	spin_mask_lb = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_lb"));
	spin_mask_channel = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_channel"));
	toggle_mask_autostretch = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toggle_mask_autostretch"));
	toggle_mask_invert = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toggle_mask_invert"));
	combo_mask_from_stars_bitdepth = GTK_WIDGET(gtk_builder_get_object(gui.builder, "combo_mask_from_stars_bitdepth"));
	spin_mask_star_radius = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_star_radius"));
	spin_mask_feather = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_feather"));
	toggle_mask_stars_invert = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toggle_mask_stars_invert"));
	combo_color_mask_bitdepth = GTK_WIDGET(gtk_builder_get_object(gui.builder, "combo_color_mask_bitdepth"));
	drawing_area_color_display = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawing_area_color_display"));
	scale_color_tolerance = GTK_SCALE(gtk_builder_get_object(gui.builder, "scale_color_tolerance"));
	scale_lum_min = GTK_SCALE(gtk_builder_get_object(gui.builder, "scale_lum_min"));
	scale_lum_max = GTK_SCALE(gtk_builder_get_object(gui.builder, "scale_lum_max"));
	spin_color_feather = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_color_feather"));
	toggle_color_mask_invert = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toggle_color_mask_invert"));
	toggle_color_mask_cleanup = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toggle_color_mask_cleanup"));
	threshold_mask_close = GTK_WIDGET(gtk_builder_get_object(gui.builder, "threshold_mask_close"));
	threshold_mask_apply = GTK_WIDGET(gtk_builder_get_object(gui.builder, "threshold_mask_apply"));
	spin_mask_threshold_range = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_threshold_range"));
	spin_mask_threshold_min = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_threshold_min"));
	spin_mask_threshold_max = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_threshold_max"));
	masks_dialog_window = GTK_WINDOW(gtk_builder_get_object(gui.builder, "mask_from_image_dialog"));
	spin_blur_radius = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_blur_radius"));
	spin_feather_distance = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_feather_distance"));
	combo_feather_type = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "combo_mask_feather_type"));
	spin_multiply_factor = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_mask_multiply_factor"));
	adj_mask_thresh_min_float = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_min_float"));
	adj_mask_thresh_max_float = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_max_float"));
	adj_mask_thresh_min_8bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_min_8bit"));
	adj_mask_thresh_max_8bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_max_8bit"));
	adj_mask_thresh_min_16bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_min_16bit"));
	adj_mask_thresh_max_16bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_mask_thresh_max_16bit"));
	adj_thresh_feather_float = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_thresh_feather_float"));
	adj_thresh_feather_8bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_thresh_feather_8bit"));
	adj_thresh_feather_16bit = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adj_thresh_feather_16bit"));
}


/**
* on_mask_from_image_dialog_show:
* @widget: The dialog widget
* @user_data: User data passed to the callback
*
* Handler for the dialog show event.
* Initializes static widget pointers on first show.
*/
void on_mask_from_image_dialog_show(GtkWidget *widget, gpointer user_data) {
	masks_gui_init_statics();
	refresh_mask_target_combo("mask_from_image_dialog",
	                          &combo_mask_target_image,
	                          &target_ids_image);

	/* Configure dialog based on mode */
	if (mask_from_file_mode) {
		/* Show file chooser and keep method box visible */
		if (mask_file_chooser_box) gtk_widget_set_visible(mask_file_chooser_box, TRUE);
		if (mask_method_box) gtk_widget_set_visible(mask_method_box, TRUE);

		/* Clear previous filename */
		if (selected_mask_filename) {
			g_free(selected_mask_filename);
			selected_mask_filename = NULL;
		}
		if (entry_mask_filename) {
			gtk_editable_set_text(GTK_EDITABLE(entry_mask_filename), "");
		}

		/* Set initial visibility based on type combo */
		gint active = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_mask_from_image_type));
		if (active == 0) {
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, TRUE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, FALSE);
		} else {
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, FALSE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, TRUE);
		}
	} else {
		/* Hide file chooser, show method box */
		if (mask_file_chooser_box) gtk_widget_set_visible(mask_file_chooser_box, FALSE);
		if (mask_method_box) gtk_widget_set_visible(mask_method_box, TRUE);

		/* Set initial visibility based on type combo */
		gint active = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_mask_from_image_type));
		if (active == 0) {
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, TRUE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, FALSE);
		} else {
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, FALSE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, TRUE);
		}
	}

	// TODO: initialize the bitdepth combo box based on the preference, when added
}

/**
* mask_from_image_dialog_set_file_mode:
* @file_mode: TRUE to show file chooser, FALSE for normal mode
*
* Sets the dialog mode before showing it.
*/
void mask_from_image_dialog_set_file_mode(gboolean file_mode) {
	mask_from_file_mode = file_mode;
}

/**
* on_mask_from_image_close_clicked:
* @button: The button that was clicked
* @user_data: User data passed to the callback
*
* Handler for the Close button click event.
* Closes the mask from image dialog.
*/
void on_mask_from_image_close_clicked(GtkButton *button, gpointer user_data) {
	/* Clean up filename if in file mode */
	if (mask_from_file_mode && selected_mask_filename) {
		g_free(selected_mask_filename);
		selected_mask_filename = NULL;
	}
	mask_from_file_mode = FALSE;
	siril_close_dialog("mask_from_image_dialog");
}

/**
* Opens a file chooser dialog to select an image file.
*/
void on_mask_file_chooser_clicked(GtkButton *button, gpointer user_data) {
	(void)button; (void)user_data;
	masks_gui_init_statics();

	SirilFileBrowser *fb = siril_file_browser_new(masks_dialog_window,
			_("Select Mask Image File"));
	if (com.wd && *com.wd)
		siril_file_browser_set_initial_folder(fb, com.wd);
	siril_file_browser_add_filter_pattern(fb,
			_("Image files (*.fits, *.fit, *.fts, *.tif)"),
			"*.fits;*.fit;*.fts;*.tif;*.FITS;*.FIT;*.FTS;*.TIF", TRUE);
	siril_file_browser_add_filter_pattern(fb, _("All files"), "*", FALSE);

	if (siril_file_browser_run(fb) != GTK_RESPONSE_ACCEPT)
		return;

	gchar *filename = siril_file_browser_get_path(fb);
	if (!filename)
		return;
	if (selected_mask_filename)
		g_free(selected_mask_filename);
	selected_mask_filename = filename;
	if (entry_mask_filename)
		gtk_editable_set_text(GTK_EDITABLE(entry_mask_filename), filename);
}

/**
* on_mask_from_image_apply_clicked:
* @button: The button that was clicked
* @user_data: User data passed to the callback
*
* Handler for the Apply button click event.
* Applies the mask creation operation based on the current settings.
*/
void on_mask_from_image_apply_clicked(GtkButton *button, gpointer user_data) {
	/* Get option flags */
	gboolean autostretch = siril_toggle_get_active(GTK_WIDGET(toggle_mask_autostretch));
	gboolean invert = siril_toggle_get_active(GTK_WIDGET(toggle_mask_invert));

	/* Get the bitdepth */
	gint bitdepth_index = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_mask_from_image_bitdepth));
	uint8_t bitdepth = (uint8_t) bitdepth_index == 0 ? 8 : bitdepth_index == 1 ? 16 : 32;

	/* Variables for mask parameters */
	gdouble weight_r = 0.0, weight_g = 0.0, weight_b = 0.0;
	gint channel = 0;

	/* Get mask type to determine channel or luminance mode */
	gint mask_type = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_mask_from_image_type));

	if (mask_from_file_mode) {
		/* File mode - create mask from external file */
		if (!selected_mask_filename || strlen(selected_mask_filename) == 0) {
			queue_error_message_dialog(_("No file selected"),
			                     _("Please select an image file to create the mask from."));
			return;
		}

		if (mask_type == 0) {
			/* Luminance mode */
			weight_r = gtk_spin_button_get_value(spin_mask_lr);
			weight_g = gtk_spin_button_get_value(spin_mask_lg);
			weight_b = gtk_spin_button_get_value(spin_mask_lb);

			mask_from_lum_data *data = calloc(1, sizeof(mask_from_lum_data));
			data->rw = weight_r;
			data->gw = weight_g;
			data->bw = weight_b;
			data->autostretch = autostretch;
			data->invert = invert;
			data->use_human = FALSE;
			data->use_even = FALSE;
			data->bitpix = bitdepth;
			data->filename = g_strdup(selected_mask_filename);
			data->destroy_fn = mask_from_lum_data_free;

			struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
			args->fit =  gfit;
			args->op = &op_desc_mask_from_luminance;
			args->verbose = TRUE;
			args->user = data;
			args->mask_creation = TRUE;
			args->max_threads = com.max_thread;
			args->target_layer_id = read_mask_target_id(
			    combo_mask_target_image, target_ids_image);

			if (!start_in_new_thread(generic_mask_worker, args))
				free_generic_mask_args(args);
		} else {
			/* Channel mode */
			channel = gtk_spin_button_get_value_as_int(spin_mask_channel);

			mask_from_channel_data *data = calloc(1, sizeof(mask_from_channel_data));
			data->channel = channel;
			data->autostretch = autostretch;
			data->invert = invert;
			data->bitpix = bitdepth;
			data->filename = g_strdup(selected_mask_filename);
			data->destroy_fn = mask_from_channel_data_free;

			struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
			args->fit =  gfit;
			args->op = &op_desc_mask_from_channel;
			args->verbose = TRUE;
			args->user = data;
			args->mask_creation = TRUE;
			args->max_threads = com.max_thread;
			args->target_layer_id = read_mask_target_id(
			    combo_mask_target_image, target_ids_image);

			if (!start_in_new_thread(generic_mask_worker, args))
				free_generic_mask_args(args);
		}
	} else {
		/* Normal mode - create mask from current image */

		if (mask_type == 0) {
			/* Luminance method */
			weight_r = gtk_spin_button_get_value(spin_mask_lr);
			weight_g = gtk_spin_button_get_value(spin_mask_lg);
			weight_b = gtk_spin_button_get_value(spin_mask_lb);

			mask_from_lum_data *data = calloc(1, sizeof(mask_from_lum_data));
			data->rw = weight_r;
			data->gw = weight_g;
			data->bw = weight_b;
			data->autostretch = autostretch;
			data->invert = invert;
			data->use_human = FALSE;
			data->use_even = FALSE;
			data->bitpix = bitdepth;
			data->filename = NULL;
			data->destroy_fn = mask_from_lum_data_free;

			struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
			args->fit =  gfit;
			args->op = &op_desc_mask_from_luminance;
			args->verbose = TRUE;
			args->user = data;
			args->mask_creation = TRUE;
			args->max_threads = com.max_thread;
			args->target_layer_id = read_mask_target_id(
			    combo_mask_target_image, target_ids_image);

			if (!start_in_new_thread(generic_mask_worker, args))
				free_generic_mask_args(args);
		} else if (mask_type == 1) {
			/* Channel method */
			channel = gtk_spin_button_get_value_as_int(spin_mask_channel);

			mask_from_channel_data *data = calloc(1, sizeof(mask_from_channel_data));
			data->channel = channel;
			data->autostretch = autostretch;
			data->invert = invert;
			data->bitpix = bitdepth;
			data->filename = NULL;
			data->destroy_fn = mask_from_channel_data_free;

			struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
			args->fit =  gfit;
			args->op = &op_desc_mask_from_channel;
			args->verbose = TRUE;
			args->user = data;
			args->mask_creation = TRUE;
			args->max_threads = com.max_thread;
			args->target_layer_id = read_mask_target_id(
			    combo_mask_target_image, target_ids_image);

			if (!start_in_new_thread(generic_mask_worker, args))
				free_generic_mask_args(args);
		}
	}

	siril_close_dialog("mask_from_image_dialog");
}

/**
* on_combo_mask_from_image_type_changed:
* @combo: The combo box that changed
* @user_data: User data passed to the callback
*
* Handler for mask type combo box change event.
* Shows/hides the appropriate grid based on whether Luminance or Channel is selected.
*/
void on_combo_mask_from_image_type_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	gint active = gtk_drop_down_get_selected(combo);

	switch (active) {
		case 0: /* Luminance */
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, TRUE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, FALSE);
			break;
		case 1: /* Channel */
			if (mask_luminance_grid) gtk_widget_set_visible(mask_luminance_grid, FALSE);
			if (mask_channel_grid) gtk_widget_set_visible(mask_channel_grid, TRUE);
			break;
		default:
			break;
	}
}

/**
* on_combo_mask_luminance_type_changed:
* @combo: The combo box that changed
* @user_data: User data passed to the callback
*
* Handler for luminance type combo box change event.
* Enables/disables the custom luminance weight spin buttons based on selection
* and sets preset values for Even-weighted and Human-weighted options.
*/
void on_combo_mask_luminance_type_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	gint active = gtk_drop_down_get_selected(combo);

	gboolean sensitive = (active == 2); /* Custom option */

	if (spin_mask_lr) gtk_widget_set_sensitive(GTK_WIDGET(spin_mask_lr), sensitive);
	if (spin_mask_lg) gtk_widget_set_sensitive(GTK_WIDGET(spin_mask_lg), sensitive);
	if (spin_mask_lb) gtk_widget_set_sensitive(GTK_WIDGET(spin_mask_lb), sensitive);

	/* Set preset values based on selection */
	switch (active) {
		case 0: /* Even-weighted */
			if (spin_mask_lr) gtk_spin_button_set_value(spin_mask_lr, 0.333);
			if (spin_mask_lg) gtk_spin_button_set_value(spin_mask_lg, 0.333);
			if (spin_mask_lb) gtk_spin_button_set_value(spin_mask_lb, 0.333);
			break;
		case 1: /* Human-weighted */
			if (spin_mask_lr) gtk_spin_button_set_value(spin_mask_lr, 0.2126);
			if (spin_mask_lg) gtk_spin_button_set_value(spin_mask_lg, 0.7152);
			if (spin_mask_lb) gtk_spin_button_set_value(spin_mask_lb, 0.0722);
			break;
		case 2: /* Custom */
			/* Leave values as-is, user will set them */
			break;
		default:
			break;
	}
}

/**
* on_mask_from_stars_dialog_show:
* @widget: The dialog widget
* @user_data: User data passed to the callback
*
* Handler for the dialog show event.
* Initializes static widget pointers on first show.
*/
void on_mask_from_stars_dialog_show(GtkWidget *widget, gpointer user_data) {
	masks_gui_init_statics();
	refresh_mask_target_combo("mask_from_stars_dialog",
	                          &combo_mask_target_stars,
	                          &target_ids_stars);
	// TODO: initialize the bitdepth combo box based on the preference, when added
}

/**
* on_mask_from_stars_close_clicked:
* @button: The button that was clicked
* @user_data: User data passed to the callback
*
* Handler for the Close button click event.
* Closes the mask from stars dialog.
*/
void on_mask_from_stars_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_from_stars_dialog");
}

/**
* on_mask_from_stars_apply_clicked:
* @button: The button that was clicked
* @user_data: User data passed to the callback
*
* Handler for the Apply button click event.
* Applies the mask creation operation from detected stars.
*/
void on_mask_from_stars_apply_clicked(GtkButton *button, gpointer user_data) {
	/* No pre-free of gfit->mask here: mask_create_from_stars replaces an
	 * existing mask itself, and freeing it up front destroyed the pre-op
	 * state before the worker's undo snapshot could capture it — and did
	 * so even when the worker then refused the operation. */

	/* Get star radius (FWHM multiplier) */
	gfloat star_radius = (gfloat) gtk_spin_button_get_value(spin_mask_star_radius);

	/* Get the bitdepth */
	gint bitdepth_index = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_mask_from_stars_bitdepth));
	uint8_t bitdepth = (uint8_t) bitdepth_index == 0 ? 8 : bitdepth_index == 1 ? 16 : 32;

	/* Get feather radius */
	gdouble feather_radius = gtk_spin_button_get_value(spin_mask_feather);

	/* Get invert option */
	gboolean invert = siril_toggle_get_active(GTK_WIDGET(toggle_mask_stars_invert));

	/* Undo is saved by generic_mask_worker after its pre-checks pass —
	 * saving here as well produced a duplicate entry, and a nonsensical
	 * one when the worker refused the operation (e.g. routing-target
	 * dimension mismatch). */

	mask_from_stars_data *data = new_mask_from_stars_data();
	data->r = star_radius;
	data->feather = feather_radius;
	data->invert = invert;
	data->bitdepth = bitdepth;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_stars;
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->mask_creation = TRUE;
	args->target_layer_id = read_mask_target_id(
	    combo_mask_target_stars, target_ids_stars);

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);

	siril_close_dialog("mask_from_stars_dialog");
}

void on_blur_mask_apply_clicked(GtkButton *button, gpointer user_data) {
	masks_gui_init_statics();
	GtkSpinButton *spin = spin_blur_radius;
	float radius = gtk_spin_button_get_value(spin);

	mask_blur_data *data = calloc(1, sizeof(mask_blur_data));
	data->radius = radius;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_blur;
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);
}

void on_feather_mask_apply_clicked(GtkButton *button, gpointer user_data) {
	masks_gui_init_statics();
	GtkSpinButton *spin = spin_feather_distance;
	GtkDropDown *combo = combo_feather_type;
	float distance = gtk_spin_button_get_value(spin);
	feather_mode mode = (feather_mode) gtk_drop_down_get_selected(combo);

	mask_feather_data *data = calloc(1, sizeof(mask_feather_data));
	data->distance = distance;
	data->mode = mode;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_feather;
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);
}

void on_multiply_mask_apply_clicked(GtkButton *button, gpointer user_data) {
	masks_gui_init_statics();
	GtkSpinButton *spin = spin_multiply_factor;
	float factor = gtk_spin_button_get_value(spin);

	mask_fmul_data *data = calloc(1, sizeof(mask_fmul_data));
	data->factor = factor;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_multiply;
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);
}

void on_blur_mask_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_blur_dialog");
}

void on_feather_mask_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_feather_dialog");
}

void on_multiply_mask_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_scale_dialog");
}

void on_button_pick_from_image_clicked(GtkButton *button, gpointer user_data) {
	mouse_status = MOUSE_ACTION_SAMPLE_MASK_COLOR;
//	siril_message_dialog(GTK_MESSAGE_INFO, _("Pick a color"),
//	                     _("Click on the image to select a color. The chromaticity will be extracted from the pixel you click."));
}

/**
 * on_color_display_draw:
 * @widget: The drawing area widget
 * @cr: The cairo context
 * @user_data: User data
 *
 * Draw callback for the color display area.
 */
/* GtkDrawingAreaDrawFunc — was the GTK3 "draw" signal handler bound
 * from mask_from_chromaticity.ui.  GTK4 dropped that signal; the new
 * way is gtk_drawing_area_set_draw_func() with this 5-arg signature.
 * Wired in on_mask_from_color_dialog_show below. */
static void on_color_display_draw(GtkDrawingArea *area, cairo_t *cr,
                                  int width, int height, gpointer user_data) {
	(void)area; (void)user_data;
	/* Fill */
	cairo_set_source_rgb(cr, selected_color_r, selected_color_g, selected_color_b);
	cairo_rectangle(cr, 0, 0, width, height);
	cairo_fill(cr);
	/* Border */
	cairo_set_source_rgb(cr, 0.5, 0.5, 0.5);
	cairo_set_line_width(cr, 1.0);
	cairo_rectangle(cr, 0.5, 0.5, width - 1, height - 1);
	cairo_stroke(cr);
}

void on_mask_from_color_dialog_show(GtkWidget *widget, gpointer user_data) {
	masks_gui_init_statics();
	if (drawing_area_color_display) {
		/* Idempotent wiring (the dialog can be reopened multiple times). */
		if (!g_object_get_data(G_OBJECT(drawing_area_color_display),
		                       "siril-color-display-wired")) {
			gtk_drawing_area_set_draw_func(GTK_DRAWING_AREA(drawing_area_color_display),
			                               on_color_display_draw, NULL, NULL);
			g_object_set_data(G_OBJECT(drawing_area_color_display),
			                  "siril-color-display-wired", GINT_TO_POINTER(1));
		}
	}
	refresh_mask_target_combo("mask_from_color_dialog",
	                          &combo_mask_target_color,
	                          &target_ids_color);

	/* Trigger initial draw */
	if (drawing_area_color_display) {
		gtk_widget_queue_draw(drawing_area_color_display);
	}
}

void mask_color_handle_image_click(int x, int y) {
	/* an operation is writing the pixels: no colour to pick */
	fits *fit = gfit_reader_trylock();
	if (!fit) return;

	if (x < 0 || x >= fit->rx || y < 0 || y >= fit->ry) {
		gfit_reader_unlock(fit);
		return;
	}

	/* Display y is top-down; FITS row index needs the -1 — without it,
	 * y == 0 (top row) read one full row past the plane. */
	size_t pixel_index = (size_t)(fit->ry - 1 - y) * fit->rx + x;
	float r, g, b;

	if (fit->type == DATA_USHORT) {
		r = fit->pdata[RLAYER][pixel_index] / 65535.0f;
		g = fit->pdata[GLAYER][pixel_index] / 65535.0f;
		b = fit->pdata[BLAYER][pixel_index] / 65535.0f;
	} else {
		r = fit->fpdata[RLAYER][pixel_index];
		g = fit->fpdata[GLAYER][pixel_index];
		b = fit->fpdata[BLAYER][pixel_index];
	}
	gfit_reader_unlock(fit);

	/* Store the color values */
	selected_color_r = CLAMP(r, 0.0f, 1.0f);
	selected_color_g = CLAMP(g, 0.0f, 1.0f);
	selected_color_b = CLAMP(b, 0.0f, 1.0f);
	siril_log_debug("Selected color R: %f, G: %f, B: %f\n", selected_color_r, selected_color_g, selected_color_b);

	/* Redraw the color display */
	if (drawing_area_color_display) {
		gtk_widget_queue_draw(drawing_area_color_display);
	}
}

void on_mask_color_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_from_color_dialog");
}

void on_mask_color_apply_clicked(GtkButton *button, gpointer user_data) {
	if (! gfit) return;

	/* Check that widgets are initialized */
	if (!combo_color_mask_bitdepth || !drawing_area_color_display ||
	    !scale_color_tolerance || !scale_lum_min || !scale_lum_max ||
	    !spin_color_feather || !toggle_color_mask_invert) {
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Initialization error"),
		                     _("Color mask dialog widgets not properly initialized."));
		return;
	}

	gint bitdepth_index = gtk_drop_down_get_selected(GTK_DROP_DOWN(combo_color_mask_bitdepth));
	uint8_t bitdepth = (uint8_t)(bitdepth_index == 0 ? 8 : bitdepth_index == 1 ? 16 : 32);
	gint feather_radius = gtk_spin_button_get_value_as_int(spin_color_feather);
	gboolean invert = siril_toggle_get_active(GTK_WIDGET(toggle_color_mask_invert));
	gboolean cleanup = siril_toggle_get_active(GTK_WIDGET(toggle_color_mask_cleanup));

	float r = selected_color_r;
	float g = selected_color_g;
	float b = selected_color_b;

	/* Ensure we have non-zero values */
	if (r < 0.0001f) r = 0.0001f;
	if (g < 0.0001f) g = 0.0001f;
	if (b < 0.0001f) b = 0.0001f;

	float sum = r + g + b;

	/* This check should now be much more lenient */
	if (sum < 0.0003f) {
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Invalid color"),
		                     _("Selected color is too close to black. Please choose a color with some brightness."));
		return;
	}

	float chrom_r = r / sum;
	float chrom_g = g / sum;
	float chrom_b = b / sum;

	float tolerance = gtk_range_get_value(GTK_RANGE(scale_color_tolerance));
	float lum_min = gtk_range_get_value(GTK_RANGE(scale_lum_min));
	float lum_max = gtk_range_get_value(GTK_RANGE(scale_lum_max));

	mask_from_color_data *data = calloc(1, sizeof(mask_from_color_data));
	data->chrom_center_r = chrom_r;
	data->chrom_center_g = chrom_g;
	data->chrom_center_b = chrom_b;
	data->chrom_tolerance = tolerance;
	data->lum_min = lum_min;
	data->lum_max = lum_max;
	data->feather_radius = feather_radius;
	data->invert = invert;
	data->bitpix = bitdepth;
	data->cleanup = cleanup;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_color;
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->mask_creation = TRUE;
	args->target_layer_id = read_mask_target_id(
	    combo_mask_target_color, target_ids_color);

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);

	// For now, don't close the dialog as this mask typically takes a bit of refinement.
//	siril_close_dialog("mask_from_color_dialog");
}

void on_threshold_mask_show(GtkWidget *widget, gpointer user_data) {
	masks_gui_init_statics();
	if (gfit->mask) {
		switch(gfit->mask->bitpix) {
			case 8: {
				gtk_spin_button_set_adjustment(spin_mask_threshold_min, adj_mask_thresh_min_8bit);
				gtk_spin_button_set_adjustment(spin_mask_threshold_max, adj_mask_thresh_max_8bit);
				gtk_spin_button_set_adjustment(spin_mask_threshold_range, adj_thresh_feather_8bit);
				gtk_spin_button_set_digits(spin_mask_threshold_min, 0);
				gtk_spin_button_set_digits(spin_mask_threshold_max, 0);
				gtk_spin_button_set_digits(spin_mask_threshold_range, 0);
				break;
			}
			case 16: {
				gtk_spin_button_set_adjustment(spin_mask_threshold_min, adj_mask_thresh_min_16bit);
				gtk_spin_button_set_adjustment(spin_mask_threshold_max, adj_mask_thresh_max_16bit);
				gtk_spin_button_set_adjustment(spin_mask_threshold_range, adj_thresh_feather_16bit);
				gtk_spin_button_set_digits(spin_mask_threshold_min, 0);
				gtk_spin_button_set_digits(spin_mask_threshold_max, 0);
				gtk_spin_button_set_digits(spin_mask_threshold_range, 0);
				break;
			}
			default: {
				gtk_spin_button_set_adjustment(spin_mask_threshold_min, adj_mask_thresh_min_float);
				gtk_spin_button_set_adjustment(spin_mask_threshold_max, adj_mask_thresh_max_float);
				gtk_spin_button_set_adjustment(spin_mask_threshold_range, adj_thresh_feather_float);
				gtk_spin_button_set_digits(spin_mask_threshold_min, 3);
				gtk_spin_button_set_digits(spin_mask_threshold_max, 3);
				gtk_spin_button_set_digits(spin_mask_threshold_range, 3);
				break;
			}
		}
	}
}

void on_threshold_mask_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("mask_thresholds_dialog");
}

void on_threshold_mask_apply_clicked(GtkButton *button, gpointer user_data) {
	float min_val = gtk_spin_button_get_value(spin_mask_threshold_min);
	float max_val = gtk_spin_button_get_value(spin_mask_threshold_max);
	float range = gtk_spin_button_get_value(spin_mask_threshold_range);

	mask_thresh_data *data = calloc(1, sizeof(mask_thresh_data));
	data->min_val = min_val;
	data->max_val = max_val;
	data->range = range;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_threshold;
	args->description = _("Mask intensity thresholding");  // override: variant label
	args->verbose = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args))
		free_generic_mask_args(args);
}
