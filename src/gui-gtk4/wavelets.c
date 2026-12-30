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

/* GTK callbacks, preview logic and idle functions for the Wavelets dialogs. */

#include <math.h>

#include <gtk/gtk.h>

#include "algos/Def_Wavelet.h"
#include "algos/wavelet_denoise.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "filters/wavelets.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "gui-gtk4/wavelets.h"
#include "io/sequence.h"
#include "io/single_image.h"

static float wavelet_value[6];
/* Guards the preview/denoise change handlers against re-entrancy while we set
 * widget states programmatically (e.g. from reset_scale_w). */
static gboolean block_preview_toggle = FALSE;
/* Guards against feedback between a layer's strength spinbutton (linear,
 * shows the coefficient) and its slider (logarithmic) while one updates the
 * other. */
static gboolean wavelet_sync_block = FALSE;

/* Per-scale row widgets. Each layer has a strength row (scale + spin + preview
 * + reset) in the "Adjust" grid, and a per-scale NR adjustment row (scale + spin
 * + per-layer enable + reset) grouped in the "Denoising" frame's grid. */
static GtkWidget *wavelets_label_w[6] = { NULL };
static GtkRange *wavelets_scale_w[6] = { NULL };
static GtkSpinButton *wavelets_spin_w[6] = { NULL };
static GtkCheckButton *wavelets_preview_btn[6] = { NULL };
static GtkWidget *wavelets_reset_w[6] = { NULL };
static GtkWidget *wavelets_dlabel_w[6] = { NULL };
static GtkWidget *wavelets_dscale_w[6] = { NULL };
static GtkSpinButton *wavelets_denoise_w[6] = { NULL };
static GtkCheckButton *wavelets_denoise_en_w[6] = { NULL };
static GtkWidget *wavelets_dreset_w[6] = { NULL };
/* Header for the grouped per-scale NR adjustment section (shown/hidden with the
 * rows). */
static GtkWidget *wavelets_nr_section_label = NULL;
/* Placeholder shown in the "Adjust" frame before a decomposition exists; its
 * visibility is the inverse of the layer controls'. */
static GtkWidget *wavelets_placeholder_label = NULL;
/* Number of wavelet layers in the current decomposition (0 before the first
 * Execute). Layer controls are shown for exactly this many layers, regardless
 * of the Nb-of-layers spinbutton, so uncomputed scales never show stale
 * controls. */
static int nb_computed_layers = 0;

static GtkSpinButton *wavelets_plans_spin = NULL;
static GtkWidget *wavelets_frame = NULL, *wavelets_reset_btn = NULL;
static GtkDropDown *wavelets_type_combo = NULL;
static GtkSpinButton *wavelets_extract_spin = NULL;
static GtkDropDown *wavelets_extract_interp = NULL;

/* Global denoising parameters (live in the permanent "Denoising" frame). */
static GtkWidget *denoise_frame = NULL, *denoise_options_box = NULL;
static GtkCheckButton *denoise_enable_btn = NULL, *denoise_soft_btn = NULL;
static GtkCheckButton *denoise_perband_btn = NULL, *denoise_anscombe_btn = NULL;
static GtkDropDown *denoise_method_combo = NULL;
static GtkSpinButton *denoise_k_spin = NULL;
static GtkLabel *denoise_sigma_label = NULL;
/* When off (the default) the per-scale denoise adjustment rows are hidden, so
 * the single global strength stays the obvious primary control; ticking it
 * reveals the second-order per-scale adjustments. */
static GtkCheckButton *denoise_perscale_btn = NULL;

/* "Apply to sequence" controls: when ticked (and a sequence is loaded) OK runs
 * a full decompose+denoise+reconstruct on every selected frame instead of the
 * loaded image, generating a new sequence with the given prefix. */
static GtkCheckButton *wavelets_seq_apply_btn = NULL;
static GtkEntry *wavelets_seq_prefix_entry = NULL;

static struct denoise_params wavelet_denoise;
/* Whether the current decomposition was built in the Anscombe VST domain
 * (captured at Execute from the VST checkbox). Reconstruction must match. */
static gboolean wavelet_vst_applied = FALSE;

/* A layer takes part in the live preview when its row is visible (i.e. within
 * the current number of layers) and its per-layer preview toggle is active. */
static gboolean layer_preview_active(int i) {
	return gtk_widget_get_visible(GTK_WIDGET(wavelets_scale_w[i]))
			&& siril_toggle_get_active(GTK_WIDGET(wavelets_preview_btn[i]));
}

static gboolean any_layer_preview_active(void) {
	for (int i = 0; i < 6; i++)
		if (layer_preview_active(i))
			return TRUE;
	return FALSE;
}

/* A layer is denoised when its row is visible and its per-layer Enable is on. */
static gboolean layer_denoise_active(int i) {
	return gtk_widget_get_visible(GTK_WIDGET(wavelets_scale_w[i]))
			&& siril_toggle_get_active(GTK_WIDGET(wavelets_denoise_en_w[i]));
}

/* Whether the user has opted into per-scale denoise adjustments (off by
 * default, so the global strength reads as the primary control). */
static gboolean denoise_perscale_shown(void) {
	return siril_toggle_get_active(GTK_WIDGET(denoise_perscale_btn));
}

/* The per-scale denoise adjustment row (label + slider + spin + enable + reset)
 * is shown only for an active layer AND only when per-scale adjustments are
 * enabled. Hiding it leaves the underlying values untouched (neutral 1.0,
 * per-layer Enable on) so denoising behaviour is unchanged. */
static void set_denoise_row_visible(int i, gboolean layer_active) {
	gboolean vis = layer_active && denoise_perscale_shown();
	gtk_widget_set_visible(wavelets_dlabel_w[i], vis);
	gtk_widget_set_visible(wavelets_dscale_w[i], vis);
	gtk_widget_set_visible(GTK_WIDGET(wavelets_denoise_w[i]), vis);
	gtk_widget_set_visible(GTK_WIDGET(wavelets_denoise_en_w[i]), vis);
	gtk_widget_set_visible(wavelets_dreset_w[i], vis);
}

static void set_scale_row_visible(int i, gboolean vis) {
	gtk_widget_set_visible(wavelets_label_w[i], vis);
	gtk_widget_set_visible(GTK_WIDGET(wavelets_scale_w[i]), vis);
	gtk_widget_set_visible(GTK_WIDGET(wavelets_spin_w[i]), vis);
	gtk_widget_set_visible(GTK_WIDGET(wavelets_preview_btn[i]), vis);
	gtk_widget_set_visible(wavelets_reset_w[i], vis);
	set_denoise_row_visible(i, vis);
}

/* Show the strength and per-scale NR controls for exactly the layers the
 * current decomposition produced (nb_computed_layers), plus the grouped NR
 * section header when per-scale adjustments are enabled. The Nb-of-layers
 * spinbutton is only the target for the next Execute: it does not reveal
 * controls for scales that have not been computed yet. */
static void refresh_layer_visibility(void) {
	for (int i = 0; i < 6; i++)
		set_scale_row_visible(i, i < nb_computed_layers);
	gtk_widget_set_visible(wavelets_nr_section_label,
			denoise_perscale_shown() && nb_computed_layers > 0);
	/* The placeholder fills the "Adjust" frame until controls exist. */
	gtk_widget_set_visible(wavelets_placeholder_label, nb_computed_layers == 0);
}

/* Ask the dialog window to shrink back to its natural size. GTK4 has no
 * gtk_window_resize; setting the default size resizes a mapped window. When
 * preserve_width is set the current width is kept (used when hiding rows
 * mid-session); otherwise both dimensions snap to natural (used on show, where
 * a reused window can reappear oversized with blank space at the bottom). */
static void request_window_natural_size(GtkWidget *w, gboolean preserve_width) {
	GtkRoot *root = gtk_widget_get_root(w);
	if (!GTK_IS_WINDOW(root))
		return;
	int width = -1;
	if (preserve_width) {
		int cur = gtk_widget_get_width(GTK_WIDGET(root));
		if (cur > 0)
			width = cur;
	}
	gtk_window_set_default_size(GTK_WINDOW(root), width, -1);
}

/* The denoise strength widgets of a layer are only adjustable when that layer's
 * denoising is enabled. */
static void set_layer_denoise_sensitive(int i, gboolean en) {
	gtk_widget_set_sensitive(wavelets_dscale_w[i], en);
	gtk_widget_set_sensitive(GTK_WIDGET(wavelets_denoise_w[i]), en);
	gtk_widget_set_sensitive(wavelets_dreset_w[i], en);
}

static gboolean global_denoise_enabled(void) {
	return siril_toggle_get_active(GTK_WIDGET(denoise_enable_btn));
}

/* Grey the global denoise options unless the master switch is on, and each
 * layer's denoise strength unless both the master and that layer are on. */
static void refresh_denoise_sensitivity(void) {
	gboolean g = global_denoise_enabled();
	gtk_widget_set_sensitive(denoise_options_box, g);
	for (int i = 0; i < 6; i++)
		set_layer_denoise_sensitive(i,
				g && siril_toggle_get_active(GTK_WIDGET(wavelets_denoise_en_w[i])));
}

/* Read the denoising widgets into wavelet_denoise. A layer is denoised only
 * when the master switch AND its per-layer Enable are both on; a disabled layer
 * contributes a factor of 0 (no shrinkage on that scale). */
static void sync_denoise_params(void) {
	denoise_params_init(&wavelet_denoise);
	gboolean any = FALSE;
	for (int i = 0; i < 6; i++) {
		gboolean en = layer_denoise_active(i);
		wavelet_denoise.f[i] = en
				? (float) gtk_spin_button_get_value(wavelets_denoise_w[i]) : 0.f;
		if (en)
			any = TRUE;
	}
	wavelet_denoise.enabled = global_denoise_enabled() && any;
	wavelet_denoise.method =
			(gtk_drop_down_get_selected(denoise_method_combo) == 0)
			? WD_BISHRINK : WD_THRESHOLD;
	wavelet_denoise.k = (float) gtk_spin_button_get_value(denoise_k_spin);
	wavelet_denoise.soft = siril_toggle_get_active(GTK_WIDGET(denoise_soft_btn));
	wavelet_denoise.sigma_source =
			siril_toggle_get_active(GTK_WIDGET(denoise_perband_btn))
			? WD_SIGMA_PER_BAND : WD_SIGMA_PROPAGATED;
	wavelet_denoise.anscombe = wavelet_vst_applied;
}

static void wavelets_dialog_init_statics(void) {
	if (wavelets_plans_spin) return;
	char name[24];
	for (int i = 0; i < 6; i++) {
		snprintf(name, sizeof(name), "label_w%d", i);
		wavelets_label_w[i] = GTK_WIDGET(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "scale_w%d", i);
		wavelets_scale_w[i] = GTK_RANGE(gtk_builder_get_object(gui.builder, name));
		/* the shared slider handler recovers its layer index from this */
		g_object_set_data(G_OBJECT(wavelets_scale_w[i]), "wavelet-layer", GINT_TO_POINTER(i));
		snprintf(name, sizeof(name), "spin_w%d", i);
		wavelets_spin_w[i] = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "preview_w%d", i);
		wavelets_preview_btn[i] = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "reset_w%d", i);
		wavelets_reset_w[i] = GTK_WIDGET(gtk_builder_get_object(gui.builder, name));
		g_object_set_data(G_OBJECT(wavelets_reset_w[i]), "wavelet-layer", GINT_TO_POINTER(i));
		snprintf(name, sizeof(name), "dlabel_w%d", i);
		wavelets_dlabel_w[i] = GTK_WIDGET(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "dscale_w%d", i);
		wavelets_dscale_w[i] = GTK_WIDGET(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "denoise_w%d", i);
		wavelets_denoise_w[i] = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, name));
		snprintf(name, sizeof(name), "denoise_en_w%d", i);
		wavelets_denoise_en_w[i] = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, name));
		g_object_set_data(G_OBJECT(wavelets_denoise_en_w[i]), "wavelet-layer", GINT_TO_POINTER(i));
		snprintf(name, sizeof(name), "dreset_w%d", i);
		wavelets_dreset_w[i] = GTK_WIDGET(gtk_builder_get_object(gui.builder, name));
		g_object_set_data(G_OBJECT(wavelets_dreset_w[i]), "wavelet-layer", GINT_TO_POINTER(i));
	}
	wavelets_plans_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spinbutton_plans_w"));
	wavelets_frame = GTK_WIDGET(gtk_builder_get_object(gui.builder, "frame_wavelets"));
	wavelets_reset_btn = GTK_WIDGET(gtk_builder_get_object(gui.builder, "button_reset_w"));
	wavelets_type_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "combobox_type_w"));
	wavelets_extract_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spinbutton_extract_w"));
	wavelets_extract_interp = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "combo_interpolation_extract_w"));

	denoise_frame = GTK_WIDGET(gtk_builder_get_object(gui.builder, "frame_denoise"));
	denoise_options_box = GTK_WIDGET(gtk_builder_get_object(gui.builder, "grid_denoise"));
	denoise_enable_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_enable"));
	denoise_anscombe_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_anscombe"));
	denoise_soft_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_soft"));
	denoise_perband_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_perband"));
	denoise_method_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "denoise_method"));
	denoise_k_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "denoise_k"));
	denoise_sigma_label = GTK_LABEL(gtk_builder_get_object(gui.builder, "denoise_sigma_label"));
	denoise_perscale_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "denoise_perscale"));
	wavelets_nr_section_label = GTK_WIDGET(gtk_builder_get_object(gui.builder, "nr_section_label"));
	wavelets_placeholder_label = GTK_WIDGET(gtk_builder_get_object(gui.builder, "wavelet_placeholder_label"));
	wavelets_seq_apply_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "wavelets_seq_apply"));
	wavelets_seq_prefix_entry = GTK_ENTRY(gtk_builder_get_object(gui.builder, "wavelets_seq_prefix"));
	gtk_widget_set_sensitive(GTK_WIDGET(wavelets_seq_prefix_entry),
			siril_toggle_get_active(GTK_WIDGET(wavelets_seq_apply_btn)));

	denoise_params_init(&wavelet_denoise);
	/* per-scale adjustments start hidden (checkbox off), so hide the section now
	 * to avoid a flash before the first reset_scale_w() runs */
	refresh_layer_visibility();
	refresh_denoise_sensitivity();
}

static void reset_scale_w() {
	set_notify_block(TRUE);
	block_preview_toggle = TRUE;
	wavelet_sync_block = TRUE;
	for (int i = 0; i < 6; i++) {
		/* neutral strength coefficient 1.0: spin shows 1, slider at log10(1)=0 */
		wavelet_value[i] = 1.f;
		gtk_spin_button_set_value(wavelets_spin_w[i], 1.0);
		gtk_range_set_value(wavelets_scale_w[i], 0.0);
		gtk_spin_button_set_value(wavelets_denoise_w[i], 1.0);
		siril_toggle_set_active(GTK_WIDGET(wavelets_preview_btn[i]), TRUE);
		/* per-layer denoise enabled by default; the master switch (off) still
		 * gates whether any denoising happens */
		siril_toggle_set_active(GTK_WIDGET(wavelets_denoise_en_w[i]), TRUE);
	}
	wavelet_sync_block = FALSE;
	/* Leave the Nb-of-layers spinbutton alone: it holds the target for the next
	 * Execute, and the visible controls track the computed layer count instead. */
	/* global denoising back to defaults: off, BiShrink, k=3, soft, propagated */
	siril_toggle_set_active(GTK_WIDGET(denoise_enable_btn), FALSE);
	gtk_drop_down_set_selected(denoise_method_combo, 0);
	gtk_spin_button_set_value(denoise_k_spin, 3.0);
	siril_toggle_set_active(GTK_WIDGET(denoise_soft_btn), TRUE);
	siril_toggle_set_active(GTK_WIDGET(denoise_perband_btn), FALSE);
	/* per-scale adjustments hidden by default: global strength is the primary
	 * control. Refresh the NR section visibility for the current layer count. */
	siril_toggle_set_active(GTK_WIDGET(denoise_perscale_btn), FALSE);
	refresh_layer_visibility();
	refresh_denoise_sensitivity();
	block_preview_toggle = FALSE;
	set_notify_block(FALSE);
}

/* Preview reconstruction. Runs on a background thread (via
 * generic_image_worker) so the heavy reconstruction + denoising never blocks
 * the GUI; the worker swaps the result into gfit and refreshes the display on
 * its completion idle. Only the layers whose preview toggle is active use their
 * adjusted strength; every other layer is held at the neutral 1.0 so the
 * preview isolates the previewed layers. Denoising/VST ride in wrecons_data. */
static int update_wavelets() {
	/* No live decomposition — the tool was invalidated (dialog hidden or the
	 * active FLIS layer changed) after this update was scheduled. */
	if (nb_computed_layers == 0)
		return 0;
	struct wrecons_data *wrecons_args = calloc(1, sizeof(struct wrecons_data));
	if (!wrecons_args) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	wrecons_args->destroy_fn = free_wrecons_data;
	wrecons_args->nb_chan = gfit->naxes[2];
	for (int i = 0; i < 6; i++)
		wrecons_args->coef[i] = layer_preview_active(i) ? wavelet_value[i] : 1.f;
	sync_denoise_params();
	wrecons_args->denoise = wavelet_denoise;

	/* The held transform covers the whole image, so a region preview still
	 * reconstructs from full-image geometry and windows the result out.
	 * Where that window is comes from the worker at run time (it owns the
	 * region); only the full geometry has to be recorded here. */
	wrecons_args->full_rx = gfit->rx;
	wrecons_args->full_ry = gfit->ry;

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_wrecons_data(wrecons_args);
		return 1;
	}
	args->fit = gfit;
	args->op = &op_desc_wrecons;
	args->description = _("Wavelets preview");  // override: variant label
	args->verbose = FALSE;
	args->user = wrecons_args;
	args->max_threads = com.max_thread;
	args->for_preview = TRUE;
	if (!start_in_new_thread(generic_image_worker, args))
		free_generic_img_args(args);
	return 0;
}

/* Schedule a debounced preview refresh (used by the strength and denoise
 * controls). No-op visually when no layer preview is active. */
static void schedule_preview_update(void) {
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = update_wavelets;
	param->show_preview = any_layer_preview_active();
	notify_update((gpointer) param);
}

/* Refresh the estimated per-channel noise readout from the computed transform. */
static void update_sigma_readout(void) {
	const char *names[3] = { "r_rawdata.wave", "g_rawdata.wave", "b_rawdata.wave" };
	const char *tmpdir = g_get_tmp_dir();
	GString *str = g_string_new(_("Noise σ: "));
	for (int i = 0; i < gfit->naxes[2]; i++) {
		double s;
		/* from the held transform when there is one, else from the file */
		gboolean got = wavelet_session_sigma(i, &s, com.max_thread);
		if (!got) {
			gchar *dir = g_build_filename(tmpdir, names[i], NULL);
			got = !wavelet_sigma_from_file(dir, &s, com.max_thread);
			g_free(dir);
		}
		if (got)
			g_string_append_printf(str, "%s%.4g", i ? ", " : "", s);
		else
			g_string_append(str, i ? ", ?" : "?");
	}
	gtk_label_set_text(denoise_sigma_label, str->str);
	g_string_free(str, TRUE);
}

/* Re-run the preview when the ROI is created, moved or cleared. */
static void wavelet_roi_changed(void) {
	if (gtk_widget_get_sensitive(wavelets_frame) != TRUE)
		return; /* nothing computed yet */
	update_image *param = malloc(sizeof(update_image));
	param->update_preview_fn = update_wavelets;
	param->show_preview = any_layer_preview_active();
	notify_update((gpointer) param);
}

/* TRUE while the processing thread computes the decomposition or applies the
 * operation, until the completion idle ran */
static gboolean wavelets_job_running = FALSE;
/* TRUE while the operation is applied, which changes the image itself */
static gboolean wavelets_applying = FALSE;
/* TRUE if the image changed while its decomposition was computed */
static gboolean wavelets_outdated = FALSE;

static void wavelets_startup() {
	for (int i = 0; i < 6; i++) {
		wavelet_value[i] = 1.f;
	}
	copy_gfit_to_backup();
	add_roi_callback(wavelet_roi_changed);
	roi_declare_op(&op_desc_wrecons);
}

/* Idle function: called after generic_image_worker finishes the wrecons apply */
static gboolean wrecons_idle(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	stop_processing_thread();
	wavelets_job_running = FALSE;
	wavelets_applying = FALSE;
	const gboolean success = !args->retval;
	free_generic_img_args(args);
	set_cursor_waiting(FALSE);
	if (success) {
		gfit_modified_update_gui();
		siril_close_dialog("wavelets_dialog");
	} else {
		/* the dialog can be used again */
		copy_gfit_to_backup();
		add_roi_callback(wavelet_roi_changed);
		roi_declare_op(&op_desc_wrecons);
	}
	return FALSE;
}

/* Completion idle for the decomposition: invoked by wavelet_transform_worker
 * once the .wave files are written and gfit is unlocked (so the tool is only
 * re-enabled when the transform is actually ready). Owns and frees the worker
 * args handed to it. */
static gboolean wavelet_compute_idle(gpointer p) {
	struct wavelet_transform_data *args = (struct wavelet_transform_data *)p;
	stop_processing_thread();
	wavelets_job_running = FALSE;
	siril_preview_settle();
	if (args->retval) {
		/* what was there before is gone too */
		gtk_widget_set_sensitive(wavelets_frame, FALSE);
		gtk_widget_set_sensitive(wavelets_reset_btn, FALSE);
		gtk_widget_set_sensitive(denoise_frame, FALSE);
		nb_computed_layers = 0;
		refresh_layer_visibility();
		siril_log_error(_("The wavelet layers could not be computed: is there enough memory, and space in %s?\n"),
				g_get_tmp_dir());
		queue_error_message_dialog(_("Error"), _("The wavelet layers could not be computed. See the log for more information."));
	}
	if (wavelets_outdated || args->retval) {
		wavelets_outdated = FALSE;
		wavelet_session_release();
		set_cursor_waiting(FALSE);
		free(p);
		return G_SOURCE_REMOVE;
	}
	gtk_widget_set_sensitive(wavelets_frame, TRUE);
	gtk_widget_set_sensitive(wavelets_reset_btn, TRUE);
	gtk_widget_set_sensitive(denoise_frame, TRUE);
	/* Only the layers that were actually decomposed get controls, even if the
	 * user later bumps the Nb-of-layers spinbutton to recompute more scales. */
	nb_computed_layers = args->Nbr_Plan;
	reset_scale_w();
	update_sigma_readout();
	set_cursor_waiting(FALSE);
	free(p);
	return G_SOURCE_REMOVE;
}

void on_wavelets_dialog_show(GtkWidget *widget, gpointer user_data) {
	wavelets_dialog_init_statics();
	wavelets_startup();
	/* A reused window can reappear at its previous (taller) size with blank space
	 * at the bottom now that the controls start hidden; snap it back to natural. */
	request_window_natural_size(widget, FALSE);
}

/* Called when gfit has become another layer or was changed by an operation, an
 * undo or an edit of the history (siril_preview_settle()): the computed
 * decomposition — the transform held in memory AND the .wave files — describes
 * the pixels that were there before.  Geometry guards cannot
 * catch a same-size layer, which would silently get the OLD layer's
 * reconstruction previewed (and on Apply, committed) into it.  So the whole
 * tool state goes stale on a switch: mirror the decomposition teardown of
 * on_wavelets_dialog_hide but keep the dialog open — the user re-runs the
 * transform on the new layer.  The preview backup needs no handling here: the
 * switch path already reverted the outgoing layer and re-armed the incoming
 * one. */
void wavelets_active_layer_changed(void) {
	if (wavelets_applying)
		return;
	if (wavelets_job_running)
		wavelets_outdated = TRUE;
	/* Drop any held transform even if the dialog never opened this session:
	 * cheap, and keeps the reconciler's contract simple.  May briefly block
	 * on an in-flight reconstruction (whose result the swap-point identity
	 * check then discards). */
	wavelet_session_release();
	if (!wavelets_frame || nb_computed_layers == 0)
		return;	/* dialog never built, or nothing computed — nothing stale */
	cancel_pending_update();
	gtk_widget_set_sensitive(wavelets_frame, FALSE);
	gtk_widget_set_sensitive(wavelets_reset_btn, FALSE);
	gtk_widget_set_sensitive(denoise_frame, FALSE);
	nb_computed_layers = 0;
	refresh_layer_visibility();
	siril_log_message(_("The image or the active layer changed: the wavelet decomposition no longer "
			"matches the image, please run the wavelet transform again.\n"));
}

void on_wavelets_dialog_hide(GtkWidget *widget, gpointer user_data) {
	gtk_widget_set_sensitive(wavelets_frame, FALSE);
	gtk_widget_set_sensitive(wavelets_reset_btn, FALSE);
	gtk_widget_set_sensitive(denoise_frame, FALSE);
	/* No live decomposition once closed: the tool must be recomputed on reopen,
	 * so drop the computed-layer count and hide the layer controls. */
	nb_computed_layers = 0;
	if (wavelets_plans_spin)
		refresh_layer_visibility();
	roi_declare_op(NULL);
	remove_roi_callback(wavelet_roi_changed);
	clear_backup();
	/* the held transform is only for this window's repeated reconstructions */
	wavelet_session_release();
}

void on_button_reset_w_clicked(GtkButton *button, gpointer user_data) {
	gtk_drop_down_set_selected(wavelets_type_combo, 1);
	reset_scale_w();
	schedule_preview_update();
}

void apply_wavelets_cancel(void) {
	/* drop any pending/in-flight preview, then restore the original pixels */
	if (!siril_preview_stop())
		return;
	/* Its completion idle works on the dialog, wait for it */
	if (wavelets_job_running)
		processing_request_cancel();
	while (wavelets_job_running) {
		if (!g_main_context_iteration(NULL, FALSE))
			g_usleep(1000);
	}
	/* closed meanwhile, by the end of the operation or by another call */
	if (!gtk_widget_get_visible(lookup_widget("wavelets_dialog")))
		return;
	if (gtk_widget_get_sensitive(wavelets_frame) == TRUE)
		siril_preview_hide();
	siril_close_dialog("wavelets_dialog");
}

/* Grey the output-prefix entry unless "Apply to sequence" is ticked. */
void on_wavelets_seq_apply_toggled(GtkCheckButton *button, gpointer user_data) {
	gtk_widget_set_sensitive(GTK_WIDGET(wavelets_seq_prefix_entry),
			siril_toggle_get_active(GTK_WIDGET(button)));
}

/* Apply the current wavelet settings (layers, type, per-layer coefficients,
 * denoising options and VST choice) to every selected frame of the loaded
 * sequence, producing a new "wv_" sequence. Each frame is decomposed and
 * reconstructed fresh, so this does not depend on a decomposition of the loaded
 * image. */
static void apply_wavelets_to_current_sequence(void) {
	/* stop any ROI compositing and restore the loaded frame first */
	roi_declare_op(NULL);
	remove_roi_callback(wavelet_roi_changed);
	siril_preview_hide();

	struct atrous_data *a = calloc(1, sizeof(struct atrous_data));
	if (!a) {
		PRINT_ALLOC_ERR;
		return;
	}
	a->destroy_fn = free_atrous_data;
	a->seq = &com.seq;
	/* use the number of layers actually decomposed when the user has run Execute,
	 * otherwise fall back to the Nb-of-layers spinbutton target */
	a->nbr_plan = nb_computed_layers > 0 ? nb_computed_layers
			: (int) gtk_spin_button_get_value(wavelets_plans_spin);
	a->type = gtk_drop_down_get_selected(wavelets_type_combo) + 1;
	a->anscombe = siril_toggle_get_active(GTK_WIDGET(denoise_anscombe_btn));
	for (int i = 0; i < 6; i++)
		a->coef[i] = wavelet_value[i];
	a->coef[6] = 1.f;
	/* sync_denoise_params() copies wavelet_vst_applied into the denoise params, so
	 * align it with the sequence's VST choice before reading them */
	wavelet_vst_applied = a->anscombe;
	sync_denoise_params();
	a->denoise = wavelet_denoise;
	const char *pfx = gtk_editable_get_text(GTK_EDITABLE(wavelets_seq_prefix_entry));
	a->seqEntry = strdup((pfx && pfx[0]) ? pfx : "wv_");

	siril_toggle_set_active(GTK_WIDGET(wavelets_seq_apply_btn), FALSE);
	apply_atrous_to_sequence(a);
}

void on_button_ok_w_clicked(GtkButton *button, gpointer user_data) {
	/* A background preview worker may still be running; finish it before we
	 * start the apply worker (start_in_new_thread allows only one at a time). */
	if (!siril_preview_stop())
		return;
	if (processing_is_job_active()) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return;
	}
	if (siril_toggle_get_active(GTK_WIDGET(wavelets_seq_apply_btn)) && sequence_is_loaded()) {
		apply_wavelets_to_current_sequence();
		siril_close_dialog("wavelets_dialog");
		return;
	}
	if (gtk_widget_get_sensitive(wavelets_frame) != TRUE) {
		/* Wavelets were never computed: nothing to apply. */
		siril_close_dialog("wavelets_dialog");
		return;
	}
	/* Apply always commits the full image. Stop ROI compositing now so the
	 * worker's notify_gfit_data_modified() does not paste the (restored,
	 * original) ROI back over the freshly reconstructed result. */
	roi_declare_op(NULL);
	remove_roi_callback(wavelet_roi_changed);
	/* The live preview may have been showing an isolated reconstruction (only
	 * some layers at their adjusted strength). Whatever was previewed, the
	 * applied result must use every layer's real strength. If a preview is
	 * active, gfit holds reconstructed pixels and the backup holds the
	 * original: restore the original first so the worker snapshots the correct
	 * undo "before" state before applying the full reconstruction. */
	if (is_preview_active())
		copy_backup_to_gfit();
	/* Nothing may put the original image back once the result is there */
	clear_backup();

	sync_denoise_params();

	set_cursor_waiting(TRUE);
	struct wrecons_data *wrecons_args = calloc(1, sizeof(struct wrecons_data));
	wrecons_args->destroy_fn = free_wrecons_data;
	wrecons_args->nb_chan = gfit->naxes[2];
	for (int i = 0; i < 6; i++)
		wrecons_args->coef[i] = wavelet_value[i];
	wrecons_args->denoise = wavelet_denoise;

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_wrecons;
	args->idle_function = wrecons_idle;
	args->description = _("Wavelets Transformation");  // override: variant label
	args->verbose = TRUE;
	args->user = wrecons_args;
	if (start_in_new_thread(generic_image_worker, args)) {
		wavelets_job_running = TRUE;
		wavelets_applying = TRUE;
	} else {
		free_generic_img_args(args);
		copy_gfit_to_backup();
		add_roi_callback(wavelet_roi_changed);
		roi_declare_op(&op_desc_wrecons);
		set_cursor_waiting(FALSE);
	}
}

gboolean on_button_cancel_w_clicked(GtkButton *button, gpointer user_data) {
	apply_wavelets_cancel();
	return FALSE;
}

void on_button_compute_w_clicked(GtkButton *button, gpointer user_data) {
	/* Drop any pending/in-flight preview first: otherwise start_in_new_thread
	 * below could be refused as busy, or a stale preview could fire against the
	 * transform we are about to recompute. */
	if (!siril_preview_stop())
		return;
	if (processing_is_job_active()) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return;
	}
	if (is_preview_active()) {
		copy_backup_to_gfit();
	}

	int Nbr_Plan = gtk_spin_button_get_value(wavelets_plans_spin);
	int Type_Transform = gtk_drop_down_get_selected(wavelets_type_combo) + 1;
	/* capture the VST choice for this decomposition so reconstruction matches */
	wavelet_vst_applied = siril_toggle_get_active(GTK_WIDGET(denoise_anscombe_btn));

	int mins = min(gfit->rx, gfit->ry);
	int maxplan = log(mins) / log(2) - 2;

	if (Nbr_Plan > maxplan) {
		char *msg = siril_log_message(
				_("Wavelet: maximum number of plans for this image size is %d\n"),
				maxplan);
		siril_message_dialog(GTK_MESSAGE_WARNING, _("Warning"), msg);
		Nbr_Plan = maxplan;
		gtk_spin_button_set_value(wavelets_plans_spin, Nbr_Plan);
	}

	if (Type_Transform != TO_PAVE_LINEAR && Type_Transform != TO_PAVE_BSPLINE) {
		char *msg = siril_log_message(_("Wavelet: type must be %d or %d\n"),
		TO_PAVE_LINEAR, TO_PAVE_BSPLINE);
		siril_message_dialog(GTK_MESSAGE_WARNING, _("Warning"), msg);
	}

	struct wavelet_transform_data *args = calloc(1, sizeof(struct wavelet_transform_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return;
	}
	args->Nbr_Plan = Nbr_Plan;
	args->Type_Transform = Type_Transform;
	args->anscombe = wavelet_vst_applied;
	/* the window reconstructs on every slider move, so keep the transform
	 * around rather than reading it back from disk each time */
	args->keep_in_memory = TRUE;
	/* the worker runs this on the main thread once the decomposition is done */
	args->idle = wavelet_compute_idle;

	set_cursor_waiting(TRUE);
	if (!start_in_new_thread(wavelet_transform_worker, args)) {
		free(args);
		set_cursor_waiting(FALSE);
		return;
	}
	wavelets_outdated = FALSE;
	wavelets_job_running = TRUE;
}

/****************** GUI for Wavelet Layers Extraction *****************/

void on_button_extract_w_ok_clicked(GtkButton *button, gpointer user_data) {
	int Nbr_Plan, Type, maxplan, mins;

	Nbr_Plan = gtk_spin_button_get_value(wavelets_extract_spin);
	Type = gtk_drop_down_get_selected(wavelets_extract_interp) + 1;// 1: linear, 2: bspline

	set_cursor_waiting(TRUE);
	mins = min(gfit->rx, gfit->ry);
	maxplan = log(mins) / log(2) - 2;

	if (Nbr_Plan > maxplan) {
		char *msg = siril_log_message(_("Wavelet: maximum number "
				"of plans for this image size is %d\n"), maxplan);
		siril_message_dialog(GTK_MESSAGE_WARNING, _("Warning"), msg);
		set_cursor_waiting(FALSE);
		return;
	}

	struct wavelets_filter_data *args = calloc(1, sizeof(struct wavelets_filter_data));

	args->Type = Type;
	args->Nbr_Plan = Nbr_Plan;
	args->fit = gfit;
	if (!start_in_new_thread(extract_plans, args)) {
		free(args);
		set_cursor_waiting(FALSE);
	}
}

void on_button_extract_w_close_clicked(GtkButton *button, gpointer user_data) {
	siril_close_dialog("extract_wavelets_layers_dialog");
}

/* The strength spinbutton holds the actual coefficient; mirror it onto the
 * layer's logarithmic slider and refresh the preview. */
static void strength_spin_changed(int n, GtkSpinButton *button) {
	if (wavelet_sync_block)
		return;
	double v = gtk_spin_button_get_value(button);
	wavelet_value[n] = (float) v;
	wavelet_sync_block = TRUE;
	gtk_range_set_value(wavelets_scale_w[n], log10(v));
	wavelet_sync_block = FALSE;
	schedule_preview_update();
}

void on_spin_w0_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(0, button);
}

void on_spin_w1_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(1, button);
}

void on_spin_w2_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(2, button);
}

void on_spin_w3_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(3, button);
}

void on_spin_w4_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(4, button);
}

void on_spin_w5_value_changed(GtkSpinButton *button, gpointer user_data) {
	strength_spin_changed(5, button);
}

/* Shared handler for the logarithmic strength sliders: the slider position is
 * log10(coefficient), so the coefficient is 10^position. Mirror it onto the
 * spinbutton (which shows the linear value) and refresh the preview. */
void on_wavelet_scale_changed(GtkRange *range, gpointer user_data) {
	if (wavelet_sync_block)
		return;
	int n = GPOINTER_TO_INT(g_object_get_data(G_OBJECT(range), "wavelet-layer"));
	double v = pow(10.0, gtk_range_get_value(range));
	wavelet_value[n] = (float) v;
	wavelet_sync_block = TRUE;
	gtk_spin_button_set_value(wavelets_spin_w[n], v);
	wavelet_sync_block = FALSE;
	schedule_preview_update();
}

/* Shared handler for every per-layer preview toggle. The preview shows the
 * combined effect of all currently-previewed layers, so any toggle simply
 * recomputes (or tears down) the single shared preview. */
void on_wavelet_preview_toggled(GtkCheckButton *button, gpointer user_data) {
	if (block_preview_toggle)
		return;
	/* Another toggle handled during the wait leaves it to this one */
	if (!siril_preview_stop())
		return;
	if (!any_layer_preview_active()) {
		/* Last previewed layer was just switched off: restore the original. */
		siril_preview_hide();
	} else {
		/* When no preview was active yet, gfit still holds the original
		 * pixels: snapshot them so the preview can be undone. Skip this when a
		 * preview is already showing, otherwise the reconstructed pixels would
		 * overwrite the original backup. */
		if (!is_preview_active())
			copy_gfit_to_backup();

		update_image *param = malloc(sizeof(update_image));
		param->update_preview_fn = update_wavelets;
		param->show_preview = TRUE;
		notify_update((gpointer) param);
	}
}

/* Strength reset button (top row): restore this layer's coefficient to 1.
 * Setting the spin to 1 fires its handler, which mirrors the slider and
 * refreshes the preview. */
void on_reset_w_clicked(GtkButton *button, gpointer user_data) {
	int layer = GPOINTER_TO_INT(g_object_get_data(G_OBJECT(button), "wavelet-layer"));
	gtk_spin_button_set_value(wavelets_spin_w[layer], 1.0);
}

/****************** Denoising controls *****************/

/* Master denoise toggle: grey/ungrey the global options and every layer's
 * denoise strength, then refresh the preview. */
void on_denoise_enable_toggled(GtkCheckButton *button, gpointer user_data) {
	refresh_denoise_sensitivity();
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

/* Per-layer denoise Enable toggle: grey/ungrey that layer's denoise strength
 * widgets (only effective while the master switch is on) and refresh. */
void on_denoise_layer_toggled(GtkCheckButton *button, gpointer user_data) {
	int n = GPOINTER_TO_INT(g_object_get_data(G_OBJECT(button), "wavelet-layer"));
	set_layer_denoise_sensitive(n,
			global_denoise_enabled() && siril_toggle_get_active(GTK_WIDGET(button)));
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

/* Denoise reset button (bottom row): restore this layer's denoise strength to
 * 1. The denoise scale shares its adjustment with the spin, so setting the spin
 * moves both and fires on_denoise_w_changed (which refreshes the preview). */
void on_reset_denoise_w_clicked(GtkButton *button, gpointer user_data) {
	int layer = GPOINTER_TO_INT(g_object_get_data(G_OBJECT(button), "wavelet-layer"));
	gtk_spin_button_set_value(wavelets_denoise_w[layer], 1.0);
}

void on_denoise_w_changed(GtkSpinButton *button, gpointer user_data) {
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

void on_denoise_method_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

void on_denoise_k_changed(GtkSpinButton *button, gpointer user_data) {
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

void on_denoise_soft_toggled(GtkCheckButton *button, gpointer user_data) {
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

void on_denoise_perband_toggled(GtkCheckButton *button, gpointer user_data) {
	if (block_preview_toggle)
		return;
	schedule_preview_update();
}

/* Reveal or hide the per-scale denoise adjustment rows. This is purely a display
 * choice: the per-scale values are left as they are, so no preview refresh is
 * needed. */
void on_denoise_perscale_toggled(GtkCheckButton *button, gpointer user_data) {
	refresh_layer_visibility();
	/* Growing to show the rows happens automatically; when they are re-hidden the
	 * window would otherwise keep its taller size with blank space at the bottom. */
	if (!denoise_perscale_shown())
		request_window_natural_size(GTK_WIDGET(button), TRUE);
}
