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

#include "algos/background_extraction.h"
#include "algos/demosaicing.h"
#include "algos/statistics.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/image_interactions.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/nde_editors.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_actions.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"

static GtkDropDown *bkg_poly_order_combo = NULL;
static GtkDropDown *bkg_correction_combo = NULL;
static GtkSpinButton *bkg_nb_samples_spin = NULL;
static GtkRange *bkg_tolerance_scale = NULL;
static GtkDropDown *bkg_interp_combo = NULL;
static GtkSpinButton *bkg_smoothing_spin = NULL;
static GtkCheckButton *bkg_dither_btn = NULL;
static GtkCheckButton *bkg_randomize_btn = NULL;
static GtkCheckButton *bkg_grad_descent_btn = NULL;
static GtkWidget *bkg_ok_button = NULL;
static GtkWidget *bkg_compute_bkg_button = NULL;
static GtkDropDown *bkg_view_combo = NULL;
static GtkWidget *bkg_view_box = NULL;
static GtkLabel *bkg_label_samples = NULL;
static GtkCheckButton *bkg_keep_samples_btn = NULL;
static GtkCheckButton *bkg_seq_btn = NULL;
static GtkEntry *bkg_seq_entry = NULL;
static GtkNotebook *bkg_notebook = NULL;

/* method selection + automatic (sample-free) model widgets */
static GtkDropDown *bkg_method_combo = NULL;
static GtkWidget *bkg_samples_expander = NULL;
static GtkWidget *bkg_auto_expander = NULL;
static GtkSpinButton *ag_scale_spin = NULL;
static GtkSpinButton *ag_smoothness_spin = NULL;
static GtkCheckButton *ag_protect_check = NULL;
static GtkSpinButton *ag_protect_threshold_spin = NULL;
static GtkSpinButton *ag_protect_amount_spin = NULL;
static GtkWidget *ag_protect_threshold_label = NULL;
static GtkWidget *ag_protect_amount_label = NULL;
static GtkCheckButton *ag_simplified_check = NULL;
static GtkSpinButton *ag_degree_spin = NULL;
static GtkWidget *ag_degree_label = NULL;
static GtkDropDown *ag_downsample_combo = NULL;
static GtkWidget *bkg_amend_note = NULL;

/* Amend mode (convergence C5): the dialog edits an existing history record.
 * gfit holds the pre-record state installed by nde_amend_preview_start.  BGE
 * has no live preview in amend mode (its compute/apply split does not fit the
 * backup preview cheaply): the method, the sample-generation and the preview
 * controls are insensitive.  Of a model from samples, only the parameters that do
 * NOT invalidate the recorded sample positions are editable (correction,
 * interpolation method, polynomial degree, RBF smoothing, dither); of the
 * automatic model, which has no samples, all are.  Apply routes the widget state
 * through nde_amend_preview_end; the recorded samples= key is preserved via
 * the deserialize → overwrite → reserialize round trip. */
static gboolean bkg_amend_mode = FALSE;
static guint ag_downsample_shown;	/* in amend mode, before any change */

static void bkg_sync_method(void);

static void background_extraction_init_statics(void) {
	if (bkg_poly_order_combo) return;
	bkg_poly_order_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "box_background_order"));
	bkg_correction_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "box_background_correction"));
	bkg_nb_samples_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_background_nb_samples"));
	bkg_tolerance_scale = GTK_RANGE(gtk_builder_get_object(gui.builder, "scale_background_tolerance"));
	bkg_interp_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "background_extraction_combo"));
	bkg_smoothing_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_background_smoothing"));
	bkg_dither_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bkg_dither_button"));
	bkg_randomize_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bkg_randomize_button"));
	bkg_grad_descent_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bkg_grad_descent_button"));
	bkg_ok_button = GTK_WIDGET(gtk_builder_get_object(gui.builder, "background_ok_button"));
	bkg_compute_bkg_button = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bkg_compute_bkg"));
	bkg_view_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bkg_view_combo"));
	bkg_view_box = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bkg_view_box"));
	bkg_label_samples = GTK_LABEL(gtk_builder_get_object(gui.builder, "background_label_samples"));
	bkg_keep_samples_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "subsky_keep_samples"));
	bkg_seq_btn = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "checkBkgSeq"));
	bkg_seq_entry = GTK_ENTRY(gtk_builder_get_object(gui.builder, "entryBkgSeq"));
	bkg_notebook = GTK_NOTEBOOK(gtk_builder_get_object(gui.builder, "bkg_notebook_inter"));
	bkg_method_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "background_method_combo"));
	bkg_samples_expander = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bkg_samples_expander"));
	bkg_auto_expander = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bkg_auto_expander"));
	ag_scale_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_ag_scale"));
	ag_smoothness_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_ag_smoothness"));
	ag_protect_check = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bkg_ag_protect_check"));
	ag_protect_threshold_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_ag_protect_threshold"));
	ag_protect_amount_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_ag_protect_amount"));
	ag_protect_threshold_label = GTK_WIDGET(gtk_builder_get_object(gui.builder, "label_ag_protect_threshold"));
	ag_protect_amount_label = GTK_WIDGET(gtk_builder_get_object(gui.builder, "label_ag_protect_amount"));
	ag_simplified_check = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bkg_ag_simplified_check"));
	ag_degree_spin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "spin_ag_degree"));
	ag_degree_label = GTK_WIDGET(gtk_builder_get_object(gui.builder, "label_ag_degree"));
	ag_downsample_combo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bkg_ag_downsample_combo"));
	bkg_amend_note = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bkg_amend_note"));
}

static poly_order get_poly_order() {
	return gtk_drop_down_get_selected(bkg_poly_order_combo);
}

static background_correction get_correction_type() {
	return gtk_drop_down_get_selected(bkg_correction_combo);
}

static int get_nb_samples_per_line() {
	return gtk_spin_button_get_value_as_int(bkg_nb_samples_spin);
}

static double get_tolerance_value() {
	return gtk_range_get_value(bkg_tolerance_scale);
}

static background_interpolation get_interpolation_method() {
	return gtk_drop_down_get_selected(bkg_interp_combo);
}

static double get_smoothing_parameter() {
	return gtk_spin_button_get_value(bkg_smoothing_spin);
}

static gboolean is_dither_checked() {
	return siril_toggle_get_active(GTK_WIDGET(bkg_dither_btn));
}

static gboolean is_randomize_checked() {
	return siril_toggle_get_active(GTK_WIDGET(bkg_randomize_btn));
}

static gboolean is_grad_descent_checked() {
	return siril_toggle_get_active(GTK_WIDGET(bkg_grad_descent_btn));
}

static background_method get_background_method() {
	return gtk_drop_down_get_selected(bkg_method_combo);
}

void update_bkg_compute_button_sensitivity(void) {
	background_extraction_init_statics();
	if (!bkg_compute_bkg_button)
		return;
	gboolean can_compute = (get_background_method() == BACKGROUND_METHOD_AUTO)
			|| (com.grad_samples != NULL);
	gtk_widget_set_sensitive(bkg_compute_bkg_button, can_compute);
}

static const int ag_downsample_values[] = {8, 4, 2, 1};

static int get_ag_downsample() {
	guint sel = gtk_drop_down_get_selected(ag_downsample_combo);
	if (sel > 3) sel = 1;
	return ag_downsample_values[sel];
}

static void fill_autograd_from_ui(struct autograd_data *ag) {
	ag->scale = gtk_spin_button_get_value(ag_scale_spin);
	ag->smoothness = gtk_spin_button_get_value(ag_smoothness_spin);
	ag->protect = siril_toggle_get_active(GTK_WIDGET(ag_protect_check));
	ag->protect_threshold = gtk_spin_button_get_value(ag_protect_threshold_spin);
	ag->protect_amount = gtk_spin_button_get_value(ag_protect_amount_spin);
	ag->simplified = siril_toggle_get_active(GTK_WIDGET(ag_simplified_check));
	ag->degree = gtk_spin_button_get_value_as_int(ag_degree_spin);
	ag->downsample = get_ag_downsample();
}

/* management of the graphical state and backup image.
 * The original image is held by the shared preview backup (copy_gfit_to_backup);
 * bkg_processed keeps a copy of the last corrected result so the "View" selector
 * can switch between processed / background model / original at will. */
static fits bkg_processed = { 0 };
static background_correction bkg_view_correction = BACKGROUND_CORRECTION_SUBTRACT;
static gboolean background_computed = FALSE;
/* TRUE while the background is computed or the samples are generated, until the
 * completion idle ran */
static gboolean bkg_job_running = FALSE;
/* TRUE when the image was changed after the last Compute was started */
static gboolean bkg_is_outdated = FALSE;
/* Size of the image that the samples are placed on */
static guint bkg_rx = 0, bkg_ry = 0;
/* Parameters of the last Compute, as recorded in the history by Apply: the
 * widgets and samples may have been changed in between. */
static gchar *bkg_computed_params = NULL;

static void background_startup() {
	copy_gfit_to_backup();
	bkg_is_outdated = FALSE;
	bkg_rx = gfit->rx;
	bkg_ry = gfit->ry;
}

static void bkg_drop_result(void) {
	background_computed = FALSE;
	clearfits(&bkg_processed);
	if (bkg_view_box)
		gtk_widget_set_sensitive(bkg_view_box, FALSE);
	if (bkg_view_combo)
		gtk_drop_down_set_selected(bkg_view_combo, 0);
}

/* Called when gfit has become another layer or was changed: the background that
 * was computed is that of the image it was before. */
void background_image_changed(void) {
	if (!bkg_ok_button || bkg_amend_mode
			|| !gtk_widget_get_visible(lookup_widget("background_extraction_dialog")))
		return;
	if (gfit->rx != bkg_rx || gfit->ry != bkg_ry) {
		sample_mutex_lock();
		free_background_sample_list(com.grad_samples);
		com.grad_samples = NULL;
		sample_mutex_unlock();
		bkg_rx = gfit->rx;
		bkg_ry = gfit->ry;
		update_bkg_compute_button_sensitivity();
		redraw(REDRAW_OVERLAY);
	}
	if (background_computed || bkg_job_running) {
		bkg_is_outdated = TRUE;
		siril_log_message(_("The image or the active layer changed: the computed background no longer "
				"matches the image, please compute it again.\n"));
	}
	if (background_computed)
		bkg_drop_result();
}

/* The idle of the job works on the image, the samples and the dialog */
static void bkg_cancel_job(void) {
	if (bkg_job_running)
		processing_request_cancel();
	while (bkg_job_running) {
		if (!g_main_context_iteration(NULL, FALSE))
			g_usleep(1000);
	}
}

/* Back to the original image before a new computation.  FALSE if it can't start. */
static gboolean bkg_prepare_compute(void) {
	if (processing_is_job_active() || bkg_job_running) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return FALSE;
	}
	siril_preview_settle();
	background_computed = FALSE;
	bkg_is_outdated = FALSE;
	gtk_widget_set_sensitive(bkg_ok_button, siril_toggle_get_active(GTK_WIDGET(bkg_seq_btn)));
	if (bkg_view_box)
		gtk_widget_set_sensitive(bkg_view_box, FALSE);
	copy_backup_to_gfit();
	return TRUE;
}

/* The computation failed or could not start */
static void bkg_compute_failed(void) {
	notify_gfit_data_modified();
	gfit_modified_update_gui();
	set_cursor_waiting(FALSE);
}

/* Called on the GTK thread once a background has been computed and applied to
 * gfit. Stashes the result and arms the view selector (reset to "Processed"). */
static void bkg_on_computed(void) {
	/* an operation that began since then has put the original image back */
	const gboolean locked = siril_preview_write_begin();
	const gboolean shown = locked && (!is_preview_active() || siril_preview_is_shown());
	clearfits(&bkg_processed);
	background_computed = shown && !copyfits(gfit, &bkg_processed, CP_ALLOC | CP_COPYA | CP_FORMAT, -1);
	if (locked)
		siril_preview_write_end(FALSE);
	if (!background_computed) {
		if (!shown)
			siril_log_warning(_("Another operation used the image just when the background was computed, "
					"please compute it again.\n"));
		bkg_compute_failed();
		return;
	}
	bkg_view_correction = get_correction_type();
	gfit_modified_update_gui();
	gtk_widget_set_sensitive(bkg_ok_button, TRUE);
	if (bkg_view_box)
		gtk_widget_set_sensitive(bkg_view_box, TRUE);
	if (bkg_view_combo)
		gtk_drop_down_set_selected(bkg_view_combo, 0);   /* show the processed result */
}

gboolean end_background(gpointer p) {
	struct background_data *args = (struct background_data *)p;
	stop_processing_thread();
	if (args) {
		bkg_on_computed();
		free(args);
	}
	set_cursor_waiting(FALSE);
	return FALSE;
}

/* Idle function for generic_image_worker path of on_bkg_compute_bkg_clicked */
static gboolean background_idle(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	stop_processing_thread();
	bkg_job_running = FALSE;
	/* another layer, or put back by an operation, before this ran */
	siril_preview_settle();
	if (args->retval || bkg_is_outdated || args->fit != gfit) {
		bkg_compute_failed();
	} else {
		g_free(bkg_computed_params);
		bkg_computed_params = op_desc_remove_gradient.serialize(args->user);
		bkg_on_computed();
	}
	free_generic_img_args(args);
	set_cursor_waiting(FALSE);
	return FALSE;
}

/************* CALLBACKS *************/

/* Data for the sample generation worker thread */
struct bkg_generate_args {
	int nb_of_samples;
	double tolerance;
	gboolean randomize;
	gboolean grad_descent;
	rectangle sel; /* the selected part of the layer at click time */
};

/* Idle: runs on the GTK thread after sample generation completes */
static gboolean bkg_generate_idle(gpointer p) {
	struct bkg_generate_args *args = (struct bkg_generate_args *)p;
	stop_processing_thread();
	bkg_job_running = FALSE;
	if (!args) {
		/* generation failed — log tab was already switched in the worker */
		update_bkg_compute_button_sensitivity();
		redraw(REDRAW_OVERLAY);
		set_cursor_waiting(FALSE);
		return FALSE;
	}
	free(args);
	update_bkg_compute_button_sensitivity();
	redraw(REDRAW_OVERLAY);
	set_cursor_waiting(FALSE);
	return FALSE;
}

/* Worker: runs in the processing thread, reads gfit to compute samples */
static gpointer bkg_generate_worker(gpointer p) {
	struct bkg_generate_args *args = (struct bkg_generate_args *)p;
	const rectangle *sel = (args->sel.w > 0 && args->sel.h > 0) ? &args->sel : NULL;
	int retval = generate_background_samples(args->nb_of_samples, args->tolerance, args->randomize, args->grad_descent, sel);
	if (retval) {
		/* Pass NULL to signal failure; args is freed here */
		free(args);
		siril_add_idle(bkg_generate_idle, NULL);
	} else {
		siril_add_idle(bkg_generate_idle, args);
	}
	return GINT_TO_POINTER(retval);
}

void on_bkg_randomize_button_toggled(GtkCheckButton *button, gpointer user_data) {
	background_extraction_init_statics();
	GtkLabel *label = bkg_label_samples;
	if (siril_toggle_get_active(GTK_WIDGET(button)))
		gtk_label_set_text(label, _("Number of samples"));
	else
		gtk_label_set_text(label, _("Samples per line"));
}

void on_background_generate_clicked(GtkButton *button, gpointer user_data) {
	background_extraction_init_statics();
	GtkCheckButton *keep_all_button = bkg_keep_samples_btn;
	gboolean keep_all = siril_toggle_get_active(GTK_WIDGET(keep_all_button));

	/* on the GTK thread, before the worker starts */
	rectangle area;
	const flis_selection_part part = flis_selection_on_active_layer(&area);
	if (part == SELECTION_OFF_LAYER)
		return;

	struct bkg_generate_args *args = calloc(1, sizeof(struct bkg_generate_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return;
	}
	args->nb_of_samples = get_nb_samples_per_line();
	args->tolerance = keep_all ? -1.0 : get_tolerance_value();
	args->randomize = is_randomize_checked();
	args->grad_descent = is_grad_descent_checked();
	if (part == SELECTION_ON_LAYER)
		args->sel = area;

	set_cursor_waiting(TRUE);
	if (start_in_new_thread(bkg_generate_worker, args)) {
		bkg_job_running = TRUE;
	} else {
		free(args);
		set_cursor_waiting(FALSE);
	}
}

void on_background_clear_all_clicked(GtkButton *button, gpointer user_data) {
	sample_mutex_lock();
	free_background_sample_list(com.grad_samples);
	com.grad_samples = NULL;
	sample_mutex_unlock();

	update_bkg_compute_button_sensitivity();
	redraw(REDRAW_OVERLAY);
	set_cursor_waiting(FALSE);
}

/* Fill @bkg with the parameter set currently shown in the dialog for @method.
 * Shared by the Compute invocations and the NDE provenance capture on Apply so
 * the recorded model matches the applied one without duplicating the
 * widget-reading code.  Leaves runtime-only fields (fit/seq/seqEntry/destroy_fn)
 * untouched. */
static void fill_background_data_from_ui(struct background_data *bkg,
                                         background_method method) {
	bkg->method = method;
	bkg->threads = com.max_thread;
	bkg->from_ui = TRUE;
	bkg->correction = get_correction_type();
	bkg->dither = is_dither_checked();
	if (method == BACKGROUND_METHOD_AUTO) {
		fill_autograd_from_ui(&bkg->autograd);
	} else {
		sensor_pattern pattern = get_cfa_pattern_index_from_string(gfit->keywords.bayer_pattern);
		bkg->interpolation_method = get_interpolation_method();
		bkg->degree = (poly_order)get_poly_order();
		bkg->smoothing = get_smoothing_parameter();
		bkg->nb_of_samples = get_nb_samples_per_line();
		bkg->tolerance = get_tolerance_value();
		bkg->is_cfa = gfit->naxes[2] == 1 && pattern >= BAYER_FILTER_MIN
				&& pattern <= BAYER_FILTER_MAX;
	}
}

/* Grey out everything that would change the recorded sample set (or preview),
 * leaving only the model-fit parameters editable.  Also extends the amend
 * note and hides the Compute/preview affordances. */
static void bkg_amend_lock_controls(void) {
	/* sample-generation + method: recorded samples must survive untouched */
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_method_combo), FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_nb_samples_spin), FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_tolerance_scale), FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_randomize_btn), FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_grad_descent_btn), FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_keep_samples_btn), FALSE);
	gtk_widget_set_sensitive(lookup_widget("background_generate"), FALSE);
	gtk_widget_set_sensitive(lookup_widget("background_clear_all"), FALSE);
	/* no live preview / compute / view switching / sequence in amend mode */
	gtk_widget_set_sensitive(bkg_compute_bkg_button, FALSE);
	gtk_widget_set_visible(bkg_compute_bkg_button, FALSE);
	if (bkg_view_box)
		gtk_widget_set_sensitive(bkg_view_box, FALSE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_seq_btn), FALSE);
	/* Apply is always available (there is a recorded model to re-fit) */
	gtk_widget_set_sensitive(bkg_ok_button, TRUE);
	/* no interactive sample overlay in amend mode */
	mouse_status = MOUSE_ACTION_SELECT_REG_AREA;
	gui.hide_bkg_samples = TRUE;
	redraw(REDRAW_OVERLAY);
}

/* Re-enable everything amend mode locked, so a subsequent NORMAL open of the
 * dialog is not left with greyed-out controls.  Compute sensitivity is left to
 * bkg_sync_method / update_bkg_compute_button_sensitivity. */
static void bkg_amend_unlock_controls(void) {
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_method_combo), TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_nb_samples_spin), TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_tolerance_scale), TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_randomize_btn), TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_grad_descent_btn), TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_keep_samples_btn), TRUE);
	gtk_widget_set_sensitive(lookup_widget("background_generate"), TRUE);
	gtk_widget_set_sensitive(lookup_widget("background_clear_all"), TRUE);
	gtk_widget_set_visible(bkg_compute_bkg_button, TRUE);
	gtk_widget_set_sensitive(GTK_WIDGET(bkg_seq_btn), TRUE);
}

/* Prefill the widgets of the record's method from the record.  Of a model from
 * samples, the sample-generation fields show the record's values but stay
 * insensitive (bkg_amend_lock_controls). */
static void bkg_prefill_from_amend(void) {
	struct background_data *p = op_desc_remove_gradient.deserialize(
			nde_amend_preview_params(), nde_amend_preview_op_version());
	if (!p)
		return;
	gtk_drop_down_set_selected(bkg_method_combo, p->method);
	gtk_drop_down_set_selected(bkg_correction_combo, p->correction);
	siril_toggle_set_active(GTK_WIDGET(bkg_dither_btn), p->dither);
	if (p->method == BACKGROUND_METHOD_AUTO) {
		const struct autograd_data *ag = &p->autograd;
		nde_editor_set_value(ag_scale_spin, ag->scale);
		nde_editor_set_value(ag_smoothness_spin, ag->smoothness);
		siril_toggle_set_active(GTK_WIDGET(ag_protect_check), ag->protect);
		nde_editor_set_value(ag_protect_threshold_spin, ag->protect_threshold);
		nde_editor_set_value(ag_protect_amount_spin, ag->protect_amount);
		siril_toggle_set_active(GTK_WIDGET(ag_simplified_check), ag->simplified);
		nde_editor_set_value(ag_degree_spin, ag->degree);
		for (guint i = 0; i < G_N_ELEMENTS(ag_downsample_values); i++)
			if (ag_downsample_values[i] == ag->downsample)
				gtk_drop_down_set_selected(ag_downsample_combo, i);
		/* the recorded value may be none of these */
		ag_downsample_shown = gtk_drop_down_get_selected(ag_downsample_combo);
	} else {
		gtk_drop_down_set_selected(bkg_interp_combo, p->interpolation_method);
		gtk_notebook_set_current_page(bkg_notebook, p->interpolation_method);
		if (p->degree <= BACKGROUND_POLY_4)	/* else it is not used */
			gtk_drop_down_set_selected(bkg_poly_order_combo, p->degree);
		nde_editor_set_value(bkg_smoothing_spin, p->smoothing);
		/* display-only (insensitive) fields */
		nde_editor_set_value(bkg_nb_samples_spin, p->nb_of_samples);
		nde_editor_set_value(bkg_tolerance_scale, p->tolerance);
	}
	if (p->destroy_fn)
		p->destroy_fn(p);
	else
		free(p);
}

void on_bkg_compute_bkg_clicked(GtkButton *button, gpointer user_data) {
	background_method method = get_background_method();

	if (method == BACKGROUND_METHOD_AUTO) {
		if (!bkg_prepare_compute())
			return;
		set_cursor_waiting(TRUE);

		struct background_data *bkg_args = calloc(1, sizeof(struct background_data));
		bkg_args->destroy_fn = free_background_data;
		fill_background_data_from_ui(bkg_args, BACKGROUND_METHOD_AUTO);
		bkg_args->fit = gfit;

		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		args->fit = gfit;
		args->op = &op_desc_remove_gradient;
		args->mem_ratio = 6.0f;  // override: descriptor default is 0
		args->idle_function = background_idle;
		args->description = _("Automatic gradient removal");  // override: variant label
		args->verbose = TRUE;
		/* Compute only previews the result; the undo state is saved on Apply.
		 * Without this the generic worker would push an undo entry right away,
		 * so a Close after Compute would leave a spurious undo step. */
		args->skip_generic_undo = TRUE;
		args->uncommitted = TRUE;
		args->user = bkg_args;
		if (start_in_new_thread(generic_image_worker, args)) {
			bkg_job_running = TRUE;
		} else {
			free_generic_img_args(args);
			bkg_compute_failed();
		}
		return;
	}

	if (com.grad_samples == NULL) {
		return;
	}
	if (!bkg_prepare_compute())
		return;
	set_cursor_waiting(TRUE);

	struct background_data *bkg_args = calloc(1, sizeof(struct background_data));
	bkg_args->destroy_fn = free_background_data;
	fill_background_data_from_ui(bkg_args, method);
	bkg_args->fit = gfit;

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_remove_gradient;
	args->mem_ratio = 2.0f;  // override: descriptor default is 0
	args->idle_function = background_idle;
	args->verbose = TRUE;
	/* Compute only previews the result; the undo state is saved on Apply. */
	args->skip_generic_undo = TRUE;
	args->uncommitted = TRUE;
	args->user = bkg_args;
	if (start_in_new_thread(generic_image_worker, args)) {
		bkg_job_running = TRUE;
	} else {
		free_generic_img_args(args);
		bkg_compute_failed();
	}
}

void on_background_ok_button_clicked(GtkButton *button, gpointer user_data) {
	background_extraction_init_statics();

	if (bkg_amend_mode) {
		/* Deserialize → overwrite the widget-backed fields → reserialize, so
		 * non-widget recorded state survives.  Critically the recorded
		 * samples= key (which the deserializer discards) is re-emitted by
		 * setting effective_samples from the record blob: the serializer
		 * prefers it over com.grad_samples. */
		struct background_data *applied = op_desc_remove_gradient.deserialize(
				nde_amend_preview_params(), nde_amend_preview_op_version());
		if (!applied) {
			/* corrupt record: cannot round-trip — leave amend mode untouched */
			nde_amend_preview_end(FALSE, NULL);
			bkg_amend_mode = FALSE;
			siril_close_dialog("background_extraction_dialog");
			return;
		}
		/* overwrite only the exposed, sample-preserving fields */
		if (applied->method == BACKGROUND_METHOD_AUTO) {
			const int downsample = applied->autograd.downsample;
			fill_autograd_from_ui(&applied->autograd);
			if (gtk_drop_down_get_selected(ag_downsample_combo) == ag_downsample_shown)
				applied->autograd.downsample = downsample;
		} else {
			applied->interpolation_method = get_interpolation_method();
			/* a step made by a command has no valid degree if it does not need it */
			if (applied->interpolation_method == BACKGROUND_INTER_POLY)
				applied->degree = get_poly_order();
			applied->smoothing = get_smoothing_parameter();
		}
		applied->correction = get_correction_type();
		applied->dither = is_dither_checked();
		/* preserve the recorded sample positions across the round trip */
		GHashTable *kv = nde_kv_parse(nde_amend_preview_params());
		const char *samples = kv ? nde_kv_get_str(kv, "samples") : NULL;
		gchar *samples_copy = samples ? g_strdup(samples) : NULL;
		applied->effective_samples = samples_copy;
		gchar *blob = op_desc_remove_gradient.serialize(applied);
		applied->effective_samples = NULL;   /* free our copy ourselves */
		g_free(samples_copy);
		if (kv)
			g_hash_table_unref(kv);
		if (applied->destroy_fn)
			applied->destroy_fn(applied);
		else
			free(applied);
		nde_amend_preview_end(TRUE, blob);
		g_free(blob);
		bkg_amend_mode = FALSE;
		siril_close_dialog("background_extraction_dialog");
		return;
	}

	if (processing_is_job_active()) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return;
	}

	siril_preview_settle();

	GtkCheckButton *seq_button = bkg_seq_btn;
	if (siril_toggle_get_active(GTK_WIDGET(seq_button)) && sequence_is_loaded()
			&& get_background_method() == BACKGROUND_METHOD_AUTO) {
		struct background_data *args = calloc(1, sizeof(struct background_data));
		args->method = BACKGROUND_METHOD_AUTO;
		args->correction = get_correction_type();
		args->dither = is_dither_checked();
		args->threads = com.max_thread;
		fill_autograd_from_ui(&args->autograd);
		set_cursor_waiting(TRUE);
		args->seqEntry = strdup(gtk_editable_get_text(GTK_EDITABLE(bkg_seq_entry)));
		if (args->seqEntry && args->seqEntry[0] == '\0') {
			free(args->seqEntry);
			args->seqEntry = strdup("bkg_");
		}
		args->seq = &com.seq;
		siril_toggle_set_active(GTK_WIDGET(seq_button), FALSE);
		apply_background_extraction_to_sequence(args);
	} else if (siril_toggle_get_active(GTK_WIDGET(seq_button)) && sequence_is_loaded()) {
		struct background_data *args = calloc(1, sizeof(struct background_data));
		args->nb_of_samples = get_nb_samples_per_line();
		args->tolerance = get_tolerance_value();
		args->correction = get_correction_type();
		args->degree = get_poly_order();
		args->smoothing = get_smoothing_parameter();
		args->dither = is_dither_checked();
		args->interpolation_method = get_interpolation_method();

		if (args->interpolation_method == BACKGROUND_INTER_POLY && args->degree > BACKGROUND_POLY_1) {
			int confirm = siril_confirm_dialog(_("Polynomial order seems too high."),
					_("You are about to process a sequence of preprocessed files with "
						"a polynomial degree greater than 1. This is unlikely because such "
						"gradients are often linear and a correction with a polynomial "
						"function of degree 1 is probably enough."), _("Extract Background"));
			if (!confirm) {
				free(args);
				set_cursor_waiting(FALSE);
				return;
			}
		} else if (args->interpolation_method != BACKGROUND_INTER_POLY) {
			int confirm = siril_confirm_dialog(_("Using wrong interpolation method"),
					_("You are about to process a sequence of preprocessed files with an RBF algorithm. "
						"This algorithm may not be very well suited for automated processing "
						"and we advise you to use the polynomial algorithm with a "
						"degree order of 1."), _("Extract Background"));
			if (!confirm) {
				free(args);
				set_cursor_waiting(FALSE);
				return;
			}
		}

		set_cursor_waiting(TRUE);

		args->seqEntry = strdup(gtk_editable_get_text(GTK_EDITABLE(bkg_seq_entry)));
		if (args->seqEntry && args->seqEntry[0] == '\0') {
			free(args->seqEntry);
			args->seqEntry = strdup("bkg_");
		}
		args->seq = &com.seq;
		/* now we uncheck the button */
		siril_toggle_set_active(GTK_WIDGET(seq_button), FALSE);
		apply_background_extraction_to_sequence(args);
	} else {
		if (background_computed) {
			/* the view selector may be showing the background model or the
			 * original, so restore the corrected result into gfit before saving */
			if (!siril_preview_commit_begin())
				return;
			if (!siril_preview_write_begin()) {
				siril_preview_commit_end();
				PRINT_ANOTHER_THREAD_RUNNING;
				return;
			}
			const gboolean show = ((bkg_view_combo && gtk_drop_down_get_selected(bkg_view_combo) != 0)
					|| !siril_preview_is_shown()) && bkg_processed.naxes[0] == gfit->naxes[0];
			if (show)
				copyfits(&bkg_processed, gfit, CP_COPYA, -1);
			siril_preview_write_end(FALSE);
			if (show)
				notify_gfit_data_modified();
			gchar *summary = g_strdup_printf(_("Background extraction (Correction: %s)"),
					bkg_view_correction == BACKGROUND_CORRECTION_DIVIDE ? "Division" : "Subtraction");
			/* NDE provenance capture: the Compute invocations ran the worker
			 * with skip_generic_undo, so nothing was recorded there — this
			 * Apply is the sole commit point.  Record what Compute ran with,
			 * not what the dialog shows now, and capture before the commit
			 * (worker order). */
			struct background_data *applied = op_desc_remove_gradient.deserialize(
					bkg_computed_params, op_desc_remove_gradient.version);
			if (applied) {
				/* the deserializer leaves the sample positions out */
				GHashTable *kv = nde_kv_parse(bkg_computed_params);
				applied->effective_samples = g_strdup(nde_kv_get_str(kv, "samples"));
				g_hash_table_unref(kv);
			}
			/* The preview backup holds the pre-op pixels. */
			fits *base = get_preview_gfit_backup();
			historic *undo = NULL;
			nde_stored stored = { 0 };
			if (undo_prepare_state(base, FLIS_UNDO_LAYER_AUTO, summary, &undo)
					|| !nde_store_baseline(&stored, base, nde_capture_target_item())
					|| (!applied && !nde_store_result(&stored, gfit))) {
				siril_preview_commit_end();
				undo_storage_refused(summary);
				undo_discard(undo);
				nde_stored_withdraw(&stored);
				free_background_data(applied);
				g_free(summary);
				return;
			}
			const nde_capture_req req = {
				.op = &op_desc_remove_gradient, .user = applied, .summary = summary,
				.tier = NDE_DERIVE, .scope = NDE_DERIVE, .target_item = NDE_TARGET_AUTO,
				.post = gfit, .stored = &stored,
			};
			nde_capture(&req);
			nde_stored_done(&stored);
			undo_commit_recorded(undo);
			free_background_data(applied);
			g_free(summary);
			background_computed = FALSE;
			clear_backup();
			siril_preview_commit_end();
			siril_close_dialog("background_extraction_dialog");
		} else if (bkg_is_outdated) {
			siril_log_warning(_("The background was not applied: the image or the active layer changed after it "
					"was computed. Compute the background model again before applying it.\n"));
			control_window_switch_to_tab(OUTPUT_LOGS);
		} else {
			siril_message_dialog(GTK_MESSAGE_WARNING, _("No Background model computed"),
					_("You must first compute the background model."));
		}
	}
}

void apply_background_cancel() {
	bkg_cancel_job();
	if (bkg_amend_mode) {
		/* Leave amend mode: restore the true pixels (nothing committed). */
		nde_amend_preview_end(FALSE, NULL);
		bkg_amend_mode = FALSE;
	}
	siril_close_dialog("background_extraction_dialog");
}

void on_background_close_button_clicked(GtkButton *button, gpointer user_data) {
	apply_background_cancel();
}

gboolean bge_hide_on_delete(GtkWidget *widget) {
	apply_background_cancel();
	return TRUE;
}

void on_background_extraction_dialog_hide(GtkWidget *widget, gpointer user_data) {
	bkg_cancel_job();
	sample_mutex_lock();
	free_background_sample_list(com.grad_samples);
	com.grad_samples = NULL;
	sample_mutex_unlock();
	mouse_status = MOUSE_ACTION_SELECT_REG_AREA;
	gui.hide_bkg_samples = FALSE;
	redraw(REDRAW_OVERLAY);

	if (background_computed) {
		siril_preview_hide();
		background_computed = FALSE;
	} else {
		clear_backup();
	}
	clearfits(&bkg_processed);
	gtk_widget_set_sensitive(bkg_ok_button, FALSE);
	if (bkg_view_box)
		gtk_widget_set_sensitive(bkg_view_box, FALSE);
	if (bkg_view_combo)
		gtk_drop_down_set_selected(bkg_view_combo, 0);
}

void on_background_extraction_dialog_show(GtkWidget *widget, gpointer user_data) {
	background_extraction_init_statics();
	nde_amend_note_update(bkg_amend_note, bkg_amend_mode,
	                      NULL);

	if (bkg_amend_mode) {
		/* Form-only: no sample overlay, no live preview.  gfit already shows
		 * the pre-record state; leave it on screen while the form is open. */
		mouse_status = MOUSE_ACTION_SELECT_REG_AREA;
		gui.hide_bkg_samples = TRUE;
		set_notify_block(TRUE);
		bkg_prefill_from_amend();
		set_notify_block(FALSE);
		bkg_sync_method();
		bkg_amend_lock_controls();
		return;
	}

	bkg_amend_unlock_controls();   /* undo any leftover amend-mode greying */
	mouse_status = MOUSE_ACTION_DRAW_SAMPLES;
	background_startup();
	bkg_sync_method();   /* show the panel/overlay matching the selected method */
}

void on_background_extraction_combo_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	background_extraction_init_statics();
	gtk_notebook_set_current_page(bkg_notebook, gtk_drop_down_get_selected(combo));
}

/* grey out the automatic-model settings that don't apply with the current checkboxes */
static void ag_sync_sensitivity(void) {
	gboolean protect = siril_toggle_get_active(GTK_WIDGET(ag_protect_check));
	gtk_widget_set_sensitive(GTK_WIDGET(ag_protect_threshold_spin), protect);
	gtk_widget_set_sensitive(GTK_WIDGET(ag_protect_amount_spin), protect);
	gtk_widget_set_sensitive(ag_protect_threshold_label, protect);
	gtk_widget_set_sensitive(ag_protect_amount_label, protect);
	gboolean simpl = siril_toggle_get_active(GTK_WIDGET(ag_simplified_check));
	gtk_widget_set_sensitive(GTK_WIDGET(ag_degree_spin), simpl);
	gtk_widget_set_sensitive(ag_degree_label, simpl);
}

/* show the parameter panel matching the selected method; the automatic model
 * places no samples, so the interactive sample overlay is turned off for it */
static void bkg_sync_method(void) {
	gboolean is_auto = get_background_method() == BACKGROUND_METHOD_AUTO;
	gtk_widget_set_visible(bkg_samples_expander, !is_auto);
	gtk_widget_set_visible(bkg_auto_expander, is_auto);
	if (is_auto)
		ag_sync_sensitivity();
	update_bkg_compute_button_sensitivity();
	mouse_status = is_auto ? MOUSE_ACTION_SELECT_REG_AREA : MOUSE_ACTION_DRAW_SAMPLES;
	gui.hide_bkg_samples = is_auto;
	redraw(REDRAW_OVERLAY);
}

void on_background_method_combo_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	(void)obj; (void)pspec; (void)user_data;
	background_extraction_init_statics();
	bkg_sync_method();
}

void on_bkg_ag_protect_toggled(GtkCheckButton *button, gpointer user_data) {
	(void)button; (void)user_data;
	background_extraction_init_statics();
	ag_sync_sensitivity();
}

void on_bkg_ag_simplified_toggled(GtkCheckButton *button, gpointer user_data) {
	(void)button; (void)user_data;
	background_extraction_init_statics();
	ag_sync_sensitivity();
}

/* View selector: after a background has been computed, the user can display the
 * corrected result, the background model that was removed, or the original.
 * The background model is reconstructed on the fly from the original (kept in
 * the preview backup) and the processed result, so it needs no extra storage
 * from the compute path and works identically for every removal method.
 * Reconstruction is exact up to a cosmetic brightness offset:
 *   subtract: bg = original - processed + level
 *   divide:   bg = original / processed * level
 * with `level` the per-channel mean of the original, so the shown background
 * sits at the image's own brightness. */
static void bkg_build_background_view(void) {
	fits *orig = get_preview_gfit_backup();
	if (!orig || (!orig->fdata && !orig->data))
		return;
	if (gfit->naxes[0] != orig->naxes[0] || gfit->naxes[1] != orig->naxes[1]
			|| gfit->naxes[2] != orig->naxes[2] || gfit->type != orig->type)
		return;
	if (bkg_processed.naxes[0] != orig->naxes[0] || bkg_processed.type != orig->type)
		return;

	const size_t npix = gfit->naxes[0] * gfit->naxes[1];
	const int nchan = gfit->naxes[2];
	const gboolean divide = (bkg_view_correction == BACKGROUND_CORRECTION_DIVIDE);

	for (int c = 0; c < nchan; c++) {
		if (gfit->type == DATA_FLOAT) {
			const float *o = orig->fpdata[c];
			const float *p = bkg_processed.fpdata[c];
			float *out = gfit->fpdata[c];
			double sum = 0.0;
			for (size_t i = 0; i < npix; i++) sum += o[i];
			const float level = (float)(sum / npix);
			for (size_t i = 0; i < npix; i++) {
				float v = divide ? o[i] / (p[i] > 1e-6f ? p[i] : 1e-6f) * level
								 : o[i] - p[i] + level;
				out[i] = v < 0.f ? 0.f : (v > 1.f ? 1.f : v);
			}
		} else {
			const WORD *o = orig->pdata[c];
			const WORD *p = bkg_processed.pdata[c];
			WORD *out = gfit->pdata[c];
			double sum = 0.0;
			for (size_t i = 0; i < npix; i++) sum += o[i];
			const double level = sum / npix;
			for (size_t i = 0; i < npix; i++) {
				double v = divide ? (double)o[i] / (p[i] > 0 ? p[i] : 1) * level
								  : (double)o[i] - p[i] + level;
				out[i] = v < 0.0 ? 0 : (v > USHRT_MAX ? USHRT_MAX : (WORD)(v + 0.5));
			}
		}
	}
	invalidate_stats_from_fit(gfit);
}

void on_bkg_view_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	(void)obj; (void)pspec; (void)user_data;
	background_extraction_init_statics();
	siril_preview_settle();
	if (!background_computed)
		return;
	switch (gtk_drop_down_get_selected(bkg_view_combo)) {
		case 0:  /* processed result */
		case 1:  /* background model (reconstructed) */
			if (!siril_preview_write_begin())
				return;
			if (gtk_drop_down_get_selected(bkg_view_combo) == 0)
				copyfits(&bkg_processed, gfit, CP_COPYA, -1);
			else
				bkg_build_background_view();
			siril_preview_write_end(FALSE);
			break;
		default: /* original image */
			copy_backup_to_gfit();
			break;
	}
	notify_gfit_data_modified();
	gfit_modified_update_gui();
}

void background_show_again(void) {
	if (background_computed)
		on_bkg_view_changed(NULL, NULL, NULL);
}

void on_checkBkgSeq_toggled(GtkCheckButton *button, gpointer user_data) {
	background_extraction_init_statics();
	GtkWidget *ok = bkg_ok_button;
	if (siril_toggle_get_active(GTK_WIDGET(button))) {
		gtk_widget_set_sensitive(ok, TRUE);
	} else {
		gboolean have_model = get_background_method() == BACKGROUND_METHOD_AUTO
				? background_computed : ((com.grad_samples != NULL) && background_computed);
		gtk_widget_set_sensitive(ok, have_model);
	}
}

/* ---- amend-mode entry (nde_editors registry) --------------------------- */

static void bge_amend_ready(gboolean ok, gpointer user) {
	(void)user;
	if (!ok)
		return;   /* the core logged the reason; nothing was changed */
	bkg_amend_mode = TRUE;
	siril_open_dialog("background_extraction_dialog");
}

gboolean bge_open_amend(gint64 record_id) {
	/* The dialog opens from the ready callback, once the pre-record state
	 * has been synthesized and installed. */
	nde_amend_preview_start(record_id, bge_amend_ready, NULL);
	return TRUE;
}
