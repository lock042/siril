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

#include <locale.h>
#include <math.h>

#include "algos/PSF.h"
#include "core/op_descriptors.h"
#include "core/OS_utils.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_date.h"
#include "core/siril_log.h"
#include "filters/deconvolution/deconvolution.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/file_browser.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/newdeconv.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "io/sequence.h"
#include "io/single_image.h"

extern gboolean aperture_warning_given;
extern gboolean bad_load;
extern orientation_t imageorientation;
extern gboolean next_psf_is_previous;
static gboolean first_time = TRUE;
static cairo_surface_t *surface = NULL;
extern int sequence_is_running;

// Static widget pointers
static GtkButton *bdeconv_close = NULL, *bdeconv_roi_preview = NULL, *bdeconv_apply = NULL, *bdeconv_estimate = NULL, *bdeconv_savekernel = NULL, *bdeconv_advice_button = NULL;
static GtkDropDown *bdeconv_blindtype = NULL, *bdeconv_profile = NULL, *bdeconv_nonblindtype = NULL, *bdeconv_rl_regularization = NULL, *bdeconv_rl_method = NULL;
static GtkWindow *bdeconv_dialog = NULL;
static GtkDrawingArea *bdeconv_drawingarea = NULL;
static void on_PSFkernel_draw_cb(GtkDrawingArea *area, cairo_t *cr,
                                 int width, int height, gpointer data);
static void on_bdeconv_kernel_picked(GtkWidget *button, const gchar *path, gpointer user_data);
static GtkEntry *bdeconv_seq_prefix = NULL;
static GtkExpander *bdeconv_expander = NULL;
static GtkWidget *bdeconv_filechooser = NULL;
void on_bdeconv_estimate_clicked(GtkButton *button, gpointer user_data);
static GtkFrame *bdeconv_psfcontrols = NULL, *bdeconv_blindcontrols = NULL, *bdeconv_l0controls = NULL, *bdeconv_gfcontrols = NULL, *bdeconv_starpsf_details = NULL;
static GtkGrid *bdeconv_manual_stars = NULL, *bdeconv_manual_airy = NULL;
static GtkLabel *bdeconv_starprofile_text = NULL, *bdeconv_starfwhm_text = NULL, *bdeconv_starratio_text = NULL, *bdeconv_starangle_text = NULL, *bdeconv_starbeta_text = NULL, *bdeconv_iterlabel = NULL, *regul_label = NULL, *bdeconv_steplabel = NULL, *bdeconv_noiselabel = NULL, *algo_method_label = NULL;
static GtkCheckButton *bdeconv_psfblind = NULL, *bdeconv_psfstars = NULL, *bdeconv_psfmanual = NULL, *bdeconv_psfprevious = NULL, *bdeconv_psfselection = NULL;
static GtkSpinButton *bdeconv_ks = NULL, *bdeconv_psfratio = NULL, *bdeconv_psfwhm = NULL, *bdeconv_psfangle = NULL, *bdeconv_psfbeta = NULL, *airy_pixelsize = NULL, *airy_wl = NULL, *airy_fl = NULL, *airy_diameter = NULL, *airy_obstruction = NULL, *bdeconv_gflambda = NULL, *bdeconv_gamma = NULL, *bdeconv_iters = NULL, *bdeconv_lambdaratio = NULL, *bdeconv_lambdamin = NULL, *bdeconv_scalefactor = NULL, *bdeconv_upsampleblur = NULL, *bdeconv_downsampleblur = NULL, *bdeconv_kthresh = NULL, *bdeconv_kl1 = NULL, *bdeconv_ncomp = NULL, *bdeconv_ntries = NULL, *bdeconv_nouter = NULL, *bdeconv_ninner = NULL, *bdeconv_finaliters = NULL, *bdeconv_alpha = NULL, *bdeconv_stopcriterion = NULL, *bdeconv_stepsize = NULL, *bdeconv_noisethreshold = NULL;
static GtkCheckButton *bdeconv_multiscale = NULL, *bdeconv_betterkernel = NULL, *bdeconv_symkern = NULL, *bdeconv_stopping_toggle = NULL, *bdeconv_auto_alpha = NULL, *bdeconv_protect_stars = NULL, *bdeconv_seqapply = NULL, *bdeconv_independent = NULL;
static GtkWidget *bdeconv_control_window = NULL;

void bdeconv_dialog_init_statics() {
	if (bdeconv_close == NULL) {
		// GtkButton
		bdeconv_close = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_close"));
		bdeconv_roi_preview = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_roi_preview"));
		bdeconv_apply = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_apply"));
		bdeconv_estimate = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_estimate"));
		bdeconv_savekernel = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_savekernel"));
		bdeconv_advice_button = GTK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_advice_button"));
		// GtkDropDown
		bdeconv_blindtype = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bdeconv_blindtype"));
		bdeconv_profile = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bdeconv_profile"));
		bdeconv_nonblindtype = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bdeconv_nonblindtype"));
		bdeconv_rl_regularization = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bdeconv_rl_regularization"));
		bdeconv_rl_method = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "bdeconv_rl_method"));
		// GtkWindow (was GtkDialog before the deprecation pass)
		bdeconv_dialog = GTK_WINDOW(gtk_builder_get_object(gui.builder, "bdeconv_dialog"));
		// GtkDrawingArea
		bdeconv_drawingarea = GTK_DRAWING_AREA(gtk_builder_get_object(gui.builder, "bdeconv_drawingarea"));
		/* GTK4: GtkDrawingArea no longer has a "draw" signal — wire the
		 * draw function explicitly.  Phase 18 stripped the .ui binding. */
		if (bdeconv_drawingarea) {
			gtk_drawing_area_set_draw_func(bdeconv_drawingarea,
			                               on_PSFkernel_draw_cb, NULL, NULL);
		}
		// GtkEntry
		bdeconv_seq_prefix = GTK_ENTRY(gtk_builder_get_object(gui.builder, "bdeconv_seq_prefix"));
		// GtkExpander
		bdeconv_expander = GTK_EXPANDER(gtk_builder_get_object(gui.builder, "bdeconv_expander"));
		// Picker button for an external PSF/kernel image.
		bdeconv_filechooser = GTK_WIDGET(gtk_builder_get_object(gui.builder, "bdeconv_filechooser"));
		siril_image_button_init(bdeconv_filechooser,
			_("Select PSF kernel image"), _("FITS files"),
			"*.fit;*.FIT;*.fits;*.FITS;*.fts;*.FTS;*.fit.fz;*.FIT.fz;*.fits.fz;*.FITS.fz",
			on_bdeconv_kernel_picked, NULL);
		// GtkFrame
		bdeconv_psfcontrols = GTK_FRAME(gtk_builder_get_object(gui.builder, "bdeconv_psfcontrols"));
		bdeconv_blindcontrols = GTK_FRAME(gtk_builder_get_object(gui.builder, "bdeconv_blindcontrols"));
		bdeconv_l0controls = GTK_FRAME(gtk_builder_get_object(gui.builder, "bdeconv_l0controls"));
		bdeconv_gfcontrols = GTK_FRAME(gtk_builder_get_object(gui.builder, "bdeconv_gfcontrols"));
		bdeconv_starpsf_details = GTK_FRAME(gtk_builder_get_object(gui.builder, "bdeconv_starpsf_details"));
		// GtkGrid
		bdeconv_manual_stars = GTK_GRID(gtk_builder_get_object(gui.builder, "bdeconv_manual_stars"));
		bdeconv_manual_airy = GTK_GRID(gtk_builder_get_object(gui.builder, "bdeconv_manual_airy"));
		// GtkLabel
		bdeconv_starprofile_text = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_starprofile_text"));
		bdeconv_starfwhm_text = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_starfwhm_text"));
		bdeconv_starratio_text = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_starratio_text"));
		bdeconv_starangle_text = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_starangle_text"));
		bdeconv_starbeta_text = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_starbeta_text"));
		bdeconv_iterlabel = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_iterlabel"));
		regul_label = GTK_LABEL(gtk_builder_get_object(gui.builder, "regul_label"));
		bdeconv_steplabel = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_steplabel"));
		bdeconv_noiselabel = GTK_LABEL(gtk_builder_get_object(gui.builder, "bdeconv_noiselabel"));
		algo_method_label = GTK_LABEL(gtk_builder_get_object(gui.builder, "algo_method_label"));
		// GtkRadioButton (treat these as toggle buttons)
		bdeconv_psfblind = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfblind"));
		bdeconv_psfstars = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfstars"));
		bdeconv_psfmanual = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfmanual"));
		bdeconv_psfprevious = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfprevious"));
		bdeconv_psfselection = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfselection"));
		// GtkSpinButton
		bdeconv_ks = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_ks"));
		bdeconv_psfratio = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfratio"));
		bdeconv_psfwhm = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfwhm"));
		bdeconv_psfangle = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfangle"));
		bdeconv_psfbeta = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_psfbeta"));
		airy_pixelsize = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "airy_pixelsize"));
		airy_wl = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "airy_wl"));
		airy_fl = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "airy_fl"));
		airy_diameter = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "airy_diameter"));
		airy_obstruction = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "airy_obstruction"));
		bdeconv_gflambda = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_gflambda"));
		bdeconv_gamma = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_gamma"));
		bdeconv_iters = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_iters"));
		bdeconv_lambdaratio = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_lambdaratio"));
		bdeconv_lambdamin = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_lambdamin"));
		bdeconv_scalefactor = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_scalefactor"));
		bdeconv_upsampleblur = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_upsampleblur"));
		bdeconv_downsampleblur = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_downsampleblur"));
		bdeconv_kthresh = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_kthresh"));
		bdeconv_kl1 = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_kl1"));
		bdeconv_ncomp = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_ncomp"));
		bdeconv_ntries = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_ntries"));
		bdeconv_nouter = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_nouter"));
		bdeconv_ninner = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_ninner"));
		bdeconv_finaliters = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_finaliters"));
		bdeconv_alpha = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_alpha"));
		bdeconv_stopcriterion = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_stopcriterion"));
		bdeconv_stepsize = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_stepsize"));
		bdeconv_noisethreshold = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_noisethreshold"));
		// GtkToggleButton
		bdeconv_multiscale = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_multiscale"));
		bdeconv_betterkernel = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_betterkernel"));
		bdeconv_symkern = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_symkern"));
		bdeconv_stopping_toggle = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_stopping_toggle"));
		bdeconv_auto_alpha = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_auto_alpha"));
		bdeconv_protect_stars = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_protect_stars"));
		bdeconv_independent = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_independent"));
		bdeconv_seqapply = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "bdeconv_seqapply"));
		bdeconv_control_window = GTK_WIDGET(gtk_builder_get_object(gui.builder, "control_window"));
	}
}

//set below flag to zero to avoid kernel printout to stdout
#define DEBUG_PSF 0

estk_data *bdeconv_fill_estk_from_gui() {
	estk_data *args = alloc_estk_data();
	if (!args) return NULL;

	// Image and Basic Parameters
	if (!com.headless && gui.roi.active) {
		args->fit = &gui.roi.fit;
	} else {
		args->fit = gfit;
	}

	args->ks = gtk_spin_button_get_value_as_int(bdeconv_ks);
	args->gamma = gtk_spin_button_get_value(bdeconv_gamma);
	args->iterations = gtk_spin_button_get_value(bdeconv_iters);
	args->lambda_ratio = gtk_spin_button_get_value(bdeconv_lambdaratio);
	args->lambda_min = gtk_spin_button_get_value(bdeconv_lambdamin);
	args->scalefactor = gtk_spin_button_get_value(bdeconv_scalefactor);
	args->upscaleblur = gtk_spin_button_get_value(bdeconv_upsampleblur);
	args->downscaleblur = gtk_spin_button_get_value(bdeconv_downsampleblur);
	args->kernel_threshold_max = gtk_spin_button_get_value(bdeconv_kthresh);
	args->k_l1 = gtk_spin_button_get_value(bdeconv_kl1);

	// Spectral Irregularity Parameters
	args->ninner = gtk_spin_button_get_value_as_int(bdeconv_ninner);
	args->ntries = gtk_spin_button_get_value_as_int(bdeconv_ntries);
	args->nouter = gtk_spin_button_get_value_as_int(bdeconv_nouter);
	args->compensationfactor = gtk_spin_button_get_value(bdeconv_ncomp);
	args->intermediatedeconvolutionweight = gtk_spin_button_get_value(bdeconv_gflambda);
	args->finaldeconvolutionweight = args->intermediatedeconvolutionweight;
	// Recalculate lambda from weight for consistency
	args->lambda = 1.f / args->intermediatedeconvolutionweight;

	// PSF Profile Parameters
	args->profile = gtk_drop_down_get_selected(bdeconv_profile);
	args->psf_fwhm = gtk_spin_button_get_value(bdeconv_psfwhm);
	args->psf_ratio = gtk_spin_button_get_value(bdeconv_psfratio);
	args->psf_beta = gtk_spin_button_get_value(bdeconv_psfbeta);
	args->psf_angle = gtk_spin_button_get_value(bdeconv_psfangle);

	// Airy Parameters
	args->airy_diameter = gtk_spin_button_get_value(airy_diameter);
	args->airy_fl = gtk_spin_button_get_value(airy_fl);
	args->airy_wl = gtk_spin_button_get_value(airy_wl);
	args->airy_pixelsize = gtk_spin_button_get_value(airy_pixelsize);
	args->airy_obstruction = gtk_spin_button_get_value(airy_obstruction) / 100.f;

	// Flags
	args->better_kernel = siril_toggle_get_active(GTK_WIDGET(bdeconv_betterkernel));
	args->multiscale = siril_toggle_get_active(GTK_WIDGET(bdeconv_multiscale));
	args->symkern = siril_toggle_get_active(GTK_WIDGET(bdeconv_symkern));
	args->independent_channels = siril_toggle_get_active(GTK_WIDGET(bdeconv_independent));
	args->recalc_ks = TRUE; // the size in the dialog is the minimum for a PSF from stars

	// Deconvolution Stage Parameters
	args->nonblindtype = gtk_drop_down_get_selected(bdeconv_nonblindtype);
	args->finaliters = gtk_spin_button_get_value_as_int(bdeconv_finaliters);
	args->alpha = 1.f / gtk_spin_button_get_value(bdeconv_alpha);
	args->auto_alpha = siril_toggle_get_active(GTK_WIDGET(bdeconv_auto_alpha));
	args->stopcriterion = gtk_spin_button_get_value(bdeconv_stopcriterion);
	args->stopcriterion_active = siril_toggle_get_active(GTK_WIDGET(bdeconv_stopping_toggle)) ? 1 : 0;
	args->rl_method = gtk_drop_down_get_selected(bdeconv_rl_method);
	args->stepsize = gtk_spin_button_get_value(bdeconv_stepsize);
	args->regtype = gtk_drop_down_get_selected(bdeconv_rl_regularization);
	args->protect_stars = siril_toggle_get_active(GTK_WIDGET(bdeconv_protect_stars));
	args->noise_threshold = gtk_spin_button_get_value(bdeconv_noisethreshold);

	// PSF Type Logic
	args->blindtype = gtk_drop_down_get_selected(bdeconv_blindtype);
	if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfblind))) args->psftype = PSF_BLIND;
	else if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfstars))) args->psftype = PSF_STARS;
	else if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfmanual))) args->psftype = PSF_MANUAL;
	else if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfprevious))) args->psftype = PSF_PREVIOUS;
	else if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfselection))) args->psftype = PSF_SELECTION;

	return args;
}

gboolean reset_conv_controls(gpointer user_data) {
	estk_data *args_ptr = (estk_data *)user_data;
	if (!args_ptr) return FALSE;

	gtk_drop_down_set_selected(bdeconv_profile, args_ptr->profile);
	gtk_drop_down_set_selected(bdeconv_blindtype, args_ptr->blindtype);
	gtk_drop_down_set_selected(bdeconv_nonblindtype, args_ptr->nonblindtype);
	gtk_drop_down_set_selected(bdeconv_rl_regularization, args_ptr->regtype);
	gtk_drop_down_set_selected(bdeconv_rl_method, args_ptr->rl_method);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_multiscale), args_ptr->multiscale);
	siril_toggle_set_active(GTK_WIDGET(args_ptr->psftype == PSF_STARS ? bdeconv_psfstars : bdeconv_psfblind), TRUE);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_independent), args_ptr->independent_channels);
	gtk_spin_button_set_value(bdeconv_gflambda, args_ptr->intermediatedeconvolutionweight);
	gtk_spin_button_set_value(bdeconv_lambdaratio, args_ptr->lambda_ratio);
	gtk_spin_button_set_value(bdeconv_lambdamin, args_ptr->lambda_min);
	gtk_spin_button_set_value(bdeconv_gamma, args_ptr->gamma);
	gtk_spin_button_set_value(bdeconv_iters, args_ptr->iterations);
	gtk_spin_button_set_value(bdeconv_scalefactor, args_ptr->scalefactor);
	gtk_spin_button_set_value(bdeconv_kthresh, args_ptr->kernel_threshold_max);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_betterkernel), args_ptr->better_kernel);
	gtk_spin_button_set_value(bdeconv_upsampleblur, args_ptr->upscaleblur);
	gtk_spin_button_set_value(bdeconv_downsampleblur, args_ptr->downscaleblur);
	gtk_spin_button_set_value(bdeconv_kl1, args_ptr->k_l1);
	gtk_spin_button_set_value(bdeconv_alpha, 1.f / args_ptr->alpha);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_auto_alpha), args_ptr->auto_alpha);
	gtk_spin_button_set_value(bdeconv_psfwhm, args_ptr->psf_fwhm);
	gtk_spin_button_set_value(bdeconv_psfbeta, args_ptr->psf_beta);
	gtk_spin_button_set_value(bdeconv_psfratio, args_ptr->psf_ratio);
	gtk_spin_button_set_value(airy_diameter, args_ptr->airy_diameter);
	gtk_spin_button_set_value(airy_fl, args_ptr->airy_fl);
	gtk_spin_button_set_value(airy_wl, args_ptr->airy_wl);
	gtk_spin_button_set_value(airy_pixelsize, args_ptr->airy_pixelsize);
	gtk_spin_button_set_value(airy_obstruction, args_ptr->airy_obstruction);
	gtk_spin_button_set_value(bdeconv_ninner, args_ptr->ninner);
	gtk_spin_button_set_value(bdeconv_ntries, args_ptr->ntries);
	gtk_spin_button_set_value(bdeconv_nouter, args_ptr->nouter);
	gtk_spin_button_set_value(bdeconv_finaliters, args_ptr->finaliters);
	gtk_spin_button_set_value(bdeconv_stopcriterion, args_ptr->stopcriterion);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_stopping_toggle), args_ptr->stopcriterion_active);
	gtk_spin_button_set_value(bdeconv_stepsize, args_ptr->stepsize);
	siril_toggle_set_active(GTK_WIDGET(bdeconv_protect_stars), args_ptr->protect_stars);
	gtk_spin_button_set_value(bdeconv_noisethreshold, args_ptr->noise_threshold);
	gtk_spin_button_set_value(bdeconv_ncomp, args_ptr->compensationfactor);

	return FALSE;
}

void reset_conv_controls_and_args() {
	estk_data *tmp_args = alloc_estk_data();
	if (!tmp_args) return;

	if (!processing_is_job_active())
		reset_conv_args(tmp_args);
	gui_function(reset_conv_controls, tmp_args);

	tmp_args->destroy_fn(tmp_args);
}

void on_bdeconv_psfblind_toggled(GtkCheckButton *button, gpointer user_data) {
	gboolean active = siril_toggle_get_active(GTK_WIDGET(button));
	if (active) {
		int blindtype = gtk_drop_down_get_selected(bdeconv_blindtype);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_blindcontrols), TRUE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_psfcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_starpsf_details), FALSE);
		if (blindtype == BLIND_SI) {
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), FALSE);
		} else if (blindtype == BLIND_L0) {
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), TRUE);
		}
	}
}

void on_bdeconv_ks_value_changed(GtkSpinButton *button, gpointer user_data) {
	int ks = gtk_spin_button_get_value_as_int(button);
	// Prevent setting ks to an even value.
	if(!(ks % 2)) {
		ks++;
		gtk_spin_button_set_value(button, ks);
	}
	// Visual update only, real kernel recalc happens on estimate
	reset_conv_kernel();
	DrawPSF(NULL);
}

void on_bdeconv_advice_button_clicked(GtkButton *button, gpointer user_data) {
	// Copypasta from documentation.c but with a specific URL to point to the deconvolution tips page
	#define GET_DOCUMENTATION_URL "https://siril.readthedocs.io"
	#define DECONVOLUTION_TIPS_URL "processing/deconvolution.html#deconvolution-usage-tips"

	const char *locale;
	const char *supported_languages[] = { "de", "fr", "it", "ru", NULL }; // en is NULL: default language (keep in sync with documentation.c)
	gchar *lang = NULL;
	int i = 0;

	if (!com.pref.lang || !g_strcmp0(com.pref.lang, "")) {
		locale = setlocale(LC_MESSAGES, NULL);
	} else {
		locale = com.pref.lang;
	}

	if (locale) {
		while (supported_languages[i]) {
			if (!strncmp(locale, supported_languages[i], 2)) {
				lang = g_strndup(locale, 2);
				break;
			}
			i++;
		}
	}
	if (!lang) {
		lang = g_strdup_printf("en"); // Last gasp fallback in case there is an error with the locale
	}
	/* Use the tag when documentation will be tagged */
	const gchar *version = NULL;
#ifdef SIRIL_UNSTABLE
	version = "latest";
#else
	version = "stable";
#endif

	gchar *url = g_strdup_printf("%s/%s/%s/%s", GET_DOCUMENTATION_URL, lang, version, DECONVOLUTION_TIPS_URL);
	siril_log_message(_("Deconvolution usage hints and tips URL: %s\n"), url);
	GtkWidget* win = bdeconv_control_window;
	GtkUriLauncher *launcher = gtk_uri_launcher_new(url);
	gtk_uri_launcher_launch(launcher, GTK_WINDOW(win), NULL, NULL, NULL);
	g_object_unref(launcher);
	g_free(url);
	g_free(lang);
}

void on_bdeconv_blindtype_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	int blindtype = gtk_drop_down_get_selected(combo);
	if (siril_toggle_get_active(GTK_WIDGET(bdeconv_psfblind))) {
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_psfcontrols), FALSE);
		switch (blindtype) {
			case BLIND_SI:
				gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), FALSE);
				gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), TRUE);
				gtk_spin_button_set_value(bdeconv_gflambda, 1000.);
				break;
			case BLIND_L0:
				gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), TRUE);
				gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), FALSE);
				gtk_spin_button_set_value(bdeconv_gflambda, 1000.);
				break;
		}
	}
}

// The noise threshold is only used by the wavelet regularization of Richardson-Lucy
static void update_noise_threshold_visibility() {
	const gboolean visible = gtk_drop_down_get_selected(bdeconv_nonblindtype) == DECONV_RL &&
			gtk_drop_down_get_selected(bdeconv_rl_regularization) == REG_WAVELET_GRAD;
	gtk_widget_set_visible(GTK_WIDGET(bdeconv_noiselabel), visible);
	gtk_widget_set_visible(GTK_WIDGET(bdeconv_noisethreshold), visible);
}

// Only Split Bregman can set alpha automatically
static void update_auto_alpha() {
	const gboolean available = gtk_drop_down_get_selected(bdeconv_nonblindtype) == DECONV_SB;
	gtk_widget_set_visible(GTK_WIDGET(bdeconv_auto_alpha), available);
	gtk_widget_set_sensitive(GTK_WIDGET(bdeconv_alpha),
			!(available && siril_toggle_get_active(GTK_WIDGET(bdeconv_auto_alpha))));
}

void on_bdeconv_auto_alpha_toggled(GtkCheckButton *button, gpointer user_data) {
	update_auto_alpha();
}

void on_bdeconv_rl_regularization_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	update_noise_threshold_visibility();
}

void on_bdeconv_nonblindtype_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	int nonblindtype = gtk_drop_down_get_selected(combo);
	int finaliters = gtk_spin_button_get_value_as_int(bdeconv_finaliters);
	switch (nonblindtype) {
		case DECONV_SB:
			finaliters = 3; // Default niters for Split Bregman
			gtk_spin_button_set_value(bdeconv_finaliters, (double) finaliters);
			gtk_spin_button_set_value(bdeconv_alpha, 3000.);
			gtk_widget_set_visible(GTK_WIDGET(regul_label), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_regularization), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(algo_method_label), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_method), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopping_toggle), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopcriterion), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_protect_stars), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stepsize), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_steplabel), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_finaliters), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_iterlabel), TRUE);
			break;
		case DECONV_RL:
			finaliters = 30; // Default niters for RL. Reduce this if using the multiplicative algorithm
			// without star protection, in order to avoid burning holes round your stars!
			gtk_spin_button_set_value(bdeconv_finaliters, (double) finaliters);
			gtk_spin_button_set_value(bdeconv_alpha, 1000.);
			gtk_widget_set_visible(GTK_WIDGET(regul_label), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_regularization), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(algo_method_label), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_method), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopping_toggle), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopcriterion), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_protect_stars), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stepsize), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_steplabel), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_finaliters), TRUE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_iterlabel), TRUE);
			break;
		case DECONV_WIENER:
			gtk_spin_button_set_value(bdeconv_alpha, 500.);
			gtk_widget_set_visible(GTK_WIDGET(regul_label), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_regularization), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(algo_method_label), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_rl_method), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopping_toggle), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stopcriterion), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_protect_stars), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_stepsize), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_steplabel), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_finaliters), FALSE);
			gtk_widget_set_visible(GTK_WIDGET(bdeconv_iterlabel), FALSE);
			break;
	}
	update_noise_threshold_visibility();
	update_auto_alpha();
}

void on_bdeconv_expander_activate(GtkExpander *expander, gpointer user_data) {
	/* GTK4: gtk_window_resize removed */;
	// This callback is just to prevent excessive blank space after shrinking the expander
}

/* GTK 4.10+ deprecates per-widget CSS providers in favour of the
 * display-wide pipeline.  We register one provider for "siril-airy-warn"
 * lazily at first use; the ``salmon`` colour and reset-to-theme rules
 * are scoped via the ``.airy-warn`` class which we toggle with
 * gtk_widget_{add,remove}_css_class. */
static void register_airy_css(void) {
	siril_register_css_for_display("siril-airy-warn",
		".airy-warn { background-image:none; color:salmon; }");
}

void on_airy_diameter_value_changed(GtkWidget *button, gpointer user_data) {
	gtk_widget_remove_css_class(button, "airy-warn");
}

void on_airy_fl_value_changed(GtkWidget *button, gpointer user_data) {
	gtk_widget_remove_css_class(button, "airy-warn");
}

void on_airy_pixelsize_value_changed(GtkWidget *button, gpointer user_data) {
	gtk_widget_remove_css_class(button, "airy-warn");
}

static void initialize_airy_parameters() {
	// Get initial stab at parameters for Airy function from FITS header. Not essential they be correct as they are user-editable in the UI.
	fits *fit = (gui.roi.active && !com.headless) ? &gui.roi.fit : gfit;
	register_airy_css();

	gtk_spin_button_set_value(airy_fl, fit->keywords.focal_length);
	if (fit->keywords.focal_length < 10.)
		gtk_widget_add_css_class(GTK_WIDGET(airy_fl), "airy-warn");
	gtk_spin_button_set_value(airy_diameter, fit->keywords.aperture);
	if (fit->keywords.aperture < 10.)
		gtk_widget_add_css_class(GTK_WIDGET(airy_diameter), "airy-warn");
	gtk_spin_button_set_value(airy_pixelsize, fit->keywords.pixel_size_x);
	if (fit->keywords.pixel_size_x <= 1.)
		gtk_widget_add_css_class(GTK_WIDGET(airy_pixelsize), "airy-warn");
	gtk_spin_button_set_value(airy_wl, 525.); // Approximation of the average wavelength of light accepted by an OSC camera covering 400-656nm. User editable to give precise values e.g. for narrowband.
}

void on_bdeconv_psfmanual_toggled(GtkCheckButton *button, gpointer user_data) {
	if (siril_toggle_get_active(GTK_WIDGET(button))) {
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_psfcontrols), TRUE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_blindcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_starpsf_details), FALSE);
	}
}

void on_bdeconv_profile_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	int profile = gtk_drop_down_get_selected(combo);
	double fl = gtk_spin_button_get_value(airy_fl);
	double ap = gtk_spin_button_get_value(airy_diameter);
	double px = gtk_spin_button_get_value(airy_pixelsize);

	if (profile != PROFILE_AIRY) {
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_manual_stars), TRUE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_manual_airy), FALSE);
		gtk_widget_set_sensitive(GTK_WIDGET(bdeconv_psfangle), (profile == PROFILE_MOFFAT || profile == PROFILE_GAUSSIAN));
		gtk_widget_set_sensitive(GTK_WIDGET(bdeconv_psfratio), (profile == PROFILE_MOFFAT || profile == PROFILE_GAUSSIAN));
		gtk_widget_set_sensitive(GTK_WIDGET(bdeconv_psfbeta), profile == PROFILE_MOFFAT);
	} else {
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_manual_stars), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_manual_airy), TRUE);
		if (!aperture_warning_given) {
			aperture_warning_given = TRUE;
			if (ap < 10.f) {
				siril_log_warning(_("Warning: telescope aperture obtained from FITS header data may be incorrect.\n"));
			}
			if (fl < 10.f) {
				siril_log_warning(_("Warning: telescope focal length obtained from FITS header data may be incorrect.\n"));
			}
			if (px <=1.f) {
				siril_log_warning(_("Warning: sensor pixel size obtained from FITS header data may be incorrect.\n"));
			}
		}
	}
}

void on_bdeconv_rl_method_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	gtk_widget_set_sensitive(GTK_WIDGET(bdeconv_stepsize), gtk_drop_down_get_selected(combo) == 1);
}

void on_bdeconv_psfprevious_toggled(GtkCheckButton *button, gpointer user_data) {
	// Logic now handled in fill_estk_from_gui based on toggle state
}

void on_bdeconv_reset_clicked(GtkButton *button, gpointer user_data) {
	reset_conv_controls_and_args();
}

void calculate_parameters() {
	g_rw_lock_reader_lock(&com.stars_lock);
	psf_star **stars_snap = com.stars;
	g_rw_lock_reader_unlock(&com.stars_lock);
	if (stars_snap && stars_snap[0]) {
		int i = 0;
		double FWHMx = 0.0, FWHMy = 0.0, beta = 0.0, angle = 0.0;
		gboolean unit_is_arcsec = FALSE;
		int n = 0, layer = 0;
		starprofile profiletype = PSF_GAUSSIAN;
		fits *fit = (gui.roi.active && !com.headless) ? &gui.roi.fit : gfit;

		while (stars_snap[i]) {
			double fwhmx, fwhmy;
			char *unit;
			gboolean is_as = get_fwhm_as_arcsec_if_possible(stars_snap[i], &fwhmx, &fwhmy, &unit);
			if (i == 0) {
				unit_is_arcsec = is_as;
				layer = stars_snap[i]->layer;
				profiletype = stars_snap[i]->profile;
			}
			else if (is_as != unit_is_arcsec) {
				siril_log_error(_("Error: all stars' FWHM must have the same units.\n"));
				return;
			}
			else if (layer != stars_snap[i]->layer ) {
				siril_log_error(_("Error: stars' properties must all be computed on the same layer"));
				return;
			}
			else if (profiletype != stars_snap[i]->profile) {
				siril_log_error(_("Error: stars must all be modeled with the same profile type"));
				return;
			}
			if (!stars_snap[i]->has_saturated) {
				FWHMx += fwhmx;
				beta += stars_snap[i]->beta;
				FWHMy += fwhmy;
				angle += stars_snap[i]->angle;
				n++;
				}
			i++;
		}
		if (i <= 0 || n <= 0)
			return;
		/* compute average */
		float avg_fwhm = (float) FWHMx / (float) n;
		FWHMy = (float) FWHMy / (float) n;
		float avg_beta = (float) beta / (float) n;
		gboolean symkern = siril_toggle_get_active(GTK_WIDGET(bdeconv_symkern));
		float avg_ratio = symkern ? 1.f : avg_fwhm / FWHMy;
		if (unit_is_arcsec) {
			double bin_X = com.pref.binning_update ? (double) fit->keywords.binning_x : 1.0;
			double conversionfactor = (((3600.0 * 180.0) / G_PI) / 1.0E3 * (double)fit->keywords.pixel_size_x / fit->keywords.focal_length) * bin_X;
			avg_fwhm /= (float) conversionfactor;
		}
		float avg_angle = (float) angle / (float) n;
		if (!com.headless && !com.script) {
			if (stars_snap[0]->profile == PSF_GAUSSIAN)
				gtk_label_set_text(bdeconv_starprofile_text, _("Gaussian"));
			else
				gtk_label_set_text(bdeconv_starprofile_text, _("Moffat"));
			char temp[10];
			sprintf(temp, "%.2f", avg_fwhm);
			gtk_label_set_text(bdeconv_starfwhm_text, temp);
			sprintf(temp, "%.2f", avg_ratio);
			gtk_label_set_text(bdeconv_starratio_text, temp);
			sprintf(temp, "%.2f", avg_angle);
			gtk_label_set_text(bdeconv_starangle_text, temp);
			sprintf(temp, "%.2f", avg_beta);
			gtk_label_set_text(bdeconv_starbeta_text, temp);

			// Update the manual controls as well so they are ready if user switches mode or for use in estimation
			gtk_spin_button_set_value(bdeconv_psfwhm, avg_fwhm);
			gtk_spin_button_set_value(bdeconv_psfbeta, avg_beta);
			gtk_spin_button_set_value(bdeconv_psfratio, avg_ratio);
			gtk_spin_button_set_value(bdeconv_psfangle, avg_angle);
			return;
		}
	} else if (!com.headless && !com.script) {
		gtk_label_set_text(bdeconv_starprofile_text, _("No stars selected"));
	}
	return;
}

void on_bdeconv_psfstars_toggled(GtkCheckButton *button, gpointer user_data) {
	if (siril_toggle_get_active(GTK_WIDGET(button))) {
		calculate_parameters();
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_psfcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_l0controls), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_gfcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_blindcontrols), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(bdeconv_starpsf_details), TRUE);
	}
}

void deconv_roi_callback() {
	gui.roi.operation_supports_roi = TRUE;
	gtk_widget_set_visible(GTK_WIDGET(bdeconv_roi_preview), gui.roi.active);
	// When operations are clicked, bdeconv_fill_estk_from_gui will check gui.roi.active.
	copy_backup_to_gfit();
	gfit_modified_update_gui();
}

void close_deconv() {
	roi_supported(FALSE);
	siril_preview_hide();
	remove_roi_callback(deconv_roi_callback);
	siril_close_dialog("bdeconv_dialog");
}

void on_bdeconv_close_clicked(GtkButton *button, gpointer user_data) {
	close_deconv();
}

void on_bdeconv_dialog_show(GtkWidget *widget, gpointer user_data) {
	bdeconv_dialog_init_statics();
	roi_supported(TRUE);
	deconv_roi_callback();
	add_roi_callback(deconv_roi_callback);
	copy_gfit_to_backup();
	if (first_time) {
		reset_conv_controls_and_args();
		first_time = FALSE;
	}
	if (com.kernel && com.kernelsize > 0) {
		siril_toggle_set_active(GTK_WIDGET(bdeconv_psfprevious), TRUE);
	}
	calculate_parameters();
	initialize_airy_parameters();
	control_window_switch_to_tab(OUTPUT_LOGS);
}

void on_bdeconv_savekernel_clicked(GtkButton *button, gpointer user_data) {
	// Only allocate as much space for filenames as required - we determine the max pathlength
	long pathmax = get_pathmax();
	gchar *filename = NULL;
	gchar *temp1 = NULL;
	gchar *temp2 = NULL;
	gchar *temp3 = NULL;
	gchar *temp4 = NULL;
	gchar *temp5 = NULL;
	gchar *temp6 = NULL;
	gchar kernelsuffix[10] = "_PSF";
	// Set up paths and filenames
	if (single_image_is_loaded())
		temp1 = g_path_get_basename(com.uniq->filename);
	else if (sequence_is_loaded())
		temp1 = g_strdup(com.seq.seqname);
	else
		temp1 = g_strdup_printf("deconvolution");
	temp2 = build_timestamp_filename();
	temp3 = g_strdup_printf("%s_%s", temp2, temp1);
	temp4 = g_build_filename(com.wd, temp3, NULL);
	temp5 = remove_ext_from_filename(temp4);
	temp6 = g_strdup_printf("%s%s", temp5, kernelsuffix);
#ifdef HAVE_LIBTIFF
	filename = g_strdup_printf("%s.tif", temp6);
#else
	filename = g_strdup_printf("%s.fit", temp6);
#endif
	if (strlen(filename) > pathmax) {
		siril_log_error(_("Error: file path too long!\n"));
	} else {
		estk_data *tmp_args = bdeconv_fill_estk_from_gui();
		save_kernel(filename, tmp_args);
		if (tmp_args) tmp_args->destroy_fn(tmp_args);
	}
	g_free(temp1);
	g_free(temp2);
	g_free(temp3);
	g_free(temp4);
	g_free(temp5);
	g_free(temp6);
	g_free(filename);
	return;
}

gboolean set_kernel_size_in_gui(gpointer user_data) {
	gtk_spin_button_set_value(bdeconv_ks, com.kernelsize);
	return FALSE;
}

static void on_bdeconv_kernel_picked(GtkWidget *button, const gchar *path, gpointer user_data) {
	(void)button; (void)user_data;
	if (!path) {
		siril_log_error(_("No PSF file selected.\n"));
		return;
	}
	reset_conv_kernel();
	estk_data *tmp_args = bdeconv_fill_estk_from_gui();
	load_kernel((gchar *)path, tmp_args);
	if (tmp_args) tmp_args->destroy_fn(tmp_args);
	if (bad_load) {
		bad_load = FALSE;
	} else {
		siril_toggle_set_active(GTK_WIDGET(bdeconv_psfprevious), TRUE);
	}
}

// Shows the PSF that was measured on stars, if any: one value for each channel
static void show_star_psf(const estk_data *data) {
	if (data->nb_star_psfs <= 0 || !bdeconv_starprofile_text)
		return;
	const float *values[] = { data->star_fwhm, data->star_ratio, data->star_angle, data->star_beta };
	GtkLabel *labels[] = { bdeconv_starfwhm_text, bdeconv_starratio_text, bdeconv_starangle_text, bdeconv_starbeta_text };
	for (int i = 0; i < 4; i++) {
		GString *text = g_string_new(NULL);
		for (int c = 0; c < data->nb_star_psfs; c++)
			g_string_append_printf(text, i == 2 ? "%s%.0f" : "%s%.2f", c ? " / " : "", values[i][c]);
		gtk_label_set_text(labels[i], text->str);
		g_string_free(text, TRUE);
	}
	gtk_label_set_text(bdeconv_starprofile_text, _("Moffat"));
}

/* Idle function for deconvolution */
gboolean deconvolve_img_idle(gpointer arg) {
	struct generic_img_args *ga = (struct generic_img_args *)arg;
	estk_data *data = (estk_data *) ga->user;
	set_progress_bar_data(PROGRESS_TEXT_RESET, PROGRESS_RESET);

	// If not previewing, apply the changes to the main image
	if (!data->previewing) {
		copy_gfit_to_backup();
	}
	gfit_modified_update_gui();

	show_star_psf(data);
	if (bdeconv_psfprevious && com.kernel) {
		siril_toggle_set_active(GTK_WIDGET(bdeconv_psfprevious), TRUE);
	}
	siril_log_debug("Deconvolve idle stopping processing thread\n");

	// Clean up the generic_img_args wrapper
	free_generic_img_args(ga);

	return FALSE;
}

/* Idle function for PSF estimation */
gboolean estimate_img_idle(gpointer arg) {
	struct generic_img_args *ga = (struct generic_img_args *)arg;

	set_progress_bar_data(PROGRESS_TEXT_RESET, PROGRESS_RESET);
	set_cursor_waiting(FALSE);

	siril_log_debug("Estimate idle stopping processing thread\n");
	stop_processing_thread();
	DrawPSF(NULL);

	// Check flag and update radio button
	show_star_psf((estk_data *) ga->user);
	if (bdeconv_psfprevious && com.kernel) {
		siril_toggle_set_active(GTK_WIDGET(bdeconv_psfprevious), TRUE);
	}

	// Clean up the generic_img_args wrapper
	free_generic_img_args(ga);

	return FALSE;
}

void on_bdeconv_symkern_toggled(GtkCheckButton *button, gpointer user_data) {
	// Make the PSF from stars again
	calculate_parameters();
	siril_toggle_set_active(GTK_WIDGET(bdeconv_psfstars), TRUE);
	on_bdeconv_estimate_clicked(NULL, NULL);
}

void on_bdeconv_roi_preview_clicked(GtkButton *button, gpointer user_data) {
	sequence_is_running = 0;
	control_window_switch_to_tab(OUTPUT_LOGS);

	if (!check_ok_if_cfa())
		return;
	set_cursor_waiting(TRUE);

	if (siril_toggle_get_active(GTK_WIDGET(bdeconv_seqapply)) && sequence_is_loaded()) {
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Sequence selected"), _("Preview cannot be used with \"Apply to Sequence\" selected"));
	} else {
		copy_backup_to_gfit();

		estk_data *args = bdeconv_fill_estk_from_gui();
		if (!args) {
			clear_backup();
			PRINT_ALLOC_ERR;
			return;
		}
		args->previewing = TRUE;
		// Ensure we are using ROI if active
		gboolean is_roi = (!com.headless && gui.roi.active);

		// Allocate generic worker args
		struct generic_img_args *worker_args = calloc(1, sizeof(struct generic_img_args));
		if (!worker_args) {
			PRINT_ALLOC_ERR;
			clear_backup();
			set_cursor_waiting(FALSE);
			args->destroy_fn(args);
			return;
		}

		worker_args->fit = args->fit;
		worker_args->op = &op_desc_deconvolve;
		worker_args->idle_function = deconvolve_img_idle;
		worker_args->description = _("Deconvolution Preview");  // override: variant label
		worker_args->verbose = TRUE;
		// worker_args->mask_aware = TRUE; // TODO: Need to implement mask setup in gui.roi.fit
		worker_args->user = args; // Passed to deconvolve
		worker_args->max_threads = com.max_thread;
		worker_args->for_preview = TRUE;
		worker_args->for_roi = is_roi;

		start_in_new_thread(generic_image_worker, worker_args);
	}
}

void on_bdeconv_apply_clicked(GtkButton *button, gpointer user_data) {
	sequence_is_running = 0;
	control_window_switch_to_tab(OUTPUT_LOGS);
	deconvolution_sequence_data* seqargs = NULL;

	if (!check_ok_if_cfa())
		return;
	set_cursor_waiting(TRUE);

	if (siril_toggle_get_active(GTK_WIDGET(bdeconv_seqapply)) && sequence_is_loaded()) {
		seqargs = calloc(1, sizeof(deconvolution_sequence_data));
		if (!seqargs)
			return;
		seqargs->seq = &com.seq;
		seqargs->from_command = FALSE;
		// We still need estk_data for sequence processing, populated from GUI
		seqargs->deconv_data = bdeconv_fill_estk_from_gui();
		seqargs->deconv_data->previewing = FALSE;

		seqargs->seqEntry = strdup(gtk_editable_get_text(GTK_EDITABLE(bdeconv_seq_prefix)));
		if (seqargs->seqEntry && seqargs->seqEntry[0] == '\0') {
			free(seqargs->seqEntry);
			seqargs->seqEntry = strdup("dec_");
		}
		apply_deconvolve_to_sequence(seqargs);
	} else {
		copy_backup_to_gfit();
		estk_data *args = bdeconv_fill_estk_from_gui();
		args->previewing = FALSE;

		// Allocate generic worker args
		struct generic_img_args *worker_args = calloc(1, sizeof(struct generic_img_args));
		if (!worker_args) {
			PRINT_ALLOC_ERR;
			set_cursor_waiting(FALSE);
			args->destroy_fn(args);
			return;
		}

		worker_args->fit = gfit; // Apply always runs on gfit unless ROI is active
		args->fit = gfit;

		worker_args->op = &op_desc_deconvolve;
		worker_args->idle_function = deconvolve_img_idle;
		worker_args->verbose = TRUE;
		worker_args->mask_aware = TRUE;
		worker_args->user = args;
		worker_args->max_threads = com.max_thread;
		worker_args->for_preview = FALSE;
		worker_args->for_roi = FALSE;

		start_in_new_thread(generic_image_worker, worker_args);
	}
}

void on_bdeconv_estimate_clicked(GtkButton *button, gpointer user_data) {
	sequence_is_running = 0;
	gboolean abort = FALSE;
	control_window_switch_to_tab(OUTPUT_LOGS);
	/* GTK4: gtk_file_chooser_unselect_all removed */;

	estk_data *args = bdeconv_fill_estk_from_gui();
	if (!args)
		return;

	if(!sequence_is_loaded()) {
		args->fit = gfit; // The blind estimate is still always done on the whole image.
	}

	if (args->psftype == PSF_STARS || args->psftype == PSF_BLIND)
		abort = !check_ok_if_cfa();

	if (!abort) {
		set_cursor_waiting(TRUE);

		// Allocate generic worker args
		struct generic_img_args *worker_args = calloc(1, sizeof(struct generic_img_args));
		if (!worker_args) {
			PRINT_ALLOC_ERR;
			set_cursor_waiting(FALSE);
			args->destroy_fn(args);
			return;
		}

		worker_args->fit = gfit;
		worker_args->op = &op_desc_psf_estimate;
		worker_args->idle_function = estimate_img_idle;
		worker_args->verbose = TRUE;
		worker_args->user = args;
		worker_args->for_preview = TRUE; // not really for preview but it prevents undo_save_state being called
		worker_args->max_threads = com.max_thread;

		start_in_new_thread(generic_image_worker, worker_args);
	} else {
		args->destroy_fn(args);
	}
}


// Actual drawing function
void drawing_the_PSF(GtkWidget *widget, cairo_t *cr) {
	g_mutex_lock(&com.mutex);
	if (!com.kernel || !com.kernelsize) {
		g_mutex_unlock(&com.mutex);
		return;
	}
	int width =  gtk_widget_get_width(widget);
	int height = gtk_widget_get_height(widget);

	float minval = FLT_MAX, maxval = -FLT_MAX;
	for (int i = 0; i < com.kernelsize * com.kernelsize * com.kernelchannels; i++) {
		if (maxval < com.kernel[i]) maxval = com.kernel[i];
		if (minval > com.kernel[i]) minval = com.kernel[i];
	}
	float invrange = (maxval == minval) ? 1.f : 1.f / (maxval - minval);
	int kpixels = com.kernelsize * com.kernelsize;

	/* Build a cairo-owned image surface so its pixel buffer outlives the
	 * cairo_paint call.  The previous implementation used
	 * cairo_image_surface_create_for_data with a stack-freed buffer; under
	 * the GTK4 GSK renderer the actual composition is deferred, so the
	 * freed bytes were getting sampled later, producing the "junk in the
	 * top" the user reported (and worsening across reopen because more of
	 * the stale buffer addresses got reused for new allocations). */
	if (surface) {
		cairo_surface_destroy(surface);
		surface = NULL;
	}
	surface = cairo_image_surface_create(CAIRO_FORMAT_RGB24,
	                                     com.kernelsize, com.kernelsize);
	if (cairo_surface_status(surface) != CAIRO_STATUS_SUCCESS) {
		cairo_surface_destroy(surface);
		surface = NULL;
		g_mutex_unlock(&com.mutex);
		return;
	}
	int stride = cairo_image_surface_get_stride(surface);
	guchar *buf = cairo_image_surface_get_data(surface);
	for (int i = 0; i < com.kernelsize; i++) {
		for (int j = 0; j < com.kernelsize; j++) {
			float val[3] = { 0.f };
			if (com.kernelchannels == 1) {
				val[0] = pow((com.kernel[(com.kernelsize - i - 1) * com.kernelsize + j] - minval) * invrange, 0.5f);
				val[1] = val[0];
				val[2] = val[0];
			} else if (com.kernelchannels == 3) {
				val[0] = pow((com.kernel[2 * kpixels + (com.kernelsize - i - 1) * com.kernelsize + j] - minval) * invrange, 0.5f);
				val[1] = pow((com.kernel[kpixels + (com.kernelsize - i - 1) * com.kernelsize + j] - minval) * invrange, 0.5f);
				val[2] = pow((com.kernel[(com.kernelsize - i - 1) * com.kernelsize + j] - minval) * invrange, 0.5f);
			}
			buf[i * stride + 4 * j + 0] = float_to_uchar_range(val[0]);
			buf[i * stride + 4 * j + 1] = float_to_uchar_range(val[1]);
			buf[i * stride + 4 * j + 2] = float_to_uchar_range(val[2]);
		}
	}
	cairo_surface_mark_dirty(surface);

	cairo_save(cr);
	cairo_scale(cr, (double) width / (double) com.kernelsize,
	                (double) height / (double) com.kernelsize);
	cairo_set_source_surface(cr, surface, 0, 0);
	cairo_pattern_set_filter(cairo_get_source(cr), CAIRO_FILTER_FAST);
	cairo_paint(cr);
	cairo_restore(cr);
	g_mutex_unlock(&com.mutex);
	return;
}

// PSF drawing callback (GTK4 draw_func signature)
static void on_PSFkernel_draw_cb(GtkDrawingArea *area, cairo_t *cr,
                                 int width, int height, gpointer data) {
	(void) width; (void) height; (void) data;
	gtk_widget_set_tooltip_text(GTK_WIDGET(area), "");
	drawing_the_PSF(GTK_WIDGET(area), cr);
}

// Legacy entry point retained for any stragglers wired via builder
gboolean on_PSFkernel_draw(GtkWidget *widget, cairo_t *cr, gpointer data) {
	(void) data;
	gtk_widget_set_tooltip_text(GTK_WIDGET(bdeconv_drawingarea), "");
	drawing_the_PSF(widget, cr);
	return FALSE;
}

// caller
gboolean DrawPSF(gpointer user_data) {
	if (GTK_IS_WIDGET(bdeconv_drawingarea))
		gtk_widget_queue_draw(GTK_WIDGET(bdeconv_drawingarea));
	return FALSE;
}
