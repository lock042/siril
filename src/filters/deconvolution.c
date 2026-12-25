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
#include <assert.h>
#include <math.h>

#include <fftw3.h>

#include "core/gui_iface.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
/* gui_calls.h removed: lock/unlock_roi_mutex now route through gui_iface */
#include "algos/colors.h"
#include "algos/PSF.h"
#include "algos/statistics.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/settings.h"
#include "filters/deconvolution/deconvolution.h"
#include "filters/synthstar.h"
#include "io/image_format_fits.h"
#include "io/sequence.h"
#include "io/ser.h"
#include "io/single_image.h"

/* NDE serializers (phase 4.5 Convention 2 — captured effective kernel).
 *
 * The PSF is an operand, not a parameter: get_kernel() puts it in com.kernel,
 * and which kernel that is depends on a makepsf run that happened before this
 * op and left no record of itself here.  PSF_PREVIOUS says so outright.  So the
 * serializer emits the kernel the pixels were made with, base64 of the raw
 * floats, alongside the non-blind stage parameters that are genuinely this op's
 * own.  Replay reinstalls the kernel and runs as PSF_PREVIOUS; psftype and the
 * generator parameters are recorded for the panel to show, not to act on.  This
 * is PCC's contract (Convention 3) applied to a PSF: replay the computed
 * result, never re-run the estimator. */
static void stash_effective_kernel(estk_data *args) {
	const int ks = (int)com.kernelsize, kc = (int)com.kernelchannels;
	if (!com.kernel || ks < 1 || kc < 1)
		return;
	const size_t n = (size_t)ks * ks * kc;
	float *copy = malloc(n * sizeof(float));
	if (!copy)
		return;
	memcpy(copy, com.kernel, n * sizeof(float));
	free(args->eff_kernel);
	args->eff_kernel = copy;
	args->eff_ks = ks;
	args->eff_kchans = kc;
	args->eff_orientation = args->kernelorientation;
}

static gchar *deconvolve_serialize(gconstpointer user) {
	const estk_data *p = user;
	GString *kv = nde_kv_start();
	/* The effective PSF.  Without it there is no record of what was applied,
	 * so a blob-less record deserializes to NULL and stays honestly
	 * non-replayable (a record captured before this feature, for instance). */
	if (p->eff_kernel && p->eff_ks > 0 && p->eff_kchans > 0) {
		nde_kv_add_int(kv, "kernel_ks", p->eff_ks);
		nde_kv_add_int(kv, "kernel_kchans", p->eff_kchans);
		nde_kv_add_int(kv, "kernel_orientation", (gint64)p->eff_orientation);
		gchar *b64 = g_base64_encode((const guchar *)p->eff_kernel,
				(gsize)p->eff_ks * p->eff_ks * p->eff_kchans * sizeof(float));
		nde_kv_add_str(kv, "kernel", b64);
		g_free(b64);
	}
	/* How that PSF was arrived at.  Informational — the panel shows it and a
	 * reader can tell a blind estimate from a manual Moffat — but replay does
	 * not re-derive from these. */
	nde_kv_add_int(kv, "psftype", p->psftype);
	nde_kv_add_int(kv, "blindtype", p->blindtype);
	nde_kv_add_int(kv, "profile", p->profile);
	nde_kv_add_float(kv, "psf_fwhm", p->psf_fwhm);
	nde_kv_add_float(kv, "psf_beta", p->psf_beta);
	nde_kv_add_float(kv, "psf_angle", p->psf_angle);
	nde_kv_add_float(kv, "psf_ratio", p->psf_ratio);
	/* The non-blind stage: this op's own parameters, and the ones an amend
	 * should be able to change without touching the PSF. */
	nde_kv_add_int(kv, "nonblindtype", p->nonblindtype);
	nde_kv_add_float(kv, "alpha", p->alpha);
	nde_kv_add_int(kv, "finaliters", p->finaliters);
	nde_kv_add_float(kv, "stopcriterion", p->stopcriterion);
	nde_kv_add_int(kv, "stopcriterion_active", p->stopcriterion_active);
	nde_kv_add_int(kv, "rl_method", p->rl_method);
	nde_kv_add_float(kv, "stepsize", p->stepsize);
	nde_kv_add_int(kv, "regtype", p->regtype);
	if (p->out_depth)
		nde_kv_add_int(kv, "depth", p->out_depth);
	return nde_kv_end(kv);
}

/* Far beyond any PSF; keeps ks * ks * kc from overflowing for a bad record. */
#define MAX_RECORDED_KERNEL 16384

static gpointer deconvolve_deserialize(const gchar *blob, int version) {
	if (version > op_desc_deconvolve.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 ks = 0, kc = 0, orient = 0;
	const char *b64 = nde_kv_get_str(kv, "kernel");
	NDE_KV_REQUIRE(kv, b64 &&
	                   *b64 &&
	                   nde_kv_get_int(kv, "kernel_ks", &ks) &&
	                   nde_kv_get_int(kv, "kernel_kchans", &kc) &&
	                   ks >= 1 && ks <= MAX_RECORDED_KERNEL &&
	                   (kc == 1 || kc == 3));
	nde_kv_get_int(kv, "kernel_orientation", &orient);
	gsize len = 0;
	guchar *bytes = g_base64_decode(b64, &len);
	const gsize want = (gsize)ks * ks * kc * sizeof(float);
	if (!bytes || len != want) {
		g_free(bytes);
		g_hash_table_unref(kv);
		return NULL;
	}
	estk_data *p = calloc(1, sizeof(estk_data));
	if (!p) {
		g_free(bytes);
		g_hash_table_unref(kv);
		return NULL;
	}
	p->destroy_fn = free_estk_data;
	p->eff_kernel = (float *)bytes;   /* decoded buffer adopted wholesale */
	p->eff_ks = (int)ks;
	p->eff_kchans = (int)kc;
	p->eff_orientation = (orientation_t)orient;
	p->ks = (int)ks;
	p->kchans = (int)kc;
	p->kernelorientation = (orientation_t)orient;
	/* Replay consumes the stashed kernel; it never runs an estimator. */
	p->psftype = PSF_PREVIOUS;

	gint64 i;
	float f;
	if (nde_kv_get_int(kv, "depth", &i) && (i == 16 || i == 32))
		p->out_depth = (int)i;
	if (nde_kv_get_int(kv, "nonblindtype", &i))         p->nonblindtype = (nonblind_t)i;
	if (nde_kv_get_float(kv, "alpha", &f))              p->alpha = f;
	if (nde_kv_get_int(kv, "finaliters", &i))           p->finaliters = (int)i;
	if (nde_kv_get_float(kv, "stopcriterion", &f))      p->stopcriterion = f;
	if (nde_kv_get_int(kv, "stopcriterion_active", &i)) p->stopcriterion_active = (int)i;
	if (nde_kv_get_int(kv, "rl_method", &i))            p->rl_method = (rl_method_t)i;
	if (nde_kv_get_float(kv, "stepsize", &f))           p->stepsize = f;
	if (nde_kv_get_int(kv, "regtype", &i))              p->regtype = (regtype_t)i;
	if (nde_kv_get_int(kv, "profile", &i))              p->profile = (profile_t)i;
	if (nde_kv_get_float(kv, "psf_fwhm", &f))           p->psf_fwhm = f;
	if (nde_kv_get_float(kv, "psf_beta", &f))           p->psf_beta = f;
	if (nde_kv_get_float(kv, "psf_angle", &f))          p->psf_angle = f;
	if (nde_kv_get_float(kv, "psf_ratio", &f))          p->psf_ratio = f;
	g_hash_table_unref(kv);
	return p;
}

orientation_t get_imageorientation(fits *fit);

/* replay_pre: install the recorded PSF where the hook looks for one.  It stays
 * live afterwards, exactly as a makepsf run would have left it — the same
 * bargain synthstar strikes with com.stars. */
static int deconvolve_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)kv;
	estk_data *p = user;
	/* The recorded PSF has the orientation the image had. Unless the image
	 * says that this changed, it must not be flipped. */
	if (target && get_imageorientation(target) == UNDEFINED)
		p->kernelorientation = UNDEFINED;
	if (!p->eff_kernel || p->eff_ks < 1 || p->eff_kchans < 1)
		return 1;
	const size_t n = (size_t)p->eff_ks * p->eff_ks * p->eff_kchans;
	float *k = malloc(n * sizeof(float));
	if (!k)
		return 1;
	memcpy(k, p->eff_kernel, n * sizeof(float));
	reset_conv_kernel();
	g_mutex_lock(&com.mutex);
	com.kernel = k;
	com.kernelsize = (unsigned)p->eff_ks;
	com.kernelchannels = (unsigned)p->eff_kchans;
	g_mutex_unlock(&com.mutex);
	return 0;
}

/* Op descriptors. estimate_only is measurement-only (one descriptor, the
 * blind/stars/manual variants are description overrides at their sites). */
const op_descriptor op_desc_deconvolve = {
	.id = "filters.deconvolve", .version = 1,
	.image_hook = deconvolve_image_hook,
	.log_hook = deconvolve_log_hook,
	.description = N_("Deconvolution"),
	.mem_ratio = 4.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = deconvolve_serialize, .deserialize = deconvolve_deserialize,
	.replay_pre = deconvolve_replay_pre,
};

const op_descriptor op_desc_psf_estimate = {
	.id = "psf.estimate", .version = 1,
	.image_hook = estimate_only_image_hook,
	.log_hook = makepsf_log_hook,
	.description = N_("PSF Estimation"),
	.mem_ratio = 3.0f,
	.flags = 0,
};

/* Forward declarations for GUI idle callbacks invoked via gui_function() */
gboolean DrawPSF(gpointer user_data);
gboolean set_kernel_size_in_gui(gpointer user_data);
gboolean reset_conv_controls(gpointer user_data);

/* Forward declaration for star-list GUI callback */
void clear_stars_list(gboolean refresh_GUI);

gboolean aperture_warning_given = FALSE;
gboolean bad_load = FALSE;
orientation_t imageorientation;
gboolean next_psf_is_previous = FALSE;
int sequence_is_running;

void free_estk_data(void *p) {
	estk_data *data = (estk_data*) p;
	free(data->savepsf_filename);
	free(data->eff_kernel);
	free(p);
}

estk_data *alloc_estk_data() {
	estk_data *p = calloc(1, sizeof(estk_data));
	if (!p) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	p->destroy_fn = free_estk_data;
	return p;
}

orientation_t get_imageorientation(fits *fit) {
	orientation_t result;
	if (sequence_is_loaded() && com.seq.type == SEQ_SER) {
		result = TOP_DOWN;
	} else if (sequence_is_loaded()) {
		result = BOTTOM_UP; // All other sequences should be BOTTOM_UP
	} else if (single_image_is_loaded() && fit) {
		if (!g_strcmp0(fit->keywords.row_order, "TOP-DOWN")) {
			result = TOP_DOWN;
		} else if (!g_strcmp0(fit->keywords.row_order, "BOTTOM-UP")) {
			result = BOTTOM_UP;
	} else {
			result = UNDEFINED;
		}
	} else {
		result = UNDEFINED;
	}
	return result;
}

void reset_conv_args(estk_data* args) {
	siril_log_debug("Resetting deconvolution args\n");

	// Basic image and kernel parameters
	args->savepsf_filename = NULL;
	args->save_after = FALSE;
	args->stars_need_clearing = FALSE;
	args->recalc_ks = FALSE;
	args->psftype = PSF_BLIND;
	args->fit = gfit;
	imageorientation = get_imageorientation(args->fit);
	args->fdata = NULL;
	args->rx = 0;
	args->ry = 0;
	args->ks = 15;
	if (!com.kernel)
		args->kchans = 1;

	// Process parameters
	args->blindtype = BLIND_L0;

	// l0 Descent Kernel Estimation parameters
	args->lambda = 1.f / 3000.f;
	args->lambda_ratio = 1/1.1f;
	args->lambda_min = 1e-3f;
	args->gamma = 20.f;
	args->iterations = 3;
	args->multiscale = FALSE;
	args->scalefactor = 0.5f;
	args->kernel_threshold_max = 0.f;
	args->remove_isolated = FALSE;
	args->better_kernel = TRUE;
	args->upscaleblur = 0.f;
	args->downscaleblur = 1.6f;
	args->k_l1 = 0.5f;

	// Spectral irregularity kernel estimation parameters
	args->ninner = 300;
	args->ntries = 30;
	args->nouter = 3;
	args->compensationfactor = 2.1f;
	args->medianfilter = 1.f; // check
	args->intermediatedeconvolutionweight = 3000.f;
	args->finaldeconvolutionweight = 3000.f;

	// Synthetic kernel parameters
	args->profile = PROFILE_GAUSSIAN;
	args->psf_fwhm = 3.0f;
	args->psf_beta = 4.5f;
	args->psf_angle = 0.f;
	args->psf_ratio = 1.f;
	args->airy_wl = 525.f;
	args->airy_pixelsize = 0.1f;
	args->airy_fl = 1.f;
	args->airy_diameter = 1.f;
	args->airy_obstruction = 0.f;

	// Non-blind deconvolution parameters
	args->nonblindtype = DECONV_RL;
	args->finaliters = 10;
	args->alpha = 1.f / 3000.f;
	args->stopcriterion = 0.002f;
	args->rl_method = RL_GD;
	args->stepsize = 0.0003f;
	args->regtype = REG_TV_GRAD;
}

void reset_conv_kernel() {
	g_mutex_lock(&com.mutex);
	if (com.kernel != NULL) {
		free(com.kernel);
		com.kernel = NULL;
		com.kernelchannels = 1;
		com.kernelsize = 0;
	}
	g_mutex_unlock(&com.mutex);
}

/* orientation of com.kernel, which is kept from one operation to the next */
static orientation_t com_kernel_orientation = BOTTOM_UP;

static orientation_t get_kernel_orientation_for(fits *fit) {
	return get_imageorientation(fit) == TOP_DOWN ? TOP_DOWN : BOTTOM_UP;
}

void check_orientation(estk_data *args) {
	args->kernelorientation = com_kernel_orientation;
	if (!com.kernel)
		return;
	int npixels = com.kernelsize * com.kernelsize;
	int ndata = npixels * com.kernelchannels;
	if (get_kernel_orientation_for(args->fit) != args->kernelorientation) {
		float *flip_the_kernel = (float*) malloc(ndata * sizeof(float));
		for (int c = 0 ; c < com.kernelchannels; c++) {
			for (int i = 0 ; i < com.kernelsize ; i++) {
				for (int j = 0 ; j < com.kernelsize ; j++) {
					flip_the_kernel[i + (com.kernelsize - j - 1) * com.kernelsize + npixels * c] = com.kernel[i + com.kernelsize * j + npixels *c];
				}
			}
		}
		free(com.kernel);
		com.kernel = flip_the_kernel;
		args->kernelorientation = (args->kernelorientation == BOTTOM_UP) ? TOP_DOWN : BOTTOM_UP;
		com_kernel_orientation = args->kernelorientation;
	}
}

int load_kernel(gchar* filename, estk_data *args) {
	assert(args);
	int retval = 0;
	int orig_size;
	if (args) args->kernelorientation = BOTTOM_UP; // PSFs are always BOTTOM_UP when saved
	gboolean original_debayer_setting = com.pref.debayer.open_debayer;
	com.pref.debayer.open_debayer = FALSE;
	bad_load = FALSE;
	if (args->fit)
		args->nchans = args->fit->naxes[2];
	else
		args->nchans = gfit->naxes[2]; // Fallback if fit not yet set

	fits load_fit = { 0 };
	if ((retval = read_single_image(filename, &load_fit, NULL, FALSE, NULL, FALSE, TRUE, FALSE))) {
		bad_load = TRUE;
		goto ENDSAVE;
	}
	if (load_fit.rx != load_fit.ry){
		retval = 1;
		siril_log_error(_("Error: PSF file does not contain a square PSF. Cannot load this file.\n"));
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Wrong PSF size"),
				_("PSF file does not contain a square PSF. Cannot load this file."));
		bad_load = TRUE;
		goto ENDSAVE;
	}
	if (com.kernel)
		reset_conv_kernel();
	if (!(load_fit.rx % 2)) {
		com.kernelsize = load_fit.rx - 1;
		orig_size = load_fit.rx;
		siril_log_warning(_("Warning: PSF file is even (%d x %d). PSFs should always be odd. Cropping by 1 pixel in each direction. "
				"This may not produce optimum results.\n"), load_fit.rx, load_fit.rx);
	} else {
		com.kernelsize = load_fit.rx;
		orig_size = com.kernelsize;
	}
	com.kernelchannels = load_fit.naxes[2];
	args->kchans = com.kernelchannels;
	gui_function(set_kernel_size_in_gui, NULL);

	int npixels = com.kernelsize * com.kernelsize;
	int orig_pixels = orig_size * orig_size;
	int ndata = npixels * com.kernelchannels;
	com.kernel = (float*) malloc(ndata * sizeof(float));
	com_kernel_orientation = BOTTOM_UP;
	if (load_fit.type == DATA_FLOAT) {
		for (int c = 0 ; c < com.kernelchannels ; c++) {
			for (int i = 0 ; i < com.kernelsize ; i++) {
				for (int j = 0 ; j < com.kernelsize ; j++) {
				com.kernel[i + j * com.kernelsize + c * npixels] = load_fit.fdata[i + j * orig_size + c * orig_pixels];
				}
			}
		}
	} else {
		for (int c = 0 ; c < com.kernelchannels ; c++) {
			for (int i = 0 ; i < com.kernelsize ; i++) {
				for (int j = 0 ; j < com.kernelsize ; j++) {
					com.kernel[i + j * com.kernelsize + c * npixels] = (float) load_fit.data[i + j * orig_size + c * orig_pixels] / USHRT_MAX_SINGLE;
				}
			}
		}
	}
	// Handle SER orientation issues, if the image orientation is TOP_DOWN we need to match it
	if (get_imageorientation(args ? args->fit : gfit) == TOP_DOWN) {
		float *flip_the_kernel = (float*) malloc(ndata * sizeof(float));
		for (int c = 0 ; c < com.kernelchannels ; c++) {
			for (int i = 0 ; i < com.kernelsize ; i++) {
				for (int j = 0 ; j < com.kernelsize ; j++) {
					flip_the_kernel[i + (com.kernelsize - j - 1) * com.kernelsize + c * npixels] = com.kernel[i + com.kernelsize * j + c * npixels];
				}
			}
		}
		free(com.kernel);
		com.kernel = flip_the_kernel;
		if (args) args->kernelorientation = (args->kernelorientation == BOTTOM_UP) ? TOP_DOWN : BOTTOM_UP;
		com_kernel_orientation = TOP_DOWN;
	}
	if (args && com.kernelchannels > args->nchans) { // If we have a color kernel but the open image is mono, log a warning and desaturate the kernel
		siril_log_message(_("The selected PSF is RGB but the loaded image is monochrome. The PSF will be converted to monochrome (luminance).\n"));
		float* desatkernel = malloc(com.kernelsize * com.kernelsize * sizeof(float));
		for (int i = 0 ; i < com.kernelsize ; i++) {
			for (int j = 0 ; j < com.kernelsize ; j++) {
				float val = 0.f;
				for (int c = 0 ; c < com.kernelchannels ; c++) {
					val += com.kernel[i + j * com.kernelsize + c * npixels];
				}
				desatkernel[i + j * com.kernelsize] = val / com.kernelchannels;
			}
		}
		free(com.kernel);
		com.kernel = desatkernel;
		com.kernelchannels = 1;
		args->kchans = 1;
	}
	com.pref.debayer.open_debayer = original_debayer_setting;
	clearfits(&load_fit);
	ENDSAVE:
	gui_function(DrawPSF, NULL);
	return retval;
}

int save_kernel(gchar* filename, estk_data *args) {
	int retval = 0;
	fits *save_fit = NULL;
	//Check there is a PSF to save
	if (com.kernel == NULL) {
		retval = 1;
		siril_log_error(_("Error: no PSF has been computed, nothing to save.\n"));
		return retval;
	}
	int npixels = com.kernelsize * com.kernelsize;
	int ndata = npixels * com.kernelchannels;
	// Need to make a sacrificial copy of com.kernel as the save_fit data will be freed when we call clearfits
	float* copy_kernel = malloc(ndata * sizeof(float));
	memcpy(copy_kernel, com.kernel, ndata * sizeof(float));

	// Handle SER orientation issues, if the kernel orientation is TOP_DOWN then we need to reverse it: we always save the
	// kernel in BOTTOM_UP orientation. Note that we don't actually change args->kernelorientation here as we are only flipping
	// the sacrificial copy.
	if (com_kernel_orientation == TOP_DOWN) {
		float *flip_the_kernel = (float*) malloc(ndata * sizeof(float));
		for (int c = 0 ; c < com.kernelchannels ; c++) {
			for (int i = 0 ; i < com.kernelsize ; i++) {
				for (int j = 0 ; j < com.kernelsize ; j++) {
					flip_the_kernel[i + (com.kernelsize - j - 1) * com.kernelsize + c * npixels] = copy_kernel[i + com.kernelsize * j + c * npixels];
				}
			}
		}
		free(copy_kernel);
		copy_kernel = flip_the_kernel;
	}

	if ((retval = new_fit_image_with_data(&save_fit, com.kernelsize, com.kernelsize, com.kernelchannels, DATA_FLOAT, copy_kernel))) {
		siril_log_error(_("Error preparing PSF for save.\n"));
		return retval;
	}

	if (g_str_has_suffix(filename, ".fit") || g_str_has_suffix(filename, ".fits") || g_str_has_suffix(filename, ".fts")) {
		retval = savefits(filename, save_fit);
	} else {
#ifdef HAVE_LIBTIFF
		retval = savetif(filename, save_fit, 32, "Saved Siril deconvolution PSF", NULL, FALSE, FALSE, TRUE);
#else
		// This needs to catch the case where a colour kernel is loaded, PGM does't support RGB.
		siril_log_warning(_("This copy of Siril was compiled without libtiff support: saving PSF in FITS format.\n"));
		retval = savefits(filename, save_fit);
#endif
	}
	clearfits(save_fit); // also frees copy_kernel
	free(save_fit);
	return retval;
}

static gboolean psf_is_too_large(estk_data *args) {
	if (args->ks <= args->fit->rx && args->ks <= args->fit->ry)
		return FALSE;
	siril_log_error(_("Error: the PSF (%d pixels) is larger than the image.\n"), args->ks);
	return TRUE;
}

int get_kernel(estk_data *args) {
	int retval = 0;
	args->rx = args->fit->rx;
	args->ry = args->fit->ry;
	args->nchans = args->fit->naxes[2];
	args->kchans = 1;
	com.kernelchannels = 1;
	com.fftw_max_thread = com.pref.fftw_conf.multithreaded ? com.max_thread : 1;
	if (args->psftype == PSF_BLIND && psf_is_too_large(args))
		return 1;
	switch (args->psftype) {
		case PSF_BLIND: // Blind deconvolution
			reset_conv_kernel();
			switch(args->blindtype) {
				case BLIND_SI:
					com.kernel = gf_estimate_kernel(args, com.fftw_max_thread);
					break;
				case BLIND_L0:
					com.kernel = estimate_kernel(args, com.fftw_max_thread);
					break;
			}
			if (processing_should_continue())
				siril_log_message(_("Kernel estimation complete.\n"));
			break;
		case PSF_SELECTION: // Kernel from selection
			// Not implemented yet (maybe never)
			break;
		case PSF_STARS: // Kernel from com.stars
			if (com.kernel && sequence_is_running == 1) {
// We don't want to recompute stars on a running sequence, if we are using a kernel from stars
// detected in the first image then the only sensible approach for subsequent images is to reuse
// the kernel, as there is no way of automatically re-detecting the same stars in subsequent images.
				retval = 0;
				goto END;
			}
			g_rw_lock_reader_lock(&com.stars_lock);
			if (!(com.stars && com.stars[0])) {
				g_rw_lock_reader_unlock(&com.stars_lock);
				siril_log_error(_("Error: no stars detected. Run findstar or select stars using Dynamic PSF dialog first.\n"));
				retval = 1;
				goto END;
			}
			reset_conv_kernel();

			com.kernel = (float*) calloc(args->ks * args->ks * args->kchans, sizeof(float));
			if (com.stars[0]->profile == PSF_GAUSSIAN)
				makegaussian(com.kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f,args->psf_ratio, -args->psf_angle);
			else
				makemoffat(com.kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f, args->psf_beta, args->psf_ratio, -args->psf_angle);
			g_rw_lock_reader_unlock(&com.stars_lock);

			break;
		case PSF_MANUAL: // Kernel from provided parameters
			reset_conv_kernel();
			com.kernel = (float*) calloc(args->ks * args->ks * args->kchans, sizeof(float));
			switch (args->profile) {
				case PROFILE_GAUSSIAN:
					makegaussian(com.kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f, args->psf_ratio, -args->psf_angle);
					break;
				case PROFILE_MOFFAT:
					makemoffat(com.kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f, args->psf_beta, args->psf_ratio, -args->psf_angle);
					break;
				case PROFILE_DISK:
					makedisc(com.kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f);
					break;
				case PROFILE_AIRY:
					if (args->airy_fl == 1.f)
						siril_log_warning(_("Warning: focal length appears likely to be incorrect. Continuing anyway...\n"));
					if (args->airy_diameter == 1.f)
						siril_log_warning(_("Warning: diameter appears likely to be incorrect. Continuing anyway...\n"));
					if (args->airy_fl == 0.1f)
						siril_log_warning(_("Warning: sensor pixel size appears likely to be incorrect. Continuing anyway...\n"));

					makeairy(com.kernel, args->ks, 1.f, +0.5, -0.5, args->airy_wl, args->airy_diameter, args->airy_fl, args->airy_pixelsize, args->airy_obstruction);
					break;
			}
			break;
		case PSF_PREVIOUS:
			if (com.kernel == NULL) {
				siril_log_error(_("Error: no previous PSF found. A blind PSF estimator or calculation of PSF from stars or manual parameters must already have been done to use the Previous PSF option.\n"));
				retval = 1;
				goto END;
			}
			break;
	}
	if (com.kernel == NULL) {
		com.kernelsize = 0;
		com.kernelchannels = 1;
		siril_log_error(_("Error: no PSF defined. Select blind deconvolution or define a PSF from selection or psf parameters.\n"));
		retval = 1;
		goto END;
	}
#if DEBUG_PSF
// Ignoring the possibility of multichannel kernels here for readability: only the first channel will be shown
	for (int i = 0; i < args->ks; i++) {
		for (int j = 0; j < args->ks; j++) {
			siril_log_debug("%0.2f\t", com.kernel[i * args->ks + j]);
		}
		siril_log_debug("\n");
	}
#endif

	args->kernelorientation = get_imageorientation(args->fit);
	if (args->psftype != PSF_PREVIOUS)
		com_kernel_orientation = get_kernel_orientation_for(args->fit);
#ifdef DEBUG
	if (args->kernelorientation == BOTTOM_UP)
		siril_log_message(_("PSF made in bottom up orientation.\n"));
	else
		siril_log_message(_("PSF made in top down orientation.\n"));
#endif
	g_mutex_lock(&com.mutex);
	com.kernelsize = (!com.kernel) ? 0 : args->ks;
	com.kernelchannels = (!com.kernel) ? 0 : args->kchans;
	g_mutex_unlock(&com.mutex);
	if (args->psftype != PSF_PREVIOUS) {
		gui_function(DrawPSF, NULL);
	}
END:
	return retval;
}

gchar *makepsf_log_hook(gpointer p, log_hook_detail detail) {
	estk_data *args = (estk_data *) p;
	gchar *message = NULL;
	message = g_strdup_printf(_("Est. deconv kernel (%s)"), args->psftype==PSF_BLIND ? _("blind") :
															args->psftype==PSF_STARS ? _("from stars") :
															/* args->psftype==PSF_MANUAL ? */ _("manual"));
	return message;
}

gchar *deconvolve_log_hook(gpointer p, log_hook_detail detail) {
	estk_data *args = (estk_data *) p;
	gchar *msg = NULL;
	if (detail == DETAILED) {
		switch (args->nonblindtype) {
			case DECONV_SB:;
				msg = g_strdup_printf(_("Split Bregman deconvolution: alpha=%.3f, iters=%d"),
									args->alpha, args->finaliters);
				break;
			case DECONV_RL:;
				gchar *ss_string = args->rl_method == RL_MULT ? g_strdup("") : g_strdup_printf(_(", step size=%.3e"), args->stepsize);
				msg = g_strdup_printf(_("%s Richardson-Lucy deconvolution: alpha=%.3f, iters=%d, %s regularization%s"),
									args->rl_method == RL_MULT ? _("Multiplicative") : _("Gradient descent"),
									args->alpha, args->finaliters,
									(args->regtype == REG_TV_GRAD || args->regtype == REG_TV_MULT) ? _("total variation") :
											(args->regtype == REG_FH_GRAD || args->regtype == REG_FH_MULT) ? _("Frobenius of Hessian") : _("No"),
									  ss_string);
				g_free(ss_string);
				break;
			case DECONV_WIENER:;
				msg = g_strdup_printf(_("Wiener deconvolution: alpha=%.3f"),
									args->alpha);
				break;
			default:
				break;
		}
	} else {
		switch (args->nonblindtype) {
			case DECONV_SB:;
				msg = g_strdup_printf(_("SB deconv: alpha=%.3f, iters=%d"),
									args->alpha, args->finaliters);
				break;
			case DECONV_RL:;
				gchar *ss_string = args->rl_method == RL_MULT ? g_strdup("") : g_strdup_printf(_(", step size=%.2e"), args->stepsize);
				msg = g_strdup_printf(_("%s RL deconv: alpha=%.2f, iters=%d, %s reg%s"),
									args->rl_method == RL_MULT ? _("Mult.") : _("GD"),
									args->alpha, args->finaliters,
									(args->regtype == REG_TV_GRAD || args->regtype == REG_TV_MULT) ? _("TV") :
											(args->regtype == REG_FH_GRAD || args->regtype == REG_FH_MULT) ? _("FoH") : _("no"),
									ss_string);
				g_free(ss_string);
				break;
			case DECONV_WIENER:;
				msg = g_strdup_printf(_("Wiener deconv: alpha=%.3f"),
									args->alpha);
				break;
			default:
				break;
		}
	}
	return msg;
}

gpointer estimate_only(gpointer p) {
	gui_iface.lock_roi_mutex();
	estk_data *args = (estk_data *) p;
	int retval = 0;
	if (!args) {
		retval = 1;
		goto ENDEST;
	}

	g_rw_lock_reader_lock(&com.stars_lock);
	gboolean have_stars_est = (com.stars && com.stars[0]);
	g_rw_lock_reader_unlock(&com.stars_lock);

	if (args->psftype == PSF_STARS && !have_stars_est) {
		// User wants PSF from stars but has not selected any stars
		siril_log_message(_("No stars detected. Finding suitable non-saturated stars...\n"));
		star_finder_params sfpar;
		memcpy(&sfpar, &com.pref.starfinder_conf, sizeof(star_finder_params));
		sfpar.min_A = 0.07;
		sfpar.max_A = 0.7;
		sfpar.profile = PSF_MOFFAT_BFREE;
		image *input_image = calloc(1, sizeof(image));
		input_image->fit = args->fit;
		input_image->from_seq = NULL;
		input_image->index_in_seq = -1;

		int nb_stars;
		int chan = args->fit->naxes[2] > 1 ? 1 : 0; // G channel for color, mono channel for mono
		psf_star **detected = peaker(input_image, chan, &sfpar, &nb_stars, NULL, FALSE, FALSE, MAX_STARS, com.pref.starfinder_conf.profile, com.max_thread);
		free(input_image);
		if (!detected || nb_stars == 0) {
			siril_log_error(_("No suitable stars detectable in this image. Aborting..."));
			free_fitted_stars(detected);   // no-op on NULL; frees an empty array
			retval = 1;
			goto ENDEST;
		}
		replace_com_stars(detected);       // installs + frees any prior list, atomically
		args->stars_need_clearing = TRUE;
		siril_log_message(_("Found %d suitably bright, non-saturated stars.\n"), nb_stars);

		// Calculate parameters for struct
		int i = 0;
		double FWHMx = 0.0, FWHMy = 0.0, beta = 0.0, angle = 0.0;
		int n = 0;
		g_rw_lock_reader_lock(&com.stars_lock);
		while (com.stars[i]) {
			double fwhmx, fwhmy;
			char *unit;
			get_fwhm_as_arcsec_if_possible(com.stars[i], &fwhmx, &fwhmy, &unit);
			if (!com.stars[i]->has_saturated) {
				FWHMx += fwhmx;
				beta += com.stars[i]->beta;
				FWHMy += fwhmy;
				angle += com.stars[i]->angle;
				n++;
			}
			i++;
		}
		g_rw_lock_reader_unlock(&com.stars_lock);
		if (n > 0) {
			args->psf_fwhm = (float) FWHMx / (float) n;
			FWHMy = (float) FWHMy / (float) n;
			args->psf_beta = (float) beta / (float) n;
			args->psf_ratio = args->symkern ? 1.f : args->psf_fwhm / FWHMy;
			args->psf_angle = (float) angle / (float) n;
		}

		if (args->recalc_ks && args->ks < (int)(args->psf_fwhm * 4.f)) {
			int newks = (int)(args->psf_fwhm * 4.f);
			if (!(newks%2))
				newks++;
			args->ks = newks;
			siril_log_message(_("Kernel size not large enough to fit PSF generated from detected stars. Increasing kernel size to %d. To override, specify kernel size using the -ks= option.\n"), newks);
		} else if (args->ks < (int)(args->psf_fwhm * 4.f)) {
			int recc_ks = (int)(args->psf_fwhm * 4.f);
				if (!(recc_ks%2))
					recc_ks++;
			siril_log_warning(_("Warning: PSF generated from the stars detected in this image appears to be too big for the specified kernel size. Recommend increasing kernel size to %d.\n"), recc_ks);
		}
	}

	args->nchans = args->fit->naxes[2];
	com.fftw_max_thread = com.pref.fftw_conf.multithreaded ? com.max_thread : 1;
	set_wisdom_file();
	if (args->psftype == PSF_BLIND) {
		if (fftwf_import_wisdom_from_filename(com.pref.fftw_conf.wisdom_file) == 1) {
			siril_log_message(_("Siril FFT wisdom imported successfully...\n"));
		} else if (fftwf_import_system_wisdom() == 1) {
			siril_log_message(_("System FFT wisdom imported successfully...\n"));
		} else {
			siril_log_message(_("No FFT wisdom found to import...\n"));
		}
	}
	args->ndata = args->fit->rx * args->fit->ry * args->fit->naxes[2];
	args->fdata = malloc(args->ndata * sizeof(float));
	if (args->fit->type == DATA_FLOAT)
		memcpy(args->fdata, args->fit->fdata, args->ndata * sizeof(float));
	else {
		float invnorm = 1.f / USHRT_MAX_SINGLE;
		for (size_t i = 0 ; i < args->ndata ; i++) {
			args->fdata[i] = (float) args->fit->data[i] * invnorm;
		}
	}

	gui_iface.set_progress(PROGRESS_PULSATE, _("Starting PSF computation..."));
	START_TIMER;
	retval = get_kernel(args);
	END_TIMER;
	if (args->psftype == PSF_BLIND) {
		if (fftwf_export_wisdom_to_filename(com.pref.fftw_conf.wisdom_file) == 1) {
			siril_log_message(_("Siril FFT wisdom updated successfully...\n"));
		} else {
			siril_log_warning(_("Siril FFT wisdom update failed...\n"));
		}
	}
	if (!retval)
		siril_log_info(_("Deconvolution PSF generated.\n"));
ENDEST:
	if (args && args->stars_need_clearing) {
		clear_stars_list(FALSE);
		args->stars_need_clearing = FALSE;
	}
	if(!retval && args && args->save_after) {
		save_kernel(args->savepsf_filename, args);
		free(args->savepsf_filename);
		args->savepsf_filename = NULL;
		args->save_after = FALSE;
	}

	// Set global variable so GUI idle functions can switch radio button to "Previous"
	if (!retval) {
		next_psf_is_previous = (args->psftype == PSF_BLIND || args->psftype == PSF_STARS) ? TRUE : FALSE;
	}

	// Free fdata here as it was allocated locally
	if (args && args->fdata) {
		free(args->fdata);
		args->fdata = NULL;
	}

	gui_iface.unlock_roi_mutex();
	return GINT_TO_POINTER(retval);
}

gpointer deconvolve(gpointer p) {
	gui_iface.lock_roi_mutex(); // Prevent the ROI change / clear callbacks running until we are
	// done, in order not to have the_fit changed under us
	estk_data *args = (estk_data *) p;
	if (!args) {
		gui_iface.unlock_roi_mutex();
		return GINT_TO_POINTER(1);
	}

	struct timeval t_start, t_end;
	gboolean stars_need_clearing = FALSE;
	check_orientation(args);
	if (sequence_is_running == 0)
		gui_function(DrawPSF, NULL);
	args->nchans = args->fit->naxes[2];
	args->rx = args->fit->rx;
	args->ry = args->fit->ry;
	int retval = 0;
	if (args->psftype == PSF_PREVIOUS && ((!com.kernel) || com.kernelsize == 0)) {
	// Refuse to process the image using previous PSF if there is no previous PSF defined
		siril_log_error(_("Error: trying to use previous PSF but no PSF has been generated. Aborting...\n"));
		retval = 1;
		goto ENDDECONV;
	}
	g_rw_lock_reader_lock(&com.stars_lock);
	gboolean have_stars_deconv = (com.stars && com.stars[0]);
	g_rw_lock_reader_unlock(&com.stars_lock);

	if (args->psftype == PSF_STARS && !have_stars_deconv) {
		// User wants PSF from stars but has not selected any stars
		siril_log_message(_("No stars detected. Finding suitable non-saturated stars...\n"));
		star_finder_params sfpar;
		memcpy(&sfpar, &com.pref.starfinder_conf, sizeof(star_finder_params));
		sfpar.min_A = 0.07;
		sfpar.max_A = 0.7;
		sfpar.profile = PSF_MOFFAT_BFREE;
		image *input_image = calloc(1, sizeof(image));
		input_image->fit = args->fit;
		input_image->from_seq = NULL;
		input_image->index_in_seq = -1;

		int nb_stars;
		int chan = args->fit->naxes[2] > 1 ? 1 : 0; // G channel for color, mono channel for mono
		psf_star **detected = peaker(input_image, chan, &sfpar, &nb_stars, NULL, FALSE, FALSE, MAX_STARS, com.pref.starfinder_conf.profile, com.max_thread);
		free(input_image);
		if (!detected || nb_stars == 0) {
			siril_log_error(_("No suitable stars detectable in this image. Aborting..."));
			free_fitted_stars(detected);   // no-op on NULL; frees an empty array
			retval = 1;
			goto ENDDECONV;
		}
		replace_com_stars(detected);       // installs + frees any prior list, atomically
		stars_need_clearing = TRUE;
	}
	com.fftw_max_thread = com.pref.fftw_conf.multithreaded ? com.max_thread : 1;

	gui_iface.set_busy(TRUE);
	set_wisdom_file();
	if (fftwf_import_wisdom_from_filename(com.pref.fftw_conf.wisdom_file) == 1) {
		if (sequence_is_running == 0)
			siril_log_message(_("Siril FFT wisdom imported successfully...\n"));
	} else if (fftwf_import_system_wisdom() == 1) {
		if (sequence_is_running == 0)
			siril_log_message(_("System FFT wisdom imported successfully...\n"));
	} else {
		if (sequence_is_running == 0)
			siril_log_message(_("No FFT wisdom found to import...\n"));
	}
	if (args->fit == gfit)
		if (!com.script && !com.headless && !args->previewing)
			undo_save_state(gfit, _("Deconvolution"));
	args->ndata = args->fit->rx * args->fit->ry * args->fit->naxes[2];
	args->fdata = malloc(args->ndata * sizeof(float));
	if (args->fit->type == DATA_FLOAT)
		memcpy(args->fdata, args->fit->fdata, args->ndata * sizeof(float));
	else {
		float invnorm = 1.f / USHRT_MAX_SINGLE;
		for (size_t i = 0 ; i < args->ndata ; i++) {
			args->fdata[i] = (float) args->fit->data[i] * invnorm;
		}
	}

	// Get the kernel
	if (args->psftype != PSF_PREVIOUS) {
		if (sequence_is_running == 0)
			gui_iface.set_progress(PROGRESS_PULSATE, _("Starting PSF estimation..."));
		if (get_kernel(args)) {
			retval = 1;
			goto ENDDECONV;
		}
	}
	if (!com.kernel || psf_is_too_large(args)) {
		retval = 1;
		goto ENDDECONV;
	}
	if (args->psftype == PSF_PREVIOUS)	// it may have one channel or three
		args->kchans = com.kernelchannels;
	/* The kernel is settled and matches this fit's orientation (get_kernel
	 * sets kernelorientation from it; check_orientation flipped an inherited
	 * one at the top).  Stash it here — the one point every psftype passes
	 * through — so the serializer has the PSF the pixels were actually made
	 * with rather than the name of a way to look for one. */
	stash_effective_kernel(args);

	next_psf_is_previous = (args->psftype == PSF_BLIND || args->psftype == PSF_STARS) ? TRUE : FALSE;

	float *yuvdata = NULL;
	int threads = 1;
	if (args->fit->naxes[2] == 3 && com.kernelchannels == 1) {
		// Convert the fit to XYZ and only deconvolve Y
		int npixels = args->fit->rx * args->fit->ry;
		yuvdata = malloc(npixels * args->fit->naxes[2] * sizeof(float));
#ifdef _OPENMP
		threads = sequence_is_running ? 1 : com.max_thread;
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
		for (int i = 0 ; i < npixels ; i++) {
			rgb_to_yuvf(args->fdata[i], args->fdata[i + npixels], args->fdata[i + 2 * npixels], &yuvdata[i], &yuvdata[i + npixels], &yuvdata[i + 2 * npixels]);
		}
		args->nchans = 1;
		free(args->fdata);
		args->fdata = yuvdata; // fdata now points to the Y part of yuvdata
	}

	if (processing_should_continue() || sequence_is_running == 1) {
		if (sequence_is_running == 0)
			gui_iface.set_progress(0, _("Starting non-blind deconvolution..."));
		gettimeofday(&t_start, NULL);
		// Non-blind deconvolution stage
		switch (args->nonblindtype) {
			case DECONV_SB:
				split_bregman(args->fdata, args->rx, args->ry, args->nchans, com.kernel, args->ks, args->kchans, args->alpha, args->finaliters, com.fftw_max_thread);
				break;
			case DECONV_RL:
				if (args->rl_method == RL_MULT) {
					if (args->regtype == REG_TV_GRAD)
						args->regtype = REG_TV_MULT;
					else if (args->regtype == REG_FH_GRAD)
						args->regtype = REG_FH_MULT;
					else args->regtype = REG_NONE_MULT;
				}
				if (args->ks < com.pref.fftw_conf.fft_cutoff)
					naive_richardson_lucy(args->fdata, args->rx,args->ry, args->nchans, com.kernel, args->ks, args->kchans, args->alpha, args->finaliters, args->stopcriterion, com.fftw_max_thread, args->regtype, args->stepsize, args->stopcriterion_active);
				else
					fft_richardson_lucy(args->fdata, args->rx,args->ry, args->nchans, com.kernel, args->ks, args->kchans, args->alpha, args->finaliters, args->stopcriterion, com.fftw_max_thread, args->regtype, args->stepsize, args->stopcriterion_active);

				break;
			case DECONV_WIENER:
				wienerdec(args->fdata, args->rx, args->ry, args->nchans, com.kernel, args->ks, args->kchans, args->alpha, com.fftw_max_thread);
				break;
		}
		gettimeofday(&t_end, NULL);
		if (sequence_is_running == 0) {
			show_time(t_start, t_end);
		}
	}

	if (args->fit->naxes[2] == 3 && com.kernelchannels == 1) {
		// Put things back as they were
		int npixels = args->fit->rx * args->fit->ry;
		args->nchans = 3;
		args->fdata = malloc(npixels * args->nchans * sizeof(float));
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
		for (int i = 0 ; i < npixels ; i++) {
			yuv_to_rgbf(yuvdata[i], yuvdata[i + npixels], yuvdata[i + 2 * npixels], &args->fdata[i], &args->fdata[i + npixels], &args->fdata[i + 2 * npixels]);
		}
		free(yuvdata);
	}

	// Update the fit with the result
	if (processing_should_continue()) {
		if (args->fit->type == DATA_FLOAT) {
			memcpy(args->fit->fdata, args->fdata, args->ndata * sizeof(float));
			if (!args->out_depth)
				args->out_depth = com.pref.force_16bit ? 16 : 32;
			if (args->out_depth == 16)
				fit_replace_buffer(args->fit, float_buffer_to_ushort(args->fit->fdata, args->ndata), DATA_USHORT);
			else invalidate_stats_from_fit(args->fit);
		} else {
			for (size_t i = 0 ; i < args->ndata ; i++) {
				args->fit->data[i] = roundf_to_WORD(args->fdata[i] * USHRT_MAX_SINGLE);
			}
			invalidate_stats_from_fit(args->fit);
		}
	}

ENDDECONV:
	// Do not free the PSF here as it is populated into com.kernel
	if (fftwf_export_wisdom_to_filename(com.pref.fftw_conf.wisdom_file) == 1) {
		if (sequence_is_running == 0)
			siril_log_message(_("Siril FFT wisdom updated successfully...\n"));
	} else {
		if (sequence_is_running == 0)
			siril_log_warning(_("Siril FFT wisdom update failed...\n"));
	}
	if (stars_need_clearing) {
		clear_stars_list(TRUE);
		stars_need_clearing = FALSE;
	}

	// Free fdata as it was allocated locally for the operation
	if (args && args->fdata) {
		free(args->fdata);
		args->fdata = NULL;
	}

	gui_iface.unlock_roi_mutex();

	return GINT_TO_POINTER(retval);
}

///////// ****** IMAGE PROCESSING   ****** //////////

/* Wrapper hooks for deconvolution.
 *
 * `args->user` is an estk_data whose `->fit` pointer is pre-bound at
 * process_deconvolve() time (always gfit).  The worker's
 * image_hook contract is "operate on the `fit` parameter, not on the
 * global gfit" — necessary for the upcoming swap refactor where the
 * worker passes a private copy of gfit and installs the result later
 * under a brief writer-lock window.  Plumb the parameter through by
 * temporarily retargeting data->fit around the call. */
int deconvolve_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	estk_data *data = (estk_data *)args->user;
	fits *saved = data->fit;
	data->fit = fit;
	gpointer ret = deconvolve(data);
	data->fit = saved;
	return GPOINTER_TO_INT(ret);
}

int estimate_only_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	estk_data *data = (estk_data *)args->user;
	fits *saved = data->fit;
	data->fit = fit;
	gpointer ret = estimate_only(data);
	data->fit = saved;
	return GPOINTER_TO_INT(ret);
}

///////// ****** SEQUENCE PROCESSING ****** //////////

static int deconvolution_compute_mem_limits(struct generic_seq_args *seqargs, gboolean for_writer) {
// TODO: this should probably be revisited since the change to chunked processing, as it should now never exceed available memory.
// A factor of 2-3 is probably still a good idea to allow for a temporary copy and some working data though.

// The deconvolution routines use FFTW which optimises its planning on the basis of the virtual
// memory model and available threads. It is therefore pragmatic to allow FFTW to optimise itself
// and run the sequence sequentially rather than in parallel. The memory hook therefore only checks
// that at least one image can be processed.
	deconvolution_sequence_data *data = (deconvolution_sequence_data *) seqargs->user;

// Allocations table
// Assume kernel size is small c/w image size
// All: allocate float whc (fdata)
// Color images - allocate float whc (xyzdata) but then free fdata
// c == 1 when passed to deconvolve.cpp
// Allocate float wh (img_t<float> f)
// Wiener: 8 x wh (3 x complex float buffers) + 1 x complex buffer used by fftw as the transform is not in-place
// RL (FFT): 13 x wh (4 x complex float buffers, 3 x float buffers) + 1 x complex buffer used by fftw as the transform is not in-place
// RL (naive): 6 x wh (6 x float buffers)
// SB: 16 x wh (!) (6 x complex float buffers + 3 x float buffers) + 1 x complex buffer used by fftw as the transform is not in-place
	unsigned int MB_per_image, MB_avail;
	int limit = compute_nb_images_fit_memory(seqargs->seq, 1.0, FALSE, &MB_per_image, NULL, &MB_avail);
	if (limit > 0) {
		int is_float = get_data_type(seqargs->seq->bitpix) == DATA_FLOAT;
		int float_multiplier = (is_float) ? 1 : 2;
		int MB_per_float_image = MB_per_image * float_multiplier;
		int required = MB_per_float_image * 2;
		int MB_per_float_chan = float_multiplier * ceil((double)MB_per_image / seqargs->seq->nb_layers);
		if (data->deconv_data->nonblindtype == DECONV_SB) {
			required += MB_per_float_chan * 16;
		} else if (data->deconv_data->nonblindtype == DECONV_RL) {
			if (data->deconv_data->ks < com.pref.fftw_conf.fft_cutoff) {
				required += MB_per_float_chan * 6; // Naive deconvolution
			} else {
				required += MB_per_float_chan * 13; // FFT deconvolution
			}
		} else if (data->deconv_data->nonblindtype == DECONV_WIENER) {
			required += MB_per_float_chan * 8;
		}
		limit = MB_avail / required;
	}
	// Limit to 1 image at a time anyway, to support FFTW planning optimizations
	limit = (limit >= 1 ? 1 : 0);
	return limit;
}

int deconvolution_finalize_hook(struct generic_seq_args *seqargs) {
	deconvolution_sequence_data *data = (deconvolution_sequence_data *) seqargs->user;
	estk_data *args = data->deconv_data;
	int retval = seq_finalize_hook(seqargs);

	// If we are finalizing, we may want to restore oldpsftype to the struct?
	// But the struct is about to be destroyed.
	// We do however need to reset psftype if it was modified for the loop.
	if (args) args->psftype = args->oldpsftype;

	// Whether allocated for a command or by the GUI, we own deconv_data here
	// (data itself is always valid - it's dereferenced above). The previous
	// 'else if (data && ...)' tested data for NULL after already dereferencing
	// it, and both branches did the same thing.
	if (data->deconv_data)
		data->deconv_data->destroy_fn(data->deconv_data);

	free(data);
	gui_iface.set_progress(PROGRESS_RESET, PROGRESS_TEXT_RESET);

	sequence_is_running = 0;
	return retval;
}

int deconvolution_image_hook(struct generic_seq_args *seqargs, int o, int i, fits *fit, rectangle *_, int threads) {
	deconvolution_sequence_data *data = (deconvolution_sequence_data *) seqargs->user;
	estk_data *args = data->deconv_data;
	int ret = 0;
	args->fit = fit;
	ret = GPOINTER_TO_INT(deconvolve(args));
	args->fit = gfit; // Prevent bad things happening if fit is freed and we then try to do things with fit
	args->oldpsftype = args->psftype; // Need to store the previous psf type so we can restore
	// it later and avoid inconsistency between the GTK widget and the parameter.
	args->psftype = PSF_PREVIOUS; // For all but the first image in the sequence we will reuse the kernel calculated for the first image.

	return ret;
}

int deconvolution_prepare_hook(struct generic_seq_args *seqargs) {
	deconvolution_sequence_data *data = (deconvolution_sequence_data *) seqargs->user;
	estk_data *args = data->deconv_data;

	gui_iface.set_progress(0, _("Deconvolution. Processing sequence..."));
	remove_prefixed_sequence_files(seqargs->seq, seqargs->new_seq_prefix);
	remove_prefixed_star_files(seqargs->seq, seqargs->new_seq_prefix);
	if (args->psftype == 4 && ((!com.kernel) || com.kernelsize == 0)) {
	// Refuse to process the sequence using previous PSF if there is no previous PSF defined
		siril_log_error(_("Error: trying to use previous PSF but no PSF has been generated. Aborting...\n"));
		return 1;
	}
	int retval = 0;
	g_assert(seqargs->has_output); // don't call this hook otherwise
	if (seqargs->force_ser_output || (seqargs->seq->type == SEQ_SER && !seqargs->force_fitseq_output)) {
		gchar *dest;
		const char *ptr = strrchr(seqargs->seq->seqname, G_DIR_SEPARATOR);
		if (ptr)
			dest = g_strdup_printf("%s%s.ser", seqargs->new_seq_prefix, ptr + 1);
		else dest = g_strdup_printf("%s%s.ser", seqargs->new_seq_prefix, seqargs->seq->seqname);

		seqargs->new_ser = calloc(1, sizeof(struct ser_struct));
		if (ser_create_file(dest, seqargs->new_ser, TRUE, seqargs->seq->ser_file)) {
			free(seqargs->new_ser);
			seqargs->new_ser = NULL;
			retval = 1;
		}
		g_free(dest);
	}
	else if (seqargs->force_fitseq_output || (seqargs->seq->type == SEQ_FITSEQ && !seqargs->force_ser_output)) {
		gchar *dest;
		const char *ptr = strrchr(seqargs->seq->seqname, G_DIR_SEPARATOR);
		if (ptr)
			dest = g_strdup_printf("%s%s%s", seqargs->new_seq_prefix, ptr + 1, com.pref.ext);
		else dest = g_strdup_printf("%s%s%s", seqargs->new_seq_prefix, seqargs->seq->seqname, com.pref.ext);

		seqargs->new_fitseq = calloc(1, sizeof(fitseq));
		if (fitseq_create_file(dest, seqargs->new_fitseq, seqargs->nb_filtered_images)) {
			free(seqargs->new_fitseq);
			seqargs->new_fitseq = NULL;
			retval = 1;
		}
		g_free(dest);
	}
	else return 0;
	if (!retval)
		retval = seq_prepare_writer(seqargs);
	return retval;
}

void apply_deconvolve_to_sequence(struct deconvolution_sequence_data *seqdata) {
	sequence_is_running = 1;
	struct generic_seq_args *seqargs = create_default_seqargs(seqdata->seq);
	seqargs->seq = seqdata->seq;
	seqargs->filtering_criterion = seq_filter_included;
	seqargs->nb_filtered_images = seqdata->seq->selnum;
	seqargs->compute_mem_limits_hook = deconvolution_compute_mem_limits;
	seqargs->prepare_hook = deconvolution_prepare_hook;
	seqargs->finalize_hook = deconvolution_finalize_hook;
	seqargs->image_hook = deconvolution_image_hook;
	seqargs->description = _("Deconvolution");
	seqargs->has_output = TRUE;
	seqargs->output_type = get_data_type(seqargs->seq->bitpix);
	seqargs->new_seq_prefix = strdup(seqdata->seqEntry);
	seqargs->load_new_sequence = TRUE;
	seqargs->user = seqdata;

	if (!start_in_new_thread(generic_sequence_worker, seqargs)) {
		free(seqdata->seqEntry);
		if (seqdata->deconv_data) seqdata->deconv_data->destroy_fn(seqdata->deconv_data);
		free(seqdata);
		free_generic_seq_args(seqargs, TRUE);
	}
}

gpointer deconvolve_sequence_command(gpointer p, sequence* seqname) {
	deconvolution_sequence_data* seqargs = calloc(1, sizeof(deconvolution_sequence_data));
	seqargs->seqEntry = strdup("dec_");
	seqargs->seq = seqname;
	seqargs->from_command = TRUE;

	if (p != NULL) {
		estk_data *command_data = (estk_data *) p;
		// We can directly use the passed data
		seqargs->deconv_data = command_data;
		// But verify if we need to copy? Usually command_data is allocated for this command.
		// If generic_worker destroys user data, we are good.
	} else {
		// Should not happen for command line usually, but if so:
		seqargs->deconv_data = alloc_estk_data();
		if (!seqargs->deconv_data) {
			PRINT_ALLOC_ERR;
			free(seqargs->seqEntry);
			free(seqargs);
			return GINT_TO_POINTER(1);
		}
		reset_conv_args(seqargs->deconv_data);
	}

	apply_deconvolve_to_sequence(seqargs);
	return GINT_TO_POINTER(0);
}
