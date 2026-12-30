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
 * result, never re-run the estimator.
 *
 * A PSF that varies across the image is thousands of kernels, but they are all
 * computed from a small model: this is what is recorded with the kernel, which
 * is then their average. */
orientation_t get_imageorientation(fits *fit);

static void stash_effective_kernel(estk_data *args, const float *kernel, const psf_field *field) {
	const int ks = args->ks, kc = args->kchans;
	const size_t n = (size_t)ks * ks * kc;
	float *copy = malloc(n * sizeof(float));
	if (!copy)
		return;
	memcpy(copy, kernel, n * sizeof(float));
	free(args->eff_kernel);
	args->eff_kernel = copy;
	args->eff_ks = ks;
	args->eff_kchans = kc;
	args->eff_orientation = get_imageorientation(args->fit);
	free(args->eff_field);
	args->eff_field = psf_field_export(field, &args->eff_field_size);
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
		if (p->eff_field) {
			b64 = g_base64_encode((const guchar *)p->eff_field, p->eff_field_size * sizeof(double));
			nde_kv_add_str(kv, "field", b64);
			g_free(b64);
		}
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
	nde_kv_add_int(kv, "independent_channels", p->independent_channels);
	nde_kv_add_int(kv, "auto_alpha", p->auto_alpha);
	nde_kv_add_float(kv, "noise_threshold", p->noise_threshold);
	nde_kv_add_int(kv, "keep_flux", p->keep_flux);
	nde_kv_add_int(kv, "protect_stars", p->protect_stars);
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
	/* Replay consumes the stashed kernel; it never runs an estimator. */
	p->psftype = PSF_PREVIOUS;
	b64 = nde_kv_get_str(kv, "field");
	if (b64) {
		bytes = g_base64_decode(b64, &len);
		p->eff_field = (double *)bytes;
		p->eff_field_size = len / sizeof(double);
		/* Without the field the average PSF would be used silently */
		psf_field *field = len % sizeof(double) ? NULL : psf_field_import(p->eff_field, p->eff_field_size);
		if (!field) {
			g_hash_table_unref(kv);
			free_estk_data(p);
			return NULL;
		}
		psf_field_unref(field);
	}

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
	if (nde_kv_get_int(kv, "independent_channels", &i)) p->independent_channels = i != 0;
	if (nde_kv_get_int(kv, "auto_alpha", &i))           p->auto_alpha = i != 0;
	if (nde_kv_get_float(kv, "noise_threshold", &f))    p->noise_threshold = f;
	if (nde_kv_get_int(kv, "keep_flux", &i))            p->keep_flux = i != 0;
	if (nde_kv_get_int(kv, "protect_stars", &i))        p->protect_stars = i != 0;
	if (version < 2) {
		/* Before the overhaul of deconvolution: the list of regularizations had
		 * another order, a PSF with one channel meant the luminance, and the
		 * stopping criterion was another quantity. */
		static const regtype_t regtypes[] = { REG_TV_GRAD, REG_FH_GRAD, REG_NONE_GRAD, REG_TV_MULT, REG_FH_MULT, REG_NONE_MULT };
		p->regtype = (guint)p->regtype < G_N_ELEMENTS(regtypes) ? regtypes[p->regtype] : REG_NONE_GRAD;
		p->independent_channels = kc == 3;
		p->stopcriterion_active = 0;
	}
	if (nde_kv_get_int(kv, "profile", &i))              p->profile = (profile_t)i;
	if (nde_kv_get_float(kv, "psf_fwhm", &f))           p->psf_fwhm = f;
	if (nde_kv_get_float(kv, "psf_beta", &f))           p->psf_beta = f;
	if (nde_kv_get_float(kv, "psf_angle", &f))          p->psf_angle = f;
	if (nde_kv_get_float(kv, "psf_ratio", &f))          p->psf_ratio = f;
	g_hash_table_unref(kv);
	return p;
}

static gchar *deconvolve_check(gconstpointer user) {
	const estk_data *d = user;
	if (!isfinite(d->alpha) || d->alpha < 0.f)
		return g_strdup(_("Error in alpha parameter: must be between 0.001 and 1e5, aborting."));
	if (d->finaliters < 1 || d->finaliters > 100000)
		return g_strdup(_("Error in iterations parameter: must be between 1 and 1e5, aborting."));
	if (!(d->stopcriterion >= 0.f && d->stopcriterion <= 100.f))
		return g_strdup(_("Error in stop parameter: must be between 0 and 100, aborting."));
	if (!(d->stepsize >= 0.f && d->stepsize <= 1.f))
		return g_strdup(_("Error in step size parameter: must be between 0 and 1, aborting."));
	if (!(d->noise_threshold >= 0.f && d->noise_threshold <= 10.f))
		return g_strdup(_("Error in sigma parameter: must be between 0 and 10, aborting."));
	return NULL;
}

// Orientation of com.kernel, kept between the commands that make the PSF and those that use it
static orientation_t kernel_orientation = BOTTOM_UP;
// If the PSF in com.kernel varies across the image: the PSF for each position, com.kernel being the average.
// Protected by com.mutex
static psf_field *kernel_field = NULL;

/* replay_pre: install the recorded PSF where the hook looks for one.  It stays
 * live afterwards, exactly as a makepsf run would have left it — the same
 * bargain synthstar strikes with com.stars. */
static int deconvolve_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)kv;
	estk_data *p = user;
	if (!p->eff_kernel || p->eff_ks < 1 || p->eff_kchans < 1)
		return 1;
	const size_t n = (size_t)p->eff_ks * p->eff_ks * p->eff_kchans;
	float *k = malloc(n * sizeof(float));
	if (!k)
		return 1;
	memcpy(k, p->eff_kernel, n * sizeof(float));
	psf_field *field = p->eff_field ? psf_field_import(p->eff_field, p->eff_field_size) : NULL;
	if (p->eff_field && !field) {
		free(k);
		return 1;
	}
	/* The recorded PSF has the orientation the image had. Unless the image
	 * says that this changed, it must not be flipped. */
	orientation_t orientation = p->eff_orientation == TOP_DOWN ? TOP_DOWN : BOTTOM_UP;
	if (target && target->keywords.row_order[0] == '\0')
		orientation = get_imageorientation(target);
	reset_conv_kernel();
	g_mutex_lock(&com.mutex);
	com.kernel = k;
	com.kernelsize = (unsigned)p->eff_ks;
	com.kernelchannels = (unsigned)p->eff_kchans;
	kernel_orientation = orientation;
	kernel_field = field;
	g_mutex_unlock(&com.mutex);
	return 0;
}

/* Op descriptors. estimate_only is measurement-only (one descriptor, the
 * blind/stars/manual variants are description overrides at their sites). */
const op_descriptor op_desc_deconvolve = {
	.id = "filters.deconvolve", .version = 2,
	.image_hook = deconvolve_image_hook,
	.log_hook = deconvolve_log_hook,
	.description = N_("Deconvolution"),
	.mem_ratio = 4.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = deconvolve_serialize, .deserialize = deconvolve_deserialize,
	.check = deconvolve_check,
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

gboolean aperture_warning_given = FALSE;
gboolean bad_load = FALSE;
gboolean next_psf_is_previous = FALSE;
int sequence_is_running;

void free_estk_data(void *p) {
	estk_data *data = (estk_data*) p;
	free(data->savepsf_filename);
	free(data->eff_kernel);
	free(data->eff_field);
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
			result = BOTTOM_UP; // the default when there is no ROWORDER keyword
		}
	} else {
		result = BOTTOM_UP;
	}
	return result;
}

void reset_conv_args(estk_data* args) {
	siril_log_debug("Resetting deconvolution args\n");

	// Basic image and kernel parameters
	args->savepsf_filename = NULL;
	args->save_after = FALSE;
	args->recalc_ks = TRUE;
	args->varying_psf = FALSE;
	args->independent_channels = TRUE;
	args->psftype = PSF_BLIND;
	args->fit = gfit;
	args->fdata = NULL;
	args->rx = 0;
	args->ry = 0;
	args->ks = 15;
	if (!com.kernel)
		args->kchans = 1;

	// Process parameters
	args->blindtype = BLIND_L0;

	// l0 Descent Kernel Estimation parameters
	args->lambda = 1.f / 1000.f;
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
	args->intermediatedeconvolutionweight = 1000.f;
	args->finaldeconvolutionweight = 1000.f;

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

	// Non-blind deconvolution parameters, for star fields. The dialog and parse_deconvolve()
	// have others for the other methods
	args->nonblindtype = DECONV_RL;
	args->finaliters = 30;
	args->alpha = 1.f / 1000.f;
	args->auto_alpha = TRUE;
	args->stopcriterion = 0.15f;
	args->stopcriterion_active = TRUE;
	args->rl_method = RL_MULT;
	args->stepsize = 0.001f;
	args->regtype = REG_WAVELET_GRAD;
	args->noise_threshold = 2.5f;
	args->keep_flux = FALSE;
	args->protect_stars = TRUE;
}

void reset_conv_kernel() {
	g_mutex_lock(&com.mutex);
	if (com.kernel != NULL) {
		free(com.kernel);
		com.kernel = NULL;
		com.kernelchannels = 1;
		com.kernelsize = 0;
	}
	psf_field_unref(kernel_field);
	kernel_field = NULL;
	g_mutex_unlock(&com.mutex);
}

gboolean previous_psf_is_varying() {
	g_mutex_lock(&com.mutex);
	const gboolean result = com.kernel && kernel_field;
	g_mutex_unlock(&com.mutex);
	return result;
}

/* Flips the PSFs of all channels vertically */
static void flip_kernel(float *kernel, int size, int channels) {
	for (int c = 0; c < channels; c++) {
		float *channel = kernel + (size_t) c * size * size;
		for (int j = 0; j < size / 2; j++) {
			for (int i = 0; i < size; i++) {
				const float tmp = channel[j * size + i];
				channel[j * size + i] = channel[(size - 1 - j) * size + i];
				channel[(size - 1 - j) * size + i] = tmp;
			}
		}
	}
}

/* A PSF can only be normalized, which deconvolution needs, if its sum is positive */
static gboolean kernel_is_valid(const float *kernel, int size, int channels) {
	for (int c = 0; c < channels; c++) {
		double sum = 0.0;
		for (int i = 0; i < size * size; i++)
			sum += kernel[(size_t) c * size * size + i];
		if (!isfinite(sum) || sum <= 1e-9)
			return FALSE;
	}
	return size > 0 && channels > 0;
}

/* Copy of the current PSF: the dialog can free or replace com.kernel at any time. NULL if there is none */
static float *copy_current_kernel(int *size, int *channels) {
	float *copy = NULL;
	g_mutex_lock(&com.mutex);
	*size = com.kernelsize;
	*channels = com.kernelchannels;
	if (com.kernel && com.kernelsize > 0 && com.kernelchannels > 0) {
		const size_t bytes = (size_t) com.kernelsize * com.kernelsize * com.kernelchannels * sizeof(float);
		copy = malloc(bytes);
		if (copy)
			memcpy(copy, com.kernel, bytes);
		else
			PRINT_ALLOC_ERR;
	}
	g_mutex_unlock(&com.mutex);
	return copy;
}

void check_orientation(estk_data *args) {
	const orientation_t orientation = get_imageorientation(args->fit);
	g_mutex_lock(&com.mutex);
	if (com.kernel && orientation != kernel_orientation) {
		flip_kernel(com.kernel, com.kernelsize, com.kernelchannels);
		psf_field_flip(kernel_field);
		kernel_orientation = orientation;
	}
	g_mutex_unlock(&com.mutex);
}

int load_kernel(gchar* filename, estk_data *args) {
	assert(args);
	int retval = 0;
	float *kernel = NULL;
	fits load_fit = { 0 };
	bad_load = FALSE;
	if (args->fit)
		args->nchans = args->fit->naxes[2];
	else
		args->nchans = gfit->naxes[2]; // Fallback if fit not yet set

	const gboolean original_debayer_setting = com.pref.debayer.open_debayer;
	com.pref.debayer.open_debayer = FALSE;
	retval = read_single_image(filename, &load_fit, NULL, FALSE, NULL, FALSE, TRUE, FALSE);
	com.pref.debayer.open_debayer = original_debayer_setting;
	if (retval)
		goto ENDLOAD;

	if (load_fit.rx != load_fit.ry){
		retval = 1;
		siril_log_error(_("Error: PSF file does not contain a square PSF. Cannot load this file.\n"));
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Wrong PSF size"),
				_("PSF file does not contain a square PSF. Cannot load this file."));
		goto ENDLOAD;
	}
	const int orig_size = load_fit.rx;
	int size = orig_size, channels = load_fit.naxes[2];
	if (!(size % 2)) {
		size--;
		siril_log_warning(_("Warning: PSF file is even (%d x %d). PSFs should always be odd. Cropping by 1 pixel in each direction. "
				"This may not produce optimum results.\n"), orig_size, orig_size);
	}

	const size_t npixels = (size_t) size * size, orig_pixels = (size_t) orig_size * orig_size;
	kernel = malloc(npixels * channels * sizeof(float));
	if (!kernel) {
		PRINT_ALLOC_ERR;
		retval = 1;
		goto ENDLOAD;
	}
	for (int c = 0 ; c < channels ; c++) {
		for (int j = 0 ; j < size ; j++) {
			for (int i = 0 ; i < size ; i++) {
				const size_t from = i + j * orig_size + c * orig_pixels;
				kernel[i + j * size + c * npixels] = load_fit.type == DATA_FLOAT ?
						load_fit.fdata[from] : (float) load_fit.data[from] / USHRT_MAX_SINGLE;
			}
		}
	}
	if (!kernel_is_valid(kernel, size, channels)) {
		siril_log_error(_("Error: the PSF is blank or has invalid values. Cannot use it.\n"));
		retval = 1;
		goto ENDLOAD;
	}
	if (channels > args->nchans) { // If we have a color kernel but the open image is mono, log a warning and desaturate the kernel
		siril_log_message(_("The selected PSF is RGB but the loaded image is monochrome. The PSF will be converted to monochrome (luminance).\n"));
		for (size_t i = 0 ; i < npixels ; i++) {
			float val = 0.f;
			for (int c = 0 ; c < channels ; c++)
				val += kernel[i + c * npixels];
			kernel[i] = val / channels;
		}
		channels = 1;
	}
	// PSFs are always BOTTOM_UP when saved. Handle SER orientation issues, if the image orientation is TOP_DOWN we need to match it
	const orientation_t orientation = get_imageorientation(args->fit);
	if (orientation == TOP_DOWN)
		flip_kernel(kernel, size, channels);

	reset_conv_kernel();
	g_mutex_lock(&com.mutex);
	com.kernel = kernel;
	com.kernelsize = size;
	com.kernelchannels = channels;
	kernel_orientation = orientation;
	g_mutex_unlock(&com.mutex);
	kernel = NULL; // now owned by com
	args->kchans = channels;
	args->ks = size;
	gui_function(set_kernel_size_in_gui, NULL);

ENDLOAD:
	bad_load = retval != 0;
	free(kernel);
	clearfits(&load_fit);
	gui_function(DrawPSF, NULL);
	return retval;
}

int save_kernel(gchar* filename, estk_data *args) {
	int retval = 0;
	fits *save_fit = NULL;
	int size, channels;
	// The data of save_fit is freed by clearfits: it needs a copy
	float *copy_kernel = copy_current_kernel(&size, &channels);
	//Check there is a PSF to save
	if (copy_kernel == NULL) {
		siril_log_error(_("Error: no PSF has been computed, nothing to save.\n"));
		return 1;
	}
	if (previous_psf_is_varying())
		siril_log_message(_("The PSF varies across the image: only the average one is saved\n"));

	// Handle SER orientation issues: we always save the kernel in BOTTOM_UP orientation. kernel_orientation
	// does not change as only the copy is flipped.
	if (kernel_orientation == TOP_DOWN)
		flip_kernel(copy_kernel, size, channels);

	if ((retval = new_fit_image_with_data(&save_fit, size, size, channels, DATA_FLOAT, copy_kernel))) {
		siril_log_error(_("Error preparing PSF for save.\n"));
		free(copy_kernel);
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

/* Blind estimate of the PSF: of the luminance of the image, or of each channel. args->fdata holds the image */
static float *blind_kernel(estk_data *args) {
	const int channels = args->kchans, npixels = args->ks * args->ks;
	float *kernel = NULL;
	for (int c = 0; c < channels; c++) {
		estk_data channel = *args; // a channel of the same image. Nothing is owned by the copy
		if (channels > 1) {
			siril_log_message(_("Estimating the PSF of channel #%d...\n"), c);
			channel.nchans = 1;
			channel.fdata = args->fdata + (size_t) c * args->rx * args->ry;
		}
		float *estimate = args->blindtype == BLIND_SI ?
				gf_estimate_kernel(&channel, com.fftw_max_thread) : estimate_kernel(&channel, com.fftw_max_thread);
		if (channels == 1)
			return estimate;
		if (!kernel)
			kernel = malloc((size_t) npixels * channels * sizeof(float));
		float sum = 0.f;
		for (int i = 0; estimate && i < npixels; i++)
			sum += estimate[i];
		if (!estimate || !kernel || sum <= 0.f || (sequence_is_running == 0 && !processing_should_continue())) {
			free(estimate);
			free(kernel);
			return NULL;
		}
		for (int i = 0; i < npixels; i++)
			kernel[c * npixels + i] = estimate[i] / sum;
		free(estimate);
	}
	return kernel;
}

/* Pixels of an image as floats */
static float *copy_pixels(const fits *fit) {
	const size_t ndata = fit->naxes[0] * fit->naxes[1] * fit->naxes[2];
	float *data = malloc(ndata * sizeof(float));
	if (!data) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	if (fit->type == DATA_FLOAT)
		memcpy(data, fit->fdata, ndata * sizeof(float));
	else
		for (size_t i = 0; i < ndata; i++)
			data[i] = fit->data[i] / USHRT_MAX_SINGLE;
	return data;
}

/* PSF from stars that varies across the image. The stars of the whole image are always needed, also for a ROI.
 * If there are not enough of them it is the same PSF everywhere, without a field. Returns the (average) PSF */
static float *varying_kernel_from_stars(estk_data *args, int channels, psf_field **field, orientation_t *orientation) {
	estk_data whole = *args; // owns nothing
	fits copy = { 0 };
	const gboolean roi = args->region != NULL;
	*orientation = get_imageorientation(args->fit);
	if (roi) {
		// the image before the previews, which the region comes from
		fits *image = gui_iface.get_preop_gfit();
		if (!image)
			return NULL;
		const gboolean locked = image == gfit;
		if (locked)
			g_rw_lock_reader_lock(&image->rwlock);
		const int error = copyfits(image, &copy, CP_ALLOC | CP_FORMAT | CP_COPYA, -1);
		if (locked)
			g_rw_lock_reader_unlock(&image->rwlock);
		whole.fdata = error ? NULL : copy_pixels(&copy);
		if (!whole.fdata) {
			clearfits(&copy);
			return NULL;
		}
		whole.fit = &copy;
		whole.rx = copy.rx;
		whole.ry = copy.ry;
	}
	float *kernel = estimate_kernel_from_stars(&whole, channels); // also measures the average star
	if (kernel) {
		float *average = NULL;
		*field = make_psf_field(&whole, channels, &average);
		if (*field) {
			free(kernel);
			kernel = average;
		}
	}
	if (roi) {
		free(whole.fdata);
		clearfits(&copy);
	}
	args->ks = whole.ks;
	args->nb_star_psfs = whole.nb_star_psfs;
	memcpy(args->star_fwhm, whole.star_fwhm, sizeof(args->star_fwhm));
	memcpy(args->star_beta, whole.star_beta, sizeof(args->star_beta));
	memcpy(args->star_ratio, whole.star_ratio, sizeof(args->star_ratio));
	memcpy(args->star_angle, whole.star_angle, sizeof(args->star_angle));
	return kernel;
}

/* The PSFs for each position to deconvolve an image with channels channels, or NULL if the PSF doesn't vary.
 * (x, y) is the position of args->fit in the image. If they are not for this image, they are not returned and
 * *unsuitable is TRUE. To be freed with psf_field_unref() */
static psf_field *get_kernel_field(const estk_data *args, int channels, int *x, int *y, gboolean *unsuitable) {
	psf_field *field = NULL;
	const fits *whole = args->region ? gfit : args->fit;
	*x = *y = 0;
	if (args->region) {
		// its origin is at the top, the rows of pixels start at the bottom
		*x = args->region->x;
		*y = whole->ry - args->region->y - args->region->h;
	}
	g_mutex_lock(&com.mutex);
	*unsuitable = kernel_field && !psf_field_matches(kernel_field, whole->rx, whole->ry, channels);
	if (kernel_field && !*unsuitable)
		field = psf_field_ref(kernel_field);
	g_mutex_unlock(&com.mutex);
	return field;
}

static gboolean psf_is_too_large(estk_data *args) {
	if (args->ks <= args->fit->rx && args->ks <= args->fit->ry)
		return FALSE;
	siril_log_error(_("Error: the PSF (%d pixels) is larger than the image.\n"), args->ks);
	return TRUE;
}

int get_kernel(estk_data *args) {
	float *kernel = NULL; // only goes to com.kernel when it is complete, as the dialog can draw or free that
	psf_field *field = NULL;
	orientation_t orientation = get_imageorientation(args->fit);
	args->rx = args->fit->rx;
	args->ry = args->fit->ry;
	args->nchans = args->fit->naxes[2];
	args->kchans = 1;
	com.fftw_max_thread = com.pref.fftw_conf.multithreaded ? com.max_thread : 1;
	if (args->psftype == PSF_BLIND && psf_is_too_large(args))
		return 1;
	const int channels = args->independent_channels && args->nchans == 3 ? 3 : 1;
	switch (args->psftype) {
		case PSF_BLIND: // Blind deconvolution
			reset_conv_kernel();
			args->kchans = channels;
			kernel = blind_kernel(args);
			if (processing_should_continue())
				siril_log_message(_("Kernel estimation complete.\n"));
			break;
		case PSF_SELECTION: // Kernel from selection
			// Not implemented yet (maybe never)
			break;
		case PSF_STARS: // Kernel from com.stars, or from stars detected in the image
			reset_conv_kernel();
			args->kchans = channels;
			if (args->varying_psf && args->nonblindtype != DECONV_RL)
				siril_log_message(_("Only Richardson-Lucy can use a PSF that varies: using the same PSF for the whole image\n"));
			if (args->varying_psf && args->nonblindtype == DECONV_RL)
				kernel = varying_kernel_from_stars(args, channels, &field, &orientation);
			else
				kernel = estimate_kernel_from_stars(args, channels);
			break;
		case PSF_MANUAL: // Kernel from provided parameters
			reset_conv_kernel();
			kernel = calloc(args->ks * args->ks * args->kchans, sizeof(float));
			if (!kernel) {
				PRINT_ALLOC_ERR;
				break;
			}
			switch (args->profile) {
				case PROFILE_GAUSSIAN:
					makegaussian(kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f, args->psf_ratio, -args->psf_angle);
					break;
				case PROFILE_MOFFAT:
					makemoffat(kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f, args->psf_beta, args->psf_ratio, -args->psf_angle);
					break;
				case PROFILE_DISK:
					makedisc(kernel, args->ks, args->psf_fwhm, 1.f, +0.5f, -0.5f);
					break;
				case PROFILE_AIRY:
					if (args->airy_fl == 1.f)
						siril_log_warning(_("Warning: focal length appears likely to be incorrect. Continuing anyway...\n"));
					if (args->airy_diameter == 1.f)
						siril_log_warning(_("Warning: diameter appears likely to be incorrect. Continuing anyway...\n"));
					if (args->airy_pixelsize == 0.1f)
						siril_log_warning(_("Warning: sensor pixel size appears likely to be incorrect. Continuing anyway...\n"));

					makeairy(kernel, args->ks, 1.f, +0.5, -0.5, args->airy_wl, args->airy_diameter, args->airy_fl, args->airy_pixelsize, args->airy_obstruction);
					break;
			}
			break;
		case PSF_PREVIOUS:
			g_mutex_lock(&com.mutex);
			const gboolean has_kernel = com.kernel != NULL;
			args->ks = com.kernelsize;
			args->kchans = com.kernelchannels;
			g_mutex_unlock(&com.mutex);
			if (!has_kernel)
				siril_log_error(_("Error: no previous PSF found. A blind PSF estimator or calculation of PSF from stars or manual parameters must already have been done to use the Previous PSF option.\n"));
			return has_kernel ? 0 : 1;
	}
	if (!processing_should_continue()) { // stopped by the user: it may not be complete
		free(kernel);
		psf_field_unref(field);
		return 1;
	}
	if (!kernel || !kernel_is_valid(kernel, args->ks, args->kchans)) {
		siril_log_error(_("Error: no PSF defined. Select blind deconvolution or define a PSF from selection or psf parameters.\n"));
		free(kernel);
		psf_field_unref(field);
		return 1;
	}
	siril_log_debug("PSF made in %s orientation.\n", orientation == BOTTOM_UP ? "bottom up" : "top down");

	reset_conv_kernel(); // it may have been loaded from the dialog in the meantime
	g_mutex_lock(&com.mutex);
	com.kernel = kernel;
	com.kernelsize = args->ks;
	com.kernelchannels = args->kchans;
	kernel_orientation = orientation;
	kernel_field = field;
	g_mutex_unlock(&com.mutex);
	gui_function(DrawPSF, NULL);
	return 0;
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
	// args hold the inverse of the parameter that users know
	gchar *alpha = args->nonblindtype != DECONV_RL && args->auto_alpha ?
			g_strdup(_("automatic")) : g_strdup_printf("%g", 1.f / args->alpha);
	if (detail == DETAILED) {
		switch (args->nonblindtype) {
			case DECONV_SB:;
				msg = g_strdup_printf(_("Split Bregman deconvolution: alpha=%s, iters=%d"),
									alpha, args->finaliters);
				break;
			case DECONV_RL:;
				gchar *ss_string = args->rl_method == RL_MULT ? g_strdup("") : g_strdup_printf(_(", step size=%.3e"), args->stepsize);
				msg = g_strdup_printf(_("%s Richardson-Lucy deconvolution: alpha=%s, iters=%d, %s regularization%s%s"),
									args->rl_method == RL_MULT ? _("Multiplicative") : _("Gradient descent"),
									alpha, args->finaliters,
									args->regtype == REG_TV_GRAD ? _("total variation") :
											args->regtype == REG_FH_GRAD ? _("Frobenius of Hessian") :
											args->regtype == REG_WAVELET_GRAD ? (args->keep_flux ? _("flux-preserving wavelet") : _("wavelet")) : _("No"),
									  ss_string,
									  args->protect_stars ? _(", stars protected from ringing") : "");
				g_free(ss_string);
				break;
			case DECONV_WIENER:;
				msg = g_strdup_printf(_("Wiener deconvolution: alpha=%s"),
									alpha);
				break;
			default:
				break;
		}
	} else {
		switch (args->nonblindtype) {
			case DECONV_SB:;
				msg = g_strdup_printf(_("SB deconv: alpha=%s, iters=%d"),
									alpha, args->finaliters);
				break;
			case DECONV_RL:;
				gchar *ss_string = args->rl_method == RL_MULT ? g_strdup("") : g_strdup_printf(_(", step size=%.2e"), args->stepsize);
				msg = g_strdup_printf(_("%s RL deconv: alpha=%s, iters=%d, %s reg%s%s"),
									args->rl_method == RL_MULT ? _("Mult.") : _("GD"),
									alpha, args->finaliters,
									args->regtype == REG_TV_GRAD ? _("TV") :
											args->regtype == REG_FH_GRAD ? _("FoH") :
											args->regtype == REG_WAVELET_GRAD ? (args->keep_flux ? _("flux-preserving wavelet") : _("wavelet")) : _("no"),
									ss_string,
									args->protect_stars ? _(", stars protected from ringing") : "");
				g_free(ss_string);
				break;
			case DECONV_WIENER:;
				msg = g_strdup_printf(_("Wiener deconv: alpha=%s"),
									alpha);
				break;
			default:
				break;
		}
	}
	g_free(alpha);
	if (msg && args->fit && args->fit->naxes[2] == 3) {
		gchar *full = g_strdup_printf("%s, %s", msg, args->independent_channels ? _("independent channels") : _("luminance"));
		g_free(msg);
		msg = full;
	}
	if (msg && args->nonblindtype == DECONV_RL && previous_psf_is_varying()) {
		gchar *full = g_strdup_printf("%s, %s", msg, _("PSF varying across the image"));
		g_free(msg);
		msg = full;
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
	args->fdata = copy_pixels(args->fit);
	if (!args->fdata) {
		retval = 1;
		goto ENDEST;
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
	check_orientation(args);
	if (sequence_is_running == 0)
		gui_function(DrawPSF, NULL);
	args->nchans = args->fit->naxes[2];
	args->rx = args->fit->rx;
	args->ry = args->fit->ry;
	int retval = 0;
	float *kernel = NULL; // copy of the PSF: the dialog can change it while this is running
	psf_field *field = NULL; // if the PSF varies
	int field_x = 0, field_y = 0;
	gboolean unsuitable = FALSE;
	const psftype_t psftype = args->psftype;
	if (args->psftype == PSF_PREVIOUS && ((!com.kernel) || com.kernelsize == 0)) {
	// Refuse to process the image using previous PSF if there is no previous PSF defined
		siril_log_error(_("Error: trying to use previous PSF but no PSF has been generated. Aborting...\n"));
		retval = 1;
		goto ENDDECONV;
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
	args->ndata = args->fit->rx * args->fit->ry * args->fit->naxes[2];
	args->fdata = copy_pixels(args->fit);
	if (!args->fdata) {
		retval = 1;
		goto ENDDECONV;
	}

	const gboolean luminance_only = args->fit->naxes[2] == 3 && !args->independent_channels;
	if (psftype == PSF_PREVIOUS && args->nonblindtype == DECONV_RL) {
		field = get_kernel_field(args, luminance_only ? 1 : args->nchans, &field_x, &field_y, &unsuitable);
		if (unsuitable) {
			siril_log_message(_("The previous PSF varies across the image, but it was made for another size or other channels: making it again from the stars of this image\n"));
			args->psftype = PSF_STARS;
			args->varying_psf = TRUE;
		} else if (args->varying_psf && !field) {
			siril_log_message(_("The previous PSF does not vary across the image\n"));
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
		check_orientation(args); // if it was not made from args->fit
		if (args->nonblindtype == DECONV_RL)
			field = get_kernel_field(args, args->kchans, &field_x, &field_y, &unsuitable);
	}
	// The size and channels of the PSF are not always the ones that were asked for
	kernel = copy_current_kernel(&args->ks, &args->kchans);
	if (!kernel || !kernel_is_valid(kernel, args->ks, args->kchans)) {
		siril_log_error(_("Error: there is no PSF, or it is blank or has invalid values. Aborting...\n"));
		retval = 1;
		goto ENDDECONV;
	}
	if (psf_is_too_large(args)) {
		retval = 1;
		goto ENDDECONV;
	}
	/* The PSF is settled and has the orientation of this fit.  Stash it here,
	 * the one point every psftype passes through, so the serializer has the PSF
	 * the pixels were actually made with rather than the name of a way to look
	 * for one. */
	if (sequence_is_running == 0 && !args->previewing)
		stash_effective_kernel(args, kernel, field);

	next_psf_is_previous = (args->psftype == PSF_BLIND || args->psftype == PSF_STARS) ? TRUE : FALSE;

	if (args->kchans > 1 && (luminance_only || args->nchans == 1)) {
		// a single channel to deconvolve: use the average of the PSFs of the channels
		const int kpixels = args->ks * args->ks;
		float *average = calloc(kpixels, sizeof(float));
		if (!average) {
			PRINT_ALLOC_ERR;
			retval = 1;
			goto ENDDECONV;
		}
		for (int c = 0; c < args->kchans; c++) {
			float sum = 0.f;
			for (int i = 0; i < kpixels; i++)
				sum += kernel[c * kpixels + i];
			for (int i = 0; i < kpixels; i++)
				average[i] += kernel[c * kpixels + i] / sum;
		}
		free(kernel);
		kernel = average;
		args->kchans = 1;
	}

	float *yuvdata = NULL;
	int threads = 1;
	if (luminance_only) {
		// Convert the fit to YUV and only deconvolve Y
		int npixels = args->fit->rx * args->fit->ry;
		yuvdata = malloc(npixels * args->fit->naxes[2] * sizeof(float));
		if (!yuvdata) {
			PRINT_ALLOC_ERR;
			retval = 1;
			goto ENDDECONV;
		}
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
				retval = split_bregman(args->fdata, args->rx, args->ry, args->nchans, kernel, args->ks, args->kchans, args->auto_alpha ? 0.f : args->alpha, args->finaliters, com.fftw_max_thread);
				break;
			case DECONV_RL:;
				// args are shared by the images of a sequence: don't change them
				const regtype_t regtype = args->rl_method == RL_MULT && args->regtype < REG_TV_MULT ?
						args->regtype + REG_TV_MULT : args->regtype;
				retval = fft_richardson_lucy(args->fdata, args->rx,args->ry, args->nchans, kernel, args->ks, args->kchans, args->alpha, args->finaliters, args->stopcriterion, com.fftw_max_thread, regtype, args->stepsize, args->stopcriterion_active, args->noise_threshold, args->keep_flux, args->protect_stars, field, field_x, field_y);
				break;
			case DECONV_WIENER:
				retval = wienerdec(args->fdata, args->rx, args->ry, args->nchans, kernel, args->ks, args->kchans, args->auto_alpha ? 0.f : args->alpha, com.fftw_max_thread);
				break;
		}
		gettimeofday(&t_end, NULL);
		if (sequence_is_running == 0) {
			show_time(t_start, t_end);
		}
	}

	// Not an error, but the image must not be changed nor said to be deconvolved
	if (!processing_should_continue())
		retval = 1;
	if (retval)
		goto ENDDECONV;

	if (luminance_only) {
		// Put things back as they were
		int npixels = args->fit->rx * args->fit->ry;
		args->nchans = 3;
		args->fdata = malloc(npixels * args->nchans * sizeof(float));
		if (!args->fdata) {
			PRINT_ALLOC_ERR;
			free(yuvdata);
			retval = 1;
			goto ENDDECONV;
		}
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
		for (int i = 0 ; i < npixels ; i++) {
			yuv_to_rgbf(yuvdata[i], yuvdata[i + npixels], yuvdata[i + 2 * npixels], &args->fdata[i], &args->fdata[i + npixels], &args->fdata[i + 2 * npixels]);
		}
		free(yuvdata);
	}

	// Update the fit with the result
	if (args->fit->type == DATA_FLOAT) {
		memcpy(args->fit->fdata, args->fdata, args->ndata * sizeof(float));
		if (!args->out_depth)
			args->out_depth = com.pref.force_16bit ? 16 : 32;
		if (args->out_depth == 16)
			fit_replace_buffer(args->fit, float_buffer_to_ushort(args->fit->fdata, args->ndata), DATA_USHORT);
	} else {
		for (size_t i = 0 ; i < args->ndata ; i++) {
			args->fit->data[i] = roundf_to_WORD(args->fdata[i] * USHRT_MAX_SINGLE);
		}
		invalidate_stats_from_fit(args->fit);
	}

ENDDECONV:
	// Only the copy of the PSF: com.kernel can be used again
	free(kernel);
	if (fftwf_export_wisdom_to_filename(com.pref.fftw_conf.wisdom_file) == 1) {
		if (sequence_is_running == 0)
			siril_log_message(_("Siril FFT wisdom updated successfully...\n"));
	} else {
		if (sequence_is_running == 0)
			siril_log_warning(_("Siril FFT wisdom update failed...\n"));
	}
	args->psftype = psftype;
	psf_field_unref(field);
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
	data->region = args->for_roi ? &args->roi_rect : NULL;
	gpointer ret = deconvolve(data);
	data->fit = saved;
	data->region = NULL;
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
// The deconvolution routines use FFTW which optimises its planning on the basis of the virtual
// memory model and available threads. It is therefore pragmatic to allow FFTW to optimise itself
// and run the sequence sequentially rather than in parallel. The memory hook therefore only checks
// that at least one image can be processed.
	const estk_data *args = ((deconvolution_sequence_data *) seqargs->user)->deconv_data;
	unsigned int MB_per_image, MB_avail;
	int limit = compute_nb_images_fit_memory(seqargs->seq, 1.0, FALSE, &MB_per_image, NULL, &MB_avail);
	if (limit <= 0)
		return 0;
	// Buffers that hold an image or channel of the original size as floats
	const int layers = max(1, seqargs->seq->nb_layers);
	const unsigned int MB_per_channel = (unsigned int) ceil((double) MB_per_image *
			(get_data_type(seqargs->seq->bitpix) == DATA_FLOAT ? 1 : 2) / layers);
	// Deconvolution itself processes a channel at a time, in slices if needed: it only needs this channel
	// and its result, and as much for slices not to be tiny
	int channels = layers + 4;
	// the conversion to and from luminance, or the original for all channels to do the same number of iterations
	if (layers == 3 && (!args->independent_channels || (args->nonblindtype == DECONV_RL && args->stopcriterion_active)))
		channels += layers;
	// Blind estimation is not sliced: about 4 copies of the luminance, and spectra that take as much as 8 others
	if (args->psftype == PSF_BLIND)
		channels = max(channels, layers + 12);
	const unsigned int required = MB_per_image + channels * MB_per_channel;
	if (required > MB_avail) {
		siril_log_error(_("%s: not enough memory to do this operation (%u MB required per image, %u MB considered available)\n"),
				_("Deconvolution"), required, MB_avail);
		return 0;
	}
	return 1; // one image at a time, see above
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
	if (args->psftype == PSF_PREVIOUS && ((!com.kernel) || com.kernelsize == 0)) {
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
