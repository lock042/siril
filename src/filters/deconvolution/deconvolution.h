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

#pragma once

#include <glib.h>

#include "core/siril.h"

#ifdef __cplusplus
#define EXTERNC extern "C"
#else
#define EXTERNC
#endif

// wcslib has this symbol
#undef UNDEFINED

typedef enum { DECONV_SB, DECONV_RL, DECONV_WIENER } nonblind_t;
typedef enum { PSF_BLIND, PSF_SELECTION, PSF_STARS, PSF_MANUAL, PSF_PREVIOUS } psftype_t;
typedef enum { BLIND_SI, BLIND_L0 } blind_t; // spectral irregularity (SI) is deprecated
typedef enum { RL_MULT, RL_GD } rl_method_t; // gradient descent (GD) is deprecated
typedef enum { PROFILE_GAUSSIAN, PROFILE_MOFFAT, PROFILE_DISK, PROFILE_AIRY } profile_t;
// The first ones are in the order of the dialog's list, which doesn't have the deprecated Frobenius norm
// of the Hessian (FH), and the multiplicative forms are in the same order
typedef enum { REG_TV_GRAD, REG_WAVELET_GRAD, REG_NONE_GRAD, REG_FH_GRAD, REG_TV_MULT, REG_WAVELET_MULT, REG_NONE_MULT, REG_FH_MULT } regtype_t;
typedef enum { BOTTOM_UP, TOP_DOWN, UNDEFINED } orientation_t;

// PSF that changes across the image, in varying_psf.hpp
typedef struct psf_field psf_field;

EXTERNC typedef struct estk_data {
    destructor destroy_fn;
    float* fdata; // Reference only, the struct does not own fdata and must not free it
    fits *fit;    // Reference to the FITS image being processed
    const rectangle *region; // if fit is only a region of the image, for previews: where it is. The origin is at the top
    unsigned rx;
    unsigned ry;
    unsigned nchans;
    unsigned ndata;
    int max_threads;
    psftype_t psftype;
    psftype_t oldpsftype;
    int ks; // Kernel size
    int kchans; // Kernel channels
    blind_t blindtype;
    // Anger-Delbracio-Facciolo l0 Descent
    float lambda;// = 4e-3f; // Lambda
    float lambda_ratio;// = 1/1.1f; // Scaling ratio of lambda for multiscale
    float lambda_min;// = 1e-3f; // Min lambda
    float gamma;// = 20.f;
    float iterations;// = 2;
    gboolean multiscale;// = FALSE;
    float scalefactor;// = 0.5f;
    float kernel_threshold_max;// = 0.f;
    gboolean remove_isolated;// = FALSE;
    gboolean better_kernel;// = FALSE;
    float upscaleblur;// = 0.f;
    float downscaleblur;// = 1.6f;
    float k_l1;// = 0.5f;
    float psf_fwhm;
    float psf_beta;
    float psf_angle;
    float psf_ratio;
    gboolean symkern;
    profile_t profile;
    // Goldstein-Fattal Spectral Irregularity
    int ninner;
    int ntries;
    int nouter;
    float compensationfactor;
    int medianfilter;
    float finaldeconvolutionweight;
    float intermediatedeconvolutionweight;
    // Non-blind deconvoluton stage
    nonblind_t nonblindtype; // Type of final non-blind deconvolution to perform
    float alpha; // = 1/3000;
    gboolean auto_alpha; // Split Bregman only: ignore alpha and set it from the noise of the image
    int finaliters; // Iters for iterative final methods
    float stopcriterion; // Richardson-Lucy stops when more than this percentage of the pixels around bright structures show ringing
    int stopcriterion_active;
    rl_method_t rl_method; // 0 for multiplicative, 1 for gradient descent
    float stepsize; // Step size for gradient descent versions of R-L
    regtype_t regtype; // R-L regularization type, one of the _GRAD ones: rl_method selects the form
    gboolean protect_stars; // Richardson-Lucy: prevent dark rings around stars
    float noise_threshold; // for the wavelet regularization: in units of the noise standard deviation
    gboolean keep_flux; // for the wavelet regularization: do not make faint stars brighter, at the cost of a less clean background
    float airy_diameter;
    float airy_fl;
    float airy_wl;
    float airy_pixelsize;
    float airy_pixelscale;
    float airy_obstruction;
    gboolean save_after; // for the makepsf -savepsf= option
    char* savepsf_filename; // for the makepsf -savepsf= option
    gboolean recalc_ks; // PSF from stars: increase the size if needed
    gboolean independent_channels; // colour images: make a PSF for each channel and deconvolve them separately, instead of only the luminance
    gboolean varying_psf; // PSF from stars, Richardson-Lucy only: the PSF changes across the image
    // Measured when making a PSF from stars
    int nb_star_psfs; // number of channels, 0 if it was not done
    float star_fwhm[3];
    float star_beta[3];
    float star_ratio[3];
    float star_angle[3];
    gboolean previewing; // Added field
    gboolean mask_aware; // Added for mask operations
    /* NDE Convention 2 (nde-phase45-plan.md) — the effective PSF.  The kernel
     * this op deconvolves with is not in this struct and never was: it lives in
     * com.kernel, put there by a SEPARATE makepsf run, and PSF_PREVIOUS
     * deliberately consumes whatever the last one left behind.  Serializing the
     * psftype alone would therefore record a recipe whose main ingredient is
     * "whatever was on the counter".  The hook stashes the kernel it actually
     * used, and replay reinstalls it and runs as PSF_PREVIOUS — the same
     * contract PCC has for its computed white balance. */
    float        *eff_kernel;       // owned; eff_ks * eff_ks * eff_kchans floats
    int           eff_ks;
    int           eff_kchans;
    orientation_t eff_orientation;  // the orientation eff_kernel is stored in
    double       *eff_field;        // owned; if the PSF varies: from psf_field_export()
    size_t        eff_field_size;   // number of values
    int           out_depth;        // 16 or 32: depth of the result from a 32-bit image; 0 = as in the preferences
} estk_data;

/* Forward declaration for sequence type (full definition in core/siril.h).
 * Only used as a pointer here, so a forward declaration is sufficient. */
typedef struct sequ sequence;

/* Sequence processing container; used by filters/deconvolution.c and gui/newdeconv.c */
typedef struct deconvolution_sequence_data {
	sequence *seq;
	char *seqEntry;
	estk_data *deconv_data;
	gboolean from_command;
} deconvolution_sequence_data;

#ifdef __cplusplus
// To be added to the body of functions called from C: exceptions must not leave them
#define CATCH_OUT_OF_MEMORY(result) \
	catch (const std::bad_alloc&) { \
		siril_log_error(_("Error: not enough memory for deconvolution.\n")); \
		return result; \
	}
#endif

EXTERNC void free_estk_data(void *p);
EXTERNC estk_data *alloc_estk_data();
EXTERNC gchar *makepsf_log_hook(gpointer p, log_hook_detail detail);
EXTERNC gchar *deconvolve_log_hook(gpointer p, log_hook_detail detail);
EXTERNC int deconvolve_image_hook(struct generic_img_args *args, fits *fit, int nb_threads);
EXTERNC int estimate_only_image_hook(struct generic_img_args *args, fits *fit, int nb_threads);

/* Processing functions implemented in filters/deconvolution.c */
EXTERNC void     reset_conv_kernel(void);
EXTERNC gboolean previous_psf_is_varying(void);
EXTERNC void     reset_conv_args(estk_data *args);
EXTERNC int      load_kernel(gchar *filename, estk_data *args);
EXTERNC int      save_kernel(gchar *filename, estk_data *args);
EXTERNC gpointer deconvolve_sequence_command(gpointer p, sequence *seqname);
EXTERNC gpointer estimate_only(gpointer p);

EXTERNC float *estimate_kernel(estk_data *args, int max_threads);
EXTERNC float *gf_estimate_kernel(estk_data *args, int max_threads);
EXTERNC float *estimate_kernel_from_stars(estk_data *args, int channels);
EXTERNC int split_bregman(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int iters, int max_threads);
EXTERNC int fft_richardson_lucy(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float lambda, int maxiter, float stopcriterion, int max_threads, regtype_t regtype, float stepsize, int stopcriterion_active, float noise_threshold, int keep_flux, int protect_stars, const psf_field *field, int field_x, int field_y);
/* PSF that varies, from the stars of args->fit. Returns NULL if there are not enough of them. *kernel gets the average PSF, of size args->ks */
EXTERNC psf_field *make_psf_field(estk_data *args, int channels, float **kernel);
EXTERNC psf_field *psf_field_ref(psf_field *field);
EXTERNC void psf_field_unref(psf_field *field);
EXTERNC void psf_field_flip(psf_field *field);
/* The model from which all the PSFs of a field are computed, much smaller than them, and the same field from it.
 * The values are to be freed with free(). NULL if there is no field, or if the values are not valid */
EXTERNC double *psf_field_export(const psf_field *field, size_t *size);
EXTERNC psf_field *psf_field_import(const double *values, size_t size);
EXTERNC gboolean psf_field_matches(const psf_field *field, int width, int height, int channels);
EXTERNC int wienerdec(float *fdata, unsigned rx, unsigned ry, unsigned nchans, float *kernel, int kernelsize, unsigned kchans, float sigma, int max_threads);
