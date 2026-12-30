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
#ifndef SRC_CORE_ICC_PROFILE_H_
#define SRC_CORE_ICC_PROFILE_H_
#include <stdint.h>

#include <lcms2.h>

#include "core/siril.h"

// Define some additional formatters that aren't defined in lcms2.h
#define TYPE_RGB_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_RGB)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_XYZ_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_XYZ)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_Lab_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_Lab)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_Luv_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_YUV)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_YCbCr_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_YCbCr)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_Yxy_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_Yxy)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_HSV_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_HSV)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_HLS_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_HLS)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))
#define TYPE_CMY_FLT_PLANAR (FLOAT_SH(1)|COLORSPACE_SH(PT_CMY)|CHANNELS_SH(3)|BYTES_SH(4)|PLANAR_SH(1))

#define TYPE_XYZ_16_PLANAR (COLORSPACE_SH(PT_XYZ)|CHANNELS_SH(3)|BYTES_SH(2)|PLANAR_SH(1))
#define TYPE_Lab_16_PLANAR (COLORSPACE_SH(PT_Lab)|CHANNELS_SH(3)|BYTES_SH(2)|PLANAR_SH(1))
#define TYPE_Luv_16_PLANAR (COLORSPACE_SH(PT_YUV)|CHANNELS_SH(3)|BYTES_SH(2)|PLANAR_SH(1))
#define TYPE_Yxy_16_PLANAR (COLORSPACE_SH(PT_Yxy)|CHANNELS_SH(3)|BYTES_SH(2)|PLANAR_SH(1))

typedef enum {
	NONE,
	SRGB_LINEAR,
	SRGB_TRC,
	REC2020_LINEAR,
	REC2020_TRC,
	GRAY_LINEAR,
	GRAY_SRGBTRC,
	GRAY_REC709TRC
} internal_icc;

typedef struct SirilMatrix3_d {
	gdouble coeff[3][3];
} SirilMatrix3_d;

void icc_profile_set_tag (cmsHPROFILE profile, cmsTagSignature sig, const gchar *tag);

cmsHPROFILE srgb_linear();
cmsHPROFILE gray_srgbtrc();
cmsHPROFILE srgb_trc();
cmsHPROFILE srgb_trcv2();
cmsHPROFILE gray_linear();
cmsHPROFILE rec2020_trc();
cmsHPROFILE rec2020_trcv2();
cmsHPROFILE rec2020_linear();
cmsHPROFILE gray_rec709trc();
cmsHPROFILE gray_srgbtrcv2();
cmsHPROFILE gray_rec709trcv2();
cmsHPROFILE srgb_monitor_perceptual();

void export_profile(cmsHPROFILE profile, const char *provided_filename);
void color_manage(fits *fit, gboolean active);
void lock_display_transform();
void unlock_display_transform();
void display_index_transform(const float *fsrc, BYTE *index[3]);
cmsHTRANSFORM initialize_proofing_transform();
/* Caller must hold the display transform mutex, both for the lazy build and
 * for every use of the returned handle (see icc_profile.c). */
cmsHTRANSFORM get_gamut_transform();
void clear_proofing_transforms();
gboolean same_primaries(cmsHPROFILE a, cmsHPROFILE b, cmsHPROFILE c);
void reset_icc_transforms();
void validate_custom_profiles();
void initialize_profiles_and_transforms();
/* To be called when com.pref.icc.rendering_bpc changed.  TRUE if that changes
 * something: then the display has to be made again. */
gboolean icc_update_rendering_flags(void);
cmsUInt32Number get_planar_formatter_type(cmsColorSpaceSignature tgt, data_type t, gboolean force_16);
cmsHTRANSFORM initialize_export8_transform(fits* fit, gboolean threaded);
void refresh_icc_transforms();
char* siril_color_profile_get_copyright (cmsHPROFILE profile);
char* siril_color_profile_get_description (cmsHPROFILE profile);
char* siril_color_profile_get_manufacturer (cmsHPROFILE profile);
char* siril_color_profile_get_model (cmsHPROFILE profile);
gboolean siril_color_profile_is_rgb(cmsHPROFILE profile);
unsigned char* get_icc_profile_data(cmsHPROFILE profile, guint32 *len);
cmsBool fit_icc_is_linear(fits *fit);  /* deprecated; use icc_profile_is_linear */
cmsBool icc_profile_is_linear(cmsHPROFILE profile);
cmsHPROFILE siril_color_profile_linear_from_color_profile (cmsHPROFILE profile);
void check_profile_correct(fits* fit);
void enable_profile_check_verbose();
void disable_profile_check_verbose();
cmsHPROFILE copyICCProfile(cmsHPROFILE profile);
void fits_initialize_icc(fits *fit, cmsUInt8Number* EmbedBuffer, cmsUInt32Number EmbedLen);
cmsBool profiles_identical(cmsHPROFILE a, cmsHPROFILE b);
void siril_colorspace_transform(fits *fit, cmsHPROFILE profile);
cmsHPROFILE icc_profile_gray_like(cmsHPROFILE rgb);
int icc_convert_to_document(fits *fit, cmsHPROFILE src, const char *path);
void icc_auto_assign_or_convert(fits *fit, icc_assign_type occasion);
void icc_auto_assign(fits *fit, icc_assign_type occasion);
const char* default_system_icc_path();
cmsHTRANSFORM sirilCreateTransformTHR(cmsContext Context, cmsHPROFILE Input, cmsUInt32Number InputFormat, cmsHPROFILE Output, cmsUInt32Number OutputFormat, cmsUInt32Number Intent, cmsUInt32Number dwFlags);
void update_profiles_after_gamut_change();
void siril_plot_colorspace(cmsHPROFILE profile, gboolean compare_srgb);
void cleanup_common_profiles();

/* Mutex accessors (for signal handlers in gui/icc_profile.c) */
void icc_lock_monitor_profile(void);
void icc_unlock_monitor_profile(void);
void icc_lock_soft_proof_profile(void);
void icc_unlock_soft_proof_profile(void);

/* --------------------------------------------------------------------
 * Current-image ICC accessors.
 *
 * The authoritative store for the current image's colour profile lives
 * on com.uniq (single struct), not on any fits.  Use these helpers
 * everywhere you would previously have read or written gfit->icc_profile
 * / gfit->color_managed.  They cope with the no-image-loaded case
 * (com.uniq == NULL) by returning NULL / FALSE / no-op.
 *
 * Sequence frames and intermediate processing buffers do NOT have a
 * profile attached and must not call these — they either operate
 * profile-free (sequences) or pass profile explicitly via function
 * parameters (intermediate transforms).
 * -------------------------------------------------------------------- */
cmsHPROFILE current_icc_profile(void);
gboolean    current_image_color_managed(void);
/* Takes ownership of @p (caller must not close it after handing it
 * over); a previous current_icc_profile is cmsCloseProfile'd. */
void        current_image_set_icc_profile(cmsHPROFILE p);
/* Close & clear current profile and set color_managed = FALSE. */
void        current_image_clear_icc_profile(void);
/* Set color_managed flag without touching the profile.  Updates the
 * GUI toolbar icon as a side effect (was the responsibility of the
 * old color_manage() function). */
void        current_image_color_manage(gboolean active);

/* TRUE when @fit holds the current image, so the document's profile applies to
 * it: gfit itself, or a buffer registered below.  Test this, not fit == gfit,
 * to decide whether a buffer has profile state: image hooks run on a private
 * copy of gfit. */
gboolean    fit_is_current_image(const fits *fit);
/* Declare that @fit holds the current image for the time being (an image
 * worker's private copy, the flattened composite being exported).  Always
 * remove it before freeing the buffer. */
void        icc_profile_add_stand_in(const fits *fit, cmsHPROFILE profile);
void        icc_profile_remove_stand_in(const fits *fit);

/* During the (brief) window between close_single_image() and
 * create_uniq_from_gfit() in the open-file path, com.uniq is NULL.
 * Load helpers that try to install a profile via the accessors
 * during this window would otherwise just close-and-discard.  The
 * staging area below lets the loader hand off a profile that the
 * subsequent install_staged_icc_profile() call (from
 * create_uniq_from_gfit) will promote to com.uniq once it exists. */
void        stage_icc_profile_for_pending_image(cmsHPROFILE p, gboolean managed);
void        install_staged_icc_profile(void);

/* The threaded open decodes into a private fits while the previous image's
 * com.uniq is still live.  Register that fits here (clears any stale staged
 * profile); loaders then route its embedded profile into the staging area
 * via icc_profile_attach_from_load().  Unregister with NULL when the decode
 * finishes — that keeps the staged profile for install_staged_icc_profile().
 *
 * icc_profile_attach_from_load() takes ownership of @p and sends it to the
 * right place for a load-time profile: staging (pending fit, or gfit with
 * no com.uniq yet), the live image state (gfit with com.uniq), or closed
 * and discarded (sequence frames / intermediate buffers — returns FALSE). */
void        icc_profile_set_pending_fit(const fits *fit);
gboolean    icc_fit_is_load_target(const fits *fit);
gboolean    icc_profile_attach_from_load(const fits *fit, cmsHPROFILE p);

/* Per-fits accessor: returns the ICC profile that applies to @fit.
 * For the current-image fits (gfit, or the FLIS profiled fit) this
 * is com.uniq's profile; for any intermediate / sequence-frame fits
 * it is NULL — those buffers carry no colour profile state.  Use
 * this everywhere old code did `fit->icc_profile` (the field has been
 * removed from the fits struct; these accessors are the only source of
 * per-fits profile state). */
cmsHPROFILE fit_get_icc_profile(const fits *fit);
gboolean    fit_get_color_managed(const fits *fit);
/* Remove the profile of @fit, if it is one of those that have one. */
void        clear_fit_icc_profile(fits *fit);

/* For a file that is read into a buffer which does not become the current
 * image, by code that needs its profile.  Between begin and end, the functions
 * above and the readers keep the profile of @fit in @own, for this thread only.
 * End closes the profile: call it before @fit is freed. */
struct icc_own_profile {
	const fits *fit;
	cmsHPROFILE profile;
	gboolean managed;
	struct icc_own_profile *previous;
};
void        icc_own_profile_begin(struct icc_own_profile *own, const fits *fit);
void        icc_own_profile_end(struct icc_own_profile *own);

/* Image processing hooks for generic_image_worker */
#include "core/processing.h"

struct icc_data {
	destructor destroy_fn;      /* Must be first member */
	cmsHPROFILE profile;        /* owned; freed by free_icc_data */
	cmsUInt32Number intent;     /* rendering intent for convert_to */
	gboolean bpc;               /* black point compensation, if bpc_known; else */
	gboolean bpc_known;         /* the hook uses the setting, and notes it here */
	/* NDE (phase 4.5 Convention 4): how @profile was obtained, stashed at the
	 * construction site BEFORE the profile was created, so the conversion can
	 * be replayed.  One of "builtin:<name>", "file:<abs path>" or "blob:<base64
	 * of the profile>" (icc_source_for_file(); the "working" profile is always
	 * embedded, since its meaning floats with user settings).  Owned; freed by
	 * free_icc_data. */
	gchar *profile_source;
	/* NDE (Convention 4): the SOURCE colour profile the conversion was FROM,
	 * pinned as a blob at capture (the live com.uniq profile has no stable
	 * identifier).  Needed so a replay onto a scratch fits uses the correct
	 * source rather than com.uniq's live (post-conversion) profile.  Owned. */
	gchar *src_profile_source;
	/* Replay-only: the recreated source profile installed by replay_pre; when
	 * set, the hook converts FROM this instead of current_icc_profile().  Owned
	 * by the struct (freed by free_icc_data). */
	cmsHPROFILE src_override;
};

void free_icc_data(void *p);

/* Recreate a cmsHPROFILE from a Convention-4 profile_source string (shared by
 * the command parser and the NDE deserializer — one definition).  For a
 * "file:" source, @expect_sha256 (lowercase hex, may be NULL) is verified
 * against the file bytes before opening; a mismatch fails.  Returns a new
 * cmsHPROFILE (caller cmsCloseProfile) or NULL on any error.  When the source
 * is a builtin token, @source may be either "builtin:<name>" or a bare "<name>"
 * so the command parser can share the lookup table. */
cmsHPROFILE icc_profile_from_source(const char *source, const char *expect_sha256);

/* Build the Convention-4 profile_source string for @profile obtained from the
 * builtin token @builtin_name (e.g. "srgb"); returns "builtin:<name>" (heap). */
gchar *icc_source_for_builtin(const char *builtin_name);

/* The Convention-4 profile_source string for the profile that was read from the
 * file @path: the profile itself ("blob:"), so that the file isn't needed any
 * more, or "file:<abs path>" if it is larger than 1 MiB. */
gchar *icc_source_for_file(const char *path);

/* Build the Convention-4 profile_source string embedding @profile as a base64
 * blob of cmsSaveProfileToMem (used for the settings-dependent "working"
 * profile and GUI-target profiles with no stable identifier).  NULL on error. */
gchar *icc_source_blob_from_profile(cmsHPROFILE profile);
int icc_convert_to_hook(struct generic_img_args *args, fits *fit, int threads);
gchar *icc_convert_to_log_hook(gpointer p, log_hook_detail detail);

/* Layer hook for ICC conversion of a FLIS document: transforms every
 * layer's pixels (and tint vectors) via flis_convert_layers_icc under the
 * stack writer lock, saves a multi-layer undo entry and lands the new
 * profile on com.uniq.  Submit via generic_layer_worker; args->user is a
 * struct icc_data. */
int icc_convert_flis_layer_hook(struct generic_layer_args *args);

/* --------------------------------------------------------------------
 * Assign / Remove are pure document-state operations: they touch no
 * pixels, so they do not ride generic_image_worker (which would deep-copy
 * the whole image on the swap path just to change a profile pointer).
 * They run as a lightweight processing-thread job that reads and writes
 * com.uniq directly.
 * -------------------------------------------------------------------- */
struct icc_state_args {
	destructor destroy_fn;      /* Must be first member */
	cmsHPROFILE profile;        /* owned; NULL = remove the profile */
	gboolean command;           /* TRUE when invoked from a command/script */
	gboolean (*idle_function)(gpointer p); /* override the default end idle */
	int retval;                 /* 0 = success, set by the worker */
};

void free_icc_state_args(void *p);
/* Thread function for start_in_new_thread. */
gpointer icc_state_worker(gpointer p);

#endif /* SRC_CORE_ICC_PROFILE_H_ */
