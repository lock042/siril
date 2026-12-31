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

#include <glib.h>
#include <glib/gstdio.h>

#include "algos/colors.h"
#include "algos/lcms_acceleration/lcms2_fast_float.h"
#include "algos/lcms_acceleration/lcms2_threaded.h"
#include "core/gui_iface.h"
#include "core/icc_default_profiles.h"
#include "core/icc_profile.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_fits.h"
#include "io/single_image.h"
#include "io/siril_plot.h"

// For the log message about JPEG ICC profile support at startup
#ifdef HAVE_LIBJPEG
#include <jconfig.h>
#endif

#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_script_scope.h"
#include "core/op_descriptors.h"
#include "core/undo.h"
#include "io/image_format_flis.h"

/* Op descriptor for ICC colour-space conversion, the one ICC op that still
 * rewrites pixels through generic_image_worker (non-FLIS path). The site flags
 * skip_generic_undo (siril_colorspace_transform writes its own FITS history),
 * so no mem check is needed here. Assign/remove no longer touch pixels — they
 * go through icc_state_worker — so they have no descriptor. */
/* NDE serializers (phase 4.5 Convention 4 — ICC profile source).  The record
 * stores how the target profile was obtained (profile_source: builtin token /
 * embedded blob / file path + sha if it is too large for that) plus the rendering intent, so a plain-image
 * conversion replays the pixel transform onto a scratch fits.  A pre-batch
 * record has no profile_source key → deserialize returns NULL (non-replayable).
 * Manufactured Tier-B icc records in the unit tests (nde_capture_opaque) are
 * unaffected: those carry no params, so they never reach this serializer. */
static gchar *icc_convert_serialize(gconstpointer user) {
	const struct icc_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "intent", (gint64)d->intent);
	if (d->bpc_known)
		nde_kv_add_bool(kv, "bpc", d->bpc);
	if (d && d->profile_source)
		nde_kv_add_str(kv, "profile_source", d->profile_source);
	/* For a file source, pin the file bytes so replay refuses a changed file. */
	if (d && d->profile_source && g_str_has_prefix(d->profile_source, "file:")) {
		const char *path = d->profile_source + strlen("file:");
		gint64 size = 0;
		gchar *sha = nde_file_sha256(path, &size);
		if (sha) {
			nde_kv_add_str(kv, "profile_sha256", sha);
			g_free(sha);
		}
	}
	/* the SOURCE profile (blob), so replay converts from the right space */
	if (d && d->src_profile_source)
		nde_kv_add_str(kv, "src_profile_source", d->src_profile_source);
	return nde_kv_end(kv);
}

static gpointer icc_convert_deserialize(const gchar *blob, int version) {
	if (version > op_desc_icc_convert.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	const char *source = nde_kv_get_str(kv, "profile_source");
	gint64 intent = 0;
	NDE_KV_REQUIRE(kv, source && *source && nde_kv_get_int(kv, "intent", &intent));
	const char *sha = nde_kv_get_str(kv, "profile_sha256");
	cmsHPROFILE profile = icc_profile_from_source(source, sha);
	if (!profile) {
		/* missing/changed file, bad blob, or unknown builtin → non-replayable */
		g_hash_table_unref(kv);
		return NULL;
	}
	struct icc_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free_icc_data;
		d->profile = profile;
		d->intent = (cmsUInt32Number)intent;
		/* absent in older records */
		d->bpc_known = nde_kv_get_bool(kv, "bpc", &d->bpc);
		d->profile_source = g_strdup(source);
		const char *src = nde_kv_get_str(kv, "src_profile_source");
		if (src && *src)
			d->src_profile_source = g_strdup(src);
	} else {
		cmsCloseProfile(profile);
	}
	g_hash_table_unref(kv);
	return d;
}

/* replay_pre: recreate the pinned SOURCE profile and install it as src_override
 * so the hook converts FROM the right colour space (com.uniq's live profile
 * no longer reflects this chain step).  A record without a src_profile_source
 * predates source pinning → not replayable. */
static int icc_convert_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)target;
	struct icc_data *d = user;
	const char *src = nde_kv_get_str(kv, "src_profile_source");
	if (!src || !*src)
		src = d->src_profile_source;
	if (!src || !*src)
		return 1;
	d->src_override = icc_profile_from_source(src, NULL);
	return d->src_override ? 0 : 1;
}

const op_descriptor op_desc_icc_convert = {
	.id = "icc.convert", .version = 1,
	.image_hook = icc_convert_to_hook,        /* plain-image path */
	.layer_hook = icc_convert_flis_layer_hook, /* FLIS-document path */
	.log_hook = icc_convert_to_log_hook,
	.description = N_("ICC color space conversion"),
	.mem_ratio = 0.0f,
	.flags = 0,
	.serialize = icc_convert_serialize, .deserialize = icc_convert_deserialize,
	.replay_pre = icc_convert_replay_pre,
};

static GMutex monitor_profile_mutex;
static GMutex soft_proof_profile_mutex;
static GMutex default_profiles_mutex;
static GMutex display_transform_mutex;

static gboolean profile_check_verbose = TRUE;

////// Functions //////

/* --------------------------------------------------------------------
 * Current-image ICC accessors.  See icc_profile.h for the contract.
 * -------------------------------------------------------------------- */
/* Staging area for profiles read during load before com.uniq exists. */
static cmsHPROFILE _staged_icc_profile = NULL;
static gboolean    _staged_icc_managed = FALSE;

/* The threaded single-image open decodes into a private fits while the
 * previous image (and its com.uniq) is still live.  Loaders must not route
 * that fits' embedded profile through current_image_set_icc_profile() — it
 * would clobber the displayed image's state — so the open registers its
 * destination fits here and icc_profile_attach_from_load() stages instead. */
static const fits *_pending_icc_fit = NULL;

/* The fits that this thread reads for itself, with its own profile state. */
static GPrivate _own_icc = G_PRIVATE_INIT(NULL);

static struct icc_own_profile *own_profile_of(const fits *fit) {
	struct icc_own_profile *own = g_private_get(&_own_icc);
	return (own && fit && own->fit == fit) ? own : NULL;
}

void icc_own_profile_begin(struct icc_own_profile *own, const fits *fit) {
	own->fit = fit;
	own->profile = NULL;
	own->managed = FALSE;
	own->previous = g_private_get(&_own_icc);
	g_private_set(&_own_icc, own);
}

void icc_own_profile_end(struct icc_own_profile *own) {
	g_private_set(&_own_icc, own->previous);
	if (own->profile)
		cmsCloseProfile(own->profile);
	own->profile = NULL;
}

/* Takes ownership of @p */
static void own_profile_set(struct icc_own_profile *own, cmsHPROFILE p) {
	if (own->profile && own->profile != p)
		cmsCloseProfile(own->profile);
	own->profile = p;
}

cmsHPROFILE current_icc_profile(void) {
	/* During a load window with no current image (sync load, sequence-frame
	 * display) the profile just read from the file sits in staging; report
	 * it so load-time consumers (check_profile_correct, managed-flag
	 * computation) see the real state.  When com.uniq is live the staging
	 * belongs to a pending image and must not shadow the current one. */
	return (com.uniq) ? com.uniq->icc_profile : _staged_icc_profile;
}

gboolean current_image_color_managed(void) {
	return (com.uniq) ? com.uniq->color_managed : _staged_icc_managed;
}

void stage_icc_profile_for_pending_image(cmsHPROFILE p, gboolean managed) {
	if (_staged_icc_profile && _staged_icc_profile != p)
		cmsCloseProfile(_staged_icc_profile);
	_staged_icc_profile = p;
	_staged_icc_managed = managed;
}

void icc_profile_set_pending_fit(const fits *fit) {
	_pending_icc_fit = fit;
	/* Registering a new pending load invalidates whatever a previous load
	 * (e.g. a sequence-frame display) left in staging; unregistering
	 * (fit == NULL) keeps the staged profile for install_staged_icc_profile. */
	if (fit)
		stage_icc_profile_for_pending_image(NULL, FALSE);
}

gboolean icc_fit_is_load_target(const fits *fit) {
	return fit && (fit == gfit || fit == _pending_icc_fit || own_profile_of(fit));
}

/* Route a profile obtained at load time to its destination: the staging
 * area when @fit is the pending destination of a threaded open (or when
 * com.uniq does not exist yet), the live image state when @fit is gfit, the
 * state of icc_own_profile_begin() when @fit is read with it.
 * Takes ownership of @p.  Returns TRUE if the profile state was taken,
 * FALSE if @fit carries no profile state (sequence frames, intermediate
 * buffers) and @p was closed. */
gboolean icc_profile_attach_from_load(const fits *fit, cmsHPROFILE p) {
	if (fit && fit == _pending_icc_fit && fit != gfit) {
		stage_icc_profile_for_pending_image(p, p != NULL);
		return TRUE;
	}
	if (fit == gfit) {
		current_image_set_icc_profile(p);	/* stages when com.uniq == NULL */
		current_image_color_manage(p != NULL);
		return TRUE;
	}
	struct icc_own_profile *own = own_profile_of(fit);
	if (own) {
		own_profile_set(own, p);
		own->managed = p != NULL;
		return TRUE;
	}
	if (p)
		cmsCloseProfile(p);
	return FALSE;
}

void install_staged_icc_profile(void) {
	if (!com.uniq) {
		/* Nothing to install onto — drop the staging. */
		if (_staged_icc_profile) cmsCloseProfile(_staged_icc_profile);
		_staged_icc_profile = NULL;
		_staged_icc_managed = FALSE;
		return;
	}
	if (_staged_icc_profile) {
		if (com.uniq->icc_profile)
			cmsCloseProfile(com.uniq->icc_profile);
		com.uniq->icc_profile = _staged_icc_profile;
		com.uniq->color_managed = _staged_icc_managed;
		_staged_icc_profile = NULL;
		_staged_icc_managed = FALSE;
		if (!com.script)
			gui_iface.update_icc_status_icon(NULL, com.uniq->color_managed);
	}
}

void current_image_set_icc_profile(cmsHPROFILE p) {
	if (!com.uniq) {
		/* Pre-com.uniq load: stage so install_staged_icc_profile picks
		 * it up once create_uniq_from_gfit allocates com.uniq. */
		stage_icc_profile_for_pending_image(p, p != NULL);
		return;
	}
	if (com.uniq->icc_profile && com.uniq->icc_profile != p)
		cmsCloseProfile(com.uniq->icc_profile);
	com.uniq->icc_profile = p;
}

void current_image_clear_icc_profile(void) {
	if (!com.uniq) return;
	if (com.uniq->icc_profile) {
		cmsCloseProfile(com.uniq->icc_profile);
		com.uniq->icc_profile = NULL;
	}
	com.uniq->color_managed = FALSE;
	if (!com.script)
		gui_iface.update_icc_status_icon(NULL, FALSE);
}

void current_image_color_manage(gboolean active) {
	if (!com.uniq) {
		/* Stage the managed flag too (see stage_icc_profile_for_pending_image). */
		_staged_icc_managed = active;
		return;
	}
	com.uniq->color_managed = active;
	if (!com.script)
		gui_iface.update_icc_status_icon(NULL, active);
}

/* Buffers that hold the current image without being gfit: the private copy the
 * image worker runs its hook on, the flattened composite an export writes.  A
 * handful at most (one job, one save), so a small fixed table is enough. */
#define ICC_STAND_INS 8
static const fits *_icc_stand_ins[ICC_STAND_INS];
static cmsHPROFILE _icc_stand_in_profiles[ICC_STAND_INS];	// NULL: the one of the image

/* Takes ownership of @profile, the profile of @fit if it is not that of the
 * current image, or NULL. */
void icc_profile_add_stand_in(const fits *fit, cmsHPROFILE profile) {
	for (int i = 0; fit && i < ICC_STAND_INS; i++) {
		if (g_atomic_pointer_compare_and_exchange(&_icc_stand_ins[i], NULL, fit)) {
			_icc_stand_in_profiles[i] = profile;
			return;
		}
	}
	if (profile)
		cmsCloseProfile(profile);
	if (fit)
		siril_log_debug("no free colour profile stand-in slot\n");
}

void icc_profile_remove_stand_in(const fits *fit) {
	if (!fit)
		return;
	for (int i = 0; i < ICC_STAND_INS; i++) {
		if (g_atomic_pointer_get(&_icc_stand_ins[i]) == fit) {
			if (_icc_stand_in_profiles[i])
				cmsCloseProfile(_icc_stand_in_profiles[i]);
			_icc_stand_in_profiles[i] = NULL;
			g_atomic_pointer_set(&_icc_stand_ins[i], NULL);
			return;
		}
	}
}

/* Returns TRUE iff @fit holds the current image, so that the profile state on
 * com.uniq is its state: gfit, or a registered stand-in for it. */
gboolean fit_is_current_image(const fits *fit) {
	if (!fit)
		return FALSE;
	if (fit == gfit)
		return TRUE;
	for (int i = 0; i < ICC_STAND_INS; i++)
		if (g_atomic_pointer_get(&_icc_stand_ins[i]) == fit)
			return TRUE;
	return FALSE;
}

/* TRUE when @fit is the registered destination of an in-progress threaded
 * open (and not gfit itself): its profile state lives in the staging area
 * until install_staged_icc_profile() promotes it. */
static gboolean fit_is_pending_image(const fits *fit) {
	return fit && fit == _pending_icc_fit && fit != gfit;
}

cmsHPROFILE fit_get_icc_profile(const fits *fit) {
	for (int i = 0; fit && i < ICC_STAND_INS; i++)
		if (g_atomic_pointer_get(&_icc_stand_ins[i]) == fit && _icc_stand_in_profiles[i])
			return _icc_stand_in_profiles[i];
	if (fit_is_current_image(fit))
		return current_icc_profile();
	if (fit_is_pending_image(fit))
		return _staged_icc_profile;
	const struct icc_own_profile *own = own_profile_of(fit);
	return own ? own->profile : NULL;
}

gboolean fit_get_color_managed(const fits *fit) {
	if (fit_is_current_image(fit))
		return current_image_color_managed();
	if (fit_is_pending_image(fit))
		return _staged_icc_managed;
	const struct icc_own_profile *own = own_profile_of(fit);
	return own ? own->managed : FALSE;
}

/* Profile setter.  Only the current image (or the pending destination of a
 * threaded open, via the staging area, or a fits read with
 * icc_own_profile_begin()) has profile state; intermediate
 * buffers and sequence frames are not colour-managed since the fits struct
 * no longer carries icc_profile.  Takes ownership of @p; if @fit is neither
 * current nor pending, @p is closed and discarded. */
static void set_fit_icc_profile(fits *fit, cmsHPROFILE p) {
	if (fit_is_current_image(fit)) {
		current_image_set_icc_profile(p);
		return;
	}
	if (fit_is_pending_image(fit)) {
		stage_icc_profile_for_pending_image(p, p != NULL);
		return;
	}
	struct icc_own_profile *own = own_profile_of(fit);
	if (own) {
		own_profile_set(own, p);
		return;
	}
	if (p) cmsCloseProfile(p);
}

void color_manage(fits *fit, gboolean active) {
	if (fit_is_current_image(fit)) {
		current_image_color_manage(active);
		return;
	}
	if (fit_is_pending_image(fit)) {
		_staged_icc_managed = active;
		return;
	}
	struct icc_own_profile *own = own_profile_of(fit);
	if (own) {
		own->managed = active;
		return;
	}
	/* Intermediate buffers and sequence frames are not colour-managed —
	 * the fits struct no longer carries the flag. */
}

void clear_fit_icc_profile(fits *fit) {
	/* With no com.uniq yet (synchronous load) gfit's state is staged as well. */
	if (fit_is_pending_image(fit) || (fit_is_current_image(fit) && !com.uniq))
		stage_icc_profile_for_pending_image(NULL, FALSE);
	else if (fit_is_current_image(fit))
		current_image_clear_icc_profile();
	else {
		struct icc_own_profile *own = own_profile_of(fit);
		if (own) {
			own_profile_set(own, NULL);
			own->managed = FALSE;
		}
	}
}

static gchar *siril_color_profile_get_info (cmsHPROFILE profile, cmsInfoType info) {
	cmsUInt32Number  size;
	gchar           *text = NULL;

	size = cmsGetProfileInfoASCII (profile, info,
									"en", "US", NULL, 0);
	if (size > 0) {
		gchar *data = g_new (gchar, size + 1);

		size = cmsGetProfileInfoASCII (profile, info,
										"en", "US", data, size);
		if (size > 0)
			text = siril_any_to_utf8 (data, -1, NULL);

		g_free (data);
	}
  return text;
}

gchar *
	siril_color_profile_get_copyright (cmsHPROFILE profile) {
	gchar *string = siril_color_profile_get_info (profile, cmsInfoCopyright);
	return string;
}

// This function is required outside this file
gchar *
	siril_color_profile_get_description (cmsHPROFILE profile) {
	gchar *string = siril_color_profile_get_info (profile, cmsInfoDescription);
	return string;
}

gchar *
	siril_color_profile_get_manufacturer (cmsHPROFILE profile) {
	gchar *string = siril_color_profile_get_info (profile, cmsInfoManufacturer);
	return string;
}

gchar *
	siril_color_profile_get_model (cmsHPROFILE profile) {
	gchar *string = siril_color_profile_get_info (profile, cmsInfoModel);
	return string;
}

void icc_profile_set_tag (cmsHPROFILE profile,
                                  cmsTagSignature sig,
                                  const gchar *tag) {
	cmsMLU *mlu;

	mlu = cmsMLUalloc (NULL, 1);
	cmsMLUsetASCII (mlu, "en", "US", tag);
	cmsWriteTag (profile, sig, mlu);
	cmsMLUfree (mlu);
}

cmsHPROFILE srgb_linear() {
	return cmsOpenProfileFromMem(sRGB_elle_V4_g10_icc, sRGB_elle_V4_g10_icc_len);
}
cmsHPROFILE srgb_trc() {
	return cmsOpenProfileFromMem(sRGB_elle_V4_srgbtrc_icc, sRGB_elle_V4_srgbtrc_icc_len);
}
cmsHPROFILE srgb_trcv2() {
	return cmsOpenProfileFromMem(sRGB_elle_V2_srgbtrc_icc, sRGB_elle_V2_srgbtrc_icc_len);
}

cmsHPROFILE rec2020_linear() {
	return cmsOpenProfileFromMem(Rec2020_elle_V4_g10_icc, Rec2020_elle_V4_g10_icc_len);
}
cmsHPROFILE rec2020_trc() {
	return cmsOpenProfileFromMem(Rec2020_elle_V4_rec709_icc, Rec2020_elle_V4_rec709_icc_len);
}
cmsHPROFILE rec2020_trcv2() {
	return cmsOpenProfileFromMem(Rec2020_elle_V2_rec709_icc, Rec2020_elle_V2_rec709_icc_len);
}

cmsHPROFILE gray_linear() {
	return cmsOpenProfileFromMem(Gray_elle_V4_g10_icc, Gray_elle_V4_g10_icc_len);
}
cmsHPROFILE gray_srgbtrc() {
	return cmsOpenProfileFromMem(Gray_elle_V4_srgbtrc_icc, Gray_elle_V4_srgbtrc_icc_len);
}
cmsHPROFILE gray_rec709trc() {
	return cmsOpenProfileFromMem(Gray_elle_V4_rec709_icc, Gray_elle_V4_rec709_icc_len);
}
cmsHPROFILE gray_srgbtrcv2() {
	return cmsOpenProfileFromMem(Gray_elle_V2_srgbtrc_icc, Gray_elle_V2_srgbtrc_icc_len);
}
cmsHPROFILE gray_rec709trcv2() {
	return cmsOpenProfileFromMem(Gray_elle_V2_rec709_icc, Gray_elle_V2_rec709_icc_len);
}

cmsHPROFILE srgb_monitor_perceptual() {
	return cmsOpenProfileFromMem(sRGB_v4_ICC_preference_icc, sRGB_v4_ICC_preference_icc_len);
}

/* ---- NDE Convention 4: profile source <-> cmsHPROFILE (shared helper) ------
 *
 * The named built-ins map a stable token to a generator.  The table is the
 * single source of truth used by BOTH the command parser (which turns a CLI
 * token into a profile) and the NDE deserializer (which recreates the profile
 * from a stored "builtin:<name>" source), so the two can never diverge. */
typedef cmsHPROFILE (*icc_builtin_fn)(void);
static const struct { const char *name; icc_builtin_fn make; } icc_builtins[] = {
	{ "srgblinear",    srgb_linear },
	{ "srgb",          srgb_trc },
	{ "srgbv2",        srgb_trcv2 },
	{ "rec2020linear", rec2020_linear },
	{ "rec2020",       rec2020_trc },
	{ "rec2020v2",     rec2020_trcv2 },
	{ "graylinear",    gray_linear },
	{ "graysrgb",      gray_srgbtrc },
	{ "graysrgbv2",    gray_srgbtrcv2 },
	{ "grayrec2020",   gray_rec709trc },
	{ "grayrec2020v2", gray_rec709trcv2 },
	{ "srgbmonitor",   srgb_monitor_perceptual },
};

gchar *icc_source_for_builtin(const char *builtin_name) {
	return g_strdup_printf("builtin:%s", builtin_name);
}

gchar *icc_source_blob_from_profile(cmsHPROFILE profile) {
	if (!profile)
		return NULL;
	guint32 len = 0;
	unsigned char *bytes = get_icc_profile_data(profile, &len);
	if (!bytes || len == 0) {
		free(bytes);
		return NULL;
	}
	gchar *b64 = g_base64_encode(bytes, len);
	free(bytes);
	gchar *src = g_strconcat("blob:", b64, NULL);
	g_free(b64);
	return src;
}

/* Profiles up to this size are kept in the history itself */
#define ICC_BLOB_MAX (1024 * 1024)

gchar *icc_source_for_file(const char *path) {
	GStatBuf st;
	gchar *bytes = NULL, *src;
	gsize len = 0;
	if (!g_stat(path, &st) && st.st_size <= ICC_BLOB_MAX &&
			g_file_get_contents(path, &bytes, &len, NULL) && len > 0) {
		gchar *b64 = g_base64_encode((guchar *)bytes, len);
		src = g_strconcat("blob:", b64, NULL);
		g_free(b64);
	} else {
		gchar *full = g_canonicalize_filename(path, NULL);
		src = g_strconcat("file:", full, NULL);
		g_free(full);
	}
	g_free(bytes);
	return src;
}

cmsHPROFILE icc_profile_from_source(const char *source, const char *expect_sha256) {
	if (!source || !*source)
		return NULL;
	const char *builtin = source;
	if (g_str_has_prefix(source, "builtin:"))
		builtin = source + strlen("builtin:");
	else if (g_str_has_prefix(source, "file:")) {
		const char *path = source + strlen("file:");
		if (!*path)
			return NULL;
		gint64 size = 0;
		gchar *sha = nde_file_sha256(path, &size);
		if (!sha) {
			siril_log_error(_("ICC profile file missing or unreadable: %s\n"), path);
			return NULL;
		}
		gboolean ok = (!expect_sha256 || !*expect_sha256 ||
		               !g_ascii_strcasecmp(sha, expect_sha256));
		g_free(sha);
		if (!ok) {
			siril_log_error(_("ICC profile file changed since capture: %s\n"), path);
			return NULL;
		}
		return cmsOpenProfileFromFile(path, "r");
	}
	else if (g_str_has_prefix(source, "blob:")) {
		const char *b64 = source + strlen("blob:");
		gsize len = 0;
		guchar *bytes = g_base64_decode(b64, &len);
		if (!bytes || len == 0) {
			g_free(bytes);
			return NULL;
		}
		cmsHPROFILE p = cmsOpenProfileFromMem(bytes, (cmsUInt32Number)len);
		g_free(bytes);
		return p;
	}
	/* bare token or builtin: — look up the generator table */
	for (size_t i = 0; i < G_N_ELEMENTS(icc_builtins); i++) {
		if (!g_ascii_strcasecmp(builtin, icc_builtins[i].name))
			return icc_builtins[i].make();
	}
	return NULL;
}

void export_profile(cmsHPROFILE profile, const char *provided_filename) {
	char *filename = NULL, *path = NULL;
	if (provided_filename != NULL && provided_filename[0] != '\0') {
		filename = strdup(provided_filename);
	} else {
		filename = siril_color_profile_get_description(profile);
		if (!g_str_has_suffix(filename, ".icc")) {
			gchar* temp = g_strdup_printf("%s.icc", filename);
			g_free(filename);
			filename = strdup(temp);
			g_free(temp);
		}
	}
	path = g_build_filename(com.wd, filename, NULL);
	free(filename);
	if (cmsSaveProfileToFile(profile, path)) {
		siril_log_info(_("Exported ICC profile to %s\n"), path);
	} else {
		siril_log_error(_("Failed to export ICC profile to %s\n"), path);
	}
	free(path);
}

void lock_display_transform() {
	g_mutex_lock(&display_transform_mutex);
}
void unlock_display_transform() {
	g_mutex_unlock(&display_transform_mutex);
}

static cmsHTRANSFORM build_proofing_transform(gboolean float_input);

/* Number of LUT entries composed per call to lcms2. Keeps the planar scratch
 * small: the transform wants all 3 planes present even though only one is used. */
#define LUT_TRANSFORM_CHUNK 4096

/* Composes the display transform into the three freshly built display LUTs.
 *
 * index[c] maps 16-bit image values to 8-bit screen values for channel c;
 * fsrc[] holds the same mapping before quantisation, normalised to [0, 1].
 * Transforming fsrc rather than index means the encoding curve is evaluated at
 * full precision and the result is quantised once, at the end.
 *
 * The three channels are only ever composed together, from identical input:
 * per-channel LUTs differ only in unlinked STF, which is never composed. So one
 * transform with all three planes filled does the work of three, which is worth
 * having as it is by far the most expensive part of a LUT rebuild.
 *
 * Feeding the transform the 8-bit values instead restricts the composed LUT to
 * those output levels reachable from a 256-entry domain. For a linear-TRC image
 * on an sRGB-like monitor the encoding curve is near-vertical at the bottom, so
 * the reachable shadow levels are 0, 13, 22, 28, 34, ... - roughly 40 levels
 * across the lower half of the range instead of 128. That is the posterisation
 * reported in #1948.
 *
 * fsrc may be NULL, in which case the transform is composed from index[] itself
 * as it used to be. That is only worth avoiding when the source TRC is much
 * steeper than the monitor's: a linear TRC leaves gaps of 13 codes, gamma 1.4
 * and above leaves at most 3, which is not visible. See the caller.
 *
 * Only called when the image and monitor primaries match, so the transform is
 * diagonal and each output plane depends only on its own input plane.
 *
 * This must be locked by the display_transform_mutex, which remap_all_vports()
 * holds around its LUT rebuild */
void display_index_transform(const float *fsrc, BYTE *index[3]) {
	cmsHTRANSFORM transform;
	if (fsrc) {
		if (!com.gui_icc.proofing_lut_transform)
			com.gui_icc.proofing_lut_transform = build_proofing_transform(TRUE);
		transform = com.gui_icc.proofing_lut_transform;
	} else {
		transform = com.gui_icc.proofing_transform;
	}
	if (!transform)
		return;
	const size_t insize = fsrc ? sizeof(float) : sizeof(BYTE);
	char *in = malloc(3 * LUT_TRANSFORM_CHUNK * insize);
	BYTE *out = malloc(3 * LUT_TRANSFORM_CHUNK);
	if (!in || !out) {
		PRINT_ALLOC_ERR;
		free(in);
		free(out);
		return;
	}
	for (int pos = 0; pos <= USHRT_MAX; pos += LUT_TRANSFORM_CHUNK) {
		int n = min(LUT_TRANSFORM_CHUNK, USHRT_MAX + 1 - pos);
		/* index[0] is read for every plane, and is only written back below
		 * once the whole chunk has been read, so the aliasing is safe */
		for (int c = 0 ; c < 3 ; c++) {
			char *plane = in + (c * LUT_TRANSFORM_CHUNK * insize);
			if (fsrc)
				memcpy(plane, fsrc + pos, n * insize);
			else
				memcpy(plane, index[0] + pos, n * insize);
		}
		cmsDoTransformLineStride(transform, in, out, n, 1,
				LUT_TRANSFORM_CHUNK * 3 * insize, LUT_TRANSFORM_CHUNK * 3,
				LUT_TRANSFORM_CHUNK * insize, LUT_TRANSFORM_CHUNK);
		for (int c = 0 ; c < 3 ; c++)
			memcpy(index[c] + pos, out + (c * LUT_TRANSFORM_CHUNK), n);
	}
	free(in);
	free(out);
}

/* Deletes both cached display transforms. The display_transform_mutex must be
 * held by the caller wherever the display may be rendering concurrently. */
void clear_proofing_transforms() {
	if (com.gui_icc.proofing_transform) {
		cmsDeleteTransform(com.gui_icc.proofing_transform);
		com.gui_icc.proofing_transform = NULL;
	}
	if (com.gui_icc.proofing_lut_transform) {
		cmsDeleteTransform(com.gui_icc.proofing_lut_transform);
		com.gui_icc.proofing_lut_transform = NULL;
	}
	if (com.gui_icc.gamut_transform) {
		cmsDeleteTransform(com.gui_icc.gamut_transform);
		com.gui_icc.gamut_transform = NULL;
	}
	com.gui_icc.gamut_transform_tried = FALSE;
}

void icc_lock_monitor_profile(void)   { g_mutex_lock(&monitor_profile_mutex); }
void icc_unlock_monitor_profile(void) { g_mutex_unlock(&monitor_profile_mutex); }
void icc_lock_soft_proof_profile(void)   { g_mutex_lock(&soft_proof_profile_mutex); }
void icc_unlock_soft_proof_profile(void) { g_mutex_unlock(&soft_proof_profile_mutex); }

/* Builds the display transform. float_input selects the variant used to compose
 * the transform into the display LUT, which is fed unquantised stretch output;
 * everything else is identical to the 8-bit per-pixel variant. */
static cmsHTRANSFORM build_proofing_transform(gboolean float_input) {
	g_assert(com.gui_icc.monitor);
	/* The current image's profile is stored authoritatively on com.uniq.
	 * For non-current fits there is nothing to proof. */
	cmsHPROFILE src_profile = current_icc_profile();
	if (src_profile == NULL || !current_image_color_managed())
		return NULL;
	cmsUInt32Number flags = com.gui_icc.proofing_flags;
	if (icc_profile_is_linear(src_profile))
		flags |= cmsFLAGS_NOOPTIMIZE;
	if (com.gui_icc.gamut_check) {
		flags |= cmsFLAGS_GAMUTCHECK;
	}
	/* For FLIS the displayed composite is always RGB regardless of
	 * whether the underlying base data is mono.  For plain FITS we use
	 * gfit's channel count. */
	guint src_naxes2 = is_current_image_flis()
	                   ? flis_composite_naxes2()
	                   : (guint)(gfit ? gfit->naxes[2] : 1);
	cmsUInt32Number type;
	if (float_input)
		type = (src_naxes2 == 1 ? TYPE_GRAY_FLT : TYPE_RGB_FLT_PLANAR);
	else
		type = (src_naxes2 == 1 ? TYPE_GRAY_8 : TYPE_RGB_8_PLANAR);
	g_mutex_lock(&soft_proof_profile_mutex);
	g_mutex_lock(&monitor_profile_mutex);
	cmsHPROFILE proofing_transform = cmsCreateProofingTransformTHR(
						com.icc.context_single,
						src_profile,
						type,
						com.gui_icc.monitor,
						TYPE_RGB_8_PLANAR,
						(com.gui_icc.soft_proof && com.pref.icc.soft_proofing_profile_active) ? com.gui_icc.soft_proof : com.gui_icc.monitor,
						com.pref.icc.rendering_intent,
						com.pref.icc.proofing_intent,
						flags);
	g_mutex_unlock(&monitor_profile_mutex);
	g_mutex_unlock(&soft_proof_profile_mutex);
	return proofing_transform;
}

cmsHTRANSFORM initialize_proofing_transform() {
	return build_proofing_transform(FALSE);
}

/* Builds the transform for the modes whose output is display-referred but whose
 * chromaticity still means something - currently linked autostretch.
 *
 * It maps the image's primaries onto the monitor's while leaving tone alone, by
 * transforming from a synthetic profile that carries the image's colorants and
 * the *monitor's* tone curves. Both ends then share a TRC, so the decode and the
 * encode cancel and only the colorant matrix survives.
 *
 * The full transform is wrong here because its encoding curve would run over
 * values the autostretch has already mapped to display code values, which is
 * what makes the TRC half meaningless in those modes. Skipping the transform
 * altogether is also wrong: it renders the image's numbers through the monitor's
 * primaries, mis-stating every hue and saturation - very visible on the P3
 * panels now common in laptops.
 *
 * Builds the synthetic profile by copying tags rather than going through
 * cmsCreateRGBProfile(): the colorant tags are already adapted to the D50 PCS,
 * so feeding them back as xyY primaries would adapt them a second time.
 *
 * Returns NULL if either profile is not a matrix-shaper and so has no colorant
 * or TRC tags to copy, leaving the caller to fall back. */
static cmsHTRANSFORM build_gamut_transform() {
	/* As in build_proofing_transform(), the current image's profile lives
	 * authoritatively on com.uniq, not on gfit. */
	cmsHPROFILE src_profile = current_icc_profile();
	if (!src_profile || !current_image_color_managed() || !com.gui_icc.monitor)
		return NULL;

	g_mutex_lock(&soft_proof_profile_mutex);
	g_mutex_lock(&monitor_profile_mutex);

	cmsHTRANSFORM transform = NULL;
	cmsHPROFILE synthetic = NULL;
	const cmsTagSignature colorants[3] = { cmsSigRedColorantTag,
			cmsSigGreenColorantTag, cmsSigBlueColorantTag };
	const cmsTagSignature trcs[3] = { cmsSigRedTRCTag, cmsSigGreenTRCTag,
			cmsSigBlueTRCTag };

	for (int i = 0 ; i < 3 ; i++) {
		if (!cmsIsTag(src_profile, colorants[i]) ||
				!cmsIsTag(com.gui_icc.monitor, trcs[i]))
			goto out;
	}
	if (!cmsIsTag(src_profile, cmsSigMediaWhitePointTag))
		goto out;

	synthetic = cmsCreateProfilePlaceholder(com.icc.context_single);
	if (!synthetic)
		goto out;
	cmsSetProfileVersion(synthetic, 4.3);
	cmsSetDeviceClass(synthetic, cmsSigDisplayClass);
	cmsSetColorSpace(synthetic, cmsSigRgbData);
	cmsSetPCS(synthetic, cmsSigXYZData);
	if (!cmsWriteTag(synthetic, cmsSigMediaWhitePointTag,
			cmsReadTag(src_profile, cmsSigMediaWhitePointTag)))
		goto out;
	for (int i = 0 ; i < 3 ; i++) {
		if (!cmsWriteTag(synthetic, colorants[i],
					cmsReadTag(src_profile, colorants[i])) ||
				!cmsWriteTag(synthetic, trcs[i],
					cmsReadTag(com.gui_icc.monitor, trcs[i])))
			goto out;
	}

	/* No cmsFLAGS_NOOPTIMIZE: that is set for linear sources to keep precision
	 * on a steep encoding curve, and this transform has no encoding curve left
	 * to be steep - the two cancel. */
	cmsUInt32Number flags = com.gui_icc.proofing_flags;
	if (com.gui_icc.gamut_check)
		flags |= cmsFLAGS_GAMUTCHECK;
	transform = cmsCreateProofingTransformTHR(com.icc.context_single,
			synthetic, TYPE_RGB_8_PLANAR,
			com.gui_icc.monitor, TYPE_RGB_8_PLANAR,
			(com.gui_icc.soft_proof && com.pref.icc.soft_proofing_profile_active)
				? com.gui_icc.soft_proof : com.gui_icc.monitor,
			com.pref.icc.rendering_intent, com.pref.icc.proofing_intent, flags);

out:
	if (synthetic)
		cmsCloseProfile(synthetic);
	g_mutex_unlock(&monitor_profile_mutex);
	g_mutex_unlock(&soft_proof_profile_mutex);
	if (!transform)
		siril_log_debug("gamut-only transform unavailable, falling back\n");
	return transform;
}

/* Cached accessor for the above. Returns NULL if it could not be built, which
 * the caller must treat as "use the full transform instead".
 *
 * The caller MUST hold the display transform mutex, and must keep holding it
 * for as long as it uses the returned handle: clear_proofing_transforms()
 * deletes the cached transforms under the same mutex, so both the lazy build
 * here and every use of the handle have to sit inside one locked region.
 * (This used to self-lock with an unlocked fast-path test, but that could
 * return a handle whose deletion was already in flight, and the fast path
 * itself raced clear_proofing_transforms() resetting gamut_transform_tried.) */
cmsHTRANSFORM get_gamut_transform() {
	if (!com.gui_icc.gamut_transform_tried) {
		com.gui_icc.gamut_transform = build_gamut_transform();
		com.gui_icc.gamut_transform_tried = TRUE;
	}
	return com.gui_icc.gamut_transform;
}

//Two functions to check if profiles are RGB or Gray
gboolean siril_color_profile_is_rgb(cmsHPROFILE profile) {
	return (cmsGetColorSpace (profile) == cmsSigRgbData);
}

static gboolean siril_color_profile_is_gray(cmsHPROFILE profile) {
	return (cmsGetColorSpace (profile) == cmsSigGrayData);
}

/* Check if a provided filename is non-null and points to a file that exists */
static gboolean validate_profile(gchar* filename) {
	if (!filename)
		return FALSE;
	if (filename[0] == '\0')
		return FALSE;
	if (!g_file_test(filename, G_FILE_TEST_EXISTS))
		return FALSE;
	return TRUE;
}

// Compares the colorant primaries of 2 profiles to see if they are the same
// Returns TRUE if they are the same or FALSE otherwise
// An optional third profile can be used to check soft proofing mode too
gboolean same_primaries(cmsHPROFILE a, cmsHPROFILE b, cmsHPROFILE c) {
	if (!(a && b))
		return FALSE;
	if (!(cmsIsTag(a, cmsSigRedColorantTag) && cmsIsTag(b, cmsSigRedColorantTag) &&
		cmsIsTag(a, cmsSigGreenColorantTag) && cmsIsTag(b, cmsSigGreenColorantTag) &&
		cmsIsTag(a, cmsSigBlueColorantTag) && cmsIsTag(b, cmsSigBlueColorantTag) &&
		((com.pref.icc.proofing_intent != INTENT_ABSOLUTE_COLORIMETRIC) | ((com.pref.icc.proofing_intent == INTENT_ABSOLUTE_COLORIMETRIC) && (cmsIsTag(a, cmsSigMediaWhitePointTag) && cmsIsTag(b, cmsSigMediaWhitePointTag))))))
		return FALSE; // Can't tell, so err on safe side and return FALSE
	cmsCIEXYZ *a_r = cmsReadTag(a, cmsSigRedColorantTag);
	cmsCIEXYZ *b_r = cmsReadTag(b, cmsSigRedColorantTag);
	cmsCIEXYZ *a_g = cmsReadTag(a, cmsSigGreenColorantTag);
	cmsCIEXYZ *b_g = cmsReadTag(b, cmsSigGreenColorantTag);
	cmsCIEXYZ *a_b = cmsReadTag(a, cmsSigBlueColorantTag);
	cmsCIEXYZ *b_b = cmsReadTag(b, cmsSigBlueColorantTag);
	cmsCIEXYZ *a_w = cmsReadTag(a, cmsSigMediaWhitePointTag);
	cmsCIEXYZ *b_w = cmsReadTag(b, cmsSigMediaWhitePointTag);
	if (memcmp(a_r, b_r, sizeof(cmsCIEXYZ)) ||
			memcmp(a_g, b_g, sizeof(cmsCIEXYZ)) ||
			memcmp(a_b, b_b, sizeof(cmsCIEXYZ)) ||
			((com.pref.icc.proofing_intent == INTENT_ABSOLUTE_COLORIMETRIC) && memcmp(a_w, b_w, sizeof(cmsCIEXYZ))))
		return FALSE;
	if (c) {
		if (!(cmsIsTag(c, cmsSigRedColorantTag) &&
				cmsIsTag(c, cmsSigGreenColorantTag) &&
				cmsIsTag(c, cmsSigBlueColorantTag)) &&
				((com.pref.icc.proofing_intent != INTENT_ABSOLUTE_COLORIMETRIC) | ((com.pref.icc.proofing_intent == INTENT_ABSOLUTE_COLORIMETRIC) && cmsIsTag(c, cmsSigMediaWhitePointTag))))
		return FALSE; // Can't tell, so err on safe side and return FALSE
		cmsCIEXYZ *c_r = cmsReadTag(c, cmsSigRedColorantTag);
		cmsCIEXYZ *c_g = cmsReadTag(c, cmsSigGreenColorantTag);
		cmsCIEXYZ *c_b = cmsReadTag(c, cmsSigBlueColorantTag);
		cmsCIEXYZ *c_w = cmsReadTag(c, cmsSigMediaWhitePointTag);
		if (memcmp(a_r, c_r, sizeof(cmsCIEXYZ)) ||
				memcmp(a_g, c_g, sizeof(cmsCIEXYZ)) ||
				memcmp(a_b, c_b, sizeof(cmsCIEXYZ)) ||
				((com.pref.icc.proofing_intent == INTENT_ABSOLUTE_COLORIMETRIC) && memcmp(a_w, c_w, sizeof(cmsCIEXYZ))))
			return FALSE;
	}
	siril_log_debug("Primaries are the same\n");
	return TRUE;
}

void reset_icc_transforms() {
	g_mutex_lock(&display_transform_mutex);
//	if (gfit->color_managed) {
		clear_proofing_transforms();
//	}
	com.gui_icc.same_primaries = FALSE;
	com.gui_icc.profile_changed = TRUE;
	g_mutex_unlock(&display_transform_mutex);
}

void validate_custom_profiles() {
	if (com.pref.icc.icc_path_monitor && com.pref.icc.icc_path_monitor[0] != '\0' && com.pref.icc.custom_monitor_profile_active) {
		g_mutex_lock(&monitor_profile_mutex);
		if (validate_profile(com.pref.icc.icc_path_monitor)) {
			if (com.gui_icc.monitor)
				cmsCloseProfile(com.gui_icc.monitor);
			com.gui_icc.monitor = cmsOpenProfileFromFile(com.pref.icc.icc_path_monitor, "r");
			if (!com.gui_icc.monitor) {
				com.gui_icc.monitor = com.pref.icc.rendering_intent == INTENT_PERCEPTUAL ? srgb_monitor_perceptual() : srgb_trc();
				siril_log_error(_("Error opening custom monitor profile. "
								"Monitor profile set to sRGB.\n"));
			}
		} else {
			if (com.gui_icc.monitor)
				cmsCloseProfile(com.gui_icc.monitor);
			com.gui_icc.monitor = srgb_trc();
			siril_log_warning(_("Warning: custom monitor profile set but could not "
								"be loaded. Display will use a sRGB profile with "
								"the standard sRGB TRC.\n"));
		}
		g_mutex_unlock(&monitor_profile_mutex);
	} else {
		g_mutex_lock(&monitor_profile_mutex);
		if (com.gui_icc.monitor)
			cmsCloseProfile(com.gui_icc.monitor);
		com.gui_icc.monitor = com.pref.icc.rendering_intent == INTENT_PERCEPTUAL ? srgb_monitor_perceptual() : srgb_trc();
		g_mutex_unlock(&monitor_profile_mutex);
	}

	if (com.pref.icc.icc_path_soft_proof && com.pref.icc.icc_path_soft_proof[0] != '\0') {
		g_mutex_lock(&soft_proof_profile_mutex);
		if (validate_profile(com.pref.icc.icc_path_soft_proof)) {
			if (com.gui_icc.soft_proof)
				cmsCloseProfile(com.gui_icc.soft_proof);
			com.gui_icc.soft_proof = cmsOpenProfileFromFile(com.pref.icc.icc_path_soft_proof, "r");
		} else {
			if (com.gui_icc.soft_proof)
				cmsCloseProfile(com.gui_icc.soft_proof);
			com.gui_icc.soft_proof = NULL;
			siril_log_warning(_("Warning: soft proofing profile set but could not "
								"be loaded. Soft proofing will be unavailable.\n"));
		}
		g_mutex_unlock(&soft_proof_profile_mutex);
	}

	g_mutex_lock(&default_profiles_mutex);
	if (com.pref.icc.working_gamut == TYPE_SRGB) {
		if (com.icc.working_standard)
			cmsCloseProfile(com.icc.working_standard);
		com.icc.working_standard = srgb_trc();
		if (com.icc.working_out)
			cmsCloseProfile(com.icc.working_out);
		com.icc.working_out = srgb_trcv2();
		if (com.icc.mono_standard)
			cmsCloseProfile(com.icc.mono_standard);
		com.icc.mono_standard = gray_srgbtrc();
		if (com.icc.mono_out)
			cmsCloseProfile(com.icc.mono_out);
		com.icc.mono_out = gray_srgbtrcv2();
	} else if (com.pref.icc.working_gamut == TYPE_REC2020) {
		if (com.icc.working_standard)
			cmsCloseProfile(com.icc.working_standard);
		com.icc.working_standard = rec2020_trc();
		if (com.icc.working_out)
			cmsCloseProfile(com.icc.working_out);
		com.icc.working_out = rec2020_trcv2();
		if (com.icc.mono_standard)
			cmsCloseProfile(com.icc.mono_standard);
		com.icc.mono_standard = gray_rec709trc();
		if (com.icc.mono_out)
			cmsCloseProfile(com.icc.mono_out);
		com.icc.mono_out = gray_rec709trcv2();
	} else {
		if (validate_profile(com.pref.icc.custom_icc_trc)) {
			if (com.icc.working_standard)
				cmsCloseProfile(com.icc.working_standard);
			com.icc.working_standard = cmsOpenProfileFromFile(com.pref.icc.custom_icc_trc, "r");
			if (!com.icc.working_standard) {
				com.icc.working_standard = srgb_trc();
				siril_log_error(_("Error opening nonlinear working profile. Profile set to sRGB.\n"));
			}
		} else {
			com.icc.working_standard = srgb_trc();
		}
		if (com.icc.working_out)
			cmsCloseProfile(com.icc.working_out);
		com.icc.working_out = copyICCProfile(com.icc.working_standard);

		if (validate_profile(com.pref.icc.custom_icc_gray)) {
			if (com.icc.mono_standard)
				cmsCloseProfile(com.icc.mono_standard);
			com.icc.mono_standard = cmsOpenProfileFromFile(com.pref.icc.custom_icc_gray, "r");
			if (!com.icc.mono_standard) {
				com.icc.mono_standard = gray_srgbtrc();
				siril_log_error(_("Error opening matched grayscale working profile. Profile set to Gray with sRGB tone response curve.\n"));
			}
		} else {
			com.icc.mono_standard = gray_srgbtrc();
		}
		com.icc.mono_out = copyICCProfile(com.icc.mono_standard);
	}
	g_mutex_unlock(&default_profiles_mutex);
}

/* lcms2 itself ignores the flag for the absolute intent.  The flags are used with
 * several intents, not only with that of the display. */
gboolean icc_update_rendering_flags(void) {
	const cmsUInt32Number bpc = com.pref.icc.rendering_bpc ? cmsFLAGS_BLACKPOINTCOMPENSATION : 0;
	const cmsUInt32Number rendering = (com.icc.rendering_flags & ~cmsFLAGS_BLACKPOINTCOMPENSATION) | bpc;
	const cmsUInt32Number proofing = cmsFLAGS_SOFTPROOFING | bpc;
	const gboolean changed = rendering != com.icc.rendering_flags || proofing != com.gui_icc.proofing_flags;
	com.icc.rendering_flags = rendering;
	com.gui_icc.proofing_flags = proofing;
	return changed;
}

void initialize_profiles_and_transforms() {
	// Enable the fast float plugin (as long as the OS / lcms2 version blacklist isn't triggered)
#ifndef EXCLUDE_FF
	com.icc.context_single = cmsCreateContext(cmsFastFloatExtensions(), NULL);
	com.icc.context_threaded = cmsCreateContext(cmsFastFloatExtensions(), NULL);
	cmsPluginTHR(com.icc.context_threaded, cmsThreadedExtensions(CMS_THREADED_GUESS_MAX_THREADS, 0));
#else
	com.icc.context_single = cmsCreateContext(NULL, NULL);
	com.icc.context_threaded = cmsCreateContext(cmsThreadedExtensions(CMS_THREADED_GUESS_MAX_THREADS, 0));
#endif

	// Initialize FITS sRGB hint
	com.icc.srgb_hint = FALSE;

	// Set alarm codes for soft proof out-of-gamut warning
	cmsUInt16Number alarmcodes[16] = { 65535, 0, 65535, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
	cmsSetAlarmCodesTHR(com.icc.context_single, alarmcodes); // Out of gamut colours will be shown in magenta

	icc_update_rendering_flags();

	// Working profiles
	com.icc.mono_linear = gray_linear();
	com.icc.srgb_profile = srgb_trc();

	// Target profiles for embedding in saved files
	com.icc.srgb_out = srgb_trcv2();
	com.icc.mono_out = gray_srgbtrcv2();

	validate_custom_profiles();

	// ICC availability
	gboolean available = (com.icc.mono_linear && com.icc.working_standard && com.icc.mono_standard && com.icc.working_out && com.icc.mono_out);
	gboolean gui_available = available && com.gui_icc.monitor;
	if ((com.headless && !available) || (!com.headless && !gui_available)) {
		siril_log_error(_("Error: standard color management profiles "
							"could not be loaded. Cannot continue. "
							"Please report this error.\n"));
		exit(1);
	} else {
		siril_log_message(_("Color management active.\n"));
#ifdef HAVE_LIBJPEG
#if LIBJPEG_TURBO_VERSION_NUMBER >= 2000000
		siril_log_message(_("JPEG ICC profiles supported.\n"));
#else
		siril_log_message(_("JPEG ICC profiles unsupported: libjpeg-turbo 2.0.0 or higher is required.\n"));
#endif
#endif
	}
	if (gui_available) {
		com.gui_icc.same_primaries = FALSE;
		com.gui_icc.profile_changed = TRUE;
	}
}

void cleanup_common_profiles() {
	if (com.icc.mono_linear)
		cmsCloseProfile(com.icc.mono_linear);
	if (com.icc.working_standard)
		cmsCloseProfile(com.icc.working_standard);
	if (com.icc.mono_standard)
		cmsCloseProfile(com.icc.mono_standard);
	if (com.icc.srgb_profile)
		cmsCloseProfile(com.icc.srgb_profile);
	if (com.icc.srgb_out)
		cmsCloseProfile(com.icc.srgb_out);
	if (com.icc.working_out)
		cmsCloseProfile(com.icc.working_out);
	if (com.icc.mono_out)
		cmsCloseProfile(com.icc.mono_out);
	if (com.gui_icc.monitor)
		cmsCloseProfile(com.gui_icc.monitor);
	if (com.gui_icc.soft_proof)
		cmsCloseProfile(com.gui_icc.soft_proof);
	clear_proofing_transforms();
	memset(&com.gui_icc, 0, sizeof(struct gui_icc));
	if (com.icc.context_single)
		cmsDeleteContext(com.icc.context_single);
	if (com.icc.context_threaded)
		cmsDeleteContext(com.icc.context_threaded);
	memset(&com.icc, 0, sizeof(struct common_icc));
	siril_log_debug("ICC profiles cleaned up\n");
}

cmsUInt32Number get_planar_formatter_type(cmsColorSpaceSignature tgt, data_type t, gboolean force_16) {
	if (force_16)
		t = DATA_USHORT;
	switch (tgt) {
		case cmsSigGrayData:
			return (t == DATA_FLOAT ? TYPE_GRAY_FLT : TYPE_GRAY_16);
		case cmsSigRgbData:
			return (t == DATA_FLOAT ? TYPE_RGB_FLT_PLANAR : TYPE_RGB_16_PLANAR);
		case cmsSigXYZData:
			return (t == DATA_FLOAT ? TYPE_XYZ_FLT_PLANAR : TYPE_XYZ_16_PLANAR);
		case cmsSigLabData:
			return (t == DATA_FLOAT ? TYPE_Lab_FLT_PLANAR : TYPE_Lab_16_PLANAR);
		case cmsSigLuvData:
			return (t == DATA_FLOAT ? TYPE_Luv_FLT_PLANAR : TYPE_Luv_16_PLANAR);
		case cmsSigYCbCrData:
			return (t == DATA_FLOAT ? TYPE_YCbCr_FLT_PLANAR : TYPE_YCbCr_16_PLANAR);
		case cmsSigYxyData:
			return (t == DATA_FLOAT ? TYPE_Yxy_FLT_PLANAR : TYPE_Yxy_16_PLANAR);
		case cmsSigHsvData:
			return (t == DATA_FLOAT ? TYPE_HSV_FLT_PLANAR : TYPE_HSV_16_PLANAR);
		case cmsSigHlsData:
			return (t == DATA_FLOAT ? TYPE_HLS_FLT_PLANAR : TYPE_HLS_16_PLANAR);
		case cmsSigCmyData:
			return (t == DATA_FLOAT ? TYPE_CMY_FLT_PLANAR : TYPE_CMY_16_PLANAR);
		default:
			return 0;
	}
}

/* Even for mono images with a Gray profile, the display datatype is always RGB;
 * lcms2 takes care of populating all 3 output channels for us.
 */
cmsHTRANSFORM initialize_display_transform() {
	g_assert(com.gui_icc.monitor);
	cmsHTRANSFORM transform = NULL;
	cmsHPROFILE src = current_icc_profile();
	if (src == NULL || !current_image_color_managed()) {
		siril_log_debug("NULL display transform\n");
		return NULL;
	}
	cmsUInt32Number gfit_signature = cmsGetColorSpace(src);
	cmsUInt32Number srctype = get_planar_formatter_type(gfit_signature, gfit->type, TRUE);
	g_mutex_lock(&monitor_profile_mutex);
	// The display transform is always single threaded as OpenMP is used within the remap function
	transform = cmsCreateTransformTHR(com.icc.context_single, src, srctype, com.gui_icc.monitor, TYPE_RGB_16_PLANAR, com.pref.icc.rendering_intent, com.icc.rendering_flags);
	g_mutex_unlock(&monitor_profile_mutex);
	if (transform == NULL)
		siril_log_error("Error: failed to create display_transform!\n");
	else
		siril_log_debug("Display transform created (current image profile to com.gui_icc.monitor)\n");
	return transform;
}

cmsHTRANSFORM initialize_export8_transform(fits* fit, gboolean threaded) {
	g_assert(com.icc.working_standard);
	cmsHTRANSFORM transform = NULL;
	/* Only the current image has a profile; without one we can't build
	 * the transform.  Sequence-export paths don't go through here. */
	cmsHPROFILE src = fit_get_icc_profile(fit);
	if (src == NULL || !fit_get_color_managed(fit))
		return NULL;
	cmsUInt32Number fit_signature = cmsGetColorSpace(src);
	cmsUInt32Number srctype = get_planar_formatter_type(fit_signature, fit->type, TRUE);
	cmsUInt32Number desttype = (fit->naxes[2] == 1 ? TYPE_GRAY_16 : TYPE_RGB_16_PLANAR);
	transform = sirilCreateTransformTHR((threaded ? com.icc.context_threaded : com.icc.context_single), src, srctype, (fit->naxes[2] == 3 ? com.icc.working_standard : com.icc.mono_standard), desttype, com.pref.icc.rendering_intent, com.icc.rendering_flags);
	if (transform == NULL)
		siril_log_error("Error: failed to create export colorspace transform!\n");
	return transform;
}

/* Refreshes the display and proofing transforms after a profile is changed.
 * Source profile is always com.uniq's (no per-layer profile in any image
 * type now). */
void refresh_icc_transforms() {
	if (!com.headless) {
		com.gui_icc.same_primaries = same_primaries(current_icc_profile(), com.gui_icc.monitor, (com.gui_icc.soft_proof && com.pref.icc.soft_proofing_profile_active) ? com.gui_icc.soft_proof : NULL);
		g_mutex_lock(&display_transform_mutex);
		clear_proofing_transforms();
		com.gui_icc.proofing_transform = initialize_proofing_transform();
		g_mutex_unlock(&display_transform_mutex);
		com.gui_icc.profile_changed = TRUE;

	}
	if (gui_iface.is_preview_active())
		gui_iface.copy_gfit_icc_to_backup();
	gui_iface.check_icc_identical_to_monitor();
}

// Returns the full ICC profile data
unsigned char* get_icc_profile_data(cmsHPROFILE profile, guint32 *len) {
	if (!profile)
		return NULL;
	unsigned char* block = NULL;
	cmsUInt32Number length;
	cmsBool ret = cmsSaveProfileToMem(profile, NULL, &length);
	if (length > 0) {
		block = malloc(length * sizeof(BYTE));
		ret = cmsSaveProfileToMem(profile, (void*) block, &length);
	}
	if (!ret) {
		siril_log_debug("Error preparing ICC profile for embedding...\n");
		return NULL;
	}
	*len = length;
	return block;
}

/* Whether @card is the text of an operation with a file: "%s" in @format, or its
 * translation, is the name, which can have any words in it */
static gboolean card_names_file(const char *card, const char *format) {
	const char *formats[] = { format, _(format) };
	for (int i = 0; i < G_N_ELEMENTS(formats); i++) {
		const char *name = strstr(formats[i], "%s");
		if (name && name > formats[i] && !strncmp(card, formats[i], name - formats[i]))
			return TRUE;
	}
	return FALSE;
}

/* Whether @text has @word as a word, and a value after it like "=0.5" or ": 3".  It can
 * be the first part of a word that ends with a colon, "Asinh-transformatie:". */
static gboolean has_word_with_value(const char *text, const char *word) {
	for (const char *p = text; (p = strstr(p, word)); p++) {
		const char *end = p + strlen(word);
		if (*end == '-') {
			const char *rest = end + 1;
			while (g_ascii_isalpha(*rest))
				rest++;
			if (*rest == ':')
				end = rest;
		}
		if ((p > text && p[-1] != ' ' && p[-1] != '(') || (*end && !strchr(" (:=,", *end)))
			continue;
		for (const char *v = end; (v = strpbrk(v, ":=")); ) {
			v += strspn(v, ":= ");
			v += *v == '-';
			if (g_ascii_isdigit(*v))
				return TRUE;
		}
	}
	return FALSE;
}

/* Intended for use if a fits has no profile, to decide what to assign.
 * This is not definitive, but it checks the FITS header HISTORY for signs of
 * GHT, Asinh or Histogram stretches (or autostretches) having been applied.
 * The name of a file or a script is no such sign: all versions of Siril wrote these
 * operations with their values.
 */
static gboolean fit_appears_stretched(fits* fit) {
	static const char *const with_file[] = { N_("Image addition of %s"), N_("Image subtraction of %s"),
		N_("Image multiplication by %s"), N_("Image division by %s"), N_("Opened '%s'") };
	static const char *const stretch[] = { "Histogram Transf.", "Asinh", "Midtones", "Autostretch", "AutoGHS", "GHS" };
	for (const GSList *l = fit->history; l; l = l->next) {
		const char *card = l->data;
		gboolean skip = strstr(card, "LINEAR BP") != NULL;
		for (int i = 0; i < G_N_ELEMENTS(with_file) && !skip; i++)
			skip = card_names_file(card, with_file[i]);
		for (int i = 0; i < G_N_ELEMENTS(stretch) && !skip; i++)
			if (has_word_with_value(card, stretch[i]))
				return TRUE;
	}
	return FALSE;
}

/* Whether the last thing that was done is the extraction of a channel.  The texts are
 * those of extract_channels_worker() and of its commands; a file name can have the word.
 * The colon of Chinese has three bytes, which are blanks in a card. */
static gboolean is_extracted_channel(const fits *fit) {
	const char *card = fit->naxes[2] == 1 && fit->history ? g_slist_last(fit->history)->data : "";
	if (!g_str_has_prefix(card, "Extraction"))
		return FALSE;
	card += strlen("Extraction");
	const size_t blanks = strspn(card, " ");
	return card[blanks] == ':' || blanks >= 3 || g_str_has_prefix(card, "\xef\xbc\x9a");
}

/* Adapted from GIMP code */
cmsBool icc_profile_is_linear(cmsHPROFILE profile) {
	if (profile == NULL)
		return FALSE;
	cmsToneCurve *curve;
	if (! cmsIsMatrixShaper (profile))
		return FALSE;

	if (cmsIsCLUT (profile, INTENT_PERCEPTUAL, LCMS_USED_AS_INPUT))
		return FALSE;

	if (cmsIsCLUT (profile, INTENT_PERCEPTUAL, LCMS_USED_AS_OUTPUT))
		return FALSE;

	if (siril_color_profile_is_rgb (profile))
		{
		curve = cmsReadTag(profile, cmsSigRedTRCTag);
		if (curve == NULL || ! cmsIsToneCurveLinear (curve))
			return FALSE;

		curve = cmsReadTag (profile, cmsSigGreenTRCTag);
		if (curve == NULL || ! cmsIsToneCurveLinear (curve))
			return FALSE;

		curve = cmsReadTag (profile, cmsSigBlueTRCTag);
		if (curve == NULL || ! cmsIsToneCurveLinear (curve))
			return FALSE;
		}
	else if (siril_color_profile_is_gray (profile))
		{
		curve = cmsReadTag(profile, cmsSigGrayTRCTag);
		if (curve == NULL || ! cmsIsToneCurveLinear (curve))
			return FALSE;
		}
	else
		{
		return FALSE;
		}

	return TRUE;
}

/* Thin shim — fit_icc_is_linear is deprecated; callers should switch to
 * icc_profile_is_linear(profile) once they've sourced the right profile
 * (from com.uniq for the current image, or per-buffer for intermediates).
 * Kept temporarily for the few remaining call sites that still pass a fits. */
cmsBool fit_icc_is_linear(fits *fit) {
	if (fit_is_current_image(fit))
		return icc_profile_is_linear(current_icc_profile())
		    && current_image_color_managed();
	return FALSE;
}

static gboolean siril_color_profile_get_rgb_matrix_colorants_d50 (cmsHPROFILE profile, cmsCIEXYZTRIPLE *XYZtriple, cmsCIEXYZ *whitepoint) {
	double redrgb[3] = { 1.0, 0.0, 0.0 };
	double greenrgb[3] = { 0.0, 1.0, 0.0 };
	double bluergb[3] = { 0.0, 0.0, 1.0 };
	double whitergb[3] = { 1.0, 1.0, 1.0 };

	// Create D50 XYZ profile (ICC PCS standard)
	cmsHPROFILE profileXYZ = cmsCreateXYZProfile();

	// Create transform WITH chromatic adaptation enabled (default behavior)
	// This ensures colorants are adapted to D50
	cmsHTRANSFORM transform = cmsCreateTransformTHR(com.icc.context_single,
	                                               profile, TYPE_RGB_DBL,
	                                               profileXYZ, TYPE_XYZ_DBL,
	                                               INTENT_RELATIVE_COLORIMETRIC,
	                                               cmsFLAGS_NOCACHE);

	cmsCloseProfile(profileXYZ);

	if (!transform) {
		return FALSE;
	}

	// Transform the primaries and white point
	// These will be automatically adapted to D50 by LCMS2
	cmsDoTransform(transform, &redrgb, &XYZtriple->Red, 1);
	cmsDoTransform(transform, &greenrgb, &XYZtriple->Green, 1);
	cmsDoTransform(transform, &bluergb, &XYZtriple->Blue, 1);
	cmsDoTransform(transform, &whitergb, whitepoint, 1);

	cmsDeleteTransform(transform);

	// Set the whitepoint to D50 since that's what the colorants are adapted to
	whitepoint->X = 0.9642;
	whitepoint->Y = 1.0000;
	whitepoint->Z = 0.8249;

	return TRUE;
}

static void siril_color_profile_set_tag (cmsHPROFILE profile,
								cmsTagSignature sig,
								const gchar *tag) {
	cmsMLU *mlu;

	mlu = cmsMLUalloc (NULL, 1);
	cmsMLUsetASCII (mlu, "en", "US", tag);
	cmsWriteTag (profile, sig, mlu);
	cmsMLUfree (mlu);
}

static void siril_color_profile_make_tag (cmsHPROFILE profile,
								cmsTagSignature sig,
								const gchar *siril_tag,
								const gchar *siril_prefix,
								const gchar *siril_prefix_alt,
								const gchar *original_tag) {
	if (! original_tag || ! strlen (original_tag) ||
		! strcmp (original_tag, siril_tag)) {
		/* if there is no original tag (or it is the same as the new
		* tag), just use the new tag
		*/

		siril_color_profile_set_tag (profile, sig, siril_tag);
	} else {
		/* otherwise prefix the existing tag with a siril prefix
		* indicating that the profile has been generated
		*/

		if (g_str_has_prefix (original_tag, siril_prefix)) {
			/* don't add multiple siril prefixes */
			siril_color_profile_set_tag (profile, sig, original_tag);
		}else if (siril_prefix_alt &&
				g_str_has_prefix (original_tag, siril_prefix_alt)) {
			/* replace siril prefix_alt by prefix */
			gchar *new_tag = g_strconcat (siril_prefix,
											original_tag + strlen (siril_prefix_alt),
											NULL);

			siril_color_profile_set_tag (profile, sig, new_tag);
			g_free (new_tag);
		} else {
			gchar *new_tag = g_strconcat (siril_prefix,
											original_tag,
											NULL);

			siril_color_profile_set_tag (profile, sig, new_tag);
			g_free (new_tag);
		}
	}
}

cmsHPROFILE siril_color_profile_linear_from_color_profile (cmsHPROFILE profile) {
	cmsHPROFILE target_profile;
	cmsCIEXYZTRIPLE XYZtriple;
	cmsCIEXYZ whitepoint;
	cmsToneCurve *curve;

	if (siril_color_profile_is_rgb (profile)) {
		if (! siril_color_profile_get_rgb_matrix_colorants_d50 (profile, &XYZtriple, &whitepoint))
			return NULL;
	} else if (siril_color_profile_is_gray (profile)) {
		// For grayscale profiles, use D50 whitepoint
		whitepoint.X = 0.9642;
		whitepoint.Y = 1.0000;
		whitepoint.Z = 0.8249;
	} else {
		return NULL;
	}

	target_profile = cmsCreateProfilePlaceholder (0);
	if (!target_profile)
		return NULL;

	cmsSetProfileVersion (target_profile, 4.3);
	cmsSetDeviceClass (target_profile, cmsSigDisplayClass);
	cmsSetPCS (target_profile, cmsSigXYZData);

	// Use D50 whitepoint - this matches the adapted colorants
	cmsWriteTag (target_profile, cmsSigMediaWhitePointTag, &whitepoint);

	curve = cmsBuildGamma (NULL, 1.00);
	if (!curve) {
		cmsCloseProfile(target_profile);
		return NULL;
	}

	siril_color_profile_make_tag (target_profile, cmsSigProfileDescriptionTag,
									"linear TRC from unnamed profile",
									"linear TRC from ",
									"linear TRC from ",
									siril_color_profile_get_description (profile));

	if (siril_color_profile_is_rgb (profile)) {
		cmsSetColorSpace (target_profile, cmsSigRgbData);

		// Use the D50-adapted colorants
		cmsWriteTag (target_profile, cmsSigRedColorantTag,   &XYZtriple.Red);
		cmsWriteTag (target_profile, cmsSigGreenColorantTag, &XYZtriple.Green);
		cmsWriteTag (target_profile, cmsSigBlueColorantTag,  &XYZtriple.Blue);
		cmsWriteTag (target_profile, cmsSigRedTRCTag,   curve);
		cmsWriteTag (target_profile, cmsSigGreenTRCTag, curve);
		cmsWriteTag (target_profile, cmsSigBlueTRCTag,  curve);
	} else {
		cmsSetColorSpace (target_profile, cmsSigGrayData);
		cmsWriteTag (target_profile, cmsSigGrayTRCTag, curve);
	}

	cmsFreeToneCurve (curve);

	siril_color_profile_make_tag (target_profile, cmsSigDeviceMfgDescTag,
								"Siril",
								"Siril from ", NULL,
								siril_color_profile_get_manufacturer (profile));
	siril_color_profile_make_tag (target_profile, cmsSigDeviceModelDescTag,
								"Generated by Siril",
								"Siril from ", NULL,
								siril_color_profile_get_model (profile));
	siril_color_profile_make_tag (target_profile, cmsSigCopyrightTag,
								"Public Domain",
								"Siril from ", NULL,
								siril_color_profile_get_copyright (profile));

	return target_profile;
}

/* Provides a sanity check of the ICC profile attached to a fits. This is used
 * because we shouldn't trust that an embedded profile in an imported file is
 * sensible. FIrst it checks that the channel count matches. Also, if there is
 * no profile attached to the fits it also looks for evidence that the image has
 * been stretched in the past, to decide whether to assign a linear or non-
 * linear profile.
 */

void check_profile_correct(fits* fit) {
	/* Only an image being loaded has profile state to check: gfit, the
	 * private buffer of a threaded open, whose state is staged until the new
	 * image is installed, or one with a state of its own.  Sequence frames and intermediate buffers have none. */
	if (!icc_fit_is_load_target(fit)) return;

	cmsHPROFILE prof = fit_get_icc_profile(fit);
	if (!prof) {
		if (com.icc.srgb_hint) {
			if (profile_check_verbose)
				siril_log_message(_("FITS did not contain an ICC profile but is declared to be stretched. Assigning a sRGB color profile.\n"));
			// sRGB because this is the implicit assumption made in older versions
			set_fit_icc_profile(fit, fit->naxes[2] == 1 ? gray_srgbtrc() : srgb_trc());
			color_manage(fit, TRUE);
			com.icc.srgb_hint = FALSE;
		} else if (fit_appears_stretched(fit)) {
			if (profile_check_verbose)
				siril_log_message(_("FITS did not contain an ICC profile. It appears to have been stretched using an older version of Siril. Assigning a sRGB color profile.\n"));
			set_fit_icc_profile(fit, fit->naxes[2] == 1 ? gray_srgbtrc() : srgb_trc());
			color_manage(fit, TRUE);
		} else {
			siril_log_debug("FITS did not contain an ICC profile and no hints were available in the HISTORY header.\n");
			clear_fit_icc_profile(fit);
		}
	} else {
		cmsColorSpaceSignature sig = cmsGetColorSpace(prof);
		cmsUInt32Number chans = cmsChannelsOf(sig);
		if (chans != fit->naxes[2]) {
			clear_fit_icc_profile(fit);
			siril_log_warning(_("Warning: embedded ICC profile channel count does not match image channel count. Color management is disabled for this image. To re-enable it, an ICC profile must be assigned using the Color Management menu item.\n"));
		}
	}
	if (fit_get_color_managed(fit) && !fit_get_icc_profile(fit)) {
		color_manage(fit, FALSE);
		siril_log_debug("color_managed inconsistent with missing profile");
	}
}

void enable_profile_check_verbose() {
	profile_check_verbose = TRUE;
}

void disable_profile_check_verbose() {
	profile_check_verbose = FALSE;
}

/* This function returns a separate copy of the cmsHPROFILE provided as the
 * argument. It is used so that a reference profile can be copied to many
 * fits images without worrying about freeing the original when the fits is
 * cleared.
 */
cmsHPROFILE copyICCProfile(cmsHPROFILE profile) {
	cmsUInt32Number length = 0;
	cmsUInt8Number* block = NULL;
	cmsBool ret = FALSE;
	cmsHPROFILE retval = NULL;
	if (!profile) {
		return NULL;
	} else {
		ret = cmsSaveProfileToMem(profile, NULL, &length);
	}
	if (length > 0) {
		block = malloc(length * sizeof(BYTE));
		ret = cmsSaveProfileToMem(profile, (void*) block, &length);
	}
	if (ret) {
		retval = cmsOpenProfileFromMem(block, length);
	}
	free(block);
	return retval;
}

/* This function is for initializing the profile during file
 * import from non-FITS formats. It assumes that if the image does not contain
 * a profile then it should be considered sRGB. This is an industry-standard
 * assumption.
 */
void fits_initialize_icc(fits *fit, cmsUInt8Number* EmbedBuffer, cmsUInt32Number EmbedLen) {
	/* Only the current image (or the pending destination of a threaded
	 * open) carries a profile.  Intermediate buffers and sequence-frame
	 * loads have no profile state. */
	if (!icc_fit_is_load_target(fit)) return;

	cmsHPROFILE p;
	if (EmbedBuffer)
		p = cmsOpenProfileFromMem(EmbedBuffer, EmbedLen);
	else
		p = copyICCProfile((fit->naxes[2] == 1) ? com.icc.mono_standard : com.icc.srgb_profile);
	icc_profile_attach_from_load(fit, p);
	if (EmbedBuffer)
		check_profile_correct(fit);	/* self-gates on the load target */
}

cmsUInt8Number *siril_icc_profile_to_buffer(cmsHPROFILE profile, cmsUInt32Number *length) {
	if (!profile) {
		length = 0;
		return NULL;
	}
	cmsBool ret = cmsSaveProfileToMem(profile, NULL, length);
	if (!ret || length == 0)
		return NULL;
	void *buffer = malloc (*length * sizeof(cmsUInt8Number));
	if (!buffer) {
		PRINT_ALLOC_ERR;
		return NULL;
	} else {
		ret = cmsSaveProfileToMem(profile, buffer, length);
		if (!ret || !buffer)
			return NULL;
	}
	return buffer;
}

/* Compares two profiles. Returns TRUE if the profiles are identical or
 * FALSE if they are not. Note, this is a conservative check and requires
 * the profiles to be exactly identical in all respects. Even something
 * that makes no difference to the colorspace described by the profile, such
 * as the description tag, can trigger a FALSE return. This is not intended
 * as a rigorous check of the colorspaces described by two profiles, only as
 * an opportunistic means of avoiding unnecessary transforms if the profiles
 * are guaranteed to be the same.
 */
cmsBool profiles_identical(cmsHPROFILE a, cmsHPROFILE b) {
	if (!a && !b)
		return TRUE;
	if (!a || !b)
		return FALSE;

	cmsBool retval = FALSE;
	cmsUInt8Number *block_a = NULL, *block_b = NULL;
	cmsUInt32Number length_a = 0, length_b = 0;
	const gsize header_len = sizeof (cmsICCHeader);

	if (a) {
		block_a = siril_icc_profile_to_buffer(a, &length_a);
	}
	if (b) {
		block_b = siril_icc_profile_to_buffer(b, &length_b);
	}
	// If a profile can't be saved to a buffer or the lengths don't match
	// we can already return FALSE
	if (length_a != length_b)
		goto ERROR_OR_FINISH;

	retval = (memcmp(block_a + header_len, block_b + header_len, length_a - header_len) == 0) ? TRUE : FALSE;

ERROR_OR_FINISH:

	free(block_a);
	free(block_b);
	return retval;
}

/* Transform @fit's pixels in place from @src_profile to @dst_profile.
 * Pure pixel work — no ICC state bookkeeping, no history, no com.uniq
 * access.  Handles the mono↔RGB depth change implied by differing
 * profile channel counts (gray→RGB expands the fits to 3 channels and
 * vice versa).  Returns 0 on success, 1 if the transform could not be
 * created. */
static int icc_transform_fit_pixels(fits *fit, cmsHPROFILE src_profile,
                                    cmsHPROFILE dst_profile, cmsUInt32Number intent,
                                    cmsUInt32Number flags) {
	cmsUInt32Number src_cs = cmsGetColorSpace(src_profile);
	cmsUInt32Number dst_cs = cmsGetColorSpace(dst_profile);
	cmsUInt32Number src_ch = cmsChannelsOf(src_cs);
	cmsUInt32Number dst_ch = cmsChannelsOf(dst_cs);
	size_t npixels = fit->rx * fit->ry;
	gboolean threaded = !processing_in_worker_thread();
	cmsUInt32Number srctype = get_planar_formatter_type(src_cs, fit->type, FALSE);
	cmsUInt32Number desttype = get_planar_formatter_type(dst_cs, fit->type, FALSE);
	cmsHTRANSFORM transform = cmsCreateTransformTHR(
			(threaded ? com.icc.context_threaded : com.icc.context_single),
			src_profile, srctype, dst_profile, desttype,
			intent, flags);
	if (!transform)
		return 1;
	if (src_ch < dst_ch)
		fits_change_depth(fit, dst_ch);
	void *data = (fit->type == DATA_FLOAT) ? (void *) fit->fdata : (void *) fit->data;
	cmsUInt32Number datasize = fit->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD);
	cmsUInt32Number bytesperline = fit->rx * datasize;
	cmsUInt32Number bytesperplane = npixels * datasize;
	cmsDoTransformLineStride(transform, data, data, fit->rx, fit->ry,
			bytesperline, bytesperline, bytesperplane, bytesperplane);
	cmsDeleteTransform(transform);
	if (src_ch > dst_ch)
		fits_change_depth(fit, dst_ch);
	return 0;
}

void siril_colorspace_transform(fits *fit, cmsHPROFILE profile) {
	/* Source profile / color_managed flag come from com.uniq for the
	 * current image; from fit->* for intermediate buffers.  After the
	 * function completes, profile updates also flow through set_fit_icc
	 * / color_manage so com.uniq stays in sync. */
	/* Only the current image (or a pending threaded-open destination, whose
	 * state sits in the staging area) has colour profile state; other
	 * intermediate buffers / sequence frames are not colour-managed.  The
	 * transform is a no-op for them apart from re-assigning the target
	 * profile if the caller asks. */
	gboolean    src_managed = fit_get_color_managed(fit);
	cmsHPROFILE src_profile = fit_get_icc_profile(fit);

	// If profile is NULL, we remove the profile from fit to match it. This is an unusual
	// case but the behaviour is consistent.
	if (!profile) {
		if (src_profile) {
			fit->history = g_slist_append(fit->history, g_strdup(_("ICC profile removed")));
		}
		set_fit_icc_profile(fit, NULL);
		color_manage(fit, FALSE);
		/* Switching colour management off must invalidate the cached display
		 * LUT (gui.remap_index).  remap_all_vports() bakes the soft-proof
		 * transform into the LUT on the same-primaries fast path and
		 * only rebuilds it when com.gui_icc.profile_changed is set.  Nothing
		 * else on the removal path flags that (unlike icc_convert_to_hook,
		 * which calls refresh_icc_transforms() after a re-tag), so without this
		 * the display keeps a non-identity soft-proof baked in after the
		 * profile is gone — visible on calibrated (non-identity) monitors. */
		if (fit_is_current_image(fit))
			refresh_icc_transforms();
		/* TODO: this only hardens profile removal via siril_colorspace_transform.
		 * If other colour-management-off paths surface the same stale-LUT
		 * symptom, add a symmetric managed-state transition check in
		 * remap_all_vports() (force profile_changed whenever
		 * current_image_color_managed() flips state) as a display-layer
		 * backstop that covers every path at once. */
		return;
	}

	cmsUInt32Number target_colorspace = cmsGetColorSpace(profile);
	cmsUInt32Number target_colorspace_channels = cmsChannelsOf(target_colorspace);
	cmsUInt32Number fit_colorspace_channels;

	// If fit is not color managed, we assign the profile rather than convert to it
	if (!src_managed || !src_profile) {
		/* For a FLIS the profile applies to the RGB composite, so use the
		 * composite channel count rather than the (possibly mono) base. */
		fit_colorspace_channels = (is_current_image_flis() && fit_is_current_image(fit))
		                          ? flis_composite_naxes2() : fit->naxes[2];
		if (fit_colorspace_channels == target_colorspace_channels) {
			set_fit_icc_profile(fit, copyICCProfile(profile));
			siril_log_debug("siril_colorspace_transform() assigned a profile\n");
			gchar *desc = siril_color_profile_get_description(profile);
			fit->history = g_slist_append(fit->history, g_strdup_printf(_("Assigned ICC profile: %s"), desc));
			g_free(desc);
			color_manage(fit, TRUE);
			if (!own_profile_of(fit))
				refresh_icc_transforms();
			return;
		} else {
			gui_iface.message_dialog(SIRIL_MSG_WARNING, _("Error"), _("Image number of channels does not match color profile number of channels. Cannot assign this profile to this image."));
			return;
		}
	}

	// fit is color managed, so we really have to do the transform
	cmsUInt32Number fit_colorspace = cmsGetColorSpace(src_profile);
	fit_colorspace_channels = cmsChannelsOf(fit_colorspace);

	/* Safety: if the existing profile's channel count disagrees with the
	 * actual pixel data (e.g. a FLIS base layer that was tagged with an RGB
	 * composite profile while the underlying data is mono), we cannot run a
	 * colour transform — the data buffer is the wrong size.  Fall back to a
	 * pure re-tag so we at least update the label without crashing. */
	if (fit_colorspace_channels != (cmsUInt32Number)fit->naxes[2]) {
		siril_log_debug("siril_colorspace_transform(): profile/data channel mismatch "
		                "(%u vs %ld) — re-tagging only\n",
		                fit_colorspace_channels, (long)fit->naxes[2]);
		set_fit_icc_profile(fit, copyICCProfile(profile));
		color_manage(fit, TRUE);
		return;
	}

	if (target_colorspace != cmsSigGrayData && target_colorspace != cmsSigRgbData) {
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Error"), _("Siril only supports representing the image in Gray or RGB color spaces. You cannot assign or convert to non-RGB color profiles"));
		return;
	}
	if (!icc_transform_fit_pixels(fit, src_profile, profile, com.pref.icc.export_intent, com.icc.rendering_flags)) {
		set_fit_icc_profile(fit, copyICCProfile(profile));
		gchar *desc = siril_color_profile_get_description(profile);
		fit->history = g_slist_append(fit->history, g_strdup_printf(_("Converted to ICC profile: %s"), desc));
		g_free(desc);
		color_manage(fit, TRUE);
		if (!own_profile_of(fit))	// it is not displayed
			refresh_icc_transforms();
		siril_log_debug("siril_colorspace_transform() converted a profile\n");
	} else {
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Error"), _("Failed to create colorspace transform."));
	}
}

/* The Gray profile with the tone curve of the RGB profile @rgb, for an image
 * whose three channels are equal; NULL if it has no curves. */
cmsHPROFILE icc_profile_gray_like(cmsHPROFILE rgb) {
	const cmsToneCurve *curve = cmsReadTag(rgb, cmsSigGreenTRCTag);
	cmsHPROFILE gray = curve ? cmsCreateGrayProfile(cmsD50_xyY(), curve) : NULL;
	if (!gray)
		return NULL;
	char *desc = siril_color_profile_get_description(rgb);
	gchar *name = g_strdup_printf("Gray, tone curve of %s", desc ? desc : "?");
	icc_profile_set_tag(gray, cmsSigProfileDescriptionTag, name);
	g_free(name);
	g_free(desc);
	return gray;
}

/* Convert the pixels of @fit, read from @path with the profile @src (or NULL),
 * to the colour space of the current image, which it is to become a part of.
 * Returns 0 if they are in it now. */
int icc_convert_to_document(fits *fit, cmsHPROFILE src, const char *path) {
	cmsHPROFILE dst = current_image_color_managed() ? current_icc_profile() : NULL;
	if (!src)
		return 0;	// nothing is known about it
	gchar *from = siril_color_profile_get_description(src);
	if (!dst) {
		siril_log_message(_("'%s' has the colour profile '%s' and the image has none: "
				"it is added as it is\n"), path, from ? from : "?");
		g_free(from);
		return 0;
	}
	/* a mono document that gets a colour layer becomes an RGB one */
	if (fit->naxes[2] == 3 && !siril_color_profile_is_rgb(dst))
		dst = com.icc.working_standard;
	if (profiles_identical(src, dst)) {
		g_free(from);
		return 0;
	}
	const int channels = fit->naxes[2];
	/* a mono image in an RGB colour space has three equal channels */
	const int failed = icc_transform_fit_pixels(fit, src, dst, com.pref.icc.export_intent, com.icc.rendering_flags) || fits_change_depth(fit, channels);
	gchar *to = siril_color_profile_get_description(dst);
	if (failed)
		siril_log_error(_("Could not convert '%s' from the colour profile '%s' to that of the image, '%s'\n"),
				path, from ? from : "?", to ? to : "?");
	else
		siril_log_message(_("Converted '%s' from the colour profile '%s' to that of the image, '%s'\n"),
				path, from ? from : "?", to ? to : "?");
	g_free(from);
	g_free(to);
	return failed;
}

/* This function converts the current image to the working color space.
 * It honours the preferences com.pref.icc.autoassignment and
 * com.pref.icc.autoconversion.
 * It is used on loading a file and before stretching a file.
 */
void icc_auto_assign_or_convert(fits *fit, icc_assign_type occasion) {
	// Scripts are responsible for managing this themselves
	if (com.script)
		return;

	/* All callers pass gfit; the function operates on the current image
	 * (com.uniq).  fit is kept as a parameter so siril_colorspace_transform
	 * + history-append still have a fits to write to. */
	gboolean called_with_gfit = (fit == gfit);
	if (!com.uniq) return;

	/* Effective channel count: 3 for any FLIS (composite is always RGB),
	 * fit->naxes[2] otherwise.  Picking mono_standard for a mono FLIS
	 * base would later trip the channel-mismatch error inside
	 * siril_colorspace_transform (the composite is RGB) so the profile
	 * would never get assigned. */
	guint eff_naxes2 = is_current_image_flis()
	                   ? flis_composite_naxes2() : (guint)fit->naxes[2];

	cmsHPROFILE cur_profile = current_icc_profile();
	gboolean    cur_managed = current_image_color_managed();
	gboolean proceed = FALSE;

	// Handle images that have been extracted as channels from a 3-color image
	// It doesn't make sense to assign a color profile to these, they should
	// be treated as raw data until the user decides how to handle them.
	if (is_extracted_channel(fit)) {
		siril_log_message(_("This image is a channel extracted from a 3-channel "
							"image. Cannot sensibly auto-assign an ICC profile. "
							"You must manually assign one at an appropriate time.\n"));
		return;
	}

	// If there is no existing profile and the appropriate preference is set,
	// assign the working color profile
	if (!cur_managed || !cur_profile) {
		if (com.pref.icc.autoassignment & occasion) {
			if (fit_appears_stretched(fit)) {
				// if the fit has previously been stretched, we assign the sRGB TRC:
				// this will then be converted to the working color space rather than
				// just assigned which would cause a color shift
				current_image_set_icc_profile(eff_naxes2 == 1 ? gray_srgbtrc() : srgb_trc());
				// color_manage() is called later from siril_colorspace_transform()
			} else if (com.pref.icc.pedantic_linear && !(occasion & ICC_ASSIGN_ON_STRETCH)) {
				cmsHPROFILE lin = siril_color_profile_linear_from_color_profile(eff_naxes2 == 1 ? com.icc.mono_standard : com.icc.working_standard);
				current_image_set_icc_profile(lin);
				// Unless we're about to stack, leave the image with a linear profile and return
				gchar *desc = siril_color_profile_get_description(lin);
				fit->history = g_slist_append(fit->history, g_strdup_printf(_("Assigned ICC profile: %s"), desc));
				g_free(desc);
				if (!(occasion & ICC_ASSIGN_ON_STACK)) {
					current_image_color_manage(TRUE);
					return;
				}
			}
			proceed = TRUE;
		}
	} else {

		// If the preference is never to autoconvert, we have nothing to do
		if (com.pref.icc.autoconversion == ICC_NEVER_AUTOCONVERT)
			return;

		// If the image is already in the working color space, we have nothing to do
		if (profiles_identical(cur_profile, eff_naxes2 == 1 ? com.icc.mono_standard : com.icc.working_standard))
			return;

		// If the preference is that we always convert, trigger the conversion
		if (com.pref.icc.autoconversion == ICC_ALWAYS_AUTOCONVERT)
			proceed = TRUE;

		else if (com.pref.icc.autoconversion == ICC_ASK_TO_CONVERT) {
			if (!cur_managed) {
				proceed = gui_iface.confirm_dialog(_("Color Management"), _("The current image is not color managed. Do you want to assign the working color space?"), _("Assign"));
			} else {
				proceed = gui_iface.confirm_dialog(_("Color Management"), _("Do you want to convert this image to the working color space?"), _("Convert"));
			}
		}
	}

	// If the conversion has been triggered automatically or via the dialog, do it.
	if (proceed) {
		gui_iface.set_busy(TRUE);
		// siril_colorspace_transform takes care of hitherto non-color managed images, and assigns a profile instead of converting them
		siril_colorspace_transform(fit, (eff_naxes2 == 1 ? com.icc.mono_standard : com.icc.working_standard));
		if (called_with_gfit && !com.headless) {
			gui_iface.set_source_information();
			refresh_icc_transforms();
			notify_gfit_data_modified();
			gfit_modified_update_gui();
		}
		gui_iface.set_busy(FALSE);
	}
}

/* This function automatically assigns the working color space or switches off
 * color management of the image, depending on the user preference. The
 * icc_assign_type parameter defines the occasion for which the function is
 * being called, it is checked against the preference com.pref.icc.autoassignment.
 * It is used when auto-assigning a profile to a new image created by stacking or
 * RGB composition or pixelmath composition. It takes no action if called from
 * a script (the icc_assign command must be used).
 */

void icc_auto_assign(fits *fit, icc_assign_type occasion) {
	gboolean called_with_gfit = (fit == gfit);
	if (!com.uniq) return;
	guint eff_naxes2 = is_current_image_flis()
	                   ? flis_composite_naxes2() : (guint)fit->naxes[2];

	// Check if the occasion matches the preference
	if (com.pref.icc.autoassignment & occasion) {
		siril_log_debug("Auto assigning working profile\n");
		gui_iface.set_busy(TRUE);
		current_image_set_icc_profile(copyICCProfile(
			eff_naxes2 == 1 ? com.icc.mono_standard : com.icc.working_standard));
		current_image_color_manage(TRUE);
	} else {
		current_image_clear_icc_profile();
	}
	if (called_with_gfit) {
		gui_iface.set_source_information();
		refresh_icc_transforms();
		/* Jobs call this with gfit's writer lock, under which they must neither
		 * remap the image nor wait for the GTK main thread: they refresh the
		 * display themselves after releasing it. */
		if (!processing_in_worker_thread()) {
			notify_gfit_data_modified();
			gfit_modified_update_gui();
		}
	}
	gui_iface.set_busy(FALSE);
}

const char* default_system_icc_path() {
#ifdef _WIN32
	return "C:\\Windows\\System32\\spool\\drivers\\color";
#endif
#ifdef _MACOS
	return "/Library/ColorSync/Profiles";
#endif
	return "/usr/share/color/icc";
}

/* This function wraps cmsCreateTransform within a gMutex.
 * It should always be used when one of the profiles in com.icc
 * is used to create the transform, to prevent bad things happening
 * if the user changes the profile at the same time as Siril is trying
 * to create the transform. It is not required for transforms solely using
 * com.gui_icc.display or com.gui_icc.soft_proof, as they have their own
 * gMutices. It is also not required for creating transforms between
 * fit->icc_profile and another profile (such as the temporary one created
 * when carrying out autostretches), as there is no risk of a concurrency
 * clash.
 */

cmsHTRANSFORM sirilCreateTransformTHR(cmsContext Context, cmsHPROFILE Input, cmsUInt32Number InputFormat, cmsHPROFILE Output, cmsUInt32Number OutputFormat, cmsUInt32Number Intent, cmsUInt32Number dwFlags) {
	cmsHTRANSFORM transform = NULL;
	g_mutex_lock(&default_profiles_mutex);
	transform = cmsCreateTransformTHR(Context, Input, InputFormat, Output, OutputFormat, Intent, dwFlags);
	g_mutex_unlock(&default_profiles_mutex);
	return transform;
}

static void reset_working_profile_to_srgb() {
	if (com.icc.working_standard)
		cmsCloseProfile(com.icc.working_standard);
	com.icc.working_standard = srgb_trc();
	if (com.icc.working_out)
		cmsCloseProfile(com.icc.working_out);
	com.icc.working_out = srgb_trcv2();
	if (com.icc.mono_standard)
		cmsCloseProfile(com.icc.mono_standard);
	com.icc.mono_standard = gray_srgbtrc();
	if (com.icc.mono_out)
		cmsCloseProfile(com.icc.mono_out);
	com.icc.mono_out = gray_srgbtrcv2();
	com.pref.icc.working_gamut = TYPE_SRGB;
}

static void error_loading_profile() {
	gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Error loading profile"),
						 _("The selected profile could not be loaded or did not contain a valid ICC profile. Defaulting to sRGB."));
	reset_working_profile_to_srgb();
}

static void reset_custom_to_srgb() {
	siril_log_error(_("Error: the preferred colorspace profiles are not all set, or some are not valid. "
							  "You need to set both a RGB and a Gray profile. Defaulting to sRGB.\n"));
	reset_working_profile_to_srgb();
}

///// Preferences callbacks

// Being able to alter the monitor and soft_proof profiles and intents from the GTK thread means all operations
// that use these profiles need to go inside mutexes to prevent the profiles being ripped out from under them.
// This is not required for profiles in FITS structures as these are not subject to thread contention issues in
// the same way.

void update_profiles_after_gamut_change() {
	siril_log_message(_("Updating working profiles.\n"));
	working_gamut_type working_gamut = com.pref.icc.working_gamut;
	g_mutex_lock(&default_profiles_mutex);
	switch (working_gamut) {
		case TYPE_SRGB:
			if (com.icc.working_standard)
				cmsCloseProfile(com.icc.working_standard);
			com.icc.working_standard = srgb_trc();
			if (com.icc.working_out)
				cmsCloseProfile(com.icc.working_out);
			com.icc.working_out = srgb_trcv2();
			if (com.icc.mono_standard)
				cmsCloseProfile(com.icc.mono_standard);
			com.icc.mono_standard = gray_srgbtrc();
			if (com.icc.mono_out)
				cmsCloseProfile(com.icc.mono_out);
			com.icc.mono_out = gray_srgbtrcv2();
			break;
		case TYPE_REC2020:
			if (com.icc.working_standard)
				cmsCloseProfile(com.icc.working_standard);
			com.icc.working_standard = rec2020_trc();
			if (com.icc.working_out)
				cmsCloseProfile(com.icc.working_out);
			com.icc.working_out = rec2020_trcv2();
			if (com.icc.mono_standard)
				cmsCloseProfile(com.icc.mono_standard);
			com.icc.mono_standard = gray_rec709trc();
			if (com.icc.mono_out)
				cmsCloseProfile(com.icc.mono_out);
			com.icc.mono_out = gray_rec709trcv2();
			break;
		case TYPE_CUSTOM:
			if (!(com.pref.icc.custom_icc_trc && com.pref.icc.custom_icc_gray)) {
				reset_custom_to_srgb();
				break;
			}
			// Custom profiles will also be used for the output profile
			if (com.icc.working_standard)
				cmsCloseProfile(com.icc.working_standard);
			if (!(com.pref.icc.custom_icc_trc && (com.icc.working_standard =
						cmsOpenProfileFromFile(com.pref.icc.custom_icc_trc, "r")))) {
				error_loading_profile();
				break;
			} else {
				// copy to working_out as we don't require a separate profile for embedding in a custom profile set
				if (com.icc.working_out)
					cmsCloseProfile(com.icc.working_out);
				com.icc.working_out = copyICCProfile(com.icc.working_standard);
			}

			// Custom profiles will also be used for the output profile
			if (com.icc.mono_standard)
				cmsCloseProfile(com.icc.mono_standard);
			if (!(com.pref.icc.custom_icc_gray && (com.icc.mono_standard =
						cmsOpenProfileFromFile(com.pref.icc.custom_icc_gray, "r")))) {
				error_loading_profile();
			} else {
				if (com.icc.mono_out)
					cmsCloseProfile(com.icc.mono_out);
				com.icc.mono_out = copyICCProfile(com.icc.mono_standard);
			}
	}
	g_mutex_unlock(&default_profiles_mutex);
	refresh_icc_transforms();
}

// This function overrides any GTK theme to assign a white border and D50 Gray
// background to the 4 vports to approximate ISO 12646 viewing conditions.
// It is recommended in conjunction with the excellent Equilux GTK theme.

void siril_plot_colorspace(cmsHPROFILE profile, gboolean compare_srgb) {
	siril_plot_data *spl_data = init_siril_plot_data();
	if (!spl_data) {
		return;
	}
	cmsCIEXYZTRIPLE XYZtriple = { 0 };
	cmsCIEXYZ whitepoint = { 0 };
	cmsCIExyY redxyY, greenxyY, bluexyY, whitexyY;
	char *description = NULL;
	int length = cmsGetProfileInfoASCII(profile, cmsInfoDescription, "en", "US", NULL, 0);
	if (length) {
		description = (char*) malloc(length * sizeof(char));
		cmsGetProfileInfoASCII(profile, cmsInfoDescription, "en", "US", description, length);
	}

	if (!(siril_color_profile_is_rgb (profile))) {
		siril_log_message(_("This ICC profile is not RGB. Unable to plot the colorspace.\n"));
		free_siril_plot_data(spl_data);
		return;
	}
	if (! siril_color_profile_get_rgb_matrix_colorants_d50 (profile, &XYZtriple, &whitepoint)) {
		siril_log_error(_("Error reading chromaticities\n"));
		free_siril_plot_data(spl_data);
		return;
	}

	cmsXYZ2xyY(&redxyY, &XYZtriple.Red);
	cmsXYZ2xyY(&greenxyY, &XYZtriple.Green);
	cmsXYZ2xyY(&bluexyY, &XYZtriple.Blue);
	cmsXYZ2xyY(&whitexyY, &whitepoint);
	double white_x = whitexyY.x;
	double white_y = whitexyY.y;
	double *horseshoe_x = malloc(322 * sizeof(double)), *horseshoe_y = malloc(322 * sizeof(double));
	for (int i = 0 ; i < 321 ; i++) {
		double w = 380 + i;
		cmsCIEXYZ XYZ = { x1931(w), y1931(w), z1931(w)};
		cmsCIExyY xyY;
		cmsXYZ2xyY(&xyY, &XYZ);
		horseshoe_x[i] = xyY.x;
		horseshoe_y[i] = xyY.y;
	}

	horseshoe_x[321] = horseshoe_x[0];
	horseshoe_y[321] = horseshoe_y[0];
	double colorspace_x[4] = {redxyY.x, greenxyY.x, bluexyY.x, redxyY.x};
	double colorspace_y[4] = {redxyY.y, greenxyY.y, bluexyY.y, redxyY.y};
	double srgb_x[4] = {0.639998686, 0.300003784, 0.150002046, 0.639998686};
	double srgb_y[4] = {0.330010138, 0.600003357, 0.059997204, 0.330010138};

	gchar *title1 = g_strdup_printf(_("Source Color Profile Chromaticity Diagram\n"
					"<span size=\"small\">"
					"%s"
					"</span>"), description);
	free(description);
	siril_plot_set_xlabel(spl_data, _("CIE x"));
	siril_plot_set_savename(spl_data, "color_profile");
	siril_plot_set_title(spl_data, title1);
	g_free(title1);
	siril_plot_set_ylabel(spl_data, _("CIE y"));
	int n = 1;
	siril_plot_add_xydata(spl_data, _("Color profile"), 4, colorspace_x, colorspace_y, NULL, NULL);
	siril_plot_set_nth_plot_type(spl_data, n, KPLOT_LINES);
	siril_plot_set_nth_color(spl_data, n, (double[3]) { 0.0, 0.5, 1.0 } );
	n++;
	siril_plot_add_xydata(spl_data, _("Color profile whitepoint"), 1, &white_x, &white_y, NULL, NULL);
	siril_plot_set_nth_plot_type(spl_data, n, KPLOT_POINTS);
	siril_plot_set_nth_color(spl_data, n, (double[3]) { 0.0, 0.5, 1.0 } );
	n++;
	siril_plot_add_xydata(spl_data, _("CIE 1931"), 322, horseshoe_x, horseshoe_y, NULL, NULL);
	siril_plot_set_nth_plot_type(spl_data, n, KPLOT_LINES);
	siril_plot_set_nth_color(spl_data, n, (double[3]) { 0.0, 0.0, 0.0 } );
	n++;
	if (!siril_plot_set_background(spl_data, "CIE1931xy.svg"))
		siril_log_error(_("Could not load background\n"));
	if (compare_srgb) {
		siril_plot_add_xydata(spl_data, _("sRGB"), 4, srgb_x, srgb_y, NULL, NULL);
		siril_plot_set_nth_plot_type(spl_data, n, KPLOT_LINES);
	}
	spl_data->datamin = (point) { 0.0, 0.0 };
	spl_data->datamax = (point) { 0.8, 0.9 };
	spl_data->width = 600;
	spl_data->height = 600;
	spl_data->cfgdata.line.sz = 2;

	free(horseshoe_x);
	free(horseshoe_y);

	gui_iface.show_siril_plot(spl_data);
	siril_add_idle(end_generic, NULL);
}

/* ---- Image processing hooks for generic_image_worker ---- */

void free_icc_data(void *p) {
	struct icc_data *args = (struct icc_data *)p;
	if (!args) return;
	if (args->profile)
		cmsCloseProfile(args->profile);
	if (args->src_override)
		cmsCloseProfile(args->src_override);
	g_free(args->profile_source);
	g_free(args->src_profile_source);
	free(args);
}

/* Hook for profile removal. Calls siril_colorspace_transform with NULL
 * to remove the profile and disable color management.
 *
 * For the current image the multi-layer undo capture is overkill (no
 * pixel data changes; only com.uniq->icc_profile / color_managed).
 * Task 20 introduces a lightweight ICC-only undo flavour that will
 * replace this. */
/* --------------------------------------------------------------------
 * Assign / Remove: pure document-state operations on com.uniq.
 *
 * They touch no pixels, so they do not ride generic_image_worker — its
 * swap path would deep-copy the whole image and hand the hook a private
 * working copy that has no ICC identity (the profile change would be
 * silently discarded).  Instead they run as a lightweight processing-
 * thread job that reads and writes com.uniq directly.
 * -------------------------------------------------------------------- */

void free_icc_state_args(void *p) {
	struct icc_state_args *args = (struct icc_state_args *)p;
	if (!args)
		return;
	if (args->profile)
		cmsCloseProfile(args->profile);
	free(args);
}

static gboolean end_icc_state(gpointer p) {
	struct icc_state_args *args = (struct icc_state_args *)p;
	stop_processing_thread();
	/* A profile change alters the display transform (soft proof) even
	 * though no pixels changed — rebuild the display pipeline. */
	if (!args->retval)
		notify_gfit_data_modified();
	free_icc_state_args(args);
	return FALSE;
}

/* The label of an undo entry is a HISTORY card in the saved file, and goes with
 * the entry (save_history_keywords()).  Only an operation without one, as in a
 * script, has to write the card itself. */
static void add_card_without_undo(fits *fit, gboolean undo_entry, const char *text) {
	if (!undo_entry && fit)
		fit->history = g_slist_append(fit->history, g_strdup(text));
}

gpointer icc_state_worker(gpointer p) {
	struct icc_state_args *args = (struct icc_state_args *)p;
	args->retval = 0;
	/* the profile of an open stretch dialog is not that of the image */
	gui_iface.preview_op_begin();
	nde_script_step_before_card();

	if (!com.uniq || !gfit || !single_image_is_loaded()) {
		siril_log_error(_("No image loaded.\n"));
		args->retval = 1;
	} else if (args->profile) {
		/* Assign */
		cmsUInt32Number tcs = cmsGetColorSpace(args->profile);
		/* For a FLIS the profile describes the always-RGB composite, so
		 * check against the composite channel count, not the (possibly
		 * mono) active layer. */
		guint eff_naxes2 = is_current_image_flis()
		                   ? flis_composite_naxes2() : (guint)gfit->naxes[2];
		if (tcs != cmsSigGrayData && tcs != cmsSigRgbData) {
			siril_log_error(_("Siril only supports representing the image in Gray or RGB color spaces. You cannot assign or convert to non-RGB color profiles\n"));
			args->retval = 1;
		} else if (cmsChannelsOf(tcs) != eff_naxes2) {
			siril_log_error(_("Image number of channels does not match color profile number of channels. Cannot assign this profile to this image.\n"));
			args->retval = 1;
		} else {
			gchar *desc = siril_color_profile_get_description(args->profile);
			/* Lightweight ICC-only undo: snapshot of com.uniq's state
			 * (gated on com.script internally). */
			gchar *label = g_strdup_printf(_("Assigned ICC profile: %s"), desc ? desc : "?");
			const gboolean entry = !com.script && !undo_save_icc_state("%s", label);
			current_image_set_icc_profile(copyICCProfile(args->profile));
			current_image_color_manage(TRUE);
			add_card_without_undo(nde_image_with_cards(), entry, label);
			g_free(label);
			siril_log_message(_("Assigned ICC profile: %s\n"), desc ? desc : "?");
			g_free(desc);
			refresh_icc_transforms();
		}
	} else {
		/* Remove */
		if (current_image_color_managed() && current_icc_profile()) {
			const gboolean entry = !com.script && !undo_save_icc_state(_("ICC profile removed"));
			add_card_without_undo(nde_image_with_cards(), entry, _("ICC profile removed"));
			siril_log_message(_("ICC profile removed.\n"));
		} else {
			siril_log_message(_("The image has no ICC profile: there is nothing to remove. "
					"The profile that is shown beside an open stretch dialog is that of its preview.\n"));
		}
		current_image_clear_icc_profile();
		/* Removal must also invalidate the cached display LUT / proofing
		 * transform (see the matching hardening in
		 * siril_colorspace_transform's removal path). */
		refresh_icc_transforms();
	}
	gui_iface.preview_op_end(!args->retval);

	int retval = args->retval;
	if (args->command) {
		if (com.headless) {
			stop_processing_thread();
			free_icc_state_args(args);
		} else {
			gui_iface.execute_idle_sync(end_icc_state, args);
		}
	} else if (args->idle_function) {
		siril_add_idle(args->idle_function, args);
	} else {
		siril_add_idle(end_icc_state, args);
	}
	return GINT_TO_POINTER(retval);
}

/* A conversion follows the setting of the moment when it was made, also when it
 * is computed again. */
static cmsUInt32Number conversion_flags(struct icc_data *args) {
	const cmsUInt32Number now = com.icc.rendering_flags;
	if (!args->bpc_known)
		return now;
	return (now & ~cmsFLAGS_BLACKPOINTCOMPENSATION) | (args->bpc ? cmsFLAGS_BLACKPOINTCOMPENSATION : 0);
}

static void note_bpc(struct icc_data *args) {
	if (!args->bpc_known) {
		args->bpc = (com.icc.rendering_flags & cmsFLAGS_BLACKPOINTCOMPENSATION) != 0;
		args->bpc_known = TRUE;
	}
}

/* Hook for color space conversion of a plain (non-FLIS) image.
 *
 * Runs on generic_image_worker's swap path: @fit is the private working
 * copy of gfit, so the pixel transform happens off-thread and lands at
 * the swap.  ICC state lives on com.uniq, not on any fits — the working
 * copy has no profile identity — so the source profile is read from
 * com.uniq and the new profile is landed on com.uniq directly here.
 * FLIS documents convert through icc_convert_flis_layer_hook instead. */
int icc_convert_to_hook(struct generic_img_args *gargs, fits *fit, int threads) {
	struct icc_data *args = (struct icc_data *)gargs->user;
	/* Replay uses the SOURCE profile pinned in the record (src_override,
	 * installed by replay_pre) so the transform runs FROM the correct source
	 * rather than com.uniq's live profile, which no longer reflects this chain
	 * step.  A live apply reads the source from com.uniq as before. */
	cmsHPROFILE src_profile = args->src_override ? args->src_override
	                                             : current_icc_profile();
	if (!src_profile || (!args->src_override && !current_image_color_managed())) {
		siril_log_error(_("Image has no color profile assigned to convert from. Assign a profile first.\n"));
		return 1;
	}
	/* NDE (Convention 4): pin the source profile as a blob so replay converts
	 * from the right source.  Done at the live apply only (src_override unset). */
	if (!args->src_override && !args->src_profile_source)
		args->src_profile_source = icc_source_blob_from_profile(src_profile);
	note_bpc(args);
	gchar *prof_desc = siril_color_profile_get_description(args->profile);

	/* Pixels and profile must revert together: save the combined entry
	 * now, while @fit still holds the pre-op pixels and com.uniq still
	 * holds the pre-op profile.  This hook is the sole commit point for
	 * plain images (GUI and command alike — both reach it via
	 * generic_image_worker with skip_generic_undo, so the worker records
	 * nothing).  FLIS documents convert through the layer hook, which the
	 * layer worker captures — so no capture here for them. */
	gboolean save_undo = !com.script && !gargs->for_preview && gargs->fit == gfit;
	historic *undo = NULL;
	gboolean stored = TRUE;
	nde_stored start = { 0 };
	if (save_undo) {
		gchar *label = g_strdup_printf(_("Converted to ICC profile: %s"), prof_desc ? prof_desc : "?");
		stored = !undo_prepare_state(fit, FLIS_UNDO_LAYER_AUTO, label, &undo);
		undo_prepared_set_icc(undo, src_profile, TRUE);
		g_free(label);
	}
	gargs->skip_generic_undo = TRUE;

	/* NDE baseline (phase 2): this hook runs with skip_generic_undo set, so the
	 * worker's own capture block never fires — capture the baseline here, from
	 * @fit's pre-op pixels, BEFORE the transform below.  Same condition as the
	 * provenance capture further down (document image, not a preview copy). */
	if (stored && !gargs->for_preview && gargs->fit == gfit)
		stored = nde_store_baseline(&start, fit, nde_checkpoint_active_item_id());
	if (!stored) {
		undo_storage_refused(_("Colour profile conversion"));
		undo_discard(undo);
		nde_stored_withdraw(&start);
		g_free(prof_desc);
		return 1;
	}

	int rc = 0;
	cmsUInt32Number src_ch = cmsChannelsOf(cmsGetColorSpace(src_profile));
	if (src_ch != (cmsUInt32Number)fit->naxes[2]) {
		/* Profile/data channel mismatch (e.g. a re-tagged image): the
		 * pixel transform cannot run — re-tag only, matching the old
		 * safety net in siril_colorspace_transform. */
		siril_log_message(_("Profile/data channel mismatch — re-tagging only.\n"));
	} else {
		rc = icc_transform_fit_pixels(fit, src_profile, args->profile, args->intent, conversion_flags(args));
	}
	if (rc) {
		siril_log_error(_("Failed to create colorspace transform.\n"));
		undo_discard(undo);
		nde_stored_withdraw(&start);
		g_free(prof_desc);
		return 1;
	}

	/* Land the new document profile; the pixel side lands at the swap.
	 * No current_image_color_manage() — the image is already managed
	 * (the guard above requires it), so the call would only buy a
	 * pointless main-thread hop for the unchanged status icon.
	 *
	 * NDE replay-safety (Convention 4): current_image_set_icc_profile() and
	 * refresh_icc_transforms() mutate GLOBAL colour-management state (com.uniq's
	 * profile, the display transform).  The swap-path condition matches the
	 * baseline/undo/capture gates above (gargs->fit == gfit && !for_preview):
	 * on a real apply @fit is gfit's private working copy but gargs->fit IS
	 * gfit, whereas during replay gargs->fit is a scratch fits — so replay onto
	 * scratch performs the pixel transform only and leaves com.uniq / the
	 * display untouched. */
	gboolean swap_path = (gargs->fit == gfit && !gargs->for_preview);
	gchar *summary = g_strdup_printf(_("Converted to ICC profile: %s"), prof_desc ? prof_desc : "?");
	if (swap_path)
		current_image_set_icc_profile(copyICCProfile(args->profile));
	g_free(prof_desc);
	if (swap_path)
		refresh_icc_transforms();
	/* NDE provenance: only now, after the transform succeeded and on the
	 * swap-path condition (never on preview or a private working copy) —
	 * but WITHOUT the com.script exclusion the undo save carries: scripts
	 * must leave provenance; that exclusion exists for undo cost only
	 * (sketch §13.1).  Phase 4.5 Convention 4: icc.convert now has a
	 * serializer, so a plain-image conversion captures as Tier A (replayable)
	 * — pass @args so the serializer can read the stashed profile_source. */
	if (!gargs->for_preview && gargs->fit == gfit) {
		/* the step is the HISTORY card */
		if (!nde_capture_from_descriptor(&op_desc_icc_convert, args, summary, fit, FALSE))
			add_card_without_undo(fit, undo != NULL, summary);
		undo_commit_recorded(undo);
	}
	nde_stored_done(&start);
	g_free(summary);
	return 0;
}

/* Layer hook for ICC conversion of a FLIS document.
 *
 * A conversion must transform every layer's pixels — otherwise
 * mono+tinted upper layers retain their old-colourspace data and the
 * composite ends up mixing two colour spaces.  flis_convert_layers_icc
 * handles RGB-in-place + mono broadcast/transform/collapse + tint
 * vector conversion.  This is a layer-stack mutation, so it runs under
 * generic_layer_worker's stack writer lock (the old image-worker route
 * mutated layer pixels without it).
 *
 * refresh_icc_transforms takes only the ICC mutexes — stack → ICC
 * matches the display readers' lock order. */
int icc_convert_flis_layer_hook(struct generic_layer_args *largs) {
	struct icc_data *args = (struct icc_data *)largs->user;
	cmsHPROFILE cur = current_icc_profile();
	if (!current_image_color_managed() || !cur) {
		siril_log_error(_("Image has no color profile assigned to convert from. Assign a profile first.\n"));
		return 1;
	}
	if (flis_locks_refuse_op(NULL, _("Converting the colour profile")))
		return 1;
	gchar *prof_desc = siril_color_profile_get_description(args->profile);
	/* Multi-layer undo: pixels + tints of every layer in one entry
	 * (gated on com.script internally).  Task 20 may replace this with
	 * an ICC-only flavour that re-runs the transform on undo. */
	gchar *label = g_strdup_printf(_("Converted to ICC profile: %s"), prof_desc ? prof_desc : "?");
	historic *undo = NULL;
	if (undo_prepare_flis_layers(com.uniq->layers, com.uniq->layers, UNDO_TINT, label, &undo)) {
		undo_storage_refused(label);
		g_free(label);
		g_free(prof_desc);
		return 1;
	}
	note_bpc(args);
	/* undone together with the pixels */
	undo_prepared_set_conversion(undo, cur, args->intent, conversion_flags(args));

	cmsHPROFILE old = copyICCProfile(cur);
	flis_convert_layers_icc(com.uniq->layers, old, args->profile, args->intent, conversion_flags(args));
	cmsCloseProfile(old);

	/* Land the new document profile.  No current_image_color_manage()
	 * here: the image is already managed (the guard above requires it),
	 * and that call would hop to the main thread for the status icon via
	 * execute_idle_and_wait_for_it — a blocking main-loop call, which is
	 * forbidden while the layer worker holds the stack writer lock
	 * (M-F12 rule 1). */
	current_image_set_icc_profile(copyICCProfile(args->profile));
	g_free(label);
	g_free(prof_desc);
	refresh_icc_transforms();
	undo_conclude_layers(undo, 0);	/* the worker records it and couples the entry */
	return 0;
}

gchar *icc_convert_to_log_hook(gpointer p, log_hook_detail detail) {
	struct icc_data *args = (struct icc_data *)p;
	gchar *desc = siril_color_profile_get_description(args->profile);
	gchar *ret = g_strdup_printf(_("Converted to ICC profile: %s"), desc);
	g_free(desc);
	return ret;
}
