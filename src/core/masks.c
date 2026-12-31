/*
* This file is part of Siril, an astronomy image processor.
* Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
* Copyright (C) 2012-2025 team free-astro (see more in AUTHORS file)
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

#include <math.h>

#include "algos/PSF.h"
#include "algos/star_finder.h"
#include "algos/statistics.h"
#include "core/fast_math.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "filters/mtf.h"
#include "io/image_format_fits.h"
#include "opencv/opencv.h" // for mask functions that use OpenCV
// (feathering, Gaussian blur and set_poly_in_mask())
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "filters/synthstar.h"

/* ===========================================================================
 * NDE serializers for the mask ops (flis-nde-sketch.md §11-§12)
 * ===========================================================================
 *
 * Making these Tier A (replayable/amendable) rather than Tier B matters more
 * than for a typical filter: a Tier-B record is a BARRIER in its chain, so a
 * single opaque "invert mask" would freeze every earlier mask edit.  Hence
 * even the four param-less mask ops get serializers.
 *
 * All the mask param structs are destructor-first PODs whose construction
 * sites leave destroy_fn NULL (the framework's destroy_any_args() falls back
 * to free()).  The deserializers set destroy_fn = free explicitly, which is
 * behaviourally identical.  The two structs with a gchar *filename member
 * (mask_from_channel_data, mask_from_lum_data) have no existing destructor
 * anywhere in the tree — see the note above mask_file_deserialize_common(). */

/* Shared param-less serializer for mask.clear / mask.invert / mask.autostretch
 * / mask.from_gradient.  Their call sites pass args->user = NULL and their
 * hooks (mask_clear_hook, mask_invert_hook, mask_autostretch_hook,
 * mask_from_gradient_hook) never dereference args->user, so handing replay a
 * dummy struct is safe.  serialize emits an empty blob; deserialize accepts
 * any blob (including "") and returns a minimal destructor-first heap struct
 * so replay always has a valid, freeable user pointer.  Mirrors command.c's
 * paramless_serialize/paramless_deserialize_v1. */
typedef struct { destructor destroy_fn; } mask_noparams_data;

static gchar *mask_noparams_serialize(gconstpointer user) {
	(void)user;
	GString *kv = nde_kv_start();
	return nde_kv_end(kv);   /* "" */
}

static gpointer mask_noparams_deserialize(const gchar *blob, int version) {
	/* All four param-less mask descriptors are .version = 1; the literal is
	 * used rather than op_desc_X.version because one function serves all
	 * four.  Bump this if any of them ever gains a version. */
	if (version > 1)
		return NULL;
	(void)blob;   /* no keys required — any blob (incl. "") is accepted */
	mask_noparams_data *d = calloc(1, sizeof(*d));
	if (d)
		d->destroy_fn = free;
	return d;
}

void mask_from_channel_data_free(void *p) {
	mask_from_channel_data *d = p;
	if (!d)
		return;
	g_free(d->filename);
	free(d);
}

void mask_from_lum_data_free(void *p) {
	mask_from_lum_data *d = p;
	if (!d)
		return;
	g_free(d->filename);
	free(d);
}

static void free_mask_from_stars_data(void *p) {
	mask_from_stars_data *d = p;
	if (!d)
		return;
	g_free(d->stars_blob);
	free(d);
}

mask_from_stars_data *new_mask_from_stars_data(void) {
	mask_from_stars_data *d = calloc(1, sizeof(mask_from_stars_data));
	if (d)
		d->destroy_fn = free_mask_from_stars_data;
	return d;
}

/* The stars are recorded like those of synthstar: the list if there was one,
 * else the parameters of the detection.  Records without either replay with
 * the current parameters. */
static gchar *mask_from_stars_serialize(gconstpointer user) {
	const mask_from_stars_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "r", d->r);
	nde_kv_add_float(kv, "feather", d->feather);
	nde_kv_add_bool(kv, "invert", d->invert);
	nde_kv_add_int(kv, "bitdepth", d->bitdepth);
	if (d->star_auto) {
		nde_kv_add_bool(kv, "stars_auto", TRUE);
		synthstar_conf_to_kv(kv, &d->star_conf);
	} else if (d->stars_blob) {
		nde_kv_add_str(kv, "stars", d->stars_blob);
	}
	return nde_kv_end(kv);
}

/* a depth for the data of a mask; -1, or 255 as it is stored, is that of the image */
static gboolean is_mask_depth(int bitpix) {
	return bitpix == 8 || bitpix == 16 || bitpix == 32 || bitpix == -1 || bitpix == UINT8_MAX;
}
#define BAD_MASK_DEPTH N_("The bit depth must be 8, 16 or 32.")

static gpointer mask_from_stars_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_from_stars.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float r, feather;
	gboolean invert;
	gint64 bitdepth;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "r", &r) &&
	                   nde_kv_get_float(kv, "feather", &feather) &&
	                   nde_kv_get_bool(kv, "invert", &invert) &&
	                   nde_kv_get_int(kv, "bitdepth", &bitdepth));
	mask_from_stars_data *d = new_mask_from_stars_data();
	if (d) {
		nde_kv_get_bool(kv, "stars_auto", &d->star_auto);
		if (d->star_auto && !synthstar_conf_from_kv(kv, &d->star_conf))
			d->star_auto = FALSE;
		const char *stars = nde_kv_get_str(kv, "stars");
		if (stars && *stars)
			d->stars_blob = g_strdup(stars);
		d->r = r;
		d->feather = feather;
		d->invert = invert;
		d->bitdepth = (int)bitdepth;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_from_stars_check(gconstpointer user) {
	const mask_from_stars_data *d = user;
	if (!(d->r >= 0.f && d->r <= 100.f))
		return g_strdup(_("The size of the stars must be in the range [0, 100]."));
	if (!(d->feather >= 0.f && d->feather <= 2000.f))
		return g_strdup(_("The feathering must be in the range [0, 2000]."));
	if (!is_mask_depth(d->bitdepth))
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

/* File-operand ops (Convention 1, phase 4.5): mask.from_channel and
 * mask.from_luminance take an OPTIONAL external image.  When filename is set
 * the mask is built from that file, otherwise from the current image, so an
 * empty/absent operand_path must round-trip as "no file" (NULL) rather than as
 * the empty string.  When a file is present we also pin its hash and size.
 *
 * Unlike linear_match these ops have NO replay_pre: their hooks load the file
 * themselves via mask_create_from_image(), after the replay has checked it
 * (nde_operand_resolve).
 *
 * `fit` is deliberately NOT serialized and is left NULL on deserialize: it is
 * a transient loaded image, not a parameter.
 *
 * Ownership: `filename` is OWNED by the struct.  It did not use to be —
 * the GUI g_strdup'd it while the command path assigned a borrowed pointer
 * into the command-word array, and no site set destroy_fn at all, so the
 * framework's plain free() leaked every GUI copy.  Serializing the field made
 * that inconsistency untenable (a deserialized struct must own what it
 * allocated), so both paths now copy and every site assigns
 * mask_from_channel_data_free / mask_from_lum_data_free. */
static void mask_file_serialize_common(GString *kv, const gchar *filename) {
	if (filename && *filename)
		nde_kv_add_operand(kv, filename);
}

/* Returns a freshly strdup'd copy of operand_path, or NULL when the key is
 * absent or empty ("no file" — build the mask from the current image). */
static gchar *mask_file_deserialize_common(GHashTable *kv) {
	const char *path = nde_kv_get_str(kv, "operand_path");
	return (path && *path) ? g_strdup(path) : NULL;
}

static gchar *mask_from_channel_serialize(gconstpointer user) {
	const mask_from_channel_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "channel", d->channel);
	nde_kv_add_bool(kv, "autostretch", d->autostretch);
	nde_kv_add_bool(kv, "invert", d->invert);
	nde_kv_add_int(kv, "bitpix", d->bitpix);
	mask_file_serialize_common(kv, d->filename);
	return nde_kv_end(kv);
}

static gpointer mask_from_channel_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_from_channel.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 channel, bitpix;
	gboolean autostretch, invert;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "channel", &channel) &&
	                   nde_kv_get_bool(kv, "autostretch", &autostretch) &&
	                   nde_kv_get_bool(kv, "invert", &invert) &&
	                   nde_kv_get_int(kv, "bitpix", &bitpix));
	mask_from_channel_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = mask_from_channel_data_free;
		d->channel = (int)channel;
		d->autostretch = autostretch;
		d->invert = invert;
		d->bitpix = (uint8_t)bitpix;
		d->filename = mask_file_deserialize_common(kv);
		d->fit = NULL;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_from_channel_check(gconstpointer user) {
	const mask_from_channel_data *d = user;
	if (d->channel < 0 || d->channel > 2)
		return g_strdup(_("The channel must be 0, 1 or 2."));
	if (!is_mask_depth(d->bitpix))
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

static gchar *mask_from_lum_serialize(gconstpointer user) {
	const mask_from_lum_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "rw", d->rw);
	nde_kv_add_float(kv, "gw", d->gw);
	nde_kv_add_float(kv, "bw", d->bw);
	nde_kv_add_bool(kv, "autostretch", d->autostretch);
	nde_kv_add_bool(kv, "invert", d->invert);
	nde_kv_add_bool(kv, "use_human", d->use_human);
	nde_kv_add_bool(kv, "use_even", d->use_even);
	nde_kv_add_int(kv, "bitpix", d->bitpix);
	mask_file_serialize_common(kv, d->filename);
	return nde_kv_end(kv);
}

static gpointer mask_from_lum_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_from_luminance.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float rw, gw, bw;
	gboolean autostretch, invert, use_human, use_even;
	gint64 bitpix;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "rw", &rw) &&
	                   nde_kv_get_float(kv, "gw", &gw) &&
	                   nde_kv_get_float(kv, "bw", &bw) &&
	                   nde_kv_get_bool(kv, "autostretch", &autostretch) &&
	                   nde_kv_get_bool(kv, "invert", &invert) &&
	                   nde_kv_get_bool(kv, "use_human", &use_human) &&
	                   nde_kv_get_bool(kv, "use_even", &use_even) &&
	                   nde_kv_get_int(kv, "bitpix", &bitpix));
	mask_from_lum_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = mask_from_lum_data_free;
		d->rw = rw;
		d->gw = gw;
		d->bw = bw;
		d->autostretch = autostretch;
		d->invert = invert;
		d->use_human = use_human;
		d->use_even = use_even;
		d->bitpix = (uint8_t)bitpix;
		d->filename = mask_file_deserialize_common(kv);
		d->fit = NULL;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_from_lum_check(gconstpointer user) {
	const mask_from_lum_data *d = user;
	if (!isfinite(d->rw) || !isfinite(d->gw) || !isfinite(d->bw))
		return g_strdup(_("The weights must be finite numbers."));
	if (!is_mask_depth(d->bitpix))
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

static gchar *mask_thresh_serialize(gconstpointer user) {
	const mask_thresh_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "min_val", d->min_val);
	nde_kv_add_float(kv, "max_val", d->max_val);
	nde_kv_add_float(kv, "range", d->range);
	return nde_kv_end(kv);
}

static gpointer mask_thresh_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_threshold.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float min_val, max_val, range;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "min_val", &min_val) &&
	                   nde_kv_get_float(kv, "max_val", &max_val) &&
	                   nde_kv_get_float(kv, "range", &range));
	mask_thresh_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->min_val = min_val;
		d->max_val = max_val;
		d->range = range;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_thresh_check(gconstpointer user) {
	const mask_thresh_data *d = user;
	if (!(d->min_val < d->max_val))
		return g_strdup(_("Low value must be less than high value, aborting."));
	if (!(d->range >= 0.f && d->range <= USHRT_MAX_SINGLE))
		return g_strdup(_("Feathering range is outside mask value range, aborting."));
	return NULL;
}

static void free_mask_polygon_data(void *p) {
	mask_polygon_data *d = p;
	if (!d)
		return;
	g_free(d->points);
	free(d);
}

mask_polygon_data *new_mask_polygon_data(const UserPolygon *poly, gboolean add) {
	mask_polygon_data *d = calloc(1, sizeof(mask_polygon_data));
	if (!d) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	d->destroy_fn = free_mask_polygon_data;
	d->add = add;
	d->bitdepth = get_default_mask_bitpix();
	d->n_points = poly->n_points;
	d->points = g_new(point, MAX(poly->n_points, 0));
	for (int i = 0; i < poly->n_points; i++)
		d->points[i] = poly->points[i];
	return d;
}

/* the points as x,y,x,y,... */
static gchar *mask_polygon_serialize(gconstpointer user) {
	const mask_polygon_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "add", d->add);
	nde_kv_add_int(kv, "bitdepth", d->bitdepth);
	if (d->created)
		nde_kv_add_bool(kv, NDE_MASK_KEY_IMAGE_SIZE, TRUE);
	GString *pts = g_string_new(NULL);
	gchar buf[G_ASCII_DTOSTR_BUF_SIZE];
	for (int i = 0; i < d->n_points; i++) {
		g_string_append_printf(pts, "%s%s", i ? "," : "", g_ascii_dtostr(buf, sizeof buf, d->points[i].x));
		g_string_append_printf(pts, ",%s", g_ascii_dtostr(buf, sizeof buf, d->points[i].y));
	}
	nde_kv_add_str(kv, "points", pts->str);
	g_string_free(pts, TRUE);
	return nde_kv_end(kv);
}

static gpointer mask_polygon_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_polygon.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gboolean add;
	gint64 bitdepth;
	const char *points = nde_kv_get_str(kv, "points");
	NDE_KV_REQUIRE(kv, points && nde_kv_get_bool(kv, "add", &add) &&
	                   nde_kv_get_int(kv, "bitdepth", &bitdepth));
	gchar **v = g_strsplit(points, ",", -1);
	const guint n = g_strv_length(v);
	mask_polygon_data *d = NULL;
	if (n >= 2 && n % 2 == 0 && (d = calloc(1, sizeof(*d)))) {
		d->destroy_fn = free_mask_polygon_data;
		d->add = add;
		d->bitdepth = (int)bitdepth;
		d->n_points = n / 2;
		d->points = g_new(point, n / 2);
		for (guint i = 0; i < n && d; i++) {
			gchar *end;
			const double c = g_ascii_strtod(v[i], &end);
			if (end == v[i] || *end || !isfinite(c)) {
				free_mask_polygon_data(d);
				d = NULL;
			} else if (i % 2) {
				d->points[i / 2].y = c;
			} else {
				d->points[i / 2].x = c;
			}
		}
	}
	g_strfreev(v);
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_polygon_check(gconstpointer user) {
	const mask_polygon_data *d = user;
	if (!is_mask_depth(d->bitdepth))
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

static gchar *mask_blur_serialize(gconstpointer user) {
	const mask_blur_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "radius", d->radius);
	return nde_kv_end(kv);
}

static gpointer mask_blur_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_blur.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float radius;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "radius", &radius));
	mask_blur_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->radius = radius;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_blur_check(gconstpointer user) {
	const mask_blur_data *d = user;
	if (!(d->radius > 0.f && d->radius <= 1000.f))
		return g_strdup(_("The radius must be > 0 and <= 1000."));
	return NULL;
}

static gchar *mask_feather_serialize(gconstpointer user) {
	const mask_feather_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "distance", d->distance);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "mode", d->mode);
	return nde_kv_end(kv);
}

static gpointer mask_feather_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_feather.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float distance;
	gint64 mode;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "distance", &distance) &&
	                   nde_kv_get_int(kv, "mode", &mode));
	mask_feather_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->distance = distance;
		d->mode = (feather_mode)mode;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_feather_check(gconstpointer user) {
	const mask_feather_data *d = user;
	if (!(d->distance > 0.f && d->distance <= 2000.f))
		return g_strdup(_("The distance must be > 0 and <= 2000."));
	if (d->mode < FEATHER_INNER || d->mode > FEATHER_EDGE)
		return g_strdup(_("Unknown mode of feathering."));
	return NULL;
}

static gchar *mask_fmul_serialize(gconstpointer user) {
	const mask_fmul_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "factor", d->factor);
	return nde_kv_end(kv);
}

static gpointer mask_fmul_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_multiply.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float factor;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "factor", &factor));
	mask_fmul_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->factor = factor;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_fmul_check(gconstpointer user) {
	const mask_fmul_data *d = user;
	if (!(d->factor >= 0.f) || !isfinite(d->factor))
		return g_strdup(_("The factor must be >= 0."));
	return NULL;
}

static gchar *mask_bitpix_serialize(gconstpointer user) {
	const mask_bitpix_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "bitpix", d->bitpix);
	return nde_kv_end(kv);
}

static gpointer mask_bitpix_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_bitpix.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 bitpix;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "bitpix", &bitpix));
	mask_bitpix_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->bitpix = (uint8_t)bitpix;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_bitpix_check(gconstpointer user) {
	const mask_bitpix_data *d = user;
	if (d->bitpix != 8 && d->bitpix != 16 && d->bitpix != 32)
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

static gchar *mask_from_color_serialize(gconstpointer user) {
	const mask_from_color_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "chrom_center_r", d->chrom_center_r);
	nde_kv_add_float(kv, "chrom_center_g", d->chrom_center_g);
	nde_kv_add_float(kv, "chrom_center_b", d->chrom_center_b);
	nde_kv_add_float(kv, "chrom_tolerance", d->chrom_tolerance);
	nde_kv_add_float(kv, "lum_min", d->lum_min);
	nde_kv_add_float(kv, "lum_max", d->lum_max);
	nde_kv_add_int(kv, "feather_radius", d->feather_radius);
	nde_kv_add_bool(kv, "invert", d->invert);
	nde_kv_add_int(kv, "bitpix", d->bitpix);
	nde_kv_add_bool(kv, "cleanup", d->cleanup);
	return nde_kv_end(kv);
}

static gpointer mask_from_color_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mask_from_color.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float cr, cg, cb, tol, lmin, lmax;
	gint64 feather_radius, bitpix;
	gboolean invert, cleanup;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "chrom_center_r", &cr) &&
	                   nde_kv_get_float(kv, "chrom_center_g", &cg) &&
	                   nde_kv_get_float(kv, "chrom_center_b", &cb) &&
	                   nde_kv_get_float(kv, "chrom_tolerance", &tol) &&
	                   nde_kv_get_float(kv, "lum_min", &lmin) &&
	                   nde_kv_get_float(kv, "lum_max", &lmax) &&
	                   nde_kv_get_int(kv, "feather_radius", &feather_radius) &&
	                   nde_kv_get_bool(kv, "invert", &invert) &&
	                   nde_kv_get_int(kv, "bitpix", &bitpix) &&
	                   nde_kv_get_bool(kv, "cleanup", &cleanup));
	mask_from_color_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->chrom_center_r = cr;
		d->chrom_center_g = cg;
		d->chrom_center_b = cb;
		d->chrom_tolerance = tol;
		d->lum_min = lmin;
		d->lum_max = lmax;
		d->feather_radius = (int)feather_radius;
		d->invert = invert;
		d->bitpix = (uint8_t)bitpix;
		d->cleanup = cleanup;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mask_from_color_check(gconstpointer user) {
	const mask_from_color_data *d = user;
	if (!(d->chrom_center_r >= 0.f && d->chrom_center_r <= 1.f && d->chrom_center_g >= 0.f && d->chrom_center_g <= 1.f &&
			d->chrom_center_b >= 0.f && d->chrom_center_b <= 1.f))
		return g_strdup(_("The values of the colour must be in the range [0, 1]."));
	if (!(d->chrom_tolerance >= 0.f && d->chrom_tolerance <= 1.f))
		return g_strdup(_("The tolerance must be in the range [0, 1]."));
	if (!(d->lum_min >= 0.f && d->lum_max <= 1.f && d->lum_min <= d->lum_max))
		return g_strdup(_("The limits of the luminance must be in the range [0, 1], and the low one not above the high one."));
	if (d->feather_radius < 0)
		return g_strdup(_("The feather radius must be >= 0."));
	if (!is_mask_depth(d->bitpix))
		return g_strdup(_(BAD_MASK_DEPTH));
	return NULL;
}

/* Op descriptors for the mask operations (generic_mask_worker).  mem_ratio
 * describes the hook's own working set in units of the MASK size; the
 * worker's swap-path snapshot of the whole fit is accounted separately by
 * default_mask_mem_hook, which also runs for mem_ratio-0 ops (they pay the
 * snapshot too — ratio 0 only means the hook itself allocates nothing).
 * Sites that create a mask keep their per-invocation mask_creation flag. */
const op_descriptor op_desc_mask_from_stars = {
	.id = "mask.from_stars", .version = 1, .mask_hook = mask_from_stars_hook,
	.log_hook = mask_from_stars_log, .description = N_("Mask from stars"),
	.mem_ratio = 1.0f, .flags = OP_MASK_FROM_IMAGE,
	.serialize = mask_from_stars_serialize, .deserialize = mask_from_stars_deserialize,
	.check = mask_from_stars_check,
};
const op_descriptor op_desc_mask_from_channel = {
	.id = "mask.from_channel", .version = 1, .mask_hook = mask_from_channel_hook,
	.log_hook = mask_from_channel_log, .description = N_("Mask from channel"),
	.mem_ratio = 1.0f, .flags = OP_MASK_FROM_IMAGE,
	.serialize = mask_from_channel_serialize, .deserialize = mask_from_channel_deserialize,
	.check = mask_from_channel_check,
};
const op_descriptor op_desc_mask_from_luminance = {
	.id = "mask.from_luminance", .version = 1, .mask_hook = mask_from_lum_hook,
	.log_hook = mask_from_lum_log, .description = N_("Mask from luminance"),
	.mem_ratio = 1.0f, .flags = OP_MASK_FROM_IMAGE,
	.serialize = mask_from_lum_serialize, .deserialize = mask_from_lum_deserialize,
	.check = mask_from_lum_check,
};
/* clear has no log_hook and no memory check */
const op_descriptor op_desc_mask_clear = {
	.id = "mask.clear", .version = 1, .mask_hook = mask_clear_hook,
	.description = N_("Clear mask"), .mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_noparams_serialize, .deserialize = mask_noparams_deserialize,
};
/* Default label from the command; the GUI site overrides it. */
const op_descriptor op_desc_mask_threshold = {
	.id = "mask.threshold", .version = 1, .mask_hook = mask_thresh_hook,
	.log_hook = mask_thresh_log, .description = N_("Apply intensity threshold to mask"),
	.mem_ratio = 1.0f, .flags = 0,
	.serialize = mask_thresh_serialize, .deserialize = mask_thresh_deserialize,
	.check = mask_thresh_check,
};
const op_descriptor op_desc_mask_blur = {
	.id = "mask.blur", .version = 1, .mask_hook = mask_blur_hook,
	.log_hook = mask_blur_log, .description = N_("Blur mask"),
	.mem_ratio = 2.0f, .flags = 0,
	.serialize = mask_blur_serialize, .deserialize = mask_blur_deserialize,
	.check = mask_blur_check,
};
const op_descriptor op_desc_mask_feather = {
	.id = "mask.feather", .version = 1, .mask_hook = mask_feather_hook,
	.log_hook = mask_feather_log, .description = N_("Feather mask"),
	.mem_ratio = 2.0f, .flags = 0,
	.serialize = mask_feather_serialize, .deserialize = mask_feather_deserialize,
	.check = mask_feather_check,
};
const op_descriptor op_desc_mask_multiply = {
	.id = "mask.multiply", .version = 1, .mask_hook = mask_fmul_hook,
	.log_hook = mask_fmul_log, .description = N_("Multiply mask"),
	.mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_fmul_serialize, .deserialize = mask_fmul_deserialize,
	.check = mask_fmul_check,
};
const op_descriptor op_desc_mask_polygon = {
	.id = "mask.polygon", .version = 1, .mask_hook = mask_polygon_hook,
	.log_hook = mask_polygon_log, .description = N_("Draw polygon in mask"),
	.mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_polygon_serialize, .deserialize = mask_polygon_deserialize,
	.check = mask_polygon_check,
};
/* invert has no log_hook */
const op_descriptor op_desc_mask_invert = {
	.id = "mask.invert", .version = 1, .mask_hook = mask_invert_hook,
	.description = N_("Invert mask"), .mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_noparams_serialize, .deserialize = mask_noparams_deserialize,
};
/* autostretch has no log_hook; the siril_actions site overrides mem_ratio */
const op_descriptor op_desc_mask_autostretch = {
	.id = "mask.autostretch", .version = 1, .mask_hook = mask_autostretch_hook,
	.description = N_("Autostretch mask"), .mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_noparams_serialize, .deserialize = mask_noparams_deserialize,
};
const op_descriptor op_desc_mask_bitpix = {
	.id = "mask.bitpix", .version = 1, .mask_hook = mask_bitpix_hook,
	.log_hook = mask_bitpix_log, .description = N_("Change mask bitdepth"),
	.mem_ratio = 1.0f, .flags = 0,
	.serialize = mask_bitpix_serialize, .deserialize = mask_bitpix_deserialize,
	.check = mask_bitpix_check,
};
const op_descriptor op_desc_mask_from_color = {
	.id = "mask.from_color", .version = 1, .mask_hook = mask_from_color_hook,
	.log_hook = mask_from_color_log, .description = N_("Mask from color"),
	.mem_ratio = 1.5f, .flags = OP_MASK_FROM_IMAGE,
	.serialize = mask_from_color_serialize, .deserialize = mask_from_color_deserialize,
	.check = mask_from_color_check,
};
/* from_gradient has no log_hook */
const op_descriptor op_desc_mask_from_gradient = {
	.id = "mask.from_gradient", .version = 1, .mask_hook = mask_from_gradient_hook,
	.description = N_("Gradient of mask"), .mem_ratio = 0.0f, .flags = 0,
	.serialize = mask_noparams_serialize, .deserialize = mask_noparams_deserialize,
};

/* Image op (generic_image_worker): the autostretch applied to build a mask,
 * distinct from the mask.* ops above.  No log_hook (an MTF HISTORY card makes
 * no sense for mask generation). */
const op_descriptor op_desc_mask_mtf_autostretch = {
	.id = "mask.mtf_autostretch", .version = 1, .image_hook = mtf_single_image_hook,
	.description = N_("Autostretch mask"), .mem_ratio = 1.0f, .flags = 0,
};

void free_mask(mask_t* mask) {
	free(mask->data);
	free(mask);
}

void set_mask_active(fits *fit, gboolean state) {
	fit->mask_active = state;
	if (fit == gfit)
		gui_iface.update_mask_enable(state);
}

// Create a test mask : the left half of the image has mask value 255,
// the right half has mask value 0. Any existing mask is
// freed and remade. Return 0 on success.

FAST_MATH_PUSH
int mask_create_test(fits *fit, uint8_t bitpix) {
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32))
		return 1;

	if (fit->mask)
		free_mask(fit->mask);

	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	fit->mask->bitpix = bitpix;
	fit->mask->data = malloc((size_t)fit->rx * fit->ry * (bitpix / 8));
	if (!fit->mask->data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	size_t rx = fit->rx, ry = fit->ry, hrx = rx / 2;

	switch (bitpix) {
		case 8: {
			uint8_t* restrict m = (uint8_t*) fit->mask->data;
			for (size_t y = 0 ; y < ry ; y++) {
				for (size_t x = 0 ; x < rx ; x++) {
					m[y * rx + x] = x < hrx ? 255 : 0;
				}
			}
			break;
		}
		case 16: {
			uint16_t* restrict m = (uint16_t*) fit->mask->data;
			for (size_t y = 0 ; y < ry ; y++) {
				for (size_t x = 0 ; x < rx ; x++) {
					m[y * rx + x] = x < hrx ? 65535 : 0;
				}
			}
			break;
		}
		case 32: {
			float* restrict m = (float*) fit->mask->data;
			for (size_t y = 0 ; y < ry ; y++) {
				for (size_t x = 0 ; x < rx ; x++) {
					m[y * rx + x] = x < hrx ? 1.f : 0;
				}
			}
			break;
		}
	}
	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}
FAST_MATH_POP

// Create a mask with ones-like property (i.e. full applicability: we
// use 8-bit masks so all values are set to 255). Any existing mask is
// freed and remade. Return 0 on success.

FAST_MATH_PUSH
int mask_create_ones_like(fits *fit, uint8_t bitpix) {
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32))
		return 1;

	if (fit->mask)
		free_mask(fit->mask);

	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	fit->mask->bitpix = bitpix;
	fit->mask->data = malloc((size_t)fit->rx * fit->ry * (bitpix / 8));
	if (!fit->mask->data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	size_t rx = fit->rx, ry = fit->ry;

	switch (bitpix) {
		case 8: {
			uint8_t* m = (uint8_t*) fit->mask->data;
			memset(m, 255, rx * ry);
			break;
		}
		case 16: {
			uint16_t* m = (uint16_t*) fit->mask->data;
			memset(m, 0xFF, rx * ry * sizeof(uint16_t));
			break;
		}
		case 32: {
			float* restrict m = (float*) fit->mask->data;
			size_t n = rx * ry;
			for (size_t i = 0; i < n; ++i)
				m[i] = 1.0f;
			break;
		}
		default:
			siril_log_debug("Error! Unhandled bitpix in mask_create_ones_like\n");
			free_mask(fit->mask);
			fit->mask = NULL;
			return 1;
	}
	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}
FAST_MATH_POP

// Create a mask with zeroes-like property. Any existing mask is freed
// and remade. Returns 0 on success.

int mask_create_zeroes_like(fits *fit, uint8_t bitpix) {
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32))
		return 1;

	if (fit->mask)
		free_mask(fit->mask);

	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	fit->mask->bitpix = bitpix;
	fit->mask->data = calloc((size_t)fit->rx * fit->ry, bitpix / 8);
	if (!fit->mask->data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}

// TODO: should the following functions take account of orig_bitpix or something to identify 16-bit FITS
// where the data is actually 8-bit (ie has  a max value of 255)?

FAST_MATH_PUSH
int mask_create_from_channel(fits *fit, fits *source, int chan, uint8_t bitpix) {
	if (!fit) return 1; // no FITS struct
	if (!source) return 1; // no source FITS struct
	if (chan >= source->naxes[2]) return 1; // channel out of range

	set_mask_active(fit, FALSE);
	if (fit->mask)
		free_mask(fit->mask);

	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	fit->mask->bitpix = bitpix;
	fit->mask->data = malloc((size_t)fit->rx * fit->ry * (bitpix / 8));
	if (!fit->mask->data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	size_t rx = fit->rx, ry = fit->ry, npixels = rx * ry;

	switch (bitpix) {
		case 8: {
			uint8_t* m = (uint8_t*) fit->mask->data;
			if (source->type == DATA_USHORT) {
				WORD* c = source->pdata[chan];
				if (source->orig_bitpix == BYTE_IMG) {
					for (size_t i = 0 ; i < npixels ;i++) {
						m[i] = (uint8_t) c[i];
					}
				} else {
					for (size_t i = 0 ; i < npixels ;i++) {
						m[i] = (uint8_t)(((uint32_t) c[i] * 255 + 32895) >> 16);
					}
				}
			} else {
				float *c = source->fpdata[chan];
				for (size_t i = 0 ; i < npixels ;i++) {
					m[i] = roundf_to_BYTE(c[i] * UCHAR_MAX_SINGLE);
				}
			}
			break;
		}
		case 16: {
			uint16_t* m = (uint16_t*) fit->mask->data;
			if (source->type == DATA_USHORT) {
				uint16_t* c =source->pdata[chan];
				if (source->orig_bitpix == BYTE_IMG) {
					for (size_t i = 0 ; i < npixels ;i++) {
						m[i] = (c[i] << 8) | c[i];
					}
				} else {
					memcpy(fit->mask->data, source->pdata[chan], npixels * sizeof(WORD));
				}
			} else {
				float* c = source->fpdata[chan];
				for (size_t i = 0 ; i < npixels ; i++) {
					m[i] = roundf_to_WORD(c[i] * USHRT_MAX_SINGLE);
				}
			}
			break;
		}
		case 32: {
			if (source->type == DATA_FLOAT) {
				memcpy(fit->mask->data, source->fpdata[chan], npixels * sizeof(float));
			} else {
				float* m = (float*) fit->mask->data;
				WORD* c = source->pdata[chan];
				for (size_t i = 0 ; i < npixels ;i++) {
					m[i] = c[i] * INV_USHRT_MAX_SINGLE;
				}
			}
			break;
		}
	}
	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}
FAST_MATH_POP

FAST_MATH_PUSH
int mask_create_from_luminance(fits *fit, fits *source, float rw, float gw, float bw, uint8_t bitpix) {
	if (!fit || !source) return 1;

	if (source->naxes[2] == 1) {
		siril_log_debug("mask_create_from_luminance called on mono image, using mono channel as luminance\n");
		return mask_create_from_channel(fit, source, 0, bitpix);
	}

	set_mask_active(fit, FALSE);
	if (fit->mask) free_mask(fit->mask);

	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) return 1;

	fit->mask->bitpix = bitpix;
	size_t npixels = (size_t)fit->rx * fit->ry;

	// Correct byte allocation: bitpix / 8 gives bytes per pixel
	size_t bytes_per_pixel = bitpix / 8;
	fit->mask->data = malloc(npixels * bytes_per_pixel);

	if (!fit->mask->data) {
		free(fit->mask);
		fit->mask = NULL;
		PRINT_ALLOC_ERR;
		return 1;
	}

	// Pre-calculate scaling factors
	// If weights rw+gw+bw = 1.0, no extra division is needed for float.
	// For USHORT (0-65535) to Float (0-1.0), factor is 1/65535.
	float ushort_to_float = 1.0f / 65535.0f;

	switch (bitpix) {
		case 8: {
			uint8_t* m = (uint8_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float lum;
				if (source->type == DATA_USHORT) {
					// Convert USHORT sum to 0.0-255.0 range
					lum = (source->pdata[RLAYER][i] * rw + source->pdata[GLAYER][i] * gw + source->pdata[BLAYER][i] * bw) / 257.0f;
				} else {
					// Float (0.0-1.0) to 0.0-255.0 range
					lum = (source->fpdata[RLAYER][i] * rw + source->fpdata[GLAYER][i] * gw + source->fpdata[BLAYER][i] * bw) * 255.0f;
				}
				m[i] = roundf_to_BYTE(lum);
			}
			break;
		}
		case 16: {
			uint16_t* m = (uint16_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float lum;
				if (source->type == DATA_USHORT) {
					// Source is already 0-65535, just apply weights
					lum = (source->pdata[RLAYER][i] * rw + source->pdata[GLAYER][i] * gw + source->pdata[BLAYER][i] * bw);
				} else {
					// Float 0.0-1.0 to 0-65535
					lum = (source->fpdata[RLAYER][i] * rw + source->fpdata[GLAYER][i] * gw + source->fpdata[BLAYER][i] * bw) * 65535.0f;
				}
				m[i] = roundf_to_WORD(lum);
			}
			break;
		}
		case 32: {
			float* m = (float*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				if (source->type == DATA_USHORT) {
					// USHORT to 0.0-1.0
					m[i] = (source->pdata[RLAYER][i] * rw + source->pdata[GLAYER][i] * gw + source->pdata[BLAYER][i] * bw) * ushort_to_float;
				} else {
					// Float to Float
					m[i] = (source->fpdata[RLAYER][i] * rw + source->fpdata[GLAYER][i] * gw + source->fpdata[BLAYER][i] * bw);
				}
			}
			break;
		}
	}

	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}
FAST_MATH_POP

int mask_create_from_luminance_even(fits *fit, fits *source, uint8_t bitpix) {
	float third = 1.f / 3.f;
	return mask_create_from_luminance(fit, source, third, third, third, bitpix);
}

int mask_create_from_luminance_human(fits *fit, fits *source, uint8_t bitpix) {
	return mask_create_from_luminance(fit, source, 0.2126, 0.7152, 0.0722, bitpix);
}


/**
 * Creates a mask based on chromaticity (pure color) and luminance (brightness) ranges
 * This separates color selection from brightness, allowing you to select colors
 * across all brightness levels independently.
 *
 * Chromaticity represents the pure color ratios (r/(r+g+b), g/(r+g+b), b/(r+g+b))
 * Luminance is calculated using standard photometric weights
 *
 * @param fit Output mask structure
 * @param source Source image to analyze
 * @param chrom_center_r Red component of target chromaticity (0.0 - 1.0)
 * @param chrom_center_g Green component of target chromaticity (0.0 - 1.0)
 * @param chrom_center_b Blue component of target chromaticity (0.0 - 1.0)
 *                       Note: these should sum to 1.0 for a valid chromaticity
 * @param chrom_tolerance Maximum distance in chromaticity space to accept (0.0 - 1.0)
 *                        Smaller = more selective, larger = broader color range
 * @param lum_min Minimum luminance (0.0 - 1.0)
 * @param lum_max Maximum luminance (0.0 - 1.0)
 * @param feather_radius Feathering radius in pixels (0 = no feathering)
 * @param invert If TRUE, inverts the mask
 * @param bitpix Output bit depth (8, 16, or 32)
 * @return 0 on success, 1 on failure
 *
 * Example use cases:
 * - Select all red stars regardless of magnitude:
 *   chrom_center=(0.6, 0.2, 0.2), tolerance=0.15, lum_min=0.01, lum_max=1.0
 * - Select bright blue nebula regions:
 *   chrom_center=(0.2, 0.3, 0.5), tolerance=0.2, lum_min=0.3, lum_max=1.0
 * - Select faint H-alpha emission:
 *   chrom_center=(0.7, 0.2, 0.1), tolerance=0.1, lum_min=0.0, lum_max=0.2
 */
FAST_MATH_PUSH
int mask_create_from_chromaticity_luminance(fits *fit, fits *source,
                                            float chrom_center_r, float chrom_center_g, float chrom_center_b,
                                            float chrom_tolerance,
                                            float lum_min, float lum_max,
                                            int feather_radius, gboolean invert,
                                            uint8_t bitpix) {
	if (!fit || !source) return 1;
	if (source->naxes[2] == 1) {
		siril_log_error(_("Color mask requires RGB image\n"));
		return 1;
	}

	// Normalize chromaticity center (in case user didn't)
	float chrom_sum = chrom_center_r + chrom_center_g + chrom_center_b;
	if (chrom_sum < 0.001f) {
		siril_log_error(_("Invalid chromaticity center (sum near zero)\n"));
		return 1;
	}
	chrom_center_r /= chrom_sum;
	chrom_center_g /= chrom_sum;
	chrom_center_b /= chrom_sum;

	set_mask_active(fit, FALSE);
	if (fit->mask) free_mask(fit->mask);
	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) return 1;
	fit->mask->bitpix = bitpix;

	size_t npixels = (size_t)fit->rx * fit->ry;
	size_t bytes_per_pixel = bitpix / 8;
	fit->mask->data = malloc(npixels * bytes_per_pixel);
	if (!fit->mask->data) {
		free(fit->mask);
		fit->mask = NULL;
		PRINT_ALLOC_ERR;
		return 1;
	}

	float *temp_mask = malloc(npixels * sizeof(float));
	if (!temp_mask) {
		free(fit->mask->data);
		free(fit->mask);
		fit->mask = NULL;
		PRINT_ALLOC_ERR;
		return 1;
	}

	// Standard photometric luminance weights (ITU-R BT.709)
	const float lum_r = 0.2126f;
	const float lum_g = 0.7152f;
	const float lum_b = 0.0722f;

	// Create initial mask based on chromaticity and luminance ranges
	for (size_t i = 0; i < npixels; i++) {
		float r, g, b;

		// Normalize RGB to 0.0-1.0
		if (source->type == DATA_USHORT) {
			r = source->pdata[RLAYER][i] / 65535.0f;
			g = source->pdata[GLAYER][i] / 65535.0f;
			b = source->pdata[BLAYER][i] / 65535.0f;
		} else {
			r = source->fpdata[RLAYER][i];
			g = source->fpdata[GLAYER][i];
			b = source->fpdata[BLAYER][i];
		}

		// Calculate luminance (brightness independent of color)
		float luminance = lum_r * r + lum_g * g + lum_b * b;

		// Calculate chromaticity (color independent of brightness)
		float rgb_sum = r + g + b;
		float chrom_r, chrom_g, chrom_b;

		if (rgb_sum > 0.0001f) {
			// Normal case: pixel has some brightness
			chrom_r = r / rgb_sum;
			chrom_g = g / rgb_sum;
			chrom_b = b / rgb_sum;
		} else {
			// Very dark pixel: chromaticity is undefined
			// Set to neutral gray to avoid matching
			chrom_r = 1.0f / 3.0f;
			chrom_g = 1.0f / 3.0f;
			chrom_b = 1.0f / 3.0f;
		}

		// Calculate chromaticity distance (Euclidean distance in RGB chromaticity space)
		float dr = chrom_r - chrom_center_r;
		float dg = chrom_g - chrom_center_g;
		float db = chrom_b - chrom_center_b;
		float chrom_distance = sqrtf(dr*dr + dg*dg + db*db);

		// Check if pixel is within chromaticity tolerance and luminance range
		gboolean in_chrom_range = (chrom_distance <= chrom_tolerance);
		gboolean in_lum_range = (luminance >= lum_min && luminance <= lum_max);

		// For very dark pixels, we can optionally be more lenient
		// since chromaticity is unreliable near black
		if (rgb_sum < 0.001f && in_lum_range) {
			// Pixel is essentially black - exclude it regardless of "chromaticity"
			temp_mask[i] = 0.0f;
		} else {
			temp_mask[i] = (in_chrom_range && in_lum_range) ? 1.0f : 0.0f;
		}
	}

	// Convert to output format with optional inversion
	switch (bitpix) {
		case 8: {
			uint8_t *m = (uint8_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float val = invert ? (1.0f - temp_mask[i]) : temp_mask[i];
				m[i] = roundf_to_BYTE(val * 255.0f);
			}
			break;
		}
		case 16: {
			uint16_t *m = (uint16_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float val = invert ? (1.0f - temp_mask[i]) : temp_mask[i];
				m[i] = roundf_to_WORD(val * 65535.0f);
			}
			break;
		}
		case 32: {
			float *m = (float*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				m[i] = invert ? (1.0f - temp_mask[i]) : temp_mask[i];
			}
			break;
		}
	}

	// Apply feathering if requested
	if (feather_radius > 0) {
			mask_feather(fit, feather_radius, FEATHER_OUTER);
	}

	free(temp_mask);
	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	return 0;
}
FAST_MATH_POP

/**
* mask_create_from_image:
* @fit: The target fits structure where the mask will be stored
* @filename: Path to the source image file
* @chan: Channel to use (-1 for luminance, 0 for R, 1 for G, 2 for B)
* @bitpix: Output bit depth (8, 16, or 32)
* @weight_r: Red channel weight for luminance calculation (ignored if chan != -1)
* @weight_g: Green channel weight for luminance calculation (ignored if chan != -1)
* @weight_b: Blue channel weight for luminance calculation (ignored if chan != -1)
* @autostretch: Whether to autostretch the source image before creating the mask
*
* Creates a mask from an external image file. If chan is -1, uses luminance
* with the specified weights. Otherwise, uses the specified channel.
*
* Returns: 0 on success, 1 on error
*/
int mask_create_from_image(fits *fit, gchar *filename, int chan, uint8_t bitpix,
						double weight_r, double weight_g, double weight_b, gboolean autostretch) {
	if (!fit || !filename) {
		siril_log_debug("mask_create_from_image: invalid parameters\n");
		return 1;
	}
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32)) {
		siril_log_debug("mask_create_from_image: bitpix must be 8, 16, or 32\n");
		return 1;
	}
	if (chan < -1 || chan > 2) {
		siril_log_debug("mask_create_from_image: chan must be -1 (luminance), 0 (R), 1 (G), or 2 (B)\n");
		return 1;
	}

	// Validate luminance weights if using luminance mode
	if (chan == -1) {
		double weight_sum = weight_r + weight_g + weight_b;
		if (weight_sum < 0.99 || weight_sum > 1.01) {
			siril_log_warning(_("Warning: luminance weights sum to %.3f (should be 1.0), normalizing\n"), weight_sum);
			// Normalize weights
			if (weight_sum > 0.0) {
				weight_r /= weight_sum;
				weight_g /= weight_sum;
				weight_b /= weight_sum;
			} else {
				// Use even weights as fallback
				weight_r = weight_g = weight_b = 0.333;
			}
		}
	}

	// Load the source image
	fits *source = calloc(1, sizeof(fits));
	if (!source) {
		PRINT_ALLOC_ERR;
		return 1;
	}

	int retval = readfits(filename, source, FALSE, FALSE);
	if (retval) {
		siril_log_error(_("Failed to load mask image: %s\n"), filename);
		free(source);
		return 1;
	}

	// Check dimensions match
	if (fit->rx != source->rx || fit->ry != source->ry) {
		siril_log_error(_("Mask image dimensions (%ux%u) do not match target image (%ux%u)\n"), source->rx, source->ry, fit->rx, fit->ry);
		clearfits(source);
		free(source);
		return 1;
	}

	// Check channel validity for the source image
	if (chan >= 0 && chan >= source->naxes[2]) {
		siril_log_error(_("Channel %d not available in source image (has %u channels)\n"), chan, source->naxes[2]);
		clearfits(source);
		free(source);
		return 1;
	}

	if (autostretch) {
		struct mtf_data *gi_data = create_mtf_data();
		if (!gi_data) {
			PRINT_ALLOC_ERR;
			clearfits(source);
			free(source);
			return 1;
		}
		gi_data->fit = source;
		gi_data->auto_display_compensation = FALSE;
		gi_data->is_preview = FALSE;
		gi_data->linked = TRUE;

		// Create generic_img_args
		struct generic_img_args *gi_args = calloc(1, sizeof(struct generic_img_args));
		if (!gi_args) {
			PRINT_ALLOC_ERR;
			destroy_mtf_data(gi_data);
			clearfits(source);
			free(source);
			return 1;
		}
		// Compute the autostretch parameters
		if (find_linked_midtones_balance(source, AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, &gi_data->params) == MTF_NO_MEMORY) {
			free(gi_args);
			destroy_mtf_data(gi_data);
			clearfits(source);
			free(source);
			return 1;
		}
		gi_data->params.do_red = gi_data->params.do_green =gi_data->params.do_blue = TRUE;

		gi_args->fit = source;
		gi_args->op = &op_desc_mask_mtf_autostretch;
		gi_args->not_shown = TRUE;
		gi_args->idle_function = end_generic_image;
		gi_args->user = gi_data;
		gi_args->max_threads = com.max_thread;

		// Run worker synchronously - cleanup happens via destructor
		gpointer result = generic_image_worker(gi_args);

		if (result) {
			gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Mask creation failed"),
								_("Failed to create mask."));
			clearfits(source);
			free(source);
			return 1;
		}
	}

	if (chan == -1) {
		// Use luminance with specified weights
		siril_log_message(_("Creating mask from luminance of %s (weights: R=%.3f, G=%.3f, B=%.3f)\n"),
			filename, weight_r, weight_g, weight_b);
		retval = mask_create_from_luminance(fit, source, weight_r, weight_g, weight_b, bitpix);
	} else {
		// Use specific channel
		const char *chan_names[] = {"red", "green", "blue"};
		const char *chan_name = (source->naxes[2] == 1) ? "mono" : chan_names[chan];
		siril_log_message(_("Creating mask from %s channel of %s\n"), chan_name, filename);
		retval = mask_create_from_channel(fit, source, chan, bitpix);
	}

	// Clean up
	clearfits(source);
	free(source);

	if (retval == 0) {
		siril_log_message(_("Mask created successfully from image\n"));
	} else {
		siril_log_error(_("Failed to create mask from image\n"));
	}

	return retval;
}

#undef max
#define max(a,b) \
({ __typeof__ (a) _a = (a); \
	__typeof__ (b) _b = (b); \
	_a > _b ? _a : _b; })

#undef min
#define min(a,b) \
({ __typeof__ (a) _a = (a); \
	__typeof__ (b) _b = (b); \
	_a < _b ? _a : _b; })

FAST_MATH_PUSH
int mask_create_from_stars(fits *fit, float n_fwhm, uint8_t bitpix, mask_from_stars_data *prov) {
	if (!fit) return 1;
	if (n_fwhm <= 0.f) {
		siril_log_debug("mask_create_from_stars: n_fwhm must be positive\n");
		return 1;
	}
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32)) {
		siril_log_debug("mask_create_from_stars: bitpix must be 8, 16, or 32\n");
		return 1;
	}

	psf_star **stars = NULL;
	int nb_stars = 0;
	gboolean stars_needs_freeing = FALSE;

	// Take a private, reader-locked copy of com.stars so the long mask-fill
	// loop below doesn't dereference a list another thread may free/replace.
	// A replayed step has its own list, or the parameters to detect them again.
	const gboolean replayed = prov && (prov->star_auto || prov->stars_blob);
	if (!replayed)
		stars = snapshot_com_stars(&nb_stars);
	else if (prov->stars_blob)
		stars = synthstar_stars_from_blob(prov->stars_blob, &nb_stars);
	int comstar_count_masks = nb_stars;
	if (stars)
		stars_needs_freeing = TRUE;

	if (comstar_count_masks < 1) {
		// snapshot_com_stars() can return a non-NULL but empty array (first
		// duplicate_psf OOM); free it before findstar_worker overwrites stars.
		if (stars_needs_freeing) {
			free_fitted_stars(stars);
			stars = NULL;
			stars_needs_freeing = FALSE;
		}
		// Need to detect stars
		struct starfinder_data *sf_data = calloc(1, sizeof(struct starfinder_data));
		if (!sf_data) {
			siril_log_error(_("Memory allocation failed\n"));
			// snapshot already freed above; stars_needs_freeing is FALSE here.
			return 1;
		}

		sf_data->im.fit = fit;
		sf_data->im.from_seq = NULL;
		sf_data->im.index_in_seq = -1;
		sf_data->layer = (fit->naxes[2] == 1) ? 0 : 1;
		sf_data->max_stars_fitted = MAX_STARS;
		sf_data->selection = (rectangle){0, 0, 0, 0};
		sf_data->save_eqcoords = FALSE;
		sf_data->ref_wcs = NULL;
		sf_data->stars = &stars;
		sf_data->nb_stars = &nb_stars;
		sf_data->threading = MULTI_THREADED;
		sf_data->update_GUI = FALSE;
		sf_data->process_all_images = FALSE;
		sf_data->already_in_thread = FALSE;
		sf_data->keep_stars = FALSE;

		int retval = 0;
		if (replayed) {
			WITH_STARFINDER_CONF(&prov->star_conf,
					retval = GPOINTER_TO_INT(findstar_worker(sf_data)));
		} else {
			if (prov) {
				prov->star_auto = TRUE;
				prov->star_conf = com.pref.starfinder_conf;
			}
			retval = GPOINTER_TO_INT(findstar_worker(sf_data));
		}
		free(sf_data);

		if (retval != 0 || !stars) {
			siril_log_error(_("Star detection failed\n"));
			if (stars)
				free_fitted_stars(stars);
			return 1;
		}
		stars_needs_freeing = TRUE;
	}

	if (nb_stars < 1 || !stars) {
		siril_log_error(_("No stars detected in the image.\n"));
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		return 1;
	}

	siril_log_message(_("Creating mask from %d stars (n_fwhm = %.2f)...\n"), nb_stars, n_fwhm);
	if (prov && !replayed && !prov->star_auto)
		prov->stars_blob = synthstar_stars_to_blob(stars, nb_stars);

	// Free existing mask if present
	if (fit->mask) {
		set_mask_active(fit, FALSE);
		free_mask(fit->mask);
	}

	// Create new mask
	fit->mask = calloc(1, sizeof(mask_t));
	if (!fit->mask) {
		PRINT_ALLOC_ERR;
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		return 1;
	}

	fit->mask->bitpix = bitpix;
	size_t npixels = fit->rx * fit->ry;
	fit->mask->data = calloc(npixels, bitpix / 8);
	if (!fit->mask->data) {
		PRINT_ALLOC_ERR;
		free(fit->mask);
		fit->mask = NULL;
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		return 1;
	}

	int dimx = fit->rx;
	int dimy = fit->ry;

	// For each star, create a disc-shaped mask
	for (int n = 0; n < nb_stars; n++) {
		// Use the average of fwhmx and fwhmy
		float fwhm = (stars[n]->fwhmx + stars[n]->fwhmy) / 2.0f;
		float radius = n_fwhm * fwhm / 2.0f;
		int x = (int)roundf(stars[n]->xpos);
		int y = (int)roundf(stars[n]->ypos);

		// Calculate bounding box
		int xmin = max(0, (int)floorf(x - radius));
		int xmax = min(dimx - 1, (int)ceilf(x + radius));
		int ymin = max(0, (int)floorf(y - radius));
		int ymax = min(dimy - 1, (int)ceilf(y + radius));

		float radius_sq = radius * radius;

		// Fill the disc
		for (int yy = ymin; yy <= ymax; yy++) {
			for (int xx = xmin; xx <= xmax; xx++) {
				float dx = xx + 0.5 - stars[n]->xpos;
				float dy = yy + 0.5 - stars[n]->ypos;
				float dist_sq = dx * dx + dy * dy;

				if (dist_sq <= radius_sq) {
					// Use inverted y-coordinate like synthstar functions do
					size_t idx = xx + (size_t)(dimy - 1 - yy) * dimx;
					switch (bitpix) {
						case 8: {
							uint8_t *m = (uint8_t*)fit->mask->data;
							m[idx] = 255;
							break;
						}
						case 16: {
							uint16_t *m = (uint16_t*)fit->mask->data;
							m[idx] = 65535;
							break;
						}
						case 32: {
							float *m = (float*)fit->mask->data;
							m[idx] = 1.0f;
							break;
						}
					}
				}
			}
		}
	}

	if (stars_needs_freeing)
		free_fitted_stars(stars);

	set_mask_active(fit, TRUE);
	gui_iface.on_mask_state_changed();
	siril_log_message(_("Star mask created successfully.\n"));
	return 0;
}
FAST_MATH_POP

int mask_autostretch(fits *fit) {
	struct mtf_params *params = calloc(1, sizeof(struct mtf_params));
	if (!params) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	// Convert the mask to a temporary fits struct
	fits *mfit = mask_to_fits(fit);
	if (!mfit) {
		PRINT_ALLOC_ERR;
		free(params);
		return 1;
	}
	// Compute the autostretch parameters
	if (find_linked_midtones_balance(mfit, AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, params) == MTF_NO_MEMORY) {
		free(params);
		clearfits(mfit);
		free(mfit);
		return 1;
	}
	params->do_red = params->do_green = params->do_blue = TRUE;

	// Compute the autostretch
	apply_linked_mtf_to_fits(mfit, mfit, *params, TRUE);
	free(params);

	// Update the mask
	mask_t *mask = fits_to_mask(mfit);
	clearfits(mfit);
	free(mfit);
	if (!mask) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	free_mask(fit->mask);
	fit->mask = mask;

	return 0;
}

int get_default_mask_bitpix() {
	return com.pref.default_mask_bitpix > 0 ? com.pref.default_mask_bitpix : gfit->type == DATA_FLOAT ? 32 : gfit->orig_bitpix == BYTE_IMG ? 8 : 16;
}

// Creates a fits struct representing the mask in fit. This allows for masks to be
// processed with the generic_image_worker (using a special idle to re-update the
// mask with the result)
// 8-bit masks are scaled to 16-bit range for better interoperability with processing
// functions, 16-bit and 32-bit masks are converted directly into data or fdata
// These fits structs are always mono (because masks are always mono)

fits *mask_to_fits(fits *fit) {
	if (!fit || !fit->mask || !fit->mask->data)
		return NULL;

	size_t npixels = fit->rx * fit->ry;
	fits *mfit = calloc(1, sizeof(fits));
	if (!mfit)
		return NULL;
	copyfits(fit, mfit, CP_FORMAT, -1);
	mfit->naxes[2] = 1;
	mfit->data = NULL;
	mfit->fdata = NULL;
	switch (fit->mask->bitpix) {
		case 8: {
			mfit->data = malloc(fit->rx * fit->ry * sizeof(WORD));
			if (!mfit->data)
				goto no_memory;
			uint8_t *m = (uint8_t*) fit->mask->data;
			for (size_t i = 0 ; i < npixels ; i++) {
				mfit->data[i] = ((uint16_t) m[i] << 8) | m[i]; // exact scaling to WORD range
			}
			mfit->orig_bitpix = BYTE_IMG; // We set this so we can revert it when converting back
			mfit->bitpix = USHORT_IMG;
			mfit->type = DATA_USHORT;
			break;
		}
		case 16: {
			mfit->data = malloc(fit->rx * fit->ry * sizeof(WORD));
			if (!mfit->data)
				goto no_memory;
			memcpy(mfit->data, fit->mask->data, npixels * sizeof(WORD));
			mfit->orig_bitpix = USHORT_IMG; // So we know this was always 16-bit when converting back
			mfit->bitpix = USHORT_IMG;
			mfit->type = DATA_USHORT;
			break;
		}
		case 32: {
			mfit->fdata = malloc(fit->rx * fit->ry * sizeof(float));
			if (!mfit->fdata)
				goto no_memory;
			memcpy(mfit->fdata, fit->mask->data, npixels * sizeof(float));
			mfit->orig_bitpix = FLOAT_IMG;
			mfit->bitpix = FLOAT_IMG;
			mfit->type = DATA_FLOAT;
			break;
		}
		default: {
			free(mfit);
			return NULL;
		}
	}
	mfit->pdata[0] = mfit->pdata[1] = mfit->pdata[2] = mfit->data;
	mfit->fpdata[0] = mfit->fpdata[1] = mfit->fpdata[2] = mfit->fdata;
	invalidate_stats_from_fit(mfit);
	return mfit;
no_memory:
	PRINT_ALLOC_ERR;
	clearfits(mfit);
	free(mfit);
	return NULL;
}

mask_t *fits_to_mask(fits *mfit) {
	if (!mfit || (!mfit->data && !mfit->fdata))
		return NULL;

	if ((mfit->type == DATA_USHORT && !mfit->data) || (mfit->type == DATA_FLOAT && !mfit->fdata) || mfit->type == DATA_UNSUPPORTED)
		return NULL;

	size_t npixels = mfit->rx * mfit->ry;

	mask_t *mask = calloc(1, sizeof(mask_t));
	if (!mask)
		return NULL;

	switch (mfit->orig_bitpix) {

		/* Was originally 8-bit, expanded to 16-bit */
		case BYTE_IMG: {
			/* orig_bitpix is independent of the populated buffer (type): an
			 * 8/16-bit file loaded as float has data == NULL. Guard before use. */
			if (!mfit->data) {
				free(mask);
				return NULL;
			}
			mask->bitpix = 8;
			mask->data = malloc(npixels * sizeof(uint8_t));
			if (!mask->data) {
				free(mask);
				return NULL;
			}

			uint8_t  *dst = (uint8_t *)mask->data;
			uint16_t *src = (uint16_t *)mfit->data;

			for (size_t i = 0; i < npixels; i++) {
				dst[i] = (uint8_t)(((uint32_t)src[i] * 255 + 32895) >> 16);
			}
			break;
		}

		/* Was originally 16-bit */
		case USHORT_IMG: {
			if (!mfit->data) {
				free(mask);
				return NULL;
			}
			mask->bitpix = 16;
			mask->data = malloc(npixels * sizeof(uint16_t));
			if (!mask->data) {
				free(mask);
				return NULL;
			}

			memcpy(mask->data, mfit->data, npixels * sizeof(uint16_t));
			break;
		}

		/* Was originally 32-bit float */
		case FLOAT_IMG: {
			if (!mfit->fdata) {
				free(mask);
				return NULL;
			}
			mask->bitpix = 32;
			mask->data = malloc(npixels * sizeof(float));
			if (!mask->data) {
				free(mask);
				return NULL;
			}

			memcpy(mask->data, mfit->fdata, npixels * sizeof(float));
			break;
		}

		default:
			free(mask);
			return NULL;
	}

	return mask;
}

// Threshold the mask based on min-max range with optional intensity-based feathering
// feather_width: feather zone width on each side of the thresholds
int mask_threshold(fits *fit, float min_val, float max_val, float feather_width) {
	if (!fit || !fit->mask || !fit->mask->data) {
		siril_log_debug("mask_threshold: invalid mask\n");
		return 1;
	}
	if (min_val > max_val) {
		siril_log_debug("mask_threshold: min_val must be <= max_val\n");
		return 1;
	}
	feather_width /= fit->mask->bitpix == 8 ? 255.f : fit->mask->bitpix == 16 ? 65535.f : 1.f;
	if (feather_width < 0.f || feather_width > 1.f) {
		siril_log_debug("mask_threshold: feather_width out of range\n");
		return 1;
	}

	size_t npixels = fit->rx * fit->ry;
	float actual_min = min_val;
	float actual_max = max_val;
	float actual_feather = feather_width;

	// Scale range and feather values if normalized but mask is 8 or 16 bit
	const gboolean max_is_normalized = max_val < 1.f || (max_val == 1.f && min_val < 1.f);
	if (fit->mask->bitpix == 8) {
		if (actual_min < 1.f) actual_min = min_val * UCHAR_MAX;
		if (max_is_normalized) actual_max = max_val * UCHAR_MAX;
		actual_feather = feather_width * UCHAR_MAX;
	} else if (fit->mask->bitpix == 16) {
		if (actual_min < 1.f) actual_min = min_val * USHRT_MAX;
		if (max_is_normalized) actual_max = max_val * USHRT_MAX;
		actual_feather = feather_width * USHRT_MAX;
	}
	// bitpix == 32: all values already in [0,1], no scaling needed

	// Precompute reciprocal to replace division with multiplication in the hot loop
	const float inv_feather = (actual_feather > 0.f) ? (1.f / actual_feather) : 0.f;
	const float feather_lo  = actual_min - actual_feather;  // lower feather zone start
	const float feather_hi  = actual_max + actual_feather;  // upper feather zone end
	const int   do_feather  = (actual_feather > 0.f);

	switch (fit->mask->bitpix) {
		case 8: {
			uint8_t *m = (uint8_t*) fit->mask->data;
			uint8_t uint8min = roundf_to_BYTE(actual_min);
			uint8_t uint8max = roundf_to_BYTE(actual_max);
			if (!do_feather) {
				#pragma omp parallel for schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					uint8_t v = m[i];
					m[i] = ((uint8_t)(v - uint8min) <= (uint8_t)(uint8max - uint8min)) * 255;
				}
			} else {
				#pragma omp parallel for schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					float v = (float)m[i];

					float t_lo = (v - feather_lo) * inv_feather;
					float t_hi = (feather_hi - v) * inv_feather;

					t_lo = clamp01f(t_lo);
					t_hi = clamp01f(t_hi);

					t_lo = t_lo * t_lo * (3.f - 2.f * t_lo);
					t_hi = t_hi * t_hi * (3.f - 2.f * t_hi);

					float t =
						(v >= actual_min && v <= actual_max) * 1.f +
						(v >= feather_lo && v < actual_min)  * t_lo +
						(v > actual_max && v <= feather_hi)  * t_hi;

					m[i] = (uint8_t)(t * 255.f + 0.5f);
				}
			}
			break;
		}
		case 16: {
			uint16_t *m = (uint16_t*) fit->mask->data;
			if (!do_feather) {
				#pragma omp parallel for simd schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					m[i] = (m[i] >= actual_min && m[i] <= actual_max) ? USHRT_MAX : 0;
				}
			} else {
				#pragma omp parallel for simd schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					float v = (float) m[i];
					float t;
					if (v >= actual_min && v <= actual_max) {
						t = 1.f;
					} else if (v >= feather_lo && v < actual_min) {
						t = (v - feather_lo) * inv_feather;
						t = t * t * (3.f - 2.f * t);
					} else if (v > actual_max && v <= feather_hi) {
						t = (feather_hi - v) * inv_feather;
						t = t * t * (3.f - 2.f * t);
					} else {
						t = 0.f;
					}
					m[i] = (uint16_t) (t * USHRT_MAX + 0.5f);
				}
			}
			break;
		}
		case 32: {
			float *m = (float*) fit->mask->data;
			if (!do_feather) {
				#pragma omp parallel for simd schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					m[i] = (m[i] >= actual_min && m[i] <= actual_max) ? 1.f : 0.f;
				}
			} else {
				#pragma omp parallel for simd schedule(static)
				for (size_t i = 0; i < npixels; i++) {
					float v = m[i];
					float t;
					if (v >= actual_min && v <= actual_max) {
						t = 1.f;
					} else if (v >= feather_lo && v < actual_min) {
						t = (v - feather_lo) * inv_feather;
						t = t * t * (3.f - 2.f * t);
					} else if (v > actual_max && v <= feather_hi) {
						t = (feather_hi - v) * inv_feather;
						t = t * t * (3.f - 2.f * t);
					} else {
						t = 0.f;
					}
					m[i] = t;
				}
			}
			break;
		}
		default:
			siril_log_debug("mask_threshold: unsupported bitpix %d\n", fit->mask->bitpix);
			return 1;
	}
	return 0;
}

// Invert the mask. Returns 0 on success.
int mask_invert(fits *fit) {
	if (!fit->mask || !fit->mask->data)
		return 1;
	uint8_t bitpix = fit->mask->bitpix;
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32))
		return 1;
	size_t npixels = fit->rx * fit->ry;
	switch(bitpix) {
		case 8: {
			uint8_t* restrict m = (uint8_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				m[i] = ~m[i];
			}
			break;
		}
		case 16: {
			uint16_t* restrict m = (uint16_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				m[i] = ~m[i];
			}
			break;
		}
		case 32: {
			float* restrict m = (float*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float v = 1.f - m[i];
				if (v < 0.f) v = 0.f;
				if (v > 1.f) v = 1.f;
				m[i] = v;
			}
			break;
		}
		default:
			siril_log_debug("Error! Unhandled bitpix in mask_create_ones_like\n");
			return 1;
	}
	return 0;
}

// Scale the mask by factor f. Returns 0 on success.
int mask_scale(fits *fit, float f) {
	if (!fit->mask || !fit->mask->data)
		return 1;
	uint8_t bitpix = fit->mask->bitpix;
	if (!(bitpix == 8 || bitpix == 16 || bitpix == 32))
		return 1;
	size_t npixels = fit->rx * fit->ry;
	switch(bitpix) {
		case 8: {
			uint8_t* restrict m = (uint8_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float v = m[i] * f;
				m[i] = roundf_to_BYTE(v);
			}
			break;
		}
		case 16: {
			uint16_t* restrict m = (uint16_t*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float v = m[i] * f;
				m[i] = roundf_to_WORD(v);
			}
			break;
		}
		case 32: {
			float* restrict m = (float*) fit->mask->data;
			for (size_t i = 0; i < npixels; i++) {
				float v = m[i] * f;
				if (v < 0.f) v = 0.f;
				if (v > 1.f) v = 1.f;
				m[i] = v;
			}
			break;
		}
		default:
			siril_log_debug("Error! Unhandled bitpix in mask_scale\n");
			return 1;
	}
	return 0;
}

int mask_change_bitpix(fits* fit, uint8_t new_bitpix) {
	if (!fit->mask || !fit->mask->data) return 1;

	uint8_t old_bitpix = fit->mask->bitpix;
	size_t npixels = fit->rx * fit->ry;
	if (new_bitpix == old_bitpix) return 0; // nothing to do, but not an error

	switch (old_bitpix) {
		case 8: {
			uint8_t* old_data = (uint8_t*) fit->mask->data;
			switch (new_bitpix) {
				case 16: {
					uint16_t *new_data = malloc(npixels * sizeof(uint16_t));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (uint16_t) (old_data[i] << 8) | old_data[i];
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 16;
					break;
				}
				case 32: {
					float *new_data = malloc(npixels * sizeof(float));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (float) old_data[i] * INV_UCHAR_MAX_SINGLE;
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 32;
					break;
				}
				default: {
					return 1;
				}
			}
			break;
		}
		case 16: {
			uint16_t* old_data = (uint16_t*) fit->mask->data;
			switch (new_bitpix) {
				case 8: {
					uint8_t *new_data = malloc(npixels * sizeof(uint8_t));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (uint8_t)(((uint32_t) old_data[i] * 255 + 32895) >> 16);
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 8;
					break;
				}
				case 32: {
					float *new_data = malloc(npixels * sizeof(float));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (float) old_data[i] * INV_USHRT_MAX_SINGLE;
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 32;
					break;
				}
				default: {
					return 1;
				}
			}
			break;
		}
		case 32: {
			float* old_data = (float*) fit->mask->data;
			switch (new_bitpix) {
				case 8: {
					uint8_t *new_data = malloc(npixels * sizeof(uint8_t));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (uint8_t) roundf_to_BYTE(old_data[i] * UCHAR_MAX_SINGLE);
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 8;
					break;
				}
				case 16: {
					uint16_t *new_data = malloc(npixels * sizeof(uint16_t));
					if (!new_data) {
						PRINT_ALLOC_ERR;
						return 1;
					}
					for (size_t i = 0 ; i < npixels ; i++) {
						new_data[i] = (uint16_t) roundf_to_WORD(old_data[i] * USHRT_MAX_SINGLE);
					}
					free(old_data);
					fit->mask->data = (void*) new_data;
					fit->mask->bitpix = 16;
					break;
				}
				default: {
					return 1;
				}
			}
			break;
		}
		default: {
			return 1;
		}
	}
	return 0;
}

// Hook functions for mask operations
int mask_from_stars_hook(struct generic_mask_args *args) {
	mask_from_stars_data *data = (mask_from_stars_data *)args->user;

	int retval = mask_create_from_stars(args->fit, data->r, data->bitdepth, data);
	if (!retval && data->feather > 0.f) {
		retval = mask_feather(args->fit, data->feather, FEATHER_OUTER);
	}
	if (!retval && data->invert) {
		retval = mask_invert(args->fit);
	}
	return retval;
}

static gboolean end_embedded_autostretch(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args*) p;
	free_generic_img_args(args);
	return FALSE;
}

int mask_from_channel_hook(struct generic_mask_args *args) {
	mask_from_channel_data *data = (mask_from_channel_data *)args->user;
	int retval;
	if (data->filename) {
		retval = mask_create_from_image(args->fit, data->filename, data->channel, data->bitpix, 0.0, 0.0, 0.0, data->autostretch);
		if (!retval && data->invert) {
			retval = mask_invert(args->fit);
		}
	} else {
		// We have to autostretch first, otherwise we get signal crushing
		fits *fit = args->fit;
		if (data->autostretch && fit) {
			fits *ffit = calloc(1, sizeof(fits));
			if (!ffit || copyfits(args->fit, ffit, CP_ALLOC | CP_COPYA | CP_FORMAT, -1)) {
				PRINT_ALLOC_ERR;
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			struct mtf_data *gi_data = create_mtf_data();
			if (!gi_data) {
				PRINT_ALLOC_ERR;
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			gi_data->fit = ffit;
			gi_data->auto_display_compensation = FALSE;
			gi_data->is_preview = FALSE;
			gi_data->linked = TRUE;

			// Create generic_img_args
			struct generic_img_args *gi_args = calloc(1, sizeof(struct generic_img_args));
			if (!gi_args) {
				PRINT_ALLOC_ERR;
				destroy_mtf_data(gi_data);
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			// Compute the autostretch parameters
			if (find_linked_midtones_balance(ffit, AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, &gi_data->params) == MTF_NO_MEMORY) {
				free(gi_args);
				destroy_mtf_data(gi_data);
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			gi_data->params.do_red = gi_data->params.do_green =gi_data->params.do_blue = TRUE;

			gi_args->fit = ffit;
			gi_args->op = &op_desc_mask_mtf_autostretch;
			gi_args->not_shown = TRUE;
			gi_args->idle_function = end_embedded_autostretch;
			gi_args->user = gi_data;
			gi_args->max_threads = com.max_thread;


			// Run worker synchronously - cleanup happens via destructor
			gpointer result = generic_image_worker(gi_args);

			if (result) {
				gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Mask creation failed"),
									_("Failed to create mask."));
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			fit = ffit;
		}
		retval = mask_create_from_channel(fit, fit, data->channel, data->bitpix);

		if (!retval && data->invert) {
			retval = mask_invert(fit);
		}
		if (fit != args->fit) {
			if (args->fit->mask)
				free_mask(args->fit->mask);
			args->fit->mask = fit->mask;
			fit->mask = NULL;
			clearfits(fit);
			free(fit);
		}
	}
	return retval;
}

int mask_from_lum_hook(struct generic_mask_args *args) {
	mask_from_lum_data *data = (mask_from_lum_data *)args->user;

	int retval;
	if (data->filename) {
		retval = mask_create_from_image(args->fit, data->filename, -1, data->bitpix, data->rw, data->gw, data->bw, data->autostretch);
		if (!retval && data->invert) {
			retval = mask_invert(args->fit);
		}
	} else {
		// We have to autostretch first, otherwise we get signal crushing
		fits *fit = args->fit;
		if (data->autostretch && fit) {
			fits *ffit = calloc(1, sizeof(fits));
			if (!ffit || copyfits(args->fit, ffit, CP_ALLOC | CP_COPYA | CP_FORMAT, -1)) {
				PRINT_ALLOC_ERR;
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			struct mtf_data *gi_data = create_mtf_data();
			if (!gi_data) {
				PRINT_ALLOC_ERR;
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			gi_data->fit = ffit;
			gi_data->auto_display_compensation = FALSE;
			gi_data->is_preview = FALSE;
			gi_data->linked = TRUE;

			// Create generic_img_args
			struct generic_img_args *gi_args = calloc(1, sizeof(struct generic_img_args));
			if (!gi_args) {
				PRINT_ALLOC_ERR;
				/* gi_data (an mtf_data) is the thing to destroy here; 'data' is
				 * the hook's mask_from_lum_data, owned by the caller. Destroying
				 * 'data' was both a type-confused free and a leak of gi_data. */
				destroy_mtf_data(gi_data);
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			// Compute the autostretch parameters
			if (find_linked_midtones_balance(ffit, AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, &gi_data->params) == MTF_NO_MEMORY) {
				free(gi_args);
				destroy_mtf_data(gi_data);
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			gi_data->params.do_red = gi_data->params.do_green =gi_data->params.do_blue = TRUE;

			gi_args->fit = ffit;
			gi_args->op = &op_desc_mask_mtf_autostretch;
			gi_args->not_shown = TRUE;
			gi_args->idle_function = end_embedded_autostretch;
			gi_args->user = gi_data;
			gi_args->max_threads = com.max_thread;

			// Run worker synchronously - cleanup happens via destructor
			gpointer result = generic_image_worker(gi_args);

			if (result) {
				gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Mask creation failed"),
									_("Failed to create mask."));
				clearfits(ffit);
				free(ffit);
				return 1;
			}
			fit = ffit;
		}

		if (data->use_human || (!data->use_even && data->rw < 0.f)) {
			retval = mask_create_from_luminance_human(fit, fit, data->bitpix);
		} else if (data->use_even) {
			retval = mask_create_from_luminance_even(fit, fit, data->bitpix);
		} else {
			retval = mask_create_from_luminance(fit, fit, data->rw, data->gw, data->bw, data->bitpix);
		}

		if (!retval && data->invert) {
			retval = mask_invert(fit);
		}

		if (fit != args->fit) {
			if (args->fit->mask)
				free_mask(args->fit->mask);
			args->fit->mask = fit->mask;
			fit->mask = NULL;
			clearfits(fit);
			free(fit);
		}
	}
	return retval;
}

/* Something to draw in is needed: without a mask, an empty one is made to add the
 * polygon to, and a full one to subtract it from. */
static int mask_draw_polygon(fits *fit, mask_polygon_data *data) {
	if (!fit->mask) {
		if (!fit->rx || !fit->ry ||
				(data->add ? mask_create_zeroes_like(fit, data->bitdepth)
				           : mask_create_ones_like(fit, data->bitdepth)))
			return 1;
		data->created = TRUE;
	}
	UserPolygon poly = { .n_points = data->n_points, .points = data->points };
	set_poly_in_mask(&poly, fit, data->add);
	return 0;
}

int mask_polygon_hook(struct generic_mask_args *args) {
	return mask_draw_polygon(args->fit, args->user);
}

int mask_thresh_hook(struct generic_mask_args *args) {
	mask_thresh_data *data = (mask_thresh_data*) args->user;
	/* args->fit, not gfit: the mask worker runs hooks on a private snapshot
	 * and installs the result by swap — a hook reaching for the global
	 * would mutate the live image behind the swap's back. */
	return mask_threshold(args->fit, data->min_val, data->max_val, data->range);
}

int mask_blur_hook(struct generic_mask_args *args) {
	mask_blur_data *data = (mask_blur_data *)args->user;
	return mask_apply_gaussian_blur(args->fit, data->radius);
}

int mask_clear_hook(struct generic_mask_args *args) {
	if (args->fit && args->fit->mask) {
		set_mask_active(args->fit, FALSE);
		free_mask(args->fit->mask);
		args->fit->mask = NULL;
		siril_log_message(_("Mask cleared\n"));
	}
	return 0;
}

int mask_feather_hook(struct generic_mask_args *args) {
	mask_feather_data *data = (mask_feather_data *)args->user;
	return mask_feather(args->fit, data->distance, data->mode);
}

int mask_fmul_hook(struct generic_mask_args *args) {
	mask_fmul_data *data = (mask_fmul_data *)args->user;
	return mask_scale(args->fit, data->factor);
}

int mask_invert_hook(struct generic_mask_args *args) {
	return mask_invert(args->fit);
}

int mask_autostretch_hook(struct generic_mask_args *args) {
	return mask_autostretch(args->fit);
}

int mask_bitpix_hook(struct generic_mask_args *args) {
	mask_bitpix_data *data = (mask_bitpix_data *)args->user;
	return mask_change_bitpix(args->fit, data->bitpix);
}

int mask_from_color_hook(struct generic_mask_args *args) {
	mask_from_color_data *data = (mask_from_color_data *)args->user;
	int retval = mask_create_from_chromaticity_luminance(args->fit, args->fit,
	                                               data->chrom_center_r,
	                                               data->chrom_center_g,
	                                               data->chrom_center_b,
	                                               data->chrom_tolerance,
	                                               data->lum_min, data->lum_max,
	                                               data->feather_radius,
	                                               data->invert,
	                                               data->bitpix);
	if (!retval) {
		retval = mask_cleanup_morphological(args->fit, 2, 2, 100); // TODO: possibly these params could be user configurable
	}
	return retval;
}

int mask_from_gradient_hook(struct generic_mask_args *args) {
	int retval = mask_update_with_gradient(args->fit);
	return retval;
}

// Log hooks
gchar *mask_from_stars_log(gpointer user, log_hook_detail detail) {
	mask_from_stars_data *data = (mask_from_stars_data *)user;
	return g_strdup_printf("Mask from stars: r=%.2f, feather=%.2f, invert=%d, bitdepth=%d",
	                       data->r, data->feather, data->invert, data->bitdepth);
}

gchar *mask_polygon_log(gpointer user, log_hook_detail detail) {
	const mask_polygon_data *data = user;
	return g_strdup(data->add ? _("Add polygon to image mask") : _("Subtract polygon from image mask"));
}

gchar *mask_thresh_log(gpointer user, log_hook_detail detail) {
	mask_thresh_data *data = (mask_thresh_data *)user;
	return g_strdup_printf("Mask thresholding: min=%.3f, max=%.3f, range=%.3f",
	                       data->min_val, data->max_val, data->range);
}

gchar *mask_from_channel_log(gpointer user, log_hook_detail detail) {
	mask_from_channel_data *data = (mask_from_channel_data *)user;
	return g_strdup_printf("Mask from channel: channel=%d, autostretch=%d, invert=%d, bitpix=%d%s%s",
	                       data->channel, data->autostretch, data->invert, data->bitpix,
	                       data->filename ? ", file=" : "", data->filename ? data->filename : "");
}

gchar *mask_from_lum_log(gpointer user, log_hook_detail detail) {
	mask_from_lum_data *data = (mask_from_lum_data *)user;
	return g_strdup_printf("Mask from luminance: rw=%.4f, gw=%.4f, bw=%.4f, autostretch=%d, invert=%d%s%s",
	                       data->rw, data->gw, data->bw, data->autostretch, data->invert,
	                       data->filename ? ", file=" : "", data->filename ? data->filename : "");
}

gchar *mask_blur_log(gpointer user, log_hook_detail detail) {
	mask_blur_data *data = (mask_blur_data *)user;
	return g_strdup_printf("Mask blur: radius=%.2f", data->radius);
}

gchar *mask_feather_log(gpointer user, log_hook_detail detail) {
	mask_feather_data *data = (mask_feather_data *)user;
	const char *mode_str = (data->mode == FEATHER_INNER) ? "inner" :
	                       (data->mode == FEATHER_OUTER) ? "outer" : "edge";
	return g_strdup_printf("Mask feather: distance=%.2f, mode=%s", data->distance, mode_str);
}

gchar *mask_fmul_log(gpointer user, log_hook_detail detail) {
	mask_fmul_data *data = (mask_fmul_data *)user;
	return g_strdup_printf("Mask multiply: factor=%.4f", data->factor);
}

gchar *mask_bitpix_log(gpointer user, log_hook_detail detail) {
	mask_bitpix_data *data = (mask_bitpix_data *)user;
	return g_strdup_printf("Mask bitdepth change: bitpix=%d", data->bitpix);
}

gchar *mask_from_color_log(gpointer user, log_hook_detail detail) {
	mask_from_color_data *data = (mask_from_color_data *)user;
	return g_strdup_printf("Mask from color: center=(%.3f,%.3f,%.3f), tol=%.3f, lum=(%.2f-%.2f), fr=%d, inv=%d",
	                       data->chrom_center_r, data->chrom_center_g, data->chrom_center_b,
	                       data->chrom_tolerance, data->lum_min, data->lum_max,
	                       data->feather_radius, data->invert);
}
