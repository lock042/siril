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

#include <math.h>
#include <string.h>

#include "algos/astrometry_solver.h"
#include "algos/demosaicing.h"
#include "algos/geometry.h"
#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/gps_parser.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "opencv/opencv.h"

/* ---------------------------------------------------------------------- *
 *  NDE serializers (flis-nde-sketch.md §11-§12).  Each pair serializes    *
 *  exactly the fields the matching image_hook reads that affect output    *
 *  pixels; runtime context (fit/seq/threads/destroy_fn) is skipped.       *
 *  All geometry param structs are POD; deserializers set destroy_fn to    *
 *  the module's existing free_*_args.                                     *
 * ---------------------------------------------------------------------- */

/* geometry.crop — hook reads params->area {x,y,w,h}. */
static gchar *crop_serialize(gconstpointer user) {
	const struct crop_args *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "x", p->area.x);
	nde_kv_add_int(kv, "y", p->area.y);
	nde_kv_add_int(kv, "w", p->area.w);
	nde_kv_add_int(kv, "h", p->area.h);
	return nde_kv_end(kv);
}

static gpointer crop_deserialize(const gchar *blob, int version) {
	if (version > op_desc_crop.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 x, y, w, h;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "x", &x) &&
	                   nde_kv_get_int(kv, "y", &y) &&
	                   nde_kv_get_int(kv, "w", &w) &&
	                   nde_kv_get_int(kv, "h", &h));
	struct crop_args *p = new_crop_args();
	if (p) {
		p->area.x = (int)x; p->area.y = (int)y;
		p->area.w = (int)w; p->area.h = (int)h;
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *crop_check(gconstpointer user) {
	const struct crop_args *d = user;
	if (d->area.x < 0 || d->area.y < 0 || d->area.w <= 0 || d->area.h <= 0)
		return g_strdup(_("The area to keep must have a width and a height, and begin inside the image."));
	return NULL;
}

/* geometry.rotation — hook reads area{x,y,w,h}, angle, interpolation,
 * cropped, clamp. */
static gchar *rotation_serialize(gconstpointer user) {
	const struct rotation_args *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "x", p->area.x);
	nde_kv_add_int(kv, "y", p->area.y);
	nde_kv_add_int(kv, "w", p->area.w);
	nde_kv_add_int(kv, "h", p->area.h);
	nde_kv_add_double(kv, "angle", p->angle);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "interp", p->interpolation);
	nde_kv_add_int(kv, "cropped", p->cropped);
	nde_kv_add_bool(kv, "clamp", p->clamp);
	/* the size of the image may be another one when it is replayed */
	if (p->whole)
		nde_kv_add_bool(kv, "whole", TRUE);
	return nde_kv_end(kv);
}

static gpointer rotation_deserialize(const gchar *blob, int version) {
	if (version > op_desc_rotation.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 x, y, w, h, interp, cropped;
	double angle;
	gboolean clamp;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "x", &x) &&
	                   nde_kv_get_int(kv, "y", &y) &&
	                   nde_kv_get_int(kv, "w", &w) &&
	                   nde_kv_get_int(kv, "h", &h) &&
	                   nde_kv_get_double(kv, "angle", &angle) &&
	                   nde_kv_get_int(kv, "interp", &interp) &&
	                   nde_kv_get_int(kv, "cropped", &cropped) &&
	                   nde_kv_get_bool(kv, "clamp", &clamp));
	struct rotation_args *p = new_rotation_args();
	if (p) {
		p->area.x = (int)x; p->area.y = (int)y;
		p->area.w = (int)w; p->area.h = (int)h;
		p->angle = angle;
		p->interpolation = (int)interp;
		p->cropped = (int)cropped;
		p->clamp = clamp;
		nde_kv_get_bool(kv, "whole", &p->whole);
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *rotation_check(gconstpointer user) {
	const struct rotation_args *d = user;
	if (!(d->angle >= -360.0 && d->angle <= 360.0))
		return g_strdup(_("The angle must be in the range [-360, 360]."));
	if (d->interpolation < OPENCV_NEAREST || d->interpolation > OPENCV_NONE)
		return g_strdup(_("Unknown interpolation."));
	return NULL;
}

/* geometry.mirrorx / geometry.mirrory — shared mirror_args; hooks call
 * mirrorx()/mirrory() unconditionally, x_axis is serialized anyway so the
 * op identity is fully captured by the record's op_id + this field. */
static gchar *mirror_serialize(gconstpointer user) {
	const struct mirror_args *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "x_axis", p->x_axis);
	return nde_kv_end(kv);
}

static gpointer mirror_deserialize(const gchar *blob, int version) {
	/* both mirror descriptors share version 1 */
	if (version > op_desc_mirrorx.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gboolean x_axis;
	NDE_KV_REQUIRE(kv, nde_kv_get_bool(kv, "x_axis", &x_axis));
	struct mirror_args *p = new_mirror_args();
	if (p)
		p->x_axis = x_axis;
	g_hash_table_unref(kv);
	return p;
}

/* geometry.binning — hook reads factor, mean. */
static gchar *binning_serialize(gconstpointer user) {
	const struct binning_args *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "factor", p->factor);
	nde_kv_add_bool(kv, "mean", p->mean);
	nde_kv_add_bool(kv, "keep_pixel_size", p->keep_pixel_size);
	return nde_kv_end(kv);
}

static gpointer binning_deserialize(const gchar *blob, int version) {
	if (version > op_desc_binning.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 factor;
	gboolean mean;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "factor", &factor) &&
	                   nde_kv_get_bool(kv, "mean", &mean));
	struct binning_args *p = new_binning_args();
	if (p) {
		p->factor = (int)factor;
		p->mean = mean;
		/* absent in older histories: as in the preferences */
		nde_kv_get_bool(kv, "keep_pixel_size", &p->keep_pixel_size);
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *binning_check(gconstpointer user) {
	const struct binning_args *d = user;
	if (d->factor <= 0)
		return g_strdup(_("Factor must be a number greater than 0."));
	return NULL;
}

/* geometry.resample — hook reads toX, toY, interpolation, clamp, update_wcs. */
static gchar *resample_serialize(gconstpointer user) {
	const struct resample_args *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "toX", p->toX);
	nde_kv_add_int(kv, "toY", p->toY);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "interp", p->interpolation);
	nde_kv_add_bool(kv, "clamp", p->clamp);
	nde_kv_add_bool(kv, "update_wcs", p->update_wcs);
	return nde_kv_end(kv);
}

static gpointer resample_deserialize(const gchar *blob, int version) {
	if (version > op_desc_resample.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 toX, toY, interp;
	gboolean clamp, update_wcs;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "toX", &toX) &&
	                   nde_kv_get_int(kv, "toY", &toY) &&
	                   nde_kv_get_int(kv, "interp", &interp) &&
	                   nde_kv_get_bool(kv, "clamp", &clamp) &&
	                   nde_kv_get_bool(kv, "update_wcs", &update_wcs));
	struct resample_args *p = new_resample_args();
	if (p) {
		p->toX = (int)toX;
		p->toY = (int)toY;
		p->interpolation = (opencv_interpolation)interp;
		p->clamp = clamp;
		p->update_wcs = update_wcs;
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *resample_check(gconstpointer user) {
	const struct resample_args *d = user;
	if (d->toX <= 0 || d->toY <= 0)
		return g_strdup(_("The width and the height must be greater than 0."));
	if (d->interpolation < OPENCV_NEAREST || d->interpolation > OPENCV_NONE)
		return g_strdup(_("Unknown interpolation."));
	return NULL;
}

/* Op descriptors — single source of truth for the geometry operations.
 * All change image dimensions, hence OP_GEOMETRY_CHANGING (the master worker
 * uses it to reproject annotations, the FLIS branch for more). */
const op_descriptor op_desc_crop = {
	.id = "geometry.crop", .version = 1,
	.image_hook = crop_image_hook_single,
	.log_hook = crop_log_hook,
	.description = N_("Crop"),
	.mem_ratio = 1.0f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = crop_serialize, .deserialize = crop_deserialize,
	.check = crop_check,
};

const op_descriptor op_desc_binning = {
	.id = "geometry.binning", .version = 1,
	.image_hook = binning_image_hook,
	.log_hook = binning_log_hook,
	.description = N_("Binning"),
	.mem_ratio = 1.5f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = binning_serialize, .deserialize = binning_deserialize,
	.check = binning_check,
};

/* mem_ratio is always computed per-site (from the scale factors), so the
 * descriptor default of 0 is never used — every site overrides it. */
const op_descriptor op_desc_resample = {
	.id = "geometry.resample", .version = 1,
	.image_hook = resample_image_hook,
	.log_hook = resample_log_hook,
	.description = N_("Resample"),
	.mem_ratio = 0.0f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = resample_serialize, .deserialize = resample_deserialize,
	.check = resample_check,
};

/* Default mem_ratio 2.0 (arbitrary-angle rotation); the 90°/180° variants
 * override it (and the description) at their sites. */
const op_descriptor op_desc_rotation = {
	.id = "geometry.rotation", .version = 1,
	.image_hook = rotation_image_hook,
	.log_hook = rotation_log_hook,
	.description = N_("Rotation"),
	.mem_ratio = 2.0f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = rotation_serialize, .deserialize = rotation_deserialize,
	.check = rotation_check,
};

const op_descriptor op_desc_mirrorx = {
	.id = "geometry.mirrorx", .version = 1,
	.image_hook = mirrorx_image_hook,
	.description = N_("Mirror X"),
	.mem_ratio = 1.0f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = mirror_serialize, .deserialize = mirror_deserialize,
};

const op_descriptor op_desc_mirrory = {
	.id = "geometry.mirrory", .version = 1,
	.image_hook = mirrory_image_hook,
	.description = N_("Mirror Y"),
	.mem_ratio = 1.0f,
	.flags = OP_GEOMETRY_CHANGING,
	.serialize = mirror_serialize, .deserialize = mirror_deserialize,
};

/* Mask helper functions */
// Helper function to resize mask
static int resize_mask(mask_t *mask, int old_rx, int old_ry, int new_rx, int new_ry, opencv_interpolation interpolation) {
	if (!mask || !mask->data) {
		return 0; // No mask to resize, not an error
	}

	int old_nbdata = old_rx * old_ry;
	int new_nbdata = new_rx * new_ry;

	/* cvResizeGaussian resizes its fits argument in place: it frees the
	 * input buffer and replaces the data pointer with the resized result.
	 * We must therefore hand it a *copy* of the mask data, never mask->data
	 * itself, otherwise mask->data would be freed underneath us and freed
	 * again below (double free). This mirrors transform_mask(). cvResizeGaussian
	 * only supports USHORT and FLOAT, so 8-bit masks are widened to USHORT
	 * and narrowed back afterwards. */
	WORD *input_ushort = NULL;
	float *input_float = NULL;
	gboolean needs_conversion = FALSE;

	if (mask->bitpix == 32) {
		input_float = malloc((size_t)old_nbdata * sizeof(float));
		if (!input_float) return -1;
		memcpy(input_float, mask->data, (size_t)old_nbdata * sizeof(float));
	} else if (mask->bitpix == 16 || mask->bitpix == 8) {
		input_ushort = malloc((size_t)old_nbdata * sizeof(WORD));
		if (!input_ushort) return -1;

		if (mask->bitpix == 8) {
			needs_conversion = TRUE;
			uint8_t *src = (uint8_t *)mask->data;
			for (int i = 0; i < old_nbdata; i++) {
				input_ushort[i] = (WORD)src[i];
			}
		} else {
			memcpy(input_ushort, mask->data, (size_t)old_nbdata * sizeof(WORD));
		}
	} else {
		return -1; // Invalid bitpix value
	}

	// Create temporary fits structure pointing at the copy
	fits temp_in = { 0 };
	temp_in.rx = old_rx;
	temp_in.ry = old_ry;
	temp_in.naxes[0] = old_rx;
	temp_in.naxes[1] = old_ry;
	temp_in.naxes[2] = 1;

	if (mask->bitpix == 32) {
		temp_in.type = DATA_FLOAT;
		temp_in.fdata = input_float;
		temp_in.fpdata[0] = temp_in.fdata;
		temp_in.fpdata[1] = temp_in.fdata;
		temp_in.fpdata[2] = temp_in.fdata;
	} else {
		temp_in.type = DATA_USHORT;
		temp_in.data = input_ushort;
		temp_in.pdata[0] = temp_in.data;
		temp_in.pdata[1] = temp_in.data;
		temp_in.pdata[2] = temp_in.data;
	}

	// cvResizeGaussian frees the copy and replaces it with the resized data
	if (cvResizeGaussian(&temp_in, new_rx, new_ry, interpolation, FALSE)) {
		if (input_ushort) free(input_ushort);
		if (input_float) free(input_float);
		return -1;
	}

	// The original mask data is no longer referenced; release it
	free(mask->data);

	if (mask->bitpix == 32) {
		mask->data = temp_in.fdata;
	} else if (needs_conversion) {
		// Narrow USHORT back to uint8_t
		uint8_t *new_data = malloc((size_t)new_nbdata * sizeof(uint8_t));
		if (!new_data) {
			free(temp_in.data);
			mask->data = NULL;
			return -1;
		}
		for (int i = 0; i < new_nbdata; i++) {
			new_data[i] = (uint8_t)(temp_in.data[i] > 255 ? 255 : temp_in.data[i]);
		}
		free(temp_in.data);
		mask->data = new_data;
	} else {
		mask->data = temp_in.data;
	}

	return 0;
}

// Helper function to bin mask
static int bin_mask(mask_t *mask, int old_rx, int old_ry, int bin_factor, gboolean mean) {
	if (!mask || !mask->data || bin_factor <= 0) {
		return 0; // No mask to bin, not an error
	}

	int new_rx = old_rx / bin_factor;
	int new_ry = old_ry / bin_factor;

	// Determine element size based on bitpix
	size_t elem_size;
	switch (mask->bitpix) {
		case 8:  elem_size = sizeof(uint8_t);  break;
		case 16: elem_size = sizeof(uint16_t); break;
		case 32: elem_size = sizeof(float);    break;
		default:
			return -1;
	}

	int newnbdata = new_rx * new_ry;
	void *newdata = malloc((size_t)newnbdata * elem_size);
	if (!newdata) {
		return -1;
	}

	if (mask->bitpix == 32) {
		float *buf = (float *)mask->data;
		float *new_buf = (float *)newdata;

		long k = 0;
		for (int row = 0; row < old_ry - bin_factor + 1; row += bin_factor) {
			for (int col = 0; col < old_rx - bin_factor + 1; col += bin_factor) {
				int c = 0;
				new_buf[k] = 0;
				for (int i = 0; i < bin_factor; i++) {
					for (int j = 0; j < bin_factor; j++) {
						new_buf[k] += buf[i + col + (j + row) * old_rx];
						c++;
					}
				}
				if (mean) new_buf[k] /= c;
				k++;
			}
		}
	} else if (mask->bitpix == 16) {
		WORD *buf = (WORD *)mask->data;
		WORD *new_buf = (WORD *)newdata;

		long k = 0;
		for (int row = 0; row < old_ry - bin_factor + 1; row += bin_factor) {
			for (int col = 0; col < old_rx - bin_factor + 1; col += bin_factor) {
				int c = 0;
				int tmp = 0;
				for (int i = 0; i < bin_factor; i++) {
					for (int j = 0; j < bin_factor; j++) {
						tmp += buf[i + col + (j + row) * old_rx];
						c++;
					}
				}
				if (mean) tmp /= c;
				new_buf[k] = truncate_to_WORD(tmp);
				k++;
			}
		}
	} else {
		// 8-bit: element size is one byte for both source and destination,
		// so read and write through uint8_t pointers (a WORD view would
		// over-read the source and overflow the byte-sized destination).
		uint8_t *buf = (uint8_t *)mask->data;
		uint8_t *new_buf = (uint8_t *)newdata;

		long k = 0;
		for (int row = 0; row < old_ry - bin_factor + 1; row += bin_factor) {
			for (int col = 0; col < old_rx - bin_factor + 1; col += bin_factor) {
				int c = 0;
				int tmp = 0;
				for (int i = 0; i < bin_factor; i++) {
					for (int j = 0; j < bin_factor; j++) {
						tmp += buf[i + col + (j + row) * old_rx];
						c++;
					}
				}
				if (mean) tmp /= c;
				new_buf[k] = (uint8_t)(tmp > 255 ? 255 : tmp);
				k++;
			}
		}
	}

	void *tmp = mask->data;
	mask->data = newdata;
	free(tmp);

	return 0;
}

// Helper function to rotate mask 180 degrees
static int rotate_mask_pi(mask_t *mask, int rx, int ry) {
	if (!mask || !mask->data) {
		return 0;
	}

	size_t elem_size;
	switch (mask->bitpix) {
		case 8:  elem_size = sizeof(uint8_t);  break;
		case 16: elem_size = sizeof(uint16_t); break;
		case 32: elem_size = sizeof(float);    break;
		default:
			return -1;
	}

	size_t line_size = rx * elem_size;
	void *line1 = malloc(line_size);
	void *line2 = malloc(line_size);
	if (!line1 || !line2) {
		if (line1) free(line1);
		if (line2) free(line2);
		return -1;
	}

	uint8_t *data = (uint8_t *)mask->data;

	for (int line = 0; line < ry / 2; line++) {
		uint8_t *src = data + line * rx * elem_size;
		uint8_t *dst = data + (ry - line - 1) * rx * elem_size;

		memcpy(line1, src, line_size);
		// Reverse line1
		for (int i = 0; i < rx / 2; i++) {
			memcpy(line2, line1 + i * elem_size, elem_size);
			memcpy(line1 + i * elem_size, line1 + (rx - i - 1) * elem_size, elem_size);
			memcpy(line1 + (rx - i - 1) * elem_size, line2, elem_size);
		}

		memcpy(line2, dst, line_size);
		// Reverse line2
		for (int i = 0; i < rx / 2; i++) {
			uint8_t temp[32]; // Large enough for any elem_size we support
			memcpy(temp, line2 + i * elem_size, elem_size);
			memcpy(line2 + i * elem_size, line2 + (rx - i - 1) * elem_size, elem_size);
			memcpy(line2 + (rx - i - 1) * elem_size, temp, elem_size);
		}

		memcpy(src, line2, line_size);
		memcpy(dst, line1, line_size);
	}

	if (ry & 1) {
		// Reverse middle line
		uint8_t *src = data + (ry / 2) * rx * elem_size;
		for (int i = 0; i < rx / 2; i++) {
			memcpy(line1, src + i * elem_size, elem_size);
			memcpy(src + i * elem_size, src + (rx - i - 1) * elem_size, elem_size);
			memcpy(src + (rx - i - 1) * elem_size, line1, elem_size);
		}
	}

	free(line1);
	free(line2);
	return 0;
}

// Helper function to mirror mask horizontally
int mirrorx_mask(mask_t *mask, int rx, int ry) {
	if (!mask || !mask->data) {
		return 0;
	}

	size_t elem_size;
	switch (mask->bitpix) {
		case 8:  elem_size = sizeof(uint8_t);  break;
		case 16: elem_size = sizeof(uint16_t); break;
		case 32: elem_size = sizeof(float);    break;
		default:
			return -1;
	}

	size_t line_size = rx * elem_size;
	void *swapline = malloc(line_size);
	if (!swapline) {
		return -1;
	}

	uint8_t *data = (uint8_t *)mask->data;

	for (int line = 0; line < ry / 2; line++) {
		uint8_t *src = data + line * rx * elem_size;
		uint8_t *dst = data + (ry - line - 1) * rx * elem_size;

		memcpy(swapline, src, line_size);
		memcpy(src, dst, line_size);
		memcpy(dst, swapline, line_size);
	}

	free(swapline);
	return 0;
}

// Helper function to transform mask with homography, given as cvTransformImage wants it
static int transform_mask(mask_t *mask, int old_rx, int old_ry, int new_rx, int new_ry,
                         Homography Hocv, opencv_interpolation interpolation) {
	if (!mask || !mask->data) {
		return 0;
	}

	int old_nbdata = old_rx * old_ry;
	int new_nbdata = new_rx * new_ry;

	// Convert mask data to USHORT for processing if it's 8-bit
	WORD *input_ushort = NULL;
	float *input_float = NULL;
	gboolean needs_conversion = FALSE;

	if (mask->bitpix == 32) {
		// Float mask - copy to float array
		input_float = malloc(old_nbdata * sizeof(float));
		if (!input_float) return -1;
		memcpy(input_float, mask->data, old_nbdata * sizeof(float));
	} else {
		// 8-bit or 16-bit mask - convert to USHORT
		input_ushort = malloc(old_nbdata * sizeof(WORD));
		if (!input_ushort) return -1;

		if (mask->bitpix == 8) {
			needs_conversion = TRUE;
			uint8_t *src = (uint8_t *)mask->data;
			for (int i = 0; i < old_nbdata; i++) {
				input_ushort[i] = (WORD)src[i];
			}
		} else {
			memcpy(input_ushort, mask->data, old_nbdata * sizeof(WORD));
		}
	}

	// Create temporary fits structure
	fits temp_in = { 0 };
	temp_in.rx = old_rx;
	temp_in.ry = old_ry;
	temp_in.naxes[0] = old_rx;
	temp_in.naxes[1] = old_ry;
	temp_in.naxes[2] = 1;

	if (mask->bitpix == 32) {
		temp_in.type = DATA_FLOAT;
		temp_in.fdata = input_float;
		temp_in.fpdata[0] = temp_in.fdata;
		temp_in.fpdata[1] = temp_in.fdata;
		temp_in.fpdata[2] = temp_in.fdata;
	} else {
		temp_in.type = DATA_USHORT;
		temp_in.data = input_ushort;
		temp_in.pdata[0] = temp_in.data;
		temp_in.pdata[1] = temp_in.data;
		temp_in.pdata[2] = temp_in.data;
	}

	// cvTransformImage will free the old data and allocate new data
	if (cvTransformImage(&temp_in, new_rx, new_ry, Hocv, 1.f, interpolation, FALSE, NULL)) {
		if (input_ushort) free(input_ushort);
		if (input_float) free(input_float);
		return -1;
	}

	// cvTransformImage has replaced the data pointer with transformed data
	// Now convert back to original format if needed
	free(mask->data);
	mask->data = NULL;	// the caller frees the mask on error

	if (mask->bitpix == 32) {
		mask->data = temp_in.fdata;
	} else if (mask->bitpix == 8 && needs_conversion) {
		// Convert USHORT back to uint8_t
		uint8_t *new_data = malloc(new_nbdata * sizeof(uint8_t));
		if (!new_data) {
			free(temp_in.data);
			return -1;
		}
		for (int i = 0; i < new_nbdata; i++) {
			new_data[i] = (uint8_t)(temp_in.data[i] > 255 ? 255 : temp_in.data[i]);
		}
		free(temp_in.data);
		mask->data = new_data;
	} else {
		// bitpix == 16
		mask->data = temp_in.data;
	}

	return 0;
}


static int crop_mask(mask_t *mask, rectangle *bounds, int rx, int ry) {
	if (!mask || !mask->data || !bounds) {
		return 0; // No mask to crop, not an error
	}

	// Determine element size based on bitpix
	size_t elem_size;
	switch (mask->bitpix) {
		case 8:  elem_size = sizeof(uint8_t);  break;
		case 16: elem_size = sizeof(uint16_t); break;
		case 32: elem_size = sizeof(float);    break;
		default:
			return -1; // Invalid bitpix value
	}

	// Clamp bounds to image dimensions
	rectangle bounds_cpy = { 0 };
	bounds_cpy.x = bounds->x;
	bounds_cpy.y = bounds->y;
	bounds_cpy.w = (bounds->x + bounds->w > rx) ? rx - bounds->x : bounds->w;
	bounds_cpy.h = (bounds->y + bounds->h > ry) ? ry - bounds->y : bounds->h;

	// Validate resulting crop region
	if (bounds_cpy.w <= 0 || bounds_cpy.h <= 0 ||
	    bounds_cpy.x < 0 || bounds_cpy.y < 0 ||
	    bounds_cpy.x >= rx || bounds_cpy.y >= ry) {
		return -1;
	}

	int newnbdata = bounds_cpy.w * bounds_cpy.h;

	// Allocate new buffer for cropped mask
	void *newdata = malloc((size_t)newnbdata * elem_size);
	if (!newdata) {
		return -1;
	}

	// Source pointer: bottom-left origin (FITS coordinate system)
	uint8_t *from = (uint8_t *)mask->data +
	                (ry - bounds_cpy.y - bounds_cpy.h) * rx * elem_size +
	                bounds_cpy.x * elem_size;

	// Destination pointer
	uint8_t *to = (uint8_t *)newdata;

	size_t row_bytes = bounds_cpy.w * elem_size;
	size_t stride_bytes = rx * elem_size;

	// Copy row by row
	for (int i = 0; i < bounds_cpy.h; ++i) {
		memcpy(to, from, row_bytes);
		to += row_bytes;
		from += stride_bytes;
	}

	// Replace old mask data
	void *tmp = mask->data;
	mask->data = newdata;
	free(tmp);

	return 0;
}

/* Layer masks.  A FLIS layer's mask has to go through the same geometry as the
 * layer's pixels: the compositor indexes it with the layer's dimensions.  The
 * functions below take a pointer to the mask to transform, which the caller
 * owns (see generic_img_args.layer_lmask) and which may be NULL. */

static gboolean lmask_present(layermask_t **lmask) {
	return lmask && *lmask && (*lmask)->data;
}

/* Store the outcome of transforming *@lmask through its mask_t view @m.  On
 * failure the mask is dropped: at the wrong size it would be useless. */
static void lmask_finish(layermask_t **lmask, const mask_t *m, int failed, int w, int h) {
	if (failed) {
		siril_log_error(_("Error transforming the layer mask, it is removed\n"));
		(*lmask)->data = m->data;
		layermask_free_deferred(*lmask);
		*lmask = NULL;
		return;
	}
	(*lmask)->data = m->data;
	(*lmask)->w = w;
	(*lmask)->h = h;
}

#define LMASK_AS_MASK(lm) { .bitpix = (*(lm))->bitpix, .data = (*(lm))->data }

/* Image geometry functions */

/* this method rotates the image 180 degrees, useful after german mount flip.
 * fit->rx, fit->ry, fit->naxes[2] and fit->pdata[*] are required to be assigned correctly */
static void fits_rotate_pi_ushort(fits *fit) {
	int i, line, axis;
	WORD *line1 = NULL, *line2 = NULL, *src, *dst, swap;

	size_t line_size = fit->rx * sizeof(WORD);
	line1 = malloc(line_size);
	line2 = malloc(line_size);
	if (!line1 || !line2) {
		PRINT_ALLOC_ERR;
		if (line1) free(line1);
		if (line2) free(line2);
		return;
	}

	for (axis = 0; axis < fit->naxes[2]; axis++) {
		for (line = 0; line < fit->ry / 2; line++) {
			src = fit->pdata[axis] + line * fit->rx;
			dst = fit->pdata[axis] + (fit->ry - line - 1) * fit->rx;

			memcpy(line1, src, line_size);
			for (i = 0; i < fit->rx / 2; i++) {
				swap = line1[i];
				line1[i] = line1[fit->rx - i - 1];
				line1[fit->rx - i - 1] = swap;
			}
			memcpy(line2, dst, line_size);
			for (i = 0; i < fit->rx / 2; i++) {
				swap = line2[i];
				line2[i] = line2[fit->rx - i - 1];
				line2[fit->rx - i - 1] = swap;
			}
			memcpy(src, line2, line_size);
			memcpy(dst, line1, line_size);
		}
		if (fit->ry & 1) {
			/* swap the middle line */
			src = fit->pdata[axis] + line * fit->rx;
			for (i = 0; i < fit->rx / 2; i++) {
				swap = src[i];
				src[i] = src[fit->rx - i - 1];
				src[fit->rx - i - 1] = swap;
			}
		}
	}
	free(line1);
	free(line2);
}

static void fits_rotate_pi_float(fits *fit) {
	int i, line, axis;
	float *line1 = NULL, *line2 = NULL, *src, *dst, swap;

	size_t line_size = fit->rx * sizeof(float);
	line1 = malloc(line_size);
	line2 = malloc(line_size);
	if (!line1 || !line2) {
		PRINT_ALLOC_ERR;
		if (line1) free(line1);
		if (line2) free(line2);
		return;
	}

	for (axis = 0; axis < fit->naxes[2]; axis++) {
		for (line = 0; line < fit->ry / 2; line++) {
			src = fit->fpdata[axis] + line * fit->rx;
			dst = fit->fpdata[axis] + (fit->ry - line - 1) * fit->rx;

			memcpy(line1, src, line_size);
			for (i = 0; i < fit->rx / 2; i++) {
				swap = line1[i];
				line1[i] = line1[fit->rx - i - 1];
				line1[fit->rx - i - 1] = swap;
			}
			memcpy(line2, dst, line_size);
			for (i = 0; i < fit->rx / 2; i++) {
				swap = line2[i];
				line2[i] = line2[fit->rx - i - 1];
				line2[fit->rx - i - 1] = swap;
			}
			memcpy(src, line2, line_size);
			memcpy(dst, line1, line_size);
		}
		if (fit->ry & 1) {
			/* swap the middle line */
			src = fit->fpdata[axis] + line * fit->rx;
			for (i = 0; i < fit->rx / 2; i++) {
				swap = src[i];
				src[i] = src[fit->rx - i - 1];
				src[fit->rx - i - 1] = swap;
			}
		}
	}
	free(line1);
	free(line2);
}

static void fits_rotate_pi(fits *fit) {
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	if (fit->type == DATA_USHORT) {
		fits_rotate_pi_ushort(fit);
	} else if (fit->type == DATA_FLOAT) {
		fits_rotate_pi_float(fit);
	}
}

static void fit_update_buffer(fits *fit, void *newbuf, int width, int height, int bin_factor, gboolean keep_pixel_size) {
	size_t nbdata = width * height;

	full_stats_invalidation_from_fit(fit);

	if (fit->type == DATA_USHORT) {
		if (fit->data)
			free(fit->data);
		fit->data = (WORD *)newbuf;
		fit->pdata[RLAYER] = fit->data;
		fit->pdata[GLAYER] = fit->naxes[2] == 3 ? fit->data + nbdata : fit->data;
		fit->pdata[BLAYER] = fit->naxes[2] == 3 ? fit->data + nbdata * 2 : fit->data;
	}
	else if (fit->type == DATA_FLOAT) {
		if (fit->fdata)
			free(fit->fdata);
		fit->fdata = (float *)newbuf;
		fit->fpdata[RLAYER] = fit->fdata;
		fit->fpdata[GLAYER] = fit->naxes[2] == 3 ? fit->fdata + nbdata : fit->fdata;
		fit->fpdata[BLAYER] = fit->naxes[2] == 3 ? fit->fdata + nbdata * 2 : fit->fdata;
	}
	/* update size */
	fit->naxes[0] = width;
	fit->naxes[1] = height;
	fit->rx = width;
	fit->ry = height;

	if (fit->keywords.binning_x == 0 || fit->keywords.binning_x == 1) {
		fit->keywords.binning_x = bin_factor;
		fit->keywords.binning_y = bin_factor;
	} else {
		fit->keywords.binning_x *= bin_factor;
		fit->keywords.binning_y *= bin_factor;
	}
	if (!keep_pixel_size && fit->keywords.pixel_size_x > 0.) {	/* else not known */
		fit->keywords.pixel_size_x *= bin_factor;
		fit->keywords.pixel_size_y *= bin_factor;
	}
}

static int fits_binning_float(fits *fit, int bin_factor, gboolean mean, gboolean keep_pixel_size) {
	int width = fit->rx;
	int height = fit->ry;
	int new_width = width / bin_factor;
	int new_height = height / bin_factor;

	size_t npixels = new_width * new_height;

	float *newbuf = malloc(npixels * fit->naxes[2] * sizeof(float));
	if (!newbuf) {
		PRINT_ALLOC_ERR;
		return 1;
	}

	for (int channel = 0; channel < fit->naxes[2]; channel++) {
		const float *buf = fit->fdata + (width * height) * channel;

		for (int row = 0, nrow = 0; row < height - bin_factor + 1; row += bin_factor, nrow++) {
			for (int col = 0, ncol = 0; col < width - bin_factor + 1; col += bin_factor, ncol++) {
				long k = channel * npixels + (long)nrow * new_width + ncol;
				float sum = 0.f;
				for (int i = 0; i < bin_factor; i++) {
					for (int j = 0; j < bin_factor; j++) {
						sum += buf[col + i + (row + j) * width];
					}
				}
				newbuf[k] = mean ? sum / (bin_factor * bin_factor) : sum;
			}
		}
	}
	fit_update_buffer(fit, newbuf, new_width, new_height, bin_factor, keep_pixel_size);
	return 0;
}

static int fits_binning_ushort(fits *fit, int bin_factor, gboolean mean, gboolean keep_pixel_size) {
	int width = fit->rx;
	int height = fit->ry;
	int new_width = width / bin_factor;
	int new_height = height / bin_factor;

	size_t npixels = new_width * new_height;

	WORD *newbuf = malloc(npixels * fit->naxes[2] * sizeof(WORD));
	if (!newbuf) {
		PRINT_ALLOC_ERR;
		return 1;
	}

	for (int channel = 0; channel < fit->naxes[2]; channel++) {
		const WORD *buf = fit->data + (width * height) * channel;

		for (int row = 0, nrow = 0; row < height - bin_factor + 1; row += bin_factor, nrow++) {
			for (int col = 0, ncol = 0; col < width - bin_factor + 1; col += bin_factor, ncol++) {
				long k = channel * npixels + (long)nrow * new_width + ncol;
				int sum = 0;
				for (int i = 0; i < bin_factor; i++) {
					for (int j = 0; j < bin_factor; j++) {
						sum += buf[col + i + (row + j) * width];
					}
				}
				if (mean) sum /= bin_factor * bin_factor;
				newbuf[k] = truncate_to_WORD(sum);
			}
		}
	}
	fit_update_buffer(fit, newbuf, new_width, new_height, bin_factor, keep_pixel_size);
	return 0;
}

static int fits_binning_lmask(fits *fit, int factor, gboolean mean, gboolean keep_pixel_size, layermask_t **lmask) {
	if (factor < 1 || factor > fit->rx || factor > fit->ry) {
		siril_log_error(_("The binning factor must be between 1 and the size of the image\n"));
		return 1;
	}
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = fit->mask_active;
	set_mask_active(fit, FALSE);

	int old_rx = fit->rx;
	int old_ry = fit->ry;
	int retval = 1;

	if (fit->type == DATA_USHORT) {
		retval = fits_binning_ushort(fit, factor, mean, keep_pixel_size);
	} else if (fit->type == DATA_FLOAT) {
		retval = fits_binning_float(fit, factor, mean, keep_pixel_size);
	}
	if (retval) {
		set_mask_active(fit, tmp_mask_active);
		return retval;
	}

	apply_binning_to_gps_data(fit);

	if (fit->mask) {
		if (bin_mask(fit->mask, old_rx, old_ry, factor, mean)) {
			siril_log_error(_("Error binning mask\n"));
			free_mask(fit->mask);
			fit->mask = NULL;
			gui_iface.on_mask_state_changed();
			return -1;
		} else {
			set_mask_active(fit, tmp_mask_active);
		}
	}

	if (lmask_present(lmask)) {
		mask_t m = LMASK_AS_MASK(lmask);
		/* always the average: summing opacities would only saturate them */
		int failed = bin_mask(&m, old_rx, old_ry, factor, TRUE);
		lmask_finish(lmask, &m, failed, fit->rx, fit->ry);
	}

	if (has_wcs(fit)) {
		Homography H = { 0 };
		cvGetEye(&H);
		H.h00 = 1. / factor;
		H.h11 = 1. / factor;
		// the last rows are not used if the height is not a multiple of the factor
		cvApplyFlips(&H, factor * (int)fit->ry, fit->ry);
		reframe_astrometry_data(fit, &H);
		update_fits_header(fit);
	}

	return 0;
}

int fits_binning(fits *fit, int factor, gboolean mean) {
	return fits_binning_lmask(fit, factor, mean, com.pref.binning_update, NULL);
}

const char* interp_to_str(int interpolation) {
	const char *str_inter;
	switch (interpolation) {
		case -1:
		case OPENCV_NONE:
			str_inter = _("No");
			break;
		case OPENCV_NEAREST:
			str_inter = _("Nearest-Neighbor");
			break;
		default:
		case OPENCV_LINEAR:
			str_inter = _("Bilinear");
			break;
		case OPENCV_AREA:
			str_inter = _("Pixel Area Relation");
			break;
		case OPENCV_CUBIC:
			str_inter = _("Bicubic");
			break;
		case OPENCV_LANCZOS4:
			str_inter = _("Lanczos4");
			break;
	}
	return str_inter;
}

/* These functions do not more than resize_gaussian and rotate_image
 * except for console outputs.
 * Indeed, siril_log_message seems not working in a cpp file */
static int resize_gaussian_lmask(fits *image, int toX, int toY, opencv_interpolation interpolation,
		gboolean clamp, gboolean update_wcs, layermask_t **lmask) {
	int retvalue;
	float factor_X = (float)image->rx / (float)toX;
	float factor_Y = (float)image->ry / (float)toY;
	gboolean tmp_mask_active = FALSE;
	if (image->mask) {
		tmp_mask_active = image->mask_active;
		set_mask_active(image, FALSE);
	}

	int old_rx = image->rx;
	int old_ry = image->ry;

	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	retvalue = cvResizeGaussian(image, toX, toY, interpolation, clamp);

	if (retvalue == 0 && image->mask) {
		if (resize_mask(image->mask, old_rx, old_ry, toX, toY, interpolation)) {
			siril_log_error(_("Error resizing mask\n"));
			free_mask(image->mask);
			image->mask = NULL;
			gui_iface.on_mask_state_changed();
		} else {
			set_mask_active(image, tmp_mask_active);
		}
	}

	if (retvalue == 0 && lmask_present(lmask)) {
		mask_t m = LMASK_AS_MASK(lmask);
		int failed = resize_mask(&m, old_rx, old_ry, toX, toY, interpolation);
		lmask_finish(lmask, &m, failed, toX, toY);
	}

	if (image->keywords.pixel_size_x > 0) image->keywords.pixel_size_x *= factor_X;
	if (image->keywords.pixel_size_y > 0) image->keywords.pixel_size_y *= factor_Y;

	if (has_wcs(image)) {
		if (update_wcs) {
			Homography H = { 0 };
			cvGetEye(&H);
			H.h00 = 1. / factor_X;
			H.h11 = 1. / factor_Y;
			cvApplyFlips(&H, old_ry, toY);
			reframe_astrometry_data(image, &H);
			update_fits_header(image);
		} else {
			free_wcs(image);
			reset_wcsdata(image);
		}
	}

	return retvalue;
}

int verbose_resize_gaussian(fits *image, int toX, int toY, opencv_interpolation interpolation, gboolean clamp, gboolean update_wcs) {
	return resize_gaussian_lmask(image, toX, toY, interpolation, clamp, update_wcs, NULL);
}

// computes H matrix for rotation and crop
static void GetMatrixReframe(fits *image, rectangle area, double angle, int cropped, int *target_rx, int *target_ry, Homography *H) {
	*target_rx = area.w;
	*target_ry = area.h;
	double orig_x = (double)area.x;
	double orig_y = (double)area.y;
	if (!cropped) {
		point center = {orig_x + (double)*target_rx * 0.5, orig_y + (double)*target_ry * 0.5};
		cvGetBoundingRectSize(image, center, angle, target_rx, target_ry);
		orig_x = (double)((int)image->rx - *target_rx) * 0.5;
		orig_y = (double)((int)image->ry - *target_ry) * 0.5;
	}
	cvGetMatrixReframe(orig_x, orig_y, *target_rx, *target_ry, angle, H);
}

// wraps cvRotateImage to update WCS data as well
static int rotate_fast_lmask(fits *image, int angle, layermask_t **lmask) {
	if (angle % 90 != 0) return 1; // only for multiples of 90 \deg
	/* 0° (and any multiple of 360°) is a no-op.  cvRotateImage() does not
	 * handle angle==0 correctly (falls into the 270° branch), so bail out
	 * before calling it. */
	if (angle % 360 == 0) return 0;
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = FALSE;
	if (image->mask) {
		tmp_mask_active = image->mask_active;
		set_mask_active(image, FALSE);
	}

	int orig_ry = image->ry;
	int orig_rx = image->rx;
	int target_rx, target_ry;
	Homography H = { 0 };
	rectangle area = {0, 0, image->rx, image->ry};
	GetMatrixReframe(image, area, (double)angle, 0, &target_rx, &target_ry, &H);

	struct cfa_layout cfa;
	get_cfa_layout(image, &cfa);

	if (cvRotateImage(image, angle)) return 1;

	Homography Hocv = H;
	cvdisplay2ocv(&Hocv);

	/* same cases as in cvRotateImage */
	if (angle == 90 || angle == -270)
		transform_cfa_layout(image, &cfa, (int[]){ orig_rx - 1, 0, -1 }, (int[]){ 0, 1, 0 });
	else if (angle == 180 || angle == -180)
		transform_cfa_layout(image, &cfa, (int[]){ orig_rx - 1, -1, 0 }, (int[]){ orig_ry - 1, 0, -1 });
	else transform_cfa_layout(image, &cfa, (int[]){ 0, 0, 1 }, (int[]){ orig_ry - 1, -1, 0 });

	if (image->mask) {
		// OPENCV_NEAREST is fine because we are rotating by a multiple of 90 \deg
		if (transform_mask(image->mask, orig_rx, orig_ry, target_rx, target_ry, Hocv, OPENCV_NEAREST)) {
			siril_log_error(_("Error rotating mask\n"));
			free_mask(image->mask);
			image->mask = NULL;
			set_mask_active(image, FALSE);
			gui_iface.on_mask_state_changed();
		} else {
			set_mask_active(image, tmp_mask_active);
		}
	}

	if (lmask_present(lmask)) {
		mask_t m = LMASK_AS_MASK(lmask);
		int failed = transform_mask(&m, orig_rx, orig_ry, target_rx, target_ry, Hocv, OPENCV_NEAREST);
		lmask_finish(lmask, &m, failed, target_rx, target_ry);
	}

	if (has_wcs(image)) {
		cvApplyFlips(&H, orig_ry, target_ry);
		reframe_astrometry_data(image, &H);
		update_wcsdata_from_wcs(image);
		update_fits_header(image);
	}
	return 0;
}

int verbose_rotate_fast(fits *image, int angle) {
	return rotate_fast_lmask(image, angle, NULL);
}

void warp_masks(fits *image, layermask_t **lmask, int old_rx, int old_ry, Homography Hocv) {
	if (image->mask) {
		if (transform_mask(image->mask, old_rx, old_ry, image->rx, image->ry, Hocv, OPENCV_CUBIC)) {
			siril_log_error(_("Error transforming the mask, it is removed\n"));
			free_mask(image->mask);
			image->mask = NULL;
			gui_iface.on_mask_state_changed();
			set_mask_active(image, FALSE);
		}
	}
	if (lmask_present(lmask)) {
		mask_t m = LMASK_AS_MASK(lmask);
		int failed = transform_mask(&m, old_rx, old_ry, image->rx, image->ry, Hocv, OPENCV_CUBIC);
		lmask_finish(lmask, &m, failed, image->rx, image->ry);
	}
}

int rotate_image_with_lmask(fits *image, layermask_t **lmask, rectangle area, double angle,
		int interpolation, int cropped, gboolean clamp) {
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = FALSE;
	if (image->mask) {
		tmp_mask_active = image->mask_active;
		set_mask_active(image, FALSE);
	}

	int orig_ry = image->ry;
	int orig_rx = image->rx;
	int target_rx, target_ry;
	Homography H = { 0 }, Hocv = { 0 };
	GetMatrixReframe(image, area, angle, cropped, &target_rx, &target_ry, &H);

	Hocv = H;
	cvdisplay2ocv(&Hocv);
	if (cvTransformImage(image, target_rx, target_ry, Hocv, 1.f, interpolation, clamp, NULL)) return 1;

	warp_masks(image, lmask, orig_rx, orig_ry, Hocv);
	if (image->mask)
		set_mask_active(image, tmp_mask_active);

	if (has_wcs(image)) {
		cvApplyFlips(&H, orig_ry, target_ry);
		reframe_astrometry_data(image, &H);
		update_wcsdata_from_wcs(image);
		update_fits_header(image);
	}
	return 0;
}

int verbose_rotate_image(fits *image, rectangle area, double angle, int interpolation,
		int cropped, gboolean clamp) {
	return rotate_image_with_lmask(image, NULL, area, angle, interpolation, cropped, clamp);
}

static void mirrorx_no_card(fits *fit, gboolean verbose) {
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = fit->mask_active;
	set_mask_active(fit, FALSE);
	struct timeval t_start, t_end;

	// given how long flipping an image takes, I think we can remove all the verbose code, also because of the weird naming of horizontal and vertical mirrors
	if (verbose) {
		siril_log_info(_("Horizontal mirror: processing...\n"));
		gettimeofday(&t_start, NULL);
	}
	fits_flip_top_to_bottom(fit);
	if (verbose) {
		gettimeofday(&t_end, NULL);
		show_time(t_start, t_end);
	}

	if (fit->mask) {
		if (mirrorx_mask(fit->mask, fit->rx, fit->ry)) {
			siril_log_error(_("Error mirroring mask\n"));
			free_mask(fit->mask);
			fit->mask = NULL;
			gui_iface.on_mask_state_changed();
		} else {
			set_mask_active(fit, tmp_mask_active);
		}
	}

	if (!strcmp(fit->keywords.row_order, "BOTTOM-UP"))
		sprintf(fit->keywords.row_order, "TOP-DOWN");
	else	sprintf(fit->keywords.row_order, "BOTTOM-UP");
	fit->debayer_checked = FALSE; // the pattern now depends on the row order
	apply_flip_to_gps_data(fit);

	if (has_wcs(fit)) {
		Homography H = { 0 };
		cvGetEye(&H);
		H.h11 = -1.;
		H.h12 = (double)fit->ry;
		reframe_astrometry_data(fit, &H);
		update_wcsdata_from_wcs(fit);
		update_fits_header(fit);
	}
}

static void mirrory_no_card(fits *fit, gboolean verbose) {
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = fit->mask_active;
	set_mask_active(fit, FALSE);

	struct timeval t_start, t_end;

	if (verbose) {
		siril_log_info(_("Vertical mirror: processing...\n"));
		gettimeofday(&t_start, NULL);
	}

	struct cfa_layout cfa;
	get_cfa_layout(fit, &cfa);
	fits_flip_top_to_bottom(fit);
	fits_rotate_pi(fit);
	transform_cfa_layout(fit, &cfa, (int[]){ fit->rx - 1, -1, 0 }, (int[]){ 0, 0, 1 });

	if (fit->mask) {
		// For vertical mirror: flip top-to-bottom then rotate 180
		if (mirrorx_mask(fit->mask, fit->rx, fit->ry) ||
		    rotate_mask_pi(fit->mask, fit->rx, fit->ry)) {
			siril_log_error(_("Error mirroring mask\n"));
			free_mask(fit->mask);
			fit->mask = NULL;
			gui_iface.on_mask_state_changed();
		} else {
			set_mask_active(fit, tmp_mask_active);
		}
	}

	if (verbose) {
		gettimeofday(&t_end, NULL);
		show_time(t_start, t_end);
	}

	if (has_wcs(fit)) {
		Homography H = { 0 };
		cvGetEye(&H);
		H.h00 = -1.;
		H.h02 = (double)fit->rx;
		reframe_astrometry_data(fit, &H);
		update_wcsdata_from_wcs(fit);
		update_fits_header(fit);
	}
}

void mirrorx(fits *fit, gboolean verbose) {
	mirrorx_no_card(fit, verbose);
	fit->history = g_slist_append(fit->history, g_strdup("Top-down mirror"));
}

void mirrory(fits *fit, gboolean verbose) {
	mirrory_no_card(fit, verbose);
	fit->history = g_slist_append(fit->history, g_strdup("Left-right mirror"));
}

static int crop_ushort(fits *fit, rectangle *bounds) {
	if (!fit || !bounds) {
		return -1;
	}

	// Validate and clamp bounds to image dimensions
	rectangle bounds_cpy = { 0 };
	bounds_cpy.x = bounds->x;
	bounds_cpy.y = bounds->y;
	bounds_cpy.w = (bounds->x + bounds->w > fit->rx) ? fit->rx - bounds->x : bounds->w;
	bounds_cpy.h = (bounds->y + bounds->h > fit->ry) ? fit->ry - bounds->y : bounds->h;

	// Validate the resulting crop region
	if (bounds_cpy.w <= 0 || bounds_cpy.h <= 0 ||
	    bounds_cpy.x < 0 || bounds_cpy.y < 0 ||
	    bounds_cpy.x >= fit->rx || bounds_cpy.y >= fit->ry) {
		return -1;
	}

	int newnbdata = bounds_cpy.w * bounds_cpy.h;
	int nlayers = fit->naxes[2];

	// Allocate new buffer for cropped data
	WORD *newdata = malloc(newnbdata * nlayers * sizeof(WORD));
	if (!newdata) {
		return -1;
	}

	// Copy cropped data from each layer
	for (int layer = 0; layer < nlayers; ++layer) {
		// Source pointer: start at bottom-left of crop region (FITS coordinate system)
		WORD *from = fit->pdata[layer] +
		             (fit->ry - bounds_cpy.y - bounds_cpy.h) * fit->rx + bounds_cpy.x;

		// Destination pointer in new buffer
		WORD *to = newdata + layer * newnbdata;

		// Copy row by row
		for (int i = 0; i < bounds_cpy.h; ++i) {
			memcpy(to, from, bounds_cpy.w * sizeof(WORD));
			to += bounds_cpy.w;
			from += fit->rx;
		}
	}

	// Free old data and update pointers
	free(fit->data);
	fit->data = newdata;

	// Update layer pointers
	for (int layer = 0; layer < nlayers; ++layer) {
		fit->pdata[layer] = fit->data + layer * newnbdata;
	}

	// For single-layer images, set all pointers to the same data
	if (nlayers == 1) {
		fit->pdata[1] = fit->data;
		fit->pdata[2] = fit->data;
	}

	// Update dimensions
	fit->rx = fit->naxes[0] = bounds_cpy.w;
	fit->ry = fit->naxes[1] = bounds_cpy.h;

	return 0;
}

static int crop_float(fits *fit, rectangle *bounds) {
	if (!fit || !bounds) {
		return -1;
	}

	// Validate and clamp bounds to image dimensions
	rectangle bounds_cpy = { 0 };
	bounds_cpy.x = bounds->x;
	bounds_cpy.y = bounds->y;
	bounds_cpy.w = (bounds->x + bounds->w > fit->rx) ? fit->rx - bounds->x : bounds->w;
	bounds_cpy.h = (bounds->y + bounds->h > fit->ry) ? fit->ry - bounds->y : bounds->h;

	// Validate the resulting crop region
	if (bounds_cpy.w <= 0 || bounds_cpy.h <= 0 ||
	    bounds_cpy.x < 0 || bounds_cpy.y < 0 ||
	    bounds_cpy.x >= fit->rx || bounds_cpy.y >= fit->ry) {
		return -1;
	}

	int newnbdata = bounds_cpy.w * bounds_cpy.h;
	int nlayers = fit->naxes[2];

	// Allocate new buffer for cropped data
	float *newfdata = malloc(newnbdata * nlayers * sizeof(float));
	if (!newfdata) {
		return -1;
	}

	// Copy cropped data from each layer
	for (int layer = 0; layer < nlayers; ++layer) {
		// Source pointer: start at bottom-left of crop region (FITS coordinate system)
		float *from = fit->fpdata[layer] +
		              (fit->ry - bounds_cpy.y - bounds_cpy.h) * fit->rx + bounds_cpy.x;

		// Destination pointer in new buffer
		float *to = newfdata + layer * newnbdata;

		// Copy row by row
		for (int i = 0; i < bounds_cpy.h; ++i) {
			memcpy(to, from, bounds_cpy.w * sizeof(float));
			to += bounds_cpy.w;
			from += fit->rx;
		}
	}

	// Free old data and update pointers
	free(fit->fdata);
	fit->fdata = newfdata;

	// Update layer pointers
	for (int layer = 0; layer < nlayers; ++layer) {
		fit->fpdata[layer] = fit->fdata + layer * newnbdata;
	}

	// For single-layer images, set all pointers to the same data
	if (nlayers == 1) {
		fit->fpdata[1] = fit->fdata;
		fit->fpdata[2] = fit->fdata;
	}

	// Update dimensions
	fit->rx = fit->naxes[0] = bounds_cpy.w;
	fit->ry = fit->naxes[1] = bounds_cpy.h;

	return 0;
}

/* FALSE if @fit has no pattern */
static gboolean round_to_cfa_pattern(const fits *fit, rectangle *bounds) {
	int cfa = get_cfa_pattern_index_from_string(fit->keywords.bayer_pattern); // we don't need the validated value here because we just want to know if it's CFA, XTRANS or NONE
	switch (cfa) {
		case BAYER_FILTER_NONE:
			return FALSE;
		case BAYER_FILTER_RGGB: // Fallthrough intentional
		case BAYER_FILTER_BGGR:
		case BAYER_FILTER_GBRG:
		case BAYER_FILTER_GRBG:
			bounds->x &= ~1;
			bounds->y &= ~1;
			bounds->w &= ~1;
			bounds->h &= ~1;
			break;
		default: // X-trans
			bounds->x = round_down_to_multiple(bounds->x, 6);
			bounds->y = round_down_to_multiple(bounds->y, 6);
			bounds->w = round_down_to_multiple(bounds->w, 6);
			bounds->h = round_down_to_multiple(bounds->h, 6);
	}
	if (bounds->w < 2)
		bounds->w = 2;
	if (bounds->h < 2)
		bounds->h = 2;
	return TRUE;
}

int crop(fits *fit, rectangle *bounds) {
	gui_iface.on_geometry_changed(); // ROI is cleared on geometry-altering operations
	gboolean tmp_mask_active = fit->mask_active;
	set_mask_active(fit, FALSE);
	if (bounds->w <= 0 || bounds->h <= 0 || bounds->x < 0 || bounds->y < 0) return -1;
	if (bounds->x + bounds->w > fit->rx) return -1;
	if (bounds->y + bounds->h > fit->ry) return -1;
	if (get_cfa_pattern_index_from_string(fit->keywords.bayer_pattern) == BAYER_FILTER_NONE)
		apply_crop_to_gps_data(fit, bounds); // this is only for mono images
	else if (round_to_cfa_pattern(fit, bounds))
		siril_log_message(_("Rounding selection to match CFA pattern\n"));
	int orig_rx = fit->rx; // required to compute flips afterwards
	int orig_ry = fit->ry; // required to compute flips afterwards
	int target_rx, target_ry;
	Homography H = { 0 };
	const gboolean wcs = has_wcs(fit);
	if (wcs)
		GetMatrixReframe(fit, *bounds, 0., 1, &target_rx, &target_ry, &H);

	struct cfa_layout cfa_before;
	get_cfa_layout(fit, &cfa_before);

	if (fit->type == DATA_USHORT) {
		if (crop_ushort(fit, bounds)) return -1;
	} else if (fit->type == DATA_FLOAT) {
		if (crop_float(fit, bounds)) return -1;
	} else {
		return -1;
	}

	/* the selection is aligned with the pattern from the top of the image, but
	 * the pattern of top-down images starts from the bottom: it can change if
	 * the height of the image is not a multiple of the size of the pattern */
	transform_cfa_layout(fit, &cfa_before, (int[]){ bounds->x, 1, 0 },
			(int[]){ orig_ry - bounds->y - bounds->h, 0, 1 });

	if (fit->mask) {
		if (crop_mask(fit->mask, bounds, orig_rx, orig_ry)) {
			siril_log_error(_("Error cropping mask\n"));
			free_mask(fit->mask);
			fit->mask = NULL;
			gui_iface.on_mask_state_changed();
			return -1;
		} else {
			set_mask_active(fit, tmp_mask_active);
		}
	}

	invalidate_stats_from_fit(fit);
	if (wcs) {
		cvApplyFlips(&H, orig_ry, target_ry);
		reframe_astrometry_data(fit, &H);
		update_wcsdata_from_wcs(fit);
		update_fits_header(fit);
	}
	return 0;
}

gboolean geometry_step_transform(const char *op_id, const void *user, fits *size, Homography *H, gboolean *drops) {
	const int rx = size->rx, ry = size->ry;
	int new_rx = rx, new_ry = ry;
	*drops = FALSE;
	cvGetEye(H);
	if (!strcmp(op_id, op_desc_mirrorx.id)) {
		H->h11 = -1.;
		H->h12 = ry;
		return TRUE;
	} else if (!strcmp(op_id, op_desc_mirrory.id)) {
		H->h00 = -1.;
		H->h02 = rx;
		return TRUE;
	} else if (!strcmp(op_id, op_desc_binning.id)) {
		const int factor = ((const struct binning_args *)user)->factor;
		if (factor < 1 || factor > rx || factor > ry)
			return FALSE;
		new_rx = rx / factor;
		new_ry = ry / factor;
		H->h00 = H->h11 = 1. / factor;
		cvApplyFlips(H, factor * new_ry, new_ry);
	} else if (!strcmp(op_id, op_desc_resample.id)) {
		const struct resample_args *p = user;
		new_rx = p->toX;
		new_ry = p->toY;
		H->h00 = 1. / ((float)rx / (float)new_rx);
		H->h11 = 1. / ((float)ry / (float)new_ry);
		cvApplyFlips(H, ry, new_ry);
		*drops = !p->update_wcs;
	} else if (!strcmp(op_id, op_desc_crop.id)) {
		rectangle area = ((const struct crop_args *)user)->area;
		round_to_cfa_pattern(size, &area);
		GetMatrixReframe(size, area, 0., 1, &new_rx, &new_ry, H);
		cvApplyFlips(H, ry, new_ry);
	} else if (!strcmp(op_id, op_desc_rotation.id)) {
		const struct rotation_args *p = user;
		const rectangle all = { 0, 0, rx, ry }, area = p->whole ? all : p->area;
		const int angle = (int)p->angle;
		/* as in rotation_image_hook() */
		const gboolean fast = p->angle == angle && angle % 90 == 0 && !memcmp(&area, &all, sizeof(rectangle));
		if (fast && angle % 360 == 0)
			return TRUE;
		GetMatrixReframe(size, area, p->angle, fast ? 0 : p->cropped, &new_rx, &new_ry, H);
		cvApplyFlips(H, ry, new_ry);
		if (fast) {
			new_rx = angle % 180 ? ry : rx;
			new_ry = angle % 180 ? rx : ry;
		}
	} else {
		return FALSE;
	}
	size->rx = new_rx;
	size->ry = new_ry;
	return new_rx > 0 && new_ry > 0;
}

gint64 crop_compute_size_hook(struct generic_seq_args *args, int nb_frames) {
	struct crop_sequence_data *c_args = (struct crop_sequence_data*) args->user;
	double ratio = (double)(c_args->area.h * c_args->area.w) / (double)(args->seq->rx * args->seq->ry);
	double fullseqsize = seq_compute_size(args->seq, nb_frames, args->output_type);
	return (gint64)(fullseqsize * ratio);
}

int crop_image_hook(struct generic_seq_args *args, int o, int i, fits *fit,
		rectangle *_, int threads) {
	struct crop_sequence_data *c_args = (struct crop_sequence_data*) args->user;

	int ret = crop(fit, &(c_args->area));
	if (args->seq->type == SEQ_INTERNAL) {
		// For SEQ_INTERNAL we update the sequence in place, we must update the metadata too
		args->seq->imgparam[o].rx = c_args->area.w;
		args->seq->imgparam[o].ry = c_args->area.h;
	}
	if (!ret) {
		char log[90];
		sprintf(log, _("Crop (x=%d, y=%d, w=%d, h=%d)"),
				c_args->area.x, c_args->area.y, c_args->area.w, c_args->area.h);
		fit->history = g_slist_append(fit->history, g_strdup(log));
	}
	return ret;
}

int crop_finalize_hook(struct generic_seq_args *args) {
	struct crop_sequence_data *data = (struct crop_sequence_data *) args->user;
	int retval = seq_finalize_hook(args);
	free(data);
	return retval;
}

int eqcrop_area(double ra1, double dec1, double ra2, double dec2, int margin_px, double margin_asec, int minsize, fits *fit, rectangle *out) {
        int x1, y1, x2, y2, retval;
        double dx1, dy1, dx2, dy2;
        siril_log_debug("Requesting crop around (%.6f, %.6f) and (%.6f, %.6f), margin %.1f\" or %d pix, minsize %d\n", ra1, dec1, ra2, dec2, margin_asec, margin_px, minsize);
        if (margin_asec != DBL_MAX) {
                margin_px = round_to_int(margin_asec / (get_wcs_image_resolution(fit) * 3600.0));
                siril_log_debug("margin in pixels: %d\n", margin_px);
        }
        retval = wcs2pix(fit, ra1, dec1, &dx1, &dy1);
        retval += wcs2pix(fit, ra2, dec2, &dx2, &dy2);
        if (retval) {
                siril_log_message(_("The specified coordinates are not in the image\n"));
                return 1;
        }
        fits_to_display(dx1, dy1, &dx1, &dy1, fit->ry);
        fits_to_display(dx2, dy2, &dx2, &dy2, fit->ry);
        rectangle area;
        if (dx1 > dx2) {
                x1 = (int)ceil(dx1);
                x2 = (int)floor(dx2);
                if (margin_px != INT_MAX) {
                        x1 += margin_px;
                        x2 -= margin_px;
                }
                area.x = x2;
                area.w = x1 - x2 + 1;
        } else {
                x2 = (int)ceil(dx2);
                x1 = (int)floor(dx1);
                if (margin_px != INT_MAX) {
                        x1 -= margin_px;
                        x2 += margin_px;
                }
                area.x = x1;
                area.w = x2 - x1 + 1;
        }
        if (dy1 > dy2) {
                y1 = (int)ceil(dy1);
                y2 = (int)floor(dy2);
                if (margin_px != INT_MAX) {
                        y1 += margin_px;
                        y2 -= margin_px;
                }
                area.y = y2;
                area.h = y1 - y2 + 1;
        } else {
                y2 = (int)ceil(dy2);
                y1 = (int)floor(dy1);
                if (margin_px != INT_MAX) {
                        y1 -= margin_px;
                        y2 += margin_px;
                }
                area.y = y1;
                area.h = y2 - y1 + 1;
        }
        siril_log_debug("Before checking size: (%d, %d) to (%d, %d)\n", x1, y1, x2, y2);

        // grow area from the centre if it's too small
        if (area.w < minsize) {
                area.x = area.x + area.w / 2 - minsize / 2;
                area.w = minsize;
        }
        if (area.h < minsize) {
                area.y = area.y + area.h / 2 - minsize / 2;
                area.h = minsize;
        }
        enforce_area_in_fits(fit, &area);

        siril_log_message(_("Cropping image to pixel coordinates (%d, %d), size %d x %d\n"),
                        area.x, area.y, area.w, area.h);
        *out = area;
        return 0;
}

int scale_compute_mem_limits_hook(struct generic_seq_args *args, gboolean for_writer) {
	unsigned int MB_per_orig_image, MB_per_scaled_image, MB_avail;
	int limit = compute_nb_images_fit_memory(args->seq, args->upscale_ratio, args->force_float,
			&MB_per_orig_image, &MB_per_scaled_image, &MB_avail);
	int is_float = get_data_type(args->seq->bitpix) == DATA_FLOAT;

	/* The transformation memory consumption is:
		* the original image
		* the transformed image, including upscale if required (4x)
		*/
	unsigned int required = MB_per_orig_image + MB_per_scaled_image;
	// If interpolation clamping is set, 2x additional Mats of the same format
	// as the original image are required
	struct scale_sequence_data *s_args = args->user;
	if (s_args->clamp && (s_args->interpolation == OPENCV_CUBIC ||
			s_args->interpolation == OPENCV_LANCZOS4)) {
		float factor = (is_float) ? 0.25 : 0.5;
		required += (1 + factor) * MB_per_scaled_image;
	}

	if (limit > 0) {

		int thread_limit = MB_avail / required;
		if (thread_limit > com.max_thread)
			thread_limit = com.max_thread;

		if (for_writer) {
			/* we allow the already allocated thread_limit images,
			 * plus how many images can be stored in what remains
			 * unused by the main processing */
			limit = thread_limit + (MB_avail - required * thread_limit) / MB_per_scaled_image;
		} else limit = thread_limit;
	}

	if (limit == 0) {
		gchar *mem_per_thread = g_format_size_full(required * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);
		gchar *mem_available = g_format_size_full(MB_avail * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);

		siril_log_error(_("%s: not enough memory to do this operation (%s required per thread, %s considered available)\n"), args->description, mem_per_thread, mem_available);

		g_free(mem_per_thread);
		g_free(mem_available);
	} else {
#ifdef _OPENMP
		if (for_writer) {
			int max_queue_size = com.max_thread * 3;
			if (limit > max_queue_size)
				limit = max_queue_size;
		}
		siril_log_debug("Memory required per thread: %u MB, per image: %u MB, limiting to %d %s\n",
				required, MB_per_scaled_image, limit, for_writer ? "images" : "threads");
#else
		if (!for_writer)
			limit = 1;
		else if (limit > 3)
			limit = 3;
#endif
	}
	return limit;
}

gint64 scale_compute_size_hook(struct generic_seq_args *args, int nb_frames) {
	struct scale_sequence_data *s_args = (struct scale_sequence_data*) args->user;
	double ratio = s_args->scale * s_args->scale;
	double fullseqsize = seq_compute_size(args->seq, nb_frames, args->output_type);
	return (gint64)(fullseqsize * ratio);
}

int scale_image_hook(struct generic_seq_args *args, int o, int i, fits *fit,
		rectangle *_, int threads) {
	struct scale_sequence_data *s_args = (struct scale_sequence_data*) args->user;
	int toX = fit->rx * s_args->scale;
	int toY = fit->ry * s_args->scale;
	s_args->retvalue = verbose_resize_gaussian(fit, toX, toY, s_args->interpolation, s_args->clamp, TRUE);
	return s_args->retvalue;
}

int scale_finalize_hook(struct generic_seq_args *args) {
	struct scale_sequence_data *data = (struct scale_sequence_data *) args->user;
	int retval = seq_finalize_hook(args);
	free(data);
	return retval;
}

/* TODO: should we use the partial image? */
gpointer crop_sequence(struct crop_sequence_data *crop_sequence_data) {
	struct generic_seq_args *args = create_default_seqargs(crop_sequence_data->seq);
	args->already_in_a_thread = args->seq->type == SEQ_INTERNAL;
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = crop_sequence_data->seq->selnum;
	args->compute_size_hook = crop_compute_size_hook;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = crop_finalize_hook;
	args->image_hook = crop_image_hook;
	args->stop_on_error = FALSE;
	args->description = _("Crop Sequence");
	args->has_output = TRUE;
	args->output_type = get_data_type(args->seq->bitpix);
	args->new_seq_prefix = strdup(crop_sequence_data->prefix);
	args->load_new_sequence = TRUE;
	args->user = crop_sequence_data;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(crop_sequence_data->prefix);
		free(crop_sequence_data);
		free_generic_seq_args(args, TRUE);
		return GINT_TO_POINTER(1);
	}

	return GINT_TO_POINTER(0);
}

gpointer scale_sequence(struct scale_sequence_data *scale_sequence_data) {
	struct generic_seq_args *args = create_default_seqargs(scale_sequence_data->seq);
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = scale_sequence_data->seq->selnum;
	args->compute_mem_limits_hook = scale_compute_mem_limits_hook;
	args->compute_size_hook = scale_compute_size_hook;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = scale_finalize_hook;
	args->image_hook = scale_image_hook;
	args->stop_on_error = FALSE;
	args->description = _("Scale Sequence");
	args->has_output = TRUE;
	args->output_type = get_data_type(args->seq->bitpix);
	args->new_seq_prefix = strdup(scale_sequence_data->prefix);
	args->load_new_sequence = TRUE;
	args->user = scale_sequence_data;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(scale_sequence_data->prefix);
		free(scale_sequence_data);
		free_generic_seq_args(args, TRUE);
		return GINT_TO_POINTER(1);
	}

	return GINT_TO_POINTER(0);
}

/*****************************************************************************
 *      G E O M E T R Y   A R G S   A L L O C A T O R S   A N D   D E S T R U C T O R S
 ****************************************************************************/

struct binning_args *new_binning_args() {
	struct binning_args *args = calloc(1, sizeof(struct binning_args));
	if (args) {
		args->destroy_fn = free_binning_args;
		args->keep_pixel_size = com.pref.binning_update;
	}
	return args;
}

void free_binning_args(void *ptr) {
	if (!ptr) return;
	free(ptr);
}

struct crop_args *new_crop_args() {
	struct crop_args *args = calloc(1, sizeof(struct crop_args));
	if (args) {
		args->destroy_fn = free_crop_args;
	}
	return args;
}

void free_crop_args(void *ptr) {
	if (!ptr) return;
	free(ptr);
}

struct mirror_args *new_mirror_args() {
	struct mirror_args *args = calloc(1, sizeof(struct mirror_args));
	if (args) {
		args->destroy_fn = free_mirror_args;
	}
	return args;
}

void free_mirror_args(void *ptr) {
	if (!ptr) return;
	free(ptr);
}

struct resample_args *new_resample_args() {
	struct resample_args *args = calloc(1, sizeof(struct resample_args));
	if (args) {
		args->destroy_fn = free_resample_args;
	}
	return args;
}

void free_resample_args(void *ptr) {
	if (!ptr) return;
	free(ptr);
}

struct rotation_args *new_rotation_args() {
	struct rotation_args *args = calloc(1, sizeof(struct rotation_args));
	if (args) {
		args->destroy_fn = free_rotation_args;
	}
	return args;
}

void free_rotation_args(void *ptr) {
	if (!ptr) return;
	free(ptr);
}

/**********************************************************************
 *      G E O M E T R Y   L O G   H O O K S   F O R   W O R K E R
 **********************************************************************/

gchar *crop_log_hook(gpointer p, log_hook_detail detail) {
	struct crop_args *params = (struct crop_args*) p;
	gchar *msg = g_strdup_printf(_("Crop (x=%d, y=%d, w=%d, h=%d)"),
			params->area.x, params->area.y, params->area.w,
			params->area.h);
	return msg;
}

gchar *resample_log_hook(gpointer p, log_hook_detail detail) {
	struct resample_args *params = (struct resample_args *)p;

	gchar *msg = g_strdup_printf(_("Resampling to %d x %d pixels with %s interpolation"),
			params->toX, params->toY, interp_to_str(params->interpolation));
	return msg;
}

gchar *binning_log_hook(gpointer p, log_hook_detail detail) {
	struct binning_args *params = (struct binning_args *) p;
	gchar *msg = g_strdup_printf(_("Binning x%d (%s)"), params->factor, params->mean ? _("average") : _("sum"));
	return msg;
}

gchar *rotation_log_hook(gpointer p, log_hook_detail detail) {
	struct rotation_args *params = (struct rotation_args *) p;
	gchar *msg = NULL;
	if (detail == SUMMARY) {
		msg = g_strdup_printf(_("Rotation (%.1fdeg)"), params->angle);
	} else {
		msg = g_strdup_printf(_("Rotation (%.1fdeg, cropped=%s, clamped=%s, %s interpolation)"), params->angle,
				params->cropped ? _("TRUE") : _("FALSE"), params->clamp ? _("TRUE") : _("FALSE"),
				interp_to_str(params->interpolation));
	}
	return msg;
}

/*****************************************************************************
 *      G E O M E T R Y   I M A G E   H O O K S   F O R   W O R K E R
 ****************************************************************************/

/* Returns TRUE when the current op should propagate dimension/centre changes
 * to non-active FLIS layers — i.e. a FLIS is loaded AND the op is targeting
 * the active layer (gfit), not an ROI or out-of-band fit. */
static inline gboolean op_is_active_layer_in_flis(const struct generic_img_args *args) {
	return is_current_image_flis() && args->fit == gfit;
}

/* TRUE when we were handed a private layer offset to evolve (processing.h): by
 * the worker, which installs it with the pixels, or by the NDE replay.  Checked
 * BEFORE op_is_active_layer_in_flis: the live layer must not move while its
 * pixels are still the old ones, and in a replay it must not move at all. */
static inline gboolean op_has_carried_offset(const struct generic_img_args *args) {
	return args->layer_pos_x != NULL && args->layer_pos_y != NULL;
}

int binning_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct binning_args *params = (struct binning_args *)args->user;
	if (!params)
		return 1;

	int old_rx = (int)fit->rx, old_ry = (int)fit->ry;
	int retval = fits_binning_lmask(fit, params->factor, params->mean, params->keep_pixel_size, args->layer_lmask);
	if (!retval) {
		if (op_has_carried_offset(args))
			flis_layer_offset_recentre(args->layer_pos_x, args->layer_pos_y,
			                           old_rx, old_ry, (int)fit->rx, (int)fit->ry);
		else if (op_is_active_layer_in_flis(args))
			flis_update_layer_offset_after_resize(old_rx, old_ry,
			                                      (int)fit->rx, (int)fit->ry);
	}
	return retval;
}

int crop_image_hook_single(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct crop_args *params = (struct crop_args *)args->user;
	if (!params)
		return 1;
	const int old_rx = (int)fit->rx, old_ry = (int)fit->ry;
	if (params->gps && gps_extract_to_header(fit))
		return 1;
	int retval = crop(fit, &params->area);
	if (!retval) {
		if (lmask_present(args->layer_lmask)) {
			mask_t m = LMASK_AS_MASK(args->layer_lmask);
			int failed = crop_mask(&m, &params->area, old_rx, old_ry);
			lmask_finish(args->layer_lmask, &m, failed, (int)fit->rx, (int)fit->ry);
		}
		/* params->area is in layer fit coords; convert to canvas coords for
		 * the offset helper.  After crop(), which rounds the area to the CFA
		 * pattern. */
		if (op_has_carried_offset(args)) {
			flis_layer_offset_after_crop(args->layer_pos_x, args->layer_pos_y,
			                             *args->layer_pos_x + params->area.x,
			                             *args->layer_pos_y + params->area.y);
		} else if (op_is_active_layer_in_flis(args)) {
			flis_layer_t *active = flis_active_layer();
			if (active)
				flis_update_layer_offset_after_crop(active->position_x + params->area.x,
				                                    active->position_y + params->area.y);
		}
	}
	gui_iface.on_crop_complete();
	return retval;
}

void mirrorx_lmask(layermask_t **lmask, int rx, int ry) {
	if (!lmask_present(lmask))
		return;
	mask_t m = LMASK_AS_MASK(lmask);
	int failed = mirrorx_mask(&m, rx, ry);
	lmask_finish(lmask, &m, failed, rx, ry);
}

/* The worker writes the HISTORY card, or it is the label of the undo entry and
 * goes with it. */
int mirrorx_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	mirrorx_no_card(fit, FALSE);
	mirrorx_lmask(args->layer_lmask, fit->rx, fit->ry);
	if (op_is_active_layer_in_flis(args))
		flis_update_layer_offset_after_mirrorx();
	return 0;
}

int mirrory_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	mirrory_no_card(fit, FALSE);
	if (lmask_present(args->layer_lmask)) {
		mask_t m = LMASK_AS_MASK(args->layer_lmask);
		int failed = mirrorx_mask(&m, fit->rx, fit->ry) ||
				rotate_mask_pi(&m, fit->rx, fit->ry);
		lmask_finish(args->layer_lmask, &m, failed, fit->rx, fit->ry);
	}
	if (op_is_active_layer_in_flis(args))
		flis_update_layer_offset_after_mirrory();
	return 0;
}

int resample_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct resample_args *params = (struct resample_args *)args->user;
	if (!params)
		return 1;

	int old_rx = (int)fit->rx, old_ry = (int)fit->ry;
	int retval = resize_gaussian_lmask(fit, params->toX, params->toY,
	                                params->interpolation, params->clamp, params->update_wcs,
	                                args->layer_lmask);
	if (!retval) {
		if (op_has_carried_offset(args))
			flis_layer_offset_recentre(args->layer_pos_x, args->layer_pos_y,
			                           old_rx, old_ry, (int)fit->rx, (int)fit->ry);
		else if (op_is_active_layer_in_flis(args))
			flis_update_layer_offset_after_resize(old_rx, old_ry,
			                                      (int)fit->rx, (int)fit->ry);
	}
	gui_iface.update_menu_state();
	return retval;
}

int rotation_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct rotation_args *params = (struct rotation_args *)args->user;
	if (!params)
		return 1;

	int old_rx = (int)fit->rx, old_ry = (int)fit->ry;
	const rectangle all = { 0, 0, old_rx, old_ry };
	if (!args->nde_replay)
		params->whole = !memcmp(&params->area, &all, sizeof(rectangle));
	else if (params->whole)
		params->area = all;
	// Check for fast rotation (90 degree increments)
	int angle_int = (int)params->angle;
	int retval;
	if (params->angle == angle_int && angle_int % 90 == 0 &&
	    params->area.x == 0 && params->area.y == 0 &&
	    params->area.w == fit->rx && params->area.h == fit->ry) {
		retval = rotate_fast_lmask(fit, angle_int, args->layer_lmask);
	} else {
		retval = rotate_image_with_lmask(fit, args->layer_lmask, params->area,
	                             params->angle, params->interpolation,
	                             params->cropped, params->clamp);
	}

	if (!retval) {
		/* The centre of the area stays in place, not that of the layer. */
		const rectangle *a = &params->area;
		const int dx = a->x + (a->w - old_rx) / 2, dy = a->y + (a->h - old_ry) / 2;
		if (op_has_carried_offset(args)) {
			flis_layer_offset_recentre(args->layer_pos_x, args->layer_pos_y,
			                           old_rx, old_ry, (int)fit->rx, (int)fit->ry);
			*args->layer_pos_x += dx;
			*args->layer_pos_y += dy;
		} else if (op_is_active_layer_in_flis(args)) {
			flis_update_layer_offset_after_rotate(old_rx, old_ry,
			                                      (int)fit->rx, (int)fit->ry,
			                                      params->angle);
			flis_layer_t *active = flis_active_layer();
			if (active) {
				active->position_x += dx;
				active->position_y += dy;
			}
		}
	}

	// If a selection is set, expand it to cover the entire (rotated) image.
	// The GUI update (new_selection_zone) is deferred to the completion idle so
	// it runs after remap_all() has refreshed the Cairo buffers.
	// Use fit->rx/ry (the post-rotation dimensions of the hook's working
	// buffer) rather than gfit->rx/ry: under the planned worker swap refactor
	// gfit still holds the pre-rotation dimensions at this point.  Today
	// fit == gfit so the values are identical.
	// With layers it is on the canvas: the visible part of the rotated layer.
	rectangle rotated = { 0, 0, fit->rx, fit->ry };
	gboolean select_rotated = !is_current_image_flis();
	if (!select_rotated && !retval && !args->nde_replay) {
		const flis_layer_t *active = flis_active_layer();
		if (op_has_carried_offset(args))
			select_rotated = flis_visible_part(*args->layer_pos_x, *args->layer_pos_y, fit->rx, fit->ry, &rotated);
		else if (active && op_is_active_layer_in_flis(args))
			select_rotated = flis_visible_part(active->position_x, active->position_y, fit->rx, fit->ry, &rotated);
	}
	if (com.selection.w > 0 && com.selection.h > 0 && select_rotated) {
		g_mutex_lock(&com.mutex);
		com.selection = rotated;
		g_mutex_unlock(&com.mutex);
	}
	gui_iface.update_status_bar();
	return retval;
}
