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

#include <string.h>

#include "core/pixel_hash.h"

/* Written from the xxHash specification; see the header for the definition. */

#define P1 G_GUINT64_CONSTANT(0x9E3779B185EBCA87)
#define P2 G_GUINT64_CONSTANT(0xC2B2AE3D27D4EB4F)
#define P3 G_GUINT64_CONSTANT(0x165667B19E3779F9)
#define P4 G_GUINT64_CONSTANT(0x85EBCA77C2B2AE63)
#define P5 G_GUINT64_CONSTANT(0x27D4EB2F165667C5)

static inline guint64 rotl(guint64 v, int n) {
	return (v << n) | (v >> (64 - n));
}

static inline guint64 xxh_round(guint64 acc, guint64 lane) {
	return rotl(acc + lane * P2, 31) * P1;
}

static inline guint64 merge_round(guint64 acc, guint64 v) {
	return (acc ^ xxh_round(0, v)) * P1 + P4;
}

/* @n bytes as a little-endian number */
static inline guint64 read_bytes(const guint8 *p, int n, int swap_width) {
	guint64 v = 0;
	for (int i = 0; i < n; i++)
		v |= (guint64) p[i ^ (swap_width - 1)] << (8 * i);
	return v;
}

static inline guint64 read64(const guint8 *p, int swap_width) {
#if G_BYTE_ORDER == G_LITTLE_ENDIAN
	if (swap_width == 1) {
		guint64 v;
		memcpy(&v, p, sizeof v);
		return v;
	}
#endif
	return read_bytes(p, 8, swap_width);
}

/* inlined with a constant swap_width, for the speed */
static inline guint64 xxh64(const guint8 *p, size_t len, int swap_width) {
	const guint8 *end = p + len;
	guint64 h;
	if (len >= 32) {
		guint64 v1 = P1 + P2, v2 = P2, v3 = 0, v4 = 0 - P1;
		for (; end - p >= 32; p += 32) {
			v1 = xxh_round(v1, read64(p, swap_width));
			v2 = xxh_round(v2, read64(p + 8, swap_width));
			v3 = xxh_round(v3, read64(p + 16, swap_width));
			v4 = xxh_round(v4, read64(p + 24, swap_width));
		}
		h = rotl(v1, 1) + rotl(v2, 7) + rotl(v3, 12) + rotl(v4, 18);
		h = merge_round(h, v1);
		h = merge_round(h, v2);
		h = merge_round(h, v3);
		h = merge_round(h, v4);
	} else {
		h = P5;
	}
	h += len;
	for (; end - p >= 8; p += 8)
		h = rotl(h ^ xxh_round(0, read64(p, swap_width)), 27) * P1 + P4;
	if (end - p >= 4) {
		h = rotl(h ^ read_bytes(p, 4, swap_width) * P1, 23) * P2 + P3;
		p += 4;
	}
	for (int i = 0; i < end - p; i++)
		h = rotl(h ^ p[i ^ (swap_width - 1)] * P5, 11) * P1;
	h = (h ^ (h >> 33)) * P2;
	h = (h ^ (h >> 29)) * P3;
	return h ^ (h >> 32);
}

guint64 siril_xxh64(const void *data, size_t len, int swap_width) {
	return swap_width == 1 ? xxh64(data, len, 1) : xxh64(data, len, swap_width);
}

gboolean fits_pixel_hash(const fits *fit, guint64 *value) {
	if (!fit)
		return FALSE;
	const guint32 nchans = fit->naxes[2] ? fit->naxes[2] : 1;
	const guint32 width = fit->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD);
	const void *pixels = fit->type == DATA_FLOAT ? (void *) fit->fdata : (void *) fit->data;
	const size_t len = (size_t) fit->rx * fit->ry * nchans * width;
	if (!pixels || !len)
		return FALSE;
	struct {
		guint64 pixels;
		guint32 dims[4];
	} last;
	G_STATIC_ASSERT(sizeof last == 24);
	last.pixels = GUINT64_TO_LE(siril_xxh64(pixels, len, G_BYTE_ORDER == G_LITTLE_ENDIAN ? 1 : width));
	last.dims[0] = GUINT32_TO_LE(fit->rx);
	last.dims[1] = GUINT32_TO_LE(fit->ry);
	last.dims[2] = GUINT32_TO_LE(nchans);
	last.dims[3] = GUINT32_TO_LE(width);
	*value = siril_xxh64(&last, sizeof last, 1);
	return TRUE;
}
