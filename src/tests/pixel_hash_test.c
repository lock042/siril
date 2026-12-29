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

/* Tests of core/pixel_hash.c, written after the function.  The values are stored
 * in files: if one of these fails, it is the code that is wrong, not the value.
 * The first ones are the published ones of XXH64; those of the images were
 * computed with the xxHash library from the definition in pixel_hash.h. */

#include <string.h>

#include <criterion/criterion.h>

#include "core/siril.h"
#include "core/pixel_hash.h"

cominfo com;
fits *gfit;

#define U64(x) G_GUINT64_CONSTANT(x)

Test(pixel_hash, xxh64_published_values) {
	const struct { const char *text; guint64 value; } t[] = {
		{ "", U64(0xEF46DB3751D8E999) },
		{ "a", U64(0xD24EC4F1A98C6E5B) },
		{ "abc", U64(0x44BC2CF5AD770999) },
		{ "message digest", U64(0x066ED728FCEEB3BE) },
		{ "abcdefghijklmnopqrstuvwxyz", U64(0xCFE1F278FA89835C) },
		{ "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
			U64(0xAAA46907D3047814) },
	};
	for (size_t i = 0; i < G_N_ELEMENTS(t); i++)
		cr_expect_eq(siril_xxh64(t[i].text, strlen(t[i].text), 1), t[i].value, "\"%s\"", t[i].text);
}

/* What a big-endian machine does */
Test(pixel_hash, swapped_bytes) {
	guint8 plain[140], swapped[140];
	for (int i = 0; i < 140; i++)
		plain[i] = i * 37 + 11;
	for (int width = 2; width <= 4; width += 2) {
		for (int i = 0; i < 140; i++)
			swapped[i] = plain[i ^ (width - 1)];
		for (int len = 0; len <= 140; len += width)
			cr_expect_eq(siril_xxh64(swapped, len, width), siril_xxh64(plain, len, 1),
					"width %d, length %d", width, len);
	}
}

#define N 105
static WORD wbuf[N];
static float fbuf[N];

static guint64 hash(int rx, int ry, int nchans, data_type type) {
	fits f = { 0 };
	f.rx = f.naxes[0] = rx;
	f.ry = f.naxes[1] = ry;
	f.naxes[2] = nchans;
	f.type = type;
	if (type == DATA_FLOAT)
		f.fdata = fbuf;
	else
		f.data = wbuf;
	guint64 v = 0;
	cr_assert(fits_pixel_hash(&f, &v));
	return v;
}

static void fill(void) {
	for (int i = 0; i < N; i++) {
		wbuf[i] = i * 257;
		fbuf[i] = i / 128.f;
	}
}

Test(pixel_hash, image_values, .init = fill) {
	cr_expect_eq(hash(7, 5, 3, DATA_USHORT), U64(0x243AA6838EC99637));
	cr_expect_eq(hash(7, 5, 3, DATA_FLOAT), U64(0xA0760E61994EC54C));
	/* the same pixels in another shape */
	cr_expect_eq(hash(5, 7, 3, DATA_USHORT), U64(0x808A43B1E6D31398));
}

Test(pixel_hash, every_pixel_counts, .init = fill) {
	const guint64 before = hash(7, 5, 3, DATA_FLOAT);
	for (int i = 0; i < N; i++) {
		const float v = fbuf[i];
		fbuf[i] = v + 1e-3f;
		cr_expect_neq(hash(7, 5, 3, DATA_FLOAT), before, "pixel %d", i);
		fbuf[i] = v;
	}
	cr_expect_eq(hash(7, 5, 3, DATA_FLOAT), before);
}

static void swap_pixels(int a, int b) {
	const float v = fbuf[a];
	fbuf[a] = fbuf[b];
	fbuf[b] = v;
}

Test(pixel_hash, moved_pixels, .init = fill) {
	const guint64 before = hash(7, 5, 3, DATA_FLOAT);
	/* mirror in x */
	for (int row = 0; row < 15; row++)
		for (int x = 0; x < 3; x++)
			swap_pixels(row * 7 + x, row * 7 + 6 - x);
	cr_expect_neq(hash(7, 5, 3, DATA_FLOAT), before, "mirror in x");
	fill();
	/* mirror in y */
	for (int c = 0; c < 3; c++)
		for (int y = 0; y < 2; y++)
			for (int x = 0; x < 7; x++)
				swap_pixels(c * 35 + y * 7 + x, c * 35 + (4 - y) * 7 + x);
	cr_expect_neq(hash(7, 5, 3, DATA_FLOAT), before, "mirror in y");
	fill();
	/* rotation by 180 degrees */
	for (int c = 0; c < 3; c++)
		for (int i = 0; i < 17; i++)
			swap_pixels(c * 35 + i, c * 35 + 34 - i);
	cr_expect_neq(hash(7, 5, 3, DATA_FLOAT), before, "rotation");
	fill();
	/* red and blue */
	for (int i = 0; i < 35; i++)
		swap_pixels(i, 70 + i);
	cr_expect_neq(hash(7, 5, 3, DATA_FLOAT), before, "swapped channels");
}

Test(pixel_hash, no_pixels) {
	fits f = { 0 };
	guint64 v;
	cr_expect_not(fits_pixel_hash(NULL, &v));
	cr_expect_not(fits_pixel_hash(&f, &v));
}
