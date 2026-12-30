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
#ifndef SRC_CORE_PIXEL_HASH_H_
#define SRC_CORE_PIXEL_HASH_H_

#include "core/siril.h"

/* A fast check of whether the pixels of an image have changed.  It finds
 * accidental changes, including pixels that were only moved; it is no
 * protection against someone who makes an image with a given value.
 *
 * The value is meant to be stored in files, so its definition must not change:
 *
 *   P = XXH64 of the pixel values, seed 0.  They are taken in the order they
 *       have in memory (x fastest, then y, then the channel), each as its
 *       little-endian bytes: 2 bytes for DATA_USHORT, the 4 bytes of the IEEE
 *       754 single for DATA_FLOAT.
 *   value = XXH64, seed 0, of these 24 bytes, all little-endian:
 *       P (8 bytes), width, height, number of channels, and the size of a pixel
 *       value in bytes, 2 or 4 (4 bytes each)
 *
 * XXH64 is that of the xxHash specification (Yann Collet, "xxHash fast digest
 * algorithm").  The value is the same on all machines.
 *
 * Returns FALSE if there are no pixels.  The caller holds a lock on @fit. */
gboolean fits_pixel_hash(const fits *fit, guint64 *value);

/* XXH64 with seed 0 of @len bytes.  If @swap_width is 2 or 4, as if the bytes of
 * each group of that many had been reversed; @len is then a multiple of it.
 * Otherwise 1. */
guint64 siril_xxh64(const void *data, size_t len, int swap_width);

/* The same of the bytes of a file.  FALSE if it cannot be read. */
gboolean siril_xxh64_file(const char *path, guint64 *value);

#endif /* SRC_CORE_PIXEL_HASH_H_ */
