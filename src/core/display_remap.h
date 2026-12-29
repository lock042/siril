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
 */
#ifndef SIRIL_DISPLAY_REMAP_H
#define SIRIL_DISPLAY_REMAP_H

#include "core/siril.h"

/* From pixel data to what is displayed: the inner loops of the display code,
 * without any GUI state. */

/* How pixel values are turned into bytes. */
typedef struct {
	const BYTE *lut[3];  /* one table per channel, they can be the same */
	guint lut_max;       /* last index of the tables, which 1.0 is mapped to.
	                      * USHRT_MAX for 16-bit data */
	gboolean negative;
} display_curve;

/* Pass n values of channel chan through the curve, from pixel number start. */
void display_remap_row(const fits *fit, int chan, size_t start, size_t n,
		const display_curve *curve, BYTE *out);

/* Grey, or red, green and blue, to the pixels of a texture (B8G8R8X8). */
void display_pack_grey(const BYTE *v, guint32 *out, size_t n);
void display_pack_rgb(const BYTE *r, const BYTE *g, const BYTE *b, guint32 *out, size_t n);

/* Size of the working memory display_remap_block_row() needs for w pixels */
#define DISPLAY_BLOCK_SCRATCH(w) ((size_t)(w) * (2 * sizeof(guint32) + 1))

/* One row of a picture reduced by 2^mip: each output value is the mean of the
 * displayed bytes of a block of pixels.  The area of the image starts at column
 * x0 and display row y0 (0 is the top, whereas the pixels are stored from the
 * bottom) and is w x h pixels; blocks are cut at its edges.  out receives
 * MAX(1, w >> mip) values. */
void display_remap_block_row(const fits *fit, int chan, int x0, int y0, int w, int h,
		int row, int mip, const display_curve *curve, void *scratch, BYTE *out);

/* Median and median absolute deviation of a channel, ignoring the pixels that
 * are 0 or NaN, relative to the full range of the data.  This is what an
 * autostretch needs, in one pass over the pixels; the statistics of the image
 * take several, but they are kept.
 * Returns FALSE if it cannot tell: no pixels, or most of them out of [0,1]. */
gboolean display_median_and_mad(const fits *fit, int chan, int threads,
		float *median, float *mad);

#endif
