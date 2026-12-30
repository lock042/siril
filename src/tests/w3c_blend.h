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

/*
 * The non-separable blend modes, for tests: written from the pseudo code of
 * "Compositing and Blending Level 1", section "Non-separable blend modes"
 * (https://www.w3.org/TR/compositing-1/#blendingnonseparable), not from Siril.
 * The result is mixed with the backdrop in RGB, by opacity times mask:
 * "Cs = (1 - ab) x Cs + ab x B(Cb, Cs)", then source over, with an opaque
 * backdrop.
 */

#ifndef W3C_BLEND_H
#define W3C_BLEND_H

#include <glib.h>
#include <math.h>
#include "io/image_format_flis.h"

static inline double w3c_lum(const double c[3]) {
	return 0.3 * c[0] + 0.59 * c[1] + 0.11 * c[2];
}

static inline double w3c_sat(const double c[3]) {
	return fmax(c[0], fmax(c[1], c[2])) - fmin(c[0], fmin(c[1], c[2]));
}

static inline void w3c_clip_color(double c[3]) {
	const double l = w3c_lum(c);
	const double n = fmin(c[0], fmin(c[1], c[2])), x = fmax(c[0], fmax(c[1], c[2]));
	if (n < 0.)
		for (int i = 0; i < 3; i++)
			c[i] = l + (c[i] - l) * l / (l - n);
	if (x > 1.)
		for (int i = 0; i < 3; i++)
			c[i] = l + (c[i] - l) * (1. - l) / (x - l);
}

static inline void w3c_set_lum(const double c[3], double l, double out[3]) {
	const double d = l - w3c_lum(c);
	for (int i = 0; i < 3; i++)
		out[i] = c[i] + d;
	w3c_clip_color(out);
}

static inline void w3c_set_sat(const double c[3], double s, double out[3]) {
	int max = 0, min = 0;
	for (int i = 1; i < 3; i++) {
		if (c[i] > c[max]) max = i;
		if (c[i] < c[min]) min = i;
	}
	if (!(c[max] > c[min])) {
		out[0] = out[1] = out[2] = 0.;
		return;
	}
	const int mid = 3 - max - min;
	out[mid] = (c[mid] - c[min]) * s / (c[max] - c[min]);
	out[max] = s;
	out[min] = 0.;
}

static inline gboolean w3c_non_separable(flis_blend_mode_t mode) {
	return mode == FLIS_BLEND_HUE || mode == FLIS_BLEND_SATURATION ||
			mode == FLIS_BLEND_COLOR || mode == FLIS_BLEND_LUMINOSITY;
}

/* @s over @d with @mode; @alpha: opacity times mask */
static inline void w3c_blend(flis_blend_mode_t mode, double alpha, const float s[3], const float d[3], float o[3]) {
	const double cs[3] = { s[0], s[1], s[2] }, cb[3] = { d[0], d[1], d[2] };
	double t[3], b[3];
	switch (mode) {
		case FLIS_BLEND_HUE:
			w3c_set_sat(cs, w3c_sat(cb), t);
			w3c_set_lum(t, w3c_lum(cb), b);
			break;
		case FLIS_BLEND_SATURATION:
			w3c_set_sat(cb, w3c_sat(cs), t);
			w3c_set_lum(t, w3c_lum(cb), b);
			break;
		case FLIS_BLEND_COLOR:
			w3c_set_lum(cs, w3c_lum(cb), b);
			break;
		default: /* FLIS_BLEND_LUMINOSITY */
			w3c_set_lum(cb, w3c_lum(cs), b);
			break;
	}
	for (int i = 0; i < 3; i++)
		o[i] = (float)fmin(fmax(b[i] * alpha + cb[i] * (1. - alpha), 0.), 1.);
}

/* A colour that is almost grey but not quite has no stable hue: in single
 * precision the result depends on the last bit.  Tests leave such pixels out;
 * exact grey is defined and stays in. */
static inline gboolean w3c_unstable(const float c[3]) {
	const double v[3] = { c[0], c[1], c[2] }, s = w3c_sat(v);
	return s > 0. && s < 2e-3;
}

#endif
