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
#ifndef SRC_CORE_ARITHM_H_
#define SRC_CORE_ARITHM_H_

#include <math.h>

#include "core/siril.h"

#ifdef __cplusplus
extern "C" {
#endif

/* operations on image data */
typedef enum {
	OPER_ADD,
	OPER_SUB,
	OPER_MUL,
	OPER_DIV
} image_operator;

typedef struct blend_data {
	float sf[3]; // Luminance stretched values
	float tf[3]; // Independently stretched values
	const gboolean *do_channel; // Whether or not to do each channel
} blend_data;

/* The precision button: the pixels in 16 or 32 bits */
struct precision_data {
	void (*destroy_fn)(void *);	/* Must be first member */
	int bits;
	int from;	/* 8 if this is the widening of an 8-bit image that became a layer, or 0 */
};
int change_precision(fits *fit, int bits);

/** TRUE if @fit has the values 0 to 255 of an 8-bit image in its 16-bit samples */
gboolean fits_is_8bit(const fits *fit);
/** Gives such an image, and the limits of its display, the range of 16 bits */
void fits_widen_8bit(fits *fit);
/** The limits of the display are 0 to 255 for an 8-bit image and 0 to 65535 for all
 *  others: bring them to the new range if this has changed.  Those of 8 bits that
 *  are outside of their range, as the stretch dialogs set them, stay. */
void display_limits_follow(gboolean was_8bit, gboolean is_8bit, WORD *lo, WORD *hi);
/** The same for those that @fit has as keywords */
void fits_limits_follow(fits *fit, gboolean was_8bit);
/** Before an operation between two images: if both have integers and only one of
 *  them is an 8-bit image, it gets the range of 16 bits, and so does the result.
 *  fits_clip_8bit(@fit) after it, for the result of two 8-bit images. */
void fits_match_8bit(fits *fit, fits *operand);
void fits_clip_8bit(fits *fit);

int soper(fits *a, float scalar, image_operator oper, gboolean conv_to_float);
int imoper(fits *a, fits *b, image_operator oper, gboolean allow_32bits);
int descreen(fits *a, fits *b, gboolean allow_32bits, int threads);
int screen(fits *a, fits *b, fits *result, gboolean allow_32bits, int threads);
int addmax(fits *a, fits *b);
int siril_fdiv(fits *a, fits *b, float scalar, gboolean allow_32bits);
int siril_ndiv(fits *a, fits *b);

int soper_unscaled_div_ushort_to_float(fits *a, int scalar);
void clip(fits *fit);
void clipneg(fits *fit);

// Scaling / blurring functions
void magnify(float *y, const float *x, int W, int H, int pd, int w, int h, float n);
void shrink(float *y, float *x, int outw, int outh, int inw, int inh, float scale, float sigma);
void gaussblur(float *y, float *x, int w, int h, float sigma);
float half_to_float(const uint16_t val);
int round_down_to_multiple(int value, int multiple);

// Static inline functions
// RGB clipping modes
static inline void rgbblend(const blend_data *data, float* r, float* g, float* b, float m_CB) {
    // load channel components
    float sf0 = data->sf[0], sf1 = data->sf[1], sf2 = data->sf[2];
    float tf0 = data->tf[0], tf1 = data->tf[1], tf2 = data->tf[2];

    // maxima
#define FASTMAX(a,b) \
   ({ __typeof__ (a) _a = (a); \
       __typeof__ (b) _b = (b); \
     _a > _b ? _a : _b; })
    float sfmax = FASTMAX(FASTMAX(sf0, sf1), sf2);
    float tfmax = FASTMAX(FASTMAX(tf0, tf1), tf2);
#undef FASTMAX

    // difference
    float d = sfmax - tfmax;

    // build masks as 0.0f / 1.0f without branching
    float mask_cond = (tfmax + m_CB * d > 1.0f) ? 1.0f : 0.0f;   // condition tfmax + m_CB*d > 1
    float mask_dnz  = (d != 0.0f)               ? 1.0f : 0.0f;   // d != 0

    // full_mask = mask_cond && mask_dnz  (still 0.0f or 1.0f)
    float full_mask = mask_cond * mask_dnz;

    // construct safe_d: if d!=0 then d else 1.0f  (done branchless)
    float safe_d = mask_dnz * d + (1.0f - mask_dnz) * 1.0f;

    // candidate and limited value
    float candidate = (1.0f - tfmax) / safe_d;       // safe even when original d==0 due to safe_d
    float limited   = candidate < m_CB ? candidate : m_CB;

    // final k = full_mask ? limited : m_CB  (blend)
    float k = full_mask * limited + (1.0f - full_mask) * m_CB;

    // precompute factor
    float one_minus_k = 1.0f - k;

    // channel masks (0 or 1) to decide whether to update each channel
    float mr = data->do_channel[0] ? 1.0f : 0.0f;
    float mg = data->do_channel[1] ? 1.0f : 0.0f;
    float mb = data->do_channel[2] ? 1.0f : 0.0f;

    // blend per-channel without branching:
    // if channel enabled: result = one_minus_k * tf + k * sf
    // else: keep old value (*r, *g, *b)
    *r = mr * (one_minus_k * tf0 + k * sf0) + (1.0f - mr) * (*r);
    *g = mg * (one_minus_k * tf1 + k * sf1) + (1.0f - mg) * (*g);
    *b = mb * (one_minus_k * tf2 + k * sf2) + (1.0f - mb) * (*b);
}
#ifdef __cplusplus
}
#endif

#endif /* SRC_CORE_ARITHM_H_ */
