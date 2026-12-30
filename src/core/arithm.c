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
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "algos/statistics.h"
#include "core/fast_math.h"
#include "core/arithm.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_fits.h"

/*****************************************************************************
 *       S I R I L      A R I T H M E T I C      O P E R A T I O N S         *
 ****************************************************************************/

static int soper_ushort_to_ushort(fits *a, float scalar, image_operator oper) {
	if (!a) return 1;
	if (!a->data) return 1;
	WORD *data = NULL;
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	data = a->data;
	float invnorm = (a->bitpix == BYTE_IMG) ? INV_UCHAR_MAX_SINGLE : 1.f;
	if (oper == OPER_DIV) {
		scalar = 1.0f / scalar;
		oper = OPER_MUL;
	}
	if (oper == OPER_MUL) scalar *= invnorm;

	switch (oper) {
		case OPER_ADD:
			for (i = 0; i < n; ++i) {
				float pixel = ushort_to_float_bitpix(a, data[i]);
				if (invnorm == 1.f) {
					data[i] = float_to_ushort_range(pixel + scalar);
				} else {
					data[i] = float_to_ushort_range(invnorm * (pixel + scalar));
				}
			}
			break;
		case OPER_SUB:
			for (i = 0; i < n; ++i) {
				float pixel = ushort_to_float_bitpix(a, data[i]);
				if (invnorm == 1.f) {
					data[i] = float_to_ushort_range(pixel - scalar);
				} else {
					data[i] = float_to_ushort_range(invnorm * (pixel - scalar));
				}
			}
			break;
		case OPER_MUL:
		default:
			for (i = 0; i < n; ++i) {
				data[i] = roundf_to_WORD((float)data[i] * scalar);
			}
			break;
	}
	invalidate_stats_from_fit(a);
	return 0;
}

static int soper_ushort_to_float(fits *a, float scalar, image_operator oper) {
	if (!a) return 1;
	if (!a->data) return 1;
	WORD *data = NULL;
	float *result= NULL;
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	data = a->data;
	result = malloc(n * sizeof(float));
	if (!result) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	if (oper == OPER_DIV) {
		scalar = 1.0f / scalar;
		oper = OPER_MUL;
	}

	switch (oper) {
		case OPER_ADD:
			for (i = 0; i < n; ++i) {
				float pixel = ushort_to_float_bitpix(a, data[i]);
				result[i] = pixel + scalar;
			}
			break;
		case OPER_SUB:
			for (i = 0; i < n; ++i) {
				float pixel = ushort_to_float_bitpix(a, data[i]);
				result[i] = pixel - scalar;
			}
			break;
		case OPER_MUL:
		default:
			for (i = 0; i < n; ++i) {
				float pixel = ushort_to_float_bitpix(a, data[i]);
				result[i] = pixel * scalar;
			}
			break;
	}
	fit_replace_buffer(a, result, DATA_FLOAT);
	return 0;
}

int soper_unscaled_div_ushort_to_float(fits *a, int scalar) {
	if (!a) return 1;
	if (!a->data) return 1;
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	WORD *data = a->data;
	float *result = malloc(n * sizeof(float));
	if (!result) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	float operand = 1.0f / (float)scalar;
	for (i = 0; i < n; ++i) {
		result[i] = data[i] * operand;
	}
	fit_replace_buffer(a, result, DATA_FLOAT);
	return 0;
}

static int soper_float(fits *a, float scalar, image_operator oper) {
	if (!a) return 1;
	if (!a->fdata) return 1;
	float *data = a->fdata;
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	if (oper == OPER_DIV) {
		scalar = 1.0f / scalar;
		oper = OPER_MUL;
	}

	switch (oper) {
		case OPER_ADD:
			for (i = 0; i < n; ++i) {
				data[i] = data[i] + scalar;
			}
			break;
		case OPER_SUB:
			for (i = 0; i < n; ++i) {
				data[i] = data[i] - scalar;
			}
			break;
		case OPER_MUL:
		default:
			for (i = 0; i < n; ++i) {
				data[i] = data[i] * scalar;
			}
			break;
	}
	invalidate_stats_from_fit(a);
	return 0;
}

/* equivalent to (map simple_operation a), with simple_operation being
 * (lambda (pixel) (oper pixel scalar))
 * scalar is applied on images with data in [0, 1]
 */
int soper(fits *a, float scalar, image_operator oper, gboolean conv_to_float) {
	if (oper == OPER_DIV && scalar == 0.f) {
		siril_log_error(_("Cannot divide by zero, aborting."));
		return 1;
	}
	if (a->type == DATA_USHORT) {
		if (conv_to_float)
			return soper_ushort_to_float(a, scalar, oper);
		return soper_ushort_to_ushort(a, scalar, oper);
	}
	if (a->type == DATA_FLOAT)
		return soper_float(a, scalar, oper);
	return 1;
}

// descreen b from a
int descreen(fits *a, fits *b, gboolean allow_32bits, int threads) {
	if (!a) return 1;
	if (!b) return 1;
	size_t ndata = a->rx * a->ry * a->naxes[2];

	// Determine input types once before loop
	gboolean a_is_ushort = (a->type == DATA_USHORT);
	gboolean b_is_ushort = (b->type == DATA_USHORT);

	// If a is ushort and allow_32bits is true, we need to convert a to float
	if (a_is_ushort && allow_32bits) {
		fit_replace_buffer(a, ushort_buffer_to_float(a->data, ndata), DATA_FLOAT);
		a_is_ushort = FALSE;
	}

	// Vectorizable descreen with on-the-fly conversion
	const float eps = 1e-6f;

	if (a_is_ushort && b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = ushort_to_float_range(a->data[i]);
			float bi = ushort_to_float_range(b->data[i]);
			float denom = 1.f - bi;
			float subtracted = ai - bi;
			float mask = (denom >= eps) ? 1.f : 0.f;
			float denom_safe = denom + (1.f - mask);
			float screened = subtracted / denom_safe;
			float result = mask * screened + (1.f - mask) * subtracted;
			result = clamp01f(result);
			a->data[i] = roundf_to_WORD(result * USHRT_MAX_SINGLE);
		}
	} else if (a_is_ushort && !b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = ushort_to_float_range(a->data[i]);
			float bi = b->fdata[i];
			float denom = 1.f - bi;
			float subtracted = ai - bi;
			float mask = (denom >= eps) ? 1.f : 0.f;
			float denom_safe = denom + (1.f - mask);
			float screened = subtracted / denom_safe;
			float result = mask * screened + (1.f - mask) * subtracted;
			result = clamp01f(result);
			a->data[i] = roundf_to_WORD(result * USHRT_MAX_SINGLE);
		}
	} else if (!a_is_ushort && b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = a->fdata[i];
			float bi = ushort_to_float_range(b->data[i]);
			float denom = 1.f - bi;
			float subtracted = ai - bi;
			// For float data, denom could be negative, so check absolute value
			float abs_denom = (denom >= 0.f) ? denom : -denom;
			float mask = (abs_denom >= eps) ? 1.f : 0.f;
			float denom_safe = denom + (1.f - mask) * ((denom >= 0.f) ? 1.f : -1.f);
			float screened = subtracted / denom_safe;
			a->fdata[i] = mask * screened + (1.f - mask) * subtracted;
		}
	} else { // both float
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = a->fdata[i];
			float bi = b->fdata[i];
			float denom = 1.f - bi;
			float subtracted = ai - bi;
			// For float data, denom could be negative, so check absolute value
			float abs_denom = (denom >= 0.f) ? denom : -denom;
			float mask = (abs_denom >= eps) ? 1.f : 0.f;
			float denom_safe = denom + (1.f - mask) * ((denom >= 0.f) ? 1.f : -1.f);
			float screened = subtracted / denom_safe;
			a->fdata[i] = mask * screened + (1.f - mask) * subtracted;
		}
	}

	return 0;
}

// screen a and b together, store result in result
int screen(fits *a, fits *b, fits *result, gboolean allow_32bits, int threads) {
	if (!a) return 1;
	if (!b) return 1;
	if (!result) return 1;

	size_t ndata = a->rx * a->ry * a->naxes[2];
	gboolean revert_result = FALSE;

	// Ensure result has float buffer
	if (result->type == DATA_USHORT) {
		fit_replace_buffer(result, ushort_buffer_to_float(result->data, ndata), DATA_FLOAT);
		revert_result = !allow_32bits;
	}

	// Determine input types once before loop
	gboolean a_is_ushort = (a->type == DATA_USHORT);
	gboolean b_is_ushort = (b->type == DATA_USHORT);

	// Vectorizable screen with on-the-fly conversion
	// Four branches based on input types to avoid conditionals in hot loop
	if (a_is_ushort && b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = ushort_to_float_range(a->data[i]);
			float bi = ushort_to_float_range(b->data[i]);
			result->fdata[i] = 1.f - (1.f - ai) * (1.f - bi);
		}
	} else if (a_is_ushort && !b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = ushort_to_float_range(a->data[i]);
			float bi = b->fdata[i];
			result->fdata[i] = 1.f - (1.f - ai) * (1.f - bi);
		}
	} else if (!a_is_ushort && b_is_ushort) {
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = a->fdata[i];
			float bi = ushort_to_float_range(b->data[i]);
			result->fdata[i] = 1.f - (1.f - ai) * (1.f - bi);
		}
	} else { // both float
#pragma omp parallel for schedule(static) num_threads(threads) if(ndata > 50000)
		for (size_t i = 0; i < ndata; i++) {
			float ai = a->fdata[i];
			float bi = b->fdata[i];
			result->fdata[i] = 1.f - (1.f - ai) * (1.f - bi);
		}
	}

	// Revert result if needed
	if (revert_result) {
		fit_replace_buffer(result, float_buffer_to_ushort(result->fdata, ndata), DATA_USHORT);
	}

	return 0;
}

static int imoper_to_ushort(fits *a, fits *b, image_operator oper, float factor) {
	if (!a) return 1;
	if (!a->data) return 1;
	if (!b) return 1;
	if (b->type == DATA_FLOAT && !b->fdata)
		return 1;
	else if (b->type == DATA_USHORT && !b->data)
		return 1;
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	if (memcmp(a->naxes, b->naxes, sizeof a->naxes)) {
		siril_log_error(_("Images must have same dimensions.\n"));
		return 1;
	}

	if (b->type == DATA_USHORT) {
		WORD *abuf = a->data, *bbuf = b->data;
		if (oper == OPER_DIV) {
			for (i = 0; i < n; ++i) {
				if (bbuf[i] == 0)
					abuf[i] = 0;
				else {
					float aval = (float) abuf[i];
					float bval = (float) bbuf[i];
					if (factor != 1.0f)
						abuf[i] = roundf_to_WORD(factor * (aval / bval));
					else
						abuf[i] = roundf_to_WORD(aval / bval);
				}
			}
		} else if (oper == OPER_MUL) {
			for (i = 0; i < n; ++i) {
				if (bbuf[i] == 0)
					abuf[i] = 0;
				else {
					float aval = (float) abuf[i];
					float bval = (float) bbuf[i];
					if (factor != 1.0f)
						abuf[i] = roundf_to_WORD(factor * (aval * bval));
					else
						abuf[i] = roundf_to_WORD(aval * bval);
				}
			}
		} else {
			for (i = 0; i < n; ++i) {
				int aval = (int) abuf[i];
				int bval = (int) bbuf[i];
				switch (oper) {
				case OPER_ADD:
					abuf[i] = truncate_to_WORD(aval + bval);
					break;
				case OPER_SUB:
					abuf[i] = truncate_to_WORD(aval - bval);
					break;
				default:	// OPER_MUL, OPER_DIV handled above
					break;
				}

				abuf[i] = roundf_to_WORD(factor * (float) abuf[i]);
			}
		}
	} else if (b->type == DATA_FLOAT) {
		WORD *abuf = a->data;
		float *bbuf = b->fdata;
		float norm = (a->bitpix == BYTE_IMG) ? UCHAR_MAX_SINGLE : USHRT_MAX_SINGLE;

		if (oper == OPER_DIV) {
			for (i = 0; i < n; ++i) {
				if (bbuf[i] == 0.f)
					abuf[i] = 0;
				else {
					float aval = (float) abuf[i];
					float bval = bbuf[i] * norm;
					if (factor != 1.0f)
						abuf[i] = roundf_to_WORD(factor * (aval / bval));
					else
						abuf[i] = roundf_to_WORD(aval / bval);
				}
			}
		} else if (oper == OPER_MUL) {
			for (i = 0; i < n; ++i) {
				if (bbuf[i] == 0.f)
					abuf[i] = 0;
				else {
					float aval = (float) abuf[i];
					float bval = bbuf[i] * norm;
					if (factor != 1.0f)
						abuf[i] = roundf_to_WORD(factor * (aval * bval));
					else
						abuf[i] = roundf_to_WORD(aval * bval);
				}
			}
		} else {
			for (i = 0; i < n; ++i) {
				int aval = (int) abuf[i];
				int bval = roundf_to_int(bbuf[i] * norm);
				switch (oper) {
				case OPER_ADD:
					abuf[i] = truncate_to_WORD(aval + bval);
					break;
				case OPER_SUB:
					abuf[i] = truncate_to_WORD(aval - bval);
					break;
				default:	// OPER_MUL and OPER_DIV handled above
					break;
				}
				if (factor != 1.0f)
					abuf[i] = roundf_to_WORD(factor * (float) abuf[i]);
			}
		}
	}
	invalidate_stats_from_fit(a);
	a->neg_ratio = 0.0f;
	return 0;
}

int imoper_to_float(fits *a, fits *b, image_operator oper, float factor) {
	if (!a) return 1;
	if (!b) return 1;
	size_t n = a->naxes[0] * a->naxes[1] * a->naxes[2];
	if (!n) return 1;
	float *result = NULL;

	if (memcmp(a->naxes, b->naxes, sizeof a->naxes)) {
		siril_log_error(_("Images must have same dimensions.\n"));
		return 1;
	}

	if (a->type == DATA_FLOAT) {
		if (!a->fdata) return 1;
		result = a->fdata;
	}
	else if (a->type == DATA_USHORT) {
		result = malloc(n * sizeof(float));
		if (!result) {
			PRINT_ALLOC_ERR;
			return 1;
		}
	}
	else return 1;

	if (b->type == DATA_USHORT && (!b->data)) { free(result); return 1; }
	if (b->type == DATA_FLOAT && (!b->fdata)) { free(result); return 1; }
	if (!(b->type == DATA_FLOAT || b->type == DATA_USHORT)) { free(result); return 1; }

	size_t nb_negative = 0;
	for (size_t i = 0; i < n; ++i) {
		float aval = a->type == DATA_USHORT ? ushort_to_float_bitpix(a, a->data[i]) : a->fdata[i];
		float bval = b->type == DATA_USHORT ? ushort_to_float_bitpix(b, b->data[i]) : b->fdata[i];
		switch (oper) {
			case OPER_ADD:
				result[i] = aval + bval;
				break;
			case OPER_SUB:
				result[i] = aval - bval;
				break;
			case OPER_MUL:
				result[i] = aval * bval;
				break;
			case OPER_DIV:
				if (bval == 0.0f)
					result[i] = 0.0f;
				else result[i] = aval / bval;
		}
		if (factor != 1.0f)
			result[i] *= factor;
		if (result[i] > 1.0f)	// should we truncate by default?
			result[i] = 1.0f;
		if (result[i] < -1.0f)	// Here we want to clip all garbages pixels.
			result[i] = 0.0f;
		if (result[i] < 0.0f)
			nb_negative++;
	}
	a->neg_ratio = (float)((double)nb_negative / n);
	if (a->type == DATA_USHORT)
		fit_replace_buffer(a, result, DATA_FLOAT);
	else invalidate_stats_from_fit(a);
	return 0;
}

/* applies operation of image a with image b, for all their layers:
 * a = factor * a oper b
 * returns 0 on success */
static int imoper_with_factor(fits *a, fits *b, image_operator oper, float factor, gboolean allow_32bits) {
	// ushort result can only be forced when both input images are ushort
	if (allow_32bits)
		return imoper_to_float(a, b, oper, factor);
	else {
		if (a->type == DATA_USHORT)
			return imoper_to_ushort(a, b, oper, factor);
		siril_log_error(_("Image operations can only be kept 16 bits if first input images are 16 bits. Aborting.\n"));
	}
	return 1;
}

int imoper(fits *a, fits *b, image_operator oper, gboolean allow_32bits) {
	/* The product of two values of 8 bits has 16 */
	const float factor = oper == OPER_MUL && !allow_32bits && fits_is_8bit(a) ? 1.f / UCHAR_MAX_SINGLE : 1.f;
	return imoper_with_factor(a, b, oper, factor, allow_32bits);
}

/* a = coef * a / b
 * a is expected as USHORT, returned as FLOAT. b is expected as USHORT.
 * If overflow, siril_fdiv returns 1*/
int siril_fdiv(fits *a, fits *b, float coef, gboolean allow_32bits) {
	return imoper_with_factor(a, b, OPER_DIV, coef, allow_32bits);
}

// a = max(a, b)
int addmax(fits *a, fits *b) {
	size_t i, n = a->naxes[0] * a->naxes[1] * a->naxes[2];

	if (memcmp(a->naxes, b->naxes, sizeof a->naxes)) {
		siril_log_error(_("Images must have same dimensions.\n"));
		return 1;
	}
	if (a->type != b->type) {
		siril_log_error(_("Images must have same data type.\n"));
		return 1;
	}
	g_assert(a->naxes[2] == 1 || a->naxes[2] == 3);

	if (a->type == DATA_USHORT) {
		WORD *abuf = a->data, *bbuf = b->data;
		for (i = 0; i < n; ++i) {
			if (bbuf[i] > abuf[i])
				abuf[i] = bbuf[i];
		}
	} else {
		float *abuf = a->fdata, *bbuf = b->fdata;
		for (i = 0; i < n; ++i) {
			if (bbuf[i] > abuf[i])
				abuf[i] = bbuf[i];
		}
	}
	invalidate_stats_from_fit(a);
	return 0;
}

void clip(fits *fit) {
	if (fit->type == DATA_USHORT) return; // USHORT cannot be out of range
	size_t ndata = fit->rx * fit->ry * fit->naxes[2];
	for (size_t i = 0 ; i < ndata ; i++) {
		fit->fdata[i] = fit->fdata[i] < 0.f ? 0.f : fit->fdata[i] > 1.f ? 1.f : fit->fdata[i];
	}
}

void clipneg(fits *fit) {
	if (fit->type == DATA_USHORT) return; // USHORT cannot be out of range
	size_t ndata = fit->rx * fit->ry * fit->naxes[2];
	for (size_t i = 0 ; i < ndata ; i++) {
		fit->fdata[i] = fit->fdata[i] < 0.f ? 0.f : fit->fdata[i];
	}
}
	// Scaling functions

inline static float sample(const float *buf, int w, int h, int d, int i, int j, int c) {
	i = min(max(i, 0), w - 1);
	j = min(max(j, 0), h - 1);
	c = min(max(c, 0), d - 1);
	return buf[(i+j*w)*d + c];
}

static float cubic(float p[4][4], float x, float y)
{
	float v[4];
	v[0] = p[0][1] + 0.5f * y*(p[0][2] - p[0][0] + y*(2.f*p[0][0] - 5.f*p[0][1] + 4.f*p[0][2] - p[0][3] + y*(3.f*(p[0][1] - p[0][2]) + p[0][3] - p[0][0])));
	v[1] = p[1][1] + 0.5f * y*(p[1][2] - p[1][0] + y*(2.f*p[1][0] - 5.f*p[1][1] + 4.f*p[1][2] - p[1][3] + y*(3.f*(p[1][1] - p[1][2]) + p[1][3] - p[1][0])));
	v[2] = p[2][1] + 0.5f * y*(p[2][2] - p[2][0] + y*(2.f*p[2][0] - 5.f*p[2][1] + 4.f*p[2][2] - p[2][3] + y*(3.f*(p[2][1] - p[2][2]) + p[2][3] - p[2][0])));
	v[3] = p[3][1] + 0.5f * y*(p[3][2] - p[3][0] + y*(2.f*p[3][0] - 5.f*p[3][1] + 4.f*p[3][2] - p[3][3] + y*(3.f*(p[3][1] - p[3][2]) + p[3][3] - p[3][0])));
	return v[1] + 0.5f * x*(v[2] - v[0] + x*(2.f*v[0] - 5.f*v[1] + 4.f*v[2] - v[3] + x*(3.f*(v[1] - v[2]) + v[3] - v[0])));
}

void magnify(float *out, const float *in, int out_w, int out_h, int d, int in_w, int in_h, float factor) {
#ifdef _OPENMP
	int available_threads = com.max_thread - omp_get_num_threads();
#pragma omp parallel for schedule(static) collapse(2) num_threads(available_threads) if (available_threads > 1)
#endif
	for (int j = 0; j < out_h; j++) {
		for (int i = 0; i < out_w; i++) {
			float tmp[d];
			float x = i / factor - 1;
			float y = j / factor - 1;
			int ix = floor(x);
			int iy = floor(y);
			for (int c = 0; c < d; c++) {
				float block[4][4];
				for (int j = 0; j < 4; j++) {
					for (int i = 0; i < 4; i++) {
						block[i][j] = sample(in, in_w, in_h, d, ix + i, iy + j, c);
					}
				}
				tmp[c] = cubic(block, x - ix, y - iy);
				if (!(i < 0 || i >= out_w || j < 0 || j >= out_h || c < 0 || c >= d)) {
					out[(i+j*out_w)*d + c] = tmp[c];
				}
			}
		}
	}
}

// Convolution with a kernel proportional to exp(-r^2 / sigma^2), with circular boundaries
void gaussblur(float *y, float *x, int w, int h, float sigma) {
	const int radius = (int) ceilf(4.5f * sigma); // the kernel is below 2e-9 of its peak further away
	const int len = 2 * radius + 1;
	float *k = malloc(len * sizeof(float));
	float *tmp = malloc((size_t) w * h * sizeof(float));
	if (!k || !tmp) {
		PRINT_ALLOC_ERR;
		free(k);
		free(tmp);
		memmove(y, x, (size_t) w * h * sizeof(float));
		return;
	}
	double sum = 0.0;
	for (int i = 0; i < len; i++) {
		const double d = (i - radius) / (double) sigma;
		k[i] = exp(-d * d);
		sum += k[i];
	}
	for (int i = 0; i < len; i++)
		k[i] /= sum;

#ifdef _OPENMP
	int available_threads = com.max_thread - omp_get_num_threads();
#pragma omp parallel num_threads(available_threads) if (available_threads > 1)
#endif
	{
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
		for (int j = 0; j < h; j++) {
			float *out = tmp + (size_t) j * w;
			memset(out, 0, w * sizeof(float));
			for (int i = 0; i < len; i++) {
				const int row = (((j + i - radius) % h) + h) % h;
				const float *in = x + (size_t) row * w;
				const float c = k[i];
				for (int col = 0; col < w; col++)
					out[col] += c * in[col];
			}
		}
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
		for (int j = 0; j < h; j++) {
			const float *in = tmp + (size_t) j * w;
			float *out = y + (size_t) j * w;
			memset(out, 0, w * sizeof(float));
			for (int i = 0; i < len; i++) {
				// rotation of the row: out[col] += c * in[(col + shift) % w]
				const int shift = (((i - radius) % w) + w) % w;
				const float c = k[i];
				for (int col = 0; col < w - shift; col++)
					out[col] += c * in[col + shift];
				for (int col = w - shift; col < w; col++)
					out[col] += c * in[col + shift - w];
			}
		}
	}
	free(k);
	free(tmp);
}

// Returns a floating-point interpolated value between 4 pixels in a float* array.
float bilinear(float *x, int w, int h, float i, float j) {
	int ii = (int) i;
	int jj = (int) j;
	float (*xx)[w] = (void*)x;
	float a = xx[min(max(jj, 0), h - 1)][min(max(ii, 0), w - 1)];
	float b = xx[min(max(jj + 1, 0), h - 1)][min(max(ii, 0), w - 1)];
	float c = xx[min(max(jj, 0), h - 1)][min(max(ii + 1, 0), w - 1)];
	float d = xx[min(max(jj + 1, 0), h - 1)][min(max(ii + 1, 0), w - 1)];
	float xoff = i-ii;
	float yoff = j-jj;
	return (a * (1 - xoff) * (1 - yoff)) + (b * (1 - xoff) * yoff) + (c * xoff * (1 - yoff)) + (d * xoff * yoff);
}

// Returns a floating-point interpolated value between 4 pixels in a WORD* array.
// No scaling is done so the value is between 0.f and 65535.f
float bilinear_ushort(WORD *x, int w, int h, float i, float j) {
	int ii = (int) i;
	int jj = (int) j;
	WORD (*xx)[w] = (void*)x;
	float a = (float) xx[min(max(jj, 0), h - 1)][min(max(ii, 0), w - 1)];
	float b = (float) xx[min(max(jj + 1, 0), h - 1)][min(max(ii, 0), w - 1)];
	float c = (float) xx[min(max(jj, 0), h - 1)][min(max(ii + 1, 0), w - 1)];
	float d = (float) xx[min(max(jj + 1, 0), h - 1)][min(max(ii + 1, 0), w - 1)];
	float xoff = i-ii;
	float yoff = j-jj;
	return (a * (1 - xoff) * (1 - yoff)) + (b * (1 - xoff) * yoff) + (c * xoff * (1 - yoff)) + (d * xoff * yoff);
}

void shrink(float *out, float *in, int outw, int outh, int inw, int inh, float scale, float sigma) {
#ifdef _OPENMP
	int available_threads = com.max_thread - omp_get_num_threads();
#endif
	if (scale == -2) {
		g_assert(2*outw == inw && 2 * outh == inh);
		float (*y)[outw] = (void*)out;
		float (*x)[inw] = (void*)in;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(available_threads) if (available_threads > 1)
#endif
		for (int j = 0; j < outh; j++) {
#ifdef _OPENMP
#pragma omp simd
#endif
			for (int i = 0; i < outw; i++) {
				float g = x[2 * j][2 * i] + x[2 * j][2 * i + 1] + x[ 2 * j + 1][2 * i] + x[2 * j + 1][ 2 * i + 1];
				y[j][i] = g * 0.25f; // faster than dividing by 4
			}
		}
		return;
	}
	float xf = inw/(float)outw;
	float yf = inh/(float)outh;
	float blur_size = sigma * sqrtf((xf * yf - 1) / 3);
	float *gaussian = malloc(inw * inh * sizeof(float));
	if (outw < inw || outh < inh) {
		gaussblur(gaussian, in, inw, inh, blur_size);
	} else {
		memcpy(gaussian, in, inw * inh * sizeof(float));
	}
#ifdef _OPENMP
#pragma omp parallel for simd schedule(static,16) collapse(2) num_threads(available_threads) if (available_threads > 1)
#endif
	for (int j = 0; j < outh; j++) {
		for (int i = 0; i < outw; i++) {
			float x = xf * i;
			float y = yf * j;
			out[outw * j + i] = bilinear(gaussian, inw, inh, x, y);
		}
	}
	free(gaussian);
}

#ifdef __has_builtin
#if __has_builtin(__builtin_clz)
#define HAS_BUILTIN_CLZ 1
#else
#define HAS_BUILTIN_CLZ 0
#endif
#else
#define HAS_BUILTIN_CLZ 0
#endif

float half_to_float(const uint16_t val) {
	// Union for type conversion without undefined behavior
	union {
		uint32_t u;
		float f;
	} converter;

	// Extract the sign from the bits
	const uint32_t sign = (uint32_t)(val & 0x8000) << 16;
	// Extract the exponent from the bits
	const uint8_t exp16 = (val & 0x7c00) >> 10;
	// Extract the fraction from the bits
	uint16_t frac16 = val & 0x3ff;
	uint32_t exp32 = 0;

	if (exp16 == 0x1f) {
		exp32 = 0xff; // Infinity or NaN
	} else if (exp16 != 0) {
		exp32 = exp16 + 112; // Normal numbers
	} else {
		if (frac16 == 0) {
			// Zero
			converter.u = sign;
			return converter.f;
		}
		// Denormal number: normalize it
		uint8_t offset;
		#if HAS_BUILTIN_CLZ
		offset = __builtin_clz(frac16) - 21; // Offset correction for 32-bit __builtin_clz()
		#else
		// Portable alternative: Count leading zeros manually
		offset = 0;
		while ((frac16 & 0x400) == 0) {
			frac16 <<= 1;
			++offset;
		}
		#endif
		frac16 &= 0x3ff; // Mask off the implicit leading bit
		exp32 = 113 - offset;
	}
	uint32_t frac32 = (uint32_t)frac16 << 13;

	// Compose the final FP32 binary representation
	converter.u = sign | (exp32 << 23) | frac32;
	return converter.f;
}

int round_down_to_multiple(int value, int multiple) {
    if (value < 0) return 0;
    return (value / multiple) * multiple;
}

#define FROM_8BIT (USHRT_MAX / UCHAR_MAX)

gboolean fits_is_8bit(const fits *fit) {
	return fit->type == DATA_USHORT && fit->orig_bitpix == BYTE_IMG;
}

static size_t fits_samples(const fits *fit) {
	return (size_t)fit->naxes[0] * fit->naxes[1] * fit->naxes[2];
}

void display_limits_follow(gboolean was_8bit, gboolean is_8bit, WORD *lo, WORD *hi) {
	if (was_8bit && !is_8bit && *hi <= UCHAR_MAX) {
		*lo = min(*lo, UCHAR_MAX) * FROM_8BIT;
		*hi *= FROM_8BIT;
	} else if (!was_8bit && is_8bit) {
		*lo = (*lo + FROM_8BIT / 2) / FROM_8BIT;
		*hi = (*hi + FROM_8BIT / 2) / FROM_8BIT;
	}
}

void fits_limits_follow(fits *fit, gboolean was_8bit) {
	if (fit->keywords.hi)
		display_limits_follow(was_8bit, fits_is_8bit(fit), &fit->keywords.lo, &fit->keywords.hi);
}

void fits_widen_8bit(fits *fit) {
	if (!fits_is_8bit(fit) || !fit->data)
		return;
	const size_t n = fits_samples(fit);
	for (size_t i = 0; i < n; i++)
		fit->data[i] = truncate_to_WORD(fit->data[i] * FROM_8BIT);
	fit->bitpix = fit->orig_bitpix = USHORT_IMG;
	fits_limits_follow(fit, TRUE);
	full_stats_invalidation_from_fit(fit);
}

void fits_match_8bit(fits *fit, fits *operand) {
	if (fit->type != DATA_USHORT || operand->type != DATA_USHORT ||
			fits_is_8bit(fit) == fits_is_8bit(operand))
		return;
	fits_widen_8bit(fit);
	fits_widen_8bit(operand);
}

void fits_clip_8bit(fits *fit) {
	if (!fits_is_8bit(fit) || !fit->data)
		return;
	const size_t n = fits_samples(fit);
	for (size_t i = 0; i < n; i++)
		fit->data[i] = min(fit->data[i], UCHAR_MAX);
	invalidate_stats_from_fit(fit);
}

int change_precision(fits *fit, int bits) {
	const data_type type = bits == 16 ? DATA_USHORT : DATA_FLOAT;
	fits_widen_8bit(fit);
	if (fit->type == type)
		return 0;
	const size_t ndata = fit->naxes[0] * fit->naxes[1] * fit->naxes[2];
	void *data = type == DATA_USHORT ? (void *)float_buffer_to_ushort(fit->fdata, ndata) :
		(void *)ushort_buffer_to_float(fit->data, ndata);
	if (!data)
		return 1;
	fit_replace_buffer(fit, data, type);
	invalidate_stats_from_fit(fit);
	return 0;
}

static int precision_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	const struct precision_data *d = args->user;
	if (d->from) {	/* only the range, if the steps before have not changed it */
		fits_widen_8bit(fit);
		return 0;
	}
	return change_precision(fit, d->bits);
}

static gchar *precision_serialize(gconstpointer user) {
	GString *kv = nde_kv_start();
	const struct precision_data *d = user;
	nde_kv_add_int(kv, "bits", d->bits);
	if (d->from)
		nde_kv_add_int(kv, "from", d->from);
	return nde_kv_end(kv);
}

static gpointer precision_deserialize(const gchar *blob, int version) {
	if (version > op_desc_precision.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 bits, from = 0;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "bits", &bits));
	nde_kv_get_int(kv, "from", &from);
	g_hash_table_unref(kv);
	struct precision_data *d = calloc(1, sizeof *d);
	if (d) {
		d->destroy_fn = free;
		d->bits = (int)bits;
		d->from = (int)from;
	}
	return d;
}

static gchar *precision_check(gconstpointer user) {
	const int bits = ((const struct precision_data *)user)->bits;
	return bits == 16 || bits == 32 ? NULL : g_strdup(_("The precision must be 16 or 32 bits."));
}

const op_descriptor op_desc_precision = {
	.id = "arith.precision", .version = 1,
	.image_hook = precision_image_hook,
	.description = N_("Precision"),
	.mem_ratio = 1.0f,
	.serialize = precision_serialize, .deserialize = precision_deserialize,
	.check = precision_check,
};
