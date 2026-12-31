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
#include <float.h>
#include <math.h>

#include "algos/statistics.h"
#include "core/display_remap.h"
#include "core/fast_math.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril_log.h"
#include "filters/mtf.h"

/* ---------------------------------------------------------------------- *
 *  NDE serializers (flis-nde-sketch.md §11-§12).  Shared by the forward   *
 *  and inverse MTF descriptors — both take struct mtf_data.               *
 *                                                                         *
 *  Fields serialized: linked; the linked params (prefix p_); and when     *
 *  !linked the three per-channel uparams (u0_/u1_/u2_).  auto_display_     *
 *  compensation (adc) is kept for the versions that need the key; the     *
 *  pixels do not depend on the monitor any more.                          *
 *  Runtime context (fit/seq/seqEntry/is_preview) is skipped.              *
 * ---------------------------------------------------------------------- */

static void mtf_params_serialize(GString *kv, const char *prefix,
                                 const struct mtf_params *p) {
	char key[32];
	g_snprintf(key, sizeof key, "%smid", prefix);
	nde_kv_add_float(kv, key, p->midtones);
	g_snprintf(key, sizeof key, "%sshadows", prefix);
	nde_kv_add_float(kv, key, p->shadows);
	g_snprintf(key, sizeof key, "%shi", prefix);
	nde_kv_add_float(kv, key, p->highlights);
	g_snprintf(key, sizeof key, "%sdo_red", prefix);
	nde_kv_add_bool(kv, key, p->do_red);
	g_snprintf(key, sizeof key, "%sdo_green", prefix);
	nde_kv_add_bool(kv, key, p->do_green);
	g_snprintf(key, sizeof key, "%sdo_blue", prefix);
	nde_kv_add_bool(kv, key, p->do_blue);
}

/* Returns FALSE (leaving *p untouched) when any key is missing/unparsable. */
static gboolean mtf_params_deserialize(GHashTable *kv, const char *prefix,
                                       struct mtf_params *p) {
	char key[32];
	struct mtf_params r;
	g_snprintf(key, sizeof key, "%smid", prefix);
	if (!nde_kv_get_float(kv, key, &r.midtones)) return FALSE;
	g_snprintf(key, sizeof key, "%sshadows", prefix);
	if (!nde_kv_get_float(kv, key, &r.shadows)) return FALSE;
	g_snprintf(key, sizeof key, "%shi", prefix);
	if (!nde_kv_get_float(kv, key, &r.highlights)) return FALSE;
	g_snprintf(key, sizeof key, "%sdo_red", prefix);
	if (!nde_kv_get_bool(kv, key, &r.do_red)) return FALSE;
	g_snprintf(key, sizeof key, "%sdo_green", prefix);
	if (!nde_kv_get_bool(kv, key, &r.do_green)) return FALSE;
	g_snprintf(key, sizeof key, "%sdo_blue", prefix);
	if (!nde_kv_get_bool(kv, key, &r.do_blue)) return FALSE;
	*p = r;
	return TRUE;
}

static gchar *mtf_serialize(gconstpointer user) {
	const struct mtf_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "linked", d->linked);
	mtf_params_serialize(kv, "p_", &d->params);
	if (!d->linked) {
		mtf_params_serialize(kv, "u0_", &d->uparams[0]);
		mtf_params_serialize(kv, "u1_", &d->uparams[1]);
		mtf_params_serialize(kv, "u2_", &d->uparams[2]);
	}
	nde_kv_add_bool(kv, "adc", d->auto_display_compensation);
	if (d->automatic) {
		nde_kv_add_bool(kv, "auto_replay", TRUE);
		nde_kv_add_float(kv, "clipping", d->shadows_clipping);
		nde_kv_add_float(kv, "target_bg", d->target_bg);
	}
	return nde_kv_end(kv);
}

static gpointer mtf_deserialize(const gchar *blob, int version) {
	if (version > op_desc_mtf.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gboolean linked, adc;
	struct mtf_params params, uparams[3] = { { 0 } };
	NDE_KV_REQUIRE(kv, nde_kv_get_bool(kv, "linked", &linked) &&
	                   mtf_params_deserialize(kv, "p_", &params) &&
	                   nde_kv_get_bool(kv, "adc", &adc));
	if (!linked) {
		NDE_KV_REQUIRE(kv, mtf_params_deserialize(kv, "u0_", &uparams[0]) &&
		                   mtf_params_deserialize(kv, "u1_", &uparams[1]) &&
		                   mtf_params_deserialize(kv, "u2_", &uparams[2]));
	}
	struct mtf_data *d = create_mtf_data();
	if (d) {
		d->linked = linked;
		d->params = params;
		d->uparams[0] = uparams[0];
		d->uparams[1] = uparams[1];
		d->uparams[2] = uparams[2];
		d->auto_display_compensation = adc;
		nde_kv_get_bool(kv, "auto_replay", &d->automatic);
		if (d->automatic && !(nde_kv_get_float(kv, "clipping", &d->shadows_clipping) &&
				nde_kv_get_float(kv, "target_bg", &d->target_bg))) {
			destroy_mtf_data(d);
			d = NULL;
		}
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *mtf_check(gconstpointer user) {
	const struct mtf_data *d = user;
	if (d->automatic) {
		if (!isfinite(d->shadows_clipping))
			return g_strdup(_("The shadows clipping must be a finite number."));
		if (!(d->target_bg >= 0.f && d->target_bg <= 1.f))
			return g_strdup(_("The target background value must be in the [0, 1] range"));
		return NULL;
	}
	/* the channels of an unlinked stretch; those that a mono image has not are 0 */
	for (int c = 0; c < (d->linked ? 1 : 3); c++) {
		const struct mtf_params *p = d->linked ? &d->params : &d->uparams[c];
		if (!d->linked && p->midtones == 0.f && p->highlights == 0.f)
			continue;
		if (!(p->shadows >= 0.f && p->shadows < 1.f && p->midtones > 0.f && p->midtones < 1.f &&
				p->highlights > 0.f && p->highlights <= 1.f))
			return g_strdup(_("The shadows must be in the range [0, 1[, the midtones in ]0, 1[ and the highlights in ]0, 1]."));
	}
	return NULL;
}

/* Op descriptors — single source of truth for the MTF stretch ops.
 * process_mtf picks the forward/inverse descriptor via its `inverse` flag; the
 * autostretch / histogram sites share op_desc_mtf with a description override. */
const op_descriptor op_desc_mtf = {
	.id = "stretch.mtf", .version = 1,
	.image_hook = mtf_single_image_hook,
	.log_hook = mtf_log_hook,
	.description = N_("Midtones Transfer Function"),
	.mem_ratio = 1.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = mtf_serialize, .deserialize = mtf_deserialize,
	.check = mtf_check,
};

const op_descriptor op_desc_mtf_inverse = {
	.id = "stretch.mtf_inverse", .version = 1,
	.image_hook = invmtf_single_image_hook,
	.log_hook = invmtf_log_hook,
	.description = N_("Inverse Midtones Transfer Function"),
	.mem_ratio = 1.0f,
	.flags = OP_MASK_CAPABLE,
	.serialize = mtf_serialize, .deserialize = mtf_deserialize,
	.check = mtf_check,
};

void apply_linked_mtf_to_fits(fits *from, fits *to, struct mtf_params params, gboolean multithreaded) {

	const gboolean do_channel[3] = { params.do_red, params.do_green, params.do_blue };

	g_assert(from->naxes[2] == 1 || from->naxes[2] == 3);
	const size_t layersize = from->naxes[0] * from->naxes[1];
	g_assert(from->type == to->type);
#ifdef _OPENMP
	int threads = min(com.max_thread, 2); // not worth using many threads here
#endif
	if (from->type == DATA_USHORT) {
		float norm = (float)get_normalized_value(from);
		float invnorm = 1.0f / norm;
		// Set up a LUT
		WORD *lut = malloc((USHRT_MAX + 1) * sizeof(WORD));

		// This is only a small loop: 8 threads seems to be about as many as is worthwhile
		// because of the thread startup cost
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(threads) schedule(static) if (threads > 1)
#endif
		for (int i = 0 ; i <= USHRT_MAX ; i++) { // Fill LUT
			lut[i] = roundf_to_WORD(USHRT_MAX_SINGLE * MTFp(i * invnorm, params));
		}

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
		for (size_t j = 0; j < from->naxes[2] ; j++) {
			if (do_channel[j]) {
				WORD *tolayer = to->pdata[j], *fromlayer = from->pdata[j];
				for (size_t i = 0; i < layersize; i++) {
					tolayer[i] = lut[fromlayer[i]];
				}
			} else
				memcpy(to->pdata[j], from->pdata[j], layersize * sizeof(WORD));
		}
		free(lut);
	}
	else if (from->type == DATA_FLOAT) {
		float m = params.midtones, lo = params.shadows, hi = params.highlights;
		float inv_range = (hi > lo) ? 1.f / (hi - lo) : 1.f;
		float m_minus_1 = m - 1.f;
		float two_m_minus_1 = 2.f * m - 1.f;
		for (size_t j = 0; j < from->naxes[2]; j++) {
			if (do_channel[j]) {
				float *tolayer = to->fpdata[j], *fromlayer = from->fpdata[j];
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
				for (size_t i = 0; i < layersize; i++) {
					float xp = clamp01f((fromlayer[i] - lo) * inv_range);
					tolayer[i] = (m_minus_1 * xp) / (two_m_minus_1 * xp - m);
				}
			} else
				memcpy(to->fpdata[j], from->fpdata[j], layersize * sizeof(float));
		}
	}
	else return;

	invalidate_stats_from_fit(to);
}

// In the general case this cannot return the inverse of MTF() because MTF() may clip.
// However when autostretch parameters are used the amount of clipping is negligible
// and this pseudoinverse gives a good approximation.
float MTF_pseudoinverse(float y, struct mtf_params params) {
	return ((((params.shadows + params.highlights) * params.midtones
			- params.shadows) * y - params.shadows * params.midtones
			+ params.shadows)
			/ ((2 * params.midtones - 1) * y - params.midtones + 1));
}

float MTF(float x, float m, float lo, float hi) {
	if (x <= lo)
		return 0.f;
	if (x >= hi)
		return 1.f;

	float xp = (x - lo) / (hi - lo);

	return ((m - 1.f) * xp) / (((2.f * m - 1.f) * xp) - m);
}

float MTFp(float x, struct mtf_params params) {
	return MTF(x, params.midtones, params.shadows, params.highlights);
}

void apply_linked_pseudoinverse_mtf_to_fits(fits *from, fits *to, struct mtf_params params, gboolean multithreaded) {
// This is for use in reversing an MTF pre-stretch applied to linear images.
// It does not support selected channels.
	g_assert(from->naxes[2] == 1 || from->naxes[2] == 3);
	const size_t layersize = from->naxes[0] * from->naxes[1];
	g_assert(from->type == to->type);

	const gboolean do_channel[3] = { params.do_red, params.do_green, params.do_blue };
#ifdef _OPENMP
	int threads = min(com.max_thread, 2); // not worth using many threads here
#endif
	siril_log_message(_("Applying inverse MTF with values %f, %f, %f\n"),
			params.shadows, params.midtones, params.highlights);
	if (from->type == DATA_USHORT) {
		float norm = (float)get_normalized_value(from);
		float invnorm = 1.0f / norm;
		// Set up a LUT
		WORD *lut = malloc((USHRT_MAX + 1) * sizeof(WORD));
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if(multithreaded)
#endif
		for (int i = 0 ; i <= USHRT_MAX ; i++) { // Fill LUT
			lut[i] = roundf_to_WORD(USHRT_MAX_SINGLE * MTF_pseudoinverse(i * invnorm, params));
		}
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
		for (size_t j = 0; j < from->naxes[2] ; j++) {
			if (do_channel[j]) {
				for (size_t i = 0; i < layersize; i++) {
					to->pdata[j][i] = lut[from->pdata[j][i]];
				}
			} else
				memcpy(to->pdata[j], from->pdata[j], layersize * sizeof(WORD));
		}
		free(lut);
	}
	else if (from->type == DATA_FLOAT) {
		float A = (params.shadows + params.highlights) * params.midtones - params.shadows;
		float B_c = params.shadows * (1.f - params.midtones);
		float C = 2.f * params.midtones - 1.f;
		float D = 1.f - params.midtones;
		for (size_t j = 0; j < from->naxes[2]; j++) {
			if (do_channel[j]) {
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
				for (size_t i = 0; i < layersize; i++) {
					float y = from->fpdata[j][i];
					to->fpdata[j][i] = (A * y + B_c) / (C * y + D);
				}
			} else
				memcpy(to->fpdata[j], from->fpdata[j], layersize * sizeof(float));
		}
	}
	else return;

	invalidate_stats_from_fit(to);
}

void apply_unlinked_pseudoinverse_mtf_to_fits(fits *from, fits *to, struct mtf_params *params, gboolean multithreaded) {
	// This is for use in reversing an MTF pre-stretch applied to linear images.
	// It does not support selected channels.
	g_assert(from->naxes[2] == 1 || from->naxes[2] == 3);
	const size_t layersize = from->naxes[0] * from->naxes[1];
	g_assert(from->type == to->type);
#ifdef _OPENMP
	int threads = min(com.max_thread, 2); // not worth using many threads here
#endif

	// Log the parameters for each channel
	if (from->naxes[2] == 3) {
		siril_log_debug("Applying inverse MTF with values:\n"
				"  Red:   %f, %f, %f\n"
				"  Green: %f, %f, %f\n"
				"  Blue:  %f, %f, %f\n",
				params[0].shadows, params[0].midtones, params[0].highlights,
				params[1].shadows, params[1].midtones, params[1].highlights,
				params[2].shadows, params[2].midtones, params[2].highlights);
	} else {
		siril_log_debug("Applying inverse MTF with values %f, %f, %f\n",
				params[0].shadows, params[0].midtones, params[0].highlights);
	}

	if (from->type == DATA_USHORT) {
		float norm = (float)get_normalized_value(from);
		float invnorm = 1.0f / norm;

		// Set up a LUT for each channel
		WORD **lut = malloc(from->naxes[2] * sizeof(WORD*));
		for (size_t j = 0; j < from->naxes[2]; j++) {
			lut[j] = malloc((USHRT_MAX + 1) * sizeof(WORD));
		}

		// Fill the LUTs
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if(multithreaded)
#endif
		for (size_t j = 0; j < from->naxes[2]; j++) {
			const gboolean do_channel = (j == 0) ? params[j].do_red :
			                            (j == 1) ? params[j].do_green :
			                                       params[j].do_blue;
			if (do_channel) {
				for (int i = 0; i <= USHRT_MAX; i++) {
					lut[j][i] = roundf_to_WORD(USHRT_MAX_SINGLE * MTF_pseudoinverse(i * invnorm, params[j]));
				}
			}
		}

		// Apply the LUTs
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
		for (size_t j = 0; j < from->naxes[2]; j++) {
			const gboolean do_channel = (j == 0) ? params[j].do_red :
			                            (j == 1) ? params[j].do_green :
			                                       params[j].do_blue;
			if (do_channel) {
				for (size_t i = 0; i < layersize; i++) {
					to->pdata[j][i] = lut[j][from->pdata[j][i]];
				}
			} else {
				memcpy(to->pdata[j], from->pdata[j], layersize * sizeof(WORD));
			}
		}

		// Free the LUTs
		for (size_t j = 0; j < from->naxes[2]; j++) {
			free(lut[j]);
		}
		free(lut);
	}
	else if (from->type == DATA_FLOAT) {
		for (size_t j = 0; j < from->naxes[2]; j++) {
			const gboolean do_chan = (j == 0) ? params[j].do_red :
			                         (j == 1) ? params[j].do_green :
			                                    params[j].do_blue;
			if (do_chan) {
				float A = (params[j].shadows + params[j].highlights) * params[j].midtones - params[j].shadows;
				float B_c = params[j].shadows * (1.f - params[j].midtones);
				float C = 2.f * params[j].midtones - 1.f;
				float D = 1.f - params[j].midtones;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static) if(multithreaded)
#endif
				for (size_t i = 0; i < layersize; i++) {
					float y = from->fpdata[j][i];
					to->fpdata[j][i] = (A * y + B_c) / (C * y + D);
				}
			} else {
				memcpy(to->fpdata[j], from->fpdata[j], layersize * sizeof(float));
			}
		}
	}
	else return;
	invalidate_stats_from_fit(to);
}

/* The MTF divides by 0 at an end of the range if the midtones are 0 or 1, which
 * they are if the clipping reaches the median. */
static float usable_midtones(float m) {
	if (!(m > 1e-30f))
		return 1e-30f;
	return m < 1.f ? m : 1.f - FLT_EPSILON;
}

/* Autostretch parameters from the median and MAD of each channel, both relative
 * to the range of the data.  Linked: one result for all channels. */
static void linked_midtones_balance(int nb_channels, const float *median, const float *mad_in,
		float shadows_clipping, float target_bg, struct mtf_params *result) {
	float c0 = 0.f, c1 = 0.f, m = 0.f;
	int invertedChannels = 0;
	for (int i = 0; i < nb_channels; i++)
		if (median[i] > 0.5f)
			++invertedChannels;

	for (int i = 0; i < nb_channels; ++i) {
		/* this is a guard to avoid breakdown point */
		const float mad = mad_in[i] == 0.f ? 0.001f : mad_in[i] * (float)MAD_NORM;
		m += median[i];
		c0 += median[i] + shadows_clipping * mad;
		c1 += median[i] - shadows_clipping * mad;
	}
	if (invertedChannels < nb_channels) {
		c0 /= (float) nb_channels;
		if (c0 < 0.f) c0 = 0.f;
		float m2 = m / (float) nb_channels - c0;
		result->shadows = c0;
		result->midtones = usable_midtones(MTF(m2, target_bg, 0.f, 1.f));
		result->highlights = 1.0f;

		siril_log_debug("autostretch: (%f, %f, %f)\n",
				result->shadows, result->midtones, result->highlights);
	} else {
		c1 /= (float) nb_channels;
		if (c1 > 1.f) c1 = 1.f;
		float m2 = c1 - m / (float) nb_channels;
		result->midtones = usable_midtones(1.f - MTF(m2, target_bg, 0.f, 1.f));
		result->shadows = 0.f;
		result->highlights = c1;
	}
}

static void unlinked_midtones_balance(int nb_channels, const float *median, const float *mad_in,
		float shadows_clipping, float target_bg, struct mtf_params *results) {
	int invertedChannels = 0;
	for (int i = 0; i < nb_channels; i++)
		if (median[i] > 0.5f)
			++invertedChannels;

	for (int i = 0; i < nb_channels; ++i) {
		/* this is a guard to avoid breakdown point */
		const float mad = mad_in[i] == 0.f ? 0.001f : mad_in[i] * (float)MAD_NORM;
		if (invertedChannels < nb_channels) {
			float c0 = median[i] + shadows_clipping * mad;
			if (c0 < 0.f) c0 = 0.f;
			float m2 = median[i] - c0;
			results[i].midtones = usable_midtones(MTF(m2, target_bg, 0.f, 1.f));
			results[i].shadows = c0;
			results[i].highlights = 1.0;
		} else {
			float c1 = median[i] - shadows_clipping * mad;
			if (c1 > 1.f) c1 = 1.f;
			float m2 = c1 - median[i];
			results[i].midtones = usable_midtones(1.f - MTF(m2, target_bg, 0.f, 1.f));
			results[i].shadows = 0.f;
			results[i].highlights = c1;
		}
		siril_log_debug("autostretch for channel %d: (%f, %f, %f)\n", i,
				results[i].shadows, results[i].midtones, results[i].highlights);
	}
}

/* Has the channel a value that the statistics count? */
static gboolean has_values(const fits *fit, int channel) {
	const size_t n = (size_t)fit->rx * fit->ry;
	for (size_t i = 0; i < n; i++)
		if (fit->type == DATA_FLOAT ? fit->fpdata[channel][i] != 0.f && !isnan(fit->fpdata[channel][i])
				: fit->pdata[channel][i] != 0)
			return TRUE;
	return FALSE;
}

/* Median and MAD of all channels from the statistics of the image, which are
 * computed if they are not known yet.  Returns 0, MTF_NO_VALUES or MTF_NO_MEMORY. */
static int medians_from_stats(fits *fit, float *median, float *mad) {
	imstats *stat[3];
	const int nb_channels = (int)fit->naxes[2];
	int retval = compute_all_channels_statistics_single_image(fit,
			STATS_BASIC | STATS_MAD, MULTI_THREADED, stat);
	for (int i = 0; i < nb_channels; i++) {
		if (!stat[i])
			continue;
		if (!retval) {
			const float normValue = (float)stat[i]->normValue;
			median[i] = (float) stat[i]->median / normValue;
			mad[i] = (float) stat[i]->mad / normValue;
		}
		free_stats(stat[i]);
	}
	if (!retval)
		return 0;
	for (int i = 0; i < nb_channels; i++)
		if (!has_values(fit, i))
			return MTF_NO_VALUES;
	return MTF_NO_MEMORY;
}

static void default_mtf_params(struct mtf_params *result) {
	result->shadows = 0.0f;
	result->midtones = 0.2f;
	result->highlights = 1.0f;
}

int find_linked_midtones_balance(fits *fit, float shadows_clipping, float target_bg, struct mtf_params *result) {
	float median[3], mad[3];
	const int failed = medians_from_stats(fit, median, mad);
	if (failed) {
		default_mtf_params(result);
		return failed;
	}
	linked_midtones_balance((int)fit->naxes[2], median, mad, shadows_clipping, target_bg, result);
	return 0;
}

int find_midtones_balance_for_display(fits *fit, gboolean linked, float shadows_clipping,
		float target_bg, struct mtf_params *results) {
	const int nb_channels = (int)fit->naxes[2];
	float median[3], mad[3];
	for (int i = 0; i < nb_channels; i++) {
		imstats *stat = get_stats_of_fit(fit, i);
		const gboolean known = stat && stat->median != NULL_STATS && stat->mad != NULL_STATS;
		free_stats(stat);
		if (known
				|| !display_median_and_mad(fit, i, com.max_thread, &median[i], &mad[i]))
			return linked
				? find_linked_midtones_balance(fit, shadows_clipping, target_bg, results)
				: find_unlinked_midtones_balance(fit, shadows_clipping, target_bg, results);
	}
	if (linked)
		linked_midtones_balance(nb_channels, median, mad, shadows_clipping, target_bg, results);
	else unlinked_midtones_balance(nb_channels, median, mad, shadows_clipping, target_bg, results);
	return 0;
}

int find_linked_midtones_balance_default(fits *fit, struct mtf_params *result) {
	return find_linked_midtones_balance(fit,
			AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, result);
}

void apply_unlinked_mtf_to_fits(fits *from, fits *to, struct mtf_params *params) {
	int threads = com.max_thread;
	g_assert(from->naxes[2] == 1 || from->naxes[2] == 3);
	const size_t ndata = from->naxes[0] * from->naxes[1];
	g_assert(from->type == to->type);

	if (from->type == DATA_USHORT) {
		float norm = (float)get_normalized_value(from);
		float invnorm = 1.0f / norm;
		// Set up a LUT
		WORD *lut = malloc((USHRT_MAX + 1) * sizeof(WORD));

		for (int chan = 0; chan < (int)from->naxes[2]; chan++) {
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(threads) schedule(static) if (threads > 1)
#endif
			for (int i = 0 ; i <= USHRT_MAX ; i++) { // Fill LUT
				lut[i] = roundf_to_WORD(USHRT_MAX_SINGLE * MTFp(i * invnorm, params[chan]));
			}
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static)
#endif
			for (size_t i = 0; i < ndata; i++) {
				to->pdata[chan][i] = lut[from->pdata[chan][i]];
			}
		}
		free(lut);
	}
	else if (from->type == DATA_FLOAT) {
		for (int chan = 0; chan < (int)from->naxes[2]; chan++) {
			float m = params[chan].midtones, lo = params[chan].shadows, hi = params[chan].highlights;
			float inv_range = (hi > lo) ? 1.f / (hi - lo) : 1.f;
			float m_minus_1 = m - 1.f;
			float two_m_minus_1 = 2.f * m - 1.f;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static) if (threads > 1)
#endif
			for (size_t i = 0; i < ndata; i++) {
				float xp = clamp01f((from->fpdata[chan][i] - lo) * inv_range);
				to->fpdata[chan][i] = (m_minus_1 * xp) / (two_m_minus_1 * xp - m);
			}
		}
	}
	else return;
	invalidate_stats_from_fit(to);
}

int find_unlinked_midtones_balance(fits *fit, float shadows_clipping, float target_bg, struct mtf_params *results) {
	float median[3], mad[3];
	const int failed = medians_from_stats(fit, median, mad);
	if (failed) {
		for (int i = 0; i < fit->naxes[2]; ++i)
			default_mtf_params(&results[i]);
		return failed;
	}
	unlinked_midtones_balance((int)fit->naxes[2], median, mad, shadows_clipping, target_bg, results);
	return 0;
}

int find_unlinked_midtones_balance_default(fits *fit, struct mtf_params *results) {
	return find_unlinked_midtones_balance(fit,
			AS_DEFAULT_SHADOWS_CLIPPING, AS_DEFAULT_TARGET_BACKGROUND, results);
}

/* ── MTF data lifecycle (moved from gui/histogram.c) ───────────────────── */

struct mtf_data *create_mtf_data(void) {
	struct mtf_data *data = calloc(1, sizeof(struct mtf_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	data->linked     = TRUE;
	data->destroy_fn = destroy_mtf_data;
	return data;
}

void destroy_mtf_data(void *args) {
	if (!args) return;
	struct mtf_data *data = (struct mtf_data *)args;
	free(data->seqEntry);
	free(data);
}

/* ── MTF processing hooks (moved from gui/histogram.c) ─────────────────── */

gchar *generate_mtf_log_message(const struct mtf_data *data,
		log_hook_detail detail) {
	gchar *log_string = NULL;
	if (!data->linked) {
		if (detail == SUMMARY) {
			float mid = (data->uparams[0].midtones + data->uparams[1].midtones + data->uparams[2].midtones) / 3.f;
			float sh  = (data->uparams[0].shadows   + data->uparams[1].shadows   + data->uparams[2].shadows  ) / 3.f;
			float hi  = (data->uparams[0].highlights + data->uparams[1].highlights + data->uparams[2].highlights) / 3.f;
			log_string = g_strdup_printf(_("Unlinked MTF stretch (lo=%.6f, mid=%.6f, hi=%.6f)"), sh, mid, hi);
		} else {
			log_string = g_strdup_printf(
				_("Unlinked MTF stretch (Ch 0: lo=%.6f, mid=%.6f, hi=%.6f; "
				  "Ch 1: lo=%.6f, mid=%.6f, hi=%.6f; "
				  "Ch 2: lo=%.6f, mid=%.6f, hi=%.6f)"),
				data->uparams[0].shadows, data->uparams[0].midtones, data->uparams[0].highlights,
				data->uparams[1].shadows, data->uparams[1].midtones, data->uparams[1].highlights,
				data->uparams[2].shadows, data->uparams[2].midtones, data->uparams[2].highlights);
		}
	} else {
		log_string = g_strdup_printf(_("Linked MTF stretch (mid=%.6f, lo=%.6f, hi=%.6f)"),
			data->params.midtones, data->params.shadows, data->params.highlights);
	}
	return log_string;
}

gchar *mtf_log_hook(gpointer p, log_hook_detail detail) {
	return generate_mtf_log_message((struct mtf_data *)p, detail);
}

gchar *invmtf_log_hook(gpointer p, log_hook_detail detail) {
	struct mtf_data *data = (struct mtf_data *)p;
	return g_strdup_printf(_("Inverse MTF stretch (lo=%.6f, mid=%.6f, hi=%.6f)"),
		data->params.shadows, data->params.midtones, data->params.highlights);
}

int mtf_calculate_automatic(struct mtf_data *data, fits *fit) {
	int retval;
	if (data->linked) {
		retval = find_linked_midtones_balance(fit, data->shadows_clipping, data->target_bg, &data->params);
		data->params.do_red = data->params.do_green = data->params.do_blue = TRUE;
	} else {
		retval = find_unlinked_midtones_balance(fit, data->shadows_clipping, data->target_bg, data->uparams);
		for (int c = 0; c < 3; c++)
			data->uparams[c].do_red = data->uparams[c].do_green = data->uparams[c].do_blue = TRUE;
	}
	return retval == MTF_NO_MEMORY;
}

int mtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	(void)threads;
	struct mtf_data *data = (struct mtf_data *)args->user;
	if (!data) return 1;
	if (data->automatic && args->nde_replay && mtf_calculate_automatic(data, fit))
		return 1;
	if (data->linked)
		apply_linked_mtf_to_fits(fit, fit, data->params, TRUE);
	else
		apply_unlinked_mtf_to_fits(fit, fit, data->uparams);
	return 0;
}

int invmtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	(void)threads;
	struct mtf_data *data = (struct mtf_data *)args->user;
	if (!data) return 1;
	apply_linked_pseudoinverse_mtf_to_fits(fit, fit, data->params, TRUE);
	return 0;
}

static int mtf_image_hook(struct generic_seq_args *args, int o, int i, fits *fit,
		rectangle *_, int threads) {
	struct mtf_data *m_args = (struct mtf_data*) args->user;
	apply_linked_mtf_to_fits(fit, fit, m_args->params, FALSE);
	return 0;
}

static int mtf_finalize_hook(struct generic_seq_args *args) {
	struct mtf_data *data = (struct mtf_data *) args->user;
	int retval = seq_finalize_hook(args);
	free(data);
	return retval;
}

void apply_mtf_to_sequence(struct mtf_data *mtf_args) {
	struct generic_seq_args *args = create_default_seqargs(mtf_args->seq);
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = mtf_args->seq->selnum;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = mtf_finalize_hook;
	args->image_hook = mtf_image_hook;
	args->stop_on_error = FALSE;
	args->description = _("Midtone Transfer Function");
	args->has_output = TRUE;
	args->new_seq_prefix = strdup(mtf_args->seqEntry);
	args->load_new_sequence = TRUE;
	args->user = mtf_args;

	mtf_args->fit = NULL;	// not used here

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(mtf_args->seqEntry);
		free(mtf_args);
		free_generic_seq_args(args, TRUE);
	}
}
