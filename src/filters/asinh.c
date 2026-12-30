/*
 * Refactored asinh stretch using generic_image_worker — processing only.
 * GUI callbacks and dialog logic live in src/gui/asinh.c.
 */

#include <math.h>

#include "algos/statistics.h"
#include "core/fast_math.h"
#include "core/arithm.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "filters/asinh.h"

/* NDE serializers (flis-nde-sketch.md §11-§12).  asinh_image_hook reads
 * beta, offset, human_luminance, clip_mode — all serialized.  The
 * construction sites leave destroy_fn NULL (POD, framework free-fallback);
 * the deserializer sets destroy_fn = free (behaviourally identical). */
static gchar *asinh_serialize(gconstpointer user) {
	const asinh_params *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "beta", p->beta);
	nde_kv_add_float(kv, "offset", p->offset);
	nde_kv_add_bool(kv, "human", p->human_luminance);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "clip_mode", p->clip_mode);
	return nde_kv_end(kv);
}

static gpointer asinh_deserialize(const gchar *blob, int version) {
	if (version > op_desc_asinh.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float beta, offset;
	gboolean human;
	gint64 clip_mode;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "beta", &beta) &&
	                   nde_kv_get_float(kv, "offset", &offset) &&
	                   nde_kv_get_bool(kv, "human", &human) &&
	                   nde_kv_get_int(kv, "clip_mode", &clip_mode));
	asinh_params *p = calloc(1, sizeof(asinh_params));
	if (p) {
		p->destroy_fn = free;
		p->beta = beta;
		p->offset = offset;
		p->human_luminance = human;
		p->clip_mode = (clip_mode_t)clip_mode;
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *asinh_check(gconstpointer user) {
	const asinh_params *d = user;
	if (!(d->beta >= 0.f) || !isfinite(d->beta))
		return g_strdup(_("The stretch must not be negative."));
	if (!(fabsf(d->offset) <= 1.f))
		return g_strdup(_("The black point must be from -1 to 1."));
	if (d->clip_mode < CLIP || d->clip_mode > RESCALEGLOBAL)
		return g_strdup(_("Unknown clip mode."));
	return NULL;
}

/* Op descriptor — single source of truth for this operation (op_descriptor.h) */
const op_descriptor op_desc_asinh = {
	.id = "stretch.asinh", .version = 1,
	.image_hook = asinh_image_hook,
	.log_hook = asinh_log_hook,
	.description = N_("Asinh stretch"),
	.mem_ratio = 1.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = asinh_serialize, .deserialize = asinh_deserialize,
	.check = asinh_check,
};

/* The actual asinh processing hook */
int asinh_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	asinh_params *params = (asinh_params *)args->user;
	if (!params)
		return 1;

	return asinhlut(fit, params->beta, params->offset, params->human_luminance, params->clip_mode);
}

gchar *asinh_log_hook(gpointer p, log_hook_detail detail) {
	asinh_params *params = (asinh_params*) p;
	gchar *message = g_strdup_printf(_("Asinh Transformation: (stretch=%6.1f, bp=%7.5f)"),
				params->beta, params->offset);
	return message;
}

/* Pixels are processed in blocks that fit in the L1 cache, through simple loops
 * that the compiler can vectorize. */
#define ASINH_BLOCK 1024

/* Gain that stretches luminance values x >= 0 */
static void asinh_gain_block(const float *x, float *k, int n, float beta, float asinh_beta) {
	if (beta == 0.f) {
#pragma omp simd
		for (int i = 0; i < n; i++)
			k[i] = x[i] == 0.f ? 0.f : 1.f;
	} else {
#pragma omp simd
		for (int i = 0; i < n; i++) {
			const float gain = fast_asinhf(beta * x[i]) / (x[i] * asinh_beta);
			k[i] = x[i] == 0.f ? 0.f : gain;
		}
	}
}

/* Read a block of a channel with the offset subtracted */
static void asinh_load_block(const fits *fit, int chan, size_t start, float *out, int n,
		float invnorm, float offset, float inv_1moffset) {
	if (fit->type == DATA_USHORT) {
		const WORD *in = fit->pdata[chan] + start;
#pragma omp simd
		for (int i = 0; i < n; i++)
			out[i] = fast_maxf((in[i] * invnorm - offset) * inv_1moffset, 0.f);
	} else {
		const float *in = fit->fpdata[chan] + start;
#pragma omp simd
		for (int i = 0; i < n; i++)
			out[i] = fast_maxf((in[i] - offset) * inv_1moffset, 0.f);
	}
}

/* Write a block of a channel */
static void asinh_store_block(fits *fit, int chan, size_t start, const float *in, int n, float norm) {
	if (fit->type == DATA_USHORT) {
		WORD *out = fit->pdata[chan] + start;
#pragma omp simd
		for (int i = 0; i < n; i++)
			out[i] = roundf_to_WORD(in[i] * norm);
	} else {
		memcpy(fit->fpdata[chan] + start, in, n * sizeof(float));
	}
}

int asinhlut(fits *fit, float beta, float offset, gboolean human_luminance, clip_mode_t clip_mode) {
	if (fit->type != DATA_USHORT && fit->type != DATA_FLOAT)
		return 1;
	const gboolean is_ushort = fit->type == DATA_USHORT;
	const float norm = is_ushort ? (float) get_normalized_value(fit) : 1.f;
	const float invnorm = 1.0f / norm;
	const float asinh_beta = asinhf(beta);
	const float third = is_ushort ? 1.f / 3.f : 0.3333f;
	const float factor_red = human_luminance ? 0.2126f : third;
	const float factor_green = human_luminance ? 0.7152f : third;
	const float factor_blue = human_luminance ? 0.0722f : third;
	const float inv_1moffset = 1.f / (1.f - offset);
	const size_t npixels = fit->naxes[0] * fit->naxes[1];
	const int nchans = fit->naxes[2] > 1 ? 3 : 1;

	const gboolean do_channel[3] = { TRUE, TRUE, TRUE };
	const gboolean blend = clip_mode == RGBBLEND && nchans == 3;

	// The global rescaling needs a first pass to find the maximum
	const int passes = (clip_mode == RESCALEGLOBAL && nchans == 3) ? 2 : 1;
	float globalmax = -FLT_MAX;
	float inv_globalmax = 1.f;

	for (int pass = 0; pass < passes; pass++) {
		const gboolean find_max = passes == 2 && pass == 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) reduction(max:globalmax)
#endif
		for (size_t start = 0; start < npixels; start += ASINH_BLOCK) {
			const int n = (int) min((size_t) ASINH_BLOCK, npixels - start);
			float prime[3][ASINH_BLOCK], x[ASINH_BLOCK], k[ASINH_BLOCK];
			for (int chan = 0; chan < nchans; chan++)
				asinh_load_block(fit, chan, start, prime[chan], n, invnorm, offset, inv_1moffset);
			if (blend) {
				/* the blend needs channels that stretch to 1 at most */
				for (int chan = 0; chan < 3; chan++) {
#pragma omp simd
					for (int i = 0; i < n; i++)
						prime[chan][i] = fast_minf(prime[chan][i], 1.f);
				}
			}
			if (nchans == 3) {
#pragma omp simd
				for (int i = 0; i < n; i++)
					x[i] = factor_red * prime[0][i] + factor_green * prime[1][i] + factor_blue * prime[2][i];
				asinh_gain_block(x, k, n, beta, asinh_beta);
			} else {
				asinh_gain_block(prime[0], k, n, beta, asinh_beta);
			}

			if (find_max) {
#pragma omp simd
				for (int i = 0; i < n; i++)
					x[i] = fast_minf(fast_maxf(prime[0][i] * k[i],
					                 fast_maxf(prime[1][i] * k[i], prime[2][i] * k[i])), 1.f);
				for (int i = 0; i < n; i++)
					globalmax = fast_maxf(x[i], globalmax);
				continue;
			}

			if (clip_mode == RESCALE && nchans == 3) {
#pragma omp simd
				for (int i = 0; i < n; i++) {
					const float m = fast_maxf(prime[0][i] * k[i],
					                fast_maxf(prime[1][i] * k[i], prime[2][i] * k[i]));
					k[i] = m > 1.f ? k[i] / m : k[i];
				}
			}
			gboolean blend_block = blend;
			if (blend) {
				/* the blend only changes pixels with a stretched channel
				 * above 1: without any, it is the same as clipping */
#pragma omp simd
				for (int i = 0; i < n; i++)
					x[i] = fast_maxf(prime[0][i] * k[i], fast_maxf(prime[1][i] * k[i], prime[2][i] * k[i]));
				float m = 0.f;
				for (int i = 0; i < n; i++)
					m = fast_maxf(x[i], m);
				blend_block = m > 1.f;
			}
			if (blend_block) {
				/* Where the stretch of the luminance takes a channel above 1,
				 * mix it with the stretch of the separate channels so that the
				 * largest one is 1. */
				float tf[3][ASINH_BLOCK];
				for (int chan = 0; chan < 3; chan++) {
					asinh_gain_block(prime[chan], tf[chan], n, beta, asinh_beta);
#pragma omp simd
					for (int i = 0; i < n; i++)
						tf[chan][i] *= prime[chan][i];
				}
#pragma omp simd
				for (int i = 0; i < n; i++) {
					const blend_data data = {
						.sf = { prime[0][i] * k[i], prime[1][i] * k[i], prime[2][i] * k[i] },
						.tf = { tf[0][i], tf[1][i], tf[2][i] },
						.do_channel = do_channel
					};
					rgbblend(&data, &prime[0][i], &prime[1][i], &prime[2][i], 1.f);
					k[i] = 1.f;
				}
			}
			for (int chan = 0; chan < nchans; chan++) {
#pragma omp simd
				for (int i = 0; i < n; i++)
					prime[chan][i] = fast_minf(prime[chan][i] * k[i], 1.f) * inv_globalmax;
				asinh_store_block(fit, chan, start, prime[chan], n, norm);
			}
		}
		if (find_max)
			inv_globalmax = 1.f / fast_maxf(globalmax, FLT_MIN);
	}
	invalidate_stats_from_fit(fit);
	return 0;
}

int command_asinh(fits *fit, float beta, float offset, gboolean human_luminance, clip_mode_t clipmode) {
	return asinhlut(fit, beta, offset, human_luminance, clipmode);
}
