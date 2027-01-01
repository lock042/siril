/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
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

/* ** Reduces Banding in Canon DSLR images. **
 * This code originates from CanonBandingReduction.js v0.9.1, a script
 * of PixInsight, originally written by Georg Viehoever and
 * distributed under the terms of the GNU General Public License
 */

#include <float.h>
#include <string.h>

#include <gsl/gsl_statistics.h>

#include "algos/sorting.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "filters/banding.h"
#include "io/image_format_fits.h"
#include "io/sequence.h"
#include "opencv/opencv.h"

/* NDE serializers for filters.banding.  BandingEngine reads sigma, amount,
 * protect_highlights and vertical (kv key "applyRotation", kept for
 * compatibility with existing history); seq/seqEntry/fit are runtime context
 * and are skipped. */
static gchar *banding_serialize(gconstpointer user) {
	const struct banding_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_double(kv, "sigma", d->sigma);
	nde_kv_add_double(kv, "amount", d->amount);
	nde_kv_add_bool(kv, "protect_highlights", d->protect_highlights);
	nde_kv_add_bool(kv, "applyRotation", d->vertical);
	return nde_kv_end(kv);
}

static gpointer banding_deserialize(const gchar *blob, int version) {
	if (version > op_desc_banding.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	double sigma, amount;
	gboolean protect_highlights, vertical;
	NDE_KV_REQUIRE(kv, nde_kv_get_double(kv, "sigma", &sigma) &&
	                   nde_kv_get_double(kv, "amount", &amount) &&
	                   nde_kv_get_bool(kv, "protect_highlights", &protect_highlights) &&
	                   nde_kv_get_bool(kv, "applyRotation", &vertical));
	struct banding_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		/* v1 stored 1/k (the engine computed reject = bg + sigma^-1 * MAD);
		 * v2 stores the rejection factor k directly. */
		d->sigma = (version < 2 && sigma != 0.0) ? 1.0 / sigma : sigma;
		d->amount = amount;
		d->protect_highlights = protect_highlights;
		d->vertical = vertical;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *banding_check(gconstpointer user) {
	const struct banding_data *d = user;
	if (!(d->amount > 0.0 && d->amount <= 4.0))
		return g_strdup(_("Amount value must be in the ]0, 4] range."));
	if (!(d->sigma >= 0.0 && d->sigma <= 5.0))
		return g_strdup(_("sigma value must be in the [0, 5] range, 0 for disabled."));
	return NULL;
}

/* Op descriptor — single source of truth for this operation (op_descriptor.h) */
const op_descriptor op_desc_banding = {
	.id = "filters.banding", .version = 2,
	.image_hook = banding_single_image_hook,
	.log_hook = banding_log_hook,
	.description = N_("Banding Reduction"),
	.mem_ratio = 2.0f,
	.flags = 0,
	.serialize = banding_serialize, .deserialize = banding_deserialize,
	.check = banding_check,
};

static int BandingEngine(fits *fit, double sigma, double amount, gboolean protect_highlights, gboolean vertical, threading_type threading);

/*****************************************************************************
 *      B A N D I N G      A L L O C A T O R   A N D   D E S T R U C T O R  *
 ****************************************************************************/

/* Allocator for banding_data */
struct banding_data *new_banding_data() {
	struct banding_data *args = calloc(1, sizeof(struct banding_data));
	if (args) {
		args->destroy_fn = free_banding_data;
	}
	return args;
}

/* Destructor for banding_data */
void free_banding_data(void *ptr) {
	struct banding_data *args = (struct banding_data *)ptr;
	if (!args)
		return;

	if (args->seqEntry) {
		free(args->seqEntry);
		args->seqEntry = NULL;
	}
	if (args->seq) {
		free_sequence(args->seq, TRUE);
		args->seq = NULL;
	}
	if (args->fit) {
		clearfits(args->fit);
		free(args->fit);
		args->fit = NULL;
	}
	free(ptr);
}

/*****************************************************************************
 *      B A N D I N G      R E D U C T I O N      M A N A G E M E N T        *
 ****************************************************************************/

/* Hook for sequence processing - uses generic_seq_args */
int banding_image_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *_, int threads) {
	struct banding_data *banding_args = (struct banding_data *)args->user;
	return BandingEngine(fit, banding_args->sigma, banding_args->amount,
			banding_args->protect_highlights, banding_args->vertical, SINGLE_THREADED);
}

/* Hook for single image processing - uses generic_img_args */
int banding_single_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct banding_data *params = (struct banding_data *)args->user;
	if (!params)
		return 1;

	return BandingEngine(fit, params->sigma, params->amount,
			params->protect_highlights, params->vertical, MULTI_THREADED);
}

gchar *banding_log_hook(gpointer p, log_hook_detail detail) {
	struct banding_data *params = (struct banding_data*) p;
	gchar *message = NULL;
	if (!params->protect_highlights) {
		message=g_strdup_printf(_("Banding Reduction (amount=%.2f)"), params->amount);
	} else {
		message=g_strdup_printf(_("Banding Reduction (amount=%.2f, protect=TRUE, sigma=%.2f)"),
				params->amount, params->sigma);
	}
	return message;
}

static int banding_mem_limits_hook(struct generic_seq_args *args, gboolean for_writer) {
	/* [rotation => O(2n)]
	 * new image -> O(2n)
	 * + stats MAD per channel -> O(1m)
	 * [rotation => O(2n)]
	 */
	unsigned int MB_per_image, MB_avail;
	int limit = compute_nb_images_fit_memory(args->seq, 1.0, FALSE, &MB_per_image, NULL, &MB_avail);
	unsigned int required = MB_per_image;
	if (limit > 0) {
		int is_color = args->seq->nb_layers == 3;
		unsigned int MB_per_channel = is_color ? MB_per_image / 3 : MB_per_image;
		required = 2 * MB_per_image + MB_per_channel;
		int thread_limit = MB_avail / required;
		if (thread_limit > com.max_thread)
                        thread_limit = com.max_thread;

		if (for_writer) {
                        /* we allow the already allocated thread_limit images,
                         * plus how many images can be stored in what remains
                         * unused by the main processing */
                        limit = thread_limit + (MB_avail - required * thread_limit) / MB_per_image;
                } else limit = thread_limit;

	}
	if (limit == 0) {
		gchar *mem_per_thread = g_format_size_full(required * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);
		gchar *mem_available = g_format_size_full(MB_avail * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);

		siril_log_error(_("%s: not enough memory to do this operation (%s required per image, %s considered available)\n"), args->description, mem_per_thread, mem_available);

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
				required, MB_per_image, limit, for_writer ? "images" : "threads");
#else
		if (!for_writer)
			limit = 1;
		else if (limit > 3)
			limit = 3;
#endif
	}
	return limit;
}

int banding_finalize_hook(struct generic_seq_args *args) {
	struct banding_data *data = (struct banding_data *) args->user;
	int retval = seq_finalize_hook(args);
	// Note: we only free seqEntry here, not the whole struct
	// The struct itself will be freed by the sequence worker
	if (data->seqEntry) {
		free(data->seqEntry);
		data->seqEntry = NULL;
	}
	free(data);
	return retval;
}

void apply_banding_to_sequence(struct banding_data *banding_args) {
	struct generic_seq_args *args = create_default_seqargs(banding_args->seq);
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = args->seq->selnum;
	args->compute_mem_limits_hook = banding_mem_limits_hook;
	args->prepare_hook = seq_prepare_hook;
	args->finalize_hook = banding_finalize_hook;
	args->image_hook = banding_image_hook;
	args->stop_on_error = FALSE;
	args->description = _("Banding Reduction");
	args->has_output = TRUE;
	args->output_type = get_data_type(args->seq->bitpix);
	args->new_seq_prefix = strdup(banding_args->seqEntry);
	args->load_new_sequence = TRUE;
	args->user = banding_args;

	banding_args->fit = NULL;	// not used here

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(banding_args->seqEntry);
		free(banding_args);
		free_generic_seq_args(args, TRUE);
	}
}

static int BandingEngine_ushort(fits *fit, double sigma, double amount, gboolean protect_highlights, gboolean vertical_banding, threading_type threads) {
	threads = limit_threading(&threads, 10000000, (size_t)fit->ry * fit->rx);
	if (vertical_banding) {
		siril_log_debug("rotating image for vertical banding removal\n");
		if (cvRotateImage(fit, 90)) return 1;
	}

	fits *fiximage = NULL;
	if (new_fit_image(&fiximage, fit->rx, fit->ry, fit->naxes[2], DATA_USHORT))
		return 1;
	double *row_value = calloc(fit->ry, sizeof(double));
	if (!row_value) {
		PRINT_ALLOC_ERR;
		clearfits(fiximage);
		free(fiximage);
		return 1;
	}

	WORD *row_pixels = NULL;
	if (protect_highlights) {
		row_pixels = calloc(fit->rx, sizeof(WORD));
		if (!row_pixels) {
			PRINT_ALLOC_ERR;
			free(row_value);
			clearfits(fiximage);
			free(fiximage);
			return 1;
		}
	}
	else if (fit->rx < 10) {
		siril_log_error(_("Unsupported operation for very small images\n"));
		// because of histogram_median calling sortnet
		free(row_value);
		clearfits(fiximage);
		free(fiximage);
		return 1;
	}

	int retval = 0;
	for (int chan = 0; chan < fit->naxes[2]; chan++) {
		int stats_operation = protect_highlights ? (STATS_BASIC | STATS_MAD) : STATS_BASIC;
		imstats *stat = statistics(NULL, -1, fit, chan, NULL, stats_operation, threads);
		if (!stat) {
			siril_log_error(_("Error: statistics computation failed.\n"));
			retval = 1;
			break;
		}
		double image_background = stat->median;
		gboolean protect_this_channel = protect_highlights;
		WORD reject = 0;
		if (protect_this_channel) {
			double globalsigma = stat->mad * MAD_NORM;
			reject = round_to_WORD(image_background + sigma * globalsigma);
			if (reject == 65535)
				protect_this_channel = FALSE;
			siril_log_debug("%d: image median: %.0f, global sigma from MAD: %.1f, k: %f, rejection value: %hu (%s)\n",
					chan, image_background, globalsigma, sigma, reject, protect_this_channel ? "enabled" : "disabled");
		}
		free_stats(stat);

		double minimum_row_value = DBL_MAX;
		for (int row = 0; row < fit->ry; row++) {
			WORD *line = fit->pdata[chan] + row * fit->rx;
			double row_median;
			if (protect_this_channel) {
				memcpy(row_pixels, line, fit->rx * sizeof(WORD));
				quicksort_s(row_pixels, fit->rx);
				int i;
				for (i = fit->rx - 1; i >= 0; i--) {
					if (row_pixels[i] < reject)
						break;
				}
				if (i < 0)
					row_median = image_background;
				else row_median = gsl_stats_ushort_median_from_sorted_data(row_pixels, 1, i+1);
			} else {
				// bad design: histogram_median doesn't modify input data UNLESS size < 10
				row_median = histogram_median(line, fit->rx, SINGLE_THREADED);
				if (row_median < 0.)
					retval = 1;
			}

			row_value[row] = image_background - row_median;
			// row values are positive if rows are darker than the image
			// so the minimum value here is the brightest, becomes the pedestal
			minimum_row_value = min(minimum_row_value, row_value[row]);
		}
		siril_log_debug("minimum row value: %f\n", minimum_row_value);

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
		for (int row = 0; row < fit->ry; row++) {
			WORD *fixline = fiximage->pdata[chan] + row * fiximage->rx;
			for (int i = 0; i < fit->rx; i++)
				fixline[i] = round_to_WORD(row_value[row] - minimum_row_value);
		}
	}
	free(row_pixels);
	free(row_value);
	if (!retval) {
		if (amount != 1.0)
			soper(fiximage, amount, OPER_MUL, FALSE);
		retval = imoper(fit, fiximage, OPER_ADD, FALSE);
		invalidate_stats_from_fit(fit);
	}
	clearfits(fiximage);
	free(fiximage);
	if (vertical_banding) {
		if (cvRotateImage(fit, -90)) return 1;
	}
	return retval;
}

static int BandingEngine_float(fits *fit, double sigma, double amount, gboolean protect_highlights, gboolean vertical_banding, threading_type threads) {
	threads = limit_threading(&threads, 10000000, (size_t)fit->ry * fit->rx);
	if (vertical_banding) {
		siril_log_debug("rotating image for vertical banding removal\n");
		if (cvRotateImage(fit, 90)) return 1;
	}

	fits *fiximage = NULL;
	if (new_fit_image(&fiximage, fit->rx, fit->ry, fit->naxes[2], DATA_FLOAT))
		return 1;
	double *row_value = calloc(fit->ry, sizeof(double));
	if (!row_value) {
		PRINT_ALLOC_ERR;
		clearfits(fiximage);
		free(fiximage);
		return 1;
	}

	float *row_pixels = NULL;
	if (protect_highlights) {
		row_pixels = calloc(fit->rx, sizeof(float));
		if (!row_pixels) {
			PRINT_ALLOC_ERR;
			free(row_value);
			clearfits(fiximage);
			free(fiximage);
			return 1;
		}
	}
	else if (fit->rx < 10) {
		siril_log_error(_("Unsupported operation for very small images\n"));
		// because of histogram_median calling sortnet
		free(row_value);
		clearfits(fiximage);
		free(fiximage);
		return 1;
	}

	int retval = 0;
	for (int chan = 0; chan < fit->naxes[2]; chan++) {
		int stats_operation = protect_highlights ? (STATS_BASIC | STATS_MAD) : STATS_BASIC;
		imstats *stat = statistics(NULL, -1, fit, chan, NULL, stats_operation, threads);
		if (!stat) {
			siril_log_error(_("Error: statistics computation failed.\n"));
			retval = 1;
			break;
		}
		double image_background = stat->median;
		gboolean protect_this_channel = protect_highlights;
		float reject = 0.0;
		if (protect_this_channel) {
			double globalsigma = stat->mad * MAD_NORM;
			reject = (float)(image_background + sigma * globalsigma);
			if (reject > 1.0f)
				protect_this_channel = FALSE;
			siril_log_debug("%d: image median: %.0f, global sigma from MAD: %.1f, k: %f, rejection value: %f (%s)\n",
					chan, image_background, globalsigma, sigma, reject, protect_this_channel ? "enabled" : "disabled");
		}
		free_stats(stat);

		double minimum_row_value = DBL_MAX;
		for (int row = 0; row < fit->ry; row++) {
			float *line = fit->fpdata[chan] + row * fit->rx;
			double row_median;
			if (protect_this_channel) {
				memcpy(row_pixels, line, fit->rx * sizeof(float));
				quicksort_f(row_pixels, fit->rx);
				int i;
				for (i = fit->rx - 1; i >= 0; i--) {
					if (row_pixels[i] < reject)
						break;
				}
				if (i < 0)
					row_median = image_background;
				else row_median = gsl_stats_float_median_from_sorted_data(row_pixels, 1, i+1);
			} else {
				// bad design: histogram_median doesn't modify input data UNLESS size < 10
				row_median = histogram_median_float(line, fit->rx, SINGLE_THREADED);
			}

			row_value[row] = image_background - row_median;
			// row values are positive if rows are darker than the image
			// so the minimum value here is the brightest, becomes the pedestal
			minimum_row_value = min(minimum_row_value, row_value[row]);
		}
		siril_log_debug("minimum row value: %f\n", minimum_row_value);

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
		for (int row = 0; row < fit->ry; row++) {
			float *fixline = fiximage->fpdata[chan] + row * fiximage->rx;
			for (int i = 0; i < fit->rx; i++)
				fixline[i] = row_value[row] - minimum_row_value;
		}
	}
	free(row_pixels);
	free(row_value);
	if (!retval) {
		if (amount != 1.0)
			soper(fiximage, amount, OPER_MUL, FALSE);
		retval = imoper(fit, fiximage, OPER_ADD, TRUE);
		invalidate_stats_from_fit(fit);
	}
	clearfits(fiximage);
	free(fiximage);
	if (vertical_banding) {
		if (cvRotateImage(fit, -90)) return 1;
	}
	return retval;
}

static int BandingEngine(fits *fit, double sigma, double amount, gboolean protect_highlights, gboolean vertical, threading_type threading) {
	if (fit->type == DATA_FLOAT)
		return BandingEngine_float(fit, sigma, amount, protect_highlights, vertical, threading);
	if (fit->type == DATA_USHORT)
		return BandingEngine_ushort(fit, sigma, amount, protect_highlights, vertical, threading);
	return -1;
}

/* GUI callbacks moved to src/gui/banding.c */
