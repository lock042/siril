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

#include "algos/demosaicing.h"
#include "algos/extraction.h"
#include "algos/geometry.h"
#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/fits_keywords.h"
#include "io/image_format_fits.h"
#include "io/sequence.h"

/* Op descriptors — the four single-image CFA extractions are distinct logical
 * ops sharing cfa_extract_image_hook (the mode lives in the user data). No log
 * hook; measurement/output-only (sites set skip_generic_undo per invocation). */
const op_descriptor op_desc_cfa_split = {
	.id = "cfa.split", .version = 1,
	.image_hook = cfa_extract_image_hook,
	.description = N_("Split CFA"),
	.mem_ratio = 0.0f,
	.flags = 0,
};

const op_descriptor op_desc_cfa_extract_green = {
	.id = "cfa.extract_green", .version = 1,
	.image_hook = cfa_extract_image_hook,
	.description = N_("Extract Green"),
	.mem_ratio = 0.0f,
	.flags = 0,
};

const op_descriptor op_desc_cfa_extract_ha = {
	.id = "cfa.extract_ha", .version = 1,
	.image_hook = cfa_extract_image_hook,
	.description = N_("Extract Ha"),
	.mem_ratio = 0.0f,
	.flags = 0,
};

const op_descriptor op_desc_cfa_extract_haoiii = {
	.id = "cfa.extract_haoiii", .version = 1,
	.image_hook = cfa_extract_image_hook,
	.description = N_("Extract Ha/OIII"),
	.mem_ratio = 0.0f,
	.flags = 0,
};

/******************************************************************************
 * Note for maintainers: do not use the translation macro on the following    *
 * string. Color management relies on being able to detect "Extraction"       *
 * in FITS HISTORY header.                                                    *
 ******************************************************************************/
const gchar *extract_string = "Extraction";

static int cfa_extract_compute_mem_limits(struct generic_seq_args *args, gboolean for_writer);

void update_sampling_information(fits *fit, float factor) {
	clear_Bayer_information(fit);

	fit->keywords.pixel_size_x *= factor;
	fit->keywords.pixel_size_y *= factor;
}

void update_filter_information(fits *fit, char *filter, gboolean append) {
	gchar *filtername = NULL;
	if (append) {
		gchar *currfilter = g_strstrip(fit->keywords.filter);
		if (g_strcmp0(currfilter, filter) && !(currfilter[0] == '\0')) { // to deal with case of Ha filter (avoids Ha_Ha) or empty filter name
			filtername = g_strconcat(currfilter, "_", filter, NULL);
		} else filtername = g_strdup(filter);
	} else {
		filtername = g_strdup(filter);
	}
	strncpy(fit->keywords.filter, filtername, FLEN_VALUE - 1);
	g_free(filtername);
}

static int extract_prepare_hook(struct generic_seq_args *args) {
	int retval = multi_prepare(args);
	if (!retval && args->new_ser) {
		retval = ser_reset_to_monochrome(args->new_ser);
	}
	return retval;
}

/* Green Extraction Functions */

int extractGreen_ushort(fits *in, fits *green, sensor_pattern pattern) {
	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_Green does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&green, width, height, 1, DATA_USHORT))
		return 1;

	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			WORD c0, c1, c2, c3;
			switch(pattern) {
			case BAYER_FILTER_RGGB:
			case BAYER_FILTER_BGGR:
				c1 = in->data[1 + col + row * in->rx];
				c2 = in->data[col + (1 + row) * in->rx];
				green->data[j] = (c1 + c2) / 2;
				break;
			case BAYER_FILTER_GRBG:
			case BAYER_FILTER_GBRG:
				c0 = in->data[col + row * in->rx];
				c3 = in->data[1 + col + (1 + row) * in->rx];
				green->data[j] = (c0 + c3) / 2;
				break;
			default:
				printf("Should not happen.\n");
				return 1;
			}
			j++;
		}
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, green);
	update_sampling_information(green, 2.f);
	update_filter_information(green, "G", TRUE);
	green->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	free_wcs(green);
	green->history = g_slist_append(green->history, g_strdup_printf(_("%s: extract Green channel\n"), extract_string));

	return 0;
}

int extractGreen_float(fits *in, fits *green, sensor_pattern pattern) {
	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_Green does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&green, width, height, 1, DATA_FLOAT))
		return 1;

	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			float c0, c1, c2, c3;
			switch(pattern) {
			case BAYER_FILTER_RGGB:
			case BAYER_FILTER_BGGR:
				c1 = in->fdata[1 + col + row * in->rx];
				c2 = in->fdata[col + (1 + row) * in->rx];
				green->fdata[j] = (c1 + c2) * 0.5f;
				break;
			case BAYER_FILTER_GRBG:
			case BAYER_FILTER_GBRG:
				c0 = in->fdata[col + row * in->rx];
				c3 = in->fdata[1 + col + (1 + row) * in->rx];
				green->fdata[j] = (c0 + c3) * 0.5f;
				break;
			default:
				printf("Should not happen.\n");
				return 1;
			}
			j++;
		}
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, green);
	update_sampling_information(green, 2.f);
	update_filter_information(green, "G", TRUE);
	green->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	free_wcs(green);
	green->history = g_slist_append(green->history, g_strdup_printf(_("%s: extract Green channel\n"), extract_string));

	return 0;
}

int extractGreen_image_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *_, int threads) {
	int ret = 1;
	fits f_green = { 0 };
	sensor_pattern pattern = get_validated_cfa_pattern(fit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_message(_("Extract Green: unsupported Bayer pattern.\n"));
		return 1;
	}

	if (fit->type == DATA_USHORT)
		ret = extractGreen_ushort(fit, &f_green, pattern);
	else if (fit->type == DATA_FLOAT)
		ret = extractGreen_float(fit, &f_green, pattern);
	else return 1;
	if (!ret) {
		clearfits(fit);
		memcpy(fit, &f_green, sizeof(fits));
	}
	return ret;
}

void apply_extractGreen_to_sequence(struct simple_extract_data *extract_args) {
	struct generic_seq_args *args = create_default_seqargs(extract_args->seq);
	args->seq = extract_args->seq;
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = extract_args->seq->selnum;
	args->compute_mem_limits_hook = cfa_extract_compute_mem_limits;
	args->prepare_hook = seq_prepare_hook;
	args->image_hook = extractGreen_image_hook;
	args->description = _("Extract Green");
	args->has_output = TRUE;
	args->new_seq_prefix = strdup(extract_args->seqEntry);
	args->load_new_sequence = TRUE;
	args->force_ser_output = FALSE;
	args->user = extract_args;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(extract_args->seqEntry);
		free(extract_args);
		free_generic_seq_args(args, TRUE);
	}
}

/* Ha Extraction Functions */

int extractHa_ushort(fits *in, fits *Ha, sensor_pattern pattern, extraction_scaling scaling) {
	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_Ha does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&Ha, width, height, 1, DATA_USHORT)) {
		return 1;
	}

	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			WORD c0 = in->data[col + row * in->rx];
			WORD c1 = in->data[1 + col + row * in->rx];
			WORD c2 = in->data[col + (1 + row) * in->rx];
			WORD c3 = in->data[1 + col + (1 + row) * in->rx];

			switch(pattern) {
			case BAYER_FILTER_RGGB:
				Ha->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c0) : c0;
				break;
			case BAYER_FILTER_BGGR:
				Ha->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c3) : c3;
				break;
			case BAYER_FILTER_GRBG:
				Ha->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c1) : c1;
				break;
			case BAYER_FILTER_GBRG:
				Ha->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c2) : c2;
				break;
			default:
				clearfits(Ha);
				printf("Should not happen.\n");
				return 1;
			}
			j++;
		}
	}
	if (scaling == SCALING_HA_UP) {
		verbose_resize_gaussian(Ha, Ha->rx * 2, Ha->ry * 2, OPENCV_LANCZOS4, TRUE, TRUE);
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, Ha);
	free_wcs(Ha); // remve WCS data - even if not scaled, the centre will have moved by half a pixel
	update_sampling_information(Ha, scaling ? 1.f : 2.f);
	update_filter_information(Ha, "Ha", TRUE);
	Ha->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	Ha->history = g_slist_append(Ha->history, g_strdup(_("Ha channel")));

	return 0;
}

int extractHa_float(fits *in, fits *Ha, sensor_pattern pattern, extraction_scaling scaling) {
	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_Ha does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&Ha, width, height, 1, DATA_FLOAT)) {
		return 1;
	}

	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			float c0 = in->fdata[col + row * in->rx];
			float c1 = in->fdata[1 + col + row * in->rx];
			float c2 = in->fdata[col + (1 + row) * in->rx];
			float c3 = in->fdata[1 + col + (1 + row) * in->rx];

			switch(pattern) {
			case BAYER_FILTER_RGGB:
				Ha->fdata[j] = c0;
				break;
			case BAYER_FILTER_BGGR:
				Ha->fdata[j] = c3;
				break;
			case BAYER_FILTER_GRBG:
				Ha->fdata[j] = c1;
				break;
			case BAYER_FILTER_GBRG:
				Ha->fdata[j] = c2;
				break;
			default:
				printf("Should not happen.\n");
				return 1;
			}
			j++;
		}
	}

	if (scaling == SCALING_HA_UP) {
		verbose_resize_gaussian(Ha, Ha->rx * 2, Ha->ry * 2, OPENCV_LANCZOS4, TRUE, TRUE);
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, Ha);
	free_wcs(Ha); // remve WCS data - even if not scaled, the centre will have moved by half a pixel
	update_sampling_information(Ha, scaling ? 1.f : 2.f);
	update_filter_information(Ha, "Ha", TRUE);
	Ha->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	Ha->history = g_slist_append(Ha->history, g_strdup(_("Ha channel")));

	return 0;
}

int extractHa_image_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *_, int threads) {
	struct simple_extract_data *data = (struct simple_extract_data *) args->user;
	int ret = 1;
	fits f_Ha = { 0 };
	sensor_pattern pattern = get_validated_cfa_pattern(fit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_message(_("Extract Ha: unsupported Bayer pattern.\n"));
		return 1;
	}

	if (fit->type == DATA_USHORT)
		ret = extractHa_ushort(fit, &f_Ha, pattern, data->scaling);
	else if (fit->type == DATA_FLOAT)
		ret = extractHa_float(fit, &f_Ha, pattern, data->scaling);
	else return 1;
	if (!ret) {
		clearfits(fit);
		memcpy(fit, &f_Ha, sizeof(fits));
	}
	return ret;
}

void apply_extractHa_to_sequence(struct simple_extract_data *extract_args) {
	struct generic_seq_args *args = create_default_seqargs(extract_args->seq);
	args->seq = extract_args->seq;
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = extract_args->seq->selnum;
	args->compute_mem_limits_hook = cfa_extract_compute_mem_limits;
	args->prepare_hook = seq_prepare_hook;
	args->image_hook = extractHa_image_hook;
	args->description = _("Extract Ha");
	args->has_output = TRUE;
	args->new_seq_prefix = strdup(extract_args->seqEntry);
	args->load_new_sequence = TRUE;
	args->force_ser_output = FALSE;
	args->user = extract_args;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(extract_args->seqEntry);
		free(extract_args);
		free_generic_seq_args(args, TRUE);
	}
}

/* Ha-OIII Extraction Functions */

#define SQRTF_2 1.41421356f

int extractHaOIII_ushort(fits *in, fits *Ha, fits *OIII, sensor_pattern pattern, extraction_scaling scaling, int threads) {
	int crop_x = in->rx, crop_y = in->ry;
	gboolean do_crop = FALSE;
	if (in->rx % 2) {
		crop_x--;
		do_crop = TRUE;
	}
	if (in->ry % 2) {
		crop_y--;
		do_crop = TRUE;
	}
	if (do_crop) {
		siril_log_message(_("Image dimensions must be even. Trimming by 1 pixel.\n"));
		rectangle bounds = {0, 0, crop_x, crop_y};
		if (in->ry % 2) {
			/* this removes the first stored row, swapping the rows of the pattern */
			adjust_Bayer_pattern_orientation(&pattern, 0, TRUE);
		}
		crop(in, &bounds);
	}

	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_HaOIII does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&Ha, width, height, 1, DATA_USHORT) ||
			new_fit_image(&OIII, in->rx, in->ry, 1, DATA_USHORT)) {
		return 1;
	}
	// Compute loc/scale (median/MAD) for green and blue channels
	// and derive additive+scale factors to be applied to blue pixels
	imstats *statg = statistics(NULL, -1, in, -2, NULL, STATS_LITENORM, threads);
	imstats *statb = statistics(NULL, -1, in, -3, NULL, STATS_LITENORM, threads);
	if (!statg || !statb) {
		siril_log_debug("Error calculating image statistics for Ha-OIII extraction.\n");
		if (statg) free_stats(statg);
		if (statb) free_stats(statb);
		clearfits(Ha);
		clearfits(OIII);
		return 1;
	}
	float scaleb = statg->mad / statb->mad;
	float offsetb = scaleb * statb->median - statg->median;
	free_stats(statg);
	free_stats(statb);
	int j = 0;
	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			switch(pattern) {
			case BAYER_FILTER_RGGB:
				Ha->data[j] = in->data[offset];
				break;
			case BAYER_FILTER_BGGR:
				Ha->data[j] = in->data[offset + in->rx + 1];
				break;
			case BAYER_FILTER_GRBG:
				Ha->data[j] = in->data[offset + 1];
				break;
			case BAYER_FILTER_GBRG:
				Ha->data[j] = in->data[offset + in->rx];
				break;
			default:
				printf("Should not happen.\n");
			}
			j++;
			offset += 2;
		}
	}

		// Loop through to equalize the O-III photosite data and interpolate the O-III values at the Ha photosites
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
{
#pragma omp for schedule(static)
#endif
	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			switch(pattern) {
				case BAYER_FILTER_RGGB:
					OIII->data[offset + 1] = in->data[offset + 1];
					OIII->data[offset + in->rx] = in->data[offset + in->rx];
					OIII->data[offset + in->rx + 1] = roundf_to_WORD(scaleb * in->data[offset + in->rx + 1] - offsetb);
					break;
				case BAYER_FILTER_BGGR:
					OIII->data[offset + 1] = in->data[offset + 1];
					OIII->data[offset + in->rx] = in->data[offset + in->rx];
					OIII->data[offset] = roundf_to_WORD(scaleb * in->data[offset] - offsetb);
					break;
				case BAYER_FILTER_GRBG:
					OIII->data[offset] = in->data[offset];
					OIII->data[offset + in->rx + 1] = in->data[offset + in->rx + 1];
					OIII->data[offset + in->rx] = roundf_to_WORD(scaleb * in->data[offset + in->rx] - offsetb);
					break;
				case BAYER_FILTER_GBRG:
					OIII->data[offset] = in->data[offset];
					OIII->data[offset + in->rx + 1] = in->data[offset + in->rx + 1];
					OIII->data[offset + 1] = roundf_to_WORD(scaleb * in->data[offset + 1] - offsetb);
					break;
				default:
					printf("Should not happen.\n");
			}
			offset += 2;
		}
	}
#ifdef _OPENMP
#pragma omp barrier
#endif
		// Separate loop for Ha site interpolation so this works for all Bayer patterns
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			int HaIndex = 0;
			switch(pattern) {
				case BAYER_FILTER_RGGB:
					HaIndex = offset;
					break;
				case BAYER_FILTER_BGGR:
					HaIndex = offset + in->rx + 1;
					break;
				case BAYER_FILTER_GRBG:
					HaIndex = offset + 1;
					break;
				case BAYER_FILTER_GBRG:
					HaIndex = offset + in->rx;
					break;
				default:
					printf("Should not happen.\n");
			}
			offset += 2;
			float interp = 0.f;
			float weight = 0.f;
			gboolean first_y = (HaIndex / in->rx == 0) ? TRUE : FALSE;
			gboolean last_y = (HaIndex / in->rx == in->ry - 1) ? TRUE : FALSE;
			gboolean first_x = (HaIndex % in->rx == 0) ? TRUE : FALSE;
			gboolean last_x = (HaIndex % in->rx == in->rx - 1) ? TRUE : FALSE;
			if (!first_y) {
				interp += OIII->data[HaIndex - in->rx] * SQRTF_2;
				weight += SQRTF_2;
				if (!first_x) {
					interp += (OIII->data[HaIndex - 1] * SQRTF_2);
					interp += OIII->data[(HaIndex - in->rx) - 1];
					weight += (1.f + SQRTF_2);
				}
				if (!last_x) {
					interp += OIII->data[(HaIndex - in->rx) + 1];
					interp += OIII->data[HaIndex + 1] * SQRTF_2;
					weight += (1.f + SQRTF_2);
				}
			} else { // first_y
				if (!first_x) {
					interp += OIII->data[HaIndex - 1] * SQRTF_2;
					weight += SQRTF_2;
				}
				if(!last_x) {
					interp += OIII->data[HaIndex + 1] * SQRTF_2;
					weight += SQRTF_2;
				}
			}
			if (!last_y) {
				interp += OIII->data[HaIndex + in->rx] * SQRTF_2;
				weight += SQRTF_2;
				if(!first_x) {
					interp += OIII->data[(HaIndex + in->rx) - 1];
					weight += 1.f;
				}
				if(!last_x) {
					interp += OIII->data[HaIndex + in->rx + 1];
					weight += 1.f;
				}
			}
			interp /= weight;
			OIII->data[HaIndex] = roundf_to_WORD(interp);
		}
	}

#ifdef _OPENMP
}
#endif

	float factorHa = 2.f, factorOIII = 1.f;
	switch (scaling) {
		case 1: // Upsample Ha to OIII size
			verbose_resize_gaussian(Ha, OIII->rx, OIII->ry, OPENCV_LANCZOS4, TRUE, TRUE);
			factorHa = 1.f;
			break;
		case 2: // Downsample OIII to Ha size
			verbose_resize_gaussian(OIII, Ha->rx, Ha->ry, OPENCV_LANCZOS4, TRUE, TRUE);
			factorOIII = 2.f;
			break;
		default:
			break;
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, Ha);
	update_sampling_information(Ha, factorHa);
	update_filter_information(Ha, "Ha", TRUE);
	free_wcs(Ha); // remve WCS data - even if not scaled, the centre will have moved by half a pixel
	Ha->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	Ha->history = g_slist_append(Ha->history, g_strdup(_("Ha channel\n")));

	copy_fits_metadata(in, OIII);
	update_sampling_information(OIII, factorOIII);
	update_filter_information(OIII, "OIII", TRUE);
	if (scaling != SCALING_OIII_DOWN)
		free_wcs(OIII); // remve WCS data - not required unless OIII is scaled down, as the OIII center doesn't change
	OIII->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	OIII->history = g_slist_append(OIII->history, g_strdup(_("OIII channel\n")));

	return 0;
}

int extractHaOIII_float(fits *in, fits *Ha, fits *OIII, sensor_pattern pattern, extraction_scaling scaling, int threads) {
	int crop_x = in->rx, crop_y = in->ry;
	gboolean do_crop = FALSE;
	if (in->rx % 2) {
		crop_x--;
		do_crop = TRUE;
	}
	if (in->ry % 2) {
		crop_y--;
		do_crop = TRUE;
	}
	if (do_crop) {
		siril_log_message(_("Image dimensions must be even. Trimming by 1 pixel.\n"));
		rectangle bounds = {0, 0, crop_x, crop_y};
		if (in->ry % 2) {
			/* this removes the first stored row, swapping the rows of the pattern */
			adjust_Bayer_pattern_orientation(&pattern, 0, TRUE);
		}
		crop(in, &bounds);
	}

	int width = in->rx / 2, height = in->ry / 2;

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Extract_HaOIII does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&Ha, width, height, 1, DATA_FLOAT) ||
			new_fit_image(&OIII, in->rx, in->ry, 1, DATA_FLOAT)) {
		return 1;
	}
	// Compute loc/scale (median/MAD) for green and blue channels
	// and derive additive+scale factors to be applied to blue pixels
	imstats *statg = statistics(NULL, -1, in, -2, NULL, STATS_LITENORM, threads);
	imstats *statb = statistics(NULL, -1, in, -3, NULL, STATS_LITENORM, threads);
	if (!statg || !statb) {
		siril_log_debug("Error calculating image statistics for Ha-OIII extraction.\n");
		if (statg) free_stats(statg);
		if (statb) free_stats(statb);
		clearfits(Ha);
		clearfits(OIII);
		return 1;
	}
	float scaleb = statg->mad / statb->mad;
	float offsetb = scaleb * statb->median - statg->median;
	free_stats(statg);
	free_stats(statb);
	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			switch(pattern) {
			case BAYER_FILTER_RGGB:
				Ha->fdata[j] = in->fdata[offset];  // c0
				break;
			case BAYER_FILTER_BGGR:
				Ha->fdata[j] = in->fdata[offset + in->rx + 1 ]; // c3
				break;
			case BAYER_FILTER_GRBG:
				Ha->fdata[j] = in->fdata[offset + 1]; // c1
				break;
			case BAYER_FILTER_GBRG:
				Ha->fdata[j] = in->fdata[offset + in->rx]; // c2
				break;
			default:
				printf("Should not happen.\n");
			}
			j++;
			offset += 2;
		}
	}


	// Loop through to equalize the O-III photosite data and interpolate the O-III values at the Ha photosites
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
{
#pragma omp for schedule(static)
#endif
	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			switch(pattern) {
				case BAYER_FILTER_RGGB:
					OIII->fdata[offset + 1] = in->fdata[offset + 1];
					OIII->fdata[offset + in->rx] = in->fdata[offset + in->rx];
					OIII->fdata[offset + in->rx + 1] = scaleb * in->fdata[offset + in->rx + 1] - offsetb;
					break;
				case BAYER_FILTER_BGGR:
					OIII->fdata[offset + 1] = in->fdata[offset + 1];
					OIII->fdata[offset + in->rx] = in->fdata[offset + in->rx];
					OIII->fdata[offset] = scaleb * in->fdata[offset] - offsetb;
					break;
				case BAYER_FILTER_GRBG:
					OIII->fdata[offset] = in->fdata[offset];
					OIII->fdata[offset + in->rx + 1] = in->fdata[offset + in->rx + 1];
					OIII->fdata[offset + in->rx] = scaleb * in->fdata[offset + in->rx] - offsetb;
					break;
				case BAYER_FILTER_GBRG:
					OIII->fdata[offset] = in->fdata[offset];
					OIII->fdata[offset + in->rx + 1] = in->fdata[offset + in->rx + 1];
					OIII->fdata[offset + 1] = scaleb * in->fdata[offset + 1] - offsetb;
					break;
				default:
					printf("Should not happen.\n");
			}
			offset += 2;
		}
	}

#ifdef _OPENMP
#pragma omp barrier
#endif

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
	for (int row = 0; row < in->ry - 1; row += 2) {
		size_t offset = row * in->rx;
		for (int col = 0; col < in->rx - 1; col += 2) {
			int HaIndex = 0;
			switch(pattern) {
				case BAYER_FILTER_RGGB:
					HaIndex = offset;
					break;
				case BAYER_FILTER_BGGR:
					HaIndex = offset + in->rx + 1;
					break;
				case BAYER_FILTER_GRBG:
					HaIndex = offset + 1;
					break;
				case BAYER_FILTER_GBRG:
					HaIndex = offset + in->rx;
					break;
				default:
					printf("Should not happen.\n");
			}
			offset += 2;
			float interp = 0.f;
			float weight = 0.f;
			gboolean first_y = (HaIndex / in->rx == 0) ? TRUE : FALSE;
			gboolean last_y = (HaIndex / in->rx == in->ry - 1) ? TRUE : FALSE;
			gboolean first_x = (HaIndex % in->rx == 0) ? TRUE : FALSE;
			gboolean last_x = (HaIndex % in->rx == in->rx - 1) ? TRUE : FALSE;
			if (!first_y) {
				interp += OIII->fdata[HaIndex - in->rx] * SQRTF_2;
				weight += SQRTF_2;
				if (!first_x) {
					interp += (OIII->fdata[HaIndex - 1] * SQRTF_2);
					interp += OIII->fdata[HaIndex - in->rx - 1];
					weight += (1 + SQRTF_2);
				}
				if (!last_x) {
					interp += OIII->fdata[HaIndex - in->rx + 1];
					interp += OIII->fdata[HaIndex + 1] * SQRTF_2;
					weight += (1 + SQRTF_2);
				}
			} else { // first_y
				if (!first_x) {
					interp += OIII->fdata[HaIndex - 1] * SQRTF_2;
					weight += SQRTF_2;
				}
				if(!last_x) {
					interp += OIII->fdata[HaIndex+1] * SQRTF_2;
					weight += SQRTF_2;
				}
			}
			if (!last_y) {
				interp += OIII->fdata[HaIndex + in->rx] * SQRTF_2;
				weight += SQRTF_2;
				if(!first_x) {
					interp += OIII->fdata[HaIndex + in->rx - 1];
					weight += 1.f;
				}
				if(!last_x) {
					interp += OIII->fdata[HaIndex + in->rx + 1];
					weight += 1.f;
				}
			}
			interp /= weight;
			OIII->fdata[HaIndex] = interp;
		}
	}
#ifdef _OPENMP
}
#endif

	// Scale images to match: either upsample Ha to match OIII, downsample OIII to match Ha
	// or do nothing. Hardcoded to upscale for now.
	float factorHa = 2.f, factorOIII = 1.f;
	switch (scaling) {
		case SCALING_HA_UP: // Upsample Ha to OIII size
			verbose_resize_gaussian(Ha, OIII->rx, OIII->ry, OPENCV_LANCZOS4, TRUE, TRUE);
			factorHa = 1.f;
			break;
		case SCALING_OIII_DOWN: // Downsample OIII to Ha size
			verbose_resize_gaussian(OIII, Ha->rx, Ha->ry, OPENCV_LANCZOS4, TRUE, TRUE);
			factorOIII = 2.f;
			break;
		default:
			break;
	}

	/* We update FITS keywords */
	copy_fits_metadata(in, Ha);
	update_sampling_information(Ha, factorHa);
	update_filter_information(Ha, "Ha", TRUE);
	free_wcs(Ha); // remve WCS data - even if not scaled, the centre will have moved by half a pixel
	Ha->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	Ha->history = g_slist_append(Ha->history, g_strdup(_("Ha channel\n")));

	copy_fits_metadata(in, OIII);
	update_sampling_information(OIII, factorOIII);
	update_filter_information(OIII, "OIII", TRUE);
	if (scaling != SCALING_OIII_DOWN)
		free_wcs(OIII); // remve WCS data - not required unless OIII is scaled down, as the OIII center doesn't change
	OIII->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern
	OIII->history = g_slist_append(OIII->history, g_strdup(_("OIII channel\n")));

	return 0;
}

int extractHaOIII_image_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *_, int threads) {
	int ret = 1;
	struct multi_output_data *multi_args = (struct multi_output_data *) args->user;
	sensor_pattern pattern = get_validated_cfa_pattern(fit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_message(_("Extract HaOIII: unsupported Bayer pattern.\n"));
		return 1;
	}
	extraction_scaling scaling = *(extraction_scaling*) multi_args->user_data;
	/* Demosaic and store images for write */
	struct _multi_split *multi_data = calloc(1, sizeof(struct _multi_split));
	multi_data->index = o;
	multi_data->images = calloc(3, sizeof(fits*));
	for (int i = 0 ; i < 3 ; i++) {
		multi_data->images[i] = calloc(1, sizeof(fits));
	}

	if (fit->type == DATA_USHORT) {
		ret = extractHaOIII_ushort(fit, multi_data->images[0], multi_data->images[1], pattern, scaling, threads);
	}
	else if (fit->type == DATA_FLOAT) {
		ret = extractHaOIII_float(fit, multi_data->images[0], multi_data->images[1], pattern, scaling, threads);
	}

	if (ret) {
		for (int i = 0 ; i < 3 ; i++) {
			clearfits(multi_data->images[i]);
			free(multi_data->images[i]);
		}
		free(multi_data->images);
		free(multi_data);
	} else {
#ifdef _OPENMP
		omp_set_lock(&args->lock);
#endif
		multi_args->processed_images = g_list_append(multi_args->processed_images, multi_data);
#ifdef _OPENMP
		omp_unset_lock(&args->lock);
#endif
		siril_log_debug("%s: processed images added to the save list (%d)\n", args->description, o);
	}
	return ret;
}

void apply_extractHaOIII_to_sequence(struct multi_output_data *multi_args) {
	struct generic_seq_args *args = create_default_seqargs(multi_args->seq);
	args->seq = multi_args->seq;
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = multi_args->seq->selnum;
	args->compute_mem_limits_hook = cfa_extract_compute_mem_limits;
	args->prepare_hook = extract_prepare_hook;
	args->image_hook = extractHaOIII_image_hook;
	args->has_output = TRUE;
	args->output_type = get_data_type(args->seq->bitpix);
	args->save_hook = multi_save;
	args->finalize_hook = multi_finalize;
	args->description = _("Extract Ha and OIII");
	args->upscale_ratio = 1.23;	// sqrt(1.5), for memory management
	args->new_seq_prefix = NULL;
	args->user = multi_args;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		free(multi_args->user_data);
		free_multi_args(multi_args);
		free_generic_seq_args(args, TRUE);
	}
}

/* Split CFA Functions */

int split_cfa_ushort(fits *in, fits *cfa0, fits *cfa1, fits *cfa2, fits *cfa3) {
	int width = in->rx / 2, height = in->ry / 2;
	if (width == 0 || height == 0) {
		siril_log_error(_("The image is too small for this operation.\n"));
		return 1;
	}

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Split CFA does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&cfa0, width, height, 1, DATA_USHORT) ||
			new_fit_image(&cfa1, width, height, 1, DATA_USHORT) ||
			new_fit_image(&cfa2, width, height, 1, DATA_USHORT) ||
			new_fit_image(&cfa3, width, height, 1, DATA_USHORT)) {
		return 1;
	}

	int j = 0;
	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			WORD c0 = in->data[col + row * in->rx];
			WORD c1 = in->data[1 + col + row * in->rx];
			WORD c2 = in->data[col + (1 + row) * in->rx];
			WORD c3 = in->data[1 + col + (1 + row) * in->rx];

			cfa0->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c0) : c0;
			cfa1->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c1) : c1;
			cfa2->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c2) : c2;
			cfa3->data[j] = (in->bitpix == 8) ? truncate_to_BYTE(c3) : c3;
			j++;
		}
	}

	copy_fits_metadata(in, cfa0);
	copy_fits_metadata(in, cfa1);
	copy_fits_metadata(in, cfa2);
	copy_fits_metadata(in, cfa3);

	/* we remove Bayer header because not needed now */
	clear_Bayer_information(cfa0);
	clear_Bayer_information(cfa1);
	clear_Bayer_information(cfa2);
	clear_Bayer_information(cfa3);

	/* Update the sampling information */
	update_sampling_information(cfa0, 2.f);
	update_sampling_information(cfa1, 2.f);
	update_sampling_information(cfa2, 2.f);
	update_sampling_information(cfa3, 2.f);

	/* Update the filter information */
	update_filter_information(cfa0, "CFA0", TRUE);
	update_filter_information(cfa1, "CFA1", TRUE);
	update_filter_information(cfa2, "CFA2", TRUE);
	update_filter_information(cfa3, "CFA3", TRUE);

	/* Remove any WCS data */
	free_wcs(cfa0);
	free_wcs(cfa1);
	free_wcs(cfa2);
	free_wcs(cfa3);

	/* Update history */
	cfa0->history = g_slist_append(cfa0->history, g_strdup(_("CFA0 Bayer channel\n")));
	cfa1->history = g_slist_append(cfa1->history, g_strdup(_("CFA1 Bayer channel\n")));
	cfa2->history = g_slist_append(cfa2->history, g_strdup(_("CFA2 Bayer channel\n")));
	cfa3->history = g_slist_append(cfa3->history, g_strdup(_("CFA3 Bayer channel\n")));

	return 0;
}

int split_cfa_float(fits *in, fits *cfa0, fits *cfa1, fits *cfa2, fits *cfa3) {
	int width = in->rx / 2, height = in->ry / 2;
	if (width == 0 || height == 0) {
		siril_log_error(_("The image is too small for this operation.\n"));
		return 1;
	}

	if (strlen(in->keywords.bayer_pattern) > 4) {
		siril_log_message(_("Split CFA does not work on non-Bayer filter camera images!\n"));
		return 1;
	}
	if (new_fit_image(&cfa0, width, height, 1, DATA_FLOAT) ||
			new_fit_image(&cfa1, width, height, 1, DATA_FLOAT) ||
			new_fit_image(&cfa2, width, height, 1, DATA_FLOAT) ||
			new_fit_image(&cfa3, width, height, 1, DATA_FLOAT)) {
		return 1;
	}

	int j = 0;

	for (int row = 0; row < in->ry - 1; row += 2) {
		for (int col = 0; col < in->rx - 1; col += 2) {
			/* not c0, c1, c2 and c3 because of the read orientation */
			float c0 = in->fdata[col + row * in->rx];
			float c1 = in->fdata[1 + col + row * in->rx];
			float c2 = in->fdata[col + (1 + row) * in->rx];
			float c3 = in->fdata[1 + col + (1 + row) * in->rx];

			cfa0->fdata[j] = c0;
			cfa1->fdata[j] = c1;
			cfa2->fdata[j] = c2;
			cfa3->fdata[j] = c3;
			j++;
		}
	}

	copy_fits_metadata(in, cfa0);
	copy_fits_metadata(in, cfa1);
	copy_fits_metadata(in, cfa2);
	copy_fits_metadata(in, cfa3);

	/* we remove Bayer header because not needed now */
	clear_Bayer_information(cfa0);
	clear_Bayer_information(cfa1);
	clear_Bayer_information(cfa2);
	clear_Bayer_information(cfa3);

	/* Update the sampling information */
	update_sampling_information(cfa0, 2.f);
	update_sampling_information(cfa1, 2.f);
	update_sampling_information(cfa2, 2.f);
	update_sampling_information(cfa3, 2.f);

	/* Update the filter information */
	update_filter_information(cfa0, "CFA0", TRUE);
	update_filter_information(cfa1, "CFA1", TRUE);
	update_filter_information(cfa2, "CFA2", TRUE);
	update_filter_information(cfa3, "CFA3", TRUE);

	/* Remove any WCS data */
	free_wcs(cfa0);
	free_wcs(cfa1);
	free_wcs(cfa2);
	free_wcs(cfa3);

	/* Update history */
	cfa0->history = g_slist_append(cfa0->history, g_strdup(_("CFA0 Bayer channel\n")));
	cfa1->history = g_slist_append(cfa1->history, g_strdup(_("CFA1 Bayer channel\n")));
	cfa2->history = g_slist_append(cfa2->history, g_strdup(_("CFA2 Bayer channel\n")));
	cfa3->history = g_slist_append(cfa3->history, g_strdup(_("CFA3 Bayer channel\n")));

	return 0;
}

int split_cfa_image_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *_, int threads) {
	int ret = 1;
	struct multi_output_data *multi_args = (struct multi_output_data *) args->user;
	struct _multi_split *multi_data = calloc(1, sizeof(struct _multi_split));
	multi_data->index = o;
	multi_data->images = calloc(5, sizeof(fits*));
	for (int i = 0 ; i < 4 ; i++) {
		multi_data->images[i] = calloc(1, sizeof(fits));
	}
	if (fit->type == DATA_USHORT) {
		ret = split_cfa_ushort(fit, multi_data->images[0], multi_data->images[1], multi_data->images[2], multi_data->images[3]);
	}
	else if (fit->type == DATA_FLOAT) {
		ret = split_cfa_float(fit, multi_data->images[0], multi_data->images[1], multi_data->images[2], multi_data->images[3]);
	}
	if (ret) {
		for (int i = 0 ; i < 4 ; i++) {
			clearfits(multi_data->images[i]);
			free(multi_data->images[i]);
		}
		free(multi_data->images);
		free(multi_data);
	} else {
#ifdef _OPENMP
		omp_set_lock(&args->lock);
#endif
		multi_args->processed_images = g_list_append(multi_args->processed_images, multi_data);
#ifdef _OPENMP
		omp_unset_lock(&args->lock);
#endif
		siril_log_debug("%s: processed images added to the save list (%d)\n", args->description, o);
	}
	return ret;
}

static int cfa_extract_compute_mem_limits(struct generic_seq_args *args, gboolean for_writer) {
	unsigned int MB_per_input_image, MB_per_output_image, MB_avail, required;
	int limit = compute_nb_images_fit_memory(args->seq, 1.0, FALSE, &MB_per_input_image, NULL, &MB_avail);
	const struct multi_output_data *cfa_args = (struct multi_output_data *) args->user;

	if (args->image_hook == extractHa_image_hook || args->image_hook == extractGreen_image_hook) {
		MB_per_output_image = max(1, MB_per_input_image / 4);
		required = 5 * MB_per_input_image / 4;
	}
	else if (args->image_hook == extractHaOIII_image_hook) {
		if (*(extraction_scaling*) cfa_args->user_data == SCALING_NONE) {
			required = 3 * MB_per_input_image / 2;
			MB_per_output_image = 5 * MB_per_input_image / 4;
		} else {
			if (*(extraction_scaling*) cfa_args->user_data == SCALING_HA_UP)
				MB_per_output_image = MB_per_input_image * 2;
			else MB_per_output_image = max(1, MB_per_input_image / 2);

			// Very slightly less for upscaling Ha but this is close enough
			required = 7 * MB_per_input_image / 2;
		}
	} else if (args->image_hook == split_cfa_image_hook) {
		required = 2 * MB_per_input_image;
		MB_per_output_image = MB_per_input_image;	// no writer for this split
	} else {
		required = MB_per_input_image;
		MB_per_output_image = MB_per_input_image;
		siril_log_error("unknown extraction type\n");
	}

	if (limit > 0) {
		int thread_limit = MB_avail / required;
		if (thread_limit > com.max_thread)
			thread_limit = com.max_thread;

		if (for_writer) {
			/* we allow the already allocated thread_limit images,
			 * plus how many images can be stored in what remains
			 * unused by the main processing */
			limit = thread_limit + (MB_avail - required * thread_limit) / MB_per_output_image;
		}
		else limit = thread_limit;
	}
	if (limit == 0) {
		gchar *mem_per_thread = g_format_size_full(required * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);
		gchar *mem_available = g_format_size_full(MB_avail * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);

		siril_log_error(_("%s: not enough memory to do this operation (%s required per image, %s considered available)\n"), args->description, mem_per_thread, mem_available);

		g_free(mem_per_thread);
		g_free(mem_available);
	} else {
		if (for_writer) {
			int max_queue_size = com.max_thread * 3;
			if (limit > max_queue_size)
				limit = max_queue_size;
		}
#ifdef _OPENMP
		siril_log_debug("Memory required per thread: %u MB, per image: %u MB, limiting to %d %s\n",
				required, MB_per_input_image, limit, for_writer ? "images" : "threads");
#else
		/* we still want the check of limit = 0 above */
		if (!for_writer)
			limit = 1;
		else if (limit > 3)
			limit = 3;
#endif
	}
	return limit;
}

void apply_split_cfa_to_sequence(struct multi_output_data *multi_args) {
	struct generic_seq_args *args = create_default_seqargs(multi_args->seq);
	args->filtering_criterion = seq_filter_included;
	args->nb_filtered_images = multi_args->seq->selnum;
	args->compute_mem_limits_hook = cfa_extract_compute_mem_limits;
	args->prepare_hook = extract_prepare_hook;
	args->image_hook = split_cfa_image_hook;
	args->has_output = TRUE;
	args->output_type = get_data_type(args->seq->bitpix);
	args->save_hook = multi_save;
	args->finalize_hook = multi_finalize;
	args->description = _("Split CFA");
	args->new_seq_prefix = NULL;
	args->user = multi_args;

	if (!start_in_new_thread(generic_sequence_worker, args)) {
		// multi_args->user_data not used in this operation, no need to free
		free_multi_args(multi_args);
		free_generic_seq_args(args, TRUE);
	}
}

/* ---- Single-image CFA extraction hook for generic_image_worker ---- */

void free_cfa_extract_args(void *p) {
	struct cfa_extract_args *args = (struct cfa_extract_args *)p;
	for (int i = 0; i < 4; i++)
		g_free(args->channel[i]);
	free(args);
}

int cfa_extract_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct cfa_extract_args *cfa = (struct cfa_extract_args *)args->user;
	int ret = 0;

	switch (cfa->operation) {
		case 0: { /* split_cfa */
			fits f0 = {0}, f1 = {0}, f2 = {0}, f3 = {0};
			if (fit->type == DATA_USHORT)
				ret = split_cfa_ushort(fit, &f0, &f1, &f2, &f3);
			else if (fit->type == DATA_FLOAT)
				ret = split_cfa_float(fit, &f0, &f1, &f2, &f3);
			else { ret = 1; break; }
			if (!ret) {
				if (fit->type == DATA_USHORT)
					ret = save1fits16(cfa->channel[0], &f0, 0) ||
					      save1fits16(cfa->channel[1], &f1, 0) ||
					      save1fits16(cfa->channel[2], &f2, 0) ||
					      save1fits16(cfa->channel[3], &f3, 0);
				else
					ret = save1fits32(cfa->channel[0], &f0, 0) ||
					      save1fits32(cfa->channel[1], &f1, 0) ||
					      save1fits32(cfa->channel[2], &f2, 0) ||
					      save1fits32(cfa->channel[3], &f3, 0);
			}
			clearfits(&f0); clearfits(&f1); clearfits(&f2); clearfits(&f3);
			break;
		}
		case 1: { /* extractHa */
			fits f_Ha = {0};
			if (fit->type == DATA_USHORT)
				ret = extractHa_ushort(fit, &f_Ha, cfa->pattern, cfa->scaling);
			else if (fit->type == DATA_FLOAT)
				ret = extractHa_float(fit, &f_Ha, cfa->pattern, cfa->scaling);
			else { ret = 1; break; }
			if (!ret)
				ret = (fit->type == DATA_USHORT) ?
				    save1fits16(cfa->channel[0], &f_Ha, 0) :
				    save1fits32(cfa->channel[0], &f_Ha, 0);
			clearfits(&f_Ha);
			break;
		}
		case 2: { /* extractHaOIII */
			fits f_Ha = {0}, f_OIII = {0};
			if (fit->type == DATA_USHORT)
				ret = extractHaOIII_ushort(fit, &f_Ha, &f_OIII, cfa->pattern, cfa->scaling, threads);
			else if (fit->type == DATA_FLOAT)
				ret = extractHaOIII_float(fit, &f_Ha, &f_OIII, cfa->pattern, cfa->scaling, threads);
			else { ret = 1; break; }
			if (!ret)
				ret = (fit->type == DATA_USHORT) ?
				    save1fits16(cfa->channel[0], &f_Ha, 0) || save1fits16(cfa->channel[1], &f_OIII, 0) :
				    save1fits32(cfa->channel[0], &f_Ha, 0) || save1fits32(cfa->channel[1], &f_OIII, 0);
			clearfits(&f_Ha);
			clearfits(&f_OIII);
			break;
		}
		case 3: { /* extractGreen */
			fits f_green = {0};
			if (fit->type == DATA_USHORT)
				ret = extractGreen_ushort(fit, &f_green, cfa->pattern);
			else if (fit->type == DATA_FLOAT)
				ret = extractGreen_float(fit, &f_green, cfa->pattern);
			else { ret = 1; break; }
			if (!ret)
				ret = (fit->type == DATA_USHORT) ?
				    save1fits16(cfa->channel[0], &f_green, 0) :
				    save1fits32(cfa->channel[0], &f_green, 0);
			clearfits(&f_green);
			break;
		}
		default:
			ret = 1;
	}
	return ret;
}

