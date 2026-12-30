// Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
// Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
// Reference site is https://siril.org
// SPDX-License-Identifier: GPL-3.0-or-later

#include "algos/background_extraction.h"
#include "algos/photometry.h"
#include "algos/PSF.h"
#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/masks.h"
#include "core/OS_utils.h"
#include "core/pixel_hash.h"
#include "core/proto.h"
#include "core/settings.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/undo.h"
/* gui_calls.h removed: all former direct calls now route through gui_iface */
#include "core/nde/nde_replay.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_script_scope.h"
#include "gui-gtk4/user_polygons.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_pythonmodule.h"
#ifdef _WIN32
#include "core/OS_utils.h"
#endif

#define FLIS_FRAME_ERROR N_("This sequence frame is a FLIS layered image, which cannot be part of a sequence")

typedef enum {
	UNKNOWN = 0,
	LIGHT = 1,
	DARK = 2,
	FLAT = 3,
	BIAS = 4
} imagetype_t;

// Helper macros
#define COPY_FLEN_STRING(str) \
	{ \
		size_t len = FLEN_VALUE; \
		if ((ptr + len) - start_ptr > maxlen) { \
			siril_log_debug("Error: Exceeded max length for COPY_FLEN_STRING at %s\n", #str); \
			return 1; \
		} \
		memset(ptr, 0, len); \
		memcpy((char*)ptr, str, len - 1); \
		((char*)ptr)[len - 1] = '\0';     /* Explicitly set null terminator */ \
		ptr += len; \
	}

#define COPY_STRING(str) \
	{ \
		size_t len = strlen(str) + 1; \
		if ((ptr + len) - start_ptr > maxlen) { \
			siril_log_debug("Error: Exceeded max length for COPY_STRING at %s\n", #str); \
			return 1; \
		} \
		memcpy((char*)ptr, str, len);     /* Copy including null terminator */ \
		ptr += len; \
	}

#define COPY_BE64(val, type) \
	{ \
		size_t len = sizeof(type); \
		if ((ptr + len) - start_ptr > maxlen) { \
			siril_log_debug("Error: Exceeded max length for COPY_BE64 at %s\n", #val); \
			return 1; \
		} \
		union { type v; uint64_t i; } conv; \
		conv.v = val; \
		uint64_t be = GUINT64_TO_BE(conv.i); \
		memcpy(ptr, &be, len); \
		ptr += len; \
	}

#define FROM_BE64_INTO(dest, val, type) \
do { \
	union { type v; uint64_t i; } conv; \
	memcpy(&conv.i, &val, sizeof(type)); \
	conv.i = GUINT64_FROM_BE(conv.i); \
	(dest) = conv.v; \
} while(0)

#define TO_BE64_INTO(dest, val, type) \
	do { \
		union { type v; uint64_t i; } conv; \
		conv.v = val; \
		conv.i = GUINT64_TO_BE(conv.i); \
		union { type v; uint64_t i; } result; \
		result.i = conv.i; \
		(dest) = result.v; \
	} while(0)

#define BOOL_FROM_BYTE(x) ((x) ? TRUE : FALSE)

static int keywords_to_py(fits *fit, unsigned char *ptr, size_t maxlen) {
	if (!fit || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;
	// Convert GDateTime to Unix timestamp
	int64_t date_ts = fit->keywords.date ? g_date_time_to_unix(fit->keywords.date) : 0;
	int64_t date_obs_ts = fit->keywords.date_obs ? g_date_time_to_unix(fit->keywords.date_obs) : 0;
	// Copy string fields
	COPY_FLEN_STRING(fit->keywords.program);
	COPY_FLEN_STRING(fit->keywords.filename);
	COPY_FLEN_STRING(fit->keywords.row_order);
	COPY_FLEN_STRING(fit->keywords.filter);
	COPY_FLEN_STRING(fit->keywords.image_type);
	COPY_FLEN_STRING(fit->keywords.object);
	COPY_FLEN_STRING(fit->keywords.instrume);
	COPY_FLEN_STRING(fit->keywords.telescop);
	COPY_FLEN_STRING(fit->keywords.observer);
	COPY_FLEN_STRING(fit->keywords.sitelat_str);
	COPY_FLEN_STRING(fit->keywords.sitelong_str);
	COPY_FLEN_STRING(fit->keywords.bayer_pattern);
	COPY_FLEN_STRING(fit->keywords.focname);
	COPY_FLEN_STRING(fit->keywords.wcsdata.objctra);
	COPY_FLEN_STRING(fit->keywords.wcsdata.objctdec);
	COPY_FLEN_STRING(fit->keywords.wcsdata.pltsolvd_comment);
	// Copy numeric values with proper byte order conversion. All
	// types shorter than 64bit are converted to 64bit types before
	// endianness conversion and transmission, to simplify the data
	COPY_BE64(1.0, double); // aligned to the code in fits_keywords.c
	COPY_BE64(0.0, double); // aligned to the code in fits_keywords.c
	COPY_BE64((uint64_t) fit->keywords.lo, uint64_t);
	COPY_BE64((uint64_t) fit->keywords.hi, uint64_t);
	COPY_BE64((double) fit->keywords.flo, double);
	COPY_BE64((double) fit->keywords.fhi, double);
	COPY_BE64(fit->keywords.data_max, double);
	COPY_BE64(fit->keywords.data_min, double);
	COPY_BE64(fit->keywords.pixel_size_x, double);
	COPY_BE64(fit->keywords.pixel_size_y, double);
	COPY_BE64((uint64_t) fit->keywords.binning_x, uint64_t);
	COPY_BE64((uint64_t) fit->keywords.binning_y, uint64_t);
	COPY_BE64(fit->keywords.expstart, double);
	COPY_BE64(fit->keywords.expend, double);
	COPY_BE64(fit->keywords.centalt, double);
	COPY_BE64(fit->keywords.centaz, double);
	COPY_BE64(fit->keywords.sitelat, double);
	COPY_BE64(fit->keywords.sitelong, double);
	COPY_BE64(fit->keywords.siteelev, double);
	COPY_BE64((int64_t) fit->keywords.bayer_xoffset, int64_t);
	COPY_BE64((int64_t) fit->keywords.bayer_yoffset, int64_t);
	COPY_BE64(fit->keywords.airmass, double);
	COPY_BE64(fit->keywords.focal_length, double);
	COPY_BE64(fit->keywords.flength, double);
	COPY_BE64(fit->keywords.iso_speed, double);
	COPY_BE64(fit->keywords.exposure, double);
	COPY_BE64(fit->keywords.aperture, double);
	COPY_BE64(fit->keywords.ccd_temp, double);
	COPY_BE64(fit->keywords.set_temp, double);
	COPY_BE64(fit->keywords.livetime, double);
	COPY_BE64((uint64_t) fit->keywords.stackcnt, uint64_t);
	COPY_BE64(fit->keywords.cvf, double);
	COPY_BE64((int64_t) fit->keywords.key_gain, int64_t);
	COPY_BE64((int64_t) fit->keywords.key_offset, int64_t);
	COPY_BE64((int64_t) fit->keywords.focuspos, int64_t);
	COPY_BE64((int64_t) fit->keywords.focussz, int64_t);
	COPY_BE64(fit->keywords.foctemp, double);
	COPY_BE64(date_ts, int64_t);
	COPY_BE64(date_obs_ts, int64_t);
	double ra = fit->keywords.wcsdata.ra;
	double dec = fit->keywords.wcsdata.dec;
	uint8_t solved = fit->keywords.wcsdata.pltsolvd;
	COPY_BE64(ra, double);
	COPY_BE64(dec, double);
	memcpy(ptr, &solved, sizeof(uint8_t));
	return 0;
}

static int fits_to_py(fits *fit, unsigned char *ptr, size_t maxlen) {
	if (!fit || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	// Copy numeric values with proper byte order conversion. All
	// types shorter than 64bit are converted to 64bit types before
	// endianness conversion and transmission, to simplify the data
	COPY_BE64((int64_t) fit->rx, int64_t);
	COPY_BE64((int64_t) fit->ry, int64_t);
	COPY_BE64((int64_t) fit->naxes[2], int64_t);
	COPY_BE64((int64_t) fit->bitpix, int64_t);
	COPY_BE64((int64_t) fit->orig_bitpix, int64_t);
	COPY_BE64((uint64_t) fit->checksum, uint64_t);
	COPY_BE64(fit->mini, double);
	COPY_BE64(fit->maxi, double);
	COPY_BE64((double) fit->neg_ratio, double);
	COPY_BE64((uint64_t) fit->top_down, uint64_t);
	COPY_BE64((uint64_t) fit->focalkey, uint64_t);
	COPY_BE64((uint64_t) fit->pixelkey, uint64_t);
	COPY_BE64((uint64_t) fit_get_color_managed(fit), uint64_t);
	return 0;
}

static int homography_to_py(const Homography* H, unsigned char *ptr, size_t maxlen) {
	if (!H || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64((double) H->h00, double);
	COPY_BE64((double) H->h01, double);
	COPY_BE64((double) H->h02, double);
	COPY_BE64((double) H->h10, double);
	COPY_BE64((double) H->h11, double);
	COPY_BE64((double) H->h12, double);
	COPY_BE64((double) H->h20, double);
	COPY_BE64((double) H->h21, double);
	COPY_BE64((double) H->h22, double);
	COPY_BE64((int64_t) H->pair_matched, int64_t);
	COPY_BE64((int64_t) H->Inliers, int64_t);
	return 0;
}

static int analysis_to_py(const double bgnoise, const double fwhm, const double wfwhm, const int64_t nbstars,
						  const double roundness, const int64_t imagetype, int64_t unix_timestamp,
						  const int64_t channels, const int64_t height, const int64_t width, const char *filter,
						  unsigned char *ptr, size_t maxlen) {
	if (!ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64(bgnoise, double);
	COPY_BE64(fwhm, double);
	COPY_BE64(wfwhm, double);
	COPY_BE64(nbstars, int64_t);
	COPY_BE64(roundness, double);
	COPY_BE64(imagetype, int64_t);
	COPY_BE64(unix_timestamp, int64_t);
	COPY_BE64(channels, int64_t);
	COPY_BE64(height, int64_t);
	COPY_BE64(width, int64_t);
	COPY_FLEN_STRING(filter);
	return 0;
}

static int sample_to_py(const background_sample *sample, unsigned char *ptr, size_t maxlen) {
	if (!sample || !ptr)
		return 1;
	unsigned char *start_ptr = ptr;

	COPY_BE64(sample->median[0], double);
	COPY_BE64(sample->median[1], double);
	COPY_BE64(sample->median[2], double);
	COPY_BE64(sample->mean, double);
	COPY_BE64(sample->min, double);
	COPY_BE64(sample->max, double);
	COPY_BE64((uint64_t) sample->size, uint64_t);
	COPY_BE64(sample->position.x, double);
	COPY_BE64(sample->position.y, double);
	COPY_BE64((uint64_t) sample->valid, uint64_t);
	return 0;
}

static int regdata_to_py(const regdata *regparam, unsigned char *ptr, size_t maxlen) {
	if (!regparam || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64((double) regparam->fwhm, double);
	COPY_BE64((double) regparam->weighted_fwhm, double);
	COPY_BE64((double) regparam->roundness, double);
	COPY_BE64(regparam->quality, double);
	COPY_BE64((double) regparam->background_lvl, double);
	COPY_BE64((int64_t) regparam->number_of_stars, int64_t);
	homography_to_py(&regparam->H, ptr, 11 * sizeof(double));
	return 0;
}

static int imgdata_to_py(const imgdata *imgparam, unsigned char* ptr, size_t maxlen) {
	if (!imgparam || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	int64_t date_obs_ts = imgparam->date_obs ? g_date_time_to_unix(imgparam->date_obs) : 0;
	COPY_BE64((int64_t) imgparam->filenum, int64_t);
	COPY_BE64((int64_t) imgparam->incl, int64_t);
	COPY_BE64((int64_t) date_obs_ts, int64_t);
	COPY_BE64((double) imgparam->airmass, double);
	COPY_BE64((int64_t) imgparam->rx, int64_t);
	COPY_BE64((int64_t) imgparam->ry, int64_t);
	return 0;
}

static int psfstar_to_py(const psf_star *data, unsigned char* ptr, size_t maxlen) {
	if (!data || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64(data->B, double);
	COPY_BE64(data->A, double);
	COPY_BE64(data->x0, double);
	COPY_BE64(data->y0, double);
	COPY_BE64(data->sx, double);
	COPY_BE64(data->sy, double);
	COPY_BE64(data->fwhmx, double);
	COPY_BE64(data->fwhmy, double);
	COPY_BE64(data->fwhmx_arcsec, double);
	COPY_BE64(data->fwhmy_arcsec, double);
	COPY_BE64(data->angle, double);
	COPY_BE64(data->rmse, double);
	COPY_BE64(data->sat, double);
	COPY_BE64((int64_t) data->R, int64_t);
	COPY_BE64((int64_t) data->has_saturated, int64_t);
	COPY_BE64(data->beta, double);
	COPY_BE64((int64_t) data->profile, int64_t);
	COPY_BE64(data->xpos, double);
	COPY_BE64(data->ypos, double);
	COPY_BE64(data->mag, double);
	COPY_BE64(data->Bmag, double);
	COPY_BE64(data->s_mag, double);
	COPY_BE64(data->s_Bmag, double);
	COPY_BE64(data->SNR, double);
	// photometry *phot not currently passed to python
	COPY_BE64((int64_t) data->phot_is_valid, int64_t);
	COPY_BE64(data->BV, double);
	COPY_BE64(data->B_err, double);
	COPY_BE64(data->A_err, double);
	COPY_BE64(data->x_err, double);
	COPY_BE64(data->y_err, double);
	COPY_BE64(data->sx_err, double);
	COPY_BE64(data->sy_err, double);
	COPY_BE64(data->ang_err, double);
	COPY_BE64(data->beta_err, double);
	COPY_BE64((int64_t) data->layer, int64_t);
	COPY_BE64(data->ra, double);
	COPY_BE64(data->dec, double);
	return 0;
}

static int seq_to_py(const sequence *seq, unsigned char* ptr, size_t maxlen) {
	if (!seq || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64((int64_t) seq->number, int64_t);
	COPY_BE64((int64_t) seq->selnum, int64_t);
	COPY_BE64((int64_t) seq->fixed, int64_t);
	COPY_BE64((int64_t) seq->nb_layers, int64_t);
	COPY_BE64((uint64_t) seq->rx, uint64_t);
	COPY_BE64((uint64_t) seq->ry, uint64_t);
	COPY_BE64((uint64_t) seq->is_variable, uint64_t);
	COPY_BE64((int64_t) seq->bitpix, int64_t);
	COPY_BE64((int64_t) seq->reference_image, int64_t);
	COPY_BE64((int64_t) seq->beg, int64_t);
	COPY_BE64((int64_t) seq->end, int64_t);
	COPY_BE64(seq->exposure, double);
	COPY_BE64((uint64_t) seq->fz, uint64_t);
	COPY_BE64((int64_t) seq->type, int64_t);
	COPY_BE64((uint64_t) seq->cfa_opened_monochrome, uint64_t);
	COPY_BE64((int64_t) seq->current, int64_t);
	COPY_STRING(seq->seqname);
	// Registration preview coords are not passed to python
	// The dirty and invalid reg flags are not passed to python
	// The photometry data is not currently passed to python
	return 0;
}

static int imstats_to_py(const imstats *stats, unsigned char* ptr, size_t maxlen) {
	if (!stats || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64(stats->total, int64_t);
	COPY_BE64(stats->ngoodpix, int64_t);
	COPY_BE64(stats->mean, double);
	COPY_BE64(stats->median, double);
	COPY_BE64(stats->sigma, double);
	COPY_BE64(stats->avgDev, double);
	COPY_BE64(stats->mad, double);
	COPY_BE64(stats->sqrtbwmv, double);
	COPY_BE64(stats->location, double);
	COPY_BE64(stats->scale, double);
	COPY_BE64(stats->min, double);
	COPY_BE64(stats->max, double);
	COPY_BE64(stats->normValue, double);
	COPY_BE64(stats->bgnoise, double);
	return 0;
}

static const char* log_color_to_str(LogColor color) {
	switch (color) {
		case LOG_RED:
			return "red";
		case LOG_SALMON:
			return "salmon";
		case LOG_GREEN:
			return "green";
		case LOG_BLUE:
			return "blue";
		case LOG_BOLD:
			return "bold";
		default:
			return NULL;
	}
}

static int distodata_to_py(const disto_params *disto, unsigned char* ptr, size_t maxlen) {
	if (!disto || !ptr)
		return 1;

	unsigned char *start_ptr = ptr;

	COPY_BE64((int64_t) disto->index, int64_t);
	COPY_BE64((double) disto->velocity.x, double);
	COPY_BE64((double) disto->velocity.y, double);
	if (disto->filename)
		COPY_STRING(disto->filename);
	return 0;
}


static gboolean get_config_value(const char* group, const char* key, config_type_t* type, void** value, size_t* value_size) {
	if (!group || !key || !type || !value || !value_size)
		return FALSE;

	// Get the value using the existing settings function
	const struct settings_access *desc = get_key_settings(group, key);
	if (!desc)
		return FALSE;

	// Example type determination based on key pattern or group
	// You'll need to adjust this logic based on your actual configuration system
	if (desc->type == STYPE_BOOL) {
		uint32_t* bool_val = g_malloc(sizeof(uint32_t));
		*bool_val = GUINT32_TO_BE(*(uint32_t*) desc->data);
		*type = CONFIG_TYPE_BOOL;
		*value = bool_val;
		*value_size = sizeof(uint32_t);
	}
	else if (desc->type == STYPE_INT) {
		gint32* int_val = g_malloc(sizeof(gint32));
		*int_val = GINT32_TO_BE(*(int*) desc->data);
		*type = CONFIG_TYPE_INT;
		*value = int_val;
		*value_size = sizeof(gint32);
	}
	else if (desc->type == STYPE_DOUBLE) {
		// Represented in network byte order
		size_t maxlen = sizeof(double);
		double* double_val = g_malloc(maxlen);
		unsigned char *ptr = (unsigned char*) double_val;
		unsigned char *start_ptr = ptr;
		COPY_BE64(*(double*) desc->data, double);
		*type = CONFIG_TYPE_DOUBLE;
		*value = double_val;
		*value_size = sizeof(double);
	}
	else if (desc->type == STYPE_STR || desc->type == STYPE_STRDIR) {
		*type = CONFIG_TYPE_STR;
		const gchar* const_val = *(gchar**) desc->data;
		if (const_val && const_val[0] != '\0') {
			*value = g_strdup(const_val);
			*value_size = strlen((gchar*) *value) + 1;
		} else {
			*value = g_strdup("(not set)");
			*value_size = strlen(*value);
		}
	}
	else if (desc->type == STYPE_STRLIST) {
		GSList *list = *((GSList**)desc->data);
		GSList *iter = list;
		size_t total_size = 0;
		while (iter && iter->data && ((gchar*)iter->data)[0] != '\0') {
			g_strstrip((gchar*) iter->data); // Remove whitespace
			total_size += strlen((gchar*) iter->data) + 1;
			iter = iter->next;
		}
		total_size += 1; // Final null terminator

		char* list_val = g_malloc(total_size);
		char* ptr = list_val;
		iter = list;
		while (iter && iter->data && ((gchar*)iter->data)[0] != '\0') {
			size_t len = strlen((gchar*) iter->data) + 1;
			memcpy(ptr, (gchar*) iter->data, len);
			ptr += len;
			iter = iter->next;
		}
		*ptr = '\0';

		*type = CONFIG_TYPE_STRLIST;
		*value = list_val;
		*value_size = total_size;
	}
	else {
		// Unknown type, report an error
		*type = CONFIG_TYPE_STR;
		*value = g_strdup(_("Unknown config type"));
		*value_size = strlen(*value) + 1;
	}

	return TRUE;
}

siril_plot_data* unpack_plot_data(const uint8_t* buffer, size_t buffer_size) {
	size_t offset = 0;

	// Allocate the main plot data structure
	siril_plot_data* plot_data = init_siril_plot_data();
	if (!plot_data)
		return NULL;

	/* The buffer is an untrusted, attacker-sized shared-memory region, so every
	 * read is bounds-checked against buffer_size. NEED(n) guarantees n bytes
	 * remain at offset (overflow-safe); READ_STR copies a NUL-terminated string
	 * that must terminate inside the buffer. Any violation jumps to unpack_fail,
	 * which frees everything built so far. Loop-local buffers are declared up
	 * front so that path can free a partially-built series. */
	gchar *series_label = NULL;
	double *xdata = NULL, *ydata = NULL, *nerror = NULL, *perror = NULL;

#define NEED(n) do { \
		size_t needbytes = (size_t)(n); \
		if (needbytes > buffer_size || offset > buffer_size - needbytes) \
			goto unpack_fail; \
	} while (0)
#define READ_STR(dst) do { \
		if (offset >= buffer_size) goto unpack_fail; \
		const void *nulp = memchr(buffer + offset, '\0', buffer_size - offset); \
		if (!nulp) goto unpack_fail; \
		size_t slen = (const uint8_t*)nulp - (buffer + offset); \
		(dst) = g_strndup((const char*)buffer + offset, slen); \
		offset += slen + 1; \
	} while (0)

	if (!buffer)
		goto unpack_fail;

	// Unpack title, axis labels and savename (null-terminated strings)
	READ_STR(plot_data->title);
	READ_STR(plot_data->xlabel);
	READ_STR(plot_data->ylabel);
	READ_STR(plot_data->savename);

	// Unpack show_legend (as a single byte)
	NEED(sizeof(uint8_t));
	plot_data->show_legend = BOOL_FROM_BYTE(buffer[offset]);
	offset += sizeof(uint8_t);

	// Unpack number of series (network byte-order)
	NEED(sizeof(uint32_t));
	uint32_t num_series;
	memcpy(&num_series, buffer + offset, sizeof(uint32_t));
	num_series = GUINT32_FROM_BE(num_series);
	offset += sizeof(uint32_t);
	// Lenient sanity bound: each series consumes several bytes, so there cannot
	// be more series than bytes in the buffer (also caps the loop count).
	if (num_series > buffer_size)
		goto unpack_fail;

	NEED(sizeof(uint8_t));
	gboolean datamin_set = BOOL_FROM_BYTE(buffer[offset]);
	offset += sizeof(uint8_t);
	if (datamin_set) {
		point datamin;
		double x_BE, y_BE;
		NEED(2 * sizeof(double));
		memcpy(&x_BE, buffer + offset, sizeof(double));
		offset += sizeof(double);
		FROM_BE64_INTO(datamin.x, x_BE, double);
		memcpy(&y_BE, buffer + offset, sizeof(double));
		offset += sizeof(double);
		FROM_BE64_INTO(datamin.y, y_BE, double);
		memcpy(&plot_data->datamin, &datamin, sizeof(point));
	}

	NEED(sizeof(uint8_t));
	gboolean datamax_set = BOOL_FROM_BYTE(buffer[offset]);
	offset += sizeof(uint8_t);
	if (datamax_set) {
		point datamax;
		double x_BE, y_BE;
		NEED(2 * sizeof(double));
		memcpy(&x_BE, buffer + offset, sizeof(double));
		offset += sizeof(double);
		FROM_BE64_INTO(datamax.x, x_BE, double);
		memcpy(&y_BE, buffer + offset, sizeof(double));
		offset += sizeof(double);
		FROM_BE64_INTO(datamax.y, y_BE, double);
		memcpy(&plot_data->datamax, &datamax, sizeof(point));
	}

	// Unpack series data
	for (uint32_t series_idx = 0; series_idx < num_series; series_idx++) {
		// Read series label
		READ_STR(series_label);

		// Unpack with_errors (as a single byte) - errorbar series or not
		NEED(sizeof(uint8_t));
		gboolean with_errors = BOOL_FROM_BYTE(buffer[offset]);
		offset += sizeof(uint8_t);

		// Read number of points (network byte-order)
		NEED(sizeof(uint32_t));
		uint32_t num_points;
		memcpy(&num_points, buffer + offset, sizeof(uint32_t));
		num_points = GUINT32_FROM_BE(num_points);
		if (num_points > get_available_memory() / 64)
			goto unpack_fail;   // would use more than ~half the available memory
		offset += sizeof(uint32_t);

		// Read plot type (network byte-order)
		NEED(sizeof(uint32_t));
		uint32_t plot_type;
		memcpy(&plot_type, buffer + offset, sizeof(uint32_t));
		plot_type = GUINT32_FROM_BE(plot_type);
		offset += sizeof(uint32_t);

		// Ensure all point bytes are present before allocating/reading them.
		// num_points is bounded above, so this product cannot overflow size_t.
		size_t doubles_per_point = with_errors ? 4 : 2;
		NEED((size_t)num_points * doubles_per_point * sizeof(double));

		// Create a new dataseries and add it to plot_data
		xdata = malloc(num_points * sizeof(double));
		ydata = malloc(num_points * sizeof(double));
		nerror = with_errors ? malloc(num_points * sizeof(double)) : NULL;
		perror = with_errors ? malloc(num_points * sizeof(double)) : NULL;
		if (num_points > 0 && (!xdata || !ydata || (with_errors && (!nerror || !perror))))
			goto unpack_fail;

		// Read coordinates (network byte-order). All bytes are guaranteed
		// present by the NEED() above.
		for (uint32_t point_idx = 0; point_idx < num_points; point_idx++) {
			double x, y, x_BE, y_BE, ne, pe, ne_BE, pe_BE;

			memcpy(&x_BE, buffer + offset, sizeof(double));
			offset += sizeof(double);
			FROM_BE64_INTO(x, x_BE, double);
			xdata[point_idx] = x;

			memcpy(&y_BE, buffer + offset, sizeof(double));
			offset += sizeof(double);
			FROM_BE64_INTO(y, y_BE, double);
			ydata[point_idx] = y;

			if (with_errors) {
				memcpy(&ne_BE, buffer + offset, sizeof(double));
				offset += sizeof(double);
				FROM_BE64_INTO(ne, ne_BE, double);
				nerror[point_idx] = ne;

				memcpy(&pe_BE, buffer + offset, sizeof(double));
				offset += sizeof(double);
				FROM_BE64_INTO(pe, pe_BE, double);
				perror[point_idx] = pe;
			}
		}

		// Add to plot list (assuming simple xy plot)
		siril_plot_add_xydata(plot_data, series_label, num_points, xdata, ydata, perror, nerror);
		siril_plot_set_nth_plot_type(plot_data, series_idx+1, (enum kplottype) plot_type);
		g_free(series_label); series_label = NULL;
		free(xdata);  xdata  = NULL;
		free(ydata);  ydata  = NULL;
		free(nerror); nerror = NULL;
		free(perror); perror = NULL;
	}

	plot_data->plottype = KPLOT_LINES;  // Default plot type
	return plot_data;

unpack_fail:
	g_free(series_label);
	free(xdata);
	free(ydata);
	free(nerror);
	free(perror);
	free_siril_plot_data(plot_data);
	return NULL;
#undef NEED
#undef READ_STR
}

/* Answer with the shared memory made by handle_pixeldata_request() or
 * handle_rawdata_request().  Without it they have already sent an error. */
static gboolean send_shm_info(Connection *conn, const shared_memory_info_t *info) {
	return !info || send_response(conn, STATUS_OK, (const char *)info, sizeof(*info));
}

/**
* Process the received connection data
*/
/* Nothing can change the image while a step of its history is being edited:
 * answer with an error.  Returns TRUE if so, with the result of sending it. */
static gboolean refused_during_step_edit(Connection *conn, const char *what, gboolean *sent) {
	if (!nde_amend_refuses_op(what))
		return FALSE;
	const char *msg = _("A step of the edit history is being edited, the image cannot be changed");
	*sent = send_response(conn, STATUS_ERROR, msg, strlen(msg));
	return TRUE;
}

/* The same for the pixels and the mask, which also belong to a layer that may be
 * locked. */
static gboolean refused_on_active_layer(Connection *conn, const char *what, gboolean *sent) {
	if (refused_during_step_edit(conn, what, sent))
		return TRUE;
	if (!flis_fit_lock_refuses_op(gfit, what))
		return FALSE;
	const char *msg = _("The active layer is locked, its pixels and its mask cannot be changed");
	*sent = send_response(conn, STATUS_ERROR, msg, strlen(msg));
	return TRUE;
}

static void process_request(Connection* conn, const gchar* buffer, gsize length);

/* The selection is on the canvas, scripts use coordinates of the active layer, as
 * for its pixels.  FALSE if no part of it is on the layer. */
static gboolean selection_in_layer(rectangle *sel) {
	if (sel->w <= 0 || sel->h <= 0 || !is_current_image_flis())
		return TRUE;
	return flis_display_to_active_layer_rect(sel, sel, TRUE);
}

/* The polygons of the user are on the canvas like the selection.  @one, or if it
 * is NULL all in @list, as serialized for a script. */
static uint8_t *serialize_polygons_in_layer(const UserPolygon *one, GSList *list, size_t *size) {
	gint ox, oy;
	flis_active_layer_offset(&ox, &oy);
	GSList single = { .data = (gpointer)one, .next = NULL };
	GSList *moved = NULL;
	for (GSList *l = one ? &single : list; l; l = l->next) {
		const UserPolygon *p = l->data;
		UserPolygon *copy = g_new(UserPolygon, 1);
		*copy = *p;
		copy->points = g_new(point, MAX(p->n_points, 1));
		for (int i = 0; i < p->n_points; i++)
			copy->points[i] = (point){ p->points[i].x - ox, p->points[i].y - oy };
		moved = g_slist_append(moved, copy);
	}
	uint8_t *out = one ? serialize_polygon(moved->data, size) : serialize_polygon_list(moved, size);
	for (GSList *l = moved; l; l = l->next) {
		g_free(((UserPolygon *)l->data)->points);
		g_free(l->data);
	}
	g_slist_free(moved);
	return out;
}

void process_connection(Connection* conn, const gchar* buffer, gsize length) {
	/* These change something of the image without claiming the processing
	 * thread, which can't be done while a dialog shows a preview. */
	gboolean changes_image = FALSE;
	if (length >= sizeof(CommandHeader)) {
		switch (((CommandHeader *)buffer)->command) {
		case CMD_UNDO_SAVE_STATE:
		case CMD_SET_IMAGE_HEADER:
		case CMD_SET_IMAGE_ICCPROFILE:
		case CMD_SET_IMAGE_MASK:
		case CMD_SET_IMAGE_MASK_STATE:
		case CMD_MASK_UPDATE_POLYGON:
			changes_image = TRUE;
			break;
		default:
			break;
		}
	}
	if (changes_image)
		gui_iface.preview_op_begin();
	process_request(conn, buffer, length);
	if (changes_image)
		gui_iface.preview_op_end(TRUE);
}

/* The user was told already */
static gboolean refuse_for_storage(Connection *conn) {
	const char *error_msg = _("The image is not changed, because what undo and the edit history need could not "
			"be stored in the swap folder. Its disk may be full");
	return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
}

/* What readers of plain images find in a FLIS file is its thumbnail, in 8 bits.  The
 * layers can only be put together in the open image. */
static gboolean refused_flis_file(Connection *conn, const char *filepath, gboolean *success) {
	if (!is_flis_file(filepath))
		return FALSE;
	const char *error_msg = _("This is a FLIS file: its layers can only be read by opening it, "
			"for example with the command load. Save the flattened image as FITS to read it from a file");
	*success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	return TRUE;
}

static void process_request(Connection* conn, const gchar* buffer, gsize length) {
	if (length < sizeof(CommandHeader)) {
		siril_log_error(_("Received incomplete command header\n"));
		return;
	}

	// Get command header
	CommandHeader* header = (CommandHeader*)buffer;
	int32_t payload_length = GINT32_FROM_BE(header->length);  // Convert from network byte order
	// Verify we have complete message
	if (length < sizeof(CommandHeader) + payload_length) {
		siril_log_error(_("Received incomplete command payload: length = %u, expected %u\n"), length, payload_length);
		return;
	}
	// Get payload
	const char* payload = buffer + sizeof(CommandHeader);
	gboolean success = FALSE;

	// Process commands
	switch (header->command) {
		case CMD_GET_DIMENSIONS: {
			gboolean result = single_image_is_loaded();

			if (result) {
				// Prepare the response data: width (gfit->rx), height (gfit->ry), and channels (gfit->naxes[2])
				uint8_t response_data[12]; // 3 x 4 bytes for width, height, and channels

				// Convert the integers to BE format for consistency across the UNIX socket
				fits *fit = gfit_reader_lock();
				uint32_t width_BE = GUINT32_TO_BE(fit->rx);
				uint32_t height_BE = GUINT32_TO_BE(fit->ry);
				uint32_t channels_BE = GUINT32_TO_BE(fit->naxes[2]);
				g_rw_lock_reader_unlock(&fit->rwlock);

				// Copy the packed data into the response buffer
				memcpy(response_data, &width_BE, sizeof(uint32_t));      // First 4 bytes: width
				memcpy(response_data + 4, &height_BE, sizeof(uint32_t)); // Next 4 bytes: height
				memcpy(response_data + 8, &channels_BE, sizeof(uint32_t)); // Final 4 bytes: channels

				// Send success response with dimensions
				success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to retrieve image dimensions - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_SELECTION: {
			gboolean result = single_image_is_loaded() || sequence_is_loaded();

			if (result) {
				g_mutex_lock(&com.mutex);
				rectangle sel = com.selection;
				g_mutex_unlock(&com.mutex);
				if ((sel.w == 0 && sel.h == 0) || !selection_in_layer(&sel)) {
					// No selection: return STATUS_NONE and sirilpy will return None
					success = send_response(conn, STATUS_NONE, NULL, 0);
					break;
				}
				// Prepare the response data
				uint8_t response_data[16]; // 4 x 4 bytes for x,y, w, h

				// Convert the integers to BE format for consistency across the UNIX socket
				uint32_t x_BE = GUINT32_TO_BE(sel.x);
				uint32_t y_BE = GUINT32_TO_BE(sel.y);
				uint32_t w_BE = GUINT32_TO_BE(sel.w);
				uint32_t h_BE = GUINT32_TO_BE(sel.h);

				// Copy the packed data into the response buffer
				memcpy(response_data, &x_BE, sizeof(uint32_t));
				memcpy(response_data + 4, &y_BE, sizeof(uint32_t));
				memcpy(response_data + 8, &w_BE, sizeof(uint32_t));
				memcpy(response_data + 12, &h_BE, sizeof(uint32_t));

				// Send success response with dimensions
				success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to retrieve image dimensions - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_ACTIVE_VPORT: {
			gboolean result = single_image_is_loaded();

			if (result) {
				// Prepare the response data: width (gfit->rx), height (gfit->ry), and channels (gfit->naxes[2])
				uint8_t response_data[4]; // 4 bytes for int

				// Convert the integers to BE format for consistency across the UNIX socket
				uint32_t vport_BE = GUINT32_TO_BE(gui_iface.get_active_vport());

				// Copy the packed data into the response buffer
				memcpy(response_data, &vport_BE, sizeof(uint32_t));

				// Send success response with dimensions
				success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to retrieve current vport - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_SELECTION: {
			gboolean result = single_image_is_loaded() || sequence_is_loaded();
			if (result) {
				if (payload_length == 16) {
					rectangle region_BE = *(rectangle*) payload;
					rectangle selection = {GUINT32_FROM_BE(region_BE.x),
										GUINT32_FROM_BE(region_BE.y),
										GUINT32_FROM_BE(region_BE.w),
										GUINT32_FROM_BE(region_BE.h)};
					fits *fit = gfit_reader_lock();
					guint32 image_rx = fit->rx;
					guint32 image_ry = fit->ry;
					g_rw_lock_reader_unlock(&fit->rwlock);
					/* selection fields are unsigned; compare with subtraction
					 * (no addition) to avoid uint32 overflow, and only commit
					 * the selection when it is fully inside the image. */
					if (selection.x >= image_rx || selection.y >= image_ry ||
								selection.w > image_rx - selection.x ||
								selection.h > image_ry - selection.y) {
						const char* error_msg = _("Failed to set selection - selection exceeds image bounds");
						success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
						if (!success)
							siril_log_debug("Error in send_response\n");
					} else {
						/* scripts use coordinates of the active layer */
						if (selection.w > 0 && selection.h > 0 && is_current_image_flis() && !flis_active_layer_to_canvas_rect(&selection, &selection)) {
							const char* error_msg = _("Failed to set selection - no part of this area is on the canvas");
							success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
							break;
						}
						memcpy(&com.selection, &selection, sizeof(rectangle));
						if (!com.headless)
							gui_iface.new_selection_zone();
						success = send_response(conn, STATUS_OK, NULL, 0);
					}
				}
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to set selection - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_PIXELDATA: {
			if (payload_length == 2) {
				gboolean as_preview = (gboolean) (uint8_t) payload[0];
				gboolean linked = (gboolean) (uint8_t) payload[1];
				fits *fit = gfit_reader_lock();
				rectangle region = {0, 0, fit->rx, fit->ry};
				shared_memory_info_t *info = handle_pixeldata_request(conn, fit, region, as_preview, linked);
				g_rw_lock_reader_unlock(&fit->rwlock);
				// Send shared memory info to Python
				success = send_shm_info(conn, info);
				free(info);
			} else {
				const char* error_msg = _("Incorrect payload");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_STAR_IN_SELECTION: {
			gboolean error_occurred = FALSE;
			gboolean centred = FALSE;
			int layer = 0;
			rectangle selection;
			const guint32 SENTINEL_VALUE = 0xFFFFFFFF;

			// Always expect 24 bytes: x, y, w, h, channel, centred_flag
			if (payload_length != 24) {
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Unpack the payload
			guint32 x_BE = *((guint32*) payload);
			guint32 y_BE = *((guint32*) (payload + 4));
			guint32 w_BE = *((guint32*) (payload + 8));
			guint32 h_BE = *((guint32*) (payload + 12));
			guint32 channel_BE = *((guint32*) (payload + 16));
			guint32 centred_BE = *((guint32*) (payload + 20));

			guint32 x = GUINT32_FROM_BE(x_BE);
			guint32 y = GUINT32_FROM_BE(y_BE);
			guint32 w = GUINT32_FROM_BE(w_BE);
			guint32 h = GUINT32_FROM_BE(h_BE);
			guint32 channel_val = GUINT32_FROM_BE(channel_BE);
			centred = GUINT32_FROM_BE(centred_BE) != 0;

			// Check if shape was provided (not sentinel values)
			gboolean shape_provided = (x != SENTINEL_VALUE && y != SENTINEL_VALUE &&
									w != SENTINEL_VALUE && h != SENTINEL_VALUE);

			if (shape_provided) {
				// Use provided shape
				selection = (rectangle) {x, y, w, h};
 			} else {
				// Use current selection from com.selection
				memcpy(&selection, &com.selection, sizeof(rectangle));
				if (!selection_in_layer(&selection))
					memset(&selection, 0, sizeof(rectangle));	// as without a selection
 			}
			// Determine layer/channel
			if (channel_val != SENTINEL_VALUE) {
				layer = channel_val;
 			} else {
				// Default behavior: use current viewport in GUI mode, or channel 0 in headless
 				layer = gui_iface.get_channel_for_vport();
 			}
			// Check for an invalid selection
			if (selection.x < 0 || selection.w < 5 || selection.w > 300 ||
						selection.h < 5 || selection.h > 300 || selection.y < 0) {
				const char* error_msg = _("Invalid selection");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Check if we need to adjust the selection to fit the image
			fits *fit = gfit_reader_lock();
			if (centred) {
				// When centred, we need to preserve the centre position while clipping
				int center_x = selection.x + selection.w / 2;
				int center_y = selection.y + selection.h / 2;

				// Clip width and height to fit image
				if (selection.x + selection.w > fit->rx) {
					selection.w = fit->rx - selection.x;
				}
				if (selection.y + selection.h > fit->ry) {
					selection.h = fit->ry - selection.y;
				}
				if (selection.x < 0) {
					selection.w += selection.x;  // Reduce width by the amount we're shifting right
					selection.x = 0;
				}
				if (selection.y < 0) {
					selection.h += selection.y;  // Reduce height by the amount we're shifting up
					selection.y = 0;
				}

				// Now adjust x and y to maintain the original centre
				int new_center_x = selection.x + selection.w / 2;
				int new_center_y = selection.y + selection.h / 2;
				selection.x += (center_x - new_center_x);
				selection.y += (center_y - new_center_y);

				// Final bounds check to ensure we haven't gone out of bounds
				selection.x = max(0, min(selection.x, (int)fit->rx - selection.w));
				selection.y = max(0, min(selection.y, (int)fit->ry - selection.h));
			} else {
				// Original behavior: just clip the width and height
				if (selection.x + selection.w > fit->rx - 1)
					selection.w = max(0, fit->rx - 1 - selection.x);
				if (selection.y + selection.h > fit->ry - 1)
					selection.h = max(0, fit->ry - 1 - selection.y);
			}

			if (selection.w < 5 || selection.h < 5) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Selection too close to edge of image");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			if (layer < 0 || layer >= fit->naxes[2]) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Invalid channel");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			starprofile profile = com.pref.starfinder_conf.profile;
			psf_error error = PSF_NO_ERR;
			// For get_star_in_selection we will do photometry to get more accurate mag, s_mag, SNR
			struct phot_config *ps = phot_set_adjusted_for_image(fit);
			psf_star *psf = psf_get_minimisation(fit, layer, &selection, TRUE, centred, ps, TRUE, profile, &error);
			free(ps); // Free the struct used for photometry
			if (!psf || (error && error != PSF_ERR_INVALID_PIX_VALUE)) { // Allow PSF_ERR_INVALID_PIX_VALUE as this just indicates photometry
																		 // failed on a saturated star. We still return the PSF, just with
																		 // phot_is_valid == False
				free_psf(psf);
				error_occurred = TRUE;
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Failed to find a star");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			// Set xpos and ypos as these are not set by minimisation
			psf->xpos = selection.x + psf->x0;
			psf->ypos = selection.y + selection.h - psf->y0;
			// Set RA and dec if there is a plate solution
			if (fit->keywords.wcslib) {
				double fx, fy;
				display_to_siril(psf->xpos, psf->ypos, &fx, &fy, fit->ry);
				pix2wcs2(fit->keywords.wcslib, fx, fy, &psf->ra, &psf->dec);
				// ra and dec = -1 is the error code
			}
			g_rw_lock_reader_unlock(&fit->rwlock);

			const size_t psf_star_size = 37 * sizeof(double);
			unsigned char* star = g_try_malloc0(psf_star_size);
			unsigned char* ptr = star;
			if (psfstar_to_py(psf, ptr, psf_star_size)) {
				error_occurred = TRUE;
				const char* error_msg = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			if(!error_occurred) {
				success = send_response(conn, STATUS_OK, star, psf_star_size);
			}

			g_free(star);
			break;
		}

		case CMD_GET_STATS_FOR_SELECTION: {
			int layer = 0;
			rectangle selection = { 0 };

			fits *fit = gfit_reader_lock();
			if (payload_length == 16 || payload_length == 20) {
				// Shape provided (with or without channel)
				rectangle region_BE = *(rectangle*) payload;
				selection = (rectangle) {GUINT32_FROM_BE(region_BE.x),
									GUINT32_FROM_BE(region_BE.y),
									GUINT32_FROM_BE(region_BE.w),
									GUINT32_FROM_BE(region_BE.h)};
				if (!area_is_in_image(&selection, fit)) {
					g_rw_lock_reader_unlock(&fit->rwlock);
					const char* error_msg = _("Invalid region: selection breaches image dimensions");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
			} else {
				// No shape provided, use current selection
				memcpy(&selection, &com.selection, sizeof(rectangle));
				if (!selection_in_layer(&selection))
					memset(&selection, 0, sizeof(rectangle));	// as without a selection
			}

			// Determine layer/channel
			if (payload_length == 20) {
				// Shape + channel provided
				layer = GUINT32_FROM_BE(*((int*) payload + 4));
			} else if (payload_length == 4) {
				// Only channel provided
				layer = GUINT32_FROM_BE(*(int*) payload);
			} else {
				// No channel specified, use default
				layer = gui_iface.get_channel_for_vport();
			}

			// Check an image is loaded
			if (!single_image_is_loaded()) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Check if channel is valid
			if (layer >= fit->naxes[2]) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Invalid channel");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}

			// Check selection is valid
			if (!area_is_in_image(&selection, fit) || (gint64)selection.w * selection.h < 3) {
					g_rw_lock_reader_unlock(&fit->rwlock);
					const char* error_msg = _("Invalid selection");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
			}

			// Compute stats
			imstats *stats = statistics(NULL, -1, fit, layer, &selection, STATS_MAIN, MULTI_THREADED);
			g_rw_lock_reader_unlock(&fit->rwlock);
			const size_t total_size = 14 * sizeof(double);
			unsigned char* response_buffer = g_try_malloc0(total_size);
			unsigned char* ptr = response_buffer;
			if (imstats_to_py(stats, ptr, total_size)) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			free_stats(stats);
			g_free(response_buffer);
			break;
		}

		case CMD_GET_PIXELDATA_REGION: {
			if (payload_length == 18) {
				gboolean as_preview = (gboolean) (uint8_t) payload[0];
				gboolean linked = (gboolean) (uint8_t) payload[1];
				unsigned char* rectptr = (unsigned char*) payload + 2;
				rectangle region_BE = *(rectangle*) rectptr;
				rectangle region = {GUINT32_FROM_BE(region_BE.x),
									GUINT32_FROM_BE(region_BE.y),
									GUINT32_FROM_BE(region_BE.w),
									GUINT32_FROM_BE(region_BE.h)};
				fits *fit = gfit_reader_lock();
				shared_memory_info_t *info = handle_pixeldata_request(conn, fit, region, as_preview, linked);
				g_rw_lock_reader_unlock(&fit->rwlock);
				success = send_shm_info(conn, info);
				free(info);
			} else {
				const char* error_msg = _("Incorrect payload");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_RELEASE_SHM: {
			if (payload_length >= sizeof(shared_memory_info_t)) {
				shared_memory_info_t* finished_payload = (shared_memory_info_t*) payload;
				cleanup_shm_allocation(conn, finished_payload->shm_name);
				// Send acknowledgment
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				const char* error_msg = _("Invalid FINISHED_WITH_SHM payload");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SEND_COMMAND: {
			// Ensure null-terminated string for command
			char* cmd = g_strndup(payload, payload_length);
			com.python_command = TRUE;
			processing_take_own_lock_refusal();
			int retval = processcommand(cmd, TRUE);
			com.python_command = FALSE;
			if (processing_take_own_lock_refusal())
				retval = CMD_THREAD_RUNNING;	// whatever the command made of it
			g_free(cmd);

			// Send response based on command execution
			// We always return STATUS_OK (this is handled by _request_data)
			// but return the actual retval as the payload (this is handled
			// by cmd() and results in exception raising for anything except
			// CMD_OK or CMD_NO_WAIT)
			int32_t be_retval = GINT32_TO_BE(retval);
			success = send_response(conn, STATUS_OK, &be_retval, sizeof(int32_t));
			break;
		}

		case CMD_GET_IS_IMAGE_LOADED: {
			int32_t loaded = GINT32_TO_BE((int32_t) single_image_is_loaded());
			success = send_response(conn, STATUS_OK, &loaded, sizeof(int));
			break;
		}

		case CMD_GET_IS_SEQUENCE_LOADED: {
			int32_t loaded = GINT32_TO_BE((int32_t) sequence_is_loaded());
			success = send_response(conn, STATUS_OK, &loaded, sizeof(int));
			break;
		}

		case CMD_LOG_MESSAGE: {
			if (payload_length < 3) { // Color byte plus at least one char plus null termination
				success = send_response(conn, STATUS_ERROR, "Empty log message", 0);
				break;
			}

			// Extract the color from the first byte
			LogColor color = (LogColor) payload[0];

			// Create null-terminated string from remaining payload
			char* log_msg = g_strndup(payload + 1, payload_length - 1);
			siril_log_literal_color_message(log_msg, log_color_to_str(color));  // Assuming function name updated to handle color
			g_free(log_msg);

			// Send success response
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_ERROR_MESSAGEBOX: // fallthrough intentional
		case CMD_ERROR_MESSAGEBOX_MODAL:
		case CMD_WARNING_MESSAGEBOX:
		case CMD_WARNING_MESSAGEBOX_MODAL:
		case CMD_INFO_MESSAGEBOX:
		case CMD_INFO_MESSAGEBOX_MODAL: {
			// Set the title and type
			SirilMessageType type;
			const gchar *title;
			switch (header->command) {
				case CMD_ERROR_MESSAGEBOX:
				case CMD_ERROR_MESSAGEBOX_MODAL:
					type = SIRIL_MSG_ERROR;
					title = _("Error");
					break;
				case CMD_WARNING_MESSAGEBOX:
				case CMD_WARNING_MESSAGEBOX_MODAL:
					type = SIRIL_MSG_WARNING;
					title = _("Warning");
					break;
				case CMD_INFO_MESSAGEBOX:
				case CMD_INFO_MESSAGEBOX_MODAL:
					type = SIRIL_MSG_INFO;
					title = _("Information");
					break;
				default:
					type = SIRIL_MSG_INFO;
					title = _("Unknown dialog type");
			}
			// Ensure null-terminated string for log message
			char* log_msg = g_strndup(payload, payload_length);

			// If we are headless we can't use a siril_message_dialog, so we just print the message to the log
			if (com.headless) {
				if (type == SIRIL_MSG_INFO)
					siril_log_message("%s", log_msg);
				else if (type == SIRIL_MSG_WARNING)
					siril_log_warning("%s", log_msg);
				else if (type == SIRIL_MSG_ERROR)
					siril_log_error("%s", log_msg);
				g_free(log_msg);
				success = send_response(conn, STATUS_OK, NULL, 0);
				break;
			}

			siril_log_debug("Executing message dialog\n");
			switch (header->command) {
				case CMD_ERROR_MESSAGEBOX_MODAL:
				case CMD_WARNING_MESSAGEBOX_MODAL:
				case CMD_INFO_MESSAGEBOX_MODAL:
					// Blocks this worker thread until the user dismisses the dialog,
					// so the client's response (and script execution) waits too.
					gui_iface.message_dialog_modal(type, title, log_msg);
					break;
				default:
					gui_iface.message_dialog(type, title, log_msg);
					break;
			}
			g_free(log_msg);

			// Send success response
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_UNDO_SAVE_STATE: {
			if (refused_during_step_edit(conn, _("Saving an undo state"), &success))
				break;
			if (single_image_is_loaded()) {
				if (com.headless) {
					const char* error_msg = _("Undo not supported in headless mode");
					success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
					break;
				}
				if (processing_is_reserved_for_replay()) {
					/* NDE replay re-run: gfit temporarily holds intermediate
					 * replay state — an undo entry snapshotting it could later
					 * restore pixels the history no longer describes.  Accept
					 * silently so scripts behave identically under replay. */
					success = send_response(conn, STATUS_OK, NULL, 0);
					break;
				}
				// Ensure null-terminated string for undo message
				char* log_msg = g_strndup(payload, payload_length);
				/* it says that the script is going to change the image */
				gboolean own_step = nde_script_step_begin(nde_capture_target_item(), TRUE);
				gboolean saved = TRUE;
				if (own_step) {
					own_step = nde_script_step_before_undo_save();
					saved = nde_script_step_store_start(log_msg);
				}
				if (saved) {
					fits *fit = gfit_reader_lock();
					saved = !undo_save_state(fit, "%s", log_msg);
					g_rw_lock_reader_unlock(&fit->rwlock);
					if (!saved)
						undo_storage_refused(log_msg);
				}
				if (saved && own_step)
					undo_tag_top_script_step(nde_script_step_number());
				g_free(log_msg);
				if (!saved) {
					success = refuse_for_storage(conn);
					break;
				}

				// Send success response
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				// Handle error
				const char* error_msg = _("Image not loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_WORKING_DIRECTORY: {
			// Ensure the working directory is available
			if (com.wd && strlen(com.wd) > 0) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, com.wd, strlen(com.wd));
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Working directory not set");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_USERCONFIG_DIR: {
			gchar *configdir = g_build_path(G_DIR_SEPARATOR_S, siril_get_config_dir(), "siril", NULL);
			// Ensure the config directory is available
			if (configdir && strlen(configdir) > 0) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, configdir, strlen(configdir));
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Error: user config directory not set");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			g_free(configdir);
			break;
		}

		case CMD_GET_USERDATA_DIR: {
			const gchar *uddir = siril_get_user_data_dir();
			// Ensure the config directory is available
			if (uddir && strlen(uddir) > 0) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, uddir, strlen(uddir));
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Error: user data directory not set");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_SYSTEMDATA_DIR: {
			const gchar *sddir = siril_get_system_data_dir();
			// Ensure the config directory is available
			if (sddir && strlen(sddir) > 0) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, sddir, strlen(sddir));
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Error: system data directory not set");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_FILENAME: {
			// Ensure the image filename is available
			if (single_image_is_loaded() && com.uniq && strlen(com.uniq->filename) > 0) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, com.uniq->filename, strlen(com.uniq->filename));
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Image not loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_PIXELDATA: {
			if (refused_on_active_layer(conn, _("Changing the pixels"), &success))
				break;
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for SET_PIXELDATA: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				if (conn->thread_claimed && single_image_is_loaded()
				    && nde_script_step_begin(nde_capture_target_item(), TRUE)
				    && !nde_script_step_store_start(_("Changing the pixels"))) {
					success = refuse_for_storage(conn);
					break;
				}
				/* Quiesce the materialise pool before gfit's writer lock
				 * (writer-starvation protocol, gui_iface_impl.c). */
				gui_iface.set_suppress_redraws(TRUE);
				fits *fit = gfit_writer_lock();
				const guint old_rx = fit->rx, old_ry = fit->ry;
				success = handle_set_pixeldata_request(conn, fit, payload, payload_length, TRUE);
				const gboolean resized = fit->rx != old_rx || fit->ry != old_ry;
				g_rw_lock_writer_unlock(&fit->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				if (success)	/* a change without an undo entry */
					undo_drop_redo();
				if (resized)	/* it may have lost its masks */
					gui_iface.on_mask_state_changed();
				// Writer lock must be released before dispatching the idle:
				// update_single_image_from_gfit acquires the reader lock, which
				// would deadlock if we still held the writer lock here.
				if (success && !com.headless) {
					siril_log_debug("set_*_pixeldata: updating gfit\n");
					gui_iface.update_single_image_display();
				}
			}
			break;
		}

		case CMD_SEQ_FRAME_SET_PIXELDATA: {
			if (!com.seq.seqname) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (com.seq.type != SEQ_REGULAR) {
				siril_log_debug("Invalid sequence type\n");
				const char* error_msg = _("Invalid sequence type");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			// Updated to expect optional prefix (256 bytes)
			size_t expected_len = 4 + sizeof(incoming_image_info_t);
			size_t expected_len_with_prefix = expected_len + 256;

			if (payload_length != expected_len && payload_length != expected_len_with_prefix) {
				siril_log_debug("Invalid payload length for SET_PIXELDATA: %u (expected %zu or %zu)\n",
								payload_length, expected_len, expected_len_with_prefix);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			int32_t index = GINT32_FROM_BE(*(int32_t*)payload);
			siril_log_debug("seq_frame_set_pixeldata index: %d\n", index);
			// Check index is in range
			if (index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Failed to load sequence frame: index out of range");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			const char* info = payload + 4;

			// Extract prefix if present
			const char* prefix = "";
			if (payload_length == expected_len_with_prefix) {
				const char* prefix_start = payload + 4 + sizeof(incoming_image_info_t);
				// Check if prefix is not just null bytes (meaning None was passed)
				if (prefix_start[0] != '\x00') {
					prefix = prefix_start;
				}
			}

			fits *fit = calloc(1, sizeof(fits));
			int read_retval = seq_read_frame(&com.seq, index, fit, FALSE, -1);
			if (read_retval) {
				const char* error_msg = read_retval == FITS_IS_FLIS ? _(FLIS_FRAME_ERROR) : _("Failed to load sequence frame");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				clearfits(fit);
				free(fit);
				break;
			}
			// Update the pixel data in the sequence frame fit
			if (!handle_set_pixeldata_request(conn, fit, info, sizeof(incoming_image_info_t), FALSE)) {
				clearfits(fit);
				free(fit);
				break;
			}
			int writer_retval;
			// Write the sequence frame with the provided prefix (or empty string if none)
			char *dest = fit_sequence_get_image_filename_prefixed(&com.seq,
					prefix, index);
			siril_log_debug("set_seq_frame_pixeldata dest filename: %s (prefix: '%s')\n", dest, prefix);
			// Keep the depth of the frame, if it's one that can be written
			if (fit->orig_bitpix == BYTE_IMG || fit->orig_bitpix == SHORT_IMG ||
					fit->orig_bitpix == USHORT_IMG || fit->orig_bitpix == FLOAT_IMG)
				fit->bitpix = fit->orig_bitpix;
			writer_retval = savefits_unrelated(dest, fit);
			free(dest);
			if (fit->rx != com.seq.rx || fit->ry != com.seq.ry) {
				// Mark the sequence as variable
				com.seq.is_variable = TRUE;
				// Update the imgparam rx and ry
				com.seq.imgparam[index].rx = fit->rx;
				com.seq.imgparam[index].ry = fit->ry;
				// Clean the sequence registration data, stats, selection and mpp sidecar as they will no longer be valid
				clean_sequence(&com.seq, TRUE, TRUE, TRUE, TRUE);
			}
			clearfits(fit);
			free(fit);
			if (writer_retval) {
				siril_log_error(_("Error writing sequence frame %i from Python\n"), index);
				const char* error_msg = _("Failed to write the sequence frame");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (!com.headless && com.seq.current == index &&
					gui_iface.seq_redisplay_frame(index) == FITS_IS_FLIS) {
				const char* error_msg = _(FLIS_FRAME_ERROR);
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_PLOT: {
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for PLOT: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				success = handle_plot_request(conn, info);
			}
			break;
		}

		case CMD_SET_BGSAMPLES: {
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for SET_BGSAMPLES: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				info->data_type = GUINT32_FROM_BE(info->data_type);
				info->channels = GUINT32_FROM_BE(info->channels);
				gboolean show_samples = (gboolean) info->data_type;
				gboolean recalculate = (gboolean) info->channels;
				success = handle_set_bgsamples_request(conn, info, show_samples, recalculate);
			}
			break;
		}

		case CMD_CLEAR_BGSAMPLES: {
			sample_mutex_lock();
			free_background_sample_list(com.grad_samples);
			com.grad_samples = NULL;
			sample_mutex_unlock();
			gui_iface.redraw_image_sync(REDRAW_OVERLAY);
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_GET_IMAGE_STATS: {
			if (payload_length != sizeof(uint32_t)) {
				siril_log_debug("Invalid payload length for GET_IMAGE_STATS: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Get the channel number from payload (convert from network byte order)
			uint32_t channel_BE = *(uint32_t*)payload;
			uint32_t channel = GUINT32_FROM_BE(channel_BE);

			// Check an image is loaded
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Check if channel is valid
			fits *fit = gfit_reader_lock();
			if (channel >= fit->naxes[2]) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Invalid channel");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}


			// If there are no stats available we return NONE, the script can use
			// cmd("stat") to generate them if required
			imstats *stats = get_stats_of_fit(fit, channel);
			g_rw_lock_reader_unlock(&fit->rwlock);
			if (!stats) {
				const char* error_message = _("No stats");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
				break;
			}

			// Prepare response buffer with correct byte order
			// Size is 2 longs (16 bytes) + 12 doubles (96 bytes) = 112 bytes
			size_t total_size = 14 * sizeof(double);
			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			int stats_copy_err = imstats_to_py(stats, ptr, total_size);
			free_stats(stats);
			if (stats_copy_err) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_UPDATE_PROGRESS: {
			if (payload_length < sizeof(float)) {
				siril_log_debug("Invalid payload length for UPDATE_PROGRESS: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Use a union to safely handle the byte-order conversion
			union {
				float f;
				uint32_t i;
				unsigned char bytes[sizeof(float)];
			} progress_convert;

			// Copy the bytes from payload
			memcpy(progress_convert.bytes, payload, sizeof(float));

			// Convert from network byte order to host byte order
			progress_convert.i = GUINT32_FROM_BE(progress_convert.i);
			float progress = progress_convert.f;

			// Get the message string (remaining bytes)
			const char* message = payload + sizeof(float);
			size_t message_length = payload_length - sizeof(float);

			// Create null-terminated copy of the message
			char* progress_msg = g_strndup(message, message_length);

			// Update the progress
			gui_iface.set_progress(progress, progress_msg);

			// Clean up
			g_free(progress_msg);

			// Send success response
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_GET_KEYWORDS: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for the response
			size_t strings_size = FLEN_VALUE * 16;  // 13 string fields of FLEN_VALUE
			size_t numeric_size = sizeof(uint64_t) * 41 + sizeof(uint8_t); // 41 vars packed to 64-bit + 1 byte bool

			size_t total_size = strings_size + numeric_size;
			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;
			fits *fit = gfit_reader_lock();
			int kw_err = keywords_to_py(fit, ptr, total_size);
			g_rw_lock_reader_unlock(&fit->rwlock);
			if (kw_err) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_SEQ_REGDATA: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int index, chan;
			if (payload_length == 8) {
				index = GUINT32_FROM_BE(*(int*) payload);
				chan = GUINT32_FROM_BE(*((int*) payload + 1));
			}
			if (payload_length != 8 || index < 0 || index >= com.seq.number || chan < 0 || chan >= com.seq.nb_layers) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for response
			size_t total_size = 6 * sizeof(double) + 11 * sizeof(double);
				// The representation of Homography is 11 x 64-bit vars
			unsigned char *response_buffer = g_try_malloc0(total_size);
			if (!response_buffer) {
				const char* error_msg = _("Memory allocation failed");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (!com.seq.regparam || !com.seq.regparam[chan]) {
				const char* error_message = _("No regdata available");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
				g_free(response_buffer);
				break;
			}

			unsigned char *ptr = response_buffer;
			regdata *regparam = &com.seq.regparam[chan][index];
			if (regdata_to_py(regparam, ptr, total_size)) {
				const char* error_message = _("No regdata available");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_SEQ_FRAME_FILENAME: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int index;
			if (payload_length == 4) {
				index = GUINT32_FROM_BE(*(int*) payload);
			}
			if (payload_length != 4 || index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			char frame_filename[256];
			char *result = NULL;
			gchar *absolute_path = NULL;
			switch (com.seq.type) {
				case SEQ_REGULAR:
					result = fit_sequence_get_image_filename_checkext(&com.seq, index, frame_filename);
					break;
				default:
					result = seq_get_image_filename(&com.seq, index, frame_filename);
			}
			if (com.wd && result) {
				if (com.seq.type == SEQ_REGULAR) {
					absolute_path = g_build_filename(com.wd, frame_filename, NULL);
				} else {
					absolute_path = g_strdup(frame_filename);
				}
				success = send_response(conn, STATUS_OK, absolute_path, strlen(absolute_path));
			} else {
				const char* error_msg = _("Error building frame filename");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			g_free(absolute_path);
			break;
		}

		case CMD_GET_SEQ_STATS: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int index, chan;
			if (payload_length == 8) {
				index = GUINT32_FROM_BE(*(int*) payload);
				chan = GUINT32_FROM_BE(*((int*) payload + 1));
			}
			if (payload_length != 8 || index < 0 || index >= com.seq.number || chan < 0 || chan >= com.seq.nb_layers) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for response
			size_t total_size = 14 * sizeof(double);
			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			if (!com.seq.stats || !com.seq.stats[chan]) {
				g_free(response_buffer);
				const char* error_message = _("No stats for this sequence");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
				break;
			}
			imstats *stats = com.seq.stats[chan][index];

			if (!com.seq.stats[chan][index]) {
				g_free(response_buffer);
				const char* error_message = _("No stats for this channel for this frame");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
				break;
			}

			if (imstats_to_py(stats, ptr, total_size)) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_SEQ_IMGDATA: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int index;
			if (payload_length == 4) {
				index = GUINT32_FROM_BE(*(int*) payload);
			}
			if (payload_length != 4 || index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Incorrect command argument");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for response
			size_t total_size = 6 * sizeof(double);
			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			imgdata *imgparam = &com.seq.imgparam[index];
			if (imgdata_to_py(imgparam, ptr, total_size)) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_SEQ_PIXELDATA: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (payload_length != 22 && payload_length != 6) {
				const char* error_msg = _("Incorrect payload");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			gboolean as_preview = (uint8_t)payload[0] ? TRUE : FALSE;
			gboolean linked = (uint8_t) payload[1] ? TRUE : FALSE;
			const char *indexptr = payload + 2;
			int index = GUINT32_FROM_BE(*(int*) indexptr);
			if (index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			rectangle region = com.seq.is_variable ?
						(rectangle) {0, 0, com.seq.imgparam[index].rx, com.seq.imgparam[index].ry} :
						(rectangle) {0, 0, com.seq.rx, com.seq.ry};
			if (payload_length == 22) {
				// Use the provided rectangle instead of the full image
				const char *rectptr = payload + 6;
				region = *(rectangle*) rectptr;
				region.x = GUINT32_FROM_BE(region.x);
				region.y = GUINT32_FROM_BE(region.y);
				region.w = GUINT32_FROM_BE(region.w);
				region.h = GUINT32_FROM_BE(region.h);
			}
			if(enforce_area_in_image(&region, &com.seq, index)) {
				siril_log_message(_("Selection cropped to frame boundaries\n"));
			}
			fits *fit = calloc(1, sizeof(fits));
			int read_retval = seq_read_frame(&com.seq, index, fit, FALSE, -1);
			if (read_retval) {
				clearfits(fit);
				free(fit);
				const char* error_msg = read_retval == FITS_IS_FLIS ? _(FLIS_FRAME_ERROR) : _("Failed to read sequence frame");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			rectangle nullrect = { 0 };
			if (!memcmp(&nullrect, &region, sizeof(rectangle))) {
				// If the sequence is variable, set the size to the size of this frame
				region = (rectangle) {0, 0, fit->rx, fit->ry};
			} else {
				if (region.x < 0 || region.y < 0 || region.x + region.w > fit->rx ||
									region.y + region.h > fit->ry) {
					clearfits(fit);
					free(fit);
					const char* error_msg = _("Invalid dimensions");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
			}
			shared_memory_info_t *info = handle_pixeldata_request(conn, fit, region, as_preview, linked);
			success = send_shm_info(conn, info);
			free(info);
			clearfits(fit);
			free(fit);
			break;
		}

		case CMD_GET_SEQ_IMAGE: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			gboolean with_pixels = TRUE;
			gboolean as_preview = FALSE;
			gboolean linked = FALSE;
			int index;
			if (payload_length == 7) {
				index = GUINT32_FROM_BE(*(int*) payload);
				const char* pixelbool = payload + 4;
				const char* previewbool = payload + 5;
				const char* linkedbool = payload + 6;
				with_pixels = BOOL_FROM_BYTE(*pixelbool);
				as_preview = BOOL_FROM_BYTE(*previewbool);
				linked = BOOL_FROM_BYTE(*linkedbool);
			}
			if (payload_length != 7 || index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Incorrect command argument");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = calloc(1, sizeof(fits));
			// the frame is not the current image, but the script gets the profile of its file
			struct icc_own_profile own_icc;
			icc_own_profile_begin(&own_icc, fit);
			int read_retval = seq_read_frame(&com.seq, index, fit, FALSE, -1);
			if (read_retval) {
				icc_own_profile_end(&own_icc);
				free(fit);
				const char* error_msg = read_retval == FITS_IS_FLIS ? _(FLIS_FRAME_ERROR) : _("Failed to read frame metadata");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for the response
			size_t ffit_size = sizeof(uint64_t) * 13; // 13 vars packed to 64-bit
			size_t strings_size = FLEN_VALUE * 16;  // 16 string fields of FLEN_VALUE
			size_t numeric_size = sizeof(uint64_t) * 41 + sizeof(uint8_t); // 41 vars packed to 64-bit + 1 byte bool
			size_t total_size = ffit_size + strings_size + numeric_size;

			// Always include space for header and ICC profile shared memory info
			// Pixel shared memory info is only included if with_pixels is true
			size_t shminfo_size = sizeof(shared_memory_info_t) * 2; // header + icc_profile
			if (with_pixels) {
				shminfo_size += sizeof(shared_memory_info_t); // + pixels
			}
			total_size += shminfo_size;

			unsigned char *response_buffer = g_try_malloc0(total_size);
			if (!response_buffer) {
				const char* error_message = _("Memory allocation error: response buffer");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				icc_own_profile_end(&own_icc);
				clearfits(fit);
				free(fit);
				break;
			}

			unsigned char *ptr = response_buffer;

			int ret = fits_to_py(fit, ptr, ffit_size);
			if (ret) {
				const char* error_message = _("fits_to_py conversion error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				goto CLEANUP;
			}

			ptr = response_buffer + ffit_size;
			ret = keywords_to_py(fit, ptr, (strings_size + numeric_size));
			if (ret) {
				const char* error_message = _("keywords_to_py conversion error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				goto CLEANUP;
			}

			ptr += strings_size + numeric_size;

			// Handle pixel data only if requested
			if (with_pixels) {
				rectangle region = (rectangle) {0, 0, fit->rx, fit->ry};
				shared_memory_info_t *pixel_info = handle_pixeldata_request(conn, fit, region, as_preview, linked);
				if (!pixel_info) // the error has already been sent
					goto CLEANUP;
				// Convert the values to BE
				TO_BE64_INTO(pixel_info->size, pixel_info->size, size_t);
				pixel_info->data_type = GUINT32_TO_BE(pixel_info->data_type);
				pixel_info->width = GUINT32_TO_BE(pixel_info->width);
				pixel_info->height = GUINT32_TO_BE(pixel_info->height);
				pixel_info->channels = GUINT32_TO_BE(pixel_info->channels);
				memcpy(ptr, pixel_info, sizeof(shared_memory_info_t));
				free(pixel_info);
				ptr += sizeof(shared_memory_info_t);
			}

			// Always handle header data (if available)
			shared_memory_info_t *header_info = NULL;
			size_t header_size = 0;
			if (fit->header) {
				header_size = strlen(fit->header);
			}
			if (header_size > 0) {
				header_info = handle_rawdata_request(conn, fit->header, header_size);
				if (!header_info)
					goto CLEANUP;
			}
			if (header_info) {
				// Convert the values to BE
				TO_BE64_INTO(header_info->size, header_info->size, size_t);
				header_info->data_type = GUINT32_TO_BE(header_info->data_type);
				header_info->width = GUINT32_TO_BE(header_info->width);
				header_info->height = GUINT32_TO_BE(header_info->height);
				header_info->channels = GUINT32_TO_BE(header_info->channels);
				memcpy(ptr, header_info, sizeof(shared_memory_info_t));
				free(header_info);
			} else {
				// Fill with zeros if no header available
				memset(ptr, 0, sizeof(shared_memory_info_t));
			}
			ptr += sizeof(shared_memory_info_t);

			// Always handle ICC profile data (if available)
			shared_memory_info_t *icc_info = NULL;
			cmsHPROFILE _icc = fit_get_icc_profile(fit);
			if (_icc) {
				guint32 profile_size;
				unsigned char* profile_data = get_icc_profile_data(_icc, &profile_size);
				if (profile_data && profile_size > 0) {
					icc_info = handle_rawdata_request(conn, profile_data, profile_size);
					if (!icc_info) {
						free(profile_data);
						goto CLEANUP;
					}
				}
				free(profile_data);
			}
			if (icc_info) {
				// Convert the values to BE
				TO_BE64_INTO(icc_info->size, icc_info->size, size_t);
				icc_info->data_type = GUINT32_TO_BE(icc_info->data_type);
				icc_info->width = GUINT32_TO_BE(icc_info->width);
				icc_info->height = GUINT32_TO_BE(icc_info->height);
				icc_info->channels = GUINT32_TO_BE(icc_info->channels);
				memcpy(ptr, icc_info, sizeof(shared_memory_info_t));
				free(icc_info);
			} else {
				// Fill with zeros if no ICC profile available
				memset(ptr, 0, sizeof(shared_memory_info_t));
			}

			success = send_response(conn, STATUS_OK, response_buffer, total_size);

		CLEANUP:
			g_free(response_buffer);
			icc_own_profile_end(&own_icc);
			clearfits(fit);
			free(fit);
			break;
		}

		case CMD_GET_SEQ: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			// Calculate size needed for the response
			size_t stringsize = strlen(com.seq.seqname) + 1;
			size_t varsize = sizeof(uint64_t) * 16;
			size_t total_size = varsize + stringsize;
			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			if (seq_to_py(&com.seq, ptr, total_size)) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_PSFSTARS: {
			psf_star **stars = NULL;
			int nb_stars = 0;
			gboolean stars_needs_freeing = FALSE;
			int layer = 0;
			const guint32 SENTINEL_VALUE = 0xFFFFFFFF;

			// Parse channel from payload if provided
			fits *fit = gfit_reader_lock();
			if (payload_length == 4) {
				guint32 channel_BE = *((guint32*) payload);
				guint32 channel_val = GUINT32_FROM_BE(channel_BE);

				if (channel_val != SENTINEL_VALUE) {
					layer = channel_val;
					// Validate channel
					if (layer < 0 || layer >= fit->naxes[2]) {
						g_rw_lock_reader_unlock(&fit->rwlock);
						const char* error_msg = _("Invalid channel");
						success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
						break;
					}
				} else {
					// Use default: channel 0 for mono, channel 1 (green) for color
					layer = (fit->naxes[2] == 1) ? 0 : 1;
				}
			} else if (payload_length == 0) {
				// No payload means use default
				layer = (fit->naxes[2] == 1) ? 0 : 1;
			} else {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Check if we need to find stars or use existing ones. Take a
			// private, reader-locked copy so the serialization loop below runs
			// on the python thread without racing a concurrent free/replace.
			stars = snapshot_com_stars(&nb_stars);
			int py_comstar_count = nb_stars;
			if (stars)
				stars_needs_freeing = TRUE;

			if (py_comstar_count < 1) {
				// snapshot_com_stars() can return a non-NULL but empty array
				// (first duplicate_psf OOM); free it before findstar_worker
				// overwrites stars.
				if (stars_needs_freeing) {
					free_fitted_stars(stars);
					stars = NULL;
					stars_needs_freeing = FALSE;
				}
				// Set up starfinder_data structure
				struct starfinder_data *sf_data = calloc(1, sizeof(struct starfinder_data));
				if (!sf_data) {
					g_rw_lock_reader_unlock(&fit->rwlock);
					const char* error_msg = _("Memory allocation failed");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					// snapshot already freed above; stars_needs_freeing is FALSE here.
					break;
				}

				sf_data->im.fit = fit;
				sf_data->im.from_seq = NULL;
				sf_data->im.index_in_seq = -1;
				sf_data->layer = layer;
				sf_data->max_stars_fitted = MAX_STARS;
				sf_data->selection = (rectangle){0, 0, 0, 0}; // no selection
				sf_data->save_eqcoords = has_wcs(fit); // save coords if plate solved
				sf_data->ref_wcs = fit->keywords.wcslib;
				sf_data->stars = &stars;
				sf_data->nb_stars = &nb_stars;
				sf_data->threading = MULTI_THREADED;
				sf_data->update_GUI = FALSE;
				sf_data->process_all_images = FALSE;
				sf_data->already_in_thread = TRUE;
				sf_data->keep_stars = FALSE;  // Changed to FALSE so worker doesn't try to manage lifecycle
				// Call the worker function
				int retval = GPOINTER_TO_INT(findstar_worker(sf_data));
				free(sf_data);
				g_rw_lock_reader_unlock(&fit->rwlock);
				if (retval != 0 || !stars) {
					const char* error_msg = _("Star detection failed");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (stars)
						free_fitted_stars(stars);
					break;
				}
				stars_needs_freeing = TRUE;
			} else {
				g_rw_lock_reader_unlock(&fit->rwlock);
			}

			// Validate we have stars
			if (nb_stars < 1 || !stars) {
				const char* error_msg = _("No stars in image");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				if (stars_needs_freeing)
					free_fitted_stars(stars);
				break;
			}

			// Allocate memory for all star data
			const size_t psf_star_size = 37 * sizeof(double);
			const size_t total_size = nb_stars * psf_star_size;
			unsigned char* allstars = g_try_malloc0(total_size);
			if (!allstars) {
				const char* error_msg = _("Memory allocation failed");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				if (stars_needs_freeing)
					free_fitted_stars(stars);
				break;
			}

			// Convert stars to binary format
			gboolean error_occurred = FALSE;
			for (int i = 0; i < nb_stars && stars[i]; i++) {
				unsigned char* ptr = allstars + (i * psf_star_size);
				if (psfstar_to_py(stars[i], ptr, psf_star_size)) {
					error_occurred = TRUE;
					const char* error_msg = _("Star conversion error");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
			}

			// Clean up and send response
			if (stars_needs_freeing)
				free_fitted_stars(stars);
			if (!error_occurred) {
				shared_memory_info_t *info = handle_rawdata_request(conn, allstars, total_size);
				success = send_shm_info(conn, info);
				free(info);
			}
			g_free(allstars);
			break;
		}

		case CMD_GET_BGSAMPLES: {
			int nb_samples = 0;
			sample_mutex_lock();
			if (com.grad_samples) {
				// Count the number of stars in com.grad_samples
				nb_samples = g_slist_length(com.grad_samples);
			}
			sample_mutex_unlock();
			if (!nb_samples) {
				const char* error_msg = _("No background samples list available");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}

			const size_t sample_size = 8 * sizeof(double) + 2 * sizeof(uint64_t);
			const size_t total_size = nb_samples * sample_size;

			unsigned char* allsamples = g_try_malloc0(total_size);
			if (!allsamples) {
				const char* error_msg = _("Memory allocation failed");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			gboolean error_occurred = FALSE;
			int i = 0;
			for (GSList *iter = com.grad_samples; iter ; iter = iter->next) {
				if (i >= nb_samples) {
					const char* error_msg = _("Mismatch in samples count");
					error_occurred = TRUE;
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				background_sample *sample = (background_sample*) iter->data;
				if (!sample) {
					error_occurred = TRUE;
					const char* error_msg = _("Unexpected null background sample");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}

				// Calculate the correct offset for this star's data
				unsigned char* ptr = allsamples + (i * sample_size);

				if (sample_to_py(sample, ptr, sample_size)) {
					error_occurred = TRUE;
					const char* error_msg = _("Memory allocation error");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				i++;
			}

			if (!error_occurred) {
				shared_memory_info_t *info = handle_rawdata_request(conn, allsamples, total_size);
				success = send_shm_info(conn, info);
				free(info);
			}

			g_free(allsamples);
			break;
		}

		case CMD_GET_IMAGE: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Calculate size needed for the response
			size_t total_size = sizeof(uint64_t) * 13; // 14 vars packed to 64-bit

			unsigned char *response_buffer = g_try_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			fits *fit = gfit_reader_lock();
			int fits_err = fits_to_py(fit, ptr, total_size);
			g_rw_lock_reader_unlock(&fit->rwlock);
			if (fits_err) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_GET_ICC_PROFILE: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = gfit_reader_lock();
			cmsHPROFILE _gprof = current_icc_profile();
			if (_gprof == NULL) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no ICC profile");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			// Prepare data
			guint32 profile_size;
			unsigned char* profile_data = get_icc_profile_data(_gprof, &profile_size);
			g_rw_lock_reader_unlock(&fit->rwlock);

			shared_memory_info_t *info = handle_rawdata_request(conn, profile_data, profile_size);
			success = send_shm_info(conn, info);
			free(info);
			break;
		}

		case CMD_GET_DISPLAY_ICCPROFILE: {
			if (com.headless) {
				const char* error_msg = _("Siril is running headless, no display ICC profile");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}

			// Prepare data
			guint32 profile_size;
			unsigned char* profile_data = get_icc_profile_data(com.gui_icc.monitor, &profile_size);

			shared_memory_info_t *info = handle_rawdata_request(conn, profile_data, profile_size);
			success = send_shm_info(conn, info);
			free(info);
			break;
		}

		case CMD_GET_FITS_HEADER: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = gfit_reader_lock();
			if (fit->header == NULL) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no FITS header");
				siril_log_debug("No FITS header\n");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			// Ensure header is up-to-date
			update_fits_header(fit);

			// Prepare data
			guint32 length = strlen(fit->header) + 1;
			shared_memory_info_t *info = handle_rawdata_request(conn, fit->header, length);
			g_rw_lock_reader_unlock(&fit->rwlock);
			success = send_shm_info(conn, info);
			free(info);
			break;
		}

		case CMD_GET_FITS_HISTORY: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = gfit_reader_lock();
			if (fit->history == NULL) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no history entries");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}

			// Prepare data
			size_t total_length = 0;
			if (fit->history) {
				for (GSList *item = fit->history; item != NULL; item = item->next) {
					gchar *str = (gchar *)item->data;
					total_length += strlen(str) + 1;  // +1 to account for the null terminator
				}
			}
			for (GList *l = undo_get_stack(UNDO); l; l = l->next) {
				historic *h = (historic *)l->data;
				if (h->history[0] != '\0')
					total_length += strlen(h->history) + 1;
			}
			gchar *buffer = malloc(total_length * sizeof(char));
			gchar *ptr = buffer;
			if (fit->history) {
				for (GSList *item = fit->history; item != NULL; item = item->next) {
					gchar *str = (gchar *)item->data;
					size_t len = strlen(str) + 1;
					memcpy(ptr, str, len * sizeof(char));
					ptr += len;
				}
			}
			for (GList *l = undo_get_stack(UNDO); l; l = l->next) {
				historic *h = (historic *)l->data;
				if (h->history[0] != '\0') {
					size_t len = strlen(h->history) + 1;
					memcpy(ptr, h->history, len * sizeof(char));
					ptr += len;
				}
			}
			g_rw_lock_reader_unlock(&fit->rwlock);
			shared_memory_info_t *info = handle_rawdata_request(conn, buffer, total_length * sizeof(char));
			success = send_shm_info(conn, info);
			free(info);
			g_free(buffer);
			break;
		}

		case CMD_GET_FITS_UNKNOWN_KEYS: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = gfit_reader_lock();
			if (fit->unknown_keys == NULL || fit->unknown_keys[0] == '\0') {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no unknown keys");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			// Prepare data
			guint32 length = strlen(fit->unknown_keys) + 1;

			shared_memory_info_t *info = handle_rawdata_request(conn, fit->unknown_keys, length * sizeof(char));
			g_rw_lock_reader_unlock(&fit->rwlock);
			success = send_shm_info(conn, info);
			free(info);
			break;
		}

		case CMD_GET_CONFIG: {
			if (payload_length < 2) {  // Need at least two null-terminated strings
				const char* error_msg = _("Group and key must be provided");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Extract group and key from payload
			const char* group = (const char*)payload;
			size_t group_len = strlen(group);
			if (group_len >= payload_length - 1) {
				const char* error_msg = _("Malformed group/key data");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			const char* key = (const char*)payload + group_len + 1;

			config_type_t type;
			void* value;
			size_t value_size;

			if (!get_config_value(group, key, &type, &value, &value_size)) {
				const char* error_msg = _("Configuration key not found");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Allocate response buffer: 1 byte for type + value size
			size_t total_size = 1 + value_size;
			unsigned char* response_buffer = g_try_malloc0(total_size);

			// Write type and value
			response_buffer[0] = (unsigned char)type;
			memcpy(response_buffer + 1, value, value_size);

			// Send response
			success = send_response(conn, STATUS_OK, response_buffer, total_size);

			// Clean up
			g_free(value);
			g_free(response_buffer);
			break;
		}

		case CMD_PIX2WCS: {
			gboolean result = single_image_is_loaded() || sequence_is_loaded();
			if (result) {
				fits *fit = gfit_reader_lock();
				if (!has_wcs(fit)) {
					// Handle no WCS error
					g_rw_lock_reader_unlock(&fit->rwlock);
					const char* error_msg = _("Siril image is not plate solved");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				if (payload_length == 16) {
					double *DblPtrBE = (double*) payload;
					double x_BE = DblPtrBE[0];
					double y_BE = DblPtrBE[1];
					double x, y;
					FROM_BE64_INTO(x, x_BE, double);
					FROM_BE64_INTO(y, y_BE, double);
					double ra, dec, ra_BE, dec_BE;
					double fx, fy;
					fx = x;
					fy = fit->ry - y;
					pix2wcs2(fit->keywords.wcslib, fx, fy, &ra, &dec);
					g_rw_lock_reader_unlock(&fit->rwlock);
					// ra and dec = -1 is the error code
					TO_BE64_INTO(ra_BE, ra, double);
					TO_BE64_INTO(dec_BE, dec, double);
					unsigned char* payload = g_try_malloc0(2 * sizeof(double));
					DblPtrBE = (double*) payload;
					DblPtrBE[0] = ra_BE;
					DblPtrBE[1] = dec_BE;
					success = send_response(conn, STATUS_OK, payload, 2 * sizeof(double));
					g_free(payload);
					break;
				}
				g_rw_lock_reader_unlock(&fit->rwlock);
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to set selection - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_WCS2PIX: {
			gboolean result = single_image_is_loaded() || sequence_is_loaded();
			if (result) {
				fits *fit = gfit_reader_lock();
				if (!has_wcs(fit)) {
					// Handle no WCS error
					g_rw_lock_reader_unlock(&fit->rwlock);
					const char* error_msg = _("Siril image is not plate solved");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				if (payload_length == 16) {
					double *DblPtrBE = (double*) payload;
					double ra_BE = DblPtrBE[0];
					double dec_BE = DblPtrBE[1];
					double ra, dec;
					FROM_BE64_INTO(ra, ra_BE, double);
					FROM_BE64_INTO(dec, dec_BE, double);
					double x, y, fx, fy, x_BE, y_BE;
					wcs2pix(fit, ra, dec, &fx, &fy);
					x = fx;
					y = fit->ry - fy;
					g_rw_lock_reader_unlock(&fit->rwlock);
					TO_BE64_INTO(x_BE, x, double);
					TO_BE64_INTO(y_BE, y, double);
					unsigned char* payload = g_try_malloc0(2 * sizeof(double));
					DblPtrBE = (double*) payload;
					DblPtrBE[0] = x_BE;
					DblPtrBE[1] = y_BE;
					success = send_response(conn, STATUS_OK, payload, 2 * sizeof(double));
					g_free(payload);
					break;
				}
				g_rw_lock_reader_unlock(&fit->rwlock);
			} else {
				// Handle error retrieving dimensions
				const char* error_msg = _("Failed to set selection - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_BUNDLE_PATH: {
			// Return the value of get_siril_bundle_path()
#ifdef _WIN32
			gchar *path = get_siril_bundle_path();
			if (path) {
				// Send success response with the working directory string
				success = send_response(conn, STATUS_OK, path, strlen(path));
				g_free(path);
			} else {
				// Handle error retrieving the working directory
				const char* error_msg = _("Failed to retrieve bundle path");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
#else
			// Handle error: OS is not Windows
			const char* error_msg = _("_get_bundle_path() only applicable on Windows");
			success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
#endif
			break;
		}

		case CMD_CLAIM_THREAD: {
			int ret = claim_thread_for_python();
			if (ret == 1) {
				// Unable to claim the thread
				const char* error_msg = _("the processing thread is locked. Wait "
						"for the current processing task to finish.");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
			} else if (ret == 2) {
				// Unable to claim the thread
				const char* error_msg = _("an image processing dialog is open. Close "
						"it to release the image lock and try again.");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
			} else  if (ret == 0) {
				// Thread claimed, we can safely do gfit processing tasks
				conn->thread_claimed = TRUE;
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				// Unable to claim the thread
				const char* error_msg = _("Unknown error");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_RELEASE_THREAD: {
			if (conn->thread_claimed) {
				python_releases_thread();
				conn->thread_claimed = FALSE;
			}
			// Otherwise it's not ours to release. We fail silently here, because
			// release_thread() should be called in a finally: block
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_REQUEST_SHM: {
			uint64_t total_size;
			if (payload_length == 8) {
				total_size = GUINT64_FROM_BE(*(uint64_t*) payload);
				shared_memory_info_t *info = handle_rawdata_request(conn, NULL, total_size);
				success = send_shm_info(conn, info);
				free(info);

			} else {
				const char* error_msg = _("Incorrect payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_SEQ_FRAME_INCL: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			gui_iface.ensure_seqlist_dialog_closed();
			// Payload format: count (I) + indices (I * count) + incl (I)
			if (payload_length < 12) {
				const char* error_msg = _("Incorrect payload length: too small");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			
			uint32_t count;
			memcpy(&count, payload, sizeof(uint32_t));
			count = GUINT32_FROM_BE(count);

			/* Compute the expected length in 64-bit to avoid a 32-bit overflow
			 * of (4 * count), which would let a tiny payload pass validation and
			 * then drive the read loop far past the received buffer. */
			if ((uint64_t)payload_length != 8ULL + 4ULL * (uint64_t)count) {
				const char* error_msg = _("Incorrect payload length: count mismatch");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			uint32_t incl_encoded;
			memcpy(&incl_encoded, payload + 4 + (4 * count), sizeof(uint32_t));
			incl_encoded = GUINT32_FROM_BE(incl_encoded);
			gboolean incl = (gboolean)incl_encoded;
			
			// Process each index
			gboolean index_error = FALSE;
			for (uint32_t i = 0; i < count; i++) {
				uint32_t index;
				memcpy(&index, payload + 4 + (i * sizeof(uint32_t)), sizeof(uint32_t));
				index = GUINT32_FROM_BE(index);
				if (index < 0 || index >= com.seq.number) {
					const char* error_msg = _("Index is out of range");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					index_error = TRUE;
					break;
				}
				com.seq.imgparam[index].incl = incl;
			}
			// On an out-of-range index we already replied STATUS_ERROR; don't then
			// finalise and send a second STATUS_OK (which also discarded the error
			// result of the send_response above).
			if (!index_error) {
				fix_selnum(&com.seq, FALSE);
				if (com.seq.imgparam[com.seq.reference_image].incl == FALSE) { // in case reference image was just excluded
					com.seq.reference_image = sequence_find_refimage(&com.seq);
				}
				// Update GUI
				if (!com.headless) {
					gui_iface.update_sequence_overlay_async();
					gui_iface.redraw_image_sync(REDRAW_OVERLAY);
				}
				success = send_response(conn, STATUS_OK, NULL, 0);
			}
			break;
		}

		case CMD_GET_SEQ_DISTODATA: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int chan;
			if (payload_length == 4) {
				chan = GUINT32_FROM_BE(*(int*) payload);
			}
			if (payload_length != 4 || chan < 0 || chan >= com.seq.nb_layers) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (com.seq.distoparam[chan].index == DISTO_UNDEF) {
				const char* error_message = _("No distodata available");
				success = send_response(conn, STATUS_NONE, error_message, strlen(error_message));
				break;
			}
			// Calculate size needed for the response
			size_t stringsize = 0;
			if (com.seq.distoparam[chan].filename)
				stringsize = strlen(com.seq.distoparam[chan].filename) + 1;
			size_t varsize = sizeof(int64_t) + 2 * sizeof(double);
			size_t total_size = varsize + stringsize;
			unsigned char *response_buffer = g_malloc0(total_size);
			unsigned char *ptr = response_buffer;

			if (distodata_to_py(&com.seq.distoparam[chan], ptr, total_size)) {
				const char* error_message = _("Memory allocation error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_SET_IMAGE_HEADER: {
			if (refused_during_step_edit(conn, _("Changing the header"), &success))
				break;
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for SET_IMAGE_HEADER: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				gui_iface.set_suppress_redraws(TRUE);
				fits *fit = gfit_writer_lock();
				success = handle_set_image_header_request(conn, fit, info);
				g_rw_lock_writer_unlock(&fit->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				if (success)
					undo_drop_redo();
			}
			break;
		}

		case CMD_ADD_USER_POLYGON: {
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for ADD_USER_POLYGON: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				success = handle_add_user_polygon_request(conn, info);
			}
			break;
		}

		case CMD_DELETE_USER_POLYGON: {
			if (payload_length == 4) {
				int32_t id = GINT32_FROM_BE(*(int*) payload);
				gboolean deleted = delete_user_polygon(id);
				gui_iface.redraw_image_async(REDRAW_OVERLAY);
				if (!deleted) {
					siril_log_debug("Failed to delete user polygon with id %d\n", id);
					const char* error_msg = _("Invalid payload length");
					success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
					break;
				}
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				siril_log_debug("Invalid payload length for DELETE_USER_POLYGON: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}
		case CMD_CLEAR_USER_POLYGONS: {
			clear_user_polygons();
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_GET_USER_POLYGON: {
			if (payload_length == 4) {
				int32_t id = GINT32_FROM_BE(*(int*) payload);
				UserPolygon *polygon = find_polygon_by_id(id);
				if (!polygon) {
					siril_log_debug("Failed to find a user polygon with id %d\n", id);
					const char* error_msg = _("No polygon found matching id");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				size_t polygon_size;
				uint8_t *serialized = serialize_polygons_in_layer(polygon, NULL, &polygon_size);
				if (!serialized) {
					siril_log_debug("Failed to serialize the user polygon with id %d\n", id);
					const char* error_msg = _("Failed to serialize user polygon");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				}
				shared_memory_info_t *info = handle_rawdata_request(conn, serialized, polygon_size);
				success = send_shm_info(conn, info);
				g_free(serialized);
				free(info);
			} else {
				siril_log_debug("Invalid payload length for GET_USER_POLYGON: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_USER_POLYGON_LIST: {
			size_t polygon_list_size;
			GSList *polygons = gui_iface.get_user_polygons();
			if (g_slist_length(polygons) == 0) {
				siril_log_debug("No user polygons defined\n");
				const char* error_msg = _("No user polygons to serialize");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
			} else {
				uint8_t *serialized = serialize_polygons_in_layer(NULL, polygons, &polygon_list_size);
				if (!serialized) {
					siril_log_debug("Failed to serialize the user polygon list\n");
					const char* error_msg = _("Failed to serialize user polygon list");
					success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				} else {
					shared_memory_info_t *info = handle_rawdata_request(conn, serialized, polygon_list_size);
					success = send_shm_info(conn, info);
					g_free(serialized);
					free(info);
				}
			}
			break;
		}

		case CMD_CONFIRM_MESSAGEBOX: {
			const char *title = (const char *)payload;
			if (!title || title[0] == '\0' || payload_length < strlen(title) + 2) {
				const char* error_msg = _("Argument error");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			const char *message = title + strlen(title) + 1;  // Move past the null terminator
			if (!message || message[0] == '\0' || payload_length < strlen(title) + strlen(message) + 3) {
				const char* error_msg = _("Argument error");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			const char *confirm_label = message + strlen(message) + 1; // Move past the next null terminator
			if (!confirm_label || confirm_label[0] == '\0' || payload_length < strlen(title) + strlen(message) + strlen(confirm_label) + 3) {
				const char* error_msg = _("Argument error");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			uint8_t retval = gui_iface.confirm_dialog(title, message, confirm_label) ? 1 : 0;
			success = send_response(conn, STATUS_OK, (const char*)&retval, sizeof(uint8_t));
			break;
		}

		case CMD_GET_SEQ_FRAME_HEADER: {
			if (!sequence_is_loaded()) {
				const char* error_msg = _("No sequence loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			int index;
			if (payload_length == 4) {
				index = GUINT32_FROM_BE(*(int*) payload);
			}
			if (payload_length != 4 || index < 0 || index >= com.seq.number) {
				const char* error_msg = _("Incorrect command argument");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = calloc(1, sizeof(fits));
			int read_retval = seq_read_frame_metadata(&com.seq, index, fit);
			if (read_retval) {
				clearfits(fit);
				free(fit);
				const char* error_msg = read_retval == FITS_IS_FLIS ? _(FLIS_FRAME_ERROR) : _("Failed to read frame metadata");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (fit->header == NULL) {
				const char* error_msg = _("Image has no FITS header");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				clearfits(fit);
				free(fit);
				break;
			}
			// Prepare data
			guint32 length = strlen(fit->header) + 1;
			shared_memory_info_t *info = handle_rawdata_request(conn, fit->header, length);
			success = send_shm_info(conn, info);
			free(info);
			clearfits(fit);
			free(fit);
			break;
		}

		case CMD_CREATE_NEW_SEQ: {
			gchar* seqname = g_strndup(payload, payload_length);
			if (create_one_seq(seqname, SEQ_REGULAR)) {
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				const char* error_msg = _("Could not create the new sequence");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			g_free(seqname);
			break;
		}

		case CMD_DRAW_POLYGON: {
//			mouse_status_enum mouse_status = get_mouse_status();
/*			if (mouse_status > MOUSE_ACTION_SELECT_REG_AREA) {
				siril_log_debug("## Mouse mode: %d\n", (int) mouse_status);
				const char* error_msg = _("Wrong mouse mode");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
			}*/
			if (payload_length == 5) {
				uint32_t color = GUINT32_FROM_BE(*(uint32_t*) payload);
				gboolean fill = (gboolean) (*(uint8_t*) (payload + 4) != 0);
				gui_iface.set_poly_drawing(color, fill);
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				const char* error_msg = _("Invalid payload for CMD_DRAW_POLYGON");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_IMAGE_FILE: {
			gboolean with_pixels = TRUE;
			gboolean as_preview = FALSE;
			gboolean linked = FALSE;
			if (payload_length < 3) {
				const char* error_msg = _("Incorrect command argument");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			// Extract boolean flags from the first 2 bytes
			const char* pixelbool = payload;
			const char* previewbool = payload + 1;
			const char* linkedbool = payload + 2;
			with_pixels = BOOL_FROM_BYTE(*pixelbool);
			as_preview = BOOL_FROM_BYTE(*previewbool);
			linked = BOOL_FROM_BYTE(*linkedbool);
			// Extract the filepath string from remaining payload
			size_t filepath_length = payload_length - 3;
			if (filepath_length == 0 || filepath_length >= PATH_MAX) {
				const char* error_msg = _("Invalid filepath length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			// Null-terminate the filepath string
			char* filepath = g_malloc0(filepath_length + 1);
			memcpy(filepath, payload + 3, filepath_length);
			filepath[filepath_length] = '\0';
			// Check if file exists
			if (!g_file_test(filepath, G_FILE_TEST_EXISTS | G_FILE_TEST_IS_REGULAR)) {
				const char* error_msg = _("File does not exist or is not accessible");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				g_free(filepath);
				break;
			}
			if (refused_flis_file(conn, filepath, &success)) {
				g_free(filepath);
				break;
			}
			fits *fit = calloc(1, sizeof(fits));
			struct icc_own_profile own_icc;	// the script gets the profile of the file too
			icc_own_profile_begin(&own_icc, fit);
			if (read_single_image(filepath, fit, NULL, FALSE, NULL, FALSE, FALSE, FALSE)) {
				icc_own_profile_end(&own_icc);
				free(fit);
				g_free(filepath);
				const char* error_msg = _("Failed to read image file");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			g_free(filepath);

			// Calculate size needed for the response (same as sequence frame)
			size_t ffit_size = sizeof(uint64_t) * 13; // 13 vars packed to 64-bit
			size_t strings_size = FLEN_VALUE * 16;  // 13 string fields of FLEN_VALUE
			size_t numeric_size = sizeof(uint64_t) * 41 + sizeof(uint8_t); // 41 vars packed to 64-bit + 1-byte bool

			// Add stats size - 14 doubles per channel, up to 3 channels
			size_t stats_size = 3 * 14 * sizeof(double); // Stats for up to 3 channels

			size_t total_size = ffit_size + strings_size + numeric_size + stats_size;
			size_t shminfo_size = sizeof(shared_memory_info_t);
			total_size += shminfo_size * 3; // pixels, header, icc_profile
			unsigned char *response_buffer = g_try_malloc0(total_size);
			if (!response_buffer) {
				const char* error_message = _("Memory allocation error: response buffer");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				icc_own_profile_end(&own_icc);
				clearfits(fit);
				free(fit);
				break;
			}
			unsigned char *ptr = response_buffer;
			int ret = fits_to_py(fit, ptr, ffit_size);
			if (ret) {
				const char* error_message = _("fits_to_py conversion error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				goto CLEANUP_FILE;
			}
			ptr = response_buffer + ffit_size;
			ret = keywords_to_py(fit, ptr, (strings_size + numeric_size));
			if (ret) {
				const char* error_message = _("keywords_to_py conversion error");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
				goto CLEANUP_FILE;
			}

			// Ensure stats are computed
			gboolean cfa = fit->keywords.bayer_pattern[0] != '\0';
			fit->stats = calloc(fit->naxes[2], sizeof(imstats*));
			for (int layer = 0; layer < fit->naxes[2]; layer++) {
				int super_layer = layer;
				if (cfa)
					super_layer = -layer - 1;
				imstats* stat = statistics(NULL, -1, fit, super_layer, NULL, STATS_MAIN, MULTI_THREADED);
				if (!stat) {
					siril_log_error(_("Statistics computation failed for channel %d (all nil?).\n"), layer);
					continue;
				}
				fit->stats[layer] = stat;
			}

			// Add stats serialization
			ptr += strings_size + numeric_size;
			for (int channel = 0; channel < 3; channel++) {
				if (channel < fit->naxes[2] && fit->stats[channel]) {
					ret = imstats_to_py(fit->stats[channel], ptr, 14 * sizeof(double));
					if (ret) {
						const char* error_message = _("imstats_to_py conversion error");
						success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
						goto CLEANUP_FILE;
					}
				} else {
					// Fill with zeros if no stats available for this channel
					memset(ptr, 0, 14 * sizeof(double));
				}
				ptr += 14 * sizeof(double);
			}

			if (with_pixels) { // Add pixeldata as a shm region (if requested)
				rectangle region = (rectangle) {0, 0, fit->rx, fit->ry};
				shared_memory_info_t *info = handle_pixeldata_request(conn, fit, region, as_preview, linked);
				if (!info) // the error has already been sent
					goto CLEANUP_FILE;
				// Convert the values to BE
				TO_BE64_INTO(info->size, info->size, size_t);
				info->data_type = GUINT32_TO_BE(info->data_type);
				info->width = GUINT32_TO_BE(info->width);
				info->height = GUINT32_TO_BE(info->height);
				info->channels = GUINT32_TO_BE(info->channels);
				memcpy(ptr, info, sizeof(shared_memory_info_t));
				free(info);
			}
			ptr += sizeof(shared_memory_info_t);

			// Add header here as another shm region (always)
			guint32 headerlength = strlen(fit->header) + 1;
			shared_memory_info_t *headerinfo = handle_rawdata_request(conn, fit->header, headerlength);
			if (!headerinfo) // the error has already been sent
				goto CLEANUP_FILE;
			// Convert the values to BE
			TO_BE64_INTO(headerinfo->size, headerinfo->size, size_t);
			headerinfo->data_type = GUINT32_TO_BE(headerinfo->data_type);
			headerinfo->width = GUINT32_TO_BE(headerinfo->width);
			headerinfo->height = GUINT32_TO_BE(headerinfo->height);
			headerinfo->channels = GUINT32_TO_BE(headerinfo->channels);
			memcpy(ptr, headerinfo, sizeof(shared_memory_info_t));
			free(headerinfo);
			ptr += sizeof(shared_memory_info_t);

			// Add icc profile here as another shm
			cmsHPROFILE _f_icc = fit_get_icc_profile(fit);
			if (_f_icc) {
				guint32 profile_size;
				unsigned char* profile_data = get_icc_profile_data(_f_icc, &profile_size);
				shared_memory_info_t *info = handle_rawdata_request(conn, profile_data, profile_size);
				free(profile_data);
				if (!info) // the error has already been sent
					goto CLEANUP_FILE;
				// Convert the values to BE
				TO_BE64_INTO(info->size, info->size, size_t);
				info->data_type = GUINT32_TO_BE(info->data_type);
				info->width = GUINT32_TO_BE(info->width);
				info->height = GUINT32_TO_BE(info->height);
				info->channels = GUINT32_TO_BE(info->channels);
				memcpy(ptr, info, sizeof(shared_memory_info_t));
				free(info);
			}

			success = send_response(conn, STATUS_OK, response_buffer, total_size);
		CLEANUP_FILE:
			g_free(response_buffer);
			icc_own_profile_end(&own_icc);
			clearfits(fit);
			free(fit);
			break;
		}

		case CMD_ANALYSE_IMAGE_FROM_FILE: {
			if (payload_length < 1) {
				const char* error_msg = _("Incorrect command argument");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			if (payload_length >= PATH_MAX) {
				const char* error_msg = _("Invalid filepath length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			// Null-terminate the filepath string
			char* filepath = g_malloc0(payload_length + 1);
			memcpy(filepath, payload, payload_length);
			filepath[payload_length] = '\0';

			// Check if file exists
			if (!g_file_test(filepath, G_FILE_TEST_EXISTS | G_FILE_TEST_IS_REGULAR)) {
				const char* error_msg = _("File does not exist or is not accessible");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				g_free(filepath);
				break;
			}

			if (refused_flis_file(conn, filepath, &success)) {
				g_free(filepath);
				break;
			}
			fits *fit = calloc(1, sizeof(fits));
			// Disable debayering via the no_debayer argument rather than racily
			// toggling the global com.pref.debayer.open_debayer.
			int retval = read_single_image(filepath, fit, NULL, FALSE, NULL, FALSE, FALSE, TRUE);
			if (retval) {
				free(fit);
				g_free(filepath);
				const char* error_msg = _("Failed to read image file");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			g_free(filepath);

			// --- Image analysis ---
			int layer = fit->naxes[2] == 1 ? 0 : 1;
			rectangle selection = { 0, 0, fit->rx, fit->ry };
			imstats *stats = statistics(NULL, -1, fit, layer, &selection, STATS_SIGMEAN, MULTI_THREADED);
			double bgnoise = stats->bgnoise;
			if (fit->type == DATA_USHORT)
				bgnoise /= (USHRT_MAX_DOUBLE);
			free_stats(stats);

			imagetype_t imagetype = UNKNOWN;
			gchar *lower_image_type = g_ascii_strdown(fit->keywords.image_type, -1);
			if (g_strstr_len(lower_image_type, -1, "light") != NULL) {
				imagetype = LIGHT;
			} else if (g_strstr_len(lower_image_type, -1, "dark") != NULL) {
				imagetype = DARK;
			} else if (g_strstr_len(lower_image_type, -1, "flat") != NULL) {
				imagetype = FLAT;
			} else if (g_strstr_len(lower_image_type, -1, "bias") != NULL) {
				imagetype = BIAS;
			}
			g_free(lower_image_type);

			int nb_stars = 0;
			double roundness = 0.0;
			double fwhm = 0.0;
			if (imagetype != DARK && imagetype != FLAT && imagetype != BIAS) {
				// Analyse stars. Here we don't use findstar_worker because we only care about the number
				// of stars, mean roundness and mean FWHM
				psf_star **stars = NULL;
				image *input_image = calloc(1, sizeof(image));
				input_image->fit = fit;
				input_image->from_seq = NULL;
				input_image->index_in_seq = -1;
				stars = peaker(input_image, layer, &com.pref.starfinder_conf, &nb_stars,
						NULL, FALSE, FALSE, MAX_STARS, PSF_MOFFAT_BFREE, com.max_thread);
				free(input_image);

				for (int i = 0; i < nb_stars ; i++) {
					psf_star *star = stars[i];
					roundness += fabs(star->fwhmy / star->fwhmx);
					fwhm += (star->fwhmx + star->fwhmy);
				}
				if (nb_stars > 0) {
					roundness /= nb_stars;
					fwhm /= (2 * nb_stars);
				}
				free_fitted_stars(stars);
			}

			int64_t unix_timestamp = g_date_time_to_unix(fit->keywords.date_obs);
			int64_t channels = fit->naxes[2];
			int64_t height   = fit->naxes[1];
			int64_t width    = fit->naxes[0];

			// Capture filter string
			char filter_str[FLEN_VALUE];
			memset(filter_str, 0, sizeof(filter_str));
			g_strlcpy(filter_str, fit->keywords.filter, FLEN_VALUE-1);

			clearfits(fit);
			free(fit);

			// --- Response ---
			size_t total_size = 10 * sizeof(int64_t) + FLEN_VALUE; // numeric fields + filter string
			unsigned char *response_buffer = g_try_malloc0(total_size);
			if (!response_buffer) {
				const char* error_msg = _("Memory allocation failed");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}

			unsigned char *ptr = response_buffer;
			if (analysis_to_py(bgnoise, fwhm, 0.0, (int64_t) nb_stars, roundness, imagetype,
				unix_timestamp, channels, height, width, filter_str, ptr, total_size)) {
				const char* error_message = _("No analysis available");
				success = send_response(conn, STATUS_ERROR, error_message, strlen(error_message));
			} else {
				success = send_response(conn, STATUS_OK, response_buffer, total_size);
			}
			g_free(response_buffer);
			break;
		}

		case CMD_UNDO:
		case CMD_REDO: {
			if (undo_by_script(header->command == CMD_UNDO ? UNDO : REDO)) {
				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				const char *msg = _("Something else is being done with the image, nothing can be undone or redone now");
				success = send_response(conn, STATUS_ERROR, msg, strlen(msg));
			}
			break;
		}

		case CMD_CLEAR_UNDO_HISTORY: {
			undo_flush();
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_SET_IMAGE_ICCPROFILE: {
			if (refused_during_step_edit(conn, _("Changing the colour profile"), &success))
				break;
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for SET_IMAGE_ICCPROFILE: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				gui_iface.set_suppress_redraws(TRUE);
				fits *fit = gfit_writer_lock();
				success = handle_set_iccprofile_request(conn, info);
				g_rw_lock_writer_unlock(&fit->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				if (success)
					undo_drop_redo();
			}
			break;
		}

		case CMD_GET_SLIDER_STATE: {
			// Prepare the response data
			uint8_t response_data[8]; // 2 x 2 bytes for lo, hi + 4 for sliders_mode

			// Convert the integers to BE format for consistency across the UNIX socket
			int ilo = 0, ihi = 0xFFFF;
			gui_iface.get_display_lo_hi(&ilo, &ihi);
			uint16_t lo_BE = GUINT16_TO_BE((guint16)ilo);
			uint16_t hi_BE = GUINT16_TO_BE((guint16)ihi);
			uint32_t mode_BE = GUINT32_TO_BE((guint32)gui_iface.get_sliders_mode());

			// Copy the packed data into the response buffer
			memcpy(response_data, &lo_BE, sizeof(uint16_t));
			memcpy(response_data + 2, &hi_BE, sizeof(uint16_t));
			memcpy(response_data + 4, &mode_BE, sizeof(uint32_t));

			// Send success response with dimensions
			success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			break;
		}

		case CMD_GET_STFMODE: {
			// Prepare the response data
			uint8_t response_data[4]; // 4 for STF mode

			// Convert the integers to BE format for consistency across the UNIX socket
			uint32_t mode_BE = GUINT32_TO_BE((guint32)gui_iface.get_rendering_mode());

			// Copy the packed data into the response buffer
			memcpy(response_data, &mode_BE, sizeof(uint32_t));

			// Send success response with dimensions
			success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			break;
		}

		case CMD_GET_STF_LINKED: {
			// Prepare the response data
			uint8_t response_data[4]; // 4 for STF mode

			// Convert the integers to BE format for consistency across the UNIX socket
			gboolean linked = gui_iface.get_channels_linked();
			uint32_t linked_BE = GUINT32_TO_BE((uint32_t) linked);

			// Copy the packed data into the response buffer
			memcpy(response_data, &linked_BE, sizeof(uint32_t));

			// Send success response with dimensions
			success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			break;
		}

		case CMD_SET_STFMODE: {
			if (com.headless)
				break; // Ignore this command if we are headless
			gboolean result = single_image_is_loaded() || sequence_is_loaded();
			if (result) {
				// Validate payload length - can be 4 (mode only), 8 (lo+hi), or 12 (lo+hi+mode)
				if (payload_length == 4) {
					// Mode only
					guint32 mode_BE = *(guint32*) payload;
					guint32 mode = GUINT32_FROM_BE(mode_BE);
					display_mode stf = (display_mode) mode;

					if (mode > DISPLAY_MODE_MAX) {
						const char* error_msg = _("Failed to set STF - invalid mode value");
						success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
						if (!success)
							siril_log_debug("Error in send_response\n");
					} else {
						// Set STF
						gui_iface.set_rendering_mode((int)stf);
						gui_iface.redraw_image_sync(REDRAW_ALL);
						success = send_response(conn, STATUS_OK, NULL, 0);
					}
				} else {
					const char* error_msg = _("Failed to set slider state - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				// Handle error - no image loaded
				const char* error_msg = _("Failed to set slider state - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_STF_LINKED: {
			if (com.headless)
				break;
			gboolean result = single_image_is_loaded() || sequence_is_loaded();
			if (result) {
				if (payload_length == 1) {
					uint8_t statebyte = payload[0];
					gboolean state = (statebyte);
					gui_iface.set_channels_linked(state);
					gui_iface.redraw_image_sync(REDRAW_ALL);
					success = send_response(conn, STATUS_OK, NULL, 0);
				} else {
					const char* error_msg = _("Failed to set slider state - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				const char* error_msg = _("Failed to set slider state - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_PANZOOM: {
			// Prepare the response data
			uint8_t response_data[3 * sizeof(double)];

			double x_off = 0.0, y_off = 0.0;
			gui_iface.get_display_offset(&x_off, &y_off);
			double zoom = gui_iface.get_zoom_value();
			TO_BE64_INTO(x_off, x_off, double);
			TO_BE64_INTO(y_off, y_off, double);
			TO_BE64_INTO(zoom, zoom, double);

			// Copy the packed data into the response buffer
			memcpy(response_data, &x_off, sizeof(double));
			memcpy(response_data + sizeof(double), &y_off, sizeof(double));
			memcpy(response_data + 2 * sizeof(double), &zoom, sizeof(double));

			// Send success response with dimensions
			success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			break;
		}

		case CMD_SET_SLIDER_MODE: {
			if (com.headless)
				break; // Ignore this command if we are headless
			gboolean result = single_image_is_loaded();
			if (result) {
				// Validate payload length - must be 4
				if (payload_length == 4) {
					// Mode only
					guint32 mode_BE = *(guint32*) payload;
					guint32 mode = GUINT32_FROM_BE(mode_BE);
					sliders_mode sliders = (sliders_mode) mode;

					if (mode > USER) {
						const char* error_msg = _("Failed to set slider state - invalid mode value");
						success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
						if (!success)
							siril_log_debug("Error in send_response\n");
					} else {
						// Set slider mode only
						gui_iface.set_sliders_mode((int)sliders);
						gui_iface.redraw_image_sync(REDRAW_ALL);
						success = send_response(conn, STATUS_OK, NULL, 0);
					}
				} else {
					const char* error_msg = _("Failed to set slider state - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				// Handle error - no image loaded
				const char* error_msg = _("Failed to set slider state - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_SLIDER_LOHI: {
			if (com.headless)
				break; // Ignore this command if we are headless
			gboolean result = single_image_is_loaded();
			if (result) {
				// Validate payload length - can be 4 (mode only), 8 (lo+hi), or 12 (lo+hi+mode)
				if (payload_length == 8) {
					// Mode only
					guint32* values = (guint32*) payload;
					guint32 lo = GUINT32_FROM_BE(values[0]);
					guint32 hi = GUINT32_FROM_BE(values[1]);
					if (lo >= hi || lo > 65535 || hi > 65535) {
						const char* error_msg = _("Error: invalid slider values");
						success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
						if (!success)
							siril_log_debug("Error in send_response\n");
					}  else {
						gui_iface.set_cutoff_values(lo, hi);
						gui_iface.redraw_image_sync(REDRAW_ALL);
						success = send_response(conn, STATUS_OK, NULL, 0);
					}
				} else {
					const char* error_msg = _("Failed to set slider values - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				// Handle error - no image loaded
				const char* error_msg = _("Failed to set slider values - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_PAN: {
			if (com.headless)
				break; // Ignore this command if we are headless
			gboolean result = single_image_is_loaded();
			if (result) {
				// Validate payload length
				if (payload_length == 2 * sizeof(double)) {
					// Mode only
					double* values = (double*) payload;
					double xoff, yoff;
					TO_BE64_INTO(xoff, values[0], double);
					TO_BE64_INTO(yoff, values[1], double);
					gui_iface.set_display_offset(xoff, yoff);
					gui_iface.redraw_image_sync(REDRAW_IMAGE);
					success = send_response(conn, STATUS_OK, NULL, 0);
				} else {
					const char* error_msg = _("Failed to set display offset - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				// Handle error - no image loaded
				const char* error_msg = _("Failed to set display offset - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_ZOOM: {
			if (com.headless)
				break; // Ignore this command if we are headless
			gboolean result = single_image_is_loaded();
			if (result) {
				// Validate payload length
				if (payload_length == sizeof(double)) {
					double* values = (double*) payload;
					double zoom;
					TO_BE64_INTO(zoom, values[0], double);
					if (zoom <= 0.0)
						zoom = ZOOM_FIT;
					gui_iface.set_zoom_value(zoom);
					if (zoom == ZOOM_FIT)
						gui_iface.reset_display_offset();
					gui_iface.update_zoom_label();
					gui_iface.redraw_image_sync(REDRAW_IMAGE);
					success = send_response(conn, STATUS_OK, NULL, 0);
				} else {
					const char* error_msg = _("Failed to set display offset - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				// Handle error - no image loaded
				const char* error_msg = _("Failed to set display offset - no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_SET_IMAGE_FILENAME: {

			if (payload_length > 0) {
				// Allocate memory for the filename string (payload + null terminator)
				gchar* filename = malloc(payload_length + 1);
				memcpy(filename, payload, payload_length);
				filename[payload_length] = '\0'; // Null-terminate the string
				gboolean exists = g_file_test(filename, G_FILE_TEST_EXISTS);
				if (!com.uniq) {
					// A name for an image the script produced, or the file it
					// read: only the second is an origin "from a file".
					create_uniq_from_gfit(filename, exists,
					                      exists ? "file" : "generated");  // com.uniq takes ownership of filename, no need to free it here
				} else {
					free(com.uniq->filename);
					com.uniq->filename = filename; // com.uniq takes ownership of filename, no need to free it here
					com.uniq->fileexist = exists;
				}

				// Update GUI
				siril_add_pythonsafe_idle(open_single_image_from_gfit, NULL);

				success = send_response(conn, STATUS_OK, NULL, 0);
			} else {
				const char* error_msg = _("Failed to set image filename - empty filename provided");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				if (!success)
					siril_log_debug("Error in send_response\n");
			}
			break;
		}

		case CMD_GET_SIRIL_LOG: {
			if (com.headless) {
				const char* error_msg = _("Log only available in GUI mode");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			// Prepare data
			gchar *log = gui_iface.get_log_as_string();
			guint32 length = strlen(log) + 1;
			shared_memory_info_t *info = handle_rawdata_request(conn, log, length);
			// Send data
			success = send_shm_info(conn, info);
			// Clean up
			free(info);
			g_free(log);
			break;
		}

		case CMD_SAVE_IMAGE_FILE: {
			if (payload_length != sizeof(save_image_info_t)) {
				siril_log_debug("Invalid payload length for SAVE_IMAGE_FILE: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				success = handle_save_image_file_request(conn, payload, payload_length);
			}
			break;
		}

		case CMD_GET_IMAGE_MASK: {
			if (!single_image_is_loaded()) {
				const char* error_msg = _("No image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			fits *fit = gfit_reader_lock();
			if (fit->mask == NULL || fit->mask->data == NULL) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no mask");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;
			}
			// Prepare data
			guint32 profile_size = fit->rx * fit->ry * (fit->mask->bitpix / 8);

			shared_memory_info_t *info = handle_rawdata_request(conn, fit->mask->data, profile_size);
			if (info) {
				info->width = (guint32) fit->rx;
				info->height = (guint32) fit->ry;
				info->data_type = (guint32) fit->mask->bitpix; // "misuse" the data_type field for bitpix, this is a bit different to its use for image data
			}
			g_rw_lock_reader_unlock(&fit->rwlock);
			success = send_shm_info(conn, info);
			free(info);
			break;
		}

		case CMD_SET_IMAGE_MASK: {
			if (refused_on_active_layer(conn, _("Changing the mask"), &success))
				break;
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for SET_IMAGE_MASK: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				if (conn->thread_claimed && single_image_is_loaded()
				    && nde_script_step_begin(nde_capture_target_item(), FALSE)
				    && !nde_script_step_store_start(_("Changing the mask"))) {
					success = refuse_for_storage(conn);
					break;
				}
				gui_iface.set_suppress_redraws(TRUE);
				fits *fit = gfit_writer_lock();
				success = handle_set_image_mask_request(conn, fit, info);
				g_rw_lock_writer_unlock(&fit->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				if (success)
					undo_drop_redo();
				gui_iface.show_or_hide_mask_tab();
				if (!com.script) {
					gui_iface.redraw_mask_idle(TRUE); // mask data changed: tints are stale
				}
			}
			break;
		}

		case CMD_SET_IMAGE_MASK_STATE: {
			if (refused_during_step_edit(conn, _("Changing the mask"), &success))
				break;
			gui_iface.set_suppress_redraws(TRUE);
			fits *fit = gfit_writer_lock();
			if (single_image_is_loaded() && fit->mask && fit->mask->data) {
				if (payload_length == 1) {
					uint8_t statebyte = payload[0];
					gboolean state = (statebyte);
					set_mask_active(fit, state);
					g_rw_lock_writer_unlock(&fit->rwlock);
					gui_iface.set_suppress_redraws(FALSE);
					success = send_response(conn, STATUS_OK, NULL, 0);
				} else {
					g_rw_lock_writer_unlock(&fit->rwlock);
					gui_iface.set_suppress_redraws(FALSE);
					const char* error_msg = _("Failed to set mask state - invalid payload length");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					if (!success)
						siril_log_debug("Error in send_response\n");
				}
			} else {
				g_rw_lock_writer_unlock(&fit->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				const char* error_msg = _("Failed to set mask state - no image loaded or image has no mask");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		case CMD_GET_IMAGE_MASK_STATE: {
			// Prepare the response data
			uint8_t response_data[4]; // 4 for STF mode

			fits *fit = gfit_reader_lock();
			if (!fit->mask || !fit->mask->data) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				const char* error_msg = _("Image has no mask");
				success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
				break;

			}
			// Convert the integers to BE format for consistency across the UNIX socket
			gboolean linked = fit->mask_active;
			uint32_t linked_BE = GUINT32_TO_BE((uint32_t) linked);
			g_rw_lock_reader_unlock(&fit->rwlock);

			// Copy the packed data into the response buffer
			memcpy(response_data, &linked_BE, sizeof(uint32_t));

			// Send success response with dimensions
			success = send_response(conn, STATUS_OK, response_data, sizeof(response_data));
			break;
		}

		case CMD_MASK_UPDATE_POLYGON: {
			if (refused_on_active_layer(conn, _("Changing the mask"), &success))
				break;
			if (payload_length != sizeof(incoming_image_info_t)) {
				siril_log_debug("Invalid payload length for ADD_USER_POLYGON: %u\n", payload_length);
				const char* error_msg = _("Invalid payload length");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			} else {
				incoming_image_info_t* info = (incoming_image_info_t*)payload;
				info->shm_name[sizeof(info->shm_name) - 1] = '\0';
				info->size = GUINT64_FROM_BE(info->size);
				success = handle_mask_update_polygon_request(conn, info);
			}
			break;
		}

		case CMD_OPEN_DIALOG: {
			DialogID index;
			if (com.headless) {
				const char* error_msg = _("SirilInterface.open_dialog() cannot be run headless");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			if (payload_length != 4) {
				const char* error_msg = _("Incorrect command arguments");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			} else {
				index = (DialogID) GUINT32_FROM_BE(*(int*) payload);
				if (index < 0 || index >= gui_iface.number_of_dialogs()) {
					const char* error_msg = _("Incorrect command arguments");
					success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
					break;
				} else {
					const gchar *action_name;
					gboolean appmap = FALSE;
					switch (index) {
						case ANNOTATE_DIALOG:
							action_name = "annotate-dialog";
							break;
						case ASINH_DIALOG:
							action_name = "asinh-processing";
							break;
						case ASTROMETRY_DIALOG:
							action_name = "astrometry";
							break;
						case DENOISE_DIALOG:
							action_name = "denoise-processing";
							break;
						case BACKGROUND_EXTRACTION_DIALOG:
							action_name = "background-extr-processing";
							break;
						case BINXY_DIALOG:
							action_name = "binning-processing";
							break;
						case CANON_FIXBANDING_DIALOG:
							action_name = "fix-banding-processing";
							break;
						case CCM_DIALOG:
							action_name = "ccm-processing";
							break;
						case CLAHE_DIALOG:
							action_name = "clahe-processing";
							break;
						case COMPOSITION_DIALOG:
							action_name = "rgb-compositing-processing";
							break;
						case COMPSTARS:
							action_name = "compstars";
							break;
						case COLOR_CALIBRATION:
							action_name = "color-calib-processing";
							break;
						case COSMETIC_DIALOG:
							action_name = "cosmetic-processing";
							break;
						case CURVES_DIALOG:
							action_name = "curves-processing";
							break;
						case BDECONV_DIALOG:
							action_name="deconvolution-processing";
							break;
						case DIALOG_FFT:
							action_name="fft-processing";
							break;
						case DIALOG_STAR_REMIX:
							action_name="star-remix-processing";
							break;
						case EDGE_DIALOG:
							action_name="ccd-inspector";
							break;
						case EPF_DIALOG:
							action_name="epf-processing";
							break;
						case EXTRACT_CHANNEL_DIALOG:
							action_name="split-channel-processing";
							break;
						case EXTRACT_WAVELETS_LAYERS_DIALOG:
							action_name="split-wavelets-processing";
							break;
						case FILE_INFORMATION:
							action_name="image-information";
							break;
						case GHT_DIALOG:
							action_name = "payne-processing";
							break;
						case HISTOGRAM_DIALOG:
							action_name="histo-processing";
							break;
						case KEYWORDS_DIALOG:
							action_name="fits-header";
							break;
						case ICC_DIALOG:
							action_name="icc-tool";
							break;
						case LINEARMATCH_DIALOG:
							action_name="linearmatch-processing";
							break;
						case MEDIAN_DIALOG:
							action_name="medianfilter-processing";
							break;
						case MERGE_CFA_DIALOG:
							action_name="merge-cfa-processing";
							break;
						case NINA_LIGHT_CURVE:
							action_name="nina_light_curve";
							break;
						case PIXEL_MATH_DIALOG:
							action_name="pixel-math";
							break;
						case RESAMPLE_DIALOG:
							action_name="resample-processing";
							break;
						case RGRADIENT_DIALOG:
							action_name="rgradient-processing";
							break;
						case ROTATION_DIALOG:
							action_name="rotation-processing";
							break;
						case S_PCC_DIALOG:
							action_name="spcc-processing";
							break;
						case SATU_DIALOG:
							action_name="saturation-processing";
							break;
						case SCNR_DIALOG:
							action_name="remove-green-processing";
							break;
						case SEQLIST_DIALOG:
							action_name="seq-list";
							break;
						case SPLIT_CFA_DIALOG:
							action_name="split-cfa-processing";
							break;
						case STARS_LIST_WINDOW:
							action_name="dyn-psf";
							break;
						case STAT_WINDOW:
							action_name="statistics";
							break;
						case UNPURPLE_DIALOG:
							action_name="unpurple-processing";
							break;
						case WAVELETS_DIALOG:
							action_name="wavelets-processing";
							break;
						case PCC_DIALOG:
							action_name="pcc-processing";
							break;
						case CWD_DIALOG:
							action_name="cwd";
							break;
						case PREFS_DIALOG:
							action_name="preferences";
							appmap = TRUE;
							break;
						case OPEN_DIALOG:
							action_name="open";
							appmap = TRUE;
							break;
						case SAVEAS_DIALOG:
							action_name="save-as";
							appmap = TRUE;
							break;
						case ABOUT_DIALOG:
							action_name="about";
							appmap = TRUE;
							break;
						default:
							action_name=NULL;
							g_warning("Unhandled DialogID: %d", index);
							break;
					}
					ActionResult result = (ActionResult)gui_iface.activate_action(action_name, appmap);
					const char* error_msg;
					switch (result) {
						case ACTION_SUCCESS:
							success = send_response(conn, STATUS_OK, NULL, 0);
							break;
						case ACTION_NOT_FOUND:
							error_msg = _("Action not found");
							success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
							break;
						case ACTION_DISABLED:
							error_msg = _("Action disabled");
							success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
							break;
						case ACTION_NULL_DATA:
							error_msg = _("NULL data provided");
							success = send_response(conn, STATUS_NONE, error_msg, strlen(error_msg));
							break;
						case ACTION_WINDOW_MISSING:
						default:
							error_msg = _("Error: Window missing!");
							success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
							break;
					}
					break;
				}
			}
		}

		case CMD_DECLARE_REPLAYABLE: {
			/* NDE phase 5: the script declares its argument schema (JSON built
			 * by sirilpy from the argparse parser).  Outside a capture scope
			 * (e.g. during a replay re-run) this is a harmless no-op — scripts
			 * must behave identically either way. */
			if (payload_length == 0) {
				const char* error_msg = _("Empty replay schema");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
				break;
			}
			gchar *schema = g_strndup(payload, payload_length);
			nde_script_scope_declare_replayable(schema);
			g_free(schema);
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_RECORD_REPLAY_ARGS: {
			/* NDE phase 5: the script commits its final argument values (a JSON
			 * argv array built by sirilpy).  This is the commit signal that
			 * upgrades the script's record to Tier-C; a well-behaved script
			 * sends it only on Apply, never on preview or cancel.  No-op when
			 * no capture scope is open (replay re-runs). */
			gchar *args = g_strndup(payload, payload_length);
			nde_script_scope_record_args(args ? args : "");
			g_free(args);
			success = send_response(conn, STATUS_OK, NULL, 0);
			break;
		}

		case CMD_GET_PIXELDATA_CHECKSUM: {
			guint64 value;
			fits *fit = gfit_reader_lock();
			gboolean ok = fits_pixel_hash(fit, &value);
			g_rw_lock_reader_unlock(&fit->rwlock);
			if (ok) {
				char text[17];
				g_snprintf(text, sizeof(text), "%016" G_GINT64_MODIFIER "x", value);
				success = send_response(conn, STATUS_OK, text, 16);
			} else {
				const char* error_msg = _("Failed to calculate the checksum: no image loaded");
				success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			}
			break;
		}

		default:
			siril_log_debug("Unknown command: %d\n", header->command);
			const char* error_msg = _("Unknown command");
			success = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
			break;
	}

	if (!success) {
		siril_log_debug("Failed to send response\n");
	}
}
