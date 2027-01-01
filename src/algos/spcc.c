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

#include <gsl/gsl_interp.h>

#include "algos/colors.h"
#include "algos/photometric_cc.h"
#include "algos/siril_wcs.h"
#include "algos/spcc.h"
#include "core/icc_profile.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "git-version.h"

// Uncomment for verbose data on xpsampled_to_xyY
//#define XYYDEBUG

const double xpsampled_wl[XPSAMPLED_LEN] = {336,338,340,342,344,346,348,350,352,354,356,358,360,362,364,366,368,370,372,374,376,378,380,382,384,386,388,390,392,394,396,398,400,402,404,406,408,410,412,414,416,418,420,422,424,426,428,430,432,434,436,438,440,442,444,446,448,450,452,454,456,458,460,462,464,466,468,470,472,474,476,478,480,482,484,486,488,490,492,494,496,498,500,502,504,506,508,510,512,514,516,518,520,522,524,526,528,530,532,534,536,538,540,542,544,546,548,550,552,554,556,558,560,562,564,566,568,570,572,574,576,578,580,582,584,586,588,590,592,594,596,598,600,602,604,606,608,610,612,614,616,618,620,622,624,626,628,630,632,634,636,638,640,642,644,646,648,650,652,654,656,658,660,662,664,666,668,670,672,674,676,678,680,682,684,686,688,690,692,694,696,698,700,702,704,706,708,710,712,714,716,718,720,722,724,726,728,730,732,734,736,738,740,742,744,746,748,750,752,754,756,758,760,762,764,766,768,770,772,774,776,778,780,782,784,786,788,790,792,794,796,798,800,802,804,806,808,810,812,814,816,818,820,822,824,826,828,830,832,834,836,838,840,842,844,846,848,850,852,854,856,858,860,862,864,866,868,870,872,874,876,878,880,882,884,886,888,890,892,894,896,898,900,902,904,906,908,910,912,914,916,918,920,922,924,926,928,930,932,934,936,938,940,942,944,946,948,950,952,954,956,958,960,962,964,966,968,970,972,974,976,978,980,982,984,986,988,990,992,994,996,998,1000,1002,1004,1006,1008,1010,1012,1014,1016,1018,1020};

xpsampled init_xpsampled() {
	xpsampled xps = { xpsampled_wl, { 0.0 } };
	return xps;
}

cmsCIExyY xpsampled_to_xyY(xpsampled* xps, const cmf_pref cmf, const double minwl, const double maxwl) {
	cmsCIEXYZ XYZ;
	cmsCIExyY xyY;
	double	*dbl_si_x = malloc(XPSAMPLED_LEN * sizeof(double)),
			*dbl_si_y = malloc(XPSAMPLED_LEN * sizeof(double)),
			*dbl_si_z = malloc(XPSAMPLED_LEN * sizeof(double));
	if (cmf == CMF_1931_2DEG) {
		for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
			dbl_si_x[i] = xps->y[i] * x1931(xps->x[i]);
			dbl_si_y[i] = xps->y[i] * y1931(xps->x[i]);
			dbl_si_z[i] = xps->y[i] * z1931(xps->x[i]);
#ifdef XYYDEBUG
			siril_log_debug("%f %f %f %f %f\n", xps->x[i], xps->y[i], dbl_si_x[i], dbl_si_y[i], dbl_si_z[i]);
#endif
		}
	} else {
		for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
			dbl_si_x[i] = xps->y[i] * x1964(xps->x[i]);
			dbl_si_y[i] = xps->y[i] * y1964(xps->x[i]);
			dbl_si_z[i] = xps->y[i] * z1964(xps->x[i]);
		}
	}
	gsl_interp *interp = gsl_interp_alloc(gsl_interp_akima, XPSAMPLED_LEN);
	gsl_interp_init(interp, xps->x, dbl_si_x, XPSAMPLED_LEN);
	gsl_interp_accel *acc = gsl_interp_accel_alloc();
	XYZ.X = gsl_interp_eval_integ(interp, xps->x, dbl_si_x, minwl, maxwl, acc);
	gsl_interp_accel_reset(acc);
	free(dbl_si_x);

	gsl_interp_init(interp, xps->x, dbl_si_y, XPSAMPLED_LEN);
	XYZ.Y = gsl_interp_eval_integ(interp, xps->x, dbl_si_y, minwl, maxwl, acc);
	gsl_interp_accel_reset(acc);
	free(dbl_si_y);

	gsl_interp_init(interp, xps->x, dbl_si_z, XPSAMPLED_LEN);
	XYZ.Z = gsl_interp_eval_integ(interp, xps->x, dbl_si_z, minwl, maxwl, acc);
	free(dbl_si_z);
	gsl_interp_free(interp);
	gsl_interp_accel_free(acc);
	cmsXYZ2xyY(&xyY, &XYZ);
	return xyY;
}

// Convert from flux in W m^-2 nm^-1 to relative photon count normalised at 550nm
// for consistency with how we handle white references and camera photon counting
// behaviour.
void flux_to_relcount(xpsampled *xps) {
	for (int j = 0 ; j < XPSAMPLED_LEN; j++) {
		xps->y[j] *= xps->x[j];
	}
	double norm = xps->y[82];
	for (int j = 0 ; j < XPSAMPLED_LEN; j++) {
		xps->y[j] /= norm;
	}
}

// Functions dealing with atmospheric correction
// =============================================

// Function to calculate tau_R (the wavelength dependent Rayleigh scattering coefficient)

static double tau_R(double lambda, double H, double p) {
	double term1 = p / 1013.25; // standard atmospheric pressure in hPa
	double term2 = 0.00864 + 6.5e-6 * H;
	double exponent = -(3.916 + 0.074 * lambda + 0.050 / lambda);
	double term3 = pow(lambda, exponent);
	return term1 * term2 * term3;
}

// Function to calculate airmass X using the expression from Young (1994)

double compute_airmass(double z) {
	double z_rad = z * G_PI / 180.0; // Convert degrees to radians
	double cos_z = cos(z_rad);
	double cos_z2 = cos_z * cos_z;
	double cos_z3 = cos_z2 * cos_z;

	double numerator = 1.002432 * cos_z2 + 0.148386 * cos_z + 0.0096467;
	double denominator = cos_z3 + 0.149864 * cos_z2 + 0.0102963 * cos_z + 0.000303978;

	return numerator / denominator;
}

// Function to calculate transmittance
// -----------------------------------
// This currently only models Rayleigh scattering, which is simple to model and highly stable
// Aerosol extinction is omitted: the extinction coefficients are small, not very
// wavelength dependent in the visible region and more variable with atmospheric
// conditions.
// TODO: consider a simplified absorption model. Absorption bands have pretty low
// extinction coefficients over the visible spectrum but there is a small wavelength
// dependence (broad but weak absorption at red wavelengths around 600nm due to
// Ozone Chappuis bands) and sharp lines at 688nm and 762nm (Fraunhofer A and B
// bands), though above 700nm is not really important for SPCC.

static double transmittance(double lambda, double H, double p, double X) {
	lambda /= 1000.0; // tau_R requires wavelength in microns, we want to provide it in nm
	H /= 1000.0; // tau_R requires H in km, we want to provide it in m
	double tau = tau_R(lambda, H, p);
	return exp(-tau * X);
}

// Function to calculate atmospheric pressure at height h from sea level pressure P0

static double pressure_at_height(double P0, double h) {
	// Constants
	double L = 0.0065; // Temperature lapse rate in K/m
	double T0 = 288.15; // Sea level standard temperature in K
	double g = 9.80665; // Acceleration due to gravity in m/s^2
	double M = 0.0289644; // Molar mass of Earth's air in kg/mol
	double R = 8.3144598; // Universal gas constant in J/(mol·K)

	// Calculate the pressure at height h
	double exponent = (g * M) / (R * L);
	double pressure = P0 * pow(1 - (L * h) / T0, exponent);

	return pressure;
}

void fill_xpsampled_from_atmos_model(xpsampled *out, struct photometric_cc_data *args) {
	double airmass;
	double centalt = args->fit->keywords.centalt;
	if (args->fit->keywords.airmass > 0.0) {
		airmass = args->fit->keywords.airmass;
	} else if (centalt > 0.0 && centalt <= 90.0) {
		airmass = compute_airmass(90.0 - centalt);
	} else {
		// Final fallback: astrophotographers usually aim for > 30deg alt to minimize poor
		// seeing caused by turbulence. The average zenith angle for all parts of the sky
		// with zenith angle <= 60deg is 41.9deg
		airmass = compute_airmass(41.9);
	}
	double pressure = args->atmos_pressure_is_slp ? pressure_at_height(args->atmos_pressure, args->atmos_obs_height) : args->atmos_pressure;
	double maxval = -DBL_MAX;
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		out->y[i] = transmittance(out->x[i], args->atmos_obs_height, pressure, airmass);
		if (out->y[i] > maxval) maxval = out->y[i];
	}
	// Normalize
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		out->y[i] /= maxval;
	}
}

/* Fills a destination xpsampled at evenly spaced wavelength intervals
 * from a source spcc_object. This allows library sensor / filter
 * spectral_intensities to be stored as unevenly spaced data points that suit the
 * data, but interpolated to the same spacings as the Gaia DR3 data. */

void init_xpsampled_from_library(xpsampled *out, spcc_object *in) {
	const int n = in->n;
	gsl_interp *interp = gsl_interp_alloc(gsl_interp_akima, (size_t) n);
	gsl_interp_init(interp, in->x, in->y, n);
	gsl_interp_accel *acc = gsl_interp_accel_alloc();
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		if (out->x[i] < in->x[0] || out->x[i] > in->x[n-1])
			out->y[i] = 0.0;
		else
			out->y[i] = max(0.0, gsl_interp_eval(interp, in->x, in->y, out->x[i], acc));
	}
	gsl_interp_free(interp);
	gsl_interp_accel_free(acc);
	return;
}

// Takes one xpsampled and multiplies each value by the (interpolated)
// value of a second spectral intensity at each of spcc_objectthe wavelength values of the
// first one. Result is passed back in *result.
// The two spectral_intensities must be compatible (i.e. a->n = b->n,
// a->x[i] = b->x[i] for all i.

void multiply_xpsampled(xpsampled *result, const xpsampled *a, const xpsampled *b) {
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		result->y[i] = a->y[i] * b->y[i];
	}
	return;
}

void multiply_xpsampled_scalar(xpsampled *a, const float b) {
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		a->y[i] *= b;
	}
	return;
}

// Uses the gsl interp_integ routine to evaluate the integral
// of the product of an xpsampled and a given CIE color
// matching function. This is returned as a cmsCIExyY with the
// Y component set to 1.0

double integrate_xpsampled(const xpsampled *xps, const double minwl, const double maxwl) {
	gsl_interp *interp = gsl_interp_alloc(gsl_interp_akima, (size_t) XPSAMPLED_LEN);
	gsl_interp_init(interp, xps->x, xps->y, XPSAMPLED_LEN);
	gsl_interp_accel *acc = gsl_interp_accel_alloc();
	double result = gsl_interp_eval_integ(interp, xps->x, xps->y, minwl, maxwl, acc);
	gsl_interp_free(interp);
	gsl_interp_accel_free(acc);
	return result;
}

double xpsampled_wl_weighted_sum(xpsampled *a) {
	xpsampled b = init_xpsampled();
	for (int i = 0 ; i < XPSAMPLED_LEN ; i++) {
		b.y[i] = a->x[i] * a->y[i];
	}
	return integrate_xpsampled(&b, XPSAMPLED_MIN_WL, XPSAMPLED_MAX_WL);
}

static GList *spcc_entry_list(spcc_entry which) {
	switch (which) {
		case SPCC_MONO_SENSOR:	return com.spcc_data.mono_sensors;
		case SPCC_FILTER_R:	return com.spcc_data.mono_filters[RLAYER];
		case SPCC_FILTER_G:	return com.spcc_data.mono_filters[GLAYER];
		case SPCC_FILTER_B:	return com.spcc_data.mono_filters[BLAYER];
		case SPCC_OSC_SENSOR:	return com.spcc_data.osc_sensors;
		case SPCC_FILTER_OSC:	return com.spcc_data.osc_filters;
		case SPCC_FILTER_LPF:	return com.spcc_data.osc_lpf;
		default:		return com.spcc_data.wb_ref;
	}
}

int *spcc_entry_position(struct photometric_cc_data *args, spcc_entry which) {
	switch (which) {
		case SPCC_MONO_SENSOR:	return &args->selected_sensor_m;
		case SPCC_FILTER_R:	return &args->selected_filter_r;
		case SPCC_FILTER_G:	return &args->selected_filter_g;
		case SPCC_FILTER_B:	return &args->selected_filter_b;
		case SPCC_OSC_SENSOR:	return &args->selected_sensor_osc;
		case SPCC_FILTER_OSC:	return &args->selected_filter_osc;
		case SPCC_FILTER_LPF:	return &args->selected_filter_lpf;
		default:		return &args->selected_white_ref;
	}
}

static const gchar *spcc_entry_label(spcc_entry which) {
	switch (which) {
		case SPCC_MONO_SENSOR:	return _("mono sensor");
		case SPCC_FILTER_R:	return _("red filter");
		case SPCC_FILTER_G:	return _("green filter");
		case SPCC_FILTER_B:	return _("blue filter");
		case SPCC_OSC_SENSOR:	return _("OSC sensor");
		case SPCC_FILTER_OSC:	return _("OSC filter");
		case SPCC_FILTER_LPF:	return _("DSLR low-pass filter");
		default:		return _("white reference");
	}
}

gboolean spcc_entry_is_used(const struct photometric_cc_data *args, spcc_entry which) {
	switch (which) {
		case SPCC_MONO_SENSOR:	return args->spcc_mono_sensor;
		case SPCC_FILTER_R:
		case SPCC_FILTER_G:
		case SPCC_FILTER_B:	return args->spcc_mono_sensor && !args->nb_mode;
		case SPCC_OSC_SENSOR:	return !args->spcc_mono_sensor;
		case SPCC_FILTER_OSC:	return !args->spcc_mono_sensor && !args->nb_mode;
		case SPCC_FILTER_LPF:	return !args->spcc_mono_sensor && args->is_dslr;
		default:		return TRUE;
	}
}

/* NULL if there is none at this position.  For an OSC sensor: its channel @chan */
static spcc_object *spcc_entry_at(spcc_entry which, int position, int chan) {
	gpointer entry = position < 0 ? NULL : g_list_nth_data(spcc_entry_list(which), position);
	if (!entry)
		return NULL;
	return which == SPCC_OSC_SENSOR ? &((osc_sensor *)entry)->channel[chan] : (spcc_object *)entry;
}

static const gchar *spcc_name_of(spcc_entry which, const spcc_object *entry) {
	return which == SPCC_OSC_SENSOR ? entry->model : entry->name;
}

void spcc_entry_set_name(struct photometric_cc_data *args, spcc_entry which, const gchar *name, const gchar *model) {
	gchar *new_name = g_strdup(name), *new_model = g_strdup(model);
	g_free(args->entry_name[which]);
	g_free(args->entry_model[which]);
	args->entry_name[which] = new_name;
	args->entry_model[which] = new_model;
}

/* The name of the entry at the selected position, no name if there is none */
void spcc_name_entry(struct photometric_cc_data *args, spcc_entry which) {
	const spcc_object *entry = spcc_entry_at(which, *spcc_entry_position(args, which), 0);
	if (!entry) {
		spcc_entry_set_name(args, which, NULL, NULL);
		return;
	}
	const gchar *name = spcc_name_of(which, entry);
	int same = 0, i = 0;
	for (GList *l = spcc_entry_list(which); l; l = l->next)
		same += !g_strcmp0(spcc_name_of(which, spcc_entry_at(which, i++, 0)), name);
	spcc_entry_set_name(args, which, name, same > 1 ? entry->model : NULL);
}

/* The position of the entry with the recorded name, -1 if the database has none */
static int spcc_named_position(const struct photometric_cc_data *args, spcc_entry which) {
	const int n = g_list_length(spcc_entry_list(which));
	for (int i = 0; i < n; i++) {
		const spcc_object *entry = spcc_entry_at(which, i, 0);
		if (entry && !g_strcmp0(spcc_name_of(which, entry), args->entry_name[which]) &&
				(!args->entry_model[which] || !g_strcmp0(entry->model, args->entry_model[which])))
			return i;
	}
	return -1;
}

/* Before a calibration: the positions of what the args have a name for, and
 * the names of what was selected by its position.  FALSE, with a message for
 * each if @verbose, if something that this calibration uses is missing.
 * The lists do not change after they were read, so the positions stay valid. */
gboolean spcc_find_entries(struct photometric_cc_data *args, gboolean verbose) {
	gboolean complete = TRUE;
	load_spcc_metadata_if_needed();
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
		if (args->entry_name[e])
			*spcc_entry_position(args, e) = spcc_named_position(args, e);
		if (!spcc_entry_is_used(args, e))
			continue;
		if (!args->entry_name[e])
			spcc_name_entry(args, e);
		if (args->entry_name[e] && *spcc_entry_position(args, e) >= 0)
			continue;
		complete = FALSE;
		if (!verbose)
			continue;
		if (!args->entry_name[e])
			siril_log_error(_("SPCC: the %s is not known\n"), spcc_entry_label(e));
		else if (args->entry_model[e])
			siril_log_error(_("SPCC: the %s \"%s\" (%s) is not in the SPCC database\n"), spcc_entry_label(e), args->entry_name[e], args->entry_model[e]);
		else
			siril_log_error(_("SPCC: the %s \"%s\" is not in the SPCC database\n"), spcc_entry_label(e), args->entry_name[e]);
	}
	return complete;
}

/* The curve of an entry.  Its points are read into a copy, because the dialog
 * can read or free those of the entry at the same time */
static gboolean get_entry_spectrum(struct photometric_cc_data *args, spcc_entry which, int chan, xpsampled *spectrum) {
	const spcc_object *entry = spcc_entry_at(which, *spcc_entry_position(args, which), chan);
	if (!entry) {
		siril_log_error(_("SPCC: the %s is not known\n"), spcc_entry_label(which));
		return FALSE;
	}
	spcc_object copy = *entry;
	copy.x = copy.y = NULL;
	copy.n = 0;
	copy.arrays_loaded = FALSE;
	const gboolean valid = load_spcc_object_arrays(&copy) && copy.n >= 5;	/* the interpolation needs them */
	if (valid)
		init_xpsampled_from_library(spectrum, &copy);
	else
		siril_log_error(_("SPCC: the data of the %s \"%s\" cannot be read\n"), spcc_entry_label(which), spcc_name_of(which, entry));
	spcc_object_free_arrays(&copy);
	return valid;
}

static gboolean multiply_by_entry(struct photometric_cc_data *args, spcc_entry which, int chan, xpsampled *spectrum) {
	xpsampled other = { spectrum->x, { 0.0 } };
	if (!get_entry_spectrum(args, which, chan, &other))
		return FALSE;
	multiply_xpsampled(spectrum, spectrum, &other);
	return TRUE;
}

gboolean get_white_reference(struct photometric_cc_data *args, xpsampled *spectrum, const gchar **name) {
	if (!get_entry_spectrum(args, SPCC_WHITE_REF, 0, spectrum))
		return FALSE;
	*name = spcc_entry_at(SPCC_WHITE_REF, args->selected_white_ref, 0)->name;
	return TRUE;
}

/* FALSE, with a message, if an entry of the database is missing */
gboolean get_spectrum_from_args(struct photometric_cc_data *args, xpsampled* spectrum, int chan) {
	if (args->spcc_mono_sensor) {
		if (!get_entry_spectrum(args, SPCC_MONO_SENSOR, chan, spectrum) ||
				(!args->nb_mode && !multiply_by_entry(args, SPCC_FILTER_R + chan, chan, spectrum)))
			return FALSE;
	} else if (!get_entry_spectrum(args, SPCC_OSC_SENSOR, chan, spectrum) ||
			(!args->nb_mode && !multiply_by_entry(args, SPCC_FILTER_OSC, chan, spectrum)) ||
			(args->is_dslr && !multiply_by_entry(args, SPCC_FILTER_LPF, chan, spectrum)))
		return FALSE;
	// Atmospheric correction (if required)
	if (args->atmos_corr) {
		xpsampled spectrum4 = { spectrum->x, { 0.0 } };
		fill_xpsampled_from_atmos_model(&spectrum4, args);
		multiply_xpsampled(spectrum, spectrum, &spectrum4);
	}
	return TRUE;
}

// Set a source profile constructed from the computed primaries of the sensor /
// filter setup. A D50 white point is nominally assigned but this would only be
// used with INTENT_ABSOLUTE_COLORIMETRIC. Since white point correction is
// already carried out, that intent should generally not be used when converting
// from this profile.
int spcc_set_source_profile(struct photometric_cc_data *args) {
	if (!memcmp(&args->primaries.Red, &args->primaries.Green, sizeof(cmsCIExyY)) || !memcmp(&args->primaries.Red, &args->primaries.Blue, sizeof(cmsCIExyY)) || !memcmp(&args->primaries.Green, &args->primaries.Blue, sizeof(cmsCIExyY))) {
		siril_log_error(_("Cannot make a source profile as the chromaticity primaries are not unique. This will occur when carrying out SPCC on compositions such as HOO whre the same data is assigned to multiple channels.\n"));
		return 0; // We don't return an error here otherwise SPCC will fail on such compositions
	}
	cmsCIExyY d50_illuminant_specs = {0.345702915, 0.358538597, 1.0};
	cmsCIEXYZ d50_illuminant_specs_media_whitepoint = {0.964199999, 1.000000000, 0.824899998};
	cmsMLU *copyright = cmsMLUalloc(NULL, 1);
	cmsMLUsetASCII(copyright, "en", "US", "Copyright "SIRIL_GIT_LAST_COMMIT_YEAR", Team free-astro (https://siril.org), CC-BY-SA 3.0 Unported (https://creativecommons.org/licenses/by-sa/3.0/");
	cmsToneCurve *curve[3], *tonecurve;
	tonecurve = cmsBuildGamma(NULL, 1.00);
	curve[0] = curve[1] = curve[2] = tonecurve;
	cmsHPROFILE profile = cmsCreateRGBProfile(&d50_illuminant_specs, &args->primaries, curve);
	if (!profile)
		return 1;
	cmsWriteTag(profile, cmsSigCopyrightTag, copyright);
	cmsWriteTag (profile, cmsSigMediaWhitePointTag, &d50_illuminant_specs_media_whitepoint);
	cmsMLU *description = cmsMLUalloc(NULL, 1);
	const spcc_entry sensor_type = args->spcc_mono_sensor ? SPCC_MONO_SENSOR : SPCC_OSC_SENSOR;
	const spcc_entry filter_type = args->spcc_mono_sensor ? SPCC_FILTER_R : SPCC_FILTER_OSC;
	const spcc_object *sensor = spcc_entry_at(sensor_type, *spcc_entry_position(args, sensor_type), 0);
	const spcc_object *filter = spcc_entry_at(filter_type, *spcc_entry_position(args, filter_type), 0);
	gchar *description_text = g_strdup_printf("Siril linear SPCC source profile. Sensor: %s, filters: %s",
			sensor ? spcc_name_of(sensor_type, sensor) : "none", filter ? filter->model : "none");
	cmsMLUsetASCII(description, "en", "US", description_text);
	cmsWriteTag(profile, cmsSigProfileDescriptionTag, description);
	cmsMLUfree(description);
	cmsMLUfree(copyright);
	g_free(description_text);
	if (args->do_plot && profile && !com.headless)
		siril_plot_colorspace(profile, TRUE);
	/* Clear any existing profile first so siril_colorspace_transform
	 * takes the assign-only path. */
	if (fit_is_current_image(args->fit)) current_image_clear_icc_profile();
	siril_colorspace_transform(args->fit, profile);
	return 0;
}
