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

#include <gsl/gsl_interp.h>
#include <gsl/gsl_statistics.h>

#include "algos/astrometry_solver.h"
#include "algos/colors.h"
#include "algos/fitting.h"
#include "algos/photometric_cc.h"
#include "algos/photometry.h"
#include "algos/PSF.h"
#include "algos/siril_wcs.h"
#include "algos/sorting.h"
#include "algos/spcc.h"
#include "algos/star_finder.h"
#include "algos/statistics.h"
#include "algos/statistics_float.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/nde/nde_cat.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "core/siril_update.h"
#include "filters/synthstar.h"
#include "io/healpix/healpix_cat.h"

/* The entries of the database are recorded by their names */
static const char *spcc_entry_key[SPCC_NB_ENTRIES] = {
	[SPCC_MONO_SENSOR] = "sp_m",
	[SPCC_FILTER_R] = "sp_fr",
	[SPCC_FILTER_G] = "sp_fg",
	[SPCC_FILTER_B] = "sp_fb",
	[SPCC_OSC_SENSOR] = "sp_osc",
	[SPCC_FILTER_OSC] = "sp_fosc",
	[SPCC_FILTER_LPF] = "sp_lpf",
	[SPCC_WHITE_REF] = "sp_wref",
};

/* NDE serializers.
 * v1 (phase 4.5 Convention 3): the record carried only the COMPUTED kw/bg
 * and replay applied them verbatim.
 * v2 (joint-calibration lineage, nde_joint.h): the record carries the full
 * ANALYSIS INPUTS and the pipeline re-runs at replay against the replayed
 * upstream pixels — the star data it needs travels inside the FLIS file as the
 * record's embedded catalogue (nde_cat.h), so no network is involved.  The
 * computed kw/bg stay recorded as diagnostics and as the fallback the hook
 * applies (with a warning) when the recompute cannot run.  v1 records keep
 * their exact contract: no auto_replay key → have_effective stays TRUE. */
static gchar *photometric_cc_serialize(gconstpointer user) {
	const struct photometric_cc_data *d = user;
	GString *kv = nde_kv_start();
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "catalog", d->catalog);
	nde_kv_add_bool(kv, "spcc", d->spcc);
	nde_kv_add_double(kv, "t0", d->t0);
	nde_kv_add_double(kv, "t1", d->t1);
	/* v2: the analysis inputs — the intent. */
	nde_kv_add_bool(kv, "auto_replay", TRUE);
	nde_kv_add_bool(kv, "bg_auto", d->bg_auto);
	if (!d->bg_auto) {
		nde_kv_add_int(kv, "bax", d->bg_area.x);
		nde_kv_add_int(kv, "bay", d->bg_area.y);
		nde_kv_add_int(kv, "baw", d->bg_area.w);
		nde_kv_add_int(kv, "bah", d->bg_area.h);
	}
	nde_kv_add_int(kv, "mag_mode", d->mag_mode);
	nde_kv_add_double(kv, "mag_arg", d->magnitude_arg);
	nde_kv_add_bool(kv, "atmos", d->atmos_corr);
	if (d->atmos_corr) {
		nde_kv_add_double(kv, "atm_h", d->atmos_obs_height);
		nde_kv_add_double(kv, "atm_p", d->atmos_pressure);
		nde_kv_add_bool(kv, "atm_slp", d->atmos_pressure_is_slp);
	}
	if (d->spcc) {
		nde_kv_add_bool(kv, "sp_mono", d->spcc_mono_sensor);
		nde_kv_add_bool(kv, "sp_dslr", d->is_dslr);
		for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
			if (!spcc_entry_is_used(d, e) || !d->entry_name[e])
				continue;
			nde_kv_add_str(kv, spcc_entry_key[e], d->entry_name[e]);
			if (d->entry_model[e]) {
				gchar *key = g_strconcat(spcc_entry_key[e], "_model", NULL);
				nde_kv_add_str(kv, key, d->entry_model[e]);
				g_free(key);
			}
		}
		nde_kv_add_bool(kv, "sp_nb", d->nb_mode);
		if (d->nb_mode) {
			for (int c = 0; c < 3; c++) {
				gchar key[8];
				g_snprintf(key, sizeof(key), "nb_c%d", c);
				nde_kv_add_double(kv, key, d->nb_center[c]);
				g_snprintf(key, sizeof(key), "nb_b%d", c);
				nde_kv_add_double(kv, key, d->nb_bandwidth[c]);
			}
		}
	}
	/* The step ran with the present preferences, or it was read from a history */
	synthstar_conf_to_kv(kv, d->have_settings ? &d->star_conf : &com.pref.starfinder_conf);
	nde_kv_add_double(kv, "ph_ap", d->have_settings ? d->aperture_factor : com.pref.phot_set.auto_aperture_factor);
	nde_kv_add_double(kv, "ph_min", d->have_settings ? d->minval : com.pref.phot_set.minval);
	nde_kv_add_double(kv, "ph_max", d->have_settings ? d->maxval : com.pref.phot_set.maxval);
	nde_kv_add_int(kv, "cmf", d->have_settings ? d->cmf : (int)com.pref.icc.cmf);
	/* effective (computed) values — diagnostics + offline fallback */
	if (d->have_effective || d->have_fallback) {
		nde_kv_add_float(kv, "kw0", d->eff_kw[0]);
		nde_kv_add_float(kv, "kw1", d->eff_kw[1]);
		nde_kv_add_float(kv, "kw2", d->eff_kw[2]);
		nde_kv_add_float(kv, "bg0", d->eff_bg[0]);
		nde_kv_add_float(kv, "bg1", d->eff_bg[1]);
		nde_kv_add_float(kv, "bg2", d->eff_bg[2]);
	}
	return nde_kv_end(kv);
}

static gpointer photometric_cc_deserialize(const gchar *blob, int version) {
	if (version > op_desc_photometric_cc.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gboolean auto_replay = FALSE;
	nde_kv_get_bool(kv, "auto_replay", &auto_replay);
	float kw[3], bg[3];
	gboolean have_eff =
	    nde_kv_get_float(kv, "kw0", &kw[0]) &&
	    nde_kv_get_float(kv, "kw1", &kw[1]) &&
	    nde_kv_get_float(kv, "kw2", &kw[2]) &&
	    nde_kv_get_float(kv, "bg0", &bg[0]) &&
	    nde_kv_get_float(kv, "bg1", &bg[1]) &&
	    nde_kv_get_float(kv, "bg2", &bg[2]);
	/* A v1 record without kw/bg predates Convention 3 and has nothing to
	 * replay; a v2 record replays from its analysis inputs regardless. */
	NDE_KV_REQUIRE(kv, auto_replay || have_eff);
	struct photometric_cc_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free_photometric_cc_data;
		gint64 iv = 0;
		double dv = 0;
		nde_kv_get_int(kv, "catalog", &iv);
		d->catalog = (siril_cat_index)iv;
		nde_kv_get_bool(kv, "spcc", &d->spcc);
		if (nde_kv_get_double(kv, "t0", &dv)) d->t0 = (float)dv;
		if (nde_kv_get_double(kv, "t1", &dv)) d->t1 = (float)dv;
		if (have_eff) {
			for (int c = 0; c < 3; c++) {
				d->eff_kw[c] = kw[c];
				d->eff_bg[c] = bg[c];
			}
		}
		d->have_effective = !auto_replay;
		d->have_fallback  = auto_replay && have_eff;
		if (auto_replay) {
			d->bg_auto = TRUE;
			nde_kv_get_bool(kv, "bg_auto", &d->bg_auto);
			if (nde_kv_get_int(kv, "bax", &iv)) d->bg_area.x = (int)iv;
			if (nde_kv_get_int(kv, "bay", &iv)) d->bg_area.y = (int)iv;
			if (nde_kv_get_int(kv, "baw", &iv)) d->bg_area.w = (int)iv;
			if (nde_kv_get_int(kv, "bah", &iv)) d->bg_area.h = (int)iv;
			if (nde_kv_get_int(kv, "mag_mode", &iv)) d->mag_mode = (limit_mag_mode)iv;
			nde_kv_get_double(kv, "mag_arg", &d->magnitude_arg);
			nde_kv_get_bool(kv, "atmos", &d->atmos_corr);
			nde_kv_get_double(kv, "atm_h", &d->atmos_obs_height);
			nde_kv_get_double(kv, "atm_p", &d->atmos_pressure);
			nde_kv_get_bool(kv, "atm_slp", &d->atmos_pressure_is_slp);
			nde_kv_get_bool(kv, "sp_mono", &d->spcc_mono_sensor);
			nde_kv_get_bool(kv, "sp_dslr", &d->is_dslr);
			for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
				gchar *key = g_strconcat(spcc_entry_key[e], "_model", NULL);
				const gchar *name = g_hash_table_lookup(kv, spcc_entry_key[e]);
				*spcc_entry_position(d, e) = -1;	/* spcc_find_entries() */
				if (name && *name)
					spcc_entry_set_name(d, e, name, g_hash_table_lookup(kv, key));
				g_free(key);
			}
			/* absent in older histories */
			d->have_settings = synthstar_conf_from_kv(kv, &d->star_conf) &&
			                   nde_kv_get_double(kv, "ph_ap", &d->aperture_factor) &&
			                   nde_kv_get_double(kv, "ph_min", &d->minval) &&
			                   nde_kv_get_double(kv, "ph_max", &d->maxval) &&
			                   nde_kv_get_int(kv, "cmf", &iv);
			if (d->have_settings) d->cmf = (int)iv;
			nde_kv_get_bool(kv, "sp_nb", &d->nb_mode);
			for (int c = 0; c < 3; c++) {
				gchar key[8];
				g_snprintf(key, sizeof(key), "nb_c%d", c);
				nde_kv_get_double(kv, key, &d->nb_center[c]);
				g_snprintf(key, sizeof(key), "nb_b%d", c);
				nde_kv_get_double(kv, key, &d->nb_bandwidth[c]);
			}
		}
	}
	g_hash_table_unref(kv);
	return d;
}

/* Op descriptor — PCC and SPCC are the same logical op; sites keep the
 * spectro?"SPCC":"PCC" ternary as a per-site description override. */
const op_descriptor op_desc_photometric_cc = {
	.id = "color.photometric_cc", .version = 2,
	.image_hook = photometric_cc_image_hook,
	.log_hook = photometric_cc_log_hook,
	.description = N_("PCC"),
	.mem_ratio = 0.0f,
	.flags = OP_REQ_RGB,
	.serialize = photometric_cc_serialize, .deserialize = photometric_cc_deserialize,
};

static const cmsCIEXYZ D65 = {0.95045471, 1.0, 1.08905029};
static const cmsCIEXYZ D50 = {0.964199999, 1.000000000, 0.824899998};

// Returns a valid xyY for 1667K <= t <= 25000K, otherwise xyY = { 0.0 }
// Uses Kim et al's cubic spline Planckian locus (https://en.wikipedia.org/wiki/Planckian_locus)
static void temp_to_xyY(cmsCIExyY *xyY, cmsFloat64Number t) {
	// Calculate x
	if (t < 1667.0)
		xyY->x = 0.0;
	else if (t < 4000.0)
		xyY->x = (-0.2661239e9 / (t * t * t)) - (0.2343589e6 / (t * t)) +( 0.8776956e3 / t) + 0.179910;
	else if (t < 25000.0)
		xyY->x = (-3.0258469e9 / (t * t * t)) + (2.1070379e6 / (t * t)) + (0.2226347e3 / t) + 0.240390;
	else
		xyY->x = 0.0;

	cmsFloat64Number x = xyY->x;
	// Calculate y
	if (t < 1667)
		xyY->y = 0.0;
	else if (t < 2222.0)
		xyY->y = (-1.1063814 * x * x * x) - (1.34811020 * x * x) + (2.18555832 * x) - 0.20219683;
	else if (t < 4000.0)
		xyY->y = (-0.9549476 * x * x * x) - (1.37418593 * x * x) + (2.09137015 * x) - 0.16748867;
	else if (t < 25000.0)
		xyY->y = (3.0817580 * x * x * x) - (5.87338670 * x * x) + (3.75112997 * x) - 0.37001483;
	else
		xyY->y = 0.0;

	if (!(xyY->x == 0.0 && xyY->y == 0.0))
		xyY->Y = 1.0;
	else
		xyY->Y = 0.0;
}

// Mitchell Charity's table of temperature to CIE (x,y) extends down to 1000K
// We don't use the whole table but only for temperatures < 1600K where the Kim
// splines don't work

// Returns a valid xyY for 1000K and up, otherwise xyY = { 0.0 }
// Uses Mitchell Charity's tabulation of black body xy values from
// http://www.vendian.org/mncharity/dir3/blackbody/UnstableURLs/bbr_color.html
// Cubic spline interpolation is used between each value; we only use this below
// 1650K approaching the region where the Kim splines don't work.
static const double tK[] = { 1000.0,1100.0,1200.0,1300.0,1400.0,1500.0,1600.0,1700.0 };
static const double x_1931_2deg_jv[] = { 0.6499,0.6361,0.6226,0.6095,0.5966,0.5841,0.572,0.5601 };
static const double y_1931_2deg_jv[] = { 0.3474,0.3594,0.3703,0.3801,0.3887,0.3962,0.4025,0.4076 };
#define NUM_POINTS_CHARITY 8

static void charity_temp_to_xyY(cmsCIExyY *xyY, cmsFloat64Number t) {
	if (t < 1000.0) {
		memset(xyY, 0.0, sizeof(cmsCIExyY));
		return;
	} else if (t > 1650.0) {
		siril_log_debug("Error, excessive temperature value %f passed to charity_temp_to_xyY\n", t);
		t = 1650.0;
	}
	gsl_interp *interp = gsl_interp_alloc(gsl_interp_cspline, NUM_POINTS_CHARITY);
	gsl_interp_init(interp, tK, x_1931_2deg_jv, NUM_POINTS_CHARITY);
	gsl_interp_accel *acc = gsl_interp_accel_alloc();
	xyY->x = gsl_interp_eval(interp, tK, x_1931_2deg_jv, t, acc);
	gsl_interp_init(interp, tK, y_1931_2deg_jv, NUM_POINTS_CHARITY);
	gsl_interp_accel_reset(acc);
	xyY->y = gsl_interp_eval(interp, tK, y_1931_2deg_jv, t, acc);
	gsl_interp_free(interp);
	gsl_interp_accel_free(acc);
	xyY->Y = 1.0;
}

// Makes use of lcms2 to get the RGB values correct
// transform is calculated in get_white_balance_coeff below
// It provides the transform from XYZ to the required image colorspace
static void TempK2rgb(float *r, float *g, float *b, float TempK, cmsHTRANSFORM transform) { // RGB <0,1> <- BV <-0.4,+2.0> [-]
	cmsCIExyY WhitePoint;
	cmsCIEXYZ XYZ, XYZ_adapted;
	float xyz[3], rgb[3] = { 0.f };
	if (TempK > 1650.f)
		temp_to_xyY(&WhitePoint, TempK);
	else
		charity_temp_to_xyY(&WhitePoint, TempK);
	cmsxyY2XYZ(&XYZ, &WhitePoint);
	// Adapt the source (D65 Planckian locus) to the destination (lcms2 xyz profile with D50 whitepoint)
	cmsAdaptToIlluminant(&XYZ_adapted, &D65, &D50, &XYZ);
	xyz[0] = (float) XYZ_adapted.X;
	xyz[1] = (float) XYZ_adapted.Y;
	xyz[2] = (float) XYZ_adapted.Z;
	cmsDoTransform(transform, &xyz, &rgb, 1);
	cmsFloat64Number maxval = max(max(rgb[0], rgb[1]), rgb[2]);
	*r = rgb[0] / maxval;
	*g = rgb[1] / maxval;
	*b = rgb[2] / maxval;
}

int make_selection_around_a_star(cat_item *star, rectangle *area, fits *fit, struct phot_config *pset) {
	/* make a selection around the star, coordinates are in display reference frame */
	double fx = star->x, fy = star->y;
	double dx, dy;
	siril_to_display(fx, fy, &dx, &dy, fit->ry);

	struct phot_config *phot_set = pset != NULL ? pset : &com.pref.phot_set;
	double outer = phot_set->outer;
	area->x = round_to_int(dx - outer);
	area->y = round_to_int(dy - outer);
	area->w = area->h = (int)ceil(outer * 2.0);

	/* Don't want stars too close to the edge */
	if (area->x <= 0 || area->x + area->w >= fit->rx - 1)
		return 1;
	if (area->y <= 0 || area->y + area->h >= fit->ry - 1)
		return 1;

	return 0;
}

// the heading shown once above both fits; the figures it used to carry are in
// the summary tiles, and reach the exports through the plots' notes
static gchar *generate_caption(void) {
	return g_strdup(_("White Balance summary"));
}

// the name of one fit, shown above its own plot
static gchar *generate_title(const gchar *type) {
	return g_strdup_printf(_("%s SPCC Linear Fit"), type);
}

// the details of one fit, shown below its name
static gchar *generate_subtitle(double arg, double br, double sig, int nb_stars, int nb_excl) {
	return g_strdup_printf(_("y = %f + %f·x   &#x03C3; = %f\n"
			"Number of stars: %d (removed %d outliers)"),
			arg, br, sig, nb_stars, nb_excl);
}

// coefficient of determination of the fit over the points it kept
static double compute_r2(const double *x, const double *y, int n, double a, double b) {
	if (n < 2)
		return 0.;
	double mean = gsl_stats_mean(y, 1, n);
	double ssres = 0., sstot = 0.;
	for (int i = 0; i < n; i++) {
		double residual = y[i] - (a + b * x[i]);
		ssres += residual * residual;
		sstot += (y[i] - mean) * (y[i] - mean);
	}
	return (sstot > 0.) ? 1. - ssres / sstot : 0.;
}

// the key figures shown in the strip below a fit plot
static void add_fit_metrics(siril_plot_data *spl_data, const double *x, const double *y, int n,
		double a, double b, double sig) {
	gchar *value = g_strdup_printf("%.3f", gsl_stats_mean(x, 1, n));
	siril_plot_add_metric(spl_data, _("X mean"), value);
	g_free(value);
	value = g_strdup_printf("%.3f", gsl_stats_mean(y, 1, n));
	siril_plot_add_metric(spl_data, _("Y mean"), value);
	g_free(value);
	value = g_strdup_printf("%.3f", compute_r2(x, y, n, a, b));
	siril_plot_add_metric(spl_data, "R²", value);
	g_free(value);
	value = g_strdup_printf("%.4f", b);
	siril_plot_add_metric(spl_data, _("Slope"), value);
	g_free(value);
	value = g_strdup_printf("%.4f", a);
	siril_plot_add_metric(spl_data, _("Intercept"), value);
	g_free(value);
	value = g_strdup_printf("%.4f", sig);
	siril_plot_add_metric(spl_data, "σ", value);
	g_free(value);
}

// the fit line, sampled finely enough to stay a curve once the y axis is in log
#define FIT_LINE_SAMPLES 128
static void add_fit_line(siril_plot_data *spl_data, const double *x, int n, double a, double b) {
	double xmin, xmax, fx[FIT_LINE_SAMPLES], fy[FIT_LINE_SAMPLES];
	gsl_stats_minmax(&xmin, &xmax, x, 1, n);
	for (int i = 0; i < FIT_LINE_SAMPLES; i++) {
		fx[i] = xmin + (xmax - xmin) * i / (FIT_LINE_SAMPLES - 1);
		fy[i] = a + b * fx[i];
	}
	siril_plot_add_xydata(spl_data, _("Best fit"), FIT_LINE_SAMPLES, fx, fy, NULL, NULL);
}

// the tiles summarizing the whole run, above both plots
static void add_summary_tiles(siril_plot_group *grp, int nb_stars, int ngood, int ngoodrg, int ngoodbg,
		const gchar *white_ref, float *kw) {
	gchar *value = g_strdup_printf("%d", nb_stars);
	gchar *subvalue = g_strdup_printf(_("%d (%d excluded)"), ngood, nb_stars - ngood);
	siril_plot_group_add_tile(grp, "starred-symbolic", _("Stars measured"), value,
			_("Photometrically valid"), subvalue);
	g_free(value);
	g_free(subvalue);

	value = g_strdup_printf("%d", ngoodrg);
	subvalue = g_strdup_printf("%d", ngoodbg);
	siril_plot_group_add_tile(grp, "emblem-ok-symbolic", _("Inliers, R/G fit"), value,
			_("Inliers, B/G fit"), subvalue);
	g_free(value);
	g_free(subvalue);

	siril_plot_group_add_tile(grp, "utilities-system-monitor-symbolic", _("Fit type"),
			_("Linear (y = a + b·x)"), _("Method"), _("Repeated median (robust)"));

	value = g_strdup_printf("R %.3f   G %.3f   B %.3f", kw[RLAYER], kw[GLAYER], kw[BLAYER]);
	siril_plot_group_add_tile(grp, "preferences-color-symbolic", _("White balance factors"), value,
			_("White reference"), white_ref);
	g_free(value);

	GDateTime *now = g_date_time_new_now_local();
	value = g_date_time_format(now, "%Y-%m-%d %H:%M");
	siril_plot_group_add_tile(grp, "document-open-recent-symbolic", _("Generated"), value,
			_("Version"), PACKAGE_VERSION);
	g_free(value);
	g_date_time_unref(now);
}

int filterArrays(double *x, double *y, int n) {
	int newSize = 0;

	for (int i = 0; i < n; i++) {
		if (x[i] != DBL_MAX && y[i] != DBL_MAX) {
			x[newSize] = x[i];
			y[newSize] = y[i];
			newSize++;
		}
	}
	return newSize;
}

int filtermaskArrays(double *x, double *y, gboolean *mask, int n) {
	int newSize = 0;

	for (int i = 0; i < n; i++) {
		if (mask[i]) {
			x[newSize] = x[i];
			y[newSize] = y[i];
			newSize++;
		}
	}
	return newSize;
}

// Typical wavelength ranges for broadband filters (in nm)
#define RED_MIN 580.0
#define RED_MAX 700.0
#define BLUE_MIN 400.0
#define BLUE_MAX 525.0  // Extended a bit from a more typical 500.0 to include OIII/Hbeta region

// Tolerance for considering two wavelengths "the same"
#define WAVELENGTH_TOLERANCE 1.0  // nm

typedef enum {
	FILTER_RED,
	FILTER_BLUE,
	FILTER_GREEN,  // Between blue and red
	FILTER_OTHER   // Outside typical visible range
} FilterType;

FilterType classify_wavelength(double wavelength) {
	if (wavelength >= RED_MIN && wavelength <= RED_MAX) {
		return FILTER_RED;
	} else if (wavelength >= BLUE_MIN && wavelength <= BLUE_MAX) {
		return FILTER_BLUE;
	} else if (wavelength > BLUE_MAX && wavelength < RED_MIN) {
		return FILTER_GREEN;
	} else {
		return FILTER_OTHER;
	}
}

gboolean wavelengths_match(double w1, double w2) {
	return fabs(w1 - w2) <= WAVELENGTH_TOLERANCE;
}

gboolean should_plot(int layer, struct photometric_cc_data *args) {
	FilterType target_filter_type;

	// Determine which filter type we're checking for based on layer
	if (layer == RLAYER) {
		target_filter_type = FILTER_RED;
	} else if (layer == BLAYER) {
		target_filter_type = FILTER_BLUE;
	} else {
		// Invalid layer, return TRUE (allow plotting)
		return TRUE;
	}

	// Count how many filters match the target type and check for duplicates
	int matching_filters = 0;
	double matching_wavelengths[3];

	// First pass: identify all filters that match the target type
	for (int i = 0; i < 3; i++) {
		FilterType current_type = classify_wavelength(args->nb_center[i]);
		if (current_type == target_filter_type) {
			matching_wavelengths[matching_filters] = args->nb_center[i];
			matching_filters++;
		}
	}

	// If we have less than 2 matching filters, no duplicates possible
	if (matching_filters < 2) {
		return TRUE;
	}

	// Second pass: check for duplicates among the matching filters
	for (int i = 0; i < matching_filters; i++) {
		for (int j = i + 1; j < matching_filters; j++) {
			if (wavelengths_match(matching_wavelengths[i], matching_wavelengths[j])) {
				// Found duplicate filters in the target layer
				return FALSE;
			}
		}
	}

	// No duplicates found
	return TRUE;
}

static int get_spcc_white_balance_coeffs(struct photometric_cc_data *args, float* kw) {
	int nb_stars = args->nb_stars;
	fits *fit = args->fit;
	cat_item *stars = args->ref_stars->cat_items;
	int with_spectrum = 0;
	for (int k = 0; k < nb_stars; k++)
		with_spectrum += stars[k].xp_sampled != NULL;
	if (!with_spectrum) {
		siril_log_error(_("Error: the stars of this catalogue have no spectra, SPCC cannot use it\n"));
		return 1;
	}
	xpsampled response[3] = { init_xpsampled(), init_xpsampled(), init_xpsampled() };
	xpsampled white_spectrum = init_xpsampled();
	const gchar *white_name = NULL;
	for (int chan = 0; chan < 3; chan++) {
		if (!get_spectrum_from_args(args, &response[chan], chan))
			return 1;
	}
	if (!get_white_reference(args, &white_spectrum, &white_name))
		return 1;
	double *irg = malloc(sizeof(double) * nb_stars);
	double *ibg = malloc(sizeof(double) * nb_stars);
	double *crg = malloc(sizeof(double) * nb_stars);
	double *cbg = malloc(sizeof(double) * nb_stars);
	double wrg = 0.f, wbg = 0.f;
	gboolean plotrg = args->nb_mode ? should_plot(RLAYER, args) : TRUE;
	gboolean plotbg = args->nb_mode ? should_plot(BLAYER, args) : TRUE;
	gboolean *maskrg = NULL, *maskbg = NULL;

	for (int k = 0 ; k < nb_stars; k++) {
		irg[k] = DBL_MAX;
		ibg[k] = DBL_MAX;
		crg[k] = DBL_MAX;
		cbg[k] = DBL_MAX;
	}
	gchar *str = ngettext("Applying aperture photometry to %d star.\n", "Applying aperture photometry to %d stars.\n", nb_stars);
	str = g_strdup_printf(str, nb_stars);
	siril_log_message(str);
	g_free(str);

	struct phot_config *ps = phot_set_adjusted_for_image(fit);
	siril_log_debug("aperture: %2.1f%s\tinner: %2.1f\touter: %2.1f\n", ps->aperture, ps->force_radius?"":" (auto)", ps->inner, ps->outer);
	gint ngood = 0, progress = 0;
	gint errors[PSF_ERR_MAX_VALUE] = { 0 };
	double minwl[3], maxwl[3];
	for (int chan = 0 ; chan < 3 ; chan++) {
		/* The idea here is that in narrowband mode we integrate the interpolated response (with no filtering
		 * included) over a very precise wavelength range, so as to get an accurate value. In broadband mode
		 * we include the effect of the filter in the response and we integrate over the full xp_sampled
		 * wavelength range. This principle is used in the flux and WB calcs too. */
		minwl[chan] = args->nb_mode ? args->nb_center[chan] - (args->nb_bandwidth[chan]/2) : XPSAMPLED_MIN_WL;
		maxwl[chan] = args->nb_mode ? args->nb_center[chan] + (args->nb_bandwidth[chan]/2) : XPSAMPLED_MAX_WL;
	}

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(guided) shared(progress, ngood)
#endif
	for (int i = 0; i < nb_stars; i++) {
		if (!processing_should_continue())
			continue;
		rectangle area = { 0 };
		double flux[3] = { 0.0, 0.0, 0.0 };

		// Update the progress bar
		if (!(g_atomic_int_get(&progress) % 16))	// every 16 iterations
			gui_iface.set_progress((double) progress / (double) nb_stars, NULL);
		g_atomic_int_inc(&progress);

		// Make a selection 'area' around the ith star in the list of cat_items passed to the function
		if (make_selection_around_a_star(&stars[i], &area, fit, NULL)) {
			siril_log_debug("star %d is outside image or too close to border\n", i);
			g_atomic_int_inc(errors+PSF_ERR_OUT_OF_WINDOW);
			continue;
		}

		if (!stars[i].xp_sampled) {
			siril_log_debug("star %d has no spectrum\n", i);
			g_atomic_int_inc(errors + PSF_ERR_FLUX_RATIO);
			continue;
		}

		// Do photometry on each channel of the ith star; we compute the flux
		gboolean no_phot = FALSE;
		psf_error error = PSF_NO_ERR;
		for (int chan = 0; chan < 3 && !no_phot; chan ++) {
			// Photometry
			psf_star *photometry = psf_get_minimisation(fit, chan, &area, TRUE, FALSE, ps, FALSE, com.pref.starfinder_conf.profile, &error);
			if (!photometry || !photometry->phot_is_valid || error != PSF_NO_ERR) {
				no_phot = TRUE;
			} else {
				// Flux calculation
				flux[chan] = pow(10., -0.4 * photometry->mag);
			}
			if (photometry)
				free_psf(photometry);
		}
		if (no_phot) {
			g_atomic_int_inc(errors+error);
			siril_log_debug("photometry failed for star %d, error %d\n", i, error);
			continue;
		}

		// Compute the image red/green rations from the ratios of r/b flux and b/g flux
		irg[i] = flux[RLAYER]/flux[GLAYER];
		ibg[i] = flux[BLAYER]/flux[GLAYER];

		// Get the Gaia DR3 xp_sampled spectrum from the downloaded datalink product
		double ref_flux[3];
		xpsampled star_spectrum = init_xpsampled();
//		switch (args->catalog) {
//			case CAT_GAIADR3_DIRECT:;
//			// Get the xp_sampled data from the datalink path
//				get_xpsampled(&star_spectrum, args->datalink_path, stars[i].index);
//				break;
//			case CAT_LOCAL_GAIA_XPSAMP:
//			default:;
//				memcpy(&star_spectrum.y, stars[i].flux, XPSAMPLED_LEN * sizeof(double));
		//				break;
//		}
		memcpy(&star_spectrum.y, stars[i].xp_sampled, XPSAMPLED_LEN * sizeof(double));

		// Convert flux to relative photon count normalized at 550nm
		flux_to_relcount(&star_spectrum);

		// Compute the expected response (product of catalogue flux and instrument response)
		xpsampled flux_expected = init_xpsampled();
		for (int chan = 0 ; chan < 3 ; chan++) {
			multiply_xpsampled(&flux_expected, &response[chan], &star_spectrum);
			ref_flux[chan] = integrate_xpsampled(&flux_expected, minwl[chan], maxwl[chan]);
		}

		// Compute the catalogue r/g and b/g ratios
		crg[i] = ref_flux[RLAYER]/ref_flux[GLAYER];
		cbg[i] = ref_flux[BLAYER]/ref_flux[GLAYER];

		// Remove any results with NaNs
		if (xisnanf(irg[i]) || xisnanf(ibg[i]) || xisnanf(crg[i]) || xisnanf(cbg[i])) {
			siril_log_debug("flux ratio NAN for star %d\n", i);
			irg[i] = DBL_MAX;
			ibg[i] = DBL_MAX;
			crg[i] = DBL_MAX;
			cbg[i] = DBL_MAX;
			g_atomic_int_inc(errors + PSF_ERR_FLUX_RATIO);
			continue;
		}
		g_atomic_int_inc(errors + PSF_NO_ERR);
		g_atomic_int_inc(&ngood);
	}
	free(ps);
	// Calculate white reference ratios
	double white_flux[3];
	xpsampled white_expected[3] = { init_xpsampled(), init_xpsampled(), init_xpsampled() };
	for (int chan = 0 ; chan < 3 ; chan++) {
		multiply_xpsampled(&white_expected[chan], &response[chan], &white_spectrum);
		white_flux[chan] = integrate_xpsampled(&white_expected[chan], minwl[chan], maxwl[chan]);
	}
	wrg = white_flux[RLAYER]/white_flux[GLAYER];
	wbg = white_flux[BLAYER]/white_flux[GLAYER];

	// Calculate effective primaries for later ** TODO: this doesn't work. To be revisited in a follow-on MR
	float white_flux_sum = white_flux[RLAYER] + white_flux[GLAYER] + white_flux[BLAYER];
	for (int chan = 0 ; chan < 3 ; chan++) {
		multiply_xpsampled_scalar(&white_expected[chan], 1.f / white_flux_sum);
	}
	args->primaries.Red = xpsampled_to_xyY(&response[RLAYER], com.pref.icc.cmf, minwl[RLAYER], maxwl[RLAYER]);
	args->primaries.Green = xpsampled_to_xyY(&response[GLAYER], com.pref.icc.cmf, minwl[GLAYER], maxwl[GLAYER]);
	args->primaries.Blue = xpsampled_to_xyY(&response[BLAYER], com.pref.icc.cmf, minwl[BLAYER], maxwl[BLAYER]);

	// Robust estimation of linear best fit
	double arg, brg, abg, bbg, deviation[2] = { 0.0 };
	// Remove any stars that failed photometry
	int n_rg = filterArrays(crg, irg, nb_stars);
	int n_bg = filterArrays(cbg, ibg, nb_stars);
	if (n_rg != n_bg) {
		free(irg);
		free(ibg);
		free(crg);
		free(cbg);
		siril_log_message(_("Array mismatch after discarding photometrically invalid stars\n"));
		return 1;
	}
	ngood = n_rg;
	int excl = nb_stars - ngood;
	str = ngettext("%d star excluded from the calculation\n", "%d stars excluded from the calculation\n", excl);
	str = g_strdup_printf(str, excl);
	siril_log_message(str);
	g_free(str);
	if (excl > 0)
		print_psf_error_summary(errors);
	if (ngood < 3) {
		free(irg);
		free(ibg);
		free(crg);
		free(cbg);
		siril_log_error(_("Error: insufficient photometrically valid stars\n"));
		return 1;
	}
	maskrg = calloc(ngood, sizeof(gboolean));
	if (repeated_median_fit(crg, irg, ngood, &arg, &brg, &deviation[0], maskrg)) {
		free(irg);
		free(ibg);
		free(crg);
		free(cbg);
		free(maskrg);
		siril_log_error(_("Error: unable to compute a fit to the data. "
				"Check your sensor and filter selections are correct.\n"));
		return 1;
	}
	maskbg = calloc(ngood, sizeof(gboolean));
	if (repeated_median_fit(cbg, ibg, ngood, &abg, &bbg, &deviation[1], maskbg)) {
		free(irg);
		free(ibg);
		free(crg);
		free(cbg);
		free(maskrg);
		free(maskbg);
		siril_log_error(_("Error: unable to compute a fit to the data. "
				"Check your sensor and filter selections are correct.\n"));
		return 1;
	}
	siril_log_info(_("SPCC Linear Fits\n"));
	siril_log_message(_("Image R/G = %f + %f * Catalog R/G (sigma: %f)\n"), arg, brg, deviation[0]);
	siril_log_message(_("Image B/G = %f + %f * Catalog B/G (sigma: %f)\n"), abg, bbg, deviation[1]);
	double kr = 1.f / (arg + brg * wrg);
	double kg = 1.f;
	double kb = 1.f / (abg + bbg * wbg);
	double maxk = max(max(kr, kg), kb);
	kw[RLAYER] = kr / maxk;
	kw[GLAYER] = kg / maxk;
	kw[BLAYER] = kb / maxk;

	if (args->do_plot) {
		gchar *caption = generate_caption();
		int ngoodrg = 0, ngoodbg = 0;
		siril_plot_group *spl_group = siril_plot_group_new();
		siril_plot_group_set_title(spl_group, _("SPCC Linear Fits"));
		if (plotrg) {
			ngoodrg = filtermaskArrays(crg, irg, maskrg, ngood);

			siril_plot_data *spl_datarg = init_siril_plot_data();
			if (spl_datarg) {
				siril_plot_set_xlabel(spl_datarg, _("Catalog R/G (flux)"));
				siril_plot_set_savename(spl_datarg, "SPCC_RG_fit");
				gchar *title1 = generate_title("R/G");
				siril_plot_set_title(spl_datarg, title1);
				g_free(title1);
				gchar *subtitle1 = generate_subtitle(arg, brg, deviation[0], ngoodrg, ngood - ngoodrg);
				siril_plot_set_subtitle(spl_datarg, subtitle1);
				g_free(subtitle1);
				siril_plot_set_caption(spl_datarg, caption);
				add_fit_metrics(spl_datarg, crg, irg, ngoodrg, arg, brg, deviation[0]);
				siril_plot_set_ylabel(spl_datarg, _("Image R/G (flux)"));
				siril_plot_add_xydata(spl_datarg, _("R/G"), ngoodrg, crg, irg, NULL, NULL);
				add_fit_line(spl_datarg, crg, ngoodrg, arg, brg);
				siril_plot_set_nth_plot_type(spl_datarg, 1, KPLOT_POINTS);
				siril_plot_set_nth_plot_type(spl_datarg, 2, KPLOT_LINES);
				siril_plot_set_yfmt(spl_datarg, "%.1lf");
				spl_datarg->cfgdata.point.radius = 1;
				spl_datarg->cfgdata.point.sz = 2;
				spl_datarg->cfgdata.line.sz = 2;
				siril_plot_group_add(spl_group, spl_datarg);
			}
		}

		if (plotbg) {
			ngoodbg = filtermaskArrays(cbg, ibg, maskbg, ngood);
			siril_plot_data *spl_databg = init_siril_plot_data();
			if (spl_databg) {
				siril_plot_set_xlabel(spl_databg, _("Catalog B/G (flux)"));
				siril_plot_set_savename(spl_databg, "SPCC_BG_fit");
				gchar *title2 = generate_title("B/G");
				siril_plot_set_title(spl_databg, title2);
				g_free(title2);
				gchar *subtitle2 = generate_subtitle(abg, bbg, deviation[1], ngoodbg, ngood - ngoodbg);
				siril_plot_set_subtitle(spl_databg, subtitle2);
				g_free(subtitle2);
				siril_plot_set_caption(spl_databg, caption);
				add_fit_metrics(spl_databg, cbg, ibg, ngoodbg, abg, bbg, deviation[1]);
				siril_plot_set_ylabel(spl_databg, _("Image B/G (flux)"));
				gchar *spl_legendbg = _("B/G");
				siril_plot_add_xydata(spl_databg, spl_legendbg, ngoodbg, cbg, ibg, NULL, NULL);
				add_fit_line(spl_databg, cbg, ngoodbg, abg, bbg);
				siril_plot_set_nth_plot_type(spl_databg, 1, KPLOT_POINTS);
				siril_plot_set_nth_plot_type(spl_databg, 2, KPLOT_LINES);
				siril_plot_set_yfmt(spl_databg, "%.1lf");
				spl_databg->cfgdata.point.radius = 1;
				spl_databg->cfgdata.point.sz = 2;
				spl_databg->cfgdata.line.sz = 2;
				siril_plot_group_add(spl_group, spl_databg);
			}
		}

		g_free(caption);
		add_summary_tiles(spl_group, nb_stars, ngood, ngoodrg, ngoodbg, white_name, kw);
		if (spl_group->items)
			gui_iface.show_siril_plot_group(spl_group);
		else
			free_siril_plot_group(spl_group);

		siril_add_idle(end_generic, NULL);
	}
	free(irg);
	free(ibg);
	free(crg);
	free(cbg);
	free(maskrg);
	free(maskbg);
	if (kw[RLAYER] < 0.f || kw[GLAYER] < 0.f || kw[BLAYER] < 0.f) {
		siril_log_error(_("Error calculating white balance coefficients: kw contains negative values.\n"));
		return 1;
	}
	siril_log_message(_("Found a solution for color calibration using %d stars. Factors:\n"), ngood);
	for (int chan = 0; chan < 3; chan++) {
		siril_log_message("K%d: %5.3lf\n", chan, kw[chan]);
	}

	if (ngood < 20)
		if (ngood < 5)
			siril_log_error(_("The photometric color calibration has found a solution which may not be perfect because it did not rely on many stars\n"));
		else
			siril_log_warning(_("The photometric color calibration has found a solution which may not be perfect because it did not rely on many stars\n"));
	else if (deviation[0] > 0.1 || deviation[1] > 0.1)
		siril_log_message(_("The photometric color calibration seems to have found an imprecise solution, consider correcting the image gradient first\n"));

	return 0;
}

static int get_pcc_white_balance_coeffs(struct photometric_cc_data *args, float *kw) {
	int nb_stars = args->nb_stars;
	fits *fit = args->fit;
	cat_item *stars = args->ref_stars->cat_items;
	float *data[3];
	data[RLAYER] = malloc(sizeof(float) * nb_stars);
	data[GLAYER] = malloc(sizeof(float) * nb_stars);
	data[BLAYER] = malloc(sizeof(float) * nb_stars);
	if (!data[RLAYER] || !data[GLAYER] || !data[BLAYER]) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	for (int k = 0; k < nb_stars; k++) {
		data[RLAYER][k] = FLT_MAX;
		data[GLAYER][k] = FLT_MAX;
		data[BLAYER][k] = FLT_MAX;
	}
	gchar *str = ngettext("Applying aperture photometry to %d star.\n", "Applying aperture photometry to %d stars.\n", nb_stars);
	str = g_strdup_printf(str, nb_stars);
	siril_log_message(str);
	g_free(str);

	struct phot_config *ps = phot_set_adjusted_for_image(fit);
	siril_log_debug("aperture: %2.1f%s\tinner: %2.1f\touter: %2.1f\n", ps->aperture, ps->force_radius?"":" (auto)", ps->inner, ps->outer);
	gint ngood = 0, progress = 0;
	gint errors[PSF_ERR_MAX_VALUE] = { 0 };

	cmsHPROFILE xyzprofile = NULL;
	cmsHPROFILE profile; // This is initialised in either the if or else branch
	cmsHTRANSFORM transform = NULL;

	// This transform is for normal PCC to transform the reference
	//star XYZ to RGB: the SPCC source->working transform is dealt
	//with later.
	xyzprofile = cmsCreateXYZProfile();
	// when replayed, the image is a copy that doesn't have the profile of the document
	cmsHPROFILE image_profile = fit_get_icc_profile(fit);
	if (!image_profile)
		image_profile = current_icc_profile();
	if (image_profile) {
		profile = copyICCProfile(image_profile);
		if (!fit_icc_is_linear(fit)) {
			siril_log_warning(_("Image color space is nonlinear. It is recommended to "
					"apply photometric color calibration to linear images.\n"));
		}
	} else {
		profile = siril_color_profile_linear_from_color_profile(com.icc.working_standard);
		// assigned to the image if the calibration succeeds
		args->new_profile = copyICCProfile(profile);
	}
	if (xyzprofile && profile) {
		transform = cmsCreateTransformTHR(com.icc.context_single,
					xyzprofile,
					TYPE_XYZ_FLT,
					profile,
					TYPE_RGB_FLT,
					INTENT_RELATIVE_COLORIMETRIC,
					cmsFLAGS_NONEGATIVES);
		cmsCloseProfile(profile);
		cmsCloseProfile(xyzprofile);
	}
	if (!transform) {
		siril_log_error(_("Error: failed to set up colorspace transform.\n"));
		free(ps);
		return 1;
	}

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(guided) shared(progress, ngood)
#endif
	for (int i = 0; i < nb_stars; i++) {
		if (!processing_should_continue())
			continue;
		rectangle area = { 0 };
		float flux[3] = { 0.f, 0.f, 0.f };
		float r, g, b, bv;
		if (!(g_atomic_int_get(&progress) % 16))	// every 16 iterations
			gui_iface.set_progress((double) progress / (double) nb_stars, NULL);
		g_atomic_int_inc(&progress);

		if (make_selection_around_a_star(&stars[i], &area, fit, NULL)) {
			siril_log_debug("star %d is outside image or too close to border\n", i);
			g_atomic_int_inc(errors+PSF_ERR_OUT_OF_WINDOW);
			continue;
		}

		gboolean no_phot = FALSE;
		psf_error error = PSF_NO_ERR;
		for (int chan = 0; chan < 3 && !no_phot; chan ++) {
			psf_star *photometry = psf_get_minimisation(fit, chan, &area, TRUE, FALSE, ps, FALSE, com.pref.starfinder_conf.profile, &error);
			if (!photometry || !photometry->phot_is_valid || error != PSF_NO_ERR)
				no_phot = TRUE;
			else flux[chan] = powf(10.f, -0.4f * (float) photometry->mag);
			if (photometry)
				free_psf(photometry);
		}
		if (no_phot) {
			g_atomic_int_inc(errors + error);
			siril_log_debug("photometry failed for star %d, error %d\n", i, error);
			continue;
		}
		// get r g b coefficient
		// If the Gaia Teff field is populated (CAT_GAIADR3, CAT_LOCAL_GAIA_ASTRO and
		// CAT_GAIADR3_DIRECT), use that as it should be more accurate.
		// Otherwise, we convert from Johnson B-V
		// Note, with CAT_LOCAL_GAIA_ASTRO we have already excluded stars without Teff
		// in get_raw_stars_from_local_gaia_astro_catalogue()
		if (stars[i].teff < 0.5f) {
			bv = min(max(stars[i].BV, -0.4f), 2.f);
			cmsFloat64Number TempK = BV_to_T(bv);
			stars[i].teff = (float) TempK;
		}
		// TempK2rgb converts the temperature to RGB values in the working colorspace
		TempK2rgb(&r, &g, &b, stars[i].teff, transform);
		/* get Color calibration factors for current star */

		data[RLAYER][i] = (1.f / flux[RLAYER]) * r;
		data[GLAYER][i] = (1.f / flux[GLAYER]) * g;
		data[BLAYER][i] = (1.f / flux[BLAYER]) * b;

		if (xisnanf(data[RLAYER][i]) || xisnanf(data[GLAYER][i]) || xisnanf(data[BLAYER][i])) {
			data[RLAYER][i] = FLT_MAX;
			data[GLAYER][i] = FLT_MAX;
			data[BLAYER][i] = FLT_MAX;
			siril_log_debug("flux ratio NAN for star %d\n", i);
			g_atomic_int_inc(errors + PSF_ERR_FLUX_RATIO);
			continue;
		}
		g_atomic_int_inc(errors + PSF_NO_ERR);
		g_atomic_int_inc(&ngood);
	}
	if (transform)
		cmsDeleteTransform(transform);
	free(ps);
	if (!processing_should_continue()) {
		free(data[RLAYER]);
		free(data[GLAYER]);
		free(data[BLAYER]);
		return 1;
	}
	int excl = nb_stars - ngood;
	str = ngettext("%d star excluded from the calculation\n", "%d stars excluded from the calculation\n", excl);
	str = g_strdup_printf(str, excl);
	siril_log_message(str);
	g_free(str);
	if (excl > 0)
		print_psf_error_summary(errors);

	if (ngood == 0) {
		siril_log_message(_("No valid stars found.\n"));
		free(data[RLAYER]);
		free(data[GLAYER]);
		free(data[BLAYER]);
		return 1;
	}
	/* sort in ascending order before using siril_stats_mean_from_linearFit
	 * Hence, DBL_MAX are at the end of the tab */
	quicksort_f(data[RLAYER], nb_stars);
	quicksort_f(data[GLAYER], nb_stars);
	quicksort_f(data[BLAYER], nb_stars);

	double deviation[3];
	/* we do not take into account FLT_MAX values */
	kw[RLAYER] = siril_stats_robust_mean(data[RLAYER], 1, ngood, &(deviation[RLAYER]));
	kw[GLAYER] = siril_stats_robust_mean(data[GLAYER], 1, ngood, &(deviation[GLAYER]));
	kw[BLAYER] = siril_stats_robust_mean(data[BLAYER], 1, ngood, &(deviation[BLAYER]));
	if (kw[RLAYER] < 0.f || kw[GLAYER] < 0.f || kw[BLAYER] < 0.f) {
		free(data[RLAYER]);
		free(data[GLAYER]);
		free(data[BLAYER]);
		return 1;
	}
	/* normalize factors */
	double maxk = max(max(kw[RLAYER], kw[GLAYER]), kw[BLAYER]);
	kw[RLAYER] /= maxk;
	kw[GLAYER] /= maxk;
	kw[BLAYER] /= maxk;
	siril_log_message(_("Found a solution for color calibration using %d stars. Factors:\n"), ngood);
	for (int chan = 0; chan < 3; chan++) {
		siril_log_message("K%d: %5.3lf\t(deviation: %.3f)\n", chan, kw[chan], deviation[chan]);
	}
	if (ngood < 20)
		if (ngood < 5)
			siril_log_error(_("The photometric color calibration has found a solution which may not be perfect because it did not rely on many stars\n"));
		else
			siril_log_warning(_("The photometric color calibration has found a solution which may not be perfect because it did not rely on many stars\n"));
	else if (deviation[RLAYER] > 0.1 || deviation[GLAYER] > 0.1 || deviation[BLAYER] > 0.1)
		siril_log_message(_("The photometric color calibration seems to have found an imprecise solution, consider correcting the image gradient first\n"));
	free(data[RLAYER]);
	free(data[GLAYER]);
	free(data[BLAYER]);
	return 0;
}

/*
Gets bg, min and max values per channel and sets the chennel with middle bg value
*/
int get_stats_coefficients(fits *fit, rectangle *area, float *bg, float t0, float t1) {
	if (area && (area->x < 0 || area->y < 0 ||
			area->x + area->w > fit->rx || area->y + area->h > fit->ry)) {
		siril_log_error(_("Error: the background area is not entirely inside the image.\n"));
		return 1;
	}
	// we cannot use compute_all_channels_statistics_single_image because of the area
	siril_log_message(_("Computing background reference with tolerance +%.2fσ / -%.2fσ.\n"), t1, -t0);
	for (int chan = 0; chan < 3; chan++) {
		imstats *stat = statistics(NULL, -1, fit, chan, area, STATS_BASIC | STATS_MAD, MULTI_THREADED);
		if (!stat) {
			siril_log_error(_("Error: statistics computation failed.\n"));
			return 1;
		}
		// Compute the robust median as the median of all points within t{0,1} * MAD of the channel median
		double median_c = stat->median;
		double sigma_c = MAD_NORM * stat->mad;
		double lower_c = median_c + t0 * sigma_c;
		double upper_c = median_c + t1 * sigma_c;
		double robust_median;
		// The robust median is calculated only using pixel values between lower_c and upper_c
		if (fit->type == DATA_USHORT) {
			robust_median = robust_median_w(fit, area, chan, (float) lower_c, (float) upper_c);
		} else {
			robust_median = robust_median_f(fit, area, chan, (float) lower_c, (float) upper_c);
		}
		bg[chan] = robust_median;

		free_stats(stat);
	}

	return 0;
}

int apply_photometric_color_correction(fits *fit, const float *kw, const float *bg) {
	float offset[3];
	float bg_mean = (bg[RLAYER] + bg[GLAYER] + bg[BLAYER]) / 3.f;

	for (int chan = 0; chan < 3; chan++) {
		if (isnan(kw[chan])) { // Check for NaN... If they are NaN the result image is junk
			siril_log_error(_("Error computing coefficients: aborting...\n"));
			return 1;
		}
		offset[chan] = (-bg[chan] * kw[chan] + bg_mean);
	}
	siril_log_message("After renormalization, the following coefficients are applied\n");
	siril_log_info(_("White balance factors:\n"));
	for (int chan = 0; chan < 3; chan++) {
		siril_log_message("K%d: %5.3f\n", chan, kw[chan]);
	}
	siril_log_info(_("Background reference:\n"));
	for (int chan = 0; chan < 3; chan++) {
		siril_log_message("B%d: %+.5e\n", chan, offset[chan]);
	}

	for (int chan = 0; chan < 3; chan++) {
		size_t n = fit->naxes[0] * fit->naxes[1];
		if (fit->type == DATA_USHORT) {
			WORD *buf = fit->pdata[chan];
			for (size_t i = 0; i < n; ++i) {
				buf[i] = roundf_to_WORD((float)buf[i] * kw[chan] + offset[chan]);
			}
		}
		else if (fit->type == DATA_FLOAT) {
			float *buf = fit->fpdata[chan];
			for (size_t i = 0; i < n; ++i) {
				buf[i] = buf[i] * kw[chan] + offset[chan];
			}
		}
		else return 1;
	}
	invalidate_stats_from_fit(fit);
	return 0;
}

/* run the PCC using the existing star list of the image from the provided file */
int photometric_cc(struct photometric_cc_data *args) {
	float kw[3];
	float bg[3];

	// Moved here from gui/photometric_cc.c so it always applies. Once the command always calls photometric_cc_standalone()
	// it can move there, rather than after the catalog download
	if (args->fit->keywords.wcslib->lin.dispre == NULL) {
		siril_log_warning(_("Found linear plate solve data. For better result you should redo platesolving\n"));
	}

	if (!isrgb(args->fit)) {
		siril_log_message(_("Photometric color correction will do nothing for monochrome images\n"));
		return 0;
	}

	rectangle *bkg_sel = NULL;
	if (!args->bg_auto)
		bkg_sel = &(args->bg_area);

	/* we use the median of each channel to sort them by level and select
	 * the reference channel expressed in terms of order of middle median value */
	if (get_stats_coefficients(args->fit, bkg_sel, bg, args->t0, args->t1)) {
		siril_log_error(_("failed to compute statistics on image, aborting\n"));
		return 1;
	}

	/* set photometry parameters to values adapted to the image */
	struct phot_config backup = com.pref.phot_set;
	com.pref.phot_set.force_radius = FALSE;
	com.pref.phot_set.inner = max(7.0, 3.0 * args->fwhm);
	com.pref.phot_set.outer = com.pref.phot_set.inner + 10;
	siril_log_message(_("Photometry radii set to %.1f for inner and %.1f for outer\n"),
			com.pref.phot_set.inner, com.pref.phot_set.outer);

	gui_iface.set_progress(PROGRESS_RESET, _("Photometric color calibration in progress..."));
	int ret;
	if (args->spcc)
		ret = get_spcc_white_balance_coeffs(args, kw);
	else
		ret = get_pcc_white_balance_coeffs(args, kw);

	if (!ret) {
		/* NDE (Convention 3): stash the COMPUTED coefficients + background
		 * factors actually applied, immediately before the apply, on both the
		 * PCC and SPCC paths.  The worker's capture block serializes them so
		 * replay applies these values directly with no catalog/network/FWHM. */
		for (int c = 0; c < 3; c++) {
			args->eff_kw[c] = kw[c];
			args->eff_bg[c] = bg[c];
		}
		args->have_effective = TRUE;
		ret = apply_photometric_color_correction(args->fit, kw, bg);
		if (!ret) {
/*
 *	This is temporarily removed pending fixing the source profile calc in a separate MR
			if (args->spcc) {
				ret = spcc_set_source_profile(args);
			}
*/
			invalidate_stats_from_fit(args->fit);
			if (args->new_profile && fit_is_current_image(args->fit)) {
				current_image_set_icc_profile(args->new_profile);
				current_image_color_manage(TRUE);
				args->new_profile = NULL;
			}
		}
	} else {
		gui_iface.set_progress(PROGRESS_DONE, _("Photometric Color Calibration failed"));
	}

	com.pref.phot_set = backup;
	return ret;
}

void free_photometric_cc_data(void *p) {
	struct photometric_cc_data *data = (struct photometric_cc_data *)p;
	g_free(data->datalink_path);
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++)
		spcc_entry_set_name(data, e, NULL, NULL);
	if (data->new_profile)
		cmsCloseProfile(data->new_profile);
	free(data);
}

/* photometric_cc_image_hook is the generic_image_worker hook for single-image
 * PCC and SPCC.  The framework saves undo state and writes FITS history only
 * on success (when the hook returns 0), so a catalog failure never produces a
 * spurious undo entry and no manual history write is needed here.
 */
static int analyse_with_settings(struct generic_img_args *img_args, fits *fit, int threads);

/* A replay uses the preferences that the step ran with, not the present ones */
static int photometric_cc_analyse(struct generic_img_args *img_args, fits *fit, int threads) {
	const struct photometric_cc_data *args = img_args->user;
	const struct phot_config phot = com.pref.phot_set;
	const cmf_pref cmf = com.pref.icc.cmf;
	if (args->have_settings) {
		com.pref.phot_set.auto_aperture_factor = args->aperture_factor;
		com.pref.phot_set.minval = args->minval;
		com.pref.phot_set.maxval = args->maxval;
		com.pref.icc.cmf = (cmf_pref)args->cmf;
	}
	int retval = 1;
	WITH_STARFINDER_CONF(args->have_settings ? &args->star_conf : NULL,
			retval = analyse_with_settings(img_args, fit, threads));
	com.pref.phot_set = phot;
	com.pref.icc.cmf = cmf;
	return retval;
}

/* The full analysis: catalogue (embedded, else queried), projection,
 * photometry, apply.  Factored out of the hook so the v2 replay can fall
 * back to the recorded coefficients when this fails. */
static int analyse_with_settings(struct generic_img_args *img_args, fits *fit, int threads) {
	struct photometric_cc_data *args = (struct photometric_cc_data *)img_args->user;
	(void)threads;
	if (!has_wcs(fit) && nde_replay_current_record_id()) {
		siril_log_warning(_("The photometric calibration in the edit history needs the plate solution of the image as it was at this step, "
		                    "but the image has none now, or where the pixels were then is not known\n"));
		return 1;
	}
	if (!has_wcs(fit)) {
		siril_log_error(_("Cannot run the standalone photometric color calibration on this image because it has no WCS data or it is not supported\n"));
		return 1;
	}

	/* nothing is calculated for a monochrome image */
	if (args->spcc && isrgb(fit) && !spcc_find_entries(args, TRUE))
		return 1;

	/* spcc command needing the remote catalogue: done here rather than in
	 * the command because it may block on the network */
	if (args->spcc_resolve_remote) {
		args->catalog = spcc_resolve_remote_catalogue(args->spcc_release);
		if (args->catalog == CAT_UNDEF)
			return 1;
	}

	/* run peaker to measure FWHM of the image to adjust photometry settings */
	args->fwhm = measure_image_FWHM(fit, -1, NULL);
	if (args->fwhm <= 0.0f) {
		siril_log_error(_("Error computing FWHM for photometry settings adjustment\n"));
		return 1;
	}

	int retval = 0;
	siril_catalogue *siril_cat = NULL;
	/* At replay the star data the ORIGINAL analysis used travels with the
	 * record (nde_cat.h): recompute from it — deterministic, offline, and
	 * immune to catalogue drift.  Positions are re-projected against the
	 * replayed WCS below, like any fresh query's. */
	const gint64 replay_rid = nde_replay_current_record_id();
	if (replay_rid)
		siril_cat = nde_cat_get_copy(replay_rid);
	if (siril_cat) {
		siril_log_message(_("Using the star catalogue embedded with this step (%d stars)\n"),
		                  siril_cat->nbitems);
	} else {
		/* get stars from a photometric catalog */
		double ra, dec;
		center2wcs(fit, &ra, &dec);
		double resolution = get_wcs_image_resolution(fit);
		if ((ra == -1.0 && dec == -1.0) || resolution <= 0.0) {
			siril_log_error(_("Cannot run the standalone photometric color calibration on this image because it has no WCS data or it is not supported\n"));
			return 1;
		}

		uint64_t sqr_radius = ((uint64_t) fit->rx * (uint64_t) fit->rx + (uint64_t) fit->ry * (uint64_t) fit->ry) / 4;
		double radius = resolution * sqrt((double)sqr_radius);	// in degrees
		double mag = args->mag_mode == LIMIT_MAG_ABSOLUTE ?
			args->magnitude_arg : compute_mag_limit_from_position_and_fov(ra, dec, radius * 2.0, BRIGHTEST_STARS * 2);
		if (args->mag_mode == LIMIT_MAG_AUTO_WITH_OFFSET)
			mag += args->magnitude_arg;

		if (args->catalog == CAT_LOCAL_KSTARS || args->catalog == CAT_LOCAL_GAIA_ASTRO || args->catalog == CAT_LOCAL_GAIA_XPSAMP || args->catalog == CAT_LOCAL_GAIA_XPCTS) {
			siril_log_message(_("Getting stars from local catalogue %s for %s, with a radius of %.2f degrees and limit magnitude %.2f\n"), catalog_to_str(args->catalog), args->spcc ? _("SPCC") : _("PCC"), radius * 2.0, mag);
		} else {
			switch (args->catalog) {
				case CAT_GAIADR3:
					mag = min(mag, 18.0);
					break;
				case CAT_GAIADR3_DIRECT:
				case CAT_REMOTE_GAIA_XPSAMP:
				case CAT_REMOTE_GAIA_XPCTS:
					mag = min(mag, 17.6);
					break;
				case CAT_APASS:
					mag = min(mag, 17.0);
					break;
				case CAT_NOMAD:
					mag = min(mag, 18.0);
					break;
				default:
					siril_log_error(_("No valid catalog found.\n"));
					return 1;
			}
			siril_log_message(_("Getting stars from online catalogue %s for %s, with a radius of %.2f degrees and limit magnitude %.2f\n"), catalog_to_str(args->catalog), args->spcc ? _("SPCC") : _("PCC"), radius * 2.0, mag);
		}

		// preparing the catalogue query
		siril_cat = siril_catalog_fill_from_fit(fit, args->catalog, mag);
		// don't set phot if we are using GAIADR3, we use this catalog in a different way
		siril_cat->phot = !(siril_cat->cat_index == CAT_GAIADR3_DIRECT);

		/* Fetching the catalog */
		if (siril_catalog_conesearch(siril_cat) <= 0) {
			retval = 1;
		}
	}
	int nb_stars = siril_cat->nbitems;

	/* project using WCS */
	siril_catalog_project_with_WCS(siril_cat, fit, TRUE, FALSE);
	retval |= nb_stars == 0;

	if (!retval) {
		args->ref_stars = siril_cat;
		args->nb_stars = nb_stars;
		retval = photometric_cc(args);
		/* photometric_cc no longer frees args; it is owned by generic_img_args->user */
		/* A fresh, successful run is about to be captured: stash the very
		 * star data it used so the record can recompute offline forever
		 * (adopted by the capture, persisted as FLIS_NDE_CAT). */
		if (!retval && !img_args->nde_replay && !replay_rid)
			nde_cat_stash_pending(siril_cat);
	} else {
		siril_log_error(_("Catalog error, no stars identified!\n"));
	}
	siril_catalog_free(siril_cat);

	gui_iface.set_progress(PROGRESS_RESET, PROGRESS_TEXT_RESET);

	return retval;
}

int photometric_cc_image_hook(struct generic_img_args *img_args, fits *fit, int threads) {
	struct photometric_cc_data *args = (struct photometric_cc_data *)img_args->user;
	args->fit = fit;  /* use the hook's fit, not gfit directly */

	/* v1 replay fast path (Convention 3): the record carries only the
	 * COMPUTED white-balance coefficients + background factors — apply them
	 * directly, skipping catalog/network/FWHM/detection entirely.  This runs
	 * headlessly on a scratch fits (fit != gfit, no GUI), which is exactly what
	 * apply_photometric_color_correction needs (pure pixel arithmetic + stats
	 * invalidation; no GUI calls in that path). */
	if (args->have_effective) {
		if (!isrgb(fit)) {
			siril_log_message(_("Photometric color correction will do nothing for monochrome images\n"));
			return 0;
		}
		return apply_photometric_color_correction(fit, args->eff_kw, args->eff_bg);
	}

	int retval = photometric_cc_analyse(img_args, fit, threads);
	/* v2 replay net: the recompute could not run (typically a file whose
	 * embedded catalogue is absent, with no network) — the recorded
	 * coefficients keep the pixels reproducible, and say so. */
	if (retval && args->have_fallback && isrgb(fit)) {
		siril_log_message(_("The photometric analysis could not be re-run — applying the recorded calibration instead\n"));
		retval = apply_photometric_color_correction(fit, args->eff_kw, args->eff_bg);
	}
	return retval;
}

gchar *photometric_cc_log_hook(gpointer p, log_hook_detail detail) {
	struct photometric_cc_data *args = (struct photometric_cc_data *)p;
	return g_strdup(args->spcc ? _("Spectrophotometric Color Calibration") : _("Photometric Color Calibration"));
}

/* ── SPCC catalogue availability ─────────────────────────────────────────────
 *
 * A mirror may serve the Gaia DR3 xp_sampled catalogue, the Gaia DR4
 * xp_continuous catalogue, or both: their chunk files have distinct names
 * (siril_cat1_healpix8_xpsamp_N.dat for DR3, siril_cat1_dr4_healpix8_xpcts_N.dat
 * for DR4), so one mirror directory can hold both.
 *
 * Each mirror carries a set of SPCC_RELEASE_* flags from the "releases" field
 * of spcc_mirrors_v2.json (see siril_update.c). A mirror with no flags (an
 * entry of the legacy spcc_mirrors.json, or one without "releases") may serve
 * either. spcc_probe_mirrors() checks each mirror for the first chunk of each
 * kind it may serve and builds, per kind, the list of mirrors that serve it,
 * fastest first. The remote loaders use those lists (with fallback), and the
 * GUI and the spcc command offer only what is actually available.
 *
 * Until a probe has run, DR3 is assumed to be on every mirror that may serve
 * it (the historical behaviour) and DR4 on none.
 */

/* All mirrors from spcc_mirrors_v2.json or spcc_mirrors.json (or the built-in default) */
gchar **spcc_mirrors = NULL;
gchar **spcc_mirrors_desc = NULL;
/* SPCC_RELEASE_* flags per mirror, 0 = unspecified (may serve either) */
static int *spcc_mirrors_releases = NULL;

static GMutex spcc_mirrors_mutex;
/* Per-kind derived state, indexed by spcc_kind_index() */
static gchar **spcc_kind_mirrors[2] = { NULL, NULL };	/* fastest first */
static int spcc_kind_best_ms[2] = { -1, -1 };
static gboolean spcc_mirrors_probed = FALSE;
/* Only one probe runs at a time: a second caller waits for it */
static gboolean spcc_probing = FALSE;
static GCond spcc_probe_cond;

static const char *spcc_kind_tag[2] = { "xpsamp", "xpcts" };

static int spcc_kind_index(siril_cat_index kind) {
	return kind == CAT_REMOTE_GAIA_XPCTS ? 1 : 0;
}

static gchar **spcc_current_mirror_field(int k) {
	return k ? &com.spcc_remote_catalogue_xpcts : &com.spcc_remote_catalogue;
}

static const int spcc_kind_release[2] = { SPCC_RELEASE_DR3, SPCC_RELEASE_DR4 };

/* Whether a mirror with these SPCC_RELEASE_* flags may serve kind index k */
static gboolean spcc_mirror_may_serve(int releases, int k) {
	return releases == 0 || (releases & spcc_kind_release[k]);
}

/* Caller holds the mutex. Resets the derived lists to the un-probed defaults. */
static void spcc_reset_kind_lists_locked(void) {
	g_strfreev(spcc_kind_mirrors[0]);
	g_strfreev(spcc_kind_mirrors[1]);
	guint n = spcc_mirrors ? g_strv_length(spcc_mirrors) : 0;
	spcc_kind_mirrors[0] = g_new0(gchar *, n + 1);
	for (guint i = 0, j = 0; i < n; i++)
		if (spcc_mirror_may_serve(spcc_mirrors_releases[i], 0))
			spcc_kind_mirrors[0][j++] = g_strdup(spcc_mirrors[i]);
	spcc_kind_mirrors[1] = g_new0(gchar *, 1);
	spcc_kind_best_ms[0] = spcc_kind_best_ms[1] = -1;
	spcc_mirrors_probed = FALSE;
	/* keep the current DR3 mirror if it may still serve DR3 */
	if (!com.spcc_remote_catalogue
			|| !g_strv_contains((const gchar * const *) spcc_kind_mirrors[0], com.spcc_remote_catalogue)) {
		g_free(com.spcc_remote_catalogue);
		com.spcc_remote_catalogue = g_strdup(spcc_kind_mirrors[0][0]);
	}
	g_free(com.spcc_remote_catalogue_xpcts);
	com.spcc_remote_catalogue_xpcts = NULL;
}

static gboolean strv_equal(gchar **a, gchar **b) {	/* g_strv_equal needs GLib 2.60 */
	guint na = a ? g_strv_length(a) : 0, nb = b ? g_strv_length(b) : 0;
	if (na != nb)
		return FALSE;
	for (guint i = 0; i < na; i++)
		if (g_strcmp0(a[i], b[i]))
			return FALSE;
	return TRUE;
}

void spcc_set_mirror_list(gchar **urls, gchar **descriptions, int *releases) {
	guint n = urls ? g_strv_length(urls) : 0;
	if (!releases)
		releases = g_new0(int, n + 1);
	g_mutex_lock(&spcc_mirrors_mutex);
	/* The same list again (e.g. the download matches the cache): keep the
	 * probe results, only the descriptions may have changed */
	gboolean same = spcc_mirrors && strv_equal(spcc_mirrors, urls)
		&& (!n || !memcmp(spcc_mirrors_releases, releases, n * sizeof(int)));
	g_strfreev(spcc_mirrors_desc);
	spcc_mirrors_desc = descriptions;
	if (same) {
		g_strfreev(urls);
		g_free(releases);
	} else {
		g_strfreev(spcc_mirrors);
		g_free(spcc_mirrors_releases);
		spcc_mirrors = urls;
		spcc_mirrors_releases = releases;
		spcc_reset_kind_lists_locked();
	}
	g_mutex_unlock(&spcc_mirrors_mutex);
}

void initialize_spcc_mirrors(void) {
	gchar **urls = g_new0(gchar *, 2);
	urls[0] = g_strdup("https://zenodo.org/records/17988559/files");
	gchar **desc = g_new0(gchar *, 2);
	desc[0] = g_strdup("Zenodo");
	int *releases = g_new0(int, 2);
	releases[0] = SPCC_RELEASE_DR3;
	spcc_set_mirror_list(urls, desc, releases);
}

typedef struct {
	int index;
	int ms;
} mirror_time;

static int compare_mirror_time(const void *a, const void *b) {
	const mirror_time *x = a, *y = b;
	return (x->ms > y->ms) - (x->ms < y->ms);
}

/* Returns FALSE if the mirror list was replaced while probing, and the
 * results were discarded */
static gboolean spcc_probe_mirrors_once(void) {
	g_mutex_lock(&spcc_mirrors_mutex);
	gchar **mirrors = g_strdupv(spcc_mirrors);
	gchar **desc = g_strdupv(spcc_mirrors_desc);
	int n = mirrors ? (int) g_strv_length(mirrors) : 0;
	int *releases = g_new0(int, n + 1);	/* g_memdup2 needs GLib 2.68 */
	if (n)
		memcpy(releases, spcc_mirrors_releases, n * sizeof(int));
	g_mutex_unlock(&spcc_mirrors_mutex);

	int *ms = g_new(int, 2 * n + 1);
	if (is_online()) {
#pragma omp parallel for schedule(dynamic)
		for (int i = 0; i < 2 * n; i++) {
			/* don't probe a mirror for a release it is listed without */
			ms[i] = spcc_mirror_may_serve(releases[i / 2], i % 2) ?
				remote_gaia_xp_probe(mirrors[i / 2], i % 2 ? 3 : 2) : -1;
		}
	} else {
		for (int i = 0; i < 2 * n; i++)
			ms[i] = -1;
	}

	gchar **lists[2];
	int best[2];
	for (int k = 0; k < 2; k++) {
		mirror_time *mt = g_new(mirror_time, n + 1);
		int m = 0;
		for (int i = 0; i < n; i++) {
			if (ms[2 * i + k] >= 0)
				mt[m++] = (mirror_time) { i, ms[2 * i + k] };
		}
		qsort(mt, m, sizeof(mirror_time), compare_mirror_time);
		lists[k] = g_new0(gchar *, m + 1);
		for (int j = 0; j < m; j++)
			lists[k][j] = g_strdup(mirrors[mt[j].index]);
		best[k] = m ? mt[0].ms : -1;
		for (int i = 0; i < n; i++)
			siril_log_debug("SPCC mirror %s, %s: %s (%d ms)\n", mirrors[i], spcc_kind_tag[k],
					ms[2 * i + k] >= 0 ? "available" : "not available", ms[2 * i + k]);
		if (m) {
			const char *name = (desc && desc[mt[0].index]) ? desc[mt[0].index] : mirrors[mt[0].index];
			siril_log_message(_("Remote %s catalogue: %d mirror(s) available, using %s (%d ms)\n"),
					k ? "Gaia DR4" : "Gaia DR3", m, name, mt[0].ms);
		} else {
			siril_log_message(_("Remote %s catalogue: not available from any mirror\n"), k ? "Gaia DR4" : "Gaia DR3");
		}
		g_free(mt);
	}
	g_free(ms);

	g_mutex_lock(&spcc_mirrors_mutex);
	/* Only publish if the mirror list was not replaced meanwhile */
	gboolean same = strv_equal(spcc_mirrors, mirrors)
		&& (!n || !memcmp(spcc_mirrors_releases, releases, n * sizeof(int)));
	for (int k = 0; k < 2; k++) {
		if (same) {
			g_strfreev(spcc_kind_mirrors[k]);
			spcc_kind_mirrors[k] = lists[k];
			spcc_kind_best_ms[k] = best[k];
			gchar **current = spcc_current_mirror_field(k);
			g_free(*current);
			*current = g_strdup(lists[k][0]);
		} else {
			g_strfreev(lists[k]);
		}
	}
	if (same)
		spcc_mirrors_probed = TRUE;
	g_mutex_unlock(&spcc_mirrors_mutex);
	g_strfreev(mirrors);
	g_strfreev(desc);
	g_free(releases);
	return same;
}

void spcc_probe_mirrors(void) {
	g_mutex_lock(&spcc_mirrors_mutex);
	if (spcc_probing) {
		/* its results are as fresh as ours would be */
		while (spcc_probing)
			g_cond_wait(&spcc_probe_cond, &spcc_mirrors_mutex);
		g_mutex_unlock(&spcc_mirrors_mutex);
		return;
	}
	spcc_probing = TRUE;
	g_mutex_unlock(&spcc_mirrors_mutex);

	while (!spcc_probe_mirrors_once())
		;	/* the list changed meanwhile: probe the new one */

	g_mutex_lock(&spcc_mirrors_mutex);
	spcc_probing = FALSE;
	g_cond_broadcast(&spcc_probe_cond);
	g_mutex_unlock(&spcc_mirrors_mutex);
}

gboolean spcc_mirrors_have_been_probed(void) {
	g_mutex_lock(&spcc_mirrors_mutex);
	gboolean probed = spcc_mirrors_probed;
	g_mutex_unlock(&spcc_mirrors_mutex);
	return probed;
}

void spcc_ensure_mirrors_probed(void) {
	if (!spcc_mirrors_have_been_probed())
		spcc_probe_mirrors();
}

int spcc_remote_catalogue_status(siril_cat_index kind) {
	if (!is_online())
		return SPCC_REMOTE_UNAVAILABLE;
	int k = spcc_kind_index(kind);
	g_mutex_lock(&spcc_mirrors_mutex);
	int status;
	if (!spcc_mirrors_probed)
		status = (k == 0 && spcc_kind_mirrors[0] && spcc_kind_mirrors[0][0]) ? SPCC_REMOTE_UNKNOWN : SPCC_REMOTE_UNAVAILABLE;
	else
		status = spcc_kind_best_ms[k];	/* >= 0 or SPCC_REMOTE_UNAVAILABLE (-1) */
	g_mutex_unlock(&spcc_mirrors_mutex);
	return status;
}

gchar **spcc_get_kind_mirrors(siril_cat_index kind) {
	g_mutex_lock(&spcc_mirrors_mutex);
	gchar **copy = g_strdupv(spcc_kind_mirrors[spcc_kind_index(kind)]);
	g_mutex_unlock(&spcc_mirrors_mutex);
	return copy;
}

gchar *spcc_get_current_mirror(siril_cat_index kind) {
	g_mutex_lock(&spcc_mirrors_mutex);
	gchar *copy = g_strdup(*spcc_current_mirror_field(spcc_kind_index(kind)));
	g_mutex_unlock(&spcc_mirrors_mutex);
	return copy;
}

void spcc_set_current_mirror(siril_cat_index kind, const gchar *mirror) {
	g_mutex_lock(&spcc_mirrors_mutex);
	gchar **current = spcc_current_mirror_field(spcc_kind_index(kind));
	if (g_strcmp0(*current, mirror)) {
		g_free(*current);
		*current = g_strdup(mirror);
	}
	g_mutex_unlock(&spcc_mirrors_mutex);
}

int spcc_local_catalogue_releases(void) {
	switch (detect_local_gaia_photo_kind(com.pref.catalogue_paths[5])) {
		case LOCAL_GAIA_PHOTO_XPSAMP:
			return SPCC_RELEASE_DR3;
		case LOCAL_GAIA_PHOTO_XPCTS:
			return SPCC_RELEASE_DR4;
		case LOCAL_GAIA_PHOTO_MIXED:
			return SPCC_RELEASE_DR3 | SPCC_RELEASE_DR4;
		default:
			return 0;
	}
}

int spcc_remote_catalogue_releases(void) {
	int releases = 0;
	if (spcc_remote_catalogue_status(CAT_REMOTE_GAIA_XPSAMP) != SPCC_REMOTE_UNAVAILABLE)
		releases |= SPCC_RELEASE_DR3;
	if (spcc_remote_catalogue_status(CAT_REMOTE_GAIA_XPCTS) != SPCC_REMOTE_UNAVAILABLE)
		releases |= SPCC_RELEASE_DR4;
	return releases;
}

siril_cat_index spcc_catalogue_for(gboolean local, int release) {
	int avail = local ? spcc_local_catalogue_releases() : spcc_remote_catalogue_releases();
	int wanted = release ? release & avail : avail;
	if (wanted & SPCC_RELEASE_DR4)	/* DR4 preferred when both are available */
		return local ? CAT_LOCAL_GAIA_XPCTS : CAT_REMOTE_GAIA_XPCTS;
	if (wanted & SPCC_RELEASE_DR3)
		return local ? CAT_LOCAL_GAIA_XPSAMP : CAT_REMOTE_GAIA_XPSAMP;
	return CAT_UNDEF;
}

/* Remote SPCC catalogue of release (SPCC_RELEASE_*, 0 for any, DR4 preferred
 * when both are available). Fetches the mirror list and probes the mirrors
 * synchronously if this session has not done it yet: do not call from the GUI
 * thread. Returns CAT_UNDEF, after logging, if no mirror serves it. */
siril_cat_index spcc_resolve_remote_catalogue(int release) {
#ifdef HAVE_LIBCURL
	siril_check_spcc_mirrors(TRUE, TRUE);
#endif
	spcc_ensure_mirrors_probed();
	siril_cat_index cat = spcc_catalogue_for(FALSE, release);
	if (cat == CAT_UNDEF) {
		const char *relname = release == SPCC_RELEASE_DR3 ? "Gaia DR3" : release == SPCC_RELEASE_DR4 ? "Gaia DR4" : "Gaia";
		siril_log_error(_("The remote %s photometric catalogue is not available from any SPCC mirror\n"), relname);
	}
	return cat;
}

int get_favourite_spccobject(GList *list, const gchar *favourite) {
	if (!list)
		return 0;

	GList *current = list;
	while (current != NULL) {
		spcc_object *haystack = current->data;
		if (haystack && g_strcmp0(haystack->name, favourite) == 0) {
			return g_list_position(list, current);  // Found a match, return the GList node
		}
		current = current->next;
	}
	return -1;  // No match found
}

int get_favourite_oscsensor(GList *list, const gchar *favourite) {
	if (!list)
		return 0;

	GList *current = list;
	while (current != NULL) {
		osc_sensor *haystack = current->data;
		if (g_strcmp0(haystack->channel[0].model, favourite) == 0) {
			return g_list_position(list, current);  // Found a match, return the GList node
		}
		current = current->next;
	}
	return -1;  // No match found
}
