#ifndef SRC_ALGOS_PHOTOMETRIC_CC_H_
#define SRC_ALGOS_PHOTOMETRIC_CC_H_

#include <glib.h>

#include "algos/astrometry_solver.h"
#include "core/processing.h"
#include "core/siril.h"

__inline __attribute__((always_inline)) int xisnanf(float x) { return x != x; }

typedef enum {
	CHANNEL_HIGHEST,
	CHANNEL_MIDDLE,
	CHANNEL_LOWEST
} normalization_channel;

/* What SPCC takes from its database */
typedef enum {
	SPCC_MONO_SENSOR,
	SPCC_FILTER_R,
	SPCC_FILTER_G,
	SPCC_FILTER_B,
	SPCC_OSC_SENSOR,
	SPCC_FILTER_OSC,
	SPCC_FILTER_LPF,
	SPCC_WHITE_REF,
	SPCC_NB_ENTRIES
} spcc_entry;

struct photometric_cc_data {
	destructor destroy_fn;		/* Must be first member */
	fits *fit;			// the image to process
	gboolean bg_auto;		// automatically select an area for bkg neutralization
	rectangle bg_area;		// the area for background if not bg_auto
	siril_catalogue *ref_stars;
	siril_cat_index catalog;		// catalog used for photometry
	limit_mag_mode mag_mode;	// automatically limit magnitude of the catalog
	double magnitude_arg;		// if not automatic, use this limit magnitude
	gboolean atmos_corr;		// whether to correct for wavelength dependent atmospheric effects
	double atmos_obs_height;	// observer height for atmosphere model
	double atmos_pressure;		// atmospheric pressure
	gboolean atmos_pressure_is_slp;	// is atmospheric pressure sea level pressure?
	int nb_stars;			// the number of stars in the array
	float fwhm;			// representative FWHM for stars
	float t0; // lower background tolerance, in sigma units
	float t1; // upper background tolerance, in sigma units
	gchar *datalink_path;	// to hold the datalink path for SPCC
	gboolean spcc;			// set if doing SPCC
	gboolean spcc_mono_sensor; // for SPCC
	gboolean is_dslr; // for SPCC
	int selected_sensor_osc; // for SPCC
	int selected_sensor_m; // for SPCC
	int selected_filter_osc; // for SPCC
	int selected_filter_r; // for SPCC
	int selected_filter_g; // for SPCC
	int selected_filter_b; // for SPCC
	int selected_filter_lpf; // for SPCC
	int selected_white_ref; // for SPCC
	/* The selected_* are positions in the sorted lists of the database, valid
	 * in this session only.  A history has the names (of an OSC sensor: the
	 * model), and the model if entries of the list have the same name. */
	gchar *entry_name[SPCC_NB_ENTRIES];
	gchar *entry_model[SPCC_NB_ENTRIES];
	gboolean do_plot; // for SPCC
	gboolean nb_mode; // for SPCC
	double nb_center[3]; // for SPCC
	double nb_bandwidth[3]; // for SPCC
	cmsCIExyYTRIPLE primaries; // used for SPCC source profile
	/* NDE (phase 4.5 Convention 3): the COMPUTED white-balance coefficients and
	 * background factors actually applied.  Stashed in photometric_cc() right
	 * before apply_photometric_color_correction (both PCC and SPCC paths) so
	 * replay applies them directly — the catalog/network/FWHM pipeline never
	 * runs at replay.  have_effective distinguishes a replay record (set by the
	 * deserializer) from a fresh apply. */
	gboolean have_effective;
	float eff_kw[3];
	float eff_bg[3];
	cmsHPROFILE new_profile;	// for an image without profile, set if the calibration succeeds
	/* v2 replay: eff_kw/eff_bg were present in the record and may be applied
	 * as a FALLBACK when the recompute cannot run (no embedded catalogue, no
	 * network).  Distinct from have_effective, which short-circuits the whole
	 * pipeline — a v2 record wants the pipeline, with these as the net. */
	gboolean have_fallback;
	/* replay: the preferences the stars were found and measured with */
	gboolean have_settings;
	star_finder_params star_conf;
	double aperture_factor, minval, maxval;
	int cmf;
	/* spcc command: catalog is the remote Gaia catalogue of spcc_release
	 * (SPCC_RELEASE_*, 0 for any), chosen by the worker thread because it may
	 * have to contact the mirrors */
	gboolean spcc_resolve_remote;
	int spcc_release;
};

int apply_photometric_color_correction(fits *fit, const float *kw, const float *bg);
int get_stats_coefficients(fits *fit, rectangle *area, float *bg, float t0, float t1);
int photometric_cc(struct photometric_cc_data *args);
void free_photometric_cc_data(void *p);
int photometric_cc_image_hook(struct generic_img_args *args, fits *fit, int threads);
gchar *photometric_cc_log_hook(gpointer p, log_hook_detail detail);
int get_favourite_spccobject(GList *list, const gchar *favourite);
int get_favourite_oscsensor(GList *list, const gchar *favourite);
int make_selection_around_a_star(cat_item *star, rectangle *area, fits *fit, struct phot_config *pset);

/* SPCC catalogue availability (defined in algos/photometric_cc.c) */
extern gchar **spcc_mirrors;		/* every listed mirror */
extern gchar **spcc_mirrors_desc;

#define SPCC_RELEASE_DR3 1
#define SPCC_RELEASE_DR4 2

/* spcc_remote_catalogue_status(): >= 0 is the fastest mirror's response time in ms */
#define SPCC_REMOTE_UNAVAILABLE (-1)
#define SPCC_REMOTE_UNKNOWN (-2)	/* mirrors not probed yet */

void initialize_spcc_mirrors(void);
/* Takes ownership of the NULL-terminated vectors and of releases, an array of
 * SPCC_RELEASE_* flags parallel to urls (0 = may serve either; NULL = all 0).
 * Invalidates the probe. */
void spcc_set_mirror_list(gchar **urls, gchar **descriptions, int *releases);
/* Blocking: checks every mirror for both catalogue kinds. Not in the GUI thread. */
void spcc_probe_mirrors(void);
void spcc_ensure_mirrors_probed(void);
gboolean spcc_mirrors_have_been_probed(void);
/* kind is CAT_REMOTE_GAIA_XPSAMP or CAT_REMOTE_GAIA_XPCTS */
int spcc_remote_catalogue_status(siril_cat_index kind);
gchar **spcc_get_kind_mirrors(siril_cat_index kind);
gchar *spcc_get_current_mirror(siril_cat_index kind);
void spcc_set_current_mirror(siril_cat_index kind, const gchar *mirror);
/* SPCC_RELEASE_* flags; cheap, non-blocking */
int spcc_local_catalogue_releases(void);
int spcc_remote_catalogue_releases(void);
/* Catalogue for a source and release (0 = any, DR4 preferred), or CAT_UNDEF */
siril_cat_index spcc_catalogue_for(gboolean local, int release);
/* Blocking: fetches the mirror list and probes the mirrors if not done yet in
 * this session. Not in the GUI thread. CAT_UNDEF (logged) if unavailable. */
siril_cat_index spcc_resolve_remote_catalogue(int release);

#endif /* SRC_GUI_PHOTOMETRIC_CC_H_ */
