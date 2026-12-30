#ifndef _REGISTRATION_H_
#define _REGISTRATION_H_

#include "algos/star_finder.h"
#include "core/processing.h"
#include "core/siril.h"
#include "registration/distorsion.h"

#ifdef __cplusplus
extern "C" {
#endif

struct registration_args;
typedef int (*registration_function)(struct registration_args *);

typedef enum {
	REQUIRES_NO_SELECTION,	// selection is not used
	REQUIRES_ANY_SELECTION,		// selection can be of any size and shape
	REQUIRES_SQUARED_SELECTION	// selection needs to be square-shaped
} selection_type;

typedef enum {
	REGTYPE_DEEPSKY, REGTYPE_PLANETARY, REGTYPE_APPLY
} registration_type;

typedef enum {
	REG_UNDEF = -1,
	REG_GLOBAL,
	REG_3STARS,
	REG_DFT,
	REG_KOMBAT,
	REG_COMET,
	REG_APPLY,
	REG_MPP,
	REG_2PASS, /* kept at the end: see comment by reg_methods[REG_2PASS] in gui/registration.c */
	NUMBER_OF_METHODS
} regmethod_index;

typedef enum {
	PLANETARY_FULLDISK, PLANETARY_SURFACE
} planetary_type;


typedef enum {
	UNDEFINED_TRANSFORMATION = -3,
	NULL_TRANSFORMATION = -2,
	IDENTITY_TRANSFORMATION = -1,
	SHIFT_TRANSFORMATION,
	SIMILARITY_TRANSFORMATION,
	AFFINE_TRANSFORMATION,
	HOMOGRAPHY_TRANSFORMATION
} transformation_type;

typedef enum {
	FRAMING_CURRENT,
	FRAMING_MAX,
	FRAMING_MIN,
	FRAMING_COG,
} framing_type;

/* used to register a registration method */
struct registration_method {
	const char *name;
	registration_function method_ptr;
	selection_type sel;
	registration_type type;
};

/* used to draw framing in image_display */
typedef struct {
	point pt[4];
} regframe;

/* used to define rotation matrices*/
typedef enum {
	ROTX,
	ROTY,
	ROTZ
} rotation_type;

/* same as rectangle but avoids conflicts with rectangle defined in opencv namespace */
typedef struct {
	int x, y, w, h;
} framing_roi;


/**** star alignment (global and 3-star) registration ****/

struct star_align_data {
	struct registration_args *regargs;
	regdata *current_regdata;
	psf_star **refstars;
	int fitted_stars;
	BYTE *success;
	point ref;
};

typedef struct {
	Homography Htransf;
	Homography Hshift;
	framing_roi roi_out;
	double total_Mpix; //total Mpix of the registered sequence
} framing_data;

/* arguments passed to registration functions */
struct registration_args {
	registration_function func;	// the registration function
	sequence *seq;			// the sequence to register
	gboolean bayer;			// whether we are dealing with a Bayer pattern
	int reference_image;		// reference image index
	struct seq_filter_config filters; // parsed image filters (.filter_included always used)
	int layer;			// layer of images on which the registration is computed
	int retval;			// retval of func
	gboolean run_in_thread;		// true if the registration was run in a thread
	gboolean follow_star;		// follow star position between frames
	gboolean matchSelection;	// Match stars found in the seleciton of reference image
	rectangle selection;		// the selection rectangle
	const pointi *frame_pos;	// NULL, or where the top left corner of each frame of an internal
					// sequence is; the selection is then in the same coordinates (DFT and KOMBAT)
	struct starfinder_data *sfargs;		// star finder configuration for global/2pass
	int min_pairs;			// Minimum number of star pairs for success
	int max_stars_candidates;	// Max candidates after psf fitting for global reg
	transformation_type type;	// Use affine transform  or homography
	float percent_moved;		// for KOMBAT algorithm
	pointf velocity;			// for comet algorithm
	GDateTime *reference_date; 	// for comet algorithm
	gboolean two_pass;		// use the two-pass computation to find a good ref image
	seq_image_filter filtering_criterion; // the filter, (seqapplyreg only)
	double filtering_parameter;	// and its parameter (seqapplyreg only)
	gboolean no_starlist;		// disable star list creation (2pass only)
	float output_scale;		// scaling factor
	disto_source undistort;		// type of undistortion to apply
	disto_params distoparam;		// type of undistortion to apply
	disto_data *disto;			// undistortion information
	struct wcsprm* WCSDATA;		// wcs structs for the whole sequence (for seqapplyreg with astrometric solution) 
	struct driz_args_t *driz;	// drizzle-specific data
	framing_type framing;		// used by seqapplyreg to determine framing
	framing_data framingd;	// precomputed framing data

	opencv_interpolation interpolation; // type of rotation interpolation
	gboolean clamp;				// should Bicubic and Lanczos4 interpolation be clamped?
	double clamping_factor;		// used to set amount of interpolation clamping

	/* data for generated sequence, for star alignment/mosaic registration */
	gboolean no_output;		// write transformation to .seq
	int new_total;                  // remaining images after registration
	imgdata *imgparam;		// imgparam for the new sequence
	regdata *regparam;		// regparam for the new sequence
	char *prefix;		// prefix of the created sequence if any
	gboolean load_new_sequence;	// load the new sequence if success
	struct wcsprm* wcsref;	// wcslib struct of the reference image, to recompute values for registered images
	gchar *new_seq_name;

	/* REG_MPP only: per-call config overrides. NULL → use defaults
	 * (mpp_config_defaults). Owned by the caller; freed by register_thread_func
	 * after the registration completes. Forward-declared as void* to avoid
	 * pulling mpp_config.h (and its mpp.h) into every translation unit that
	 * touches registration_args. The actual type is struct mpp_config (see
	 * src/registration/mpp/mpp_config.h). */
	void *mpp_cfg;
	/* REG_MPP only: if TRUE, register_mpp runs Stage A only (rank + global
	 * align + AP placement) and surfaces per-frame quality via regdata. It
	 * does NOT run Stage B and does NOT write the .mpp sidecar — meant for
	 * the "Analyze" button workflow where the user wants to see the rank
	 * before committing to the heavier per-AP shift compute. The run is
	 * installed in com.mpp_run on success (see mpp_set_cached_run). */
	gboolean mpp_stage_a_only;
	gchar *external_ref_path;	// path to external reference image (global reg only)
	gboolean use_external_ref;	// TRUE: all sequence images aligned to external ref
	unsigned int external_ref_rx, external_ref_ry; // dimensions of the external reference image (for global/apply reg only)
	float ext_ref_req_scale;	// > 0: requested output_scale, not applied as output is on the external ref grid
	point ext_ref_pixel_size;	// XPIXSZ/YPIXSZ of the external ref, used when ext_ref_req_scale > 0
	disto_data *disto_ext;			// undistortion information for an external reference
};

struct registration_method *new_reg_method(const char *name, registration_function f,
		selection_type s, registration_type t); // for compositing
int register_shift_dft(struct registration_args *args); // REG_DFT
int register_shift_fwhm(struct registration_args *args);
int register_star_alignment(struct registration_args *args); // REG_GLOBAL
int register_multi_step_global(struct registration_args *regargs); // REG_2PASS
int register_comet(struct registration_args *regargs); // REG_COMET
int register_3stars(struct registration_args *regargs); // REG_3STARS
int register_apply_reg(struct registration_args *regargs); // REG_APPLY
int register_kombat(struct registration_args *args); // REG_KOMBAT
int register_mpp(struct registration_args *regargs); // REG_MPP (defined in registration/mpp.cpp)
int register_manual(struct registration_args *regargs); // defined in compositing/compositing.c

// comet specific calcs
pointf compute_velocity(GDateTime *t1, GDateTime *t2, point d1, point d2);
int get_comet_shift(GDateTime *ref, GDateTime *img, pointf px_per_hour, pointf *reg);

void compute_fitting_selection(rectangle *area, int hsteps, int vsteps, int preserve_square);
void registration_area_from_selection(const rectangle *selection, selection_type sel, rectangle *area);
void get_the_registration_area(struct registration_args *regargs, const struct registration_method *method); // for compositing
gpointer register_thread_func(gpointer p);

// getters - checkers
int get_registration_layer(const sequence *seq);
int seq_has_any_regdata(const sequence *seq); // same as get_registration_layer but does not rely on GUI for com.seq
gboolean seq_has_any_distortion(const sequence *seq);
void guess_transform_from_seq(sequence *seq, int layer,
		transformation_type *min, transformation_type *max, gboolean excludenull);
transformation_type guess_transform_from_H(Homography H);
gboolean layer_has_registration(const sequence *seq, int layer);
gboolean layer_has_usable_registration(sequence *seq, int layer);
gboolean layer_has_distortion(const sequence *seq, int layer);
int get_first_selected(sequence *seq);

// preparation required by more than one reg method
regdata *registration_get_current_regdata(struct registration_args *regargs);
int registration_prepare_results(struct generic_seq_args *args);
void create_output_sequence_for_registration(struct registration_args *args, int refindex);
int initialize_drizzle_params(struct generic_seq_args *args, struct registration_args *regargs);
int apply_reg_compute_mem_consumption(struct generic_seq_args *args, unsigned int *total_required_per_image_MB, unsigned int *required_per_dst_image_MB, unsigned int *max_mem_MB);

// image hooks required by more than one reg method
int star_align_image_hook(struct generic_seq_args *args, int out_index, int in_index, fits *fit, rectangle *_, int threads);
int apply_reg_image_hook(struct generic_seq_args *args, int out_index, int in_index, fits *fit, rectangle *_, int threads);
gint64 compute_registration_size_hook(struct generic_seq_args *args, int nb_frames);

const char *describe_transformation_type(transformation_type type);

// Homography-related functions
void selection_H_transform(rectangle *selection, Homography Href, Homography Himg);
void translation_from_H(Homography H, double *dx, double *dy);
struct s_star;
void compute_psf_terms(psf_star **stars, psf_star **ref_stars, struct s_star *match, struct s_star *match_ref,
		double noise, float *psf_flux, float *psf_mean_flux);
/* PSF signal weight or PSF SNR from the PSF terms of the registration */
static inline double psf_weight(double psf_flux, double psf_mean_flux, gboolean signal_weight) {
	return signal_weight ? psf_flux * psf_mean_flux : psf_flux * psf_flux;
}
double psf_weight_mean(const sequence *seq, int layer, gboolean signal_weight);
/* PSF weight of an image relative to the mean given by psf_weight_mean() */
static inline double relative_psf_weight(const regdata *reg, gboolean signal_weight, double mean) {
	return mean > 0. ? psf_weight(reg->psf_flux, reg->psf_mean_flux, signal_weight) / mean : 0.;
}
Homography H_from_translation(double dx, double dy);
void SetNullH(Homography *H);
void compute_roi(Homography *H, int rx, int ry, framing_roi *roi);

//astrometry-related functions
int collect_sequence_astrometry(struct registration_args *regargs, int *included);
int compute_Hs_from_astrometry(sequence *seq, int *included, int ref_index, struct wcsprm *WCSDATA, framing_type framing, int layer, Homography *Hout, struct wcsprm **prmout);

//image shift
int shift_fit_from_reg(fits *fit, Homography H);

int minidx(const float *arr, const gboolean *mask, int nb, float *val);

gboolean check_before_applyreg(struct registration_args *regargs);
void snap_output_to_external_ref(struct registration_args *regargs, const fits *ext_fit);

#ifdef __cplusplus
}
#endif
#endif
