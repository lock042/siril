#ifndef SRC_ALGOS_BACKGROUND_EXTRACTION_H_
#define SRC_ALGOS_BACKGROUND_EXTRACTION_H_

#include "core/siril.h"

/* ORDER OF POLYNOMES */
typedef enum {
	BACKGROUND_POLY_1,
	BACKGROUND_POLY_2,
	BACKGROUND_POLY_3,
	BACKGROUND_POLY_4,
} poly_order;

typedef enum {
	BACKGROUND_CORRECTION_SUBTRACT,
	BACKGROUND_CORRECTION_DIVIDE
} background_correction;

typedef enum {
	BACKGROUND_INTER_RBF = 0,
	BACKGROUND_INTER_POLY = 1,
} background_interpolation;

/* How the background model is built: from placed samples (the classic,
 * sample-based extraction) or automatically, sample-free, on every pixel that
 * survives an iterative robust rejection (AutoGradientRemoval). */
typedef enum {
	BACKGROUND_METHOD_SAMPLES = 0,
	BACKGROUND_METHOD_AUTO = 1,
} background_method;

/* Parameters of the automatic (sample-free) model. Only the correction mode
 * (subtract/divide) is shared with the sample-based method. */
struct autograd_data {
	double scale;             /* relative model scale (1-10), higher = smoother */
	double smoothness;        /* extra regularisation of the final model */
	gboolean protect;         /* structure protection on/off */
	double protect_threshold; /* brightness above model treated as a structure */
	double protect_amount;    /* how far the protection mask grows */
	gboolean simplified;      /* fit a stiff polynomial first and remove it, before the multiscale model */
	int degree;               /* polynomial degree of that first model */
	int downsample;           /* internal working scale factor (1, 2, 4, 8) */
};

struct background_data {
	destructor destroy_fn;  /* Must be first member */
	background_method method;
	int nb_of_samples;
	double tolerance;
	background_correction correction;
	background_interpolation interpolation_method;
	poly_order degree;
	double smoothing;
	int threads;
	gboolean dither;
	guint32 dither_seed;	/* of a single image; recorded so that a replay adds the same */
	fits *fit;
	gboolean from_ui;
	sequence *seq;
	char *seqEntry;
	gboolean is_cfa;
	gboolean randomize;    /* use random dark-area sampling instead of grid */
	gboolean grad_descent; /* optimize each sample position to a local dark minimum */
	double border_value;        /* >0: exclude a border strip from sample placement */
	gboolean border_is_percent; /* TRUE = border_value is % of image dimension; FALSE = pixels */
	struct autograd_data autograd; /* parameters of the BACKGROUND_METHOD_AUTO model */
	/* Effective sample positions ("x,y:x,y..."), stashed by the single-image
	 * hook just before its command-path (!from_ui) cleanup frees
	 * com.grad_samples — the worker's NDE capture serializes AFTER the hook
	 * returns, so without this the command path would record no samples.
	 * Owned; freed in free_background_data. */
	gchar *effective_samples;
};

#define SAMPLE_SIZE 25		// must be odd to compute a radius

typedef struct sample {
	double median[3]; // median of each channel of the sample (if color)
	double mean; // mean of the 3 channel of the sample (if color)
	double min, max;
	size_t size;
	point position;
	gboolean valid;
} background_sample;

int get_background_sample_radius();
void free_background_sample_list(GSList *list);
GSList *generate_samples(fits *fit, int nb_per_line, double tolerance, int size, gboolean grad_descent, const char **error, threading_type threads, const rectangle *bbox);
GSList* add_background_sample(GSList *list, fits *fit, point pt, gboolean grad_descent);
GSList *add_background_samples(GSList *orig, fits *fit, GSList *pts);
GSList* remove_background_sample(GSList *orig, fits *fit, point pt);
int generate_background_samples(int nb_of_samples, double tolerance, gboolean randomize, gboolean grad_descent, const rectangle *override_bbox);
/* dead code — no call sites; superseded by remove_gradient_image_hook:
gpointer remove_gradient_from_image(gpointer p);
gpointer remove_gradient_from_cfa_image(gpointer p); */
void apply_background_extraction_to_sequence(struct background_data *background_args);
void free_background_data(void *p);
int remove_gradient_image_hook(struct generic_img_args *gargs, fits *fit, int threads);
gchar *remove_gradient_log_hook(gpointer p, log_hook_detail detail);

gboolean background_sample_is_valid(background_sample *sample);
gdouble background_sample_get_size(background_sample *sample);
point background_sample_get_position(background_sample *sample);
void sample_mutex_lock();
void sample_mutex_unlock();
void apply_background_cancel();
/* The background that the dialog has computed is not that of the image any more */
void background_image_changed(void);
/* Show the computed background again after it was taken out of the image */
void background_show_again(void);

/* Open the dialog in amend mode for history record @record_id
 * (nde_editors registry, convergence C5). */
gboolean bge_open_amend(gint64 record_id);

#endif /* SRC_ALGOS_BACKGROUND_EXTRACTION_H_ */
