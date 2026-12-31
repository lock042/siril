#ifndef _MTF_H_
#define _MTF_H_

#include "core/siril.h"

struct mtf_params {
	float midtones, shadows, highlights;
	gboolean do_red, do_green, do_blue;
};

/* Auto-stretch parameters */
#define AS_DEFAULT_SHADOWS_CLIPPING -2.80f /* Shadows clipping point measured in sigma units from the main histogram peak */
#define AS_DEFAULT_TARGET_BACKGROUND 0.25f /* final "luminance" of the image for autostretch in the [0,1] range */

float MTF_pseudoinverse(float y, struct mtf_params);
float MTF(float x, float m, float lo, float hi);
float MTFp(float x, struct mtf_params params);

void apply_linked_pseudoinverse_mtf_to_fits(fits *from, fits *to, struct mtf_params params, gboolean multithreaded);
void apply_unlinked_pseudoinverse_mtf_to_fits(fits *from, fits *to, struct mtf_params *params, gboolean multithreaded);
void apply_linked_mtf_to_fits(fits *from, fits *to, struct mtf_params params, gboolean multithreaded);
/* These return 0, or give the default parameters and return one of the following: */
enum { MTF_NO_VALUES = -1,	/* a channel is black */
	MTF_NO_MEMORY = -2 };	/* the parameters are not those of the image */
int find_linked_midtones_balance(fits *fit, float shadows_clipping, float target_bg, struct mtf_params *result);
int find_linked_midtones_balance_default(fits *fit, struct mtf_params *result); // with default args

void apply_unlinked_mtf_to_fits(fits *from, fits *to, struct mtf_params *params);
int find_unlinked_midtones_balance(fits *fit, float shadows_clipping, float target_bg, struct mtf_params *results);
/* The same, linked or not, for what is only displayed: the image is measured in a
 * single pass, unless its statistics are known already.  They are not added to
 * the image. */
int find_midtones_balance_for_display(fits *fit, gboolean linked, float shadows_clipping,
		float target_bg, struct mtf_params *results);
int find_unlinked_midtones_balance_default(fits *fit, struct mtf_params *results);

/* Forward declaration so the parameter tag has file scope. */
struct mtf_data;
/* Sequence-level application — called from command.c and gui/histogram.c */
void apply_mtf_to_sequence(struct mtf_data *mtf_args);

/* MTF data lifecycle */
struct mtf_data *create_mtf_data(void);
void destroy_mtf_data(void *args);

/* Processing hooks — called via generic_image_worker */
struct generic_img_args; /* forward decl to avoid including processing.h here */
int mtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
int invmtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
gchar *mtf_log_hook(gpointer p, log_hook_detail detail);
gchar *invmtf_log_hook(gpointer p, log_hook_detail detail);
gchar *generate_mtf_log_message(const struct mtf_data *data, log_hook_detail detail);

/*
 * Processing data structure for MTF operations.  Defined here (not in
 * gui/histogram.h) so that non-GTK translation units can allocate and free it
 * without pulling in GTK headers.
 */
struct mtf_data {
	void (*destroy_fn)(void *args); /* destructor — first member */
	fits *fit;
	sequence *seq;
	gboolean linked;
	struct mtf_params params;
	struct mtf_params uparams[3]; /* for unlinked stretch */
	char *seqEntry;
	gboolean auto_display_compensation;
	gboolean is_preview;
	/* The values are those of an automatic stretch of the image; a replay
	 * calculates them again, from the image that it has then. */
	gboolean automatic;
	float shadows_clipping, target_bg;
};

/* Calculate the values of an automatic stretch from @fit */
/* Not zero: there is no memory for it */
int mtf_calculate_automatic(struct mtf_data *data, fits *fit);

#endif
