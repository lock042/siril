#ifndef _GHT_H_
#define _GHT_H_

#define STRETCH_PAYNE_NORMAL 0
#define STRETCH_PAYNE_INVERSE 1
#define STRETCH_ASINH 2
#define STRETCH_INVASINH 3
#define STRETCH_LINEAR 4

#define COL_INDEP 0
#define COL_HUMANLUM 1
#define COL_EVENLUM 2
#define COL_SAT 3

#include "core/siril.h"

typedef struct ght_params {
	float B, D, LP, SP, HP, BP;
	int stretchtype, payne_colourstretchmodel;
	gboolean do_red, do_green, do_blue;
	clip_mode_t clip_mode;
} ght_params;

typedef struct ght_compute_params {
	float qlp, q0, qwp, q1, q, b1, a1, a2, b2, c2, d2, e2, a3, b3, c3, d3, e3, a4, b4, LPT, SPT, HPT;
} ght_compute_params;

int GHTsetup(ght_compute_params* compute_params, float B, float D, float LP, float SP, float HP, int stretchtype);
float GHT(float in, float B, float D, float LP, float SP, float HP, float BP, int stretchtype, const ght_compute_params *c);
float GHTp(float in, const ght_params *params, const ght_compute_params *compute_params);
void apply_linked_ght_to_fits(fits *from, fits *to, ght_params *params, gboolean multithreaded);
void apply_sat_ght_to_fits(fits *fit, ght_params *params, gboolean multithreaded);
void apply_linked_ght_to_fbuf_indep(float* in, float* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded);
void apply_linked_ght_to_Wbuf_indep(WORD* in, WORD* out, size_t layersize, size_t nchans, ght_params *params, gboolean multithreaded);
void apply_ght_to_fits_channel(fits *from, fits *to, int channel, ght_params *params, gboolean multithreaded);

/* Forward declaration so the parameter tag has file scope. */
struct ght_data;
/* Sequence-level application — called from command.c and gui/histogram.c */
void apply_ght_to_sequence(struct ght_data *ght_args);

/* GHT data lifecycle */
struct ght_data *create_ght_data(void);
void destroy_ght_data(void *args);

/* Processing hooks — called via generic_image_worker */
struct generic_img_args; /* forward decl to avoid including processing.h here */
int ght_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
gchar *ght_log_hook(gpointer p, log_hook_detail detail);
gchar *generate_ght_log_message(const ght_params *params);

/*
 * Processing data structure for GHT operations.  Defined here (not in
 * gui/histogram.h) so that non-GTK translation units can allocate and free it
 * without pulling in GTK headers.
 */
struct ght_data {
	void (*destroy_fn)(void *args); /* destructor — first member */
	fits *fit;
	sequence *seq;
	struct ght_params *params_ght;
	char *seqEntry;
	gboolean auto_display_compensation;
	gboolean is_preview;
	/* SP was calculated from the image (autoghs -linked); a replay does it
	 * again, from the image that it has then. */
	gboolean automatic;
	float shadows_clipping;
};

/* The symmetry point of autoghs for all channels of @fit, FALSE on failure */
gboolean autoghs_linked_SP(fits *fit, float shadows_clipping, float lp, float hp, float *SP);
/* the symmetry point has to be between the protection limits */
float autoghs_limit_SP(float SP, float lp, float hp);

#endif
