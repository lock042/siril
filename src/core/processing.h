#ifndef _PROCESSING_H_
#define _PROCESSING_H_

#include "core/processing_thread.h"
#include "core/sequence_filtering.h"
#include "io/fits_sequence.h" // for fitseq
#include "io/ser.h" // for struct ser_struct

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \file processing.h
 * \brief Manages background computation and parallel image processing.
 *
 * Siril executes with several threads:
 * - the 'main thread', as called by GTK+, is managed by the GApplication, and
 *   only managed in our code with callbacks: siril_app_startup,
 *   siril_app_activate and all widgets callbacks like button clicks.
 *   All GTK+ calls that write data, like setting a label, must be done in this
 *   thread. Other threads can request an update in this thread by using the
 *   'idle functions', called when the main thread is idle, with the function
 *   gdk_threads_add_idle(), or siril_add_idle() which only calls it when
 *   appropriate
 * - the processing thread, as we call it, is defined in the global structure
 *   com.thread, and executes long operations, to avoid blocking the main thread.
 *   It is managed in processing.c which provides functions to start something
 *   in it, wait for the end of its execution, and so on.
 * - the script thread, defined in com.script_thread. It's the thread that
 *   reads a script and starts the execution of its commands. The commands can
 *   in turn use the processing thread.
 * - other working threads that decompose what the processing thread is doing,
 *   to accelerate the computation. In general, as done in the generic sequence
 *   processing (see below), images of a sequence are processed in parallel by
 *   these threads. Since version 1.1, there can also be parallel channel
 *   processing and parallel subchannel (region) processing.
 *
 * The generic sequence processing is a way to run algorithms on a sequence
 * while not having to deal with image filtering from the sequence, image
 * reading and writing, progress reporting, memory and threading management,
 * and others. It is generic, meaning that it can be used in most cases by
 * filling the generic_seq_args sequence, consisting of settings and functions,
 * the hooks, that are called on particular occasions such as initialization or
 * image processing.
 */

/** Main structure of the generic function */
struct generic_seq_args {
	/** sequence that will be processed */
	sequence *seq;
	/** read images as float data in all cases */
	gboolean force_float;

	/** process a partial image read from area instead of full-frame reading */
	gboolean partial_image;
	/** area of the partial image */
	rectangle area;
	/** in case of partial image reading, only one layer is read too */
	int layer_for_partial;
	/** in case of partial, we may use registration data to move the area */
	gboolean regdata_for_partial;
	/** flag to get photometry data */
	gboolean get_photometry_data_for_partial;

	/** filtering the images from the sequence, maybe we don't want them all */
	seq_image_filter filtering_criterion;
	/** filtering parameter */
	double filtering_parameter;
	/** if already known, the number of images after filtering, for smoother
	 *  progress report. < 1 is unknown */
	int nb_filtered_images;

	/** function called to compute the required disk size if has_output */
	gint64 (*compute_size_hook)(struct generic_seq_args *, int);
	/** function called to compute how many images fit in memory in parallel */
	int (*compute_mem_limits_hook)(struct generic_seq_args *, gboolean);
	/** function called before iterating through the sequence */
	int (*prepare_hook)(struct generic_seq_args *);
	/** function called before reading an image to check that it needs to be loaded */
	gboolean (*image_read_hook)(struct generic_seq_args *, int);
	/** function called for each image with image index in sequence, number
	 *  of image currently processed and the image, area if partial */
	int (*image_hook)(struct generic_seq_args *, int, int, fits *, rectangle *, int);
	/** saving the processed image, the one passed to the image_hook, so
	 *  in-place editing, if the image_hook succeeded. Only used if
	 *  has_output, set to NULL to get default behaviour */
	int (*save_hook)(struct generic_seq_args *, int, int, fits *);
	/** function called after iterating through the sequence, or on
	 *  clean-up, even in case of error */
	int (*finalize_hook)(struct generic_seq_args *);
	/** idle function to register at the end, if not already_in_a_thread and
	 *  not when the generic function is used from a script. If NULL, the
	 *  default idle function that stops the thread is used.
	 *  Return false for single execution. It should free its argument. */
	GSourceFunc idle_function;
	/** retval, useful for the idle_function, set by the worker */
	int retval;

	/** if false, ignore image_hook errors, unselect failing image from the
	 *  sequence and continue processing other images */
	gboolean stop_on_error;

	/** string description for progress and logs */
	const char *description;

	/** some processing may create a new image sequence */
	gboolean has_output;
	/** the type of the created sequence, for disk space checks only */
	data_type output_type;
	/** size ratio of output images for memory evaluation */
	double upscale_ratio;
	/** output files: prefix for the new sequence and automatic loading */
	char *new_seq_prefix;
	/** flag to load or not a new sequence */
	gboolean load_new_sequence;
	/** flag to force output to be SER file */
	gboolean force_ser_output;
	/** new output SER if seq->type == SEQ_SER or force_ser_output (internal) */
	struct ser_struct *new_ser;
	/** flag to force output to be FITS sequence file */
	gboolean force_fitseq_output;
	/** new output SER if seq->type == SEQ_FITSEQ or force_fitseq_output (internal) */
	fitseq *new_fitseq;

	/** user data: pointer to operation-specific data. It is managed by the
	 * caller and by convention should be freed in the finalize hook */
	void *user;

	/** if the generic sequence processing is run from an existing thread,
	 *  meaning not started directly within the start_in_new_thread() call,
	 *  the idle function is not executed.
	 *  Otherwise, if GUI is active, the provided or a generic idle function
	 *  is excuted, if not, generic clean-up code is run: it frees this
	 *  structure and closes the sequence. */
	gboolean already_in_a_thread;
	/** activate parallel execution */
	gboolean parallel;
	/** number of threads to run in parallel - defaults to com.max_thread */
	int max_parallel_images;
#ifdef _OPENMP
	/** for in-hook synchronization (internal init, public use) */
	omp_lock_t lock;
#endif
};

/* The following structs are for multi-output sequences */
struct multi_output_data {
	sequence *seq; // don't free, this is a reference and should be freed in the generic_seq_args
	int n;
	char *seqEntry; // don't free, this is a reference and should be freed in the operation-specific args
	int new_seq_index; // if a new sequence is to be loaded on completion,
					   // which one? Defaults to 0 if the struct is made with calloc()
	gchar **prefixes; // this is freed in free_multi_args()
	struct ser_struct **new_ser; // this is freed in
	fitseq **new_fitseq; // this is freed in
	GList *processed_images;
	gpointer user_data; // generic pointer to store operation-specific data
						// this must be freed by the function-specific caller
};

struct _multi_split {
	int index;
	fits **images;
};

struct op_descriptor; // core/op_descriptor.h — per-op invariants, filled into args by the worker

struct generic_img_args {
	fits *fit; // input image to be processed
	/* When set, the worker fills image_hook/log_hook/description/mem_ratio from
	 * this descriptor (op_descriptor_fill_img_args()).  NULL for un-migrated
	 * sites, which populate those fields directly as before. */
	const struct op_descriptor *op;
	float mem_ratio; 	// peak memory requirement as multiple of image size
	/** function called to process the image
	 *  Returns 0 on success, non-zero on error */
	int (*image_hook)(struct generic_img_args *, fits *, int);
	gchar* (*log_hook)(gpointer, log_hook_detail); // log hook
	GSourceFunc idle_function; // idle function. Should be NULL when calling from command.c
	int retval; // retval, useful for the idle_function, set by the worker
	const char *description; // terse string description for progress messages
	gboolean verbose; // enable verbose logging
	/* Command requires gfit update: this should only be set in command.c
	 * (when called from the GUI gfit updates should be done in an idle) */
	gboolean command; // Marks this as a command (ie run from command.c) as opposed to a GUI operation
	gboolean command_updates_gfit; // This command needs to update gfit
	/** user data: pointer to operation-specific data. It is managed by the
	 * caller and by convention MUST have a destructor as its
	 first member, which is called in free_generic_img_args()
	 */

	gpointer user;
	/* Number of threads the operation may use. Leave it at 0 (as a calloc'd
	 * struct does) to mean "the whole machine": generic_image_worker fills it
	 * in with com.max_thread. Set it explicitly only to ask for fewer, e.g.
	 * for an operation that does not scale or that is already parallel
	 * elsewhere. Hooks receive this value and must not read com.max_thread
	 * themselves, or a caller asking for fewer threads gets ignored. */
	int max_threads;
	gboolean for_preview; // if TRUE, this is a preview operation and should not save undo
	/* Region preview — set BY THE WORKER, not by the caller.  When an active
	 * ROI, a preview run and an OP_ROI_CAPABLE descriptor coincide, the worker
	 * crops roi_rect out of the pre-op image and hands the hook that crop
	 * instead of the whole image; it pastes the result back afterwards.  Hooks
	 * only need these if they must know WHERE their input sits in the image
	 * (wavelets reconstructs from a full-image transform).  roi_rect is in the
	 * processed image's own DISPLAY (top-down) coordinates. */
	gboolean for_roi;
	rectangle roi_rect;
	/* if TRUE, generic_image_worker does not create an undo state; provision
	 * of an undo state (if any) is left to the caller. Two use cases:
	 *  - operations that handle their own undo (e.g. stretches, which need to
	 *    handle the "revert ICC if no stretch applied" issue);
	 *  - measurement-only commands that don't modify the image (bgnoise, bg,
	 *    stat, entropy, cdg), for which an undo state would be meaningless. */
	gboolean skip_generic_undo;
	/* With skip_generic_undo, for a dialog whose Apply is more than one step.  Called
	 * in this thread when the hook has succeeded, before the image is changed, to
	 * store what is needed to record it, with fit locked for reading: FALSE if there
	 * is no space, nothing is changed then.  And when the image is changed, to record
	 * it.  NULL if not needed. */
	gboolean (*store_hook)(struct generic_img_args *, const fits *result);
	void (*record_hook)(struct generic_img_args *);
	/* The result is only shown, as a preview is, until the dialog commits it */
	gboolean uncommitted;
	/* fit is a working copy of the caller, who may hold gfit's lock: the display
	 * is left alone */
	gboolean not_shown;
	gboolean mask_aware; // Whether the operation is mask-aware or not
	gboolean has_mask;   // Captured from fit->mask before writer unlock; used by end_generic_image_update_gfit
	/* When TRUE, this op resizes / rotates / mirrors the layer fit, so when
	 * a FLIS is loaded the worker routes the undo entry through
	 * undo_save_flis_layer_full (which captures pixels + pmask + lmask + props
	 * for the active layer together) instead of the plain undo_save_state.
	 * Each geometry image_hook is responsible for evolving the layer's
	 * position and mask through the pointers below. */
	gboolean geometry_changing;
	/* The rest of a FLIS layer's geometry: a geometry hook changes the pixels
	 * of a private fits, and these are the private position and layer mask
	 * that must change with them, INSTEAD of the live layer's.
	 *  - generic_image_worker points them at copies taken when the job starts
	 *    and installs the result together with the pixels.
	 *  - The NDE replay driver (graph step 5) carries the position alongside
	 *    its scratch fits, because a layer's replay value is pixels plus its
	 *    position on the canvas.  It has no mask to evolve: layer masks are
	 *    items with a history of their own.
	 * NULL when there is no layer.  *layer_lmask may become NULL if the mask
	 * could not be transformed. */
	gint *layer_pos_x;
	gint *layer_pos_y;
	struct _layermask_t **layer_lmask;
	/* NDE replay invocation (nde-phase2-3-plan.md P2.A).  The replay driver
	 * calls generic_image_worker() DIRECTLY from inside its own processing
	 * job, applying one record to a PRIVATE fits (never gfit — asserted).
	 * With this flag the worker suppresses progress, per-op logging,
	 * notify_gfit_data_modified and the whole completion tail: it schedules
	 * no idle, never calls stop_processing_thread, frees nothing — the
	 * driver owns args — and just returns the hook's retval.  Undo, NDE
	 * capture, HISTORY and display bookkeeping are already skipped by the
	 * non-swap path.  The memory check stays active. */
	gboolean nde_replay;
};

struct generic_mask_args {
	fits *fit; // input image to be processed
	/* When set, the worker fills mask_hook/log_hook/description/mem_ratio from
	 * this descriptor (op_descriptor_fill_mask_args()). */
	const struct op_descriptor *op;
	float mem_ratio; 	// peak memory requirement as multiple of image size
	/** function called to process the image
	 *  Returns 0 on success, non-zero on error */
	int (*mask_hook)(struct generic_mask_args *);
	gchar* (*log_hook)(gpointer, log_hook_detail); // log hook
	GSourceFunc idle_function; // idle function. Should be NULL when calling from command.c
	int retval; // retval, useful for the idle_function, set by the worker
	const char *description; // terse string description for progress messages
	gboolean verbose; // enable verbose logging
	/* Command requires gfit update: this should only be set in command.c
	 * (when called from the GUI gfit updates should be done in an idle) */
	gboolean command; // Marks this as a command (ie run from command.c) as opposed to a GUI operation
	/** user data: pointer to operation-specific data. It is managed by the
	 * caller and by convention MUST have a destructor as its
	 first member, which is called in free_generic_img_args() */
	gpointer user;
	gboolean mask_creation; // states if this is a mask creation operation (mask is active on completion if TRUE)
	int max_threads; // as above: 0 means com.max_thread
	/* FLIS lmask routing: when non-zero the mask produced by mask_hook is
	 * moved from args->fit->mask onto the layer with this stable item_id
	 * (set via flis_layer_set_lmask) instead of being left as gfit's
	 * processing mask.  Validated against the target layer's pixel
	 * dimensions in generic_mask_worker.  0 = no routing (default). */
	gint target_layer_id;
};

void free_generic_img_args(struct generic_img_args *args);
/* Free an op's params struct through the destructor-first convention above:
 * calls its destroy_fn, or plain-frees it when that is NULL.  NULL is a no-op.
 * Anything that owns an `args->user` frees it with this — the workers, and the
 * replay engine when it deserializes a record's params to try them out. */
void destroy_any_args(void *obj);
/* Blend @fit's processing mask result back over @orig's pixels, in place in
 * @fit: the exact operation generic_image_worker performs for a mask_aware
 * job.  Exported for the dialogs that apply an op synchronously outside the
 * worker (the curves stage stack) and must reproduce the same masked result.
 * No-op when @fit carries no mask data. */
void blend_fits_with_mask(fits *fit, fits *orig);
void free_generic_mask_args(struct generic_mask_args *args);
gpointer generic_sequence_worker(gpointer p);
gboolean end_generic_sequence(gpointer p);

/* generic_layer_worker — the standardised wrapper for mutating FLIS layer
 * operations.  Mirrors generic_image_worker but for layer-scoped work:
 * the hook receives a flis_layer_t* and runs on the processing thread,
 * with progress, logging, error reporting, and the end-of-op idle posted
 * by the worker so the GUI refreshes automatically.
 *
 * Headless undo gate: the worker itself does NOT save undo — that
 * remains the hook's responsibility.  But the public undo_save_flis_*
 * family already short-circuits when com.script is set (per §C.1a),
 * so hooks that call them get the right behaviour in both modes
 * without any extra plumbing here.
 *
 * Calling convention:
 *
 *   struct generic_layer_args *args = calloc(1, sizeof(*args));
 *   args->layer        = target_layer;
 *   args->layer_hook   = my_op_hook;       // called on worker thread
 *   args->log_hook     = my_op_log;        // DETAILED + SUMMARY strings
 *   args->user         = op_specific_data; // optional; first field MUST
 *                                          // be a destructor pointer.
 *   args->description  = g_strdup("My op");
 *   args->updates_lmask = FALSE;           // TRUE if hook writes lmask
 *   start_in_new_thread(generic_layer_worker, args);
 */
struct generic_layer_args {
	destructor    destroy_fn;       /* first field: NULL or destructor for this struct
	                                 * if it is itself passed as args->user elsewhere */
	const struct op_descriptor *op; /* descriptor-primary path: when set,
	                                 * op_descriptor_fill_layer_args() fills
	                                 * layer_hook/log_hook/description/mem_ratio
	                                 * and the worker captures a provenance
	                                 * record.  NULL = legacy path (hook set
	                                 * directly; self-recording FLIS op_hooks). */
	flis_layer_t *layer;            /* primary target layer (may be NULL
	                                 * for multi-layer operations where
	                                 * args->user carries the list) */
	int         (*layer_hook)(struct generic_layer_args *args);
	gchar      *(*log_hook)(gpointer, log_hook_detail); /* DETAILED + SUMMARY */
	gpointer      user;             /* op-specific data; freed via
	                                 * destroy_any_args(user) by
	                                 * free_generic_layer_args */
	gchar        *description;      /* human-readable label */
	gboolean      verbose;
	gboolean      command;          /* TRUE: called from script — use the
	                                 * synchronous idle execution path so
	                                 * the script blocks until done */
	gboolean      updates_lmask;    /* TRUE: lmask changed → refresh mask
	                                 * tab and tint overlay */
	gboolean    (*idle_function)(gpointer p);  /* override end idle; NULL
	                                            * uses the default
	                                            * end_generic_layer */
	float         mem_ratio;        /* reserved; set 0 to skip memory check */
	int           max_threads;      /* reserved */
	int           retval;           /* set by the hook; 0 = success */
	/* Stage 3.4 — display-cache invalidation declaration.  Leave 0 to
	 * default to FLIS_INV_ALL (the safe legacy behaviour); otherwise
	 * set to the narrowest applicable FLIS_INV_* flag(s) and, when
	 * using LAYER_PIXELS / LAYER_PROPS, set invalidate_item_id. */
	int           invalidate_flags;
	int           invalidate_item_id;
	/* TRUE → hook is read-only (no FLIS state mutation, no pixel change).
	 * end_generic_layer skips the display-invalidation / notify-gfit
	 * cascade for these.  Used by ops that only inspect or export. */
	gboolean      read_only;
};

gpointer generic_layer_worker(gpointer p);
void     free_generic_layer_args(struct generic_layer_args *args);

/* default functions for some hooks */
int seq_compute_mem_limits(struct generic_seq_args *args, gboolean for_writer);
int seq_prepare_hook(struct generic_seq_args *args);
int seq_prepare_writer(struct generic_seq_args *args);
int seq_finalize_hook(struct generic_seq_args *args);
int generic_save(struct generic_seq_args *, int, int, fits *);
void free_multi_args(struct multi_output_data *multi_args);
void free_generic_seq_args(struct generic_seq_args *args, gboolean free_seq);
int multi_prepare(struct generic_seq_args *args);
int multi_save(struct generic_seq_args *args, int out_index, int in_index, fits *fit);
int multi_finalize(struct generic_seq_args *args);


// Functions to allow a python script to block other tasks from claiming the thread
void check_python_flag();

void kill_all_python_scripts(); // Used to prepare for resetting the venv

/* TRUE, with a message, if @fit is a layer that is not the active one any more: the
 * operation that was started on it is not carried out */
gboolean operation_target_was_left(const fits *fit, const char *desc);

/*
 * processing_should_continue() — FOR USE INSIDE WORKER FUNCTIONS ONLY.
 * Returns TRUE when no cancellation has been requested; FALSE when it has.
 * Declared here (not in processing_thread.h) so only worker-facing code sees it.
 */
gboolean processing_should_continue (void);

gboolean get_script_thread_run();
void wait_for_script_thread();

guint siril_add_idle(GSourceFunc idle_function, gpointer data);
guint siril_add_pythonsafe_idle(GSourceFunc idle_function, gpointer data);
void execute_idle_and_wait_for_it(gboolean (*idle)(gpointer), gpointer arg);

struct generic_seq_args *create_default_seqargs(sequence *seq);

int check_threading(threading_type *threads);
int limit_threading(threading_type *threads, int min_iterations_per_thread, size_t total_iterations);
int *compute_thread_distribution(int nb_workers, int max);

struct generic_seq_metadata_args {
	/** sequence that will be processed */
	sequence *seq;
	/** key to read */
	GSList *keys;
	/** Header to display */
	gchar *header;
	/** function called for each image with image index in sequence */
	int (*image_hook)(struct generic_seq_metadata_args *, fitsfile *, int);

	/** instead of outputting to the log, output to a file */
	GOutputStream *output_stream;
	/** filtering the images from the sequence, maybe we don't want them all */
	seq_image_filter filtering_criterion;
};

gpointer generic_sequence_metadata_worker(gpointer args);

void kill_child_process(GPid pid, gboolean on_exit);
void remove_child_from_children(GPid pid);
gboolean add_child(GPid child_pid, int program, const gchar *name);
void child_mutex_lock();
void child_mutex_unlock();

/* Single image processing worker and hooks */
gboolean end_generic_image(gpointer p);
gboolean end_generic_image_update_gfit(gpointer p);
gboolean end_generic_image_reset_cursor(gpointer p);
gpointer generic_image_worker(gpointer p);

/* Mask worker */
gpointer generic_mask_worker(gpointer p);

#ifdef __cplusplus
}
#endif

#endif
