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

#ifdef _WIN32
#include <windows.h>
#else
#include <sys/socket.h>
#include <sys/wait.h>
#endif

#include <assert.h>
#include <string.h>

#include <glib.h>

#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/fits_region.h"
#include "core/icc_profile.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_snapstore.h"
#include "core/op_descriptor.h"
#include "core/OS_utils.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/sequence_filtering.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/annotation_catalogues.h"
#include "io/fits_sequence.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/seqwriter.h"
#include "io/ser.h"
#include "io/single_image.h"
#include "registration/registration.h"

static GMutex child_mutex = { 0 };

void child_mutex_lock() {
	g_mutex_lock(&child_mutex);
}

void child_mutex_unlock() {
	g_mutex_unlock(&child_mutex);
}

/* destroy_any_args() will destroy any operation-specific arguments struct that
 * contains a destructor as its first member.
 * The idea is that all structs passed to generic_seq_args or generic_img_args as
 * user_data fit this polymorphic pattern. If the destroy_fn is NULL we assume
 * there are no dynamically allocated members and the struct can just be freed.
 */
void destroy_any_args(void *obj) {
	if (!obj)
		return;
    destructor *destroy_fn = obj; // first field assumed destroy
    if (*destroy_fn)
		(*destroy_fn)(obj);
	else
		free(obj);
}

// the seqwriter needs every output index: send a NULL image for a failed one
static int skip_frame_in_writer(struct generic_seq_args *args, int out_index, int in_index) {
	if (args->save_hook)
		return args->save_hook(args, out_index, in_index, NULL);
	return generic_save(args, out_index, in_index, NULL);
}

/* Frames of an internal sequence are read without copying: seq_read_frame()
 * points fit's pixel buffer at the one in seq->internal_fits[index]. */
static gboolean frame_shares_internal_buffer(sequence *seq, int index, fits *fit) {
	if (seq->type != SEQ_INTERNAL)
		return FALSE;
	fits *src = seq->internal_fits[index];
	return (fit->data && fit->data == src->data) || (fit->fdata && fit->fdata == src->fdata);
}

/* Moves fit's format and pixel buffers into the internal sequence frame dst.
 * Both buffer pointers are taken, so that neither is dropped if fit holds a
 * buffer of each type. */
static void internal_frame_adopt(fits *dst, fits *fit) {
	/* Clearing the header of the current image (a layer being registered) also
	 * clears the document's colour profile, which this does not change. */
	const gboolean current = dst == gfit;
	cmsHPROFILE icc = current && current_icc_profile() ?
			copyICCProfile(current_icc_profile()) : NULL;
	const gboolean managed = current && current_image_color_managed();
	clearfits_header(dst);
	copyfits(fit, dst, CP_FORMAT | CP_WCS | CP_UNKNOWNKEYS | CP_DATES, -1);
	if (icc)
		current_image_set_icc_profile(icc);
	if (managed)
		current_image_color_manage(TRUE);
	dst->data = fit->data;
	dst->fdata = fit->fdata;
	for (int i = 0; i < 3; i++) {
		dst->pdata[i] = fit->data ? fit->pdata[i] : NULL;
		dst->fpdata[i] = fit->fdata ? fit->fpdata[i] : NULL;
	}
	fit->data = NULL;
	fit->fdata = NULL;
}

/* Frees a frame that is not being saved. shared tells whether, when it was
 * read, its pixel buffer belonged to the internal sequence frame. */
static void release_frame(struct generic_seq_args *args, int index, fits *fit, gboolean shared) {
	if (shared) {
		fits *src = args->seq->internal_fits[index];
		if (fit->data == src->data && fit->fdata == src->fdata) {
			// still the sequence's buffer: not ours to free
			fit->data = NULL;
			fit->fdata = NULL;
		} else {
			/* The hook replaced the shared buffer, and buffer replacement
			 * (fit_replace_buffer(), clearfits()...) frees the old one: the
			 * sequence frame must take the new one or it would be left
			 * pointing at freed memory. */
			internal_frame_adopt(src, fit);
		}
	}
	clearfits(fit);
	free(fit);
}

// called in start_in_new_thread only
// works in parallel if the arg->parallel is TRUE for FITS or SER sequences
gpointer generic_sequence_worker(gpointer p) {
	struct generic_seq_args *args = (struct generic_seq_args *)p;
	struct timeval t_start, t_end;
	int frame;	// output frame index
	int input_idx;	// index of the frame being processed in the sequence
	int *index_mapping = NULL;
	int nb_frames, excluded_frames = 0, progress = 0;
	int abort = 0;	// variable for breaking out of loop
#ifdef _OPENMP
	int* threads_per_image = NULL;
#endif
	gboolean have_seqwriter = FALSE;

	assert(args);
	assert(args->seq);
	assert(args->image_hook);
	g_rw_lock_reader_lock(&com.pref_rwlock);
	gui_iface.set_progress(PROGRESS_RESET, NULL);
	gettimeofday(&t_start, NULL);

	if (args->nb_filtered_images > 0)
		nb_frames = args->nb_filtered_images;
	else {
		nb_frames = compute_nb_filtered_images(args->seq, args->filtering_criterion, args->filtering_parameter);
		args->nb_filtered_images = nb_frames;
		if (nb_frames <= 0) {
			siril_log_error(_("No image selected for processing, aborting\n"));
			args->retval = 1;
			goto the_end;
		}
	}
	float nb_framesf = (float)nb_frames + 0.3f;	// leave margin for rounding errors and post processing
	args->retval = 0;

#ifdef HAVE_FFMS2
	// If the sequence is of type SEQ_AVI, lock out the sequence browser as it can cause a crash
	if (args->seq->type == SEQ_AVI && !com.headless) {
		gui_iface.set_seq_browser_active(FALSE);
	}
#endif
#ifdef _OPENMP
	// max_parallel_images can be computed by another function too, hence the check
	if (args->max_parallel_images < 1) {
		if (args->compute_mem_limits_hook)
			args->max_parallel_images = args->compute_mem_limits_hook(args, FALSE);
		else args->max_parallel_images = seq_compute_mem_limits(args, FALSE);
	}
	if (args->max_parallel_images < 1) {
		args->retval = 1;
		goto the_end;
	}
	/* if there are less images in the sequence than threads, we still
	 * distribute them */
	if (args->max_parallel_images > nb_frames)
		args->max_parallel_images = nb_frames;

	siril_log_message(_("%s: with the current memory and thread limits, up to %d thread(s) can be used\n"),
			args->description, args->max_parallel_images);

	// remaining threads distribution per image thread
	threads_per_image = compute_thread_distribution(args->max_parallel_images, com.max_thread);
#endif

	if (args->prepare_hook && args->prepare_hook(args)) {
		siril_log_error(_("Preparing sequence processing failed.\n"));
		args->retval = 1;
		goto the_end;
	}

	/* We have a sequence in which images can be filtered out. In order to
	 * distribute the workload fairly among all threads, the main iteration
	 * should not be on the list of images of the sequence, but on the
	 * actual list of selected images.
	 * Here we create this map of images to be processed, each cell of the
	 * array providing the image number in the input sequence. It cannot be
	 * done in parallel.
	 * This is mandatory for SER contiguous output. */
	if (args->filtering_criterion) {
		index_mapping = malloc(nb_frames * sizeof(int));
		if (!index_mapping) {
			PRINT_ALLOC_ERR;
			args->retval = 1;
			goto the_end;
		}
		for (input_idx = 0, frame = 0; input_idx < args->seq->number; input_idx++) {
			if (!args->filtering_criterion(args->seq, input_idx, args->filtering_parameter)) {
				continue;
			}
			index_mapping[frame++] = input_idx;
		}
		if (frame != nb_frames) {
			siril_log_error(_("Output index mapping failed (%d/%d).\n"), frame, nb_frames);
			args->retval = 1;
			goto the_end;
		}
	}

	if (args->has_output && !args->partial_image && !(args->seq->type == SEQ_INTERNAL)) {
		gint64 size;
		if (args->compute_size_hook)
			size = args->compute_size_hook(args, nb_frames);
		else size = seq_compute_size(args->seq, nb_frames, args->output_type);
		if (test_available_space(size)) {
			siril_log_error(_("Not enough space to save the output images, aborting\n"));
			args->retval = 1;
			goto the_end;
		}
	}

	/* Output print of algorithm description */
	if (args->description) {
		gchar *desc = g_strdup_printf(_("%s: processing...\n"), args->description);
		siril_log_info("%s", desc);
		g_free(desc);
	}

	have_seqwriter = args->has_output &&
		((args->force_fitseq_output || args->seq->type == SEQ_FITSEQ) ||
		 (args->force_ser_output || args->seq->type == SEQ_SER));
#ifdef _OPENMP
	omp_init_lock(&args->lock);
	if (have_seqwriter)
		omp_set_schedule(omp_sched_dynamic, 1);
	else omp_set_schedule(omp_sched_guided, 0);
	// images are processed in parallel, and each can use several threads
	const int max_levels = omp_get_max_active_levels();
	omp_set_max_active_levels(2);
#ifdef HAVE_FFMS2
	// we don't want to enable parallel processing for films, as ffms2 is not thread-safe
#pragma omp parallel for num_threads(args->max_parallel_images) private(input_idx) schedule(runtime) \
	if(args->max_parallel_images > 1 && args->seq->type != SEQ_AVI && args->parallel && (args->seq->type == SEQ_SER || fits_is_reentrant()))
#else
#pragma omp parallel for num_threads(args->max_parallel_images) private(input_idx) schedule(runtime) \
	if(args->max_parallel_images > 1 && args->parallel && (args->seq->type == SEQ_SER || fits_is_reentrant()))
#endif // HAVE_FFMS2
#endif // _OPENMP
	for (frame = 0; frame < nb_frames; frame++) {
		if (abort) continue;

		char filename[256];
		rectangle area = { .x = args->area.x, .y = args->area.y,
			.w = args->area.w, .h = args->area.h };

		if (!processing_should_continue()) {
			abort = 1;
			continue;
		}
		if (index_mapping)
			input_idx = index_mapping[frame];
		else input_idx = frame;

		if (!seq_get_image_filename(args->seq, input_idx, filename)) {
			abort = 1;
			continue;
		}

		int thread_id = -1;
		int nb_subthreads = 1;
#ifdef _OPENMP
		thread_id = omp_get_thread_num();
		if (have_seqwriter) {
			seqwriter_wait_for_memory(frame);
			if (abort) {
				seqwriter_release_memory();
				continue;
			}
		}
		nb_subthreads = threads_per_image[thread_id];
#endif

		gboolean read_image = args->image_read_hook ? args->image_read_hook(args, input_idx) : TRUE;

		fits *fit = calloc(1, sizeof(fits));
		if (!fit) {
			PRINT_ALLOC_ERR;
			abort = 1;
			if (have_seqwriter)
				skip_frame_in_writer(args, frame, input_idx);
			continue;
		}

		if (args->partial_image) {
			regdata *regparam = NULL;
			if (args->regdata_for_partial)
				regparam = args->seq->regparam[args->layer_for_partial];
			if (regparam &&
					guess_transform_from_H(regparam[input_idx].H) > NULL_TRANSFORMATION &&
					guess_transform_from_H(regparam[args->seq->reference_image].H) > NULL_TRANSFORMATION) {
				// do not try to transform area if img matrix is null
				selection_H_transform(&area,
						regparam[args->seq->reference_image].H,
						regparam[input_idx].H);
			}
			// args->area may be modified in hooks

			/* We need to detect if the box has crossed the borders to invalidate
			 * the current frame in case the box position was computed from reg data.
			 */
			gboolean has_crossed = enforce_area_in_image(&area, args->seq, input_idx) && args->regdata_for_partial;

			if (has_crossed || (read_image && seq_read_frame_part(args->seq, args->layer_for_partial,
						input_idx, fit, &area,
						args->get_photometry_data_for_partial, thread_id)))
			{
				if (args->stop_on_error)
					abort = 1;
				else {
					g_atomic_int_inc(&excluded_frames);
				}
				clearfits(fit);
				g_free(fit);
				if (have_seqwriter && skip_frame_in_writer(args, frame, input_idx))
					abort = 1;
				continue;
			}
			/*char tmpfn[100];	// this is for debug purposes
			  sprintf(tmpfn, "/tmp/partial_%d.fit", input_idx);
			  savefits(tmpfn, fit);*/
		} else {
			// image is read bottom-up here, while it's top-down for partial images
			if (read_image && seq_read_frame(args->seq, input_idx, fit, args->force_float, thread_id)) {
				abort = 1;
				release_frame(args, input_idx, fit, frame_shares_internal_buffer(args->seq, input_idx, fit));
				if (have_seqwriter)
					skip_frame_in_writer(args, frame, input_idx);
				continue;
			}
		}
		// checking nb layers consistency, not for partial image
		if (read_image && !args->partial_image && !args->seq->mixed_channels && (fit->naxes[2] != args->seq->nb_layers)) {
			siril_log_error(_("Image #%d: number of layers (%d) is not consistent with sequence (%d), aborting\n"), input_idx + 1, fit->naxes[2], args->seq->nb_layers);
			abort = 1;
			release_frame(args, input_idx, fit, frame_shares_internal_buffer(args->seq, input_idx, fit));
			if (have_seqwriter)
				skip_frame_in_writer(args, frame, input_idx);
			continue;
		}
		// If not reading image, we still load its metadata to fill imgparam
		if (!read_image && seq_read_frame_metadata(args->seq, input_idx, fit)) {
			abort = 1;
			clearfits(fit);
			free(fit);
			if (have_seqwriter)
				skip_frame_in_writer(args, frame, input_idx);
			continue;
		}

		// partial reads of internal sequences get their own buffer
		gboolean shared = read_image && frame_shares_internal_buffer(args->seq, input_idx, fit);

		if (read_image && args->image_hook(args, frame, input_idx, fit, &area, nb_subthreads)) {
			if (args->stop_on_error)
				abort = 1;
			else {
				g_atomic_int_inc(&excluded_frames);
				g_atomic_int_inc(&progress);
				gui_iface.set_progress((float)progress / nb_framesf, NULL);
			}
			release_frame(args, input_idx, fit, shared);
			if (have_seqwriter && skip_frame_in_writer(args, frame, input_idx))
				abort = 1;
			continue;
		}

		if (args->has_output) {
			int retval;
			if (args->save_hook)
				retval = args->save_hook(args, frame, input_idx, fit);
			else retval = generic_save(args, frame, input_idx, fit);
			if (retval) {
				abort = 1;
				release_frame(args, input_idx, fit, shared);
				continue;
			}
		} else {
			/* save stats that may have been computed for the first
			 * time, but if fit has been modified for the new
			 * sequence, we shouldn't save it for the old one.
			 */
			save_stats_from_fit(fit, args->seq, input_idx);
		}

		if (!have_seqwriter) {
			if (!args->has_output)
				release_frame(args, input_idx, fit, shared);
			else {
				// the save hook took what it keeps: an internal frame's buffers
				// now belong to the sequence
				if (args->seq->type == SEQ_INTERNAL)
					clearfits_header(fit);
				else clearfits(fit);
				free(fit);
			}
		}

		g_atomic_int_inc(&progress);
		gchar *msg = g_strdup_printf(_("%s. Processing image %d (%s)"), args->description, input_idx + 1, filename);
		gui_iface.set_progress((float)progress / nb_framesf, msg);
		g_free(msg);
	}

	/* the finalize hook contains the sequence writer synchronization, it
	 * should be called before outputting the logs */
	if (have_seqwriter && args->finalize_hook && args->finalize_hook(args)) {
		siril_log_error(_("Finalizing sequence processing failed.\n"));
		abort = 1;
	}
	if (abort || excluded_frames == nb_frames) {
		gui_iface.set_progress(PROGRESS_RESET, _("Sequence processing failed. Check the log."));
		siril_log_error(_("Sequence processing failed.\n"));
		if (!abort)
			abort = 1;
		args->retval = abort;
	}
	else {
		if (excluded_frames) {
			gui_iface.set_progress(PROGRESS_RESET, _("Sequence processing partially succeeded. Check the log."));
			siril_log_warning(_("Sequence processing partially succeeded, with %d images that failed.\n"), excluded_frames);
		} else {
			gui_iface.set_progress(PROGRESS_RESET, _("Sequence processing succeeded."));
			siril_log_info(_("Sequence processing succeeded.\n"));
		}
		gettimeofday(&t_end, NULL);
		show_time(t_start, t_end);
	}

#ifdef _OPENMP
	omp_set_max_active_levels(max_levels);
	omp_destroy_lock(&args->lock);
#endif
the_end:
	g_rw_lock_reader_unlock(&com.pref_rwlock);
#ifdef _OPENMP
	free(threads_per_image);
#endif

	if (index_mapping) free(index_mapping);
	if (!have_seqwriter && args->finalize_hook && args->finalize_hook(args)) {
		siril_log_error(_("Finalizing sequence processing failed.\n"));
		args->retval = 1;
	}
	int retval = args->retval;	// so we can free args if needed in the idle
#ifdef HAVE_FFMS2
	if (args->seq->type == SEQ_AVI && !com.headless)
		gui_iface.set_seq_browser_active(TRUE); // re-enable the sequence browser if necessary
#endif

	if (!args->already_in_a_thread) {
		gboolean run_idle;
		if (args->idle_function)
			run_idle = siril_add_idle(args->idle_function, args) > 0; // not python safe because of the call to
					// update_sequences_list, which may be running after the next python command has started
					// and clobbers things
		else run_idle = siril_add_idle(end_generic_sequence, args) > 0; // the generic idle

		if (!run_idle) {
			// some generic cleanup for scripts
			// here we make sure the new .seq is created if needed
			if (args->has_output && args->load_new_sequence &&
				args->new_seq_prefix && !args->retval) {
				gchar *basename = g_path_get_basename(args->seq->seqname);
				gchar *seqname = g_strdup_printf("%s%s.seq", args->new_seq_prefix, basename);
				gboolean seqfilecreated = create_one_seq(seqname, args->seq->type);
				if (!seqfilecreated) { // just a fallback
					check_seq();
				}
				g_free(seqname);
				g_free(basename);
			}
			free_generic_seq_args(args, TRUE);
			// we then make sure we stop the thread and reset cursor to FALSE
			end_generic(NULL);
		}
	}
	return GINT_TO_POINTER(retval);
}

void free_generic_seq_args(struct generic_seq_args *args, gboolean free_seq) {
	free(args->new_seq_prefix);
	if (free_seq && !check_seq_is_comseq(args->seq))
		free_sequence(args->seq, TRUE);
	free(args);
}

// default idle function (in GTK main thread) to run at the end of the generic sequence processing
gboolean end_generic_sequence(gpointer p) {
	struct generic_seq_args *args = (struct generic_seq_args *) p;

	if (args->has_output && args->load_new_sequence &&
			args->new_seq_prefix && !args->retval) {
		gchar *basename = g_path_get_basename(args->seq->seqname);
		gchar *seqname = g_strdup_printf("%s%s.seq", args->new_seq_prefix, basename);
		check_seq();
		gui_iface.update_sequences_list(seqname);
		g_free(seqname);
		g_free(basename);
	}
	// frees new_seq_prefix. This means that new_seq_prefix (or the seqEntry
	// string in function-specific structs) *must* always be allocated using
	// a stdlib freeable function, i.e. char* seqEntry = strdup("prefix_");
	// rather than char* seqEntry = "prefix_";
	free_generic_seq_args(args, TRUE);
	return end_generic(NULL);
}

/* If for_writer is false, it computes how many images can be processed in
 * parallel, with regard to how many of them can fit in memory. It returns at
 * most com.max_thread.
 * If for_writer is true, it computes how many images can be stored in the
 * queue. It returns at most 3 times com.max_thread.
 */
int seq_compute_mem_limits(struct generic_seq_args *args, gboolean for_writer) {
	unsigned int MB_per_image, MB_avail;
	int thread_limit = compute_nb_images_fit_memory(args->seq, args->upscale_ratio, args->force_float, NULL, &MB_per_image, &MB_avail);
	int limit = thread_limit;
	if (limit == 0) {
		gchar *mem_per_image = g_format_size_full(MB_per_image * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);
		gchar *mem_available = g_format_size_full(MB_avail * BYTES_IN_A_MB, G_FORMAT_SIZE_IEC_UNITS);

		siril_log_error(_("%s: not enough memory to do this operation (%s required per image, %s considered available)\n"), args->description, mem_per_image, mem_available);

		g_free(mem_per_image);
		g_free(mem_available);
	} else {
#ifdef _OPENMP
		/* number of threads for the main computation */
		if (limit > com.max_thread)
			limit = com.max_thread;
		if (for_writer) {
			/* we take the remainder for the writer */
			int max_queue_size = com.max_thread * 3;
			if (thread_limit - limit > max_queue_size)
				limit = max_queue_size;
			else limit = thread_limit - limit;
			if (limit < 1)
				limit = 1;	// bug #777
		}
#else
		if (!for_writer)
			limit = 1;
		else {
			limit = max(1, limit-1);
			if (limit > 3)
				limit = 3;
		}
#endif
	}
	return limit;
}

int seq_prepare_hook(struct generic_seq_args *args) {
	int retval = 0;
	g_assert(args->has_output); // don't call this hook otherwise
	if (!(args->seq->type == SEQ_INTERNAL))
		g_assert(args->new_seq_prefix); // don't call this hook otherwise
	//removing existing files
	if (args->seq->type != SEQ_INTERNAL) {
		remove_prefixed_sequence_files(args->seq, args->new_seq_prefix);
		remove_prefixed_star_files(args->seq, args->new_seq_prefix);
		remove_prefixed_drizzle_files(args->seq, args->new_seq_prefix);
	}
	if (args->force_ser_output || (args->seq->type == SEQ_SER && !args->force_fitseq_output)) {
		gchar *dest;
		const char *ptr = strrchr(args->seq->seqname, G_DIR_SEPARATOR);
		if (ptr)
			dest = g_strdup_printf("%s%s.ser", args->new_seq_prefix, ptr + 1);
		else dest = g_strdup_printf("%s%s.ser", args->new_seq_prefix, args->seq->seqname);

		args->new_ser = calloc(1, sizeof(struct ser_struct));
		if (ser_create_file(dest, args->new_ser, TRUE, args->seq->ser_file)) {
			free(args->new_ser);
			args->new_ser = NULL;
			retval = 1;
		}
		g_free(dest);
	}
	else if (args->force_fitseq_output || (args->seq->type == SEQ_FITSEQ && !args->force_ser_output)) {
		gchar *dest;
		const char *ptr = strrchr(args->seq->seqname, G_DIR_SEPARATOR);
		if (ptr)
			dest = g_strdup_printf("%s%s%s", args->new_seq_prefix, ptr + 1, com.pref.ext);
		else dest = g_strdup_printf("%s%s%s", args->new_seq_prefix, args->seq->seqname, com.pref.ext);

		args->new_fitseq = calloc(1, sizeof(fitseq));
		if (fitseq_create_file(dest, args->new_fitseq, args->nb_filtered_images)) {
			free(args->new_fitseq);
			args->new_fitseq = NULL;
			retval = 1;
		}
		g_free(dest);
	}
	else return 0;

	if (!retval)
		retval = seq_prepare_writer(args);
	return retval;
}

int seq_prepare_writer(struct generic_seq_args *args) {
	int limit = 0;
	if (args->compute_mem_limits_hook)
		limit = args->compute_mem_limits_hook(args, TRUE);
	else limit = seq_compute_mem_limits(args, TRUE); // the default

	if (limit == 0) {
		if (args->force_ser_output || (args->seq->type == SEQ_SER && !args->force_fitseq_output)) {
			ser_close_file(args->new_ser);
			free(args->new_ser);
			args->new_ser = NULL;
		}
		else if (args->force_fitseq_output || (args->seq->type == SEQ_FITSEQ && !args->force_ser_output)) {
			fitseq_close_file(args->new_fitseq);
			free(args->new_fitseq);
			args->new_fitseq = NULL;
		}
		return 1;
	}
	seqwriter_set_max_active_blocks(limit);
	return 0;
}

int seq_finalize_hook(struct generic_seq_args *args) {
	int retval = 0;
	g_assert(args->has_output); // don't call this hook otherwise
	if ((args->force_ser_output || (args->seq->type == SEQ_SER && !args->force_fitseq_output)) && args->new_ser) {
		retval = ser_write_and_close(args->new_ser);
		free(args->new_ser);
	}
	else if ((args->force_fitseq_output || (args->seq->type == SEQ_FITSEQ && !args->force_ser_output)) && args->new_fitseq) {
		retval = fitseq_close_file(args->new_fitseq);
		free(args->new_fitseq);
	}
	return retval;
}

	/* Internal sequences work differently to all other sequence types.
	 * Where other sequence types save their results to a new file,
	 * internal sequences update their results in the internal_fits[]
	 * array. They therefore need different handling within the save hook.
	 *
	 * We copy the fits metadata back to the internal_fits[in_index]
	 * pointer.
	 * Only the pointer to data / fdata was copied across in seq_read_frame
	 * We re-copy the pointers back, because they are set to NULL in
	 * copyfits. We then set the pointers in fit to NULL so that the memory
	 * doesn't get freed by the generic sequence worker.
	*/

static int generic_save_internal(struct generic_seq_args *args, int in_index, fits *fit) {
	internal_frame_adopt(args->seq->internal_fits[in_index], fit);
	clearfits(fit);
	return 0;
}

/* In SER, all images must be in a contiguous sequence, so we use the out_index.
 * In FITS sequences, to keep track of image across processings, we keep the
 * input file number all along (in_index is the index in the sequence, not the name).
 * The 2nd condition ensures that any force condition prevails over opposite
 * input-type condition
 */
int generic_save(struct generic_seq_args *args, int out_index, int in_index, fits *fit) {
	if (args->seq->type == SEQ_INTERNAL) {
		return generic_save_internal(args, in_index, fit);
	} else {
		if (args->force_ser_output || (args->seq->type == SEQ_SER && !args->force_fitseq_output)) {
			return ser_write_frame_from_fit(args->new_ser, fit, out_index);
		} else if (args->force_fitseq_output || (args->seq->type == SEQ_FITSEQ && !args->force_ser_output)) {
			return fitseq_write_image(args->new_fitseq, fit, out_index);
		} else {
			char *dest = fit_sequence_get_image_filename_prefixed(args->seq,
					args->new_seq_prefix, in_index);
			fit->bitpix = fit->orig_bitpix;
			int retval = savefits_unrelated(dest, fit);
			free(dest);
			return retval;
		}
	}
}

/* Functions for use in sequence operations that can generate multiple sequences
 * of output images
 */
int multi_prepare(struct generic_seq_args *args) {
	struct multi_output_data *multi_args = (struct multi_output_data *) args->user;
	int n = max(multi_args->n, 1);
	multi_args->n = n; // Deal with cases where multi_args->n has not been set after calloc
	multi_args->new_ser = calloc(n, sizeof(char*));
	multi_args->new_fitseq = calloc(n, sizeof(char*));
	// we call the generic prepare n times with different prefixes
	for (int i = 0 ; i < n ; i++) {
		args->new_seq_prefix = strdup(multi_args->prefixes[i]);
		if (seq_prepare_hook(args))
			return 1;
		// but we copy the result between each call
		multi_args->new_ser[i] = args->new_ser;
		multi_args->new_fitseq[i] = args->new_fitseq;
		free(args->new_seq_prefix);
		args->new_seq_prefix = NULL;
	}

	args->new_seq_prefix = strdup(multi_args->prefixes[multi_args->new_seq_index]);
	args->new_ser = NULL;
	args->new_fitseq = NULL;

	seqwriter_set_number_of_outputs(n);
	return 0;
}

int multi_save(struct generic_seq_args *args, int out_index, int in_index, fits *fit) {
	struct multi_output_data *multi_args = (struct multi_output_data *) args->user;
	struct _multi_split *multi_data = NULL;
	if (!fit) {
		// failed image: each writer still needs its index
		int retval = 0;
		for (int i = 0; i < multi_args->n; i++) {
			if (multi_args->new_ser[i])
				retval |= ser_write_frame_from_fit(multi_args->new_ser[i], NULL, out_index);
			else if (multi_args->new_fitseq[i])
				retval |= fitseq_write_image(multi_args->new_fitseq[i], NULL, out_index);
		}
		return retval;
	}
	// images are passed from the image_hook to the save in a list, because
	// there are n, which is unsupported by the generic arguments
#ifdef _OPENMP
	omp_set_lock(&args->lock);
#endif
	GList *list = multi_args->processed_images;
	while (list) {
		if (((struct _multi_split *)list->data)->index == out_index) {
			multi_data = list->data;
			break;
		}
		list = g_list_next(list);
	}
	if (multi_data)
		multi_args->processed_images = g_list_remove(multi_args->processed_images, multi_data);
#ifdef _OPENMP
	omp_unset_lock(&args->lock);
#endif
	if (!multi_data) {
		siril_log_error(_("Image %d not found for writing\n"), in_index);
		return 1;
	}
	int n = multi_args->n;
	siril_log_debug("Multiple (%d) images to be saved (%d)\n", n, out_index);
	for (int i = 0 ; i < n ; i++) {
		if (multi_data->images[i]->naxes[0] == 0) {
			siril_log_debug("empty data\n");
			return 1;
		}
	}

	int retval = 0;

	if (args->force_ser_output || args->seq->type == SEQ_SER) {
		for (int i = 0 ; i < n ; i++) {
			retval |= ser_write_frame_from_fit(multi_args->new_ser[i], multi_data->images[i], out_index);
		}
		// the two fits are freed by the writing thread
		if (!retval) {
			/* special case because it's not done in the generic */
			clearfits(fit);
			free(fit);
		}
	} else if (args->force_fitseq_output || args->seq->type == SEQ_FITSEQ) {
		for (int i = 0 ; i < n ; i++) {
			retval |= fitseq_write_image(multi_args->new_fitseq[i], multi_data->images[i], out_index);
		}
		// the two fits are freed by the writing thread
		if (!retval) {
			/* special case because it's not done in the generic */
			clearfits(fit);
			free(fit);
		}
	} else {
		for (int i = 0 ; i < n ; i++) {
			char *dest = fit_sequence_get_image_filename_prefixed(args->seq, multi_args->prefixes[i], in_index);
			retval |= savefits_unrelated(dest, multi_data->images[i]);
			free(dest);
		}
	}
	gboolean tally_fitseq = FALSE, tally_ser = FALSE;
	for (int i = 0 ; i < n ; i++) {
		if (multi_args->new_fitseq[i])
			tally_fitseq = TRUE;
		if (multi_args->new_ser[i])
			tally_ser = TRUE;
	}
	if (!tally_ser && !tally_fitseq) { // detect if there is a seqwriter
		for (int i = 0 ; i < n ; i++) {
			clearfits(multi_data->images[i]);
			free(multi_data->images[i]);
		}
	}
	free(multi_data->images);
	free(multi_data);
	return retval;
}
void free_multi_args(struct multi_output_data *multi_args) {
	for (int i = 0 ; i < multi_args->n ; i++) {
		g_free(multi_args->prefixes[i]);
	}
	free(multi_args->prefixes);
	free(multi_args);
}

int multi_finalize(struct generic_seq_args *args) {
	struct multi_output_data *multi_args = (struct multi_output_data *) args->user;
	int n = multi_args->n;
	int retval = 0;
	for (int i = 0 ; i < n ; i++) {
		args->new_ser = multi_args->new_ser[i];
		args->new_fitseq = multi_args->new_fitseq[i];
		retval |= seq_finalize_hook(args);
		multi_args->new_ser[i] = NULL;
		multi_args->new_fitseq[i] = NULL;
	}
	seqwriter_set_number_of_outputs(1);
	free(multi_args->prefixes);
	free(multi_args->new_ser);
	free(multi_args->new_fitseq);
	free(multi_args->user_data);
	free(multi_args);
	return retval;
}

/*****************************************************************************
 *      P R O C E S S I N G      T H R E A D      M A N A G E M E N T        *
 ****************************************************************************/

/* wrapper for gdk_threads_add_idle that deactivates idle functions when
 * running for a script or without a GUI
 * return 0 if idle was not added
 */
guint siril_add_idle(GSourceFunc idle_function, gpointer data) {
	if (!com.headless && processing_script_kind() == NOT_A_SCRIPT)
		return g_idle_add(idle_function, data);
	return 0;
}

/* Must only ever be used for GTK updates. Do not call any functions that mess about
 * with files using this idle, it can break python scripts */
guint siril_add_pythonsafe_idle(GSourceFunc idle_function, gpointer data) {
	if (!com.headless && processing_script_kind() != COMMAND_SCRIPT)
		return g_idle_add(idle_function, data);
	return 0;
}

gboolean get_script_thread_run() {
	/* we don't need mutex for this one because it's only checked by user
	 * input, which is much slower than the function execution */
	return com.script_thread != NULL;
}

void wait_for_script_thread() {
	if (com.script_thread) {
		g_thread_join(com.script_thread);
		com.script_thread = NULL;
	}
}

static void free_child(child_info *child) {
	g_free(child->name);
	g_date_time_unref(child->datetime);
	g_free(child);
}

static void child_watch_cb(GPid pid, gint status, gpointer user_data) {
#ifdef G_OS_WIN32
    DWORD exit_code;
    if (GetExitCodeProcess(pid, &exit_code)) {
        if (exit_code == 0) {
            siril_log_debug("Child process completed successfully\n");
        } else {
            siril_log_debug("Plate solver exited with code %lu\n", exit_code);
        }
    }
    CloseHandle(pid);
#else
    // POSIX: manually reap the child
    int wait_status;
    pid_t result;

    // Try to reap - if it fails with ECHILD, someone else already did
    result = waitpid(pid, &wait_status, WNOHANG);

    if (result == pid) {
        // We successfully reaped it
        if (WIFEXITED(wait_status)) {
            int exit_status = WEXITSTATUS(wait_status);
            if (exit_status == 0) {
                siril_log_debug("Child process completed successfully\n");
            } else {
                siril_log_debug("Child process exited with status %d\n", exit_status);
            }
        } else if (WIFSIGNALED(wait_status)) {
            siril_log_debug("Child process terminated by signal %d\n", WTERMSIG(wait_status));
        }
    } else if (result == 0) {
        // Process hasn't exited yet (shouldn't happen)
        siril_log_debug("Warning: child watch called but process still running\n");
    } else if (result == -1 && errno == ECHILD) {
        // Already reaped
        siril_log_debug("Warning: child process already reaped\n");
    } else {
        siril_log_debug("Error waiting for child: %s\n", strerror(errno));
    }
    g_spawn_close_pid(pid);
#endif
    remove_child_from_children(pid);
}

gboolean add_child(GPid child_pid, int program, const gchar *name) {
	// Add the callback to remove it on completion
	if (program != EXT_PYTHON && program != INT_PROC_THREAD)
		g_child_watch_add(child_pid, child_watch_cb, NULL);

	child_info *child = g_malloc(sizeof(child_info));
	if (!child) {
		return FALSE;
	}

	child->name = g_strdup(name);
	if (!child->name) {
		g_free(child);
		return FALSE;
	}

	child->datetime = g_date_time_new_now_local();
	if (!child->datetime) {
		g_free(child->name);
		g_free(child);
		return FALSE;
	}
	child->childpid = child_pid;
	child->program = program;

	child_mutex_lock();
	com.children = g_slist_prepend(com.children, child);
	child_mutex_unlock();

	return TRUE;
}

// This must be called in the g_spawn on_exit callback to remove the defunct child from the list
void remove_child_from_children(GPid pid) {
	child_mutex_lock();
	GSList *prev = NULL;
	GSList *iter = com.children;

	while (iter) {
		child_info *child = (child_info*) iter->data;

		if (!child) {
			// Save next pointer before freeing
			GSList *next = iter->next;

			if (prev)
				prev->next = next;
			else
				com.children = next;  // Don't forget to update head!

			g_slist_free_1(iter);
			iter = next;
			continue;
		}

		if (child->childpid == pid) {
			// Save next pointer before freeing
			GSList *next = iter->next;

			// Remove the node from the list
			if (prev == NULL) {
				com.children = next;
			} else {
				prev->next = next;
			}

			// Free the node and the child
			g_slist_free_1(iter);
			free_child(child);
			siril_log_debug("Removed GPid %d from com.children\n", pid);
			child_mutex_unlock();
			return;
		}

		// Move to next node
		prev = iter;
		iter = iter->next;
	}
	child_mutex_unlock();
}

// kills external calls
// if onexit is TRUE, also do some cleaning
void kill_child_process(GPid pid, gboolean onexit) {
	if (onexit)
		printf("Making sure no child is left behind...\n");
	// Find the correct child in the list
	// We can safely iterate over the list without worrying about simultaneously adding
	// to it from another thread as it would only ever be prepended, so the rest of the
	// list will still be fine. This means we can have the mutex control for child
	// removal in remove_child_from_children, which makes things considerably simpler.
	GSList *iter = com.children;
	gboolean success = FALSE;
	while (iter) {
		child_info *child = (child_info*) iter->data;
		if (!child)
			return;

		GSList *next = iter->next;

		if (child->childpid == pid || onexit) {
			/* the user wants it, so it also stops a replay */
			processing_request_cancel();
			if (child->program == INT_PROC_THREAD) {
				stop_processing_thread();
			} else {
				if (child->program == EXT_PYTHON) {
#ifdef _WIN32
					TerminateProcess((void *) child->childpid, 1);
#else
					kill((pid_t) child->childpid, SIGKILL);
#endif
					/* A Python script may be blocked in processcommand() on its
					 * comm-worker thread waiting for a processing job (e.g. a
					 * calibration) to finish.  Killing the Python process alone
					 * does not abort that job, so the worker would never return
					 * to its socket read to notice the dead client.  Cancel the
					 * job so the worker unwinds, reaches the closed socket and
					 * tears its connection down cleanly. */
					if (child->program == EXT_PYTHON)
						stop_processing_thread();
				} else if (child->program == EXT_ASNET) {
					FILE* fp = g_fopen("stop", "w");
					if (fp != NULL)
						fclose(fp);
					if (onexit) {
						g_usleep(1000);
						if (g_unlink("stop"))
							siril_log_debug("g_unlink() failed\n");
						siril_log_debug("asnet has been stopped on exit\n");
					}
					stop_processing_thread(); // we stop the sequence worker as well
				}
				// No need to manually remove the child as this is done by child_watch_cb
			}

			siril_log_error(_("Process aborted by user\n"));
			success = TRUE;
			if (!onexit)
				break;
		}
		iter = next;
	}
	// If we get here without success, no matching PID was found
	if (!success && pid != (GPid) -1)
		siril_log_error(_("Failed to find GPid %d, it may already have exited...\n"), pid);
}

static void check_if_child_is_python(gpointer data, gpointer user_data) {
	// Cast the input pointers to their correct types
	child_info *child = (child_info *)data;
	if(!child) return;
	gboolean *is_ok = (gboolean *)user_data;

	// Convert name to lowercase for case-insensitive comparison
	gchar *lowercase_name = g_ascii_strdown(child->name, -1);

	// Check if the lowercased name contains "python"
	if (g_strstr_len(lowercase_name, -1, "python") != NULL) {
		// If "python" is found in the name, set is_ok to FALSE
		*is_ok = FALSE;
	}
	// Free the lowercase string
	g_free(lowercase_name);
}

void check_python_flag() {
	siril_log_debug("checking python flag\n");
	gboolean is_ok = TRUE;
	child_mutex_lock();
	g_slist_foreach(com.children, check_if_child_is_python, &is_ok);
	child_mutex_unlock();
	if (is_ok) {
		com.python_script = FALSE;
		siril_log_debug("com.python_script cleared\n");
	}
}

static void kill_if_child_is_python(gpointer data, gpointer user_data) {
	// Cast the input pointers to their correct types
	child_info *child = (child_info *)data;

	// Convert name to lowercase for case-insensitive comparison
	gchar *lowercase_name = g_ascii_strdown(child->name, -1);

	// Check if the lowercased name contains "python"
	if (g_strstr_len(lowercase_name, -1, "python") != NULL) {
		kill_child_process(child->childpid, FALSE);
	}
	// Free the lowercase string
	g_free(lowercase_name);
}

void kill_all_python_scripts() {
	g_slist_foreach(com.children, kill_if_child_is_python, NULL);
}

void on_processes_button_cancel_clicked(GtkButton *button, gpointer user_data) {
	child_mutex_lock();
	guint children = g_slist_length(com.children);
	if (children > 1) {
		child_mutex_unlock();
		GPid pid = gui_iface.select_child_process(com.children);
		kill_child_process(pid, FALSE);
	} else if (children == 1) {
		child_info *child = (child_info*) com.children->data;
		GPid pid = child->childpid;
		child_mutex_unlock();
		kill_child_process(pid, FALSE);
	} else {
		child_mutex_unlock();
		com.stop_script = TRUE;
		processing_request_cancel();
		stop_processing_thread();
		wait_for_script_thread();
	}

	if (!com.headless) {
		gui_iface.script_widgets_enable(TRUE);
		gui_iface.set_progress(PROGRESS_RESET, PROGRESS_TEXT_RESET);
	}
}

struct generic_seq_args *create_default_seqargs(sequence *seq) {
	struct generic_seq_args *args = calloc(1, sizeof(struct generic_seq_args));
	args->seq = seq;
	args->filtering_criterion = seq_filter_all;
	args->nb_filtered_images = seq->number;
	args->stop_on_error = TRUE;
	args->upscale_ratio = 1.0;
	args->parallel = TRUE;
	return args;
}

gpointer generic_sequence_metadata_worker(gpointer arg) {
	struct generic_seq_metadata_args *args = (struct generic_seq_metadata_args *)arg;
	struct timeval t_start, t_end;
	gui_iface.set_progress(PROGRESS_RESET, NULL);
	gettimeofday(&t_start, NULL);
	int input_idx, frame, retval = 0;
	int *index_mapping = NULL;

	int nb_frames = compute_nb_filtered_images(args->seq, args->filtering_criterion, 1.0);
	if (nb_frames <= 0) {
		siril_log_error(_("No image selected for processing, aborting\n"));
		retval = 1;
		goto cleanup;
	}

	if (args->filtering_criterion) {
		index_mapping = malloc(nb_frames * sizeof(int));
		if (!index_mapping) {
			PRINT_ALLOC_ERR;
			retval = 1;
			goto cleanup;
		}
		for (input_idx = 0, frame = 0; input_idx < args->seq->number; input_idx++) {
			/* the third parameter, filtering_parameter, is not required here, so
			 * we set an arbitrary value of 1.0. The only relevant filtering is
			 * "by selection".
			 */
			if (!args->filtering_criterion(args->seq, input_idx, 1.0)) {
				continue;
			}
			index_mapping[frame++] = input_idx;
		}
		if (frame != nb_frames) {
			siril_log_error(_("Output index mapping failed (%d/%d).\n"), frame, nb_frames);
			retval = 1;
			goto cleanup;
		}
	}
	if (args->seq->type == SEQ_FITSEQ && (!args->seq->fitseq_file || !args->seq->fitseq_file->fptr)) {
		// List of extensions to check (both upper and lower case)
		const char *extensions[] = {".fit", ".fits", ".fts", ".FIT", ".FITS", ".FTS"};
		int num_extensions = 6;
		const gchar *com_ext = get_com_ext(args->seq->fz);

		retval = 1; // Default to fail status

		// First, try com_ext (the expected extension)
		gchar *seqfilename = g_strdup_printf("%s%s", args->seq->seqname, com_ext);
		if (g_file_test(seqfilename, G_FILE_TEST_EXISTS)) {
			retval = fitseq_open(seqfilename, args->seq->fitseq_file, 0);
			g_free(seqfilename);
			seqfilename = NULL;
			if (!retval) goto after_fitseq_check;
		}
		g_free(seqfilename);

		// If com_ext didn't match, try other extensions
		for (int i = 0; i < num_extensions; i++) {
			// Skip if this extension matches com_ext (already checked)
			if (args->seq->fz) {
				// For compressed files, check if extension + .fz matches com_ext
				char temp_ext[20];
				snprintf(temp_ext, 19, "%s.fz", extensions[i]);
				if (strcmp(temp_ext, com_ext) == 0) continue;
			} else {
				// For uncompressed files, check if extension matches com_ext
				if (strcmp(extensions[i], com_ext) == 0) continue;
			}

			if (args->seq->fz) {
				seqfilename = g_strdup_printf("%s%s.fz", args->seq->seqname, extensions[i]);
			} else {
				seqfilename = g_strdup_printf("%s%s", args->seq->seqname, extensions[i]);
			}

			if (g_file_test(seqfilename, G_FILE_TEST_EXISTS)) {
				retval = fitseq_open(seqfilename, args->seq->fitseq_file, 0);
				g_free(seqfilename);
				if (!retval) break;
			} else {
				g_free(seqfilename);
			}
		}

after_fitseq_check:
		if (retval) goto cleanup;
	}
	for (frame = 0; frame < nb_frames; frame++) {
		if (index_mapping)
			input_idx = index_mapping[frame];
		else input_idx = frame;

		fits fit = { 0 };
		if (args->seq->type == SEQ_REGULAR && seq_open_image(args->seq, input_idx)) {
			retval = 1;
			goto cleanup;
		} else if (args->seq->type == SEQ_FITSEQ) {
			// Need to move to the correct HDU
			fits_movabs_hdu(args->seq->fitseq_file->fptr, args->seq->fitseq_file->hdu_index[input_idx], NULL, &retval);
			if (retval) {
				siril_log_error(_("Error finding the HDU for frame %d\n"), input_idx);
				goto cleanup;
			}
		}
		if (args->seq->type == SEQ_REGULAR)
			args->image_hook(args, args->seq->fptr[input_idx], input_idx);
		else args->image_hook(args, args->seq->fitseq_file->fptr, input_idx);
		if (args->seq->type == SEQ_REGULAR)
			seq_close_image(args->seq, input_idx);
		clearfits(&fit);
	}
cleanup:
	if (args->seq->type == SEQ_FITSEQ) {
		int status;
		fits_movabs_hdu(args->seq->fitseq_file->fptr, args->seq->fitseq_file->hdu_index[0], NULL, &status);
	}
	gettimeofday(&t_end, NULL);
	show_time(t_start, t_end);
	if (!check_seq_is_comseq(args->seq))
		free_sequence(args->seq, TRUE);
	g_slist_free_full(args->keys, g_free);
	g_free(args->header);
	if (args->output_stream)
		g_object_unref(args->output_stream);
	if (index_mapping)
		free(index_mapping);
	free(args);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(retval);
}

/********** per-image threading **********/
/* convention: call the variable threading if it can be MULTI_THREADED, call it
 * threads if it contains the other values, so the number of threads.
 * public functions should use threading, and use this function, private
 * functions can use threads if their caller has done the job.
 */
int check_threading(threading_type *threads) {
	if (*threads == MULTI_THREADED)
		*threads = com.max_thread;
	return *threads;
}

/* same as check_threading but also returns a number of threads adapted to a
 * set size */
int limit_threading(threading_type *threads, int min_iterations_per_thread, size_t total_iterations) {
	if (*threads == MULTI_THREADED)
		*threads = com.max_thread;
	int max_chunks = total_iterations / min_iterations_per_thread;
	if (max_chunks < 1)
		max_chunks = 1;
	if (max_chunks < *threads) {
		siril_log_debug("limiting operation to %d threads (%d allowed)\n", max_chunks, *threads);
		return max_chunks;
	}
	return *threads;
}

/* we could use several threads on a single image if there are less workers
 * than available threads on the system, due to memory constraints.
 * This computes the number of threads each worker can use, distributing
 * max threads to all workers.
 */
int *compute_thread_distribution(int nb_workers, int max) {
	int *threads = malloc(nb_workers * sizeof(int));
	if (!threads) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	int base = max / nb_workers;
	int rem = max % nb_workers;
	siril_log_debug("distributing %d threads to %d workers\n", max, nb_workers);
	for (int i = 0; i < nb_workers; i++) {
		threads[i] = base;
		if (rem > 0) {
			threads[i]++;
			rem--;
		}
		if (threads[i] == 0)
			threads[i] = 1;
		siril_log_debug("thread %d has %d subthreads\n", i, threads[i]);
	}
	return threads;
}

/* Image processing worker and hooks */

/** Default memory check hook - ensures enough memory for mem_ratio * image size */
static int default_img_mem_hook(struct generic_img_args *args) {
	if (!args || !args->fit)
		return 1;

	gint64 required_mem = (gint64)(args->mem_ratio *
		args->fit->rx * args->fit->ry * args->fit->naxes[2] *
		(args->fit->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD)));

	gint64 available_mem = get_available_memory();

	if (required_mem > available_mem) {
		if (args->verbose)
			siril_log_error(_("Not enough memory for operation: need %.1f MB, have %.1f MB\n"), (double)required_mem / BYTES_IN_A_MB, (double)available_mem / BYTES_IN_A_MB);
		return 1;
	}

	if (args->verbose)
		siril_log_debug("Memory check passed: need %.1f MB, have %.1f MB\n",
			(double)required_mem / BYTES_IN_A_MB, (double)available_mem / BYTES_IN_A_MB);
	return 0;
}

static int default_mask_mem_hook(struct generic_mask_args *args) {
	if (!args || !args->fit)
		return 1;

	gint64 required_mem;
	if (args->fit->mask) {
		required_mem = (gint64)(args->mem_ratio *
			args->fit->rx * args->fit->ry * (args->fit->mask->bitpix >> 3));
	} else {
		required_mem = (gint64) (args->mem_ratio * args->fit->rx * args->fit->ry * 4); // worst case
	}

	/* The worker's swap path (fit == gfit) copies the mask before the hook
	 * runs; the ratio describes the hook's own working set. */
	if (args->fit == gfit && args->fit->mask)
		required_mem += (gint64) args->fit->rx * args->fit->ry
			* (args->fit->mask->bitpix >> 3);

	gint64 available_mem = get_available_memory();

	if (required_mem > available_mem) {
		if (args->verbose)
			siril_log_error(_("Not enough memory for operation: need %.1f MB, have %.1f MB\n"), (double)required_mem / BYTES_IN_A_MB, (double)available_mem / BYTES_IN_A_MB);
		return 1;
	}

	if (args->verbose)
		siril_log_debug("Memory check passed: need %.1f MB, have %.1f MB\n",
			(double)required_mem / BYTES_IN_A_MB, (double)available_mem / BYTES_IN_A_MB);
	return 0;
}

/** Default idle function to end generic image processing */
gboolean end_generic_image(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args*) p;
	stop_processing_thread();
	free_generic_img_args(args);
	return FALSE;
}

void free_generic_mask_args(struct generic_mask_args *args) {
	if (!args)
		return;
	if (args->user)
		destroy_any_args(args->user);
	free(args);
}

gboolean end_generic_mask(gpointer p) {
	struct generic_mask_args *args = (struct generic_mask_args*) p;
	stop_processing_thread();
	gui_iface.on_mask_state_changed();
	/* The mask worker modified the mask data and does not remap the display,
	 * so the tinted image vports are stale: request the tint remap. */
	gui_iface.queue_redraw_mask(TRUE);
	free_generic_mask_args(args);
	return FALSE;
}

/* A job that was started on @fit is ready to install its result there: is this
 * still an image of the document?  It may have ceased to be the active layer. */
static gboolean job_target_exists(const fits *fit) {
	if (fit == gfit)
		return TRUE;
	flis_stack_reader_lock();
	const gboolean found = is_current_image_flis() && flis_layer_get_by_fit(fit);
	flis_stack_reader_unlock();
	return found;
}

gboolean end_generic_image_update_gfit(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args*) p;
	stop_processing_thread();
	gfit_modified_update_gui();
	if (args->has_mask)
		/* generic_image_worker already ran notify_gfit_data_modified() with
		 * the final mask in place, so the tints are current: only the mask
		 * vport buffer needs refreshing. */
		gui_iface.queue_redraw_mask(FALSE);
	free_generic_img_args(args);
	return FALSE;
}

gboolean end_generic_image_reset_cursor(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args*) p;
	stop_processing_thread();
	free_generic_img_args(args);
	gui_iface.set_busy(FALSE);
	return FALSE;
}

/** Free generic_img_args structure */
void free_generic_img_args(struct generic_img_args *args) {
	if (!args)
		return;
	if (args->user)
		destroy_any_args(args->user);
	free(args);
}

FAST_MATH_PUSH
void blend_fits_with_mask(fits* fit, fits* orig) {
	size_t npixels = fit->rx * fit->ry;
	mask_t *mask = fit->mask;

	if (!mask || !mask->data)
		return;

	uint8_t bitpix = mask->bitpix;

	if (fit->type == DATA_USHORT) {

		for (int chan = 0; chan < fit->naxes[2]; chan++) {
			WORD *ocdata = orig->pdata[chan];
			WORD *fcdata = fit->pdata[chan];

			switch (bitpix) {

			case 8: {
				uint8_t * restrict m = (uint8_t*)mask->data;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					uint32_t temp =
						fcdata[i] * m[i] +
						ocdata[i] * (255 - m[i]);
					fcdata[i] = (temp + 127) / 255;
				}
				break;
			}

			case 16: {
				uint16_t * restrict m = (uint16_t*)mask->data;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					uint32_t alpha = m[i];          // 0..65535
					uint32_t temp =
						fcdata[i] * alpha +
						ocdata[i] * (65535 - alpha);
					fcdata[i] = (temp + 32767) / 65535; // no overflow
				}
				break;
			}

			case 32: {
				float * restrict m = (float*)mask->data;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					float alpha = m[i];
					float origv = ocdata[i];
					float blend = fcdata[i] - origv;
					float out = origv + alpha * blend;
					if (out < 0.f) out = 0.f;
					if (out > 65535.f) out = 65535.f;
					fcdata[i] = (WORD)(out + 0.5f);
				}
				break;
			}

			default:
				return;
			}
		}

	} else {

		for (int chan = 0; chan < fit->naxes[2]; chan++) {
			float *ocdata = orig->fpdata[chan];
			float *fcdata = fit->fpdata[chan];

			switch (bitpix) {

			case 8: {
				uint8_t * restrict m = (uint8_t*)mask->data;
				const float scale = 1.0f / 255.0f;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					float alpha = m[i] * scale;
					float origv = ocdata[i];
					fcdata[i] = origv + alpha * (fcdata[i] - origv);
				}
				break;
			}

			case 16: {
				uint16_t * restrict m = (uint16_t*)mask->data;
				const float scale = 1.0f / 65535.0f;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					float alpha = m[i] * scale;
					float origv = ocdata[i];
					fcdata[i] = origv + alpha * (fcdata[i] - origv);
				}
				break;
			}

			case 32: {
				float * restrict m = (float*)mask->data;
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread)
#endif
				for (size_t i = 0; i < npixels; i++) {
					float alpha = m[i];
					float origv = ocdata[i];
					fcdata[i] = origv + alpha * (fcdata[i] - origv);
				}
				break;
			}

			default:
				return;
			}
		}
	}
}
FAST_MATH_POP

/* Hand @args to its completion, which frees it and releases the processing
 * thread.  Every exit of generic_image_worker that owns its args must come
 * through here: siril_add_idle() does nothing when a script is running, so
 * using it directly for a command would leave the thread marked busy. */
static void img_worker_complete(struct generic_img_args *args) {
	if (args->command) {
		if (com.headless) {
			stop_processing_thread();
			free_generic_img_args(args);
		} else if (args->command_updates_gfit) {
			// commands do not use custom idles and the generic ones must run synchronously
			gui_iface.execute_idle_sync(end_generic_image_update_gfit, args);
		} else {
			gui_iface.execute_idle_sync(end_generic_image, args);
		}
	} else if (args->idle_function) {
		siril_add_idle(args->idle_function, args);
	} else {
		siril_add_idle(end_generic_image_update_gfit, args);
	}
}

/* An operation works on the image or layer on which it was started.  Nothing can
 * select another one while it runs; if that happened before it came here, as a
 * command can wait a long time for its turn, it is not carried out at all. */
gboolean operation_target_was_left(const fits *fit, const char *desc) {
	if (fit == gfit || !job_target_exists(fit))
		return FALSE;
	siril_log_error(_("%s: not carried out, because another layer was selected before it could start\n"),
			desc ? desc : _("Operation"));
	return TRUE;
}

/* The exit shared by generic_image_worker's pre-flight guards.  They all run
 * before any lock is taken and before the hook, the undo save and the NDE
 * capture, so refusing here leaves the image and its history untouched;
 * finishing through the same idle the normal path uses is what hands `args`
 * back to be freed.  Takes ownership of @desc. */
static gpointer img_worker_refuse(struct generic_img_args *args,
                                  gboolean use_swap, gchar *desc) {
	args->retval = 1;
	if (use_swap && processing_script_kind() == NOT_A_SCRIPT)
		gui_iface.set_suppress_redraws(FALSE);
	gui_iface.set_progress(PROGRESS_RESET, NULL);
	img_worker_complete(args);
	g_free(desc);
	return GINT_TO_POINTER(1);
}

/* The preview of a step that is edited works under the mask of that step, not
 * under the one the image has now.  @lent: @work had its own mask, now in @own,
 * replaced, and gets it back later. */
static gboolean lend_step_mask(struct generic_img_args *args, const rectangle *rect,
		fits *work, gboolean *lent, mask_t **own, gboolean *own_active) {
	mask_t *mask = work->mask;
	const gboolean active = work->mask_active;
	gboolean masked = FALSE;
	if (!nde_amend_preview_mask(args->op, rect, work, &masked))
		return TRUE;
	*lent = TRUE;
	*own = mask;
	*own_active = active;
	args->mask_aware = masked;
	if (masked && !work->mask) {
		siril_log_error(_("The mask of this step does not fit the image\n"));
		return FALSE;
	}
	return TRUE;
}

/* Blend the result of an operation, in fit, with the original image according
 * to the mask of fit.  The operation may have changed the type of the image:
 * the original pixels are then converted, in a copy as others may be reading
 * them. */
static int apply_mask_to_result(fits *fit, fits *orig) {
	if (!fit->mask || !fit->mask->data)
		return 0;
	if (fit->rx != orig->rx || fit->ry != orig->ry || fit->naxes[2] != orig->naxes[2]) {
		siril_log_error(_("The operation changed the size of the image, the mask can't be applied\n"));
		return 1;
	}
	const gboolean widened = fits_is_8bit(orig) && fit->type == DATA_USHORT && !fits_is_8bit(fit);
	if (fit->type == orig->type && !widened) {
		blend_fits_with_mask(fit, orig);
		return 0;
	}

	size_t npixels = orig->naxes[0] * orig->naxes[1], ndata = npixels * orig->naxes[2];
	fits converted = { 0 };
	converted.type = fit->type;
	if (fit->type == DATA_FLOAT)
		converted.fdata = orig->orig_bitpix == BYTE_IMG ?
			ushort8_buffer_to_float(orig->data, ndata) :
			ushort_buffer_to_float(orig->data, ndata);
	else if (widened) {
		converted.data = malloc(ndata * sizeof(WORD));
		if (converted.data)
			memcpy(converted.data, orig->data, ndata * sizeof(WORD));
	} else converted.data = float_buffer_to_ushort(orig->fdata, ndata);
	if (!converted.fdata && !converted.data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	for (int chan = 0; chan < orig->naxes[2]; chan++) {
		if (fit->type == DATA_FLOAT)
			converted.fpdata[chan] = converted.fdata + chan * npixels;
		else converted.pdata[chan] = converted.data + chan * npixels;
	}
	if (widened) {
		memcpy(converted.naxes, orig->naxes, sizeof orig->naxes);
		converted.orig_bitpix = BYTE_IMG;
		fits_widen_8bit(&converted);
	}
	blend_fits_with_mask(fit, &converted);
	free(converted.fdata);
	free(converted.data);
	return 0;
}

/** Main generic image worker function
 * Works with a single image, optionally using multiple threads for processing
 */
gpointer generic_image_worker(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	struct timeval t_start, t_end;

	assert(args);
	assert(args->fit);
	/* Populate image_hook/log_hook/description/mem_ratio from args->op (if any)
	 * before anything reads those fields. No-op for un-migrated sites. */
	op_descriptor_fill_img_args(args);
	assert(args->image_hook);
	/* Replay records apply to a PRIVATE fits only: the non-swap path is what makes undo, NDE capture and
	 * the HISTORY fallback skip without further gating. */
	g_assert(!args->nde_replay || args->fit != gfit);

	/* Stack copies of args fields — args is freed by the sync-idle at
	 * the end of the function, so anything used past that point must be
	 * a local. */
	fits *argfit = args->fit;
	gboolean argpreview = args->for_preview;
	gboolean arg_skip_undo = args->skip_generic_undo;
	gboolean arg_update_gfit = args->command_updates_gfit;
	gboolean verbose = (args->verbose || !args->for_preview) && !args->nde_replay;
	gchar* desc = g_strdup(args->description);

	if (!args->nde_replay && !args->not_shown && operation_target_was_left(argfit, desc)) {
		args->retval = 1;
		return img_worker_refuse(args, FALSE, desc);
	}
	/* From here on, only this says whether the job is about the image: neither
	 * gfit nor the active layer are asked again */
	const gboolean on_image = argfit == gfit;

	/* Region preview (the ROI model, core/siril.h).  DERIVED here, never
	 * passed in: an op declares only that it CAN be computed on a
	 * sub-rectangle (OP_ROI_CAPABLE), and this is the single place that
	 * decides whether a given run is one.  Deriving it is what removes the
	 * class of drift where a dialog's fit and its flag disagreed.
	 *
	 * for_preview is the load-bearing term.  For a dialog with no live
	 * preview it is the BUTTON discriminator — "Preview ROI" sets it, Apply
	 * does not — which is what makes "the ROI is a preview scope, never an
	 * edit scope" true rather than aspirational.  It is also what keeps
	 * commands, scripts and replays full-image.
	 *
	 * Both the descriptor AND the dialog have to agree.  The descriptor says
	 * what the op can do; roi_operation_supports() is what the ROI overlay
	 * colour shows the user, and a dialog can withhold it for the session it
	 * is in (an amend-mode editor previews full-image against the pre-record
	 * backup).  Region-scoping a run the overlay says is not region-scoped
	 * would make the outline a lie. */
	rectangle roi_rect = { 0 };
	args->for_roi = FALSE;
	if (args->for_preview && !args->nde_replay && on_image
	    && op_descriptor_is_roi_capable(args->op)
	    && !com.headless && processing_script_kind() == NOT_A_SCRIPT
	    && gui_iface.roi_is_active()
	    && gui_iface.roi_operation_supports()
	    && gui_iface.roi_active_layer_rect(&roi_rect)) {
		args->for_roi = TRUE;
		args->roi_rect = roi_rect;
	}
	const gboolean for_roi = args->for_roi;
	fits *roi_work = NULL;    /* region preview: the crop the hook runs on,
	                           * pasted back into gfit afterwards. */
	/* The crop actually taken: roi_rect grown by the op's halo and clipped to
	 * the image.  The hook sees this; only roi_rect is written back, so the
	 * halo extends the input and never shrinks what the user sees. */
	rectangle roi_grown = roi_rect;
	/* Non-NULL when this preview is a dialog amending a history record whose
	 * SUCCESSORS can be recomputed on the rectangle too (nde_replay.h).  Held
	 * across the hook so the halo the crop was grown by and the records
	 * replayed into it come from one snapshot of the tail. */
	nde_region_tail *roi_tail = NULL;

	/* FLIS geometry-op undo capture: when geometry_changing is set AND a FLIS
	 * is loaded, route the undo entry through undo_save_flis_layer_full so the
	 * active layer's pixels, pmask, lmask and props are reverted together.
	 * The pre-op lmask and props are captured below (before the hook mutates
	 * them) and consumed in the post-hook undo block. */
	gboolean geom_flis = args->geometry_changing && on_image
	                     && is_current_image_flis()
	                     && !args->skip_generic_undo && !args->for_preview && !com.script;
	flis_layer_t      *geom_active     = NULL;
	flis_layer_props_t geom_pre_props  = { 0 };
	layermask_t       *geom_pre_lmask  = NULL;

	/* The layer geometry the hook evolves along with the pixels (see
	 * processing.h).  Private copies, installed at the swap: the display keeps
	 * reading the live layer while the hook runs, and a mask or position that
	 * changed before the pixels did would not fit them. */
	gboolean     geom_carried = FALSE;
	/* The pixels in gfit are those of a history step for a script that runs
	 * again, not of the layer: its position and masks stay as they are. */
	const gboolean lent = on_image && !args->nde_replay
			&& processing_is_reserved_for_replay();
	gint         geom_old_x = 0, geom_old_y = 0;
	gint         geom_new_x = 0, geom_new_y = 0;
	layermask_t *geom_lmask = NULL;

	/* Where the layer is standing BEFORE the hook runs — half of the pre-op
	 * state the NDE baseline is seeded from (nde_state.h).  Captured here
	 * because the hook is what moves it, and NOT gated on the undo policy the
	 * way geom_pre_props is: a replay needs the starting position whether or
	 * not this run saved an undo entry, scripts included.  Its pixels are
	 * attached at capture time, below, once `orig` holds them. */
	nde_state nde_pre = { 0 };
	if (on_image && !for_roi && !args->nde_replay && is_current_image_flis()) {
		flis_layer_t *pos_lay = flis_layer_get_by_fit(argfit);
		if (pos_lay) {
			nde_pre.pos_x   = pos_lay->position_x;
			nde_pre.pos_y   = pos_lay->position_y;
			nde_pre.has_pos = TRUE;
		}
	}

	/* Job identity, resolved ONCE at job start.  Everything the post-swap
	 * bookkeeping needs to attribute the result — the NDE target item, the
	 * undo layer, the mask pin — is captured here, from the state the user
	 * actually launched the op against.  Re-reading the live globals after
	 * the swap raced the layers panel: a switch landing in the microseconds
	 * between the swap and the bookkeeping attributed the old layer's op to
	 * the new layer.  It also closes a non-race gap in the undo push: the
	 * pointer walk in undo_push_to can never match `orig` (a private
	 * snapshot), so generic-path FLIS entries carried no layer id and a
	 * later undo restored the pixels into whatever layer was active by
	 * then.  A job that survives the swap-point retarget guard necessarily
	 * ran against this identity: any intervening switch (even away and
	 * back) leaves the active layer equal to the one captured here. */
	gint job_item_id    = -1;                    /* NDE target (edit-at borrow aware) */
	gint job_undo_layer = FLIS_UNDO_LAYER_NONE;  /* undo attribution */
	gint job_pmask_id   = 0;                     /* mask-pin item id */
	if (on_image && !for_roi && !args->nde_replay) {
		job_item_id = nde_capture_target_item();
		if (is_current_image_flis()) {
			flis_layer_t *job_lay = flis_layer_get_by_fit(argfit);
			if (job_lay)
				job_undo_layer = job_lay->item_id;
			/* Same materialisation the capture block used to do post-swap,
			 * under the same effective condition (a mask the op will run
			 * under exists now, pre-hook, or not at all). */
			if (args->mask_aware && argfit->mask && argfit->mask_active)
				job_pmask_id = flis_layer_pmask_id(job_lay);
		}
	}

	/* Three processing strategies live in this one function:
	 *
	 *   Swap path (argfit == gfit, whole image) — the long-running
	 *   image_hook works on a private copy (`orig`).  gfit is left
	 *   untouched for the duration so the GUI can keep reading it;
	 *   readers (motion handlers, tile fills) hit the lock for ~µs only
	 *   at the swap point.  After the hook,
	 *   fits_swap_all_except_rwlock(gfit, orig) installs the result.  As
	 *   a happy side effect, `orig` then holds the pre-modification
	 *   image — exactly what undo_save_state() wants.  An aborted
	 *   swap-path op leaves gfit untouched (no swap on retval).
	 *
	 *   Region path (for_roi) — the same shape at a smaller scale: crop
	 *   the region out of the PRE-OP image, run the hook on the crop with
	 *   no lock held, then paste the result back into gfit under a brief
	 *   writer lock.  Nothing outside the rectangle changes, and no undo
	 *   entry or provenance record is created — a region run is a preview.
	 *
	 *   Non-swap path (argfit is some other fits) — keep the in-place
	 *   pattern.  Take args->fit's writer lock for the duration of the
	 *   hook.  The lock isn't on gfit, so it doesn't block GTK
	 *   main-thread readers.
	 *
	 * The 87-of-94 hook audit confirmed every image_hook operates only
	 * on its `fit` parameter, so passing `orig` instead of gfit on the
	 * swap path is safe. */
	gboolean use_swap = on_image && !for_roi;

	fits *orig = NULL;        /* original backup + (swap path) hook
	                           * working buffer.  After the swap it
	                           * holds the pre-op image — feed to
	                           * undo_save_state. */
	fits *hook_fit = argfit;  /* what the hook receives.  For swap
	                           * path becomes `orig`; non-swap stays
	                           * args->fit. */
	gchar *history = NULL;
	gchar *summary = NULL;
	gboolean undo_state = FALSE;
	/* The undo entry, built BEFORE the hook from the live fits and pushed only
	 * once the result is installed (undo.h, prepare / commit). */
	historic *undo_prep = NULL;
	/* The same for the history: before the result is installed */
	nde_stored stored = { 0 };
	/* Assigned below once hook_fit's mask state is known; declared here so
	 * the guard gotos above the assignment don't leave it indeterminate at
	 * the_end (never read on those paths — retval gates it — but the
	 * compiler cannot see that). */
	gboolean using_mask = FALSE;
	/* the mask of the image, while the working copy has that of an edited step */
	gboolean mask_lent = FALSE, own_mask_active = FALSE;
	mask_t *own_mask = NULL;
	gboolean nonswap_quiesced = FALSE;
	gboolean preview_cancelled = FALSE;

	/* Suppress viewport redraws for any op that writes gfit, so partial
	 * remap_index updates from background threads don't make it to the
	 * screen.  Swap path: gfit only changes at the swap point, but
	 * keeping the suppression spans that brief window cleanly. */
	if (use_swap && processing_script_kind() == NOT_A_SCRIPT)
		gui_iface.set_suppress_redraws(TRUE);

	if (!args->nde_replay)
		gui_iface.set_progress(PROGRESS_RESET, NULL);
	gettimeofday(&t_start, NULL);
	args->retval = 0;

	/* Refuse to run a GUI-initiated op while a layer GROUP row is selected
	 * in the FLIS panel: the op would silently apply to the active layer
	 * only, which is misleading when the user intends the whole group.
	 * Command/script invocations (args->command) are exempt — they target
	 * gfit explicitly and have no panel selection semantics.  No locks are
	 * held yet, so finish through the same idle the normal path uses (it
	 * owns and frees args). */
	if (!args->command && !args->nde_replay && is_current_image_flis()
	    && (gui_iface.flis_group_is_selected()
	        || gui_iface.flis_multi_is_selected())) {
		const gboolean multi = gui_iface.flis_multi_is_selected();
		siril_log_error(multi
		    ? _("%s: cannot apply with multiple layers selected — select a single layer.\n")
		    : _("%s: cannot apply to a layer group — select an individual layer.\n"),
		                desc ? desc : "Operation");
		gui_iface.message_dialog(SIRIL_MSG_ERROR,
		    multi ? _("Multiple Layers Selected") : _("Layer Group Selected"),
		    multi ? _("This operation cannot be applied to a multiple selection.\n"
		              "Please select a single layer.")
		          : _("This operation cannot be applied to a layer group.\n"
		              "Please select an individual layer."));
		return img_worker_refuse(args, use_swap, desc);
	}

	/* The dialog of a history step shows a preview, only its own previews may
	 * work on it. */
	if (!args->for_preview && !args->nde_replay && on_image
	    && nde_amend_refuses_op(desc)) {
		return img_worker_refuse(args, use_swap, desc);
	}

	/* A preview shows what the locked layer will not get, and a command may
	 * keep it. */
	if (!args->nde_replay && on_image
	    && nde_op_class_for(args->op ? args->op->id : NULL)->family != NDE_OPC_ANALYSIS
	    && flis_fit_lock_refuses_op(argfit, desc)) {
		return img_worker_refuse(args, use_swap, desc);
	}

	/* Same shape, different reason: canvas geometry on a layered document is
	 * not part of any one layer's lineage, so it cannot join an open edit
	 * history insertion point — and closing the point restores the true
	 * image, which would silently revert it (nde_replay.h). */
	if (args->geometry_changing && !args->nde_replay && on_image
	    && is_current_image_flis() && nde_edit_at_refuses_op(desc)) {
		return img_worker_refuse(args, use_swap, desc);
	}

	/* Same shape again: the op declares a colour model it needs and this
	 * image is the other one.  Without this the hooks answered for
	 * themselves and disagreed — PCC logged "will do nothing for monochrome
	 * images" and returned SUCCESS, so the worker went on to save undo and
	 * record a history step for an operation that did nothing; SCNR,
	 * saturation and unpurple had no check at all and would write through
	 * the G/B plane aliases a mono fits carries, corrupting it silently.
	 * Refusing here answers it once, before the hook, the undo save and the
	 * capture — nothing runs and nothing is recorded.
	 *
	 * A replay is exempt: documents saved before this guard existed can
	 * contain exactly the record it now prevents, and refusing mid-chain
	 * would make them unopenable to punish a step that did nothing. */
	if (args->op && !args->nde_replay) {
		const gboolean rgb = isrgb(argfit);
		if ((args->op->flags & OP_REQ_RGB) && !rgb) {
			siril_log_error(_("%s can only be applied to a colour image\n"),
			                desc ? desc : _("This operation"));
			return img_worker_refuse(args, use_swap, desc);
		}
		if ((args->op->flags & OP_REQ_MONO) && rgb) {
			siril_log_error(_("%s can only be applied to a monochrome image\n"),
			                desc ? desc : _("This operation"));
			return img_worker_refuse(args, use_swap, desc);
		}
	}

	/* The operation is not refused any more: from here on, all ends at the_end */
	if (args->geometry_changing && on_image && !args->for_preview
	    && !args->nde_replay && is_current_image_flis()) {
		flis_stack_reader_lock();
		const flis_layer_t *lay = flis_layer_get_by_fit(argfit);
		if (lay) {
			geom_carried = TRUE;
			geom_old_x = geom_new_x = lay->position_x;
			geom_old_y = geom_new_y = lay->position_y;
			geom_lmask = layermask_clone(lay->lmask);
			args->layer_pos_x = &geom_new_x;
			args->layer_pos_y = &geom_new_y;
			args->layer_lmask = &geom_lmask;
		}
		flis_stack_reader_unlock();
	}

	/* The operation works on the image, not on the preview of an open dialog.
	 * One that only measures shows the values of what is on the screen. */
	const gboolean takes_preview_out = on_image && !argpreview && !args->uncommitted
		&& !args->nde_replay
		&& nde_op_class_for(args->op ? args->op->id : NULL)->family != NDE_OPC_ANALYSIS;
	if (takes_preview_out)
		gui_iface.preview_op_begin();

	/* An operation that a script runs is a part of its step, unless it records
	 * itself.  Any other one, a preview too, ends the step of the script that
	 * changed the image last. */
	gboolean in_script_step = FALSE;
	gboolean script_undo = FALSE;   /* save an undo entry for the step */
	if (on_image && !args->nde_replay && !processing_is_reserved_for_replay()
			&& nde_op_class_for(args->op ? args->op->id : NULL)->family != NDE_OPC_ANALYSIS) {
		if (use_swap && !argpreview && !arg_skip_undo) {
			nde_script_command_works(TRUE);
			in_script_step = nde_script_step_begin(job_item_id, TRUE);
			if (!in_script_step)
				nde_script_command_works(FALSE);
		}
		if (!in_script_step) {
			if (argpreview)
				nde_script_step_close();
			else
				nde_script_step_close_for_record();
		} else {
			script_undo = !com.script && nde_script_step_needs_undo();
		}
	}

	g_rw_lock_reader_lock(&com.pref_rwlock);

	if (use_swap) {
		/* Swap path: snapshot gfit → orig under a brief reader lock,
		 * then drop the lock.  The hook runs on `orig` with no gfit
		 * lock held — readers on the GUI thread stay unblocked. */
		orig = calloc(1, sizeof(fits));
		if (!orig) {
			PRINT_ALLOC_ERR;
			args->retval = 1;
			goto the_end;
		}
		g_rw_lock_reader_lock(&argfit->rwlock);
		/* CP_DEEPCOPY gives the hook a fully independent snapshot,
		 * including WCS — WCS-dependent hooks (e.g. SPCC/PCC) read it
		 * via has_wcs(). A plain CP_COPYA copy would leave it NULL.
		 * CP_DEEPCOPY omits CP_ALLOC, so OR it in: orig is freshly
		 * calloc'd and its data buffer still needs allocating. */
		int rc = copyfits(argfit, orig, CP_DEEPCOPY | CP_ALLOC, -1);
		g_rw_lock_reader_unlock(&argfit->rwlock);
		if (rc) {
			siril_log_error(_("Failed to copy original image.\n"));
			args->retval = 1;
			goto the_end;
		}
		hook_fit = orig;
		/* The copy IS the current image as far as the hook is concerned, so
		 * the document's colour profile must be found from it. */
		icc_profile_add_stand_in(orig, NULL);
		if (argpreview && !args->nde_replay && !lend_step_mask(args, NULL, hook_fit,
				&mask_lent, &own_mask, &own_mask_active)) {
			args->retval = 1;
			goto the_end;
		}
	} else if (for_roi) {
		/* Region path: crop the region out of the pre-op image.  The
		 * source is get_preop_gfit(), not gfit, and that is what makes a
		 * live region preview idempotent — by the second slider tick gfit
		 * already holds the first tick's result inside the rectangle, so
		 * cropping gfit would compound the effect. */
		fits *roi_src = (fits *)gui_iface.get_preop_gfit();
		roi_work = calloc(1, sizeof(fits));
		if (!roi_work) {
			PRINT_ALLOC_ERR;
			args->retval = 1;
			goto the_end;
		}
		/* Grow by the op's declared halo, clipped to the image.  Clipping is
		 * not an approximation: a hook's own edge handling at the image
		 * border is what a full-image run would do there too. */
		int tail_halo = 0;
		roi_tail = nde_region_tail_begin(args->op, &tail_halo);
		const int halo = op_descriptor_roi_halo(args->op, args->user) + tail_halo;
		if (halo > 0) {
			const gint x0 = MAX(0, roi_rect.x - halo);
			const gint y0 = MAX(0, roi_rect.y - halo);
			const gint x1 = MIN((gint)roi_src->rx, roi_rect.x + roi_rect.w + halo);
			const gint y1 = MIN((gint)roi_src->ry, roi_rect.y + roi_rect.h + halo);
			roi_grown = (rectangle){ x0, y0, x1 - x0, y1 - y0 };
		}
		args->roi_rect = roi_grown;   /* what the hook is about to receive */
		int rc;
		if (roi_src == argfit) {
			g_rw_lock_reader_lock(&argfit->rwlock);
			rc = crop_fits_region(roi_src, &roi_grown, roi_work);
			g_rw_lock_reader_unlock(&argfit->rwlock);
		} else {
			/* The preview backup is written only from the GTK main
			 * thread, and only while no job is in flight. */
			rc = crop_fits_region(roi_src, &roi_grown, roi_work);
		}
		if (rc) {
			siril_log_error(_("Failed to copy original image.\n"));
			args->retval = 1;
			goto the_end;
		}
		hook_fit = roi_work;
		if (!args->nde_replay && !lend_step_mask(args, &roi_grown, hook_fit,
				&mask_lent, &own_mask, &own_mask_active)) {
			args->retval = 1;
			goto the_end;
		}
		/* Mask blending compares against the pre-hook pixels, which on this
		 * path the hook is about to overwrite in place.  Keep a copy, under
		 * the same condition (and in the same variable) as the non-swap
		 * path below, so the blend call itself needs no special case. */
		if (args->mask_aware && roi_work->mask && roi_work->mask_active) {
			orig = calloc(1, sizeof(fits));
			if (!orig) {
				PRINT_ALLOC_ERR;
				args->retval = 1;
				goto the_end;
			}
			if (copyfits(roi_work, orig, CP_ALLOC | CP_FORMAT | CP_COPYA | CP_COPYMASK, -1)) {
				siril_log_error(_("Failed to copy original image.\n"));
				args->retval = 1;
				goto the_end;
			}
		}
	} else {
		/* Non-swap path: writer-lock args->fit for the hook's
		 * duration (legacy in-place pattern).  Allocate orig as a
		 * pre-hook backup only when mask blending needs it — undo
		 * doesn't apply here (undo_state requires argfit == gfit).
		 *
		 * When args->fit IS the displayed image (previews, ROI), quiesce
		 * the lazy-tile materialise pool first: GRWLock has no writer
		 * preference, so this writer otherwise starves behind the pool's
		 * back-to-back reader-locked tile fills on a large image.
		 * Counting suppression — nests safely inside the swap-path
		 * suppression above.  Released at the non-swap unlock below. */
		nonswap_quiesced = on_image;
		if (nonswap_quiesced)
			gui_iface.set_suppress_redraws(TRUE);
		g_rw_lock_writer_lock(&argfit->rwlock);
		gboolean preview_using_mask = args->mask_aware && argfit->mask && argfit->mask_active;
		if (preview_using_mask) {
			orig = calloc(1, sizeof(fits));
			if (!orig) {
				PRINT_ALLOC_ERR;
				args->retval = 1;
				goto the_end;
			}
			if (copyfits(argfit, orig, CP_ALLOC | CP_FORMAT | CP_COPYA | CP_COPYMASK, -1)) {
				siril_log_error(_("Failed to copy original image.\n"));
				args->retval = 1;
				goto the_end;
			}
		}
	}

	using_mask = args->mask_aware && hook_fit->mask && hook_fit->mask_active;

	/* Capture pre-op layer state for the FLIS geometry undo path.  The hook
	 * has not run yet, so the active layer's lmask and props still hold their
	 * pre-op values; orig holds the pre-op pixel snapshot (swap path). */
	if (geom_flis && orig) {
		geom_active = flis_layer_get_by_fit(argfit);
		if (geom_active) {
			flis_layer_capture_props(geom_active, &geom_pre_props);
			geom_pre_lmask = layermask_clone(geom_active->lmask);
		} else {
			/* Active layer pointer unexpectedly missing — fall back to the
			 * plain undo path rather than silently dropping the undo entry. */
			geom_flis = FALSE;
		}
	}

	/* An unset (zero) max_threads means "use the whole machine"; callers only
	 * set it when they want fewer. Resolve it here so the hook always receives
	 * a usable positive count. */
	if (args->max_threads < 1)
		args->max_threads = com.max_thread;

	// Memory check
	if (args->mem_ratio > 0.0f) {
		if (default_img_mem_hook(args)) {
			args->retval = 1;
			goto the_end;
		}
	}

	/* Undo only applies on the swap path (argfit == gfit), not
	 * when previewing, running from a script, for a command of a python script
	 * after the first one (its step covers all its commands), or during an NDE
	 * replay (a replayed Tier-C script's cmd() ops reproduce existing
	 * history). */
	if (in_script_step && (!nde_script_step_store_start(desc)
			|| (args->geometry_changing && !nde_script_step_covers_layer(desc)))) {
		args->retval = 1;
		goto the_end;
	}
	if (in_script_step && args->geometry_changing)
		nde_script_step_note_geometry();
	undo_state = use_swap && !(args->skip_generic_undo || args->for_preview
	                           || com.script
	                           || (in_script_step && !script_undo)
	                           || processing_is_reserved_for_replay());
	if (undo_state && script_undo && nde_script_step_undo_from_start(desc, &undo_prep)) {
		if (!undo_prep) {
			undo_storage_refused(desc);
			args->retval = 1;
			goto the_end;
		}
	} else if (undo_state) {
		/* Built BEFORE the hook, from the LIVE fits under its reader lock,
		 * like the mask worker.  Building first
		 * is what lets a failure be decided before anything has changed,
		 * and lets a failed op leave both stacks alone.  The label is the
		 * log_hook summary, known only after the hook: set at commit. */
		int perr;
		g_rw_lock_reader_lock(&argfit->rwlock);
		if (geom_flis && geom_active) {
			/* Active-layer geometry: pixels + pmask + lmask + props
			 * together. */
			perr = undo_prepare_flis_layer_full(argfit, geom_active,
			                                    geom_pre_lmask, &geom_pre_props,
			                                    desc, &undo_prep);
			/* a later part of the step of a script can take the tint away */
			undo_prepared_set_changes(undo_prep, script_undo ? UNDO_POSITION | UNDO_TINT : UNDO_POSITION);
		} else {
			/* Explicit layer attribution, captured at job start: a layer
			 * switch during the hook cannot misattribute the entry. */
			perr = undo_prepare_state(argfit, job_undo_layer, desc, &undo_prep);
		}
		g_rw_lock_reader_unlock(&argfit->rwlock);
		/* The hook may change the document's colour profile, so every kind of
		 * entry carries the one from before it (NULL-safe on failure). */
		undo_prepared_set_icc(undo_prep, current_icc_profile(),
		                      current_image_color_managed());
		if (perr) {
			undo_storage_refused(desc);
			args->retval = 1;
			goto the_end;
		}
	}

	// Output print of operation description
	if (args->description && verbose) {
		gchar *desc_pretty = g_strdup_printf(_("%s: processing%s...\n"), args->description, using_mask ? _(" (mask active)"): "");
		siril_log_info("%s", desc_pretty);
		g_free(desc_pretty);
	}

	if (!args->nde_replay)
		gui_iface.set_progress(0.1f, _("Processing image..."));

	/* Run the image processing hook on hook_fit (orig on the swap path,
	 * args->fit on the non-swap path). */
	const gboolean was_8bit = fits_is_8bit(hook_fit);
	const int hook_failed = args->image_hook(args, hook_fit, args->max_threads);
	fits_limits_follow(hook_fit, was_8bit);
	if (hook_failed) {
		preview_cancelled = args->for_preview && processing_in_worker_thread()
			&& !processing_should_continue();
		if (preview_cancelled)
			siril_log_debug("%s: preview cancelled\n", args->description);
		else
			siril_log_error(_("%s image processing failed.\n"), args->description);
		args->retval = 1;
	} else if (lent && geom_carried && (geom_new_x != geom_old_x || geom_new_y != geom_old_y)) {
		siril_log_error(_("%s: this changes the position of the layer, which cannot be repeated by a script step\n"),
				args->description);
		args->retval = 1;
	} else {
		args->retval = 0;
		// Blend according to the mask
		if (using_mask) {
			siril_log_debug("Applying mask blend...\n");
			if (use_swap) {
				/* hook_fit (orig) now has the processed result; the
				 * "before" pixels live in argfit (still original since
				 * the snapshot above).  Brief reader lock just for
				 * the blend duration. */
				g_rw_lock_reader_lock(&argfit->rwlock);
				if (apply_mask_to_result(hook_fit, argfit))
					args->retval = 1;
				g_rw_lock_reader_unlock(&argfit->rwlock);
			} else if (orig) {
				/* On the non-swap path orig is the pre-hook backup, allocated
				 * exactly when masking is active (preview_using_mask), which is
				 * the same condition as using_mask since hook_fit == argfit
				 * here - so orig is non-NULL. Guard explicitly to make that
				 * invariant safe (and silence the static-analysis null deref). */
				if (apply_mask_to_result(hook_fit, orig))
					args->retval = 1;
			}
		}

		// Generate the message used for undo label and HISTORY
		history = args->log_hook ? args->log_hook(args->user, DETAILED): g_strdup(args->description);
		if (undo_state)
			summary = args->log_hook ? args->log_hook(args->user, SUMMARY): g_strdup(args->description);
	}

the_end:;

	int retval = args->retval;
	if (mask_lent) {
		if (hook_fit->mask)
			free_mask(hook_fit->mask);
		hook_fit->mask = own_mask;
		hook_fit->mask_active = own_mask_active;
	}
	/* Capture mask state from hook_fit (post-hook state).  On the swap
	 * path this is what gfit will hold after the swap. */
	args->has_mask = (hook_fit->mask != NULL);

	/* Fallback HISTORY card — append to hook_fit so the entry rides
	 * through the swap onto gfit (swap path), or lands directly on
	 * args->fit (non-swap path).  Skipped when undo_save_state() will
	 * persist its own log_hook entry, or when the caller has its own
	 * skip_generic_undo flow. */
	const gboolean becomes_step = use_swap && !in_script_step && !arg_skip_undo && !argpreview
			&& !processing_is_reserved_for_replay();
	gboolean append_history_fallback =
	    !retval && !(undo_state && orig) && !arg_skip_undo && arg_update_gfit;
	if (append_history_fallback && !becomes_step) {
		if (!in_script_step)     /* the step has the card then */
			hook_fit->history = g_slist_append(hook_fit->history, g_strdup(history));
		update_fits_header(hook_fit);
	}

	/* Install the result + release locks.
	 *
	 * Swap path: a microsecond writer-lock window covers
	 * fits_swap_all_except_rwlock — the only point at which gfit's
	 * contents actually change.  On failure we skip the swap so an
	 * aborted op leaves gfit pristine.  After the swap, `orig` holds
	 * the pre-op image (perfect undo source).
	 *
	 * Region path: paste the crop back over exactly the rectangle it came
	 * from, under the same brief writer-lock window.
	 *
	 * Non-swap path: just release the long-held writer lock on
	 * args->fit.
	 *
	 * The unlock-then-housekeeping ordering is also load-bearing for
	 * deadlock avoidance: holding the writer lock across the
	 * execute_idle_sync() further down would self-deadlock the main
	 * thread (motion handlers take the reader lock), and
	 * notify_gfit_data_modified() reaches the display remap, which takes
	 * gfit's rwlock as a reader — re-entering it from the thread holding
	 * the writer lock deadlocks. */
	const gboolean records = becomes_step;
	const gint mask_item = is_current_image_flis() ? job_pmask_id : NDE_ITEM_PLAIN_MASK;
	if (use_swap) {
		if (!retval && !argpreview) {
			gboolean ok = TRUE;
			g_rw_lock_reader_lock(&argfit->rwlock);
			if (records) {
				nde_pre.pix = argfit;
				ok = nde_store_baseline_at(&stored, &nde_pre, job_item_id)
					&& (!using_mask || nde_store_mask_of(&stored, argfit, mask_item));
				/* A step without parameters cannot be calculated again */
				if (ok && (!args->op || !args->op->serialize || (using_mask && !mask_item)))
					ok = nde_store_result(&stored, hook_fit);
			}
			if (ok && !undo_prep && !lent && is_current_image_flis()
			    && (geom_carried || hook_fit->rx != argfit->rx || hook_fit->ry != argfit->ry)) {
				const flis_layer_t *lay = flis_layer_get_by_fit(argfit);
				ok = !lay || undo_keep_lmask(lay);
			}
			if (ok && args->store_hook)
				ok = args->store_hook(args, hook_fit);
			g_rw_lock_reader_unlock(&argfit->rwlock);
			if (!ok) {
				undo_storage_refused(desc);
				args->retval = retval = 1;
			}
		}
		if (!retval) {
			/* On a FLIS image the active layer can be switched while the
			 * hook runs (nothing gates the layers panel during processing).
			 * The result belongs to the layer that this job was started on:
			 * lock argfit and swap into it, NOT into the possibly
			 * retargeted gfit.  Only what goes on with gfit when the job is
			 * over must be discarded then: a preview, and an operation whose
			 * caller records it. */
			/* Quiesce around the micro swap window too: the swap-path
			 * suppression above is skipped for script/python-driven jobs,
			 * whose GUI can still have the pool churning.  Counting —
			 * a redundant bracket under the existing suppression is
			 * harmless. */
			gui_iface.set_suppress_redraws(TRUE);
			g_rw_lock_writer_lock(&argfit->rwlock);
			gboolean retargeted = !job_target_exists(argfit) ||
				((argpreview || arg_skip_undo) &&
				 (gfit != argfit || flis_gfit_retarget_in_progress()));
			layermask_t *old_lmask = NULL;
			if (!retargeted) {
				fits_swap_all_except_rwlock(argfit, orig);
				if (lent) {
					;
				} else if (geom_carried) {
					/* Lock order: fits, then stack. */
					flis_stack_writer_lock();
					flis_layer_t *lay = flis_layer_get_by_fit(argfit);
					if (lay) {
						/* As a move, so that the layer being dragged
						 * during the job is not undone. */
						if (!undo_prep)
							undo_layer_resized(lay, geom_new_x - geom_old_x, geom_new_y - geom_old_y);
						lay->position_x += geom_new_x - geom_old_x;
						lay->position_y += geom_new_y - geom_old_y;
						old_lmask = lay->lmask;
						lay->lmask = geom_lmask;
						if (!lay->lmask)
							lay->lmask_item_id = 0;
						geom_lmask = NULL;
					}
					flis_stack_writer_unlock();
				} else if (is_current_image_flis() && !args->for_preview) {
					/* Not a geometry operation, so it should not have
					 * resized the layer. */
					flis_stack_writer_lock();
					flis_layer_t *lay = flis_layer_get_by_fit(argfit);
					if (lay && (orig->rx != argfit->rx || orig->ry != argfit->ry) && !undo_prep)
						undo_layer_resized(lay, 0, 0);
					/* it fits the later pixels while steps are inserted */
					if (nde_true_image(argfit) == argfit)
						flis_layer_drop_unfitting_lmask(lay);
					flis_stack_writer_unlock();
				}
			}
			g_rw_lock_writer_unlock(&argfit->rwlock);
			layermask_free_deferred(old_lmask);
			gui_iface.set_suppress_redraws(FALSE);
			/* A whole-image result: gfit may now differ from the preview
			 * backup everywhere, so drop any region it was holding. */
			gui_iface.preview_note_gfit_change(NULL);
			if (retargeted) {
				siril_log_message(_("%s: the active layer changed during processing, discarding the result.\n"),
						desc ? desc : _("Operation"));
				args->retval = 1;
				retval = 1;
			}
		}
	} else if (for_roi) {
		if (!retval) {
			/* Amend preview: replay the amended record's SUCCESSORS over the
			 * crop, so inside the rectangle the user sees the whole chain and
			 * not just the step being edited.  The crop was grown by their
			 * halos as well as this op's, so the requested rectangle is still
			 * computed from full context.
			 *
			 * The nested worker takes com.pref_rwlock's reader lock, which
			 * this one already holds — recursive read locks are explicitly
			 * permitted by GRWLock.
			 *
			 * A partial failure is pasted anyway: the rectangle then shows
			 * what the rest of the image is showing, which beats a frozen
			 * preview.  nde_region_tail_apply logs it once and disarms. */
			if (roi_tail)
				nde_region_tail_apply(roi_tail, roi_work, &roi_grown,
				                      args->max_threads);
			/* A hook may hand back a different pixel type than it was
			 * given (deconvolution normalises to float internally).  A
			 * region preview replaces a rectangle, so it cannot change
			 * gfit's type the way a swap can — coerce the result back. */
			if (roi_work->type != argfit->type) {
				const size_t n = (size_t)roi_work->rx * roi_work->ry * roi_work->naxes[2];
				if (argfit->type == DATA_FLOAT) {
					fit_replace_buffer(roi_work,
					        roi_work->bitpix == BYTE_IMG ?
					            ushort8_buffer_to_float(roi_work->data, n) :
					            ushort_buffer_to_float(roi_work->data, n),
					        DATA_FLOAT);
				} else {
					fit_replace_buffer(roi_work,
					        float_buffer_to_ushort(roi_work->fdata, n), DATA_USHORT);
					if (argfit->bitpix == BYTE_IMG) {
						for (size_t i = 0; i < n; i++)
							roi_work->data[i] >>= 8;
						roi_work->bitpix = BYTE_IMG;
					}
				}
			}
			gui_iface.set_suppress_redraws(TRUE);
			g_rw_lock_writer_lock(&argfit->rwlock);
			/* Same retarget check as the swap path, for the same reason:
			 * roi_rect was translated against the layer this job started
			 * on.  Dropping a preview is the right outcome — unlike a
			 * discarded apply it needs no error, the next tick redraws. */
			/* Write back ONLY the requested rectangle.  With a halo the
			 * hook's result is larger than that, and its outer ring is the
			 * part computed from truncated context — exactly what the halo
			 * exists to keep out of the image. */
			fits roi_inner = { 0 };
			fits *to_paste = roi_work;
			if (memcmp(&roi_grown, &roi_rect, sizeof(rectangle))) {
				const rectangle inner = { roi_rect.x - roi_grown.x,
				                          roi_rect.y - roi_grown.y,
				                          roi_rect.w, roi_rect.h };
				if (crop_fits_region(roi_work, &inner, &roi_inner))
					to_paste = NULL;
				else
					to_paste = &roi_inner;
			}
			gboolean pasted = FALSE;
			if (!to_paste)
				siril_log_error(_("%s image processing failed.\n"), args->description);
			else if (gfit == argfit && !flis_gfit_retarget_in_progress())
				pasted = !paste_fits_region(to_paste, argfit, &roi_rect);
			else
				siril_log_debug("region preview discarded: the active layer changed\n");
			clearfits(&roi_inner);
			/* Tell the preview module what changed, so its next restore copies
			 * back one rectangle instead of the whole image.  Only a paste that
			 * actually happened may be reported; anything else must leave the
			 * conservative "assume all" answer in place. */
			gui_iface.preview_note_gfit_change(pasted ? &roi_rect : NULL);
			g_rw_lock_writer_unlock(&argfit->rwlock);
			gui_iface.set_suppress_redraws(FALSE);
		}
	} else {
		g_rw_lock_writer_unlock(&argfit->rwlock);
		if (nonswap_quiesced)
			gui_iface.set_suppress_redraws(FALSE);
	}
	g_rw_lock_reader_unlock(&com.pref_rwlock);

	/* NDE replay: the driver called us directly inside its own job and
	 * owns args — no idles, no stop_processing_thread, no progress, no
	 * notify.  Everything undo/capture/HISTORY/display-related above was
	 * skipped via the non-swap path (asserted at entry).  Free only the
	 * locals this invocation created. */
	if (args->nde_replay) {
		undo_discard(undo_prep);   /* never built on this path; belt and braces */
		g_free(summary);
		g_free(history);
		g_free(desc);
		if (orig) {
			clearfits(orig);
			free(orig);
		}
		return GINT_TO_POINTER(retval);
	}
	/* A replay is never a region run (asserted at entry), so roi_work is
	 * necessarily NULL above. */

	/* Geometry hooks reframe the WCS of their private copy, so annotations
	 * can only be reprojected once the swap has installed it in gfit.
	 * After the swap, orig holds the pre-op image. */
	if (use_swap && !retval && args->op && (args->op->flags & OP_GEOMETRY_CHANGING)
			&& has_wcs(orig)) {
		refresh_annotations(!has_wcs(argfit));
	}

	/* Carry out data updates (statistics, histograms, update Cairo
	 * buffers in GUI mode).  Only invoke on success; on failure gfit
	 * was not validly modified.  Runs outside the writer-lock window.
	 * Swap path: skip when a layer switch retargeted gfit AFTER the
	 * successful swap — the display now shows a different layer and the
	 * switch's own reconciliation refreshes it.  Best-effort (unlocked
	 * pointer read): a refresh that slips through is redundant work, not
	 * a correctness problem, which is why the bookkeeping below does NOT
	 * use this check — it relies on the identity captured at job start. */
	gboolean still_current = (!use_swap && !for_roi && !args->not_shown)
			|| (gfit == argfit && !flis_gfit_retarget_in_progress());
	if (!retval) {
		if (still_current) {
			/* The refresh drops the statistics.  Keep those of an operation
			 * that only measures: scripts ask for them after "stat". */
			imstats *measured[3] = { NULL };
			const gboolean keep = use_swap && args->op
				&& nde_op_class_for(args->op->id)->family == NDE_OPC_ANALYSIS;
			for (int i = 0; keep && i < MIN(argfit->naxes[2], 3); i++)
				measured[i] = get_stats_of_fit(argfit, i);
			notify_active_layer_modified();
			for (int i = 0; i < 3; i++) {
				if (measured[i])
					add_stats_to_fit(argfit, i, measured[i]);
				free_stats(measured[i]);
			}
		} else if (!argpreview && !args->not_shown) {
			siril_log_message(_("%s: applied to the layer on which it was started\n"),
					desc ? desc : _("Operation"));
			notify_gfit_data_modified();	/* a part of the composite */
		}
	}

	/* NDE provenance capture.  Same gate as undo below
	 * EXCEPT com.script: scripts must leave provenance — the script
	 * exclusion on undo exists for swap-file cost, not correctness.  Must
	 * run before the completion idle is scheduled: the idle frees args
	 * (including args->user, which serialize() reads).  Strings are
	 * prepared here; the append itself is a few pointer ops under the
	 * leaf mutex. */
	gint64 nde_rec_id = 0;
	/* Not in a replay: the commands of a script that runs again work on gfit, and
	 * reproduce existing records.  A command of a script is recorded with the rest of
	 * what the script does. */
	if (!retval && records) {
		const op_descriptor *op = args->op;
		/* An analysis op measures the image and reports; it must never write a
		 * record, and today that holds only because every one of its call sites
		 * remembers to pass skip_generic_undo (or for_preview).  A site that
		 * forgets would put a step in the user's history that changed nothing
		 * and, lacking a serializer, would freeze every earlier step behind it.
		 * The family says what the op IS, so the guarantee can live here once
		 * instead of at twenty call sites. */
		g_warn_if_fail(nde_op_class_for(op ? op->id : NULL)->family
		               != NDE_OPC_ANALYSIS);
		gchar *nde_summary = args->log_hook ?
				args->log_hook(args->user, SUMMARY) : g_strdup(args->description);
		/* The swap put the pre-op pixels in `orig`; the position half was taken
		 * at job start.  A borrowing state — `orig` stays the caller's. */
		nde_pre.pix = orig;
		nde_capture_req req = {
			.op          = op,
			.user        = args->user,
			.summary     = nde_summary,
			.cards       = history,
			.tier        = NDE_DERIVE,
			.scope       = NDE_DERIVE,
			.target_item = job_item_id,
			/* After the swap, `orig` holds the pre-op pixels — the baseline
			 * for replaying this item's chain — completing the pre-op state
			 * whose position was taken at job start. */
			.pre         = &nde_pre,
			/* The swap installed the post-op pixels into argfit, which still
			 * points at the job's layer's fits even if a switch retargeted
			 * gfit since; the global could already name another layer's. */
			.post        = argfit,
			.mask_active = using_mask,
			/* The mask item is the one step 3 allocated, resolved at JOB START
			 * (job_pmask_id) rather than from the live active layer, so a
			 * mid-job layer switch cannot retarget the pin.  This is the one
			 * place that differs from the dialog captures, which pass
			 * NDE_MASK_LIVE. */
			.mask_item   = mask_item,
			/* hook_fit carries the mask the op actually ran under — not
			 * necessarily argfit, and not gfit. */
			.mask_src    = hook_fit,
			.stored      = &stored,
		};
		nde_rec_id = nde_capture(&req);
		g_free(nde_summary);
		if (append_history_fallback) {     /* the step is the card */
			g_rw_lock_writer_lock(&argfit->rwlock);
			if (!nde_rec_id)
				argfit->history = g_slist_append(argfit->history, g_strdup(history));
			update_fits_header(argfit);
			g_rw_lock_writer_unlock(&argfit->rwlock);
		}
	}

	if (in_script_step && !retval && !args->skip_generic_undo)
		nde_script_add_card(NULL, history);
	if (!retval && args->record_hook)
		args->record_hook(args);
	if (retval)
		nde_stored_withdraw(&stored);
	else
		nde_stored_done(&stored);

	/* Cairo buffers are up to date; re-enable full viewport redraws so the
	 * completion idle paints the updated image.  Same gate as the matching
	 * suppress at worker entry — suppression is COUNTING now, so an
	 * unpaired release would steal an enclosing section's suppression. */
	if (use_swap && processing_script_kind() == NOT_A_SCRIPT)
		gui_iface.set_suppress_redraws(FALSE);

	/* before the completion idle, which can start a preview */
	if (takes_preview_out)
		gui_iface.preview_op_end(!retval);

	// Cleanup / idles
	img_worker_complete(args);

	// Everything below here must avoid using args as it will be cleared in the idle function
	// (or headless path).
	// We do other widget updates here after the idle has been added, so that we don't get
	// early redraws

	if (preview_cancelled) {
		gui_iface.set_progress(PROGRESS_RESET, NULL);
	} else if (retval) {
		gui_iface.set_progress(PROGRESS_RESET, _("Image processing failed. Check the log."));
	} else {
		gui_iface.set_progress(PROGRESS_DONE, _("Image processing succeeded."));
	}

	if (!argpreview && !retval)
		siril_log_message("%s\n", history); // Log the full detailed description

	if (undo_prep) {
		if (!retval) {
			/* The result is installed: push the entry built before the
			 * hook, and couple it to the provenance record so undo/redo of
			 * this op moves live_count. */
			undo_prepared_set_label(undo_prep, summary);
			undo_commit(undo_prep);
			undo_tag_top_nde_record(nde_rec_id);
			if (script_undo)
				undo_tag_top_script_step(nde_script_step_number());
		} else {
			/* Hook failed, job cancelled or result discarded: nothing
			 * changed, so neither stack may. */
			undo_discard(undo_prep);
		}
		undo_prep = NULL;
	} else if (!retval && use_swap && !argpreview && !arg_skip_undo) {
		/* Went ahead without an entry: the redo branch no longer applies,
		 * and there is no entry to couple the record to. */
		undo_drop_redo();
	}
	if (geom_pre_lmask) {
		layermask_free(geom_pre_lmask);
		geom_pre_lmask = NULL;
	}
	layermask_free(geom_lmask);	/* only if it was not installed */
	if (verbose) {
		siril_log_info(_("%s %s.\n"), desc, retval ? _("failed") : _("succeeded"));
		gettimeofday(&t_end, NULL);
		show_time(t_start, t_end);
	}
	// Clean up
	g_free(summary); // free the message
	g_free(history);
	g_free(desc);
	icc_profile_remove_stand_in(orig);
	if (orig)
		clearfits(orig);
	free(orig);
	if (roi_work)
		clearfits(roi_work);
	free(roi_work);
	nde_region_tail_free(roi_tail);
	if (in_script_step)
		nde_script_command_works(FALSE);

	return GINT_TO_POINTER(retval);
}

/* FLIS layermask routing + mask activation, shared by generic_mask_worker's
 * two install paths.  Moves the freshly-built mask onto the target layer's
 * lmask slot and clears the processing-mask slot; a routing failure (no FLIS
 * / layer gone / dimension mismatch) leaves the mask as the processing mask —
 * better than dropping it on the floor.  The caller holds @fit's writer lock;
 * taking the stack lock under it is the allowed direction (fits → stack;
 * see the rules in image_format_flis.c).  Returns the item id of the
 * layer whose lmask received the mask, else 0. */
static gint mask_route_and_activate(struct generic_mask_args *args, fits *fit) {
	gint routed_to_layer = 0;
	if (args->target_layer_id != 0 && fit->mask && fit->mask->data
	    && is_current_image_flis()) {
		flis_stack_writer_lock();
		flis_layer_t *target = flis_layer_get_by_id(args->target_layer_id);
		if (!target || !target->fit) {
			siril_log_warning(_("Mask routing: target layer (id %d) not found; "
			                    "mask left on processing slot\n"),
			                  args->target_layer_id);
		} else if ((size_t)target->fit->rx != fit->rx
		           || (size_t)target->fit->ry != fit->ry) {
			siril_log_warning(_("Mask routing: target layer '%s' (%ux%u) "
			                    "does not match mask dimensions (%ux%u); "
			                    "mask left on processing slot\n"),
			                  target->layer_name ? target->layer_name : "?",
			                  target->fit->rx, target->fit->ry,
			                  fit->rx, fit->ry);
		} else {
			layermask_t *lm = calloc(1, sizeof(layermask_t));
			if (lm) {
				lm->w      = fit->rx;
				lm->h      = fit->ry;
				lm->bitpix = fit->mask->bitpix;
				lm->data   = fit->mask->data;
				fit->mask->data = NULL;
				free_mask(fit->mask);
				fit->mask = NULL;
				set_mask_active(fit, FALSE);
				if (flis_layer_set_lmask(target, lm)) {
					layermask_free(lm);
				} else {
					routed_to_layer = target->item_id;
					/* Name the destination.  The dialog's Target dropdown is
					 * the only other place it appears, and when a mask turns
					 * up on the wrong layer that dropdown is exactly what is
					 * in question — so the log has to settle it. */
					siril_log_message(_("FLIS: layer mask created on '%s'\n"),
					                  target->layer_name ? target->layer_name : "?");
					/* Show the result: flip the mask-view radio to
					 * LAYER so the (now visible) mask tab displays
					 * the lmask that was just created, not the empty
					 * processing slot. */
					if (com.uniq)
						com.uniq->flis_mask_view = 1;
					gui_iface.flis_invalidate_composite();
					gui_iface.flis_gui_update();
				}
				/* Suppress the generic mask_creation activate below — the
				 * processing mask is now empty. */
				args->mask_creation = FALSE;
			}
		}
		flis_stack_writer_unlock();
	}
	if (args->mask_creation)
		set_mask_active(fit, TRUE);
	return routed_to_layer;
}

/* Lends the pixels of @from to @to, which has its metadata.  The caller holds
 * @from's reader lock until return_pixels(). */
static void lend_pixels(const fits *from, fits *to) {
	to->data = from->data;
	to->fdata = from->fdata;
	memcpy(to->pdata, from->pdata, sizeof to->pdata);
	memcpy(to->fpdata, from->fpdata, sizeof to->fpdata);
	for (int i = 0; i < from->naxes[2]; i++) {
		imstats *stat = get_stats_of_fit(from, i);
		if (stat)
			add_stats_to_fit(to, i, stat);
		free_stats(stat);
	}
}

static void return_pixels(fits *to) {
	to->data = NULL;
	to->fdata = NULL;
	memset(to->pdata, 0, sizeof to->pdata);
	memset(to->fpdata, 0, sizeof to->fpdata);
}

gpointer generic_mask_worker(gpointer p) {
	struct generic_mask_args *args = (struct generic_mask_args *)p;
	struct timeval t_start, t_end;

	assert(args);
	assert(args->fit);
	/* Populate mask_hook/log_hook/description/mem_ratio from args->op (if any). */
	op_descriptor_fill_mask_args(args);
	assert(args->mask_hook);

	gboolean verbose = args->verbose;
	gchar *history = NULL;
	gboolean rwlocked = FALSE;
	gboolean mask_nonswap_quiesced = FALSE;
	gboolean takes_preview_out = FALSE;

	/* Swap-path state (mirrors generic_image_worker): when the job targets
	 * gfit, the hook runs on a private fits (`orig`) with its own mask and
	 * the pixels of gfit, which it only reads, under gfit's reader lock,
	 * and the new mask is installed — or discarded on a mid-job layer
	 * retarget — in a microsecond writer-lock window at the end.  Declared
	 * up here because the guard gotos below jump over the point of use and
	 * the cleanup at the end must see initialised values. */
	fits *argfit = args->fit;
	const gboolean left = operation_target_was_left(argfit, args->description);
	const gboolean on_image = argfit == gfit;
	gboolean use_swap = on_image;
	fits *orig = NULL;

	/* Job identity, resolved ONCE at job start (same rationale as
	 * generic_image_worker): the provenance block at the end runs after the
	 * writer lock is released, and reading flis_active_layer() there raced
	 * a layer switch — the mask record would attribute this op to the
	 * incoming layer's mask.  job_layer_item names the layer whose
	 * processing mask the op ran under; job_image_item is the image input
	 * a mask-derivation op read. */
	gint job_layer_item = 0;
	gint job_image_item = NDE_ITEM_IMAGE;
	if (is_current_image_flis()) {
		flis_layer_t *job_lay = flis_layer_get_by_fit(argfit);
		job_layer_item = job_lay ? job_lay->item_id : 0;
		job_image_item = nde_checkpoint_active_item_id();
	}
	/* Whether the undo-save block below actually pushed an entry; the NDE
	 * tag at the end must match the SAVE's decision, not re-read gfit —
	 * a switch between the two would tag an unrelated top-of-stack entry
	 * (or skip a tag the entry needs). */
	gboolean pushed_undo = FALSE;
	/* Undo entry built before the hook, pushed after a successful install
	 * (undo.h). */
	historic *undo_prep = NULL;

	gui_iface.set_progress(PROGRESS_RESET, NULL);
	gettimeofday(&t_start, NULL);
	args->retval = 0;
	/* As in generic_image_worker */
	gboolean in_script_step = FALSE;
	gboolean script_undo = FALSE;
	if (on_image && !processing_is_reserved_for_replay()) {
		in_script_step = nde_script_step_begin(nde_capture_target_item(), FALSE);
		if (!in_script_step)
			nde_script_step_close();
		else if (args->target_layer_id == 0)
			script_undo = !com.script && nde_script_step_needs_undo();
	}
	g_rw_lock_reader_lock(&com.pref_rwlock);

	if (left) {
		args->retval = 1;
		goto the_end;
	}

	/* See the matching guard in generic_image_worker: mask ops are also
	 * per-layer and must not run while a group row — or several rows —
	 * are selected. */
	if (!args->command && is_current_image_flis()
	    && (gui_iface.flis_group_is_selected()
	        || gui_iface.flis_multi_is_selected())) {
		const gboolean multi = gui_iface.flis_multi_is_selected();
		siril_log_error(multi
		    ? _("%s: cannot apply with multiple layers selected — select a single layer.\n")
		    : _("%s: cannot apply to a layer group — select an individual layer.\n"),
		                args->description ? args->description : "Mask operation");
		gui_iface.message_dialog(SIRIL_MSG_ERROR,
		    multi ? _("Multiple Layers Selected") : _("Layer Group Selected"),
		    multi ? _("This operation cannot be applied to a multiple selection.\n"
		              "Please select a single layer.")
		          : _("This operation cannot be applied to a layer group.\n"
		              "Please select an individual layer."));
		args->retval = 1;
		goto the_end;
	}

	/* Same shape as generic_image_worker's geometry guard: an image-deriving
	 * mask op records an "image" pin against the item's LAST record, but while
	 * an edit-history insertion is open the display holds an earlier state —
	 * the pin would name a state the op never saw.  Refuse rather than record
	 * a lie.  A Tier-C replay re-run is exempt: it reproduces an existing
	 * record and its pin is not re-captured. */
	if (args->op && ((args->op->flags & OP_MASK_FROM_IMAGE)
	                 || (!g_strcmp0(args->op->id, "mask.polygon") && !args->fit->mask))
	    && on_image && !processing_is_reserved_for_replay()
	    && nde_edit_at_refuses_op(args->description)) {
		args->retval = 1;
		goto the_end;
	}

	if (on_image && nde_amend_refuses_op(args->description)) {
		args->retval = 1;
		goto the_end;
	}

	/* The processing mask is a part of the layer */
	if (on_image && args->target_layer_id == 0
	    && flis_fit_lock_refuses_op(args->fit, args->description)) {
		args->retval = 1;
		goto the_end;
	}

	/* As in generic_image_worker: not on the preview of an open dialog */
	if (on_image) {
		gui_iface.preview_op_begin();
		takes_preview_out = TRUE;
	}

	if (args->target_layer_id != 0 && processing_is_reserved_for_replay()) {
		siril_log_error(_("%s: a layer mask cannot be made while the edit history is being recomputed\n"),
				args->description ? args->description : _("Mask operation"));
		args->retval = 1;
		goto the_end;
	}

	/* Routing pre-check: when the mask is destined for a layer's
	 * lmask, validate the target BEFORE generating anything.  The
	 * post-hoc check in the routing block below (kept as a backstop)
	 * used to leave the freshly-built mask on the processing slot on a
	 * dimension mismatch — an error message plus a stray processing
	 * mask the user never asked for. */
	if (args->target_layer_id != 0) {
		flis_layer_t *pre_target = is_current_image_flis()
			? flis_layer_get_by_id(args->target_layer_id) : NULL;
		if (!pre_target || !pre_target->fit) {
			siril_log_error(_("%s: target layer (id %d) not found — no mask created.\n"),
			                args->description ? args->description : _("Mask operation"),
			                args->target_layer_id);
			args->retval = 1;
			goto the_end;
		}
		if (pre_target->fit->rx != args->fit->rx
		    || pre_target->fit->ry != args->fit->ry) {
			siril_log_error(_("%s: cannot create a layer mask for '%s' — its "
			                  "dimensions (%ux%u) do not match the mask source "
			                  "(%ux%u).  No mask was created.\n"),
			                args->description ? args->description : _("Mask operation"),
			                pre_target->layer_name ? pre_target->layer_name : "?",
			                pre_target->fit->rx, pre_target->fit->ry,
			                args->fit->rx, args->fit->ry);
			args->retval = 1;
			goto the_end;
		}
		if (flis_lock_refuses_op(pre_target, args->description)) {
			args->retval = 1;
			goto the_end;
		}
	}

	// Set default max_threads if not specified
	if (args->max_threads < 1)
		args->max_threads = com.max_thread;

	/* Memory check.  On the swap path ratio-0 ops still pay the copy of the
	 * mask, which the hook adds on its own. */
	if (args->mem_ratio > 0.0f || use_swap) {
		if (default_mask_mem_hook(args)) {
			args->retval = 1;
			goto the_end;
		}
	}

	if (in_script_step && !nde_script_step_store_start(args->description)) {
		args->retval = 1;
		goto the_end;
	}
	if (script_undo && nde_script_step_undo_from_start(NULL, &undo_prep) && !undo_prep) {
		undo_storage_refused(args->description);
		args->retval = 1;
		goto the_end;
	}

	// Output print of operation description
	if (args->description && verbose) {
		gchar *desc = g_strdup_printf(_("%s: processing mask...\n"), args->description);
		siril_log_info("%s", desc);
		g_free(desc);
	}

	gui_iface.set_progress(0.1f, _("Processing mask..."));

	if (use_swap) {
		/* Swap path: orig gets a copy of the metadata and the mask, and
		 * borrows the pixels: the reader lock is kept until the hook is
		 * done, which leaves GUI readers unblocked.  The pre-hook undo saves
		 * happen under the same reader lock: they only READ the fits (the
		 * writer lock the old in-place flow held around them was for the
		 * hook's benefit), and saving from the LIVE fit is load-bearing —
		 * undo_push_to captures the ICC profile and the layer attribution
		 * only when its argument is a live gfit, neither of which a
		 * post-swap save from the private snapshot could provide.  The
		 * entries are only BUILT here; they are pushed once the result is
		 * installed, so a failed or discarded op leaves both stacks alone. */
		orig = calloc(1, sizeof(fits));
		if (!orig) {
			PRINT_ALLOC_ERR;
			args->retval = 1;
			goto the_end;
		}
		g_rw_lock_reader_lock(&argfit->rwlock);
		gchar *undo_msg = NULL;
		if (!args->command || script_undo || (!com.script && !in_script_step)) {
			undo_msg = args->log_hook ? args->log_hook(args->user, SUMMARY) : g_strdup(args->description);
			int perr = 0;
			if (undo_prep) {
				undo_prepared_set_label(undo_prep, undo_msg);
			} else if (args->target_layer_id != 0 && is_current_image_flis()) {
				/* Routed op (target validated by the pre-check above):
				 * the meaningful pre-state is the target layer's lmask —
				 * plus the processing mask the hook will clobber while
				 * generating, if one exists.  A flavour-blind pixel
				 * snapshot here left undo restoring identical pixels while
				 * the freshly routed lmask survived untouched. */
				flis_layer_t *undo_target =
					flis_layer_get_by_id(args->target_layer_id);
				perr = undo_prepare_flis_lmask(undo_target, undo_msg, &undo_prep);
				if (!perr && argfit->mask && argfit->mask->data)
					perr = undo_prepared_add_processing_mask(undo_prep, argfit);
			} else {
				/* the pixels stay as they are */
				perr = undo_prepare_processing_mask(argfit, undo_msg, &undo_prep);
			}
			if (perr) {
				/* All or nothing: half an entry would undo half the op. */
				undo_discard(undo_prep);
				undo_prep = NULL;
				g_rw_lock_reader_unlock(&argfit->rwlock);
				undo_storage_refused(undo_msg);
				g_free(undo_msg);
				args->retval = 1;
				goto the_end;
			}
		}
		g_free(undo_msg);
		if (copyfits(argfit, orig, CP_DEEPCOPY & ~CP_COPYA, -1)
				|| (argfit->mask && !orig->mask)) {
			g_rw_lock_reader_unlock(&argfit->rwlock);
			siril_log_error(_("Failed to copy original image.\n"));
			args->retval = 1;
			goto the_end;
		}
	} else {
		/* Non-swap path: legacy in-place pattern — writer-lock args->fit
		 * for the hook's duration.  No undo here: the undo gate requires
		 * the job to target gfit, which is exactly use_swap.
		 * Quiesce the materialise pool first when this IS the displayed
		 * fits (writer-starvation protocol, see generic_image_worker). */
		mask_nonswap_quiesced = on_image;
		if (mask_nonswap_quiesced)
			gui_iface.set_suppress_redraws(TRUE);
		g_rw_lock_writer_lock(&argfit->rwlock);
		rwlocked = TRUE;
	}

	/* Run the mask processing hook — on orig (swap path) or in
	 * place (non-swap).  Mask hooks receive only args, so the redirect
	 * repoints args->fit for the call; the hook audit (all 13 hooks in
	 * core/masks.c) confirmed they operate on args->fit alone, and change
	 * nothing in it but the mask. */
	if (use_swap) {
		lend_pixels(argfit, orig);
		args->fit = orig;
	}
	int hook_failed = args->mask_hook(args);
	args->fit = argfit;
	if (use_swap) {
		return_pixels(orig);
		g_rw_lock_reader_unlock(&argfit->rwlock);
	}
	if (hook_failed) {
		siril_log_error(_("%s mask processing failed.\n"), args->description);
		args->retval = 1;
	} else {
		// Generate the message for HISTORY
		history = args->log_hook ? args->log_hook(args->user, DETAILED) : g_strdup(args->description);
		siril_log_message("%s\n", history);

		if (verbose) {
			siril_log_info(_("%s succeeded.\n"), args->description);
			gettimeofday(&t_end, NULL);
			show_time(t_start, t_end);
		}
	}

the_end:
	if (args->retval) {
		gui_iface.set_progress(PROGRESS_RESET, _("Mask processing failed. Check the log."));
	} else {
		gui_iface.set_progress(PROGRESS_DONE, _("Mask processing succeeded."));
	}

	int retval = args->retval;

	/* Install the result.  Swap path: one writer-lock window that mirrors
	 * generic_image_worker's swap point — re-check the target under the
	 * lock, put the new mask in, and route/activate the mask inside the
	 * same window so no reader observes the intermediate processing-mask
	 * state.  As there, the mask goes to the layer that the job was started
	 * on, or was routed to, also if another one is active by now.  Non-swap
	 * path: route and activate in place under the still-held writer lock, as
	 * before. */
	gint routed_to_layer = 0;   /* layer whose lmask received the mask, if any */
	if (use_swap) {
		if (!retval) {
			/* Quiesced micro swap window (writer-starvation protocol). */
			gui_iface.set_suppress_redraws(TRUE);
			g_rw_lock_writer_lock(&argfit->rwlock);
			const gboolean retargeted = !job_target_exists(argfit)
					|| argfit->rx != orig->rx || argfit->ry != orig->ry;
			if (!retargeted) {
				mask_t *old = argfit->mask;
				argfit->mask = orig->mask;
				orig->mask = old;
				argfit->mask_active = orig->mask_active;
				routed_to_layer = mask_route_and_activate(args, argfit);
			}
			g_rw_lock_writer_unlock(&argfit->rwlock);
			gui_iface.set_suppress_redraws(FALSE);
			if (retargeted) {
				siril_log_message(_("%s: the active layer changed during processing, discarding the result.\n"),
						args->description ? args->description : _("Mask operation"));
				args->retval = 1;
				retval = 1;
			}
		}
	} else if (rwlocked) {
		if (!retval)
			routed_to_layer = mask_route_and_activate(args, argfit);
		g_rw_lock_writer_unlock(&argfit->rwlock);
		if (mask_nonswap_quiesced)
			gui_iface.set_suppress_redraws(FALSE);
	}
	g_rw_lock_reader_unlock(&com.pref_rwlock);

	/* The result is installed (or not): push the entry built before the
	 * hook, or drop it.  Before the provenance block, which tags the top
	 * entry with the record it captures. */
	if (retval) {
		undo_discard(undo_prep);
	} else if (undo_prep) {
		undo_commit(undo_prep);
		pushed_undo = TRUE;
		if (script_undo)
			undo_tag_top_script_step(nde_script_step_number());
	} else if (use_swap) {
		/* went ahead without one: redo no longer applies */
		undo_changed_without(args->description);
	}

	/* NDE provenance.  A mask is an item in its own right (step 3 gave it a
	 * real id), so a mask operation is recorded against the MASK, not against
	 * the layer whose pixels it will later modulate — that separation is what
	 * lets an operation reference the mask it consumed instead of merely
	 * flagging that one was active.  Which mask depends on where the result
	 * landed: an lmask when the op was routed to one, otherwise the layer's
	 * processing mask, or the plain image's (NDE_ITEM_PLAIN_MASK).
	 *
	 * Tier follows the descriptor as everywhere else: the operations of
	 * masks.c have serializers, one without is opaque.
	 *
	 * Same capture gate as generic_image_worker, replay guard first: a Tier-C
	 * script re-run's mask commands (cmd("mask_from_lum") etc.) travel through
	 * this worker under SLOT_REPLAY and reproduce existing records — capturing
	 * here would grow the mask's chain by one bogus step per replay.  And a
	 * script's own mask op is a part of the script's step. */
	if (!retval && args->op && processing_is_reserved_for_replay()) {
		/* Replay re-run: no capture */
	} else if (!retval && args->op && in_script_step) {
		/* the comparison of the pixels does not see it */
		nde_script_step_note_mask();
		nde_script_add_card(NULL, history);
	} else if (!retval && args->op) {
		/* The image the op saw, captured BEFORE the ids below, because a
		 * mask-creation op reads the layer's pixels to build the mask:
		 * mask.from_channel and friends are image -> MASK nodes, and their
		 * chain starts at that image rather than at a baseline of their own
		 * (nde_replay.h).  Recorded as an ordinary input edge so the replay
		 * re-derives the image instead of storing a copy of it. */
		gint image_item = is_current_image_flis() ?
				job_image_item : NDE_ITEM_IMAGE;
		gint mask_item = NDE_ITEM_PLAIN_MASK;
		if (routed_to_layer) {
			mask_item = flis_layer_lmask_id(flis_layer_get_by_id(routed_to_layer));
		} else if (is_current_image_flis()) {
			/* The layer the op ran on, captured at job start — the live
			 * active layer may already be a different one.  Resolved by id
			 * post-hook (not a captured value) because a mask-CREATION op
			 * allocates the pmask id during the hook. */
			flis_layer_t *active = flis_layer_get_by_id(job_layer_item);
			/* An op that EMPTIED the slot (mask.clear) still belongs to the
			 * mask it emptied — and the accessor releases the id precisely
			 * because the mask is now gone, so read it first. */
			gint prev = active ? active->pmask_item_id : 0;
			mask_item = flis_layer_pmask_id(active);
			if (mask_item == 0)
				mask_item = prev;
		}
		/* 0 means there was no mask item at all: a routing failure that left
		 * nothing behind, or a clear of a slot that never held one. */
		gboolean forget = FALSE;
		if (mask_item != 0 && !routed_to_layer &&
		    !g_strcmp0(args->op->id, "mask.clear") &&
		    !pushed_undo &&	/* undo brings it back, with its records */
		    !nde_history_item_is_pinned(mask_item) &&
		    !nde_edit_at_active()) {
			/* Clearing a mask nothing ever consumed: no step pins it, so its
			 * records describe an item that influenced no pixels and its only
			 * future would be an orphan node in the graph.  Forget the whole
			 * episode — records, stored states, cache — instead of recording
			 * the clear.  A USED mask takes the ordinary path below: its
			 * records and pinned states must persist so the steps that ran
			 * under it stay replayable after it is cleared (it goes dormant,
			 * not away).  Not during an open insertion point, whose stashed
			 * tail is invisible to the pin scan. */
			forget = TRUE;
			if (nde_history_forget_item(mask_item)) {
				nde_checkpoint_drop(mask_item);
				nde_snapstore_invalidate_from(mask_item, 0);
				nde_history_notify_panel();
			}
		}
		if (mask_item != 0 && !forget) {
			/* Serialized here rather than inside the capture, because the
			 * input pin below is decided by looking INSIDE the blob. */
			gchar *params = args->op->serialize ?
					args->op->serialize(args->user) : NULL;
			/* Only ops that DERIVE from the image need the pin; an edit of an
			 * existing mask (blur, invert, threshold) reads the mask alone,
			 * and pinning an image it never looked at would invent a
			 * dependency.  An op reading an external file records that file
			 * in its own params instead, so it needs no pin
			 * either. */
			gboolean from_image = (args->op->flags & OP_MASK_FROM_IMAGE) != 0;
			if (from_image && params) {
				/* An operand file in the params means the
				 * mask came from THAT, not from the loaded image. */
				GHashTable *kv = nde_kv_parse(params);
				const char *path = nde_kv_get_str(kv, "operand_path");
				if (path && *path)
					from_image = FALSE;
				g_hash_table_unref(kv);
			}
			if (!from_image && params) {
				GHashTable *kv = nde_kv_parse(params);
				nde_kv_get_bool(kv, NDE_MASK_KEY_IMAGE_SIZE, &from_image);
				g_hash_table_unref(kv);
			}
			gboolean pin_image = from_image && image_item != 0;
			nde_pin_spec image_pin = { "image", image_item,
			                           pin_image ?
			                           nde_history_last_record_for_item(image_item) : 0 };
			gchar *summary = args->log_hook ? args->log_hook(args->user, SUMMARY)
			                                : g_strdup(args->description);
			nde_capture_req req = {
				.op          = args->op,
				.params      = params,   /* ownership transferred */
				.summary     = summary,
				.cards       = history,
				.tier        = args->op->serialize ? NDE_TIER_A : NDE_TIER_B,
				.scope       = NDE_SCOPE_LAYER,   /* the mask IS the item */
				.target_item = mask_item,
				/* A mask op has no mask input, and no checkpoints: a mask
				 * item's chain starts at the image it was derived from. */
				.pins        = pin_image ? &image_pin : NULL,
				.n_pins      = pin_image ? 1 : 0,
			};
			gint64 mask_rec_id = nde_capture(&req);
			g_free(summary);
			/* Couple the undo entry the worker saved above so undo/redo moves
			 * live_count with the pixels — pushed_undo records the SAVE's own
			 * decision, so save and tag cannot disagree (re-checking gfit here
			 * raced a layer switch).  A command-context mask op saves no
			 * entry, and an unguarded tag would re-couple whatever unrelated
			 * entry sits on top of the undo stack. */
			if (pushed_undo)
				undo_tag_top_nde_record(mask_rec_id);
			else if (routed_to_layer && pin_image)
				/* it stays, so must the image that it was made from */
				undo_forget_layer(job_layer_item);
		}
	}

	g_free(history);
	if (takes_preview_out)
		gui_iface.preview_op_end(!retval);

	if (args->command) {
		if (com.headless) {
			stop_processing_thread();
			free_generic_mask_args(args);
		} else {
			// commands do not use custom idles and must run synchronously
			gui_iface.execute_idle_sync(end_generic_mask, args);
		}
	} else if (args->idle_function) {
		siril_add_idle(args->idle_function, args);
	} else {
		siril_add_idle(end_generic_mask, args);
	}

	/* orig holds the old mask, or on failure or discard the (dead) result */
	if (orig) {
		clearfits(orig);
		free(orig);
	}

	return GINT_TO_POINTER(retval);
}

/* ===========================================================================
 * generic_layer_worker — standardised wrapper for FLIS layer ops
 * ===========================================================================
 *
 * Mirrors generic_image_worker / generic_mask_worker for layer-scoped work.
 * The worker handles thread coordination, progress reporting, error logging,
 * and the end-of-op idle that refreshes the GUI.  The undo gate
 * lives inside the public undo_save_flis_* functions (each short-circuits
 * when com.script is set); hooks call those directly and get the correct
 * headless behaviour for free.
 */

void free_generic_layer_args(struct generic_layer_args *args) {
	if (!args) return;
	if (args->user)
		destroy_any_args(args->user);
	/* Legacy sites g_strdup() the description (owned); the descriptor-primary
	 * path (op != NULL) borrows it from the descriptor via
	 * op_descriptor_fill_layer_args() — mirroring free_generic_img_args, which
	 * never frees the description — so only free it on the legacy path. */
	if (!args->op)
		g_free(args->description);
	free(args);
}

/* Default end-idle for layer operations: invalidates the FLIS composite,
 * refreshes the layers panel, optionally refreshes the mask tab if the
 * lmask changed, and requests a redraw. */
static gboolean end_generic_layer(gpointer p) {
	struct generic_layer_args *args = (struct generic_layer_args *)p;
	stop_processing_thread();

	/* also if it failed: what was tried may be on the screen */
	if (is_current_image_flis() && !args->read_only) {
		int inv = args->invalidate_flags ? args->invalidate_flags : FLIS_INV_ALL;
		gui_iface.flis_display_invalidate(inv, args->invalidate_item_id);
		if (args->updates_lmask)
			gui_iface.show_or_hide_mask_tab();
		gui_iface.flis_gui_update();

		/* Any FLIS layer-state change — stack mutation OR property
		 * change (opacity / blend / visibility / tint) — needs the
		 * full pipeline: the CPU composite cache, the per-vport
		 * Cairo tile buffers, the histogram, and the hi/lo display
		 * range all feed off the composite.  The GPU compose path
		 * does pick up live property values per frame, but only when
		 * it's actually selected — the CPU fallback is used for
		 * 1-layer FLIS, CHROMA blend, etc., and never sees property
		 * changes that don't also poke the composite cache.
		 *
		 * notify_gfit_data_modified() is the single chokepoint that
		 * runs the whole pipeline.  Treat every FLIS_INV_* path
		 * (other than the mask-only one which has its own machinery)
		 * the same way. */
		if (args->updates_lmask) {
			/* Layer mask changed: refresh mask viewport.  redraw_mask_idle
			 * also drives a full image redraw when mask tints are enabled,
			 * so guard the explicit REMAP_ALL on that pref to avoid a
			 * double-redraw. */
			gui_iface.redraw_mask_idle(TRUE); // mask data changed: tints are stale
			/* Lmask data sits next to layer pixels for compositing
			 * purposes — recompute the composite too. */
			notify_gfit_data_modified();
			/* notify_gfit_data_modified rebuilds the tile buffers but
			 * doesn't queue a paint — the cvport widget needs an
			 * explicit invalidation for GTK to repaint with the new
			 * tiles.  Without this the image only refreshes on the
			 * next mouseover (which incidentally invalidates the
			 * widget). */
			gui_iface.redraw_image(REDRAW_ALL);
		} else {
			notify_gfit_data_modified();
			gui_iface.redraw_image(REDRAW_ALL);
		}
	}

	free_generic_layer_args(args);
	return FALSE;
}

gpointer generic_layer_worker(gpointer p) {
	struct generic_layer_args *args = (struct generic_layer_args *)p;

	/* Descriptor-primary path: fill layer_hook/log_hook/description/mem_ratio
	 * from args->op.  No-op when args->op == NULL (the legacy path used by the
	 * self-recording FLIS op_hooks). */
	op_descriptor_fill_layer_args(args);

	assert(args && args->layer_hook);

	struct timeval t_start, t_end;
	gboolean verbose = args->verbose;
	const gchar *desc = args->description ? args->description : "layer operation";

	gui_iface.set_progress(PROGRESS_RESET, NULL);
	gettimeofday(&t_start, NULL);
	args->retval = 0;

	if (verbose && args->description) {
		siril_log_info(_("%s: processing layer...\n"), desc);
	}

	gui_iface.set_progress(0.1, _("Processing layer..."));

	/* Hooks mutate com.uniq->layers and free/replace layer
	 * payloads; the main thread walks the same list in the GPU compose
	 * snapshot path, the prefetch idle, and the layers panel.  Exclusive
	 * lock for the whole hook.  Hooks must obey the stack-lock rules in
	 * image_format_flis.c: no fits rwlocks, no gui.cairo_mutex, no
	 * blocking main-loop calls while it is held. */
	int hook_failed = !args->read_only && nde_amend_refuses_op(desc);
	const gboolean takes_preview_out = !hook_failed && !args->read_only;
	if (takes_preview_out) {
		gui_iface.preview_op_begin();
		if (!processing_is_reserved_for_replay())
			nde_script_step_close_for_record();
	}
	if (!hook_failed) {
		flis_stack_writer_lock();
		hook_failed = args->layer_hook(args);
		flis_stack_writer_unlock();
	}
	if (hook_failed) {
		siril_log_error(_("%s layer processing failed.\n"), desc);
		args->retval = 1;
	} else if (verbose && args->description) {
		siril_log_info(_("%s succeeded.\n"), desc);
		gettimeofday(&t_end, NULL);
		show_time(t_start, t_end);
	}

	int retval = args->retval;

	/* NDE provenance capture — descriptor-primary layer
	 * ops only.  Gated on args->op != NULL: legacy FLIS op_hooks (op == NULL)
	 * self-record at their intent/backend sites (Part A) and must NOT be
	 * double-recorded here.  Today only icc.convert reaches this branch.  The
	 * stack writer lock is already released; end_generic_layer (scheduled
	 * below) frees args, so capture here.  Skip on failure — the hook did not
	 * validly mutate the document. */
	gint64 nde_rec_id = 0;
	if (!retval && args->op && processing_is_reserved_for_replay()) {
		/* Same replay-first gate as the image and mask workers: a Tier-C
		 * script re-run reproduces existing records — no new capture. */
	} else if (!retval && args->op) {
		const op_descriptor *op = args->op;
		/* Layer-worker ops act on the WHOLE document (DOCUMENT scope) and are
		 * hard blockers in nde_chain_build (a document-wide pixel record fails
		 * closed).  So they are recorded Tier B (opaque) here even when the
		 * descriptor carries a serializer: icc.convert's single-image serializer
		 * only encodes the target profile for the
		 * plain-image pixel transform — it does NOT describe the multi-layer +
		 * tint conversion a FLIS document undergoes, which must stay a full
		 * blocker.  Keeping it Tier B keeps the record honestly
		 * opaque rather than carrying misleading, unreplayable params. */
		gchar *summary = args->log_hook ?
				args->log_hook(args->user, SUMMARY) : g_strdup(args->description);
		gchar *card = args->log_hook ? args->log_hook(args->user, DETAILED) : NULL;
		nde_capture_req req = {
			.op          = op,
			.summary     = summary,
			.cards       = card,
			/* NDE_TIER_B, not NDE_DERIVE: the descriptor's serializer must
			 * not be used here, for the reason above. */
			.tier        = NDE_TIER_B,
			.scope       = NDE_SCOPE_DOCUMENT,
			.target_item = (args->invalidate_item_id > 0) ?
					args->invalidate_item_id : -1,
		};
		nde_rec_id = nde_capture(&req);
		g_free(summary);
		g_free(card);
		/* icc_convert_flis_layer_hook saved a multi-layer undo entry (gated on
		 * com.script — verified); couple it so undo/redo moves live_count.
		 * Same com.script guard the undo save used. */
		if (!com.script)
			undo_tag_top_nde_record(nde_rec_id);
	}

	if (retval) {
		gui_iface.set_progress(PROGRESS_RESET, _("Layer processing failed. Check the log."));
	} else {
		gui_iface.set_progress(PROGRESS_DONE, _("Layer processing succeeded."));
	}

	/* before the completion idle, which can start a preview */
	if (takes_preview_out)
		gui_iface.preview_op_end(!retval);

	/* Idle dispatch mirrors generic_image_worker:
	 *   command + headless     → run completion inline, no idle
	 *   command + interactive  → execute_idle_sync (script blocks until idle runs)
	 *   non-command            → siril_add_idle (custom or default)
	 */
	if (args->command) {
		if (com.headless) {
			stop_processing_thread();
			free_generic_layer_args(args);
		} else {
			gui_iface.execute_idle_sync(end_generic_layer, args);
		}
	} else if (args->idle_function) {
		siril_add_idle(args->idle_function, args);
	} else {
		siril_add_idle(end_generic_layer, args);
	}

	return GINT_TO_POINTER(retval);
}
