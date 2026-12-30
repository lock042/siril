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

#include "algos/background_extraction.h"
#include "algos/statistics.h"
#include "core/fits_region.h"
#include "core/icc_profile.h"
#include "core/OS_utils.h"
#include "core/processing_thread.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_script_scope.h"
#include "core/op_descriptors.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "gui-gtk4/asinh.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/curves.h"
#include "gui-gtk4/gui_state.h"
#include "gui-gtk4/histogram.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "gui-gtk4/wavelets.h"
#include "io/image_format_flis.h"
#include "io/image_format_fits.h"
#include "io/single_image.h"

static gboolean notify_is_blocked;
static gboolean preview_is_active;

/* ── Preview scheduling state ───────────────────────────────────────────────
 *
 * All fields are accessed exclusively from the GTK main thread.
 *
 * pending_preview  — the most recent notify_update() request that arrived
 *                    while a preview was already in flight.  At most one is
 *                    kept; later arrivals replace earlier ones (coalescing).
 *
 * preview_in_flight — TRUE from the moment we start dispatching a preview
 *                     until the last pending request has been serviced.
 *                     Used to decide whether to coalesce new requests.
 *
 * preview_job_active — TRUE when the current preview dispatched a job to
 *                      the processing thread (async path).  Only set when
 *                      we know a thread job is running for us, so we can
 *                      safely call processing_request_cancel() without
 *                      accidentally aborting an unrelated job.
 */
static update_image *pending_preview   = NULL;
/* The last request that came while the thread was busy with a job that is not a
 * preview, such as the operation of a dialog that stays open.  It is served when
 * that job is over. */
static update_image *deferred_preview  = NULL;
static gboolean      preview_in_flight = FALSE;
static gboolean      preview_job_active = FALSE;
/* TRUE while siril_preview_stop() or siril_preview_finish() waits: no preview may be requested. */
static gboolean      preview_stopping   = FALSE;
static cmsHPROFILE preview_icc_backup = NULL;
static fits preview_gfit_backup = { 0 };
/* How gfit differs from the live backup, so a restore can be scoped to it.
 *
 * Conservative by construction: UNKNOWN ("assume the whole image") is the
 * default and every transition that is not a positive report puts it back
 * there.  REGION is only ever reached from NONE — i.e. gfit provably matched
 * the backup and then a single region preview wrote one rectangle — so a
 * narrowed restore can never leave a foreign modification on screen.
 *
 * NONE still does a full copy.  It costs nothing (in the steady restore ->
 * region-write -> restore loop the state at each restore is REGION) and it
 * keeps the "restore always copies" property for any writer that does not
 * report. */
static enum { PREVIEW_DIFF_UNKNOWN, PREVIEW_DIFF_NONE, PREVIEW_DIFF_REGION }
             preview_diff = PREVIEW_DIFF_UNKNOWN;
static rectangle preview_diff_region = { 0 };

void preview_note_gfit_change(const rectangle *region) {
	if (region && preview_diff == PREVIEW_DIFF_NONE) {
		preview_diff = PREVIEW_DIFF_REGION;
		preview_diff_region = *region;
		return;
	}
	if (region && preview_diff == PREVIEW_DIFF_REGION
	    && !memcmp(region, &preview_diff_region, sizeof(rectangle)))
		return;   /* same rectangle rewritten; still the only difference */
	preview_diff = PREVIEW_DIFF_UNKNOWN;
}

/* Identity of the fits the backup was taken from.  gfit can be repointed
 * at a DIFFERENT layer's fits (FLIS active-layer switch) between backup
 * and restore; a dimensions check alone cannot detect that when layers
 * share dimensions.  Restores and preview updates are gated on this. */
static fits *preview_backup_owner = NULL;

/* Forward declaration. */
static void dispatch_preview(update_image *im);

/* ── Operations while a preview is shown ────────────────────────────────────
 *
 * A preview is shown by writing it into gfit, the image itself being kept in the
 * backup.  Anything else that reads or changes the image (an operation, an edit
 * of the history, saving) runs between preview_op_begin() and preview_op_end(),
 * which take the preview out of gfit before it and give the backup the new image
 * after it.  Without this it would work on the preview, and closing the dialog
 * would put the image back as it was before.
 *
 * The brackets can be nested and come from any thread; what remains to be done
 * in the dialogs is done by siril_preview_settle() on the GTK main thread. */

/* Held where operations begin and end and where the main thread must not meet
 * one, before gfit->rwlock */
static GRecMutex op_mutex;
/* Protects the backup itself, taken after gfit->rwlock */
static GMutex backup_mutex;
static gint ops_running = 0;
/* what the running operations have told, accumulated until the last one ends */
static gboolean op_changed = FALSE;
static gboolean op_took_base_out = FALSE;
/* TRUE when the backup is older than gfit */
static gint backup_is_stale = 0;
/* For siril_preview_settle() */
static gint image_was_changed = 0;
static gint preview_was_taken_out = 0;
static gint profile_was_changed = 0;
/* The colour profile when the first operation started */
static cmsHPROFILE op_icc = NULL;
/* Whether the profile was assigned by a dialog that is not applied yet, and that
 * profile while the operations run */
static gint icc_is_provisional = 0;
static cmsHPROFILE provisional_icc = NULL;
/* It is part of the image now, and comes back when no operation runs */
static gboolean icc_is_kept = FALSE;
static void put_provisional_icc_back(void);
/* The function of the last preview, to show it again; NULL if there is none */
static int (*last_preview_fn)(void) = NULL;
/* For a dialog that keeps results which are not in the history in the image
 * below its preview: the image without them, and the fits they are in. */
static fits *unrecorded_base = NULL;
static fits *unrecorded_owner = NULL;

/* The image before siril_preview_limit_values(), that is below the other
 * unrecorded results, and what it did */
static fits *unlimited = NULL;
static fits *unlimited_owner = NULL;
static OverrangeResponse limits_method = RESPONSE_CANCEL;

static int restore_backup(gboolean with_icc);

/* The image without what is not in the history, NULL if gfit has nothing like that */
static fits *recorded_image(void) {
	if (unlimited && unlimited_owner == gfit)
		return unlimited;
	return unrecorded_owner == gfit ? unrecorded_base : NULL;
}

void siril_preview_set_provisional_icc(gboolean is_provisional) {
	g_atomic_int_set(&icc_is_provisional, is_provisional);
}

void siril_preview_keep_icc(void) {
	g_rec_mutex_lock(&op_mutex);
	icc_is_kept = provisional_icc != NULL;
	g_atomic_int_set(&icc_is_provisional, 0);
	put_provisional_icc_back();
	g_rec_mutex_unlock(&op_mutex);
}

cmsHPROFILE siril_preview_copy_icc(void) {
	g_rec_mutex_lock(&op_mutex);
	/* The profile of the image, not the provisional one of the dialog.  A running
	 * operation may replace it.  Then the end of it comes with the new one, see
	 * siril_preview_settle(). */
	cmsHPROFILE copy = copyICCProfile(!g_atomic_int_get(&ops_running) ? current_icc_profile()
			: icc_is_kept && provisional_icc ? provisional_icc : op_icc);
	g_rec_mutex_unlock(&op_mutex);
	return copy;
}

void siril_preview_set_unrecorded(fits *original) {
	g_mutex_lock(&backup_mutex);
	unrecorded_base = original;
	unrecorded_owner = original ? gfit : NULL;
	g_mutex_unlock(&backup_mutex);
}

/* Put the image without the unrecorded results into gfit.  They stay in the
 * backup. */
static gboolean restore_unrecorded_base(void) {
	gboolean done = FALSE;
	gui_iface.set_suppress_redraws(TRUE);
	fits *locked_fit = gfit;
	g_rw_lock_writer_lock(&locked_fit->rwlock);
	g_mutex_lock(&backup_mutex);
	fits *base = recorded_image();
	if (base && base->rx == gfit->rx && base->ry == gfit->ry
			&& base->naxes[2] == gfit->naxes[2] && base->type == gfit->type) {
		done = !copyfits(base, gfit, CP_COPYA, -1);
		invalidate_stats_from_fit(gfit);
		preview_diff = PREVIEW_DIFF_UNKNOWN;
	}
	g_mutex_unlock(&backup_mutex);
	g_rw_lock_writer_unlock(&locked_fit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	return done;
}

static void free_unlimited(void) {
	g_mutex_lock(&backup_mutex);
	if (unlimited) {
		clearfits(unlimited);
		free(unlimited);
	}
	unlimited = NULL;
	unlimited_owner = NULL;
	g_mutex_unlock(&backup_mutex);
}

gboolean siril_preview_limit_values(void) {
	free_unlimited();
	double minval, maxval;
	if (values_are_in_range(gfit, &minval, &maxval))
		return TRUE;
	fits *original = calloc(1, sizeof(fits));
	if (!original || copyfits(gfit, original, CP_ALLOC | CP_COPYA | CP_COPYMASK | CP_FORMAT, -1)) {
		PRINT_ALLOC_ERR;
		if (original)
			clearfits(original);
		free(original);
		return FALSE;
	}
	copy_fits_metadata(gfit, original);
	limits_method = value_check(gfit);
	if (limits_method == RESPONSE_CANCEL) {
		clearfits(original);
		free(original);
		return TRUE;
	}
	notify_gfit_data_modified();
	g_mutex_lock(&backup_mutex);
	unlimited = original;
	unlimited_owner = gfit;
	g_mutex_unlock(&backup_mutex);
	return TRUE;
}

gboolean siril_preview_record_limits(void) {
	if (!unlimited || unlimited_owner != gfit) {
		free_unlimited();
		return TRUE;
	}
	if (!siril_preview_commit_begin())
		return FALSE;
	const struct limit_data params = { .method = limits_method };
	gchar *summary = op_desc_limit.log_hook((gpointer)&params, SUMMARY);
	historic *undo = NULL;
	nde_stored stored = { 0 };
	const gboolean ok = !undo_prepare_state(unlimited, FLIS_UNDO_LAYER_AUTO, summary, &undo)
		&& nde_store_baseline(&stored, unlimited, nde_capture_target_item());
	if (ok) {
		const gint64 rid = nde_capture_from_descriptor(&op_desc_limit, &params, summary, NULL, FALSE);
		nde_stored_done(&stored);
		undo_commit(undo);
		undo_tag_top_nde_record(rid);
		free_unlimited();
	} else {
		undo_storage_refused(summary);
		undo_discard(undo);
		nde_stored_withdraw(&stored);
	}
	siril_preview_commit_end();
	g_free(summary);
	return ok;
}

void siril_preview_drop_limits(void) {
	if (unlimited && unlimited_owner == gfit && !g_atomic_int_get(&ops_running) && restore_unrecorded_base()) {
		notify_gfit_data_modified();
		gfit_modified_update_gui();
	}
	free_unlimited();
}

/* TRUE if gfit is still the image of the backup, or the one without the
 * unrecorded results; FALSE if it cannot be read now because of an operation, which
 * may change it */
static gboolean gfit_is_unchanged(gboolean from_base) {
	gboolean same = FALSE;
	fits *fit = gfit_reader_trylock();
	if (!fit)
		return FALSE;
	g_mutex_lock(&backup_mutex);
	const fits *other = from_base ? recorded_image() : &preview_gfit_backup;
	if (!other) {
		g_mutex_unlock(&backup_mutex);
		gfit_reader_unlock(fit);
		return FALSE;
	}
	const size_t n = fit->naxes[0] * fit->naxes[1] * fit->naxes[2];
	if (other->rx == fit->rx && other->ry == fit->ry && other->naxes[2] == fit->naxes[2]
			&& other->type == fit->type) {
		if (fit->type == DATA_FLOAT)
			same = other->fdata && fit->fdata && !memcmp(other->fdata, fit->fdata, n * sizeof(float));
		else
			same = other->data && fit->data && !memcmp(other->data, fit->data, n * sizeof(WORD));
	}
	if (same && !from_base) {
		const mask_t *a = other->mask, *b = fit->mask;
		same = !a == !b && other->mask_active == fit->mask_active
			&& (!a || (a->bitpix == b->bitpix && a->data && b->data
			&& !memcmp(a->data, b->data, fit->naxes[0] * fit->naxes[1] * (a->bitpix >> 3))));
	}
	g_mutex_unlock(&backup_mutex);
	gfit_reader_unlock(fit);
	return same;
}

gboolean siril_preview_is_shown(void) {
	return preview_is_active && preview_backup_owner == gfit && preview_diff != PREVIEW_DIFF_NONE
		&& !g_atomic_int_get(&backup_is_stale) && !g_atomic_int_get(&ops_running);
}

static gboolean settle_idle(gpointer p) {
	(void)p;
	siril_preview_settle();
	return G_SOURCE_REMOVE;
}

void preview_op_begin(void) {
	g_rec_mutex_lock(&op_mutex);
	if (g_atomic_int_add(&ops_running, 1) == 0) {
		op_changed = FALSE;
		op_took_base_out = FALSE;
		if (g_atomic_int_get(&icc_is_provisional) && com.uniq && current_icc_profile() && !provisional_icc) {
			provisional_icc = copyICCProfile(current_icc_profile());
			current_image_set_icc_profile(NULL);
			com.uniq->color_managed = FALSE;	/* the icon stays as it is */
		}
		if (current_icc_profile())
			op_icc = copyICCProfile(current_icc_profile());
		if (preview_is_active && preview_backup_owner == gfit && preview_diff != PREVIEW_DIFF_NONE
				&& !g_atomic_int_get(&backup_is_stale) && !restore_backup(FALSE))
			g_atomic_int_set(&preview_was_taken_out, 1);
		if (recorded_image()) {
			if (!preview_is_active)
				copy_gfit_to_backup();
			op_took_base_out = restore_unrecorded_base();
		}
	}
	g_rec_mutex_unlock(&op_mutex);
}

void preview_op_end(gboolean changed) {
	g_rec_mutex_lock(&op_mutex);
	op_changed |= changed;
	if (g_atomic_int_get(&ops_running) == 1) {
		const gboolean owned = preview_is_active && preview_backup_owner == gfit;
		if (op_took_base_out && !op_changed && owned && gfit_is_unchanged(TRUE)) {
			restore_backup(FALSE);
			g_atomic_int_set(&preview_was_taken_out, 1);
		} else {
			if (op_took_base_out || (op_changed && !(owned && gfit_is_unchanged(FALSE))))
				g_atomic_int_set(&image_was_changed, 1);
			if (preview_is_active)
				g_atomic_int_set(&backup_is_stale, 1);
		}
	}
	if (g_atomic_int_add(&ops_running, -1) == 1) {
		cmsHPROFILE now = current_icc_profile();
		if (!op_icc != !now || (now && !profiles_identical(op_icc, now)))
			g_atomic_int_set(&profile_was_changed, 1);
		if (op_icc)
			cmsCloseProfile(op_icc);
		op_icc = NULL;
	}
	g_rec_mutex_unlock(&op_mutex);
	g_idle_add(settle_idle, NULL);
}

gboolean siril_preview_commit_begin(void) {
	g_rec_mutex_lock(&op_mutex);
	if (!g_atomic_int_get(&ops_running) && !g_atomic_int_get(&backup_is_stale)
			&& !g_atomic_int_get(&image_was_changed))
		return TRUE;
	g_rec_mutex_unlock(&op_mutex);
	PRINT_ANOTHER_THREAD_RUNNING;
	return FALSE;
}

void siril_preview_commit_end(void) {
	g_rec_mutex_unlock(&op_mutex);
}

/* the image that siril_preview_write_begin() has locked, op_mutex is held */
static fits *write_locked = NULL;

gboolean siril_preview_write_begin(void) {
	g_rec_mutex_lock(&op_mutex);
	if (!g_atomic_int_get(&ops_running) && !g_atomic_int_get(&backup_is_stale)
			&& !g_atomic_int_get(&image_was_changed)) {
		/* in the order of restore_backup() */
		gui_iface.set_suppress_redraws(TRUE);
		write_locked = gfit;
		g_rw_lock_writer_lock(&write_locked->rwlock);
		return TRUE;
	}
	g_atomic_int_set(&preview_was_taken_out, 1);
	g_rec_mutex_unlock(&op_mutex);
	return FALSE;
}

void siril_preview_write_end(gboolean is_base) {
	if (!is_base)
		preview_note_gfit_change(NULL);
	g_rw_lock_writer_unlock(&write_locked->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	if (is_base)
		copy_gfit_to_backup();
	g_rec_mutex_unlock(&op_mutex);
}

void siril_preview_note_new_layer(void) {
	g_atomic_int_set(&image_was_changed, 1);
}

static void put_provisional_icc_back(void) {
	g_rec_mutex_lock(&op_mutex);
	cmsHPROFILE icc = g_atomic_int_get(&ops_running) ? NULL : g_steal_pointer(&provisional_icc);
	const gboolean back = icc && com.uniq && (g_atomic_int_get(&icc_is_provisional)
			|| (icc_is_kept && !current_icc_profile()));
	if (icc)
		icc_is_kept = FALSE;
	if (back) {
		current_image_set_icc_profile(icc);
		com.uniq->color_managed = TRUE;
	} else if (icc) {
		cmsCloseProfile(icc);
	}
	g_rec_mutex_unlock(&op_mutex);
	if (back || icc)
		refresh_icc_transforms();
}

void siril_preview_settle(void) {
	/* The end of the operation comes back here.  None may start meanwhile: it could
	 * replace the profile that is read here, and its result would be taken for the
	 * image from before it. */
	g_rec_mutex_lock(&op_mutex);
	if (g_atomic_int_get(&ops_running) > 0) {
		g_rec_mutex_unlock(&op_mutex);
		return;
	}
	/* the profile that the dialogs put back when they are closed or undone */
	if (g_atomic_int_compare_and_exchange(&profile_was_changed, 1, 0)) {
		g_atomic_int_set(&icc_is_provisional, 0);
		asinh_icc_changed();
		histogram_icc_changed();
		curves_icc_changed();
	}
	put_provisional_icc_back();
	if (preview_is_active && (g_atomic_int_get(&backup_is_stale) || preview_backup_owner != gfit)) {
		int (*fn)(void) = last_preview_fn;
		clear_backup();
		copy_gfit_to_backup();
		last_preview_fn = fn;
	}
	const gboolean changed = g_atomic_int_compare_and_exchange(&image_was_changed, 1, 0);
	const gboolean taken_out = g_atomic_int_compare_and_exchange(&preview_was_taken_out, 1, 0);
	g_rec_mutex_unlock(&op_mutex);
	if (changed) {
		free_unlimited();
		/* What these keep of the image is that of the previous one: its
		 * histograms, its original pixels, what they computed from it. */
		wavelets_active_layer_changed();
		histogram_active_layer_changed();
		curves_active_layer_changed();
		background_image_changed();
	}
	if (taken_out) {
		notify_active_layer_modified();
		gfit_modified_update_gui();
		if (!preview_is_active || !last_preview_fn) {
			if (!changed)
				background_show_again();
		} else if (!changed) {
			update_image *param = malloc(sizeof(update_image));
			param->update_preview_fn = last_preview_fn;
			param->show_preview = TRUE;
			notify_update(param);
		} else {
			siril_log_message(_("The image was changed with a preview active, you may need "
					"to toggle the preview off and on again to reactivate the preview effect\n"));
		}
	}
}

/* Called (on the GTK main thread, via g_idle_add) after every processing-
 * thread job completes.  Also called directly from dispatch_preview() when
 * update_preview_fn ran synchronously (no thread job was submitted).      */
static void on_preview_done(void) {
	preview_job_active = FALSE;

	if (pending_preview) {
		update_image *next = pending_preview;
		pending_preview = NULL;
		/* preview_in_flight stays TRUE — we are immediately starting another. */
		dispatch_preview(next);
	} else {
		preview_in_flight = FALSE;
	}
}

/* GSourceFunc registered with processing_set_post_job_callback().
 * Fires after every processing-thread job, not only preview jobs.
 * The preview_in_flight / preview_job_active guards make it a no-op when
 * an unrelated job finishes while no preview is in progress.              */
static gboolean preview_post_job_callback(gpointer data G_GNUC_UNUSED) {
	if (preview_in_flight && preview_job_active) {
		on_preview_done();
	} else if (deferred_preview && !preview_in_flight) {
		update_image *next = deferred_preview;
		deferred_preview = NULL;
		notify_update(next);
	}
	return G_SOURCE_REMOVE;
}

/* Execute one preview update.  Always called from the GTK main thread.
 * Consumes (frees) im.                                                    */
static void dispatch_preview(update_image *im) {
	siril_preview_settle();
	/* the preview is written into the image */
	nde_script_step_close();
	/* im replaces the last preview if that was to be shown again */
	free(pending_preview);
	pending_preview = NULL;
	/* The thread refuses our job if it is busy with another one, which must
	 * then not be mistaken for a preview: it would get cancelled. */
	const gboolean thread_was_busy = processing_is_job_active();

	/* Don't even prepare it: putting the original image back in gfit now could
	 * revert what that job has just done. */
	if (thread_was_busy && im->show_preview && !notify_is_blocked) {
		free(deferred_preview);
		deferred_preview = im;
		preview_in_flight = FALSE;
		return;
	}

	lock_roi_mutex();

	if (notify_is_blocked) {
		unlock_roi_mutex();
		free(im);
		preview_in_flight = FALSE;
		return;
	}

	if (im->show_preview) {
		if (preview_is_active && preview_backup_owner != gfit) {
			/* gfit was retargeted under this preview (FLIS layer
			 * switch) and the reconciler idle has not re-armed the
			 * backup yet.  Running the update would stretch another
			 * layer's backup into gfit (or read it out of bounds).
			 * Skip this tick; the reconciler re-arms and the next
			 * tick works. */
			siril_log_debug("preview skipped: backup belongs to another layer\n");
		} else {
			siril_log_debug("update preview\n");
			set_cursor_waiting(TRUE);
			last_preview_fn = im->update_preview_fn;
			im->update_preview_fn();
		}
	}

	waiting_for_thread(); /* no-op on GTK main thread; kept for safety */
	set_progress_bar_data(NULL, PROGRESS_DONE);
	set_cursor_waiting(FALSE);
	/* Don't gfit_modified_update_gui() here; callers are responsible. */
	unlock_roi_mutex();
	free(im);

	if (!thread_was_busy && processing_is_job_active()) {
		/* update_preview_fn submitted an async job.  The post-job callback
		 * will call on_preview_done() when the worker finishes.           */
		preview_job_active = TRUE;
	} else {
		/* update_preview_fn ran synchronously (no thread job submitted).
		 * Drive the next pending update immediately.                      */
		on_preview_done();
	}
}

void copy_gfit_icc_to_backup() {
	if (preview_icc_backup)
		cmsCloseProfile(preview_icc_backup);
	preview_icc_backup = current_icc_profile() ? copyICCProfile(current_icc_profile()) : NULL;
}

static void copy_backup_icc_to_gfit() {
	current_image_set_icc_profile(preview_icc_backup
		? copyICCProfile(preview_icc_backup) : NULL);
}

static void clear_backup_icc() {
	if (preview_icc_backup) {
		cmsCloseProfile(preview_icc_backup);
		preview_icc_backup = NULL;
	}
}

void copy_gfit_to_backup() {
	/* the active layer can become another one meanwhile */
	fits *fit = g_atomic_pointer_get(&gfit);
	guint64 gfit_size = (guint64) fit->rx * fit->ry * fit->naxes[2] * (fit->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD));
	if (!preview_is_active && (get_available_memory() < (gfit_size * 2))) {
		siril_log_warning(_("Warning: insufficient memory available to create a preview.\n"));
		return;
	}
	// We need the backup to have the mask state copied to it, because image operations start from the backup if a preview is active
	/* A job may be running on gfit: generic_image_worker swaps its buffers under
	 * the writer lock, then frees the old ones.  Callers must not hold the lock. */
	g_rw_lock_reader_lock(&fit->rwlock);
	g_mutex_lock(&backup_mutex);
	if (copyfits(fit, &preview_gfit_backup, CP_ALLOC | CP_COPYA | CP_COPYMASK | CP_FORMAT, -1)) {
		g_mutex_unlock(&backup_mutex);
		g_rw_lock_reader_unlock(&fit->rwlock);
		siril_log_debug("Image copy error in previews\n");
		return;
	}
	copy_fits_metadata(fit, &preview_gfit_backup);
	preview_backup_owner = fit;
	preview_is_active = TRUE;
	preview_diff = PREVIEW_DIFF_NONE;   /* gfit == backup by construction */
	g_atomic_int_set(&backup_is_stale, 0);
	g_mutex_unlock(&backup_mutex);
	g_rw_lock_reader_unlock(&fit->rwlock);
	if (!com.script)
		copy_gfit_icc_to_backup();
}

fits *get_preview_backup_owner(void) {
	return preview_is_active ? preview_backup_owner : NULL;
}

int copy_backup_to_gfit() {
	g_rec_mutex_lock(&op_mutex);
	/* an operation is working on gfit, which is without preview */
	if (g_atomic_int_get(&ops_running) > 0) {
		g_rec_mutex_unlock(&op_mutex);
		return 0;
	}
	/* the backup is older than gfit */
	if (g_atomic_int_get(&backup_is_stale)) {
		g_rec_mutex_unlock(&op_mutex);
		if (g_main_context_is_owner(g_main_context_default()))
			siril_preview_settle();
		return 0;
	}
	const int retval = restore_backup(TRUE);
	g_rec_mutex_unlock(&op_mutex);
	return retval;
}

static int restore_backup(gboolean with_icc) {
	int retval = 0;
	if (com.script)
		with_icc = FALSE;
	/* Serialise this copy against gfit's pixel readers via the writer lock.
	 *
	 * In lazy-tile display mode the materialise pool (image_display.c,
	 * materialise_worker) reads gfit's pixel buffers on background threads
	 * holding gfit->rwlock as a reader, while the swap-path
	 * generic_image_worker mutates gfit under the writer lock.  This function
	 * is the one remaining gfit pixel mutator that ran lock-free: without
	 * joining that rwlock discipline the copyfits() below races an in-flight
	 * tile fill, producing torn tiles on screen (an intermittent preview
	 * "glitch", typically while dragging a stretch slider).
	 *
	 * GRWLock has no writer preference, so taking the writer lock here from the
	 * GUI thread while that pool is busy can starve indefinitely: after a
	 * stretch dirties every tile the pool churns reader-locked fills back to
	 * back and the GUI-thread writer never gets in — a hard freeze on large
	 * images (reported after a GHS stretch of a big mono frame).  Quiesce the
	 * pool first, exactly as generic_image_worker does before it mutates gfit:
	 * the workers honour gui.suppress_drawarea_redraw at the top of their loop
	 * (image_display.c, materialise_worker), so no new fills start, the
	 * in-flight ones drain, and the writer lock is then acquired in bounded
	 * time.  The flag is a plain boolean (not a counter), so save and restore
	 * it rather than forcing it off.
	 *
	 * Deadlock-free: no caller holds gfit->rwlock or gui.cairo_mutex here, and
	 * none of the helpers below re-acquire gfit->rwlock, so this non-recursive
	 * lock is taken exactly once on the path. */
	/* Counting suppression (gui_iface_impl.c): safe to bracket even when an
	 * outer section (generic worker swap path) already suppressed. */
	gui_iface.set_suppress_redraws(TRUE);
	fits *locked_fit = gfit;
	g_rw_lock_writer_lock(&locked_fit->rwlock);
	g_mutex_lock(&backup_mutex);
	if (!gfit->data && !gfit->fdata)
		retval = 1;
	else if (preview_backup_owner != gfit
	         || preview_gfit_backup.rx != gfit->rx
	         || preview_gfit_backup.ry != gfit->ry
	         || preview_gfit_backup.naxes[2] != gfit->naxes[2]) {
		/* The backup belongs to a different fits than gfit now points
		 * at — the active FLIS layer was changed under a live preview
		 * by a path that could not re-arm it (worker hooks).  Restoring
		 * would write another layer's pixels into this one: silently
		 * wrong for same-size layers (hence the identity check, not
		 * just dimensions), junk for a smaller backup, and a heap
		 * overflow for a larger one.  Skip; on-screen pixels stay. */
		siril_log_debug("copy_backup_to_gfit: backup belongs to another image, skipping restore\n");
		retval = 1;
	} else if (preview_diff == PREVIEW_DIFF_REGION) {
		/* Only one rectangle differs, so only that rectangle needs restoring.
		 * On a large image the full copy below was the dominant cost of an
		 * "ROI preview" — every tick copied the whole image back to undo a
		 * change confined to a few hundred pixels square.  The mask is not
		 * restored because a region preview never writes it (the worker pastes
		 * pixels only). */
		if (copy_fits_region(&preview_gfit_backup, gfit, &preview_diff_region)) {
			siril_log_debug("Region restore failed, falling back to full\n");
			if (copyfits(&preview_gfit_backup, gfit, CP_COPYA | CP_COPYMASK, -1))
				retval = 1;
		}
		if (retval == 0) {
			if (with_icc)
				copy_backup_icc_to_gfit();
			copy_fits_metadata(&preview_gfit_backup, gfit);
			invalidate_stats_from_fit(gfit);
		}
	} else {
		// Restore the mask state too
		if (copyfits(&preview_gfit_backup, gfit, CP_COPYA | CP_COPYMASK, -1)) {
			siril_log_debug("Image copy error in previews\n");
			retval = 1;
		} else if (with_icc) {
			copy_backup_icc_to_gfit();
		}
		if (retval == 0) {
			copy_fits_metadata(&preview_gfit_backup, gfit);
			/* Stats were computed on preview-modified pixels; invalidate them
			 * so stale values are never saved back to the input sequence. */
			invalidate_stats_from_fit(gfit);
		}
	}
	preview_diff = retval ? PREVIEW_DIFF_UNKNOWN : PREVIEW_DIFF_NONE;
	g_mutex_unlock(&backup_mutex);
	g_rw_lock_writer_unlock(&locked_fit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	return retval;
}

fits *get_preview_gfit_backup() {
	return (is_preview_active()) ? &preview_gfit_backup : gfit;
}

/* The PRE-OPERATION pixels of the displayed image.  Same intent as
 * get_preview_gfit_backup(), but it also applies copy_backup_to_gfit's owner
 * check: after a FLIS active-layer switch the live backup belongs to the
 * OUTGOING layer, and handing it out as "the pixels behind gfit" would feed a
 * region preview another layer's pixels (or read out of bounds if that layer
 * was smaller).  gfit is the honest answer in that window; the reconciler
 * re-arms the backup shortly afterwards. */
fits *get_preop_gfit() {
	return (preview_is_active && preview_backup_owner == gfit)
	        ? &preview_gfit_backup : gfit;
}

gboolean is_preview_active() {
	return preview_is_active;
}

void clear_backup() {
	g_mutex_lock(&backup_mutex);
	clearfits(&preview_gfit_backup);
	clear_backup_icc();
	preview_backup_owner = NULL;
	last_preview_fn = NULL;
	preview_is_active = FALSE;
	preview_diff = PREVIEW_DIFF_UNKNOWN;
	g_atomic_int_set(&backup_is_stale, 0);
	g_mutex_unlock(&backup_mutex);
}

void set_notify_block(gboolean value) {
	notify_is_blocked = value;
}

void cancel_pending_update(void) {
	if (pending_preview) {
		free(pending_preview);
		pending_preview = NULL;
	}
	free(deferred_preview);
	deferred_preview = NULL;
}

static void wait_for_previews(void) {
	preview_stopping = TRUE;
	/* Wait for on_preview_done() rather than for the end of the job: it is
	 * queued after the completion idle of the job, which requests a
	 * cancellation that would otherwise hit the next job.  The main loop has to
	 * run, the job may need it to refresh the display. */
	while (preview_in_flight) {
		if (!g_main_context_iteration(NULL, FALSE))
			g_usleep(1000);
	}
	/* The dialog that waits is going to use what it keeps of the image.  No
	 * preview is started from here, it would not be waited for. */
	siril_preview_settle();
	preview_stopping = FALSE;
}

gboolean siril_preview_stop(void) {
	if (preview_stopping)
		return FALSE;
	cancel_pending_update();
	if (preview_in_flight && preview_job_active)
		processing_request_cancel();
	wait_for_previews();
	return TRUE;
}

gboolean siril_preview_finish(void) {
	if (preview_stopping)
		return FALSE;
	/* it can show the preview again */
	siril_preview_settle();
	if (deferred_preview && !processing_is_job_active()) {
		update_image *next = deferred_preview;
		deferred_preview = NULL;
		notify_update(next);
	}
	wait_for_previews();
	return TRUE;
}

void siril_preview_hide() {
	/* Nothing to hide when no preview is active: the backup is empty (or
	 * stale from a failed copy), so restoring it would corrupt gfit or log
	 * copy errors, and the remap below would be a full wasted pass over an
	 * unchanged image (visible on every undo/redo, which calls this
	 * unconditionally via gui_iface.hide_preview). */
	if (!preview_is_active)
		return;
	copy_backup_to_gfit();
	clear_backup();
	notify_active_layer_modified();  // remap Cairo buffers to the restored image
	gfit_modified_update_gui();
}

void siril_preview_rearm(void) {
	if (preview_is_active)
		copy_backup_to_gfit();
	else
		copy_gfit_to_backup();
}

gboolean siril_preview_toggled(GtkWidget *button) {
	if (!siril_preview_stop())
		return FALSE;
	/* Read after the wait, it may have been toggled again meanwhile */
	if (siril_toggle_get_active(button)) {
		siril_preview_rearm();
		return TRUE;
	}
	siril_preview_hide();
	return FALSE;
}

void notify_update(gpointer user_data) {
	/* One-time registration of the post-job callback with the processing
	 * thread.  Done here rather than at application startup so that the
	 * preview module is self-contained and requires no external init call. */
	static gboolean callback_registered = FALSE;
	if (!callback_registered) {
		processing_set_post_job_callback(preview_post_job_callback);
		callback_registered = TRUE;
	}

	if (notify_is_blocked || preview_stopping) {
		free(user_data);
		return;
	}

	if (preview_in_flight) {
		/* A preview is already in progress.  Coalesce: keep only the latest
		 * request and cancel the running thread job (if any) so the worker
		 * finishes sooner and we can start the new one.                    */
		if (pending_preview)
			free(pending_preview);
		pending_preview = (update_image *) user_data;
		if (preview_job_active)
			processing_request_cancel();
		return;
	}

	/* No preview in flight: start immediately. */
	free(deferred_preview);
	deferred_preview = NULL;
	preview_in_flight = TRUE;
	dispatch_preview((update_image *) user_data);
}
