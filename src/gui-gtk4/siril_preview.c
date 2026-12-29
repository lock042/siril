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

#include "algos/statistics.h"
#include "core/fits_region.h"
#include "core/icc_profile.h"
#include "core/OS_utils.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/gui_state.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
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
	if (!current_icc_profile())
		return;
	if (preview_icc_backup)
		cmsCloseProfile(preview_icc_backup);
	preview_icc_backup = copyICCProfile(current_icc_profile());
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
	guint64 gfit_size = (guint64) gfit->rx * gfit->ry * gfit->naxes[2] * (gfit->type == DATA_FLOAT ? sizeof(float) : sizeof(WORD));
	if (!preview_is_active && (get_available_memory() < (gfit_size * 2))) {
		siril_log_warning(_("Warning: insufficient memory available to create a preview.\n"));
		return;
	}
	// We need the backup to have the mask state copied to it, because image operations start from the backup if a preview is active
	/* A job may be running on gfit: generic_image_worker swaps its buffers under
	 * the writer lock, then frees the old ones.  Callers must not hold the lock. */
	g_rw_lock_reader_lock(&gfit->rwlock);
	if (copyfits(gfit, &preview_gfit_backup, CP_ALLOC | CP_COPYA | CP_COPYMASK | CP_FORMAT, -1)) {
		g_rw_lock_reader_unlock(&gfit->rwlock);
		siril_log_debug("Image copy error in previews\n");
		return;
	}
	copy_fits_metadata(gfit, &preview_gfit_backup);
	g_rw_lock_reader_unlock(&gfit->rwlock);
	if (!com.script)
		copy_gfit_icc_to_backup();
	preview_backup_owner = gfit;
	preview_is_active = TRUE;
	preview_diff = PREVIEW_DIFF_NONE;   /* gfit == backup by construction */
}

fits *get_preview_backup_owner(void) {
	return preview_is_active ? preview_backup_owner : NULL;
}

int copy_backup_to_gfit() {
	int retval = 0;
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
	g_rw_lock_writer_lock(&gfit->rwlock);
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
			if (!com.script)
				copy_backup_icc_to_gfit();
			copy_fits_metadata(&preview_gfit_backup, gfit);
			invalidate_stats_from_fit(gfit);
		}
	} else {
		// Restore the mask state too
		if (copyfits(&preview_gfit_backup, gfit, CP_COPYA | CP_COPYMASK, -1)) {
			siril_log_debug("Image copy error in previews\n");
			retval = 1;
		} else if (!com.script) {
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
	g_rw_lock_writer_unlock(&gfit->rwlock);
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
	clearfits(&preview_gfit_backup);
	clear_backup_icc();
	preview_backup_owner = NULL;
	preview_is_active = FALSE;
	preview_diff = PREVIEW_DIFF_UNKNOWN;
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
