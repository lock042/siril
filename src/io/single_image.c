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

#include "algos/demosaicing.h"
#include "algos/statistics.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/conversion.h"
#include "io/image_format_fits.h"
#include "io/flis_compose.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"

/* Progress gate for image readers.  The FITS / TIFF / PNG / JPEG readers are
 * shared between the interactive single-image open and batch paths (stacking,
 * conversion, sequence export).  Those batch paths already drive the progress
 * bar with frame-level counts, so per-pixel read progress must NOT leak into
 * them.  read_single_image() raises this flag around the actual decode; the
 * readers consult read_progress_active() before touching the progress bar. */
static gboolean read_progress_flag = FALSE;

void set_read_progress_active(gboolean active) {
	read_progress_flag = active;
}

gboolean read_progress_active(void) {
	return read_progress_flag;
}

/* Closes and frees resources attached to the single image opened in gfit->
 * If a sequence is loaded and one of its images is displayed, nothing is done.
 */
void close_single_image() {
	if (sequence_is_loaded() && com.seq.current >= 0)
		return;
	/* We need to clear display and soft proofing transforms and a few other
	 * color management data */

	siril_log_debug("MODE: closing single image\n");
	/* we need to close all dialogs in order to avoid bugs
	 * with previews
	 */
	gui_iface.clear_roi();
	free_image_data();
}

void reset_current_single(void) {
	single *uniq = com.uniq;
	if (!uniq)
		return;

	/* The pixels a history edition has set aside are those of this image. */
	nde_amend_preview_discard();
	undo_flush();

	cmsHPROFILE profile = uniq->icc_profile;
	uniq->icc_profile = NULL;
	uniq->color_managed = FALSE;
	if (profile)
		cmsCloseProfile(profile);

	/* Provenance dies with the document (it persists only in a FLIS file).
	 * This clears uniq->nde_history and uniq->nde_checkpoints, each under its
	 * own lock. */
	nde_history_attach(NULL);

	if (uniq->layers) {
		gui_iface.flis_composite_free();
		/* gfit is the active layer's fits: leave it to its user, or
		 * flis_free_layers() would free it. */
		for (GSList *l = uniq->layers; l; l = l->next) {
			flis_layer_t *layer = l->data;
			if (layer->fit == gfit)
				layer->fit = NULL;
		}
		flis_free_layers(uniq);
	}
	flis_free_groups(uniq);

	char *filename = uniq->filename, *comment = uniq->comment;
	uniq->filename = NULL;
	uniq->comment = NULL;
	free(filename);
	free(comment);

	uniq->fileexist = FALSE;
	uniq->file_is_flis = FALSE;
	uniq->active_layer = 0;
	uniq->next_item_id = 0;
	uniq->chans = 0;
	uniq->fit = NULL;
	uniq->flis_mask_view = 0;
	uniq->canvas_w = uniq->canvas_h = 0;
	uniq->canvas_bg_r = uniq->canvas_bg_g = uniq->canvas_bg_b = 0.0;
}

void release_current_single(void) {
	reset_current_single();
	free(nde_checkpoint_detach_current());
}

/* free_image_data_gui moved to gui/gui_iface_impl.c */
/* frees resources when changing sequence or closing a single image */
void free_image_data() {
	siril_log_debug("free_image_data() called, clearing loaded image\n");

	/* Stop the display's tile-materialisation pool before anything is torn
	 * down, and keep it stopped until the last free.  Suppressing redraws is
	 * what stops new workers being scheduled (the snapshot skips the scheduler
	 * while the flag is set); the drain then waits out the ones already
	 * running, which is the part no lock here can do.
	 *
	 * A worker holds gfit's reader lock across its whole tile fill, and this
	 * function dismantles the struct that lock lives in: on a FLIS document
	 * gfit points at the active layer's fits, which is freed outright below and
	 * replaced by a fresh allocation.  A writer lock only orders access to the
	 * pixels — it cannot make it safe to free() the rwlock itself, nor to
	 * repoint gfit while a worker sits between reading the global and locking
	 * what it read.  Waiting for the pool to leave covers both.
	 *
	 * It also closes the window on the display ICC transforms that
	 * reset_icc_transforms() drops just below, which a worker likewise holds
	 * across a fill (pick_render_luts / unlock_display_transform).
	 *
	 * Suppression is counted, so this nests: a close inside an operation that suppressed redraws for
	 * its own duration (generic_image_worker(), core/processing.c) must not
	 * un-suppress them under it.  Headless stubs both calls out.
	 *
	 * No caller holds gfit's writer lock across the close — install_new_single_
	 * image() releases it inside swap_into_gfit() before calling
	 * close_single_image() — which matters twice over: the drain would deadlock
	 * against a worker blocked on the reader lock, and the writer lock taken at
	 * the bottom of this function is not recursive. */
	gui_iface.set_suppress_redraws(TRUE);
	gui_iface.drain_tile_workers();

	/* A history step may be open for edition, with the pixels of this image set
	 * aside.  They must not be restored into the next image. */
	nde_amend_preview_discard();

	reset_icc_transforms();
	if (!single_image_is_loaded() && sequence_is_loaded())
		save_stats_from_fit(gfit, &com.seq, com.seq.current);

	gui_iface.invalidate_histogram();

	if (com.uniq) {
		/* FLIS cleanup (stage 3.1): release the display-side composite
		 * cache and the in-memory layer stack before freeing the single
		 * struct.  Order matters — see below for the gfit detach dance. */
		gui_iface.flis_composite_free();
		if (com.uniq->layers) {
			/* gfit points at the active layer's fits (set by
			 * uniq_set_active_layer at load time).  flis_free_layers
			 * would free that fits along with all the others, leaving
			 * gfit dangling — the subsequent clearfits(gfit) at the
			 * bottom of this function then crashes inside wcsfree on
			 * the freed memory.
			 *
			 * The safe sequence:
			 *   1. Capture the active layer's fits pointer.
			 *   2. NULL out layer->fit so flis_layer_free skips it.
			 *   3. flis_free_layers cleans up every other layer.
			 *   4. Free the captured active-layer fits ourselves
			 *      (clearfits + free, same as flis_layer_free does).
			 *   5. Allocate a fresh empty fits for gfit so the
			 *      trailing clearfits(gfit) and the next
			 *      read_single_image both have a valid struct.
			 *
			 * Steps 4 and 5 are only safe because the tile pool was
			 * drained at the top of this function: the free hands back
			 * the rwlock a worker would otherwise be holding, and the
			 * repoint moves gfit under readers that dereference the
			 * global to find the lock in the first place. */
			flis_layer_t *active = flis_active_layer();
			fits *active_fit = (active && active->fit == gfit) ? active->fit : NULL;
			if (active_fit) active->fit = NULL;
			flis_free_layers(com.uniq);
			if (com.uniq->groups) flis_free_groups(com.uniq);
			if (active_fit) {
				clearfits(active_fit);
				free(active_fit);
			}
			gfit = calloc(1, sizeof(fits));
			if (!gfit) PRINT_ALLOC_ERR;
		}
		release_current_single();
	}
	/* this function frees resources used in the GUI, some of these resources
	 * need to be handled in the GTK+ main thread, so we use an idle function
	 * to deal with them */

	if (!com.headless) {
		gui_iface.on_image_closed();
		/* Refresh the layers panel and the header bar title (set_GUI_CWD via
		 * the flis_gui idle), so closing a FLIS clears both. */
		gui_iface.flis_gui_update();
	}

	/* Hold the WRITER lock across the clear.  The GTK4 display materialises
	 * its tiles on a thread pool (materialise_worker(), gui-gtk4/image_display.c)
	 * which reads gfit's pixel planes under the reader lock; freeing them
	 * without ever taking the writer lock lets a worker read memory clearfits()
	 * has already handed back to the allocator, and it segfaults inside the
	 * float -> LUT -> byte remap.  The window scales with the image: a large
	 * mosaic has enough tiles that the pool is still busy when `close` arrives,
	 * where a small one finishes rendering in time and hides it.  The load path
	 * already guards itself — end_open_single_image() takes the reader lock
	 * around on_image_loaded() — and clearfits() preserves the lock itself
	 * (it memsets only up to offsetof(struct ffit, rwlock)); only the close
	 * path was unguarded.
	 *
	 * The pool is drained at the top of this function rather than merely
	 * quiesced, so by here it is idle and the lock is uncontended.  The lock
	 * stays because the pool is not gfit's only reader: the histogram, ROI,
	 * photometry and background-extraction paths take the reader lock too, and
	 * a close from the processing thread can race any of them.
	 *
	 * Keep this BELOW on_image_closed(): in script mode that call blocks on the
	 * main thread running free_image_data_gui(), so taking the writer lock first
	 * would deadlock against a GUI reader. */
	g_rw_lock_writer_lock(&gfit->rwlock);
	clearfits(gfit);
	g_rw_lock_writer_unlock(&gfit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	siril_log_debug("free_image_data() complete\n");
}

static gboolean end_read_single_image(gpointer p) {
	gui_iface.set_GUI_CAMERA();
	return FALSE;
}

/**
 * Reads an image from disk and stores it in the user allocated destination
 * fits.
 * @param filename
 * @param dest
 * @param realname_out argument can be NULL, and if not, it is set to the
 * real file name of the loaded file, since the given filename can be without
 * extension.
 * @param is_sequence is set to TRUE if the loaded image is in fact a SER or AVI sequence. Can be NULL
 * @return 0 on success
 */
int read_single_image(const char *filename, fits *dest, char **realname_out,
		gboolean allow_sequences, gboolean *is_sequence, gboolean allow_dialogs,
		gboolean force_float, gboolean no_debayer) {
	int retval;
	image_type imagetype;
	char *realname = NULL;
	gboolean single_sequence = FALSE;

	retval = stat_file(filename, &imagetype, &realname);
	if (retval) {
		siril_log_error(_("Error opening image %s: file not found or not supported.\n"), filename);
		free(realname);
		return 1;
	}
	if (imagetype == TYPESER || imagetype == TYPEAVI ||
				(imagetype == TYPEFITS && fitseq_is_fitseq(realname, NULL))) {
		if (allow_sequences) {
			retval = read_single_sequence(realname, imagetype);
			single_sequence = TRUE;
		} else {
			siril_log_error(_("Cannot open a sequence from here\n"));
			free(realname);
			return 1;
		}
	} else {
		/* Report decode progress for this interactive single-image open (the
		 * readers no-op on the progress bar otherwise). */
		set_read_progress_active(TRUE);
		gui_iface.set_progress(PROGRESS_RESET, _("Loading image..."));
		retval = any_to_fits(imagetype, realname, dest, allow_dialogs, force_float);
		gui_iface.set_progress(PROGRESS_DONE, PROGRESS_TEXT_RESET);
		set_read_progress_active(FALSE);
		/* no_debayer lets a caller (e.g. the Python module) suppress debayering
		 * without mutating the global com.pref.debayer.open_debayer. */
		if (!retval && !no_debayer)
			debayer_if_needed(imagetype, dest, FALSE);
		if ((com.pref.debayer.open_debayer && !no_debayer) || imagetype != TYPEFITS)
			update_fits_header(dest);
	}
	if (is_sequence) {
		*is_sequence = single_sequence;
	}
	if (retval && retval != OPEN_IMAGE_CANCEL)
		siril_log_error(_("Opening %s failed.\n"), realname);
	if (realname_out)
		*realname_out = realname;
	else
		free(realname);
	gui_iface.set_last_opened_filetype((int)imagetype);
	siril_add_idle(end_read_single_image, NULL);
	return retval;
}

gboolean end_open_single_image(gpointer arg) {
	com.icc.srgb_hint = FALSE;
	if (!com.headless) {
		g_rw_lock_reader_lock(&gfit->rwlock);
		gui_iface.on_image_loaded();
		g_rw_lock_reader_unlock(&gfit->rwlock);
	}
	return FALSE;
}

/* filename will be freed when the unique file is closed */
int create_uniq_from_gfit(char *filename, gboolean exists, const char *origin) {
	/* If com.uniq is already populated as a FLIS (load_flis ran during
	 * read_single_image via the readfits FLIS dispatch), preserve the
	 * layer/group state and only fill in filename + fileexist.  Without
	 * this guard the calloc-fresh-single below would silently drop the
	 * just-loaded layer stack and is_current_image_flis() would return
	 * FALSE on a freshly-opened FLIS file. */
	if (com.uniq && com.uniq->layers) {
		g_free(com.uniq->filename);
		com.uniq->filename = filename;
		com.uniq->fileexist = exists;
		/* When pixel math replaces the active layer of an open FLIS, the undo
		 * states do not lead to these pixels.  After a load there are none. */
		undo_flush();
		/* chans / fit / icc state already set by load_flis */
		return 0;
	}
	/* Most callers have closed the previous image, but not pixel math. */
	reset_current_single();
	if (!com.uniq)
		nde_checkpoint_attach_current(calloc(1, sizeof(single)));
	if (!com.uniq) {
		PRINT_ALLOC_ERR;
		return -1;
	}
	com.uniq->filename = filename;
	com.uniq->fileexist = exists;
	com.uniq->chans = gfit->naxes[2];
	com.uniq->fit = gfit;
	/* Promote any ICC profile that the loader read from the file.  The
	 * loader stages profiles via current_image_set_icc_profile, which
	 * routes to the staging area when com.uniq is NULL (i.e. during
	 * load, before this function runs). */
	install_staged_icc_profile();

	/* Where this image came from, as the first step of its history.  After
	 * com.uniq exists, because that is where the history lives.  A generated
	 * result's @filename is a label rather than a path, so only a real file
	 * gets a basename out of it. */
	gchar *base = g_strcmp0(origin, "file") ? NULL :
			g_path_get_basename(filename ? filename : "");
	gchar *summary = base ? g_strdup_printf(_("Opened '%s'"), base)
	                      : g_strdup(filename ? filename : _("New image"));
	nde_capture_image_origin(origin, base ? base : filename, summary);
	g_free(summary);
	g_free(base);
	return 0;
}

/* Actual open, without the "is another job running" guard.  Callers that
 * already own the processing thread (the GUI's threaded open, which reserves
 * the slot before running this on the worker) must use this variant — the
 * guard in open_single_image() would otherwise see their own reservation as a
 * conflict and refuse.  All other callers go through open_single_image(). */
int open_single_image_internal(const char* filename) {
	int retval = 0;
	char *realname = NULL;
	gboolean is_single_sequence;

	/* first, close everything */
	close_sequence(FALSE);	// closing a sequence if loaded
	close_single_image();	// close the previous image and free resources

	/* Drop any profile a previous load (e.g. a sequence-frame display)
	 * left in the ICC staging area, so it cannot be installed onto this
	 * image if the file about to be read carries no profile. */
	stage_icc_profile_for_pending_image(NULL, FALSE);

	/* open the new file */
	retval = read_single_image(filename, gfit, &realname, TRUE, &is_single_sequence, TRUE, FALSE, FALSE);
	if (retval) {
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Error opening file"),
				_("There was an error when opening this image. "
						"See the log for more information."));
		free(realname);
		return 1;
	}

	if (!is_single_sequence) {
		siril_log_debug("Loading image OK, now displaying\n");

		/* Now initializing com struct */
		com.seq.current = UNRELATED_IMAGE;
		create_uniq_from_gfit(realname, get_type_from_filename(realname) == TYPEFITS, "file");
		if (!com.headless)
			gui_iface.execute_idle_sync(end_open_single_image, NULL);
	} else {
		free(realname);
	}
	gui_iface.reset_cut_gui_filedependent(NULL);
	gui_iface.check_icc_identical_to_monitor();
	return retval;
}

/* This function is used to load a single image, meaning outside a sequence,
 * whether a sequence is loaded or not, whether an image was already loaded or
 * not. The opened file is available in the usual global variable for current
 * image, gfit->
 */
int open_single_image(const char* filename) {
	if (processing_script_refuses(_("Opening an image")))
		return 1;
	/* Check we aren't running a processing thread otherwise it will clobber gfit
	 * when it finishes and cause a segfault.
	 */
	if (processing_is_job_active() || (!com.script && !com.python_command
			&& processing_is_reserved_for_replay())) {
		siril_log_error(_("Cannot open another file while the processing thread is still operating on the current one!\n"));
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Error opening file"),
				_("There was an error when opening this image. "
						"See the log for more information."));
		return 1;
	}
	return open_single_image_internal(filename);
}

/* ── threaded single-image open, worker + install halves ──────────────────
 *
 * The straight-line open_single_image_internal() frees and reallocates gfit
 * (close_single_image() + read_single_image()) in place.  Running that on the
 * processing worker (see open_image_threaded() in open_dialog.c) to keep the
 * progress bar live races the display's gfit readers: the main-thread
 * autostretch remap and the lazy-tile materialise pool both read gfit (and
 * compute statistics()) under gfit->rwlock as readers, expecting a cooperating
 * writer.  The open path never took the writer lock, so a redraw landing
 * mid-load read a half-freed gfit and crashed inside statistics().
 *
 * The two functions below split the work so gfit is only ever mutated on the
 * main thread under the writer lock: the worker decodes into a private fits
 * (gfit untouched, fully readable throughout the slow decode), and the main
 * thread swaps the result into gfit with the same quiesce-pool + writer-lock
 * discipline used by generic_image_worker() and copy_backup_to_gfit(). */

/* TRUE if `filename` resolves to a sequence (SER/AVI/FITS cube) rather than a
 * single image.  Mirrors the detection in read_single_image() so the threaded
 * open can route sequences through the synchronous (main-thread) path — they
 * load gfit/com.seq directly and are not handled by the local-fits worker. */
gboolean single_image_path_is_sequence(const char *filename) {
	image_type imagetype;
	char *realname = NULL;
	if (stat_file(filename, &imagetype, &realname))
		return FALSE;	/* not found / unsupported: let the real open report it */
	gboolean is_seq = (imagetype == TYPESER || imagetype == TYPEAVI ||
			(imagetype == TYPEFITS && fitseq_is_fitseq(realname, NULL)));
	free(realname);
	return is_seq;
}

/* TRUE if `filename` is a FLIS file.  Like sequences, FLIS files must be routed
 * through the synchronous (main-thread) open path: the FLIS layer stack is
 * loaded into gfit/com.uniq by load_flis (dispatched from readfits only when
 * the destination fits IS gfit), which the threaded worker's decode into a
 * private fits bypasses — producing a flat thumbnail with no layers. */
gboolean single_image_path_is_flis(const char *filename) {
	image_type imagetype;
	char *realname = NULL;
	if (stat_file(filename, &imagetype, &realname))
		return FALSE;	/* not found / unsupported: let the real open report it */
	gboolean is_flis = (imagetype == TYPEFITS && is_flis_file(realname));
	free(realname);
	return is_flis;
}

/* Worker half: decode `filename` into a freshly allocated fits WITHOUT touching
 * gfit, so the displayed image stays valid and readable by the GUI and the
 * lazy-tile pool for the whole decode.  Returns the new fits (installed by
 * install_new_single_image() on the main thread), or NULL on error with
 * *retval set.  Single images only — callers route sequences elsewhere. */
fits *read_new_single_image(const char *filename, char **realname_out, int *retval) {
	fits *newfit = calloc(1, sizeof(fits));
	if (!newfit) {
		PRINT_ALLOC_ERR;
		if (retval)
			*retval = 1;
		return NULL;
	}
	gboolean is_seq = FALSE;
	/* Register newfit as the ICC destination for this load (also drops any
	 * stale staged profile): loaders route its embedded profile into the
	 * staging area, from where install_new_single_image() →
	 * create_uniq_from_gfit() installs it onto the new com.uniq.  The old
	 * image's com.uniq is still live here and must not be touched. */
	icc_profile_set_pending_fit(newfit);
	int rv = read_single_image(filename, newfit, realname_out, FALSE, &is_seq,
			TRUE, FALSE, FALSE);
	icc_profile_set_pending_fit(NULL);
	if (retval)
		*retval = rv;
	if (rv) {
		/* Failed load: nothing will consume the staging — drop it. */
		stage_icc_profile_for_pending_image(NULL, FALSE);
		clearfits(newfit);
		free(newfit);
		return NULL;
	}
	return newfit;
}

/* Swap `src` into gfit under gfit's writer lock, leaving the previous gfit
 * contents in `src`.  The tile pool is quiesced first (its workers honour
 * gui.suppress_drawarea_redraw), so the non-recursive writer lock is granted in
 * bounded time even while the pool is churning, and the swap itself takes no
 * further locks — matching generic_image_worker()'s install window. */
static void swap_into_gfit(fits *src) {
	gui_iface.set_suppress_redraws(TRUE);
	g_rw_lock_writer_lock(&gfit->rwlock);
	fits_swap_all_except_rwlock(gfit, src);
	g_rw_lock_writer_unlock(&gfit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
}

/* Main-thread half: install the worker-decoded `newfit` into gfit and refresh
 * the GUI, mirroring the tail of open_single_image_internal().  `newfit` and
 * `realname` (ownership transferred; realname passes to com.uniq) are consumed.
 * Must run on the GTK main thread.  Returns 0 on success. */
int install_new_single_image(fits *newfit, char *realname) {
	/* Detach the old image into a private holder, leaving gfit valid-but-empty.
	 * The old pixels/stats/ICC now live in oldimg; close_single_image() below
	 * then runs against an empty gfit, so its clearfits(gfit)/clear_backup()
	 * path neither races a reader nor recurses on the writer lock. */
	fits *oldimg = calloc(1, sizeof(fits));
	if (!oldimg) {
		PRINT_ALLOC_ERR;
		clearfits(newfit);
		free(newfit);
		free(realname);
		return 1;
	}
	swap_into_gfit(oldimg);				/* gfit = empty, oldimg = old image */

	close_sequence(FALSE);				/* close a sequence if one was loaded */
	close_single_image();				/* tear down old-image state (empty gfit) */
	clearfits(oldimg);				/* free the old pixels/stats/ICC/WCS */
	free(oldimg);

	swap_into_gfit(newfit);				/* gfit = new image, newfit = empty */
	clearfits(newfit);
	free(newfit);

	/* Register the single image and refresh the GUI (already on the main
	 * thread, so end_open_single_image() is called directly rather than via
	 * execute_idle_sync() as the straight-line path does from the worker). */
	com.seq.current = UNRELATED_IMAGE;
	create_uniq_from_gfit(realname, get_type_from_filename(realname) == TYPEFITS, "file");
	if (!com.headless)
		end_open_single_image(NULL);
	gui_iface.reset_cut_gui_filedependent(NULL);
	gui_iface.check_icc_identical_to_monitor();
	return 0;
}

/* updates the GUI to reflect the opening of a single image, found in gfit and com.uniq */
gboolean open_single_image_from_gfit(gpointer user_data) {
	siril_log_debug("gui_function(open_single_image_from_gfit, NULL)\n");
	/* now initializing everything
	 * code based on seq_load_image or set_seq (sequence.c) */

	gui_iface.initialize_display_mode();

	gui_iface.update_zoom_label();

	init_layers_hi_and_lo_values(MIPSLOHI); // If MIPS-LO/HI exist we load these values. If not it is min/max

	gui_iface.sliders_mode_set_state(gui_iface.get_sliders_mode());
	gui_iface.set_cutoff_sliders_max_values();
	gui_iface.set_cutoff_sliders_values();

	gui_iface.update_display_mode_state();
	gui_iface.update_prepro_interface(TRUE);
	gui_iface.adjust_sellabel();

	gui_iface.display_filename();	// display filename in gray window
	gui_iface.set_precision_switch(); // set precision on screen

	/* update menus */
	gui_iface.update_menu_item();

	gui_iface.close_tab();
	gui_iface.init_right_tab();

	gui_iface.remap_all_vports();
	gui_iface.update_histogram();
	gui_iface.redraw_image(REDRAW_ALL);
	/* Tell the layers panel to refresh.  Unconditional so opening a
	 * non-FLIS file also clears the previously-shown layers (panel
	 * survives across image switches per §4.1).  flis_gui_update
	 * schedules an idle that's a no-op if the panel isn't visible,
	 * so this is cheap when the user hasn't opened the panel. */
	gui_iface.flis_gui_update();
	/* If the loaded file is a FLIS, present the panel automatically so
	 * the user sees their layer stack without having to fish for the
	 * Tools menu / Ctrl+L shortcut.  No-op for plain FITS / sequences
	 * (the helper checks is_current_image_flis itself). */
	gui_iface.flis_gui_present_if_flis();
	return FALSE;
}

gboolean update_single_image_from_gfit(gpointer user_data) {
	/* a variation on open_single_image_from_gfit that only
	 does the things necessary when key aspects may have
	 changed (eg changed number of channels, bitpix etc.)*/

	/* Not waiting: this is the main thread, and the operation may take long. */
	fits *locked = gfit_reader_trylock();
	if (!locked) {
		if (!com.quitting)
			g_timeout_add(100, update_single_image_from_gfit, NULL);
		return FALSE;
	}
	init_layers_hi_and_lo_values(MIPSLOHI); // If MIPS-LO/HI exist we load these values. If not it is min/max

	gui_iface.sliders_mode_set_state(gui_iface.get_sliders_mode());
	gui_iface.set_cutoff_sliders_max_values();
	gui_iface.set_cutoff_sliders_values();

	gui_iface.set_precision_switch(); // set precision on screen

	gui_iface.close_tab();
	gui_iface.init_right_tab();

	gui_iface.remap_all_vports();
	gui_iface.update_histogram();
	gfit_reader_unlock(locked);
	gui_iface.flis_gui_update();	/* its thumbnails are of the old pixels */
	gui_iface.redraw_image(REDRAW_ALL);
	return FALSE;
}

/* searches the image for minimum and maximum pixel value, on each layer
 * the values are stored in fit->min[layer] and fit->max[layer] */
int image_find_minmax(fits *fit) {
	int layer;
	if (fit->maxi > 0.0)
		return 0;
	fit->mini = DBL_MAX;
	fit->maxi = -DBL_MAX;
	for (layer = 0; layer < fit->naxes[2]; ++layer) {
		// calling statistics() saves stats in the fit already, we don't need
		// to use the returned handle
		free_stats(statistics(NULL, -1, fit, layer, NULL, STATS_MINMAX, SINGLE_THREADED));
		if (!fit->stats || !fit->stats[layer])
			return -1;
		fit->maxi = max(fit->maxi, fit->stats[layer]->max);
		fit->mini = min(fit->mini, fit->stats[layer]->min);
	}
	return 0;
}

static void fit_lohi_to_layers(fits *fit, double lo_in, double hi_in, WORD *lo_out, WORD *hi_out) {
	if (fit->type == DATA_USHORT) {
		*lo_out = (WORD)lo_in;
		*hi_out = (WORD)hi_in;
	} else if (fit->type == DATA_FLOAT) {
		*lo_out = float_to_ushort_range((float)lo_in);
		*hi_out = float_to_ushort_range((float)hi_in);
	}
}

/* gfit has been loaded, now we copy the hi and lo values into the com.uniq or com.seq layers.
 * gfit->hi and gfit->lo may only be available in some FITS files; if they are not available, the
 * min and max value for the layer is used.
 * If gfit changed, its hi and lo values need to be updated, and they are taken from min and
 * max.
 */
void init_layers_hi_and_lo_values(sliders_mode force_minmax) {
	init_layers_hi_and_lo_values_from(force_minmax, gfit);
}

/* As above, but against an explicit fits.  A FLIS document displays the
 * composite while gfit is the active layer on its own, so the caller has to
 * say which of the two the display range should describe — see
 * notify_gfit_data_modified(), where MINMAX must measure the composite (that
 * is what is on screen) and MIPSLOHI must read the active layer (only that
 * carries the MIPS-LO/HI keywords). */
void init_layers_hi_and_lo_values_from(sliders_mode force_minmax, fits *src) {
	if (force_minmax == USER || !src) return;
	WORD lo = 0, hi = 0xFFFF;
	sliders_mode sliders;
	if (src->keywords.hi == 0 || force_minmax == MINMAX || !com.pref.use_mips_lohi) {
		sliders = MINMAX;
		image_find_minmax(src);
		fit_lohi_to_layers(src, src->mini, src->maxi, &lo, &hi);
	} else {
		sliders = MIPSLOHI;
		hi = src->keywords.hi;
		lo = src->keywords.lo;
	}
	gui_iface.update_display_range_after_load((int)sliders, (int)lo, (int)hi);
}

int single_image_is_loaded() {
	return (com.uniq != NULL && com.uniq->chans > 0);
}

/**************** updating the single image *******************/

/* generic idle function for end of operation on gfit */
gboolean end_gfit_operation(gpointer data G_GNUC_UNUSED) {
	// this function should not contain anything required by the execution
	// of the operation because it won't be run in headless

	siril_log_debug("end of gfit operation - idle function\n");
	/* This also requests the cancellation of the running job.  If there is one
	 * here it isn't the operation that ended, but for example one that runs
	 * while a dialog puts the original image back. */
	if (!processing_is_job_active())
		stop_processing_thread();

	// Check the mask tab visibility is correct
	gui_iface.show_or_hide_mask_tab_async();

	gui_iface.refresh_histogram_if_visible(); // histogram data already computed in notify_gfit_data_modified()

	/* update bit depth selector */
	gui_iface.on_precision_changed();

	/* update display of gfit name (useful if it changes) */
	gui_iface.adjust_sellabel();
	gui_iface.display_filename();

	// compute new min and max if needed for display and update sliders
	gui_iface.set_cutoff_sliders_values();

	/* re-enable the display-mode menu disabled at the start of single-image ops */
	gui_iface.enable_display_mode_menu();

	if (com.python_command) // must be synchronous to prevent a crash where this is still running while the next command runs
		gui_iface.redraw_image(REDRAW_ALL);
	else
		gui_iface.redraw_image_async(REDRAW_ALL);	// queues a redraw if !com.script

	gui_iface.redraw_previews();

	gui_iface.set_busy(FALSE); // called from current thread if !com.script, idle else
	return FALSE;
}

/* to be called after each operation that modifies the content of gfit, at the
 * end of a processing operation, not for previews */
void gfit_modified_update_gui() {
	gui_iface.execute_idle_sync(end_gfit_operation, NULL);
}

/* Must be called on the data-processing thread (worker or script thread) after
 * gfit data is modified, before the thread ends.  Handles all aspects relating
 * to gfit itself: invalidates cached statistics and histogram, computes fresh
 * histogram data, remaps the Cairo display buffers, and recomputes the display
 * range.  The pixel work is thread-safe; any GTK widget-state updates it
 * triggers are dispatched as idle callbacks so they run on the main thread.
 *
 * In non-Python script mode the expensive work (histogram computation, Cairo
 * remap, display-range recalculation) is skipped: there is no point updating
 * the display buffers for every intermediate command in a script when the
 * result will never be shown until the script ends.  The cache-invalidation
 * calls are always made so that subsequent commands see stale stats/histograms
 * as dirty and recompute them on demand.  execute_script() calls this function
 * again after clearing com.script so the final result is displayed correctly. */
static void notify_data_modified(gboolean only_active_layer);

static gboolean layers_are_chromatic(void) {
	/* if the layers are in use, their operation notifies again */
	if (!flis_stack_reader_trylock())
		return FALSE;
	const gboolean chromatic = flis_composite_is_chromatic();
	flis_stack_reader_unlock();
	return chromatic;
}

void notify_gfit_data_modified() {
	notify_data_modified(FALSE);
}

/* Same, when nothing but the active layer's pixels, mask or position changed:
 * the display then keeps what it has cached for the other layers. */
void notify_active_layer_modified() {
	notify_data_modified(TRUE);
}

static gint later_pending = 0;

static gboolean modified_later(gpointer user_data) {
	if (!com.quitting) {
		fits *fit = gfit_reader_trylock();
		if (!fit)
			return G_SOURCE_CONTINUE;
		gfit_reader_unlock(fit);
	}
	/* before the work, which may meet the next operation */
	g_atomic_int_set(&later_pending, 0);
	if (com.quitting)
		return G_SOURCE_REMOVE;
	/* notify_data_modified() leaves the drawing to the job if there is one, but
	 * this may be another job than the one that was in the way. */
	if (processing_is_job_active())
		gui_iface.remap_all_vports();
	else
		notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	return G_SOURCE_REMOVE;
}

void notify_gfit_data_modified_later(void) {
	if (!com.headless && !com.quitting && g_atomic_int_compare_and_exchange(&later_pending, 0, 1))
		g_timeout_add(100, modified_later, NULL);
}

static void notify_data_modified(gboolean only_active_layer) {
	/* During application shutdown the loaded image is being torn down and the
	 * display is going away, so recomputing the histogram and remapping the
	 * (about-to-be-freed) pixels is pure waste — and laggy on a large image. */
	if (com.quitting)
		return;
	invalidate_stats_from_fit(gfit);
	/* FLIS: the modification just happened on gfit (= the active layer's
	 * pixels).  Both the §3.1 CPU composite cache and the §3.2 per-layer
	 * GPU texture cache hold the previous version of that layer — drop
	 * them so the next redraw sees the new pixels. */
	if (is_current_image_flis()) {
		const flis_layer_t *active = only_active_layer ? flis_active_layer() : NULL;
		if (active && active->fit == gfit)
			gui_iface.flis_display_invalidate(FLIS_INV_LAYER_PIXELS, active->item_id);
		else
			gui_iface.flis_invalidate_composite();
		/* A colour-managed document promoted from a mono image keeps its
		 * Gray profile even after tinted layers turn the composite
		 * chromatic; the display then pushes the colour composite through
		 * a Gray→monitor transform, which preserves luminance and
		 * discards chroma — a perfectly mono on-screen rendition of a
		 * colour image (the "mono LRGB" bug).  Upgrade to the RGB working
		 * profile, the same channel decision icc_auto_assign() makes
		 * against flis_composite_naxes2().  One-shot: after the upgrade
		 * the colorspace test no longer matches. */
		if (com.uniq->color_managed && com.uniq->icc_profile
		    && cmsGetColorSpace(com.uniq->icc_profile) == cmsSigGrayData
		    && layers_are_chromatic()) {
			siril_log_message(_("FLIS: the composite is now colour — replacing the "
					"mono document ICC profile with the RGB working profile\n"));
			current_image_set_icc_profile(copyICCProfile(com.icc.working_standard));
			refresh_icc_transforms();
			gui_iface.check_icc_identical_to_monitor();
		}
		/* The stack may have just changed colour — tinting a mono layer is
		 * enough — and the viewport set was decided once, at open time.
		 * Ask again here, where every edit to the document arrives, rather
		 * than at each of the places one can be made. */
		gui_iface.sync_colour_vports();
	}
	gui_iface.flis_gui_update();	/* the layers panel shows a plain image too */
	// The following are only required in GUI mode
	if (!com.headless) {
		/* Hold histogram_mutex across the invalidate+recompute pair so the
		 * main thread never sees a partially-nullified layers_hist[] array.
		 * update_histo_mtf() on the main thread acquires the same mutex. */
		g_mutex_lock(&com.histogram_mutex);
		gui_iface.invalidate_histogram();
		// Skip expensive pixel work mid-script; display is flushed at script end.
		if (com.script && !com.python_script) {
			g_mutex_unlock(&com.histogram_mutex);
			return;
		}
		/* Do not remap if a job on the worker thread is currently writing gfit.
		 * The worker calls this function itself from within generic_image_worker,
		 * so we must allow that path through — hence the processing_in_worker_thread()
		 * exemption.  Any other caller that arrives while a job is active (e.g. a
		 * GTK slider callback during a Python script command) would race against the
		 * worker reading/writing gfit pixel data.  The job's own call, and the
		 * subsequent end_gfit_operation idle, will update the display correctly. */
		if (!processing_in_worker_thread() && processing_is_job_active()) {
			g_mutex_unlock(&com.histogram_mutex);
			return;
		}
		/* An operation that started meanwhile, on another thread */
		fits *locked = gfit_reader_trylock();
		if (!locked) {
			g_mutex_unlock(&com.histogram_mutex);
			notify_gfit_data_modified_later();
			return;
		}
		/* For FLIS the histogram dialog should show the composite's
		 * distribution, not the active layer in isolation.  NULL for a
		 * plain image, in which case the active layer IS the image. */
		fits *composite = (fits *)gui_iface.flis_get_composite();
		gui_iface.compute_histo_for_fit(composite ? composite : gfit); // GTK toggle update deferred to idle
		g_mutex_unlock(&com.histogram_mutex);

		/* Update hi/lo display range BEFORE remapping so the first
		 * rendered frame of a new image uses the correct stretch (not
		 * stale values from the previously displayed image).  Which fits
		 * the range must describe is mode-dependent, and is now said in
		 * the argument rather than by aliasing gfit around the call:
		 *
		 *   USER     → no-op (init returns early); manual values kept.
		 *   MIPSLOHI → the ACTIVE LAYER.  init reads keywords.hi/lo, which
		 *              only the active-layer fits carries — the composite
		 *              is a transient build with no keywords.  Skip the
		 *              call entirely when keywords.hi == 0 (common for
		 *              FLIS layers added from stacker output without
		 *              MIPS-HI), otherwise init's fallback would silently
		 *              flip gui.sliders to MINMAX and leave the display
		 *              "too dark".
		 *   MINMAX   → the COMPOSITE.  init runs image_find_minmax, and
		 *              what is actually displayed is the composite — so
		 *              the LUT range must match the composite's min/max,
		 *              not the active layer's.  Measuring the active layer
		 *              (the pre-fix behaviour) made the LUT track a
		 *              different image than the one on screen, producing
		 *              "too dark" / "too bright" wherever the composite
		 *              range differed from the active layer's. */
		g_mutex_lock(&com.mutex);
		sliders_mode sm = (sliders_mode)gui_iface.get_sliders_mode();
		/* With MIPS-LO/HI disabled in preferences, init falls back to
		 * MINMAX, which must measure the composite like the MINMAX branch. */
		if (sm == MIPSLOHI && com.pref.use_mips_lohi) {
			/* The hi == 0 skip is FLIS-only (see the comment above);
			 * ordinary images keep the historical behaviour where init
			 * falls back to MINMAX for files without MIPS-HI — skipping
			 * for them left the display range stale after operations on
			 * e.g. TIFF/PNG-sourced images. */
			if (!is_current_image_flis() || gfit->keywords.hi != 0)
				init_layers_hi_and_lo_values_from(sm, gfit);
		} else if (sm != USER) /* MINMAX */ {
			init_layers_hi_and_lo_values_from(sm, composite ? composite : gfit);
		}
		g_mutex_unlock(&com.mutex);
		flis_composite_unref(composite);
		gfit_reader_unlock(locked);
		gui_iface.remap_all_vports(); // Updates the Cairo image buffers based on applying the remap LUT to gfit
	}
}

gboolean enforce_area_in_fits(fits *fit, rectangle *area) {
        gboolean has_crossed = FALSE;
        int rx = fit->rx, ry = fit->ry;
        if (area->w > rx) {
                area->w = rx;
                has_crossed = TRUE;
        }
        if (area->h > ry) {
                area->h = ry;
                has_crossed = TRUE;
        }
        if (area->x < 0) {
                area->x = 0;
                has_crossed = TRUE;
        }
        if (area->y < 0) {
                area->y = 0;
                has_crossed = TRUE;
        }
        if (area->x + area->w > rx) {
                area->x = rx - area->w;
                has_crossed = TRUE;
        }
        if (area->y + area->h > ry) {
                area->y = ry - area->h;
                has_crossed = TRUE;
        }
        return has_crossed;
}

