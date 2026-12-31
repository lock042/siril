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

/* TODO: is there an opportunity to make this more efficient so that
 * either an image-only undo state, a mask-only undo state or a "both"
 * undo state can be saved, to reduce the size of undo states in storage?
 * The "both" state would apply to geometry changing operations. */

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#ifdef _WIN32
#include <windows.h>
#include <io.h>  /* _get_osfhandle */
#endif

#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_solution.h"
#include "core/nde/nde_trial.h"
#include "core/processing_thread.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/swap_io.h"
#include "core/undo.h"
#include "io/annotation_catalogues.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"

#ifndef O_BINARY
#define O_BINARY 0
#endif

static size_t mask_elem_size(int bitpix) {
	switch (bitpix) {
		case 8:  return sizeof(uint8_t);
		case 16: return sizeof(uint16_t);
		case 32: return sizeof(float);
		default: return 0;
	}
}

/* An anonymous swap file holding @fit's mask, placed like any undo state
 * (nde_swapdir.h).  The fd; -1 when there is no mask (not an error); -2 on
 * error. */
static int undo_build_mask_swapfile(fits *fit) {
	if (!fit->mask || !fit->mask->data)
		return -1;  /* no mask - not an error */

	size_t n_pixels = fit->naxes[0] * fit->naxes[1];
	size_t elem_size = mask_elem_size(fit->mask->bitpix);
	if (!elem_size) {
		siril_log_error(_("Error: Invalid mask bitpix value: %d\n"), fit->mask->bitpix);
		return -2;
	}
	int fd = nde_swap_store_anon(NDE_SNAP_UNDO, fit->mask->data, n_pixels * elem_size);
	if (fd < 0) {
		siril_log_error(_("File I/O Error: Unable to write mask swap file: [%s]\n"), strerror(errno));
		return -2;
	}
	return fd;
}

/* =====================================================================
 * FLIS swap-file builders — filename-mode (stage 1.4)
 * =====================================================================
 *
 * Filename-mode is required by multi-layer FLIS undo because keeping N
 * open fds per undo entry (one per layer) exhausts the OS fd limit at
 * modest layer counts.  Filename-mode trades the delete-on-close
 * orphan-safety of fd-mode for unbounded multi-file capacity: the
 * caller stores the returned path and must call g_unlink + g_free when
 * the entry is destroyed (undo_free_item handles this uniformly).
 *
 * The fd-mode helpers (undo_build_swapfile / undo_build_mask_swapfile)
 * stay in place above and continue to back undo_save_state.  These
 * _named variants exist purely for FLIS callers.
 * ===================================================================== */

/* Returns 0 on success, 1 on error.  On success *out_filename owns a
 * heap-allocated path that the caller is responsible for. */
static int undo_build_swapfile_named(fits *fit, char **out_filename) {
	*out_filename = NULL;
	size_t size = fit->naxes[0] * fit->naxes[1] * fit->naxes[2];
	const void *data = NULL;
	size_t bytes = 0;
	if (fit->type == DATA_USHORT) {
		data = fit->data;
		bytes = size * sizeof(WORD);
	} else if (fit->type == DATA_FLOAT) {
		data = fit->fdata;
		bytes = size * sizeof(float);
	}
	/* In this process's session directory of the chosen tier, so a crash
	 * leaves it where the next start sweeps it (nde_swapdir.h). */
	gchar *path = data ? nde_swap_store_named(NDE_SNAP_UNDO, "siril_swp-", data, bytes) : NULL;
	if (!path) {
		siril_log_error(_("File I/O Error: Unable to write swap file: [%s]\n"),
		                strerror(data ? errno : EINVAL));
		return 1;
	}
	*out_filename = path;
	return 0;
}

/* Returns 0 on success (whether or not a mask was present); on success
 * *out_filename is non-NULL if a mask was written, NULL if the fit had
 * no mask.  Returns 1 on error. */
static int undo_build_mask_swapfile_named(fits *fit, char **out_filename) {
	*out_filename = NULL;
	if (!fit->mask || !fit->mask->data)
		return 0; /* no mask — success with NULL filename */

	size_t n_pixels = fit->naxes[0] * fit->naxes[1];
	size_t elem_size = mask_elem_size(fit->mask->bitpix);
	if (!elem_size) {
		siril_log_error(_("Error: Invalid mask bitpix value: %d\n"), fit->mask->bitpix);
		return 1;
	}
	gchar *path = nde_swap_store_named(NDE_SNAP_UNDO, "siril_msk-",
	                                   fit->mask->data, n_pixels * elem_size);
	if (!path) {
		siril_log_error(_("File I/O Error: Unable to write mask swap file: [%s]\n"), strerror(errno));
		return 1;
	}
	*out_filename = path;
	return 0;
}

/* Write a layermask_t to a new temporary swap file.  On success sets
 * *out_filename, *out_w, *out_h, *out_bitpix and returns 0.
 * On a NULL or empty mask, *out_filename is set to NULL and 0 is
 * returned (not an error).  On real error returns 1. */
static int undo_build_lmask_swapfile(layermask_t *lm,
                                     char **out_filename,
                                     size_t *out_w, size_t *out_h,
                                     guint8 *out_bitpix) {
	*out_filename = NULL;
	*out_w = 0;
	*out_h = 0;
	*out_bitpix = 0;

	if (!lm || !lm->data)
		return 0;

	size_t elem_size;
	switch (lm->bitpix) {
		case 8:  elem_size = sizeof(uint8_t);  break;
		case 16: elem_size = sizeof(uint16_t); break;
		case 32: elem_size = sizeof(float);    break;
		default:
			siril_log_warning(_("undo_build_lmask_swapfile: unsupported bitpix %d\n"),
			                  (int)lm->bitpix);
			return 1;
	}

	size_t total = lm->w * lm->h * elem_size;
	gchar *nameBuff = nde_swap_store_named(NDE_SNAP_UNDO, "siril_lmsk-", lm->data, total);
	if (!nameBuff) {
		siril_log_error(_("File I/O Error: Unable to write lmask swap file: [%s]\n"),
		                strerror(errno));
		return 1;
	}

	*out_filename = g_atomic_rc_box_dup(strlen(nameBuff) + 1, nameBuff);
	g_free(nameBuff);
	*out_w        = lm->w;
	*out_h        = lm->h;
	*out_bitpix   = lm->bitpix;
	return 0;
}

static void unlink_file(gpointer filename) {
	g_unlink(filename);
}

/* @filename from undo_build_lmask_swapfile(), or NULL.  Two entries can have it. */
static void drop_lmask_file(char *filename) {
	if (filename)
		g_atomic_rc_box_release_full(filename, unlink_file);
}

/* Read an entire swap file into a freshly allocated buffer.  Returns the
 * buffer (caller frees) or NULL on error. */
static void *read_swap_file(const char *filename, size_t expected) {
	int fd = g_open(filename, O_RDONLY | O_BINARY, 0);
	if (fd == -1) {
		siril_log_error(_("Undo: cannot open swap file %s: [%s]\n"),
		                filename, strerror(errno));
		return NULL;
	}
	void *buf = malloc(expected);
	if (!buf) { PRINT_ALLOC_ERR; g_close(fd, NULL); return NULL; }
	gboolean ok = swap_read_all(fd, buf, expected);
	g_close(fd, NULL);
	if (!ok) {
		siril_log_error(_("Undo: short read on swap file %s\n"), filename);
		free(buf);
		return NULL;
	}
	return buf;
}

/* An undo first reads all that it puts back, and then changes the document: if there
 * is no memory nothing has changed.  These consume @data; NULL if there is none. */
static mask_t *new_mask(void *data, guint8 bitpix) {
	mask_t *m = data ? calloc(1, sizeof(mask_t)) : NULL;
	if (!m) {
		free(data);
		return NULL;
	}
	m->data = data;
	m->bitpix = bitpix;
	return m;
}

static layermask_t *new_lmask(void *data, size_t w, size_t h, guint8 bitpix) {
	layermask_t *lm = data ? calloc(1, sizeof(layermask_t)) : NULL;
	if (!lm) {
		free(data);
		return NULL;
	}
	lm->data = data;
	lm->w = w;
	lm->h = h;
	lm->bitpix = bitpix;
	return lm;
}

/* The layer mask in the file @filename, NULL: there was none.  FALSE on failure */
static gboolean read_lmask(const char *filename, size_t w, size_t h, guint8 bitpix, layermask_t **out) {
	*out = NULL;
	if (!filename)
		return TRUE;
	const size_t elem = mask_elem_size(bitpix);
	*out = elem ? new_lmask(read_swap_file(filename, w * h * elem), w, h, bitpix) : NULL;
	return *out != NULL;
}

/* Give @fit the processing mask @m, or none */
static void put_mask(fits *fit, mask_t *m) {
	if (fit->mask)
		free_mask(fit->mask);
	fit->mask = m;
}

static void record_keywords(undo_keywords *to, const fits *fit) {
	to->focal_length = fit->keywords.focal_length;
	to->pixel_size_x = fit->keywords.pixel_size_x;
	to->pixel_size_y = fit->keywords.pixel_size_y;
	to->binning_x = fit->keywords.binning_x;
	to->binning_y = fit->keywords.binning_y;
	to->bayer_xoffset = fit->keywords.bayer_xoffset;
	to->bayer_yoffset = fit->keywords.bayer_yoffset;
	g_strlcpy(to->bayer_pattern, fit->keywords.bayer_pattern, FLEN_VALUE);
	g_strlcpy(to->row_order, fit->keywords.row_order, FLEN_VALUE);
	to->mask_active = fit->mask_active;
}

static void restore_keywords(fits *fit, const undo_keywords *from) {
	fit->keywords.focal_length = from->focal_length;
	fit->keywords.pixel_size_x = from->pixel_size_x;
	fit->keywords.pixel_size_y = from->pixel_size_y;
	fit->keywords.binning_x = from->binning_x;
	fit->keywords.binning_y = from->binning_y;
	fit->keywords.bayer_xoffset = from->bayer_xoffset;
	fit->keywords.bayer_yoffset = from->bayer_yoffset;
	g_strlcpy(fit->keywords.bayer_pattern, from->bayer_pattern, FLEN_VALUE);
	g_strlcpy(fit->keywords.row_order, from->row_order, FLEN_VALUE);
	fit->mask_active = from->mask_active;
}

/* =====================================================================
 * Compound-undo per-layer entry helpers
 * ===================================================================== */

static void free_layer_entry(historic_layer_entry_t *e) {
	if (!e) return;
	if (e->filename)       { g_unlink(e->filename);       g_free(e->filename); }
	if (e->mask_filename)  { g_unlink(e->mask_filename);  g_free(e->mask_filename); }
	drop_lmask_file(e->lmask_filename);
	g_free(e->layer_props);
	if (e->wcslib) { wcsfree(e->wcslib); free(e->wcslib); }
	if (e->icc_profile) cmsCloseProfile(e->icc_profile);
	/* note: callers free the array of entries; we only free contents. */
}

/* Fill a flis_layer_props_t from a layer's live state.  Shared by every
 * save path that snapshots layer properties. */
static void snapshot_layer_props(const flis_layer_t *lay, flis_layer_props_t *p) {
	p->blend_mode   = lay->blend_mode;
	p->opacity      = lay->opacity;
	p->visible      = lay->visible;
	p->locked       = lay->locked;
	p->has_tint     = lay->has_tint;
	p->tint         = lay->layer_tint;
	p->lmask_active = lay->lmask_active;
	p->position_x   = lay->position_x;
	p->position_y   = lay->position_y;
	p->layer_order  = lay->layer_order;
	g_strlcpy(p->name, lay->layer_name ? lay->layer_name : "", sizeof(p->name));
}

/* Build a per-layer snapshot inside a compound entry: pixels + pmask +
 * lmask + all metadata + props.  Returns 0 on success, 1 on failure.
 * What it has built belongs to the historic that @e is in, also after a
 * failure: the caller frees that one, and with it all of its entries. */
static int build_layer_entry(flis_layer_t *lay, historic_layer_entry_t *e) {
	memset(e, 0, sizeof(*e));
	if (!lay || !lay->fit) return 1;
	fits *fit = lay->fit;

	e->flis_layer_id = lay->item_id;
	e->rx     = fit->rx;
	e->ry     = fit->ry;
	e->nchans = fit->naxes[2];
	e->type   = fit->type;
	e->wcsdata = fit->keywords.wcsdata;
	int s = -1;
	e->wcslib = wcs_deepcopy(fit->keywords.wcslib, &s);
	record_keywords(&e->keywords, fit);
	e->lmask_item_id = lay->lmask_item_id;
	e->pmask_item_id = lay->pmask_item_id;
	/* ICC profile is image-level (com.uniq); the per-layer entry no longer
	 * needs to snapshot it.  Captured by the lightweight icc-only undo
	 * flavour for ICC-altering operations. */
	e->icc_profile  = NULL;
	e->position_x   = lay->position_x;
	e->position_y   = lay->position_y;

	/* Props snapshot */
	e->layer_props = g_new0(flis_layer_props_t, 1);
	snapshot_layer_props(lay, e->layer_props);

	/* Pixel swap */
	if (undo_build_swapfile_named(fit, &e->filename))
		return 1;
	/* Processing mask swap (NULL filename if fit had no mask) */
	if (undo_build_mask_swapfile_named(fit, &e->mask_filename))
		return 1;
	if (fit->mask) e->mask_bitpix = fit->mask->bitpix;

	/* Layer mask swap */
	if (undo_build_lmask_swapfile(lay->lmask,
	                              &e->lmask_filename,
	                              &e->lmask_w, &e->lmask_h, &e->lmask_bitpix))
		return 1;
	return 0;
}

static void apply_layer_props(flis_layer_t *layer, const flis_layer_props_t *p, guint changes);

/* Put @lm (NULL for none), the mask @item_id, on @lay.  The lock guards a layer
 * against editing, not against being given back the state it had: refusing here
 * would leave the restored pixels with the mask of the undone ones. */
static int restore_lmask(flis_layer_t *lay, layermask_t *lm, gint item_id) {
	const gboolean locked = lay->locked;
	lay->locked = FALSE;
	const int retval = flis_layer_set_lmask(lay, lm);
	lay->locked = locked;
	if (retval)
		layermask_free(lm);
	else
		lay->lmask_item_id = lm ? item_id : 0;
	return retval;
}

/* What an entry gives back to a layer */
struct layer_parts {
	void *pixels;
	mask_t *mask;
	layermask_t *lmask;
};

static void free_layer_parts(struct layer_parts *p) {
	free(p->pixels);
	if (p->mask)
		free_mask(p->mask);
	layermask_free(p->lmask);
}

static gboolean read_layer_entry(const historic_layer_entry_t *e, struct layer_parts *p) {
	if (e->props_only && e->layer_props)
		return TRUE;
	const size_t n = (size_t)e->rx * e->ry;
	p->pixels = read_swap_file(e->filename, n * e->nchans * (e->type == DATA_USHORT ? sizeof(WORD) : sizeof(float)));
	if (!p->pixels)
		return FALSE;
	if (e->mask_filename) {
		const size_t elem = mask_elem_size(e->mask_bitpix);
		p->mask = elem ? new_mask(read_swap_file(e->mask_filename, n * elem), e->mask_bitpix) : NULL;
		if (!p->mask)
			return FALSE;
	}
	return read_lmask(e->lmask_filename, e->lmask_w, e->lmask_h, e->lmask_bitpix, &p->lmask);
}

/* Restore a layer from a compound-entry snapshot, with what was read for it, which
 * is consumed.  Nothing here can fail. */
static void restore_layer_entry(flis_layer_t *lay, const historic_layer_entry_t *e, struct layer_parts *p, guint changes) {
	fits *fit = lay->fit;

	/* Props-only entry: skip pixel/mask restore */
	if (e->props_only && e->layer_props) {
		apply_layer_props(lay, e->layer_props, changes);
		return;
	}

	/* ICC profile no longer lives on the fits struct.  For the current
	 * image, profile restoration happens via the lightweight icc-only
	 * undo flavour.  Non-current fits never had a profile to restore. */

	/* One stats entry per channel: free them with the old number of channels */
	full_stats_invalidation_from_fit(fit);
	const gboolean same_type = fit->type == e->type;
	const int bitpix = fit->bitpix, orig_bitpix = fit->orig_bitpix;
	if (e->type == DATA_USHORT)
		free(fit->data);
	else
		free(fit->fdata);
	fit->rx = fit->naxes[0] = e->rx;
	fit->ry = fit->naxes[1] = e->ry;
	fit->naxes[2] = e->nchans;
	fit->naxis = e->nchans == 1 ? 2 : 3;
	fit_replace_buffer(fit, g_steal_pointer(&p->pixels), e->type);
	if (same_type) {	/* also an image with 8 bits has WORDs */
		fit->bitpix = bitpix;
		fit->orig_bitpix = orig_bitpix;
	}

	/* WCS */
	memcpy(&fit->keywords.wcsdata, &e->wcsdata, sizeof(wcs_info));
	free_wcs(fit);
	if (e->wcslib) {
		int s = -1;
		fit->keywords.wcslib = wcs_deepcopy(e->wcslib, &s);
	} else {
		reset_wcsdata(fit);
	}
	restore_keywords(fit, &e->keywords);

	put_mask(fit, g_steal_pointer(&p->mask));
	lay->pmask_item_id = e->pmask_item_id;
	restore_lmask(lay, g_steal_pointer(&p->lmask), e->lmask_item_id);
	flis_layer_drop_unfitting_lmask(lay);

	/* Props */
	if (e->layer_props) {
		apply_layer_props(lay, e->layer_props, changes && e->with_place ? changes | UNDO_POSITION : changes);
		lay->lmask_active = e->layer_props->lmask_active;
	}

	full_stats_invalidation_from_fit(fit);
}

static void undo_free_item(historic *h) {
	/* Main pixels: drop the entry's snapshot reference; the store's swap
	 * file vanishes with the last owner (and any tag registry entry with
	 * it).  Masks keep the legacy fd/filename mechanisms. */
	nde_snap_unref(h->snap);
	if (h->mask_fd >= 0)
		g_close(h->mask_fd, NULL);
	if (h->mask_filename) {
		g_unlink(h->mask_filename);
		g_free(h->mask_filename);
	}
	if (h->wcslib) {
		wcsfree(h->wcslib);
		free(h->wcslib);
	}
	if (h->icc_profile)
		cmsCloseProfile(h->icc_profile);
	g_free(h->step_cards);
	/* FLIS-aware fields */
	g_free(h->layer_props);
	drop_lmask_file(h->lmask_filename);
	drop_lmask_file(h->source_lmask.filename);
	for (guint i = 0; h->copy_masks && i < h->copy_masks->len; i++)
		drop_lmask_file(g_array_index(h->copy_masks, historic_copy_mask_t, i).mask.filename);
	if (h->copy_masks)
		g_array_unref(h->copy_masks);
	if (h->multi_entries) {
		for (guint i = 0; i < h->n_multi_entries; i++)
			free_layer_entry(&h->multi_entries[i]);
		g_free(h->multi_entries);
	}
	g_free(h);
}

/* Record the document's profile state in @h.  @profile is copied; NULL records
 * that the document had none, which is not the same as recording nothing. */
static void historic_record_icc(historic *h, cmsHPROFILE profile, gboolean managed) {
	if (h->icc_profile)
		cmsCloseProfile(h->icc_profile);
	h->icc_profile     = copyICCProfile(profile);
	h->icc_was_managed = managed && h->icc_profile;
	h->icc_recorded    = TRUE;
}

/* Put back the profile state @hist recorded, if it recorded any. */
static void restore_recorded_icc(const historic *hist) {
	if (!hist->icc_recorded)
		return;
	if (hist->icc_profile) {
		current_image_set_icc_profile(copyICCProfile(hist->icc_profile));
		current_image_color_manage(hist->icc_was_managed);
	} else {
		current_image_clear_icc_profile();
	}
}

/* The pixels of an entry.  @item_id has its starting state in the history as well,
 * so before its first operation the two share one file, placed for the one that
 * lives longer.  Undo restores pixels into an existing fits and never moves a
 * layer, so the snapshot carries no canvas position (nde_state.h). */
static nde_snap *undo_snap(fits *fit, gint item_id, nde_snap_role role) {
	nde_state pixels = { .pix = fit };
	/* the start of the step of a script has them, too */
	if (role == NDE_SNAP_UNDO && nde_item_has_pixel_history(item_id) && !nde_script_is_origin())
		return nde_snap_create_as(&pixels, role);
	return nde_snap_create_shared(&pixels, role);
}

/* Snapshot @fit's pixels (+ mask, WCS, ICC when @fit is gfit, layer
 * attribution) into a new historic entry, touching neither stack.  label is
 * the operation name (may be empty, not NULL).  @layer_id:
 * FLIS_UNDO_LAYER_AUTO to resolve the layer attribution from @fit's pointer,
 * an explicit item_id captured by the caller, or FLIS_UNDO_LAYER_NONE.
 * NULL on failure. */
static historic *build_state_entry(fits *fit, const char *label, gint layer_id, nde_snap_role role) {
	/* Record the layer identity: the active layer may change between save
	 * and restore, and without it a later undo would write these pixels
	 * into whatever layer is active by then.  AUTO resolves from @fit's
	 * pointer (only meaningful when @fit is a live layer fit); an explicit
	 * id comes from a caller that captured it at job start, because its
	 * @fit is a private snapshot no pointer walk can attribute. */
	flis_layer_t *lay = NULL;
	if (is_current_image_flis()) {
		if (layer_id == FLIS_UNDO_LAYER_AUTO) {
			lay = flis_layer_get_by_fit(fit);
			if (!lay)	/* a copy that a dialog made of the image */
				lay = flis_active_layer();
		} else if (layer_id != FLIS_UNDO_LAYER_NONE)
			lay = flis_layer_get_by_id(layer_id);
	}
	nde_snap *snap = undo_snap(fit, lay ? lay->item_id : nde_checkpoint_active_item_id(), role);
	if (!snap)
		return NULL;

	int mask_fd = undo_build_mask_swapfile(fit);
	if (mask_fd == -2) {  /* -1 means "no mask", -2 means error */
		nde_snap_unref(snap);
		return NULL;
	}

	historic *h = g_new0(historic, 1);
	h->cards_before = nde_image_cards_count();
	h->snap = snap;
	h->mask_fd = mask_fd;  /* -1 if no mask, >= 0 if mask exists */
	h->mask_bitpix = (fit->mask && fit->mask->data) ? fit->mask->bitpix : 0;
	h->rx = fit->rx;
	h->ry = fit->ry;
	h->nchans = fit->naxes[2];
	h->type = fit->type;
	h->wcsdata = fit->keywords.wcsdata;
	int status = -1;
	h->wcslib = wcs_deepcopy(fit->keywords.wcslib, &status);
	if (status)
		siril_log_debug("could not copy wcslib struct\n");
	record_keywords(&h->keywords, fit);
	/* The colour profile belongs to the document, so it can only be recorded
	 * here when @fit is the live image.  A caller that pushes a private copy
	 * supplies it through undo_set_top_icc() or
	 * undo_prepared_set_icc(); without that the entry says
	 * nothing about the profile and restoring it leaves the profile alone. */
	if (fit == gfit)
		historic_record_icc(h, current_icc_profile(), current_image_color_managed());
	snprintf(h->history, FLEN_VALUE, "%s", label ? label : "");

	/* g_new0 leaves the layer-id fields at 0, which is not the sentinel —
	 * set them all so the undo_restore dispatcher never misroutes a plain
	 * entry through a FLIS branch. */
	h->flis_layer_id       = FLIS_UNDO_LAYER_NONE;
	h->lmask_layer_id      = FLIS_UNDO_LAYER_NONE;
	h->lmask_dest_layer_id = FLIS_UNDO_LAYER_NONE;
	h->reorder_layer_a_id  = FLIS_UNDO_LAYER_NONE;
	h->reorder_layer_b_id  = FLIS_UNDO_LAYER_NONE;
	h->nde_next_id         = h->places_before = nde_history_next_id();
	if (is_current_image_flis()) {
		if (lay) {
			h->flis_layer_id   = lay->item_id;
			h->flis_position_x = lay->position_x;
			h->flis_position_y = lay->position_y;
			h->flis_has_tint   = lay->has_tint;
			h->flis_tint[0]    = lay->layer_tint.r;
			h->flis_tint[1]    = lay->layer_tint.g;
			h->flis_tint[2]    = lay->layer_tint.b;
			h->pmask_item_id   = lay->pmask_item_id;
		} else if (layer_id != FLIS_UNDO_LAYER_AUTO
		           && layer_id != FLIS_UNDO_LAYER_NONE) {
			/* The captured layer vanished mid-job (it cannot have been the
			 * active one — deleting that retargets gfit and the swap-point
			 * guard discards the op).  Keep the id: restore will refuse
			 * with "layer no longer exists" rather than silently writing
			 * the pixels into an unrelated layer. */
			h->flis_layer_id = layer_id;
		}
	}
	return h;
}

/* build_state_entry, pushed onto *stack. */
static int undo_push_to(GList **stack, fits *fit, const char *label,
                        gint layer_id) {
	historic *h = build_state_entry(fit, label, layer_id, NDE_SNAP_UNDO);
	if (!h)
		return 1;
	*stack = g_list_prepend(*stack, h);
	return 0;
}

/* ======================================================================
 * Prepare / commit
 * ======================================================================
 *
 * An undo entry is BUILT before the operation runs and PUSHED only once the
 * operation has succeeded, so a failed or aborted operation never leaves a
 * no-op entry and never throws away the redo branch.  undo_save_* are
 * prepare + commit in one call for callers that do not need the split. */

GList *undo_get_stack(int dir) {
	if (!com.uniq)
		return NULL;
	return dir == UNDO ? com.uniq->undo_stack : com.uniq->redo_stack;
}

static void free_stack(GList **stack) {
	GList *old = *stack;
	*stack = NULL;
	g_list_free_full(old, (GDestroyNotify) undo_free_item);
}

/* What could be done again before the step of a script that is not finished yet:
 * if its result cannot be stored, this comes back. */
static GList *redo_set_aside;

static void leave_redo(void) {
	if (!nde_script_step_is_mine()) {
		free_stack(&com.uniq->redo_stack);
	} else if (com.uniq->redo_stack) {
		free_stack(&redo_set_aside);
		redo_set_aside = g_steal_pointer(&com.uniq->redo_stack);
	}
}

void undo_script_step_ends(gint64 step, gboolean taken_back) {
	if (taken_back && com.uniq) {
		for (GList *l = com.uniq->undo_stack, *next; l; l = next) {
			next = l->next;
			if (((historic *)l->data)->nde_script_step != step)
				continue;
			undo_free_item(l->data);
			com.uniq->undo_stack = g_list_delete_link(com.uniq->undo_stack, l);
		}
		if (!com.uniq->redo_stack)
			com.uniq->redo_stack = g_steal_pointer(&redo_set_aside);
		gui_iface.update_menu_state();
	}
	free_stack(&redo_set_aside);
}

void undo_drop_redo(void) {
	if (!com.uniq)
		return;
	leave_redo();
	gui_iface.update_menu_state();
}

void undo_commit(historic *h) {
	if (!h)
		return;
	if (!com.uniq) {	/* the image it was made for is gone */
		undo_discard(h);
		return;
	}
	/* a new operation invalidates the redo branch */
	leave_redo();
	com.uniq->undo_stack = g_list_prepend(com.uniq->undo_stack, h);
	gui_iface.update_menu_state();
}

void undo_discard(historic *h) {
	if (h)
		undo_free_item(h);
}

void undo_commit_recorded(historic *h) {
	if (!h)
		return;
	const gint64 first = h->nde_next_id, last = nde_history_next_id() - 1;
	undo_commit(h);
	if (last >= first)
		undo_tag_top_nde_record_range(first, last);
}

void undo_conclude_layers(historic *h, int ret) {
	if (ret > 0)
		undo_discard(h);
	else if (h)
		undo_commit_recorded(h);
	else
		undo_forget_all();
}

void undo_rebind_plain(const flis_layer_t *base) {
	for (int dir = UNDO; dir <= REDO; dir += REDO - UNDO) {
		for (GList *l = undo_get_stack(dir); l; l = l->next) {
			historic *h = l->data;
			if (h->icc_only)
				continue;
			h->flis_layer_id = base->item_id;
			if (h->mask_bitpix)
				h->pmask_item_id = base->pmask_item_id;
		}
	}
}

void undo_changed_without(const char *what) {
	undo_drop_redo();
	/* a script has no undo anyway, and a Python script saves what it wants */
	if (what && processing_script_kind() == NOT_A_SCRIPT && !processing_origin())
		siril_log_message(_("%s: this cannot be undone\n"), what);
}

void undo_prepared_set_label(historic *h, const char *label) {
	if (h)
		snprintf(h->history, FLEN_VALUE, "%s", label ? label : "");
}

void undo_prepared_set_changes(historic *h, guint changes) {
	if (h)
		h->changes = changes;
}

guint undo_props_changed(const flis_layer_props_t *before, const flis_layer_t *now) {
	flis_layer_props_t p;
	snapshot_layer_props(now, &p);
	return (p.blend_mode != before->blend_mode ? UNDO_BLEND : 0)
		| (p.opacity != before->opacity ? UNDO_OPACITY : 0)
		| (p.visible != before->visible ? UNDO_VISIBLE : 0)
		| (p.locked != before->locked ? UNDO_LOCKED : 0)
		| (p.has_tint != before->has_tint || p.tint.r != before->tint.r
		   || p.tint.g != before->tint.g || p.tint.b != before->tint.b ? UNDO_TINT : 0)
		| (p.lmask_active != before->lmask_active ? UNDO_LMASK_ACTIVE : 0)
		| (p.position_x != before->position_x || p.position_y != before->position_y ? UNDO_POSITION : 0)
		| (p.layer_order != before->layer_order ? UNDO_ORDER : 0)
		| (strcmp(p.name, before->name) ? UNDO_NAME : 0);
}

void undo_prepared_set_icc(historic *h, cmsHPROFILE profile, gboolean managed) {
	if (h)
		historic_record_icc(h, profile, managed);
}

void undo_prepared_set_conversion(historic *h, cmsHPROFILE profile, cmsUInt32Number intent, cmsUInt32Number flags) {
	if (!h)
		return;
	historic_record_icc(h, profile, TRUE);
	h->converts = TRUE;
	h->icc_intent = intent;
	h->icc_flags = flags;
}

int undo_prepare_state(fits *fit, gint flis_layer_id, const char *label,
                       historic **out) {
	*out = NULL;
	if (!single_image_is_loaded() || !nde_history_is_kept())
		return 0;
	*out = build_state_entry(fit, label, flis_layer_id, NDE_SNAP_UNDO);
	return *out ? 0 : 1;
}

gboolean undo_storage_refused(const char *what) {
	const char *op = (what && *what) ? what : _("This operation");
	if (!gfit || (!gfit->data && !gfit->fdata)) {
		/* nothing could be stored, but for another reason */
		siril_log_error(_("%s: not carried out, because no image is loaded\n"), op);
		if (!com.headless && processing_script_kind() == NOT_A_SCRIPT && !processing_origin()) {
			gchar *text = g_strdup_printf(_("%s was not carried out, because no image is loaded."), op);
			gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Operation not carried out"), text);
			g_free(text);
		}
		return TRUE;
	}
	const gchar *folder = com.pref.swap_dir ? com.pref.swap_dir : g_get_tmp_dir();
	siril_log_error(_("%s: not carried out, because what undo and the edit history need could not be stored "
	                  "in the swap folder %s. If its disk is full, free some space or choose another "
	                  "folder in the preferences\n"), op, folder);
	if (!com.headless && processing_script_kind() == NOT_A_SCRIPT && !processing_origin()) {
		gchar *text = g_strdup_printf(_("%s was not carried out, because what undo and the edit history need "
		                                "could not be stored in the swap folder %s.\n\nIf its disk is full, free "
		                                "some space or choose another folder in the preferences."), op, folder);
		gui_iface.message_dialog(SIRIL_MSG_ERROR, _("Operation not carried out"), text);
		g_free(text);
	}
	return TRUE;
}

/* Restore the entry's main pixels into @fit via the snapshot store
 * (realloc + pdata rewiring + stats invalidation), then re-apply the
 * metadata the entry carries itself (WCS, focal length) — historic_struct
 * remains the authority for those, exactly as before C2. */
static int undo_get_data(fits *fit, historic *hist) {
	const int failed = hist->snap ? nde_snap_read_into(hist->snap, fit) : 1;
	if (failed)
		return failed;
	memcpy(&fit->keywords.wcsdata, &hist->wcsdata, sizeof(wcs_info));
	/* Always free the existing wcslib first: assigning the deepcopy result
	 * directly to fit->keywords.wcslib would leak a previously-set struct. */
	free_wcs(fit);
	if (hist->wcslib) {
		int status = -1;
		fit->keywords.wcslib = wcs_deepcopy(hist->wcslib, &status);
		if (status)
			siril_log_debug("could not copy wcslib struct\n");
	} else {
		reset_wcsdata(fit);
	}
	restore_keywords(fit, &hist->keywords);
	return 0;
}

/* The processing mask in @hist, NULL: there was none.  FALSE on failure */
static gboolean read_mask(const historic *hist, mask_t **out) {
	*out = NULL;
	if (hist->mask_fd < 0)
		return TRUE;
	const size_t size = (size_t)hist->rx * hist->ry * mask_elem_size(hist->mask_bitpix);
	void *data = size ? malloc(size) : NULL;
	if (!data) {
		if (size)
			PRINT_ALLOC_ERR;
		return FALSE;
	}
	if (!swap_read_all(hist->mask_fd, data, size)) {
		siril_log_error(_("Undo: could not read the mask swap file: [%s]\n"), strerror(errno));
		free(data);
		return FALSE;
	}
	*out = new_mask(data, hist->mask_bitpix);
	return *out != NULL;
}

/* Restore a "regular" pixel + mask state — the original fd-backed flavour
 * that backs undo_save_state.  Split out of undo_restore so the dispatcher
 * (added below) can call it for plain-FITS entries. */
static int undo_restore_plain(fits *fit, historic *hist) {
	const gboolean was_8bit = fits_is_8bit(fit);
	const data_type was_type = fit->type;
	mask_t *mask;
	if (!read_mask(hist, &mask))
		return 1;
	const int failed = undo_get_data(fit, hist);
	if (failed) {
		if (mask)
			free_mask(mask);
		return failed;
	}
	put_mask(fit, mask);
	restore_recorded_icc(hist);
	if (fit->type != was_type && fit == gfit)
		gui_iface.on_precision_changed();

	/* a state from before the image became a layer */
	if (is_current_image_flis())
		fits_widen_8bit(fit);
	fits_limits_follow(fit, was_8bit);
	return 0;
}

/* Apply a flis_layer_props_t snapshot directly to a layer, bypassing the
 * mutating setters that would call flis_layer_touch_modified() and push a
 * new undo state.  Shared between the props-only and full-layer restore
 * branches. */
static void apply_layer_props(flis_layer_t *layer, const flis_layer_props_t *p, guint changes) {
	if (!changes)
		changes = ~0u;
	if (changes & UNDO_BLEND)
		layer->blend_mode   = p->blend_mode;
	if (changes & UNDO_OPACITY)
		layer->opacity      = p->opacity;
	if (changes & UNDO_VISIBLE)
		layer->visible      = p->visible;
	if (changes & UNDO_LOCKED)
		layer->locked       = p->locked;
	if (changes & UNDO_TINT) {
		layer->has_tint     = p->has_tint;
		layer->layer_tint   = p->tint;
	}
	if (changes & UNDO_LMASK_ACTIVE)
		layer->lmask_active = p->lmask_active;
	if (changes & UNDO_POSITION) {
		layer->position_x   = p->position_x;
		layer->position_y   = p->position_y;
	}
	/* layer_order participates so reorder operations (move up/down past a
	 * group) revert too; callers re-sort the stack after applying. */
	if (changes & UNDO_ORDER)
		layer->layer_order  = p->layer_order;
	if (changes & UNDO_NAME) {
		g_free(layer->layer_name);
		layer->layer_name = g_strdup(p->name);
	}
}

static gboolean read_lmask_of(const historic *hist, layermask_t **out) {
	return read_lmask(hist->lmask_filename, hist->lmask_w, hist->lmask_h, hist->lmask_bitpix, out);
}

/* Put the layer mask @lm, which was read from @hist, on @layer.  Consumes it. */
static int put_lmask_of(flis_layer_t *layer, const historic *hist, layermask_t *lm) {
	if (restore_lmask(layer, lm, hist->lmask_item_id))
		return 1;
	layer->lmask_active = hist->lmask_active;
	return 0;
}

/* The processing mask in @hist, of the layer that it names or else of @fit.  With
 * @lmask_layer also its layer mask @lm, which is consumed. */
static int undo_restore_masks(fits *fit, historic *hist, flis_layer_t *lmask_layer, layermask_t *lm) {
	flis_layer_t *lay = NULL;
	if (hist->flis_layer_id != FLIS_UNDO_LAYER_NONE && is_current_image_flis()) {
		lay = flis_layer_get_by_id(hist->flis_layer_id);
		if (!lay || !lay->fit) {
			siril_log_warning(_("Undo: target layer (id %d) no longer exists\n"),
			                  hist->flis_layer_id);
			layermask_free(lm);
			return 1;
		}
		fit = lay->fit;
	}
	mask_t *mask;
	/* a mask has no size of its own */
	if (fit->rx != hist->rx || fit->ry != hist->ry || !read_mask(hist, &mask)) {
		layermask_free(lm);
		return 1;
	}
	if (lmask_layer && put_lmask_of(lmask_layer, hist, lm)) {
		if (mask)
			free_mask(mask);
		return 1;
	}
	put_mask(fit, mask);
	if (lay)
		lay->pmask_item_id = hist->pmask_item_id;
	fit->mask_active = hist->keywords.mask_active;
	return 0;
}

/* The layers that were made after the conversion of the profile that @h belongs to,
 * and so are not in it */
static GSList *layers_after_conversion(const historic *h) {
	GSList *later = NULL;
	for (GSList *l = h->converts ? com.uniq->layers : NULL; l; l = l->next) {
		const flis_layer_t *lay = l->data;
		gboolean has = !lay->fit;
		for (guint i = 0; i < h->n_multi_entries && !has; i++)
			has = h->multi_entries[i].flis_layer_id == lay->item_id;
		if (!has)
			later = g_slist_prepend(later, l->data);
	}
	return later;
}

/* Do steps of the history, other than its duplication, depend on the pixels of @item_id? */
static gboolean has_dependent_steps(gint item_id) {
	gboolean found = nde_item_has_pixel_history(item_id);
	GPtrArray *live = nde_history_snapshot(NULL);
	for (guint i = 0; live && i < live->len && !found; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		found = !nde_duplicate_source(rec) && nde_record_input_by_item(rec, item_id);
	}
	if (live)
		g_ptr_array_unref(live);
	return found;
}

/* Those layers are converted, too, or the document does not look as it did */
static gboolean can_convert_later_layers(const historic *h) {
	GSList *later = layers_after_conversion(h);
	gboolean possible = TRUE;
	for (GSList *l = later; l && possible; l = l->next) {
		const flis_layer_t *lay = l->data;
		const char *name = lay->layer_name ? lay->layer_name : "?";
		if (lay->locked)
			siril_log_error(_("%s: layer '%s' was made after it and has to be converted with the others, but it is locked\n"),
			                h->history, name);
		else if (has_dependent_steps(lay->item_id))
			siril_log_error(_("%s: layer '%s' was made after it and has been changed or used by steps that cannot be undone, "
			                  "so the conversion cannot be undone either\n"), h->history, name);
		else
			continue;
		possible = FALSE;
	}
	g_slist_free(later);
	return possible;
}

static void free_converted(gpointer p) {
	flis_layer_t *copy = p;
	if (copy->fit) {
		clearfits(copy->fit);
		free(copy->fit);
	}
	g_free(copy);
}

/* What these layers are in the profile of @h.  FALSE: there is no memory for it */
static gboolean convert_later_layers(const historic *h, GSList **converted) {
	GSList *later = layers_after_conversion(h);
	gboolean ok = TRUE;
	for (GSList *l = later; l && ok; l = l->next) {
		const flis_layer_t *lay = l->data;
		flis_layer_t *copy = g_new0(flis_layer_t, 1);
		*converted = g_slist_prepend(*converted, copy);
		copy->item_id = lay->item_id;
		copy->has_tint = lay->has_tint;
		copy->layer_tint = lay->layer_tint;
		copy->fit = calloc(1, sizeof(fits));
		ok = copy->fit && !copyfits(lay->fit, copy->fit, CP_ALLOC | CP_COPYA | CP_FORMAT, -1);
	}
	g_slist_free(later);
	return ok && (!*converted || flis_convert_layers_icc(*converted, current_icc_profile(), h->icc_profile,
	                                                     h->icc_intent, h->icc_flags));
}

static void put_converted(const flis_layer_t *copy) {
	flis_layer_t *lay = flis_layer_get_by_id(copy->item_id);
	const size_t n = (size_t)lay->fit->rx * lay->fit->ry * lay->fit->naxes[2];
	if (lay->fit->type == DATA_FLOAT)
		memcpy(lay->fit->fdata, copy->fit->fdata, n * sizeof(float));
	else
		memcpy(lay->fit->data, copy->fit->data, n * sizeof(WORD));
	lay->layer_tint = copy->layer_tint;
	full_stats_invalidation_from_fit(lay->fit);
}

/* After the undo or redo of a conversion, which makes the history @after (taken):
 * the starting states of the layers without a step are converted, too */
static gboolean convert_starts(GPtrArray *after) {
	nde_stored stored = { 0 };
	gboolean ok = TRUE;
	nde_history_overlay(after);
	for (GSList *l = com.uniq->layers; l && ok; l = l->next) {
		const flis_layer_t *lay = l->data;
		ok = !lay->fit || nde_store_baseline_anew(&stored, lay->fit, lay->item_id);
	}
	nde_history_overlay(NULL);
	if (after)
		g_ptr_array_unref(after);
	if (ok)
		nde_stored_done(&stored);
	else
		nde_stored_withdraw(&stored);
	return ok;
}

static gboolean has_size_of(const fits *fit, size_t w, size_t h) {
	return fit && fit->rx == w && fit->ry == h;
}

/* Is there still what @h belongs to, in the size that it needs?  If not, it can never
 * be put back. */
static gboolean fits_document(const historic *h) {
	const gint ids[] = { h->flis_layer_id, h->lmask_layer_id, h->lmask_dest_layer_id,
	                     h->reorder_layer_a_id, h->reorder_layer_b_id };
	const gboolean is_flis = is_current_image_flis();
	if (h->n_multi_entries) {	/* those of missing layers are left out */
		gboolean any = FALSE;
		for (guint i = 0; is_flis && i < h->n_multi_entries && !any; i++)
			any = flis_layer_get_by_id(h->multi_entries[i].flis_layer_id) != NULL;
		return any;
	}
	if (!is_flis)
		return h->icc_only || (h->pmask_only ? has_size_of(gfit, h->rx, h->ry) : h->snap && !h->full_layer);
	for (guint i = 0; i < G_N_ELEMENTS(ids); i++) {
		const flis_layer_t *lay = ids[i] != FLIS_UNDO_LAYER_NONE ? flis_layer_get_by_id(ids[i]) : NULL;
		if (ids[i] != FLIS_UNDO_LAYER_NONE && (!lay || !lay->fit))
			return FALSE;
	}
	const flis_layer_t *lay = h->flis_layer_id != FLIS_UNDO_LAYER_NONE ? flis_layer_get_by_id(h->flis_layer_id) : NULL;
	const flis_layer_t *source = h->lmask_layer_id != FLIS_UNDO_LAYER_NONE ? flis_layer_get_by_id(h->lmask_layer_id) : NULL;
	const flis_layer_t *dest = h->lmask_dest_layer_id != FLIS_UNDO_LAYER_NONE ? flis_layer_get_by_id(h->lmask_dest_layer_id) : NULL;
	/* a mask has no size of its own; the pixels of the others come with theirs */
	if ((h->pmask_only || (source && lay)) && !has_size_of(lay ? lay->fit : gfit, h->rx, h->ry))
		return FALSE;
	if (dest)
		return (!h->source_lmask.filename || has_size_of(source->fit, h->source_lmask.w, h->source_lmask.h))
			&& (!h->lmask_filename || has_size_of(dest->fit, h->lmask_w, h->lmask_h));
	return !source || !h->lmask_filename || has_size_of(source->fit, h->lmask_w, h->lmask_h);
}

/* Dispatch a historic entry to the right restore path based on its
 * flavour flags.  All FLIS entries route through here; plain-FITS entries
 * fall through to undo_restore_plain. */
static int undo_restore(fits *fit, historic *hist) {
	/* Compound multi-layer: restore each layer in turn. */
	if (hist->n_multi_entries > 0 && hist->multi_entries) {
		if (!is_current_image_flis()) return 1;
		const guint n = hist->n_multi_entries;
		struct layer_parts *parts = g_new0(struct layer_parts, n);
		gboolean ok = TRUE;
		for (guint k = 0; k < n && ok; k++) {
			const historic_layer_entry_t *e = &hist->multi_entries[k];
			const flis_layer_t *lay = flis_layer_get_by_id(e->flis_layer_id);
			if (!lay)
				siril_log_warning(_("Undo: target layer (id %d) no longer exists — skipping\n"),
				                  e->flis_layer_id);
			else
				ok = lay->fit && read_layer_entry(e, &parts[k]);
			if (!ok)
				siril_log_error(_("Undo: failed to restore layer (id %d)\n"),
				                e->flis_layer_id);
		}
		GSList *converted = NULL;
		ok = ok && convert_later_layers(hist, &converted);
		for (GSList *l = converted; l && ok; l = l->next)
			put_converted(l->data);
		g_slist_free_full(converted, free_converted);
		for (guint k = 0; k < n; k++) {
			const historic_layer_entry_t *e = &hist->multi_entries[k];
			flis_layer_t *lay = flis_layer_get_by_id(e->flis_layer_id);
			if (ok && lay)
				restore_layer_entry(lay, e, &parts[k], hist->changes);
			free_layer_parts(&parts[k]);
		}
		g_free(parts);
		if (!ok)
			return 1;
		/* Restored props include layer_order — re-establish the sorted
		 * stack invariant. */
		flis_sort_layer_stack();
		/* Canvas ops change com.uniq->canvas_w/h alongside layer state;
		 * put the captured dimensions back so restored positions land on
		 * the canvas they were saved against. */
		if (hist->flis_canvas_w && hist->flis_canvas_h && com.uniq
		    && (!hist->changes || (hist->changes & UNDO_CANVAS))) {
			com.uniq->canvas_w = hist->flis_canvas_w;
			com.uniq->canvas_h = hist->flis_canvas_h;
		}
		if (hist->icc_recorded) {
			restore_recorded_icc(hist);
			refresh_icc_transforms();
		}
		return 0;
	}

	/* Processing-mask-only: restore fit->mask, leave pixels alone.  When
	 * the entry names a layer, restore into THAT layer's fit — the active
	 * layer may have changed since the routed op saved it. */
	if (hist->pmask_only) {
		return undo_restore_masks(fit, hist, NULL, NULL);
	}

	/* ICC-profile-only: install the snapshot via the accessor so the
	 * gfit / FLIS-base mirrors stay consistent.  Then refresh the
	 * proofing transform so the display picks up the restored profile. */
	if (hist->icc_only) {
		current_image_set_icc_profile(hist->icc_profile
			? copyICCProfile(hist->icc_profile) : NULL);
		current_image_color_manage(hist->icc_was_managed);
		refresh_icc_transforms();
		return 0;
	}

	/* Full single-layer geometry state: pixels + pmask + lmask + props. */
	if (hist->full_layer) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *lay = flis_layer_get_by_id(hist->flis_layer_id);
		if (!lay) {
			siril_log_warning(_("Undo: target layer (id %d) no longer exists\n"),
			                  hist->flis_layer_id);
			return 1;
		}
		/* Pixels via the snapshot store + pmask via plain restore — into the
		 * entry's own layer fit, which is gfit only when that layer is
		 * still the active one. */
		layermask_t *lm;
		if (!read_lmask_of(hist, &lm))
			return 1;
		int rv = undo_restore_plain(lay->fit, hist);
		if (rv) {
			layermask_free(lm);
			return rv;
		}
		lay->pmask_item_id = hist->pmask_item_id;
		/* Layer mask */
		put_lmask_of(lay, hist, lm);
		flis_layer_drop_unfitting_lmask(lay);
		/* Props */
		if (hist->layer_props) {
			apply_layer_props(lay, hist->layer_props, hist->changes);
			flis_sort_layer_stack();
		}
		return 0;
	}

	/* Property-only: no pixel swap, just apply props to the layer. */
	if (!hist->snap && hist->layer_props
	    && hist->flis_layer_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *layer = flis_layer_get_by_id(hist->flis_layer_id);
		if (!layer) {
			siril_log_warning(_("Undo: target layer (id %d) no longer exists\n"),
			                  hist->flis_layer_id);
			return 1;
		}
		apply_layer_props(layer, hist->layer_props, hist->changes);
		flis_sort_layer_stack();
		return 0;
	}

	/* Atomic lmask-move: lmask_layer_id = source, lmask_dest_layer_id = dest. */
	if (!hist->snap && !hist->layer_props
	    && hist->lmask_layer_id != FLIS_UNDO_LAYER_NONE
	    && hist->lmask_dest_layer_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *src  = flis_layer_get_by_id(hist->lmask_layer_id);
		flis_layer_t *dest = flis_layer_get_by_id(hist->lmask_dest_layer_id);
		if (!src || !dest) {
			siril_log_warning(_("Undo: layer for mask move no longer exists\n"));
			return 1;
		}
		/* Both are stored: a script can have changed them since */
		const historic_lmask_t *s = &hist->source_lmask;
		layermask_t *of_src, *of_dest;
		if (!read_lmask(s->filename, s->w, s->h, s->bitpix, &of_src))
			return 1;
		if (!read_lmask_of(hist, &of_dest)) {
			layermask_free(of_src);
			return 1;
		}
		restore_lmask(src, of_src, s->item_id);	/* its size was looked at before */
		src->lmask_active = s->active;
		return put_lmask_of(dest, hist, of_dest);
	}

	/* Layer reorder: swap saved layer_order values back. */
	if (!hist->snap && !hist->layer_props
	    && hist->reorder_layer_a_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *a = flis_layer_get_by_id(hist->reorder_layer_a_id);
		flis_layer_t *b = flis_layer_get_by_id(hist->reorder_layer_b_id);
		if (!a || !b) {
			siril_log_warning(_("Undo: layer for reorder no longer exists\n"));
			return 1;
		}
		a->layer_order = hist->reorder_layer_a_order;
		b->layer_order = hist->reorder_layer_b_order;
		flis_sort_layer_stack();
		return 0;
	}

	/* Lmask add/remove (no move, no reorder, no compound). */
	if (!hist->snap && !hist->layer_props
	    && hist->lmask_layer_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *layer = flis_layer_get_by_id(hist->lmask_layer_id);
		if (!layer) {
			siril_log_warning(_("Undo: target layer (id %d) no longer exists\n"),
			                  hist->lmask_layer_id);
			return 1;
		}
		layermask_t *lm;
		if (!read_lmask_of(hist, &lm))
			return 1;
		return hist->flis_layer_id != FLIS_UNDO_LAYER_NONE ?
			undo_restore_masks(fit, hist, layer, lm) : put_lmask_of(layer, hist, lm);
	}

	/* Default: plain pixel + mask restore.  When the entry was saved from a
	 * FLIS layer, restore into THAT layer's fit — the active layer (and
	 * hence gfit) may have changed since the state was saved. */
	fits *target = fit;
	flis_layer_t *lay = NULL;
	if (hist->flis_layer_id != FLIS_UNDO_LAYER_NONE
	    && is_current_image_flis()) {
		lay = flis_layer_get_by_id(hist->flis_layer_id);
		if (!lay || !lay->fit) {
			siril_log_warning(_("Undo: target layer (id %d) no longer exists\n"),
			                  hist->flis_layer_id);
			return 1;
		}
		target = lay->fit;
	}
	const gboolean resized = target->rx != hist->rx || target->ry != hist->ry;
	const gboolean with_lmask = lay && hist->lmask_too;
	layermask_t *lm = NULL;
	if (with_lmask && !read_lmask_of(hist, &lm))
		return 1;
	int rv = undo_restore_plain(target, hist);
	if (rv)
		layermask_free(lm);
	if (rv == 0 && lay) {
		lay->pmask_item_id = hist->pmask_item_id;
		lay->has_tint = hist->flis_has_tint;
		lay->layer_tint = (flis_tint_t){ hist->flis_tint[0], hist->flis_tint[1], hist->flis_tint[2] };
		if (resized) {
			/* The place of the layer goes with its size, as for a crop */
			lay->position_x = hist->flis_position_x;
			lay->position_y = hist->flis_position_y;
		}
		/* the layer mask too if a later step without entry changed it with the pixels */
		if (with_lmask)
			put_lmask_of(lay, hist, lm);
		if (resized)
			flis_layer_drop_unfitting_lmask(lay);
	}
	return rv;
}

/* ---- which records of the history an undo takes back ---- */

struct reverted {
	const historic *to, *from;	/* the entry, and the state before the undo */
	gboolean flis;
	gboolean resized;
	gint64 last;		/* of these records, the last that wrote the pixels */
};

/* Whether undoing @h puts something of @changes back in the layer @id */
static gboolean puts_back(const historic *h, gint id, guint changes) {
	const flis_layer_props_t *props = h->flis_layer_id == id ? h->layer_props : NULL;
	for (guint i = 0; !props && i < h->n_multi_entries; i++)
		if (h->multi_entries[i].flis_layer_id == id) {
			props = h->multi_entries[i].layer_props;
			if (h->multi_entries[i].with_place && (changes & UNDO_POSITION))
				return TRUE;
		}
	return props && (!h->changes || (h->changes & changes));
}

static gboolean puts_pixels_back(const historic *h, gint id) {
	if (h->snap)
		return h->flis_layer_id == id;
	for (guint i = 0; i < h->n_multi_entries; i++)
		if (h->multi_entries[i].flis_layer_id == id)
			return !h->multi_entries[i].props_only;
	return FALSE;
}

/* Undoing @h gives the layer @id its pixels alone, and the tint that these had
 * (the end of undo_restore()) */
static gboolean puts_tint_back(const historic *h, gint id) {
	return h->snap && !h->full_layer && h->flis_layer_id == id;
}

/* Whether the mask @id is one that undoing @h puts back or takes away */
static gboolean has_mask(const historic *h, gint id) {
	if (h->pmask_item_id == id || h->lmask_item_id == id || h->source_lmask.item_id == id)
		return TRUE;
	for (guint i = 0; i < h->n_multi_entries; i++)
		if (h->multi_entries[i].lmask_item_id == id || h->multi_entries[i].pmask_item_id == id)
			return TRUE;
	return FALSE;
}

/* nde_record_pred of a record that is later than the undone operation and has no
 * entry of its own, @data a struct reverted */
static gboolean is_reverted(const nde_record *rec, gpointer data) {
	struct reverted *r = data;
	const historic *h = r->to;
	const gint id = rec->target_item_id;
	const nde_op_family family = nde_op_class_for(rec->op_id)->family;
	/* undo_restore_plain() does the same with the older state */
	if (nde_record_widens_8bit(rec))
		return FALSE;
	if (!r->flis && id == NDE_ITEM_PLAIN_MASK)
		return h->snap || h->pmask_only;
	if (!g_strcmp0(rec->op_id, "layer.set_tint") && puts_tint_back(h, id))
		return TRUE;
	if (family == NDE_OPC_COMPOSITING)
		return puts_back(h, id, !g_strcmp0(rec->op_id, "layer.set_opacity") ? UNDO_OPACITY :
		                        !g_strcmp0(rec->op_id, "layer.set_blend") ? UNDO_BLEND :
		                        !g_strcmp0(rec->op_id, "layer.set_visible") ? UNDO_VISIBLE : UNDO_TINT);
	if (!g_strcmp0(rec->op_id, "canvas.move_layer")) {
		GHashTable *kv = nde_kv_parse(rec->params);
		gint64 moved = 0;
		nde_kv_get_int(kv, "layer", &moved);
		g_hash_table_unref(kv);
		return puts_back(h, moved, UNDO_POSITION) || (r->resized && h->flis_layer_id == moved);
	}
	if (family == NDE_OPC_STRUCTURAL)
		return g_str_has_prefix(rec->op_id, "canvas.") && h->n_multi_entries
			&& (!h->changes || (h->changes & UNDO_CANVAS));
	if (r->flis ? puts_pixels_back(h, id) : h->snap != NULL) {
		r->last = rec->record_id;
		return TRUE;
	}
	/* the layer mask in it has these steps already */
	if (h->lmask_too && h->lmask_item_id == id && rec->record_id < h->lmask_next_id)
		return FALSE;
	return r->flis && (has_mask(h, id) || has_mask(r->from, id));
}

/* The history's part of an undo to @to.  @from is its redo entry, with the state
 * from before the undo; @resized: this has another size. */
static void history_take_back(const historic *to, historic *from, gboolean resized) {
	struct reverted r = { .to = to, .from = from, .flis = is_current_image_flis(), .resized = resized,
		.last = to->nde_record_id_last ? to->nde_record_id_last : to->nde_record_id };
	from->nde_taken = nde_history_take_back(to->nde_record_id, to->nde_record_id_last,
	                                        to->nde_next_id, is_reverted, &r);
	/* Its snapshot is the state just AFTER the last record: index it as POST
	 * for cached-restart resolution. */
	if (from->snap && r.last)
		nde_snap_set_tag(from->snap, from->flis_layer_id, r.last, TRUE);
}

struct place {
	gint item_id, x, y;
	gboolean followed;      /* a duplicate that went with its source */
};

static GArray *places_of_layers(void) {
	GArray *places = g_array_new(FALSE, FALSE, sizeof(struct place));
	for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l; l = l->next) {
		const flis_layer_t *lay = l->data;
		const struct place p = { lay->item_id, lay->position_x, lay->position_y, FALSE };
		g_array_append_val(places, p);
	}
	return places;
}

/* How far it is from @p now */
static gboolean has_moved(const struct place *p, gint *dx, gint *dy) {
	const flis_layer_t *lay = flis_layer_get_by_id(p->item_id);
	*dx = lay ? lay->position_x - p->x : 0;
	*dy = lay ? lay->position_y - p->y : 0;
	return *dx || *dy;
}

/* The undo or redo of @h moved layers, which were at @before.  The linked duplicates
 * that were made of them after the operation go with them. */
static gboolean copies_follow(const historic *h, GArray *before, nde_trial *followers) {
	gboolean any = FALSE;
	GPtrArray *live = is_current_image_flis() && nde_history_has_links() ? nde_history_snapshot(NULL) : NULL;
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		const nde_pin *source = nde_duplicate_source(rec);
		flis_layer_t *copy = source && rec->record_id >= h->nde_next_id ? flis_layer_get_by_id(rec->target_item_id) : NULL;
		gint dx, dy;
		gboolean moved = FALSE;
		for (guint k = 0; copy && k < before->len; k++) {
			const struct place *p = &g_array_index(before, struct place, k);
			if (p->item_id == source->item_id && has_moved(p, &dx, &dy)) {
				copy->position_x += dx;
				copy->position_y += dy;
				/* also if its own steps are undone now */
				nde_checkpoint_shift_item(copy->item_id, dx, dy);
				nde_trial_moved_copy(followers, copy->item_id, dx, dy);
				any = moved = TRUE;
			}
		}
		for (guint k = 0; moved && k < before->len; k++)
			if (g_array_index(before, struct place, k).item_id == copy->item_id)
				g_array_index(before, struct place, k).followed = TRUE;
	}
	if (live)
		g_ptr_array_unref(live);
	return any;
}

/* The undo or redo of @h moved layers, which were at @before, without their pixels.
 * What steps without entry stored after the operation of @h is at the wrong place now:
 * the start of the history of one of them or, if this is older and a replay repeats the
 * operation, only their results.  To be called while the records of @h are live.  TRUE if
 * linked duplicates went with them. */
static gboolean starts_follow(const historic *h, GArray *before, nde_trial *followers) {
	const gboolean copies = copies_follow(h, before, followers);
	const gint64 last = h->nde_record_id_last ? h->nde_record_id_last : h->nde_record_id;
	for (guint i = 0; last && i < before->len; i++) {
		const struct place *p = &g_array_index(before, struct place, i);
		gint dx, dy;
		if (p->followed || !has_moved(p, &dx, &dy) || puts_pixels_back(h, p->item_id) || !nde_item_starts_at_place(p->item_id))
			continue;
		if (nde_canvas_step_is_repeated(last, p->item_id))
			nde_checkpoint_shift_results(p->item_id, last, dx, dy);
		else
			nde_checkpoint_shift_item(p->item_id, dx, dy);
	}
	g_array_unref(before);
	return copies;
}

/* The redo entry @cp of @top: the duplicates made since will follow their sources.  A redo makes
 * their masks again from those of the sources, so it needs the ones that are not the same:
 * a script file has changed them.  Else nothing is stored.  FALSE if there is no space. */
static gboolean store_copy_masks(historic *cp, const historic *top) {
	GPtrArray *live = is_current_image_flis() && nde_history_has_links() ? nde_history_snapshot(NULL) : NULL;
	gboolean ok = TRUE;
	for (guint i = 0; live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		if (rec->record_id < top->nde_next_id || !nde_duplicate_source(rec))
			continue;
		for (int processing = 0; processing < 2 && ok; processing++) {
			if (!nde_duplicate_has_own_mask(rec, !processing))
				continue;
			const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
			const mask_t *mask = processing ? lay->fit->mask : NULL;
			layermask_t as_lmask = { .w = lay->fit->rx, .h = lay->fit->ry };
			if (mask) {
				as_lmask.bitpix = mask->bitpix;
				as_lmask.data = mask->data;
			}
			historic_copy_mask_t c = { .layer_id = lay->item_id, .processing = processing };
			c.mask.active = processing ? lay->fit->mask_active : lay->lmask_active;
			c.mask.item_id = processing ? lay->pmask_item_id : lay->lmask_item_id;
			ok = !undo_build_lmask_swapfile(processing ? &as_lmask : lay->lmask, &c.mask.filename,
			                                &c.mask.w, &c.mask.h, &c.mask.bitpix);
			if (!cp->copy_masks)
				cp->copy_masks = g_array_new(FALSE, FALSE, sizeof(historic_copy_mask_t));
			g_array_append_val(cp->copy_masks, c);
		}
	}
	if (live)
		g_ptr_array_unref(live);
	return ok;
}

/* FALSE if they cannot be read */
static gboolean read_copy_masks(const historic *h, GArray **out) {
	gboolean ok = TRUE;
	*out = NULL;
	for (guint i = 0; h->copy_masks && i < h->copy_masks->len && ok; i++) {
		const historic_copy_mask_t *c = &g_array_index(h->copy_masks, historic_copy_mask_t, i);
		nde_own_mask own = { .item_id = c->layer_id, .lmask = !c->processing, .active = c->mask.active,
			.mask_item = c->mask.item_id };
		ok = read_lmask(c->mask.filename, c->mask.w, c->mask.h, c->mask.bitpix, &own.mask);
		if (!*out) {
			*out = g_array_new(FALSE, FALSE, sizeof(nde_own_mask));
			g_array_set_clear_func(*out, nde_own_mask_clear);
		}
		g_array_append_val(*out, own);
	}
	if (!ok)
		g_clear_pointer(out, g_array_unref);
	return ok;
}

/* The history as an undo to @to will make it */
static GPtrArray *history_as_undone(const historic *to, const historic *from, gboolean resized) {
	struct reverted r = { .to = to, .from = from, .flis = is_current_image_flis(), .resized = resized };
	return nde_history_as_taken_back(to->nde_record_id, to->nde_record_id_last, to->nde_next_id, is_reverted, &r);
}

/* Before an undo to @to: the linked duplicates that change with it, NULL if there
 * are none.  FALSE if one of them cannot. */
static gboolean followers_of_undo(const historic *to, const historic *from, gboolean resized, nde_trial **out) {
	*out = NULL;
	if (!is_current_image_flis() || !nde_history_has_links())
		return TRUE;
	gchar *err = NULL;
	*out = nde_trial_of_undo(history_as_undone(to, from, resized), to->nde_next_id, FALSE, NULL, &err);
	if (err)
		siril_log_error(_("Undo: %s\n"), err);
	g_free(err);
	return !err;
}

static gboolean followers_of_redo(const historic *to, nde_trial **out) {
	*out = NULL;
	if (!is_current_image_flis() || !nde_history_has_links())
		return TRUE;
	gchar *err = NULL;
	GArray *own_masks;
	if (!read_copy_masks(to, &own_masks)) {
		siril_log_error(_("The saved state could not be restored\n"));
		return FALSE;
	}
	*out = nde_trial_of_undo(nde_history_as_put_back(to->nde_taken), to->nde_next_id, TRUE, own_masks, &err);
	if (err)
		siril_log_error(_("Redo: %s\n"), err);
	g_free(err);
	return !err;
}

/* The redo entry @cp of @top, or the reverse, belongs to the same operation */
static void inherit_operation(historic *cp, const historic *top) {
	cp->nde_record_id = top->nde_record_id;
	cp->nde_record_id_last = top->nde_record_id_last;
	cp->nde_next_id = top->nde_next_id;
	cp->nde_script_step = top->nde_script_step;
	cp->cards_before = top->cards_before;
	cp->changes = top->changes;
	cp->converts = top->converts;
	cp->icc_intent = top->icc_intent;
	cp->icc_flags = top->icc_flags;
}

/* @top was undone and gave @lay the place that belongs to its size.  The canvas steps
 * without an entry that came later stay in the history: they move this place too. */
static void go_with_canvas(const historic *top, const GPtrArray *log, flis_layer_t *lay) {
	nde_state st = { .pix = lay->fit, .pos_x = lay->position_x, .pos_y = lay->position_y, .has_pos = TRUE };
	nde_canvas_moves_from(log, top->places_before, &st);
	lay->position_x = st.pos_x;
	lay->position_y = st.pos_y;
}

/* Only what puts a place back because of the size: undo_forget_placement() has dropped
 * the entries that do it for the sake of the place */
static void places_go_with_canvas(const historic *top, const historic *cp) {
	if (!is_current_image_flis())
		return;
	const gboolean resized = top->snap && !top->full_layer && (cp->rx != top->rx || cp->ry != top->ry);
	gboolean any = resized;
	for (guint i = 0; i < top->n_multi_entries; i++)
		any |= top->multi_entries[i].with_place;
	if (!any || nde_history_next_id() == top->places_before)
		return;
	GPtrArray *log = history_as_undone(top, cp, resized);
	if (!log)	/* the undo does not change it */
		log = nde_history_snapshot(NULL);
	flis_layer_t *lay = resized ? flis_layer_get_by_id(top->flis_layer_id) : NULL;
	if (lay)
		go_with_canvas(top, log, lay);
	for (guint i = 0; i < top->n_multi_entries; i++) {
		lay = top->multi_entries[i].with_place ? flis_layer_get_by_id(top->multi_entries[i].flis_layer_id) : NULL;
		if (lay)
			go_with_canvas(top, log, lay);
	}
	if (log)
		g_ptr_array_unref(log);
}

/* Put back @top, for an undo or a redo.  FALSE: that was not possible, and nothing has changed */
static gboolean restore_or_nothing(historic *top, historic *cp, int dir) {
	const int failed = undo_restore(gfit, top);
	const gboolean stored = failed || !top->converts || convert_starts(dir == UNDO ? history_as_undone(top, cp, FALSE)
	                                                                  : nde_history_as_put_back(top->nde_taken));
	if (failed == NDE_SNAP_HALF_READ || !stored)
		undo_restore(gfit, cp);
	if (failed) {
		top->unread++;
		siril_log_error(_("The saved state could not be restored\n"));
	} else if (!stored)
		undo_storage_refused(dir == UNDO ? _("Undo") : _("Redo"));
	else if (dir == UNDO)
		places_go_with_canvas(top, cp);
	return !failed && stored;
}

/* The undo is not carried out: @cp, just pushed, goes again */
static void undo_refused(GList **stack, historic *cp, fits *locked) {
	*stack = g_list_remove(*stack, cp);
	undo_free_item(cp);
	g_rw_lock_writer_unlock(&locked->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	gui_iface.preview_op_end(FALSE);
}

gboolean is_undo_available() {
	return undo_get_stack(UNDO) != NULL;
}

gboolean is_redo_available() {
	return undo_get_stack(REDO) != NULL;
}

void undo_tag_top_nde_record(gint64 record_id) {
	if (!record_id || !undo_get_stack(UNDO))
		return;
	historic *h = com.uniq->undo_stack->data;
	h->nde_record_id = record_id;
	/* Convergence C2: the entry's pixel snapshot IS the state just before
	 * the record — index it so cached-restart resolution (C3) can find it.
	 * The item id convention matches the chain's (-1 = plain image, which
	 * is what FLIS_UNDO_LAYER_NONE happens to be). */
	if (h->snap)
		nde_snap_set_tag(h->snap, h->flis_layer_id, record_id, FALSE);
}

void undo_tag_top_nde_record_range(gint64 first_id, gint64 last_id) {
	if (!first_id || !undo_get_stack(UNDO))
		return;
	undo_tag_top_nde_record(first_id);
	historic *h = com.uniq->undo_stack->data;
	h->nde_record_id_last = (last_id != first_id) ? last_id : 0;
}

void undo_tag_top_script_step(gint64 step) {
	historic *h = undo_get_stack(UNDO) ? com.uniq->undo_stack->data : NULL;
	if (h && !h->nde_script_step)
		h->nde_script_step = step;
}

static historic *entry_of_script_step(gint64 step) {
	for (GList *l = step ? undo_get_stack(UNDO) : NULL; l; l = l->next)
		if (((historic *) l->data)->nde_script_step == step)
			return l->data;
	return NULL;
}

gboolean undo_has_script_step(gint64 step, gboolean on_top) {
	const historic *h = entry_of_script_step(step);
	return h && (!on_top || h == com.uniq->undo_stack->data);
}

gboolean undo_script_step_needs_pixels(gint64 step, fits *fit) {
	historic *h = entry_of_script_step(step);
	if (!h || !h->pmask_only)
		return TRUE;
	historic *full = undo_keep_state(fit);	/* shares its file with the start of the step */
	if (!full)
		return FALSE;
	/* the mask and what tells which operation it is stay as they are */
	const historic mask = *h;
	const int present_mask = full->mask_fd;
	*h = *full;
	g_free(full);
	if (present_mask >= 0)
		g_close(present_mask, NULL);
	h->mask_fd = mask.mask_fd;
	h->mask_bitpix = mask.mask_bitpix;
	h->pmask_item_id = mask.pmask_item_id;
	h->keywords.mask_active = mask.keywords.mask_active;
	memcpy(h->history, mask.history, sizeof h->history);
	h->nde_record_id = mask.nde_record_id;
	h->nde_record_id_last = mask.nde_record_id_last;
	h->nde_next_id = mask.nde_next_id;
	h->nde_script_step = mask.nde_script_step;
	h->step_cards = mask.step_cards;
	h->cards_before = mask.cards_before;
	return TRUE;
}

static int historic_store_lmask(historic *h, const flis_layer_t *lay);

gboolean undo_script_step_needs_layer(gint64 step, const historic *start) {
	historic *h = entry_of_script_step(step);
	const flis_layer_t *lay = h && h->snap && !h->full_layer && is_current_image_flis() ?
			flis_layer_get_by_id(h->flis_layer_id) : NULL;
	if (!lay)
		return TRUE;
	flis_layer_props_t props;
	if (start && start->full_layer && start->flis_layer_id == h->flis_layer_id) {
		props = *start->layer_props;
		drop_lmask_file(h->lmask_filename);
		h->lmask_filename = start->lmask_filename ? g_atomic_rc_box_acquire(start->lmask_filename) : NULL;
		h->lmask_w = start->lmask_w;
		h->lmask_h = start->lmask_h;
		h->lmask_bitpix = start->lmask_bitpix;
		h->lmask_item_id = start->lmask_item_id;
		h->lmask_active = start->lmask_active;
	} else {
		snapshot_layer_props(lay, &props);
		if (!h->lmask_too && historic_store_lmask(h, lay))
			return FALSE;
	}
	props.position_x = h->flis_position_x;
	props.position_y = h->flis_position_y;
	props.has_tint = h->flis_has_tint;
	props.tint = (flis_tint_t){ h->flis_tint[0], h->flis_tint[1], h->flis_tint[2] };
	h->layer_props = g_memdup2(&props, sizeof props);
	h->changes = UNDO_POSITION | UNDO_TINT | UNDO_LMASK_ACTIVE;
	h->full_layer = TRUE;
	return TRUE;
}

void undo_couple_script_step(gint64 step, gint64 record_id) {
	historic *h = entry_of_script_step(step);
	if (!h)
		return;
	h->nde_record_id = record_id;
	if (h->snap && record_id)
		nde_snap_set_tag(h->snap, h->flis_layer_id, record_id, FALSE);
}

static gboolean is_in_open_step(const historic *top) {
	return top->nde_script_step && nde_script_is_origin() && top->nde_script_step == nde_script_step_number();
}

/* What a script did until now is recorded before something else is undone, or
 * someone else undoes it.  If the script itself undoes what it did in its present
 * step, this is a part of the step. */
static gboolean close_script_step_before(const historic *top) {
	return is_in_open_step(top) || nde_script_step_close();
}

/* The HISTORY cards of the open step follow the image, like the pixels */
static void pass_step_cards(historic *cp, historic *top, gboolean in_open_step) {
	cp->step_cards = g_steal_pointer(&top->step_cards);
	if (in_open_step)
		cp->step_cards = nde_script_step_swap_cards(cp->step_cards);
}

/* Someone does again what a script undid itself, and the script is not going to record it */
static gboolean redo_records_script_step(const historic *h) {
	return h->undone_by_script && !h->nde_record_id && h->nde_script_step != nde_script_step_number();
}

/* @stored: its result, from before the redo */
static void record_redone_script_step(nde_stored *stored) {
	historic *h = com.uniq->undo_stack->data;
	const gboolean is_flis = is_current_image_flis();
	flis_layer_t *lay = is_flis ? flis_layer_get_by_id(h->flis_layer_id) : NULL;
	fits *fit = is_flis ? (lay ? lay->fit : NULL) : gfit;
	if (!fit)
		return;
	const gboolean resized = fit->rx != h->rx || fit->ry != h->ry;
	const gboolean moved = lay && (lay->position_x != h->flis_position_x || lay->position_y != h->flis_position_y);
	nde_header was = { 0 }, is;
	if (h->snap)
		nde_snap_header(h->snap, &was);
	nde_header_get(&is, fit);
	const nde_capture_req req = {
		.op_id = "python.script", .version = 1, .summary = h->history, .cards = h->step_cards,
		.tier = NDE_TIER_B, .scope = NDE_SCOPE_LAYER,
		.target_item = is_flis ? lay->item_id : NDE_ITEM_IMAGE,
		.post = fit, .stored = stored,
		.params = nde_script_step_params(is_flis ? lay->item_id : NDE_ITEM_IMAGE, resized || moved, !resized, h->snap ? &was : &is, &is),
	};
	g_rw_lock_reader_lock(&fit->rwlock);
	nde_compositing_record_lost_tint(lay);
	h->nde_record_id = nde_capture(&req);
	g_rw_lock_reader_unlock(&fit->rwlock);
}

/* Is what @h puts back the same as what @fit is, which has the same pixels? */
static gboolean gives_nothing_back(const historic *h, const fits *fit) {
	if (!h->snap || nde_snap_keywords_differ(h->snap, fit) || h->keywords.focal_length != fit->keywords.focal_length
			|| h->keywords.mask_active != fit->mask_active)
		return FALSE;
	if (h->icc_recorded && (h->icc_was_managed != current_image_color_managed()
			|| !profiles_identical(h->icc_profile, current_icc_profile())))
		return FALSE;
	const flis_layer_t *lay = is_current_image_flis() ? flis_layer_get_by_id(h->flis_layer_id) : NULL;
	return !lay || (h->flis_position_x == lay->position_x && h->flis_position_y == lay->position_y);
}

void undo_script_step_was_nothing(gint64 step, const fits *fit) {
	for (GList *l = undo_get_stack(UNDO), *next; l; l = next) {
		historic *h = l->data;
		next = l->next;
		if (h->nde_script_step != step || !gives_nothing_back(h, fit))
			continue;
		/* steps that were recorded since have taken the undone ones out of the history */
		if (h->nde_next_id == nde_history_next_id() && !com.uniq->redo_stack)
			com.uniq->redo_stack = g_steal_pointer(&redo_set_aside);
		com.uniq->undo_stack = g_list_delete_link(com.uniq->undo_stack, l);
		undo_free_item(h);
	}
	gui_iface.update_menu_state();
}

void undo_script_step_goes_on(gint64 step, gint64 next) {
	for (GList *l = undo_get_stack(UNDO); l; l = l->next)
		if (((historic *) l->data)->nde_script_step == step)
			((historic *) l->data)->nde_script_step = next;
}

int undo_save_state(fits *fit, const char *message, ...) {
	if (!single_image_is_loaded())
		return 0;

	char histo[FLEN_VALUE] = { 0 };
	if (message != NULL) {
		va_list args;
		va_start(args, message);
		vsnprintf(histo, FLEN_VALUE, message, args);
		va_end(args);
	}

	historic *h = NULL;
	if (undo_prepare_state(fit, FLIS_UNDO_LAYER_AUTO, histo, &h)) {
		return 1;	/* the caller does not go ahead */
	}
	undo_commit(h);
	return 0;
}

int undo_save_state_for_layer(fits *fit, gint flis_layer_id,
                              const char *message, ...) {
	if (!single_image_is_loaded())
		return 0;

	char histo[FLEN_VALUE] = { 0 };
	if (message != NULL) {
		va_list args;
		va_start(args, message);
		vsnprintf(histo, FLEN_VALUE, message, args);
		va_end(args);
	}

	historic *h = NULL;
	if (undo_prepare_state(fit, flis_layer_id, histo, &h))
		return 1;
	undo_commit(h);
	return 0;
}

void undo_set_top_icc(cmsHPROFILE profile, gboolean managed) {
	if (undo_get_stack(UNDO))
		historic_record_icc((historic *)com.uniq->undo_stack->data, profile, managed);
}

int undo_save_state_with_icc(fits *fit, cmsHPROFILE pre_icc,
                             const char *message, ...) {
	if (!single_image_is_loaded())
		return 0;

	char histo[FLEN_VALUE] = { 0 };
	if (message != NULL) {
		va_list args;
		va_start(args, message);
		vsnprintf(histo, FLEN_VALUE, message, args);
		va_end(args);
	}

	historic *h = NULL;
	if (undo_prepare_state(fit, FLIS_UNDO_LAYER_AUTO, histo, &h))
		return 1;

	/* Override the entry's ICC snapshot with the caller-supplied pre-op
	 * profile.  @fit is typically a pixel backup rather than gfit, so
	 * the build captured no profile — and by the time the stretch tools
	 * save undo, the live profile is already the post-op one. */
	historic_record_icc(h, pre_icc, pre_icc != NULL);

	undo_commit(h);
	return 0;
}

/* Defined below the FLIS save helpers; used by undo_display_data. */
enum { NOT_STORED = 2 };	/* there is no space for the present state */
static int undo_push_counterpart_to(GList **stack, fits *fit, const historic *top);

/* The entry on top can never be put back.  It goes, or no other could be reached.  Those
 * behind an entry of several layers do not fit without it, and nothing can be done again
 * without what was done before it. */
static void forget_top(int dir) {
	GList **stack = dir == UNDO ? &com.uniq->undo_stack : &com.uniq->redo_stack;
	historic *top = (*stack)->data;
	const gboolean all = (*stack)->next && (dir == REDO || top->n_multi_entries);
	siril_log_warning(dir == UNDO ? _("Undo: %s: the layer or mask of this step was changed or removed since, or its saved "
	                                  "state cannot be read: it can no longer be undone\n")
	                              : _("Redo: %s: the layer or mask of this step was changed or removed since, or its saved "
	                                  "state cannot be read: it can no longer be done again\n"), top->history);
	if (all) {
		if (dir == UNDO)
			siril_log_message(_("The steps before it can no longer be undone either\n"));
		else
			siril_log_message(_("The steps after it can no longer be done again either\n"));
		free_stack(stack);
	} else {
		*stack = g_list_delete_link(*stack, *stack);
		undo_free_item(top);
	}
	gui_iface.update_menu_state();
}

int undo_display_data(int dir) {
	switch (dir) {
	case UNDO:
		if (is_undo_available()) {
			// Avoid any issues with ROI or preview
			historic *top = (historic *) com.uniq->undo_stack->data;
			/* The ROI is a rectangle, not a buffer, so it survives an undo
			 * that leaves the geometry alone — there is nothing to
			 * repopulate.  A geometry change does invalidate it. */
			gboolean roi_survives = (gui_iface.roi_is_active()
					&& gfit->rx == top->rx
					&& gfit->ry == top->ry
					&& gfit->naxes[2] == top->nchans);

			/* preview_op_begin() and clear_roi() write gfit and reach
			 * notify_gfit_data_modified(), which takes gfit->rwlock. They
			 * MUST run with no gfit lock held — otherwise the same thread
			 * re-entering the lock self-deadlocks (silently, since GLib's
			 * GRWLock makes recursive lock UB and Linux pthread_rwlock
			 * blocks indefinitely). */
			gui_iface.preview_op_begin();
			if (!close_script_step_before(top)) {
				gui_iface.preview_op_end(FALSE);
				return 1;
			}
			if (!fits_document(top)) {
				gui_iface.preview_op_end(FALSE);
				forget_top(UNDO);
				return 1;
			}
			const gboolean in_open_step = is_in_open_step(top);
			if (!roi_survives)
				gui_iface.clear_roi();

			/* Writer lock: undo_push_to (reads pixels) and undo_restore
			 * (writes pixels) must be atomic against the Python thread.
			 *
			 * Quiesce the lazy-tile materialise pool first (same protocol
			 * as generic_image_worker / copy_backup_to_gfit): GRWLock has
			 * no writer preference, so on a large image whose tiles were
			 * all just dirtied the pool's back-to-back reader-locked tile
			 * fills starve this writer indefinitely — a hard freeze on
			 * Ctrl-Z.  The workers honour the suppress flag at the top of
			 * their loop, so in-flight fills drain and the writer gets in
			 * within bounded time. */
			gui_iface.set_suppress_redraws(TRUE);
			/* The restore changes the layers without the stack lock */
			gui_iface.drain_tile_workers();
			/* gfit may be another one after the restore */
			fits *locked = gfit;
			g_rw_lock_writer_lock(&locked->rwlock);

			/* save current state to redo stack before restoring — the
			 * counterpart must match the popped entry's flavour, or redo
			 * would restore the wrong aspect / the wrong layers */
			const int unstored = undo_push_counterpart_to(&com.uniq->redo_stack, gfit, top);
			if (unstored) {
				g_rw_lock_writer_unlock(&locked->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				gui_iface.preview_op_end(FALSE);
				if (unstored == NOT_STORED)
					undo_storage_refused(_("Undo"));
				return 1;
			}
			/* the counterpart inherits the provenance coupling so a later
			 * redo makes the records live again (nde sketch §13.3) */
			historic *cp = com.uniq->redo_stack->data;
			inherit_operation(cp, top);
			if (!store_copy_masks(cp, top)) {
				undo_refused(&com.uniq->redo_stack, cp, locked);
				undo_storage_refused(_("Undo"));
				return 1;
			}
			nde_trial *followers;
			if (!followers_of_undo(top, cp, cp->rx != top->rx || cp->ry != top->ry, &followers)) {
				undo_refused(&com.uniq->redo_stack, cp, locked);
				return 1;
			}

			siril_log_message(_("Undo: %s\n"), top->history);

			GArray *places = places_of_layers();
			if (!restore_or_nothing(top, cp, UNDO)) {
				g_array_unref(places);
				if (followers)
					nde_trial_free(followers);
				undo_refused(&com.uniq->redo_stack, cp, locked);
				if (top->unread > 1)
					forget_top(UNDO);
				return 1;
			}
			com.uniq->undo_stack = g_list_delete_link(com.uniq->undo_stack, com.uniq->undo_stack);
			cp->moved_copies = starts_follow(top, places, followers);
			history_take_back(top, cp, cp->rx != top->rx || cp->ry != top->ry);
			pass_step_cards(cp, top, in_open_step);
			cp->undone_by_script = in_open_step;

			gui_iface.invalidate_histogram();
			invalidate_stats_from_fit(gfit);
			g_rw_lock_writer_unlock(&locked->rwlock); // Finished with writer lock
			nde_follow_undo(followers);
			undo_free_item(top);	/* the duplicates may use its stored pixels */
			gui_iface.set_suppress_redraws(FALSE);
			fits *locked_fit = gfit;
			g_rw_lock_reader_lock(&locked_fit->rwlock);   // But still need reader lock
			gui_iface.update_histogram();
			gui_iface.on_channel_count_changed(); // These 2 lines account for possible change from mono to RGB
			g_rw_lock_reader_unlock(&locked_fit->rwlock);
			gui_iface.curves_reset_after_undo();    // takes the reader lock
			gui_iface.update_menu_state();
			gui_iface.reset_display_transform();
			refresh_annotations(TRUE);
			/* No gfit lock held here: notify_gfit_data_modified() reaches
			 * the display remap, and redraw_mask_idle takes the reader lock
			 * itself. */
			notify_gfit_data_modified();
			gui_iface.redraw_image(REDRAW_ALL);
			/* The remap above already applied any mask tint, so only the
			 * mask vport buffer needs refreshing. */
			gui_iface.redraw_mask_idle(FALSE);
			gui_iface.update_mask_enable(gfit->mask_active);
			gui_iface.preview_op_end(TRUE);
			locked_fit = gfit;
			g_rw_lock_reader_lock(&locked_fit->rwlock);
			update_fits_header(gfit);
			g_rw_lock_reader_unlock(&locked_fit->rwlock);
			/* FLIS panel + canvas-properties dialog snapshot layer
			 * geometry on draw; an undo that restored layer positions
			 * or dims needs them to repaint. */
			gui_iface.flis_gui_update();
			/* An lmask / processing-mask entry may have added or
			 * removed the only displayable mask — retest the tab. */
			gui_iface.show_or_hide_mask_tab();
		}
		break;

	case REDO:
		if (is_redo_available()) {
			// Avoid any issues with ROI or preview
			historic *top = (historic *) com.uniq->redo_stack->data;
			/* See UNDO case: the ROI is a rectangle and survives unless the
			 * geometry changed. */
			gboolean roi_survives = (gui_iface.roi_is_active()
					&& gfit->rx == top->rx
					&& gfit->ry == top->ry
					&& gfit->naxes[2] == top->nchans);

			/* See UNDO case: these take gfit->rwlock via
			 * notify_gfit_data_modified() and must run with no gfit lock
			 * held. */
			if (!roi_survives)
				gui_iface.clear_roi();
			gui_iface.preview_op_begin();
			if (!close_script_step_before(top)) {
				gui_iface.preview_op_end(FALSE);
				return 1;
			}
			if (!is_redo_available()) {
				/* The script had changed something since */
				gui_iface.preview_op_end(FALSE);
				break;
			}
			if (!fits_document(top)) {
				gui_iface.preview_op_end(FALSE);
				forget_top(REDO);
				return 1;
			}
			nde_stored stored = { 0 };
			const gboolean records = redo_records_script_step(top), in_open_step = is_in_open_step(top);
			if (records && !nde_store_result_again(&stored, top->snap, gfit)) {
				gui_iface.preview_op_end(FALSE);
				undo_storage_refused(_("Redo"));
				return 1;
			}

			/* Writer lock: undo_push_to (reads pixels) and undo_restore
			 * (writes pixels) must be atomic against the Python thread.
			 * Quiesce the materialise pool first — see the UNDO case. */
			gui_iface.set_suppress_redraws(TRUE);
			/* The restore changes the layers without the stack lock */
			gui_iface.drain_tile_workers();
			/* gfit may be another one after the restore */
			fits *locked = gfit;
			g_rw_lock_writer_lock(&locked->rwlock);

			/* save current state to undo stack before restoring — must
			 * match the popped entry's flavour (see UNDO case) */
			const int unstored = undo_push_counterpart_to(&com.uniq->undo_stack, gfit, top);
			if (unstored) {
				g_rw_lock_writer_unlock(&locked->rwlock);
				gui_iface.set_suppress_redraws(FALSE);
				gui_iface.preview_op_end(FALSE);
				if (unstored == NOT_STORED)
					undo_storage_refused(_("Redo"));
				nde_stored_done(&stored);
				return 1;
			}
			/* see UNDO case: keep the provenance coupling round-trippable.
			 * This counterpart holds the state just BEFORE re-applying the
			 * record — index it as PRE. */
			historic *cp = com.uniq->undo_stack->data;
			inherit_operation(cp, top);
			if (cp->snap && cp->nde_record_id)
				nde_snap_set_tag(cp->snap, cp->flis_layer_id,
				                 cp->nde_record_id, FALSE);
			nde_trial *followers;
			if (!followers_of_redo(top, &followers)) {
				undo_refused(&com.uniq->undo_stack, cp, locked);
				nde_stored_done(&stored);
				return 1;
			}

			siril_log_message(_("Redo: %s\n"), top->history);

			GArray *places = places_of_layers();
			if (!restore_or_nothing(top, cp, REDO)) {
				g_array_unref(places);
				if (followers)
					nde_trial_free(followers);
				undo_refused(&com.uniq->undo_stack, cp, locked);
				nde_stored_done(&stored);
				if (top->unread > 1)
					forget_top(REDO);
				return 1;
			}
			com.uniq->redo_stack = g_list_delete_link(com.uniq->redo_stack, com.uniq->redo_stack);
			if (top->nde_taken)
				nde_history_put_back(top->nde_taken);
			else	/* while steps are being inserted */
				nde_history_on_redo(top->nde_record_id_last ?
				                    top->nde_record_id_last : top->nde_record_id);
			pass_step_cards(cp, top, in_open_step);
			starts_follow(top, places, followers);

			gui_iface.invalidate_histogram();
			g_rw_lock_writer_unlock(&locked->rwlock); // Finished with writer lock
			if (records)
				record_redone_script_step(&stored);
			nde_stored_done(&stored);
			nde_follow_undo(followers);
			undo_free_item(top);
			gui_iface.set_suppress_redraws(FALSE);
			fits *locked_fit = gfit;
			g_rw_lock_reader_lock(&locked_fit->rwlock);   // But still need reader lock
			gui_iface.update_histogram();
			g_rw_lock_reader_unlock(&locked_fit->rwlock);
			gui_iface.curves_reset_after_undo();    // takes the reader lock
			gui_iface.update_menu_state();
			refresh_annotations(TRUE);
			gui_iface.reset_display_transform();
			gui_iface.on_channel_count_changed(); // These 2 lines account for possible change from mono to RGB
			/* No gfit lock held here: notify_gfit_data_modified() reaches
			 * the display remap, and redraw_mask_idle takes the reader lock
			 * itself. */
			notify_gfit_data_modified();
			gui_iface.redraw_image(REDRAW_ALL);
			/* The remap above already applied any mask tint, so only the
			 * mask vport buffer needs refreshing. */
			gui_iface.redraw_mask_idle(FALSE);
			gui_iface.update_mask_enable(gfit->mask_active);
			gui_iface.preview_op_end(TRUE);
			locked_fit = gfit;
			g_rw_lock_reader_lock(&locked_fit->rwlock);
			update_fits_header(gfit);
			g_rw_lock_reader_unlock(&locked_fit->rwlock);
			/* See UNDO case — mirror the notification so the FLIS panel
			 * and canvas dialog repaint after a redo. */
			gui_iface.flis_gui_update();
			gui_iface.show_or_hide_mask_tab();
		}
		break;

	default:
		printf("ERROR\n");
		return -1;
	}
	return 0;
}

struct script_undo {
	gpointer script;	/* processing_origin() */
	int dir;
	gboolean refused;
};

/* This runs in the GTK thread */
static gboolean undo_for_script(gpointer p) {
	struct script_undo *u = p;
	const char *what = u->dir == UNDO ? _("Undo") : _("Redo");
	processing_mark_python_comm_thread_of(u->script);
	if (processing_is_reserved_for_replay()
	    || ((processing_is_job_active() || processing_is_reserved_for_python())
	        && !processing_is_used_by(u->script))) {
		siril_log_message(_("Cannot undo or redo while a processing task is running.\n"));
		u->refused = TRUE;
	} else if (nde_amend_refuses_op(what)) {
		u->refused = TRUE;
	} else {
		u->refused = undo_display_data(u->dir) != 0;
	}
	processing_mark_python_comm_thread_of(NULL);
	return FALSE;
}

gboolean undo_by_script(int dir) {
	struct script_undo u = { processing_origin(), dir, FALSE };
	if (!com.script && !com.headless)
		gui_iface.execute_idle_sync(undo_for_script, &u);
	return !u.refused;
}

int undo_flush() {
	free_stack(&redo_set_aside);
	if (com.uniq) {
		free_stack(&com.uniq->undo_stack);
		free_stack(&com.uniq->redo_stack);
	}
	return 0;
}


/* =====================================================================
 * FLIS undo API — public save functions (stage 1.4)
 * =====================================================================
 *
 * All of these:
 *   • short-circuit (return 0) when com.script is set — headless runs save
 *     no undo state per the §C.1a principle.  This is in addition to the
 *     gating in generic_layer_worker (§1.5); duplicated here so callers
 *     outside the worker framework (e.g. opacity drag-end) are also safe.
 *   • short-circuit (return 1) when no single image is loaded.
 *   • discard the redo stack (new operation invalidates the redo branch).
 *   • g_list_prepend the new historic entry to com.uniq->undo_stack.
 *   • call gui_iface.update_menu_state() so the UI's undo button enables.
 *
 * The historic entry's flavour is encoded by which fields are populated:
 *   • props-only:  layer_props != NULL,  fd < 0,  filename == NULL
 *   • lmask:       lmask_layer_id != NONE
 *   • lmask-move:  lmask_layer_id != NONE && lmask_dest_layer_id != NONE
 *   • reorder:     reorder_layer_a_id != NONE
 *   • pmask-only:  pmask_only flag set
 *   • full-layer:  full_layer flag set
 *   • compound:    n_multi_entries > 0
 * The undo_restore dispatcher above keys off these to choose the right
 * restore path.
 * ===================================================================== */

/* Internal helper: initialise a freshly-allocated historic to the
 * "no flavour set" baseline.  Fields not touched by the caller stay zero,
 * so the dispatcher's first matching branch wins. */
static historic *flis_alloc_historic(const char *message) {
	historic *h = g_new0(historic, 1);
	h->cards_before = nde_image_cards_count();
	h->mask_fd = -1;
	h->flis_layer_id        = FLIS_UNDO_LAYER_NONE;
	h->lmask_layer_id       = FLIS_UNDO_LAYER_NONE;
	h->lmask_dest_layer_id  = FLIS_UNDO_LAYER_NONE;
	h->reorder_layer_a_id   = FLIS_UNDO_LAYER_NONE;
	h->reorder_layer_b_id   = FLIS_UNDO_LAYER_NONE;
	h->nde_next_id          = h->places_before = nde_history_next_id();
	snprintf(h->history, FLEN_VALUE, "%s", message ? message : "");
	return h;
}

/* Save in @h the layer mask of @lay, or that it has none */
static int historic_store_lmask(historic *h, const flis_layer_t *lay) {
	h->lmask_active = lay->lmask_active;
	h->lmask_item_id = lay->lmask_item_id;
	return undo_build_lmask_swapfile(lay->lmask, &h->lmask_filename,
	                                 &h->lmask_w, &h->lmask_h, &h->lmask_bitpix);
}

/* A pixel entry gets the layer mask too, because a step without entry is going to change it */
static int add_lmask(historic *h, const flis_layer_t *lay) {
	if (historic_store_lmask(h, lay))
		return 1;
	h->lmask_too = TRUE;
	h->lmask_next_id = nde_history_next_id();
	return 0;
}

/* The masks of both layers, for the move of one */
static int historic_store_lmasks(historic *h, const flis_layer_t *source, const flis_layer_t *dest) {
	historic_lmask_t *s = &h->source_lmask;
	h->lmask_layer_id      = source->item_id;
	h->lmask_dest_layer_id = dest->item_id;
	s->active = source->lmask_active;
	s->item_id = source->lmask_item_id;
	return undo_build_lmask_swapfile(source->lmask, &s->filename, &s->w, &s->h, &s->bitpix)
		|| historic_store_lmask(h, dest);
}

/* Push an entry to the undo stack and discard any pending redo. */
static void flis_push_historic(historic *h) {
	undo_commit(h);
}

/* Capture the CURRENT state of whatever @top's restore path will touch and
 * push it to *stack (the opposite stack).  undo_display_data() calls this
 * before restoring so undo↔redo round-trips are symmetric for every entry
 * flavour — a flavour-blind pixel snapshot of the active layer would make
 * redo of any FLIS-flavoured entry restore the wrong aspect (or the wrong
 * layers) and permanently lose the popped state.  The dispatch order
 * mirrors undo_restore(). */
static int undo_push_counterpart_to(GList **stack, fits *fit, const historic *top) {
	/* Compound multi-layer: snapshot every layer the entry addresses. */
	if (top->n_multi_entries > 0 && top->multi_entries) {
		if (!is_current_image_flis() || !can_convert_later_layers(top)) return 1;
		GSList *later = layers_after_conversion(top);
		historic *h = flis_alloc_historic(top->history);
		h->flis_canvas_w   = com.uniq ? com.uniq->canvas_w : 0;
		h->flis_canvas_h   = com.uniq ? com.uniq->canvas_h : 0;
		h->n_multi_entries = top->n_multi_entries + g_slist_length(later);	/* full span for undo_free_item */
		h->multi_entries   = g_new0(historic_layer_entry_t, h->n_multi_entries);
		guint idx = 0;
		for (guint k = 0; k < top->n_multi_entries; k++) {
			const historic_layer_entry_t *e = &top->multi_entries[k];
			flis_layer_t *lay = flis_layer_get_by_id(e->flis_layer_id);
			if (!lay)	/* the restore side skips it too */
				continue;
			historic_layer_entry_t *ne = &h->multi_entries[idx];
			if (e->props_only) {
				ne->flis_layer_id = lay->item_id;
				ne->props_only    = TRUE;
				ne->layer_props   = g_new0(flis_layer_props_t, 1);
				snapshot_layer_props(lay, ne->layer_props);
				ne->position_x = lay->position_x;
				ne->position_y = lay->position_y;
			} else if (build_layer_entry(lay, ne)) {
				g_slist_free(later);
				undo_free_item(h);
				return NOT_STORED;
			}
			ne->with_place = e->with_place;
			idx++;
		}
		for (GSList *l = later; l; l = l->next)
			if (build_layer_entry(l->data, &h->multi_entries[idx++])) {
				g_slist_free(later);
				undo_free_item(h);
				return NOT_STORED;
			}
		g_slist_free(later);
		h->n_multi_entries = idx;
		if (top->icc_recorded)
			historic_record_icc(h, current_icc_profile(), current_image_color_managed());
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Processing-mask-only.  Capture from the entry's own layer fit when it
	 * has one, and carry the attribution onto the counterpart, so redo also
	 * targets the layer the op ran on. */
	if (top->pmask_only) {
		fits *src = fit;
		if (top->flis_layer_id != FLIS_UNDO_LAYER_NONE && is_current_image_flis()) {
			flis_layer_t *lay = flis_layer_get_by_id(top->flis_layer_id);
			if (!lay || !lay->fit) return 1;
			src = lay->fit;
		}
		historic *h = flis_alloc_historic(top->history);
		h->pmask_only  = TRUE;
		if (undo_prepared_add_processing_mask(h, src)) { undo_free_item(h); return NOT_STORED; }
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* ICC-only. */
	if (top->icc_only) {
		historic *h = flis_alloc_historic(top->history);
		h->icc_only        = TRUE;
		h->icc_was_managed = current_image_color_managed();
		h->icc_profile     = copyICCProfile(current_icc_profile());
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Full single-layer state: pixels + pmask + lmask + props. */
	if (top->full_layer) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *lay = flis_layer_get_by_id(top->flis_layer_id);
		if (!lay || !lay->fit) return 1;
		historic *h = flis_alloc_historic(top->history);
		h->full_layer      = TRUE;
		h->flis_layer_id   = lay->item_id;
		h->flis_position_x = lay->position_x;
		h->flis_position_y = lay->position_y;
		h->rx     = lay->fit->rx;
		h->ry     = lay->fit->ry;
		h->nchans = lay->fit->naxes[2];
		h->type   = lay->fit->type;
		h->wcsdata = lay->fit->keywords.wcsdata;
		int s = -1;
		h->wcslib = wcs_deepcopy(lay->fit->keywords.wcslib, &s);
		record_keywords(&h->keywords, lay->fit);
		if (top->icc_recorded)
			historic_record_icc(h, current_icc_profile(), current_image_color_managed());
		h->mask_bitpix  = (lay->fit->mask && lay->fit->mask->data)
		                  ? lay->fit->mask->bitpix : 0;
		h->snap = undo_snap(lay->fit, lay->item_id, NDE_SNAP_UNDO);
		if (!h->snap) { undo_free_item(h); return NOT_STORED; }
		int mfd = undo_build_mask_swapfile(lay->fit);
		if (mfd == -2) { undo_free_item(h); return NOT_STORED; }
		h->mask_fd = mfd;
		h->pmask_item_id = lay->pmask_item_id;
		if (historic_store_lmask(h, lay)) {
			undo_free_item(h);
			return NOT_STORED;
		}
		h->layer_props = g_new0(flis_layer_props_t, 1);
		snapshot_layer_props(lay, h->layer_props);
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Property-only. */
	if (!top->snap && top->layer_props
	    && top->flis_layer_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *lay = flis_layer_get_by_id(top->flis_layer_id);
		if (!lay) return 1;
		historic *h = flis_alloc_historic(top->history);
		h->layer_props   = g_new0(flis_layer_props_t, 1);
		snapshot_layer_props(lay, h->layer_props);
		h->flis_layer_id = lay->item_id;
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Atomic lmask-move: the masks that both have until then. */
	if (!top->snap && !top->layer_props
	    && top->lmask_layer_id != FLIS_UNDO_LAYER_NONE
	    && top->lmask_dest_layer_id != FLIS_UNDO_LAYER_NONE) {
		const flis_layer_t *src = flis_layer_get_by_id(top->lmask_layer_id);
		const flis_layer_t *dest = flis_layer_get_by_id(top->lmask_dest_layer_id);
		if (!src || !dest) return 1;
		historic *h = flis_alloc_historic(top->history);
		if (historic_store_lmasks(h, src, dest)) {
			undo_free_item(h);
			return NOT_STORED;
		}
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Layer reorder: capture the two layers' current order values. */
	if (!top->snap && !top->layer_props
	    && top->reorder_layer_a_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *a = flis_layer_get_by_id(top->reorder_layer_a_id);
		flis_layer_t *b = flis_layer_get_by_id(top->reorder_layer_b_id);
		if (!a || !b) return 1;
		historic *h = flis_alloc_historic(top->history);
		h->reorder_layer_a_id    = a->item_id;
		h->reorder_layer_a_order = a->layer_order;
		h->reorder_layer_b_id    = b->item_id;
		h->reorder_layer_b_order = b->layer_order;
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Lmask add/remove: capture the layer's current mask state. */
	if (!top->snap && !top->layer_props
	    && top->lmask_layer_id != FLIS_UNDO_LAYER_NONE) {
		if (!is_current_image_flis()) return 1;
		flis_layer_t *lay = flis_layer_get_by_id(top->lmask_layer_id);
		if (!lay) return 1;
		historic *h = flis_alloc_historic(top->history);
		h->lmask_layer_id = lay->item_id;
		lay = flis_layer_get_by_id(top->flis_layer_id);	/* its processing mask too */
		if (historic_store_lmask(h, flis_layer_get_by_id(top->lmask_layer_id)) ||
		    (lay && undo_prepared_add_processing_mask(h, lay->fit))) {
			undo_free_item(h);
			return NOT_STORED;
		}
		*stack = g_list_prepend(*stack, h);
		return 0;
	}

	/* Plain pixel entry: capture from the entry's own layer fit when it has
	 * one (the active layer may differ from the entry's layer), else @fit.
	 * undo_push_to() stamps the layer identity onto the counterpart. */
	fits *src_fit = fit;
	flis_layer_t *lay = NULL;
	if (top->flis_layer_id != FLIS_UNDO_LAYER_NONE && is_current_image_flis()) {
		lay = flis_layer_get_by_id(top->flis_layer_id);
		if (!lay || !lay->fit) return 1;
		src_fit = lay->fit;
	}
	if (undo_push_to(stack, src_fit, top->history, FLIS_UNDO_LAYER_AUTO))
		return NOT_STORED;
	/* A mask that does not fit the size to come is dropped with this step. */
	if (lay && (top->lmask_too || (lay->lmask && (lay->lmask->w != top->rx || lay->lmask->h != top->ry)))
	    && add_lmask((historic *)(*stack)->data, lay)) {
		undo_free_item((*stack)->data);
		*stack = g_list_delete_link(*stack, *stack);
		return NOT_STORED;
	}
	/* Also when the entry's layer is no longer the active one. */
	if (top->icc_recorded)
		historic_record_icc((historic *)(*stack)->data, current_icc_profile(),
		                    current_image_color_managed());
	return 0;
}

/* Format a printf-style varargs message into msg_var, identically to
 * undo_save_state.  The caller declares `char msg_var[FLEN_VALUE] = {0};`
 * before invoking — declaring inside a macro do-while block would create
 * a new scope and the buffer would be invisible to the caller. */
#define FLIS_FORMAT_MESSAGE_INTO(msg_var, fmt_var) do {                   \
	if ((fmt_var) != NULL) {                                              \
		va_list _args;                                                    \
		va_start(_args, (fmt_var));                                       \
		vsnprintf((msg_var), FLEN_VALUE, (fmt_var), _args);               \
		va_end(_args);                                                    \
	}                                                                     \
} while (0)

/* Internal: push a props-only entry for the given (item_id, props).  Used
 * by both undo_save_flis_layer_props and …_snapshot. */
static int undo_push_flis_layer_props(gint item_id,
                                      const flis_layer_props_t *props,
                                      const char *histo) {
	historic *h = flis_alloc_historic(histo);
	h->layer_props   = g_memdup2(props, sizeof(*props));
	h->flis_layer_id = item_id;
	flis_push_historic(h);
	return 0;
}

int undo_save_flis_layer_props(flis_layer_t *layer, const char *message, ...) {
	if (com.script) return 0;
	if (!layer || !is_current_image_flis() || !single_image_is_loaded())
		return 1;

	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);

	flis_layer_props_t props;
	snapshot_layer_props(layer, &props);
	return undo_push_flis_layer_props(layer->item_id, &props, msg_buf);
}

int undo_save_flis_layer_props_snapshot(gint item_id,
                                        const flis_layer_props_t *props,
                                        const char *message) {
	if (com.script) return 0;
	if (!is_current_image_flis() || !single_image_is_loaded() || !props)
		return 1;
	return undo_push_flis_layer_props(item_id, props, message);
}

int undo_prepare_flis_lmask(flis_layer_t *layer, const char *message, historic **out) {
	*out = NULL;
	if (com.script) return 0;
	if (!layer || !is_current_image_flis() || !single_image_is_loaded())
		return 1;

	historic *h = flis_alloc_historic(message);
	h->lmask_layer_id = layer->item_id;

	if (historic_store_lmask(h, layer)) {
		undo_free_item(h);
		return 1;
	}
	/* no mask: empty mask state — h->lmask_filename stays NULL, sentinel for
	 * "no mask was present at save time". */
	*out = h;
	return 0;
}

int undo_save_flis_lmask(flis_layer_t *layer, const char *message) {
	historic *h = NULL;
	int rc = undo_prepare_flis_lmask(layer, message, &h);
	if (!rc)
		undo_commit(h);
	return rc;
}

int undo_prepare_flis_lmask_move(flis_layer_t *source, flis_layer_t *dest,
                                 const char *message, historic **out) {
	*out = NULL;
	if (com.script) return 0;
	if (!source || !dest || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	historic *h = flis_alloc_historic(message);
	if (historic_store_lmasks(h, source, dest)) {
		undo_free_item(h);
		return 1;
	}
	*out = h;
	return 0;
}

int undo_save_flis_lmask_move(flis_layer_t *source, flis_layer_t *dest,
                              const char *message) {
	historic *h = NULL;
	int rc = undo_prepare_flis_lmask_move(source, dest, message, &h);
	if (!rc)
		undo_commit(h);
	return rc;
}

int undo_save_flis_layer_reorder(flis_layer_t *layer_a, flis_layer_t *layer_b,
                                 const char *message) {
	if (com.script) return 0;
	if (!layer_a || !layer_b || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	historic *h = flis_alloc_historic(message);
	h->reorder_layer_a_id    = layer_a->item_id;
	h->reorder_layer_a_order = layer_a->layer_order;
	h->reorder_layer_b_id    = layer_b->item_id;
	h->reorder_layer_b_order = layer_b->layer_order;
	flis_push_historic(h);
	return 0;
}

/* One entry for all of @layers: the ones also in @pixel_layers with their
 * pixels and masks, the others with their properties only. */
int undo_prepare_flis_layers(GSList *layers, GSList *pixel_layers, guint changes,
                             const char *message, historic **out) {
	*out = NULL;
	if (com.script) return 0;
	if (!layers || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	guint n = g_slist_length(layers);
	historic *h = flis_alloc_historic(message);
	h->flis_canvas_w   = com.uniq->canvas_w;
	h->flis_canvas_h   = com.uniq->canvas_h;
	h->multi_entries   = g_new0(historic_layer_entry_t, n);
	h->n_multi_entries = n;
	h->changes         = changes;

	guint i = 0;
	for (GSList *l = layers; l; l = l->next, i++) {
		flis_layer_t *lay = (flis_layer_t *)l->data;
		historic_layer_entry_t *e = &h->multi_entries[i];
		if (g_slist_find(pixel_layers, lay)) {
			if (build_layer_entry(lay, e)) {
				/* On failure, clean up everything we've built so far */
				undo_free_item(h);
				return 1;
			}
			continue;
		}
		e->flis_layer_id = lay->item_id;
		e->props_only    = TRUE;
		e->layer_props   = g_new0(flis_layer_props_t, 1);
		snapshot_layer_props(lay, e->layer_props);
		e->position_x    = lay->position_x;
		e->position_y    = lay->position_y;
		/* pixel/mask filenames remain NULL */
	}
	*out = h;
	return 0;
}

static int undo_push_multi_layer(GSList *layers, GSList *pixel_layers,
                                 const char *message) {
	historic *h = NULL;
	int rc = undo_prepare_flis_layers(layers, pixel_layers, 0, message, &h);
	if (!rc)
		undo_commit(h);
	return rc;
}

int undo_save_flis_multi_layer(GSList *layers, const char *message, ...) {
	if (com.script) return 0;
	if (!layers || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);
	return undo_push_multi_layer(layers, layers, msg_buf);
}

int undo_save_flis_multi_layer_props(GSList *layers, const char *message, ...) {
	if (com.script) return 0;
	if (!layers || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);
	return undo_push_multi_layer(layers, NULL, msg_buf);
}

int undo_save_flis_multi_layer_mixed(GSList *layers, GSList *pixel_layers,
                                     const char *message, ...) {
	if (com.script) return 0;
	if (!layers || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);
	return undo_push_multi_layer(layers, pixel_layers, msg_buf);
}

/* Lightweight ICC-only undo entry.  Captures the current image's
 * profile + color_managed flag from com.uniq — no swap files, no
 * pixel data.  Used by the Assign / Convert / Remove ICC dialog
 * paths and by icc_auto_assign_or_convert.  Restore branch in
 * undo_restore re-installs the snapshot via the current_image_*
 * accessors. */
int undo_save_icc_state(const char *message, ...) {
	if (com.script) return 0;
	if (!single_image_is_loaded())
		return 1;
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);

	historic *h = flis_alloc_historic(msg_buf);
	h->icc_only        = TRUE;
	h->icc_was_managed = com.uniq ? com.uniq->color_managed : FALSE;
	h->icc_profile     = (com.uniq && com.uniq->icc_profile)
	                   ? copyICCProfile(com.uniq->icc_profile) : NULL;
	flis_push_historic(h);
	return 0;
}

int undo_save_processing_mask(fits *fit, const char *message, ...) {
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);
	historic *h = NULL;
	int rc = undo_prepare_processing_mask(fit, msg_buf, &h);
	if (!rc)
		undo_commit(h);
	return rc;
}

int undo_prepare_processing_mask(fits *fit, const char *msg_buf, historic **out) {
	*out = NULL;
	if (com.script) return 0;
	if (!fit || !single_image_is_loaded())
		return 1;

	historic *h = flis_alloc_historic(msg_buf);
	h->pmask_only  = TRUE;
	if (undo_prepared_add_processing_mask(h, fit)) {
		undo_free_item(h);
		return 1;
	}
	*out = h;
	return 0;
}

int undo_prepared_add_processing_mask(historic *h, fits *fit) {
	if (!h)
		return 0;
	/* Attribute the layer whose processing mask this is (mirrors the plain
	 * entry attribution in undo_push_to): without it a later undo restored
	 * the pmask into whatever fit was current by then, so undoing a routed
	 * mask op after a layer switch dressed the wrong layer in the old mask. */
	if (is_current_image_flis()) {
		flis_layer_t *lay = flis_layer_get_by_fit(fit);
		if (lay) {
			h->flis_layer_id = lay->item_id;
			h->pmask_item_id = lay->pmask_item_id;
		}
	}
	h->rx = fit->rx;
	h->ry = fit->ry;
	h->mask_bitpix = (fit->mask && fit->mask->data) ? fit->mask->bitpix : 0;
	record_keywords(&h->keywords, fit);
	/* Build the mask swap file via the fd path (same as undo_save_state).
	 * Mask-only entries are short-lived and rare, so the fd cost is fine. */
	int mfd = undo_build_mask_swapfile(fit);
	if (mfd == -2)  /* error (mfd == -1 means "no mask", which is fine) */
		return 1;
	h->mask_fd = mfd;
	return 0;
}

int undo_save_flis_layer_full(fits *fit_snapshot,
                              flis_layer_t *lay,
                              layermask_t *lmask_snapshot,
                              const flis_layer_props_t *props_snapshot,
                              const char *message, ...) {
	char msg_buf[FLEN_VALUE] = { 0 };
	FLIS_FORMAT_MESSAGE_INTO(msg_buf, message);
	historic *h = NULL;
	int rc = undo_prepare_flis_layer_full(fit_snapshot, lay, lmask_snapshot,
	                                      props_snapshot, msg_buf, &h);
	if (!rc)
		undo_commit(h);
	return rc;
}

static int full_layer_entry(fits *fit_snapshot, flis_layer_t *lay, layermask_t *lmask_snapshot,
                            const flis_layer_props_t *props_snapshot, const char *msg_buf,
                            nde_snap_role role, historic **out);

int undo_prepare_flis_layer_full(fits *fit_snapshot,
                                 flis_layer_t *lay,
                                 layermask_t *lmask_snapshot,
                                 const flis_layer_props_t *props_snapshot,
                                 const char *msg_buf, historic **out) {
	*out = NULL;
	if (com.script) return 0;
	if (!fit_snapshot || !lay || !props_snapshot
	    || !is_current_image_flis() || !single_image_is_loaded())
		return 1;
	return full_layer_entry(fit_snapshot, lay, lmask_snapshot, props_snapshot, msg_buf, NDE_SNAP_UNDO, out);
}

static int full_layer_entry(fits *fit_snapshot, flis_layer_t *lay, layermask_t *lmask_snapshot,
                            const flis_layer_props_t *props_snapshot, const char *msg_buf,
                            nde_snap_role role, historic **out) {
	historic *h = flis_alloc_historic(msg_buf);
	h->full_layer       = TRUE;
	h->flis_layer_id    = lay->item_id;
	h->flis_position_x  = lay->position_x;
	h->flis_position_y  = lay->position_y;
	h->rx = fit_snapshot->rx;
	h->ry = fit_snapshot->ry;
	h->nchans = fit_snapshot->naxes[2];
	h->type   = fit_snapshot->type;
	h->wcsdata = fit_snapshot->keywords.wcsdata;
	int s = -1;
	h->wcslib = wcs_deepcopy(fit_snapshot->keywords.wcslib, &s);
	record_keywords(&h->keywords, fit_snapshot);
	h->mask_bitpix  = (fit_snapshot->mask && fit_snapshot->mask->data)
	                  ? fit_snapshot->mask->bitpix : 0;

	/* Pixels via the snapshot store so undo_restore_plain can read them;
	 * pmask keeps the legacy fd path. */
	h->snap = undo_snap(fit_snapshot, lay->item_id, role);
	if (!h->snap) { undo_free_item(h); return 1; }
	int mfd = undo_build_mask_swapfile(fit_snapshot);
	if (mfd == -2) { undo_free_item(h); return 1; }
	h->mask_fd = mfd;

	h->pmask_item_id = lay->pmask_item_id;
	h->lmask_item_id = lay->lmask_item_id;
	h->lmask_active = props_snapshot->lmask_active;

	/* Layer mask snapshot (NULL filename means saved state had no mask) */
	if (lmask_snapshot) {
		if (undo_build_lmask_swapfile(lmask_snapshot, &h->lmask_filename,
		                              &h->lmask_w, &h->lmask_h, &h->lmask_bitpix)) {
			undo_free_item(h);
			return 1;
		}
	}

	/* Props snapshot */
	h->layer_props = g_memdup2(props_snapshot, sizeof(*props_snapshot));

	*out = h;
	return 0;
}

historic *undo_keep_state(fits *fit) {
	historic *h = NULL;
	flis_layer_t *lay = is_current_image_flis() ? flis_layer_get_by_fit(fit) : NULL;
	if (lay) {
		flis_layer_props_t props;
		snapshot_layer_props(lay, &props);
		if (full_layer_entry(fit, lay, lay->lmask, &props, NULL, NDE_SNAP_PIN, &h))
			return NULL;
	} else {
		h = build_state_entry(fit, NULL, FLIS_UNDO_LAYER_AUTO, NDE_SNAP_PIN);
	}
	if (h) {
		historic_record_icc(h, current_icc_profile(), current_image_color_managed());
		h->changes = UNDO_POSITION | UNDO_TINT | UNDO_LMASK_ACTIVE;
	}
	return h;
}

historic *undo_entry_from_state(const historic *kept, const char *label, gint64 step, gint64 record_id) {
	const int mask_fd = kept->mask_fd >= 0 ? dup(kept->mask_fd) : -1;
	if (kept->mask_fd >= 0 && mask_fd < 0)
		return NULL;
	historic *h = g_memdup2(kept, sizeof *kept);
	int status = -1;
	h->mask_fd = mask_fd;
	h->snap = nde_snap_ref(kept->snap);
	if (h->lmask_filename)
		g_atomic_rc_box_acquire(h->lmask_filename);
	h->wcslib = wcs_deepcopy(kept->wcslib, &status);
	h->icc_profile = copyICCProfile(kept->icc_profile);
	h->layer_props = g_memdup2(kept->layer_props, sizeof *kept->layer_props);
	undo_prepared_set_label(h, label);
	h->nde_script_step = step;
	h->nde_record_id = record_id;
	return h;
}

/* This runs in the GTK thread */
static gboolean show_state_put_back(gpointer p) {
	(void)p;
	if (!single_image_is_loaded())
		return FALSE;
	gui_iface.invalidate_histogram();
	fits *locked_fit = gfit;
	g_rw_lock_reader_lock(&locked_fit->rwlock);
	gui_iface.update_histogram();
	gui_iface.on_channel_count_changed();
	g_rw_lock_reader_unlock(&locked_fit->rwlock);
	refresh_annotations(TRUE);
	gui_iface.update_icc_status_icon(NULL, current_image_color_managed());
	gui_iface.reset_display_transform();
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	gui_iface.redraw_mask_idle(FALSE);
	gui_iface.update_mask_enable(gfit->mask_active);
	gui_iface.flis_gui_update();
	gui_iface.show_or_hide_mask_tab();
	return FALSE;
}

void undo_put_back(historic *h) {
	flis_layer_t *lay = h->flis_layer_id != FLIS_UNDO_LAYER_NONE && is_current_image_flis() ?
			flis_layer_get_by_id(h->flis_layer_id) : NULL;
	fits *fit = lay ? lay->fit : gfit;
	if (h->icc_recorded) {	/* the icon follows: that waits for the GTK thread */
		current_image_set_icc_profile(h->icc_profile ? copyICCProfile(h->icc_profile) : NULL);
		com.uniq->color_managed = h->icc_was_managed;
		h->icc_recorded = FALSE;
	}
	gui_iface.set_suppress_redraws(TRUE);
	gui_iface.drain_tile_workers();
	g_rw_lock_writer_lock(&fit->rwlock);
	if (undo_restore(fit, h))
		siril_log_error(_("The saved state could not be restored\n"));
	invalidate_stats_from_fit(fit);
	update_fits_header(fit);
	g_rw_lock_writer_unlock(&fit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	undo_free_item(h);
	siril_add_idle(show_state_put_back, NULL);
}

/* =====================================================================
 * flis_undo_purge_layer
 * =====================================================================
 *
 * Walk both stacks and remove any entry that addresses the layer being
 * deleted, so we never try to restore pixels into a layer that no longer
 * exists.  Compound entries are handled specially: if exactly one
 * sub-entry matches the deleted layer, we shrink the entry's array; if
 * every sub-entry matches, we remove the whole entry.
 *
 * Call BEFORE the layer is freed so item_id is still valid.
 * ===================================================================== */

static gboolean entry_addresses_layer(const historic *h, gint id) {
	if (h->flis_layer_id == id) return TRUE;
	if (h->lmask_layer_id == id || h->lmask_dest_layer_id == id) return TRUE;
	if (h->reorder_layer_a_id == id || h->reorder_layer_b_id == id) return TRUE;
	if (h->n_multi_entries > 0 && h->multi_entries) {
		for (guint i = 0; i < h->n_multi_entries; i++)
			if (h->multi_entries[i].flis_layer_id == id) return TRUE;
	}
	return FALSE;
}

/* For a compound entry that addresses @id, remove the matching sub-entries
 * in place.  Returns TRUE if the compound is now empty (caller should
 * remove the whole historic), FALSE if it still has surviving entries. */
static gboolean compact_compound(historic *h, gint id) {
	if (h->n_multi_entries == 0 || !h->multi_entries) return FALSE;
	guint dst = 0;
	for (guint src = 0; src < h->n_multi_entries; src++) {
		historic_layer_entry_t *e = &h->multi_entries[src];
		if (e->flis_layer_id == id) {
			free_layer_entry(e);
		} else {
			if (dst != src) h->multi_entries[dst] = *e;
			dst++;
		}
	}
	h->n_multi_entries = dst;
	return (dst == 0);
}

/* Drop @from and the undo entries older than it */
static void undo_forget_from(GList *from) {
	if (from->prev)
		from->prev->next = NULL;
	else
		com.uniq->undo_stack = NULL;
	from->prev = NULL;
	g_list_free_full(from, (GDestroyNotify) undo_free_item);
}

static void say_forgotten(void) {
	siril_log_message(_("Earlier steps depend on what was changed now: they can no longer be undone\n"));
}

static void purge_layer_from_stack(GList **stack, gint id) {
	GList *cur = *stack;
	while (cur) {
		GList *next = cur->next;
		historic *h = (historic *)cur->data;
		if (entry_addresses_layer(h, id)) {
			gboolean remove_whole = TRUE;
			if (h->n_multi_entries > 0)
				remove_whole = compact_compound(h, id);
			if (remove_whole) {
				*stack = g_list_delete_link(*stack, cur);
				undo_free_item(h);
			}
		}
		cur = next;
	}
}

void undo_forget_layer(gint item_id) {
	if (!com.uniq || item_id == FLIS_UNDO_LAYER_NONE)
		return;
	free_stack(&com.uniq->redo_stack);
	gboolean forgotten = FALSE;
	for (GList *l = com.uniq->undo_stack, *next; l; l = next) {
		historic *h = l->data;
		next = l->next;
		if (!entry_addresses_layer(h, item_id))
			continue;
		forgotten = TRUE;
		if (h->n_multi_entries > 0) {	/* the older ones do not fit without it */
			undo_forget_from(l);
			break;
		}
		com.uniq->undo_stack = g_list_delete_link(com.uniq->undo_stack, l);
		undo_free_item(h);
	}
	if (forgotten)
		say_forgotten();
	gui_iface.update_menu_state();
}

gboolean undo_moved_copy(gint64 link_id) {
	for (GList *l = undo_get_stack(REDO); l; l = l->next)
		if (((historic *)l->data)->moved_copies && ((historic *)l->data)->nde_next_id <= link_id)
			return TRUE;
	return FALSE;
}

void undo_forget_redo_of_layer(gint item_id) {
	gboolean forgotten = FALSE;
	for (GList *l = undo_get_stack(REDO), *next; l; l = next) {
		historic *h = l->data;
		next = l->next;
		if (!entry_addresses_layer(h, item_id))
			continue;
		forgotten = TRUE;
		const gboolean compound = h->n_multi_entries > 0;
		com.uniq->redo_stack = g_list_delete_link(com.uniq->redo_stack, l);
		undo_free_item(h);
		while (compound && next) {	/* those that were done later do not fit without it */
			GList *later = next;
			next = later->next;
			undo_free_item(later->data);
			com.uniq->redo_stack = g_list_delete_link(com.uniq->redo_stack, later);
		}
	}
	if (forgotten)
		siril_log_message(_("What was undone of this layer does not fit it any more: it cannot be done again\n"));
	gui_iface.update_menu_state();
}

gboolean undo_keep_lmask(const flis_layer_t *layer) {
	for (GList *l = layer->lmask ? undo_get_stack(UNDO) : NULL; l; l = l->next) {
		historic *h = l->data;
		if (!entry_addresses_layer(h, layer->item_id))
			continue;
		return !h->snap || h->full_layer || h->lmask_too || h->flis_layer_id != layer->item_id
			|| layer->lmask->w != h->rx || layer->lmask->h != h->ry || !add_lmask(h, layer);
	}
	return TRUE;
}

/* The place of the layer @id in @h moves with a change that stays when @h is undone */
static void shift_place(historic *h, gint id, gint dx, gint dy) {
	flis_layer_props_t *props = h->flis_layer_id == id ? h->layer_props : NULL;
	for (guint i = 0; !props && i < h->n_multi_entries; i++)
		if (h->multi_entries[i].flis_layer_id == id)
			props = h->multi_entries[i].layer_props;
	if (props) {
		props->position_x += dx;
		props->position_y += dy;
	}
}

void undo_layer_resized(flis_layer_t *layer, gint dx, gint dy) {
	if (!com.uniq)
		return;
	leave_redo();
	/* The mask it had when the last pixel entry was saved: the present one, or
	 * the one saved before the next change of it */
	historic *mask = NULL;
	gboolean forgotten = FALSE;
	for (GList *l = com.uniq->undo_stack, *next; l; l = next) {
		historic *h = l->data;
		next = l->next;
		if (!entry_addresses_layer(h, layer->item_id))
			continue;
		if (h->lmask_dest_layer_id != FLIS_UNDO_LAYER_NONE
		    || (h->lmask_layer_id != FLIS_UNDO_LAYER_NONE && h->lmask_layer_id != layer->item_id)) {
			undo_forget_from(l);
			forgotten = TRUE;
			break;
		}
		if (h->lmask_layer_id != FLIS_UNDO_LAYER_NONE || h->pmask_only) {
			/* the mask in it does not fit any more */
			com.uniq->undo_stack = g_list_delete_link(com.uniq->undo_stack, l);
			if (!h->pmask_only) {
				undo_discard(mask);
				mask = h;
			} else {
				undo_free_item(h);
			}
			forgotten = TRUE;
		} else if (puts_pixels_back(h, layer->item_id)) {
			for (guint i = 0; i < h->n_multi_entries; i++)	/* the place goes with the size */
				if (h->multi_entries[i].flis_layer_id == layer->item_id)
					h->multi_entries[i].with_place = TRUE;
			if (!h->snap || h->full_layer || h->lmask_too)
				break;
			if (!mask) {
				if (layer->lmask && layer->lmask->w == h->rx && layer->lmask->h == h->ry
				    && add_lmask(h, layer))
					siril_log_warning(_("The layer mask could not be saved, undo will not bring it back\n"));
			} else if (mask->lmask_w == h->rx && mask->lmask_h == h->ry) {
				h->lmask_filename = g_steal_pointer(&mask->lmask_filename);
				h->lmask_w = mask->lmask_w;
				h->lmask_h = mask->lmask_h;
				h->lmask_bitpix = mask->lmask_bitpix;
				h->lmask_item_id = mask->lmask_item_id;
				h->lmask_active = mask->lmask_active;
				h->lmask_too = TRUE;
				h->lmask_next_id = mask->nde_next_id;
			}
			break;
		} else {
			shift_place(h, layer->item_id, dx, dy);
		}
	}
	undo_discard(mask);
	if (forgotten)
		say_forgotten();
	gui_iface.update_menu_state();
}

void undo_forget_placement(void) {
	if (!com.uniq)
		return;
	free_stack(&com.uniq->redo_stack);
	for (GList *l = com.uniq->undo_stack; l; l = l->next) {
		const historic *h = l->data;
		if (h->full_layer || ((h->layer_props || h->n_multi_entries)
		                      && (!h->changes || (h->changes & (UNDO_POSITION | UNDO_CANVAS))))) {
			undo_forget_from(l);
			say_forgotten();
			break;
		}
	}
	gui_iface.update_menu_state();
}

void undo_forget_all(void) {
	if (is_undo_available())
		say_forgotten();
	undo_flush();
	gui_iface.update_menu_state();
}

void flis_undo_purge_layer(gint item_id) {
	if (item_id == FLIS_UNDO_LAYER_NONE || !com.uniq) return;
	purge_layer_from_stack(&com.uniq->undo_stack, item_id);
	purge_layer_from_stack(&com.uniq->redo_stack, item_id);
	gui_iface.update_menu_state();
}
