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

#ifndef IMAGE_FORMAT_FLIS_H
#define IMAGE_FORMAT_FLIS_H

#include <stdint.h>

#include <glib.h>

#include "core/siril.h"   /* fits, single, gfit, com, WORD, DATA_FLOAT etc. */

/* Forward decl for §4.3 worker-hook signatures.  Full definition in
 * core/processing.h; we don't include it here to avoid pulling in the
 * whole processing-thread surface for files that only need FLIS data
 * structures. */
struct generic_layer_args;
struct generic_img_args;
struct op_descriptor;

/* -----------------------------------------------------------------------
 * FLIS specification version written/expected by this implementation.
 * ----------------------------------------------------------------------- */
#define FLIS_VERSION_STRING  "1.0"
#define FLIS_THUMBNAIL_MAX   512   /* max pixels on longest side */

/* -----------------------------------------------------------------------
 * Blend modes - values are FLISBLND bitmask positions (Section 5).
 * ----------------------------------------------------------------------- */
typedef enum {
    FLIS_BLEND_NORMAL      = 1,
    FLIS_BLEND_MULTIPLY    = 2,
    FLIS_BLEND_SCREEN      = 4,
    FLIS_BLEND_OVERLAY     = 8,
    FLIS_BLEND_SOFT_LIGHT  = 16,
    FLIS_BLEND_HARD_LIGHT  = 32,
    FLIS_BLEND_COLOR_DODGE = 64,
    FLIS_BLEND_COLOR_BURN  = 128,
    FLIS_BLEND_DARKEN      = 256,
    FLIS_BLEND_LIGHTEN     = 512,
    FLIS_BLEND_DIFFERENCE  = 1024,
    FLIS_BLEND_EXCLUSION   = 2048,
    FLIS_BLEND_HUE         = 4096,
    FLIS_BLEND_SATURATION  = 8192,
    FLIS_BLEND_COLOR       = 16384,
    FLIS_BLEND_LUMINOSITY  = 32768,
    /* Luma/chroma ratio transfer — LRGB composition.
     * Colour direction from the source (top) layer, luminance from the
     * destination canvas.  Suitable for combining a narrowband colour layer
     * with a luminance layer: place the colour layer on top in this mode.
     * See FLIS spec Section 6.4 (mode name "LRGB_COLOR"). */
    FLIS_BLEND_CHROMA      = 65536,
    FLIS_BLEND_PASS_THROUGH = 131072,   /* Groups only: members composite directly at natural z-order */
} flis_blend_mode_t;

#define FLIS_BLND_ALL 262143  /* bitmask declaring all 18 modes supported */

/* -----------------------------------------------------------------------
 * Display-cache invalidation flags (stage 3.4).
 *
 * The display layer keeps two caches: the CPU float composite
 * (image_display.c) and the per-layer GdkTexture tile grid
 * (flis_gpu_compose.c).  Mutating ops in image_format_flis.c declare
 * what changed by passing one of these flags to
 * gui_iface.flis_display_invalidate(); the chokepoint translates the
 * declaration into the right cache-drop pattern.
 *
 *   FLIS_INV_LAYER_PIXELS  — pixel data, tint, or lmask of one layer
 *                            changed.  Drop that one layer's tile grid
 *                            and the CPU composite.  Item id required.
 *   FLIS_INV_LAYER_PROPS   — opacity/blend/visibility of one layer
 *                            changed.  No texture rebuild; CPU
 *                            composite needs re-walk.  Item id required.
 *   FLIS_INV_STACK         — layer order or membership changed.  No
 *                            texture rebuild (tile contents unchanged);
 *                            CPU composite needs re-walk.
 *   FLIS_INV_ALL           — catch-all; drop everything.
 *
 * Flags are bitwise OR-able though common use is a single flag.
 * Item-id-bearing flags read args->invalidate_item_id; STACK and ALL
 * ignore it. */
typedef enum {
    FLIS_INV_NONE         = 0,
    FLIS_INV_LAYER_PIXELS = 1 << 0,
    FLIS_INV_LAYER_PROPS  = 1 << 1,
    FLIS_INV_STACK        = 1 << 2,
    FLIS_INV_ALL          = 1 << 3,
} flis_invalidate_flags_t;

/* -----------------------------------------------------------------------
 * Tint colour for MONO layers composited into an RGB stack.
 * Components are normalised linear-light values [0.0, 1.0].
 * Default (no tint) is {1.0, 1.0, 1.0} — neutral broadcast.
 * Example: Hα red:       {1.0, 0.2, 0.1}
 *          Oiii blue-green: {0.2, 0.8, 1.0}
 * See FLIS spec Section 6.5 and LAYER_COLOR metadata key.
 * ----------------------------------------------------------------------- */
typedef struct {
    double r, g, b;
} flis_tint_t;

/* flis_layer_props_t — lightweight snapshot of all non-pixel layer properties.
 * Used by the undo mechanism for property-only undo states that require no
 * swap file.  See undo_save_flis_layer_props() in undo.c. */
typedef struct flis_layer_props_t {
    flis_blend_mode_t blend_mode;
    gfloat            opacity;
    gboolean          visible;
    gboolean          locked;
    gboolean          has_tint;
    flis_tint_t       tint;
    gboolean          lmask_active;
    gchar             name[33];   /* matches max-length in the UI */
    gint              position_x; /* display coordinates (0=left) */
    gint              position_y; /* display coordinates (0=top) */
    gint              layer_order; /* z-order key; restore must re-sort */
} flis_layer_props_t;

/* -----------------------------------------------------------------------
 * Per-group data.  Groups are organisational containers that hold a subset
 * of layers.  With the blend mode PASS_THROUGH the members blend at their natural
 * layer_order position in the stack, with the group's visibility and opacity
 * applied as modifiers.  With any other mode the group is composited on its own
 * and the result is blended (flis_compose.c).
 *
 * Ownership:
 *   name     — owned; free with g_free()
 *   created / modified — owned; NULL if unset; free with g_free()
 * ----------------------------------------------------------------------- */
typedef struct _flis_group_t {
    gint              item_id;    /* Stable ITEM_ID from FLIS_META; never reused  */
    gchar            *name;       /* User-visible name (≤32 chars for on-disk)    */
    gboolean          visible;    /* FALSE: all member layers skipped in composite */
    gfloat            opacity;    /* Multiplied with each member's effective opacity */
    flis_blend_mode_t blend_mode; /* FLIS_BLEND_PASS_THROUGH or FLIS_BLEND_NORMAL  */
    gboolean          collapsed;  /* UI only: list rows hidden when TRUE          */
    gchar            *created;    /* ISO 8601 or NULL                             */
    gchar            *modified;   /* ISO 8601 or NULL                             */
    /* §6.3 forward-compat — see comment on flis_layer_t::unknown_metadata. */
    gchar            *unknown_metadata;
} flis_group_t;

/* Lightweight snapshot of non-pixel group properties for undo. */
typedef struct flis_group_props_t {
    gboolean visible;
    gfloat   opacity;
    gboolean collapsed;
    gchar    name[33];
} flis_group_props_t;

/* -----------------------------------------------------------------------
 * Layer mask — lightweight structure for a greyscale opacity or processing
 * mask.  Does not carry FITS headers or science metadata; just the pixel
 * array and its geometry.
 *
 * bitpix: element size in bits, 8 (the default), 16 or 32.  A layer mask is
 *         stored with it; the MASK of a file is always 32-bit float.
 * data:   row-major, bottom-to-top (FITS convention) pixel array.
 *         For bitpix=8  the element type is uint8_t.
 *         For bitpix=16 the element type is uint16_t.
 *         For bitpix=32 the element type is float.
 * ----------------------------------------------------------------------- */
typedef struct _layermask_t {
    size_t   w;
    size_t   h;
    uint8_t  bitpix;   /* 8, 16 or 32 */
    void    *data;
} layermask_t;

/* -----------------------------------------------------------------------
 * Per-layer data.  The GSList in single carries flis_layer_t* entries
 * sorted ascending by layer_order.
 *
 * Ownership:
 *   fit        — owned; free with clearfits() then g_free() / free()
 *   lmask      — owned; NULL if no layer mask; free with layermask_free()
 *   Processing mask lives inside fit->mask (existing mechanism).
 *   layer_name — owned; free with g_free()
 *   created / modified — owned; NULL if unset; free with g_free()
 * ----------------------------------------------------------------------- */
typedef struct _flis_layer_t {
    /* Identity and ordering */
    gint              item_id;       /* Stable ITEM_ID from FLIS_META;
                                        never reused within a file.      */
    gint              layer_order;   /* Stacking z-order (ascending;
                                        higher = rendered on top).        */
    gchar            *layer_name;    /* User-visible name (≤32 chars for
                                        on-disk storage).                 */

    /* Image and mask data */
    fits             *fit;           /* Layer pixel data.  gfit == this->fit
                                        for the active layer.             */
    layermask_t      *lmask;         /* Layer mask (FLIS LMASK type):
                                        greyscale, same spatial size as
                                        fit.  NULL if not present.        */
    gboolean          lmask_active;  /* TRUE: layer mask participates in
                                        compositing (default TRUE when
                                        mask is created).                 */
    /* Processing mask (FLIS MASK type) lives in fit->mask — unchanged.  */

    /* Mask item ids.  A mask is an ITEM in its own right on disk: it has a
       FLIS_META row with its own ITEM_ID, and the nondestructive history
       needs that id to name it (a "mask from stars" record targets the
       mask, not the layer).  Allocated lazily from next_item_id by
       flis_layer_lmask_id() / flis_layer_pmask_id(); 0 = not yet
       allocated.  Cleared when the mask slot is emptied — a new mask is a
       new item — and preserved when one mask replaces another, since the
       slot's identity, and therefore its history, carries on.            */
    gint              lmask_item_id;
    gint              pmask_item_id;

    /* Compositing parameters */
    flis_blend_mode_t blend_mode;    /* How this layer blends into the
                                        composite below it.               */
    gfloat            opacity;       /* 0.0 (transparent) – 1.0 (opaque)*/
    gboolean          visible;       /* FALSE: layer skipped in composite*/

    /* Mono-to-RGB tinting (FLIS Section 6.5 / LAYER_COLOR metadata key) */
    gboolean          has_tint;      /* TRUE: layer_tint overrides neutral
                                        broadcast.  Only meaningful when
                                        fit->naxes[2] == 1.              */
    flis_tint_t       layer_tint;    /* Tint applied to mono pixel value
                                        before RGB compositing.          */

    /* The compositing state this layer had when it joined the document
     * with no history describing it — loaded from a file, or duplicated.
     * The edit history folds a layer's blend / opacity / visibility / tint
     * forward from a starting state; for such a layer that state is this
     * one, not the new-layer defaults (nde_compositing.h).  Runtime only. */
    gboolean          comp_base_valid;
    flis_blend_mode_t comp_base_blend;
    gfloat            comp_base_opacity;
    gboolean          comp_base_visible;
    gboolean          comp_base_tinted;
    flis_tint_t       comp_base_tint;

    /* Where the layer is on the canvas, in display coordinates */
    gint              position_x;    /* X offset relative to canvas.     */
    gint              position_y;    /* Y offset relative to canvas.     */

    /* Provenance and lock state */
    gchar            *created;       /* ISO 8601 creation timestamp or NULL */
    gchar            *modified;      /* ISO 8601 modification timestamp or NULL */
    gboolean          locked;        /* TRUE: layer locked against edits  */
    gint              group_id;      /* item_id of owning flis_group_t; 0 = ungrouped */

    /* §6.3 forward-compat: METADATA key=value pairs this build does not
     * recognise are preserved here on load and re-emitted on save so a
     * future Siril version's layer fields survive a round-trip through
     * this build.  Format: "k=v;k=v;..." (no trailing separator;
     * NULL when there are no unknown pairs).  Owned; free with g_free. */
    gchar            *unknown_metadata;
} flis_layer_t;

/* -----------------------------------------------------------------------
 * Public API
 * ----------------------------------------------------------------------- */

/**
 * load_flis:
 * @filename: path to the FLIS file to open.
 *
 * Reads a FLIS file and populates com.uniq with the layer stack.
 * On success, com.uniq->layers is populated, com.uniq->active_layer is set
 * to the index of the base layer (lowest layer_order), com.uniq->fit and
 * gfit point to the base layer's fits*, and com.uniq->chans reflects its
 * channel count.
 *
 * Returns: 0 on success, non-zero on error.
 */
int load_flis(const gchar *filename);

/**
 * is_flis_file:
 * @filename: path to probe (must already resolve to an existing file).
 *
 * Returns TRUE when the primary HDU carries the FLIS=T marker and the file
 * has the table of the layers.  Cheap header-only probe used by the open path to route FLIS files to the
 * gfit-targeting loader instead of the threaded private-fits decode worker.
 */
gboolean is_flis_file(const gchar *filename);

/* The same for an opened file, at its primary HDU, where it is left.  The
 * keyword FLIS alone is not enough: programs copy it into the plain images that
 * they make from a FLIS.  There must also be the table of the layers. */
gboolean flis_fptr_is_flis(fitsfile *fptr);
/* Whether the pixels of the layer were read from a file whose compression changes them */
gboolean flis_layer_was_lossy(int item_id);

/**
 * save_flis:
 * @filename: output path, used verbatim.  A FLIS is a FITS file and
 *            carries a FITS extension; flis_save_document() adds it.
 *
 * Writes all layers in com.uniq->layers to a new FLIS file.
 * The composite thumbnail in HDU 0 is the visible layers on the canvas, reduced.
 * Compression follows the same CFITSIO settings as standard FITS saves.
 *
 * Returns: 0 on success, non-zero on error.
 */
int save_flis(const gchar *filename);

/**
 * flis_layer_new:
 * @fit:  Pixel data.  Ownership is transferred to the new layer.
 * @name: Human-readable layer name; copied internally.
 *
 * Allocates a flis_layer_t with sensible defaults (Normal blend, fully
 * opaque, visible, no masks, no tint, position 0,0).
 * The caller must assign item_id and layer_order explicitly.
 *
 * Returns: heap-allocated flis_layer_t*, or NULL on allocation failure.
 */
flis_layer_t *flis_layer_new(fits *fit, const gchar *name);

/**
 * flis_layer_free:
 * @layer: layer to free.  May be NULL (no-op).
 *
 * Frees the flis_layer_t and all owned resources:
 *   fit (via flis_retire_fits), lmask (via layermask_free),
 *   layer_name, created, modified.
 * Does NOT close the FITS file descriptor — that must be done before
 * handing the fit to this layer, or by the caller beforehand.
 *
 * The layer struct is gone when this returns, but its PIXELS are not
 * necessarily released yet: see flis_retire_fits().  Callers must not assume
 * the memory is back before the next main-loop iteration.
 */
void flis_layer_free(flis_layer_t *layer);

/**
 * flis_retire_fits:
 * @f: fits to release.  May be NULL (no-op).
 *
 * Releases a fits that the display may still be reading.  A tile worker
 * latches gfit and fills from the fits it latched, so a layer's pixels can be
 * live on a worker thread after the layer is dropped; freeing them inline is a
 * use-after-free.  The pool cannot be drained at that point either — the
 * callers hold the FLIS stack writer lock, under which gui.cairo_mutex is
 * forbidden — so the fits is queued and freed from a main thread idle that
 * drains the pool first.
 *
 * Takes ownership.  Frees inline when headless (no pool, no main loop).
 * Refuses to retire the fits gfit currently points at: that would leave the
 * global dangling, so the buffer is leaked and the bug logged instead.
 */
void flis_retire_fits(fits *f);

/**
 * flis_flush_retired_fits:
 *
 * Releases anything still on the retirement queue, draining the tile pool
 * first exactly as the idle would.  For shutdown: call it after the main loop
 * has returned, when no further idle can run and a queued batch would
 * otherwise be leaked at exit.  No-op when the queue is empty, which is always
 * the case in the CLI and in unit tests — they free inline and never queue.
 */
void flis_flush_retired_fits(void);

/**
 * layermask_free:
 * @mask: mask to free.  May be NULL (no-op).
 */
void layermask_free(layermask_t *mask);
/* Free @mask on the GTK main thread (immediately when already there or
 * headless).  Use instead of layermask_free whenever the free happens on
 * a worker thread and the mask may be the active layer's lmask —
 * redraw_mask_idle reads that on the main thread without the stack lock
 * (see the M-F12 comment in image_format_flis.c). */
void layermask_free_deferred(layermask_t *mask);

/**
 * flis_get_displayed_mask:
 *
 * Fills @out_mask with the mask source currently selected by the FLIS
 * panel's mask-view radio (§4.2): gfit's processing mask (default) or
 * the active layer's lmask wrapped as a mask_t (bitpix + data; the
 * caller uses gfit->rx / gfit->ry for dimensions — which match the
 * lmask's w/h by the data model's set_lmask invariant).
 *
 * Returns TRUE when @out_mask is populated with a usable source, FALSE
 * when the panel selection has no data behind it (e.g. user picked
 * Layer but the active layer has no lmask) — display callers should
 * then skip mask rendering for this frame.
 *
 * Safe to call from any thread; reads are atomic with respect to the
 * underlying enum field.
 */
struct _mask_t;
gboolean flis_get_displayed_mask(struct _mask_t *out_mask);

/**
 * layermask_clone:
 * Deep-copy a layer mask (pixel data and metadata).  Returns NULL if @src
 * is NULL or allocation fails.  The result is independently owned and must
 * be freed by the caller with layermask_free().
 */
layermask_t *layermask_clone(const layermask_t *src);

/**
 * flis_layer_capture_props:
 * Snapshot every non-pixel property of @layer into @out.  Used to record
 * the pre-op state for undo entries that need a full property baseline.
 * No allocation; @out must point to valid storage.
 */
void flis_layer_capture_props(const flis_layer_t *layer,
                              flis_layer_props_t *out);

/**
 * flis_free_layers:
 * @uniq: the single struct whose layers list is to be freed.
 *
 * Frees every flis_layer_t in uniq->layers and sets the list to NULL.
 * Also clears uniq->fit and uniq->chans.  Does not free uniq itself.
 */
void flis_free_layers(single *uniq);

/**
 * uniq_set_active_layer:
 * @uniq:  the single struct to update.
 * @index: 0-based index into uniq->layers.
 *
 * Updates uniq->active_layer, uniq->fit, uniq->chans, and gfit to
 * reflect the newly active layer.  Safe to call whenever the active
 * layer changes (e.g., user switches layer in the UI).
 */
void uniq_set_active_layer(single *uniq, gint index);
/* Why another layer cannot be selected now: a processing dialog is open, whose
 * preview and Apply are about the active layer, or an operation runs.  NULL if it can. */
const char *flis_layer_change_refused(void);
/* Preview/ROI-coherent variant for user-driven switches (panel, command);
 * see the implementation comment.  Not callable from worker hooks.  Returns NULL, or
 * why it was refused. */
const char *flis_switch_active_layer_gui(gint index);
/* TRUE while flis_switch_active_layer_gui is retargeting gfit.  Checked by
 * the generic_image_worker swap point (with gfit identity) so a result
 * computed against the outgoing layer is never installed mid-switch. */
gboolean flis_gfit_retarget_in_progress(void);

/* -----------------------------------------------------------------------
 * COORDINATE MODEL (the single source of truth — new code must use the
 * helpers below instead of open-coding offset arithmetic):
 *
 *   DISPLAY coordinates — origin at the canvas top-left, y increasing
 *     downward, extent flis_canvas_rx()/ry().  Everything the user sees
 *     and every mouse interaction lives here: com.selection,
 *     gui.roi.selection, mouse zoomed/evpos, layer position_x/y.
 *     For non-FLIS images the canvas extent IS gfit's extent.
 *
 *   LAYER-LOCAL display coordinates — origin at the active layer's
 *     top-left (display minus position_x/y), same orientation.  Required
 *     for any access to gfit's pixel/mask buffers, since gfit is the
 *     active layer, which may be smaller than and/or offset on the
 *     canvas.
 *
 *   FITS storage is bottom-up; the y-flip (ry - 1 - y) happens only at
 *     the final buffer-index computation, never in coordinate logic.
 *
 * The helpers are lock-free reads of the active layer's offset; callers
 * are main-thread interaction paths (mutating jobs are serialised by the
 * single processing slot, so a torn offset read is not a practical
 * hazard — worst case one stale motion event).
 * ----------------------------------------------------------------------- */

/* Active layer's display offset; (0,0) for non-FLIS or no layers. */
void flis_active_layer_offset(gint *ox, gint *oy);

/* Translate a display point to active-layer-local coords.  Returns TRUE
 * iff the point lies on the layer; *out (optional) receives the
 * layer-local point either way.  Identity + gfit bounds for non-FLIS. */
gboolean flis_display_to_active_layer_pt(pointi disp, pointi *out);

/* Translate a display rect to active-layer-local coords.
 * partial = TRUE : clip to the layer; returns TRUE iff a non-empty
 *                  intersection remains (*out = the clipped rect).
 * partial = FALSE: returns TRUE only when fully contained.
 * Identity + gfit bounds for non-FLIS. */
gboolean flis_display_to_active_layer_rect(const rectangle *disp,
                                           rectangle *out,
                                           gboolean partial);

/* The area for a command or tool that works on the active layer and takes its
 * area from the selection.  The selection is on the canvas, and @area is the
 * part of it that is on the layer, in coordinates of the layer.  All of them
 * must use this, so that the rules are the same everywhere:
 *  - SELECTION_NONE: nothing is selected, @area is the whole layer;
 *  - SELECTION_ON_LAYER: @area is a part of the layer, or all of it.  If the
 *    selection goes beyond the layer a message tells which part is used;
 *  - SELECTION_OFF_LAYER: no part of it is on the layer.  This is an error,
 *    already logged: the caller must not do anything, above all not work on
 *    the whole layer instead.
 * Never changes the selection.  Without layers @area is the selection, which
 * has to be in the image entirely.  For a display that is updated all the time
 * flis_display_to_active_layer_rect() does the same without messages. */
typedef enum {
    SELECTION_NONE,
    SELECTION_ON_LAYER,
    SELECTION_OFF_LAYER
} flis_selection_part;
flis_selection_part flis_selection_on_active_layer(rectangle *area);

/* The same for an area on the canvas that is not the selection now, such as
 * that in the fields of a dialog. */
flis_selection_part flis_area_on_active_layer(const rectangle *canvas_area, rectangle *area);

/* The other way: the area on the canvas to select for an area of the active layer
 * that is inside it.  A layer can go on beyond the canvas, the selection cannot:
 * it is clipped, with a message, or refused with one (FALSE) if nothing is left. */
gboolean flis_active_layer_to_canvas_rect(const rectangle *layer_area, rectangle *canvas);

/* To be called as well by operations that change or remove the pixels of the
 * selection: warns if the selection ends at an edge of the canvas, as 'select
 * all' does, and the active layer goes on beyond it.  That part would show the
 * difference when the layer is moved. */
void flis_warn_hidden_part(void);

/* The part of the canvas that pixels of the size @w x @h with their corner at
 * (@x, @y) cover.  FALSE, and @area unchanged, if they are outside of it. */
gboolean flis_visible_part(gint x, gint y, gint w, gint h, rectangle *area);

/* The same for the active layer: what Siril selects when it selects the image on
 * its own.  The whole canvas when the layer is outside of it. */
void flis_active_layer_on_canvas(rectangle *area);

/* -----------------------------------------------------------------------
 * Layer lookup helpers
 * ----------------------------------------------------------------------- */

void flis_sort_layer_stack(void);

/**
 * flis_active_layer:
 *
 * Returns the flis_layer_t* for the currently active layer in com.uniq,
 * or NULL if no layers are loaded.
 */
flis_layer_t *flis_active_layer(void);

/**
 * flis_active_layer_fit:
 *
 * Returns the fits* for the currently active FLIS layer, or NULL.
 * Normally the same as gfit, which points elsewhere while an edit of the history
 * borrows the display.
 */
fits *flis_active_layer_fit(void);


/**
 * flis_composite_naxes2:
 *
 * Returns the number of colour channels of the FLIS display composite.
 * The composite is always built as an RGB image (3 channels) regardless of
 * whether the individual layers are mono.  For non-FLIS images, returns
 * gfit->naxes[2].
 *
 * Use this instead of profiled->naxes[2] / gfit->naxes[2] when you need
 * the effective channel count for ICC profile channel-compatibility checks.
 */
guint flis_composite_naxes2(void);

/**
 * flis_composite_is_chromatic:
 *
 * Returns TRUE if the FLIS composite has chromatic content — i.e. it is
 * not equivalent to a mono image with three identical channels.  TRUE
 * when ANY layer is RGB (naxes[2] >= 3) OR any mono layer carries a
 * non-greyscale LAYER_COLOR tint (R != G or G != B).  Returns FALSE
 * when no FLIS is loaded.
 *
 * Use this where the GUI needs to decide between mono-style controls
 * (single channel histogram, RED_VPORT tab) and RGB-style controls
 * (per-channel histograms, RGB_VPORT tab) for a FLIS image.  Reading
 * gfit->naxes[2] alone gives the wrong answer for a mono-base FLIS
 * with a tinted mono top layer — the displayed composite is chromatic
 * even though the active layer (gfit) is mono.
 */
gboolean flis_composite_is_chromatic(void);

/**
 * flis_convert_layers_icc:
 * @layers: list of flis_layer_t, those of the document or copies of them
 * @old_profile: the ICC profile currently assigned to the FLIS image
 * @new_profile:  the target ICC profile
 * @intent, @flags: for lcms2
 *
 * Converts the pixel data of @layers from @old_profile to @new_profile.  FALSE:
 * lcms2 cannot do that.
 *
 * - RGB layers (naxes[2] >= 3) are transformed directly in-place.
 * - Mono layers (naxes[2] == 1) are broadcast to three equal RGB planes,
 *   transformed, then collapsed back to a single luminance-weighted channel
 *   (Rec. 709 coefficients: 0.2126 R + 0.7152 G + 0.0722 B).
 *
 * After the call the base layer carries @new_profile; non-base layers retain
 * icc_profile=NULL / color_managed=FALSE per the FLIS invariant.
 */
gboolean flis_convert_layers_icc(GSList *layers, cmsHPROFILE old_profile, cmsHPROFILE new_profile,
                                 cmsUInt32Number intent, cmsUInt32Number flags);

/**
 * flis_update_layer_offset_after_crop:
 * @sel_x: x coordinate of the crop selection top-left (canvas pixels)
 * @sel_y: y coordinate of the crop selection top-left (canvas pixels)
 *
 * Updates FLIS layer offsets after a crop has been applied to gfit.
 * Call this immediately after the crop operation, passing the selection
 * origin that was in effect before the crop (i.e. com.selection.x/y).
 *
 * - Base layer cropped: all other layers' position_x/y are reduced by
 *   (sel_x, sel_y) so they remain correctly placed on the new canvas.
 * - Non-base layer cropped: that layer's position_x/y is set to (sel_x, sel_y).
 *
 * Invalidates the composite. No-op if no FLIS is loaded.
 */
void flis_update_layer_offset_after_crop(gint sel_x, gint sel_y);

/**
 * flis_update_layer_offset_after_resize:
 * @old_rx: canvas width before resize
 * @old_ry: canvas height before resize
 * @new_rx: canvas width after resize
 * @new_ry: canvas height after resize
 *
 * Updates FLIS layer offsets after a resize has been applied to gfit.
 *
 * - Base layer resized: all non-base layers' centres are scaled proportionally.
 * - Non-base layer resized: that layer's centre on the canvas is preserved.
 *
 * Invalidates the composite. No-op if no FLIS is loaded.
 */
void flis_update_layer_offset_after_resize(gint old_rx, gint old_ry,
                                           gint new_rx, gint new_ry);

/**
 * flis_update_layer_offset_after_rotate:
 * @old_rx: canvas width before rotation
 * @old_ry: canvas height before rotation
 * @new_rx: canvas width after rotation
 * @new_ry: canvas height after rotation
 * @angle:  rotation angle in degrees (positive = CCW in Siril convention)
 *
 * Updates FLIS layer offsets after a rotation has been applied to gfit.
 *
 * - Base layer rotated: all non-base layers' centres are rotated by the same
 *   angle around the canvas centre and mapped into the new canvas.
 * - Non-base layer rotated: that layer's centre on the canvas is preserved.
 *
 * Invalidates the composite. No-op if no FLIS is loaded.
 */
void flis_update_layer_offset_after_rotate(gint old_rx, gint old_ry,
                                           gint new_rx, gint new_ry,
                                           double angle);

/**
 * flis_update_all_layer_offsets_after_rotate:
 *
 * Group-rotation variant of flis_update_layer_offset_after_rotate.  Always
 * applies the "base layer rotated" logic: every non-base layer's canvas centre
 * is rotated by @angle around the old canvas centre and mapped onto the new
 * canvas.  Use this when a whole layer group has been rotated (the group node
 * is the "active layer", not the base layer).
 */
void flis_update_all_layer_offsets_after_rotate(gint old_rx, gint old_ry,
                                                gint new_rx, gint new_ry,
                                                double angle);

/**
 * flis_update_layer_offset_after_mirrorx / _mirrory:
 *
 * Called after a SINGLE LAYER's pixels were mirrored in place (the
 * per-layer geometry hooks).  Mirroring a layer's own pixels does not
 * move its centre, so no position change is needed — these helpers just
 * invalidate the composite so the next redraw picks up the new pixel
 * data.  Use flis_canvas_mirrorx / _mirrory for canvas-scoped mirroring
 * that flips every layer's position too.  No-op if no FLIS is loaded.
 */
void flis_update_layer_offset_after_mirrorx(void);
void flis_update_layer_offset_after_mirrory(void);

/* ---- pure offset arithmetic (graph step 5) -----------------------------
 * The helpers above move the LIVE active layer.  The NDE replay runs the same
 * operations on a private fits and has to evolve a CARRIED offset instead —
 * a layer's replay value is pixels plus its position, not pixels alone.  Both
 * paths share the arithmetic here so they cannot drift apart.
 *
 * Mirroring needs no counterpart: flipping a layer's own pixels does not move
 * its centre, which is why the live mirror helpers only invalidate. */

/** A crop moves the layer to the selection origin (canvas coords). */
void flis_layer_offset_after_crop(gint *pos_x, gint *pos_y, gint sel_x, gint sel_y);

/** A resize or a rotation keeps the layer's centre where it was.  Both live
 *  helpers reduce to this; they are separate names for a shared rule. */
void flis_layer_offset_recentre(gint *pos_x, gint *pos_y,
                                gint old_rx, gint old_ry,
                                gint new_rx, gint new_ry);

/**
 * flis_canvas_rx / flis_canvas_ry:
 *
 * Return the canvas width / height — a document property of the loaded
 * FLIS, independent of any layer (§7).  For non-FLIS images these
 * simply return gfit->rx / gfit->ry, so callers can use them
 * unconditionally.
 */
guint flis_canvas_rx(void);
guint flis_canvas_ry(void);

/* ---------------------------------------------------------------------
 * §7 canvas-scoped operations.  Each acts on com.uniq->canvas_w/h AND
 * on every layer's position_x/y so layers track the canvas change.
 * Layer pixel data is NOT modified — these are document-geometry ops,
 * not per-layer geometry ops.  All return 0 on success, non-zero on
 * failure (logged).
 * --------------------------------------------------------------------- */

/**
 * flis_canvas_resize:
 * @new_w / @new_h: new canvas dimensions in pixels (must be > 0).
 * @dx / @dy:      shift applied to every layer's position so they
 *                 track the new canvas origin (e.g. when growing the
 *                 canvas to the left, dx > 0 keeps layers visually in
 *                 place).
 */
int flis_canvas_resize(guint new_w, guint new_h, gint dx, gint dy);

/**
 * flis_canvas_fit_to_layers:
 * @include_invisible: when TRUE, hidden layers are also considered for
 *                     the bounding box.
 *
 * Computes the bounding box of every (optionally visible-only) layer
 * and resizes the canvas to match it, shifting all layers so the bbox
 * sits at (0, 0).  Useful for "shrink wrap to content" or to expose
 * layer pixels that currently extend beyond the canvas.
 */
int flis_canvas_fit_to_layers(gboolean include_invisible);

/**
 * flis_canvas_crop:
 * @area:        the part of the canvas to keep, in canvas coordinates.
 * @crop_layers: FALSE only sets the canvas to @area: pixels beyond it are
 *               kept, off the canvas.  TRUE crops every layer to it as well,
 *               with its masks and plate solution.  A layer entirely outside
 *               is left whole.
 *
 * Unlike the operations above, this one saves its own undo entry (one for the
 * whole document) and takes the locks it needs: call it with none held.
 */
int flis_canvas_crop(const rectangle *area, gboolean crop_layers);

/* What flis_canvas_rotate() does to the size of the canvas and to the position
 * of a layer, also for the replay of the history. */
void flis_canvas_turned_size(double angle, gint *w, gint *h);
void flis_canvas_turned_position(double angle, gint old_w, gint old_h, gint new_w, gint new_h,
                                 double cx, double cy, guint rx, guint ry, gint *x, gint *y);

/**
 * flis_canvas_rotate_layers:
 * @angle: degrees, clockwise.
 * @first: (out): first history record of the operation, 0 if none.
 * @last: (out): last one.
 *
 * Rotate the pixels and the position of all layers around the centre of the
 * canvas, whose size does not change.  The caller saves the undo entry, with
 * pixels, and holds the stack writer lock.  All layers are calculated before the
 * first one is changed: if it fails, nothing has changed.
 */
int flis_canvas_rotate_layers(double angle, gint64 *first, gint64 *last);

/** The same, and the canvas gets the size of the turned one */
int flis_canvas_rotate_with_layers(double angle, gint64 *first, gint64 *last);

/** flis_layer_remove() and flis_layer_duplicate() for a request of the user:
 *  with the step in the history, and refused where a history edit needs the layer */
int flis_layer_remove_recorded(flis_layer_t *layer);
flis_layer_t *flis_layer_duplicate_recorded(const flis_layer_t *src);

/** The same, but the duplicate is linked to @src: it is made again when a step
 *  of @src from before the duplication changes (nde_duplicate.h). */
flis_layer_t *flis_layer_duplicate_linked(const flis_layer_t *src);

/** Separate a linked duplicate from its source; its pixels stay.  Not
 *  reversible.  0 if it is done, 1 with a message if @layer is not linked. */
int flis_layer_unlink(flis_layer_t *layer);

/**
 * flis_canvas_prepare_undo, flis_canvas_conclude_undo:
 *
 * The undo entry of an operation that changes the size of the canvas or the
 * places of the layers on it, but no pixels.  Prepare it before and conclude it
 * with what the operation returned; the former returns non-zero if it could not
 * be saved.
 */
int flis_canvas_prepare_undo(const char *label, historic **undo);
void flis_canvas_conclude_undo(historic *undo, int ret);

/**
 * flis_canvas_rotate:
 * @angle: rotation angle in degrees (positive = CCW in Siril convention).
 *
 * Rotates the canvas about its centre.  Updates canvas_w/h to the
 * bounding box of the rotated canvas and rotates every layer's centre
 * around the old canvas centre, mapping it into the new canvas.  Layer
 * pixel data is not rotated; rotate each layer's fit separately if
 * full document rotation is desired.
 */
int flis_canvas_rotate(double angle);

/**
 * flis_canvas_mirrorx / flis_canvas_mirrory:
 *
 * Flip the canvas about the horizontal / vertical axis.  Updates
 * every layer's position so its centre reflects across the axis.
 * Layer pixel data is not flipped.
 */
int flis_canvas_mirrorx(void);
int flis_canvas_mirrory(void);

/**
 * flis_canvas_to_pixel_index:
 * @cx:        x coordinate in canvas display space (0 = left)
 * @cy_disp:   y coordinate in canvas display space (0 = top)
 * @canvas_ry: canvas height (pass flis_canvas_ry())
 * @out_idx:   receives the flat array index within gfit->pdata / gfit->fpdata
 *
 * Converts a canvas display coordinate to a pixel array index inside the
 * active layer (gfit).  For non-FLIS images, or when the base layer is
 * active, this is the standard formula rx*(ry-1-cy)+cx.  For an offset
 * non-base layer the layer-local coordinates are computed first.
 *
 * Returns TRUE if (cx, cy_disp) falls within the active layer's bounds and
 * *out_idx has been written.  Returns FALSE if the point is outside the
 * layer (the cursor is over the canvas but not over this layer's pixels).
 */
gboolean flis_canvas_to_pixel_index(gint cx, gint cy_disp, guint canvas_ry,
                                    size_t *out_idx);

/**
 * flis_promote_from_gfit:
 * @name: name for the base layer, or NULL to use "Background".
 *
 * Converts the currently loaded plain FITS image (com.uniq->layers == NULL)
 * into a single-layer FLIS in memory by wrapping gfit as the base layer.
 * After this call is_current_image_flis() returns TRUE and additional
 * layers can be added with flis_layer_add().
 *
 * gfit must be heap-allocated (i.e. obtained via malloc/calloc, not a
 * reference to a static struct) because flis_layer_free() will free it
 * when the layer is destroyed.
 *
 * Returns: 0 on success, non-zero on error.
 */
int flis_promote_from_gfit(const gchar *name);

/**
 * flis_layer_get_by_id:
 * @item_id: the stable ITEM_ID to look up.
 *
 * Returns the flis_layer_t* with the given item_id, or NULL if not found.
 */
flis_layer_t *flis_layer_get_by_id(gint item_id);
flis_layer_t *flis_layer_get_by_name(const gchar *name);
flis_layer_t *flis_layer_get_by_fit(const fits *fit);

/* ---- item ids for masks -------------------------------------------------
 * Masks are FLIS items with their own FLIS_META row, and the nondestructive
 * history addresses them by item id like any other target.  The ids used to
 * be synthesised at write time as layer_id + 10000 (LMASK) / + 20000 (MASK),
 * which is a convention rather than an allocation: it collides once layer
 * ids reach 10000, and it gives a runtime mask no identity at all.  They are
 * now allocated from the same next_item_id counter as layers and groups, and
 * round-trip through the file.
 *
 * Legacy files are recognised on load (an id exactly parent + 10000/20000 is
 * taken as unallocated) and renumbered on their next save, which keeps the
 * id space compact instead of jumping past 20000.
 */

/** The mask's item id, allocating one on first call.  0 when the layer has
 *  no mask in that slot, or when there is no document to allocate from. */
gint flis_layer_lmask_id(flis_layer_t *layer);
gint flis_layer_pmask_id(flis_layer_t *layer);

typedef enum {
	FLIS_ITEM_NONE = 0,
	FLIS_ITEM_LAYER,
	FLIS_ITEM_GROUP,
	FLIS_ITEM_LMASK,   /* owner->lmask */
	FLIS_ITEM_MASK,    /* owner->fit->mask */
} flis_item_kind;

/**
 * flis_item_lookup:
 * @item_id: any FLIS item id — layer, group, layer mask or processing mask.
 * @owner_out: (out) (nullable): for the two mask kinds, the layer that owns
 *             the mask; for a layer, the layer itself; NULL otherwise.
 *
 * Resolves an id to what it names.  Only ids already allocated are found:
 * this is a lookup, never an allocation.
 */
flis_item_kind flis_item_lookup(gint item_id, flis_layer_t **owner_out);

/**
 * flis_layer_get_index:
 * @layer: layer pointer to locate.
 *
 * Returns the 0-based index of @layer in com.uniq->layers, or -1 if not
 * found.
 */
gint flis_layer_get_index(const flis_layer_t *layer);

/**
 * flis_layer_count:
 *
 * Returns the number of layers in com.uniq->layers, or 0 if com.uniq is
 * NULL.
 */
gint flis_layer_count(void);

/**
 * flis_document_has_mask:
 *
 * TRUE when the loaded single image carries any mask: a layer mask on any
 * layer, or a processing mask on any layer's image (for a plain image, on
 * the image itself).
 */
gboolean flis_document_has_mask(void);

/**
 * flis_save_default_is_flis:
 *
 * The format a FITS save defaults to: FLIS when the loaded image has more
 * than one layer or any mask — a standard FITS image cannot hold either —
 * and a standard FITS image otherwise.
 */
gboolean flis_save_default_is_flis(void);

/**
 * flis_save_proposes_flis:
 *
 * The same, but a layered image stays one also with a single layer: it has a
 * name, a canvas and an edit history to lose.  The one rule behind the save
 * dialog's preselected choice, the header Save button and the `save` command,
 * so that the three always agree.
 */
gboolean flis_save_proposes_flis(void);

/**
 * flis_save_document:
 * @filename: output path; the preferred FITS extension is appended when the
 *            name does not already carry a FITS one.
 * @as_flis:  TRUE to write a FLIS (layers, masks and edit history kept),
 *            FALSE to write a standard FITS image.
 *
 * Saves the loaded single image in the requested format:
 *  - FLIS from a layered document: save_flis();
 *  - FLIS from a plain image: the image is first promoted to a single-layer
 *    FLIS in memory, then saved;
 *  - standard FITS from a layered document: a flattened COPY of the visible
 *    layers is written, the open document keeps its layers;
 *  - standard FITS from a plain image: savefits().
 * On success com.uniq's filename, fileexist and file_is_flis are updated.
 * Safe to call from a worker thread (no GTK calls).
 *
 * Returns: 0 on success, non-zero on error.
 */
int flis_save_document(const gchar *filename, gboolean as_flis);

/* What is in the file @filename but could not be read from it when it was opened as
 * the current image, so that saving there loses it: a list of names to be freed, or
 * NULL.  A caller that can ask the user does so before saving. */
gchar *flis_save_would_lose(const gchar *filename);

/**
 * flis_export_image_new:
 *
 * The image to write when the current one is exported to a format that has no
 * layers: what the user sees.  That is gfit for a plain image, and a flattened
 * copy with the document's metadata and colour profile when there are layers
 * (gfit is then only the active layer).  The log names the hidden layers, which
 * are left out; flis_export_image_trial() says nothing, for a file that is not kept.
 *
 * Returns: the image, NULL on failure.  Release it with
 *          flis_export_image_free(), which leaves gfit alone.
 */
fits *flis_export_image_new(void);
fits *flis_export_image_trial(void);
void flis_export_image_free(fits *image);

/* -----------------------------------------------------------------------
 * Group management
 * ----------------------------------------------------------------------- */

/**
 * flis_group_new:
 * Allocates a flis_group_t with defaults. Caller assigns item_id.
 * Returns heap-allocated flis_group_t* or NULL on failure.
 */
flis_group_t *flis_group_new(const gchar *name);

/**
 * flis_group_free:
 * Frees group and all owned fields. NULL-safe.
 */
void flis_group_free(flis_group_t *group);

/**
 * flis_free_groups:
 * Frees every flis_group_t in uniq->groups and sets groups=NULL.
 */
void flis_free_groups(single *uniq);

/**
 * flis_group_add:
 * Allocates a group, assigns item_id from next_item_id, inserts into
 * com.uniq->groups. Returns the new group or NULL on failure.
 */
flis_group_t *flis_group_add(const gchar *name);

/**
 * flis_group_remove:
 * Removes group from com.uniq->groups and frees it.
 * All member layers have their group_id reset to 0.
 * Returns 0 on success, non-zero on error.
 */
int flis_group_remove(flis_group_t *group);

/**
 * flis_group_delete_with_layers:
 * Removes the group AND calls flis_layer_remove on every member layer.
 * This is irreversible — the caller must have shown a confirmation dialog.
 * Returns 0 on success, non-zero if any layer removal failed (the group
 * is still removed and the remaining members are unassigned).
 */
int flis_group_delete_with_layers(flis_group_t *group);

/**
 * flis_group_get_by_id:
 * Returns the flis_group_t* with the given item_id, or NULL.
 */
flis_group_t *flis_group_get_by_id(gint item_id);

/**
 * flis_group_get_layers:
 * Returns a new GSList of flis_layer_t* members of group, sorted ascending
 * by layer_order. Caller must g_slist_free() the returned list.
 */
GSList *flis_group_get_layers(const flis_group_t *group);

/**
 * flis_group_count:
 * Returns the number of groups in com.uniq->groups, or 0.
 */
gint flis_group_count(void);

/**
 * flis_layer_set_group:
 * Sets layer->group_id. Pass 0 to ungroup.
 * Returns 0 on success.
 */
int flis_layer_set_group(flis_layer_t *layer, gint group_id);

/** The longest name of a layer or group in the file, in bytes */
#define FLIS_NAME_MAX 32
/** The largest size of a canvas and place of a layer that commands accept */
#define FLIS_COORD_MAX (1 << 20)
/** TRUE, with an error, when @name is empty.  A name that is too long for the
 * file is cut where it is set, with a message. */
gboolean flis_name_refused(const gchar *name);
/** @name, shortened if needed for FLIS_NAME_MAX, and @suffix; to g_free() */
gchar *flis_name_shortened(const gchar *name, const gchar *suffix);

/**
 * flis_group_set_name:
 */
int flis_group_set_name(flis_group_t *group, const gchar *name);

/**
 * flis_group_set_visible:
 */
int flis_group_set_visible(flis_group_t *group, gboolean visible);

/**
 * flis_group_set_opacity:
 */
int flis_group_set_opacity(flis_group_t *group, gfloat opacity);

/**
 * flis_group_set_blend_mode:
 */
int flis_group_set_blend_mode(flis_group_t *group, flis_blend_mode_t mode);

/**
 * flis_group_touch_modified:
 */
void flis_group_touch_modified(flis_group_t *group);

/**
 * flis_background_neutralise_layers:
 * Like flis_background_neutralise() but operates only on the layers in
 * @layer_subset (a GSList of flis_layer_t*). NULL means all layers.
 */
int flis_background_neutralise_layers(GSList *layer_subset);

/**
 * flis_layers_match_solve:
 * The PURE layers-match analysis, shared by the live apply and the joint-
 * record replay (nde_joint.c): given @N participating mono layers' tints
 * (@tints, N triples of normalised RGB — 1/1/1 for an untinted layer) and
 * background medians (@medians, normalised to [0,1]), solve T·a = (1,1,1)
 * via SVD pseudoinverse and derive the per-layer scale factors into @s_out.
 * An infeasible layer (negative coefficient or non-positive median) gets
 * s = 1.0 — left unscaled, the global solve's other coefficients still
 * balancing the channels where it has no tint — and is flagged in
 * @infeasible_out (optional, N bytes) so the caller can name it.
 * Returns 0 on success, 1 when the composite background level is zero,
 * 2 when the tints cannot carry a match — degenerate, or all pointing the
 * same way, which is what an all-untinted set of layers looks like and which
 * the pseudoinverse alone does NOT report.  Non-zero leaves a translated heap
 * reason in @why (optional) as flis_group_distribute does; nothing partial is
 * usable then.  No logging, no layer access.
 */
int flis_layers_match_solve(const double *tints, const double *medians, int N,
                            double *s_out, guint8 *infeasible_out, gchar **why);

/** The per-layer affine x' = scale*x + offset, exported for the joint-record
 *  replay (the flis.layer_scale hook applies the same transform). */
void flis_affine_layer_pixels(fits *fit, double scale, double offset);

/* -----------------------------------------------------------------------
 * Per-layer affine record (op "flis.layer_scale")
 *
 * The NDE-facing factorisation of the multi-layer colour operations
 * (layers match, and group colour calibration): each affected layer gets
 * one Tier-A LAYER-scope record applying x' = scale*x + offset to its
 * pixels.  The joint solve only determines the factors; the application
 * is independent per layer, so the per-layer records replay, amend and
 * delete through the ordinary chain machinery.
 * ----------------------------------------------------------------------- */
struct flis_layer_scale_data {
	destructor destroy_fn;
	double     scale;
	double     offset;   /* in [0,1] normalised units; 0 for layers match */
};

struct flis_layer_scale_data *new_flis_layer_scale_data(void);
void free_flis_layer_scale_data(void *p);
int flis_layer_scale_image_hook(struct generic_img_args *args, fits *fit, int nb_threads);
extern const struct op_descriptor op_desc_flis_layer_scale;

/* -----------------------------------------------------------------------
 * Group colour calibration (CC / PCC / SPCC applied to a layer group)
 *
 * The analysis runs on the group's rendered colour composite; the
 * resulting per-channel affine calibration is distributed into per-layer
 * scale+offset factors (see flis_group_apply_channel_calibration in
 * image_format_flis.c for the math and the tint-diversity caveat).
 * ----------------------------------------------------------------------- */
typedef enum {
	FLIS_GROUP_CALIB_CC   = 0,
	FLIS_GROUP_CALIB_PCC  = 1,
	FLIS_GROUP_CALIB_SPCC = 2,
} flis_group_calib_kind;

struct photometric_cc_data;

struct flis_group_calib_args {
	destructor destroy_fn;
	flis_group_calib_kind kind;
	gint group_id;
	/* CC */
	gboolean  manual;
	double    manual_kw[3];
	rectangle white_sel, black_sel;
	double    low, high;
	/* PCC / SPCC parameters (owned; fit member is set/cleared by the hook) */
	struct photometric_cc_data *pcc;
};

struct flis_group_calib_args *new_flis_group_calib_args(void);
void free_flis_group_calib_args(void *p);

/* generic_layer_worker hook running the whole group calibration. */
int flis_group_calibration_hook(struct generic_layer_args *args);

/* Distribution+apply step (exposed for tests): per-channel affine (K,O)
 * of the composite -> per-layer records.  0 on success; on failure no
 * layer was mutated. */
/* As below, additionally serializing @calib (the group-calibration hook's
 * own inputs — kind, selections, PCC params) into the captured joint record
 * so replay can re-run the analysis.  @calib NULL records the direct K/O
 * affine as the operation's parameters (kind NDE_JOINT_GROUP_DIRECT). */
int flis_group_apply_channel_calibration_full(GSList *members, const double K[3],
                                              const double O[3], const char *label,
                                              const struct flis_group_calib_args *calib);

/* The PURE distribution: composite affine (K, O) -> per-layer (a, b) from
 * tints (N RGB triples) and medians.  Shared with the joint replay. */
int flis_group_distribute(const double *tints, const double *medians, int N,
                          const double K[3], const double O[3],
                          double *a_out, double *b_out, gchar **why);

int flis_group_apply_channel_calibration(GSList *members, const double K[3],
                                         const double O[3], const char *label);

/* Sensitivity predicates for the calibration menu items. */
gboolean flis_group_composites_to_colour(const flis_group_t *grp);
gboolean flis_document_has_wcs_donor(void);

/** Give @composite, an image of the canvas, the metadata and plate solution of
 *  the first solved layer of @members, or else of the document. */
void flis_composite_take_solution(fits *composite, GSList *members);

/** @f has the plate solution of a layer that is @layer_ry high and at (@pos_x, @pos_y),
 *  but its pixels are those of the canvas, @canvas_ry high. */
void flis_wcs_from_layer_to_canvas(fits *f, gint pos_x, gint pos_y, guint layer_ry, guint canvas_ry);

/**
 * is_current_image_flis:
 *
 * Returns TRUE if a FLIS file is currently loaded (com.uniq->layers is
 * non-NULL).  Returns FALSE for a regular FITS image or when no image is
 * loaded.
 *
 * This is the canonical test for "are we in FLIS mode?".  Use it
 * everywhere rather than inspecting com.uniq directly, so the definition
 * stays in one place.  In particular:
 *   - image_display.c uses it to decide whether to build a composite
 *   - UI code uses it to enable/disable layer-related widgets and menus
 *   - Tool and processing code uses it to refuse operations that are not
 *     meaningful on a layered image (e.g. direct gfit pixel modification)
 */
gboolean is_current_image_flis(void);

/* -----------------------------------------------------------------------
 * Stack management
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_add:
 * @fit:  Pixel data for the new layer.  Ownership is transferred.
 * @name: Layer name; copied internally.  May be NULL (defaults to "Layer").
 *
 * Creates a new flis_layer_t, assigns the next available item_id, places
 * it above all existing layers (highest layer_order + FLIS_ORDER_STEP),
 * appends it to com.uniq->layers (which remains sorted), and sets it as
 * the active layer.
 *
 * Returns: pointer to the newly created layer, or NULL on failure.
 */
flis_layer_t *flis_layer_add(fits *fit, const gchar *name);

/* -----------------------------------------------------------------------
 * Worker-hook payloads (§4.3)
 *
 * Per-op argument structs paired with hook functions that the panel
 * and the matching flis_* commands both submit through
 * generic_layer_worker.  Both paths produce identical state, log
 * lines, HISTORY entries, and (in GUI mode) undo entries.  Each
 * payload's destroy_fn matches `destructor` in processing.h so
 * generic_layer_args.user gets cleaned up automatically when the
 * worker frees the args.
 * ----------------------------------------------------------------------- */

struct flis_addlayer_args {
	destructor destroy_fn;    /* first field: see processing.h */
	gchar     *filename;      /* FITS file to read */
	gchar     *name;          /* layer name; may be NULL → derive from basename */
};
void flis_addlayer_args_free(gpointer p);
int  flis_addlayer_hook(struct generic_layer_args *args);

/* Slice 2 — set / clear a layer's lmask via a FITS file.  The target
 * layer is the one whose item_id is in args->invalidate_item_id.  For
 * setmask, @filename must point to a mono FITS — pixel data is
 * converted to the layer mask's bit depth (default 8).  For clearmask,
 * no payload beyond the target id is needed. */
struct flis_setmask_args {
	destructor destroy_fn;
	gchar     *filename;
	int        bitpix;        /* 8 or 32; 0 → default (8) */
};
void flis_setmask_args_free(gpointer p);
int  flis_setmask_hook(struct generic_layer_args *args);
int  flis_clearmask_hook(struct generic_layer_args *args);
/* Worker-hook wrapper around flis_flatten_all(), shared by the panel's
 * Flatten Image context item and the flis_flatten command. */
int  flis_flatten_hook(struct generic_layer_args *args);

/* -----------------------------------------------------------------------
 * FLIS stack lock (M-F12) — see the comment block in image_format_flis.c
 * for the lock-ordering rules.  Writers: dispatch-level mutation sites
 * (worker hooks, direct-mutating commands).  Readers: main-thread walks
 * of com.uniq->layers that dereference layer payloads (GPU compose,
 * CPU composite build, prefetch, layers panel).
 * ----------------------------------------------------------------------- */
void flis_stack_reader_lock(void);
void flis_stack_reader_unlock(void);
void flis_stack_writer_lock(void);
void flis_stack_writer_unlock(void);
/* Non-blocking reader acquisition (TRUE = acquired, must unlock).  For the
 * MAIN-THREAD render/panel sites, so the UI stays responsive while a worker
 * holds the writer lock across a long layer operation. */
gboolean flis_stack_reader_trylock(void);

/* gfit for a reader on the main thread or in drawing code: takes the stack lock
 * and gfit's reader lock, both without waiting.  Both are needed: operations on
 * layers write pixels under the stack lock alone, all others under the lock of
 * the fits.  NULL if a writer has one of them: skip the work and do it later
 * (notify_gfit_data_modified_later()).  Read the pointers and the dimensions
 * only between these two calls. */
fits *gfit_reader_trylock(void);
void gfit_reader_unlock(fits *fit);

/* The same for a request of a script: waits, so never on the main thread and never
 * with a lock held.  The user or another script can make another layer active at
 * any time: use only the fits that is returned, and unlock that one
 * (g_rw_lock_reader_unlock(&fit->rwlock), or writer).  It is not freed before. */
fits *gfit_reader_lock(void);
fits *gfit_writer_lock(void);

/* Reader locks of the pixels of all @layers, or of none (FALSE).  The caller
 * holds the stack lock. */
gboolean flis_layers_reader_trylock(GSList *layers);
void flis_layers_reader_unlock(GSList *layers);

/* Slice 3 — create a group / assign a layer to a group (or 0 = ungroup).
 * For addgroup, the @name in payload may be NULL → auto "Group N".
 * For setgroup, args->invalidate_item_id holds the LAYER id, and the
 * payload holds the target GROUP id (0 = ungroup). */
struct flis_addgroup_args {
	destructor destroy_fn;
	gchar     *name;          /* may be NULL → "Group N" with N auto */
};
void flis_addgroup_args_free(gpointer p);
int  flis_addgroup_hook(struct generic_layer_args *args);

struct flis_setgroup_args {
	destructor destroy_fn;
	gint       group_id;      /* 0 → remove layer from any group */
	GArray    *extra_ids;     /* optional: additional layer item_ids to move
	                           * in the same operation (panel multi-select);
	                           * owned, may be NULL */
};
void flis_setgroup_args_free(gpointer p);
int  flis_setgroup_hook(struct generic_layer_args *args);

/* Slice 4 — reorder a layer to sit just above another layer in the
 * stack (drag-to-reorder).  Source layer id is in
 * args->invalidate_item_id; target neighbour id is in the payload.
 * New layer_order is computed as target's layer_order + 1 (above) or
 * - 1 (below) and the stack is re-sorted; if the slot is taken,
 * subsequent layers are bumped to make room. */
struct flis_reorder_args {
	destructor destroy_fn;
	gint       target_id;       /* the neighbour layer to drop next to */
	gboolean   place_above;     /* TRUE = source goes above target (higher z) */
	gboolean   force_ungroup;   /* TRUE → src->group_id = 0 regardless of target;
	                             * used by the panel's edge drop zones to drop
	                             * a layer outside any group at the top/bottom */
};

/* Move an entire group up or down in the stack, taking all members
 * with it and preserving their internal order.  args->invalidate_item_id
 * holds the GROUP id; payload->direction_up controls direction.
 *
 * Algorithm: find the next layer outside the group adjacent to the
 * group's range in the requested direction; swap that "external"
 * layer's slot with the group block.  No-op if the group is already
 * at the edge of the stack on that side. */
struct flis_group_reorder_args {
	destructor destroy_fn;
	gboolean   direction_up;    /* TRUE = move group higher in z-order */
};
void flis_group_reorder_args_free(gpointer p);
int  flis_group_reorder_hook(struct generic_layer_args *args);

/* Move an lmask from one layer to another via the existing
 * flis_layer_move_lmask primitive.  Source layer id is in
 * args->invalidate_item_id; payload holds the target layer id.
 * Both layers' lmask state is touched so the worker invalidates
 * with the SOURCE id; callers may want to follow up with a panel
 * refresh to update the target's mask display. */
struct flis_movemask_args {
	destructor destroy_fn;
	gint       to_layer_id;
};
void flis_movemask_args_free(gpointer p);
int  flis_movemask_hook(struct generic_layer_args *args);
void flis_reorder_args_free(gpointer p);
int  flis_reorder_hook(struct generic_layer_args *args);

/* Slice 6 — set a layer's position_x/y for sparse-layer placement.
 * Target layer id in args->invalidate_item_id; the payload carries
 * absolute x/y in canvas pixels (FLIS position is in canvas image
 * coordinates).  Composite is full-rebuild because the layer's
 * canvas footprint changes. */
struct flis_setposition_args {
	destructor destroy_fn;
	gint       x;
	gint       y;
};
void flis_setposition_args_free(gpointer p);
int  flis_setposition_hook(struct generic_layer_args *args);

/* Slice 7 — export a layer's pixel data to a standalone FITS file.
 * Read-only on the FLIS itself; writes only to disk.  Target layer
 * id is in args->invalidate_item_id (used to find the layer; no
 * cache invalidation is actually needed). */
struct flis_exportlayer_args {
	destructor destroy_fn;
	gchar     *filename;
};
void flis_exportlayer_args_free(gpointer p);
int  flis_exportlayer_hook(struct generic_layer_args *args);

/**
 * flis_layer_remove:
 * @layer: layer to remove and free.
 *
 * Removes @layer from com.uniq->layers and frees it.  If the removed layer
 * was the active layer, the active layer is moved to the layer below it
 * (or above if it was the base layer).  Fails if only one layer remains or
 * if @layer is locked.
 *
 * Returns: 0 on success, non-zero on error.
 */
int flis_layer_remove(flis_layer_t *layer);

/**
 * flis_merge_down_layer:
 * @top: the layer to merge downward.
 *
 * Composites @top onto the layer directly below it, stores the result in the
 * lower layer, and deletes @top.  The lower layer retains its own blend mode
 * and opacity, unless it is the lowest one and the picture can only be kept by
 * applying them.  The masks of both layers are consumed by the render.
 *
 * This is a destructive operation that purges the undo history for both layers.
 * Returns: 0 on success, 1 on failure.
 */
int flis_merge_down_layer(flis_layer_t *top);

/**
 * TRUE when merging @top down can change the picture: the merged layer has no
 * transparency of its own, so what shows through partly cannot be kept.  Asked
 * before the merge, to tell the user.  Also TRUE when the layers cannot be read
 * now because an operation works on them.  Takes the stack lock and those of the
 * layers.
 */
gboolean flis_merge_changes_picture(const flis_layer_t *top);
gboolean flis_group_merge_changes_picture(flis_group_t *group);

/**
 * Merge all the layers of @group into the lowest one and remove the group.
 * The layer takes over the opacity and blend mode of the group.  Refused, with
 * nothing done, when a member is locked or hidden or the members are not next
 * to each other.  Returns 0 on success.
 */
int flis_merge_group(flis_group_t *group);

/**
 * flis_flatten_all:
 *
 * Composites all visible layers into the base layer, deletes all other layers,
 * and clears all masks.  The base layer's blend mode is reset to Normal.
 *
 * This is a destructive operation that purges the entire undo history.
 * Returns: 0 on success, 1 on failure.
 */
int flis_flatten_all(void);

/**
 * flis_layer_duplicate:
 * @layer: layer to duplicate.
 *
 * Creates a deep copy of @layer (pixel data, layer mask, processing mask,
 * all metadata).  The duplicate receives a new item_id and a layer_order
 * one step above @layer.  The duplicate is inserted into com.uniq->layers
 * and set as the active layer.
 *
 * Returns: pointer to the duplicate layer, or NULL on failure.
 */
flis_layer_t *flis_layer_duplicate(const flis_layer_t *layer);

/**
 * flis_layer_move_up:
 * @layer: layer to move.
 *
 * Increases this layer's stacking position by one step (swaps layer_order
 * with the next-higher neighbour).  "Up" means rendered on top of more
 * layers.  No-op if @layer is already at the top of the stack.  Fails if
 * @layer is locked.
 *
 * Returns: 0 on success, 1 if already at top, negative on error.
 */
int flis_layer_move_up(flis_layer_t *layer);

/**
 * flis_layer_move_down:
 * @layer: layer to move.
 *
 * Decreases this layer's stacking position by one step (swaps layer_order
 * with the next-lower neighbour).  No-op if @layer is the base layer.
 * Fails if @layer is locked.
 *
 * Returns: 0 on success, 1 if already at bottom, negative on error.
 */
int flis_layer_move_down(flis_layer_t *layer);

/* -----------------------------------------------------------------------
 * Compositing properties
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_set_blend_mode:
 * @layer: target layer.
 * @mode:  new blend mode.
 *
 * Returns: 0 on success, non-zero if @layer is locked.
 */
int flis_layer_set_blend_mode(flis_layer_t *layer, flis_blend_mode_t mode);

/**
 * flis_layer_set_opacity:
 * @layer:   target layer.
 * @opacity: new opacity, clamped to [0.0, 1.0].
 *
 * Returns: 0 on success, non-zero if @layer is locked.
 */
int flis_layer_set_opacity(flis_layer_t *layer, gfloat opacity);

/**
 * flis_layer_mark_compositing_base:
 * Record @layer's present blend mode, opacity, visibility and tint as the
 * state the edit history starts from for it.  Called when a layer joins the
 * document already carrying such state: on load and on duplicate.
 */
void flis_layer_mark_compositing_base(flis_layer_t *layer);

/**
 * flis_layer_set_visible:
 * @layer:   target layer.
 * @visible: new visibility state.
 *
 * Visibility may be toggled even on a locked layer (it is a display
 * property, not a data property).
 *
 * Returns: 0 on success.
 */
int flis_layer_set_visible(flis_layer_t *layer, gboolean visible);

/* -----------------------------------------------------------------------
 * Layer name and lock
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_set_name:
 * @layer: target layer.
 * @name:  new name; copied internally.
 *
 * Returns: 0 on success, non-zero if @layer is locked.
 */
int flis_layer_set_name(flis_layer_t *layer, const gchar *name);

/**
 * flis_layer_set_locked:
 * @layer:  target layer.
 * @locked: TRUE to lock, FALSE to unlock.
 *
 * Lock state may always be changed regardless of current lock state.
 *
 * Returns: 0 on success.
 */
int flis_layer_set_locked(flis_layer_t *layer, gboolean locked);

/**
 * flis_lock_refuses_op:
 * @what: what is refused, for the message ("Setting the opacity").
 *
 * The one check of the lock.  Everything that changes what a layer is made of
 * asks it before it changes anything or saves an undo state: pixels, masks,
 * position, order, group, name and compositing properties.  The visibility and
 * the lock itself can always be changed, and undo, redo and a replay put back
 * or repeat what was done while the layer was not locked.
 *
 * Returns: TRUE if the caller must refuse; the error is logged.
 */
gboolean flis_lock_refuses_op(const flis_layer_t *layer, const char *what);

/** The same for an operation on several layers, all if @layers is NULL: one
 *  locked layer is enough to refuse it. */
gboolean flis_locks_refuse_op(GSList *layers, const char *what);

/** The same for the layer whose pixels are @fit; FALSE if it is none. */
gboolean flis_fit_lock_refuses_op(const fits *fit, const char *what);

/* -----------------------------------------------------------------------
 * Layer mask (LMASK) operations
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_set_lmask:
 * @layer: target layer.
 * @lmask: new layer mask.  Ownership is transferred.  Must have the same
 *         spatial dimensions as @layer->fit.  If NULL, any existing layer
 *         mask is removed (equivalent to flis_layer_remove_lmask()).
 *
 * Any previously attached layer mask is freed before the new one is set.
 *
 * Returns: 0 on success, non-zero if @layer is locked or dimensions
 *          do not match.
 */
int flis_layer_set_lmask(flis_layer_t *layer, layermask_t *lmask);

/**
 * flis_layer_remove_lmask:
 * @layer: target layer.
 *
 * Removes and frees the layer mask attached to @layer, if any.
 *
 * Returns: 0 on success, non-zero if @layer is locked.
 */
int flis_layer_remove_lmask(flis_layer_t *layer);

/**
 * flis_layer_drop_unfitting_lmask:
 * @layer: a layer whose pixels have just been replaced.
 *
 * Every operation that resizes a layer takes the layer mask along.  Where new
 * pixels arrive from somewhere that knows nothing about the mask (a history
 * edit, a script, a failed undo), this removes a mask that no longer has the
 * layer's dimensions, locked or not, and tells the user.  A mask that fits is
 * left alone.  Not for pixels installed temporarily, such as a preview.
 * Off the main thread, call it with the stack writer lock held.
 *
 * Returns: TRUE if a mask was removed.
 */
gboolean flis_layer_drop_unfitting_lmask(flis_layer_t *layer);

/**
 * flis_layer_move_lmask:
 * @from: source layer whose lmask will be detached.
 * @to:   destination layer that will receive the lmask.
 *
 * Transfers the layer mask from @from to @to.  The transfer is refused if:
 *   - @from has no layer mask
 *   - @from or @to is locked
 *   - the mask dimensions do not match @to->fit's spatial dimensions
 * Any existing lmask on @to is freed before the transfer.
 *
 * Returns: 0 on success, non-zero on any of the above errors.
 */
int flis_layer_move_lmask(flis_layer_t *from, flis_layer_t *to);

/* -----------------------------------------------------------------------
 * Mono layer tinting
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_set_tint:
 * @layer: target layer.  Must be a MONO layer (fit->naxes[2] == 1).
 * @r, @g, @b: tint colour components, normalised to [0.0, 1.0].
 *
 * Sets the LAYER_COLOR tint applied to this mono layer when compositing
 * into an RGB stack (FLIS spec Section 6.5).
 *
 * Returns: 0 on success, non-zero if @layer is locked or is not MONO.
 */
int flis_layer_set_tint(flis_layer_t *layer, double r, double g, double b);

/**
 * flis_layer_clear_tint:
 * @layer: target layer.
 *
 * Removes the tint from a mono layer, reverting to neutral broadcast
 * (all three RGB channels receive equal weight).
 *
 * Returns: 0 on success, non-zero if @layer is locked.
 */
int flis_layer_clear_tint(flis_layer_t *layer);

/**
 * flis_background_neutralise:
 *
 * Scales each mono layer so that the screen-blend composite has a neutral
 * (equal-RGB) background.  Uses the linear approximation M^c = Σ s_i·m_i·T_i^c
 * and solves the resulting 3×N system T·a = 1 via SVD pseudoinverse.
 *
 * Returns: 0 on success, non-zero on failure.
 */
int flis_background_neutralise(void);

/* -----------------------------------------------------------------------
 * Timestamp utility (also useful for callers updating layer data
 * programmatically)
 * ----------------------------------------------------------------------- */

/**
 * flis_layer_touch_modified:
 * @layer: layer to timestamp.
 *
 * Sets layer->modified to the current UTC time in ISO 8601 format.
 * Called internally by all mutating layer functions.
 */
void flis_layer_touch_modified(flis_layer_t *layer);

/* -----------------------------------------------------------------------
 * Convenience: layer_order gap between adjacent layers on creation.
 * Gaps allow insertion without renumbering existing layers.
 * ----------------------------------------------------------------------- */
#define FLIS_ORDER_STEP 10

#endif /* IMAGE_FORMAT_FLIS_H */
