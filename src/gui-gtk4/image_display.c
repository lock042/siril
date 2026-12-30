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

#include <ctype.h>
#include <math.h>

#include "algos/background_extraction.h"
#include "algos/ccd-inspector.h"
#include "algos/colors.h"
#include "algos/photometry.h"
#include "algos/siril_wcs.h"
#include "algos/sorting.h"
#include "core/fits_region.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/display_remap.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "filters/mtf.h"
#include "git-version.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/ccd-inspector.h"
#include "gui-gtk4/flis_gpu_compose.h"
#include "gui-gtk4/histo_display.h"
#include "gui-gtk4/histogram.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/image_interactions.h"
#include "gui-gtk4/mpp_ap_editor.h"
#include "gui-gtk4/mpp_shift_viewer.h"
#include "gui-gtk4/registration_preview.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/utils.h"
#include "io/annotation_catalogues.h"
#include "io/flis_compose.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "livestacking/livestacking.h"
#include "opencv/opencv.h"
#include "registration/matching/degtorad.h"
#include "registration/mpp.h"
#include "registration/mpp/mpp_ap.h"
#include "registration/mpp/mpp_shift.h"
#include "registration/registration.h"

/* is current_icc_profile() identical to the monitor profile, if so we can avoid the
 * transform */
static cmsBool identical = FALSE;

#define ANGLE_TOP 315. * DEGTORAD
#define ANGLE_BOT 45. * DEGTORAD

/* remap index data, an index for each layer */
static float last_pente;
static display_mode last_mode;
static WORD last_lo, last_hi;
static gboolean last_cut_over;

/* STF (auto-stretch) data */
static gboolean stf_computed = FALSE; // Flag to know if STF parameters are available
static struct mtf_params stf[3];

/* widgets for draw_reg_data*/
GtkDropDown *seqcombo;
GtkToggleButton *drawframe;
static GtkWidget *rotation_dlg = NULL;

/* widgets for cut tool*/
static GtkWidget *cut_dialog = NULL, *cut_cdialog = NULL, *cut_sdialog = NULL;
static GtkCheckButton *tri_cut_toggle = NULL;
static GtkSpinButton *tri_cut_spin_step = NULL;

static GtkApplicationWindow *imgdisp_app_win = NULL;
static GtkWidget *imgdisp_autohd_item = NULL;
static GtkWidget *imgdisp_drawing_rgb = NULL;
static GtkWidget *imgdisp_drawing_r = NULL;

// objects for APs overlay
static GtkNotebook *center_notebook = NULL;
GtkDropDown *comboboxregmethod = NULL;

static void image_display_init_statics(void) {
	if (imgdisp_app_win) return;
	imgdisp_app_win = GTK_APPLICATION_WINDOW(gtk_builder_get_object(gui.builder, "control_window"));
	imgdisp_autohd_item = GTK_WIDGET(gtk_builder_get_object(gui.builder, "autohd_item"));
	gui.autostretch_target_bg = AS_DEFAULT_TARGET_BACKGROUND;
	gui.autostretch_auto_refresh = TRUE;
	imgdisp_drawing_rgb = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingareargb"));
	imgdisp_drawing_r = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingarear"));
	seqcombo = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "seqlist_dialog_combo"));
	drawframe = GTK_TOGGLE_BUTTON(gtk_builder_get_object(gui.builder, "drawframe_check"));
	rotation_dlg = GTK_WIDGET(gtk_builder_get_object(gui.builder, "rotation_dialog"));
	cut_dialog = GTK_WIDGET(gtk_builder_get_object(gui.builder, "cut_dialog"));
	cut_cdialog = GTK_WIDGET(gtk_builder_get_object(gui.builder, "cut_coords_dialog"));
	cut_sdialog = GTK_WIDGET(gtk_builder_get_object(gui.builder, "cut_spectroscopy_dialog"));
	tri_cut_toggle = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "cut_tri_cut"));
	tri_cut_spin_step = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "cut_tricut_step"));
	center_notebook = GTK_NOTEBOOK(gtk_builder_get_object(gui.builder, "notebook_center_box"));
	comboboxregmethod = GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "comboboxregmethod"));
}

static void invalidate_image_render_cache(int vport);

/* =========================================================================
 * FLIS display composite cache (stage 3.1 — correctness baseline)
 * =========================================================================
 *
 * The display pipeline works on a single fits* (gfit) and remaps its
 * pixel data into per-viewport BGRA8 buffers.  For a FLIS file gfit is
 * still the active layer, but the user expects to see the full
 * composite of all visible layers.  We build that composite into a
 * private fits* and swap gfit to point at it for the duration of
 * remap_all() (see the swap at the top of that function).
 *
 * This stage-3.1 implementation rebuilds the entire composite on every
 * invalidation.  Stages 3.2 and 3.3 layer a per-layer GdkTexture cache
 * and per-tile materialisation on top, eliminating the full-canvas
 * rebuild for property-only changes.  flis_display_composite remains
 * useful as the CPU fallback and correctness oracle in those later
 * stages.
 *
 * Threading: built and accessed under gui.cairo_mutex inside remap_all.
 * The mutex covers both the composite build and the gfit swap, so
 * concurrent worker-thread redraws serialise rather than race.
 * ========================================================================= */
static fits     *flis_display_composite = NULL;
static gboolean  flis_composite_dirty   = TRUE;

/* Ensure flis_display_composite reflects the current com.uniq->layers
 * state.  Returns 0 if the composite is ready, COMPOSITE_BUSY if there is
 * none because an operation is working on the layers, another value if gfit is
 * to be displayed directly.  Must be
 * called with gui.cairo_mutex held when concurrent remap callers are
 * possible; remap_all takes the mutex around it. */
#define COMPOSITE_BUSY 2
static int flis_composite_ensure_built(void) {
	if (!is_current_image_flis() || !com.uniq || !com.uniq->layers)
		return 1;
	if (!flis_composite_dirty && flis_display_composite)
		return 0;
	/* M-F12: the render walks the layer list and reads every layer's
	 * pixel buffers; worker hooks mutate both under the stack writer
	 * lock.  Order: gui.cairo_mutex (held by our callers) → stack.
	 *
	 * TRYLOCK, not a blocking acquire: a long layer operation (registration,
	 * group calibration) holds the writer lock for its whole duration, and
	 * blocking here would freeze every redraw until it finishes — a hang from
	 * the user's side.  When the lock is unavailable, keep showing the last
	 * composite (if any) and come back later. */
	if (!flis_stack_reader_trylock()) {
		notify_gfit_data_modified_later();
		return flis_display_composite ? 0 : COMPOSITE_BUSY;
	}
	/* Single trivial layer: its pixels ARE the composite, so render gfit
	 * directly as for a plain image (callers fall back to gfit on non-zero)
	 * instead of building a canvas-sized RGB float copy on every edit.  Only
	 * when the layer is gfit — an insertion that borrows the display points
	 * gfit elsewhere and must keep the composite.  Drop any stale composite
	 * so its memory is returned; dirty stays TRUE so the next call re-asks,
	 * which is cheap, and picks the composite back up once the stack stops
	 * being trivial. */
	flis_layer_t *pass = flis_compose_passthrough_layer(com.uniq->layers, NULL);
	if (pass && pass->fit == gfit) {
		flis_stack_reader_unlock();
		flis_composite_unref(flis_display_composite);
		flis_display_composite = NULL;
		flis_composite_dirty = TRUE;
		return 1;
	}
	/* The pixels of a layer are written under the lock of its fits alone, by
	 * everything but the layer operations. */
	if (!flis_layers_reader_trylock(com.uniq->layers)) {
		flis_stack_reader_unlock();
		notify_gfit_data_modified_later();
		return flis_display_composite ? 0 : COMPOSITE_BUSY;
	}
	/* Cleared before reading the layers: a change made while we render must
	 * leave the composite dirty. */
	flis_composite_dirty = FALSE;
	fits *fresh = flis_composite_share(flis_render_layers(com.uniq->layers));
	flis_layers_reader_unlock(com.uniq->layers);
	flis_stack_reader_unlock();
	if (!fresh) {
		flis_composite_dirty = TRUE;
		return 1;
	}
	flis_composite_unref(flis_display_composite);
	flis_display_composite = fresh;
	return 0;
}

/* Mark the cached composite stale so the next remap rebuilds it.
 * Wired to gui_iface.flis_invalidate_composite from gui_iface_impl.c.
 * Atomic write — no mutex needed: a concurrent ensure_built reading
 * dirty either picks up TRUE (rebuilds) or FALSE (skips); both are
 * acceptable in a brief race.
 *
 * Also drops the §3.2 per-layer GPU texture cache.  Coarse — every
 * layer's texture is invalidated even if only one changed — but the
 * granular API (§3.4) is more complex than is justified at this
 * stage.  In practice the gui_iface callers (image_format_flis.c
 * mutators) want all-or-nothing invalidation anyway. */
static void flis_composite_invalidate(void) {
	flis_composite_dirty = TRUE;
	flis_gpu_compose_invalidate_all();
}

/* Release the cached composite entirely.  Called when an image is
 * closed or a non-FLIS file replaces a FLIS file.  Wired to
 * gui_iface.flis_composite_free.  Takes gui.cairo_mutex because a
 * concurrent remap_all on the worker thread may be holding a pointer
 * to flis_display_composite — we must not free under it.
 *
 * Also releases all GPU compose textures — these are GPU memory and
 * should be reclaimed promptly when an image closes. */
static void flis_composite_release(void) {
	g_mutex_lock(&gui.cairo_mutex);
	flis_composite_unref(flis_display_composite);
	flis_display_composite = NULL;
	flis_composite_dirty = TRUE;
	flis_gpu_compose_free_all();
	g_mutex_unlock(&gui.cairo_mutex);
}

/* External wrappers — referenced by gui_iface_impl.c.  The impl can't
 * see the static helpers above, so we expose thin trampolines with
 * stable extern symbols.  Naming convention matches the gui_iface
 * vtable entries. */
void flis_display_invalidate_composite(void) {
	flis_composite_invalidate();
}
void flis_display_composite_free(void) {
	flis_composite_release();
}

/* Build the composite if it is stale and hand back a reference to it,
 * or NULL when there is nothing to composite (no FLIS document open, or the
 * build failed).  Callers pass this to whatever has to measure or render the
 * multi-layer image, rather than pointing gfit at it for the duration: gfit is
 * read unsynchronised throughout the code base — including by the tile pool,
 * which takes a lock on whichever fits it finds there — so aliasing it even
 * briefly hands every one of those readers a different image mid-flight.
 *
 * The caller must flis_composite_unref() the result: a rebuild or a close can
 * replace the cached composite at any time after this returns. */
static fits *get_composite(gboolean *busy) {
	*busy = FALSE;
	if (!is_current_image_flis()) return NULL;
	g_mutex_lock(&gui.cairo_mutex);
	const int state = flis_composite_ensure_built();
	fits *composite = state == 0 ? flis_composite_ref(flis_display_composite) : NULL;
	g_mutex_unlock(&gui.cairo_mutex);
	*busy = state == COMPOSITE_BUSY;
	return composite;
}

fits *flis_display_get_composite(void) {
	gboolean busy;
	return get_composite(&busy);
}

/* Stage 3.4 — narrow-flag invalidation chokepoint.  Dispatched by
 * gui_iface.flis_display_invalidate().  Translates declarative
 * "what changed" flags into the minimal cache-drop pattern.
 *
 * Both cache layers (CPU float composite + per-layer GPU tile grid)
 * are managed here:
 *   • CPU composite is one flat buffer per FLIS — any layer change
 *     (pixels, props, stack) invalidates it.
 *   • GPU per-layer cache is keyed on item_id; only pixel/tint/lmask
 *     changes invalidate one slot's textures.  Property changes
 *     (opacity/blend/visible) don't touch tile contents — the
 *     snapshot tree is rebuilt each frame and reads current
 *     properties from the layer struct.
 *
 * Redraw is NOT triggered here — callers (typically end_generic_layer)
 * dispatch redraw separately.  This keeps the cache state and the
 * redraw lifecycle on independent timelines. */
void flis_display_invalidate(int flags, int item_id) {
	if (flags & FLIS_INV_ALL) {
		flis_composite_invalidate();
		return;
	}
	gboolean composite_dirty = FALSE;
	if (flags & FLIS_INV_LAYER_PIXELS) {
		composite_dirty = TRUE;
		flis_gpu_compose_invalidate_layer(item_id);
	}
	if (flags & (FLIS_INV_LAYER_PROPS | FLIS_INV_STACK)) {
		composite_dirty = TRUE;
		/* No GPU work — props/order changes don't affect tile pixels. */
	}
	if (composite_dirty) {
		/* Mark the CPU composite dirty without dropping GPU tiles.
		 * Mirror flis_composite_invalidate's atomic write — see the
		 * comment block above flis_composite_dirty. */
		flis_composite_dirty = TRUE;
	}
}

/* Tile side length.  Each viewport's buf is exposed to GSK as a grid of
 * GdkTextures of up to SIRIL_TILE_DIM × SIRIL_TILE_DIM pixels; right- and
 * bottom-edge tiles may be smaller.  The chosen size sits comfortably
 * inside every GPU's max-texture-size limit (typically ≥ 4096 on any
 * GL/Vulkan path) and divides easily into the typical megapixel-scale
 * images Siril works with. */
#define SIRIL_TILE_DIM 2048

/* Per-tile guard band (extra pixels along the right and bottom edges).
 * GSK's TRILINEAR filter builds an independent mipmap pyramid per
 * texture; at mipmap level k each texel is averaged from 2^k source
 * pixels.  For adjacent tiles' boundary mip-texels to be averaged from
 * the *same* source-pixel range (i.e. for the boundary to look seamless
 * at zoom 1/2^k), each tile needs a guard of at least 2^k pixels of the
 * next tile's data on each open edge.  64 covers zoom levels down to
 * 1/64, which is well past what users normally zoom out to.  Costs ~6 %
 * extra texture memory for interior tiles (2112² vs 2048²). */
#define SIRIL_TILE_GUARD 64

/* Per-viewport RAM budget — serves two roles:
 *  1. Eager-vs-lazy threshold in allocate_full_surface.  If the whole
 *     image fits inside this budget at native resolution we go eager
 *     (one contiguous buf, tiles slice into it, no LRU, no mip
 *     downsampling, no glitching on zoom).  This covers almost every
 *     realistic image — a 24 Mpix RGB frame is ~96 MB.
 *  2. Soft cap on lazy-mode resident tile bytes for the pathological
 *     outliers (huge mosaics) that don't fit eager.  materialise_tile
 *     evicts the LRU tile(s) until back under budget.
 * User-configurable via Preferences → Performance (com.pref.lazy_tile_cache_mb,
 * default 128 MB, up to 4 GB): a larger value loads more images eagerly (no
 * glitching) and lets the lazy cache hold the whole visible set of a big mosaic
 * so the LRU never has to blank a visible tile.  Read live so a settings change
 * takes effect on the next image (re)allocation.  Worst case across the four
 * vports (R, G, B, RGB) is 4× this; mono images use one view. */
#define SIRIL_LAZY_BUDGET    ((gsize)com.pref.lazy_tile_cache_mb * 1024 * 1024)

/* Upper bound on concurrent tile-materialise worker threads.  The per-tile
 * fill is memory-bandwidth bound, so returns diminish past a handful of
 * threads; this caps the burst regardless of how many cores com.max_thread
 * reports. */
#define SIRIL_MATERIALISE_MAX_THREADS  16

/* Cap on the downsample level a tile may be materialised at.  At mip M the
 * texture is 1/(2^M)² of the source area; at mip 6 a 2048-pixel tile yields
 * a 32-pixel texture (4 KB), and there's no useful saving past that point.
 * Also keeps tex_w >> mip strictly positive on every realistic tile. */
#define SIRIL_MAX_MIP        6

/* Long-edge size (pixels) of the lazy-mode full-image proxy.  One texture of
 * at most SIRIL_PROXY_MAX on its longer axis is kept resident per lazy
 * viewport and used as the fallback backdrop while real tiles are still being
 * materialised after a fast zoom-out.  2048 keeps it inside every GPU's
 * texture-size limit and makes it pixel-adequate at zoom_fit on any normal
 * monitor; it is point-sampled (not box-averaged) so its build cost is
 * O(proxy area) — a few megapixels — regardless of how large the source is. */
#define SIRIL_PROXY_MAX      2048

/* Choose the mip level we want to materialise tiles at, given the current
 * display zoom.  At mip M each texture pixel covers 2^M × 2^M source pixels;
 * the coarsest mip that still keeps the texture at least as dense as the
 * display is M_necessary = floor(-log2(zoom)).  We deliberately materialise
 * at one level finer (M_necessary − 1) so that zooming in by one octave
 * doesn't force a re-materialise of every visible tile (which would stutter
 * on every wheel notch).  Cost: 4× the memory of M_necessary, still 4^M_target
 * less than full-res.  At zoom ≥ 1 we stay at mip 0. */
static int compute_target_mip(double zoom) {
	if (zoom >= 1.0 || !(zoom > 0.0)) return 0;
	const int necessary = (int)floor(-log2(zoom));
	int target = necessary - 1;
	if (target < 0) target = 0;
	if (target > SIRIL_MAX_MIP) target = SIRIL_MAX_MIP;
	return target;
}

/* Give up compute_target_mip's one-level zoom-in prefetch when the tiles the
 * viewport can show at that level would not all fit in the budget.  The level
 * returned is never coarser than the display needs, so sharpness is
 * unaffected.  The tile count is the worst case over all pan positions, not
 * the current one, so that panning doesn't make the target flip.
 * vis_w / vis_h are the viewport's extent in image pixels. */
static int fit_target_mip_to_budget(const struct image_view *view, int target,
                                    double zoom, double vis_w, double vis_h) {
	if (zoom >= 1.0 || !(zoom > 0.0) || view->tile_dim <= 0) return target;
	const int necessary = MIN((int)floor(-log2(zoom)), SIRIL_MAX_MIP);
	const double cols = MIN(ceil(vis_w / view->tile_dim) + 1.0, view->tile_cols);
	const double rows = MIN(ceil(vis_h / view->tile_dim) + 1.0, view->tile_rows);
	while (target < necessary) {
		const double side = (view->tile_dim + SIRIL_TILE_GUARD) >> target;
		if (cols * rows * side * side * 4.0 <= (double)SIRIL_LAZY_BUDGET)
			break;
		target++;
	}
	return target;
}

/* Return the dimensions of tile (tx, ty) in image-space.  Edge tiles may
 * be smaller than tile_dim. */
static inline void tile_dims(const struct image_view *view, int tx, int ty,
                              int *out_x0, int *out_y0, int *out_w, int *out_h) {
	const int img_w = view->buf_stride / 4;
	const int img_h = view->buf_height;
	const int x0 = tx * view->tile_dim;
	const int y0 = ty * view->tile_dim;
	*out_x0 = x0;
	*out_y0 = y0;
	*out_w = MIN(view->tile_dim, img_w - x0);
	*out_h = MIN(view->tile_dim, img_h - y0);
}

/* As tile_dims, but also returns the texture's actual width and height
 * including a SIRIL_TILE_GUARD-pixel "guard band" along the right and
 * bottom edges (when there's an adjacent tile to take the guard data
 * from).  The guard duplicates the first SIRIL_TILE_GUARD rows/columns
 * of the neighbouring tile so the scaling filter — including TRILINEAR
 * mipmap pre-filtering — samples consistent data across the boundary
 * instead of seeing per-tile pyramid discontinuities. */
static inline void tile_dims_padded(const struct image_view *view,
                                     int tx, int ty,
                                     int *out_x0, int *out_y0,
                                     int *out_w, int *out_h,
                                     int *out_tex_w, int *out_tex_h) {
	const int img_w = view->buf_stride / 4;
	const int img_h = view->buf_height;
	tile_dims(view, tx, ty, out_x0, out_y0, out_w, out_h);
	/* The guard is the smaller of SIRIL_TILE_GUARD and however many real
	 * image pixels actually exist past this tile's edge — never invent
	 * data, and never read past the image. */
	const int guard_x = (tx < view->tile_cols - 1)
		? MIN(SIRIL_TILE_GUARD, img_w - (*out_x0 + *out_w))
		: 0;
	const int guard_y = (ty < view->tile_rows - 1)
		? MIN(SIRIL_TILE_GUARD, img_h - (*out_y0 + *out_h))
		: 0;
	*out_tex_w = *out_w + guard_x;
	*out_tex_h = *out_h + guard_y;
}

/* Release a lazy-mode tile.  We unref the texture but do NOT free
 * tile->data directly: the texture's GBytes was constructed with
 * g_bytes_new_with_free_func(free), so the bytes are released
 * automatically when the GBytes' last reference drops — which is
 * deferred until GSK finishes any in-flight render that referenced
 * this texture, avoiding the use-after-free that would otherwise hit
 * gdk_memory_convert.
 *
 * lazy_bytes_used tracks the "logical" budget — we decrement it here
 * even though the physical bytes may live a little longer.  Worst case
 * the budget overshoots briefly during a busy redraw; for the
 * 512 MB-default target that's a sub-tile margin.  Must be called with
 * gui.cairo_mutex held. */
static void tile_release(struct image_view *view, struct image_tile *tile) {
	if (!view->lazy) return;  /* eager-mode tiles share view->buf */
	const gsize bytes = tile->data ? tile->bytes : 0;
	if (tile->texture) {
		g_object_unref(tile->texture);
		tile->texture = NULL;
	}
	tile->data = NULL;
	tile->bytes = 0;
	if (view->lazy_bytes_used >= bytes)
		view->lazy_bytes_used -= bytes;
	else
		view->lazy_bytes_used = 0;
	tile->dirty = TRUE;
}

/* Release every tile texture (and, in lazy mode, the bytes too).  Must be
 * called with gui.cairo_mutex held. */
static void view_drop_all_tile_textures(struct image_view *view) {
	if (!view->tiles) return;
	const int n = view->tile_cols * view->tile_rows;
	for (int i = 0; i < n; i++) {
		if (view->lazy) {
			tile_release(view, &view->tiles[i]);
		} else {
			if (view->tiles[i].texture) {
				g_object_unref(view->tiles[i].texture);
				view->tiles[i].texture = NULL;
			}
			/* eager tile->data points into view->buf; not owned. */
			view->tiles[i].data = NULL;
		}
	}
}

/* Eager mode: (re)build all tile textures, each wrapping a sub-region of
 * view->buf via the buf row stride.  Each tile's GBytes is a sub-bytes
 * of the parent view->buf_gbytes, so it retains a refcount on the parent
 * — the parent's free function (which frees view->buf) won't fire until
 * every tile texture that GSK still holds is also released, preventing
 * the use-after-free that happens if realloc/free runs while the
 * renderer is mid-frame.
 *
 * Non-rightmost / non-bottommost tiles include a SIRIL_TILE_GUARD-pixel
 * guard band beyond their nominal extent — the underlying buf already
 * contains the neighbouring tile's first pixels there, so the texture
 * simply extends into them via the buf row stride.  See
 * tile_dims_padded for the rationale (mipmap-consistent boundaries).
 *
 * Must be called with gui.cairo_mutex held. */
static void view_refresh_tile_textures_eager(struct image_view *view) {
	view_drop_all_tile_textures(view);
	if (!view->buf_gbytes || !view->tiles || view->buf_stride <= 0
	    || view->buf_height <= 0)
		return;
	for (int ty = 0; ty < view->tile_rows; ty++) {
		for (int tx = 0; tx < view->tile_cols; tx++) {
			int x0, y0, tw, th, tex_w, tex_h;
			tile_dims_padded(view, tx, ty, &x0, &y0, &tw, &th,
				&tex_w, &tex_h);
			if (tex_w <= 0 || tex_h <= 0) continue;
			const gsize offset = (gsize)y0 * view->buf_stride
			                   + (gsize)x0 * 4;
			const gsize len = (gsize)(tex_h - 1) * view->buf_stride
			                + (gsize)tex_w * 4;
			GBytes *bytes = g_bytes_new_from_bytes(view->buf_gbytes,
				offset, len);
			struct image_tile *t = &view->tiles[ty * view->tile_cols + tx];
			t->data = view->buf + offset;
			t->texture = gdk_memory_texture_new(tex_w, tex_h,
				GDK_MEMORY_B8G8R8X8, bytes, view->buf_stride);
			t->mip = 0;
			t->bytes = 0;   /* eager tiles don't count against lazy_bytes_used */
			t->dirty = FALSE;
			g_bytes_unref(bytes);
		}
	}
}

/* Lazy mode: mark every tile as needing re-materialisation on next snapshot.
 *
 * We deliberately KEEP each tile's existing texture (just flag it dirty)
 * instead of dropping it.  The stale texture — built from the previous LUT —
 * is a perfectly good thing to display for the one or few frames it takes the
 * background worker to rebuild it, and showing it avoids both a blank/proxy
 * "blur flash" and, more importantly, any synchronous main-thread re-fill.
 * That matters on big lazy images where a single full-resolution tile re-fill
 * (per-channel LUT, ×3 for RGB, plus ICC) is tens to hundreds of milliseconds:
 * a remap triggered by e.g. clearing a selection used to freeze the UI while
 * the visible tiles were rebuilt inline.  Now the snapshot shows the stale
 * textures immediately and the worker refreshes them off-thread.
 *
 * Must be called with gui.cairo_mutex held. */
static void view_invalidate_tiles_lazy(struct image_view *view) {
	if (!view->tiles) return;
	const int n = view->tile_cols * view->tile_rows;
	for (int i = 0; i < n; i++)
		view->tiles[i].dirty = TRUE;
	/* The LUT changed, so the resident proxy is stale too — rebuild it on the
	 * next snapshot that actually needs it. */
	view->proxy_dirty = TRUE;
	/* Advance the invalidate sequence so a worker job that captured the old LUT
	 * and is mid-fill discards its (now stale) texture instead of clearing the
	 * dirty flag we just set.  Without this, a remap landing during a tile fill
	 * leaves that tile clean-but-stale, and zoom-out never refreshes it because
	 * its mip stays "acceptable" — only a zoom-in forces the rebuild. */
	view->invalidate_seq++;
}

/* Compatibility wrapper called from every remap exit point.  In eager
 * mode this rebuilds all tile textures from the freshly-filled view->buf;
 * in lazy mode it just marks tiles dirty so the next snapshot
 * materialises the visible ones using the up-to-date LUT. */
static void view_refresh_tile_textures(struct image_view *view) {
	if (view->lazy)
		view_invalidate_tiles_lazy(view);
	else
		view_refresh_tile_textures_eager(view);
}

/* Drop the resident lazy tile textures for every viewport, then mark the grid
 * dirty.  The next snapshot then has no stale texture to show: a visible tile
 * reads as "missing", so the snapshot falls back to the (freshly rebuilt)
 * full-image proxy while the materialise pool re-fills the visible tiles from
 * the new pixels.
 *
 * Call this when gfit's PIXELS are replaced (e.g. switching the displayed
 * sequence frame) — NOT for a LUT/zoom change, where the existing textures hold
 * the right pixels and keeping them (view_invalidate_tiles_lazy alone) shows a
 * sharp image rather than a momentary blurry proxy.  Without it a frame swap
 * keeps each tile's previous-frame texture (any_missing stays false in the
 * snapshot, so the proxy is suppressed) and the screen shows the OLD frame until
 * the pool slowly re-fills it top-to-bottom — the "only the top of the image
 * updates" bug on images larger than the lazy-tile budget. */
void drop_lazy_tile_textures(void) {
	g_mutex_lock(&gui.cairo_mutex);
	for (int v = 0; v <= RGB_VPORT; v++) {
		struct image_view *view = &gui.view[v];
		if (view->lazy && view->tiles) {
			view_drop_all_tile_textures(view);
			view_invalidate_tiles_lazy(view);
		}
	}
	g_mutex_unlock(&gui.cairo_mutex);
}


/* Allocate (or reallocate) the per-viewport tile grid for the current
 * gfit dimensions.  Images that fit in SIRIL_LAZY_BUDGET get eager mode —
 * one contiguous buf, no LRU; larger ones and layer composites use lazy
 * mode — tile bytes materialised on demand and bounded by the budget.
 * Returns 0 on success. */
static int allocate_full_surface(struct image_view *view, fits *fit) {
	g_mutex_lock(&gui.cairo_mutex);

	const int img_w = (int)fit->rx;
	const int img_h = (int)fit->ry;
	if (img_w <= 0 || img_h <= 0) {
		g_mutex_unlock(&gui.cairo_mutex);
		return 1;
	}
	view->from_composite = (fit != gfit);

	const int stride   = cairo_format_stride_for_width(CAIRO_FORMAT_RGB24, img_w);
	const int tile_dim = SIRIL_TILE_DIM;
	const int tile_cols = (img_w + tile_dim - 1) / tile_dim;
	const int tile_rows = (img_h + tile_dim - 1) / tile_dim;
	const gsize total_bytes = (gsize)stride * img_h;
	/* Eager when the whole image fits in one viewport's budget at native
	 * resolution: a single contiguous buf, tile textures slice into it,
	 * no LRU and no mip-driven re-materialisation — so no glitches when
	 * zoom crosses a mip boundary.  Lazy is the fallback for pathological
	 * outliers (huge mosaics) where holding the whole image is infeasible.
	 *
	 * The composite of a layered document is lazy at any size: the GPU normally
	 * draws the layers themselves, so that filling whole buffers at each edit
	 * would be wasted.  Not with the mask tint, which lazy tiles don't have. */
	const gboolean mask_tint = fit->mask_active && com.pref.gui.mask_tints_vports;
	const gboolean want_lazy = total_bytes > SIRIL_LAZY_BUDGET
		|| (view->from_composite && !mask_tint);

	if (stride != view->buf_stride
				|| img_h != view->buf_height
				|| tile_cols != view->tile_cols
				|| tile_rows != view->tile_rows
				|| want_lazy != view->lazy
				|| !view->tiles
				|| (!want_lazy && !view->buf_gbytes)) {
		siril_log_debug("display buffer (re-)allocation %p — %d×%d, %d×%d tiles, %s mode\n",
				view, img_w, img_h, tile_cols, tile_rows,
				want_lazy ? "lazy" : "eager");

		/* Bump the generation so any materialise-worker job that's mid-flight
		 * for the old grid discards its result instead of writing into the
		 * tile array we're about to free/replace. */
		view->generation++;

		/* Drop existing textures.  In eager mode the tile textures hold
		 * sub-refs on view->buf_gbytes; once we unref our copy of
		 * buf_gbytes below, the bytes live until every still-referenced
		 * texture is released by GSK. */
		view_drop_all_tile_textures(view);
		g_free(view->tiles);
		view->tiles = NULL;

		if (view->buf_gbytes) {
			g_bytes_unref(view->buf_gbytes);
			view->buf_gbytes = NULL;
		}
		view->buf = NULL;
		g_clear_pointer(&view->mask_pixels, g_bytes_unref);

		/* The image dimensions / mode are changing — drop the proxy so it's
		 * rebuilt at the new size (and never lingers into eager mode). */
		if (view->proxy) {
			g_object_unref(view->proxy);
			view->proxy = NULL;
		}
		view->proxy_dirty = TRUE;
		view->vis_valid = FALSE;

		if (!want_lazy) {
			guchar *fresh = malloc(total_bytes * sizeof(guchar));
			if (!fresh) {
				PRINT_ALLOC_ERR;
				view->buf_stride = 0;
				view->buf_height = 0;
				view->tile_dim = view->tile_cols = view->tile_rows = 0;
				view->lazy = FALSE;
				view->lazy_bytes_used = 0;
				g_mutex_unlock(&gui.cairo_mutex);
				return 1;
			}
			view->buf_gbytes = g_bytes_new_with_free_func(
				fresh, total_bytes, free, fresh);
			view->buf = fresh;
		}

		view->buf_stride = stride;
		view->buf_height = img_h;
		view->tile_dim   = tile_dim;
		view->tile_cols  = tile_cols;
		view->tile_rows  = tile_rows;
		view->lazy       = want_lazy;
		view->lazy_bytes_used = 0;
		view->tiles = g_new0(struct image_tile, tile_cols * tile_rows);
		if (view->lazy)
			for (int i = 0; i < tile_cols * tile_rows; i++)
				view->tiles[i].dirty = TRUE;
	}
	g_mutex_unlock(&gui.cairo_mutex);
	return 0;
}

/* ── Lazy-mode materialisation ────────────────────────────────────────────
 *
 * In lazy mode the remap pass only recomputes the LUTs (HISTEQ histogram,
 * STF midtones, …) and marks every tile dirty.  The per-pixel work is
 * deferred to materialise_tile, which runs at snapshot time for each tile
 * the renderer is about to draw.  Per-tile bytes are LRU-evicted once the
 * viewport's resident set exceeds SIRIL_LAZY_BUDGET.
 *
 * All functions in this block must be called with gui.cairo_mutex held. */

static void materialise_tile_evict_until(struct image_view *view, gsize headroom,
                                         gboolean keep_visible);

/* TRUE if @fit has the pixels @view's tile grid was laid out for.  The active
 * layer of a FLIS can change size, or a layer switch can put another fits in
 * gfit, before the remap that re-lays the grid. */
static gboolean fit_matches_grid(const struct image_view *view, int vport, const fits *fit) {
	return fit && fit->type != DATA_UNSUPPORTED
		&& (int)fit->rx == view->buf_stride / 4 && (int)fit->ry == view->buf_height
		&& (vport == RGB_VPORT ? fit->naxes[2] == 3 :
				vport == MASK_VPORT || vport < fit->naxes[2]);
}

/* The image @view's tiles show: the composite for a layered document, gfit
 * otherwise.  NULL if there is none that fits the grid.  Call with cairo_mutex
 * held; the result is good for as long as the mutex is. */
static const fits *tile_source(const struct image_view *view, int vport) {
	const fits *fit = view->from_composite ? flis_display_composite : gfit;
	return fit_matches_grid(view, vport, fit) ? fit : NULL;
}
static int make_index_for_rainbow(BYTE index[][3]);

/* Colormap a finished BGRX buffer in place: gray tiles have R=G=B so each
 * pixel gets rainbow[val]; the RGB composite keeps one component per
 * channel, like remaprgb(). */
static void apply_rainbow(guchar *data, gsize npix) {
	static BYTE rainbow[UCHAR_MAX + 1][3];
	static gsize init = 0;
	if (g_once_init_enter(&init)) {
		make_index_for_rainbow(rainbow);
		g_once_init_leave(&init, 1);
	}
	for (gsize i = 0; i < npix; i++, data += 4) {
		data[0] = rainbow[data[0]][2];
		data[1] = rainbow[data[1]][1];
		data[2] = rainbow[data[2]][0];
	}
}

/* Pixels of a tile: the w × h pixels of @fit from column x0 and display row y0,
 * reduced by 2^mip, i.e. each output pixel is the average of a block of source
 * pixels.  The curve is applied to the source pixels, so that averaging is done
 * on what would be displayed and preserves the stretch.
 *
 * Used by the main thread and by the worker.  They hold no lock and touch no
 * view/tile/gui state: everything comes in as parameters. */
static void fill_tile_gray(const fits *fit, int vport, int x0, int y0, int w, int h,
                           int mip, const display_curve *curve,
                           guchar *data, int out_w, int out_h) {
	BYTE *line = malloc(DISPLAY_BLOCK_SCRATCH(w) + out_w);
	if (!line) {
		memset(data, 0, (size_t)out_w * out_h * 4);
		return;
	}
	/* the scratch space goes first, it needs the alignment */
	BYTE *v = line + DISPLAY_BLOCK_SCRATCH(w);
	for (int oy = 0; oy < out_h; oy++) {
		display_remap_block_row(fit, vport, x0, y0, w, h, oy, mip, curve, line, v);
		display_pack_grey(v, (guint32 *)data + (size_t)oy * out_w, out_w);
	}
	free(line);
}

/* The optional ICC transform is applied to the reduced picture: averaging first
 * is a small approximation, but the error is far smaller than that of the
 * downsampling itself and it saves 4^mip × the transforms. */
static void fill_tile_rgb(const fits *fit, int x0, int y0, int w, int h,
                          int mip, const display_curve *curve, cmsHTRANSFORM icc_tf,
                          guchar *data, int out_w, int out_h) {
	BYTE *line = malloc(DISPLAY_BLOCK_SCRATCH(w) + (size_t)out_w * 3);
	if (!line) {
		memset(data, 0, (size_t)out_w * out_h * 4);
		return;
	}
	BYTE *lb = line + DISPLAY_BLOCK_SCRATCH(w);
	for (int oy = 0; oy < out_h; oy++) {
		for (int c = 0; c < 3; c++)
			display_remap_block_row(fit, c, x0, y0, w, h, oy, mip, curve, line, lb + c * out_w);
		if (icc_tf)
			cmsDoTransformLineStride(icc_tf,
				lb, lb, out_w, 1, out_w * 3, out_w * 3, out_w, out_w);
		display_pack_rgb(lb, lb + out_w, lb + 2 * out_w,
				(guint32 *)data + (size_t)oy * out_w, out_w);
	}
	free(line);
}

/* Apply the LUT + flags to a tile rect of a gray (R/G/B) viewport and
 * build a fresh texture from a freshly-malloc'd byte buffer.  The
 * texture's GBytes owns the bytes via a free function, so when the
 * texture is unrefed (now, or later when GSK finishes rendering) the
 * bytes are reclaimed automatically.  Crucially we don't re-use the
 * tile's previous data buffer — GSK may still be reading it for an
 * in-flight frame, and writing into it in-place would corrupt that
 * upload (the assertion that fires inside gdk_memory_convert). */
static gboolean materialise_tile_gray(struct image_view *view, const fits *fit, int vport,
                                       int tx, int ty, int mip,
                                       const display_curve *curve) {
	int x0, y0, tw, th, tex_w, tex_h;
	tile_dims_padded(view, tx, ty, &x0, &y0, &tw, &th, &tex_w, &tex_h);
	if (tex_w <= 0 || tex_h <= 0) return TRUE;  /* empty edge tile */

	struct image_tile *tile = &view->tiles[ty * view->tile_cols + tx];
	/* At mip M each output pixel averages a step×step block of source pixels
	 * (with the LUT applied per source pixel — averaging in display-byte
	 * space, not in raw-pixel space, so the stretch curve is preserved).  The
	 * texture is handed to GSK at this reduced size; the snapshot rect stays
	 * in image-space coords so the existing display_matrix transform works
	 * unchanged and GSK upscales the small texture into the image-space rect. */
	const int out_w = MAX(1, tex_w >> mip);
	const int out_h = MAX(1, tex_h >> mip);
	const gsize tile_bytes = (gsize)out_w * out_h * 4;

	/* Reclaim budget for the new buffer.  If the previous buffer for this
	 * tile is still alive in a pending render, it'll be freed when GSK is
	 * done; in the meantime we'll briefly overshoot. */
	const gsize prev_bytes = (tile->data ? tile->bytes : 0);
	if (prev_bytes && view->lazy_bytes_used >= prev_bytes)
		view->lazy_bytes_used -= prev_bytes;
	materialise_tile_evict_until(view, tile_bytes, FALSE);

	guchar *data = malloc(tile_bytes);
	if (!data) return FALSE;

	fill_tile_gray(fit, vport, x0, y0, tex_w, tex_h, mip, curve, data, out_w, out_h);

	/* The new GBytes owns `data` — when the texture's last reference
	 * drops (anywhere from this scope to many frames later, once GSK is
	 * done with it), free(data) will be called automatically. */
	if (view->render_rainbow)
		apply_rainbow(data, (gsize)out_w * out_h);
	GBytes *bytes = g_bytes_new_with_free_func(data, tile_bytes, free, data);
	GdkTexture *new_tex = gdk_memory_texture_new(out_w, out_h, GDK_MEMORY_B8G8R8X8,
	                                              bytes, out_w * 4);
	g_bytes_unref(bytes);

	if (tile->texture)
		g_object_unref(tile->texture);  /* old bytes survive until GSK is done */
	tile->texture = new_tex;
	tile->data = data;  /* non-owning view; valid for as long as tile->texture lives */
	tile->mip = mip;
	tile->bytes = tile_bytes;
	tile->dirty = FALSE;
	tile->last_used = ++view->lazy_epoch;
	view->lazy_bytes_used += tile_bytes;
	return TRUE;
}

/* Apply the per-channel LUTs and optional ICC transform to a tile rect of
 * the RGB composite viewport.  Same fresh-buffer-each-call pattern as
 * materialise_tile_gray — see that function for the rationale. */
static gboolean materialise_tile_rgb(struct image_view *view, const fits *fit,
                                      int tx, int ty, int mip,
                                      const display_curve *curve,
                                      cmsHTRANSFORM icc_tf) {
	int x0, y0, tw, th, tex_w, tex_h;
	tile_dims_padded(view, tx, ty, &x0, &y0, &tw, &th, &tex_w, &tex_h);
	if (tex_w <= 0 || tex_h <= 0) return TRUE;

	struct image_tile *tile = &view->tiles[ty * view->tile_cols + tx];
	const int out_w = MAX(1, tex_w >> mip);
	const int out_h = MAX(1, tex_h >> mip);
	const gsize tile_bytes = (gsize)out_w * out_h * 4;

	const gsize prev_bytes = (tile->data ? tile->bytes : 0);
	if (prev_bytes && view->lazy_bytes_used >= prev_bytes)
		view->lazy_bytes_used -= prev_bytes;
	materialise_tile_evict_until(view, tile_bytes, FALSE);

	guchar *data = malloc(tile_bytes);
	if (!data) return FALSE;

	fill_tile_rgb(fit, x0, y0, tex_w, tex_h, mip, curve, icc_tf, data, out_w, out_h);

	if (view->render_rainbow)
		apply_rainbow(data, (gsize)out_w * out_h);
	GBytes *bytes = g_bytes_new_with_free_func(data, tile_bytes, free, data);
	GdkTexture *new_tex = gdk_memory_texture_new(out_w, out_h, GDK_MEMORY_B8G8R8X8,
	                                              bytes, out_w * 4);
	g_bytes_unref(bytes);

	if (tile->texture)
		g_object_unref(tile->texture);
	tile->texture = new_tex;
	tile->data = data;
	tile->mip = mip;
	tile->bytes = tile_bytes;
	tile->dirty = FALSE;
	tile->last_used = ++view->lazy_epoch;
	view->lazy_bytes_used += tile_bytes;
	return TRUE;
}

/* Modes whose curve is derived from each channel: an unlinked STF has a midtones
 * balance per channel and HISTEQ equalises each of them. */
static inline gboolean curves_differ_per_channel(void) {
	return gui.rendering_mode == HISTEQ_DISPLAY
		|| (gui.rendering_mode == STF_DISPLAY && gui.unlink_channels);
}

/* Which slot of gui.remap_index[] or gui.hd_remap_index[] holds channel c's LUT.
 * The one of the channel: STF and HISTEQ fill it for each channel, the other
 * modes for all of them (the curve is the same, but not always what the display
 * transform makes of it).  Except that a linked STF in high definition only
 * builds one of the large tables.  Keep this as the single definition of the
 * rule. */
static inline int lut_slot_for_channel(int c, gboolean hd_mode) {
	return hd_mode && !gui.unlink_channels ? 0 : c;
}

/* The curve to display @fit with.  Does not hold the tables themselves. */
static display_curve current_display_curve(const fits *fit, gboolean negative) {
	const gboolean hd_mode = (gui.rendering_mode == STF_DISPLAY
		&& gui.use_hd_remap && fit->type == DATA_FLOAT);
	display_curve curve = { .lut_max = hd_mode ? gui.hd_remap_max : USHRT_MAX,
	                        .negative = negative };
	for (int c = 0; c < 3; c++) {
		const int slot = lut_slot_for_channel(c, hd_mode);
		curve.lut[c] = hd_mode ? gui.hd_remap_index[slot] : gui.remap_index[slot];
	}
	return curve;
}

/* The transform the per-pixel RGB display path should apply, or NULL for none.
 *
 * Which half of the display transform is meaningful depends on what the display
 * stretch has done to the data:
 *
 *  - LINEAR and the fixed stretches (log/sqrt/squared/asinh) leave the output
 *    linear-referred - they are defined on linear light and the monitor applies
 *    its own EOTF afterwards - so the encoding curve still applies and they take
 *    the full transform.
 *  - Linked STF replaces the encoding curve, so the TRC half is meaningless, but
 *    one identical curve across all three channels preserves neutrality and
 *    leaves chromaticity readable. It takes the primaries-only transform.
 *  - Unlinked STF and HISTEQ derive a curve per channel, which decouples them:
 *    a grey pixel no longer maps to a grey triple and there is no chromaticity
 *    left to map. They take nothing.
 *
 * Callers must still have established that the primaries differ; when they match
 * the transform is either composed into the LUT or an identity.
 *
 * Callers must hold the display transform mutex, and keep holding it until the
 * last use of the returned handle: clear_proofing_transforms() (reachable from
 * refresh_icc_transforms() on non-GTK threads) deletes the cached transforms
 * under that mutex, so an unlocked lookup or use races a use-after-free.  The
 * lock also covers get_gamut_transform()'s lazy build.  Lock order everywhere
 * is gui.cairo_mutex first (when held at all), display transform second, and
 * no path acquires cairo_mutex while holding the display transform lock. */
static cmsHTRANSFORM display_pixel_transform(void) {
	switch (gui.rendering_mode) {
		case HISTEQ_DISPLAY:
			return NULL;
		case STF_DISPLAY:
			if (gui.unlink_channels)
				return NULL;
			/* Fall back to the full transform if the profiles cannot support a
			 * primaries-only one: wrong tone beats wrong colour. */
			cmsHTRANSFORM gamut = get_gamut_transform();
			return gamut ? gamut : com.gui_icc.proofing_transform;
		default:
			return com.gui_icc.proofing_transform;
	}
}

/* Give a finished texture to a tile and update the LRU budget.  See
 * materialise_tile_evict_until() for @keep_visible.  Must be called with
 * gui.cairo_mutex held. */
static void assign_tile(struct image_view *view, int tx, int ty, int mip,
                        GdkTexture *tex, guchar *data, gsize tile_bytes,
                        gboolean keep_visible) {
	struct image_tile *t = &view->tiles[ty * view->tile_cols + tx];
	const gsize prev = (t->data ? t->bytes : 0);
	if (prev && view->lazy_bytes_used >= prev)
		view->lazy_bytes_used -= prev;
	materialise_tile_evict_until(view, tile_bytes, keep_visible);
	if (t->texture)
		g_object_unref(t->texture);
	t->texture = tex;
	t->data = data;
	t->mip = mip;
	t->bytes = tile_bytes;
	t->dirty = FALSE;
	t->last_used = ++view->lazy_epoch;
	view->lazy_bytes_used += tile_bytes;
}

/* Fill a BGRX buffer from an area of the 8-bit mask copy, reduced by @step:
 * with box averaging for tiles, or point sampling for the proxy, as for the
 * image viewports.  Pure function: holds no lock and touches no view state. */
static void fill_mask(const BYTE *src, int img_w, int img_h, int x0, int y0,
                      int tex_w, int tex_h, int step, gboolean average,
                      guchar *data, int out_w, int out_h) {
	for (int oy = 0; oy < out_h; oy++) {
		guint32 *row_out = (guint32 *)(data + (size_t)oy * out_w * 4);
		for (int ox = 0; ox < out_w; ox++) {
			guint val;
			if (average) {
				const int dx1 = MIN((ox + 1) * step, tex_w);
				const int dy1 = MIN((oy + 1) * step, tex_h);
				guint sum = 0, count = 0;
				for (int dy = oy * step; dy < dy1; dy++) {
					const BYTE *row = src + (size_t)(img_h - 1 - (y0 + dy)) * img_w + x0;
					for (int dx = ox * step; dx < dx1; dx++) {
						sum += row[dx];
						count++;
					}
				}
				val = count > 0 ? sum / count : 0;
			} else {
				const int ix = MIN(x0 + ox * step + step / 2, img_w - 1);
				const int iy = img_h - 1 - MIN(y0 + oy * step + step / 2, img_h - 1);
				val = src[(size_t)iy * img_w + ix];
			}
			row_out[ox] = (val << 16) | (val << 8) | val;
		}
	}
}

/* materialise_tile_gray() for the mask viewport.  Masks are shown as they are:
 * no LUT, negative view or color map. */
static gboolean materialise_tile_mask(struct image_view *view, int tx, int ty, int mip) {
	if (!view->mask_pixels) return FALSE;
	int x0, y0, tw, th, tex_w, tex_h;
	tile_dims_padded(view, tx, ty, &x0, &y0, &tw, &th, &tex_w, &tex_h);
	if (tex_w <= 0 || tex_h <= 0) return TRUE;  /* empty edge tile */

	const int out_w = MAX(1, tex_w >> mip);
	const int out_h = MAX(1, tex_h >> mip);
	const gsize tile_bytes = (gsize)out_w * out_h * 4;
	guchar *data = malloc(tile_bytes);
	if (!data) return FALSE;
	fill_mask(g_bytes_get_data(view->mask_pixels, NULL), view->buf_stride / 4,
		view->buf_height, x0, y0, tex_w, tex_h, 1 << mip, TRUE, data, out_w, out_h);
	GBytes *bytes = g_bytes_new_with_free_func(data, tile_bytes, free, data);
	GdkTexture *tex = gdk_memory_texture_new(out_w, out_h, GDK_MEMORY_B8G8R8X8,
	                                          bytes, out_w * 4);
	g_bytes_unref(bytes);
	assign_tile(view, tx, ty, mip, tex, data, tile_bytes, FALSE);
	return TRUE;
}

/* Dispatch to the right per-vport implementation.  Materialises the tile
 * if it's dirty, has no data, or its current mip differs from the one the
 * caller is asking for; no-op otherwise.  `mip` is the downsample level
 * the caller wants — the snapshot path picks it from the current zoom
 * (compute_target_mip); paths that consume tile->data directly at native
 * stride (the Cairo fallback) must pass 0.  Returns FALSE on allocation
 * failure. */
static gboolean materialise_tile(struct image_view *view, int vport,
                                  int tx, int ty, int mip) {
	struct image_tile *tile = &view->tiles[ty * view->tile_cols + tx];
	if (!tile->dirty && tile->texture && tile->mip == mip) {
		tile->last_used = ++view->lazy_epoch;  /* refresh LRU position */
		return TRUE;
	}

	if (vport == MASK_VPORT)
		return materialise_tile_mask(view, tx, ty, mip);

	const fits *fit = tile_source(view, vport);
	if (!fit)
		return FALSE;

	/* Negative-view flag — sample the action state once per tile. */
	gboolean neg = FALSE;
	GAction *action_neg = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win),
	                                                  "negative-view");
	if (action_neg) {
		GVariant *st = g_action_get_state(action_neg);
		neg = g_variant_get_boolean(st);
		g_variant_unref(st);
	}

	const display_curve curve = current_display_curve(fit, neg);

	if (vport == RGB_VPORT) {
		/* The display transform lock must span both the lookup and the fill
		 * that uses the handle (see display_pixel_transform); cairo_mutex is
		 * already held here, matching the cairo → display-transform order
		 * remap_all_vports() and remaprgb() use.  materialise_tile_rgb takes
		 * no locks of its own, so nothing nests inside. */
		cmsHTRANSFORM icc_tf = NULL;
		gboolean tf_locked = FALSE;
		if (current_image_color_managed() && !identical
				&& !com.gui_icc.same_primaries) {
			lock_display_transform();
			tf_locked = TRUE;
			icc_tf = display_pixel_transform();
		}
		gboolean ok = materialise_tile_rgb(view, fit, tx, ty, mip, &curve, icc_tf);
		if (tf_locked)
			unlock_display_transform();
		return ok;
	}

	if (vport >= 0 && vport <= 2)
		return materialise_tile_gray(view, fit, vport, tx, ty, mip, &curve);

	return FALSE;
}

/* ── Full-image proxy (lazy mode) ─────────────────────────────────────────
 *
 * fill_proxy writes a point-sampled downscale of the *whole* image
 * into a caller-provided BGRX buffer (out_w × out_h), taking one source pixel
 * per output pixel at stride `step`.  This mirrors the LUT / HD / inverted /
 * ICC handling of materialise_tile_{gray,rgb} (kept in sync with those
 * functions) but skips box-averaging: the proxy is a transient stand-in shown
 * only until real mipmapped tiles arrive, so decimation is visually adequate
 * and keeps the build cost proportional to the proxy size, not the image size.
 * The sample is taken at the centre of each step × step block: sampling its
 * corner would shift the proxy by half a block relative to the box-averaged
 * tiles, making the image jump as tiles replace it.
 * The same bottom-up y-flip as the tile materialisers is applied so the proxy
 * lines up with the tiles and the display_matrix. */
static void fill_proxy(const fits *fit, int vport, const display_curve *curve,
                       cmsHTRANSFORM icc_tf, guchar *data, int out_w, int out_h, int step) {
	const int img_w = fit->rx, img_h = fit->ry;
	const gboolean rgb = vport == RGB_VPORT;
	const int nchan = rgb ? 3 : 1;
	BYTE *lb = malloc((size_t)out_w * 3);
	if (!lb) {                          /* extremely unlikely; show black proxy */
		memset(data, 0, (size_t)out_w * out_h * 4);
		return;
	}
	for (int oy = 0; oy < out_h; oy++) {
		const int iy = img_h - 1 - MIN(oy * step + step / 2, img_h - 1);  /* y-flip */
		guint32 *row_out = (guint32 *)data + (size_t)oy * out_w;
		for (int c = 0; c < nchan; c++)
			for (int ox = 0; ox < out_w; ox++)
				display_remap_row(fit, rgb ? c : vport,
						(size_t)iy * img_w + MIN(ox * step + step / 2, img_w - 1),
						1, curve, lb + c * out_w + ox);
		if (!rgb) {
			display_pack_grey(lb, row_out, out_w);
			continue;
		}
		if (icc_tf)
			cmsDoTransformLineStride(icc_tf,
				lb, lb, out_w, 1, out_w * 3, out_w * 3, out_w, out_w);
		display_pack_rgb(lb, lb + out_w, lb + 2 * out_w, row_out, out_w);
	}
	free(lb);
}

/* Runs on the main thread (scheduled from the worker) to request a redraw of
 * the viewport whose deferred tile just landed. */
static gboolean wk_queue_draw_idle(gpointer p) {
	const int vport = GPOINTER_TO_INT(p);
	if (vport >= 0 && vport < MAXVPORT) {
		/* Clear the coalescing latch before drawing so a tile that lands
		 * after this point re-arms a fresh redraw. */
		g_atomic_int_set(&gui.view[vport].redraw_pending, 0);
		if (gui.view[vport].drawarea)
			gtk_widget_queue_draw(gui.view[vport].drawarea);
	}
	return G_SOURCE_REMOVE;
}

/* Another frame of the viewport, when an operation may have finished with the
 * image that this one needed.  Any thread, with gui.cairo_mutex. */
static void queue_draw_later(struct image_view *view, int vport) {
	if (g_atomic_int_compare_and_exchange(&view->redraw_pending, 0, 1))
		g_timeout_add(100, wk_queue_draw_idle, GINT_TO_POINTER(vport));
}

/* The part of ensure_proxy() that reads the image. */
static void build_proxy(struct image_view *view, int vport) {
	const int img_w = view->buf_stride / 4;
	const int img_h = view->buf_height;
	if (img_w <= 0 || img_h <= 0) return;
	const fits *fit = tile_source(view, vport);
	if (!fit) return;
	if (vport == MASK_VPORT && !view->mask_pixels) return;

	int m = 0;
	while ((img_w >> m) > SIRIL_PROXY_MAX || (img_h >> m) > SIRIL_PROXY_MAX)
		m++;
	const int pw = MAX(1, img_w >> m);
	const int ph = MAX(1, img_h >> m);
	const int step = 1 << m;
	const gsize bytes_len = (gsize)pw * ph * 4;
	guchar *data = malloc(bytes_len);
	if (!data) return;

	gboolean neg = FALSE;
	GAction *action_neg = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win),
	                                                  "negative-view");
	if (action_neg) {
		GVariant *st = g_action_get_state(action_neg);
		neg = g_variant_get_boolean(st);
		g_variant_unref(st);
	}

	const display_curve curve = current_display_curve(fit, neg);
	if (vport == RGB_VPORT) {
		/* Lock spans lookup + use, cairo_mutex already held — see
		 * materialise_tile for the ordering argument. */
		cmsHTRANSFORM icc_tf = NULL;
		gboolean tf_locked = FALSE;
		if (current_image_color_managed() && !identical
				&& !com.gui_icc.same_primaries) {
			lock_display_transform();
			tf_locked = TRUE;
			icc_tf = display_pixel_transform();
		}
		fill_proxy(fit, vport, &curve, icc_tf, data, pw, ph, step);
		if (tf_locked)
			unlock_display_transform();
	} else if (vport >= 0 && vport <= 2) {
		fill_proxy(fit, vport, &curve, NULL, data, pw, ph, step);
	} else if (vport == MASK_VPORT) {
		fill_mask(g_bytes_get_data(view->mask_pixels, NULL), img_w, img_h, 0, 0,
			img_w, img_h, step, FALSE, data, pw, ph);
	} else {
		free(data);
		return;
	}

	if (view->render_rainbow && vport != MASK_VPORT)
		apply_rainbow(data, (gsize)pw * ph);
	GBytes *bytes = g_bytes_new_with_free_func(data, bytes_len, free, data);
	GdkTexture *tex = gdk_memory_texture_new(pw, ph, GDK_MEMORY_B8G8R8X8,
	                                          bytes, pw * 4);
	g_bytes_unref(bytes);

	if (view->proxy) g_object_unref(view->proxy);
	view->proxy = tex;
	view->proxy_mip = m;
	view->proxy_w = pw;
	view->proxy_h = ph;
	view->proxy_dirty = FALSE;
}

/* (Re)build the lazy-mode proxy for `view` from the current LUTs if it's dirty
 * or missing.  No-op (and frees any stale proxy) in eager mode.  Must be
 * called with gui.cairo_mutex held. */
static void ensure_proxy(struct image_view *view, int vport) {
	if (!view->lazy) {
		if (view->proxy) { g_object_unref(view->proxy); view->proxy = NULL; }
		return;
	}
	if (view->proxy && !view->proxy_dirty) return;

	/* The composite needs no lock (see materialise_worker()). */
	fits *locked = view->from_composite ? NULL : gfit_reader_trylock();
	if (view->from_composite || locked)
		build_proxy(view, vport);
	else
		queue_draw_later(view, vport);
	if (locked)
		gfit_reader_unlock(locked);
}

/* True when a tile materialised at `mip` is good enough to *display* at the
 * current target without re-materialising.  Any tile at least as dense as the
 * target (mip <= target_mip) is fine: an equal-or-finer texture just gets
 * downscaled by GSK and looks correct.  We deliberately do NOT reject
 * finer-than-needed tiles here — re-materialising a visible tile purely to
 * coarsen it (e.g. after a multi-octave zoom-out) is pure latency on the
 * snapshot/render thread for zero visual gain, and was a real source of zoom
 * jerk.  Over-fine tiles are reclaimed lazily for memory via LRU eviction in
 * materialise_tile, not synchronously on the draw path.  Only mip > target_mip
 * (too coarse / aliased) is unacceptable for display. */
static inline gboolean tile_mip_acceptable(int mip, int target_mip) {
	return mip <= target_mip;
}

/* How many levels finer than the target a tile may stay before the *background
 * worker* reclaims it by rebuilding at the target mip.  The display path keeps
 * accepting any-finer tile (tile_mip_acceptable above) — this only governs
 * memory.  A tile at mip M holds 4^(target-M) times the target's bytes, so a
 * full-resolution tile (M=0) left visible after a multi-octave zoom-out is ~17
 * MB; a handful of them blow SIRIL_LAZY_BUDGET, and the LRU then perpetually
 * evicts the tiles it can't fit (a static black block on the last-built corner,
 * un-rebuilt because their fine version won't fit and their coarse version is
 * never made).  Allowing ONE finer level keeps single-octave zoom-in prefetch
 * cheap (the reason compute_target_mip already targets one level fine) while
 * capping the resident working set near the target resolution. */
#define SIRIL_MIP_COARSEN_SLACK 1

/* True when a visible tile is so much finer than the target that the worker
 * should rebuild it coarser to reclaim memory.  Multi-octave jump only: a
 * normal single-step zoom never trips this, so it adds no churn to ordinary
 * panning/zooming. */
static inline gboolean tile_mip_too_fine(int mip, int target_mip) {
	return mip < target_mip - SIRIL_MIP_COARSEN_SLACK;
}

/* LRU eviction: free tile bytes (and their texture) starting from the
 * least-recently-used tile until the viewport has at least `headroom`
 * bytes of budget remaining.  The currently-being-materialised tile is
 * NOT in the LRU yet (caller hasn't bumped its last_used), so it can't
 * accidentally evict itself.  Called with gui.cairo_mutex held.
 *
 * With keep_visible, tiles in the on-screen range are never evicted and the
 * budget is exceeded instead if they don't fit.  The worker needs this:
 * evicting a visible tile makes the next snapshot show the proxy in its place
 * and reschedule it, which evicts another visible tile, and so on forever.
 * The overshoot is bounded by the viewport size, as the worker builds at the
 * target mip.  The inline path walks the whole image at mip 0, so it must
 * stay strictly within the budget and passes FALSE. */
static void materialise_tile_evict_until(struct image_view *view, gsize headroom,
                                         gboolean keep_visible) {
	if (!view->lazy) return;
	while (view->lazy_bytes_used + headroom > SIRIL_LAZY_BUDGET) {
		/* Linear scan for the oldest materialised tile.  N is small
		 * (hundreds at most for typical huge images), and eviction is
		 * a rare event compared to per-pixel work. */
		struct image_tile *victim = NULL;
		const int n = view->tile_cols * view->tile_rows;
		for (int i = 0; i < n; i++) {
			struct image_tile *t = &view->tiles[i];
			if (!t->data) continue;
			if (keep_visible && view->vis_valid) {
				const int tx = i % view->tile_cols;
				const int ty = i / view->tile_cols;
				if (tx >= view->vis_tx0 && tx <= view->vis_tx1
				    && ty >= view->vis_ty0 && ty <= view->vis_ty1)
					continue;
			}
			if (!victim || t->last_used < victim->last_used)
				victim = t;
		}
		if (!victim) break;  /* nothing to evict */
		tile_release(view, victim);
	}
}

/* ── Background materialise worker ────────────────────────────────────────
 *
 * The heavy per-pixel tile fill runs on a GThreadPool, so neither the fill
 * itself nor cairo_mutex contention can stall the GTK main thread during a
 * zoom.  Several worker jobs for a viewport run in parallel; each loops,
 * claiming one still-unready visible tile (via image_tile.building, under
 * cairo_mutex, so peers skip it), materialising it up to target_mip, and
 * queueing a redraw, so the proxy backdrop is progressively replaced by sharp
 * tiles — this is what makes a fast zoom *resolve*, and a full re-materialise
 * (e.g. after a display-mode change) uses every available core instead of one.
 * A worker exits as soon as no unclaimed not-ready tile remains, so a settled
 * view (e.g. while only an overlay like the selection rubber-band is being
 * redrawn) schedules no worker at all.
 *
 * There is deliberately NO speculative prefetch of finer mips: stepping visible
 * tiles one level finer costs 4× the memory, which on a large zoomed-out view
 * blows SIRIL_LAZY_BUDGET and sends the LRU into evict/re-materialise thrash
 * that never settles while redraws keep coming (overlay drags).  On-demand fill
 * plus the resident proxy already make zoom smooth without it.
 *
 * Locking (critical):
 *   - Lock order is gfit->rwlock reader THEN gui.cairo_mutex, matching
 *     redraw_mask_idle; no path takes them the other way round.
 *   - The reader lock is held for the WHOLE job and keeps gfit's pixel buffers
 *     alive across the unlocked fill phase (a processing thread takes the
 *     writer lock to mutate gfit, so it blocks until we're done).
 *   - cairo_mutex is held only briefly to pick a job + snapshot its inputs
 *     (phase 1) and to assign the finished texture (phase 3).  The expensive
 *     fill (phase 2) holds NEITHER cairo_mutex — so the snapshot never waits on
 *     us — relying on the reader lock for pixels and on the generation stamp to
 *     detect a grid realloc before assigning.
 *   - LUT contents (gui.remap_index) can be rewritten by a concurrent remap;
 *     that's the same benign race the inline path already tolerates (remap
 *     builds the LUT before taking cairo_mutex), self-healed by remap's own
 *     dirty+redraw. */

static GThreadPool *materialise_pool = NULL;

/* The transform to apply to the pixels of a viewport, if any.
 * Reads gui.* and so must be called with gui.cairo_mutex held.
 *
 * When it is not NULL this returns with the display transform
 * lock HELD, and the caller must call unlock_display_transform() after the
 * last use of the handle (see display_pixel_transform: the lock keeps
 * clear_proofing_transforms() from deleting it mid-fill).  Taking it here,
 * under cairo_mutex, follows the cairo → display-transform order; the caller
 * must release it before re-acquiring cairo_mutex. */
static cmsHTRANSFORM lock_viewport_transform(int vport) {
	if (vport != RGB_VPORT || !current_image_color_managed() || identical
			|| com.gui_icc.same_primaries)
		return NULL;
	lock_display_transform();
	cmsHTRANSFORM icc_tf = display_pixel_transform();
	if (!icc_tf)
		unlock_display_transform();
	return icc_tf;
}

/* Let go of a tile job's image. */
static void tile_job_release(fits *fit, gboolean composite) {
	if (composite) {
		flis_composite_unref(fit);
	} else {
		flis_stack_reader_unlock();
		g_rw_lock_reader_unlock(&fit->rwlock);
	}
}

static void materialise_worker(gpointer data, gpointer user) {
	(void) user;
	/* The job payload is vport BIASED BY ONE — see the push in
	 * schedule_view_worker(); a plain vport 0 would be a NULL pointer, which
	 * the pool's queue refuses. */
	const int vport = GPOINTER_TO_INT(data) - 1;
	if (vport < 0 || vport > MASK_VPORT)
		return;

	for (;;) {
		/* Read the global ONCE per job and work off `fit` from here on.
		 * gfit is not a fixed struct in a FLIS build: uniq_set_active_layer()
		 * retargets it whenever the active layer changes.
		 * Re-reading it per dereference would let a retarget land between the
		 * acquire below and the release at the bottom, so we would release a
		 * lock we never took and leave the one we did take held for good —
		 * every later writer, close included, would then block on it.  Filling
		 * from the fits we locked is also the only self-consistent choice: a
		 * retarget mid-fill costs one stale tile, which the generation and
		 * invalidate_seq checks in phase 3 already discard.
		 *
		 * A layered document's tiles come from the composite instead.  Nobody
		 * writes to a finished composite, so a reference stands in for the
		 * reader lock. */
		g_mutex_lock(&gui.cairo_mutex);
		const gboolean composite = gui.view[vport].from_composite;
		fits *fit = !composite ? g_atomic_pointer_get(&gfit)
			: flis_display_composite ? flis_composite_ref(flis_display_composite) : NULL;
		g_mutex_unlock(&gui.cairo_mutex);
		if (!fit) {
			g_mutex_lock(&gui.cairo_mutex);
			gui.view[vport].workers_active--;
			g_mutex_unlock(&gui.cairo_mutex);
			return;
		}

		if (!composite) {
			g_rw_lock_reader_lock(&fit->rwlock);
			/* Operations on the layers write pixels under the stack lock alone.
			 * They may take long, and may wait for this thread to end. */
			if (!flis_stack_reader_trylock()) {
				g_rw_lock_reader_unlock(&fit->rwlock);
				g_mutex_lock(&gui.cairo_mutex);
				gui.view[vport].workers_active--;
				queue_draw_later(&gui.view[vport], vport);
				g_mutex_unlock(&gui.cairo_mutex);
				return;
			}
		}
		g_mutex_lock(&gui.cairo_mutex);
		struct image_view *view = &gui.view[vport];

		if (!view->lazy || !view->tiles || view->from_composite != composite
		    || !fit_matches_grid(view, vport, fit)
		    || (vport == MASK_VPORT && !view->mask_pixels)
		    || g_atomic_int_get(&gui.suppress_drawarea_redraw)) {
			view->workers_active--;
			g_mutex_unlock(&gui.cairo_mutex);
			tile_job_release(fit, composite);
			return;
		}

		const int cols = view->tile_cols;
		const int rows = view->tile_rows;
		const int target = view->wk_target_mip;

		/* Phase 1a — pick the next still-unready visible tile (raster order
		 * within the range the last snapshot recorded). */
		int jtx = -1, jty = -1;
		const int jmip = target;
		gboolean found = FALSE;
		if (view->vis_valid) {
			const int tx0 = CLAMP(view->vis_tx0, 0, cols - 1);
			const int tx1 = CLAMP(view->vis_tx1, 0, cols - 1);
			const int ty0 = CLAMP(view->vis_ty0, 0, rows - 1);
			const int ty1 = CLAMP(view->vis_ty1, 0, rows - 1);
			/* Pass 1 — reclaim before consume.  Coarsen an over-fine resident
			 * tile first: rebuilding a tile that is 4^n-too-large at the target
			 * mip FREES its excess bytes with no eviction (assign_tile credits
			 * the old size before reserving the new).  This is what stops a
			 * budget-full view from livelocking: building a missing tile would
			 * otherwise have to evict, but the giant over-fine tiles hogging the
			 * budget are immune to LRU (visible → last_used bumped every frame),
			 * so the worker would ping-pong the few small tiles forever.  Draining
			 * the over-fine tiles first opens enough budget for every missing tile
			 * to build cleanly.
			 *
			 * The threshold adapts to memory pressure: with headroom we only
			 * reclaim tiles finer than the prefetch level (target − SLACK), so a
			 * single-octave zoom-in still finds tiles ready; when the budget is
			 * nearly full we reclaim every tile finer than the target itself, so
			 * the resident set converges to the target-resolution working set —
			 * which always fits as long as that set alone fits the budget. */
			const gboolean pressure =
				view->lazy_bytes_used > (SIRIL_LAZY_BUDGET * 3) / 4;
			const int reclaim_below =
				pressure ? target : target - SIRIL_MIP_COARSEN_SLACK;
			for (int ty = ty0; !found && ty <= ty1; ty++) {
				for (int tx = tx0; tx <= tx1; tx++) {
					const struct image_tile *t = &view->tiles[ty * cols + tx];
					if (t->building) continue;   /* another worker owns it */
					if (t->texture && t->mip < reclaim_below) {
						jtx = tx; jty = ty;
						found = TRUE;
						break;
					}
				}
			}
			/* Pass 2 — otherwise the first not-ready tile (missing / dirty /
			 * too coarse), raster order, skipping tiles a peer worker owns. */
			for (int ty = ty0; !found && ty <= ty1; ty++) {
				for (int tx = tx0; tx <= tx1; tx++) {
					const struct image_tile *t = &view->tiles[ty * cols + tx];
					if (t->building) continue;   /* another worker owns it */
					const gboolean ready = t->texture && !t->dirty
						&& tile_mip_acceptable(t->mip, target)
						&& !tile_mip_too_fine(t->mip, target);
					if (!ready) {
						jtx = tx; jty = ty;
						found = TRUE;
						break;
					}
				}
			}
		}
		if (!found) {
			view->workers_active--;
			g_mutex_unlock(&gui.cairo_mutex);
			tile_job_release(fit, composite);
			return;
		}

		/* Claim the tile so peer workers skip it (still under cairo_mutex). */
		view->tiles[jty * cols + jtx].building = TRUE;

		/* Phase 1b — snapshot every input the fill needs, so phase 2 touches no
		 * shared mutable state.  LUT *pointers* are captured here (contents may
		 * race a remap, see the section note); `fit`'s pixel pointers stay valid
		 * under the reader lock we hold on it. */
		const guint gen = view->generation;
		const guint seq = view->invalidate_seq;
		int gx0, gy0, gtw, gth, gtex_w, gtex_h;
		tile_dims_padded(view, jtx, jty, &gx0, &gy0, &gtw, &gth, &gtex_w, &gtex_h);
		const int out_w = MAX(1, gtex_w >> jmip);
		const int out_h = MAX(1, gtex_h >> jmip);
		const gsize tile_bytes = (gsize)out_w * out_h * 4;
		const gboolean neg = view->render_neg;
		const gboolean rainbow = view->render_rainbow && vport != MASK_VPORT;
		const display_curve curve = current_display_curve(fit, neg);
		cmsHTRANSFORM icc_tf = lock_viewport_transform(vport);
		/* The mask is filled from its own copy, which a new mask replaces
		 * rather than overwrites: a reference keeps it for this tile. */
		GBytes *mask = vport == MASK_VPORT ? g_bytes_ref(view->mask_pixels) : NULL;

		g_mutex_unlock(&gui.cairo_mutex);   /* keep the reader lock for the fill */

		/* Phase 2 — heavy fill, NO cairo_mutex held.  If
		 * lock_viewport_transform returned one it also returned holding the display transform
		 * lock, which we keep across the fill (the handle must stay alive) and
		 * release before re-acquiring cairo_mutex — never the reverse order. */
		guchar *buf = malloc(tile_bytes);
		if (!buf) {
			if (icc_tf)
				unlock_display_transform();
			g_clear_pointer(&mask, g_bytes_unref);
			tile_job_release(fit, composite);
			g_mutex_lock(&gui.cairo_mutex);
			if (view->generation == gen && view->tiles
			    && view->tile_cols == cols && view->tile_rows == rows)
				view->tiles[jty * cols + jtx].building = FALSE;  /* release claim */
			view->workers_active--;
			g_mutex_unlock(&gui.cairo_mutex);
			return;
		}
		if (mask)
			fill_mask(g_bytes_get_data(mask, NULL), fit->rx, fit->ry, gx0, gy0,
				gtex_w, gtex_h, 1 << jmip, TRUE, buf, out_w, out_h);
		else if (vport == RGB_VPORT)
			fill_tile_rgb(fit, gx0, gy0, gtex_w, gtex_h, jmip, &curve, icc_tf,
				buf, out_w, out_h);
		else
			fill_tile_gray(fit, vport, gx0, gy0, gtex_w, gtex_h, jmip, &curve,
				buf, out_w, out_h);
		if (icc_tf)
			unlock_display_transform();   /* last use of the handle was the fill */
		g_clear_pointer(&mask, g_bytes_unref);

		if (rainbow)
			apply_rainbow(buf, (gsize)out_w * out_h);
		GBytes *bytes = g_bytes_new_with_free_func(buf, tile_bytes, free, buf);
		GdkTexture *tex = gdk_memory_texture_new(out_w, out_h,
			GDK_MEMORY_B8G8R8X8, bytes, out_w * 4);
		g_bytes_unref(bytes);

		/* Phase 3 — assign, but only if neither the grid moved (generation) nor
		 * the LUT changed (invalidate_seq) under us.  A seq mismatch means a
		 * remap re-dirtied this tile mid-fill: drop our stale texture and leave
		 * the dirty flag set so the next loop iteration rebuilds it with the
		 * current LUT. */
		g_mutex_lock(&gui.cairo_mutex);
		gboolean assigned = FALSE;
		gboolean arm_redraw = FALSE;
		if (view->generation == gen && view->lazy && view->tiles
		    && view->tile_cols == cols && view->tile_rows == rows) {
			/* Grid intact: release the claim either way.  A seq mismatch means
			 * a remap re-dirtied this tile mid-fill — drop our stale texture and
			 * leave it dirty so a later iteration rebuilds it with the current
			 * LUT; clearing building lets any worker re-pick it. */
			view->tiles[jty * cols + jtx].building = FALSE;
			if (view->invalidate_seq == seq) {
				assign_tile(view, jtx, jty, jmip, tex, buf, tile_bytes, TRUE);
				assigned = TRUE;
				/* Coalesce: arm at most one queued redraw per view. */
				arm_redraw = g_atomic_int_compare_and_exchange(
					&view->redraw_pending, 0, 1);
			}
		}
		g_mutex_unlock(&gui.cairo_mutex);
		tile_job_release(fit, composite);

		if (!assigned)
			g_object_unref(tex);   /* discard; frees buf via the GBytes free func */
		else if (arm_redraw)
			g_idle_add(wk_queue_draw_idle, GINT_TO_POINTER(vport));

		/* Loop for the next job. */
	}
}

/* Kick the materialise worker for a viewport if one isn't already churning it
 * and there's deferred work to do (a visible tile still showing the proxy).
 * Called with gui.cairo_mutex held (from the snapshot); the worker re-checks
 * under the lock before doing anything. */
static void schedule_view_worker(struct image_view *view, int vport,
                                 int n_work) {
	if (!view->lazy) return;
	if (vport < 0 || vport > MASK_VPORT) return;
	if (n_work <= 0) return;

	/* Parallel materialisation.  The heavy phase-2 fill holds only gfit's
	 * reader lock (shared), so N workers fill N different tiles at once and
	 * serialise only on the short pick/assign critical sections under
	 * cairo_mutex.  Each worker loops until no unclaimed not-ready tile
	 * remains; here we top this view up to `want` in-flight jobs.  Called
	 * with cairo_mutex held, so workers_active is consistent with the
	 * worker's own decrements. */
	int want = com.max_thread > 0 ? com.max_thread : (int) g_get_num_processors();
	want = CLAMP(want, 1, SIRIL_MATERIALISE_MAX_THREADS);

	/* Never spawn more workers than there are tiles to fill: with one worker
	 * per tile, surplus workers would only scan, find every tile claimed, and
	 * exit — wasted dispatch plus brief cairo_mutex contention with the
	 * productive ones.
	 *
	 * TODO: when n_work < want (e.g. zoomed in to a few full-resolution
	 * tiles) the leftover threads sit idle.  Each tile's fill is row-parallel,
	 * so a future optimisation could hand those spare threads to the active
	 * tiles (workers = min(want, n_work), threads_per_tile = want / workers,
	 * OMP-splitting fill_tile_{gray,rgb} over output rows — note the
	 * per-row ICC scratch would have to become per-thread).  Skipped for now:
	 * the benefit is confined to the zoomed-in regime and adds nested
	 * GThread+OpenMP complexity. */
	if (want > n_work) want = n_work;

	if (!materialise_pool) {
		materialise_pool = g_thread_pool_new(materialise_worker, NULL,
		                                     want, TRUE, NULL);
		if (!materialise_pool) return;
	}
	g_thread_pool_set_max_threads(materialise_pool, want, NULL);

	/* Bias the vport by one: the payload is the whole job data, and
	 * GINT_TO_POINTER(0) is NULL, which g_thread_pool_push() hands to
	 * g_async_queue_push() — where a g_return_if_fail(data) rejects it.  Every
	 * push for vport 0 was therefore dropped on the floor (with a GLib
	 * CRITICAL) while workers_active had already been incremented, so the gray
	 * channel every mono image is displayed in never materialised a tile on
	 * the pool, and its count stayed pinned at `want`, which is the condition
	 * this loop uses to decide there is nothing left to schedule.
	 * materialise_worker() takes the one back off. */
	while (view->workers_active < want) {
		view->workers_active++;
		g_thread_pool_push(materialise_pool, GINT_TO_POINTER(vport + 1), NULL);
	}
}

/* The CPU tiles are what this frame shows: have the workers rebuild the
 * @n_work visible ones that are not up to date.  With @any_missing, returns a
 * reference to the proxy to draw behind the tiles (NULL if there is none) and
 * the image area it covers.  Main thread, gui.cairo_mutex not held. */
static GdkTexture *refresh_cpu_tiles(int vport, int n_work, gboolean any_missing,
                                     int *proxy_img_w, int *proxy_img_h) {
	GdkTexture *proxy = NULL;
	struct image_view *view = &gui.view[vport];
	g_mutex_lock(&gui.cairo_mutex);
	if (view->lazy && view->tiles && !g_atomic_int_get(&gui.suppress_drawarea_redraw)) {
		/* Proxy backdrop only when a visible tile has NO texture at all (a
		 * never-materialised region just revealed by a zoom/pan).  A stale or
		 * coarse existing texture is displayed directly instead. */
		if (any_missing) {
			ensure_proxy(view, vport);
			if (view->proxy) {
				proxy = g_object_ref(view->proxy);
				/* Up to 2^mip - 1 pixels short of the image size, which
				 * isn't a multiple of the proxy step in general. */
				*proxy_img_w = view->proxy_w << view->proxy_mip;
				*proxy_img_h = view->proxy_h << view->proxy_mip;
			}
		}
		schedule_view_worker(view, vport, n_work);
	}
	g_mutex_unlock(&gui.cairo_mutex);
	return proxy;
}

/* The GPU drew this frame from the layers: nobody looks at the CPU tiles.  Stop
 * the workers that may still be at them, and let go of the outdated ones, which
 * nothing keeps up to date meanwhile: when the tiles are next needed, the proxy
 * stands in for them rather than an old state of the image. */
static void release_unused_cpu_tiles(int vport) {
	struct image_view *view = &gui.view[vport];
	g_mutex_lock(&gui.cairo_mutex);
	if (view->lazy && view->tiles) {
		view->vis_valid = FALSE;
		const int n = view->tile_cols * view->tile_rows;
		for (int i = 0; i < n; i++)
			if (view->tiles[i].dirty)
				tile_release(view, &view->tiles[i]);
	}
	g_mutex_unlock(&gui.cairo_mutex);
}

/* Stop the tile-materialisation pool and wait for its threads to leave.
 *
 * The caller MUST have suppressed redraws first (set_suppress_redraws(TRUE))
 * and must keep the suppression up for as long as the pool has to stay idle:
 * with the flag set the snapshot skips schedule_view_worker(), so nothing
 * rebuilds the pool behind us, and a worker still inside its loop bails at the
 * top rather than claiming another tile.
 *
 * Suppressing alone is not enough for a caller about to free the fits gfit
 * points at, or to repoint gfit at another one: an in-flight worker holds a
 * reader lock on the OLD struct across its fill, so neither the pixels nor the
 * struct carrying the rwlock may go away until it has actually left.  That is
 * what free_image_data() needs when it dismantles a FLIS layer stack; a writer
 * lock cannot express it, because the lock being waited on lives inside the
 * memory about to be freed.
 *
 * The pool is detached under cairo_mutex — schedule_view_worker() pushes with
 * that held, so it cannot push into a pool being freed; it would find NULL and
 * build a fresh one, which the caller's suppression prevents — and then freed
 * OUTSIDE it, because the workers being joined need the mutex themselves to
 * finish.  g_thread_pool_free() discards whatever is still queued and returns
 * once every running worker has returned.  A fresh pool is created by the next
 * schedule_view_worker() after the caller lifts the suppression.
 *
 * view->workers_active is reset rather than waited on.  It is the scheduler's
 * own accounting and it over-counts: a live session sits at 12 "in flight" for
 * a view whose pool has an empty queue and no thread anywhere inside
 * materialise_worker, which also pins workers_active at `want` and stops that
 * view scheduling any further tile work.  Joining the threads is the ground
 * truth; the counters only mean anything again once they agree with it, and
 * after a join that is zero.
 *
 * Callable from any thread, and it cannot deadlock against the main loop: a
 * worker never waits on the GTK main context (its redraw request is an async
 * g_idle_add), so every in-flight job finishes without our help.  Never call it
 * while holding gfit's WRITER lock: a worker blocked on the reader lock would
 * never return, and the join would never finish. */
void materialise_pool_drain(void) {
	flis_gpu_compose_drain();

	g_mutex_lock(&gui.cairo_mutex);
	GThreadPool *pool = materialise_pool;
	materialise_pool = NULL;
	g_mutex_unlock(&gui.cairo_mutex);

	if (pool)
		g_thread_pool_free(pool, TRUE, TRUE);

	g_mutex_lock(&gui.cairo_mutex);
	for (int vport = 0; vport <= RGB_VPORT; vport++)
		gui.view[vport].workers_active = 0;
	g_mutex_unlock(&gui.cairo_mutex);
}

void check_gfit_profile_identical_to_monitor() {
	/* Profile is stored authoritatively on com.uniq for both plain FITS
	 * and FLIS images. */
	cmsHPROFILE prof = current_icc_profile();
	if (!com.headless && prof && current_image_color_managed())
		identical = profiles_identical(prof, com.gui_icc.monitor);
	siril_log_debug("current image profile identical to monitor profile: %d\n", identical);
}

void allocate_hd_remap_indices() {
	gui.hd_remap_max = 1 << (guint) com.pref.hd_bitdepth;
	for (unsigned i=0; i < 3; i++) {
		if (gui.hd_remap_index[i] != NULL)
			free(gui.hd_remap_index[i]);
		gui.hd_remap_index[i] = (BYTE*) calloc(gui.hd_remap_max + 1, sizeof(BYTE));
		if (gui.hd_remap_index[i] == NULL) {
			siril_log_error(_("Error: memory allocaton failure when instantiating HD LUTs. Reverting to standard 16 bit LUTs.\n"));
			gui.use_hd_remap = FALSE;
			image_display_init_statics();
			siril_toggle_set_active(imgdisp_autohd_item, FALSE);
			hd_remap_indices_cleanup();
			return;
		}
	}
}

void hd_remap_indices_cleanup() {
	for (unsigned i=0 ; i < 3; i++) {
		if (gui.hd_remap_index[i] != NULL) {
			free(gui.hd_remap_index[i]);
			gui.hd_remap_index[i] = NULL;
		}
	}
}

/* Return values from make_index_for_current_display() */
enum {
	INDEX_BUILT = 0,	/* recomputed; the display transform still needs composing in */
	INDEX_UNSUPPORTED,	/* the rendering mode has no LUT of this kind */
	INDEX_REUSED		/* the previous LUT is still valid, transform already composed */
};

static int make_index_for_current_display(int vport, float *fidx, fits *fit);

static int make_hd_index_for_current_display(int vport);

static int make_index_for_rainbow(BYTE index[][3]);

/* A copy of @mask with the values to display, for the lazy mode's tiles: they
 * are filled later by other threads, when the mask itself may be gone.  An
 * invalid mask gives a black one.  NULL if out of memory. */
static GBytes *mask_to_8bit(const mask_t *mask, size_t n) {
	BYTE *dst = calloc(n, 1);
	if (!dst) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	if (mask->bitpix == 8) {
		memcpy(dst, mask->data, n);
	} else if (mask->bitpix == 16) {
		const uint16_t *src = mask->data;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static)
#endif
		for (size_t i = 0; i < n; i++)
			dst[i] = ((uint32_t)src[i] * 255 + 32895) >> 16;
	} else if (mask->bitpix == 32) {
		const float *src = mask->data;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static)
#endif
		for (size_t i = 0; i < n; i++)
			dst[i] = roundf_to_BYTE(src[i] * UCHAR_MAX_SINGLE);
	}
	return g_bytes_new_with_free_func(dst, n, free, dst);
}

static void remap_mask(mask_t *mask) {
	siril_log_debug("mask remap\n");

	int vport = MASK_VPORT;
	struct image_view *view = &gui.view[vport];
	if (allocate_full_surface(view, gfit))
		return;

	g_mutex_lock(&gui.cairo_mutex);

	/* Lazy mode: no view->buf to write into.  Keep a copy of the mask and
	 * mark the tiles dirty: the visible ones are filled from it on demand. */
	if (view->lazy) {
		g_clear_pointer(&view->mask_pixels, g_bytes_unref);
		view->mask_pixels = mask_to_8bit(mask,
			(size_t)(view->buf_stride / 4) * view->buf_height);
		view_refresh_tile_textures(view);
		g_mutex_unlock(&gui.cairo_mutex);
		invalidate_image_render_cache(vport);
		test_and_allocate_reference_image(vport);
		return;
	}

	unsigned char *dst_base = view->buf;
	int dst_stride = view->buf_stride;

	// Mask setup
	void *src_data = mask->data;
	guint rx = gfit->rx;
	guint ry = gfit->ry;
	int bitpix = mask->bitpix;

	// We switch ONCE. This requires duplicating the loop code,
	// but ensures the tightest possible inner loops for the compiler to vectorize.
	switch (bitpix) {
		case 8: {
			uint8_t *s8 = (uint8_t *)src_data;
			#ifdef _OPENMP
			#pragma omp parallel for num_threads(com.max_thread) schedule(static)
			#endif
			for (guint y = 0; y < ry; y++) {
				// Pre-calculate pointers for this row
				uint8_t *src_row = s8 + (y * rx);
				// Vertical flip logic
				uint32_t *dst_row = (uint32_t *)(dst_base + ((ry - 1 - y) * dst_stride));

				for (guint x = 0; x < rx; x++) {
					uint8_t val = src_row[x];
					// Alpha is unused/ignored in Cairo RGB24 (upper 8 bits)
					dst_row[x] = (val << 16) | (val << 8) | val;
				}
			}
			break;
		}

		case 16: {
			uint16_t *s16 = (uint16_t *)src_data;
			#ifdef _OPENMP
			#pragma omp parallel for num_threads(com.max_thread) schedule(static)
			#endif
			for (guint y = 0; y < ry; y++) {
				uint16_t *src_row = s16 + (y * rx);
				uint32_t *dst_row = (uint32_t *)(dst_base + ((ry - 1 - y) * dst_stride));

				for (guint x = 0; x < rx; x++) {
					uint32_t val = ((uint32_t)src_row[x] * 255 + 32895) >> 16;
					dst_row[x] = (val << 16) | (val << 8) | val;
				}
			}
			break;
		}

		case 32: {
			float *sf = (float *)src_data;

			#ifdef _OPENMP
			#pragma omp parallel for num_threads(com.max_thread) schedule(static)
			#endif
			for (guint y = 0; y < ry; y++) {
				float *src_row = sf + (y * rx);

				// Destination pointer calculation (Vertical Flip)
				uint32_t *dst_row = (uint32_t *)(dst_base + ((ry - 1 - y) * dst_stride));

				for (guint x = 0; x < rx; x++) {
					// Scale
					float v = src_row[x] * UCHAR_MAX_SINGLE;

					// Round & Clamp
					uint8_t val = roundf_to_BYTE(v);

					// Pack to ARGB (Alpha unused)
					dst_row[x] = (val << 16) | (val << 8) | val;
				}
			}
			break;
		}

		default: {
			siril_log_debug("Error: invalid mask bitpix\n");
			break;
		}
	}

	view_refresh_tile_textures(view);
	g_mutex_unlock(&gui.cairo_mutex);

	// invalidate_image_render_cache is self-locking; must be called after our unlock
	invalidate_image_render_cache(vport);
	test_and_allocate_reference_image(vport);
}

/*
 * Idle wrapper for set_viewer_mode_widgets_sensitive().
 *
 * remap() and remap_all_vports() may be called from a non-GTK thread
 * (via notify_gfit_data_modified()).  Widget-sensitivity changes must only
 * happen on the GTK main thread, so we dispatch them as idle callbacks.
 * The gint value (0 or 1) is passed via GINT_TO_POINTER / GPOINTER_TO_INT.
 */
static gboolean viewer_mode_sensitive_idle(gpointer data) {
	set_viewer_mode_widgets_sensitive(GPOINTER_TO_INT(data));
	return G_SOURCE_REMOVE;
}

/* Set up the curve of one channel for STF_DISPLAY and HISTEQ_DISPLAY */
static gboolean build_channel_curve(int vport, fits *fit) {
	siril_log_debug("HISTEQ / STF remap %d\n", vport);
	if (gui.rendering_mode == HISTEQ_DISPLAY) {
		double hist_sum, nb_pixels;
		size_t i, hist_nb_bins;
		gsl_histogram *histo;
		/* histogram_mutex guards layers_hist[] against concurrent
		 * free/recompute by notify_gfit_data_modified() and against the
		 * histogram dialog's draw handler. */
		g_mutex_lock(&com.histogram_mutex);
		compute_histo_for_fit(fit);
		histo = com.layers_hist[vport];
		if (!histo) {
			g_mutex_unlock(&com.histogram_mutex);
			return FALSE;
		}
		hist_nb_bins = gsl_histogram_bins(histo);
		nb_pixels = (double)(fit->rx * fit->ry);
		// build the remap_index; HISTEQ derives a curve per channel, so it
		// belongs in this channel's slot (see lut_slot_for_channel)
		BYTE *index = gui.remap_index[vport];
		index[0] = 0;
		hist_sum = gsl_histogram_get(histo, 0);
		for (i = 1; i < hist_nb_bins; i++) {
			hist_sum += gsl_histogram_get(histo, i);
			index[i] = round_to_BYTE((hist_sum / nb_pixels) * UCHAR_MAX_DOUBLE);
		}
		g_mutex_unlock(&com.histogram_mutex);

		last_mode = gui.rendering_mode;
		/* Widget-sensitivity changes must happen on the GTK main thread. */
		siril_add_idle(viewer_mode_sensitive_idle, GINT_TO_POINTER(FALSE));
	} else {
		if (gui.rendering_mode == STF_DISPLAY && !stf_computed) {
			find_midtones_balance_for_display(fit, !gui.unlink_channels,
					AS_DEFAULT_SHADOWS_CLIPPING, gui.autostretch_target_bg, stf);
			stf_computed = TRUE;
		}
		if (!(gui.rendering_mode == STF_DISPLAY && gui.use_hd_remap && fit->type == DATA_FLOAT
				&& !make_hd_index_for_current_display(vport)))
			make_index_for_current_display(vport, NULL, fit);
		siril_add_idle(viewer_mode_sensitive_idle,
		               GINT_TO_POINTER(gui.rendering_mode != STF_DISPLAY));
	}
	return TRUE;
}

/* Set up the curves for the other modes, with the display transform composed in
 * when it can be. */
static void build_curves(fits *fit) {
	gboolean managed = current_image_color_managed();
	lock_display_transform();
	if (managed) {
		// Set the transform in case it is missing
		if (!com.gui_icc.proofing_transform) {
			com.gui_icc.proofing_transform = initialize_proofing_transform();
			com.gui_icc.profile_changed = TRUE;
		}
		if (com.gui_icc.profile_changed) {
			com.gui_icc.same_primaries = same_primaries(current_icc_profile(), com.gui_icc.monitor, (com.gui_icc.soft_proof && com.pref.icc.soft_proofing_profile_active) ? com.gui_icc.soft_proof : NULL);
//			com.gui_icc.same_primaries = FALSE;
			check_gfit_profile_identical_to_monitor();
			// Re-set the color-managed flag through the accessor so the
			// toolbar tooltip updates.
			current_image_color_manage(managed);
			if (is_preview_active())
				copy_gfit_icc_to_backup();
		}
	}

	/* The display transform is composed into the LUTs rather than applied per
	 * pixel whenever the primaries match, so that it costs one 65536-entry
	 * transform per rebuild instead of one per pixel.
	 *
	 * Compose from the unquantised stretch output where the encoding curve is
	 * steep enough for the 8-bit values to posterise, which in practice means a
	 * linear source TRC: there it is free, as linear profiles already carry
	 * cmsFLAGS_NOOPTIMIZE and so run the same unoptimised float pipeline
	 * whichever input format they are given. For anything else lcms has an
	 * optimised 8-bit path that is ~25x faster and the posterisation costs at
	 * most 3 code values, so the 8-bit composition is kept. If the scratch
	 * cannot be allocated, fall back to it as well - posterised beats
	 * uncolour-managed. */
	const gboolean compose = (managed && com.gui_icc.same_primaries &&
			com.gui_icc.proofing_transform && gui.rendering_mode != STF_DISPLAY);
	float *fidx = NULL;
	if (compose && icc_profile_is_linear(current_icc_profile())) {
		fidx = malloc((USHRT_MAX + 1) * sizeof(float));
		if (!fidx)
			PRINT_ALLOC_ERR;
	}

	BYTE *index[3] = { gui.remap_index[0], gui.remap_index[1], gui.remap_index[2] };
	int status = make_index_for_current_display(0, fidx, fit);
	if (status == INDEX_BUILT) {
		memcpy(index[1], index[0], USHRT_MAX + 1);
		memcpy(index[2], index[0], USHRT_MAX + 1);
	}
	/* One transform for all three channels: they are built from identical
	 * inputs here, as per-channel LUTs differ only in unlinked STF, which is
	 * excluded above. Skipped when the LUTs were reused, as they then already
	 * have the transform composed in from the rebuild that built them. */
	if (compose && status == INDEX_BUILT)
		display_index_transform(fidx, index);
	/* What is over the high level is black, whatever the transform makes of it */
	if (status == INDEX_BUILT && last_cut_over && last_hi < USHRT_MAX)
		for (int i = 0; i < 3; i++)
			memset(index[i] + last_hi + 1, 0, USHRT_MAX - last_hi);
	free(fidx);
	unlock_display_transform();

	com.gui_icc.profile_changed = FALSE;
	/* Widget-sensitivity changes must happen on the GTK main thread. */
	siril_add_idle(viewer_mode_sensitive_idle, GINT_TO_POINTER(TRUE));

	last_mode = gui.rendering_mode;
}

/* State of a toggle of the main window.
 * g_action_map_lookup_action() is not thread-safe, so the actions are looked up
 * on the first call, which is made from the GTK main thread at the first image
 * display.  g_action_get_state() on a GSimpleAction is thread-safe (atomic
 * pointer read). */
static void get_view_toggles(gboolean *negative, gboolean *rainbow) {
	static GAction *action_neg_cached = NULL;
	static GAction *action_color_cached = NULL;
	if (action_neg_cached == NULL) {
		image_display_init_statics();
		action_neg_cached   = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win), "negative-view");
		action_color_cached = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win), "color-map");
	}
	GVariant *state = g_action_get_state(action_neg_cached);
	*negative = g_variant_get_boolean(state);
	g_variant_unref(state);
	state = g_action_get_state(action_color_cached);
	*rainbow = g_variant_get_boolean(state);
	g_variant_unref(state);
}

/* Tint the pixels that the mask excludes in red */
static void tint_row(guint32 *restrict px, const BYTE *restrict mask, guint n) {
#ifdef _OPENMP
#pragma omp simd
#endif
	for (guint x = 0; x < n; x++) {
		const guint32 m = mask[x], p = px[x];
		const guint32 r = (p >> 16) + (UCHAR_MAX - m);
		const guint32 g = (((p >> 8) & 0xFF) * m) >> 8;
		const guint32 b = ((p & 0xFF) * m) >> 8;
		px[x] = (r > UCHAR_MAX ? UCHAR_MAX : r) << 16 | g << 8 | b;
	}
}

/* Fill the buffers of all viewports of @fit, whose curves have been set up:
 * each channel and, for a colour image, the composite.  They are filled together
 * row by row: these are large buffers, and going over them again to make the
 * composite is what takes time.
 *
 * In lazy mode only mark the tiles dirty, the snapshot makes those it needs. */
static void fill_viewports(fits *fit) {
	const int nchan = isrgb(fit) ? 3 : 1;
	const int nviews = nchan == 3 ? 4 : 1;
	static const int vports[4] = { RED_VPORT, GREEN_VPORT, BLUE_VPORT, RGB_VPORT };
	struct image_view *view[4];

	gboolean negative, rainbow;
	get_view_toggles(&negative, &rainbow);

	/* Nothing of the views is kept from before the lock below: another
	 * allocation could replace their buffers in between. */
	for (int i = 0; i < nviews; i++) {
		view[i] = &gui.view[vports[i]];
		if (allocate_full_surface(view[i], fit))
			return;
	}

	g_mutex_lock(&gui.cairo_mutex);
	gboolean failed = FALSE;
	guint32 *dst[4] = { NULL };
	for (int i = 0; i < nviews; i++) {
		dst[i] = view[i]->lazy ? NULL : (guint32 *)view[i]->buf;
		failed |= !view[i]->lazy && !dst[i];
	}
	/* All views have the size of the image, so they are lazy together, unless a
	 * concurrent allocation has changed some; its own remap will follow. */
	if (!failed && dst[0]) {
		for (int i = 1; i < nviews; i++)
			failed |= !dst[i];
	}

	if (!failed && dst[0]) {
		// Mask overlay, which honours the panel's mask-view radio (§4.2)
		mask_t overlay_mask = { 0 };
		gboolean apply_mask =
		    (fit->mask_active && com.pref.gui.mask_tints_vports
		     && flis_get_displayed_mask(&overlay_mask));
		uint8_t *mask_u8 = NULL;
		uint16_t *mask_u16 = NULL;
		float *mask_f32 = NULL;
		int mask_bitpix = 0;

		if (apply_mask) {
			mask_bitpix = overlay_mask.bitpix;
			switch (mask_bitpix) {
				case 8:
					mask_u8 = (uint8_t *)overlay_mask.data;
					break;
				case 16:
					mask_u16 = (uint16_t *)overlay_mask.data;
					break;
				case 32:
					mask_f32 = (float *)overlay_mask.data;
					break;
				default:
					apply_mask = FALSE; // Invalid bitpix, disable mask
					break;
			}
		}

		BYTE rainbow_index[UCHAR_MAX + 1][3];
		if (rainbow)
			make_index_for_rainbow(rainbow_index);

		/* When the primaries of the image and the monitor match, the transform is
		 * in the curves already, otherwise it needs the three channels.  After a
		 * stretch that replaces the encoding curve it only makes sense for the
		 * composite (see display_pixel_transform()).
		 *
		 * The display transform lock is taken BEFORE the lookup and held until
		 * after the last use: display_pixel_transform() requires it, and it keeps
		 * clear_proofing_transforms() from deleting the handle in between.
		 * cairo_mutex is already held, which is the order used everywhere. */
		cmsHTRANSFORM icc_tf = NULL;
		if (current_image_color_managed() && !identical && !com.gui_icc.same_primaries) {
			lock_display_transform();
			icc_tf = display_pixel_transform();
			if (!icc_tf)
				unlock_display_transform();
		}
		const gboolean composite_only = gui.rendering_mode == STF_DISPLAY
			|| gui.rendering_mode == HISTEQ_DISPLAY;
		cmsHTRANSFORM channels_tf = composite_only ? NULL : icc_tf;
		cmsHTRANSFORM composite_tf = composite_only && nchan == 3 ? icc_tf : NULL;

		const display_curve curve = current_display_curve(fit, negative);
		const guint width = fit->rx, height = fit->ry;

#ifdef _OPENMP
#pragma omp parallel num_threads(com.max_thread)
#endif
		{
			BYTE *bytes = malloc((size_t)width * 4);
			BYTE *mask_row = bytes ? bytes + 3 * (size_t)width : NULL;
			if (!bytes) {
				PRINT_ALLOC_ERR;
#ifdef _OPENMP
#pragma omp atomic write
#endif
				failed = TRUE;
			}
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
			for (guint y = 0; y < height; y++) {
				if (!bytes)
					continue;
				const size_t from = (size_t)y * width;
				const size_t to = (size_t)(height - 1 - y) * width;
				BYTE *plane[3] = { bytes, bytes + width, bytes + 2 * (size_t)width };

				for (int c = 0; c < nchan; c++)
					display_remap_row(fit, c, from, width, &curve, plane[c]);
				if (channels_tf) {
					for (int c = nchan; c < 3; c++)
						memcpy(plane[c], plane[0], width);
					cmsDoTransformLineStride(channels_tf, bytes, bytes, width, 1,
							width * 3, width * 3, width, width);
				}
				if (apply_mask) {
					if (mask_u8)
						memcpy(mask_row, mask_u8 + from, width);
					else if (mask_u16)
						for (guint x = 0; x < width; x++)
							mask_row[x] = mask_u16[from + x] >> 8;
					else
						for (guint x = 0; x < width; x++)
							mask_row[x] = (BYTE)(mask_f32[from + x] * UCHAR_MAX);
				}

				for (int c = 0; c < nchan; c++) {
					guint32 *row = dst[c] + to;
					if (rainbow) {
						for (guint x = 0; x < width; x++) {
							const BYTE *rgb = rainbow_index[plane[c][x]];
							row[x] = rgb[0] << 16 | rgb[1] << 8 | rgb[2];
						}
					} else display_pack_grey(plane[c], row, width);
					if (apply_mask)
						tint_row(row, mask_row, width);
				}
				if (nchan < 3)
					continue;

				/* The composite takes a channel from each of the others, which
				 * are still in the cache. */
				const guint32 *r = dst[0] + to, *g = dst[1] + to, *b = dst[2] + to;
				guint32 *rgb = dst[3] + to;
				if (composite_tf) {
					for (guint x = 0; x < width; x++) {
						plane[0][x] = (r[x] >> 16) & 0xFF;
						plane[1][x] = (g[x] >> 8) & 0xFF;
						plane[2][x] = b[x] & 0xFF;
					}
					cmsDoTransformLineStride(composite_tf, bytes, bytes, width, 1,
							width * 3, width * 3, width, width);
					display_pack_rgb(plane[0], plane[1], plane[2], rgb, width);
				} else {
#ifdef _OPENMP
#pragma omp simd
#endif
					for (guint x = 0; x < width; x++)
						rgb[x] = (r[x] & 0xFF0000) | (g[x] & 0xFF00) | (b[x] & 0xFF);
				}
			}
			free(bytes);
		}
		if (icc_tf)
			unlock_display_transform();
	}

	if (!failed)
		for (int i = 0; i < nviews; i++)
			view_refresh_tile_textures(view[i]);
	g_mutex_unlock(&gui.cairo_mutex);
	if (failed)
		return;

	// both are self-locking and must be called after our unlock
	for (int i = 0; i < nviews; i++) {
		invalidate_image_render_cache(vports[i]);
		if (vports[i] != RGB_VPORT)
			test_and_allocate_reference_image(vports[i]);
	}
}

static int make_hd_index_for_current_display(int vport) {
	float slope;
	int i;
	BYTE *index;
	float pxl;
	/* (Re)allocate if the bit depth no longer matches the LUT size, or if the
	 * LUTs were never allocated: HD mode can be enabled while a non-float
	 * image is displayed, in which case allocation is deferred to here. */
	if (gui.hd_remap_max != 1 << com.pref.hd_bitdepth || !gui.hd_remap_index[0]
			|| !gui.hd_remap_index[1] || !gui.hd_remap_index[2]) {
		allocate_hd_remap_indices();
		if (!gui.use_hd_remap)
			return 1;	// allocation failed, HD mode has been switched off
	}

	/* initialization of data required to build the remap_index
	 *
	 * The HD remap curve is only used with STF rendering mode
	 * as it is the only mode that results in a slope steep enough
	 * to cause noticeable quantization of levels */
	slope = UCHAR_MAX_SINGLE;
	/************* Building the HD remap_index **************/
	siril_log_debug("Rebuilding HD remap_index\n");
	int target_index = gui.rendering_mode == STF_DISPLAY && gui.use_hd_remap && gui.unlink_channels ? vport : 0;
	index = gui.hd_remap_index[target_index];

	for (i = 0; i <= gui.hd_remap_max; i++) {
		pxl = (float) i / gui.hd_remap_max;
		index[i] = roundf_to_BYTE((MTFp(pxl, stf[target_index])) * slope);
		// check for maximum overflow, given that df/di > 0. Should not happen with round_to_BYTE
		if (index[i] == UCHAR_MAX)
			break;
	}
	if (i != gui.hd_remap_max + 1) {
		/* no more computation needed, just fill with max value */
		for (++i; i <= gui.hd_remap_max; i++)
			index[i] = UCHAR_MAX;
	}
	return 0;
}

/* Builds gui.remap_index[vport] for the current display mode and levels.
 *
 * This does NOT compose the display transform into the result: the caller owns
 * that, because all three channels are composed together in a single transform
 * (see remap_all_vports()). Only remap_all_vports() ever needs it - remap() is
 * dispatched for STF and HISTEQ alone, neither of which is composed.
 *
 * If fidx is non-NULL it receives the stretch output before quantisation,
 * normalised to [0, 1], for the caller to compose from. */
static int make_index_for_current_display(int vport, float *fidx, fits *fit) {
	g_mutex_lock(&com.mutex);
	WORD lo = gui.lo;
	WORD hi = gui.hi;
	g_mutex_unlock(&com.mutex);
	float slope, delta = hi - lo;
	int i;
	BYTE *index;
	float pxl;
	/* initialization of data required to build the remap_index */
	switch (gui.rendering_mode) {
		case LINEAR_DISPLAY:
			slope = UCHAR_MAX_SINGLE / delta;
			break;
		case LOG_DISPLAY:
			slope = fabsf(UCHAR_MAX_SINGLE / logf(delta * 0.1f));
			break;
		case SQRT_DISPLAY:
			slope = UCHAR_MAX_SINGLE / sqrtf(delta);
			break;
		case SQUARED_DISPLAY:
			slope = UCHAR_MAX_SINGLE / SQR(delta);
			break;
		case ASINH_DISPLAY:
			slope = UCHAR_MAX_SINGLE / asinhf(delta * 0.001f);
			break;
		case STF_DISPLAY:
			slope = UCHAR_MAX_SINGLE;
			break;
		default:
			return INDEX_UNSUPPORTED;
	}
	/* The STF ignores the levels */
	const gboolean same_levels = gui.rendering_mode == STF_DISPLAY
		|| (lo == last_lo && hi == last_hi && gui.cut_over == last_cut_over);
	if (!(slope == last_pente && same_levels && gui.rendering_mode == last_mode))
		com.gui_icc.profile_changed = TRUE;

	if ((gui.rendering_mode != HISTEQ_DISPLAY && gui.rendering_mode != STF_DISPLAY) &&
			slope == last_pente && gui.rendering_mode == last_mode && !com.gui_icc.profile_changed) {
		siril_log_debug("Re-using previous gui.remap_index\n");
		return INDEX_REUSED;
	}

	/************* Building the remap_index **************/
	siril_log_debug("Rebuilding gui.remap_index %d\n", vport);
	/* Indexes stf[], not the LUT slots — unlinked STF has a midtones balance
	 * per channel.  Deliberately not lut_slot_for_channel(), which answers a
	 * different question and also fires for HISTEQ (which never reaches here). */
	int target_index = gui.rendering_mode == STF_DISPLAY && gui.unlink_channels ? vport : 0;
	index = gui.remap_index[vport];

	/* The low level is part of the curve: the index is the value of the pixel */
	const int offset = gui.rendering_mode == STF_DISPLAY ? 0 : lo;
	for (int pixel = 0; pixel <= USHRT_MAX; pixel++) {
		i = pixel > offset ? pixel - offset : 0;
		float val;
		switch (gui.rendering_mode) {
			case LOG_DISPLAY:
				// ln(5.56*10^110) = 255
				/* i < 10 avoids null and negative values */
				val = i < 10 ? 0.f : logf((float) i / 10.f) * slope; //10.f is arbitrary: good matching with ds9
				break;
			case SQRT_DISPLAY:
				// sqrt(2^16) = 2^8
				val = sqrtf((float) i) * slope;
				break;
			case SQUARED_DISPLAY:
				// pow(2^4,2) = 2^8
				val = SQR((float)i) * slope;
				break;
			case ASINH_DISPLAY:
				// asinh(2.78*10^110) = 255
				val = asinhf((float) i / 1000.f) * slope; //1000.f is arbitrary: good matching with ds9, could be asinhf(a*Q*i)/Q
				break;
			case LINEAR_DISPLAY:
				val = (float) i * slope;
				break;
			case STF_DISPLAY:
				pxl = (fit->orig_bitpix == BYTE_IMG ?
						(float) i / UCHAR_MAX_SINGLE :
						(float) i / USHRT_MAX_SINGLE);
				val = (MTFp(pxl, stf[target_index])) * slope;
				break;
			default:
				return INDEX_UNSUPPORTED;
		}
		index[pixel] = roundf_to_BYTE(val);
		if (fidx)
			fidx[pixel] = set_float_in_interval(val * (1.f / UCHAR_MAX_SINGLE), 0.f, 1.f);
		if (index[pixel] == UCHAR_MAX) {
			/* the curve only goes up: no more computation needed */
			for (++pixel; pixel <= USHRT_MAX; pixel++) {
				index[pixel] = UCHAR_MAX;
				if (fidx)
					fidx[pixel] = 1.f;
			}
		}
	}
	/* The display transform is no longer composed in here: it is applied by
	 * the caller to the float LUT (fidx), once for all three channels, so
	 * that it is not quantised to 8 bits first. See remap_all_vports(). */

	/* The FLIS GPU compose tiles bake this LUT into their pixels; a
	 * rebuilt LUT with unchanged lo/hi (mode switch, ICC change) would
	 * otherwise leave stale tiles on screen. */
	flis_gpu_compose_bump_lut_stamp();


	last_pente = slope;
	last_mode = gui.rendering_mode;
	last_lo = lo;
	last_hi = hi;
	last_cut_over = gui.cut_over;
	return INDEX_BUILT;
}

static int make_index_for_rainbow(BYTE index[][3]) {
	int i;
	double h, s, v, r, g, b;

	for (i = 0; i < UCHAR_MAX + 1; i++) {
		r = g = b = (double) i / UCHAR_MAX_DOUBLE;
		rgb_to_hsv(r, g, b, &h, &s, &v);
		double off = 300.0 / 360.0; /* Arbitrary: we want h from 300 to 0 deg */
		h = (off - (double) i * (off / UCHAR_MAX_DOUBLE));
		s = 1.;
		v = 1.; /* Saturation and Value are set to 100% */
		hsv_to_rgb(h, s, v, &r, &g, &b);
		index[i][0] = round_to_BYTE(r * UCHAR_MAX_DOUBLE);
		index[i][1] = round_to_BYTE(g * UCHAR_MAX_DOUBLE);
		index[i][2] = round_to_BYTE(b * UCHAR_MAX_DOUBLE);
	}
	return 0;
}

/*****************************************************************************
 * ^ ^ ^ above:     R E M A P P I N G     I M A G E     D A T A        ^ ^ ^ *
 *                                                                           *
 * v v v below:          R E D R A W I N G     W I D G E T S           v v v *
 *****************************************************************************/

typedef struct label_point_struct {
	double x, y, ra, dec, angle;
	gboolean isRA;
	int border;
} label_point;

static void request_gtk_redraw_of_cvport() {
	//siril_log_debug("image redraw requested (vport %d)\n", gui.cvport);
	GtkWidget *widget = gui.view[gui.cvport].drawarea;
	gtk_widget_queue_draw(widget);
}

/* GTK4 has no signal-block facility on the draw_func / snapshot vfunc.
 * Use an atomic flag the renderers consult to short-circuit drawing while
 * a worker repaints the buffers. */
static gint drawarea_handlers_blocked;

/* Forward declarations for overlay-drawing helpers used by both the
 * legacy redraw_drawingarea path and the new SirilImageView::snapshot path
 * below.  All are defined later in this file. */
static void draw_empty_image(const draw_data_t* dd);
static void draw_selection(const draw_data_t* dd);
static void draw_roi(const draw_data_t *dd);
static void draw_cut_line(const draw_data_t* dd);
static void draw_measurement_line(const draw_data_t* dd);
static void draw_in_progress_poly(const draw_data_t* dd);
static void draw_user_polygons(const draw_data_t* dd);
static void draw_stars(const draw_data_t* dd);
static void draw_wcs_grid(const draw_data_t* dd);
static void draw_wcs_disto(const draw_data_t *dd);
static void draw_annotates(const draw_data_t* dd);
static void draw_analysis(const draw_data_t *dd);
static void draw_brg_boxes(const draw_data_t* dd);
static void draw_regframe(const draw_data_t* dd);
static void draw_rgb_centers(const draw_data_t* dd);
static void draw_mpp_aps(const draw_data_t* dd);

/* ── SirilImageView: GTK4 snapshot-based image viewport ───────────────────
 *
 * This widget replaces GtkDrawingArea for the five image viewports.  Its
 * snapshot() vfunc renders the image via gtk_snapshot_append_scaled_texture
 * (from a GdkMemoryTexture that wraps view->buf) and overlays via
 * gtk_snapshot_append_cairo, so the image flows through GSK to the GPU
 * compositor while the existing Cairo overlay drawing code remains
 * unchanged.
 *
 * The disp_surface cache and the Cairo full_surface → disp_surface compose
 * pass that the legacy redraw_drawingarea path uses are bypassed here —
 * GSK already caches its render-node tree between frames, so panning and
 * zooming don't re-walk pixel data.  The legacy Cairo path is retained for
 * add_image_and_label_to_cairo (used by the snapshot-save feature). */

struct _SirilImageView {
	GtkWidget parent_instance;
};

G_DEFINE_FINAL_TYPE(SirilImageView, siril_image_view, GTK_TYPE_WIDGET)

static void siril_image_view_snapshot(GtkWidget *widget, GtkSnapshot *snapshot);

static void siril_image_view_class_init(SirilImageViewClass *klass) {
	GtkWidgetClass *widget_class = GTK_WIDGET_CLASS(klass);
	widget_class->snapshot = siril_image_view_snapshot;
}

static void siril_image_view_init(SirilImageView *self) {
	gtk_widget_set_focusable(GTK_WIDGET(self), TRUE);
}

void siril_image_view_register(void) {
	g_type_ensure(SIRIL_TYPE_IMAGE_VIEW);
}

/* Snapshot vfunc — see redraw_drawingarea for the legacy Cairo equivalent.
 * The two share the overlay-drawing call sequence; only the image draw
 * differs (snapshot append_texture vs Cairo set_source_surface + paint). */
static void siril_image_view_snapshot(GtkWidget *widget, GtkSnapshot *snapshot) {
	if (g_atomic_int_get(&drawarea_handlers_blocked))
		return;

	int vport = match_drawing_area_widget(widget, TRUE);
	if (vport < 0)
		return;

	const int width  = gtk_widget_get_width(widget);
	const int height = gtk_widget_get_height(widget);
	if (width <= 0 || height <= 0)
		return;

	image_display_init_statics();

	g_mutex_lock(&gui.cairo_mutex);
	const gboolean has_image = (gui.view[vport].tiles != NULL);
	g_mutex_unlock(&gui.cairo_mutex);

	/* GTK4 doesn't auto-clip a widget's snapshot tree to its allocation —
	 * append_texture with a transform that extends past the widget bounds
	 * will paint over neighbouring widgets.  Push a clip rectangle that
	 * matches our allocation, covering both the texture pass and the
	 * Cairo overlay below. */
	gtk_snapshot_push_clip(snapshot,
		&GRAPHENE_RECT_INIT(0, 0, (float)width, (float)height));

	if (!has_image) {
		/* No image loaded: route to the existing Cairo "splash" code via
		 * a snapshot Cairo subnode. */
		cairo_t *cr = gtk_snapshot_append_cairo(snapshot,
			&GRAPHENE_RECT_INIT(0, 0, width, height));
		draw_data_t dd = { 0 };
		dd.cr = cr;
		dd.vport = vport;
		dd.window_width = width;
		dd.window_height = height;
		draw_empty_image(&dd);
		cairo_destroy(cr);
		gtk_snapshot_pop(snapshot);
		return;
	}

	/* Recompute display_matrix from current zoom/offset (matches the
	 * legacy path before draw_main_image runs). */
	adjust_vport_size_to_image();

	/* Compute the image-space rectangle currently visible in the widget
	 * by inverting the display matrix on the widget corners.  Tiles
	 * outside this rect are skipped — both to avoid wasted GPU upload
	 * (eager mode) and to avoid eager materialisation (lazy mode). */
	cairo_matrix_t inv = gui.display_matrix;
	cairo_matrix_invert(&inv);
	double cx[4] = { 0, (double)width, (double)width, 0 };
	double cy[4] = { 0, 0, (double)height, (double)height };
	double vis_xmin = +1e30, vis_ymin = +1e30, vis_xmax = -1e30, vis_ymax = -1e30;
	for (int i = 0; i < 4; i++) {
		double x = cx[i], y = cy[i];
		cairo_matrix_transform_point(&inv, &x, &y);
		if (x < vis_xmin) vis_xmin = x;
		if (y < vis_ymin) vis_ymin = y;
		if (x > vis_xmax) vis_xmax = x;
		if (y > vis_ymax) vis_ymax = y;
	}

	/* Walk the tile grid under the mutex.  Materialise dirty/missing
	 * tiles in lazy mode (skipped automatically in eager mode where they
	 * were filled by view_refresh_tile_textures_eager at remap time).
	 * Take refs on every texture we intend to draw so a concurrent remap
	 * can't free them out from under the snapshot. */
	g_mutex_lock(&gui.cairo_mutex);
	struct image_view *view = &gui.view[vport];
	const int tile_dim  = view->tile_dim;
	const int tile_cols = view->tile_cols;
	const int tile_rows = view->tile_rows;
	const int img_w     = view->buf_stride / 4;
	const int img_h     = view->buf_height;
	const gboolean suppressed = g_atomic_int_get(&gui.suppress_drawarea_redraw);

	/* Zoom-aware mip selection: at strong zoom-outs we materialise tiles
	 * at a downsampled resolution so resident bytes track what's actually
	 * visible (see compute_target_mip).  Eager mode (single-tile images)
	 * stays at mip 0 — there's no memory pressure to relieve.
	 *
	 * Once the entire image fits inside the window (zoom ≤ zoom_fit) no
	 * finer mip will reveal more pixels, so cap the effective zoom at
	 * zoom_fit.  This prevents the visible "jerk" of a re-materialise on
	 * every octave of further zoom-out past the fit boundary — at that
	 * point GSK's TRILINEAR pyramid handles the remaining downscale
	 * cheaply on the GPU. */
	const double zoom_now = get_zoom_val();
	double zoom_effective = zoom_now;
	if (img_w > 0 && img_h > 0) {
		const double zoom_fit = MIN((double)width  / img_w,
		                            (double)height / img_h);
		if (zoom_effective < zoom_fit) zoom_effective = zoom_fit;
	}
	const int target_mip = view->lazy
		? fit_target_mip_to_budget(view, compute_target_mip(zoom_effective),
			zoom_effective, vis_xmax - vis_xmin, vis_ymax - vis_ymin)
		: 0;

	/* Record the render state the materialise worker can't query itself off
	 * the main thread: the zoom-derived target mip, and the negative-view flag
	 * (GAction lookup is main-thread-only).  Captured under cairo_mutex so the
	 * worker reads a consistent pair. */
	if (view->lazy) {
		view->wk_target_mip = target_mip;
		gboolean neg_now = FALSE;
		GAction *an = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win),
		                                         "negative-view");
		if (an) {
			GVariant *st = g_action_get_state(an);
			neg_now = g_variant_get_boolean(st);
			g_variant_unref(st);
		}
		view->render_neg = neg_now;
		GAction *ac = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win),
		                                         "color-map");
		if (ac) {
			GVariant *st = g_action_get_state(ac);
			view->render_rainbow = g_variant_get_boolean(st);
			g_variant_unref(st);
		}
	}

	GdkTexture **tiles_snapshot = NULL;
	int n_work = 0;                /* count of visible tiles dirty / missing / too coarse */
	gboolean any_missing = FALSE;  /* a visible tile has no texture at all */
	if (view->tiles && tile_cols > 0 && tile_rows > 0) {
		tiles_snapshot = g_new0(GdkTexture *, tile_cols * tile_rows);

		/* Single pass over the tile grid.  We NEVER materialise on the render
		 * thread — a full-resolution tile re-fill is far too slow to do during
		 * a frame on a big image.  Instead we ref and display whatever texture
		 * each visible tile already has (even a stale/dirty one from the
		 * previous LUT, or a too-coarse one from a prior zoom — both beat a
		 * blank or a blurry proxy), record whether anything needs the worker,
		 * and whether any tile is entirely missing (the only case needing the
		 * proxy backdrop). */
		gboolean have_vis = FALSE;
		int vtx0 = 0, vty0 = 0, vtx1 = 0, vty1 = 0;
		for (int ty = 0; ty < tile_rows; ty++) {
			for (int tx = 0; tx < tile_cols; tx++) {
				const int x0 = tx * tile_dim;
				const int y0 = ty * tile_dim;
				/* Display-space y → image-space y is flipped, but the
				 * visible rect was computed in image-space, so the tile's
				 * stored display position (x0, y0) and visible bounds
				 * compare directly. */
				if (x0 + tile_dim < vis_xmin) continue;
				if (y0 + tile_dim < vis_ymin) continue;
				if (x0 > vis_xmax) continue;
				if (y0 > vis_ymax) continue;
				if (!have_vis) {
					vtx0 = vtx1 = tx; vty0 = vty1 = ty; have_vis = TRUE;
				} else {
					if (tx < vtx0) vtx0 = tx;
					if (tx > vtx1) vtx1 = tx;
					if (ty < vty0) vty0 = ty;
					if (ty > vty1) vty1 = ty;
				}
				struct image_tile *t = &view->tiles[ty * tile_cols + tx];
				if (view->lazy && !suppressed) {
					if (t->dirty || !t->texture
					    || !tile_mip_acceptable(t->mip, target_mip)
					    || tile_mip_too_fine(t->mip, target_mip))
						n_work++;
					if (!t->texture)
						any_missing = TRUE;
				}
				if (t->texture) {
					tiles_snapshot[ty * tile_cols + tx] = t->texture;
					g_object_ref(t->texture);
					t->last_used = ++view->lazy_epoch;
				}
			}
		}

		/* Hand the visible range to the worker so it only works on-screen. */
		view->vis_tx0 = vtx0; view->vis_ty0 = vty0;
		view->vis_tx1 = vtx1; view->vis_ty1 = vty1;
		view->vis_valid = have_vis;
	}
	g_mutex_unlock(&gui.cairo_mutex);

	if (tiles_snapshot && img_w > 0 && img_h > 0) {
		gtk_snapshot_save(snapshot);

		const double xx = gui.display_matrix.xx;
		const double yy = gui.display_matrix.yy;

		/* Device (logical -> physical) scale of the surface: 2.0 on a macOS
		 * Retina display, a fractional value (e.g. 1.25) under Wayland
		 * fractional scaling, 1.0 on a plain display.  We fold it into the
		 * per-node rects below so the TextureScaleNode rasterises straight
		 * at physical resolution; otherwise GSK applies this residual scale
		 * with its default (linear) filter, softening the image at every
		 * zoom - independently of the zoom-into-rect trick described next. */
		double ds = 1.0;
		GtkNative *native = gtk_widget_get_native(widget);
		if (native) {
			GdkSurface *surface = gtk_native_get_surface(native);
			if (surface)
				ds = gdk_surface_get_scale(surface);
		}
		if (!(ds > 0.0))
			ds = 1.0;

		/* We deliberately do NOT apply gtk_snapshot_scale(xx, yy) here and
		 * pass image-space rects.  Doing so makes the TextureScaleNode's
		 * rect equal to the mip-0 texture size (a no-op scale), so its
		 * GskScalingFilter is ignored - GSK then upscales to widget-space
		 * via the ambient transform with the renderer's default (linear)
		 * filter, blurring pixel edges at zoom > 1.  Instead we push the
		 * zoom into the per-tile rect dimensions, so the TextureScaleNode
		 * itself does the rasterise-and-scale and NEAREST is honoured. */
		gtk_snapshot_translate(snapshot,
			&GRAPHENE_POINT_INIT((float)gui.display_matrix.x0,
			                      (float)gui.display_matrix.y0));

		/* The remap writes rows bottom-up so that the image renders
		 * top-down on screen — except in the livestacking TOP-DOWN case,
		 * where the buffer is stored top-down and needs a y-flip.  The
		 * flip is now done in widget-space (after the per-tile rect has
		 * had `yy` folded in), so the translate distance is yy*img_h. */
		if (livestacking_is_started()
		    && !g_strcmp0(gfit->keywords.row_order, "TOP-DOWN")) {
			gtk_snapshot_translate(snapshot,
				&GRAPHENE_POINT_INIT(0.0f, (float)(yy * img_h)));
			gtk_snapshot_scale(snapshot, 1.0f, -1.0f);
		}

		/* Compensate the device scale on the snapshot transform, then fold
		 * it into the rect dimensions (sx/sy below): the inverse scale keeps
		 * on-screen geometry identical while the rects now express physical
		 * pixels, so the TextureScaleNode does its rasterise-and-scale at the
		 * true screen resolution and `filter` is honoured to the pixel.  Note
		 * the livestacking y-flip translate above stays in logical space — it
		 * is applied before this inverse scale. */
		if (ds != 1.0)
			gtk_snapshot_scale(snapshot, (float)(1.0 / ds), (float)(1.0 / ds));
		const double sx = xx * ds;
		const double sy = yy * ds;

		const double zoom = get_zoom_val();
		/* TRILINEAR for downscale: mipmap pre-filtering gives correct
		 * antialiasing.  The wider SIRIL_TILE_GUARD masks the per-tile
		 * pyramid discontinuity that LINEAR was a band-aid for —
		 * adjacent tiles' boundary mip-texels are now built from the
		 * same source range at every mipmap level up to log2(GUARD).
		 * NEAREST at zoom ≥ 1 preserves individual-pixel display when
		 * zoomed in (matches the legacy behaviour). */
		const GskScalingFilter filter = (zoom < 1.0)
			? GSK_SCALING_FILTER_TRILINEAR
			: GSK_SCALING_FILTER_NEAREST;

		/* FLIS GPU compose dispatch (stage 3.2 + groups/sparse from
		 * §3.3): if every layer in the stack is GPU-compatible (no
		 * CHROMA blend, all blend modes GSK-translatable — see
		 * flis_gpu_compose_compatible; sparse/offset base layers are
		 * fine, a canvas_bg colour node bottoms the blend chain),
		 * composite via GSK push_blend per layer.  Each layer becomes a per-tile GdkTexture cache,
		 * reused across redraws.  Property-only changes (opacity /
		 * blend mode / visibility toggle) cost zero texture work;
		 * only the snapshot tree differs.
		 *
		 * Falls back to the per-tile path below for plain FITS, for
		 * FLIS with any unsupported layer, or when only one layer is
		 * present (tile path is already efficient for single-image
		 * display).  The §3.1 CPU composite continues to fill the
		 * tile buffers as a safety net for the fallback case.
		 *
		 * Only the RGB vport shows the full-colour composite; the
		 * R/G/B channel vports must show a single channel of it, which
		 * the GPU compose tree cannot produce — those keep the tile
		 * path (whose buffers come from the CPU composite remap).  A
		 * non-chromatic stack composes to R=G=B so the GPU tree is
		 * valid on its single B&W vport too.  The mask vport never
		 * shows the composite.
		 *
		 * All on-screen rects use sx/sy (= xx/yy * device-scale ds):
		 * the snapshot carries a 1/ds inverse scale (above), so rect
		 * dimensions must express physical pixels for the
		 * TextureScaleNode to rasterise at true screen resolution. */
		gboolean used_gpu_compose = FALSE;
		/* Display modes the GPU bake cannot express — negative view,
		 * per-channel (unlinked) LUTs, HD remap, and an active soft-proof
		 * transform — fall back to the CPU composite + tile path, which
		 * applies them per-pixel.  So do the colour map and histogram
		 * equalisation (which has one LUT per channel). */
		gboolean gpu_display_state_ok = TRUE;
		if (curves_differ_per_channel())
			gpu_display_state_ok = FALSE;
		/* The composite is float whatever the layers are. */
		if (gui.rendering_mode == STF_DISPLAY && gui.use_hd_remap)
			gpu_display_state_ok = FALSE;
		/* Mirror the tile path's per-pixel ICC gate (see materialise_tile):
		 * whenever the tile path may apply a display transform, the GPU bake
		 * — which cannot express it — must not be used.  Testing the managed
		 * flag rather than com.gui_icc.proofing_transform also covers the
		 * gamut-only (linked STF) case where the full transform may be absent,
		 * and avoids reading a cms handle without the display transform lock. */
		if (current_image_color_managed() && !identical
		    && !com.gui_icc.same_primaries)
			gpu_display_state_ok = FALSE;
		if (gpu_display_state_ok && imgdisp_app_win) {
			GAction *action_neg = g_action_map_lookup_action(
					G_ACTION_MAP(imgdisp_app_win), "negative-view");
			if (action_neg) {
				GVariant *st = g_action_get_state(action_neg);
				if (g_variant_get_boolean(st))
					gpu_display_state_ok = FALSE;
				g_variant_unref(st);
			}
			GAction *action_map = g_action_map_lookup_action(
					G_ACTION_MAP(imgdisp_app_win), "color-map");
			if (action_map) {
				GVariant *st = g_action_get_state(action_map);
				if (g_variant_get_boolean(st))
					gpu_display_state_ok = FALSE;
				g_variant_unref(st);
			}
		}
		if (gpu_display_state_ok && is_current_image_flis() && flis_stack_reader_trylock()) {
			/* M-F12: the predicate and the render both walk the layer
			 * list and read layer pixel buffers — hold the stack reader
			 * lock across the whole span so a worker hook cannot free a
			 * layer mid-render.  Order: stack → g_cache_mutex (taken
			 * inside the render).  TRYLOCK (see flis_composite_ensure_built):
			 * a long layer operation holds the writer lock throughout, and
			 * blocking here would freeze the display for its whole duration.
			 * On contention the tile path below draws the last composite. */
			if (flis_layer_count() >= 2 && (vport == RGB_VPORT
			     || (vport != MASK_VPORT && !flis_composite_is_chromatic()))
			    && flis_gpu_compose_compatible(com.uniq->layers)) {
				guint canvas_w = flis_canvas_rx();
				guint canvas_h = flis_canvas_ry();
				graphene_rect_t dst = GRAPHENE_RECT_INIT(
					0.0f, 0.0f,
					(float)(canvas_w * sx),
					(float)(canvas_h * sy));
				/* Pass the canvas-space visible rect so the GPU compose
				 * path can cull per-layer tiles that fall outside the
				 * viewport (§3.3 slice 3). */
				graphene_rect_t vis_canvas = GRAPHENE_RECT_INIT(
					(float)vis_xmin, (float)vis_ymin,
					(float)(vis_xmax - vis_xmin),
					(float)(vis_ymax - vis_ymin));
				used_gpu_compose = flis_gpu_compose_render(snapshot,
					com.uniq->layers, canvas_w, canvas_h, &dst,
					&vis_canvas, filter);
			}
			flis_stack_reader_unlock();
		}

		if (used_gpu_compose) {
			release_unused_cpu_tiles(vport);
		} else {
			GdkTexture *proxy_ref = NULL;
			int proxy_img_w = 0, proxy_img_h = 0;  /* image area the proxy covers */
			if (n_work > 0)
				proxy_ref = refresh_cpu_tiles(vport, n_work, any_missing,
				                              &proxy_img_w, &proxy_img_h);

			/* Proxy backdrop: a single scaled-texture node covering the whole
			 * image, drawn *under* the real tiles.  Any visible tile that hasn't
			 * been materialised yet (fast zoom-out) shows the low-res proxy here
			 * instead of a hole; the refine idle then paints sharp tiles over it
			 * frame by frame.  Same widget-space rect convention as the tiles. */
			if (proxy_ref) {
				gtk_snapshot_append_scaled_texture(snapshot, proxy_ref, filter,
					&GRAPHENE_RECT_INIT(0.0f, 0.0f,
						(float)(proxy_img_w * sx), (float)(proxy_img_h * sy)));
				g_object_unref(proxy_ref);
			}

			for (int ty = 0; ty < tile_rows; ty++) {
				for (int tx = 0; tx < tile_cols; tx++) {
					GdkTexture *tile = tiles_snapshot[ty * tile_cols + tx];
					if (!tile) continue;
					/* Rect is in WIDGET-SPACE (post-translate): image-space
					 * coords multiplied by the per-axis zoom.  This makes
					 * rect_size != texture_size at any zoom ≠ 1, so GSK's
					 * TextureScaleNode rasteriser is what scales the texture
					 * — and `filter` actually applies. */
					int x0, y0, tw_unused, th_unused, tex_w_img, tex_h_img;
					tile_dims_padded(view, tx, ty, &x0, &y0, &tw_unused,
						&th_unused, &tex_w_img, &tex_h_img);
					gtk_snapshot_append_scaled_texture(snapshot, tile, filter,
						&GRAPHENE_RECT_INIT(
							(float)(x0 * sx),
							(float)(y0 * sy),
							(float)(tex_w_img * sx),
							(float)(tex_h_img * sy)));
				}
			}
		}

		gtk_snapshot_restore(snapshot);
	}
	if (tiles_snapshot) {
		for (int i = 0; i < tile_cols * tile_rows; i++) {
			if (tiles_snapshot[i]) g_object_unref(tiles_snapshot[i]);
		}
		g_free(tiles_snapshot);
	}

	/* Overlays: open a Cairo subnode covering the full widget, apply
	 * display_matrix so overlay drawing functions operate in image-space
	 * (matches what redraw_drawingarea sets up). */
	cairo_t *cr = gtk_snapshot_append_cairo(snapshot,
		&GRAPHENE_RECT_INIT(0, 0, width, height));
	cairo_transform(cr, &gui.display_matrix);

	draw_data_t dd = { 0 };
	dd.cr = cr;
	dd.vport = vport;
	dd.window_width = width;
	dd.window_height = height;
	dd.zoom = get_zoom_val();
	dd.image_width = gfit->rx;
	dd.image_height = gfit->ry;
	dd.filter = (dd.zoom < 1.0) ? CAIRO_FILTER_GOOD : CAIRO_FILTER_NEAREST;

	static GAction *action_neg = NULL;
	if (action_neg == NULL)
		action_neg = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win), "negative-view");
	if (action_neg) {
		GVariant *state = g_action_get_state(action_neg);
		dd.neg_view = g_variant_get_boolean(state);
		g_variant_unref(state);
	}

	/* Same overlay sequence redraw_drawingarea uses, minus draw_main_image
	 * (which we've already rendered via the texture path above). */
	draw_selection(&dd);
	draw_roi(&dd);
	draw_cut_line(&dd);
	draw_measurement_line(&dd);
	draw_in_progress_poly(&dd);
	draw_user_polygons(&dd);
	g_mutex_lock(&com.mutex);
	draw_stars(&dd);
	g_mutex_unlock(&com.mutex);
	draw_wcs_grid(&dd);
	draw_wcs_disto(&dd);
	draw_annotates(&dd);
	draw_analysis(&dd);
	draw_brg_boxes(&dd);
	/* multipoint planetary alignment-point grid (active after Analyze) */
	draw_mpp_aps(&dd);
	draw_regframe(&dd);
	draw_rgb_centers(&dd);
	if (gui.draw_extra)
		gui.draw_extra(&dd);

	/* GTK3-equivalent: histogram_overlay_paint inherits the
	 * display_matrix transform that's been applied to cr above — this
	 * matches the legacy redraw_drawingarea behaviour and is what the
	 * widget-coords-vs-image-coords positioning expects. */
	histogram_overlay_paint(widget, cr);

	cairo_destroy(cr);

	gtk_snapshot_pop(snapshot);  /* matches push_clip at the top */
}


void block_drawarea_handlers(void) {
	g_atomic_int_set(&drawarea_handlers_blocked, 1);
}

void unblock_drawarea_handlers(void) {
	g_atomic_int_set(&drawarea_handlers_blocked, 0);
}

void install_drawarea_draw_funcs(void) {
	/* No-op in Phase 2: SirilImageView's snapshot vfunc is set at class
	 * init time, not per-instance.  Kept as an empty entry point so
	 * callbacks.c::initialize_all_GUI can keep calling it without a
	 * compile-time conditional. */
}

static void draw_empty_image(const draw_data_t* dd) {
	cairo_t *cr = dd->cr;
	guint width = dd->window_width;
	guint height = dd->window_height;
	guint pix_size = height / 3;
	guint offset;
#ifdef SIRIL_UNSTABLE
	offset = 32;
#else
	offset = 2;
#endif

	cairo_rectangle(cr, 0, 0, width, height);
	cairo_fill(cr);

	/* Render siril.svg via GTK4's paintable pipeline (works without the
	 * librsvg GdkPixbuf loader, which isn't installed on every system). */
	siril_cairo_paint_resource(cr, "/org/siril/ui/pixmaps/siril.svg",
	                           (width - pix_size) / 2,
	                           (height - pix_size) / offset,
	                           pix_size, pix_size);


	image_display_init_statics();
	/* Use the drawing area we're actually painting on (via dd's
	 * window_width/window_height) — the previous imgdisp_drawing_rgb
	 * lookup returned the RGB-tab drawingarea, which has no allocation
	 * when the user is on a different viewport tab, leading to
	 * scale=0 and invisible text. */
	GtkWidget *widget = imgdisp_drawing_rgb;
	(void) gtk_widget_get_state_flags(widget);
	PangoLayout *layout;
	gchar *msg;
	gdouble scale;
	GdkRGBA color;
	gint w, h;
	const gdouble alloc_w = (gdouble) width;
	const gdouble alloc_h = (gdouble) height;

	layout = gtk_widget_create_pango_layout(widget, NULL);

#ifdef SIRIL_UNSTABLE

	msg = g_strdup_printf(_("<big>Unstable Development Version</big>\n\n"
			    "<small>%c%s</small>\n"
				"<small>commit <tt>%s</tt></small>\n"
				"<small>Please test bugs against "
				"latest git master branch\n"
				"before reporting them.</small>"),
			toupper(PACKAGE_STRING[0]),
			(char *)PACKAGE_STRING + 1,
			SIRIL_GIT_VERSION_ABBREV);
	pango_layout_set_markup(layout, msg, -1);
	g_free(msg);
	pango_layout_set_alignment(layout, PANGO_ALIGN_CENTER);

	pango_layout_get_pixel_size(layout, &w, &h);

	scale = MIN((alloc_w / 2.0) / (gdouble) w,
	            (alloc_h / 2.0) / (gdouble) h / 2.0);
	if (scale <= 0.0) scale = 1.0;

	gtk_widget_get_color(widget, &color);
	gdk_cairo_set_source_rgba(cr, &color);

	cairo_move_to(cr, (alloc_w - (w * scale)) / 2,
	                  (alloc_h - (h * scale)) / 2);

#else
	msg = g_strdup_printf("%c%s", toupper(PACKAGE_STRING[0]), (char *)PACKAGE_STRING + 1);

	pango_layout_set_markup(layout, msg, -1);
	g_free(msg);
	pango_layout_set_alignment(layout, PANGO_ALIGN_CENTER);

	pango_layout_get_pixel_size(layout, &w, &h);

	scale = MIN((alloc_w / 4.0) / (gdouble) w,
	            (alloc_h / 4.0) / (gdouble) h / 4.0);
	if (scale <= 0.0) scale = 1.0;

	gtk_widget_get_color(widget, &color);
	gdk_cairo_set_source_rgba(cr, &color);

	cairo_move_to(cr, (alloc_w - (w * scale)) / 2,
	                  3 * (alloc_h - (h * scale)) / 4);

#endif /* SIRIL_UNSTABLE */
	cairo_scale(cr, scale, scale);

	pango_cairo_show_layout(cr, layout);

	g_object_unref(layout);
}

/* Compose the viewport image into dd->cr by painting each tile of
 * view->buf as a per-tile Cairo image surface (wrapping a sub-region of
 * the buffer via the buf row stride).  Used by add_image_and_label_to_cairo
 * for the snapshot-save / copy-to-clipboard path.  On-screen drawing
 * goes through SirilImageView::snapshot instead.
 *
 * After this returns the cr's transform has display_matrix applied so
 * subsequent overlay drawing operates in image-space — matching the
 * legacy convention. */
static void draw_vport(const draw_data_t* dd) {
	g_mutex_lock(&gui.cairo_mutex);
	struct image_view *view = &gui.view[dd->vport];
	const int img_w = view->buf_stride > 0 ? view->buf_stride / 4 : 0;
	const int img_h = view->buf_height;
	const int tile_cols = view->tile_cols;
	const int tile_rows = view->tile_rows;
	const int buf_stride = view->buf_stride;

	if (img_w <= 0 || img_h <= 0 || !view->tiles) {
		g_mutex_unlock(&gui.cairo_mutex);
		return;
	}

	cairo_save(dd->cr);
	cairo_transform(dd->cr, &gui.display_matrix);

	if (livestacking_is_started()
	    && !g_strcmp0(gfit->keywords.row_order, "TOP-DOWN")) {
		cairo_translate(dd->cr, 0.0, (double)img_h);
		cairo_scale(dd->cr, 1.0, -1.0);
	}

	/* Walk the tile grid, painting each as a separate Cairo image
	 * surface.  In eager mode the surface wraps a sub-region of
	 * view->buf via the full row stride.  In lazy mode the tile is
	 * materialised on demand, the surface wraps its compact data block
	 * with a per-tile stride.  Painting + destroying the surface
	 * synchronously means cairo never holds on to view bytes past the
	 * fill, so the LRU eviction policy is free to reclaim them. */
	for (int ty = 0; ty < tile_rows; ty++) {
		for (int tx = 0; tx < tile_cols; tx++) {
			/* Use the PADDED dims (tex_w × tex_h, which include up to
			 * SIRIL_TILE_GUARD pixels of overlap with the right /
			 * bottom neighbour) as both the source-surface size and
			 * the destination rectangle.  Adjacent tiles then overlap
			 * by `guard` pixels, and the filter at each tile's edge
			 * has real data to sample instead of transparent black
			 * past the surface bounds — the on-screen path uses the
			 * same trick at snapshot_image_view():2129–2137.  The
			 * overlap pixels are duplicates of the next tile's data so
			 * later-drawn tiles overpaint earlier ones with identical
			 * values; visually a no-op, but the filter sees continuous
			 * source data and no grid lines appear at boundaries. */
			int x0, y0, tw_unused, th_unused, tex_w, tex_h;
			tile_dims_padded(view, tx, ty, &x0, &y0,
			                 &tw_unused, &th_unused, &tex_w, &tex_h);
			(void) tw_unused; (void) th_unused;
			if (tex_w <= 0 || tex_h <= 0) continue;

			guchar *p = NULL;
			int stride;
			if (view->lazy) {
				/* The Cairo fallback consumes tile->data as a native-stride
				 * image surface; it can't accept a mip-downsampled buffer.
				 * Force mip 0 here.  This path is only used for non-snapshot
				 * destinations (export, save-as) so the occasional re-
				 * materialise vs the snapshot mip is not on the hot path. */
				if (!materialise_tile(view, dd->vport, tx, ty, 0)) continue;
				p = view->tiles[ty * tile_cols + tx].data;
				/* Lazy tiles are laid out at the padded width. */
				stride = tex_w * 4;
			} else {
				/* Eager mode shares a single buffer for the whole
				 * image; the guard region is naturally available
				 * because it's just the next tile's leftmost pixels
				 * in the same buffer. */
				p = view->buf + (size_t)y0 * buf_stride + (size_t)x0 * 4;
				stride = buf_stride;
			}
			if (!p) continue;

			cairo_surface_t *tile_surf = cairo_image_surface_create_for_data(
				p, CAIRO_FORMAT_RGB24, tex_w, tex_h, stride);
			if (cairo_surface_status(tile_surf) != CAIRO_STATUS_SUCCESS) {
				cairo_surface_destroy(tile_surf);
				continue;
			}
			cairo_set_source_surface(dd->cr, tile_surf, x0, y0);
			cairo_pattern_set_filter(cairo_get_source(dd->cr), dd->filter);
			cairo_rectangle(dd->cr, x0, y0, tex_w, tex_h);
			cairo_fill(dd->cr);
			cairo_surface_destroy(tile_surf);
		}
	}

	cairo_restore(dd->cr);
	/* Re-apply display_matrix to dd->cr (cairo_restore reset it) so
	 * subsequent overlay drawing operates in image-space, matching the
	 * legacy contract. */
	cairo_transform(dd->cr, &gui.display_matrix);
	g_mutex_unlock(&gui.cairo_mutex);
}

static void draw_main_image(const draw_data_t* dd) {
	g_mutex_lock(&gui.cairo_mutex);
	gboolean has_image = (gui.view[dd->vport].tiles != NULL);
	g_mutex_unlock(&gui.cairo_mutex);

	if (has_image) {
		draw_vport(dd);
	} else {
		draw_empty_image(dd);
	}
}

/* Copy the image-space rectangle (sx, sy, w, h) of viewport `vport` into
 * `dst` (CAIRO_FORMAT_RGB24 / B8G8R8X8, w×h pixels, dst_stride bytes per
 * row).  Only the tiles overlapping the rectangle are touched — eager mode
 * copies straight from view->buf, lazy mode materialises each overlapping
 * tile at mip 0 on demand.  Pixels of the rectangle that fall outside the
 * image are left untouched, so callers must pre-clear `dst` if the rect can
 * extend past the image edge.  This is what lets the small inspection views
 * (CCD inspector, registration preview) render arbitrary windows of an
 * arbitrarily large image without ever building a full-image Cairo surface.
 *
 * Returns FALSE only if the viewport has no image. */
gboolean siril_image_view_copy_region(int vport, int sx, int sy,
                                      int w, int h, guchar *dst, int dst_stride) {
	if (vport < 0 || vport >= MAXVPORT || !dst || w <= 0 || h <= 0)
		return FALSE;

	g_mutex_lock(&gui.cairo_mutex);
	struct image_view *view = &gui.view[vport];
	const int img_w = view->buf_stride > 0 ? view->buf_stride / 4 : 0;
	const int img_h = view->buf_height;
	if (img_w <= 0 || img_h <= 0 || !view->tiles) {
		g_mutex_unlock(&gui.cairo_mutex);
		return FALSE;
	}

	if (!view->lazy) {
		/* Eager: one contiguous buffer, copy the in-image rows directly. */
		const int ix0 = MAX(0, sx);
		const int ix1 = MIN(img_w, sx + w);
		for (int row = 0; row < h; row++) {
			const int iy = sy + row;
			if (iy < 0 || iy >= img_h || ix1 <= ix0)
				continue;
			memcpy(dst + (size_t)row * dst_stride + (size_t)(ix0 - sx) * 4,
			       view->buf + (size_t)iy * view->buf_stride + (size_t)ix0 * 4,
			       (size_t)(ix1 - ix0) * 4);
		}
		g_mutex_unlock(&gui.cairo_mutex);
		return TRUE;
	}

	/* Lazy: materialise and copy only the tiles overlapping the rect. */
	const int tile_dim = view->tile_dim;
	const int tx_lo = MAX(0, sx) / tile_dim;
	const int ty_lo = MAX(0, sy) / tile_dim;
	const int tx_hi = MIN(img_w - 1, sx + w - 1) / tile_dim;
	const int ty_hi = MIN(img_h - 1, sy + h - 1) / tile_dim;
	for (int ty = ty_lo; ty <= ty_hi; ty++) {
		for (int tx = tx_lo; tx <= tx_hi; tx++) {
			if (!materialise_tile(view, vport, tx, ty, 0))
				continue;
			int x0, y0, tw, th, tex_w, tex_h;
			tile_dims_padded(view, tx, ty, &x0, &y0, &tw, &th, &tex_w, &tex_h);
			const guchar *p = view->tiles[ty * view->tile_cols + tx].data;
			if (!p)
				continue;
			const int tstride = tex_w * 4;   /* lazy tiles use padded stride */
			/* Intersect the tile's unpadded content with the requested rect. */
			const int cx0 = MAX(x0, sx);
			const int cx1 = MIN(x0 + tw, sx + w);
			const int cy0 = MAX(y0, sy);
			const int cy1 = MIN(y0 + th, sy + h);
			if (cx1 <= cx0 || cy1 <= cy0)
				continue;
			for (int iy = cy0; iy < cy1; iy++) {
				memcpy(dst + (size_t)(iy - sy) * dst_stride + (size_t)(cx0 - sx) * 4,
				       p + (size_t)(iy - y0) * tstride + (size_t)(cx0 - x0) * 4,
				       (size_t)(cx1 - cx0) * 4);
			}
		}
	}
	g_mutex_unlock(&gui.cairo_mutex);
	return TRUE;
}

gboolean get_context_rotation_matrix(double rotation, cairo_matrix_t *transform, gboolean invert) {
	if (rotation == 0.) return FALSE;
	double dx = (double)com.selection.x + (double)com.selection.w * 0.5;
	double dy = (double)com.selection.y + (double)com.selection.h * 0.5;
	cairo_matrix_init_translate(transform, dx, dy);
	cairo_matrix_rotate(transform, rotation * DEGTORAD);
	cairo_matrix_translate(transform, -dx, -dy);
	if (invert) return (cairo_matrix_invert(transform) == CAIRO_STATUS_SUCCESS);
	return TRUE;
}

static void rotate_context(cairo_t *cr, double rotation) {
	cairo_matrix_t transform;
	if (!get_context_rotation_matrix(rotation, &transform, FALSE)) return;
	cairo_transform(cr, &transform);
}

static void draw_roi(const draw_data_t *dd) {
	double r, g, b;
	if (gui.roi.operation_supports_roi) {
		r = 0.3; g = 1.0; b = 0.3;
	} else {
		r = 1.0; g = 0.0; b = 0.0;
	}
	if (gui.roi.selection.w > 0 && gui.roi.selection.h > 0 && gui.roi.active) {
		cairo_t *cr = dd->cr;
		static double dash_format[] = { 4.0, 2.0 };
		cairo_set_line_width(cr, 1.5 / dd->zoom);
		cairo_set_dash(cr, dash_format, 2, 0);
		cairo_set_source_rgb(cr, r, g, b);
		cairo_save(cr); // save the original transform
		cairo_rectangle(cr, (double) gui.roi.selection.x, (double) gui.roi.selection.y,
						(double) gui.roi.selection.w, (double) gui.roi.selection.h);
		cairo_stroke(cr);
		cairo_restore(cr);
	}
}

static void draw_selection(const draw_data_t* dd) {
	if (com.selection.w > 0 && com.selection.h > 0) {
		/* Selections live in DISPLAY (canvas) space — validate against
		 * the displayed extent, not gfit: for a FLIS, gfit is the
		 * active layer, and clamping against a smaller sparse layer
		 * destroyed the user's selection on layer switch and replaced
		 * it with a layer-sized box at the canvas origin.  Ops that
		 * consume the selection translate to layer-local coordinates
		 * themselves (flis_display_to_active_layer_rect).  flis_canvas_rx/ry return
		 * gfit dims for non-FLIS images. */
		const gint disp_rx = (gint)flis_canvas_rx();
		const gint disp_ry = (gint)flis_canvas_ry();
		if ((com.selection.x + com.selection.w > disp_rx) ||
		(com.selection.y + com.selection.h > disp_ry)) {
			rectangle area = {0, 0, disp_rx, disp_ry};
			memcpy(&com.selection, &area, sizeof(rectangle));
		}
		if (!rotation_dlg) image_display_init_statics();
		cairo_t *cr = dd->cr;
		static double dash_format[] = { 4.0, 2.0 };
		cairo_set_line_width(cr, 1.5 / dd->zoom);
		cairo_set_dash(cr, dash_format, 2, 0);
		cairo_set_source_rgb(cr, 0.8, 1.0, 0.8);
		cairo_save(cr); // save the original transform
		if (gtk_widget_is_visible(rotation_dlg)) {
			double dashes2[]={5.0, 5.0};
			cairo_set_dash(cr, dashes2, 2, 0);
			cairo_set_line_width(cr, 0.5 / dd->zoom);
			cairo_rectangle(cr, (double) com.selection.x, (double) com.selection.y,
						(double) com.selection.w, (double) com.selection.h);
			cairo_stroke(cr);
			cairo_set_line_width(cr, 3. / dd->zoom);
			cairo_set_source_rgb(cr, 0.8, 0.0, 0.0);
			rotate_context(cr, -gui.rotation); // cairo is positive CW while opencv is positive CCW

			// draw a circle at top left corner to visualize rots larger than 90
			double size = 10. / dd->zoom;
			cairo_set_dash(cr, NULL, 0, 0);
			cairo_arc(cr, com.selection.x, com.selection.y, size * 0.5, 0., 2. * G_PI);
			cairo_stroke_preserve(cr);
			cairo_fill(cr);
			cairo_set_dash(cr, dash_format, 2, 0);
		}
		cairo_rectangle(cr, (double) com.selection.x, (double) com.selection.y,
						(double) com.selection.w, (double) com.selection.h);
		cairo_stroke(cr);

		// display a grid when the selection is being made / modified, when it is big enough
		if (com.pref.gui.selection_guides > 1 && gui.drawing && com.selection.w > 40 / dd->zoom && com.selection.h > 40 / dd->zoom) {
			cairo_set_line_width(cr, 0.4 / dd->zoom);
			cairo_set_dash(cr, NULL, 0, 0);
			for (int i = 1; i < com.pref.gui.selection_guides; i++) {
				int x = com.selection.x + com.selection.w * i / com.pref.gui.selection_guides;
				int y = com.selection.y + com.selection.h * i / com.pref.gui.selection_guides;
				cairo_move_to(cr, x, com.selection.y);
				cairo_line_to(cr, x, com.selection.y + com.selection.h);
				cairo_move_to(cr, com.selection.x, y);
				cairo_line_to(cr, com.selection.x + com.selection.w, y);
			}
			cairo_stroke(cr);
		}

		// display a mini cross when the selection is being dragged
		if ((gui.freezeX && gui.freezeY) || gtk_widget_is_visible(rotation_dlg)) {
			cairo_set_line_width(cr, 1.0 / dd->zoom);
			point selection_center = { com.selection.x + (double)com.selection.w / 2.,
				com.selection.y + (double)com.selection.h / 2. };
			cairo_move_to(cr, selection_center.x, selection_center.y - 5 / dd->zoom);
			cairo_line_to(cr, selection_center.x, selection_center.y + 5 / dd->zoom);
			cairo_move_to(cr, selection_center.x - 5 / dd->zoom, selection_center.y);
			cairo_line_to(cr, selection_center.x + 5 / dd->zoom, selection_center.y);
			cairo_stroke(cr);
		}
		cairo_restore(cr); // restore the original transform
	}
}

static void draw_cut_line(const draw_data_t* dd) {
	if (!cut_dialog)
		image_display_init_statics();
	if (!(gtk_widget_get_visible(cut_dialog) || gtk_widget_get_visible(cut_cdialog) || gtk_widget_get_visible(cut_sdialog)))
		return;
	if (gui.cut.cut_end.x == -1 || gui.cut.cut_end.y == -1 || gui.cut.seq)
		return;
	gboolean tri = siril_toggle_get_active(GTK_WIDGET(tri_cut_toggle));
	double offstartx, offstarty, offendx, offendy, step;

	cairo_t *cr = dd->cr;
	static double dash_format[] = { 4.0, 2.0 };
	static double solid_format[] = { 1.0, 0.0 };
	cairo_set_line_width(cr, 1.5 / dd->zoom);
	cairo_set_dash(cr, dash_format, 2, 0);

	if (tri) {
		point delta;
		delta.x = gui.cut.cut_end.x - gui.cut.cut_start.x;
		delta.y = gui.cut.cut_end.y - gui.cut.cut_start.y;
		double length = sqrt(delta.x * delta.x + delta.y * delta.y);
		if (length < 1.) return;
		int nbr_points = (int) length;
		double point_spacing_x = delta.x / nbr_points;
		double point_spacing_y = delta.y / nbr_points;
		step = gtk_spin_button_get_value(tri_cut_spin_step);
		double line_r[3] = { 0.58, 0.0, 0.34 }; // These colours match the 3 lines plotted by siril plot
		double line_g[3] = { 0.0, 0.62, 0.70 };
		double line_b[3] = { 0.83, 0.45, 0.91 };
		double arrow_length = 10 / dd->zoom;
		double arrow_angle = 0.5;
		double angle = atan2(gui.cut.cut_end.y - gui.cut.cut_start.y, gui.cut.cut_end.x - gui.cut.cut_start.x);
		for (int offset = -1 ; offset < 2 ; offset++) {
			cairo_set_dash(cr, dash_format, 2, 0);
			offstartx = gui.cut.cut_start.x + (offset * point_spacing_y * step);
			offstarty = gui.cut.cut_start.y - (offset * point_spacing_x * step);
			offendx = gui.cut.cut_end.x + (offset * point_spacing_y * step);
			offendy = gui.cut.cut_end.y - (offset * point_spacing_x * step);
			cairo_set_source_rgb(cr, line_r[offset+1], line_g[offset+1], line_b[offset+1]);
			cairo_save(cr);
			cairo_move_to(cr, offstartx + 0.5, offstarty + 0.5);
			cairo_line_to(cr, offendx + 0.5, offendy + 0.5);
			cairo_stroke(cr);
			// Draw arrowheads at the end
			cairo_set_dash(cr, solid_format, 0, 0); // Draw the arrow heads solid
			point pt1 = { offendx + 0.5 - arrow_length * cos(angle - arrow_angle), offendy + 0.5 - arrow_length * sin(angle - arrow_angle) };
			point pt2 = { offendx + 0.5 - arrow_length * cos(angle + arrow_angle), offendy + 0.5 - arrow_length * sin(angle + arrow_angle) };
			cairo_line_to(cr, offendx + 0.5, offendy + 0.5);
			cairo_line_to(cr, pt1.x, pt1.y);
			cairo_move_to(cr, offendx + 0.5, offendy + 0.5);
			cairo_line_to(cr, pt2.x, pt2.y);
			cairo_stroke(cr);
			cairo_restore(cr);
		}
	} else {
		cairo_set_source_rgb(cr, 0.0, 0.62, 0.70); // This matches the single line plotted by siril plot
		cairo_save(cr);
		cairo_move_to(cr, gui.cut.cut_start.x + 0.5, gui.cut.cut_start.y + 0.5);
		cairo_line_to(cr, gui.cut.cut_end.x + 0.5, gui.cut.cut_end.y + 0.5);
		// Draw an arrowhead at the end
		double arrow_length = 10 / dd->zoom;
		double arrow_angle = 0.5;
		double angle = atan2(gui.cut.cut_end.y - gui.cut.cut_start.y, gui.cut.cut_end.x - gui.cut.cut_start.x);
		cairo_stroke(cr);
		cairo_set_dash(cr, solid_format, 0, 0); // Draw the arrow heads solid
		point pt1 = { gui.cut.cut_end.x + 0.5 - arrow_length * cos(angle - arrow_angle), gui.cut.cut_end.y + 0.5 - arrow_length * sin(angle - arrow_angle) };
		point pt2 = { gui.cut.cut_end.x + 0.5 - arrow_length * cos(angle + arrow_angle), gui.cut.cut_end.y + 0.5 - arrow_length * sin(angle + arrow_angle) };
		cairo_line_to(cr, gui.cut.cut_end.x + 0.5, gui.cut.cut_end.y + 0.5);
		cairo_line_to(cr, pt1.x, pt1.y);
		cairo_move_to(cr, gui.cut.cut_end.x + 0.5, gui.cut.cut_end.y + 0.5);
		cairo_line_to(cr, pt2.x, pt2.y);
		cairo_stroke(cr);
		cairo_restore(cr);
	}
}

static void draw_measurement_line(const draw_data_t* dd) {
	if (gui.measure_start.x == -1)
		return;
	cairo_t *cr = dd->cr;
	static double dash_format[] = { 4.0, 2.0 };
	cairo_set_line_width(cr, 1.5 / dd->zoom);
	cairo_set_dash(cr, dash_format, 2, 0);
	cairo_set_source_rgb(cr, 0.8, 1.0, 0.8);
	cairo_save(cr);
	cairo_move_to(cr, gui.measure_start.x + 0.5, gui.measure_start.y + 0.5);
	cairo_line_to(cr, gui.measure_end.x + 0.5, gui.measure_end.y + 0.5);
	cairo_stroke(cr);
	cairo_restore(cr);
}

static void draw_user_polygons(const draw_data_t *dd) {
	if (gui.user_polygons == NULL)
		return;
	cairo_t *cr = dd->cr;
	static double dash_format[] = { 4.0, 2.0 };
	cairo_set_line_width(cr, 1.5 / dd->zoom);
	cairo_set_dash(cr, dash_format, 2, 0);
	GSList *l;
	for (l = gui.user_polygons; l != NULL; l = l->next) {
		UserPolygon *polygon = (UserPolygon *)l->data;
		if (polygon->n_points < 2)
			continue;

		// Calculate center of polygon for legend placement
		double center_x = 0, center_y = 0;
		for (int i = 0; i < polygon->n_points; i++) {
			center_x += polygon->points[i].x;
			center_y += polygon->points[i].y;
		}
		center_x /= polygon->n_points;
		center_y /= polygon->n_points;

		if (polygon->fill) {
			cairo_save(cr);
			// Set color for filling
			cairo_set_source_rgba(cr,
								  polygon->color[0],
						 polygon->color[1],
						 polygon->color[2],
						 polygon->color[3]);
			cairo_move_to(cr, polygon->points[0].x + 0.5, polygon->points[0].y + 0.5);
			for (int i = 1; i < polygon->n_points; i++) {
				cairo_line_to(cr, polygon->points[i].x + 0.5, polygon->points[i].y + 0.5);
			}
			cairo_close_path(cr);
			cairo_fill_preserve(cr);
			/* slightly darker outline when filled */
			cairo_set_source_rgba(cr,
								  polygon->color[0] * 0.8,
						 polygon->color[1] * 0.8,
						 polygon->color[2] * 0.8,
						 polygon->color[3]);
			cairo_stroke(cr);
			cairo_restore(cr);
		} else {
			cairo_save(cr);
			cairo_set_source_rgba(cr,
								  polygon->color[0],
						 polygon->color[1],
						 polygon->color[2],
						 polygon->color[3]);
			cairo_move_to(cr, polygon->points[0].x + 0.5, polygon->points[0].y + 0.5);
			for (int i = 1; i < polygon->n_points; i++) {
				cairo_line_to(cr, polygon->points[i].x + 0.5, polygon->points[i].y + 0.5);
			}
			cairo_close_path(cr);
			cairo_stroke(cr);
			cairo_restore(cr);
		}

		// Draw legend text if it exists
		if (polygon->legend != NULL && polygon->legend[0] != '\0') {
			cairo_save(cr);

			// Set up text properties
			cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_NORMAL);
			cairo_set_font_size(cr, 12.0 / dd->zoom);

			// Get text dimensions to center properly
			cairo_text_extents_t text_extents;
			cairo_text_extents(cr, polygon->legend, &text_extents);

			// Create a background for the text for better visibility
			double padding = 4.0 / dd->zoom;
			cairo_set_source_rgba(cr, 0, 0, 0, 0.5);  // Darken the background
			cairo_rectangle(cr,
							center_x - text_extents.width/2 - padding,
				   center_y - text_extents.height/2 - padding,
				   text_extents.width + 2*padding,
				   text_extents.height + 2*padding);
			cairo_fill(cr);

			// Draw the text
			cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 1.0);  // White text
			cairo_move_to(cr,
						  center_x - text_extents.width/2,
				 center_y + text_extents.height/2);
			cairo_show_text(cr, polygon->legend);
			cairo_restore(cr);
		}
	}
}

static void draw_stars(const draw_data_t* dd) {
	cairo_t *cr = dd->cr;
	int i = 0;

	if (!com.script && (single_image_is_loaded() || sequence_is_loaded()) &&
			g_rw_lock_reader_trylock(&com.stars_lock)) {
		/* com.stars is a NULL-terminated array */
		if (com.stars) {
		/* their positions are those in the active layer */
		gint ox, oy;
		flis_active_layer_offset(&ox, &oy);
		cairo_save(cr);
		cairo_translate(cr, ox, oy);
		cairo_set_dash(cr, NULL, 0, 0);
		cairo_set_source_rgba(cr, 1.0, 0.4, 0.0, 0.9);
		cairo_set_line_width(cr, 1.5 / dd->zoom);

		while (com.stars[i]) {
			double size = com.stars[i]->fwhmx * 2.0;
			if (size <= 0.0) size = com.pref.phot_set.aperture;
			if (i == gui.selected_star) {
				// We draw horizontal and vertical lines to show the star
				cairo_set_line_width(cr, 2.0 / dd->zoom);
				cairo_set_source_rgba(cr, 0.0, 0.4, 1.0, 0.6);

				cairo_move_to(cr, com.stars[i]->xpos, 0);
				cairo_line_to(cr, com.stars[i]->xpos, dd->image_height);
				cairo_stroke(cr);
				cairo_move_to(cr, 0, com.stars[i]->ypos);
				cairo_line_to(cr, dd->image_width, com.stars[i]->ypos);
				cairo_stroke(cr);

				cairo_set_source_rgba(cr, 1.0, 0.4, 0.0, 0.9);
				cairo_set_line_width(cr, 1.5 / dd->zoom);
			}
			if (com.stars[i]->has_saturated) {
				cairo_set_source_rgba(cr, 0.75, 0.22, 1.0, 0.9);
				cairo_set_line_width(cr, 3.0 / dd->zoom);
			}
			cairo_save(cr); // save the original transform
			cairo_translate(cr, com.stars[i]->xpos, com.stars[i]->ypos);
			cairo_rotate(cr, G_PI * 0.5 + com.stars[i]->angle * G_PI / 180.);
			double r = com.stars[i]->fwhmx > 0.0 ? com.stars[i]->fwhmy / com.stars[i]->fwhmx : 1.0;
			cairo_scale(cr, r, 1);
			cairo_arc(cr, 0., 0., size, 0., 2 * G_PI);
			cairo_restore(cr); // restore the original transform
			cairo_stroke(cr);
			/* to keep  for debugging boxes adjustements */
			// if (com.stars[i]->R > 0)
			// 	cairo_rectangle(cr, com.stars[i]->xpos - (double)com.stars[i]->R, com.stars[i]->ypos - (double)com.stars[i]->R, (double)com.stars[i]->R * 2 + 1, (double)com.stars[i]->R * 2 + 1);
			// cairo_stroke(cr);
			if (com.stars[i]->has_saturated) {
				cairo_set_source_rgba(cr, 1.0, 0.4, 0.0, 0.9);
				cairo_set_line_width(cr, 1.5 / dd->zoom);
			}

			i++;
		}
		cairo_restore(cr);
		} // if (com.stars)
		g_rw_lock_reader_unlock(&com.stars_lock);
	}

	/* quick photometry */
	if (!com.script && gui.qphot && mouse_status == MOUSE_ACTION_PHOTOMETRY) {
		double size = (!com.pref.phot_set.force_radius) ? 0.5 * gui.qphot->fwhmx * com.pref.phot_set.auto_aperture_factor : com.pref.phot_set.aperture;
		if (size <= 0.0) size = com.pref.phot_set.aperture;

		cairo_set_dash(cr, NULL, 0, 0);
		cairo_set_source_rgba(cr, 1.0, 0.4, 0.0, 0.9);
		cairo_set_line_width(cr, 1.5 / dd->zoom);

		/* fwhm * 2: first circle */
		cairo_arc(cr, gui.qphot->xpos, gui.qphot->ypos, size, 0., 2. * G_PI);
		cairo_stroke(cr);

		/* sky annulus */
		if (dd->neg_view) {
			cairo_set_source_rgba(cr, 0.5, 0.0, 0.7, 0.9);
		} else {
			cairo_set_source_rgba(cr, 0.5, 1.0, 0.3, 0.9);
		}

		cairo_arc(cr, gui.qphot->xpos, gui.qphot->ypos, com.pref.phot_set.inner, 0., 2. * G_PI);
		cairo_stroke(cr);
		cairo_arc(cr, gui.qphot->xpos, gui.qphot->ypos, com.pref.phot_set.outer, 0., 2. * G_PI);
		cairo_stroke(cr);
		cairo_select_font_face(cr, "Purisa", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
		cairo_set_font_size(cr, 40.0 / dd->zoom);
		cairo_move_to(cr, gui.qphot->xpos + com.pref.phot_set.outer + 5, gui.qphot->ypos);
		cairo_show_text(cr, "V");  // was missing — stroke on empty path was a no-op
		cairo_stroke(cr);
	}

	/* draw seqpsf stars */
	if (sequence_is_loaded() && com.seq.current >= 0) {
		for (i = 0; i < MAX_SEQPSF && com.seq.photometry[i]; i++) {
			psf_star *the_psf = com.seq.photometry[i][com.seq.current];
			if (the_psf) {
				double size = (!com.pref.phot_set.force_radius && the_psf->fwhmx > 0.0) ?
					0.5 * the_psf->fwhmx * com.pref.phot_set.auto_aperture_factor : com.pref.phot_set.aperture;
				// use the radii of the measurement when available, the settings may have changed
				double inner = com.pref.phot_set.inner, outer = com.pref.phot_set.outer;
				if (the_psf->phot) {
					size = the_psf->phot->aperture;
					inner = the_psf->phot->inner;
					outer = the_psf->phot->outer;
				}
				cairo_set_dash(cr, NULL, 0, 0);
				// make the aperture slightly brighter
				cairo_set_source_rgba(cr, min(com.seq.photometry_colors[i][0] + 0.2, 1.0),
						min(com.seq.photometry_colors[i][1] + 0.2, 1.0),
						min(com.seq.photometry_colors[i][2] + 0.2, 1.0), 1.0);
				cairo_set_line_width(cr, 2.0 / dd->zoom);
				cairo_arc(cr, the_psf->xpos, the_psf->ypos, size, 0., 2. * G_PI);
				cairo_stroke(cr);

				cairo_set_source_rgba(cr, com.seq.photometry_colors[i][0],
						com.seq.photometry_colors[i][1],
						com.seq.photometry_colors[i][2], 1.0);
				cairo_arc(cr, the_psf->xpos, the_psf->ypos, inner, 0.,
						2. * G_PI);
				cairo_stroke(cr);
				cairo_arc(cr, the_psf->xpos, the_psf->ypos, outer, 0.,
						2. * G_PI);
				cairo_stroke(cr);
				cairo_select_font_face(cr, "Purisa", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
				cairo_set_font_size(cr, 40.0 / dd->zoom);
				cairo_move_to(cr, the_psf->xpos + outer + 5, the_psf->ypos);
				if (i == 0) {
					cairo_show_text(cr, "V");
				} else {
					char tmp[16];
					sprintf(tmp, "%d", i);
					cairo_show_text(cr, tmp);
				}
				cairo_stroke(cr);
			}
		}

		/* draw a cross on excluded images */
		if (com.seq.imgparam && com.seq.current >= 0 &&
				!com.seq.imgparam[com.seq.current].incl) {
			int w = dd->image_width > gfit->rx ? gfit->rx : dd->image_width;
			int h = dd->image_height > gfit->ry ? gfit->ry : dd->image_height;
			cairo_set_dash(cr, NULL, 0, 0);
			cairo_set_source_rgb(cr, 1.0, 0.8, 0.7);
			cairo_set_line_width(cr, 2.0 / dd->zoom);
			cairo_move_to(cr, 0, 0);
			cairo_line_to(cr, w, h);
			cairo_move_to(cr, 0, h);
			cairo_line_to(cr, w, 0.0);
			cairo_stroke(cr);
		}

		/* draw preview rectangles for the manual registration */
		for (i = 0; i < PREVIEW_NB; i++) {
			if (com.seq.previewX[i] >= 0) {
				int textX, textY;
				gchar *text;
				cairo_set_line_width(cr, 1.0 / dd->zoom);
				cairo_set_source_rgb(cr, 0.1, 0.6, 0.0);
				cairo_rectangle(cr,
						com.seq.previewX[i] - com.seq.previewW[i] / 2,
						com.seq.previewY[i] - com.seq.previewH[i] / 2,
						com.seq.previewW[i], com.seq.previewH[i]);
				cairo_stroke(cr);

				textX = com.seq.previewX[i] - com.seq.previewW[i] / 2;
				textX += 0.1 * com.seq.previewW[i];

				textY = com.seq.previewY[i] - com.seq.previewH[i] / 2;
				textY += 0.1 * com.seq.previewH[i];

				text = g_strdup_printf("%d", i + 1);

				cairo_set_font_size(cr, 12.0 / dd->zoom);
				cairo_move_to(cr, textX, textY);
				cairo_show_text(cr, text);
				cairo_stroke(cr);
				g_free(text);
			}
		}
	}
}

/* Draw alignment-point boxes from the cached MPP run (com.mpp_run).
 * Called from the snapshot overlay pass right after draw_brg_boxes so APs
 * sit in the same overlay stratum as bgext samples.
 *
 * AP records hold mean-frame coordinates. When gfit shows the mean ref
 * frame (== analyze just ran or user re-clicked it), no shift compensation
 * is needed; otherwise, the user is viewing a source frame and we apply
 * the per-frame offset (intersection - global_shift) so AP boxes track
 * the same physical features as they slew through the sequence.
 *
 * Hovered AP (mpp_ap_editor_get_hover_idx) is drawn in orange with a
 * thicker line so the user knows which AP a click would affect. */
static void draw_mpp_aps(const draw_data_t* dd) {
	/* Only paint the AP overlay while the user is on the Registration
	 * tab and MPP is selected — the overlay is a registration-workflow tool, and once the
	 * user has switched to Plot / Stacking / etc. the boxes are visual
	 * clutter that confuses what they're looking at. */
	if (gtk_notebook_get_current_page(center_notebook) != (int) REGISTRATION)
		return;
	if (gtk_drop_down_get_selected(comboboxregmethod) != REG_MPP)
		return;

	mpp_run_t *run = mpp_get_cached_run();
	if (!run || !run->aps || run->aps->count <= 0 || !run->cfg) return;
	/* AP coordinates live in the run's mean-frame space. Show them
	 * when gfit's dimensions match a known coordinate system in the
	 * run — either the mean frame itself (the Analyse-painted ref
	 * image, where ap.{x,y} maps directly), or a sequence frame at
	 * the run's frame_cols/_rows (where per-frame shift compensates).
	 * Hide otherwise (stacking result at non-mean-frame dims, an
	 * unrelated single image the user has loaded, etc.). The check
	 * is dim-based rather than com.seq.current-based so APs reappear
	 * after re-Analyse even when com.seq.current is still RESULT_IMAGE
	 * from a prior stack run. */
	const gboolean showing_ref = (gfit
	    && (int) gfit->rx == run->mean_frame_cols
	    && (int) gfit->ry == run->mean_frame_rows);
	const gboolean showing_seq_frame = (gfit
	    && com.seq.current >= 0
	    && com.seq.current < run->num_frames
	    && (int) gfit->rx == run->frame_cols
	    && (int) gfit->ry == run->frame_rows
	    && run->global_shifts
	    && sequence_is_loaded());
	if (!showing_ref && !showing_seq_frame) return;

	int dx = 0, dy = 0;
	if (showing_seq_frame) {
		const int i = com.seq.current;
		/* mean_frame row r maps to frame row
		 *   r + intersection[0] - global_shifts[i]
		 * (matches mpp::offsets_from_run). Adding `dy` to ap->y
		 * gives the AP's pdata-row position on frame i. The
		 * global_shifts are now sub-pixel (for Bayer drizzle's
		 * CFA-phase coverage); the overlay only needs integer
		 * placement so round to nearest pixel. */
		dy = (int) lround((double) run->intersection[0] - run->global_shifts[2 * i + 0]);
		dx = (int) lround((double) run->intersection[2] - run->global_shifts[2 * i + 1]);
	}

	/* ap->y is a pdata-row index on the mean_frame (Siril's pdata
	 * convention has row 0 at the bottom of the displayed scene for
	 * both native FITS and SER-after-load-time-flip). The Cairo
	 * overlay context has y=0 at the TOP of the surface, so the row
	 * index has to be flipped to draw at the correct vertical position. */
	const int H = (int) gfit->ry;
	const int hover = mpp_ap_editor_get_hover_idx();
	const int selected = mpp_ap_editor_get_selected_idx();

	/* Optional patch overlay — gated by the persistent "Show stacking
	 * patches" toggle in the AP editor dialog. Drawn underneath the
	 * boxes so the box outlines stay on top. Dashed cyan emphasises
	 * that adjacent patches overlap (~25 % per neighbour), which is
	 * where Stage C's per-AP weighted shifts cross-fade. */
	if (mpp_ap_editor_show_patches()) {
		cairo_set_line_width(dd->cr, 1.0 / dd->zoom);
		cairo_set_source_rgba(dd->cr, 0.2, 0.9, 1.0, 0.55);   /* cyan-ish */
		const double dashes[2] = { 4.0 / dd->zoom, 3.0 / dd->zoom };
		cairo_set_dash(dd->cr, dashes, 2, 0.0);
		for (int i = 0; i < run->aps->count; ++i) {
			const mpp_ap_record_t *ap = &run->aps->records[i];
			const int pw = ap->patch_x_high - ap->patch_x_low;
			const int ph = ap->patch_y_high - ap->patch_y_low;
			if (pw <= 0 || ph <= 0) continue;
			const int patch_y_top = (H - 1) - (ap->patch_y_low + dy) - (ph - 1);
			cairo_rectangle(dd->cr, ap->patch_x_low + dx, patch_y_top, pw, ph);
			cairo_stroke(dd->cr);
		}
		cairo_set_dash(dd->cr, NULL, 0, 0.0);   /* reset for subsequent strokes */
	}

	for (int i = 0; i < run->aps->count; ++i) {
		const mpp_ap_record_t *ap = &run->aps->records[i];
		if (i == selected) {
			cairo_set_line_width(dd->cr, 2.5 / dd->zoom);
			cairo_set_source_rgba(dd->cr, 1.0, 0.2, 1.0, 1.0);   /* magenta — selected */
		} else if (i == hover) {
			cairo_set_line_width(dd->cr, 2.0 / dd->zoom);
			cairo_set_source_rgba(dd->cr, 1.0, 0.5, 0.0, 1.0);   /* orange — hover */
		} else {
			cairo_set_line_width(dd->cr, 1.0 / dd->zoom);
			cairo_set_source_rgba(dd->cr, 1.0, 1.0, 0.0, 0.7);   /* yellow */
		}
		/* Draw each AP's actual (per-AP, possibly resized/clamped) box,
		 * not a fixed global size. Same pdata-row→display-y flip as the
		 * patch overlay above. */
		const int bw = ap->box_x_high - ap->box_x_low;
		const int bh = ap->box_y_high - ap->box_y_low;
		if (bw <= 0 || bh <= 0) continue;
		const int box_y_top = (H - 1) - (ap->box_y_low + dy) - (bh - 1);
		cairo_rectangle(dd->cr, ap->box_x_low + dx, box_y_top, bw, bh);
		cairo_stroke(dd->cr);
	}

	/* Diagnostic: only when the shift viewer is open do we overlay
	 * per-AP shift arrows. Green = Stage B converged, red = fell back
	 * to zero shift. */
	if (mpp_shift_viewer_is_open() && run->shifts && run->shifts->shifts) {
		const int fv = mpp_shift_viewer_get_frame();
		const double scale = mpp_shift_viewer_get_scale();
		const int M = run->shifts->num_aps;
		if (fv >= 0 && fv < run->shifts->num_frames && M == run->aps->count) {
			cairo_set_line_width(dd->cr, 1.2 / dd->zoom);
			const double dot_r = 1.8 / dd->zoom;
			for (int a = 0; a < M; ++a) {
				const mpp_ap_record_t *ap = &run->aps->records[a];
				const size_t k = (size_t) fv * M + a;
				const double sdy = run->shifts->shifts[2 * k + 0];
				const double sdx = run->shifts->shifts[2 * k + 1];
				const uint8_t ok = run->shifts->success[k];
				if (ok)
					cairo_set_source_rgba(dd->cr, 0.3, 1.0, 0.3, 0.9);
				else
					cairo_set_source_rgba(dd->cr, 1.0, 0.2, 0.2, 0.9);
				const double x0 = ap->x + dx;
				/* Same pdata-row→display-y flip as the box draw above;
				 * sdy is a pdata-row delta so its display contribution
				 * is also negated. */
				const double y0 = (double)(H - 1) - (double)(ap->y + dy);
				const double x1 = x0 + sdx * scale;
				const double y1 = y0 - sdy * scale;
				cairo_move_to(dd->cr, x0, y0);
				cairo_line_to(dd->cr, x1, y1);
				cairo_stroke(dd->cr);
				/* Arrowhead: filled triangle at (x1, y1) pointing along
				 * the arrow direction. Skip when shift is sub-pixel
				 * tiny (would be a degenerate triangle anyway). */
				const double mag = hypot(x1 - x0, y1 - y0);
				if (mag > 1.5 / dd->zoom) {
					const double ux = (x1 - x0) / mag;
					const double uy = (y1 - y0) / mag;
					const double head = 7.0 / dd->zoom;
					cairo_move_to(dd->cr, x1, y1);
					cairo_line_to(dd->cr, x1 - head * ux - 0.5 * head * uy,
					                       y1 - head * uy + 0.5 * head * ux);
					cairo_line_to(dd->cr, x1 - head * ux + 0.5 * head * uy,
					                       y1 - head * uy - 0.5 * head * ux);
					cairo_close_path(dd->cr);
					cairo_fill(dd->cr);
				}
				/* Always paint a small filled dot at the AP centre so
				 * zero/sub-pixel-shift APs are still visible. */
				cairo_arc(dd->cr, x0, y0, dot_r, 0, 2 * G_PI);
				cairo_fill(dd->cr);
			}
		}
	}
}

static void draw_brg_boxes(const draw_data_t* dd) {
	GSList *list;
	GdkRGBA gdk_color;
	
	if (gui.hide_bkg_samples)
		return;
	/* their positions are those in the active layer */
	gint ox, oy;
	flis_active_layer_offset(&ox, &oy);
	cairo_save(dd->cr);
	cairo_translate(dd->cr, ox, oy);
	for (list = com.grad_samples; list; list = list->next) {
		background_sample *sample = (background_sample *)list->data;
		if (sample && background_sample_is_valid(sample)) {
			int radius = (int) (background_sample_get_size(sample) / 2);
			point position = background_sample_get_position(sample);
			cairo_set_line_width(dd->cr, 1.5 / dd->zoom);
			gdk_rgba_parse(&gdk_color, com.pref.gui.config_colors.color_bkg_samples);
			cairo_set_source_rgba(dd->cr, gdk_color.red, gdk_color.green, gdk_color.blue, gdk_color.alpha);
			cairo_rectangle(dd->cr, position.x - radius - 1, position.y - radius,
					radius * 2, radius * 2);
			cairo_stroke(dd->cr);
		}
	}
	cairo_restore(dd->cr);
}

static void draw_in_progress_poly(const draw_data_t* dd) {
	if (!gui.drawing_polypoints) return;

	cairo_t *cr = dd->cr;
	cairo_set_line_width(cr, 1.5 / dd->zoom);
	gdk_cairo_set_source_rgba(cr, &gui.poly_ink);

	GSList *list = gui.drawing_polypoints;
	const point* start = (point*) list->data;
	cairo_move_to(cr, start->x + 0.5, start->y + 0.5);

	// Build the complete path first
	for (list = list->next; list; list = list->next) {
		const point* position = (point*) list->data;
		cairo_line_to(cr, position->x + 0.5, position->y + 0.5);
	}

	// Now stroke the entire path at once
	cairo_stroke(cr);
}

static void draw_compass(const draw_data_t* dd) {
	int pos = com.pref.gui.position_compass;
	if (!pos) return; // User chose None
	fits *fit = gfit;
	cairo_t *cr = dd->cr;
	cairo_set_line_width(cr, 3.0 / dd->zoom);
	double ra0, dec0;
	double xN, yN, xE, yE;

	double xpos = fit->rx * 0.5;
	double ypos = fit->ry * 0.5;
	pix2wcs(fit, xpos, ypos, &ra0, &dec0);
	if (ra0 == -1) return; // checks implicitly that wcslib member exists
	if (90. - fabs(dec0) < 2.78e-3) return;// center is less than 10"off from a pole
	double len = (double)fit->ry / 20.;
	wcs2pix(fit, ra0, dec0 + 0.1, &xN, &yN);
	wcs2pix(fit, ra0 + 0.1, dec0, &xE, &yE);
	double angleN = -atan2(yN - ypos, xN - xpos);
	double angleE = -atan2(yE - ypos, xE - xpos);

	cairo_set_font_size(cr, len / 3);

	double xdraw, ydraw;
	double pos_values[5][2] = { { 0.5, 0.5 }, { 0.1, 0.1 }, { 0.9, 0.1 }, { 0.1, 0.9 }, { 0.9, 0.9 } };
	xdraw = pos_values[pos - 1][0] * fit->rx;
	ydraw = pos_values[pos - 1][1] * fit->ry;

	/* draw north line and filled-arrow*/
	cairo_set_source_rgba(cr, 1., 0., 0., 1.0);
	cairo_save(cr); // save the original transform
	cairo_translate(cr, xdraw, ydraw);
	cairo_rotate(cr, angleN);
	cairo_move_to(cr, 0., 0.);
	cairo_line_to(cr, len, 0.);
	cairo_stroke(cr);
	cairo_line_to(cr, 0.75 * len, -0.15 * len);
	cairo_line_to(cr, 0.75 * len, +0.15 * len);
	cairo_line_to(cr, len, 0.);
	cairo_fill(cr);
	cairo_move_to(cr, len * 1.3, 0.1 * len);
	cairo_rotate(cr, -angleN);
	cairo_show_text(cr, "N");
	cairo_restore(cr); // restore the original transform

	/* draw east line */
	if (dd->neg_view)
		cairo_set_source_rgba(cr, 0.0, 0.0, 0.0, 1.0);
	else
		cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 1.0);

	cairo_save(cr); // save the original transform
	cairo_translate(cr, xdraw, ydraw);
	cairo_rotate(cr, angleE);
	cairo_move_to(cr, 0., 0.);
	cairo_line_to(cr, len / 2.0, 0.);
	cairo_stroke(cr);
	cairo_move_to(cr, (len / 2) * 2.0, -0.1 * len);
	cairo_rotate(cr, -angleE);
	cairo_show_text(cr, "E");
	cairo_stroke(cr);
	cairo_restore(cr); // restore the original transform
}

static label_point *new_label_point(double height, const double *pix1, const double *pix2, const double *world, gboolean isRA, int border) {
	label_point *pt = g_new(label_point, 1);

	pt->x = pix1[0];
	pt->y = height - pix1[1];
	pt->ra = world[0];
	pt->dec = world[1];
	pt->angle = -atan2(pix2[1] - pix1[1], pix2[0] - pix1[0]);
	pt->isRA = isRA;
	pt->border = border;

	return pt;
}

static int has_pole(fits *fit) {
	if (!wcs2pix(fit, 0., 90., NULL, NULL))
		return 1;
	if (!wcs2pix(fit, 0., -90., NULL, NULL))
		return -1;
	return 0;
}

static gboolean get_line_intersection(double p0_x, double p0_y, double p1_x,
		double p1_y, double p2_x, double p2_y, double p3_x, double p3_y,
		double *i_x, double *i_y) {
	double s1_x, s1_y, s2_x, s2_y;
	s1_x = p1_x - p0_x;	s1_y = p1_y - p0_y;
	s2_x = p3_x - p2_x;	s2_y = p3_y - p2_y;
	double det = -s2_x * s1_y + s1_x * s2_y;
	if (fabs(det) < DBL_EPSILON)
		return FALSE;
	double s, t;
	s = (-s1_y * (p0_x - p2_x) + s1_x * (p0_y - p2_y)) / det;
	t = ( s2_x * (p0_y - p2_y) - s2_y * (p0_x - p2_x)) / det;
	if (s >= 0 && s <= 1 && t >= 0 && t <= 1) {
		// Collision detected
		if (i_x != NULL)
			*i_x = p0_x + (t * s1_x);
		if (i_y != NULL)
			*i_y = p0_y + (t * s1_y);
		return TRUE;
	}
	return FALSE; // No collision
}

static gint border_compare(const label_point *a, const label_point *b) {
	if (a->border > b->border) return 1;
	if (a->border < b->border) return -1;
	return 0;
}

static double ra_values[] = { 45, 30, 15, 10, 7.5, 5, 3.75, 2.5, 1.5, 1.25, 1, 3. / 4., 1.
		/ 2., 1. / 4., 1. / 6., 1. / 8., 1. / 12., 1. / 16., 1. / 24., 1. / 40., 1. / 48. };


static void draw_wcs_grid(const draw_data_t* dd) {
	if (!gui.show_wcs_grid) return;
	fits *fit = gfit;
	if (!has_wcs(fit)) return;
	cairo_t *cr = dd->cr;
	cairo_set_dash(cr, NULL, 0, 0);
	cairo_set_line_width(cr, 1. / dd->zoom);
	cairo_set_font_size(cr, 12.0 / dd->zoom);
	double ra0, dec0;
	GList *ptlist = NULL;
	double world[2], pix[2], pix2[2], img[2];
	double phi, theta;
	int status;

	double width = (double) fit->rx;
	double height = (double) fit->ry;
	cairo_rectangle(cr, 0., 0., width, height); // to clip the grid
	cairo_clip(cr);
	/* get ra and dec of center of the image */
	center2wcs(fit, &ra0, &dec0);
	if (ra0 == -1.) return;
	dec0 *= (G_PI / 180.0);
	ra0  *= (G_PI / 180.0);
	double range = get_wcs_image_resolution(fit) * sqrt(pow((width / 2.0), 2) + pow((height / 2.0), 2)); // range in degrees, FROM CENTER
	double step;

	/* Compute borders in pixel for tags*/
	const double pixbox[5][2] = { { 0., 0. }, { width, 0. }, { width, height }, { 0., height }, { 0., 0. } };
	const double pixval[4] = { 0., width, height, 0. }; // bottom, right, top, left with ref bottom left
	int pixtype[4] = { 1, 0, 1, 0 }; // y, x, y, x
	int polesign = has_pole(fit);

	/* calculate DEC step size */
	if (range > 16.0) {
		step = 8.; //step DEC 08:00
	} else if (range > 8.0) {
		step = 4.; // step DEC 04:00
	} else if (range > 4.0) { // image FOV about >2*4/sqrt(2) so >5 degrees
		step = 2.; // step DEC 02:00
	} else if (range > 2.0) {
		step = 1.; // step DEC 01:00
	} else if (range > 1.0) {
		step = 0.5; // step DEC 00:30
	} else if (range > 0.5) {
		step = 0.25; // step DEC 00:15
	} else if (range > 0.3) {
		step = 1. / 6.; // 0.166666, step DEC 00:10
	} else {
		step = 1. / 12.; // step DEC 00:05
	}

	// calculate RA step size
	double step2 = min(45, step / (cos(dec0) + 0.000001)); // exact value for stepRA, but not well rounded
	int iter = 0;
	double stepRA;
	do { // select nice rounded values for ra_step
		stepRA = ra_values[iter];
		iter++;
	} while ((stepRA >= step2) && (iter < G_N_ELEMENTS(ra_values))); // repeat until compatible value is found in ra_values
	if (polesign) stepRA = 45.;

	// round image centers
	double centra = stepRA * round(ra0 * 180 / (G_PI * stepRA)); // rounded image centers
	double centdec = step * round(dec0 * 180 / (G_PI * step));

	// plot DEC grid
	cairo_set_source_rgb(cr, 0.8, 0.0, 0.0);
	double di = (polesign) ? 0. : centra - 6 * stepRA;
	do { // dec lines
		double dj = max(centdec - 6 * step, -90);
		do {
			double xa, ya, xb, yb, x1, x2, y1, y2;

			wcs2pix(fit, di, dj, &xa, &ya);
			x1 = round(xa - 1);
			y1 = round(height - ya);

			wcs2pix(fit, di, (dj + step), &xb, &yb);
			x2 = round(xb - 1);
			y2 = round(height - yb);

			if (((x1 >= 0) && (y1 >= 0) && (x1 < width) && (y1 < height))
					|| ((x2 >= 0) && (y2 >= 0) && (x2 < width) && (y2 < height))) {
				cairo_move_to(cr, x1, y1);
				cairo_line_to(cr, x2, y2);
				cairo_stroke(cr);
			}
			// check crossing
			if (!(((xa >= 0) && (ya >= 0) && (xa < width) && (ya < height))
						&& ((xb >= 0) && (yb >= 0) && (xb < width) && (yb < height)))) {
				for (int k = 0; k < 4; k ++) {
					if (get_line_intersection(xa, ya, xb, yb, pixbox[k][0], pixbox[k][1], pixbox[k+1][0], pixbox[k+1][1], NULL, NULL)) {
						world[0] = di;
						pix[pixtype[k]] = pixval[k];
						double latspan[2] = {dj, dj+step};
						status = wcsmix(fit->keywords.wcslib, pixtype[k], 1, latspan, 1.0, 0, world, &phi, &theta, img, pix);
						if(!status) {
							wcs2pix(fit, world[0], world[1] + 0.1, &pix2[0], &pix2[1]);
							ptlist = g_list_append(ptlist, new_label_point(height, pix, pix2, world, TRUE, k));
						}
						break;
					}
				}
			}
			dj = dj + step;
		} while (dj <= min(centdec + 6 * step, 90.));
		di = di + stepRA;
	} while (di <= ((polesign) ? 360. : centra + 6 * stepRA));

	// plot RA grid
	cairo_set_source_rgb(cr, 0.0, 0.5, 1.0);
	double dj = max(centdec - step * 6, -90);
	do { // ra lines
		di = (polesign) ? 0. : centra - 6 * stepRA;
		do {
			double xa, ya, xb, yb, x1, x2, y1, y2;

			wcs2pix(fit, di, dj, &xa, &ya);
			x1 = round(xa - 1);
			y1 = round(height - ya);

			wcs2pix(fit, (di + step), dj, &xb, &yb);
			x2 = round(xb - 1);
			y2 = round(height - yb);

			if (((x1 >= 0) && (y1 >= 0) && (x1 < width) && (y1 < height))
					|| ((x2 >= 0) && (y2 >= 0) && (x2 < width) && (y2 < height))) {
				cairo_move_to(cr, x1, y1);
				cairo_line_to(cr, x2, y2);
				cairo_stroke(cr);
			}
				// check crossing
			if (!(((xa >= 0) && (ya >= 0) && (xa < width) && (ya < height))
				&& ((xb >= 0) && (yb >= 0) && (xb < width) && (yb < height)))) {
				for (int k = 0; k < 4; k ++) {
					if (get_line_intersection(xa, ya, xb, yb, pixbox[k][0], pixbox[k][1], pixbox[k+1][0], pixbox[k+1][1], NULL, NULL)) {
						world[1] = dj;
						pix[pixtype[k]] = pixval[k];
						double lngspan[2] = {di, di+step};
						status = wcsmix(fit->keywords.wcslib, pixtype[k], 2, lngspan, 1.0, 0, world, &phi, &theta, img, pix);
						if(!status) {
							wcs2pix(fit, world[0] + 0.1, world[1], &pix2[0], &pix2[1]);
							ptlist = g_list_append(ptlist, new_label_point(height, pix, pix2, world, FALSE, k));
						}
						break;
					}
				}
			}
			di = di + step;
		} while (di <= ((polesign) ? 360. : centra + 6 * stepRA));
		dj = dj + step;
	} while (dj <= min(centdec + step * 6, 90));

	// Add crossings labels
	ptlist = g_list_sort(ptlist, (GCompareFunc) border_compare); // sort potential tags by increasing border number
	if (dd->neg_view) {
		cairo_set_source_rgb(cr, 0.2, 0.2, 0.2);
	} else {
		cairo_set_source_rgb(cr, 0.8, 0.8, 0.8);
	}
	GSList *existingtags = NULL;
	gchar *RAfmt = (stepRA < 1./4.) ? "%02dh%02dm%02ds" : "%02dh%02dm";
	for (GList *l = ptlist; l != NULL; l = l->next) {
		// getting the label
		SirilWorldCS *world_cs;
		label_point *pt = (label_point*) l->data;
		world_cs = siril_world_cs_new_from_a_d(pt->ra, pt->dec);
		if (world_cs) {
			gchar *tag = (pt->isRA) ? siril_world_cs_alpha_format(world_cs, RAfmt) : siril_world_cs_delta_format(world_cs, "%c%02d°%02d\'");
			siril_world_cs_unref(world_cs);
			if (!g_slist_find_custom(existingtags, tag, (GCompareFunc) strcompare)) { // this tag has already been used - skipping
				existingtags = g_slist_append(existingtags, (gpointer) tag);
				cairo_text_extents_t te1, te2;
				cairo_text_extents(cr, tag, &te1); // getting the dimensions of the textbox
				cairo_save(cr); // save the orginal transform
				cairo_translate(cr, pt->x, pt->y);
				// add pi for angles larger than +/- pi/2
				if (pt->angle > G_PI_2)
					pt->angle -= G_PI;
				if (pt->angle < -G_PI_2)
					pt->angle += G_PI;
				double dx = 0., dy = 0.;
				switch (pt->border) { // shift to get back in the image
				case 0: // bottom
					if (pt->angle > 0.)
						dx -= te1.x_advance;
					break;
				case 1: // right
					dx -= te1.x_advance;
					if (pt->angle > 0.)
						dy += te1.height;
					break;
				case 2: // top
					dy += te1.height;
					if (pt->angle < 0.)
						dx -= te1.x_advance;
					break;
				case 3: // left
					if (pt->angle < 0.)
						dy += te1.height;
					break;
				default:
					break;
				}
				cairo_rotate(cr, pt->angle);
				cairo_move_to(cr, dx, dy);
				cairo_text_extents(cr, tag, &te2);
				cairo_show_text(cr, tag);
				cairo_stroke(cr);
				cairo_restore(cr); // restore the orginal transform
			} else {
				g_free(tag);
			}
		}
	}
	g_list_free_full(ptlist, (GDestroyNotify) g_free);
	g_slist_free_full(existingtags, (GDestroyNotify) g_free);

	draw_compass(dd);
}

static void draw_wcs_disto(const draw_data_t* dd) {
	if (!gui.show_wcs_disto) return;
	fits *fit = gfit;
	if (!has_wcs(fit) || !fit->keywords.wcslib->lin.dispre) return; // no platesolve or no distortions
	cairo_t *cr = dd->cr;
	cairo_set_dash(cr, NULL, 0, 0);
	cairo_set_line_width(cr, 3. / dd->zoom);
	cairo_set_source_rgb(cr, 0.8, 0.0, 0.0);

	int nbpoints = 20;
	double radius = (dd->zoom < 1. )?  3. : 3. / dd->zoom;

	double paceX = (double)fit->rx / (double)(nbpoints - 1);
	double paceY = (double)fit->ry / (double)(nbpoints - 1);
	double currX = 0.5; // coords in fits/wcs conventions start at (0.5, 0.5) for the bottom left corner
	double currY = 0.5;
	for (int i = 0; i < nbpoints; i++) {
		currY = 0.5;
		for (int j = 0; j < nbpoints; j++) {
			double rawcrd[2] = { currX, currY };
			double discrd[2] = {0., 0.};
			int status = disp2x(fit->keywords.wcslib->lin.dispre, rawcrd, discrd);
			if (!status) {
				double disX = (discrd[0] - rawcrd[0]) * 5. +  rawcrd[0];
				double disY = (discrd[1] - rawcrd[1]) * 5. +  rawcrd[1];
				double startX, startY, endX, endY;
				fits_to_display(currX, currY, &startX, &startY, fit->ry);
				fits_to_display(disX, disY, &endX, &endY, fit->ry);
				cairo_arc(cr, startX, startY, radius,  0., 2. * G_PI);
				cairo_fill(cr);
				cairo_move_to(cr, startX, startY);
				cairo_line_to(cr, endX, endY);
				cairo_stroke(cr);
			}
			currY += paceY;
		}
		currX += paceX;
	}
}

static gdouble x_circle(gdouble x, gdouble radius, gdouble angle) {
	return x + radius * cos(angle);
}

static gdouble y_circle(gdouble y, gdouble radius, gdouble angle) {
	return y + radius * sin(angle);
}

static void draw_arrow(cairo_t *cr, double x1, double y1, double x2, double y2, double ratio) {
	double length = sqrt(pow(x2 - x1, 2) + pow(y2 - y1, 2));
	if (length < 1e-6) return;  // Avoid division by zero
	if (ratio > 1.0) ratio = 1.0;
	if (ratio < 0.0) ratio = 0.0;
	
	// Draw the line
	cairo_move_to(cr, x1, y1);
	cairo_line_to(cr, x2, y2);
	cairo_stroke(cr);
	
	// Draw the arrowhead
	double arrowhead_length = length * ratio;
	double dx = (x2 - x1) / length;  // normalized direction vector
	double dy = (y2 - y1) / length;
	double px = -dy;  // perpendicular vector
	double py = dx;
	
	// Arrowhead base (perpendicular to trajectory)
	double base_x1 = x2 - dx * arrowhead_length + px * arrowhead_length * 0.5;
	double base_y1 = y2 - dy * arrowhead_length + py * arrowhead_length * 0.5;
	double base_x2 = x2 - dx * arrowhead_length - px * arrowhead_length * 0.5;
	double base_y2 = y2 - dy * arrowhead_length - py * arrowhead_length * 0.5;
	
	// Draw arrowhead lines
	cairo_move_to(cr, x2, y2);
	cairo_line_to(cr, base_x1, base_y1);
	cairo_stroke(cr);
	cairo_move_to(cr, x2, y2);
	cairo_line_to(cr, base_x2, base_y2);
	cairo_stroke(cr);
}

static void draw_annotates(const draw_data_t* dd) {
	if (!com.found_object) return;
	gdouble resolution = get_wcs_image_resolution(gfit);
	if (resolution <= 0) return;
	double width = (double) gfit->rx;
	double height = (double) gfit->ry;
	cairo_t *cr = dd->cr;
	cairo_set_dash(cr, NULL, 0, 0);

	cairo_set_line_width(cr, 1.0 / dd->zoom);
	cairo_rectangle(cr, 0., 0., width, height); // to clip the grid
	cairo_clip(cr);
	gboolean show_sso_vectors = get_annotation_visibility(CAT_AN_SSO_VECTORS);

	for (GSList *list = com.found_object; list; list = list->next) {
		CatalogObjects *object = (CatalogObjects *)list->data;
		gdouble radius = object->radius;
		gdouble x = object->x;
		gdouble y = object->y;
		gdouble x1 = object->x1;
		gdouble y1 = object->y1;
		gdouble x2 = object->x2;
		gdouble y2 = object->y2;
		gchar *code = get_catalogue_object_code_pretty(object);
		guint catalog = object->catalogue;
		gboolean revert = FALSE;
		double angle = ANGLE_TOP;
		double addoffset = 0.;
		GdkRGBA gdk_color;

		switch (catalog) {
		case CAT_AN_USER_DSO:
			gdk_rgba_parse(&gdk_color, com.pref.gui.config_colors.color_dso_annotations);
			cairo_set_source_rgba(cr, gdk_color.red, gdk_color.green, gdk_color.blue, gdk_color.alpha);
			break;
		case CAT_AN_USER_SSO:
			gdk_rgba_parse(&gdk_color, com.pref.gui.config_colors.color_sso_annotations);
			cairo_set_source_rgba(cr, gdk_color.red, gdk_color.green, gdk_color.blue, gdk_color.alpha);
			break;
		case CAT_AN_USER_TEMP:
			gdk_rgba_parse(&gdk_color, com.pref.gui.config_colors.color_tmp_annotations);
			cairo_set_source_rgba(cr, gdk_color.red, gdk_color.green, gdk_color.blue, gdk_color.alpha);
			revert = TRUE;
			angle = ANGLE_BOT;
			break;
		default:
		case 0:
			gdk_rgba_parse(&gdk_color, com.pref.gui.config_colors.color_std_annotations);
			if (dd->neg_view) {
				cairo_set_source_rgba(cr, 1.0 - gdk_color.red, 1.0 - gdk_color.green, 1.0 - gdk_color.blue, gdk_color.alpha);
			} else {
				cairo_set_source_rgba(cr, gdk_color.red, gdk_color.green, gdk_color.blue, gdk_color.alpha);
			}
			break;
		}

		radius = radius / resolution / 60.0;
		// radius now in pixels

		point offset = {5., revert ? 5. : -5.};
		if (catalog == CAT_AN_CONST) { // constellation line
			cairo_move_to(cr, x, y);
			cairo_line_to(cr, x1, y1);
			cairo_stroke(cr);
		} else if ((catalog == CAT_AN_USER_TEMP || catalog == CAT_AN_USER_SSO) && (x1 != 0 || y1 != 0)) {
			// Handle sso moving
			if (show_sso_vectors) {
				if (x2 != DBL_MAX && y2 != DBL_MAX) { // we have a trajectory over a sequence
					draw_arrow(cr, x1, y1, x2, y2, 0.1);
				} else {
					draw_arrow(cr, x, y, x1, y1, 0.2);
				}
			}
			cairo_arc(cr, x, y, radius, 0., 2. * M_PI);
			cairo_stroke(cr);
		} else if (radius < 0 || catalog == CAT_AN_CONST_NAME) {
			// objects we don't have an accurate location (LdN, Sh2)
		} else if (radius > 5) {
			cairo_arc(cr, x, y, radius, 0., 2. * G_PI);
			cairo_stroke(cr);
			if (code) {
				cairo_move_to(cr, x_circle(x, radius, angle), y_circle(y, radius, angle));
				offset.x = x_circle(x, radius * 1.3, angle) - x;
				offset.y = y_circle(y, radius * 1.3, angle) - y;
				cairo_line_to(cr, offset.x + x, offset.y + y);
				cairo_stroke(cr);
			}
		} else {
			/* it is punctual */
			cairo_move_to(cr, x, y - 15);
			cairo_line_to(cr, x, y - 5);
			cairo_stroke(cr);
			cairo_move_to(cr, x, y + 15);
			cairo_line_to(cr, x, y + 5);
			cairo_stroke(cr);
			cairo_move_to(cr, x - 15, y);
			cairo_line_to(cr, x - 5, y);
			cairo_stroke(cr);
			cairo_move_to(cr, x + 15, y);
			cairo_line_to(cr, x + 5, y);
			cairo_stroke(cr);
		}
		if (code) {
			gchar *name = code;
			gdouble size = 18 * (com.pref.gui.font_scale / 100.0);
			cairo_select_font_face(cr, "Liberation Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_NORMAL);
			cairo_set_font_size(cr, size / dd->zoom);
			if (revert) {
				cairo_text_extents_t te;
				cairo_text_extents(cr, name, &te); // getting the dimensions of the textbox
				addoffset = te.height;
			}
			cairo_move_to(cr, x + offset.x, y + offset.y + addoffset);
			cairo_show_text(cr, name);
			cairo_stroke(cr);
		}
	}
}

static void draw_rgb_centers(const draw_data_t* dd) {
	if (!gui.comp_layer_centering) return;
	cairo_t *cr = dd->cr;
	cairo_set_dash(cr, NULL, 0, 0);

	double red = gui.comp_layer_centering->saturated_color.red;
	double green = gui.comp_layer_centering->saturated_color.green;
	double blue = gui.comp_layer_centering->saturated_color.blue;
	cairo_set_source_rgb(cr, red, green, blue);
	cairo_set_line_width(cr, 2.0 / dd->zoom);

	double size = 10. / dd->zoom;
	cairo_arc(cr, gui.comp_layer_centering->center.x, gui.comp_layer_centering->center.y, size * 0.5, 0., 2. * G_PI);
	cairo_stroke(cr);
}

static void draw_analysis(const draw_data_t* dd) {
	if (com.tilt) {
		cairo_t *cr = dd->cr;
		cairo_set_dash(cr, NULL, 0, 0);

		cairo_set_source_rgb(cr, 1.0, 0.8, 0.7);
		cairo_set_line_width(cr, 2.0 / dd->zoom);
		cairo_move_to(cr, com.tilt->pt[0].x, com.tilt->pt[0].y);
		cairo_line_to(cr, com.tilt->pt[1].x, com.tilt->pt[1].y);
		cairo_line_to(cr, com.tilt->pt[2].x, com.tilt->pt[2].y);
		cairo_line_to(cr, com.tilt->pt[3].x, com.tilt->pt[3].y);
		cairo_line_to(cr, com.tilt->pt[1].x, com.tilt->pt[1].y);
		cairo_move_to(cr, com.tilt->pt[3].x, com.tilt->pt[3].y);
		cairo_line_to(cr, com.tilt->pt[0].x, com.tilt->pt[0].y);
		cairo_line_to(cr, com.tilt->pt[2].x, com.tilt->pt[2].y);
		cairo_stroke(cr);

		/* draw text */
		cairo_select_font_face(cr, "Purisa", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
		int size = 20.0 / dd->zoom;
		cairo_set_font_size(cr, size);

		/* fwhm 1 */
		gchar *str = g_strdup_printf("%.2f", com.tilt->fwhm[0]);
		cairo_move_to(cr, com.tilt->pt[0].x, com.tilt->pt[0].y - size);
		cairo_show_text(cr, str);
		g_free(str);
		/* fwhm 2 */
		str = g_strdup_printf("%.2f", com.tilt->fwhm[1]);
		cairo_move_to(cr, com.tilt->pt[1].x, com.tilt->pt[1].y - size);
		cairo_show_text(cr, str);
		g_free(str);
		/* fwhm 3 */
		str = g_strdup_printf("%.2f", com.tilt->fwhm[2]);
		cairo_move_to(cr, com.tilt->pt[2].x, com.tilt->pt[2].y + size);
		cairo_show_text(cr, str);
		g_free(str);
		/* fwhm 4 */
		str = g_strdup_printf("%.2f", com.tilt->fwhm[3]);
		cairo_move_to(cr, com.tilt->pt[3].x, com.tilt->pt[3].y + size);
		cairo_show_text(cr, str);
		g_free(str);
		/* fwhm center */
		str = g_strdup_printf("%.2f", com.tilt->fwhm_centre);
		cairo_move_to(cr, gfit->rx / 2.0, (gfit->ry / 2.0) + size);
		cairo_show_text(cr, str);
		cairo_stroke(cr);
		g_free(str);
	}
}

static void draw_regframe(const draw_data_t* dd) {
	if (com.script || com.headless) return;
	if (!sequence_is_loaded()) return;
	if (com.seq.current == RESULT_IMAGE) return;
	if (!drawframe)
		image_display_init_statics();
	if (!siril_toggle_get_active(GTK_WIDGET(drawframe))) return;
	int activelayer = gtk_drop_down_get_selected(seqcombo);
	if (!layer_has_registration(&com.seq, activelayer)) {
		activelayer = seq_has_any_regdata(&com.seq);
		if (activelayer < 0) return;
	}
	if (com.seq.reg_invalidated) return;
	transformation_type min, max;
	guess_transform_from_seq(&com.seq, activelayer, &min, &max, FALSE);
	if (max <= IDENTITY_TRANSFORMATION) return;

	if (guess_transform_from_H(com.seq.regparam[activelayer][com.seq.current].H) == NULL_TRANSFORMATION)
		return; // current image H matrix is null matrix

	// For ext_ref sequences, H matrices are absolute (relative to external ref).
	// Use identity as Href so the frame shows the external reference boundary.
	// For normal sequences, use H[reference_image] so the frame shows the sequence reference.
	Homography Href = { 0 };
	int ref_rx, ref_ry;
	if (com.seq.ext_ref) {
		cvGetEye(&Href);
		ref_rx = com.seq.ext_ref_rx;
		ref_ry = com.seq.ext_ref_ry;
	} else {
		if (guess_transform_from_H(com.seq.regparam[activelayer][com.seq.reference_image].H) == NULL_TRANSFORMATION)
			return;
		Href = com.seq.regparam[activelayer][com.seq.reference_image].H;
		ref_rx = com.seq.is_variable ? com.seq.imgparam[com.seq.reference_image].rx : com.seq.rx;
		ref_ry = com.seq.is_variable ? com.seq.imgparam[com.seq.reference_image].ry : com.seq.ry;
	}

	regframe framing = { 0 };
	framing.pt[0].x = 0.;
	framing.pt[0].y = 0.;
	framing.pt[1].x = (double)ref_rx;
	framing.pt[1].y = 0.;
	framing.pt[2].x = (double)ref_rx;
	framing.pt[2].y = (double)ref_ry;
	framing.pt[3].x = 0.;
	framing.pt[3].y = (double)ref_ry;
	double cogx = 0., cogy = 0., cx, cy;
	for (int i = 0; i < 4; i++) {
		cvTransfPoint(&framing.pt[i].x, &framing.pt[i].y, Href, com.seq.regparam[activelayer][com.seq.current].H, 1.);
		cogx += framing.pt[i].x;
		cogy += framing.pt[i].y;
	}
	cogx *= 0.25;
	cogy *= 0.25;
	cx = (com.seq.is_variable) ? (double)com.seq.imgparam[com.seq.current].rx * 0.5 : (double)com.seq.rx * 0.5;
	cy = (com.seq.is_variable) ? (double)com.seq.imgparam[com.seq.current].ry * 0.5 : (double)com.seq.ry * 0.5;

	cairo_t *cr = dd->cr;
	double size = 10. / dd->zoom;
	cairo_set_dash(cr, NULL, 0, 0);
	gboolean has_disto = seq_has_any_distortion(&com.seq);
	if (max <= SHIFT_TRANSFORMATION)
		cairo_set_source_rgb(cr, 0.0, 0.5, 1.0);
	else {
		if (has_disto)
			cairo_set_source_rgb(cr, 0., 1., 0.5);
		else
			cairo_set_source_rgb(cr, 1., 0., 0.);
	}

	cairo_set_line_width(cr, 2.0 / dd->zoom);
	// reference origin
	cairo_arc(cr, framing.pt[0].x, framing.pt[0].y, size * 0.5, 0., 2. * G_PI);
	cairo_stroke_preserve(cr);
	cairo_fill(cr);
	// reference frame
	cairo_move_to(cr, framing.pt[0].x, framing.pt[0].y);
	cairo_line_to(cr, framing.pt[1].x, framing.pt[1].y);
	cairo_line_to(cr, framing.pt[2].x, framing.pt[2].y);
	cairo_line_to(cr, framing.pt[3].x, framing.pt[3].y);
	cairo_line_to(cr, framing.pt[0].x, framing.pt[0].y);
	cairo_stroke(cr);

	// reference center
	cairo_arc(cr, cogx, cogy, size * 0.5, 0., 2. * G_PI);
	cairo_stroke(cr);
	// current center
	cairo_set_source_rgb(cr, 0., 1., 0.);
	cairo_move_to(cr, cx - size * 0.5, cy);
	cairo_rel_line_to(cr, size, 0.);
	cairo_stroke(cr);
	cairo_move_to(cr, cx, cy - size * 0.5);
	cairo_rel_line_to(cr, 0., size);
	cairo_stroke(cr);
}

void initialize_image_display() {
	int i;
	siril_log_debug("HD AutoStretch bitdepth: %d\n", com.pref.hd_bitdepth);
	gui.hd_remap_max = 1 << (guint) com.pref.hd_bitdepth;
	for (i = 0; i < MAXGRAYVPORT; i++) {
		memset(gui.remap_index[i], 0, sizeof(gui.remap_index[i]));
		last_pente = 0.f;
		last_mode = HISTEQ_DISPLAY;
		// only HISTEQ mode always computes the index, it's a good initializer here
	}
	cairo_matrix_init_identity(&gui.display_matrix);
}

/* this function calculates the "fit to window" zoom values, given the window
 * size in argument and the image size in gfit->
 * Should not be called before displaying the main gray window when using zoom to fit */
double get_zoom_val() {
	int window_width = 0, window_height = 0;
	if (gui.zoom_value > 0.)
		return gui.zoom_value;
	/* else if zoom is < 0, it means fit to window */
	/* Measure the viewport that is actually on screen.  In GTK4 a GtkNotebook
	 * only allocates its visible page, so the off-screen vports' drawareas
	 * report a zero size.  Hardcoding RED_VPORT therefore pinned colour images
	 * (displayed in RGB_VPORT) to the 1.0 fallback, breaking fit-to-window. */
	int vport = gui.cvport;
	if (vport >= 0 && vport < MAXVPORT && gui.view[vport].drawarea) {
		window_width = gtk_widget_get_width(gui.view[vport].drawarea);
		window_height = gtk_widget_get_height(gui.view[vport].drawarea);
	}
	if (window_width <= 1 || window_height <= 1) {
		/* cvport not allocated yet or stale: use whichever vport currently
		 * has a real allocation (only the visible notebook page does). */
		for (int i = 0; i < MAXVPORT; i++) {
			if (!gui.view[i].drawarea)
				continue;
			int w = gtk_widget_get_width(gui.view[i].drawarea);
			int h = gtk_widget_get_height(gui.view[i].drawarea);
			if (w > 1 && h > 1) {
				window_width = w;
				window_height = h;
				break;
			}
		}
	}
	/* FLIS: zoom-to-fit must use the canvas dimensions (the visible
	 * composite), not gfit's dimensions.  gfit is the *active layer*,
	 * which can be sparse / smaller than the canvas — switching to a
	 * sparse layer via flis_active_layer would otherwise cause the
	 * displayed image to zoom in dramatically.  The canvas size is
	 * fixed for a given FLIS regardless of which layer is active. */
	guint img_rx = gfit->rx, img_ry = gfit->ry;
	if (is_current_image_flis()) {
		img_rx = flis_canvas_rx();
		img_ry = flis_canvas_ry();
	}
	if (img_rx == 0 || img_ry == 0 || window_height <= 1 || window_width <= 1)
		return 1.0;
	double wtmp = (double) window_width / (double) img_rx;
	double htmp = (double) window_height / (double) img_ry;
	return min(wtmp, htmp);
}

static void invalidate_image_render_cache(int vport) {
	/* Phase 2 retired the disp_surface render cache; GSK now caches the
	 * snapshot render-node tree per frame.  The cache-invalidation call
	 * sites are kept (they're harmless no-ops here) so that future
	 * additions to the render cache can hook back in without auditing
	 * every remap exit point. */
	(void) vport;
}

void adjust_vport_size_to_image() {
	if (com.script) return;
	double zoom = get_zoom_val();
	if (zoom <= 0.0) return;
	/* Init display matrix from current display state */
	cairo_matrix_t new_matrix;
	/*siril_log_debug("computing matrix for zoom %g and offset [%g, %g]\n",
			zoom, gui.display_offset.x, gui.display_offset.y);*/
	cairo_matrix_init(&new_matrix,
			zoom, 0, 0, zoom,
			gui.display_offset.x,
			gui.display_offset.y);
	if (memcmp(&new_matrix, &gui.display_matrix, sizeof(new_matrix))) {
		invalidate_image_render_cache(-1);
		gui.display_matrix = new_matrix;

		/* Compute the inverse display matrix used for coordinate transformation */
		gui.image_matrix = gui.display_matrix;
		cairo_matrix_invert(&gui.image_matrix);
		//siril_log_debug("  matrix changed\n");
	}
}

/* Drop the cached autostretch parameters so the next STF remap recomputes the
 * midtones balance from the current image and target background. */
void invalidate_autostretch_cache(void) {
	stf_computed = FALSE;
}

void remap_all() {
	/* The render source is DERIVED, not stored: the composite built from
	 * com.uniq->layers for a FLIS document (stage 3.1), otherwise the plain
	 * image in gfit.  This used to be done by pointing gfit at the composite
	 * for the duration of the remap and putting it back at the end, which
	 * every other reader of the global saw too — a worker measuring the image
	 * got the composite instead of the layer it asked for, and anything
	 * holding gfit's rwlock across the window released a different lock than
	 * it acquired.  Passing the fits down the call chain costs nothing and has
	 * neither problem.
	 *
	 * We hold a reference to the composite for the duration of the call, and
	 * the locks of gfit, which also has the mask that tints the image.  If an
	 * operation has one of them, the image is remapped when it is free.
	 *
	 * Future stages 3.2/3.3 replace this with a per-layer GdkTexture cache and
	 * per-tile materialisation; the composite cache here remains the CPU
	 * fallback and the correctness oracle. */
	fits *locked = gfit_reader_trylock();
	gboolean busy = !locked;
	fits *composite = locked ? get_composite(&busy) : NULL;
	if (busy) {
		if (locked)
			gfit_reader_unlock(locked);
		notify_gfit_data_modified_later();
		return;
	}
	fits *fit = composite ? composite : locked;

	/* When auto-refresh is on (default) the autostretch follows every image
	 * change. When off, keep the previously computed parameters so the stretch
	 * stays frozen as the pixels change. */
	if (gui.autostretch_auto_refresh)
		stf_computed = FALSE;
	gboolean ready = fit->type != DATA_UNSUPPORTED && fit->naxes[2] > 0;
	if (!ready) {
		siril_log_debug("data is not loaded yet\n");
	} else if (gui.rendering_mode == HISTEQ_DISPLAY || gui.rendering_mode == STF_DISPLAY) {
		for (int i = 0; ready && i < fit->naxes[2]; i++)
			ready = build_channel_curve(i, fit);
	} else {
		build_curves(fit);
	}
	if (ready)
		fill_viewports(fit);
	flis_composite_unref(composite);
	gfit_reader_unlock(locked);
}

void redraw(remap_type doremap) {
	if (com.script && !com.python_script) return;
	switch (doremap) {
		case REDRAW_OVERLAY:
			break;
		case REDRAW_IMAGE:
			invalidate_image_render_cache(-1);
			break;
		case REDRAW_ALL:
			/* redraw the 9-panel mosaic dialog if needed */
			redraw_aberration_inspector();
			break;
		default:
			siril_log_debug("UNKNOWN REMAP\n\n");
	}
	request_gtk_redraw_of_cvport();
}

static gboolean redraw_idle(gpointer p) {
	redraw((remap_type)GPOINTER_TO_INT(p)); // draw stars
	return FALSE;
}

static gpointer redraw_idle_thread_func(gpointer data) {
	sample_mutex_lock();
	execute_idle_and_wait_for_it(redraw_idle, data);
	sample_mutex_unlock();
	return FALSE;
}

void queue_redraw_and_wait_for_it(remap_type doremap) {
	if (g_main_context_is_owner(g_main_context_default())) {
		redraw(doremap);
	} else if (!com.headless && processing_script_kind() == NOT_A_SCRIPT) {
		GThread *thread = g_thread_new("redraw", redraw_idle_thread_func, GINT_TO_POINTER((int)doremap));
		g_thread_join(thread);
	}
}

gboolean redraw_mask_idle(gpointer p) {
	gboolean remap_tints = GPOINTER_TO_INT(p);
	fits *locked = gfit_reader_trylock();
	if (!locked) {
		if (!com.quitting)
			g_timeout_add(100, redraw_mask_idle, p);
		return FALSE;
	}
	/* §4.2 mask-view radio: route through flis_get_displayed_mask so the
	 * tab paints whichever source (processing or active-layer lmask) the
	 * user picked.  For non-FLIS the helper just returns gfit->mask. */
	mask_t display_mask = { 0 };
	if (flis_get_displayed_mask(&display_mask))
		remap_mask(&display_mask);
	gfit_reader_unlock(locked);
	if (com.pref.gui.mask_tints_vports) {
		/* Only remap the image vports when the mask data changed under them
		 * (remap_tints): callers that just remapped (e.g. the image worker's
		 * notify_gfit_data_modified()) already have the tint applied, and a
		 * second full remap here would be pure duplication.
		 * Reader lock released before this call: notify_gfit_data_modified()
		 * re-enters the remap path, which takes the lock itself. */
		if (remap_tints)
			notify_gfit_data_modified();
		redraw(REDRAW_ALL); // need to redraw all so the tinted vports repaint
	}
	return FALSE;
}

void queue_redraw_mask(gboolean remap_tints) {
	siril_add_idle(redraw_mask_idle, GINT_TO_POINTER(remap_tints));
}

void queue_redraw(remap_type doremap) {
	// request a redraw from another thread
	siril_add_idle(redraw_idle, GINT_TO_POINTER((int)doremap));
}

/* The legacy GtkDrawingArea-driven Cairo redraw_drawingarea entry point
 * was removed in Phase 2.  All on-screen image rendering now flows
 * through SirilImageView::snapshot, and the Cairo save / clipboard
 * pathway calls draw_main_image directly via
 * add_image_and_label_to_cairo. */

point get_center_of_vport() {
	image_display_init_statics();
	GtkWidget *widget = imgdisp_drawing_r;

	guint window_width = gtk_widget_get_width(widget);
	guint window_height = gtk_widget_get_height(widget);

	point center = { window_width / 2., window_height / 2. };

	return center;
}

void add_image_and_label_to_cairo(cairo_t *cr, int vport) {
	draw_data_t dd;
	image_display_init_statics();
	GtkWidget *widget = imgdisp_drawing_r;
	GAction *action_neg = g_action_map_lookup_action(G_ACTION_MAP(imgdisp_app_win), "negative-view");
	GVariant *state = g_action_get_state(action_neg);

	dd.vport = vport;
	dd.cr = cr;
	dd.window_width = gtk_widget_get_width(widget);
	dd.window_height = gtk_widget_get_height(widget);
	dd.zoom = get_zoom_val();
	dd.image_width = gfit->rx;
	dd.image_height = gfit->ry;
	dd.filter = (dd.zoom < 1.0) ? CAIRO_FILTER_GOOD : CAIRO_FILTER_NEAREST;
	dd.neg_view = g_variant_get_boolean(state);
	g_variant_unref(state);

	/* RGB or gray images */
	draw_main_image(&dd);
	/* detected stars and highlight the selected star */
	g_mutex_lock(&com.mutex);
	draw_stars(&dd);
	g_mutex_unlock(&com.mutex);
	/* wcs_grid */
	draw_wcs_grid(&dd);
	/* detected objects */
	draw_annotates(&dd);
	/* analysis */
	draw_analysis(&dd);
	/* distortions */
	draw_wcs_disto(&dd);
}
