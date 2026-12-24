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
 */

/*
 * flis_gpu_compose.h — per-layer per-tile GdkTexture cache + GSK
 * push_blend composition path (stages 3.2 + 3.3).
 *
 * For FLIS files whose layer stack can be expressed in GSK
 * primitives (translatable blend modes, base-layer covers canvas),
 * each visible layer is uploaded as a grid of per-tile BGRA8
 * textures with stretch and mono tint baked in.  Tiles materialise
 * lazily based on the visible-canvas rect passed to the render call,
 * so off-screen tiles on multi-100-Mpix mosaics never hit GPU memory.
 *
 * Property-only changes (opacity, visibility, blend mode swap on an
 * existing layer) require no texture rebuild — they just change the
 * snapshot tree on the next frame.  Pixel/tint/extent changes
 * invalidate one layer's tile grid; stretch changes invalidate all
 * (the stretch is baked into each tile).
 *
 * Layers with active lmask are supported via a single per-layer
 * lmask texture used as a luminance mask source.  Sparse layers are
 * placed at their FITS position_x/y via per-tile snapshot rects;
 * groups composite into sub-trees wrapped in
 * push_opacity(group_opacity) + push_blend(group_blend_mode).
 */

#ifndef FLIS_GPU_COMPOSE_H
#define FLIS_GPU_COMPOSE_H

#include <glib.h>
#include <gtk/gtk.h>

/* Returns TRUE if every layer in @layers can be rendered via the
 * GPU compose path.  When this returns FALSE the caller must fall
 * back to the §3.1 CPU composite.  Reasons to fall back:
 *   • Any layer uses FLIS_BLEND_CHROMA (LRGB — no GSK equivalent)
 *   • The base layer is sparse, or in a non-PASS_THROUGH group
 *   • A group's blend mode has no GSK equivalent
 *   • Empty layer list */
gboolean flis_gpu_compose_compatible(GSList *layers);

/* Notify the tile cache that the display LUT contents changed (rendering
 * mode switch, ICC change baked into the LUT).  Baked tiles carry the
 * stamp and rebuild lazily on the next render. */
void flis_gpu_compose_bump_lut_stamp(void);

/* Returns FALSE, having drawn nothing, if the layers could not be rendered
 * this way (out of memory or of cache slots): use the CPU composite.
 *
 * Render @layers into @snapshot inside the rectangle @dst_rect (in
 * widget-space pixels).  The canvas-to-widget transform must already
 * be on @snapshot's stack (caller does gtk_snapshot_save /
 * push_transform around this call).
 *
 * @visible_canvas is an optional culling hint in canvas image-space
 * (display top-down): tiles whose canvas rect does not intersect
 * this rect are skipped (no texture materialised, no GdkTexture
 * appended).  Pass NULL to draw all tiles unconditionally.
 *
 * Requires flis_gpu_compose_compatible(layers) == TRUE; callers
 * must check before invoking.  The textures are built by a background
 * thread, which queues a redraw as they become ready: this frame shows
 * the ones there are, outdated or coarse as they may be.
 * Stretch lo/hi are read from gui.lo / gui.hi at call time; the
 * textures are outdated when they change. */
gboolean flis_gpu_compose_render(GtkSnapshot *snapshot,
                              GSList *layers,
                              guint canvas_w, guint canvas_h,
                              const graphene_rect_t *dst_rect,
                              const graphene_rect_t *visible_canvas,
                              GskScalingFilter filter);

/* Stop the background thread that builds the textures and wait for it to
 * finish.  Call before changing or freeing the layers without the stack lock.
 * Only the next flis_gpu_compose_render() starts it again: unless on the main
 * thread, have redraws suppressed. */
void flis_gpu_compose_drain(void);

/* Mark the cached textures belonging to one layer outdated.  Call after
 * a layer's pixel data, tint, or lmask data changes.  No-op if the
 * layer was never cached. */
void flis_gpu_compose_invalidate_layer(gint item_id);

/* Drop just the lmask texture for one layer.  Cheaper than
 * invalidate_layer when only the layer mask data changed.  No-op
 * if the layer was never cached or had no lmask. */
void flis_gpu_compose_invalidate_lmask(gint item_id);

/* Mark every cached texture outdated.  Call when the stretch state
 * (gui.lo / gui.hi) changes, the layer stack order changes, or the
 * display mode (HISTEQ / STF / LINEAR) changes.  They stay on screen until
 * new ones are ready. */
void flis_gpu_compose_invalidate_all(void);

/* Release every GPU resource owned by the cache.  Called on image
 * close.  Idempotent. */
void flis_gpu_compose_free_all(void);

#endif /* FLIS_GPU_COMPOSE_H */
