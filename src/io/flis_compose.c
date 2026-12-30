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

/*
 * flis_compose.c — FLIS layer compositing kernel.
 *
 * Extracted from the original flis-branch src/gui/image_display.c so that
 * the pure-algorithm compositing kernel lives in src/io/ alongside the
 * FLIS container format itself.  The kernel takes a GSList of
 * flis_layer_t* and returns a newly allocated fits* containing the float
 * RGB composite.  It is callable from non-GUI code paths:
 *   - merge-down  (flis_merge_down_layer in image_format_flis.c)
 *   - flatten     (flis_flatten_all)
 *   - thumbnail   (save-time HDU 0 generation)
 *   - tests       (per-blend-mode pixel-correctness suites in stage 1.7)
 *
 * The display layer (src/gui-gtk4/image_display.c, stage 3) keeps the
 * composite cache and the texture upload pipeline; it calls this kernel
 * when the per-layer GdkTexture path is unavailable (fallback) and uses
 * it as the correctness oracle for the GPU compose path.
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <glib.h>

#include "core/icc_profile.h"
#include "core/proto.h"         /* roundf_to_WORD, USHRT_MAX_SINGLE */
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/flis_compose.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"

static fits *flis_render_layers_internal(GSList *layers,
                                         const flis_render_ctx *ctx,
                                         gboolean sub_composite,
                                         gboolean first_raw);

/* The document's own rendering context.  Zeroed when there is no document —
 * hand-built layer lists in the unit tests fall back to the first layer's
 * dimensions, as they always have. */
static flis_render_ctx ctx_from_document(void) {
    flis_render_ctx ctx = { 0 };
    if (com.uniq) {
        ctx.canvas_w = com.uniq->canvas_w;
        ctx.canvas_h = com.uniq->canvas_h;
        ctx.bg_r     = com.uniq->canvas_bg_r;
        ctx.bg_g     = com.uniq->canvas_bg_g;
        ctx.bg_b     = com.uniq->canvas_bg_b;
        ctx.groups   = com.uniq->groups;
    }
    return ctx;
}

static flis_group_t *ctx_group_by_id(const flis_render_ctx *ctx, gint id) {
    for (GSList *g = ctx->groups; g; g = g->next) {
        flis_group_t *grp = (flis_group_t *)g->data;
        if (grp && grp->item_id == id)
            return grp;
    }
    return NULL;
}

fits *flis_render_layers(GSList *layers) {
    flis_render_ctx ctx = ctx_from_document();
    return flis_render_layers_internal(layers, &ctx, FALSE, FALSE);
}

fits *flis_render_layers_ctx(GSList *layers, const flis_render_ctx *ctx,
                             gboolean sub_composite, gboolean first_raw) {
    flis_render_ctx empty = { 0 };
    return flis_render_layers_internal(layers, ctx ? ctx : &empty,
                                       sub_composite, first_raw);
}

flis_layer_t *flis_compose_passthrough_layer(GSList *layers,
                                             const flis_render_ctx *ctx) {
    if (!layers || layers->next)
        return NULL;
    flis_render_ctx doc;
    if (!ctx) {
        doc = ctx_from_document();
        ctx = &doc;
    }
    flis_layer_t *lay = (flis_layer_t *)layers->data;
    if (!lay || !lay->fit)
        return NULL;
    const fits *fit = lay->fit;
    if (fit->naxes[2] != 1 && fit->naxes[2] != 3)
        return NULL;
    if (!lay->visible || lay->blend_mode != FLIS_BLEND_NORMAL
        || lay->opacity < 1.f)
        return NULL;
    if (lay->has_tint && (lay->layer_tint.r != 1.0 || lay->layer_tint.g != 1.0
                          || lay->layer_tint.b != 1.0))
        return NULL;
    if (lay->lmask && lay->lmask_active)
        return NULL;
    if (lay->position_x != 0 || lay->position_y != 0)
        return NULL;
    /* Same canvas fallback as the compositor: no canvas = the layer's dims. */
    if (ctx->canvas_w && ctx->canvas_h
        && (fit->rx != ctx->canvas_w || fit->ry != ctx->canvas_h))
        return NULL;
    if (ctx->bg_r != 0.0 || ctx->bg_g != 0.0 || ctx->bg_b != 0.0)
        return NULL;
    if (lay->group_id) {
        const flis_group_t *grp = ctx_group_by_id(ctx, lay->group_id);
        if (!grp || !grp->visible || grp->opacity < 1.f
            || (grp->blend_mode != FLIS_BLEND_NORMAL
                && grp->blend_mode != FLIS_BLEND_PASS_THROUGH))
            return NULL;
    }
    return lay;
}

/* Merge-down variant: the first (bottom) layer is painted RAW — tint only,
 * no blend mode / opacity / mask — because merge-down's contract is that
 * the surviving layer RETAINS those parameters; baking them into the
 * merged pixels would apply them twice.  The top layer(s) blend normally
 * with their own parameters. */
fits *flis_render_layers_merge(GSList *layers) {
    flis_render_ctx ctx = ctx_from_document();
    return flis_render_layers_internal(layers, &ctx, TRUE, TRUE);
}

/* =====================================================================
 * Per-tile BGRA8 bake helpers.
 *
 * These are the byte-level pixel pumps the GPU-compose path
 * (src/gui-gtk4/flis_gpu_compose.c) uses to fill GdkTexture-backed
 * tiles.  They live here (rather than in the GTK-only compose file)
 * so that they're available to the headless test binaries, which
 * link against libsiril.a only.
 *
 * No GTK / GdkTexture types involved — caller supplies the output
 * buffer.  Y-flip from FITS bottom-up to display top-down happens
 * inside the loops.
 * ===================================================================== */

gboolean flis_compose_bake_tile_bgra8(const flis_layer_t *lay,
                                       int tile_dim,
                                       int tx, int ty,
                                       int tile_w, int tile_h,
                                       int mip,
                                       int guard,
                                       const BYTE *lut,
                                       uint8_t *out_bgra) {
    if (!lay || !lay->fit || !lut || !out_bgra) return FALSE;
    if (tile_dim <= 0 || tx < 0 || ty < 0) return FALSE;
    if (tile_w <= 0 || tile_h <= 0) return FALSE;
    if (mip <= 0 || (mip & (mip - 1)) != 0) return FALSE;       /* power of 2 */
    if ((tile_w % mip) != 0 || (tile_h % mip) != 0) return FALSE;
    if (guard < 0) return FALSE;

    const fits *fit = lay->fit;
    const int   layer_w = (int)fit->rx;
    const int   layer_h = (int)fit->ry;
    const int   tile_x0 = tx * tile_dim;
    const int   tile_y0 = ty * tile_dim;       /* layer-local display row 0 of tile */
    if (tile_x0 + tile_w > layer_w || tile_y0 + tile_h > layer_h)
        return FALSE;

    const gboolean is_rgb = (fit->naxes[2] >= 3);
    const float tr = lay->has_tint ? (float)lay->layer_tint.r : 1.f;
    const float tg = lay->has_tint ? (float)lay->layer_tint.g : 1.f;
    const float tb = lay->has_tint ? (float)lay->layer_tint.b : 1.f;
    const int   inner_w = tile_w / mip;
    const int   inner_h = tile_h / mip;
    const int   out_w   = inner_w + 2 * guard;
    const int   out_h   = inner_h + 2 * guard;

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static)
#endif
    for (int out_y = 0; out_y < out_h; out_y++) {
        /* local_y is the tile-local source row this output row represents.
         * Without guards, out_y -> out_y*mip.  With guards, out_y in
         * [0, guard) is a top border (negative source rows), out_y in
         * [guard, guard+inner_h) is the canonical region, and
         * [guard+inner_h, out_h) is a bottom border.  Outside [0, layer_h)
         * we edge-clamp the layer-local display row. */
        const int local_y       = (out_y - guard) * mip;
        int       layer_disp_y  = tile_y0 + local_y;
        if (layer_disp_y < 0)        layer_disp_y = 0;
        if (layer_disp_y >= layer_h) layer_disp_y = layer_h - 1;
        const int layer_fits_y  = layer_h - 1 - layer_disp_y;
        const size_t src_row_base = (size_t)layer_fits_y * layer_w;
        const size_t dst_row    = (size_t)out_y * out_w * 4;
        for (int out_x = 0; out_x < out_w; out_x++) {
            const int local_x   = (out_x - guard) * mip;
            int layer_x = tile_x0 + local_x;
            if (layer_x < 0)        layer_x = 0;
            if (layer_x >= layer_w) layer_x = layer_w - 1;
            const size_t src_i  = src_row_base + (size_t)layer_x;
            const size_t dst_i  = dst_row + (size_t)out_x * 4;
            /* No data: transparent, whatever the display curve makes of 0.  The
             * tint cannot make a pixel with data invisible here, unless it is
             * black, which the compositor treats as no data too. */
            const float v0 = fit->type == DATA_USHORT ? (float)fit->pdata[0][src_i]
                                                      : fit->fpdata[0][src_i];
            float sum;    /* as FLIS_HAS_DATA() */
            if (is_rgb)
                sum = fit->type == DATA_USHORT
                    ? v0 + (float)fit->pdata[1][src_i] + (float)fit->pdata[2][src_i]
                    : fabsf(v0) + fabsf(fit->fpdata[1][src_i]) + fabsf(fit->fpdata[2][src_i]);
            else
                sum = fabsf(v0 * tr) + fabsf(v0 * tg) + fabsf(v0 * tb);
            if (!(sum > 0.f)) {
                memset(out_bgra + dst_i, 0, 4);
                continue;
            }
            BYTE r_b, g_b, b_b;
            if (is_rgb) {
                if (fit->type == DATA_USHORT) {
                    r_b = lut[fit->pdata[0][src_i]];
                    g_b = lut[fit->pdata[1][src_i]];
                    b_b = lut[fit->pdata[2][src_i]];
                } else {
                    WORD r = roundf_to_WORD(fit->fpdata[0][src_i] * USHRT_MAX_SINGLE);
                    WORD g = roundf_to_WORD(fit->fpdata[1][src_i] * USHRT_MAX_SINGLE);
                    WORD b = roundf_to_WORD(fit->fpdata[2][src_i] * USHRT_MAX_SINGLE);
                    r_b = lut[r];
                    g_b = lut[g];
                    b_b = lut[b];
                }
            } else {
                BYTE v_b;
                if (fit->type == DATA_USHORT) {
                    v_b = lut[fit->pdata[0][src_i]];
                } else {
                    WORD v = roundf_to_WORD(fit->fpdata[0][src_i] * USHRT_MAX_SINGLE);
                    v_b = lut[v];
                }
                if (lay->has_tint) {
                    float vf = (float)v_b;
                    r_b = (BYTE)fminf(255.f, vf * tr);
                    g_b = (BYTE)fminf(255.f, vf * tg);
                    b_b = (BYTE)fminf(255.f, vf * tb);
                } else {
                    r_b = g_b = b_b = v_b;
                }
            }
            out_bgra[dst_i + 0] = b_b;
            out_bgra[dst_i + 1] = g_b;
            out_bgra[dst_i + 2] = r_b;
            out_bgra[dst_i + 3] = 255;
        }
    }
    return TRUE;
}

gboolean flis_compose_bake_lmask_g8(const flis_layer_t *lay,
                                        uint8_t *out) {
    if (!lay || !lay->lmask || !lay->lmask->data || !out) return FALSE;

    const guint w = lay->lmask->w;
    const guint h = lay->lmask->h;
    const guint8 bp = lay->lmask->bitpix;
    const void *src = lay->lmask->data;

#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static)
#endif
    for (guint y = 0; y < h; y++) {
        const size_t src_row = (size_t)(h - 1 - y) * w;
        const size_t dst_row = (size_t)y * w;
        for (guint x = 0; x < w; x++) {
            const size_t src_i = src_row + x;
            BYTE v;
            switch (bp) {
                case 8:  v = ((const uint8_t  *)src)[src_i]; break;
                case 16: v = (BYTE)(((const uint16_t *)src)[src_i] >> 8); break;
                case 32: {
                    float f = ((const float *)src)[src_i];
                    v = (BYTE)fminf(255.f, fmaxf(0.f, f * 255.f));
                    break;
                }
                default: v = 0; break;
            }
            out[dst_row + x] = v;
        }
    }
    return TRUE;
}

/* =========================================================================
 * FLIS compositing inner-loop macros
 *
 * Option B: the blend mode switch is hoisted above all pixel loops.
 *   Each case of FLIS_DISPATCH expands to a dedicated inner loop whose
 *   body is a pure arithmetic expression with no branches.  The compiler
 *   can auto-vectorise each instantiation independently.
 *
 * Option C: masked and unmasked loops are separate macro expansions.
 *   Neither contains a per-pixel branch for the mask check.
 *
 * Variable conventions inside macro bodies (underscore prefix avoids
 * clashing with outer-scope names):
 *   _y, _x, _i, _row  -- loop indices and pixel offset
 *   _alpha             -- per-pixel effective alpha (masked variant only)
 *   _c, _k             -- used in the USHORT conversion pass
 *
 * Blend expression variables (declared inside each inner loop):
 *   sr, sg, sb  -- source pixel RGB [0,1] after tint applied
 *   dr, dg, db  -- destination pixel RGB [0,1] from previous composite
 *
 * Tint scalars TR/TG/TB are loop-invariant float constants.  For RGB or
 * untinted mono layers they are 1.f, which the compiler folds so that
 * pre_r[_i]*1.f compiles to a plain load.
 * ========================================================================= */

/* OMP pragma helper -- emits nothing when OpenMP is not compiled in.  Only
 * SIMD here: threading is over row bands, one level up (render_band). */
#ifdef _OPENMP
#  define FLIS_OMP_SIMD          _Pragma("omp simd")
#else
#  define FLIS_OMP_SIMD
#endif

/* For the per-pixel functions: a loop with a call left in it is not vectorised */
#if defined(__GNUC__) || defined(__clang__)
#define FLIS_INLINE inline __attribute__((always_inline))
#else
#define FLIS_INLINE inline
#endif

/* Minimum, maximum and clamp to [0,1], as plain comparisons.  Not fminf() and
 * fmaxf(): their handling of NaN keeps the compiler from using the minimum and
 * maximum instructions, and one call to them is enough to keep a whole loop
 * from being vectorised.  A NaN clamps to 0. */
static inline float flis_min(float a, float b) { return a < b ? a : b; }
static inline float flis_max(float a, float b) { return a > b ? a : b; }
static inline float flis_c01(float v) { return flis_min(flis_max(v, 0.f), 1.f); }
#define FLIS_C01(v)  flis_c01(v)

/* Porter-Duff 'over': blended*alpha + dst*(1-alpha) */
#define FLIS_OVER(b, d, a)  FLIS_C01((b) * (a) + (d) * (1.f - (a)))

/* @cond ? @a : @b, on the bits.  Written with the conditional operator, the
 * compiler turns the choice back into a branch around the arithmetic of the
 * side that is not taken (which might trap), and does not vectorise the loop.
 * The blend functions below compute both sides, then pick. */
static inline float flis_pick(gboolean cond, float a, float b) {
    union { float f; guint32 u; } x = { .f = a }, y = { .f = b };
    const guint32 m = -(guint32)(cond != 0);
    x.u = (x.u & m) | (y.u & ~m);
    return x.f;
}

/* Soft light (W3C formula) */
static inline float flis_soft_light(float s, float d) {
    const float poly = ((16.f * d - 12.f) * d + 4.f) * d;
    const float root = sqrtf(d);
    const float dd = flis_pick(d <= 0.25f, poly, root);
    const float lo = d - (1.f - 2.f * s) * d * (1.f - d);
    const float hi = d + (2.f * s - 1.f) * (dd - d);
    return flis_pick(s <= 0.5f, lo, hi);
}
#define FLIS_SL(s, d)  flis_soft_light(s, d)

/* Hard light; overlay is the same with the two layers swapped */
static inline float flis_hard_light(float s, float d) {
    const float lo = 2.f * s * d;
    const float hi = 1.f - 2.f * (1.f - s) * (1.f - d);
    return flis_pick(s < 0.5f, lo, hi);
}

/* Color-dodge and color-burn; the quotient is not used where it divides by 0 */
static inline float flis_dodge(float s, float d) {
    const float q = flis_min(d / (1.f - s), 1.f);
    return flis_pick(s >= 1.f, 1.f, q);
}
static inline float flis_burn(float s, float d) {
    const float q = 1.f - flis_min((1.f - d) / s, 1.f);
    return flis_pick(s <= 0.f, 0.f, q);
}
#define FLIS_DODGE(s, d)  flis_dodge(s, d)
#define FLIS_BURN(s, d)   flis_burn(s, d)

/* -------------------------------------------------------------------------
 * Unified blend loop macros — work for both full-canvas and sparse layers.
 *
 * Variables from the surrounding scope (blend_source / render_band):
 *   y0, y1      — canvas rows to draw: layer ∩ canvas ∩ band
 *   x0, x1      — canvas columns to draw: layer ∩ canvas
 *   b0, W       — first canvas row held by out_*, and its row stride
 *   pre_r/g/b   — source planes, already pointing at (x0, y0)
 *   src_stride  — source row stride
 *   mask_data   — alpha in [0,1], already pointing at (x0, y0), or NULL
 *   mask_stride — mask row stride
 *   valid_min   — see below
 *
 * Zero-pixel convention: source pixels where all channels are 0 are "no
 * data" (rotation/undistortion borders).  _valid zeroes the alpha
 * branchlessly for such pixels, leaving the destination unchanged.  It
 * applies to LAYERS (valid_min = 0).  A group composite carries a real alpha
 * plane, so there black is a colour and valid_min is negative.
 * Negative channels are data; a NaN is not.
 * FLIS_BASE_LOOP is exempt — it paints the raw base of a merge-down.
 * ------------------------------------------------------------------------- */
#define FLIS_HAS_DATA(R, G, B) (fabsf(R) + fabsf(G) + fabsf(B) > valid_min)

#define FLIS_BASE_LOOP(TR, TG, TB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            out_r[_i] = FLIS_C01(pre_r[_li] * (TR)); \
            out_g[_i] = FLIS_C01(pre_g[_li] * (TG)); \
            out_b[_i] = FLIS_C01(pre_b[_li] * (TB)); \
        } \
    } \
} while (0)

#define FLIS_BLEND_LOOP(TR, TG, TB, BR, BG, BB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            out_r[_i] = FLIS_OVER((BR), dr, _alpha); \
            out_g[_i] = FLIS_OVER((BG), dg, _alpha); \
            out_b[_i] = FLIS_OVER((BB), db, _alpha); \
        } \
    } \
} while (0)

#define FLIS_BLEND_LOOP_MASKED(TR, TG, TB, BR, BG, BB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        const size_t _mrow = (size_t)(_y - y0) * mask_stride; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * mask_data[_mrow + (size_t)_dx] \
                                 * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            out_r[_i] = FLIS_OVER((BR), dr, _alpha); \
            out_g[_i] = FLIS_OVER((BG), dg, _alpha); \
            out_b[_i] = FLIS_OVER((BB), db, _alpha); \
        } \
    } \
} while (0)

/* HSL loop: opacity is passed into flis_blend_hsl_pixel and consumed there
 * (component-space interpolation).  No outer FLIS_OVER is applied.  MODE is a
 * constant, so that the choice of component is made outside of the loop. */
#define FLIS_HSL_LOOP(MODE, TR, TG, TB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            flis_blend_hsl_pixel(MODE, _alpha, \
                                 sr, sg, sb, dr, dg, db, \
                                 &out_r[_i], &out_g[_i], &out_b[_i]); \
        } \
    } \
} while (0)

#define FLIS_HSL_LOOP_MASKED(MODE, TR, TG, TB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        const size_t _mrow = (size_t)(_y - y0) * mask_stride; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * mask_data[_mrow + (size_t)_dx] \
                                 * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            flis_blend_hsl_pixel(MODE, _alpha, \
                                 sr, sg, sb, dr, dg, db, \
                                 &out_r[_i], &out_g[_i], &out_b[_i]); \
        } \
    } \
} while (0)

/* CHROMA loop: calls flis_blend_chroma_pixel which handles opacity
 * via FLIS_OVER internally. */
#define FLIS_CHROMA_LOOP(TR, TG, TB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            flis_blend_chroma_pixel(_alpha, \
                                    sr, sg, sb, dr, dg, db, \
                                    &out_r[_i], &out_g[_i], &out_b[_i]); \
        } \
    } \
} while (0)

#define FLIS_CHROMA_LOOP_MASKED(TR, TG, TB) \
do { \
    for (gint _y = y0; _y < y1; _y++) { \
        const size_t _srow = (size_t)(_y - y0) * src_stride; \
        const size_t _drow = (size_t)(_y - b0) * W + (size_t)x0; \
        const size_t _mrow = (size_t)(_y - y0) * mask_stride; \
        FLIS_OMP_SIMD \
        for (gint _dx = 0; _dx < (x1 - x0); _dx++) { \
            const size_t _li = _srow + (size_t)_dx; \
            const size_t _i  = _drow + (size_t)_dx; \
            const float sr = pre_r[_li] * (TR); \
            const float sg = pre_g[_li] * (TG); \
            const float sb = pre_b[_li] * (TB); \
            const float _valid = flis_pick(FLIS_HAS_DATA(sr, sg, sb), 1.f, 0.f); \
            const float _alpha = global_opacity * mask_data[_mrow + (size_t)_dx] \
                                 * _valid; \
            const float dr = out_r[_i]; \
            const float dg = out_g[_i]; \
            const float db = out_b[_i]; \
            flis_blend_chroma_pixel(_alpha, \
                                    sr, sg, sb, dr, dg, db, \
                                    &out_r[_i], &out_g[_i], &out_b[_i]); \
        } \
    } \
} while (0)

/* -------------------------------------------------------------------------
 * FLIS_DISPATCH -- hoisted blend mode switch (Option B).
 *
 * Called once per layer.  Selects the masked or unmasked loop variant
 * (Option C) and then the blend-mode-specific inner loop.  Each case
 * expands to a fully inlined, branchless, SIMD-vectorisable loop body.
 *
 * TR, TG, TB: tint scalars passed through to the inner loops.
 * ------------------------------------------------------------------------- */
#define FLIS_DISPATCH(TR, TG, TB) \
do { \
    if (mask_data) { \
        switch (mode) { \
            case FLIS_BLEND_NORMAL: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, sr,sg,sb); break; \
            case FLIS_BLEND_MULTIPLY: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    sr*dr, sg*dg, sb*db); break; \
            case FLIS_BLEND_SCREEN: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    1.f-(1.f-sr)*(1.f-dr), \
                    1.f-(1.f-sg)*(1.f-dg), \
                    1.f-(1.f-sb)*(1.f-db)); break; \
            case FLIS_BLEND_OVERLAY: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    flis_hard_light(dr,sr), \
                    flis_hard_light(dg,sg), \
                    flis_hard_light(db,sb)); break; \
            case FLIS_BLEND_SOFT_LIGHT: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    FLIS_SL(sr,dr), FLIS_SL(sg,dg), FLIS_SL(sb,db)); break; \
            case FLIS_BLEND_HARD_LIGHT: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    flis_hard_light(sr,dr), \
                    flis_hard_light(sg,dg), \
                    flis_hard_light(sb,db)); break; \
            case FLIS_BLEND_COLOR_DODGE: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    FLIS_DODGE(sr,dr), \
                    FLIS_DODGE(sg,dg), \
                    FLIS_DODGE(sb,db)); break; \
            case FLIS_BLEND_COLOR_BURN: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    FLIS_BURN(sr,dr), \
                    FLIS_BURN(sg,dg), \
                    FLIS_BURN(sb,db)); break; \
            case FLIS_BLEND_DARKEN: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    flis_min(sr,dr), flis_min(sg,dg), flis_min(sb,db)); break; \
            case FLIS_BLEND_LIGHTEN: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    flis_max(sr,dr), flis_max(sg,dg), flis_max(sb,db)); break; \
            case FLIS_BLEND_DIFFERENCE: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    fabsf(sr-dr), fabsf(sg-dg), fabsf(sb-db)); break; \
            case FLIS_BLEND_EXCLUSION: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, \
                    sr+dr-2.f*sr*dr, \
                    sg+dg-2.f*sg*dg, \
                    sb+db-2.f*sb*db); break; \
            default: \
                FLIS_BLEND_LOOP_MASKED(TR,TG,TB, sr,sg,sb); break; \
        } \
    } else { \
        switch (mode) { \
            case FLIS_BLEND_NORMAL: \
                FLIS_BLEND_LOOP(TR,TG,TB, sr,sg,sb); break; \
            case FLIS_BLEND_MULTIPLY: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    sr*dr, sg*dg, sb*db); break; \
            case FLIS_BLEND_SCREEN: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    1.f-(1.f-sr)*(1.f-dr), \
                    1.f-(1.f-sg)*(1.f-dg), \
                    1.f-(1.f-sb)*(1.f-db)); break; \
            case FLIS_BLEND_OVERLAY: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    flis_hard_light(dr,sr), \
                    flis_hard_light(dg,sg), \
                    flis_hard_light(db,sb)); break; \
            case FLIS_BLEND_SOFT_LIGHT: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    FLIS_SL(sr,dr), FLIS_SL(sg,dg), FLIS_SL(sb,db)); break; \
            case FLIS_BLEND_HARD_LIGHT: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    flis_hard_light(sr,dr), \
                    flis_hard_light(sg,dg), \
                    flis_hard_light(sb,db)); break; \
            case FLIS_BLEND_COLOR_DODGE: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    FLIS_DODGE(sr,dr), \
                    FLIS_DODGE(sg,dg), \
                    FLIS_DODGE(sb,db)); break; \
            case FLIS_BLEND_COLOR_BURN: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    FLIS_BURN(sr,dr), \
                    FLIS_BURN(sg,dg), \
                    FLIS_BURN(sb,db)); break; \
            case FLIS_BLEND_DARKEN: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    flis_min(sr,dr), flis_min(sg,dg), flis_min(sb,db)); break; \
            case FLIS_BLEND_LIGHTEN: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    flis_max(sr,dr), flis_max(sg,dg), flis_max(sb,db)); break; \
            case FLIS_BLEND_DIFFERENCE: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    fabsf(sr-dr), fabsf(sg-dg), fabsf(sb-db)); break; \
            case FLIS_BLEND_EXCLUSION: \
                FLIS_BLEND_LOOP(TR,TG,TB, \
                    sr+dr-2.f*sr*dr, \
                    sg+dg-2.f*sg*dg, \
                    sb+db-2.f*sb*db); break; \
            default: \
                FLIS_BLEND_LOOP(TR,TG,TB, sr,sg,sb); break; \
        } \
    } \
} while (0)

/* =========================================================================
 * HSL helper functions
 * ========================================================================= */

static FLIS_INLINE void flis_rgb_to_hsl(float r, float g, float b,
                                    float *h, float *s, float *l) {
    const float maxc = flis_max(r, flis_max(g, b));
    const float minc = flis_min(r, flis_min(g, b));
    const float delta = maxc - minc;
    const float lum = (maxc + minc) * 0.5f;
    const float range = 1.f - fabsf(2.f * lum - 1.f);
    const float sat = delta / range;
    const float hr = (g - b) / delta / 6.f;
    const float hg = ((b - r) / delta + 2.f) / 6.f;
    const float hb = ((r - g) / delta + 4.f) / 6.f;
    float hue = flis_pick(maxc == r, hr, flis_pick(maxc == g, hg, hb));
    hue = flis_pick(hue < 0.f, hue + 1.f, hue);
    /* The second only happens to values outside of [0,1], which have no HSL */
    const gboolean grey = (delta < 1e-6f) | (range < 1e-6f);
    *h = flis_pick(grey, 0.f, hue);
    *s = flis_pick(grey, 0.f, sat);
    *l = lum;
}

/* @h is in [0,1] */
static FLIS_INLINE void flis_hsl_to_rgb(float h, float s, float l,
                                    float *r, float *g, float *b) {
    const float h6 = h * 6.f;
    const float mod2 = h6 - 2.f * (float)(int)(h6 * 0.5f);
    const float c = (1.f - fabsf(2.f * l - 1.f)) * s;
    const float x = c * (1.f - fabsf(mod2 - 1.f));
    const float m = l - c * 0.5f;
    const int   sextant = (int)h6;
    const int   seg = sextant == 6 ? 0 : sextant;
    /* seg      0  1  2  3  4  5
     * red      c  x  0  0  x  c
     * green    x  c  c  x  0  0
     * blue     0  0  x  c  c  x */
    const float r1 = flis_pick((seg == 0) | (seg == 5), c, flis_pick((seg == 1) | (seg == 4), x, 0.f));
    const float g1 = flis_pick((seg == 1) | (seg == 2), c, flis_pick((seg == 0) | (seg == 3), x, 0.f));
    const float b1 = flis_pick((seg == 3) | (seg == 4), c, flis_pick((seg == 2) | (seg == 5), x, 0.f));
    *r = r1 + m; *g = g1 + m; *b = b1 + m;
}

static inline float flis_lum(float r, float g, float b) {
    return 0.2126f * r + 0.7152f * g + 0.0722f * b;
}

/* Pull @v towards the luminance @l so that the channel which is @d away from
 * it ends up @room away.  @d can reach 0 when the out-of-range channel equals
 * the luminance (e.g. r=g=b < 0 after a saturation transfer); dividing would
 * put NaNs in the composite, so collapse to the luminance grey instead -- the
 * limit of the scaling as d -> 0. */
static inline float flis_clip_channel(gboolean out_of_range, float v, float l,
                                      float room, float d) {
    const float scaled = l + (v - l) * room / d;
    return flis_pick(out_of_range, flis_pick(d > 1e-6f, scaled, l), v);
}

static FLIS_INLINE void flis_clip_color(float *r, float *g, float *b) {
    const float l = flis_lum(*r, *g, *b);
    const float n = flis_min(*r, flis_min(*g, *b));
    const float x = flis_max(*r, flis_max(*g, *b));
    const gboolean low = n < 0.f, high = x > 1.f;
    const float r1 = flis_clip_channel(low, *r, l, l, l - n);
    const float g1 = flis_clip_channel(low, *g, l, l, l - n);
    const float b1 = flis_clip_channel(low, *b, l, l, l - n);
    *r = flis_clip_channel(high, r1, l, 1.f - l, x - l);
    *g = flis_clip_channel(high, g1, l, 1.f - l, x - l);
    *b = flis_clip_channel(high, b1, l, 1.f - l, x - l);
}

/* Shortest-path hue interpolation on the colour circle [0, 1). */
static inline float flis_lerp_hue(float h0, float h1, float t) {
    float d = h1 - h0;
    d = flis_pick(d > 0.5f, d - 1.f, d);
    d = flis_pick(d < -0.5f, d + 1.f, d);
    float h = h0 + d * t;
    h = flis_pick(h < 0.f, h + 1.f, h);
    return flis_pick(h >= 1.f, h - 1.f, h);
}

/* HSL blend modes — opacity is interpolated in HSL component space so that
 * partial opacity gives a genuine mix of the HSL component rather than an
 * RGB-space blend of the fully-replaced result.  At opacity == 1.0 the
 * output is identical to the classical "replace one component" definition.
 *
 * The function writes the final composited pixel directly; the caller must
 * NOT apply a further FLIS_OVER afterwards. */
static FLIS_INLINE void flis_blend_hsl_pixel(flis_blend_mode_t mode, float opacity,
                                         float sr, float sg, float sb,
                                         float dr, float dg, float db,
                                         float *or, float *og, float *ob) {
    float sh, ss, sl, dh, ds, dl;
    flis_rgb_to_hsl(sr, sg, sb, &sh, &ss, &sl);
    flis_rgb_to_hsl(dr, dg, db, &dh, &ds, &dl);
    const gboolean hue = mode == FLIS_BLEND_HUE || mode == FLIS_BLEND_COLOR;
    const gboolean sat = mode == FLIS_BLEND_SATURATION || mode == FLIS_BLEND_COLOR;
    const float rh = hue ? flis_lerp_hue(dh, sh, opacity) : dh;
    const float rs = sat ? ds + (ss - ds) * opacity : ds;
    const float rl = mode == FLIS_BLEND_LUMINOSITY ? dl + (sl - dl) * opacity : dl;
    float r, g, b;
    flis_hsl_to_rgb(rh, rs, rl, &r, &g, &b);
    flis_clip_color(&r, &g, &b);
    /* Only for the sake of a NaN in the source or the destination */
    *or = FLIS_C01(r); *og = FLIS_C01(g); *ob = FLIS_C01(b);
}

/* LRGB chroma-transfer blend mode (FLIS_BLEND_CHROMA).
 *
 * Takes the colour direction from the source (top) layer and scales it to
 * match the luminance of the destination canvas.  This is the classical
 * luma/chroma ratio method for LRGB composition in astrophotography:
 *   result = source_rgb × (dest_luma / source_luma)
 *
 * BT.709 luma coefficients are used on the perceptually-stretched data
 * as-is; formal linearisation is inappropriate here because the ICC profile
 * on stretched astrophotography data is a consistency marker only.
 *
 * Opacity is applied via FLIS_OVER in RGB space after the transfer. */
static FLIS_INLINE void flis_blend_chroma_pixel(float opacity,
                                            float sr, float sg, float sb,
                                            float dr, float dg, float db,
                                            float *or, float *og, float *ob) {
    const float src_lum = flis_lum(sr, sg, sb);
    const float scale = flis_lum(dr, dg, db) / src_lum;
    const float cr = FLIS_C01(sr * scale);
    const float cg = FLIS_C01(sg * scale);
    const float cb = FLIS_C01(sb * scale);
    const gboolean no_colour = src_lum < 1e-6f;   /* pass the destination through */
    const float br = flis_pick(no_colour, dr, cr);
    const float bg = flis_pick(no_colour, dg, cg);
    const float bb = flis_pick(no_colour, db, cb);
    *or = FLIS_OVER(br, dr, opacity);
    *og = FLIS_OVER(bg, dg, opacity);
    *ob = FLIS_OVER(bb, db, opacity);
}

/* -------------------------------------------------------------------------
 * The renderer
 *
 * flis_render_layers composites a list of FLIS layers into a newly allocated
 * float-RGB fits*.  It is the shared rendering kernel used by the display
 * pipeline, merge-down, flatten, and the flat-FITS save path.  The caller owns
 * the returned fits and must clearfits()+free() it.
 *
 * Output: float RGB [0,1] at the canvas dimensions.  Layer data may be float
 * or USHORT, mono or RGB; layer masks 8-, 16- or 32-bit.
 *
 * The canvas is rendered in bands of a few rows, and every layer is applied
 * to a band before moving to the next one.  Compositing is limited by memory
 * bandwidth, not arithmetic: going over the whole canvas once per layer
 * fetches the composite from RAM every time, while a band stays in cache.  It
 * also means conversions (USHORT to float, masks to float) and group
 * composites need a band of scratch space rather than whole planes.
 *
 * Groups.  A non-PASS_THROUGH group is composited on its own and then blended
 * as if it were one layer.  Its buffer starts out transparent, so it needs an
 * alpha plane (out_a): without one, transparency can only be expressed as
 * "mixed with black", and a semi-transparent or masked bottom member darkens
 * whatever is under the group.  Inside a group the colour planes are NOT
 * premultiplied.  This is the W3C compositing model, which is also what the
 * GPU display path (GSK) implements.
 * ------------------------------------------------------------------------- */

/* Per-thread working memory, each buffer one band in size. */
typedef struct {
    float *src;          /* 3 planes: USHORT source converted to float */
    float *mask;         /* layer mask converted to [0,1] float */
    float *group;        /* 4 planes: group composite, colour + alpha */
} band_scratch;

/* Everything that stays the same from one band to the next. */
typedef struct {
    const flis_render_ctx *ctx;
    guint W, H;
    size_t band_px;      /* plane size of the scratch buffers */
} render_job;

/* One thing to blend: a layer or a finished group composite, clipped to the
 * band.  The names are the ones the loop macros expect. */
typedef struct {
    gint x0, x1, y0, y1;
    const float *pre_r, *pre_g, *pre_b;
    size_t src_stride;
    const float *mask_data;
    size_t mask_stride;
    float tr, tg, tb;
    float global_opacity;
    float valid_min;
    flis_blend_mode_t mode;
} blend_src;

/* Blend @src onto the band.  @out_a is the band's alpha plane, or NULL when
 * the band is opaque (the main composite, merge-down). */
static void blend_source(const blend_src *src, guint W, gint b0,
                         float * restrict out_r, float * restrict out_g,
                         float * restrict out_b, float * restrict out_a) {
    const gint x0 = src->x0, x1 = src->x1, y0 = src->y0, y1 = src->y1;
    const float *pre_r = src->pre_r, *pre_g = src->pre_g, *pre_b = src->pre_b;
    const size_t src_stride = src->src_stride, mask_stride = src->mask_stride;
    const float *mask_data = src->mask_data;
    const float tr = src->tr, tg = src->tg, tb = src->tb;
    const float global_opacity = src->global_opacity;
    const float valid_min = src->valid_min;
    const flis_blend_mode_t mode = src->mode;

    switch (mode) {
        case FLIS_BLEND_HUE:
            if (mask_data)
                FLIS_HSL_LOOP_MASKED(FLIS_BLEND_HUE, tr, tg, tb);
            else
                FLIS_HSL_LOOP(FLIS_BLEND_HUE, tr, tg, tb);
            break;
        case FLIS_BLEND_SATURATION:
            if (mask_data)
                FLIS_HSL_LOOP_MASKED(FLIS_BLEND_SATURATION, tr, tg, tb);
            else
                FLIS_HSL_LOOP(FLIS_BLEND_SATURATION, tr, tg, tb);
            break;
        case FLIS_BLEND_COLOR:
            if (mask_data)
                FLIS_HSL_LOOP_MASKED(FLIS_BLEND_COLOR, tr, tg, tb);
            else
                FLIS_HSL_LOOP(FLIS_BLEND_COLOR, tr, tg, tb);
            break;
        case FLIS_BLEND_LUMINOSITY:
            if (mask_data)
                FLIS_HSL_LOOP_MASKED(FLIS_BLEND_LUMINOSITY, tr, tg, tb);
            else
                FLIS_HSL_LOOP(FLIS_BLEND_LUMINOSITY, tr, tg, tb);
            break;
        case FLIS_BLEND_CHROMA:
            if (mask_data)
                FLIS_CHROMA_LOOP_MASKED(tr, tg, tb);
            else
                FLIS_CHROMA_LOOP(tr, tg, tb);
            break;
        default:
            FLIS_DISPATCH(tr, tg, tb);
            break;
    }

    if (!out_a)
        return;

    /* The loops above treat what they draw on as opaque.  Correct for the
     * backdrop's alpha ab: with F the opaque result, Cs the source colour and
     * as its alpha,
     *     ao = as + ab·(1 − as)
     *     Co = (ab·F + as·(1 − ab)·Cs) / ao
     * so an opaque backdrop gives F and an empty one gives Cs, whatever the
     * blend mode. */
    for (gint y = y0; y < y1; y++) {
        const size_t srow = (size_t)(y - y0) * src_stride;
        const size_t mrow = (size_t)(y - y0) * mask_stride;
        const size_t drow = (size_t)(y - b0) * W + (size_t)x0;
        FLIS_OMP_SIMD
        for (gint dx = 0; dx < x1 - x0; dx++) {
            const size_t i = drow + (size_t)dx;
            const size_t li = srow + (size_t)dx;
            const float ab = out_a[i];
            const float sr = pre_r[li] * tr, sg = pre_g[li] * tg, sb = pre_b[li] * tb;
            const float cover = mask_data ? global_opacity * mask_data[mrow + (size_t)dx]
                                          : global_opacity;
            const float as = flis_pick(FLIS_HAS_DATA(sr, sg, sb), cover, 0.f);
            const float ao = as + ab * (1.f - as);
            const float kf = ab / ao, ks = as * (1.f - ab) / ao;
            const float r = FLIS_C01(kf * out_r[i] + ks * sr);
            const float g = FLIS_C01(kf * out_g[i] + ks * sg);
            const float b = FLIS_C01(kf * out_b[i] + ks * sb);
            /* an opaque backdrop is right already, an empty result has no colour */
            const gboolean keep = (ab >= 1.f) | !(ao > 0.f);
            out_r[i] = flis_pick(keep, out_r[i], r);
            out_g[i] = flis_pick(keep, out_g[i], g);
            out_b[i] = flis_pick(keep, out_b[i], b);
            out_a[i] = flis_pick(ab >= 1.f, ab, ao);
        }
    }
}

/* The mask @lay is to be composited with, or NULL.  The loops index the mask
 * with the layer's own geometry, so one of any other size must never reach
 * them: it would be read out of bounds or come out skewed.  A layer never
 * keeps such a mask (flis_layer_drop_unfitting_lmask); it is only met while a
 * history step is being previewed, when the layer holds earlier pixels. */
static const layermask_t *usable_lmask(const flis_layer_t *lay) {
    const layermask_t *lm = lay->lmask;
    if (!lm || !lay->lmask_active || !lm->data)
        return NULL;
    if (lm->w != (size_t)lay->fit->rx || lm->h != (size_t)lay->fit->ry)
        return NULL;
    return lm;
}

/* Clip @lay to canvas rows [b0, b1) and fill in @src, converting to float
 * into @scratch where needed.  FALSE when nothing of it is in the band. */
static gboolean layer_source(const render_job *job, const flis_layer_t *lay,
                             gint b0, gint b1, band_scratch *scratch,
                             blend_src *src) {
    const fits *lfit = lay->fit;
    const gboolean mono = (lfit->naxes[2] == 1);

    /* Intersection of the layer rectangle with the canvas and the band.
     * position_y is in DISPLAY convention (0 = top of canvas, like
     * position_x's 0 = left); the composite buffer is FITS bottom-up,
     * so convert to the buffer's row origin: oy = H - position_y - lH. */
    const gint  ox = lay->position_x;
    const guint lW = (guint)lfit->rx;
    const guint lH = (guint)lfit->ry;
    const gint  oy = (gint)job->H - lay->position_y - (gint)lH;
    const gint  x0 = MAX(0, ox);
    const gint  x1 = MIN((gint)job->W, ox + (gint)lW);
    const gint  y0 = MAX(b0, oy);
    const gint  y1 = MIN(b1, oy + (gint)lH);
    if (x0 >= x1 || y0 >= y1)
        return FALSE;

    const size_t w = (size_t)(x1 - x0), h = (size_t)(y1 - y0);
    const size_t first = (size_t)(y0 - oy) * lW + (size_t)(x0 - ox);

    src->x0 = x0; src->x1 = x1; src->y0 = y0; src->y1 = y1;
    if (lfit->type == DATA_FLOAT) {
        src->pre_r = lfit->fpdata[RLAYER] + first;
        src->pre_g = mono ? src->pre_r : lfit->fpdata[GLAYER] + first;
        src->pre_b = mono ? src->pre_r : lfit->fpdata[BLAYER] + first;
        src->src_stride = lW;
    } else {
        const int n_planes = mono ? 1 : 3;
        for (int c = 0; c < n_planes; c++) {
            for (size_t y = 0; y < h; y++) {
                const WORD *from = lfit->pdata[c] + first + y * lW;
                float *to = scratch->src + (size_t)c * job->band_px + y * w;
                FLIS_OMP_SIMD
                for (size_t x = 0; x < w; x++)
                    to[x] = from[x] * INV_USHRT_MAX_SINGLE;
            }
        }
        src->pre_r = scratch->src;
        src->pre_g = mono ? src->pre_r : scratch->src + job->band_px;
        src->pre_b = mono ? src->pre_r : scratch->src + 2 * job->band_px;
        src->src_stride = w;
    }

    src->mask_data = NULL;
    src->mask_stride = w;
    const layermask_t *lm = usable_lmask(lay);
    if (lm) {
        for (size_t y = 0; y < h; y++) {
            const size_t from = first + y * lW;
            float *to = scratch->mask + y * w;
            if (lm->bitpix == 32) {
                const float *m = (const float *)lm->data + from;
                FLIS_OMP_SIMD
                for (size_t x = 0; x < w; x++)
                    to[x] = FLIS_C01(m[x]);
            } else if (lm->bitpix == 16) {
                const uint16_t *m = (const uint16_t *)lm->data + from;
                FLIS_OMP_SIMD
                for (size_t x = 0; x < w; x++)
                    to[x] = m[x] * INV_USHRT_MAX_SINGLE;
            } else {
                const uint8_t *m = (const uint8_t *)lm->data + from;
                FLIS_OMP_SIMD
                for (size_t x = 0; x < w; x++)
                    to[x] = m[x] * INV_UCHAR_MAX_SINGLE;
            }
        }
        src->mask_data = scratch->mask;
    }

    const gboolean tinted = mono && lay->has_tint;
    src->tr = tinted ? (float)lay->layer_tint.r : 1.f;
    src->tg = tinted ? (float)lay->layer_tint.g : 1.f;
    src->tb = tinted ? (float)lay->layer_tint.b : 1.f;
    src->global_opacity = lay->opacity;
    src->valid_min = 0.f;
    src->mode = lay->blend_mode;
    return TRUE;
}

/* Composite the members of @group_id in @layers (every layer when @group_id
 * is 0) onto a cleared band with an alpha plane. */
static void render_group_band(const render_job *job, GSList *layers,
                              gint group_id, gint b0, gint b1,
                              band_scratch *scratch, float *out_r, float *out_g,
                              float *out_b, float *out_a) {
    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!lay || !lay->fit || !lay->visible) continue;
        if (group_id && lay->group_id != group_id) continue;
        blend_src src;
        if (layer_source(job, lay, b0, b1, scratch, &src))
            blend_source(&src, job->W, b0, out_r, out_g, out_b, out_a);
    }
}

/* TRUE when a visible layer before @node belongs to @group_id, i.e. the group
 * has been drawn already: it goes where its first VISIBLE member is, so hiding
 * the bottom member cannot take the rest of the group with it. */
static gboolean group_already_drawn(GSList *layers, const GSList *node, gint group_id) {
    for (const GSList *l = layers; l != node; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (lay && lay->fit && lay->visible && lay->group_id == group_id)
            return TRUE;
    }
    return FALSE;
}

/* The main composite: §7, every layer (including the bottom one) blends with
 * its own mode onto the canvas background already in the band. */
static void render_main_band(const render_job *job, GSList *layers,
                             gint b0, gint b1, band_scratch *scratch,
                             float *out_r, float *out_g, float *out_b) {
    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!lay || !lay->fit || !lay->visible) continue;

        const flis_group_t *grp = lay->group_id ?
                ctx_group_by_id(job->ctx, lay->group_id) : NULL;
        if (grp && !grp->visible) continue;

        blend_src src;
        if (grp && grp->blend_mode != FLIS_BLEND_PASS_THROUGH) {
            if (group_already_drawn(layers, l, lay->group_id)) continue;
            float *g = scratch->group;
            const size_t px = job->band_px;
            memset(g, 0, 4 * px * sizeof(float));
            render_group_band(job, layers, lay->group_id, b0, b1, scratch,
                              g, g + px, g + 2 * px, g + 3 * px);
            src = (blend_src) {
                .x0 = 0, .x1 = (gint)job->W, .y0 = b0, .y1 = b1,
                .pre_r = g, .pre_g = g + px, .pre_b = g + 2 * px,
                .src_stride = job->W,
                .mask_data = g + 3 * px, .mask_stride = job->W,
                .tr = 1.f, .tg = 1.f, .tb = 1.f,
                .global_opacity = grp->opacity,
                .valid_min = -1.f,
                .mode = grp->blend_mode,
            };
        } else {
            if (!layer_source(job, lay, b0, b1, scratch, &src)) continue;
            /* PASS_THROUGH: the members blend straight onto the document,
             * each scaled by the group's opacity. */
            if (grp)
                src.global_opacity *= grp->opacity;
        }
        blend_source(&src, job->W, b0, out_r, out_g, out_b, NULL);
    }
}

/* Merge-down: the bottom layer painted raw (its layer mask apart, which does
 * not survive the merge), the others over it. */
static void render_merge_band(const render_job *job, GSList *layers,
                              gint b0, gint b1, band_scratch *scratch,
                              float *out_r, float *out_g, float *out_b) {
    const guint W = job->W;
    gboolean first = TRUE;
    gint first_group = 0;
    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!lay || !lay->fit || !lay->visible) continue;
        blend_src src;
        const gboolean inside = layer_source(job, lay, b0, b1, scratch, &src);
        if (inside && first) {
            const gint x0 = src.x0, x1 = src.x1, y0 = src.y0, y1 = src.y1;
            const float *pre_r = src.pre_r, *pre_g = src.pre_g, *pre_b = src.pre_b;
            const size_t src_stride = src.src_stride;
            FLIS_BASE_LOOP(src.tr, src.tg, src.tb);
            if (src.mask_data) {
                for (gint y = y0; y < y1; y++) {
                    const float *m = src.mask_data + (size_t)(y - y0) * src.mask_stride;
                    const size_t row = (size_t)(y - b0) * W + (size_t)x0;
                    FLIS_OMP_SIMD
                    for (gint x = 0; x < x1 - x0; x++) {
                        out_r[row + x] *= m[x];
                        out_g[row + x] *= m[x];
                        out_b[row + x] *= m[x];
                    }
                }
            }
        } else if (inside) {
            /* it leaves its group, unless the first one is in there too */
            const flis_group_t *grp = lay->group_id && lay->group_id != first_group ?
                    ctx_group_by_id(job->ctx, lay->group_id) : NULL;
            if (grp)
                src.global_opacity *= grp->opacity;
            blend_source(&src, W, b0, out_r, out_g, out_b, NULL);
        }
        if (first)
            first_group = lay->group_id;
        first = FALSE;
    }
}

static fits *flis_render_layers_internal(GSList *layers,
                                         const flis_render_ctx *ctx,
                                         gboolean sub_composite,
                                         gboolean first_raw) {
    if (!layers) return NULL;

    /* §7: canvas dimensions are a document property, separate from any single
     * layer.  Both main and sub-composites use the canvas dimensions so that
     * group members' position_x/y resolve in the same coordinate frame as the
     * rest of the composite.  Defensive fallback to the first layer's dims for
     * hand-built layer lists with no canvas (used by some unit tests). */
    render_job job = { .ctx = ctx };
    if (ctx->canvas_w && ctx->canvas_h) {
        job.W = ctx->canvas_w;
        job.H = ctx->canvas_h;
    } else {
        flis_layer_t *first = (flis_layer_t *)layers->data;
        if (!first || !first->fit) return NULL;
        job.W = first->fit->rx;
        job.H = first->fit->ry;
    }
    const guint W = job.W, H = job.H;
    if (!W || !H) return NULL;
    const size_t N = (size_t)W * H;

    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (lay && lay->fit && lay->visible && lay->lmask && lay->lmask_active
            && lay->lmask->data && !usable_lmask(lay))
            siril_log_debug("FLIS: the mask of layer '%s' does not match the layer's size and is ignored\n",
                            lay->layer_name ? lay->layer_name : "?");
    }

    fits *out = calloc(1, sizeof(fits));
    if (!out) { PRINT_ALLOC_ERR; return NULL; }
    out->fdata = malloc(N * 3 * sizeof(float));
    if (!out->fdata) { PRINT_ALLOC_ERR; free(out); return NULL; }

    out->fpdata[RLAYER] = out->fdata;
    out->fpdata[GLAYER] = out->fdata + N;
    out->fpdata[BLAYER] = out->fdata + N * 2;
    out->type        = DATA_FLOAT;
    out->bitpix      = FLOAT_IMG;
    out->orig_bitpix = FLOAT_IMG;
    out->naxis       = 3;
    out->naxes[0]    = W;
    out->naxes[1]    = H;
    out->naxes[2]    = 3;
    out->rx          = W;
    out->ry          = H;
    /* Composite carries no per-fits ICC state — the display path sources
     * the profile directly from com.uniq.  The composite is a transient
     * buffer used during remap. */

    /* §7: the main composite starts from canvas_bg.  Sub-composites have no
     * background. */
    const float bg[3] = {
        sub_composite ? 0.f : (float)ctx->bg_r,
        sub_composite ? 0.f : (float)ctx->bg_g,
        sub_composite ? 0.f : (float)ctx->bg_b
    };

    /* About 8k pixels: the band's three planes, the eight of scratch space and
     * the rows of the layer being blended (all float) then fit in the 512 kB or
     * so of L2 cache that a core has.  With bands of 32k pixels, groups and
     * layers that need converting take two to three times as long. */
    const gint band_rows = CLAMP(8192 / (gint)MIN(W, 8192), 1, 64);
    const gint n_bands = (gint)((H + band_rows - 1) / band_rows);
    job.band_px = (size_t)W * band_rows;
    const gboolean isolated = sub_composite && !first_raw;
    gboolean failed = FALSE;

#ifdef _OPENMP
#pragma omp parallel num_threads(com.max_thread)
#endif
    {
        band_scratch scratch;
        float *mem = malloc(8 * job.band_px * sizeof(float));
        scratch.src   = mem;
        scratch.mask  = mem ? mem + 3 * job.band_px : NULL;
        scratch.group = mem ? mem + 4 * job.band_px : NULL;
        if (!mem) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            failed = TRUE;
        }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (gint b = 0; b < n_bands; b++) {
            if (!mem) continue;
            const gint b0 = b * band_rows;
            const gint b1 = MIN((gint)H, b0 + band_rows);
            const size_t n = (size_t)(b1 - b0) * W;
            float *plane[3];
            for (int c = 0; c < 3; c++) {
                plane[c] = out->fpdata[c] + (size_t)b0 * W;
                FLIS_OMP_SIMD
                for (size_t i = 0; i < n; i++)
                    plane[c][i] = bg[c];
            }
            if (isolated) {
                /* A group on its own.  The caller gets a plain image, so
                 * flatten the transparency onto black. */
                float *alpha = scratch.group;
                memset(alpha, 0, n * sizeof(float));
                render_group_band(&job, layers, 0, b0, b1, &scratch,
                                  plane[0], plane[1], plane[2], alpha);
                for (int c = 0; c < 3; c++) {
                    FLIS_OMP_SIMD
                    for (size_t i = 0; i < n; i++)
                        plane[c][i] *= alpha[i];
                }
            } else if (sub_composite) {
                render_merge_band(&job, layers, b0, b1, &scratch,
                                  plane[0], plane[1], plane[2]);
            } else {
                render_main_band(&job, layers, b0, b1, &scratch,
                                 plane[0], plane[1], plane[2]);
            }
        }
        free(mem);
    }

    /* Never return a composite with bands missing: this is what flatten and
     * save write out. */
    if (failed) {
        PRINT_ALLOC_ERR;
        free(out->fdata);
        free(out);
        return NULL;
    }
    return out;
}

/* The fits must stay the first member: callers only see a fits pointer. */
typedef struct {
    fits image;
    gint refs;
} shared_composite;

fits *flis_composite_share(fits *fresh) {
    if (!fresh) return NULL;
    shared_composite *sc = calloc(1, sizeof(*sc));
    if (!sc) {
        PRINT_ALLOC_ERR;
        clearfits(fresh);
        free(fresh);
        return NULL;
    }
    sc->image = *fresh;
    sc->refs = 1;
    free(fresh);
    return &sc->image;
}

fits *flis_composite_ref(fits *composite) {
    g_atomic_int_inc(&((shared_composite *)composite)->refs);
    return composite;
}

void flis_composite_unref(fits *composite) {
    if (!composite || !g_atomic_int_dec_and_test(&((shared_composite *)composite)->refs))
        return;
    clearfits(composite);
    free(composite);
}
