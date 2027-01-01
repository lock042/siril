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
 * FLIS (FITS Layered Image Specification) I/O
 *
 * Loads and saves FLIS files to/from com.uniq.  The FLIS format extends
 * standard FITS with a binary metadata table (FLIS_META) and per-layer
 * image HDUs, allowing multi-layer astrophotography editing state to be
 * round-tripped through a single FITS-compatible file.
 *
 * Functions from image_format_fits.c are reused wherever possible to
 * avoid duplication:
 *   read_fits_with_convert()   — layer pixel data reading
 *   save_opened_fits()         — layer pixel data writing
 *   write_icc_profile_to_fptr()— ICC profile HDU writing
 *   read_icc_profile_from_fptr()— ICC profile HDU reading
 *   siril_fits_compress()      — tile compression setup
 *   siril_fits_create_diskfile()— file creation
 *   manage_bitpix()            — BZERO/BSCALE handling
 *   report_fits_error()        — CFITSIO error reporting
 */

#include "config.h"  /* VERSION */

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <glib.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>

#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"

/* siril_debug_print no longer exists in mainline master; the FLIS
 * code from the flis branch relied on it for diagnostic output.
 * Provide a local no-op shim so the call sites remain syntactically
 * intact and can be promoted to a real logger later. */
#define siril_debug_print(...) ((void)0)

#include "algos/astrometry_solver.h"
#include "algos/colors.h"
#include "algos/demosaicing.h"
#include "algos/geometry.h"
#include "algos/photometric_cc.h"
#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/masks.h"
#include "core/nde/nde_cat.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_trial.h"
#include "core/nde/nde_snapstore.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/pixel_hash.h"
#include "core/processing_thread.h"
#include "core/undo.h"
#include "io/flis_compose.h"
#include "io/fits_keywords.h"
#include "io/image_format_fits.h"
#include "io/single_image.h"
#include "io/image_format_flis.h"
#include "opencv/opencv.h"

/* =====================================================================
 * FLIS stack lock.
 *
 * Protects the STRUCTURE of com.uniq->layers / com.uniq->groups and the
 * lifetime of flis_layer_t payloads (fit pixel buffers, lmask) against
 * cross-thread races between worker-thread mutations and main-thread
 * readers (GPU compose walk, CPU composite build, prefetch, layers
 * panel).
 *
 * Global lock ORDER (outermost first):
 *     fits rwlocks  →  gui.cairo_mutex  →  flis_stack_rwlock  →  g_cache_mutex
 *
 * Rules — violating any of these can deadlock:
 *   1. While holding the stack lock, never acquire a fits rwlock or
 *      gui.cairo_mutex, and never make a BLOCKING call into the main
 *      loop (execute_idle_sync).  A trylock is fine: the GPU tile bakes
 *      (flis_gpu_compose.c) take the layer's fits rwlock that way.  Async idles (gui_function,
 *      siril_add_idle, g_idle_add) are fine.
 *      gfit_reader_trylock() leaves the stack lock held while its caller
 *      takes gui.cairo_mutex.  That is safe as long as nobody waits for the
 *      stack lock with gui.cairo_mutex held: use the trylock there.
 *   2. Acquiring the stack lock while holding gui.cairo_mutex
 *      (composite build) or a fits rwlock (mask worker) is allowed —
 *      safe because of rule 1: stack holders never wait on those.
 *   3. The lock is taken ONLY at dispatch level (generic_layer_worker
 *      around hooks, generic_mask_worker around lmask routing, the
 *      direct-mutating command functions, and the main-thread reader
 *      sites).  FLIS primitives in this file stay lock-free, so hooks
 *      and commands can never re-enter the lock.
 *   4. GRWLock is not recursive — do not nest reader sections either
 *      (a queued writer between two reader acquisitions deadlocks).
 *   5. MAIN-THREAD RENDER/PANEL readers use flis_stack_reader_trylock(),
 *      never the blocking acquire.  A long layer operation (registration,
 *      group calibration, ICC convert) holds the WRITER lock for its whole
 *      duration; a blocking reader on the main loop would freeze every
 *      redraw and panel refresh until it finished — indistinguishable from
 *      a hang, and the shape of the registration deadlock report.  On
 *      contention these sites show the last composite / reschedule; the
 *      operation ends by invalidating and redrawing, which acquires cleanly
 *      once the writer has released.  Worker-thread and save-path readers
 *      may still block (they are not the main loop).
 *   6. The stack lock does not protect the PIXELS of a layer: everything but
 *      the layer operations replaces them under the lock of the fits alone.
 *      A reader needs both (gfit_reader_trylock(), flis_layers_reader_trylock()),
 *      and whoever skips a drawing for want of one has to draw again later.
 *
 * Documented-benign UNLOCKED accesses (everything else must lock):
 *   a. Interactive-drag scalar writes from the main thread: a layer's
 *      position_x/position_y during a canvas drag
 *      (image_interactions.c) and opacity during a slider drag
 *      (flis_gui.c).  Scalar stores racing a reader cost at most one
 *      stale frame; the single processing slot serialises them against
 *      structural mutation, and the drag-release commits through the
 *      layer worker.
 *   b. flis_group_t.collapsed (flis_gui.c): panel-only state, written
 *      and read exclusively on the main thread.
 *   c. gfit repointing by uniq_set_active_layer: a single atomic pointer
 *      store.  Not benign because of where it is called from — the
 *      display's tile pool reads gfit from its own threads, which that
 *      reasoning never covered — but because of what the readers do with
 *      it: materialise_worker latches the pointer once per job and then
 *      locks and fills THAT fits, so a retarget under it costs at most one
 *      tile rendered from the outgoing layer, and the rwlock it releases is
 *      the one it took.  Any reader added later must latch once for the
 *      same reason; re-reading gfit per dereference would straddle the
 *      store and unlock a different lock than it acquired.
 *
 *      The retarget is therefore safe on its own.  FREEING the outgoing
 *      layer's fits is not — see flis_layer_remove / flis_merge_down_layer
 *      / flis_flatten_all, which retarget and then free.  A worker that
 *      latched the old pointer is still reading it, and the pool cannot be
 *      drained from under the stack writer lock (rule 1 forbids taking
 *      gui.cairo_mutex there, which is what draining does).
 *   d. The undo restore path (undo.c undo_display_data): rewrites layer
 *      payloads on the MAIN thread with no stack lock.  Safe because
 *      every unlocked reader is main-thread-confined (same thread,
 *      serial), the display's threads are stopped first
 *      (drain_tile_workers), other worker-thread readers/writers only
 *      run inside processing jobs, and the GUI undo/redo entry points
 *      (siril_actions.c, undo_gui.c) refuse while
 *      processing_is_job_active().  The restore path cannot simply
 *      take the stack lock itself: it acquires gfit's rwlock
 *      internally, which would invert the fits→stack order.  If a
 *      non-main-thread reader outside the processing slot is ever
 *      added, revisit this.
 * ===================================================================== */
static GRWLock flis_stack_rwlock;

void flis_stack_reader_lock(void)   { g_rw_lock_reader_lock(&flis_stack_rwlock); }
void flis_stack_reader_unlock(void) { g_rw_lock_reader_unlock(&flis_stack_rwlock); }
void flis_stack_writer_lock(void)   { g_rw_lock_writer_lock(&flis_stack_rwlock); }
void flis_stack_writer_unlock(void) { g_rw_lock_writer_unlock(&flis_stack_rwlock); }

/* Non-blocking reader acquisition — TRUE on success (caller must unlock).
 * The MAIN-THREAD render and panel-refresh sites use this: a worker hook
 * holds the writer lock for the whole of a long layer operation (registration,
 * group calibration, ICC convert), and blocking on it there freezes the UI
 * for the entire operation — which reads as a hang.  A dropped frame or a
 * one-cycle-stale panel is the right trade: the operation ends with
 * flis_invalidate_composite() + a redraw, which acquires cleanly once the
 * writer has released, so nothing stays stale. */
gboolean flis_stack_reader_trylock(void) { return g_rw_lock_reader_trylock(&flis_stack_rwlock); }

fits *gfit_reader_trylock(void) {
    if (!flis_stack_reader_trylock())
        return NULL;
    /* gfit stays what it is and is not freed while the stack is locked */
    fits *fit = g_atomic_pointer_get(&gfit);
    if (fit && g_rw_lock_reader_trylock(&fit->rwlock))
        return fit;
    flis_stack_reader_unlock();
    return NULL;
}

void gfit_reader_unlock(fits *fit) {
    g_rw_lock_reader_unlock(&fit->rwlock);
    flis_stack_reader_unlock();
}

/* The stack lock is given back at once: a request of a script can take long, and
 * can need the stack for itself.  flis_release_retired() waits for the lock of the
 * fits, so that it stays valid even if its layer is removed. */
static fits *gfit_lock(gboolean (*trylock)(GRWLock *)) {
    for (;;) {
        flis_stack_reader_lock();
        fits *fit = g_atomic_pointer_get(&gfit);
        const gboolean locked = fit && trylock(&fit->rwlock);
        flis_stack_reader_unlock();
        if (locked)
            return fit;
        g_usleep(1000);
    }
}

fits *gfit_reader_lock(void) { return gfit_lock(g_rw_lock_reader_trylock); }
fits *gfit_writer_lock(void) { return gfit_lock(g_rw_lock_writer_trylock); }

/* Unlock the layers before @end. */
static void layers_reader_unlock_until(GSList *layers, const GSList *end) {
    for (GSList *l = layers; l != end; l = l->next) {
        flis_layer_t *layer = l->data;
        if (layer->fit)
            g_rw_lock_reader_unlock(&layer->fit->rwlock);
    }
}

gboolean flis_layers_reader_trylock(GSList *layers) {
    for (GSList *l = layers; l; l = l->next) {
        flis_layer_t *layer = l->data;
        if (layer->fit && !g_rw_lock_reader_trylock(&layer->fit->rwlock)) {
            layers_reader_unlock_until(layers, l);
            return FALSE;
        }
    }
    return TRUE;
}

void flis_layers_reader_unlock(GSList *layers) {
    layers_reader_unlock_until(layers, NULL);
}

/* Free an lmask on the GTK main thread, where many places look at the lmask of
 * the active layer without the stack lock.  Deferring the free to the main thread
 * closes the use-after-free window instead: the reader IS the main
 * thread, so the free can only run after it finishes. */
static gboolean layermask_free_idle(gpointer p) {
    layermask_free((layermask_t *)p);
    return G_SOURCE_REMOVE;
}
void layermask_free_deferred(layermask_t *lm) {
    if (!lm) return;
    if (com.headless || g_main_context_is_owner(g_main_context_default()))
        layermask_free(lm);
    else
        g_idle_add(layermask_free_idle, lm);
}

/* -----------------------------------------------------------------------
 * FLIS_META binary table column definitions.
 *
 * The METADATA column is declared 1PA, a variable-length array of characters,
 * but written and read as bytes: cfitsio cuts long strings.  Each row stores a semicolon-delimited
 * key=value string of arbitrary length in the FITS heap.  On read the
 * actual byte count is queried with fits_read_descript and a correctly
 * sized buffer is g_malloc'd per row; callers must free each
 * row->metadata before freeing the rows array.
 * ----------------------------------------------------------------------- */
#define FLIS_META_NCOLS      14

static const char *FLIS_COL_NAMES[FLIS_META_NCOLS] = {
    "ITEM_ID", "ITEM_TYPE", "HDU_INDEX", "PARENT_ID", "LAYER_ORDER",
    "LAYER_NAME", "COLOR_MDL", "BLEND_MODE", "OPACITY", "VISIBLE",
    "POSITION_X", "POSITION_Y", "METADATA", "GROUP_ID"
};
static const char *FLIS_COL_FMTS[FLIS_META_NCOLS] = {
    "1J", "8A", "1J", "1J", "1J",
    "32A" /* FLIS_NAME_MAX */, "4A", "16A", "1E", "1L",
    "1J", "1J", "1PA", "1J"
};
static const char *FLIS_COL_UNITS[FLIS_META_NCOLS] = {
    "", "", "", "", "",
    "", "", "", "", "",
    "pix", "pix", "", ""
};

/* Column index constants (1-based for CFITSIO) */
#define COL_ITEM_ID      1
#define COL_ITEM_TYPE    2
#define COL_HDU_INDEX    3
#define COL_PARENT_ID    4
#define COL_LAYER_ORDER  5
#define COL_LAYER_NAME   6
#define COL_COLOR_MDL    7
#define COL_BLEND_MODE   8
#define COL_OPACITY      9
#define COL_VISIBLE     10
#define COL_POSITION_X  11
#define COL_POSITION_Y  12
#define COL_METADATA    13
#define COL_GROUP_ID    14

/* ITEM_TYPE string constants */
#define FLIS_TYPE_LAYER  "LAYER"
#define FLIS_TYPE_MASK   "MASK"
#define FLIS_TYPE_LMASK  "LMASK"
#define FLIS_TYPE_GROUP  "GROUP"

/* -----------------------------------------------------------------------
 * Scratch structure for one FLIS_META table row during load.
 * ----------------------------------------------------------------------- */
typedef struct {
    gint    item_id;
    char    item_type[9];    /* 8A + NUL */
    gint    hdu_index;       /* 1-based CFITSIO HDU number */
    gint    parent_id;
    gint    layer_order;
    char    layer_name[33];  /* 32A + NUL */
    char    color_mdl[5];    /* 4A + NUL  */
    char    blend_mode[17];  /* 16A + NUL */
    gfloat  opacity;
    gboolean visible;
    gint    position_x;
    gint    position_y;
    char   *metadata;        /* 1PA variable-length string, g_malloc'd */
    gint    group_id;
} flis_meta_row_t;

/* What the opened file has that this version does not know, to write it again
 * (specification 4.4, 8 and 12), and what could not be read from it. */
struct flis_kept {
    fitsfile   *hdus;       /* in memory: an empty primary HDU, then the HDUs in their order */
    int         nb_hdus;    /* without the primary one */
    GArray     *rows;       /* flis_meta_row_t of items of unknown type; hdu_index counts in hdus, from 1 */
    GHashTable *mask_meta;  /* METADATA of the masks, by their ITEM_ID */
    GString    *lost;       /* names of what is missing, or NULL */
    gchar      *lost_from;  /* and the file it is missing in */
    int         nb_states;  /* the number of HDUs of its history that the file should have */
    GHashTable *lossy;      /* ITEM_IDs of the layers whose pixels were compressed with loss */
};

/* Also if the layer was made from such a layer (duplicated, merged, ...).  A mask is no
 * input here: the masks of the steps are stored exactly. */
gboolean flis_layer_was_lossy(int item_id) {
    if (!com.uniq || !com.uniq->flis_kept || !g_hash_table_size(com.uniq->flis_kept->lossy))
        return FALSE;
    GHashTable *lossy = g_hash_table_new(g_direct_hash, g_direct_equal);
    GHashTableIter it;
    gpointer id;
    g_hash_table_iter_init(&it, com.uniq->flis_kept->lossy);
    while (g_hash_table_iter_next(&it, &id, NULL))
        g_hash_table_add(lossy, id);
    GPtrArray *records = nde_history_snapshot(NULL);
    for (guint i = 0; records && i < records->len; i++) {
        const nde_record *r = g_ptr_array_index(records, i);
        for (guint k = 0; r->inputs && k < r->inputs->len; k++) {
            const nde_pin *pin = g_ptr_array_index(r->inputs, k);
            if (!g_str_has_prefix(pin->role ? pin->role : "", "mask") && g_hash_table_contains(lossy, GINT_TO_POINTER(pin->item_id)))
                g_hash_table_add(lossy, GINT_TO_POINTER(r->target_item_id));
        }
        if (!nde_joint_is_op(r->op_id) || nde_joint_is_geometric_op(r->op_id))
            continue;
        /* the factor of each layer comes from the pixels of all */
        gboolean any = FALSE;
        for (guint k = 0; k < nde_record_output_count(r); k++) {
            const nde_pin *pin = nde_record_output(r, k);
            any |= pin && g_hash_table_contains(lossy, GINT_TO_POINTER(pin->item_id));
        }
        for (guint k = 0; any && k < nde_record_output_count(r); k++) {
            const nde_pin *pin = nde_record_output(r, k);
            if (pin)
                g_hash_table_add(lossy, GINT_TO_POINTER(pin->item_id));
        }
    }
    if (records)
        g_ptr_array_unref(records);
    const gboolean found = g_hash_table_contains(lossy, GINT_TO_POINTER(item_id));
    g_hash_table_destroy(lossy);
    return found;
}

static void kept_free(struct flis_kept *kept) {
    if (!kept) return;
    int status = 0;
    if (kept->hdus)
        fits_close_file(kept->hdus, &status);
    for (guint i = 0; i < kept->rows->len; i++)
        g_free(g_array_index(kept->rows, flis_meta_row_t, i).metadata);
    g_array_free(kept->rows, TRUE);
    g_hash_table_destroy(kept->mask_meta);
    g_hash_table_destroy(kept->lossy);
    if (kept->lost)
        g_string_free(kept->lost, TRUE);
    g_free(kept->lost_from);
    g_free(kept);
}

static struct flis_kept *kept_new(void) {
    struct flis_kept *kept = g_new0(struct flis_kept, 1);
    kept->rows = g_array_new(FALSE, FALSE, sizeof(flis_meta_row_t));
    kept->mask_meta = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL, g_free);
    kept->lossy = g_hash_table_new(g_direct_hash, g_direct_equal);
    return kept;
}

/* Copy @fptr's current HDU as it is.  Returns its place in kept->hdus, 0 on error. */
static int kept_add_hdu(struct flis_kept *kept, fitsfile *fptr) {
    int status = 0;
    if (!kept->hdus) {
        fits_create_file(&kept->hdus, "mem://", &status);
        fits_create_img(kept->hdus, BYTE_IMG, 0, NULL, &status);
    }
    if (!status)
        fits_copy_hdu(fptr, kept->hdus, 0, &status);
    if (status) {
        report_fits_error(status);
        return 0;
    }
    return ++kept->nb_hdus;
}

/* Remember that @what could not be read, for the user */
static void kept_note_lost(struct flis_kept *kept, const char *what) {
    if (!kept->lost)
        kept->lost = g_string_new(what);
    else
        g_string_append_printf(kept->lost, ", %s", what);
}

/* ===================================================================== */
/* Names                                                                 */
/* ===================================================================== */

gchar *flis_name_shortened(const gchar *name, const gchar *suffix) {
    size_t n = strlen(name);
    const size_t room = FLIS_NAME_MAX - strlen(suffix);
    if (n > room) {
        n = room;
        while (n > 0 && ((guchar)name[n] & 0xc0) == 0x80)   /* not inside a character */
            n--;
    }
    /* without the rest of one that an earlier version cut in the middle */
    const gchar *bad;
    if (!g_utf8_validate(name, n, &bad) && name + n - bad < 4
            && g_utf8_get_char_validated(bad, name + n - bad) == (gunichar)-2)
        n = bad - name;
    return g_strdup_printf("%.*s%s", (int)n, name, suffix);
}

/* The same for a name that is given to a layer or group: what the user sees is
 * what will be in the file */
static gchar *given_name(const gchar *name) {
    gchar *stored = flis_name_shortened(name, "");
    if (strlen(name) > FLIS_NAME_MAX)
        siril_log_warning(_("FLIS: the name '%s' is longer than the %d bytes that a file has for it, it was cut to '%s'\n"),
                          name, FLIS_NAME_MAX, stored);
    return stored;
}

/* ===================================================================== */
/* Blend mode string conversion                                          */
/* ===================================================================== */

static const struct { flis_blend_mode_t mode; const char *name; }
    BLEND_TABLE[] = {
        { FLIS_BLEND_NORMAL,      "NORMAL"      },
        { FLIS_BLEND_MULTIPLY,    "MULTIPLY"    },
        { FLIS_BLEND_SCREEN,      "SCREEN"      },
        { FLIS_BLEND_OVERLAY,     "OVERLAY"     },
        { FLIS_BLEND_SOFT_LIGHT,  "SOFT_LIGHT"  },
        { FLIS_BLEND_HARD_LIGHT,  "HARD_LIGHT"  },
        { FLIS_BLEND_COLOR_DODGE, "COLOR_DODGE" },
        { FLIS_BLEND_COLOR_BURN,  "COLOR_BURN"  },
        { FLIS_BLEND_DARKEN,      "DARKEN"      },
        { FLIS_BLEND_LIGHTEN,     "LIGHTEN"     },
        { FLIS_BLEND_DIFFERENCE,  "DIFFERENCE"  },
        { FLIS_BLEND_EXCLUSION,   "EXCLUSION"   },
        { FLIS_BLEND_HUE,         "HUE"         },
        { FLIS_BLEND_SATURATION,  "SATURATION"  },
        { FLIS_BLEND_COLOR,       "COLOR"       },
        { FLIS_BLEND_LUMINOSITY,  "LUMINOSITY"  },
        { FLIS_BLEND_CHROMA,       "LRGB_COLOR"   },
        { FLIS_BLEND_PASS_THROUGH, "PASS_THROUGH" },
        /* only read: earlier builds wrote these two instead of the names of
         * the specification.  The first name of a mode is the one written. */
        { FLIS_BLEND_CHROMA,       "CHROMA"       },
        { FLIS_BLEND_PASS_THROUGH, "PASSTHRU"     },
    };

static const char *blend_mode_to_str(flis_blend_mode_t mode) {
    for (int i = 0; i < G_N_ELEMENTS(BLEND_TABLE); i++) {
        if (BLEND_TABLE[i].mode == mode)
            return BLEND_TABLE[i].name;
    }
    return "NORMAL";
}

static flis_blend_mode_t str_to_blend_mode(const char *s) {
    for (int i = 0; i < G_N_ELEMENTS(BLEND_TABLE); i++) {
        if (!g_ascii_strcasecmp(s, BLEND_TABLE[i].name))
            return BLEND_TABLE[i].mode;
    }
    siril_log_message(_("FLIS: unknown blend mode '%s', defaulting to NORMAL\n"), s);
    return FLIS_BLEND_NORMAL;
}

/* ===================================================================== */
/* Metadata string encoding / decoding                                   */
/* ===================================================================== */

/*
 * Build the semicolon-delimited METADATA string for one layer.
 * Format:  KEY=VALUE;KEY=VALUE;...
 * Returns a g_malloc'd string that the caller must g_free().
 */
static gchar *build_metadata_string(const flis_layer_t *layer) {
    GString *s = g_string_new(NULL);

    if (layer->created)
        g_string_append_printf(s, "CREATED=%s;", layer->created);
    if (layer->modified)
        g_string_append_printf(s, "MODIFIED=%s;", layer->modified);
    if (layer->locked)
        g_string_append(s, "LOCKED=T;");
    if (layer->has_tint)
        g_string_append_printf(s, "LAYER_COLOR=%.6f,%.6f,%.6f;",
                               layer->layer_tint.r,
                               layer->layer_tint.g,
                               layer->layer_tint.b);

    /* Re-emit any keys we didn't recognise at
     * load time, so future Siril versions' fields survive a round-
     * trip through this build. */
    if (layer->unknown_metadata && layer->unknown_metadata[0])
        g_string_append_printf(s, "%s;", layer->unknown_metadata);

    /* Strip trailing semicolon */
    if (s->len > 0 && s->str[s->len - 1] == ';')
        g_string_truncate(s, s->len - 1);

    return g_string_free(s, FALSE);
}

static void add_unknown_metadata(GString **unknown, const char *key, const char *value) {
    if (!*unknown) *unknown = g_string_new(NULL);
    if ((*unknown)->len) g_string_append_c(*unknown, ';');
    g_string_append(*unknown, key);
    if (value)
        g_string_append_printf(*unknown, "=%s", value);
}

/*
 * Parse a METADATA string into the relevant fields of a flis_layer_t.
 * Unknown entries are kept.
 */
static void parse_metadata_string(const char *meta, flis_layer_t *layer) {
    if (!meta || meta[0] == '\0')
        return;

    /* Collect any pair we don't recognise into
     * layer->unknown_metadata so it survives the next save unchanged. */
    GString *unknown = NULL;

    gchar **pairs = g_strsplit(meta, ";", -1);
    for (int i = 0; pairs[i]; i++) {
        if (!pairs[i][0]) continue;  /* skip empty fragment (trailing ;) */
        gchar **kv = g_strsplit(pairs[i], "=", 2);
        if (!kv[1]) {   /* not a pair: kept as it is */
            add_unknown_metadata(&unknown, pairs[i], NULL);
            g_strfreev(kv);
            continue;
        }

        const char *k = g_strstrip(kv[0]);
        const char *v = g_strstrip(kv[1]);

        if (!g_ascii_strcasecmp(k, "CREATED")) {
            g_free(layer->created);
            layer->created = g_strdup(v);
        } else if (!g_ascii_strcasecmp(k, "MODIFIED")) {
            g_free(layer->modified);
            layer->modified = g_strdup(v);
        } else if (!g_ascii_strcasecmp(k, "LOCKED")) {
            layer->locked = (v[0] == 'T' || v[0] == 't');
        } else if (!g_ascii_strcasecmp(k, "LAYER_COLOR")) {
            double r, g, b;
            if (sscanf(v, "%lf,%lf,%lf", &r, &g, &b) == 3) {
                layer->has_tint = TRUE;
                layer->layer_tint.r = r;
                layer->layer_tint.g = g;
                layer->layer_tint.b = b;
            }
        } else {
            /* Unrecognised key — preserve verbatim for re-emit on save. */
            add_unknown_metadata(&unknown, k, v);
        }
        g_strfreev(kv);
    }
    g_strfreev(pairs);
    if (unknown) {
        g_free(layer->unknown_metadata);
        layer->unknown_metadata = g_string_free(unknown, FALSE);
    }
}

/*
 * Parse a group's METADATA string.  Recognised keys: COLLAPSED, CREATED,
 * MODIFIED.  Unknown keys are stashed in group->unknown_metadata for
 * lossless round-trip.
 */
static void parse_group_metadata_string(const char *meta, flis_group_t *group) {
    if (!meta || !meta[0]) return;
    GString *unknown = NULL;
    gchar **pairs = g_strsplit(meta, ";", -1);
    for (int i = 0; pairs[i]; i++) {
        if (!pairs[i][0]) continue;
        gchar **kv = g_strsplit(pairs[i], "=", 2);
        if (!kv[1]) {   /* not a pair: kept as it is */
            add_unknown_metadata(&unknown, pairs[i], NULL);
            g_strfreev(kv);
            continue;
        }
        const char *k = g_strstrip(kv[0]);
        const char *v = g_strstrip(kv[1]);

        if (!g_ascii_strcasecmp(k, "COLLAPSED")) {
            group->collapsed = (v[0] == '1' || v[0] == 'T' || v[0] == 't');
        } else if (!g_ascii_strcasecmp(k, "CREATED")) {
            g_free(group->created);
            group->created = g_strdup(v);
        } else if (!g_ascii_strcasecmp(k, "MODIFIED")) {
            g_free(group->modified);
            group->modified = g_strdup(v);
        } else {
            add_unknown_metadata(&unknown, k, v);
        }
        g_strfreev(kv);
    }
    g_strfreev(pairs);
    if (unknown) {
        g_free(group->unknown_metadata);
        group->unknown_metadata = g_string_free(unknown, FALSE);
    }
}

/* ===================================================================== */
/* Thumbnail generation                                                  */
/* ===================================================================== */

/* @lay as it is seen on a canvas of @cw x @ch reduced to @tw x @th: an image of
 * that size, empty where the layer is not.  Its pixels are picked, not averaged.
 * Free with preview_layer_free(). */
static flis_layer_t *preview_layer(const flis_layer_t *lay, long cw, long ch, long tw, long th) {
    const fits *f = lay->fit;
    const int planes = f->naxes[2] >= 3 ? 3 : 1;
    const size_t npix = (size_t)f->rx * f->ry, n = (size_t)tw * th;
    const layermask_t *lm = lay->lmask_active ? lay->lmask : NULL;
    if (lm && (!lm->data || lm->w != f->rx || lm->h != f->ry))
        lm = NULL;

    flis_layer_t *out = g_new0(flis_layer_t, 1);
    out->fit = calloc(1, sizeof(fits));
    out->fit->fdata = calloc(n * planes, sizeof(float));
    if (lm) {
        out->lmask = calloc(1, sizeof(layermask_t));
        *out->lmask = (layermask_t){ .w = tw, .h = th, .bitpix = 32, .data = calloc(n, sizeof(float)) };
    }
    if (!out->fit->fdata || (lm && !out->lmask->data)) {
        PRINT_ALLOC_ERR;
        out->visible = FALSE;
        return out;
    }
    fits *small = out->fit;
    small->type = DATA_FLOAT;
    small->bitpix = small->orig_bitpix = FLOAT_IMG;
    small->naxis = planes == 3 ? 3 : 2;
    small->rx = small->naxes[0] = tw;
    small->ry = small->naxes[1] = th;
    small->naxes[2] = planes;
    for (int c = 0; c < 3; c++)
        small->fpdata[c] = small->fdata + (planes == 3 ? c * n : 0);
    out->visible      = TRUE;
    out->opacity      = lay->opacity;
    out->blend_mode   = lay->blend_mode;
    out->group_id     = lay->group_id;
    out->has_tint     = lay->has_tint;
    out->layer_tint   = lay->layer_tint;
    out->lmask_active = lm != NULL;

    /* the rows of the images go up, position_y goes down from the top */
    const long y0 = ch - lay->position_y - (long)f->ry;
    for (long y = 0; y < th; y++) {
        const long ly = (long)((y + 0.5) * ch / th) - y0;
        if (ly < 0 || ly >= f->ry)
            continue;
        for (long x = 0; x < tw; x++) {
            const long lx = (long)((x + 0.5) * cw / tw) - lay->position_x;
            if (lx < 0 || lx >= f->rx)
                continue;
            const size_t from = (size_t)ly * f->rx + lx, to = (size_t)y * tw + x;
            for (int c = 0; c < planes; c++)
                small->fdata[c * n + to] = f->type == DATA_FLOAT ? f->fdata[c * npix + from]
                                                                 : f->data[c * npix + from] * INV_USHRT_MAX_SINGLE;
            if (lm)
                ((float *)out->lmask->data)[to] =
                        lm->bitpix == 32 ? ((const float *)lm->data)[from] :
                        lm->bitpix == 16 ? ((const uint16_t *)lm->data)[from] * INV_USHRT_MAX_SINGLE :
                                           ((const uint8_t *)lm->data)[from] * INV_UCHAR_MAX_SINGLE;
        }
    }
    return out;
}

static void preview_layer_free(gpointer p) {
    flis_layer_t *lay = p;
    layermask_free(lay->lmask);
    free(lay->fit->fdata);
    free(lay->fit);
    g_free(lay);
}

/*
 * Generate the 8-bit preview: the visible layers on the canvas, reduced to at
 * most FLIS_THUMBNAIL_MAX pixels and stretched from the darkest to the
 * brightest value.  The layers are reduced before they are composited, which
 * takes little time and memory.  Written bottom-to-top (FITS convention) so
 * that FITS viewers display it correctly.
 *
 * @layers:    sorted by layer_order
 * @out_w, @out_h, @out_chans: populated with the size; one channel if nothing has a colour
 * Returns:    heap-allocated uint8_t array (caller must free()), or NULL.
 */
static uint8_t *generate_thumbnail(GSList *layers, long canvas_w, long canvas_h,
                                   long *out_w, long *out_h, long *out_chans) {
    if (canvas_w <= 0 || canvas_h <= 0) return NULL;
    const double scale = MIN(1.0, (double)FLIS_THUMBNAIL_MAX / MAX(canvas_w, canvas_h));
    const long tw = MAX(1, (long)round(canvas_w * scale));
    const long th = MAX(1, (long)round(canvas_h * scale));

    flis_render_ctx ctx = {
        .canvas_w = tw, .canvas_h = th,
        .bg_r = com.uniq->canvas_bg_r, .bg_g = com.uniq->canvas_bg_g, .bg_b = com.uniq->canvas_bg_b,
        .groups = com.uniq->groups
    };
    gboolean colour = ctx.bg_r != ctx.bg_g || ctx.bg_r != ctx.bg_b;
    GSList *small = NULL;
    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = l->data;
        if (!lay->visible || !lay->fit || !(lay->fit->type == DATA_FLOAT ? (void *)lay->fit->fdata : (void *)lay->fit->data))
            continue;
        small = g_slist_prepend(small, preview_layer(lay, canvas_w, canvas_h, tw, th));
        colour |= lay->has_tint || lay->fit->naxes[2] >= 3;
    }
    if (!small)     /* only the background */
        small = g_slist_prepend(NULL, g_new0(flis_layer_t, 1));
    small = g_slist_reverse(small);
    fits *image = flis_render_layers_ctx(small, &ctx, FALSE, FALSE);
    for (GSList *l = small; l; l = l->next) {
        if (((flis_layer_t *)l->data)->fit)
            preview_layer_free(l->data);
        else
            g_free(l->data);
    }
    g_slist_free(small);
    if (!image) return NULL;

    const long nchans = colour ? 3 : 1;
    const size_t n = (size_t)tw * th * nchans;
    uint8_t *thumb = malloc(n);
    if (thumb) {
        float lo = FLT_MAX, hi = -FLT_MAX;
        for (size_t i = 0; i < n; i++) {
            lo = MIN(lo, image->fdata[i]);
            hi = MAX(hi, image->fdata[i]);
        }
        const float range = hi > lo ? hi - lo : 1.f;
        for (size_t i = 0; i < n; i++)
            thumb[i] = (uint8_t)((image->fdata[i] - lo) / range * 255.f);
    } else {
        PRINT_ALLOC_ERR;
    }
    clearfits(image);
    free(image);
    *out_w = tw;
    *out_h = th;
    *out_chans = nchans;
    return thumb;
}

/* ===================================================================== */
/* HDU writing helpers                                                   */
/* ===================================================================== */

/*
 * Write HDU 0: the 8-bit composite thumbnail.
 * The fptr must be positioned at HDU 1 (the primary HDU) on entry;
 * it remains there on successful return.
 */
static int write_thumbnail_hdu(fitsfile *fptr, GSList *layers,
                               long canvas_w, long canvas_h,
                               gboolean icc_present, gboolean nde_present) {
    int status = 0;
    long tw = 0, th = 0, nchans = 1;

    uint8_t *thumb = generate_thumbnail(layers, canvas_w, canvas_h, &tw, &th, &nchans);
    if (!thumb) {
        siril_log_warning(_("FLIS: thumbnail generation failed, writing empty HDU\n"));
        /* Fall through to write a degenerate 1x1 placeholder */
        tw = 1; th = 1;
        thumb = calloc(nchans, 1);
        if (!thumb) return 1;
    }
    int naxis = (nchans == 3) ? 3 : 2;
    long naxes[3] = { tw, th, nchans };

    /* Create the primary HDU.  fits_resize_img() would be wrong here because
     * the file was just created by fits_create_diskfile() and has no primary
     * HDU yet — calling resize on an empty file produces the "Extension
     * doesn't start with SIMPLE or XTENSION" error.  fits_create_img() is
     * the correct call for writing the very first HDU into a new file. */
    if (fits_create_img(fptr, BYTE_IMG, naxis, naxes, &status)) {
        report_fits_error(status);
        free(thumb);
        return 1;
    }

    /* Write FLIS identification keywords */
    int ival;
    fits_write_key(fptr, TLOGICAL, "FLIS",    &(int){1},       "FITS Layered Image Specification", &status);
    fits_write_key(fptr, TSTRING,  "FLISVER", FLIS_VERSION_STRING, "FLIS version",                 &status);
    fits_write_key(fptr, TLOGICAL, "FLISICC", &(int){icc_present}, "ICC profile present",          &status);
    fits_write_key(fptr, TLOGICAL, "FLISTHMB",&(int){1},       "Primary HDU contains thumbnail",   &status);
    /* Canvas size lives on com.uniq independently of any layer.  Earlier
     * builds wrote CANVASW/CANVASH, which the loader still accepts. */
    ival = (int)canvas_w;
    fits_write_key(fptr, TINT,     "FLISSIZX",&ival,           "Canvas width in pixels",           &status);
    ival = (int)canvas_h;
    fits_write_key(fptr, TINT,     "FLISSIZY",&ival,           "Canvas height in pixels",          &status);
    /* CANVASBG: only written when non-default (saves a row in the typical
     * case of a black background).  Format: "r g b" floats in [0,1]. */
    if (com.uniq && (com.uniq->canvas_bg_r != 0.0
                     || com.uniq->canvas_bg_g != 0.0
                     || com.uniq->canvas_bg_b != 0.0)) {
        gchar bg_str[64];
        g_snprintf(bg_str, sizeof(bg_str), "%.6f %.6f %.6f",
                   com.uniq->canvas_bg_r,
                   com.uniq->canvas_bg_g,
                   com.uniq->canvas_bg_b);
        fits_write_key(fptr, TSTRING, "CANVASBG", bg_str,
                       "Canvas background fill (R G B in [0,1])", &status);
    }

    /* Capability flags — declare what features this writer supports
     * so older readers can decide whether they understand the file's
     * contents.  These are per-implementation capabilities; the file's
     * actual feature use is signalled separately (e.g. FLISICC above
     * indicates whether THIS file embeds an ICC profile, not whether
     * the writer supports ICC).  Reuse-of-FLISICC bug fixed: the
     * second write was overwriting the presence flag with the
     * capability flag and making the load-time `if (icc_present)`
     * always true. */
    gchar impl_str[FLEN_VALUE];
    g_snprintf(impl_str, sizeof(impl_str), "Siril-%s-flis-gtk4", VERSION);
    fits_write_key(fptr, TSTRING,  "FLISIMPL", impl_str,        "FLIS implementation/version",    &status);
    fits_write_key(fptr, TLOGICAL, "FLISCORE",&(int){1},        "Core FLIS features supported",   &status);
    ival = FLIS_BLND_ALL;
    fits_write_key(fptr, TINT,     "FLISBLND",&ival,            "Supported blend modes bitmask",  &status);
    fits_write_key(fptr, TLOGICAL, "FLISLMSK",&(int){1},        "Layer mask (LMASK) supported",   &status);
    fits_write_key(fptr, TLOGICAL, "FLISGRP", &(int){1},        "Layer groups supported",         &status);
    fits_write_key(fptr, TLOGICAL, "FLISEFF", &(int){0},        "Effects metadata supported",     &status);
    /* FLISNDE signals that THIS file carries a FLIS_HIST provenance table
     * — a presence flag like FLISICC, not a capability. */
    fits_write_key(fptr, TLOGICAL, "FLISNDE", &(int){nde_present}, "NDE history table present",   &status);
    /* FLISEXT: comma-separated list of optional FLIS extensions this
     * writer understands.  SPARSE = layers may extend past the canvas.
     * Future extensions append. */
    fits_write_key(fptr, TSTRING,  "FLISEXT", "SPARSE",         "Optional extensions supported",  &status);

    if (status) {
        report_fits_error(status);
        free(thumb);
        return 1;
    }

    long fpixel = 1;
    size_t npix = (size_t)(tw * th * nchans);
    if (fits_write_img(fptr, TBYTE, fpixel, npix, thumb, &status)) {
        report_fits_error(status);
        free(thumb);
        return 1;
    }
    free(thumb);
    return 0;
}

/* As bytes: cfitsio cuts a string that is longer than its buffer, about 5700 characters */
static void write_metadata(fitsfile *fptr, int row, const char *meta, int *status) {
    if (meta && *meta)
        fits_write_col(fptr, TBYTE, COL_METADATA, row, 1, strlen(meta), (void *)meta, status);
}

/*
 * Write the FLIS_META binary table HDU.
 *
 * @fptr:         open FITS file (positioned at last HDU on entry)
 * @layers:       GSList of flis_layer_t* sorted by layer_order
 * @first_data_hdu: 1-based HDU number of the first data (layer/mask) HDU
 *
 * The FLIS_META HDU is appended to the file.  HDU_INDEX values in the
 * table are pre-computed from first_data_hdu and the layer/mask structure.
 */
static int write_flis_meta_hdu(fitsfile *fptr, GSList *layers,
                               int first_data_hdu) {
    int status = 0;
    int nrows = 0;

    /* Count total rows: each layer + its optional lmask + its optional pmask */
    for (GSList *l = layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        nrows++;
        if (lay->lmask) nrows++;
        if (lay->fit && lay->fit->mask) nrows++;
    }
    /* Also count group rows */
    if (com.uniq && com.uniq->groups)
        nrows += (int)g_slist_length(com.uniq->groups);
    const struct flis_kept *kept = com.uniq ? com.uniq->flis_kept : NULL;
    if (kept)
        nrows += (int)kept->rows->len;

    /* Create the binary table — cast away const for cfitsio API */
    if (fits_create_tbl(fptr, BINARY_TBL, nrows, FLIS_META_NCOLS,
                        (char **)FLIS_COL_NAMES, (char **)FLIS_COL_FMTS,
                        (char **)FLIS_COL_UNITS, "FLIS_META", &status)) {
        report_fits_error(status);
        return 1;
    }

    /* Walk layers in order, assigning HDU indices as we go */
    int row = 1;
    int next_hdu = first_data_hdu;

    for (GSList *l = layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        const char *color_mdl = (lay->fit && lay->fit->naxes[2] >= 3) ? "RGB" : "MONO";
        int layer_hdu = next_hdu++;
        int lmask_hdu = lay->lmask ? next_hdu++ : 0;
        int pmask_hdu = (lay->fit && lay->fit->mask) ? next_hdu++ : 0;

        /* --- Layer row --- */
        {
            gint id  = lay->item_id;
            gint idx = layer_hdu;
            gint pid = 0;
            gint ord = lay->layer_order;
            gint px  = lay->position_x;
            gint py  = lay->position_y;
            gfloat op = lay->opacity;
            int vis  = lay->visible ? 1 : 0;
            const char *blend = blend_mode_to_str(lay->blend_mode);
            gchar *meta = build_metadata_string(lay);
            gchar *name = flis_name_shortened(lay->layer_name ? lay->layer_name : "Layer", "");

            fits_write_col(fptr, TINT,     COL_ITEM_ID,     row, 1, 1, &id,              &status);
            fits_write_col(fptr, TSTRING,  COL_ITEM_TYPE,   row, 1, 1, &(char*){FLIS_TYPE_LAYER}, &status);
            fits_write_col(fptr, TINT,     COL_HDU_INDEX,   row, 1, 1, &idx,             &status);
            fits_write_col(fptr, TINT,     COL_PARENT_ID,   row, 1, 1, &pid,             &status);
            fits_write_col(fptr, TINT,     COL_LAYER_ORDER, row, 1, 1, &ord,             &status);
            fits_write_col(fptr, TSTRING,  COL_LAYER_NAME,  row, 1, 1, &name,            &status);
            fits_write_col(fptr, TSTRING,  COL_COLOR_MDL,   row, 1, 1, &color_mdl,       &status);
            fits_write_col(fptr, TSTRING,  COL_BLEND_MODE,  row, 1, 1, &blend,           &status);
            fits_write_col(fptr, TFLOAT,   COL_OPACITY,     row, 1, 1, &op,              &status);
            fits_write_col(fptr, TLOGICAL, COL_VISIBLE,     row, 1, 1, &vis,             &status);
            fits_write_col(fptr, TINT,     COL_POSITION_X,  row, 1, 1, &px,              &status);
            fits_write_col(fptr, TINT,     COL_POSITION_Y,  row, 1, 1, &py,              &status);
            write_metadata(fptr, row, meta, &status);
            g_free(meta);
            g_free(name);
            {
                gint gid = lay->group_id;
                fits_write_col(fptr, TINT, COL_GROUP_ID, row, 1, 1, &gid, &status);
            }
            row++;
        }

        /* --- Layer mask row (LMASK) --- */
        if (lay->lmask) {
            gint id  = flis_layer_lmask_id(lay);
            gint idx = lmask_hdu;
            gint pid = lay->item_id;
            gint ord = 0;
            gint px  = 0, py = 0;
            gfloat op = 1.0f;
            int vis = 1;
            gchar *full = g_strdup_printf("%s Layer Mask",
                           lay->layer_name ? lay->layer_name : "Layer");
            gchar *lname = flis_name_shortened(full, "");
            g_free(full);

            fits_write_col(fptr, TINT,     COL_ITEM_ID,     row, 1, 1, &id,              &status);
            fits_write_col(fptr, TSTRING,  COL_ITEM_TYPE,   row, 1, 1, &(char*){FLIS_TYPE_LMASK}, &status);
            fits_write_col(fptr, TINT,     COL_HDU_INDEX,   row, 1, 1, &idx,             &status);
            fits_write_col(fptr, TINT,     COL_PARENT_ID,   row, 1, 1, &pid,             &status);
            fits_write_col(fptr, TINT,     COL_LAYER_ORDER, row, 1, 1, &ord,             &status);
            fits_write_col(fptr, TSTRING,  COL_LAYER_NAME,  row, 1, 1, &lname,           &status);
            fits_write_col(fptr, TSTRING,  COL_COLOR_MDL,   row, 1, 1, &(char*){"MONO"}, &status);
            fits_write_col(fptr, TSTRING,  COL_BLEND_MODE,  row, 1, 1, &(char*){"NORMAL"}, &status);
            fits_write_col(fptr, TFLOAT,   COL_OPACITY,     row, 1, 1, &op,              &status);
            fits_write_col(fptr, TLOGICAL, COL_VISIBLE,     row, 1, 1, &vis,             &status);
            fits_write_col(fptr, TINT,     COL_POSITION_X,  row, 1, 1, &px,              &status);
            fits_write_col(fptr, TINT,     COL_POSITION_Y,  row, 1, 1, &py,              &status);
            const char *meta = kept ? g_hash_table_lookup(kept->mask_meta, GINT_TO_POINTER(id)) : NULL;
            write_metadata(fptr, row, meta, &status);
            {
                gint gid = 0;
                fits_write_col(fptr, TINT, COL_GROUP_ID, row, 1, 1, &gid, &status);
            }
            g_free(lname);
            row++;
        }

        /* --- Processing mask row (MASK) --- */
        if (lay->fit && lay->fit->mask) {
            gint id  = flis_layer_pmask_id(lay);
            gint idx = pmask_hdu;
            gint pid = lay->item_id;
            gint ord = 0;
            gint px  = 0, py = 0;
            gfloat op = 1.0f;
            int vis = 1;
            gchar *full = g_strdup_printf("%s Processing Mask",
                           lay->layer_name ? lay->layer_name : "Layer");
            gchar *mname = flis_name_shortened(full, "");
            g_free(full);

            fits_write_col(fptr, TINT,     COL_ITEM_ID,     row, 1, 1, &id,              &status);
            fits_write_col(fptr, TSTRING,  COL_ITEM_TYPE,   row, 1, 1, &(char*){FLIS_TYPE_MASK}, &status);
            fits_write_col(fptr, TINT,     COL_HDU_INDEX,   row, 1, 1, &idx,             &status);
            fits_write_col(fptr, TINT,     COL_PARENT_ID,   row, 1, 1, &pid,             &status);
            fits_write_col(fptr, TINT,     COL_LAYER_ORDER, row, 1, 1, &ord,             &status);
            fits_write_col(fptr, TSTRING,  COL_LAYER_NAME,  row, 1, 1, &mname,           &status);
            fits_write_col(fptr, TSTRING,  COL_COLOR_MDL,   row, 1, 1, &(char*){"MONO"}, &status);
            fits_write_col(fptr, TSTRING,  COL_BLEND_MODE,  row, 1, 1, &(char*){"NORMAL"}, &status);
            fits_write_col(fptr, TFLOAT,   COL_OPACITY,     row, 1, 1, &op,              &status);
            fits_write_col(fptr, TLOGICAL, COL_VISIBLE,     row, 1, 1, &vis,             &status);
            fits_write_col(fptr, TINT,     COL_POSITION_X,  row, 1, 1, &px,              &status);
            fits_write_col(fptr, TINT,     COL_POSITION_Y,  row, 1, 1, &py,              &status);
            const char *meta = kept ? g_hash_table_lookup(kept->mask_meta, GINT_TO_POINTER(id)) : NULL;
            write_metadata(fptr, row, meta, &status);
            {
                gint gid = 0;
                fits_write_col(fptr, TINT, COL_GROUP_ID, row, 1, 1, &gid, &status);
            }
            g_free(mname);
            row++;
        }

        if (status) {
            report_fits_error(status);
            return 1;
        }
    }

    /* Write GROUP rows */
    if (com.uniq && com.uniq->groups) {
        for (GSList *g = com.uniq->groups; g; g = g->next) {
            flis_group_t *grp = (flis_group_t *)g->data;
            if (!grp) continue;
            gint id   = grp->item_id;
            gint zero = 0;
            gfloat op = grp->opacity;
            int vis   = grp->visible ? 1 : 0;
            gchar *name = flis_name_shortened(grp->name ? grp->name : "Group", "");
            /* Build metadata string for group: COLLAPSED + timestamps +
             * re-emit of unrecognised keys. */
            GString *gms = g_string_new(NULL);
            g_string_append_printf(gms, "COLLAPSED=%d;CREATED=%s;MODIFIED=%s",
                grp->collapsed ? 1 : 0,
                grp->created  ? grp->created  : "",
                grp->modified ? grp->modified : "");
            if (grp->unknown_metadata && grp->unknown_metadata[0])
                g_string_append_printf(gms, ";%s", grp->unknown_metadata);
            gchar *meta = g_string_free(gms, FALSE);
            fits_write_col(fptr, TINT,     COL_ITEM_ID,     row, 1, 1, &id,                        &status);
            fits_write_col(fptr, TSTRING,  COL_ITEM_TYPE,   row, 1, 1, &(char*){FLIS_TYPE_GROUP},  &status);
            fits_write_col(fptr, TINT,     COL_HDU_INDEX,   row, 1, 1, &zero,                      &status);
            fits_write_col(fptr, TINT,     COL_PARENT_ID,   row, 1, 1, &zero,                      &status);
            fits_write_col(fptr, TINT,     COL_LAYER_ORDER, row, 1, 1, &zero,                      &status);
            fits_write_col(fptr, TSTRING,  COL_LAYER_NAME,  row, 1, 1, &name,                      &status);
            fits_write_col(fptr, TSTRING,  COL_COLOR_MDL,   row, 1, 1, &(char*){"N/A"},            &status);
            const char *bm_str = blend_mode_to_str(grp->blend_mode);
            fits_write_col(fptr, TSTRING,  COL_BLEND_MODE,  row, 1, 1, &bm_str,                    &status);
            fits_write_col(fptr, TFLOAT,   COL_OPACITY,     row, 1, 1, &op,                        &status);
            fits_write_col(fptr, TLOGICAL, COL_VISIBLE,     row, 1, 1, &vis,                       &status);
            fits_write_col(fptr, TINT,     COL_POSITION_X,  row, 1, 1, &zero,                      &status);
            fits_write_col(fptr, TINT,     COL_POSITION_Y,  row, 1, 1, &zero,                      &status);
            write_metadata(fptr, row, meta, &status);
            fits_write_col(fptr, TINT,     COL_GROUP_ID,    row, 1, 1, &zero,                      &status);
            g_free(meta);
            g_free(name);

            if (status) { report_fits_error(status); return 1; }
            row++;
        }
    }

    /* Items of a type that is not known here, whose HDUs follow the others */
    for (guint i = 0; kept && i < kept->rows->len; i++, row++) {
        flis_meta_row_t *r = &g_array_index(kept->rows, flis_meta_row_t, i);
        gint idx = r->hdu_index ? next_hdu - 1 + r->hdu_index : 0;
        int vis = r->visible ? 1 : 0;
        const char *type = r->item_type, *name = r->layer_name, *model = r->color_mdl;
        const char *blend = r->blend_mode, *meta = r->metadata ? r->metadata : "";
        fits_write_col(fptr, TINT,     COL_ITEM_ID,     row, 1, 1, &r->item_id,     &status);
        fits_write_col(fptr, TSTRING,  COL_ITEM_TYPE,   row, 1, 1, &type,           &status);
        fits_write_col(fptr, TINT,     COL_HDU_INDEX,   row, 1, 1, &idx,            &status);
        fits_write_col(fptr, TINT,     COL_PARENT_ID,   row, 1, 1, &r->parent_id,   &status);
        fits_write_col(fptr, TINT,     COL_LAYER_ORDER, row, 1, 1, &r->layer_order, &status);
        fits_write_col(fptr, TSTRING,  COL_LAYER_NAME,  row, 1, 1, &name,           &status);
        fits_write_col(fptr, TSTRING,  COL_COLOR_MDL,   row, 1, 1, &model,          &status);
        fits_write_col(fptr, TSTRING,  COL_BLEND_MODE,  row, 1, 1, &blend,          &status);
        fits_write_col(fptr, TFLOAT,   COL_OPACITY,     row, 1, 1, &r->opacity,     &status);
        fits_write_col(fptr, TLOGICAL, COL_VISIBLE,     row, 1, 1, &vis,            &status);
        fits_write_col(fptr, TINT,     COL_POSITION_X,  row, 1, 1, &r->position_x,  &status);
        fits_write_col(fptr, TINT,     COL_POSITION_Y,  row, 1, 1, &r->position_y,  &status);
        write_metadata(fptr, row, meta, &status);
        fits_write_col(fptr, TINT,     COL_GROUP_ID,    row, 1, 1, &r->group_id,    &status);
        if (status) { report_fits_error(status); return 1; }
    }

    return 0;
}

/*
 * Write one layer's pixel data as a new image HDU.
 * Temporarily borrows fptr into layer->fit to reuse save_opened_fits().
 * The flis_id and flis_type keywords are added after the pixel write.
 */
/*
 * The external-edit check: a hash of a layer's pixels,
 * computed at save and compared at load.  It only round-trips when the on-disk
 * representation is lossless, so there is none under tile compression.
 * PIXXH64 is fits_pixel_hash() as 16 hexadecimal digits.  The first builds with
 * a history wrote PIXHASH, a SHA-256; it is still checked, but not written.
 */
#define KEY_PIXEL_HASH     "PIXXH64"
#define KEY_PIXEL_HASH_OLD "PIXHASH"
#define KEY_LOSSY          "FLISLOSS"

static gchar *flis_pixel_hash(const fits *f) {
    guint64 v;
    return fits_pixel_hash(f, &v) ? g_strdup_printf("%016" G_GINT64_MODIFIER "x", v) : NULL;
}

/* SHA-256 of the raw pixel buffer, as a heap hex string; NULL without pixels */
static gchar *flis_pixel_sha256(const fits *f) {
    if (!f)
        return NULL;
    size_t npix = (size_t)f->rx * f->ry * (f->naxes[2] ? f->naxes[2] : 1);
    const guchar *buf;
    gsize nbytes;
    if (f->type == DATA_FLOAT) {
        buf = (const guchar *)f->fdata;
        nbytes = npix * sizeof(float);
    } else {
        buf = (const guchar *)f->data;
        nbytes = npix * sizeof(WORD);
    }
    if (!buf || !npix)
        return NULL;
    GChecksum *ck = g_checksum_new(G_CHECKSUM_SHA256);
    g_checksum_update(ck, buf, nbytes);
    gchar *hex = g_strdup(g_checksum_get_string(ck));
    g_checksum_free(ck);
    return hex;
}

/*
 * The hash that the last save wrote in @fptr's current HDU; @old: it is a SHA-256.
 * The first builds with a history repeated the FLIS keywords of the file the
 * layer had been loaded from, with the hash of the old pixels, then wrote their
 * own, and they repeat a PIXXH64 because they do not know it.  So only a hash
 * that follows the last FLIS_ID counts: there is none if that save was
 * compressed.  Returns FALSE if there is none.
 */
static gboolean read_pixhash(fitsfile *fptr, char *hash, gboolean *old) {
    int status = 0, nkeys = 0;
    gboolean found = FALSE;
    fits_get_hdrspace(fptr, &nkeys, NULL, &status);
    for (int i = 1; i <= nkeys && !status; i++) {
        char name[FLEN_KEYWORD], value[FLEN_VALUE];
        if (fits_read_keyn(fptr, i, name, value, NULL, &status))
            break;
        if (!strcmp(name, "FLIS_ID"))
            found = FALSE;
        else if (!strcmp(name, KEY_PIXEL_HASH) || !strcmp(name, KEY_PIXEL_HASH_OLD)) {
            found = sscanf(value, "'%70[0-9a-fA-F]", hash) == 1;
            *old = !strcmp(name, KEY_PIXEL_HASH_OLD);
        }
    }
    return found;
}

/* CHECKSUM and DATASUM of the current HDU, once nothing is added to it any more */
static int write_sums(fitsfile *fptr, gboolean wanted) {
    int status = 0;
    if (wanted && fits_write_chksum(fptr, &status)) {
        report_fits_error(status);
        return 1;
    }
    return 0;
}

/* @cards: the HISTORY to write if it is not that of the layer, or NULL */
static int write_layer_hdu(fitsfile *fptr, flis_layer_t *layer, const GSList *cards) {
    int status = 0;
    fits *f = layer->fit;

    f->naxes[0] = f->rx;
    f->naxes[1] = f->ry;

    if (fits_create_img(fptr, f->bitpix, f->naxis, f->naxes, &status)) {
        report_fits_error(status);
        return 1;
    }

    /* BZERO/BSCALE for unsigned 16-bit: CFITSIO sets these automatically
     * when USHORT_IMG is used, but be explicit for FLIS conformance. */
    if (f->bitpix == USHORT_IMG) {
        double bzero = 32768.0, bscale = 1.0;
        fits_write_key(fptr, TDOUBLE, "BZERO",  &bzero,  "Unsigned 16-bit offset", &status);
        fits_write_key(fptr, TDOUBLE, "BSCALE", &bscale, "Scale factor",           &status);
        status = 0;
    }

    /* Temporarily borrow fptr so save_opened_fits() writes to this HDU */
    fitsfile *saved_fptr = f->fptr;
    f->fptr = fptr;
    /* its own cards: the steps are in the table of the history, for all layers */
    header_exclude_undo_labels(TRUE);
    header_give_history(cards);
    int ret = save_opened_fits(f);
    header_give_history(NULL);
    header_exclude_undo_labels(FALSE);
    f->fptr = saved_fptr;

    if (ret) return 1;

    /* Add FLIS-specific keywords */
    gint flis_id = layer->item_id;
    const char *name = layer->layer_name ? layer->layer_name : "Layer";
    fits_write_key(fptr, TINT,    "FLIS_ID",   &flis_id,        "FLIS item ID",          &status);
    fits_write_key(fptr, TSTRING, "FLIS_TYPE", FLIS_TYPE_LAYER, "FLIS HDU type",         &status);
    /* the image may come with an EXTNAME of its own */
    fits_update_key(fptr, TSTRING, "EXTNAME",  (void *)name,    "Extension name",        &status);
    int lossy = flis_layer_was_lossy(flis_id);
    if (lossy)    /* the compression of this file, if any, is found by its own keywords */
        fits_write_key(fptr, TLOGICAL, KEY_LOSSY, &lossy, "Pixels are from a lossy compression", &status);

    if (status) { report_fits_error(status); return 1; }
    return 0;
}

/*
 * Write a layermask_t as a new greyscale image HDU.
 * @bitpix_fits: BYTE_IMG, USHORT_IMG or FLOAT_IMG.
 * @cfitsio_type: TBYTE, TUSHORT or TFLOAT, matching bitpix_fits.
 */
static int write_mask_hdu(fitsfile *fptr, const layermask_t *mask,
                          gint flis_id, const char *flis_type,
                          const char *extname,
                          int bitpix_fits, int cfitsio_type,
                          gboolean mask_active) {
    int status = 0;
    long naxes[2] = { (long)mask->w, (long)mask->h };

    if (fits_create_img(fptr, bitpix_fits, 2, naxes, &status)) {
        report_fits_error(status);
        return 1;
    }

    gint id = flis_id;
    fits_write_key(fptr, TINT,    "FLIS_ID",   &id,             "FLIS item ID",  &status);
    fits_write_key(fptr, TSTRING, "FLIS_TYPE", (void *)flis_type,"FLIS HDU type",&status);
    fits_write_key(fptr, TSTRING, "EXTNAME",   (void *)extname,  "Extension name",&status);

    /* MASK_ACT: mask active flag — present in both LMASK and MASK HDUs */
    {
        int act = mask_active ? 1 : 0;
        fits_write_key(fptr, TLOGICAL, "MASK_ACT", &act,
                       "Mask active in compositing", &status);
    }

    if (status) { report_fits_error(status); return 1; }

    long npix = (long)(mask->w * mask->h);
    if (fits_write_img(fptr, cfitsio_type, 1, npix, mask->data, &status)) {
        report_fits_error(status);
        return 1;
    }
    return 0;
}

/* ===================================================================== */
/* HDU reading helpers                                                   */
/* ===================================================================== */

/*
 * Read all rows from the FLIS_META binary table into a heap-allocated
 * array.  The file's active HDU is expected to be the FLIS_META table
 * on entry; it is left unchanged on return.
 *
 * @nrows_out: populated with the number of rows read.
 * Returns: heap-allocated flis_meta_row_t array, or NULL on error.
 *          Caller must free() the array.
 */
/* Hardening caps for the FLIS_META table.  A real FLIS document holds at
 * most a few dozen items; the caps only exist so a crafted file cannot
 * drive huge allocations. */
#define FLIS_META_MAX_ROWS      4096
#define FLIS_META_MAX_METADATA  (1L << 20)   /* 1 MiB per METADATA cell */

/* Resolve a FLIS_META column by NAME.  The writer emits a fixed order,
 * but the format does not forbid other writers reordering columns —
 * fixed indices would silently misread such (conforming) files, and a
 * crafted file could exploit the mismatch. */
static int meta_colnum(fitsfile *fptr, const char *name, int *out) {
    int status = 0;
    if (fits_get_colnum(fptr, CASEINSEN, (char *)name, out, &status)) {
        siril_log_error(_("FLIS: metadata table is missing column %s\n"), name);
        return 1;
    }
    return 0;
}

/* Bounded string-cell read: reads at most dstsz-1 raw chars (TBYTE) so a
 * column DECLARED wider than our fixed row-struct fields truncates
 * instead of overflowing them (CFITSIO's TSTRING copies the declared
 * width into the caller's buffer unconditionally). */
static void meta_read_string(fitsfile *fptr, int col, long row,
                             char *dst, size_t dstsz, int *status) {
    dst[0] = '\0';
    int typecode = 0;
    long repeat = 0, width = 0;
    int s2 = 0;
    if (fits_get_coltype(fptr, col, &typecode, &repeat, &width, &s2) || s2)
        return;
    long n = repeat;
    if (n > (long)dstsz - 1) n = (long)dstsz - 1;
    if (n <= 0) return;
    unsigned char nulval = 0;
    int s3 = 0;
    if (fits_read_col(fptr, TBYTE, col, row, 1, n, &nulval,
                      (unsigned char *)dst, NULL, &s3) == 0) {
        dst[n] = '\0';
        /* FITS pads A-cells with trailing blanks — trim like TSTRING. */
        for (long i = n - 1; i >= 0 && dst[i] == ' '; i--)
            dst[i] = '\0';
    } else {
        dst[0] = '\0';
        if (*status == 0) *status = s3;
    }
}

static flis_meta_row_t *read_flis_meta(fitsfile *fptr, long *nrows_out, struct flis_kept *kept) {
    int status = 0;
    long nrows = 0;
    fits_get_num_rows(fptr, &nrows, &status);
    if (status || nrows <= 0) {
        report_fits_error(status);
        return NULL;
    }
    if (nrows > FLIS_META_MAX_ROWS) {
        siril_log_error(_("FLIS: metadata table declares %ld rows (max %d) — "
                          "refusing to load\n"), nrows, FLIS_META_MAX_ROWS);
        return NULL;
    }

    /* Resolve the required columns by name; GROUP_ID stays optional for
     * files written before groups existed. */
    int c_item_id, c_item_type, c_hdu_index, c_parent_id, c_layer_order;
    int c_layer_name, c_color_mdl, c_blend_mode, c_opacity, c_visible;
    int c_pos_x, c_pos_y, c_metadata;
    int c_group_id = 0;
    if (meta_colnum(fptr, "ITEM_ID",     &c_item_id)     ||
        meta_colnum(fptr, "ITEM_TYPE",   &c_item_type)   ||
        meta_colnum(fptr, "HDU_INDEX",   &c_hdu_index)   ||
        meta_colnum(fptr, "PARENT_ID",   &c_parent_id)   ||
        meta_colnum(fptr, "LAYER_ORDER", &c_layer_order) ||
        meta_colnum(fptr, "LAYER_NAME",  &c_layer_name)  ||
        meta_colnum(fptr, "COLOR_MDL",   &c_color_mdl)   ||
        meta_colnum(fptr, "BLEND_MODE",  &c_blend_mode)  ||
        meta_colnum(fptr, "OPACITY",     &c_opacity)     ||
        meta_colnum(fptr, "VISIBLE",     &c_visible)     ||
        meta_colnum(fptr, "POSITION_X",  &c_pos_x)       ||
        meta_colnum(fptr, "POSITION_Y",  &c_pos_y)       ||
        meta_colnum(fptr, "METADATA",    &c_metadata))
        return NULL;
    {
        int s_grp = 0;
        if (fits_get_colnum(fptr, CASEINSEN, "GROUP_ID", &c_group_id, &s_grp))
            c_group_id = 0;
    }

    flis_meta_row_t *rows = calloc(nrows, sizeof(flis_meta_row_t));
    if (!rows) { PRINT_ALLOC_ERR; return NULL; }

    for (long r = 1; r <= nrows; r++) {
        flis_meta_row_t *row = &rows[r - 1];
        char anull = '\0';
        int anynul = 0;     /* never NULL: cfitsio writes to it when it finds a null */

        fits_read_col(fptr, TINT,    c_item_id,     r, 1, 1, &(int){0},  &row->item_id,     &anynul, &status);
        meta_read_string(fptr, c_item_type, r, row->item_type, sizeof(row->item_type), &status);
        fits_read_col(fptr, TINT,    c_hdu_index,   r, 1, 1, &(int){0},  &row->hdu_index,    &anynul, &status);
        fits_read_col(fptr, TINT,    c_parent_id,   r, 1, 1, &(int){0},  &row->parent_id,    &anynul, &status);
        fits_read_col(fptr, TINT,    c_layer_order, r, 1, 1, &(int){0},  &row->layer_order,  &anynul, &status);
        meta_read_string(fptr, c_layer_name, r, row->layer_name, sizeof(row->layer_name), &status);
        meta_read_string(fptr, c_color_mdl,  r, row->color_mdl,  sizeof(row->color_mdl),  &status);
        meta_read_string(fptr, c_blend_mode, r, row->blend_mode, sizeof(row->blend_mode), &status);
        anynul = 0;
        fits_read_col(fptr, TFLOAT,  c_opacity,     r, 1, 1, &(float){1.0f}, &row->opacity,  &anynul, &status);
        if (!status && (anynul || !(row->opacity >= 0.f && row->opacity <= 1.f))) {
            /* NaN and infinity are nulls for cfitsio, which gave the default */
            const float valid = anynul ? 1.f : CLAMP(row->opacity, 0.f, 1.f);
            siril_log_warning(_("FLIS: the opacity of '%s' in the file is not a number from 0 to 1, using %g\n"),
                              row->layer_name, valid);
            row->opacity = valid;
        }

        char vis_char = 'T';
        fits_read_col(fptr, TLOGICAL, c_visible,    r, 1, 1, &anull,     &vis_char,          &anynul, &status);
        row->visible = (vis_char != 'F' && vis_char != 0);

        fits_read_col(fptr, TINT,    c_pos_x,       r, 1, 1, &(int){0},  &row->position_x,   &anynul, &status);
        fits_read_col(fptr, TINT,    c_pos_y,       r, 1, 1, &(int){0},  &row->position_y,   &anynul, &status);
        {
            /* Variable-length 1PA column: query actual byte count first,
             * then allocate an exact-fit buffer and read into it.  The
             * descriptor is file-controlled: cap it and use a
             * non-aborting allocation. */
            long vl_repeat = 0, vl_offset = 0;
            int vl_status = 0;
            fits_read_descript(fptr, c_metadata, r, &vl_repeat, &vl_offset, &vl_status);
            if (vl_status || vl_repeat < 0) vl_repeat = 0;
            if (vl_repeat > FLIS_META_MAX_METADATA) {
                siril_log_warning(_("FLIS: metadata cell of %ld bytes exceeds the "
                                    "%ld byte limit — ignored\n"),
                                  vl_repeat, FLIS_META_MAX_METADATA);
                kept_note_lost(kept, "METADATA");
                vl_repeat = 0;
            }
            row->metadata = g_try_malloc(vl_repeat + 1);
            if (!row->metadata) {
                PRINT_ALLOC_ERR;
                row->metadata = g_strdup("");
            } else {
                row->metadata[0] = '\0';
                if (vl_repeat > 0) {
                    /* As bytes: cfitsio writes a long string beyond its own buffer */
                    fits_read_col(fptr, TBYTE, c_metadata, r, 1, vl_repeat, NULL, row->metadata, &anynul, &status);
                    row->metadata[status ? 0 : vl_repeat] = '\0';
                    g_strchomp(row->metadata);
                }
            }
        }
        if (c_group_id > 0) {
            fits_read_col(fptr, TINT, c_group_id, r, 1, 1, &(int){0}, &row->group_id, &anynul, &status);
        } else {
            row->group_id = 0;
        }

        if (status) {
            siril_log_warning(_("FLIS: error reading metadata row %ld: %d\n"), r, status);
            status = 0; /* continue with next row */
        }
    }

    *nrows_out = nrows;
    return rows;
}

/* What an HDU is for this version */
typedef enum {
    HDU_OTHER,      /* an item of the table, or something that is not known here */
    HDU_OWN         /* the table, the profile and the history */
} hdu_role;

typedef struct {
    hdu_role role;
    gboolean has_id, used;
    gboolean known;     /* a layer or mask */
    gint     flis_id;
} hdu_info;

/* The FLIS_ID and the role of every HDU, the first at index 1 */
static hdu_info *scan_hdus(fitsfile *fptr, int nhdus, gboolean has_icc) {
    static const char *own[] = { "FLIS_META", "FLIS_HIST", "FLIS_NDE_CAT",
                                 "NDE_BASE", "NDE_CKPT", "NDE_MASK", "NDE_HEAD", "ICCProfile" };
    hdu_info *map = g_new0(hdu_info, nhdus + 1);
    map[0].role = map[1].role = HDU_OWN;
    for (int h = 2; h <= nhdus; h++) {
        int status = 0, nkeys = 0;
        char kind[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status)) {
            map[h].role = HDU_OWN;      /* unreadable */
            continue;
        }
        /* the name of a layer is free: what an item is, FLIS_TYPE says */
        if (fits_read_key(fptr, TSTRING, "FLIS_TYPE", kind, NULL, &status)) {
            status = 0;
            fits_read_key(fptr, TSTRING, "EXTNAME", kind, NULL, &status);
            status = 0;
        } else {
            map[h].known = !g_ascii_strcasecmp(kind, FLIS_TYPE_LAYER) || !g_ascii_strcasecmp(kind, FLIS_TYPE_LMASK)
                    || !g_ascii_strcasecmp(kind, FLIS_TYPE_MASK);
        }
        for (int i = 0; i < G_N_ELEMENTS(own) - !has_icc; i++)
            if (!g_ascii_strcasecmp(kind, own[i]))
                map[h].role = HDU_OWN;
        /* the last FLIS_ID counts, see read_pixhash() */
        fits_get_hdrspace(fptr, &nkeys, NULL, &status);
        for (int k = nkeys; k > 0 && !status && !map[h].has_id; k--) {
            char name[FLEN_KEYWORD], value[FLEN_VALUE];
            if (!fits_read_keyn(fptr, k, name, value, NULL, &status) && !strcmp(name, "FLIS_ID")) {
                map[h].flis_id = (gint)g_ascii_strtoll(value, NULL, 10);
                map[h].has_id = TRUE;
            }
        }
    }
    return map;
}

/* The HDU of the item of a row: the one with its FLIS_ID.  HDU_INDEX only
 * decides between several, as a program that inserts or removes HDUs does not
 * update it.  Returns 0 if the item is not in the file. */
static int find_item_hdu(hdu_info *map, int nhdus, const flis_meta_row_t *row) {
    const int idx = row->hdu_index;
    int found = 0;
    gboolean no_ids = TRUE;
    if (idx > 1 && idx <= nhdus && map[idx].role == HDU_OTHER
            && map[idx].has_id && map[idx].flis_id == row->item_id)
        found = idx;
    for (int h = 2; h <= nhdus && !found; h++) {
        if (map[h].role != HDU_OTHER || !map[h].has_id)
            continue;
        no_ids = FALSE;
        if (map[h].flis_id == row->item_id)
            found = h;
    }
    /* nothing to compare with in the whole file */
    if (!found && no_ids && idx > 1 && idx <= nhdus && map[idx].role == HDU_OTHER)
        found = idx;
    if (found)
        map[found].used = TRUE;
    return found;
}

/*
 * The handles to read compressed pixels with, one for each kind of image.
 * cfitsio (seen in 4.6.3) does not reset all of a handle's decompression state
 * when it moves to another HDU: after a float image without quantisation it
 * returns the raw integers of a quantised one, after an integer image it does
 * not subtract the dither.  A FLIS mixes them, as the layers follow the user's
 * compression settings while the baselines and checkpoints are lossless.
 */
typedef enum { PIXELS_INT, PIXELS_FLOAT, PIXELS_QUANTISED, PIXELS_KINDS } pixel_kind;

typedef struct {
    fitsfile *by_kind[PIXELS_KINDS];    /* opened when first needed */
} pixel_readers;

/* The handle for the pixels of @fptr's current HDU, moved to that HDU: @fptr
 * itself if they are not compressed.  NULL on error. */
static fitsfile *pixel_reader(pixel_readers *readers, fitsfile *fptr, int *status) {
    if (!fits_is_compressed_image(fptr, status))
        return *status ? NULL : fptr;

    int hdu, bitpix, col, no_col = 0;
    fits_get_hdu_num(fptr, &hdu);
    fits_get_img_type(fptr, &bitpix, status);
    pixel_kind kind = PIXELS_INT;
    if (bitpix < 0)
        kind = fits_get_colnum(fptr, CASEINSEN, "ZSCALE", &col, &no_col) ?
            PIXELS_FLOAT : PIXELS_QUANTISED;

    if (!readers->by_kind[kind]) {
        char name[FLEN_FILENAME];
        fits_file_name(fptr, name, status);
        fits_open_diskfile(&readers->by_kind[kind], name, READONLY, status);
    }
    fits_movabs_hdu(readers->by_kind[kind], hdu, NULL, status);
    return *status ? NULL : readers->by_kind[kind];
}

/* Whether a compression can have changed the pixels of the image in HDU @hdu: that of
 * this file, or of one from which the layer came before (KEY_LOSSY).  Integers
 * change only with a scale of Hcompress, floats also by the quantization. */
static gboolean read_is_lossy(fitsfile *fptr, int hdu) {
    int status = 0, col, bitpix = 0;
    char method[FLEN_VALUE] = { 0 }, name[FLEN_VALUE];
    fits_movabs_hdu(fptr, hdu, NULL, &status);
    if (status)
        return FALSE;
    int lossy = 0;
    if (!fits_read_key(fptr, TLOGICAL, KEY_LOSSY, &lossy, NULL, &status) && lossy)
        return TRUE;
    status = 0;
    if (!fits_is_compressed_image(fptr, &status))
        return FALSE;
    fits_get_img_type(fptr, &bitpix, &status);
    if (bitpix < 0 && !fits_get_colnum(fptr, CASEINSEN, "ZSCALE", &col, &status))
        return TRUE;
    status = 0;
    fits_read_key(fptr, TSTRING, "ZCMPTYPE", method, NULL, &status);
    if (status || strcmp(method, "HCOMPRESS_1"))
        return FALSE;
    for (int i = 1; !status; i++) {
        double scale = 0.;
        char key[FLEN_KEYWORD];
        g_snprintf(key, sizeof(key), "ZNAME%d", i);
        if (!fits_read_key(fptr, TSTRING, key, name, NULL, &status) && !strcmp(name, "SCALE")) {
            g_snprintf(key, sizeof(key), "ZVAL%d", i);
            fits_read_key(fptr, TDOUBLE, key, &scale, NULL, &status);
            return scale != 0.;
        }
    }
    return FALSE;
}

static gboolean hdu_is_lossy(fitsfile *fptr, int hdu) {
    fits_write_errmark();    /* a column or keyword that is not there is no error to report */
    const gboolean lossy = read_is_lossy(fptr, hdu);
    fits_clear_errmark();
    return lossy;
}

static void pixel_readers_close(pixel_readers *readers) {
    for (int i = 0; i < PIXELS_KINDS; i++) {
        int status = 0;
        if (readers->by_kind[i])
            fits_close_file(readers->by_kind[i], &status);
        readers->by_kind[i] = NULL;
    }
}

/*
 * Load pixel data from the HDU at hdu_index (1-based) into a newly
 * allocated fits*.  The file's active HDU is restored on return.
 */
static fits *load_layer_from_hdu(fitsfile *fptr, pixel_readers *readers, int hdu_index) {
    int status = 0;
    int orig_hdu;
    fits_get_hdu_num(fptr, &orig_hdu);

    if (fits_movabs_hdu(fptr, hdu_index, NULL, &status)) {
        report_fits_error(status);
        return NULL;
    }

    fits *f = NULL;
    fitsfile *pixels = pixel_reader(readers, fptr, &status);
    if (!pixels) { report_fits_error(status); goto restore; }

    f = calloc(1, sizeof(fits));
    if (!f) { PRINT_ALLOC_ERR; goto restore; }

    /* Read geometry and BZERO/BSCALE */
    f->naxes[2] = 1;
    fits_get_img_param(fptr, 3, &f->bitpix, &f->naxis, f->naxes, &status);
    if (status) { report_fits_error(status); free(f); f = NULL; goto restore; }

    manage_bitpix(fptr, &f->bitpix, &f->orig_bitpix);

    if (f->naxis == 2)
        f->naxes[2] = 1;
    /* all the code that uses a layer or a state of the history relies on this */
    if ((f->naxis != 2 && f->naxis != 3) || f->naxes[0] <= 0 || f->naxes[1] <= 0 ||
            f->naxes[0] > G_MAXINT || f->naxes[1] > G_MAXINT ||
            (f->naxes[2] != 1 && f->naxes[2] != 3)) {
        siril_log_error(_("FLIS: HDU %d does not contain an image with one or three channels\n"), hdu_index);
        free(f);
        f = NULL;
        goto restore;
    }

    f->rx = (unsigned int)f->naxes[0];
    f->ry = (unsigned int)f->naxes[1];
    f->fptr = pixels;  /* temporary borrow for read_fits_with_convert */

    if (read_fits_with_convert(f, "FLIS layer", FALSE)) {
        clearfits(f);
        free(f);
        f = NULL;
        goto restore;
    }
    f->fptr = NULL;
    f->top_down = FALSE;

    /* Read FITS keywords (exposure, WCS, etc.) into the layer's fits struct.
     * This preserves per-layer science metadata for round-tripping. */
    f->fptr = fptr;
    const int no_header = read_fits_header(f);
    f->fptr = NULL;
    if (no_header) {
        clearfits(f);
        free(f);
        f = NULL;
    }

restore:
    status = 0;
    fits_movabs_hdu(fptr, orig_hdu, NULL, &status);
    return f;
}

/* The hash of no image: a file that is saved while its history does not lead to
 * its pixels has it in every layer, so that it is also marked when it is opened */
#define NO_PIXEL_HASH "0000000000000000"

/*
 * External-edit check, for the layer that was just written.
 * Skipped under tile compression: float quantisation is lossy, so the loaded
 * buffer would never hash-match and every file would present as stale.
 */
static int write_layer_hash(fitsfile *fptr, const flis_layer_t *layer) {
    const fits *f = layer->fit;
    int status = 0, hdu = 0;
    gchar *hash = NULL;
    if (nde_history_is_stale())
        hash = g_strdup(NO_PIXEL_HASH);
    else if (com.pref.comp.fits_enabled)
        return 0;
    else if (f->bitpix == (f->type == DATA_FLOAT ? FLOAT_IMG : USHORT_IMG))
        hash = flis_pixel_hash(f);
    else {
        /* the file has another depth than the image in memory: what counts is
         * what will be read from it */
        pixel_readers readers = { { NULL } };
        fits_get_hdu_num(fptr, &hdu);
        fits *stored = load_layer_from_hdu(fptr, &readers, hdu);
        if (!stored)
            return 1;
        hash = flis_pixel_hash(stored);
        clearfits(stored);
        free(stored);
    }
    if (hash)
        fits_write_key(fptr, TSTRING, KEY_PIXEL_HASH, hash, "XXH64 of the pixels", &status);
    g_free(hash);
    if (status) { report_fits_error(status); return 1; }
    return 0;
}

/*
 * Load a mask from the HDU at hdu_index into a newly allocated layermask_t.
 * The file's active HDU is restored on return.
 * @as_float: TRUE for processing masks, which are 0..1 in memory; a layer mask keeps its depth.
 */
/* Read the MASK_ACT logical keyword from the given HDU index.
 * Returns TRUE (active) if the keyword is absent or unreadable. */
static gboolean read_mask_act_from_hdu(fitsfile *fptr, int hdu_index) {
    int hdu_status = 0;
    int orig_hdu;
    fits_get_hdu_num(fptr, &orig_hdu);
    int act_val = 1; /* default: active */
    if (!fits_movabs_hdu(fptr, hdu_index, NULL, &hdu_status)) {
        fits_read_key(fptr, TLOGICAL, "MASK_ACT", &act_val, NULL, &hdu_status);
        hdu_status = 0;
        fits_movabs_hdu(fptr, orig_hdu, NULL, &hdu_status);
    }
    return (act_val != 0);
}

static layermask_t *load_mask_from_hdu(fitsfile *fptr, pixel_readers *readers, int hdu_index,
                                       gboolean as_float) {
    int status = 0;
    int orig_hdu;
    fits_get_hdu_num(fptr, &orig_hdu);

    if (fits_movabs_hdu(fptr, hdu_index, NULL, &status)) {
        report_fits_error(status);
        return NULL;
    }

    int bitpix, naxis;
    long naxes[2] = { 0, 0 };
    fits_get_img_param(fptr, 2, &bitpix, &naxis, naxes, &status);
    fits_get_img_equivtype(fptr, &bitpix, &status);
    if (status || naxis != 2) {
        report_fits_error(status);
        status = 0;
        fits_movabs_hdu(fptr, orig_hdu, NULL, &status);
        return NULL;
    }

    layermask_t *mask = calloc(1, sizeof(layermask_t));
    if (!mask) { PRINT_ALLOC_ERR; goto restore_mask; }

    mask->w = (size_t)naxes[0];
    mask->h = (size_t)naxes[1];
    const int depth = bitpix < 0 ? 32 : bitpix == USHORT_IMG ? 16 : 8;
    mask->bitpix = as_float ? 32 : depth;
    /* Dimensions come straight from the file header — guard the byte-count
     * computation so a corrupt header cannot wrap to a short allocation
     * that fits_read_img then overruns. */
    size_t elem_sz = mask->bitpix / 8;
    if (mask->w == 0 || mask->h == 0 ||
        mask->w > SIZE_MAX / elem_sz / mask->h) {
        siril_log_error(_("FLIS: mask HDU has invalid dimensions %zux%zu\n"),
                        mask->w, mask->h);
        free(mask);
        mask = NULL;
        goto restore_mask;
    }
    size_t nbytes = mask->w * mask->h * elem_sz;

    mask->data = malloc(nbytes);
    if (!mask->data) {
        PRINT_ALLOC_ERR;
        free(mask);
        mask = NULL;
        goto restore_mask;
    }

    int zero = 0;
    int cftype = mask->bitpix == 32 ? TFLOAT : mask->bitpix == 16 ? TUSHORT : TBYTE;
    long npix = (long)(mask->w * mask->h);
    fitsfile *pixels = pixel_reader(readers, fptr, &status);
    if (pixels)
        fits_read_img(pixels, cftype, 1, npix, &zero, mask->data, &zero, &status);
    if (status) {
        report_fits_error(status);
        layermask_free(mask);
        mask = NULL;
    } else if (as_float && (bitpix == BYTE_IMG || bitpix == USHORT_IMG)) {
        float *data = mask->data;
        const float full = depth == 16 ? INV_USHRT_MAX_SINGLE : INV_UCHAR_MAX_SINGLE;
        for (long i = 0; i < npix; i++)
            data[i] *= full;
    }

restore_mask:
    status = 0;
    fits_movabs_hdu(fptr, orig_hdu, NULL, &status);
    return mask;
}

/* ===================================================================== */
/* Public API — lifecycle helpers                                        */
/* ===================================================================== */

void layermask_free(layermask_t *mask) {
    if (!mask) return;
    free(mask->data);
    free(mask);
}

gboolean flis_get_displayed_mask(struct _mask_t *out_mask) {
    if (!out_mask) return FALSE;
    out_mask->bitpix = 0;
    out_mask->data   = NULL;

    /* Non-FLIS path: always the processing mask. */
    if (!is_current_image_flis() || !com.uniq) {
        if (gfit && gfit->mask && gfit->mask->data) {
            out_mask->bitpix = gfit->mask->bitpix;
            out_mask->data   = gfit->mask->data;
            return TRUE;
        }
        return FALSE;
    }

    /* FLIS, view = LAYER: source the active layer's lmask if present.
     * Callers (the vport tint overlay in remap() and the mask tab) index
     * the returned buffer with gfit-linear indices, and mask_t carries no
     * dimensions — during display the composite swapped into gfit is
     * canvas-sized while the lmask is layer-sized.  Only return the lmask
     * when its dimensions match the displayed image, otherwise a sparse
     * layer's mask would be read out of bounds. */
    if (com.uniq->flis_mask_view == 1) {
        flis_layer_t *act = flis_active_layer();
        if (act && act->lmask && act->lmask->data &&
            gfit && act->lmask->w == (size_t)gfit->rx &&
            act->lmask->h == (size_t)gfit->ry) {
            out_mask->bitpix = act->lmask->bitpix;
            out_mask->data   = act->lmask->data;
            return TRUE;
        }
        /* Fall through to the processing mask if the layer source isn't
         * available — better than a black mask tab. */
    }

    /* FLIS, view = PROC (or LAYER fallback): the processing mask. */
    if (gfit && gfit->mask && gfit->mask->data) {
        out_mask->bitpix = gfit->mask->bitpix;
        out_mask->data   = gfit->mask->data;
        return TRUE;
    }
    return FALSE;
}

layermask_t *layermask_clone(const layermask_t *src) {
    if (!src) return NULL;
    size_t elem;
    switch (src->bitpix) {
        case 8:  elem = sizeof(uint8_t);  break;
        case 16: elem = sizeof(uint16_t); break;
        case 32: elem = sizeof(float);    break;
        default: return NULL;
    }
    layermask_t *out = calloc(1, sizeof(layermask_t));
    if (!out) return NULL;
    out->w = src->w;
    out->h = src->h;
    out->bitpix = src->bitpix;
    if (src->data && src->w && src->h) {
        size_t bytes = (size_t)src->w * src->h * elem;
        out->data = malloc(bytes);
        if (!out->data) { free(out); return NULL; }
        memcpy(out->data, src->data, bytes);
    }
    return out;
}

void flis_layer_capture_props(const flis_layer_t *layer,
                              flis_layer_props_t *out) {
    if (!layer || !out) return;
    out->blend_mode   = layer->blend_mode;
    out->opacity      = layer->opacity;
    out->visible      = layer->visible;
    out->locked       = layer->locked;
    out->has_tint     = layer->has_tint;
    out->tint         = layer->layer_tint;
    out->lmask_active = layer->lmask_active;
    out->position_x   = layer->position_x;
    out->position_y   = layer->position_y;
    out->layer_order  = layer->layer_order;
    g_strlcpy(out->name,
              layer->layer_name ? layer->layer_name : "",
              sizeof(out->name));
}

flis_layer_t *flis_layer_new(fits *fit, const gchar *name) {
    flis_layer_t *layer = g_new0(flis_layer_t, 1);
    if (!layer) return NULL;

    layer->fit          = fit;
    layer->layer_name   = given_name(name ? name : "Layer");
    layer->blend_mode   = FLIS_BLEND_NORMAL;
    layer->opacity      = 1.0f;
    layer->visible      = TRUE;
    layer->has_tint     = FALSE;
    layer->layer_tint   = (flis_tint_t){ 1.0, 1.0, 1.0 };
    layer->lmask_active = TRUE;
    /* item_id and layer_order must be set by the caller */
    return layer;
}

/* ── Retiring a layer's pixels ────────────────────────────────────────────
 * A layer's fits cannot be freed at the moment its layer is destroyed.  The
 * display's tile workers latch gfit once per job and fill from the fits they
 * latched, so the layer that was active a moment ago may still be under a
 * worker when flis_layer_remove() / flis_merge_down_layer() / flis_flatten_all()
 * drop it.  The pool has to be stopped before that memory goes back to the
 * allocator, and it cannot be stopped from here: all three run under the FLIS
 * stack writer lock, which may not take gui.cairo_mutex (rule 1 above), and
 * draining does exactly that.
 *
 * So the fits is RETIRED instead — detached, queued, and released from a main
 * thread idle that suppresses redraws, drains the pool, and only then frees.
 * The idle takes no stack lock and touches nothing the operation owns (a
 * retired fits is off the layer list and is not gfit), so it cannot deadlock
 * against the operation that queued it, whichever thread that ran on.
 *
 * Deferring costs no extra peak memory in the case that would matter: flatten
 * already holds every layer alive until it has built its result.
 *
 * Unlike layermask_free_deferred() above, being the main-loop owner is NOT a
 * licence to free inline here — the racing reader is a worker thread, not the
 * main loop, and the stack lock is held either way. */
static GMutex flis_retired_mutex;
static GSList *flis_retired_fits = NULL;

/* Take whatever has been retired so far and release it with the pool stopped.
 * Safe to call with an empty queue, and safe to call more than once — each
 * caller takes the whole batch or nothing, so a second one simply finds
 * nothing to do.  A fits that a script still reads (gfit_reader_lock()) stays in the
 * queue; returns TRUE if there is one. */
static gboolean flis_release_retired(void) {
    g_mutex_lock(&flis_retired_mutex);
    GSList *batch = flis_retired_fits;
    flis_retired_fits = NULL;
    g_mutex_unlock(&flis_retired_mutex);
    if (!batch) return FALSE;

    GSList *in_use = NULL;
    gui_iface.set_suppress_redraws(TRUE);
    gui_iface.drain_tile_workers();
    for (GSList *l = batch; l; l = l->next) {
        fits *fit = l->data;
        if (!g_rw_lock_writer_trylock(&fit->rwlock)) {
            in_use = g_slist_prepend(in_use, fit);
            continue;
        }
        g_rw_lock_writer_unlock(&fit->rwlock);   /* nobody can find it any more */
        clearfits(fit);
        free(fit);
    }
    gui_iface.set_suppress_redraws(FALSE);
    g_slist_free(batch);
    if (!in_use) return FALSE;
    g_mutex_lock(&flis_retired_mutex);
    flis_retired_fits = g_slist_concat(in_use, flis_retired_fits);
    g_mutex_unlock(&flis_retired_mutex);
    return TRUE;
}

static gboolean flis_retire_idle(gpointer unused) {
    (void)unused;
    if (flis_release_retired())
        g_timeout_add(100, flis_retire_idle, NULL);
    return G_SOURCE_REMOVE;
}

/* Shutdown flush.  Anything retired after the last idle ran would otherwise
 * still be queued when the process exits — bounded, but a leak.  Called from
 * main() once g_application_run() has returned, i.e. with the main loop gone,
 * so the idle that would normally do this can no longer fire.  The drain still
 * happens: the tile pool outlives the main loop, and joining it is how we know
 * nothing is reading the buffers we are about to free. */
void flis_flush_retired_fits(void) {
    flis_release_retired();
}

void flis_retire_fits(fits *f) {
    if (!f) return;
    /* Retiring what gfit still points at would leave the global dangling once
     * the idle ran.  Every caller retargets first, so this is a bug if it
     * happens; leak the buffer rather than hand out freed pixels. */
    if (f == (fits *)g_atomic_pointer_get(&gfit)) {
        siril_log_debug("BUG: refusing to retire the fits gfit points at; leaking it\n");
        return;
    }
    /* No display registered — CLI, or a unit test — means no tile pool to
     * race and no main loop to run the idle on, so free it here.  This tests
     * gui_registered rather than com.headless deliberately: com.headless says
     * which binary is running, not whether anything is rendering. */
    if (!gui_iface.gui_registered) {
        clearfits(f);
        free(f);
        return;
    }
    g_mutex_lock(&flis_retired_mutex);
    flis_retired_fits = g_slist_prepend(flis_retired_fits, f);
    g_mutex_unlock(&flis_retired_mutex);
    g_idle_add(flis_retire_idle, NULL);
}

void flis_layer_free(flis_layer_t *layer) {
    if (!layer) return;
    if (layer->fit) {
        flis_retire_fits(layer->fit);
        layer->fit = NULL;
    }
    layermask_free(layer->lmask);
    g_free(layer->layer_name);
    g_free(layer->created);
    g_free(layer->modified);
    g_free(layer->unknown_metadata);
    g_free(layer);
}

void flis_free_layers(single *uniq) {
    if (!uniq) return;
    kept_free(uniq->flis_kept);
    uniq->flis_kept = NULL;
    /* Detach gfit before the stack goes.  Every OTHER path that frees a layer
     * — flis_layer_remove, flis_merge_down_layer, flis_flatten — retargets
     * gfit at a surviving layer first, which is the contract flis_retire_fits
     * enforces.  Here there is no survivor to retarget to, so the caller
     * cannot honour it and retiring the active layer's fits would hit the
     * guard and leak the buffer instead.  NULL is the honest answer; the
     * caller installs a valid gfit before anything dereferences it again
     * (load_flis repoints via uniq_set_active_layer once the new stack is in
     * place; reset_current_single keeps gfit out of this).
     *
     * Atomic for the same reason as the store in uniq_set_active_layer: gfit
     * is read off other threads.  It is not a synchronisation point — callers
     * that free pixels under a live display drain the tile pool around this,
     * and flis_retire_fits defers the free itself. */
    for (GSList *l = uniq->layers; l; l = l->next) {
        if (((flis_layer_t *)l->data)->fit == (fits *)g_atomic_pointer_get(&gfit)) {
            g_atomic_pointer_set(&gfit, NULL);
            break;
        }
    }
    g_slist_free_full(uniq->layers, (GDestroyNotify)flis_layer_free);
    uniq->layers = NULL;
    uniq->fit    = NULL;
    uniq->chans  = 0;
    uniq->active_layer = 0;
    flis_free_groups(uniq);
}

void uniq_set_active_layer(single *uniq, gint index) {
    flis_layer_t *layer = (flis_layer_t *)g_slist_nth_data(uniq->layers, index);
    g_return_if_fail(layer != NULL && layer->fit != NULL);
    const int old_chans = uniq->chans;
    gboolean changed = (gfit != layer->fit);
    uniq->active_layer = index;
    uniq->fit   = layer->fit;
    uniq->chans = (layer->fit->naxes[2] > 0) ? (int)layer->fit->naxes[2] : 1;
    /* Atomic store, because gfit is read off this thread: the display's tile
     * workers latch it once per job (materialise_worker) and then lock and
     * fill the fits they latched.  A retarget racing that is harmless to them
     * — they finish against the layer they picked up, which stays alive in the
     * layer list — but the store itself should be well defined rather than a
     * torn read waiting to happen.
     *
     * Deliberately NO pool drain here: this runs inside worker hooks holding
     * the FLIS stack writer lock, which may not take gui.cairo_mutex (rule 1
     * below, and generic_layer_worker in core/processing.c), and draining does
     * exactly that.  What needs the pool stopped is FREEING a layer's fits,
     * not repointing gfit at a different one. */
    g_atomic_pointer_set(&gfit, layer->fit);
    /* Single layer-change chokepoint: every GUI state keyed to the
     * active layer is reconciled by ONE asynchronous callback, whatever
     * path performed the switch (user, load, worker hook).  Async by
     * contract — callers may hold the FLIS stack writer lock.
     *
     * The pointer test alone is not the whole of "which image is gfit":
     * flatten and merge-down composite mono layers into an RGB result
     * IN PLACE (flis_layer_install_render keeps pointer identity), so a
     * document can go mono -> colour without gfit ever moving.  Nothing
     * then re-ran the reconciler, and action sensitivity — which asks
     * isrgb(gfit) — went on describing the mono image: Saturation,
     * Remove Green Noise and the colour-calibration tools stayed greyed
     * out on a colour result until some unrelated event refreshed them. */
    if (changed || uniq->chans != old_chans)
        gui_iface.on_active_layer_changed();
}

/* User-driven active-layer switch (panel row click, flis_active_layer
 * command).  Unlike the bare uniq_set_active_layer, this keeps a live
 * preview coherent across the retarget: the preview's full-image backup
 * belongs to the OUTGOING gfit, and restoring it into a different layer
 * later would write another layer's pixels (junk for a smaller backup,
 * heap overflow for a larger one).  Revert the preview on the outgoing
 * layer while the backup still matches, then re-arm it on the incoming
 * one.  The ROI needs nothing: it is a canvas-space rectangle,
 * re-translated to whichever layer is active each time it is used.
 *
 * NOT for use inside worker hooks: the preview revert takes gfit's
 * rwlock, which is forbidden under the FLIS stack lock (see the lock
 * rules at the top of this file).  Hook-driven switches (merge, flatten,
 * remove) rely on copy_backup_to_gfit's dimension guard instead.
 * All gui_iface members are stubbed headless, so scripts are safe. */
/* ---- Coordinate-model helpers (see the block comment in the header) -- */

void flis_active_layer_offset(gint *ox, gint *oy) {
    *ox = 0;
    *oy = 0;
    if (!is_current_image_flis()) return;
    flis_layer_t *act = flis_active_layer();
    if (act) {
        *ox = act->position_x;
        *oy = act->position_y;
    }
}

gboolean flis_display_to_active_layer_pt(pointi disp, pointi *out) {
    gint ox, oy;
    flis_active_layer_offset(&ox, &oy);
    pointi local = { disp.x - ox, disp.y - oy };
    if (out) *out = local;
    if (!gfit) return FALSE;
    return local.x >= 0 && local.y >= 0
        && local.x < (gint)gfit->rx && local.y < (gint)gfit->ry;
}

gboolean flis_display_to_active_layer_rect(const rectangle *disp,
                                           rectangle *out,
                                           gboolean partial) {
    if (!disp || !gfit) return FALSE;
    gint ox, oy;
    flis_active_layer_offset(&ox, &oy);
    rectangle local = { disp->x - ox, disp->y - oy, disp->w, disp->h };
    if (partial) {
        gint x0 = MAX(0, local.x);
        gint y0 = MAX(0, local.y);
        gint x1 = MIN((gint)gfit->rx, local.x + local.w);
        gint y1 = MIN((gint)gfit->ry, local.y + local.h);
        if (x0 >= x1 || y0 >= y1) return FALSE;
        local.x = x0;
        local.y = y0;
        local.w = x1 - x0;
        local.h = y1 - y0;
        if (out) *out = local;
        return TRUE;
    }
    if (out) *out = local;
    return local.x >= 0 && local.y >= 0
        && local.x + local.w <= (gint)gfit->rx
        && local.y + local.h <= (gint)gfit->ry;
}

flis_selection_part flis_area_on_active_layer(const rectangle *canvas_area, rectangle *area) {
    const rectangle sel = *canvas_area;
    *area = (rectangle){ 0, 0, (int)gfit->rx, (int)gfit->ry };
    if (sel.w <= 0 || sel.h <= 0)
        return SELECTION_NONE;
    if (!is_current_image_flis()) {
        if (!area_is_in_image(&sel, gfit)) {
            siril_log_error(_("The selection is not entirely inside the image or layer\n"));
            return SELECTION_OFF_LAYER;
        }
        *area = sel;
        return SELECTION_ON_LAYER;
    }
    if (!flis_display_to_active_layer_rect(&sel, area, TRUE)) {
        siril_log_error(_("The selection does not cover any part of the active layer\n"));
        return SELECTION_OFF_LAYER;
    }
    if (area->w != sel.w || area->h != sel.h)
        siril_log_message(_("Only a part of the selection is on the active layer, using this part: "
                            "%d %d %d %d in coordinates of the layer\n"),
                          area->x, area->y, area->w, area->h);
    return SELECTION_ON_LAYER;
}

flis_selection_part flis_selection_on_active_layer(rectangle *area) {
    return flis_area_on_active_layer(&com.selection, area);
}

gboolean flis_active_layer_to_canvas_rect(const rectangle *layer_area, rectangle *canvas) {
    const rectangle local = *layer_area;   /* @canvas can be the same */
    gint ox, oy;
    flis_active_layer_offset(&ox, &oy);
    if (!flis_visible_part(local.x + ox, local.y + oy, local.w, local.h, canvas)) {
        siril_log_error(_("No part of this area of the layer is on the canvas, it cannot be selected\n"));
        return FALSE;
    }
    if (canvas->w != local.w || canvas->h != local.h)
        siril_log_warning(_("Only a part of this area of the layer is on the canvas, selecting that part\n"));
    return TRUE;
}

void flis_warn_hidden_part(void) {
    const rectangle s = com.selection;
    if (s.w <= 0 || s.h <= 0 || !is_current_image_flis())
        return;
    gint ox, oy;
    flis_active_layer_offset(&ox, &oy);
    const gint cw = (gint)flis_canvas_rx(), ch = (gint)flis_canvas_ry();
    if ((s.x <= 0 && ox < 0) || (s.y <= 0 && oy < 0)
            || (s.x + s.w >= cw && ox + (gint)gfit->rx > cw)
            || (s.y + s.h >= ch && oy + (gint)gfit->ry > ch))
        siril_log_warning(_("The active layer goes on beyond the canvas: its part outside the canvas "
                            "is not in the selection and is left out\n"));
}

gboolean flis_visible_part(gint x, gint y, gint w, gint h, rectangle *area) {
    const gint x0 = MAX(0, x), y0 = MAX(0, y);
    const gint x1 = MIN((gint)flis_canvas_rx(), x + w);
    const gint y1 = MIN((gint)flis_canvas_ry(), y + h);
    if (x0 >= x1 || y0 >= y1)
        return FALSE;
    *area = (rectangle){ x0, y0, x1 - x0, y1 - y0 };
    return TRUE;
}

void flis_active_layer_on_canvas(rectangle *area) {
    gint ox, oy;
    flis_active_layer_offset(&ox, &oy);
    if (!flis_visible_part(ox, oy, (gint)gfit->rx, (gint)gfit->ry, area))
        *area = (rectangle){ 0, 0, (gint)flis_canvas_rx(), (gint)flis_canvas_ry() };
}

/* Raised for the duration of a user-driven active-layer switch (below).
 * The generic_image_worker swap point re-checks its target identity under
 * gfit's writer lock before installing a result; that alone still leaves a
 * hole between the preview restore and the gfit repoint here, during which
 * gfit == the job's fits again.  The worker also refuses to swap while this
 * flag is up, closing that window: any job completing mid-switch is
 * discarded, which is the desired outcome for a layer the user is leaving.
 * Worker-hook and replay switches call uniq_set_active_layer directly and
 * hold the processing slot, so no generic worker can race those. */
static gint gfit_retarget_in_progress = 0;

gboolean flis_gfit_retarget_in_progress(void) {
    return g_atomic_int_get(&gfit_retarget_in_progress) != 0;
}

const char *flis_layer_change_refused(void) {
    if (gui_iface.is_dialog_open())
        return _("Cannot change the selected layer while a processing dialog is open");
    /* a step of the active layer is being edited: before its dialog opens, or while
     * its end waits for the thread */
    if (processing_is_used_by_another() || (nde_amend_preview_active() && !nde_edit_at_active()))
        return _("Cannot change the selected layer while an operation is in progress");
    return NULL;
}

const char *flis_switch_active_layer_gui(gint index) {
    if (!com.uniq) return NULL;
    const char *refused = flis_layer_change_refused();
    if (refused) return refused;
    /* nothing may start before it is done; a script that has claimed the thread
     * has it already */
    const gboolean own = processing_is_used_by(processing_origin());
    if (!own && !reserve_thread())
        return _("Cannot change the selected layer while an operation is in progress");
    g_atomic_int_set(&gfit_retarget_in_progress, 1);
    gui_iface.preview_op_begin();
    uniq_set_active_layer(com.uniq, index);
    gui_iface.preview_op_end(TRUE);
    g_atomic_int_set(&gfit_retarget_in_progress, 0);
    if (!own) unreserve_thread();
    return NULL;
}

/* ===================================================================== */
/* Public API — save_flis / load_flis                                    */
/* ===================================================================== */

/*
 * Comparator for g_slist_sort / g_slist_insert_sorted.
 * Sorts flis_layer_t* entries ascending by layer_order.
 * Used by both save_flis (for consistent HDU layout) and load_flis
 * (to maintain the sorted invariant of com.uniq->layers).
 */
static gint layer_order_cmp(gconstpointer a, gconstpointer b) {
    const flis_layer_t *la = (const flis_layer_t *)a;
    const flis_layer_t *lb = (const flis_layer_t *)b;
    return la->layer_order - lb->layer_order;
}

/* =====================================================================
 * FLIS_HIST — NDE provenance table
 * ===================================================================== */

/* Column count WRITTEN.  The table grows by appending, and the reader resolves
 * columns BY NAME — so a file written before a column existed must still load,
 * and every column past the v1 set is looked up optionally.  We also keep
 * writing an (always empty) MASKREF, which the pin list superseded, so that an
 * older build still finds every column it expects.  FLISHVER says how many
 * there are; a build meeting a higher one reads it best-effort and says so.
 *
 * A v3 file read by a v2 build sees TARGET and no OUTPUTS, so a multi-output
 * record degrades to its primary output — the same graceful degradation
 * INPUTS already relies on. */
#define FLIS_HIST_NCOLS 15
#define FLIS_HIST_NCOLS_V1 12   /* what a version-1 table has */
#define FLIS_HIST_VER 4         /* 1 = the original 12 columns; 2 = + INPUTS;
                                 * 3 = + OUTPUTS; 4 = + CARDS */

/*
 * Write the FLIS_HIST binary table from a history snapshot.  Appended after
 * the data HDUs and located by EXTNAME on load, so it never disturbs the
 * FLIS_META hdu_index arithmetic.  String columns are fixed-width ASCII
 * sized to the longest value in this save (min 1 — cfitsio rejects 0A), or
 * variable-length if that is too long, as every row takes the width of the
 * longest: a recorded PSF or colour profile can take hundreds of kilobytes. These are columns of bytes, as cfitsio refuses to read or write
 * strings longer than 28799 characters in any kind of ASCII column.
 */
#define FLIS_HIST_MAX_FIXED 4096
#define FLIS_HIST_MAX_CELL (256L * 1024 * 1024)

static void hist_str_format(char *format, size_t size, size_t width) {
    if (width > FLIS_HIST_MAX_FIXED)
        g_strlcpy(format, "1PB", size);
    else g_snprintf(format, size, "%zuA", width);
}

static void hist_write_str_cell(fitsfile *fptr, int col, long row, const char *format,
                                char *value, int *status) {
    if (strcmp(format, "1PB"))
        fits_write_col(fptr, TSTRING, col, row, 1, 1, &value, status);
    else if (*value)
        fits_write_col(fptr, TBYTE, col, row, 1, strlen(value), value, status);
}

/* What the HISTORY cards of a step are.  Unknown in tables of older versions: then all
 * steps come after the other cards, with their summaries. */
static gchar *cards_to_cell(const nde_record *rec) {
    GString *kv = nde_kv_start();
    if (rec->cards_before != G_MAXUINT)
        nde_kv_add_int(kv, "before", rec->cards_before);
    if (rec->cards && g_strcmp0(rec->cards, rec->summary))
        nde_kv_add_str(kv, "text", rec->cards);
    return nde_kv_end(kv);
}

static void cards_from_cell(nde_record *rec, const gchar *cell) {
    GHashTable *kv = nde_kv_parse(cell);
    gint64 before;
    if (nde_kv_get_int(kv, "before", &before) && before >= 0)
        rec->cards_before = MIN(before, G_MAXUINT);
    rec->cards = g_strdup(nde_kv_get_str(kv, "text"));
    g_hash_table_unref(kv);
}

/* @flis: the name that the file will have */
static int write_flis_hist_hdu(fitsfile *fptr, GPtrArray *records, gint64 next_id, const char *flis) {
    int status = 0;
    GPtrArray *params = g_ptr_array_new_with_free_func(g_free);
    size_t w_op = 1, w_par = 1, w_sum = 1, w_ts = 1, w_impl = 1, w_mref = 1,
           w_in = 1, w_out = 1, w_card = 1;
    GPtrArray *cards = g_ptr_array_new_with_free_func(g_free);
    for (guint i = 0; i < records->len; i++) {
        nde_record *rec = g_ptr_array_index(records, i);
        if (rec->op_id)     w_op   = MAX(w_op,   strlen(rec->op_id));
        gchar *par = nde_operand_to_file(rec->params, flis);
        g_ptr_array_add(params, par);
        if (par)            w_par  = MAX(w_par,  strlen(par));
        if (rec->summary)   w_sum  = MAX(w_sum,  strlen(rec->summary));
        if (rec->timestamp) w_ts   = MAX(w_ts,   strlen(rec->timestamp));
        if (rec->impl)      w_impl = MAX(w_impl, strlen(rec->impl));
        if (rec->mask_ref)  w_mref = MAX(w_mref, strlen(rec->mask_ref));
        g_ptr_array_add(cards, cards_to_cell(rec));
        w_card = MAX(w_card, strlen(cards->pdata[i]));
        gchar *pins = nde_pins_serialize(rec->inputs);
        if (pins) w_in = MAX(w_in, strlen(pins));
        g_free(pins);
        gchar *outs = nde_pins_serialize(rec->outputs);
        if (outs) w_out = MAX(w_out, strlen(outs));
        g_free(outs);
    }
    char f_op[24], f_par[24], f_sum[24], f_ts[24], f_impl[24], f_mref[24],
         f_in[24], f_out[24], f_card[24];
    hist_str_format(f_op, sizeof(f_op), w_op);
    hist_str_format(f_par, sizeof(f_par), w_par);
    hist_str_format(f_sum, sizeof(f_sum), w_sum);
    hist_str_format(f_ts, sizeof(f_ts), w_ts);
    hist_str_format(f_impl, sizeof(f_impl), w_impl);
    hist_str_format(f_mref, sizeof(f_mref), w_mref);
    hist_str_format(f_in, sizeof(f_in), w_in);
    hist_str_format(f_out, sizeof(f_out), w_out);
    hist_str_format(f_card, sizeof(f_card), w_card);

    const char *names[FLIS_HIST_NCOLS] = {
        "RECORD_ID", "OP_ID", "OP_VER", "SCOPE", "TARGET", "TIER",
        "MASKACT", "PARAMS", "SUMMARY", "TSTAMP", "IMPL", "MASKREF", "INPUTS",
        "OUTPUTS", "CARDS"
    };
    const char *fmts[FLIS_HIST_NCOLS] = {
        "1K", f_op, "1J", "1J", "1J", "1J",
        "1L", f_par, f_sum, f_ts, f_impl, f_mref, f_in, f_out,
        f_card
    };

    if (fits_create_tbl(fptr, BINARY_TBL, records->len, FLIS_HIST_NCOLS,
                        (char **)names, (char **)fmts, NULL, "FLIS_HIST", &status)) {
        report_fits_error(status);
        g_ptr_array_unref(params);
        g_ptr_array_unref(cards);
        return 1;
    }
    int hver = FLIS_HIST_VER;
    LONGLONG seq = next_id;
    fits_write_key(fptr, TINT,      "FLISHVER", &hver, "FLIS_HIST format version", &status);
    fits_write_key(fptr, TLONGLONG, "FLISHSEQ", &seq,  "Next NDE record id",       &status);
    /* to find out if a part is missing; the second is known at the end */
    int nb_rows = records->len, nb_hdus = 0;
    fits_write_key(fptr, TINT, "FLISHROW", &nb_rows, "Number of records",             &status);
    fits_write_key(fptr, TINT, "FLISHEXT", &nb_hdus, "Number of HDUs with its states", &status);

    for (guint i = 0; i < records->len; i++) {
        nde_record *rec = g_ptr_array_index(records, i);
        long row = i + 1;
        LONGLONG rid = rec->record_id;
        int ver  = rec->op_version;
        int scp  = rec->scope;
        int tgt  = rec->target_item_id;
        int tier = rec->tier;
        int act  = rec->mask_active ? 1 : 0;
        char *s_op   = rec->op_id     ? rec->op_id     : (char *)"";
        char *s_par  = params->pdata[i] ? params->pdata[i] : (char *)"";
        char *s_sum  = rec->summary   ? rec->summary   : (char *)"";
        char *s_ts   = rec->timestamp ? rec->timestamp : (char *)"";
        char *s_impl = rec->impl      ? rec->impl      : (char *)"";
        char *s_mref = rec->mask_ref  ? rec->mask_ref  : (char *)"";
        fits_write_col(fptr, TLONGLONG, 1,  row, 1, 1, &rid,    &status);
        hist_write_str_cell(fptr, 2, row, f_op, s_op, &status);
        fits_write_col(fptr, TINT,      3,  row, 1, 1, &ver,    &status);
        fits_write_col(fptr, TINT,      4,  row, 1, 1, &scp,    &status);
        fits_write_col(fptr, TINT,      5,  row, 1, 1, &tgt,    &status);
        fits_write_col(fptr, TINT,      6,  row, 1, 1, &tier,   &status);
        fits_write_col(fptr, TLOGICAL,  7,  row, 1, 1, &act,    &status);
        hist_write_str_cell(fptr, 8, row, f_par, s_par, &status);
        hist_write_str_cell(fptr, 9, row, f_sum, s_sum, &status);
        hist_write_str_cell(fptr, 10, row, f_ts, s_ts, &status);
        hist_write_str_cell(fptr, 11, row, f_impl, s_impl, &status);
        hist_write_str_cell(fptr, 12, row, f_mref, s_mref, &status);
        gchar *pins = nde_pins_serialize(rec->inputs);
        char *s_in = pins ? pins : (char *)"";
        hist_write_str_cell(fptr, 13, row, f_in, s_in, &status);
        g_free(pins);
        /* Empty for the ~95% of records that write their target and nothing
         * else: an output list is only written down when it says something
         * TARGET does not (nde_history.h). */
        gchar *outs = nde_pins_serialize(rec->outputs);
        char *s_out = outs ? outs : (char *)"";
        hist_write_str_cell(fptr, 14, row, f_out, s_out, &status);
        g_free(outs);
        hist_write_str_cell(fptr, 15, row, f_card, cards->pdata[i], &status);
    }
    g_ptr_array_unref(params);
    g_ptr_array_unref(cards);
    if (status) { report_fits_error(status); return 1; }
    return 0;
}

/* ===================================================================== */
/* NDE_BASE — baseline pixel checkpoints                                  */
/*                                                                       */
/* One image HDU per baseline, EXTNAME='NDE_BASE', FLIS_ID=<item_id>.    */
/* Written after FLIS_HIST, only for item_ids that have live records.    */
/* Persisted LOSSLESSLY regardless of the user's compression preference:  */
/* float baselines would poison every replay if quantised.               */
/* ===================================================================== */

/* Switch @fptr to lossless GZIP tile compression with float quantisation
 * disabled, so subsequently created image HDUs round-trip bit-exactly. */
static int nde_base_set_lossless(fitsfile *fptr) {
    int status = 0;
    if (fits_set_compression_type(fptr, GZIP_1, &status)) {
        report_fits_error(status);
        return 1;
    }
    status = 0;
    /* qlevel 0.0 disables quantisation → lossless float compression. */
    if (fits_set_quantize_level(fptr, 0.0f, &status)) {
        report_fits_error(status);
        return 1;
    }
    return 0;
}

/* Restore @fptr's compression state to the user's preference after the
 * lossless writes: other HDUs follow. */
static void nde_base_restore_compression(fitsfile *fptr) {
    if (com.pref.comp.fits_enabled) {
        fits tmp_f = { .fptr = fptr };
        siril_fits_compress(&tmp_f);
    } else {
        int status = 0;
        fits_set_compression_type(fptr, NOCOMPRESS, &status);
    }
}

/* A checkpoint's BITPIX describes the buffer it was written from, not the
 * depth its content really has: mask_to_fits widens an 8-bit mask into WORDs,
 * and fits_to_mask reads orig_bitpix to decide what to rebuild.  The FITS
 * reader can only infer orig_bitpix from BITPIX, so an 8-bit mask would come
 * back as a 16-bit one.  Record it explicitly; absent on older files, where
 * the inferred value is the best available answer. */
static void write_orig_bitpix_key(fitsfile *fptr, const fits *f, int *status) {
    if (f->orig_bitpix == f->bitpix)
        return;         /* derivable — no need to spend a keyword */
    int obp = f->orig_bitpix;
    fits_write_key(fptr, TINT, "FLIS_OBPX", &obp, "Original bit depth of the content", status);
}

/* Write the pixels of a state as they are: the values of an 8-bit image would
 * otherwise be scaled to 16 bits because of its orig_bitpix, and those of an
 * 8-bit mask, which already are, a second time. */
static int save_nde_pixels(fitsfile *fptr, fits *f) {
    fitsfile *saved_fptr = f->fptr;
    int saved_obp = f->orig_bitpix;
    f->fptr = fptr;
    f->orig_bitpix = f->bitpix;
    f->pixelkey = f->keywords.pixel_size_x > 0.;    /* what the binning changed */
    /* a stored state is not the image after all the steps */
    header_exclude_undo_labels(TRUE);
    int ret = save_opened_fits(f);
    header_exclude_undo_labels(FALSE);
    f->fptr = saved_fptr;
    f->orig_bitpix = saved_obp;
    return ret;
}

/* Restore what write_orig_bitpix_key stored, leaving @f alone when absent. */
static void read_orig_bitpix_key(fitsfile *fptr, fits *f) {
    int obp = 0, status = 0;
    fits_read_key(fptr, TINT, "FLIS_OBPX", &obp, NULL, &status);
    if (!status)
        f->orig_bitpix = obp;
}

/* Whether the state @f in the current HDU was saved with its keywords: then one
 * that is absent does not exist, and nde_seed_keywords() must not invent it. */
static void read_state_keywords(fitsfile *fptr, fits *f) {
    int binning = 0, status = 0;
    if (fits_read_key(fptr, TINT, "XBINNING", &binning, NULL, &status) || binning <= 0)
        f->keywords.binning_x = f->keywords.binning_y = 0;
}

/* Files written before the states kept them have none of these keywords: the
 * ones of the layer are the best available answer. */
static void nde_seed_keywords(fits *f, gint item_id) {
    const flis_layer_t *lay = flis_layer_get_by_id(item_id);
    if (nde_keywords_known(f) || !lay || !lay->fit)
        return;
    nde_keywords keys;
    nde_keywords_get(&keys, lay->fit);
    nde_keywords_set(&keys, f);
}

/* Write @f as one NDE_BASE image HDU tagged with @item_id.  @f must carry a
 * valid pixel buffer.  Compression is assumed already set to lossless. */
/* @pos_x/@pos_y (when @has_pos) are the layer's position at baseline time —
 * the other half of a layer's replay value (nde_checkpoint.h).  Absent for a
 * plain image and for files written before geometry replay existed. */
static int write_nde_base_hdu(fitsfile *fptr, fits *f, gint item_id,
                              gboolean has_pos, gint pos_x, gint pos_y) {
    int status = 0;
    f->naxes[0] = f->rx;
    f->naxes[1] = f->ry;
    if (fits_create_img(fptr, f->bitpix, f->naxis, f->naxes, &status)) {
        report_fits_error(status);
        return 1;
    }
    if (f->bitpix == USHORT_IMG) {
        double bzero = 32768.0, bscale = 1.0;
        fits_write_key(fptr, TDOUBLE, "BZERO",  &bzero,  "Unsigned 16-bit offset", &status);
        fits_write_key(fptr, TDOUBLE, "BSCALE", &bscale, "Scale factor",           &status);
        status = 0;
    }

    if (save_nde_pixels(fptr, f)) return 1;

    int id = item_id;
    fits_write_key(fptr, TINT,    "FLIS_ID",   &id,           "FLIS item ID",   &status);
    if (has_pos) {
        int px = pos_x, py = pos_y;
        fits_write_key(fptr, TINT, "FLIS_POSX", &px, "Layer X at baseline", &status);
        fits_write_key(fptr, TINT, "FLIS_POSY", &py, "Layer Y at baseline", &status);
    }
    write_orig_bitpix_key(fptr, f, &status);
    fits_write_key(fptr, TSTRING, "FLIS_TYPE", (void *)"NDE_BASE", "FLIS HDU type", &status);
    fits_write_key(fptr, TSTRING, "EXTNAME",   (void *)"NDE_BASE",  "Extension name", &status);
    if (status) { report_fits_error(status); return 1; }
    return 0;
}

/* A state that the history needs could not be written to the swap folder, or
 * not be read back.  A file without it has a history that nobody can edit any
 * more, so it must not replace one that is complete. */
static void log_state_help(void) {
    siril_log_message(_("Make space or choose another swap folder, open the file again and repeat the last steps. "
                        "The image without its layers and history can still be saved as FITS, "
                        "and single layers can be exported.\n"));
}

static void log_state_missing(gint item_id) {
    const flis_layer_t *lay = flis_layer_get_by_id(item_id);
    siril_log_error(_("FLIS: a stored state of '%s', which its history needs, is not available: "
                      "there was no space in the swap folder, or it cannot be read\n"),
                    lay && lay->layer_name ? lay->layer_name : _("a former layer"));
    log_state_help();
}

/* Write one NDE_BASE HDU per DISTINCT item_id present in @records, pulling
 * each baseline from the in-session checkpoint store.  Only item_ids with a
 * live record are persisted (the saver-side of the "live records only" gate).
 * The lossless compression settings are applied here and restored after, so
 * baselines round-trip bit-exactly whatever the user's compression pref. */
static int write_nde_base_hdus(fitsfile *fptr, GPtrArray *records) {
    int failures = 0;
    /* Every item the history mentions, at either end of any of its edges.
     * Neither direction is redundant.  A layer merged away without ever having
     * been edited has no records of its own, only a baseline and an edge to the
     * composite that consumed it, and dropping that baseline on save would make
     * the merge unreplayable after a round-trip (nde_composite.h).  A SECONDARY
     * output is the mirror case: it is written by a record that TARGETS another
     * item, so if it was never separately edited nothing else here names it. */
    GPtrArray *ids = g_ptr_array_new();
    for (guint i = 0; i < records->len; i++) {
        nde_record *rec = g_ptr_array_index(records, i);
        g_ptr_array_add(ids, GINT_TO_POINTER(rec->target_item_id));
        for (guint p = 0; rec->inputs && p < rec->inputs->len; p++) {
            const nde_pin *pin = g_ptr_array_index(rec->inputs, p);
            g_ptr_array_add(ids, GINT_TO_POINTER(pin->item_id));
        }
        for (guint p = 0; p < nde_record_output_count(rec); p++) {
            const nde_pin *pin = nde_record_output(rec, p);
            if (pin)
                g_ptr_array_add(ids, GINT_TO_POINTER(pin->item_id));
        }
    }
    GHashTable *seen = g_hash_table_new(g_direct_hash, g_direct_equal);
    gboolean wrote_any = FALSE;
    for (guint i = 0; i < ids->len; i++) {
        gint id = GPOINTER_TO_INT(g_ptr_array_index(ids, i));
        if (g_hash_table_contains(seen, GINT_TO_POINTER(id)))
            continue;
        g_hash_table_add(seen, GINT_TO_POINTER(id));
        nde_state *base = nde_checkpoint_baseline_get(id);
        if (!base) {
            /* never had one: the chain is not replayable, and never was */
            if (!nde_checkpoint_baseline_exists(id) && !nde_checkpoint_baseline_lost(id))
                continue;
            log_state_missing(id);
            failures++;
            break;
        }
        if (!wrote_any) {
            if (nde_base_set_lossless(fptr)) {
                nde_state_free(base);
                failures++;
                break;
            }
            wrote_any = TRUE;
        }
        if (write_nde_base_hdu(fptr, base->pix, id, base->has_pos,
                               base->pos_x, base->pos_y)) {
            siril_log_error(_("FLIS: failed to write NDE baseline for item %d\n"), id);
            failures++;
        }
        nde_state_free(base);
    }
    if (wrote_any)
        nde_base_restore_compression(fptr);
    g_hash_table_destroy(seen);
    g_ptr_array_free(ids, TRUE);
    return failures;
}

/* ===================================================================== */
/* NDE_CKPT — barrier output checkpoints                                  */
/*                                                                       */
/* One image HDU per LIVE barrier record that has an in-session output   */
/* checkpoint, EXTNAME='NDE_CKPT', RECORD_ID=<record_id>, FLIS_ID=<item>.*/
/* Written after NDE_BASE, LOSSLESSLY via the SAME force-GZIP/quantize-0 */
/* wrapper NDE_BASE uses (shared, not copied) — a float checkpoint would */
/* poison the tail replay if quantised.  A barrier is Tier B, Tier C, or */
/* Tier A with a mask that was not kept.                                 */
/* ===================================================================== */

/* Write @f as one NDE_CKPT image HDU tagged with @record_id / @item_id.  @f
 * must carry a valid pixel buffer.  Compression is assumed already lossless. */
static int write_nde_ckpt_hdu(fitsfile *fptr, const char *type, const nde_state *st,
                              gint64 record_id, gint item_id, guint64 mask_state) {
    fits *f = st->pix;
    int status = 0;
    f->naxes[0] = f->rx;
    f->naxes[1] = f->ry;
    if (fits_create_img(fptr, f->bitpix, f->naxis, f->naxes, &status)) {
        report_fits_error(status);
        return 1;
    }
    if (f->bitpix == USHORT_IMG) {
        double bzero = 32768.0, bscale = 1.0;
        fits_write_key(fptr, TDOUBLE, "BZERO",  &bzero,  "Unsigned 16-bit offset", &status);
        fits_write_key(fptr, TDOUBLE, "BSCALE", &bscale, "Scale factor",           &status);
        status = 0;
    }

    if (save_nde_pixels(fptr, f)) return 1;

    LONGLONG rid = record_id;
    int id = item_id;
    fits_write_key(fptr, TLONGLONG, "RECORD_ID", &rid, "NDE record ID",  &status);
    fits_write_key(fptr, TINT,      "FLIS_ID",   &id,  "FLIS item ID",   &status);
    if (st->has_pos) {   /* the restart point's layer position */
        int px = st->pos_x, py = st->pos_y;
        fits_write_key(fptr, TINT, "FLIS_POSX", &px, "Layer X at checkpoint", &status);
        fits_write_key(fptr, TINT, "FLIS_POSY", &py, "Layer Y at checkpoint", &status);
    }
    write_orig_bitpix_key(fptr, f, &status);
    if (mask_state) {
        char val[17];
        g_snprintf(val, sizeof val, "%016" G_GINT64_MODIFIER "x", mask_state);
        fits_write_key(fptr, TSTRING, "MASKSTAT", val, "Checksum of the mask", &status);
    }
    fits_write_key(fptr, TSTRING,   "FLIS_TYPE", (void *)type, "FLIS HDU type", &status);
    fits_write_key(fptr, TSTRING,   "EXTNAME",   (void *)type, "Extension name", &status);
    if (status) { report_fits_error(status); return 1; }
    return 0;
}

/* Write one NDE_CKPT HDU per LIVE record in @records that HAS an in-session
 * output checkpoint, pulling each from the checkpoint store.  (Files of older
 * versions also have the masks of steps here, see nde_masks_adopt_legacy.)
 * Shares NDE_BASE's lossless compression wrapper so checkpoints round-trip
 * bit-exactly whatever the user's compression pref; restored after.  Records
 * without a checkpoint (older, deleted, truncated) produce no HDU. */
static int write_nde_ckpt_hdus(fitsfile *fptr, GPtrArray *records) {
    int failures = 0;
    gboolean wrote_any = FALSE;
    for (guint i = 0; i < records->len; i++) {
        nde_record *rec = g_ptr_array_index(records, i);
        /* nde_checkpoint_output_get() finds masks too, which are written by
         * write_nde_mask_hdus() */
        if (!nde_checkpoint_output_exists(rec->record_id) &&
            !nde_checkpoint_output_lost(rec->record_id))
            continue;
        nde_state *ck = nde_checkpoint_output_lost(rec->record_id) ? NULL :
                nde_checkpoint_output_get(rec->record_id);
        if (!ck) {
            log_state_missing(rec->target_item_id);
            failures++;
            break;
        }
        if (!wrote_any) {
            if (nde_base_set_lossless(fptr)) {
                nde_state_free(ck);
                failures++;
                break;
            }
            wrote_any = TRUE;
        }
        if (write_nde_ckpt_hdu(fptr, "NDE_CKPT", ck, rec->record_id, rec->target_item_id, 0)) {
            siril_log_error(_("FLIS: failed to write NDE checkpoint for record %" G_GINT64_FORMAT "\n"),
                            rec->record_id);
            failures++;
        }
        nde_state_free(ck);
    }
    if (wrote_any)
        nde_base_restore_compression(fptr);
    return failures;
}

/* NDE_MASK — the masks that steps of the history ran through, one HDU for each
 * content, like NDE_CKPT with its checksum in MASKSTAT (nde_mask_state_store).
 * One that is gone fails the save, as for the other states, unless the file of
 * an older version already did not have it for sure (nde_masks_adopt_legacy). */
static int write_nde_mask_hdus(fitsfile *fptr, GPtrArray *records) {
    int failures = 0;
    gboolean lossless = FALSE;
    GHashTable *seen = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
    for (guint i = 0; i < records->len; i++) {
        const nde_record *rec = g_ptr_array_index(records, i);
        for (guint p = 0; rec->inputs && p < rec->inputs->len; p++) {
            const nde_pin *pin = g_ptr_array_index(rec->inputs, p);
            if (!pin->state)
                continue;
            gchar *key = g_strdup_printf("%d %" G_GINT64_FORMAT " %" G_GUINT64_FORMAT,
                                         pin->item_id, pin->record_id, pin->state);
            if (!g_hash_table_add(seen, g_strdup(key))) {
                g_free(key);
                continue;
            }
            nde_pin any = *pin;
            any.unsure = FALSE;
            nde_state *mask = nde_mask_state_get(&any);
            if (!mask) {
                if (pin->unsure) {
                    /* a step that is sure of it can still name the same one */
                    g_hash_table_remove(seen, key);
                    g_free(key);
                    continue;
                }
                siril_log_error(_("FLIS: the mask that step %" G_GINT64_FORMAT " (%s) of the history used is not available: "
                                  "there was no space in the swap folder, or it cannot be read. "
                                  "The image can be saved if the step is deleted.\n"),
                                rec->record_id, rec->op_id ? rec->op_id : "?");
                log_state_help();
                g_free(key);
                failures++;
                goto done;
            }
            g_free(key);
            if (!lossless && nde_base_set_lossless(fptr)) {
                nde_state_free(mask);
                failures++;
                goto done;
            }
            lossless = TRUE;
            if (write_nde_ckpt_hdu(fptr, "NDE_MASK", mask, pin->record_id, pin->item_id, pin->state)) {
                siril_log_error(_("FLIS: failed to write the mask of step %" G_GINT64_FORMAT " of the history\n"),
                                rec->record_id);
                failures++;
            }
            nde_state_free(mask);
        }
    }
done:
    g_hash_table_destroy(seen);
    if (lossless)
        nde_base_restore_compression(fptr);
    return failures;
}

/* NDE_HEAD: the keywords of the layers that the merges of the history consumed
 * (nde_checkpoint_header_store), one HDU without pixels for each. */
static int write_nde_head_hdus(fitsfile *fptr, GPtrArray *records) {
    int failures = 0;
    GHashTable *seen = g_hash_table_new(g_direct_hash, g_direct_equal);
    for (guint i = 0; i < records->len; i++) {
        const nde_record *rec = g_ptr_array_index(records, i);
        if (!nde_composite_is_op(rec->op_id))
            continue;
        for (guint p = 0; rec->inputs && p < rec->inputs->len; p++) {
            int id = ((const nde_pin *)g_ptr_array_index(rec->inputs, p))->item_id;
            fits *header = NULL;
            if (!g_hash_table_add(seen, GINT_TO_POINTER(id)))
                continue;
            if (!nde_checkpoint_header_get(id, &header))
                failures++;
            if (!header)
                continue;
            int status = 0, bits = header->orig_bitpix;
            if (!fits_create_img(fptr, BYTE_IMG, 0, NULL, &status)) {
                header->fptr = fptr;
                header_exclude_undo_labels(TRUE);
                save_fits_header(header);
                header_exclude_undo_labels(FALSE);
                header->fptr = NULL;
                fits_update_key(fptr, TINT, "FLIS_ID", &id, "FLIS item ID", &status);
                fits_update_key(fptr, TINT, "FLIS_OBPX", &bits, "Original bit depth of the content", &status);
                fits_update_key(fptr, TSTRING, "FLIS_TYPE", (void *)"NDE_HEAD", "FLIS HDU type", &status);
                fits_update_key(fptr, TSTRING, "EXTNAME", (void *)"NDE_HEAD", "Extension name", &status);
            }
            clearfits(header);
            free(header);
            if (status) {
                report_fits_error(status);
                siril_log_error(_("FLIS: failed to write the keywords of a merged layer\n"));
                failures++;
            }
        }
    }
    g_hash_table_destroy(seen);
    return failures;
}

/* ---- FLIS_NDE_CAT: embedded star catalogues (nde_cat.h) -----------------
 * One binary-table HDU per photometric calibration record whose analysis
 * catalogue is registered, so the FLIS file is self-contained: replay re-runs
 * PCC/SPCC offline from the very star data (B/V magnitudes, Teff, sampled
 * flux spectra) the original run used.  Located by EXTNAME scan like
 * FLIS_HIST; the owning record is named by the NDECATID keyword.  The FLIS
 * spec does not forbid extra binary tables — documented in the NDE annex. */

static int write_flis_nde_cat_hdu(fitsfile *fptr, gint64 record_id,
                                  const siril_catalogue *cat) {
    int status = 0;
    const long n = cat->nbitems > 0 ? cat->nbitems : 0;
    gboolean has_xp = FALSE;
    long w_name = 1;
    for (long i = 0; i < n; i++) {
        if (cat->cat_items[i].xp_sampled)
            has_xp = TRUE;
        if (cat->cat_items[i].name)
            w_name = MAX(w_name, (long)strlen(cat->cat_items[i].name));
    }
    char f_name[24], f_xp[24];
    g_snprintf(f_name, sizeof(f_name), "%ldA", w_name);
    g_snprintf(f_xp, sizeof(f_xp), "%dD", XPSAMPLED_LEN);
    const char *names[12] = { "RA", "DEC", "PMRA", "PMDEC", "MAG", "BMAG",
                              "EMAG", "EBMAG", "TEFF", "GAIAID", "NAME", "XPSAMP" };
    const char *fmts[12]  = { "1D", "1D", "1D", "1D", "1E", "1E",
                              "1E", "1E", "1E", "1K", f_name, f_xp };
    const int ncols = has_xp ? 12 : 11;
    if (fits_create_tbl(fptr, BINARY_TBL, n, ncols, (char **)names,
                        (char **)fmts, NULL, "FLIS_NDE_CAT", &status)) {
        report_fits_error(status);
        return 1;
    }
    int ver = 1;
    LONGLONG rid = record_id;
    int catix = (int)cat->cat_index;
    long colmask = (long)cat->columns;
    int phot = cat->phot ? 1 : 0;
    double kd;
    fits_write_key(fptr, TINT, "NDECATV", &ver, "FLIS_NDE_CAT format version", &status);
    fits_write_key(fptr, TLONGLONG, "NDECATID", &rid, "owning NDE record id", &status);
    fits_write_key(fptr, TINT, "NDECATIX", &catix, "siril_cat_index of the query", &status);
    fits_write_key(fptr, TLONG, "NDECATCO", &colmask, "parsed-columns bitmask", &status);
    fits_write_key(fptr, TLOGICAL, "NDECATPH", &phot, "photometric query", &status);
    kd = cat->center_ra;
    fits_write_key(fptr, TDOUBLE, "NDECATRA", &kd, "cone centre RA (deg)", &status);
    kd = cat->center_dec;
    fits_write_key(fptr, TDOUBLE, "NDECATDE", &kd, "cone centre Dec (deg)", &status);
    kd = cat->radius;
    fits_write_key(fptr, TDOUBLE, "NDECATRD", &kd, "cone radius (arcmin)", &status);
    kd = cat->limitmag;
    fits_write_key(fptr, TDOUBLE, "NDECATMG", &kd, "limit magnitude", &status);
    if (status) {
        report_fits_error(status);
        return 1;
    }
    if (!n)
        return 0;

    double *dcol = malloc(n * sizeof(double));
    float *fcol = malloc(n * sizeof(float));
    LONGLONG *lcol = malloc(n * sizeof(LONGLONG));
    char **scol = malloc(n * sizeof(char *));
    double *xcol = has_xp ? calloc(n * XPSAMPLED_LEN, sizeof(double)) : NULL;
    if (!dcol || !fcol || !lcol || !scol || (has_xp && !xcol)) {
        PRINT_ALLOC_ERR;
        free(dcol); free(fcol); free(lcol); free(scol); free(xcol);
        return 1;
    }
    const cat_item *it = cat->cat_items;
#define CAT_WRITE_D(colidx, field) do { \
        for (long i = 0; i < n; i++) dcol[i] = it[i].field; \
        fits_write_col(fptr, TDOUBLE, colidx, 1, 1, n, dcol, &status); \
    } while (0)
#define CAT_WRITE_E(colidx, field) do { \
        for (long i = 0; i < n; i++) fcol[i] = it[i].field; \
        fits_write_col(fptr, TFLOAT, colidx, 1, 1, n, fcol, &status); \
    } while (0)
    CAT_WRITE_D(1, ra);
    CAT_WRITE_D(2, dec);
    CAT_WRITE_D(3, pmra);
    CAT_WRITE_D(4, pmdec);
    CAT_WRITE_E(5, mag);
    CAT_WRITE_E(6, bmag);
    CAT_WRITE_E(7, e_mag);
    CAT_WRITE_E(8, e_bmag);
    CAT_WRITE_E(9, teff);
#undef CAT_WRITE_D
#undef CAT_WRITE_E
    for (long i = 0; i < n; i++)
        lcol[i] = (LONGLONG)it[i].gaiasourceid;
    fits_write_col(fptr, TLONGLONG, 10, 1, 1, n, lcol, &status);
    for (long i = 0; i < n; i++)
        scol[i] = it[i].name ? it[i].name : (char *)"";
    fits_write_col(fptr, TSTRING, 11, 1, 1, n, scol, &status);
    if (has_xp) {
        for (long i = 0; i < n; i++)
            if (it[i].xp_sampled)
                memcpy(xcol + i * XPSAMPLED_LEN, it[i].xp_sampled,
                       XPSAMPLED_LEN * sizeof(double));
        fits_write_col(fptr, TDOUBLE, 12, 1, 1, n * XPSAMPLED_LEN, xcol, &status);
    }
    free(dcol); free(fcol); free(lcol); free(scol); free(xcol);
    if (status) {
        report_fits_error(status);
        return 1;
    }
    return 0;
}

static int write_flis_nde_cat_hdus(fitsfile *fptr, GPtrArray *records) {
    int failures = 0;
    for (guint i = 0; i < records->len; i++) {
        nde_record *rec = g_ptr_array_index(records, i);
        siril_catalogue *cat = nde_cat_peek(rec->record_id);
        if (!cat)
            continue;
        if (write_flis_nde_cat_hdu(fptr, rec->record_id, cat)) {
            siril_log_error(_("FLIS: failed to write the star catalogue for record %" G_GINT64_FORMAT "\n"),
                            rec->record_id);
            failures++;
        }
    }
    return failures;
}

typedef struct {
    gint64 record_id;
    siril_catalogue *cat;
} nde_cat_load_t;

static void nde_cat_load_free(gpointer p) {
    nde_cat_load_t *c = p;
    if (!c)
        return;
    if (c->cat)
        siril_catalog_free(c->cat);
    g_free(c);
}

static long str_column_width(fitsfile *fptr, int col);
static gchar *hist_read_str_cell(fitsfile *fptr, int col, long row, long width,
                                 int *status);

static GPtrArray *read_flis_nde_cat_hdus(fitsfile *fptr, int nhdus,
                                         nde_history *hist) {
    if (!hist || !hist->records || hist->records->len == 0)
        return NULL;
    GHashTable *rec_ids = g_hash_table_new_full(g_int64_hash, g_int64_equal,
                                                g_free, NULL);
    for (guint i = 0; i < hist->records->len; i++) {
        nde_record *rec = g_ptr_array_index(hist->records, i);
        gint64 *k = g_new(gint64, 1);
        *k = rec->record_id;
        g_hash_table_add(rec_ids, k);
    }

    GPtrArray *out = NULL;
    for (int h = 2; h <= nhdus; h++) {
        int status = 0;
        char extname[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status)) { status = 0; continue; }
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
        if (g_ascii_strcasecmp(extname, "FLIS_NDE_CAT"))
            continue;
        int ver = 0;
        LONGLONG rid_ll = 0;
        fits_read_key(fptr, TINT, "NDECATV", &ver, NULL, &status); status = 0;
        fits_read_key(fptr, TLONGLONG, "NDECATID", &rid_ll, NULL, &status); status = 0;
        gint64 rid = (gint64)rid_ll;
        if (ver > 1) {
            siril_log_warning(_("FLIS: star catalogue for record %" G_GINT64_FORMAT
                                " uses a newer format (v%d) — skipped\n"), rid, ver);
            continue;
        }
        if (!g_hash_table_contains(rec_ids, &rid))
            continue;   /* catalogue for a record not in the loaded history */
        int catix = 0, phot = 0;
        long colmask = 0, nrows = 0;
        double cra = 0, cdec = 0, crad = 0, cmag = 0;
        fits_read_key(fptr, TINT, "NDECATIX", &catix, NULL, &status); status = 0;
        fits_read_key(fptr, TLONG, "NDECATCO", &colmask, NULL, &status); status = 0;
        fits_read_key(fptr, TLOGICAL, "NDECATPH", &phot, NULL, &status); status = 0;
        fits_read_key(fptr, TDOUBLE, "NDECATRA", &cra, NULL, &status); status = 0;
        fits_read_key(fptr, TDOUBLE, "NDECATDE", &cdec, NULL, &status); status = 0;
        fits_read_key(fptr, TDOUBLE, "NDECATRD", &crad, NULL, &status); status = 0;
        fits_read_key(fptr, TDOUBLE, "NDECATMG", &cmag, NULL, &status); status = 0;
        fits_get_num_rows(fptr, &nrows, &status); status = 0;
        int xp_col = 0;
        fits_get_colnum(fptr, CASEINSEN, "XPSAMP", &xp_col, &status); status = 0;

        siril_catalogue *cat = siril_catalog_new((siril_cat_index)catix);
        cat->center_ra = cra;
        cat->center_dec = cdec;
        cat->radius = crad;
        cat->limitmag = cmag;
        cat->phot = phot != 0;
        cat->columns = (uint32_t)colmask;
        cat->nbitems = (int)nrows;
        gboolean ok = TRUE;
        if (nrows > 0) {
            cat->cat_items = calloc(nrows, sizeof(cat_item));
            double *dcol = malloc(nrows * sizeof(double));
            float *fcol = malloc(nrows * sizeof(float));
            LONGLONG *lcol = malloc(nrows * sizeof(LONGLONG));
            double *xcol = xp_col ? malloc(nrows * XPSAMPLED_LEN * sizeof(double)) : NULL;
            if (!cat->cat_items || !dcol || !fcol || !lcol || (xp_col && !xcol)) {
                PRINT_ALLOC_ERR;
                ok = FALSE;
            }
            int anynul = 0;
#define CAT_READ_D(colidx, field) do { \
            if (ok && !fits_read_col(fptr, TDOUBLE, colidx, 1, 1, nrows, NULL, \
                                     dcol, &anynul, &status)) \
                for (long i = 0; i < nrows; i++) cat->cat_items[i].field = dcol[i]; \
            status = 0; \
        } while (0)
#define CAT_READ_E(colidx, field) do { \
            if (ok && !fits_read_col(fptr, TFLOAT, colidx, 1, 1, nrows, NULL, \
                                     fcol, &anynul, &status)) \
                for (long i = 0; i < nrows; i++) cat->cat_items[i].field = fcol[i]; \
            status = 0; \
        } while (0)
            CAT_READ_D(1, ra);
            CAT_READ_D(2, dec);
            CAT_READ_D(3, pmra);
            CAT_READ_D(4, pmdec);
            CAT_READ_E(5, mag);
            CAT_READ_E(6, bmag);
            CAT_READ_E(7, e_mag);
            CAT_READ_E(8, e_bmag);
            CAT_READ_E(9, teff);
#undef CAT_READ_D
#undef CAT_READ_E
            if (ok && !fits_read_col(fptr, TLONGLONG, 10, 1, 1, nrows, NULL,
                                     lcol, &anynul, &status))
                for (long i = 0; i < nrows; i++)
                    cat->cat_items[i].gaiasourceid = (uint64_t)lcol[i];
            status = 0;
            if (ok) {
                const long nwidth = str_column_width(fptr, 11);
                for (long i = 0; nwidth > 0 && i < nrows; i++) {
                    cat->cat_items[i].name = hist_read_str_cell(fptr, 11, i + 1,
                                                                nwidth, &status);
                    status = 0;
                }
            }
            if (ok && xp_col &&
                !fits_read_col(fptr, TDOUBLE, xp_col, 1, 1,
                               nrows * XPSAMPLED_LEN, NULL, xcol, &anynul, &status)) {
                for (long i = 0; i < nrows; i++) {
                    const double *row = xcol + i * XPSAMPLED_LEN;
                    /* A star recorded without a spectrum wrote zeros into its
                     * slot; an all-zero spectrum is physically meaningless, so
                     * absence is what it means. */
                    gboolean any = FALSE;
                    for (int k = 0; k < XPSAMPLED_LEN && !any; k++)
                        any = row[k] != 0.0;
                    if (!any)
                        continue;
                    cat->cat_items[i].xp_sampled =
                            malloc(XPSAMPLED_LEN * sizeof(double));
                    memcpy(cat->cat_items[i].xp_sampled, row,
                           XPSAMPLED_LEN * sizeof(double));
                }
            }
            status = 0;
            for (long i = 0; ok && i < nrows; i++)
                cat->cat_items[i].included = TRUE;
            free(dcol); free(fcol); free(lcol); free(xcol);
        }
        if (!ok) {
            siril_catalog_free(cat);
            siril_log_warning(_("FLIS: failed to read the star catalogue for record %" G_GINT64_FORMAT "\n"), rid);
            continue;
        }
        if (!out)
            out = g_ptr_array_new_with_free_func(nde_cat_load_free);
        nde_cat_load_t *c = g_new0(nde_cat_load_t, 1);
        c->record_id = rid;
        c->cat = cat;
        g_ptr_array_add(out, c);
    }
    g_hash_table_destroy(rec_ids);
    return out;
}

#define VARIABLE_WIDTH (-1L)

/* Width of column @col if it is a fixed-width ASCII column, VARIABLE_WIDTH if
 * it is a variable-length one of bytes, else 0.  The file
 * may come from anywhere: cfitsio formats a NUMERIC cell read as a string to
 * its display width, which has nothing to do with the column's repeat count,
 * and a buffer sized from that count would overflow. */
static long str_column_width(fitsfile *fptr, int col) {
    int typecode = 0, status = 0;
    long repeat = 0, width = 0;
    if (col <= 0 || fits_get_coltype(fptr, col, &typecode, &repeat, &width, &status)
        || (typecode != TSTRING && typecode != -TBYTE))
        return 0;
    return typecode == -TBYTE ? VARIABLE_WIDTH : MAX(repeat, width);
}

/* Read one cell of such a column as a heap string; NULL for an
 * empty cell (which is how NULL record fields were written).  Trailing
 * blanks are trimmed — fixed-width A columns are space-padded on disk, so
 * they cannot round-trip anyway, and cfitsio returns a lone " " for a cell
 * that was written empty. */
static gchar *hist_read_str_cell(fitsfile *fptr, int col, long row, long width,
                                 int *status) {
    if (*status)
        return NULL;
    const gboolean variable = width == VARIABLE_WIDTH;
    if (variable) {
        long offset = 0;
        if (fits_read_descript(fptr, col, row, &width, &offset, status))
            return NULL;
        if (width > FLIS_HIST_MAX_CELL) { // from the file: it can be anything
            *status = BAD_DIMEN;
            return NULL;
        }
    }
    if (width <= 0)
        return NULL;
    gchar *buf = g_try_malloc0((gsize)width + 1);
    if (!buf) {
        *status = MEMORY_ALLOCATION;
        return NULL;
    }
    char *ptr = buf;
    int anynul = 0;
    if (variable ? fits_read_col(fptr, TBYTE, col, row, 1, width, NULL, buf, &anynul, status) :
            fits_read_col(fptr, TSTRING, col, row, 1, 1, (char *)"", &ptr, &anynul, status)) {
        g_free(buf);
        return NULL;
    }
    g_strchomp(buf);
    if (!buf[0]) {
        g_free(buf);
        return NULL;
    }
    return buf;
}

static void note_history_damaged(struct flis_kept *kept) {
    siril_log_warning(_("FLIS: the file is damaged, a part of the edit history is missing\n"));
    kept_note_lost(kept, _("a part of the edit history"));
}

static gboolean is_op_name(const gchar *name) {
    if (!name)
        return FALSE;
    while (g_ascii_isgraph(*name))
        name++;
    return !*name;
}

/*
 * Locate (by EXTNAME scan over @nhdus HDUs) and read the FLIS_HIST table.
 * Returns a fully-populated history (all records live) or NULL when the
 * table is absent or unreadable.  Unknown OP_IDs load fine — op identity is
 * just a string.  Leaves the file positioned at an arbitrary HDU.
 */
static nde_history *read_flis_hist(fitsfile *fptr, int nhdus, const char *flis, struct flis_kept *kept) {
    int status = 0;
    gboolean found = FALSE;
    for (int h = 2; h <= nhdus; h++) {
        char extname[FLEN_VALUE] = { 0 };
        fits_movabs_hdu(fptr, h, NULL, &status); status = 0;
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
        if (!g_ascii_strcasecmp(extname, "FLIS_HIST")) {
            found = TRUE;
            break;
        }
    }
    if (!found)
        return NULL;

    int hver = 1;
    fits_read_key(fptr, TINT, "FLISHVER", &hver, NULL, &status); status = 0;
    if (hver > FLIS_HIST_VER)
        siril_log_warning(_("FLIS: history table version %d is newer than this build understands (%d); reading best-effort\n"),
                          hver, FLIS_HIST_VER);
    LONGLONG seq = 0;
    fits_read_key(fptr, TLONGLONG, "FLISHSEQ", &seq, NULL, &status); status = 0;

    long nrows = 0;
    fits_get_num_rows(fptr, &nrows, &status);
    /* files of older versions do not have these */
    int wanted_rows = 0, kstatus = 0;
    fits_read_key(fptr, TINT, "FLISHROW", &wanted_rows, NULL, &kstatus); kstatus = 0;
    fits_read_key(fptr, TINT, "FLISHEXT", &kept->nb_states, NULL, &kstatus);
    gboolean damaged = nrows < wanted_rows;
    int cols[FLIS_HIST_NCOLS];
    long widths[FLIS_HIST_NCOLS] = { 0 };
    static const char *colnames[FLIS_HIST_NCOLS] = {
        "RECORD_ID", "OP_ID", "OP_VER", "SCOPE", "TARGET", "TIER",
        "MASKACT", "PARAMS", "SUMMARY", "TSTAMP", "IMPL", "MASKREF", "INPUTS",
        "OUTPUTS", "CARDS"
    };
    /* Columns beyond the v1 set are OPTIONAL: a table written before they
     * existed is not malformed, it is older.  Their absence leaves cols[c]
     * at 0, which the row loop treats as "no value". */
    for (int c = 0; c < FLIS_HIST_NCOLS; c++) {
        gboolean optional = (c >= FLIS_HIST_NCOLS_V1);
        int cstatus = 0;
        cols[c] = 0;
        fits_get_colnum(fptr, CASEINSEN, (char *)colnames[c], &cols[c], &cstatus);
        if (cstatus) {
            if (optional) {
                cols[c] = 0;
                continue;   /* older table: nothing to read for this column */
            }
            status = cstatus;
            break;
        }
        widths[c] = str_column_width(fptr, cols[c]);
    }
    if (status) {
        report_fits_error(status);
        siril_log_warning(_("FLIS: malformed FLIS_HIST table, ignoring history\n"));
        return NULL;
    }

    nde_history *hist = g_new0(nde_history, 1);
    hist->records = g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
    gint64 max_id = 0;
    for (long r = 1; r <= nrows; r++) {
        nde_record *rec = nde_record_new();
        LONGLONG rid = 0;
        int ver = 0, scp = 0, tgt = -1, tier = NDE_TIER_B, act = 0, anynul = 0;
        fits_read_col(fptr, TLONGLONG, cols[0], r, 1, 1, &(LONGLONG){0}, &rid, &anynul, &status);
        rec->op_id = hist_read_str_cell(fptr, cols[1], r, widths[1], &status);
        fits_read_col(fptr, TINT,     cols[2], r, 1, 1, &(int){0},  &ver,  &anynul, &status);
        fits_read_col(fptr, TINT,     cols[3], r, 1, 1, &(int){0},  &scp,  &anynul, &status);
        fits_read_col(fptr, TINT,     cols[4], r, 1, 1, &(int){-1}, &tgt,  &anynul, &status);
        fits_read_col(fptr, TINT,     cols[5], r, 1, 1, &(int){1},  &tier, &anynul, &status);
        fits_read_col(fptr, TLOGICAL, cols[6], r, 1, 1, &(int){0},  &act,  &anynul, &status);
        rec->params    = nde_operand_from_file(hist_read_str_cell(fptr, cols[7],  r, widths[7],  &status), flis);
        rec->summary   = hist_read_str_cell(fptr, cols[8],  r, widths[8],  &status);
        rec->timestamp = hist_read_str_cell(fptr, cols[9],  r, widths[9],  &status);
        rec->impl      = hist_read_str_cell(fptr, cols[10], r, widths[10], &status);
        rec->mask_ref  = hist_read_str_cell(fptr, cols[11], r, widths[11], &status);
        if (cols[12] > 0) {
            gchar *pins = hist_read_str_cell(fptr, cols[12], r, widths[12], &status);
            rec->inputs = nde_pins_parse(pins);
            g_free(pins);
        }
        if (cols[13] > 0) {
            gchar *outs = hist_read_str_cell(fptr, cols[13], r, widths[13], &status);
            rec->outputs = nde_pins_parse(outs);
            g_free(outs);
        }
        if (cols[14] > 0) {
            gchar *cell = hist_read_str_cell(fptr, cols[14], r, widths[14], &status);
            cards_from_cell(rec, cell);
            g_free(cell);
        }
        if (status) {
            nde_record_free(rec);
            report_fits_error(status);
            siril_log_warning(_("FLIS: error reading FLIS_HIST row %ld, dropping the rest\n"), r);
            kept_note_lost(kept, _("a part of the edit history"));
            break;
        }
        /* every step has a number and a name; without them the row was overwritten.
         * It stays, so that nobody takes the next steps for all that was done. */
        if (rid <= 0 || !is_op_name(rec->op_id))
            damaged = TRUE;
        rec->record_id      = rid;
        rec->op_version     = ver;
        rec->scope          = scp;
        rec->target_item_id = tgt;
        rec->tier           = tier;
        rec->mask_active    = act != 0;
        if (rid > max_id)
            max_id = rid;
        g_ptr_array_add(hist->records, rec);
    }
    if (damaged)
        note_history_damaged(kept);
    hist->live_count = hist->records->len;
    hist->next_record_id = MAX((gint64)seq, max_id + 1);
    return hist;
}

/* The items that the history refers to: as a record's target, as the source of an
 * input pin or as a secondary output.  The writer's set, mirrored (see
 * write_nde_base_hdus): an input consumed by a composite may have no records of its
 * own and still need its baseline back. */
static GHashTable *history_items(const nde_history *hist) {
    GHashTable *ids = g_hash_table_new(g_direct_hash, g_direct_equal);
    for (guint i = 0; i < hist->records->len; i++) {
        nde_record *rec = g_ptr_array_index(hist->records, i);
        g_hash_table_add(ids, GINT_TO_POINTER(rec->target_item_id));
        for (guint p = 0; rec->inputs && p < rec->inputs->len; p++) {
            const nde_pin *pin = g_ptr_array_index(rec->inputs, p);
            g_hash_table_add(ids, GINT_TO_POINTER(pin->item_id));
        }
        for (guint p = 0; p < nde_record_output_count(rec); p++) {
            const nde_pin *pin = nde_record_output(rec, p);
            if (pin)
                g_hash_table_add(ids, GINT_TO_POINTER(pin->item_id));
        }
    }
    return ids;
}

/* One in-flight baseline read during load: an item_id + its reconstructed
 * fits.  Adopted into the checkpoint store AFTER nde_history_attach (which
 * purges the store), then freed. */
typedef struct {
    gint     item_id;
    fits    *fit;
    gboolean has_pos;   /* FLIS_POSX/Y were present (see nde_checkpoint.h) */
    gint     pos_x, pos_y;
} nde_base_load_t;

static void nde_base_load_free(gpointer p) {
    nde_base_load_t *b = p;
    if (!b) return;
    if (b->fit) { clearfits(b->fit); free(b->fit); }
    g_free(b);
}

/*
 * Read every NDE_BASE image HDU (located by EXTNAME scan, like FLIS_HIST) into
 * a GPtrArray of nde_base_load_t.  Only baselines for item_ids that have a
 * live record in @hist are adopted (the loader-side of the "live records only"
 * gate); baselines for other ids are skipped.  Returns NULL when there is no
 * history or no baseline HDUs.  Leaves @fptr at an arbitrary HDU.
 */
static GPtrArray *read_nde_base_hdus(fitsfile *fptr, pixel_readers *readers, int nhdus,
                                     nde_history *hist, struct flis_kept *kept) {
    if (!hist || !hist->records || hist->records->len == 0)
        return NULL;
    GHashTable *live_ids = history_items(hist);

    GPtrArray *out = NULL;
    for (int h = 2; h <= nhdus; h++) {
        int status = 0;
        char extname[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status)) { status = 0; continue; }
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
        if (g_ascii_strcasecmp(extname, "NDE_BASE"))
            continue;
        int item_id = -1;
        fits_read_key(fptr, TINT, "FLIS_ID", &item_id, NULL, &status); status = 0;
        if (!g_hash_table_contains(live_ids, GINT_TO_POINTER(item_id)))
            continue;   /* baseline for an item with no live record — ignore */
        fits *f = load_layer_from_hdu(fptr, readers, h);
        if (!f) {
            siril_log_warning(_("FLIS: failed to read NDE baseline HDU %d\n"), h);
            kept_note_lost(kept, _("a stored state of the edit history"));
            continue;
        }
        if (!out)
            out = g_ptr_array_new_with_free_func(nde_base_load_free);
        read_orig_bitpix_key(fptr, f);
        read_state_keywords(fptr, f);
        nde_base_load_t *b = g_new0(nde_base_load_t, 1);
        b->item_id = item_id;
        b->fit     = f;
        {   /* absent on a plain image, and on files older than geometry replay */
            int px = 0, py = 0, s1 = 0, s2 = 0;
            fits_read_key(fptr, TINT, "FLIS_POSX", &px, NULL, &s1);
            fits_read_key(fptr, TINT, "FLIS_POSY", &py, NULL, &s2);
            if (!s1 && !s2) {
                b->has_pos = TRUE;
                b->pos_x = px;
                b->pos_y = py;
            }
        }
        g_ptr_array_add(out, b);
    }
    g_hash_table_destroy(live_ids);
    return out;
}

/* One in-flight checkpoint read during load: a record_id + owning item_id +
 * its reconstructed fits.  Adopted into the store AFTER nde_history_attach
 * (which purges), then freed. */
typedef struct {
    gint64   record_id;
    gint     item_id;
    fits    *fit;
    gboolean has_pos;
    gint     pos_x, pos_y;
} nde_ckpt_load_t;

static void nde_ckpt_load_free(gpointer p) {
    nde_ckpt_load_t *c = p;
    if (!c) return;
    if (c->fit) { clearfits(c->fit); free(c->fit); }
    g_free(c);
}

/*
 * Read every NDE_CKPT image HDU (located by EXTNAME scan) into a GPtrArray of
 * nde_ckpt_load_t.  Only checkpoints whose RECORD_ID is present in @hist's
 * loaded records are adopted (the loader-side of the "records in the history"
 * gate); others are skipped.  Returns NULL when there is no history or no
 * checkpoint HDUs.  Leaves @fptr at an arbitrary HDU.
 */
static GPtrArray *read_nde_ckpt_hdus(fitsfile *fptr, pixel_readers *readers, int nhdus,
                                     nde_history *hist, struct flis_kept *kept) {
    if (!hist || !hist->records || hist->records->len == 0)
        return NULL;
    /* Set of record_ids present in the loaded history. */
    GHashTable *rec_ids = g_hash_table_new_full(g_int64_hash, g_int64_equal,
                                                g_free, NULL);
    for (guint i = 0; i < hist->records->len; i++) {
        nde_record *rec = g_ptr_array_index(hist->records, i);
        gint64 *k = g_new(gint64, 1);
        *k = rec->record_id;
        g_hash_table_add(rec_ids, k);
    }

    GPtrArray *out = NULL;
    for (int h = 2; h <= nhdus; h++) {
        int status = 0;
        char extname[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status)) { status = 0; continue; }
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
        if (g_ascii_strcasecmp(extname, "NDE_CKPT"))
            continue;
        LONGLONG record_id = 0;
        int item_id = -1;
        fits_read_key(fptr, TLONGLONG, "RECORD_ID", &record_id, NULL, &status); status = 0;
        fits_read_key(fptr, TINT,      "FLIS_ID",   &item_id,   NULL, &status); status = 0;
        gint64 rid = (gint64)record_id;
        if (!g_hash_table_contains(rec_ids, &rid))
            continue;   /* checkpoint for a record not in the loaded history */
        fits *f = load_layer_from_hdu(fptr, readers, h);
        if (!f) {
            siril_log_warning(_("FLIS: failed to read NDE checkpoint HDU %d\n"), h);
            kept_note_lost(kept, _("a stored state of the edit history"));
            continue;
        }
        read_orig_bitpix_key(fptr, f);
        read_state_keywords(fptr, f);
        if (!out)
            out = g_ptr_array_new_with_free_func(nde_ckpt_load_free);
        nde_ckpt_load_t *c = g_new0(nde_ckpt_load_t, 1);
        {
            int px = 0, py = 0, s1 = 0, s2 = 0;
            fits_read_key(fptr, TINT, "FLIS_POSX", &px, NULL, &s1);
            fits_read_key(fptr, TINT, "FLIS_POSY", &py, NULL, &s2);
            if (!s1 && !s2) {
                c->has_pos = TRUE;
                c->pos_x = px;
                c->pos_y = py;
            }
        }
        c->record_id = rid;
        c->item_id   = item_id;
        c->fit       = f;
        g_ptr_array_add(out, c);
    }
    g_hash_table_destroy(rec_ids);
    return out;
}

/* Read the masks of write_nde_mask_hdus().  Which of them the history needs is
 * known from its pins: nde_mask_states_collect(). */
static GPtrArray *read_nde_mask_hdus(fitsfile *fptr, pixel_readers *readers, int nhdus,
                                     struct flis_kept *kept) {
    GPtrArray *out = NULL;
    for (int h = 2; h <= nhdus; h++) {
        int status = 0;
        char extname[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status))
            continue;
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status);
        if (g_ascii_strcasecmp(extname, "NDE_MASK"))
            continue;
        LONGLONG record_id = 0;
        int item_id = 0;
        status = 0;
        fits_read_key(fptr, TLONGLONG, "RECORD_ID", &record_id, NULL, &status);
        fits_read_key(fptr, TINT, "FLIS_ID", &item_id, NULL, &status);
        fits *f = status ? NULL : load_layer_from_hdu(fptr, readers, h);
        if (!f) {
            siril_log_warning(_("FLIS: failed to read the mask of a history step (HDU %d)\n"), h);
            kept_note_lost(kept, _("a stored state of the edit history"));
            continue;
        }
        read_orig_bitpix_key(fptr, f);
        nde_ckpt_load_t *c = g_new0(nde_ckpt_load_t, 1);
        c->record_id = record_id;
        c->item_id = item_id;
        c->fit = f;
        if (!out)
            out = g_ptr_array_new_with_free_func(nde_ckpt_load_free);
        g_ptr_array_add(out, c);
    }
    return out;
}

/* Read what write_nde_head_hdus() wrote; the item is in @item_id. */
static GPtrArray *read_nde_head_hdus(fitsfile *fptr, int nhdus) {
    GPtrArray *out = g_ptr_array_new_with_free_func(nde_ckpt_load_free);
    for (int h = 2; h <= nhdus; h++) {
        int status = 0, item_id = 0;
        char extname[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status))
            continue;
        fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status);
        fits_read_key(fptr, TINT, "FLIS_ID", &item_id, NULL, &status);
        if (status || g_ascii_strcasecmp(extname, "NDE_HEAD"))
            continue;
        nde_ckpt_load_t *c = g_new0(nde_ckpt_load_t, 1);
        g_ptr_array_add(out, c);
        c->item_id = item_id;
        c->fit = calloc(1, sizeof(fits));
        if (!c->fit)
            continue;
        c->fit->fptr = fptr;
        const int no_header = read_fits_header(c->fit);
        c->fit->fptr = NULL;
        if (no_header) {
            clearfits(c->fit);
            free(c->fit);
            c->fit = NULL;
            continue;
        }
        read_orig_bitpix_key(fptr, c->fit);
    }
    return out;
}

/* The number of HDUs of a file that is being written.  cfitsio counts the last one only
 * when it has data or was ended. */
static int count_written_hdus(fitsfile *fptr, int *status) {
    int n = 0;
    fits_flush_file(fptr, status);
    fits_get_num_hdus(fptr, &n, status);
    return n;
}

/* How many of these states belong to something in the history */
static int count_used_states(const GPtrArray *states, GHashTable *items) {
    int n = 0;
    for (guint i = 0; states && i < states->len; i++)
        n += g_hash_table_contains(items, GINT_TO_POINTER(((nde_ckpt_load_t *)states->pdata[i])->item_id));
    return n;
}

int save_flis(const gchar *filename) {
    /* the file has the pixels that a script made until now: its step too */
    nde_script_step_close();
    /* The pixels on screen are a mid-history state while an insertion point
     * is open; writing them alongside the full FLIS_HIST log would produce a
     * file whose history does not describe its pixels. */
    if (nde_history_edit_refuses_op(_("Saving"))) return 1;
    if (!com.uniq || !com.uniq->layers) {
        siril_log_message(_("FLIS save: no layers to save\n"));
        return 1;
    }

    /* A damaged file still has more than what could be read from it */
    struct flis_kept *kept = com.uniq->flis_kept;
    gboolean over_damaged = FALSE;
    if (kept && kept->lost) {
        gchar *full = g_canonicalize_filename(filename, NULL);
        over_damaged = !strcmp(full, kept->lost_from);
        if (over_damaged)
            siril_log_warning(_("FLIS: %s is replaced by an image without what could not be read from it: %s\n"),
                              filename, kept->lost->str);
        g_free(full);
    }

    gchar *outpath = g_strdup(filename);
    /* The document is written to a sibling temporary file and renamed over
     * @filename only once every HDU is on disk: a failed save (disk full, out
     * of memory, a write error) then leaves the previous file untouched
     * instead of replacing it with a truncated one. */
    gchar *tmppath = g_strdup_printf("%s.part", filename);

    if (g_unlink(tmppath))
        siril_debug_print("g_unlink() failed (may not exist)\n");

    int status = 0;
    fitsfile *fptr = NULL;
    if (siril_fits_create_diskfile(&fptr, tmppath, &status)) {
        report_fits_error(status);
        g_free(tmppath);
        g_free(outpath);
        return 1;
    }

    /* Sort layers by layer_order (ascending) for consistent HDU layout */
    GSList *sorted = g_slist_copy(com.uniq->layers);
    sorted = g_slist_sort(sorted, (GCompareFunc)layer_order_cmp);

    /* NDE provenance: snapshot the live records up front —
     * FLISNDE on the primary HDU must reflect whether the table follows.
     * Only the live prefix is persisted, so the file's history always
     * matches its pixels. */
    gint64 nde_next_id = 1;
    GPtrArray *nde_records = nde_history_snapshot(&nde_next_id);

    /* Canvas dimensions live on com.uniq, independent of any layer.
     * Fall back to base dims only if the canvas wasn't initialised (which
     * shouldn't happen for a loaded/promoted FLIS but is defensive). */
    flis_layer_t *base = (flis_layer_t *)sorted->data;
    long canvas_w = com.uniq->canvas_w
                    ? (long)com.uniq->canvas_w
                    : (base->fit ? (long)base->fit->rx : 0);
    long canvas_h = com.uniq->canvas_h
                    ? (long)com.uniq->canvas_h
                    : (base->fit ? (long)base->fit->ry : 0);

    /* Determine whether an ICC profile should be written.  The profile
     * is image-level state on com.uniq, not per-layer. */
    cmsHPROFILE save_profile = (com.uniq) ? com.uniq->icc_profile : NULL;
    gboolean    save_managed = (com.uniq) ? com.uniq->color_managed : FALSE;
    gboolean icc_present = (save_profile != NULL && save_managed
                            && com.pref.fits_save_icc);

    /* ----------------------------------------------------------------
     * HDU 1 (index 0): primary thumbnail HDU
     * ---------------------------------------------------------------- */
    /* the option of the save, which the active layer carries as a plain image does */
    const gboolean sums = gfit && gfit->checksum;
    if (write_thumbnail_hdu(fptr, sorted, canvas_w, canvas_h, icc_present,
                            nde_records != NULL) || write_sums(fptr, sums)) {
        siril_log_error(_("FLIS: failed to write thumbnail HDU\n"));
        fits_close_file(fptr, &status);
        g_slist_free(sorted);
        if (nde_records)
            g_ptr_array_unref(nde_records);
        g_unlink(tmppath);
        g_free(tmppath);
        g_free(outpath);
        return 1;
    }

    /* ----------------------------------------------------------------
     * HDU 2 (optional): ICC profile
     * ---------------------------------------------------------------- */
    if (icc_present) {
        if (write_icc_profile_to_fptr(fptr, save_profile)) {
            siril_log_warning(_("FLIS: warning — ICC profile write failed, continuing\n"));
            icc_present = FALSE;
        } else {
            write_sums(fptr, sums);
        }
    }

    /* ----------------------------------------------------------------
     * HDU 2 or 3: FLIS_META binary table.
     * first_data_hdu = thumbnail(1) + optional_icc + meta_table + 1
     * All indices are 1-based (CFITSIO convention).
     * ---------------------------------------------------------------- */
    int first_data_hdu = icc_present ? 4 : 3;

    if (write_flis_meta_hdu(fptr, sorted, first_data_hdu) || write_sums(fptr, sums)) {
        siril_log_error(_("FLIS: failed to write FLIS_META table\n"));
        fits_close_file(fptr, &status);
        g_slist_free(sorted);
        if (nde_records)
            g_ptr_array_unref(nde_records);
        g_unlink(tmppath);
        g_free(tmppath);
        g_free(outpath);
        return 1;
    }

    /* ----------------------------------------------------------------
     * Data HDUs: layers and masks, in layer_order sequence.
     * Apply the same compression settings as standard FITS saves.
     * ---------------------------------------------------------------- */
    if (com.pref.comp.fits_enabled) {
        /* siril_fits_compress() needs a fits* with a valid fptr.
         * We use a temporary wrapper — it only reads fptr. */
        fits tmp_f = { .fptr = fptr };
        siril_fits_compress(&tmp_f);
    }

    /* FLIS_META (already written) carries a pre-computed HDU_INDEX for every
     * layer and mask, and the loader trusts it.  A mask that is skipped or
     * fails to write would shift every later HDU by one and make the file
     * load with layers and masks mismatched, so any such failure aborts the
     * save rather than being downgraded to a warning. */
    int saved_ok = 1;
    /* The labels of undo entries are cards of the image, too: they go to the lowest
     * layer, which has the cards of the image. */
    GSList *cards = history_cards_beside(nde_records);
    for (GSList *l = sorted; l && saved_ok; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;

        /* --- Layer pixel data HDU --- */
        if (write_layer_hdu(fptr, lay, lay->fit == nde_image_with_cards() ? cards : NULL) || write_layer_hash(fptr, lay) || write_sums(fptr, sums)) {
            siril_log_error(_("FLIS: failed writing layer '%s'\n"),
                                    lay->layer_name ? lay->layer_name : "?");
            saved_ok = 0;
            break;
        }

        /* --- Layer mask HDU (LMASK) --- */
        if (lay->lmask) {
            gchar *lname = g_strdup_printf("%s Layer Mask",
                           lay->layer_name ? lay->layer_name : "Layer");
            int lmask_id = flis_layer_lmask_id(lay);
            /* With its own depth, and exactly: a compression that is lossy
             * for float images would change it with every save. */
            const layermask_t *lm = lay->lmask;
            if (com.pref.comp.fits_enabled && nde_base_set_lossless(fptr))
                saved_ok = 0;
            if (saved_ok && (write_mask_hdu(fptr, lm, lmask_id, FLIS_TYPE_LMASK, lname,
                               lm->bitpix == 32 ? FLOAT_IMG : lm->bitpix == 16 ? USHORT_IMG : BYTE_IMG,
                               lm->bitpix == 32 ? TFLOAT : lm->bitpix == 16 ? TUSHORT : TBYTE,
                               lay->lmask_active) || write_sums(fptr, sums))) {
                siril_log_error(_("FLIS: failed writing layer mask for '%s'\n"), lay->layer_name ? lay->layer_name : "?");
                saved_ok = 0;
            }
            if (com.pref.comp.fits_enabled)
                nde_base_restore_compression(fptr);
            g_free(lname);
            if (!saved_ok)
                break;
        }

        /* --- Processing mask HDU (MASK) --- */
        if (lay->fit && lay->fit->mask) {
            /* Processing masks are always written as float32 [0,1] in FLIS.
             * mask_t.bitpix follows FITS convention (8/16/32 = bits per pixel),
             * so convert uint8 or uint16 masks to float before writing. */
            mask_t *pmask = lay->fit->mask;
            gchar *mname = g_strdup_printf("%s Processing Mask",
                           lay->layer_name ? lay->layer_name : "Layer");
            int pmask_id = flis_layer_pmask_id(lay);
            size_t npix = lay->fit->rx * lay->fit->ry;

            float *float_data = NULL;
            void  *write_data = pmask->data;
            if (pmask->bitpix != 32) {
                float_data = malloc(npix * sizeof(float));
                if (!float_data) {
                    /* Without the conversion buffer we would write 8/16-bit
                     * bytes labelled as float32 — a buffer over-read. */
                    PRINT_ALLOC_ERR;
                    siril_log_error(_("FLIS: out of memory converting processing mask for '%s'\n"),
                                    lay->layer_name ? lay->layer_name : "?");
                    g_free(mname);
                    saved_ok = 0;
                    break;
                }
                if (pmask->bitpix == 8) {
                    const uint8_t *src = (const uint8_t *)pmask->data;
                    for (size_t i = 0; i < npix; i++)
                        float_data[i] = src[i] * (1.0f / 255.0f);
                } else { /* 16 */
                    const uint16_t *src = (const uint16_t *)pmask->data;
                    for (size_t i = 0; i < npix; i++)
                        float_data[i] = src[i] * (1.0f / 65535.0f);
                }
                write_data = float_data;
            }

            layermask_t tmp_lm = {
                .w      = lay->fit->rx,
                .h      = lay->fit->ry,
                .bitpix = 32,
                .data   = write_data
            };
            if (write_mask_hdu(fptr, &tmp_lm, pmask_id,
                               FLIS_TYPE_MASK, mname,
                               FLOAT_IMG, TFLOAT, lay->fit->mask_active) || write_sums(fptr, sums)) {
                siril_log_error(_("FLIS: failed writing processing mask for '%s'\n"), lay->layer_name ? lay->layer_name : "?");
                saved_ok = 0;
            }
            free(float_data);
            g_free(mname);
        }
    }

    for (int i = 1; kept && saved_ok && i <= kept->nb_hdus; i++) {
        status = 0;
        fits_movabs_hdu(kept->hdus, i + 1, NULL, &status);
        if (fits_copy_hdu(kept->hdus, fptr, 0, &status) || write_sums(fptr, sums)) {
            report_fits_error(status);
            siril_log_error(_("FLIS: failed writing the data of another program that the file had\n"));
            saved_ok = 0;
        }
    }

    /* FLIS_HIST rides after the data HDUs (located by EXTNAME on load).  The
     * primary HDU already advertises FLISNDE=T, and a history without its
     * baselines / checkpoints is not replayable, so a failure in any of
     * these fails the save: the file is written to a temporary path, so the
     * user keeps the previous document rather than getting one that has
     * silently lost its edit history. */
    status = 0;
    const int first_hist_hdu = count_written_hdus(fptr, &status) + 1;
    if (saved_ok && nde_records) {
        if (write_flis_hist_hdu(fptr, nde_records, nde_next_id, filename)) {
            siril_log_error(_("FLIS: failed to write the NDE history table\n"));
            saved_ok = 0;
        }
        /* NDE baselines ride after FLIS_HIST, one lossless image
         * HDU per item that has a live record and a captured baseline. */
        if (saved_ok && write_nde_base_hdus(fptr, nde_records))
            saved_ok = 0;
        /* NDE output checkpoints ride after NDE_BASE, one lossless
         * image HDU per live barrier record that has an in-session checkpoint. */
        if (saved_ok && write_nde_ckpt_hdus(fptr, nde_records))
            saved_ok = 0;
        if (saved_ok && write_nde_mask_hdus(fptr, nde_records))
            saved_ok = 0;
        if (saved_ok && write_nde_head_hdus(fptr, nde_records))
            saved_ok = 0;
        /* Embedded star catalogues (nde_cat.h), one binary table per live
         * photometric record that registered one — the file replays PCC/SPCC
         * offline, on any machine. */
        if (saved_ok && write_flis_nde_cat_hdus(fptr, nde_records))
            saved_ok = 0;
        int nb_hdus = 0;
        status = 0;
        if (saved_ok) {
            nb_hdus = count_written_hdus(fptr, &status);
            /* what follows the table; not by name, layers can have any */
            const int nb_states = nb_hdus - first_hist_hdu;
            fits_movabs_hdu(fptr, first_hist_hdu, NULL, &status);
            if (fits_modify_key_lng(fptr, "FLISHEXT", nb_states, NULL, &status)) {
                report_fits_error(status);
                saved_ok = 0;
            }
        }
        if (!sums)
            nb_hdus = 0;
        for (int h = first_hist_hdu; h <= nb_hdus; h++)
            if (fits_movabs_hdu(fptr, h, NULL, &status) || write_sums(fptr, sums))
                saved_ok = 0;
    }
    if (nde_records)
        g_ptr_array_unref(nde_records);
    g_slist_free_full(cards, g_free);

    status = siril_fits_close_written(fptr, tmppath);
    g_slist_free(sorted);

    if (status) {
        report_fits_error(status);
        saved_ok = 0;
    }
    if (saved_ok && g_rename(tmppath, outpath)) {
        siril_log_error(_("FLIS: could not move the saved file into place at %s: %s\n"),
                        outpath, g_strerror(errno));
        saved_ok = 0;
    }
    if (saved_ok) {
        siril_log_message(_("FLIS: saved %d layer(s) to %s\n"),
                          g_slist_length(com.uniq->layers), outpath);
        if (over_damaged) {
            g_string_free(kept->lost, TRUE);
            kept->lost = NULL;
        }
    } else {
        siril_log_error(_("FLIS: save failed, %s was not modified\n"), outpath);
        if (g_unlink(tmppath))
            siril_debug_print("g_unlink() failed (may not exist)\n");
    }

    g_free(tmppath);
    g_free(outpath);
    return saved_ok ? 0 : 1;
}

/* ===================================================================== */
/* Public API — load_flis                                                */
/* ===================================================================== */

static const char *const own_hdus[] = { "FLIS_META", "FLIS_HIST", "FLIS_NDE_CAT", "NDE_BASE", "NDE_CKPT", "NDE_MASK", "NDE_HEAD" };

/* The same as has_parts_of_flis(), without the sizes in the headers: a wrong one hides
 * all that comes after it.  A header begins at a multiple of 2880 bytes, so its cards
 * are found in any case; what is no FITS has none. */
static gboolean file_has_cards_of_flis(fitsfile *fptr) {
    enum { BLOCK = 2880, CARD = 80, NB = 256 };
    char name[FLEN_FILENAME] = { 0 };
    int status = 0;
    LONGLONG header = 0, data = 0, end = 0;
    fits_file_name(fptr, name, &status);
    fits_movabs_hdu(fptr, 1, NULL, &status);
    fits_get_hduaddrll(fptr, &header, &data, &end, &status);
    GFile *file = g_file_new_for_path(name);
    GInputStream *stream = status ? NULL : (GInputStream *)g_file_read(file, NULL, NULL);
    g_object_unref(file);
    if (!stream)
        return TRUE;    /* nobody knows: better not opened than without its layers */

    guchar *buf = g_malloc(NB * BLOCK);
    gsize n = 0;
    gboolean found = FALSE;
    LONGLONG at = 0;
    do {
        if (!g_input_stream_read_all(stream, buf, NB * BLOCK, &n, NULL, NULL))
            found = TRUE;    /* as above */
        for (gsize i = 0; i + CARD <= n && !found; i += CARD) {
            const char *card = (const char *)buf + i;
            if (at + (LONGLONG)i < data)
                continue;    /* a plain image has the keywords of the preview */
            found = !strncmp(card, "FLIS_TYPE=", 10);
            for (int k = 0; k < G_N_ELEMENTS(own_hdus) && !found && !strncmp(card, "EXTNAME = '", 11); k++)
                found = !g_ascii_strncasecmp(card + 11, own_hdus[k], strlen(own_hdus[k]));
        }
        at += n;
    } while (n == NB * BLOCK && !found);
    g_object_unref(stream);
    g_free(buf);
    return found;
}

/* Without a table of layers: whether the file is a damaged one with layers, which must
 * not be taken for its preview, or a plain image with the keywords of a FLIS that a
 * program kept.  Such an image has no other parts of a FLIS. */
static gboolean has_parts_of_flis(fitsfile *fptr) {
    for (int h = 2; ; h++) {
        int status = 0;
        char text[FLEN_VALUE] = { 0 };
        if (fits_movabs_hdu(fptr, h, NULL, &status))
            return file_has_cards_of_flis(fptr);
        if (!fits_read_key(fptr, TSTRING, "FLIS_TYPE", text, NULL, &status))
            return TRUE;
        status = 0;
        fits_read_key(fptr, TSTRING, "EXTNAME", text, NULL, &status);
        for (int i = 0; i < G_N_ELEMENTS(own_hdus); i++)
            if (!g_ascii_strcasecmp(text, own_hdus[i]))
                return TRUE;
    }
}

gboolean flis_fptr_is_flis(fitsfile *fptr) {
    int flag = 0, status = 0, hdu = 1;
    if (fits_read_key(fptr, TLOGICAL, "FLIS", &flag, NULL, &status) || !flag)
        return FALSE;
    fits_get_hdu_num(fptr, &hdu);
    gboolean found = !fits_movnam_hdu(fptr, BINARY_TBL, "FLIS_META", 0, &status) || has_parts_of_flis(fptr);
    status = 0;
    fits_movabs_hdu(fptr, hdu, NULL, &status);
    return found;
}

/* Lightweight probe: TRUE when @filename is a FLIS file (flis_fptr_is_flis()).  Used by the open path to route FLIS files to the
 * gfit-targeting loader (load_flis / readfits FLIS dispatch) rather than the
 * threaded decode-into-a-private-fits worker, which cannot build the layer
 * stack.  Returns FALSE on any open/read error so callers fall back to the
 * normal reader (which then reports the real problem). */
gboolean is_flis_file(const gchar *filename) {
    int status = 0;
    fitsfile *fptr = NULL;
    fits_open_diskfile(&fptr, filename, READONLY, &status);
    if (status)
        return FALSE;
    fits_movabs_hdu(fptr, 1, NULL, &status);
    gboolean is_flis = !status && flis_fptr_is_flis(fptr);
    int close_status = 0;
    fits_close_file(fptr, &close_status);
    return is_flis;
}

static void log_no_table(const char *filename) {
    siril_log_error(_("FLIS: the table of the layers cannot be found in %s. The file is damaged and is not opened\n"), filename);
}

int load_flis(const gchar *filename) {
    int status = 0;
    fitsfile *fptr = NULL;

    /* Open the file without jumping to first image (we need HDU 1 = thumbnail) */
    fits_open_diskfile(&fptr, filename, READONLY, &status);
    if (status) {
        report_fits_error(status);
        return 1;
    }

    /* ----------------------------------------------------------------
     * HDU 1: validate FLIS identification
     * ---------------------------------------------------------------- */
    fits_movabs_hdu(fptr, 1, NULL, &status);
    if (status) { report_fits_error(status); fits_close_file(fptr, &status); return 1; }

    int is_flis = 0;
    fits_read_key(fptr, TLOGICAL, "FLIS", &is_flis, NULL, &status);
    if (status || !is_flis) {
        siril_log_error(_("FLIS: file %s is not a valid FLIS file (no FLIS=T keyword)\n"), filename);
        fits_close_file(fptr, &status);
        return 1;
    }
    status = 0;

    char ver[FLEN_VALUE] = { 0 };
    fits_read_key(fptr, TSTRING, "FLISVER", ver, NULL, &status);
    if (!status && strcmp(ver, FLIS_VERSION_STRING)) {
        siril_log_message(_("FLIS: file version %s differs from implementation version %s\n"),
                          ver, FLIS_VERSION_STRING);
    }
    status = 0;

    /* Read canvas dimensions from FLISSIZX/Y.  Fall back to CANVASW/H
     * for files written by earlier builds.  If neither is present,
     * default-fill from the base layer's dims after the layer loads
     * further down. */
    int canvas_w = 0, canvas_h = 0;
    int s_cw = 0, s_ch = 0;
    fits_read_key(fptr, TINT, "FLISSIZX", &canvas_w, NULL, &s_cw);
    fits_read_key(fptr, TINT, "FLISSIZY", &canvas_h, NULL, &s_ch);
    if (s_cw || s_ch || !canvas_w || !canvas_h) {
        canvas_w = canvas_h = 0;
        int s2x = 0, s2y = 0;
        fits_read_key(fptr, TINT, "CANVASW", &canvas_w, NULL, &s2x);
        fits_read_key(fptr, TINT, "CANVASH", &canvas_h, NULL, &s2y);
        if (s2x || s2y) { canvas_w = 0; canvas_h = 0; }
    }
    /* Header values come from the file: a negative value would wrap to a
     * ~4G canvas via the guint cast, and an absurd positive one drives a
     * giant composite allocation.  Clamp to sane bounds and fall back to
     * the base-layer default-fill when out of range. */
    if (canvas_w < 0 || canvas_h < 0 ||
        canvas_w > (1 << 20) || canvas_h > (1 << 20)) {
        siril_log_warning(_("FLIS: implausible canvas dimensions %dx%d in header, "
                            "using base layer dimensions instead\n"),
                          canvas_w, canvas_h);
        canvas_w = canvas_h = 0;
    }
    /* Optional CANVASBG: "r g b" floats in [0,1].  Default (0,0,0). */
    double canvas_bg_r = 0.0, canvas_bg_g = 0.0, canvas_bg_b = 0.0;
    {
        char bg_str[FLEN_VALUE] = { 0 };
        int s_bg = 0;
        fits_read_key(fptr, TSTRING, "CANVASBG", bg_str, NULL, &s_bg);
        if (!s_bg && bg_str[0]) {
            double r = 0.0, g = 0.0, b = 0.0;
            if (sscanf(bg_str, "%lf %lf %lf", &r, &g, &b) == 3) {
                canvas_bg_r = r; canvas_bg_g = g; canvas_bg_b = b;
            } else {
                siril_log_warning(_("FLIS: malformed CANVASBG '%s'; defaulting to black\n"), bg_str);
            }
        }
    }
    status = 0;

    /* Check ICC flag */
    int icc_present = 0;
    fits_read_key(fptr, TLOGICAL, "FLISICC", &icc_present, NULL, &status);
    status = 0;

    /* NDE history presence flag; absent == false. */
    int nde_flag = 0;
    fits_read_key(fptr, TLOGICAL, "FLISNDE", &nde_flag, NULL, &status);
    status = 0;

    /* ----------------------------------------------------------------
     * Locate the FLIS_META table.  It is at HDU 2 (no ICC) or HDU 3.
     * Verify by EXTNAME in case HDU layout shifted.
     * ---------------------------------------------------------------- */
    int meta_hdu = icc_present ? 3 : 2;
    int nhdus = 0;
    fits_get_num_hdus(fptr, &nhdus, &status);

    /* Verify expected position; fall back to scanning if wrong */
    fits_movabs_hdu(fptr, meta_hdu, NULL, &status);
    if (status) {
        log_no_table(filename);
        fits_close_file(fptr, &status);
        return 1;
    }
    status = 0;

    char extname[FLEN_VALUE] = { 0 };
    fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status);
    status = 0;
    if (g_ascii_strcasecmp(extname, "FLIS_META")) {
        /* Scan remaining HDUs for FLIS_META */
        gboolean found = FALSE;
        for (int h = 2; h <= nhdus; h++) {
            fits_movabs_hdu(fptr, h, NULL, &status); status = 0;
            fits_read_key(fptr, TSTRING, "EXTNAME", extname, NULL, &status); status = 0;
            if (!g_ascii_strcasecmp(extname, "FLIS_META")) {
                meta_hdu = h;
                found = TRUE;
                break;
            }
        }
        if (!found) {
            log_no_table(filename);
            fits_close_file(fptr, &status);
            return 1;
        }
        fits_movabs_hdu(fptr, meta_hdu, NULL, &status);
    }

    /* ----------------------------------------------------------------
     * Read the FLIS_META table
     * ---------------------------------------------------------------- */
    long nrows = 0;
    struct flis_kept *kept = kept_new();
    flis_meta_row_t *meta_rows = read_flis_meta(fptr, &nrows, kept);
    if (!meta_rows) {
        kept_free(kept);
        fits_close_file(fptr, &status);
        return 1;
    }

    /* NDE provenance table: located by EXTNAME scan, like
     * FLIS_META itself.  Unknown OP_IDs load fine; a declared-but-missing
     * table degrades to a warning and an empty history. */
    nde_history *nde_hist = read_flis_hist(fptr, nhdus, filename, kept);
    if (nde_flag && !nde_hist) {
        kept_note_lost(kept, _("the edit history"));
        siril_log_warning(_("FLIS: file declares an NDE history (FLISNDE) but no readable FLIS_HIST table was found\n"));
    }
    /* NDE baselines: read the NDE_BASE HDUs while the file is
     * open, for item_ids that carry a live record.  Adopted into the
     * checkpoint store AFTER nde_history_attach() (attach purges the store).
     * Older files simply have no NDE_BASE HDUs → chains not replayable. */
    pixel_readers readers = { { NULL } };
    GPtrArray *nde_baselines = read_nde_base_hdus(fptr, &readers, nhdus, nde_hist, kept);
    /* NDE output checkpoints: read the NDE_CKPT HDUs while the file
     * is open, for record_ids present in the loaded history.  Adopted into the
     * store AFTER nde_history_attach() (attach purges the store).  Older
     * files simply have no NDE_CKPT HDUs → barriers stay full blockers. */
    GPtrArray *nde_ckpts = read_nde_ckpt_hdus(fptr, &readers, nhdus, nde_hist, kept);
    GPtrArray *nde_masks = nde_hist ? read_nde_mask_hdus(fptr, &readers, nhdus, kept) : NULL;
    GPtrArray *nde_heads = nde_hist ? read_nde_head_hdus(fptr, nhdus) : NULL;
    /* Embedded star catalogues, registered AFTER nde_history_attach() (the
     * attach purges the registry along with the other NDE stores). */
    GPtrArray *nde_cats = read_flis_nde_cat_hdus(fptr, nhdus, nde_hist);
    /* Something can be missing, or be there and belong to nothing or not be readable:
     * the next save would drop it. */
    if (nde_hist && !kept->lost) {
        GHashTable *items = history_items(nde_hist);
        const int used = (nde_baselines ? nde_baselines->len : 0) + (nde_cats ? nde_cats->len : 0)
            + count_used_states(nde_ckpts, items) + count_used_states(nde_masks, items) + count_used_states(nde_heads, items);
        if (used < kept->nb_states)
            note_history_damaged(kept);
        g_hash_table_destroy(items);
    }
    guint nde_hash_scope = 0, nde_hash_present = 0;
    gboolean nde_hash_mismatch = FALSE;

    /* ----------------------------------------------------------------
     * Read ICC profile if present
     * ---------------------------------------------------------------- */
    cmsHPROFILE file_icc = NULL;
    if (icc_present) {
        fits_movabs_hdu(fptr, 2, NULL, &status); status = 0;
        file_icc = read_icc_profile_from_fptr(fptr);
    }

    /* ----------------------------------------------------------------
     * Build the layer list from the metadata table rows.
     *
     * Pass 1: create flis_layer_t for every LAYER row, loading pixel data.
     * Pass 2: attach LMASK and MASK items to their parent layers.
     * ---------------------------------------------------------------- */

    /* FLIS_ID links an item to its HDU, not HDU_INDEX (specification 4.3) */
    hdu_info *hdu_map = scan_hdus(fptr, nhdus, icc_present);
    for (long r = 0; r < nrows; r++) {
        if (g_ascii_strcasecmp(meta_rows[r].item_type, FLIS_TYPE_GROUP))
            meta_rows[r].hdu_index = find_item_hdu(hdu_map, nhdus, &meta_rows[r]);
    }

    /* Map from item_id -> flis_layer_t* for parent lookup */
    GHashTable *id_map = g_hash_table_new(g_direct_hash, g_direct_equal);
    GSList *layers = NULL;
    GSList *groups = NULL;

    /* Pass 0: GROUP rows — build group objects first so layers can reference them */
    for (long r = 0; r < nrows; r++) {
        flis_meta_row_t *row = &meta_rows[r];
        if (g_ascii_strcasecmp(row->item_type, FLIS_TYPE_GROUP))
            continue;
        flis_group_t *grp = flis_group_new(row->layer_name);
        if (!grp) continue;
        grp->item_id    = row->item_id;
        grp->opacity    = row->opacity;
        grp->visible    = row->visible;
        grp->blend_mode = str_to_blend_mode(row->blend_mode);
        /* Route through the shared parser so unrecognised keys
         * are captured for re-emit on save. */
        parse_group_metadata_string(row->metadata, grp);
        groups = g_slist_append(groups, grp);
    }

    /* Pass 1: LAYER rows */
    for (long r = 0; r < nrows; r++) {
        flis_meta_row_t *row = &meta_rows[r];
        if (g_ascii_strcasecmp(row->item_type, FLIS_TYPE_LAYER))
            continue; /* not a LAYER row */

        if (!row->hdu_index) {
            siril_log_warning(_("FLIS: the image of layer '%s' is missing in the file, skipping\n"), row->layer_name);
            kept_note_lost(kept, row->layer_name);
            continue;
        }
        fits *f = load_layer_from_hdu(fptr, &readers, row->hdu_index);
        if (!f) {
            siril_log_warning(
                _("FLIS: failed to load layer '%s' (HDU %d), skipping\n"), row->layer_name, row->hdu_index);
            kept_note_lost(kept, row->layer_name);
            continue;
        }

        flis_layer_t *layer = flis_layer_new(f, row->layer_name);
        if (!layer) { clearfits(f); free(f); continue; }

        if (hdu_is_lossy(fptr, row->hdu_index))
            g_hash_table_add(kept->lossy, GINT_TO_POINTER(row->item_id));
        layer->item_id     = row->item_id;
        layer->layer_order = row->layer_order;
        layer->blend_mode  = str_to_blend_mode(row->blend_mode);
        layer->opacity     = row->opacity;
        layer->visible     = row->visible;
        layer->position_x  = row->position_x;
        layer->position_y  = row->position_y;
        parse_metadata_string(row->metadata, layer);
        layer->group_id = row->group_id;

        layers = g_slist_insert_sorted(layers, layer,
                                       (GCompareFunc)layer_order_cmp);
        g_hash_table_insert(id_map,
                            GINT_TO_POINTER(row->item_id), layer);

        /* External-edit check — only meaningful
         * when the file carries a history.  Absent hashes are legal
         * (compressed saves skip them); mixed presence or a mismatch marks
         * the history stale. */
        if (nde_hist) {
            nde_hash_scope++;
            int s2 = 0;
            char stored_hash[FLEN_VALUE] = { 0 };
            fits_movabs_hdu(fptr, row->hdu_index, NULL, &s2);
            gboolean old_hash = FALSE;
            if (!s2 && read_pixhash(fptr, stored_hash, &old_hash)) {
                nde_hash_present++;
                gchar *actual = old_hash ? flis_pixel_sha256(f) : flis_pixel_hash(f);
                if (!actual || g_ascii_strcasecmp(actual, stored_hash))
                    nde_hash_mismatch = TRUE;
                g_free(actual);
            }
        }
        fits_widen_8bit(f);   /* the hash is of the values in the file */
    }

    /* Assign the file-level ICC profile to the base layer only.
     * The base layer is the first element of the sorted list (lowest
     * layer_order).  For any non-base layer whose HDU happened to carry
     * an embedded ICC profile, warn and discard it — ICC profiles are
     * an image-level concept in FLIS, not a per-layer one. */
    /* Per-fits ICC fields removed.  Any embedded profile that the
     * per-HDU loader picked up was already discarded by the load helper
     * (it only honours profiles when fit == gfit).  ICC state for the
     * FLIS lives on com.uniq and is set further down from file_icc. */

    /* Pass 2: LMASK and MASK rows */
    for (long r = 0; r < nrows; r++) {
        flis_meta_row_t *row = &meta_rows[r];
        gboolean is_lmask = !g_ascii_strcasecmp(row->item_type, FLIS_TYPE_LMASK);
        gboolean is_mask  = !g_ascii_strcasecmp(row->item_type, FLIS_TYPE_MASK);
        if (!is_lmask && !is_mask) continue;

        flis_layer_t *parent = g_hash_table_lookup(id_map,
                                    GINT_TO_POINTER(row->parent_id));
        if (!parent) {
            siril_log_warning(
                _("FLIS: mask '%s' references unknown parent ID %d, skipping\n"), row->layer_name, row->parent_id);
            kept_note_lost(kept, row->layer_name);
            continue;
        }

        if (!row->hdu_index) {
            siril_log_warning(_("FLIS: the image of mask '%s' is missing in the file, skipping\n"), row->layer_name);
            kept_note_lost(kept, row->layer_name);
            continue;
        }

        /* The compose kernel and the display overlay index masks with
         * layer-local indices and carry no per-pixel bounds check, so a
         * wrong-size mask HDU in a corrupt or crafted file would cause
         * out-of-bounds reads.  Enforce the same dimension contract as
         * flis_layer_set_lmask() here. */
        if (is_lmask) {
            layermask_t *lm = load_mask_from_hdu(fptr, &readers, row->hdu_index, FALSE);
            if (!lm)
                siril_log_warning(_("FLIS: failed to load layer mask '%s' (HDU %d), skipping\n"),
                                  row->layer_name, row->hdu_index);
            if (lm && parent->fit &&
                (lm->w != (size_t)parent->fit->rx ||
                 lm->h != (size_t)parent->fit->ry)) {
                siril_log_warning(
                    _("FLIS: layer mask '%s' is %zux%zu but its layer is %ux%u, skipping\n"),
                    row->layer_name, lm->w, lm->h,
                    parent->fit->rx, parent->fit->ry);
                layermask_free(lm);
                lm = NULL;
            }
            if (!lm)
                kept_note_lost(kept, row->layer_name);
            if (lm) {
                layermask_free(parent->lmask); /* replace any existing */
                parent->lmask        = lm;
                parent->lmask_active = read_mask_act_from_hdu(fptr, row->hdu_index);
                /* Adopt the on-disk item id, unless it is the pre-allocation
                 * convention (parent + 10000), which was never an allocation
                 * and would push next_item_id past 10000 for nothing.  Left
                 * at 0 it is renumbered on the next save. */
                parent->lmask_item_id =
                    (row->item_id == parent->item_id + 10000 && !row->metadata[0]) ? 0 : row->item_id;
                g_hash_table_insert(kept->mask_meta, GINT_TO_POINTER(row->item_id), g_strdup(row->metadata));
            }
        } else { /* MASK — processing mask, float */
            layermask_t *pm = load_mask_from_hdu(fptr, &readers, row->hdu_index, TRUE);
            if (!pm)
                siril_log_warning(_("FLIS: failed to load processing mask '%s' (HDU %d), skipping\n"),
                                  row->layer_name, row->hdu_index);
            if (pm && parent->fit &&
                (pm->w != (size_t)parent->fit->rx ||
                 pm->h != (size_t)parent->fit->ry)) {
                siril_log_warning(
                    _("FLIS: processing mask '%s' is %zux%zu but its layer is %ux%u, skipping\n"),
                    row->layer_name, pm->w, pm->h,
                    parent->fit->rx, parent->fit->ry);
                layermask_free(pm);
                pm = NULL;
            }
            if (!pm)
                kept_note_lost(kept, row->layer_name);
            if (pm && parent->fit) {
                /* Wrap into mask_t (Siril's existing processing mask struct) */
                if (parent->fit->mask) {
                    free_mask(parent->fit->mask);
                    parent->fit->mask = NULL;
                }
                mask_t *siril_mask = calloc(1, sizeof(mask_t));
                if (siril_mask) {
                    siril_mask->bitpix   = 32;
                    siril_mask->data     = pm->data;
                    pm->data             = NULL; /* transfer ownership */
                    parent->fit->mask    = siril_mask;
                    parent->pmask_item_id =
                        (row->item_id == parent->item_id + 20000 && !row->metadata[0]) ? 0 : row->item_id;
                    g_hash_table_insert(kept->mask_meta, GINT_TO_POINTER(row->item_id), g_strdup(row->metadata));
                }
                parent->fit->mask_active = read_mask_act_from_hdu(fptr, row->hdu_index);
                layermask_free(pm);
            } else {
                layermask_free(pm);
            }
        }
    }

    /* Whatever else is in the file is written again as it is */
    gint kept_max_id = 0;
    int *kept_at = g_new0(int, nhdus + 1);
    for (long r = 0; r < nrows; r++) {
        const char *type = meta_rows[r].item_type;
        if (meta_rows[r].hdu_index && g_ascii_strcasecmp(type, FLIS_TYPE_LAYER)
                && g_ascii_strcasecmp(type, FLIS_TYPE_LMASK) && g_ascii_strcasecmp(type, FLIS_TYPE_MASK)
                && g_ascii_strcasecmp(type, FLIS_TYPE_GROUP))
            hdu_map[meta_rows[r].hdu_index].used = hdu_map[meta_rows[r].hdu_index].known = FALSE;
    }
    for (int h = 2; h <= nhdus; h++) {
        if (hdu_map[h].role != HDU_OTHER || hdu_map[h].used)
            continue;
        if (hdu_map[h].known) {
            /* the table is damaged: a file with an image of nothing would be, too */
            gchar *what = g_strdup_printf(_("the image in HDU %d"), h);
            siril_log_warning(_("FLIS: the table of layers has no entry for the image in HDU %d, it is not read\n"), h);
            kept_note_lost(kept, what);
            g_free(what);
            continue;
        }
        status = 0;
        if (!fits_movabs_hdu(fptr, h, NULL, &status))
            kept_at[h] = kept_add_hdu(kept, fptr);
        if (!kept_at[h]) {
            siril_log_warning(_("FLIS: HDU %d, which is not of a known type, could not be read\n"), h);
            kept_note_lost(kept, _("data of another program"));
        } else if (hdu_map[h].has_id)
            kept_max_id = MAX(kept_max_id, hdu_map[h].flis_id);
    }
    status = 0;
    for (long r = 0; r < nrows; r++) {
        flis_meta_row_t *row = &meta_rows[r];
        if (!g_ascii_strcasecmp(row->item_type, FLIS_TYPE_LAYER) || !g_ascii_strcasecmp(row->item_type, FLIS_TYPE_GROUP)
                || !g_ascii_strcasecmp(row->item_type, FLIS_TYPE_LMASK) || !g_ascii_strcasecmp(row->item_type, FLIS_TYPE_MASK))
            continue;
        siril_log_message(_("FLIS: '%s' is of the unknown type %s, it is not shown but kept in the file\n"),
                          row->layer_name, row->item_type);
        flis_meta_row_t copy = *row;
        row->metadata = NULL;
        copy.hdu_index = kept_at[row->hdu_index];
        g_array_append_val(kept->rows, copy);
        kept_max_id = MAX(kept_max_id, row->item_id);
    }
    g_free(kept_at);

    g_hash_table_destroy(id_map);
    g_free(hdu_map);
    for (long r = 0; r < nrows; r++)
        g_free(meta_rows[r].metadata);
    free(meta_rows);
    pixel_readers_close(&readers);
    fits_close_file(fptr, &status);

    if (!layers) {
        siril_log_error(_("FLIS: no layers loaded from %s\n"), filename);
        if (file_icc) cmsCloseProfile(file_icc);
        /* Group rows may have parsed even though every layer HDU
         * failed — free them or they leak on this path. */
        g_slist_free_full(groups, (GDestroyNotify)flis_group_free);
        kept_free(kept);
        nde_history_free(nde_hist);
        if (nde_baselines) g_ptr_array_unref(nde_baselines);
        if (nde_ckpts) g_ptr_array_unref(nde_ckpts);
        if (nde_masks) g_ptr_array_unref(nde_masks);
        if (nde_heads) g_ptr_array_unref(nde_heads);
        if (nde_cats) g_ptr_array_unref(nde_cats);
        return 1;
    }

    /* ----------------------------------------------------------------
     * Populate com.uniq
     * ---------------------------------------------------------------- */
    if (!com.uniq)
        nde_checkpoint_attach_current(g_new0(single, 1));
    else
        undo_flush();	/* those states are of the layers being replaced */
    /* The structure that gfit points at stays, with its lock: other threads may
     * have the pointer, or wait for the lock.  Unless it is a layer that goes
     * with the stack, the active layer moves into it. */
    fits *kept_gfit = g_atomic_pointer_get(&gfit);
    if (kept_gfit && !flis_layer_get_by_fit(kept_gfit)) {
        flis_layer_t *active = layers->data;
        fits *spare = active->fit;
        swap_into_gfit(spare);
        active->fit = kept_gfit;
        clearfits(spare);
        free(spare);
    }
    /* the panel and the display may look at the image at any time */
    flis_stack_writer_lock();
    flis_free_layers(com.uniq);

    g_free(com.uniq->filename);
    com.uniq->filename  = g_strdup(filename);
    com.uniq->fileexist = TRUE;
    com.uniq->file_is_flis = TRUE;
    com.uniq->layers    = layers;
    com.uniq->groups    = groups;
    com.uniq->flis_kept = kept;
    /* What each layer looks like now is where its history starts, unless
     * the history loaded below says otherwise (nde_compositing.h). */
    for (GSList *l = layers; l; l = l->next)
        flis_layer_mark_compositing_base(l->data);
    com.uniq->next_item_id = 1; /* will be set properly below */

    /* ICC profile (image-level — see icc_profile.h accessors) lives
     * on com.uniq; no fits carries ICC state. */
    if (com.uniq->icc_profile) {
        cmsCloseProfile(com.uniq->icc_profile);
        com.uniq->icc_profile = NULL;
    }
    if (file_icc) {
        com.uniq->icc_profile  = copyICCProfile(file_icc);
        com.uniq->color_managed = TRUE;
        cmsCloseProfile(file_icc);
        file_icc = NULL;
    } else {
        com.uniq->color_managed = FALSE;
    }

    /* Find the highest item_id to seed next_item_id */
    gint max_id = kept_max_id;
    for (GSList *l = layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay->item_id > max_id) max_id = lay->item_id;
        /* Mask ids come from the same counter, so they bound it too. */
        if (lay->lmask_item_id > max_id) max_id = lay->lmask_item_id;
        if (lay->pmask_item_id > max_id) max_id = lay->pmask_item_id;
    }
    for (GSList *g = groups; g; g = g->next) {
        flis_group_t *grp = (flis_group_t *)g->data;
        if (grp->item_id > max_id) max_id = grp->item_id;
    }
    /* The history bounds it too, and it must: an item a composite consumed
     * has no layer left to be found among the above, so seeding from the live
     * document alone would hand its id out again and let a new layer inherit
     * a dead one's provenance.  Read before nde_history_attach() below. */
    gint hist_max = nde_history_max_item_id(nde_hist);
    if (hist_max > max_id) max_id = hist_max;
    com.uniq->next_item_id = max_id + 1;

    /* Set active layer to the base (index 0 = lowest layer_order after sort) */
    uniq_set_active_layer(com.uniq, 0);

    /* Commit canvas dimensions and background to com.uniq.  If neither
     * FLISSIZX/Y nor CANVASW/H was found on disk (pre-canvas-stage file)
     * default-fill from the base layer's pixel dims, matching the
     * historical implicit canvas == base convention. */
    if (!canvas_w || !canvas_h) {
        flis_layer_t *base = (flis_layer_t *)com.uniq->layers->data;
        if (base && base->fit) {
            canvas_w = (int)base->fit->rx;
            canvas_h = (int)base->fit->ry;
        }
    }
    com.uniq->canvas_w    = (guint)canvas_w;
    com.uniq->canvas_h    = (guint)canvas_h;
    com.uniq->canvas_bg_r = canvas_bg_r;
    com.uniq->canvas_bg_g = canvas_bg_g;
    com.uniq->canvas_bg_b = canvas_bg_b;
    flis_stack_writer_unlock();

    /* Install the loaded provenance (also clears any previous document's
     * log when nde_hist is NULL — this load path reuses com.uniq). */
    if (nde_hist) {
        nde_hist->stale = nde_hash_mismatch ||
                          (nde_hash_present > 0 && nde_hash_present < nde_hash_scope);
        if (nde_hist->stale)
            siril_log_warning(_("FLIS: layer pixels were modified outside the recorded history\n"));
    }
    nde_history_attach(nde_hist);
    /* The layers were marked with the compositing state they were loaded
     * with; where the history records what they started from, that wins. */
    nde_compositing_adopt_recorded_bases();

    /* Adopt the persisted baselines into the (freshly purged) checkpoint
     * store — AFTER attach, since attach purges it.  Only baselines for
     * item_ids with a live record were read (read_nde_base_hdus). */
    if (nde_baselines) {
        for (guint i = 0; i < nde_baselines->len; i++) {
            nde_base_load_t *b = g_ptr_array_index(nde_baselines, i);
            nde_seed_keywords(b->fit, b->item_id);
            nde_state st = { .pix = b->fit, .pos_x = b->pos_x,
                             .pos_y = b->pos_y, .has_pos = b->has_pos };
            nde_checkpoint_baseline_adopt(&st, b->item_id);
        }
        g_ptr_array_unref(nde_baselines);
    }

    /* Adopt the persisted output checkpoints — also AFTER attach,
     * since attach purges the store.  Only checkpoints for record_ids present
     * in the loaded history were read (read_nde_ckpt_hdus). */
    if (nde_ckpts) {
        for (guint i = 0; i < nde_ckpts->len; i++) {
            nde_ckpt_load_t *c = g_ptr_array_index(nde_ckpts, i);
            nde_seed_keywords(c->fit, c->item_id);
            nde_state st = { .pix = c->fit, .pos_x = c->pos_x,
                             .pos_y = c->pos_y, .has_pos = c->has_pos };
            nde_checkpoint_output_adopt(&st, c->record_id, c->item_id);
        }
        g_ptr_array_unref(nde_ckpts);
    }
    if (nde_masks) {
        /* the store calculates the checksum again: a mask that was changed in
         * the file is not the one that the step names */
        for (guint i = 0; i < nde_masks->len; i++) {
            nde_ckpt_load_t *c = g_ptr_array_index(nde_masks, i);
            nde_mask_state_store(c->fit, c->item_id, c->record_id);
        }
        g_ptr_array_unref(nde_masks);
        nde_mask_states_collect();
    }
    nde_masks_adopt_legacy();
    if (nde_heads) {
        for (guint i = 0; i < nde_heads->len; i++) {
            const nde_ckpt_load_t *c = g_ptr_array_index(nde_heads, i);
            if (c->fit)
                nde_checkpoint_header_store(c->fit, c->item_id);
        }
        g_ptr_array_unref(nde_heads);
    }

    /* Register the embedded star catalogues — after attach for the same
     * reason (attach purges the registry). */
    if (nde_cats) {
        for (guint i = 0; i < nde_cats->len; i++) {
            nde_cat_load_t *c = g_ptr_array_index(nde_cats, i);
            nde_cat_register(c->record_id, c->cat);
            c->cat = NULL;   /* ownership moved to the registry */
        }
        g_ptr_array_unref(nde_cats);
    }

    /* The text of each header, once, for the time when the layer is shown.  With the
     * steps of the history, as after a change: hence at the end.  Other threads only
     * read that of the image which is shown. */
    gui_iface.set_suppress_redraws(TRUE);
    g_rw_lock_writer_lock(&gfit->rwlock);
    for (GSList *l = layers; l; l = l->next)
        update_fits_header(((flis_layer_t *)l->data)->fit);
    g_rw_lock_writer_unlock(&gfit->rwlock);
    gui_iface.set_suppress_redraws(FALSE);

    siril_log_message(_("FLIS: loaded %d layer(s) from %s (%dx%d canvas)\n"),
                      g_slist_length(layers), filename, canvas_w, canvas_h);
    if (kept->lost) {
        kept->lost_from = g_canonicalize_filename(filename, NULL);
        siril_log_warning(_("FLIS: the image is not complete, these could not be read from %s: %s\n"),
                          filename, kept->lost->str);
    }
    return 0;
}

/* ===================================================================== */
/* Internal helpers shared by layer management functions                 */
/* ===================================================================== */

/*
 * Emit an ISO 8601 UTC timestamp string into a heap-allocated gchar*.
 * Returns a g_malloc'd string; caller must g_free().
 */
static gchar *flis_now_iso8601(void) {
    GDateTime *now = g_date_time_new_now_utc();
    gchar *s = g_date_time_format_iso8601(now);
    g_date_time_unref(now);
    return s;
}

gboolean flis_lock_refuses_op(const flis_layer_t *layer, const char *what) {
    if (!layer || !layer->locked || processing_is_reserved_for_replay())
        return FALSE;
    siril_log_error(_("%s: layer '%s' is locked, unlock it first\n"),
                    what ? what : _("This operation"),
                    layer->layer_name ? layer->layer_name : "?");
    return TRUE;
}

gboolean flis_locks_refuse_op(GSList *layers, const char *what) {
    if (!is_current_image_flis() || !com.uniq)
        return FALSE;
    for (GSList *l = layers ? layers : com.uniq->layers; l; l = l->next)
        if (flis_lock_refuses_op((const flis_layer_t *)l->data, what))
            return TRUE;
    return FALSE;
}

gboolean flis_fit_lock_refuses_op(const fits *fit, const char *what) {
    /* An insertion asked when it started, and may show an image that is not the one of
     * its layer.  Another layer that is selected meanwhile is asked for. */
    if (!is_current_image_flis() || nde_true_image((fits *)fit) != fit)
        return FALSE;
    return flis_lock_refuses_op(flis_layer_get_by_fit(fit), what);
}

/*
 * Re-sort com.uniq->layers by layer_order and re-sync the active_layer
 * index so it still points at the same flis_layer_t* after sorting:
 * @keep_active is the layer that was active before the change, which is not
 * always the one that was moved.
 * Must be called after any operation that modifies layer_order values.
 */
static void flis_resort_layers(flis_layer_t *keep_active) {
    com.uniq->layers = g_slist_sort(com.uniq->layers,
                                    (GCompareFunc)layer_order_cmp);
    if (keep_active) {
        gint idx = flis_layer_get_index(keep_active);
        if (idx >= 0)
            uniq_set_active_layer(com.uniq, idx);
    }
}

/* The same, for callers that changed layer_order values only: the index still
 * names the active layer until the list is sorted. */
void flis_sort_layer_stack(void) {
    if (!com.uniq || !com.uniq->layers) return;
    flis_layer_t *active = flis_active_layer();
    flis_resort_layers(active);
}

/* Free the slot @order: walk the sorted list and shift the run of layers
 * occupying consecutive orders from there up by one. */
static void flis_make_room_above(gint order) {
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || lay->layer_order < order) continue;
        if (lay->layer_order > order) break;
        lay->layer_order++;
        order++;
    }
}

/*
 * Return the maximum layer_order value currently in the stack, or 0 if
 * the stack is empty.  Used when appending a new layer at the top.
 */
static gint flis_max_layer_order(void) {
    gint max = 0;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay->layer_order > max)
            max = lay->layer_order;
    }
    return max;
}

/* ===================================================================== */
/* Layer lookup helpers                                                  */
/* ===================================================================== */

flis_layer_t *flis_active_layer(void) {
    if (!com.uniq || !com.uniq->layers)
        return NULL;
    return (flis_layer_t *)g_slist_nth_data(com.uniq->layers,
                                             com.uniq->active_layer);
}

fits *flis_active_layer_fit(void) {
    flis_layer_t *lay = flis_active_layer();
    return lay ? lay->fit : NULL;
}

guint flis_composite_naxes2(void) {
    /* The FLIS display composite is always built as RGB (3 channels),
     * regardless of whether the individual layers are mono.  Return 3 for
     * any FLIS image so that ICC profile channel-count checks are performed
     * against the composite rather than the (potentially mono) base layer. */
    if (is_current_image_flis())
        return 3;
    return gfit ? (guint)gfit->naxes[2] : 1;
}

gboolean flis_composite_is_chromatic(void) {
    /* "Chromatic" = the displayed composite is not equivalent to a mono
     * image broadcast to three channels.  An all-mono, no-tint (or only
     * greyscale-tint) FLIS produces R=G=B everywhere and so should still
     * present mono-style GUI controls (single-channel histogram, mono
     * vport tab) even though the composite buffer happens to be 3-channel.
     *
     * Any RGB layer brings chromaticity unconditionally.  A mono layer
     * with LAYER_COLOR tint contributes chroma only when the tint vector
     * is not greyscale (i.e. R != G or G != B) — a (0.5, 0.5, 0.5) tint
     * is just a brightness scalar. */
    if (!is_current_image_flis() || !com.uniq) return FALSE;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        if (lay->fit->naxes[2] >= 3)
            return TRUE;
        if (lay->has_tint &&
            (lay->layer_tint.r != lay->layer_tint.g ||
             lay->layer_tint.g != lay->layer_tint.b))
            return TRUE;
    }
    return FALSE;
}

/* Luminance-weighted collapse of three planar channels into one.
 * Uses Rec. 709 coefficients (0.2126 R + 0.7152 G + 0.0722 B). */
static void collapse_rgb_to_mono_float(float *r, float *g, float *b,
                                       float *out, size_t npixels) {
    for (size_t i = 0; i < npixels; i++)
        out[i] = 0.2126f * r[i] + 0.7152f * g[i] + 0.0722f * b[i];
}

static void collapse_rgb_to_mono_word(WORD *r, WORD *g, WORD *b,
                                      WORD *out, size_t npixels) {
    for (size_t i = 0; i < npixels; i++)
        out[i] = (WORD)(0.2126f * r[i] + 0.7152f * g[i] + 0.0722f * b[i] + 0.5f);
}

gboolean flis_convert_layers_icc(GSList *layers, cmsHPROFILE old_profile, cmsHPROFILE new_profile,
                                 cmsUInt32Number intent, cmsUInt32Number flags) {
    if (!old_profile || !new_profile) return FALSE;

    gboolean threaded = !processing_is_job_active();

    cmsUInt32Number rgb_float_type = get_planar_formatter_type(cmsSigRgbData, DATA_FLOAT, FALSE);
    cmsUInt32Number rgb_word_type  = get_planar_formatter_type(cmsSigRgbData, DATA_USHORT, FALSE);

    /* Build a single RGB→RGB transform, reused for every layer. */
    cmsHTRANSFORM xform_float = cmsCreateTransformTHR(
        threaded ? com.icc.context_threaded : com.icc.context_single,
        old_profile, rgb_float_type, new_profile, rgb_float_type,
        intent, flags);
    cmsHTRANSFORM xform_word = cmsCreateTransformTHR(
        threaded ? com.icc.context_threaded : com.icc.context_single,
        old_profile, rgb_word_type, new_profile, rgb_word_type,
        intent, flags);
    /* Packed interleaved transform for tint vectors (3 floats, single pixel).
     * The tint is defined as linear-light values, but we feed it through the
     * same ICC transform as the image data.  For values at 0.0 and 1.0 this
     * is exact; for intermediate values the TRC error is small and acceptable
     * for typical narrowband tint ratios. */
    cmsHTRANSFORM xform_tint = cmsCreateTransformTHR(
        threaded ? com.icc.context_threaded : com.icc.context_single,
        old_profile, TYPE_RGB_FLT, new_profile, TYPE_RGB_FLT,
        intent, flags);

    for (GSList *l = layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        fits *fit = lay->fit;
        size_t npixels = (size_t)fit->rx * fit->ry;
        cmsHTRANSFORM xform = (fit->type == DATA_FLOAT) ? xform_float : xform_word;
        if (!xform) continue;

        cmsUInt32Number dsize       = (fit->type == DATA_FLOAT) ? sizeof(float) : sizeof(WORD);
        cmsUInt32Number bytesperline  = fit->rx * dsize;
        cmsUInt32Number bytesperplane = npixels * dsize;

        if (fit->naxes[2] >= 3) {
            /* RGB layer: transform in-place. */
            void *data = (fit->type == DATA_FLOAT) ? (void *)fit->fdata : (void *)fit->data;
            cmsDoTransformLineStride(xform, data, data, fit->rx, fit->ry,
                                     bytesperline, bytesperline,
                                     bytesperplane, bytesperplane);
        } else {
            /* Mono layer: broadcast to 3 RGB planes, transform, collapse. */
            void *tmp = g_malloc(npixels * 3 * dsize);
            if (fit->type == DATA_FLOAT) {
                float *mono  = fit->fdata;
                float *tr    = (float *)tmp;
                float *tg    = tr + npixels;
                float *tb    = tg + npixels;
                for (size_t i = 0; i < npixels; i++)
                    tr[i] = tg[i] = tb[i] = mono[i];
                cmsDoTransformLineStride(xform, tmp, tmp, fit->rx, fit->ry,
                                         bytesperline, bytesperline,
                                         bytesperplane, bytesperplane);
                collapse_rgb_to_mono_float(tr, tg, tb, mono, npixels);
            } else {
                WORD *mono = fit->data;
                WORD *tr   = (WORD *)tmp;
                WORD *tg   = tr + npixels;
                WORD *tb   = tg + npixels;
                for (size_t i = 0; i < npixels; i++)
                    tr[i] = tg[i] = tb[i] = mono[i];
                cmsDoTransformLineStride(xform, tmp, tmp, fit->rx, fit->ry,
                                         bytesperline, bytesperline,
                                         bytesperplane, bytesperplane);
                collapse_rgb_to_mono_word(tr, tg, tb, mono, npixels);
            }
            g_free(tmp);

            /* Convert the tint to the new colorspace.  The tint encodes the
             * colour direction of the layer in the source space; leaving it
             * unchanged after an ICC conversion would produce the wrong hue
             * (e.g. an sRGB-green tint rendered as Rec2020-green is far
             * outside sRGB gamut and appears very wrong on a standard display).
             *
             * The relative-colorimetric transform can produce out-of-gamut
             * values when the source-space tint sits outside the destination
             * gamut (e.g. Rec2020 green (0,1,0) → sRGB ≈ (-0.59, 1.13, -0.10)).
             * Those values break the SCREEN/blend math downstream — the
             * (1 - source) factor inverts sign and the composite picks up a
             * cyan/teal cast instead of the green the user expects.  Clamp
             * into [0, 1]: a no-op for in-gamut tints, and for out-of-gamut
             * tints it lands on the same primary the monitor would have
             * displayed via the proofing transform anyway. */
            if (lay->has_tint && xform_tint) {
                float tint_in[3]  = { (float)lay->layer_tint.r,
                                      (float)lay->layer_tint.g,
                                      (float)lay->layer_tint.b };
                float tint_out[3] = { 0.f, 0.f, 0.f };
                cmsDoTransform(xform_tint, tint_in, tint_out, 1);
                lay->layer_tint.r = (double)CLAMP(tint_out[0], 0.0f, 1.0f);
                lay->layer_tint.g = (double)CLAMP(tint_out[1], 0.0f, 1.0f);
                lay->layer_tint.b = (double)CLAMP(tint_out[2], 0.0f, 1.0f);
            }
        }
    }

    const gboolean possible = xform_float && xform_word && xform_tint;
    if (xform_float) cmsDeleteTransform(xform_float);
    if (xform_word)  cmsDeleteTransform(xform_word);
    if (xform_tint)  cmsDeleteTransform(xform_tint);

    /* Profile bookkeeping is now on com.uniq, not per-layer.  The caller
     * (icc_convert_to_hook) calls siril_colorspace_transform after this
     * which lands the new profile via current_image_set_icc_profile. */
    return possible;
}

/* flis_update_layer_offset_after_crop:
 *
 * Must be called immediately after a crop operation has been applied to gfit
 * (i.e. after the pixel data has been trimmed and gfit->rx/ry updated) when
 * a FLIS image is loaded.
 *
 * @sel_x, @sel_y: top-left of the crop selection in canvas coordinates
 *                 (i.e. com.selection.x and com.selection.y before the crop)
 *
 * Every layer is equivalent — no special case for the
 * base.  Cropping a layer leaves the data sitting at the selection top-left
 * in canvas coords; set position_x = sel_x, position_y = sel_y.  To shrink
 * the canvas to a region, use the separate flis_canvas_crop operation.
 */
void flis_layer_offset_after_crop(gint *pos_x, gint *pos_y, gint sel_x, gint sel_y) {
    if (!pos_x || !pos_y) return;
    *pos_x = sel_x;
    *pos_y = sel_y;
}

void flis_layer_offset_recentre(gint *pos_x, gint *pos_y,
                                gint old_rx, gint old_ry,
                                gint new_rx, gint new_ry) {
    if (!pos_x || !pos_y) return;
    *pos_x += (old_rx - new_rx) / 2;
    *pos_y += (old_ry - new_ry) / 2;
}

void flis_update_layer_offset_after_crop(gint sel_x, gint sel_y) {
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return;

    flis_layer_t *active = flis_active_layer();
    if (!active) return;

    flis_layer_offset_after_crop(&active->position_x, &active->position_y,
                                 sel_x, sel_y);

    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: layer offset updated after crop (sel %d,%d)\n",
                      sel_x, sel_y);
}

/* flis_update_layer_offset_after_resize:
 *
 * Must be called immediately after a resize operation has been applied to gfit
 * (i.e. after the pixel data has been scaled and gfit->rx/ry updated) when
 * a FLIS image is loaded.
 *
 * @old_rx, @old_ry: layer dimensions before the resize
 * @new_rx, @new_ry: layer dimensions after the resize
 *
 * The layer's pixel data changes size but its centre on the canvas
 * stays fixed.  position_x/y are adjusted by half the dimension delta so
 * the centre is preserved.  Use flis_canvas_resize for canvas-scoped
 * resizing.
 */
void flis_update_layer_offset_after_resize(gint old_rx, gint old_ry,
                                           gint new_rx, gint new_ry) {
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return;

    flis_layer_t *active = flis_active_layer();
    if (!active) return;

    flis_layer_offset_recentre(&active->position_x, &active->position_y,
                               old_rx, old_ry, new_rx, new_ry);

    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: layer offset updated after resize (%dx%d -> %dx%d)\n",
                      old_rx, old_ry, new_rx, new_ry);
}

/* flis_update_layer_offset_after_rotate:
 *
 * Must be called immediately after a rotation operation has been applied to
 * gfit (i.e. after the pixel data has been transformed and gfit->rx/ry
 * updated) when a FLIS image is loaded.
 *
 * @old_rx, @old_ry: layer dimensions before the rotation
 * @new_rx, @new_ry: layer dimensions after the rotation
 * @angle:           rotation angle in degrees (positive = CCW in Siril convention)
 *
 * The layer's pixel data is rotated but its centre on the canvas stays
 * fixed.  position_x/y are adjusted by half the dimension delta so the
 * centre is preserved.  @angle is unused for this per-layer helper (the
 * pixel transform itself has already happened); it is retained in the
 * signature so callers don't have to change.  Use flis_canvas_rotate for
 * canvas-scoped rotation that re-anchors every layer.
 */
void flis_update_layer_offset_after_rotate(gint old_rx, gint old_ry,
                                           gint new_rx, gint new_ry,
                                           double angle) {
    (void)angle;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return;

    flis_layer_t *active = flis_active_layer();
    if (!active) return;

    flis_layer_offset_recentre(&active->position_x, &active->position_y,
                               old_rx, old_ry, new_rx, new_ry);

    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: layer offset updated after rotate (%dx%d -> %dx%d)\n",
                      old_rx, old_ry, new_rx, new_ry);
}

/* flis_update_all_layer_offsets_after_rotate:
 *
 * Group-rotation variant: rotates the centre of EVERY non-base layer around
 * the old canvas centre and maps it onto the new canvas.  Used when an entire
 * layer group (which may include the base layer) has been rotated, so the
 * "active layer" reported by flis_active_layer() is the group node rather than
 * any individual layer.
 *
 * Non-group members that are NOT in the rotated set also need their canvas
 * positions updated here because the canvas itself has rotated.
 */
void flis_update_all_layer_offsets_after_rotate(gint old_rx, gint old_ry,
                                                gint new_rx, gint new_ry,
                                                double angle) {
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return;
    if (old_rx == new_rx && old_ry == new_ry && angle == 0.0) return;

    double rad   = angle * M_PI / 180.0;
    double cos_a = cos(rad);
    double sin_a = sin(rad);
    double ocx   = old_rx / 2.0;
    double ocy   = old_ry / 2.0;

    for (GSList *l = com.uniq->layers->next; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        double cx  = lay->position_x + lay->fit->rx / 2.0;
        double cy  = lay->position_y + lay->fit->ry / 2.0;
        double dx  = cx - ocx;
        double dy  = cy - ocy;
        double new_cx = new_rx / 2.0 + dx * cos_a - dy * sin_a;
        double new_cy = new_ry / 2.0 + dx * sin_a + dy * cos_a;
        lay->position_x = (gint)round(new_cx - lay->fit->rx / 2.0);
        lay->position_y = (gint)round(new_cy - lay->fit->ry / 2.0);
    }
    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: all layer offsets updated after group rotate (%.2f deg, %dx%d -> %dx%d)\n",
                      angle, old_rx, old_ry, new_rx, new_ry);
}

/* Mirroring a layer about its own centre doesn't change the layer's
 * canvas position, since the centre is invariant under reflection.  These
 * helpers just invalidate the composite so the next redraw picks up the
 * new pixel data; use flis_canvas_mirrorx / _mirrory for canvas-scoped
 * mirroring that flips every layer's position too. */
void flis_update_layer_offset_after_mirrorx(void) {
    if (!is_current_image_flis() || !com.uniq) return;
    gui_iface.flis_invalidate_composite();
}

void flis_update_layer_offset_after_mirrory(void) {
    if (!is_current_image_flis() || !com.uniq) return;
    gui_iface.flis_invalidate_composite();
}

/* =====================================================================
 * Canvas-scoped operations.
 *
 * Each updates com.uniq->canvas_w/h AND every layer's position_x/y
 * (layer pixel data is not touched).  Composite invalidated; layers
 * touched-modified for save bookkeeping.
 * ===================================================================== */

/* Start the parameters of a canvas record: the new size of the canvas, and the
 * one it had before all the steps of the history (nde_canvas_size_at()).
 * @old_w x @old_h is the size before this step. */
static GString *flis_canvas_kv(guint old_w, guint old_h) {
    gint w = (gint)old_w, h = (gint)old_h;
    nde_canvas_first_size(&w, &h);
    GString *kv = nde_kv_start();
    nde_kv_add_int(kv, "w", com.uniq->canvas_w);
    nde_kv_add_int(kv, "h", com.uniq->canvas_h);
    nde_kv_add_int(kv, "w0", w);
    nde_kv_add_int(kv, "h0", h);
    return kv;
}

/* Add @lay to @placed, the layers whose replay starts from a position on the
 * old canvas, and so has to repeat what the canvas does (nde_canvas_moves()). */
static void flis_placed_add(GString *placed, const flis_layer_t *lay) {
    if (nde_item_starts_at_place(lay->item_id))
        g_string_append_printf(placed, "%s%d", placed->len ? "," : "", lay->item_id);
}

/* NDE provenance of an operation on the canvas.  Takes @kv and
 * @placed. */
static gint64 flis_canvas_record(const char *op_id, GString *kv, GString *placed,
                                 const char *summary) {
    if (placed->len)
        nde_kv_add_str(kv, "placed", placed->str);
    g_string_free(placed, TRUE);
    return nde_capture_structural(op_id, NDE_SCOPE_CANVAS, -1,
                                  nde_kv_end(kv), summary);
}

/* The same for a change of size that shifted every layer by (@dx, @dy). */
static gint64 flis_canvas_record_shift(const char *op_id, guint old_w, guint old_h,
                                       gint dx, gint dy, const char *summary) {
    GString *kv = flis_canvas_kv(old_w, old_h);
    nde_kv_add_int(kv, "dx", dx);
    nde_kv_add_int(kv, "dy", dy);
    GString *placed = g_string_new(NULL);
    for (GSList *l = com.uniq->layers; l; l = l->next)
        if (l->data)
            flis_placed_add(placed, l->data);
    return flis_canvas_record(op_id, kv, placed, summary);
}

int flis_canvas_prepare_undo(const char *label, historic **undo) {
    return undo_prepare_flis_layers(com.uniq->layers, NULL,
                                    UNDO_POSITION | UNDO_CANVAS, label, undo);
}

void flis_canvas_conclude_undo(historic *undo, int ret) {
    if (ret)
        undo_discard(undo);
    else if (undo)
        undo_commit_recorded(undo);
    else    /* what was saved before is for the old places */
        undo_forget_placement();
}

/* Internal canvas-resize primitive: records nothing, each operation built on
 * it captures its own record. */
static int flis_canvas_resize_impl(guint new_w, guint new_h, gint dx, gint dy) {
    if (!is_current_image_flis() || !com.uniq) return 1;
    if (new_w == 0 || new_h == 0) {
        siril_log_error(_("FLIS: canvas dimensions must be positive (got %ux%u)\n"),
                        new_w, new_h);
        return 1;
    }
    com.uniq->canvas_w = new_w;
    com.uniq->canvas_h = new_h;
    if (dx != 0 || dy != 0) {
        for (GSList *l = com.uniq->layers; l; l = l->next) {
            flis_layer_t *lay = (flis_layer_t *)l->data;
            if (!lay) continue;
            lay->position_x += dx;
            lay->position_y += dy;
            flis_layer_touch_modified(lay);
        }
    }
    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: canvas resized to %ux%u (layer shift %d,%d)\n",
                      new_w, new_h, dx, dy);
    return 0;
}

int flis_canvas_resize(guint new_w, guint new_h, gint dx, gint dy) {
    if (nde_history_edit_refuses_op(_("Resizing the canvas"))) return 1;
    const guint old_w = flis_canvas_rx(), old_h = flis_canvas_ry();
    if (flis_canvas_resize_impl(new_w, new_h, dx, dy)) return 1;
    flis_canvas_record_shift("canvas.resize", old_w, old_h, dx, dy, _("Resize canvas"));
    return 0;
}

int flis_canvas_fit_to_layers(gboolean include_invisible) {
    if (nde_history_edit_refuses_op(_("Fitting the canvas to the layers"))) return 1;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;

    gboolean any = FALSE;
    gint min_x = 0, min_y = 0, max_x = 0, max_y = 0;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        if (!include_invisible && !lay->visible) continue;
        gint x0 = lay->position_x;
        gint y0 = lay->position_y;
        gint x1 = x0 + (gint)lay->fit->rx;
        gint y1 = y0 + (gint)lay->fit->ry;
        if (!any) {
            min_x = x0; min_y = y0; max_x = x1; max_y = y1; any = TRUE;
        } else {
            if (x0 < min_x) min_x = x0;
            if (y0 < min_y) min_y = y0;
            if (x1 > max_x) max_x = x1;
            if (y1 > max_y) max_y = y1;
        }
    }
    if (!any) {
        siril_log_warning(_("FLIS: canvas_fit_to_layers — no eligible layers\n"));
        return 1;
    }
    gint new_w = max_x - min_x;
    gint new_h = max_y - min_y;
    if (new_w <= 0 || new_h <= 0) {
        siril_log_warning(_("FLIS: canvas_fit_to_layers — empty bounding box\n"));
        return 1;
    }
    /* Shift every layer so the bbox sits at the new canvas origin. */
    const guint old_w = flis_canvas_rx(), old_h = flis_canvas_ry();
    int rv = flis_canvas_resize_impl((guint)new_w, (guint)new_h, -min_x, -min_y);
    if (rv == 0)
        flis_canvas_record_shift("canvas.fit", old_w, old_h, -min_x, -min_y,
                                 _("Fit canvas to layers"));
    return rv;
}

/* What replays of @layers start from, before their pixels are changed */
static gboolean store_baselines(nde_stored *s, GSList *layers) {
    if (processing_is_reserved_for_replay()) return TRUE;
    for (GSList *l = layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (lay && lay->fit && !nde_store_baseline(s, lay->fit, lay->item_id))
            return FALSE;
    }
    return TRUE;
}

/* Without an undo entry, for the undo of the steps before */
static gboolean keep_lmasks(GSList *layers) {
    for (GSList *l = layers; l; l = l->next)
        if (l->data && !undo_keep_lmask((const flis_layer_t *)l->data))
            return FALSE;
    return TRUE;
}

/* What one layer becomes in a crop of the whole document. */
typedef struct {
    gint              item_id;
    fits             *pix;           /* cropped copy; after the commit, the old pixels */
    layermask_t      *lmask;         /* same */
    gint              old_x, old_y;
    guint             old_rx, old_ry;
    gint              x, y;          /* new position, on the old canvas */
    struct crop_args *op;            /* the crop in layer coordinates */
} crop_part;

static void crop_part_free(gpointer ptr) {
    crop_part *p = ptr;
    if (p->pix) {
        clearfits(p->pix);
        free(p->pix);
    }
    layermask_free(p->lmask);
    if (p->op)
        free_crop_args(p->op);
    g_free(p);
}

/* The part of @fit to keep for the canvas area @keep (both in layer
 * coordinates).  crop() rounds a CFA image down to the pattern, which would
 * lose a strip on the far side: round outwards first. */
static rectangle crop_part_area(const fits *fit, rectangle keep) {
    int cfa = get_cfa_pattern_index_from_string(fit->keywords.bayer_pattern);
    if (cfa == BAYER_FILTER_NONE)
        return keep;
    const int step = cfa >= BAYER_FILTER_MIN && cfa <= BAYER_FILTER_MAX ? 2 : 6;
    int x1 = keep.x + keep.w, y1 = keep.y + keep.h;
    keep.x -= keep.x % step;
    keep.y -= keep.y % step;
    x1 = MIN((x1 + step - 1) / step * step, (int)fit->rx);
    y1 = MIN((y1 + step - 1) / step * step, (int)fit->ry);
    keep.w = x1 - keep.x;
    keep.h = y1 - keep.y;
    return keep;
}

/* Build the cropped copy of the layer @item_id.  *@out stays NULL when the
 * layer needs none: it is within @area, or entirely outside.  The layer is
 * only read here, and no lock is held while its copy is cropped. */
static int crop_part_build(gint item_id, const rectangle *area, crop_part **out) {
    *out = NULL;
    crop_part *p = g_new0(crop_part, 1);
    p->item_id = item_id;

    flis_stack_reader_lock();
    const flis_layer_t *lay = flis_layer_get_by_id(item_id);
    if (!lay || !lay->fit) {
        flis_stack_reader_unlock();
        g_free(p);
        return 0;
    }
    p->x = p->old_x = lay->position_x;
    p->y = p->old_y = lay->position_y;
    p->old_rx = lay->fit->rx;
    p->old_ry = lay->fit->ry;
    const int x0 = MAX(area->x, p->x), x1 = MIN(area->x + area->w, p->x + (int)p->old_rx);
    const int y0 = MAX(area->y, p->y), y1 = MIN(area->y + area->h, p->y + (int)p->old_ry);
    if (x1 <= x0 || y1 <= y0) {
        siril_log_warning(_("Layer '%s' is entirely outside the cropped area: "
                            "it is kept whole, off the canvas\n"),
                          lay->layer_name ? lay->layer_name : "?");
        flis_stack_reader_unlock();
        g_free(p);
        return 0;
    }
    rectangle keep = crop_part_area(lay->fit,
        (rectangle){ x0 - p->x, y0 - p->y, x1 - x0, y1 - y0 });
    if (keep.w == (int)p->old_rx && keep.h == (int)p->old_ry) {
        flis_stack_reader_unlock();
        g_free(p);
        return 0;
    }
    int failed = !(p->pix = calloc(1, sizeof(fits))) ||
                 copyfits(lay->fit, p->pix, CP_DEEPCOPY | CP_ALLOC, -1);
    if (!failed && lay->lmask)
        failed = !(p->lmask = layermask_clone(lay->lmask));
    flis_stack_reader_unlock();

    if (!failed && (p->op = new_crop_args())) {
        /* The same hook as a crop of one layer, so that the history replays
         * exactly what is done here. */
        p->op->area = keep;
        struct generic_img_args args = {
            .fit = p->pix, .user = p->op, .max_threads = 1,
            .layer_pos_x = &p->x, .layer_pos_y = &p->y, .layer_lmask = &p->lmask,
        };
        failed = crop_image_hook_single(&args, p->pix, 1);
    } else {
        PRINT_ALLOC_ERR;
        failed = 1;
    }
    if (failed) {
        crop_part_free(p);
        return 1;
    }
    *out = p;
    return 0;
}

/* The layers are still the ones the copies were made from.  Stack lock held. */
static gboolean crop_parts_current(const GPtrArray *parts) {
    for (guint i = 0; i < parts->len; i++) {
        const crop_part *p = g_ptr_array_index(parts, i);
        const flis_layer_t *lay = flis_layer_get_by_id(p->item_id);
        if (!lay || !lay->fit || lay->fit->rx != p->old_rx || lay->fit->ry != p->old_ry
            || lay->position_x != p->old_x || lay->position_y != p->old_y)
            return FALSE;
    }
    return TRUE;
}

int flis_canvas_crop(const rectangle *area, gboolean crop_layers) {
    const char *what = crop_layers ? _("Crop all layers") : _("Crop canvas");
    if (nde_history_edit_refuses_op(what)) return 1;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;
    const rectangle a = *area;
    const guint old_w = flis_canvas_rx(), old_h = flis_canvas_ry();
    if (a.w <= 0 || a.h <= 0 || a.x < 0 || a.y < 0 ||
        a.x + a.w > (int)flis_canvas_rx() || a.y + a.h > (int)flis_canvas_ry()) {
        siril_log_error(_("%s: the area must be inside the %ux%u canvas\n"),
                        what, flis_canvas_rx(), flis_canvas_ry());
        return 1;
    }

    if (crop_layers && flis_locks_refuse_op(NULL, what)) return 1;

    GPtrArray *parts = g_ptr_array_new_with_free_func(crop_part_free);
    int ret = 0;
    if (crop_layers) {
        GArray *ids = g_array_new(FALSE, FALSE, sizeof(gint));
        flis_stack_reader_lock();
        for (GSList *l = com.uniq->layers; l; l = l->next)
            g_array_append_val(ids, ((flis_layer_t *)l->data)->item_id);
        flis_stack_reader_unlock();
        for (guint i = 0; i < ids->len && !ret; i++) {
            crop_part *p;
            ret = crop_part_build(g_array_index(ids, gint, i), &a, &p);
            if (p)
                g_ptr_array_add(parts, p);
        }
        g_array_unref(ids);
    }

    /* The undo entry, before anything is touched. */
    historic *undo = NULL;
    nde_stored stored = { 0 };
    gboolean refused = FALSE;
    if (!ret) {
        flis_stack_writer_lock();
        if (crop_parts_current(parts)) {
            GSList *cropped = NULL;
            for (guint i = 0; i < parts->len; i++)
                cropped = g_slist_prepend(cropped, flis_layer_get_by_id(
                    ((crop_part *)g_ptr_array_index(parts, i))->item_id));
            if (undo_prepare_flis_layers(com.uniq->layers, cropped,
                                         UNDO_POSITION | UNDO_CANVAS, what, &undo)
                || !store_baselines(&stored, cropped)
                || (!undo && !keep_lmasks(cropped)))
                refused = ret = undo_storage_refused(what);
            g_slist_free(cropped);
        } else {
            ret = 1;
        }
        flis_stack_writer_unlock();
    }

    /* Commit: the pixels, the masks, the positions and the canvas together.
     * Lock order fits -> stack; the display threads are quiesced so that they
     * cannot starve the writer. */
    if (!ret) {
        GPtrArray *locked = g_ptr_array_new();
        g_ptr_array_add(locked, gfit);
        flis_stack_reader_lock();
        for (guint i = 0; i < parts->len; i++) {
            const flis_layer_t *lay = flis_layer_get_by_id(
                ((crop_part *)g_ptr_array_index(parts, i))->item_id);
            if (lay && lay->fit && lay->fit != gfit)
                g_ptr_array_add(locked, lay->fit);
        }
        flis_stack_reader_unlock();
        gui_iface.set_suppress_redraws(TRUE);
        for (guint i = 0; i < locked->len; i++)
            g_rw_lock_writer_lock(&((fits *)g_ptr_array_index(locked, i))->rwlock);
        flis_stack_writer_lock();
        if (crop_parts_current(parts)) {
            for (guint i = 0; i < parts->len; i++) {
                crop_part *p = g_ptr_array_index(parts, i);
                flis_layer_t *lay = flis_layer_get_by_id(p->item_id);
                if (com.script) {
                    /* else the undo entry becomes the HISTORY card */
                    p->pix->history = g_slist_append(p->pix->history,
                                                     crop_log_hook(p->op, DETAILED));
                    update_fits_header(p->pix);
                }
                fits_swap_all_except_rwlock(lay->fit, p->pix);
                layermask_t *lm = lay->lmask;
                lay->lmask = p->lmask;
                p->lmask = lm;
                lay->position_x = p->x;
                lay->position_y = p->y;
                flis_layer_touch_modified(lay);
            }
            ret = flis_canvas_resize_impl((guint)a.w, (guint)a.h, -a.x, -a.y);
        } else {
            ret = 1;
        }
        flis_stack_writer_unlock();
        for (guint i = 0; i < locked->len; i++)
            g_rw_lock_writer_unlock(&((fits *)g_ptr_array_index(locked, i))->rwlock);
        g_ptr_array_unref(locked);
        gui_iface.set_suppress_redraws(FALSE);
    }
    if (ret) {
        if (!refused)
            siril_log_error(_("%s failed\n"), what);
        undo_discard(undo);
        nde_stored_withdraw(&stored);
        g_ptr_array_unref(parts);
        return ret;
    }

    /* Provenance: a crop of each layer that lost pixels, then the canvas. */
    if (!processing_is_reserved_for_replay()) {
        for (guint i = 0; i < parts->len; i++) {
            crop_part *p = g_ptr_array_index(parts, i);
            nde_state pre = { .pix = p->pix, .pos_x = p->old_x,
                              .pos_y = p->old_y, .has_pos = TRUE };
            gchar *summary = crop_log_hook(p->op, SUMMARY);
            nde_capture_req req = {
                .op          = &op_desc_crop,
                .user        = p->op,
                .summary     = summary,
                .tier        = NDE_DERIVE,
                .scope       = NDE_DERIVE,
                .target_item = p->item_id,
                .pre         = &pre,
            };
            nde_capture(&req);
            g_free(summary);
        }
        flis_canvas_record_shift("canvas.crop", old_w, old_h, -a.x, -a.y, _("Crop canvas"));
    }
    nde_stored_done(&stored);
    if (parts->len)
        undo_conclude_layers(undo, 0);
    else
        flis_canvas_conclude_undo(undo, 0);
    siril_log_message(_("%s (x=%d, y=%d, w=%d, h=%d)\n"), what, a.x, a.y, a.w, a.h);
    g_ptr_array_unref(parts);
    return 0;
}

/* The bounding box of a canvas rotated by @angle */
void flis_canvas_turned_size(double angle, gint *w, gint *h) {
    const double abs_cos = fabs(cos(angle * M_PI / 180.0));
    const double abs_sin = fabs(sin(angle * M_PI / 180.0));
    const gint old_w = *w, old_h = *h;
    *w = (gint)round(old_w * abs_cos + old_h * abs_sin);
    *h = (gint)round(old_w * abs_sin + old_h * abs_cos);
}

/* Where a layer of @rx x @ry pixels gets to when its centre, at (@cx, @cy), is
 * rotated around that of the @old_w x @old_h canvas and put on the new one. */
void flis_canvas_turned_position(double angle, gint old_w, gint old_h, gint new_w, gint new_h,
                                 double cx, double cy, guint rx, guint ry, gint *x, gint *y) {
    const double cos_a = cos(angle * M_PI / 180.0);
    const double sin_a = sin(angle * M_PI / 180.0);
    const double dx = cx - old_w / 2.0;
    const double dy = cy - old_h / 2.0;
    *x = (gint)round(new_w / 2.0 + dx * cos_a - dy * sin_a - rx / 2.0);
    *y = (gint)round(new_h / 2.0 + dx * sin_a + dy * cos_a - ry / 2.0);
}

int flis_canvas_rotate(double angle) {
    if (nde_history_edit_refuses_op(_("Rotating the canvas"))) return 1;
    if (flis_locks_refuse_op(NULL, _("Rotating the canvas"))) return 1;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;
    if (com.uniq->canvas_w == 0 || com.uniq->canvas_h == 0) return 1;

    const gint old_w = (gint)com.uniq->canvas_w;
    const gint old_h = (gint)com.uniq->canvas_h;
    gint new_w = old_w, new_h = old_h;
    flis_canvas_turned_size(angle, &new_w, &new_h);
    if (new_w <= 0 || new_h <= 0) return 1;

    GString *placed = g_string_new(NULL);
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        flis_canvas_turned_position(angle, old_w, old_h, new_w, new_h,
                                    lay->position_x + lay->fit->rx / 2.0,
                                    lay->position_y + lay->fit->ry / 2.0,
                                    lay->fit->rx, lay->fit->ry,
                                    &lay->position_x, &lay->position_y);
        flis_placed_add(placed, lay);
        flis_layer_touch_modified(lay);
    }
    com.uniq->canvas_w = (guint)new_w;
    com.uniq->canvas_h = (guint)new_h;
    GString *kv = flis_canvas_kv(old_w, old_h);
    nde_kv_add_double(kv, "angle", angle);
    flis_canvas_record("canvas.rotate", kv, placed, _("Rotate canvas"));
    gui_iface.flis_invalidate_composite();
    siril_debug_print("FLIS: canvas rotated %.2f° (%dx%d -> %dx%d)\n",
                      angle, old_w, old_h, new_w, new_h);
    return 0;
}

/* One layer of flis_canvas_rotate_layers(), before it is put in place: done with the hook of the rotation
 * of a single layer so that the history replays exactly this.  That rotation
 * is around the centre of the layer: the canvas record has the rest.  The
 * canvas gets the size @new_w x @new_h afterwards. */
struct turned_layer {
    flis_layer_t *lay;
    fits *pix;
    layermask_t *lmask;
    struct rotation_args *op;
    gint x, y;
};

static void turned_layer_free(gpointer p) {
    struct turned_layer *t = p;
    layermask_free(t->lmask);
    if (t->op)
        free_rotation_args(t->op);
    if (t->pix) {
        clearfits(t->pix);
        free(t->pix);
    }
    g_free(t);
}

/* NULL: there is no memory for it.  The layer is not changed yet */
static struct turned_layer *rotate_layer_around(flis_layer_t *lay, double angle, gint new_w, gint new_h) {
    struct turned_layer *t = g_new0(struct turned_layer, 1);
    t->lay = lay;
    fits *pix = t->pix = calloc(1, sizeof(fits));
    struct rotation_args *op = t->op = new_rotation_args();
    t->lmask = lay->lmask ? layermask_clone(lay->lmask) : NULL;
    if (!pix || !op || (lay->lmask && !t->lmask)) {
        PRINT_ALLOC_ERR;
        goto fail;
    }
    if (copyfits(lay->fit, pix, CP_DEEPCOPY | CP_ALLOC, -1))
        goto fail;
    op->area = (rectangle){ 0, 0, (int)pix->rx, (int)pix->ry };
    op->angle = angle;
    op->interpolation = OPENCV_LANCZOS4;
    op->cropped = 0;    /* expand to the bounding box */
    op->clamp = TRUE;
    t->x = lay->position_x;
    t->y = lay->position_y;
    const double cx = t->x + pix->rx / 2.0;
    const double cy = t->y + pix->ry / 2.0;
    struct generic_img_args args = {
        .fit = pix, .user = op, .max_threads = com.max_thread,
        .layer_pos_x = &t->x, .layer_pos_y = &t->y, .layer_lmask = &t->lmask,
    };
    if (rotation_image_hook(&args, pix, com.max_thread))
        goto fail;
    flis_canvas_turned_position(angle, flis_canvas_rx(), flis_canvas_ry(), new_w, new_h,
                                cx, cy, pix->rx, pix->ry, &t->x, &t->y);
    return t;
fail:
    turned_layer_free(t);
    return NULL;
}

/* Put it in place and record it */
static gint64 install_turned_layer(struct turned_layer *t, GString *placed) {
    flis_layer_t *lay = t->lay;
    nde_state pre = { .pix = t->pix, .pos_x = lay->position_x,
                      .pos_y = lay->position_y, .has_pos = TRUE };
    fits_swap_all_except_rwlock(lay->fit, t->pix);
    layermask_t *old = lay->lmask;
    lay->lmask = t->lmask;
    t->lmask = old;
    lay->position_x = t->x;
    lay->position_y = t->y;
    flis_layer_touch_modified(lay);

    gchar *summary = rotation_log_hook(t->op, SUMMARY);
    nde_capture_req req = {
        .op          = &op_desc_rotation,
        .user        = t->op,
        .summary     = summary,
        .tier        = NDE_DERIVE,
        .scope       = NDE_DERIVE,
        .target_item = lay->item_id,
        .pre         = &pre,
    };
    const gint64 record = nde_capture(&req);
    g_free(summary);
    flis_placed_add(placed, lay);
    return record;
}

static int rotate_all_layers(double angle, gboolean turn_canvas, gint64 *first, gint64 *last) {
    *first = *last = 0;
    if (nde_history_edit_refuses_op(_("Rotating the canvas"))) return 1;
    if (flis_locks_refuse_op(NULL, _("Rotating the canvas"))) return 1;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;
    const guint old_w = flis_canvas_rx(), old_h = flis_canvas_ry();
    gint new_w = (gint)old_w, new_h = (gint)old_h;
    if (turn_canvas)
        flis_canvas_turned_size(angle, &new_w, &new_h);
    nde_stored stored = { 0 };
    if (!store_baselines(&stored, com.uniq->layers) || (com.script && !keep_lmasks(com.uniq->layers))) {
        nde_stored_withdraw(&stored);
        return undo_storage_refused(_("Rotating the canvas"));
    }
    const rectangle selection = com.selection;  /* changed by the hook */
    /* all of them first: one that fails must not leave the others turned */
    GPtrArray *turned = g_ptr_array_new_with_free_func(turned_layer_free);
    gboolean ok = TRUE;
    for (GSList *l = com.uniq->layers; l && ok; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        struct turned_layer *t = rotate_layer_around(lay, angle, new_w, new_h);
        if (t)
            g_ptr_array_add(turned, t);
        ok = t != NULL;
    }
    com.selection = selection;
    if (!ok) {   /* nothing is changed */
        siril_log_error(_("Canvas rotate: failed to rotate layer pixels.\n"));
        g_ptr_array_unref(turned);
        nde_stored_withdraw(&stored);
        return 1;
    }
    GString *placed = g_string_new(NULL);
    while (turned->len) {
        const gint64 id = install_turned_layer(g_ptr_array_index(turned, 0), placed);
        if (!*first)
            *first = id;
        g_ptr_array_remove_index(turned, 0);     /* the old pixels are not needed any more */
    }
    g_ptr_array_unref(turned);
    if (turn_canvas) {
        com.uniq->canvas_w = (guint)new_w;
        com.uniq->canvas_h = (guint)new_h;
    }
    GString *kv = flis_canvas_kv(old_w, old_h);
    nde_kv_add_double(kv, "angle", angle);
    nde_kv_add_bool(kv, "layers", TRUE);
    if (turn_canvas)
        nde_kv_add_bool(kv, "canvas", TRUE);
    *last = flis_canvas_record("canvas.rotate", kv, placed, _("Rotate canvas"));
    nde_stored_done(&stored);
    if (!*first)
        *first = *last;
    gui_iface.flis_invalidate_composite();
    return 0;
}

int flis_canvas_rotate_layers(double angle, gint64 *first, gint64 *last) {
    return rotate_all_layers(angle, FALSE, first, last);
}

int flis_canvas_rotate_with_layers(double angle, gint64 *first, gint64 *last) {
    return rotate_all_layers(angle, TRUE, first, last);
}

static int flis_canvas_mirror_axis(gboolean vertical, gboolean horizontal) {
    if (nde_history_edit_refuses_op(_("Mirroring the canvas"))) return 1;
    if (flis_locks_refuse_op(NULL, _("Mirroring the canvas"))) return 1;
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;
    if (com.uniq->canvas_w == 0 || com.uniq->canvas_h == 0) return 1;
    const gint cw = (gint)com.uniq->canvas_w;
    const gint ch = (gint)com.uniq->canvas_h;
    GString *placed = g_string_new(NULL);
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        if (vertical)
            lay->position_y = ch - lay->position_y - (gint)lay->fit->ry;
        if (horizontal)
            lay->position_x = cw - lay->position_x - (gint)lay->fit->rx;
        flis_placed_add(placed, lay);
        flis_layer_touch_modified(lay);
    }
    GString *kv = flis_canvas_kv(cw, ch);
    nde_kv_add_bool(kv, "vertical", vertical);
    nde_kv_add_bool(kv, "horizontal", horizontal);
    flis_canvas_record("canvas.mirror", kv, placed, _("Mirror canvas"));
    gui_iface.flis_invalidate_composite();
    return 0;
}

int flis_canvas_mirrorx(void) { return flis_canvas_mirror_axis(TRUE, FALSE); }
int flis_canvas_mirrory(void) { return flis_canvas_mirror_axis(FALSE, TRUE); }

guint flis_canvas_rx(void) {
    if (!is_current_image_flis() || !com.uniq) return gfit ? gfit->rx : 0;
    if (com.uniq->canvas_w) return com.uniq->canvas_w;
    /* Fallback for an in-flight FLIS where the canvas hasn't been
     * initialised yet (mid-promote / mid-load).  Prefer base dims. */
    if (com.uniq->layers) {
        flis_layer_t *base = (flis_layer_t *)com.uniq->layers->data;
        if (base && base->fit) return (guint)base->fit->rx;
    }
    return gfit ? gfit->rx : 0;
}

guint flis_canvas_ry(void) {
    if (!is_current_image_flis() || !com.uniq) return gfit ? gfit->ry : 0;
    if (com.uniq->canvas_h) return com.uniq->canvas_h;
    if (com.uniq->layers) {
        flis_layer_t *base = (flis_layer_t *)com.uniq->layers->data;
        if (base && base->fit) return (guint)base->fit->ry;
    }
    return gfit ? gfit->ry : 0;
}

gboolean flis_canvas_to_pixel_index(gint cx, gint cy_disp, guint canvas_ry,
                                    size_t *out_idx) {
    (void)canvas_ry;  /* unused — kept for API stability */
    gint pos_x = 0, pos_y = 0;

    /* Every layer (including the base) sits at its own position_x/y
     * on the canvas.  No special-case for the base layer. */
    if (is_current_image_flis() && com.uniq && com.uniq->layers) {
        flis_layer_t *active = flis_active_layer();
        if (active) {
            pos_x = active->position_x;
            pos_y = active->position_y;
        }
    }

    gint layer_rx = (gint)gfit->rx;
    gint layer_ry = (gint)gfit->ry;

    /* Coordinate convention (matches flis_compose.c, the display oracle):
     * a layer with position_y / lh occupies display top-down rows
     * [position_y, position_y + lh).  Within that range:
     *
     *   local_display_y = cy_disp - position_y       (0 = layer's top edge)
     *   local_fits_y    = lh - 1 - local_display_y   (flip to FITS bottom-up
     *                                                  within the layer)
     *
     * For the base layer (position_y == 0, lh == canvas_ry) this degenerates
     * to the standard `canvas_ry - 1 - cy_disp` formula.
     *
     * Earlier versions of this function treated position_y as FITS bottom-up
     * (matching the FLIS spec comment) but that disagreed with the compose
     * kernel and would have returned the wrong layer pixel for any sparse
     * upper layer.  The compose's interpretation wins because that's what
     * the user sees on screen. */
    gint local_x        = cx - pos_x;
    gint local_disp_y   = cy_disp - pos_y;
    gint local_fits_y   = layer_ry - 1 - local_disp_y;

    if (local_x < 0 || local_x >= layer_rx ||
        local_disp_y < 0 || local_disp_y >= layer_ry)
        return FALSE;

    *out_idx = (size_t)layer_rx * local_fits_y + local_x;
    return TRUE;
}

/* The compositor and everything else that works with layers takes 65535 as
 * white: an 8-bit image, that has the values 0 to 255, is widened when it
 * becomes the layer @base.  Its history goes on with the values that its steps
 * worked with, and gets a step for this; also if one of them has widened it
 * already, because that one can be deleted.  The samples are changed in place, so
 * the threads that draw the image can at worst draw both ranges in one tile,
 * and the promote has everything drawn again. */
static void widen_promoted(flis_layer_t *base) {
    if (fits_is_8bit(base->fit)) {
        fits_widen_8bit(base->fit);
        gui_iface.follow_sample_range();
    }
    if (nde_checkpoint_baseline_is_8bit(base->item_id)) {
        const struct precision_data params = { .bits = 16, .from = 8 };
        undo_drop_redo();
        nde_capture_from_descriptor(&op_desc_precision, &params, _("Conversion to 16 bits"),
                                    base->fit, FALSE);
    }
}

int flis_promote_from_gfit(const gchar *name) {
    if (!com.uniq) {
        siril_log_message(_("FLIS: flis_promote_from_gfit — no image loaded\n"));
        return 1;
    }
    if (is_current_image_flis()) {
        siril_log_message(_("FLIS: flis_promote_from_gfit — image is already a FLIS\n"));
        return 1;
    }
    if (!gfit || (!gfit->fdata && !gfit->data)) {
        siril_log_message(_("FLIS: flis_promote_from_gfit — gfit has no pixel data\n"));
        return 1;
    }
    if (name && flis_name_refused(name)) return 1;
    /* it shows an earlier state, maybe of another size, and gets its own pixels back */
    if (nde_history_edit_refuses_op(_("Making a layered image"))) return 1;

    /* a step of the plain image: it moves to the layer with the others */
    nde_script_step_close();

    /* Seed the item ID counter.  calloc in create_uniq_from_gfit() leaves
     * it at 0; FLIS item IDs must be >= 1. */
    com.uniq->next_item_id = 1;

    /* Wrap gfit as the base layer.  Ownership of the fits* transfers to
     * the layer; flis_layer_free() will clearfits()+free() it.
     * The caller must ensure gfit is heap-allocated. */
    flis_layer_t *base = flis_layer_new(gfit, name ? name : _("Background"));
    if (!base) return 1;

    base->item_id     = com.uniq->next_item_id++;
    base->layer_order = FLIS_ORDER_STEP;   /* first slot: 10 */
    base->created     = flis_now_iso8601();
    base->modified    = g_strdup(base->created);

    com.uniq->layers = g_slist_prepend(NULL, base);
    uniq_set_active_layer(com.uniq, 0);

    /* Canvas dimensions = the promoted fits's dims; bg = black.  Every
     * subsequent layer is positioned on this canvas. */
    com.uniq->canvas_w    = (guint)gfit->rx;
    com.uniq->canvas_h    = (guint)gfit->ry;
    com.uniq->canvas_bg_r = 0.0;
    com.uniq->canvas_bg_g = 0.0;
    com.uniq->canvas_bg_b = 0.0;

    /* The whole plain-image history now describes the base layer: rebind
     * records, baselines and barrier checkpoints from the plain-image item
     * (-1) onto the new layer so the chain stays ONE editable lineage
     * across the promote instead of splitting at the save point.  Cached
     * pool states for the old item are dropped (cache only). */
    nde_history_rebind_item(NDE_ITEM_IMAGE, base->item_id);
    nde_checkpoint_rebind_item(NDE_ITEM_IMAGE, base->item_id);
    /* Those checkpoints were taken of an image with no canvas, so they carry
     * no position; the layer they now belong to sits at the canvas origin. */
    nde_checkpoint_place_item(base->item_id, base->position_x, base->position_y);
    nde_snapstore_invalidate_from(NDE_ITEM_IMAGE, 0);
    /* Same move for the processing mask: gfit's mask travelled into the base
     * layer with its pixels, so the records describing how it was built now
     * belong to that layer's mask item.  Allocating the id here is the first
     * use, which is what makes the rebind land somewhere real. */
    if (base->fit && base->fit->mask) {
        gint pmask = flis_layer_pmask_id(base);
        nde_history_rebind_item(NDE_ITEM_PLAIN_MASK, pmask);
        nde_checkpoint_rebind_item(NDE_ITEM_PLAIN_MASK, pmask);
        nde_snapstore_invalidate_from(NDE_ITEM_PLAIN_MASK, 0);
    }
    undo_rebind_plain(base);
    widen_promoted(base);

    /* com.uniq->filename and fileexist are already correct from
     * create_uniq_from_gfit().  Mark the composite dirty. */
    gui_iface.flis_invalidate_composite();

    siril_debug_print("FLIS: promoted loaded image to single-layer FLIS\n");
    return 0;
}

flis_layer_t *flis_layer_get_by_id(gint item_id) {
    if (!com.uniq) return NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay->item_id == item_id)
            return lay;
    }
    return NULL;
}

/* Lazy allocation of a mask's item id.  @slot is the layer field to fill;
 * @present says whether that mask actually exists right now — an absent mask
 * is not an item, and asking for its id must not burn a number. */
static gint mask_item_id(flis_layer_t *layer, gint *slot, gboolean present) {
    if (!layer || !com.uniq)
        return 0;
    if (!present) {
        *slot = 0;          /* the slot emptied since the id was handed out */
        return 0;
    }
    if (*slot <= 0)
        *slot = com.uniq->next_item_id++;
    return *slot;
}

gint flis_layer_lmask_id(flis_layer_t *layer) {
    return layer ? mask_item_id(layer, &layer->lmask_item_id,
                                layer->lmask != NULL) : 0;
}

gint flis_layer_pmask_id(flis_layer_t *layer) {
    return layer ? mask_item_id(layer, &layer->pmask_item_id,
                                layer->fit && layer->fit->mask) : 0;
}

flis_item_kind flis_item_lookup(gint item_id, flis_layer_t **owner_out) {
    if (owner_out)
        *owner_out = NULL;
    if (!com.uniq || item_id <= 0)
        return FLIS_ITEM_NONE;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay->item_id == item_id) {
            if (owner_out) *owner_out = lay;
            return FLIS_ITEM_LAYER;
        }
        if (lay->lmask && lay->lmask_item_id == item_id) {
            if (owner_out) *owner_out = lay;
            return FLIS_ITEM_LMASK;
        }
        if (lay->fit && lay->fit->mask && lay->pmask_item_id == item_id) {
            if (owner_out) *owner_out = lay;
            return FLIS_ITEM_MASK;
        }
    }
    for (GSList *g = com.uniq->groups; g; g = g->next) {
        flis_group_t *grp = (flis_group_t *)g->data;
        if (grp->item_id == item_id)
            return FLIS_ITEM_GROUP;
    }
    return FLIS_ITEM_NONE;
}

flis_layer_t *flis_layer_get_by_name(const gchar *name) {
    if (!com.uniq || !name) return NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay->layer_name && !g_strcmp0(lay->layer_name, name))
            return lay;
    }
    return NULL;
}

gint flis_layer_get_index(const flis_layer_t *layer) {
    if (!com.uniq || !layer) return -1;
    gint i = 0;
    for (GSList *l = com.uniq->layers; l; l = l->next, i++) {
        if ((flis_layer_t *)l->data == layer)
            return i;
    }
    return -1;
}

flis_layer_t *flis_layer_get_by_fit(const fits *fit) {
    if (!com.uniq || !com.uniq->layers || !fit) return NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay && lay->fit == fit) return lay;
    }
    return NULL;
}

gint flis_layer_count(void) {
    if (!com.uniq) return 0;
    return (gint)g_slist_length(com.uniq->layers);
}

/* ===================================================================== */
/* Group management                                                      */
/* ===================================================================== */

flis_group_t *flis_group_new(const gchar *name) {
    flis_group_t *grp = g_new0(flis_group_t, 1);
    if (!grp) { PRINT_ALLOC_ERR; return NULL; }
    grp->name       = given_name(name ? name : _("Group"));
    grp->visible    = TRUE;
    grp->opacity    = 1.0f;
    grp->blend_mode = FLIS_BLEND_PASS_THROUGH;
    grp->collapsed  = FALSE;
    return grp;
}

void flis_group_free(flis_group_t *group) {
    if (!group) return;
    g_free(group->name);
    g_free(group->created);
    g_free(group->modified);
    g_free(group->unknown_metadata);
    g_free(group);
}

void flis_free_groups(single *uniq) {
    if (!uniq || !uniq->groups) return;
    for (GSList *g = uniq->groups; g; g = g->next)
        flis_group_free((flis_group_t *)g->data);
    g_slist_free(uniq->groups);
    uniq->groups = NULL;
}

flis_group_t *flis_group_add(const gchar *name) {
    if (!com.uniq) return NULL;
    flis_group_t *grp = flis_group_new(name);
    if (!grp) return NULL;
    grp->item_id  = com.uniq->next_item_id++;
    grp->created  = flis_now_iso8601();
    grp->modified = g_strdup(grp->created);
    com.uniq->groups = g_slist_append(com.uniq->groups, grp);
    siril_log_message(_("FLIS: created group '%s' (id=%d)\n"),
                      grp->name, grp->item_id);
    return grp;
}

/* flis_locks_refuse_op() for the layers of @group */
static gboolean flis_group_lock_refuses_op(const flis_group_t *group, const char *what) {
    GSList *members = flis_group_get_layers(group);
    const gboolean refused = members && flis_locks_refuse_op(members, what);
    g_slist_free(members);
    return refused;
}

int flis_group_remove(flis_group_t *group) {
    if (!com.uniq || !group) return 1;
    if (flis_group_lock_refuses_op(group, _("Removing a group"))) return 1;
    /* Unassign all member layers */
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay && lay->group_id == group->item_id)
            lay->group_id = 0;
    }
    com.uniq->groups = g_slist_remove(com.uniq->groups, group);
    siril_log_message(_("FLIS: removed group '%s' (layers unassigned)\n"),
                      group->name ? group->name : "?");
    flis_group_free(group);
    return 0;
}

static int remove_and_record(flis_layer_t *layer);

int flis_group_delete_with_layers(flis_group_t *group) {
    if (!com.uniq || !group) return 1;
    if (nde_history_edit_refuses_op(_("Removing a group"))) return 1;
    if (flis_group_lock_refuses_op(group, _("Removing a group"))) return 1;
    gint outside = 0;
    for (GSList *l = com.uniq->layers; l; l = l->next)
        outside += ((flis_layer_t *)l->data)->group_id != group->item_id;
    if (!outside) {
        siril_log_error(_("FLIS: cannot remove group '%s' with its layers, there is no other layer\n"),
                        group->name ? group->name : "?");
        return 1;
    }
    /* Collect members first (flis_layer_remove modifies the list) */
    GSList *members = flis_group_get_layers(group);
    int err = 0;
    for (GSList *m = members; m; m = m->next) {
        flis_layer_t *lay = (flis_layer_t *)m->data;
        lay->group_id = 0;  /* unassign before removal so flis_layer_remove works */
        if (remove_and_record(lay)) err = 1;
    }
    g_slist_free(members);
    /* Remove the group itself */
    com.uniq->groups = g_slist_remove(com.uniq->groups, group);
    flis_group_free(group);
    return err;
}

flis_group_t *flis_group_get_by_id(gint item_id) {
    if (!com.uniq || !com.uniq->groups) return NULL;
    for (GSList *g = com.uniq->groups; g; g = g->next) {
        flis_group_t *grp = (flis_group_t *)g->data;
        if (grp && grp->item_id == item_id) return grp;
    }
    return NULL;
}

GSList *flis_group_get_layers(const flis_group_t *group) {
    if (!com.uniq || !group) return NULL;
    GSList *result = NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay && lay->group_id == group->item_id)
            result = g_slist_insert_sorted(result, lay,
                                           (GCompareFunc)layer_order_cmp);
    }
    return result;
}

gint flis_group_count(void) {
    if (!com.uniq) return 0;
    return (gint)g_slist_length(com.uniq->groups);
}

int flis_layer_set_group(flis_layer_t *layer, gint group_id) {
    if (!layer) return 1;
    if (layer->group_id == group_id) return 0;
    if (flis_lock_refuses_op(layer, _("Changing the group of a layer"))) return 1;
    layer->group_id = group_id;
    flis_layer_touch_modified(layer);
    return 0;
}

gboolean flis_name_refused(const gchar *name) {
    if (!name || !*name) {
        siril_log_error(_("The name of a layer or group must not be empty\n"));
        return TRUE;
    }
    return FALSE;
}

int flis_group_set_name(flis_group_t *group, const gchar *name) {
    if (!group || flis_name_refused(name)) return 1;
    gchar *stored = given_name(name);
    g_free(group->name);
    group->name = stored;
    flis_group_touch_modified(group);
    return 0;
}

int flis_group_set_visible(flis_group_t *group, gboolean visible) {
    if (!group) return 1;
    group->visible = visible;
    flis_group_touch_modified(group);
    return 0;
}

int flis_group_set_opacity(flis_group_t *group, gfloat opacity) {
    if (!group) return 1;
    group->opacity = CLAMP(opacity, 0.0f, 1.0f);
    flis_group_touch_modified(group);
    return 0;
}

int flis_group_set_blend_mode(flis_group_t *group, flis_blend_mode_t mode) {
    if (!group) return 1;
    group->blend_mode = mode;
    flis_group_touch_modified(group);
    return 0;
}

void flis_group_touch_modified(flis_group_t *group) {
    if (!group) return;
    g_free(group->modified);
    group->modified = flis_now_iso8601();
}

gboolean is_current_image_flis(void) {
    /* A FLIS file is loaded when com.uniq->layers is non-NULL.
     * This list is populated exclusively by load_flis() and cleared by
     * flis_free_layers().  A regular FITS image loaded via readfits()
     * never touches com.uniq->layers, so this test is unambiguous.
     * Layer count is intentionally not checked: a single-layer FLIS is
     * still a FLIS and must go through the composite path. */
    return com.uniq != NULL && com.uniq->layers != NULL;
}

/* ===================================================================== */
/* Save format: the default rule and the one save entry point            */
/* ===================================================================== */

gboolean flis_document_has_mask(void) {
    if (!com.uniq)
        return FALSE;
    if (!com.uniq->layers)
        return gfit && gfit->mask && gfit->mask->data;
    gboolean found = FALSE;
    flis_stack_reader_lock();
    for (GSList *l = com.uniq->layers; l && !found; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!lay) continue;
        found = (lay->lmask && lay->lmask->data)
             || (lay->fit && lay->fit->mask && lay->fit->mask->data);
    }
    flis_stack_reader_unlock();
    return found;
}

gboolean flis_save_default_is_flis(void) {
    return flis_layer_count() > 1 || flis_document_has_mask();
}

/* TRUE when @lay reaches the composite: it and its group are visible. */
static gboolean layer_is_shown(const flis_layer_t *lay) {
    if (!lay || !lay->fit || !lay->visible) return FALSE;
    const flis_group_t *grp = lay->group_id ? flis_group_get_by_id(lay->group_id) : NULL;
    return !grp || grp->visible;
}

/* TRUE when the three channels of the composite are equal. */
static gboolean composite_is_mono(void) {
    if (com.uniq->canvas_bg_r != com.uniq->canvas_bg_g
        || com.uniq->canvas_bg_g != com.uniq->canvas_bg_b) return FALSE;
    gboolean shown = FALSE;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!layer_is_shown(lay)) continue;
        shown = TRUE;
        if (lay->fit->naxes[2] != 1) return FALSE;
        if (lay->has_tint && (lay->layer_tint.r != lay->layer_tint.g
                              || lay->layer_tint.g != lay->layer_tint.b)) return FALSE;
    }
    return shown;
}

/* The larger, the more precise: floats (negative) above integers. */
static int bitpix_rank(int bitpix) {
    return bitpix < 0 ? 100 - bitpix : bitpix;
}

void flis_wcs_from_layer_to_canvas(fits *f, gint pos_x, gint pos_y, guint layer_ry, guint canvas_ry) {
    Homography H = { 0 };
    const gint y = (gint)canvas_ry - pos_y - (gint)layer_ry;
    if ((!pos_x && !y) || !has_wcs(f)) return;
    cvGetEye(&H);
    H.h02 = pos_x;
    H.h12 = y;
    reframe_astrometry_data(f, &H);
}

gboolean flis_save_proposes_flis(void) {
    return is_current_image_flis() || flis_save_default_is_flis();
}

/* What a picture without layers does not show of the document */
static void log_hidden_layers(void) {
    GString *names = NULL;
    flis_stack_reader_lock();
    for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (layer_is_shown(lay)) continue;
        if (!names)
            names = g_string_new(NULL);
        g_string_append_printf(names, "%s%s", names->len ? ", " : "", lay->layer_name ? lay->layer_name : "?");
    }
    flis_stack_reader_unlock();
    if (names) {
        siril_log_info(_("Hidden layers are left out of the exported image: %s\n"), names->str);
        g_string_free(names, TRUE);
    }
}

fits *flis_export_image_new(void) {
    fits *image = flis_export_image_trial();
    if (image)
        log_hidden_layers();
    return image;
}

fits *flis_export_image_trial(void) {
    if (nde_history_edit_refuses_op(_("Saving"))) return NULL;
    if (!gfit || !is_current_image_flis())
        return gfit;

    /* A flattened COPY: the in-memory layer stack must survive.  Reader lock:
     * this may run on a save worker thread. */
    flis_stack_reader_lock();
    const flis_layer_t *plain = flis_compose_passthrough_layer(com.uniq->layers, NULL);
    cmsHPROFILE profile = current_icc_profile();
    const gboolean mono = composite_is_mono();
    const gboolean other_profile = mono && profile && siril_color_profile_is_rgb(profile);
    if (plain && plain->fit == gfit && !other_profile) {
        flis_stack_reader_unlock();
        return gfit;    /* the layer is the composite: keep its sample type */
    }
    fits *flat = flis_render_layers(com.uniq->layers);
    if (flat && mono && fits_change_depth(flat, 1)) {
        clearfits(flat);
        free(flat);
        flat = NULL;
    }
    if (!flat) {
        flis_stack_reader_unlock();
        siril_log_error(_("Save: flatten failed.\n"));
        return NULL;
    }

    /* The document is the same whichever layer is active: the metadata is that
     * of the base, the plate solution that of the lowest layer that has one,
     * and the sample format that of the visible layer with the most precise. */
    const fits *base = ((flis_layer_t *)com.uniq->layers->data)->fit;
    copy_fits_metadata((fits *)base, flat);
    for (const GSList *l = base->history; l; l = l->next)
        flat->history = g_slist_append(flat->history, g_strdup(l->data));
    /* options of the save, which the active layer carries as a plain image does */
    flat->checksum    = gfit->checksum;
    if (!com.script) {
        flat->keywords.lo = gfit->keywords.lo;
        flat->keywords.hi = gfit->keywords.hi;
    }
    const fits *precise = NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (layer_is_shown(lay) && (!precise || bitpix_rank(lay->fit->bitpix) > bitpix_rank(precise->bitpix)))
            precise = lay->fit;
    }
    if (!precise)
        precise = base;
    flat->bitpix      = precise->bitpix;
    flat->orig_bitpix = precise->orig_bitpix;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!lay->fit || !has_wcs(lay->fit)) continue;
        if (lay->fit != base) {
            int status = -1;
            flat->keywords.wcslib = wcs_deepcopy(lay->fit->keywords.wcslib, &status);
            if (status) {
                wcsfree(flat->keywords.wcslib);
                flat->keywords.wcslib = NULL;
            } else {
                flat->keywords.wcsdata = lay->fit->keywords.wcsdata;
            }
        }
        flis_wcs_from_layer_to_canvas(flat, lay->position_x, lay->position_y, lay->fit->ry, flat->ry);
        break;
    }
    flis_stack_reader_unlock();
    icc_profile_add_stand_in(flat, other_profile ? icc_profile_gray_like(profile) : NULL);
    return flat;
}

void flis_export_image_free(fits *image) {
    if (!image || image == gfit)
        return;
    icc_profile_remove_stand_in(image);
    clearfits(image);
    free(image);
}

gchar *flis_save_would_lose(const gchar *filename) {
    const struct flis_kept *kept = com.uniq ? com.uniq->flis_kept : NULL;
    if (!kept || !kept->lost || !kept->lost_from || !filename || !*filename)
        return NULL;
    gchar *name = set_right_extension(filename);
    gchar *full = g_canonicalize_filename(name, NULL);
    gchar *lost = strcmp(full, kept->lost_from) ? NULL : g_strdup(kept->lost->str);
    g_free(full);
    g_free(name);
    return lost;
}

int flis_save_document(const gchar *filename, gboolean as_flis) {
    if (!filename || !*filename || !gfit)
        return 1;
    if (nde_history_edit_refuses_op(_("Saving"))) return 1;
    gchar *name = set_right_extension(filename);
    int ret;

    if (as_flis) {
        if (!is_current_image_flis()) {
            /* A plain image has no layer stack to write; make it the base
             * layer of a single-layer FLIS.  This is what lets a plain
             * image keep its edit history on disk. */
            if (!com.uniq || flis_promote_from_gfit(NULL)) {
                siril_log_error(_("Save: could not turn the image into a "
                                  "single-layer FLIS.\n"));
                g_free(name);
                return 1;
            }
            gui_iface.flis_gui_update();
        }
        ret = save_flis(name);
    } else if (is_current_image_flis()) {
        fits *flat = flis_export_image_new();
        if (!flat) {
            g_free(name);
            return 1;
        }
        ret = savefits(name, flat);
        flis_export_image_free(flat);
        gchar *lost = ret ? NULL : flis_save_would_lose(name);
        if (lost) {     /* it is gone, the file is this image now */
            siril_log_warning(_("FLIS: %s is replaced by an image without what could not be read from it: %s\n"),
                              name, lost);
            g_string_free(com.uniq->flis_kept->lost, TRUE);
            com.uniq->flis_kept->lost = NULL;
            g_free(lost);
        }
        if (!ret && (flis_save_default_is_flis() || nde_history_live_count() > 0))
            siril_log_message(_("Saved a flattened standard FITS image; layers, "
                                "masks and the editable history were not written.\n"));
    } else {
        ret = savefits(name, gfit);
    }

    if (!ret && com.uniq) {
        free(com.uniq->filename);
        com.uniq->filename     = strdup(name);
        com.uniq->fileexist    = TRUE;
        com.uniq->file_is_flis = as_flis;
        /* The header bar names the file of a layered image; it only learns
         * of a new name when the FLIS GUI state is refreshed. */
        gui_iface.flis_gui_update();
    }
    g_free(name);
    return ret;
}

/* ===================================================================== */
/* Timestamp                                                             */
/* ===================================================================== */

void flis_layer_touch_modified(flis_layer_t *layer) {
    g_free(layer->modified);
    layer->modified = flis_now_iso8601();
}

/* ===================================================================== */
/* Stack management                                                      */
/* ===================================================================== */

flis_layer_t *flis_layer_add(fits *fit, const gchar *name) {
    if (!com.uniq) {
        siril_log_message(_("FLIS: flis_layer_add — com.uniq is NULL\n"));
        return NULL;
    }

    fits_widen_8bit(fit);
    flis_layer_t *layer = flis_layer_new(fit, name);
    if (!layer) return NULL;
    if (!fit->header)
        update_fits_header(fit);

    layer->item_id     = com.uniq->next_item_id++;
    layer->layer_order = flis_max_layer_order() + FLIS_ORDER_STEP;
    layer->created     = flis_now_iso8601();
    layer->modified    = g_strdup(layer->created);

    /* g_slist_insert_sorted keeps the list sorted by layer_order */
    com.uniq->layers = g_slist_insert_sorted(com.uniq->layers, layer,
                                              (GCompareFunc)layer_order_cmp);

    /* Per-fits ICC fields removed.  A new non-base layer's pixels are
     * assumed to already be in the FLIS's colour space (the on-disk
     * profile, if any, was discarded by the load helper since fit !=
     * gfit).  Colour-space conversion at flis_layer_add time is no
     * longer supported — convert before calling, or use Convert from
     * the Image → Color Management dialog after adding. */

    /* Activate the newly added layer */
    gint idx = flis_layer_get_index(layer);
    uniq_set_active_layer(com.uniq, idx);

    siril_log_message(_("FLIS: added layer '%s' (id=%d, order=%d)\n"),
                      layer->layer_name, layer->item_id, layer->layer_order);
    return layer;
}

/* -----------------------------------------------------------------------
 * flis_addlayer_hook — shared by the panel's Add Layer toolbar handler
 * and the flis_addlayer command.  Reads the FITS
 * file named in args->user, derives the layer name from the basename if
 * one wasn't supplied, transfers ownership to flis_layer_add.  Returns
 * 0 on success, non-zero on failure (file read / alloc / flis_layer_add).
 * ----------------------------------------------------------------------- */

void flis_addlayer_args_free(gpointer p) {
    struct flis_addlayer_args *a = p;
    if (!a) return;
    g_free(a->filename);
    g_free(a->name);
    g_free(a);
}

/* Say so when @f, read from @path, and @ref give two different orders of their
 * rows.  Not more: files saved from a TIFF or PNG image say TOP-DOWN although
 * their rows are bottom-up, so only the user can see if one is upside down. */
static void warn_row_order(const fits *f, const fits *ref, const char *path, gboolean is_mask) {
    const char *a = f->keywords.row_order, *b = ref->keywords.row_order;
    if ((strcmp(a, "TOP-DOWN") || strcmp(b, "BOTTOM-UP"))
        && (strcmp(a, "BOTTOM-UP") || strcmp(b, "TOP-DOWN"))) return;
    siril_log_warning(is_mask ?
            _("'%s' has the row order %s and the image %s: the mask may be upside down against "
              "the image. If it is, open the file, turn it with mirrorx, save it and set the mask again\n") :
            _("'%s' has the row order %s and the image %s: the layer may be upside down against "
              "the image. If it is, turn it with the mirrorx command while it is the active layer\n"),
            path, a, b);
}

int flis_addlayer_hook(struct generic_layer_args *args) {
    struct flis_addlayer_args *a = (struct flis_addlayer_args *)args->user;
    if (!a || !a->filename || !*a->filename) {
        siril_log_error(_("flis_addlayer: no filename\n"));
        return 1;
    }
    if (a->name && flis_name_refused(a->name)) return 1;
    fits *f = calloc(1, sizeof(fits));
    if (!f) { PRINT_ALLOC_ERR; return 1; }
    struct icc_own_profile icc;
    icc_own_profile_begin(&icc, f);
    if (readfits(a->filename, f, NULL, com.pref.force_16bit ? FALSE : TRUE)) {
        icc_own_profile_end(&icc);
        siril_log_error(_("flis_addlayer: could not read '%s'\n"), a->filename);
        free(f);
        return 1;
    }
    /* All layers are in the colour space of the document */
    const int icc_failed = icc_convert_to_document(f, icc.profile, a->filename);
    icc_own_profile_end(&icc);
    if (icc_failed) {
        clearfits(f);
        free(f);
        return 1;
    }
    const flis_layer_t *lowest = com.uniq && com.uniq->layers ? com.uniq->layers->data : NULL;
    if (lowest || gfit)
        warn_row_order(f, lowest ? lowest->fit : gfit, a->filename, FALSE);
    /* Adding a layer to a plain FITS can only mean one thing, so do it rather
     * than refuse: the image becomes the base layer and the new one lands on
     * top.  On the worker, where the stack writer lock is already held — and
     * after the read, so a filename that turns out to be unreadable leaves a
     * plain image plain rather than promoting it for nothing. */
    if (!is_current_image_flis() && flis_promote_from_gfit(NULL)) {
        siril_log_error(_("flis_addlayer: could not make this image a layered document\n"));
        clearfits(f);
        free(f);
        return 1;
    }
    gchar *name = a->name;
    gchar *derived = NULL;
    if (!name || !*name) {
        gchar *base = g_path_get_basename(a->filename);
        gchar *dot  = base ? strrchr(base, '.') : NULL;
        if (dot) *dot = '\0';
        derived = flis_name_shortened(base, "");
        if (strcmp(base, derived))
            siril_log_message(_("The name of the layer is shortened to '%s'\n"), derived);
        g_free(base);
        name = derived;
    }
    flis_layer_t *added = flis_layer_add(f, name);
    g_free(derived);
    if (!added) {
        /* flis_layer_add already logged the failure; clear the fits we
         * tried to transfer ownership of. */
        clearfits(f);
        free(f);
        return 1;
    }
    /* args->invalidate_item_id lets end_generic_layer route the cache
     * invalidation precisely.  Even though we used FLIS_INV_ALL here
     * (stack changed), capturing the id lets the panel select the new
     * layer after refresh, which is the natural UX. */
    args->invalidate_item_id = added->item_id;

    /* NDE provenance: this backend funnel is reached only
     * from user intent — the panel Add-Layer handler and the flis_addlayer
     * command both route here; load and the flis_test_add_layer fixture use
     * the lower-level flis_layer_add primitive instead — so capture here.
     * No undo entry is saved for add, so the record is uncoupled. */
    undo_changed_without(_("Add layer"));
    GString *kv = nde_kv_start();
    nde_kv_add_str(kv, "name", added->layer_name ? added->layer_name : "");
    gchar *base = g_path_get_basename(a->filename);
    nde_kv_add_str(kv, "src", base ? base : "");
    g_free(base);
    nde_capture_structural("layer.add", NDE_SCOPE_DOCUMENT, added->item_id,
                           nde_kv_end(kv), _("Add layer"));
    /* NDE baseline: a new layer's baseline is its pixels at add.  Without
     * space, the first operation on the layer stores it, or is refused. */
    nde_stored stored = { 0 };
    nde_store_baseline(&stored, added->fit, added->item_id);
    nde_stored_done(&stored);
    return 0;
}

/* -----------------------------------------------------------------------
 * Shared helper: build a layermask_t from a standalone FITS file.
 *
 * The file is read via readfits (handles all the format conversions).
 * The first channel is downsampled / converted into the requested
 * @bitpix (8 or 32).  Caller takes ownership of the returned struct.
 * Returns NULL on read failure or bad bitpix.
 *
 * For bitpix=8: pixel→byte, rounded: (WORD + 128) / 257 or float * 255 + 0.5.
 * For bitpix=32: pixel→float in [0,1].
 * ----------------------------------------------------------------------- */
static layermask_t *flis_layermask_from_fits_file(const char *path, int bitpix,
                                                  const flis_layer_t *lay) {
    if (bitpix != 8 && bitpix != 32) return NULL;
    fits *f = calloc(1, sizeof(fits));
    if (!f) { PRINT_ALLOC_ERR; return NULL; }
    if (readfits(path, f, NULL, TRUE)) {
        siril_log_error(_("flis: could not read mask file '%s'\n"), path);
        free(f);
        return NULL;
    }
    if (f->naxes[2] != 1) {
        siril_log_error(_("flis: '%s' cannot be a mask, it is a colour image: a mask has one channel\n"), path);
        clearfits(f);
        free(f);
        return NULL;
    }
    warn_row_order(f, lay->fit, path, TRUE);
    const size_t w = (size_t)f->rx;
    const size_t h = (size_t)f->ry;
    const size_t n = w * h;
    layermask_t *m = calloc(1, sizeof(layermask_t));
    if (!m) { PRINT_ALLOC_ERR; clearfits(f); free(f); return NULL; }
    m->w = w; m->h = h; m->bitpix = (guint8)bitpix;
    m->data = malloc(n * (bitpix / 8));
    if (!m->data) { PRINT_ALLOC_ERR; free(m); clearfits(f); free(f); return NULL; }

    const gboolean is_float = (f->type == DATA_FLOAT);
    if (bitpix == 8) {
        uint8_t *out = m->data;
        if (is_float) {
            const float *src = f->fpdata[0];
            for (size_t i = 0; i < n; i++) {
                float v = src[i] * 255.f + 0.5f;
                out[i] = (uint8_t)(v > 0.f ? MIN(v, 255.f) : 0.f);
            }
        } else {
            const WORD *src = f->pdata[0];
            for (size_t i = 0; i < n; i++) out[i] = (uint8_t)((src[i] + 128) / 257);
        }
    } else {  /* bitpix == 32 */
        float *out = m->data;
        if (is_float) {
            memcpy(out, f->fpdata[0], n * sizeof(float));
        } else {
            const WORD *src = f->pdata[0];
            for (size_t i = 0; i < n; i++)
                out[i] = (float)src[i] * INV_USHRT_MAX_SINGLE;
        }
    }
    clearfits(f);
    free(f);
    return m;
}

/* -----------------------------------------------------------------------
 * flis_setmask_hook / flis_clearmask_hook — shared by the panel's mask
 * Add… / Remove… buttons and the matching flis_setmask / flis_clearmask
 * commands.  The target layer's id is in args->invalidate_item_id;
 * setmask additionally reads filename + bitpix from a flis_setmask_args
 * payload in args->user.  Both wrap flis_layer_set_lmask /
 * flis_layer_remove_lmask, which honour the layer-lock check.
 * ----------------------------------------------------------------------- */

void flis_setmask_args_free(gpointer p) {
    struct flis_setmask_args *a = p;
    if (!a) return;
    g_free(a->filename);
    g_free(a);
}

int flis_setmask_hook(struct generic_layer_args *args) {
    struct flis_setmask_args *a = (struct flis_setmask_args *)args->user;
    if (!a || !a->filename || !*a->filename) {
        siril_log_error(_("flis_setmask: no mask filename\n"));
        return 1;
    }
    flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
    if (!lay) {
        siril_log_error(_("flis_setmask: no layer with id %d\n"),
                        args->invalidate_item_id);
        return 1;
    }
    int bitpix = a->bitpix > 0 ? a->bitpix : 8;
    if (bitpix != 8 && bitpix != 32) {
        siril_log_error(_("flis_setmask: bitpix must be 8 or 32 (got %d)\n"), bitpix);
        return 1;
    }
    if (flis_lock_refuses_op(lay, _("Changing the layer mask"))) return 1;
    layermask_t *m = flis_layermask_from_fits_file(a->filename, bitpix, lay);
    if (!m) return 1;
    /* Reject if mask dimensions don't match the layer. */
    if ((size_t)lay->fit->rx != m->w || (size_t)lay->fit->ry != m->h) {
        siril_log_error(_("flis_setmask: mask size %zux%zu does not match layer "
                          "'%s' size %ux%u\n"),
                        m->w, m->h,
                        lay->layer_name ? lay->layer_name : "?",
                        lay->fit->rx, lay->fit->ry);
        layermask_free(m);
        return 1;
    }
    /* Pre-op undo: captures the current mask (or its absence) so the
     * overwrite/add can be reverted.  No-op when scripted. */
    historic *undo = NULL;
    if (undo_prepare_flis_lmask(lay, _("Set layer mask"), &undo)) {
        layermask_free(m);
        return undo_storage_refused(_("Set layer mask"));
    }
    /* flis_layer_set_lmask transfers ownership of the mask. */
    if (flis_layer_set_lmask(lay, m)) {
        undo_discard(undo);
        layermask_free(m);
        return 1;
    }
    undo_drop_redo();
    undo_commit(undo);
    siril_log_message(_("flis_setmask: layer '%s' mask loaded from '%s'\n"),
                      lay->layer_name ? lay->layer_name : "?",
                      a->filename);
    return 0;
}

/* -----------------------------------------------------------------------
 * flis_addgroup_hook / flis_setgroup_hook.  Shared by the
 * panel's Create Group / Move-to-group entries and the matching
 * flis_addgroup / flis_setgroup commands.  Both produce identical state
 * changes via the existing flis_group_add / flis_layer_set_group
 * primitives.
 * ----------------------------------------------------------------------- */

void flis_addgroup_args_free(gpointer p) {
    struct flis_addgroup_args *a = p;
    if (!a) return;
    g_free(a->name);
    g_free(a);
}

int flis_addgroup_hook(struct generic_layer_args *args) {
    struct flis_addgroup_args *a = (struct flis_addgroup_args *)args->user;
    /* If no name was supplied, pick "Group N" for the smallest N not
     * currently in use.  Cheap O(N²) on group count which is tiny. */
    gchar *auto_name = NULL;
    const char *name = a ? a->name : NULL;
    if (name && flis_name_refused(name)) return 1;
    if (!name) {
        for (int n = 1; ; n++) {
            auto_name = g_strdup_printf(_("Group %d"), n);
            gboolean taken = FALSE;
            for (GSList *g = com.uniq ? com.uniq->groups : NULL; g; g = g->next) {
                flis_group_t *gg = (flis_group_t *)g->data;
                if (gg && gg->name && !g_strcmp0(gg->name, auto_name)) {
                    taken = TRUE; break;
                }
            }
            if (!taken) break;
            g_free(auto_name);
        }
        name = auto_name;
    }
    flis_group_t *grp = flis_group_add(name);
    g_free(auto_name);
    if (!grp) return 1;
    undo_changed_without(_("Create group"));
    args->invalidate_item_id = grp->item_id;   /* for downstream selection */
    return 0;
}

void flis_setgroup_args_free(gpointer p) {
    struct flis_setgroup_args *a = p;
    if (!a) return;
    if (a->extra_ids)
        g_array_unref(a->extra_ids);
    g_free(a);
}

int flis_setgroup_hook(struct generic_layer_args *args) {
    struct flis_setgroup_args *a = (struct flis_setgroup_args *)args->user;
    if (!a) return 1;
    flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
    if (!lay) {
        siril_log_error(_("flis_setgroup: no layer with id %d\n"),
                        args->invalidate_item_id);
        return 1;
    }
    if (a->group_id != 0) {
        flis_group_t *grp = flis_group_get_by_id(a->group_id);
        if (!grp) {
            siril_log_error(_("flis_setgroup: no group with id %d\n"), a->group_id);
            return 1;
        }
    }
    const char *what = _("Changing the group of a layer");
    if (flis_lock_refuses_op(lay, what)) return 1;
    for (guint i = 0; a->extra_ids && i < a->extra_ids->len; i++)
        if (flis_lock_refuses_op(flis_layer_get_by_id(g_array_index(a->extra_ids, gint, i)), what))
            return 1;
    gboolean changed = lay->group_id != a->group_id;
    int rc = flis_layer_set_group(lay, a->group_id);
    changed &= !rc;
    /* Multi-select: move the remaining layers in the same worker op (a
     * dispatch per layer would trip start_in_new_thread's busy guard).
     * Best-effort per layer — a vanished member is reported and skipped
     * rather than failing the batch halfway. */
    if (a->extra_ids) {
        for (guint i = 0; i < a->extra_ids->len; i++) {
            gint id = g_array_index(a->extra_ids, gint, i);
            flis_layer_t *l2 = flis_layer_get_by_id(id);
            if (!l2) {
                siril_log_warning(_("flis_setgroup: no layer with id %d — skipped\n"), id);
                continue;
            }
            const gboolean other = l2->group_id != a->group_id;
            if (flis_layer_set_group(l2, a->group_id))
                rc = 1;
            else
                changed |= other;
        }
    }
    if (changed)
        undo_changed_without(a->group_id ? _("Move to group") : _("Remove from group"));
    return rc;
}

/* -----------------------------------------------------------------------
 * flis_reorder_hook — drag-to-reorder.  Moves the source
 * layer to sit immediately above (or below) the target layer in the
 * stack.  Avoids layer_order collisions by sweeping the target slot
 * and bumping any layer already there one step up.  Re-sorts.
 * ----------------------------------------------------------------------- */

void flis_reorder_args_free(gpointer p) {
    struct flis_reorder_args *a = p;
    if (!a) return;
    g_free(a);
}

int flis_reorder_hook(struct generic_layer_args *args) {
    struct flis_reorder_args *a = (struct flis_reorder_args *)args->user;
    if (!a) return 1;
    flis_layer_t *src = flis_layer_get_by_id(args->invalidate_item_id);
    flis_layer_t *tgt = flis_layer_get_by_id(a->target_id);
    if (!src || !tgt) return 1;
    if (src == tgt) return 0;            /* no-op */
    if (flis_lock_refuses_op(src, _("Reordering a layer"))) return 1;

    /* Compute the new layer_order: just above or just below target.
     * To make room, bump any layer already sitting at that order
     * (and any chain of consecutive layers from there) by 1 in the
     * direction of growth. */
    const gint new_order = a->place_above ? tgt->layer_order + 1
                                          : tgt->layer_order - 1;
    flis_layer_t *active = flis_active_layer();   /* it stays the active one */
    /* Detach src first so the bump pass doesn't include it. */
    com.uniq->layers = g_slist_remove(com.uniq->layers, src);

    /* Bump any layer whose layer_order collides. */
    if (a->place_above) {
        flis_make_room_above(new_order);
    } else {
        gint sweep = new_order;
        /* Walk in descending order: g_slist_sort + reverse, or just
         * iterate twice.  Cheaper: traverse in forward order
         * skipping anything above new_order, then handle the
         * contiguous-descending chain backwards. */
        GSList *rev = g_slist_copy(com.uniq->layers);
        rev = g_slist_reverse(rev);
        for (GSList *l = rev; l; l = l->next) {
            flis_layer_t *lay = (flis_layer_t *)l->data;
            if (!lay) continue;
            if (lay->layer_order > sweep) continue;
            if (lay->layer_order < sweep) break;
            lay->layer_order -= 1;
            sweep -= 1;
        }
        g_slist_free(rev);
    }

    src->layer_order = new_order;
    /* Inherit the target's group membership.  Without this, dropping a
     * layer into the middle of a group's row range leaves the source
     * outside the group, producing a confusing interleaved visual
     * (group rows + a non-group row mixed together).  Dropping a layer
     * onto a row with group_id == 0 also clears the source's group_id,
     * which is the expected "drag out of the group" semantics.
     *
     * Override: if force_ungroup is set the source is unconditionally
     * removed from any group regardless of the target's group_id.
     * Used by the panel's edge drop zones (drag to top/bottom of list)
     * which are conceptually "place outside any group". */
    src->group_id = a->force_ungroup ? 0 : tgt->group_id;
    com.uniq->layers = g_slist_prepend(com.uniq->layers, src);
    flis_resort_layers(active);
    flis_layer_touch_modified(src);

    /* NDE provenance: the drag-to-reorder path is DISTINCT
     * from flis_layer_move_up/_down (verified: it computes new_order
     * directly rather than calling those primitives), so it captures its own
     * layer.reorder record with the resulting order.  No undo entry is saved
     * on this path, so the record is uncoupled — consistent with the other
     * add/remove/canvas structural ops. */
    GString *kv = nde_kv_start();
    nde_kv_add_int(kv, "to_order", src->layer_order);
    nde_capture_structural("layer.reorder", NDE_SCOPE_DOCUMENT, src->item_id,
                           nde_kv_end(kv), _("Reorder layer"));
    undo_changed_without(_("Reorder layer"));
    return 0;
}

/* -----------------------------------------------------------------------
 * flis_setposition_hook — set a layer's position_x/y for
 * sparse-layer placement.  A locked layer stays where it is.
 * ----------------------------------------------------------------------- */

void flis_setposition_args_free(gpointer p) {
    struct flis_setposition_args *a = p;
    if (!a) return;
    g_free(a);
}

int flis_setposition_hook(struct generic_layer_args *args) {
    struct flis_setposition_args *a = (struct flis_setposition_args *)args->user;
    if (!a) return 1;
    flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
    if (!lay) {
        siril_log_error(_("flis_setposition: no layer with id %d\n"),
                        args->invalidate_item_id);
        return 1;
    }
    if (nde_history_edit_refuses_op(_("Moving a layer"))) return 1;
    if (lay->position_x == a->x && lay->position_y == a->y) return 0;
    if (flis_lock_refuses_op(lay, _("Moving a layer"))) return 1;
    const char *label = _("Drag layer to new canvas position");
    historic *undo = NULL;
    GSList *moved = g_slist_append(NULL, lay);
    const int failed = undo_prepare_flis_layers(moved, NULL, UNDO_POSITION, label, &undo);
    g_slist_free(moved);
    if (failed) return undo_storage_refused(label);
    GString *kv = flis_canvas_kv(flis_canvas_rx(), flis_canvas_ry());
    nde_kv_add_int(kv, "layer", lay->item_id);
    nde_kv_add_int(kv, "dx", a->x - lay->position_x);
    nde_kv_add_int(kv, "dy", a->y - lay->position_y);
    GString *placed = g_string_new(NULL);
    flis_placed_add(placed, lay);
    /* Every layer (including the base) carries its
     * own position on the canvas — no special-case for the base. */
    lay->position_x = a->x;
    lay->position_y = a->y;
    flis_layer_touch_modified(lay);
    gchar *summary = g_strdup_printf(_("Move layer to %d, %d"), a->x, a->y);
    flis_canvas_record("canvas.move_layer", kv, placed, summary);
    g_free(summary);
    flis_canvas_conclude_undo(undo, 0);
    return 0;
}

/* -----------------------------------------------------------------------
 * flis_exportlayer_hook — write a layer's fits* to a
 * standalone FITS file via savefits.  No mutation of the FLIS state.
 * ----------------------------------------------------------------------- */

void flis_exportlayer_args_free(gpointer p) {
    struct flis_exportlayer_args *a = p;
    if (!a) return;
    g_free(a->filename);
    g_free(a);
}

int flis_exportlayer_hook(struct generic_layer_args *args) {
    struct flis_exportlayer_args *a = (struct flis_exportlayer_args *)args->user;
    if (!a || !a->filename || !*a->filename) {
        siril_log_error(_("flis_exportlayer: no filename\n"));
        return 1;
    }
    flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
    if (!lay || !lay->fit) {
        siril_log_error(_("flis_exportlayer: no layer with id %d\n"),
                        args->invalidate_item_id);
        return 1;
    }
    if (savefits(a->filename, lay->fit)) {
        siril_log_error(_("flis_exportlayer: could not write '%s'\n"), a->filename);
        return 1;
    }
    siril_log_message(_("flis_exportlayer: layer '%s' written to '%s'\n"),
                      lay->layer_name ? lay->layer_name : "?", a->filename);
    return 0;
}

/* -----------------------------------------------------------------------
 * flis_group_reorder_hook — move a group as a whole up or down in the
 * stack.  Preserves the group's internal layer order.  No-op when the
 * group is already at the requested edge of the stack.
 *
 * Approach: find the immediate "external" layer adjacent to the group
 * in the requested direction (i.e. the layer with layer_order just
 * above the group's highest member, or just below the group's lowest
 * — that is NOT itself a group member).  Then swap that external
 * layer's slot with the entire group block by shifting layer_order
 * values.  Group cohesion is preserved because we only swap with one
 * external layer at a time; group members move as a contiguous run.
 * ----------------------------------------------------------------------- */

void flis_group_reorder_args_free(gpointer p) {
    struct flis_group_reorder_args *a = p;
    if (!a) return;
    g_free(a);
}

int flis_group_reorder_hook(struct generic_layer_args *args) {
    struct flis_group_reorder_args *a = (struct flis_group_reorder_args *)args->user;
    if (!a) return 1;
    flis_group_t *grp = flis_group_get_by_id(args->invalidate_item_id);
    if (!grp) return 1;
    GSList *members = flis_group_get_layers(grp);  /* sorted ascending */
    if (!members) return 1;

    flis_layer_t *first_member = (flis_layer_t *)members->data;
    flis_layer_t *last_member  = (flis_layer_t *)g_slist_last(members)->data;
    g_slist_free(members);

    /* Find the immediate external neighbour above (if up) or below
     * (if down) the group's range.  com.uniq->layers is sorted
     * ascending by layer_order. */
    flis_layer_t *external = NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *cand = (flis_layer_t *)l->data;
        if (!cand || cand->group_id == grp->item_id) continue;
        if (a->direction_up) {
            /* Smallest layer_order > last_member's order */
            if (cand->layer_order <= last_member->layer_order) continue;
            if (!external || cand->layer_order < external->layer_order)
                external = cand;
        } else {
            /* Largest layer_order < first_member's order */
            if (cand->layer_order >= first_member->layer_order) continue;
            if (!external || cand->layer_order > external->layer_order)
                external = cand;
        }
    }
    if (!external) return 0;   /* already at top/bottom edge, no-op success */
    if (flis_group_lock_refuses_op(grp, a->direction_up ? _("Move group up") : _("Move group down")))
        return 1;

    /* Swap the external layer with the entire group block via a slot-
     * shift.  In the "up" case we want the external layer (currently
     * above the group) to sit BELOW the group; the group shifts up by
     * one position.  Implementation: swap external->layer_order with
     * first_member->layer_order; the gap moves to where external used
     * to be, then we slide every member up by 1 to fill it. */
    if (a->direction_up) {
        /* External sits at order E, just above group's last (order L).
         * After: group occupies orders [old first + 1, old last + 1],
         * external occupies old first.
         * Implementation: external.order = first_member.order;
         * each member.order += 1.  Then re-sort. */
        gint new_external_order = first_member->layer_order;
        GSList *ms = flis_group_get_layers(grp);
        for (GSList *l = ms; l; l = l->next) {
            flis_layer_t *m = (flis_layer_t *)l->data;
            if (m) m->layer_order += 1;
        }
        g_slist_free(ms);
        /* The external was at E (= last_member's old order + 1 at minimum,
         * but could be higher if there was a gap).  We want external
         * just below group's new bottom = first_member's new order = old_first+1.
         * So external.order = old_first. */
        external->layer_order = new_external_order;
    } else {
        /* External sits at order E, just below group's first (order F).
         * After: group occupies [old first - 1, old last - 1], external
         * sits at old last. */
        gint new_external_order = last_member->layer_order;
        GSList *ms = flis_group_get_layers(grp);
        for (GSList *l = ms; l; l = l->next) {
            flis_layer_t *m = (flis_layer_t *)l->data;
            if (m) m->layer_order -= 1;
        }
        g_slist_free(ms);
        external->layer_order = new_external_order;
    }
    flis_sort_layer_stack();
    flis_group_touch_modified(grp);
    undo_changed_without(a->direction_up ? _("Move group up") : _("Move group down"));
    return 0;
}

/* flis_movemask_hook — move an lmask from source (invalidate_item_id)
 * to target (payload->to_layer_id). */

void flis_movemask_args_free(gpointer p) {
    struct flis_movemask_args *a = p;
    if (!a) return;
    g_free(a);
}

int flis_movemask_hook(struct generic_layer_args *args) {
    struct flis_movemask_args *a = (struct flis_movemask_args *)args->user;
    if (!a) return 1;
    flis_layer_t *from = flis_layer_get_by_id(args->invalidate_item_id);
    flis_layer_t *to   = flis_layer_get_by_id(a->to_layer_id);
    if (!from || !to) return 1;
    if (from == to) return 0;     /* trivially no-op */
    if (flis_lock_refuses_op(from, _("Moving a layer mask")) ||
        flis_lock_refuses_op(to, _("Moving a layer mask")))
        return 1;
    /* The entry has the mask of the destination too, which the move destroys */
    historic *undo = NULL;
    if (undo_prepare_flis_lmask_move(from, to, _("Move layer mask"), &undo))
        return undo_storage_refused(_("Move layer mask"));
    if (flis_layer_move_lmask(from, to)) {
        undo_discard(undo);
        return 1;
    }
    undo_drop_redo();
    undo_commit(undo);
    return 0;
}

int flis_clearmask_hook(struct generic_layer_args *args) {
    flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
    if (!lay) {
        siril_log_error(_("flis_clearmask: no layer with id %d\n"),
                        args->invalidate_item_id);
        return 1;
    }
    if (!lay->lmask) {
        siril_log_message(_("flis_clearmask: layer '%s' has no mask\n"),
                          lay->layer_name ? lay->layer_name : "?");
        return 0;
    }
    if (flis_lock_refuses_op(lay, _("Changing the layer mask"))) return 1;
    /* Pre-op undo: the mask is about to be destroyed irreversibly
     * otherwise.  No-op when scripted. */
    historic *undo = NULL;
    if (undo_prepare_flis_lmask(lay, _("Remove layer mask"), &undo))
        return undo_storage_refused(_("Remove layer mask"));
    if (flis_layer_remove_lmask(lay)) {
        undo_discard(undo);
        return 1;
    }
    undo_drop_redo();
    undo_commit(undo);
    return 0;
}

int flis_layer_remove(flis_layer_t *layer) {
    if (!com.uniq || !layer) return 1;
    if (flis_lock_refuses_op(layer, _("Removing a layer"))) return 1;

    gint count = flis_layer_count();
    if (count <= 1) {
        siril_log_warning(
            _("FLIS: cannot remove the last remaining layer\n"));
        return 1;
    }

    gint idx = flis_layer_get_index(layer);
    if (idx < 0) {
        siril_log_message(_("FLIS: flis_layer_remove — layer not found in stack\n"));
        return 1;
    }

    flis_layer_t *active = flis_active_layer();
    com.uniq->layers = g_slist_remove(com.uniq->layers, layer);

    /* The active layer stays active.  If it is the one removed, prefer the one
     * that was below, or the new base if it was the base. */
    gint new_idx = (active && active != layer) ? flis_layer_get_index(active)
                                               : (idx > 0) ? idx - 1 : 0;
    uniq_set_active_layer(com.uniq, new_idx);

    siril_log_message(_("FLIS: removed layer '%s'\n"),
                      layer->layer_name ? layer->layer_name : "?");
    /* What its history starts from goes, too, unless other layers need it */
    if (!nde_history_needs_layer(layer->item_id, layer->lmask_item_id, layer->pmask_item_id))
        nde_checkpoint_drop(layer->item_id);
    nde_duplicate_source_gone(layer->item_id);
    flis_undo_purge_layer(layer->item_id);
    flis_layer_free(layer);
    return 0;
}

/* -------------------------------------------------------------------------
 * flis_layer_install_render
 *
 * Transfers ownership of all pixel data from @rendered (a float RGB fits*
 * returned by flis_render_layers) into @lay->fit.  The layer's existing
 * pixel buffers are freed.  ICC profile, keywords, mask, and all other
 * metadata fields already on the layer's fit are preserved.  The @rendered
 * shell is freed after the transfer.
 * ------------------------------------------------------------------------- */
static void flis_layer_install_render(flis_layer_t *lay, fits *rendered) {
    fits *f = lay->fit;

    /* The stats array has one entry per channel, so it must go while naxes[2]
     * still says how many there are: a mono layer is about to become RGB. */
    full_stats_invalidation_from_fit(f);

    /* Free existing pixel buffers */
    if (f->fdata) { free(f->fdata); f->fdata = NULL; }
    if (f->data)  { free(f->data);  f->data  = NULL; }
    for (int i = 0; i < 3; i++) {
        f->fpdata[i] = NULL;
        f->pdata[i]  = NULL;
    }

    /* Transfer float RGB data ownership */
    f->fdata       = rendered->fdata;
    f->fpdata[0]   = rendered->fpdata[0];
    f->fpdata[1]   = rendered->fpdata[1];
    f->fpdata[2]   = rendered->fpdata[2];
    f->type        = DATA_FLOAT;
    f->bitpix      = FLOAT_IMG;
    f->orig_bitpix = FLOAT_IMG;
    f->naxis       = rendered->naxis;
    f->naxes[0]    = rendered->naxes[0];
    f->naxes[1]    = rendered->naxes[1];
    f->naxes[2]    = rendered->naxes[2];
    f->rx          = rendered->rx;
    f->ry          = rendered->ry;

    /* ICC profile transfer.  rendered's profile was copied from com.uniq
     * (by flis_render_layers) — after flatten the FLIS is collapsing to
     * a plain FITS, so we keep the profile on com.uniq (it's still the
     * current image's profile) and just mirror onto f via the legacy
     * path until the post-flatten sequencing clears the layer stack. */
    /* Per-fits ICC fields removed.  The composite rendered by
     * flis_render_layers also no longer carries an icc_profile.  The
     * post-flatten image's ICC state continues to live on com.uniq
     * unchanged. */

    /* Null rendered's pointers before freeing to prevent double-free */
    rendered->fdata = NULL;
    rendered->fpdata[0] = rendered->fpdata[1] = rendered->fpdata[2] = NULL;
    free(rendered);
}

/* ---- does a merge keep the picture? ---------------------------------------
 *
 * The merged layer has pixels but no transparency of its own, and it keeps the
 * blend mode and opacity of the lower layer.  So what the two layers let through
 * from below can be kept only if it is all or nothing at each pixel. */

static flis_layer_t *layer_below(const flis_layer_t *top) {
    flis_layer_t *bottom = NULL;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (lay && lay != top && lay->layer_order < top->layer_order
            && (!bottom || lay->layer_order > bottom->layer_order))
            bottom = lay;
    }
    return bottom;
}

/* The opacity of @lay as its mask and its pixels have it, at canvas pixel
 * (@x, @y) with y from the top; 0 outside and where it has no data. */
static float layer_alpha_at(const flis_layer_t *lay, gint x, gint y) {
    const fits *f = lay->fit;
    x -= lay->position_x;
    y -= lay->position_y;
    if (x < 0 || y < 0 || x >= f->rx || y >= f->ry) return 0.f;
    const size_t i = (size_t)(f->ry - 1 - y) * f->rx + x;
    const int planes = f->naxes[2] == 3 ? 3 : 1;
    gboolean data = FALSE;
    for (int c = 0; c < planes && !data; c++)
        data = f->type == DATA_FLOAT ? f->fpdata[c][i] != 0.f : f->pdata[c][i] != 0;
    if (!data) return 0.f;
    const layermask_t *m = lay->lmask;
    if (!m || !lay->lmask_active || !m->data || m->w != f->rx || m->h != f->ry)
        return 1.f;
    return m->bitpix == 32 ? CLAMP(((const float *)m->data)[i], 0.f, 1.f)
         : m->bitpix == 16 ? ((const uint16_t *)m->data)[i] * INV_USHRT_MAX_SINGLE
         : ((const uint8_t *)m->data)[i] * INV_UCHAR_MAX_SINGLE;
}

/* TRUE when @grp composites the layers @a and @b (NULL for none) and nothing
 * else, or leaves its members as they are. */
static gboolean group_holds_only(const flis_group_t *grp, const flis_layer_t *a,
                                 const flis_layer_t *b) {
    if (!grp || grp->blend_mode == FLIS_BLEND_PASS_THROUGH) return TRUE;
    for (GSList *l = com.uniq->layers; l; l = l->next)
        if (l->data != a && l->data != b
            && ((const flis_layer_t *)l->data)->group_id == grp->item_id)
            return FALSE;
    return TRUE;
}

/* TRUE when @lay is the lowest visible layer of a group that is composited on its
 * own: there is nothing below it then, so its blend mode has no effect. */
static gboolean lowest_of_own_composite(const flis_layer_t *lay, const flis_group_t *grp) {
    if (!grp || grp->blend_mode == FLIS_BLEND_PASS_THROUGH) return FALSE;
    for (GSList *l = com.uniq->layers; l && l->data != lay; l = l->next) {
        const flis_layer_t *other = (const flis_layer_t *)l->data;
        if (other->visible && other->group_id == grp->item_id)
            return FALSE;
    }
    return TRUE;
}

typedef enum { MERGE_KEEPS, MERGE_NEEDS_BACKGROUND, MERGE_CHANGES } merge_result;

/* What merging @top into @bottom does to the picture.
 * MERGE_NEEDS_BACKGROUND: it stays only if the canvas is merged with them, which
 * is possible for the lowest layer. */
static merge_result merge_effect(const flis_layer_t *top, const flis_layer_t *bottom) {
    const flis_group_t *gt = top->group_id ? flis_group_get_by_id(top->group_id) : NULL;
    const flis_group_t *gb = bottom->group_id ? flis_group_get_by_id(bottom->group_id) : NULL;
    const gboolean lowest = com.uniq->layers->data == bottom;
    const merge_result otherwise = lowest && bottom->blend_mode == FLIS_BLEND_NORMAL
            && group_holds_only(gt, top, bottom) && group_holds_only(gb, top, bottom)
            ? MERGE_NEEDS_BACKGROUND : MERGE_CHANGES;

    float ob = bottom->opacity, ot = top->opacity;
    if (gb && gb->blend_mode == FLIS_BLEND_PASS_THROUGH) ob *= gb->opacity;
    if (gt && gt->blend_mode == FLIS_BLEND_PASS_THROUGH) ot *= gt->opacity;
    if (gt != gb) {
        /* the merged layer is in the group of the lower one */
        if (gt && gt->blend_mode != FLIS_BLEND_PASS_THROUGH
            && (gt->blend_mode != FLIS_BLEND_NORMAL || gt->opacity < 1.f
                || top->blend_mode != FLIS_BLEND_NORMAL || !group_holds_only(gt, top, NULL)))
            return otherwise;
        if (gb && gb->blend_mode != FLIS_BLEND_PASS_THROUGH
            && (gb->blend_mode != FLIS_BLEND_NORMAL || gb->opacity < 1.f
                || !group_holds_only(gb, bottom, NULL)))
            return otherwise;
    }
    const gboolean on_nothing = gt == gb && lowest_of_own_composite(bottom, gb);
    if ((bottom->blend_mode != FLIS_BLEND_NORMAL && !on_nothing) || ob < 1.f) return otherwise;

    /* Screen over black gives the upper layer, as over nothing */
    const gboolean top_plain = ot >= 1.f && (top->blend_mode == FLIS_BLEND_NORMAL
            || (on_nothing && top->blend_mode == FLIS_BLEND_SCREEN));
    /* over an empty black canvas a transparent pixel is a darker one */
    const gboolean on_black = lowest && top->blend_mode == FLIS_BLEND_NORMAL
            && (!gb || gb->blend_mode == FLIS_BLEND_PASS_THROUGH)
            && com.uniq->canvas_bg_r == 0.0 && com.uniq->canvas_bg_g == 0.0
            && com.uniq->canvas_bg_b == 0.0;
    if (on_black) return MERGE_KEEPS;
    const gint W = com.uniq->canvas_w ? com.uniq->canvas_w : bottom->fit->rx;
    const gint H = com.uniq->canvas_h ? com.uniq->canvas_h : bottom->fit->ry;
    int partial = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(com.max_thread) schedule(static) reduction(|:partial)
#endif
    for (gint y = 0; y < H; y++) {
        for (gint x = 0; x < W && !partial; x++) {
            const float ab = layer_alpha_at(bottom, x, y);
            if (ab > 0.f && ab < 1.f)
                partial = 1;
            else if (ab == 0.f) {
                const float at = layer_alpha_at(top, x, y);
                if (at > 0.f && (at < 1.f || !top_plain))
                    partial = 1;
            }
        }
    }
    return partial ? otherwise : MERGE_KEEPS;
}

/* Asked on the main thread, which does not wait for an operation */
static gboolean merge_reader_trylock(void) {
    if (!flis_stack_reader_trylock())
        return FALSE;
    if (com.uniq && flis_layers_reader_trylock(com.uniq->layers))
        return TRUE;
    flis_stack_reader_unlock();
    return FALSE;
}

static void merge_reader_unlock(void) {
    flis_layers_reader_unlock(com.uniq->layers);
    flis_stack_reader_unlock();
}

gboolean flis_merge_changes_picture(const flis_layer_t *top) {
    if (!merge_reader_trylock())
        return TRUE;
    /* it may be gone since the caller has looked */
    const gboolean is_there = top && g_slist_find(com.uniq->layers, top);
    const flis_layer_t *bottom = is_there ? layer_below(top) : NULL;
    const gboolean changes = bottom && merge_effect(top, bottom) == MERGE_CHANGES;
    merge_reader_unlock();
    return changes;
}

gboolean flis_group_merge_changes_picture(flis_group_t *group) {
    if (!merge_reader_trylock())
        return TRUE;
    const gboolean is_there = group && g_slist_find(com.uniq->groups, group);
    GSList *members = is_there ? flis_group_get_layers(group) : NULL;   /* lowest first */
    const guint n = g_slist_length(members);
    gboolean changes = FALSE;
    /* all are merged into the lowest one, see flis_merge_group() */
    for (GSList *l = members ? members->next : NULL; l && !changes; l = l->next) {
        const merge_result r = merge_effect(l->data, members->data);
        changes = r == MERGE_CHANGES || (r == MERGE_NEEDS_BACKGROUND && n > 2);
    }
    g_slist_free(members);
    merge_reader_unlock();
    return changes;
}

/* Collapse every member into the lowest one, which takes over the name, opacity
 * and blend mode of the group, and remove the group.  Pass Through is no mode of a
 * layer: then the lowest member keeps its own. */
int flis_merge_group(flis_group_t *grp) {
    if (nde_history_edit_refuses_op(_("Merging a group"))) return 1;
    if (!com.uniq || !grp) return 1;
    GSList *members = flis_group_get_layers(grp);  /* asc by layer_order */
    if (!members || !members->next) {
        siril_log_error(_("FLIS: cannot merge group '%s': it has fewer than two layers\n"),
                          grp->name ? grp->name : "?");
        g_slist_free(members);
        return 1;
    }
    /* Each merge consumes a layer for good, so find out beforehand whether
     * one of them would be refused half-way, or would take in a layer that
     * is not a member. */
    const char *why = grp->visible ? NULL : _("the group is hidden");
    GSList *at = g_slist_find(com.uniq->layers, members->data);
    for (GSList *l = members; l && !why; l = l->next, at = at ? at->next : NULL) {
        const flis_layer_t *lay = (const flis_layer_t *)l->data;
        if (!at || at->data != lay)
            why = _("the members are not next to each other in the stack");
        else if (lay->locked)
            why = _("a member is locked");
        else if (!lay->visible)
            why = _("a member is hidden");
    }
    if (why) {
        siril_log_error(_("FLIS: cannot merge group '%s': %s\n"),
                          grp->name ? grp->name : "?", why);
        g_slist_free(members);
        return 1;
    }
    /* for the same reason, all that the merges need is stored before the first */
    nde_stored stored = { 0 };
    if (!nde_composite_store(&stored, members)) {
        nde_stored_withdraw(&stored);
        g_slist_free(members);
        return undo_storage_refused(_("Merge group"));
    }
    flis_layer_t *lowest = members->data;
    /* From the bottom to the top, as they are composited: each one is blended
     * with all that is below it. */
    int rv = 0;
    for (GSList *l = members->next; l && !rv; l = l->next)
        rv = flis_merge_down_layer((flis_layer_t *)l->data);
    nde_stored_done(&stored);
    g_slist_free(members);
    if (rv) return rv;
    if (lowest->group_id) {   /* 0: the group's settings are in the pixels */
        lowest->opacity *= grp->opacity;
        if (grp->blend_mode != FLIS_BLEND_PASS_THROUGH)
            lowest->blend_mode = grp->blend_mode;
    }
    if (grp->name) {
        g_free(lowest->layer_name);
        lowest->layer_name = g_strdup(grp->name);
    }
    flis_layer_mark_compositing_base(lowest);
    return flis_group_remove(grp);
}

/* -------------------------------------------------------------------------
 * flis_merge_down_layer
 *
 * Merges @top onto the layer directly below it in the stack.  The top
 * layer's compositing parameters (blend mode, opacity, layer mask) are
 * applied during rendering and then the layer is deleted.  The target
 * layer retains its own blend mode and opacity; its layer mask is applied.
 *
 * This operation is destructive and purges the undo history for both layers.
 * Returns 0 on success, 1 on failure.
 * ------------------------------------------------------------------------- */
int flis_merge_down_layer(flis_layer_t *top) {
    if (nde_history_edit_refuses_op(_("Merging layers down"))) return 1;
    if (!com.uniq || !top) return 1;
    if (flis_lock_refuses_op(top, _("Merge down"))) return 1;

    flis_layer_t *bottom = layer_below(top);
    if (!bottom) {
        siril_log_warning(_("Merge Down: no layer below the current layer.\n"));
        return 1;
    }
    if (flis_lock_refuses_op(bottom, _("Merge down"))) return 1;
    /* The render leaves hidden layers out, and both layers are replaced by it:
     * a hidden one would be destroyed without contributing anything. */
    if (!top->visible || !bottom->visible) {
        const flis_layer_t *hidden = top->visible ? bottom : top;
        siril_log_warning(_("Merge Down: cannot merge, layer '%s' is hidden; show it first.\n"),
                          hidden->layer_name ? hidden->layer_name : "?");
        return 1;
    }
    for (int i = 0; i < 2; i++) {
        const gint gid = i ? bottom->group_id : top->group_id;
        const flis_group_t *grp = gid ? flis_group_get_by_id(gid) : NULL;
        if (grp && !grp->visible) {
            siril_log_warning(_("Merge Down: cannot merge, group '%s' is hidden; show it first.\n"),
                              grp->name ? grp->name : "?");
            return 1;
        }
    }
    const merge_result effect = merge_effect(top, bottom);
    const gboolean raw = effect != MERGE_NEEDS_BACKGROUND;
    if (effect == MERGE_CHANGES)
        siril_log_warning(_("Merge Down: the picture can change, because '%s' and '%s' are partly "
                            "transparent or blended with what is below them\n"),
                          top->layer_name ? top->layer_name : "?",
                          bottom->layer_name ? bottom->layer_name : "?");

    /* Render [bottom, top] as a 2-layer composite.  The merge variant
     * paints the bottom layer raw (tint baked, but no blend mode or
     * opacity) — those parameters are RETAINED on the surviving layer, so
     * rendering them here would apply them twice (and a MULTIPLY bottom
     * would merge against the background to black).  Its layer mask IS
     * applied: the mask cannot survive, since it would then hide parts of
     * the top layer, and without it what it hid would come back.
     * The lowest layer of the document can be rendered as the display does it
     * instead, onto the canvas, when the picture would change otherwise. */
    GSList *tmp = g_slist_append(NULL, bottom);
    tmp = g_slist_append(tmp, top);
    fits *merged = raw ? flis_render_layers_merge(tmp) : flis_render_layers(tmp);
    g_slist_free(tmp);
    if (!merged) {
        siril_log_error(_("Merge Down: rendering failed.\n"));
        return 1;
    }

    /* Capture names for the closing log line BEFORE flis_layer_free(top)
     * dangling-pointers top->layer_name (use-after-free otherwise). */
    gchar *top_name_copy = g_strdup(top->layer_name ? top->layer_name : "?");
    const char *bottom_name = bottom->layer_name ? bottom->layer_name : "?";

    /* NDE composite node: everything the merge consumes has
     * to be recoverable afterwards, and this is the last moment at which it
     * all still exists — the state, the pins and a baseline per input.  See
     * nde_composite.h; the record itself is appended once the mutation is
     * done. */
    GSList *nde_inputs = g_slist_append(NULL, bottom);
    nde_inputs = g_slist_append(nde_inputs, top);
    nde_stored stored = { 0 };
    if (!nde_composite_store(&stored, nde_inputs)) {
        nde_stored_withdraw(&stored);
        g_slist_free(nde_inputs);
        g_free(top_name_copy);
        clearfits(merged);
        free(merged);
        return undo_storage_refused(_("Merge down"));
    }
    nde_composite_capture *nde_cap =
            nde_composite_capture_begin(nde_inputs, raw);
    g_slist_free(nde_inputs);

    /* Destructive operation: purge undo history for both layers */
    undo_forget_layer(top->item_id);
    undo_forget_layer(bottom->item_id);

    /* Clear the bottom layer's masks (consumed by the merge) */
    if (bottom->fit->mask) { free_mask(bottom->fit->mask); bottom->fit->mask = NULL; }
    layermask_free_deferred(bottom->lmask);
    bottom->lmask = NULL;
    bottom->lmask_item_id = 0;   /* the mask items are gone, not merely empty */
    bottom->pmask_item_id = 0;

    /* Install merged pixels into the bottom layer */
    flis_wcs_from_layer_to_canvas(bottom->fit, bottom->position_x, bottom->position_y, bottom->fit->ry, merged->ry);
    flis_layer_install_render(bottom, merged);

    /* The merged render is canvas-sized and canvas-aligned, and any mono
     * tint was baked into the (now RGB) pixels: reset the offset and the
     * tint or they would be applied a second time. */
    bottom->position_x = 0;
    bottom->position_y = 0;
    bottom->has_tint   = FALSE;
    bottom->layer_tint = (flis_tint_t){ 1.0, 1.0, 1.0 };
    if (!raw) {   /* these are in the pixels too */
        bottom->opacity  = 1.f;
        bottom->group_id = 0;
    }

    /* Make bottom the active layer BEFORE freeing top: if top was the
     * active layer, gfit would otherwise point at freed memory until the
     * repoint a few statements later — a window in which an unlocked
     * gfit reader (lazy tile materialise, python thread) could load the
     * dangling pointer.  Repoint-first keeps gfit valid at every
     * instant.  (bottom sits below top, so its index is unaffected by
     * top still being in the list.) */
    gint idx = flis_layer_get_index(bottom);
    if (idx >= 0)
        uniq_set_active_layer(com.uniq, idx);

    /* Remove the top layer from the stack (flis_layer_free handles its masks) */
    const gint merged_ids[] = { top->item_id, bottom->item_id };
    com.uniq->layers = g_slist_remove(com.uniq->layers, top);
    flis_layer_free(top);

    gui_iface.flis_invalidate_composite();

    siril_log_message(_("FLIS: merged '%s' down into '%s'\n"),
                      top_name_copy, bottom_name);

    /* NDE: merge purges per-layer undo (records
     * are KEPT — provenance).  No undo entry survives, so the record is
     * uncoupled.  The merge CONSUMES both inputs and produces a new item: the
     * result is not the bottom layer with more steps on it, it is a new thing
     * derived from two.  Saying so makes both inputs retained inputs alike,
     * lets the composite resolve every input through a pin, and keeps the
     * merge step out of a chain whose verdict is about one of its own
     * inputs.  The layer object, its name and its position are unchanged —
     * only its identity is new. */
    bottom->item_id = com.uniq->next_item_id++;
    flis_layer_mark_compositing_base(bottom);   /* not that of the layer it was */
    nde_composite_capture_commit(nde_cap, "layer.merge_down", bottom->item_id,
                                 _("Merge down"));
    nde_stored_done(&stored);
    for (int i = 0; i < 2; i++)
        nde_duplicate_source_gone(merged_ids[i]);

    g_free(top_name_copy);
    return 0;
}

/* -------------------------------------------------------------------------
 * flis_flatten_all
 *
 * Composites all visible layers into a single base layer.  All non-base
 * layers are deleted; the base layer's blend mode is reset to Normal and
 * all masks are cleared.
 *
 * This operation is destructive and purges the entire undo history.
 * Returns 0 on success, 1 on failure.
 * ------------------------------------------------------------------------- */
int flis_flatten_all(void) {
    if (nde_history_edit_refuses_op(_("Flattening the image"))) return 1;
    if (!com.uniq || !com.uniq->layers) return 1;
    /* Already flat — no mutation, no record.  A single layer may still have an
     * opacity, a mask, a tint or a place to apply. */
    const flis_layer_t *only = flis_compose_passthrough_layer(com.uniq->layers, NULL);
    if (only && !only->lmask) return 0;

    if (flis_locks_refuse_op(NULL, _("Flattening the image"))) return 1;
    gboolean any_visible = FALSE;
    for (GSList *l = com.uniq->layers; l && !any_visible; l = l->next)
        any_visible = ((const flis_layer_t *)l->data)->visible;
    if (!any_visible) {
        siril_log_error(_("Flattening the image: all the layers are hidden\n"));
        return 1;
    }

    /* Render all visible layers */
    fits *flat = flis_render_layers(com.uniq->layers);
    if (!flat) {
        siril_log_error(_("Flatten: rendering failed.\n"));
        return 1;
    }

    /* Base layer is the first in the sorted list (lowest layer_order) */
    flis_layer_t *base = (flis_layer_t *)com.uniq->layers->data;

    /* NDE composite node: the same node as merge-down with every layer as an
     * input, and without the raw-first contract — flatten blends the bottom
     * layer too, over the canvas background, and then resets the survivor's
     * compositing properties.  Taken here, while every input still exists;
     * appended after the mutation (nde_composite.h). */
    nde_stored stored = { 0 };
    if (!nde_composite_store(&stored, com.uniq->layers)) {
        nde_stored_withdraw(&stored);
        clearfits(flat);
        free(flat);
        return undo_storage_refused(_("Flatten image"));
    }
    nde_composite_capture *nde_cap =
            nde_composite_capture_begin(com.uniq->layers, FALSE);

    /* Repoint gfit at the (surviving) base BEFORE freeing the other
     * layers: if a non-base layer was active, gfit would otherwise
     * dangle from its free until the repoint at the end of this
     * function (see the matching comment in flis_merge_down_layer). */
    uniq_set_active_layer(com.uniq, 0);

    /* Remove and free all layers except the base, purging their undo entries */
    GSList *rest = g_slist_copy(com.uniq->layers->next);
    for (GSList *l = rest; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        flis_undo_purge_layer(lay->item_id);
        com.uniq->layers = g_slist_remove(com.uniq->layers, lay);
        nde_duplicate_source_gone(lay->item_id);
        flis_layer_free(lay);
    }
    g_slist_free(rest);
    nde_duplicate_source_gone(base->item_id);

    /* Purge base's undo history too */
    flis_undo_purge_layer(base->item_id);

    /* Clear the base layer's masks */
    if (base->fit->mask) { free_mask(base->fit->mask); base->fit->mask = NULL; }
    layermask_free_deferred(base->lmask);
    base->lmask = NULL;
    base->lmask_item_id = 0;
    base->pmask_item_id = 0;

    /* Reset compositing parameters: base is now the sole layer */
    base->blend_mode = FLIS_BLEND_NORMAL;
    base->opacity    = 1.0f;
    base->has_tint   = FALSE;
    base->visible    = TRUE;
    /* The group's opacity, blend mode and visibility are in the pixels now. */
    base->group_id   = 0;

    /* Install the flattened pixels */
    flis_wcs_from_layer_to_canvas(base->fit, base->position_x, base->position_y, base->fit->ry, flat->ry);
    flis_layer_install_render(base, flat);

    /* The flattened render is canvas-sized and canvas-aligned; a previous
     * base offset must not shift it. */
    base->position_x = 0;
    base->position_y = 0;

    /* Refresh uniq->chans / gfit for the (possibly re-dimensioned)
     * flattened base — gfit already points at base->fit from the
     * early repoint above; install_render preserved pointer identity. */
    uniq_set_active_layer(com.uniq, 0);
    gui_iface.flis_invalidate_composite();

    siril_log_message(_("FLIS: image flattened to single layer '%s'\n"),
                      base->layer_name ? base->layer_name : "?");

    /* NDE: flatten purges all per-layer undo
     * (records are KEPT — provenance), so the record is uncoupled.  As with
     * merge down, every layer is CONSUMED and the flattened result is a NEW
     * item — the base layer is among the inputs, not the survivor of them. */
    base->item_id = com.uniq->next_item_id++;
    nde_composite_capture_commit(nde_cap, "document.flatten", base->item_id,
                                 _("Flatten image"));
    nde_stored_done(&stored);
    undo_changed_without(_("Flatten image"));
    return 0;
}

int flis_flatten_hook(struct generic_layer_args *args) {
    (void)args;
    return flis_flatten_all();
}

/* flis_layer_remove() with the step in the history */
static int remove_and_record(flis_layer_t *layer) {
    /* Remove frees the layer, so snapshot its name before */
    const gint id = layer->item_id;
    gchar *name = g_strdup(layer->layer_name ? layer->layer_name : "");
    const int rc = flis_layer_remove(layer);
    if (!rc) {
        GString *kv = nde_kv_start();
        nde_kv_add_str(kv, "name", name);
        nde_capture_structural("layer.remove", NDE_SCOPE_DOCUMENT, id,
                               nde_kv_end(kv), _("Remove layer"));
    }
    g_free(name);
    return rc;
}

int flis_layer_remove_recorded(flis_layer_t *layer) {
    if (!layer) return 1;
    /* Removing the layer an armed edit-history insertion belongs to would
     * silently discard the inserted work and free the saved pre-insertion
     * pixels with nowhere to restore them.  Only THIS layer is refused:
     * other structural ops, and removing an unrelated layer, append their
     * records past the insertion harmlessly (insert_qualifies_locked). */
    gint ins_item = 0;
    if (nde_history_insert_point_target(&ins_item)
        && (layer->item_id == ins_item || nde_edit_at_borrows_layer(layer->item_id)
            || (layer->lmask_item_id && layer->lmask_item_id == ins_item)
            || (layer->pmask_item_id && layer->pmask_item_id == ins_item))) {
        siril_log_error(_("This layer cannot be removed while a step is being "
                          "inserted into its edit history — finish or cancel "
                          "the insertion first\n"));
        return 1;
    }
    const int rc = remove_and_record(layer);
    if (!rc)
        undo_changed_without(_("Remove layer"));
    return rc;
}

static flis_layer_t *duplicate_and_record(const flis_layer_t *src, gboolean linked) {
    gint ins_item = 0;
    if (nde_edit_at_borrows_layer(src->item_id)) {
        siril_log_error(_("This layer cannot be duplicated while it shows an earlier image, into whose edit "
                          "history a step is being inserted: finish or cancel the insertion first\n"));
        return NULL;
    }
    if (linked && nde_history_insert_point_target(&ins_item) && (src->item_id == ins_item ||
            (src->lmask_item_id && src->lmask_item_id == ins_item) ||
            (src->pmask_item_id && src->pmask_item_id == ins_item))) {
        /* it would be linked to the layer with all its steps, which is not what it shows now */
        siril_log_error(_("A linked duplicate of this layer cannot be made while a step is being "
                          "inserted into its edit history: finish or cancel the insertion first\n"));
        return NULL;
    }
    flis_layer_t *dup = flis_layer_duplicate(src);
    if (!dup)
        return NULL;
    GString *kv = nde_kv_start();
    nde_kv_add_str(kv, "name", "");
    nde_kv_add_int(kv, "src_item", src->item_id);
    /* What the duplicate is linked to (nde_duplicate.h), with the masks whose
     * steps the history has */
    nde_pin_spec pins[3];
    guint n = 0;
    if (linked) {
        pins[n++] = (nde_pin_spec){ "source", src->item_id, nde_history_last_record_for_item(src->item_id) };
        if (dup->lmask && src->lmask_item_id) {
            dup->lmask_item_id = com.uniq->next_item_id++;
            nde_kv_add_int(kv, "lmask", dup->lmask_item_id);
            pins[n++] = (nde_pin_spec){ "source_lmask", src->lmask_item_id,
                                        nde_history_last_record_for_item(src->lmask_item_id) };
        }
        if (dup->fit->mask && src->pmask_item_id) {
            dup->pmask_item_id = com.uniq->next_item_id++;
            nde_kv_add_int(kv, "pmask", dup->pmask_item_id);
            pins[n++] = (nde_pin_spec){ "source_pmask", src->pmask_item_id,
                                        nde_history_last_record_for_item(src->pmask_item_id) };
        }
    }
    gchar *summary = g_strdup_printf(linked ? _("Duplicate of '%s', linked to it") : _("Duplicate of '%s'"),
                                     src->layer_name ? src->layer_name : "?");
    nde_capture_structural_pinned("layer.duplicate", NDE_SCOPE_DOCUMENT, dup->item_id,
                                  nde_kv_end(kv), summary, pins, n);
    undo_changed_without(summary);
    g_free(summary);
    return dup;
}

flis_layer_t *flis_layer_duplicate_recorded(const flis_layer_t *src) {
    return duplicate_and_record(src, FALSE);
}

flis_layer_t *flis_layer_duplicate_linked(const flis_layer_t *src) {
    return duplicate_and_record(src, TRUE);
}

int flis_layer_unlink(flis_layer_t *layer) {
    /* a locked one too: its pixels are safer afterwards */
    if (!layer || nde_history_edit_refuses_op(_("Separating a layer from its source")))
        return 1;
    if (!nde_duplicate_unlink(layer->item_id)) {
        siril_log_error(_("Layer '%s' is not linked to another one\n"),
                        layer->layer_name ? layer->layer_name : "?");
        return 1;
    }
    siril_log_message(_("Layer '%s' is separate now: changes of the layer that it was made from no longer change it\n"),
                      layer->layer_name ? layer->layer_name : "?");
    return 0;
}

flis_layer_t *flis_layer_duplicate(const flis_layer_t *src) {
    if (!com.uniq || !src) return NULL;

    /* Deep-copy the pixel data */
    fits *new_fit = calloc(1, sizeof(fits));
    if (!new_fit) { PRINT_ALLOC_ERR; return NULL; }

    if (copyfits((fits *)src->fit, new_fit,
                 CP_ALLOC | CP_COPYA | CP_FORMAT | CP_COPYMASK, 0)) {
        free(new_fit);
        return NULL;
    }

    /* copyfits(CP_FORMAT) NULLs out pointer-typed header fields (date_obs,
     * wcslib, unknown_keys) to avoid double-free.  Re-populate them with
     * deep copies so the duplicate carries complete metadata, including the
     * plate-solve solution needed for future co-registration. */
    copy_fits_metadata(src->fit, new_fit);
    update_fits_header(new_fit);

    gchar *new_name = flis_name_shortened(src->layer_name ? src->layer_name : "Layer", " copy");
    flis_layer_t *dup = flis_layer_new(new_fit, new_name);
    g_free(new_name);
    if (!dup) { clearfits(new_fit); free(new_fit); return NULL; }

    /* Copy compositing and metadata fields */
    dup->blend_mode  = src->blend_mode;
    dup->opacity     = src->opacity;
    dup->visible     = src->visible;
    dup->has_tint    = src->has_tint;
    dup->layer_tint  = src->layer_tint;
    dup->position_x  = src->position_x;
    dup->position_y  = src->position_y;
    dup->locked      = FALSE; /* duplicates start unlocked */
    dup->group_id    = src->group_id;
    dup->lmask_active = src->lmask_active;

    /* Deep-copy the layer mask if present */
    if (src->lmask) {
        size_t nbytes = src->lmask->w * src->lmask->h
                        * (src->lmask->bitpix / 8);
        dup->lmask = calloc(1, sizeof(layermask_t));
        if (dup->lmask) {
            dup->lmask->w      = src->lmask->w;
            dup->lmask->h      = src->lmask->h;
            dup->lmask->bitpix = src->lmask->bitpix;
            dup->lmask->data   = malloc(nbytes);
            if (dup->lmask->data) {
                memcpy(dup->lmask->data, src->lmask->data, nbytes);
            } else {
                PRINT_ALLOC_ERR;
                layermask_free(dup->lmask);
                dup->lmask = NULL;
            }
        }
    }

    /* Assign identity and position above the source layer */
    dup->item_id     = com.uniq->next_item_id++;
    dup->layer_order = src->layer_order + 1;
    flis_make_room_above(dup->layer_order);
    dup->created     = flis_now_iso8601();
    dup->modified    = g_strdup(dup->created);

    /* Forward-compat metadata travels with the duplicate so a
     * future-Siril attribute on the source isn't dropped on a copy. */
    if (src->unknown_metadata)
        dup->unknown_metadata = g_strdup(src->unknown_metadata);

    /* A duplicate starts with its source's compositing state, not with the
     * new-layer defaults. */
    flis_layer_mark_compositing_base(dup);

    com.uniq->layers = g_slist_insert_sorted(com.uniq->layers, dup,
                                              (GCompareFunc)layer_order_cmp);

    gint idx = flis_layer_get_index(dup);
    uniq_set_active_layer(com.uniq, idx);

    siril_log_message(_("FLIS: duplicated layer '%s' → '%s' (id=%d)\n"),
                      src->layer_name ? src->layer_name : "?",
                      dup->layer_name, dup->item_id);
    return dup;
}

/* No-op: profile state lives on com.uniq and is invariant under reorders
 * that change which layer is the base.  Kept as a stub so call sites
 * documented by the previous architecture still compile and have a place
 * to be removed in a follow-up sweep. */
static void flis_transfer_icc_to_new_base(flis_layer_t *old_base,
                                           flis_layer_t *new_base) {
    (void)old_base;
    (void)new_base;
}

int flis_layer_move_up(flis_layer_t *layer) {
    if (!com.uniq || !layer) return -1;
    if (flis_lock_refuses_op(layer, _("Move layer up"))) return -1;

    /* The list is sorted ascending by layer_order; "up" = towards end */
    GSList *node = g_slist_find(com.uniq->layers, layer);
    if (!node) return -1;
    GSList *next = node->next;
    if (!next) return 1;  /* already at top */

    flis_layer_t *neighbour = (flis_layer_t *)next->data;
    if (!neighbour) return -1;

    /* Layers to jump past: just the neighbour, or — when the neighbour
     * belongs to a group — every member of that group, in ascending
     * stack order.  The block's internal order must be preserved, so
     * the order values are ROTATED through the block rather than the
     * moving layer being swapped with the far member (a swap would
     * invert the group's internal z-order). */
    GSList *jump = NULL;
    if (neighbour->group_id != 0) {
        flis_group_t *_grp = flis_group_get_by_id(neighbour->group_id);
        if (_grp)
            jump = flis_group_get_layers(_grp);  /* sorted ascending */
    }
    if (!jump)
        jump = g_slist_append(NULL, neighbour);

    /* Pre-op undo covering every layer whose order changes. */
    GSList *affected = g_slist_copy(jump);
    affected = g_slist_prepend(affected, layer);
    historic *undo = NULL;
    undo_prepare_flis_layers(affected, NULL, UNDO_ORDER, _("Move layer up"), &undo);
    g_slist_free(affected);

    flis_layer_t *old_base = (flis_layer_t *)com.uniq->layers->data;

    /* Rotate: the moving layer takes the topmost jumped order; each
     * jumped member takes the order of its predecessor in the block. */
    gint prev_order = layer->layer_order;
    for (GSList *l = jump; l; l = l->next) {
        flis_layer_t *m = (flis_layer_t *)l->data;
        gint t = m->layer_order;
        m->layer_order = prev_order;
        prev_order = t;
    }
    layer->layer_order = prev_order;
    g_slist_free(jump);

    flis_sort_layer_stack();

    flis_layer_t *new_base = (flis_layer_t *)com.uniq->layers->data;
    if (new_base != old_base)
        flis_transfer_icc_to_new_base(old_base, new_base);

    flis_layer_touch_modified(layer);

    /* NDE provenance: reachable only from user intent
     * (panel move-up, drag reorder uses flis_reorder_hook instead).  Couple
     * to the undo entry saved above so Ctrl-Z retires this record too. */
    GString *kv = nde_kv_start();
    nde_kv_add_int(kv, "dir", 1);
    nde_capture_structural("layer.reorder", NDE_SCOPE_DOCUMENT,
                           layer->item_id, nde_kv_end(kv), _("Move layer up"));
    undo_commit_recorded(undo);
    return 0;
}

int flis_layer_move_down(flis_layer_t *layer) {
    if (!com.uniq || !layer) return -1;
    if (flis_lock_refuses_op(layer, _("Move layer down"))) return -1;

    gint idx = flis_layer_get_index(layer);
    if (idx < 0) return -1;
    if (idx == 0) return 1;  /* already at bottom */

    flis_layer_t *neighbour = (flis_layer_t *)g_slist_nth_data(
                                  com.uniq->layers, idx - 1);
    if (!neighbour) return -1;

    /* See flis_layer_move_up: rotate the order values through the whole
     * jumped block (single neighbour, or every member of its group) so
     * the block's internal z-order is preserved. */
    GSList *jump = NULL;
    if (neighbour->group_id != 0) {
        flis_group_t *_grp = flis_group_get_by_id(neighbour->group_id);
        if (_grp)
            jump = flis_group_get_layers(_grp);  /* sorted ascending */
    }
    if (!jump)
        jump = g_slist_append(NULL, neighbour);

    /* Pre-op undo covering every layer whose order changes. */
    GSList *affected = g_slist_copy(jump);
    affected = g_slist_prepend(affected, layer);
    historic *undo = NULL;
    undo_prepare_flis_layers(affected, NULL, UNDO_ORDER, _("Move layer down"), &undo);
    g_slist_free(affected);

    flis_layer_t *old_base = (flis_layer_t *)com.uniq->layers->data;

    /* Rotate downwards: the moving layer takes the bottommost jumped
     * order; each jumped member takes the order of its successor.
     * Iterate the block top-down so each member picks up the value the
     * previous iteration displaced. */
    GSList *rev = g_slist_reverse(g_slist_copy(jump));
    gint prev_order = layer->layer_order;
    for (GSList *l = rev; l; l = l->next) {
        flis_layer_t *m = (flis_layer_t *)l->data;
        gint t = m->layer_order;
        m->layer_order = prev_order;
        prev_order = t;
    }
    layer->layer_order = prev_order;
    g_slist_free(rev);
    g_slist_free(jump);

    flis_sort_layer_stack();

    flis_layer_t *new_base = (flis_layer_t *)com.uniq->layers->data;
    if (new_base != old_base)
        flis_transfer_icc_to_new_base(old_base, new_base);

    flis_layer_touch_modified(layer);

    /* NDE provenance: see flis_layer_move_up. */
    GString *kv = nde_kv_start();
    nde_kv_add_int(kv, "dir", -1);
    nde_capture_structural("layer.reorder", NDE_SCOPE_DOCUMENT,
                           layer->item_id, nde_kv_end(kv), _("Move layer down"));
    undo_commit_recorded(undo);
    return 0;
}

/* ===================================================================== */
/* Compositing properties                                                */
/* ===================================================================== */

int flis_layer_set_blend_mode(flis_layer_t *layer, flis_blend_mode_t mode) {
    if (!layer) return 1;
    if (flis_lock_refuses_op(layer, _("Setting the blend mode"))) return 1;
    layer->blend_mode = mode;
    flis_layer_touch_modified(layer);
    return 0;
}

void flis_layer_mark_compositing_base(flis_layer_t *layer) {
    if (!layer)
        return;
    layer->comp_base_blend   = layer->blend_mode;
    layer->comp_base_opacity = layer->opacity;
    layer->comp_base_visible = layer->visible;
    layer->comp_base_tinted  = layer->has_tint;
    layer->comp_base_tint    = layer->layer_tint;
    layer->comp_base_valid   = TRUE;
}

int flis_layer_set_opacity(flis_layer_t *layer, gfloat opacity) {
    if (!layer) return 1;
    if (flis_lock_refuses_op(layer, _("Setting the opacity"))) return 1;
    if (opacity < 0.0f) opacity = 0.0f;
    if (opacity > 1.0f) opacity = 1.0f;
    layer->opacity = opacity;
    flis_layer_touch_modified(layer);
    return 0;
}

int flis_layer_set_visible(flis_layer_t *layer, gboolean visible) {
    if (!layer) return 1;
    /* Visibility is a display toggle; allowed even on locked layers */
    layer->visible = visible;
    return 0;
}

/* ===================================================================== */
/* Layer name and lock                                                   */
/* ===================================================================== */

int flis_layer_set_name(flis_layer_t *layer, const gchar *name) {
    if (!layer || flis_name_refused(name)) return 1;
    if (flis_lock_refuses_op(layer, _("Renaming a layer"))) return 1;
    gchar *stored = given_name(name);
    g_free(layer->layer_name);
    layer->layer_name = stored;
    flis_layer_touch_modified(layer);
    return 0;
}

int flis_layer_set_locked(flis_layer_t *layer, gboolean locked) {
    if (!layer) return 1;
    /* the end of the edit changes the layer */
    if (locked && nde_history_edit_refuses_op(_("Locking a layer"))) return 1;
    layer->locked = locked;
    /* Deliberately does not update the modified timestamp: locking is
     * an editorial state, not a data change. */
    return 0;
}

/* ===================================================================== */
/* Layer mask (LMASK) operations                                         */
/* ===================================================================== */

int flis_layer_set_lmask(flis_layer_t *layer, layermask_t *lmask) {
    if (!layer) return 1;
    if (flis_lock_refuses_op(layer, _("Changing the layer mask"))) return 1;

    if (lmask) {
        /* Dimensions must match the layer's pixel data */
        if ((size_t)layer->fit->rx != lmask->w ||
            (size_t)layer->fit->ry != lmask->h) {
            siril_log_warning(
                _("FLIS: layer mask size %zux%zu does not match layer "
                  "'%s' size %ux%u\n"),
                lmask->w, lmask->h,
                layer->layer_name ? layer->layer_name : "?",
                layer->fit->rx, layer->fit->ry);
            return 1;
        }
    }

    layermask_free_deferred(layer->lmask);
    layer->lmask = lmask;   /* NULL is valid: removes the mask */
    /* Emptying the slot ends the mask item; replacing one mask with another
     * keeps it, so an edited mask stays the same item across the swap. */
    if (!lmask)
        layer->lmask_item_id = 0;
    flis_layer_touch_modified(layer);
    return 0;
}

int flis_layer_remove_lmask(flis_layer_t *layer) {
    return flis_layer_set_lmask(layer, NULL);
}

gboolean flis_layer_drop_unfitting_lmask(flis_layer_t *layer) {
    if (!layer || !layer->fit || !layer->lmask) return FALSE;
    layermask_t *lm = layer->lmask;
    if (lm->w == (size_t)layer->fit->rx && lm->h == (size_t)layer->fit->ry)
        return FALSE;
    siril_log_warning(_("FLIS: the mask of layer '%s' (%zux%zu) no longer matches "
                        "the layer's size (%ux%u) and has been removed\n"),
                      layer->layer_name ? layer->layer_name : "?",
                      lm->w, lm->h, layer->fit->rx, layer->fit->ry);
    layer->lmask = NULL;
    layer->lmask_item_id = 0;
    layermask_free_deferred(lm);
    flis_layer_touch_modified(layer);
    return TRUE;
}

int flis_layer_move_lmask(flis_layer_t *from, flis_layer_t *to) {
    if (!from || !to) return 1;

    if (!from->lmask) {
        siril_log_warning(
            _("FLIS: flis_layer_move_lmask — source layer '%s' has no "
              "layer mask\n"),
            from->layer_name ? from->layer_name : "?");
        return 1;
    }
    if (flis_lock_refuses_op(from, _("Moving a layer mask"))) return 1;
    if (flis_lock_refuses_op(to, _("Moving a layer mask"))) return 1;

    /* Size check against destination */
    if ((size_t)to->fit->rx != from->lmask->w ||
        (size_t)to->fit->ry != from->lmask->h) {
        siril_log_warning(
            _("FLIS: cannot move layer mask — mask size %zux%zu does not "
              "match destination layer '%s' size %ux%u\n"),
            from->lmask->w, from->lmask->h,
            to->layer_name ? to->layer_name : "?",
            to->fit->rx, to->fit->ry);
        return 1;
    }

    /* Transfer ownership */
    layermask_free_deferred(to->lmask);
    to->lmask   = from->lmask;
    from->lmask = NULL;
    /* The same mask, on a different layer: its item id travels with it. */
    to->lmask_item_id   = from->lmask_item_id;
    from->lmask_item_id = 0;

    flis_layer_touch_modified(from);
    flis_layer_touch_modified(to);
    return 0;
}

/* ===================================================================== */
/* Mono layer tinting                                                    */
/* ===================================================================== */

int flis_layer_set_tint(flis_layer_t *layer, double r, double g, double b) {
    if (!layer) return 1;
    if (flis_lock_refuses_op(layer, _("Setting the tint"))) return 1;

    if (!layer->fit || layer->fit->naxes[2] != 1) {
        siril_log_warning(
            _("FLIS: flis_layer_set_tint — layer '%s' is not a mono layer\n"), layer->layer_name ? layer->layer_name : "?");
        return 1;
    }

    /* Clamp each component to [0.0, 1.0] */
    layer->layer_tint.r = CLAMP(r, 0.0, 1.0);
    layer->layer_tint.g = CLAMP(g, 0.0, 1.0);
    layer->layer_tint.b = CLAMP(b, 0.0, 1.0);
    layer->has_tint     = TRUE;
    flis_layer_touch_modified(layer);
    return 0;
}

int flis_layer_clear_tint(flis_layer_t *layer) {
    if (!layer) return 1;
    if (flis_lock_refuses_op(layer, _("Clearing the tint"))) return 1;
    layer->has_tint   = FALSE;
    layer->layer_tint = (flis_tint_t){ 1.0, 1.0, 1.0 };
    flis_layer_touch_modified(layer);
    return 0;
}

/* ===================================================================== */
/* Background neutralisation across tinted mono layers                   */
/* ===================================================================== */

/*
 * Solve T * a = b via the Moore-Penrose pseudoinverse.
 *
 * T is (3 × N) stored row-major: T_data[channel * N + layer].
 * b is a 3-vector (the target, typically (1,1,1)).
 * out_a receives the N-vector solution.
 *
 * Case N <= 3: SVD of T directly (3×N, M >= N).
 * Case N >  3: SVD of T^T (N×3) — gives minimum-norm solution.
 *
 * Returns 0 on success, non-zero if the matrix is rank-deficient.
 */
static int pseudoinverse_solve(const double *T_data, int N,
                                const double b[3], double *out_a) {
    const double EPS_REL = 1e-9;
    int ret = 0;

    if (N <= 3) {
        /* --- SVD of T (3×N) --- */
        gsl_matrix *A    = gsl_matrix_alloc(3, N);
        gsl_matrix *V    = gsl_matrix_alloc(N, N);
        gsl_vector *S    = gsl_vector_alloc(N);
        gsl_vector *work = gsl_vector_alloc(N);
        gsl_vector *bv   = gsl_vector_alloc(3);
        gsl_vector *tmp  = gsl_vector_alloc(N);
        gsl_vector *av   = gsl_vector_alloc(N);

        for (int r = 0; r < 3; r++)
            for (int c = 0; c < N; c++)
                gsl_matrix_set(A, r, c, T_data[r * N + c]);
        for (int r = 0; r < 3; r++)
            gsl_vector_set(bv, r, b[r]);

        gsl_linalg_SV_decomp(A, V, S, work);   /* A becomes U */

        double s_max = gsl_vector_get(S, 0);
        if (s_max < 1e-15) { ret = 1; goto cleanup_le3; }
        double eps = EPS_REL * s_max;

        /* tmp = U^T * b */
        gsl_blas_dgemv(CblasTrans, 1.0, A, bv, 0.0, tmp);
        /* apply S^+ */
        for (int k = 0; k < N; k++) {
            double sv = gsl_vector_get(S, k);
            double t  = gsl_vector_get(tmp, k);
            gsl_vector_set(tmp, k, (sv > eps) ? t / sv : 0.0);
        }
        /* a = V * tmp */
        gsl_blas_dgemv(CblasNoTrans, 1.0, V, tmp, 0.0, av);

        for (int i = 0; i < N; i++)
            out_a[i] = gsl_vector_get(av, i);

cleanup_le3:
        gsl_matrix_free(A); gsl_matrix_free(V);
        gsl_vector_free(S); gsl_vector_free(work);
        gsl_vector_free(bv); gsl_vector_free(tmp); gsl_vector_free(av);

    } else {
        /* --- SVD of T^T (N×3) for minimum-norm solution --- */
        gsl_matrix *A    = gsl_matrix_alloc(N, 3);
        gsl_matrix *V    = gsl_matrix_alloc(3, 3);
        gsl_vector *S    = gsl_vector_alloc(3);
        gsl_vector *work = gsl_vector_alloc(3);
        gsl_vector *bv   = gsl_vector_alloc(3);
        gsl_vector *tmp  = gsl_vector_alloc(3);
        gsl_vector *av   = gsl_vector_alloc(N);

        /* A = T^T: A[i][c] = T[c][i] */
        for (int r = 0; r < N; r++)
            for (int c = 0; c < 3; c++)
                gsl_matrix_set(A, r, c, T_data[c * N + r]);
        for (int r = 0; r < 3; r++)
            gsl_vector_set(bv, r, b[r]);

        gsl_linalg_SV_decomp(A, V, S, work);   /* A becomes U_t */

        double s_max = gsl_vector_get(S, 0);
        if (s_max < 1e-15) { ret = 1; goto cleanup_gt3; }
        double eps = EPS_REL * s_max;

        /* tmp = V^T * b */
        gsl_blas_dgemv(CblasTrans, 1.0, V, bv, 0.0, tmp);
        /* apply S^+ */
        for (int k = 0; k < 3; k++) {
            double sv = gsl_vector_get(S, k);
            double t  = gsl_vector_get(tmp, k);
            gsl_vector_set(tmp, k, (sv > eps) ? t / sv : 0.0);
        }
        /* a = U_t * tmp */
        gsl_blas_dgemv(CblasNoTrans, 1.0, A, tmp, 0.0, av);

        for (int i = 0; i < N; i++)
            out_a[i] = gsl_vector_get(av, i);

cleanup_gt3:
        gsl_matrix_free(A); gsl_matrix_free(V);
        gsl_vector_free(S); gsl_vector_free(work);
        gsl_vector_free(bv); gsl_vector_free(tmp); gsl_vector_free(av);
    }

    return ret;
}

/* Apply x' = clamp(scale*x + offset) to every pixel of a layer fits that has
 * data, and round to the nearest value.  @offset is in [0,1] normalised units
 * for both storage types.  Pixels without data, 0 in all channels, stay so: an
 * offset would make them opaque.  Those with data that would become 0 get the
 * smallest value instead, or they would be transparent. */
static void affine_layer_pixels(fits *fit, double scale, double offset) {
    const size_t n = fit->rx * fit->ry;
    const gboolean rgb = fit->naxes[2] == 3;
    if (scale == 1.0 && offset == 0.0)
        return;    /* a layer that is left alone keeps its values above 1, too */
    if (fit->type == DATA_FLOAT && fit->fdata) {
        const float s = (float)scale, o = (float)offset;
        float *r = fit->fpdata[0], *g = fit->fpdata[1], *b = fit->fpdata[2];
        for (size_t i = 0; i < n; i++) {
            if (r[i] == 0.f && (!rgb || (g[i] == 0.f && b[i] == 0.f)))
                continue;
            r[i] = CLAMP(r[i] * s + o, 0.f, 1.f);
            if (rgb) {
                g[i] = CLAMP(g[i] * s + o, 0.f, 1.f);
                b[i] = CLAMP(b[i] * s + o, 0.f, 1.f);
            }
            if (r[i] == 0.f && (!rgb || (g[i] == 0.f && b[i] == 0.f)))
                r[i] = FLT_MIN;
        }
    } else if (fit->type == DATA_USHORT && fit->data) {
        const double o = offset * USHRT_MAX_DOUBLE;
        WORD *r = fit->pdata[0], *g = fit->pdata[1], *b = fit->pdata[2];
        for (size_t i = 0; i < n; i++) {
            if (r[i] == 0 && (!rgb || (g[i] == 0 && b[i] == 0)))
                continue;
            r[i] = round_to_WORD(r[i] * scale + o);
            if (rgb) {
                g[i] = round_to_WORD(g[i] * scale + o);
                b[i] = round_to_WORD(b[i] * scale + o);
            }
            if (r[i] == 0 && (!rgb || (g[i] == 0 && b[i] == 0)))
                r[i] = 1;
        }
    }
}

void flis_affine_layer_pixels(fits *fit, double scale, double offset) {
    affine_layer_pixels(fit, scale, offset);
}

/* ---- op "flis.layer_scale": params + hooks + NDE serializers ------------
 *
 * The NDE-facing factorisation of the multi-layer colour operations.  The
 * joint solves (layers match, group colour calibration) only determine
 * per-layer factors; the application is an independent per-layer affine
 * x' = scale*x + offset, so each affected layer gets one Tier-A record of
 * this op and the ordinary per-layer chain machinery can replay, amend and
 * delete it. */

void free_flis_layer_scale_data(void *p) {
    free(p);
}

struct flis_layer_scale_data *new_flis_layer_scale_data(void) {
    struct flis_layer_scale_data *p = calloc(1, sizeof(*p));
    if (p) {
        p->destroy_fn = free_flis_layer_scale_data;
        p->scale = 1.0;
    }
    return p;
}

int flis_layer_scale_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
    (void)nb_threads;
    const struct flis_layer_scale_data *p = args->user;
    if (!p || p->scale < 0.0)
        return 1;
    affine_layer_pixels(fit, p->scale, p->offset);
    invalidate_stats_from_fit(fit);
    return 0;
}

static gchar *flis_layer_scale_log_hook(gpointer user, log_hook_detail detail) {
    const struct flis_layer_scale_data *p = user;
    (void)detail;
    if (!p)
        return g_strdup(_("Per-layer scale"));
    if (p->offset != 0.0)
        return g_strdup_printf(_("Per-layer scale (x%.4f %+.5f)"), p->scale, p->offset);
    return g_strdup_printf(_("Per-layer scale (x%.4f)"), p->scale);
}

static gchar *flis_layer_scale_serialize(gconstpointer user) {
    const struct flis_layer_scale_data *p = user;
    GString *kv = nde_kv_start();
    nde_kv_add_double(kv, "scale", p->scale);
    if (p->offset != 0.0)
        nde_kv_add_double(kv, "offset", p->offset);
    return nde_kv_end(kv);
}

static gpointer flis_layer_scale_deserialize(const gchar *blob, int version) {
    if (version > op_desc_flis_layer_scale.version)
        return NULL;
    GHashTable *kv = nde_kv_parse(blob);
    double scale = 0.0, offset = 0.0;
    if (!nde_kv_get_double(kv, "scale", &scale) || scale < 0.0) {
        g_hash_table_unref(kv);
        return NULL;
    }
    nde_kv_get_double(kv, "offset", &offset);
    g_hash_table_unref(kv);
    struct flis_layer_scale_data *p = new_flis_layer_scale_data();
    if (p) {
        p->scale = scale;
        p->offset = offset;
    }
    return p;
}

const op_descriptor op_desc_flis_layer_scale = {
    .id = "flis.layer_scale", .version = 1,
    .image_hook = flis_layer_scale_image_hook,
    .log_hook = flis_layer_scale_log_hook,
    .description = N_("Per-layer scale"),
    .mem_ratio = 1.0f,
    .flags = 0,
    .serialize = flis_layer_scale_serialize,
    .deserialize = flis_layer_scale_deserialize,
};

/* NB: op_desc_flis_layer_scale itself stays registered even though nothing
 * captures one any more — documents recorded before the joint records
 * (nde_joint.h) still carry per-layer "flis.layer_scale" steps, and those
 * must go on deserializing and replaying. */

/*
 * flis_background_neutralise — scale each mono layer so that the screen-blend
 * composite has a neutral (equal-RGB) background.
 *
 * The algorithm (from the linear approximation for small background values):
 *   M^c = Σ_i  s_i · m_i · T_i^c   (composite background in channel c)
 *
 * Setting M^R = M^G = M^B = M_target gives the 3×N linear system T·a = 1
 * where a_i = s_i·m_i and T_i^c is the normalised tint of layer i.
 * Solved via SVD pseudoinverse; normalised so that the overall composite
 * brightness is preserved.
 *
 * Only mono (single-channel) layers participate; RGB layers are skipped.
 *
 * Returns 0 on success, non-zero on failure.
 */
int flis_background_neutralise(void) {
    return flis_background_neutralise_layers(NULL);
}

/* Solve T · a = (1,1,1)^T for ALL eligible layers simultaneously.
 * a_i = s_i · m_i is the target composite contribution of layer i;
 * the actual scale factor is then s_i = old_bg · a_i / m_i.
 *
 * Key insight: even when a layer requires a_i < 0 (infeasible with
 * positive scaling), the OTHER layers' coefficients from this global
 * solve still correctly balance the channels where the infeasible
 * layer has zero tint.  Re-solving after removing the infeasible
 * layer destroys that balance, so the coefficients from the single
 * global solve are always applied and any infeasible layer is merely
 * left unscaled (s = 1). */
int flis_layers_match_solve(const double *tints, const double *medians, int N,
                            double *s_out, guint8 *infeasible_out, gchar **why) {
    if (why)
        *why = NULL;
    if (N <= 0 || !tints || !medians || !s_out) {
        if (why) *why = g_strdup(_("there are no layers to match"));
        return 2;
    }
    double *T = calloc(3 * N, sizeof(double));
    double *a = calloc(N, sizeof(double));
    if (!T || !a) {
        PRINT_ALLOC_ERR;
        free(T); free(a);
        if (why) *why = g_strdup(_("out of memory"));
        return 2;
    }
    for (int c = 0; c < 3; c++)
        for (int i = 0; i < N; i++)
            T[c * N + i] = tints[i * 3 + c];

    double old_bg = 0.0;
    for (int i = 0; i < N; i++)
        old_bg += medians[i] * (T[0*N+i] + T[1*N+i] + T[2*N+i]);
    old_bg /= 3.0;
    if (old_bg <= 0.0) {
        free(T); free(a);
        if (why) *why = g_strdup(_("the composite background level is zero"));
        return 1;
    }

    /* Rescaling a layer moves the composite along that layer's tint direction,
     * so if every tint points the SAME way the composite's colour is fixed
     * whatever the scales and there is no neutralisation to perform.  The
     * pseudoinverse does not say so: for a neutral direction — which is what
     * every untinted layer gets, 1/1/1 — the system is consistent, and the
     * minimum-norm answer would silently equalise the medians and call it a
     * colour match.  Check the directions before trusting the solve. */
    double ref[3] = { 0.0, 0.0, 0.0 };
    gboolean have_ref = FALSE, spans = FALSE;
    for (int i = 0; i < N && !spans; i++) {
        double v[3] = { T[i], T[N + i], T[2*N + i] };
        double nrm = sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
        if (nrm <= 0.0)
            continue;   /* a zero tint adds nothing to the composite */
        for (int c = 0; c < 3; c++)
            v[c] /= nrm;
        if (!have_ref) {
            ref[0] = v[0]; ref[1] = v[1]; ref[2] = v[2];
            have_ref = TRUE;
        } else if (fabs(v[0] - ref[0]) > 1e-6 || fabs(v[1] - ref[1]) > 1e-6 ||
                   fabs(v[2] - ref[2]) > 1e-6) {
            spans = TRUE;
        }
    }
    if (!spans) {
        free(T); free(a);
        if (why)
            *why = g_strdup(_("every layer carries the same tint, so rescaling "
                    "them cannot change the composite's colour — assign "
                    "different tints to the layers first"));
        return 2;
    }

    const double b_unit[3] = { 1.0, 1.0, 1.0 };
    if (pseudoinverse_solve(T, N, b_unit, a)) {
        free(T); free(a);
        if (why) *why = g_strdup(_("the tint matrix is degenerate"));
        return 2;
    }

    for (int i = 0; i < N; i++) {
        gboolean infeasible = a[i] <= 0.0 || medians[i] <= 0.0;
        if (infeasible_out)
            infeasible_out[i] = infeasible ? 1 : 0;
        s_out[i] = infeasible ? 1.0 : (old_bg * a[i]) / medians[i];
    }
    free(T); free(a);
    return 0;
}

/* The factors for several layers are calculated as if each of them were added in
 * full to the others: say which one is not. */
static void warn_partial_layer(const flis_layer_t *lay, const char *what) {
    const char *name = lay->layer_name ? lay->layer_name : "?";
    const flis_group_t *grp = lay->group_id ? flis_group_get_by_id(lay->group_id) : NULL;
    if (!lay->visible || (grp && !grp->visible))
        siril_log_warning(_("%s: layer '%s' is hidden but counts as if it were visible, "
                            "the result will be right when it is shown\n"), what, name);
    if (lay->opacity < 1.f || (grp && grp->opacity < 1.f))
        siril_log_warning(_("%s: layer '%s' counts as if its opacity were 1, the "
                            "background will not be neutral with its opacity of %.2f\n"),
                          what, name, lay->opacity * (grp ? grp->opacity : 1.f));
}

/*
 * flis_background_neutralise_layers — same as flis_background_neutralise but
 * operates only on the specified layer subset (a GSList of flis_layer_t*).
 * If @layer_subset is NULL, falls back to operating on all layers.
 */
int flis_background_neutralise_layers(GSList *layer_subset) {
    if (!is_current_image_flis() || !com.uniq || !com.uniq->layers) return 1;
    /* One record across several layers' lineages cannot join an insertion
     * point armed on one of them (nde_op_class.c).  A replay is exempt: it is
     * reproducing a record that already exists and captures nothing. */
    if (!processing_is_reserved_for_replay() &&
        nde_history_edit_refuses_op(_("Matching layers"))) return 1;
    if (flis_locks_refuse_op(layer_subset, _("Matching layers"))) return 1;
    GSList *target = layer_subset ? layer_subset : com.uniq->layers;

    int total = g_slist_length(target);
    flis_layer_t **layers_arr = calloc(total, sizeof(flis_layer_t *));
    double *medians = calloc(total, sizeof(double));
    double *tints   = calloc(3 * total, sizeof(double));
    if (!layers_arr || !medians || !tints) {
        PRINT_ALLOC_ERR;
        free(layers_arr); free(medians); free(tints);
        return 1;
    }

    int N = 0, n_skipped = 0;
    for (GSList *l = target; l; l = l->next) {
        flis_layer_t *lay = (flis_layer_t *)l->data;
        if (!lay || !lay->fit) continue;
        /* The analysis is defined over tinted mono layers: an RGB layer
         * carries its own colour and there is no single tint to scale it
         * along.  Say so — it still lights the composite this is trying to
         * neutralise, so the prediction below cannot account for it. */
        if (lay->fit->naxes[2] != 1) {
            siril_log_warning(_("FLIS: layers match — skipping RGB layer '%s' "
                    "(only tinted mono layers are matched)\n"),
                    lay->layer_name ? lay->layer_name : "?");
            n_skipped++;
            continue;
        }
        if (!lay->fit->fdata && !lay->fit->data) continue;
        if (!lay->has_tint)
            siril_log_warning(_("FLIS: layers match — layer '%s' has no tint "
                    "and is treated as neutral white\n"),
                    lay->layer_name ? lay->layer_name : "?");

        imstats *st = statistics(NULL, -1, lay->fit, 0, NULL, STATS_BASIC, SINGLE_THREADED);
        if (!st) {   /* an empty layer adds nothing to the background */
            siril_log_warning(_("FLIS: layers match — layer '%s' is black and is left alone\n"),
                    lay->layer_name ? lay->layer_name : "?");
            continue;
        }
        warn_partial_layer(lay, _("Layers match"));
        tints[N * 3 + 0] = lay->has_tint ? lay->layer_tint.r : 1.0;
        tints[N * 3 + 1] = lay->has_tint ? lay->layer_tint.g : 1.0;
        tints[N * 3 + 2] = lay->has_tint ? lay->layer_tint.b : 1.0;
        double med = st->median;
        free_stats(st);
        if (lay->fit->type == DATA_USHORT)
            med /= USHRT_MAX_DOUBLE;
        medians[N] = med;
        layers_arr[N] = lay;
        N++;
    }

    if (N == 0) {
        siril_log_warning(_("FLIS: background neutralise — no eligible mono layers found\n"));
        free(layers_arr); free(medians); free(tints);
        return 1;
    }

    double *s = calloc(N, sizeof(double));
    guint8 *infeasible = calloc(N, sizeof(guint8));
    if (!s || !infeasible) {
        PRINT_ALLOC_ERR;
        free(layers_arr); free(medians); free(tints); free(s); free(infeasible);
        return 1;
    }
    gchar *why = NULL;
    int rc = flis_layers_match_solve(tints, medians, N, s, infeasible, &why);
    if (rc) {
        siril_log_warning(_("FLIS: layers match — %s\n"), why ? why : "?");
        g_free(why);
        free(layers_arr); free(medians); free(tints); free(s); free(infeasible);
        return 1;
    }

    double old_bg = 0.0;
    for (int i = 0; i < N; i++)
        old_bg += medians[i] * (tints[i*3] + tints[i*3+1] + tints[i*3+2]);
    old_bg /= 3.0;

    /* Every participant's chain gains the joint record, so every participant needs a
     * replay starting point — the infeasible ones included (their factor recomputes
     * at replay and may become feasible after a tint edit). */
    nde_stored stored = { 0 };
    gboolean ok = TRUE;
    for (int i = 0; i < N && ok && !processing_is_reserved_for_replay(); i++)
        ok = nde_store_baseline(&stored, layers_arr[i]->fit, layers_arr[i]->item_id);
    if (!ok) {
        nde_stored_withdraw(&stored);
        free(layers_arr); free(medians); free(tints); free(s); free(infeasible);
        return undo_storage_refused(_("Layers match"));
    }

    siril_log_info(_("FLIS: background neutralise scale factors:\n"));
    double new_bg[3] = { 0.0, 0.0, 0.0 };
    /* NDE provenance: ONE Tier-A "flis.layers_match" JOINT record for the
     * whole operation (nde_joint.h) — a member of every participant's chain,
     * recomputing this very analysis at replay so it adapts to upstream
     * changes (a re-assigned tint) instead of replaying frozen factors.
     * Suppressed during replay (a Tier-C script re-run must not grow the log
     * it is reproducing). */
    gboolean replaying = processing_is_reserved_for_replay();
    for (int i = 0; i < N; i++) {
        const char *name = layers_arr[i]->layer_name ? layers_arr[i]->layer_name : "?";
        if (infeasible[i]) {
            double tr = tints[i*3], tg = tints[i*3+1], tb = tints[i*3+2];
            const char *dom = (tr >= tg && tr >= tb) ? "R" : (tg >= tr && tg >= tb) ? "G" : "B";
            const char *low = (tr <= tg && tr <= tb) ? "R" : (tg <= tr && tg <= tb) ? "G" : "B";
            siril_log_warning(
                _("  %-24s  x1.0000  (left unscaled — %s-dominant tint infeasible, increase %s component)\n"),
                name, dom, low);
        } else {
            siril_log_info("  %-24s  x%.4f  (median %.5f -> %.5f)\n",
                name, s[i], medians[i], medians[i] * s[i]);
            affine_layer_pixels(layers_arr[i]->fit, s[i], 0.0);
            invalidate_stats_from_fit(layers_arr[i]->fit);
        }
        for (int c = 0; c < 3; c++)
            new_bg[c] += s[i] * medians[i] * tints[i * 3 + c];
    }
    if (replaying) {
        /* no capture */
    } else {
        struct nde_joint_layers_match_data *p = nde_joint_layers_match_data_new(N);
        nde_pin_spec *pins = g_new0(nde_pin_spec, N);
        gchar **roles = g_new0(gchar *, N);
        GString *summary = g_string_new(_("Layers match"));
        const char *sep = " — ";
        for (int i = 0; i < N; i++) {
            flis_layer_t *lay = layers_arr[i];
            p->parts[i].item_id = lay->item_id;
            p->parts[i].name = g_strdup(lay->layer_name ? lay->layer_name : "");
            p->parts[i].tinted = lay->has_tint;
            p->parts[i].tint[0] = lay->has_tint ? lay->layer_tint.r : 1.0;
            p->parts[i].tint[1] = lay->has_tint ? lay->layer_tint.g : 1.0;
            p->parts[i].tint[2] = lay->has_tint ? lay->layer_tint.b : 1.0;
            p->parts[i].diag_scale = s[i];
            p->parts[i].diag_offset = 0.0;
            roles[i] = g_strdup_printf("in%d", i);
            pins[i].role = roles[i];
            pins[i].item_id = lay->item_id;
            pins[i].record_id = nde_history_last_record_for_item(lay->item_id);
            if (lay->layer_name && *lay->layer_name) {
                g_string_append(summary, sep);
                g_string_append(summary, lay->layer_name);
                sep = ", ";
            }
        }
        nde_capture_from_descriptor_pinned(&op_desc_flis_layers_match,
                p, summary->str, NULL, layers_arr[0]->item_id, pins, N);
        for (int i = 0; i < N; i++)
            g_free(roles[i]);
        g_free(roles);
        g_free(pins);
        g_string_free(summary, TRUE);
        nde_joint_layers_match_data_free(p);
    }
    nde_stored_done(&stored);
    siril_log_info(
        _("FLIS: predicted composite background  R:%.5f  G:%.5f  B:%.5f  (target %.5f each)\n"), new_bg[0], new_bg[1], new_bg[2], old_bg);
    if (n_skipped)
        siril_log_warning(_("FLIS: layers match — the prediction covers the %d "
                "matched layer(s) only; %d RGB layer(s) also light the "
                "composite and were left alone\n"), N, n_skipped);
    /* The tints span a plane, not necessarily all three channels: with no blue
     * anywhere the solve balances what it can reach and leaves B where it is.
     * The numbers above already show that; name it, so it reads as a property
     * of the tints rather than as a failed match.  (An infeasible layer left
     * unscaled lands here too, and has said so per-layer already.) */
    for (int c = 0; c < 3; c++) {
        if (fabs(new_bg[c] - old_bg) > 1e-4 * MAX(old_bg, 1e-6)) {
            siril_log_warning(_("FLIS: layers match — the assigned tints could "
                    "not carry the background to neutral in every channel; "
                    "diversify the tints for a closer match\n"));
            break;
        }
    }

    free(layers_arr); free(medians); free(tints); free(s); free(infeasible);
    gui_iface.flis_invalidate_composite();
    return 0;
}

/* =======================================================================
 * Group colour calibration (CC / PCC / SPCC on a layer group)
 *
 * The three calibration algorithms all reduce to a per-channel affine
 * transform of the RGB image they run on:  C_c' = K_c*C_c + O_c.  For a
 * layer group whose tinted mono layers composite to colour (screen-linear
 * approximation, as layers match), that transform is distributed into
 * per-layer affine factors  x_i' = a_i*x_i + b_i  such that
 *   - the signal scaling is matched per layer in the tint-weighted
 *     least-squares sense (exact for pure tints):
 *       a_i = sum_c K_c*(T_i^c)^2 / sum_c (T_i^c)^2
 *   - the composite BACKGROUND transforms exactly per channel:
 *       sum_i T_i^c * b_i = K_c*B_c + O_c - sum_i T_i^c*a_i*m_i
 *     solved via the same SVD pseudoinverse layers match uses; the tint
 *     matrix must span RGB (the "sufficient colour diversity" caveat).
 *
 * Each affected layer then gets one Tier-A "flis.layer_scale" NDE record
 * so the operation appears in the history per layer, replayable,
 * amendable and deletable, with one compound undo entry coupled to the
 * whole record range.
 * ======================================================================= */

/*
 * flis_group_composites_to_colour — cheap sensitivity predicate: does the
 * group plausibly composite to a COLOUR image the calibration tools can
 * work on?  TRUE when it has at least two calibratable mono members and at
 * least one carries a non-neutral tint.  The strict tint-diversity check
 * (rank of the tint matrix) happens at apply time with a clear error;
 * this only drives menu sensitivity.
 */
gboolean flis_group_composites_to_colour(const flis_group_t *grp) {
    if (!grp || !com.uniq)
        return FALSE;
    int n_mono = 0;
    gboolean tinted = FALSE;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = l->data;
        if (!lay || lay->group_id != grp->item_id || !lay->fit)
            continue;
        if (lay->fit->naxes[2] != 1)
            continue;
        if (!lay->fit->fdata && !lay->fit->data)
            continue;
        n_mono++;
        if (lay->has_tint && (lay->layer_tint.r != lay->layer_tint.g ||
                              lay->layer_tint.g != lay->layer_tint.b))
            tinted = TRUE;
    }
    return n_mono >= 2 && tinted;
}

/*
 * flis_document_has_wcs_donor — TRUE when some layer can donate a plate
 * solve to the group composite.
 * Drives PCC/SPCC sensitivity for the group-calibration path; mirrors the
 * donor search in flis_composite_take_solution.
 */
gboolean flis_document_has_wcs_donor(void) {
    if (!com.uniq)
        return FALSE;
    for (GSList *l = com.uniq->layers; l; l = l->next) {
        flis_layer_t *lay = l->data;
        if (lay && lay->fit && has_wcs(lay->fit))
            return TRUE;
    }
    return FALSE;
}

/* Filter @members down to the calibratable set (mono layers with pixel
 * data), warning about anything skipped.  Returns a new GSList. */
static GSList *group_calib_eligible(GSList *members) {
    GSList *out = NULL;
    for (GSList *l = members; l; l = l->next) {
        flis_layer_t *lay = l->data;
        if (!lay || !lay->fit)
            continue;
        if (lay->fit->naxes[2] != 1) {
            siril_log_warning(_("Group calibration: skipping RGB layer '%s' "
                    "(only tinted mono layers are calibrated)\n"),
                    lay->layer_name ? lay->layer_name : "?");
            continue;
        }
        if (!lay->fit->fdata && !lay->fit->data)
            continue;
        out = g_slist_append(out, lay);
    }
    return out;
}

void flis_composite_take_solution(fits *composite, GSList *members) {
    flis_layer_t *donor = NULL;
    for (int i = 0; i < 2 && !donor; i++)
        for (GSList *l = i ? com.uniq->layers : members; l && !donor; l = l->next) {
            flis_layer_t *lay = l->data;
            if (lay && lay->fit && has_wcs(lay->fit))
                donor = lay;
        }
    if (!donor) return;
    copy_fits_metadata(donor->fit, composite);
    flis_wcs_from_layer_to_canvas(composite, donor->position_x, donor->position_y, donor->fit->ry, composite->ry);
}

/* Render the colour composite of @members (group sub-composite: screen
 * stack over black, no canvas background) with the plate solution of a
 * layer, so PCC/SPCC can run photometry on it.  Caller owns the returned fits. */
static fits *flis_group_render_calib_composite(GSList *members, gchar **err) {
    flis_render_ctx ctx = { 0 };
    ctx.canvas_w = com.uniq->canvas_w;
    ctx.canvas_h = com.uniq->canvas_h;
    ctx.groups   = com.uniq->groups;
    fits *composite = flis_render_layers_ctx(members, &ctx, TRUE, FALSE);
    if (!composite) {
        if (err) *err = g_strdup(_("could not render the group composite"));
        return NULL;
    }
    if (composite->naxes[2] != 3) {
        if (err) *err = g_strdup(_("the group does not composite to a colour image"));
        clearfits(composite);
        free(composite);
        return NULL;
    }
    flis_composite_take_solution(composite, members);
    return composite;
}

/* The PURE distribution, shared by the live apply and the joint-record
 * replay (nde_joint.c): map the composite-level per-channel affine (@K, @O)
 * onto per-layer factors given @N layers' tints (@tints, N RGB triples) and
 * background medians.  Returns 0 with @a_out/@b_out filled; non-zero with a
 * heap reason in @why on a degenerate/unreachable/negative solution (nothing
 * partial is usable then).  No logging, no layer access. */
int flis_group_distribute(const double *tints, const double *medians, int N,
                          const double K[3], const double O[3],
                          double *a_out, double *b_out, gchar **why) {
    if (why)
        *why = NULL;
    double *T = calloc(3 * N, sizeof(double));
    if (!T) {
        PRINT_ALLOC_ERR;
        return 1;
    }
    for (int c = 0; c < 3; c++)
        for (int i = 0; i < N; i++)
            T[c * N + i] = tints[i * 3 + c];

    /* Per-layer signal scaling: tint-weighted least squares over channels.
     * A zero-tint layer contributes nothing to the composite: untouched. */
    for (int i = 0; i < N; i++) {
        double num = 0.0, den = 0.0;
        for (int c = 0; c < 3; c++) {
            double t = T[c * N + i];
            num += K[c] * t * t;
            den += t * t;
        }
        a_out[i] = den <= 0.0 ? 1.0 : num / den;
    }

    /* Exact background transform: solve T*b = r with
     * r_c = K_c*B_c + O_c - sum_i T_i^c*a_i*m_i. */
    double r[3];
    for (int c = 0; c < 3; c++) {
        double B_c = 0.0, scaled_c = 0.0;
        for (int i = 0; i < N; i++) {
            B_c      += T[c * N + i] * medians[i];
            scaled_c += T[c * N + i] * a_out[i] * medians[i];
        }
        r[c] = K[c] * B_c + O[c] - scaled_c;
    }
    if (pseudoinverse_solve(T, N, r, b_out)) {
        if (why)
            *why = g_strdup(_("the tint matrix is degenerate"));
        free(T);
        return 1;
    }
    /* The pseudoinverse returns a least-squares answer even for a
     * rank-deficient tint matrix; verify the background system actually
     * closed, or the calibration silently misses a channel. */
    for (int c = 0; c < 3; c++) {
        double got = 0.0;
        for (int i = 0; i < N; i++)
            got += T[c * N + i] * b_out[i];
        if (fabs(got - r[c]) > 1e-6) {
            if (why)
                *why = g_strdup_printf(_("the layer tints do not span enough "
                        "colours to carry the calibration (channel %c "
                        "unreachable) — diversify the assigned tints"), "RGB"[c]);
            free(T);
            return 1;
        }
    }
    for (int i = 0; i < N; i++) {
        if (a_out[i] < 0.0) {
            if (why)
                *why = g_strdup_printf(_("layer %d would need a negative scale"), i);
            free(T);
            return 1;
        }
    }
    free(T);
    return 0;
}

/*
 * Distribute the per-channel affine calibration (@K, @O) of the group
 * composite into per-layer factors and apply them to @members, capturing
 * NDE provenance: ONE Tier-A "flis.group_calibration" JOINT record
 * (nde_joint.h) whose params carry the operation's own inputs — @calib when
 * the caller has them (the group-calibration hook), or just the direct
 * K/O affine (kind NDE_JOINT_GROUP_DIRECT) when it does not.  Called under
 * the FLIS stack writer lock (layer-worker hook context).  Returns 0 on
 * success; on failure nothing was mutated.
 */
int flis_group_apply_channel_calibration_full(GSList *members, const double K[3],
                                              const double O[3], const char *label,
                                              const struct flis_group_calib_args *calib) {
    nde_stored stored = { 0 };
    GSList *eligible = group_calib_eligible(members);
    int N = g_slist_length(eligible);
    if (N == 0) {
        siril_log_error(_("Group calibration: no eligible mono layers in the group\n"));
        g_slist_free(eligible);
        return 1;
    }

    flis_layer_t **layers_arr = calloc(N, sizeof(flis_layer_t *));
    double *medians = calloc(N, sizeof(double));
    double *tints = calloc(3 * N, sizeof(double));
    double *a = calloc(N, sizeof(double));
    double *b = calloc(N, sizeof(double));
    if (!layers_arr || !medians || !tints || !a || !b) {
        PRINT_ALLOC_ERR;
        goto fail;
    }

    int i = 0;
    for (GSList *l = eligible; l; l = l->next, i++) {
        flis_layer_t *lay = l->data;
        layers_arr[i] = lay;
        tints[i * 3 + 0] = lay->has_tint ? lay->layer_tint.r : 1.0;
        tints[i * 3 + 1] = lay->has_tint ? lay->layer_tint.g : 1.0;
        tints[i * 3 + 2] = lay->has_tint ? lay->layer_tint.b : 1.0;
        if (!lay->has_tint)
            siril_log_warning(_("Group calibration: layer '%s' has no tint and "
                    "is treated as neutral white\n"),
                    lay->layer_name ? lay->layer_name : "?");
        else if (lay->layer_tint.r <= 0 && lay->layer_tint.g <= 0 &&
                 lay->layer_tint.b <= 0)
            siril_log_warning(_("Group calibration: layer '%s' has a zero "
                    "tint — left unscaled\n"),
                    lay->layer_name ? lay->layer_name : "?");
        imstats *st = statistics(NULL, -1, lay->fit, 0, NULL, STATS_BASIC,
                                 SINGLE_THREADED);
        if (!st) {
            siril_log_error(_("Group calibration: layer '%s' is black, hide it or take it "
                              "out of the group\n"), lay->layer_name ? lay->layer_name : "?");
            goto fail;
        }
        warn_partial_layer(lay, _("Group calibration"));
        double med = st->median;
        free_stats(st);
        if (lay->fit->type == DATA_USHORT)
            med /= USHRT_MAX_DOUBLE;
        medians[i] = med;
    }

    gchar *why = NULL;
    if (flis_group_distribute(tints, medians, N, K, O, a, b, &why)) {
        siril_log_error(_("Group calibration: %s\n"), why ? why : "?");
        g_free(why);
        goto fail;
    }

    /* Apply + provenance, mirroring flis_background_neutralise_layers. */
    gboolean replaying = processing_is_reserved_for_replay();
    /* Every participant needs a replay starting point, factors of 1
     * included — the recompute may derive something else for it. */
    gboolean ok = TRUE;
    for (i = 0; i < N && ok && !replaying; i++)
        ok = nde_store_baseline(&stored, layers_arr[i]->fit, layers_arr[i]->item_id);
    if (!ok) {
        undo_storage_refused(label);
        goto fail;
    }
    siril_log_info(_("Group calibration per-layer factors:\n"));
    for (i = 0; i < N; i++) {
        const char *name = layers_arr[i]->layer_name ? layers_arr[i]->layer_name : "?";
        siril_log_info("  %-24s  x%.4f %+.5f\n", name, a[i], b[i]);
        if (a[i] == 1.0 && b[i] == 0.0)
            continue;
        affine_layer_pixels(layers_arr[i]->fit, a[i], b[i]);
        invalidate_stats_from_fit(layers_arr[i]->fit);
    }
    if (replaying) {
        /* no capture */
    } else {
        struct nde_joint_group_calib_data *p = nde_joint_group_calib_data_new(N);
        nde_pin_spec *pins = g_new0(nde_pin_spec, N);
        gchar **roles = g_new0(gchar *, N);
        for (i = 0; i < N; i++) {
            flis_layer_t *lay = layers_arr[i];
            p->parts[i].item_id = lay->item_id;
            p->parts[i].name = g_strdup(lay->layer_name ? lay->layer_name : "");
            p->parts[i].tinted = lay->has_tint;
            p->parts[i].tint[0] = lay->has_tint ? lay->layer_tint.r : 1.0;
            p->parts[i].tint[1] = lay->has_tint ? lay->layer_tint.g : 1.0;
            p->parts[i].tint[2] = lay->has_tint ? lay->layer_tint.b : 1.0;
            p->parts[i].diag_scale = a[i];
            p->parts[i].diag_offset = b[i];
            roles[i] = g_strdup_printf("in%d", i);
            pins[i].role = roles[i];
            pins[i].item_id = lay->item_id;
            pins[i].record_id = nde_history_last_record_for_item(lay->item_id);
        }
        for (int c = 0; c < 3; c++) {
            p->diag_K[c] = K[c];
            p->diag_O[c] = O[c];
        }
        if (calib) {
            p->kind = (gint)calib->kind;
            p->group_id = calib->group_id;
            p->manual = calib->manual;
            memcpy(p->manual_kw, calib->manual_kw, sizeof(p->manual_kw));
            p->white_sel = calib->white_sel;
            p->black_sel = calib->black_sel;
            p->low = calib->low;
            p->high = calib->high;
            if (calib->pcc) {
                const op_descriptor *pop = op_descriptor_by_id("color.photometric_cc");
                if (pop && pop->serialize)
                    p->pcc_blob = pop->serialize(calib->pcc);
            }
        } else {
            p->kind = NDE_JOINT_GROUP_DIRECT;
        }
        gchar *summary = g_strdup_printf("%s (%d %s)", label, N, _("layers"));
        nde_capture_from_descriptor_pinned(&op_desc_flis_group_calibration,
                p, summary, NULL, layers_arr[0]->item_id, pins, N);
        for (i = 0; i < N; i++)
            g_free(roles[i]);
        g_free(roles);
        g_free(pins);
        g_free(summary);
        nde_joint_group_calib_data_free(p);
    }
    nde_stored_done(&stored);

    free(layers_arr); free(medians); free(tints); free(a); free(b);
    g_slist_free(eligible);
    gui_iface.flis_invalidate_composite();
    return 0;

fail:
    nde_stored_withdraw(&stored);
    free(layers_arr); free(medians); free(tints); free(a); free(b);
    g_slist_free(eligible);
    return 1;
}

int flis_group_apply_channel_calibration(GSList *members, const double K[3],
                                         const double O[3], const char *label) {
    return flis_group_apply_channel_calibration_full(members, K, O, label, NULL);
}

void free_flis_group_calib_args(void *p) {
    struct flis_group_calib_args *args = p;
    if (!args)
        return;
    if (args->pcc) {
        if (args->pcc->destroy_fn)
            args->pcc->destroy_fn(args->pcc);
        else
            free(args->pcc);
    }
    free(args);
}

struct flis_group_calib_args *new_flis_group_calib_args(void) {
    struct flis_group_calib_args *p = calloc(1, sizeof(*p));
    if (p)
        p->destroy_fn = free_flis_group_calib_args;
    return p;
}

/*
 * generic_layer_worker hook: run one of the colour-calibration algorithms
 * against the composite of a layer group and distribute the result into
 * the group's layers.  args->user is a struct flis_group_calib_args.
 */
int flis_group_calibration_hook(struct generic_layer_args *args) {
    struct flis_group_calib_args *p = args->user;
    if (!p)
        return 1;
    /* One record across several layers' lineages cannot join an insertion
     * point armed on one of them (nde_op_class.c).  Refused here rather than
     * in the distribution step so a PCC run does not do its photometry first.
     * A replay is exempt: it captures nothing. */
    if (!processing_is_reserved_for_replay() &&
        nde_history_edit_refuses_op(_("Calibrating a layer group")))
        return 1;
    flis_group_t *grp = flis_group_get_by_id(p->group_id);
    if (!grp) {
        siril_log_error(_("Group calibration: group no longer exists\n"));
        return 1;
    }
    GSList *members = flis_group_get_layers(grp);
    if (!members) {
        siril_log_error(_("Group calibration: the group has no layers\n"));
        return 1;
    }
    /* Measure exactly what will be corrected.  The composite is what the
     * algorithm derives K/O from, and the distribution below reaches only the
     * tinted mono layers — so rendering it from the whole group would let an
     * RGB member's light set a correction the mono layers then absorb on its
     * behalf, over-correcting them by that member's share. */
    if (flis_locks_refuse_op(members, _("Calibrating a layer group"))) {
        g_slist_free(members);
        return 1;
    }
    GSList *members_owned = members;
    members = group_calib_eligible(members_owned);
    g_slist_free(members_owned);
    if (!members) {
        siril_log_error(_("Group calibration: no eligible mono layers in the group\n"));
        return 1;
    }

    double K[3], O[3];
    int rv = 1;

    if (p->kind == FLIS_GROUP_CALIB_CC && p->manual) {
        /* Manual white balance: per-channel multipliers, no offset. */
        for (int c = 0; c < 3; c++) {
            K[c] = p->manual_kw[c];
            O[c] = 0.0;
        }
        rv = 0;
    } else {
        gchar *err = NULL;
        fits *composite = flis_group_render_calib_composite(members, &err);
        if (!composite) {
            siril_log_error(_("Group calibration: %s\n"), err ? err : "?");
            g_free(err);
            g_slist_free(members);
            return 1;
        }
        if (p->kind == FLIS_GROUP_CALIB_CC) {
            double kw[3] = { 0 }, bg[3] = { 0 };
            get_coeff_for_wb(composite, p->white_sel, p->black_sel, kw, bg,
                             get_normalized_value(composite), p->low, p->high);
            if (kw[0] > 0.0 && kw[1] > 0.0 && kw[2] > 0.0) {
                /* calibrate(): C' = (C - bg)*kw + bg  ==  kw*C + bg*(1-kw) */
                for (int c = 0; c < 3; c++) {
                    K[c] = kw[c];
                    O[c] = bg[c] * (1.0 - kw[c]);
                }
                rv = 0;
            } else {
                siril_log_error(_("Group calibration: could not compute white "
                        "balance from the selections\n"));
            }
        } else {
            /* PCC / SPCC need a plate solve on the composite (transplanted
             * from a solved layer by the renderer). */
            if (!composite->keywords.wcslib) {
                siril_log_error(_("Group calibration: no plate-solved layer "
                        "with canvas geometry to take the WCS from — solve a "
                        "layer first\n"));
            } else {
                /* Run the FULL single-image pipeline via the descriptor's
                 * image hook — it measures the FWHM, fetches and projects
                 * the star catalogue into pcc->ref_stars, and only then
                 * calls photometric_cc().  Calling photometric_cc()
                 * directly crashes on the NULL ref_stars. */
                struct generic_img_args ia = { 0 };
                ia.user = p->pcc;
                rv = photometric_cc_image_hook(&ia, composite, com.max_thread);
                p->pcc->fit = NULL;
                if (!rv && p->pcc->have_effective) {
                    /* apply_photometric_color_correction():
                     * C' = kw*C + (bg_mean - bg*kw) */
                    double bg_mean = (p->pcc->eff_bg[0] + p->pcc->eff_bg[1] +
                                      p->pcc->eff_bg[2]) / 3.0;
                    for (int c = 0; c < 3; c++) {
                        K[c] = p->pcc->eff_kw[c];
                        O[c] = bg_mean - p->pcc->eff_bg[c] * K[c];
                    }
                } else {
                    rv = 1;
                }
            }
        }
        clearfits(composite);
        free(composite);
    }

    if (!rv) {
        const char *label =
            p->kind == FLIS_GROUP_CALIB_CC  ? _("Colour calibration (group)") :
            p->kind == FLIS_GROUP_CALIB_PCC ? _("Photometric CC (group)") :
                                              _("Spectrophotometric CC (group)");
        const gboolean replaying = processing_is_reserved_for_replay();
        historic *undo = NULL;
        if (!replaying && undo_prepare_flis_layers(members, members, UNDO_PIXELS, label, &undo)) {
            g_slist_free(members);
            return undo_storage_refused(label);
        }
        rv = flis_group_apply_channel_calibration_full(members, K, O, label, p);
        if (!replaying)
            undo_conclude_layers(undo, rv);
    }
    g_slist_free(members);
    return rv;
}

