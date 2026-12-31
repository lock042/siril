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
#ifndef _NDE_SNAPSTORE_H_
#define _NDE_SNAPSTORE_H_

/**
 * \file nde_snapstore.h
 * \brief Shared refcounted pixel-snapshot store (convergence phase C1,
 * nde-convergence-plan.md; sketch §7 decision 13).
 *
 * One snapshot = one delete-on-close swap file holding a fits' pixels plus
 * the geometry/WCS needed to reconstruct it.  Snapshots are refcounted;
 * owners today are the NDE checkpoint tables (baseline pinned per item,
 * barrier outputs per record), the LRU cache pool below, and — from C2 —
 * undo entries' main pixel snapshots.
 *
 * TAG REGISTRY: a snapshot may carry one position tag
 * {item_id, record_id, post}: post=FALSE means "state just BEFORE
 * record_id" (undo entries), post=TRUE "state just AFTER" (barrier
 * checkpoints, redo counterparts, replay deposits; the baseline is
 * POST(0)).  The registry holds NO references — it indexes live snapshots
 * and an entry vanishes when the last owner unrefs.  Lookups return fresh
 * fits copies, never handles.
 *
 * LRU POOL: store-owned deposits made by the replay driver so successive
 * history edits restart near the edit point instead of the baseline.
 * Bounded by com.pref.nde_cache_mb of DISK (swap files, not RAM); evicted
 * by LRU, by the invalidation rules (any edit at position M drops
 * POST(K>=M) and PRE(K>M) pool entries for that item), and wholesale on
 * document change.  The pool is pure cache: correctness never depends on
 * it.
 *
 * Threading: an internal strict-LEAF mutex guards the registry/pool
 * bookkeeping; refcounts are atomic; all swap I/O and fits copies run
 * OUTSIDE the lock.  nde_snap_unref() may take the leaf mutex (final-unref
 * deregistration), so never call it while holding another NDE leaf lock —
 * use the steal-then-unref pattern (see nde_checkpoint.c).
 */

#include <glib.h>

#include "core/nde/nde_state.h"
#include "core/nde/nde_swapdir.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct nde_snap nde_snap;

/* ---- snapshot lifecycle ------------------------------------------------ */

/** Deep-copy @st's pixels (+ geometry/WCS) and its canvas position into a
 *  fresh snapshot, ref 1.  NULL on error, with errno set.  When the write
 *  fails for lack of space (ENOSPC, EDQUOT, or ENOMEM from tmpfs) the LRU
 *  pool is reclaimed and the write retried once, so a pin never fails while
 *  cache holds the space.  That takes the store's leaf lock, so do not call
 *  this holding another NDE leaf lock.  @st is only read; it is not taken
 *  over. */
nde_snap *nde_snap_create(const nde_state *st);

/** nde_snap_create() for an owner of a given @role, which picks the
 *  snapshot's storage tier (nde_swapdir.h): pins go to the disk tier when
 *  the swap directory is RAM-backed, undo and pool states to the swap
 *  directory while it has headroom.  nde_snap_create() is the PIN role. */
nde_snap *nde_snap_create_as(const nde_state *st, nde_snap_role role);

/** For the undo entry (UNDO) and the baseline (PIN) of the first operation on
 *  an item, which have the same pixels: if a live snapshot made by this function has
 *  them (fits_pixel_hash()), the new one uses its file and nothing is written.
 *  Two undo entries do not share.  Each has its own tag, position and metadata, and the
 *  file, placed as for a pin, stays until the last of them is gone. */
nde_snap *nde_snap_create_shared(const nde_state *st, nde_snap_role role);

/** One more snapshot of the same value, without a tag, for another owner.  Nothing is
 *  written. */
nde_snap *nde_snap_dup(const nde_snap *s);

/** The tier @s was stored in.  FALSE for NULL. */
gboolean nde_snap_tier(const nde_snap *s, nde_store_tier *tier);

nde_snap *nde_snap_ref(nde_snap *s);

/** Drop one reference; at zero the snapshot deregisters and its swap file
 *  vanishes.  May take the store's leaf mutex — do not call while holding
 *  another NDE leaf lock. */
void nde_snap_unref(nde_snap *s);

/** Reconstruct the stored value (caller nde_state_free()s).  The caller must
 *  hold a reference across the call. */
nde_state *nde_snap_read(const nde_snap *s);

/**
 * Read the snapshot's pixels INTO @dst, undo-restore style.  When type and
 * dimensions match, straight into @dst's own buffer (no second full-size
 * image in memory; a failed read then leaves the pixels damaged, and the result
 * is NDE_SNAP_HALF_READ); otherwise
 * into a new buffer installed only once the read succeeded.  Sets dims/type,
 * bitpix, pdata/fpdata and the keywords of nde_keywords, and invalidates the
 * stats.  Other header metadata (WCS, ICC, focal length) is deliberately NOT
 * touched — undo's historic_struct carries and restores those itself.  0 on
 * success.
 */
#define NDE_SNAP_HALF_READ 2
int nde_snap_read_into(const nde_snap *s, fits *dst);

/** Whether @s has the values 0 to 255 of an 8-bit image (fits_is_8bit()). */
gboolean nde_snap_is_8bit(const nde_snap *s);

/** On-disk payload size in bytes (for budgets/diagnostics). */
gint64 nde_snap_size(const nde_snap *s);

/* ---- placed swap files (also used by core/undo.c; the transfers
 *      themselves are core/swap_io.h) ------------------------------------ */

/** Tests only: make the next @count snapshot payload writes fail with @err,
 *  as a physically full directory would. */
void nde_swap_inject_write_failure_for_tests(int err, guint count);

/** Store a payload that is not a snapshot (undo's mask files) under the
 *  same placement, fallback and reclaim-and-retry as nde_snap_create_as():
 *  an anonymous file whose fd the caller owns, or -1 with errno set. */
int nde_swap_store_anon(nde_snap_role role, const void *payload, size_t bytes);

/** Same for a NAMED file (undo's filename-mode entries), created in the
 *  tier's session directory from @prefix and closed: the path, which the
 *  caller owns and must g_unlink, or NULL with errno set. */
gchar *nde_swap_store_named(nde_snap_role role, const gchar *prefix,
                            const void *payload, size_t bytes);

/* ---- clock and write-speed estimate (the deposit rule) ------------------ */

/** Monotonic microseconds — the clock every payload write and the replay's
 *  deposit rule are timed with.  Injectable for tests. */
gint64 nde_now_us(void);
void   nde_set_clock_for_tests(gint64 (*now_us)(void));

/** Estimated time to write a @bytes deposit to the tier it would land in,
 *  from that tier's measured write speed.  FALSE when there is no
 *  measurement yet. */
gboolean nde_snapstore_estimate_deposit_us(gint64 bytes, gint64 *us_out);

/** Tests only: pin @tier's write speed (and freeze the estimate); a rate
 *  <= 0 forgets every tier's estimate and unfreezes. */
void nde_snapstore_set_write_rate_for_tests(nde_store_tier tier, double bytes_per_sec);

/* ---- tag registry ------------------------------------------------------ */

/**
 * Tag @s as the state at a timeline position and index it.  A later tag
 * with the same key replaces the index entry (latest wins); the index
 * entry disappears when @s's last reference drops.
 */
void nde_snap_set_tag(nde_snap *s, gint item_id, gint64 record_id, gboolean post);

/** TRUE when a live snapshot is indexed at this position. */
gboolean nde_snapstore_has(gint item_id, gint64 record_id, gboolean post);

/** Where the stored value sits on the canvas, without reading its pixels back.
 *  FALSE when it has none.  @pos_x / @pos_y may be NULL. */
gboolean nde_snap_position(const nde_snap *s, gint *pos_x, gint *pos_y);

/** Give a stored value that has no canvas position one.  A value that already
 *  has a position keeps it.  For the plain → FLIS promote, where pixels stored
 *  for an image with no canvas become a layer's. */
void nde_snap_place_if_unplaced(nde_snap *s, gint pos_x, gint pos_y);
void nde_snap_shift(nde_snap *s, gint dx, gint dy);

/** @s was taken from the document: a keyword that it does not have does not
 *  exist there (nde_keywords_known()).  Before it is published only. */
void nde_snap_set_keywords_known(nde_snap *s);

/** The keywords and the plate solution of an image, to compare them. */
typedef struct {
	nde_keywords keys;
	int naxis;                /* 0: there is no solution */
	double crval[2], crpix[2], cdelt[2], pc[4];
} nde_header;

void nde_header_get(nde_header *h, const fits *f);
/** A row order that only one of them has is no difference: any mirror gives one to an
 *  image without, also two that cancel each other. */
gboolean nde_header_differs(const nde_header *a, const nde_header *b);

/** Is there the same plate solution in both, or none?  Not as strict as
 *  nde_header_differs(): one of them may have been moved in another way. */
gboolean nde_header_same_solution(const nde_header *a, const nde_header *b);
/** What nde_header_get() gives for the stored image. */
void nde_snap_header(const nde_snap *s, nde_header *h);
/** The size, the keywords and the plate solution of the stored image in one without
 *  pixels; to nde_fits_free(). */
fits *nde_snap_read_header(const nde_snap *s);

/** Does @f have other keywords or another plate solution than @s? */
gboolean nde_snap_keywords_differ(const nde_snap *s, const fits *f);

/** Read @s's tag (immutable once set).  FALSE when untagged. */
gboolean nde_snap_tag_get(const nde_snap *s, gint *item_id, gint64 *record_id, gboolean *post);

/** Fresh copy of the indexed state (caller nde_state_free()s), or NULL.
 *  Counts as a lookup (and a hit) in the stats; touches pool LRU. */
nde_state *nde_snapstore_lookup(gint item_id, gint64 record_id, gboolean post);

/* ---- LRU cache pool ---------------------------------------------------- */

/** Deposit @state as POST(@record_id) for @item_id into the pool (replaces
 *  any same-tag pool entry; evicts LRU over budget).  The same-tag entry is
 *  evicted FIRST, so when the budget pref is 0 or the write fails the tag is
 *  left empty rather than holding an older state.  Failures are silent — the
 *  pool is cache, not correctness. */
void nde_snapstore_deposit(const nde_state *state, gint item_id, gint64 record_id);

/** nde_snapstore_deposit() recording @compute_us, the replay compute the
 *  entry stands for since the previous deposit (kept for a future cost-aware
 *  eviction policy; LRU does not read it). */
void nde_snapstore_deposit_costed(const nde_state *state, gint item_id,
                                  gint64 record_id, gint64 compute_us);

/** Evict the pool entry POST(@record_id) of @item_id, if any: the replay
 *  passed that step without depositing, so what the tag holds may describe
 *  an older chain. */
void nde_snapstore_forget(gint item_id, gint64 record_id);

/** The compute cost stored with pool entry POST(@record_id).  FALSE when
 *  the pool holds none. */
gboolean nde_snapstore_pool_entry_cost(gint item_id, gint64 record_id, gint64 *compute_us);

/** Invalidation rule for an edit of @item_id: evict pool entries
 *  POST(K >= @record_id) and PRE(K > @record_id).  @record_id is an id FLOOR,
 *  not a position — pass nde_chain_invalidation_floor() for the edit's chain
 *  position, never the edited record's own id (ids are not positional).
 *  0 evicts every pool entry of the item. */
void nde_snapstore_invalidate_from(gint item_id, gint64 record_id);

/** Evict pool entries tagged with @record_id (the record was deleted or
 *  truncated — any item, PRE and POST alike). */
void nde_snapstore_evict_record(gint64 record_id);

/** Evict the whole pool (document change). */
void nde_snapstore_pool_purge(void);

/* ---- budget accounting (nde_retention.c drives these) ------------------- */

/**
 * Payload bytes of EVERY live snapshot, whoever owns it — pool, checkpoint
 * tables, undo.  This, not the pool alone, is what the single retention
 * budget is measured against (design note §7).
 */
gint64 nde_snapstore_total_bytes(void);

/** Payload bytes held by the LRU pool alone (the freely-evictable part). */
gint64 nde_snapstore_pool_bytes(void);

/**
 * Evict pool entries LRU-first until @want bytes have been freed or the pool
 * is empty; returns the bytes actually freed.  This is the SILENT half of
 * retention — losing a pool entry costs time, never a capability, so it
 * happens before anything the user must be told about.
 */
gint64 nde_snapstore_reclaim_pool(gint64 want);

/** Same, taking @prefer_tier's entries first (-1: plain LRU).  For a
 *  shortage in one tier, where freeing the other's files does not help. */
gint64 nde_snapstore_reclaim_pool_tier(gint64 want, int prefer_tier);

/** Payload bytes of every live snapshot stored in @tier. */
gint64 nde_snapstore_tier_bytes(nde_store_tier tier);

/* ---- stats (tests/diagnostics) ----------------------------------------- */

typedef struct {
	guint lookups;
	guint hits;
	guint deposits;
	guint evictions;
} nde_snapstore_stats_t;

void nde_snapstore_stats(nde_snapstore_stats_t *out);
void nde_snapstore_stats_reset(void);

#ifdef __cplusplus
}
#endif

#endif /* _NDE_SNAPSTORE_H_ */
