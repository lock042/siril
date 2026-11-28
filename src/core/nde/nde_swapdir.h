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
#ifndef _NDE_SWAPDIR_H_
#define _NDE_SWAPDIR_H_

/**
 * \file nde_swapdir.h
 * \brief Where swap files live: the two storage tiers, their per-process
 * session directories, and the placement rule.
 *
 * TIERS.  FAST is com.pref.swap_dir, as it always was.  DISK is
 * core.nde_disk_dir, or when that is empty g_get_user_cache_dir()/siril/
 * snapshots — everything stored there is re-derivable or also saved in the
 * FLIS, which is what the XDG cache class is for.  When FAST is not
 * RAM-backed and DISK is on the same filesystem there is ONE tier.
 *
 * PLACEMENT, NOT MIGRATION.  A snapshot's tier is chosen when it is created
 * and it never moves (moving would need an fd swap under readers):
 *
 *   pins (baselines, barrier outputs, mask pins): DISK first when FAST is
 *       RAM-backed — read once per replay, must never fail, live as long as
 *       the document;
 *   undo entries and pool deposits: FAST while it has headroom, else DISK.
 *
 * A create that fails the headroom test or fails to write in its first tier
 * goes to the other, then to the reclaim-and-retry in nde_snap_create().
 *
 * CLEANUP.  Snapshot files are anonymous (O_TMPFILE on Linux, unlinked at
 * creation elsewhere, delete-on-close on Windows), so a closed fd or a dead
 * process returns their space with nothing to clean.  What survives a crash
 * — undo's named filename-mode files, and on Windows delete-on-close files
 * after a power loss — lives in a SESSION directory, siril-session-XXXXXX,
 * one per process per tier, holding a lock file locked for the process
 * lifetime.  At first use of a tier directory every sibling session whose
 * lock can be taken is deleted.  Liveness comes from the lock, never from a
 * pid in the name, so concurrent Siril instances are safe.
 *
 * Threading: an internal leaf mutex guards the session table; it is held
 * across a session directory's one-time creation and sweep (small directory
 * I/O) and never together with any other NDE lock.
 */

#include <glib.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
	NDE_STORE_FAST = 0,
	NDE_STORE_DISK = 1,
} nde_store_tier;
#define NDE_STORE_NTIERS 2

/** Who will own a snapshot — decides its first-choice tier. */
typedef enum {
	NDE_SNAP_PIN,    /* baseline, barrier output, mask pin: never evicted */
	NDE_SNAP_UNDO,   /* an undo entry's state, read back interactively */
	NDE_SNAP_POOL,   /* a replay deposit: hot, disposable */
} nde_snap_role;

/* ---- the FAST headroom test (one place for the figures) ----------------
 * Estimates, expected to be tuned.  All three must hold after the write:
 *   reserve:   free space stays above max(RESERVE_MIN, RESERVE_FRACTION of
 *              the filesystem), so the directory's other users keep room;
 *   own share: Siril's FAST bytes stay below OWN_SHARE_MAX of it;
 *   memory:    when FAST is RAM-backed, available memory stays above the
 *              payload times MEM_FACTOR — the operation that follows needs
 *              working memory, and tmpfs free space says nothing about it. */
#define NDE_FAST_RESERVE_MIN      ((guint64)512 << 20)
#define NDE_FAST_RESERVE_FRACTION 0.25
#define NDE_FAST_OWN_SHARE_MAX    0.50
#define NDE_FAST_MEM_FACTOR       2.0

typedef struct {
	gboolean known;          /* statvfs answered; FALSE = assume headroom */
	guint64  fs_size;        /* bytes */
	guint64  fs_free;        /* bytes available to us */
	gboolean ram_backed;
	guint64  mem_available;  /* bytes; read only when ram_backed */
} nde_fast_status;

/** The headroom test for a @payload-byte write when Siril already holds
 *  @own_fast_bytes in FAST.  Pure: the caller supplies the measurements. */
gboolean nde_fast_has_headroom(const nde_fast_status *st, gint64 own_fast_bytes,
                               gint64 payload);

/** Tier order for a @role snapshot: fills @order and returns how many tiers
 *  to try (1 with a single tier).  Pure. */
guint nde_placement_order(nde_snap_role role, gboolean two_tiers,
                          gboolean fast_ram, gboolean fast_headroom,
                          nde_store_tier order[NDE_STORE_NTIERS]);

/* ---- live state --------------------------------------------------------- */

/** The tier's base directory as currently configured (caller frees). */
gchar *nde_swapdir_base(nde_store_tier tier);

/** The directory to create @tier's files in: this process's session
 *  directory there, created (and its siblings swept) on first use; the base
 *  directory itself if no session could be made.  Caller frees. */
gchar *nde_swapdir_dir(nde_store_tier tier);

/** TRUE when FAST and DISK are distinct tiers (see the file comment). */
gboolean nde_swapdir_two_tiers(void);

/** TRUE when FAST (com.pref.swap_dir) is tmpfs/ramfs.  Detected once per
 *  swap_dir value; always FALSE off Linux. */
gboolean nde_swapdir_fast_is_ram(void);

/** Measure FAST for nde_fast_has_headroom(). */
void nde_swapdir_fast_status(nde_fast_status *out);

/** A new anonymous read-write file in @dir: O_TMPFILE where it works, else a
 *  unique name unlinked at once (marked delete-on-close on Windows).  The fd,
 *  or -1 with errno set. */
int nde_swapdir_open_anon(const gchar *dir);

/** A new NAMED file in @dir from @prefix ("siril_swp-" …): the caller owns
 *  *@path_out and must g_unlink it.  The fd, or -1 with errno set. */
int nde_swapdir_open_named(const gchar *dir, const gchar *prefix, gchar **path_out);

/** Delete every siril-session-* directory directly under @base whose lock
 *  can be taken (and, lock file missing, that is older than an hour), except
 *  this process's own.  Returns how many were removed.  Run automatically at
 *  a tier directory's first use; exposed for tests. */
guint nde_swapdir_sweep(const gchar *base);

/** Tests only: forget every session (closing their locks) and the cached
 *  detections, as if the process had just started. */
void nde_swapdir_reset_for_tests(void);

#ifdef __cplusplus
}
#endif

#endif /* _NDE_SWAPDIR_H_ */
