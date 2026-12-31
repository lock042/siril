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
 * Shared refcounted pixel-snapshot store — see nde_snapstore.h for the
 * contract and nde-convergence-plan.md C1 for the design.  The swap-file
 * payload code was factored out of nde_checkpoint.c (which now stores
 * nde_snap references), which in turn mirrored undo.c's swap machinery.
 */

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#ifdef _WIN32
#include <windows.h>
#include <io.h>  /* _get_osfhandle */
#endif

#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_state.h"
#include "core/nde/nde_swapdir.h"
#include "core/pixel_hash.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/swap_io.h"
#include "io/image_format_fits.h"

typedef struct wcsprm wcsprm_t;

typedef struct {
	gint     item_id;
	gint64   record_id;
	gboolean post;
} snap_tag;

/* The pixels of one or more snapshots.  The file is written once, before any
 * snapshot has it, and only read afterwards. */
typedef struct {
	guint      users;         /* snapshots that have it (store_mutex) */
	int        fd;            /* open swap-file fd; delete-on-close */
	gint64     bytes;
	nde_store_tier tier;      /* where the file lives */
	guint64    hash;          /* fits_pixel_hash(), if it is in shareable */
	gboolean   pinned;        /* a snapshot of the PIN role has it (store_mutex) */
} snap_file;

struct nde_snap {
	gint       refcount;      /* atomic */
	snap_file *file;
	guint      rx, ry;
	guint      nchans;
	data_type  type;
	int        orig_bitpix;   /* the SOURCE depth, not the buffer's */
	gboolean   is_8bit;       /* WORDs holding 8-bit values (bitpix is BYTE_IMG) */
	gint64     bytes;         /* pixel payload size on disk, == file->bytes */
	wcs_info   wcsdata;
	wcsprm_t  *wcslib;        /* deep copy; freed with the snapshot */
	double     focal_length;
	nde_keywords keys;
	/* Where the pixels sat on the canvas.  Inside the snapshot, not beside it:
	 * a stored value and its position have exactly one lifetime, so nothing has
	 * to keep two tables in step (nde_state.h). */
	gint       pos_x, pos_y;
	gboolean   has_pos;
	gboolean   tagged;
	snap_tag   tag;
	gboolean   pooled;        /* a pool member (store_mutex) */
	gint64     compute_us;    /* pool entries: replay compute since the
	                           * previous deposit — the work a restart here
	                           * saves (kept for a cost-aware eviction policy
	                           * to be evaluated against; LRU ignores it) */
};

/* ======================================================================= */
/* Store state (LEAF lock — never held across swap I/O or fits copies)     */
/* ======================================================================= */

static GMutex store_mutex;
static GHashTable *registry;       /* snap_tag* (owned) -> nde_snap* (NO ref) */
static GQueue pool = G_QUEUE_INIT; /* nde_snap* (pool holds a ref); head = MRU */
static gint64 pool_bytes;
static GSList *shareable;          /* snap_file* whose hash is known (NO ref) */
/* Every live snapshot's payload, whoever owns it — the pool, the checkpoint
 * tables, an undo entry — and once if several share it.  The retention budget
 * is one number over ALL NDE storage (design note §7), and since convergence C1
 * every owner holds an nde_snap, so this counter is the whole of it. */
static gint64 live_bytes;
static gint64 tier_bytes[NDE_STORE_NTIERS];   /* live_bytes split by tier */
static nde_snapstore_stats_t stats;

/* Measured write speed per tier, bytes per second, as an exponential moving
 * average over every payload write (store_mutex). */
#define RATE_EMA_ALPHA 0.3
static double   rate_bps[NDE_STORE_NTIERS];
static gboolean rate_known[NDE_STORE_NTIERS];
static gboolean rate_frozen;   /* tests pinned it */

static gint64 (*clock_fn)(void) = g_get_monotonic_time;

gint64 nde_now_us(void) {
	return clock_fn();
}

void nde_set_clock_for_tests(gint64 (*now_us)(void)) {
	clock_fn = now_us ? now_us : g_get_monotonic_time;
}

static guint tag_hash(gconstpointer p) {
	const snap_tag *t = p;
	return g_int_hash(&t->item_id) ^ g_int64_hash(&t->record_id) ^ (t->post ? 0x9e3779b9u : 0);
}

static gboolean tag_equal(gconstpointer a, gconstpointer b) {
	const snap_tag *x = a, *y = b;
	return x->item_id == y->item_id && x->record_id == y->record_id && x->post == y->post;
}

static void registry_ensure_locked(void) {
	if (!registry)
		registry = g_hash_table_new_full(tag_hash, tag_equal, g_free, NULL);
}

/* Remove @s's registry entry if it is still the indexed snapshot for its
 * tag (a later same-tag snapshot may have replaced it).  Mutex held. */
static void deregister_locked(nde_snap *s) {
	if (!s->tagged || !registry)
		return;
	nde_snap *cur = g_hash_table_lookup(registry, &s->tag);
	if (cur == s)
		g_hash_table_remove(registry, &s->tag);
	s->tagged = FALSE;
}

/* ======================================================================= */
/* Swap payload (I/O only — no lock)                                       */
/* ======================================================================= */

/* Errors that more free space could cure.  ENOMEM is what tmpfs reports
 * when it cannot get pages for a write. */
static gboolean snap_errno_is_space(int err) {
	return err == ENOSPC
#ifdef EDQUOT
	    || err == EDQUOT
#endif
	    || err == ENOMEM;
}

/* Tests only: the next @count snapshot writes fail with @err. */
static gint inject_count;
static int  inject_errno;

void nde_swap_inject_write_failure_for_tests(int err, guint count) {
	inject_errno = err;
	g_atomic_int_set(&inject_count, (gint)count);
}

static void rate_note(nde_store_tier t, size_t bytes, gint64 dt_us) {
	if (dt_us <= 0 || bytes == 0)
		return;   /* too fast to measure, or a clock that did not move */
	double sample = (double)bytes * 1e6 / (double)dt_us;
	g_mutex_lock(&store_mutex);
	if (!rate_frozen) {
		rate_bps[t] = rate_known[t] ? RATE_EMA_ALPHA * sample + (1.0 - RATE_EMA_ALPHA) * rate_bps[t]
		                            : sample;
		rate_known[t] = TRUE;
	}
	g_mutex_unlock(&store_mutex);
}

void nde_snapstore_set_write_rate_for_tests(nde_store_tier tier, double bytes_per_sec) {
	g_mutex_lock(&store_mutex);
	if (bytes_per_sec > 0) {
		rate_bps[tier] = bytes_per_sec;
		rate_known[tier] = TRUE;
		rate_frozen = TRUE;
	} else {
		for (int t = 0; t < NDE_STORE_NTIERS; t++)
			rate_known[t] = FALSE;
		rate_frozen = FALSE;
	}
	g_mutex_unlock(&store_mutex);
}

/* A new file in @tier holding @bytes of @payload — anonymous, or named from
 * @prefix with the path in *@path_out.  The fd, or -1 with errno set and
 * nothing left behind. */
static int write_in_tier(nde_store_tier tier, const void *payload, size_t bytes,
                         const gchar *prefix, gchar **path_out) {
	gchar *dir = nde_swapdir_dir(tier);
	gchar *path = NULL;
	int fd = prefix ? nde_swapdir_open_named(dir, prefix, &path)
	                : nde_swapdir_open_anon(dir);
	int err = errno;
	g_free(dir);
	if (fd < 0) {
		errno = err;
		return -1;
	}

	gboolean ok;
	gint64 t0 = nde_now_us();
	gint pending = g_atomic_int_get(&inject_count);
	if (pending > 0 && g_atomic_int_compare_and_exchange(&inject_count, pending, pending - 1)) {
		errno = inject_errno;
		ok = FALSE;
	} else {
		ok = swap_write_all(fd, payload, bytes);
	}
	gint64 dt = nde_now_us() - t0;
	if (!ok) {
		err = errno;
		g_close(fd, NULL);
		if (path) {
			(void) g_unlink(path);
			g_free(path);
		}
		errno = err;
		return -1;
	}
	rate_note(tier, bytes, dt);
	if (path_out)
		*path_out = path;
	else
		g_free(path);
	return fd;
}

/* The tiers to try for a @role payload of @bytes, in order (nde_swapdir.h). */
static guint placement_for(nde_snap_role role, gint64 bytes,
                           nde_store_tier order[NDE_STORE_NTIERS]) {
	gboolean two = nde_swapdir_two_tiers();
	gboolean ram = two && nde_swapdir_fast_is_ram();
	gboolean headroom = TRUE;
	if (two && role != NDE_SNAP_PIN) {
		nde_fast_status st;
		nde_swapdir_fast_status(&st);
		g_mutex_lock(&store_mutex);
		gint64 own = tier_bytes[NDE_STORE_FAST];
		g_mutex_unlock(&store_mutex);
		headroom = nde_fast_has_headroom(&st, own, bytes);
	}
	return nde_placement_order(role, two, ram, headroom, order);
}

/* Store @bytes of @payload for @role: first-choice tier, then the other,
 * then — if anything failed for lack of space — reclaim the pool (its
 * first-choice tier's entries first) and try the order once more.  No lock
 * is held here, so the reclaim's leaf lock is within the rules. */
static int store_payload(nde_snap_role role, const void *payload, size_t bytes,
                         const gchar *prefix, gchar **path_out,
                         nde_store_tier *tier_out) {
	nde_store_tier order[NDE_STORE_NTIERS];
	guint n = placement_for(role, (gint64)bytes, order);
	int fd = -1, err = 0;
	gboolean space = FALSE;
	for (int pass = 0; pass < 2 && fd < 0; pass++) {
		if (pass == 1) {
			/* Physically full: the pool is pure cache, give its space to
			 * this payload — a baseline or barrier that fails to store
			 * costs editability. */
			if (!space || nde_snapstore_reclaim_pool_tier((gint64)bytes, order[0]) <= 0)
				break;
		}
		for (guint i = 0; i < n && fd < 0; i++) {
			fd = write_in_tier(order[i], payload, bytes, prefix, path_out);
			if (fd >= 0) {
				if (tier_out)
					*tier_out = order[i];
			} else {
				err = errno;
				space = space || snap_errno_is_space(err);
			}
		}
	}
	if (fd < 0)
		errno = err;
	return fd;
}

int nde_swap_store_anon(nde_snap_role role, const void *payload, size_t bytes) {
	return store_payload(role, payload, bytes, NULL, NULL, NULL);
}

gchar *nde_swap_store_named(nde_snap_role role, const gchar *prefix,
                            const void *payload, size_t bytes) {
	gchar *path = NULL;
	int fd = store_payload(role, payload, bytes, prefix, &path, NULL);
	if (fd < 0)
		return NULL;
	g_close(fd, NULL);
	return path;
}

nde_snap *nde_snap_create(const nde_state *st) {
	return nde_snap_create_as(st, NDE_SNAP_PIN);
}

/* A new file with the pixels of @src, or NULL with errno set */
static snap_file *write_file(const fits *src, nde_snap_role role) {
	size_t n = (size_t)src->naxes[0] * src->naxes[1] * src->naxes[2];
	size_t bytes = n * (src->type == DATA_USHORT ? sizeof(WORD) : sizeof(float));
	const void *payload = (src->type == DATA_USHORT) ? (const void *)src->data
	                                                 : (const void *)src->fdata;
	nde_store_tier tier = NDE_STORE_FAST;
	int fd = store_payload(role, payload, bytes, NULL, NULL, &tier);
	if (fd < 0) {
		int err = errno;
		gchar *dir = nde_swapdir_base(NDE_STORE_FAST);
		siril_log_error(_("File I/O Error: Unable to store a snapshot in %s: [%s]\n"),
		                dir, strerror(err));
		g_free(dir);
		errno = err;
		return NULL;
	}
	snap_file *file = g_new0(snap_file, 1);
	file->users = 1;
	file->fd    = fd;
	file->bytes = (gint64)bytes;
	file->tier  = tier;
	g_mutex_lock(&store_mutex);
	live_bytes += file->bytes;
	tier_bytes[tier] += file->bytes;
	g_mutex_unlock(&store_mutex);
	return file;
}

/* The file of a live snapshot with this hash, for one more user, or NULL */
static snap_file *shared_file(guint64 hash, gboolean pin) {
	snap_file *found = NULL;
	g_mutex_lock(&store_mutex);
	for (GSList *l = shareable; l && !found; l = l->next)
		if (((snap_file *)l->data)->hash == hash && (pin || ((snap_file *)l->data)->pinned))
			found = l->data;
	if (found) {
		found->users++;
		found->pinned |= pin;
	}
	g_mutex_unlock(&store_mutex);
	return found;
}

static nde_snap *create_snap(const nde_state *st, nde_snap_role role, gboolean share) {
	const fits *src = st ? st->pix : NULL;
	if (!src)
		return NULL;
	if (src->type != DATA_USHORT && src->type != DATA_FLOAT)
		return NULL;
	if ((src->type == DATA_USHORT && !src->data) ||
	    (src->type == DATA_FLOAT && !src->fdata))
		return NULL;

	guint64 hash = 0;
	share = share && fits_pixel_hash(src, &hash);
	const gboolean pin = role == NDE_SNAP_PIN;
	snap_file *file = share ? shared_file(hash, pin) : NULL;
	if (!file) {
		file = write_file(src, share ? NDE_SNAP_PIN : role);
		if (!file)
			return NULL;
		if (share) {
			g_mutex_lock(&store_mutex);
			file->hash = hash;
			file->pinned = pin;
			shareable = g_slist_prepend(shareable, file);
			g_mutex_unlock(&store_mutex);
		}
	}

	nde_snap *s = g_new0(nde_snap, 1);
	s->refcount     = 1;
	s->file         = file;
	s->rx           = src->rx;
	s->ry           = src->ry;
	s->nchans       = (guint)src->naxes[2];
	s->type         = src->type;
	/* orig_bitpix is not derivable from type: a fits holding WORDs may be an
	 * 8-bit source widened for processing (mask_to_fits does exactly that, and
	 * fits_to_mask reads this field to decide the mask's depth), and it also
	 * drives 8-bit export normalisation.  Losing it turns a restored 8-bit
	 * mask into a 16-bit one. */
	s->orig_bitpix  = src->orig_bitpix;
	s->is_8bit      = src->type == DATA_USHORT && src->bitpix == BYTE_IMG;
	s->bytes        = file->bytes;
	s->wcsdata      = src->keywords.wcsdata;
	if (src->keywords.wcslib) {
		int wstatus = -1;
		s->wcslib = wcs_deepcopy(src->keywords.wcslib, &wstatus);
		if (wstatus)
			siril_log_debug("nde snapstore: could not copy wcslib struct\n");
	}
	s->focal_length = src->keywords.focal_length;
	nde_keywords_get(&s->keys, src);
	s->pos_x        = st->pos_x;
	s->pos_y        = st->pos_y;
	s->has_pos      = st->has_pos;
	return s;
}

nde_snap *nde_snap_create_as(const nde_state *st, nde_snap_role role) {
	return create_snap(st, role, FALSE);
}

nde_snap *nde_snap_create_shared(const nde_state *st, nde_snap_role role) {
	return create_snap(st, role, TRUE);
}

nde_snap *nde_snap_dup(const nde_snap *s) {
	nde_snap *d = g_memdup2(s, sizeof *s);
	d->refcount = 1;
	d->tagged = d->pooled = FALSE;
	d->compute_us = 0;
	if (s->wcslib) {
		int wstatus = -1;
		d->wcslib = wcs_deepcopy(s->wcslib, &wstatus);
	}
	g_mutex_lock(&store_mutex);
	d->file->users++;
	g_mutex_unlock(&store_mutex);
	return d;
}

nde_snap *nde_snap_ref(nde_snap *s) {
	if (s)
		g_atomic_int_inc(&s->refcount);
	return s;
}

void nde_snap_unref(nde_snap *s) {
	if (!s)
		return;
	/* The last reference is dropped under the store lock.  The registry holds
	 * no reference of its own, so between a count reaching zero and the entry
	 * being removed a lookup could still find the snapshot and revive it. */
	g_mutex_lock(&store_mutex);
	if (!g_atomic_int_dec_and_test(&s->refcount)) {
		g_mutex_unlock(&store_mutex);
		return;
	}
	deregister_locked(s);
	snap_file *file = s->file;
	const gboolean unused = --file->users == 0;
	if (unused) {
		live_bytes -= file->bytes;
		tier_bytes[file->tier] -= file->bytes;
		shareable = g_slist_remove(shareable, file);
	}
	g_mutex_unlock(&store_mutex);
	if (unused) {
		g_close(file->fd, NULL);   /* delete-on-close removes the file */
		g_free(file);
	}
	if (s->wcslib) {
		wcsfree(s->wcslib);
		free(s->wcslib);
	}
	g_free(s);
}

/* The statistics, the saturation and other operations take the range of the
 * values from it. */
static int snap_bitpix(const nde_snap *s) {
	if (s->type == DATA_FLOAT)
		return FLOAT_IMG;
	return s->is_8bit ? BYTE_IMG : USHORT_IMG;
}

nde_state *nde_snap_read(const nde_snap *s) {
	if (!s)
		return NULL;
	fits *out = NULL;
	if (new_fit_image(&out, (int)s->rx, (int)s->ry, (int)s->nchans, s->type))
		return NULL;

	out->orig_bitpix = s->orig_bitpix;
	out->bitpix = snap_bitpix(s);

	void *dst = (s->type == DATA_USHORT) ? (void *)out->data : (void *)out->fdata;
	if (!swap_read_all(s->file->fd, dst, (size_t)s->bytes)) {
		siril_log_error(_("nde snapstore: read failed with error [%s]\n"), strerror(errno));
		clearfits(out);
		free(out);
		return NULL;
	}

	memcpy(&out->keywords.wcsdata, &s->wcsdata, sizeof(wcs_info));
	free_wcs(out);
	if (s->wcslib) {
		int wstatus = -1;
		out->keywords.wcslib = wcs_deepcopy(s->wcslib, &wstatus);
		if (wstatus)
			siril_log_debug("nde snapstore: could not copy wcslib struct\n");
	} else {
		reset_wcsdata(out);
	}
	out->keywords.focal_length = s->focal_length;
	nde_keywords_set(&s->keys, out);
	return s->has_pos ? nde_state_new_at(out, s->pos_x, s->pos_y)
	                  : nde_state_new(out);
}

int nde_snap_read_into(const nde_snap *s, fits *dst) {
	if (!s || !dst)
		return 1;
	/* Same type and size (the usual undo of a pixel op): read straight into
	 * @dst's own buffer.  A second full-size buffer would double peak memory
	 * for every undo, which is what runs a small machine out of RAM.  A read
	 * that fails part-way leaves @dst's dimensions alone but its pixels mixed;
	 * undo has saved the current state before, and puts it back. */
	void *cur = (dst->type == DATA_USHORT) ? (void *)dst->data :
	            (dst->type == DATA_FLOAT)  ? (void *)dst->fdata : NULL;
	size_t cur_bytes = (size_t)dst->naxes[0] * dst->naxes[1] * dst->naxes[2] *
	                   (dst->type == DATA_USHORT ? sizeof(WORD) : sizeof(float));
	if (cur && dst->type == s->type && cur_bytes == (size_t)s->bytes &&
	    dst->rx == s->rx && dst->ry == s->ry && (guint)dst->naxes[2] == s->nchans) {
		if (!swap_read_all(s->file->fd, cur, (size_t)s->bytes)) {
			siril_log_error(_("nde snapstore: read failed with error [%s]\n"), strerror(errno));
			full_stats_invalidation_from_fit(dst);
			return NDE_SNAP_HALF_READ;
		}
		dst->orig_bitpix = s->orig_bitpix;
		dst->bitpix = snap_bitpix(s);
		nde_keywords_set(&s->keys, dst);
		full_stats_invalidation_from_fit(dst);
		return 0;
	}
	/* Shape or type changes (undo of a crop, a resample, a mono/RGB
	 * conversion): the buffer has to be replaced anyway.  Read into the new
	 * one first, so a failed read leaves @dst exactly as it was. */
	void *buf = malloc((size_t)s->bytes);
	if (!buf) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	if (!swap_read_all(s->file->fd, buf, (size_t)s->bytes)) {
		siril_log_error(_("nde snapstore: read failed with error [%s]\n"), strerror(errno));
		free(buf);
		return 1;
	}

	/* One stats entry per channel: free them while naxes[2] is still the
	 * count they were allocated for. */
	full_stats_invalidation_from_fit(dst);
	size_t n = (size_t)s->rx * s->ry;
	dst->rx = dst->naxes[0] = s->rx;
	dst->ry = dst->naxes[1] = s->ry;
	dst->naxes[2] = s->nchans;
	dst->naxis = s->nchans == 1 ? 2 : 3;
	dst->type = s->type;
	dst->orig_bitpix = s->orig_bitpix;
	dst->bitpix = snap_bitpix(s);
	nde_keywords_set(&s->keys, dst);

	free(dst->data);
	free(dst->fdata);
	dst->data = NULL;
	dst->fdata = NULL;
	memset(dst->pdata, 0, sizeof(dst->pdata));
	memset(dst->fpdata, 0, sizeof(dst->fpdata));
	if (s->type == DATA_USHORT) {
		dst->data = buf;
		dst->pdata[RLAYER] = dst->data;
		if (dst->naxes[2] > 1) {
			dst->pdata[GLAYER] = dst->data + n;
			dst->pdata[BLAYER] = dst->data + n * 2;
		} else {
			dst->pdata[GLAYER] = dst->pdata[BLAYER] = dst->pdata[RLAYER];
		}
	} else {
		dst->fdata = buf;
		dst->fpdata[RLAYER] = dst->fdata;
		if (dst->naxes[2] > 1) {
			dst->fpdata[GLAYER] = dst->fdata + n;
			dst->fpdata[BLAYER] = dst->fdata + n * 2;
		} else {
			dst->fpdata[GLAYER] = dst->fpdata[BLAYER] = dst->fpdata[RLAYER];
		}
	}
	return 0;
}

gboolean nde_snap_is_8bit(const nde_snap *s) {
	return s && s->type == DATA_USHORT && s->orig_bitpix == BYTE_IMG;
}

gint64 nde_snap_size(const nde_snap *s) {
	return s ? s->bytes : 0;
}

/* ======================================================================= */
/* Tag registry                                                            */
/* ======================================================================= */

/* @for_pool: @s is about to become a pool member.  A pool snapshot never
 * displaces a non-pool one (a baseline, barrier output, mask pin or undo
 * state) from the index: evicting the pool entry later would remove the index
 * entry and leave the pinned state unfindable by nde_snapstore_lookup() — a
 * slower restart, never wrong pixels, since pins are read through their own
 * tables.  @s still carries the tag, which is how the pool finds its own
 * same-tag entries. */
static void snap_set_tag(nde_snap *s, gint item_id, gint64 record_id, gboolean post,
                         gboolean for_pool) {
	if (!s)
		return;
	g_mutex_lock(&store_mutex);
	registry_ensure_locked();
	deregister_locked(s);   /* drop any previous tag of this snap */
	s->tag.item_id = item_id;
	s->tag.record_id = record_id;
	s->tag.post = post;
	s->tagged = TRUE;
	nde_snap *cur = g_hash_table_lookup(registry, &s->tag);
	if (for_pool && cur && cur != s && !cur->pooled) {
		g_mutex_unlock(&store_mutex);
		return;
	}
	snap_tag *key = g_new(snap_tag, 1);
	*key = s->tag;
	g_hash_table_replace(registry, key, s);   /* latest same-tag snap wins */
	g_mutex_unlock(&store_mutex);
}

void nde_snap_set_tag(nde_snap *s, gint item_id, gint64 record_id, gboolean post) {
	snap_set_tag(s, item_id, record_id, post, FALSE);
}

/* Where the stored value sits, without reading its pixels back.  FALSE when it
 * has no canvas position — see nde_state.h for what that means. */
gboolean nde_snap_position(const nde_snap *s, gint *pos_x, gint *pos_y) {
	if (!s || !s->has_pos)
		return FALSE;
	if (pos_x) *pos_x = s->pos_x;
	if (pos_y) *pos_y = s->pos_y;
	return TRUE;
}

void nde_snap_place_if_unplaced(nde_snap *s, gint pos_x, gint pos_y) {
	if (!s)
		return;
	g_mutex_lock(&store_mutex);
	if (!s->has_pos) {
		s->pos_x = pos_x;
		s->pos_y = pos_y;
		s->has_pos = TRUE;
	}
	g_mutex_unlock(&store_mutex);
}

void nde_snap_shift(nde_snap *s, gint dx, gint dy) {
	g_mutex_lock(&store_mutex);
	s->pos_x += dx;
	s->pos_y += dy;
	g_mutex_unlock(&store_mutex);
}

void nde_snap_set_keywords_known(nde_snap *s) {
	/* 0 and 1 both mean "not binned", and 1 is written to files */
	s->keys.binning_x = MAX(s->keys.binning_x, 1);
	s->keys.binning_y = MAX(s->keys.binning_y, 1);
}

/* Turning an image and turning it back leaves rounding errors in the last digits of the
 * reference pixel and of the matrix.  A solution that differs by no more than this gives
 * no star another place: a millionth of a pixel at the reference pixel, and with the
 * matrix less than that at the edge of the largest image.  Two solutions of an image, or
 * one and the same moved or turned by the smallest amount, are much further apart. */
#define SAME_PIXEL  1e-6
#define SAME_MATRIX 1e-12

static gboolean matrix_differs(const double *a, const double *b, int n) {
	double largest = 0.;
	for (int i = 0; i < n; i++)
		largest = MAX(largest, fabs(a[i]));
	for (int i = 0; i < n; i++)
		if (!(fabs(a[i] - b[i]) <= SAME_MATRIX * largest))
			return TRUE;
	return FALSE;
}

static void header_from(nde_header *h, const nde_keywords *keys, const struct wcsprm *w) {
	*h = (nde_header){ .keys = *keys, .naxis = w ? w->naxis : 0 };
	const int n = MIN(h->naxis, 2);
	for (int i = 0; i < n; i++) {
		h->crval[i] = w->crval[i];
		h->crpix[i] = w->crpix[i];
		h->cdelt[i] = w->cdelt[i];
		for (int j = 0; j < n; j++)
			h->pc[n * i + j] = w->pc[w->naxis * i + j];
	}
}

void nde_header_get(nde_header *h, const fits *f) {
	nde_keywords k;
	nde_keywords_get(&k, f);
	header_from(h, &k, f->keywords.wcslib);
}

gboolean nde_header_differs(const nde_header *a, const nde_header *b) {
	const nde_keywords *k = &a->keys, *l = &b->keys;
	if ((*k->row_order && *l->row_order && strcmp(k->row_order, l->row_order)) || strcmp(k->bayer_pattern, l->bayer_pattern) ||
	    strcmp(k->instrume, l->instrume) ||
	    k->bayer_xoffset != l->bayer_xoffset || k->bayer_yoffset != l->bayer_yoffset ||
	    MAX(k->binning_x, 1) != MAX(l->binning_x, 1) || MAX(k->binning_y, 1) != MAX(l->binning_y, 1) ||
	    k->pixel_size_x != l->pixel_size_x || k->pixel_size_y != l->pixel_size_y ||
	    a->naxis != b->naxis)
		return TRUE;
	for (int i = 0; i < 2; i++)
		if (a->crval[i] != b->crval[i] || !(fabs(a->crpix[i] - b->crpix[i]) <= SAME_PIXEL))
			return TRUE;
	return matrix_differs(a->cdelt, b->cdelt, 2) || matrix_differs(a->pc, b->pc, 4);
}

void nde_snap_header(const nde_snap *s, nde_header *h) {
	header_from(h, &s->keys, s->wcslib);
}

gboolean nde_header_same_solution(const nde_header *a, const nde_header *b) {
	if (!a->naxis || !b->naxis)
		return !a->naxis && !b->naxis;
	double largest = 0.;
	for (int i = 0; i < 4; i++)
		largest = MAX(largest, fabs(a->pc[i] * a->cdelt[i / 2]));
	for (int i = 0; i < 4; i++)
		if (!(fabs(a->pc[i] * a->cdelt[i / 2] - b->pc[i] * b->cdelt[i / 2]) <= 1e-8 * largest))
			return FALSE;
	for (int i = 0; i < 2; i++)
		if (!(fabs(a->crval[i] - b->crval[i]) <= 1e-9) || !(fabs(a->crpix[i] - b->crpix[i]) <= 1e-4))
			return FALSE;
	return TRUE;
}

fits *nde_snap_read_header(const nde_snap *s) {
	fits *out = calloc(1, sizeof(fits));
	if (!out)
		return NULL;
	out->naxis = s->nchans == 3 ? 3 : 2;
	out->rx = out->naxes[0] = s->rx;
	out->ry = out->naxes[1] = s->ry;
	out->naxes[2] = s->nchans;
	out->type = s->type;
	int status = 0;
	if (s->wcslib)
		out->keywords.wcslib = wcs_deepcopy(s->wcslib, &status);
	out->keywords.wcsdata = s->wcsdata;
	nde_keywords_set(&s->keys, out);
	if (status) {
		nde_fits_free(out);
		return NULL;
	}
	return out;
}

gboolean nde_snap_keywords_differ(const nde_snap *s, const fits *f) {
	nde_header a, b;
	header_from(&a, &s->keys, s->wcslib);
	nde_header_get(&b, f);
	return strcmp(a.keys.row_order, b.keys.row_order) || nde_header_differs(&a, &b);
}

gboolean nde_snap_tag_get(const nde_snap *s, gint *item_id, gint64 *record_id, gboolean *post) {
	if (!s || !s->tagged)
		return FALSE;
	if (item_id)   *item_id = s->tag.item_id;
	if (record_id) *record_id = s->tag.record_id;
	if (post)      *post = s->tag.post;
	return TRUE;
}

gboolean nde_snapstore_has(gint item_id, gint64 record_id, gboolean post) {
	snap_tag t = { item_id, record_id, post };
	g_mutex_lock(&store_mutex);
	gboolean found = registry && g_hash_table_contains(registry, &t);
	g_mutex_unlock(&store_mutex);
	return found;
}

/* Move @s to the pool head if it is a pool member.  Mutex held. */
static void pool_touch_locked(nde_snap *s) {
	GList *link = g_queue_find(&pool, s);
	if (link) {
		g_queue_unlink(&pool, link);
		g_queue_push_head_link(&pool, link);
	}
}

nde_state *nde_snapstore_lookup(gint item_id, gint64 record_id, gboolean post) {
	snap_tag t = { item_id, record_id, post };
	g_mutex_lock(&store_mutex);
	stats.lookups++;
	nde_snap *s = registry ? g_hash_table_lookup(registry, &t) : NULL;
	if (s) {
		stats.hits++;
		nde_snap_ref(s);
		pool_touch_locked(s);
	}
	g_mutex_unlock(&store_mutex);
	if (!s)
		return NULL;
	nde_state *out = nde_snap_read(s);   /* outside the lock */
	nde_snap_unref(s);
	return out;
}

/* ======================================================================= */
/* LRU cache pool                                                          */
/* ======================================================================= */

static gint64 pool_budget_bytes(void) {
	return (gint64)com.pref.nde_cache_mb * 1024 * 1024;
}

/* Unlink pool entries chosen by @pick into @doomed (which takes the pool's
 * refs).  Mutex held; the actual unrefs happen OUTSIDE the lock because
 * final unref re-enters it. */
static void pool_collect_locked(GPtrArray *doomed,
                                gboolean (*pick)(nde_snap *, gpointer),
                                gpointer user) {
	GList *l = pool.head;
	while (l) {
		GList *next = l->next;
		nde_snap *s = l->data;
		if (pick(s, user)) {
			g_queue_unlink(&pool, l);
			g_list_free_1(l);
			s->pooled = FALSE;
			pool_bytes -= s->bytes;
			stats.evictions++;
			g_ptr_array_add(doomed, s);
		}
		l = next;
	}
}

static void pool_release(GPtrArray *doomed) {
	for (guint i = 0; i < doomed->len; i++)
		nde_snap_unref(g_ptr_array_index(doomed, i));
	g_ptr_array_unref(doomed);
}

static gboolean pick_same_tag(nde_snap *s, gpointer user) {
	return tag_equal(&s->tag, user);
}

static gboolean pick_all(nde_snap *s, gpointer user) {
	(void)s; (void)user;
	return TRUE;
}

/* @edit->record_id is a FLOOR, not a position: callers pass the smallest id
 * among the chain members at-or-after the edit (nde_chain_invalidation_floor),
 * because ids are not ordered by position.
 *
 * Only the POST branch ever fires.  The pool holds nothing but replay
 * deposits, which are POST-tagged; PRE and redo-POST tags belong to undo
 * entries, which are not pool members and are never collected here.  Those
 * stay correct only because nde_edit_finish() flushes the undo stack after
 * every committed edit (nde_replay.c) — an undo entry surviving an edit would
 * keep a PRE/POST state of the old chain indexed in the registry, where
 * nde_edit_restart_state() would find it.  Keep that flush. */
static gboolean pick_invalidated(nde_snap *s, gpointer user) {
	const snap_tag *edit = user;
	if (s->tag.item_id != edit->item_id)
		return FALSE;
	/* POST(K >= M) and PRE(K > M) no longer describe the amended chain. */
	return s->tag.post ? (s->tag.record_id >= edit->record_id)
	                   : (s->tag.record_id >  edit->record_id);
}

void nde_snapstore_forget(gint item_id, gint64 record_id) {
	snap_tag t = { item_id, record_id, TRUE };
	GPtrArray *doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	pool_collect_locked(doomed, pick_same_tag, &t);
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
}

void nde_snapstore_deposit(const nde_state *state, gint item_id, gint64 record_id) {
	nde_snapstore_deposit_costed(state, item_id, record_id, 0);
}

void nde_snapstore_deposit_costed(const nde_state *state, gint item_id,
                                  gint64 record_id, gint64 compute_us) {
	if (!state || record_id <= 0)
		return;
	snap_tag t = { item_id, record_id, TRUE };

	/* Whatever the pool held under this tag describes the state BEFORE the
	 * step that is depositing now, so it goes first — before the budget test
	 * and before the write, either of which may stop this deposit.  Otherwise
	 * a skipped deposit (budget 0) or a failed one (full swap directory)
	 * leaves the older state indexed under the new one's tag, and the next
	 * edit restarts from it.  Unrefs outside the lock, as always. */
	GPtrArray *doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	pool_collect_locked(doomed, pick_same_tag, &t);
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);

	if (com.pref.nde_cache_mb <= 0)
		return;
	nde_snap *s = nde_snap_create_as(state, NDE_SNAP_POOL);   /* I/O outside the lock */
	if (!s)
		return;
	s->compute_us = compute_us;
	snap_set_tag(s, item_id, record_id, TRUE, TRUE);

	doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	/* A concurrent same-tag deposit may have landed while we wrote: replace
	 * it, then insert at MRU. */
	pool_collect_locked(doomed, pick_same_tag, &t);
	g_queue_push_head(&pool, s);   /* pool takes the initial ref */
	s->pooled = TRUE;
	pool_bytes += s->bytes;
	stats.deposits++;
	/* Evict LRU over budget (never the snap just inserted).  The test is on
	 * live_bytes, not pool_bytes: one budget covers ALL NDE storage, so a
	 * document holding many editability pins leaves the cache less room —
	 * which is the intended priority, cache yielding to pins. */
	gint64 budget = pool_budget_bytes();
	/* live_bytes only drops in nde_snap_unref, which runs in pool_release()
	 * AFTER we drop the mutex — so it stays put while we evict.  Track the
	 * would-be freed bytes locally and test live_bytes - evicted, otherwise
	 * the condition is loop-invariant and we drain the pool to one entry
	 * instead of trimming to fit (mirrors nde_snapstore_reclaim_pool, which
	 * accumulates freed bytes the same way).  A victim still pinned elsewhere
	 * (refcount > 1) won't actually free memory when we drop our ref, so this
	 * estimate can under-shoot the budget — accepted: cache entries yield to
	 * pins, and over-eviction of an in-use snap would be the worse error. */
	gint64 evicted = 0;
	while (live_bytes - evicted > budget && pool.length > 1) {
		nde_snap *victim = g_queue_pop_tail(&pool);
		victim->pooled = FALSE;
		pool_bytes -= victim->bytes;
		evicted += victim->bytes;
		stats.evictions++;
		g_ptr_array_add(doomed, victim);
	}
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
}

void nde_snapstore_invalidate_from(gint item_id, gint64 record_id) {
	snap_tag edit = { item_id, record_id, FALSE /* unused by pick */ };
	GPtrArray *doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	pool_collect_locked(doomed, pick_invalidated, &edit);
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
}

static gboolean pick_record(nde_snap *s, gpointer user) {
	const gint64 *id = user;
	return s->tag.record_id == *id;
}

void nde_snapstore_evict_record(gint64 record_id) {
	GPtrArray *doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	pool_collect_locked(doomed, pick_record, &record_id);
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
}

gint64 nde_snapstore_total_bytes(void) {
	g_mutex_lock(&store_mutex);
	gint64 n = live_bytes;
	g_mutex_unlock(&store_mutex);
	return n;
}

gint64 nde_snapstore_pool_bytes(void) {
	g_mutex_lock(&store_mutex);
	gint64 n = pool_bytes;
	g_mutex_unlock(&store_mutex);
	return n;
}

gint64 nde_snapstore_reclaim_pool(gint64 want) {
	return nde_snapstore_reclaim_pool_tier(want, -1);
}

gint64 nde_snapstore_reclaim_pool_tier(gint64 want, int prefer_tier) {
	if (want <= 0)
		return 0;
	GPtrArray *doomed = g_ptr_array_new();
	gint64 freed = 0;
	g_mutex_lock(&store_mutex);
	/* LRU from the tail.  Unlike the over-budget loop in deposit() this may
	 * empty the pool: the caller is reclaiming on behalf of the whole budget
	 * or a full directory, and a cache entry is always the cheaper thing to
	 * lose.  With @prefer_tier, a first pass takes only that tier's entries
	 * — freeing DISK files does nothing for a full FAST directory. */
	for (int pass = (prefer_tier >= 0 ? 0 : 1); pass < 2 && freed < want; pass++) {
		GList *l = pool.tail;
		while (l && freed < want) {
			GList *prev = l->prev;
			nde_snap *victim = l->data;
			if (pass == 1 || (int)victim->file->tier == prefer_tier) {
				g_queue_unlink(&pool, l);
				g_list_free_1(l);
				victim->pooled = FALSE;
				pool_bytes -= victim->bytes;
				freed += victim->bytes;
				stats.evictions++;
				g_ptr_array_add(doomed, victim);
			}
			l = prev;
		}
	}
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
	return freed;
}

gboolean nde_snapstore_estimate_deposit_us(gint64 bytes, gint64 *us_out) {
	nde_store_tier order[NDE_STORE_NTIERS];
	placement_for(NDE_SNAP_POOL, bytes, order);
	g_mutex_lock(&store_mutex);
	gboolean known = rate_known[order[0]] && rate_bps[order[0]] > 0;
	if (known && us_out)
		*us_out = (gint64)((double)bytes * 1e6 / rate_bps[order[0]]);
	g_mutex_unlock(&store_mutex);
	return known;
}

gint64 nde_snapstore_tier_bytes(nde_store_tier tier) {
	g_mutex_lock(&store_mutex);
	gint64 n = tier_bytes[tier];
	g_mutex_unlock(&store_mutex);
	return n;
}

gboolean nde_snapstore_pool_entry_cost(gint item_id, gint64 record_id, gint64 *compute_us) {
	snap_tag t = { item_id, record_id, TRUE };
	gboolean found = FALSE;
	g_mutex_lock(&store_mutex);
	for (GList *l = pool.head; l && !found; l = l->next) {
		nde_snap *e = l->data;
		if (tag_equal(&e->tag, &t)) {
			found = TRUE;
			if (compute_us)
				*compute_us = e->compute_us;
		}
	}
	g_mutex_unlock(&store_mutex);
	return found;
}

gboolean nde_snap_tier(const nde_snap *s, nde_store_tier *tier) {
	if (!s)
		return FALSE;
	if (tier)
		*tier = s->file->tier;
	return TRUE;
}

void nde_snapstore_pool_purge(void) {
	GPtrArray *doomed = g_ptr_array_new();
	g_mutex_lock(&store_mutex);
	pool_collect_locked(doomed, pick_all, NULL);
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
}

/* ======================================================================= */
/* Stats                                                                   */
/* ======================================================================= */

void nde_snapstore_stats(nde_snapstore_stats_t *out) {
	g_mutex_lock(&store_mutex);
	*out = stats;
	g_mutex_unlock(&store_mutex);
}

void nde_snapstore_stats_reset(void) {
	g_mutex_lock(&store_mutex);
	memset(&stats, 0, sizeof(stats));
	g_mutex_unlock(&store_mutex);
}
