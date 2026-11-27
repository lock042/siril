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
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_fits.h"

typedef struct wcsprm wcsprm_t;

typedef struct {
	gint     item_id;
	gint64   record_id;
	gboolean post;
} snap_tag;

struct nde_snap {
	gint       refcount;      /* atomic */
	int        fd;            /* open swap-file fd; delete-on-close */
	guint      rx, ry;
	guint      nchans;
	data_type  type;
	int        orig_bitpix;   /* the SOURCE depth, not the buffer's */
	gint64     bytes;         /* pixel payload size on disk */
	wcs_info   wcsdata;
	wcsprm_t  *wcslib;        /* deep copy; freed with the snapshot */
	double     focal_length;
	/* Where the pixels sat on the canvas.  Inside the snapshot, not beside it:
	 * a stored value and its position have exactly one lifetime, so nothing has
	 * to keep two tables in step (nde_state.h). */
	gint       pos_x, pos_y;
	gboolean   has_pos;
	gboolean   tagged;
	snap_tag   tag;
	gboolean   pooled;        /* a pool member (store_mutex) */
};

/* ======================================================================= */
/* Store state (LEAF lock — never held across swap I/O or fits copies)     */
/* ======================================================================= */

static GMutex store_mutex;
static GHashTable *registry;       /* snap_tag* (owned) -> nde_snap* (NO ref) */
static GQueue pool = G_QUEUE_INIT; /* nde_snap* (pool holds a ref); head = MRU */
static gint64 pool_bytes;
/* Every live snapshot's payload, whoever owns it — the pool, the checkpoint
 * tables, an undo entry.  The retention budget is one number over ALL NDE
 * storage (design note §7), and since convergence C1 every owner holds an
 * nde_snap, so this counter is the whole of it. */
static gint64 live_bytes;
static nde_snapstore_stats_t stats;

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

/* Largest single transfer.  Linux moves at most 0x7ffff000 bytes per
 * read()/write() call and Windows' _read/_write take an unsigned int, so a
 * payload over 2 GiB (a 16000x12000 RGB float image is 2.3 GiB) must be
 * moved in pieces.  Settable for tests, which need the loop to run on a
 * payload small enough to allocate. */
#define SNAP_IO_CHUNK ((size_t)1 << 30)
static size_t snap_io_chunk = SNAP_IO_CHUNK;

void nde_swap_set_io_chunk_for_tests(size_t chunk) {
	snap_io_chunk = chunk ? MIN(chunk, SNAP_IO_CHUNK) : SNAP_IO_CHUNK;
}

gboolean nde_swap_write_all(int fd, const void *buf, size_t n) {
	const char *p = buf;
	while (n > 0) {
		size_t want = MIN(n, snap_io_chunk);
#ifdef _WIN32
		int got = _write(fd, p, (unsigned int)want);
#else
		ssize_t got = write(fd, p, want);
#endif
		if (got < 0) {
			if (errno == EINTR)
				continue;
			return FALSE;   /* errno from write() */
		}
		if (got == 0) {
			/* No progress and no error: nothing more will fit. */
			errno = ENOSPC;
			return FALSE;
		}
		p += got;
		n -= (size_t)got;
	}
	return TRUE;
}

/* Positional: never touches the fd's shared offset, so two threads reading
 * one snapshot cannot interleave each other's lseek and read. */
gboolean nde_swap_read_all(int fd, void *buf, size_t n) {
	char *p = buf;
	guint64 off = 0;
	while (n > 0) {
		size_t want = MIN(n, snap_io_chunk);
#ifdef _WIN32
		HANDLE h = (HANDLE)_get_osfhandle(fd);
		if (h == INVALID_HANDLE_VALUE) {
			errno = EBADF;
			return FALSE;
		}
		/* A synchronous handle honours the OVERLAPPED offset, which makes
		 * this a positional read like pread(). */
		OVERLAPPED ov = { 0 };
		ov.Offset     = (DWORD)(off & 0xffffffffu);
		ov.OffsetHigh = (DWORD)(off >> 32);
		DWORD got = 0;
		if (!ReadFile(h, p, (DWORD)want, &got, &ov)) {
			errno = EIO;
			return FALSE;
		}
#else
		ssize_t got = pread(fd, p, want, (off_t)off);
		if (got < 0) {
			if (errno == EINTR)
				continue;
			return FALSE;   /* errno from pread() */
		}
#endif
		if (got == 0) {
			errno = EIO;   /* end of file before the payload ended: truncated */
			return FALSE;
		}
		p += got;
		off += (guint64)got;
		n -= (size_t)got;
	}
	return TRUE;
}

static void swap_mark_delete_on_close(int fd, const gchar *path) {
#ifndef _WIN32
	(void)fd;
	(void) g_unlink(path);
#else
	(void)path;
	HANDLE h = (HANDLE)_get_osfhandle(fd);
	if (h != INVALID_HANDLE_VALUE) {
		FILE_DISPOSITION_INFO fdi = { .DeleteFile = TRUE };
		(void) SetFileInformationByHandle(h, FileDispositionInfo, &fdi, sizeof(fdi));
	}
#endif
}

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

/* A new anonymous swap file in @dir holding @bytes of @payload.  The fd, or
 * -1 with errno set and nothing left behind. */
static int snap_write_new(const gchar *dir, const void *payload, size_t bytes) {
	gchar *nameBuff = g_build_filename(dir, "siril_ndes-XXXXXX", NULL);
#ifndef _WIN32
	int fd = g_mkstemp(nameBuff);
#else
	int fd = g_mkstemp_full(nameBuff, _O_RDWR | _O_CREAT | _O_EXCL | _O_BINARY | _O_TEMPORARY,
	    _S_IREAD | _S_IWRITE);
#endif
	if (fd < 0) {
		int err = errno;
		g_free(nameBuff);
		errno = err;
		return -1;
	}
	swap_mark_delete_on_close(fd, nameBuff);
	g_free(nameBuff);

	gboolean ok;
	gint pending = g_atomic_int_get(&inject_count);
	if (pending > 0 && g_atomic_int_compare_and_exchange(&inject_count, pending, pending - 1)) {
		errno = inject_errno;
		ok = FALSE;
	} else {
		ok = nde_swap_write_all(fd, payload, bytes);
	}
	if (!ok) {
		int err = errno;
		g_close(fd, NULL);
		errno = err;
		return -1;
	}
	return fd;
}

nde_snap *nde_snap_create(const nde_state *st) {
	const fits *src = st ? st->pix : NULL;
	if (!src)
		return NULL;
	if (src->type != DATA_USHORT && src->type != DATA_FLOAT)
		return NULL;
	if ((src->type == DATA_USHORT && !src->data) ||
	    (src->type == DATA_FLOAT && !src->fdata))
		return NULL;

	size_t n = (size_t)src->naxes[0] * src->naxes[1] * src->naxes[2];
	size_t bytes = n * (src->type == DATA_USHORT ? sizeof(WORD) : sizeof(float));
	const void *payload = (src->type == DATA_USHORT) ? (const void *)src->data
	                                                 : (const void *)src->fdata;
	const gchar *dir = com.pref.swap_dir;
	int fd = snap_write_new(dir, payload, bytes);
	if (fd < 0 && snap_errno_is_space(errno)) {
		/* Physically full.  The pool lives in the same directory and is pure
		 * cache: give its space to this snapshot — a baseline or barrier
		 * that fails to store costs editability — and retry once.  No lock
		 * is held here, so taking the store's leaf lock inside reclaim is
		 * within the rules. */
		if (nde_snapstore_reclaim_pool((gint64)bytes) > 0)
			fd = snap_write_new(dir, payload, bytes);
	}
	if (fd < 0) {
		int err = errno;
		siril_log_error(_("File I/O Error: Unable to store a snapshot in %s: [%s]\n"),
		                dir, strerror(err));
		errno = err;
		return NULL;
	}

	nde_snap *s = g_new0(nde_snap, 1);
	s->refcount     = 1;
	s->fd           = fd;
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
	s->bytes        = (gint64)bytes;
	s->wcsdata      = src->keywords.wcsdata;
	if (src->keywords.wcslib) {
		int wstatus = -1;
		s->wcslib = wcs_deepcopy(src->keywords.wcslib, &wstatus);
		if (wstatus)
			siril_log_debug("nde snapstore: could not copy wcslib struct\n");
	}
	s->focal_length = src->keywords.focal_length;
	s->pos_x        = st->pos_x;
	s->pos_y        = st->pos_y;
	s->has_pos      = st->has_pos;

	g_mutex_lock(&store_mutex);
	live_bytes += s->bytes;
	g_mutex_unlock(&store_mutex);
	return s;
}

nde_snap *nde_snap_ref(nde_snap *s) {
	if (s)
		g_atomic_int_inc(&s->refcount);
	return s;
}

void nde_snap_unref(nde_snap *s) {
	if (!s)
		return;
	if (!g_atomic_int_dec_and_test(&s->refcount))
		return;
	g_mutex_lock(&store_mutex);
	deregister_locked(s);
	live_bytes -= s->bytes;
	g_mutex_unlock(&store_mutex);
	if (s->fd >= 0)
		g_close(s->fd, NULL);   /* delete-on-close removes the file */
	if (s->wcslib) {
		wcsfree(s->wcslib);
		free(s->wcslib);
	}
	g_free(s);
}

nde_state *nde_snap_read(const nde_snap *s) {
	if (!s)
		return NULL;
	fits *out = NULL;
	if (new_fit_image(&out, (int)s->rx, (int)s->ry, (int)s->nchans, s->type))
		return NULL;

	out->orig_bitpix = s->orig_bitpix;

	void *dst = (s->type == DATA_USHORT) ? (void *)out->data : (void *)out->fdata;
	if (!nde_swap_read_all(s->fd, dst, (size_t)s->bytes)) {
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
	return s->has_pos ? nde_state_new_at(out, s->pos_x, s->pos_y)
	                  : nde_state_new(out);
}

int nde_snap_read_into(const nde_snap *s, fits *dst) {
	if (!s || !dst)
		return 1;
	/* Into a fresh buffer first: a failed read must leave @dst exactly as it
	 * was — its dimensions, type and pixels — not with the snapshot's dims
	 * over a realloc'd, partly filled buffer. */
	void *buf = malloc((size_t)s->bytes);
	if (!buf) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	if (!nde_swap_read_all(s->fd, buf, (size_t)s->bytes)) {
		siril_log_error(_("nde snapstore: read failed with error [%s]\n"), strerror(errno));
		free(buf);
		return 1;
	}

	size_t n = (size_t)s->rx * s->ry;
	dst->rx = dst->naxes[0] = s->rx;
	dst->ry = dst->naxes[1] = s->ry;
	dst->naxes[2] = s->nchans;
	dst->naxis = s->nchans == 1 ? 2 : 3;
	dst->type = s->type;
	dst->orig_bitpix = s->orig_bitpix;

	if (s->type == DATA_USHORT) {
		free(dst->data);
		dst->data = buf;
		dst->pdata[RLAYER] = dst->data;
		if (dst->naxes[2] > 1) {
			dst->pdata[GLAYER] = dst->data + n;
			dst->pdata[BLAYER] = dst->data + n * 2;
		} else {
			dst->pdata[GLAYER] = dst->pdata[BLAYER] = dst->pdata[RLAYER];
		}
	} else {
		free(dst->fdata);
		dst->fdata = buf;
		dst->fpdata[RLAYER] = dst->fdata;
		if (dst->naxes[2] > 1) {
			dst->fpdata[GLAYER] = dst->fdata + n;
			dst->fpdata[BLAYER] = dst->fdata + n * 2;
		} else {
			dst->fpdata[GLAYER] = dst->fpdata[BLAYER] = dst->fpdata[RLAYER];
		}
	}
	full_stats_invalidation_from_fit(dst);
	return 0;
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

void nde_snapstore_deposit(const nde_state *state, gint item_id, gint64 record_id) {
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
	nde_snap *s = nde_snap_create(state);   /* I/O outside the lock */
	if (!s)
		return;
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
	if (want <= 0)
		return 0;
	GPtrArray *doomed = g_ptr_array_new();
	gint64 freed = 0;
	g_mutex_lock(&store_mutex);
	/* Straight LRU from the tail.  Unlike the over-budget loop in deposit()
	 * this may empty the pool: the caller is reclaiming on behalf of the whole
	 * budget, and a cache entry is always the cheaper thing to lose. */
	while (freed < want && pool.length > 0) {
		nde_snap *victim = g_queue_pop_tail(&pool);
		victim->pooled = FALSE;
		pool_bytes -= victim->bytes;
		freed += victim->bytes;
		stats.evictions++;
		g_ptr_array_add(doomed, victim);
	}
	g_mutex_unlock(&store_mutex);
	pool_release(doomed);
	return freed;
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
