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

/* Storage tiers and session directories — see nde_swapdir.h. */

#ifndef _GNU_SOURCE
#define _GNU_SOURCE   /* O_TMPFILE */
#endif

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>

#include <glib.h>
#include <glib/gstdio.h>

#ifdef _WIN32
#include <windows.h>
#include <io.h>
#else
#include <sys/file.h>      /* flock */
#include <sys/statvfs.h>
#include <unistd.h>
#endif
#ifdef __linux__
#include <sys/vfs.h>       /* statfs */
#endif

#include "core/OS_utils.h"
#include "core/nde/nde_swapdir.h"
#include "core/siril.h"
#include "core/siril_log.h"

#ifndef O_BINARY
#define O_BINARY 0
#endif
#ifndef O_CLOEXEC
#define O_CLOEXEC 0
#endif

/* f_type values, spelled out so this does not depend on <linux/magic.h>. */
#define SWAPDIR_TMPFS_MAGIC 0x01021994
#define SWAPDIR_RAMFS_MAGIC 0x858458f6

#define SESSION_PREFIX   "siril-session-"
#define SESSION_LOCKFILE "lock"
/* A session directory with no lock file is either being created right now
 * or the remains of a crash in that instant; only the latter gets old. */
#define SESSION_UNLOCKED_GRACE_S 3600

typedef struct {
	gchar *base;      /* the tier directory as configured when first used */
	gchar *session;   /* NULL when no session directory could be made */
	int    lock_fd;   /* held for the process lifetime; -1 = none */
} swap_session;

static GMutex     sd_mutex;
static GPtrArray *sessions;          /* swap_session*, never shrinks */
static gchar     *ram_checked_for;   /* the swap_dir value ram_cached answers */
static gboolean   ram_cached;
static gboolean   exit_hook_set;
#ifdef _WIN32
static DWORD      owner_pid;
#define current_pid() GetCurrentProcessId()
#else
static pid_t      owner_pid;
#define current_pid() getpid()
#endif

/* ======================================================================= */
/* Pure policy                                                             */
/* ======================================================================= */

gboolean nde_fast_has_headroom(const nde_fast_status *st, gint64 own_fast_bytes,
                               gint64 payload) {
	if (!st || !st->known)
		return TRUE;   /* nothing measured: behave as before tiers existed */
	if (payload < 0)
		payload = 0;
	guint64 p = (guint64)payload;
	guint64 reserve = MAX(NDE_FAST_RESERVE_MIN,
	                      (guint64)((double)st->fs_size * NDE_FAST_RESERVE_FRACTION));
	if (p >= st->fs_free || st->fs_free - p <= reserve)
		return FALSE;
	if ((double)(own_fast_bytes + payload) >= NDE_FAST_OWN_SHARE_MAX * (double)st->fs_size)
		return FALSE;
	if (st->ram_backed) {
		/* A tmpfs write takes its pages out of available memory. */
		double need = (double)p * (1.0 + NDE_FAST_MEM_FACTOR);
		if ((double)st->mem_available <= need)
			return FALSE;
	}
	return TRUE;
}

guint nde_placement_order(nde_snap_role role, gboolean two_tiers,
                          gboolean fast_ram, gboolean fast_headroom,
                          nde_store_tier order[NDE_STORE_NTIERS]) {
	order[0] = NDE_STORE_FAST;
	order[1] = NDE_STORE_DISK;
	if (!two_tiers)
		return 1;
	gboolean disk_first = (role == NDE_SNAP_PIN) ? fast_ram : !fast_headroom;
	if (disk_first) {
		order[0] = NDE_STORE_DISK;
		order[1] = NDE_STORE_FAST;
	}
	return 2;
}

/* ======================================================================= */
/* Locks                                                                   */
/* ======================================================================= */

/* Take an exclusive, non-blocking lock on @fd.  0 on success. */
static int lock_try(int fd) {
#ifdef _WIN32
	HANDLE h = (HANDLE)_get_osfhandle(fd);
	if (h == INVALID_HANDLE_VALUE)
		return -1;
	OVERLAPPED ov = { 0 };
	return LockFileEx(h, LOCKFILE_EXCLUSIVE_LOCK | LOCKFILE_FAIL_IMMEDIATELY,
	                  0, 1, 0, &ov) ? 0 : -1;
#else
	return flock(fd, LOCK_EX | LOCK_NB);
#endif
}

/* After locking @fd opened at @path: is @path still that file?  A sweeper
 * could have taken the lock in the instant between our open and our lock,
 * deleted the directory, and let go. */
static gboolean lock_still_names(int fd, const gchar *path) {
#ifdef _WIN32
	(void)fd; (void)path;
	return TRUE;   /* an open file cannot be deleted there */
#else
	GStatBuf by_path;
	struct stat by_fd;
	if (g_stat(path, &by_path) || fstat(fd, &by_fd))
		return FALSE;
	return by_path.st_ino == by_fd.st_ino && by_path.st_dev == by_fd.st_dev;
#endif
}

/* ======================================================================= */
/* Sessions                                                                */
/* ======================================================================= */

/* Delete the regular files directly inside @dir, then @dir.  @lock_fd, if
 * >= 0, is the held lock on its lock file, closed here after the lock file
 * is unlinked (Windows cannot unlink an open file, so it is closed first
 * there; a sweeper that slips in between deletes the same files). */
static void remove_session_dir(const gchar *dir, int lock_fd) {
	GDir *d = g_dir_open(dir, 0, NULL);
	if (d) {
		const gchar *name;
		while ((name = g_dir_read_name(d))) {
			if (!g_strcmp0(name, SESSION_LOCKFILE))
				continue;
			gchar *p = g_build_filename(dir, name, NULL);
			GStatBuf st;
			if (!g_lstat(p, &st) && S_ISREG(st.st_mode))
				(void) g_unlink(p);
			g_free(p);
		}
		g_dir_close(d);
	}
	gchar *lp = g_build_filename(dir, SESSION_LOCKFILE, NULL);
#ifdef _WIN32
	if (lock_fd >= 0)
		g_close(lock_fd, NULL);
	(void) g_unlink(lp);
#else
	(void) g_unlink(lp);
	if (lock_fd >= 0)
		g_close(lock_fd, NULL);
#endif
	g_free(lp);
	(void) g_rmdir(dir);
}

static gboolean is_own_session_locked(const gchar *path) {
	for (guint i = 0; sessions && i < sessions->len; i++) {
		const swap_session *s = g_ptr_array_index(sessions, i);
		if (s->session && !g_strcmp0(s->session, path))
			return TRUE;
	}
	return FALSE;
}

/* sd_mutex held. */
static guint sweep_locked(const gchar *base) {
	GDir *d = g_dir_open(base, 0, NULL);
	if (!d)
		return 0;
	guint removed = 0;
	const gchar *name;
	while ((name = g_dir_read_name(d))) {
		if (!g_str_has_prefix(name, SESSION_PREFIX))
			continue;
		gchar *path = g_build_filename(base, name, NULL);
		GStatBuf st;
		if (is_own_session_locked(path) || g_lstat(path, &st) || !S_ISDIR(st.st_mode)) {
			g_free(path);
			continue;
		}
		gchar *lp = g_build_filename(path, SESSION_LOCKFILE, NULL);
		int fd = g_open(lp, O_RDWR | O_BINARY | O_CLOEXEC, 0);
		if (fd < 0) {
			if (errno == ENOENT && time(NULL) - st.st_mtime > SESSION_UNLOCKED_GRACE_S) {
				remove_session_dir(path, -1);
				removed++;
			}
		} else if (lock_try(fd) == 0) {
			/* Nobody holds it: the process that made it is gone. */
			remove_session_dir(path, fd);
			removed++;
		} else {
			g_close(fd, NULL);   /* alive */
		}
		g_free(lp);
		g_free(path);
	}
	g_dir_close(d);
	return removed;
}

guint nde_swapdir_sweep(const gchar *base) {
	g_mutex_lock(&sd_mutex);
	guint n = sweep_locked(base);
	g_mutex_unlock(&sd_mutex);
	return n;
}

/* On a normal exit, take this process's session directories with it: what is
 * left in them (named undo files of a stack never flushed) is garbage once
 * the process ends.  Only in the process that made them — a forked child
 * that calls exit() inherits this handler and the lock, and must not delete
 * its parent's files. */
static void sessions_at_exit(void) {
	if (current_pid() != owner_pid)
		return;
	g_mutex_lock(&sd_mutex);
	for (guint i = 0; sessions && i < sessions->len; i++) {
		swap_session *s = g_ptr_array_index(sessions, i);
		if (s->session) {
			remove_session_dir(s->session, s->lock_fd);
			s->lock_fd = -1;
		}
	}
	g_mutex_unlock(&sd_mutex);
}

/* sd_mutex held.  Directory I/O under it is deliberate: this runs once per
 * tier directory per process, and two threads must not both create one.
 * @create_base: make @base if it is missing — the DISK tier's, which is ours;
 * never the swap directory, which the user chose and which missing is an
 * error to report, not to paper over. */
static swap_session *session_for_locked(const gchar *base, gboolean create_base) {
	if (!sessions)
		sessions = g_ptr_array_new();
	for (guint i = 0; i < sessions->len; i++) {
		swap_session *s = g_ptr_array_index(sessions, i);
		if (!g_strcmp0(s->base, base))
			return s;
	}
	GStatBuf st;
	gboolean exists = !g_stat(base, &st) && S_ISDIR(st.st_mode);
	if (!exists && !(create_base && !g_mkdir_with_parents(base, 0700)))
		return NULL;   /* not remembered: it may appear later */

	swap_session *s = g_new0(swap_session, 1);
	s->base = g_strdup(base);
	s->lock_fd = -1;
	g_ptr_array_add(sessions, s);

	sweep_locked(base);
	for (int attempt = 0; attempt < 3 && !s->session; attempt++) {
		gchar *dir = g_build_filename(base, SESSION_PREFIX "XXXXXX", NULL);
		if (!g_mkdtemp_full(dir, 0700)) {
			g_free(dir);
			break;
		}
		gchar *lp = g_build_filename(dir, SESSION_LOCKFILE, NULL);
		int fd = g_open(lp, O_RDWR | O_CREAT | O_BINARY | O_CLOEXEC, 0600);
		if (fd >= 0 && lock_try(fd) == 0 && lock_still_names(fd, lp)) {
			s->session = dir;
			s->lock_fd = fd;
			if (!exit_hook_set) {
				owner_pid = current_pid();
				atexit(sessions_at_exit);
				exit_hook_set = TRUE;
			}
		} else {
			if (fd >= 0)
				g_close(fd, NULL);
			(void) g_unlink(lp);
			(void) g_rmdir(dir);
			g_free(dir);
		}
		g_free(lp);
	}
	if (!s->session)
		siril_log_debug("nde swapdir: no session directory in %s; using it directly\n", base);
	return s;
}

/* ======================================================================= */
/* Tiers                                                                   */
/* ======================================================================= */

gchar *nde_swapdir_base(nde_store_tier tier) {
	if (tier == NDE_STORE_FAST)
		return g_strdup((com.pref.swap_dir && *com.pref.swap_dir) ?
		                com.pref.swap_dir : g_get_tmp_dir());
	if (com.pref.nde_disk_dir && *com.pref.nde_disk_dir)
		return g_strdup(com.pref.nde_disk_dir);
	/* g_get_user_cache_dir() on every OS: $XDG_CACHE_HOME (normally
	 * ~/.cache), and the platform's equivalent elsewhere. */
	return g_build_filename(g_get_user_cache_dir(), "siril", "snapshots", NULL);
}

gchar *nde_swapdir_dir(nde_store_tier tier) {
	gchar *base = nde_swapdir_base(tier);
	g_mutex_lock(&sd_mutex);
	swap_session *s = session_for_locked(base, tier == NDE_STORE_DISK);
	gchar *dir = g_strdup(s && s->session ? s->session : base);
	g_mutex_unlock(&sd_mutex);
	g_free(base);
	return dir;
}

gboolean nde_swapdir_fast_is_ram(void) {
#ifdef __linux__
	gchar *fast = nde_swapdir_base(NDE_STORE_FAST);
	g_mutex_lock(&sd_mutex);
	if (g_strcmp0(fast, ram_checked_for)) {
		struct statfs sf;
		ram_cached = !statfs(fast, &sf) &&
		             ((unsigned long)sf.f_type == SWAPDIR_TMPFS_MAGIC ||
		              (unsigned long)sf.f_type == SWAPDIR_RAMFS_MAGIC);
		g_free(ram_checked_for);
		ram_checked_for = g_strdup(fast);
	}
	gboolean ram = ram_cached;
	g_mutex_unlock(&sd_mutex);
	g_free(fast);
	return ram;
#else
	return FALSE;   /* elsewhere, assume disk */
#endif
}

gboolean nde_swapdir_two_tiers(void) {
	gchar *fast = nde_swapdir_base(NDE_STORE_FAST);
	gchar *disk = nde_swapdir_base(NDE_STORE_DISK);
	gboolean two = FALSE;
	if (g_strcmp0(fast, disk) && !g_mkdir_with_parents(disk, 0700)) {
		/* Same filesystem: one tier.  (If FAST is RAM-backed and DISK shares
		 * its device, DISK is RAM-backed too, which is the same answer.)  A
		 * FAST that cannot be stat'ed still counts as distinct — it is
		 * exactly the case where DISK is worth trying. */
		GStatBuf a, b;
		two = !(g_stat(fast, &a) == 0 && g_stat(disk, &b) == 0 && a.st_dev == b.st_dev);
	}
	g_free(fast);
	g_free(disk);
	return two;
}

void nde_swapdir_fast_status(nde_fast_status *out) {
	memset(out, 0, sizeof(*out));
	gchar *fast = nde_swapdir_base(NDE_STORE_FAST);
#ifdef _WIN32
	ULARGE_INTEGER avail, total;
	wchar_t *wpath = g_utf8_to_utf16(fast, -1, NULL, NULL, NULL);
	if (wpath && GetDiskFreeSpaceExW(wpath, &avail, &total, NULL)) {
		out->known   = TRUE;
		out->fs_size = total.QuadPart;
		out->fs_free = avail.QuadPart;
	}
	g_free(wpath);
#else
	struct statvfs sv;
	if (!statvfs(fast, &sv)) {
		out->known   = TRUE;
		out->fs_size = (guint64)sv.f_blocks * sv.f_frsize;
		out->fs_free = (guint64)sv.f_bavail * sv.f_frsize;
	}
#endif
	g_free(fast);
	out->ram_backed = nde_swapdir_fast_is_ram();
	if (out->ram_backed)
		out->mem_available = get_available_memory();
}

/* ======================================================================= */
/* Files                                                                   */
/* ======================================================================= */

int nde_swapdir_open_anon(const gchar *dir) {
	int fd;
#if defined(__linux__) && defined(O_TMPFILE)
	/* Never has a name, so nothing can outlive the process. */
	fd = open(dir, O_TMPFILE | O_RDWR | O_CLOEXEC, 0600);
	if (fd >= 0)
		return fd;
	if (errno != EOPNOTSUPP && errno != EISDIR)
		return -1;
#endif
	gchar *name = g_build_filename(dir, "siril_ndes-XXXXXX", NULL);
#ifndef _WIN32
	fd = g_mkstemp(name);
	if (fd >= 0)
		(void) g_unlink(name);   /* the data lives until the fd closes */
#else
	fd = g_mkstemp_full(name, _O_RDWR | _O_CREAT | _O_EXCL | _O_BINARY | _O_TEMPORARY,
	                    _S_IREAD | _S_IWRITE);
	if (fd >= 0) {
		HANDLE h = (HANDLE)_get_osfhandle(fd);
		if (h != INVALID_HANDLE_VALUE) {
			FILE_DISPOSITION_INFO fdi = { .DeleteFile = TRUE };
			(void) SetFileInformationByHandle(h, FileDispositionInfo, &fdi, sizeof(fdi));
		}
	}
#endif
	int err = errno;
	g_free(name);
	errno = err;
	return fd;
}

int nde_swapdir_open_named(const gchar *dir, const gchar *prefix, gchar **path_out) {
	*path_out = NULL;
	gchar *tmpl = g_strconcat(prefix, "XXXXXX", NULL);
	gchar *name = g_build_filename(dir, tmpl, NULL);
	g_free(tmpl);
	int fd = g_mkstemp(name);
	if (fd < 0) {
		int err = errno;
		g_free(name);
		errno = err;
		return -1;
	}
	*path_out = name;
	return fd;
}

void nde_swapdir_reset_for_tests(void) {
	g_mutex_lock(&sd_mutex);
	for (guint i = 0; sessions && i < sessions->len; i++) {
		swap_session *s = g_ptr_array_index(sessions, i);
		if (s->session)
			remove_session_dir(s->session, s->lock_fd);
		else if (s->lock_fd >= 0)
			g_close(s->lock_fd, NULL);
		g_free(s->base);
		g_free(s->session);
		g_free(s);
	}
	if (sessions)
		g_ptr_array_set_size(sessions, 0);
	g_clear_pointer(&ram_checked_for, g_free);
	g_mutex_unlock(&sd_mutex);
}
