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
 * test_nde_swapdir — the two storage tiers (nde_swapdir.h):
 *   - the FAST headroom test and the placement order (pure)
 *   - per-process session directories, the lock-based sweep
 *   - anonymous snapshot files leave nothing in the directory
 *   - placement and fallback between tiers, live
 */

#include <errno.h>
#include <fcntl.h>
#include <string.h>
#include <sys/file.h>
#include <unistd.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_swapdir.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

/* A private FAST directory, so the sweep and the listings only ever see what
 * this test made. */
static gchar *fast_dir;

static void setup(void) {
	flis_test_init_com();
	com.pref.nde_cache_mb = 2048;
	fast_dir = g_dir_make_tmp("nde-swapdir-test-XXXXXX", NULL);
	cr_assert_not_null(fast_dir);
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(fast_dir);
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(fast_dir);   /* one tier unless a test says otherwise */
	nde_swapdir_reset_for_tests();
}

static void rm_rf(const gchar *dir) {
	GDir *d = g_dir_open(dir, 0, NULL);
	if (d) {
		const gchar *name;
		while ((name = g_dir_read_name(d))) {
			gchar *p = g_build_filename(dir, name, NULL);
			if (g_file_test(p, G_FILE_TEST_IS_DIR) && !g_file_test(p, G_FILE_TEST_IS_SYMLINK))
				rm_rf(p);
			else
				g_unlink(p);
			g_free(p);
		}
		g_dir_close(d);
	}
	g_rmdir(dir);
}

static void teardown(void) {
	nde_snapstore_pool_purge();
	nde_swapdir_reset_for_tests();
	if (fast_dir) {
		rm_rf(fast_dir);
		g_clear_pointer(&fast_dir, g_free);
	}
	flis_test_cleanup_com();
}

TestSuite(nde_swapdir, .init = setup, .fini = teardown);

static fits *make_fixture(guint w, guint h, float seed) {
	fits *f = flis_test_make_mono_fits(w, h, 0.f);
	for (guint i = 0; i < w * h; i++)
		f->fdata[i] = seed + i / (float)(w * h);
	return f;
}

static guint count_entries(const gchar *dir, const gchar *except) {
	guint n = 0;
	GDir *d = g_dir_open(dir, 0, NULL);
	if (!d)
		return 0;
	const gchar *name;
	while ((name = g_dir_read_name(d)))
		if (g_strcmp0(name, except))
			n++;
	g_dir_close(d);
	return n;
}

/* ---- pure policy ------------------------------------------------------- */

#define GiB ((guint64)1 << 30)
#define MiB ((guint64)1 << 20)

Test(nde_swapdir, headroom_reserve_share_memory) {
	nde_fast_status st = { .known = TRUE, .fs_size = 16 * GiB, .fs_free = 10 * GiB };
	/* reserve = max(512 MiB, 4 GiB) = 4 GiB */
	cr_assert(nde_fast_has_headroom(&st, 0, 5 * GiB));
	cr_assert_not(nde_fast_has_headroom(&st, 0, 6 * GiB), "would leave exactly the reserve");
	/* own share: below 8 GiB after the write */
	cr_assert_not(nde_fast_has_headroom(&st, 7 * GiB, 1 * GiB));
	cr_assert(nde_fast_has_headroom(&st, 6 * GiB, 1 * GiB));
	/* the 512 MiB floor on a small filesystem */
	nde_fast_status small = { .known = TRUE, .fs_size = 1 * GiB, .fs_free = 900 * MiB };
	cr_assert_not(nde_fast_has_headroom(&small, 0, 400 * MiB));
	cr_assert(nde_fast_has_headroom(&small, 0, 300 * MiB));
	/* RAM-backed: available memory must cover the write and MEM_FACTOR more */
	st.ram_backed = TRUE;
	st.mem_available = 3 * GiB;
	cr_assert_not(nde_fast_has_headroom(&st, 0, 1 * GiB), "1 GiB needs 3 GiB free and some");
	st.mem_available = 4 * GiB;
	cr_assert(nde_fast_has_headroom(&st, 0, 1 * GiB));
	/* unmeasured: behave as before tiers */
	nde_fast_status unknown = { 0 };
	cr_assert(nde_fast_has_headroom(&unknown, 0, 100 * GiB));
}

Test(nde_swapdir, placement_order) {
	nde_store_tier o[NDE_STORE_NTIERS];
	cr_assert_eq(nde_placement_order(NDE_SNAP_PIN, FALSE, TRUE, FALSE, o), 1);
	cr_assert_eq(o[0], NDE_STORE_FAST, "one tier: everything in FAST");

	cr_assert_eq(nde_placement_order(NDE_SNAP_PIN, TRUE, TRUE, TRUE, o), 2);
	cr_assert_eq(o[0], NDE_STORE_DISK, "pins leave a RAM-backed FAST");
	cr_assert_eq(o[1], NDE_STORE_FAST);
	nde_placement_order(NDE_SNAP_PIN, TRUE, FALSE, FALSE, o);
	cr_assert_eq(o[0], NDE_STORE_FAST, "pins stay in a disk FAST, headroom or not");

	nde_placement_order(NDE_SNAP_UNDO, TRUE, TRUE, TRUE, o);
	cr_assert_eq(o[0], NDE_STORE_FAST, "undo in FAST while it has headroom");
	nde_placement_order(NDE_SNAP_UNDO, TRUE, TRUE, FALSE, o);
	cr_assert_eq(o[0], NDE_STORE_DISK, "else DISK");
	nde_placement_order(NDE_SNAP_POOL, TRUE, FALSE, TRUE, o);
	cr_assert_eq(o[0], NDE_STORE_FAST);
	nde_placement_order(NDE_SNAP_POOL, TRUE, FALSE, FALSE, o);
	cr_assert_eq(o[0], NDE_STORE_DISK);
	cr_assert_eq(o[1], NDE_STORE_FAST);
}

/* ---- sessions ---------------------------------------------------------- */

Test(nde_swapdir, session_directory_with_lock) {
	gchar *dir = nde_swapdir_dir(NDE_STORE_FAST);
	gchar *bn = g_path_get_basename(dir);
	gchar *parent = g_path_get_dirname(dir);
	cr_assert(g_str_has_prefix(bn, "siril-session-"), "got %s", dir);
	cr_assert_str_eq(parent, fast_dir);
	gchar *lock = g_build_filename(dir, "lock", NULL);
	cr_assert(g_file_test(lock, G_FILE_TEST_IS_REGULAR));
	/* Held: a second lock on it must fail, even from this process. */
	int fd = g_open(lock, O_RDWR, 0);
	cr_assert(fd >= 0);
	cr_assert_neq(flock(fd, LOCK_EX | LOCK_NB), 0, "the session lock must be held");
	close(fd);
	/* Stable for the process. */
	gchar *again = nde_swapdir_dir(NDE_STORE_FAST);
	cr_assert_str_eq(again, dir);
	g_free(again); g_free(lock); g_free(parent); g_free(bn); g_free(dir);
}

/* A missing swap directory is the user's to fix, not ours to create. */
Test(nde_swapdir, missing_fast_dir_is_not_created) {
	gchar *missing = g_build_filename(fast_dir, "not-here", NULL);
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(missing);
	gchar *dir = nde_swapdir_dir(NDE_STORE_FAST);
	cr_assert_str_eq(dir, missing);
	cr_assert_not(g_file_test(missing, G_FILE_TEST_EXISTS));
	g_free(dir); g_free(missing);
}

static gchar *fake_session(const gchar *suffix, gboolean with_lock, gboolean with_file) {
	gchar *d = g_build_filename(fast_dir, suffix, NULL);
	cr_assert_eq(g_mkdir(d, 0700), 0);
	if (with_lock) {
		gchar *l = g_build_filename(d, "lock", NULL);
		cr_assert(g_file_set_contents(l, "", 0, NULL));
		g_free(l);
	}
	if (with_file) {
		gchar *f = g_build_filename(d, "siril_swp-abcdef", NULL);
		cr_assert(g_file_set_contents(f, "orphan", -1, NULL));
		g_free(f);
	}
	return d;
}

Test(nde_swapdir, sweep_removes_dead_sessions_only) {
	gchar *dead  = fake_session("siril-session-dead01", TRUE, TRUE);
	gchar *alive = fake_session("siril-session-live01", TRUE, TRUE);
	gchar *young = fake_session("siril-session-new001", FALSE, FALSE);
	gchar *other = fake_session("not-a-session", TRUE, TRUE);
	/* "alive": another instance holds its lock. */
	gchar *alock = g_build_filename(alive, "lock", NULL);
	int fd = g_open(alock, O_RDWR, 0);
	cr_assert(fd >= 0);
	cr_assert_eq(flock(fd, LOCK_EX | LOCK_NB), 0);

	/* The sweep runs at the tier's first use, and must spare our own. */
	gchar *own = nde_swapdir_dir(NDE_STORE_FAST);
	cr_assert_not(g_file_test(dead, G_FILE_TEST_EXISTS), "a dead session must be swept");
	cr_assert(g_file_test(alive, G_FILE_TEST_IS_DIR), "a locked session belongs to a live instance");
	cr_assert(g_file_test(young, G_FILE_TEST_IS_DIR), "no lock yet, but young: being created");
	cr_assert(g_file_test(other, G_FILE_TEST_IS_DIR), "only siril-session-* is ours to touch");
	cr_assert(g_file_test(own, G_FILE_TEST_IS_DIR));
	cr_assert_eq(nde_swapdir_sweep(fast_dir), 0, "a second sweep finds nothing to do");

	close(fd);   /* the other instance exits */
	cr_assert_eq(nde_swapdir_sweep(fast_dir), 1);
	cr_assert_not(g_file_test(alive, G_FILE_TEST_EXISTS));
	cr_assert(g_file_test(own, G_FILE_TEST_IS_DIR), "never our own");

	g_free(alock); g_free(dead); g_free(alive); g_free(young); g_free(other); g_free(own);
}

/* ---- files ------------------------------------------------------------- */

/* A snapshot never has a name: closing the document (dropping the ref) or
 * dying returns the space with nothing to clean up. */
Test(nde_swapdir, snapshots_are_anonymous) {
	fits *f = make_fixture(32, 32, 0.3f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);
	gchar *dir = nde_swapdir_dir(NDE_STORE_FAST);
	cr_assert_eq(count_entries(dir, "lock"), 0, "the snapshot must leave no directory entry");
	fits *back = nde_state_release(nde_snap_read(s));
	cr_assert(memcmp(back->fdata, f->fdata, 32 * 32 * sizeof(float)) == 0);
	clearfits(back); free(back);
	nde_snap_unref(s);
	g_free(dir);
	clearfits(f); free(f);
}

/* Undo's named files go in the session directory, where a crash leaves them
 * for the next start's sweep. */
Test(nde_swapdir, named_files_live_in_the_session) {
	gchar *path = nde_swap_store_named(NDE_SNAP_UNDO, "siril_swp-", "abc", 3);
	cr_assert_not_null(path);
	gchar *dir = nde_swapdir_dir(NDE_STORE_FAST);
	gchar *parent = g_path_get_dirname(path);
	cr_assert_str_eq(parent, dir);
	gchar *bn = g_path_get_basename(path);
	cr_assert(g_str_has_prefix(bn, "siril_swp-"));
	g_unlink(path);
	g_free(bn); g_free(parent); g_free(dir); g_free(path);
}

/* ---- tiers, live ------------------------------------------------------- */

/* Two distinct tiers.  A FAST that does not exist is "distinct" by
 * definition, which makes the fallback testable on any machine. */
Test(nde_swapdir, broken_fast_falls_back_to_disk) {
	gchar *disk = g_build_filename(fast_dir, "disk", NULL);
	cr_assert_eq(g_mkdir(disk, 0700), 0);
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(disk);
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_build_filename(fast_dir, "gone", NULL);
	cr_assert(nde_swapdir_two_tiers());

	fits *f = make_fixture(16, 16, 0.5f);
	nde_store_tier t;
	nde_snap *undo = nde_snap_create_as(&(nde_state){ .pix = f }, NDE_SNAP_UNDO);
	cr_assert_not_null(undo, "an undo state must reach the other tier");
	cr_assert(nde_snap_tier(undo, &t));
	cr_assert_eq(t, NDE_STORE_DISK);
	nde_snap *pin = nde_snap_create_as(&(nde_state){ .pix = f }, NDE_SNAP_PIN);
	cr_assert_not_null(pin);
	cr_assert_eq(nde_snapstore_tier_bytes(NDE_STORE_DISK), 2 * 16 * 16 * (gint64)sizeof(float));
	cr_assert_eq(nde_snapstore_tier_bytes(NDE_STORE_FAST), 0);
	nde_snap_unref(undo);
	nde_snap_unref(pin);
	cr_assert_eq(nde_snapstore_tier_bytes(NDE_STORE_DISK), 0);
	clearfits(f); free(f);
	g_free(disk);
}

/* Same filesystem, both disk-backed: one tier. */
Test(nde_swapdir, same_filesystem_is_one_tier) {
	gchar *disk = g_build_filename(fast_dir, "disk", NULL);
	cr_assert_eq(g_mkdir(disk, 0700), 0);
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(disk);
	/* fast_dir and disk share a device whatever it is; if that device is
	 * RAM, both tiers are RAM, which is still one tier. */
	cr_assert_not(nde_swapdir_two_tiers());
	g_free(disk);
}

/* Pins leave a RAM-backed FAST; undo and pool stay while there is headroom.
 * Needs FAST on tmpfs and a DISK on another filesystem: the swap dir is put
 * under the system temp dir and the disk dir under the build directory, and
 * the test is skipped where that does not give two tiers. */
Test(nde_swapdir, pins_leave_a_ram_backed_fast) {
	gchar *cwd = g_get_current_dir();
	gchar *disk = g_build_filename(cwd, "nde-disk-tier-XXXXXX", NULL);
	g_free(cwd);
	cr_assert_not_null(g_mkdtemp(disk));
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(disk);
	if (!nde_swapdir_two_tiers() || !nde_swapdir_fast_is_ram()) {
		rm_rf(disk);
		g_free(disk);
		teardown();   /* a skip does not run .fini */
		cr_skip_test("needs a tmpfs swap dir and a disk dir on another filesystem");
	}
	fits *f = make_fixture(16, 16, 0.5f);
	nde_store_tier t;
	nde_snap *pin = nde_snap_create_as(&(nde_state){ .pix = f }, NDE_SNAP_PIN);
	cr_assert(nde_snap_tier(pin, &t));
	cr_assert_eq(t, NDE_STORE_DISK, "a pin must not sit in RAM");
	nde_snap *undo = nde_snap_create_as(&(nde_state){ .pix = f }, NDE_SNAP_UNDO);
	cr_assert(nde_snap_tier(undo, &t));
	cr_assert_eq(t, NDE_STORE_FAST, "a small undo state fits FAST's headroom");
	nde_snap_unref(pin);
	nde_snap_unref(undo);
	nde_swapdir_reset_for_tests();
	rm_rf(disk);
	g_free(disk);
	clearfits(f); free(f);
}
