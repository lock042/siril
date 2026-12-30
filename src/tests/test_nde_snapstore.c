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
 * test_nde_snapstore — the shared refcounted snapshot store (convergence
 * phase C1, nde-convergence-plan.md): lifecycle, tag registry ownership
 * semantics, read/read_into equivalence, LRU pool budget + eviction +
 * invalidation, stats.
 */

#include <errno.h>
#include <fcntl.h>
#include <math.h>
#include <signal.h>
#include <string.h>
#include <sys/resource.h>
#include <unistd.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/nde/nde_snapstore.h"
#include "core/swap_io.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static void setup(void) {
	flis_test_init_com();
	com.pref.nde_cache_mb = 2048;
	nde_snapstore_stats_reset();
	nde_snapstore_pool_purge();
}

static void teardown(void) {
	swap_set_io_chunk_for_tests(0);
	nde_swap_inject_write_failure_for_tests(0, 0);
	nde_snapstore_pool_purge();
	flis_test_cleanup_com();
}

TestSuite(nde_snapstore, .init = setup, .fini = teardown);

static fits *make_fixture(guint w, guint h, float seed) {
	fits *f = flis_test_make_mono_fits(w, h, 0.f);
	for (guint i = 0; i < w * h; i++)
		f->fdata[i] = seed + i / (float)(w * h);
	return f;
}

Test(nde_snapstore, lifecycle_and_read_roundtrip) {
	fits *f = make_fixture(8, 6, 0.1f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);
	cr_assert_eq(nde_snap_size(s), 8 * 6 * (gint64)sizeof(float));

	fits *back = nde_state_release(nde_snap_read(s));
	cr_assert_not_null(back);
	cr_assert_eq(back->rx, 8);
	cr_assert_eq(back->ry, 6);
	cr_assert(memcmp(back->fdata, f->fdata, 48 * sizeof(float)) == 0,
	          "read must be bit-exact");
	clearfits(back); free(back);

	/* extra ref keeps it readable after one unref */
	nde_snap_ref(s);
	nde_snap_unref(s);
	back = nde_state_release(nde_snap_read(s));
	cr_assert_not_null(back);
	clearfits(back); free(back);
	nde_snap_unref(s);

	clearfits(f); free(f);
}

Test(nde_snapstore, read_into_matches_read) {
	fits *f = make_fixture(10, 4, 0.3f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);

	fits *via_read = nde_state_release(nde_snap_read(s));
	fits *via_into = flis_test_make_mono_fits(2, 2, 0.f);  /* wrong dims: must realloc */
	cr_assert_eq(nde_snap_read_into(s, via_into), 0);

	cr_assert_eq(via_into->rx, 10);
	cr_assert_eq(via_into->ry, 4);
	cr_assert_eq(via_into->type, DATA_FLOAT);
	cr_assert(memcmp(via_into->fdata, via_read->fdata, 40 * sizeof(float)) == 0);
	cr_assert_eq(via_into->fpdata[0], via_into->fdata, "fpdata must be rewired");

	clearfits(via_read); free(via_read);
	clearfits(via_into); free(via_into);
	nde_snap_unref(s);
	clearfits(f); free(f);
}

/* The usual undo restores a same-shape image.  That must read into the
 * buffer the fits already has: a second full-size buffer doubles peak memory
 * for every undo, which is what runs a small machine out of RAM. */
Test(nde_snapstore, read_into_same_shape_reuses_the_buffer) {
	fits *f = make_fixture(10, 4, 0.3f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);

	fits *dst = make_fixture(10, 4, 7.0f);   /* same shape, other pixels */
	float *before = dst->fdata;
	cr_assert_eq(nde_snap_read_into(s, dst), 0);
	cr_assert_eq(dst->fdata, before, "a same-shape restore must not reallocate");
	cr_assert_eq(dst->fpdata[0], dst->fdata);
	cr_assert(memcmp(dst->fdata, f->fdata, 40 * sizeof(float)) == 0,
	          "the restore must be bit-exact");

	clearfits(dst); free(dst);
	nde_snap_unref(s);
	clearfits(f); free(f);
}

/* A snapshot's BITPIX describes the buffer it holds, not the depth its content
 * really has — an 8-bit mask travels widened into WORDs, and only orig_bitpix
 * says so.  Dropping it silently promoted restored 8-bit masks to 16-bit. */
Test(nde_snapstore, orig_bitpix_survives_the_round_trip) {
	fits *f = flis_test_make_mono_fits(8, 6, 0.f);
	free(f->fdata); f->fdata = NULL;
	f->type = DATA_USHORT;
	f->bitpix = USHORT_IMG;
	f->orig_bitpix = BYTE_IMG;          /* 8-bit content in a 16-bit buffer */
	f->data = calloc(48, sizeof(WORD));
	f->pdata[0] = f->pdata[1] = f->pdata[2] = f->data;

	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);

	fits *back = nde_state_release(nde_snap_read(s));
	cr_assert_not_null(back);
	cr_assert_eq(back->orig_bitpix, BYTE_IMG,
	             "read must not promote 8-bit content to 16-bit");
	clearfits(back); free(back);

	fits *into = flis_test_make_mono_fits(2, 2, 0.f);
	cr_assert_eq(nde_snap_read_into(s, into), 0);
	cr_assert_eq(into->orig_bitpix, BYTE_IMG, "read_into must carry it too");
	cr_assert_eq(into->bitpix, USHORT_IMG);
	clearfits(into); free(into);
	nde_snap_unref(s);

	/* an 8-bit image, as opposed to widened values */
	f->bitpix = BYTE_IMG;
	s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);
	back = nde_state_release(nde_snap_read(s));
	cr_assert_not_null(back);
	cr_assert_eq(back->bitpix, BYTE_IMG);
	clearfits(back); free(back);

	nde_snap_unref(s);
	clearfits(f); free(f);
}

Test(nde_snapstore, registry_ownership_semantics) {
	fits *f = make_fixture(6, 6, 0.2f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	nde_snap_set_tag(s, -1, 7, TRUE);
	cr_assert(nde_snapstore_has(-1, 7, TRUE));
	cr_assert(!nde_snapstore_has(-1, 7, FALSE));
	cr_assert(!nde_snapstore_has(0, 7, TRUE));

	gint item; gint64 rec; gboolean post;
	cr_assert(nde_snap_tag_get(s, &item, &rec, &post));
	cr_assert_eq(item, -1);
	cr_assert_eq(rec, 7);
	cr_assert(post);

	fits *got = nde_state_release(nde_snapstore_lookup(-1, 7, TRUE));
	cr_assert_not_null(got);
	cr_assert(memcmp(got->fdata, f->fdata, 36 * sizeof(float)) == 0);
	clearfits(got); free(got);

	/* latest same-tag snapshot wins; the older one's death must not evict
	 * the newer entry */
	fits *f2 = make_fixture(6, 6, 0.9f);
	nde_snap *s2 = nde_snap_create(&(nde_state){ .pix = f2 });
	nde_snap_set_tag(s2, -1, 7, TRUE);
	nde_snap_unref(s);                         /* old snap dies */
	cr_assert(nde_snapstore_has(-1, 7, TRUE), "newer same-tag entry must survive");
	got = nde_state_release(nde_snapstore_lookup(-1, 7, TRUE));
	cr_assert(memcmp(got->fdata, f2->fdata, 36 * sizeof(float)) == 0,
	          "lookup must return the newer snapshot");
	clearfits(got); free(got);

	/* final owner death removes the index entry */
	nde_snap_unref(s2);
	cr_assert(!nde_snapstore_has(-1, 7, TRUE));
	cr_assert_null(nde_state_release(nde_snapstore_lookup(-1, 7, TRUE)));

	clearfits(f); free(f);
	clearfits(f2); free(f2);
}

Test(nde_snapstore, pool_budget_lru_and_invalidation) {
	/* Budget of 1 MB; each 128x128 float deposit is 64 KiB. */
	com.pref.nde_cache_mb = 1;
	const guint w = 128, h = 128;

	fits *f = make_fixture(w, h, 0.f);
	/* 20 deposits x 64KiB = 1.25 MB > 1 MB → evictions of the oldest */
	for (gint64 k = 1; k <= 20; k++) {
		f->fdata[0] = (float)k;
		nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, k);
	}
	nde_snapstore_stats_t st;
	nde_snapstore_stats(&st);
	cr_assert_eq(st.deposits, 20);
	cr_assert(st.evictions > 0, "budget must force evictions");
	cr_assert(!nde_snapstore_has(-1, 1, TRUE), "oldest deposit must be evicted");
	cr_assert(nde_snapstore_has(-1, 20, TRUE), "newest deposit must survive");

	/* LRU touch: look up an old-ish survivor, then deposit more — the
	 * touched one must outlive its untouched neighbours */
	gint64 survivor = 0;
	for (gint64 k = 20; k >= 1; k--)
		if (nde_snapstore_has(-1, k, TRUE)) survivor = k;   /* oldest live */
	cr_assert(survivor > 0);
	fits *touched = nde_state_release(nde_snapstore_lookup(-1, survivor, TRUE));
	clearfits(touched); free(touched);
	for (gint64 k = 21; k <= 24; k++) {
		f->fdata[0] = (float)k;
		nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, k);
	}
	cr_assert(nde_snapstore_has(-1, survivor, TRUE),
	          "LRU-touched entry must survive newer evictions");

	/* invalidation: an edit at record 22 drops POST(K>=22), keeps older */
	nde_snapstore_invalidate_from(-1, 22);
	cr_assert(!nde_snapstore_has(-1, 22, TRUE));
	cr_assert(!nde_snapstore_has(-1, 23, TRUE));
	cr_assert(!nde_snapstore_has(-1, 24, TRUE));
	cr_assert(nde_snapstore_has(-1, survivor, TRUE),
	          "entries before the edit stay valid");
	/* other items untouched */
	nde_snapstore_deposit(&(nde_state){ .pix = f }, 5, 30);
	nde_snapstore_invalidate_from(-1, 1);
	cr_assert(nde_snapstore_has(5, 30, TRUE));

	/* purge drops everything */
	nde_snapstore_pool_purge();
	cr_assert(!nde_snapstore_has(5, 30, TRUE));
	cr_assert(!nde_snapstore_has(-1, survivor, TRUE));

	/* budget 0 disables deposits entirely */
	com.pref.nde_cache_mb = 0;
	nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, 40);
	cr_assert(!nde_snapstore_has(-1, 40, TRUE));

	clearfits(f); free(f);
}

/* Regression (af5ceedd8): the deposit-time over-budget loop tests
 * live_bytes, but live_bytes only falls in nde_snap_unref, which runs after
 * the mutex is dropped — so while the loop runs live_bytes never changes.
 * With the naked `live_bytes > budget` condition that is loop-invariant, so
 * one byte of overshoot drains the WHOLE pool to a single entry instead of
 * trimming to fit.  Deposit exactly one snap's worth over budget and assert
 * we shed only that one, not everything. */
Test(nde_snapstore, deposit_trims_to_fit_not_to_one) {
	/* Budget 1 MiB; each 128x128 float snap is 64 KiB → budget holds 16.
	 * Depositing 17 leaves us 64 KiB (one snap) over budget. */
	com.pref.nde_cache_mb = 1;
	const guint w = 128, h = 128;
	const gint64 snap_bytes = (gint64)w * h * sizeof(float);
	const gint64 budget = 1 * 1024 * 1024;
	const gint64 fit = budget / snap_bytes;   /* 16 entries fit */
	const gint64 n = fit + 1;                 /* 17: one snap over budget */

	fits *f = make_fixture(w, h, 0.f);
	for (gint64 k = 1; k <= n; k++) {
		f->fdata[0] = (float)k;
		nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, k);
	}

	nde_snapstore_stats_t st;
	nde_snapstore_stats(&st);
	cr_assert_eq(st.deposits, n);
	/* The fix trims exactly one entry; the bug drained the pool to one,
	 * evicting fit (=16) entries. */
	cr_assert_eq(st.evictions, 1,
	             "over-budget deposit must trim to fit, not drain the pool");

	/* Count survivors directly: the oldest (record 1) is the sole victim,
	 * the remaining `fit` entries must all still be present. */
	gint64 survivors = 0;
	for (gint64 k = 1; k <= n; k++)
		if (nde_snapstore_has(-1, k, TRUE)) survivors++;
	cr_assert_eq(survivors, fit,
	             "only the LRU entry should be evicted, %ld should remain", (long)fit);
	cr_assert(!nde_snapstore_has(-1, 1, TRUE), "the LRU entry is the victim");
	cr_assert(nde_snapstore_has(-1, n, TRUE), "the freshest deposit survives");
	cr_assert(nde_snapstore_has(-1, 2, TRUE),
	          "the second-oldest must NOT be drained (the bug would evict it)");

	clearfits(f); free(f);
}

Test(nde_snapstore, same_tag_deposit_replaces) {
	com.pref.nde_cache_mb = 64;
	fits *f = make_fixture(16, 16, 0.f);
	f->fdata[0] = 1.f;
	nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, 3);
	f->fdata[0] = 2.f;
	nde_snapstore_deposit(&(nde_state){ .pix = f }, -1, 3);
	fits *got = nde_state_release(nde_snapstore_lookup(-1, 3, TRUE));
	cr_assert_not_null(got);
	cr_assert_eq(got->fdata[0], 2.f, "same-tag deposit must replace");
	clearfits(got); free(got);
	nde_snapstore_stats_t st;
	nde_snapstore_stats(&st);
	cr_assert_eq(st.evictions, 1, "the replaced entry counts as one eviction");
	clearfits(f); free(f);
}

/* ---- F3: whole transfers, positional reads ---------------------------- */

/* A payload moved in many pieces — what every snapshot over 1 GiB does — must
 * come back bit-exact through both readers.  An odd chunk size splits floats
 * across transfers. */
Test(nde_snapstore, chunked_transfer_roundtrip) {
	swap_set_io_chunk_for_tests(997);
	fits *f = make_fixture(100, 80, 0.2f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);

	fits *back = nde_state_release(nde_snap_read(s));
	cr_assert_not_null(back);
	cr_assert(memcmp(back->fdata, f->fdata, 8000 * sizeof(float)) == 0);
	clearfits(back); free(back);

	fits *into = flis_test_make_mono_fits(3, 3, 0.f);
	cr_assert_eq(nde_snap_read_into(s, into), 0);
	cr_assert_eq(into->rx, 100);
	cr_assert(memcmp(into->fdata, f->fdata, 8000 * sizeof(float)) == 0);
	clearfits(into); free(into);

	nde_snap_unref(s);
	clearfits(f); free(f);
}

/* A file-size limit makes the first write SHORT and the next fail: that must
 * be a failure with errno saying why, not success and not "[Success]". */
static void limit_file_size(rlim_t bytes) {
	signal(SIGXFSZ, SIG_IGN);   /* EFBIG instead of the signal */
	struct rlimit rl = { bytes, bytes };
	struct rlimit cur;
	cr_assert_eq(getrlimit(RLIMIT_FSIZE, &cur), 0);
	rl.rlim_max = cur.rlim_max;
	cr_assert_eq(setrlimit(RLIMIT_FSIZE, &rl), 0);
}

Test(nde_snapstore, short_write_is_failure_with_errno) {
	limit_file_size(10000);
	fits *f = make_fixture(100, 80, 0.2f);   /* 32000 bytes */

	errno = 0;
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_null(s, "a truncated snapshot must not be created");
	cr_assert_eq(errno, EFBIG, "errno must say why (got %d: %s)", errno, strerror(errno));
	cr_assert_eq(nde_snapstore_total_bytes(), 0);

	/* The helper directly, with a chunk that ends exactly on the limit. */
	swap_set_io_chunk_for_tests(5000);
	gchar *path = g_build_filename(com.pref.swap_dir, "nde-short-XXXXXX", NULL);
	int fd = g_mkstemp(path);
	cr_assert(fd >= 0);
	g_unlink(path);
	g_free(path);
	errno = 0;
	cr_assert_not(swap_write_all(fd, f->fdata, 32000));
	cr_assert_eq(errno, EFBIG);
	cr_assert(swap_write_all(fd, f->fdata, 0), "nothing to write is success");
	close(fd);
	clearfits(f); free(f);
}

/* Reading back a file that is shorter than the payload is EIO, not a
 * partly filled buffer reported as success. */
Test(nde_snapstore, short_read_is_failure) {
	gchar *path = g_build_filename(com.pref.swap_dir, "nde-trunc-XXXXXX", NULL);
	int fd = g_mkstemp(path);
	cr_assert(fd >= 0);
	g_unlink(path);
	g_free(path);
	char data[100] = { 1 };
	cr_assert(swap_write_all(fd, data, sizeof(data)));
	char back[200];
	errno = 0;
	cr_assert_not(swap_read_all(fd, back, sizeof(back)));
	cr_assert_eq(errno, EIO);
	cr_assert(swap_read_all(fd, back, sizeof(data)));
	cr_assert(memcmp(back, data, sizeof(data)) == 0);
	close(fd);
}

/* Two threads reading one snapshot through its single kept-open fd.  With a
 * shared offset (lseek + read) the reads interleave and return each other's
 * bytes with no error; positional reads cannot. */
typedef struct {
	nde_snap   *snap;
	const fits *want;
	gint        mismatches;
} reader_ctx;

static gpointer reader_thread(gpointer p) {
	reader_ctx *c = p;
	size_t n = (size_t)c->want->rx * c->want->ry;
	for (int i = 0; i < 1000; i++) {
		fits *back = nde_state_release(nde_snap_read(c->snap));
		if (!back || memcmp(back->fdata, c->want->fdata, n * sizeof(float)))
			g_atomic_int_inc(&c->mismatches);
		if (back) { clearfits(back); free(back); }
	}
	return NULL;
}

Test(nde_snapstore, concurrent_readers_see_the_same_pixels) {
	/* Many transfers per read, so the threads get every chance to collide. */
	swap_set_io_chunk_for_tests(512);
	fits *f = make_fixture(64, 48, 0.4f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s);
	reader_ctx ctx = { s, f, 0 };
	GThread *a = g_thread_new("reader-a", reader_thread, &ctx);
	GThread *b = g_thread_new("reader-b", reader_thread, &ctx);
	g_thread_join(a);
	g_thread_join(b);
	cr_assert_eq(ctx.mismatches, 0, "%d of 2000 reads returned wrong pixels", ctx.mismatches);
	nde_snap_unref(s);
	clearfits(f); free(f);
}

/* ---- F4: a full directory takes its space from the cache first --------- */

static void pool_two_entries(void) {
	for (gint64 id = 1; id <= 2; id++) {
		fits *f = make_fixture(32, 32, 0.1f * id);
		nde_snapstore_deposit(&(nde_state){ .pix = f }, 3, id);
		clearfits(f); free(f);
	}
	cr_assert(nde_snapstore_pool_bytes() > 0);
}

Test(nde_snapstore, space_error_reclaims_pool_and_retries) {
	pool_two_entries();
	nde_swap_inject_write_failure_for_tests(ENOSPC, 1);
	fits *f = make_fixture(32, 32, 0.7f);
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_not_null(s, "the retry after reclaiming the pool must succeed");
	cr_assert(nde_snapstore_pool_bytes() < 2 * 32 * 32 * (gint64)sizeof(float),
	          "the pool must have given up space");
	fits *back = nde_state_release(nde_snap_read(s));
	cr_assert(memcmp(back->fdata, f->fdata, 32 * 32 * sizeof(float)) == 0);
	clearfits(back); free(back);
	nde_snap_unref(s);
	clearfits(f); free(f);
}

Test(nde_snapstore, other_errors_do_not_touch_the_pool) {
	pool_two_entries();
	gint64 before = nde_snapstore_pool_bytes();
	nde_swap_inject_write_failure_for_tests(EIO, 1);
	fits *f = make_fixture(32, 32, 0.7f);
	errno = 0;
	cr_assert_null(nde_snap_create(&(nde_state){ .pix = f }));
	cr_assert_eq(errno, EIO);
	cr_assert_eq(nde_snapstore_pool_bytes(), before);
	clearfits(f); free(f);
}

Test(nde_snapstore, space_error_with_empty_pool_fails_once) {
	nde_swap_inject_write_failure_for_tests(ENOSPC, 2);
	fits *f = make_fixture(32, 32, 0.7f);
	cr_assert_null(nde_snap_create(&(nde_state){ .pix = f }),
	               "nothing to reclaim: no retry, the failure stands");
	/* No retry consumed the second injected failure. */
	nde_snap *s = nde_snap_create(&(nde_state){ .pix = f });
	cr_assert_null(s);
	nde_swap_inject_write_failure_for_tests(0, 0);
	clearfits(f); free(f);
}

/* ---- F5: a pool deposit does not hide a pinned state ------------------- */

Test(nde_snapstore, pool_deposit_does_not_displace_a_pin) {
	fits *pin_px = make_fixture(8, 8, 0.11f);
	fits *pool_px = make_fixture(8, 8, 0.77f);
	nde_snap *pin = nde_snap_create(&(nde_state){ .pix = pin_px });
	nde_snap_set_tag(pin, 3, 5, TRUE);

	nde_snapstore_deposit(&(nde_state){ .pix = pool_px }, 3, 5);
	nde_snapstore_invalidate_from(3, 0);   /* the pool entry goes */
	cr_assert_eq(nde_snapstore_pool_bytes(), 0);

	cr_assert(nde_snapstore_has(3, 5, TRUE), "the pin must still be indexed");
	fits *back = nde_state_release(nde_snapstore_lookup(3, 5, TRUE));
	cr_assert_not_null(back);
	cr_assert(memcmp(back->fdata, pin_px->fdata, 64 * sizeof(float)) == 0,
	          "the lookup must return the pin's pixels");
	clearfits(back); free(back);

	nde_snap_unref(pin);
	cr_assert_not(nde_snapstore_has(3, 5, TRUE));
	clearfits(pin_px); free(pin_px);
	clearfits(pool_px); free(pool_px);
}

/* A disk that fills up accepts part of a write and reports success for it.  A
 * file size limit does the same. */
Test(nde_snapstore, a_partly_written_buffer_is_a_failure) {
	char path[] = "/tmp/siril-swap-io-XXXXXX";
	int fd = g_mkstemp(path);
	cr_assert_geq(fd, 0);
	unlink(path);
	char out[4096], in[4096] = { 0 };
	for (size_t i = 0; i < sizeof out; i++)
		out[i] = (char)(i * 7);
	cr_assert(swap_write_all(fd, out, sizeof out));
	cr_assert(swap_read_all(fd, in, sizeof in));
	cr_assert_eq(memcmp(in, out, sizeof in), 0);
	cr_assert(!swap_read_all(fd, (char[8192]){ 0 }, 8192), "the file is shorter than that");

	signal(SIGXFSZ, SIG_IGN);
	struct rlimit old, lim;
	getrlimit(RLIMIT_FSIZE, &old);
	lim = old;
	lim.rlim_cur = 6000;
	cr_assert_eq(setrlimit(RLIMIT_FSIZE, &lim), 0);
	const gboolean written = swap_write_all(fd, out, sizeof out);
	setrlimit(RLIMIT_FSIZE, &old);
	cr_assert(!written);
	close(fd);
}

/* The undo entry and the baseline of a first operation share one file, in either
 * order: each keeps its own tag, position and metadata, and the pixels stay
 * until the last one is gone. */
Test(nde_snapstore, undo_and_baseline_share_a_file) {
	const nde_snap_role roles[] = { NDE_SNAP_UNDO, NDE_SNAP_PIN };
	for (int k = 0; k < 4; k++) {
		const gboolean undo_first = k & 1, first_goes_first = (k & 2) != 0;
		fits *f = make_fixture(16, 8, 0.2f);
		const gint64 one = 16 * 8 * sizeof(float), before = nde_snapstore_total_bytes();
		f->keywords.focal_length = 100.;
		nde_snap *a = nde_snap_create_shared(&(nde_state){ .pix = f }, roles[!undo_first]);
		f->keywords.focal_length = 200.;
		nde_swap_inject_write_failure_for_tests(ENOSPC, 1);	/* nothing is to be written */
		nde_snap *b = nde_snap_create_shared(&(nde_state){ .pix = f, .pos_x = 3, .pos_y = 4, .has_pos = TRUE }, roles[undo_first]);
		nde_swap_inject_write_failure_for_tests(0, 0);
		cr_assert_not_null(a);
		cr_assert_not_null(b);
		cr_assert_eq(nde_snapstore_total_bytes() - before, one, "it is counted once");
		nde_snap_set_tag(a, 1, 7, FALSE);
		nde_snap_set_tag(b, 1, 0, TRUE);
		cr_assert(!nde_snap_position(a, NULL, NULL));

		nde_snap *left = first_goes_first ? b : a;
		nde_snap_unref(first_goes_first ? a : b);
		cr_assert_eq(nde_snapstore_total_bytes() - before, one);
		cr_assert_eq(nde_snapstore_has(1, 7, FALSE), !first_goes_first);
		cr_assert_eq(nde_snapstore_has(1, 0, TRUE), first_goes_first);
		fits *back = nde_state_release(nde_snap_read(left));
		cr_assert_not_null(back);
		cr_assert_eq(memcmp(back->fdata, f->fdata, one), 0);
		cr_assert_eq(back->keywords.focal_length, first_goes_first ? 200. : 100.);
		clearfits(back); free(back);
		nde_snap_unref(left);
		cr_assert_eq(nde_snapstore_total_bytes(), before, "nothing stays");
		clearfits(f); free(f);
	}
}

/* Other pixels, another size, or two undo entries: a file for each */
Test(nde_snapstore, what_does_not_share_a_file) {
	fits *f = make_fixture(16, 8, 0.2f), *g = make_fixture(16, 8, 0.2f), *h = make_fixture(8, 16, 0.2f);
	g->fdata[127] = nextafterf(g->fdata[127], 1.f);
	const gint64 one = 16 * 8 * sizeof(float), before = nde_snapstore_total_bytes();
	nde_snap *s[] = {
		nde_snap_create_shared(&(nde_state){ .pix = f }, NDE_SNAP_UNDO),
		nde_snap_create_shared(&(nde_state){ .pix = f }, NDE_SNAP_UNDO),
		nde_snap_create_shared(&(nde_state){ .pix = g }, NDE_SNAP_PIN),
		nde_snap_create_shared(&(nde_state){ .pix = h }, NDE_SNAP_PIN),
		nde_snap_create(&(nde_state){ .pix = f }),
	};
	cr_assert_eq(nde_snapstore_total_bytes() - before, 5 * one);
	fits *back = nde_state_release(nde_snap_read(s[2]));
	cr_assert_eq(memcmp(back->fdata, g->fdata, one), 0);
	clearfits(back); free(back);
	for (int i = 0; i < 5; i++)
		nde_snap_unref(s[i]);
	cr_assert_eq(nde_snapstore_total_bytes(), before);
	clearfits(f); free(f);
	clearfits(g); free(g);
	clearfits(h); free(h);
}
