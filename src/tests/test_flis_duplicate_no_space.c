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
 * Undo in the source of linked duplicates when there is no memory, or no space
 * in the swap folder, for one of them.  Written after the fix.
 *
 * Each allocation of the size of an image or a mask, and each write, fails in
 * turn.  Then the undo has not happened, or it has: in this case each duplicate
 * is what its source is, or as it was before and separate, with a message that
 * names it.  A duplicate of one that stayed as it was stays too, and its link
 * is still true.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include <errno.h>
#include <unistd.h>
#include <sys/syscall.h>
#include "core/nde/nde_duplicate.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

#define WRITES ((size_t)-1)
static size_t fail_size;	/* of allocations, or WRITES; in all threads */
static int fail_at, seen_so_far;
static gboolean failed;
#ifdef __GLIBC__
#define CAN_FAIL 1
extern void *__libc_malloc(size_t), *__libc_calloc(size_t, size_t), *__libc_realloc(void *, size_t);
static gboolean fails(size_t size) {
	if (!fail_size || size != fail_size || seen_so_far++ != fail_at)
		return FALSE;
	failed = TRUE;
	return TRUE;
}
void *malloc(size_t size) { return fails(size) ? NULL : __libc_malloc(size); }
void *realloc(void *p, size_t size) { return fails(size) ? NULL : __libc_realloc(p, size); }
void *calloc(size_t n, size_t each) { return fails(n * each) ? NULL : __libc_calloc(n, each); }
ssize_t write(int fd, const void *p, size_t n) {
	if (fd > 2 && fail_size == WRITES && fails(WRITES)) {
		errno = ENOSPC;
		return -1;
	}
	return syscall(SYS_write, fd, p, n);
}
#else
#define CAN_FAIL 0
#endif

enum { PIXELS = SW * SH * sizeof(float), MASK = SW * SH };

static void setup(void) {
	session_begin(FALSE);
	com.headless = TRUE;	/* waits for the replay of the linked duplicates; all images have layers */
	write_start_image("below.fit", 3, 1);
	write_start_image("a.fit", 0, 1);
}
TestSuite(flis_duplicate_no_space, .init = setup, .fini = session_end, .timeout = 100);

static int item[3];	/* the source, its duplicate, the duplicate of this one */

static void commands(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		if (*g_strstrip(l[i]))
			DO("%s", l[i]);
	g_strfreev(l);
}

/* All of a layer that a duplicate has from its source */
static gchar *content(int id) {
	const flis_layer_t *y = flis_layer_get_by_id(id);
	gchar *p = pixels_checksum(y->fit), *m = mask_checksum(y->fit->mask, y->fit->rx * y->fit->ry),
		*lm = checksum_of(y->lmask ? y->lmask->data : NULL, y->lmask ? y->lmask->w * y->lmask->h * y->lmask->bitpix / 8 : 0);
	gchar *s = g_strdup_printf("%ux%u %s, mask %s, layer mask %s", y->fit->rx, y->fit->ry, p, m, lm);
	g_free(p);
	g_free(m);
	g_free(lm);
	return s;
}

/* @steps are made in the source, @own in the first duplicate; those of @own are
 * undone first.  Then the undo of the last step in @steps, with failures. */
static void no_space(const char *steps, const char *own, size_t size) {
	if (!CAN_FAIL)
		cr_skip_test("no allocations that fail");
	int stayed[3] = { 0 }, followed = 0;
	/* the first two writes are those of the redo entry: test_storage_refused */
	for (int at = size == WRITES ? 2 : 0; ; at++) {
		cr_assert_lt(at, 100);
		if (com.uniq && single_image_is_loaded())
			DO("close");
		commands("load below.fit; flis_promote -name=Below; flis_addlayer a.fit -name=Nebula");
		for (int i = 0; i < 3; i++) {
			if (!i)
				commands(steps);
			else
				DO("flis_duplicate %d -linked", item[i - 1]);
			item[i] = flis_active_layer()->item_id;
		}
		DO("flis_active_layer %d", item[1]);
		commands(own);
		if (*own)
			cr_assert_eq(undo_display_data(UNDO), 0);
		gchar *was[3], *is[3];
		for (int i = 0; i < 3; i++)
			was[i] = content(item[i]);
		g_string_truncate(said, 0);
		failed = FALSE;
		seen_so_far = 0;
		fail_at = at;
		fail_size = size;
		undo_display_data(UNDO);
		fail_size = 0;
		const gboolean undone = redos() > 0 + (*own != 0);
		for (int i = 0; i < 3; i++)
			is[i] = content(item[i]);
		if (!undone) {
			for (int i = 1; i < 3; i++)
				cr_expect_str_eq(is[i], was[i], "failure %d: not undone, but duplicate %d changes", at, i);
		} else {
			cr_assert_str_neq(is[0], was[0]);
			for (int i = 1; i < 3; i++) {
				const gboolean linked = nde_duplicate_linked_to(item[i]) == item[i - 1];
				const char *name = flis_layer_get_by_id(item[i])->layer_name;
				if (linked) {
					cr_expect_str_eq(is[i], is[i - 1], "failure %d: duplicate %d is %s, its source %s", at, i, is[i], is[i - 1]);
					followed++;
				} else {
					gchar *quoted = g_strdup_printf("'%s' could not follow", name);
					cr_expect_str_eq(is[i], was[i], "failure %d: duplicate %d is %s, it was %s", at, i, is[i], was[i]);
					cr_expect(strstr(said->str, quoted), "failure %d: %s", at, said->str);
					g_free(quoted);
					stayed[i]++;
				}
			}
			/* redo gives all as it was, and the history agrees */
			for (int k = 0; k < 2; k++) {
				for (int i = 0; i < 3; i++) {
					DO("flis_active_layer %d", item[i]);
					cr_expect_eq(do_and_wait("flis_replay_check"), 0, "failure %d, layer %d: %s", at, i, said->str);
				}
				if (k)
					break;
				cr_expect_eq(undo_display_data(REDO), 0);
				for (int i = 0; i < 3; i++) {
					gchar *now = content(item[i]);
					cr_expect_str_eq(now, was[i], "failure %d: layer %d after redo is %s, it was %s", at, i, now, was[i]);
					g_free(now);
				}
				if (*own)
					cr_expect_eq(undo_display_data(REDO), 0);
			}
		}
		for (int i = 0; i < 3; i++) {
			g_free(was[i]);
			g_free(is[i]);
		}
		if (!failed)
			break;
	}
	cr_expect_gt(followed, 0);
	cr_expect_gt(stayed[1], 0, "no failure reached the first duplicate");
	if (size != WRITES)	/* it has no steps: nothing of it is stored */
		cr_expect_gt(stayed[2], 0, "no failure reached the second duplicate");
}

Test(flis_duplicate_no_space, pixels) { no_space("fmul 0.5", "", PIXELS); }
Test(flis_duplicate_no_space, pixels_with_own_steps) { no_space("fmul 0.5", "fmul 0.9", PIXELS); }
Test(flis_duplicate_no_space, pixels_with_masks) {
	no_space("mask_from_channel -channel=0; mask_from_channel -channel=0 -layermask=Nebula; mirrorx", "", PIXELS);
}
Test(flis_duplicate_no_space, processing_mask) { no_space("mask_from_channel -channel=0; mirrorx", "", MASK); }
Test(flis_duplicate_no_space, layer_mask) { no_space("mask_from_channel -channel=0 -layermask=Nebula; mirrorx", "", MASK); }
/* The undo entry of an operation on all layers is not in the snapshot store: the
 * new start of the duplicate has to be written */
Test(flis_duplicate_no_space, swap_folder) { no_space("fmul 0.5; flis_crop 5 4 30 20", "fmul 0.9", WRITES); }

/* The duplicate has a step that is not undone: a job replays it on the new start.
 * If the job fails, nothing of any duplicate has changed. */
static void no_space_for_the_job(const char *steps, size_t size) {
	if (!CAN_FAIL)
		cr_skip_test("no allocations that fail");
	gchar *wanted[3] = { NULL };
	int stayed = 0, followed = 0;
	for (int at = -1; ; at++) {	/* -1: without a failure */
		cr_assert_lt(at, 100);
		if (com.uniq && single_image_is_loaded())
			DO("close");
		commands("load below.fit; flis_promote -name=Below; flis_addlayer a.fit -name=Nebula");
		commands(steps);
		item[0] = flis_active_layer()->item_id;
		for (int i = 1; i < 3; i++) {
			DO("flis_duplicate %d -linked", item[i - 1]);
			item[i] = flis_active_layer()->item_id;
			com.script = TRUE;	/* no undo entry */
			DO("fmul 0.9");
			com.script = FALSE;
		}
		DO("flis_active_layer %d", item[0]);
		gchar *was[3];
		for (int i = 0; i < 3; i++)
			was[i] = content(item[i]);
		g_string_truncate(said, 0);
		failed = FALSE;
		seen_so_far = 0;
		fail_at = at;
		fail_size = at < 0 ? 0 : size;
		undo_display_data(UNDO);
		fail_size = 0;
		const gboolean undone = redos() > 0;
		for (int i = 0; i < 3; i++) {
			gchar *is = content(item[i]);
			if (at < 0)
				wanted[i] = g_strdup(is);
			else if (i && undone && nde_duplicate_linked_to(item[1])) {
				cr_expect_str_eq(is, wanted[i], "failure %d: layer %d is %s instead of %s", at, i, is, wanted[i]);
				followed++;
			} else if (i || !undone) {
				cr_expect_str_eq(is, was[i], "failure %d: layer %d is %s, it was %s", at, i, is, was[i]);
				cr_expect(!i || nde_duplicate_linked_to(item[2]) == item[1], "failure %d: the second link is still true", at);
				stayed += i && undone;
			}
			g_free(is);
		}
		if (at >= 0 && undone && !nde_duplicate_linked_to(item[1]))
			cr_expect(strstr(said->str, "could not follow"), "failure %d: %s", at, said->str);
		for (int i = 1; i < 3; i++) {
			DO("flis_active_layer %d", item[i]);
			cr_expect_eq(do_and_wait("flis_replay_check"), 0, "failure %d, layer %d: %s", at, i, said->str);
		}
		for (int i = 0; i < 3; i++)
			g_free(was[i]);
		if (at >= 0 && !failed)
			break;
	}
	cr_expect_gt(followed, 0);
	cr_expect_gt(stayed, 0, "no failure reached the job");
}
Test(flis_duplicate_no_space, job_pixels) { no_space_for_the_job("fmul 0.5", PIXELS); }
