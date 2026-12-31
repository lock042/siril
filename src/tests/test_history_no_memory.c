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
 * Undo, edits of the history and mask commands without memory, or without space
 * in the swap folder; undo of states that cannot be read; and memory that is not
 * given back.
 *
 * Expectation: each allocation of the size of an image or a mask fails in turn.
 * Then everything has happened, or nothing, and the result of the call says
 * which of the two; an edit or a command that did not happen says why.  After a
 * failure the same can be done again, when there is memory.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include <errno.h>
#include <malloc.h>
#include <sys/stat.h>
#include <unistd.h>
#include <sys/syscall.h>
#include "core/nde/nde_swapdir.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static gboolean no_space, armed, failed;
static int fail_at, seen_so_far;
static gboolean any_size;	/* not only these of an image or a mask: all that the program itself wants */
#if defined(__GLIBC__) && !defined(__SANITIZE_ADDRESS__)
#define CAN_FAIL 1
extern void *__libc_malloc(size_t), *__libc_calloc(size_t, size_t), *__libc_realloc(void *, size_t);
/* an image, with one or three channels, or a mask, with 8, 16 or 32 bits */
extern char __executable_start, etext;
static gboolean fails(size_t size, const void *caller) {
	const size_t n = SW * SH;
	if (!armed || (any_size ? size < n || (const char *)caller < &__executable_start || (const char *)caller > &etext
				: size != n && size != 2 * n && size != 4 * n && size != 12 * n) || g_atomic_int_add(&seen_so_far, 1) != fail_at)
		return FALSE;
	failed = TRUE;
	return TRUE;
}
void *malloc(size_t size) { return fails(size, __builtin_return_address(0)) ? NULL : __libc_malloc(size); }
void *realloc(void *p, size_t size) { return fails(size, __builtin_return_address(0)) ? NULL : __libc_realloc(p, size); }
void *calloc(size_t n, size_t each) { return fails(n * each, __builtin_return_address(0)) ? NULL : __libc_calloc(n, each); }
ssize_t write(int fd, const void *p, size_t n) {
	if (fd > 2 && no_space) {
		errno = ENOSPC;
		return -1;
	}
	return syscall(SYS_write, fd, p, n);
}
#else
#define CAN_FAIL 0
#endif

static void setup(void) {
	if (!CAN_FAIL)
		cr_skip_test("allocations cannot fail here");
	session_begin(FALSE);
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	write_start_image("mono.fit", 3, 1);
	write_start_image("mono2.fit", 2, 1);
	write_start_image("mono3.fit", 1, 1);
}
TestSuite(history_no_memory, .init = setup, .fini = session_end, .timeout = 60);

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		if (*g_strstrip(l[i]))
			DO("%s", l[i]);
	g_strfreev(l);
}

/* "undo", "redo", a command, or "amend" and "delete" of the first step @op.
 * TRUE: it says that it was carried out */
static gboolean act(const char *what, const char *op) {
	int r;
	gboolean done;
	gchar *line = NULL;
	if (!strcmp(what, "amend"))
		line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.5", step_of(op, 0, 1));
	else if (!strcmp(what, "delete"))
		line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, step_of(op, 0, 1));
	g_string_truncate(said, 0);
	failed = FALSE;
	seen_so_far = 0;
	armed = fail_at >= 0;
	if (!strcmp(what, "undo") || !strcmp(what, "redo")) {
		r = undo_display_data(what[0] == 'u' ? UNDO : REDO);
		waiting_for_thread();
		done = !r;
	} else {	/* the job of a command goes on when the command has returned, so what it said counts, too */
		r = do_and_wait(line ? line : what);
		gchar *low = g_ascii_strdown(said->str, -1);
		done = !r && !strstr(low, "failed") && !strstr(low, "could not") && !strstr(low, "not enough memory");
		g_free(low);
	}
	while (processing_is_reserved_for_replay() || processing_is_job_active())
		g_usleep(300);
	run_idles();
	armed = FALSE;
	g_free(line);
	return done;
}

static void all_or_nothing(const char *before, const char *what, const char *op) {
	fail_at = -1;
	run(before);
	gchar *was = everything();
	cr_assert(act(what, op), "setup: %s fails: %s", what, said->str);
	gchar *wanted = everything();
	int wrong = 0;
	for (fail_at = 0; ; fail_at++) {
		DO("close");
		run(before);
		const gboolean done = act(what, op);
		if (!failed)
			break;
		gchar *now = everything();
		if (strcmp(now, done ? wanted : was)) {
			cr_expect(wrong++ > 2, /* three are enough to read */
					"allocation %d failed, the call says %s, but the document is\n%sinstead of\n%sIt said: %s", fail_at + 1,
					done ? "done" : "not done", now, done ? wanted : was, said->str);
		} else if (!done) {
			/* a command says its name first */
			const char *more = op || strstr(said->str, "Running") ? strchr(said->str, '\n') : said->str;
			cr_expect(more && strlen(more) > 1, "allocation %d failed: nothing was said", fail_at + 1);
			fail_at += 100000;
			const gboolean good = act(what, op);
			fail_at -= 100000;
			g_free(now);
			now = everything();
			cr_expect(good && !strcmp(now, wanted), "allocation %d failed, later there was memory: %s", fail_at + 1, said->str);
		}
		g_free(now);
	}
	printf("%d allocations\n", fail_at);
	cr_expect(fail_at > 0, "setup: no allocation can fail");
	g_free(was);
	g_free(wanted);
}

#define MASKED "load a.fit; flis_promote -name=A; fmul 0.8; mask_from_lum; fmul 0.9 -mask"
Test(history_no_memory, undo_of_a_step_with_a_mask) { all_or_nothing(MASKED, "undo", NULL); }
Test(history_no_memory, undo_of_a_mask_step) { all_or_nothing("load a.fit; flis_promote -name=A; mask_from_lum; mask_invert", "undo", NULL); }
Test(history_no_memory, edit_of_a_step_before_a_mask) { all_or_nothing(MASKED, "amend", "arith.fmul"); }
Test(history_no_memory, merge_with_a_layer_mask_undone) {
	all_or_nothing("load a.fit; flis_promote -name=A; mask_from_lum -layermask=1; flis_addlayer b.fit -name=B; flis_flatten", "delete", "document.flatten");
}
Test(history_no_memory, mask_command) { all_or_nothing("load a.fit; flis_promote -name=A; mask_from_lum", "mask_blur -r=1.5", NULL); }
Test(history_no_memory, mask_command_16_bits) { all_or_nothing("load a.fit; flis_promote -name=A; mask_from_lum -bitdepth=16", "mask_blur -r=1.5", NULL); }

/* K5 (batch 21).  An edit of the history has the right result or is refused, says so, and nothing has changed, whatever it was
 * that could not get its memory: the values that a step works out from the image, its result, or a layer or mask that was made
 * from the image.  A result that is not there must not be taken for one */
static void edit_without_memory(const char *before, const char *edit) {
	any_size = TRUE;
	all_or_nothing(before, edit, "arith.fmul");
	any_size = FALSE;
}
#define EDIT(name, before, edit) Test(history_no_memory, name) { edit_without_memory(before, edit); }
#define ONE "load a.fit; flis_promote -name=A; fmul 0.8; "
EDIT(edit_before_an_autostretch, ONE "autostretch", "amend")
EDIT(deletion_before_an_autostretch, ONE "autostretch", "delete")
/* a border without values: the others are copied first */
EDIT(deletion_before_an_autostretch_of_a_rotated_image, ONE "rotate 7 -nocrop; autostretch", "delete")
EDIT(deletion_before_a_banding_reduction, ONE "fixbanding 1 1", "delete")
EDIT(deletion_before_a_denoising, ONE "denoise", "delete")
EDIT(deletion_before_a_linear_match, ONE "linear_match b.fit 0.1 0.9", "delete")
EDIT(deletion_before_a_mask_with_autostretch, ONE "mask_from_lum -autostretch", "delete")
EDIT(control_deletion_before_a_filter, ONE "unsharp 1 1", "delete")
EDIT(control_deletion_before_a_ghs_stretch, ONE "autoghs 0 1", "delete")
EDIT(control_deletion_before_a_rotation, ONE "rotate 7", "delete")
/* other layers follow */
#define SECOND ONE "flis_addlayer b.fit -name=B; flis_setopacity B 0.5; "
EDIT(edit_before_a_merge_down, SECOND "flis_mergedown B", "amend")
EDIT(deletion_before_a_merge_down, SECOND "flis_mergedown B", "delete")
EDIT(deletion_before_a_flatten, SECOND "flis_flatten", "delete")
EDIT(deletion_before_a_match, "load mono.fit; flis_promote -name=A; fmul 0.8; flis_addlayer mono2.fit -name=B; flis_settint A 1 0.4 0.3; "
	"flis_settint B 0.3 1 0.3; flis_layers_match", "delete")
EDIT(deletion_with_a_linked_duplicate, ONE "flis_duplicate A -linked", "delete")
EDIT(deletion_before_a_layer_mask_from_the_image, ONE "mask_from_lum -layermask=1", "delete")
EDIT(control_edit_with_a_linked_duplicate, ONE "flis_duplicate A -linked", "amend")
EDIT(control_edit_before_a_layer_mask_from_the_image, ONE "mask_from_lum -layermask=1", "amend")

/* ---- no space ------------------------------------------------------------ */

/* An edit that is refused for lack of space leaves a document that can be saved */
Test(history_no_memory, refused_edit_does_not_prevent_saving) {
	run("load mono.fit; flis_promote -name=A; flis_addlayer mono2.fit -name=B");
	no_space = TRUE;
	do_and_wait("flis_addlayer mono3.fit -name=C");
	no_space = FALSE;
	cr_assert_eq(g_slist_length(com.uniq->layers), 3, "setup: %s", said->str);
	run("flis_settint A 1 0.4 0.3; flis_settint B 0.3 1 0.3; flis_settint C 0.3 0.2 1");
	DO("save before -flis");
	DO("flis_layers_match -subset=A,B");
	gchar *was = everything();
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " n=3;"
			"i0_item=1;i0_name=A;i0_tint=1;i0_tr=1;i0_tg=0.4;i0_tb=0.3;i1_item=2;i1_name=B;i1_tint=1;i1_tr=0.3;i1_tg=1;i1_tb=0.3;"
			"i2_item=3;i2_name=C;i2_tint=1;i2_tr=0.3;i2_tg=0.2;i2_tb=1", step_of("flis.layers_match", 0, 1));
	no_space = TRUE;
	const int r = do_and_wait(line);
	no_space = FALSE;
	g_free(line);
	if (r || strstr(said->str, "failed")) {
		gchar *now = everything();
		cr_expect_str_eq(now, was, "refused, but the document is\n%sinstead of\n%s", now, was);
		g_free(now);
	}
	g_free(was);
	was = document_text();
	const int active = flis_active_layer()->item_id;
	cr_expect_eq(do_and_wait("save doc -flis"), 0, "the document cannot be saved: %s", said->str);
	DO("close");
	DO("load doc.fit");
	DO("flis_active_layer %d", active);	/* a file does not say which one it was */
	gchar *now = document_text();
	cr_expect_str_eq(now, was);
	g_free(now);
	g_free(was);
}

/* ---- states that cannot be read ------------------------------------------ */

#define MAX_FD 1024
static gboolean not_ours[MAX_FD];	/* open before the test: the shared memory of Criterion has no name, either */

/* Half of the @nth stored state or mask is cut off.  Most of these files have no
 * name, but they are open; those of steps with several layers have a name and
 * are closed.  FALSE: there are not so many. */
static gboolean shorten(int nth) {
	struct stat st, folder;
	gchar *dir = nde_swapdir_dir(NDE_STORE_FAST);
	cr_assert(dir && !stat(dir, &folder) && !nde_swapdir_two_tiers(), "setup: the swap folder");
	gboolean found = FALSE;
	for (int fd = 0; fd < MAX_FD && !found; fd++)
		if (!not_ours[fd] && !fstat(fd, &st) && S_ISREG(st.st_mode) && st.st_nlink == 0 && st.st_dev == folder.st_dev &&
				st.st_size > SW * SH / 4 && !nth--)
			found = !ftruncate(fd, st.st_size / 2);
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && !found && (name = g_dir_read_name(d))) {
		gchar *path = g_build_filename(dir, name, NULL);
		if (!stat(path, &st) && st.st_size > SW * SH / 4 && !nth--)
			found = !truncate(path, st.st_size / 2);
		g_free(path);
	}
	if (d)
		g_dir_close(d);
	g_free(dir);
	return found;
}

/* everything(), and what is not in it */
static gchar *all_of_it(void) {
	gchar *e = everything();
	GString *s = g_string_new(e);
	g_free(e);
	if (!com.uniq->layers)
		g_string_append_printf(s, "mask active %d, binning %u, type %d\n", gfit->mask_active, gfit->keywords.binning_x, gfit->type);
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const flis_layer_t *y = l->data;
		g_string_append_printf(s, "layer %d: mask %d active %d, layer mask %d active %d, tint %d %g %g %g, binning %u, type %d\n", y->item_id,
				y->fit->mask ? y->pmask_item_id : 0, y->fit->mask ? y->fit->mask_active : 0, y->lmask ? y->lmask_item_id : 0,
				y->lmask ? y->lmask_active : 0, y->has_tint, y->layer_tint.r, y->layer_tint.g, y->layer_tint.b,
				y->fit->keywords.binning_x, y->fit->type);
	}
	return g_string_free(s, FALSE);
}

/* Each stored file in turn is too short.  Then the undo has not happened, and says
 * so; or it did not need this file. */
static void too_short(const char *before, const char *what, gboolean redo) {
	fail_at = -1;
	int wrong = 0, refused = 0, n = 0;
	run(before);
	if (redo)
		cr_assert(act("undo", NULL), "setup: %s", said->str);
	gchar *was = all_of_it();
	cr_assert(act(redo ? "redo" : "undo", NULL), "setup: %s", said->str);
	gchar *wanted = all_of_it();
	cr_assert(strcmp(was, wanted), "setup: nothing is undone");
	for (;; n++) {
		DO("close");
		run(before);
		if (redo)
			cr_assert(act("undo", NULL), "setup: %s", said->str);
		if (!shorten(n))
			break;
		const gboolean done = act(redo ? "redo" : "undo", NULL);
		refused += !done;
		gchar *now = all_of_it();
		if (strcmp(now, done ? wanted : was))
			cr_expect(wrong++ > 2, /* three are enough to read */
					"%s: file %d is too short, the call says %s, but the document is\n%sinstead of\n%sIt said: %s", what, n + 1,
					done ? "done" : "not done", now, done ? wanted : was, said->str);
		g_free(now);
	}
	printf("%s: %d files, %d times refused\n", what, n, refused);
	cr_expect(refused > 0, "%s: a file that is needed is too short, and this is not noticed", what);
	g_free(was);
	g_free(wanted);
}

/* these need no failing allocations */
static void setup_unreadable(void) {
	struct stat st;
	for (int fd = 0; fd < MAX_FD; fd++)
		not_ours[fd] = !fstat(fd, &st);
	session_begin(FALSE);
	write_start_image("a.fit", 0, 3);
	write_start_image("mono.fit", 3, 1);
	write_start_image("mono2.fit", 2, 1);
}
TestSuite(history_unreadable, .init = setup_unreadable, .fini = session_end, .timeout = 60);
#define TOO_SHORT(name, before) \
	Test(history_unreadable, undo_##name) { too_short(before, "undo", FALSE); } \
	Test(history_unreadable, redo_##name) { too_short(before, "redo", TRUE); }
/* read straight into the image */
TOO_SHORT(of_the_same_size, "load a.fit; flis_promote -name=A; fmul 0.8")
TOO_SHORT(of_a_plain_image, "load a.fit; fmul 0.8")
TOO_SHORT(of_the_same_size_with_masks, MASKED "; mask_from_lum -layermask=1; neg -mask")
TOO_SHORT(of_another_size, "load a.fit; flis_promote -name=A; crop 2 3 30 20")
TOO_SHORT(of_another_size_with_masks, MASKED "; mask_from_lum -layermask=1; crop 2 3 30 20")
#define TWO "load mono.fit; flis_promote -name=A; mask_from_lum; flis_settint A 1 0.4 0.3; flis_addlayer mono2.fit -name=B; " \
	"flis_settint B 0.3 1 0.3; mask_from_lum -layermask=1; "
TOO_SHORT(of_several_layers, TWO "flis_layers_match")
TOO_SHORT(of_several_layers_of_another_size, TWO "flis_crop 2 2 30 25")

/* ---- memory that is not given back --------------------------------------- */

static size_t in_use(void) {
	struct mallinfo2 m = mallinfo2();
	return m.uordblks + m.hblkhd;
}

#define ROUNDS 400
/* the lock of an image that is only used once has 56 bytes */
static void grows(const char *lines, double limit) {
	for (int i = 0; i < 20; i++)
		run(lines);
	const size_t before = in_use();
	for (int i = 0; i < ROUNDS; i++)
		run(lines);
	const double each = ((double)in_use() - (double)before) / ROUNDS;
	printf("grows by %.1f bytes each time\n", each);
	cr_expect_lt(each, limit, "%.1f bytes more each time", each);
}
Test(history_no_memory, control_layered_and_plain_images_opened) {
	run("load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; fmul 0.8; save doc -flis; close");
	grows("load a.fit; load doc.fit", 28.);
}
Test(history_no_memory, replays) {
	run("load a.fit; flis_promote -name=A; fmul 0.8");
	grows("flis_replay_check", 28.);
}

/* ---- written after the fixes of batch 21 --------------------------------- */

/* The same for typed commands, and for edits that reach other layers in more than one way */
static void without_memory(const char *before, const char *what, const char *op) {
	any_size = TRUE;
	all_or_nothing(before, what, op);
	any_size = FALSE;
}
#define COMMAND(name, before, line) Test(history_no_memory, name) { without_memory(before, line, NULL); }
#define DELETE(name, before, op) Test(history_no_memory, name) { without_memory(before, "delete", op); }
COMMAND(typed_gauss_with_a_mask, ONE "mask_from_lum", "gauss 2 -mask")
COMMAND(typed_autostretch, ONE, "autostretch")
COMMAND(typed_banding_reduction, ONE, "fixbanding 1 1")
COMMAND(typed_denoising, ONE, "denoise")
COMMAND(typed_quarter_turn_with_layers, SECOND, "flis_canvas_rotate 90 -layers")
COMMAND(typed_rotation_with_layers, SECOND, "flis_canvas_rotate 30 -layers")
#define MATCHED "load mono.fit; flis_promote -name=A; fmul 0.8; flis_addlayer mono2.fit -name=B; flis_settint A 1 0.4 0.3; " \
	"flis_settint B 0.3 1 0.3; flis_layers_match"
DELETE(tint_before_a_match, MATCHED, "layer.set_tint")
DELETE(tint_before_a_match_and_a_merge, MATCHED "; flis_mergedown B", "layer.set_tint")
DELETE(step_before_a_match_and_a_merge, MATCHED "; flis_mergedown B", "arith.fmul")
DELETE(opacity_of_a_flattened_layer, SECOND "flis_flatten", "layer.set_opacity")
DELETE(step_before_two_merges, SECOND "flis_mergedown B; flis_addlayer b.fit -name=C; flis_setopacity C 0.4; flis_mergedown C; unsharp 1 1",
	"arith.fmul")
DELETE(mask_of_a_flattened_layer, "load a.fit; flis_promote -name=A; fmul 0.8; flis_addlayer b.fit -name=B; mask_from_lum -layermask=1; "
	"flis_flatten", "mask.from_luminance")
DELETE(step_before_a_merge_of_the_linked_duplicate, ONE "flis_duplicate A -linked; flis_setopacity A 0.4; flis_flatten", "arith.fmul")

/* Without the last line: an insertion empties the undo list in any case */
static gchar *document(void) {
	gchar *s = everything();
	char *undo = strstr(s, "undo ");
	if (undo)
		*undo = '\0';
	return s;
}

static void insertion_without_memory(const char *before, const char *op) {
	any_size = TRUE;
	fail_at = -1;
	run(before);
	gchar *was = document(), *wanted = NULL;
	int wrong = 0;
	for (int n = -1; ; n++) {
		fail_at = -1;
		DO("close");
		run(before);
		gchar *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT "; fmul 0.9", step_of(op, 0, 1));
		run(line);
		g_free(line);
		fail_at = n;
		const gboolean done = act("flis_editat done", NULL);
		gchar *now = document();
		if (n < 0) {
			wanted = now;
			cr_assert(done && strcmp(was, wanted), "setup: %s", said->str);
			continue;
		}
		const gboolean end = !failed;
		if (!end && strcmp(now, done ? wanted : was))
			cr_expect(wrong++ > 2, "allocation %d failed, the call says %s, but the document is\n%sinstead of\n%sIt said: %s", n + 1,
					done ? "done" : "not done", now, done ? wanted : was, said->str);
		g_free(now);
		if (end)
			break;
	}
	g_free(was);
	g_free(wanted);
	any_size = FALSE;
}
Test(history_no_memory, insertion_before_a_merge_down) { insertion_without_memory(SECOND "flis_mergedown B", "arith.fmul"); }
Test(history_no_memory, insertion_before_a_match) {
	insertion_without_memory("load mono.fit; flis_promote -name=A; flis_addlayer mono2.fit -name=B; fmul 0.8; flis_settint A 1 0.4 0.3; "
			"flis_settint B 0.3 1 0.3; flis_layers_match", "arith.fmul");
}
