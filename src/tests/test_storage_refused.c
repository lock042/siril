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
 * test_storage_refused — a state that the history or undo needs cannot be
 * stored, because the swap folder is full: the operation is not carried out.
 *
 * Decision of the maintainer (answer 3): "if the state save fails because the
 * disk is full then the operation should never be carried out.  Thus it should
 * always be possible to save the current image with its history, as long as
 * there is sufficient space on the image-saving disk."  So, for every
 * operation and wherever the lack of space strikes:
 *  - either it is refused: an error that gives the reason, and the image, all
 *    layers, masks, the history, undo and redo are what they were;
 *  - or it is done, exactly as with enough space (it needed nothing, or the
 *    program found the space after all);
 *  - and then the document can be saved with its history, and what is in the
 *    file is what was open.
 * The same in a script, which has no undo but a history.
 */

#include <errno.h>
#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/nde/nde_snapstore.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) { session_begin(FALSE); }
TestSuite(storage_refused, .init = setup, .fini = session_end, .timeout = 120);

#define FOR_GOOD 1000000
static const guint failures[] = { 1, 2, 3, FOR_GOOD };	/* so many writes find no space, then there is some again */

enum { PLAIN = 1, LAYERED = 2, BOTH = 3 };

/* A step whose result is stored, because it cannot be calculated again.  With
 * @only_result the space runs out while it works: its start could be stored. */
static gboolean only_result;
static guint result_failures;
static int opaque_hook(struct generic_img_args *args, fits *fit, int threads) {
	for (size_t i = 0; i < fit->rx * fit->ry * fit->naxes[2]; i++)
		fit->fdata[i] = 1.f - fit->fdata[i] * fit->fdata[i];
	if (only_result)
		nde_swap_inject_write_failure_for_tests(ENOSPC, result_failures);
	return 0;
}
static const op_descriptor op_opaque = { .id = "test.opaque", .version = 1, .image_hook = opaque_hook, .description = "Opaque step of the test" };

static int opaque_step(void) {
	g_string_truncate(said, 0);
	struct generic_img_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->op = &op_opaque;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	cr_assert(start_in_new_thread(generic_image_worker, args), "setup: the step does not start");
	int r = GPOINTER_TO_INT(waiting_for_thread());
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
	return r;
}

static int act(const char *what) {
	return !strcmp(what, "opaque") ? opaque_step() : do_and_wait(what);
}

/* a.fit, as plain image or as layer below b.fit, which is active */
static void open_document(int kind, const char *before) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	DO("load a.fit");
	if (kind == LAYERED) {
		DO("flis_promote -name=A");
		DO("flis_addlayer b.fit -name=B");
	}
	gchar **l = g_strsplit(before ? before : "", ";", -1);
	for (int i = 0; l[i]; i++)
		if (!strcmp(l[i], "undo"))
			cr_assert_eq(undo_display_data(UNDO), 0, "setup: undo");
		else if (*l[i])
			DO("%s", l[i]);
	g_strfreev(l);
}

static gboolean gives_the_reason(void) {
	gchar *t = g_ascii_strdown(said->str, -1);
	gboolean r = strstr(t, "space") || strstr(t, "swap") || strstr(t, "disk is full");
	g_free(t);
	return r;
}

/* What must hold after the operation: @r its result, @before and @done all of
 * the document without it and after it with enough space */
static void judge(const char *title, int r, const char *before, const char *done) {
	gchar *now = everything();
	const gboolean refused = r || !strcmp(now, before);	/* some commands give no result outside of a script */
	if (refused) {
		cr_expect_str_eq(now, before, "%s: refused, but not all is as before.\nbefore:\n%snow:\n%s", title, before, now);
		cr_expect(gives_the_reason(), "%s: refused without the reason: %s", title, said->str);
	} else
		cr_expect_str_eq(now, done, "%s: done, but not as with enough space.\nexpected:\n%snow:\n%s", title, done, now);
	g_free(now);
	gchar *steps = steps_text(FALSE);	/* a plain image gets the number of a layer in the file */
	g_unlink("doc.fit");
	int saved = do_and_wait("save doc -flis");
	cr_expect_eq(saved, 0, "%s: %s, and now the image cannot be saved with its history: %s", title, refused ? "refused" : "carried out", said->str);
	if (!saved) {
		DO("close");
		DO("load doc.fit");
		gchar *in_file = steps_text(FALSE);
		cr_expect_str_eq(in_file, steps, "%s: the file has other steps.\nopen:\n%sfile:\n%s", title, steps, in_file);
		g_free(in_file);
	}
	g_free(steps);
}

/* @before: commands with enough space, separated by ";", "undo" is undo.
 * @what is the operation with too little space, @docs the documents. */
static void lacks_space(const char *before, const char *what, int docs) {
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	write_start_image("c.fit", 2, 3);
	write_start_image("m.fit", 3, 1);
	for (int script = 0; script < 2; script++)
		for (int kind = PLAIN; kind <= LAYERED; kind++) {
			if (!(docs & kind) || (script && before && strstr(before, "undo")))
				continue;
			com.script = script;
			only_result = FALSE;
			open_document(kind, before);
			gchar *old = everything();
			int r = act(what);
			cr_assert_eq(r, 0, "setup: \"%s\" does not work with enough space (%d): %s", what, r, said->str);
			gchar *done = everything();
			cr_assert_str_neq(old, done, "setup: \"%s\" changes nothing", what);
			for (int late = 0; late <= !strcmp(what, "opaque"); late++)
				for (int i = 0; i < G_N_ELEMENTS(failures); i++) {
					only_result = FALSE;
					open_document(kind, before);
					gchar *before_it = everything();
					cr_assert_str_eq(before_it, old, "setup: another document");
					gchar *title = g_strdup_printf("%s, %s%s%s, %s%d writes without space%s", what, kind == PLAIN ? "plain image" : "layered image",
							before ? " after " : "", before ? before : "", script ? "in a script, " : "", failures[i], late ? " for the result" : "");
					only_result = late;
					result_failures = failures[i];
					if (!late)
						nde_swap_inject_write_failure_for_tests(ENOSPC, failures[i]);
					r = act(what);
					nde_swap_inject_write_failure_for_tests(0, 0);
					judge(title, r, before_it, done);
					g_free(before_it);
					g_free(title);
				}
			g_free(old);
			g_free(done);
		}
}

#define OPERATION(name, before, what, docs) Test(storage_refused, name) { lacks_space(before, what, docs); }
#define WITH_REDO "fmul 0.9;fmul 0.8;undo"	/* there is something to undo and to redo */
#define MASK "fmul 0.9;mask_from_lum"

OPERATION(first_multiplication, NULL, "fmul 0.5", BOTH)
OPERATION(second_multiplication, "fmul 0.9", "fmul 0.5", BOTH)
OPERATION(multiplication_with_a_redo, WITH_REDO, "fmul 0.5", BOTH)
OPERATION(blur_with_a_redo, WITH_REDO, "gauss 1.5", BOTH)
OPERATION(mirror_with_a_redo, WITH_REDO, "mirrorx", BOTH)
OPERATION(first_mirror, NULL, "mirrorx", BOTH)
OPERATION(crop_with_a_redo, WITH_REDO, "crop 4 3 30 20", BOTH)
OPERATION(first_crop, NULL, "crop 4 3 30 20", BOTH)
OPERATION(first_stretch, NULL, "asinh 5", BOTH)
OPERATION(first_operation_with_a_mask, "mask_from_lum", "fmul 0.5 -mask", BOTH)
OPERATION(operation_with_a_mask, MASK, "fmul 0.5 -mask", BOTH)
OPERATION(second_operation_with_the_mask, MASK ";fmul 0.7 -mask", "fmul 0.5 -mask", BOTH)
OPERATION(first_opaque_step, NULL, "opaque", BOTH)
OPERATION(opaque_step_with_a_redo, WITH_REDO, "opaque", BOTH)
OPERATION(layer_mask_from_luminance, "fmul 0.9", "mask_from_lum -layermask=B", LAYERED)
OPERATION(layer_mask_from_a_file, "fmul 0.9", "flis_setmask B m.fit", LAYERED)
OPERATION(layer_mask_removed, "mask_from_lum -layermask=B", "flis_clearmask B", LAYERED)
OPERATION(a_layer_is_added, "fmul 0.9", "flis_addlayer c.fit -name=C", LAYERED)
OPERATION(a_layer_is_duplicated, "fmul 0.9", "flis_duplicate B", LAYERED)
OPERATION(merge_down, NULL, "flis_mergedown B", LAYERED)
OPERATION(merge_down_after_steps, "fmul 0.9", "flis_mergedown B", LAYERED)
OPERATION(merge_down_with_a_mask, "mask_from_lum -layermask=B", "flis_mergedown B", LAYERED)
OPERATION(flatten, NULL, "flis_flatten", LAYERED)
OPERATION(flatten_with_a_mask, "mask_from_lum -layermask=B", "flis_flatten", LAYERED)
OPERATION(crop_of_all_layers, "fmul 0.9", "flis_crop 4 3 30 20", LAYERED)
OPERATION(turn_of_all_layers, NULL, "flis_canvas_rotate 90 -layers", LAYERED)

/* What needs no storage is not refused */
Test(storage_refused, control_opacity) {
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
	open_document(LAYERED, "fmul 0.9");
	nde_swap_inject_write_failure_for_tests(ENOSPC, FOR_GOOD);
	int r = do_and_wait("flis_setopacity B 0.5");
	nde_swap_inject_write_failure_for_tests(0, 0);
	cr_expect_eq(r, 0, "%s", said->str);
	cr_expect_float_eq(flis_active_layer()->opacity, 0.5, 1e-6);
	DO("save doc -flis");
}

/* When there is space again, the same operation works, and undo as well */
Test(storage_refused, control_space_again) {
	write_start_image("a.fit", 0, 3);
	open_document(PLAIN, "fmul 0.9");
	gchar *old = document_text();
	nde_swap_inject_write_failure_for_tests(ENOSPC, 1);
	nde_swap_inject_write_failure_for_tests(0, 0);
	DO("fmul 0.5");
	cr_expect_eq(undo_display_data(UNDO), 0);
	gchar *now = document_text();
	cr_expect_str_eq(old, now);
	g_free(old);
	g_free(now);
}
