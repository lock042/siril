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
 * test_merge_while_busy — merging by command while something else has the
 * layers.
 *
 * Decision of the maintainer (answer 65): "it probably shouldn't be possible to
 * action a layer merge while they are still busy".  So flis_mergedown,
 * flis_mergegroup and flis_flatten, given while an operation runs, are refused at once, say why,
 * and nothing is changed; the operation that runs is not disturbed, and
 * afterwards the same command works.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/op_descriptor.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 1);
	write_start_image("b.fit", 1, 1);
	write_start_image("c.fit", 2, 1);
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	DO("flis_addlayer c.fit -name=C");
	DO("flis_addgroup -name=G");
	DO("flis_setgroup B G");
	DO("flis_setgroup C G");
	DO("flis_active_layer A");
}
TestSuite(merge_while_busy, .init = setup, .fini = session_end, .timeout = 30);

/* An operation that lasts as long as the test wants */
static gint begun, may_end;
static int slow_hook(struct generic_img_args *args, fits *fit, int threads) {
	g_atomic_int_set(&begun, 1);
	for (int i = 0; i < 100000 && !g_atomic_int_get(&may_end); i++)
		g_usleep(100);
	for (size_t i = 0; i < fit->rx * fit->ry; i++)
		fit->fdata[i] *= 0.5f;
	return 0;
}
static const op_descriptor op_slow = { .id = "test.slow", .version = 1, .image_hook = slow_hook, .description = "Slow step of the test" };

static gboolean start_slow_step(void) {
	struct generic_img_args *args = calloc(1, sizeof(*args));
	args->fit = gfit;
	args->op = &op_slow;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	gboolean r = start_in_new_thread(generic_image_worker, args);
	while (r && !g_atomic_int_get(&begun))
		g_usleep(100);
	return r;
}

static void end_slow_step(void) {
	g_atomic_int_set(&may_end, 1);
	waiting_for_thread();
	while (processing_is_job_active())
		g_usleep(300);
	run_idles();
}

static gpointer let_it_end(gpointer unused) {
	g_usleep(3 * G_USEC_PER_SEC);
	g_atomic_int_set(&may_end, 1);
	return NULL;
}

static void refused_while_busy(const char *line, guint left) {
	gchar *steps = history_text();
	const guint n = g_slist_length(com.uniq->layers);
	cr_assert(start_slow_step());
	/* if the command waits for the operation, it ends after 3 s */
	GThread *t = g_thread_new("end", let_it_end, NULL);
	g_string_truncate(said, 0);
	const gint64 begin = g_get_monotonic_time();
	const int r = processcommand(line, TRUE);
	const double seconds = (g_get_monotonic_time() - begin) / 1e6;
	const gboolean still = !g_atomic_int_get(&may_end);
	cr_expect_neq(r, CMD_OK, "\"%s\" is accepted while an operation runs", line);
	cr_expect(still, "\"%s\" waits for the operation, %.1f s, instead of being refused at once", line, seconds);
	cr_expect_gt(said->len, strlen("Running command: \n") + strlen(line), "\"%s\" is refused without a reason: %s", line, said->str);
	cr_expect_eq(g_slist_length(com.uniq->layers), n, "\"%s\" has merged while an operation runs", line);
	gchar *now = history_text();
	if (still)
		cr_expect_str_eq(now, steps, "the history has changed");
	g_free(now);
	end_slow_step();
	g_thread_join(t);
	cr_expect_float_eq(flis_layer_get_by_id(1)->fit->fdata[7], start_value(0, 0, 7) * 0.5f, 1e-6, "the operation that ran is lost");
	cr_expect_eq(g_slist_length(com.uniq->layers), n);
	DO("%s", line);
	cr_expect_eq(g_slist_length(com.uniq->layers), left, "afterwards it does not work");
	g_free(steps);
}

Test(merge_while_busy, merge_down) { refused_while_busy("flis_mergedown C", 2); }
Test(merge_while_busy, merge_group) { refused_while_busy("flis_mergegroup G", 2); }
Test(merge_while_busy, flatten) { refused_while_busy("flis_flatten", 1); }	/* a merge of all layers */

Test(merge_while_busy, control_nothing_runs) {
	DO("flis_mergedown C");
	cr_expect_eq(g_slist_length(com.uniq->layers), 2);
}
