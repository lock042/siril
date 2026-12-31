/*
 * This file is part of Siril, an astronomy image processor.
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
 *
 * The commands of scripts while a script holds image_lock(): its own are refused,
 * those of another one wait, and return when that one ends.  Written after the code.
 */

#include <criterion/criterion.h>
#include <glib.h>

#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static void lock_init(void) {
	flis_test_init_com();
	com.headless = TRUE;          /* clean worker join at shutdown */
	processing_system_init();
}

static void lock_fini(void) {
	processing_system_shutdown();
	flis_test_cleanup_com();
}

TestSuite(python_lock_scripts, .init = lock_init, .fini = lock_fini, .timeout = 10);

static gpointer count(gpointer p) {
	g_atomic_int_inc((gint *)p);
	return GINT_TO_POINTER(0);
}

static int one, two;	/* their addresses stand for two scripts */

struct command { gpointer script; gboolean without_job; gint ran, returned; gboolean accepted, own_lock; };

static gpointer run_command(gpointer p) {
	struct command *c = p;
	processing_mark_python_comm_thread_of(c->script);
	c->accepted = c->without_job ? processing_wait_for_other_script() : start_in_new_thread(count, &c->ran);
	c->own_lock = processing_take_own_lock_refusal();
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

static void lock_as(gpointer script) {
	processing_mark_python_comm_thread_of(script);
	cr_assert_eq(claim_thread_for_python(), 0);
}

Test(python_lock_scripts, a_command_under_the_own_lock_is_refused_at_once) {
	lock_as(&one);
	struct command c = { .script = &one };
	g_thread_join(g_thread_new("one", run_command, &c));
	cr_expect(!c.accepted);
	cr_expect(c.own_lock, "the caller cannot tell why it was refused");
	cr_expect(!processing_is_job_active(), "the refused job is still counted as running");
	cr_expect(!processing_take_own_lock_refusal(), "the refusal belongs to another thread");
	python_releases_thread();
	g_usleep(50000);
	cr_expect_eq(c.ran, 0, "the refused job was run after the release");
}

Test(python_lock_scripts, a_waiting_script_that_ends_does_not_stay_stuck) {
	for (int without_job = 0; without_job < 2; without_job++) {
		lock_as(&one);
		struct command c = { .script = &two, .without_job = without_job };
		GThread *t = g_thread_new("two", run_command, &c);
		g_usleep(100000);
		cr_expect(!g_atomic_int_get(&c.returned), "it did not wait");
		processing_script_has_ended(&two, FALSE);
		g_thread_join(t);
		processing_script_has_ended(&two, TRUE);
		cr_expect(!c.accepted);
		cr_expect(!c.own_lock);
		cr_expect(processing_is_reserved_for_python(), "the lock of the other script ended");
		cr_expect(!processing_is_job_active());
		python_releases_thread();
		g_usleep(50000);
		cr_expect_eq(c.ran, 0, "the command of a script that has ended was run");

		/* a later script with the same address is not the one that ended */
		struct command d = { .script = &two, .without_job = without_job };
		g_thread_join(g_thread_new("two", run_command, &d));
		cr_expect(d.accepted);
	}
}

Test(python_lock_scripts, a_command_without_a_job_waits_for_the_release) {
	lock_as(&one);
	struct command c = { .script = &two, .without_job = TRUE };
	GThread *t = g_thread_new("two", run_command, &c);
	g_usleep(100000);
	cr_expect(!g_atomic_int_get(&c.returned), "it did not wait");
	python_releases_thread();
	g_thread_join(t);
	cr_expect(c.accepted);
}

/* Written after the fix of finding A1 of the second audit, as the next three */

static gpointer image_command(gpointer p) {
	struct command *c = p;
	processing_mark_python_comm_thread_of(c->script);
	c->accepted = processing_image_command_begin();
	g_atomic_int_inc(&c->ran);
	while (c->accepted && g_atomic_int_get(&c->ran) == 1)	/* until the test lets it end */
		g_usleep(1000);
	processing_image_command_end();
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

/* A script that a command of another one has started, inside its lock: the first waits
 * for the end of the second, so the second must not wait for the first */
Test(python_lock_scripts, a_child_does_not_wait_for_its_parent) {
	lock_as(&one);
	processing_set_waiting_script(&one);
	processing_script_has_started(&two);
	processing_set_waiting_script(NULL);
	struct command c = { .script = &two, .without_job = TRUE }, d = { .script = &two };
	g_thread_join(g_thread_new("two", run_command, &c));
	cr_expect(c.accepted);
	g_thread_join(g_thread_new("two", run_command, &d));
	cr_expect(!d.accepted, "a job was started while the parent holds the thread");
	cr_expect(d.own_lock, "the caller cannot tell why it was refused");
	processing_script_has_ended(&two, FALSE);
	processing_script_has_ended(&two, TRUE);

	/* a later script with the same address is no child */
	struct command e = { .script = &two, .without_job = TRUE };
	GThread *t = g_thread_new("two", run_command, &e);
	g_usleep(100000);
	cr_expect(!g_atomic_int_get(&e.returned), "it did not wait");
	python_releases_thread();
	g_thread_join(t);
	cr_expect(e.accepted);
}

static gpointer claim(gpointer p) {
	processing_mark_python_comm_thread_of(&one);
	cr_expect_eq(claim_thread_for_python(), 0);
	g_atomic_int_set((gint *)p, 1);
	return NULL;
}

Test(python_lock_scripts, a_lock_waits_for_the_end_of_a_command) {
	struct command c = { .script = &two };
	gint claimed = 0;
	GThread *t = g_thread_new("two", image_command, &c);
	while (!g_atomic_int_get(&c.ran))
		g_usleep(1000);
	GThread *u = g_thread_new("one", claim, &claimed);
	g_usleep(100000);
	cr_expect(!g_atomic_int_get(&claimed), "the image was claimed while a command works on it");
	g_atomic_int_inc(&c.ran);
	g_thread_join(t);
	g_thread_join(u);
	cr_expect(claimed);
	python_releases_thread();
}

Test(python_lock_scripts, waiting_commands_take_turns) {
	static int three;
	struct command c[] = { { .script = &two }, { .script = &three } };
	GThread *t[2];
	lock_as(&one);
	for (int i = 0; i < 2; i++)
		t[i] = g_thread_new("command", image_command, &c[i]);
	g_usleep(100000);
	cr_expect_eq(c[0].ran + c[1].ran, 0, "they did not wait");
	python_releases_thread();
	g_usleep(100000);
	cr_expect_eq(g_atomic_int_get(&c[0].ran) + g_atomic_int_get(&c[1].ran), 1, "not one after the other");
	int first = g_atomic_int_get(&c[0].ran) ? 0 : 1;
	g_atomic_int_inc(&c[first].ran);
	g_thread_join(t[first]);
	g_usleep(100000);
	cr_expect_eq(g_atomic_int_get(&c[!first].ran), 1, "the second does not get its turn");
	g_atomic_int_inc(&c[!first].ran);
	g_thread_join(t[!first]);
}
