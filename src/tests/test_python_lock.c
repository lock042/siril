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
 * test_python_lock - what a script gets when it takes image_lock().
 *
 * The expectations are the comments in processing_thread.h and the docstring
 * of SirilInterface.image_lock(): the lock is exclusive, it waits for a running
 * job, the user interface is refused and not blocked, other threads wait, and
 * everything works again after the release.  These hold today and must still
 * hold when more actions of the user are refused under the lock.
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

TestSuite(python_lock, .init = lock_init, .fini = lock_fini, .timeout = 10);

static gpointer count(gpointer p) {
	g_atomic_int_inc((gint *)p);
	return GINT_TO_POINTER(0);
}

struct slow { gint started, go, ended; };
static gpointer slow_job(gpointer p) {
	struct slow *s = p;
	g_atomic_int_set(&s->started, 1);
	while (!g_atomic_int_get(&s->go))
		g_usleep(1000);
	g_atomic_int_set(&s->ended, 1);
	return GINT_TO_POINTER(0);
}

struct caller { gint ran; gint returned; gboolean accepted; ProcessingFunc job; gpointer data; };
static gpointer submit(gpointer p) {
	struct caller *c = p;
	c->accepted = start_in_new_thread(c->job, c->data);
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

struct claimer { gint result, returned, ended_before; struct slow *slow; };
static gpointer claim(gpointer p) {
	struct claimer *c = p;
	c->result = claim_thread_for_python();
	if (c->slow)
		c->ended_before = g_atomic_int_get(&c->slow->ended);
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

static gboolean becomes(gint *flag) {
	for (int i = 0; i < 5000 && !g_atomic_int_get(flag); i++)
		g_usleep(1000);
	return g_atomic_int_get(flag) != 0;
}

Test(python_lock, is_exclusive_and_ends_with_the_release) {
	cr_assert_eq(claim_thread_for_python(), 0);
	cr_expect(processing_is_reserved_for_python());

	struct claimer other = { .result = -1 };
	g_thread_join(g_thread_new("other", claim, &other));
	cr_expect_neq(other.result, 0, "a second script gets the lock too");
	cr_expect(processing_is_reserved_for_python(), "the refused attempt ended the lock of the first script");

	python_releases_thread();
	cr_expect(!processing_is_reserved_for_python());
	g_thread_join(g_thread_new("other", claim, &other));
	cr_expect_eq(other.result, 0, "the lock cannot be taken after the release");
	python_releases_thread();
}

Test(python_lock, user_interface_is_refused_and_not_blocked) {
	cr_assert(g_main_context_acquire(g_main_context_default()));   /* this thread is the user interface */
	gint ran = 0;
	cr_assert_eq(claim_thread_for_python(), 0);
	cr_expect(!start_in_new_thread(count, &ran), "the job was accepted under the lock");
	cr_expect(!processing_is_job_active(), "the refused job is still counted as running");
	python_releases_thread();
	g_usleep(100000);
	cr_expect_eq(ran, 0, "the refused job was run after the release");

	cr_expect(start_in_new_thread(count, &ran), "refused after the release");
	cr_expect(becomes(&ran), "the job after the release does not run");
	g_main_context_release(g_main_context_default());
}

Test(python_lock, command_of_another_script_waits_for_the_release) {
	struct caller c = { .job = count };
	c.data = &c.ran;
	cr_assert_eq(claim_thread_for_python(), 0);
	GThread *t = g_thread_new("other", submit, &c);
	g_usleep(200000);
	cr_expect_eq(g_atomic_int_get(&c.ran), 0, "the job ran under the lock");
	cr_expect_eq(g_atomic_int_get(&c.returned), 0, "the caller did not wait");
	python_releases_thread();
	cr_expect(becomes(&c.ran), "the job does not run after the release");
	g_thread_join(t);
	cr_expect(c.accepted);
}

Test(python_lock, waits_for_the_running_job) {
	struct slow slow = { 0 };
	struct caller c = { .job = slow_job, .data = &slow };
	struct claimer script = { .result = -1, .slow = &slow };
	GThread *t = g_thread_new("job", submit, &c);
	cr_assert(becomes(&slow.started));
	GThread *u = g_thread_new("script", claim, &script);
	g_usleep(200000);
	cr_expect_eq(g_atomic_int_get(&script.returned), 0, "the lock was given while a job was running");
	g_atomic_int_set(&slow.go, 1);
	g_thread_join(t);
	g_thread_join(u);
	cr_expect_eq(script.result, 0);
	cr_expect(script.ended_before, "the lock was given before the job had ended");
	python_releases_thread();
}
