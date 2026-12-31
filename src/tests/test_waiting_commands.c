/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://siril.org
 *
 * Siril is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

/*
 * test_waiting_commands — a command waits because another script holds
 * image_lock(), and other commands are given meanwhile (finding A1 of the
 * second audit).
 *
 * Expected: it is done with its own words, or refused if the image has changed
 * so that it can no longer work on it; never done with the words of another
 * command, and no crash.  The pixels are checked by arithmetic.
 * With real scripts and more cases: _audit/fix/acceptance/batch17/t_words.py
 * and t_changed.py.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/processing.h"
#include "io/conversion.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(FALSE);
	g_free(initialize_converters());	/* names without extension */
	write_start_image("a.fit", 0, 1);
	write_start_image("b.fit", 1, 1);
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	DO("flis_active_layer A");
}
TestSuite(waiting_commands, .init = setup, .fini = session_end, .timeout = 20);

static int one, two, three;	/* their addresses stand for three scripts */

struct command { gpointer script; const char *line; gint returned; int result; GThread *thread; };

/* As the thread that answers a Python script does it */
static gpointer python_command(gpointer p) {
	struct command *c = p;
	processing_mark_python_comm_thread_of(c->script);
	processing_set_script_kind(PYTHON_COMMAND);
	c->result = processcommand(c->line, TRUE);
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

static gpointer ssf_script(gpointer p) {
	struct command *c = p;
	c->result = GPOINTER_TO_INT(execute_script(g_memory_input_stream_new_from_data(c->line, strlen(c->line), NULL)));
	g_atomic_int_set(&c->returned, 1);
	return NULL;
}

static void waits(struct command *c, GThreadFunc how) {
	c->thread = g_thread_new("script", how, c);
	g_usleep(100000);
	cr_assert(!g_atomic_int_get(&c->returned), "setup: \"%s\" did not wait: %s", c->line, said->str);
}

static void lock(void) {
	processing_mark_python_comm_thread_of(&one);
	cr_assert_eq(claim_thread_for_python(), 0, "setup");
}

/* the lock ends, and all that waited for it */
static void unlock(struct command *c, int n) {
	python_releases_thread();
	processing_mark_python_comm_thread_of(NULL);
	for (int i = 0; i < n; i++)
		g_thread_join(c[i].thread);
	run_idles();
}

static const float *layer_a(void) {
	return ((flis_layer_t *)com.uniq->layers->data)->fit->fdata;
}

static void is_multiplied_by(double k) {
	for (int i = 0; i < SW * SH; i++)
		cr_assert_float_eq(layer_a()[i], start_value(0, 0, i) * k, 1e-6, "pixel %d is %g times the one before, not %g",
				i, layer_a()[i] / start_value(0, 0, i), k);
}

enum { BY_THE_HOLDER, BY_THE_USER };
static void meanwhile(int who, const char *line) {
	struct command c = { .script = &two, .line = "fmul 0.5" };
	lock();
	waits(&c, python_command);
	if (who == BY_THE_USER) {
		processing_mark_python_comm_thread_of(NULL);
		cr_assert(g_main_context_acquire(g_main_context_default()));	/* the user interface */
	}
	if (line)
		processcommand(line, TRUE);	/* may be refused */
	if (who == BY_THE_USER)
		g_main_context_release(g_main_context_default());
	unlock(&c, 1);
	cr_expect_eq(c.result, 0, "fmul 0.5 was not done: %s", said->str);
	is_multiplied_by(.5);
}
Test(waiting_commands, control_nothing_meanwhile) { meanwhile(BY_THE_HOLDER, NULL); }
Test(waiting_commands, a_command_with_other_words) { meanwhile(BY_THE_HOLDER, "boxselect 2 3 10 10"); }
Test(waiting_commands, a_command_with_a_number) { meanwhile(BY_THE_HOLDER, "setcpu 1"); }
Test(waiting_commands, a_command_without_words) { meanwhile(BY_THE_HOLDER, "flis_info"); }
Test(waiting_commands, the_user_types_the_same_command) { meanwhile(BY_THE_USER, "fmul 0.3"); }

static void in_an_ssf_script(const char *line) {
	struct command c = { .line = "requires 1.3.0\nfmul 0.5\nfmul 0.25\n" };
	lock();
	waits(&c, ssf_script);
	if (line)
		processcommand(line, TRUE);
	unlock(&c, 1);
	cr_expect_eq(c.result, 0, "the script failed: %s", said->str);
	is_multiplied_by(.125);
}
Test(waiting_commands, control_ssf_script) { in_an_ssf_script(NULL); }
Test(waiting_commands, ssf_script_and_another_command) { in_an_ssf_script("setcpu 1"); }

Test(waiting_commands, two_at_once) {
	struct command c[] = { { .script = &two, .line = "fmul 0.5" }, { .script = &three, .line = "flis_setopacity B 0.25" } };
	lock();
	waits(&c[0], python_command);
	waits(&c[1], python_command);
	unlock(c, 2);
	cr_expect_eq(c[0].result, 0, "%s", said->str);
	cr_expect_eq(c[1].result, 0, "%s", said->str);
	is_multiplied_by(.5);
	cr_expect_float_eq(((flis_layer_t *)com.uniq->layers->next->data)->opacity, .25, 1e-6);
}

/* The holder of the lock changes the image so that the waiting command cannot
 * work on it: it is refused, and nothing is changed */
static void refused_after(const char *change, const char *line) {
	struct command c = { .script = &two, .line = line };
	lock();
	waits(&c, python_command);
	cr_assert_eq(processcommand(change, TRUE), 0, "setup: %s: %s", change, said->str);
	gchar *before = single_image_is_loaded() ? document_text() : NULL;
	g_string_truncate(said, 0);
	unlock(&c, 1);
	cr_expect_neq(c.result, 0, "\"%s\" was reported as done after \"%s\"", line, change);
	cr_expect_neq(c.result, CMD_ARG_ERROR, "\"%s\" was refused for its words: %s", line, said->str);
	if (before)
		cr_expect_str_eq(document_text(), before, "\"%s\" was refused, and changed the image", line);
	else
		cr_expect(!single_image_is_loaded());
	g_free(before);
}
Test(waiting_commands, layers_wanted_and_the_image_is_plain) { refused_after("load b.fit", "flis_setopacity B 0.25"); }
Test(waiting_commands, image_wanted_and_it_is_closed) { refused_after("close", "fmul 0.5"); }
