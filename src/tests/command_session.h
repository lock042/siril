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
 * command_session.h — a session of commands in a folder of its own, for tests
 * that work through processcommand() as a user does.  Include it after the
 * definitions of com and gfit.
 */

#ifndef COMMAND_SESSION_H
#define COMMAND_SESSION_H

#include <math.h>
#include <stdio.h>
#include <string.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/nde/nde_history.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

static gchar *session_dir, *session_old_dir;
static GString *said;		/* what Siril told the user */

static void session_listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	if (said)
		g_string_append(said, msg);
}

/* @script: as from a script, without undo */
static void session_begin(gboolean script) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.pref.nde_cache_mb = 256;
	com.headless = FALSE;
	com.script = script;
	com.max_thread = 2;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = session_listen;
	session_old_dir = g_get_current_dir();
	session_dir = g_dir_make_tmp("siril-session-XXXXXX", NULL);
	cr_assert(session_dir);
	cr_assert_eq(g_chdir(session_dir), 0);
	com.wd = g_strdup(session_dir);
}

/* With what is in it; a link is removed, not followed */
static void session_remove(const char *path) {
	GDir *d = g_file_test(path, G_FILE_TEST_IS_SYMLINK) ? NULL : g_dir_open(path, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d))) {
		gchar *below = g_build_filename(path, name, NULL);
		session_remove(below);
		g_free(below);
	}
	if (d)
		g_dir_close(d);
	g_remove(path);
}

static void session_end(void) {
	processing_system_shutdown();
	cr_assert_eq(g_chdir(session_old_dir), 0);
	session_remove(session_dir);
}

/* Until the job that was started has ended, however long it takes: outside of
 * scripts waiting_for_thread() does not wait, and run_idles() gives up soon */
static inline gpointer wait_for_job(void) {
	gpointer result = waiting_for_thread();
	while (processing_is_reserved_for_replay() || processing_is_job_active())
		g_usleep(300);
	run_idles();
	return result;
}

/* The result of a command and of the job it started */
static inline int do_command(const char *line) {
	g_string_truncate(said, 0);
	int r = processcommand(line, TRUE);
	gpointer job = wait_for_job();
	return r ? r : GPOINTER_TO_INT(job);
}

#define DO(line) do { \
		int r_ = do_command(line); \
		cr_assert_eq(r_, CMD_OK, "setup: \"%s\" failed (%d): %s", line, r_, said->str); \
	} while (0)

static inline gint64 step_id(const char *op) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		nde_record *r = a->pdata[i];
		if (!strcmp(r->op_id, op))
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: the history has no %s", op);
	return id;
}

/* A copy of the pixels of the open image, always as float */
static inline float *pixels_now(size_t *n) {
	*n = gfit->rx * gfit->ry * gfit->naxes[2];
	float *p = g_new(float, *n);
	for (size_t i = 0; i < *n; i++)
		p[i] = gfit->type == DATA_FLOAT ? gfit->fdata[i] : gfit->data[i] / 65535.f;
	return p;
}

static inline double largest_difference(const float *a, const float *b, size_t n) {
	double max = 0.;
	for (size_t i = 0; i < n; i++) {
		double d = fabs((double)a[i] - b[i]);
		if (!(d <= max))
			max = d;
	}
	return max;
}

#endif
