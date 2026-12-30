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
 * test_script_steps — what the commands say about the step of a Python script.
 *
 * PYT-14: flis_history names the class of each step.  NDE.rst knows three: A
 * and B, and C for a script that declared itself replayable.
 * PYT-15: "Any failure here leaves both pixels and log untouched" (NDE.rst),
 * and the user has to learn what stands in the way: which script, and whether
 * it is gone, changed, or cannot run without a window.  The words are free:
 * one of several for each reason is enough, with the file name of the script.
 */

#include <math.h>
#include <strings.h>
#include <stdio.h>
#include <string.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_checkpoint.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 60
#define H 40

static gchar *dir, *old_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	fputs(msg, stdout);
	g_string_append(said, msg);
}

static double noise(guint32 *s) {
	*s = *s * 1664525u + 1013904223u;
	return (*s >> 8) / 16777216.0 - 0.5;
}

/* stars on a slope */
static void write_image(const char *name, int nb) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, nb, DATA_FLOAT), 0);
	guint32 s = 7;
	for (int c = 0; c < nb; c++) {
		guint32 p = 12345;
		for (int i = 0; i < W * H; i++)
			f->fpdata[c][i] = 0.08 + 0.03 * c + 0.05 * (i % W) / W + 0.004 * noise(&s);
		for (int k = 0; k < 40; k++) {
			double x = 12 + (W - 24) * (noise(&p) + 0.5), y = 12 + (H - 24) * (noise(&p) + 0.5), a = 0.1 + 0.5 * (noise(&p) + 0.5);
			for (int v = MAX(0, y - 9); v < MIN(H, y + 10); v++)
				for (int u = MAX(0, x - 9); u < MIN(W, x + 10); u++)
					f->fpdata[c][v * W + u] += a * exp(-((u - x) * (u - x) + (v - y) * (v - y)) / 4.);
		}
		for (int i = 0; i < W * H; i++)
			f->fpdata[c][i] = CLAMP(f->fpdata[c][i], 0.001f, 0.95f);
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

static void setup(void) {
	flis_test_init_com();
	initialize_default_settings();
	g_free(com.pref.swap_dir);
	com.pref.swap_dir = g_strdup(g_get_tmp_dir());
	g_free(com.pref.nde_disk_dir);
	com.pref.nde_disk_dir = g_strdup(g_get_tmp_dir());
	com.headless = FALSE;
	com.max_thread = 2;
	com.pref.nde_cache_mb = 256;
	free(com.uniq);
	com.uniq = NULL;
	gfit = calloc(1, sizeof(fits));
	processing_system_init();
	said = g_string_new(NULL);
	gui_iface.log_message = listen;
	old_dir = g_get_current_dir();
	dir = g_dir_make_tmp("siril-prefs-XXXXXX", NULL);
	cr_assert(dir);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
	write_image("mono.fit", 1);
	write_image("rgb.fit", 3);
}

static void teardown(void) {
	processing_system_shutdown();
	GDir *d = g_dir_open(dir, 0, NULL);
	const gchar *name;
	while (d && (name = g_dir_read_name(d)))
		g_unlink(name);
	if (d)
		g_dir_close(d);
	cr_assert_eq(g_chdir(old_dir), 0);
	g_rmdir(dir);
}

TestSuite(script_steps, .init = setup, .fini = teardown, .timeout = 60);

#define SCRIPT "half_the_light.py"

/* fmul, the script, offset: as a script leaves it that did nothing to the pixels */
static void record(gboolean declared) {
	cr_assert_eq(processcommand("load mono.fit", TRUE), CMD_OK);
	cr_assert_eq(processcommand("fmul 0.9", TRUE), CMD_OK);
	cr_assert(g_file_set_contents(SCRIPT, "print('half')\n", -1, NULL));
	gchar *path = g_build_filename(dir, SCRIPT, NULL), *sha = nde_file_sha256(path, NULL);
	if (declared) {
		GString *kv = nde_kv_start();
		nde_kv_add_str(kv, "script", path);
		nde_kv_add_str(kv, "sha256", sha);
		nde_kv_add_str(kv, "args", "{\"version\":1,\"argv\":[]}");
		cr_assert(nde_capture_script("python.script", NDE_SCOPE_LAYER, -1, nde_kv_end(kv), "Half the light", gfit) > 0);
	} else
		cr_assert(nde_capture_opaque("python.script", NDE_SCOPE_LAYER, -1, "Half the light", gfit) > 0);
	cr_assert_eq(processcommand("offset 100", TRUE), CMD_OK);
	g_free(sha);
	g_free(path);
	g_string_truncate(said, 0);
}

/* The class that is given for the step whose line contains @what */
static char class_in_text(const char *what) {
	gchar **l = g_strsplit(said->str, "\n", -1);
	char c = 0;
	for (int i = 0; l[i]; i++) {
		char *b = strchr(l[i], '[');
		if (l[i][0] == '#' && b && b[2] == ']' && strstr(l[i], what))
			c = b[1];
	}
	g_strfreev(l);
	return c;
}

static char class_in_csv(const char *what) {
	gchar **l = g_strsplit(said->str, "\n", -1);
	char c = 0;
	for (int i = 0; l[i]; i++) {
		gchar **f = g_strsplit(l[i], ",", 4);
		if (g_strv_length(f) == 4 && g_ascii_isdigit(f[0][0]) && !strcmp(f[2], what))
			c = strlen(f[1]) == 1 ? f[1][0] : '?';
		g_strfreev(f);
	}
	g_strfreev(l);
	return c;
}

static void classes(gboolean declared, const char *line, char (*of)(const char *)) {
	record(declared);
	cr_assert_eq(processcommand(line, TRUE), CMD_OK);
	cr_expect_eq(of("arith.fmul"), 'A', "fmul has the class %c", of("arith.fmul"));
	cr_expect_eq(of("arith.offset"), 'A', "offset has the class %c", of("arith.offset"));
	char want = declared ? 'C' : 'B', got = of("python.script");
	cr_expect_eq(got, want, "the script has the class %c, expected %c", got ? got : '-', want);
}

Test(script_steps, history_names_the_class_of_a_declared_script) { classes(TRUE, "flis_history", class_in_text); }
Test(script_steps, history_names_the_class_of_a_declared_script_csv) { classes(TRUE, "flis_history -format=csv", class_in_csv); }
Test(script_steps, control_history_names_the_class_of_another_script) { classes(FALSE, "flis_history", class_in_text); }
Test(script_steps, control_history_names_the_class_of_another_script_csv) { classes(FALSE, "flis_history -format=csv", class_in_csv); }

static gboolean one_of(const char *text, const char *const *words) {
	gchar *low = g_ascii_strdown(text, -1);
	gboolean r = FALSE;
	for (; *words; words++)
		r = r || strstr(low, *words);
	g_free(low);
	return r;
}
static const char *const gone[] = { "no longer", "not exist", "missing", "not found", "be found", "be read", "gone", "deleted", "moved", "no such", "unable to open", NULL };
static const char *const changed[] = { "changed", "modified", "differ", "not the same", "another version", "mismatch", "edited", NULL };
static const char *const no_window[] = { "headless", "command line", "window", "graphical", "interactive", "gui", NULL };

/* The change of the step before the script is refused, with the reason */
static void refusal(const char *edit, const char *const *why, const char *const *or_why) {
	gsize n = gfit->rx * gfit->ry;
	float *px = g_memdup2(gfit->fdata, n * sizeof(float));
	GPtrArray *a = nde_history_snapshot(NULL);
	gint64 id = 0;
	guint steps = a->len;
	for (guint i = 0; i < a->len; i++)
		if (!strcmp(((nde_record *)a->pdata[i])->op_id, "arith.fmul"))
			id = ((nde_record *)a->pdata[i])->record_id;
	g_ptr_array_unref(a);
	gchar *line = g_strdup_printf(edit, (long)id);
	g_string_truncate(said, 0);
	int r = processcommand(line, TRUE);
	waiting_for_thread();
	com.headless = FALSE;
	cr_expect_neq(r, CMD_OK, "no error for \"%s\"", line);
	cr_expect(!memcmp(px, gfit->fdata, n * sizeof(float)), "the image changed");
	a = nde_history_snapshot(NULL);
	cr_expect_eq(a->len, steps, "the history changed");
	g_ptr_array_unref(a);
	/* what repeats the command does not count, nor the general words of the message */
	GString *t = g_string_new(NULL);
	gchar **l = g_strsplit(said->str, "\n", -1);
	for (int i = 0; l[i]; i++)
		if (!g_str_has_prefix(l[i], "Running command"))
			g_string_append_printf(t, "%s\n", l[i]);
	cr_expect(strstr(t->str, SCRIPT), "the script is not named: %s", t->str);
	g_string_replace(t, SCRIPT, "", 0);
	g_string_replace(t, dir, "", 0);
	cr_expect(one_of(t->str, why) || (or_why && one_of(t->str, or_why)), "the reason is not given: %s", t->str);
	g_strfreev(l);
	g_free(line);
	g_free(px);
}

#define AMEND "flis_amend %ld coeff=0.6"
#define DELETE "flis_hist_delete %ld"
static void take_away(void) { cr_assert_eq(g_unlink(SCRIPT), 0); }
static void change(void) { cr_assert(g_file_set_contents(SCRIPT, "print('a third')\n", -1, NULL)); }

/* As in the window: there only the file is the obstacle */
Test(script_steps, refusal_names_a_missing_script) { record(TRUE); take_away(); com.headless = FALSE; refusal(AMEND, gone, NULL); }
Test(script_steps, refusal_names_a_missing_script_delete) { record(TRUE); take_away(); com.headless = FALSE; refusal(DELETE, gone, NULL); }
Test(script_steps, refusal_names_a_changed_script) { record(TRUE); change(); com.headless = FALSE; refusal(AMEND, changed, NULL); }
Test(script_steps, refusal_names_a_changed_script_delete) { record(TRUE); change(); com.headless = FALSE; refusal(DELETE, changed, NULL); }
/* siril-cli never runs a script again; for a missing or changed one both reasons are true */
Test(script_steps, refusal_without_window) { record(TRUE); com.headless = TRUE; refusal(AMEND, no_window, NULL); }
Test(script_steps, refusal_without_window_missing) { record(TRUE); com.headless = TRUE; take_away(); refusal(AMEND, no_window, gone); }
Test(script_steps, refusal_without_window_changed) { record(TRUE); com.headless = TRUE; change(); refusal(AMEND, no_window, changed); }

/* The step after the script does not need it */
Test(script_steps, control_a_later_step_can_change) {
	record(TRUE);
	take_away();
	GPtrArray *a = nde_history_snapshot(NULL);
	gint64 id = ((nde_record *)a->pdata[a->len - 1])->record_id;
	g_ptr_array_unref(a);
	gchar *line = g_strdup_printf("flis_hist_delete %ld", (long)id);
	int r = processcommand(line, TRUE);
	waiting_for_thread();
	cr_assert_eq(r, CMD_OK, "%s", said->str);
	g_free(line);
}
