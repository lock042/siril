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
 * Edits of the history and undo in short sequences of commands: merges with
 * geometry after them, scripts, masks, linked duplicates, layers matched to
 * each other.
 *
 * Expectation, for all: after the edit the document is the one that the same
 * commands give when it is made in the wanted state from the start; that
 * document is made here, too.  Compared are pixels, masks, places, the canvas,
 * the order and the properties of the layers, keywords and the history.  An
 * edit that cannot be carried out is refused with a message and changes
 * nothing.  In both cases the document can still be replayed, saved, opened
 * and edited.
 *
 * Batch 18: undo and redo when a script changed the image or a layer was made
 * after the step that is undone.  What a script does with a command, from a
 * file or in Python, has the same result as the command typed by the user.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "algos/photometric_cc.h"
#include "algos/siril_wcs.h"
#include "core/masks.h"
#include "core/pixel_hash.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/processing.h"
#include "core/siril_app_dirs.h"
#include "io/siril_catalogues.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

#include <fcntl.h>
#include <wcslib.h>
#include <sys/mman.h>
#include <sys/socket.h>
#include <unistd.h>

/* How the edit may end */
enum { RIGHT = 1, REFUSED = 2, EITHER = 3 };

struct sequence {
	const char *name;
	const char *before;	/* commands separated by ';' */
	const char *edit;	/* one of them, the one that is judged */
	const char *after;	/* what follows it */
	const char *wanted;	/* the commands that make the wanted document */
	const char *or_wanted;	/* another document that is right, too */
	const char *if_refused;	/* what follows if the edit was refused */
	int end;
	gboolean other_history;	/* the wanted document has other steps: do not compare them */
	double tolerance;	/* of the pixels, 0: the usual one */
	gboolean mask_unnumbered;	/* a mask made by a script gets its number only when it is saved: do not compare it */
	gboolean may_separate;	/* or the second layer, a duplicate, is told to be separate and stays as it is */
	gboolean fixed;		/* steps before a conversion of the profile cannot be changed: do not try */
};
static double tolerance = 2e-5;
static gboolean mask_numbers = TRUE;

static void add_keywords(const char *name, double focal) {
	fitsfile *f;
	int status = 0;
	double pixel = 3.76, exposure = 120. + focal / 100.;
	fits_open_file(&f, name, READWRITE, &status);
	fits_update_key(f, TDOUBLE, "FOCALLEN", &focal, "", &status);
	fits_update_key(f, TDOUBLE, "XPIXSZ", &pixel, "", &status);
	fits_update_key(f, TDOUBLE, "YPIXSZ", &pixel, "", &status);
	fits_update_key(f, TDOUBLE, "EXPTIME", &exposure, "", &status);
	fits_update_key(f, TSTRING, "OBJECT", "M 57", "", &status);
	fits_update_key(f, TSTRING, "FILTER", "Ha", "", &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the keywords of %s", name);
}

/* The image of write_start_image() in three channels, as if its values were linear: with the curve of sRGB (IEC 61966-2-1) */
static void write_as_srgb(const char *name, int seed) {
	const int n = SW * SH;
	fitsfile *f;
	int status = 0;
	float *p = g_new(float, n * 3);
	for (int i = 0; i < n * 3; i++) {
		const double v = start_value(seed, i / n, i % n);
		p[i] = v <= 0.0031308 ? 12.92 * v : 1.055 * pow(v, 1. / 2.4) - 0.055;
	}
	write_start_image(name, seed, 3);
	fits_open_file(&f, name, READWRITE, &status);
	fits_write_img(f, TFLOAT, 1, n * 3, p, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s", name);
	g_free(p);
}

static void setup(void) {
	static const struct { const char *name; int seed, channels; } images[] = {
		{ "a.fit", 0, 3 }, { "b.fit", 1, 3 }, { "c.fit", 2, 3 }, { "mono.fit", 3, 1 }, { "mono2.fit", 2, 1 }, { "mono3.fit", 1, 1 } };
	session_begin(FALSE);
	initialize_profiles_and_transforms();
	for (guint i = 0; i < G_N_ELEMENTS(images); i++) {
		write_start_image(images[i].name, images[i].seed, images[i].channels);
		add_keywords(images[i].name, 500. + i);
	}
	write_as_srgb("as_srgb.fit", 1);
	add_keywords("as_srgb.fit", 501.);
}
TestSuite(history_sequences, .init = setup, .fini = session_end, .timeout = 60);

/* @2: the second layer of the list; #arith.fmul or #arith.fmul:2: the first or
 * the second live step of this kind */
static gchar *expand(const char *line) {
	GString *s = g_string_new(NULL);
	while (*line) {
		if (*line == '@' && g_ascii_isdigit(line[1])) {
			const flis_layer_t *l = g_slist_nth_data(com.uniq->layers, atoi(++line) - 1);
			cr_assert(l, "setup: no such layer: %s", line);
			g_string_append_printf(s, "%d", l->item_id);
			while (g_ascii_isdigit(*line)) line++;
		} else if (*line == '#') {
			const size_t n = strcspn(++line, " :");
			gchar *op = g_strndup(line, n);
			line += n;
			const int nth = *line == ':' ? strtol(line + 1, (char **)&line, 10) : 1;
			g_string_append_printf(s, "%" G_GINT64_FORMAT, step_of(op, 0, nth));
			g_free(op);
		} else {	/* '|': the ';' between the values of a step */
			g_string_append_c(s, *line == '|' ? ';' : *line);
			line++;
		}
	}
	return g_string_free(s, FALSE);
}

static void save_and_open(void) {
	const int r = do_and_wait("save doc -flis");
	cr_assert_eq(r, 0, "the document cannot be saved: %s", said->str);
	DO("close");
	DO("load doc.fit");
}

/* A Python script without the process: its requests are answered by the function that the thread
 * of its connection calls */
static Connection script;
static int script_end;	/* of the socket */

static void sync_call(GSourceFunc f, gpointer p) {	/* there is no main loop; what it does is not the script's */
	gpointer origin = processing_origin();
	processing_mark_python_comm_thread_of(NULL);
	f(p);
	processing_mark_python_comm_thread_of(origin);
}

static void script_starts(void) {
	int fd[2];
	cr_assert_eq(socketpair(AF_UNIX, SOCK_STREAM, 0, fd), 0);
	memset(&script, 0, sizeof script);
	script.client_fd = fd[0];
	script_end = fd[1];
	fcntl(script_end, F_SETFL, O_NONBLOCK);
	g_mutex_init(&script.g_shm_mutex);
	script.g_shm_initialized = TRUE;
	gui_iface.execute_idle_sync = sync_call;
	cr_assert(g_file_set_contents("tool.py", "pass\n", -1, NULL));
	gchar *path = g_build_filename(session_dir, "tool.py", NULL);
	nde_script_open(&script, path);
	g_free(path);
}

static int script_sends(uint8_t request, const void *data, uint32_t n) {
	char buffer[1024], answer[4096];
	const CommandHeader h = { .command = request, .length = GUINT32_TO_BE(n) };
	memcpy(buffer, &h, sizeof h);
	if (n)
		memcpy(buffer + sizeof h, data, n);
	processing_mark_python_comm_thread_of(&script);
	process_connection(&script, buffer, sizeof h + n);
	processing_mark_python_comm_thread_of(NULL);
	const ssize_t got = read(script_end, answer, sizeof answer);
	cr_assert_geq(got, (ssize_t)sizeof(ResponseHeader), "setup: the script gets no answer");
	const ResponseHeader *r = (void *)answer;
	if (r->status || request != CMD_SEND_COMMAND)
		return r->status;
	int32_t result;
	memcpy(&result, answer + sizeof *r, sizeof result);
	result = GINT32_FROM_BE(result);
	return result == CMD_NO_WAIT ? CMD_OK : result;
}

static int script_asks(uint8_t request, const char *text) {
	return script_sends(request, text, text ? strlen(text) + (request == CMD_SEND_COMMAND) : 0);
}

/* set_image_pixeldata() with 1 - x, for float images; with @c channels, each a copy of the first if there are others now */
static int script_inverts(uint32_t c) {
	const uint32_t w = gfit->rx, h = gfit->ry;
	const size_t n = (size_t)w * h * c;
	incoming_image_info_t info = { .width = GUINT32_TO_BE(w), .height = GUINT32_TO_BE(h), .channels = GUINT32_TO_BE(c),
		.data_type = GUINT32_TO_BE(1), .size = GUINT64_TO_BE(n * sizeof(float)) };
	g_snprintf(info.shm_name, sizeof info.shm_name, "/siril-sequences-%d", (int)getpid());
	const int fd = shm_open(info.shm_name, O_RDWR | O_CREAT | O_EXCL, 0600);
	cr_assert(fd >= 0 && !ftruncate(fd, n * sizeof(float)), "setup: no shared memory");
	float *p = mmap(NULL, n * sizeof(float), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
	cr_assert_neq((void *)p, MAP_FAILED);
	for (size_t i = 0; i < n; i++)
		p[i] = 1.f - gfit->fdata[c == gfit->naxes[2] ? i : i % ((size_t)w * h)];
	munmap(p, n * sizeof(float));
	close(fd);
	const int r = script_sends(CMD_SET_PIXELDATA, &info, sizeof info);
	shm_unlink(info.shm_name);
	return r;
}

/* set_image_pixeldata() with the first @w x @h pixels of each channel, so the image gets another size */
static int script_cuts(uint32_t w, uint32_t h) {
	const uint32_t c = gfit->naxes[2];
	const size_t n = (size_t)w * h * c;
	incoming_image_info_t info = { .width = GUINT32_TO_BE(w), .height = GUINT32_TO_BE(h), .channels = GUINT32_TO_BE(c),
		.data_type = GUINT32_TO_BE(1), .size = GUINT64_TO_BE(n * sizeof(float)) };
	g_snprintf(info.shm_name, sizeof info.shm_name, "/siril-sequences-%d", (int)getpid());
	const int fd = shm_open(info.shm_name, O_RDWR | O_CREAT | O_EXCL, 0600);
	cr_assert(fd >= 0 && !ftruncate(fd, n * sizeof(float)), "setup: no shared memory");
	float *p = mmap(NULL, n * sizeof(float), PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
	cr_assert_neq((void *)p, MAP_FAILED);
	for (size_t i = 0; i < n; i++)
		p[i] = gfit->fpdata[i / (w * h)][i % (w * h) / w * gfit->rx + i % w];
	munmap(p, n * sizeof(float));
	close(fd);
	const int r = script_sends(CMD_SET_PIXELDATA, &info, sizeof info);
	shm_unlink(info.shm_name);
	return r;
}

/* "py: a, b": a script that does this and ends.  With the image locked, "save": undo_save_state() without changing
 * it; "write": set_image_pixeldata(); "save+write": both; "write3" and "write1": with this number of channels.  "declare": declare_replayable(), "args": record_replay_args(),
 * so it can be repeated.  "cut": set_image_pixeldata() with 16 x 16 pixels.  Else a command */
static int run_script(const char *what) {
	gchar **l = g_strsplit(what, ",", -1);
	int r = 0;
	script_starts();
	for (int i = 0; l[i] && !r; i++) {
		const gboolean save = g_str_has_prefix(g_strstrip(l[i]), "save"), write = strstr(l[i], "write") != NULL;
		if (!strcmp(l[i], "declare")) {
			r = script_asks(CMD_DECLARE_REPLAYABLE, "{\"version\":1,\"args\":[]}");
		} else if (!strcmp(l[i], "args")) {
			r = script_asks(CMD_RECORD_REPLAY_ARGS, "{\"version\":1,\"argv\":[]}");
		} else if (!strcmp(l[i], "show")) {
			nde_script_step_close_to_show();	/* as the History window */
		} else if (!strcmp(l[i], "cut")) {
			cr_assert_eq(script_asks(CMD_CLAIM_THREAD, NULL), 0, "setup: the script does not get the image");
			r = script_cuts(16, 16);
			cr_assert_eq(script_asks(CMD_RELEASE_THREAD, NULL), 0);
		} else if (save || write) {
			cr_assert_eq(script_asks(CMD_CLAIM_THREAD, NULL), 0, "setup: the script does not get the image");
			r = (save && script_asks(CMD_UNDO_SAVE_STATE, "my filter")) || (write && script_inverts(g_str_has_suffix(l[i], "3") ? 3 : g_str_has_suffix(l[i], "1") ? 1 : gfit->naxes[2]));
			cr_assert_eq(script_asks(CMD_RELEASE_THREAD, NULL), 0);
		} else {
			r = script_asks(CMD_SEND_COMMAND, l[i]);
			gpointer job = waiting_for_thread();
			while (processing_is_job_active())
				g_usleep(300);
			r = r ? r : GPOINTER_TO_INT(job);
		}
		run_idles();
	}
	nde_script_end(&script);
	run_idles();
	close(script.client_fd);
	close(script_end);
	g_strfreev(l);
	return r;
}

/* One command, also undo and redo; TRUE if it was carried out */
static gboolean carry_out(const char *text) {
	gchar *line = expand(text);
	const gboolean script = line[0] == '!';	/* as in a script file */
	int r = 0;
	if (!strcmp(line, "save_and_open")) {
		save_and_open();
	} else if (!strcmp(line, "drop_mask")) {	/* there is no command for it */
		free_mask(gfit->mask);
		gfit->mask = NULL;
		set_mask_active(gfit, FALSE);
	} else if (!strcmp(line, "mask_off")) {	/* the check button of the mask */
		set_mask_active(gfit, FALSE);
	} else if (!strcmp(line, "undo") || !strcmp(line, "redo")) {
		g_string_truncate(said, 0);
		cr_assert(line[0] == 'u' ? undos() : redos(), "setup: nothing to %s", line);
		r = undo_display_data(line[0] == 'u' ? UNDO : REDO);
		waiting_for_thread();
		while (processing_is_reserved_for_replay() || processing_is_job_active())
			g_usleep(300);
		run_idles();
	} else if (!strcmp(line, "undo_all") || !strcmp(line, "redo_all")) {
		const gboolean undo = line[0] == 'u';
		g_string_truncate(said, 0);
		for (int i = 0; !r && (undo ? undos() : redos()); i++) {
			cr_assert_lt(i, 20, "%s does not end", line);
			r = undo_display_data(undo ? UNDO : REDO);
			waiting_for_thread();
			run_idles();
		}
	} else if (g_str_has_prefix(line, "py: ")) {
		g_string_truncate(said, 0);
		r = run_script(line + 4);
	} else {
		com.script = script;
		r = do_and_wait(line + script);
		com.script = FALSE;
	}
	g_free(line);
	return !r && !strstr(said->str, "failed") && !strstr(said->str, "not carried out")
		&& !strstr(said->str, "Cannot insert");
}

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		if (*g_strstrip(l[i]))
			cr_assert(carry_out(l[i]), "setup: \"%s\" failed: %s", l[i], said->str);
	g_strfreev(l);
}

/* ---- the document -------------------------------------------------------- */

struct seen { gchar *text, *history; int n; float *pix[8]; size_t len[8]; };

/* A file gives a mask back as float, whatever it was: the values count */
static gchar *mask_text(const void *data, int bits, size_t n) {
	gint32 *v = g_new(gint32, n);
	for (size_t i = 0; i < n; i++)
		v[i] = roundf(20000.f * (bits == 8 ? ((const guint8 *)data)[i] / 255.f : bits == 16 ? ((const WORD *)data)[i] / 65535.f
				: ((const float *)data)[i]));
	gchar *t = checksum_of(v, n * sizeof(gint32));
	g_free(v);
	return t;
}

static struct seen look(void) {
	struct seen s = { .history = history_text() };
	/* which layers a canvas step has moved: for the program, not what was done */
	for (char *at; (at = strstr(s.history, ";placed=")); )
		memmove(at, at + strcspn(at, "\n"), strlen(at + strcspn(at, "\n")) + 1);
	GString *t = g_string_new(NULL);
	gchar *profile = current_icc_profile() ? siril_color_profile_get_description(current_icc_profile()) : NULL;
	g_string_append_printf(t, "canvas %u x %u, profile %s\n", com.uniq->canvas_w, com.uniq->canvas_h, profile ? profile : "none");
	g_free(profile);
	guint order = 0;
	for (GSList *l = com.uniq->layers; l; l = l->next, s.n++) {
		const flis_layer_t *y = l->data;
		const fits *f = y->fit;
		const size_t n = f->rx * f->ry;
		cr_assert_lt(s.n, 8);
		gchar *m = f->mask ? mask_text(f->mask->data, f->mask->bitpix, n) : g_strdup("none"),
			*lm = y->lmask ? mask_text(y->lmask->data, y->lmask->bitpix, y->lmask->w * y->lmask->h) : g_strdup("none");
		g_string_append_printf(t, "'%s' %ux%ux%ld at %d,%d opacity %.3f visible %d blend %d tint %d %.2f %.2f %.2f mask %.8s (%d, item %d) layer mask %.8s\n"
				"    focal length %.2f pixel %.2f x %.2f binning %u x %u exposure %.2f object %s filter %s\n",
				y->layer_name, f->rx, f->ry, f->naxes[2], y->position_x, y->position_y, y->opacity, y->visible, y->blend_mode,
				y->has_tint, y->has_tint ? y->layer_tint.r : 0., y->has_tint ? y->layer_tint.g : 0., y->has_tint ? y->layer_tint.b : 0., m,
				f->mask ? f->mask_active : 0, f->mask && mask_numbers ? y->pmask_item_id : 0, lm,
				f->keywords.focal_length, f->keywords.pixel_size_x, f->keywords.pixel_size_y, f->keywords.binning_x, f->keywords.binning_y,
				f->keywords.exposure, f->keywords.object, f->keywords.filter);
		cr_expect(!s.n || y->layer_order > order, "two layers with one place in the stack: '%s' has %u, the one below %u",
				y->layer_name, y->layer_order, order);
		order = y->layer_order;
		s.len[s.n] = n * f->naxes[2];
		s.pix[s.n] = g_new(float, s.len[s.n]);
		for (size_t i = 0; i < s.len[s.n]; i++)
			s.pix[s.n][i] = f->type == DATA_FLOAT ? f->fdata[i] : f->data[i] / 65535.f;
		g_free(m);
		g_free(lm);
	}
	s.text = g_string_free(t, FALSE);
	return s;
}

/* The lines that differ */
static gchar *differences(const char *is, const char *wanted) {
	gchar **a = g_strsplit(is, "\n", -1), **b = g_strsplit(wanted, "\n", -1);
	const guint na = g_strv_length(a), nb = g_strv_length(b);
	GString *s = g_string_new(NULL);
	for (guint i = 0; i < MAX(na, nb); i++) {
		const char *x = i < na ? a[i] : "", *y = i < nb ? b[i] : "";
		if (strcmp(x, y))
			g_string_append_printf(s, "\n  is:     %s\n  wanted: %s", x, y);
	}
	g_strfreev(a);
	g_strfreev(b);
	return g_string_free(s, FALSE);
}

static void compare(const struct seen *is, const struct seen *wanted, gboolean history, const char *when) {
	gchar *d = differences(is->text, wanted->text);
	cr_expect_str_empty(d, "%s:%s", when, d);
	g_free(d);
	for (int i = 0; i < is->n && i < wanted->n; i++) {
		if (is->len[i] == wanted->len[i]) {
			const double by = largest_difference(is->pix[i], wanted->pix[i], is->len[i]);
			cr_expect_lt(by, tolerance, "%s: layer %d is wrong by %g", when, i + 1, by);
		}
	}
	if (history) {
		d = differences(is->history, wanted->history);
		cr_expect_str_empty(d, "%s, history:%s", when, d);
		g_free(d);
	}
}

static void forget(struct seen *s) {
	for (int i = 0; i < s->n; i++)
		g_free(s->pix[i]);
	g_free(s->text);
	g_free(s->history);
}

static int do_and_wait_for_edit(gint64 id) {
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=0.8", id);
	const int r = do_and_wait(line);
	g_free(line);
	return r || strstr(said->str, "failed");
}

static void expect_replay(const char *when) {
	const int active = flis_active_layer()->item_id;
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const flis_layer_t *y = l->data;
		DO("flis_active_layer %d", y->item_id);
		const int r = do_and_wait("flis_replay_check");
		cr_expect(!r && !strstr(said->str, "does not give"), "%s: '%s' is not what its history gives: %s", when, y->layer_name, said->str);
	}
	DO("flis_active_layer %d", active);
}

/* A new step on each layer, which is then changed: 0.9 becomes 0.8 */
static void expect_editable(const struct seen *goal, const char *when) {
	int i = 0;
	for (GSList *l = com.uniq->layers; l && i < goal->n; l = l->next, i++) {
		const flis_layer_t *y = l->data;
		DO("flis_active_layer %d", y->item_id);
		DO("fmul 0.9");
		const gboolean done = !do_and_wait_for_edit(nde_history_last_record_for_item(y->item_id));
		cr_expect(done, "%s: a new step of '%s' cannot be changed: %s", when, y->layer_name, said->str);
		const size_t n = y->fit->rx * y->fit->ry * y->fit->naxes[2];
		if (!done || n != goal->len[i] || y->fit->type != DATA_FLOAT)
			continue;
		double worst = 0.;
		for (size_t k = 0; k < n; k++)
			worst = MAX(worst, fabs(y->fit->fdata[k] - 0.8 * goal->pix[i][k]));
		cr_expect_lt(worst, tolerance, "%s: '%s' is wrong by %g after another edit", when, y->layer_name, worst);
	}
	expect_replay("after another edit");
}

/* The wanted document if the second layer is separate now: this layer is what it was */
static void with_the_old_copy(struct seen *wanted, const struct seen *was) {
	gchar **w = g_strsplit(wanted->text, "\n", -1), **o = g_strsplit(was->text, "\n", -1);
	cr_assert(wanted->n == 2 && was->n == 2, "setup: not two layers");
	for (int i = 3; i < 5; i++) {	/* the canvas, and two lines for each layer */
		g_free(w[i]);
		w[i] = g_strdup(o[i]);
	}
	g_free(wanted->text);
	wanted->text = g_strjoinv("\n", w);
	g_free(wanted->pix[1]);
	wanted->len[1] = was->len[1];
	wanted->pix[1] = g_memdup2(was->pix[1], was->len[1] * sizeof(float));
	g_strfreev(w);
	g_strfreev(o);
}

static void check(const struct sequence *q) {
	struct seen wanted = { 0 }, other = { 0 };
	tolerance = q->tolerance > 0. ? q->tolerance : 2e-5;
	mask_numbers = !q->mask_unnumbered;
	if (q->wanted) {
		run(q->wanted);
		wanted = look();
		DO("close");
	}
	if (q->or_wanted) {
		run(q->or_wanted);
		other = look();
		DO("close");
	}

	run(q->before);
	struct seen was = look();
	gchar *all = everything();
	const gboolean done = carry_out(q->edit);
	cr_expect(q->end & (done ? RIGHT : REFUSED), "\"%s\" was %s: %s", q->edit, done ? "carried out" : "refused", said->str);
	if (!done) {
		gchar *now = everything();
		gchar *d = differences(now, all);
		cr_expect_str_empty(d, "refused, but the document has changed:%s", d);
		g_free(d);
		cr_expect(said->len > 0, "refused without a message");
		g_free(now);
	}
	g_free(all);
	const gboolean separate = done && q->may_separate && strstr(said->str, "separate");
	if (separate)
		with_the_old_copy(&wanted, &was);
	/* what follows is done in both cases, the wanted document is only right for one */
	if (q->after && done)
		run(q->after);
	if (done && !q->wanted)
		cr_assert_fail("%s: the document cannot be made like this, so the edit had to be refused", q->edit);
	if (!done && q->if_refused) {
		run(q->if_refused);
		forget(&was);
		was = look();
	}
	const struct seen *goal = done ? &wanted : &was;
	const gboolean history = !done || (!q->other_history && !separate);
	struct seen is = look();
	if (done && q->or_wanted && !strcmp(is.history, other.history))
		goal = &other;	/* its own steps say that this one was made */
	compare(&is, goal, history, "edited");
	forget(&is);
	expect_replay("edited");
	save_and_open();
	is = look();
	compare(&is, goal, history, "saved and opened");
	forget(&is);
	expect_replay("saved and opened");
	if (!q->fixed)
		expect_editable(goal, "saved and opened");
	forget(&wanted);
	forget(&other);
	forget(&was);
}

#define SEQ(name_, ...) Test(history_sequences, name_) { static const struct sequence q = { __VA_ARGS__ }; check(&q); }

#define AB "load a.fit; flis_promote -name=A; fmul 0.8; flis_addlayer b.fit -name=B; "
#define AB_CHANGED "load a.fit; flis_promote -name=A; fmul 0.5; flis_addlayer b.fit -name=B; "
#define AMENDED "flis_amend #arith.fmul coeff=0.5"

/* ---- merged images that go on -------------------------------------------- */

/* A merged image, its geometry, another merge; then the first step of all changes */
#define MERGES(name, geometry) \
	SEQ(name, .before = AB MERGE_TWICE(geometry), .edit = AMENDED, .wanted = AB_CHANGED MERGE_TWICE(geometry), .end = RIGHT)
#define MERGE_TWICE(geometry) "flis_setopacity B 0.5; flis_flatten; " geometry "flis_addlayer c.fit -name=C; flis_setopacity C 0.5; flis_flatten"
MERGES(merged_rotated_merged, "rotate 90; ")
SEQ(merged_rotated_merged_step_deleted, .before = AB MERGE_TWICE("rotate 90; "), .edit = "flis_hist_delete #arith.fmul",
	.wanted = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; " MERGE_TWICE("rotate 90; "), .end = RIGHT)
MERGES(merged_cropped_merged, "crop 2 3 25 20; ")
MERGES(merged_binned_merged, "binxy 2; ")
MERGES(merged_mirrored_and_changed_merged, "fmul 0.9; mirrorx; ")
MERGES(control_merged_changed_merged, "fmul 0.9; ")
SEQ(merged_rotated, .before = AB "flis_setopacity B 0.5; flis_flatten; rotate 90", .edit = AMENDED,
	.wanted = AB_CHANGED "flis_setopacity B 0.5; flis_flatten; rotate 90", .end = RIGHT)

/* The merge is taken back: its layers are there again, also with what was done to the canvas since */
#define UNMERGED(name, canvas, ...) \
	SEQ(name, .before = AB "flis_flatten; " canvas, .edit = "flis_hist_delete #document.flatten", .wanted = AB canvas, .end = RIGHT, __VA_ARGS__)
UNMERGED(unmerged, "")
/* one of the layers was the result of another merge */
SEQ(unmerged_second_merge, .before = AB "flis_flatten; flis_addlayer c.fit -name=C; flis_flatten", .edit = "flis_hist_delete #document.flatten:2",
	.wanted = AB "flis_flatten; flis_addlayer c.fit -name=C", .end = RIGHT)
UNMERGED(unmerged_canvas_resized, "flis_canvas_resize -w=60 -h=50 -dx=6 -dy=7")
UNMERGED(unmerged_canvas_cropped, "flis_canvas_crop 4 3 30 25")
/* the pixels of the merged image were turned, too, and its steps go with it: so either all is turned, or
 * nothing is and the history has no such step */
UNMERGED(unmerged_canvas_turned, "flis_canvas_rotate 90 -layers", .or_wanted = AB)
UNMERGED(unmerged_canvas_turned_over, "flis_canvas_rotate 180 -layers", .or_wanted = AB)

/* The layers of an opaque merge-down are A and its copy, the copy hides A: so the duplicate of the merged
 * image is one of the copy */
SEQ(unmerged_with_a_duplicate_above,
	.before = "load a.fit; flis_addlayer b.fit -name=B; flis_duplicate 1; flis_setname @2 copy; fmul 0.5; flis_mergedown @2;"
		"flis_duplicate @1; flis_setname @2 above; neg",
	.edit = "flis_hist_delete #layer.merge_down",
	.wanted = "load a.fit; flis_addlayer b.fit -name=B; flis_duplicate 1; flis_setname @2 copy; fmul 0.5;"
		"flis_duplicate @2; flis_setname @3 above; neg", .end = RIGHT, .other_history = TRUE)

/* A layer with a processing mask, on or off, is merged.  Undoing this brings the layer back as it was: with its
 * mask, which is still the one that the step of the history made, so a change of this step changes it */
#define CHANNEL(n) "mask_from_channel -channel=" #n "; "
#define WITH_MASK(n, off) "load a.fit; flis_promote -name=A; " CHANNEL(n) "fmul 0.9 -mask; " off "flis_addlayer b.fit -name=B; " \
	"flis_addgroup -name=G; flis_setgroup @1 G; flis_setgroup B G; "
#define UNMERGED_MASK(name, merge, op, off, later) \
	SEQ(name, .before = WITH_MASK(0, off) merge later, .edit = "flis_hist_delete #" op, \
		.after = "flis_amend #mask.from_channel channel=1|autostretch=0|invert=0|bitpix=8", .wanted = WITH_MASK(1, off), .end = RIGHT)
#define UNMERGED_MASKS(name, merge, op) \
	UNMERGED_MASK(name##_mask_on, merge, op, "", "") \
	UNMERGED_MASK(name##_mask_off, merge, op, "mask_off; ", "") \
	UNMERGED_MASK(name##_mask_on_opened, merge, op, "", "; save_and_open") \
	UNMERGED_MASK(name##_mask_off_opened, merge, op, "mask_off; ", "; save_and_open")
UNMERGED_MASKS(unmerged_down, "flis_mergedown B", "layer.merge_down")
UNMERGED_MASKS(unmerged_group, "flis_mergegroup G", "layer.merge_down")
UNMERGED_MASKS(unmerged_flattened, "flis_flatten", "document.flatten")
/* the mask is on the upper layer */
#define UPPER "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; mask_from_lum; fmul 0.9 -mask"
SEQ(unmerged_down_mask_on_the_upper_layer, .before = UPPER "; flis_mergedown B", .edit = "flis_hist_delete #layer.merge_down",
	.wanted = UPPER, .end = RIGHT)
SEQ(control_mask_step_changed, .before = WITH_MASK(0, "mask_off; "),
	.edit = "flis_amend #mask.from_channel channel=1;autostretch=0;invert=0;bitpix=8", .wanted = WITH_MASK(1, "mask_off; "), .end = RIGHT)

/* Ctrl-Z does not undo a merge, only the history does: the states before it are gone, too */
Test(history_sequences, control_no_ctrl_z_after_a_merge) {
	const char *merges[] = { "flis_mergedown B", "flis_mergegroup G", "flis_flatten" };
	for (int i = 0; i < G_N_ELEMENTS(merges); i++) {
		run(WITH_MASK(0, ""));
		cr_expect(is_undo_available(), "%s: before", merges[i]);
		run(merges[i]);
		cr_expect(!is_undo_available() && !is_redo_available(), "%s: after", merges[i]);
		run("close");
	}
}

/* ---- places -------------------------------------------------------------- */

#define TURNED(name, crop) \
	SEQ(name, .before = "load a.fit; flis_promote -name=A; fmul 0.8; " crop "flis_canvas_rotate 90 -layers; fmul 0.9", .edit = AMENDED, \
		.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; " crop "flis_canvas_rotate 90 -layers; fmul 0.9", .end = RIGHT)
TURNED(canvas_turned_odd_difference, "crop 2 3 37 20; ")
TURNED(canvas_turned_odd_difference_upright, "crop 2 3 20 31; ")
TURNED(control_canvas_turned_even_difference, "crop 2 3 36 20; ")

/* what was undone leaves nothing */
#define MOVED "flis_setposition A 5 3; neg; undo; undo; "
SEQ(move_undone_cropped, .before = "load a.fit; flis_promote -name=A; " MOVED "crop 2 2 20 20; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; crop 2 2 20 20; fmul 0.5", .end = RIGHT)
SEQ(move_undone_canvas_turned, .before = "load a.fit; flis_promote -name=A; " MOVED "flis_canvas_rotate 180 -layers; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; flis_canvas_rotate 180 -layers; fmul 0.5", .end = RIGHT)
SEQ(control_moved_cropped, .before = "load a.fit; flis_promote -name=A; flis_setposition A 5 3; crop 2 2 20 20; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; flis_setposition A 5 3; crop 2 2 20 20; fmul 0.5", .end = RIGHT)

/* ---- undo with steps that have no entry ---------------------------------- */

/* the step of the script needs the mask, whether the image shows it or not */
SEQ(mask_of_a_script_step_undone, .before = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask", .edit = "undo", .after = "fmul 0.95",
	.wanted = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask; drop_mask; fmul 0.95", .if_refused = "fmul 0.95",
	.end = EITHER, .other_history = TRUE)
SEQ(canvas_undone_after_a_script_turned_the_layer,
	.before = "load a.fit; flis_promote -name=A; flis_canvas_resize -w=50 -h=40 -dx=1 -dy=2; !rotate 90 -nocrop", .edit = "undo",
	.wanted = "load a.fit; flis_promote -name=A; !rotate 90 -nocrop", .end = EITHER)
SEQ(mask_step_undone_at_an_insertion_point,
	.before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0; flis_editat #arith.neg; mask_threshold -lo=0.3 -hi=0.6",
	.edit = "undo", .after = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0", .end = RIGHT)

/* the pixels of the insertion point come and go, the image keeps its keywords */
SEQ(insertion_point_cancelled, .before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; flis_editat #arith.neg", .edit = "flis_editat cancel",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; neg", .end = RIGHT)
SEQ(insertion_point_used, .before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; fmul 0.5; neg", .end = RIGHT)

SEQ(control_masked_step_after_the_changed_one, .before = "load a.fit; flis_promote -name=A; fmul 0.8; mask_from_lum; fmul 0.9 -mask", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; mask_from_lum; fmul 0.9 -mask", .end = RIGHT)

/* ---- linked duplicates --------------------------------------------------- */

/* Made at the insertion point, where the source is without its last step */
#define AT_POINT(name, how) \
	SEQ(name, .before = "load a.fit; flis_promote -name=A; fmul 0.75; neg; flis_editat #arith.neg", .edit = "flis_duplicate A -linked", \
		.after = "flis_editat " how "; " AMENDED, \
		.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; flis_duplicate A -linked; flis_active_layer 1; neg", \
		.if_refused = "flis_editat " how "; " AMENDED, .end = EITHER, .other_history = TRUE)
AT_POINT(linked_at_an_insertion_point_cancelled, "cancel")
AT_POINT(linked_at_an_insertion_point_done, "done")
SEQ(control_linked, .before = "load a.fit; flis_promote -name=A; fmul 0.75; flis_duplicate A -linked; flis_active_layer 1; neg", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; flis_duplicate A -linked; flis_active_layer 1; neg", .end = RIGHT)

/* The number of a mask that is gone is not given to a new layer */
SEQ(new_layer_after_the_mask_of_a_linked_duplicate,
	.before = "load mono.fit; flis_promote -name=A; mask_from_channel -channel=0; flis_duplicate A -linked; undo; save_and_open;"
		"flis_duplicate 1; fmul 0.8", .edit = AMENDED,
	.wanted = "load mono.fit; flis_promote -name=A; flis_duplicate A -linked; flis_duplicate 1; fmul 0.5", .end = RIGHT, .other_history = TRUE)
#define REMOVED "load a.fit; flis_addlayer b.fit -name=B; mask_from_channel -channel=0 -layermask=1; fmul 0.9 -mask; flis_movelayer 1 -top;" \
	"flis_duplicate 1 -linked; flis_removelayer @3; "
SEQ(new_layer_after_a_linked_duplicate_was_removed, .before = REMOVED "save_and_open", .edit = "flis_duplicate B -linked",
	.wanted = REMOVED "flis_duplicate B -linked", .end = RIGHT, .other_history = TRUE)

/* the keywords of the duplicate, here the binning */
SEQ(linked_duplicate_of_a_merged_image, .before = AB "flis_flatten; flis_duplicate @1 -linked; mirrorx", .edit = AMENDED,
	.wanted = AB_CHANGED "flis_flatten; flis_duplicate @1 -linked; mirrorx", .end = RIGHT)

/* ---- compositing steps and layers matched to each other ------------------ */

#define GONE "flis_addlayer b.fit -name=B; "
SEQ(tint_of_a_removed_layer_changed,
	.before = "load mono.fit; flis_promote -name=A; " GONE "flis_settint A 1 0.5 0.2; flis_removelayer A",
	.edit = "flis_amend #layer.set_tint tinted=1;r=0.7;g=0.5;b=0.2",
	.wanted = "load mono.fit; flis_promote -name=A; " GONE "flis_settint A 0.7 0.5 0.2; flis_removelayer A", .end = EITHER, .other_history = TRUE)
SEQ(visibility_of_a_removed_layer_deleted,
	.before = "load mono.fit; flis_promote -name=A; " GONE "flis_setvisible A off; flis_removelayer A",
	.edit = "flis_hist_delete #layer.set_visible",
	.wanted = "load mono.fit; flis_promote -name=A; " GONE "flis_removelayer A", .end = EITHER)

#define TINTED "load mono.fit; flis_promote -name=A; flis_settint A 1 0.3 0.2; flis_addlayer mono2.fit -name=B; "
SEQ(tint_that_a_match_needs_deleted,
	.before = TINTED "flis_settint B 1 0.3 0.2; flis_settint B 0.8 0.2 0.5; flis_layers_match", .edit = "flis_hist_delete #layer.set_tint:3",
	.end = REFUSED)
#define THREE(tint) TINTED "flis_settint B 0.3 1 0.2; flis_addlayer mono3.fit -name=C; flis_settint C " tint "; flis_layers_match; " \
	"flis_layers_match -subset=1,3"
SEQ(tint_that_the_second_match_needs_changed, .before = THREE("0.2 0.4 1"), .edit = "flis_amend #layer.set_tint:3 tinted=1;r=1;g=0.3;b=0.2",
	.end = REFUSED)
SEQ(control_tint_of_two_matches_changed, .before = THREE("0.2 0.4 1"), .edit = "flis_amend #layer.set_tint:3 tinted=1;r=0.3;g=0.4;b=1",
	.wanted = THREE("0.3 0.4 1"), .end = RIGHT, .other_history = TRUE)
/* values above 1: what is shown after the match is what the history gives */
#define BRIGHT TINTED "flis_addlayer mono3.fit -name=C; flis_settint C 0.2 0.4 1; flis_settint B 0.8 0.2 0.5; flis_layers_match; " \
	"flis_active_layer B; flis_layers_match -subset=2,1; resample 1.3; "
SEQ(match_of_bright_layers, .before = BRIGHT, .edit = "flis_layers_match", .wanted = BRIGHT "flis_layers_match", .end = RIGHT)

/* A layer that a match needs is removed: the others can still be edited, or it was said at that time that
 * they cannot, by more than what the removal of any layer says */
static guint lines_said(void) {
	guint n = 0;
	for (const char *c = said->str; *c; c++)
		n += *c == '\n';
	return n;
}

/* The factors in the record of a match, "i0_s=0.91", are what it gave at that time: they are shown, and replayed only
 * if new ones cannot be calculated (nde_joint.h).  Nobody decided that an edit before it changes them */
static void without_factors(struct seen *s) {
	GRegex *re = g_regex_new(";i[0-9]+_[so]=[^;\\n]*", 0, 0, NULL);
	gchar *t = g_regex_replace(re, s->history, -1, 0, "", 0, NULL);
	g_free(s->history);
	s->history = t;
	g_regex_unref(re);
}

Test(history_sequences, layer_of_a_match_removed) {
	const char *steps[] = { TINTED "flis_settint B 0.3 1 0.2; fmul 0.75; ", TINTED "flis_settint B 0.3 1 0.2; fmul 0.5; " };
	run(steps[0]);
	run("flis_removelayer A");
	const guint usual = lines_said();
	DO("close");
	run(steps[1]);
	run("flis_layers_match; flis_removelayer A");
	struct seen wanted = look();
	DO("close");

	run(steps[0]);
	run("flis_layers_match; flis_removelayer A");
	const gboolean warned = lines_said() > usual;
	gchar *all = everything();
	if (carry_out(AMENDED)) {
		struct seen is = look();
		without_factors(&is);
		without_factors(&wanted);
		compare(&is, &wanted, TRUE, "edited");
		forget(&is);
		expect_replay("edited");
	} else {
		cr_expect(warned, "the removal did not say that the steps of B cannot be changed any more: %s", said->str);
		gchar *now = everything();
		gchar *d = differences(now, all);
		cr_expect_str_empty(d, "refused, but the document has changed:%s", d);
		g_free(d);
		g_free(now);
	}
	g_free(all);
	forget(&wanted);
	save_and_open();
}

/* ---- batch 18: undo and redo with scripts and with layers made later ------ */

/* B-1.  The undo entry of the match has the image from before it, so the crop of the script is undone with it;
 * by hand, two undos give this document */
#define TWO_TINTS TINTED "flis_settint B 0.3 1 0.2; "
#define MATCHED_CROPPED TWO_TINTS "flis_layers_match; !crop 5 6 20 18"
SEQ(match_undone_after_a_script_cropped, .before = MATCHED_CROPPED, .edit = "undo", .wanted = TWO_TINTS, .end = RIGHT)
SEQ(match_undone_and_redone_after_a_script_cropped, .before = MATCHED_CROPPED, .edit = "undo", .after = "redo", .wanted = MATCHED_CROPPED,
	.end = RIGHT)
SEQ(control_match_and_crop_undone, .before = TWO_TINTS "flis_layers_match; crop 5 6 20 18", .edit = "undo", .after = "undo", .wanted = TWO_TINTS,
	.end = RIGHT)

/* B-2, B-4.  Decision 27: a linked duplicate follows undo and redo of its source, so it is what it would be if it
 * had been made without the step; a layer mask is "of the same kind as the pixels".  What cannot be calculated again, a mask
 * from a file or the step of a script (B-9), can separate it, with a message */
#define ONE "load a.fit; flis_promote -name=A; "
#define LINK "; flis_duplicate A -linked"
#define LINKED_AFTER(name, start, step) \
	SEQ(name##_undone, .before = ONE start step LINK, .edit = "undo", .wanted = ONE start LINK, .end = RIGHT, .may_separate = TRUE) \
	SEQ(name##_undone_and_redone, .before = ONE start step LINK, .edit = "undo", .after = "redo", .wanted = ONE start step LINK, .end = RIGHT, \
		.may_separate = TRUE)
LINKED_AFTER(linked_with_a_layer_mask_crop, "flis_setmask A mono.fit; ", "crop 1 1 20 18")
LINKED_AFTER(linked_canvas_turned, "fmul 0.9; ", "flis_canvas_rotate 90")
LINKED_AFTER(linked_script_binned, "", "py: binxy 2")
LINKED_AFTER(control_linked_binned, "", "binxy 2")
SEQ(linked_two_turns_undone_and_redone, .before = ONE "rotate 7; flis_canvas_rotate 90" LINK, .edit = "undo", .after = "undo; redo; redo",
	.wanted = ONE "rotate 7; flis_canvas_rotate 90" LINK, .end = RIGHT)

/* B-5.  "undoing the entry takes back exactly one step" (nde_script_scope.h), and undo gives the state before it */
#define SCRIPTED(name, script) \
	SEQ(name##_undone, .before = ONE "fmul 0.9; " script, .edit = "undo_all", .after = "redo", .wanted = ONE "fmul 0.9", .end = RIGHT) \
	SEQ(name##_undone_and_redone, .before = ONE "fmul 0.9; " script, .edit = "undo_all", .after = "redo_all", .wanted = ONE "fmul 0.9; " script, .end = RIGHT, \
		.mask_unnumbered = TRUE)
SCRIPTED(script_makes_a_mask_and_changes_pixels, "py: mask_from_lum, neg")
SCRIPTED(control_script_changes_pixels_and_makes_a_mask, "py: neg, mask_from_lum")

/* B-3.  A script that saved an undo state and changed nothing has no step (NDE.rst, "Tier C"), and what the user did
 * after it can be undone and done again */
#define WORKED(script) ONE "fmul 0.9; " script "fmul 0.5; offset 100"
SEQ(work_after_a_script_that_changed_nothing, .before = WORKED("py: save; "), .edit = "undo_all", .after = "redo_all", .wanted = WORKED(""), .end = RIGHT)
SEQ(work_after_a_script_that_mirrored_twice, .before = WORKED("py: mirrorx, mirrorx; "), .edit = "undo_all", .after = "redo_all", .wanted = WORKED(""),
	.end = RIGHT)
SEQ(control_work_after_a_script, .before = WORKED("py: save, neg; "), .edit = "undo_all", .after = "redo_all", .wanted = WORKED("py: save, neg; "),
	.end = RIGHT)

/* B-6.  The step is deleted, so the layer is where it was before */
#define TWO "load a.fit; flis_addlayer b.fit -name=B; "
SEQ(turn_of_a_python_script_deleted, .before = TWO "py: rotate 90", .edit = "flis_hist_delete #python.script", .wanted = TWO, .end = RIGHT)
SEQ(control_turn_of_a_script_file_deleted, .before = TWO "!rotate 90", .edit = "flis_hist_delete #geometry.rotation", .wanted = TWO, .end = RIGHT)
SEQ(control_turn_deleted, .before = TWO "rotate 90", .edit = "flis_hist_delete #geometry.rotation", .wanted = TWO, .end = RIGHT)

/* B-7.  A conversion of the profile does not change what the image looks like, and neither does its undo: each layer has the
 * pixels that show the same colour in the profile of the document.  For a duplicate these are those of its source in
 * sRGB, whether it is linked or not.  Or the undo is refused.  Tolerance: COLOUR */
#define COLOUR 1e-4
#define CONVERTED "icc_assign sRGB; icc_convert_to sRGBlinear; "
#define COLOURS(name, start, layer, wanted_layer, ...) \
	SEQ(name##_conversion_undone, .before = start CONVERTED layer, .edit = "undo", .wanted = start "icc_assign sRGB; " wanted_layer, \
		.end = EITHER, .other_history = TRUE, .tolerance = COLOUR) \
	SEQ(name##_conversion_undone_and_redone, .before = start CONVERTED layer, .edit = "undo", .after = "redo", \
		.wanted = start CONVERTED layer, .end = EITHER, .other_history = TRUE, .tolerance = COLOUR, .fixed = TRUE)
COLOURS(linked_duplicate, ONE, "flis_duplicate A -linked", "flis_duplicate A -linked")
COLOURS(separate_duplicate, ONE, "flis_duplicate A", "flis_duplicate A")
COLOURS(tinted_duplicate, "load mono.fit; flis_promote -name=A; flis_settint A 1 0.3 0.2; ", "flis_duplicate A", "flis_duplicate A")
COLOURS(control_no_new_layer, TWO, "", "")
/* its values were those of the linear profile: as_srgb.fit has them calculated for sRGB */
COLOURS(added_layer, ONE, "flis_addlayer b.fit -name=B", "flis_addlayer as_srgb.fit -name=B")

/* A write to a locked layer is refused, so there is nothing to undo */
Test(history_sequences, refused_write_of_a_script_leaves_no_entry) {
	run(ONE "fmul 0.9; flis_setlocked A on");
	gchar *all = everything();
	cr_assert(!carry_out("py: save+write"), "setup: the locked layer was changed");
	gchar *now = everything(), *d = differences(now, all);
	cr_expect_str_empty(d, "refused, but:%s", d);
	g_free(d);
	g_free(now);
	g_free(all);
}

/* B-8.  While the insertion point is open the layer has its earlier size, afterwards the one that its layer mask has */
#define TURNED_MASK "load mono.fit; rotate 90; save turned; close; "
#define MERGED(first) TURNED_MASK "load a.fit; flis_addlayer b.fit -name=B; " first "neg; flis_flatten; rotate 90; flis_setmask @1 turned.fit"
SEQ(layer_mask_after_an_insertion, .before = MERGED("") "; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat done", .wanted = MERGED("fmul 0.5; "),
	.end = RIGHT)
SEQ(layer_mask_after_a_cancelled_insertion, .before = MERGED("") "; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat cancel", .wanted = MERGED(""),
	.end = RIGHT)

/* B-10.  "The live records describe the current pixels" (NDE.rst): pixels that a script wrote, which have no undo entry
 * of their own, are still there after the undo of the mask, or not; a later edit starts from what is there */
Test(history_sequences, written_pixels_after_the_undo_of_a_mask) {
	run(ONE "py: mask_from_lum, write");
	carry_out("undo");
	expect_replay("undone");
	size_t n, m;
	float *before = pixels_now(&n);
	run("fmul 0.5");
	gchar *all = everything();
	if (carry_out("flis_amend #arith.fmul coeff=0.6")) {
		float *after = pixels_now(&m);
		cr_assert_eq(n, m);
		for (size_t i = 0; i < n; i++)
			before[i] *= 0.6f;
		const double by = largest_difference(after, before, n);
		cr_expect_lt(by, 2e-5, "the edit of a later step gives pixels that are wrong by %g", by);
		g_free(after);
	} else {
		gchar *now = everything();
		cr_expect_str_eq(now, all, "refused, but the document has changed");
		cr_expect(said->len > 0, "refused without a message");
		g_free(now);
	}
	g_free(before);
	g_free(all);
}

/* Layers that are aligned already: whether this counts as a failure or as a success without a change, there is nothing to undo
 * and no step ("a failed or aborted operation then leaves no no-op entry", core/undo.h) */
Test(history_sequences, registration_of_aligned_layers_leaves_no_entry) {
	run("load mono.fit; flis_addlayer mono.fit -name=B; boxselect 4 2 32 32");
	gchar *all = everything();
	carry_out("flis_register_layers -method=dft");
	gchar *now = everything(), *d = differences(now, all);
	cr_expect_str_empty(d, "nothing was to be done, but:%s", d);
	g_free(d);
	g_free(now);
	g_free(all);
}

/* ---- batch 19 ------------------------------------------------------------- */

/* E3.  The decision: as soon as a command of a script that can be repeated has an undo entry, this takes back the whole step
 * of the script, to the pixels from before its first write; the next undo takes back what the user did before.
 * A script that only writes and saves no state keeps having none.  Redo gives each state again */
struct moment { gchar *document, *history; };

static struct moment now(void) {
	return (struct moment){ document_text(), history_text() };
}

static void is_as(const struct moment *wanted, const char *when) {
	const struct moment m = now();
	gchar *d = differences(m.document, wanted->document), *h = differences(m.history, wanted->history);
	cr_expect_str_empty(d, "%s:%s", when, d);
	cr_expect_str_empty(h, "%s, history:%s", when, h);
	g_free(d);
	g_free(h);
	g_free(m.document);
	g_free(m.history);
}

/* @entries: how many the script has */
static void script_after_a_step(const char *start, const char *script, guint entries) {
	run(start);
	const struct moment first = now();
	run("fmul 0.9");
	const struct moment before = now();
	const guint n = undos();
	gchar *line = g_strdup_printf("py: %s", script);
	run(line);
	const struct moment end = now();
	cr_assert_str_neq(end.document, before.document, "setup: the script did nothing");
	cr_expect_eq(undos(), n + entries, "%s: %u undo entries, expected %u", script, undos() - n, entries);
	for (int turn = 1; turn <= 2 && entries; turn++) {
		for (guint i = 0; i < entries; i++)
			run("undo");
		is_as(&before, turn == 1 ? "the script undone" : "the script undone, second time");
		run("undo");
		is_as(&first, turn == 1 ? "the step before undone" : "the step before undone, second time");
		run("redo");
		is_as(&before, "the step before done again");
		for (guint i = 0; i < entries; i++)
			run("redo");
		is_as(&end, "all done again");
	}
	g_free(line);
}
#define PLAIN "load a.fit; "
#define SCRIPT_STEP(name, script, entries) \
	Test(history_sequences, name##_plain) { script_after_a_step(PLAIN, script, entries); } \
	Test(history_sequences, name##_layered) { script_after_a_step(ONE, script, entries); }
SCRIPT_STEP(repeatable_script_writes_then_commands, "declare, write, mtf 0 0.3 1, args", 1)
SCRIPT_STEP(repeatable_script_command_between_writes, "declare, write, mtf 0 0.3 1, write, args", 1)
SCRIPT_STEP(control_repeatable_script_only_writes, "declare, write, args", 0)
SCRIPT_STEP(control_repeatable_script_saves_and_writes, "declare, save+write, mtf 0 0.3 1, args", 1)
SCRIPT_STEP(control_repeatable_script_commands_then_writes, "declare, mtf 0 0.3 1, write, args", 1)
SCRIPT_STEP(control_repeatable_script_two_commands, "declare, mtf 0 0.3 1, neg, args", 1)

/* Written after the fix.  The history is shown in between, which ends the step of the script for a moment */
SCRIPT_STEP(repeatable_script_shows_then_commands, "declare, write, show, mtf 0 0.3 1, args", 1)
SCRIPT_STEP(repeatable_script_shows_twice, "declare, write, show, write, show, mtf 0 0.3 1, write, args", 1)
SCRIPT_STEP(repeatable_script_shows_after_the_command, "declare, write, mtf 0 0.3 1, show, write, neg, args", 1)
SCRIPT_STEP(repeatable_script_shows_then_makes_a_mask, "declare, write, show, mask_from_lum, args", 1)
SCRIPT_STEP(repeatable_script_shows_and_goes_on_later, "declare, write, show, args, mtf 0 0.3 1", 1)
/* without the arguments it is an opaque step, as before */
SCRIPT_STEP(repeatable_script_shows_without_arguments, "declare, write, show, mtf 0 0.3 1", 1)
#define WITH_MASKS ONE "flis_setmask A mono.fit -bitpix=32; mask_from_lum; "
Test(history_sequences, repeatable_script_crops_layer_with_masks) { script_after_a_step(WITH_MASKS, "declare, write, crop 4 6 30 20, write, args", 1); }
Test(history_sequences, repeatable_script_makes_another_mask) { script_after_a_step(WITH_MASKS, "declare, write, mask_invert, write, mtf 0 0.3 1, args", 1); }
/* the profile has an entry of its own */
SCRIPT_STEP(repeatable_script_assigns_a_profile, "declare, write, icc_assign srgb, mtf 0 0.3 1, args", 2)
/* the start of its step is not known any more */
SCRIPT_STEP(script_declared_after_it_was_shown, "write, show, declare, args, mtf 0 0.3 1", 0)

/* E4.  Cancelling "leaves the image exactly as it was" (nde_replay.h, nde_edit_at_end()), so the layers have the properties
 * again that they had before; what is recorded has to be what is shown.  As after each edit of the history nothing can be undone
 * (NDE.rst).  After "done" the properties stay */
#define LAYERS TWO_TINTS "flis_setopacity A 0.9; flis_setopacity B 0.8; fmul 0.9; neg"
#define PROPERTIES(layer) "flis_settint " layer " -clear; flis_setopacity " layer " 0.4; flis_setblend " layer " screen; flis_setvisible " layer " off"
#define INSERTED(what) LAYERS "; flis_editat #arith.neg; " what
#define INSERTION(name, what, how, ...) SEQ(name, .before = INSERTED(what), .edit = "flis_editat " how, .end = RIGHT, __VA_ARGS__)
INSERTION(properties_after_a_cancelled_insertion, PROPERTIES("B"), "cancel", .wanted = LAYERS)
INSERTION(properties_and_pixels_after_a_cancelled_insertion, "fmul 0.5; " PROPERTIES("B") "; offset 100", "cancel", .wanted = LAYERS)
INSERTION(other_properties_after_a_cancelled_insertion, PROPERTIES("A"), "cancel", .wanted = LAYERS)
INSERTION(match_after_a_cancelled_insertion, "flis_settint B -clear", "cancel", .after = "flis_layers_match", .wanted = LAYERS "; flis_layers_match")
INSERTION(match_after_a_cancelled_insertion_other_layer, "flis_settint A 0.2 0.3 1", "cancel", .after = "flis_layers_match",
	.wanted = LAYERS "; flis_layers_match")
INSERTION(property_undone_before_the_cancellation, "flis_setopacity B 0.4; flis_setopacity B 0.3; undo; undo; redo", "cancel", .wanted = LAYERS)
INSERTION(control_undo_after_a_cancelled_insertion, "flis_setopacity B 0.4", "cancel", .after = "flis_setopacity B 0.7; fmul 0.8; undo_all; redo_all",
	.wanted = LAYERS "; flis_setopacity B 0.7; fmul 0.8")
INSERTION(control_nothing_after_a_cancelled_insertion, "", "cancel", .wanted = LAYERS)
INSERTION(control_pixels_after_a_cancelled_insertion, "fmul 0.5; offset 100", "cancel", .after = "flis_layers_match", .wanted = LAYERS "; flis_layers_match")
INSERTION(control_properties_after_an_insertion, "fmul 0.5; " PROPERTIES("B"), "done", .other_history = TRUE,
	.wanted = TWO_TINTS "flis_setopacity A 0.9; fmul 0.9; fmul 0.5; neg; " PROPERTIES("B"))
/* no step is inserted then */
INSERTION(control_other_properties_after_an_insertion, PROPERTIES("A"), "done", .other_history = TRUE, .wanted = LAYERS "; " PROPERTIES("A"))

/* Written after the fix.  The layers have what they had before, also if the history alone cannot tell: A had its opacity before the merge */
SEQ(property_of_a_merged_layer_after_a_cancelled_insertion, .edit = "flis_editat cancel", .end = RIGHT,
	.before = "load a.fit; flis_promote -name=A; flis_setopacity A 0.5; flis_addlayer b.fit -name=B; flis_mergedown B; fmul 0.9; neg; "
		"flis_editat #arith.neg; flis_setopacity A 0.3",
	.wanted = "load a.fit; flis_promote -name=A; flis_setopacity A 0.5; flis_addlayer b.fit -name=B; flis_mergedown B; fmul 0.9; neg")

/* The steps cannot be applied, so they go as if they were cancelled */
Test(history_sequences, properties_after_an_insertion_that_fails) {
	run("load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; fmul 0.9; iadd c.fit; neg");
	gchar *layers = document_text(), *steps = history_text();
	run("flis_editat #arith.fmul; fmul 0.5; " PROPERTIES("B") "; " PROPERTIES("A"));
	g_unlink("c.fit");
	cr_assert_not(carry_out("flis_editat done"), "setup: nothing fails without the operand");
	gchar *layers_now = document_text(), *steps_now = history_text();
	cr_expect_str_eq(layers_now, layers);
	cr_expect_str_eq(steps_now, steps);
	g_free(layers); g_free(steps); g_free(layers_now); g_free(steps_now);
}

#if defined(__GLIBC__) && defined(__GLIBC_PREREQ)
#if __GLIBC_PREREQ(2, 33)
#include <malloc.h>

/* E5.  A refused geometry operation gives back its copy of the layer mask: the memory in use does not grow with
 * the number of refusals */
Test(history_sequences, refused_rotation_of_a_layer_with_a_layer_mask_keeps_no_memory) {
	const size_t mask = SW * SH * sizeof(float);
	run(ONE "flis_setmask A mono.fit -bitpix=32; fmul 0.9; neg; flis_editat #arith.neg");
	size_t before = 0;
	for (int i = 0; i < 30; i++) {
		if (i == 10)
			before = mallinfo2().uordblks;
		carry_out("rotate 90");
		cr_assert(strstr(said->str, "cannot be done"), "setup: the rotation is not refused: %s", said->str);
	}
	const long more = (long)mallinfo2().uordblks - (long)before;
	cr_expect_lt(more, (long)(10 * mask), "20 refused rotations keep %ld bytes; the layer mask has %zu", more, mask);
}
#endif
#endif

/* ---- batch 20 ------------------------------------------------------------- */

/* 1.  A command of a script file has no undo entry.  The undo of an earlier step may take the tint back together with its step
 * (as the crop of B-1), or leave both; what is recorded has to be what is shown ("the live records describe the current
 * pixels", NDE.rst), so a match uses the tint that the history has */
#define MONO "load mono.fit; flis_promote -name=A; "
#define TINT_BY_SCRIPT(name, start, script, ...) \
	SEQ(name##_undone, .before = start "fmul 0.8; " script, .edit = "undo", .wanted = start, .or_wanted = start script, .end = RIGHT) \
	SEQ(name##_undone_and_redone, .before = start "fmul 0.8; " script, .edit = "undo", .after = "redo", .wanted = start "fmul 0.8; " script, .end = RIGHT)
TINT_BY_SCRIPT(tint_set_by_a_script, MONO, "!flis_settint A 1 0.5 0.2")
TINT_BY_SCRIPT(tint_changed_by_a_script, MONO "flis_settint A 0.3 1 0.2; ", "!flis_settint A 1 0.5 0.2")
TINT_BY_SCRIPT(tint_cleared_by_a_script, MONO "flis_settint A 0.3 1 0.2; ", "!flis_settint A -clear")
/* the opacity is not in the entry of a step that changed the pixels */
TINT_BY_SCRIPT(control_opacity_set_by_a_script, MONO, "!flis_setopacity A 0.4")
#define THREE_LAYERS "load mono.fit; flis_addlayer mono2.fit -name=B; flis_settint B 0.3 1 0.2; flis_addlayer mono3.fit -name=C; "
SEQ(match_after_the_undo_of_a_step_before_the_tint_of_a_script, .before = THREE_LAYERS "fmul 0.8; !flis_settint C 1 0.5 0.2; undo",
	.edit = "flis_layers_match -subset=2,3", .wanted = THREE_LAYERS "flis_layers_match -subset=2,3",
	.or_wanted = THREE_LAYERS "!flis_settint C 1 0.5 0.2; flis_layers_match -subset=2,3", .end = RIGHT)
/* the tint of another layer has nothing to do with the undone step */
SEQ(control_tint_of_another_layer_set_by_a_script, .before = THREE_LAYERS "fmul 0.8; !flis_settint B 1 0.5 0.2", .edit = "undo",
	.wanted = THREE_LAYERS "!flis_settint B 1 0.5 0.2", .end = RIGHT)
SEQ(control_tint_and_step_undone, .before = MONO "fmul 0.8; flis_settint A 1 0.5 0.2", .edit = "undo", .after = "undo", .wanted = MONO, .end = RIGHT)

/* 2.  A step that moved a layer (its geometry) is changed or deleted after the layer was merged: the merged image is the one of the
 * layer at its place without this step, or with the changed one, and if the merge is then taken back the layer is there.
 * As in "from scratch"; the same without a merge: control_turn_deleted */
#define CROPPED "crop 5 6 20 18; "
#define CROPPED_CHANGED "crop 9 8 20 18; "
#define HALF "flis_setopacity B 0.5; "
#define MERGED_AFTER(name, step, edit_, instead, merge, op) \
	SEQ(name##_merged, .before = TWO HALF step merge, .edit = edit_, .wanted = TWO HALF instead merge, .end = RIGHT, .other_history = TRUE) \
	SEQ(name##_unmerged, .before = TWO HALF step merge "; " edit_, .edit = "flis_hist_delete #" op, .wanted = TWO HALF instead, .end = RIGHT)
#define DOWN "flis_mergedown B", "layer.merge_down"
#define FLAT "flis_flatten", "document.flatten"
#define MERGED_AFTER_(...) MERGED_AFTER(__VA_ARGS__)
MERGED_AFTER_(crop_deleted_after_merge_down, CROPPED, "flis_hist_delete #geometry.crop", "", DOWN)
MERGED_AFTER_(crop_deleted_after_flatten, CROPPED, "flis_hist_delete #geometry.crop", "", FLAT)
MERGED_AFTER_(turn_deleted_after_merge_down, "rotate 90; ", "flis_hist_delete #geometry.rotation", "", DOWN)
MERGED_AFTER_(turn_of_a_script_deleted_after_merge_down, "py: rotate 90; ", "flis_hist_delete #python.script", "", DOWN)
MERGED_AFTER_(crop_changed_after_merge_down, CROPPED, "flis_amend #geometry.crop x=9|y=8|w=20|h=18", CROPPED_CHANGED, DOWN)
MERGED_AFTER_(one_of_two_crops_deleted_after_merge_down, "crop 2 3 40 30; " CROPPED, "flis_hist_delete #geometry.crop", CROPPED, DOWN)
MERGED_AFTER_(control_step_deleted_after_merge_down, CROPPED "fmul 0.8; ", "flis_hist_delete #arith.fmul", CROPPED, DOWN)
MERGED_AFTER_(control_mirror_deleted_after_merge_down, "mirrorx; ", "flis_hist_delete #geometry.mirrorx", "", DOWN)
MERGED_AFTER_(control_moved_and_step_deleted_after_merge_down, "flis_setposition B 5 3; fmul 0.8; ", "flis_hist_delete #arith.fmul",
	"flis_setposition B 5 3; ", DOWN)
MERGED_AFTER_(moved_and_crop_deleted_after_merge_down, "flis_setposition B 5 3; " CROPPED, "flis_hist_delete #geometry.crop",
	"flis_setposition B 5 3; ", DOWN)
/* a linked duplicate that a script turned: turning the canvas afterwards does not hide that it is at the wrong place */
#define COPY TWO "rotate 90 -nocrop; flis_duplicate B -linked; "
SEQ(turn_of_a_linked_duplicate_deleted_after_merge_down, .before = COPY "py: rotate 90; flis_mergedown @3; flis_hist_delete #python.script",
	.edit = "flis_hist_delete #layer.merge_down", .after = "flis_canvas_rotate 90; flis_canvas_rotate 270 -layers",
	.wanted = COPY "flis_canvas_rotate 90; flis_canvas_rotate 270 -layers", .end = RIGHT)

/* 3.  The canvas was changed, then a script wrote pixels (a step without an undo entry), then the change of the canvas is undone:
 * the layer is at its earlier place again and stays there when a later step is edited */
#define SMALL ONE "crop 5 6 20 18; "
#define WRITTEN_AFTER(name, start, canvas, script) \
	SEQ(name, .before = start canvas "; " script "; undo; fmul 0.9", .edit = AMENDED, .wanted = start script "; fmul 0.5", .end = RIGHT) \
	SEQ(name##_redone, .before = start canvas "; " script "; undo; redo; fmul 0.9", .edit = AMENDED, .wanted = start canvas "; " script "; fmul 0.5", \
		.end = RIGHT, .other_history = TRUE)
#define WRITES "py: write"
WRITTEN_AFTER(canvas_turned_script_writes, SMALL, "flis_canvas_rotate 90", WRITES)
WRITTEN_AFTER(canvas_mirrored_script_writes, SMALL, "flis_canvas_mirrorx", WRITES)
WRITTEN_AFTER(canvas_resized_script_writes, SMALL, "flis_canvas_resize -w=60 -h=50 -dx=6 -dy=7", WRITES)
WRITTEN_AFTER(layer_moved_script_writes, SMALL, "flis_setposition A 1 2", WRITES)
WRITTEN_AFTER(control_canvas_resized_script_writes_first_step, ONE, "flis_canvas_resize -w=60 -h=50 -dx=6 -dy=7", WRITES)
WRITTEN_AFTER(control_canvas_turned_script_file, SMALL, "flis_canvas_rotate 90", "!neg")
SEQ(control_canvas_turned_script_writes_nothing_undone, .before = SMALL "flis_canvas_rotate 90; " WRITES "; fmul 0.9", .edit = AMENDED,
	.wanted = SMALL "flis_canvas_rotate 90; " WRITES "; fmul 0.5", .end = RIGHT)
SEQ(canvas_turned_script_writes_flattened, .before = SMALL "flis_canvas_rotate 90; " WRITES "; undo", .edit = "flis_flatten",
	.wanted = SMALL WRITES "; flis_flatten", .end = RIGHT)

/* ---- batch 20, written after the fixes ------------------------------------ */

/* 2.  The same with a layer mask, a group, a registration, a duplicate, two merges, and a turn by a script before the deleted step */
#define ONE_DELETED(name, start, step, id, instead, merge) \
	SEQ(name, .before = start step merge, .edit = "flis_hist_delete #" id, .wanted = start instead merge, .end = RIGHT, .other_history = TRUE)
#define MASKED TWO "mask_from_channel -channel=0 -layermask=1; " HALF
ONE_DELETED(crop_of_a_layer_with_a_mask_deleted_merged, MASKED, CROPPED, "geometry.crop", "", "flis_mergedown B")
SEQ(crop_of_a_layer_with_a_mask_deleted_unmerged, .before = MASKED CROPPED "flis_mergedown B; flis_hist_delete #geometry.crop", .edit = "flis_hist_delete #layer.merge_down",
	.wanted = MASKED, .end = RIGHT)
#define GROUPED TWO HALF "flis_addgroup -name=G; flis_setgroup @1 G; flis_setgroup B G; flis_active_layer B; "
ONE_DELETED(crop_of_a_layer_in_a_group_deleted_merged, GROUPED, CROPPED, "geometry.crop", "", "flis_mergegroup G")
ONE_DELETED(crop_of_a_grouped_layer_deleted_flattened, GROUPED, CROPPED, "geometry.crop", "", "flis_flatten")
/* two images of the same stars, big enough for the registration */
static void write_stars(const char *name, double dx, double dy) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, 300, 240, 1, DATA_FLOAT), 0);
	for (int i = 0; i < 300 * 240; i++)
		f->fdata[i] = 0.05f;
	for (int k = 0; k < 40; k++) {
		const double cx = 20 + (k * 97) % 260 + dx, cy = 20 + (k * 61) % 200 + dy;
		for (int y = MAX(0, cy - 8); y < MIN(240, cy + 9); y++)
			for (int x = MAX(0, cx - 8); x < MIN(300, cx + 9); x++)
				f->fdata[y * 300 + x] += (0.3 + 0.01 * k) * exp(-((x - cx) * (x - cx) + (y - cy) * (y - cy)) / 5.);
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}
#define STARS "load stars.fit; flis_promote -name=A; flis_addlayer stars2.fit -name=B; flis_setposition B 4 6; " HALF
/* not with SEQ: "0 failed", which the registration says, is a failure there */
Test(history_sequences, registration_deleted_after_flatten, .timeout = 60) {
	write_stars("stars.fit", 0., 0.);
	write_stars("stars2.fit", 15., 9.);
	run(STARS "flis_flatten");
	struct seen merged = look();
	DO("close");
	run(STARS);
	struct seen layers = look();
	run("boxselect 80 50 128 128");
	cr_assert_eq(do_and_wait("flis_register_layers -method=dft -ref=A"), 0, "setup: %s", said->str);
	run("flis_flatten; flis_hist_delete #flis.register");
	struct seen is = look();
	compare(&is, &merged, FALSE, "registration deleted");
	forget(&is);
	expect_replay("registration deleted");
	run("flis_hist_delete #document.flatten");
	is = look();
	compare(&is, &layers, FALSE, "and the merge");
	forget(&is);
	forget(&merged);
	forget(&layers);
}
#define PAIR(step) TWO step "flis_duplicate B -linked; flis_setopacity @3 0.5; "
SEQ(crop_of_the_source_of_a_merged_duplicate_deleted, .before = PAIR(CROPPED) "flis_mergedown @3", .edit = "flis_hist_delete #geometry.crop",
	.wanted = PAIR("") "flis_mergedown @3", .end = RIGHT, .other_history = TRUE)
#define THEN_C "flis_addlayer c.fit -name=C; flis_setopacity C 0.5; "
ONE_DELETED(crop_deleted_after_two_merges, TWO HALF, CROPPED, "geometry.crop", "", "flis_mergedown B; " THEN_C "flis_mergedown C")
ONE_DELETED(crop_deleted_after_a_merge_a_turn_and_a_merge, TWO HALF, CROPPED, "geometry.crop", "", "flis_flatten; rotate 90; " THEN_C "flis_flatten")
SEQ(crop_deleted_after_two_merges_unmerged, .before = TWO HALF CROPPED "flis_flatten; " THEN_C "flis_flatten; flis_hist_delete #geometry.crop",
	.edit = "flis_hist_delete #document.flatten:2", .after = "flis_hist_delete #document.flatten", .wanted = TWO HALF THEN_C, .end = RIGHT, .other_history = TRUE)
#define MERGED_TURNED "flis_flatten; " THEN_C "flis_active_layer @1; "
ONE_DELETED(crop_of_a_merged_image_deleted_after_a_merge, TWO HALF MERGED_TURNED, CROPPED, "geometry.crop", "", "flis_flatten")
#define SCRIPT_TURNED "py: rotate 90; "
ONE_DELETED(crop_deleted_after_the_turn_of_a_script_merged, TWO HALF, SCRIPT_TURNED "crop 5 6 20 18; ", "geometry.crop", SCRIPT_TURNED, "flis_mergedown B")
SEQ(crop_deleted_after_the_turn_of_a_script, .before = TWO SCRIPT_TURNED "crop 5 6 20 18", .edit = "flis_hist_delete #geometry.crop", .wanted = TWO SCRIPT_TURNED,
	.end = RIGHT)
SEQ(crop_changed_after_two_merges, .before = TWO HALF CROPPED "flis_mergedown B; " THEN_C "flis_mergedown C", .edit = "flis_amend #geometry.crop x=9|y=8|w=20|h=18",
	.wanted = TWO HALF CROPPED_CHANGED "flis_mergedown B; " THEN_C "flis_mergedown C", .end = RIGHT, .other_history = TRUE)
/* 3.  Several scripts, undone and carried out again, twice */
SEQ(canvas_turned_two_scripts_write_undone_twice, .before = SMALL "flis_canvas_rotate 90; flis_canvas_mirrorx; " WRITES "; undo; undo; redo; undo; fmul 0.9",
	.edit = AMENDED, .wanted = SMALL WRITES "; fmul 0.5", .end = RIGHT)
SEQ(canvas_turned_two_scripts_write_redone, .before = SMALL "flis_canvas_rotate 90; flis_canvas_mirrorx; " WRITES "; undo; undo; redo; redo; fmul 0.9",
	.edit = AMENDED, .wanted = SMALL "flis_canvas_rotate 90; flis_canvas_mirrorx; " WRITES "; fmul 0.5", .end = RIGHT, .other_history = TRUE)
/* ---- batch 21 ------------------------------------------------------------- */

/* K1.  One undo takes back the whole script, whatever its first command was: pixels, layer mask, place, history.  Redo gives all of
 * it again (NDE.rst: a script is one step; E3 for a script that can be repeated).  The commands after the first one mirror or turn
 * the layer, and its layer mask with it */
#define LMASK ONE "flis_setmask A mono.fit -bitpix=32; "
#define SCRIPT_UNDONE(name, start, script) Test(history_sequences, name) { script_after_a_step(start, script, 1); }
SCRIPT_UNDONE(script_stretches_and_mirrors, LMASK, "autostretch, mirrorx")
SCRIPT_UNDONE(script_stretches_and_turns_over, LMASK, "mtf 0 0.3 1, rotatepi")
SCRIPT_UNDONE(script_stretches_and_rotates, LMASK, "mtf 0 0.3 1, rotate 7")
SCRIPT_UNDONE(script_stretches_and_mirrors_moved_layer, LMASK "flis_setposition A 5 3; ", "mtf 0 0.3 1, mirrorx")
SCRIPT_UNDONE(script_stretches_and_mirrors_mask_from_the_image, ONE "mask_from_lum -layermask=1; ", "mtf 0 0.3 1, mirrorx")
SCRIPT_UNDONE(script_saves_a_state_and_mirrors, LMASK, "save, mirrorx")
SCRIPT_UNDONE(script_saves_a_state_writes_and_mirrors, LMASK, "save+write, mirrorx")
/* a script that can be repeated */
SCRIPT_UNDONE(repeatable_script_saves_a_state_and_mirrors, LMASK, "declare, save, mirrorx, args")
SCRIPT_UNDONE(repeatable_script_saves_a_state_stretches_and_mirrors, LMASK, "declare, save, mtf 0 0.3 1, mirrorx, args")
SCRIPT_UNDONE(repeatable_script_saves_a_state_writes_and_mirrors, LMASK, "declare, save+write, mirrorx, args")
/* these have another size afterwards */
SCRIPT_UNDONE(control_script_stretches_and_turns, LMASK, "mtf 0 0.3 1, rotate 90")
SCRIPT_UNDONE(control_script_stretches_and_crops, LMASK, "mtf 0 0.3 1, crop 4 6 30 20")
/* the geometry comes first */
SCRIPT_UNDONE(control_script_mirrors_and_stretches, LMASK, "mirrorx, mtf 0 0.3 1")
SCRIPT_UNDONE(control_script_turns_and_stretches, LMASK, "rotate 90, mtf 0 0.3 1")
SCRIPT_UNDONE(control_script_stretches_and_mirrors_no_layer_mask, ONE, "mtf 0 0.3 1, mirrorx")
SCRIPT_UNDONE(control_script_stretches_and_mirrors_plain_image, PLAIN "mask_from_lum; ", "mtf 0 0.3 1, mirrorx")
/* here the entry has the image from before the first write or command */
SCRIPT_UNDONE(control_repeatable_script_stretches_and_mirrors, LMASK, "declare, mtf 0 0.3 1, mirrorx, args")
SCRIPT_UNDONE(control_repeatable_script_writes_stretches_and_mirrors, LMASK, "declare, write, mtf 0 0.3 1, mirrorx, args")

static void write_with_row_order(const char *name, const char *row_order, gboolean solved) {
	static const struct { const char *key; double value; } solution[] = { { "CRVAL1", 80. }, { "CRVAL2", 41. }, { "CRPIX1", 20.3 }, { "CRPIX2", 16.7 },
		{ "CD1_1", -3e-4 }, { "CD1_2", 1e-5 }, { "CD2_1", 1e-5 }, { "CD2_2", 3e-4 }, { "EQUINOX", 2000. } };
	fitsfile *f;
	int status = 0;
	write_start_image(name, 0, 3);
	fits_open_file(&f, name, READWRITE, &status);
	fits_update_key(f, TSTRING, "ROWORDER", (char *)row_order, "", &status);
	if (solved) {
		fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN", "", &status);
		fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN", "", &status);
		for (guint i = 0; i < G_N_ELEMENTS(solution); i++) {
			double v = solution[i].value;
			fits_update_key(f, TDOUBLE, solution[i].key, &v, "", &status);
		}
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s", name);
}

/* What a mirror changes in the header */
static gchar *row_order_and_solution(void) {
	const struct wcsprm *w = gfit->keywords.wcslib;
	return g_strdup_printf("rows '%s' reference pixel %.6f %.6f", gfit->keywords.row_order, w ? w->crpix[0] : 0., w ? w->crpix[1] : 0.);
}

Test(history_sequences, control_script_stretches_and_mirrors_solved_image) {
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	run("load solved.fit; flis_promote -name=A; flis_setmask A mono.fit -bitpix=32");
	gchar *before = row_order_and_solution();
	run("py: mtf 0 0.3 1, mirrorx");
	gchar *after = row_order_and_solution();
	cr_assert_str_neq(before, after, "setup: the mirror changed no keyword");
	run("undo");
	gchar *undone = row_order_and_solution();
	run("redo");
	gchar *redone = row_order_and_solution();
	cr_expect_str_eq(undone, before);
	cr_expect_str_eq(redone, after);
	g_free(before); g_free(after); g_free(undone); g_free(redone);
}

/* K2.  As E3, with an image that a mask or a linked duplicate was made from, which keeps its earlier states: one undo takes back
 * all that the script did, also what it wrote before the history was shown */
#define SHOWN(name, start) \
	SCRIPT_UNDONE(repeatable_script_shown_##name, start, "declare, write, show, mtf 0 0.3 1, args") \
	SCRIPT_UNDONE(repeatable_script_shown_and_mirrored_##name, start, "declare, write, show, mirrorx, args") \
	SCRIPT_UNDONE(control_repeatable_script_not_shown_##name, start, "declare, write, mtf 0 0.3 1, args")
SHOWN(layer_mask_from_the_image, ONE "mask_from_lum -layermask=1; ")
SHOWN(mask_from_the_image, ONE "mask_from_lum; ")
SHOWN(mask_from_a_plain_image, PLAIN "mask_from_lum; ")
SHOWN(linked_duplicate, ONE "flis_duplicate A -linked; flis_active_layer 1; ")
SCRIPT_UNDONE(repeatable_script_shown_twice_mask_from_the_image, ONE "mask_from_lum; ", "declare, write, show, write, show, mtf 0 0.3 1, write, args")
SCRIPT_UNDONE(repeatable_script_shown_and_makes_another_mask, ONE "mask_from_lum; ", "declare, write, show, mask_from_lum, write, args")
SCRIPT_UNDONE(control_repeatable_script_shown_other_layer_mask, LMASK, "declare, write, show, mirrorx, args")
SCRIPT_UNDONE(control_repeatable_script_shown_separate_duplicate, ONE "flis_duplicate A; flis_active_layer 1; ", "declare, write, show, mtf 0 0.3 1, args")
SCRIPT_UNDONE(control_repeatable_script_shown_merged, TWO "flis_setopacity B 0.5; flis_mergedown B; ", "declare, write, show, mtf 0 0.3 1, args")
SCRIPT_UNDONE(control_repeatable_script_shown_flattened, TWO "flis_setopacity B 0.5; flis_flatten; ", "declare, write, show, mtf 0 0.3 1, args")
/* the mask is that of the image before the script, also when it is made again */
#define FROM_IMAGE(coeff, mask) ONE "fmul " coeff "; " mask
#define MASK_STAYS(name, mask, show) \
	SEQ(name, .before = FROM_IMAGE("0.8", mask) "; py: declare, write, " show "mtf 0 0.3 1, args; undo", .edit = AMENDED, \
		.wanted = FROM_IMAGE("0.5", mask), .end = RIGHT)
MASK_STAYS(layer_mask_after_the_undo_of_a_shown_script, "mask_from_lum -layermask=1", "show, ")
MASK_STAYS(mask_after_the_undo_of_a_shown_script, "mask_from_lum", "show, ")
MASK_STAYS(control_layer_mask_after_the_undo_of_a_script, "mask_from_lum -layermask=1", "")
MASK_STAYS(control_mask_after_the_undo_of_a_script, "mask_from_lum", "")

/* K3.  "The live records describe the current pixels" (NDE.rst): a script made the layer RGB, which has no tint, and then mono again.
 * Whatever is calculated later has no tint, either: as if the layer had never had one.  Its steps may differ */
#define TINTED_BY(tint_of_b) "load mono.fit; flis_promote -name=A; fmul 0.5; flis_addlayer mono2.fit -name=B; flis_addlayer mono3.fit -name=C; " \
	"flis_settint A 1 0.3 0.2; flis_settint C 0.2 0.6 1; " tint_of_b "flis_active_layer 2; "
#define ALL_TINTED TINTED_BY("flis_settint B 0.3 1 0.2; ")
#define B_UNTINTED TINTED_BY("")
#define LOSES_TINT "py: write3; py: write1; "
#define DELETED "flis_hist_delete #arith.fmul"
#define TINT_LOST(name, script, work, edit_) \
	SEQ(name, .before = ALL_TINTED script work, .edit = edit_, .wanted = B_UNTINTED script work "; " edit_, .end = RIGHT, .other_history = TRUE)
TINT_LOST(tint_lost_in_a_script_match_step_deleted, LOSES_TINT, "flis_layers_match", DELETED)
TINT_LOST(tint_lost_in_a_script_match_step_changed, LOSES_TINT, "flis_layers_match", "flis_amend #arith.fmul coeff=0.7")
TINT_LOST(tint_lost_in_a_script_match_opened, LOSES_TINT, "flis_layers_match; save_and_open", DELETED)
TINT_LOST(tint_lost_in_a_script_opened_match, LOSES_TINT, "save_and_open; flis_layers_match", DELETED)
TINT_LOST(tint_lost_in_a_script_with_states_match, "py: save+write3; py: save+write1; ", "flis_layers_match", DELETED)
TINT_LOST(tint_lost_in_one_script_match, "py: save+write3, save+write1; ", "flis_layers_match", DELETED)
TINT_LOST(tint_lost_in_a_script_redone_match, "py: save+write3; py: save+write1; ", "undo; undo; redo; redo; flis_layers_match", DELETED)
TINT_LOST(control_tint_lost_in_a_script_flatten, LOSES_TINT, "flis_flatten", DELETED)
TINT_LOST(control_tint_lost_in_a_script_merge_down, LOSES_TINT, "flis_mergedown B", DELETED)
TINT_LOST(control_tint_lost_in_a_script_still_rgb, "py: write3; ", "flis_flatten", DELETED)
TINT_LOST(control_tint_lost_and_set_again, LOSES_TINT, "flis_settint B 1 0.2 0.9; flis_layers_match", DELETED)
/* the undo of the script brings the tint back, redo removes it */
SEQ(control_tint_lost_in_a_script_undone, .before = ALL_TINTED "py: save+write3", .edit = "undo", .wanted = ALL_TINTED, .end = RIGHT)
SEQ(control_tint_lost_in_a_script_redone, .before = ALL_TINTED "py: save+write3; undo", .edit = "redo", .wanted = B_UNTINTED "py: save+write3",
	.end = RIGHT, .other_history = TRUE)
SEQ(control_tint_lost_in_a_script_undone_match, .before = ALL_TINTED "py: save+write3; py: save+write1; undo; undo; flis_layers_match", .edit = DELETED,
	.wanted = ALL_TINTED "flis_layers_match; " DELETED, .end = RIGHT)
/* a mono image keeps its tint */
SEQ(control_tint_kept_by_a_script, .before = ALL_TINTED "py: write; flis_layers_match", .edit = DELETED,
	.wanted = TINTED_BY("flis_settint B 0.3 1 0.2; flis_active_layer 2; py: write; ") "flis_layers_match; " DELETED, .end = RIGHT, .other_history = TRUE)

/* The step of the script is deleted.  Whether the tint is there again or not, what is calculated is what is shown */
Test(history_sequences, tint_lost_in_a_script_that_is_deleted) {
	#define THEN_MATCHED "flis_layers_match; " DELETED
	run(ALL_TINTED "py: save+write3; flis_hist_delete #python.script");
	const flis_layer_t *b = g_slist_nth_data(com.uniq->layers, 1);
	const gboolean tinted = b->has_tint;
	run(THEN_MATCHED);
	struct seen is = look();
	DO("close");
	run(tinted ? ALL_TINTED THEN_MATCHED : B_UNTINTED THEN_MATCHED);
	struct seen wanted = look();
	compare(&is, &wanted, FALSE, tinted ? "the tint is there again" : "the tint is not there");
	forget(&is);
	forget(&wanted);
}

/* K4.  The decision of batch 18: a script that changed nothing leaves no entry and the redo list as it was, unless its entry would
 * bring something back, as keywords or the plate solution */
static void changes_nothing(const char *start, const char *script) {
	write_with_row_order("top.fit", "TOP-DOWN", FALSE);
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	run(start);
	run("fmul 0.9; neg; undo");
	gchar *all = everything(), *keys = row_order_and_solution();
	run(script);
	gchar *is = everything(), *keys_now = row_order_and_solution(), *d = differences(is, all);
	cr_assert_str_eq(keys_now, keys, "setup: the script changed the header");
	cr_expect_str_empty(d, "%s:%s", script, d);
	g_free(d); g_free(is); g_free(all); g_free(keys); g_free(keys_now);
}
#define CHANGES_NOTHING(name, start, script) Test(history_sequences, name) { changes_nothing(start, script); }
/* the solution is the same except for the rounding of the last digit */
CHANGES_NOTHING(script_turns_over_twice_solved_image, "load solved.fit; flis_promote -name=A; ", "py: rotatepi, rotatepi")
CHANGES_NOTHING(script_turns_and_turns_back_solved_image, "load solved.fit; flis_promote -name=A; ", "py: rotate 90, rotate 270")
CHANGES_NOTHING(control_script_mirrors_twice, "load top.fit; flis_promote -name=A; ", "py: mirrorx, mirrorx")
CHANGES_NOTHING(control_script_mirrors_twice_plain_image, "load top.fit; ", "py: mirrorx, mirrorx")
CHANGES_NOTHING(control_script_mirrors_twice_layer_mask, "load top.fit; flis_promote -name=A; flis_setmask A mono.fit -bitpix=32; ", "py: mirrorx, mirrorx")
CHANGES_NOTHING(control_script_mirrors_twice_solved_image, "load solved.fit; flis_promote -name=A; ", "py: mirrorx, mirrorx")
CHANGES_NOTHING(control_repeatable_script_mirrors_twice, "load top.fit; flis_promote -name=A; ", "py: declare, mirrorx, mirrorx, args")
CHANGES_NOTHING(control_script_turns_over_twice, "load top.fit; flis_promote -name=A; ", "py: rotatepi, rotatepi")

/* a.fit has no ROWORDER.  After two mirrors it has one, so there is something to undo */
Test(history_sequences, control_script_mirrors_twice_no_row_order) {
	run(ONE "fmul 0.9");
	const guint n = undos();
	gchar *before = row_order_and_solution(), *all = everything();
	run("py: mirrorx, mirrorx");
	gchar *after = row_order_and_solution();
	if (strcmp(before, after)) {
		cr_assert_eq(undos(), n + 1, "the script changed a keyword, and this cannot be undone");
		run("undo");
		gchar *undone = row_order_and_solution();
		cr_expect_str_eq(undone, before);
		g_free(undone);
	} else {
		gchar *is = everything();
		cr_expect_str_eq(is, all);
		g_free(is);
	}
	g_free(before); g_free(after); g_free(all);
}

/* L1.  A linked duplicate has the masks that it was made with.  The undo of an earlier step of its source changes the duplicate, too: then
 * its masks are those of the source, or the duplicate is told to be separate and keeps what it had, or the undo is refused with a
 * message (batch 18).  A mask is not lost in either case, and after redo each layer has all that it had before.  The last step here is one
 * of a script file, which has no undo entry */
struct masks { int n; int item[8]; gchar *of[8][2]; gboolean active[8][2]; };	/* of the processing mask and the layer mask */

static struct masks masks_now(void) {
	struct masks m = { 0 };
	for (GSList *l = com.uniq->layers; l; l = l->next, m.n++) {
		const flis_layer_t *y = l->data;
		const fits *f = y->fit;
		cr_assert_lt(m.n, 8);
		m.item[m.n] = y->item_id;
		m.of[m.n][0] = f->mask ? mask_text(f->mask->data, f->mask->bitpix, (size_t)f->rx * f->ry) : NULL;
		m.active[m.n][0] = f->mask && f->mask_active;
		if (y->lmask)
			cr_expect(y->lmask->w == f->rx && y->lmask->h == f->ry, "'%s' has a layer mask of another size", y->layer_name);
		m.of[m.n][1] = y->lmask ? mask_text(y->lmask->data, y->lmask->bitpix, y->lmask->w * y->lmask->h) : NULL;
		m.active[m.n][1] = y->lmask && y->lmask_active;
	}
	return m;
}

static void forget_masks(struct masks *m) {
	for (int i = 0; i < m->n; i++) {
		g_free(m->of[i][0]);
		g_free(m->of[i][1]);
	}
}

/* Each layer has the masks of @was, its own or those of the source as it is now */
static void no_mask_is_lost(const struct masks *was, const char *when) {
	struct masks m = masks_now();
	int source = 0;
	while (source < m.n && m.item[source] != 1)
		source++;
	cr_assert(m.n == was->n && source < m.n, "setup: the layers");
	for (int i = 0; i < m.n; i++) {
		for (int k = 0; k < 2; k++) {
			const char *what = k ? "layer mask" : "processing mask";
			if (!was->of[i][k])
				continue;
			cr_expect(m.of[i][k], "%s: layer %d has lost its %s", when, m.item[i], what);
			if (!m.of[i][k])
				continue;
			cr_expect(!strcmp(m.of[i][k], was->of[i][k]) || !g_strcmp0(m.of[i][k], m.of[source][k]),
					"%s: the %s of layer %d is neither the one that it had nor that of its source", when, what, m.item[i]);
			cr_expect_eq(m.active[i][k], was->active[i][k], "%s: the %s of layer %d is %s now", when, what, m.item[i], m.active[i][k] ? "on" : "off");
		}
	}
	forget_masks(&m);
}

static void masks_follow(const char *lines) {
	run(lines);
	struct masks was = masks_now();
	struct seen before = look();
	gchar *all = everything();
	const gboolean done = carry_out("undo");
	if (!done) {
		gchar *now = everything(), *d = differences(now, all);
		cr_expect_str_empty(d, "refused, but the document has changed:%s", d);
		cr_expect(said->len > 0, "refused without a message");
		g_free(d);
		g_free(now);
	} else {
		gboolean separate = strstr(said->str, "separate") != NULL;
		no_mask_is_lost(&was, "undone");
		expect_replay("undone");
		run("redo");
		separate |= strstr(said->str, "separate") != NULL;
		no_mask_is_lost(&was, "done again");
		if (!separate) {
			struct seen is = look();
			compare(&is, &before, TRUE, "done again");
			forget(&is);
		}
	}
	struct masks end = masks_now();
	save_and_open();
	no_mask_is_lost(&end, "saved and opened");
	save_and_open();
	no_mask_is_lost(&end, "saved and opened twice");
	expect_replay("saved and opened");
	forget_masks(&was);
	forget_masks(&end);
	forget(&before);
	g_free(all);
}
#define MASKS_FOLLOW(name, lines) Test(history_sequences, name) { masks_follow(ONE lines); }
#define FILE_MASK "flis_setmask A mono.fit -bitpix=32; "
#define LINKED "flis_duplicate 1 -linked; "
#define TURN_ALL "flis_canvas_rotate 90 -layers; "
#define IN_SCRIPT "!gauss 0.7"
/* one duplicate, the layer mask comes from a file */
MASKS_FOLLOW(layer_mask_of_a_linked_duplicate_mirror_undone, FILE_MASK "mirrorx; " LINKED IN_SCRIPT)
MASKS_FOLLOW(layer_mask_of_a_linked_duplicate_turn_undone, FILE_MASK "rotate 90; " LINKED IN_SCRIPT)
MASKS_FOLLOW(layer_mask_of_a_linked_duplicate_crop_undone, FILE_MASK "crop 2 3 20 18; " LINKED IN_SCRIPT)
MASKS_FOLLOW(layer_mask_of_a_linked_duplicate_canvas_turn_undone, FILE_MASK TURN_ALL LINKED IN_SCRIPT)
/* one duplicate is older than the step, its masks come from the image */
MASKS_FOLLOW(mask_of_an_older_linked_duplicate_canvas_turn_undone, "mask_from_lum; " LINKED TURN_ALL LINKED IN_SCRIPT)
MASKS_FOLLOW(layer_mask_of_an_older_linked_duplicate_canvas_turn_undone, "mask_from_lum -layermask=1; " LINKED TURN_ALL LINKED IN_SCRIPT)
MASKS_FOLLOW(both_masks_of_a_linked_duplicate_canvas_turn_undone,
	"mask_from_channel -channel=0 -layermask=1; mask_from_lum -bitdepth=16; save_and_open; " LINKED TURN_ALL LINKED IN_SCRIPT)
MASKS_FOLLOW(masks_of_a_duplicate_of_a_linked_duplicate, FILE_MASK "mirrorx; " LINKED "flis_duplicate 2 -linked; " IN_SCRIPT)
/* nothing without an undo entry comes after the duplicate */
MASKS_FOLLOW(control_masks_of_linked_duplicates_no_later_step, FILE_MASK "mask_from_lum; " LINKED TURN_ALL LINKED)
MASKS_FOLLOW(control_masks_of_a_linked_duplicate_step_of_a_python_script, "mask_from_lum; mirrorx; " LINKED "py: gauss 0.7; undo")
MASKS_FOLLOW(control_masks_of_a_linked_duplicate_step_by_hand, FILE_MASK "mirrorx; " LINKED "gauss 0.7; undo")
MASKS_FOLLOW(control_masks_of_a_separate_duplicate, FILE_MASK "mirrorx; flis_duplicate 1; " IN_SCRIPT)
MASKS_FOLLOW(control_masks_of_a_linked_duplicate_masks_from_the_image, "mask_from_lum; mask_from_channel -channel=0 -layermask=1; mirrorx; " LINKED IN_SCRIPT)

/* L2.  Steps are inserted into the history of a layer that was merged since, so the merged image shows this layer for the time being.
 * Afterwards it shows itself again, and no other layer has changed: which one is active in the end does not matter.  What a
 * duplicate that was made in between has, the insertion point or the merged image, is not decided: both are right.  Or the command
 * is refused at an insertion point with a message */
static void insertion_leaves_the_layers(const char *start, const char *command, const char *end) {
	int item[8];
	run(start);
	struct seen was = look();
	int n = 0;
	for (GSList *l = com.uniq->layers; l; l = l->next)
		item[n++] = ((flis_layer_t *)l->data)->item_id;
	run("flis_editat #arith.neg");
	struct seen fresh = { 0 };
	gchar **l = g_strsplit(command, ";", -1);
	for (int i = 0; l[i]; i++)
		if (!carry_out(g_strstrip(l[i])))
			cr_expect(said->len > strlen("Running command: \n") + strlen(l[i]), "\"%s\" is refused without a message", l[i]);
	g_strfreev(l);
	fresh = look();
	int fresh_item[8], m = 0;
	for (GSList *x = com.uniq->layers; x; x = x->next)
		fresh_item[m++] = ((flis_layer_t *)x->data)->item_id;
	run(end);
	for (int round = 0; round < 2; round++) {
		const char *when = round ? "saved and opened" : end;
		struct seen is = look();
		int k = 0;
		cr_assert_eq(is.n, m, "%s: %d layers instead of %d", when, is.n, m);
		for (GSList *x = com.uniq->layers; x; x = x->next, k++) {
			const flis_layer_t *y = x->data;
			int old = 0;
			while (old < n && item[old] != y->item_id)
				old++;
			if (old < n) {
				cr_expect_eq(is.len[k], was.len[old], "%s: '%s' has another size", when, y->layer_name);
				if (is.len[k] == was.len[old])
					cr_expect_lt(largest_difference(is.pix[k], was.pix[old], is.len[k]), 2e-5, "%s: '%s' has other pixels than before", when, y->layer_name);
				continue;
			}
			int now = 0;	/* a new one: as it was made, or as its source is */
			while (now < m && fresh_item[now] != y->item_id)
				now++;
			gboolean right = now < m && is.len[k] == fresh.len[now] && largest_difference(is.pix[k], fresh.pix[now], is.len[k]) < 2e-5;
			if (g_str_has_suffix(y->layer_name, "copy"))
				right |= is.len[k] == was.len[0] && largest_difference(is.pix[k], was.pix[0], is.len[k]) < 2e-5;
			cr_expect(right, "%s: the new layer '%s' has other pixels", when, y->layer_name);
		}
		forget(&is);
		expect_replay(when);
		if (!round)
			save_and_open();
	}
	forget(&was);
	forget(&fresh);
}
#define AT_MERGED(name, start, command) \
	Test(history_sequences, name##_then_done) { insertion_leaves_the_layers(start, command, "flis_editat done"); } \
	Test(history_sequences, name##_then_cancelled) { insertion_leaves_the_layers(start, command, "flis_editat cancel"); }
#define MERGE_PAIR "load a.fit; flis_promote -name=A; fmul 0.8; flis_addlayer b.fit -name=B; neg; flis_setopacity B 0.5; "
#define THIRD MERGE_PAIR "flis_mergedown B; flis_addlayer c.fit -name=C; flis_active_layer @1"
AT_MERGED(insertion_into_a_merged_layer_duplicate, MERGE_PAIR "flis_mergedown B", "flis_duplicate @1")
AT_MERGED(insertion_into_a_merged_layer_duplicate_cropped, MERGE_PAIR "flis_flatten; crop 2 3 20 18", "flis_duplicate @1")
AT_MERGED(insertion_into_a_merged_layer_linked_duplicate, MERGE_PAIR "flis_flatten", "flis_duplicate @1 -linked")
AT_MERGED(insertion_into_a_merged_layer_new_layer, MERGE_PAIR "flis_flatten", "flis_addlayer c.fit -name=D")
AT_MERGED(insertion_into_a_merged_layer_other_layer_selected, THIRD, "flis_active_layer @2")
AT_MERGED(control_insertion_into_a_merged_layer_nothing_done, THIRD, "flis_setopacity @1 0.4; flis_setopacity @1 1")
AT_MERGED(control_insertion_into_a_merged_layer_selected_again, THIRD, "flis_active_layer @2; flis_active_layer @1")
/* the layer was not merged */
#define NOT_MERGED "load a.fit; flis_promote -name=A; fmul 0.8; neg; flis_addlayer b.fit -name=B; flis_active_layer @1"
AT_MERGED(control_insertion_other_layer_selected, NOT_MERGED, "flis_active_layer @2")
AT_MERGED(control_insertion_duplicate, NOT_MERGED, "flis_duplicate @1")
AT_MERGED(control_insertion_linked_duplicate, NOT_MERGED, "flis_duplicate @1 -linked")
AT_MERGED(control_insertion_new_layer, NOT_MERGED, "flis_addlayer c.fit -name=D")
/* a step was inserted before, and it is not kept */
Test(history_sequences, inserted_step_cancelled_with_another_layer_selected) {
	insertion_leaves_the_layers(THIRD, "fmul 0.5; flis_active_layer @2", "flis_editat cancel");
}

/* Written after the fixes of batch 21: what else took any layer for the one of the insertion */
static void insertion_refuses(const char *start, const char *command, const char *message) {
	run(start);
	const gboolean layers = is_current_image_flis();
	guint64 was = 0, is = 0, end = 0;
	fits_pixel_hash(gfit, &was);
	carry_out(command);
	cr_expect(strstr(said->str, message) != NULL, "\"%s\" is refused without saying why", command);
	fits_pixel_hash(gfit, &is);
	cr_expect(is == was && is_current_image_flis() == layers, "\"%s\" has changed something", command);
	run("flis_editat cancel");
	fits_pixel_hash(gfit, &end);
	cr_expect(layers ? end == was : end != was, "the image has not got its pixels back");
}
Test(history_sequences, insertion_into_a_plain_image_new_layer) {
	insertion_refuses("load a.fit; fmul 0.8; neg; flis_editat #arith.neg", "flis_addlayer b.fit -name=B", "inserted");
}
Test(history_sequences, insertion_into_a_plain_image_promoted) {
	insertion_refuses("load a.fit; fmul 0.8; neg; flis_editat #arith.neg; gauss 1", "flis_promote -name=A", "inserted");
}
Test(history_sequences, insertion_other_layer_is_locked) {
	insertion_refuses(NOT_MERGED "; flis_setlocked @2 on; flis_editat #arith.neg; flis_active_layer @2", "gauss 1", "locked");
}

/* ---- batch 22 ------------------------------------------------------------- */

/* As look(), with the plate solution of each layer */
static struct seen look_solved(void) {
	struct seen s = look();
	GString *t = g_string_new(s.text);
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const flis_layer_t *y = l->data;
		const struct wcsprm *w = y->fit->keywords.wcslib;
		g_string_append_printf(t, "solution of '%s':", y->layer_name);
		if (w)
			g_string_append_printf(t, " %.4f %.4f at %.3f %.3f, matrix %.7f %.7f %.7f %.7f\n", w->crval[0], w->crval[1],
					w->crpix[0], w->crpix[1], w->cd[0], w->cd[1], w->cd[2], w->cd[3]);
		else
			g_string_append(t, " none\n");
	}
	g_free(s.text);
	s.text = g_string_free(t, FALSE);
	return s;
}

/* All of @lines is undone, then all is done again.  Undone, the document is the one that @undone gives (NULL: not compared): what a
 * script file did after an undone step, without an undo entry, stays if it is still in the history.  Done again, it is what it was.
 * Right as well: a linked duplicate is told to be separate, or a step of a script file says that earlier ones can no longer be undone */
static void there_and_back(const char *lines, const char *undone) {
	struct seen wanted = { 0 };
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	if (undone) {
		run(undone);
		wanted = look_solved();
		DO("close");
	}
	gboolean forgotten = FALSE;
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++) {
		run(l[i]);
		forgotten |= strstr(said->str, "no longer be undone") != NULL;
	}
	g_strfreev(l);
	struct seen end = look_solved();
	cr_expect(undos() || forgotten, "nothing can be undone, and this was not said");
	if (undos()) {
		run("undo_all");
		gboolean separate = strstr(said->str, "separate") != NULL;
		if (undone && !separate && !forgotten) {
			struct seen is = look_solved();
			compare(&is, &wanted, TRUE, "undone");
			forget(&is);
		}
		expect_replay("undone");
		run("redo_all");
		separate |= strstr(said->str, "separate") != NULL;
		if (!separate) {
			struct seen is = look_solved();
			compare(&is, &end, TRUE, "done again");
			forget(&is);
		}
		expect_replay("done again");
	}
	forget(&wanted);
	forget(&end);
}
#define THERE_AND_BACK(name, lines, undone) Test(history_sequences, name) { there_and_back(lines, undone); }

/* 1.  A linked duplicate starts from what its source is, also from its plate solution */
#define SOLVED_MERGED "load solved.fit; flis_addlayer b.fit -name=B; flis_flatten; "
#define COPIED "flis_duplicate @1 -linked; "
THERE_AND_BACK(solution_of_a_linked_duplicate_of_a_merged_layer, SOLVED_MERGED "mirrory; " COPIED "!gauss 0.7", SOLVED_MERGED COPIED "!gauss 0.7")
THERE_AND_BACK(solution_of_a_linked_duplicate_of_a_merged_layer_turned_by_a_script_file, SOLVED_MERGED "mirrory; " COPIED "!rotate 90",
	SOLVED_MERGED COPIED "!rotate 90")
/* the duplicate is mirrored too, and duplicated */
THERE_AND_BACK(solution_of_a_duplicate_of_a_mirrored_linked_duplicate, SOLVED_MERGED "mirrory; " COPIED "mirrory; flis_duplicate @2 -linked; !gauss 0.7",
	SOLVED_MERGED COPIED "flis_duplicate @2 -linked; !gauss 0.7")
/* the script changes the solution but no pixel, so the history has no step of it */
#define SOLVED_EVEN "load solved.fit; flis_promote -name=A; !fill 0.3; "
THERE_AND_BACK(solution_of_a_linked_duplicate_script_mirrors_even_image, SOLVED_EVEN "py: mirrorx; " COPIED, SOLVED_EVEN COPIED)
THERE_AND_BACK(solution_of_a_linked_duplicate_script_mirrors_even_image_earlier_step, SOLVED_EVEN "offset 1000; py: mirrorx; " COPIED,
	SOLVED_EVEN COPIED)
THERE_AND_BACK(control_solution_of_a_linked_duplicate_of_a_merged_layer_step_by_hand, SOLVED_MERGED "mirrory; " COPIED "gauss 0.7", SOLVED_MERGED COPIED)
THERE_AND_BACK(control_solution_of_a_linked_duplicate_not_merged, "load solved.fit; flis_promote -name=A; mirrory; " COPIED "!gauss 0.7",
	"load solved.fit; flis_promote -name=A; " COPIED "!gauss 0.7")

/* 2.  A script file resized the layer and changed the canvas after a step.  The undo of this step gives the layer its size again, the
 * change of the canvas stays in the history: the layer is where this puts it */
#define A_ALONE "load a.fit; flis_promote -name=A; "
#define WIDER "!flis_canvas_resize -w=60 -h=50 -dx=1 -dy=2; "
THERE_AND_BACK(place_after_undo_canvas_resized_by_a_script_file, A_ALONE "fmul 0.9; !binxy 2; " WIDER, A_ALONE WIDER)
THERE_AND_BACK(place_after_undo_canvas_turned_by_a_script_file, A_ALONE "fmul 0.9; !binxy 2; !flis_canvas_rotate 90", A_ALONE "!flis_canvas_rotate 90")
THERE_AND_BACK(place_after_undo_of_a_script_canvas_resized_first, TWO "py: save+write; " WIDER "!binxy 2", TWO WIDER)
THERE_AND_BACK(control_place_after_undo_canvas_resized_same_size, A_ALONE "fmul 0.9; " WIDER, A_ALONE WIDER)
THERE_AND_BACK(control_place_after_undo_canvas_resized_by_hand, A_ALONE "fmul 0.9; !binxy 2; flis_canvas_resize -w=60 -h=50 -dx=1 -dy=2", A_ALONE)

/* 3.  A layer mask is moved from A to B, then @script changes it.  Everything can still be undone, whatever becomes of the entry of the
 * move, and the document is then what it was before each step.  Only the mask of A may be missing after the undo of the move, if this is
 * said.  Redo gives the end again */
static gchar *without_masks(const struct seen *s) {
	GRegex *r = g_regex_new(" mask .*", 0, 0, NULL);
	gchar *t = g_regex_replace_literal(r, s->text, -1, 0, "", 0, NULL);
	g_regex_unref(r);
	return t;
}

static void moved_mask(const char *script) {
	static const char *steps[] = { "fmul 0.9", "flis_setmask @1 mono.fit -bitpix=32", "flis_movemask @1 B" };
	enum { STEPS = G_N_ELEMENTS(steps), MOVE = STEPS - 1 };
	struct seen was[STEPS];
	struct masks masks[STEPS];
	run(TWO "flis_active_layer @1");
	for (int i = 0; i < STEPS; i++) {
		was[i] = look();
		masks[i] = masks_now();
		run(steps[i]);
		cr_assert_eq(undos(), i + 1, "setup: the entries");
	}
	run(script);
	struct seen end = look();
	const guint all = undos();
	gboolean told = FALSE;
	for (guint tries = 0; undos() && tries < all + 3; tries++) {
		const guint n = undos();
		g_string_truncate(said, 0);
		const gboolean done = carry_out("undo");
		const char *label = strstr(said->str, "Move layer mask");	/* of the entry, it says nothing */
		const gboolean mentions = strstr(label ? label + strlen("Move layer mask") : said->str, "mask") != NULL;
		cr_expect(done || said->len, "an undo is refused without a message");
		if (undos() >= STEPS && undos() < n)
			continue;	/* of @script, typed */
		const int i = undos();
		told |= mentions && i == MOVE;
		cr_expect(undos() < n, "\"%s\": the undo of \"%s\" is refused and stays: the older steps cannot be undone", script, steps[MOVE]);
		if (undos() == n)
			break;
		struct seen is = look();
		struct masks m = masks_now();
		gchar *a = without_masks(&is), *b = without_masks(&was[i]), *d = differences(a, b);
		cr_expect_str_empty(d, "\"%s\" undone:%s", steps[i], d);
		for (int k = 0; k < is.n; k++) {
			cr_expect_lt(largest_difference(is.pix[k], was[i].pix[k], is.len[k]), 2e-5, "\"%s\" undone: the pixels of layer %d", steps[i], k + 1);
			const gboolean may_miss = i == MOVE && !k && told && !m.of[k][1];
			cr_expect(may_miss || !g_strcmp0(m.of[k][1], masks[i].of[k][1]), "\"%s\" undone: the layer mask of layer %d is %.8s instead of %.8s%s",
					steps[i], k + 1, m.of[k][1] ? m.of[k][1] : "none", masks[i].of[k][1] ? masks[i].of[k][1] : "none", told ? "" : ", and nothing is said");
		}
		g_free(a); g_free(b); g_free(d);
		forget(&is);
		forget_masks(&m);
		expect_replay(steps[i]);
	}
	cr_expect_eq(undos(), 0, "%u steps cannot be undone", undos());
	run("redo_all");
	struct seen is = look();
	compare(&is, &end, TRUE, "done again");
	forget(&is);
	forget(&end);
	for (int i = 0; i < STEPS; i++) {
		forget(&was[i]);
		forget_masks(&masks[i]);
	}
}
#define MOVED_MASK(name, script) Test(history_sequences, name) { moved_mask(script); }
MOVED_MASK(moved_layer_mask_cleared_by_a_script_file, "!flis_clearmask B")
MOVED_MASK(moved_layer_mask_moved_back_by_a_script_file, "!flis_movemask B @1")
MOVED_MASK(moved_layer_mask_replaced_by_a_script_file, "!flis_setmask B mono2.fit -bitpix=32")
MOVED_MASK(control_moved_layer_mask_cleared_by_hand, "flis_clearmask B")
MOVED_MASK(control_moved_layer_mask_other_step_of_a_script_file, "!flis_setopacity B 0.5; !flis_setopacity B 1")

/* 4.  A step of a merged layer that is deleted takes its effect on the plate solution of this layer with it */
static void solution_after(const char *lines, const char *as) {
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	run(as);
	struct seen wanted = look_solved();
	DO("close");
	run(lines);
	struct seen is = look_solved();
	compare(&is, &wanted, TRUE, "deleted");
	forget(&is);
	forget(&wanted);
}
Test(history_sequences, solution_of_a_merged_layer_mirror_deleted) {
	solution_after(SOLVED_MERGED "mirrory; gauss 0.7; flis_hist_delete #geometry.mirrory", SOLVED_MERGED "gauss 0.7");
}
Test(history_sequences, control_solution_of_a_layer_mirror_deleted) {
	solution_after("load solved.fit; flis_promote -name=A; mirrory; gauss 0.7; flis_hist_delete #geometry.mirrory", "load solved.fit; flis_promote -name=A; gauss 0.7");
}
Test(history_sequences, control_solution_of_a_merged_layer_other_step_deleted) {
	solution_after(SOLVED_MERGED "mirrory; gauss 0.7; flis_hist_delete #filters.gauss", SOLVED_MERGED "mirrory");
}

/* Written after the fixes of batch 22: other edits of a merged layer (nothing can be inserted into a history with
 * a geometry step), and one whose first layer is hidden or elsewhere on the canvas */
#define EDITED(name, lines, as) Test(history_sequences, name) { solution_after(lines, as); }
EDITED(solution_of_a_merged_layer_crop_amended, SOLVED_MERGED "crop 3 4 30 20; mirrory; flis_amend #geometry.crop x=5|y=2|w=30|h=20",
	SOLVED_MERGED "crop 5 2 30 20; mirrory")
EDITED(solution_of_a_merged_layer_crop_moved, SOLVED_MERGED "crop 3 4 30 20; mirrory; flis_hist_move #geometry.crop -after=#geometry.mirrory",
	SOLVED_MERGED "mirrory; crop 3 4 30 20")
#define SOLVED_ELSEWHERE "load solved.fit; flis_addlayer b.fit -name=B; flis_canvas_resize -w=60 -h=50 -dx=5 -dy=3; "
EDITED(solution_of_a_layer_merged_elsewhere_mirror_deleted, SOLVED_ELSEWHERE "flis_flatten; mirrory; gauss 0.7; flis_hist_delete #geometry.mirrory",
	SOLVED_ELSEWHERE "flis_flatten; gauss 0.7")
EDITED(solution_of_a_layer_merged_with_a_hidden_one_mirror_deleted, SOLVED_ELSEWHERE "flis_setvisible @1 off; flis_flatten; mirrory; gauss 0.7; "
	"flis_hist_delete #geometry.mirrory", SOLVED_ELSEWHERE "flis_setvisible @1 off; flis_flatten; gauss 0.7")
EDITED(solution_of_a_layer_merged_down_twice_mirror_deleted, SOLVED_ELSEWHERE "flis_mergedown B; crop 2 2 40 40; flis_addlayer c.fit -name=C; flis_mergedown C; "
	"mirrory; gauss 0.7; flis_hist_delete #geometry.mirrory",
	SOLVED_ELSEWHERE "flis_mergedown B; crop 2 2 40 40; flis_addlayer c.fit -name=C; flis_mergedown C; gauss 0.7")

/* the entry that a redo makes has the place on the canvas of then; two sizes; mirrored; an entry for several layers */
THERE_AND_BACK(place_after_undo_twice_canvas_resized_by_a_script_file, A_ALONE "fmul 0.9; !binxy 2; " WIDER "undo; redo", A_ALONE WIDER)
THERE_AND_BACK(place_after_undo_of_two_sizes_canvas_resized_by_a_script_file, A_ALONE "fmul 0.9; !crop 3 4 30 20; gauss 0.7; !binxy 2; " WIDER, A_ALONE WIDER)
THERE_AND_BACK(place_after_undo_canvas_mirrored_by_a_script_file, A_ALONE WIDER "fmul 0.9; !binxy 2; !flis_canvas_mirrorx; !flis_canvas_mirrory",
	A_ALONE WIDER "!flis_canvas_mirrorx; !flis_canvas_mirrory")
#define TWO_MONO "load mono.fit; flis_promote -name=A; flis_addlayer mono2.fit -name=B; !flis_settint @1 1 0.3 0.2; !flis_settint B 0.3 1 0.2; "
THERE_AND_BACK(place_after_undo_of_several_layers_canvas_resized_by_a_script_file, TWO_MONO "flis_layers_match; !binxy 2; " WIDER, TWO_MONO WIDER)

/* An entry that can never be put back goes with a message, and the older ones can be undone; the later ones are not done again without it */
static void lost_entry(gboolean redo, gboolean layer_gone) {
	run(TWO "flis_active_layer @1; fmul 0.9; flis_setmask @1 mono.fit -bitpix=32; flis_setmask @1 mono2.fit -bitpix=32");
	if (redo)
		run("undo; undo; redo; undo");
	struct seen was = look();
	historic *top = (redo ? com.uniq->redo_stack : com.uniq->undo_stack)->data;
	cr_assert(top->lmask_filename && *top->lmask_filename, "setup: the entry has no stored mask");
	if (layer_gone)
		top->lmask_layer_id = 999;
	else
		cr_assert_eq(g_unlink(top->lmask_filename), 0);
	const guint older = undos();
	const char *command = redo ? "redo" : "undo";
	if (!layer_gone) {	/* it may have been for want of memory */
		cr_expect_not(carry_out(command));
		cr_expect(redo ? redos() == 2 : undos() == older, "it is dropped at once");
	}
	cr_expect_not(carry_out(command));
	cr_expect(strstr(said->str, redo ? "no longer be done again" : "no longer be undone"), "nothing is said: %s", said->str);
	cr_expect_eq(redos(), 0);
	cr_expect_eq(undos(), older - !redo);
	struct seen is = look();
	compare(&is, &was, TRUE, "not carried out");
	forget(&is);
	forget(&was);
	run("undo_all");
	cr_expect_eq(undos(), 0);
	expect_replay("undone");
}
Test(history_sequences, lost_entry_file_undo) { lost_entry(FALSE, FALSE); }
Test(history_sequences, lost_entry_layer_undo) { lost_entry(FALSE, TRUE); }
Test(history_sequences, lost_entry_file_redo) { lost_entry(TRUE, FALSE); }
Test(history_sequences, lost_entry_layer_redo) { lost_entry(TRUE, TRUE); }

/* ---- batch 23 ------------------------------------------------------------- */

/* An image is solved again, or its solution is removed, after steps that are then edited.  Solving is no step of the history: the
 * image keeps the solution that it has now, moved with the pixels if the edit changes the geometry, and never gets an older one back.
 * In @lines "NEW" stands for the new solution, whose reference pixel is 5 pixels further in x.  @as gives the same image and the
 * solution that is wanted (NULL: none) */
#define NEW "addwcs new.fit; "
static gchar *solution_now(void) {
	const struct wcsprm *w = gfit->keywords.wcslib;
	return w ? g_strdup_printf("%.3f %.3f, matrix %.7f %.7f %.7f %.7f", w->crpix[0], w->crpix[1], w->cd[0], w->cd[1], w->cd[2], w->cd[3]) : g_strdup("none");
}

static void solved_again(const char *lines, const char *as) {
	fitsfile *f;
	int status = 0;
	double x = 25.3;
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	write_with_row_order("new.fit", "TOP-DOWN", TRUE);
	fits_open_file(&f, "new.fit", READWRITE, &status);
	fits_update_key(f, TDOUBLE, "CRPIX1", &x, "", &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: new.fit");
	gchar *wanted = NULL;
	if (as) {
		run(as);
		wanted = solution_now();
		DO("close");
	}
	run(lines);
	gchar *is = solution_now();
	cr_expect_str_eq(is, wanted ? wanted : "none", "the solution is %s, wanted %s", is, wanted ? wanted : "none");
	g_free(is);
	g_free(wanted);
}
#define SOLVED_AGAIN(name, lines, as) Test(history_sequences, name) { solved_again(lines, as); }
#define DELETE_GAUSS "flis_hist_delete #filters.gauss"
#define LAYERED "load solved.fit; flis_promote -name=A; "

SOLVED_AGAIN(solved_again_then_edited, "load solved.fit; gauss 0.7; neg; " NEW DELETE_GAUSS, "load new.fit")
SOLVED_AGAIN(solved_again_then_edited_layer, LAYERED "gauss 0.7; neg; " NEW DELETE_GAUSS, "load new.fit")
SOLVED_AGAIN(solved_again_then_edited_merged_layer, SOLVED_MERGED "gauss 0.7; neg; " NEW DELETE_GAUSS, "load new.fit")
SOLVED_AGAIN(solved_again_then_mirrored_and_edited, "load solved.fit; gauss 0.7; " NEW "mirrory; " DELETE_GAUSS, "load new.fit; mirrory")
SOLVED_AGAIN(solution_removed_then_edited, "load solved.fit; gauss 0.7; neg; addwcs; " DELETE_GAUSS, NULL)
/* the source of a linked duplicate that was solved by itself */
SOLVED_AGAIN(solved_again_linked_duplicate_source_edited, LAYERED "gauss 0.7; " COPIED "flis_active_layer @2; " NEW "flis_active_layer @1; " DELETE_GAUSS
	"; flis_active_layer @2", "load new.fit")
/* the edit takes away a geometry step from before the new solution.  Mirrored twice, or mirrored where the other is not, is the same */
SOLVED_AGAIN(solved_again_then_mirror_deleted, "load solved.fit; mirrory; " NEW "neg; flis_hist_delete #geometry.mirrory", "load new.fit; mirrory")
SOLVED_AGAIN(solved_first_after_mirror_which_is_deleted, "load a.fit; mirrory; " NEW "neg; flis_hist_delete #geometry.mirrory", "load new.fit; mirrory")
/* controls */
SOLVED_AGAIN(control_solved_first_then_edited, "load a.fit; gauss 0.7; neg; " NEW DELETE_GAUSS, "load new.fit")
SOLVED_AGAIN(control_solved_first_then_mirror_deleted, "load a.fit; gauss 0.7; " NEW "mirrory; flis_hist_delete #geometry.mirrory", "load new.fit")
SOLVED_AGAIN(control_solved_again_undo_redo, "load solved.fit; gauss 0.7; neg; " NEW "undo; redo", "load new.fit")

/* Written after the fixes of batch 23.  NEW describes the image as it is at that moment.  In the first cases the step is deleted and
 * done once more at the end, which must give the new solution again: the deletion moved it back exactly */
#define THERE_AGAIN(name, start, step, op) \
	SOLVED_AGAIN(name, start step "; " NEW "neg; flis_hist_delete #" op "; " step, "load new.fit")
THERE_AGAIN(solved_again_rotation_deleted, "load solved.fit; ", "rotate 30", "geometry.rotation")
THERE_AGAIN(solved_again_rotation_by_90_deleted, "load solved.fit; ", "rotate 90", "geometry.rotation")
THERE_AGAIN(solved_again_crop_deleted, "load solved.fit; ", "crop 5 6 20 18", "geometry.crop")
THERE_AGAIN(solved_again_binning_deleted, "load solved.fit; ", "binxy 2", "geometry.binning")
THERE_AGAIN(solved_again_resampling_deleted, "load solved.fit; ", "resample -width=30", "geometry.resample")
THERE_AGAIN(solved_again_mirrorx_deleted, "load a.fit; ", "mirrorx", "geometry.mirrorx")
THERE_AGAIN(solved_again_crop_of_a_layer_deleted, LAYERED, "crop 5 6 20 18", "geometry.crop")
THERE_AGAIN(solved_again_layer_opened_crop_deleted, LAYERED, "crop 5 6 20 18; save_and_open", "geometry.crop")
SOLVED_AGAIN(solved_again_crop_amended, "load solved.fit; crop 3 4 30 20; " NEW "neg; flis_amend #geometry.crop x=5|y=2|w=30|h=20; flis_amend #geometry.crop x=3|y=4|w=30|h=20",
	"load new.fit")
SOLVED_AGAIN(solved_again_opened_then_edited, LAYERED "gauss 0.7; neg; " NEW "save_and_open; " DELETE_GAUSS "; save_and_open", "load new.fit")
SOLVED_AGAIN(solved_again_two_edits, "load solved.fit; mirrory; gauss 0.7; " NEW "neg; " DELETE_GAUSS "; flis_hist_delete #geometry.mirrory; mirrory", "load new.fit")
SOLVED_AGAIN(solution_removed_then_mirror_deleted, "load solved.fit; mirrory; addwcs; neg; flis_hist_delete #geometry.mirrory", NULL)
/* insertion */
SOLVED_AGAIN(solved_again_then_inserted, "load solved.fit; gauss 0.7; neg; " NEW "flis_editat #arith.neg; fmul 0.5; flis_editat done", "load new.fit")
SOLVED_AGAIN(solved_again_insertion_cancelled, "load solved.fit; gauss 0.7; neg; " NEW "flis_editat #arith.neg; fmul 0.5; flis_editat cancel", "load new.fit")
SOLVED_AGAIN(solution_at_an_insertion_point, "load solved.fit; gauss 0.7; neg; " NEW "flis_editat #arith.neg", "load new.fit")
SOLVED_AGAIN(solution_at_an_insertion_point_before_a_mirror, "load solved.fit; gauss 0.7; mirrory; " NEW "flis_editat #filters.gauss", "load new.fit; mirrory")
/* linked duplicates */
SOLVED_AGAIN(solved_again_duplicate_mirror_of_the_source_deleted, LAYERED "mirrory; " COPIED "flis_active_layer @2; " NEW
	"flis_active_layer @1; flis_hist_delete #geometry.mirrory; flis_active_layer @2", "load new.fit; mirrory")
SOLVED_AGAIN(solved_again_source_mirror_deleted_duplicate, LAYERED "mirrory; " COPIED "flis_active_layer @1; " NEW
	"flis_hist_delete #geometry.mirrory; flis_active_layer @2", "load solved.fit")
SOLVED_AGAIN(solved_again_duplicate_with_a_step, LAYERED "mirrory; " COPIED "flis_active_layer @2; crop 5 6 20 18; " NEW
	"flis_active_layer @1; flis_hist_delete #geometry.mirrory; flis_active_layer @2", "load new.fit; mirrory; crop 10 0 38 36")
#define COPY_SOLVED LAYERED "mirrory; " COPIED "flis_active_layer @2; " NEW "flis_active_layer @1; "
SOLVED_AGAIN(solved_again_duplicate_mirror_of_the_source_undone, COPY_SOLVED "undo; flis_active_layer @2", "load new.fit; mirrory")
SOLVED_AGAIN(solved_again_duplicate_mirror_of_the_source_redone, COPY_SOLVED "undo; redo; flis_active_layer @2", "load new.fit")
SOLVED_AGAIN(control_solution_of_a_duplicate_mirror_of_the_source_undone, LAYERED "mirrory; " COPIED "undo; flis_active_layer @2", "load solved.fit")
/* merged layers: the lowest one was turned or cropped before the merge */
SOLVED_AGAIN(solved_again_merged_mirror_before_the_merge_deleted, LAYERED "mirrory; flis_addlayer b.fit -name=B; flis_flatten; " NEW
	"flis_hist_delete #geometry.mirrory", "load new.fit; mirrory")
SOLVED_AGAIN(solved_again_merged_crop_before_the_merge_deleted, LAYERED "crop 5 6 20 18; flis_addlayer b.fit -name=B; flis_flatten; " NEW
	"flis_hist_delete #geometry.crop", "load new.fit")
SOLVED_AGAIN(solved_again_before_the_merge, LAYERED "gauss 0.7; " NEW "flis_addlayer b.fit -name=B; flis_flatten; " DELETE_GAUSS, "load new.fit")
#define UNMERGE "flis_hist_delete #document.flatten; flis_active_layer @1"
SOLVED_AGAIN(solved_again_merged_and_unmerged, LAYERED "gauss 0.7; " NEW "flis_addlayer b.fit -name=B; flis_flatten; " UNMERGE, "load new.fit")
SOLVED_AGAIN(solved_again_merged_edited_and_unmerged, LAYERED "gauss 0.7; " NEW "flis_addlayer b.fit -name=B; flis_flatten; " DELETE_GAUSS "; " UNMERGE, "load new.fit")
SOLVED_AGAIN(solved_again_merged_mirror_deleted_and_unmerged, LAYERED "mirrory; " NEW "flis_addlayer b.fit -name=B; flis_flatten; flis_hist_delete #geometry.mirrory; "
	UNMERGE, "load new.fit; mirrory")
/* a script that turned the image, which cannot be repeated */
#define TURNED_BY_SCRIPT "py: mirrory, write; "
#define SCRIPT_GONE "flis_hist_delete #python.script"
SOLVED_AGAIN(control_solution_after_a_script_that_is_deleted, "load solved.fit; " TURNED_BY_SCRIPT SCRIPT_GONE, "load solved.fit")
SOLVED_AGAIN(solved_again_after_a_script_that_is_deleted, "load solved.fit; " TURNED_BY_SCRIPT NEW SCRIPT_GONE, NULL)
SOLVED_AGAIN(solved_again_before_a_script_that_is_deleted, "load solved.fit; neg; " NEW TURNED_BY_SCRIPT SCRIPT_GONE, NULL)
SOLVED_AGAIN(solved_again_before_a_script_later_step_deleted, "load solved.fit; neg; " NEW TURNED_BY_SCRIPT "gauss 0.7; " DELETE_GAUSS, "load new.fit; mirrory")
SOLVED_AGAIN(solved_again_before_a_script_that_writes_is_deleted, "load solved.fit; neg; " NEW "py: write; " SCRIPT_GONE, "load new.fit")
SOLVED_AGAIN(solved_again_layer_with_a_script_opened, LAYERED TURNED_BY_SCRIPT "mirrorx; " NEW "save_and_open; flis_hist_delete #geometry.mirrorx; mirrorx", "load new.fit")

/* The terms of the distortion move too */
Test(history_sequences, solved_again_with_distortion_mirror_deleted) {
	static const char *keys[] = { "A_2_0", "A_1_1", "B_0_2", "B_1_1" };
	fitsfile *f;
	int status = 0, two = 2;
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	write_with_row_order("new.fit", "TOP-DOWN", TRUE);
	fits_open_file(&f, "new.fit", READWRITE, &status);
	fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN-SIP", "", &status);
	fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN-SIP", "", &status);
	fits_update_key(f, TINT, "A_ORDER", &two, "", &status);
	fits_update_key(f, TINT, "B_ORDER", &two, "", &status);
	for (guint i = 0; i < G_N_ELEMENTS(keys); i++) {
		double v = 1e-4 * (i + 1);
		fits_update_key(f, TDOUBLE, keys[i], &v, "", &status);
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: new.fit");
	run("load new.fit; mirrory");
	cr_assert(gfit->keywords.wcslib && gfit->keywords.wcslib->lin.dispre, "setup: no distortion");
	double ra[2][3], dec[2][3];
	for (int k = 0; k < 2; k++) {
		if (k)
			run("close; load solved.fit; mirrory; " NEW "neg; flis_hist_delete #geometry.mirrory");
		cr_assert(gfit->keywords.wcslib && gfit->keywords.wcslib->lin.dispre, "the distortion is lost");
		for (int i = 0; i < 3; i++)
			pix2wcs(gfit, 3. + 14. * i, 30. - 9. * i, &ra[k][i], &dec[k][i]);
	}
	for (int i = 0; i < 3; i++) {
		cr_expect_float_eq(ra[0][i], ra[1][i], 1e-8, "point %d: %.10f %.10f", i, ra[0][i], ra[1][i]);
		cr_expect_float_eq(dec[0][i], dec[1][i], 1e-8, "point %d: %.10f %.10f", i, dec[0][i], dec[1][i]);
	}
}

/* The second layer is turned, aligned with the first one, and solved then.  Without the alignment its solution turns back; without the
 * turn before it the alignment is calculated again, and the stars are at the same place as before */
static void place_of_solution(double at[2]) {	/* on the canvas, the layer can get another size */
	const flis_layer_t *lay = flis_active_layer();
	cr_assert(gfit->keywords.wcslib, "the solution is lost");
	at[0] = gfit->keywords.wcslib->crpix[0] + lay->position_x;
	at[1] = gfit->keywords.wcslib->crpix[1] - lay->position_y - (double)gfit->ry;
}

static void solved_after_registration(const char *delete, gboolean moves) {
	double was[2], is[2];
	write_with_row_order("new.fit", "TOP-DOWN", TRUE);
	write_stars("stars.fit", 0., 0.);
	write_stars("stars2.fit", 15., 9.);
	run(STARS "flis_active_layer B; rotate 3");
	cr_assert_eq(do_and_wait("flis_register_layers -method=global -ref=A"), 0, "setup: %s", said->str);
	run("flis_active_layer B; " NEW);
	place_of_solution(was);
	const double cd = gfit->keywords.wcslib->cd[1];
	for (int i = 0; i < (moves ? 2 : 1); i++) {
		gchar *line = expand(i ? "flis_register_layers -method=global -ref=A" : delete);
		cr_assert_eq(do_and_wait(line), 0, "%s: %s", line, said->str);
		g_free(line);
		place_of_solution(is);
		if (!i && moves)
			cr_expect_gt(fabs(gfit->keywords.wcslib->cd[1] - cd), 1e-5, "it has not turned back");
	}
	cr_expect_float_eq(is[0], was[0], 0.7, "x %f, was %f", is[0], was[0]);	/* the place is a whole number of pixels */
	cr_expect_float_eq(is[1], was[1], 0.7, "y %f, was %f", is[1], was[1]);
	cr_expect_float_eq(gfit->keywords.wcslib->cd[1], cd, 1e-6, "matrix %g, was %g", gfit->keywords.wcslib->cd[1], cd);
}
Test(history_sequences, solved_again_registration_deleted_and_repeated, .timeout = 60) {
	solved_after_registration("flis_hist_delete #flis.register", TRUE);
}
Test(history_sequences, solved_again_registration_step_before_it_deleted, .timeout = 60) {
	solved_after_registration("flis_hist_delete #geometry.rotation", FALSE);
}

/* ---- batch 24 ------------------------------------------------------------- */

/* A linear solution: the reference pixel, 3e-4 degrees for a pixel, north up */
static void solve_file(const char *name, double x, double y) {
	const struct { const char *key; double value; } solution[] = { { "CRVAL1", 80. }, { "CRVAL2", 41. }, { "CRPIX1", x }, { "CRPIX2", y },
		{ "CD1_1", -3e-4 }, { "CD1_2", 0. }, { "CD2_1", 0. }, { "CD2_2", 3e-4 }, { "EQUINOX", 2000. } };
	fitsfile *f;
	int status = 0;
	fits_open_file(&f, name, READWRITE, &status);
	fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN", "", &status);
	fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN", "", &status);
	for (guint i = 0; i < G_N_ELEMENTS(solution); i++) {
		double v = solution[i].value;
		fits_update_key(f, TDOUBLE, solution[i].key, &v, "", &status);
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the solution of %s", name);
}

/* 1.  Layers that are registered: the solution of each shows the stars where they are in its pixels, whatever the heights.
 * The stars of write_stars() that are in both images; their positions in the sky come from the first one as it was */
static void solution_shows_the_stars(const char *cut_a, const char *cut_b) {
	static const int stars[] = { 7, 16, 25 };
	double ra[3], dec[3];
	write_stars("stars.fit", 0., 0.);
	write_stars("stars2.fit", 15., 9.);
	solve_file("stars.fit", 150., 120.);
	solve_file("stars2.fit", 165., 129.);
	run("load stars.fit");
	for (int i = 0; i < 3; i++)	/* the first pixel has the number 1 in the solution of a file, and its centre is at 0.5 for Siril */
		pix2wcs(gfit, 20.5 + (stars[i] * 97) % 260, 20.5 + (stars[i] * 61) % 200, &ra[i], &dec[i]);
	run("flis_promote -name=A; flis_addlayer stars2.fit -name=B");
	run(cut_a);
	run(cut_b);
	cr_assert_eq(do_and_wait("flis_register_layers -method=global -ref=A"), 0, "setup: %s", said->str);
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		const flis_layer_t *y = l->data;
		fits *f = y->fit;
		cr_assert(f->keywords.wcslib, "'%s' has lost its solution", y->layer_name);
		for (int i = 0; i < 3; i++) {
			double px, py, sum = 0., sx = 0., sy = 0.;
			wcs2pix(f, ra[i], dec[i], &px, &py);
			cr_expect(px > 8. && py > 8. && px < f->rx - 8. && py < f->ry - 8., "'%s': star %d is outside, at %.1f %.1f of %ux%u",
					y->layer_name, stars[i], px, py, f->rx, f->ry);
			for (int v = MAX(0, (int)py - 6); v <= MIN((int)f->ry - 1, (int)py + 6); v++)
				for (int u = MAX(0, (int)px - 6); u <= MIN((int)f->rx - 1, (int)px + 6); u++) {
					const double w = MAX(0., f->fdata[v * f->rx + u] - 0.08);
					sum += w; sx += w * (u + 0.5); sy += w * (v + 0.5);
				}
			cr_expect_gt(sum, 1., "'%s': no star at %.1f %.1f, where the solution shows star %d", y->layer_name, px, py, stars[i]);
			if (sum > 1.)
				cr_expect(fabs(sx / sum - px) < 1. && fabs(sy / sum - py) < 1., "'%s': star %d is at %.2f %.2f, the solution shows it at %.2f %.2f",
						y->layer_name, stars[i], sx / sum, sy / sum, px, py);
		}
	}
}
#define REGISTERED(name, cut_a, cut_b) Test(history_sequences, name, .timeout = 60) { solution_shows_the_stars(cut_a, cut_b); }
REGISTERED(solution_of_a_registered_layer_of_less_height, "", "flis_active_layer B; crop 0 4 300 232")
REGISTERED(solution_of_a_registered_layer_of_more_height, "flis_active_layer A; crop 0 4 300 232", "")
REGISTERED(control_solution_of_a_registered_layer_of_the_same_height, "", "")

/* 2.  The photometric calibration.  Its catalogue is in the folder of downloads, so nothing is asked for in the network, and the step
 * keeps it for the replay.  The stars have different colours, so other places give other factors */
#define PW 200
#define PH 160
#define PSTARS 24
static void star_place(int k, double *x, double *y) {
	*x = 22. + (k % 6) * 31. + (k * 7) % 5;
	*y = 22. + (k / 6) * 37. + (k * 11) % 7;
}

static void write_colours(const char *name, int only) {
	static const double colour[3] = { 0.55, 0.4, 0.3 };
	const int channels = only < 0 ? 3 : 1;
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, PW, PH, channels, DATA_FLOAT), 0);
	for (int c = 0; c < channels; c++) {
		const int of = only < 0 ? c : only;
		guint32 r = 12345 + of;
		for (int i = 0; i < PW * PH; i++) {
			r = r * 1664525u + 1013904223u;
			f->fpdata[c][i] = 0.05f + 0.01f * of + 0.002f * ((r >> 16) / 65536.f - 0.5f);
		}
		for (int k = 0; k < PSTARS; k++) {
			double cx, cy;
			star_place(k, &cx, &cy);
			for (int y = cy - 9; y < cy + 10; y++)
				for (int x = cx - 9; x < cx + 10; x++)
					f->fpdata[c][y * PW + x] += colour[of] * (0.7 + 0.02 * k) * (1. + 0.1 * ((k + of) % 3))
							* exp(-((x - cx) * (x - cx) + (y - cy) * (y - cy)) / 5.);
		}
	}
	cr_assert_eq(savefits(name, f), 0);
	clearfits(f);
	free(f);
}

/* The images: not solved; with an older, wrong solution; and with the right one, which RIGHT_ONE copies */
#define RIGHT_ONE "addwcs right.fit; "
static void prepare_calibration(void) {
	static const char *mono[] = { "red.fit", "green.fit", "blue.fit" };
	write_colours("colours.fit", -1);
	write_colours("wrong.fit", -1);
	write_colours("right.fit", -1);
	solve_file("wrong.fit", 115.5, 98.);	/* between the stars */
	solve_file("right.fit", 100., 80.);
	for (int i = 0; i < 3; i++)
		write_colours(mono[i], i);
	solve_file("red.fit", 115.5, 98.);

	g_setenv("XDG_CONFIG_HOME", session_dir, TRUE);
	initialize_siril_directories();
	cr_assert_str_eq(siril_get_config_dir(), session_dir, "setup: the catalogue would be in the user's folder");
	run("load right.fit");
	siril_catalogue *cat = siril_catalog_fill_from_fit(gfit, CAT_GAIADR3, 12.f);
	gchar *folder = g_build_filename(session_dir, PACKAGE, "download_cache", NULL);
	gchar *name = g_strdup_printf("%s/cat_%02d_%08.4f_%+08.4f_%3.2f_%3.1f.csv", folder, (int)CAT_GAIADR3, cat->center_ra, cat->center_dec,
			cat->radius, cat->limitmag);
	GString *s = g_string_new("ra,dec,pmra,pmdec,mag,bmag,teff");
	for (int k = 0; k < PSTARS; k++) {
		double x, y, ra, dec;
		star_place(k, &x, &y);
		pix2wcs(gfit, x + 0.5, y + 0.5, &ra, &dec);
		g_string_append_printf(s, "\n%.8f,%.8f,0,0,%.2f,%.2f,%d", ra, dec, 9. + 0.05 * k, 9.6 + 0.05 * k, 5000 + 100 * (k % 7));
	}
	cr_assert_eq(g_mkdir_with_parents(folder, 0755), 0);
	cr_assert(g_file_set_contents(name, s->str, -1, NULL));
	g_string_free(s, TRUE);
	g_free(name);
	g_free(folder);
	siril_catalog_free(cat);
	DO("close");
}

static void remove_catalogue(void) {	/* session_end() removes files only */
	gchar *folder = g_build_filename(session_dir, PACKAGE, "download_cache", NULL), *above = g_path_get_dirname(folder);
	GDir *d = g_dir_open(folder, 0, NULL);
	for (const gchar *n; d && (n = g_dir_read_name(d)); ) {
		gchar *path = g_build_filename(folder, n, NULL);
		g_unlink(path);
		g_free(path);
	}
	if (d)
		g_dir_close(d);
	g_rmdir(folder);
	g_rmdir(above);
	g_free(folder);
	g_free(above);
}

#define PCC "pcc -catalog=gaia -limitmag=12; "
/* what the dialog starts with a group selected; there is no command for it */
static void calibrate_group(void) {
	struct photometric_cc_data *pcc = calloc(1, sizeof(*pcc));
	pcc->catalog = CAT_GAIADR3;
	pcc->mag_mode = LIMIT_MAG_ABSOLUTE;
	pcc->magnitude_arg = 12.;
	pcc->bg_auto = TRUE;
	pcc->t0 = -2.8;
	pcc->t1 = 2.;
	pcc->destroy_fn = free_photometric_cc_data;
	struct flis_group_calib_args *p = new_flis_group_calib_args();
	p->kind = FLIS_GROUP_CALIB_PCC;
	p->group_id = ((flis_group_t *)com.uniq->groups->data)->item_id;
	p->pcc = pcc;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook = flis_group_calibration_hook;
	args->user = p;
	args->description = g_strdup("Photometric CC (group)");
	args->invalidate_flags = FLIS_INV_ALL;
	g_string_truncate(said, 0);
	cr_assert(start_in_new_thread(generic_layer_worker, args));
	cr_assert_eq(GPOINTER_TO_INT(waiting_for_thread()), 0, "setup: the group is not calibrated: %s", said->str);
	run_idles();
}

/* @edit after @lines gives the image of @as, in which the calibration saw the right solution from the start */
static void calibrated_again(const char *lines, gboolean group, const char *edit, const char *as) {
	prepare_calibration();
	run(as);
	if (group)
		calibrate_group();
	struct seen wanted = look();
	const int n = is_current_image_flis() ? 0 : gfit->rx * gfit->ry * 3;
	float *goal = n ? g_memdup2(gfit->fdata, n * sizeof(float)) : NULL;
	DO("close");
	run(lines);
	if (group)
		calibrate_group();
	run(edit);
	cr_expect_not(strstr(said->str, "no WCS data"), "the calibration did not see the solution: %s", said->str);
	cr_expect_not(strstr(said->str, "could not be re-run"), "the calibration was not calculated again: %s", said->str);
	if (n) {
		cr_assert_eq(gfit->rx * gfit->ry * 3, n);
		const double by = largest_difference(gfit->fdata, goal, n);
		cr_expect_lt(by, 1e-4, "the calibrated image is wrong by %g", by);
	} else {
		struct seen is = look();
		tolerance = 1e-4;
		compare(&is, &wanted, FALSE, "calibrated again");
		forget(&is);
	}
	g_free(goal);
	forget(&wanted);
	remove_catalogue();
}
#define CALIBRATED(name, ...) Test(history_sequences, name) { calibrated_again(__VA_ARGS__); }
#define CAST "ccm 1 0 0 0 0.6 0 0 0 1; "
#define NO_CAST "flis_hist_delete #color.ccm"
CALIBRATED(pcc_of_an_image_solved_after_the_deleted_step, "load colours.fit; " CAST RIGHT_ONE PCC, FALSE, NO_CAST, "load colours.fit; " RIGHT_ONE PCC)
/* the start has an older, wrong solution, and the present one is that of the mirrored pixels */
CALIBRATED(pcc_of_an_image_solved_again_then_mirrored, "load wrong.fit; " CAST RIGHT_ONE PCC "mirrory", FALSE, NO_CAST,
	"load colours.fit; " RIGHT_ONE PCC "mirrory")
CALIBRATED(control_pcc_of_an_image_solved_from_the_start, "load right.fit; " CAST PCC, FALSE, NO_CAST, "load right.fit; " PCC)
#define GROUP_OF_THREE(step) "load red.fit; flis_promote -name=R; " step RIGHT_ONE "flis_addlayer green.fit -name=G; flis_addlayer blue.fit -name=B; " \
	"flis_settint R 1 0 0; flis_settint G 0 1 0; flis_settint B 0 0 1; flis_setblend G screen; flis_setblend B screen; flis_addgroup -name=Q; " \
	"flis_setgroup R Q; flis_setgroup G Q; flis_setgroup B Q"
CALIBRATED(pcc_of_a_group_with_a_layer_solved_again, GROUP_OF_THREE("fmul 0.6; "), TRUE, "flis_hist_delete #arith.fmul", GROUP_OF_THREE(""))

/* 3.  A resampling with equal factors is amended to other ones, or to one that does not take the solution along: the solution shows the
 * same sky in the new pixels, or it is removed, and this is said */
static void fits_or_is_removed(const char *start, const char *amended, double fx, double fy) {
	double ra[3], dec[3];
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	run("load solved.fit");
	for (int i = 0; i < 3; i++)
		pix2wcs(gfit, 6. + 16. * i, 30. - 11. * i, &ra[i], &dec[i]);
	DO("close");
	run(start);
	run("resample 0.5");
	run(amended);
	cr_assert_eq(gfit->rx, (guint)(SW * fx), "setup: %u pixels wide", gfit->rx);
	if (!gfit->keywords.wcslib) {
		cr_expect(strstr(said->str, "solution") && strstr(said->str, "removed"), "the solution is gone and nothing is said: %s", said->str);
		return;
	}
	for (int i = 0; i < 3; i++) {
		double x, y;
		wcs2pix(gfit, ra[i], dec[i], &x, &y);
		cr_expect(fabs(x - fx * (6. + 16. * i)) < 0.6 && fabs(y - fy * (30. - 11. * i)) < 0.6,
				"point %d: the solution shows %.2f %.2f, right is %.2f %.2f", i, x, y, fx * (6. + 16. * i), fy * (30. - 11. * i));
	}
}
#define TO(x, y, wcs) "flis_amend #geometry.resample toX=" #x "|toY=" #y "|interp=4|clamp=1|update_wcs=" #wcs
Test(history_sequences, resampling_amended_to_unequal_factors) { fits_or_is_removed("load solved.fit", TO(36, 18, 0), 0.75, 0.5); }
Test(history_sequences, resampling_of_a_layer_amended_to_leave_the_solution) { fits_or_is_removed("load solved.fit; flis_promote -name=A", TO(12, 9, 0), 0.25, 0.25); }
Test(history_sequences, control_resampling_amended_to_equal_factors) { fits_or_is_removed("load solved.fit", TO(12, 9, 1), 0.25, 0.25); }
SOLVED_AGAIN(resampling_amended_to_unequal_factors_and_back, "load solved.fit; resample 0.5; " TO(36, 18, 0) "; " TO(24, 18, 1), "load solved.fit; resample 0.5")
SOLVED_AGAIN(resampling_amended_to_unequal_factors_and_back_and_deleted, "load solved.fit; resample 0.5; " TO(36, 18, 0) "; " TO(24, 18, 1)
	"; flis_hist_delete #geometry.resample", "load solved.fit")

/* 4.  A solution that was removed or replaced stays away, also if the replay starts at a stored state from the time when it was there */
SOLVED_AGAIN(removed_solution_of_a_stored_state_mirror_deleted, "load a.fit; gauss 0.7; " NEW "mirrorx; addwcs; flis_hist_delete #geometry.mirrorx", NULL)
SOLVED_AGAIN(replaced_solution_of_a_stored_state_mirror_deleted, "load solved.fit; crop 5 6 30 20; mirrory; undo; " NEW
	"redo; flis_hist_delete #geometry.mirrory", "load solved.fit; crop 5 6 30 20")
SOLVED_AGAIN(control_removed_solution_of_a_layer_mirror_deleted, "load a.fit; flis_promote -name=A; gauss 0.7; " NEW
	"mirrorx; addwcs; flis_hist_delete #geometry.mirrorx", NULL)

/* 6.  At an insertion point the image has the pixel size of its pixels there */
static void pixel_size_at(const char *step, const char *op) {
	run("load a.fit");	/* 3.76 um */
	run(step);
	cr_assert_float_eq(gfit->keywords.pixel_size_x, 7.52, 1e-3, "setup: %f", gfit->keywords.pixel_size_x);
	gchar *line = g_strdup_printf("flis_editat #%s", op);
	run(line);
	g_free(line);
	cr_expect_eq(gfit->rx, SW);
	cr_expect_float_eq(gfit->keywords.pixel_size_x, 3.76, 1e-3, "x: %f um for the pixels before the step, right is 3.76", gfit->keywords.pixel_size_x);
	cr_expect_float_eq(gfit->keywords.pixel_size_y, 3.76, 1e-3, "y: %f um for the pixels before the step, right is 3.76", gfit->keywords.pixel_size_y);
	run("flis_editat cancel");
	cr_expect_float_eq(gfit->keywords.pixel_size_x, 7.52, 1e-3, "after the insertion: %f um", gfit->keywords.pixel_size_x);
}
Test(history_sequences, pixel_size_at_an_insertion_point_before_a_resampling) { pixel_size_at("resample 0.5", "geometry.resample"); }

/* 8.  The text of a stretch gives the strength as the slider and the command have it, ln(1 + D); the step keeps D */
static const nde_record *last_step(GPtrArray **a) {
	*a = nde_history_snapshot(NULL);
	cr_assert(*a && (*a)->len, "setup: no step");
	return (*a)->pdata[(*a)->len - 1];
}

static void expect_amount(const char *command, const char *amount) {
	GPtrArray *a;
	const nde_record *r = last_step(&a);
	cr_expect(r->summary && strstr(r->summary, amount), "%s: the history has \"%s\" instead of \"%s\"", command, r->summary, amount);
	g_ptr_array_unref(a);
}

Test(history_sequences, strength_in_the_text_of_a_stretch) {
	static const char *const commands[] = { "ght -D=1 -B=2 -SP=0.3", "ght -D=1 -B=2 -SP=0.3 -sat", "invght -D=1 -B=2 -SP=0.3", "invght -D=1 -B=2 -SP=0.3 -sat",
		"modasinh -D=1 -SP=0.3", "modasinh -D=1 -SP=0.3 -sat", "invmodasinh -D=1 -SP=0.3", "invmodasinh -D=1 -SP=0.3 -sat",
		"autoghs -linked 0 1.718281828" /* takes D itself */ };
	run("load a.fit");
	for (guint i = 0; i < G_N_ELEMENTS(commands); i++) {
		run(commands[i]);
		cr_expect(strstr(said->str, "amount: 1.000000"), "%s: the log has %s", commands[i], said->str);
		expect_amount(commands[i], "amount: 1.000000");
		run("undo");
	}
	/* the text is made again when the step is amended */
	run("ght -D=1 -B=2 -SP=0.3");
	GPtrArray *a;
	gchar **values = g_strsplit(last_step(&a)->params, ";", -1);
	for (int i = 0; values[i]; i++) {
		if (g_str_has_prefix(values[i], "D=")) {
			g_free(values[i]);
			values[i] = g_strdup("D=6.38905609893");
		}
	}
	gchar *joined = g_strjoinv("|", values), *line = g_strdup_printf("flis_amend #stretch.ghs %s", joined);
	g_ptr_array_unref(a);
	run(line);
	expect_amount("amended", "amount: 2.000000");
	g_free(line);
	g_free(joined);
	g_strfreev(values);
}

static gboolean file_has_card(const char *name, const char *text) {
	fitsfile *f;
	int status = 0, n = 0;
	gboolean found = FALSE;
	char card[FLEN_CARD];
	fits_open_file(&f, name, READONLY, &status);
	fits_get_hdrspace(f, &n, NULL, &status);
	for (int i = 1; i <= n && !status; i++)
		if (!fits_read_record(f, i, card, &status) && g_str_has_prefix(card, "HISTORY") && strstr(card, text))
			found = TRUE;
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s", name);
	return found;
}
Test(history_sequences, strength_in_the_history_card_of_a_stretch) {
	run("load a.fit; ght -D=1 -B=2 -SP=0.3; save stretched");
	cr_assert(file_has_card("stretched.fit", "GHS pivot: 0.300000"), "setup: no card of the stretch");
	cr_expect(file_has_card("stretched.fit", "amount: 1.000000"), "no such card");
}

Test(history_sequences, control_parameter_of_a_stretch) {
	GPtrArray *a;
	double d = 0.;
	run("load a.fit; ght -D=1 -B=2 -SP=0.3");
	const nde_record *r = last_step(&a);
	const char *at = strstr(r->params, "D=");
	cr_assert(at, "setup: %s", r->params);
	d = g_ascii_strtod(at + 2, NULL);
	cr_expect_float_eq(d, G_E - 1., 1e-6, "D is %f", d);
	g_ptr_array_unref(a);
	run("linstretch -BP=0.1");
	r = last_step(&a);
	cr_expect(strstr(r->summary, "0.100000"), "%s", r->summary);
	g_ptr_array_unref(a);
}

/* ---- batch 24, second part ------------------------------------------------- */

/* One undo gives the document of @undone (NULL: not compared), one redo what it was before.  The history gives what is shown */
static void undone_once(const char *lines, const char *undone) {
	struct seen wanted = { 0 };
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	if (undone) {
		run(undone);
		wanted = look_solved();
		DO("close");
	}
	run(lines);
	struct seen end = look_solved();
	run("undo");
	struct seen is = look_solved();
	if (undone)
		compare(&is, &wanted, TRUE, "undone");
	forget(&is);
	run("redo");
	is = look_solved();
	compare(&is, &end, TRUE, "done again");
	forget(&is);
	forget(&end);
	forget(&wanted);
}
#define UNDONE_ONCE(name, lines, undone) Test(history_sequences, name) { undone_once(lines, undone); }

/* B1.  A script that can be repeated gives the image another size through its pixels.  The solution of what comes after it is that of the
 * same steps without the script, or without the step that is undone */
#define SOLVED_CUT(how) "load solved.fit; flis_promote -name=A; crop 1 1 20 18; py: " how "; "
#define SOLVED_NOT_CUT "load solved.fit; flis_promote -name=A; crop 1 1 20 18; "
#define REPEATABLE "declare, cut, args"
EDITED(solution_script_that_cuts_deleted_mirrored, SOLVED_CUT(REPEATABLE) "mirrorx; " SCRIPT_GONE, SOLVED_NOT_CUT "mirrorx")
EDITED(solution_script_that_cuts_deleted_cropped, SOLVED_CUT(REPEATABLE) "crop 2 1 10 9; " SCRIPT_GONE, SOLVED_NOT_CUT "crop 2 1 10 9")
UNDONE_ONCE(solution_of_a_linked_duplicate_after_a_script_that_cuts, SOLVED_CUT(REPEATABLE) "resample 0.5; !flis_duplicate @1 -linked",
	SOLVED_CUT(REPEATABLE) "!flis_duplicate @1 -linked")
EDITED(control_solution_script_that_cuts_deleted_nothing_after_it, SOLVED_CUT(REPEATABLE) SCRIPT_GONE, SOLVED_NOT_CUT)

/* What was said without the names of the undone operations, which can have "mask" in them */
static gboolean says_of_masks(const char *text) {
	gchar **l = g_strsplit(text, "\n", -1);
	gboolean found = FALSE;
	for (int i = 0; l[i]; i++)
		found |= !g_str_has_prefix(l[i], "Undo") && !g_str_has_prefix(l[i], "Redo") && !g_str_has_prefix(l[i], "Running command")
			&& (strstr(l[i], "mask") || strstr(l[i], "separate"));
	g_strfreev(l);
	return found;
}

/* B2.  A script file changes the masks of a linked duplicate or of its source.  After @steps undos and redos each layer has the masks and
 * the pixels that it had, or it is said that a mask is missing or that the duplicate is separate.  In no case has it the mask of another */
static void masks_after_a_script_file(const char *lines, int steps) {
	run(lines);
	struct seen was = look();
	struct masks end = masks_now();
	gboolean told = FALSE;
	for (int i = 0; i < 2 * steps; i++) {
		if (!(i < steps ? undos() : redos())) {	/* an entry was dropped */
			cr_expect(told, "nothing to %s, and nothing was said", i < steps ? "undo" : "redo");
			continue;
		}
		const gboolean done = carry_out(i < steps ? "undo" : "redo");
		told |= !done || says_of_masks(said->str);
		expect_replay(i < steps ? "undone" : "done again");
	}
	struct masks is = masks_now();
	cr_assert_eq(is.n, end.n, "%d layers instead of %d", is.n, end.n);
	for (int i = 0; i < is.n; i++) {
		for (int k = 0; k < 2; k++) {
			const char *what = k ? "layer mask" : "processing mask";
			if (g_strcmp0(is.of[i][k], end.of[i][k]))
				cr_expect(told && !is.of[i][k], "done again: the %s of layer %d is %.8s, it was %.8s%s", what, is.item[i],
						is.of[i][k] ? is.of[i][k] : "none", end.of[i][k] ? end.of[i][k] : "none", told ? "" : ", and nothing is said");
		}
	}
	struct seen now = look();
	for (int i = 0; i < now.n; i++) {
		cr_expect_eq(now.len[i], was.len[i], "layer %d has another size", i + 1);
		if (now.len[i] == was.len[i])
			cr_expect_lt(largest_difference(now.pix[i], was.pix[i], now.len[i]), 2e-5, "layer %d has other pixels", i + 1);
	}
	forget(&now);
	forget(&was);
	save_and_open();
	struct masks opened = masks_now();
	for (int i = 0; i < is.n && i < opened.n; i++)
		cr_expect(!g_strcmp0(is.of[i][1], opened.of[i][1]), "saved and opened: layer %d has another layer mask", is.item[i]);
	forget_masks(&opened);
	forget_masks(&is);
	forget_masks(&end);
}
#define SCRIPT_MASKS(name, lines, steps) Test(history_sequences, name) { masks_after_a_script_file(lines, steps); }
#define COPIED_WITH_MASK ONE "mask_from_lum -layermask=1; " LINKED
SCRIPT_MASKS(script_file_clears_the_mask_of_the_source_of_a_duplicate, TWO "mask_from_lum -layermask=2; flis_duplicate 2 -linked; !flis_clearmask 2", 1)
SCRIPT_MASKS(script_file_moves_the_mask_to_the_duplicate, COPIED_WITH_MASK "!flis_movemask @1 @2", 1)
SCRIPT_MASKS(script_file_sets_the_mask_of_a_duplicate, COPIED_WITH_MASK "!flis_setmask @2 mono.fit -bitpix=32", 1)
SCRIPT_MASKS(script_file_mirrors_a_duplicate_with_a_mask, COPIED_WITH_MASK "fmul 0.9; !mirrorx", 2)
SCRIPT_MASKS(control_mask_of_a_duplicate_set_by_hand, COPIED_WITH_MASK "flis_setmask @2 mono.fit -bitpix=32", 2)

/* B3.  A script file mirrors or turns the layer after a step.  The undo of the step gives back the layer mask with the pixels */
#define MASK_TURNED(name, turn) UNDONE_ONCE(name, ONE FILE_MASK "fmul 0.9; " turn, ONE FILE_MASK)
MASK_TURNED(layer_mask_after_undo_mirrored_by_a_script_file, "!mirrorx")
MASK_TURNED(layer_mask_after_undo_turned_over_by_a_script_file, "!rotatepi")
MASK_TURNED(control_layer_mask_after_undo_cropped_by_a_script_file, "!crop 2 3 25 20")

/* B4.  While steps are inserted into the history of A, a step of B is undone, and a script file changed B after it */
#define NOT_INSERTED "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_active_layer @1; fmul 0.8; neg"
#define OTHER_UNDONE "; flis_active_layer @2; gauss 0.7; !fmul 0.85; undo"
SEQ(other_layer_undone_in_a_cancelled_insertion, .before = NOT_INSERTED "; flis_editat #arith.neg" OTHER_UNDONE, .edit = "flis_editat cancel",
	.wanted = NOT_INSERTED, .end = RIGHT)
SEQ(other_layer_undone_in_an_insertion, .before = NOT_INSERTED "; flis_editat #arith.neg; fmul 0.9" OTHER_UNDONE, .edit = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_active_layer @1; fmul 0.8; fmul 0.9; neg", .end = RIGHT)
SEQ(control_other_layer_undone_without_an_insertion, .before = NOT_INSERTED "; flis_active_layer @2; gauss 0.7; !fmul 0.85", .edit = "undo",
	.wanted = NOT_INSERTED, .end = RIGHT)

/* B5.  A duplicate that cannot follow the undo of its source is separate, which is said, and stays as it is: place, pixels, masks */
static gchar *second_layer(const struct seen *s) {
	gchar **l = g_strsplit(s->text, "\n", -1), *t = g_strdup_printf("%s\n%s", l[3], l[4]);
	g_strfreev(l);
	return t;
}

static void separate_stays(const char *lines) {
	run(lines);
	struct seen was = look();
	gchar *text = second_layer(&was);
	run("undo");
	gboolean separate = strstr(said->str, "separate") != NULL;
	for (int i = 0; i < 2; i++) {
		const char *when = i ? "done again" : "undone";
		struct seen is = look();
		if (separate || i) {	/* else it follows its source for the time being */
			gchar *t = second_layer(&is), *d = differences(t, text);
			cr_expect_str_empty(d, "%s:%s", when, d);
			g_free(d);
			g_free(t);
			cr_assert_eq(is.len[1], was.len[1]);
			cr_expect_lt(largest_difference(is.pix[1], was.pix[1], is.len[1]), 2e-5, "%s: other pixels", when);
		}
		forget(&is);
		expect_replay(when);
		if (!i)
			run("redo");
		separate |= strstr(said->str, "separate") != NULL;
	}
	g_free(text);
	forget(&was);
}
#define CROPPED_AND_COPIED ONE FILE_MASK "crop 2 3 25 20; !flis_duplicate @1 "
Test(history_sequences, separate_duplicate_mirrored_by_a_script_file_stays) { separate_stays(CROPPED_AND_COPIED "-linked; flis_active_layer @2; !mirrorx"); }
Test(history_sequences, control_duplicate_that_was_never_linked_stays) { separate_stays(CROPPED_AND_COPIED "; flis_active_layer @2; !mirrorx"); }

/* B6.  A layer mask of the size of the image at the insertion point does not fit the layer afterwards */
static void mask_fits_after_insertion(const char *step, const char *end) {
	run("load a.fit; flis_promote -name=A; fmul 0.9; flis_addlayer c.fit -name=C; gauss 0.7; flis_flatten; crop 2 3 25 20");
	run("flis_editat #arith.fmul");
	cr_assert_eq(gfit->rx, SW, "setup: the image at the insertion point");
	carry_out("flis_setmask @1 mono.fit -bitpix=32");	/* or it is refused */
	gboolean told = says_of_masks(said->str);
	run(step);
	run(end);
	told |= says_of_masks(said->str);
	struct seen was = { 0 };
	for (int i = 0; i < 2; i++) {
		const flis_layer_t *y = com.uniq->layers->data;
		cr_expect(!y->lmask || (y->lmask->w == y->fit->rx && y->lmask->h == y->fit->ry), "%s: a layer mask of %zux%zu on a layer of %ux%u",
				i ? "saved and opened" : end, (size_t)(y->lmask ? y->lmask->w : 0), (size_t)(y->lmask ? y->lmask->h : 0), y->fit->rx, y->fit->ry);
		cr_expect(y->lmask || told, "the layer mask is gone and nothing is said");
		if (!i) {
			was = look();
			save_and_open();
		}
	}
	struct seen is = look();
	compare(&is, &was, TRUE, "saved and opened");
	forget(&is);
	forget(&was);
}
Test(history_sequences, layer_mask_set_in_a_cancelled_insertion_fits) { mask_fits_after_insertion("", "flis_editat cancel"); }
Test(history_sequences, layer_mask_set_in_an_insertion_without_steps_fits) { mask_fits_after_insertion("", "flis_editat done"); }
Test(history_sequences, control_layer_mask_set_in_an_insertion_with_a_step_fits) { mask_fits_after_insertion("fmul 0.9", "flis_editat done"); }
/* ---- batch 24, written after the fixes -------------------------------------- */

/* The calibration of an image that is a linked duplicate, the source of one, or a part of a merge, or that has moved since */
CALIBRATED(pcc_of_a_layer_solved_again_then_cropped, "load wrong.fit; flis_promote -name=A; " CAST RIGHT_ONE PCC "crop 3 4 190 150", FALSE, NO_CAST,
	"load colours.fit; flis_promote -name=A; " RIGHT_ONE PCC "crop 3 4 190 150")
CALIBRATED(pcc_of_a_linked_duplicate_solved_again, "load wrong.fit; flis_promote -name=A; " CAST "flis_duplicate A -linked; flis_active_layer 2; "
	RIGHT_ONE PCC "mirrory", FALSE, NO_CAST,
	"load wrong.fit; flis_promote -name=A; flis_duplicate A -linked; flis_active_layer 2; " RIGHT_ONE PCC "mirrory")
CALIBRATED(pcc_of_a_merged_layer_solved_again, "load wrong.fit; flis_promote -name=A; " CAST RIGHT_ONE PCC "flis_addlayer colours.fit -name=B; "
	"flis_setopacity B 0.3; flis_flatten", FALSE, NO_CAST,
	"load wrong.fit; flis_promote -name=A; " RIGHT_ONE PCC "flis_addlayer colours.fit -name=B; flis_setopacity B 0.3; flis_flatten")

static void calibrated_as_recorded(const char *lines) {
	prepare_calibration();
	run(lines);
	run(NO_CAST);
	cr_expect(strstr(said->str, "recorded calibration"), "%s", said->str);
	cr_expect_not(strstr(said->str, "no WCS data"), "%s", said->str);
	cr_expect(strstr(said->str, "needs the plate solution"), "%s", said->str);
	remove_catalogue();
}
/* no solution any more: the recorded factors, and the reason */
Test(history_sequences, pcc_of_an_image_whose_solution_was_removed) { calibrated_as_recorded("load wrong.fit; " CAST RIGHT_ONE PCC "addwcs"); }

/* the resampling takes the solution away, and brings it back when it is deleted */
SOLVED_AGAIN(solution_dropped_by_a_resampling_that_is_deleted, "load solved.fit; resample 0.5; " TO(36, 18, 0) "; flis_hist_delete #geometry.resample",
	"load solved.fit")

/* Masks that a script file changed: more than one step, the processing mask, a mask that was changed before the turn */
UNDONE_ONCE(layer_mask_after_undo_mirrored_twice_by_a_script_file, ONE FILE_MASK "fmul 0.9; !mirrorx; !mirrory", ONE FILE_MASK)
UNDONE_ONCE(layer_mask_after_undo_set_and_mirrored_by_a_script_file, ONE "fmul 0.9; !flis_setmask @1 mono.fit -bitpix=32; !mirrorx",
	ONE "!flis_setmask @1 mono.fit -bitpix=32")
SCRIPT_MASKS(script_file_clears_the_mask_of_a_duplicate, COPIED_WITH_MASK "!flis_clearmask @2", 1)
SCRIPT_MASKS(script_file_clears_the_processing_mask_of_a_duplicate, ONE "mask_from_lum; " LINKED "!clear_mask", 1)
SCRIPT_MASKS(script_file_clears_the_mask_and_the_undo_is_repeated, COPIED_WITH_MASK "!flis_clearmask @2; undo; redo", 1)
SCRIPT_MASKS(script_file_clears_the_mask_of_a_cropped_duplicate, ONE "mask_from_lum -layermask=1; crop 2 3 25 20; " LINKED "!flis_clearmask @2", 2)

/* and nothing of this is stored for the work without script files */
Test(history_sequences, no_masks_stored_without_a_script_file) {
	run(ONE "mask_from_lum -layermask=1; fmul 0.9; mirrorx; " LINKED "flis_active_layer @1; fmul 0.8; rotatepi; crop 2 3 25 20; gauss 0.7");
	int n = 0;
	for (; undos(); n++) {
		for (GList *l = com.uniq->undo_stack; l; l = l->next)
			cr_expect_not(((historic *)l->data)->lmask_too, "\"%s\" has the layer mask", ((historic *)l->data)->history);
		run("undo");
		for (GList *l = com.uniq->redo_stack; l; l = l->next)
			cr_expect_null(((historic *)l->data)->copy_masks, "\"%s\" has masks of the duplicate", ((historic *)l->data)->history);
	}
	cr_assert_geq(n, 6, "setup: %d entries", n);
}

/* The centre of the image in the header (OBJCTRA, OBJCTDEC, RA, DEC) after an edit that moves the solution: that of the document @as
 * or, if this is NULL, for an image that was solved again, the one of its solution */
static gchar *centres(void) {
	GString *s = g_string_new(NULL);
	for (GSList *l = is_current_image_flis() ? com.uniq->layers : NULL; l || !s->len; l = l ? l->next : NULL) {
		const wcs_info *w = &(l ? ((flis_layer_t *)l->data)->fit : gfit)->keywords.wcsdata;
		g_string_append_printf(s, "'%s' '%s' %.6f %.6f\n", w->objctra, w->objctdec, w->ra, w->dec);
	}
	return g_string_free(s, FALSE);
}

static void centre_after(const char *lines, const char *as) {
	fitsfile *f;
	int status = 0;
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	write_with_row_order("new.fit", "TOP-DOWN", TRUE);
	write_with_row_order("centre.fit", "TOP-DOWN", TRUE);	/* and what the telescope wrote */
	fits_open_file(&f, "new.fit", READWRITE, &status);
	fits_update_key(f, TDOUBLE, "CRVAL2", &(double){ 41.5 }, "", &status);
	fits_close_file(f, &status);
	fits_open_file(&f, "centre.fit", READWRITE, &status);
	fits_update_key(f, TSTRING, "OBJCTRA", "05 21 00.000", "", &status);
	fits_update_key(f, TSTRING, "OBJCTDEC", "+41 03 00.000", "", &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the files");
	run(lines);
	gchar *is = centres();
	if (as) {
		DO("close");
		run(as);
		gchar *wanted = centres();
		cr_expect_str_eq(is, wanted);
		g_free(wanted);
	} else {
		double ra, dec;
		center2wcs(gfit, &ra, &dec);
		cr_expect_float_eq(dec, 41.5, 0.01, "setup: the solution is at %f", dec);
		cr_expect(fabs(gfit->keywords.wcsdata.ra - ra) < 1e-6 && fabs(gfit->keywords.wcsdata.dec - dec) < 1e-6, "%s: right is %f %f", is, ra, dec);
		cr_expect(g_str_has_prefix(gfit->keywords.wcsdata.objctdec, "+41 2") || g_str_has_prefix(gfit->keywords.wcsdata.objctdec, "+41 3"), "%s", is);
	}
	g_free(is);
}
#define CENTRE(name, lines, as) Test(history_sequences, centre_##name) { centre_after(lines, as); }
#define NO_CROP "; flis_hist_delete #geometry.crop"
CENTRE(not_in_the_file, "load solved.fit; crop 3 4 30 20" NO_CROP, "load solved.fit")
CENTRE(of_the_file, "load centre.fit; crop 3 4 30 20" NO_CROP, "load centre.fit")
CENTRE(of_the_file_and_cropped, "load centre.fit; crop 3 4 30 20; mirrory" NO_CROP, "load centre.fit; mirrory")
CENTRE(of_an_image_solved_again, "load solved.fit; crop 3 4 30 20; addwcs new.fit" NO_CROP, NULL)
CENTRE(of_the_file_and_solved_again, "load centre.fit; crop 3 4 30 20; addwcs new.fit" NO_CROP, NULL)
CENTRE(of_a_linked_duplicate, "load solved.fit; flis_promote -name=A; crop 3 4 30 20; flis_duplicate 1 -linked" NO_CROP,
	"load solved.fit; flis_promote -name=A; flis_duplicate 1 -linked")
CENTRE(of_a_merged_layer, "load solved.fit; flis_addlayer b.fit -name=B; flis_active_layer @1; crop 3 4 30 20; flis_flatten" NO_CROP
	"; flis_hist_delete #document.flatten", "load solved.fit; flis_addlayer b.fit -name=B")

/* ---- batch 25: SPCC in the history ------------------------------------------- */

/* A replay of SPCC calculates with the sensor, the filters, the low pass filter and the white reference of the run that was recorded,
 * whatever else the database has by then, and when it was not read yet in this session.  If one of them is no longer there, the recorded
 * factors are applied, and a message names it.  The database (the folder of the user's data is the one of the session), the catalogue
 * with the spectra and the curves are made here */
#include "algos/spcc.h"
extern gboolean spcc_metadata_loaded;	/* FALSE: the state at the start of the program */

/* Within its band the response falls or rises; the entries that are not used ("A...", "Z...") do the opposite of the used ones ("M...").
 * The stars have one level in a band, and the white reference has a slope, so only the right ones give the right factors */
static double curve(int type, int band, gboolean used, double wl) {
	const double c = 0.9 * cos(G_PI * (wl - 360.) / 120.), within = used ? 1. + c : 1. - c;
	if (type == WB_REFS)
		return pow(wl / 550., used ? 3. : -4.);
	if (band < 0)
		return within;
	const double from[] = { 600., 480., 360. };
	return wl >= from[band] && wl <= from[band] + 120. ? (type == OSC_SENSORS ? within : sqrt(within)) : 0.;
}

static void write_entry(char first, int type, int band) {
	static const char *types[] = { NULL, "MONO_SENSOR", "OSC_SENSOR", "MONO_FILTER", "OSC_FILTER", "OSC_LPF", "WB_REF" };
	static const char *names[] = { NULL, "sensor", "camera", NULL, "oscfilter", "lowpass", "white" };
	static const char *bands[] = { "RED", "GREEN", "BLUE" }, *filters[] = { "red", "green", "blue" };
	const char *name = type == MONO_FILTERS ? filters[band] : names[type];
	GString *s = g_string_new("[");
	for (int b = 0; b < (type == OSC_SENSORS ? 3 : 1); b++) {
		const int of = type == OSC_SENSORS ? b : band;
		g_string_append_printf(s, "%s{\"type\":\"%s\",\"model\":\"%c%s\",\"name\":\"%c%s%s\",\"manufacturer\":\"none\",\"dataSource\":\"test\","
				"\"dataQualityMarker\":1,\"version\":1,\"is_dslr\":true,", b ? "," : "", types[type], first, name, first, name,
				type == OSC_SENSORS ? filters[b] : "");
		if (of >= 0)
			g_string_append_printf(s, "\"channel\":\"%s\",", bands[of]);
		for (int v = 0; v < 2; v++) {
			g_string_append(s, v ? "]},\"values\":{\"range\":1,\"value\":[" : "\"wavelength\":{\"units\":\"nm\",\"value\":[");
			for (int wl = 330; wl <= 1030; wl += 5)
				g_string_append_printf(s, "%s%.5f", wl > 330 ? "," : "", v ? curve(type, of, first == 'M', wl) : wl);
		}
		g_string_append(s, "]}}");
	}
	g_string_append_c(s, ']');
	gchar *file = g_strdup_printf("%s/%c%s.json", siril_get_spcc_repo_path(), first, name);
	cr_assert(g_file_set_contents(file, s->str, -1, NULL));
	g_free(file);
	g_string_free(s, TRUE);
}

static void remove_database(void) {
	const gchar *path = siril_get_spcc_repo_path();
	GDir *d = g_dir_open(path, 0, NULL);
	for (const gchar *n; d && (n = g_dir_read_name(d)); ) {
		gchar *file = g_build_filename(path, n, NULL);
		g_unlink(file);
		g_free(file);
	}
	if (d)
		g_dir_close(d);
	g_rmdir(path);
}

/* The entries @firsts of each kind, without the names in @without.  Read again now, or not read yet as in a new session */
static void database(const char *firsts, const char *without, gboolean read_now) {
	static const struct { const char *name; int type, band; } kinds[] = { { "sensor", MONO_SENSORS, -1 }, { "red", MONO_FILTERS, 0 },
		{ "green", MONO_FILTERS, 1 }, { "blue", MONO_FILTERS, 2 }, { "camera", OSC_SENSORS, -1 }, { "oscfilter", OSC_FILTERS, -1 },
		{ "lowpass", OSC_LPFS, -1 }, { "white", WB_REFS, -1 } };
	remove_database();
	load_all_spcc_metadata();	/* empty */
	cr_assert(!com.spcc_data.mono_sensors && !com.spcc_data.wb_ref, "setup: a database of somebody else");
	if (*firsts)
		cr_assert_eq(g_mkdir_with_parents(siril_get_spcc_repo_path(), 0755), 0);
	for (const char *f = firsts; *f; f++)
		for (guint i = 0; i < G_N_ELEMENTS(kinds); i++) {
			gchar *name = g_strdup_printf("%c%s", *f, kinds[i].name);
			gchar **not = g_strsplit(without, " ", -1);
			if (!g_strv_contains((const gchar * const *)not, name))
				write_entry(*f, kinds[i].type, kinds[i].band);
			g_strfreev(not);
			g_free(name);
		}
	spcc_metadata_loaded = FALSE;
	if (read_now)
		load_all_spcc_metadata();
}

static guint16 half(double v) {	/* 2^-14 <= v < 2^16 */
	int e;
	const double m = frexp(v, &e);
	return ((e + 14) << 10) + (int)((2. * m - 1.) * 1024.);
}

/* The local Gaia catalogue with the stars of write_colours(); all of them are in the healpixel 1 of the level 1 */
static void prepare_spectra(void) {
	g_setenv("XDG_DATA_HOME", session_dir, TRUE);
	prepare_calibration();
	cr_assert(g_str_has_prefix(siril_get_spcc_repo_path(), session_dir), "setup: the database would be the user's");
	g_free(com.pref.catalogue_paths[5]);
	com.pref.catalogue_paths[5] = g_strdup(session_dir);
	guint8 header[128] = "Siril Gaia DR3 xp_sampled, test";
	header[48] = 3;		/* DR3 */
	header[49] = 1;		/* level of the index */
	header[50] = 2;		/* xp_sampled */
	header[51] = 1;		/* in 12 parts, of the level 0, with 4 healpixels each; the search looks at the neighbours, too */
	FILE *f = NULL;
	for (int part = 11; part >= 0; part--) {
		const guint32 n = part ? 0 : PSTARS, index[4] = { 0, n, n, n };
		header[53] = part;
		header[57] = 4 * part;
		header[61] = 4 * part + 3;
		gchar *name = g_strdup_printf("siril_cat0_healpix1_xpsamp_%d.dat", part);
		if (f)
			fclose(f);
		f = g_fopen(name, "wb");
		cr_assert(f && fwrite(header, sizeof header, 1, f) == 1 && fwrite(index, sizeof index, 1, f) == 1);
		g_free(name);
	}
	run("load right.fit");
	for (int k = 0; k < PSTARS; k++) {
		double x, y, ra, dec;
		star_place(k, &x, &y);
		pix2wcs(gfit, x + 0.5, y + 0.5, &ra, &dec);
		SourceEntryXPsamp s = { .ra_scaled = ra / 360. * INT32_MAX, .dec_scaled = dec / 360. * INT32_MAX, .mag_scaled = 9000 + 50 * k };
		for (int i = 0; i < XPSAMPLED_LEN; i++) {	/* the colours of the image, with soft steps between the bands */
			const double wl = 336. + 2. * i, r = 1. / (1. + exp((600. - wl) / 3.)), b = 1. / (1. + exp((wl - 480.) / 3.));
			const double level = r * (1. + 0.1 * (k % 3)) + b * (1. + 0.1 * ((k + 2) % 3)) + (1. - r - b) * (1. + 0.1 * ((k + 1) % 3));
			s.flux[i] = half(level * 550. / wl);
		}
		cr_assert_eq(fwrite(&s, sizeof s, 1, f), 1);
	}
	fclose(f);
	DO("close");
	com.pref.spcc.is_mono = TRUE;
	database("MZ", "", TRUE);
}

static void remove_spectra(void) {
	remove_database();
	remove_catalogue();
}

#define WITH_MONO "spcc -catalog=localgaia -limitmag=12 -monosensor=Msensor -rfilter=Mred -gfilter=Mgreen -bfilter=Mblue -whiteref=Mwhite; "
#define WITH_OSC "spcc -catalog=localgaia -limitmag=12 -oscsensor=Mcamera -oscfilter=Moscfilter -osclpf=Mlowpass -whiteref=Mwhite; "
#define WITH_NARROW "spcc -catalog=localgaia -limitmag=12 -monosensor=Msensor -rfilter=Mred -gfilter=Mgreen -bfilter=Mblue -whiteref=Mwhite " \
	"-narrowband -rwl=656 -gwl=501 -bwl=440 -rbw=12 -gbw=12 -bbw=12; "

/* what the dialog starts with a group selected; there is no command for it */
static void calibrate_group_with_spectra(void) {
	struct photometric_cc_data *pcc = calloc(1, sizeof(*pcc));
	pcc->catalog = CAT_LOCAL_GAIA_XPSAMP;
	pcc->mag_mode = LIMIT_MAG_ABSOLUTE;
	pcc->magnitude_arg = 12.;
	pcc->bg_auto = TRUE;
	pcc->t0 = -2.8;
	pcc->t1 = 2.;
	pcc->spcc = pcc->spcc_mono_sensor = TRUE;
	pcc->selected_sensor_m = get_favourite_spccobject(com.spcc_data.mono_sensors, "Msensor");
	pcc->selected_filter_r = get_favourite_spccobject(com.spcc_data.mono_filters[0], "Mred");
	pcc->selected_filter_g = get_favourite_spccobject(com.spcc_data.mono_filters[1], "Mgreen");
	pcc->selected_filter_b = get_favourite_spccobject(com.spcc_data.mono_filters[2], "Mblue");
	pcc->selected_white_ref = get_favourite_spccobject(com.spcc_data.wb_ref, "Mwhite");
	pcc->selected_sensor_osc = pcc->selected_filter_osc = pcc->selected_filter_lpf = -1;
	pcc->destroy_fn = free_photometric_cc_data;
	struct flis_group_calib_args *p = new_flis_group_calib_args();
	p->kind = FLIS_GROUP_CALIB_PCC;
	p->group_id = ((flis_group_t *)com.uniq->groups->data)->item_id;
	p->pcc = pcc;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook = flis_group_calibration_hook;
	args->user = p;
	args->description = g_strdup("Spectrophotometric CC (group)");
	args->invalidate_flags = FLIS_INV_ALL;
	g_string_truncate(said, 0);
	cr_assert(start_in_new_thread(generic_layer_worker, args));
	cr_assert_eq(GPOINTER_TO_INT(waiting_for_thread()), 0, "setup: the group is not calibrated: %s", said->str);
	run_idles();
}

static void calibrate(const char *lines, gboolean group) {
	run(lines);
	if (group)
		calibrate_group_with_spectra();
	cr_assert_not(strstr(said->str, "could not be re-run"), "setup: %s", said->str);
}

static void same_factors(const struct seen *wanted, const char *when) {
	struct seen is = look();
	tolerance = 1e-4;
	compare(&is, wanted, FALSE, when);
	forget(&is);
}

/* The step before the calibration is deleted when the database is another one: the image of @as, calculated again */
static void with_the_same_curves(const char *lines, const char *as, gboolean group, const char *firsts, const char *without, gboolean read_now,
		const char *edit) {
	prepare_spectra();
	calibrate(as, group);
	struct seen wanted = look();
	DO("close");
	calibrate(lines, group);
	database(firsts, without, read_now);
	run(edit);
	cr_expect_not(strstr(said->str, "could not be re-run"), "the calibration was not calculated again: %s", said->str);
	same_factors(&wanted, "calculated again");
	forget(&wanted);
	remove_spectra();
}
#define ALONE "load right.fit; flis_promote -name=A; "
#define SPCC_AGAIN(name, step, ...) Test(history_sequences, name) { with_the_same_curves(ALONE CAST step, ALONE step, FALSE, __VA_ARGS__); }
#define SPCC_GROUP(name, ...) Test(history_sequences, name) { with_the_same_curves(GROUP_OF_THREE("fmul 0.6; "), GROUP_OF_THREE(""), TRUE, __VA_ARGS__); }
SPCC_AGAIN(spcc_mono_with_new_entries_in_the_database, WITH_MONO, "AMZ", "", TRUE, NO_CAST)
SPCC_AGAIN(spcc_osc_with_new_entries_in_the_database, WITH_OSC, "AMZ", "", TRUE, NO_CAST)
SPCC_AGAIN(spcc_mono_with_the_database_not_read_yet, WITH_MONO, "MZ", "", FALSE, NO_CAST)
SPCC_AGAIN(spcc_osc_of_an_opened_document, WITH_OSC, "AMZ", "", FALSE, "save_and_open; " NO_CAST)
SPCC_GROUP(spcc_of_a_group_with_new_entries_in_the_database, "AMZ", "", TRUE, "flis_hist_delete #arith.fmul")
SPCC_GROUP(spcc_of_a_group_with_the_database_not_read_yet, "MZ", "", FALSE, "flis_hist_delete #arith.fmul")
SPCC_AGAIN(control_spcc_with_the_same_database, WITH_MONO, "MZ", "", TRUE, NO_CAST)
/* what the mode does not use may be missing */
SPCC_AGAIN(control_spcc_mono_without_the_entries_of_osc, WITH_MONO, "MZ", "Mcamera Zcamera Moscfilter Zoscfilter Mlowpass Zlowpass", TRUE, NO_CAST)
SPCC_AGAIN(control_spcc_narrow_band_without_the_filters, WITH_NARROW, "MZ", "Mred Zred Mgreen Zgreen Mblue Zblue", TRUE, NO_CAST)
SPCC_AGAIN(control_pcc_without_a_database, "pcc -catalog=gaia -limitmag=12; ", "", "", FALSE, NO_CAST)

/* The deleted step did not change the image, so the recorded factors give the same image as before */
static void applied_as_recorded(const char *step, gboolean group, const char *firsts, const char *missing) {
	const char *start = group ? GROUP_OF_THREE("fmul 1; ") : ALONE "ccm 1 0 0 0 1 0 0 0 1; ";
	prepare_spectra();
	gchar *lines = g_strconcat(start, step, NULL), **names = g_strsplit(missing, " ", -1);
	calibrate(lines, group);
	struct seen wanted = look();
	for (int i = 0; names[i]; i++) {
		if (i) {
			DO("close");
			database("MZ", "", TRUE);
			calibrate(lines, group);
		}
		database(firsts, names[i], TRUE);
		run(group ? "flis_hist_delete #arith.fmul" : NO_CAST);
		cr_expect(strstr(said->str, names[i]), "%s is missing, and nothing says so: %s", names[i], said->str);
		same_factors(&wanted, names[i]);
	}
	g_free(lines);
	g_strfreev(names);
	forget(&wanted);
	remove_spectra();
}
Test(history_sequences, spcc_mono_with_an_entry_missing) { applied_as_recorded(WITH_MONO, FALSE, "MZ", "Msensor Mred Mgreen Mblue Mwhite"); }
Test(history_sequences, spcc_osc_with_an_entry_missing) { applied_as_recorded(WITH_OSC, FALSE, "MZ", "Mcamera Moscfilter Mlowpass Mwhite"); }
Test(history_sequences, spcc_of_a_group_with_an_entry_missing) { applied_as_recorded("", TRUE, "MZ", "Msensor Mwhite"); }
Test(history_sequences, spcc_without_a_database) { applied_as_recorded(WITH_MONO, FALSE, "", "Msensor"); }
