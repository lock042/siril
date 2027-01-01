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
 * What a script does with a command, from a file or in Python, has the same
 * result as the command typed by the user.  The scripts are made here, Python
 * is not started.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "algos/photometric_cc.h"
#include "algos/siril_wcs.h"
#include "core/masks.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/pixel_hash.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/processing.h"
#include "core/siril_app_dirs.h"
#include "filters/banding.h"
#include "io/siril_catalogues.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"
#include "tests/command_session.h"
#include "tests/session_state.h"
#include "tests/w3c_blend.h"

#include <fcntl.h>
#include <lcms2.h>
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

/* One star, in each channel two pixels further to the right and to the top */
static void write_star(const char *name) {
	const int w = 60, h = 44;
	long naxes[3] = { w, h, 3 };
	fitsfile *f;
	int status = 0;
	float *p = g_new(float, w * h * 3);
	for (int i = 0; i < w * h * 3; i++) {
		const int c = i / (w * h), x = i % w - 29 - 2 * c, y = i / w % h - 21 - 2 * c;
		p[i] = 0.1f + 0.001f * (i * 7 % 5) + 0.6f * expf(-(x * x + y * y) / 8.f);
	}
	fits_create_file(&f, name, &status);
	fits_create_img(f, FLOAT_IMG, 3, naxes, &status);
	fits_write_img(f, TFLOAT, 1, w * h * 3, p, &status);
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
	write_star("star.fit");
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

/* "op: id parameters": an operation that only a window starts */
static int run_operation(const char *text) {
	gchar **w = g_strsplit(text, " ", 2);
	const op_descriptor *op = op_descriptor_by_id(w[0]);
	cr_assert(op && op->deserialize && w[1], "setup: no operation: %s", text);
	struct generic_img_args *a = calloc(1, sizeof *a);
	a->fit = gfit;
	a->op = op;
	a->max_threads = com.max_thread;
	a->user = op->deserialize(w[1], op->version);
	cr_assert(a->user, "setup: %s", text);
	a->command = a->command_updates_gfit = TRUE;
	cr_assert(start_in_new_thread(generic_image_worker, a));
	const int r = GPOINTER_TO_INT(waiting_for_thread());
	run_idles();
	g_strfreev(w);
	return r;
}

static gboolean says_failed(void) {	/* a registration says how many images failed, too */
	return strstr(said->str, "failed") && !strstr(said->str, "Total: 0 failed");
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
		wait_for_job();
	} else if (!strcmp(line, "undo_all") || !strcmp(line, "redo_all")) {
		const gboolean undo = line[0] == 'u';
		g_string_truncate(said, 0);
		for (int i = 0; !r && (undo ? undos() : redos()); i++) {
			cr_assert_lt(i, 20, "%s does not end", line);
			r = undo_display_data(undo ? UNDO : REDO);
			wait_for_job();
		}
	} else if (g_str_has_prefix(line, "op: ")) {
		g_string_truncate(said, 0);
		r = run_operation(line + 4);
	} else if (g_str_has_prefix(line, "py: ")) {
		g_string_truncate(said, 0);
		r = run_script(line + 4);
	} else {
		com.script = script;
		r = do_and_wait(line + script);
		com.script = FALSE;
	}
	g_free(line);
	return !r && !says_failed() && !strstr(said->str, "not carried out")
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
	return r || says_failed();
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

/* The merge is taken back: its layers are there again, also with what was done to the canvas since */
#define UNMERGED(name, canvas, ...) \
	SEQ(name, .before = AB "flis_flatten; " canvas, .edit = "flis_hist_delete #document.flatten", .wanted = AB canvas, .end = RIGHT, __VA_ARGS__)
/* the pixels of the merged image were turned, too, and its steps go with it: so either all is turned, or
 * nothing is and the history has no such step */
UNMERGED(unmerged_canvas_turned, "flis_canvas_rotate 90 -layers", .or_wanted = AB)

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
UNMERGED_MASK(unmerged_down_mask_off, "flis_mergedown B", "layer.merge_down", "mask_off; ", "")
UNMERGED_MASK(unmerged_group_mask_on_opened, "flis_mergegroup G", "layer.merge_down", "", "; save_and_open")

/* A merged group has the mode of the group, also after a later step of the merged layer is deleted; and if the
 * merge is taken back, its layers have theirs */
#define GROUPED "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_addlayer c.fit -name=C; flis_addgroup -name=G; " \
	"flis_setgroup B G; flis_setgroup C G; flis_setblend B SCREEN; flis_setblend C SCREEN; flis_setblend G CHROMA; "
SEQ(merged_group_with_a_later_opacity_deleted, .before = GROUPED "flis_mergegroup G; flis_setopacity @2 0.5", .edit = "flis_hist_delete #layer.set_opacity",
	.wanted = GROUPED "flis_mergegroup G", .end = RIGHT)
SEQ(unmerged_group_has_its_modes, .before = GROUPED "flis_mergegroup G", .edit = "flis_hist_delete #layer.merge_down", .wanted = GROUPED, .end = RIGHT)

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

/* what was undone leaves nothing */
#define MOVED "flis_setposition A 5 3; neg; undo; undo; "
SEQ(move_undone_cropped, .before = "load a.fit; flis_promote -name=A; " MOVED "crop 2 2 20 20; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; crop 2 2 20 20; fmul 0.5", .end = RIGHT)

/* ---- undo with steps that have no entry ---------------------------------- */

/* the step of the script needs the mask, whether the image shows it or not */
SEQ(mask_of_a_script_step_undone, .before = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask", .edit = "undo", .after = "fmul 0.95",
	.wanted = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask; drop_mask; fmul 0.95", .if_refused = "fmul 0.95",
	.end = EITHER, .other_history = TRUE)
SEQ(canvas_undone_after_a_script_turned_the_layer,
	.before = "load a.fit; flis_promote -name=A; flis_canvas_resize -w=50 -h=40 -dx=1 -dy=2; !rotate 90 -nocrop", .edit = "undo",
	.wanted = "load a.fit; flis_promote -name=A; !rotate 90 -nocrop", .end = EITHER)
/* the processing mask is turned back with the layer */
SEQ(canvas_turn_of_a_layer_with_a_mask_undone, .before = "load a.fit; flis_promote -name=A; mask_from_lum; flis_canvas_rotate 90 -layers", .edit = "undo",
	.wanted = "load a.fit; flis_promote -name=A; mask_from_lum", .end = RIGHT)
SEQ(mask_step_undone_at_an_insertion_point,
	.before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0; flis_editat #arith.neg; mask_threshold -lo=0.3 -hi=0.6",
	.edit = "undo", .after = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0", .end = RIGHT)

/* the pixels of the insertion point come and go, the image keeps its keywords */
SEQ(insertion_point_used, .before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; fmul 0.5; neg", .end = RIGHT)

/* ---- linked duplicates --------------------------------------------------- */

/* Made at the insertion point, where the source is without its last step */
#define AT_POINT(name, how) \
	SEQ(name, .before = "load a.fit; flis_promote -name=A; fmul 0.75; neg; flis_editat #arith.neg", .edit = "flis_duplicate A -linked", \
		.after = "flis_editat " how "; " AMENDED, \
		.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; flis_duplicate A -linked; flis_active_layer 1; neg", \
		.if_refused = "flis_editat " how "; " AMENDED, .end = EITHER, .other_history = TRUE)
AT_POINT(linked_at_an_insertion_point_done, "done")

/* The number of a mask that is gone is not given to a new layer */
SEQ(new_layer_after_the_mask_of_a_linked_duplicate,
	.before = "load mono.fit; flis_promote -name=A; mask_from_channel -channel=0; flis_duplicate A -linked; undo; save_and_open;"
		"flis_duplicate 1; fmul 0.8", .edit = AMENDED,
	.wanted = "load mono.fit; flis_promote -name=A; flis_duplicate A -linked; flis_duplicate 1; fmul 0.5", .end = RIGHT, .other_history = TRUE)

/* the keywords of the duplicate, here the binning */
SEQ(linked_duplicate_of_a_merged_image, .before = AB "flis_flatten; flis_duplicate @1 -linked; mirrorx", .edit = AMENDED,
	.wanted = AB_CHANGED "flis_flatten; flis_duplicate @1 -linked; mirrorx", .end = RIGHT)

/* ---- compositing steps and layers matched to each other ------------------ */

#define TINTED "load mono.fit; flis_promote -name=A; flis_settint A 1 0.3 0.2; flis_addlayer mono2.fit -name=B; "
SEQ(tint_that_a_match_needs_deleted,
	.before = TINTED "flis_settint B 1 0.3 0.2; flis_settint B 0.8 0.2 0.5; flis_layers_match", .edit = "flis_hist_delete #layer.set_tint:3",
	.end = REFUSED)
#define THREE(tint) TINTED "flis_settint B 0.3 1 0.2; flis_addlayer mono3.fit -name=C; flis_settint C " tint "; flis_layers_match; " \
	"flis_layers_match -subset=1,3"
SEQ(control_tint_of_two_matches_changed, .before = THREE("0.2 0.4 1"), .edit = "flis_amend #layer.set_tint:3 tinted=1;r=0.3;g=0.4;b=1",
	.wanted = THREE("0.3 0.4 1"), .end = RIGHT, .other_history = TRUE)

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

/* ---- undo and redo with scripts and with layers made later ------ */

/* The undo entry of the match has the image from before it, so the crop of the script is undone with it;
 * by hand, two undos give this document */
#define TWO_TINTS TINTED "flis_settint B 0.3 1 0.2; "
#define MATCHED_CROPPED TWO_TINTS "flis_layers_match; !crop 5 6 20 18"
SEQ(match_undone_and_redone_after_a_script_cropped, .before = MATCHED_CROPPED, .edit = "undo", .after = "redo", .wanted = MATCHED_CROPPED,
	.end = RIGHT)

/* Decision 27: a linked duplicate follows undo and redo of its source, so it is what it would be if it
 * had been made without the step; a layer mask is "of the same kind as the pixels".  What cannot be calculated again, a mask
 * from a file or the step of a script, can separate it, with a message */
#define ONE "load a.fit; flis_promote -name=A; "
#define LINK "; flis_duplicate A -linked"
#define LINKED_AFTER(name, start, step) \
	SEQ(name, .before = ONE start step LINK, .edit = "undo", .after = "redo", .wanted = ONE start step LINK, .end = RIGHT, \
		.may_separate = TRUE)
LINKED_AFTER(linked_with_a_layer_mask_crop, "flis_setmask A mono.fit; ", "crop 1 1 20 18")
LINKED_AFTER(linked_canvas_turned, "fmul 0.9; ", "flis_canvas_rotate 90")

/* "undoing the entry takes back exactly one step" (nde_script_scope.h), and undo gives the state before it */
#define SCRIPTED(name, script) \
	SEQ(name, .before = ONE "fmul 0.9; " script, .edit = "undo_all", .after = "redo_all", .wanted = ONE "fmul 0.9; " script, .end = RIGHT, \
		.mask_unnumbered = TRUE)
SCRIPTED(script_makes_a_mask_and_changes_pixels, "py: mask_from_lum, neg")

/* A script that saved an undo state and changed nothing has no step (NDE.rst, "Tier C"), and what the user did
 * after it can be undone and done again */
#define WORKED(script) ONE "fmul 0.9; " script "fmul 0.5; offset 100"
SEQ(work_after_a_script_that_changed_nothing, .before = WORKED("py: save; "), .edit = "undo_all", .after = "redo_all", .wanted = WORKED(""), .end = RIGHT)

/* The step is deleted, so the layer is where it was before */
#define TWO "load a.fit; flis_addlayer b.fit -name=B; "
SEQ(turn_of_a_python_script_deleted, .before = TWO "py: rotate 90", .edit = "flis_hist_delete #python.script", .wanted = TWO, .end = RIGHT)

/* A conversion of the profile does not change what the image looks like, and neither does its undo: each layer has the
 * pixels that show the same colour in the profile of the document.  For a duplicate these are those of its source in
 * sRGB, whether it is linked or not.  Or the undo is refused.  Tolerance: COLOUR */
#define COLOUR 1e-4
#define CONVERTED "icc_assign sRGB; icc_convert_to sRGBlinear; "
#define COLOURS(name, start, layer, wanted_layer, ...) \
	SEQ(name##_conversion_undone_and_redone, .before = start CONVERTED layer, .edit = "undo", .after = "redo", \
		.wanted = start CONVERTED layer, .end = EITHER, .other_history = TRUE, .tolerance = COLOUR, .fixed = TRUE)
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

/* While the insertion point is open the layer has its earlier size, afterwards the one that its layer mask has */
#define TURNED_MASK "load mono.fit; rotate 90; save turned; close; "
#define MERGED(first) TURNED_MASK "load a.fit; flis_addlayer b.fit -name=B; " first "neg; flis_flatten; rotate 90; flis_setmask @1 turned.fit"
SEQ(layer_mask_after_an_insertion, .before = MERGED("") "; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat done", .wanted = MERGED("fmul 0.5; "),
	.end = RIGHT)

/* "The live records describe the current pixels" (NDE.rst): pixels that a script wrote, which have no undo entry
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

/* The decision: as soon as a command of a script that can be repeated has an undo entry, this takes back the whole step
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
#define SCRIPT_STEP(name, script, entries) \
	Test(history_sequences, name) { script_after_a_step(ONE, script, entries); }

/* The history is shown in between, which ends the step of the script for a moment */
SCRIPT_STEP(repeatable_script_shows_then_commands, "declare, write, show, mtf 0 0.3 1, args", 1)
/* without the arguments it is an opaque step, as before */
#define WITH_MASKS ONE "flis_setmask A mono.fit -bitpix=32; mask_from_lum; "
Test(history_sequences, repeatable_script_crops_layer_with_masks) { script_after_a_step(WITH_MASKS, "declare, write, crop 4 6 30 20, write, args", 1); }

/* Cancelling "leaves the image exactly as it was" (nde_replay.h, nde_edit_at_end()), so the layers have the properties
 * again that they had before; what is recorded has to be what is shown.  As after each edit of the history nothing can be undone
 * (NDE.rst).  After "done" the properties stay */
#define LAYERS TWO_TINTS "flis_setopacity A 0.9; flis_setopacity B 0.8; fmul 0.9; neg"
#define PROPERTIES(layer) "flis_settint " layer " -clear; flis_setopacity " layer " 0.4; flis_setblend " layer " screen; flis_setvisible " layer " off"
#define INSERTED(what) LAYERS "; flis_editat #arith.neg; " what
#define INSERTION(name, what, how, ...) SEQ(name, .before = INSERTED(what), .edit = "flis_editat " how, .end = RIGHT, __VA_ARGS__)
INSERTION(properties_and_pixels_after_a_cancelled_insertion, "fmul 0.5; " PROPERTIES("B") "; offset 100", "cancel", .wanted = LAYERS)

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

/* A command of a script file has no undo entry.  The undo of an earlier step may take the tint back together with its step
 * or leave both; what is recorded has to be what is shown ("the live records describe the current
 * pixels", NDE.rst), so a match uses the tint that the history has */
#define MONO "load mono.fit; flis_promote -name=A; "
#define TINT_BY_SCRIPT(name, start, script, ...) \
	SEQ(name, .before = start "fmul 0.8; " script, .edit = "undo", .wanted = start, .or_wanted = start script, .end = RIGHT)
TINT_BY_SCRIPT(tint_changed_by_a_script, MONO "flis_settint A 0.3 1 0.2; ", "!flis_settint A 1 0.5 0.2")

/* A step that moved a layer (its geometry) is changed or deleted after the layer was merged: the merged image is the one of the
 * layer at its place without this step, or with the changed one, and if the merge is then taken back the layer is there.
 * As in "from scratch"; the same without a merge: control_turn_deleted */
#define CROPPED "crop 5 6 20 18; "
#define CROPPED_CHANGED "crop 9 8 20 18; "
#define HALF "flis_setopacity B 0.5; "
#define MERGED_AFTER(name, step, edit_, instead, merge, op) \
	SEQ(name##_merged, .before = TWO HALF step merge, .edit = edit_, .wanted = TWO HALF instead merge, .end = RIGHT, .other_history = TRUE) \
	SEQ(name##_unmerged, .before = TWO HALF step merge "; " edit_, .edit = "flis_hist_delete #" op, .wanted = TWO HALF instead, .end = RIGHT)
#define DOWN "flis_mergedown B", "layer.merge_down"
#define MERGED_AFTER_(...) MERGED_AFTER(__VA_ARGS__)
MERGED_AFTER_(crop_changed_after_merge_down, CROPPED, "flis_amend #geometry.crop x=9|y=8|w=20|h=18", CROPPED_CHANGED, DOWN)

/* The canvas was changed, then a script wrote pixels (a step without an undo entry), then the change of the canvas is undone:
 * the layer is at its earlier place again and stays there when a later step is edited */
#define SMALL ONE "crop 5 6 20 18; "
#define WRITTEN_AFTER(name, start, canvas, script) \
	SEQ(name, .before = start canvas "; " script "; undo; fmul 0.9", .edit = AMENDED, .wanted = start script "; fmul 0.5", .end = RIGHT)
#define WRITES "py: write"
WRITTEN_AFTER(canvas_turned_script_writes, SMALL, "flis_canvas_rotate 90", WRITES)

/* The same with a layer mask, a group, a registration, a duplicate, two merges, and a turn by a script before the deleted step */
#define MASKED TWO "mask_from_channel -channel=0 -layermask=1; " HALF
SEQ(crop_of_a_layer_with_a_mask_deleted_unmerged, .before = MASKED CROPPED "flis_mergedown B; flis_hist_delete #geometry.crop", .edit = "flis_hist_delete #layer.merge_down",
	.wanted = MASKED, .end = RIGHT)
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
#define THEN_C "flis_addlayer c.fit -name=C; flis_setopacity C 0.5; "
SEQ(crop_deleted_after_two_merges_unmerged, .before = TWO HALF CROPPED "flis_flatten; " THEN_C "flis_flatten; flis_hist_delete #geometry.crop",
	.edit = "flis_hist_delete #document.flatten:2", .after = "flis_hist_delete #document.flatten", .wanted = TWO HALF THEN_C, .end = RIGHT, .other_history = TRUE)
/* One undo takes back the whole script, whatever its first command was: pixels, layer mask, place, history.  Redo gives all of
 * it again (NDE.rst: a script is one step).  The commands after the first one mirror or turn
 * the layer, and its layer mask with it */
#define LMASK ONE "flis_setmask A mono.fit -bitpix=32; "
#define SCRIPT_UNDONE(name, start, script) Test(history_sequences, name) { script_after_a_step(start, script, 1); }
SCRIPT_UNDONE(script_stretches_and_mirrors, LMASK, "autostretch, mirrorx")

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

/* the mask is that of the image before the script, also when it is made again */
#define FROM_IMAGE(coeff, mask) ONE "fmul " coeff "; " mask
#define MASK_STAYS(name, mask, show) \
	SEQ(name, .before = FROM_IMAGE("0.8", mask) "; py: declare, write, " show "mtf 0 0.3 1, args; undo", .edit = AMENDED, \
		.wanted = FROM_IMAGE("0.5", mask), .end = RIGHT)
MASK_STAYS(layer_mask_after_the_undo_of_a_shown_script, "mask_from_lum -layermask=1", "show, ")

/* "The live records describe the current pixels" (NDE.rst): a script made the layer RGB, which has no tint, and then mono again.
 * Whatever is calculated later has no tint, either: as if the layer had never had one.  Its steps may differ */
#define TINTED_BY(tint_of_b) "load mono.fit; flis_promote -name=A; fmul 0.5; flis_addlayer mono2.fit -name=B; flis_addlayer mono3.fit -name=C; " \
	"flis_settint A 1 0.3 0.2; flis_settint C 0.2 0.6 1; " tint_of_b "flis_active_layer 2; "
#define ALL_TINTED TINTED_BY("flis_settint B 0.3 1 0.2; ")
#define B_UNTINTED TINTED_BY("")
#define LOSES_TINT "py: write3; py: write1; "
#define DELETED "flis_hist_delete #arith.fmul"
#define TINT_LOST(name, script, work, edit_) \
	SEQ(name, .before = ALL_TINTED script work, .edit = edit_, .wanted = B_UNTINTED script work "; " edit_, .end = RIGHT, .other_history = TRUE)
TINT_LOST(tint_lost_in_a_script_match_opened, LOSES_TINT, "flis_layers_match; save_and_open", DELETED)

/* A linked duplicate has the masks that it was made with.  The undo of an earlier step of its source changes the duplicate, too: then
 * its masks are those of the source, or the duplicate is told to be separate and keeps what it had, or the undo is refused with a
 * message.  A mask is not lost in either case, and after redo each layer has all that it had before.  The last step here is one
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
/* one duplicate is older than the step, its masks come from the image */
MASKS_FOLLOW(both_masks_of_a_linked_duplicate_canvas_turn_undone,
	"mask_from_channel -channel=0 -layermask=1; mask_from_lum -bitdepth=16; save_and_open; " LINKED TURN_ALL LINKED IN_SCRIPT)

/* Steps are inserted into the history of a layer that was merged since, so the merged image shows this layer for the time being.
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
#define AT_MERGED(name, start, command, how) Test(history_sequences, name) { insertion_leaves_the_layers(start, command, "flis_editat " how); }
#define MERGE_PAIR "load a.fit; flis_promote -name=A; fmul 0.8; flis_addlayer b.fit -name=B; neg; flis_setopacity B 0.5; "
#define THIRD MERGE_PAIR "flis_mergedown B; flis_addlayer c.fit -name=C; flis_active_layer @1"
AT_MERGED(insertion_into_a_merged_layer_linked_duplicate, MERGE_PAIR "flis_flatten", "flis_duplicate @1 -linked", "done")
AT_MERGED(insertion_into_a_merged_layer_other_layer_selected, THIRD, "flis_active_layer @2", "cancel")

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

/* A linked duplicate starts from what its source is, also from its plate solution */
#define SOLVED_MERGED "load solved.fit; flis_addlayer b.fit -name=B; flis_flatten; "
#define COPIED "flis_duplicate @1 -linked; "
THERE_AND_BACK(solution_of_a_linked_duplicate_of_a_merged_layer, SOLVED_MERGED "mirrory; " COPIED "!gauss 0.7", SOLVED_MERGED COPIED "!gauss 0.7")

/* A script file resized the layer and changed the canvas after a step.  The undo of this step gives the layer its size again, the
 * change of the canvas stays in the history: the layer is where this puts it */
#define A_ALONE "load a.fit; flis_promote -name=A; "
#define WIDER "!flis_canvas_resize -w=60 -h=50 -dx=1 -dy=2; "
THERE_AND_BACK(place_after_undo_canvas_resized_by_a_script_file, A_ALONE "fmul 0.9; !binxy 2; " WIDER, A_ALONE WIDER)

/* A layer mask is moved from A to B, then @script changes it.  Everything can still be undone, whatever becomes of the entry of the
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

/* A step of a merged layer that is deleted takes its effect on the plate solution of this layer with it */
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

SOLVED_AGAIN(solved_again_then_edited_merged_layer, SOLVED_MERGED "gauss 0.7; neg; " NEW DELETE_GAUSS, "load new.fit")
/* the edit takes away a geometry step from before the new solution.  Mirrored twice, or mirrored where the other is not, is the same */
SOLVED_AGAIN(solved_again_then_mirror_deleted, "load solved.fit; mirrory; " NEW "neg; flis_hist_delete #geometry.mirrory", "load new.fit; mirrory")

/* NEW describes the image as it is at that moment.  In the first cases the step is deleted and
 * done once more at the end, which must give the new solution again: the deletion moved it back exactly */
#define THERE_AGAIN(name, start, step, op) \
	SOLVED_AGAIN(name, start step "; " NEW "neg; flis_hist_delete #" op "; " step, "load new.fit")
THERE_AGAIN(solved_again_layer_opened_crop_deleted, LAYERED, "crop 5 6 20 18; save_and_open", "geometry.crop")
/* linked duplicates */
#define COPY_SOLVED LAYERED "mirrory; " COPIED "flis_active_layer @2; " NEW "flis_active_layer @1; "
SOLVED_AGAIN(solved_again_duplicate_mirror_of_the_source_undone, COPY_SOLVED "undo; flis_active_layer @2", "load new.fit; mirrory")

/* The terms of the distortion move too */
Test(history_sequences, solved_again_with_distortion_mirror_deleted) {
	/* with the inverse terms: wcslib 8.10 refuses a distortion without them */
	static const char *keys[] = { "A_2_0", "A_1_1", "B_0_2", "B_1_1", "AP_2_0", "AP_1_1", "BP_0_2", "BP_1_1" };
	static const char *orders[] = { "A_ORDER", "B_ORDER", "AP_ORDER", "BP_ORDER" };
	fitsfile *f;
	int status = 0, two = 2;
	write_with_row_order("solved.fit", "TOP-DOWN", TRUE);
	write_with_row_order("new.fit", "TOP-DOWN", TRUE);
	fits_open_file(&f, "new.fit", READWRITE, &status);
	fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN-SIP", "", &status);
	fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN-SIP", "", &status);
	for (guint i = 0; i < G_N_ELEMENTS(orders); i++)
		fits_update_key(f, TINT, orders[i], &two, "", &status);
	for (guint i = 0; i < G_N_ELEMENTS(keys); i++) {
		double v = i < 4 ? 1e-4 * (i + 1) : -1e-4 * (i - 3);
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

/* Layers that are registered: the solution of each shows the stars where they are in its pixels, whatever the heights.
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

/* The photometric calibration.  Its catalogue is in the folder of downloads, so nothing is asked for in the network, and the step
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
	cr_assert_eq(GPOINTER_TO_INT(wait_for_job()), 0, "setup: the group is not calibrated: %s", said->str);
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
}
#define CALIBRATED(name, ...) Test(history_sequences, name) { calibrated_again(__VA_ARGS__); }
#define CAST "ccm 1 0 0 0 0.6 0 0 0 1; "
#define NO_CAST "flis_hist_delete #color.ccm"
/* the start has an older, wrong solution, and the present one is that of the mirrored pixels */
CALIBRATED(pcc_of_an_image_solved_again_then_mirrored, "load wrong.fit; " CAST RIGHT_ONE PCC "mirrory", FALSE, NO_CAST,
	"load colours.fit; " RIGHT_ONE PCC "mirrory")
/* the colours that the stars should have depend on the profile of the image */
CALIBRATED(pcc_of_an_image_with_another_profile, "load colours.fit; icc_assign rec2020linear; " CAST RIGHT_ONE PCC "mirrory", FALSE, NO_CAST,
	"load colours.fit; icc_assign rec2020linear; " RIGHT_ONE PCC "mirrory")
#define GROUP_OF_THREE(step) "load red.fit; flis_promote -name=R; " step RIGHT_ONE "flis_addlayer green.fit -name=G; flis_addlayer blue.fit -name=B; " \
	"flis_settint R 1 0 0; flis_settint G 0 1 0; flis_settint B 0 0 1; flis_setblend G screen; flis_setblend B screen; flis_addgroup -name=Q; " \
	"flis_setgroup R Q; flis_setgroup G Q; flis_setgroup B Q"

/* A resampling with equal factors is amended to other ones, or to one that does not take the solution along: the solution shows the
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

/* A script file changes the masks of a linked duplicate or of its source.  After @steps undos and redos each layer has the masks and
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
SCRIPT_MASKS(script_file_moves_the_mask_to_the_duplicate, COPIED_WITH_MASK "!flis_movemask @1 @2", 1)

/* A script file mirrors or turns the layer after a step.  The undo of the step gives back the layer mask with the pixels */
#define MASK_TURNED(name, turn) UNDONE_ONCE(name, ONE FILE_MASK "fmul 0.9; " turn, ONE FILE_MASK)
MASK_TURNED(layer_mask_after_undo_mirrored_by_a_script_file, "!mirrorx")

/* While steps are inserted into the history of A, a step of B is undone, and a script file changed B after it */
#define NOT_INSERTED "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_active_layer @1; fmul 0.8; neg"
#define OTHER_UNDONE "; flis_active_layer @2; gauss 0.7; !fmul 0.85; undo"
SEQ(other_layer_undone_in_an_insertion, .before = NOT_INSERTED "; flis_editat #arith.neg; fmul 0.9" OTHER_UNDONE, .edit = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_active_layer @1; fmul 0.8; fmul 0.9; neg", .end = RIGHT)

/* A layer mask of the size of the image at the insertion point does not fit the layer afterwards */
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
CENTRE(of_the_file_and_cropped, "load centre.fit; crop 3 4 30 20; mirrory" NO_CROP, "load centre.fit; mirrory")

/* ---- SPCC in the history ------------------------------------------- */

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

#define WITH_MONO "spcc -catalog=localgaia -limitmag=12 -monosensor=Msensor -rfilter=Mred -gfilter=Mgreen -bfilter=Mblue -whiteref=Mwhite; "
#define WITH_OSC "spcc -catalog=localgaia -limitmag=12 -oscsensor=Mcamera -oscfilter=Moscfilter -osclpf=Mlowpass -whiteref=Mwhite; "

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
	cr_assert_eq(GPOINTER_TO_INT(wait_for_job()), 0, "setup: the group is not calibrated: %s", said->str);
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
}
#define ALONE "load right.fit; flis_promote -name=A; "
#define SPCC_AGAIN(name, step, ...) Test(history_sequences, name) { with_the_same_curves(ALONE CAST step, ALONE step, FALSE, __VA_ARGS__); }
#define SPCC_GROUP(name, ...) Test(history_sequences, name) { with_the_same_curves(GROUP_OF_THREE("fmul 0.6; "), GROUP_OF_THREE(""), TRUE, __VA_ARGS__); }
SPCC_AGAIN(spcc_osc_of_an_opened_document, WITH_OSC, "AMZ", "", FALSE, "save_and_open; " NO_CAST)
SPCC_GROUP(spcc_of_a_group_with_new_entries_in_the_database, "AMZ", "", TRUE, "flis_hist_delete #arith.fmul")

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
}
Test(history_sequences, spcc_mono_with_an_entry_missing) { applied_as_recorded(WITH_MONO, FALSE, "MZ", "Mred Mwhite"); }

/* ---- the active layer --------------------------------------------------- */

/* Layers are moved and removed: the operation still works on the active one, and is recorded for it */
SEQ(active_layer_moved_and_another_removed,
	.before = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; flis_addlayer c.fit -name=C; flis_active_layer B; "
		"flis_movelayer B -top; flis_removelayer A; fmul 0.8", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; fmul 0.5; flis_addlayer c.fit -name=C; "
		"flis_movelayer B -top; flis_active_layer B; flis_removelayer A", .end = RIGHT, .other_history = TRUE)

/* ---- the modes of the W3C ------------------------------------------------ */

/* Far from grey, no channel at 0 */
static float vivid(int image, int c, int i) {
	const guint32 v = (guint32)(i * 7919 + image * 104729 + 1) * 2654435761u;
	const int k = (c + (v >> 29)) % 3;
	return 0.05f + 0.3f * k + 0.25f * ((v >> (4 + 5 * k)) & 255) / 255.f;
}

static void expect_mode(flis_blend_mode_t mode, float factor, const char *when) {
	const int n = SW * SH;
	double worst = 0.;
	cr_assert(gfit->type == DATA_FLOAT && gfit->naxes[2] == 3 && gfit->rx * gfit->ry == n);
	for (int i = 0; i < n; i++) {
		float top[3], base[3], want[3];
		for (int c = 0; c < 3; c++) {
			top[c] = vivid(1, c, i) * factor;
			base[c] = vivid(0, c, i);
		}
		w3c_blend(mode, 0.7, top, base, want);
		for (int c = 0; c < 3; c++)
			worst = MAX(worst, fabs(want[c] - gfit->fpdata[c][i]));
	}
	cr_expect_leq(worst, 2e-4, "mode %d, %s: up to %g away", mode, when, worst);
}

/* Hue, Saturation, Color and Luminosity are those of the W3C, which the screen shows, in a merge and when the merge is repeated */
Test(history_sequences, merged_with_the_modes_of_the_w3c) {
	static const struct { const char *name; flis_blend_mode_t mode; } modes[] = { { "HUE", FLIS_BLEND_HUE }, { "SATURATION", FLIS_BLEND_SATURATION },
		{ "COLOR", FLIS_BLEND_COLOR }, { "LUMINOSITY", FLIS_BLEND_LUMINOSITY } };
	for (int k = 0; k < 2; k++) {
		fits *f = flis_test_make_rgb_fits(SW, SH, 0.f, 0.f, 0.f);
		for (int c = 0; c < 3; c++)
			for (int i = 0; i < SW * SH; i++)
				f->fpdata[c][i] = vivid(k, c, i);
		cr_assert_eq(savefits(k ? "top.fit" : "base.fit", f), 0);
		clearfits(f);
		free(f);
	}
	for (guint m = 0; m < G_N_ELEMENTS(modes); m++) {
		run("load base.fit; flis_promote -name=A; flis_addlayer top.fit -name=B; fmul 0.9; flis_setopacity B 0.7");
		DO("flis_setblend B %s", modes[m].name);
		run(m % 2 ? "flis_mergedown B" : "flis_flatten");
		expect_mode(modes[m].mode, 0.9f, "merged");
		run("flis_amend #arith.fmul coeff=0.6");
		expect_mode(modes[m].mode, 0.6f, "an earlier step changed");
		run("close");
	}
}

/* ---- the files of steps -------------------------------------------------- */

/* The document in @folder is opened with another working folder and an earlier step is changed: the image is @want */
static void edit_finds_its_file(const char *folder, const float *want, size_t n) {
	DO("cd \"%s\"", session_dir);
	DO("load %s/doc.fit", folder);
	run(AMENDED);
	size_t m;
	float *is = pixels_now(&m);
	cr_assert_eq(m, n);
	const double by = largest_difference(is, want, n);
	cr_expect_lt(by, 2e-5, "%s: wrong by %g", folder, by);
	g_free(is);
	DO("close");
}

/* An operand beside the document is found after "save as" into a folder where another file has its name, and after the folder
 * was moved with it; without it the edit is refused, and names it */
Test(history_sequences, operand_of_a_step_in_another_folder) {
	cr_assert_eq(g_mkdir("one", 0700) | g_mkdir("two", 0700), 0);
	write_start_image("one/operand.fit", 2, 3);
	write_start_image("two/operand.fit", 0, 3);
	run("load a.fit; flis_promote -name=A; fmul 0.5; iadd one/operand.fit");
	size_t n;
	float *want = pixels_now(&n);
	run("close; load a.fit; flis_promote -name=A; fmul 0.8; iadd one/operand.fit; save one/doc -flis; save two/doc -flis; close");
	edit_finds_its_file("two", want, n);
	cr_assert_eq(g_rename("one", "moved"), 0);
	edit_finds_its_file("moved", want, n);
	g_free(want);

	cr_assert_eq(g_unlink("moved/operand.fit"), 0);
	run("load moved/doc.fit");
	gchar *all = everything();
	cr_expect_not(carry_out(AMENDED), "carried out without the operand");
	cr_expect(strstr(said->str, "operand.fit"), "the file is not named: %s", said->str);
	gchar *now = everything();
	cr_expect_str_eq(now, all);
	g_free(all);
	g_free(now);
}

/* A conversion to the profile of a file holds the profile: it can be repeated when the file is gone */
Test(history_sequences, profile_of_a_conversion_without_its_file) {
	const cmsCIExyY white = { 0.3457, 0.3585, 1. };
	const cmsCIExyYTRIPLE colours = { { 0.70, 0.29, 1. }, { 0.20, 0.72, 1. }, { 0.14, 0.05, 1. } };
	cmsToneCurve *g = cmsBuildGamma(NULL, 1.8), *curves[3] = { g, g, g };
	cmsHPROFILE p = cmsCreateRGBProfile(&white, &colours, curves);
	cr_assert(cmsSaveProfileToFile(p, "paper.icc"));
	cmsCloseProfile(p);
	cmsFreeToneCurve(g);
	run("load a.fit; icc_assign srgb; fmul 0.5; icc_convert_to paper.icc");
	size_t n, m;
	float *want = pixels_now(&n);
	run("close; load a.fit; icc_assign srgb; fmul 0.8; icc_convert_to paper.icc");
	save_and_open();
	cr_assert_eq(g_unlink("paper.icc"), 0);
	run(AMENDED);
	float *is = pixels_now(&m);
	cr_assert_eq(m, n);
	const double by = largest_difference(is, want, n);
	cr_expect_lt(by, 1e-5, "wrong by %g", by);
	g_free(want);
	g_free(is);
}

/* ---- a script and the History window -------------------------------------- */

static gpointer shows_the_history(gpointer p) {
	(void)p;
	nde_script_step_close();
	return NULL;
}

/* The script sets a mask under the lock of the image, for which the window waits: neither waits for ever */
Test(history_sequences, mask_of_a_script_while_the_history_is_shown, .timeout = 10) {
	run("load a.fit; flis_promote -name=A");
	script_starts();
	cr_assert_eq(script_asks(CMD_CLAIM_THREAD, NULL), 0);
	processing_mark_python_comm_thread_of(&script);
	cr_assert(nde_script_step_begin(nde_capture_target_item(), TRUE));
	g_rw_lock_writer_lock(&gfit->rwlock);
	GThread *window = g_thread_new("window", shows_the_history, NULL);
	g_usleep(100000);
	nde_script_step_note_mask();
	g_rw_lock_writer_unlock(&gfit->rwlock);
	g_thread_join(window);
	processing_mark_python_comm_thread_of(NULL);
	cr_assert_eq(script_asks(CMD_RELEASE_THREAD, NULL), 0);
	nde_script_end(&script);
	run_idles();
	close(script.client_fd);
	close(script_end);
	step_of("python.script", 0, 1);
}

/* ---- operations that measure the image ----------------------------------- */
/* A step before them is changed: they give what they give when they are done on the changed image */
#define MEASURED(name, step) \
	SEQ(name, .before = ONE CAST "fmul 0.9; " step, .edit = AMENDED, .wanted = ONE CAST "fmul 0.5; " step, .end = RIGHT, \
		.other_history = TRUE)	/* the step has the values of the first time, too */
MEASURED(white_reference_measured_again, "op: color.calibration kw0=0|bg0=0|kw1=0|bg1=0|kw2=0|bg2=0|auto_replay=1|manual=0|"
	"white_x=30|white_y=10|white_w=10|white_h=10|bkg_x=2|bkg_y=2|bkg_w=8|bkg_h=8|low=0|high=1")
MEASURED(automatic_stretch_measured_again, "autostretch")
MEASURED(automatic_ghs_stretch_measured_again, "autoghs -linked 0 1")

/* The channels are 2 pixels apart; the user has selected something else when the history is edited */
SEQ(channels_aligned_on_the_star_of_the_step,
	.before = "load star.fit; flis_promote -name=A; fmul 0.9; boxselect 20 12 21 21; rgbalign -psf; boxselect 1 1 10 10", .edit = AMENDED,
	.wanted = "load star.fit; flis_promote -name=A; fmul 0.5; boxselect 20 12 21 21; rgbalign -psf; boxselect 1 1 10 10", .end = RIGHT)

/* "each step installs the mask it needs" */
SEQ(crop_inserted_before_a_step_without_the_mask,
	.before = "load a.fit; neg; mask_from_lum; fmul 0.9 -mask; flis_editat #arith.neg; crop 4 6 30 20", .edit = "flis_editat done",
	.after = "flis_promote -name=A", .wanted = "load a.fit; crop 4 6 30 20; neg; mask_from_lum; fmul 0.9 -mask; flis_promote -name=A", .end = RIGHT)

/* ---- the size, the place and the masks of an image that was changed before --- */
/* "each turns the whole image" */
SEQ(rotation_after_an_amended_crop, .before = ONE "crop 4 6 24 18; rotate 10", .edit = "flis_amend #geometry.crop x=2|y=3|w=36|h=26",
	.wanted = ONE "crop 2 3 36 26; rotate 10", .end = RIGHT, .other_history = TRUE)
/* the mask is mirrored with the image */
SEQ(step_of_a_mask_deleted_before_a_mirror, .before = "load a.fit; mask_from_lum; mask_invert; mirrorx; fmul 0.8 -mask", .edit = "flis_hist_delete #mask.invert",
	.after = "flis_promote -name=A", .wanted = "load a.fit; mask_from_lum; mirrorx; fmul 0.8 -mask; flis_promote -name=A", .end = RIGHT)
SEQ(step_of_a_mask_from_a_file_amended, .before = ONE "mask_from_lum -filename=mono.fit; mask_blur -r=2; fmul 0.8 -mask", .edit = "flis_amend #mask.blur radius=5",
	.wanted = ONE "mask_from_lum -filename=mono.fit; mask_blur -r=5; fmul 0.8 -mask", .end = RIGHT)
#define LARGER_CANVAS "flis_canvas_resize -w=60 -h=50 -dx=3 -dy=2; "
SEQ(crop_amended_after_the_canvas_grew_and_a_merge, .before = TWO "crop 4 6 24 18; " LARGER_CANVAS "flis_flatten",
	.edit = "flis_amend #geometry.crop x=2|y=3|w=36|h=26", .wanted = TWO "crop 2 3 36 26; " LARGER_CANVAS "flis_flatten", .end = RIGHT,
	.other_history = TRUE)
/* the pixels are as large as before again */
SEQ(binning_deleted, .before = ONE "binxy 2; neg", .edit = "flis_hist_delete #geometry.binning", .wanted = ONE "neg", .end = RIGHT)
SEQ(linked_duplicate_when_a_crop_is_undone, .before = ONE "crop 2 3 20 18" LINK, .edit = "undo", .wanted = ONE LINK, .end = RIGHT, .may_separate = TRUE)

/* ---- a plain image with steps that becomes a layer ------------------------- */
SEQ(step_undone_after_the_image_became_a_layer_below_another, .before = "load a.fit; fmul 0.9; flis_addlayer b.fit -name=B", .edit = "undo", .wanted = TWO, .end = RIGHT)
/* the older state has the values 0 to 255 */
#define OF_8_BITS "load a.fit; savebmp picture; close; set16bits; load picture.bmp; "
SEQ(step_undone_after_an_image_of_8_bits_became_a_layer, .before = OF_8_BITS "mirrorx; flis_promote -name=A", .edit = "undo",
	.wanted = OF_8_BITS "flis_promote -name=A", .end = RIGHT, .other_history = TRUE)
Test(history_sequences, image_of_8_bits_changed_to_32) {
	run(OF_8_BITS);
	const WORD first = gfit->data[0];
	cr_assert(gfit->type == DATA_USHORT && first > 0 && first <= 255);
	cr_assert(carry_out("op: arith.precision bits=32"));
	cr_assert_eq(gfit->type, DATA_FLOAT);
	cr_expect_float_eq(gfit->fdata[0], first / 255.f, 1e-5, "%g instead of %g", gfit->fdata[0], first / 255.f);
}
SEQ(mask_of_an_image_that_became_a_layer, .before = "load a.fit; fmul 0.9; mask_from_lum; fmul 0.8 -mask; flis_promote -name=A", .edit = AMENDED,
	.wanted = "load a.fit; fmul 0.5; mask_from_lum; fmul 0.8 -mask; flis_promote -name=A", .end = RIGHT)

/* while a step is inserted the image shows an earlier state, which must not become the layer */
Test(history_sequences, image_does_not_become_a_layer_during_an_insertion) {
	run("load a.fit; fmul 0.8; neg");
	guint64 was = 0, is = 0;
	fits_pixel_hash(gfit, &was);
	run("flis_editat #arith.neg");
	cr_expect_not(carry_out("flis_promote -name=A") && is_current_image_flis());
	run("flis_editat cancel");
	fits_pixel_hash(gfit, &is);
	cr_expect(is == was, "the image has not got its pixels back");
}

/* ---- files of a layered document -------------------------------------------- */
/* A file in another profile: its colours are those of b.fit, which are taken for sRGB */
SEQ(added_file_with_another_profile,
	.before = "load b.fit; icc_assign sRGB; icc_convert_to sRGBlinear; save linear -fits; close; " ONE "icc_assign sRGB", .edit = "flis_addlayer linear.fit -name=B",
	.wanted = ONE "icc_assign sRGB; flis_addlayer b.fit -name=B", .end = RIGHT, .other_history = TRUE, .tolerance = 1e-4)
/* with one layer and no mask only the history and the settings of the layer would be lost */
Test(history_sequences, save_without_an_option_keeps_the_history) {
	run(ONE "fmul 0.5; flis_setopacity A 0.5; save doc; close; load doc.fit");
	cr_expect(is_current_image_flis() && nde_history_live_count());
}

/* ---- what a script file changed after a step -------------------------------- */
#define GREY "load mono.fit; flis_promote -name=A; "
#define SCRIPT_TINT "!flis_settint A 1 0.5 0.2"
SEQ(tint_set_by_a_script_undone, .before = GREY "fmul 0.8; " SCRIPT_TINT, .edit = "undo", .wanted = GREY, .or_wanted = GREY SCRIPT_TINT, .end = RIGHT)
/* a layer that came after a conversion: as_srgb.fit has its colours calculated for sRGB */
SEQ(added_layer_when_a_conversion_is_undone, .before = ONE "icc_assign sRGB; icc_convert_to sRGBlinear; flis_addlayer b.fit -name=B", .edit = "undo",
	.wanted = ONE "icc_assign sRGB; flis_addlayer as_srgb.fit -name=B", .end = EITHER, .other_history = TRUE, .tolerance = 1e-4)
/* Values above 1: what is shown after the match is what the history gives */
#define BRIGHT TINTED "flis_addlayer mono3.fit -name=C; flis_settint C 0.2 0.4 1; flis_settint B 0.8 0.2 0.5; flis_layers_match; " \
	"flis_active_layer B; flis_layers_match -subset=2,1; resample 1.3; "
SEQ(match_of_bright_layers, .before = BRIGHT, .edit = "flis_layers_match", .wanted = BRIGHT "flis_layers_match", .end = RIGHT)

/* The layer gets back the solution that it had at the merge, not that of its file */
SOLVED_AGAIN(solved_again_merged_and_unmerged, LAYERED "gauss 0.7; " NEW "flis_addlayer b.fit -name=B; flis_flatten; flis_hist_delete #document.flatten", "load new.fit")

/* ---- a registration ------------------------------------------------------- */
/* 160 x 120 pixels of a field with 60 stars, from the pixel (dx,dy) of it on */
static void write_field(const char *name, int dx, int dy) {
	const int w = 160, h = 120;
	long naxes[2] = { w, h };
	fitsfile *f;
	int status = 0;
	float *p = g_new(float, w * h);
	for (int i = 0; i < w * h; i++)
		p[i] = 0.1f;
	for (int k = 0; k < 60; k++) {
		const int x = k * 73 % 167 - dx, y = k * 41 % 127 - dy;
		for (int j = MAX(y - 4, 0); j <= MIN(y + 4, h - 1); j++)
			for (int i = MAX(x - 4, 0); i <= MIN(x + 4, w - 1); i++)
				p[j * w + i] += (0.1f + 0.005f * k) * expf(-((i - x) * (i - x) + (j - y) * (j - y)) / 3.f);
	}
	fits_create_file(&f, name, &status);
	fits_create_img(f, FLOAT_IMG, 2, naxes, &status);
	fits_write_img(f, TFLOAT, 1, w * h, p, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s", name);
	g_free(p);
}

/* The crop puts the layer at another place, so the selected area of the canvas is elsewhere in it */
Test(history_sequences, registration_after_an_amended_crop) {
#define FIELDS "load field1.fit; flis_addlayer field2.fit -name=B; "
#define ON_AN_AREA "boxselect 60 40 64 64; flis_register_layers -method=dft -ref=@1"
	static const struct sequence q = { .before = FIELDS "crop 50 30 100 90; " ON_AN_AREA, .edit = "flis_amend #geometry.crop x=5|y=8|w=150|h=108",
		.wanted = FIELDS "crop 5 8 150 108; " ON_AN_AREA, .end = RIGHT, .other_history = TRUE };
	write_field("field1.fit", 0, 0);
	write_field("field2.fit", 5, 3);
	check(&q);
}

/* Another program has changed the pixels in the file: an edit of the history would take that back */
Test(history_sequences, edit_after_another_program_changed_the_file) {
	run(ONE "fmul 0.9; neg; save doc -flis; close");
	fitsfile *f;
	int status = 0;
	float value = 0.77f;
	fits_open_file(&f, "doc.fit", READWRITE, &status);
	for (int hdu = 2; !status; hdu++) {
		char type[FLEN_VALUE] = "";
		int none = 0;
		fits_movabs_hdu(f, hdu, NULL, &status);
		if (!fits_read_key(f, TSTRING, "FLIS_TYPE", type, NULL, &none) && !strcmp(type, "LAYER"))
			break;
	}
	fits_write_img(f, TFLOAT, 100, 1, &value, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup");
	run("load doc.fit");
	gchar *all = everything();
	cr_expect_not(carry_out(AMENDED), "the edit was carried out");
	gchar *now = everything();
	cr_expect_str_eq(now, all, "the document has changed");
	g_free(now);
	g_free(all);
}

static nde_record *last_step(void) {
	GPtrArray *all = com.uniq->nde_history->records;
	return g_ptr_array_index(all, all->len - 1);
}

/* A step recorded with an older format of the parameters: a dialog writes the
 * present format, the typed text has the recorded one.  Version 1 of banding
 * has 1/k as sigma. */
Test(history_sequences, step_in_an_older_format_amended) {
#define BANDING "sigma=%s;amount=2;protect_highlights=1;applyRotation=0"
	run(ONE "fixbanding 2 1");
	struct seen wanted = look();
	run("close; " ONE "fixbanding 2 4");
	struct seen other = look();
	cr_assert_gt(largest_difference(wanted.pix[0], other.pix[0], wanted.len[0]), 10 * tolerance, "setup: sigma changes nothing");
	nde_record *rec = last_step();
	cr_assert_str_eq(rec->op_id, "filters.banding");
	const gint64 id = rec->record_id;
	g_free(rec->params);
	rec->params = g_strdup_printf(BANDING, "0.25");
	rec->op_version = 1;
	expect_replay("the old step");

	DO("flis_amend %" G_GINT64_FORMAT " " BANDING, id, "0.5");
	cr_expect_eq(last_step()->op_version, 1, "typed values: now version %d", last_step()->op_version);
	expect_replay("typed values");

	struct banding_data d = { .sigma = 1., .amount = 2., .protect_highlights = TRUE };
	gchar *params = op_desc_banding.serialize(&d);
	cr_assert(nde_amend_preview_start(id, NULL, NULL));
	while (processing_is_reserved_for_replay())
		g_usleep(300);
	run_idles();
	cr_assert(nde_amend_preview_active(), "setup: %s", said->str);
	cr_assert(nde_amend_preview_end(TRUE, params));
	while (processing_is_reserved_for_replay())
		g_usleep(300);
	run_idles();
	g_free(params);
	cr_expect_eq(last_step()->op_version, op_desc_banding.version, "the dialog: version %d", last_step()->op_version);
	struct seen now = look();
	const double by = largest_difference(now.pix[0], wanted.pix[0], wanted.len[0]);
	cr_expect_lt(by, tolerance, "the dialog: wrong by %g", by);
	expect_replay("the dialog");
	forget(&now);
	forget(&other);
	forget(&wanted);
}

static int inverts_again(void) {	/* what "write" did, in place of starting Python */
	for (size_t i = 0; i < gfit->naxes[0] * gfit->naxes[1] * gfit->naxes[2]; i++)
		gfit->fdata[i] = 1.f - gfit->fdata[i];
	return 0;
}

static int fails(void) {
	return 1;
}

/* How far is the image, divided by @factor, from the stored result of the script step? */
static double away_from_result(gint64 id, float factor) {
	nde_state *stored = nde_checkpoint_output_get(id);
	cr_assert(stored && stored->pix, "the script step has no stored result");
	double worst = 0.;
	for (size_t i = 0; i < gfit->naxes[0] * gfit->naxes[1] * gfit->naxes[2]; i++)
		worst = MAX(worst, fabs(gfit->fdata[i] / factor - stored->pix->fdata[i]));
	nde_state_free(stored);
	return worst;
}

/* An edit before a script step that can be repeated also changes the stored result of this step, from
 * which the later steps are calculated when the script cannot be run */
static void edit_before_script(const char *edit) {
	run(ONE "fmul 0.8; neg; py: declare, write, args; fmul 0.9");
	const gint64 id = step_of("python.script", 0, 1);
	cr_assert_lt(away_from_result(id, 0.9f), tolerance, "setup");

	nde_replay_set_script_runner_for_tests(fails);
	cr_expect_not(carry_out(AMENDED), "done although the script failed");
	cr_expect_lt(away_from_result(id, 0.9f), tolerance, "the failed edit changed the stored result");

	nde_replay_set_script_runner_for_tests(inverts_again);
	struct seen was = look();
	run(edit);
	struct seen edited = look();
	cr_expect_gt(largest_difference(was.pix[0], edited.pix[0], was.len[0]), 0.01, "setup: the edit changes nothing");
	double by = away_from_result(id, 0.9f);
	cr_expect_lt(by, tolerance, "the stored result is wrong by %g", by);
	nde_replay_set_script_runner_for_tests(NULL);

	save_and_open();
	g_unlink("tool.py");
	const gint64 last = nde_history_last_record_for_item(flis_active_layer()->item_id);
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.6", last);
	for (size_t i = 0; i < edited.len[0]; i++)
		edited.pix[0][i] *= 0.6f / 0.9f;
	struct seen now = look();
	by = largest_difference(now.pix[0], edited.pix[0], now.len[0]);
	cr_expect_lt(by, tolerance, "without the script, the image is wrong by %g", by);
	forget(&now);
	forget(&edited);
	forget(&was);
}
Test(history_sequences, amended_before_script) { edit_before_script(AMENDED); }
Test(history_sequences, deleted_before_script) { edit_before_script("flis_hist_delete #arith.fmul"); }
Test(history_sequences, moved_before_script) { edit_before_script("flis_hist_move #arith.neg -before=#arith.fmul"); }
Test(history_sequences, inserted_before_script) { edit_before_script("flis_editat #arith.neg; fmul 0.7; flis_editat done"); }
