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
 * test_script_pixels — new pixels from a Python script when there is no memory,
 * and the statistics that a script asks for.
 *
 * set_image_pixeldata(): a request that is answered with an error has not
 * happened (as test_opencv_failure asks of transforms): pixels, size, type,
 * statistics, masks, layers, history, undo and redo are what they were, and the
 * same request works when there is memory again.  If only the list of the
 * statistics cannot be allocated, Siril may refuse, or do without: then the new
 * image is complete and its statistics can be computed.
 *
 * get_image_stats(): "Request image statistics from Siril" and None if there
 * are none; values belong to the pixels of now.  Not tested: another thread
 * replacing the statistics at the moment when they are read.
 *
 * The allocations are made to fail by functions of this program that are used
 * instead of those of glibc, for one size and one thread.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include <errno.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/socket.h>
#include <unistd.h>
#include "algos/statistics.h"
#include "core/nde/nde_script_scope.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

/* ---- allocations that fail ----------------------------------------------- */

static __thread size_t fail_size, fail_count, fail_each;	/* total; only calloc of so many, 0: any function */
#ifdef __GLIBC__
#define CAN_FAIL 1
extern void *__libc_malloc(size_t), *__libc_calloc(size_t, size_t), *__libc_realloc(void *, size_t);
static gboolean fails(size_t size) {
	if (!fail_size || size != fail_size)
		return FALSE;
	fail_count++;
	errno = ENOMEM;
	return TRUE;
}
void *malloc(size_t size) { return !fail_each && fails(size) ? NULL : __libc_malloc(size); }
void *realloc(void *p, size_t size) { return !fail_each && fails(size) ? NULL : __libc_realloc(p, size); }
void *calloc(size_t n, size_t each) {
	return (!fail_each || fail_each == each) && fails(n * each) ? NULL : __libc_calloc(n, each);
}
#else
#define CAN_FAIL 0
#endif

/* ---- a script ------------------------------------------------------------ */

static Connection conn;
static int script_fd;
static char answer[4096];
static uint32_t answer_length;

static void setup(void) {
	session_begin(FALSE);
	int fd[2];
	cr_assert_eq(socketpair(AF_UNIX, SOCK_STREAM, 0, fd), 0);
	conn.client_fd = fd[0];
	script_fd = fd[1];
	fcntl(script_fd, F_SETFL, O_NONBLOCK);
	g_mutex_init(&conn.g_shm_mutex);
	conn.g_shm_initialized = TRUE;
	conn.thread_claimed = TRUE;
	write_start_image("mono.fit", 0, 1);
	write_start_image("colour.fit", 1, 3);
	write_start_image("a.fit", 2, 3);
}
TestSuite(script_pixels, .init = setup, .fini = session_end, .timeout = 60);

/* The status of the answer; the rest of it is in answer[] */
static int request(uint8_t command, const void *payload, uint32_t length) {
	char buffer[4096];
	CommandHeader header = { .command = command, .length = GUINT32_TO_BE(length) };
	memcpy(buffer, &header, sizeof(header));
	memcpy(buffer + sizeof(header), payload, length);
	process_connection(&conn, buffer, sizeof(header) + length);
	const ssize_t n = read(script_fd, answer, sizeof(answer) - 1);
	fail_size = 0;
	cr_assert_geq(n, (ssize_t)sizeof(ResponseHeader), "no answer");
	answer[n] = '\0';
	const ResponseHeader *r = (const ResponseHeader *)answer;
	answer_length = GUINT32_FROM_BE(r->length);
	cr_assert_eq((size_t)n, sizeof(ResponseHeader) + answer_length, "%zd bytes are not one complete answer", n);
	return r->status;
}

static double new_value(int i) { return (i % 1009) / 2018. + .2; }

/* As set_image_pixeldata(); @fail: total size of what cannot be allocated */
static int set_pixels(int w, int h, int channels, gboolean is_float, size_t fail, size_t each) {
	const size_t n = (size_t)w * h * channels, bytes = n * (is_float ? sizeof(float) : sizeof(WORD));
	incoming_image_info_t info = { .width = GUINT32_TO_BE(w), .height = GUINT32_TO_BE(h), .channels = GUINT32_TO_BE(channels),
		.data_type = GUINT32_TO_BE(is_float), .size = GUINT64_TO_BE(bytes) };
	g_snprintf(info.shm_name, sizeof(info.shm_name), "/siril-test-%d", (int)getpid());
	const int fd = shm_open(info.shm_name, O_RDWR | O_CREAT | O_EXCL, 0600);
	cr_assert(fd >= 0 && !ftruncate(fd, bytes), "setup: shared memory");
	void *p = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
	cr_assert_neq(p, MAP_FAILED);
	for (size_t i = 0; i < n; i++) {
		if (is_float)
			((float *)p)[i] = new_value(i);
		else
			((WORD *)p)[i] = (WORD)(new_value(i) * USHRT_MAX_DOUBLE + .5);
	}
	munmap(p, bytes);
	close(fd);
	fail_count = 0;
	fail_each = each;
	fail_size = fail;
	const int status = request(CMD_SET_PIXELDATA, &info, sizeof(info));
	fail_size = 0;
	shm_unlink(info.shm_name);
	nde_script_step_close();
	return status;
}

static void expect_new_image(int w, int h, int channels, gboolean is_float) {
	cr_assert_eq(gfit->type, is_float ? DATA_FLOAT : DATA_USHORT);
	cr_assert(gfit->rx == w && gfit->ry == h && gfit->naxes[2] == channels, "%ux%ux%ld", gfit->rx, gfit->ry, gfit->naxes[2]);
	for (int c = 0; c < channels; c++)
		for (int i = 0; i < w * h; i++) {
			const double v = is_float ? gfit->fpdata[c][i] : gfit->pdata[c][i] / USHRT_MAX_DOUBLE;
			cr_assert_float_eq(v, new_value(c * w * h + i), 2e-5, "pixel %d of channel %d", i, c);
		}
}

/* The statistics that the image has, with their values */
static gchar *stats_text(void) {
	GString *s = g_string_new(NULL);
	for (int c = 0; c < gfit->naxes[2]; c++) {
		const imstats *t = gfit->stats ? gfit->stats[c] : NULL;
		if (t)
			g_string_append_printf(s, "channel %d: %ld %ld %.9g %.9g %.9g %.9g %.9g\n", c, t->total, t->ngoodpix, t->mean, t->median, t->sigma, t->min, t->max);
		else
			g_string_append_printf(s, "channel %d: none\n", c);
	}
	return g_string_free(s, FALSE);
}

/* As the parts of Siril do that need them: they are kept with the image */
static void compute_stats(void) {
	for (int c = 0; c < gfit->naxes[2]; c++) {
		imstats *t = statistics(NULL, -1, gfit, c, NULL, STATS_MAIN, SINGLE_THREADED);
		cr_assert_not_null(t);
		free_stats(t);
	}
}

enum { PLAIN, LAYERED };

/* With a mask, statistics, something to undo and something to redo */
static void start(int kind, const char *file) {
	if (kind == PLAIN)
		DO("load %s", file);
	else {
		DO("load a.fit");
		DO("flis_promote -name=A");
		DO("flis_addlayer %s -name=B", file);
	}
	DO("mask_from_lum");
	DO("fmul 0.9");
	DO("fmul 0.8");
	cr_assert_eq(undo_display_data(UNDO), 0);
	compute_stats();
	cr_assert(undos() && redos(), "setup: undo %u, redo %u", undos(), redos());
	cr_assert(gfit->mask, "setup: no mask");
	cr_assert(gfit->stats && gfit->stats[0], "setup: no statistics");
}

static void no_memory(const char *file, int w, int h, int channels, gboolean is_float) {
	if (!CAN_FAIL)
		cr_skip("only with glibc");
	const size_t bytes = (size_t)w * h * channels * (is_float ? sizeof(float) : sizeof(WORD));
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		const char *k = kind ? "layer" : "plain image";
		start(kind, file);
		gchar *before = everything(), *stats = stats_text();
		const data_type type = gfit->type;
		const int bitpix = gfit->bitpix;
		const int status = set_pixels(w, h, channels, is_float, bytes, 0);
		cr_assert_gt(fail_count, 0, "setup: no allocation of %zu bytes", bytes);
		cr_expect_eq(status, STATUS_ERROR, "%s: the script is not told of the error, status %d", k, status);
		cr_assert_eq(gfit->type, type, "%s: the image has now the type %d instead of %d", k, gfit->type, type);
		cr_assert(type == DATA_FLOAT ? gfit->fdata != NULL : gfit->data != NULL, "%s: the image has no pixels any more", k);
		cr_expect_eq(gfit->bitpix, bitpix);
		gchar *after = everything(), *stats_after = stats_text();
		cr_expect(!strcmp(before, after), "%s: something was changed.  Before:\n%safter:\n%s", k, before, after);
		cr_expect(!strcmp(stats, stats_after), "%s: other statistics.  Before:\n%safter:\n%s", k, stats, stats_after);
		cr_expect_eq(set_pixels(w, h, channels, is_float, 0, 0), STATUS_OK, "%s: with memory the request fails: %s", k, answer + sizeof(ResponseHeader));
		expect_new_image(w, h, channels, is_float);
		g_free(before);
		g_free(after);
		g_free(stats);
		g_free(stats_after);
		DO("close");
	}
}
Test(script_pixels, no_memory_same_size) { no_memory("colour.fit", SW, SH, 3, TRUE); }
Test(script_pixels, no_memory_same_size_mono) { no_memory("mono.fit", SW, SH, 1, TRUE); }
Test(script_pixels, no_memory_other_size) { no_memory("colour.fit", SW + 13, SH + 5, 3, TRUE); }
Test(script_pixels, no_memory_to_16_bits) { no_memory("colour.fit", SW + 3, SH, 3, FALSE); }
Test(script_pixels, no_memory_mono_to_colour) { no_memory("mono.fit", SW, SH, 3, TRUE); }

static void expect_statistics(int channel, const char *when);

Test(script_pixels, no_memory_for_the_list_of_statistics) {
	if (!CAN_FAIL)
		cr_skip("only with glibc");
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		start(kind, "mono.fit");
		gchar *before = everything(), *stats = stats_text();
		const int status = set_pixels(SW, SH, 3, TRUE, 3 * sizeof(imstats *), sizeof(imstats *));
		if (status == STATUS_OK) {	/* done without the list, or with another way to make one */
			expect_new_image(SW, SH, 3, TRUE);
			compute_stats();
			for (int c = 0; c < 3; c++)
				expect_statistics(c, "after new pixels");
		} else {
			cr_assert_eq(status, STATUS_ERROR);
			gchar *after = everything(), *stats_after = stats_text();
			cr_expect(!strcmp(before, after), "refused, but something was changed.  Before:\n%safter:\n%s", before, after);
			cr_expect(!strcmp(stats, stats_after), "refused, but other statistics");
			g_free(after);
			g_free(stats_after);
		}
		g_free(before);
		g_free(stats);
		DO("close");
	}
}

Test(script_pixels, control_with_memory) {
	const struct { int w, h, c; gboolean f; } new[] = { { SW, SH, 3, TRUE }, { SW + 13, SH + 5, 3, TRUE }, { SW, SH, 1, TRUE }, { SW, SH, 3, FALSE } };
	for (int kind = PLAIN; kind <= LAYERED; kind++)
		for (int i = 0; i < G_N_ELEMENTS(new); i++) {
			start(kind, "colour.fit");
			cr_expect_eq(set_pixels(new[i].w, new[i].h, new[i].c, new[i].f, 0, 0), STATUS_OK, "%s", answer + sizeof(ResponseHeader));
			expect_new_image(new[i].w, new[i].h, new[i].c, new[i].f);
			DO("close");
		}
}

/* ---- get_image_stats() --------------------------------------------------- */

static int get_stats(int channel) {
	const uint32_t c = GUINT32_TO_BE(channel);
	return request(CMD_GET_IMAGE_STATS, &c, sizeof(c));
}

/* The order of the values: ImageStats.deserialize() of sirilpy */
static double value(int i) {
	guint64 v;
	memcpy(&v, answer + sizeof(ResponseHeader) + 8 * i, 8);
	v = GUINT64_FROM_BE(v);
	double d;
	memcpy(&d, &v, 8);
	return i < 2 ? (double)(gint64)v : d;
}

static int by_value(const void *a, const void *b) { return (*(float *)a > *(float *)b) - (*(float *)a < *(float *)b); }

/* Calculated here from the pixels of now */
static void expect_statistics(int channel, const char *when) {
	const int status = get_stats(channel);
	cr_assert_eq(status, STATUS_OK, "%s: status %d: %s", when, status, answer + sizeof(ResponseHeader));
	cr_assert_eq(answer_length, 14 * 8);
	const int n = gfit->rx * gfit->ry;
	float *p = g_new(float, n);
	double sum = 0., squares = 0.;
	for (int i = 0; i < n; i++) {
		p[i] = gfit->fpdata[channel][i];
		sum += p[i];
	}
	for (int i = 0; i < n; i++)
		squares += (p[i] - sum / n) * (p[i] - sum / n);
	qsort(p, n, sizeof(float), by_value);
	cr_expect_eq(value(0), n, "%s: total %g", when, value(0));
	cr_expect_eq(value(1), n, "%s: good pixels %g", when, value(1));
	cr_expect_float_eq(value(2), sum / n, 1e-5, "%s, channel %d: mean %g, not %g", when, channel, value(2), sum / n);
	cr_expect_float_eq(value(3), (p[n / 2 - 1] + p[n / 2]) / 2., 2e-3, "%s, channel %d: median %g", when, channel, value(3));
	cr_expect_float_eq(value(4), sqrt(squares / (n - 1)), 1e-4, "%s, channel %d: sigma %g, not %g", when, channel, value(4), sqrt(squares / (n - 1)));
	cr_expect_float_eq(value(10), p[0], 1e-6, "%s, channel %d: minimum %g", when, channel, value(10));
	cr_expect_float_eq(value(11), p[n - 1], 1e-6, "%s, channel %d: maximum %g", when, channel, value(11));
	g_free(p);
}

static void open_image(int kind) {
	if (kind == PLAIN)
		DO("load colour.fit");
	else {
		DO("load a.fit");
		DO("flis_promote -name=A");
		DO("flis_addlayer colour.fit -name=B");
	}
}

static void expect_none(int channel, const char *when) {
	const int status = get_stats(channel);
	cr_expect_eq(status, STATUS_NONE, "%s: status %d instead of \"none\"", when, status);
}

Test(script_pixels, control_statistics) {
	com.headless = TRUE;	/* waits for the operation */
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		open_image(kind);
		for (int c = 0; c < 3; c++)
			expect_none(c, "nothing was computed");
		cr_expect(strstr(answer + sizeof(ResponseHeader), "No stats"));
		compute_stats();
		for (int c = 0; c < 3; c++)
			expect_statistics(c, kind ? "layer" : "plain image");
		expect_none(3, "there is no such channel");
		/* those of the pixels from before are never given */
		DO("fmul 0.5");
		if (get_stats(1) != STATUS_NONE)
			expect_statistics(1, "after an operation");
		compute_stats();
		expect_statistics(1, "computed again");
		cr_assert_eq(set_pixels(SW, SH, 3, TRUE, 0, 0), STATUS_OK);
		if (get_stats(1) != STATUS_NONE)
			expect_statistics(1, "after new pixels");
		DO("close");
	}
}

/* "the script can use cmd("stat") to generate them" (siril_pythoncommands.c, at
 * CMD_GET_IMAGE_STATS), and so it was in 1.4 */
Test(script_pixels, statistics_by_the_command) {
	for (int kind = PLAIN; kind <= LAYERED; kind++) {
		open_image(kind);
		DO("stat");
		for (int c = 0; c < 3; c++)
			expect_statistics(c, "after the command stat");
		DO("close");
	}
}

/* An error for the script, and the statistics are still there */
Test(script_pixels, control_no_memory_for_the_answer) {
	if (!CAN_FAIL)
		cr_skip("only with glibc");
	open_image(PLAIN);
	compute_stats();
	fail_each = 0;
	fail_count = 0;
	fail_size = 14 * 8;
	const int status = get_stats(0);
	fail_size = 0;
	cr_assert(status == STATUS_ERROR || (!fail_count && status == STATUS_OK), "status %d", status);
	expect_statistics(0, "with memory again");
}
