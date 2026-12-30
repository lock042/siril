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
 * test_flis_register_colour — registering documents that have colour layers
 * (LAY-29, LAY-05).
 *
 * Source of the expectations: the help of flis_register_layers, "Registers
 * every layer in the loaded FLIS against a chosen reference layer, resampling
 * pixel data and updating canvas offsets so all layers align", with nothing
 * about mono layers; and the places of the stars, which are drawn here.  The
 * cases with mono layers only are controls: they pass before the fix.
 *
 * More, with files, masks, groups and the history: the acceptance driver
 * batch9, parts reg and regdoc.
 */

#include <math.h>

#include <criterion/criterion.h>

#include "algos/statistics.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/processing.h"
#include "io/sequence.h"
#include "registration/flis_register.h"
#include "registration/registration.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

/* Room for one pointer has something else behind it, as with allocators that do
 * not round up: who reads there finds no zeros.  For the tests at the end. */
static gboolean no_spare_room;
#if defined(__GLIBC__) && !defined(__SANITIZE_ADDRESS__)
extern void *__libc_calloc(size_t, size_t);
void *calloc(size_t n, size_t each) {
	if (!no_spare_room || n * each != sizeof(void *))
		return __libc_calloc(n, each);
	guint64 *p = __libc_calloc(5, sizeof(guint64));
	if (p)
		p[1] = p[2] = p[3] = p[4] = 0x4141414141414140;
	return p;
}
#endif

#define W 400
#define H 300
#define N_STARS 45
#define SIGMA 2.0
#define BACK 0.04f

static double star_x[N_STARS], star_y[N_STARS], star_a[N_STARS];
/* brightness of the stars in the channels of a colour layer */
static const float gain[3] = { 0.8f, 1.f, 0.5f };

/* Stars at least 20 pixels from each other.  The first ones are bright and in
 * the middle: KOMBAT sees only pixels above 0.5 of a float image. */
static void make_stars(void) {
	guint32 lcg = 42;
	int n = 0;
	while (n < N_STARS) {
		lcg = lcg * 1103515245u + 12345u;
		double x = n < 4 ? 120. + (lcg >> 8) % 90 : 25. + (lcg >> 8) % (W - 50);
		lcg = lcg * 1103515245u + 12345u;
		double y = n < 4 ? 80. + (lcg >> 8) % 90 : 25. + (lcg >> 8) % (H - 50);
		gboolean ok = TRUE;
		for (int k = 0; k < n; k++)
			ok = ok && hypot(x - star_x[k], y - star_y[k]) > 20.;
		if (!ok) continue;
		star_x[n] = x;
		star_y[n] = y;
		star_a[n] = n < 4 ? 0.7 + 0.05 * n : 0.1 + 0.3 * n / N_STARS;
		n++;
	}
}

static void setup(void) {
	flis_test_init_com();
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.9;
	com.pref.starfinder_conf.radius = 10;
	com.pref.starfinder_conf.sigma = 1.0;
	com.pref.starfinder_conf.roundness = 0.5;
	com.pref.starfinder_conf.convergence = 1;
	com.pref.starfinder_conf.profile = PSF_GAUSSIAN;
	com.pref.starfinder_conf.min_beta = 1.5;
	com.pref.starfinder_conf.max_r = 1.0;
	com.max_thread = 2;
	com.wd = g_strdup(g_get_tmp_dir());
	make_stars();
}

TestSuite(flis_register_colour, .init = setup, .fini = flis_test_cleanup_com, .timeout = 60);

/* The stars turned by @deg about the middle, then moved */
static fits *field(int chans, data_type type, double dx, double dy, double deg) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, W, H, chans, DATA_FLOAT), 0);
	const double c = cos(deg * M_PI / 180.), s = sin(deg * M_PI / 180.);
	for (int ch = 0; ch < chans; ch++) {
		const float g = chans == 3 ? gain[ch] : 1.f;
		float *p = f->fpdata[ch];
		for (int i = 0; i < W * H; i++) p[i] = BACK;
		for (int k = 0; k < N_STARS; k++) {
			double u = star_x[k] - W / 2., v = star_y[k] - H / 2.;
			double x = c * u - s * v + W / 2. + dx, y = s * u + c * v + H / 2. + dy;
			for (int j = MAX(0, (int)y - 9); j <= MIN(H - 1, (int)y + 9); j++)
				for (int i = MAX(0, (int)x - 9); i <= MIN(W - 1, (int)x + 9); i++)
					p[j * W + i] += g * (float)(star_a[k] *
							exp(-((i - x) * (i - x) + (j - y) * (j - y)) / (2. * SIGMA * SIGMA)));
		}
	}
	if (type == DATA_USHORT) {
		WORD *q = malloc((size_t)W * H * chans * sizeof(WORD));
		for (int i = 0; i < W * H * chans; i++)
			q[i] = (WORD)roundf(f->fdata[i] * 65535.f);
		fit_replace_buffer(f, q, DATA_USHORT);
		f->bitpix = f->orig_bitpix = USHORT_IMG;
	}
	return f;
}

static double value(const fits *f, int ch, int x, int y) {
	size_t i = (size_t)y * f->rx + x;
	return f->type == DATA_FLOAT ? f->fpdata[ch][i] : f->pdata[ch][i] / 65535.;
}

/* Centre of the @nth brightest star of a channel, on the canvas: x from the
 * left, y from the top.  Own arithmetic, not that of the program. */
static void star(const flis_layer_t *lay, int ch, int nth, double *cx, double *cy, double *top) {
	const fits *f = lay->fit;
	int used_x[8], used_y[8];
	for (int n = 0; ; n++) {
		int bx = -1, by = -1;
		double best = 0.;
		for (int y = 8; y < (int)f->ry - 8; y++)
			for (int x = 8; x < (int)f->rx - 8; x++) {
				double v = value(f, ch, x, y);
				gboolean ok = v > best;
				for (int k = 0; ok && k < n; k++)
					ok = hypot(x - used_x[k], y - used_y[k]) > 10.;
				if (ok) { best = v; bx = x; by = y; }
			}
		cr_assert(bx >= 0, "layer '%s' is empty", lay->layer_name);
		used_x[n] = bx;
		used_y[n] = by;
		if (n < nth) continue;
		double s = 0., sx = 0., sy = 0.;
		for (int y = by - 6; y <= by + 6; y++)
			for (int x = bx - 6; x <= bx + 6; x++) {
				double v = value(f, ch, x, y) - BACK;
				s += v; sx += v * x; sy += v * y;
			}
		*cx = sx / s + lay->position_x;
		*cy = f->ry - 1 - sy / s + lay->position_y;
		*top = s;
		return;
	}
}

static int run(flis_reg_method_id id) {
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	com.selection = (rectangle){ 105, 65, 180, 180 };
	selection_type sel;
	transformation_type tx;
	registration_function method = flis_register_resolve_method(id, &sel, &tx);
	return flis_register_layers(NULL, NULL, method, sel, tx, OPENCV_LANCZOS4, TRUE, id);
}

/* Both layers show the four brightest stars at the same places of the canvas,
 * and in a colour layer all channels do, each with its own brightness. */
static void assert_registered(int c1, int c2, double tol) {
	const int chans[2] = { c1, c2 };
	double x[2], y[2], light[2];
	for (int k = 0; k < 4; k++) {
		for (int n = 0; n < 2; n++) {
			flis_layer_t *lay = g_slist_nth_data(com.uniq->layers, n);
			cr_assert_eq(lay->fit->naxes[2], chans[n], "'%s' has %ld channels", lay->layer_name, lay->fit->naxes[2]);
			star(lay, chans[n] / 2, k, &x[n], &y[n], &light[n]);
			const double want = 2. * M_PI * SIGMA * SIGMA * star_a[3 - k];
			cr_assert(fabs(light[n] / want - 1.) < 0.02, "'%s', star %d: light %.3f instead of %.3f",
			          lay->layer_name, k, light[n], want);
			for (int ch = 0; chans[n] == 3 && ch < 3; ch++) {
				double u, v, s;
				star(lay, ch, k, &u, &v, &s);
				cr_assert(hypot(u - x[n], v - y[n]) < 0.03, "'%s': channel %d is moved differently, by %.2f, %.2f",
				          lay->layer_name, ch, u - x[n], v - y[n]);
				cr_assert(fabs(s / (gain[ch] * want) - 1.) < 0.02, "'%s', channel %d: light %.3f instead of %.3f",
				          lay->layer_name, ch, s, gain[ch] * want);
			}
		}
		cr_assert(hypot(x[0] - x[1], y[0] - y[1]) < tol, "star %d is at %.2f, %.2f and at %.2f, %.2f",
		          k, x[0], y[0], x[1], y[1]);
	}
}

static void register_two(flis_reg_method_id id, data_type type, int c1, int c2) {
	const gboolean stars = id == FLIS_REG_GLOBAL || id == FLIS_REG_2PASS;
	flis_test_add_layer(field(c1, type, 0., 0., 0.), "first");
	flis_test_add_layer(stars ? field(c2, type, 5.3, -3.6, 2.) : field(c2, type, 15., 9., 0.), "second");
	cr_assert_eq(run(id), 0, "the registration fails");
	assert_registered(c1, c2, stars ? 0.12 : 0.75);
	cr_assert_eq(((flis_layer_t *)com.uniq->layers->data)->fit->type, type);
}

#define CASES(name, id, type) \
	Test(flis_register_colour, name##_control_mono_mono) { register_two(id, type, 1, 1); } \
	Test(flis_register_colour, name##_colour_colour) { register_two(id, type, 3, 3); } \
	Test(flis_register_colour, name##_mono_colour) { register_two(id, type, 1, 3); } \
	Test(flis_register_colour, name##_colour_mono) { register_two(id, type, 3, 1); }

CASES(global_float, FLIS_REG_GLOBAL, DATA_FLOAT)
CASES(global_ushort, FLIS_REG_GLOBAL, DATA_USHORT)
CASES(twopass_float, FLIS_REG_2PASS, DATA_FLOAT)
CASES(dft_float, FLIS_REG_DFT, DATA_FLOAT)
CASES(dft_ushort, FLIS_REG_DFT, DATA_USHORT)
CASES(kombat_float, FLIS_REG_KOMBAT, DATA_FLOAT)
/* KOMBAT with 16 bits: see the driver, part reg, label KOMBAT */

/* The history: one step, which gives the live pixels when it is replayed, and
 * the original ones when it is removed (NDE.rst). */
static void history(flis_reg_method_id id, int c1, int c2) {
	const gboolean stars = id == FLIS_REG_GLOBAL;
	fits *orig[2] = { field(c1, DATA_FLOAT, 0., 0., 0.), stars ? field(c2, DATA_FLOAT, 5.3, -3.6, 2.) : field(c2, DATA_FLOAT, 15., 9., 0.) };
	for (int n = 0; n < 2; n++) {
		fits *copy = calloc(1, sizeof(fits));
		cr_assert_eq(copyfits(orig[n], copy, CP_ALLOC | CP_COPYA | CP_FORMAT, -1), 0);
		flis_test_add_layer(copy, n ? "second" : "first");
	}
	cr_assert_eq(run(id), 0, "the registration fails");
	gint64 rid = 0;
	int count = 0;
	GPtrArray *snap = nde_history_snapshot(NULL);
	for (guint i = 0; snap && i < snap->len; i++) {
		nde_record *rec = g_ptr_array_index(snap, i);
		if (!g_strcmp0(rec->op_id, "flis.register")) { rid = rec->record_id; count++; }
	}
	if (snap) g_ptr_array_unref(snap);
	cr_assert_eq(count, 1, "%d steps of a registration", count);
	for (int n = 0; n < 2; n++) {
		flis_layer_t *lay = g_slist_nth_data(com.uniq->layers, n);
		nde_chain *chain = nde_chain_build(lay->item_id);
		gchar *err = NULL;
		fits *again = nde_chain_replay(chain, &err);
		nde_chain_free(chain);
		cr_assert_not_null(again, "layer %d cannot be replayed: %s", n, err ? err : "?");
		cr_assert(again->rx == lay->fit->rx && again->ry == lay->fit->ry && again->naxes[2] == lay->fit->naxes[2]);
		double worst = 0.;
		for (size_t i = 0; i < (size_t)again->rx * again->ry * again->naxes[2]; i++)
			worst = MAX(worst, fabs((double)again->fdata[i] - lay->fit->fdata[i]));
		cr_assert(worst <= 1e-6, "layer %d: the replay differs by %g", n, worst);
		clearfits(again);
		free(again);
	}
	gchar *err = NULL;
	cr_assert(nde_delete_execute(rid, &err), "the step cannot be removed: %s", err ? err : "?");
	for (int n = 0; n < 2; n++) {
		const fits *f = ((flis_layer_t *)g_slist_nth_data(com.uniq->layers, n))->fit;
		cr_assert(f->rx == W && f->ry == H && f->naxes[2] == orig[n]->naxes[2], "layer %d is %ux%u", n, f->rx, f->ry);
		cr_assert_eq(memcmp(f->fdata, orig[n]->fdata, (size_t)W * H * f->naxes[2] * sizeof(float)), 0,
		             "layer %d does not get its pixels back", n);
		clearfits(orig[n]);
		free(orig[n]);
	}
}

Test(flis_register_colour, history_control_mono_mono) { history(FLIS_REG_GLOBAL, 1, 1); }
Test(flis_register_colour, history_colour_colour) { history(FLIS_REG_GLOBAL, 3, 3); }
Test(flis_register_colour, history_mono_colour) { history(FLIS_REG_GLOBAL, 1, 3); }
Test(flis_register_colour, history_colour_mono) { history(FLIS_REG_GLOBAL, 3, 1); }
Test(flis_register_colour, history_dft_control_mono_mono) { history(FLIS_REG_DFT, 1, 1); }
Test(flis_register_colour, history_dft_mono_colour) { history(FLIS_REG_DFT, 1, 3); }

/* When a step before the registration changes the geometry, the replay solves
 * the registration again from the pictures (flis_register.h). */
static void solve(flis_reg_method_id id, int c1, int c2) {
	const gboolean stars = id == FLIS_REG_GLOBAL;
	fits *in[2] = { field(c1, DATA_FLOAT, 0., 0., 0.), stars ? field(c2, DATA_FLOAT, 5.3, -3.6, 2.) : field(c2, DATA_FLOAT, 15., 9., 0.) };
	selection_type sel;
	transformation_type tx;
	registration_function method = flis_register_resolve_method(id, &sel, &tx);
	flis_reg_solution out[2] = { 0 };
	cr_assert_eq(flis_register_solve(in, 2, 0, method, sel, tx, (rectangle){ 105, 65, 180, 180 }, 0, 0, 0, out), 0,
	             "the registration cannot be solved");
	if (stars)	/* a rotation by 2 degrees needs a larger picture, for one of the two */
		cr_assert(MAX(out[0].out_rx, out[1].out_rx) > W && MAX(out[0].out_ry, out[1].out_ry) > H);
	else {	/* moved by 15 and 9 pixels, 9 upwards since rows are counted from the bottom here */
		cr_assert(abs(out[1].pos_x - out[0].pos_x + 15) <= 1, "x %d, %d", out[0].pos_x, out[1].pos_x);
		cr_assert(abs(out[1].pos_y - out[0].pos_y - 9) <= 1, "y %d, %d", out[0].pos_y, out[1].pos_y);
	}
	for (int n = 0; n < 2; n++) {
		clearfits(in[n]);
		free(in[n]);
	}
}

Test(flis_register_colour, solve_global_control_mono_mono) { solve(FLIS_REG_GLOBAL, 1, 1); }
Test(flis_register_colour, solve_global_colour_colour) { solve(FLIS_REG_GLOBAL, 3, 3); }
Test(flis_register_colour, solve_global_mono_colour) { solve(FLIS_REG_GLOBAL, 1, 3); }
Test(flis_register_colour, solve_dft_control_mono_mono) { solve(FLIS_REG_DFT, 1, 1); }
Test(flis_register_colour, solve_dft_mono_colour) { solve(FLIS_REG_DFT, 1, 3); }
Test(flis_register_colour, solve_kombat_control_mono_mono) { solve(FLIS_REG_KOMBAT, 1, 1); }
Test(flis_register_colour, solve_kombat_colour_colour) { solve(FLIS_REG_KOMBAT, 3, 3); }

/* Three layers with the only colour one in the middle, all to be moved */
Test(flis_register_colour, three_layers_one_in_colour) {
	flis_test_add_layer(field(1, DATA_FLOAT, 0., 0., 0.), "first");
	flis_test_add_layer(field(3, DATA_FLOAT, 5.3, -3.6, 2.), "second");
	flis_layer_t *third = flis_test_add_layer(field(1, DATA_FLOAT, -7.4, 4.2, -1.), "third");
	cr_assert_eq(run(FLIS_REG_GLOBAL), 0, "the registration fails");
	assert_registered(1, 3, 0.12);
	double x, y, u, v, s;
	star(com.uniq->layers->data, 0, 0, &x, &y, &s);
	star(third, 0, 0, &u, &v, &s);
	cr_assert(hypot(x - u, y - v) < 0.12, "the third layer is beside by %.2f, %.2f", u - x, v - y);
}

/* ---- the statistics of the layers ------------------------------------------ */

/* What belongs to a sequence is as large as what is read from it */
#define NO_SPARE_ROOM(c1, c2) Test(flis_register_colour, nothing_is_read_behind_the_statistics_##c1##_##c2) { \
	no_spare_room = TRUE; \
	register_two(FLIS_REG_GLOBAL, DATA_FLOAT, c1, c2); \
}
NO_SPARE_ROOM(1, 1)
NO_SPARE_ROOM(3, 3)
NO_SPARE_ROOM(3, 1)

/* The stars are looked for in the green channel.  The statistics of that view are
 * not those of a colour layer: a channel that has statistics when the layers are
 * read to be resampled has its own. */
static registration_function real_method;
static sequence *seq_of_method;
static int frames_read;

static void expect_own_statistics(const fits *f, const char *when) {
	for (int ch = 0; f->stats && ch < f->naxes[2]; ch++) {
		const imstats *s = f->stats[ch];
		if (!s)
			continue;
		double sum = 0., max = 0.;
		const size_t n = (size_t)f->rx * f->ry;
		for (size_t i = 0; i < n; i++) {
			const double v = f->type == DATA_FLOAT ? f->fpdata[ch][i] : f->pdata[ch][i];
			sum += v;
			max = MAX(max, v);
		}
		if (s->mean != NULL_STATS)
			cr_expect(fabs(s->mean - sum / n) < 1e-4 * max, "%s, channel %d: mean %g instead of %g", when, ch, s->mean, sum / n);
		if (s->max != NULL_STATS)
			cr_expect(fabs(s->max - max) < 1e-4 * max, "%s, channel %d: maximum %g instead of %g", when, ch, s->max, max);
	}
}

static int method_and_then(struct registration_args *args) {
	const int r = real_method(args);
	seq_of_method = args->seq;
	return r;
}

/* the first message after the method comes before the layers are resampled */
static void read_the_layers(const char *msg, const char *color) {
	sequence *seq = seq_of_method;
	seq_of_method = NULL;
	for (int i = 0; seq && i < seq->number; i++) {
		fits f = { 0 };
		cr_assert_eq(seq_read_frame(seq, i, &f, FALSE, -1), 0);
		expect_own_statistics(&f, "read for the registration");
		full_stats_invalidation_from_fit(&f);
		frames_read++;
	}
}

static void own_statistics(int c1, int c2) {
	flis_test_add_layer(field(c1, DATA_FLOAT, 0., 0., 0.), "first");
	flis_test_add_layer(field(c2, DATA_FLOAT, 5.3, -3.6, 2.), "second");
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	selection_type sel;
	transformation_type tx;
	real_method = flis_register_resolve_method(FLIS_REG_GLOBAL, &sel, &tx);
	gui_iface.log_message = read_the_layers;
	cr_assert_eq(flis_register_layers(NULL, NULL, method_and_then, sel, tx, OPENCV_LANCZOS4, TRUE, FLIS_REG_GLOBAL), 0);
	cr_assert_eq(frames_read, 2, "setup: %d layers read", frames_read);
	for (GSList *l = com.uniq->layers; l; l = l->next)
		expect_own_statistics(((flis_layer_t *)l->data)->fit, "registered");
}
Test(flis_register_colour, own_statistics_control_mono_mono) { own_statistics(1, 1); }
Test(flis_register_colour, own_statistics_colour_colour) { own_statistics(3, 3); }
Test(flis_register_colour, own_statistics_mono_colour) { own_statistics(1, 3); }
