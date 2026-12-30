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
 * test_nde_batches_together — written AFTER the fixes that it tests.
 *
 * Two groups of changes were made independently and then merged: the selection
 * on layers with the lost states of the history, and the histories that give
 * the image of the same steps from scratch with the stored masks.  These are
 * the places where they did not fit together.  Like in test_nde_from_scratch.c,
 * everything is done with commands, and the expected image is made without an
 * edit of the history.
 */

#include <math.h>

#include <criterion/criterion.h>
#include <glib/gstdio.h>

#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/processing_thread.h"
#include "core/settings.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

static gchar *dir, *old_dir;
static GString *said;

static void listen(const char *msg, const char *color) {
	(void)color;
	fputs(msg, stdout);
	g_string_append(said, msg);
}

/* Stars on the canvas, seen by a layer whose corner is at @x, @y and whose
 * contents are off by @dx, @dy */
static void write_image(const char *name, int w, int h, int x, int y, int dx, int dy) {
	fits *f = NULL;
	cr_assert_eq(new_fit_image(&f, w, h, 1, DATA_FLOAT), 0);
	GRand *r = g_rand_new_with_seed(5);
	for (int i = 0; i < w * h; i++)
		f->fdata[i] = 0.05f;
	for (int k = 0; k < 60; k++) {
		const double sx = g_rand_double_range(r, 5, 215), sy = g_rand_double_range(r, 5, 175);
		const double a = g_rand_double_range(r, 0.1, 0.7);
		for (int v = 0; v < h; v++)
			for (int u = 0; u < w; u++) {
				const double ex = u + x - dx - sx, ey = v + y - dy - sy;
				/* the rows are stored from the bottom */
				if (ex * ex + ey * ey < 80.)
					f->fdata[(h - 1 - v) * w + u] += (float)(a * exp(-(ex * ex + ey * ey) / 4.));
			}
	}
	g_rand_free(r);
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
	dir = g_dir_make_tmp("siril-together-XXXXXX", NULL);
	cr_assert(dir);
	cr_assert_eq(g_chdir(dir), 0);
	com.wd = g_strdup(dir);
	write_image("a.fit", 220, 180, 0, 0, 0, 0);
	write_image("b.fit", 180, 150, 25, 15, 3, 2);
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

TestSuite(together, .init = setup, .fini = teardown);

static void run(const char *line) {
	const int r = processcommand(line, TRUE);
	cr_assert_eq(r, 0, "\"%s\" gave %d", line, r);
}

static gint64 step(const char *op_id) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len && !id; i++) {
		const nde_record *r = g_ptr_array_index(a, i);
		if (!g_strcmp0(r->op_id, op_id))
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert_neq(id, 0, "no step %s", op_id);
	return id;
}

/* A at 0,0 and B, active, at 25,15 */
static void open_layers(void) {
	run("set32bits");
	run("load a.fit");
	run("flis_promote -name=A");
	run("flis_addlayer b.fit -name=B");
	run("flis_setposition B 25 15");
}

static void crop_and_register(const char *crop, const char *select, const char *reg) {
	open_layers();
	run("flis_active_layer B");
	if (crop)
		run(crop);
	run(select);
	run(reg);
}

struct layer { int x, y, rx, ry; float *px; };

static void look(struct layer l[2]) {
	int n = 0;
	for (GSList *q = com.uniq->layers; q && n < 2; q = q->next, n++) {
		const flis_layer_t *lay = q->data;
		l[n] = (struct layer){ lay->position_x, lay->position_y, lay->fit->rx, lay->fit->ry,
			g_memdup2(lay->fit->fdata, (gsize)lay->fit->rx * lay->fit->ry * sizeof(float)) };
	}
	cr_assert_eq(n, 2);
}

/* @crop of B before the registration becomes @other: as if it had been @other */
static void check_edit(const char *crop, const char *params, const char *other,
                       const char *select, const char *reg) {
	struct layer want[2], got[2];
	crop_and_register(other, select, reg);
	look(want);
	crop_and_register(crop, select, reg);
	run("boxselect -clear");
	g_string_truncate(said, 0);
	gchar *edit = params ? g_strdup_printf("flis_amend %ld \"%s\"", (long)step("geometry.crop"), params) :
			g_strdup_printf("flis_hist_delete %ld", (long)step("geometry.crop"));
	run(edit);
	g_free(edit);
	cr_expect_null(strstr(said->str, "replaying the recorded transforms"), "the layers were not registered again");
	look(got);
	for (int k = 0; k < 2; k++) {
		cr_assert(got[k].rx == want[k].rx && got[k].ry == want[k].ry && got[k].x == want[k].x && got[k].y == want[k].y,
				"layer %d: %dx%d at %d,%d, expected %dx%d at %d,%d", k, got[k].rx, got[k].ry, got[k].x, got[k].y,
				want[k].rx, want[k].ry, want[k].x, want[k].y);
		double max = 0.;
		for (int i = 0; i < got[k].rx * got[k].ry; i++)
			max = fmax(max, fabs(got[k].px[i] - want[k].px[i]));
		cr_assert_leq(max, 2.4e-7, "layer %d differs by up to %g", k, max);
		g_free(got[k].px);
		g_free(want[k].px);
	}
}

#define DFT "flis_register_layers -method=dft -ref=A"
#define KOMBAT "flis_register_layers -method=kombat -ref=A"
#define KOMBAT_B "flis_register_layers -method=kombat -ref=B"

/* the crop puts the layer at another place, so the area is elsewhere in it */
Test(together, amended_crop_dft) {
	check_edit("crop 20 15 130 110", "x=5;y=8;w=150;h=125", "crop 5 8 150 125", "boxselect 60 50 64 64", DFT);
}

Test(together, amended_crop_kombat) {
	check_edit("crop 20 15 130 110", "x=5;y=8;w=150;h=125", "crop 5 8 150 125", "boxselect 60 50 64 50", KOMBAT_B);
}

Test(together, deleted_crop_dft) {
	check_edit("crop 20 15 130 110", NULL, NULL, "boxselect 60 50 64 64", DFT);
}

/* the part of the selection that is on the layers depends on the crop */
Test(together, amended_crop_other_part_dft) {
	check_edit("crop 5 8 150 125", "x=50;y=45;w=120;h=100", "crop 50 45 120 100", "boxselect 60 40 80 80", DFT);
}

Test(together, amended_crop_other_part_kombat) {
	check_edit("crop 50 45 120 100", "x=5;y=8;w=150;h=125", "crop 5 8 150 125", "boxselect 60 40 60 60", KOMBAT_B);
}

Test(together, amended_crop_oblong_selection_dft) {
	check_edit("crop 20 15 130 110", "x=5;y=8;w=150;h=125", "crop 5 8 150 125", "boxselect 60 50 90 64", DFT);
}

Test(together, control_amended_crop_kombat_other_reference) {
	check_edit("crop 20 15 130 110", "x=5;y=8;w=150;h=125", "crop 5 8 150 125", "boxselect 60 50 64 50", KOMBAT);
}

static int count_hdus(const char *file, const char *name) {
	fitsfile *f = NULL;
	int status = 0, n = 0, found = 0;
	cr_assert_eq(fits_open_diskfile(&f, file, READONLY, &status), 0);
	fits_get_num_hdus(f, &n, &status);
	for (int i = 2; i <= n; i++) {
		char ext[FLEN_VALUE] = "";
		status = 0;
		fits_movabs_hdu(f, i, NULL, &status);
		fits_read_key(f, TSTRING, "EXTNAME", ext, NULL, &status);
		found += !g_ascii_strcasecmp(ext, name);
	}
	status = 0;
	fits_close_file(f, &status);
	return found;
}

/* the mask of a step is in the file once, not as the result of a step too */
Test(together, a_mask_is_written_once) {
	run("set32bits");
	run("load a.fit");
	run("mask_from_lum");
	run("fmul 0.5 -mask");
	run("save m -flis");
	cr_expect_eq(count_hdus("m.fit", "NDE_MASK"), 1);
	cr_expect_eq(count_hdus("m.fit", "NDE_CKPT"), 0, "%d", count_hdus("m.fit", "NDE_CKPT"));
}

/* a result that could not be stored belongs to the layer that the image became */
Test(together, a_lost_state_follows_its_image) {
	run("set32bits");
	run("load a.fit");
	run("fmul 0.5");
	const gint64 id = step("arith.fmul");
	gchar *good = com.pref.nde_disk_dir, *good2 = com.pref.swap_dir;
	com.pref.nde_disk_dir = g_strdup("/nonexistent");
	com.pref.swap_dir = g_strdup("/nonexistent");
	nde_checkpoint_output_store(gfit, id, NDE_ITEM_IMAGE);
	com.pref.nde_disk_dir = good;
	com.pref.swap_dir = good2;
	if (!nde_checkpoint_output_lost(id))
		cr_skip_test("the state was stored");
	run("flis_promote -name=A");
	cr_assert(nde_checkpoint_output_lost(id));
	nde_checkpoint_drop(flis_active_layer()->item_id);
	cr_assert_not(nde_checkpoint_output_lost(id));
}

/* An edit that is refused because of a mask fails its command, and what was
 * there before can still be saved */
Test(together, a_refused_edit_fails) {
	run("set32bits");
	run("load a.fit");
	run("fmul 0.9");
	run("mask_from_lum");
	run("fmul 0.5 -mask");
	float *before = g_memdup2(gfit->fdata, (gsize)gfit->rx * gfit->ry * sizeof(float));
	gchar *edit = g_strdup_printf("flis_amend %ld \"coeff=0.6\"", (long)step("arith.fmul"));
	gchar *good = com.pref.nde_disk_dir, *good2 = com.pref.swap_dir;
	com.pref.nde_disk_dir = g_strdup("/nonexistent");
	com.pref.swap_dir = g_strdup("/nonexistent");
	const int r = processcommand(edit, TRUE);
	com.pref.nde_disk_dir = good;
	com.pref.swap_dir = good2;
	cr_assert_neq(r, 0);
	cr_assert_eq(memcmp(before, gfit->fdata, (gsize)gfit->rx * gfit->ry * sizeof(float)), 0);
	run("save m -flis");
	cr_assert_eq(count_hdus("m.fit", "NDE_MASK"), 1);
	run(edit);
	g_free(edit);
	g_free(before);
}

/* A mask that the file does not have is lost when it is opened, and saving works
 * again without the step */
Test(together, a_file_without_its_mask) {
	run("set32bits");
	run("load a.fit");
	run("fmul 0.9");
	run("mask_from_lum");
	run("fmul 0.5 -mask");
	run("save m -flis");
	fitsfile *f = NULL;
	int status = 0, n = 0;
	cr_assert_eq(fits_open_diskfile(&f, "m.fit", READWRITE, &status), 0);
	fits_get_num_hdus(f, &n, &status);
	for (int i = 2; i <= n; i++) {
		char ext[FLEN_VALUE] = "";
		status = 0;
		fits_movabs_hdu(f, i, NULL, &status);
		fits_read_key(f, TSTRING, "EXTNAME", ext, NULL, &status);
		if (!strcmp(ext, "NDE_MASK")) {
			status = 0;
			fits_delete_hdu(f, NULL, &status);
			cr_assert_eq(status, 0);
			break;
		}
	}
	status = 0;
	fits_close_file(f, &status);
	cr_assert_eq(status, 0);
	gchar *old, *now;
	gsize old_size, now_size;
	cr_assert(g_file_get_contents("m.fit", &old, &old_size, NULL));
	run("load m.fit");
	g_string_truncate(said, 0);
	cr_assert_neq(processcommand("save m -flis", TRUE), 0);
	cr_assert_not_null(strstr(said->str, "the mask that step"));
	cr_assert(g_file_get_contents("m.fit", &now, &now_size, NULL));
	cr_assert(old_size == now_size && !memcmp(old, now, old_size), "the old file was changed");
	g_free(old);
	g_free(now);
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; i < a->len; i++) {
		const nde_record *r = g_ptr_array_index(a, i);
		if (!strcmp(r->op_id, "arith.fmul"))
			id = r->record_id;
	}
	g_ptr_array_unref(a);
	gchar *line = g_strdup_printf("flis_hist_delete %ld", (long)id);
	run(line);
	g_free(line);
	run("save m -flis");
	cr_assert_eq(count_hdus("m.fit", "NDE_MASK"), 0);
}

/* While a script holds the image a command does nothing, and says so to its caller */
Test(together, a_refused_job_fails_its_command) {
	const char *lines[] = { "fmul 0.9", "imul a.fit", "mask_from_lum", "mask_from_channel -channel=0",
		"mask_from_stars -r=2", "mask_blur -r=2", "mask_feather -dist=3", "mask_fmul 0.5", "mask_invert",
		"mask_autostretch", "mask_bitpix 16", "mask_threshold -lo=0.1 -hi=0.9" };
	static int script;
	run("set32bits");
	run("load a.fit");
	run("mask_from_lum");
	const guint n = nde_history_live_count();
	processing_mark_python_comm_thread_of(&script);
	cr_assert_eq(claim_thread_for_python(), 0);
	for (guint i = 0; i < G_N_ELEMENTS(lines); i++) {
		g_string_truncate(said, 0);
		const int r = processcommand(lines[i], TRUE);
		cr_expect_neq(r, 0, "%s", lines[i]);
		/* and not because the line is wrong */
		cr_expect(r == CMD_GENERIC_ERROR && !strstr(said->str, "nvalid") && !strstr(said->str, "required"),
				"%s: %d %s", lines[i], r, said->str);
	}
	python_releases_thread();
	for (guint i = 0; i < G_N_ELEMENTS(lines); i++)
		run(lines[i]);
	cr_expect_gt(nde_history_live_count(), n);
}
