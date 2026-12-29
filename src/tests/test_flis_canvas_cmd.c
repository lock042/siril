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
 * test_flis_canvas_cmd — exercises the §7 canvas-scoped commands
 * (process_flis_canvas_resize / _fit / _rotate / _mirrorx / _mirrory).
 *
 * Each command wraps a primitive that's tested in detail by
 * test_flis_canvas; this file covers the surface (argument parsing,
 * refusal paths, end-to-end mutation).
 */

#include <criterion/criterion.h>

#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/undo.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;
char *word[MAX_COMMAND_WORDS];

TestSuite(flis_canvas_cmd, .init = flis_test_init_com, .fini = flis_test_cleanup_com);

static void make_fixture(void) {
	flis_test_add_layer(flis_test_make_mono_fits(100, 100, 0.0f), "base");
	flis_layer_t *top = flis_test_add_layer(
	    flis_test_make_mono_fits(20, 20, 0.5f), "patch");
	top->position_x = 40; top->position_y = 30;
	com.uniq->canvas_w = 100;
	com.uniq->canvas_h = 100;
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
}

Test(flis_canvas_cmd, resize_runs) {
	make_fixture();
	word[0] = "flis_canvas_resize";
	word[1] = "-w=200";
	word[2] = "-h=150";
	word[3] = NULL;
	cr_assert_eq(process_flis_canvas_resize(3), CMD_OK);
	cr_assert_eq(com.uniq->canvas_w, 200u);
	cr_assert_eq(com.uniq->canvas_h, 150u);
}

Test(flis_canvas_cmd, resize_with_offsets) {
	make_fixture();
	flis_layer_t *base = (flis_layer_t *)com.uniq->layers->data;
	word[0] = "flis_canvas_resize";
	word[1] = "-w=200";
	word[2] = "-h=150";
	word[3] = "-dx=5";
	word[4] = "-dy=10";
	word[5] = NULL;
	cr_assert_eq(process_flis_canvas_resize(5), CMD_OK);
	cr_assert_eq(base->position_x, 5);
	cr_assert_eq(base->position_y, 10);
}

Test(flis_canvas_cmd, resize_requires_dims) {
	make_fixture();
	word[0] = "flis_canvas_resize";
	word[1] = "-dx=5";
	word[2] = NULL;
	cr_assert_eq(process_flis_canvas_resize(2), CMD_ARG_ERROR);
}

Test(flis_canvas_cmd, resize_rejects_negative_dims) {
	make_fixture();
	word[0] = "flis_canvas_resize";
	word[1] = "-w=-100";
	word[2] = "-h=50";
	word[3] = NULL;
	cr_assert_eq(process_flis_canvas_resize(3), CMD_ARG_ERROR);
}

Test(flis_canvas_cmd, resize_rejects_unknown_option) {
	make_fixture();
	word[0] = "flis_canvas_resize";
	word[1] = "-bogus=1";
	word[2] = NULL;
	cr_assert_eq(process_flis_canvas_resize(2), CMD_ARG_ERROR);
}

Test(flis_canvas_cmd, fit_runs) {
	make_fixture();
	/* base 100x100 at (0,0), top 20x20 at (40,30) — bbox is 100x100. */
	word[0] = "flis_canvas_fit";
	word[1] = NULL;
	cr_assert_eq(process_flis_canvas_fit(1), CMD_OK);
	cr_assert_eq(com.uniq->canvas_w, 100u);
	cr_assert_eq(com.uniq->canvas_h, 100u);
}

Test(flis_canvas_cmd, fit_all_flag) {
	make_fixture();
	flis_layer_t *top = (flis_layer_t *)com.uniq->layers->next->data;
	top->visible = FALSE;
	top->position_x = 200; top->position_y = 200;
	word[0] = "flis_canvas_fit";
	word[1] = "-all";
	word[2] = NULL;
	cr_assert_eq(process_flis_canvas_fit(2), CMD_OK);
	/* bbox includes the hidden top layer extending to (220, 220). */
	cr_assert_eq(com.uniq->canvas_w, 220u);
	cr_assert_eq(com.uniq->canvas_h, 220u);
}

Test(flis_canvas_cmd, rotate_runs) {
	make_fixture();
	word[0] = "flis_canvas_rotate";
	word[1] = "180";
	word[2] = NULL;
	cr_assert_eq(process_flis_canvas_rotate(2), CMD_OK);
	cr_assert_eq(com.uniq->canvas_w, 100u);
	cr_assert_eq(com.uniq->canvas_h, 100u);
}

Test(flis_canvas_cmd, rotate_requires_angle) {
	make_fixture();
	word[0] = "flis_canvas_rotate";
	word[1] = NULL;
	cr_assert_eq(process_flis_canvas_rotate(1), CMD_WRONG_N_ARG);
}

Test(flis_canvas_cmd, rotate_rejects_non_numeric_angle) {
	make_fixture();
	word[0] = "flis_canvas_rotate";
	word[1] = "abc";
	word[2] = NULL;
	cr_assert_eq(process_flis_canvas_rotate(2), CMD_ARG_ERROR);
}

Test(flis_canvas_cmd, mirrorx_runs) {
	make_fixture();
	flis_layer_t *top = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_eq(process_flis_canvas_mirrorx(1), CMD_OK);
	cr_assert_eq(top->position_y, 100 - 30 - 20);  /* flipped about y-axis */
}

Test(flis_canvas_cmd, mirrory_runs) {
	make_fixture();
	flis_layer_t *top = (flis_layer_t *)com.uniq->layers->next->data;
	cr_assert_eq(process_flis_canvas_mirrory(1), CMD_OK);
	cr_assert_eq(top->position_x, 100 - 40 - 20);  /* flipped about x-axis */
}

Test(flis_canvas_cmd, all_refuse_when_no_flis) {
	word[0] = "flis_canvas_resize";
	word[1] = "-w=100"; word[2] = "-h=100"; word[3] = NULL;
	cr_assert_eq(process_flis_canvas_resize(3), CMD_GENERIC_ERROR);

	word[0] = "flis_canvas_fit"; word[1] = NULL;
	cr_assert_eq(process_flis_canvas_fit(1), CMD_GENERIC_ERROR);

	word[0] = "flis_canvas_rotate"; word[1] = "90"; word[2] = NULL;
	cr_assert_eq(process_flis_canvas_rotate(2), CMD_GENERIC_ERROR);

	word[0] = "flis_canvas_mirrorx"; word[1] = NULL;
	cr_assert_eq(process_flis_canvas_mirrorx(1), CMD_GENERIC_ERROR);

	word[0] = "flis_canvas_mirrory"; word[1] = NULL;
	cr_assert_eq(process_flis_canvas_mirrory(1), CMD_GENERIC_ERROR);
}

/* ---- cropping to an area of the canvas ----------------------------------- */

/* Value of the pixel of @lay seen at canvas (@cx, @cy), top-down; -1 outside. */
static float at_canvas(const flis_layer_t *lay, int cx, int cy) {
	int x = cx - lay->position_x, y = cy - lay->position_y;
	if (x < 0 || y < 0 || x >= (int)lay->fit->rx || y >= (int)lay->fit->ry)
		return -1.f;
	return lay->fit->fdata[(size_t)(lay->fit->ry - 1 - y) * lay->fit->rx + x];
}

static float lmask_at_canvas(const flis_layer_t *lay, int cx, int cy) {
	int x = cx - lay->position_x, y = cy - lay->position_y;
	return ((float *)lay->lmask->data)[(size_t)(lay->lmask->h - 1 - y) * lay->lmask->w + x];
}

static float ramp(int cx, int cy) { return (float)(cx + 200 * cy) / 65536.f; }

/* Every pixel carries its own canvas coordinates. */
static void paint_ramp(flis_layer_t *lay) {
	for (int y = 0; y < (int)lay->fit->ry; y++)
		for (int x = 0; x < (int)lay->fit->rx; x++)
			lay->fit->fdata[(size_t)(lay->fit->ry - 1 - y) * lay->fit->rx + x] =
				ramp(x + lay->position_x, y + lay->position_y);
}

/* base: whole canvas; edge: partly in the area, with a layer mask; inside:
 * entirely in it; away: entirely out of it. */
static flis_layer_t *base, *edge, *inside, *away;

static flis_layer_t *crop_layer(int w, int h, int x, int y, const char *name) {
	flis_layer_t *lay = flis_test_add_layer(flis_test_make_mono_fits(w, h, 0.f), name);
	lay->position_x = x;
	lay->position_y = y;
	paint_ramp(lay);
	return lay;
}

static void make_crop_fixture(void) {
	base = crop_layer(100, 100, 0, 0, "base");
	edge = crop_layer(40, 30, 5, 10, "edge");
	inside = crop_layer(10, 12, 30, 35, "inside");
	away = crop_layer(10, 10, 85, 85, "away");
	edge->lmask = flis_test_make_const_lmask(40, 30, 32, 0.);
	for (int i = 0; i < 40 * 30; i++)
		((float *)edge->lmask->data)[i] = edge->fit->fdata[i];
	edge->lmask_active = TRUE;
	com.uniq->canvas_w = com.uniq->canvas_h = 100;
	uniq_set_active_layer(com.uniq, 1);
	gfit = flis_active_layer_fit();
}

#define CX 20
#define CY 25
#define CW 50
#define CH 40

static void set_words(const char *cmd) {
	word[0] = (char *)cmd;
	word[1] = "20"; word[2] = "25"; word[3] = "50"; word[4] = "40"; word[5] = NULL;
}

static void check_layer(const flis_layer_t *lay, int x, int y, int w, int h, int ox, int oy) {
	cr_assert_eq(lay->position_x, x, "%s x %d", lay->layer_name, lay->position_x);
	cr_assert_eq(lay->position_y, y, "%s y %d", lay->layer_name, lay->position_y);
	cr_assert_eq((int)lay->fit->rx, w, "%s w %d", lay->layer_name, (int)lay->fit->rx);
	cr_assert_eq((int)lay->fit->ry, h, "%s h %d", lay->layer_name, (int)lay->fit->ry);
	/* the picture has not moved under the canvas */
	for (int j = 0; j < h; j++)
		for (int i = 0; i < w; i++)
			cr_assert_eq(at_canvas(lay, x + i, y + j), ramp(x + i + ox, y + j + oy),
			             "%s pixel %d,%d", lay->layer_name, i, j);
}

static void check_original(void) {
	cr_assert_eq(com.uniq->canvas_w, 100u);
	cr_assert_eq(com.uniq->canvas_h, 100u);
	check_layer(base, 0, 0, 100, 100, 0, 0);
	check_layer(edge, 5, 10, 40, 30, 0, 0);
	check_layer(inside, 30, 35, 10, 12, 0, 0);
	check_layer(away, 85, 85, 10, 10, 0, 0);
	cr_assert_eq(edge->lmask->w, 40u);
	cr_assert_eq(lmask_at_canvas(edge, 5, 10), ramp(5, 10));
}

static void check_cropped(void) {
	cr_assert_eq(com.uniq->canvas_w, (guint)CW);
	cr_assert_eq(com.uniq->canvas_h, (guint)CH);
	check_layer(base, 0, 0, CW, CH, CX, CY);
	check_layer(edge, 0, 0, 25, 15, CX, CY);     /* 20..44 x 25..39 */
	check_layer(inside, 10, 10, 10, 12, CX, CY);
	check_layer(away, 65, 60, 10, 10, CX, CY);
	cr_assert_eq(edge->lmask->w, 25u);
	cr_assert_eq(edge->lmask->h, 15u);
	for (int j = 0; j < 15; j++)
		for (int i = 0; i < 25; i++)
			cr_assert_eq(lmask_at_canvas(edge, i, j), ramp(i + CX, j + CY));
}

Test(flis_canvas_cmd, crop_crops_every_layer) {
	make_crop_fixture();
	set_words("flis_crop");
	cr_assert_eq(process_flis_crop(5), CMD_OK);
	check_cropped();
	cr_assert_eq(gfit, edge->fit, "the active layer keeps its fits");
	cr_assert_not_null(edge->fit->history, "a script leaves a HISTORY card");
	cr_assert_null(inside->fit->history, "nothing was done to this one's pixels");
}

Test(flis_canvas_cmd, canvas_crop_keeps_the_pixels) {
	make_crop_fixture();
	set_words("flis_canvas_crop");
	cr_assert_eq(process_flis_canvas_crop(5), CMD_OK);
	cr_assert_eq(com.uniq->canvas_w, (guint)CW);
	cr_assert_eq(com.uniq->canvas_h, (guint)CH);
	check_layer(base, -CX, -CY, 100, 100, CX, CY);
	check_layer(edge, 5 - CX, 10 - CY, 40, 30, CX, CY);
	check_layer(inside, 10, 10, 10, 12, CX, CY);
	check_layer(away, 65, 60, 10, 10, CX, CY);
	cr_assert_eq(edge->lmask->w, 40u);
}

Test(flis_canvas_cmd, crops_use_the_selection) {
	make_crop_fixture();
	com.selection = (rectangle){ CX, CY, CW, CH };
	word[0] = "flis_crop"; word[1] = NULL;
	cr_assert_eq(process_flis_crop(1), CMD_OK);
	check_cropped();
}

Test(flis_canvas_cmd, crops_refuse_a_bad_area) {
	make_crop_fixture();
	com.selection = (rectangle){ 0 };
	word[0] = "flis_crop"; word[1] = NULL;
	cr_assert_eq(process_flis_crop(1), CMD_ARG_ERROR);
	set_words("flis_crop");
	word[3] = "81";                       /* 20 + 81 > 100 */
	cr_assert_eq(process_flis_crop(5), CMD_GENERIC_ERROR);
	word[3] = "0";
	cr_assert_eq(process_flis_crop(5), CMD_ARG_ERROR);
	word[3] = "50"; word[1] = "-1";
	cr_assert_eq(process_flis_canvas_crop(5), CMD_ARG_ERROR);
	cr_assert_eq(process_flis_crop(3), CMD_WRONG_N_ARG);
	check_original();
}

/* A CFA layer is cut on its pattern, but never short of the area. */
Test(flis_canvas_cmd, crop_of_a_cfa_layer_covers_the_area) {
	flis_layer_t *lay = crop_layer(40, 40, 0, 0, "cfa");
	strcpy(lay->fit->keywords.bayer_pattern, "RGGB");
	com.uniq->canvas_w = com.uniq->canvas_h = 40;
	uniq_set_active_layer(com.uniq, 0);
	gfit = flis_active_layer_fit();
	rectangle area = { 5, 7, 10, 12 };
	cr_assert_eq(flis_canvas_crop(&area, TRUE), 0);
	check_layer(lay, -1, -1, 12, 14, 5, 7);   /* 4..15 x 6..19 */
}

/* The selection is on the canvas; `crop` applies it to the active layer. */
Test(flis_canvas_cmd, crop_of_an_offset_layer_takes_what_is_selected) {
	make_crop_fixture();
	com.selection = (rectangle){ CX, CY, 10, 8 };
	word[0] = "crop"; word[1] = NULL;
	processing_system_init();
	cr_assert_eq(process_crop(1), CMD_OK);
	waiting_for_thread();
	check_layer(edge, CX, CY, 10, 8, 0, 0);
	cr_assert_eq((int)base->fit->rx, 100);
	com.selection = (rectangle){ 90, 90, 5, 5 };
	cr_assert_eq(process_crop(1), CMD_ARG_ERROR);
	processing_system_shutdown();
}

static void crop_undo_redo(gboolean layers) {
	com.script = FALSE;
	make_crop_fixture();
	gint64 before = nde_history_live_count();
	set_words(layers ? "flis_crop" : "flis_canvas_crop");
	cr_assert_eq(layers ? process_flis_crop(5) : process_flis_canvas_crop(5), CMD_OK);
	cr_assert_eq(g_list_length(com.uniq->undo_stack), 1u, "one step for the whole document");
	/* base and edge lose pixels, plus the canvas */
	guint n = layers ? 3 : 1;
	cr_assert_eq(nde_history_live_count(), before + n);
	cr_assert_eq(undo_display_data(UNDO), 0);
	check_original();
	cr_assert_eq(nde_history_live_count(), before, "undo takes back all of the records");
	cr_assert_eq(undo_display_data(REDO), 0);
	if (layers)
		check_cropped();
	cr_assert_eq(com.uniq->canvas_w, (guint)CW);
	cr_assert_eq(nde_history_live_count(), before + n);
	cr_assert_eq(undo_display_data(UNDO), 0);
	check_original();
	nde_history_attach(NULL);
}

Test(flis_canvas_cmd, crop_is_one_undo_step)        { crop_undo_redo(TRUE); }
Test(flis_canvas_cmd, canvas_crop_is_one_undo_step) { crop_undo_redo(FALSE); }

/* A canvas resize used to leave its record in the history when undone. */
Test(flis_canvas_cmd, undo_of_a_resize_takes_back_its_record) {
	com.script = FALSE;
	make_crop_fixture();
	guint before = nde_history_live_count();
	word[0] = "flis_canvas_resize";
	word[1] = "-w=120"; word[2] = "-h=120"; word[3] = "-dx=5"; word[4] = NULL;
	cr_assert_eq(process_flis_canvas_resize(4), CMD_OK);
	cr_assert_eq(nde_history_live_count(), before + 1);
	cr_assert_eq(undo_display_data(UNDO), 0);
	check_original();
	cr_assert_eq(nde_history_live_count(), before);
	nde_history_attach(NULL);
}
