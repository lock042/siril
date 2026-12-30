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
 * test_flis_panel_functions — what the commands for the actions of the layers
 * panel call (GUI-23), and the names (GUI-16).  Written after the fix.
 */

#include <criterion/criterion.h>
#include <string.h>

#include "core/processing.h"
#include "core/nde/nde_history.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

TestSuite(flis_panel_functions, .init = flis_test_init_com, .fini = flis_test_cleanup_com, .timeout = 60);

static fits *gradient(int w, int h) {
	fits *f = flis_test_make_rgb_fits(w, h, .5f, .5f, .5f);
	for (int i = 0; i < w * h; i++)
		for (int c = 0; c < 3; c++)
			f->fpdata[c][i] = (i * 7 % 101 + c) / 110.f;
	return f;
}

/* Four quarter turns are nothing, for a canvas and layers of odd and even sizes */
Test(flis_panel_functions, four_turns_with_the_layers) {
	const int size[][4] = { { 21, 14, 0, 0 }, { 6, 5, 3, 2 }, { 5, 5, -2, 11 }, { 4, 9, 19, -3 } };
	flis_layer_t *l[4];
	float *old[4];
	for (int k = 0; k < 4; k++) {
		l[k] = flis_test_add_layer(gradient(size[k][0], size[k][1]), "layer");
		l[k]->position_x = size[k][2];
		l[k]->position_y = size[k][3];
		old[k] = g_memdup2(l[k]->fit->fdata, 3 * size[k][0] * size[k][1] * sizeof(float));
	}
	com.uniq->canvas_w = 21;
	com.uniq->canvas_h = 14;
	for (int i = 0; i < 4; i++) {
		gint64 first, last;
		cr_assert_eq(flis_canvas_rotate_with_layers(-90., &first, &last), 0);
		cr_expect_eq(com.uniq->canvas_w, i & 1 ? 21 : 14);
		cr_expect_eq(com.uniq->canvas_h, i & 1 ? 14 : 21);
		/* the layer that covers the canvas still does */
		cr_expect(l[0]->position_x == 0 && l[0]->position_y == 0, "turn %d: %d, %d",
		          i, l[0]->position_x, l[0]->position_y);
	}
	for (int k = 0; k < 4; k++) {
		cr_expect(l[k]->position_x == size[k][2] && l[k]->position_y == size[k][3],
		          "layer %d: %d, %d", k, l[k]->position_x, l[k]->position_y);
		cr_assert_eq(l[k]->fit->rx, size[k][0]);
		for (int i = 0; i < 3 * size[k][0] * size[k][1]; i++)
			cr_assert_float_eq(l[k]->fit->fdata[i], old[k][i], 1e-5);
		g_free(old[k]);
	}
}

Test(flis_panel_functions, a_group_of_all_layers_is_not_removed_with_them) {
	flis_layer_t *a = flis_test_add_layer(gradient(5, 4), "a");
	flis_layer_t *b = flis_test_add_layer(gradient(5, 4), "b");
	flis_group_t *g = flis_group_add("g");
	a->group_id = b->group_id = g->item_id;
	cr_assert_neq(flis_group_delete_with_layers(g), 0);
	cr_expect_eq(flis_layer_count(), 2);
	cr_expect_eq(flis_group_count(), 1);
	cr_expect(a->group_id == g->item_id && b->group_id == g->item_id);
	a->group_id = 0;
	b->locked = TRUE;
	cr_assert_neq(flis_group_delete_with_layers(g), 0);
	cr_expect_eq(flis_layer_count(), 2);
	b->locked = FALSE;
	cr_assert_eq(flis_group_delete_with_layers(g), 0);
	cr_expect_eq(flis_layer_count(), 1);
	cr_expect_eq(flis_group_count(), 0);
	cr_expect_neq(flis_layer_remove_recorded(a), 0, "the last layer");
}

Test(flis_panel_functions, names_fit_in_the_file) {
	flis_layer_t *a = flis_test_add_layer(gradient(5, 4), "a");
	char name[FLIS_NAME_MAX + 2];
	memset(name, 'x', sizeof name);
	name[FLIS_NAME_MAX + 1] = '\0';
	cr_expect_neq(flis_layer_set_name(a, ""), 0);
	cr_expect_str_eq(a->layer_name, "a");
	cr_expect_eq(flis_layer_set_name(a, name), 0);
	cr_expect_eq(strlen(a->layer_name), FLIS_NAME_MAX, "cut to what the file holds");
	name[FLIS_NAME_MAX] = '\0';
	cr_expect_eq(flis_layer_set_name(a, name), 0);
	flis_layer_t *b = flis_layer_duplicate_recorded(a);
	cr_expect_eq(strlen(b->layer_name), FLIS_NAME_MAX);
	cr_expect(g_str_has_suffix(b->layer_name, "x copy"));
	/* not inside a character: 31 letters and one of two bytes */
	memset(name, 'x', 31);
	strcpy(name + 31, "\xc3\xa9");
	gchar *s = flis_name_shortened(name, "");
	cr_expect(g_utf8_validate(s, -1, NULL) && strlen(s) == 31);
	g_free(s);
}
