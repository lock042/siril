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
 * test_history_cards — the HISTORY cards in the header follow undo and redo.
 *
 * Source of the expectations: the cards say what was done to the image in the
 * file.  An operation that was undone was not done.  Most operations already
 * work this way: their card is the label of the undo entry and goes with it
 * (save_history_keywords()).  So for each operation: the cards of the file saved
 * after the undo are those from before the operation, and after the redo those
 * from before the undo.  How often an operation is named is left open.
 */

#include <criterion/criterion.h>
#include <criterion/parameterized.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"

#define W 60
#define H 48

static void setup(void) {
	session_begin(FALSE);
	initialize_profiles_and_transforms();
	for (int nb = 1; nb <= 3; nb += 2) {
		fits *f = NULL;
		cr_assert_eq(new_fit_image(&f, W, H, nb, DATA_FLOAT), 0);
		for (int c = 0; c < nb; c++)
			for (int i = 0; i < W * H; i++)
				f->fpdata[c][i] = 0.1f + 0.02f * c + 0.6f * ((i * 7919) % (W * H)) / (float)(W * H);
		f->history = g_slist_append(NULL, g_strdup("a card from before"));
		f->keywords.pixel_size_x = f->keywords.pixel_size_y = 3.76;
		f->pixelkey = TRUE;
		f->keywords.focal_length = 530.;
		f->focalkey = TRUE;
		cr_assert_eq(savefits(nb == 1 ? "mono.fit" : "rgb.fit", f), 0);
		clearfits(f);
		free(f);
	}
}

/* the cards of the file that Siril would write now, one in each line */
static gchar *cards(void) {
	cr_assert_eq(savefits("now.fit", gfit), 0);
	fits f = { 0 };
	cr_assert_eq(readfits("now.fit", &f, NULL, FALSE), 0);
	GString *s = g_string_new(NULL);
	for (GSList *l = f.history; l; l = l->next)
		g_string_append_printf(s, "%s\n", (char *)l->data);
	clearfits(&f);
	return g_string_free(s, FALSE);
}

typedef struct {
	char name[32], image[12], first[40], line[64];	/* @first: a step before, that stays */
} op_case;

static const op_case ops[] = {
	{ "mirrorx", "mono.fit", "", "mirrorx" },
	{ "mirrory", "mono.fit", "", "mirrory" },
	{ "mirrorx, colour", "rgb.fit", "", "mirrorx" },
	{ "mirrorx after a step", "mono.fit", "fmul 0.9", "mirrorx" },
	{ "second mirror", "mono.fit", "mirrorx", "mirrorx" },
	{ "icc_assign", "rgb.fit", "", "icc_assign rec2020" },
	{ "icc_remove", "rgb.fit", "icc_assign srgb", "icc_remove" },
	{ "icc_convert_to", "rgb.fit", "icc_assign srgb", "icc_convert_to rec2020" },
	{ "rotatepi", "mono.fit", "", "rotatepi" },
	{ "rotate 90", "mono.fit", "", "rotate 90" },
	{ "rotate 10", "mono.fit", "", "rotate 10" },
	{ "crop", "mono.fit", "", "crop 4 4 30 20" },
	{ "binxy", "mono.fit", "", "binxy 2" },
	{ "resample", "mono.fit", "", "resample 0.5" },
	{ "fmul", "mono.fit", "", "fmul 0.5" },
	{ "offset", "mono.fit", "", "offset 100" },
	{ "neg", "mono.fit", "", "neg" },
	{ "gauss", "mono.fit", "", "gauss 1.5" },
	{ "unsharp", "mono.fit", "", "unsharp 1 0.5" },
	{ "median", "mono.fit", "", "fmedian 3 1" },
	{ "asinh", "mono.fit", "", "asinh 10" },
	{ "mtf", "mono.fit", "", "mtf 0 0.3 1" },
	{ "ght", "mono.fit", "", "ght -D=1 -B=1 -SP=0.2" },
	{ "autostretch", "mono.fit", "", "autostretch" },
	{ "clahe", "mono.fit", "", "clahe 2 8" },
	{ "thresh", "mono.fit", "", "threshhi 40000" },
	{ "satu", "rgb.fit", "", "satu 0.5" },
	{ "rmgreen", "rgb.fit", "", "rmgreen" },
	{ "ccm", "rgb.fit", "", "ccm 0.9 0.1 0 0 1 0 0 0 1" },
	{ "fill", "mono.fit", "", "fill 100 4 4 10 10" },
	{ "rl", "mono.fit", "makepsf manual -gaussian -fwhm=2.5", "rl -iters=2" },
};
#define N_OPS G_N_ELEMENTS(ops)

static void check(const op_case *c, gboolean layered) {
	gchar *load = g_strdup_printf("load %s", c->image);
	DO(load);
	g_free(load);
	if (layered)
		DO("flis_promote -name=A");
	if (c->first[0])
		DO(c->first);
	undo_flush();
	const guint before_n = g_list_length(undo_get_stack(UNDO));
	gchar *before = cards();
	cr_assert(strstr(before, "a card from before"), "setup: %s", before);
	DO(c->line);
	cr_assert_eq(g_list_length(undo_get_stack(UNDO)), before_n + 1, "setup: %s has no undo entry", c->name);
	gchar *after = cards();
	cr_expect_str_neq(after, before, "%s: no card at all", c->name);
	cr_assert_eq(undo_display_data(UNDO), 0);
	gchar *undone = cards();
	cr_expect_str_eq(undone, before, "%s%s, after the undo the cards are:\n%s-- expected:\n%s", c->name, layered ? ", layered" : "", undone, before);
	cr_assert_eq(undo_display_data(REDO), 0);
	gchar *redone = cards();
	cr_expect_str_eq(redone, after, "%s%s, after the redo the cards are:\n%s-- expected:\n%s", c->name, layered ? ", layered" : "", redone, after);
	g_free(before); g_free(after); g_free(undone); g_free(redone);
}

ParameterizedTestParameters(history_cards, plain) {
	return cr_make_param_array(op_case, (void *)ops, N_OPS);
}
ParameterizedTest(op_case *c, history_cards, plain, .init = setup, .fini = session_end, .timeout = 60) { check(c, FALSE); }

ParameterizedTestParameters(history_cards, layered) {
	return cr_make_param_array(op_case, (void *)ops, N_OPS);
}
ParameterizedTest(op_case *c, history_cards, layered, .init = setup, .fini = session_end, .timeout = 60) { check(c, TRUE); }
