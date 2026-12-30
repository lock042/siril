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
 * test_layer_mask_edits — the layer mask when a geometry step of its layer is
 * edited in the history.
 *
 * FLIS.rst: a layer mask is "spatially the same size as fit"; a geometry step
 * turns, cuts or scales it with the pixels.  NDE.rst, "An edit is calculated
 * with the history it makes":
 *  - "A mask whose inputs differ is made again [...]  The geometry steps of the
 *    host image are part of the steps of its mask": a mask that was made from
 *    the image is what the edited list of steps gives from the beginning;
 *  - "A mask without a source (given by a script or a file) is kept if the
 *    geometry before it is unchanged. [...]  If it is only the present mask, it
 *    is removed with a message."  A mask that follows the edit is accepted too:
 *    what must not be is one that does not fit the pixels.
 * Undo of the step gives back pixels and mask as they were.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"
#include "tests/session_state.h"

enum { GIVEN, MADE };
static const char *sources[] = { "mask of a file", "mask made from the image" };

/* the step, its record, and the same step with another value */
static const struct { const char *line, *op, *other; } ops[] = {
	{ "mirrorx", "geometry.mirrorx", NULL },
	{ "mirrory", "geometry.mirrory", NULL },
	{ "rotate 90", "geometry.rotation", "rotate 180" },
	{ "rotate 20", "geometry.rotation", "rotate 35" },
	{ "crop 5 4 30 20", "geometry.crop", "crop 2 1 26 18" },
	{ "resample 2", "geometry.resample", "resample 1.5" },
	{ "binxy 2", "geometry.binning", "binxy 3" },
};
#define EACH_OP(i) for (int i = 0; i < G_N_ELEMENTS(ops); i++)

static int layer;

static void setup(void) {
	session_begin(FALSE);
	write_start_image("a.fit", 0, 1);
	write_start_image("b.fit", 1, 1);
	write_start_image("m.fit", 2, 1);
}
TestSuite(layer_mask_edits, .init = setup, .fini = session_end, .timeout = 120);

static void start(int source, const char *factor) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	layer = flis_active_layer()->item_id;
	if (factor)
		DO("fmul %s", factor);
	if (source == GIVEN)
		DO("flis_setmask B m.fit");
	else
		DO("mask_from_lum -layermask=B");
	DO("flis_active_layer B");
	cr_assert(flis_active_layer()->lmask, "setup: no layer mask");
}

typedef struct { int w, h, mw, mh, bitpix; gchar *pixels, *mask; } state;

static state now(void) {
	const flis_layer_t *l = flis_layer_get_by_id(layer);
	state s = { .w = l->fit->rx, .h = l->fit->ry, .pixels = pixels_checksum(l->fit) };
	if (l->lmask && l->lmask->data) {
		const size_t bytes = l->lmask->w * l->lmask->h * l->lmask->bitpix / 8;
		s.mw = l->lmask->w;
		s.mh = l->lmask->h;
		s.bitpix = l->lmask->bitpix;
		s.mask = checksum_of(l->lmask->data, bytes);
	}
	return s;
}

static state from_scratch(int source, const char *factor, const char *first, const char *second) {
	start(source, factor);
	if (first)
		DO("%s", first);
	if (second)
		DO("%s", second);
	return now();
}

static void expect(int source, const state *want, const char *what) {
	const state is = now();
	cr_assert(is.w == want->w && is.h == want->h && !strcmp(is.pixels, want->pixels),
			"setup: %s, %s: the pixels are not those of the edited list: %s", what, sources[source], said->str);
	if (!is.mask) {
		cr_expect(source == GIVEN, "%s, %s: it is gone", what, sources[source]);
		cr_expect(strstr(said->str, "mask"), "%s, %s: it was removed without a message: %s", what, sources[source], said->str);
		return;
	}
	cr_expect(is.mw == is.w && is.mh == is.h, "%s, %s: it has %dx%d pixels, the layer %dx%d", what, sources[source], is.mw, is.mh, is.w, is.h);
	cr_expect(!strcmp(is.mask, want->mask), "%s, %s: it does not fit the pixels", what, sources[source]);
}

#define BOTH_SOURCES(name) \
	static void name(int source); \
	Test(layer_mask_edits, given_##name) { name(GIVEN); } \
	Test(layer_mask_edits, made_##name) { name(MADE); } \
	static void name(int source)

BOTH_SOURCES(control_undo) {
	EACH_OP(i) {
		start(source, "0.9");
		gchar *before = document_text();
		DO("%s", ops[i].line);
		gchar *after = document_text();
		cr_assert_str_neq(before, after, "setup: %s does nothing", ops[i].line);
		const state s = now();
		cr_expect(s.mask && s.mw == s.w && s.mh == s.h, "%s: the mask has not the size of the layer", ops[i].line);
		cr_assert_eq(undo_display_data(UNDO), 0);
		gchar *t = document_text();
		cr_expect(!strcmp(t, before), "undo of %s gives\n%sinstead of\n%s", ops[i].line, t, before);
		g_free(t);
		cr_assert_eq(undo_display_data(REDO), 0);
		t = document_text();
		cr_expect(!strcmp(t, after), "redo of %s gives\n%sinstead of\n%s", ops[i].line, t, after);
		g_free(t);
		g_free(before);
		g_free(after);
	}
}

BOTH_SOURCES(step_deleted) {
	const state want = from_scratch(source, "0.9", NULL, NULL);
	EACH_OP(i) {
		start(source, "0.9");
		DO("%s", ops[i].line);
		DO("flis_hist_delete %" G_GINT64_FORMAT, step_of(ops[i].op, layer, 1));
		gchar *what = g_strdup_printf("%s deleted", ops[i].line);
		expect(source, &want, what);
		g_free(what);
	}
}

/* All parameters of a step, as the edit command takes them */
static gchar *params_of(const char *op) {
	gchar *text = NULL;
	const gint64 id = step_of(op, layer, 1);
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		if (r->record_id == id)
			text = g_strdup(r->params);
	}
	g_ptr_array_unref(a);
	cr_assert(text, "setup: %s has no parameters", op);
	return text;
}

BOTH_SOURCES(step_edited) {
	EACH_OP(i) {
		if (!ops[i].other)
			continue;
		const state want = from_scratch(source, "0.9", ops[i].other, NULL);
		gchar *params = params_of(ops[i].op);
		start(source, "0.9");
		DO("%s", ops[i].line);
		DO("flis_amend %" G_GINT64_FORMAT " %s", step_of(ops[i].op, layer, 1), params);
		gchar *what = g_strdup_printf("%s edited to %s", ops[i].line, ops[i].other);
		expect(source, &want, what);
		g_free(what);
		g_free(params);
	}
}

/* The geometry stays, the pixels before it change */
BOTH_SOURCES(earlier_step_edited) {
	EACH_OP(i) {
		const state want = from_scratch(source, "0.6", ops[i].line, NULL);
		start(source, "0.9");
		DO("%s", ops[i].line);
		DO("flis_amend %" G_GINT64_FORMAT " coeff=0.6", step_of("arith.fmul", layer, 1));
		gchar *what = g_strdup_printf("the step before %s edited", ops[i].line);
		expect(source, &want, what);
		cr_expect(now().mask, "%s, %s: it is gone although the geometry is the same", what, sources[source]);
		g_free(what);
	}
}

/* A crop that is not in the middle, before and after each of the others.  The
 * step of resample holds the size that it gives, not the factor. */
BOTH_SOURCES(steps_reordered) {
	EACH_OP(i) {
		if (!strcmp(ops[i].op, "geometry.crop"))
			continue;
		const char *crop = "crop 3 2 20 15";
		const state want = from_scratch(source, "0.9", crop, strcmp(ops[i].op, "geometry.resample") ? ops[i].line : "resample -width=96");
		start(source, "0.9");
		DO("%s", ops[i].line);
		DO("%s", crop);
		DO("flis_hist_move %" G_GINT64_FORMAT " -before=%" G_GINT64_FORMAT, step_of("geometry.crop", layer, 1), step_of(ops[i].op, layer, 1));
		gchar *what = g_strdup_printf("%s moved behind a crop", ops[i].line);
		expect(source, &want, what);
		g_free(what);
	}
}

/* Several geometry steps, the first is deleted */
BOTH_SOURCES(first_of_two_deleted) {
	EACH_OP(i) {
		const state want = from_scratch(source, "0.9", "mirrory", NULL);
		start(source, "0.9");
		DO("%s", ops[i].line);
		DO("mirrory");
		DO("flis_hist_delete %" G_GINT64_FORMAT, step_of(ops[i].op, layer, 1));
		gchar *what = g_strdup_printf("%s before mirrory deleted", ops[i].line);
		expect(source, &want, what);
		g_free(what);
	}
}

/* The same with other things around it: the step is the first one of the layer,
 * the document was closed and opened, there is a duplicate of the layer,
 * another layer is active, the mask is switched off */
enum { FIRST_STEP, OPENED_AGAIN, DUPLICATED, OTHER_ACTIVE, MASK_OFF, N_AROUND };
static const char *around[] = { "the first step of the layer", "opened again", "with a duplicate of the layer", "another layer is active", "the mask is switched off" };

BOTH_SOURCES(step_deleted_in_other_situations) {
	for (int k = 0; k < N_AROUND; k++)
		EACH_OP(i) {
			const char *factor = k == FIRST_STEP ? NULL : "0.9";
			start(source, factor);
			const state want = now();
			DO("%s", ops[i].line);
			if (k == OPENED_AGAIN) {
				DO("save d -flis");
				DO("close");
				DO("load d.fit");
				DO("flis_active_layer B");
				layer = flis_active_layer()->item_id;
			} else if (k == DUPLICATED)
				DO("flis_duplicate B");
			else if (k == OTHER_ACTIVE)
				DO("flis_active_layer A");
			else if (k == MASK_OFF)
				DO("flis_setmaskactive B off");
			DO("flis_hist_delete %" G_GINT64_FORMAT, step_of(ops[i].op, layer, 1));
			gchar *what = g_strdup_printf("%s deleted, %s", ops[i].line, around[k]);
			expect(source, &want, what);
			g_free(what);
		}
}
