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
 *
 * Siril is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 */

/*
 * test_flis_duplicate_mask — a linked duplicate and the steps of the masks that it
 * has from its source: deleting one, undo and redo.  WRITTEN AFTER THE FIX, by its
 * author.  What is expected is what comes out in a document where the step was never
 * done.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "tests/command_session.h"
#include "tests/session_state.h"

#define N (SW * SH)
#define EPS 1e-5

static void setup(void) {
	session_begin(FALSE);
	write_start_image("below.fit", 3, 1);
	write_start_image("a.fit", 0, 1);
}
TestSuite(flis_duplicate_mask, .init = setup, .fini = session_end, .timeout = 60);

struct result {
	float px[2][3 * N];		/* of the source and of the duplicate */
	gboolean mask[2];
};
static int item[2];

static void look(struct result *r) {
	for (int k = 0; k < 2; k++) {
		const flis_layer_t *l = flis_layer_get_by_id(item[k]);
		cr_assert(l && l->fit->type == DATA_FLOAT);
		memset(r->px[k], 0, sizeof r->px[k]);
		memcpy(r->px[k], l->fit->fdata, N * l->fit->naxes[2] * sizeof(float));
		r->mask[k] = l->fit->mask != NULL;
	}
}

static void run(const char *steps) {
	gchar **v = g_strsplit(steps, "; ", -1);
	for (gchar **s = v; *s; s++)
		if (**s)
			DO("%s", *s);
	g_strfreev(v);
}

/* A layer with the steps @before, its linked duplicate with the steps @own */
static void document(const char *before, const char *own) {
	if (com.uniq && single_image_is_loaded())
		DO("close");
	run("load below.fit; flis_promote -name=Below; flis_addlayer a.fit -name=Nebula");
	item[0] = flis_active_layer()->item_id;
	run(before);
	DO("flis_duplicate %d -linked", item[0]);
	run(own);
	item[1] = flis_active_layer()->item_id;	/* what it was merged into, if it was */
}

static void expect(const struct result *want, const char *when) {
	static struct result now;
	look(&now);
	for (int k = 0; k < 2; k++) {
		const double d = largest_difference(now.px[k], want->px[k], 3 * N);
		cr_expect_lt(d, EPS, "%s: the %s is wrong by %.4f", when, k ? "duplicate" : "source", d);
		cr_expect_eq(now.mask[k], want->mask[k], "%s: the %s %s", when, k ? "duplicate" : "source",
				now.mask[k] ? "has a mask" : "has no mask");
		DO("flis_active_layer %d", item[k]);
		do_and_wait("flis_replay_check");
		const char *dev = strstr(said->str, "max deviation ");
		if (!strstr(said->str, "nothing to check"))
			cr_expect(dev && g_ascii_strtod(dev + strlen("max deviation "), NULL) < EPS, "%s, %s: %s", when,
					k ? "duplicate" : "source", said->str);
	}
}

static gint64 first_step(const char *op) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len && !id; i++)
		if (!strcmp(((nde_record *)a->pdata[i])->op_id, op))
			id = ((nde_record *)a->pdata[i])->record_id;
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: no %s", op);
	return id;
}

#define MASK "mask_from_channel -channel=0"

static void deleted(const char *before, const char *own, const char *before_without, const char *own_without) {
	static struct result want;
	document(before_without, own_without);
	look(&want);
	document(before, own);
	DO("flis_hist_delete %" G_GINT64_FORMAT, first_step("mask.from_channel"));
	expect(&want, "deleted");
	run("save doc -flis; close; load doc.fit");
	expect(&want, "saved and loaded");
}

Test(flis_duplicate_mask, deleted_no_steps_used_it) { deleted(MASK, "", "", ""); }
Test(flis_duplicate_mask, deleted_used_by_the_source) { deleted(MASK "; fmul 0.5 -mask", "", "fmul 0.5", ""); }
Test(flis_duplicate_mask, deleted_used_by_the_duplicate) { deleted(MASK, "fmul 0.5 -mask", "", "fmul 0.5"); }
Test(flis_duplicate_mask, deleted_used_by_both) {
	deleted(MASK "; fmul 0.5 -mask", "fmul 0.8; mask_invert; fmul 0.7 -mask", "fmul 0.5", "fmul 0.8; fmul 0.7");
}
Test(flis_duplicate_mask, deleted_the_duplicate_made_another_one) {
	deleted(MASK, "mask_invert; fmul 0.5 -mask; mask_from_lum; fmul 0.7 -mask", "", "fmul 0.5; mask_from_lum; fmul 0.7 -mask");
}
/* A layer above the duplicate is merged into it */
#define MERGED "; flis_addlayer below.fit -name=Top; flis_setopacity Top 0.5; flis_mergedown Top"
Test(flis_duplicate_mask, deleted_the_duplicate_was_merged) {
	deleted(MASK, "fmul 0.5 -mask" MERGED, "", "fmul 0.5" MERGED);
}

/* A duplicate that made another mask has the copied one again without that step */
Test(flis_duplicate_mask, own_mask_deleted) {
	static struct result want;
	document(MASK, "fmul 0.5 -mask");
	look(&want);
	document(MASK, "mask_from_lum; fmul 0.5 -mask");
	DO("flis_hist_delete %" G_GINT64_FORMAT, first_step("mask.from_luminance"));
	expect(&want, "deleted");
}

/* The mask or the pixels of a locked duplicate would change: refused as a whole */
static void locked(const char *own) {
	document(MASK "; fmul 0.5 -mask", own);
	DO("flis_setlocked %d on", item[1]);
	DO("flis_active_layer %d", item[0]);
	const gint64 id = first_step("mask.from_channel");
	gchar *before = everything();
	gchar *line = g_strdup_printf("flis_hist_delete %" G_GINT64_FORMAT, id);
	do_and_wait(line);
	g_free(line);
	gchar *after = everything();
	cr_expect_str_eq(after, before, "before:\n%s\nafter:\n%s", before, after);
	g_free(before);
	g_free(after);
}
Test(flis_duplicate_mask, locked_duplicate) { locked(""); }
Test(flis_duplicate_mask, locked_duplicate_used_it) { locked("fmul 0.7 -mask"); }

/* A layer mask goes in the panel only, that of a duplicate as well */
Test(flis_duplicate_mask, layer_mask_of_the_duplicate) {
	document("mask_from_channel -channel=0 -layermask=Nebula", "");
	DO("flis_clearmask %d", item[0]);
	const gint64 id = first_step("mask.from_channel");
	DO("flis_hist_delete %" G_GINT64_FORMAT, id);
	cr_expect_eq(first_step("mask.from_channel"), id, "the step is gone");
	cr_expect_not_null(flis_layer_get_by_id(item[1])->lmask, "the layer mask of the duplicate is gone");
}

/* A mask command has an undo entry with the mask only */
static void undone(const char *before, const char *mask_step, const char *own) {
	static struct result without, with;
	document(before, own);
	look(&without);
	gchar *all = g_strconcat(before, *before ? "; " : "", mask_step, NULL);
	document(all, own);
	g_free(all);
	look(&with);
	for (int turn = 1; turn < 3; turn++) {
		undo_display_data(UNDO);
		expect(&without, turn == 1 ? "undone" : "undone again");
		DO("flis_active_layer %d", item[0]);
		undo_display_data(REDO);
		expect(&with, turn == 1 ? "redone" : "redone again");
		DO("flis_active_layer %d", item[0]);
	}
}
Test(flis_duplicate_mask, first_mask_undone) { undone("", MASK, ""); }
Test(flis_duplicate_mask, change_of_the_mask_undone) { undone(MASK, "mask_invert", ""); }
