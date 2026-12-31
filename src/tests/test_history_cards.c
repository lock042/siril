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
#include "io/fits_keywords.h"
#include "core/nde/nde_replay.h"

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

/* ---- the order of the cards --------------------------------------------------
 *
 * "All in the order in which it was done" (io/fits_keywords.c), where done means the
 * order of the steps in the history: a step that was put before others is named
 * before them, and a card that is no step stays where it was between the steps that
 * were there when it was written.  So a card of the image stands before a step only if
 * it is older than that step and than all steps after it (nde_record.cards_before).
 * The lists are written down here by hand from this rule. */

struct card_step {
	guint older;		/* so many cards of the image were there */
	const char *text;	/* its cards, one in each line */
};

/* What an entry of undo is about: the steps @first to @last, counted from 1, or
 * with @label something that is no step */
struct card_entry { int first, last; const char *label; guint older; gboolean of_script; };

struct card_order {
	const char *what;
	const char *own;		/* the cards of the image */
	struct card_step steps[8];
	struct card_entry undo[5];	/* the oldest first */
	const char *wanted, *others;	/* all, and those that are no steps */
	guint before[8];		/* so many of @others are before the step */
};

#define ALL G_MAXUINT
static const struct card_order orders[] = {
	{ "nothing inserted", "a b c", { { 1, "S1" }, { 1, "S2" }, { 2, "S3" }, { 3, "S4" } }, { { 0 } }, "a S1 S2 b S3 c S4", "a b c", { 1, 1, 2, 3 } },
	{ "one inserted before all", "a b c", { { 3, "new" }, { 1, "S1" }, { 2, "S2" } }, { { 0 } }, "a new S1 b S2 c", "a b c", { 1, 1, 2 } },
	{ "inserted at two places", "a b c", { { 3, "new1" }, { 1, "S1" }, { 3, "new2" }, { 2, "S2" }, { 3, "S3" } }, { { 0 } },
		"a new1 S1 b new2 S2 c S3", "a b c", { 1, 1, 2, 2, 3 } },
	/* the step that says where they belong is not the next one, and not the last one */
	{ "several inserted, one after the other", "a b c d", { { 2, "new1" }, { 4, "new2" }, { 3, "new3" }, { 0, "S1" }, { 4, "S2" } }, { { 0 } },
		"new1 new2 new3 S1 a b c d S2", "a b c d", { 0, 0, 0, 0, 4 } },
	{ "older than nothing: from a file without the number", "a b", { { ALL, "S1" }, { ALL, "S2" } }, { { 0 } }, "a b S1 S2", "a b", { 2, 2 } },
	{ "the same before a numbered one", "a b", { { ALL, "S1" }, { 1, "S2" }, { ALL, "S3" } }, { { 0 } }, "a S1 S2 b S3", "a b", { 1, 1, 2 } },
	{ "a script with several cards", "a b c", { { 3, "P1\nP2" }, { 1, "S1" }, { 2, "Q1\nQ2\nQ3" } }, { { 0 } }, "a P1 P2 S1 b Q1 Q2 Q3 c", "a b c",
		{ 1, 1, 2 } },
	/* with undo: the steps are reached in parts, but one that is not reached yet counts, too */
	{ "undo entries of steps", "a b c", { { 3, "new" }, { 3, "S1" }, { 1, "S2" }, { 2, "S3" } }, { { 1, 1 }, { 2, 2 }, { 3, 4 } }, "a new S1 S2 b S3 c",
		"a b c", { 1, 1, 1, 2 } },
	{ "undo entries that are no steps", "a b c", { { 2, "new" }, { 1, "S1" }, { 2, "S2" }, { 3, "S3" } },
		{ { 1, 2 }, { 0, 0, "L1", 2 }, { 3, 3 }, { 0, 0, "L2", 2 }, { 4, 4 } }, "a new S1 b L1 S2 L2 c S3", "a b L1 L2 c", { 1, 1, 3, 5 } },
	/* a script has the cards itself, and an entry without a text says nothing */
	{ "undo entries of a script", "a b", { { 2, "new" }, { 1, "P1\nP2" }, { 2, "S1" } }, { { 1, 1 }, { 0, 0, "my filter", 1, TRUE }, { 2, 2 }, { 0, 0, "", 2 } },
		"a new P1 P2 b S1", "a b", { 1, 1, 2 } },
};

static gchar *joined(const GSList *cards) {
	GString *s = g_string_new(NULL);
	for (const GSList *l = cards; l; l = l->next)
		g_string_append_printf(s, "%s%s", s->len ? " " : "", (const char *)l->data);
	return g_string_free(s, FALSE);
}

Test(history_cards, the_order_of_steps_and_other_cards, .init = setup, .fini = session_end, .timeout = 30) {
	for (guint c = 0; c < G_N_ELEMENTS(orders); c++) {
		const struct card_order *o = &orders[c];
		DO("load mono.fit");
		undo_flush();
		nde_history_attach(NULL);
		g_slist_free_full(gfit->history, g_free);
		gfit->history = NULL;
		gchar **own = g_strsplit(o->own, " ", -1);
		for (int i = 0; own[i]; i++)
			gfit->history = g_slist_append(gfit->history, g_strdup(own[i]));
		gint64 id[8] = { 0 };
		guint n = 0;
		for (; n < 8 && o->steps[n].text; n++) {
			nde_record *r = nde_record_new();
			r->op_id = g_strdup("test.step");
			r->summary = g_strdup("not this");
			r->cards = g_strdup(o->steps[n].text);
			r->cards_before = o->steps[n].older;
			id[n] = nde_history_append(r);
		}
		for (int i = 0; i < 5 && (o->undo[i].first || o->undo[i].label); i++) {
			const struct card_entry *e = &o->undo[i];
			historic *h = g_new0(historic, 1);
			h->mask_fd = -1;
			h->nde_record_id = e->first ? id[e->first - 1] : 0;
			h->nde_record_id_last = e->last > e->first ? id[e->last - 1] : 0;
			g_strlcpy(h->history, e->label ? e->label : "not this", sizeof h->history);
			h->cards_before = e->older;
			h->nde_script_step = e->of_script ? 7 : 0;
			com.uniq->undo_stack = g_list_prepend(com.uniq->undo_stack, h);
		}
		GSList *l = history_cards_new(gfit);
		gchar *is = joined(l);
		cr_expect_str_eq(is, o->wanted, "%s: the cards are \"%s\", expected \"%s\"", o->what, is, o->wanted);
		g_slist_free_full(l, g_free);
		g_free(is);

		/* as it is written to a file with the history */
		GPtrArray *steps = nde_history_snapshot(NULL);
		cr_assert_eq(steps->len, n, "setup: %u steps", steps->len);
		l = history_cards_beside(steps);
		is = joined(l);
		cr_expect_str_eq(is, o->others, "%s: the cards beside the steps are \"%s\", expected \"%s\"", o->what, is, o->others);
		for (guint i = 0; i < n; i++) {
			const guint before = ((nde_record *)steps->pdata[i])->cards_before;
			cr_expect_eq(before, o->before[i], "%s: %u other cards before step %u, expected %u", o->what, before, i + 1, o->before[i]);
		}
		g_ptr_array_unref(steps);
		g_slist_free_full(l, g_free);
		g_free(is);
		g_strfreev(own);
		g_list_free_full(com.uniq->undo_stack, g_free);
		com.uniq->undo_stack = NULL;
	}
}

/* The same with commands: a step inserted before others, and a profile assigned by a script file, which is no
 * step and has no undo entry.  The cards belong to the lowest layer, the steps are those of the other one */
static void wait_for_edit(void) {
	while (processing_is_reserved_for_replay() || processing_is_job_active())
		g_usleep(300);
	run_idles();
}

Test(history_cards, a_step_inserted_before_others, .init = setup, .fini = session_end, .timeout = 30) {
	DO("load rgb.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer rgb.fit -name=B");
	DO("fmul 0.9");
	com.script = TRUE;
	DO("icc_assign srgb");
	com.script = FALSE;
	DO("offset 100");
	gchar *l[2] = { NULL, NULL }, *at = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id("arith.fmul"));
	for (int i = 0; i < 2; i++) {
		if (i) {
			DO(at);
			wait_for_edit();
			DO("neg");
			DO("flis_editat done");
			wait_for_edit();
		}
		GSList *c = history_cards_new(((flis_layer_t *)com.uniq->layers->data)->fit);
		GString *t = g_string_new(NULL);
		for (GSList *k = c; k; k = k->next)
			g_string_append_printf(t, "%.8s\n", (const char *)k->data);
		l[i] = g_string_free(t, FALSE);
		g_slist_free_full(c, g_free);
	}
	cr_expect_str_eq(l[0], "a card f\nAdd laye\nScalar m\nAssigned\nOffset: \n", "before: %s", l[0]);
	cr_expect_str_eq(l[1], "a card f\nAdd laye\nNegative\nScalar m\nAssigned\nOffset: \n", "with the inserted step: %s", l[1]);
	g_free(l[0]);
	g_free(l[1]);
	g_free(at);
}

/* E6.  The same on the lowest layer, which has the cards: those from the file come first, the profile stays between
 * the steps where it was, the inserted step is where the history has it.  Also after a later step was undone and
 * done again, and in a file that is opened again */
#define FROM_FILE "a card f\n"

/* the beginnings of all cards of the document */
static gchar *all_cards(void) {
	GSList *c = history_cards_new(((flis_layer_t *)com.uniq->layers->data)->fit);
	GString *t = g_string_new(NULL);
	for (GSList *k = c; k; k = k->next)
		g_string_append_printf(t, "%.8s\n", (const char *)k->data);
	g_slist_free_full(c, g_free);
	return g_string_free(t, FALSE);
}

static void expect_cards(const char *wanted, const char *when) {
	gchar *is = all_cards();
	cr_expect_str_eq(is, wanted, "%s, the cards are\n%s-- expected:\n%s", when, is, wanted);
	g_free(is);
}

/* neg is inserted before the step called @op; @end: "done" or "cancel" */
static void insert_on_the_lowest_layer(const char *op, const char *end, const char *wanted) {
	DO("load rgb.fit");
	DO("flis_promote -name=A");
	DO("fmul 0.9");
	com.script = TRUE;
	DO("icc_assign srgb");
	com.script = FALSE;
	DO("offset 100");
	expect_cards(FROM_FILE "Scalar m\nAssigned\nOffset: \n", "setup");
	gchar *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id(op));
	DO(line);
	wait_for_edit();
	g_free(line);
	DO("neg");
	line = g_strdup_printf("flis_editat %s", end);
	DO(line);
	wait_for_edit();
	g_free(line);
	expect_cards(wanted, end);
	DO("mirrorx");
	cr_assert_eq(undo_display_data(UNDO), 0);
	expect_cards(wanted, "a later step undone");
	cr_assert_eq(undo_display_data(REDO), 0);
	gchar *later = g_strdup_printf("%sMirror X\n", wanted);
	expect_cards(later, "a later step done again");
	DO("save doc -flis");
	DO("close");
	DO("load doc.fit");
	expect_cards(later, "saved and opened");
	g_free(later);
}

Test(history_cards, a_step_inserted_before_the_first_of_the_lowest_layer, .init = setup, .fini = session_end, .timeout = 30) {
	insert_on_the_lowest_layer("arith.fmul", "done", FROM_FILE "Negative\nScalar m\nAssigned\nOffset: \n");
}
/* the profile was there when it was inserted */
Test(history_cards, a_step_inserted_before_a_later_one_of_the_lowest_layer, .init = setup, .fini = session_end, .timeout = 30) {
	insert_on_the_lowest_layer("arith.offset", "done", FROM_FILE "Scalar m\nAssigned\nNegative\nOffset: \n");
}
Test(history_cards, control_a_cancelled_insertion_on_the_lowest_layer, .init = setup, .fini = session_end, .timeout = 30) {
	insert_on_the_lowest_layer("arith.fmul", "cancel", FROM_FILE "Scalar m\nAssigned\nOffset: \n");
}

/* ---- batch 20 ----------------------------------------------------------------
 *
 * 5.  While steps are inserted, the image shown is the one from an earlier step of the same file: "dumpheader", and the
 * window with the header, which shows the same text, have the keywords and the cards of this file.  Which steps
 * are named there is left open.  After "done" and "cancel" the header is as before */
static gchar *shown_header(void) {
	do_command("dumpheader");
	return g_strdup(said->str);
}

/* with single spaces, as a number is written with or without a point, and without the time when the text was made */
static gchar *shown_header_narrow(void) {
	gchar *h = shown_header(), *to = h;
	for (const gchar *from = h; *from; from++)
		if (*from != ' ' || from[1] != ' ')
			*to++ = *from;
	*to = '\0';
	char *date = strstr(h, "\nDATE "), *next = date ? strchr(date + 1, '\n') : NULL;
	if (next)
		memmove(date, next, strlen(next) + 1);
	return h;
}

static void expect_of_the_file(const char *when) {
	gchar *h = shown_header();
	cr_expect(strstr(h, "FOCALLEN=                 530."), "%s, the header has no FOCALLEN:\n%s", when, h);
	cr_expect(strstr(h, "HISTORY a card from before"), "%s, the header lacks the HISTORY card of the file:\n%s", when, h);
	g_free(h);
}

/* @open: whether the header is looked at while the insertion point is open */
static void header_with_an_insertion_point(const char *layers, const char *work, const char *end, gboolean open) {
	gchar **l = g_strsplit(layers, "; ", -1);
	for (int i = 0; l[i]; i++)
		DO(l[i]);
	g_strfreev(l);
	DO("fmul 0.9");
	DO("offset 100");
	expect_of_the_file("setup");
	gchar *before = shown_header_narrow();
	gchar *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id("arith.offset"));
	DO(line);
	wait_for_edit();
	g_free(line);
	if (open)
		expect_of_the_file("the insertion point is open");
	DO(work);
	if (open)
		expect_of_the_file("a step was inserted");
	line = g_strdup_printf("flis_editat %s", end);
	DO(line);
	wait_for_edit();
	g_free(line);
	if (open)
		return;
	gchar *after = shown_header_narrow();
	cr_expect_str_eq(after, before, "after \"%s\" the header is\n%s-- before it was\n%s", end, after, before);
	g_free(before);
	g_free(after);
}
#define HEADER(name, ...) \
	Test(history_cards, name, .init = setup, .fini = session_end, .timeout = 30) { header_with_an_insertion_point(__VA_ARGS__); }
#define LOWEST "load rgb.fit; flis_promote -name=A; flis_addlayer mono.fit -name=B; flis_active_layer A"
HEADER(header_while_steps_are_inserted_on_the_lowest_layer, LOWEST, "neg", "done", TRUE)
HEADER(header_while_a_crop_is_inserted_on_the_lowest_layer, LOWEST, "crop 2 2 40 40", "done", TRUE)
HEADER(header_while_steps_are_inserted_on_the_upper_layer, "load mono.fit; flis_promote -name=A; flis_addlayer rgb.fit -name=B", "neg", "done", TRUE)
HEADER(header_while_steps_are_inserted_on_a_plain_image, "load rgb.fit", "neg", "done", TRUE)
HEADER(control_header_after_an_insertion, LOWEST, "neg", "done", FALSE)
HEADER(control_header_after_a_cancelled_insertion, LOWEST, "neg", "cancel", FALSE)

/* A change of the header is no step of the history, so an insertion point must not take it back without a word: either the
 * command is refused with a message and the header stays as it is, or the change is there after "done" and after "cancel",
 * also in a file that is opened again */
struct header_edit {
	const char *line;
	const char *there, *gone;	/* what the header has then, and what it has not any more */
};
static const struct header_edit key_changed = { "update_key FOCALLEN 600", "FOCALLEN= 600", "FOCALLEN= 530" },
	key_added = { "update_key OBJECT M31", "OBJECT = 'M31", NULL },
	own_key_added = { "update_key MYKEY 7", "MYKEY = 7", NULL },	/* one that Siril does not know */
	key_deleted = { "update_key -delete FOCALLEN", NULL, "FOCALLEN=" },
	solution_removed = { "addwcs", NULL, "CRVAL1 =" };

static const struct { const char *name, *open, *select; } images_edited[] = {
	{ "lowest layer", LOWEST, "flis_active_layer A" },
	{ "upper layer", "load mono.fit; flis_promote -name=A; flis_addlayer rgb.fit -name=B", "flis_active_layer B" },
	{ "plain image", "load rgb.fit", NULL },
};

static void expect_edited(const struct header_edit *e, const char *image, const char *end, const char *when) {
	gchar *h = shown_header_narrow();
	cr_expect(!e->there || strstr(h, e->there), "%s, \"%s\" succeeded, %s, %s: the header has no \"%s\":\n%s", image, e->line, end, when, e->there, h);
	cr_expect(!e->gone || !strstr(h, e->gone), "%s, \"%s\" succeeded, %s, %s: the header has \"%s\":\n%s", image, e->line, end, when, e->gone, h);
	g_free(h);
}

/* @end: "done", "cancel" or NULL, without an insertion point */
static void edit_header(const struct header_edit *e, int image, const char *end) {
	const char *name = images_edited[image].name, *how = end ? end : "no insertion";
	gchar **l = g_strsplit(images_edited[image].open, "; ", -1);
	for (int i = 0; l[i]; i++)
		DO(l[i]);
	g_strfreev(l);
	DO("fmul 0.9");
	DO("offset 100");
	gchar *before = shown_header_narrow(), *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id("arith.offset"));
	cr_assert(!e->gone || strstr(before, e->gone), "setup: no %s in\n%s", e->gone, before);
	cr_assert(!e->there || !strstr(before, e->there), "setup: %s in\n%s", e->there, before);
	if (end) {
		DO(line);
		wait_for_edit();
	}
	g_free(line);
	gchar *open = shown_header_narrow();
	const gboolean refused = do_command(e->line) != CMD_OK;
	if (refused) {
		cr_expect(end, "%s, \"%s\" is refused without an insertion point: %s", name, e->line, said->str);
		gchar *text = g_strdup(said->str), *now = shown_header_narrow();
		gchar *rest = strchr(text, '\n');	/* the first line names the command */
		cr_expect(rest && *g_strstrip(rest), "%s, \"%s\" is refused without a message", name, e->line);
		cr_expect_str_eq(now, open, "%s, \"%s\" was refused, but the header has changed:\n%s", name, e->line, now);
		g_free(text);
		g_free(now);
	}
	if (end) {
		DO("neg");
		line = g_strdup_printf("flis_editat %s", end);
		DO(line);
		wait_for_edit();
		g_free(line);
	}
	if (refused) {
		gchar *now = shown_header_narrow();
		cr_expect_str_eq(now, before, "%s, \"%s\" was refused, but after \"%s\" the header has changed:\n%s", name, e->line, how, now);
		g_free(now);
	} else {
		expect_edited(e, name, how, "in the image");
		DO(images_edited[image].select ? "save doc -flis" : "save doc");
		DO("close");
		DO("load doc.fit");
		if (images_edited[image].select)
			DO(images_edited[image].select);
		update_fits_header(gfit);	/* a layered file has no text of the header after it was opened */
		expect_edited(e, name, how, "saved and opened");
	}
	DO("close");
	g_free(before);
	g_free(open);
}
#define EDITED(name, edit) \
	Test(history_cards, name##_at_an_insertion_point_of_the_lowest_layer, .init = setup, .fini = session_end, .timeout = 30) { \
		edit_header(&edit, 0, "done"); edit_header(&edit, 0, "cancel"); } \
	Test(history_cards, name##_at_an_insertion_point_of_the_upper_layer, .init = setup, .fini = session_end, .timeout = 30) { \
		edit_header(&edit, 1, "done"); edit_header(&edit, 1, "cancel"); } \
	Test(history_cards, name##_at_an_insertion_point_of_a_plain_image, .init = setup, .fini = session_end, .timeout = 30) { \
		edit_header(&edit, 2, "done"); edit_header(&edit, 2, "cancel"); } \
	Test(history_cards, control_##name##_without_an_insertion_point, .init = setup, .fini = session_end, .timeout = 30) { \
		for (int i = 0; i < 3; i++) edit_header(&edit, i, NULL); }
EDITED(keyword_changed, key_changed)
EDITED(keyword_added, key_added)
EDITED(unknown_keyword_added, own_key_added)
EDITED(keyword_deleted, key_deleted)

/* The same with the plate solution, which belongs to the header, too: "addwcs" without a file removes it */
static void add_solution(void) {
	static const struct { const char *key; double value; } keys[] = { { "CRVAL1", 80. }, { "CRVAL2", 41. }, { "CRPIX1", 30.5 }, { "CRPIX2", 24.5 },
		{ "CD1_1", -3e-4 }, { "CD1_2", 1e-5 }, { "CD2_1", 1e-5 }, { "CD2_2", 3e-4 }, { "EQUINOX", 2000. } };
	fitsfile *f;
	int status = 0;
	fits_open_file(&f, "rgb.fit", READWRITE, &status);
	fits_update_key(f, TSTRING, "CTYPE1", "RA---TAN", "", &status);
	fits_update_key(f, TSTRING, "CTYPE2", "DEC--TAN", "", &status);
	for (guint i = 0; i < G_N_ELEMENTS(keys); i++) {
		double v = keys[i].value;
		fits_update_key(f, TDOUBLE, keys[i].key, &v, "", &status);
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the plate solution");
}
Test(history_cards, plate_solution_removed_at_an_insertion_point, .init = setup, .fini = session_end, .timeout = 30) {
	add_solution();
	edit_header(&solution_removed, 0, "done");
	edit_header(&solution_removed, 0, "cancel");
}
Test(history_cards, control_plate_solution_removed_without_an_insertion_point, .init = setup, .fini = session_end, .timeout = 30) {
	add_solution();
	edit_header(&solution_removed, 0, NULL);
}

/* 8.  A layered file that is opened again shows the keywords of each layer, and with the lowest layer the HISTORY card of the file it was
 * made from, as before it was saved: "dumpheader" has them at once, and after another layer was selected.  Which steps are named
 * is left open, as in 5.  @layers: 0 for a plain image */
static void set_object(const char *file, const char *object) {
	fitsfile *f;
	int status = 0;
	fits_open_file(&f, file, READWRITE, &status);
	fits_update_key(f, TSTRING, "OBJECT", (void *)object, "", &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: the keyword in %s", file);
}

static void expect_header_of(const char *object, gboolean card, const char *when) {
	gchar *h = shown_header_narrow(), *key = g_strdup_printf("OBJECT = '%s", object);
	const char *lines[] = { key, "FOCALLEN= 530", "XPIXSZ = 3.76", card ? "HISTORY a card from before" : key };
	for (guint i = 0; i < G_N_ELEMENTS(lines); i++)
		cr_expect(strstr(h, lines[i]), "%s, the header has no \"%s\":\n%s", when, lines[i], h);
	g_free(key);
	g_free(h);
}

static void header_after_opening(int layers) {
	set_object("rgb.fit", "M31");
	set_object("mono.fit", "M57");
	DO("load rgb.fit");
	if (layers)
		DO("flis_promote -name=A");
	DO("fmul 0.9");
	expect_header_of("M31", TRUE, "setup");
	if (layers == 2) {
		DO("flis_addlayer mono.fit -name=B");
		expect_header_of("M57", FALSE, "setup, upper layer");
	}
	DO(layers ? "save doc -flis" : "save doc");
	DO("close");
	DO("load doc.fit");
	if (layers)
		cr_assert_eq(g_slist_length(com.uniq->layers), layers, "setup: the layers");
	/* which layer is selected after opening is not the matter here */
	const gboolean lowest = !layers || flis_active_layer() == com.uniq->layers->data;
	expect_header_of(lowest ? "M31" : "M57", lowest, "opened");
	if (layers == 2) {
		DO("flis_active_layer B");
		expect_header_of("M57", FALSE, "upper layer selected");
		DO("flis_active_layer A");
		expect_header_of("M31", TRUE, "lowest layer selected again");
	}
}
Test(history_cards, header_after_a_file_with_one_layer_is_opened, .init = setup, .fini = session_end, .timeout = 30) { header_after_opening(1); }
Test(history_cards, header_after_a_file_with_two_layers_is_opened, .init = setup, .fini = session_end, .timeout = 30) { header_after_opening(2); }
Test(history_cards, control_header_after_a_plain_file_is_opened, .init = setup, .fini = session_end, .timeout = 30) { header_after_opening(0); }

/* ---- batch 20, written after the fixes ------------------------------------ */

static guint times_in(const char *text, const char *what) {
	guint n = 0;
	for (const char *p = text; (p = strstr(p, what)); p++)
		n++;
	return n;
}

static void expect_one_card(const char *when) {
	gchar *h = shown_header();
	cr_expect_eq(times_in(h, "HISTORY a card from before"), 1, "%s, the card of the file is there %u times:\n%s", when, times_in(h, "HISTORY a card from before"), h);
	cr_expect_leq(times_in(h, "HISTORY Multiply"), 1, "%s, a step is named twice:\n%s", when, h);
	g_free(h);
}

/* A change of a keyword leaves the cards of the file in the header that is shown, each once, also in the saved file */
static void cards_after_a_keyword(const char *line, const char *file, const char *save) {
	DO("load rgb.fit");
	if (strstr(save, "-flis"))
		DO("flis_promote -name=A");
	DO(file);
	expect_one_card("a step");
	DO(line);
	expect_one_card("the keyword");
	DO("offset 100");
	expect_one_card("the next step");
	DO(save);
	expect_one_card("saved");
	DO("close");
	DO("load doc.fit");
	expect_one_card("opened");
	DO(line);
	expect_one_card("opened, the keyword");
	DO(save);
	DO("close");
	DO("load doc.fit");
	expect_one_card("opened again");
}
Test(history_cards, keyword_changed_plain_image_keeps_its_cards, .init = setup, .fini = session_end, .timeout = 30) {
	cards_after_a_keyword("update_key OBJECT M31", "fmul 0.9", "save doc"); }
Test(history_cards, keyword_changed_layered_image_keeps_its_cards, .init = setup, .fini = session_end, .timeout = 30) {
	cards_after_a_keyword("update_key OBJECT M31", "fmul 0.9", "save doc -flis"); }

/* Layers that were made in other ways have the text of the header, too */
Test(history_cards, header_of_new_layers, .init = setup, .fini = session_end, .timeout = 30) {
	DO("load rgb.fit");
	DO("flis_promote -name=A");
	DO("fmul 0.9");
	DO("flis_duplicate A");
	gchar *h = shown_header();
	cr_expect(strstr(h, "FOCALLEN=                 530."), "duplicated: %s", h);	/* the card belongs to the source */
	g_free(h);
	DO("flis_flatten");
	expect_of_the_file("flattened");
}

/* 5.  The insertion point is before a step of a layer that was merged since: its own header is shown */
Test(history_cards, header_while_steps_are_inserted_on_a_merged_layer, .init = setup, .fini = session_end, .timeout = 30) {
	set_object("rgb.fit", "M31");
	set_object("mono.fit", "M57");
	DO("load mono.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer rgb.fit -name=B");
	DO("fmul 0.9");
	DO("offset 100");
	DO("flis_flatten");
	gchar *before = shown_header_narrow(), *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id("arith.offset"));
	DO(line);
	wait_for_edit();
	g_free(line);
	expect_header_of("M31", TRUE, "the insertion point is open");
	DO("neg");
	DO("flis_editat cancel");
	wait_for_edit();
	gchar *after = shown_header_narrow();
	cr_expect_str_eq(after, before, "cancelled, the header is\n%s-- before it was\n%s", after, before);
	g_free(before);
	g_free(after);
}

/* 7.  Plate solving is allowed at an insertion point, with a warning, as a colour calibration can be inserted then.  The image is
 * flat, so it ends for want of stars, before it needs a catalogue */
Test(history_cards, plate_solving_at_an_insertion_point_is_not_refused, .init = setup, .fini = session_end, .timeout = 30) {
	DO("load rgb.fit");
	DO("fill 9000");
	DO("offset 1000");
	DO("neg");
	for (int open = 0; open < 2; open++) {
		if (open) {
			gchar *line = g_strdup_printf("flis_editat %" G_GINT64_FORMAT, step_id("arith.neg"));
			DO(line);
			wait_for_edit();
			g_free(line);
		}
		do_command("platesolve 80,41 -focal=530 -pixelsize=3.76 -catalog=nomad");
		waiting_for_thread();
		run_idles();
		cr_expect(strstr(said->str, "Plate solving image from"), "not started: %s", said->str);
		cr_expect(!strstr(said->str, "cannot be done while"), "refused: %s", said->str);
		cr_expect_eq(!!strstr(said->str, "not kept when the insertion"), open, "the warning: %s", said->str);
	}
}
