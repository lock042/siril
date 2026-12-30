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
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/masks.h"
#include "core/nde/nde_replay.h"
#include "core/processing.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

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
};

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

static void setup(void) {
	static const struct { const char *name; int seed, channels; } images[] = {
		{ "a.fit", 0, 3 }, { "b.fit", 1, 3 }, { "c.fit", 2, 3 }, { "mono.fit", 3, 1 }, { "mono2.fit", 2, 1 }, { "mono3.fit", 1, 1 } };
	session_begin(FALSE);
	for (guint i = 0; i < G_N_ELEMENTS(images); i++) {
		write_start_image(images[i].name, images[i].seed, images[i].channels);
		add_keywords(images[i].name, 500. + i);
	}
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

/* One command, also undo and redo; TRUE if it was carried out */
static gboolean carry_out(const char *text) {
	gchar *line = expand(text);
	const gboolean script = line[0] == '!';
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
		waiting_for_thread();
		while (processing_is_reserved_for_replay() || processing_is_job_active())
			g_usleep(300);
		run_idles();
	} else {
		com.script = script;
		r = do_and_wait(line + script);
		com.script = FALSE;
	}
	g_free(line);
	return !r && !strstr(said->str, "failed") && !strstr(said->str, "not carried out")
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
	g_string_append_printf(t, "canvas %u x %u\n", com.uniq->canvas_w, com.uniq->canvas_h);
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
				f->mask ? f->mask_active : 0, f->mask ? y->pmask_item_id : 0, lm,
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
			cr_expect_lt(by, 2e-5, "%s: layer %d is wrong by %g", when, i + 1, by);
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
	return r || strstr(said->str, "failed");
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
		cr_expect_lt(worst, 2e-5, "%s: '%s' is wrong by %g after another edit", when, y->layer_name, worst);
	}
	expect_replay("after another edit");
}

static void check(const struct sequence *q) {
	struct seen wanted = { 0 }, other = { 0 };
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
	const gboolean history = !done || !q->other_history;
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
SEQ(merged_rotated_merged_step_deleted, .before = AB MERGE_TWICE("rotate 90; "), .edit = "flis_hist_delete #arith.fmul",
	.wanted = "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; " MERGE_TWICE("rotate 90; "), .end = RIGHT)
MERGES(merged_cropped_merged, "crop 2 3 25 20; ")
MERGES(merged_binned_merged, "binxy 2; ")
MERGES(merged_mirrored_and_changed_merged, "fmul 0.9; mirrorx; ")
MERGES(control_merged_changed_merged, "fmul 0.9; ")
SEQ(merged_rotated, .before = AB "flis_setopacity B 0.5; flis_flatten; rotate 90", .edit = AMENDED,
	.wanted = AB_CHANGED "flis_setopacity B 0.5; flis_flatten; rotate 90", .end = RIGHT)

/* The merge is taken back: its layers are there again, also with what was done to the canvas since */
#define UNMERGED(name, canvas, ...) \
	SEQ(name, .before = AB "flis_flatten; " canvas, .edit = "flis_hist_delete #document.flatten", .wanted = AB canvas, .end = RIGHT, __VA_ARGS__)
UNMERGED(unmerged, "")
/* one of the layers was the result of another merge */
SEQ(unmerged_second_merge, .before = AB "flis_flatten; flis_addlayer c.fit -name=C; flis_flatten", .edit = "flis_hist_delete #document.flatten:2",
	.wanted = AB "flis_flatten; flis_addlayer c.fit -name=C", .end = RIGHT)
UNMERGED(unmerged_canvas_resized, "flis_canvas_resize -w=60 -h=50 -dx=6 -dy=7")
UNMERGED(unmerged_canvas_cropped, "flis_canvas_crop 4 3 30 25")
/* the pixels of the merged image were turned, too, and its steps go with it: so either all is turned, or
 * nothing is and the history has no such step */
UNMERGED(unmerged_canvas_turned, "flis_canvas_rotate 90 -layers", .or_wanted = AB)
UNMERGED(unmerged_canvas_turned_over, "flis_canvas_rotate 180 -layers", .or_wanted = AB)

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
	"flis_addgroup -name=G; flis_setgroup A G; flis_setgroup B G; "
#define UNMERGED_MASK(name, merge, op, off, later) \
	SEQ(name, .before = WITH_MASK(0, off) merge later, .edit = "flis_hist_delete #" op, \
		.after = "flis_amend #mask.from_channel channel=1|autostretch=0|invert=0|bitpix=8", .wanted = WITH_MASK(1, off), .end = RIGHT)
#define UNMERGED_MASKS(name, merge, op) \
	UNMERGED_MASK(name##_mask_on, merge, op, "", "") \
	UNMERGED_MASK(name##_mask_off, merge, op, "mask_off; ", "") \
	UNMERGED_MASK(name##_mask_on_opened, merge, op, "", "; save_and_open") \
	UNMERGED_MASK(name##_mask_off_opened, merge, op, "mask_off; ", "; save_and_open")
UNMERGED_MASKS(unmerged_down, "flis_mergedown B", "layer.merge_down")
UNMERGED_MASKS(unmerged_group, "flis_mergegroup G", "layer.merge_down")
UNMERGED_MASKS(unmerged_flattened, "flis_flatten", "document.flatten")
/* the mask is on the upper layer */
#define UPPER "load a.fit; flis_promote -name=A; flis_addlayer b.fit -name=B; mask_from_lum; fmul 0.9 -mask"
SEQ(unmerged_down_mask_on_the_upper_layer, .before = UPPER "; flis_mergedown B", .edit = "flis_hist_delete #layer.merge_down",
	.wanted = UPPER, .end = RIGHT)
SEQ(control_mask_step_changed, .before = WITH_MASK(0, "mask_off; "),
	.edit = "flis_amend #mask.from_channel channel=1;autostretch=0;invert=0;bitpix=8", .wanted = WITH_MASK(1, "mask_off; "), .end = RIGHT)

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
TURNED(canvas_turned_odd_difference_upright, "crop 2 3 20 31; ")
TURNED(control_canvas_turned_even_difference, "crop 2 3 36 20; ")

/* what was undone leaves nothing */
#define MOVED "flis_setposition A 5 3; neg; undo; undo; "
SEQ(move_undone_cropped, .before = "load a.fit; flis_promote -name=A; " MOVED "crop 2 2 20 20; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; crop 2 2 20 20; fmul 0.5", .end = RIGHT)
SEQ(move_undone_canvas_turned, .before = "load a.fit; flis_promote -name=A; " MOVED "flis_canvas_rotate 180 -layers; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; flis_canvas_rotate 180 -layers; fmul 0.5", .end = RIGHT)
SEQ(control_moved_cropped, .before = "load a.fit; flis_promote -name=A; flis_setposition A 5 3; crop 2 2 20 20; fmul 0.9", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; flis_setposition A 5 3; crop 2 2 20 20; fmul 0.5", .end = RIGHT)

/* ---- undo with steps that have no entry ---------------------------------- */

/* the step of the script needs the mask, whether the image shows it or not */
SEQ(mask_of_a_script_step_undone, .before = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask", .edit = "undo", .after = "fmul 0.95",
	.wanted = "load a.fit; flis_promote -name=A; mask_from_lum; !fmul 0.9 -mask; drop_mask; fmul 0.95", .if_refused = "fmul 0.95",
	.end = EITHER, .other_history = TRUE)
SEQ(canvas_undone_after_a_script_turned_the_layer,
	.before = "load a.fit; flis_promote -name=A; flis_canvas_resize -w=50 -h=40 -dx=1 -dy=2; !rotate 90 -nocrop", .edit = "undo",
	.wanted = "load a.fit; flis_promote -name=A; !rotate 90 -nocrop", .end = EITHER)
SEQ(mask_step_undone_at_an_insertion_point,
	.before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0; flis_editat #arith.neg; mask_threshold -lo=0.3 -hi=0.6",
	.edit = "undo", .after = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; neg; mask_from_channel -channel=0", .end = RIGHT)

/* the pixels of the insertion point come and go, the image keeps its keywords */
SEQ(insertion_point_cancelled, .before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; flis_editat #arith.neg", .edit = "flis_editat cancel",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; neg", .end = RIGHT)
SEQ(insertion_point_used, .before = "load a.fit; flis_promote -name=A; fmul 0.9; neg; flis_editat #arith.neg; fmul 0.5", .edit = "flis_editat done",
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.9; fmul 0.5; neg", .end = RIGHT)

SEQ(control_masked_step_after_the_changed_one, .before = "load a.fit; flis_promote -name=A; fmul 0.8; mask_from_lum; fmul 0.9 -mask", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; mask_from_lum; fmul 0.9 -mask", .end = RIGHT)

/* ---- linked duplicates --------------------------------------------------- */

/* Made at the insertion point, where the source is without its last step */
#define AT_POINT(name, how) \
	SEQ(name, .before = "load a.fit; flis_promote -name=A; fmul 0.75; neg; flis_editat #arith.neg", .edit = "flis_duplicate A -linked", \
		.after = "flis_editat " how "; " AMENDED, \
		.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; flis_duplicate A -linked; flis_active_layer 1; neg", \
		.if_refused = "flis_editat " how "; " AMENDED, .end = EITHER, .other_history = TRUE)
AT_POINT(linked_at_an_insertion_point_cancelled, "cancel")
AT_POINT(linked_at_an_insertion_point_done, "done")
SEQ(control_linked, .before = "load a.fit; flis_promote -name=A; fmul 0.75; flis_duplicate A -linked; flis_active_layer 1; neg", .edit = AMENDED,
	.wanted = "load a.fit; flis_promote -name=A; fmul 0.5; flis_duplicate A -linked; flis_active_layer 1; neg", .end = RIGHT)

/* The number of a mask that is gone is not given to a new layer */
SEQ(new_layer_after_the_mask_of_a_linked_duplicate,
	.before = "load mono.fit; flis_promote -name=A; mask_from_channel -channel=0; flis_duplicate A -linked; undo; save_and_open;"
		"flis_duplicate 1; fmul 0.8", .edit = AMENDED,
	.wanted = "load mono.fit; flis_promote -name=A; flis_duplicate A -linked; flis_duplicate 1; fmul 0.5", .end = RIGHT, .other_history = TRUE)
#define REMOVED "load a.fit; flis_addlayer b.fit -name=B; mask_from_channel -channel=0 -layermask=1; fmul 0.9 -mask; flis_movelayer 1 -top;" \
	"flis_duplicate 1 -linked; flis_removelayer @3; "
SEQ(new_layer_after_a_linked_duplicate_was_removed, .before = REMOVED "save_and_open", .edit = "flis_duplicate B -linked",
	.wanted = REMOVED "flis_duplicate B -linked", .end = RIGHT, .other_history = TRUE)

/* the keywords of the duplicate, here the binning */
SEQ(linked_duplicate_of_a_merged_image, .before = AB "flis_flatten; flis_duplicate @1 -linked; mirrorx", .edit = AMENDED,
	.wanted = AB_CHANGED "flis_flatten; flis_duplicate @1 -linked; mirrorx", .end = RIGHT)

/* ---- compositing steps and layers matched to each other ------------------ */

#define GONE "flis_addlayer b.fit -name=B; "
SEQ(tint_of_a_removed_layer_changed,
	.before = "load mono.fit; flis_promote -name=A; " GONE "flis_settint A 1 0.5 0.2; flis_removelayer A",
	.edit = "flis_amend #layer.set_tint tinted=1;r=0.7;g=0.5;b=0.2",
	.wanted = "load mono.fit; flis_promote -name=A; " GONE "flis_settint A 0.7 0.5 0.2; flis_removelayer A", .end = EITHER, .other_history = TRUE)
SEQ(visibility_of_a_removed_layer_deleted,
	.before = "load mono.fit; flis_promote -name=A; " GONE "flis_setvisible A off; flis_removelayer A",
	.edit = "flis_hist_delete #layer.set_visible",
	.wanted = "load mono.fit; flis_promote -name=A; " GONE "flis_removelayer A", .end = EITHER)

#define TINTED "load mono.fit; flis_promote -name=A; flis_settint A 1 0.3 0.2; flis_addlayer mono2.fit -name=B; "
SEQ(tint_that_a_match_needs_deleted,
	.before = TINTED "flis_settint B 1 0.3 0.2; flis_settint B 0.8 0.2 0.5; flis_layers_match", .edit = "flis_hist_delete #layer.set_tint:3",
	.end = REFUSED)
#define THREE(tint) TINTED "flis_settint B 0.3 1 0.2; flis_addlayer mono3.fit -name=C; flis_settint C " tint "; flis_layers_match; " \
	"flis_layers_match -subset=1,3"
SEQ(tint_that_the_second_match_needs_changed, .before = THREE("0.2 0.4 1"), .edit = "flis_amend #layer.set_tint:3 tinted=1;r=1;g=0.3;b=0.2",
	.end = REFUSED)
SEQ(control_tint_of_two_matches_changed, .before = THREE("0.2 0.4 1"), .edit = "flis_amend #layer.set_tint:3 tinted=1;r=0.3;g=0.4;b=1",
	.wanted = THREE("0.3 0.4 1"), .end = RIGHT, .other_history = TRUE)
/* values above 1: what is shown after the match is what the history gives */
#define BRIGHT TINTED "flis_addlayer mono3.fit -name=C; flis_settint C 0.2 0.4 1; flis_settint B 0.8 0.2 0.5; flis_layers_match; " \
	"flis_active_layer B; flis_layers_match -subset=2,1; resample 1.3; "
SEQ(match_of_bright_layers, .before = BRIGHT, .edit = "flis_layers_match", .wanted = BRIGHT "flis_layers_match", .end = RIGHT)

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
