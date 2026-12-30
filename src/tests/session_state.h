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
 * session_state.h — for tests with command_session.h: a description of the
 * whole document as text, so that "nothing has changed" can be asked of all of
 * it at once, and small documents.  Include it after command_session.h.
 */

#ifndef SESSION_STATE_H
#define SESSION_STATE_H

#define SW 48
#define SH 36

/* A command and everything it started: a job outside of a script, or an edit
 * of the history, goes on after its command.  Its result, 0 if it worked. */
static inline int do_and_wait(const char *line) {
	int r = do_command(line);
	while (processing_is_reserved_for_replay() || processing_is_job_active())
		g_usleep(300);
	run_idles();
	return r;
}
#undef DO
#define DO(...) do { \
		gchar *l_ = g_strdup_printf(__VA_ARGS__); \
		int r_ = do_and_wait(l_); \
		cr_assert_eq(r_, CMD_OK, "setup: \"%s\" failed (%d): %s", l_, r_, said->str); \
		g_free(l_); \
	} while (0)

/* An image without two equal rows, columns or channels */
static inline float start_value(int seed, int c, int i) {
	return 0.15f + 0.05f * seed + 0.03f * c + 0.3f * (i % SW) / SW + 0.2f * (i / SW) / SH + 0.01f * ((i * 13 + seed) % 7);
}

static inline void write_start_image(const char *name, int seed, int channels) {
	long naxes[3] = { SW, SH, channels };
	int status = 0;
	const int n = SW * SH;
	float *p = g_new(float, n * channels);
	for (int c = 0; c < channels; c++)
		for (int i = 0; i < n; i++)
			p[c * n + i] = start_value(seed, c, i);
	fitsfile *f;
	g_unlink(name);
	fits_create_file(&f, name, &status);
	fits_create_img(f, FLOAT_IMG, channels > 1 ? 3 : 2, naxes, &status);
	fits_write_img(f, TFLOAT, 1, n * channels, p, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s cannot be written", name);
	g_free(p);
}

static inline gchar *checksum_of(const void *data, size_t bytes) {
	return data ? g_compute_checksum_for_data(G_CHECKSUM_MD5, data, bytes) : g_strdup("none");
}

static inline gchar *pixels_checksum(const fits *f) {
	const size_t n = f->rx * f->ry * f->naxes[2];
	return f->type == DATA_FLOAT ? checksum_of(f->fdata, n * sizeof(float)) : checksum_of(f->data, n * sizeof(WORD));
}

static inline gchar *mask_checksum(const mask_t *m, size_t n) {
	return checksum_of(m ? m->data : NULL, m ? n * m->bitpix / 8 : 0);
}

static inline guint undos(void) { return com.uniq ? g_list_length(com.uniq->undo_stack) : 0; }
static inline guint redos(void) { return com.uniq ? g_list_length(com.uniq->redo_stack) : 0; }

/* The pixels, places, properties and masks of the image or of all layers */
static inline gchar *document_text(void) {
	GString *s = g_string_new(NULL);
	if (com.uniq && com.uniq->layers) {
		g_string_append_printf(s, "canvas %u x %u, active %d\n", com.uniq->canvas_w, com.uniq->canvas_h, flis_active_layer()->item_id);
		for (GSList *l = com.uniq->layers; l; l = l->next) {
			const flis_layer_t *y = l->data;
			const size_t n = y->fit->rx * y->fit->ry;
			gchar *p = pixels_checksum(y->fit), *m = mask_checksum(y->fit->mask, n),
				*lm = checksum_of(y->lmask ? y->lmask->data : NULL, y->lmask ? (size_t)y->lmask->w * y->lmask->h * y->lmask->bitpix / 8 : 0);
			g_string_append_printf(s, "layer %d '%s' %ux%ux%ld at %d,%d opacity %.3f visible %d blend %d pixels %s mask %s layer mask %s\n",
					y->item_id, y->layer_name, y->fit->rx, y->fit->ry, y->fit->naxes[2], y->position_x, y->position_y,
					y->opacity, y->visible, y->blend_mode, p, m, lm);
			g_free(p);
			g_free(m);
			g_free(lm);
		}
	} else {
		gchar *p = pixels_checksum(gfit), *m = mask_checksum(gfit->mask, gfit->rx * gfit->ry);
		g_string_append_printf(s, "image %ux%ux%ld pixels %s mask %s\n", gfit->rx, gfit->ry, gfit->naxes[2], p, m);
		g_free(p);
		g_free(m);
	}
	return g_string_free(s, FALSE);
}

static inline gchar *steps_text(gboolean with_item) {
	GString *s = g_string_new(NULL);
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		const nde_record *r = a->pdata[i];
		if (with_item)
			g_string_append_printf(s, "item %d: ", r->target_item_id);
		g_string_append_printf(s, "%s %s\n", r->op_id, r->params ? r->params : "");
	}
	if (a)
		g_ptr_array_unref(a);
	return g_string_free(s, FALSE);
}

static inline gchar *history_text(void) { return steps_text(TRUE); }

/* Everything, with the entries of undo and redo */
static inline gchar *everything(void) {
	gchar *d = document_text(), *h = history_text();
	gchar *all = g_strdup_printf("%s%sundo %u, redo %u\n", d, h, undos(), redos());
	g_free(d);
	g_free(h);
	return all;
}

/* The record of the @n-th live step called @op of the item, counted from 1;
 * item 0: of any */
static inline gint64 step_of(const char *op, int item, int n) {
	gint64 id = 0;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len && n; i++) {
		const nde_record *r = a->pdata[i];
		if (!strcmp(r->op_id, op) && (!item || r->target_item_id == item) && !--n)
			id = r->record_id;
	}
	if (a)
		g_ptr_array_unref(a);
	cr_assert(id, "setup: item %d has no such step %s", item, op);
	return id;
}

#endif
