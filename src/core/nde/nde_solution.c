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
 *
 * You should have received a copy of the GNU General Public License
 * along with Siril. If not, see <http://www.gnu.org/licenses/>.
 */

#include <math.h>
#include <string.h>

#include "core/siril.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_solution.h"
#include "core/nde/nde_state.h"
#include "algos/astrometry_solver.h"
#include "algos/geometry.h"
#include "algos/siril_wcs.h"
#include "io/image_format_fits.h"
#include "opencv/opencv.h"

static const nde_record *step_at(const GPtrArray *log, guint i) {
	return g_ptr_array_index(log, i);
}

static gboolean says(const nde_record *rec, const char *key) {
	if (g_strcmp0(rec->op_id, "python.script") || !rec->params)
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gboolean r = FALSE;
	nde_kv_get_bool(kv, key, &r);
	g_hash_table_unref(kv);
	return r;
}

static const char *const size_keys[] = { "rx_was", "ry_was", "rx", "ry" };

void nde_script_step_resizes(GString *kv, guint rx_was, guint ry_was, guint rx, guint ry) {
	const guint size[] = { rx_was, ry_was, rx, ry };
	nde_kv_add_bool(kv, "geometry", TRUE);
	for (guint i = 0; i < G_N_ELEMENTS(size); i++)
		nde_kv_add_int(kv, size_keys[i], size[i]);
}

/* Did the script @rec only write pixels of another size?  @size as in size_keys */
static gboolean resizes(const nde_record *rec, gint64 *size) {
	if (!says(rec, "geometry"))
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gboolean r = TRUE;
	for (guint i = 0; i < G_N_ELEMENTS(size_keys); i++)
		r = r && nde_kv_get_int(kv, size_keys[i], &size[i]);
	g_hash_table_unref(kv);
	return r;
}

gboolean nde_step_moves_somehow(const nde_record *rec) {
	gint64 size[4];
	return says(rec, "solution") || (says(rec, "geometry") && !says(rec, "only_moved") && !resizes(rec, size));
}

gboolean nde_step_of_solved_again(const nde_record *step) {
	return says(step, "solved_again");
}

const nde_record *nde_item_origin(const GPtrArray *log, guint before, gint item_id, guint *where) {
	for (guint i = 0; i < before; i++) {
		const nde_record *rec = step_at(log, i);
		if (rec->target_item_id == item_id && (nde_duplicate_source(rec) || nde_composite_is_op(rec->op_id))) {
			*where = i;
			return rec;
		}
	}
	return NULL;
}

/* ---- where the pixels go --------------------------------------------------- */

void nde_path_clear(nde_path *p) {
	if (p->start)
		nde_fits_free(p->start);
	memset(p, 0, sizeof(*p));
}

static void begin(nde_path *p, gint item_id, gint64 record_id, fits *start) {
	nde_path_clear(p);
	p->valid = TRUE;
	p->item_id = item_id;
	p->record_id = record_id;
	p->start = start;
	cvGetEye(&p->H);
	if (start) {
		p->rx = start->rx;
		p->ry = start->ry;
	}
}

static void go_on(nde_path *p, const Homography *H, guint rx, guint ry) {
	cvMultH(*H, p->H, &p->H);
	p->rx = rx;
	p->ry = ry;
}

/* Where the lowest layer was that the merge @rec consumed: the replay knows it if a step
 * has moved that layer, as in composite_apply() */
static void place_of_first(const nde_record *rec, const nde_composite_input *first, gint *x, gint *y) {
	*x = first->position_x;
	*y = first->position_y;
	gchar *err = NULL;
	nde_state *state = nde_replay_resolve_before(first->item_id, rec->record_id, &err);
	if (state && state->has_pos) {
		*x = state->pos_x;
		*y = state->pos_y;
	}
	nde_state_free(state);
	g_free(err);
}

static void through_merge(nde_path *p, const nde_record *rec, const nde_composite_state *st, gboolean work) {
	const nde_composite_input *first = &g_array_index(st->inputs, nde_composite_input, 0);
	gint x = first->position_x, y = first->position_y;
	if (!p->ry) {
		p->valid = FALSE;
		return;
	}
	if (work)
		place_of_first(rec, first, &x, &y);
	Homography H = { 0 };
	cvGetEye(&H);
	H.h02 = x;
	H.h12 = (gint)st->canvas_h - y - (gint)p->ry;     /* flis_wcs_from_layer_to_canvas() */
	go_on(p, &H, st->canvas_w, st->canvas_h);
}

static void through_step(nde_path *p, const GPtrArray *log, const nde_record *rec, gint item_id, gboolean work) {
	fits size = { 0 };
	Homography H = { 0 };
	gboolean drops = FALSE, ok = FALSE;
	size.rx = p->rx;
	size.ry = p->ry;
	if (!p->ry) {
		;
	} else if (nde_joint_is_geometric_op(rec->op_id)) {
		ok = nde_joint_register_transform(rec, log, item_id, work, &size, &H, &p->costly);
	} else {
		const op_descriptor *op = op_descriptor_by_id(rec->op_id);
		gpointer user = op && op->deserialize && rec->params ? op->deserialize(rec->params, rec->op_version) : NULL;
		if (p->start)
			strcpy(size.keywords.bayer_pattern, p->start->keywords.bayer_pattern);
		ok = user && geometry_step_transform(rec->op_id, user, &size, &H, &drops);
		if (user)
			destroy_any_args(user);
	}
	if (ok)
		go_on(p, &H, size.rx, size.ry);
	else
		p->valid = FALSE;
	p->dropped = p->dropped || drops;
}

/* Pixels of another size do not touch the solution, so for this they are where they were.  What the
 * script makes of an image of another size is not known. */
static void through_script(nde_path *p, const gint64 *size) {
	if (p->rx != size[0] || p->ry != size[1])
		p->valid = FALSE;
	p->rx = size[2];
	p->ry = size[3];
}

void nde_path_get(nde_path *p, const GPtrArray *log, guint before, gint item_id, gboolean work) {
	memset(p, 0, sizeof(*p));
	guint from = 0;
	const nde_record *origin = nde_item_origin(log, before, item_id, &from);
	if (origin && nde_duplicate_source(origin)) {
		nde_path_get(p, log, from, nde_duplicate_source(origin)->item_id, work);
		if (!p->start && !p->record_id) {
			/* the source has no steps of its own */
			p->start = nde_checkpoint_start_header(item_id, 0);
			if (p->start && !p->ry) {
				p->rx = p->start->rx;
				p->ry = p->start->ry;
			}
		}
	} else if (origin) {
		nde_composite_state *st = nde_composite_state_parse(origin->params);
		if (st && st->inputs->len) {
			nde_path_get(p, log, from, g_array_index(st->inputs, nde_composite_input, 0).item_id, work);
			through_merge(p, origin, st, work);
		} else {
			begin(p, item_id, origin->record_id, NULL);
		}
		if (st)
			nde_composite_state_free(st);
	} else {
		begin(p, item_id, 0, nde_checkpoint_start_header(item_id, 0));
	}
	for (guint i = from; i < before; i++) {
		const nde_record *rec = step_at(log, i);
		gint64 size[4];
		if (rec->target_item_id == item_id && nde_step_moves_somehow(rec))
			begin(p, item_id, rec->record_id, nde_checkpoint_start_header(item_id, rec->record_id));
		else if (p->valid && rec->target_item_id == item_id && resizes(rec, size))
			through_script(p, size);
		else if (p->valid && nde_record_is_geometry_of(rec, item_id))
			through_step(p, log, rec, item_id, work);
	}
}

void nde_path_from(nde_path *p, const GPtrArray *log, guint from, gint item_id, guint rx, guint ry) {
	memset(p, 0, sizeof(*p));
	begin(p, item_id, 0, NULL);
	p->rx = rx;
	p->ry = ry;
	for (guint i = from; i < log->len; i++) {
		const nde_record *rec = step_at(log, i);
		gint64 size[4];
		if (rec->target_item_id == item_id && nde_step_moves_somehow(rec))
			p->valid = FALSE;
		else if (p->valid && rec->target_item_id == item_id && resizes(rec, size))
			through_script(p, size);
		else if (p->valid && nde_record_is_geometry_of(rec, item_id))
			through_step(p, log, rec, item_id, FALSE);
	}
}

gboolean nde_path_back(const nde_path *p, Homography *H) {
	*H = p->H;
	if (!p->valid || !(fabs(H->h00 * H->h11 - H->h01 * H->h10) > 0.))
		return FALSE;
	cvInvertH(H);
	return TRUE;
}

/* The solution of @from after @H */
static gboolean moved_header(nde_header *h, const fits *from, const Homography *H) {
	fits f = { 0 };
	int status = 0;
	Homography M = *H;
	if (from->keywords.wcslib)
		f.keywords.wcslib = wcs_deepcopy(from->keywords.wcslib, &status);
	if (!status && f.keywords.wcslib)
		reframe_wcs(f.keywords.wcslib, &M);
	nde_header_get(h, &f);
	free_wcs(&f);
	return !status;
}

static gboolean leads_to(const nde_path *p, const nde_header *solution) {
	nde_header there = { 0 };
	if (!p->valid || !p->start)
		return FALSE;
	return (p->dropped || moved_header(&there, p->start, &p->H)) && nde_header_same_solution(&there, solution);
}

gboolean nde_path_leads_to(const nde_path *p, const struct wcsprm *solution) {
	fits f = { 0 };
	nde_header h;
	f.keywords.wcslib = (struct wcsprm *)solution;
	nde_header_get(&h, &f);
	return leads_to(p, &h);
}

gboolean nde_path_change(const nde_path *from, const nde_path *to, Homography *H) {
	Homography back;
	if (!to->valid || from->item_id != to->item_id || from->record_id != to->record_id || !nde_path_back(from, &back))
		return FALSE;
	cvMultH(to->H, back, H);
	return TRUE;
}

/* ---- the steps of scripts --------------------------------------------------- */

gchar *nde_script_step_params(gint item_id, gboolean geometry, gboolean only_moved,
                              const nde_header *was, const nde_header *is) {
	const gboolean solution = !nde_header_same_solution(was, is);
	if (!geometry && !solution)
		return NULL;
	GString *kv = nde_kv_start();
	if (geometry)
		nde_kv_add_bool(kv, "geometry", TRUE);
	if (geometry && only_moved)
		nde_kv_add_bool(kv, "only_moved", TRUE);
	if (solution)
		nde_kv_add_bool(kv, "solution", TRUE);
	if (solution || !only_moved) {
		GPtrArray *log = nde_history_snapshot(NULL);
		nde_path p = { 0 };
		if (log)
			nde_path_get(&p, log, log->len, item_id, FALSE);
		if (p.valid && p.start && !leads_to(&p, was))
			nde_kv_add_bool(kv, "solved_again", TRUE);
		nde_path_clear(&p);
		if (log)
			g_ptr_array_unref(log);
	}
	return nde_kv_end(kv);
}
