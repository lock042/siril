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

/* The history that an edit is going to make: see nde_trial.h. */

#include <math.h>
#include <string.h>

#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_solution.h"
#include "core/nde/nde_trial.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "algos/astrometry_solver.h"
#include "algos/siril_wcs.h"
#include "opencv/opencv.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"

/* A history, and what values its steps depend on, in the form of checksums:
 * two histories give an image or a mask the same content if these are equal. */
struct history {
	GPtrArray  *log;
	GHashTable *known;      /* what and where -> checksum */
};

/* A mask that is there now and has to be replaced */
struct live_mask {
	gint     host;          /* the image */
	gint     item_id;       /* the mask, 0 if the history does not know it */
	gboolean lmask;
	gboolean deleted;       /* with the step that built it */
	guint    rx, ry;
	mask_t  *mask;          /* the new one, NULL: it is removed */
	gboolean installed;
};

/* A linked duplicate whose starting state is another one now */
struct remade {
	gint       item_id;
	gint64     record_id;    /* its duplication */
	gboolean   geometry;     /* the size or the place of the source changed */
	gboolean   live;         /* it is a layer, not one that was merged */
	nde_state *result;       /* its new pixels */
};

/* A linked duplicate that was made after the operation which is undone or done again:
 * did it have the same masks as its source before that? */
struct follower {
	gint64   record_id;
	gboolean lmask, mask;
	gint     item_id, dx, dy;    /* nde_trial_moved_copy() */
};

/* A layer that a merge consumed, at the place that the merge has for it now */
struct placed {
	gint64 record_id;
	gint   item_id, x, y;
};

/* An image that depends on the edited one, calculated before anything is changed */
struct ahead {
	nde_state *state;        /* NULL: not ready, or in place */
	gboolean   calculated;
	gboolean   reanchor;     /* with nde_replay_set_joint_reanchor() */
	guint      forgotten;    /* the value of nde_trial.forgotten at that time */
};

/* What happens to the plate solution of an image when it gets its new pixels */
enum solution_fate {
	SOLUTION_NOT_LOOKED_AT,
	SOLUTION_STAYS,      /* also if there is none */
	SOLUTION_MOVES,
	SOLUTION_REPLAYED,   /* the present one says nothing about it, or the replay has the same */
	SOLUTION_GOES,       /* where the pixels are now is not known */
};

struct solution {
	gint       item_id;
	struct wcsprm *now;      /* before the edit, NULL: none */
	enum solution_fate fate;
	Homography H;            /* SOLUTION_MOVES */
	guint      rx, ry;       /* the new size, 0: not known */
	gboolean   merged;       /* the layer is only a part of a merge now */
	gboolean   done;
};

struct nde_trial {
	gint        item_id;
	GArray     *solutions;  /* struct solution, NULL: not looked at yet */
	GArray     *followers;  /* struct follower */
	GArray     *own_masks;  /* nde_own_mask, or NULL */
	GArray     *gone;       /* gint, nde_trial_mask_is_gone() */
	struct history before, after;
	gboolean    holds;      /* stored masks that no history names yet */
	GArray     *live;       /* struct live_mask */
	GHashTable *made;       /* checksum of a mask in @after -> guint64* state */
	GArray     *stale_items;    /* gint */
	GArray     *placed;         /* struct placed */
	GArray     *copies;         /* struct remade, in the order of the history */
	GHashTable *starts;         /* what the copies start from: item_id -> nde_start* */
	GHashTable *ahead;          /* item_id -> struct ahead* */
	guint       forgotten;      /* how often the cache of one of these was cleared */
	GHashTable *deposited;      /* item_id of those with new states in the cache */
	const nde_state *result;    /* of the edited image itself, not owned */
	GHashTable *step_results;   /* record_id -> nde_snap*, nde_trial_keep_step_result() */
	gboolean    is_done;        /* nde_trial_is_done() */
	gboolean    looks_ahead;
	gboolean    installs;       /* the edit is done, these are put in place */
	gboolean    preparing;
	gboolean    is_undo;        /* the duplicates only, see nde_trial_of_undo() */
	gboolean    is_redo;        /* the undo of an undo */
	gboolean    image_is_canvas;    /* before the edit, see lone_image() */
};

/* The edit that is running; used by its thread only */
static nde_trial *current;
static gboolean sees_before;    /* its thread sees the history before the edit */

/* ---- the two histories --------------------------------------------------- */

static void history_free(struct history *h) {
	if (h->log)
		g_ptr_array_unref(h->log);
	if (h->known)
		g_hash_table_destroy(h->known);
	h->log = NULL;
	h->known = NULL;
}

static void history_take(struct history *h, GPtrArray *log) {
	history_free(h);
	h->log = log ? log : g_ptr_array_new_with_free_func((GDestroyNotify)nde_record_free);
	h->known = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);
}

static nde_record *record_at(const struct history *h, guint i) {
	return g_ptr_array_index(h->log, i);
}

static gint position_of(const struct history *h, gint64 record_id) {
	for (guint i = 0; i < h->log->len; i++)
		if (record_at(h, i)->record_id == record_id)
			return (gint)i;
	return -1;
}

/* The layer of a document that is one image filling its canvas, or NULL */
static const flis_layer_t *lone_image(void) {
	if (!is_current_image_flis() || !com.uniq || !com.uniq->layers || com.uniq->layers->next)
		return NULL;
	const flis_layer_t *lay = com.uniq->layers->data;
	return lay->fit && !lay->position_x && !lay->position_y && lay->fit->rx == com.uniq->canvas_w
			&& lay->fit->ry == com.uniq->canvas_h ? lay : NULL;
}

static void start_free(gpointer p) {
	nde_start *start = p;
	nde_snap_unref(start->snap);
	nde_state_free(start->state);
	g_free(start);
}

static void ahead_free(gpointer p) {
	nde_state_free(((struct ahead *)p)->state);
	g_free(p);
}

static void snap_unref(gpointer p) {
	nde_snap_unref(p);
}

static nde_trial *trial_new(gint item_id, GPtrArray *after) {
	nde_trial *t = g_new0(nde_trial, 1);
	t->item_id = item_id;
	history_take(&t->before, nde_history_snapshot(NULL));
	history_take(&t->after, after);
	t->copies = g_array_new(FALSE, TRUE, sizeof(struct remade));
	t->placed = g_array_new(FALSE, FALSE, sizeof(struct placed));
	t->starts = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL, start_free);
	t->ahead = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL, ahead_free);
	t->deposited = g_hash_table_new(g_direct_hash, g_direct_equal);
	t->step_results = g_hash_table_new_full(g_int64_hash, g_int64_equal, g_free, snap_unref);
	t->live = g_array_new(FALSE, TRUE, sizeof(struct live_mask));
	t->made = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);
	t->stale_items = g_array_new(FALSE, FALSE, sizeof(gint));
	t->gone = g_array_new(FALSE, FALSE, sizeof(gint));
	t->followers = g_array_new(FALSE, FALSE, sizeof(struct follower));
	t->image_is_canvas = lone_image() != NULL;
	return t;
}

nde_trial *nde_trial_new(gint item_id) {
	return trial_new(item_id, nde_history_snapshot(NULL));
}

static struct remade *copy_at(const nde_trial *t, guint i) {
	return &g_array_index(t->copies, struct remade, i);
}

/* Make the calling thread see one of the histories, NULL: the real one again */
static void see(struct history *h) {
	sees_before = h && current && h == &current->before;
	nde_history_overlay(h ? h->log : NULL);
	nde_checkpoint_overlay_baselines(h && current && h == &current->after ? current->starts : NULL);
}

static void mask_fits_free(fits *mask) {
	if (mask) {
		nde_fits_free(mask);
	}
}

void nde_trial_free(nde_trial *t) {
	if (!t)
		return;
	nde_trial_leave(t);
	if (current == t)
		current = NULL;
	/* the edit was not done, so the states that these replays left in the cache are not true */
	GHashTableIter it;
	gpointer item;
	g_hash_table_iter_init(&it, t->deposited);
	while (!t->installs && g_hash_table_iter_next(&it, &item, NULL))
		nde_snapstore_invalidate_from(GPOINTER_TO_INT(item), 0);
	g_hash_table_destroy(t->deposited);
	g_hash_table_destroy(t->step_results);
	g_hash_table_destroy(t->ahead);
	for (guint i = 0; i < t->live->len; i++)
		if (g_array_index(t->live, struct live_mask, i).mask)
			free_mask(g_array_index(t->live, struct live_mask, i).mask);
	g_array_unref(t->live);
	g_array_unref(t->stale_items);
	g_array_unref(t->gone);
	g_array_unref(t->followers);
	if (t->own_masks)
		g_array_unref(t->own_masks);
	if (t->solutions)
		g_array_unref(t->solutions);
	for (guint i = 0; i < t->copies->len; i++)
		nde_state_free(copy_at(t, i)->result);
	g_array_unref(t->copies);
	g_array_unref(t->placed);
	g_hash_table_destroy(t->starts);
	g_hash_table_destroy(t->made);
	history_free(&t->before);
	history_free(&t->after);
	if (t->holds) {
		nde_mask_states_hold(FALSE);
		nde_mask_states_collect();
	}
	g_free(t);
}

void nde_trial_amend(nde_trial *t, gint64 record_id, const gchar *new_params, gboolean serialized) {
	const gint i = position_of(&t->after, record_id);
	if (i < 0)
		return;
	nde_record *rec = record_at(&t->after, i);
	g_free(rec->params);
	rec->params = g_strdup(new_params);
	const op_descriptor *op = serialized ? op_descriptor_by_id(rec->op_id) : NULL;
	if (op)
		rec->op_version = op->version;
	nde_joint_sync_outputs(rec);
}

void nde_trial_delete(nde_trial *t, gint64 record_id) {
	const gint i = position_of(&t->after, record_id);
	if (i >= 0)
		g_ptr_array_remove_index(t->after.log, i);
}

void nde_trial_mask_is_gone(nde_trial *t, gint mask_item) {
	g_array_append_val(t->gone, mask_item);
}

void nde_trial_copies_no_mask(nde_trial *t, gint64 record_id) {
	const gint i = position_of(&t->after, record_id);
	if (i >= 0)
		nde_record_drop_input(record_at(&t->after, i), "source_pmask");
}

void nde_trial_move(nde_trial *t, gint64 record_id, gint64 before_id) {
	const gint from = position_of(&t->after, record_id);
	if (from < 0)
		return;
	nde_record *rec = g_ptr_array_steal_index(t->after.log, from);
	g_ptr_array_insert(t->after.log, before_id ? position_of(&t->after, before_id) : -1, rec);
}

void nde_trial_is_done(nde_trial *t, const GArray *inserted) {
	t->is_done = TRUE;
	history_take(&t->after, nde_history_snapshot(NULL));
	for (guint i = 0; inserted && i < inserted->len; i++) {
		const gint k = position_of(&t->before, g_array_index(inserted, gint64, i));
		if (k >= 0)
			g_ptr_array_remove_index(t->before.log, k);
	}
}

void nde_trial_enter(nde_trial *t) {
	see(&t->after);
}

void nde_trial_leave(nde_trial *t) {
	(void)t;
	if (nde_history_is_overlaid())
		see(NULL);
}

gboolean nde_trial_may_deposit(gint item_id) {
	if (!nde_history_is_overlaid())
		return TRUE;
	if (current && current->looks_ahead)
		g_hash_table_add(current->deposited, GINT_TO_POINTER(item_id));
	return current && (current->looks_ahead || (current->item_id == item_id && !current->preparing));
}

/* ---- what a value depends on --------------------------------------------- */

static const gchar *image_sum(struct history *h, gint item_id, guint before);
static const gchar *mask_sum(struct history *h, gint mask_item, guint before);

static const gchar *lookup(struct history *h, char kind, gint item_id, guint before, gchar **key) {
	*key = g_strdup_printf("%c %d %u", kind, item_id, before);
	const gchar *sum = g_hash_table_lookup(h->known, *key);
	if (sum)
		g_clear_pointer(key, g_free);
	return sum;
}

/* @key and @s are consumed */
static const gchar *remember(struct history *h, gchar *key, GString *s) {
	gchar *sum = g_compute_checksum_for_string(G_CHECKSUM_SHA256, s->str, s->len);
	g_string_free(s, TRUE);
	g_hash_table_insert(h->known, key, sum);
	return sum;
}

/* The step that made @item_id if it is a linked duplicate, NULL if not */
static const nde_record *link_of(const struct history *h, gint item_id, guint *where) {
	for (guint i = 0; i < h->log->len; i++) {
		const nde_record *rec = record_at(h, i);
		if (rec->target_item_id == item_id && nde_duplicate_source(rec)) {
			*where = i;
			return rec;
		}
	}
	return NULL;
}

/* Everything that the step number @i depends on, except the image itself */
static void add_step(struct history *h, GString *s, guint i) {
	const nde_record *rec = record_at(h, i);
	g_string_append_printf(s, "%s v%d %s\n", rec->op_id ? rec->op_id : "?", rec->op_version,
	                       rec->params ? rec->params : "");
	if (rec->tier == NDE_TIER_C)
		g_string_append_printf(s, "%" G_GINT64_FORMAT "\n", rec->record_id);
	for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
		const nde_pin *pin = g_ptr_array_index(rec->inputs, k);
		if (nde_pin_is_kept_mask(pin))
			continue;
		if (nde_pin_is_mask(pin))
			g_string_append_printf(s, "through %s\n", mask_sum(h, pin->item_id, i));
		else if (nde_composite_is_op(rec->op_id))
			g_string_append_printf(s, "with %s\n", image_sum(h, pin->item_id, i));
	}
	if (!nde_joint_is_op(rec->op_id))
		return;
	/* the recorded transforms do not depend on the pixels */
	if (nde_joint_is_geometric_op(rec->op_id) && nde_joint_register_is_as_recorded(rec, h->log))
		return;
	g_string_append(s, "calculated\n");
	guint n = 0;
	gint *parts = nde_joint_record_participants(rec, &n);
	for (guint k = 0; k < n; k++) {
		g_string_append_printf(s, "with %s\n", image_sum(h, parts[k], i));
		for (guint j = 0; j < i; j++) {
			const nde_record *r = record_at(h, j);
			if (r->target_item_id == parts[k] && nde_compositing_is_op(r->op_id))
				g_string_append_printf(s, "%s %s\n", r->op_id, r->params ? r->params : "");
		}
	}
	g_free(parts);
}

/* A conversion of the colour profile: it changed the pixels of all layers */
static gboolean changes_all_layers(const nde_record *rec) {
	return rec->scope == NDE_SCOPE_DOCUMENT && !g_strcmp0(rec->op_id, op_desc_icc_convert.id);
}

/* The pixels of an image before the step number @before */
static const gchar *image_sum(struct history *h, gint item_id, guint before) {
	const gboolean is_flis = is_current_image_flis();
	while (before > 0 && !nde_record_is_pixel_step_of(record_at(h, before - 1), item_id, is_flis)
			&& !changes_all_layers(record_at(h, before - 1)))
		before--;
	gchar *key;
	const gchar *sum = lookup(h, 'i', item_id, before, &key);
	if (sum)
		return sum;
	GString *s = g_string_new(NULL);
	g_string_append_printf(s, "%d\n", item_id);
	guint where;
	const nde_record *link = link_of(h, item_id, &where);
	if (link)
		g_string_append_printf(s, "copy of %s\n", image_sum(h, nde_duplicate_source(link)->item_id, where));
	for (guint i = 0; i < before; i++) {
		const nde_record *rec = record_at(h, i);
		if (changes_all_layers(rec)) {
			g_string_append_printf(s, "converted %" G_GINT64_FORMAT "\n", rec->record_id);
			continue;
		}
		if (!nde_record_is_pixel_step_of(rec, item_id, is_flis))
			continue;
		if (rec->tier == NDE_TIER_B) {
			/* its stored result does not depend on anything */
			g_string_printf(s, "stored %" G_GINT64_FORMAT "\n", rec->record_id);
			continue;
		}
		add_step(h, s, i);
	}
	return remember(h, key, s);
}

/* Only the steps that change the geometry of an image */
static const gchar *geometry_sum(struct history *h, gint item_id, guint before) {
	gchar *key;
	const gchar *sum = lookup(h, 'g', item_id, before, &key);
	if (sum)
		return sum;
	GString *s = g_string_new(NULL);
	guint where;
	const nde_record *link = link_of(h, item_id, &where);
	if (link)
		g_string_append_printf(s, "copy of %s\n", geometry_sum(h, nde_duplicate_source(link)->item_id, where));
	for (guint i = 0; i < before; i++) {
		const nde_record *rec = record_at(h, i);
		if (nde_record_is_geometry_of(rec, item_id))
			add_step(h, s, i);
		else if (rec->target_item_id == item_id && nde_record_is_script_geometry(rec))
			g_string_append_printf(s, "script %" G_GINT64_FORMAT "\n", rec->record_id);
	}
	return remember(h, key, s);
}

/* Only the steps of the mask itself */
static const gchar *own_steps_sum(struct history *h, gint mask_item, guint before) {
	gchar *key;
	const gchar *sum = lookup(h, 'o', mask_item, before, &key);
	if (sum)
		return sum;
	GString *s = g_string_new(NULL);
	for (guint i = 0; mask_item && i < before; i++) {
		const nde_record *rec = record_at(h, i);
		if (rec->target_item_id == mask_item)
			g_string_append_printf(s, "%s v%d %s\n", rec->op_id ? rec->op_id : "?",
			                       rec->op_version, rec->params ? rec->params : "");
	}
	return remember(h, key, s);
}

/* The mask, as far as the history knows it */
static const gchar *mask_sum(struct history *h, gint mask_item, guint before) {
	gchar *key;
	const gchar *sum = lookup(h, 'm', mask_item, before, &key);
	if (sum)
		return sum;
	const gint host = mask_item ? nde_mask_host(h->log, mask_item) : 0;
	gboolean exists = FALSE;
	GString *s = g_string_new(NULL);
	for (guint i = 0; mask_item && i < before; i++) {
		const nde_record *rec = record_at(h, i);
		if (rec->target_item_id == mask_item) {
			exists = TRUE;
			add_step(h, s, i);
			const nde_pin *image = nde_record_input(rec, "image");
			if (image)
				g_string_append_printf(s, "from %s\n", image_sum(h, image->item_id, i));
		} else if (nde_duplicate_mask_source(rec, mask_item)) {
			exists = TRUE;
			g_string_append_printf(s, "copy of %s\n", mask_sum(h, nde_duplicate_mask_source(rec, mask_item)->item_id, i));
		} else if (exists && host && nde_record_is_geometry_of(rec, host)) {
			add_step(h, s, i);
		}
	}
	return remember(h, key, s);
}

/* ---- making masks -------------------------------------------------------- */

/* The mask before the step number @before, from its steps in the history @h, as
 * an image; NULL with @err.  @failed (nullable): the steps can be replayed, but not now. */
static fits *make_mask(struct history *h, gint mask_item, guint before, gboolean *failed, gchar **err) {
	see(h);
	nde_chain *chain = nde_chain_build(mask_item);
	guint upto = 0;
	for (guint i = 0; i < before && upto < chain->records->len; i++)
		if (record_at(h, i)->record_id == ((nde_record *)g_ptr_array_index(chain->records, upto))->record_id)
			upto++;
	gboolean possible = chain->is_mask && upto > 0 && upto <= chain->first_block;
	for (guint i = 0; possible && i < upto; i++)
		possible = !(g_array_index(chain->member_flags, guint8, i) & NDE_CHAIN_MEMBER_BARRIER);
	fits *out = NULL;
	if (possible) {
		fits *built = nde_mask_chain_replay(chain, upto, err);
		if (built && built->mask && built->mask->data)
			out = mask_to_fits(built);
		mask_fits_free(built);
	}
	if (failed)
		*failed = possible && !out;
	if (!out && !*err)
		*err = g_strdup(possible ? _("out of memory") : chain->reasons->len ? g_ptr_array_index(chain->reasons, 0)
		                                    : _("the steps of the mask do not give it"));
	nde_chain_free(chain);
	see(NULL);
	return out;
}

/* The largest difference of rounding, for the depth of @mask */
static double tolerance_of(const fits *mask) {
	return mask->type == DATA_FLOAT ? 1e-5 : mask->orig_bitpix == BYTE_IMG ? 1.01 / UCHAR_MAX : 2.01 / USHRT_MAX;
}

/* A mask that a file gave back can have another depth */
static gboolean same_mask(const fits *a, const fits *b) {
	if (!a || !b || a->rx != b->rx || a->ry != b->ry)
		return FALSE;
	const double tolerance = MAX(tolerance_of(a), tolerance_of(b));
	const size_t n = (size_t)a->rx * a->ry;
	for (size_t i = 0; i < n; i++) {
		const double x = a->type == DATA_FLOAT ? a->fdata[i] : a->data[i] / USHRT_MAX_DOUBLE;
		const double y = b->type == DATA_FLOAT ? b->fdata[i] : b->data[i] / USHRT_MAX_DOUBLE;
		if (!(fabs(x - y) <= tolerance))
			return FALSE;
	}
	return TRUE;
}

/* Whether the steps of the present history give this mask.  FALSE with @err if they
 * can be replayed, but this has failed: there was no memory. */
static gboolean is_derived(nde_trial *t, gint mask_item, guint before, const fits *mask, gchar **err) {
	gchar *why = NULL;
	gboolean failed = FALSE;
	fits *made = mask_item ? make_mask(&t->before, mask_item, before, &failed, &why) : NULL;
	const gboolean r = same_mask(made, mask);
	mask_fits_free(made);
	if (failed)
		*err = g_strdup_printf(_("the present mask could not be compared with its steps: %s"), why);
	g_free(why);
	return r;
}

static gint64 last_step_of(const struct history *h, gint item_id, guint before) {
	gint64 id = 0;
	for (guint i = 0; i < before; i++)
		if (record_at(h, i)->target_item_id == item_id)
			id = record_at(h, i)->record_id;
	return id;
}

/* Does the history have a mask of this item before the step number @before? */
static gboolean has_mask(const struct history *h, gint mask_item, guint before) {
	for (guint i = 0; i < before; i++)
		if (record_at(h, i)->target_item_id == mask_item || nde_duplicate_mask_source(record_at(h, i), mask_item))
			return TRUE;
	return FALSE;
}

/* Is it one that goes with the step that built it? */
static gboolean is_gone(const nde_trial *t, gint mask_item, guint before) {
	for (guint i = 0; i < t->gone->len; i++)
		if (g_array_index(t->gone, gint, i) == mask_item)
			return !has_mask(&t->after, mask_item, before);
	return FALSE;
}

static void add_stale(nde_trial *t, const nde_record *rec) {
	for (guint i = 0; i < t->stale_items->len; i++)
		if (g_array_index(t->stale_items, gint, i) == rec->target_item_id)
			return;
	g_array_append_val(t->stale_items, rec->target_item_id);
}

/* The mask of the step number @i of the new history */
static gboolean prepare_use(nde_trial *t, guint i, nde_pin *pin, gchar **err) {
	const nde_record *rec = record_at(&t->after, i);
	const gint was = position_of(&t->before, rec->record_id);
	if (was < 0 || pin->unsure)
		return TRUE;       /* inserted, it has the mask that it ran through */
	const gint mask_item = pin->item_id;
	if (is_gone(t, mask_item, i)) {
		if (!has_mask(&t->before, mask_item, was)) {
			*err = g_strdup_printf(_("step %" G_GINT64_FORMAT " (%s) uses an earlier mask in this place that was "
			                         "not made by steps of the history, so the later steps cannot be made to use it"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			return FALSE;
		}
		if (nde_pin_is_kept_mask(pin)) {
			/* the merge has others too; see nde_trial_commit() for its parameters */
			g_autofree gchar *role = g_strdup(pin->role);
			nde_record_drop_input(record_at(&t->after, i), role);
			return TRUE;
		}
		nde_record_drop_mask(record_at(&t->after, i));
		add_stale(t, rec);
		return TRUE;
	}
	const gint host = nde_mask_host(t->after.log, mask_item);
	const gchar *sum = mask_sum(&t->after, mask_item, i);
	const gboolean other_geometry = strcmp(geometry_sum(&t->before, host, was), geometry_sum(&t->after, host, i));
	if (!other_geometry && !strcmp(mask_sum(&t->before, mask_item, was), sum))
		return TRUE;
	if (pin->origin == NDE_MASK_NOT_CHECKED) {
		fits *stored = nde_state_release(nde_mask_state_get(pin));
		if (!stored && nde_mask_state_exists(pin)) {
			*err = g_strdup_printf(_("the mask of step %" G_GINT64_FORMAT " (%s) could not be read"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			return FALSE;
		}
		if (!stored)
			return TRUE;   /* the replay says it, if it needs the mask */
		const gboolean derived = is_derived(t, mask_item, was, stored, err);
		mask_fits_free(stored);
		if (*err)
			return FALSE;
		pin->origin = derived ? NDE_MASK_DERIVED : NDE_MASK_GIVEN;
	}
	if (pin->origin == NDE_MASK_GIVEN) {
		if (!other_geometry && !strcmp(own_steps_sum(&t->before, mask_item, was), own_steps_sum(&t->after, mask_item, i)))
			return TRUE;
		/* its steps are there, but cannot be replayed */
		gchar *why = NULL;
		if (last_step_of(&t->before, mask_item, was))
			mask_fits_free(make_mask(&t->before, mask_item, was, NULL, &why));
		if (why) {
			*err = g_strdup_printf(_("the mask of step %" G_GINT64_FORMAT " (%s) cannot be made again: %s"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?", why);
			g_free(why);
			return FALSE;
		}
		*err = g_strdup_printf(_("step %" G_GINT64_FORMAT " (%s) uses a mask that was not made by steps "
		                         "of the history, so it cannot be made again to match this change"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
		return FALSE;
	}
	const gint64 last = last_step_of(&t->after, mask_item, i);
	gchar *key = g_strdup_printf("%d %" G_GINT64_FORMAT " %s", mask_item, last, sum);
	guint64 *state = g_hash_table_lookup(t->made, key);
	if (!state) {
		gchar *why = NULL;
		fits *mask = make_mask(&t->after, mask_item, i, NULL, &why);
		guint64 stored = mask ? nde_mask_state_store(mask, mask_item, last) : 0;
		mask_fits_free(mask);
		const nde_pin place = { .item_id = mask_item, .record_id = last, .state = stored };
		if (stored && !nde_mask_state_exists(&place)) {
			stored = 0;
			why = g_strdup(_("it could not be stored, is there space in the swap folder?"));
		}
		if (!stored) {
			*err = g_strdup_printf(_("the mask of step %" G_GINT64_FORMAT " (%s) cannot be made again: %s"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?", why ? why : "?");
			g_free(why);
			g_free(key);
			return FALSE;
		}
		state = g_memdup2(&stored, sizeof stored);
		g_hash_table_insert(t->made, g_strdup(key), state);
	}
	g_free(key);
	pin->record_id = last;
	if (pin->state != *state) {
		pin->state = *state;
		if (!nde_pin_is_kept_mask(pin))
			add_stale(t, rec);
	}
	return TRUE;
}

/* A mask of a layer as an image */
static fits *live_mask_image(fits *host, const layermask_t *lmask) {
	if (!lmask)
		return mask_to_fits(host);
	fits holder = { 0 };
	if (copyfits(host, &holder, CP_FORMAT, -1))
		return NULL;
	mask_t m = { .bitpix = lmask->bitpix, .data = lmask->data };
	holder.mask = &m;
	fits *out = mask_to_fits(&holder);
	holder.mask = NULL;
	clearfits(&holder);
	return out;
}

/* Is it the mask of a step for which it is known that the history gives it? */
static gboolean is_known(nde_trial *t, gint mask_item, const gchar *sum, const fits *mask) {
	const guint64 state = nde_mask_state_of(mask);
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		const gint was = position_of(&t->before, rec->record_id);
		const nde_pin *pin = was < 0 ? NULL : nde_record_input_by_item(record_at(&t->before, was), mask_item);
		const nde_pin *now = pin ? nde_record_input_by_item(rec, mask_item) : NULL;
		if (now && nde_pin_is_mask(pin) && now->origin == NDE_MASK_DERIVED && pin->state == state
				&& !strcmp(mask_sum(&t->before, mask_item, was), sum))
			return TRUE;
	}
	return FALSE;
}

static gboolean mask_is_due(nde_trial *t, const flis_layer_t *lay, gboolean lmask);
static gboolean had_mask_of_source(const nde_trial *t, const nde_record *rec, gboolean lmask);
static layermask_t *lmask_copied(const layermask_t *from);
static mask_t *mask_copied(const fits *fit);

/* After an undo: the layer that has the mask which the linked duplicate @item_id has to get,
 * because it had that of its source and neither got steps of its own that change it.  NULL if
 * there is none.  The source can be a duplicate that has not followed yet, too. */
static const flis_layer_t *mask_giver(nde_trial *t, gint item_id, gboolean lmask) {
	guint where;
	const nde_record *link = link_of(&t->after, item_id, &where);
	const flis_layer_t *lay = flis_layer_get_by_id(item_id);
	const flis_layer_t *src = link ? flis_layer_get_by_id(nde_duplicate_source(link)->item_id) : NULL;
	if (!lay || !src || !src->fit || !had_mask_of_source(t, link, lmask))
		return NULL;
	const gint masks[] = { lmask ? lay->lmask_item_id : lay->pmask_item_id, lmask ? src->lmask_item_id : src->pmask_item_id };
	for (guint k = where + 1; k < t->after.log->len; k++) {
		const nde_record *rec = record_at(&t->after, k);
		if (nde_record_is_geometry_of(rec, item_id) || nde_record_is_geometry_of(rec, src->item_id) ||
				((rec->target_item_id == item_id || rec->target_item_id == src->item_id) && nde_record_is_script_geometry(rec)) ||
				(masks[0] && rec->target_item_id == masks[0]) || (masks[1] && rec->target_item_id == masks[1]))
			return NULL;
	}
	return mask_is_due(t, src, lmask) ? mask_giver(t, src->item_id, lmask) : src;
}

/* The mask of @src for @live.  FALSE without memory */
static gboolean take_mask_of(const flis_layer_t *src, struct live_mask *live) {
	g_rw_lock_reader_lock(&src->fit->rwlock);
	live->rx = src->fit->rx;
	live->ry = src->fit->ry;
	if (!live->lmask) {
		live->mask = mask_copied(src->fit);
	} else {
		layermask_t *copy = lmask_copied(src->lmask);
		live->mask = copy ? calloc(1, sizeof(mask_t)) : NULL;
		if (live->mask) {
			live->rx = copy->w;
			live->ry = copy->h;
			live->mask->bitpix = copy->bitpix;
			live->mask->data = g_steal_pointer(&copy->data);
		}
		layermask_free(copy);
	}
	g_rw_lock_reader_unlock(&src->fit->rwlock);
	return live->mask != NULL;
}

static gchar *unknown_mask(void) {
	return g_strdup(_("the mask of a linked duplicate cannot be made again by the steps of the history to match this change"));
}

static gboolean prepare_live(nde_trial *t, gint host, fits *fit, gint mask_item,
                             const layermask_t *lmask, gchar **err) {
	const guint was = t->before.log->len, is = t->after.log->len;
	const gboolean other_geometry = strcmp(geometry_sum(&t->before, host, was), geometry_sum(&t->after, host, is));
	const gchar *old_sum = mask_sum(&t->before, mask_item, was);
	if (!other_geometry && !strcmp(old_sum, mask_sum(&t->after, mask_item, is)))
		return TRUE;
	struct live_mask live = { .host = host, .item_id = mask_item, .lmask = lmask != NULL };
	/* the undo gave it back to the source: no step has to tell what it is */
	const flis_layer_t *src = t->is_undo ? mask_giver(t, host, live.lmask) : NULL;
	if (src && (live.lmask ? src->lmask != NULL : src->fit->mask != NULL)) {
		if (!take_mask_of(src, &live)) {
			*err = g_strdup(_("out of memory"));
			return FALSE;
		}
		g_array_append_val(t->live, live);
		return TRUE;
	}
	g_rw_lock_reader_lock(&fit->rwlock);
	fits *mask = live_mask_image(fit, lmask);
	g_rw_lock_reader_unlock(&fit->rwlock);
	if (!mask) {
		*err = g_strdup(_("out of memory"));
		return FALSE;
	}
	const gboolean derived = is_known(t, mask_item, old_sum, mask) || is_derived(t, mask_item, was, mask, err);
	mask_fits_free(mask);
	if (*err)
		return FALSE;
	if (derived && is_gone(t, mask_item, is)) {
		live.deleted = TRUE;
	} else if (derived) {
		fits *made = make_mask(&t->after, mask_item, is, NULL, err);
		if (!made)
			return FALSE;
		live.rx = made->rx;
		live.ry = made->ry;
		live.mask = fits_to_mask(made);
		mask_fits_free(made);
		if (!live.mask) {
			*err = g_strdup(_("out of memory"));
			return FALSE;
		}
	} else if (strcmp(own_steps_sum(&t->before, mask_item, was), own_steps_sum(&t->after, mask_item, is))) {
		*err = g_strdup(_("the steps of the history do not give the present mask, so it cannot "
		                  "be made again to match this change"));
		return FALSE;
	} else if (!other_geometry) {
		return TRUE;
	} else if (t->is_undo) {
		*err = unknown_mask();
		return FALSE;
	}
	g_array_append_val(t->live, live);
	return TRUE;
}

/* The next step of the image from the number @i on, or the end of the log */
static guint next_step(const struct history *h, gint item_id, guint i) {
	const gboolean is_flis = is_current_image_flis();
	while (i < h->log->len && !nde_record_is_pixel_step_of(record_at(h, i), item_id, is_flis))
		i++;
	return i;
}

/* Is there no difference between both histories in the steps of the image and
 * in what they depend on, until @last (0: the end)?  @common (nullable): set
 * if the first one that differs is common to several images. */
static gboolean same_steps(nde_trial *t, gint item_id, gint64 last, gboolean *common) {
	for (guint i = 0, j = 0;; i++, j++) {
		i = next_step(&t->before, item_id, i);
		j = next_step(&t->after, item_id, j);
		const gboolean end = i == t->before.log->len;
		if (end && j == t->after.log->len)
			return !last;
		const nde_record *rec = end ? record_at(&t->after, j) : record_at(&t->before, i);
		if (common)
			*common = nde_joint_is_op(rec->op_id) || nde_composite_is_op(rec->op_id);
		if (end || j == t->after.log->len || rec->record_id != record_at(&t->after, j)->record_id)
			return FALSE;
		GString *a = g_string_new(NULL), *b = g_string_new(NULL);
		add_step(&t->before, a, i);
		add_step(&t->after, b, j);
		const gboolean same = g_string_equal(a, b);
		g_string_free(a, TRUE);
		g_string_free(b, TRUE);
		if (!same)
			return FALSE;
		if (last && rec->record_id == last)
			return TRUE;
	}
}

gboolean nde_trial_keeps_steps_until(gint item_id, gint64 barrier_id) {
	return current && same_steps(current, item_id, barrier_id, NULL);
}

/* The other layers that the edit changes, through a common step or a merge:
 * they have to be calculated again too.  (One with an opaque step after the use
 * of a mask keeps what is stored, see cascade_stale_masks().) */
static gboolean prepare_other(nde_trial *t, gint item_id, const char *name, gchar **err) {
	gboolean common = FALSE;
	if (item_id == t->item_id || same_steps(t, item_id, 0, &common) || !common)
		return TRUE;
	see(&t->after);
	nde_chain *chain = nde_chain_build(item_id);
	see(NULL);
	const gboolean possible = nde_chain_recompute_start(chain) >= 0;
	if (!possible)
		*err = g_strdup_printf(_("layer '%s' depends on this step, and it cannot be calculated again: %s"),
		                       name ? name : "?",
		                       chain->reasons->len ? (const char *)g_ptr_array_index(chain->reasons, 0) :
		                       _("a later step of it is opaque"));
	nde_chain_free(chain);
	return possible;
}

/* ---- linked duplicates --------------------------------------------------- */

static gboolean will_be_remade(const nde_trial *t, gint item_id) {
	for (guint i = 0; i < t->copies->len; i++)
		if (copy_at(t, i)->item_id == item_id)
			return TRUE;
	return FALSE;
}

/* Find the linked duplicates that have to start from other pixels, and see
 * whether their own steps can be replayed on them: all of these, a stored
 * result would not have the change.  @locks: a locked one is refused too. */
static gboolean find_copies(nde_trial *t, gboolean locks, gchar **err) {
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		const nde_pin *source = nde_duplicate_source(rec);
		const gint was = source ? position_of(&t->before, rec->record_id) : -1;
		if (was < 0 || !strcmp(image_sum(&t->before, source->item_id, was), image_sum(&t->after, source->item_id, i)))
			continue;
		const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
		if (!lay && !nde_item_is_retained_input(rec->target_item_id))
			continue;   /* it was removed */
		const char *name = lay && lay->layer_name ? lay->layer_name : "?";
		if (locks && lay && lay->locked) {
			*err = g_strdup_printf(_("layer '%s' is a linked duplicate and would change, but it is locked"), name);
			return FALSE;
		}
		see(&t->after);
		nde_chain *chain = nde_chain_build(rec->target_item_id);
		see(NULL);
		const gboolean possible = !chain->records->len || chain->replayable;
		if (!possible)
			*err = g_strdup_printf(_("layer '%s' is a linked duplicate and would change, but its own steps cannot be "
			                         "calculated again: %s"), name,
			                       chain->reasons->len ? (const char *)g_ptr_array_index(chain->reasons, 0) :
			                       _("one of them is opaque"));
		nde_chain_free(chain);
		if (!possible)
			return FALSE;
		const struct remade copy = { .item_id = rec->target_item_id, .record_id = rec->record_id, .live = lay != NULL,
			.geometry = strcmp(geometry_sum(&t->before, source->item_id, was), geometry_sum(&t->after, source->item_id, i)) };
		g_array_append_val(t->copies, copy);
	}
	return TRUE;
}

static gboolean copy_failed(gint item_id, gchar *why, gchar **err) {
	const flis_layer_t *lay = flis_layer_get_by_id(item_id);
	*err = g_strdup_printf(_("the linked duplicate '%s' cannot be made again: %s"),
	                       lay && lay->layer_name ? lay->layer_name : "?", why ? why : "?");
	g_free(why);
	return FALSE;
}

/* Did a step of a script change the geometry of @item_id before the step @end?  The
 * chain cannot repeat it and does not tell where it put the layer. */
static gboolean script_placed(const nde_trial *t, gint item_id, const nde_record *end) {
	for (guint i = 0; i < t->after.log->len && record_at(&t->after, i) != end; i++)
		if (record_at(&t->after, i)->target_item_id == item_id && nde_record_is_script_geometry(record_at(&t->after, i)))
			return TRUE;
	return FALSE;
}

/* The state that the duplicate made by @rec starts from in the new history */
static gboolean prepare_start(nde_trial *t, const nde_record *rec, gchar **err) {
	const struct remade *copy = NULL;
	for (guint i = 0; i < t->copies->len && !copy; i++)
		if (copy_at(t, i)->record_id == rec->record_id)
			copy = copy_at(t, i);
	if (!copy)
		return TRUE;
	gchar *why = NULL;
	see(&t->after);
	/* without its geometry steps the source is where its own start was */
	const gint source = nde_duplicate_source(rec)->item_id;
	nde_replay_set_joint_reanchor(copy->geometry && !script_placed(t, source, rec));
	nde_state *start = nde_replay_resolve_before(source, rec->record_id, &why);
	nde_replay_set_joint_reanchor(FALSE);
	see(NULL);
	if (!start)
		return copy_failed(copy->item_id, why, err);
	if (start->pix->mask) {
		free_mask(start->pix->mask);
		start->pix->mask = NULL;
		start->pix->mask_active = FALSE;
	}
	if (start->has_pos)
		nde_canvas_moves_unplaced(t->after.log, copy->item_id, rec->record_id, start);
	else
		start->has_pos = nde_checkpoint_baseline_position(copy->item_id, &start->pos_x, &start->pos_y);
	nde_start *value = g_new0(nde_start, 1);
	value->state = start;
	/* one without own steps is what it starts from, nothing has to be stored */
	if (nde_checkpoint_baseline_exists(copy->item_id)) {
		if (!nde_keywords_known(start->pix)) {
			/* the state is from before they were kept */
			nde_state *old = nde_checkpoint_baseline_get(copy->item_id);
			if (old) {
				nde_keywords keys;
				nde_keywords_get(&keys, old->pix);
				nde_keywords_set(&keys, start->pix);
				nde_state_free(old);
			}
		}
		value->snap = nde_snap_create_shared(start, NDE_SNAP_PIN);
		g_clear_pointer(&value->state, nde_state_free);
		if (!value->snap) {
			g_free(value);
			return copy_failed(copy->item_id, g_strdup(_("it could not be stored, is there space in the swap folder?")), err);
		}
	}
	g_hash_table_insert(t->starts, GINT_TO_POINTER(copy->item_id), value);
	return TRUE;
}

/* The new pixels of a duplicate; the last thing that needs the starting states */
static gboolean prepare_result(nde_trial *t, struct remade *copy, gchar **err) {
	if (!copy->live)
		return TRUE;
	gchar *why = NULL;
	see(&t->after);
	nde_chain *chain = nde_chain_build(copy->item_id);
	nde_start *value = g_hash_table_lookup(t->starts, GINT_TO_POINTER(copy->item_id));
	nde_state *start = value->snap ? nde_checkpoint_baseline_get(copy->item_id) : g_steal_pointer(&value->state);
	if (!value->snap)
		g_hash_table_remove(t->starts, GINT_TO_POINTER(copy->item_id));
	if (chain->records->len) {
		nde_replay_set_joint_reanchor(copy->geometry);
		nde_replay_arm_position(start, chain, 0);
		nde_replay_set_joint_reanchor(FALSE);
	} else if (start) {
		start->has_pos = start->has_pos && copy->geometry;
	}
	if (start) {
		copy->result = nde_replay_apply_records(start, chain, 0, chain->records->len, &why);
		nde_replay_settle_position(copy->result, chain, chain->records->len, 0);
	}
	nde_chain_free(chain);
	see(NULL);
	return copy->result || copy_failed(copy->item_id, why, err);
}

void nde_trial_commit_copies(nde_trial *t) {
	GHashTableIter it;
	gpointer item, value;
	g_hash_table_iter_init(&it, t->starts);
	while (g_hash_table_iter_next(&it, &item, &value))
		if (((nde_start *)value)->snap)
			nde_checkpoint_baseline_replace(g_steal_pointer(&((nde_start *)value)->snap), GPOINTER_TO_INT(item));
	g_hash_table_remove_all(t->starts);
	for (guint i = 0; i < t->copies->len; i++) {
		struct remade *copy = copy_at(t, i);
		nde_trial_forget_states(copy->item_id);
		if (copy->result && !nde_commit_result(copy->item_id, g_steal_pointer(&copy->result)))
			copy->live = FALSE;
	}
}

gint nde_trial_copy(const nde_trial *t, guint i) {
	return i < t->copies->len ? copy_at(t, i)->item_id : 0;
}

/* Did one of the steps before the number @before move the layer @item_id on the canvas,
 * or its source before it was duplicated? */
static gboolean is_moved(const struct history *h, gint item_id, guint before) {
	guint where;
	const nde_record *link = link_of(h, item_id, &where);
	if (link && is_moved(h, nde_duplicate_source(link)->item_id, where))
		return TRUE;
	for (guint i = 0; i < before; i++) {
		const nde_record *rec = record_at(h, i);
		if (nde_record_is_geometry_of(rec, item_id) ? rec->scope == NDE_SCOPE_CANVAS || nde_joint_is_geometric_op(rec->op_id)
				: rec->target_item_id == item_id && nde_record_is_script_geometry(rec))
			return TRUE;
	}
	return FALSE;
}

/* The places of the layers that the merge number @i consumed.  The replay gives that of a
 * layer which has a step that moves it (composite_apply()), for another one the merge has
 * it: if the edit took the last such step away, it is where the start of the layer says. */
static gboolean prepare_places(nde_trial *t, guint i, gchar **err) {
	nde_record *rec = record_at(&t->after, i);
	const gint was = nde_composite_is_op(rec->op_id) ? position_of(&t->before, rec->record_id) : -1;
	nde_composite_state *st = was < 0 ? NULL : nde_composite_state_parse(rec->params);
	gboolean ok = TRUE;
	for (guint k = 0; st && k < st->inputs->len && ok; k++) {
		const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, k);
		if (!strcmp(geometry_sum(&t->before, in->item_id, was), geometry_sum(&t->after, in->item_id, i))
				|| (!is_moved(&t->before, in->item_id, was) && !is_moved(&t->after, in->item_id, i)))
			continue;
		gchar *why = NULL;
		nde_state *state = NULL;
		see(&t->after);
		nde_chain *chain = nde_chain_build(in->item_id);
		if (!chain->has_geometry) {
			nde_replay_set_joint_reanchor(TRUE);
			state = nde_replay_resolve_before(in->item_id, rec->record_id, &why);
			nde_replay_set_joint_reanchor(FALSE);
		}
		nde_chain_free(chain);
		see(NULL);
		if (why) {
			*err = g_strdup_printf(_("the merged layer '%s' cannot be put in its new place: %s"), in->name ? in->name : "?", why);
			g_free(why);
			ok = FALSE;
		} else if (state && state->has_pos && (state->pos_x != in->position_x || state->pos_y != in->position_y)) {
			const struct placed p = { rec->record_id, in->item_id, state->pos_x, state->pos_y };
			g_array_append_val(t->placed, p);
			gchar *params = nde_composite_params_place(rec->params, p.item_id, p.x, p.y);
			g_free(rec->params);
			rec->params = params;
		}
		nde_state_free(state);
	}
	nde_composite_state_free(st);
	return ok;
}

static gboolean mask_changes(nde_trial *t, guint i, const flis_layer_t *lay, gboolean lmask);
static void find_solutions(nde_trial *t);
static void look_at_solutions(nde_trial *t);

/* Has the mask of this layer to be made again?  An undo gives the layers that the undone
 * step has changed their own masks back: only a duplicate that follows its source has not
 * got them yet. */
static gboolean mask_is_due(nde_trial *t, const flis_layer_t *lay, gboolean lmask) {
	guint where;
	return !t->is_undo || will_be_remade(t, lay->item_id) ||
			(link_of(&t->after, lay->item_id, &where) && mask_changes(t, where, lay, lmask));
}

static fits *layer_fit(const flis_layer_t *lay) {
	return lay ? lay->fit : NULL;
}

/* The steps of a mask do not have what a script did to the geometry of its layer.  A duplicate
 * that would lose its mask for this after an undo does not follow. */
static gboolean masks_fit(nde_trial *t, gchar **err) {
	for (guint i = 0; t->is_undo && i < t->live->len; i++) {
		const struct live_mask *live = &g_array_index(t->live, struct live_mask, i);
		const fits *fit = layer_fit(flis_layer_get_by_id(live->host));
		for (guint k = 0; k < t->copies->len; k++)
			if (copy_at(t, k)->item_id == live->host && copy_at(t, k)->result)
				fit = copy_at(t, k)->result->pix;
		if (live->mask && fit && (live->rx != fit->rx || live->ry != fit->ry)) {
			*err = unknown_mask();
			return FALSE;
		}
	}
	return TRUE;
}

static gboolean prepare(nde_trial *t, gchar **err) {
	/* what cannot be done at all first, before anything is calculated */
	if (!t->is_undo && !find_copies(t, FALSE, err))
		return FALSE;
	/* in this order, because the mask of a step can depend on those of the
	 * steps before it */
	for (guint i = 0; i < t->after.log->len; i++) {
		nde_record *rec = record_at(&t->after, i);
		if (nde_duplicate_source(rec) && !prepare_start(t, rec, err))
			return FALSE;
		if (t->is_undo && !will_be_remade(t, rec->target_item_id))
			continue;
		const gboolean masked = rec->mask_active;
		for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
			nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (nde_pin_is_mask(pin) && !prepare_use(t, i, pin, err))
				return FALSE;
			if (masked && !rec->mask_active)
				break;     /* the pin was removed, and a step has one mask */
		}
		if (!t->is_undo && !prepare_places(t, i, err))
			return FALSE;
	}
	GSList *layers = is_current_image_flis() && com.uniq ? com.uniq->layers : NULL;
	gboolean ok = TRUE;
	if (!layers && gfit && gfit->mask && gfit->mask->data)
		ok = prepare_live(t, NDE_ITEM_IMAGE, gfit, NDE_ITEM_PLAIN_MASK, NULL, err);
	for (GSList *l = layers; l && ok; l = l->next) {
		flis_layer_t *lay = l->data;
		if (!lay->fit)
			continue;
		if (lay->fit->mask && lay->fit->mask->data && mask_is_due(t, lay, FALSE))
			ok = prepare_live(t, lay->item_id, lay->fit, lay->pmask_item_id, NULL, err);
		if (ok && lay->lmask && lay->lmask->data && mask_is_due(t, lay, TRUE))
			ok = prepare_live(t, lay->item_id, lay->fit, lay->lmask_item_id, lay->lmask, err);
		ok = ok && (t->is_undo || prepare_other(t, lay->item_id, lay->layer_name, err));
	}
	for (guint i = 0; i < t->copies->len && ok; i++)
		ok = prepare_result(t, copy_at(t, i), err);
	return ok && masks_fit(t, err);
}

gboolean nde_trial_prepare(nde_trial *t, gchar **err) {
	current = t;
	t->holds = TRUE;
	nde_mask_states_hold(TRUE);
	t->preparing = TRUE;
	find_solutions(t);
	const gboolean ok = prepare(t, err);
	if (ok)
		look_at_solutions(t);
	t->preparing = FALSE;
	return ok;
}

/* ---- linked duplicates after undo and redo ------------------------------- */

/* Did the duplicate made by @rec have the mask of its source before the undo? */
static gboolean had_mask_of_source(const nde_trial *t, const nde_record *rec, gboolean lmask) {
	for (guint i = 0; i < t->followers->len; i++) {
		const struct follower *f = &g_array_index(t->followers, struct follower, i);
		if (f->record_id == rec->record_id)
			return lmask ? f->lmask : f->mask;
	}
	return FALSE;
}

/* It gets another one in the end: nde_trial_put_own_masks() */
static gboolean gets_own_mask(const nde_trial *t, gint item_id, gboolean lmask) {
	for (guint i = 0; t->own_masks && i < t->own_masks->len; i++) {
		const nde_own_mask *own = &g_array_index(t->own_masks, nde_own_mask, i);
		if (own->item_id == item_id && !own->lmask == !lmask)
			return TRUE;
	}
	return FALSE;
}

/* Does the undo change the mask that the duplicate @lay made by the step number
 * @i of the new history has from its source? */
static gboolean mask_changes(nde_trial *t, guint i, const flis_layer_t *lay, gboolean lmask) {
	const nde_record *rec = record_at(&t->after, i);
	const guint was = position_of(&t->before, rec->record_id);
	const gint mask_item = nde_duplicate_mask_item(rec, lmask);
	const nde_pin *source = nde_duplicate_mask_source(rec, mask_item);
	const gboolean has = lmask ? lay->lmask != NULL : lay->fit->mask != NULL;
	if (!source || gets_own_mask(t, lay->item_id, lmask))
		return FALSE;
	/* it can have been removed from the duplicate */
	if (!has && last_step_of(&t->before, source->item_id, was) && !had_mask_of_source(t, rec, lmask))
		return FALSE;
	return strcmp(mask_sum(&t->before, source->item_id, was), mask_sum(&t->after, source->item_id, i)) != 0;
}

static gboolean same_lmasks(const layermask_t *a, const layermask_t *b) {
	if (!a || !b)
		return a == b;
	return a->w == b->w && a->h == b->h && a->bitpix == b->bitpix && !memcmp(a->data, b->data, a->w * a->h * (a->bitpix / 8));
}

static gboolean same_masks(const fits *a, const fits *b) {
	if (!a->mask || !b->mask)
		return a->mask == b->mask;
	return a->rx == b->rx && a->ry == b->ry && a->mask->bitpix == b->mask->bitpix && a->mask_active == b->mask_active
			&& !memcmp(a->mask->data, b->mask->data, (size_t)a->rx * a->ry * (a->mask->bitpix / 8));
}

/* The history does not know all the masks, and a mask can be lost with a change of the
 * size.  A duplicate that has the mask of its source gets the one that an undo of
 * geometry gives this. */
static void find_followers(nde_trial *t, gint64 next_id) {
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		const nde_pin *source = rec->record_id >= next_id ? nde_duplicate_source(rec) : NULL;
		const flis_layer_t *lay = source ? flis_layer_get_by_id(rec->target_item_id) : NULL;
		const flis_layer_t *src = source ? flis_layer_get_by_id(source->item_id) : NULL;
		if (!layer_fit(lay) || !layer_fit(src))
			continue;
		const struct follower f = { rec->record_id, same_lmasks(lay->lmask, src->lmask), same_masks(lay->fit, src->fit), rec->target_item_id, 0, 0 };
		g_array_append_val(t->followers, f);
	}
}

gboolean nde_duplicate_has_own_mask(const nde_record *rec, gboolean lmask) {
	const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
	const flis_layer_t *src = flis_layer_get_by_id(nde_duplicate_source(rec)->item_id);
	return layer_fit(lay) && layer_fit(src) &&
			!(lmask ? same_lmasks(lay->lmask, src->lmask) : same_masks(lay->fit, src->fit));
}

void nde_own_mask_clear(gpointer own) {
	layermask_free(((nde_own_mask *)own)->mask);
}

void nde_trial_put_own_masks(nde_trial *t) {
	for (guint i = 0; t->own_masks && i < t->own_masks->len; i++) {
		nde_own_mask *own = &g_array_index(t->own_masks, nde_own_mask, i);
		flis_layer_t *lay = flis_layer_get_by_id(own->item_id);
		if (!layer_fit(lay) || !nde_duplicate_linked_to(own->item_id))
			continue;       /* it was separated: it stays as it is */
		if (own->mask && (own->mask->w != lay->fit->rx || own->mask->h != lay->fit->ry)) {
			siril_log_warning(_("A mask of the linked duplicate '%s' does not fit it any more and was not put back\n"),
			                  lay->layer_name ? lay->layer_name : "?");
			continue;
		}
		if (own->lmask) {
			flis_stack_writer_lock();
			layermask_t *old = lay->lmask;
			lay->lmask = g_steal_pointer(&own->mask);
			lay->lmask_item_id = own->mask_item;
			lay->lmask_active = own->active;
			flis_stack_writer_unlock();
			layermask_free_deferred(old);
			gui_iface.flis_invalidate_composite();
		} else {
			mask_t *mask = own->mask ? calloc(1, sizeof(mask_t)) : NULL;
			if (mask) {
				mask->bitpix = own->mask->bitpix;
				mask->data = g_steal_pointer(&own->mask->data);
			}
			const gboolean quiesced = nde_commit_lock(lay->fit);
			mask_t *old = lay->fit->mask;
			lay->fit->mask = mask;
			lay->fit->mask_active = mask && own->active;
			lay->pmask_item_id = own->mask_item;
			nde_commit_unlock(lay->fit, quiesced);
			if (old)
				free_mask(old);
			gui_iface.on_mask_state_changed();
		}
	}
}

nde_trial *nde_trial_of_undo(GPtrArray *after, gint64 next_id, gboolean redo, GArray *own_masks, gchar **err) {
	gboolean linked = FALSE;
	for (guint i = 0; after && i < after->len && !linked; i++)
		linked = nde_duplicate_source(g_ptr_array_index(after, i)) != NULL;
	if (!linked) {
		if (after)
			g_ptr_array_unref(after);
		if (own_masks)
			g_array_unref(own_masks);
		return NULL;
	}
	nde_trial *t = trial_new(0, after);
	t->own_masks = own_masks;
	t->is_undo = TRUE;
	t->is_redo = redo;
	gboolean ok = find_copies(t, TRUE, err);
	find_followers(t, next_id);
	gboolean changes = t->copies->len > 0 || t->followers->len > 0 || own_masks;
	for (guint i = 0; i < t->after.log->len && ok; i++) {
		const nde_record *rec = record_at(&t->after, i);
		const flis_layer_t *lay = nde_duplicate_source(rec) ? flis_layer_get_by_id(rec->target_item_id) : NULL;
		if (!layer_fit(lay) || (!mask_changes(t, i, lay, TRUE) && !mask_changes(t, i, lay, FALSE)))
			continue;
		changes = TRUE;
		if (lay->locked) {
			*err = g_strdup_printf(_("layer '%s' is a linked duplicate and would change, but it is locked"),
			                       lay->layer_name ? lay->layer_name : "?");
			ok = FALSE;
		}
	}
	if (ok && changes)
		return t;
	nde_trial_free(t);
	return NULL;
}

void nde_trial_moved_copy(nde_trial *t, gint item_id, gint dx, gint dy) {
	for (guint i = 0; t && i < t->followers->len; i++) {
		struct follower *f = &g_array_index(t->followers, struct follower, i);
		if (f->item_id == item_id) {
			f->dx += dx;
			f->dy += dy;
		}
	}
}

/* Is the duplicate made by the step number @i what its source is now?  Yes if
 * the undo went back over all that both got since. */
static gboolean is_like_source(nde_trial *t, guint i) {
	const gboolean is_flis = is_current_image_flis();
	const nde_record *link = record_at(&t->after, i);
	const gint copy = link->target_item_id, source = nde_duplicate_source(link)->item_id;
	const flis_layer_t *lay = flis_layer_get_by_id(copy), *src = flis_layer_get_by_id(source);
	if (!layer_fit(lay) || !layer_fit(src))
		return FALSE;
	const gint masks[] = { src->lmask_item_id, src->pmask_item_id, lay->lmask_item_id, lay->pmask_item_id };
	for (guint k = i + 1; k < t->after.log->len; k++) {
		const nde_record *rec = record_at(&t->after, k);
		if (nde_record_is_pixel_step_of(rec, copy, is_flis) || nde_record_is_pixel_step_of(rec, source, is_flis))
			return FALSE;
		for (guint m = 0; m < G_N_ELEMENTS(masks); m++)
			if (masks[m] && rec->target_item_id == masks[m])
				return FALSE;
	}
	return TRUE;
}

static mask_t *mask_copied(const fits *fit) {
	mask_t *m = fit->mask ? calloc(1, sizeof(mask_t)) : NULL;
	const size_t n = m ? (size_t)fit->rx * fit->ry * (fit->mask->bitpix / 8) : 0;
	if (!m || !(m->data = malloc(n))) {
		free(m);
		return NULL;
	}
	m->bitpix = fit->mask->bitpix;
	memcpy(m->data, fit->mask->data, n);
	return m;
}

static layermask_t *lmask_copied(const layermask_t *from) {
	layermask_t *m = from ? calloc(1, sizeof(layermask_t)) : NULL;
	if (!m)
		return NULL;
	*m = *from;
	const size_t n = m->w * m->h * (m->bitpix / 8);
	m->data = malloc(n);
	if (!m->data) {
		free(m);
		return NULL;
	}
	memcpy(m->data, from->data, n);
	return m;
}

/* Does the mask that the duplicate @lay made by the step number @i has from its source
 * have to be replaced, now that the undo is done? */
static gboolean mask_follows(nde_trial *t, guint i, const flis_layer_t *lay, gboolean lmask) {
	const nde_record *rec = record_at(&t->after, i);
	const flis_layer_t *src = flis_layer_get_by_id(nde_duplicate_source(rec)->item_id);
	if (gets_own_mask(t, lay->item_id, lmask))
		return FALSE;
	if (layer_fit(src) && had_mask_of_source(t, rec, lmask))
		return lmask ? !same_lmasks(lay->lmask, src->lmask) : !same_masks(lay->fit, src->fit);
	return mask_changes(t, i, lay, lmask);
}

/* What a duplicate gets from its source, all made before anything of it changes */
struct parts {
	nde_state   *pixels;
	nde_snap    *start;      /* its new baseline, if it has one */
	layermask_t *lmask;
	mask_t      *mask;
	gboolean     new_lmask, new_mask;    /* they change; without a mask, it goes */
};

static void parts_free(struct parts *p) {
	nde_state_free(p->pixels);
	nde_snap_unref(p->start);
	layermask_free(p->lmask);
	if (p->mask)
		free_mask(p->mask);
	memset(p, 0, sizeof(*p));
}

/* The pixels of the layer @src for @copy, which has no steps of its own now */
static gboolean copy_pixels(const flis_layer_t *src, const struct remade *copy, struct parts *p) {
	nde_state *state = p->pixels = nde_state_new(calloc(1, sizeof(fits)));
	if (!state)
		return FALSE;
	g_rw_lock_reader_lock(&src->fit->rwlock);
	const int ret = copyfits(src->fit, state->pix, CP_ALLOC | CP_COPYA | CP_FORMAT, -1);
	if (!ret)
		copy_fits_metadata(src->fit, state->pix);
	g_rw_lock_reader_unlock(&src->fit->rwlock);
	if (ret)
		return FALSE;
	/* it and its start have been moved already, which can be at different places if a
	 * canvas step from between is undone too */
	const flis_layer_t *lay = flis_layer_get_by_id(copy->item_id);
	/* for the steps that redo brings back */
	if (nde_checkpoint_baseline_exists(copy->item_id)) {
		state->has_pos = nde_checkpoint_baseline_position(copy->item_id, &state->pos_x, &state->pos_y);
		p->start = nde_snap_create_shared(state, NDE_SNAP_PIN);
		if (!p->start)
			return FALSE;
		nde_snap_set_keywords_known(p->start);
	}
	state->has_pos = TRUE;
	state->pos_x = lay->position_x;
	state->pos_y = lay->position_y;
	return TRUE;
}

/* Make all that the duplicate of the step number @i needs; @copy is NULL if only
 * its masks change.  FALSE if there is no space for one of these. */
static gboolean make_parts(nde_trial *t, guint i, const struct remade *copy, struct parts *p) {
	const nde_record *rec = record_at(&t->after, i);
	const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
	const flis_layer_t *src = flis_layer_get_by_id(nde_duplicate_source(rec)->item_id);
	p->new_lmask = mask_follows(t, i, lay, TRUE);
	p->new_mask = mask_follows(t, i, lay, FALSE);
	if (copy && !copy_pixels(src, copy, p))
		return FALSE;
	if (p->new_lmask && src->lmask && !(p->lmask = lmask_copied(src->lmask)))
		return FALSE;
	return !p->new_mask || !src->fit->mask || (p->mask = mask_copied(src->fit));
}

/* Put them in place: nothing here can fail */
static void install_parts(const nde_record *rec, struct parts *p) {
	flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
	const flis_layer_t *src = flis_layer_get_by_id(nde_duplicate_source(rec)->item_id);
	/* the old masks first, they may not fit the new pixels */
	layermask_t *old_lmask = NULL;
	if (p->new_lmask) {
		flis_stack_writer_lock();
		old_lmask = g_steal_pointer(&lay->lmask);
		flis_stack_writer_unlock();
	}
	if (p->new_mask) {
		const gboolean quiesced = nde_commit_lock(lay->fit);
		mask_t *old = g_steal_pointer(&lay->fit->mask);
		nde_commit_unlock(lay->fit, quiesced);
		if (old)
			free_mask(old);
	}
	if (p->start)
		nde_checkpoint_baseline_replace(g_steal_pointer(&p->start), lay->item_id);
	if (p->pixels) {
		nde_snapstore_invalidate_from(lay->item_id, 0);
		nde_commit_result(lay->item_id, g_steal_pointer(&p->pixels));
	}
	if (p->new_lmask) {
		flis_stack_writer_lock();
		lay->lmask = g_steal_pointer(&p->lmask);
		lay->lmask_item_id = lay->lmask ? nde_duplicate_mask_item(rec, TRUE) : 0;
		if (lay->lmask && src->lmask_item_id)
			flis_layer_lmask_id(lay);
		flis_stack_writer_unlock();
		layermask_free_deferred(old_lmask);
	}
	if (p->new_mask) {
		const gboolean quiesced = nde_commit_lock(lay->fit);
		lay->fit->mask = g_steal_pointer(&p->mask);
		lay->fit->mask_active = lay->fit->mask && src->fit->mask_active;
		lay->pmask_item_id = lay->fit->mask ? nde_duplicate_mask_item(rec, FALSE) : 0;
		if (lay->fit->mask && src->pmask_item_id)
			flis_layer_pmask_id(lay);
		nde_commit_unlock(lay->fit, quiesced);
		gui_iface.on_mask_state_changed();
	}
}

/* Does the duplicate made by the step number @i change?  *@copy is set if its
 * pixels do. */
static gboolean copy_changes(nde_trial *t, guint i, const struct remade **copy) {
	const nde_record *rec = record_at(&t->after, i);
	*copy = NULL;
	if (!nde_duplicate_source(rec))
		return FALSE;
	for (guint k = 0; k < t->copies->len && !*copy; k++)
		if (copy_at(t, k)->record_id == rec->record_id)
			*copy = copy_at(t, k);
	const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
	return *copy || (layer_fit(lay) && (mask_changes(t, i, lay, TRUE) || mask_changes(t, i, lay, FALSE)));
}

/* The duplicate @item_id stays as it is: @kept has those, with TRUE if what the source is
 * now is not what they were made from, so that their own undone steps do not fit. */
static void keep(nde_trial *t, gint item_id, gboolean earlier, GHashTable *kept) {
	for (guint i = 0; i < t->followers->len; i++) {
		struct follower *f = &g_array_index(t->followers, struct follower, i);
		flis_layer_t *lay = f->item_id == item_id && (f->dx || f->dy) ? flis_layer_get_by_id(item_id) : NULL;
		if (!lay)
			continue;
		lay->position_x -= f->dx;
		lay->position_y -= f->dy;
		nde_checkpoint_shift_item(item_id, -f->dx, -f->dy);
		f->dx = f->dy = 0;
	}
	g_hash_table_insert(kept, GINT_TO_POINTER(item_id), GINT_TO_POINTER(earlier));
	if (earlier)
		undo_forget_redo_of_layer(item_id);
}

/* The duplicate made by @rec stays as it is.  So do its own duplicates, and what
 * these start from is still true. */
static void keep_separate(nde_trial *t, const nde_record *rec, GHashTable *kept) {
	const gint item_id = rec->target_item_id;
	const flis_layer_t *lay = flis_layer_get_by_id(item_id);
	const gint64 began = nde_duplicate_source(rec)->record_id;
	keep(t, item_id, t->is_undo && ((began > 0 && position_of(&t->before, began) < 0) || undo_moved_copy(rec->record_id)), kept);
	nde_duplicate_unlink(item_id);
	siril_log_warning(_("The linked duplicate '%s' could not follow its source: it stays as it is, and is separate now\n"),
	                  lay && lay->layer_name ? lay->layer_name : "?");
}

/* Is @rec a duplicate whose source is one of @kept?  Then it is, too. */
static gboolean source_is_kept(nde_trial *t, const nde_record *rec, GHashTable *kept) {
	gpointer earlier;
	if (!nde_duplicate_source(rec) || !g_hash_table_lookup_extended(kept, GINT_TO_POINTER(nde_duplicate_source(rec)->item_id), NULL, &earlier))
		return FALSE;
	keep(t, rec->target_item_id, GPOINTER_TO_INT(earlier), kept);
	return TRUE;
}

/* Did the undo give the source of the duplicate made by the step number @i another
 * mask, without a step in the history?  There is nothing that would tell a later edit
 * what the duplicate has then. */
static gboolean has_unknown_mask(nde_trial *t, guint i) {
	const nde_record *rec = record_at(&t->after, i);
	const flis_layer_t *lay = nde_duplicate_source(rec) ? flis_layer_get_by_id(rec->target_item_id) : NULL;
	for (int lmask = 0; layer_fit(lay) && lmask < 2; lmask++)
		if (!mask_changes(t, i, lay, lmask) && mask_follows(t, i, lay, lmask))
			return TRUE;
	return FALSE;
}

/* Can that duplicate get it?  If the history knows nothing of the mask that it has, it
 * keeps it when an undo takes that of the source. */
static gboolean unknown_mask_can_follow(nde_trial *t, guint i, gboolean pixels) {
	const nde_record *rec = record_at(&t->after, i);
	const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
	const flis_layer_t *src = flis_layer_get_by_id(nde_duplicate_source(rec)->item_id);
	if (lay->locked || !is_like_source(t, i) ||
			(!pixels && (lay->fit->rx != src->fit->rx || lay->fit->ry != src->fit->ry)))
		return FALSE;
	if (t->is_redo)
		return TRUE;
	return (src->lmask || !lay->lmask || lay->lmask_item_id) && (src->fit->mask || !lay->fit->mask || lay->pmask_item_id);
}

void nde_trial_separate_unknown(nde_trial *t) {
	GHashTable *kept = g_hash_table_new(g_direct_hash, g_direct_equal);
	for (guint i = 0; i < t->after.log->len; i++)
		if (!source_is_kept(t, record_at(&t->after, i), kept) && has_unknown_mask(t, i))
			keep_separate(t, record_at(&t->after, i), kept);
	g_hash_table_destroy(kept);
}

gboolean nde_trial_follow_source(nde_trial *t) {
	const struct remade *copy;
	for (guint i = 0; i < t->after.log->len; i++)
		if (copy_changes(t, i, &copy) && !is_like_source(t, i))
			return FALSE;
	current = t;
	look_at_solutions(t);
	GHashTable *kept = g_hash_table_new(g_direct_hash, g_direct_equal);
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		const gboolean unknown = has_unknown_mask(t, i);
		if (source_is_kept(t, rec, kept) || (!copy_changes(t, i, &copy) && !unknown))
			continue;
		struct parts parts = { 0 };
		if ((!unknown || unknown_mask_can_follow(t, i, copy != NULL)) && make_parts(t, i, copy, &parts))
			install_parts(rec, &parts);
		else
			keep_separate(t, rec, kept);
		parts_free(&parts);
	}
	g_hash_table_destroy(kept);
	gui_iface.flis_invalidate_composite();
	return TRUE;
}

void nde_trial_separate_copies(nde_trial *t) {
	const struct remade *copy;
	GHashTable *kept = g_hash_table_new(g_direct_hash, g_direct_equal);
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		if (!source_is_kept(t, rec, kept) && copy_changes(t, i, &copy))
			keep_separate(t, rec, kept);
	}
	g_hash_table_destroy(kept);
}

void nde_trial_update_chain(const nde_trial *t, nde_chain *chain) {
	for (guint i = 0; i < chain->records->len; i++) {
		nde_record *rec = g_ptr_array_index(chain->records, i);
		const gint k = position_of(&t->after, rec->record_id);
		if (k >= 0)
			nde_record_copy_mask_pins(record_at(&t->after, k), rec);
	}
}

/* ---- plate solutions ------------------------------------------------------ */

/* Are the pixels of @item_id at the same place in both histories? */
static gboolean same_frame(nde_trial *t, gint item_id, guint was, guint is) {
	guint i = 0, k = 0;
	const nde_record *a = nde_item_origin(t->before.log, was, item_id, &i);
	const nde_record *b = nde_item_origin(t->after.log, is, item_id, &k);
	if (!a != !b || (a && a->record_id != b->record_id) ||
			strcmp(geometry_sum(&t->before, item_id, was), geometry_sum(&t->after, item_id, is)))
		return FALSE;
	gboolean same = TRUE;
	if (a && nde_duplicate_source(a)) {
		same = same_frame(t, nde_duplicate_source(a)->item_id, i, k);
	} else if (a) {
		nde_composite_state *s = nde_composite_state_parse(a->params), *u = nde_composite_state_parse(b->params);
		if (s && u && s->inputs->len && u->inputs->len) {
			const nde_composite_input *f = &g_array_index(s->inputs, nde_composite_input, 0);
			const nde_composite_input *g = &g_array_index(u->inputs, nde_composite_input, 0);
			same = f->item_id == g->item_id && f->position_x == g->position_x && f->position_y == g->position_y &&
					s->canvas_w == u->canvas_w && s->canvas_h == u->canvas_h && same_frame(t, f->item_id, i, k);
		}
		nde_composite_state_free(s);
		nde_composite_state_free(u);
	}
	/* these are no steps of the geometry if the size did not change */
	for (; same; i++, k++) {
		while (i < was && !(record_at(&t->before, i)->target_item_id == item_id && nde_step_moves_somehow(record_at(&t->before, i))))
			i++;
		while (k < is && !(record_at(&t->after, k)->target_item_id == item_id && nde_step_moves_somehow(record_at(&t->after, k))))
			k++;
		if (i >= was || k >= is)
			return i >= was && k >= is;
		same = record_at(&t->before, i)->record_id == record_at(&t->after, k)->record_id;
	}
	return same;
}

/* Does the edit take away a step whose result has a later solution than what is before it? */
static gboolean loses_solution(const nde_trial *t) {
	for (guint i = 0; i < t->before.log->len; i++)
		if (nde_step_of_solved_again(record_at(&t->before, i)) &&
				position_of(&t->after, record_at(&t->before, i)->record_id) < 0)
			return TRUE;
	return FALSE;
}

static void path_in(struct history *h, gint item_id, nde_path *p) {
	see(h);
	nde_path_get(p, h->log, h->log->len, item_id, TRUE);
	see(NULL);
}

/* What has to be done with the present solution of an image.  Solving is no step of the history,
 * so the replay may have an older one or none, and so may the stored states that it starts from:
 * the image keeps what it has, wherever the steps tell how the pixels move. */
static void look_at_solution(nde_trial *t, struct solution *s) {
	const guint was = t->before.log->len, is = t->after.log->len;
	if (same_frame(t, s->item_id, was, is)) {
		s->fate = SOLUTION_STAYS;
		return;
	}
	nde_path from, to;
	nde_path_get(&from, t->before.log, was, s->item_id, FALSE);
	nde_path_get(&to, t->after.log, is, s->item_id, FALSE);
	const gboolean led_to = nde_path_leads_to(&from, s->now) && !loses_solution(t);
	const gboolean same_start = from.item_id == to.item_id && from.record_id == to.record_id;
	if (!s->now) {
		/* a resampling can have taken it away, or a script */
		if (from.dropped ? to.dropped : from.costly || (from.valid && from.start && (same_start || !led_to)))
			s->fate = SOLUTION_STAYS;
		else
			s->fate = SOLUTION_REPLAYED;
	} else if (nde_path_change(&from, &to, &s->H)) {
		s->fate = SOLUTION_MOVES;
	} else if (led_to && to.costly && !to.dropped && !s->merged) {
		s->fate = SOLUTION_REPLAYED;     /* it does the registration anyway */
	} else {
		/* this may have to calculate with pixels */
		nde_path_clear(&from);
		nde_path_clear(&to);
		path_in(&t->before, s->item_id, &from);
		path_in(&t->after, s->item_id, &to);
		if (nde_path_change(&from, &to, &s->H))
			s->fate = SOLUTION_MOVES;
		else
			s->fate = !from.valid || !from.start || (nde_path_leads_to(&from, s->now) && !loses_solution(t)) ?
					SOLUTION_REPLAYED : SOLUTION_GOES;
	}
	s->rx = to.rx;
	s->ry = to.ry;
	nde_path_clear(&from);
	nde_path_clear(&to);
}

static struct solution *solution_of(const nde_trial *t, gint item_id) {
	for (guint i = 0; t && t->solutions && i < t->solutions->len; i++)
		if (g_array_index(t->solutions, struct solution, i).item_id == item_id)
			return &g_array_index(t->solutions, struct solution, i);
	return NULL;
}

static void solution_clear(gpointer p) {
	fits f = { 0 };
	f.keywords.wcslib = ((struct solution *)p)->now;
	free_wcs(&f);
}

static void add_solution(nde_trial *t, gint item_id, const fits *image, gboolean merged) {
	struct solution s = { .item_id = item_id, .merged = merged };
	int status = 0;
	s.now = wcs_deepcopy(image->keywords.wcslib, &status);
	g_array_append_val(t->solutions, s);
}

/* The solutions that there are before anything of the edit is stored */
static void find_solutions(nde_trial *t) {
	if (t->solutions)
		return;
	t->solutions = g_array_new(FALSE, FALSE, sizeof(struct solution));
	g_array_set_clear_func(t->solutions, solution_clear);
	if (!is_current_image_flis()) {
		if (gfit)
			add_solution(t, NDE_ITEM_IMAGE, gfit, FALSE);
		return;
	}
	for (GSList *l = com.uniq ? com.uniq->layers : NULL; l; l = l->next) {
		const flis_layer_t *lay = l->data;
		if (lay->fit)
			add_solution(t, lay->item_id, lay->fit, FALSE);
	}
	for (guint i = 0; i < t->before.log->len; i++) {
		nde_composite_state *st = nde_composite_is_op(record_at(&t->before, i)->op_id) ?
				nde_composite_state_parse(record_at(&t->before, i)->params) : NULL;
		for (guint k = 0; st && k < st->inputs->len; k++) {
			const gint item_id = g_array_index(st->inputs, nde_composite_input, k).item_id;
			fits *header = NULL;
			if (!flis_layer_get_by_id(item_id) && !solution_of(t, item_id) &&
					nde_checkpoint_header_get(item_id, &header) && header) {
				add_solution(t, item_id, header, TRUE);
				nde_fits_free(header);
			}
		}
		nde_composite_state_free(st);
	}
}

/* To be called before anything of the edit is stored */
static void look_at_solutions(nde_trial *t) {
	find_solutions(t);
	for (guint i = 0; i < t->solutions->len; i++)
		if (g_array_index(t->solutions, struct solution, i).fate == SOLUTION_NOT_LOOKED_AT)
			look_at_solution(t, &g_array_index(t->solutions, struct solution, i));
}

void nde_trial_give_solution(gint item_id, gint64 record_id, fits *state) {
	struct solution *s = solution_of(current, item_id);
	if (s && current->is_undo && !will_be_remade(current, item_id))
		s = NULL;       /* it is as in the new history already */
	if (s && s->fate == SOLUTION_REPLAYED)
		return;
	fits *header = NULL;
	const fits *live = s ? NULL : nde_edit_target_fits(item_id);
	if (!s && !live && (!nde_checkpoint_header_get(item_id, &header) || !header))
		return;
	struct wcsprm *now = s ? s->now : (live ? live : header)->keywords.wcslib;
	GPtrArray *log = nde_history_snapshot(NULL);
	guint pos = 0;
	while (log && pos < log->len && ((const nde_record *)log->pdata[pos])->record_id != record_id)
		pos++;
	nde_path from = { 0 }, to = { 0 };
	Homography H, back;
	gboolean known = FALSE, dropped = FALSE, keeps = !log;
	cvGetEye(&H);
	if (log && (!s || s->fate == SOLUTION_STAYS || s->fate == SOLUTION_MOVES)) {
		/* back from the end of this history */
		nde_path_from(&to, log, pos, item_id, state->rx, state->ry);
		dropped = to.dropped;
		known = nde_path_back(&to, &back);
		if (known && s && s->fate == SOLUTION_MOVES)
			cvMultH(back, s->H, &H);
		else if (known)
			H = back;
	}
	if (log && !known) {
		/* back to the start in the old one, which can know more, and from there to the step: what is
		 * calculated with pixels for that depends on earlier steps only */
		const GPtrArray *old = s ? current->before.log : log;
		nde_path_clear(&to);
		nde_path_get(&from, old, old->len, item_id, FALSE);
		nde_path_get(&to, log, pos, item_id, TRUE);
		known = nde_path_change(&from, &to, &H);
		dropped = from.dropped && !to.dropped;
		keeps = !known && nde_path_leads_to(&from, now);
	}
	if (!keeps && (now || !known || !dropped)) {
		int status = 0;
		free_wcs(state);
		reset_wcsdata(state);
		state->keywords.wcslib = known ? wcs_deepcopy(now, &status) : NULL;
		if (state->keywords.wcslib)
			reframe_astrometry_data(state, &H);
	}
	nde_path_clear(&from);
	nde_path_clear(&to);
	if (header)
		nde_fits_free(header);
	if (log)
		g_ptr_array_unref(log);
}

static gboolean same_solution(const fits *a, const fits *b) {
	nde_header h, k;
	nde_header_get(&h, a);
	nde_header_get(&k, b);
	return h.naxis && nde_header_same_solution(&h, &k);
}

/* Do it with the solution that @fit has.  @replayed (nullable): what the replay gave */
static void settle_solution(struct solution *s, fits *fit, const fits *replayed) {
	const flis_layer_t *lay = flis_layer_get_by_id(s->item_id);
	if (s->done)
		return;     /* recomputed once more: it is right already */
	s->done = TRUE;
	if (s->fate == SOLUTION_MOVES) {
		reframe_astrometry_data(fit, &s->H);
		/* the centre is written only if a step does it; else it is that of the file, or none */
		if (replayed && same_solution(fit, replayed))
			fit->keywords.wcsdata = replayed->keywords.wcsdata;
	} else if (s->fate == SOLUTION_GOES) {
		free_wcs(fit);
		reset_wcsdata(fit);
		siril_log_warning(_("The plate solution of '%s' has been removed: the history edit changed the geometry in a way "
		                    "that is not known. Solve it again if you need it\n"),
		                  lay && lay->layer_name ? lay->layer_name : s->merged ? _("a merged layer") : _("the image"));
	}
}

/* What the steps of a merged layer give now, NULL if that is not possible */
static nde_state *replay_merged(nde_trial *t, gint item_id) {
	for (guint i = 0; i < t->after.log->len; i++) {
		const nde_record *rec = record_at(&t->after, i);
		if (!nde_composite_is_op(rec->op_id) || rec->target_item_id == item_id || !nde_record_input_by_item(rec, item_id))
			continue;
		gchar *err = NULL;
		nde_state *state = nde_replay_resolve_before(item_id, rec->record_id, &err);
		g_free(err);
		return state;
	}
	return NULL;
}

/* The headers that are kept for merged layers, for the time when the merge is undone */
static void settle_kept_solutions(nde_trial *t) {
	for (guint i = 0; t->solutions && i < t->solutions->len; i++) {
		struct solution *s = &g_array_index(t->solutions, struct solution, i);
		fits *header = NULL;
		if (!s->merged || s->done || s->fate == SOLUTION_STAYS || !nde_checkpoint_header_get(s->item_id, &header) || !header)
			continue;
		if (s->rx && s->ry) {     /* for the centre */
			header->rx = header->naxes[0] = s->rx;
			header->ry = header->naxes[1] = s->ry;
		}
		nde_state *state = s->fate == SOLUTION_GOES ? NULL : replay_merged(t, s->item_id);
		if (s->fate == SOLUTION_REPLAYED && state && state->pix->keywords.wcslib) {
			/* not solved again */
			free_wcs(header);
			header->keywords.wcslib = g_steal_pointer(&state->pix->keywords.wcslib);
			header->keywords.wcsdata = state->pix->keywords.wcsdata;
		}
		settle_solution(s, header, state ? state->pix : NULL);
		nde_state_free(state);
		nde_checkpoint_header_store(header, s->item_id);
		nde_fits_free(header);
	}
}

gboolean nde_trial_keeps_solution(gint item_id, const fits *replayed) {
	struct solution *s = solution_of(current, item_id);
	/* the replay has none, and the present one is not right for the new pixels */
	if (s && s->fate == SOLUTION_REPLAYED && s->now && !replayed->keywords.wcslib)
		s->fate = SOLUTION_GOES;
	return s && (s->fate != SOLUTION_REPLAYED || s->done);
}

void nde_trial_settle_solution(gint item_id, fits *fit, const fits *replayed) {
	struct solution *s = solution_of(current, item_id);
	if (s)
		settle_solution(s, fit, replayed);
}

/* ---- when it is done ----------------------------------------------------- */

void nde_trial_commit(nde_trial *t) {
	if (!t)
		return;
	nde_trial_leave(t);
	nde_history_set_mask_pins(t->after.log);
	for (guint i = 0; i < t->placed->len; i++) {
		const struct placed *p = &g_array_index(t->placed, struct placed, i);
		nde_history_place_input(p->record_id, p->item_id, p->x, p->y);
	}
	/* merged layers whose processing mask is gone */
	for (guint i = 0; i < t->after.log->len; i++)
		for (guint k = 0; nde_composite_is_op(record_at(&t->after, i)->op_id) && k < t->gone->len; k++)
			if (is_gone(t, g_array_index(t->gone, gint, k), i))
				nde_history_drop_mask_input(record_at(&t->after, i)->record_id, g_array_index(t->gone, gint, k));
}

/* ---- the images that depend on the edited one ---------------------------- */

void nde_trial_merge_has_no_mask(nde_trial *t, gint64 record_id, gint mask_item) {
	nde_record *rec = record_at(&t->after, position_of(&t->after, record_id));
	gchar *params = nde_composite_is_op(rec->op_id) ? nde_composite_params_drop_mask(rec->params, mask_item) : NULL;
	if (!params)
		return;
	g_free(rec->params);
	rec->params = params;
	const nde_pin *pin = nde_record_input_by_item(rec, mask_item);
	g_autofree gchar *role = pin ? g_strdup(pin->role) : NULL;
	if (role)
		nde_record_drop_input(rec, role);
}

void nde_trial_look_ahead(nde_trial *t, const nde_state *result) {
	current = t;
	look_at_solutions(t);
	t->looks_ahead = TRUE;
	t->result = result;
	/* as nde_trial_commit() does it in the real history */
	for (guint i = 0; i < t->after.log->len; i++)
		for (guint k = 0; k < t->gone->len; k++)
			if (is_gone(t, g_array_index(t->gone, gint, k), i))
				nde_trial_merge_has_no_mask(t, record_at(&t->after, i)->record_id, g_array_index(t->gone, gint, k));
	nde_trial_enter(t);
}

void nde_trial_looked_ahead(nde_trial *t) {
	nde_trial_leave(t);
	t->looks_ahead = FALSE;
	t->result = NULL;
}

gboolean nde_trial_looks_ahead(void) {
	return current && current->looks_ahead;
}

GPtrArray *nde_trial_log(nde_trial *t) {
	return t->after.log;
}

static struct ahead *ahead_of(gint item_id) {
	return current ? g_hash_table_lookup(current->ahead, GINT_TO_POINTER(item_id)) : NULL;
}

void nde_trial_forget_states(gint item_id) {
	struct ahead *a = ahead_of(item_id);
	if (nde_trial_looks_ahead()) {
		/* again only if another one was cleared since: it may have been read before that */
		if (a && a->forgotten == current->forgotten)
			return;
		if (!a) {
			a = g_new0(struct ahead, 1);
			g_hash_table_insert(current->ahead, GINT_TO_POINTER(item_id), a);
		}
		a->forgotten = ++current->forgotten;
	} else if (a) {
		return;    /* done, and what is there now is right */
	}
	nde_snapstore_invalidate_from(item_id, 0);
}

gboolean nde_trial_has_result(gint item_id, gboolean reanchor) {
	const struct ahead *a = ahead_of(item_id);
	return a && a->state && a->reanchor == reanchor && a->forgotten == current->forgotten;
}

void nde_trial_keep_result(gint item_id, nde_state *result, gboolean reanchor) {
	struct ahead *a = ahead_of(item_id);
	if (a->calculated)     /* another one now, and what was made from it is not right any more */
		a->forgotten = ++current->forgotten;
	nde_state_free(a->state);
	a->state = result;
	a->calculated = result != NULL;
	a->reanchor = reanchor;
}

gboolean nde_trial_take_result(gint item_id, nde_state **result) {
	struct ahead *a = ahead_of(item_id);
	*result = a ? g_steal_pointer(&a->state) : NULL;
	return a && a->calculated;
}

gboolean nde_trial_keep_step_result(const nde_record *rec, const nde_state *state, gchar **err) {
	/* not for a check or a preview, nor for what the steps gave before the edit */
	if (!current || (nde_history_is_overlaid() ? sees_before : !current->is_done && !current->installs))
		return TRUE;
	nde_snap *snap = nde_snap_create_as(state, NDE_SNAP_PIN);
	if (!snap) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): its result could not be stored, is there space in the swap folder?"),
		                       rec->record_id, rec->summary ? rec->summary : "?");
		return FALSE;
	}
	if (current->installs) {
		nde_checkpoint_output_replace(snap, rec->record_id, rec->target_item_id);
	} else {
		gint64 *key = g_new(gint64, 1);
		*key = rec->record_id;
		g_hash_table_replace(current->step_results, key, snap);
	}
	return TRUE;
}

void nde_trial_installs_results(nde_trial *t) {
	t->installs = TRUE;
	GHashTableIter it;
	gpointer id, snap;
	g_hash_table_iter_init(&it, t->step_results);
	while (g_hash_table_iter_next(&it, &id, &snap)) {
		const gint i = position_of(&t->after, *(gint64 *)id);
		if (i >= 0)
			nde_checkpoint_output_replace(nde_snap_ref(snap), *(gint64 *)id, record_at(&t->after, i)->target_item_id);
	}
	g_hash_table_remove_all(t->step_results);
	settle_kept_solutions(t);
}

const nde_state *nde_trial_result_of(gint item_id) {
	if (!nde_trial_looks_ahead())
		return NULL;
	const struct ahead *a = ahead_of(item_id);
	if (a && a->state)
		return a->state;
	for (guint i = 0; i < current->copies->len; i++)
		if (copy_at(current, i)->item_id == item_id)
			return copy_at(current, i)->result;
	return current->item_id == item_id ? current->result : NULL;
}

static void mask_removed(const fits *target) {
	gui_iface.on_mask_state_changed();
	if (target == gfit)
		gui_iface.update_mask_enable(FALSE);
}

static void install_mask(struct live_mask *live) {
	flis_layer_t *lay = live->host > 0 ? flis_layer_get_by_id(live->host) : NULL;
	fits *target = nde_edit_target_fits(live->host);
	live->installed = TRUE;
	if (!target || (live->lmask && !lay))
		return;
	mask_t *mask = live->rx == target->rx && live->ry == target->ry ? g_steal_pointer(&live->mask) : NULL;
	if (live->lmask) {
		layermask_t *lmask = mask ? calloc(1, sizeof(layermask_t)) : NULL;
		if (lmask) {
			lmask->w = live->rx;
			lmask->h = live->ry;
			lmask->bitpix = mask->bitpix;
			lmask->data = mask->data;
			mask->data = NULL;
		}
		if (mask)
			free_mask(mask);
		flis_stack_writer_lock();
		layermask_t *old = lay->lmask;
		lay->lmask = lmask;
		if (!lmask)
			lay->lmask_item_id = 0;
		flis_stack_writer_unlock();
		layermask_free_deferred(old);
		gui_iface.flis_invalidate_composite();
		if (!lmask)
			siril_log_warning(_("The history edit changed the geometry of layer '%s': its layer mask "
			                    "no longer matches and has been removed\n"), lay->layer_name ? lay->layer_name : "?");
		return;
	}
	const gboolean quiesced = nde_commit_lock(target);
	mask_t *old = target->mask;
	target->mask = mask;
	if (!mask)
		target->mask_active = FALSE;
	nde_commit_unlock(target, quiesced);
	if (old)
		free_mask(old);
	if (mask) {
		gui_iface.on_mask_state_changed();
	} else {
		if (live->deleted)
			siril_log_message(_("The mask is removed with the step that built it\n"));
		else
			siril_log_warning(_("The history edit changed the geometry of the image: its mask no longer "
			                    "matches and has been removed\n"));
		mask_removed(target);
	}
}

void nde_trial_install_masks(gint item_id, fits *old) {
	for (guint i = 0; current && i < current->live->len; i++) {
		struct live_mask *live = &g_array_index(current->live, struct live_mask, i);
		if (live->installed || live->host != item_id)
			continue;
		if (!live->lmask && old && old->mask) {
			/* it stayed with the pixels because of its size */
			fits *target = nde_edit_target_fits(item_id);
			if (target)
				target->mask_active = old->mask_active;
			free_mask(old->mask);
			old->mask = NULL;
		}
		install_mask(live);
	}
}

void nde_trial_install_other_masks(nde_trial *t) {
	for (guint i = 0; i < t->live->len; i++) {
		struct live_mask *live = &g_array_index(t->live, struct live_mask, i);
		if (!live->installed)
			install_mask(live);
	}
}

/* or the source of a linked duplicate, before that was made */
static gboolean has_resampling(const struct history *h, gint item_id, guint end) {
	guint where;
	const nde_record *link = link_of(h, item_id, &where);
	if (link && has_resampling(h, nde_duplicate_source(link)->item_id, where))
		return TRUE;
	for (guint i = 0; i < end; i++)
		if (!g_strcmp0(record_at(h, i)->op_id, op_desc_resample.id) &&
				nde_record_is_geometry_of(record_at(h, i), item_id))
			return TRUE;
	return FALSE;
}

gboolean nde_trial_changes_scale(gint item_id) {
	/* the new size is recorded: the factor depends on the steps before it */
	return current && (has_resampling(&current->before, item_id, current->before.log->len) ||
			has_resampling(&current->after, item_id, current->after.log->len)) &&
			strcmp(geometry_sum(&current->before, item_id, current->before.log->len),
			       geometry_sum(&current->after, item_id, current->after.log->len));
}

static void set_canvas(gint w, gint h) {
	if (w <= 0 || h <= 0 || (com.uniq->canvas_w == (guint)w && com.uniq->canvas_h == (guint)h))
		return;
	com.uniq->canvas_w = (guint)w;
	com.uniq->canvas_h = (guint)h;
	gui_iface.flis_invalidate_composite();
	siril_log_message(_("Canvas resized to %dx%d, as the changed history gives it\n"), w, h);
}

void nde_trial_settle_canvas(nde_trial *t) {
	if (!is_current_image_flis() || !com.uniq || !com.uniq->layers)
		return;
	gint w = 0, h = 0;
	if (t->image_is_canvas && !nde_canvas_size_at(t->before.log, 0, &w, &h)
			&& !nde_canvas_size_at(t->after.log, 0, &w, &h)) {
		/* A plain image is its canvas.  Saved with its history it has a canvas
		 * of the size that it had then, which no step tells. */
		const flis_layer_t *lay = com.uniq->layers->data;
		if (lay->fit && !lay->position_x && !lay->position_y)
			set_canvas(lay->fit->rx, lay->fit->ry);
		return;
	}
	/* only a registration depends on the other steps */
	const gint base = ((flis_layer_t *)com.uniq->layers->data)->item_id;
	gboolean changed = FALSE;
	for (guint i = 0; i < t->before.log->len && !changed; i++) {
		const nde_record *rec = record_at(&t->before, i);
		if (!nde_joint_is_geometric_op(rec->op_id))
			continue;
		const gint now = position_of(&t->after, rec->record_id);
		changed = now < 0 || strcmp(geometry_sum(&t->before, base, i + 1), geometry_sum(&t->after, base, now + 1));
	}
	if (!changed || (!nde_canvas_size_at(t->after.log, G_MAXUINT, &w, &h) &&
	                 !nde_canvas_size_at(t->before.log, 0, &w, &h)))
		return;
	set_canvas(w, h);
}

gboolean nde_trial_offer_mask(nde_trial *t, gint item_id, guint rx, guint ry, mask_t *mask) {
	for (guint i = 0; i < t->live->len; i++) {
		struct live_mask *live = &g_array_index(t->live, struct live_mask, i);
		if (live->host != item_id || live->lmask || live->mask)
			continue;
		live->rx = rx;
		live->ry = ry;
		live->mask = mask;
		return TRUE;
	}
	return FALSE;
}

guint nde_trial_stale_items(const nde_trial *t, gint **items) {
	*items = &g_array_index(t->stale_items, gint, 0);
	return t->stale_items->len;
}

gboolean nde_trial_made_mask(const nde_trial *t, gint item_id) {
	for (guint i = 0; i < t->live->len; i++) {
		const struct live_mask *live = &g_array_index(t->live, struct live_mask, i);
		if (live->item_id == item_id && live->mask)
			return TRUE;
	}
	return FALSE;
}

/* ---- files of older versions --------------------------------------------- */

void nde_masks_adopt_legacy(void) {
	GPtrArray *log = nde_history_snapshot(NULL);
	GPtrArray *masks = g_ptr_array_new_with_free_func((GDestroyNotify)nde_state_free);
	GPtrArray *pins = g_ptr_array_new();     /* the last use of each */
	for (guint i = log ? log->len : 0; i-- > 0;) {
		const nde_record *rec = g_ptr_array_index(log, i);
		for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
			nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (!nde_pin_is_mask(pin) || pin->state)
				continue;
			const nde_pin *later = NULL;
			for (guint j = 0; j < pins->len && !later; j++) {
				const nde_pin *q = g_ptr_array_index(pins, j);
				if (q->item_id == pin->item_id && q->record_id == pin->record_id)
					later = q;
			}
			if (later) {
				pin->state = later->state;
				pin->unsure = TRUE;
				continue;
			}
			nde_state *mask = nde_checkpoint_get_at(pin->item_id, pin->record_id);
			pin->state = mask ? nde_mask_state_of(mask->pix) : 0;
			if (!pin->state) {
				nde_state_free(mask);
				continue;
			}
			g_ptr_array_add(masks, mask);
			g_ptr_array_add(pins, pin);
		}
	}
	/* first out with the old ones, which are in the way of the budget and
	 * would be written into the next file again */
	for (guint i = 0; i < pins->len; i++) {
		const nde_pin *pin = g_ptr_array_index(pins, i);
		if (pin->record_id)
			nde_checkpoint_output_drop(pin->record_id);
		else
			nde_checkpoint_drop(pin->item_id);
	}
	for (guint i = 0; i < pins->len; i++) {
		const nde_pin *pin = g_ptr_array_index(pins, i);
		const nde_state *mask = g_ptr_array_index(masks, i);
		nde_mask_state_store(mask->pix, pin->item_id, pin->record_id);
	}
	if (pins->len)
		nde_history_set_mask_pins(log);
	g_ptr_array_unref(pins);
	g_ptr_array_unref(masks);
	if (log)
		g_ptr_array_unref(log);
}

/* Do the steps that can be replayed make the present pixels of the image? */
static gboolean gives_the_image(gint item_id, const fits *fit) {
	nde_chain *chain = nde_chain_build(item_id);
	gboolean same = chain->tail_replayable || chain->replayable;
	if (same && chain->records->len > chain->tail_start) {
		gchar *err = NULL;
		fits *made = chain->replayable ? nde_chain_replay(chain, &err) : nde_chain_replay_tail(chain, &err);
		same = made && made->rx == fit->rx && made->ry == fit->ry && made->naxes[2] == fit->naxes[2]
				&& made->type == fit->type;
		const size_t n = same ? (size_t)fit->rx * fit->ry * fit->naxes[2] : 0;
		for (size_t i = 0; i < n && same; i++)
			same = fit->type == DATA_FLOAT ? !(fabsf(made->fdata[i] - fit->fdata[i]) > 1e-5f)
			                               : abs(made->data[i] - fit->data[i]) <= 1;
		mask_fits_free(made);
		g_free(err);
	}
	nde_chain_free(chain);
	return same;
}

static gboolean gives_the_document(GPtrArray *log) {
	nde_history_overlay(log);
	gboolean same = TRUE;
	if (is_current_image_flis()) {
		for (GSList *l = com.uniq ? com.uniq->layers : NULL; l && same; l = l->next) {
			const flis_layer_t *lay = l->data;
			same = lay->fit && gives_the_image(lay->item_id, lay->fit);
		}
	} else {
		same = gives_the_image(NDE_ITEM_IMAGE, gfit);
	}
	nde_history_overlay(NULL);
	return same;
}

/* A step before an opaque one is not replayed, so that it did not show whether
 * its mask is right */
static gboolean was_replayed(const nde_record *rec) {
	nde_chain *chain = nde_chain_build(rec->target_item_id);
	gboolean r = FALSE;
	for (guint i = chain->tail_start; i < chain->records->len && !r; i++)
		r = ((nde_record *)g_ptr_array_index(chain->records, i))->record_id == rec->record_id;
	nde_chain_free(chain);
	return r;
}

void nde_masks_settle(void) {
	struct history h = { 0 };
	history_take(&h, nde_history_snapshot(NULL));
	GPtrArray *pins = g_ptr_array_new();
	GArray *where = g_array_new(FALSE, FALSE, sizeof(guint));
	for (guint i = 0; i < h.log->len; i++) {
		const nde_record *rec = record_at(&h, i);
		for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
			nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (!pin->unsure || !was_replayed(rec))
				continue;
			pin->unsure = FALSE;
			g_ptr_array_add(pins, pin);
			g_array_append_val(where, i);
		}
	}
	if (pins->len) {
		siril_log_message(_("Checking the masks in the history of this file, which an older version wrote...\n"));
		nde_mask_states_hold(TRUE);
		gboolean right = gives_the_document(h.log);
		if (!right) {
			/* The usual reason: a geometry step between two uses of the mask */
			gboolean made = TRUE;
			for (guint i = 0; i < pins->len && made; i++) {
				nde_pin *pin = g_ptr_array_index(pins, i);
				gchar *err = NULL;
				fits *mask = make_mask(&h, pin->item_id, g_array_index(where, guint, i), NULL, &err);
				g_free(err);
				made = mask != NULL;
				if (made)
					pin->state = nde_mask_state_store(mask, pin->item_id, pin->record_id);
				mask_fits_free(mask);
			}
			right = made && gives_the_document(h.log);
		}
		if (right)
			nde_history_set_mask_pins(h.log);
		else
			siril_log_warning(_("This file does not have all the masks that its history used: "
			                    "some of its steps cannot be edited\n"));
		nde_mask_states_hold(FALSE);
		nde_mask_states_collect();
	}
	g_ptr_array_unref(pins);
	g_array_unref(where);
	history_free(&h);
}
