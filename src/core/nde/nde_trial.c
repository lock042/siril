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

#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_trial.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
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
	fits    *mask;          /* the new one, NULL: it is removed */
	gboolean installed;
};

struct nde_trial {
	gint        item_id;
	gint        gone;       /* nde_trial_mask_is_gone() */
	struct history before, after;
	gboolean    holds;      /* stored masks that no history names yet */
	GArray     *live;       /* struct live_mask */
	GHashTable *made;       /* checksum of a mask in @after -> guint64* state */
	GArray     *stale_items;    /* gint */
	gboolean    image_is_canvas;    /* before the edit, see lone_image() */
};

/* The edit that is running; used by its thread only */
static nde_trial *current;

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

nde_trial *nde_trial_new(gint item_id) {
	nde_trial *t = g_new0(nde_trial, 1);
	t->item_id = item_id;
	history_take(&t->before, nde_history_snapshot(NULL));
	history_take(&t->after, nde_history_snapshot(NULL));
	t->live = g_array_new(FALSE, TRUE, sizeof(struct live_mask));
	t->made = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);
	t->stale_items = g_array_new(FALSE, FALSE, sizeof(gint));
	t->image_is_canvas = lone_image() != NULL;
	return t;
}

static void mask_fits_free(fits *mask) {
	if (mask) {
		clearfits(mask);
		free(mask);
	}
}

void nde_trial_free(nde_trial *t) {
	if (!t)
		return;
	nde_trial_leave(t);
	if (current == t)
		current = NULL;
	for (guint i = 0; i < t->live->len; i++)
		mask_fits_free(g_array_index(t->live, struct live_mask, i).mask);
	g_array_unref(t->live);
	g_array_unref(t->stale_items);
	g_hash_table_destroy(t->made);
	history_free(&t->before);
	history_free(&t->after);
	if (t->holds) {
		nde_mask_states_hold(FALSE);
		nde_mask_states_collect();
	}
	g_free(t);
}

void nde_trial_amend(nde_trial *t, gint64 record_id, const gchar *new_params) {
	const gint i = position_of(&t->after, record_id);
	if (i < 0)
		return;
	nde_record *rec = record_at(&t->after, i);
	g_free(rec->params);
	rec->params = g_strdup(new_params);
	nde_joint_sync_outputs(rec);
}

void nde_trial_delete(nde_trial *t, gint64 record_id) {
	const gint i = position_of(&t->after, record_id);
	if (i >= 0)
		g_ptr_array_remove_index(t->after.log, i);
}

void nde_trial_mask_is_gone(nde_trial *t, gint mask_item) {
	t->gone = mask_item;
}

void nde_trial_move(nde_trial *t, gint64 record_id, gint64 before_id) {
	const gint from = position_of(&t->after, record_id);
	if (from < 0)
		return;
	nde_record *rec = g_ptr_array_steal_index(t->after.log, from);
	g_ptr_array_insert(t->after.log, before_id ? position_of(&t->after, before_id) : -1, rec);
}

void nde_trial_is_done(nde_trial *t, const GArray *inserted) {
	history_take(&t->after, nde_history_snapshot(NULL));
	for (guint i = 0; inserted && i < inserted->len; i++) {
		const gint k = position_of(&t->before, g_array_index(inserted, gint64, i));
		if (k >= 0)
			g_ptr_array_remove_index(t->before.log, k);
	}
}

void nde_trial_enter(nde_trial *t) {
	nde_history_overlay(t->after.log);
}

void nde_trial_leave(nde_trial *t) {
	(void)t;
	if (nde_history_is_overlaid())
		nde_history_overlay(NULL);
}

gboolean nde_trial_may_deposit(gint item_id) {
	return !nde_history_is_overlaid() || (current && current->item_id == item_id);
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

/* Everything that the step number @i depends on, except the image itself */
static void add_step(struct history *h, GString *s, guint i) {
	const nde_record *rec = record_at(h, i);
	g_string_append_printf(s, "%s v%d %s\n", rec->op_id ? rec->op_id : "?", rec->op_version,
	                       rec->params ? rec->params : "");
	if (rec->tier == NDE_TIER_C)
		g_string_append_printf(s, "%" G_GINT64_FORMAT "\n", rec->record_id);
	for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
		const nde_pin *pin = g_ptr_array_index(rec->inputs, k);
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

/* The pixels of an image before the step number @before */
static const gchar *image_sum(struct history *h, gint item_id, guint before) {
	const gboolean is_flis = is_current_image_flis();
	while (before > 0 && !nde_record_is_pixel_step_of(record_at(h, before - 1), item_id, is_flis))
		before--;
	gchar *key;
	const gchar *sum = lookup(h, 'i', item_id, before, &key);
	if (sum)
		return sum;
	GString *s = g_string_new(NULL);
	g_string_append_printf(s, "%d\n", item_id);
	for (guint i = 0; i < before; i++) {
		const nde_record *rec = record_at(h, i);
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
	for (guint i = 0; i < before; i++)
		if (nde_record_is_geometry_of(record_at(h, i), item_id))
			add_step(h, s, i);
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
		} else if (exists && host && nde_record_is_geometry_of(rec, host)) {
			add_step(h, s, i);
		}
	}
	return remember(h, key, s);
}

/* ---- making masks -------------------------------------------------------- */

/* The mask before the step number @before, from its steps in the history @h, as
 * an image; NULL with @err. */
static fits *make_mask(struct history *h, gint mask_item, guint before, gchar **err) {
	nde_history_overlay(h->log);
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
	if (!out && !*err)
		*err = g_strdup(chain->reasons->len ? g_ptr_array_index(chain->reasons, 0)
		                                    : _("the steps of the mask do not give it"));
	nde_chain_free(chain);
	nde_history_overlay(NULL);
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

/* Whether the steps of the present history give this mask */
static gboolean is_derived(nde_trial *t, gint mask_item, guint before, const fits *mask) {
	gchar *err = NULL;
	fits *made = mask_item ? make_mask(&t->before, mask_item, before, &err) : NULL;
	const gboolean r = same_mask(made, mask);
	mask_fits_free(made);
	g_free(err);
	return r;
}

static gint64 last_step_of(const struct history *h, gint item_id, guint before) {
	gint64 id = 0;
	for (guint i = 0; i < before; i++)
		if (record_at(h, i)->target_item_id == item_id)
			id = record_at(h, i)->record_id;
	return id;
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
	if (t->gone && mask_item == t->gone && !last_step_of(&t->after, mask_item, i)) {
		if (!last_step_of(&t->before, mask_item, was)) {
			*err = g_strdup_printf(_("step %" G_GINT64_FORMAT " (%s) uses an earlier mask in this place that was "
			                         "not made by steps of the history, so the later steps cannot be made to use it"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			return FALSE;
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
		if (!stored)
			return TRUE;   /* the replay says it, if it needs the mask */
		pin->origin = is_derived(t, mask_item, was, stored) ? NDE_MASK_DERIVED : NDE_MASK_GIVEN;
		mask_fits_free(stored);
	}
	if (pin->origin == NDE_MASK_GIVEN) {
		if (!other_geometry && !strcmp(own_steps_sum(&t->before, mask_item, was), own_steps_sum(&t->after, mask_item, i)))
			return TRUE;
		/* its steps are there, but cannot be replayed */
		gchar *why = NULL;
		if (last_step_of(&t->before, mask_item, was))
			mask_fits_free(make_mask(&t->before, mask_item, was, &why));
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
		fits *mask = make_mask(&t->after, mask_item, i, &why);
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

static gboolean prepare_live(nde_trial *t, gint host, fits *fit, gint mask_item,
                             const layermask_t *lmask, gchar **err) {
	const guint was = t->before.log->len, is = t->after.log->len;
	const gboolean other_geometry = strcmp(geometry_sum(&t->before, host, was), geometry_sum(&t->after, host, is));
	const gchar *old_sum = mask_sum(&t->before, mask_item, was);
	if (!other_geometry && !strcmp(old_sum, mask_sum(&t->after, mask_item, is)))
		return TRUE;
	g_rw_lock_reader_lock(&fit->rwlock);
	fits *mask = live_mask_image(fit, lmask);
	g_rw_lock_reader_unlock(&fit->rwlock);
	const gboolean derived = mask && (is_known(t, mask_item, old_sum, mask) || is_derived(t, mask_item, was, mask));
	mask_fits_free(mask);
	struct live_mask live = { .host = host, .item_id = mask_item, .lmask = lmask != NULL };
	if (derived && t->gone && mask_item == t->gone && !last_step_of(&t->after, mask_item, is)) {
		live.deleted = TRUE;
	} else if (derived) {
		live.mask = make_mask(&t->after, mask_item, is, err);
		if (!live.mask)
			return FALSE;
	} else if (strcmp(own_steps_sum(&t->before, mask_item, was), own_steps_sum(&t->after, mask_item, is))) {
		*err = g_strdup(_("the steps of the history do not give the present mask, so it cannot "
		                  "be made again to match this change"));
		return FALSE;
	} else if (!other_geometry) {
		return TRUE;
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
	nde_history_overlay(t->after.log);
	nde_chain *chain = nde_chain_build(item_id);
	nde_history_overlay(NULL);
	const gboolean possible = nde_chain_recompute_start(chain) >= 0;
	if (!possible)
		*err = g_strdup_printf(_("layer '%s' depends on this step, and it cannot be calculated again: %s"),
		                       name ? name : "?",
		                       chain->reasons->len ? (const char *)g_ptr_array_index(chain->reasons, 0) :
		                       _("a later step of it is opaque"));
	nde_chain_free(chain);
	return possible;
}

gboolean nde_trial_prepare(nde_trial *t, gchar **err) {
	current = t;
	t->holds = TRUE;
	nde_mask_states_hold(TRUE);
	/* in this order, because the mask of a step can depend on those of the
	 * steps before it */
	for (guint i = 0; i < t->after.log->len; i++) {
		nde_record *rec = record_at(&t->after, i);
		const gboolean masked = rec->mask_active;
		for (guint k = 0; rec->inputs && k < rec->inputs->len; k++) {
			nde_pin *pin = g_ptr_array_index(rec->inputs, k);
			if (nde_pin_is_mask(pin) && !prepare_use(t, i, pin, err))
				return FALSE;
			if (masked && !rec->mask_active)
				break;     /* the pin was removed, and a step has one mask */
		}
	}
	GSList *layers = is_current_image_flis() && com.uniq ? com.uniq->layers : NULL;
	gboolean ok = TRUE;
	if (!layers && gfit && gfit->mask && gfit->mask->data)
		ok = prepare_live(t, NDE_ITEM_IMAGE, gfit, NDE_ITEM_PLAIN_MASK, NULL, err);
	for (GSList *l = layers; l && ok; l = l->next) {
		flis_layer_t *lay = l->data;
		if (!lay->fit)
			continue;
		if (lay->fit->mask && lay->fit->mask->data)
			ok = prepare_live(t, lay->item_id, lay->fit, lay->pmask_item_id, NULL, err);
		if (ok && lay->lmask && lay->lmask->data)
			ok = prepare_live(t, lay->item_id, lay->fit, lay->lmask_item_id, lay->lmask, err);
		ok = ok && prepare_other(t, lay->item_id, lay->layer_name, err);
	}
	return ok;
}

void nde_trial_update_chain(const nde_trial *t, nde_chain *chain) {
	for (guint i = 0; i < chain->records->len; i++) {
		nde_record *rec = g_ptr_array_index(chain->records, i);
		const gint k = position_of(&t->after, rec->record_id);
		if (k >= 0)
			nde_record_copy_mask_pins(record_at(&t->after, k), rec);
	}
}

/* ---- when it is done ----------------------------------------------------- */

void nde_trial_commit(nde_trial *t) {
	if (!t)
		return;
	nde_trial_leave(t);
	nde_history_set_mask_pins(t->after.log);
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
	mask_t *mask = live->mask && live->mask->rx == target->rx && live->mask->ry == target->ry ?
			fits_to_mask(live->mask) : NULL;
	if (live->lmask) {
		layermask_t *lmask = mask ? calloc(1, sizeof(layermask_t)) : NULL;
		if (lmask) {
			lmask->w = live->mask->rx;
			lmask->h = live->mask->ry;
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

static gboolean has_resampling(const struct history *h, gint item_id) {
	for (guint i = 0; i < h->log->len; i++)
		if (!g_strcmp0(record_at(h, i)->op_id, op_desc_resample.id) &&
				nde_record_is_geometry_of(record_at(h, i), item_id))
			return TRUE;
	return FALSE;
}

gboolean nde_trial_changes_scale(gint item_id) {
	/* the new size is recorded: the factor depends on the steps before it */
	return current && (has_resampling(&current->before, item_id) || has_resampling(&current->after, item_id)) &&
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
		fits holder = { 0 };
		holder.rx = holder.naxes[0] = rx;
		holder.ry = holder.naxes[1] = ry;
		holder.naxis = 2;
		holder.naxes[2] = 1;
		holder.mask = mask;
		live->mask = mask_to_fits(&holder);
		if (!live->mask)
			return FALSE;
		free_mask(mask);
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
				fits *mask = make_mask(&h, pin->item_id, g_array_index(where, guint, i), &err);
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
