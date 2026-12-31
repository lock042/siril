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

/* Python scripts in the edit history: see nde_script_scope.h. */

#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_consent.h"
#include "core/nde/nde_script_scope.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_solution.h"
#include "core/pixel_hash.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"

/* The image before a step */
struct before {
	gint     document;         /* value of document_serial */
	gint     item_id;
	gboolean looked;           /* what follows is known */
	guint    rx, ry, nchans;
	data_type type;
	guint64  hash;
	nde_header header;         /* a mirror can change this alone */
	nde_header solution;       /* the plate solution at the start, also if it did not look */
	gboolean mask_changed;     /* the step changed what is not in the pixels */
	gboolean geometry;         /* it has a geometry operation */
	gboolean had_mask;
	gint     pos_x, pos_y;     /* of a layer */
	guint    cards;            /* number of its HISTORY cards */
};

/* An opaque step in the history */
struct past_step {
	struct before before;
	gint64   record_id;
	gint64   number;           /* of its undo entry, if it has one */
	historic *start;           /* the image before it; only if it was recorded to show it,
	                            * the script can be repeated and there is no entry */
};

struct script {
	gpointer owner;            /* its connection */
	gint     depth;            /* of nde_script_scope_begin() */
	gchar   *path;
	gchar   *sha256;           /* of the file; NULL: cannot be run again */
	gchar   *basename;         /* for the record summary */
	gchar   *args;             /* what record_args told, for the open or next step */
	gboolean untold;           /* it changed more than the args told so far */
	gboolean shown;            /* its last step was recorded only to show it: the
	                            * args can still be told */
	gboolean repeatable;       /* it declared that it can be run again */
	GSList  *past;             /* its last opaque step of each item */
};

/* Everything below is guarded by step_mutex.  It is recursive because closing a
 * step captures a record, which asks for the step to be closed.  Who has it may wait
 * for the lock of an image, so it must not be waited for with such a lock. */
static GRecMutex step_mutex;
static GSList *scripts;            /* changed with scripts_mutex too, a leaf */
static GMutex scripts_mutex;
static struct {
	struct script *script;     /* NULL: no step is open */
	gint64   number;
	struct before before;
	gboolean not_told;         /* the args do not describe it */
	gboolean fresh;            /* nothing was done in it yet */
	historic *start;           /* the image before it, stored before it is changed */
	gboolean goes_back;        /* it began earlier than that, with a part that had ended */
} step;
static GPtrArray *step_cards;      /* HISTORY cards of the open step; scripts_mutex */
static gboolean step_is_named;     /* the last one tells of what the script did itself */
static gint64 last_number;
static gint step_is_open;          /* to look without the mutex */
static gint mask_noted;            /* the script of the open step changed a mask */
static gint tint_noted;            /* it made the layer lose its tint */
static gint document_serial;
static gpointer working_for;       /* nde_script_command_works(): the script */

static struct script *script_of(gpointer owner) {
	for (GSList *l = scripts; l; l = l->next)
		if (((struct script *)l->data)->owner == owner)
			return l->data;
	return NULL;
}

static struct script *calling_script(void) {
	return script_of(processing_origin());
}

static fits *image_of(gint item_id) {
	if (!com.uniq)
		return NULL;
	flis_layer_t *lay = is_current_image_flis() ? flis_layer_get_by_id(item_id) : NULL;
	if (lay)
		return lay->fit;
	/* a plain image, or an item that is borrowed for an insertion */
	fits *borrowed = nde_edit_at_borrowed_image(item_id);
	return borrowed ? borrowed : item_id == nde_capture_target_item() ? gfit : NULL;
}

static void look(struct before *b, const fits *fit) {
	b->looked = TRUE;
	b->hash = 0;     /* also without pixels */
	fits_pixel_hash(fit, &b->hash);
	b->rx = fit->rx;
	b->ry = fit->ry;
	b->nchans = fit->naxes[2];
	b->type = fit->type;
	nde_header_get(&b->header, fit);
}

static gboolean differs(const struct before *a, const struct before *b) {
	return a->looked && (a->rx != b->rx || a->ry != b->ry || a->nchans != b->nchans
			|| a->type != b->type || a->hash != b->hash
			|| nde_header_differs(&a->header, &b->header));
}

/* What only the start of a step can tell */
static void look_around(struct before *b, const fits *fit) {
	b->had_mask = fit->mask != NULL;
	b->cards = g_slist_length(fit->history);
	nde_header_get(&b->solution, fit);
	const flis_layer_t *lay = is_current_image_flis() ? flis_layer_get_by_id(b->item_id) : NULL;
	if (lay) {
		b->pos_x = lay->position_x;
		b->pos_y = lay->position_y;
	}
}

static struct past_step *past_step_of(struct script *script, gint item_id) {
	for (GSList *l = script->past; l; l = l->next)
		if (((struct past_step *)l->data)->before.item_id == item_id)
			return l->data;
	return NULL;
}

/* An undo entry takes back the step that it was saved for and all after it, so a
 * step has one at most, from its beginning, and it must be the next to undo when
 * the step moves to the end of the history. */
static gboolean undo_allows_one_step(const struct past_step *past, gint64 number) {
	return !undo_has_script_step(number, FALSE)
			&& (!undo_has_script_step(past->number, FALSE) || undo_has_script_step(past->number, TRUE));
}

/* scripts_mutex held; owns @cards */
static void set_cards(gchar *cards) {
	if (step_cards)
		g_ptr_array_set_size(step_cards, 0);
	else
		step_cards = g_ptr_array_new_with_free_func(g_free);
	step_is_named = FALSE;
	if (cards)
		g_ptr_array_add(step_cards, cards);
}

/* scripts_mutex held */
static gchar *get_cards(void) {
	if (!step_cards || !step_cards->len)
		return NULL;
	GString *s = g_string_new(step_cards->pdata[0]);
	for (guint i = 1; i < step_cards->len; i++)
		g_string_append_printf(s, "\n%s", (gchar *)step_cards->pdata[i]);
	return g_string_free(s, FALSE);
}

static void void_cards(void) {
	g_mutex_lock(&scripts_mutex);
	set_cards(NULL);
	g_mutex_unlock(&scripts_mutex);
}

static void add_card_before(const char *card) {
	g_mutex_lock(&scripts_mutex);
	if (!step_cards)
		set_cards(NULL);
	g_ptr_array_insert(step_cards, 0, g_strdup(card));
	g_mutex_unlock(&scripts_mutex);
}

/* NULL if the image got a card after this step, or all layers were changed, which would
 * be before it then */
static nde_record *last_step_of_image(gint64 record_id) {
	nde_record *rec = NULL;
	GPtrArray *a = nde_history_snapshot(NULL);
	for (guint i = 0; a && i < a->len; i++) {
		const nde_record *r = g_ptr_array_index(a, i);
		if (r->record_id == record_id && r->cards_before == nde_image_cards_count())
			rec = nde_record_copy(r);
		else if (rec && r->target_item_id < 0)
			g_clear_pointer(&rec, nde_record_free);
	}
	if (a)
		g_ptr_array_unref(a);
	return rec;
}

/* and nothing was made from the image as this step left it */
static gboolean is_last_step(const struct past_step *past, const struct before *b) {
	return past->before.document == b->document
			&& nde_history_last_record_for_item(b->item_id) == past->record_id
			&& !nde_history_step_is_pinned(b->item_id, past->record_id);
}

static void free_past(gpointer p) {
	struct past_step *past = p;
	undo_discard(past->start);
	g_free(past);
}

/* If the last step of the item is an opaque one of this script, @b goes on from
 * there: nobody else changed the item in between, so both are one step.  @number: of
 * the present step, it becomes that of the past one. */
static gboolean take_past_step(struct script *script, struct before *b, gint64 *number) {
	struct past_step *past = past_step_of(script, b->item_id);
	if (!past)
		return FALSE;
	gchar *err = NULL;
	nde_record *rec = is_last_step(past, b) && undo_allows_one_step(past, *number) ?
			last_step_of_image(past->record_id) : NULL;
	const gboolean taken = rec && nde_history_delete(past->record_id, &err);
	if (taken) {
		add_card_before(rec->cards ? rec->cards : rec->summary);
		const gboolean mask_changed = b->mask_changed || past->before.mask_changed;
		const gboolean geometry = b->geometry || past->before.geometry;
		*b = past->before;
		b->mask_changed = mask_changed;
		b->geometry = geometry;
		*number = past->number;
		step.goes_back = !past->start;
		if (past->start) {
			undo_discard(step.start);
			step.start = g_steal_pointer(&past->start);
		}
	}
	g_free(err);
	nde_record_free(rec);
	script->past = g_slist_remove(script->past, past);
	free_past(past);
	return taken;
}

/* @fit: the image as the script left it */
static gint64 record_step(struct script *script, const struct before *before, const fits *fit,
                          gboolean told, gint64 number, nde_stored *stored) {
	const gint item_id = before->item_id;
	const gchar *summary = script->basename ? script->basename : _("Python script");
	/* The script declared replay support but the launch gave us no stable file
	 * to hash (inline -c, or an unsaved editor buffer run via a temp file) —
	 * the recipe would be unreproducible, so the declaration is dropped.  Say
	 * so, or the silent Tier-B downgrade is baffling. */
	if (told && !script->sha256) {
		siril_log_message(_("Script '%s' declared replay support but was not run from a saved script file — recording an opaque history step\n"),
		                  summary);
		told = FALSE;
	}
	gint64 record;
	g_mutex_lock(&scripts_mutex);
	gchar *cards = get_cards();
	g_mutex_unlock(&scripts_mutex);
	nde_capture_req req = {
		.op_id = "python.script", .version = 1, .summary = summary, .cards = cards,
		.tier = told ? NDE_TIER_C : NDE_TIER_B, .scope = NDE_SCOPE_LAYER,
		.target_item = item_id, .post = fit, .stored = stored,
	};
	struct before now = { .item_id = item_id };
	look_around(&now, fit);
	const gboolean moves = now.pos_x != before->pos_x || now.pos_y != before->pos_y;
	if (told) {
		GString *kv = nde_kv_start();
		nde_kv_add_str(kv, "script", script->path);
		nde_kv_add_str(kv, "sha256", script->sha256);
		if (*script->args)
			nde_kv_add_str(kv, "args", script->args);
		/* A replay takes over the pixels only (nde_tier_c_refusal()) */
		if (before->mask_changed && (before->had_mask || fit->mask))
			nde_kv_add_bool(kv, "mask", TRUE);
		if (moves)
			nde_kv_add_bool(kv, "moves", TRUE);
		if (before->geometry)
			nde_kv_add_bool(kv, "geometry", TRUE);
		else if (before->looked && (fit->rx != before->rx || fit->ry != before->ry))
			nde_script_step_resizes(kv, before->rx, before->ry, fit->rx, fit->ry);
		nde_header header;
		nde_header_get(&header, fit);
		if (!nde_header_same_solution(&before->solution, &header))
			nde_kv_add_bool(kv, "solution", TRUE);
		req.params = nde_kv_end(kv);
		record = nde_capture(&req);
	} else {
		struct past_step *past = g_new0(struct past_step, 1);
		past->before = *before;
		past->number = number;
		const gboolean geometry = before->geometry || (before->looked && (fit->rx != before->rx || fit->ry != before->ry));
		nde_header header;
		nde_header_get(&header, fit);
		req.params = nde_script_step_params(item_id, geometry || moves, !geometry, &before->solution, &header);
		past->record_id = record = nde_capture(&req);
		if (script->repeatable && script->shown && !step.goes_back && !undo_has_script_step(number, FALSE))
			past->start = g_steal_pointer(&step.start);
		script->past = g_slist_prepend(script->past, past);
	}
	g_free(cards);
	return record;
}

/* Whether the script of the open step has the image, and someone else is here */
static gboolean step_is_in_use(void) {
	return step.script && processing_origin() != step.script->owner
			&& (processing_is_used_by(step.script->owner)
			    || g_atomic_pointer_get(&working_for) == step.script->owner);
}

void nde_script_command_works(gboolean is_working) {
	gpointer script = processing_origin();
	if (script)
		g_atomic_pointer_set(&working_for, is_working ? script : NULL);
}

/* step_mutex held, no image lock.  The result of the open step cannot be stored, so
 * the image gets back to what it was before it. */
static void take_step_back(void) {
	const gchar *name = step.script->basename;
	historic *start = g_steal_pointer(&step.start);
	const gint64 number = step.number;
	const guint cards = step.before.cards;
	fits *fit = step.before.document == g_atomic_int_get(&document_serial) ? image_of(step.before.item_id) : NULL;
	gchar *what = g_strdup(name ? name : _("Python script"));
	step.script = NULL;
	void_cards();
	g_atomic_int_set(&step_is_open, 0);
	if (start) {
		undo_put_back(start);
		if (fit) {
			g_rw_lock_writer_lock(&fit->rwlock);
			while (g_slist_length(fit->history) > cards) {
				GSList *last = g_slist_last(fit->history);
				g_free(last->data);
				fit->history = g_slist_delete_link(fit->history, last);
			}
			update_fits_header(fit);
			g_rw_lock_writer_unlock(&fit->rwlock);
		}
		undo_script_step_ends(number, TRUE);
		undo_storage_refused(what);
	}
	g_free(what);
}

/* step_mutex held.  @left: what the script left, NULL for the present image, for
 * which the caller holds the lock if @locked.  @to_show: only because the history is
 * shown.  If the script is not ready with the image, another step begins here.
 * FALSE if the result cannot be stored.  Then the image is what it was before the
 * step; if it cannot be written now, because of @locked or because the script has
 * it, the step stays open. */
static gboolean close_step(const fits *left, gboolean locked, gboolean to_show) {
	if (!step.script)
		return TRUE;
	const gboolean goes_on = step_is_in_use(), was_locked = locked;
	struct script *script = step.script;
	fits *fit = step.before.document == g_atomic_int_get(&document_serial) ? image_of(step.before.item_id) : NULL;
	locked = !fit || left || locked;
	if (!locked)
		g_rw_lock_reader_lock(&fit->rwlock);
	if (g_atomic_int_compare_and_exchange(&mask_noted, 1, 0))
		step.before.mask_changed = TRUE;
	struct before before = step.before;
	gint64 number = step.number;
	/* the tint is not in the pixels, and they can be mono again */
	const flis_layer_t *lay = is_current_image_flis() ? flis_layer_get_by_id(before.item_id) : NULL;
	const gboolean lost_tint = g_atomic_int_compare_and_exchange(&tint_noted, 1, 0) && fit && lay && !lay->has_tint;
	nde_stored result = { 0 };
	struct before now = { 0 };
	gboolean nothing = fit != NULL;     /* it changed nothing */
	if (fit) {
		if (!left)
			left = fit;
		if (before.looked && !before.mask_changed)
			look(&now, left);
		if ((before.mask_changed || lost_tint || differs(&before, &now)) && !nde_store_result(&result, left) && step.start) {
			g_atomic_int_set(&tint_noted, lost_tint);
			if (!locked)
				g_rw_lock_reader_unlock(&fit->rwlock);
			if (!was_locked && !goes_on)
				take_step_back();
			return FALSE;
		}
	}
	/* before the capture, which comes back here */
	step.script = NULL;
	g_atomic_int_set(&step_is_open, 0);
	const gboolean had_start = step.start != NULL;
	if (fit) {
		if (before.mask_changed || lost_tint || differs(&before, &now)) {
			const gboolean told = script->args && !step.not_told;
			if (told) {
				script->shown = FALSE;
			} else {
				const gboolean same_step = take_past_step(script, &before, &number);
				if (step.not_told)
					script->shown = FALSE;
				else if (to_show && !script->untold && (same_step || !script->shown))
					script->shown = TRUE;
				else
					script->untold = TRUE;
				if (before.looked && !now.looked)
					look(&now, left);
			}
			if (lost_tint)     /* first, the step of the script has to be the last one */
				nde_compositing_record_lost_tint(lay);
			if (before.mask_changed || lost_tint || differs(&before, &now)) {
				undo_couple_script_step(number, record_step(script, &before, left, told, number, &result));
				nothing = FALSE;
			}
		}
	}
	nde_stored_done(&result);
	void_cards();     /* also if the image is what it was before the step */
	g_clear_pointer(&step.start, undo_discard);
	if (nothing && !goes_on)
		undo_script_step_was_nothing(number, left);
	if (!nothing || !goes_on)
		undo_script_step_ends(step.number, FALSE);
	g_clear_pointer(&script->args, g_free);
	if (goes_on && fit) {
		step.script = script;
		step.number = ++last_number;
		if (nothing)
			undo_script_step_goes_on(number, step.number);
		step.fresh = FALSE;
		step.before = (struct before){ .document = before.document, .item_id = before.item_id };
		step.not_told = step.goes_back = FALSE;
		look_around(&step.before, fit);
		if (had_start)
			step.start = undo_keep_state(fit);
		if (before.looked)
			look(&step.before, fit);
		g_atomic_int_set(&step_is_open, 1);
	}
	if (!locked)
		g_rw_lock_reader_unlock(&fit->rwlock);
	return TRUE;
}

static gboolean open_step(struct script *script, gint item_id, gboolean pixels) {
	const gint document = g_atomic_int_get(&document_serial);
	if (step.script && (step.script != script || step.before.item_id != item_id || step.before.document != document))
		close_step(NULL, FALSE, FALSE);
	if (step.script)
		step.fresh = FALSE;
	if (step.script && (!pixels || step.before.looked))
		return TRUE;
	fits *fit = image_of(item_id);
	if (!fit)
		return step.script != NULL;
	if (!step.script) {
		step.script = script;
		step.number = ++last_number;
		step.before = (struct before){ .document = document, .item_id = item_id };
		step.not_told = step.goes_back = FALSE;
		step.fresh = TRUE;
		void_cards();
		g_atomic_int_set(&mask_noted, 0);
		g_atomic_int_set(&tint_noted, 0);
	}
	g_rw_lock_reader_lock(&fit->rwlock);
	if (step.fresh)
		look_around(&step.before, fit);
	if (pixels)
		look(&step.before, fit);
	g_rw_lock_reader_unlock(&fit->rwlock);
	g_atomic_int_set(&step_is_open, 1);
	return TRUE;
}

static void free_script(struct script *script) {
	g_free(script->path);
	g_free(script->sha256);
	g_free(script->basename);
	g_free(script->args);
	g_slist_free_full(script->past, free_past);
	g_free(script);
}

void nde_script_open(gpointer owner, const char *script_path) {
	struct script *script = g_new0(struct script, 1);
	script->owner = owner;
	script->depth = 1;
	if (script_path) {
		script->path = g_strdup(script_path);
		script->sha256 = nde_file_sha256(script_path, NULL);
		script->basename = g_path_get_basename(script_path);
	}
	nde_script_consent_launched(script_path, script->sha256);
	g_rec_mutex_lock(&step_mutex);
	g_mutex_lock(&scripts_mutex);
	scripts = g_slist_prepend(scripts, script);
	g_mutex_unlock(&scripts_mutex);
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_end(gpointer owner) {
	g_rec_mutex_lock(&step_mutex);
	struct script *script = script_of(owner);
	if (script) {
		const gboolean closed = step.script != script || close_step(NULL, FALSE, FALSE);
		if (step.script == script) {     /* it still had the image */
			if (closed)
				g_clear_pointer(&step.start, undo_discard);
			take_step_back();
		}
		g_mutex_lock(&scripts_mutex);
		scripts = g_slist_remove(scripts, script);
		g_mutex_unlock(&scripts_mutex);
		free_script(script);
	}
	g_rec_mutex_unlock(&step_mutex);
}

gboolean nde_script_is_origin(void) {
	if (!processing_origin())
		return FALSE;
	g_mutex_lock(&scripts_mutex);
	const gboolean r = calling_script() != NULL;
	g_mutex_unlock(&scripts_mutex);
	return r;
}

gboolean nde_script_step_is_open(void) {
	return g_atomic_int_get(&step_is_open);
}

gboolean nde_script_step_is_mine(void) {
	return nde_script_step_is_open() && nde_script_is_origin();
}

/* step_mutex held.  The step whose undo entry takes back what is done now: the open one,
 * or the one before it if both will be one step */
static gint64 step_to_undo(struct script *script) {
	if (undo_has_script_step(step.number, FALSE))
		return step.number;
	const struct past_step *past = past_step_of(script, step.before.item_id);
	return past && is_last_step(past, &step.before) && undo_has_script_step(past->number, TRUE) ? past->number : 0;
}

gboolean nde_script_step_store_start(const char *what) {
	gboolean stored = TRUE;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	fits *fit = script && step.script == script && !step.start ? image_of(step.before.item_id) : NULL;
	if (script && step.script != script) {
		stored = FALSE;     /* it was taken back */
	} else if (fit) {
		nde_stored start = { 0 };
		g_rw_lock_reader_lock(&fit->rwlock);
		/* what a replay of this item starts from, if this is its first step */
		stored = nde_store_baseline(&start, fit, step.before.item_id)
			&& (step.goes_back || (step.start = undo_keep_state(fit)));
		g_rw_lock_reader_unlock(&fit->rwlock);
		if (stored) {
			nde_stored_done(&start);
		} else {
			nde_stored_withdraw(&start);
			if (step.fresh) {     /* nothing happens in it */
				step.script = NULL;
				g_atomic_int_set(&step_is_open, 0);
			}
		}
	}
	fit = stored && script && step.script == script && step.before.looked ? image_of(step.before.item_id) : NULL;
	if (fit) {
		g_rw_lock_reader_lock(&fit->rwlock);
		stored = undo_script_step_needs_pixels(step_to_undo(script), fit);
		g_rw_lock_reader_unlock(&fit->rwlock);
	}
	g_rec_mutex_unlock(&step_mutex);
	return stored || !undo_storage_refused(what);
}

gboolean nde_script_step_begin(gint item_id, gboolean pixels) {
	/* a script that runs again for the history has not been opened, and
	 * nobody else can change the image meanwhile */
	if (!processing_origin() || processing_is_reserved_for_replay())
		return FALSE;
	const gboolean kept = !pixels || nde_history_is_kept();
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	const gboolean r = script && kept && open_step(script, item_id, pixels);
	if (script && !kept)
		script->untold = TRUE;     /* repeating a later step would do this, too */
	g_rec_mutex_unlock(&step_mutex);
	return r;
}

/* Whether the open step has changed the image so far */
static gboolean step_did_something(void) {
	if (step.fresh)
		return FALSE;
	fits *fit = image_of(step.before.item_id);
	if (!fit || step.before.mask_changed || g_atomic_int_get(&mask_noted) || g_atomic_int_get(&tint_noted))
		return TRUE;
	struct before now = { 0 };
	g_rw_lock_reader_lock(&fit->rwlock);
	look(&now, fit);
	g_rw_lock_reader_unlock(&fit->rwlock);
	return differs(&step.before, &now);
}

gboolean nde_script_step_before_undo_save(void) {
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	gboolean r = script && step.script == script;
	if (r && step_did_something()) {
		const gint item_id = step.before.item_id;
		r = close_step(NULL, FALSE, FALSE);
		/* it goes on at once if the script has the image */
		r = r && open_step(script, item_id, TRUE);
	}
	g_rec_mutex_unlock(&step_mutex);
	return r;
}

gboolean nde_script_step_needs_undo(void) {
	if (com.headless)
		return FALSE;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	gboolean r = script && step.script == script && !undo_has_script_step(step.number, FALSE);
	if (r) {
		/* one step with the one before it? */
		const struct past_step *past = past_step_of(script, step.before.item_id);
		if (past && is_last_step(past, &step.before) &&
				(undo_has_script_step(past->number, TRUE) || (script->repeatable && script->shown && !past->start)))
			r = FALSE;     /* the history was drawn between both */
		else if (script->repeatable)
			r = !step.goes_back;     /* for the whole step: two could not be repeated */
		else
			r = nde_script_step_before_undo_save();
	}
	g_rec_mutex_unlock(&step_mutex);
	return r;
}

gboolean nde_script_step_undo_from_start(const char *label, historic **out) {
	*out = NULL;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	const historic *start = NULL;
	gint64 number = 0, record_id = 0;
	if (script && script->repeatable && step.script == script) {
		const struct past_step *past = past_step_of(script, step.before.item_id);
		if (past && past->start && script->shown && is_last_step(past, &step.before)) {
			start = past->start;     /* both will be one step */
			number = past->number;
			record_id = past->record_id;
		} else if (!step.goes_back) {
			start = step.start;
			number = step.number;
		}
	}
	if (start)
		*out = undo_entry_from_state(start, label, number, record_id);
	g_rec_mutex_unlock(&step_mutex);
	return start != NULL;
}

gboolean nde_script_add_card(fits *fit, const char *card) {
	gboolean added = TRUE;
	g_mutex_lock(&scripts_mutex);
	const struct script *script = calling_script();
	const char *text = card ? card : script && script->basename ? script->basename : _("Python script");
	if (script && g_atomic_int_get(&step_is_open)) {
		if (!step_cards)
			set_cards(NULL);
		if (card || !step_is_named)
			g_ptr_array_add(step_cards, g_strchomp(g_strdup(text)));
		step_is_named = !card;
	} else if (fit) {
		const GSList *last = g_slist_last(fit->history);
		if (card || !last || strcmp(last->data, text))
			fit->history = g_slist_append(fit->history, g_strdup(text));
	} else {
		added = FALSE;
	}
	g_mutex_unlock(&scripts_mutex);
	return added;
}

void nde_script_add_label(const char *label) {
	nde_script_add_card(NULL, label);
	g_mutex_lock(&scripts_mutex);
	step_is_named = TRUE;
	g_mutex_unlock(&scripts_mutex);
}

gchar *nde_script_step_cards(void) {
	if (!g_atomic_int_get(&step_is_open))
		return NULL;
	g_mutex_lock(&scripts_mutex);
	gchar *cards = get_cards();
	g_mutex_unlock(&scripts_mutex);
	return cards;
}

gchar *nde_script_step_swap_cards(gchar *cards) {
	gchar *old = NULL;
	g_mutex_lock(&scripts_mutex);
	if (g_atomic_int_get(&step_is_open) && calling_script()) {
		old = get_cards();
		set_cards(cards);
	} else {
		g_free(cards);
	}
	g_mutex_unlock(&scripts_mutex);
	return old;
}

void nde_script_step_before_card(void) {
	if (!nde_script_is_origin()) {
		nde_script_step_close();
		return;
	}
	g_rec_mutex_lock(&step_mutex);
	const struct script *script = calling_script();
	if (script && step.script == script && !script->repeatable)
		nde_script_step_before_undo_save();
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_step_note_mask(void) {
	/* the step was opened before, and stays open while the script has the image */
	if (nde_script_is_origin())
		g_atomic_int_set(&mask_noted, 1);
}

gboolean nde_script_step_note_lost_tint(void) {
	if (!nde_script_step_is_mine())
		return FALSE;
	g_atomic_int_set(&tint_noted, 1);
	return TRUE;
}

gboolean nde_script_step_covers_layer(const char *what) {
	gboolean stored = TRUE;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	if (script && step.script == script) {
		const gint64 number = step_to_undo(script);
		stored = undo_script_step_needs_layer(number, number == step.number ? step.start : NULL);
	}
	g_rec_mutex_unlock(&step_mutex);
	return stored || !undo_storage_refused(what);
}

void nde_script_step_note_geometry(void) {
	g_rec_mutex_lock(&step_mutex);
	if (step.script && step.script == calling_script())
		step.before.geometry = TRUE;
	g_rec_mutex_unlock(&step_mutex);
}

gboolean nde_script_step_close(void) {
	if (!g_atomic_int_get(&step_is_open))
		return TRUE;
	g_rec_mutex_lock(&step_mutex);
	const gboolean r = close_step(NULL, FALSE, FALSE);
	g_rec_mutex_unlock(&step_mutex);
	return r;
}

void nde_script_step_close_for_record(void) {
	nde_script_step_close();
	if (!processing_origin() || processing_is_reserved_for_replay())
		return;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	if (script)
		script->untold = TRUE;
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_step_close_late(gint item_id, const fits *pre) {
	if (!g_atomic_int_get(&step_is_open) || !g_rec_mutex_trylock(&step_mutex))
		return;
	fits *fit = step.script ? image_of(step.before.item_id) : NULL;
	const gboolean locked = fit && g_rw_lock_reader_trylock(&fit->rwlock);
	const fits *left = item_id == step.before.item_id ? pre : NULL;
	if (!close_step(left, TRUE, FALSE)) {
		/* what comes after it is done already */
		g_clear_pointer(&step.start, undo_discard);
		close_step(left, TRUE, FALSE);
	}
	if (locked)
		g_rw_lock_reader_unlock(&fit->rwlock);
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_step_close_to_show(void) {
	if (!g_atomic_int_get(&step_is_open) || !g_rec_mutex_trylock(&step_mutex))
		return;
	fits *fit = step.script ? image_of(step.before.item_id) : NULL;
	/* what the script is doing now is shown when it is ready */
	if (fit && !step_is_in_use() && g_rw_lock_reader_trylock(&fit->rwlock)) {
		close_step(NULL, TRUE, TRUE);
		g_rw_lock_reader_unlock(&fit->rwlock);
	}
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_document_changed(void) {
	g_atomic_int_inc(&document_serial);
	void_cards();
}

gint64 nde_script_step_number(void) {
	if (!g_atomic_int_get(&step_is_open))
		return 0;
	g_rec_mutex_lock(&step_mutex);
	const gint64 n = step.script ? step.number : 0;
	g_rec_mutex_unlock(&step_mutex);
	return n;
}

void nde_script_scope_declare_replayable(const char *schema) {
	/* the step can be repeated when the arguments are told */
	(void)schema;
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	if (script)
		script->repeatable = TRUE;
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_scope_record_args(const char *args_kv) {
	g_rec_mutex_lock(&step_mutex);
	struct script *script = calling_script();
	if (script) {
		if (script->shown) {
			/* The step that the args are for is already in the history: go
			 * on with it, if it is still the last one. */
			struct before before = { 0 };
			gint64 number = step.script == script ? step.number : 0;
			if (step.script == script)
				before = step.before;
			else if (!step.script && script->past)
				before = ((struct past_step *)script->past->data)->before;
			const struct past_step *past = before.item_id ? past_step_of(script, before.item_id) : NULL;
			if (past && !nde_history_is_live(past->record_id)) {
				/* the script undid it itself: only the open step counts */
			} else if (before.item_id && take_past_step(script, &before, &number)) {
				if (!step.script) {
					step.not_told = FALSE;
					g_atomic_int_set(&mask_noted, 0);
				}
				step.script = script;
				step.number = number;
				step.fresh = FALSE;
				step.before = before;
				g_atomic_int_set(&step_is_open, 1);
			} else {
				script->untold = TRUE;
			}
			script->shown = FALSE;
		}
		const gboolean own_step = step.script == script;
		g_clear_pointer(&script->args, g_free);
		if (script->untold) {
			if (own_step)
				step.not_told = TRUE;
		} else {
			script->args = g_strdup(args_kv ? args_kv : "");
		}
		script->untold = FALSE;
	}
	g_rec_mutex_unlock(&step_mutex);
}

/* ---- without a connection ---------------------------------------------- */

void nde_script_scope_begin(const char *script_path) {
	g_rec_mutex_lock(&step_mutex);
	struct script *script = script_of(NULL);
	if (script) {
		script->depth++;
	} else {
		nde_script_open(NULL, script_path);
		open_step(script_of(NULL), nde_capture_target_item(), TRUE);
		nde_script_step_store_start(script_path);
	}
	g_rec_mutex_unlock(&step_mutex);
}

void nde_script_scope_end(void) {
	g_rec_mutex_lock(&step_mutex);
	struct script *script = script_of(NULL);
	if (script && --script->depth == 0)
		nde_script_end(NULL);
	g_rec_mutex_unlock(&step_mutex);
}

gboolean nde_script_scope_active(void) {
	g_rec_mutex_lock(&step_mutex);
	const gboolean r = scripts != NULL;
	g_rec_mutex_unlock(&step_mutex);
	return r;
}

void nde_script_scope_mark_pixels_dirty(void) {
	/* the comparison at the end finds it */
}

void nde_script_scope_mark_nonpixel_dirty(void) {
	g_rec_mutex_lock(&step_mutex);
	if (step.script && !step.script->owner)
		step.before.mask_changed = TRUE;
	g_rec_mutex_unlock(&step_mutex);
}
