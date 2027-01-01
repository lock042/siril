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

/*
 * NDE replay engine — see nde_replay.h for the contract.
 */

#include <math.h>

#include "algos/siril_wcs.h"
#include "algos/statistics.h"
#include "core/arithm.h"
#include "core/fits_region.h"
#include "core/gui_iface.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_snapstore.h"
#include "core/nde/nde_trial.h"
#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "io/siril_pythonmodule.h"

#include "yyjson.h"

/* ---- Tier-C: replayable Python scripts -------------------- */

/* Parse the recorded {"version":1,"argv":[...]} JSON into a NULL-terminated
 * argv vector (g_strfreev).  Absent/empty args yield an empty vector, not an
 * error; a malformed blob yields NULL with @err set. */
gchar **nde_tier_c_parse_argv(const gchar *args_json, gchar **err) {
	if (!args_json || !*args_json)
		return g_new0(gchar *, 1);
	yyjson_doc *doc = yyjson_read(args_json, strlen(args_json), 0);
	yyjson_val *root = doc ? yyjson_doc_get_root(doc) : NULL;
	yyjson_val *arr = yyjson_is_obj(root) ? yyjson_obj_get(root, "argv") : NULL;
	if (!yyjson_is_arr(arr)) {
		if (doc)
			yyjson_doc_free(doc);
		*err = g_strdup(_("recorded script arguments failed to parse"));
		return NULL;
	}
	GPtrArray *out = g_ptr_array_new();
	yyjson_val *v;
	yyjson_arr_iter it = yyjson_arr_iter_with(arr);
	while ((v = yyjson_arr_iter_next(&it)) != NULL) {
		if (!yyjson_is_str(v)) {
			g_ptr_array_set_free_func(out, g_free);
			g_ptr_array_unref(out);
			yyjson_doc_free(doc);
			*err = g_strdup(_("recorded script arguments failed to parse"));
			return NULL;
		}
		g_ptr_array_add(out, g_strdup(yyjson_get_str(v)));
	}
	yyjson_doc_free(doc);
	g_ptr_array_add(out, NULL);
	return (gchar **)g_ptr_array_free(out, FALSE);
}

/* Runs the script argv[1] with the arguments from argv[3] on, provided that its
 * content has the SHA-256 argv[2].  The bytes that are checked are the bytes
 * that run: checking here and letting python open the file again would leave a
 * moment in which it can be exchanged.  The script sees what it would see if it
 * had been started by its name.  The working directory is taken off the module
 * path before anything is imported. */
static const char run_verified[] =
	"import sys\n"
	"if sys.path and sys.path[0] == '': del sys.path[0]\n"
	"import hashlib, os\n"
	"_p, _h = sys.argv[1:3]\n"
	"with open(_p, 'rb') as _f: _d = _f.read()\n"
	"if hashlib.sha256(_d).hexdigest() != _h:\n"
	"    sys.exit('The script has changed and was not run: ' + _p)\n"
	"sys.argv[0:3] = [_p]\n"
	"sys.path.insert(0, os.path.dirname(os.path.realpath(_p)))\n"
	"__file__ = _p\n"
	"if _p.endswith('.pyc'):\n"
	"    import marshal\n"
	"    _c = marshal.loads(_d[16:])\n"
	"else:\n"
	"    _c = compile(_d, _p, 'exec')\n"
	"del _p, _h, _d, _f, hashlib, os\n"
	"exec(_c)\n";

/* The item whose pixels a script that runs again finds in gfit, 0: none */
static gint replay_script_item;

gint nde_replay_script_item(void) {
	return replay_script_item;
}

static int (*test_runner)(void);

void nde_replay_set_script_runner_for_tests(int (*run)(void)) {
	test_runner = run;
}

/* Re-run a Tier-C record's script with its recorded arguments, transforming
 * @scratch in place (approach B).  The script can only see
 * the document image, so the replay state is presented AS gfit for the run:
 * swap scratch's pixels into the gfit struct, run the script synchronously on
 * the conductor (for_replay — no capture scope, comm thread admitted under
 * SLOT_REPLAY, CLI mode so no GUI pops up), then swap back, leaving the
 * script's output in @scratch and the user's image back in gfit.  Capture,
 * undo and per-op provenance are all suppressed during the run by the
 * SLOT_REPLAY guards.  Returns 0 on success. */
static int tier_c_rerun(fits *scratch, const nde_record *rec, gint item_id, gchar **err) {
	gchar *sha = NULL;
	/* Whatever led here, nothing runs without the user's agreement */
	gchar *invalid = nde_tier_c_refusal(rec, TRUE, &sha);
	if (invalid) {
		*err = invalid;
		return 1;
	}
	GHashTable *kv = nde_kv_parse(rec->params);
	const gchar *script = g_hash_table_lookup(kv, "script");
	const gchar *args_json = g_hash_table_lookup(kv, "args");
	gchar **recorded = nde_tier_c_parse_argv(args_json, err);
	if (!recorded) {
		g_free(sha);
		g_hash_table_unref(kv);
		return 1;
	}
	const guint n = g_strv_length(recorded);
	gchar **argv = g_new0(gchar *, n + 3);
	argv[0] = g_strdup(script);
	argv[1] = sha;
	for (guint i = 0; i < n; i++)
		argv[i + 2] = recorded[i];   /* moved */
	g_free(recorded);
	siril_log_message(_("Replaying script step: %s\n"), script);
	replay_script_item = item_id;

	gboolean quiesced = nde_commit_lock(gfit);
	fits_swap_all_except_rwlock(gfit, scratch);
	nde_commit_unlock(gfit, quiesced);

	int rc = test_runner ? test_runner() : execute_python_script(g_strdup(run_verified),
	                               FALSE,  /* from_file */
	                               TRUE,   /* sync */
	                               argv,
	                               FALSE,  /* is_temp_file */
	                               TRUE,   /* from_cli: headless script path */
	                               FALSE,  /* debug_mode */
	                               TRUE);  /* for_replay */
	replay_script_item = 0;

	quiesced = nde_commit_lock(gfit);
	fits_swap_all_except_rwlock(gfit, scratch);
	nde_commit_unlock(gfit, quiesced);

	g_strfreev(argv);
	g_hash_table_unref(kv);
	if (rc) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): script re-run failed"),
		                       rec->record_id,
		                       rec->summary ? rec->summary : "?");
		return 1;
	}
	/* The record does not say so if it was written by an older version */
	if (scratch->mask) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): the script makes a mask, which running it again does not rebuild"),
		                       rec->record_id,
		                       rec->summary ? rec->summary : "?");
		return 1;
	}
	return 0;
}

/* ---- pinned mask inputs (see nde_replay.h) ----------------------------- */

void nde_mask_pin_store(const nde_record *rec, const fits *fit) {
	const nde_pin *pin = nde_record_input(rec, "mask");
	if (!pin || !fit || !fit->mask || !fit->mask->data)
		return;
	fits *mfit = mask_to_fits((fits *)fit);
	if (!mfit)
		return;
	/* the record is not in the history yet, or in a copy of it */
	((nde_pin *)pin)->state = nde_mask_state_store(mfit, pin->item_id, pin->record_id);
	clearfits(mfit);
	free(mfit);
}

gboolean nde_mask_pin_resolvable(const nde_record *rec) {
	const nde_pin *pin = nde_record_input(rec, "mask");
	if (!pin)
		return FALSE;
	return nde_mask_state_exists(pin);
}

/* Install @rec's pinned mask on @scratch for the duration of one op.  Returns
 * FALSE + @err when the pin does not resolve; the caller must not proceed,
 * since running the op unmasked would produce different pixels while claiming
 * to have reproduced the record. */
gboolean nde_mask_pin_install(fits *scratch, const nde_record *rec, gchar **err) {
	const nde_pin *pin = nde_record_input(rec, "mask");
	if (!pin)
		return TRUE;
	/* A mask has no place on the canvas — only its pixels are wanted. */
	fits *mfit = nde_state_release(nde_mask_state_get(pin));
	if (!mfit) {
		*err = g_strdup_printf(pin->unsure ?
		                       _("record %" G_GINT64_FORMAT " (%s): the file does not have the mask it used") :
		                       _("record %" G_GINT64_FORMAT " (%s): its mask is no longer stored"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
		return FALSE;
	}
	gboolean ok = FALSE;
	if (mfit->rx == scratch->rx && mfit->ry == scratch->ry) {
		mask_t *m = fits_to_mask(mfit);
		if (m) {
			if (scratch->mask)
				free_mask(scratch->mask);
			scratch->mask = m;
			scratch->mask_active = TRUE;
			ok = TRUE;
		}
	}
	if (!ok)
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): its mask does not fit the image"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
	clearfits(mfit);
	free(mfit);
	return ok;
}

/* The mask belongs to the record, not to the chain: leave nothing behind for
 * the next one, which has its own pin or none. */
void nde_mask_pin_clear(fits *scratch) {
	if (scratch->mask) {
		free_mask(scratch->mask);
		scratch->mask = NULL;
	}
	scratch->mask_active = FALSE;
}

/* Swap @result's pixels into @target — the commit every replay ends with —
 * LEAVING THE MASK SLOT WHERE IT IS.
 *
 * A mask is an item in its own right, with a history of its own; a replay of
 * the pixels neither produces one (nde_mask_pin_clear runs after every masked
 * member, so a replayed result carries no mask at all) nor has any business
 * replacing one.  The wholesale swap did both: every amend, delete, reorder or
 * insertion on an image silently emptied that image's processing mask slot,
 * because the replay's NULL went in and the user's mask came out and was freed
 * with the discarded pixels.  Pre-swapping the slots means the wholesale swap
 * below puts them back, and the value @result then holds is the replay's own
 * (usually none), freed with it.
 *
 * Unless the two differ in size.  A mask has no dimensions of its own, it is
 * read with the image's, so one left on pixels of another size is read past its
 * end.  It then stays with the pixels it belongs to: swapping back returns it,
 * and a commit loses it (nde_commit_drop_masks says so).
 *
 * Caller holds @target's writer lock, as it did for the bare swap. */
/* Tail refresh for every history edit that changed pixels: notify rebuilds
 * the remap/tile buffers, but queues NO paint — without the explicit redraw
 * the screen keeps the pre-edit frame until the next mouseover (the same
 * trap end_generic_layer documents).  Unconditional notify: on a FLIS the
 * displayed COMPOSITE reflects non-active layers too, so gating it on
 * target == gfit left non-active-layer edits invisible. */
static void edit_refresh_display(void) {
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
}

void nde_commit_pixels(fits *target, fits *result) {
	if (target->rx == result->rx && target->ry == result->ry) {
		mask_t *m = target->mask;
		target->mask = result->mask;
		result->mask = m;
		gboolean active = target->mask_active;
		target->mask_active = result->mask_active;
		result->mask_active = active;
	}
	fits_swap_all_except_rwlock(target, result);
}

/* The commit of @item_id's new pixels is final and @old holds the superseded
 * ones: settle the masks if the edit changed the size of the image.  They were
 * carried through the old geometry step and cannot be taken back out of it. */
void nde_commit_drop_masks(gint item_id, const fits *target, const fits *old) {
	if (old->mask && (old->rx != target->rx || old->ry != target->ry)) {
		siril_log_warning(_("The history edit changed the size of the image: "
		                    "its mask no longer matches and has been removed\n"));
		gui_iface.on_mask_state_changed();
		if (target == gfit)
			gui_iface.update_mask_enable(FALSE);
	}
	if (item_id >= 0) {
		flis_stack_writer_lock();
		flis_layer_drop_unfitting_lmask(flis_layer_get_by_id(item_id));
		flis_stack_writer_unlock();
	}
}

/* Writer-lock @fit for a short commit window, quiescing the lazy-tile
 * materialise pool first when @fit IS the displayed image: GRWLock has no
 * writer preference, so an unquiesced writer starves behind the pool's
 * back-to-back reader-locked tile fills on a large image.  Counting
 * suppression (gui_iface_impl.c), so nesting under an outer suppression
 * is safe.  Returns whether the pool was quiesced; pass it back to
 * nde_commit_unlock(). */
gboolean nde_commit_lock(fits *fit) {
	gboolean quiesce = (fit == gfit);
	if (quiesce)
		gui_iface.set_suppress_redraws(TRUE);
	g_rw_lock_writer_lock(&fit->rwlock);
	return quiesce;
}

void nde_commit_unlock(fits *fit, gboolean quiesced) {
	g_rw_lock_writer_unlock(&fit->rwlock);
	if (quiesced)
		gui_iface.set_suppress_redraws(FALSE);
}

/* Set while an edit to a GEOMETRIC joint record (flis.register) cascades to
 * its participants.  Those layers are sitting where the record's warp put
 * them, so the recompute has to re-anchor them from the baseline even when
 * the chain it replays now has no geometry member left to move them — which
 * is exactly what deleting the registration produces.  Deliberately NOT the
 * general rule: a layer the user dragged carries a position no record
 * describes, and forcing the baseline on every recompute would undo it. */
static gboolean joint_geometry_reanchor = FALSE;

void nde_replay_set_joint_reanchor(gboolean on) {
	joint_geometry_reanchor = on;
}

/* Is @item_id in the list of ids @list? */
static gboolean list_has_item(const gchar *list, gint item_id) {
	gchar **ids = g_strsplit(list ? list : "", ",", -1);
	gboolean found = FALSE;
	for (gchar **p = ids; *p && !found; p++)
		found = g_ascii_strtoll(*p, NULL, 10) == item_id;
	g_strfreev(ids);
	return found;
}

gboolean nde_canvas_step_is_repeated(gint64 record_id, gint item_id) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gboolean found = FALSE;
	for (guint i = 0; log && i < log->len && !found; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (rec->record_id != record_id || rec->scope != NDE_SCOPE_CANVAS)
			continue;
		GHashTable *kv = nde_kv_parse(rec->params);
		found = list_has_item(g_hash_table_lookup(kv, "placed"), item_id);
		g_hash_table_unref(kv);
	}
	if (log)
		g_ptr_array_unref(log);
	return found;
}

gboolean nde_is_canvas_record(const nde_record *rec) {
	return rec->scope == NDE_SCOPE_CANVAS && rec->target_item_id == -1 &&
	       rec->op_id && g_str_has_prefix(rec->op_id, "canvas.");
}

/* A canvas rotation that also rotated the pixels of the layers: each of them
 * turned around the centre it had before that rotation. */
gboolean nde_canvas_turns_layers(const nde_record *rec) {
	if (!nde_is_canvas_record(rec) || strcmp(rec->op_id, "canvas.rotate"))
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gboolean layers = FALSE;
	nde_kv_get_bool(kv, "layers", &layers);
	g_hash_table_unref(kv);
	return layers;
}

/* Did the canvas get the size of the turned one?  With the layers only if the
 * record says so: the dialog of the canvas keeps its size. */
static gboolean turns_canvas(GHashTable *kv) {
	gboolean layers = FALSE, canvas = FALSE;
	nde_kv_get_bool(kv, "layers", &layers);
	nde_kv_get_bool(kv, "canvas", &canvas);
	return !layers || canvas;
}

/* The size of the canvas before the record number @before of @log.  FALSE if the
 * history does not say it. */
gboolean nde_canvas_size_at(const GPtrArray *log, guint before, gint *w, gint *h) {
	gboolean known = FALSE;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		const gboolean registration = nde_joint_is_geometric_op(rec->op_id);
		if (!registration && !nde_is_canvas_record(rec))
			continue;
		GHashTable *kv = nde_kv_parse(rec->params);
		gint64 a, b;
		if (!known && nde_kv_get_int(kv, "w0", &a) && nde_kv_get_int(kv, "h0", &b)) {
			/* the size before all of them, even if it was not the first */
			*w = (gint)a;
			*h = (gint)b;
			known = TRUE;
		}
		if (known && i < before) {
			double angle;
			if (registration)
				nde_joint_register_canvas_size(rec, w, h);
			else if (nde_kv_get_double(kv, "angle", &angle)) {
				if (turns_canvas(kv))
					flis_canvas_turned_size(angle, w, h);
			} else if (g_strcmp0(rec->op_id, "canvas.mirror") &&
			           g_strcmp0(rec->op_id, "canvas.move_layer") &&
			           nde_kv_get_int(kv, "w", &a) && nde_kv_get_int(kv, "h", &b)) {
				*w = (gint)a;
				*h = (gint)b;
			}
		}
		g_hash_table_unref(kv);
		if (known && i + 1 >= before)
			break;
	}
	return known;
}

/* The size of the canvas before all the steps of the history, for a new record;
 * unchanged if there is none that knows it. */
void nde_canvas_first_size(gint *w, gint *h) {
	GPtrArray *log = nde_history_snapshot(NULL);
	nde_canvas_size_at(log, 0, w, h);
	if (log)
		g_ptr_array_unref(log);
}

/* Do to the position of @item_id what the canvas operation number @i of @log
 * did.  The record names the items that already had a baseline at the time:
 * those chains start from a position on the OLD canvas, so a replay has to
 * repeat the operation where it happened; a baseline taken later already
 * includes it.  Where a rotation or a mirror puts a layer depends on its size,
 * which an edit can change, so it is calculated again. */
static void canvas_move(const GPtrArray *log, guint i, gint item_id, nde_state *state) {
	const nde_record *rec = g_ptr_array_index(log, i);
	if (!nde_is_canvas_record(rec))
		return;
	GHashTable *kv = nde_kv_parse(rec->params);
	gint64 dx, dy;
	double angle;
	gint w = 0, h = 0;
	const gchar *moves = g_hash_table_lookup(kv, "moves");
	if (moves) {
		/* older histories: the shift that each layer had, "id:dx:dy,..." */
		gchar **list = g_strsplit(moves, ",", -1);
		for (gchar **p = list; *p; p++) {
			int id, mx, my;
			if (sscanf(*p, "%d:%d:%d", &id, &mx, &my) == 3 && id == item_id) {
				state->pos_x += mx;
				state->pos_y += my;
			}
		}
		g_strfreev(list);
	} else if (item_id >= 0 && !list_has_item(g_hash_table_lookup(kv, "placed"), item_id)) {
		;
	} else if (nde_kv_get_int(kv, "dx", &dx) && nde_kv_get_int(kv, "dy", &dy)) {
		/* the move of one layer is not that of an unnamed one */
		if (item_id >= 0 || strcmp(rec->op_id, "canvas.move_layer")) {
			state->pos_x += (gint)dx;
			state->pos_y += (gint)dy;
		}
	} else if (state->pix && nde_canvas_size_at(log, i, &w, &h)) {
		const guint rx = state->pix->rx, ry = state->pix->ry;
		gboolean flag = FALSE;
		if (nde_kv_get_double(kv, "angle", &angle)) {
			gint new_w = w, new_h = h;
			double cx = state->pos_x + rx / 2.0, cy = state->pos_y + ry / 2.0;
			if (nde_kv_get_bool(kv, "layers", &flag) && flag && state->turned) {
				cx = state->centre_x;
				cy = state->centre_y;
			}
			if (turns_canvas(kv))
				flis_canvas_turned_size(angle, &new_w, &new_h);
			flis_canvas_turned_position(angle, w, h, new_w, new_h, cx, cy, rx, ry,
			                            &state->pos_x, &state->pos_y);
		} else {
			if (nde_kv_get_bool(kv, "vertical", &flag) && flag)
				state->pos_y = h - state->pos_y - (gint)ry;
			if (nde_kv_get_bool(kv, "horizontal", &flag) && flag)
				state->pos_x = w - state->pos_x - (gint)rx;
		}
	}
	state->turned = FALSE;
	g_hash_table_unref(kv);
}

void nde_canvas_moves(const GPtrArray *log, gint item_id, gint64 after_id,
                      gint64 before_id, nde_state *state) {
	gboolean on = after_id == 0;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (before_id && rec->record_id == before_id)
			return;
		if (on)
			canvas_move(log, i, item_id, state);
		if (rec->record_id == after_id)
			on = TRUE;
	}
}

void nde_canvas_moves_from(const GPtrArray *log, gint64 first_id, nde_state *state) {
	for (guint i = 0; log && i < log->len; i++)
		if (((const nde_record *)g_ptr_array_index(log, i))->record_id >= first_id)
			canvas_move(log, i, -1, state);
}

void nde_canvas_moves_unplaced(const GPtrArray *log, gint item_id, gint64 after_id, nde_state *state) {
	gboolean on = FALSE;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (on && nde_is_canvas_record(rec)) {
			GHashTable *kv = nde_kv_parse(rec->params);
			gint64 moved = 0, dx = 0, dy = 0;
			if (list_has_item(g_hash_table_lookup(kv, "placed"), item_id)) {
				;
			} else if (strcmp(rec->op_id, "canvas.move_layer")) {
				canvas_move(log, i, -1, state);
			} else if (nde_kv_get_int(kv, "layer", &moved) && moved == item_id
					&& nde_kv_get_int(kv, "dx", &dx) && nde_kv_get_int(kv, "dy", &dy)) {
				state->pos_x += (gint)dx;
				state->pos_y += (gint)dy;
			}
			g_hash_table_unref(kv);
		}
		if (rec->record_id == after_id)
			on = TRUE;
	}
}

/* Is @rec one of the rotations of the layers that belong to one of the canvas? */
static gboolean layers_turned_after(const GPtrArray *log, const nde_record *rec) {
	gboolean on = FALSE;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		if (r == rec)
			on = TRUE;
		else if (on && strcmp(r->op_id ? r->op_id : "", op_desc_rotation.id))
			return nde_canvas_turns_layers(r);
	}
	return FALSE;
}

static gint64 chain_member_id(const nde_chain *chain, guint i) {
	return ((const nde_record *)g_ptr_array_index(chain->records, i))->record_id;
}

void nde_replay_settle_position(nde_state *state, const nde_chain *chain,
                                guint upto, gint64 before_id) {
	if (state && state->has_pos)
		nde_canvas_moves(chain->snapshot, chain->item_id,
		                 upto ? chain_member_id(chain, upto - 1) : 0,
		                 before_id, state);
}

/* Is one of the first @upto steps of @chain one that a script moved the layer in?  Its
 * stored result says where to, the start of the chain does not. */
static gboolean moved_by_script(const nde_chain *chain, guint upto) {
	for (guint i = 0; i < upto && i < chain->records->len; i++)
		if (nde_record_is_script_geometry(g_ptr_array_index(chain->records, i)))
			return TRUE;
	return FALSE;
}

void nde_replay_arm_position(nde_state *start, const nde_chain *chain, guint from) {
	if (!start)
		return;
	/* A chain with no geometry member does not move the layer, so its result
	 * has no position of its own — whatever position the layer has is the
	 * user's, and committing the stored one back would undo a drag.  Drop the
	 * position the restart state came with rather than carry it. */
	if (!chain->has_geometry && !joint_geometry_reanchor) {
		start->has_pos = FALSE;
		return;
	}
	/* Two ways to end up wanting the baseline's position instead of the one
	 * the restart state came with:
	 *   - re-anchoring a joint participant whose chain no longer moves it, the
	 *     layer being sat where the deleted registration put it, so that the
	 *     baseline is the only position that means anything;
	 *   - a restart state carrying none at all — one saved before positions
	 *     were stored with pixels, or from a chain that had not moved anything
	 *     yet. */
	if ((joint_geometry_reanchor && !chain->has_geometry && !moved_by_script(chain, from)) || !start->has_pos) {
		start->has_pos = nde_checkpoint_baseline_position(chain->item_id,
		                                                  &start->pos_x,
		                                                  &start->pos_y);
		gint64 since = 0;
		if (!start->has_pos && chain->from_composite) {
			start->has_pos = TRUE;
			start->pos_x = start->pos_y = 0;
			since = chain_member_id(chain, 0);
		}
		if (start->has_pos && from > 0 && from <= chain->records->len)
			nde_canvas_moves(chain->snapshot, chain->item_id, since,
			                 chain_member_id(chain, from - 1), start);
	}
}

/* Move the layer to where the replay left it.  The pixels are committed by
 * the caller's swap; without this the layer would keep the position its
 * pre-edit geometry produced, which the new pixels no longer match.  A state
 * with no position leaves the layer alone — see nde_state.h. */
void nde_commit_layer_position(gint item_id, const nde_state *result) {
	if (item_id < 0 || !result || !result->has_pos)
		return;
	flis_layer_t *lay = flis_layer_get_by_id(item_id);
	if (!lay)
		return;
	lay->position_x = result->pos_x;
	lay->position_y = result->pos_y;
	gui_iface.flis_invalidate_composite();
}

/* What every successful history edit does once its own work is committed.
 * @target is the fits whose pixels changed, or NULL when the edit changed no
 * live pixels of its own (a mask value, or an item a composite consumed) —
 * there are then no cached statistics to drop.  @done_msg is the caller's,
 * already translated, because what was done differs and the user is told. */
void nde_edit_finish(fits *target, const char *done_msg) {
	/* No meta-undo: stale undo entries would restore pixels the
	 * log no longer describes. */
	undo_flush();
	if (target)
		invalidate_stats_from_fit(target);
	/* the dialogs may be using the histograms in the GTK thread */
	g_mutex_lock(&com.histogram_mutex);
	gui_iface.invalidate_histogram();
	g_mutex_unlock(&com.histogram_mutex);
	if (is_current_image_flis())
		gui_iface.flis_invalidate_composite();
	edit_refresh_display();
	gui_iface.set_progress(PROGRESS_DONE, done_msg);
}

static nde_state *resolve_item_state(gint item_id, gint64 upto_record_id,
                                     gchar **err);
static nde_state *resolve_item_state_bound(gint item_id, gint64 upto_record_id,
                                           gboolean exclusive, gchar **err);

/* Give @out, an image of the canvas, the solution and keywords of @first, which is at
 * (@pos_x, @pos_y) */
static void composite_take_header(fits *out, const fits *first, gint pos_x, gint pos_y) {
	nde_keywords keys;
	nde_keywords_get(&keys, first);
	nde_keywords_set(&keys, out);
	if (!has_wcs((fits *)first))
		return;
	int status = -1;
	out->keywords.wcslib = wcs_deepcopy(first->keywords.wcslib, &status);
	if (status) {
		siril_log_debug("composite: could not copy wcslib struct\n");
		return;
	}
	out->keywords.wcsdata = first->keywords.wcsdata;
	flis_wcs_from_layer_to_canvas(out, pos_x, pos_y, first->ry, out->ry);
}

/* Run one composite member (nde_composite.h) — merge-down with
 * two inputs, flatten with all of them.
 *
 * @base is the accumulated replay state, which is one of the inputs already
 * resolved for free: the one whose item this chain belongs to.  That input's
 * pin is deliberately NOT followed — resolving it through the chain machinery
 * would recurse, since its chain contains this very record.  Every other input
 * is a live edge, re-derived by replaying its own chain.
 *
 * The result has the plate solution and keywords of the first input, as the live
 * merge and flatten give them, for the later steps to carry along.
 *
 * Returns a new fits; @base is left alone on both paths and stays the caller's
 * to free.  On success the layer's position becomes the canvas origin, because
 * the composite is canvas-sized and canvas-aligned — the same reset the live
 * merge and flatten perform.
 */
static nde_state *composite_apply(nde_state *base, const nde_record *rec,
                                  const nde_chain *chain, gchar **err) {
	const gint item_id = chain->item_id;
	nde_composite_state *st = nde_composite_state_parse(rec->params);
	if (!st) {
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the composite's inputs were not recorded"),
		                       rec->record_id);
		return NULL;
	}
	guint n = st->inputs->len;
	fits **pixels = g_new0(fits *, n);
	fits **masks = g_new0(fits *, n);
	/* The inputs this call resolved for itself, and so has to free.  @base is
	 * not among them — it is the accumulated replay state and stays the
	 * caller's. */
	nde_state **resolved = g_new0(nde_state *, n);
	GPtrArray *log = nde_history_snapshot(NULL);
	gboolean ok = TRUE;
	for (guint i = 0; i < n && ok; i++) {
		nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		/* The mask is a stored copy, not a replay: it is read for every visible
		 * masked input, including the one whose pixels are @base. */
		if (in->visible && in->was_masked) {
			const nde_pin *mp = in->mask_item_id ?
					nde_record_input_by_item(rec, in->mask_item_id) : NULL;
			masks[i] = nde_state_release(nde_mask_state_get(mp));
			if (!masks[i]) {
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the layer mask of '%s' is no longer stored"),
				                       rec->record_id, in->name ? in->name : "?");
				ok = FALSE;
				break;
			}
		}
		if (in->item_id == item_id) {
			pixels[i] = base ? base->pix : NULL;
			/* Reached only if a composite record ever sits mid-chain on its
			 * own item.  The current capture reissues the survivor's identity
			 * before committing (image_format_flis.c), so today no recorded
			 * input matches the target and base is always NULL — resolved
			 * inputs are re-anchored below instead. */
			if (base && base->has_pos) {
				in->position_x = base->pos_x;
				in->position_y = base->pos_y;
			}
			continue;
		}
		if (!in->visible && i)
			continue;   /* contributes nothing: not worth a replay */
		const nde_pin *pin = nde_record_input_by_item(rec, in->item_id);
		if (!pin) {
			if (!in->visible)
				continue;
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the layer '%s' it consumed is not recorded as an input"),
			                       rec->record_id, in->name ? in->name : "?");
			ok = FALSE;
			break;
		}
		gchar *why = NULL;
		resolved[i] = resolve_item_state(pin->item_id, pin->record_id, &why);
		if (!resolved[i] && !in->visible) {   /* only the solution is missing */
			g_free(why);
			continue;
		}
		ok = resolved[i] != NULL;
		if (!ok) {
			*err = why;
			break;
		}
		pixels[i] = resolved[i]->pix;
		if (resolved[i]->has_pos) {
			/* A geometry member owns this input's position — the same rule
			 * nde_commit_layer_position applies to a live layer's replay — so
			 * an amended geometry step (a crop moved to a new origin) moves
			 * where the input lands in the composite.  The recorded position
			 * stays authoritative only for chains that never moved. */
			/* It is where the layer was at the pinned record; the canvas may
			 * have moved between that and the merge. */
			nde_canvas_moves(log, pin->item_id, pin->record_id, rec->record_id,
			                 resolved[i]);
			in->position_x = resolved[i]->pos_x;
			in->position_y = resolved[i]->pos_y;
		}
	}
	fits *out = ok ? nde_composite_render(st, pixels, masks, err) : NULL;
	if (out && n && pixels[0]) {
		const nde_composite_input *first = &g_array_index(st->inputs, nde_composite_input, 0);
		composite_take_header(out, pixels[0], first->position_x, first->position_y);
	}
	for (guint i = 0; i < n; i++) {
		nde_state_free(resolved[i]);
		if (masks[i]) {
			nde_fits_free(masks[i]);
		}
	}
	g_free(pixels);
	g_free(masks);
	g_free(resolved);
	if (log)
		g_ptr_array_unref(log);
	nde_composite_state_free(st);
	if (!out)
		return NULL;
	/* Canvas-sized and canvas-aligned: the same origin reset the live merge and
	 * flatten perform.  Only meaningful for a chain that carries a position at
	 * all — one that does not leaves the layer where the user put it. */
	const gboolean placed = base ? base->has_pos : chain->has_geometry || joint_geometry_reanchor;
	return placed ? nde_state_new_at(out, 0, 0) : nde_state_new(out);
}

/* The parameters of @rec with the path of its file, if it has one.  NULL + @err
 * when the file is gone or not the same any more. */
static gchar *replay_params(const nde_record *rec, gchar **err) {
	gchar *why = NULL;
	gchar *params = nde_operand_resolve(rec->params, &why);
	if (why)
		*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): %s"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?", why);
	g_free(why);
	return params;
}

/* Apply members [from..upto) to @scratch (consumed on failure).  Returns
 * @scratch on success, NULL + @err on failure.
 *
 * @scratch is a STATE, not pixels: a geometry member moves the layer as well
 * as changing its pixels, and each move is relative to the previous position,
 * so both halves travel together through the run (nde_state.h).  A state with
 * no position hands the hooks NULL and they move nothing. */
/* The record currently being applied by the replay driver, for hooks whose
 * recompute needs record-scoped side data — the photometric pipeline reads
 * its embedded star catalogue (nde_cat.h) under this id.  0 outside a
 * replayed record.  Single conductor thread; a plain static suffices. */
static gint64 replay_current_record;

gint64 nde_replay_current_record_id(void) {
	return replay_current_record;
}

void nde_replay_set_current_record(gint64 record_id) {
	replay_current_record = record_id;
}

/* ---- the deposit rule (see nde_replay.h) ------------------------------- */

gboolean nde_deposit_due(gint64 compute_us, gboolean have_estimate,
                         gint64 est_write_us, gboolean last) {
	if (last || !have_estimate)
		return TRUE;   /* the end of the chain; or no measurement yet, which
		                * this deposit then provides */
	return (double)compute_us > NDE_DEPOSIT_K * (double)est_write_us;
}

static gint64 state_payload_bytes(const nde_state *state) {
	const fits *f = state ? state->pix : NULL;
	if (!f)
		return 0;
	size_t n = (size_t)f->naxes[0] * f->naxes[1] * f->naxes[2];
	return (gint64)(n * (f->type == DATA_USHORT ? sizeof(WORD) : sizeof(float)));
}

/* After step @rec, which began at @step_t0: deposit its state if the compute
 * since the last deposit outweighs what writing one would cost, else make
 * sure the pool holds nothing older under its tag.  Measured, not
 * configured: write speed comes from the snapstore's per-tier estimate, so
 * deposits are nearly free on a RAM-backed tier and rare on slow storage.
 * Buffered writes return before they reach the device, so the estimate runs
 * fast and this deposits more often than ideal — never more than the old
 * deposit-every-step behaviour. */
static void replay_deposit(const nde_state *state, const nde_chain *chain,
                           const nde_record *rec, gboolean last,
                           gint64 *acc_us, gint64 step_t0) {
	if (!nde_trial_may_deposit(chain->item_id))
		return;
	*acc_us += nde_now_us() - step_t0;
	gint64 est = 0;
	gboolean have = nde_snapstore_estimate_deposit_us(state_payload_bytes(state), &est);
	if (nde_deposit_due(*acc_us, have, est, last)) {
		nde_snapstore_deposit_costed(state, chain->item_id, rec->record_id, *acc_us);
		*acc_us = 0;
	} else {
		nde_snapstore_forget(chain->item_id, rec->record_id);
	}
}

nde_state *nde_replay_apply_records(nde_state *state, const nde_chain *chain,
                                    guint from, guint upto, gchar **err) {
	/* Compute since this replay's last deposit (the deposit rule). */
	gint64 acc_us = 0;
	for (guint i = from; i < upto; i++) {
		const gint64 step_t0 = nde_now_us();
		const gboolean last = (i + 1 == upto);
		fits *scratch = state ? state->pix : NULL;
		gboolean deposit = TRUE;
		gint *pos_x = (state && state->has_pos) ? &state->pos_x : NULL;
		gint *pos_y = (state && state->has_pos) ? &state->pos_y : NULL;
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		replay_current_record = rec->record_id;
		/* what the canvas did between the previous member and this one */
		nde_replay_settle_position(state, chain, i, rec->record_id);
		if (state)
			state->turned = FALSE;
		if (!processing_should_continue()) {
			*err = g_strdup(_("cancelled"));
			goto fail;
		}
		const nde_op_class *cls = nde_op_class_for(rec->op_id);
		/* A NULL scratch is legal for exactly one kind of record: the
		 * composite that gives an item born of a merge its origin, which
		 * renders its own inputs and wants no prior state.  Anything else
		 * needs pixels to work on, and used to take the absence of them as
		 * far as scratch->mask.  Callers guard their own restart points; this
		 * is the last one, so that a gap upstream is a failed replay and not
		 * a lost session. */
		if (!scratch && cls->family != NDE_OPC_COMPOSITE) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) has no "
			                         "image to run on — the history has no "
			                         "starting state before it"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			goto fail;
		}
		if (rec->tier == NDE_TIER_C) {
			/* Replayable Python script: re-run it on the accumulated state.
			 * Chain membership already vetted the recipe via
			 * member_invalid_reason, but the gate re-checks — the file can
			 * change between chain build and execution. */
			if (tier_c_rerun(scratch, rec, chain->item_id, err))
				goto fail;
			/* The script's own commands went through start_in_new_thread,
			 * which sets the busy cursor on submission and clears it when the
			 * job ends — and the flag is a boolean, not a count, so the last
			 * of them cleared the conductor's.  Take it back: there may be
			 * many records still to replay after this one. */
			gui_iface.set_busy(TRUE);
			if (!nde_trial_keep_step_result(rec, state, err))
				goto fail;
			replay_deposit(state, chain, rec, last, &acc_us, step_t0);
			continue;
		}
		/* Every family is listed so that adding one is a compiler warning
		 * here rather than a record that silently takes the descriptor
		 * path below and does the wrong thing. */
		switch (cls->family) {
		case NDE_OPC_JOINT: {
			/* A joint record (nde_joint.h): recompute the multi-layer
			 * analysis — siblings resolved positionally, this chain's state
			 * supplied by the accumulated scratch — and apply only this
			 * participant's share.  The result is generation-cached, so the
			 * N participant replays of one edit share one analysis.
			 *
			 * Dispatch on the op: the SCALAR joint ops derive a per-layer
			 * affine, but registration derives a WARP and a new frame size,
			 * which the affine path cannot express — handing it to
			 * nde_joint_factor_for_item would multiply the layer by a
			 * meaningless number and leave it the wrong size. */
			if (nde_joint_is_geometric_op(rec->op_id)) {
				if (!nde_joint_register_apply(rec, state, chain->item_id, err))
					goto fail;
				replay_deposit(state, chain, rec, last, &acc_us, step_t0);
				continue;
			}
			double s = 1.0, o = 0.0;
			if (!nde_joint_factor_for_item(rec, state, chain->item_id,
			                               &s, &o, err))
				goto fail;
			flis_affine_layer_pixels(scratch, s, o);
			invalidate_stats_from_fit(scratch);
			replay_deposit(state, chain, rec, last, &acc_us, step_t0);
			continue;
		}
		case NDE_OPC_COMPOSITE: {
			nde_state *merged = composite_apply(state, rec, chain, err);
			if (!merged)
				goto fail;   /* state untouched — the fail path frees it */
			/* NULL when this composite is the item's origin: an item born of
			 * a merge has no prior state for the composite to replace. */
			nde_state_free(state);
			state = merged;
			replay_deposit(state, chain, rec, last, &acc_us, step_t0);
			continue;
		}
		/* Everything else runs its descriptor's hook below.  The families that
		 * never become chain members (compositing state, structural, analysis)
		 * were filtered long before this loop; they are listed to keep the
		 * switch exhaustive, not because they can arrive here. */
		case NDE_OPC_PIXEL:
		case NDE_OPC_MASK:
		case NDE_OPC_DOCUMENT:
		case NDE_OPC_COMPOSITING:
		case NDE_OPC_STRUCTURAL:
		case NDE_OPC_ANALYSIS:
		case NDE_OPC_UNKNOWN:
			break;
		}
		const op_descriptor *op = op_descriptor_by_id(rec->op_id);
		gchar *params = replay_params(rec, err);
		if (!params)
			goto fail;
		gpointer user = op->deserialize(params, rec->op_version);
		if (!user) {
			g_free(params);
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): parameters failed to parse"),
			                       rec->record_id, rec->op_id);
			goto fail;
		}
		GHashTable *kv = op->replay_pre ? nde_kv_parse(params) : NULL;
		g_free(params);
		if (kv) {
			int rc = op->replay_pre(user, kv, scratch);
			g_hash_table_unref(kv);
			if (rc) {
				destroy_any_args(user);
				*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): replay preparation failed"),
				                       rec->record_id, rec->op_id);
				goto fail;
			}
		}
		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		if (!args) {
			destroy_any_args(user);
			*err = g_strdup(_("out of memory"));
			goto fail;
		}
		/* Restore the record's mask input before running it.  Without this
		 * the op would run unmasked and the replay would claim to have
		 * reproduced a record it did not. */
		if (!nde_mask_pin_install(scratch, rec, err)) {
			destroy_any_args(user);
			free(args);
			goto fail;
		}
		args->fit = scratch;       /* PRIVATE fits — the whole point */
		args->op = op;
		args->user = user;
		args->nde_replay = TRUE;
		args->mask_aware = (scratch->mask != NULL);
		/* NULL unless the chain has geometry — and then only for a step that
		 * moved the layer.  A geometry step recorded on a plain image before
		 * it was promoted is scope LAYER (nde_history_rebind_item): it
		 * changed pixels and must leave the carried offset alone. */
		gboolean moves = rec->scope == NDE_SCOPE_CANVAS ||
		                 nde_joint_is_geometric_op(rec->op_id);
		if (moves && pos_x && !strcmp(rec->op_id, op_desc_rotation.id)) {
			/* a rotation of all the layers with the canvas needs this centre,
			 * which is not stored with the state */
			state->centre_x = *pos_x + scratch->rx / 2.0;
			state->centre_y = *pos_y + scratch->ry / 2.0;
			state->turned = TRUE;
			deposit = !layers_turned_after(chain->snapshot, rec);
		}
		args->layer_pos_x = moves ? pos_x : NULL;
		args->layer_pos_y = moves ? pos_y : NULL;
		args->max_threads = com.max_thread;
		/* A calibration needs the solution that the image has now, which can be newer than
		 * this state; the state itself stays as it is. */
		const gboolean calibrates = !strcmp(rec->op_id, "color.photometric_cc");
		const wcs_info own_data = scratch->keywords.wcsdata;
		struct wcsprm *own = scratch->keywords.wcslib;
		if (calibrates) {
			int status = 0;
			scratch->keywords.wcslib = wcs_deepcopy(own, &status);
			nde_trial_give_solution(chain->item_id, rec->record_id, scratch);
			replay_current_record = rec->record_id;
		}
		int rc = GPOINTER_TO_INT(generic_image_worker(args));
		free_generic_img_args(args);   /* frees user via its destructor too */
		if (calibrates) {
			free_wcs(scratch);
			scratch->keywords.wcslib = own;
			scratch->keywords.wcsdata = own_data;
		}
		nde_mask_pin_clear(scratch);
		if (rc) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) failed to apply"),
			                       rec->record_id, rec->op_id);
			goto fail;
		}
		/* the next step may calculate with them */
		invalidate_stats_from_fit(scratch);
		/* Deposit the intermediate state so the NEXT edit
		 * restarts here instead of the baseline — when the rule says it is
		 * worth writing.  Pure cache — silent when the budget pref is 0 or
		 * the write fails. */
		if (deposit)
			replay_deposit(state, chain, rec, last, &acc_us, step_t0);
		else
			nde_snapstore_forget(chain->item_id, rec->record_id);
	}
	replay_current_record = 0;
	return state;

fail:
	replay_current_record = 0;
	nde_state_free(state);
	return NULL;
}

/* The state of @item_id just after @upto_record_id (0 = its whole chain).
 * A LIVE edge: the value is re-derived by replaying the item rather than read
 * from a stored copy, which is what lets an amend upstream of it take effect.
 * Caller owns the result. */
/* The fits a chain edit commits into: gfit for plain images, the layer's
 * fit for FLIS items (same pointer when it is the active layer). */
fits *nde_edit_target_fits(gint item_id) {
	if (item_id < 0)
		return gfit;
	flis_layer_t *lay = flis_layer_get_by_id(item_id);
	return lay ? lay->fit : NULL;
}

/* Shared core of amend (new_params != NULL) and delete (new_params == NULL).
 * Conductor context: the caller holds SLOT_REPLAY, so capture, undo and
 * python cannot interleave with the replay or the commit. */
/* Checkpoint-built replay results carry pixels, WCS and a few keywords only
 * (nde_snap stores no header text, other keywords or HISTORY).  A history edit rewrites pixel
 * parameters, not the document's identity: after a commit swap, move the
 * pre-edit metadata (keywords, header text, unknown keys, FITS HISTORY)
 * from the superseded fits back onto the target, keeping the REPLAYED WCS
 * WHEN THE REPLAY PRODUCED ONE — the chain may legitimately
 * have changed it, but a replay carrying no WCS has not un-solved the
 * image and must not clear the solve it already had.
 * @old is the pre-edit fits the swap left holding the rich metadata; it is
 * about to be cleared, so ownership moves are plain pointer swaps. */
void nde_commit_restore_metadata(gint item_id, fits *target, fits *old) {
	gboolean quiesced = nde_commit_lock(target);
	/* Move the replayed WCS aside, swap the keyword structs wholesale, then
	 * put the replayed WCS back.  The superseded wcslib travels to @old inside
	 * its keywords struct, so clearfits(@old) frees it properly.
	 *
	 * ONLY when the replay actually produced a WCS, though.  A replay that
	 * carries none did not UN-SOLVE the image: it can have been solved after
	 * the state that the replay started from, and solving is no step of the
	 * history.  Keeping the replayed NULL silently dropped the
	 * merged image's solve on the FIRST amend, and the next edit needing a WCS
	 * donor — the group-calibration replay hunting for a solved layer to
	 * donate one to its composite — then failed outright with "no WCS data or
	 * it is not supported" and fell back to the stored calibration. */
	/* The replayed one can also be older than the present one: the running edit knows that. */
	const gboolean keeps_solution = nde_trial_keeps_solution(item_id, target);
	const gboolean replay_solved = !keeps_solution && target->keywords.wcslib != NULL;
	wcs_info replay_wcsdata      = target->keywords.wcsdata;
	struct wcsprm *replay_wcslib = target->keywords.wcslib;
	/* Same for the keywords that the steps change with the pixels: deleting a
	 * mirror or a binning has to undo its effect on them.  The pixel size can
	 * be set by hand, so it only follows the binning and the resampling. */
	const gboolean replay_keys   = nde_keywords_known(target);
	nde_keywords replayed, kept;
	nde_keywords_get(&replayed, target);
	nde_keywords_get(&kept, old);
	if (replayed.pixel_size_x <= 0. ||
	    (replayed.binning_x == kept.binning_x && replayed.binning_y == kept.binning_y &&
	     !nde_trial_changes_scale(item_id))) {
		replayed.pixel_size_x = kept.pixel_size_x;
		replayed.pixel_size_y = kept.pixel_size_y;
	}
	fkeywords rich = old->keywords;
	old->keywords = target->keywords;         /* replay-minimal set... */
	/* ...plus whichever WCS is being superseded. */
	old->keywords.wcslib = replay_solved ? rich.wcslib : replay_wcslib;
	target->keywords = rich;
	fits_limits_follow(target, fits_is_8bit(old));
	if (replay_solved) {
		target->keywords.wcsdata      = replay_wcsdata;
		target->keywords.wcslib       = replay_wcslib;
	}
	if (keeps_solution)
		nde_trial_settle_solution(item_id, target, old);     /* @old has the replayed one now */
	if (replay_keys)
		nde_keywords_set(&replayed, target);
	/* whether they are known, and so saved */
	target->focalkey = old->focalkey;
	target->pixelkey = old->pixelkey;

	char *h = target->header;
	target->header = old->header;
	old->header = h;
	gchar *u = target->unknown_keys;
	target->unknown_keys = old->unknown_keys;
	old->unknown_keys = u;
	GSList *hist = target->history;
	target->history = old->history;
	old->history = hist;
	nde_commit_unlock(target, quiesced);
}

/* The bound-aware core.  @exclusive says which side of the anchor the prefix
 * ends on: FALSE replays up to AND INCLUDING the anchor's log position (a
 * pin's "state after this record"), TRUE stops JUST BEFORE it (a joint
 * record resolving a sibling's pre-record state, nde_joint.h — inclusive
 * would replay the joint record itself and recurse forever).
 *
 * The result carries a position only when this chain moves the layer; a
 * consumer that finds none must keep whatever position it already had, since
 * the recorded capture-time one is then the only truth. */
static nde_state *resolve_item_state_bound(gint item_id, gint64 upto_record_id,
                                           gboolean exclusive, gchar **err) {
	nde_chain *c = nde_chain_build(item_id);
	/* A pin's record_id of 0 means the item's BASELINE, not "all of it"
	 * (nde_history.h) — the state before anything was recorded against it.
	 * Reading it as "the whole chain" made a mask pinned to the untouched
	 * image re-derive from a later state once the image gained records.
	 *
	 * The pin names a record in the item's HISTORY, and that is a wider set
	 * than its pixel chain: a compositing-state change (opacity, blend,
	 * visibility) or a mask step can be the last record against an item
	 * without being a member here, and a member can later be deleted.  The
	 * meaning is positional either way — "the state as of that point in the
	 * log" — so take the prefix of members recorded at or before it rather
	 * than demanding an exact hit and failing when there is none.
	 *
	 * POSITIONAL MEANS POSITION, not id.  Comparing ids assumes they increase
	 * down the log, and insertion breaks that: a step inserted BEFORE the
	 * pinned record has a HIGHER id, so an id comparison stopped the prefix
	 * dead at it and an operation inserted into a consumed input changed
	 * nothing at all.  The chain's members are views into a snapshot held in
	 * log order, so the snapshot is what says which came first. */
	guint upto = 0;
	gboolean anchored = FALSE;
	if (upto_record_id) {
		gint anchor_pos = -1;
		for (guint i = 0; c->snapshot && i < c->snapshot->len; i++) {
			const nde_record *r = g_ptr_array_index(c->snapshot, i);
			if (r->record_id == upto_record_id) {
				anchor_pos = (gint)i;
				anchored = TRUE;
				break;
			}
		}
		for (guint i = 0; i < c->records->len; i++) {
			const nde_record *m = g_ptr_array_index(c->records, i);
			if (anchor_pos < 0) {
				/* The pin names a record the log no longer holds; with no
				 * position to compare against, fall back to the id. */
				if (m->record_id > upto_record_id ||
				    (exclusive && m->record_id == upto_record_id))
					break;
			} else {
				gint member_pos = -1;
				for (guint j = 0; c->snapshot && j < c->snapshot->len; j++) {
					if (g_ptr_array_index(c->snapshot, j) == m) {
						member_pos = (gint)j;
						break;
					}
				}
				if (member_pos > anchor_pos ||
				    (exclusive && member_pos == anchor_pos))
					break;
			}
			upto = i + 1;
		}
	}
	/* Only the members actually replayed matter: [0..upto).  Demanding
	 * whole-chain replayability here refused every pin into a chain with a
	 * barrier anywhere — including barriers far past the pin — and did so
	 * with an EMPTY reason list when the freeze cause was a checkpointed
	 * barrier (those add no reasons, they only move tail_start). */
	if (upto > c->first_block) {
		GString *m = g_string_new(NULL);
		g_string_append_printf(m, _("the source of this input cannot be rebuilt: "));
		if (!c->reasons->len)
			g_string_append(m, _("an earlier step on it cannot be replayed"));
		for (guint i = 0; i < c->reasons->len; i++) {
			if (i)
				g_string_append(m, "; ");
			g_string_append(m, g_ptr_array_index(c->reasons, i));
		}
		*err = g_string_free(m, FALSE);
		nde_chain_free(c);
		return NULL;
	}
	/* A barrier member inside the prefix cannot itself be re-run, but it left
	 * its post-op pixels as a restart point (a checkpoint-less barrier is a
	 * hard blocker, refused above).  Restart from the last one before the
	 * pin and replay only what follows it. */
	gint64 prefix_restart = 0;
	guint prefix_start = 0;
	for (guint i = 0; i < upto; i++) {
		if (g_array_index(c->member_flags, guint8, i) & NDE_CHAIN_MEMBER_BARRIER) {
			const nde_record *b = g_ptr_array_index(c->records, i);
			prefix_restart = b->record_id;
			prefix_start = i + 1;
		}
	}
	if (prefix_restart) {
		nde_state *start = nde_checkpoint_output_get(prefix_restart);
		if (!start) {
			*err = g_strdup_printf(_("the source of this input cannot be rebuilt: "
			                         "the stored pixels of step %" G_GINT64_FORMAT
			                         " are no longer kept"), prefix_restart);
			nde_chain_free(c);
			return NULL;
		}
		nde_replay_arm_position(start, c, prefix_start);
		nde_state *out = nde_replay_apply_records(start, c, prefix_start, upto, err);
		if (anchored)
			nde_replay_settle_position(out, c, upto, upto_record_id);
		nde_chain_free(c);
		return out;
	}
	/* Born of a merge: there is no baseline and none is wanted — the first
	 * member renders the inputs it was given.  The same exemption its
	 * siblings have (nde_chain_replay, nde_replay_chain_restart_state, recompute_item);
	 * without it a composite-born input whose baseline had been evicted
	 * failed here while nde_chain_replay on the same item succeeded. */
	if (c->from_composite) {
		if (upto == 0) {
			/* The pin names a state before the item's origin — nothing can
			 * produce it. */
			*err = g_strdup(_("the input predates the merge that created it"));
			nde_chain_free(c);
			return NULL;
		}
		nde_state *out = nde_replay_apply_records(NULL, c, 0, upto, err);
		if (anchored)
			nde_replay_settle_position(out, c, upto, upto_record_id);
		nde_chain_free(c);
		return out;
	}
	nde_state *start = nde_checkpoint_baseline_get(item_id);
	/* one that is there but could not be read is another matter: the live pixels are
	 * still those from before the edit that is going on */
	if (!start && c->records->len == 0 && !nde_checkpoint_baseline_exists(item_id)) {
		/* Nothing was ever recorded against this item, so no baseline was
		 * ever taken — and none is needed: with no operations to undo, its
		 * current pixels ARE its original state.  This is the ordinary case
		 * for a mask built as the very first thing done to an image. */
		const nde_state *next = nde_trial_result_of(item_id);
		fits *live = next ? next->pix : nde_edit_target_fits(item_id);
		fits *copy = live ? calloc(1, sizeof(fits)) : NULL;
		if (copy) {
			if (!next)
				g_rw_lock_reader_lock(&live->rwlock);
			int rc = copyfits(live, copy, CP_DEEPCOPY | CP_ALLOC, -1);
			if (!next)
				g_rw_lock_reader_unlock(&live->rwlock);
			if (rc) {
				nde_fits_free(copy);
				copy = NULL;
			}
		}
		start = nde_state_new(copy);
	}
	if (!start) {
		*err = g_strdup(_("failed to load the baseline checkpoint"));
		nde_chain_free(c);
		return NULL;
	}
	nde_replay_arm_position(start, c, 0);
	nde_state *out = nde_replay_apply_records(start, c, 0, upto, err);
	if (anchored)
		nde_replay_settle_position(out, c, upto, upto_record_id);
	nde_chain_free(c);
	return out;
}

static nde_state *resolve_item_state(gint item_id, gint64 upto_record_id,
                                     gchar **err) {
	return resolve_item_state_bound(item_id, upto_record_id, FALSE, err);
}

nde_state *nde_replay_resolve_before(gint item_id, gint64 before_record_id, gchar **err) {
	g_return_val_if_fail(before_record_id != 0, NULL);
	return resolve_item_state_bound(item_id, before_record_id, TRUE, err);
}

/* Replay members [0..upto) of a MASK chain.  The result is a fits carrying
 * the rebuilt mask in ->mask; its pixels are whatever the chain started from
 * and are not themselves meaningful.  Mask ops go straight to their hook
 * rather than through generic_mask_worker: everything the worker adds —
 * undo entries, lmask routing, capture, idles — is precisely what a replay
 * must not do. */
/* A geometry step in a mask's chain: it transforms the image with its mask.
 * *scratch may have no pixels if the mask was made from a file, it then gets
 * some of the size of the mask. */
static int mask_chain_geometry(fits **scratch, const nde_record *rec, gpointer user, gint host) {
	fits *fit = *scratch;
	if (!fit->mask)
		return 1;
	if (nde_joint_is_geometric_op(rec->op_id)) {
		/* only the mask from here on */
		fits *warped = calloc(1, sizeof(fits));
		if (!warped)
			return 1;
		warped->rx = fit->rx;
		warped->ry = fit->ry;
		warped->mask = fit->mask;
		warped->mask_active = fit->mask_active;
		fit->mask = NULL;
		nde_fits_free(fit);
		*scratch = warped;
		gchar *err = NULL;
		const gboolean ok = nde_joint_register_apply_to_mask(rec, warped, host, &err);
		if (!ok)
			siril_log_debug("nde: %s\n", err);
		g_free(err);
		return !ok;
	}
	if (!fit->data && !fit->fdata) {
		fits *blank = NULL;
		if (!fit->rx || !fit->ry ||
				new_fit_image(&blank, fit->rx, fit->ry, 1, DATA_FLOAT))
			return 1;
		blank->mask = fit->mask;
		blank->mask_active = fit->mask_active;
		fit->mask = NULL;
		nde_fits_free(fit);
		*scratch = fit = blank;
	}
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	args->fit = fit;
	args->op = op_descriptor_by_id(rec->op_id);
	args->user = user;
	args->nde_replay = TRUE;
	args->max_threads = com.max_thread;
	int rc = GPOINTER_TO_INT(generic_image_worker(args));
	args->user = NULL;	/* the caller frees it */
	free_generic_img_args(args);
	invalidate_stats_from_fit(fit);
	return rc;
}

/* The last step that changed the pixels of @item_id before the step @rec */
static gint64 last_pixel_step_before(const GPtrArray *log, gint item_id, const nde_record *rec) {
	const gboolean is_flis = is_current_image_flis();
	gint64 id = 0;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *r = g_ptr_array_index(log, i);
		if (r == rec)
			break;
		if (nde_record_is_pixel_step_of(r, item_id, is_flis))
			id = r->record_id;
	}
	return id;
}

/* The mask that the duplicated layer had at the step @rec, the first one of the
 * mask of the duplicate */
static fits *duplicated_mask(const nde_record *rec, gint mask_item, gchar **err) {
	nde_chain *chain = nde_chain_build(nde_duplicate_mask_source(rec, mask_item)->item_id);
	guint upto = 0;
	for (guint i = 0; chain->snapshot && i < chain->snapshot->len && upto < chain->records->len; i++) {
		const nde_record *r = g_ptr_array_index(chain->snapshot, i);
		if (r->record_id == rec->record_id)
			break;
		if (r == g_ptr_array_index(chain->records, upto))
			upto++;
	}
	gboolean possible = chain->is_mask && upto > 0 && upto <= chain->first_block;
	for (guint i = 0; possible && i < upto; i++)
		possible = !(g_array_index(chain->member_flags, guint8, i) & NDE_CHAIN_MEMBER_BARRIER);
	fits *out = possible ? nde_mask_chain_replay(chain, upto, err) : NULL;
	if (!out && !*err)
		*err = g_strdup(chain->reasons->len ? g_ptr_array_index(chain->reasons, 0)
		                                    : _("the steps of the mask do not give it"));
	nde_chain_free(chain);
	return out;
}

fits *nde_mask_chain_replay(const nde_chain *chain, guint upto, gchar **err) {
	g_return_val_if_fail(chain->records->len > 0, NULL);
	fits *scratch = NULL;
	const gint host = nde_mask_host(chain->snapshot, chain->item_id);
	/* Which image state @scratch currently holds, so a run of records reading
	 * the same one costs a single replay. */
	gint     src_item = 0;
	gint64   src_rec  = 0;
	gboolean have_src = FALSE;

	for (guint i = 0; i < upto; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (!processing_should_continue()) {
			*err = g_strdup(_("cancelled"));
			goto fail;
		}
		if (nde_duplicate_source(rec)) {	/* the first one */
			scratch = duplicated_mask(rec, chain->item_id, err);
			if (!scratch)
				return NULL;
			continue;
		}
		/* EVERY record that reads the image reads it AT ITS OWN recorded
		 * point.  Only the first record's pin used to be resolved, so a mask
		 * rebuilt later in its own history — mask.from_stars over a stretch
		 * added after mask.from_channel — silently read the pixels the FIRST
		 * record had named, and the replayed mask disagreed with the one the
		 * user had actually built. */
		const nde_pin *img = nde_record_input(rec, "image");
		/* The first one read a file instead: it had to have the size that the
		 * image has at this point. */
		const nde_pin sized = { .item_id = host };
		if (!img && !scratch && host)
			img = &sized;
		/* That point is the place of the record: a step that an edit put
		 * before it, after the one that the pin names, changed what it read. */
		const gint64 img_rec = img ? last_pixel_step_before(chain->snapshot, img->item_id, rec) : 0;
		if (img && (!have_src || img->item_id != src_item || img_rec != src_rec)) {
			/* A mask is built FROM an image; where that image sits on the
			 * canvas is no part of the mask's own value. */
			fits *next = nde_state_release(resolve_item_state_bound(img->item_id,
			                                                        rec->record_id, TRUE, err));
			if (!next)
				goto fail;
			/* The chain rebuilds the mask from nothing: whatever the resolved
			 * image happened to carry is not part of this chain's value. */
			if (next->mask) {
				free_mask(next->mask);
				next->mask = NULL;
			}
			next->mask_active = FALSE;
			/* But the mask built SO FAR crosses the change of source when it
			 * still fits.  A from-image op replaces it in practice; nothing in
			 * the model says one has to, and losing it here would be silent. */
			if (scratch && scratch->mask &&
			    next->rx == scratch->rx && next->ry == scratch->ry) {
				next->mask = scratch->mask;
				scratch->mask = NULL;
				next->mask_active = scratch->mask_active;
			}
			if (scratch) {
				nde_fits_free(scratch);
			}
			scratch  = next;
			src_item = img->item_id;
			src_rec  = img_rec;
			have_src = TRUE;
		}
		if (!scratch) {
			/* nobody knows which image it belonged to */
			scratch = calloc(1, sizeof(fits));
			if (!scratch) {
				*err = g_strdup(_("out of memory"));
				return NULL;
			}
		}
		const op_descriptor *op = op_descriptor_by_id(rec->op_id);
		gchar *params = replay_params(rec, err);
		if (!params)
			goto fail;
		gpointer user = op ? op->deserialize(params, rec->op_version) : NULL;
		g_free(params);
		if (!user) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): parameters failed to parse"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			goto fail;
		}
		int rc;
		if (op->mask_hook) {
			struct generic_mask_args margs = { 0 };
			margs.fit = scratch;
			margs.op = op;
			margs.user = user;
			margs.command = TRUE;      /* no idles, no GUI completion */
			margs.max_threads = com.max_thread;
			op_descriptor_fill_mask_args(&margs);
			rc = margs.mask_hook(&margs);
		} else {
			rc = mask_chain_geometry(&scratch, rec, user, host);
			have_src = FALSE;	/* it is not that state of the image any more */
		}
		destroy_any_args(user);
		if (rc) {
			*err = g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) failed to apply"),
			                       rec->record_id, rec->op_id ? rec->op_id : "?");
			goto fail;
		}
	}
	return scratch;

fail:
	if (scratch) {
		nde_fits_free(scratch);
	}
	return NULL;
}

fits *nde_chain_replay(const nde_chain *chain, gchar **err) {
	g_return_val_if_fail(chain != NULL, NULL);
	g_return_val_if_fail(err != NULL, NULL);
	*err = NULL;
	if (!chain->replayable) {
		*err = g_strdup(_("chain is not replayable"));
		return NULL;
	}
	if (chain->is_mask)
		return nde_mask_chain_replay(chain, chain->records->len, err);
	/* Born of a merge: there is no baseline to start from, and none is
	 * wanted — the first member renders the inputs it was given. */
	nde_state *start = chain->from_composite ?
			NULL : nde_checkpoint_baseline_get(chain->item_id);
	if (!start && !chain->from_composite) {
		*err = g_strdup(_("failed to load the baseline checkpoint"));
		return NULL;
	}
	/* Verification path: the position does not affect a single pixel (it is a
	 * pure side output of the geometry hooks), so it is not armed and the
	 * caller gets the pixels alone. */
	if (start)
		start->has_pos = FALSE;
	return nde_state_release(nde_replay_apply_records(start, chain, 0,
	                                                  chain->records->len, err));
}

/* The state a chain's tail restarts from: the barrier checkpoint when there is
 * one, otherwise the baseline.  An item born of a composite has neither when
 * its tail begins at that composite — its origin IS the first member, so the
 * restart state is legitimately NULL and *err is left unset.  Callers must
 * therefore test @err, not the return value. */
nde_state *nde_replay_chain_restart_state(const nde_chain *chain, gchar **err) {
	if (chain->restart_ckpt_id > 0) {
		nde_state *s = nde_checkpoint_output_get(chain->restart_ckpt_id);
		if (!s)
			*err = g_strdup(_("failed to load the barrier checkpoint"));
		return s;
	}
	if (chain->from_composite && chain->tail_start == 0)
		return NULL;
	nde_state *s = nde_checkpoint_baseline_get(chain->item_id);
	if (!s)
		*err = g_strdup(_("failed to load the baseline checkpoint"));
	return s;
}

fits *nde_chain_replay_tail(const nde_chain *chain, gchar **err) {
	g_return_val_if_fail(chain != NULL, NULL);
	g_return_val_if_fail(err != NULL, NULL);
	*err = NULL;
	if (!chain->tail_replayable) {
		*err = g_strdup(_("the editable tail is not replayable"));
		return NULL;
	}
	nde_state *start = nde_replay_chain_restart_state(chain, err);
	if (!start && *err)
		return NULL;
	if (start)
		start->has_pos = FALSE;   /* verification path, as nde_chain_replay */
	return nde_state_release(nde_replay_apply_records(start, chain,
	                                                  chain->tail_start,
	                                                  chain->records->len, err));
}
