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
 * NDE chain building and replayability policy.
 *
 * An item's history is a list of records; its CHAIN is the subsequence of them
 * that describes its pixels, together with the verdict on whether that
 * subsequence can be replayed and where its editable tail starts.  Everything
 * here answers a question ABOUT records without running one: may this record
 * be re-run, may the user amend or delete it, what blocks the ones before it.
 * The engine that does re-run them is nde_replay.c.
 */

#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_op_class.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_script_consent.h"
#include "core/op_descriptor.h"
#include "core/processing.h"
#include "core/processing_thread.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_flis.h"

#include "yyjson.h"

static void add_reason(nde_chain *chain, const char *fmt, ...) G_GNUC_PRINTF(2, 3);
static void add_reason(nde_chain *chain, const char *fmt, ...) {
	va_list ap;
	va_start(ap, fmt);
	g_ptr_array_add(chain->reasons, g_strdup_vprintf(fmt, ap));
	va_end(ap);
	/* Every reason is added while the build stands at the blocked position:
	 * records->len is the index the offending member would have (or has not
	 * yet) taken, so everything before it is still clean. */
	if (chain->records->len < chain->first_block)
		chain->first_block = chain->records->len;
}

/* ---- Tier-C: replayable Python scripts (nde-phase5) -------------------- */

/* Gate + validity check for re-running a Tier-C record's script.  Returns the
 * first reason the re-run is not possible (heap string), or NULL when it is.
 * The sha256 comparison is no protection, because path and checksum both come
 * from the file: it only tells that the script is still the recorded one.  What
 * lets a script run is the user's agreement (nde_script_consent.h).
 * A failing gate is NOT a hard blocker — Tier-C records are always
 * output-checkpointed, so the chain build degrades them to a barrier with a
 * restart point (stale, but editable around).
 * TODO(securescripts): once the script sandbox lands, route the re-run through
 * it and drop the headless refusal in favour of sandbox policy. */
gchar *nde_tier_c_refusal(const nde_record *rec, gboolean to_run, gchar **sha256) {
	if (rec->mask_active)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) ran with an active mask — mask replay is not supported yet"),
		                       rec->record_id, rec->op_id);
	GHashTable *kv = rec->params ? nde_kv_parse(rec->params) : NULL;
	if (!kv)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT ": script re-run recipe failed to parse"),
		                       rec->record_id);
	const gchar *script = g_hash_table_lookup(kv, "script");
	const gchar *sha = g_hash_table_lookup(kv, "sha256");
	gchar *reason = NULL;
	gboolean mask = FALSE, moves = FALSE;
	nde_kv_get_bool(kv, "mask", &mask);
	nde_kv_get_bool(kv, "moves", &moves);
	if (!script || !*script || !sha || !*sha) {
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": script re-run recipe is incomplete"),
		                         rec->record_id);
	} else if (mask) {
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the script %s changed the mask, which running it again would not rebuild"),
		                         rec->record_id, script);
	} else if (moves) {
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the script %s changed the position of the layer, for example with a crop, and running it again would move it once more"),
		                         rec->record_id, script);
	} else if (com.headless) {
		/* Fail closed: automatic script re-execution needs a consenting user
		 * (or, later, the securescripts sandbox) — refuse headless. */
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": script re-execution is disabled in headless mode: %s"),
		                         rec->record_id, script);
	} else if (!g_path_is_absolute(script)) {
		/* would mean another file in another working directory */
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": the script path is not absolute: %s"),
		                         rec->record_id, script);
	} else if (!g_file_test(script, G_FILE_TEST_IS_REGULAR)) {
		reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": script no longer exists: %s"),
		                         rec->record_id, script);
	} else {
		gchar *cur = nde_file_sha256(script, NULL);
		if (!cur || g_strcmp0(cur, sha) != 0)
			reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": script has changed since this step was recorded: %s"),
			                         rec->record_id, script);
		else if (to_run && !nde_script_consent_given(script, cur))
			reason = g_strdup_printf(_("record %" G_GINT64_FORMAT ": you have not agreed to run the script %s"),
			                         rec->record_id, script);
		if (!reason && sha256)
			*sha256 = cur;
		else
			g_free(cur);
	}
	g_hash_table_unref(kv);
	return reason;
}

/* TRUE when the record's params pin an external image file (Convention 1) —
 * a mask built from one needs no image input, because the hook loads it. */
static gboolean record_names_a_file(const nde_record *rec) {
	if (!rec->params)
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	const char *path = nde_kv_get_str(kv, "operand_path");
	gboolean has = path && *path;
	g_hash_table_unref(kv);
	return has;
}

gboolean nde_record_builds_a_mask(const nde_record *rec) {
	const op_descriptor *op = op_descriptor_by_id(rec->op_id);
	return op && op->mask_hook && (nde_record_input(rec, "image") || record_names_a_file(rec));
}

/* First reason @rec cannot be replayed (heap string, caller frees), or NULL
 * when it replays.  The chain build decides whether an invalid member is a
 * hard blocker (no output checkpoint) or a barrier restart point. */
static gchar *member_invalid_reason(const nde_record *rec) {
	if (nde_duplicate_source(rec))	/* in the chain of a mask */
		return NULL;
	if (rec->tier == NDE_TIER_C)
		return nde_tier_c_refusal(rec, processing_is_replay_conductor(), NULL);
	/* A composite node's params are read by nde_composite_state_parse rather
	 * than by a descriptor, and chain membership already required that to
	 * succeed (nde_composite_record_replayable). */
	if (nde_composite_is_op(rec->op_id))
		return NULL;
	if (rec->tier != NDE_TIER_A)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is opaque — not replayable"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
	/* A masked record used to be a barrier outright: the flag said a mask had
	 * been active but nothing said WHICH, so there was nothing to reproduce.
	 * A pin that resolves to a stored state gives the replay the mask back;
	 * only an unpinned or no-longer-stored one still freezes the chain.
	 * (Tier C keeps the blanket refusal above: a re-run script decides for
	 * itself what to do with a mask, so installing one proves nothing.) */
	if (rec->mask_active && !nde_mask_pin_resolvable(rec))
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) ran with a mask whose pixels were not kept — not replayable"),
		                       rec->record_id, rec->op_id);
	/* Several outputs, and no way to produce them.  An ordinary op's hook
	 * returns ONE image, so replaying a record that wrote two would reproduce
	 * one of them and claim to have reproduced the step.  Joint records are
	 * exempt because theirs is a solved case: the hook applies one
	 * participant's share per replay of that participant's chain, which is why
	 * a joint record can be a member of several chains at once.  Refuse the
	 * rest until the apply path can carry N results (nde-simplify-plan S5.7). */
	if (nde_record_output_count(rec) > 1 && !nde_joint_is_op(rec->op_id))
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) produces more than one image — replaying that is not supported yet"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
	const op_descriptor *op = op_descriptor_by_id(rec->op_id);
	if (!op)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT ": unknown operation '%s'"),
		                       rec->record_id, rec->op_id ? rec->op_id : "?");
	if (!op->deserialize)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) has no parameter deserializer"),
		                       rec->record_id, rec->op_id);
	if (rec->op_version > op->version)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) was written by a newer version (v%d > v%d)"),
		                       rec->record_id, rec->op_id, rec->op_version, op->version);
	gpointer user = op->deserialize(rec->params, rec->op_version);
	if (!user)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s): parameters failed to parse"),
		                       rec->record_id, rec->op_id);
	destroy_any_args(user);
	return NULL;
}

/* POLICY predicates — see nde_replay.h.  Liveness and trial-chain
 * replayability are the execute path's job, not these. */
gboolean nde_record_amendable(const nde_record *rec) {
	if (!rec || rec->tier != NDE_TIER_A)
		return FALSE;
	const nde_op_class *cls = nde_op_class_for(rec->op_id);
	switch (cls->family) {
	case NDE_OPC_COMPOSITING:
		/* Editable params, no descriptor: the registry validates them
		 * (nde_op_class_params_valid), and nothing else gates the edit. */
		return TRUE;
	case NDE_OPC_COMPOSITE:
		/* The same, but only while the node is replayable — amending the
		 * opacity of a merge nobody can re-run would change the log and not
		 * the image. */
		return nde_composite_record_replayable(rec);
	default:
		/* An op's params are editable exactly when they can be read back. */
		return cls->desc && cls->desc->deserialize;
	}
}

gboolean nde_record_deletable(const nde_record *rec) {
	if (!rec)
		return FALSE;
	if (rec->scope == NDE_SCOPE_DOCUMENT)
		return FALSE;
	/* a layer cannot have the values 0 to 255 */
	return !nde_record_widens_8bit(rec);
}

gboolean nde_record_widens_8bit(const nde_record *rec) {
	if (g_strcmp0(rec->op_id, "arith.precision"))
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gint64 from = 0;
	nde_kv_get_int(kv, "from", &from);
	g_hash_table_unref(kv);
	return from == 8;
}

gchar *nde_script_geometry_params(void) {
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "geometry", TRUE);
	return nde_kv_end(kv);
}

gboolean nde_record_is_script_geometry(const nde_record *rec) {
	if (g_strcmp0(rec->op_id, "python.script") || !rec->params)
		return FALSE;
	GHashTable *kv = nde_kv_parse(rec->params);
	gboolean geometry = FALSE;
	if (!nde_kv_get_bool(kv, "geometry", &geometry))
		nde_kv_get_bool(kv, "moves", &geometry);
	g_hash_table_unref(kv);
	return geometry;
}

gboolean nde_record_is_geometry_of(const nde_record *rec, gint item_id) {
	if (!(nde_op_class_for(rec->op_id)->traits & NDE_OPT_GEOMETRIC))
		return FALSE;
	if (rec->scope == NDE_SCOPE_CANVAS && !is_current_image_flis())
		return item_id == NDE_ITEM_IMAGE;
	return (rec->scope == NDE_SCOPE_CANVAS || rec->scope == NDE_SCOPE_LAYER) &&
	       nde_record_writes_item(rec, item_id);
}

gint nde_mask_host(const GPtrArray *log, gint mask_item) {
	if (mask_item == NDE_ITEM_PLAIN_MASK)
		return NDE_ITEM_IMAGE;
	flis_layer_t *owner = NULL;
	if (mask_item > 0 && flis_item_lookup(mask_item, &owner) != FLIS_ITEM_NONE && owner)
		return owner->item_id;
	/* The mask is no longer there: who used it knows */
	gint source = 0;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (nde_duplicate_source(rec)) {	/* names the masks of its source */
			if (nde_duplicate_mask_source(rec, mask_item))
				return rec->target_item_id;
			continue;
		}
		if (rec->target_item_id == mask_item) {
			const nde_pin *image = nde_record_input(rec, "image");
			if (image && !source)
				source = image->item_id;
			continue;
		}
		if (!nde_record_input_by_item(rec, mask_item))
			continue;
		if (!nde_composite_is_op(rec->op_id))
			return rec->target_item_id;
		gint host = 0;
		nde_composite_state *st = nde_composite_state_parse(rec->params);
		for (guint k = 0; st && k < st->inputs->len; k++) {
			const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, k);
			if (in->mask_item_id == mask_item || in->pmask_item_id == mask_item)
				host = in->item_id;
		}
		nde_composite_state_free(st);
		if (host)
			return host;
	}
	return source;
}

/* Is it known where on the canvas the item of @chain was before its first step? */
static gboolean starts_at_place(const nde_chain *chain) {
	/* a merge puts its result at the origin */
	if (chain->records->len &&
			nde_composite_is_op(((const nde_record *)g_ptr_array_index(chain->records, 0))->op_id))
		return TRUE;
	return nde_checkpoint_baseline_has_position(chain->item_id);
}

gboolean nde_item_starts_at_place(gint item_id) {
	/* a baseline from before the first step is only kept if nothing changes until then */
	if (nde_checkpoint_baseline_has_position(item_id))
		return nde_item_has_pixel_history(item_id);
	GPtrArray *live = nde_history_snapshot(NULL);
	gboolean merged = FALSE;
	for (guint i = 0; !merged && live && i < live->len; i++) {
		const nde_record *rec = g_ptr_array_index(live, i);
		merged = rec->target_item_id == item_id && nde_composite_record_replayable(rec);
	}
	if (live)
		g_ptr_array_unref(live);
	return merged;
}

/* @exclude_record_id != 0 builds the TRIAL chain for a pending delete: the
 * excluded record is neither a member nor a blocker — a delete never needs
 * to replay the deleted step, only the survivors (so deleting the single
 * opaque record in a chain regains editability of everything around it). */
nde_chain *nde_chain_build_excluding(gint item_id, gint64 exclude_record_id) {
	nde_chain *chain = g_new0(nde_chain, 1);
	chain->item_id = item_id;
	chain->records = g_ptr_array_new();
	chain->reasons = g_ptr_array_new_with_free_func(g_free);
	chain->snapshot = nde_history_snapshot(NULL);
	chain->member_flags = g_array_new(FALSE, TRUE, sizeof(guint8));
	chain->first_block = G_MAXUINT;
	gboolean is_flis = is_current_image_flis();
	/* Barrier tracking (phase 4): tail_possible follows the LAST freeze
	 * cause in document order — TRUE when it left a restart point. */
	gboolean tail_possible = TRUE;
	/* A geometry step of the image transforms its masks too, so it is also a
	 * step of the mask, once there is one. */
	gboolean of_mask = FALSE;
	gint mask_host = 0;

	for (guint i = 0; chain->snapshot && i < chain->snapshot->len; i++) {
		nde_record *rec = g_ptr_array_index(chain->snapshot, i);
		gboolean member = FALSE;
		if (exclude_record_id && rec->record_id == exclude_record_id) {
			/* A DELETED geometry step still has to be undone on the canvas,
			 * not merely skipped: the layer is currently sitting where that
			 * step put it, and dropping it must return the layer to the
			 * position the surviving members produce.  So the chain keeps
			 * carrying geometry even though the step itself is gone —
			 * without this the pixels revert and the offset does not, and
			 * the layer ends up correct-but-misplaced. */
			gboolean geometric = nde_op_class_for(rec->op_id)->traits &
			                     NDE_OPT_GEOMETRIC;
			gboolean mine = nde_record_writes_item(rec, item_id);
			/* Scope CANVAS as well as geometric: a geometry step recorded
			 * on a plain image before the promote is a pixel step of the
			 * layer (nde_history_rebind_item) and never moved it. */
			if (mine && is_flis && ((geometric &&
			    (rec->scope == NDE_SCOPE_CANVAS || nde_joint_is_geometric_op(rec->op_id))) ||
			    nde_record_is_script_geometry(rec)) && starts_at_place(chain))
				chain->has_geometry = TRUE;
			continue;
		}
		/* Compositing-state records are inputs to the compositor, not pixel
		 * operations: neither chain members nor blockers (nde_compositing.h). */
		if (nde_compositing_is_op(rec->op_id))
			continue;
		switch (rec->scope) {
		case NDE_SCOPE_LAYER:
			/* Membership is "this record writes that item".  Usually that
			 * is its target and nothing else; a JOINT record (nde_joint.h)
			 * targets its anchor participant but writes every one of them,
			 * so it is a member of each of their chains — one record at one
			 * log position, shared. */
			member = nde_record_writes_item(rec, item_id);
			if (of_mask && !member) {
				member = mask_host && nde_record_is_geometry_of(rec, mask_host);
				break;
			}
			/* Registration is a joint op that MOVES its participants as well
			 * as warping them.  It is scope LAYER (its target is an anchor
			 * participant, not the canvas), so the NDE_SCOPE_CANVAS branch
			 * below never sees it — but the replay still has to thread the
			 * layer position through it, and that needs a recorded starting
			 * position exactly as an ordinary geometry step does. */
			if (member && nde_joint_is_geometric_op(rec->op_id) && is_flis) {
				if (starts_at_place(chain)) {
					chain->has_geometry = TRUE;
				} else {
					member = FALSE;
					add_reason(chain, _("record %" G_GINT64_FORMAT " (%s) moves this layer on the canvas, but no starting position was recorded — not replayable"),
					           rec->record_id, rec->op_id ? rec->op_id : "?");
				}
			}
			break;
		case NDE_SCOPE_CANVAS:
			if (!is_flis) {
				/* Plain image: the whole image is the "layer"; geometry
				 * records replay as ordinary pixel ops (no canvas).  They
				 * transform its mask as well, so they are also members of
				 * the mask's chain, once it exists
				 * (nde_mask_chain_replay). */
				member = item_id == NDE_ITEM_IMAGE || chain->records->len;
			} else if (of_mask) {
				member = mask_host && nde_record_is_geometry_of(rec, mask_host);
			} else if (rec->target_item_id == item_id) {
				/* Geometry on a layer moves it on the canvas as well as
				 * changing its pixels, and each move is relative to where
				 * the layer already was.  So the replay has to start from a
				 * known position: with one recorded against the baseline
				 * this is an ordinary member, without one there is nothing
				 * to anchor to (graph step 5). */
				if (starts_at_place(chain)) {
					member = TRUE;
					chain->has_geometry = TRUE;
				} else {
					add_reason(chain, _("record %" G_GINT64_FORMAT " (%s) moves this layer on the canvas, but no starting position was recorded — not replayable"),
					           rec->record_id, rec->op_id ? rec->op_id : "?");
				}
			}
			/* Canvas records targeting other layers (or the canvas itself,
			 * target -1) move positions, not this item's pixels: ignore. */
			break;
		case NDE_SCOPE_DOCUMENT: {
			const nde_op_class *cls = nde_op_class_for(rec->op_id);
			gboolean destructive = cls->traits & NDE_OPT_DESTRUCTIVE;
			if (nde_duplicate_mask_source(rec, item_id)) {
				/* a mask that begins as a copy of another one */
				member = TRUE;
			} else if (destructive && rec->target_item_id == item_id) {
				if (nde_composite_record_replayable(rec)) {
					/* A composite node (graph step 7): its inputs are
					 * pinned and its per-input state recorded, so the
					 * merge re-runs like any other member and the steps
					 * before it stay editable. */
					member = TRUE;
					chain->has_composite = TRUE;
					break;
				}
				/* Recorded before step 7, or with an input this build
				 * cannot rebuild (a masked overlay): the item's pixels
				 * were replaced by a composite and nothing here can
				 * reproduce it. */
				add_reason(chain, _("record %" G_GINT64_FORMAT " (%s) replaced this layer's pixels with a composite — not replayable"),
				           rec->record_id, rec->op_id);
				chain->tail_start = chain->records->len;
				tail_possible = FALSE;
			} else if (!(cls->traits & NDE_OPT_CHAIN_IGNORE) && !destructive) {
				/* FAIL CLOSED: a DOCUMENT-scope record that is not known to
				 * be ignorable mutated pixels document-wide (icc.convert via
				 * the layer worker today; unknown ops from newer builds
				 * tomorrow — NDE_OPC_UNKNOWN carries no traits precisely so
				 * that it lands here).  Every layer's chain spans it, so no
				 * layer chain with records on both sides can replay without
				 * it.
				 *
				 * !destructive is not redundant: a merge or flatten targeting
				 * ANOTHER item falls through to here, and it consumed someone
				 * else's pixels, not ours. */
				add_reason(chain, _("record %" G_GINT64_FORMAT " (%s) applies to the whole document — not replayable"),
				           rec->record_id, rec->op_id ? rec->op_id : "?");
				chain->tail_start = chain->records->len;
				tail_possible = FALSE;
			}
			/* Known structural records not targeting this item: layer.add
			 * is embodied in the baseline; the rest don't touch this
			 * item's pixels — ignore. */
			break;
		}
		default:
			break;
		}
		if (member) {
			gchar *invalid = member_invalid_reason(rec);
			guint8 flags = 0;
			if (invalid) {
				flags = NDE_CHAIN_MEMBER_BARRIER;
				if (nde_checkpoint_output_exists(rec->record_id)) {
					/* Barrier WITH a restart point: everything after it
					 * stays editable — informational, not a blocker. */
					g_free(invalid);
					tail_possible = TRUE;
					chain->restart_ckpt_id = rec->record_id;
				} else {
					/* Checkpoint-less barrier (pre-phase-4 capture): hard
					 * blocker for itself and everything after it. */
					g_ptr_array_add(chain->reasons, invalid);
					if (chain->records->len < chain->first_block)
						chain->first_block = chain->records->len;
					tail_possible = FALSE;
				}
			}
			g_ptr_array_add(chain->records, rec);
			g_array_append_val(chain->member_flags, flags);
			if (chain->records->len == 1 && is_flis) {
				const op_descriptor *op = op_descriptor_by_id(rec->op_id);
				of_mask = (op && op->mask_hook) || nde_duplicate_source(rec);
				if (of_mask)
					mask_host = nde_mask_host(chain->snapshot, item_id);
			}
			if (flags)
				chain->tail_start = chain->records->len;
		}
	}

	/* A MASK item's chain is recognised by its ops, not by its id: a mask op
	 * is one with a mask_hook.  It has no baseline of its own — a mask is
	 * DERIVED, and its chain starts at the image its first member read
	 * (that record's "image" pin) or at the file that member names. */
	if (chain->records->len) {
		const nde_record *first = g_ptr_array_index(chain->records, 0);
		const op_descriptor *fop = op_descriptor_by_id(first->op_id);
		chain->is_mask = (fop && fop->mask_hook) || nde_duplicate_source(first);
		/* An item whose first record is the composite that produced it was
		 * born of a merge or a flatten.  Like a mask, it has no baseline of
		 * its own — its origin is the composite's inputs. */
		chain->from_composite = nde_composite_is_op(first->op_id);
	}
	if (chain->is_mask) {
		const nde_record *first = g_ptr_array_index(chain->records, 0);
		if (!nde_record_input(first, "image") && !record_names_a_file(first) && !nde_duplicate_source(first)) {
			add_reason(chain, _("record %" G_GINT64_FORMAT " (%s) does not say what this mask was built from — not replayable"),
			           first->record_id, first->op_id ? first->op_id : "?");
			chain->first_block = 0;   /* the origin itself: no prefix survives */
		}
	} else if (chain->records->len && !chain->from_composite &&
	           !nde_checkpoint_baseline_exists(item_id)) {
		add_reason(chain, _("no baseline checkpoint — the file predates baselines, or the history began before this build"));
	}

	/* Full-chain verdict: no freeze cause anywhere and the baseline exists. */
	chain->replayable = (chain->reasons->len == 0) && chain->tail_start == 0;
	/* Tail verdict: with no freeze cause the tail IS the whole chain; with
	 * one, the last freeze cause must have left a restart checkpoint (the
	 * tail members themselves are valid by construction — an invalid member
	 * always moves tail_start past itself). */
	if (chain->tail_start == 0)
		chain->tail_replayable = chain->replayable;
	else
		chain->tail_replayable = tail_possible;
	return chain;
}

nde_chain *nde_chain_build(gint item_id) {
	return nde_chain_build_excluding(item_id, 0);
}

/* Would @rec be considered for @item_id's chain, before any question of
 * whether it can be replayed?  The membership switch of
 * nde_chain_build_excluding() with its validity gates removed, so it errs
 * towards TRUE: a geometry step on a layer with no recorded starting position
 * is "history" here although the chain build refuses it membership, and a
 * merge that cannot be re-run is "history" although the build only adds a
 * reason for it.  Both are pixel changes the current pixels already contain.
 *
 * Deliberately NOT history: compositing state (a tinted layer still shows its
 * original pixels), structural and other CHAIN_IGNORE records, and
 * document-wide records that only add a freeze reason (they make the chain
 * unreplayable whatever its baseline is, so they cannot cause a wrong
 * replay). */
gboolean nde_record_is_pixel_step_of(const nde_record *rec, gint item_id,
                                        gboolean is_flis) {
	if (nde_compositing_is_op(rec->op_id))
		return FALSE;
	switch (rec->scope) {
	case NDE_SCOPE_LAYER:
		return nde_record_writes_item(rec, item_id);
	case NDE_SCOPE_CANVAS:
		/* On a plain image a geometry step belongs to the image, not to its
		 * mask: the mask item's history is its own mask ops. */
		return (!is_flis && item_id == NDE_ITEM_IMAGE) ||
		       rec->target_item_id == item_id;
	case NDE_SCOPE_DOCUMENT: {
		const nde_op_class *cls = nde_op_class_for(rec->op_id);
		return (cls->traits & NDE_OPT_DESTRUCTIVE) &&
		       rec->target_item_id == item_id;
	}
	default:
		return FALSE;
	}
}

gint64 nde_chain_invalidation_floor(const nde_chain *chain, guint from_idx, gint64 also) {
	gint64 floor = also;
	for (guint i = from_idx; chain && i < chain->records->len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		if (floor == 0 || rec->record_id < floor)
			floor = rec->record_id;
	}
	return floor;
}

struct item { gint id; gboolean is_flis; };

static gboolean is_pixel_step(const nde_record *rec, gpointer data) {
	const struct item *item = data;
	return nde_record_is_pixel_step_of(rec, item->id, item->is_flis);
}

gboolean nde_item_has_pixel_history(gint item_id) {
	/* Asked before each step.  The history leaf is the only lock taken: no
	 * checkpoint lookups, no descriptor parsing, no script hashing — which is
	 * why this is not nde_chain_build(item_id)->records->len. */
	struct item item = { item_id, is_current_image_flis() };
	return nde_history_has(is_pixel_step, &item);
}

gchar *nde_chain_lock_cause(const nde_chain *chain) {
	/* the freeze cause is the last member before the tail, if it is a member */
	const nde_record *cause = chain->tail_start ?
			g_ptr_array_index(chain->records, chain->tail_start - 1) : NULL;
	gchar *later = cause ? member_invalid_reason(cause) : NULL;
	if (!later)
		return chain->reasons->len ? g_strdup(g_ptr_array_index(chain->reasons, 0)) : NULL;
	if (cause->tier != NDE_TIER_B)
		return later;
	g_free(later);
	return g_strdup_printf(_("record %" G_GINT64_FORMAT " (%s) is opaque — not replayable"), cause->record_id,
	                       cause->summary ? cause->summary : cause->op_id ? cause->op_id : "?");
}

gchar *nde_chain_lock_reason(const nde_chain *chain, guint idx) {
	const nde_record *rec = g_ptr_array_index(chain->records, idx);
	const nde_record *cause = g_ptr_array_index(chain->records, chain->tail_start - 1);
	gchar *why = cause == rec ? member_invalid_reason(rec) : NULL;
	if (why)
		return why;
	gchar *later = nde_chain_lock_cause(chain);
	if (!later)
		return g_strdup_printf(_("record %" G_GINT64_FORMAT " is locked by a later opaque step"), rec->record_id);
	why = g_strdup_printf(cause->tier == NDE_TIER_B ?
		_("record %" G_GINT64_FORMAT " is locked by a later opaque step: %s") :
		_("record %" G_GINT64_FORMAT " is locked by a later step: %s"), rec->record_id, later);
	g_free(later);
	return why;
}

void nde_chain_free(nde_chain *chain) {
	if (!chain)
		return;
	g_ptr_array_unref(chain->records);
	if (chain->snapshot)
		g_ptr_array_unref(chain->snapshot);
	g_ptr_array_unref(chain->reasons);
	g_array_unref(chain->member_flags);
	g_free(chain);
}
