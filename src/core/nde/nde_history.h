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
#ifndef _NDE_HISTORY_H_
#define _NDE_HISTORY_H_

/**
 * \file nde_history.h
 * \brief Nondestructive-editing operation log (provenance phase).
 *
 * The current document (com.uniq) carries an ordered log of the operations
 * that produced its pixels.  Records are captured from generic_image_worker and
 * structural FLIS commands, persisted in FLIS files (FLIS_HIST table), displayed,
 * and replayed when a step is edited (nde_replay.h).
 *
 * Threading: the canonical log is guarded by an internal GMutex that is a
 * strict LEAF in the lock order — no other lock is acquired and no blocking
 * call is made while it is held.  All public
 * functions may be called from any thread.  Callers prepare strings BEFORE
 * calling so the critical sections stay a few pointer operations long.
 *
 * Records ≤ live_count reflect the current pixel state; records beyond it
 * were undone (Ctrl-Z) and are dropped ("truncated dead") when a new
 * operation is appended, mirroring the redo-stack discard semantics.
 * Saving persists only the live prefix so a file's history always matches
 * its pixels.
 */

#include <glib.h>

#include "core/nde/nde_state.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The image type is `fits` (typedef of `struct ffit` in siril.h); forward-
 * declare the tag so this header stays light (includers pull in siril.h). */
struct ffit;
typedef struct ffit fits;

/* Item-id sentinels for the two things that are not FLIS items but still need
 * naming in the log.  Real ids are positive and come from next_item_id; masks
 * owned by a layer get theirs from flis_layer_lmask_id/pmask_id. */
#define NDE_ITEM_IMAGE      (-1)  /* the plain single image (no layer stack) */
#define NDE_ITEM_PLAIN_MASK (-2)  /* that image's processing mask.  Rebound onto
                                   * the base layer's mask id by promote, the
                                   * same way NDE_ITEM_IMAGE is rebound onto the
                                   * base layer. */

typedef enum {
	NDE_SCOPE_LAYER    = 0,  /* affects the target layer's pixels only */
	NDE_SCOPE_CANVAS   = 1,  /* changes canvas/layer geometry (crop, resample...) */
	NDE_SCOPE_DOCUMENT = 2,  /* structural: add/remove/reorder layer, flatten... */
} nde_scope;

typedef enum {
	NDE_TIER_A = 0,  /* replayable: op has serialize/deserialize */
	NDE_TIER_B = 1,  /* opaque: recorded for provenance, not replayable */
	NDE_TIER_C = 2,  /* replayable Python script: re-run with the recorded
	                  * args (params carry script/sha256/args) if the user
	                  * agrees.  Always checkpointed: when it cannot be re-run
	                  * it is a barrier like Tier B. */
} nde_tier;

/* An EDGE of a record.  A record has always named its one
 * output — target_item_id — and nothing else; that implicit model says "this
 * record depends on the previous record of the same item, and on nothing
 * else", and every gap in the history is a case where that is false.  A pin
 * makes one of those dependencies explicit.
 *
 * One type serves both directions, so there is one codec, one free function
 * and one copy loop rather than two of each that have to be kept in step:
 *
 *   - as an INPUT pin, the coordinate is the snapstore's: item @item_id as it
 *     stood just after record @record_id.  Record ids are stable across
 *     reorder and never reused, so a pin survives everything except deleting
 *     what it points at.
 *   - as an OUTPUT pin, @item_id is the item this record WRITES and
 *     @record_id is unused (0) — the state it names is the one this very
 *     record produces, so there is nothing to point at.
 *
 * The image that a pixel op changes is implicit and never pinned — it is the
 * chain itself.  Roles name the EXTRA inputs:
 *   "mask"               the mask the op ran with
 *   "image"              of a mask op: the image the mask was made from
 *   "base", "overlay"    the two layers of a merge-down
 *   "in0", "in1"...      the layers of a flatten or a joint record
 *   "mask0"..., "maskp0"...  layer and processing masks of those layers
 *   "source", "source_lmask", "source_pmask"  of a linked duplicate */
typedef struct nde_pin {
	gchar  *role;      /* owned */
	gint    item_id;   /* the item at the far end of this edge */
	gint64  record_id; /* input: its state after this record, 0 = its baseline.
	                    * output: unused. */
	/* Of the pin of a mask (roles "mask", "mask0", ...) only.  The place above
	 * does not say which content the mask had there: a geometry step of its
	 * image transforms it and a script can replace it without a step of its
	 * own.  @state names the content, see nde_mask_state_store(). */
	guint64 state;     /* 0: written by a version that did not know it */
	gint    origin;    /* nde_mask_origin */
	gboolean unsure;   /* the stored mask may be that of a later step */
} nde_pin;

/* Whether the steps of the history give the content of a mask */
typedef enum {
	NDE_MASK_NOT_CHECKED,
	NDE_MASK_DERIVED,    /* they do: it can be made again */
	NDE_MASK_GIVEN,      /* they do not: the stored one is all there is */
} nde_mask_origin;

nde_pin *nde_pin_new(const char *role, gint item_id, gint64 record_id);
void     nde_pin_free(nde_pin *pin);

typedef struct nde_record {
	gint64    record_id;      /* monotonic per document, never reused; 0 = unassigned */
	gchar    *op_id;          /* owned copy — survives unknown ops on reload */
	gint      op_version;
	gint      target_item_id; /* layer item_id; -1 for canvas/document scope or plain image */
	gint      scope;          /* nde_scope */
	gchar    *params;         /* serialized key=value blob (NULL for Tier B) */
	gchar    *summary;        /* human label (log_hook SUMMARY / description) */
	gchar    *cards;          /* the HISTORY cards of the step with all values, one in
	                           * each line; NULL: the summary says all */
	guint     cards_before;   /* how many cards of the image itself are older
	                           * (nde_image_cards_count()); G_MAXUINT: all */
	gchar    *timestamp;      /* ISO 8601 UTC, matching layer CREATED/MODIFIED style */
	gchar    *impl;           /* producing implementation, FLISIMPL-style string */
	gint      tier;           /* nde_tier */
	gboolean  mask_active;    /* a processing/layer mask was in effect at capture */
	gchar    *mask_ref;       /* dead: the pin list superseded it before it was
	                           * ever populated.  Still written (empty) to
	                           * FLIS_HIST so older builds find every column
	                           * they look up by name. */
	GPtrArray *inputs;        /* of nde_pin*, or NULL when the record
	                           * consumes only its chain's implicit image */
	GPtrArray *outputs;       /* of nde_pin*, or NULL/empty when the record
	                           * writes target_item_id and nothing else */
	/* Of an undone record: which undo took it back, and its place before */
	guint     taken;
	guint     taken_from;
} nde_record;

/* Attach an input edge.  @role and the ids are copied; the record owns the
 * pin.  Adding the same role twice replaces the earlier pin — a record has at
 * most one input per role. */
void nde_record_add_input(nde_record *rec, const char *role,
                          gint item_id, gint64 record_id);

/** Does @rec build a mask, rather than change one that is there? */
gboolean nde_record_builds_a_mask(const nde_record *rec);
/** @rec runs without a mask from now on. */
void nde_record_drop_mask(nde_record *rec);
/** Remove its pin with this role, if it has one. */
void nde_record_drop_input(nde_record *rec, const char *role);

/** The pin for @role, or NULL.  Borrowed — valid while @rec is. */
const nde_pin *nde_record_input(const nde_record *rec, const char *role);

/** The pin naming @item_id as its source, or NULL.  A composite matches its
 *  pins to its recorded inputs this way: roles are labels for the graph view,
 *  and an item appears at most once among a record's inputs. */
const nde_pin *nde_record_input_by_item(const nde_record *rec, gint item_id);

/* ---- output edges --------------------------------------------------------
 *
 * WHICH ITEMS A RECORD WRITES.  Every record writes target_item_id; most write
 * nothing else, and for them @outputs stays empty and costs nothing.  A record
 * that writes several — a joint calibration adjusting all its participants,
 * later a star-removal step producing a starless image and a star mask — lists
 * them here.
 *
 * "One record, N written items" already existed before this list did, encoded
 * as indexed keys inside a joint record's params and decoded by parsing that
 * blob once per membership test, once per chain build.  A second family
 * arriving would have been a second private encoding of the same idea.  It is
 * a property of the record now, and asking is an array scan.
 *
 * Output 0 is ALWAYS target_item_id.  That is what keeps the TARGET column,
 * the graph's node placement and every reader written before this list still
 * pointing at the right item; nde_record_add_output() maintains it for you.
 * An item appears at most once.
 */

/** The role of output 0 when the caller did not name it. */
#define NDE_OUT_ROLE_PRIMARY "out"

/**
 * Declare that @rec also writes @item_id, under the label @role.  Seeds
 * output 0 from target_item_id on the first call so the invariant above holds
 * however the caller orders its outputs; naming an item already listed just
 * relabels it.
 */
void nde_record_add_output(nde_record *rec, const char *role, gint item_id);

/** Does @rec write @item_id?  The chain-membership question. */
gboolean nde_record_writes_item(const nde_record *rec, gint item_id);

/** How many items @rec writes; 1 when it never said, which means its target. */
guint nde_record_output_count(const nde_record *rec);

/** Output pin @i, or NULL when @rec has no explicit list — in which case its
 *  one output is target_item_id and there is no pin to describe it. */
const nde_pin *nde_record_output(const nde_record *rec, guint i);

/**
 * Stop @record_id from consuming the layer mask @mask_item_id: clears the flag
 * in its params and drops the pin.  Returns the number of records changed (0
 * or 1) — nothing happens if that record does not use that mask.
 *
 * Deliberately not reachable through nde_history_amend: this is not a change a
 * user makes to a step, it is the consequence of deleting the step that BUILT
 * the mask.  Leaving the pin behind would leave a phantom edge to an item with
 * no history and a record that says it used a mask nobody can produce.
 */
guint nde_history_drop_mask_input(gint64 record_id, gint mask_item_id);

/** The merge @record_id has the layer @item_id at another place now, also because of
 *  another step (nde_composite_params_place()). */
void nde_history_place_input(gint64 record_id, gint item_id, gint x, gint y);

/** Remove the pins of @record_id on what it was made from, or only the one with this
 *  @role: its parameters stay (nde_duplicate.h). */
void nde_history_drop_inputs(gint64 record_id, const char *role);

/** Is there a linked duplicate? */
gboolean nde_history_has_links(void);

/* ---- pin list codec ------------------------------------------------------
 * Encoded with the ordinary kv codec so the escaping rules are shared:
 * "n=2;role0=mask;item0=3;rec0=7;role1=base;item1=1;rec1=0".
 *
 * ONE codec, for both the input and the output list.  An output list spends
 * three bytes a pin on a "rec0=0" it does not use; that is the price of not
 * having a second near-identical codec to keep in step with this one, and it
 * is the right way round.                                                   */

/** Serialize @pins; NULL for a NULL/empty list (nothing to persist). */
gchar *nde_pins_serialize(GPtrArray *pins);

/** Parse a blob back into a GPtrArray of nde_pin* with a free func, or
 *  NULL when the blob is empty or names no complete pin. */
GPtrArray *nde_pins_parse(const char *blob);

/** Human-readable one-liner for the History and flis_history:
 *  "mask@3:7, base@1:baseline".  NULL when there are no pins. */
gchar *nde_pins_to_string(GPtrArray *pins);

/**
 * From now on the calling thread, and only it, sees @log in place of the history:
 * nde_history_snapshot() returns copies of it, so everything that replays and
 * resolves works as if it were the history.  An edit calculates with the history
 * that it is going to make this way (nde_trial.h).  NULL ends it; @log stays the
 * caller's.
 */
void nde_history_overlay(GPtrArray *log);
gboolean nde_history_is_overlaid(void);

gboolean nde_pin_is_mask(const nde_pin *pin);

/** Is it the processing mask of a merged layer (nde_composite.h)?  It is only kept
 *  for undoing the merge, the result does not depend on it. */
#define NDE_ROLE_KEPT_MASK "maskp"
gboolean nde_pin_is_kept_mask(const nde_pin *pin);

/** Give the mask pins of @to the values of those of @from, a copy of it. */
void nde_record_copy_mask_pins(const nde_record *from, nde_record *to);

/** The same for the records of the history that @records are copies of. */
void nde_history_set_mask_pins(const GPtrArray *records);

/** Copies of the pins that name a stored mask (nde_mask_state_store), also those
 *  of undone records. */
GPtrArray *nde_history_mask_pins(void);

/**
 * Record id of the last LIVE record that WRITES @item_id — one targeting it,
 * or one listing it among its outputs, which is how a joint record counts as
 * its participants' latest state (nde_joint.h) — or 0 when the item has no
 * history yet.  This is the "as it stood now" end of a fresh pin.
 */
gint64 nde_history_last_record_for_item(gint item_id);

/** Whether this record is there and not undone. */
gboolean nde_history_is_live(gint64 record_id);

/**
 * The coordinates of every stored mask state some record still reads: each
 * mask-role pin ("mask", composite "mask0", "mask1"…) in the log.  Fills
 * @record_ids (heap gint64 keys, table must own+free them) with the
 * record_id != 0 coordinates, and @baseline_items (direct gint keys) with
 * the record_id == 0 sources.  Either table may be NULL.  These are the
 * states retention must not evict: a mask survives being cleared only through
 * them, and losing one turns every step that used it into a permanent
 * barrier.
 */
void nde_history_mask_pin_coords(GHashTable *record_ids, GHashTable *baseline_items);

/** TRUE when any record in the log (live or undone) pins @item_id as an
 *  input.  "Has this mask ever been used?" is exactly this question. */
gboolean nde_history_item_is_pinned(gint item_id);

/** The same for one state of @item_id, that after the step @record_id. */
gboolean nde_history_step_is_pinned(gint item_id, gint64 record_id);

/** Does a step of another image, also an undone one, need what the history has of the
 *  layer @item_id, with the masks @lmask and @pmask (0: none): layers matched or aligned
 *  with it, or a mask made from it? */
gboolean nde_history_needs_layer(gint item_id, gint lmask, gint pmask);

/**
 * Remove every record targeting @item_id from the log outright — live and
 * dead — and release their output checkpoints and pool states.  Returns the
 * number of records removed.
 *
 * NOT a history edit: there is no replay and no validation, so this is only
 * sound for an item whose records influenced no other pixels — a mask that
 * was cleared without ever having masked anything.  A used mask must keep its
 * records (and its pinned states) so its consumers stay replayable.
 */
guint nde_history_forget_item(gint item_id);

typedef struct nde_history {
	GPtrArray *records;      /* of nde_record*, position == order */
	guint      live_count;   /* records[0..live_count-1] reflect current pixels */
	gint64     next_record_id;
	gboolean   stale;        /* load-time pixel hash mismatch */

	/* Edit-at insertion point.  While ins_before is non-zero
	 * new qualifying records are INSERTED before that record instead of
	 * appended; see nde_history_insert_point_set(). */
	gint64     ins_before;    /* anchor record id; 0 = ordinary append mode */
	gint       ins_item;      /* item whose chain the insertion belongs to */
	gboolean   ins_disturbed; /* something ran that invalidates the forward replay */
	GArray    *ins_ids;       /* gint64: inserted record ids, in log order */
	GPtrArray *ins_stash;     /* undone inserted records, LIFO (owns them) */
} nde_history;

/* ---- record lifecycle -------------------------------------------------- */

nde_record *nde_record_new(void);
nde_record *nde_record_copy(const nde_record *rec);
void        nde_record_free(nde_record *rec);

/* ---- canonical log (current document, com.uniq) ------------------------ */

/**
 * Append @rec to the current document's log, creating the log lazily.
 * Takes ownership of @rec (also on failure).  Any dead tail beyond
 * live_count is dropped first.  Assigns and returns the record id;
 * returns 0 (record freed, nothing recorded) when no single image is
 * loaded (com.uniq == NULL).
 */
gint64 nde_history_append(nde_record *rec);

/**
 * Undo/redo coherence: called by undo_display_data() after a
 * successful restore of an undo entry tagged with @record_id.  on_undo moves
 * live_count back to just before that record; on_redo forward to include it.
 * Unknown ids are ignored with a debug log (the record may have been
 * truncated by an intervening append — the tagged entry dies with the redo
 * stack in that case, so this is defensive only).
 */
void nde_history_on_undo(gint64 record_id);
void nde_history_on_redo(gint64 record_id);

/* Whether undo also reverts what @rec did.  Called with the history's mutex. */
typedef gboolean (*nde_record_pred)(const nde_record *rec, gpointer data);

/* Whether @pred is true for a live record; without the copy of nde_history_snapshot() */
gboolean nde_history_has(nde_record_pred pred, gpointer data);

/* The id of the next record */
gint64 nde_history_next_id(void);

/**
 * Undo of an entry of the records @first to @last (0: it has none), saved when
 * the next record was going to be @next_id: these become undone, and of the
 * later ones, which have no entry of their own, those that @reverted tells.
 * The others stay live: a layer that was added meanwhile is still there.
 * Returns the number for nde_history_put_back(), which makes the same records
 * live again, at their places.
 */
guint nde_history_take_back(gint64 first, gint64 last, gint64 next_id,
                            nde_record_pred reverted, gpointer data);
void nde_history_put_back(guint taken);

/** The live records as they would be after these two, copied; NULL if they would
 *  be the same, or while steps are being inserted. */
GPtrArray *nde_history_as_taken_back(gint64 first, gint64 last, gint64 next_id,
                                     nde_record_pred reverted, gpointer data);
GPtrArray *nde_history_as_put_back(guint taken);

/**
 * Deep-copy the live prefix for saving or display: returns a GPtrArray of
 * nde_record* with a free-func set (g_ptr_array_unref releases everything).
 * NULL when there is no history or it is empty.  When @next_id_out is
 * non-NULL it receives next_record_id (persisted as FLISHSEQ).
 * No I/O and no other lock is taken while the internal mutex is held.
 */
GPtrArray *nde_history_snapshot(gint64 *next_id_out);

/**
 * Like nde_history_snapshot() but INCLUDING the dead tail (records undone
 * but not yet truncated), for display: the History panel dims records
 * beyond the live count.  When @live_count_out is non-NULL it receives the
 * live count.  The save path must keep using nde_history_snapshot() — only
 * the live prefix is ever persisted.  NULL when there are no records.
 */
GPtrArray *nde_history_snapshot_all(guint *live_count_out);

/** Live-record count of the current document's log (0 if none). */
guint nde_history_live_count(void);

/**
 * Monotonic log generation: bumped by every mutating entry point (append,
 * amend, delete, reorder, undo/redo, attach, drops, truncation), never reset.
 * Two equal values mean "the log has not changed in between" — the joint-
 * record factor cache (nde_joint.c) keys on this so one edit + its cascades
 * cost a single analysis.  Bumps are conservative: a failed edit may bump,
 * which only costs a spurious cache miss.
 */
guint64 nde_history_generation(void);

/**
 * Install @h as the current document's history, freeing any existing one.
 * Used by load_flis(); @h may be NULL (pure reset).  Ownership transfers.
 */
void nde_history_attach(nde_history *h);

/**
 * The highest item id @h mentions, as a target or through a pin — including
 * items the document no longer has: a merged-away layer, or an input a
 * composite consumed.  Seeding next_item_id from the LIVE layers alone lets a
 * consumed id be handed out again after a save and reload, and the new layer
 * then inherits a dead one's provenance.  Works on a detached history, since
 * load_flis() needs it before nde_history_attach().
 */
gint nde_history_max_item_id(const nde_history *h);

/** Free a detached history object (also used by free_image_data via attach(NULL)). */
void nde_history_free(nde_history *h);

/* ---- amend-and-replay log mutations --
 * These are the LOG-side commits: the pixel side must already have been
 * replayed and swapped in successfully (nde_amend_execute() owns the
 * ordering).  Both operate on LIVE Tier-A records only.  Callers must hold
 * the processing slot (replay_reserve_slot()) so capture/undo cannot interleave.                    */

/**
 * Replace @record_id's params with @new_params (validated by a deserialize
 * round-trip against the record's op), refresh its timestamp and impl, keep
 * its record_id, and truncate the dead tail (it described a pixel lineage
 * that no longer exists).  FALSE + heap message in @err on unknown/dead
 * record, Tier-B record, unknown op or unparsable params.
 * @serialized: @new_params come from the serializer of the operation, so they
 * have its present format and the record gets its present version.  Otherwise
 * they are the recorded text with other values, and the version stays.
 */
gboolean nde_history_amend(gint64 record_id, const gchar *new_params, gboolean serialized, gchar **err);

/**
 * Remove LIVE record @record_id from the log and truncate the dead tail.
 * Unlike amend this accepts Tier-B records — deleting an opaque step is
 * well-defined (its removal never requires replaying it) and is how a
 * chain regains editability around a one-off opaque operation.  Policy
 * checks beyond liveness (structural / compositing-state records) live in
 * nde_delete_execute, which is the only sanctioned caller path.
 */
gboolean nde_history_delete(gint64 record_id, gchar **err);

/**
 * Move LIVE record @record_id to sit immediately before LIVE record
 * @before_id (@before_id == 0 ⇒ move to the end of the live prefix), then
 * truncate the dead tail.  Positions are global log positions; pixel-
 * safety (chain membership, freeze rules) is nde_reorder_execute's job —
 * this is the log-side commit only.  Record ids and timestamps are
 * unchanged (ids are therefore no longer monotonic in log order after a
 * reorder — position, not id, is the order).
 */
gboolean nde_history_reorder(gint64 record_id, gint64 before_id, gchar **err);

/* ---- edit-at insertion point -----------------------------
 * "Edit at K" installs the state just before record K into the image and
 * lets the user run ordinary operations there.  The log side of that is an
 * armed insertion point: while it is armed nde_history_append() inserts
 * before K rather than appending, so the new steps land in the middle of
 * the lineage.  nde_replay.c owns the pixel side (nde_edit_at_*).
 *
 * A record QUALIFIES for insertion when it would be a member of the item's
 * replay chain: LAYER-scope targeting the item, plus CANVAS-scope geometry
 * on a plain image (where the image is the layer).  Records for other
 * layers, and non-destructive structural records, are appended normally —
 * they are not part of this lineage and their position relative to K is
 * immaterial.
 *
 * A third class exists because the pixel side restores the true image before
 * replaying forward: a record that changed the target's pixels but did not
 * qualify would have that change silently reverted, leaving the log
 * describing something the image no longer shows.  Those (canvas geometry on
 * a LAYERED document, document.flatten, layer.merge_down) raise the
 * "disturbed" flag and the insertion is abandoned instead.  They are refused
 * before they run wherever possible (nde_edit_at_refuses_op) — the flag is
 * the backstop, not the mechanism.
 *
 * The dead tail is truncated when the point is armed, not when a record is
 * inserted: entering the mode flushes undo, so a redo lineage beyond the
 * live prefix is unreachable from that moment on.  While armed, undo and
 * redo of the INSERTED records are tracked locally (ins_stash) so live_count
 * keeps meaning "the whole log", and undo/redo of anything else is ignored.
 */

/** Arm the point before live record @before_id for item @item_id.  FALSE +
 *  heap @err when @before_id is not a live record. */
gboolean nde_history_insert_point_set(gint64 before_id, gint item_id, gchar **err);

/** Anchor record id, or 0 when no insertion point is armed. */
gint64   nde_history_insert_point(void);

/** TRUE while an insertion point is armed; *item_out gets the item whose
 *  chain it belongs to (may be -1: the plain image).  The Layers panel uses
 *  it to refuse removing the very layer an insertion is armed on. */
gboolean nde_history_insert_point_target(gint *item_out);

/** TRUE when an operation ran that invalidates a forward replay past the
 *  anchor.  Read it BEFORE nde_history_insert_point_clear(). */
gboolean nde_history_insert_point_disturbed(void);

/** Disarm, discard the undo stash (and those records' checkpoints), and
 *  return the ids inserted so far in log order.  Never NULL; the caller
 *  g_array_unref()s.  The inserted records themselves stay in the log —
 *  nde_history_drop_records() is how an abandoned insertion undoes them. */
GArray  *nde_history_insert_point_clear(void);

/** Remove the live records with these ids from the log, dropping their
 *  output checkpoints and pool entries.  Ids that are not live are skipped.
 *  Does not touch the dead tail. */
void     nde_history_drop_records(GArray *ids);

/** @item_id is replaced by the items @by (ids separated by commas) where the canvas
 *  steps after the record @after_id (0: all) say whose replay repeats them ("placed"). */
void nde_history_replace_placed(gint64 after_id, gint item_id, const gchar *by);

/** Drop the dead tail (records undone but not yet superseded by an append)
 *  and release their output checkpoints. */
void     nde_history_truncate_dead(void);

/** Stale flag accessors (load-time pixel hash mismatch). */
void     nde_history_set_stale(gboolean stale);
gboolean nde_history_is_stale(void);

/**
 * Schedule a refresh of the History panel.
 */
void nde_history_notify_panel(void);

/* Plain → FLIS promote: move every record targeting @from_item onto
 * @to_item (see flis_promote_from_gfit). */
void nde_history_rebind_item(gint from_item, gint to_item);

/* ---- capture-site helpers ---------------------------------------------- */

/**
 * Whether the image that is open keeps a history, and what undo and the history
 * need of it is stored.  Without a window (com.headless) a plain image has none
 * until it gets layers or a mask: its state at that moment is where the history
 * starts then, and what was done before is only in the HISTORY cards.  All that
 * stores or records asks this, so callers need not; but one that relies on the
 * step as the HISTORY card writes the card itself when nde_capture() returns 0.
 */
gboolean nde_history_is_kept(void);

/** The fits with the HISTORY cards of the image itself, those that are no step: with
 *  layers it is that of the lowest one.  NULL if there is no image. */
fits *nde_image_with_cards(void);
guint nde_image_cards_count(void);

/**
 * Build+append a structural (Tier A) record in one call and return the new
 * record id (0 = nothing recorded, e.g. no document loaded).  Structural ops
 * carry their params inline (a handful of ints) — no serializer
 * machinery; the replay applies them from op_id + params.  Takes ownership of
 * @params (may be NULL); @summary and @op_id are copied.  timestamp/impl are
 * filled here.  Callers MUST invoke this only AFTER the mutation succeeded,
 * never on a failure path (records must reflect real pixel/document changes).
 */
/**
 * The item a capture belongs to: the active layer normally, or the item an
 * open insertion has borrowed the display for.  Every capture site must use
 * this rather than reading the active layer itself — two sites answering the
 * question separately is what filed a dialog-driven op against the wrong
 * layer while an insertion was open.
 */
gint nde_capture_target_item(void);

gint64 nde_capture_structural(const char *op_id, gint scope,
                              gint target_item_id, gchar *params,
                              const char *summary);

/** The op_id of the record every image's history opens with. */
#define NDE_OP_IMAGE_ORIGIN "image.origin"

/**
 * nde_capture_image_origin:
 * @kind: how the image came to exist — "file", "stack" or "generated".
 * @src:  the file it was read from, or the label its producer gave it.
 * @summary: the history line, already translated.
 *
 * The FIRST step of a plain image's history: where its pixels came from.
 * Every other item already says this for itself — a layer's history opens
 * with the layer.add or layer.duplicate that made it, an item born of a merge
 * with the composite that produced it — and the image was the one item whose
 * origin went unrecorded.  So a freshly opened file had no history at all and
 * no node in the graph until something was done to it: add a second layer and
 * the panel showed the NEW layer and not the one that was already there.
 *
 * DOCUMENT-scope and structural, so it is never a chain member: what a replay
 * starts from is the baseline checkpoint, and this record only says where that
 * baseline came from.  It is therefore neither amendable nor deletable, which
 * is right — where an image came from is not a step you can edit.
 *
 * A no-op when the document already has a history: a FLIS file brings its own,
 * and promoting a plain image REBINDS this record onto the base layer
 * (flis_promote_from_gfit) rather than wanting a second one.  Also a no-op
 * during replay, which must not grow the log it is reproducing.
 *
 * Returns the new record id, or 0 when nothing was recorded.
 */
gint64 nde_capture_image_origin(const char *kind, const char *src,
                                const char *summary);

/** One input pin, as a capture site states it. */
typedef struct {
	const char *role;
	gint        item_id;
	gint64      record_id;   /* 0 = that item's baseline */
	guint64     state;       /* of a mask: see nde_pin */
} nde_pin_spec;

/**
 * nde_capture_structural with input pins — for the composite node, whose
 * inputs are the whole point (nde_composite.h).  @pins is copied; n_pins may
 * be 0, in which case this is exactly nde_capture_structural.
 */
gint64 nde_capture_structural_pinned(const char *op_id, gint scope,
                                     gint target_item_id, gchar *params,
                                     const char *summary,
                                     const nde_pin_spec *pins, guint n_pins);

/**
 * Build+append an opaque (Tier B, params == NULL) record and return the new
 * record id.  For mutations recorded for provenance only, with no replayable
 * parameters (python pixel/mask writes).  @summary and @op_id
 * are copied.  Same success-only capture discipline as nde_capture_structural.
 *
 * @post (may be NULL) is the POST-op image at capture: an opaque record is a
 * barrier, so when @post is non-NULL its pixels are stored as the record's
 * output checkpoint (the restart point that keeps the tail editable).  Pass NULL when no post-op image is available.
 */
gint64 nde_capture_opaque(const char *op_id, gint scope,
                          gint target_item_id, const char *summary,
                          const fits *post);

/**
 * Build+append a replayable-script (Tier C) record and return the
 * new record id.  For a declaring Python script's committed effect: @params
 * is the kv blob carrying the script path, its sha256 and the recorded arg
 * values (ownership transferred, may be NULL — then it is a plain barrier).
 * @post is the committed POST-script image, stored as the output checkpoint
 * (Tier C is always a barrier / restart point — scripts are slow, so
 * downstream edits restart here).  Same success-only discipline as the other
 * capture helpers.
 */
gint64 nde_capture_script(const char *op_id, gint scope,
                          gint target_item_id, gchar *params,
                          const char *summary, const fits *post);

/**
 * Build+append a record for a descriptor-identified operation applied
 * OUTSIDE generic_image_worker — the commit-the-preview dialogs and other
 * GUI paths that manage their own undo (and therefore run the worker with
 * skip_generic_undo, or not at all).  Mirrors the worker's capture block:
 * Tier A with op->serialize(@params) when the descriptor has a serializer,
 * Tier B otherwise; target/scope/mask state resolved from the live
 * document.  Same success-only discipline: call it only once the pixels
 * have actually changed, right before saving the operation's undo entry,
 * and couple with undo_tag_top_nde_record() when that save succeeds.
 *
 * @post (may be NULL) is the POST-op image at capture: when the resolved
 * record is a barrier (Tier B, or Tier A whose mask was not kept) and @post
 * is non-NULL, its pixels are stored as the record's output checkpoint.
 * Non-barrier records ignore @post.
 *
 * @mask_aware says whether the caller's worker run blended through the
 * processing mask (args->mask_aware on the apply).  TRUE + a live active
 * mask records the mask as a pinned input with its pixels kept, so the
 * step stays replayable; FALSE captures an unmasked record even when a mask
 * is sitting active on the image — because the op never read it.
 */
struct op_descriptor;
gint64 nde_capture_from_descriptor(const struct op_descriptor *op,
                                   gconstpointer params, const char *summary,
                                   const fits *post, gboolean mask_aware);

/**
 * nde_capture_from_descriptor_for_item:
 *
 * Like nde_capture_from_descriptor() but records against an EXPLICIT layer
 * item (LAYER scope, no mask pinning).  For multi-layer operations that
 * factor into independent per-layer records — layers match and group colour
 * calibration capture one record per affected layer, each targeting that
 * layer's item_id rather than the active layer.
 */
gint64 nde_capture_from_descriptor_for_item(const struct op_descriptor *op,
                                            gconstpointer params,
                                            const char *summary,
                                            const fits *post, gint item_id);

/**
 * nde_capture_from_descriptor_for_item with input pins — for the JOINT
 * multi-layer records (nde_joint.h), whose pins name every participating
 * layer the same way a composite's pins name its inputs.  @pins is copied;
 * n_pins may be 0, in which case this is exactly the _for_item variant.
 */
gint64 nde_capture_from_descriptor_pinned(const struct op_descriptor *op,
                                          gconstpointer params,
                                          const char *summary,
                                          const fits *post, gint item_id,
                                          const nde_pin_spec *pins,
                                          guint n_pins);

/* ---- the one capture entry point ---------------------------------------- *
 *
 * IF YOU ARE ADDING AN IMAGE OPERATION YOU DO NOT NEED THIS.  Call one of the
 * helpers above; they are all thin wrappers over nde_capture().  This is for
 * adding a new KIND of capture site — there are four (the three workers in
 * processing.c and the helpers above), and before this struct existed each one
 * built its record by hand.  They had drifted apart in thirteen separate ways,
 * three of which had already been shipped as bugs, so a fifth site written the
 * same way was a bug waiting to happen.
 *
 * Everything a record needs, stated once.  Fill what applies, leave the rest
 * zero, and note the three sentinels: the zero value of a field is a real
 * value, not "unset".                                                        */

/** target_item: resolve it via nde_capture_target_item() at capture time. */
#define NDE_TARGET_AUTO  G_MININT
/** mask_item: resolve it from the live document at capture time. */
#define NDE_MASK_LIVE    G_MININT
/** tier / scope: read it off the descriptor rather than being told. */
#define NDE_DERIVE       (-1)

typedef struct {
	/* ---- identity.  With @op set, id and version come from it. ---------- */
	const struct op_descriptor *op;
	const char   *op_id;        /* used when op == NULL */
	gint          version;      /* used when op == NULL */

	/* ---- params.  Give ONE of these. ------------------------------------ *
	 * @user is handed to op->serialize().  @params is an already-serialized
	 * blob whose ownership is taken, and it OVERRIDES op->serialize even when
	 * @op is set — the mask worker needs the blob before it can decide its
	 * input pin, so it serializes first and hands the result over. */
	gconstpointer user;
	gchar        *params;

	const char   *summary;      /* copied */
	const char   *cards;        /* nde_record.cards, copied.  NULL: what the descriptor
	                             * says about @user */
	gint          tier;         /* NDE_DERIVE = op->serialize ? Tier A : Tier B */
	gint          scope;        /* NDE_DERIVE = OP_GEOMETRY_CHANGING ? CANVAS : LAYER */
	gint          target_item;  /* or NDE_TARGET_AUTO */

	/* ---- checkpoints ----------------------------------------------------- *
	 * @pre is the PRE-op state: passing it seeds this item's replay baseline if
	 * it has none yet (first writer wins, so it is usually a no-op).  A state,
	 * not a fits, because a layer's value is its pixels AND its position
	 * (nde_state.h) and by the time a capture happens the hook has already
	 * moved the layer — so both halves have to be snapshotted together, before
	 * the operation runs.
	 *
	 * @post are the post-op pixels, stored as an output checkpoint when the
	 * record turns out to be a barrier — the restart point that keeps
	 * everything after an unreplayable step editable.  Ignored otherwise.  The
	 * position stored with them is the target layer's, read as they are
	 * stored, which is where the operation has just left it. */
	const nde_state *pre;
	const fits      *post;
	/* What was stored of all this before the operation changed anything, see
	 * nde_checkpoint.h.  NULL: it is stored now. */
	struct nde_stored *stored;

	/* ---- the processing mask -------------------------------------------- *
	 * @mask_active is the CALLER's decision that its run blended through the
	 * mask — not re-derived here, because the worker decides it before the
	 * hook runs and the dialogs decide it after.  When set, the mask is pinned
	 * as a real input and its pixels are kept from @mask_src, so the step stays
	 * replayable instead of becoming a barrier. */
	gboolean      mask_active;
	gint          mask_item;    /* or NDE_MASK_LIVE */
	const fits   *mask_src;     /* the fits carrying the mask to keep */

	/* ---- input pins ------------------------------------------------------ */
	const nde_pin_spec *pins;
	guint               n_pins;

	/* ---- output pins ----------------------------------------------------- *
	 * Only for an operation that writes MORE than @target_item — a star
	 * removal producing a starless image and a star mask.  Leave empty
	 * otherwise: a record with no output list writes its target, which is what
	 * almost every operation does.  The record_id half of each spec is unused
	 * (nde_history.h).  A joint record needs nothing here — its participants
	 * are derived from its params when it is appended (nde_joint.h). */
	const nde_pin_spec *outputs;
	guint               n_outputs;
} nde_capture_req;

/**
 * Build and append one record from @req, returning its id (0 = nothing
 * recorded, e.g. no document loaded).  Takes ownership of @req->params.
 * Same success-only discipline as every helper above: call it only once the
 * mutation has actually happened, never on a failure path.
 */
gint64 nde_capture(const nde_capture_req *req);

/** Heap ISO 8601 UTC timestamp, matching FLIS layer CREATED/MODIFIED style. */
gchar *nde_iso8601_now(void);

/** Heap producing-implementation string, matching the FLISIMPL keyword. */
gchar *nde_impl_string(void);

/* ---- key=value params codec -------------------------------- *
 * Semicolon-delimited key=value pairs, same family as the layer METADATA
 * column.  Values are backslash-escaped for ';', '=', '\' and newline; keys
 * are restricted to [A-Za-z0-9_] (enforced by assertion — keys are
 * programmer-supplied constants).  Floats use %.9g (round-trips float32),
 * doubles %.17g.  The parser keeps every key it finds, known or not.       */

GString *nde_kv_start(void);
void     nde_kv_add_str(GString *kv, const char *key, const char *val);
void     nde_kv_add_int(GString *kv, const char *key, gint64 val);
void     nde_kv_add_bool(GString *kv, const char *key, gboolean val);
void     nde_kv_add_float(GString *kv, const char *key, float val);
void     nde_kv_add_double(GString *kv, const char *key, double val);
/** Finish building: frees @kv and returns the heap blob (caller g_free()s). */
gchar   *nde_kv_end(GString *kv);

/**
 * Parse a params blob into a table of key → unescaped value (both owned by
 * the table; free with g_hash_table_unref).  Never NULL; empty table for
 * NULL/empty blobs.  Malformed pairs (no '=') are skipped with a debug log.
 */
GHashTable *nde_kv_parse(const char *blob);

/**
 * Streamed SHA-256 of the file at @path (lowercase hex of the raw FILE bytes,
 * NOT the decoded pixels).
 * On success returns a newly-allocated hex string (caller g_free()s) and,
 * when @size_out is non-NULL, stores the file size in bytes.  Returns NULL
 * (and leaves @size_out untouched) when the file is missing or unreadable.
 * Reads in bounded chunks so arbitrarily large operands hash in constant RAM.
 */
gchar *nde_file_sha256(const char *path, gint64 *size_out);

/**
 * The parameters of a step with the path of its file, checked
 * for a replay: the file at the recorded path when its size and checksum are
 * the recorded ones, else the file of that name beside the open image.  A step
 * without a file gets its parameters unchanged.  Returns NULL and sets @err,
 * which names the file, when neither is right.  The caller frees both.
 */
gchar *nde_operand_resolve(const char *params, gchar **err);

/**
 * The same path, or that of a colour profile that is too large to be in the
 * step itself, in a FLIS file: only the name when the file is in the folder of
 * @flis, so that the folder can be moved and its name isn't passed on, else the
 * full path.  In memory it is always the full path.  _from_file() takes @params
 * over.  Both return what the caller frees, or NULL for NULL.
 */
gchar *nde_operand_to_file(const char *params, const char *flis);
gchar *nde_operand_from_file(gchar *params, const char *flis);

/**
 * Pin an external file operand: writes operand_path plus, when
 * the file can be read, operand_xxh64 (its XXH64 in hexadecimal; operand_sha256 in
 * records of older versions) and operand_size.  A NULL @path is
 * written as the empty string, which is how deserialize spells "no operand
 * recorded"; an unreadable file still records the path, so replay reports
 * "missing or changed" rather than silently succeeding on a different file.
 * Use this in serialize rather than writing the three keys by hand — the whole
 * point of the convention is that every op spells them the same way.
 */
void nde_kv_add_operand(GString *kv, const char *path);

/**
 * The path of the file of a step for its replay_pre, or NULL.  The replay has
 * checked it already (nde_operand_resolve).  Owned by @kv.
 */
const char *nde_operand_get(GHashTable *kv);

/** Lookup helpers; the typed variants return FALSE when absent/unparsable. */
const char *nde_kv_get_str(GHashTable *kv, const char *key);
gboolean    nde_kv_get_int(GHashTable *kv, const char *key, gint64 *out);
gboolean    nde_kv_get_bool(GHashTable *kv, const char *key, gboolean *out);
gboolean    nde_kv_get_float(GHashTable *kv, const char *key, float *out);
gboolean    nde_kv_get_double(GHashTable *kv, const char *key, double *out);

/**
 * Abandon a deserializer when a required field is absent or unparsable: unrefs
 * @kv and returns NULL, which is how a deserializer says "this record is not
 * replayable".  Only valid inside a function that returns a pointer and owns
 * @kv.
 *
 * State the requirement positively — "all of these parsed" — and let the macro
 * own the failure path.  Spelling that path out per field is where the one leak
 * a new op can introduce comes from: the early return is easy to write and the
 * unref in front of it is easy to forget.
 */
#define NDE_KV_REQUIRE(kv, cond) \
	do { if (!(cond)) { g_hash_table_unref(kv); return NULL; } } while (0)

#ifdef __cplusplus
}
#endif

#endif /* _NDE_HISTORY_H_ */
