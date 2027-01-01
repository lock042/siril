#ifndef SRC_CORE_NDE_REPLAY_INTERNAL_H_
#define SRC_CORE_NDE_REPLAY_INTERNAL_H_

/*
 * The vocabulary the four NDE replay implementation files share, and nothing
 * else.  nde_replay.h is the contract the rest of Siril sees; if a declaration
 * here becomes useful outside these files, that is the sign it belongs there
 * instead.  The files, and what each owns:
 *
 *   nde_chain.c    can these records be replayed, may this one be edited
 *   nde_replay.c   running records over pixels, and writing the result back
 *   nde_edit.c     amend / delete / reorder, and the cascade that follows
 *   nde_preview.c  the conductor thread, previews, and region-scoped replay
 *
 * Everything below is prefixed nde_ because these are ordinary global symbols
 * in a large C program; a bare commit_pixels() would be a collision waiting to
 * happen.  The prefix also tells a reader of nde_edit.c that commit_pixels is
 * not local to the file they are looking at.
 */

#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_state.h"
#include "core/nde/nde_trial.h"
#include "core/siril.h"

/* ---- nde_chain.c -------------------------------------------------------- */

/* @exclude_record_id != 0 builds the TRIAL chain for a pending delete — see
 * the definition.  nde_chain_build() is the ordinary (0) case. */
nde_chain *nde_chain_build_excluding(gint item_id, gint64 exclude_record_id);

/* Would @rec be considered for the chain of @item_id, whether or not it can be
 * replayed: see the definition. */
gboolean nde_record_is_pixel_step_of(const nde_record *rec, gint item_id, gboolean is_flis);

/* Does @rec change the geometry of @item_id's pixels, and so of its masks? */
gboolean nde_record_is_geometry_of(const nde_record *rec, gint item_id);

/* The image that the mask @mask_item belongs or belonged to, by the document
 * and the history @log; 0 if nothing says it. */
gint nde_mask_host(const GPtrArray *log, gint mask_item);

/* First reason @rec's Tier-C script cannot be re-run (heap string), or NULL.
 * The one gate for scripts: the chain build asks it to classify the record, the
 * question to the user is prepared with it, and the engine asks it again right
 * before the run.
 *
 * @to_run: a script the user has not agreed to is refused.  The chains of the
 * replay conductor are built that way.  Everywhere else FALSE, since there the
 * user can still be asked.
 * @sha256: when not NULL, set to the checksum of the script's present content
 * if there is no reason against it (g_free). */
gchar *nde_tier_c_refusal(const nde_record *rec, gboolean to_run, gchar **sha256);

/* The recorded {"version":1,"argv":[...]} as a vector (g_strfreev), empty for
 * absent arguments, NULL + @err when it does not parse. */
gchar **nde_tier_c_parse_argv(const gchar *args_json, gchar **err);

/* ---- nde_replay.c: running records ------------------------------------- */

/* Apply chain members [@from, @upto) to @state (consumed), returning the state
 * they produced.  Pixels and canvas position travel together, so a geometry
 * member moves the value as well as changing it (nde_state.h). */
nde_state *nde_replay_apply_records(nde_state *state, const nde_chain *chain,
                                    guint from, guint upto, gchar **err);

/* Decide whether @start's position is live for a replay of @chain, before
 * handing it to nde_replay_apply_records: a chain with no geometry member
 * moves nothing, so its result must not carry a position and overwrite one the
 * user chose by dragging.  @from is the member the replay will start at.
 * NULL-safe (a composite-born chain restarts from no state at all). */
void nde_replay_arm_position(nde_state *start, const nde_chain *chain, guint from);

/* Carry @state, which stands just after member @upto - 1 of @chain, across the
 * canvas changes recorded between there and @before_id (0 = the end of the
 * log).  Call it with 0 before committing a position to the live layer. */
void nde_replay_settle_position(nde_state *state, const nde_chain *chain,
                                guint upto, gint64 before_id);

/* Move @state as the canvas operations of @log strictly between @after_id (0 =
 * the start) and @before_id (0 = the end) moved @item_id.  @item_id < 0 takes
 * all that move every layer, for a position that is known to be on the canvas
 * as it was at @after_id. */
void nde_canvas_moves(const GPtrArray *log, gint item_id, gint64 after_id,
                      gint64 before_id, nde_state *state);

/* The same for the canvas operations after @after_id that do not name @item_id
 * as one whose replay repeats them, because it had no baseline yet. */
void nde_canvas_moves_unplaced(const GPtrArray *log, gint item_id, gint64 after_id, nde_state *state);

/* Is @rec an operation on the canvas, and one that turned the pixels of all layers
 * with it? */
gboolean nde_is_canvas_record(const nde_record *rec);
gboolean nde_canvas_turns_layers(const nde_record *rec);

/* The size of the canvas before the record number @before of @log.  FALSE if the
 * history does not say it. */
gboolean nde_canvas_size_at(const GPtrArray *log, guint before, gint *w, gint *h);

/* The state of @item_id just BEFORE record @before_record_id's position in
 * the live log (a positional, EXCLUSIVE prefix of the item's chain).  How a
 * joint record (nde_joint.h) resolves its siblings: exclusive because the
 * joint record is itself a member of the sibling's chain — resolving "up to
 * and including" would replay it and recurse — and positional so steps
 * inserted between a sibling's last record and the joint record are
 * honoured.  Caller owns the result.  Threading as nde_chain_replay.
 */
nde_state *nde_replay_resolve_before(gint item_id, gint64 before_record_id,
                                     gchar **err);

/* Replay a MASK item's chain up to member @upto, returning a fits carrying the
 * mask (a mask is a mono image with its own item id and its own history). */
fits *nde_mask_chain_replay(const nde_chain *chain, guint upto, gchar **err);

/* The restart point: the state the chain's editable tail begins from. */
nde_state *nde_replay_chain_restart_state(const nde_chain *chain, gchar **err);

/* Install / remove @rec's pinned mask on a scratch fits for one op. */
gboolean nde_mask_pin_install(fits *scratch, const nde_record *rec, gchar **err);
void nde_mask_pin_clear(fits *scratch);

/* Set while an edit to a GEOMETRIC joint record cascades to its participants,
 * which have to re-anchor from the baseline — see the definition for why this
 * is not the general rule.  Owned here because nde_replay_arm_position reads
 * it; set by the cascade in nde_edit.c. */
void nde_replay_set_joint_reanchor(gboolean on);

/* ---- nde_replay.c: writing a value back -------------------------------- */

/* The fits an item's pixels live in: gfit for a plain image, the layer's own
 * fit for FLIS (the same pointer when it is the active layer).  NULL when the
 * item names nothing live. */
fits *nde_edit_target_fits(gint item_id);

/* Quiesced commit window.  Take the lock, swap, release: nde_commit_pixels
 * exchanges @target's and @result's pixels wholesale, so @result comes back
 * holding the old ones and the swap can be undone by repeating it. */
gboolean nde_commit_lock(fits *fit);
void nde_commit_pixels(fits *target, fits *result);
void nde_commit_unlock(fits *fit, gboolean quiesced);

/* Once a commit is final: remove the masks the new pixels have outgrown. */
void nde_commit_drop_masks(gint item_id, const fits *target, const fits *old);

/* Move @item_id's layer to where the replay left it.  A result with no
 * position leaves it alone. */
void nde_commit_layer_position(gint item_id, const nde_state *result);

/* Carry the pre-edit metadata (keywords, header text, FITS HISTORY) back onto
 * @target after a swap, keeping a WCS the replay produced unless the running
 * edit says that the present one is the right one (nde_trial_keeps_solution()). */
void nde_commit_restore_metadata(gint item_id, fits *target, fits *old);

/* What every successful history edit does once its own work is committed.
 * @target NULL when the edit changed no live pixels of its own. */
void nde_edit_finish(fits *target, const char *done_msg);

/* ---- nde_edit.c --------------------------------------------------------- */

/* Why no step can be changed if the image does not belong to the history: a
 * replay would replace it by another one.  NULL if it does, or g_free(). */
gchar *nde_edit_refused_stale(void);

/* Shared core of amend (@new_params != NULL) and delete (NULL).  Conductor
 * context: the caller holds SLOT_REPLAY.  @serialized: see nde_history_amend(). */
gboolean nde_edit_execute(gint64 record_id, const gchar *new_params, gboolean serialized, gchar **err);

/* The first member to replay when something that @chain depends on was changed by
 * the running edit: 0, or the one after its last opaque step if that is not
 * affected.  -1: it cannot be replayed. */
gint nde_chain_recompute_start(const nde_chain *chain);

/* The state to restart an edited chain from, at or before member @e. */
nde_state *nde_edit_restart_state(const nde_chain *chain, guint e,
                                  gint64 boundary_pre_id,
                                  guint *start_idx, gchar **err);

/* The value a replay produced, and the log change that describes it.
 * @result is consumed either way. */
typedef struct {
	gint       item_id;
	fits      *target;     /* NULL when @retained */
	nde_state *result;     /* consumed */
	gboolean   retained;   /* nde_item_is_retained_input(@item_id) */
	nde_trial *trial;      /* its masks are committed with it */
} nde_commit_ctx;

/* Commit a replayed value: pixels first, then the log, and put the pixels back
 * if the log refuses.  @log_commit is what the caller's kind of edit does to
 * the history, or NULL when the log already says what these pixels are. */
gboolean nde_commit_replayed(nde_commit_ctx *c,
                             gboolean (*log_commit)(gpointer, gchar **),
                             gpointer log_user, gchar **err);

/* Give the item @item_id the value that a replay of its unchanged steps gave,
 * with the masks of the running edit.  FALSE: it is no longer there.  Takes
 * @result. */
gboolean nde_commit_result(gint item_id, nde_state *result);

/* The linked duplicates after an undo that nde_trial_follow_source() was not
 * enough for.  Takes @t. */
gboolean nde_follow_execute(nde_trial *t);

/* Everything derived from @item_id's pixels, rebuilt in dependency order.
 * First calculated BEFORE the pixel and log commits, from the history of @t and the new
 * value @result of the item: FALSE with @err, the edit must be refused.  Then put in place
 * AFTER them — see the definition. */
gboolean nde_look_ahead(gint item_id, nde_trial *t, const nde_state *result,
                        GArray *joint_targets, gboolean joint_reanchor, gchar **err);
void nde_cascade_from(gint item_id, nde_trial *t,
                      GArray *joint_targets, gboolean joint_reanchor);

/* The participants a joint record at or after @from_record_id derives factors
 * for, collected BEFORE the log is touched. */
/** TRUE, having logged it, if an edit of @record_id, or a move of it to
 *  @other_id if that is not 0, would change a locked layer: its own, or one with
 *  a later step that uses the result. */
gboolean nde_edit_refused_by_lock(gint64 record_id, gint64 other_id);

GArray *nde_edit_joint_targets(gint item_id, gint64 from_record_id,
                               gboolean include_self);

/* ---- nde_preview.c ------------------------------------------------------ */

/* TRUE while a preview holds pre-K pixels in a target fits — every history
 * edit must refuse then, because a commit would swap pixels the preview's
 * restore path is about to overwrite. */
gboolean nde_amend_preview_installed(void);

#endif /* SRC_CORE_NDE_REPLAY_INTERNAL_H_ */
