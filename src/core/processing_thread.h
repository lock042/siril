/*
 * processing_thread.h — persistent single-worker-thread job queue
 *
 * Design intent
 * -------------
 * 1. One persistent worker thread runs for the lifetime of the application.
 *    Jobs are serialised through a FIFO queue; there is never more than one
 *    job executing at a time.
 *
 * 2. Submission is context-aware:
 *      - the thread of a script (processing_script_kind()) → blocks until job completes
 *      - all other callers (GUI, arbitrary)    → fire-and-forget
 *    This makes the "one command must finish before the next can start"
 *    guarantee in execute_script automatic, without needing an external join.
 *
 * 3. Cancellation is a separate signal (processing_request_cancel /
 *    processing_should_continue) and is distinct from "is a job active?"
 *    (processing_is_job_active).  processing_should_continue() is declared in
 *    processing.h (not here) so only worker-facing code sees it.
 *
 * 4. stop_processing_thread() only does child-list cleanup and cursor reset.
 *    (Eventually cursor reset should probably go into the generic idle as well, but
 *    stop_processing_thread is a good catch-all to guarantee it gets reset.) It never
 *    joins or blocks.  Calling it from an idle callback (end_generic_*) or directly
 *    from a worker job function is always safe.
 */

#ifndef SIRIL_PROCESSING_THREAD_H
#define SIRIL_PROCESSING_THREAD_H

#include <glib.h>

#ifdef __cplusplus
extern "C" {
#endif
/* --------------------------------------------------------------------------
 * Types
 * -------------------------------------------------------------------------- */

/*
 * Job function signature.  Identical to GThreadFunc so existing worker
 * functions (generic_image_worker, generic_sequence_worker, …) need no
 * signature change.  The return value is passed back through waiting_for_thread().
 */
typedef gpointer (*ProcessingFunc)(gpointer data);


/* --------------------------------------------------------------------------
 * Lifecycle  (call once at application start / stop)
 * -------------------------------------------------------------------------- */

void processing_system_init     (void);
void processing_system_shutdown (void);


/* --------------------------------------------------------------------------
 * Core submission
 * --------------------------------------------------------------------------
 *
 * If called from the worker thread itself (re-entrant / already_in_a_thread
 * pattern), func is invoked directly and synchronously.
 *
 * If the calling thread works for a script (processing_script_kind()),
 * the call blocks until the job completes and the result is cached for the
 * next waiting_for_thread() call.
 *
 * Otherwise the job is queued fire-and-forget.  External callers that need to
 * wait use processing_is_job_active() polling or waiting_for_thread().
 *
 * For the time being, processing_submit_job is commented out of the header as
 * external jobs should generally use the start_in_new_thread() interface,
 * which incudes some checking. If a need emerges to use this function outside
 * processing_thread.c it may be uncommented.
 */
// gboolean processing_submit_job (ProcessingFunc func, gpointer data);


/* --------------------------------------------------------------------------
 * Cancellation
 * --------------------------------------------------------------------------
 *
 * processing_request_cancel() sets the cancel flag polled by
 * processing_should_continue().  The flag is automatically cleared when the
 * next job starts.  During a replay of the edit history it stays set until the
 * replay ends, whatever jobs a script of the history starts meanwhile.
 *
 * processing_should_continue()  — FOR USE INSIDE WORKER FUNCTIONS ONLY.
 *   Returns TRUE → keep running.  Returns FALSE → cancellation was requested.
 *   Declared in processing.h rather than here so that only worker-facing code
 *   can see it.
 *
 * processing_is_job_active()  — FOR EXTERNAL CALLERS.
 *   Returns TRUE while a job is executing or the slot has been reserved.
 *   Use this (not processing_should_continue()) for "is something running?"
 *   checks in GUI button-sensitivity callbacks and pre-command guard clauses.
 *
 * cancel_and_wait_for_preview()  — FOR GUI PREVIEW CANCEL PATHS ONLY.
 *   Sets the cancel flag, then pumps the GTK main loop until the active job
 *   finishes.  Safe to call from the GTK main thread for preview jobs that
 *   use asynchronous (siril_add_idle) cleanup and never call
 *   execute_idle_and_wait_for_it.  Do NOT use for jobs that call
 *   execute_idle_and_wait_for_it — those would deadlock.
 */
void     processing_request_cancel (void);
gboolean processing_is_job_active (void);
/* Whether the image is in use by somebody else than the caller: an operation runs
 * or has not ended in the GTK main thread yet, another script has claimed the
 * thread, or a .ssf script runs, also between two of its commands. */
gboolean processing_is_used_by_another (void);
/* Around a command: it looks at the image before its operation starts */
void     processing_command_begin (void);
void     processing_command_end (void);
/* Changes each time a job starts or a script claims the thread: compared with what
 * it was before, it tells whether that happened meanwhile. */
gint     processing_use_count (void);
void     cancel_and_wait_for_preview (void);


/* --------------------------------------------------------------------------
 * Worker-thread identity
 * --------------------------------------------------------------------------
 *
 * Returns TRUE when called from the persistent worker thread.
 * Replaces the args->already_in_a_thread flag: processing_submit_job uses
 * this internally to run jobs synchronously when called re-entrantly from
 * within another job.  Callers that currently test already_in_a_thread to
 * gate idle dispatch may test this instead; the flag in the args struct can
 * remain for code that sets it explicitly.
 */
gboolean processing_in_worker_thread (void);

/* For whom the calling thread, or the job that it runs, works.  Everything that
 * decides about waiting or about leaving out an idle asks this: com.script and
 * com.python_command say that a script works, not that it is the one who asks. */
typedef enum {
	KIND_NOT_MARKED = -1,	/* only in processing_set_script_kind() */
	NOT_A_SCRIPT,		/* the user; always in the GTK main thread */
	PYTHON_COMMAND,		/* a command of a Python script, cmd() */
	COMMAND_SCRIPT		/* a command of a .ssf script, of the pipe or of siril-cli */
} script_kind_t;
script_kind_t processing_script_kind (void);
/* Marks the calling thread, or the job that it runs.  Returns the mark that it had
 * before, to give it back later: KIND_NOT_MARKED for a thread without a mark.  The
 * mark does not depend on com.script, so the order of the two does not matter. */
script_kind_t processing_set_script_kind (script_kind_t kind);

/* Python comm threads mark themselves at startup so job submissions can carry
 * their origin.  processing_current_job_from_python() answers, from inside a
 * running job, whether that job was submitted by a python comm thread (a
 * script's cmd()/IPC request) rather than by the user.  The scope-suppression
 * gates in the generic workers use it: a resident script's provenance scope
 * must swallow only the script's own ops, not ops the user runs while the
 * script happens to be connected. */
void     processing_mark_python_comm_thread (void);

/* The same, saying which script: @script is not NULL and stands for it as long as
 * it is connected.  processing_origin() gives it back in the jobs that the thread
 * submits and in the thread itself; it is NULL if no script is behind them. */
void     processing_mark_python_comm_thread_of (gpointer script);
gpointer processing_origin (void);
/* Whether @script has claimed the thread or one of its jobs is running */
gboolean processing_is_used_by (gpointer script);
gboolean processing_current_job_from_python (void);


/* --------------------------------------------------------------------------
 * Python reservation
 * --------------------------------------------------------------------------
 *
 * claim_thread_for_python() drains the queue, waits for the active job to
 * finish, then gates all further submissions until python_releases_thread().
 *
 * Return values match the old API:
 *   0 → success (Python now owns the slot)
 *   1 → busy or already reserved
 *   2 → an image-processing dialog is open TODO: with this improved thread
 *       control mechanism do we stll need to worry about image processing
 *       dialogs being open when python claims the thread (or multiple image
 *       processing dialogs being open simultaneously)?
 */
int  claim_thread_for_python (void);
void python_releases_thread  (void);
gboolean processing_is_reserved_for_python(void);
/* While a script has claimed the thread (image_lock()), nobody else may change or
 * replace the image.  Everything that the user can do to it asks this first, before
 * anything is changed or an undo state is saved: TRUE means that it is refused, and
 * that the user has been told.  @what is the name of the action, or NULL.
 * It is always FALSE for what the script does itself and for other scripts. */
gboolean processing_script_refuses(const char *what);
/* Waits, like submitting a job does, until no other script has claimed the thread.
 * FALSE if the calling script has ended meanwhile.  Does not wait in the GTK main
 * thread. */
gboolean processing_wait_for_other_script(void);
/* The same around a command that reads or changes the image, before it looks at it: waits
 * until no other script has claimed the thread, and no script can claim it before the
 * end.  Commands that waited take turns, each waits for the end of the one before.
 * The end is called for every command, whether it began here or not. */
gboolean processing_image_command_begin(void);
void     processing_image_command_end(void);
/* Whether a job of the calling thread was refused since the last call because its
 * script has claimed the thread itself. */
gboolean processing_take_own_lock_refusal(void);
/* The calling thread starts a script for a command of @parent, a script that waits
 * until the new one has ended, or NULL.  processing_script_has_started() notes it: what
 * the parent has claimed is not waited for by its child. */
void processing_set_waiting_script(gpointer parent);
void processing_script_has_started(gpointer script);
/* @script has ended: its commands that are waiting return without having run.  Call
 * it again with @gone when its thread has ended, before @script is freed. */
void processing_script_has_ended(gpointer script, gboolean gone);

/* --------------------------------------------------------------------------
 * NDE replay reservation
 * --------------------------------------------------------------------------
 *
 * The NDE replay conductor (nde_replay.c) runs off the worker thread so the
 * worker stays free for any Tier-C step's script to drive via cmd().  It
 * reserves the slot for the whole replay so GUI actions and unrelated scripts
 * cannot steal it between the replayed script's commands, while admitting the
 * conductor's own submissions and those of the single script it launched.
 *
 *   replay_reserve_slot()   — atomic try-reserve (FALSE if busy/reserved; does
 *                             not wait).  Call before spawning the conductor.
 *   replay_bind_conductor() — conductor's first action; registers its identity.
 *   replay_release_slot()   — release + wake waiters.
 *   processing_register_replay_script() / _unregister_replay_script() —
 *                             set/clear the launched script's comm GThread as an
 *                             admitted identity (see execute_python_script).
 *   processing_is_reserved_for_replay() — guard predicate.
 */
gboolean replay_reserve_slot (void);
void     replay_bind_conductor (void);
void     replay_release_slot (void);
void     processing_register_replay_script (GThread *comm_thread);
void     processing_unregister_replay_script (void);
gboolean processing_is_reserved_for_replay (void);
/* TRUE on the conductor thread itself */
gboolean processing_is_replay_conductor (void);

/* --------------------------------------------------------------------------
 * Main public API
 * -------------------------------------------------------------------------- */

/*
 * start_in_new_thread / start_in_reserved_thread
 *
 * Both route through processing_submit_job.  The wait/no-wait decision is
 * driven by calling context:
 *   - script or python-command thread → blocks (ordering guarantee preserved)
 *   - any other thread, incl. GTK main (on_command_activate) → fire-and-forget
 *
 * start_in_new_thread refuses while another job is queued or runs.
 * start_in_reserved_thread has no such check: the caller has claimed the thread
 * with reserve_thread().
 *
 * start_and_wait_from_main_thread — submit a job from the GTK main thread and
 * pump the main loop until the job finishes.  The job MUST NOT call
 * execute_idle_and_wait_for_it internally (deadlock).  Returns FALSE if the
 * job could not be started.
 */
gboolean start_in_new_thread            (ProcessingFunc func, gpointer data);
gboolean start_in_reserved_thread       (ProcessingFunc func, gpointer data);
gboolean start_and_wait_from_main_thread(ProcessingFunc func, gpointer data);

/*
 * waiting_for_thread()
 *
 * Returns the job's return value with CMD_NOTIFY_GFIT_MODIFIED stripped, or 0.
 * TODO: once all image operations are migrated to generic_image_worker, there
 * will no longer be a need for the CMD_NOTIFY_GFIT_MODIFIED status.
 *
 * · Script / python-command context: start_in_new_thread already blocked, so
 *   this is a fast retrieval of the cached result — no additional waiting.
 * · Non-GTK background thread (e.g. processcommand wait_for_completion path):
 *   blocks until the active job finishes.
 * · GTK main thread: returns 0 immediately to avoid deadlocking the idle
 *   dispatcher (the CMD_NOTIFY_GFIT_MODIFIED path only ever calls this when no
 *   async job is in flight anyway).
 */
gpointer waiting_for_thread (void);

/*
 * stop_processing_thread()
 *
 * Requests cancellation of any running job, removes the processing-thread
 * entry from the child list, and resets the wait cursor.  Does NOT join or
 * block.  Safe to call from any thread, including the worker itself.
 */
void stop_processing_thread (void);

/*
 * reserve_thread / unreserve_thread
 *
 * Claim / release the "active slot" for short synchronous operations that need
 * to prevent concurrent submissions without running on the worker thread.
 * reserve_thread() is an atomic test-and-set; returns FALSE if already active.
 */
gboolean reserve_thread (void);
void unreserve_thread (void);

gboolean end_generic (gpointer arg);

/*
 * processing_set_post_job_callback()
 *
 * Register a GSourceFunc to be dispatched as a GTK idle after every job
 * completes and job_active_flag has been cleared to 0.  The callback runs
 * on the GTK main thread so it is safe to call any GUI or preview API.
 * Pass NULL to deregister.
 *
 * Intended exclusively for the preview system.  The callback fires after
 * non-preview jobs too; the callee is responsible for checking whether
 * action is needed (e.g. by testing preview_in_flight).
 */
void processing_set_post_job_callback (GSourceFunc cb);

#ifdef __cplusplus
}
#endif

#endif /* SIRIL_PROCESSING_THREAD_H */
