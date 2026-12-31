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

#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/processing.h"
#include "core/siril.h"
#include "core/siril_log.h"

/*****************************************************************************
*    I N T E R N A L   T Y P E S   A N D   S T A T E
*****************************************************************************/

/* Internal job type — used by the queue machinery. */
typedef enum {
    PROCESSING_JOB_NORMAL,
    PROCESSING_JOB_QUIT
} ProcessingJobType;

/*
 * Job descriptor.  For blocking jobs (script / python-command context) the
 * mutex and cond are initialised so the submitter can wait on completion.
 * For fire-and-forget jobs they are left uninitialised — no one ever waits
 * on them, and the worker frees the struct immediately after execution.
 */
typedef struct _ProcessingJob {
    ProcessingJobType  type;
    ProcessingFunc     func;
    gpointer           data;
    gpointer           result;

    gboolean           fire_and_forget;

    /* TRUE when the job was submitted from a python comm thread (a script's
     * cmd() / IPC request).  Captured at submission time from the submitting
     * thread's identity — never from com.python_command, which is a global
     * that a concurrent GUI submission could misread.  It is what
     * processing_origin() returns: the script, or NULL. */
    gpointer           origin;

    /* What processing_script_kind() was where the job was submitted */
    gint               script_kind;

    /* Initialised only when fire_and_forget == FALSE. */
    GMutex             mutex;
    GCond              cond;
    gboolean           completed;
} ProcessingJob;


/* ── Queue and worker ───────────────────────────────────────────────────── */

static GThread  *worker_thread  = NULL;
static GMutex    queue_mutex;               /* guards everything below       */
static GCond     queue_cond;               /* worker wait + external waiters */
static GQueue    job_queue      = G_QUEUE_INIT;
static gboolean  worker_running = FALSE;

/*
 * Guard against double-initialization.  Without this, calling init() twice
 * would create two worker threads with no way to stop the first, leaking
 * its GThread, queue_mutex, and queue_cond.
 * Must use gint for g_atomic_int_* compatibility.
 */
static gint      system_initialized = 0;

/* Thread-local flag: non-NULL only on the worker thread itself. */
static GPrivate  worker_tls = G_PRIVATE_INIT(NULL);

/* Thread-local flag: non-NULL only on python comm threads (set by
 * processing_mark_python_comm_thread at connection_worker start). */
static GPrivate  python_comm_tls = G_PRIVATE_INIT(NULL);

/* Origin of the job the worker is currently executing.  Written only by the
 * worker thread around job->func; read only from the worker thread (via
 * processing_current_job_from_python) by capture sites running inside the
 * job, so no locking is needed. */
static gpointer  current_job_origin = NULL;

/* script_kind_t of the job that runs, -1 if none runs */
static gint      current_job_kind = -1;

/* script_kind_t + 1 of a thread that has been marked, see processing_set_script_kind() */
static GPrivate  script_kind_tls = G_PRIVATE_INIT(NULL);

/* ── Cancellation and job-active ────────────────────────────────────────── */

/*
* cancel_flag — atomic int, 1 when cancellation has been requested.
* Cleared automatically at the start of each new job.
* Polled via processing_should_continue() inside worker functions.
*/
static gint cancel_flag = 0;

/*
* replay_cancel_flag — atomic int, 1 when the cancellation was requested while
* the slot is reserved for a replay.  It counts for the whole replay, also for
* the commands that its script starts later, until the slot is reserved again.
*/
static gint replay_cancel_flag = 0;

/*
* job_active_flag — atomic int, 1 while a job is executing or the slot has
* been reserved via reserve_thread().  Distinct from cancel_flag: a job can
* be active without a cancel being requested, and vice versa after the job
* has finished but before the next one starts.
*
* Note on ordering with queue_cond broadcasts: job_active_flag is set to 0
* *before* broadcasting queue_cond after a job finishes (see worker loop),
* so waiters that re-read it after waking will always see the current value.
*/
static gint job_active_flag = 0;
/* Operations of the user that have ended, but not yet in the GTK main thread:
 * what they still have to do there is about the layer that was active. */
static gint ends_pending = 0;
/* Commands that are being carried out, by any thread, and those of this thread */
static gint commands_running = 0;
static GPrivate commands_tls = G_PRIVATE_INIT(NULL);
/* Jobs started and claims of scripts so far, see processing_use_count() */
static gint use_count = 0;

/* ── Slot reservation (owner) ────────────────────────────────────────────
*
* The active slot can be reserved by a non-worker actor that needs to gate
* other submissions.  slot_owner names who holds it:
*
*   SLOT_FREE    — no reservation; submissions follow the normal path.
*   SLOT_PYTHON  — a Python script has claimed the slot (claim_thread_for_python).
*                  processing_submit_job blocks background callers (on
*                  queue_cond) and rejects GTK-main callers until
*                  python_releases_thread() clears it.  Behaviour is identical
*                  to the historic python_reserved bool.
*   SLOT_REPLAY  — the NDE replay conductor owns the slot (see nde_replay.c).
*                  Only its own threads can submit jobs (see below).
*
* Protected by queue_mutex.
*/
typedef enum {
    SLOT_FREE = 0,
    SLOT_PYTHON,
    SLOT_REPLAY,
} slot_owner_t;
static slot_owner_t slot_owner = SLOT_FREE;
static gpointer python_claimer = NULL;   /* SLOT_PYTHON: its processing_origin() */

/* The commands that work on the image, by threads that may wait: a script cannot
 * claim the slot between what they read from the image and what they do to it. */
static gint commands_at_image = 0;
static GPrivate at_image_tls = G_PRIVATE_INIT(NULL);
/* The thread of the command whose turn it is, of those that had to wait: the others
 * wait until it has ended.  Both are protected by queue_mutex. */
static GThread *turn_thread = NULL;

/* The scripts that have ended while a command of them may still be waiting, a
 * set of their processing_origin().  Protected by queue_mutex. */
static GHashTable *ended_scripts = NULL;
/* Scripts that were started by a command of another script, which waits for their
 * end: processing_origin() of both, child to parent.  Protected by queue_mutex. */
static GHashTable *script_parents = NULL;
static GPrivate waiting_script_tls = G_PRIVATE_INIT(NULL);
/* Not NULL in a thread whose job was refused because its own script holds the slot */
static GPrivate own_lock_tls = G_PRIVATE_INIT(NULL);

/* Caller must hold queue_mutex. */
static gboolean caller_has_ended_locked(void) {
    gpointer script = processing_origin();
    return script && ended_scripts && g_hash_table_contains(ended_scripts, script);
}

/* Caller must hold queue_mutex.  Whether the calling script holds the slot, or one
 * that waits for its end: waiting for the release would last for ever then. */
static gboolean claimed_by_caller_locked(void) {
    if (slot_owner != SLOT_PYTHON)
        return FALSE;
    for (gpointer script = processing_origin(); script;
            script = script_parents ? g_hash_table_lookup(script_parents, script) : NULL)
        if (script == python_claimer)
            return TRUE;
    return FALSE;
}

/* ── Replay owner identity (SLOT_REPLAY) ─────────────────────────────────
*
* While SLOT_REPLAY is held, background submissions are admitted only from the
* replay's own threads: the conductor (which runs the chain, see nde_replay.c)
* and the single Python script it launched to re-run a Tier-C step.  Identity
* is the calling GThread itself — intrinsic and race-free, so a *different*
* resident script issuing an unrelated cmd() mid-replay is correctly made to
* wait rather than mistaken for ours.  Both protected by queue_mutex.
*/
static GThread *replay_conductor_thread = NULL;
static GThread *replay_script_thread    = NULL;

/* Caller must hold queue_mutex.  TRUE when the current thread is admitted to
 * use the reserved slot without waiting — the replay conductor or the single
 * script it launched.  Used both by the submit gate and by start_in_new_thread
 * to treat these as re-entrant callers of the reservation. */
static gboolean replay_admits_self_locked(void) {
    if (slot_owner != SLOT_REPLAY)
        return FALSE;
    GThread *self = g_thread_self();
    return self == replay_conductor_thread || self == replay_script_thread;
}

/* ── Pending-result cache ────────────────────────────────────────────────
*
* When a blocking submission completes (script / python-command context),
* the submitter keeps the job's return value here.  The immediately-following
* waiting_for_thread() call consumes it without needing to wait again.  Each
* thread has its own: another script can run a job between the two.
*
* pending_result_valid is kept separate from pending_result because NULL
* (0) is a legitimate return value from a ProcessingFunc — it cannot serve
* as a sentinel to indicate "no result cached".
*/
static _Thread_local gpointer pending_result       = NULL;
static _Thread_local gboolean pending_result_valid = FALSE;

/* ── Active-job flag ─────────────────────────────────────────────────────
*
* TRUE while the worker is executing a job.  Used by waiting_for_thread()
* to wait on fire-and-forget job completion via queue_cond.
*
* Protected by queue_mutex.
*/
static gboolean active_job_running = FALSE;

/* ── Pseudo-PID for child list tracking ────────────────────────────────── */
#define PROCESSING_THREAD_PSEUDO_PID ((GPid) -2)

/* ── Post-job callback ───────────────────────────────────────────────────
*
* Optional GSourceFunc dispatched as a GTK idle after every job completes
* and job_active_flag has been cleared.  Set via
* processing_set_post_job_callback(); NULL means disabled.
* Written only from the GTK main thread before any jobs run; read from
* the worker thread — effectively read-only after initialisation so no
* locking is needed.
*/
static GSourceFunc post_job_callback = NULL;

/*****************************************************************************
*    I N T E R N A L   H E L P E R S
*****************************************************************************/

static void processing_job_free(ProcessingJob *job) {
    if (!job->fire_and_forget) {
        g_mutex_clear(&job->mutex);
        g_cond_clear(&job->cond);
    }
    g_free(job);
}

static gboolean in_gui_thread(void) {
    return !com.headless && g_main_context_is_owner(g_main_context_default());
}

/* com.script and com.python_command only say that some script works: they count
 * for a thread that nobody has marked, and without a GUI, where nobody else is */
script_kind_t processing_script_kind(void) {
    const gint job = g_atomic_int_get(&current_job_kind);
    if (processing_in_worker_thread() && job >= 0)
        return (script_kind_t) job;
    if (in_gui_thread())
        return NOT_A_SCRIPT;
    const gint marked = GPOINTER_TO_INT(g_private_get(&script_kind_tls)) - 1;
    const script_kind_t global = com.script ? COMMAND_SCRIPT : com.python_command ? PYTHON_COMMAND : NOT_A_SCRIPT;
    if (com.headless)
        return MAX(marked, (gint) global);
    if (marked >= 0)
        return (script_kind_t) marked;
    /* a thread of the running job, for example of OpenMP */
    return job >= 0 ? (script_kind_t) job : global;
}

script_kind_t processing_set_script_kind(script_kind_t kind) {
    if (processing_in_worker_thread()) {
        const script_kind_t before = (script_kind_t) g_atomic_int_get(&current_job_kind);
        g_atomic_int_set(&current_job_kind, kind);
        return before;
    }
    const gint before = GPOINTER_TO_INT(g_private_get(&script_kind_tls)) - 1;
    g_private_set(&script_kind_tls, GINT_TO_POINTER(kind + 1));
    return (script_kind_t) before;
}

/* The commands of a script follow each other: the user cannot start something
 * between them, whose undo state and end nobody would take care of. */
static gboolean refused_during_script(void) {
    if (!com.script || processing_in_worker_thread() || !in_gui_thread())
        return FALSE;
    siril_log_error(_("%s cannot be done while a script is using the image: "
                      "wait until the script has finished with it, or stop the script\n"),
                    _("This operation"));
    return TRUE;
}

/*****************************************************************************
*    W O R K E R   T H R E A D
*****************************************************************************/

static gboolean end_is_done(gpointer p G_GNUC_UNUSED) {
    g_atomic_int_add(&ends_pending, -1);
    return G_SOURCE_REMOVE;
}

static gpointer worker_thread_main(gpointer user_data G_GNUC_UNUSED) {
    /* Mark this thread so processing_in_worker_thread() returns TRUE here. */
    g_private_set(&worker_tls, GINT_TO_POINTER(1));

    for (;;) {

        /* ── Wait for a job ──────────────────────────────────────────── */
        g_mutex_lock(&queue_mutex);
        while (worker_running && g_queue_is_empty(&job_queue))
            g_cond_wait(&queue_cond, &queue_mutex);

        if (!worker_running) {
            g_mutex_unlock(&queue_mutex);
            break;
        }

        ProcessingJob *job = g_queue_pop_head(&job_queue);
        g_mutex_unlock(&queue_mutex);

        if (!job)
            break;

        if (job->type == PROCESSING_JOB_QUIT) {
            processing_job_free(job);
            break;
        }

        /* ── Prepare ─────────────────────────────────────────────────── */

        /* Clear any stale cancellation from the previous job. */
        g_atomic_int_set(&cancel_flag, 0);
        /* but not that of the replay to which this job belongs */
        if (g_atomic_int_get(&replay_cancel_flag))
            g_atomic_int_set(&cancel_flag, 1);

        /* Mark slot occupied. */
        g_atomic_int_set(&job_active_flag, 1);
        g_atomic_int_inc(&use_count);

        /* Publish active-job flag so waiting_for_thread() can find us. */
        g_mutex_lock(&queue_mutex);
        active_job_running = TRUE;
        g_mutex_unlock(&queue_mutex);

        /* ── Execute ─────────────────────────────────────────────────── */

        g_atomic_pointer_set(&current_job_origin, job->origin);
        g_atomic_int_set(&current_job_kind, job->script_kind);
        job->result = job->func(job->data);
        g_atomic_int_set(&current_job_kind, -1);
        g_atomic_pointer_set(&current_job_origin, NULL);

        /* ── Publish result ──────────────────────────────────────────── */

        /*
        * Order matters:
        *   1. Clear job_active_flag *before* the broadcast so that any
        *      thread waking on queue_cond and re-reading the flag sees 0.
        *   2. Then lock queue_mutex, update shared result state, broadcast.
        *   3. For blocking jobs, signal the per-job cond.
        *   4. Free fire-and-forget jobs.
        */
        const gboolean has_end_idle = !com.headless && job->script_kind == NOT_A_SCRIPT;
        if (has_end_idle)
            g_atomic_int_inc(&ends_pending);
        g_atomic_int_set(&job_active_flag, 0);
        if (has_end_idle)
            g_idle_add(end_is_done, NULL);   /* after the idles that the job has added */

		/* Notify any registered observer (e.g. the preview system) that the
		 * slot is now free.  Dispatched as an idle so the callback runs on the
		 * GTK main thread and is guaranteed to see job_active_flag == 0. */
		if (post_job_callback)
			g_idle_add(post_job_callback, NULL);

        g_mutex_lock(&queue_mutex);
        active_job_running = FALSE;
        g_cond_broadcast(&queue_cond);
        g_mutex_unlock(&queue_mutex);

        if (job->fire_and_forget) {
            /* No waiter exists; free immediately. */
            processing_job_free(job);
        } else {
            /* Unblock the submitter waiting in processing_submit_job. */
            g_mutex_lock(&job->mutex);
            job->completed = TRUE;
            g_cond_broadcast(&job->cond);
            g_mutex_unlock(&job->mutex);
            /* Submitter owns and frees the job. */
        }
    }

    return NULL;
}

/*****************************************************************************
*    L I F E C Y C L E
*****************************************************************************/

void processing_system_init(void) {
    /*
    * Guard against double-initialization.  Without this, calling init()
    * twice would create two worker threads with no way to stop the first,
    * leaking its GThread, queue_mutex, and queue_cond.
    */
    if (!g_atomic_int_compare_and_exchange(&system_initialized, 0, 1))
        return;

    g_mutex_init(&queue_mutex);
    g_cond_init(&queue_cond);
    worker_running = TRUE;
    worker_thread  = g_thread_new("processing", worker_thread_main, NULL);
}

void processing_system_shutdown(void) {
    if (!worker_running)
        return;

    /* Cancel any running job so it can exit its frame loop quickly. */
    processing_request_cancel();

    if (com.headless) {
        /*
         * CLI / headless mode: execute_idle_and_wait_for_it is a no-op, so
         * the worker can never be blocked waiting for an idle callback that
         * needs the GTK main loop.  A clean join is safe here.
         *
         * Push a QUIT sentinel so the worker exits its loop cleanly rather
         * than reading worker_running=FALSE before the queue is drained.
         */
        ProcessingJob *quit = g_new0(ProcessingJob, 1);
        quit->type = PROCESSING_JOB_QUIT;
        quit->fire_and_forget = TRUE;

        g_mutex_lock(&queue_mutex);
        g_queue_push_tail(&job_queue, quit);
        g_cond_broadcast(&queue_cond);   /* wake the worker even if strangers
                                            are parked on queue_cond */
        g_mutex_unlock(&queue_mutex);

        g_thread_join(worker_thread);
        worker_thread  = NULL;
        worker_running = FALSE;

        g_mutex_clear(&queue_mutex);
        g_cond_clear(&queue_cond);
    } else {
        /*
         * GUI mode: gtk_main_quit() was already called before reaching here,
         * so the GTK main loop is no longer running.  If the worker is blocked
         * inside execute_idle_and_wait_for_it (waiting for an idle that will
         * never be dispatched), g_thread_join() would deadlock.
         *
         * Application close is unconditional — just wake the worker in case
         * it is idle-waiting on queue_cond, then abandon the thread.  The
         * process is about to exit; the OS reclaims all resources.
         */
        g_mutex_lock(&queue_mutex);
        worker_running = FALSE;
        g_cond_broadcast(&queue_cond);   /* wake the worker even if strangers
                                            are parked on queue_cond */
        g_mutex_unlock(&queue_mutex);

        /* Do NOT join and do NOT clear queue_mutex/queue_cond: the worker
         * thread may still be running and using them.  The OS handles
         * cleanup on process exit. */
        worker_thread = NULL;
    }

    /* Allow re-initialization if init is called again after shutdown. */
    g_atomic_int_set(&system_initialized, 0);
}

/* A script that has claimed the slot would wait for itself: nothing can release
 * it as long as the command does not return. */
static gboolean refused_by_own_lock(void) {
    gpointer script = processing_origin();
    if (!script || processing_in_worker_thread())
        return FALSE;
    g_mutex_lock(&queue_mutex);
    const gboolean own = claimed_by_caller_locked();
    g_mutex_unlock(&queue_mutex);
    if (own) {
        siril_log_error(_("This command cannot run while the script itself holds the image "
                          "lock: call cmd() outside of image_lock()\n"));
        g_private_set(&own_lock_tls, GINT_TO_POINTER(1));
    }
    return own;
}

gboolean processing_take_own_lock_refusal(void) {
    const gboolean refused = g_private_get(&own_lock_tls) != NULL;
    g_private_set(&own_lock_tls, NULL);
    return refused;
}

void processing_set_waiting_script(gpointer parent) {
    g_private_set(&waiting_script_tls, parent);
}

void processing_script_has_started(gpointer script) {
    gpointer parent = g_private_get(&waiting_script_tls);
    if (!parent)
        return;
    g_mutex_lock(&queue_mutex);
    if (!script_parents)
        script_parents = g_hash_table_new(NULL, NULL);
    g_hash_table_insert(script_parents, script, parent);
    g_mutex_unlock(&queue_mutex);
}

static gboolean is_of_script(gpointer child, gpointer parent, gpointer script) {
    return child == script || parent == script;
}

void processing_script_has_ended(gpointer script, gboolean gone) {
    g_mutex_lock(&queue_mutex);
    if (!ended_scripts)
        ended_scripts = g_hash_table_new(NULL, NULL);
    if (gone) {
        g_hash_table_remove(ended_scripts, script);
        if (script_parents)
            g_hash_table_foreach_remove(script_parents, is_of_script, script);
    } else
        g_hash_table_add(ended_scripts, script);
    g_cond_broadcast(&queue_cond);
    g_mutex_unlock(&queue_mutex);
}

/* Waits until no other script holds the slot.  Those that waited go on one after the
 * other: each command until its end, so the next one finds the image that it left,
 * and none is refused because another one works. */
static gboolean wait_for_other_script(gboolean works_on_image) {
    if (processing_in_worker_thread() || g_main_context_is_owner(g_main_context_default())
            || g_private_get(&at_image_tls))
        return TRUE;
    GThread *self = g_thread_self();
    gboolean waited = FALSE, ended;
    g_mutex_lock(&queue_mutex);
    while (!(ended = caller_has_ended_locked())) {
        const gboolean claimed = slot_owner == SLOT_PYTHON && !claimed_by_caller_locked();
        /* the script of a replay works for the command whose turn it is */
        const gboolean not_my_turn = slot_owner != SLOT_REPLAY && turn_thread != self
            && (turn_thread || (waited && (commands_at_image > 0 || processing_is_job_active())));
        if (!claimed && !not_my_turn)
            break;
        waited = TRUE;
        g_cond_wait(&queue_cond, &queue_mutex);
    }
    if (!ended) {
        /* only a command has an end that gives it back */
        if (waited && (works_on_image || g_private_get(&commands_tls)))
            turn_thread = self;
        if (works_on_image) {
            commands_at_image++;
            g_private_set(&at_image_tls, GINT_TO_POINTER(1));
        }
    }
    g_mutex_unlock(&queue_mutex);
    return !ended;
}

gboolean processing_wait_for_other_script(void) {
    return wait_for_other_script(FALSE);
}

gboolean processing_image_command_begin(void) {
    return wait_for_other_script(TRUE);
}

void processing_image_command_end(void) {
    g_mutex_lock(&queue_mutex);
    if (g_private_get(&at_image_tls)) {
        g_private_set(&at_image_tls, NULL);
        commands_at_image--;
    }
    if (turn_thread == g_thread_self())
        turn_thread = NULL;
    g_cond_broadcast(&queue_cond);
    g_mutex_unlock(&queue_mutex);
}

/*****************************************************************************
*    C O R E   S U B M I S S I O N
*****************************************************************************/

/*
* processing_submit_job — submit a job to the processing queue.
*
* Returns TRUE if the job was successfully queued (or executed synchronously
* in the re-entrant case), FALSE if submission was rejected (e.g. Python
* reservation active when called from the GTK main thread).
*/
gboolean processing_submit_job(ProcessingFunc func, gpointer data) {
    g_return_val_if_fail(func != NULL, FALSE);

    /* ── Re-entrant call from the worker thread ─────────────────────── */
    /*
    * If we are already on the worker thread a new submission would deadlock
    * (the worker is busy executing us; it can't pick up the new job).
    * Run synchronously instead, then cache the result.
    */
    if (processing_in_worker_thread()) {
        pending_result       = func(data);
        pending_result_valid = TRUE;
        return TRUE;
    }

    /* ── Slot-reservation gate ───────────────────────────────────────── */
    /*
    * If the slot is reserved, block until it is released — unless we are on
    * the GTK main thread, where blocking would prevent idles from dispatching
    * and deadlock the worker.  In that case return FALSE and let the caller
    * handle the rejection (any owner blocks a GTK-main submission).
    *
    * Non-GTK background threads (script thread, Python thread, etc.) wait
    * here while SLOT_PYTHON holds the slot; this is safe because none of them
    * run the GTK main loop.  SLOT_REPLAY has an owner-aware admission rule
    * (background submissions from the replay's own conductor / launched script
    * pass through) added with the replay conductor.
    */
    if (processing_script_refuses(NULL) || refused_during_script() || refused_by_own_lock())
        return FALSE;
    if (g_main_context_is_owner(g_main_context_default())) {
        g_mutex_lock(&queue_mutex);
        gboolean reserved = (slot_owner != SLOT_FREE);
        g_mutex_unlock(&queue_mutex);
        if (reserved) {
            siril_log_warning(
                _("Processing thread is reserved; "
                  "cannot submit from GTK main thread.\n"));
            return FALSE;
        }
    } else {
        g_mutex_lock(&queue_mutex);
        for (;;) {
            if (caller_has_ended_locked()) {
                g_mutex_unlock(&queue_mutex);
                return FALSE;
            }
            if (slot_owner == SLOT_PYTHON) {
                g_cond_wait(&queue_cond, &queue_mutex);
                continue;
            }
            if (slot_owner == SLOT_REPLAY) {
                /* Admit the replay's own conductor and the one script it
                 * launched; every other background caller waits until the
                 * conductor releases (per-thread identity, no shared global). */
                if (replay_admits_self_locked())
                    break;
                g_cond_wait(&queue_cond, &queue_mutex);
                continue;
            }
            break;   /* SLOT_FREE */
        }
        g_mutex_unlock(&queue_mutex);
    }

    /* ── Build and queue the job ─────────────────────────────────────── */

    /* the job of a script: its next command comes after it */
    const script_kind_t kind = processing_script_kind();
    const gboolean must_wait = kind != NOT_A_SCRIPT;

    ProcessingJob *job = g_new0(ProcessingJob, 1);
    job->type           = PROCESSING_JOB_NORMAL;
    job->func           = func;
    job->data           = data;
    job->fire_and_forget = !must_wait;
    job->origin         = processing_origin();
    job->script_kind    = kind;

    if (must_wait) {
        g_mutex_init(&job->mutex);
        g_cond_init(&job->cond);
    }

    g_mutex_lock(&queue_mutex);
    g_queue_push_tail(&job_queue, job);
    /* Broadcast, not signal: queue_cond has heterogeneous waiters.  Besides the
     * worker, background callers park here in the reservation gate (a resident
     * script's cmd() while SLOT_REPLAY is held).  g_cond_signal could wake such
     * a parked stranger — which just re-checks and re-waits — leaving the worker
     * asleep and the job unprocessed, hanging the submitter.  All waiters
     * re-test their condition in a loop, so waking extras is harmless. */
    g_cond_broadcast(&queue_cond);
    g_mutex_unlock(&queue_mutex);

    /* ── Blocking path (script / python-command context) ─────────────── */

    if (must_wait) {
        /*
        * Block until the worker signals job->cond, and keep the result for
        * the next waiting_for_thread() call.
        */
        g_mutex_lock(&job->mutex);
        while (!job->completed)
            g_cond_wait(&job->cond, &job->mutex);
        g_mutex_unlock(&job->mutex);

        pending_result       = job->result;
        pending_result_valid = TRUE;
        processing_job_free(job);
    }

    /* Fire-and-forget path: job is now owned by the worker. */
    return TRUE;
}

/*****************************************************************************
*    C A N C E L L A T I O N   A N D   S T A T U S
*****************************************************************************/

void processing_request_cancel(void) {
    /* first, see the worker loop */
    if (processing_is_reserved_for_replay())
        g_atomic_int_set(&replay_cancel_flag, 1);
    g_atomic_int_set(&cancel_flag, 1);
}

/*
* processing_should_continue — FOR WORKER FUNCTIONS ONLY.
*
* Returns TRUE  -> no cancellation requested; keep processing frames.
* Returns FALSE -> cancellation was requested; abort the current job.
*
* Do not use this to test whether a job is currently active from outside a
* worker; use processing_is_job_active() for that purpose.
*/
gboolean processing_should_continue(void) {
    return g_atomic_int_get(&cancel_flag) == 0;
}

gint processing_use_count(void) {
    return g_atomic_int_get(&use_count);
}

gboolean processing_is_job_active(void) {
    return g_atomic_int_get(&job_active_flag) != 0;
}

void processing_command_begin(void) {
    g_private_set(&commands_tls, GINT_TO_POINTER(GPOINTER_TO_INT(g_private_get(&commands_tls)) + 1));
    g_atomic_int_inc(&commands_running);
}

void processing_command_end(void) {
    g_private_set(&commands_tls, GINT_TO_POINTER(GPOINTER_TO_INT(g_private_get(&commands_tls)) - 1));
    g_atomic_int_add(&commands_running, -1);
}

gboolean processing_is_used_by_another(void) {
    if (processing_in_worker_thread())
        return FALSE;
    g_mutex_lock(&queue_mutex);
    const slot_owner_t owner = slot_owner;
    const gboolean own = claimed_by_caller_locked();
    g_mutex_unlock(&queue_mutex);
    if (own)
        return FALSE;
    return owner != SLOT_FREE || processing_is_job_active() || g_atomic_int_get(&ends_pending)
        || g_atomic_int_get(&commands_running) > GPOINTER_TO_INT(g_private_get(&commands_tls))
        || (com.script && processing_script_kind() != COMMAND_SCRIPT);
}

gboolean processing_in_worker_thread(void) {
    return g_private_get(&worker_tls) != NULL;
}

void processing_mark_python_comm_thread(void) {
    processing_mark_python_comm_thread_of(GINT_TO_POINTER(1));
}

void processing_mark_python_comm_thread_of(gpointer script) {
    g_private_set(&python_comm_tls, script);
}

gpointer processing_origin(void) {
    return processing_in_worker_thread() ? current_job_origin
                                         : g_private_get(&python_comm_tls);
}

gboolean processing_is_used_by(gpointer script) {
    if (!script)
        return FALSE;
    g_mutex_lock(&queue_mutex);
    const gboolean claimed = slot_owner == SLOT_PYTHON && python_claimer == script;
    g_mutex_unlock(&queue_mutex);
    return claimed || g_atomic_pointer_get(&current_job_origin) == script;
}

gboolean processing_current_job_from_python(void) {
    /* Meaningful only inside a job.  Outside the worker thread there is no
     * "current job", so answer FALSE rather than exposing a stale value. */
    if (!processing_in_worker_thread())
        return FALSE;
    return current_job_origin != NULL;
}

/*****************************************************************************
*    P Y T H O N   R E S E R V A T I O N
*****************************************************************************/

int claim_thread_for_python(void) {
    /*
    * In the new design com.thread is never set (the worker thread is an
    * internal implementation detail).  We gate purely on job_active_flag and
    * the queue being empty.
    */
    if (gui_iface.is_dialog_open()) {
        siril_log_warning(
            _("A Siril image processing dialog is open. "
              "It must be closed before Python can claim the processing thread.\n"));
        return 2;
    }

    g_mutex_lock(&queue_mutex);

    /* The replay conductor already holds the slot exclusively on this
     * script's behalf, so a claim from the replayed script is a no-op success:
     * exclusivity is guaranteed and slot_owner stays SLOT_REPLAY (only the
     * conductor releases it).  Its matching release is likewise a no-op. */
    if (slot_owner == SLOT_REPLAY && g_thread_self() == replay_script_thread) {
        g_mutex_unlock(&queue_mutex);
        return 0;
    }

    if (slot_owner != SLOT_FREE) {
        siril_log_warning(_("Processing thread is already reserved.\n"));
        g_mutex_unlock(&queue_mutex);
        return 1;
    }

    /*
    * Wait until any running job finishes and the pending queue drains.
    * The worker broadcasts queue_cond after each job completes (with
    * job_active_flag already cleared), so this wakes reliably.  A command of
    * another script that has looked at the image has to end first, too.
    */
    while (slot_owner == SLOT_FREE && (g_atomic_int_get(&job_active_flag) ||
        !g_queue_is_empty(&job_queue) || commands_at_image > 0 || turn_thread)) {
        g_cond_wait(&queue_cond, &queue_mutex);
    }
    if (slot_owner != SLOT_FREE) {   /* somebody else was faster */
        siril_log_warning(_("Processing thread is already reserved.\n"));
        g_mutex_unlock(&queue_mutex);
        return 1;
    }

    slot_owner = SLOT_PYTHON;
    python_claimer = processing_origin();
    g_atomic_int_inc(&use_count);
    g_mutex_unlock(&queue_mutex);
    gui_iface.set_busy(TRUE);
    gui_iface.preview_op_begin();
    return 0;
}

void python_releases_thread(void) {
    gboolean released = FALSE;
    g_mutex_lock(&queue_mutex);
    if (slot_owner == SLOT_PYTHON) {
        slot_owner = SLOT_FREE;
        python_claimer = NULL;
        released = TRUE;
    }
    /* A release from the replay's script (slot_owner == SLOT_REPLAY) is the
     * no-op counterpart to its no-op claim: leave the reservation and the busy
     * state to the conductor. */
    g_cond_broadcast(&queue_cond);   /* unblock any threads waiting in
                                        processing_submit_job              */
    g_mutex_unlock(&queue_mutex);
    if (released) {
        gui_iface.preview_op_end(TRUE);
        gui_iface.set_busy(FALSE);
    }
}

/* The user is who asks if no script is behind the calling thread.  A thread that
 * may wait is not refused here, it waits for its turn when it submits its job. */
gboolean processing_script_refuses(const char *what) {
    if (processing_in_worker_thread() || processing_origin() ||
        !g_main_context_is_owner(g_main_context_default()) ||
        !processing_is_reserved_for_python())
        return FALSE;
    siril_log_error(_("%s cannot be done while a script is using the image: "
                      "wait until the script has finished with it, or stop the script\n"),
                    what ? what : _("This operation"));
    return TRUE;
}

gboolean processing_is_reserved_for_python(void) {
    g_mutex_lock(&queue_mutex);
    gboolean reserved = (slot_owner == SLOT_PYTHON);
    g_mutex_unlock(&queue_mutex);
    return reserved;
}

/*****************************************************************************
*    N D E   R E P L A Y   R E S E R V A T I O N
*****************************************************************************/

gboolean replay_reserve_slot(void) {
    /*
    * Atomically reserve the slot for an NDE replay if — and only if — nothing
    * else holds or is running it.  Unlike claim_thread_for_python this does
    * not wait: an edit issued while a job or another reservation is active is
    * refused (matching the historic start_in_new_thread busy guard), and the
    * caller reports "stop it first".  Identity is bound separately by the
    * conductor thread via replay_bind_conductor().
    */
    g_mutex_lock(&queue_mutex);
    if (slot_owner != SLOT_FREE ||
        g_atomic_int_get(&job_active_flag) ||
        !g_queue_is_empty(&job_queue)) {
        g_mutex_unlock(&queue_mutex);
        return FALSE;
    }
    slot_owner = SLOT_REPLAY;
    replay_conductor_thread = NULL;   /* bound by the conductor */
    replay_script_thread = NULL;
    g_mutex_unlock(&queue_mutex);
    /* The off-worker conductor never passes through the worker's per-job
     * cancel_flag reset, so clear it here (as reserve_thread does): a stale
     * cancel from a prior aborted op would otherwise abort the replay on its
     * first processing_should_continue() check. */
    g_atomic_int_set(&replay_cancel_flag, 0);
    g_atomic_int_set(&cancel_flag, 0);
    gui_iface.set_busy(TRUE);
    return TRUE;
}

void replay_bind_conductor(void) {
    /* Called by the conductor thread as its first action, before it runs any
     * chain work, so its own re-entrant submissions (should a Tier-A op submit
     * a sub-job) are admitted by the SLOT_REPLAY gate. */
    g_mutex_lock(&queue_mutex);
    replay_conductor_thread = g_thread_self();
    g_mutex_unlock(&queue_mutex);
}

void replay_release_slot(void) {
    /* as at the end of a job: the idle that the replay has added comes first */
    const gboolean has_end_idle = !com.headless && processing_script_kind() == NOT_A_SCRIPT;
    if (has_end_idle)
        g_atomic_int_inc(&ends_pending);
    g_mutex_lock(&queue_mutex);
    if (slot_owner == SLOT_REPLAY) {
        slot_owner = SLOT_FREE;
        replay_conductor_thread = NULL;
        replay_script_thread = NULL;
        g_atomic_int_set(&replay_cancel_flag, 0);
    }
    g_cond_broadcast(&queue_cond);   /* wake GUI / other-script waiters */
    g_mutex_unlock(&queue_mutex);
    if (has_end_idle)
        g_idle_add(end_is_done, NULL);
    gui_iface.set_busy(FALSE);
}

void processing_register_replay_script(GThread *comm_thread) {
    g_mutex_lock(&queue_mutex);
    replay_script_thread = comm_thread;
    g_mutex_unlock(&queue_mutex);
}

void processing_unregister_replay_script(void) {
    g_mutex_lock(&queue_mutex);
    replay_script_thread = NULL;
    /* The joined comm GThread's address must never match a future thread's;
     * cleared here, before the join in the launch path frees it. */
    g_cond_broadcast(&queue_cond);
    g_mutex_unlock(&queue_mutex);
}

gboolean processing_is_reserved_for_replay(void) {
    g_mutex_lock(&queue_mutex);
    gboolean reserved = (slot_owner == SLOT_REPLAY);
    g_mutex_unlock(&queue_mutex);
    return reserved;
}

gboolean processing_is_replay_conductor(void) {
    g_mutex_lock(&queue_mutex);
    gboolean self = slot_owner == SLOT_REPLAY &&
        replay_conductor_thread == g_thread_self();
    g_mutex_unlock(&queue_mutex);
    return self;
}

/*****************************************************************************
*    C O M P A T I B I L I T Y   W R A P P E R S
*****************************************************************************/

gboolean start_in_new_thread(ProcessingFunc func, gpointer data) {
    /*
    * Re-entrant submissions (from within a running job) bypass all guards:
    * processing_submit_job will run func() synchronously in that case.
    *
    * An admitted replay identity (the off-worker conductor or the one script
    * it launched, while SLOT_REPLAY is held) is likewise a re-entrant caller of
    * the reserved slot: it must NOT trip the busy guard nor pre-claim
    * job_active_flag.  A *stranger* (an unrelated resident script's cmd())
    * parks in the submit gate holding job_active_flag; without this bypass its
    * held flag would refuse the replay's own submission — a deadlock-class
    * hole.  The gate admits the identity and the worker sets the flag on
    * pickup, so the claim here is both unnecessary and harmful.
    */
    g_mutex_lock(&queue_mutex);
    gboolean replay_admitted = replay_admits_self_locked();
    g_mutex_unlock(&queue_mutex);

    /* before the slot is marked active, and before the busy state is touched */
    if (processing_script_refuses(NULL) || refused_during_script() || refused_by_own_lock())
        return FALSE;

    if (!processing_in_worker_thread() && !replay_admitted) {

        /* a command that waits for the lock of another script does not count as active */
        if (!processing_wait_for_other_script())
            return FALSE;

        /* ── Busy guard ──────────────────────────────────────────────────
        *
        * In the old design start_in_new_thread refused to start if
        * com.run_thread was set.  We restore that invariant: only one job
        * may be active at a time from the perspective of the external API.
        * This prevents rapid GUI triggers (e.g. multiple menu clicks) from
        * stacking up jobs that operate on the same gfit with arguments
        * captured at different points in time, producing dimension
        * mismatches and corrupted state in the worker (manifests as
        * "unknown interpolation type" from OpenCV for rotation jobs).
        *
        * We test job_active_flag rather than the queue length because a
        * queued-but-not-yet-started job is just as problematic as one
        * already running.  Tested and set in one step, before the job reaches
        * the worker: the worker will set it again, which is harmless.
        */
        if (!g_atomic_int_compare_and_exchange(&job_active_flag, 0, 1)) {
            siril_log_warning(_("The processing thread is busy, stop it first.\n"));
            return FALSE;
        }
    }

    if (!com.headless)
        gui_iface.set_busy(TRUE);

    if (!add_child(PROCESSING_THREAD_PSEUDO_PID, INT_PROC_THREAD,
                   "Siril processing thread"))
        siril_log_warning(_("Warning: failed to add processing thread to child list\n"));

    /*
    * Submit the job.  processing_submit_job handles the slot-reservation
    * gate internally — we do NOT duplicate that check here to avoid a
    * TOCTOU race (checking slot_owner, releasing the mutex, then having
    * processing_submit_job re-check under the same mutex).
    *
    * If submission fails, we must clean up the state we just acquired so
    * that the processing system is not left in a permanently broken state.
    */
    if (!processing_submit_job(func, data)) {
        if (!processing_in_worker_thread() && !replay_admitted)
            unreserve_thread();   /* wakes those who wait for the end of the job */
        if (!com.headless)
            gui_iface.set_busy(FALSE);
        remove_child_from_children(PROCESSING_THREAD_PSEUDO_PID);
        return FALSE;
    }

    return TRUE;
}

gboolean start_in_reserved_thread(ProcessingFunc func, gpointer data) {
    /*
    * The caller has already claimed the active slot via reserve_thread(), which
    * sets job_active_flag = 1.  We must NOT delegate to start_in_new_thread()
    * because that function's busy guard tests processing_is_job_active() and
    * would immediately reject the submission with "The processing thread is
    * busy" — even though the reservation was made legitimately.
    *
    * Instead we reproduce the submission path from start_in_new_thread while
    * skipping only that guard.  The slot-reservation gate is handled
    * inside processing_submit_job, avoiding a TOCTOU race.
    */

    if (!com.headless)
        gui_iface.set_busy(TRUE);

    if (!add_child(PROCESSING_THREAD_PSEUDO_PID, INT_PROC_THREAD,
                   "Siril processing thread"))
        siril_log_warning(_("Warning: failed to add processing thread to child list\n"));

    /* job_active_flag is already 1 from reserve_thread(); no need to set it
     * again.  The worker sets it once more before executing, which is harmless. */
    if (!processing_submit_job(func, data)) {
        if (!com.headless)
            gui_iface.set_busy(FALSE);
        remove_child_from_children(PROCESSING_THREAD_PSEUDO_PID);
        return FALSE;
    }

    return TRUE;
}

gpointer waiting_for_thread(void) {
    gpointer result = NULL;

    /* ── Fast path: result cached by a prior blocking submit ─────────── */
    /*
    * In script / python-command context, start_in_new_thread already blocked
    * until the job finished, and kept its result.  This doesn't
    * block, so it comes before the guard below: siril-cli runs its scripts in
    * the main thread, and has to know that a command failed.
    */
    if (pending_result_valid) {
        result               = pending_result;
        pending_result       = NULL;
        pending_result_valid = FALSE;
        goto strip_and_return;
    }

    /* ── Guard: never block the GTK main thread ──────────────────────── */
    /*
    * If called from the GTK main thread a running fire-and-forget job may
    * itself need the GTK main thread to dispatch an idle via
    * execute_idle_and_wait_for_it.  Blocking here would deadlock.
    *
    * In practice, the CMD_NOTIFY_GFIT_MODIFIED path in execute_command only
    * calls waiting_for_thread() for commands that modify gfit synchronously
    * (no thread), so no job is in flight and the fast-path below returns 0
    * immediately anyway.  The guard is a safety net for any future caller.
    *
    * It must not apply in headless mode: siril-cli runs scripts in its main
    * thread, where there are no GTK idles to wait for, and needs the result of
    * the job to stop the script if a command fails.
    */
    if (!com.headless && g_main_context_is_owner(g_main_context_default()))
        return GINT_TO_POINTER(0);

    g_mutex_lock(&queue_mutex);

    /* ── Slow path: fire-and-forget job may still be running ──────────── */
    /*
    * This path is taken when waiting_for_thread() is called from a non-GTK
    * background thread (e.g. the processcommand wait_for_completion path
    * with com.python_command=FALSE but wait_for_completion=TRUE) and the job
    * was submitted fire-and-forget.  We wait on queue_cond, which the worker
    * broadcasts after every job completion.
    *
    * IMPORTANT: If a new job starts between the fast-path check above and
    * entering this loop, we may end up waiting for the wrong job.
    *
    * NOTE: the result of a fire-and-forget job is NOT recoverable here and
    * this function will return 0.  All command-path callers that need the
    * return value must ensure they submit via a blocking
    * context (com.script = TRUE or com.python_command = TRUE) so that the
    * fast path above is taken instead.
    */
    while (active_job_running)
        g_cond_wait(&queue_cond, &queue_mutex);
    g_mutex_unlock(&queue_mutex);

strip_and_return:
    /* Strip CMD_NOTIFY_GFIT_MODIFIED from the job's return value, matching
    * the behaviour of the old g_thread_join-based implementation.          */
    return GINT_TO_POINTER(GPOINTER_TO_INT(result) & ~CMD_NOTIFY_GFIT_MODIFIED);
}

void stop_processing_thread(void) {
    /*
    * In the old design this function joined com.thread, which was the source
    * of the intermittent deadlock (the worker would call it while blocked in
    * execute_idle_and_wait_for_it, causing a self-join via the GTK idle).
    *
    * In the new design the persistent worker thread is never stopped between
    * jobs.  This function's only responsibilities are:
    *   1. Signal cancellation so the running job aborts its frame loop.  Not
    *      during a replay: this is also how every job ends, at once or in an
    *      idle that runs later, and the end of a command of a replayed script
    *      must not cancel the replay.  Who stops something for the user calls
    *      processing_request_cancel() too.
    *   2. Remove the processing-thread entry from the child list.
    *   3. Reset the wait cursor.
    *
    * All three operations are non-blocking and safe to call from any thread,
    * including the worker itself (end_generic is called from within jobs in
    * the !run_idle / script-mode fallback path).
    */
    if (!processing_is_reserved_for_replay())
        processing_request_cancel();
    remove_child_from_children(PROCESSING_THREAD_PSEUDO_PID);
    if (!com.headless) {
        gui_iface.set_busy(FALSE);
        if (!com.script)
            gui_iface.console_clear_status();
    }
}

void processing_set_post_job_callback(GSourceFunc cb) {
	post_job_callback = cb;
}

gboolean reserve_thread(void) {
    /*
    * Atomically claim the active slot for a short synchronous operation.
    * Returns FALSE if already active (another job or reservation in progress).
    *
    * Also clears cancel_flag, mirroring what the worker does at the start of
    * each queued job.  This matters for synchronous callers (compositing
    * alignment, etc.) that call generic_sequence_worker directly with
    * already_in_a_thread=TRUE: those use processing_should_continue() to poll
    * for abort, so a stale cancel_flag left by a previous
    * stop_processing_thread() call would cause them to terminate immediately
    * on the first frame.
    */
    if (!g_atomic_int_compare_and_exchange(&job_active_flag, 0, 1))
        return FALSE;
    g_atomic_int_set(&cancel_flag, 0);
    return TRUE;
}

void unreserve_thread(void) {
    g_atomic_int_set(&job_active_flag, 0);
    /* Broadcast so claim_thread_for_python waiters can re-evaluate. */
    g_mutex_lock(&queue_mutex);
    g_cond_broadcast(&queue_cond);
    g_mutex_unlock(&queue_mutex);
}

gboolean end_generic(gpointer arg G_GNUC_UNUSED) {
    stop_processing_thread();
    return FALSE;
}

/*
 * cancel_and_wait_for_preview  — FOR GUI PREVIEW CANCEL PATHS ONLY.
 *
 * Sets the cancel flag then spins, pumping the GTK main loop, until the
 * active job finishes.  Safe to call from the GTK main thread because
 * preview jobs use siril_add_idle (asynchronous) for their cleanup and
 * never call execute_idle_and_wait_for_it, so they do not need the main
 * thread to complete.
 *
 * Do NOT use for jobs that call execute_idle_and_wait_for_it — those
 * would deadlock if the main thread is blocked here.
 *
 * Memory ordering: g_atomic_int_get() provides acquire semantics, which is
 * sufficient for the boolean job_active_flag.  The worker sets this flag to
 * 0 (release) before broadcasting queue_cond, establishing a happens-before
 * relationship that ensures the worker's side effects are visible once this
 * loop exits.
 */
void cancel_and_wait_for_preview(void) {
    if (!processing_is_job_active())
        return;
    processing_request_cancel();
    /* Pump the GTK main loop (non-blocking iterations) while the worker
     * finishes.  The worker does not need the main thread; we add a brief
     * sleep to avoid spinning 100% CPU. */
    while (processing_is_job_active()) {
        if (g_main_context_pending(g_main_context_default()))
            g_main_context_iteration(g_main_context_default(), FALSE);
        else
            g_usleep(1000); /* 1 ms */
    }
}

/*
 * start_and_wait_from_main_thread  — submit a job and block until done.
 *
 * Intended for the rare case where GUI code (running on the GTK main thread)
 * must submit a synchronous job and read back its return value.  The job
 * MUST NOT call execute_idle_and_wait_for_it internally, or a deadlock will
 * result.  (For generic_sequence_worker called from GUI context, the worker
 * uses siril_add_idle — asynchronous — so blocking here is safe.)
 *
 * Returns FALSE if the job could not be started (same semantics as
 * start_in_new_thread).
 *
 * Memory ordering: see cancel_and_wait_for_preview for the acquire/release
 * relationship between job_active_flag and queue_cond.
 */
gboolean start_and_wait_from_main_thread(ProcessingFunc func, gpointer data) {
    if (!start_in_new_thread(func, data))
        return FALSE;
    /* Pump the GTK main loop while the worker finishes. */
    while (processing_is_job_active()) {
        if (g_main_context_pending(g_main_context_default()))
            g_main_context_iteration(g_main_context_default(), FALSE);
        else
            g_usleep(1000);
    }
    return TRUE;
}
