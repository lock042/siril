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
 * Several Python scripts are open at once, and the user works meanwhile: whose
 * step is it, on which layer, and at which place in the history?
 *
 * Expected, by the maintainer's decision for scripts that run together: each
 * change of a script is a step with the name of that script, on the layer it
 * changed, in the order of the changes; what the user does between is the user's
 * step. From NDE.rst, "Tier C": a script that changes nothing, or puts back what
 * it changed, has no step, and a script by itself has one step for its whole
 * run. From its "Data model": the history describes the current pixels.
 * Consecutive steps of the same script on a layer count as one here, so that
 * it is left open how many there are, unless the test is about their number.
 *
 * Real processes are started with execute_python_script(), but with a small
 * client in plain Python instead of sirilpy, so that no module is needed. It does
 * what the test tells it. The pixels expected are calculated in this file.
 */

#include <criterion/criterion.h>
#include <fcntl.h>
#include <glib/gstdio.h>
#include <gsl/gsl_errno.h>
#include <poll.h>
#include <sys/stat.h>
#include <unistd.h>

#include "algos/siril_random.h"
#include "core/command_line_processor.h"
#include "core/icc_profile.h"
#include "core/nde/nde_history.h"
#include "core/processing.h"
#include "core/proto.h"
#include "io/sequence.h"
#include "io/siril_pythonmodule.h"
#include "tests/flis_test_helpers.h"

cominfo com;
fits *gfit;

#define W 32
#define H 24
#define N (W * H)
#define TIMEOUT 40
#define MAX_CHANGES 64

/* Script A computes 0.5 x + 0.1 and B 0.75 x + 0.05: neither can be exchanged with
 * the other one or with a multiplication without changing the result. */
static const char client[] =
"import array, mmap, os, socket, struct, sys, _posixshmem\n"
"me = os.path.basename(sys.argv[0])[4]\n"
"a, b = (0.5, 0.1) if me == 'A' else (0.75, 0.05)\n"
"where = os.path.dirname(sys.argv[0])\n"
"orders = open(f'{where}/{me}.in')\n"
"answers = open(f'{where}/{me}.out', 'w')\n"
"sock = socket.socket(socket.AF_UNIX); sock.connect(os.environ['MY_SOCKET'])\n"
"def receive(n):\n"
"    r = b''\n"
"    while len(r) < n:\n"
"        x = sock.recv(n - len(r))\n"
"        if not x: raise EOFError\n"
"        r += x\n"
"    return r\n"
"def request(command, payload=b''):\n"
"    sock.sendall(struct.pack('!Bi', command, len(payload)) + payload)\n"
"    status, n = struct.unpack('!BI', receive(5)); r = receive(n)\n"
"    if status: raise RuntimeError(f'request {command}: {r}')\n"
"    return r\n"
"def shared(info):\n"
"    size, kind, w, h, c, name = struct.unpack('Qiiii256s', info)\n"
"    fd = _posixshmem.shm_open(name.split(b'\\0')[0].decode(), os.O_RDWR, mode=0o600)\n"
"    m = mmap.mmap(fd, size); os.close(fd)\n"
"    return m, w, h, c, name\n"
"def read():\n"
"    global shape\n"
"    info = request(GET_PIXELDATA, bytes(2)); m, *shape, name = shared(info)\n"
"    x = array.array('f', m[:]); m.close(); request(RELEASE_SHM, info); return x\n"
"def write(x):\n"
"    info = request(REQUEST_SHM, struct.pack('!Q', 4 * len(x))); m, *_, name = shared(info)\n"
"    m[:] = x.tobytes(); m.close()\n"
"    request(SET_PIXELDATA, struct.pack('!IIIIQ256s', *shape, 1, 4 * len(x), name))\n"
"    try: request(RELEASE_SHM, info)\n"
"    except RuntimeError: pass\n"
"def command(line):\n"
"    r = struct.unpack('!i', request(SEND_COMMAND, line.encode() + b'\\0'))[0]\n"
"    if r not in (0, NO_WAIT): raise RuntimeError(f'{line}: {r}')\n"
"def work(x): return array.array('f', [a * v + b for v in x])\n"
"class lock:\n"
"    def __enter__(s): request(CLAIM_THREAD)\n"
"    def __exit__(s, *e): request(RELEASE_THREAD)\n"
"before = None\n"
"def do(o):\n"
"    global before\n"
"    if o == 'w':\n"
"        with lock(): write(work(read()))\n"
"    elif o == 'c': command('fmul 0.5')\n"
"    elif o == 'r': read()\n"
"    elif o == 'l':\n"
"        with lock(): read()\n"
"    elif o == 's':\n"
"        with lock(): write(read())\n"
"    elif o == 'p':\n"
"        with lock():\n"
"            if before is None: before = read()\n"
"            write(work(before))\n"
"    elif o == 'b':\n"
"        with lock(): write(before)\n"
"        before = None\n"
"    elif o == 'o':\n"
"        with lock():\n"
"            x = read(); write(work(x)); write(x)\n"
"    elif o == 'h': request(CLAIM_THREAD); write(work(read()))\n"
"    elif o in '12': command('flis_active_layer ' + o)\n"
"print(os.getpid(), file=answers, flush=True)\n"
"while True:\n"
"    o = orders.readline().strip()\n"
"    if o in ('', '-'): break\n"
"    if o == '!': raise SystemExit('the script fails, as the test wants')\n"
"    try: do(o); r = 'ok'\n"
"    except Exception as e: r = 'failed: ' + repr(e)\n"
"    print(r, file=answers, flush=True)\n"
"sock.close()\n";

/* ---- the document and the calculation -------------------------------- */

struct change {
	char who;               /* 'A', 'B' or 'U' for the user */
	float coeff;            /* of the user's multiplication */
	gboolean fixed;         /* the pixels were put there, not calculated */
	gboolean by_command;    /* a script's multiplication by 0.5 */
	float after[N];
};
static struct layer {
	float start[N];
	struct change log[MAX_CHANGES];
	int n;
	char loose[MAX_CHANGES + 1]; /* the steps, with those of changes put back */
} lay[3];               /* by layer id: 1 and 2 */
static struct { GThread *thread; int in, out; GPid pid; float before[N]; gboolean previewing; } script[2];
static gchar *folder;
static const char *what;        /* for the messages: the actions of the test */

static const float *now(const struct layer *l) {
	return l->n ? l->log[l->n - 1].after : l->start;
}

static void compute(const struct change *c, const float *in, float *out) {
	for (int i = 0; i < N; i++) {
		if (c->who == 'U')
			out[i] = in[i] * c->coeff;
		else if (c->by_command)
			out[i] = in[i] * 0.5f;
		else if (c->who == 'A')
			out[i] = (float)(0.5 * in[i] + 0.1);
		else
			out[i] = (float)(0.75 * in[i] + 0.05);
	}
}

static gboolean alike(const float *a, const float *b) {
	for (int i = 0; i < N; i++)
		if (fabsf(a[i] - b[i]) > 1e-6f)
			return FALSE;
	return TRUE;
}

static void add_token(char *s, char who) {
	size_t n = strlen(s);
	if (who == 'U' || !n || s[n - 1] != who) {
		s[n] = who;
		s[n + 1] = '\0';
	}
}

/* @put: pixels written as they are; NULL: calculated from the present ones */
static void changed(struct layer *l, char who, float coeff, const float *put, gboolean by_command) {
	cr_assert_lt(l->n, MAX_CHANGES);
	struct change *c = &l->log[l->n];
	*c = (struct change){ .who = who, .coeff = coeff, .fixed = put != NULL, .by_command = by_command };
	if (put)
		memcpy(c->after, put, sizeof(c->after));
	else
		compute(c, now(l), c->after);
	l->n++;
	add_token(l->loose, who);
	if (who == 'U')
		return;
	/* The net effect of a script is what counts, as long as nobody else
	 * changed the layer in between. */
	int first = l->n;
	while (first > 0 && l->log[first - 1].who == who)
		first--;
	if (alike(first ? l->log[first - 1].after : l->start, c->after))
		l->n = first;
}

static void setup(void) {
	flis_test_init_com();
	siril_initialize_rng();
	gsl_set_error_handler_off();
	com.headless = TRUE;
	com.script = FALSE;
	com.pref.ext = g_strdup(".fit");
	com.pref.nde_cache_mb = 256;
	com.pref.mem_mode = RATIO;
	com.pref.memory_ratio = 0.5;
	com.wd = g_strdup(g_get_tmp_dir());
	initialize_sequence(&com.seq, TRUE);
	processing_system_init();
	com.uniq->filename = g_strdup("document");
	com.uniq->canvas_w = W;
	com.uniq->canvas_h = H;
	for (int k = 1; k <= 2; k++) {
		fits *f = flis_test_make_mono_fits(W, H, 0.f);
		for (int i = 0; i < N; i++)
			f->fdata[i] = lay[k].start[i] = 0.2f * k + 0.0002f * i;
		cr_assert_eq(flis_test_add_layer(f, k == 1 ? "one" : "two")->item_id, k);
	}

	/* The environment of the scripts: the python of the system in place of
	 * the one that siril installs for the user, which must stay untouched and
	 * needs the network. The folder "siril" is a file, so that siril's own
	 * installation stops at once; the version says that python is ready. */
	folder = g_dir_make_tmp("siril_scripts_XXXXXX", NULL);
	cr_assert_not_null(folder);
	gchar *data = g_build_filename(folder, "siril", NULL);
	gchar *bin = g_build_filename(folder, "venv", "bin", NULL);
	gchar *python = g_find_program_in_path("python3");
	gchar *link = g_build_filename(bin, "python3", NULL);
	gchar *venv = g_build_filename(folder, "venv", NULL);
	if (!python)
		cr_skip_test("no python3");
	cr_assert(g_file_set_contents(data, "", -1, NULL));
	cr_assert_eq(g_mkdir_with_parents(bin, 0700), 0);
	cr_assert_eq(symlink(python, link), 0);
	g_setenv("XDG_DATA_HOME", folder, TRUE);
	g_setenv("VIRTUAL_ENV", venv, TRUE);
	com.python_version = (version_number){ .major_version = 1 };
	g_free(data); g_free(bin); g_free(python); g_free(link); g_free(venv);

	gchar *text = g_strdup_printf("SEND_COMMAND, GET_PIXELDATA, RELEASE_SHM, SET_PIXELDATA, CLAIM_THREAD, "
			"RELEASE_THREAD, REQUEST_SHM, NO_WAIT = %d, %d, %d, %d, %d, %d, %d, %d\n%s",
			CMD_SEND_COMMAND, CMD_GET_PIXELDATA, CMD_RELEASE_SHM, CMD_SET_PIXELDATA, CMD_CLAIM_THREAD,
			CMD_RELEASE_THREAD, CMD_REQUEST_SHM, CMD_NO_WAIT, client);
	for (int k = 0; k < 2; k++) {
		gchar *path = g_strdup_printf("%s/tool%c.py", folder, 'A' + k);
		cr_assert(g_file_set_contents(path, text, -1, NULL));
		g_free(path);
	}
	g_free(text);
}

static void teardown(void) {
	processing_system_shutdown();
	flis_test_cleanup_com();
	const char *files[] = { "siril", "venv/bin/python3", "venv/bin", "venv", "toolA.py", "toolB.py",
		"A.in", "A.out", "B.in", "B.out" };
	for (guint i = 0; i < G_N_ELEMENTS(files); i++) {
		gchar *path = g_build_filename(folder, files[i], NULL);
		if (g_file_test(path, G_FILE_TEST_IS_SYMLINK) || !g_file_test(path, G_FILE_TEST_IS_DIR))
			g_unlink(path);
		else
			g_rmdir(path);
		g_free(path);
	}
	g_rmdir(folder);
}

TestSuite(nde_scripts_together, .init = setup, .fini = teardown, .timeout = TIMEOUT);

/* ---- the scripts ----------------------------------------------------- */

static void wait_for_job(void) {
	while (processing_is_job_active() || processing_is_reserved_for_replay())
		g_usleep(500);
	waiting_for_thread();
	while (g_main_context_iteration(NULL, FALSE));
}

static gpointer run_script(gpointer path) {
	execute_python_script(path, TRUE, TRUE, NULL, FALSE, FALSE, FALSE, FALSE);
	return NULL;
}

static void answer(int k, char *text, size_t size) {
	size_t n = 0;
	gint64 end = g_get_monotonic_time() + 10 * G_USEC_PER_SEC;
	while (n < size - 1 && !(n && text[n - 1] == '\n')) {
		struct pollfd p = { .fd = script[k].out, .events = POLLIN };
		cr_assert_lt(g_get_monotonic_time(), end, "%s: script %c does not answer", what, 'A' + k);
		if (poll(&p, 1, 100) == 1 && read(script[k].out, text + n, 1) == 1)
			n++;
	}
	text[n ? n - 1 : 0] = '\0';
}

static void start(int k) {
	gchar *in = g_strdup_printf("%s/%c.in", folder, 'A' + k);
	gchar *out = g_strdup_printf("%s/%c.out", folder, 'A' + k);
	cr_assert(!mkfifo(in, 0600) && !mkfifo(out, 0600));
	script[k].in = open(in, O_RDWR | O_CLOEXEC);
	script[k].out = open(out, O_RDWR | O_NONBLOCK | O_CLOEXEC);
	g_free(in);
	g_free(out);
	script[k].thread = g_thread_new("script", run_script, g_strdup_printf("%s/tool%c.py", folder, 'A' + k));
	char text[200];
	answer(k, text, sizeof(text));
	script[k].pid = atoi(text);
	cr_assert_gt(script[k].pid, 0, "script %c did not start: %s", 'A' + k, text);
}

static void tell(int k, char order) {
	char line[2] = { order, '\n' };
	cr_assert_eq(write(script[k].in, line, 2), 2);
}

static void ended(int k) {
	g_thread_join(script[k].thread);
	script[k].thread = NULL;
	wait_for_job();
}

static void script_does(char name, char order) {
	int k = name - 'A';
	if (order == '+') {
		start(k);
		return;
	}
	cr_assert_not_null(script[k].thread, "error in the test: script %c is not open", name);
	if (order == '-' || order == '!') {
		tell(k, order);
		ended(k);
		return;
	}
	if (order == 'k') {     /* the user stops it: "Stop" in the main window */
		kill_child_process(script[k].pid, FALSE);
		ended(k);
		return;
	}
	struct layer *l = &lay[flis_active_layer()->item_id];
	char text[500];
	tell(k, order);
	answer(k, text, sizeof(text));
	cr_assert_str_eq(text, "ok", "%s: %c%c %s", what, name, order, text);
	wait_for_job();
	switch (order) {
		case 'w':
		case 'h':
			changed(l, name, 0.f, NULL, FALSE);
			break;
		case 'c':
			changed(l, name, 0.f, NULL, TRUE);
			break;
		case 'p': {
			if (!script[k].previewing)
				memcpy(script[k].before, now(l), sizeof(script[k].before));
			script[k].previewing = TRUE;
			struct change c = { .who = name };
			float x[N];
			compute(&c, script[k].before, x);
			changed(l, name, 0.f, x, FALSE);
			break;
		}
		case 'b':
			changed(l, name, 0.f, script[k].before, FALSE);
			script[k].previewing = FALSE;
			break;
	}
}

/* ---- the user -------------------------------------------------------- */

static float next_coeff;

static void select_layer(gint id) {
	gchar *line = g_strdup_printf("flis_active_layer %d", id);
	cr_assert_eq(processcommand(line, TRUE), 0);
	g_free(line);
	wait_for_job();
}

static gboolean shows(gint id, const float *x) {
	return alike(flis_layer_get_by_id(id)->fit->fdata, x);
}

/* The user multiplies the active layer. Siril may refuse it while a script is open. */
static void multiply(void) {
	gint id = flis_active_layer()->item_id;
	gchar *line = g_strdup_printf("fmul %.2f", next_coeff);
	processcommand(line, TRUE);
	g_free(line);
	wait_for_job();
	if (!shows(id, now(&lay[id])))
		changed(&lay[id], 'U', next_coeff, NULL, FALSE);
	else
		cr_log_warn("%s: the step of the user was refused", what);
	next_coeff -= 0.05f;
}

struct steps {
	int n;
	char who[MAX_CHANGES + 1];     /* one letter for each record */
	gint64 id[MAX_CHANGES];
	float coeff[MAX_CHANGES];
};

/* The records of a layer. '?': neither a step of the user nor of a known script. */
static struct steps history(gint id) {
	struct steps s = { 0 };
	guint live = 0;
	GPtrArray *all = nde_history_snapshot_all(&live);
	for (guint i = 0; all && i < live; i++) {
		const nde_record *r = g_ptr_array_index(all, i);
		if (!nde_record_writes_item(r, id) || g_str_has_prefix(r->op_id, "layer.")
				|| g_str_has_prefix(r->op_id, "image.") || g_str_has_prefix(r->op_id, "canvas."))
			continue;
		cr_assert_lt(s.n, MAX_CHANGES);
		gchar *text = g_strdup_printf("%s %s", r->summary ? r->summary : "", r->params ? r->params : "");
		gboolean a = strstr(text, "toolA.py") != NULL, b = strstr(text, "toolB.py") != NULL;
		const char *coeff = r->params ? strstr(r->params, "coeff=") : NULL;
		char who = '?';
		if (a != b)
			who = a ? 'A' : 'B';
		else if (!a && !strcmp(r->op_id, "arith.fmul") && coeff)
			who = 'U';
		s.who[s.n] = who;
		s.id[s.n] = r->record_id;
		s.coeff[s.n] = who == 'U' ? g_ascii_strtod(coeff + 6, NULL) : 0.f;
		s.n++;
		g_free(text);
	}
	if (all)
		g_ptr_array_unref(all);
	return s;
}

static gboolean same_history(const struct steps *a, const struct steps *b) {
	return a->n == b->n && !strcmp(a->who, b->who) && !memcmp(a->id, b->id, a->n * sizeof(a->id[0]))
		&& !memcmp(a->coeff, b->coeff, a->n * sizeof(a->coeff[0]));
}

static gboolean put_back_may_show;     /* another layer changed in between */

static gboolean check(const char *when) {
	gboolean ok = TRUE;
	for (gint id = 1; id <= 2; id++) {
		gboolean right = shows(id, now(&lay[id]));
		cr_expect(right, "%s: %s: wrong pixels in layer %d", what, when, id);
		struct steps s = history(id);
		char found[MAX_CHANGES + 1] = "", want[MAX_CHANGES + 1] = "";
		for (int i = 0; i < s.n; i++)
			add_token(found, s.who[i]);
		int user = 0;
		float coeff[MAX_CHANGES];
		for (int i = 0; i < lay[id].n; i++) {
			add_token(want, lay[id].log[i].who);
			if (lay[id].log[i].who == 'U')
				coeff[user++] = lay[id].log[i].coeff;
		}
		gboolean steps = !strcmp(found, want) || (put_back_may_show && !strcmp(found, lay[id].loose));
		cr_expect(steps, "%s: %s: layer %d was changed by %s, the history says %s", what, when, id, want, found);
		for (int i = 0, u = 0; steps && i < s.n; i++)
			if (s.who[i] == 'U') {
				cr_expect_float_eq(s.coeff[i], coeff[u], 1e-5, "%s: %s: step %d of the user has the wrong parameter", what, when, u);
				u++;
			}
		ok = ok && right && steps;
	}
	return ok;
}

/* The user changes a multiplication of the active layer in the history: the first
 * one or the last one. The layer is computed again, or this is refused and nothing
 * changes; a step after which nothing else follows can always be changed. */
static void amend(gboolean last, float coeff, const char *when) {
	gint id = flis_active_layer()->item_id;
	struct layer *l = &lay[id], *changed_layer = g_memdup2(l, sizeof(*l));
	struct steps before = history(id), others = history(3 - id);
	int c = last ? l->n - 1 : 0, r = last ? before.n - 1 : 0;
	cr_assert(l->n && l->log[c].who == 'U');
	if (!before.n || before.who[r] != 'U') {
		cr_expect(FALSE, "%s: %s: the step of the user is not in its place in the history", what, when);
		return;
	}
	gboolean alone = TRUE, known = TRUE;
	changed_layer->log[c].coeff = coeff;
	for (int i = c; i < l->n; i++) {
		struct change *x = &changed_layer->log[i];
		if (!x->fixed)
			compute(x, i ? x[-1].after : l->start, x->after);
		alone = alone && x->who == 'U';
		known = known && !x->fixed;     /* what the script would write now is not */
	}
	gchar *line = g_strdup_printf("flis_amend %" G_GINT64_FORMAT " coeff=%.2f", before.id[r], coeff);
	processcommand(line, TRUE);
	g_free(line);
	wait_for_job();

	struct steps after = history(id);
	if (known && shows(id, now(changed_layer)) && !same_history(&before, &after)) {
		cr_expect_float_eq(after.coeff[r], coeff, 1e-5, "%s: %s: the history was not changed", what, when);
		memcpy(l, changed_layer, sizeof(*l));
	} else {
		cr_expect(shows(id, now(l)), "%s: %s: the layer was neither computed again nor left as it was", what, when);
		cr_expect(same_history(&before, &after), "%s: %s: refused, but the history changed", what, when);
		cr_expect(!alone, "%s: %s: the step cannot be changed", what, when);
	}
	struct steps others_now = history(3 - id);
	cr_expect(shows(3 - id, now(&lay[3 - id])) && same_history(&others, &others_now),
			"%s: %s: the other layer changed", what, when);
	g_free(changed_layer);
}

/* ---- the test -------------------------------------------------------- */

/* Actions, separated by spaces. A or B, a script, does:
 *   +  start   -  end   !  fail with an error   k  is stopped by the user
 *   w  change the pixels with the image locked   c  multiply with a command
 *   h  as w, but keep the lock   r, l  read, without and with the lock
 *   s  write the pixels just read   o  change and put back under one lock
 *   p  preview: write a change of the pixels before the first preview
 *   b  put those pixels back   1, 2  make this layer active
 * The user does:
 *   U  multiply   u1, u2  make this layer active   M  change the first step
 *   C  nothing: the history is compared, while the scripts are open
 * Layer 2 is active at the beginning. Both layers have one step of the user. */
static void run(const char *actions) {
	what = actions;
	next_coeff = 0.95f;
	select_layer(1);
	multiply();
	select_layer(2);
	multiply();
	cr_assert(check("at the start"));
	gchar **list = g_strsplit(actions, " ", -1);
	for (gchar **a = list; *a; a++) {
		if (**a == 'U')
			multiply();
		else if (**a == 'M')
			amend(FALSE, 0.4f, "a step changed while a script is open");
		else if (**a == 'C')
			check("while a script is open");
		else if (**a == 'u')
			select_layer((*a)[1] - '0');
		else
			script_does((*a)[0], (*a)[1]);
	}
	g_strfreev(list);
	cr_assert(!script[0].thread && !script[1].thread, "error in the test: a script is still open");
	if (!check("at the end"))
		return;
	/* The user goes on, and then changes the history: the step after the
	 * scripts, and the one before them. */
	for (gint id = 1; id <= 2; id++) {
		select_layer(id);
		multiply();
		if (!check("after the next step"))
			return;
		amend(TRUE, 0.3f, "the step after the scripts changed");
		amend(FALSE, 0.35f, "the step before the scripts changed");
		check("after the changes in the history");
	}
}

static int script_records(gint id) {
	struct steps s = history(id);
	int n = 0;
	for (int i = 0; i < s.n; i++)
		n += s.who[i] != 'U';
	return n;
}

#define ACTIONS(name, actions) Test(nde_scripts_together, name) { run(actions); }

/* One script, and scripts one after the other */
ACTIONS(one_script, "A+ Aw A-")
ACTIONS(one_script_by_command, "A+ Ac A-")
ACTIONS(one_after_the_other, "A+ Aw A- B+ Bw B-")

/* 1. Whose change, on which layer, in which order */
ACTIONS(b_then_a_b_ends_first, "A+ B+ Bw Aw B- A-")
ACTIONS(b_then_a_a_ends_first, "A+ B+ Bw Aw A- B-")
ACTIONS(a_then_b_b_ends_first, "A+ B+ Aw Bw B- A-")
ACTIONS(a_then_b_a_ends_first, "A+ B+ Aw Bw A- B-")
ACTIONS(only_the_second_one, "A+ B+ Bw B- A-")
ACTIONS(only_the_first_one, "A+ B+ Aw B- A-")
ACTIONS(the_second_one_runs_within_the_first, "A+ Aw B+ Bw B- Aw A-")
ACTIONS(the_first_one_ends_before_the_second_writes, "A+ B+ Aw A- Bw B-")
ACTIONS(in_turns_b_ends_first, "A+ B+ Aw Bw Aw Bw B- A-")
ACTIONS(in_turns_a_ends_first, "A+ B+ Bw Aw Bw Aw A- B-")
ACTIONS(both_by_command, "A+ B+ Bc Ac B- A-")
ACTIONS(in_turns_by_command, "A+ B+ Ac Bc Ac Bc A- B-")
ACTIONS(a_by_command_b_with_the_lock, "A+ B+ Bw Ac Bw A- B-")
ACTIONS(a_with_the_lock_b_by_command, "A+ B+ Bc Aw Bc B- A-")
ACTIONS(two_layers, "A+ B+ Aw B1 Bw B- A-")
ACTIONS(two_layers_a_ends_first, "A+ B+ B1 Bw A2 Aw A- B-")
ACTIONS(two_layers_by_command, "A+ B+ Ac B1 Bc B- A-")
ACTIONS(both_on_both_layers, "A+ B+ Aw Bw A1 Bw Aw B2 Bw A- B-")
ACTIONS(both_on_both_layers_by_command, "A+ B+ Ac Bc A1 Bc Ac B2 Bc B- A-")

/* 2. A script that only reads */
ACTIONS(a_reads, "A+ Ar Al A-")
ACTIONS(a_reads_while_b_writes, "A+ B+ Al Bw Ar Al B- A-")
ACTIONS(a_reads_while_b_writes_a_ends_first, "A+ B+ Al Bw Ar Al A- B-")
ACTIONS(b_reads_while_a_writes, "A+ B+ Bl Aw Br Bl A- B-")
ACTIONS(a_reads_while_b_uses_commands, "A+ B+ Al Bc Al B- A-")
ACTIONS(a_reads_while_the_user_works, "A+ Al U Ar Al U A-")
ACTIONS(a_and_b_read_while_the_user_works, "A+ B+ Al Bl U Al U Bl A- B-")
ACTIONS(a_reads_two_layers, "A+ B+ A1 Al Bw A2 Al Bw A- B-")
ACTIONS(a_writes_what_it_read, "A+ As As A-")
ACTIONS(a_writes_what_it_read_after_others, "A+ B+ Bw As U As B- A-")

/* 3. The user's steps */
ACTIONS(user_before_the_first_change, "A+ U Aw A-")
ACTIONS(user_before_the_first_command, "A+ U Ac A-")
ACTIONS(user_between_two_changes, "A+ Aw U Aw A-")
ACTIONS(user_between_two_commands, "A+ Ac U Ac A-")
ACTIONS(user_after_the_change, "A+ Aw U A-")
ACTIONS(user_between_two_scripts, "A+ B+ U Bw U Aw U B- A-")
ACTIONS(user_on_the_other_layer, "A+ Aw u1 U u2 Aw A-")
ACTIONS(user_changes_layer_between_two_changes, "A+ Aw u1 Aw U A-")

/* 4. Previews */
ACTIONS(preview_put_back, "A+ Ap Ab A-")
ACTIONS(preview_put_back_under_one_lock, "A+ Ao Ao A-")
ACTIONS(previews_put_back, "A+ Ap Ap Ap Ab Ap Ap Ab A-")
ACTIONS(preview_put_back_then_a_change, "A+ Ap Ab Aw A-")
ACTIONS(a_change_then_preview_put_back, "A+ Aw Ap Ab A-")
ACTIONS(b_reads_during_the_preview, "A+ B+ Ap Bl Ap Bl Ab B- A-")
ACTIONS(both_preview_one_after_the_other, "A+ B+ Ap Ab Bp Bb A- B-")
ACTIONS(a_previews_after_a_change_of_b, "A+ B+ Bw Ap Ab B- A-")
ACTIONS(user_between_two_previews, "A+ Ap Ab U Ap Ab A-")
ACTIONS(b_writes_during_the_preview, "A+ B+ Ap Bw Ab B- A-")
ACTIONS(b_writes_during_the_preview_a_ends_first, "A+ B+ Ap Bw Ab A- B-")
ACTIONS(user_works_during_the_preview, "A+ Ap U Ab A-")
ACTIONS(b_uses_a_command_during_the_preview, "A+ B+ Ap Bc Ap A- B-")

/* The other layer changes during the preview. On its own layer the script changed
 * nothing in the end; a step for the preview that was put back is also right. */
Test(nde_scripts_together, b_writes_elsewhere_during_the_preview) {
	put_back_may_show = TRUE;
	run("A+ B+ Ap B1 Bw B2 Ab B- A-");
}
Test(nde_scripts_together, user_works_elsewhere_during_the_preview) {
	put_back_may_show = TRUE;
	run("A+ Ap u1 U u2 Ab A-");
}

/* However many previews, there is at most one step, also while the script is open */
Test(nde_scripts_together, many_previews_then_a_change) {
	what = "many previews";
	next_coeff = 0.95f;
	select_layer(2);
	multiply();
	script_does('A', '+');
	for (int i = 0; i < 12; i++) {
		script_does('A', 'p');
		script_does('A', 'l');
	}
	cr_expect_leq(script_records(2), 1, "%d steps while the script previews", script_records(2));
	script_does('A', 'b');
	for (int i = 0; i < 12; i++)
		script_does('A', 'p');
	script_does('A', '-');
	cr_expect_eq(script_records(2), 1, "%d steps for one script", script_records(2));
	check("at the end");
}

Test(nde_scripts_together, many_previews_put_back) {
	what = "many previews put back";
	next_coeff = 0.95f;
	select_layer(2);
	multiply();
	script_does('A', '+');
	for (int i = 0; i < 12; i++) {
		script_does('A', 'p');
		script_does('A', 'p');
		script_does('A', 'b');
	}
	script_does('A', '-');
	cr_expect_eq(script_records(2), 0, "%d steps for a script that changed nothing", script_records(2));
	check("at the end");
}

/* 5. The history is changed while scripts are open */
ACTIONS(history_changed_after_a_wrote, "A+ Aw M A-")
ACTIONS(history_changed_before_a_wrote, "A+ M Aw A-")
ACTIONS(history_changed_between_two_changes, "A+ Aw M Aw A-")
ACTIONS(history_changed_after_a_and_b_wrote, "A+ B+ Aw Bw M A- B-")
ACTIONS(history_changed_during_a_preview, "A+ Ap M A-")

/* 6. Scripts that do not end well */
ACTIONS(a_fails_after_a_change, "A+ Aw A!")
ACTIONS(a_is_stopped_after_a_change, "A+ Aw Ak")
ACTIONS(a_is_stopped_with_the_lock, "A+ Ah Ak U")
ACTIONS(a_is_stopped_with_the_lock_and_b_goes_on, "A+ B+ Bw Ah Ak Bw B-")
ACTIONS(a_is_stopped_during_a_preview, "A+ Ap Ak")
ACTIONS(a_fails_and_b_goes_on, "A+ B+ Aw Bw A! Bw B-")
ACTIONS(b_fails_and_a_goes_on, "A+ B+ Bw B! Aw A-")
ACTIONS(b_is_stopped_and_a_goes_on, "A+ B+ Aw Bw Bk Aw A-")
ACTIONS(a_is_stopped_after_a_change_elsewhere, "A+ B+ A1 Aw B2 Bw Ak B-")
ACTIONS(a_fails_without_a_change, "A+ B+ Al Bw A! B-")
