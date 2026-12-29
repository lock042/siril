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

/* See nde_script_consent.h for the rules. */

#include "core/siril.h"
#include "core/gui_iface.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay_internal.h"
#include "core/nde/nde_script_consent.h"
#include "core/siril_log.h"

/* More than this cannot be judged in a dialog: refuse instead of showing a
 * part of it. */
#define MAX_SHOWN_LEN 20000

/* com.uniq->nde_script_consent: a set of gchar* */
static GMutex consent_mutex;      /* leaf */

static gchar *consent_key(const gchar *script, const gchar *sha256) {
	return g_strdup_printf("%s\n%s", sha256, script);
}

void nde_script_consent_grant(const gchar *script, const gchar *sha256) {
	if (!script || !*script || !sha256 || !*sha256)
		return;
	g_mutex_lock(&consent_mutex);
	if (com.uniq) {
		if (!com.uniq->nde_script_consent)
			com.uniq->nde_script_consent =
				g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
		g_hash_table_add(com.uniq->nde_script_consent, consent_key(script, sha256));
	}
	g_mutex_unlock(&consent_mutex);
}

gboolean nde_script_consent_given(const gchar *script, const gchar *sha256) {
	if (!script || !sha256)
		return FALSE;
	gchar *key = consent_key(script, sha256);
	g_mutex_lock(&consent_mutex);
	gboolean given = com.uniq && com.uniq->nde_script_consent &&
		g_hash_table_contains(com.uniq->nde_script_consent, key);
	g_mutex_unlock(&consent_mutex);
	g_free(key);
	return given;
}

void nde_script_consent_purge(void) {
	GHashTable *old = NULL;
	g_mutex_lock(&consent_mutex);
	if (com.uniq) {
		old = com.uniq->nde_script_consent;
		com.uniq->nde_script_consent = NULL;
	}
	g_mutex_unlock(&consent_mutex);
	if (old)
		g_hash_table_unref(old);
}

/* The recipe of @rec, or NULL when it is not a script step or names none. */
static GHashTable *recipe_of(const nde_record *rec) {
	if (rec->tier != NDE_TIER_C || !rec->params)
		return NULL;
	GHashTable *kv = nde_kv_parse(rec->params);
	if (kv && !g_hash_table_lookup(kv, "script")) {
		g_hash_table_unref(kv);
		return NULL;
	}
	return kv;
}

void nde_script_consent_launched(const gchar *script, const gchar *sha256) {
	if (!script)
		return;
	/* undone steps too: a redo brings them back */
	GPtrArray *log = nde_history_snapshot_all(NULL);
	gboolean used = FALSE;
	for (guint i = 0; log && i < log->len && !used; i++) {
		GHashTable *kv = recipe_of(g_ptr_array_index(log, i));
		if (kv) {
			used = !g_strcmp0(g_hash_table_lookup(kv, "script"), script);
			g_hash_table_unref(kv);
		}
	}
	if (log)
		g_ptr_array_unref(log);
	if (!used)
		nde_script_consent_grant(script, sha256);
}

/* Text from a file, made safe to show: line breaks, control characters and the
 * characters that reverse or hide text would let it imitate the dialog. */
static void append_shown(GString *out, const gchar *text) {
	gchar *valid = g_utf8_make_valid(text, -1);
	for (const gchar *p = valid; *p; p = g_utf8_next_char(p)) {
		gunichar c = g_utf8_get_char(p);
		switch (g_unichar_type(c)) {
		case G_UNICODE_CONTROL:
		case G_UNICODE_FORMAT:
		case G_UNICODE_UNASSIGNED:
		case G_UNICODE_PRIVATE_USE:
		case G_UNICODE_SURROGATE:
		case G_UNICODE_LINE_SEPARATOR:
		case G_UNICODE_PARAGRAPH_SEPARATOR:
			g_string_append_printf(out, "\\u{%x}", c);
			break;
		default:
			g_string_append_unichar(out, c);
		}
	}
	g_free(valid);
}

/* The arguments of the step @rec, one a line. */
static void append_arguments(GString *out, const nde_record *rec, const gchar *args) {
	g_string_append_c(out, '\n');
	g_string_append_printf(out, _("Step %" G_GINT64_FORMAT ":"), rec->record_id);
	gchar *err = NULL;
	gchar **argv = nde_tier_c_parse_argv(args, &err);
	if (!argv) {
		g_string_append_printf(out, " %s\n  ", err);
		append_shown(out, args);
		g_free(err);
	} else if (!argv[0]) {
		g_string_append_c(out, ' ');
		g_string_append(out, _("no arguments"));
	}
	g_string_append_c(out, '\n');
	for (guint i = 0; argv && argv[i]; i++) {
		g_string_append_printf(out, "  %u: ", i + 1);
		append_shown(out, argv[i]);
		g_string_append_c(out, '\n');
	}
	g_strfreev(argv);
}

/* Put the question about @wanted's script.  Runs the main loop: the caller
 * checks that the history is still the same one. */
static gboolean ask_for_record(const nde_record *wanted) {
	GHashTable *kv = recipe_of(wanted);
	if (!kv)
		return FALSE;
	const gchar *script = g_hash_table_lookup(kv, "script");
	const gchar *recorded = g_hash_table_lookup(kv, "sha256");
	gchar *sha = nde_file_sha256(script, NULL);
	if (!sha || g_strcmp0(sha, recorded)) {   /* changed a moment ago */
		g_free(sha);
		g_hash_table_unref(kv);
		return FALSE;
	}

	/* The answer covers every step that uses the script, so show them all */
	GString *shown = g_string_new(NULL);
	append_shown(shown, script);
	g_string_append_c(shown, '\n');
	GPtrArray *log = nde_history_snapshot_all(NULL);
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		GHashTable *other = recipe_of(rec);
		if (!other)
			continue;
		if (!g_strcmp0(g_hash_table_lookup(other, "script"), script))
			append_arguments(shown, rec, g_hash_table_lookup(other, "args"));
		g_hash_table_unref(other);
	}
	if (log)
		g_ptr_array_unref(log);

	gboolean ok = FALSE;
	if (g_utf8_strlen(shown->str, -1) > MAX_SHOWN_LEN)
		siril_log_error(_("The arguments of the script are too long to be shown, so it is not run: %s\n"),
		                script);
	else  /* not confirm_dialog(): it accepts when headless and by default */
		ok = gui_iface.confirm_script_run(shown->str);
	if (ok)
		nde_script_consent_grant(script, sha);
	g_string_free(shown, TRUE);
	g_free(sha);
	g_hash_table_unref(kv);
	return ok;
}

/* Every item @rec reads or writes, into @items. */
static void add_items_of(const nde_record *rec, GHashTable *items) {
	g_hash_table_add(items, GINT_TO_POINTER(rec->target_item_id));
	for (guint i = 0; rec->inputs && i < rec->inputs->len; i++) {
		const nde_pin *pin = g_ptr_array_index(rec->inputs, i);
		g_hash_table_add(items, GINT_TO_POINTER(pin->item_id));
	}
	for (guint i = 0; rec->outputs && i < rec->outputs->len; i++) {
		const nde_pin *pin = g_ptr_array_index(rec->outputs, i);
		g_hash_table_add(items, GINT_TO_POINTER(pin->item_id));
	}
	if (nde_joint_is_op(rec->op_id)) {
		guint n = 0;
		gint *parts = nde_joint_record_participants(rec, &n);
		for (guint i = 0; parts && i < n; i++)
			g_hash_table_add(items, GINT_TO_POINTER(parts[i]));
		g_free(parts);
	}
}

/* The items an edit of @item_id can reach.  Edits spread both ways along the
 * edges: what was made from the item is recomputed, and to do so the other
 * things it was made from may be replayed. */
static GHashTable *connected_items(const GPtrArray *log, gint item_id) {
	GHashTable *set = g_hash_table_new(g_direct_hash, g_direct_equal);
	g_hash_table_add(set, GINT_TO_POINTER(item_id));
	guint before;
	do {
		before = g_hash_table_size(set);
		for (guint i = 0; i < log->len; i++) {
			const nde_record *rec = g_ptr_array_index(log, i);
			GHashTable *items = g_hash_table_new(g_direct_hash, g_direct_equal);
			add_items_of(rec, items);
			gboolean touches = FALSE;
			GHashTableIter it;
			gpointer k;
			g_hash_table_iter_init(&it, items);
			while (!touches && g_hash_table_iter_next(&it, &k, NULL))
				touches = g_hash_table_contains(set, k);
			if (touches) {
				g_hash_table_iter_init(&it, items);
				while (g_hash_table_iter_next(&it, &k, NULL))
					g_hash_table_add(set, k);
			}
			g_hash_table_destroy(items);
		}
	} while (g_hash_table_size(set) != before);
	return set;
}

/* The first script step at @from or later (or anywhere, on another item) that
 * the replay may run without the user having agreed, or NULL.  A step before
 * the edit on the same item is not run: its stored result is the starting
 * point when the user has not agreed to it. */
static nde_record *first_unagreed(gint item_id, gint from, gint64 skip_id) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gboolean any = FALSE;
	for (guint i = 0; log && i < log->len && !any; i++)
		any = ((const nde_record *)g_ptr_array_index(log, i))->tier == NDE_TIER_C;
	if (!any) {
		if (log)
			g_ptr_array_unref(log);
		return NULL;
	}
	nde_record *found = NULL;
	GHashTable *items = connected_items(log, item_id);
	const gboolean alone = g_hash_table_size(items) == 1;
	for (guint i = 0; i < log->len && !found; i++) {
		nde_record *rec = g_ptr_array_index(log, i);
		if (rec->tier != NDE_TIER_C || rec->record_id == skip_id ||
		    (alone && (gint)i < from) ||
		    !g_hash_table_contains(items, GINT_TO_POINTER(rec->target_item_id)))
			continue;
		gchar *invalid = nde_tier_c_refusal(rec, FALSE, NULL);
		if (invalid) {   /* it cannot run, whatever the user says */
			g_free(invalid);
			continue;
		}
		gchar *refusal = nde_tier_c_refusal(rec, TRUE, NULL);
		if (refusal)
			found = nde_record_copy(rec);
		g_free(refusal);
	}
	g_hash_table_destroy(items);
	g_ptr_array_unref(log);
	return found;
}

static gint position_of(gint64 record_id, gint *item_id) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gint pos = -1;
	for (guint i = 0; log && i < log->len && pos < 0; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		if (rec->record_id == record_id) {
			pos = (gint)i;
			if (item_id)
				*item_id = rec->target_item_id;
		}
	}
	if (log)
		g_ptr_array_unref(log);
	return pos;
}

static gboolean refused(void) {
	siril_log_warning(_("The script was not run and the history is unchanged\n"));
	return FALSE;
}

gboolean nde_script_consent_ask(gint64 record_id, gint64 other_id,
                                gboolean runs_itself) {
	/* The main loop runs while the user is asked */
	const guint64 log_state = nde_history_generation();
	for (;;) {
		gint item_id;
		gint from = position_of(record_id, &item_id);
		if (from < 0)
			return TRUE;   /* no such step: the edit itself says so */
		gint other = other_id ? position_of(other_id, NULL) : -1;
		if (other >= 0)
			from = MIN(from, other);
		nde_record *rec = first_unagreed(item_id, from, runs_itself ? 0 : record_id);
		if (!rec)
			return TRUE;
		gboolean ok = ask_for_record(rec);
		nde_record_free(rec);
		if (!ok || nde_history_generation() != log_state)
			return refused();
	}
}

gboolean nde_script_consent_ask_item(gint item_id) {
	/* The main loop runs while the user is asked */
	const guint64 log_state = nde_history_generation();
	nde_record *rec;
	while ((rec = first_unagreed(item_id, 0, 0)) != NULL) {
		gboolean ok = ask_for_record(rec);
		nde_record_free(rec);
		if (!ok || nde_history_generation() != log_state)
			return refused();
	}
	return TRUE;
}
