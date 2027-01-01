/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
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

#include <string.h>

#include <glib/gstdio.h>

#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "io/script_repos.h"
#include "io/script_trust.h"
#include "yyjson.h"

/* Version of the format. Changes that older versions of Siril cannot ignore need a new
 * file, so that these keep on receiving the blocks */
#define TRUST_LIST_SCHEMA 1

static void approved_repo_free(gpointer p) {
	approved_repo *repo = p;
	g_free(repo->id);
	g_free(repo->name);
	g_free(repo->author);
	g_free(repo->summary);
	g_free(repo->url);
	g_free(repo->branch);
	g_strfreev(repo->keys);
	g_strfreev(repo->replaces);
	g_free(repo);
}

static void blocked_repo_free(gpointer p) {
	blocked_repo *block = p;
	g_free(block->key);
	g_free(block->since);
	g_free(block->reason);
	g_free(block->info);
	g_free(block);
}

void script_trust_list_free(script_trust_list *list) {
	if (!list)
		return;
	g_ptr_array_unref(list->approved);
	g_ptr_array_unref(list->blocked);
	g_free(list);
}

static gchar *dup_string(yyjson_val *obj, const char *name) {
	return g_strdup(yyjson_get_str(yyjson_obj_get(obj, name)));
}

static approved_repo *parse_approved(yyjson_val *obj) {
	const char *id = yyjson_get_str(yyjson_obj_get(obj, "id"));
	const char *name = yyjson_get_str(yyjson_obj_get(obj, "name"));
	const char *url = yyjson_get_str(yyjson_obj_get(obj, "url"));
	if (!id || !*id || !name || !*name || !script_repo_url_is_allowed(url))
		return NULL;
	// these are for the other repositories, and ':' separates it from a script name
	if (!strcmp(id, OFFICIAL_REPO_ID) || g_str_has_prefix(id, UNREVIEWED_ID_PREFIX) || strchr(id, ':'))
		return NULL;

	approved_repo *repo = g_new0(approved_repo, 1);
	repo->id = g_strdup(id);
	repo->name = g_strdup(name);
	repo->url = g_strdup(url);
	repo->author = dup_string(obj, "author");
	repo->summary = dup_string(obj, "summary");
	repo->branch = dup_string(obj, "branch");
	repo->legacy = yyjson_get_bool(yyjson_obj_get(obj, "legacy"));

	size_t i, n;
	yyjson_val *item;
	GPtrArray *keys = g_ptr_array_new();
	g_ptr_array_add(keys, script_repo_url_key(url));
	yyjson_arr_foreach(yyjson_obj_get(obj, "previous_urls"), i, n, item) {
		gchar *key = script_repo_url_key(yyjson_get_str(item));
		if (key)
			g_ptr_array_add(keys, key);
	}
	g_ptr_array_add(keys, NULL);
	repo->keys = (gchar **) g_ptr_array_free(keys, FALSE);

	GPtrArray *replaces = g_ptr_array_new();
	yyjson_arr_foreach(yyjson_obj_get(obj, "replaces"), i, n, item) {
		if (yyjson_is_str(item))
			g_ptr_array_add(replaces, g_strdup(yyjson_get_str(item)));
	}
	g_ptr_array_add(replaces, NULL);
	repo->replaces = (gchar **) g_ptr_array_free(replaces, FALSE);
	return repo;
}

/* The address can end with "/" and "*", for all the repositories of an account */
static blocked_repo *parse_blocked(yyjson_val *obj) {
	const char *url = yyjson_get_str(yyjson_obj_get(obj, "url"));
	if (!url)
		return NULL;
	gboolean all = g_str_has_suffix(url, "/*");
	gchar *base = g_strndup(url, strlen(url) - (all ? 2 : 0));
	gchar *key = script_repo_url_key(base);
	g_free(base);
	if (!key)
		return NULL;

	blocked_repo *block = g_new0(blocked_repo, 1);
	block->key = all ? g_strconcat(key, "/", NULL) : g_strdup(key);
	block->since = dup_string(obj, "since");
	block->reason = dup_string(obj, "reason");
	block->info = dup_string(obj, "info");
	g_free(key);
	return block;
}

/* Parses the list. An invalid entry is ignored, rather than the whole list, for the
 * blocks of the other entries to be applied.
 * Returns NULL and sets error if this is not a list that can be used */
script_trust_list *script_trust_list_parse(const gchar *json, gssize length, GError **error) {
	yyjson_doc *doc = json ? yyjson_read(json, length < 0 ? strlen(json) : (size_t) length, 0) : NULL;
	yyjson_val *root = yyjson_doc_get_root(doc);
	yyjson_val *schema = yyjson_obj_get(root, "schema");
	yyjson_val *serial = yyjson_obj_get(root, "serial");
	yyjson_val *approved = yyjson_obj_get(root, "repositories");
	yyjson_val *blocked = yyjson_obj_get(root, "blocked");
	if (!yyjson_is_int(schema) || yyjson_get_sint(schema) != TRUST_LIST_SCHEMA ||
			!yyjson_is_int(serial) || yyjson_get_sint(serial) < 0 ||
			!yyjson_is_arr(approved) || !yyjson_is_arr(blocked)) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL, "%s",
				_("The list of script repositories is invalid"));
		yyjson_doc_free(doc);
		return NULL;
	}

	script_trust_list *list = g_new0(script_trust_list, 1);
	list->serial = yyjson_get_sint(serial);
	list->approved = g_ptr_array_new_with_free_func(approved_repo_free);
	list->blocked = g_ptr_array_new_with_free_func(blocked_repo_free);

	size_t i, n;
	yyjson_val *item;
	yyjson_arr_foreach(approved, i, n, item) {
		approved_repo *repo = parse_approved(item);
		if (repo)
			g_ptr_array_add(list->approved, repo);
		else siril_log_warning(_("Ignoring invalid entry %d of the approved script repositories\n"), (int) i + 1);
	}
	yyjson_arr_foreach(blocked, i, n, item) {
		blocked_repo *block = parse_blocked(item);
		if (block)
			g_ptr_array_add(list->blocked, block);
		else siril_log_warning(_("Ignoring invalid entry %d of the blocked script repositories\n"), (int) i + 1);
	}
	yyjson_doc_free(doc);
	return list;
}

/* Whether a list can replace the one in use: an older one could unblock a repository */
gboolean script_trust_list_supersedes(const script_trust_list *list, const script_trust_list *current) {
	return list && (!current || list->serial >= current->serial);
}

static const approved_repo *find_approved_key(const script_trust_list *list, const gchar *key) {
	if (!list || !key)
		return NULL;
	for (guint i = 0; i < list->approved->len; i++) {
		const approved_repo *repo = g_ptr_array_index(list->approved, i);
		if (g_strv_contains((const gchar * const *) repo->keys, key))
			return repo;
	}
	return NULL;
}

static const blocked_repo *find_blocked_key(const script_trust_list *list, const gchar *key) {
	if (!list || !key)
		return NULL;
	for (guint i = 0; i < list->blocked->len; i++) {
		const blocked_repo *block = g_ptr_array_index(list->blocked, i);
		if (g_str_has_suffix(block->key, "/") ? g_str_has_prefix(key, block->key) : !strcmp(key, block->key))
			return block;
	}
	return NULL;
}

/* Finds the approved repository that has, or had, this address */
const approved_repo *script_trust_find_approved(const script_trust_list *list, const gchar *url) {
	gchar *key = script_repo_url_key(url);
	const approved_repo *repo = find_approved_key(list, key);
	g_free(key);
	return repo;
}

/* Finds the block that applies to an address. Blocking one of the addresses of an
 * approved repository blocks them all */
const blocked_repo *script_trust_find_blocked(const script_trust_list *list, const gchar *url) {
	gchar *key = script_repo_url_key(url);
	const blocked_repo *block = find_blocked_key(list, key);
	if (!block) {
		const approved_repo *repo = find_approved_key(list, key);
		for (int i = 0; repo && repo->keys[i] && !block; i++)
			block = find_blocked_key(list, repo->keys[i]);
	}
	g_free(key);
	return block;
}

/* Gives the state of a repository.
 * url: its configured address
 * origin_url: the address its local clone was made from, can be NULL
 * was_approved: whether it was approved when it was added, and the user has not chosen
 *   to keep it as an unreviewed repository since */
script_repo_state script_trust_get_state(const script_trust_list *list, const gchar *url,
		const gchar *origin_url, gboolean was_approved) {
	if (script_trust_find_blocked(list, url) ||
			(origin_url && script_trust_find_blocked(list, origin_url)))
		return SCRIPT_REPO_BLOCKED;

	gchar *key = script_repo_url_key(url);
	gchar *official_key = script_repo_url_key(SCRIPT_REPOSITORY_URL);
	gboolean official = key && !g_strcmp0(key, official_key);
	const approved_repo *repo = find_approved_key(list, key);
	g_free(key);
	g_free(official_key);

	if (official)
		return SCRIPT_REPO_OFFICIAL;
	if (repo)
		return repo->legacy ? SCRIPT_REPO_LEGACY : SCRIPT_REPO_APPROVED;
	// without a list, nothing says that it has been withdrawn
	if (was_approved)
		return list ? SCRIPT_REPO_WITHDRAWN : SCRIPT_REPO_APPROVED;
	return SCRIPT_REPO_UNREVIEWED;
}

gboolean script_repo_state_can_run(script_repo_state state) {
	return state != SCRIPT_REPO_BLOCKED;
}

/************************* list in use *************************/

const gchar *SCRIPT_TRUST_LIST_URL = "https://gitlab.com/free-astro/siril/raw/master/notifications/script_repositories.json";

#define TRUST_LIST_FILE "script_repositories.json"

/* All are protected by the lock of the registry */
static script_trust_list *current_list = NULL;
static gboolean current_loaded = FALSE;
static gint64 last_fetch = 0;	// monotonic time of the last successful one, 0 if none
static gint64 last_failure = 0;

#define RETRY_DELAY 10	// seconds

/* The downloaded list, kept with the repositories. Its date is that of the download */
static gchar *cache_path(void) {
	return g_build_filename(siril_get_script_repos_dir(), TRUST_LIST_FILE, NULL);
}

static script_trust_list *read_list(const gchar *path) {
	gchar *content = NULL;
	gsize length = 0;
	script_trust_list *list = NULL;
	if (g_file_get_contents(path, &content, &length, NULL)) {
		GError *error = NULL;
		list = script_trust_list_parse(content, length, &error);
		if (!list)
			siril_log_debug("%s: %s\n", path, error->message);
		g_clear_error(&error);
		g_free(content);
	}
	return list;
}

/* Returns the most recent list that we have, or NULL. The lock of the registry must be
 * held while it is used */
const script_trust_list *script_trust_get_current(void) {
	script_repos_lock();
	if (!current_loaded) {
		current_loaded = TRUE;
		gchar *path = cache_path();
		current_list = read_list(path);
		g_free(path);
		// the one that comes with Siril, for the first run, or if it is more recent
		path = g_build_filename(siril_get_system_data_dir(), TRUST_LIST_FILE, NULL);
		script_trust_list *bundled = read_list(path);
		g_free(path);
		if (script_trust_list_supersedes(bundled, current_list)) {
			script_trust_list_free(current_list);
			current_list = bundled;
		} else {
			script_trust_list_free(bundled);
		}
	}
	const script_trust_list *list = current_list;
	script_repos_unlock();
	return list;
}

/* Uses and caches a downloaded list. Returns FALSE if it is invalid or older than the
 * current one */
gboolean script_trust_apply(const gchar *json, gssize length) {
	GError *error = NULL;
	script_trust_list *list = script_trust_list_parse(json, length, &error);
	if (!list) {
		siril_log_error("%s\n", error->message);
		g_clear_error(&error);
		return FALSE;
	}

	script_repos_lock();
	// another instance may have got a newer one
	gchar *path = cache_path();
	script_trust_list *cached = read_list(path);
	gboolean accepted = script_trust_list_supersedes(list, script_trust_get_current()) &&
		script_trust_list_supersedes(list, cached);
	script_trust_list_free(cached);
	if (accepted) {
		script_trust_list_free(current_list);
		current_list = list;
		last_fetch = g_get_monotonic_time();
		g_mkdir_with_parents(siril_get_script_repos_dir(), 0755);
		if (!g_file_set_contents(path, json, length, &error)) {
			siril_log_error(_("Could not save the list of script repositories: %s\n"), error->message);
			g_clear_error(&error);
		}
	} else {
		siril_log_error(_("The downloaded list of script repositories is older than the current one and is ignored\n"));
		script_trust_list_free(list);
	}
	g_free(path);
	script_repos_unlock();
	return accepted;
}

/* Downloads the list, unless this has been done in the last max_age seconds.
 * Returns FALSE if this was not possible */
gboolean script_trust_refresh(guint max_age) {
	if (script_trust_is_fresh(max_age))
		return TRUE;
	if (!is_online())
		return FALSE;
	script_repos_lock();
	gboolean just_failed = last_failure && g_get_monotonic_time() - last_failure < RETRY_DELAY * G_TIME_SPAN_SECOND;
	script_repos_unlock();
	if (just_failed)
		return FALSE;
	gsize length = 0;
	int error = 0;
	char *content = fetch_url(SCRIPT_TRUST_LIST_URL, &length, &error, TRUE);
	gboolean done = !error && content && script_trust_apply(content, length);
	free(content);
	script_repos_lock();
	last_failure = done ? 0 : g_get_monotonic_time();
	script_repos_unlock();
	if (!done)
		siril_log_warning(_("Could not get the list of approved script repositories\n"));
	return done;
}

gboolean script_trust_is_fresh(guint max_age) {
	script_repos_lock();
	gboolean fresh = last_fetch && g_get_monotonic_time() - last_fetch <= max_age * G_TIME_SPAN_SECOND;
	script_repos_unlock();
	return fresh;
}

/* Returns the number of days since a list was last downloaded, -1 if it never was */
int script_trust_get_age(void) {
	gchar *path = cache_path();
	GStatBuf st;
	int age = -1;
	if (!g_stat(path, &st))
		age = MAX(0, (g_get_real_time() / G_USEC_PER_SEC - (gint64) st.st_mtime) / 86400);
	g_free(path);
	return age;
}
