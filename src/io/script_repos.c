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

#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <glib/gstdio.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#endif

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "io/script_info.h"
#include "io/script_repos.h"
#include "io/script_trust.h"
#include "yyjson.h"

const gchar *SCRIPT_REPOSITORY_URL = "https://gitlab.com/free-astro/siril-scripts";

/************************* addresses *************************/

/* Returns a string identifying a repository from its URL, only meant for comparisons:
 * host and path in lower case, as the common hosts ignore the case of paths, without
 * anything that leads to the same repository when changed (scheme, user, port, query,
 * encoded characters, empty or relative path components, .git suffix).
 * Returns NULL if this is not a valid URL with a host and a path. To be freed */
gchar *script_repo_url_key(const gchar *url) {
	if (!url)
		return NULL;
	GUri *uri = g_uri_parse(url, G_URI_FLAGS_NONE, NULL);
	if (!uri)
		return NULL;

	gchar *key = NULL;
	const gchar *uri_host = g_uri_get_host(uri);
	gchar *host = uri_host && *uri_host ? g_hostname_to_ascii(uri_host) : NULL;
	gchar **parts = g_strsplit(g_uri_get_path(uri), "/", -1);
	GPtrArray *kept = g_ptr_array_new();
	for (int i = 0; parts[i]; i++) {
		if (!*parts[i] || !strcmp(parts[i], "."))
			continue;
		if (!strcmp(parts[i], "..")) {
			if (kept->len)
				g_ptr_array_remove_index(kept, kept->len - 1);
		} else {
			g_ptr_array_add(kept, parts[i]);
		}
	}

	if (host && kept->len) {
		g_ptr_array_add(kept, NULL);
		gchar *path = g_strjoinv("/", (gchar **) kept->pdata);
		gchar *lower_path = g_utf8_strdown(path, -1);
		gchar *lower_host = g_ascii_strdown(host, -1);
		size_t len = strlen(lower_host);
		if (len && lower_host[len - 1] == '.')
			lower_host[len - 1] = '\0';
		if (g_str_has_suffix(lower_path, ".git"))
			lower_path[strlen(lower_path) - 4] = '\0';
		if (*lower_host && *lower_path && !g_str_has_suffix(lower_path, "/"))
			key = g_strconcat(lower_host, "/", lower_path, NULL);
		g_free(lower_host);
		g_free(lower_path);
		g_free(path);
	}

	g_ptr_array_free(kept, TRUE);
	g_strfreev(parts);
	g_free(host);
	g_uri_unref(uri);
	return key;
}

/* Whether a repository can be fetched from this address: only https, and without
 * credentials, which would be stored in clear and shown */
gboolean script_repo_url_is_allowed(const gchar *url) {
	gchar *key = script_repo_url_key(url);
	if (!key)
		return FALSE;
	g_free(key);

	GUri *uri = g_uri_parse(url, G_URI_FLAGS_NONE, NULL);
	gboolean allowed = !g_ascii_strcasecmp(g_uri_get_scheme(uri), "https") &&
		!g_uri_get_userinfo(uri) && !g_uri_get_query(uri) && !g_uri_get_fragment(uri);
	g_uri_unref(uri);
	return allowed;
}

/* Name of the local directory of a repository: readable, and unique thanks to the hash
 * of the address. Returns NULL if the URL is invalid. To be freed */
gchar *script_repo_dir_name(const gchar *url) {
	gchar *key = script_repo_url_key(url);
	if (!key)
		return NULL;
	gchar *hash = g_compute_checksum_for_string(G_CHECKSUM_SHA256, key, -1);
	GString *name = g_string_new(NULL);
	for (const gchar *c = key; *c && name->len < 60; c++)
		g_string_append_c(name, g_ascii_isalnum(*c) || *c == '.' || *c == '_' ? *c : '-');
	g_string_append_printf(name, "-%.8s", hash);
	g_free(hash);
	g_free(key);
	return g_string_free(name, FALSE);
}

/************************* local paths *************************/

/* Returns the absolute path of an existing file or directory with all symbolic links
 * followed, only meant for comparisons, or NULL. To be freed */
static gchar *resolve_path(const gchar *path) {
	gchar *result = NULL;
#ifdef _WIN32
	wchar_t *wpath = g_utf8_to_utf16(path, -1, NULL, NULL, NULL);
	if (!wpath)
		return NULL;
	// FILE_FLAG_BACKUP_SEMANTICS is required to open directories
	HANDLE file = CreateFileW(wpath, 0, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
			NULL, OPEN_EXISTING, FILE_FLAG_BACKUP_SEMANTICS, NULL);
	g_free(wpath);
	if (file == INVALID_HANDLE_VALUE)
		return NULL;
	DWORD size = GetFinalPathNameByHandleW(file, NULL, 0, 0);
	if (size) {
		wchar_t *final = g_new0(wchar_t, size + 1);
		DWORD length = GetFinalPathNameByHandleW(file, final, size + 1, 0);
		if (length && length <= size)
			result = g_utf16_to_utf8(final, -1, NULL, NULL, NULL);
		g_free(final);
	}
	CloseHandle(file);
#else
	char *resolved = realpath(path, NULL);
	result = g_strdup(resolved);
	free(resolved);
#endif
	return result;
}

/* If path is below root returns the rest of it, with '/' separators, otherwise NULL */
static gchar *path_below(const gchar *root, const gchar *path) {
	gchar *posix_root = posix_path_separators(root);
	gchar *posix_path = posix_path_separators(path);
	size_t len = strlen(posix_root);
	while (len && posix_root[len - 1] == '/')
		len--;
#if defined(_WIN32) || defined(OS_OSX)
	// file systems that usually ignore the case
	gchar *start = strlen(posix_path) > len ? g_strndup(posix_path, len) : NULL;
	posix_root[len] = '\0';
	gboolean below = FALSE;
	if (start && g_utf8_validate(start, -1, NULL) && g_utf8_validate(posix_root, -1, NULL)) {
		gchar *a = g_utf8_casefold(start, -1), *b = g_utf8_casefold(posix_root, -1);
		below = !strcmp(a, b);
		g_free(a);
		g_free(b);
	}
	g_free(start);
#else
	gboolean below = !strncmp(posix_path, posix_root, len);
#endif
	gchar *result = NULL;
	if (below && posix_path[len] == '/' && posix_path[len + 1])
		result = g_strdup(posix_path + len + 1);
	g_free(posix_root);
	g_free(posix_path);
	return result;
}

/* If path is in the directory root returns its path relative to it, with '/'
 * separators, otherwise NULL. Symbolic links are followed: a link to a script of a
 * repository is this script. Otherwise, the file does not need to exist. To be freed */
gchar *script_path_below(const gchar *root, const gchar *path) {
	if (!path || !*path)
		return NULL;
	gchar *result = NULL;

	gchar *real_root = resolve_path(root);
	gchar *real_path = real_root ? resolve_path(path) : NULL;
	if (real_path)
		result = path_below(real_root, real_path);
	g_free(real_root);
	g_free(real_path);

	if (!result) {
		gchar *canonical_root = g_canonicalize_filename(root, NULL);
		gchar *canonical = g_canonicalize_filename(path, NULL);
		result = path_below(canonical_root, canonical);
		g_free(canonical_root);
		g_free(canonical);
	}
	return result;
}

struct _script_file_lock {
#ifdef _WIN32
	HANDLE handle;
#else
	int fd;
#endif
};

static script_file_lock *try_file_lock(const gchar *path) {
	script_file_lock lock;
#ifdef _WIN32
	wchar_t *wpath = g_utf8_to_utf16(path, -1, NULL, NULL, NULL);
	// not shared: opening it fails while another process has it open
	lock.handle = CreateFileW(wpath, GENERIC_WRITE, 0, NULL, OPEN_ALWAYS, FILE_ATTRIBUTE_NORMAL, NULL);
	g_free(wpath);
	if (lock.handle == INVALID_HANDLE_VALUE)
		return NULL;
#else
	lock.fd = g_open(path, O_RDWR | O_CREAT | O_CLOEXEC, 0644);
	if (lock.fd < 0)
		return NULL;
	if (flock(lock.fd, LOCK_EX | LOCK_NB)) {
		close(lock.fd);
		return NULL;
	}
#endif
	script_file_lock *result = g_new(script_file_lock, 1);	// g_memdup2 needs GLib 2.68
	*result = lock;
	return result;
}

/* Takes a lock shared by all the instances of Siril, released when the process ends.
 * Returns NULL if it could not be obtained in time */
script_file_lock *script_repos_file_lock(const gchar *name, guint timeout_ms) {
	g_mkdir_with_parents(siril_get_script_repos_dir(), 0755);
	gchar *path = g_build_filename(siril_get_script_repos_dir(), name, NULL);
	gint64 deadline = g_get_monotonic_time() + timeout_ms * G_TIME_SPAN_MILLISECOND;
	script_file_lock *lock = try_file_lock(path);
	while (!lock && g_get_monotonic_time() < deadline) {
		g_usleep(20 * G_TIME_SPAN_MILLISECOND);
		lock = try_file_lock(path);
	}
	g_free(path);
	return lock;
}

void script_repos_file_unlock(script_file_lock *lock) {
	if (!lock)
		return;
#ifdef _WIN32
	CloseHandle(lock->handle);
#else
	close(lock->fd);
#endif
	g_free(lock);
}

/************************* contents of a repository *************************/

static const gchar *category_folders[] = { "core", "preprocessing", "processing", "utility" };

const gchar *script_category_name(script_category category) {
	switch (category) {
		case SCRIPT_CATEGORY_CORE: return _("Core");
		case SCRIPT_CATEGORY_PREPROCESSING: return _("Preprocessing");
		case SCRIPT_CATEGORY_PROCESSING: return _("Processing");
		case SCRIPT_CATEGORY_UTILITY: return _("Utility");
		default: return _("Other");
	}
}

static script_category category_of_folder(const gchar *folder) {
	for (guint i = 0; i < G_N_ELEMENTS(category_folders); i++) {
		if (!strcmp(folder, category_folders[i]))
			return (script_category) i;
	}
	return SCRIPT_CATEGORY_OTHER;
}

/* Tells if a file of a repository is a script to list, and where.
 * Scripts are the files that are directly in the directory of a category, or in a
 * directory of the same name there. Everything else is part of a script, or unrelated.
 * The official repository predates these rules: all its scripts are listed, the
 * category being the name of their directory, and it only can have core scripts.
 * folder is set for SCRIPT_CATEGORY_OTHER, to be freed */
gboolean script_repo_classify(const gchar *relative_path, gboolean official,
		script_category *category, gchar **folder) {
	*folder = NULL;
	if (!g_str_has_suffix(relative_path, "." SCRIPT_EXT) && !g_str_has_suffix(relative_path, "." PYSCRIPT_EXT))
		return FALSE;

	gchar **parts = g_strsplit(relative_path, "/", -1);
	guint nb = g_strv_length(parts);
	gboolean listed = FALSE;
	if (official) {
		*category = nb > 1 ? category_of_folder(parts[nb - 2]) : SCRIPT_CATEGORY_OTHER;
		if (*category == SCRIPT_CATEGORY_OTHER)
			*folder = g_strdup(nb > 1 ? parts[nb - 2] : _("Other"));
		listed = TRUE;
	} else if (nb == 2 || nb == 3) {
		*category = category_of_folder(parts[0]);
		listed = *category != SCRIPT_CATEGORY_OTHER && *category != SCRIPT_CATEGORY_CORE;
		if (listed && nb == 3) {
			gchar *stem = g_strndup(parts[2], strrchr(parts[2], '.') - parts[2]);
			listed = !strcmp(stem, parts[1]);
			g_free(stem);
		}
	}
	g_strfreev(parts);
	return listed;
}

static void repo_script_free(gpointer p) {
	repo_script *script = p;
	g_free(script->path);
	g_free(script->name);
	g_free(script->summary);
	g_free(script->version);
	g_free(script->folder);
	g_free(script->requirement);
	g_free(script);
}

void script_manifest_free(script_manifest *manifest) {
	if (!manifest)
		return;
	g_free(manifest->name);
	g_free(manifest->author);
	g_free(manifest->description);
	g_free(manifest->homepage);
	g_free(manifest->support);
	g_hash_table_destroy(manifest->scripts);
	g_free(manifest);
}

/* Returns a copy of a string of the manifest, on a single line and with a maximum
 * length, or NULL. It is written by third parties and shown in the GUI */
static gchar *dup_text(yyjson_val *obj, const char *name) {
	const char *text = yyjson_get_str(yyjson_obj_get(obj, name));
	if (!text)
		return NULL;
	GString *result = g_string_new(NULL);
	int nb = 0;
	for (const gchar *c = text; *c && nb < 300; c = g_utf8_next_char(c), nb++) {
		gunichar u = g_utf8_get_char(c);
		GUnicodeType type = g_unichar_type(u);
		if (type == G_UNICODE_CONTROL || type == G_UNICODE_LINE_SEPARATOR || type == G_UNICODE_PARAGRAPH_SEPARATOR)
			g_string_append_c(result, ' ');
		else if (type != G_UNICODE_FORMAT)	// text direction changes
			g_string_append_unichar(result, u);
	}
	gchar *stripped = g_strstrip(g_string_free(result, FALSE));
	if (!*stripped)
		g_clear_pointer(&stripped, g_free);
	return stripped;
}

/* Parses the description of a third-party repository. Returns NULL and sets error if it
 * is invalid */
script_manifest *script_manifest_parse(const gchar *json, gssize length, GError **error) {
	yyjson_doc *doc = json ? yyjson_read(json, length < 0 ? strlen(json) : (size_t) length, 0) : NULL;
	yyjson_val *root = yyjson_doc_get_root(doc);
	yyjson_val *schema = yyjson_obj_get(root, "schema");
	gchar *name = dup_text(root, "name"), *author = dup_text(root, "author");
	if (!yyjson_is_int(schema) || yyjson_get_sint(schema) != 1 || !name || !author) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
				_("its %s file is invalid, or for another version of Siril"), SCRIPT_MANIFEST);
		g_free(name);
		g_free(author);
		yyjson_doc_free(doc);
		return NULL;
	}

	script_manifest *manifest = g_new0(script_manifest, 1);
	manifest->name = name;
	manifest->author = author;
	manifest->description = dup_text(root, "description");
	manifest->homepage = dup_text(root, "homepage");
	manifest->support = dup_text(root, "support");
	manifest->scripts = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, repo_script_free);
	size_t i, n;
	yyjson_val *key, *value;
	yyjson_obj_foreach(yyjson_obj_get(root, "scripts"), i, n, key, value) {
		repo_script *script = g_new0(repo_script, 1);
		script->name = dup_text(value, "name");
		script->summary = dup_text(value, "summary");
		script->version = dup_text(value, "version");
		g_hash_table_replace(manifest->scripts, g_strdup(yyjson_get_str(key)), script);
	}
	yyjson_doc_free(doc);
	return manifest;
}

/************************* registry *************************/

#define REGISTRY_FILE "repositories.json"
#define REGISTRY_LOCK "repositories.lock"
#define REGISTRY_SCHEMA 1

static GRecMutex registry_mutex;
static GPtrArray *registry = NULL;	// script_repo *, the official one first
static gchar *registry_content = NULL;	// of the file, when last read or written

static void load_registry(void);

void script_repos_lock(void) {
	g_rec_mutex_lock(&registry_mutex);
	if (!registry)
		load_registry();
}

void script_repos_unlock(void) {
	g_rec_mutex_unlock(&registry_mutex);
}

static script_repo *new_repo(const gchar *url, const gchar *path, gboolean official) {
	script_repo *repo = g_new0(script_repo, 1);
	repo->url = g_strdup(url);
	repo->key = script_repo_url_key(url);
	repo->path = g_strdup(path);
	repo->official = official;
	repo->updates = REPO_UPDATE_DEFAULT;
	repo->selected = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
	repo->startup = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
	repo->told = SCRIPT_REPO_UNREVIEWED;
	repo->scripts = g_ptr_array_new_with_free_func(repo_script_free);
	return repo;
}

static script_repo *new_third_party_repo(const gchar *url) {
	gchar *name = script_repo_dir_name(url);
	gchar *path = g_build_filename(siril_get_script_repos_dir(), name, NULL);
	script_repo *repo = new_repo(url, path, FALSE);
	g_free(path);
	g_free(name);
	return repo;
}

static script_repo *find_key(const gchar *key) {
	for (guint i = 0; i < registry->len; i++) {
		script_repo *repo = g_ptr_array_index(registry, i);
		if (!g_strcmp0(repo->key, key))
			return repo;
	}
	return NULL;
}

static void read_set(yyjson_val *obj, const char *name, GHashTable *set) {
	g_hash_table_remove_all(set);
	size_t i, n;
	yyjson_val *item;
	yyjson_arr_foreach(yyjson_obj_get(obj, name), i, n, item) {
		if (yyjson_is_str(item))
			g_hash_table_add(set, g_strdup(yyjson_get_str(item)));
	}
}

static void replace_string(gchar **string, const gchar *value) {
	gchar *copy = g_strdup(value);
	g_free(*string);
	*string = copy;
}

static void read_repo(script_repo *repo, yyjson_val *obj) {
	yyjson_val *updates = yyjson_obj_get(obj, "auto_update");
	repo->updates = yyjson_is_bool(updates) ? (repo_update_policy) yyjson_get_bool(updates) : REPO_UPDATE_DEFAULT;
	repo->last_check = yyjson_get_sint(yyjson_obj_get(obj, "last_check"));
	read_set(obj, "selected", repo->selected);
	read_set(obj, "startup", repo->startup);
	if (repo->official)
		return;
	replace_string(&repo->id, yyjson_get_str(yyjson_obj_get(obj, "id")));
	replace_string(&repo->name, yyjson_get_str(yyjson_obj_get(obj, "name")));
	replace_string(&repo->branch, yyjson_get_str(yyjson_obj_get(obj, "branch")));
	repo->was_approved = yyjson_get_bool(yyjson_obj_get(obj, "approved"));
	repo->warned = yyjson_get_bool(yyjson_obj_get(obj, "warned"));
	const char *told = yyjson_get_str(yyjson_obj_get(obj, "told"));
	repo->told = !g_strcmp0(told, "blocked") ? SCRIPT_REPO_BLOCKED :
		!g_strcmp0(told, "withdrawn") ? SCRIPT_REPO_WITHDRAWN : SCRIPT_REPO_UNREVIEWED;
}

static gchar *registry_path(void) {
	return g_build_filename(siril_get_script_repos_dir(), REGISTRY_FILE, NULL);
}

/* Updates the registry from its file, which another instance of Siril may have changed.
 * Returns FALSE if it does not exist or is invalid */
static gboolean read_registry(void) {
	gchar *path = registry_path();
	gchar *content = NULL;
	gsize length = 0;
	if (!g_file_get_contents(path, &content, &length, NULL)) {
		g_free(path);
		return FALSE;
	}
	if (!g_strcmp0(content, registry_content)) {
		g_free(content);
		g_free(path);
		return TRUE;
	}

	yyjson_doc *doc = yyjson_read(content, length, 0);
	yyjson_val *root = yyjson_doc_get_root(doc);
	yyjson_val *repositories = yyjson_obj_get(root, "repositories");
	if (yyjson_get_sint(yyjson_obj_get(root, "schema")) != REGISTRY_SCHEMA || !yyjson_is_arr(repositories)) {
		siril_log_error(_("The list of your script repositories, %s, is invalid and is ignored\n"), path);
		gchar *backup = g_strconcat(path, ".invalid", NULL);
		if (g_rename(path, backup))
			siril_log_debug("could not rename %s\n", path);
		g_free(backup);
		g_free(content);
		g_free(path);
		yyjson_doc_free(doc);
		return FALSE;
	}

	read_repo(g_ptr_array_index(registry, 0), yyjson_obj_get(root, "official"));
	GPtrArray *repos = g_ptr_array_new();
	g_ptr_array_add(repos, g_ptr_array_index(registry, 0));
	size_t i, n;
	yyjson_val *item;
	yyjson_arr_foreach(repositories, i, n, item) {
		const char *url = yyjson_get_str(yyjson_obj_get(item, "url"));
		gchar *key = script_repo_url_key(url);
		if (key) {
			script_repo *repo = find_key(key);
			if (!repo)
				repo = new_third_party_repo(url);
			if (!repo->official) {
				read_repo(repo, item);
				g_ptr_array_add(repos, repo);
			}
			g_free(key);
		}
	}
	g_ptr_array_unref(registry);	// the repositories themselves are never freed
	registry = repos;
	yyjson_doc_free(doc);
	g_free(registry_content);
	registry_content = content;
	g_free(path);
	return TRUE;
}

static int compare_strings(gconstpointer a, gconstpointer b) {
	return strcmp(a, b);
}

static void write_set(yyjson_mut_doc *doc, yyjson_mut_val *obj, const char *name, GHashTable *set) {
	yyjson_mut_val *array = yyjson_mut_obj_add_arr(doc, obj, name);
	GList *items = g_list_sort(g_hash_table_get_keys(set), compare_strings);
	for (GList *l = items; l; l = l->next)
		yyjson_mut_arr_add_strcpy(doc, array, l->data);
	g_list_free(items);
}

static void write_repo(yyjson_mut_doc *doc, yyjson_mut_val *obj, const script_repo *repo) {
	if (!repo->official) {
		yyjson_mut_obj_add_strcpy(doc, obj, "url", repo->url);
		if (repo->id)
			yyjson_mut_obj_add_strcpy(doc, obj, "id", repo->id);
		if (repo->name)
			yyjson_mut_obj_add_strcpy(doc, obj, "name", repo->name);
		if (repo->branch)
			yyjson_mut_obj_add_strcpy(doc, obj, "branch", repo->branch);
		yyjson_mut_obj_add_bool(doc, obj, "approved", repo->was_approved);
		if (repo->warned)
			yyjson_mut_obj_add_bool(doc, obj, "warned", TRUE);
		if (repo->told == SCRIPT_REPO_BLOCKED || repo->told == SCRIPT_REPO_WITHDRAWN)
			yyjson_mut_obj_add_str(doc, obj, "told", repo->told == SCRIPT_REPO_BLOCKED ? "blocked" : "withdrawn");
	}
	if (repo->updates != REPO_UPDATE_DEFAULT)
		yyjson_mut_obj_add_bool(doc, obj, "auto_update", repo->updates == REPO_UPDATE_AUTO);
	if (repo->last_check)
		yyjson_mut_obj_add_sint(doc, obj, "last_check", repo->last_check);
	write_set(doc, obj, "selected", repo->selected);
	write_set(doc, obj, "startup", repo->startup);
}

static void write_registry(void) {
	yyjson_mut_doc *doc = yyjson_mut_doc_new(NULL);
	yyjson_mut_val *root = yyjson_mut_obj(doc);
	yyjson_mut_doc_set_root(doc, root);
	yyjson_mut_obj_add_int(doc, root, "schema", REGISTRY_SCHEMA);
	write_repo(doc, yyjson_mut_obj_add_obj(doc, root, "official"), g_ptr_array_index(registry, 0));
	yyjson_mut_val *repositories = yyjson_mut_obj_add_arr(doc, root, "repositories");
	for (guint i = 1; i < registry->len; i++)
		write_repo(doc, yyjson_mut_arr_add_obj(doc, repositories), g_ptr_array_index(registry, i));

	size_t length = 0;
	char *json = yyjson_mut_write(doc, YYJSON_WRITE_PRETTY, &length);
	yyjson_mut_doc_free(doc);
	gchar *path = registry_path();
	GError *error = NULL;
	g_mkdir_with_parents(siril_get_script_repos_dir(), 0755);
	if (!json || !g_file_set_contents(path, json, length, &error)) {
		siril_log_error(_("Could not save the list of your script repositories: %s\n"), error ? error->message : path);
		g_clear_error(&error);
	} else {
		replace_string(&registry_content, json);
	}
	g_free(path);
	free(json);
}

/* To be called around all changes of the stored fields, including the lock of the
 * registry. Reading the file first keeps the changes made by other instances */
static script_file_lock *begin_change(void) {
	script_repos_lock();
	script_file_lock *lock = script_repos_file_lock(REGISTRY_LOCK, 2000);
	if (!lock)
		siril_log_debug("could not lock the script repositories file\n");
	read_registry();
	return lock;
}

static void end_change(script_file_lock *lock) {
	write_registry();
	script_repos_file_unlock(lock);
	script_repos_unlock();
}

void script_repos_save(void) {
	script_repos_lock();
	script_file_lock *lock = script_repos_file_lock(REGISTRY_LOCK, 2000);
	write_registry();
	script_repos_file_unlock(lock);
	script_repos_unlock();
}

/* Before this registry existed, the paths of the scripts were in the preferences. These
 * are not changed, for previous versions */
static void import_paths(GSList *paths, GHashTable *set) {
	for (GSList *l = paths; l; l = l->next) {
		gchar *relative_path = script_path_below(siril_get_old_scripts_repo_path(), l->data);
		if (relative_path)
			g_hash_table_add(set, relative_path);
	}
}

static void load_registry(void) {
	registry = g_ptr_array_new();
	script_repo *official = new_repo(SCRIPT_REPOSITORY_URL, siril_get_scripts_repo_path(), TRUE);
	official->id = g_strdup(OFFICIAL_REPO_ID);
	g_ptr_array_add(registry, official);
	if (!read_registry()) {
		import_paths(com.pref.selected_scripts, official->selected);
		import_paths(com.pref.startup_scripts, official->startup);
		if (g_hash_table_size(official->selected) || g_hash_table_size(official->startup))
			script_repos_save();
	}
}

GPtrArray *script_repos_get_all(void) {
	return registry;
}

script_repo *script_repos_get_official(void) {
	script_repos_lock();
	script_repo *repo = g_ptr_array_index(registry, 0);
	script_repos_unlock();
	return repo;
}

gboolean script_repos_has_third_party(void) {
	script_repos_lock();
	gboolean result = registry->len > 1;
	script_repos_unlock();
	return result;
}

script_repo *script_repos_find_url(const gchar *url) {
	gchar *key = script_repo_url_key(url);
	if (!key)
		return NULL;
	script_repos_lock();
	script_repo *repo = find_key(key);
	script_repos_unlock();
	g_free(key);
	return repo;
}

script_repo *script_repos_find_id(const gchar *id) {
	script_repo *found = NULL;
	script_repos_lock();
	for (guint i = 0; i < registry->len && !found; i++) {
		script_repo *repo = g_ptr_array_index(registry, i);
		if (!g_strcmp0(repo->id, id))
			found = repo;
	}
	script_repos_unlock();
	return found;
}

/* Returns the repository that contains a local file, and its path in it if
 * relative_path is not NULL (to be freed), or NULL if it is not in a repository */
script_repo *script_repos_lookup_path(const gchar *path, gchar **relative_path) {
	script_repo *found = NULL;
	gchar *below = NULL;
	script_repos_lock();
	for (guint i = 0; i < registry->len && !found; i++) {
		script_repo *repo = g_ptr_array_index(registry, i);
		below = script_path_below(repo->path, path);
		if (below)
			found = repo;
	}
	script_repos_unlock();
	if (relative_path)
		*relative_path = below;
	else g_free(below);
	return found;
}

/* A readable identifier that no approved repository can have */
static gchar *make_unreviewed_id(const gchar *key) {
	GString *id = g_string_new(UNREVIEWED_ID_PREFIX);
	for (const gchar *c = strrchr(key, '/') + 1; *c; c++)
		g_string_append_c(id, g_ascii_isalnum(*c) ? *c : '-');
	gsize length = id->len;
	for (int i = 2; script_repos_find_id(id->str); i++) {
		g_string_truncate(id, length);
		g_string_append_printf(id, "-%d", i);
	}
	return g_string_free(id, FALSE);
}

/* Registers a repository, whose local clone must exist or will be made by the next
 * synchronisation. name is only used if it is not in the list of approved ones.
 * Returns the existing repository if it is already registered, NULL if the URL is not
 * allowed */
script_repo *script_repos_add(const gchar *url, const gchar *branch, const gchar *name, gboolean approved) {
	if (!script_repo_url_is_allowed(url))
		return NULL;
	script_file_lock *lock = begin_change();
	script_repo *repo = script_repos_find_url(url);
	if (!repo) {
		repo = new_third_party_repo(url);
		const approved_repo *entry = script_trust_find_approved(script_trust_get_current(), url);
		repo->was_approved = approved;
		repo->branch = g_strdup(branch);
		repo->name = g_strdup(entry ? entry->name : name);
		repo->id = entry ? g_strdup(entry->id) : make_unreviewed_id(repo->key);
		g_ptr_array_add(registry, repo);
	}
	end_change(lock);
	return repo;
}

/* Forgets a third-party repository. Does not delete its local clone */
void script_repos_remove(script_repo *repo) {
	if (repo->official)
		return;
	script_file_lock *lock = begin_change();
	g_ptr_array_remove(registry, repo);
	end_change(lock);
}

script_repo_state script_repo_get_state(const script_repo *repo) {
	if (repo->official)
		return SCRIPT_REPO_OFFICIAL;
	script_repos_lock();
	script_repo_state state = script_trust_get_state(script_trust_get_current(), repo->url,
			repo->origin, repo->was_approved);
	script_repos_unlock();
	return state;
}

gboolean script_repo_updates_automatically(const script_repo *repo) {
	switch (script_repo_get_state(repo)) {
		case SCRIPT_REPO_OFFICIAL:
		case SCRIPT_REPO_APPROVED:
		case SCRIPT_REPO_LEGACY:
			return com.pref.auto_script_update && repo->updates != REPO_UPDATE_MANUAL;
		case SCRIPT_REPO_UNREVIEWED:
			return com.pref.auto_script_update && repo->updates == REPO_UPDATE_AUTO;
		default:
			return FALSE;
	}
}

void script_repo_set_updates(script_repo *repo, repo_update_policy updates) {
	script_file_lock *lock = begin_change();
	repo->updates = updates;
	end_change(lock);
}

void script_repo_set_warned(script_repo *repo) {
	script_file_lock *lock = begin_change();
	repo->warned = TRUE;
	end_change(lock);
}

/* The user chose to keep a repository that is no longer approved */
void script_repo_keep_withdrawn(script_repo *repo) {
	script_file_lock *lock = begin_change();
	repo->was_approved = FALSE;
	repo->updates = REPO_UPDATE_DEFAULT;
	repo->told = SCRIPT_REPO_UNREVIEWED;
	gchar *id = make_unreviewed_id(repo->key);
	g_free(repo->id);
	repo->id = id;
	end_change(lock);
}

/* Name of a repository for the user. That of the unreviewed ones is their own choice,
 * and could be misleading: it comes with their address. To be freed */
gchar *script_repo_display_name(const script_repo *repo) {
	gchar *name = NULL;
	script_repos_lock();
	const approved_repo *entry = script_trust_find_approved(script_trust_get_current(), repo->url);
	if (repo->official)
		name = g_strdup(_("Siril team"));
	else if (entry)
		name = g_strdup(entry->name);
	else if (repo->was_approved && repo->name)
		name = g_strdup(repo->name);
	else name = repo->name ? g_strdup_printf("%s (%s)", repo->name, repo->key) : g_strdup(repo->key);
	script_repos_unlock();
	return name;
}

/************************* scripts *************************/

static int compare_scripts(gconstpointer a, gconstpointer b) {
	const repo_script *script_a = *(const repo_script * const *) a, *script_b = *(const repo_script * const *) b;
	if (script_a->category != script_b->category)
		return script_a->category < script_b->category ? -1 : 1;
	int cmp = g_strcmp0(script_a->folder, script_b->folder);
	if (cmp)
		return cmp;
	gchar *name_a = g_utf8_casefold(script_a->name, -1), *name_b = g_utf8_casefold(script_b->name, -1);
	cmp = g_utf8_collate(name_a, name_b);
	g_free(name_a);
	g_free(name_b);
	return cmp ? cmp : strcmp(script_a->path, script_b->path);
}

/* Sets the scripts of a repository from the paths of all its files. This takes ownership
 * of the manifest, which can be NULL */
void script_repo_set_scripts(script_repo *repo, GPtrArray *paths, script_manifest *manifest) {
	GPtrArray *scripts = g_ptr_array_new_with_free_func(repo_script_free);
	for (guint i = 0; i < paths->len; i++) {
		const gchar *path = g_ptr_array_index(paths, i);
		script_category category;
		gchar *folder = NULL;
		if (!g_utf8_validate(path, -1, NULL) || !script_repo_classify(path, repo->official, &category, &folder))
			continue;
		script_info info;
		gchar *full_path = script_repo_script_path(repo, path);
		if (script_info_read(full_path, &info)) {
			repo_script *script = g_new0(repo_script, 1);
			const repo_script *details = manifest ? g_hash_table_lookup(manifest->scripts, path) : NULL;
			script->path = g_strdup(path);
			script->name = details && details->name ? g_strdup(details->name) : g_path_get_basename(path);
			if (details) {
				script->summary = g_strdup(details->summary);
				script->version = g_strdup(details->version);
			}
			script->category = category;
			script->folder = g_steal_pointer(&folder);
			script->python = info.python;
			script->compatible = info.compatible;
			script->requirement = g_steal_pointer(&info.requirement);
			script->startup_capable = info.startup_capable;
			g_ptr_array_add(scripts, script);
			script_info_clear(&info);
		}
		g_free(full_path);
		g_free(folder);
	}
	g_ptr_array_sort(scripts, compare_scripts);

	script_repos_lock();
	g_ptr_array_unref(repo->scripts);
	repo->scripts = scripts;
	script_manifest_free(repo->manifest);
	repo->manifest = manifest;
	script_repos_unlock();
}

const repo_script *script_repo_get_script(const script_repo *repo, const gchar *relative_path) {
	for (guint i = 0; i < repo->scripts->len; i++) {
		const repo_script *script = g_ptr_array_index(repo->scripts, i);
		if (!strcmp(script->path, relative_path))
			return script;
	}
	return NULL;
}

/* Local path of a script, to be freed */
gchar *script_repo_script_path(const script_repo *repo, const gchar *relative_path) {
	return g_canonicalize_filename(relative_path, repo->path);
}

static void set_member(script_repo *repo, gboolean startup, const gchar *relative_path, gboolean member) {
	script_file_lock *lock = begin_change();
	GHashTable *set = startup ? repo->startup : repo->selected;
	if (member)
		g_hash_table_add(set, g_strdup(relative_path));
	else g_hash_table_remove(set, relative_path);
	end_change(lock);
}

void script_repo_set_selected(script_repo *repo, const gchar *relative_path, gboolean selected) {
	set_member(repo, FALSE, relative_path, selected);
}

void script_repo_set_startup(script_repo *repo, const gchar *relative_path, gboolean startup) {
	set_member(repo, TRUE, relative_path, startup);
}

/* While a script is in both the official and the legacy repositories, only the official
 * one is listed. The registry must be locked */
gboolean script_repo_is_listed(const script_repo *repo, const repo_script *script) {
	if (script_repo_get_state(repo) != SCRIPT_REPO_LEGACY)
		return TRUE;
	const script_repo *official = script_repos_get_official();
	const gchar *name = strrchr(script->path, '/') + 1;	// it has a category
	for (guint i = 0; i < official->scripts->len; i++) {
		const repo_script *other = g_ptr_array_index(official->scripts, i);
		const gchar *slash = strrchr(other->path, '/');
		if (!strcmp(name, slash ? slash + 1 : other->path))
			return FALSE;
	}
	return TRUE;
}

/* Whether a script has to be in the Scripts menu. Core scripts always are, and the
 * others if they have been selected, unless the repositories are disabled. Selected
 * scripts are not hidden if they are not compatible: they can be since an update, and
 * their error message explains it. The registry must be locked */
gboolean script_repo_in_menu(const script_repo *repo, const repo_script *script) {
	if (repo->official && script->category == SCRIPT_CATEGORY_CORE)
		return script->compatible;
	return script_repo_is_listed(repo, script) && com.pref.use_scripts_repository && g_hash_table_contains(repo->selected, script->path) &&
		script_repo_state_can_run(script_repo_get_state(repo));
}

gboolean script_repos_have_startup_scripts(void) {
	gboolean found = com.pref.startup_scripts != NULL;
	script_repos_lock();
	for (guint i = 0; i < registry->len && !found; i++)
		found = g_hash_table_size(((script_repo *) g_ptr_array_index(registry, i))->startup) > 0;
	script_repos_unlock();
	return found;
}

/* Returns the local paths of the scripts to run at startup, to be freed. Those of the
 * user that are not in a repository come from the preferences */
GSList *script_repos_get_startup_paths(void) {
	GSList *paths = NULL;
	script_repos_lock();
	for (guint i = 0; i < registry->len && com.pref.use_scripts_repository; i++) {
		script_repo *repo = g_ptr_array_index(registry, i);
		GList *startup = g_list_sort(g_hash_table_get_keys(repo->startup), compare_strings);
		for (GList *l = startup; l; l = l->next) {
			gchar *path = script_repo_script_path(repo, l->data);
			if (g_file_test(path, G_FILE_TEST_IS_REGULAR))
				paths = g_slist_prepend(paths, path);
			else g_free(path);
		}
		g_list_free(startup);
	}
	for (GSList *l = com.pref.startup_scripts; l; l = l->next) {
		gchar *old = script_path_below(siril_get_old_scripts_repo_path(), l->data);
		gchar *in_repo = script_path_below(siril_get_script_repos_dir(), l->data);
		if (l->data && !old && !in_repo)
			paths = g_slist_prepend(paths, g_strdup(l->data));
		g_free(old);
		g_free(in_repo);
	}
	script_repos_unlock();
	return g_slist_reverse(paths);
}

/* A machine where Siril is only used without its GUI does not get new blocks */
static void warn_old_list(const script_repo *repo) {
	static gint warned = FALSE;
	int age = script_trust_get_age();
	if (com.headless && !repo->official && age > 30 && g_atomic_int_compare_and_exchange(&warned, FALSE, TRUE))
		siril_log_warning(_("The list of approved script repositories is %d days old, run siril-cli --sync_scripts to update it\n"), age);
}

/* Tells if a script may be run: this has to be called before running any file.
 * Everything that is not in our directory is allowed, in particular the scripts of the
 * user. If not, reason is set if it is not NULL, to be freed */
gboolean script_repos_check_path(const gchar *path, gchar **reason) {
	gchar *below = script_path_below(siril_get_script_repos_dir(), path);
	if (!below)
		return TRUE;
	g_free(below);

	gboolean allowed = FALSE;
	gchar *message = NULL;
	script_repo *repo = script_repos_lookup_path(path, NULL);
	if (!repo) {
		message = g_strdup_printf(_("%s is not in one of your script repositories"), path);
	} else {
		script_repos_lock();
		allowed = script_repo_state_can_run(script_repo_get_state(repo));
		if (!allowed) {
			gchar *name = script_repo_display_name(repo);
			const blocked_repo *block = script_trust_find_blocked(script_trust_get_current(), repo->url);
			if (!block && repo->origin)
				block = script_trust_find_blocked(script_trust_get_current(), repo->origin);
			message = g_strdup_printf(_("the repository %s has been blocked by the Siril team (%s)"), name,
					block && block->reason ? block->reason : _("no reason given"));
			g_free(name);
		}
		script_repos_unlock();
	}
	if (allowed)
		warn_old_list(repo);
	if (!allowed && reason)
		*reason = message;
	else g_free(message);
	return allowed;
}

static void count_running(const gchar *path, int change) {
	script_repo *repo = script_repos_lookup_path(path, NULL);
	if (repo)
		g_atomic_int_add(&repo->running, change);
}

/* The files of a repository are not updated while one of its scripts is running */
void script_repos_script_started(const gchar *path) {
	count_running(path, 1);
}

void script_repos_script_ended(const gchar *path) {
	count_running(path, -1);
}

/* Finds a Python script by its file name, or "id:file name" for a given repository.
 * Otherwise the repositories are searched by decreasing trust. Returns its local path, to
 * be freed, or NULL. error is then set if there is more to say than that it was not
 * found, to be freed */
gchar *script_repos_resolve(const gchar *name, gchar **error) {
	static const script_repo_state order[] = { SCRIPT_REPO_OFFICIAL, SCRIPT_REPO_APPROVED,
		SCRIPT_REPO_LEGACY, SCRIPT_REPO_WITHDRAWN, SCRIPT_REPO_UNREVIEWED, SCRIPT_REPO_BLOCKED };
	gchar *result = NULL;
	*error = NULL;
	script_repos_lock();
	const gchar *colon = strchr(name, ':');
	gchar *id = colon ? g_strndup(name, colon - name) : NULL;
	const script_repo *only = id ? script_repos_find_id(id) : NULL;
	g_free(id);
	if (only)
		name = colon + 1;

	for (guint level = 0; level < G_N_ELEMENTS(order) && !result && !*error; level++) {
		GString *found = g_string_new(NULL);
		int nb = 0;
		for (guint i = 0; i < registry->len; i++) {
			const script_repo *repo = g_ptr_array_index(registry, i);
			if ((only && repo != only) || script_repo_get_state(repo) != order[level])
				continue;
			for (guint j = 0; j < repo->scripts->len; j++) {
				const repo_script *script = g_ptr_array_index(repo->scripts, j);
				gchar *basename = g_path_get_basename(script->path);
				if (script->python && (!strcmp(basename, name) || !strcmp(script->path, name))) {
					g_string_append_printf(found, "%s%s:%s", nb ? ", " : "", repo->id, script->path);
					if (!nb++)
						result = script_repo_script_path(repo, script->path);
				}
				g_free(basename);
			}
		}
		if (nb > 1) {
			*error = g_strdup_printf(_("several scripts have this name, use one of: %s"), found->str);
			g_clear_pointer(&result, g_free);
		}
		g_string_free(found, TRUE);
	}
	script_repos_unlock();
	return result;
}
