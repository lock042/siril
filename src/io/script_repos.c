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

#include <limits.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_app_dirs.h"
#include "io/script_repos.h"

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

/************************* scripts *************************/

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

/* Returns the path in the repository of a local file, or NULL if it isn't in its
 * directory. Symbolic links are followed: a link to a script of the repository is this
 * script. Otherwise, the file does not need to exist. To be freed */
gchar *script_repo_relative_path(const script_repo *repo, const gchar *path) {
	if (!path || !*path)
		return NULL;
	gchar *result = NULL;

	gchar *real_root = resolve_path(repo->path);
	gchar *real_path = real_root ? resolve_path(path) : NULL;
	if (real_path)
		result = path_below(real_root, real_path);
	g_free(real_root);
	g_free(real_path);

	if (!result) {
		gchar *root = g_canonicalize_filename(repo->path, NULL);
		gchar *canonical = g_canonicalize_filename(path, NULL);
		result = path_below(root, canonical);
		g_free(root);
		g_free(canonical);
	}
	return result;
}

/* Returns the set of the paths in the repository of a list of local files, ignoring the
 * files that are not in it. To be freed with g_hash_table_destroy() */
GHashTable *script_repo_relative_paths(const script_repo *repo, GSList *paths) {
	GHashTable *set = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, NULL);
	for (GSList *l = paths; l; l = l->next) {
		gchar *relative_path = script_repo_relative_path(repo, l->data);
		if (relative_path)
			g_hash_table_add(set, relative_path);
	}
	return set;
}

/* Finds a script of the repository in a list of local files */
GSList *script_repo_find_script(const script_repo *repo, GSList *paths, const gchar *relative_path) {
	for (GSList *l = paths; l; l = l->next) {
		gchar *other = script_repo_relative_path(repo, l->data);
		gboolean found = !g_strcmp0(other, relative_path);
		g_free(other);
		if (found)
			return l;
	}
	return NULL;
}

/************************* repositories *************************/

const script_repo *script_repos_get_official(void) {
	static script_repo official = { .official = TRUE };
	static gsize initialized = 0;
	if (g_once_init_enter(&initialized)) {
		official.url = SCRIPT_REPOSITORY_URL;
		official.path = siril_get_scripts_repo_path();
		g_once_init_leave(&initialized, 1);
	}
	return &official;
}

/* Returns the repository that contains a local file, and its path in it if
 * relative_path is not NULL (to be freed), or NULL if it is not in a repository */
const script_repo *script_repos_lookup_path(const gchar *path, gchar **relative_path) {
	const script_repo *repo = script_repos_get_official();
	gchar *found = script_repo_relative_path(repo, path);
	if (relative_path)
		*relative_path = found;
	else g_free(found);
	return found ? repo : NULL;
}
