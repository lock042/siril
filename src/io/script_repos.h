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
#ifndef SRC_IO_SCRIPT_REPOS_H_
#define SRC_IO_SCRIPT_REPOS_H_

#include <glib.h>

extern const gchar *SCRIPT_REPOSITORY_URL;

/* A script is identified by its repository and its path in it, relative to the root
 * and with '/' separators on all systems, as in the git index. */

typedef struct {
	const gchar *url;	// address to fetch from
	const gchar *path;	// local directory
	gboolean official;	// repository of the Siril team
} script_repo;

const script_repo *script_repos_get_official(void);
const script_repo *script_repos_lookup_path(const gchar *path, gchar **relative_path);

gchar *script_repo_relative_path(const script_repo *repo, const gchar *path);
GHashTable *script_repo_relative_paths(const script_repo *repo, GSList *paths);
GSList *script_repo_find_script(const script_repo *repo, GSList *paths, const gchar *relative_path);

/* addresses of repositories */
gchar *script_repo_url_key(const gchar *url);
gboolean script_repo_url_is_allowed(const gchar *url);
gchar *script_repo_dir_name(const gchar *url);

#endif
