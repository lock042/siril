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

#include "io/script_trust.h"

/* Registry of the script repositories.
 *
 * A script is identified by its repository and its path in it, relative to the root
 * and with '/' separators on all systems, as in the git index.
 *
 * Everything is stored in the directory of siril_get_script_repos_dir(). It must stay
 * out of the other directories of Siril, that Python scripts may write to: a script
 * could otherwise allow a blocked repository or alter the scripts of another one. */

extern const gchar *SCRIPT_REPOSITORY_URL;

#define OFFICIAL_REPO_ID "siril"
/* The identifiers of unreviewed repositories start with this, those of approved ones
 * cannot */
#define UNREVIEWED_ID_PREFIX "x-"
#define SCRIPT_MANIFEST "siril-repo.json"

typedef enum {
	SCRIPT_CATEGORY_CORE,
	SCRIPT_CATEGORY_PREPROCESSING,
	SCRIPT_CATEGORY_PROCESSING,
	SCRIPT_CATEGORY_UTILITY,
	SCRIPT_CATEGORY_OTHER	// only in the official repository
} script_category;

typedef struct {
	gchar *path;		// in the repository
	gchar *name;		// to display
	gchar *summary;
	gchar *version;
	script_category category;
	gchar *folder;		// name of the directory for SCRIPT_CATEGORY_OTHER
	gboolean python;
	gboolean compatible;
	gchar *requirement;	// what makes it incompatible
	gboolean startup_capable;
} repo_script;

/* siril-repo.json */
typedef struct {
	gchar *name;
	gchar *author;
	gchar *description;
	gchar *homepage;
	gchar *support;
	GHashTable *scripts;	// path -> repo_script * with name, summary and version
} script_manifest;

typedef enum {
	REPO_UPDATE_DEFAULT = -1,	// depends on the state of the repository
	REPO_UPDATE_MANUAL,
	REPO_UPDATE_AUTO
} repo_update_policy;

typedef struct {
	/* these never change */
	gchar *url;		// address to fetch from
	gchar *key;		// for comparisons
	gchar *path;		// local directory
	gboolean official;	// repository of the Siril team

	/* stored */
	gchar *id;		// prefix for the pyscript command
	gchar *name;
	gchar *branch;		// NULL for the default branch
	gboolean was_approved;	// see script_trust_get_state()
	repo_update_policy updates;
	gint64 last_check;	// Unix time of the last successful synchronisation
	GHashTable *selected;	// set of the scripts in the menu
	GHashTable *startup;	// set of the scripts run at startup
	gboolean warned;	// the user was warned before running a script of it
	script_repo_state told;	// last blocked or withdrawn state the user was told about

	/* state of the session */
	gchar *origin;		// address the local clone was made from
	gboolean available;	// the local clone can be used
	gboolean update_available;	// an update is waiting for the user
	gchar *error;		// of the last synchronisation
	script_manifest *manifest;
	GPtrArray *scripts;	// repo_script *
	gint running;		// number of scripts of the repository being run
} script_repo;

/* The functions below lock the registry as needed. To go through the repositories, or
 * to use their fields that can change, lock it too. Repositories are never freed: a
 * pointer stays valid after it is removed. */
void script_repos_lock(void);
void script_repos_unlock(void);

GPtrArray *script_repos_get_all(void);
script_repo *script_repos_get_official(void);
script_repo *script_repos_find_url(const gchar *url);
script_repo *script_repos_find_id(const gchar *id);
script_repo *script_repos_lookup_path(const gchar *path, gchar **relative_path);
gboolean script_repos_has_third_party(void);

script_repo *script_repos_add(const gchar *url, const gchar *branch, const gchar *name, gboolean approved);
void script_repos_remove(script_repo *repo);
void script_repos_save(void);

script_repo_state script_repo_get_state(const script_repo *repo);
gboolean script_repo_updates_automatically(const script_repo *repo);
void script_repo_set_updates(script_repo *repo, repo_update_policy updates);
void script_repo_set_warned(script_repo *repo);
void script_repo_keep_withdrawn(script_repo *repo);
gchar *script_repo_display_name(const script_repo *repo);

/* scripts */
void script_repo_set_scripts(script_repo *repo, GPtrArray *paths, script_manifest *manifest);
const repo_script *script_repo_get_script(const script_repo *repo, const gchar *relative_path);
gchar *script_repo_script_path(const script_repo *repo, const gchar *relative_path);
void script_repo_set_selected(script_repo *repo, const gchar *relative_path, gboolean selected);
void script_repo_set_startup(script_repo *repo, const gchar *relative_path, gboolean startup);
gboolean script_repo_is_listed(const script_repo *repo, const repo_script *script);
gboolean script_repo_in_menu(const script_repo *repo, const repo_script *script);
gboolean script_repos_have_startup_scripts(void);
GSList *script_repos_get_startup_paths(void);

gboolean script_repos_check_path(const gchar *path, gchar **reason);
void script_repos_script_started(const gchar *path);
void script_repos_script_ended(const gchar *path);
gchar *script_repos_resolve(const gchar *name, gchar **error);

/* contents of a repository */
gboolean script_repo_classify(const gchar *relative_path, gboolean official,
		script_category *category, gchar **folder);
const gchar *script_category_name(script_category category);
script_manifest *script_manifest_parse(const gchar *json, gssize length, GError **error);
void script_manifest_free(script_manifest *manifest);

/* addresses and local paths */
gchar *script_repo_url_key(const gchar *url);
gboolean script_repo_url_is_allowed(const gchar *url);
gchar *script_repo_dir_name(const gchar *url);
gchar *script_path_below(const gchar *root, const gchar *path);

/* lock between the instances of Siril */
typedef struct _script_file_lock script_file_lock;
script_file_lock *script_repos_file_lock(const gchar *name, guint timeout_ms);
void script_repos_file_unlock(script_file_lock *lock);

#endif
