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
#ifndef SRC_IO_SCRIPT_SYNC_H_
#define SRC_IO_SCRIPT_SYNC_H_

#include <glib.h>

#include "io/script_repos.h"

/* Synchronisation of the script repositories with their remotes. Except where noted,
 * these functions are slow and must not be called in the GTK thread. */

/* a repository that has been downloaded, before the user accepts it */
typedef struct {
	gchar *url;
	gchar *branch;
	gchar *path;		// temporary directory
	script_manifest *manifest;
	GPtrArray *files;	// paths of all its files
} staged_repo;

/* scripts selected by the user that are no longer in the repository they were in */
typedef struct {
	gchar *url;		// approved repository they moved to, NULL if they were deleted
	gchar *name;		// of this repository
	GPtrArray *scripts;	// their previous paths
} moved_scripts;

#ifdef HAVE_LIBGIT2

void script_sync_scan(script_repo *repo);
void script_sync_scan_all(void);

void script_sync_startup(void);
void script_sync_wait_for_startup(void);
int script_sync_all(gboolean manual);
int script_sync_repo(script_repo *repo, gboolean manual);
int script_sync_command_line(void);

gchar *script_sync_describe_update(script_repo *repo);
int script_sync_apply_update(script_repo *repo, GError **error);

staged_repo *script_sync_stage(const gchar *url, const gchar *branch, GError **error);
script_repo *script_sync_accept(staged_repo *staged, GError **error);
void script_sync_discard(staged_repo *staged);
gboolean script_sync_remove(script_repo *repo, gboolean delete_files, GError **error);
void script_sync_cancel(void);		// can be called in any thread

GPtrArray *script_sync_find_moved(void);
void script_sync_accept_moved(const moved_scripts *moved);

#endif
#endif
