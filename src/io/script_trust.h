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
#ifndef SRC_IO_SCRIPT_TRUST_H_
#define SRC_IO_SCRIPT_TRUST_H_

#include <glib.h>

/* The list of script repositories maintained by the Siril team: those that are
 * approved, and those that are blocked. See notifications/script_repositories.json */

typedef struct {
	gchar *id;
	gchar *name;
	gchar *author;
	gchar *summary;
	gchar *url;
	gchar *branch;		// NULL for the default branch of the repository
	gchar **keys;		// match keys of url and of the previous addresses
	gchar **replaces;	// scripts of the legacy repository that moved to this one
	gboolean legacy;	// this is the legacy repository
} approved_repo;

typedef struct {
	gchar *key;		// match key, or "host/path/" for all repositories below it
	gchar *since;
	gchar *reason;
	gchar *info;		// URL
} blocked_repo;

typedef struct {
	gint64 serial;
	GPtrArray *approved;	// approved_repo *
	GPtrArray *blocked;	// blocked_repo *
} script_trust_list;

typedef enum {
	SCRIPT_REPO_OFFICIAL,
	SCRIPT_REPO_APPROVED,
	SCRIPT_REPO_LEGACY,
	SCRIPT_REPO_UNREVIEWED,
	SCRIPT_REPO_WITHDRAWN,	// was approved and is no longer
	SCRIPT_REPO_BLOCKED
} script_repo_state;

script_trust_list *script_trust_list_parse(const gchar *json, gssize length, GError **error);
void script_trust_list_free(script_trust_list *list);
gboolean script_trust_list_supersedes(const script_trust_list *list, const script_trust_list *current);

const approved_repo *script_trust_find_approved(const script_trust_list *list, const gchar *url);
const blocked_repo *script_trust_find_blocked(const script_trust_list *list, const gchar *url);

script_repo_state script_trust_get_state(const script_trust_list *list, const gchar *url,
		const gchar *origin_url, gboolean was_approved);
gboolean script_repo_state_can_run(script_repo_state state);

/* the list in use */
extern const gchar *SCRIPT_TRUST_LIST_URL;
const script_trust_list *script_trust_get_current(void);
gboolean script_trust_apply(const gchar *json, gssize length);
gboolean script_trust_refresh(guint max_age);
gboolean script_trust_is_fresh(guint max_age);
int script_trust_get_age(void);

#endif
