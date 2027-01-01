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

#include "core/siril.h"

#ifdef HAVE_LIBGIT2

#include <string.h>
#include <glib/gstdio.h>
#include <git2.h>

#include "core/gui_iface.h"
#include "core/proto.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "io/script_repos.h"
#include "io/script_sync.h"
#include "io/script_trust.h"
#include "io/siril_git.h"

/* Third-party repositories are handled with more care than ours: what has been fetched
 * is in INCOMING_REF and is validated before any file of it is written. */

#define INCOMING_REF "refs/siril/incoming"
#define STAGING_PREFIX ".staging-"
#define STAGING_MAX_AGE (24 * 3600)	// seconds
#define SYNC_LOCK "sync.lock"
#define MAX_TRANSFER_SIZE ((size_t) 200 * 1024 * 1024)
#define MAX_MANIFEST_SIZE (1024 * 1024)
#define MAX_FILES 20000
#define LIST_MAX_AGE (24 * 3600)	// seconds, for automatic updates
#define LIST_MAX_AGE_MANUAL 60
#define LIST_WAIT 10			// seconds, for startup scripts
#define SYNC_WAIT 30

/* only for the tests: directory of the repositories to use instead of the remote ones */
static const gchar *local_remotes = NULL;

static gint sync_cancelled = FALSE;

/* Stops the transfer in progress */
void script_sync_cancel(void) {
	g_atomic_int_set(&sync_cancelled, TRUE);
}

static GQuark sync_error_quark(void) {
	return g_quark_from_static_string("siril-script-sync");
}

static void set_error(GError **error, const gchar *format, ...) G_GNUC_PRINTF(2, 3);
static void set_error(GError **error, const gchar *format, ...) {
	va_list args;
	va_start(args, format);
	gchar *message = g_strdup_vprintf(format, args);
	va_end(args);
	if (error && !*error)
		*error = g_error_new_literal(sync_error_quark(), 1, message);
	g_free(message);
}

static void set_git_error(GError **error) {
	const git_error *e = git_error_last();
	set_error(error, "%s", e && e->message ? e->message : _("unknown git error"));
}

/************************* reading a local clone *************************/

typedef struct {
	GPtrArray *files;
	gboolean unsupported;	// contains links or other repositories
} tree_content;

static int list_tree_entry(const char *root, const git_tree_entry *entry, void *payload) {
	tree_content *content = payload;
	git_filemode_t mode = git_tree_entry_filemode(entry);
	if (mode == GIT_FILEMODE_LINK || mode == GIT_FILEMODE_COMMIT)
		content->unsupported = TRUE;
	else if (mode != GIT_FILEMODE_TREE)
		g_ptr_array_add(content->files, g_strconcat(root, git_tree_entry_name(entry), NULL));
	return content->files->len > MAX_FILES ? -1 : 0;
}

static script_manifest *read_manifest(git_repository *repo, git_tree *tree, GError **error) {
	git_tree_entry *entry = NULL;
	git_blob *blob = NULL;
	script_manifest *manifest = NULL;
	if (git_tree_entry_bypath(&entry, tree, SCRIPT_MANIFEST) || git_tree_entry_type(entry) != GIT_OBJECT_BLOB) {
		set_error(error, _("it has no %s file: this is not a repository of Siril scripts"), SCRIPT_MANIFEST);
	} else if (git_blob_lookup(&blob, repo, git_tree_entry_id(entry))) {
		set_git_error(error);
	} else if (git_blob_rawsize(blob) > MAX_MANIFEST_SIZE) {
		set_error(error, _("its %s file is too large"), SCRIPT_MANIFEST);
	} else {
		manifest = script_manifest_parse(git_blob_rawcontent(blob), git_blob_rawsize(blob), error);
	}
	git_blob_free(blob);
	git_tree_entry_free(entry);
	return manifest;
}

/* Gets the files of a commit, and its manifest for third-party repositories, for which
 * this also checks that the commit can be used.
 * Returns the files, to be freed with g_ptr_array_unref(), or NULL and sets error */
static GPtrArray *read_commit(git_repository *repo, const git_oid *id, gboolean official,
		script_manifest **manifest, GError **error) {
	git_commit *commit = NULL;
	git_tree *tree = NULL;
	tree_content content = { g_ptr_array_new_with_free_func(g_free), FALSE };
	gboolean valid = FALSE;
	*manifest = NULL;

	if (git_commit_lookup(&commit, repo, id) || git_commit_tree(&tree, commit)) {
		set_git_error(error);
	} else if (git_tree_walk(tree, GIT_TREEWALK_PRE, list_tree_entry, &content)) {
		if (content.files->len > MAX_FILES)
			set_error(error, _("it has too many files"));
		else set_git_error(error);
	} else if (official) {
		valid = TRUE;
	} else if (content.unsupported) {
		set_error(error, _("it has symbolic links or submodules, which are not supported"));
	} else {
		*manifest = read_manifest(repo, tree, error);
		valid = *manifest != NULL;
	}
	git_tree_free(tree);
	git_commit_free(commit);
	if (!valid)
		g_clear_pointer(&content.files, g_ptr_array_unref);
	return content.files;
}

static gchar *get_origin(git_repository *repo) {
	git_remote *remote = NULL;
	gchar *url = NULL;
	if (!git_remote_lookup(&remote, repo, "origin"))
		url = g_strdup(git_remote_url(remote));
	git_remote_free(remote);
	return url;
}

/* Lists the scripts of the local clone of a repository. This does not use the network
 * and is quick */
void script_sync_scan(script_repo *repo) {
	git_repository *git_repo = NULL;
	git_oid id;
	GPtrArray *files = NULL;
	script_manifest *manifest = NULL;
	gchar *origin = NULL;
	GError *error = NULL;
	if (g_file_test(repo->path, G_FILE_TEST_IS_DIR)) {
		if (siril_repository_open(&git_repo, repo->path)) {
			siril_log_debug("could not open %s\n", repo->path);
		} else {
			origin = get_origin(git_repo);
			if (!git_reference_name_to_id(&id, git_repo, "HEAD"))
				files = read_commit(git_repo, &id, repo->official, &manifest, &error);
			if (error) {
				siril_log_warning("%s: %s\n", repo->key, error->message);
				g_clear_error(&error);
			}
		}
	}
	git_repository_free(git_repo);

	script_repos_lock();
	repo->available = files != NULL;
	g_free(repo->origin);
	repo->origin = origin;
	if (manifest && !script_trust_find_approved(script_trust_get_current(), repo->url)) {
		g_free(repo->name);
		repo->name = g_strdup(manifest->name);
	}
	script_repos_unlock();

	if (!files)
		files = g_ptr_array_new();
	script_repo_set_scripts(repo, files, manifest);
	g_ptr_array_unref(files);
}

/* Returns a copy of the list of repositories, to go through them without locking it */
static GPtrArray *copy_repositories(void) {
	GPtrArray *repos = g_ptr_array_new();
	script_repos_lock();
	GPtrArray *all = script_repos_get_all();
	for (guint i = 0; i < all->len; i++)
		g_ptr_array_add(repos, g_ptr_array_index(all, i));
	script_repos_unlock();
	return repos;
}

void script_sync_scan_all(void) {
	GPtrArray *repos = copy_repositories();
	for (guint i = 0; i < repos->len; i++)
		script_sync_scan(g_ptr_array_index(repos, i));
	g_ptr_array_unref(repos);
}

/************************* third-party repositories *************************/

static int check_transfer_size(const git_indexer_progress *stats, void *payload) {
	if (g_atomic_int_get(&sync_cancelled)) {
		set_error(payload, _("cancelled"));
		return GIT_EUSER;
	}
	if (stats->received_bytes > MAX_TRANSFER_SIZE) {
		set_error(payload, _("it is larger than %d MB"), (int) (MAX_TRANSFER_SIZE / 1024 / 1024));
		return GIT_EUSER;
	}
	return 0;
}

/* The address with the .git suffix. Without it, GitLab answers with a redirection */
static gchar *full_url(const gchar *url) {
	gchar *result = g_strdup(url);
	size_t length = strlen(result);
	while (length && result[length - 1] == '/')
		result[--length] = '\0';
	if (!g_str_has_suffix(result, ".git")) {
		gchar *with_suffix = g_strconcat(result, ".git", NULL);
		g_free(result);
		result = with_suffix;
	}
	return result;
}

/* A repository that redirects to another address has moved, or been taken over: this is
 * not followed, as the other address may be blocked, or not be the one that was approved */
static gboolean check_remote(const gchar *url, GError **error) {
	if (!script_repo_url_is_allowed(url)) {
		set_error(error, _("the address must be like https://gitlab.com/name/repository"));
		return FALSE;
	}
	if (!is_online()) {
		set_error(error, _("Siril is in offline mode"));
		return FALSE;
	}
	if (local_remotes)
		return TRUE;
	gchar *location = NULL;
	gchar *info_url = g_strconcat(url, "/info/refs?service=git-upload-pack", NULL);
	long code = http_get_status(info_url, &location);
	g_free(info_url);
	if (code >= 300 && code < 400)
		set_error(error, _("it has moved to %s"), location ? location : _("another address"));
	else if (code == 401 || code == 403 || code == 404)
		set_error(error, _("it does not exist or is private"));
	else if (code == 0)
		set_error(error, _("the server could not be reached"));
	else if (code != 200)
		set_error(error, _("the server answered with the HTTP error %ld"), code);
	g_free(location);
	return code == 200;
}

/* Fetches a single branch into INCOMING_REF. Sets id to its commit */
static gboolean fetch_incoming(git_repository *repo, const gchar *url, const gchar *branch,
		git_oid *id, GError **error) {
	git_remote *remote = NULL;
	git_buf default_branch = { 0 };
	gchar *refspec = NULL;
	GError *transfer_error = NULL;
	gboolean done = FALSE;
	git_fetch_options options = GIT_FETCH_OPTIONS_INIT;
	options.callbacks.transfer_progress = check_transfer_size;
	options.callbacks.payload = &transfer_error;
	options.download_tags = GIT_REMOTE_DOWNLOAD_TAGS_NONE;
	options.follow_redirects = GIT_REMOTE_REDIRECT_NONE;
	git_remote_connect_options connect_options = GIT_REMOTE_CONNECT_OPTIONS_INIT;
	connect_options.follow_redirects = GIT_REMOTE_REDIRECT_NONE;

	g_atomic_int_set(&sync_cancelled, FALSE);
	gchar *local = local_remotes ? g_build_filename(local_remotes, strrchr(url, '/') + 1, NULL) : NULL;
	int retval = git_remote_create_anonymous(&remote, repo, local ? local : url);
	g_free(local);
	if (retval ||
			git_remote_connect_ext(remote, GIT_DIRECTION_FETCH, &connect_options)) {
		set_git_error(error);
		goto cleanup;
	}
	if (branch) {
		refspec = g_strdup_printf("+refs/heads/%s:%s", branch, INCOMING_REF);
	} else {
		if (git_remote_default_branch(&default_branch, remote)) {
			set_error(error, _("it is empty"));
			goto cleanup;
		}
		refspec = g_strdup_printf("+%s:%s", default_branch.ptr, INCOMING_REF);
	}
	git_strarray refspecs = { &refspec, 1 };
	if (git_remote_fetch(remote, &refspecs, &options, NULL)) {
		if (transfer_error)
			g_propagate_error(error, g_steal_pointer(&transfer_error));
		else set_git_error(error);
		goto cleanup;
	}
	if (git_reference_name_to_id(id, repo, INCOMING_REF)) {
		set_error(error, _("its branch %s does not exist"), branch ? branch : default_branch.ptr);
		goto cleanup;
	}
	done = TRUE;

cleanup:
	g_clear_error(&transfer_error);
	g_free(refspec);
	git_buf_dispose(&default_branch);
	git_remote_free(remote);
	return done;
}

static gboolean checkout_commit(git_repository *repo, const git_oid *id, GError **error) {
	git_object *commit = NULL;
	gboolean done = !git_object_lookup(&commit, repo, id, GIT_OBJECT_COMMIT) &&
		!git_reset(repo, commit, GIT_RESET_HARD, NULL);
	if (!done)
		set_git_error(error);
	git_object_free(commit);
	return done;
}

static void delete_staging(const gchar *path) {
	GError *error = NULL;
	if (g_file_test(path, G_FILE_TEST_IS_DIR) && !delete_directory(path, &error))
		siril_log_debug("could not delete %s: %s\n", path, error ? error->message : "");
	g_clear_error(&error);
}

/* Downloads that were interrupted. Recent ones can be those of another instance */
static void delete_old_staging(void) {
	GDir *dir = g_dir_open(siril_get_script_repos_dir(), 0, NULL);
	const gchar *name;
	while (dir && (name = g_dir_read_name(dir))) {
		if (!g_str_has_prefix(name, STAGING_PREFIX))
			continue;
		gchar *path = g_build_filename(siril_get_script_repos_dir(), name, NULL);
		GStatBuf st;
		if (!g_stat(path, &st) && g_get_real_time() / G_USEC_PER_SEC - (gint64) st.st_mtime > STAGING_MAX_AGE)
			delete_staging(path);
		g_free(path);
	}
	if (dir)
		g_dir_close(dir);
}

void script_sync_discard(staged_repo *staged) {
	if (!staged)
		return;
	if (staged->path)
		delete_staging(staged->path);
	g_free(staged->url);
	g_free(staged->branch);
	g_free(staged->path);
	script_manifest_free(staged->manifest);
	if (staged->files)
		g_ptr_array_unref(staged->files);
	g_free(staged);
}

/* Downloads and checks a repository, for the user to decide about it. It must then be
 * given to script_sync_accept() or script_sync_discard() */
staged_repo *script_sync_stage(const gchar *url, const gchar *branch, GError **error) {
	gchar *remote_url = full_url(url);
	git_repository *repo = NULL;
	git_remote *remote = NULL;
	git_oid id;
	staged_repo *staged = NULL;
	gboolean done = FALSE;
	if (!check_remote(remote_url, error))
		goto cleanup;

	staged = g_new0(staged_repo, 1);
	staged->url = g_strdup(remote_url);
	staged->branch = g_strdup(branch);
	gchar *name = g_strdup_printf("%s%08x", STAGING_PREFIX, g_random_int());
	staged->path = g_build_filename(siril_get_script_repos_dir(), name, NULL);
	g_free(name);
	g_mkdir_with_parents(siril_get_script_repos_dir(), 0755);

	if (git_repository_init(&repo, staged->path, 0) ||
			git_remote_create(&remote, repo, "origin", remote_url)) {
		set_git_error(error);
		goto cleanup;
	}
	if (!fetch_incoming(repo, remote_url, branch, &id, error))
		goto cleanup;
	staged->files = read_commit(repo, &id, FALSE, &staged->manifest, error);
	if (!staged->files)
		goto cleanup;
	if (git_repository_set_head_detached(repo, &id)) {
		set_git_error(error);
		goto cleanup;
	}
	done = checkout_commit(repo, &id, error);

cleanup:
	git_remote_free(remote);
	git_repository_free(repo);
	g_free(remote_url);
	if (!done) {
		script_sync_discard(staged);
		staged = NULL;
	}
	return staged;
}

/* Adds a downloaded repository. Takes ownership of staged. Returns NULL and sets error if
 * this fails */
script_repo *script_sync_accept(staged_repo *staged, GError **error) {
	script_repo *repo = NULL;
	script_repos_lock();
	const script_trust_list *list = script_trust_get_current();
	gboolean blocked = script_trust_find_blocked(list, staged->url) != NULL;
	gboolean approved = script_trust_find_approved(list, staged->url) != NULL;
	script_repos_unlock();
	if (blocked) {
		set_error(error, _("it has been blocked by the Siril team"));
		goto cleanup;
	}

	script_file_lock *lock = script_repos_file_lock(SYNC_LOCK, 10000);
	if (!lock) {
		set_error(error, _("another instance of Siril is updating the repositories"));
		goto cleanup;
	}
	repo = script_repos_find_url(staged->url);
	gboolean is_new = repo == NULL;
	if (is_new)
		repo = script_repos_add(staged->url, staged->branch, staged->manifest->name, approved);
	if (repo) {
		// left from a previous installation
		delete_staging(repo->path);
		if (g_rename(staged->path, repo->path)) {
			set_error(error, "%s", g_strerror(errno));
			if (is_new)
				script_repos_remove(repo);
			repo = NULL;
		} else {
			script_sync_scan(repo);
			repo->last_check = g_get_real_time() / G_USEC_PER_SEC;
			script_repos_save();
		}
	} else {
		set_error(error, _("the address is not allowed"));
	}
	script_repos_file_unlock(lock);

cleanup:
	script_sync_discard(staged);
	return repo;
}

/* Forgets a repository, and deletes its files if requested */
gboolean script_sync_remove(script_repo *repo, gboolean delete_files, GError **error) {
	if (repo->official)
		return FALSE;
	if (g_atomic_int_get(&repo->running) > 0) {
		set_error(error, _("one of its scripts is running"));
		return FALSE;
	}
	script_repos_remove(repo);
	if (delete_files)
		delete_staging(repo->path);
	return TRUE;
}

/* The address to get the updates from: an approved repository may have moved */
static gchar *update_url(script_repo *repo) {
	script_repos_lock();
	const approved_repo *entry = script_trust_find_approved(script_trust_get_current(), repo->url);
	gchar *url = full_url(entry ? entry->url : repo->url);
	script_repos_unlock();
	return url;
}

static gchar *update_branch(script_repo *repo) {
	script_repos_lock();
	const approved_repo *entry = script_trust_find_approved(script_trust_get_current(), repo->url);
	gchar *branch = g_strdup(entry && entry->branch ? entry->branch : repo->branch);
	script_repos_unlock();
	return branch;
}

static gboolean get_update(git_repository *git_repo, git_oid *head, git_oid *incoming) {
	return !git_reference_name_to_id(head, git_repo, "HEAD") &&
		!git_reference_name_to_id(incoming, git_repo, INCOMING_REF) &&
		!git_oid_equal(head, incoming);
}

/* Uses the files of the last fetched commit, if it is valid. automatic: refuse it if the
 * history was rewritten */
static gboolean apply_incoming(script_repo *repo, git_repository *git_repo, gboolean automatic, GError **error) {
	git_oid head, incoming;
	if (!get_update(git_repo, &head, &incoming))
		return TRUE;
	if (automatic && git_graph_descendant_of(git_repo, &incoming, &head) != 1) {
		set_error(error, _("its history has been rewritten, check its changes in the Script Manager before updating it"));
		return FALSE;
	}
	script_manifest *manifest = NULL;
	GPtrArray *files = read_commit(git_repo, &incoming, FALSE, &manifest, error);
	if (!files)
		return FALSE;
	g_ptr_array_unref(files);
	script_manifest_free(manifest);
	return checkout_commit(git_repo, &incoming, error);
}

static gboolean sync_third_party(script_repo *repo, GError **error) {
	git_repository *git_repo = NULL;
	gboolean done = FALSE;
	gchar *url = update_url(repo), *branch = update_branch(repo);

	if (!g_file_test(repo->path, G_FILE_TEST_IS_DIR)) {
		// for example with a list of repositories copied from another computer
		staged_repo *staged = script_sync_stage(url, branch, error);
		if (staged) {
			done = !g_rename(staged->path, repo->path);
			if (!done)
				set_error(error, "%s", g_strerror(errno));
			script_sync_discard(staged);
		}
	} else if (siril_repository_open(&git_repo, repo->path)) {
		set_error(error, _("its local copy is damaged or in use, remove it and add it again if this persists"));
	} else {
		git_oid head, incoming;
		done = check_remote(url, error) && fetch_incoming(git_repo, url, branch, &incoming, error);
		if (done) {
			// for the checks of blocked addresses
			git_remote_set_url(git_repo, "origin", url);
			if (script_repo_updates_automatically(repo))
				done = apply_incoming(repo, git_repo, TRUE, error);
			gboolean available = get_update(git_repo, &head, &incoming);
			script_repos_lock();
			repo->update_available = available;
			script_repos_unlock();
			if (available && done)
				siril_log_info(_("An update of the script repository %s is available in the Script Manager\n"), repo->key);
		}
	}
	git_repository_free(git_repo);
	g_free(url);
	g_free(branch);
	return done;
}

/* Applies an update that the user has accepted */
int script_sync_apply_update(script_repo *repo, GError **error) {
	git_repository *git_repo = NULL;
	gboolean done = FALSE;
	if (!script_repo_state_can_run(script_repo_get_state(repo))) {
		set_error(error, _("it has been blocked by the Siril team"));
		return 1;
	}
	if (g_atomic_int_get(&repo->running) > 0) {
		set_error(error, _("one of its scripts is running"));
		return 1;
	}
	script_file_lock *lock = script_repos_file_lock(SYNC_LOCK, 10000);
	if (!lock) {
		set_error(error, _("another instance of Siril is updating the repositories"));
		return 1;
	}
	if (siril_repository_open(&git_repo, repo->path))
		set_git_error(error);
	else done = apply_incoming(repo, git_repo, FALSE, error);
	git_repository_free(git_repo);
	script_repos_file_unlock(lock);
	if (done) {
		script_repos_lock();
		repo->update_available = FALSE;
		g_clear_pointer(&repo->error, g_free);
		script_repos_unlock();
		script_sync_scan(repo);
	}
	return !done;
}

static int list_changed_file(const git_diff_delta *delta, float progress, void *payload) {
	const gchar *path = delta->status == GIT_DELTA_DELETED ? delta->old_file.path : delta->new_file.path;
	g_string_append_printf(payload, "%s %s\n", delta->status == GIT_DELTA_ADDED ? "+" :
			delta->status == GIT_DELTA_DELETED ? "−" : "•", path);
	return 0;
}

/* Describes the waiting update of a repository: its commit messages and changed files.
 * Returns NULL if there is none. To be freed */
gchar *script_sync_describe_update(script_repo *repo) {
	git_repository *git_repo = NULL;
	git_revwalk *walk = NULL;
	git_oid head, incoming, id;
	GString *text = NULL;
	if (siril_repository_open(&git_repo, repo->path) || !get_update(git_repo, &head, &incoming))
		goto cleanup;

	text = g_string_new(NULL);
	if (git_graph_descendant_of(git_repo, &incoming, &head) != 1)
		g_string_append_printf(text, "%s\n\n", _("WARNING: the history of this repository has been rewritten. "
				"This is unusual, and can mean that it is no longer controlled by its author."));
	if (!git_revwalk_new(&walk, git_repo) && !git_revwalk_push(walk, &incoming) && !git_revwalk_hide(walk, &head)) {
		for (int nb = 0; nb < 50 && !git_revwalk_next(&id, walk); nb++) {
			git_commit *commit = NULL;
			if (git_commit_lookup(&commit, git_repo, &id))
				break;
			const char *summary = git_commit_summary(commit);
			gchar *valid = g_utf8_make_valid(summary ? summary : "", -1);
			g_string_append_printf(text, "%s\n", valid);
			g_free(valid);
			git_commit_free(commit);
		}
	}

	git_commit *old_commit = NULL, *new_commit = NULL;
	git_tree *old_tree = NULL, *new_tree = NULL;
	git_diff *diff = NULL;
	g_string_append_c(text, '\n');
	if (!git_commit_lookup(&old_commit, git_repo, &head) && !git_commit_lookup(&new_commit, git_repo, &incoming) &&
			!git_commit_tree(&old_tree, old_commit) && !git_commit_tree(&new_tree, new_commit) &&
			!git_diff_tree_to_tree(&diff, git_repo, old_tree, new_tree, NULL))
		git_diff_foreach(diff, list_changed_file, NULL, NULL, NULL, text);
	git_diff_free(diff);
	git_tree_free(old_tree);
	git_tree_free(new_tree);
	git_commit_free(old_commit);
	git_commit_free(new_commit);

cleanup:
	git_revwalk_free(walk);
	git_repository_free(git_repo);
	return text ? g_string_free(text, FALSE) : NULL;
}

/************************* official repository *************************/

/* The clone of Siril 1.4 is copied, which is faster than cloning again and works offline.
 * It is not moved as both versions can be installed, and the official repository will not
 * have the same contents for both */
static void adopt_old_clone(const script_repo *repo) {
	const gchar *old_path = siril_get_old_scripts_repo_path();
	if (g_file_test(repo->path, G_FILE_TEST_EXISTS) || !g_file_test(old_path, G_FILE_TEST_IS_DIR))
		return;
	git_repository *old_repo = NULL, *new_repo = NULL;
	gchar *origin = NULL;
	if (!git_repository_open(&old_repo, old_path))
		origin = get_origin(old_repo);
	git_repository_free(old_repo);
	if (!g_strcmp0(origin, repo->url)) {
		git_clone_options options = GIT_CLONE_OPTIONS_INIT;
		options.local = GIT_CLONE_LOCAL_NO_LINKS;
		g_mkdir_with_parents(siril_get_script_repos_dir(), 0755);
		if (git_clone(&new_repo, old_path, repo->path, &options) ||
				git_remote_set_url(new_repo, "origin", repo->url)) {
			siril_log_debug("could not copy the existing scripts repository\n");
			git_repository_free(new_repo);
			new_repo = NULL;
			delete_staging(repo->path);
		}
		git_repository_free(new_repo);
	}
	g_free(origin);
}

/************************* synchronisation *************************/

static int sync_repo_locked(script_repo *repo) {
	GError *error = NULL;
	int retval = 0;
	if (g_atomic_int_get(&repo->running) > 0) {
		siril_log_message(_("The script repository %s is not updated now, as one of its scripts is running\n"), repo->key);
		return 0;
	}
	if (repo->official) {
		const git_repo_spec spec = { .name = "siril-scripts", .url = repo->url, .path = repo->path };
		retval = git_repo_sync(&spec, TRUE, &repo->available);
	} else {
		retval = !sync_third_party(repo, &error);
	}

	script_repos_lock();
	g_free(repo->error);
	repo->error = error ? g_strdup(error->message) : NULL;
	if (!retval)
		repo->last_check = g_get_real_time() / G_USEC_PER_SEC;
	script_repos_unlock();
	if (error)
		siril_log_warning(_("The script repository %s was not updated: %s\n"), repo->key, error->message);
	g_clear_error(&error);
	script_sync_scan(repo);
	return retval;
}

/* Whether a repository can be updated now. New code of third parties is only used if we
 * know that they have not been blocked since */
static gboolean can_sync(const script_repo *repo, gboolean list_is_fresh) {
	if (repo->official)
		return TRUE;
	script_repo_state state = script_repo_get_state(repo);
	return list_is_fresh && state != SCRIPT_REPO_BLOCKED && state != SCRIPT_REPO_WITHDRAWN;
}

/* Tells the user about the repositories that have been blocked or withdrawn, once */
static void report_states(void) {
	GPtrArray *repos = copy_repositories();
	for (guint i = 0; i < repos->len; i++) {
		script_repo *repo = g_ptr_array_index(repos, i);
		script_repo_state state = script_repo_get_state(repo);
		gboolean to_tell = state == SCRIPT_REPO_BLOCKED || state == SCRIPT_REPO_WITHDRAWN;
		if (repo->official || repo->told == (to_tell ? state : SCRIPT_REPO_UNREVIEWED))
			continue;
		if (to_tell) {
			gchar *name = script_repo_display_name(repo), *message, *title;
			if (state == SCRIPT_REPO_BLOCKED) {
				script_repos_lock();
				const blocked_repo *block = script_trust_find_blocked(script_trust_get_current(), repo->url);
				if (!block && repo->origin)
					block = script_trust_find_blocked(script_trust_get_current(), repo->origin);
				title = _("Script repository blocked");
				message = g_strdup_printf(_("The Siril team has blocked the script repository %s: %s.\n\n"
						"Its scripts have been disabled. This cannot undo anything that they have already done.%s%s\n\n"
						"You can remove it in the Script Manager."), name,
						block && block->reason ? block->reason : _("no reason given"),
						block && block->info ? _(" For more information: ") : "",
						block && block->info ? block->info : "");
				script_repos_unlock();
			} else {
				title = _("Script repository no longer approved");
				message = g_strdup_printf(_("The script repository %s is no longer in the list of the Siril team.\n\n"
						"You can still use its scripts, but they will not be updated. In the Script Manager, you can "
						"remove it, or keep it as an unreviewed repository."), name);
			}
			siril_log_warning("%s\n", message);
			gui_iface.message_dialog(SIRIL_MSG_WARNING, title, message);
			g_free(message);
			g_free(name);
		}
		script_repos_lock();
		repo->told = to_tell ? state : SCRIPT_REPO_UNREVIEWED;
		script_repos_unlock();
		script_repos_save();
	}
	g_ptr_array_unref(repos);
}

/* Updates a repository, at the request of the user if manual */
int script_sync_repo(script_repo *repo, gboolean manual) {
	gboolean fresh = repo->official || script_trust_refresh(manual ? LIST_MAX_AGE_MANUAL : LIST_MAX_AGE);
	report_states();
	if (!can_sync(repo, fresh)) {
		if (manual)
			siril_log_warning(_("The script repository %s cannot be updated\n"), repo->key);
		return 1;
	}
	script_file_lock *lock = script_repos_file_lock(SYNC_LOCK, manual ? 10000 : 0);
	if (!lock) {
		siril_log_message(_("Another instance of Siril is updating the script repositories\n"));
		return 1;
	}
	int retval = sync_repo_locked(repo);
	script_repos_file_unlock(lock);
	script_repos_save();
	return retval;
}

/* Gets the list, then updates all repositories. Returns the number of failures */
int script_sync_all(gboolean manual) {
	int failures = 0;
	gboolean fresh = script_trust_refresh(manual ? LIST_MAX_AGE_MANUAL : LIST_MAX_AGE);
	report_states();
	script_file_lock *lock = script_repos_file_lock(SYNC_LOCK, manual ? 10000 : 0);
	if (!lock) {
		siril_log_message(_("Another instance of Siril is updating the script repositories\n"));
		return 1;
	}
	GPtrArray *repos = copy_repositories();
	gboolean third_party = repos->len > 1;
	for (guint i = 0; i < repos->len; i++) {
		script_repo *repo = g_ptr_array_index(repos, i);
		if (repo->official)
			adopt_old_clone(repo);
		if (can_sync(repo, fresh) && sync_repo_locked(repo))
			failures++;
	}
	g_ptr_array_unref(repos);
	script_repos_file_unlock(lock);
	if (!fresh && third_party) {
		siril_log_warning(_("Only the official script repository has been updated\n"));
		failures++;
	}
	script_repos_save();
	return failures;
}

/* For siril-cli --sync_scripts. Returns 0 on success */
int script_sync_command_line(void) {
	if (!is_online()) {
		siril_log_error(_("Siril is in offline mode or was built without networking support, cannot update the script repositories\n"));
		return 1;
	}
	int failures = script_sync_all(TRUE);
	gboolean list_failed = !script_trust_is_fresh(LIST_MAX_AGE);
	return failures || list_failed;
}

/************************* startup *************************/

static GMutex startup_mutex;
static GCond startup_cond;
static gboolean startup_list_ready = FALSE, startup_sync_ready = FALSE;

static void set_ready(gboolean *flag) {
	g_mutex_lock(&startup_mutex);
	*flag = TRUE;
	g_cond_broadcast(&startup_cond);
	g_mutex_unlock(&startup_mutex);
}

/* Lists the local scripts, then gets the list and the updates if this is enabled. The menu
 * is updated after each step */
void script_sync_startup(void) {
	script_file_lock *lock = script_repos_file_lock(SYNC_LOCK, 0);
	if (lock) {
		adopt_old_clone(script_repos_get_official());
		delete_old_staging();
	}
	script_repos_file_unlock(lock);
	script_sync_scan_all();
	gui_iface.refresh_script_menu();

	if (com.pref.use_scripts_repository && is_online()) {
		script_trust_refresh(LIST_MAX_AGE);
		report_states();
		set_ready(&startup_list_ready);
		gui_iface.refresh_script_menu();
		if (com.pref.auto_script_update) {
			script_sync_all(FALSE);
			gui_iface.refresh_script_menu();
		}
	}
	set_ready(&startup_list_ready);
	set_ready(&startup_sync_ready);
}

static void wait_ready(const gboolean *flag, int seconds) {
	gint64 deadline = g_get_monotonic_time() + seconds * G_TIME_SPAN_SECOND;
	g_mutex_lock(&startup_mutex);
	while (!*flag && g_cond_wait_until(&startup_cond, &startup_mutex, deadline));
	g_mutex_unlock(&startup_mutex);
}

/* To be called before running the startup scripts: waits for the list, so that new blocks
 * apply to them, then for the updates to end, so that their files are not changed while
 * they run. Neither can take too long, for example with a slow network */
void script_sync_wait_for_startup(void) {
	wait_ready(&startup_list_ready, LIST_WAIT);
	wait_ready(&startup_sync_ready, SYNC_WAIT);
}

/************************* scripts that moved *************************/

static void moved_scripts_free(gpointer p) {
	moved_scripts *moved = p;
	g_free(moved->url);
	g_free(moved->name);
	g_ptr_array_unref(moved->scripts);
	g_free(moved);
}

/* Scripts of a repository that the user chose and that are no longer in it */
static GPtrArray *missing_scripts(const script_repo *repo) {
	GPtrArray *missing = g_ptr_array_new_with_free_func(g_free);
	GHashTable *sets[] = { repo->selected, repo->startup };
	for (int i = 0; i < 2 && repo->available; i++) {
		GHashTableIter iter;
		gpointer path;
		g_hash_table_iter_init(&iter, sets[i]);
		while (g_hash_table_iter_next(&iter, &path, NULL)) {
			if (!script_repo_get_script(repo, path) &&
					!g_ptr_array_find_with_equal_func(missing, path, g_str_equal, NULL))
				g_ptr_array_add(missing, g_strdup(path));
		}
	}
	return missing;
}

static gboolean same_file_name(const gchar *a, const gchar *b) {
	gchar *name_a = g_path_get_basename(a), *name_b = g_path_get_basename(b);
	gboolean same = !strcmp(name_a, name_b);
	g_free(name_a);
	g_free(name_b);
	return same;
}

/* Moves the choices of the user for a script to the same script in another repository */
static gboolean transfer_script(script_repo *from, const gchar *path, script_repo *to) {
	const gchar *new_path = NULL;
	for (guint i = 0; i < to->scripts->len && !new_path; i++) {
		const repo_script *script = g_ptr_array_index(to->scripts, i);
		if (same_file_name(script->path, path))
			new_path = script->path;
	}
	if (!new_path)
		return FALSE;
	if (g_hash_table_contains(from->selected, path)) {
		script_repo_set_selected(to, new_path, TRUE);
		script_repo_set_selected(from, path, FALSE);
	}
	if (g_hash_table_contains(from->startup, path)) {
		script_repo_set_startup(to, new_path, TRUE);
		script_repo_set_startup(from, path, FALSE);
	}
	return TRUE;
}

/* Returns the repository of an approved entry, if it is installed */
static script_repo *installed_repo(const approved_repo *entry) {
	GPtrArray *all = script_repos_get_all();
	for (guint i = 0; i < all->len; i++) {
		script_repo *repo = g_ptr_array_index(all, i);
		if (g_strv_contains((const gchar * const *) entry->keys, repo->key))
			return repo;
	}
	return NULL;
}

/* Looks for the chosen scripts that have left the official and legacy repositories. Those
 * that are in an installed repository are moved to it silently. Returns the others, by
 * repository to add (moved_scripts *), to be freed with g_ptr_array_unref() */
GPtrArray *script_sync_find_moved(void) {
	GPtrArray *result = g_ptr_array_new_with_free_func(moved_scripts_free);
	gchar *legacy_url = NULL;
	script_repos_lock();
	const script_trust_list *list = script_trust_get_current();
	script_repo *legacy = NULL;
	for (guint i = 0; list && i < list->approved->len; i++) {
		const approved_repo *entry = g_ptr_array_index(list->approved, i);
		if (entry->legacy) {
			legacy = installed_repo(entry);
			if (!legacy)
				legacy_url = g_strdup(entry->url);
		}
	}
	GPtrArray *missing = missing_scripts(script_repos_get_official());
	script_repos_unlock();

	/* The legacy repository is made of the scripts that were in the official one, it is
	 * added without asking to those who use some of them */
	if (missing->len && legacy_url && script_trust_is_fresh(LIST_MAX_AGE)) {
		GError *error = NULL;
		staged_repo *staged = script_sync_stage(legacy_url, NULL, &error);
		if (staged)
			legacy = script_sync_accept(staged, &error);
		if (error)
			siril_log_warning(_("The script repository %s could not be added: %s\n"), legacy_url, error->message);
		g_clear_error(&error);
	}
	g_ptr_array_unref(missing);
	g_free(legacy_url);

	script_repos_lock();
	list = script_trust_get_current();
	script_repo *sources[] = { script_repos_get_official(), legacy };
	for (int s = 0; s < 2 && list; s++) {
		if (!sources[s])
			continue;
		missing = missing_scripts(sources[s]);
		for (guint i = 0; i < missing->len; i++) {
			const gchar *path = g_ptr_array_index(missing, i);
			if (s == 0 && legacy && transfer_script(sources[s], path, legacy))
				continue;
			const approved_repo *target = NULL;
			for (guint j = 0; j < list->approved->len && !target; j++) {
				const approved_repo *entry = g_ptr_array_index(list->approved, j);
				for (int k = 0; entry->replaces[k] && !target; k++) {
					if (same_file_name(entry->replaces[k], path))
						target = entry;
				}
			}
			script_repo *installed = target ? installed_repo(target) : NULL;
			if (installed && transfer_script(sources[s], path, installed))
				continue;
			moved_scripts *moved = NULL;
			for (guint j = 0; j < result->len && !moved; j++) {
				moved_scripts *m = g_ptr_array_index(result, j);
				if (!g_strcmp0(m->url, target ? target->url : NULL))
					moved = m;
			}
			if (!moved) {
				moved = g_new0(moved_scripts, 1);
				moved->url = target ? g_strdup(target->url) : NULL;
				moved->name = target ? g_strdup(target->name) : NULL;
				moved->scripts = g_ptr_array_new_with_free_func(g_free);
				g_ptr_array_add(result, moved);
			}
			g_ptr_array_add(moved->scripts, g_strdup(path));
		}
		g_ptr_array_unref(missing);
	}
	script_repos_unlock();
	return result;
}

/* Forgets the scripts that have been deleted */
void script_sync_accept_moved(const moved_scripts *moved) {
	GPtrArray *repos = copy_repositories();
	for (guint i = 0; i < repos->len; i++) {
		script_repo *repo = g_ptr_array_index(repos, i);
		script_repo_state state = script_repo_get_state(repo);
		if (state != SCRIPT_REPO_OFFICIAL && state != SCRIPT_REPO_LEGACY)
			continue;
		for (guint j = 0; j < moved->scripts->len; j++) {
			const gchar *path = g_ptr_array_index(moved->scripts, j);
			if (!script_repo_get_script(repo, path)) {
				script_repo_set_selected(repo, path, FALSE);
				script_repo_set_startup(repo, path, FALSE);
			}
		}
	}
	g_ptr_array_unref(repos);
}

#endif
