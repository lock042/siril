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
*
*
* FITS sequences are not a sequence of FITS files but a FITS file containing a
* sequence. It simply has as many elements in the third dimension as the
* number of images in the sequence multiplied by the number of channels per
* image. Given its use of the third dimension, it's sometimes called FITS cube.
*/

#include <assert.h>
#include <inttypes.h>

#include "core/gui_iface.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "io/script_repos.h"
#include "io/siril_git.h"

#define REPO_REPAIRED 999
#define REPO_LOCKED 998
// Age from which a git lock file is considered to be left over from a crash
#define GIT_LOCK_STALE_SECONDS 600

// #define DEBUG_GITSCRIPTS

#ifdef HAVE_LIBGIT2
#include <git2.h>

const gchar *SPCC_REPOSITORY_URL = "https://gitlab.com/free-astro/siril-spcc-database";

/**
* Removes stale Git lock files from a repository directory path.
* This is a path-based version that doesn't require an open repository.
* A lock modified recently may be held by another instance of Siril, or by git
* itself, and is left alone.
*
* @param git_dir Path to the Git repository directory (typically the .git directory)
* @return 0 on success, REPO_LOCKED if a lock may be in use, -1 on failure
*/
static int remove_git_locks_by_path(const char *git_dir) {
	GError *error = NULL;
	int ret = 0;

	GDir *dir = g_dir_open(git_dir, 0, &error);
	if (!dir) {
		g_warning("Error opening Git directory '%s': %s", git_dir, error->message);
		g_clear_error(&error);
		return -1;
	}

	const gchar *entry;
	while ((entry = g_dir_read_name(dir)) != NULL) {
		if (!g_str_has_suffix(entry, ".lock"))
			continue;
		gchar *lock_path = g_build_filename(git_dir, entry, NULL);
		GStatBuf st;
		if (g_stat(lock_path, &st) == 0) {
			gint64 age = g_get_real_time() / G_USEC_PER_SEC - (gint64) st.st_mtime;
			if (ABS(age) < GIT_LOCK_STALE_SECONDS) {
				siril_log_debug("Git lock file '%s' is recent, not removing it\n", lock_path);
				if (!ret)
					ret = REPO_LOCKED;
			} else if (g_unlink(lock_path) != 0 && errno != ENOENT) {
				g_warning("Error removing lock file '%s': %s", entry, g_strerror(errno));
				ret = -1;
			}
		}
		g_free(lock_path);
	}
	g_dir_close(dir);

	return ret;
}

/**
* Attempts to open a Git repository. If that fails due to locks,
* removes stale lock files and tries again.
*
* @param out Pointer to store the opened repository
* @param path Path to the Git repository
* @return 0 on success, REPO_LOCKED if the repository seems to be in use by
* another process (it must then not be deleted), another error code on failure
* WARNING: a failure here may be due to the path not existing so you cannot
* rely on git_error_last being set. Check it is non-NULL before printing e->message!!
*/
int siril_repository_open(git_repository **out, const gchar *path) {
	// Check if directory exists first
	if (!g_file_test(path, G_FILE_TEST_IS_DIR)) {
		// Directory doesn't exist, return with error
		return -1;
	}
	int retval = git_repository_open(out, path);
	if (retval == 0)
		return 0;

	// Opening failed, try to fix by removing locks
	// Path is either the .git directory itself or the working directory
	gchar *git_dir = g_str_has_suffix(path, ".git") ? g_strdup(path) : g_build_filename(path, ".git", NULL);
	if (!g_file_test(git_dir, G_FILE_TEST_IS_DIR)) {
		siril_log_error(_("Invalid Git repository path.\n"));
		g_free(git_dir);
		return retval;
	}

	int error = remove_git_locks_by_path(git_dir);
	g_free(git_dir);
	if (error == REPO_LOCKED) {
		siril_log_warning(_("The local git repository %s is in use by another process, try again later.\n"), path);
		return REPO_LOCKED;
	}
	if (error != 0) {
		siril_log_error(_("Error removing Git lock files. You may need to delete the local "
								"git repository and allow Siril to re-clone it.\n"));
		return -1;
	}

	// Try opening again after removing locks
	return git_repository_open(out, path);
}

/* Fetches from the remote "origin". If the local repository is found to be broken
 * it is deleted and cloned again from url: *repo_p is then a new handle, or NULL if
 * this failed, so the caller must not hold other objects of the repository.
 * Returns 0 on success, REPO_REPAIRED if the repository was cloned again */
static int lg2_fetch(git_repository **repo_p, const gchar *url) {
	git_repository *repo = *repo_p;
	git_remote *remote = NULL;
	git_fetch_options fetch_opts = GIT_FETCH_OPTIONS_INIT;
	const char *remote_name = "origin";

	siril_log_debug("Fetching %s for repo %p\n", remote_name, repo);

	int val;
	if (git_remote_lookup(&remote, repo, remote_name)) {
		if (git_remote_create_anonymous(&remote, repo, remote_name)) {
			siril_log_message(_("Unable to create anonymous remote for the repository. Check your connectivity and try again.\n"));
			val = 1;
			goto on_error;
		}
	}
	val = git_remote_fetch(remote, NULL, &fetch_opts, "fetch");
	if (val < 0) {
		if (val == GIT_ENOTFOUND) {
			// Test if we can connect to the remote to rule out network issues
			git_remote_callbacks callbacks = GIT_REMOTE_CALLBACKS_INIT;
			int can_connect = 0;

			// Try to connect to the remote
			if (git_remote_connect(remote, GIT_DIRECTION_FETCH, &callbacks, NULL, NULL) == 0) {
				can_connect = 1;
				git_remote_disconnect(remote);
			}
			// If we can connect, assume this is probably the 1.4.0-beta2 bug
			if (can_connect) {
				siril_log_message(_("Detected 1.4.0-beta2 bug condition. Removing and re-cloning repository...\n"));
				gchar *repo_root = g_strdup(git_repository_workdir(repo));
				// Release the repository before deleting its files
				git_remote_free(remote);
				remote = NULL;
				git_repository_free(repo);
				*repo_p = NULL;
				GError *gerror = NULL;
				if (!delete_directory(repo_root, &gerror)) {
					siril_log_error(_("Error removing repository directory: %s\n"), gerror ? gerror->message : "");
					g_clear_error(&gerror);
					g_free(repo_root);
					goto on_error;
				}
				// Clone options
				git_clone_options clone_opts = GIT_CLONE_OPTIONS_INIT;
				if (git_clone(repo_p, url, repo_root, &clone_opts) != 0) {
					const git_error *e = giterr_last();
					siril_log_error(_("Error cloning repository into %s: %s\n"), repo_root, e ? e->message : "");
					*repo_p = NULL;
				} else {
					siril_log_message(_("Repository re-cloned successfully!\n"));
					val = REPO_REPAIRED;
				}
				g_free(repo_root);
			} else {
				siril_log_error(_("Error fetching remote: Remote repository or references not found. "
								"Check the repository URL and your connectivity.\n"));
			}
		} else {
			// Generic fallback
			siril_log_error(_("Error fetching remote. This may be a temporary error, check your connectivity and try again.\n"));
		}
	}

on_error:
	if (remote) {
		git_remote_free(remote);
	}
	return val;
}

/* Checks that the remote "origin" of a local repository is the expected one.
 * Returns 0 if it is */
static int check_repository_remote(git_repository *repo, const git_repo_spec *spec) {
	git_remote *remote = NULL;
	int retval = 1;
	if (git_remote_lookup(&remote, repo, "origin") != 0) {
		siril_log_error(_("Failed to lookup remote.\n"));
		return retval;
	}

	const char *remote_url = git_remote_url(remote);
	siril_log_debug("Remote URL: %s\n", remote_url ? remote_url : "none");
	if (remote_url == NULL) {
		siril_log_error(_("Cannot identify local repository's configured remote.\n"));
	} else if (strcmp(remote_url, spec->url)) {
		siril_log_error(_("Local %s repository folder %s is not configured with %s as its remote.\n"),
				spec->name, spec->path, spec->url);
	} else {
		retval = 0;
	}
	git_remote_free(remote);
	return retval;
}

static int clone_repository(git_repository **repo, const git_repo_spec *spec) {
	if (!is_online()) {
		siril_log_message(_("Siril is in offline mode. Will not attempt to clone remote repository.\n"));
		return 1;
	}
	siril_log_message(_("Attempting to clone from remote source...\n"));
	git_clone_options clone_opts = GIT_CLONE_OPTIONS_INIT;
	if (git_clone(repo, spec->url, spec->path, &clone_opts) != 0) {
		const git_error *e = giterr_last();
		siril_log_error(_("Error cloning repository into %s: %s\n"), spec->path, e ? e->message : "");
		*repo = NULL;
		return 1;
	}
	siril_log_message(_("Repository cloned successfully!\n"));
	return 0;
}

/* Fetches the changes of the remote and resets the local files to them */
static int update_repository(git_repository **repo, const git_repo_spec *spec, gboolean *available) {
	int fetch_val = lg2_fetch(repo, spec->url);
	if (!*repo) {
		*available = FALSE;
		return 1;
	}

	// Get the FETCH_HEAD reference, which a new clone does not have
	git_object *target_commit = NULL;
	int error = git_revparse_single(&target_commit, *repo, fetch_val == REPO_REPAIRED ? "HEAD" : "FETCH_HEAD");
	if (error != 0) {
		*available = FALSE;
	} else {
		error = git_reset(*repo, target_commit, GIT_RESET_HARD, NULL);
		git_object_free(target_commit);
	}
	if (error != 0) {
		siril_log_error(_("Error performing hard reset. If the problem "
				"persists you may need to delete the local git repository and "
				"allow Siril to re-clone it.\n"));
		return -1;
	}

	if (!fetch_val || fetch_val == REPO_REPAIRED)
		siril_log_info(_("Local %s repository is up-to-date!\n"), spec->name);
	return 0;
}

/**
* Opens a local repository, cloning it if it does not exist or is not a valid clone of
* the remote, and optionally updates it.
*
* @param spec the repository
* @param sync whether to fetch the changes of the remote. Local changes are discarded
* @param available set to whether the local repository can be used
* @return 0 on success
*/
int git_repo_sync(const git_repo_spec *spec, gboolean sync, gboolean *available) {
	git_repository *repo = NULL;
	int retval = 0;

	siril_log_debug("Repository URL: %s\n", spec->url);
	*available = FALSE;

	if (g_file_test(spec->path, G_FILE_TEST_IS_DIR)) {
		int error = siril_repository_open(&repo, spec->path);
		if (error == REPO_LOCKED) {
			// Do not delete a repository that another process is using
			return 1;
		}
		if (error != 0)
			siril_log_error(_("Failed to open repository.\n"));
		else
			error = check_repository_remote(repo, spec);

		if (error != 0) {
			siril_log_message(_("Existing directory is not a valid git repository or is "
					"misconfigured. Cleaning up...\n"));
			// Release the repository before deleting its files
			git_repository_free(repo);
			repo = NULL;
			GError *delete_error = NULL;
			if (!delete_directory(spec->path, &delete_error)) {
				siril_log_error(_("Error deleting existing directory %s: %s\n"), spec->path,
						delete_error ? delete_error->message : "");
				g_clear_error(&delete_error);
				return 1;
			}
		}
	}

	if (!repo && clone_repository(&repo, spec))
		return 1;
	*available = TRUE;

	if (sync)
		retval = update_repository(&repo, spec, available);

	git_repository_free(repo);
	return retval;
}

int auto_update_gitspcc(gboolean sync) {
	const git_repo_spec spec = {
		.name = "siril-spcc-database",
		.url = SPCC_REPOSITORY_URL,
		.path = siril_get_spcc_repo_path()
	};
	return git_repo_sync(&spec, sync, &com.spcc_repo_available);
}

/**
* Checks if a file was modified between two commits
*
* @param repo Pointer to the git repository
* @param filepath Path to the file relative to repository root
* @param commit1 First commit to compare
* @param commit2 Second commit to compare
* @return 1 if file was modified, 0 if not modified, -1 on error
*/
static int file_modified_between_commits(git_repository *repo,
									const char *filepath,
									git_commit *commit1,
									git_commit *commit2) {
	git_tree *tree1 = NULL, *tree2 = NULL;
	git_tree_entry *entry1 = NULL, *entry2 = NULL;
	int error = 0;
	int result = 0;

	// Get trees from both commits
	error = git_commit_tree(&tree1, commit1);
	if (error != 0) goto cleanup;

	error = git_commit_tree(&tree2, commit2);
	if (error != 0) goto cleanup;

	// Try to find the file in both trees
	int found1 = git_tree_entry_bypath(&entry1, tree1, filepath) == 0;
	int found2 = git_tree_entry_bypath(&entry2, tree2, filepath) == 0;

	// If file exists in one but not the other, it was modified (added/deleted)
	if (found1 != found2) {
		result = 1;
		goto cleanup;
	}

	// If file doesn't exist in either, no modification
	if (!found1 && !found2) {
		result = 0;
		goto cleanup;
	}

	// Both exist, compare their OIDs
	const git_oid *oid1 = git_tree_entry_id(entry1);
	const git_oid *oid2 = git_tree_entry_id(entry2);

	result = git_oid_equal(oid1, oid2) ? 0 : 1;

cleanup:
	if (entry1) git_tree_entry_free(entry1);
	if (entry2) git_tree_entry_free(entry2);
	if (tree1) git_tree_free(tree1);
	if (tree2) git_tree_free(tree2);

	if (error != 0) return -1;
	return result;
}

static int find_file_commit_by_modifications(git_repository *repo,
											const char *filepath,
											int file_revisions_to_backtrack,
											git_commit **out_commit,
											gchar **out_relative_path,
											gchar **commit_msg) {
	git_object *head_commit_obj = NULL;
	git_commit *current_commit = NULL;
	git_commit *parent_commit = NULL;
	git_commit *prev_commit = NULL;
	int error = 0;
	int modifications_found = 0;
	gchar *relative_path = NULL;

	if (!repo || !filepath || !out_commit || !out_relative_path || file_revisions_to_backtrack < 0)
		return -1;

	const char *workdir = git_repository_workdir(repo);
	char *tmpworkdir = g_canonicalize_filename(workdir, NULL);
	if (tmpworkdir && g_path_is_absolute(filepath)) {
		// Normalise separators on both sides before the prefix test: tmpworkdir
		// is canonicalised (native '\' on Windows) but filepath may use '/', so a
		// raw strncmp would wrongly treat an in-repo file as out-of-repo.
		gchar *posix_workdir = posix_path_separators(tmpworkdir);
		gchar *posix_filepath = posix_path_separators(filepath);
		size_t workdir_len = strlen(posix_workdir);
		if (strncmp(posix_filepath, posix_workdir, workdir_len) == 0) {
			const char *rel_start = posix_filepath + workdir_len;
			while (*rel_start == '/' || *rel_start == '\\')
				rel_start++;
			relative_path = g_strdup(rel_start);
		} else {
			g_free(posix_workdir);
			g_free(posix_filepath);
			g_free(tmpworkdir);
			return -1;
		}
		g_free(posix_workdir);
		g_free(posix_filepath);
	} else {
		relative_path = g_strdup(filepath);
	}
	g_free(tmpworkdir);

	error = git_revparse_single(&head_commit_obj, repo, "HEAD");
	if (error != 0) {
		g_free(relative_path);
		return error;
	}

	current_commit = (git_commit *)head_commit_obj;

	if (file_revisions_to_backtrack == 0) {
		*out_commit = current_commit;
		*out_relative_path = relative_path;
		return 0;
	}

	prev_commit = current_commit;

	while (modifications_found < file_revisions_to_backtrack) {
		error = git_commit_parent(&parent_commit, prev_commit, 0);
		if (error != 0) {
			git_object_free(head_commit_obj);
			g_free(relative_path);
			return -1;
		}

		int modified = file_modified_between_commits(repo, relative_path, parent_commit, prev_commit);
		if (modified < 0) {
			git_commit_free(parent_commit);
			git_object_free(head_commit_obj);
			g_free(relative_path);
			return -1;
		}

		if (modified) {
			modifications_found++;
			if (modifications_found == file_revisions_to_backtrack) {
				*out_commit = parent_commit;
				*out_relative_path = relative_path;
				if (commit_msg) {
					const gchar *msg = git_commit_message(prev_commit);
					*commit_msg = g_strdup(msg);
				}
				git_object_free(head_commit_obj);
				if (prev_commit != current_commit)
					git_commit_free(prev_commit);
				return 0;
			}
		}

		if (prev_commit != current_commit)
			git_commit_free(prev_commit);
		prev_commit = parent_commit;
		parent_commit = NULL;
	}

	git_commit_free(prev_commit);
	git_object_free(head_commit_obj);
	g_free(relative_path);
	return -1;
}

static int get_file_content_from_file_revision(git_repository *repo,
											const char *filepath,
											int file_revisions_to_backtrack,
											gchar **content,
											size_t *content_size) {
	git_commit *target_commit = NULL;
	git_tree *tree = NULL;
	git_tree_entry *entry = NULL;
	git_blob *blob = NULL;
	int error = 0;
	gchar *relative_path = NULL;

	if (!repo || !filepath || !content || !content_size || file_revisions_to_backtrack < 0)
		return -1;

	*content = NULL;
	*content_size = 0;

	error = find_file_commit_by_modifications(repo, filepath, file_revisions_to_backtrack,
											&target_commit, &relative_path, NULL);
	if (error != 0)
		return -1;

	error = git_commit_tree(&tree, target_commit);
	if (error != 0)
		goto cleanup;

	error = git_tree_entry_bypath(&entry, tree, relative_path);
	if (error != 0)
		goto cleanup;

	if (git_tree_entry_type(entry) != GIT_OBJECT_BLOB) {
		error = -1;
		goto cleanup;
	}

	error = git_blob_lookup(&blob, repo, git_tree_entry_id(entry));
	if (error != 0)
		goto cleanup;

	const void *blob_content = git_blob_rawcontent(blob);
	git_off_t blob_size = git_blob_rawsize(blob);

	if (blob_size < 0) {
		error = -1;
		goto cleanup;
	}

	*content = g_malloc(blob_size + 1);
	if (!*content) {
		error = -1;
		goto cleanup;
	}

	memcpy(*content, blob_content, blob_size);
	(*content)[blob_size] = '\0';
	*content_size = blob_size;

cleanup:
	if (relative_path)
		g_free(relative_path);
	if (blob)
		git_blob_free(blob);
	if (entry)
		git_tree_entry_free(entry);
	if (tree)
		git_tree_free(tree);
	if (target_commit)
		git_commit_free(target_commit);

	if (error != 0 && *content) {
		g_free(*content);
		*content = NULL;
		*content_size = 0;
	}

	return error;
}

static int get_commit_from_file_revision(git_repository *repo,
										const char *filepath,
										int file_revisions_to_backtrack,
										gchar **message,
										size_t *message_size) {
	git_commit *target_commit = NULL;
	int error = 0;
	gchar *relative_path = NULL;
	gchar *msg = NULL;

	if (!repo || !filepath || !message || !message_size || file_revisions_to_backtrack < 0)
		return -1;

	*message = NULL;
	*message_size = 0;

	error = find_file_commit_by_modifications(repo, filepath, file_revisions_to_backtrack + 1,
											&target_commit, &relative_path, &msg);
	if (error != 0) {
		error = -1;
		goto cleanup;
	}

	if (!msg) {
		error = -1;
		goto cleanup;
	}

	size_t len = strlen(msg);
	*message = g_malloc(len + 1);
	if (!*message) {
		error = -1;
		goto cleanup;
	}

	memcpy(*message, msg, len);
	(*message)[len] = '\0';
	*message_size = len;

cleanup:
	g_free(msg);
	if (relative_path)
		g_free(relative_path);
	if (target_commit)
		git_commit_free(target_commit);

	if (error != 0 && *message) {
		g_free(*message);
		*message = NULL;
		*message_size = 0;
	}

	return error;
}

/**
* Convenience wrapper that returns the file content as a null-terminated string,
* counting only commits that modified the specific file.
* Optionally returns the associated commit message.
* The caller is responsible for freeing the returned strings using g_free().
*
* @param filepath Absolute path of the file, in the local directory of a repository
* @param file_revisions_to_backtrack Number of file modifications to go back
* @param content_size (out) Size of the returned content
* @param commit_message (out, optional) Pointer to receive commit message string
* @param message_size (out, optional) Size of the returned commit message
* @return Allocated string containing file content, or NULL on error.
*/
gchar *get_script_content_string_from_file_revision(const char *filepath,
													int file_revisions_to_backtrack,
													size_t *content_size,
													gchar **commit_message,
													size_t *message_size) {
	*content_size = 0;
	if (message_size) *message_size = 0;
	if (commit_message) *commit_message = NULL;

	git_repository *repo = NULL;
	gchar *content = NULL;
	gchar *message = NULL;

	const script_repo *script_repo = script_repos_lookup_path(filepath, NULL);
	if (!script_repo || siril_repository_open(&repo, script_repo->path) != 0) {
		siril_log_error(_("Error opening scripts repository\n"));
		goto cleanup;
	}

	int error = get_file_content_from_file_revision(repo, filepath, file_revisions_to_backtrack,
													&content, content_size);
	if (error != 0) {
		siril_log_debug("Error retrieving file content in get_script_content_string_from_file_revision()\n");
		goto cleanup;
	}

	if (commit_message) {
		error = get_commit_from_file_revision(repo, filepath, file_revisions_to_backtrack,
											&message, message_size);
		if (error != 0) {
			siril_log_debug("Error retrieving commit message in get_script_content_string_from_file_revision()\n");
			g_free(content);
			content = NULL;
			*content_size = 0;
		} else {
			*commit_message = message;
		}
	}

cleanup:
	if (repo)
		git_repository_free(repo);
	return content;
}


#endif // HAVE_LIBGIT2
