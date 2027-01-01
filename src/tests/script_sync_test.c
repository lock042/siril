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

/* Tests of the synchronisation of third-party script repositories. The remote ones are
 * in a temporary directory: nothing is downloaded. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <utime.h>

/* for the static variables */
#include "../io/script_sync.c"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

#ifdef HAVE_LIBGIT2

static gchar *tmpdir = NULL;

static void setup(void) {
	tmpdir = g_dir_make_tmp("siril-sync-test-XXXXXX", NULL);
	cr_assert_not_null(tmpdir);
	g_setenv("XDG_DATA_HOME", tmpdir, TRUE);
	g_setenv("GIO_USE_VFS", "local", TRUE);
	initialize_siril_directories();
	com.pref.use_scripts_repository = TRUE;
	com.pref.auto_script_update = TRUE;
	set_online_status(TRUE);
	git_libgit2_init();
	local_remotes = tmpdir;
}

static void teardown(void) {
	git_libgit2_shutdown();
	GError *error = NULL;
	cr_expect(delete_directory(tmpdir, &error), "%s", error ? error->message : "");
	g_clear_error(&error);
	g_free(tmpdir);
}

TestSuite(script_sync, .init = setup, .fini = teardown);

#define MANIFEST "{\"schema\": 1, \"name\": \"Test\", \"author\": \"Author\"}"
#define NO_PARENT 1
#define AS_LINK 2
#define DELETE 4

/* Commits a file to a remote, creating it if needed */
static void commit(const gchar *name, const gchar *file, const gchar *content, int flags) {
	gchar *path = g_build_filename(tmpdir, name, NULL);
	git_repository *repo = NULL;
	git_index *index = NULL;
	git_tree *tree = NULL;
	git_signature *sig = NULL;
	git_object *parent = NULL;
	git_oid tree_id, commit_id, blob_id;
	cr_assert_eq(git_repository_init(&repo, path, 0), 0);
	cr_assert_eq(git_repository_index(&index, repo), 0);
	if (flags & DELETE) {
		cr_assert_eq(git_index_remove_bypath(index, file), 0);
	} else {
		cr_assert_eq(git_blob_create_from_buffer(&blob_id, repo, content, strlen(content)), 0);
		git_index_entry entry = { .path = file, .mode = flags & AS_LINK ? GIT_FILEMODE_LINK : GIT_FILEMODE_BLOB, .id = blob_id };
		cr_assert_eq(git_index_add(index, &entry), 0);
	}
	cr_assert_eq(git_index_write(index), 0);
	cr_assert_eq(git_index_write_tree(&tree_id, index), 0);
	cr_assert_eq(git_tree_lookup(&tree, repo, &tree_id), 0);
	cr_assert_eq(git_signature_now(&sig, "test", "test@example.com"), 0);
	if (!(flags & NO_PARENT))
		git_revparse_single(&parent, repo, "HEAD"); // fails for the first commit
	const git_commit *parents[] = { (git_commit *) parent };
	cr_assert_eq(git_commit_create(&commit_id, repo, NULL, sig, sig, NULL, file, tree, parent ? 1 : 0, parents), 0);
	git_reference *ref = NULL;
	cr_assert_eq(git_reference_create(&ref, repo, "refs/heads/main", &commit_id, 1, NULL), 0);
	git_reference_free(ref);
	cr_assert_eq(git_repository_set_head(repo, "refs/heads/main"), 0);
	git_object_free(parent);
	git_signature_free(sig);
	git_tree_free(tree);
	git_index_free(index);
	git_repository_free(repo);
	g_free(path);
}

#define URL "https://gitlab.com/author/tools"
#define REMOTE "tools.git"

static void set_list(int serial, const char *approved, const char *blocked) {
	gchar *json = g_strdup_printf("{\"schema\": 1, \"serial\": %d, \"repositories\": [%s], \"blocked\": [%s]}", serial, approved, blocked);
	cr_assert(script_trust_apply(json, -1));
	g_free(json);
}

static script_repo *add_repo(const gchar *url) {
	GError *error = NULL;
	staged_repo *staged = script_sync_stage(url, NULL, &error);
	cr_assert_not_null(staged, "%s", error ? error->message : "");
	script_repo *repo = script_sync_accept(staged, &error);
	cr_assert_not_null(repo, "%s", error ? error->message : "");
	return repo;
}

static void expect_refused(const gchar *url) {
	GError *error = NULL;
	staged_repo *staged = script_sync_stage(url, NULL, &error);
	cr_expect_null(staged);
	cr_expect_not_null(error);
	g_clear_error(&error);
}

static gboolean has(const script_repo *repo, const gchar *path) {
	gchar *full_path = script_repo_script_path(repo, path);
	gboolean exists = g_file_test(full_path, G_FILE_TEST_EXISTS);
	cr_expect_eq(exists, script_repo_get_script(repo, path) != NULL, "%s", path);
	g_free(full_path);
	return exists;
}

static int count_staging(void) {
	int nb = 0;
	GDir *dir = g_dir_open(siril_get_script_repos_dir(), 0, NULL);
	const gchar *name;
	while (dir && (name = g_dir_read_name(dir)))
		nb += g_str_has_prefix(name, STAGING_PREFIX);
	if (dir)
		g_dir_close(dir);
	return nb;
}

Test(script_sync, stage) {
	expect_refused(URL);	// does not exist
	expect_refused("http://gitlab.com/author/tools");
	commit(REMOTE, "processing/a.py", "import sirilpy\n", 0);
	expect_refused(URL);	// no manifest
	commit(REMOTE, SCRIPT_MANIFEST, "{}", 0);
	expect_refused(URL);
	commit(REMOTE, SCRIPT_MANIFEST, MANIFEST, 0);
	commit(REMOTE, "processing/link.py", "/etc/passwd", AS_LINK);
	expect_refused(URL);
	commit(REMOTE, "processing/link.py", NULL, DELETE);
	cr_expect_eq(count_staging(), 0);

	GError *error = NULL;
	staged_repo *staged = script_sync_stage(URL, NULL, &error);
	cr_assert_not_null(staged, "%s", error ? error->message : "");
	cr_expect_str_eq(staged->manifest->name, "Test");
	cr_expect_null(script_repos_find_url(URL));	// not added yet
	script_sync_discard(staged);
	cr_expect_eq(count_staging(), 0);

	script_repo *repo = add_repo(URL);
	cr_expect_eq(count_staging(), 0);
	cr_expect(repo->available);
	cr_expect(has(repo, "processing/a.py"));
	cr_expect_eq(script_repo_get_state(repo), SCRIPT_REPO_UNREVIEWED);
	cr_expect_str_eq(repo->origin, URL ".git");

	gchar *path = g_strdup(repo->path);
	cr_expect(script_sync_remove(repo, TRUE, NULL));
	cr_expect_not(g_file_test(path, G_FILE_TEST_EXISTS));
	g_free(path);

	set_list(1, "", "{\"url\": \"" URL "\"}");
	staged = script_sync_stage(URL, NULL, NULL);
	cr_assert_not_null(staged);
	cr_expect_null(script_sync_accept(staged, &error));	// blocked
	cr_expect_not_null(error);
	g_clear_error(&error);
	cr_expect_eq(count_staging(), 0);
}

Test(script_sync, old_staging) {
	gchar *recent = g_build_filename(siril_get_script_repos_dir(), STAGING_PREFIX "1", NULL);
	gchar *old = g_build_filename(siril_get_script_repos_dir(), STAGING_PREFIX "2", NULL);
	cr_assert_eq(g_mkdir_with_parents(recent, 0755), 0);
	cr_assert_eq(g_mkdir_with_parents(old, 0755), 0);
	struct utimbuf times = { time(NULL) - 2 * STAGING_MAX_AGE, time(NULL) - 2 * STAGING_MAX_AGE };
	cr_assert_eq(g_utime(old, &times), 0);
	delete_old_staging();
	cr_expect(g_file_test(recent, G_FILE_TEST_EXISTS));
	cr_expect_not(g_file_test(old, G_FILE_TEST_EXISTS));
	g_free(recent);
	g_free(old);
}

Test(script_sync, update) {
	commit(REMOTE, "processing/a.py", "import sirilpy\n", 0);
	commit(REMOTE, SCRIPT_MANIFEST, MANIFEST, 0);
	set_list(1, "", "");
	script_repo *repo = add_repo(URL);

	/* manual for an unreviewed repository */
	commit(REMOTE, "processing/b.py", "import sirilpy\n", 0);
	cr_expect_eq(script_sync_repo(repo, FALSE), 0);
	cr_expect_not(has(repo, "processing/b.py"));
	cr_expect(repo->update_available);
	gchar *changes = script_sync_describe_update(repo);
	cr_assert_not_null(changes);
	cr_expect_not_null(strstr(changes, "+ processing/b.py"), "%s", changes);
	g_free(changes);
	cr_expect_eq(script_sync_apply_update(repo, NULL), 0);
	cr_expect(has(repo, "processing/b.py"));
	cr_expect_not(repo->update_available);
	cr_expect_null(script_sync_describe_update(repo));

	/* automatic */
	script_repo_set_updates(repo, REPO_UPDATE_AUTO);
	commit(REMOTE, "processing/c.py", "import sirilpy\n", 0);
	g_atomic_int_inc(&repo->running);	// not while a script is running
	cr_expect_eq(script_sync_repo(repo, FALSE), 0);
	cr_expect_not(has(repo, "processing/c.py"));
	g_atomic_int_add(&repo->running, -1);
	cr_expect_eq(script_sync_repo(repo, FALSE), 0);
	cr_expect(has(repo, "processing/c.py"));

	/* an invalid commit is not used */
	commit(REMOTE, "processing/link.py", "/etc/passwd", AS_LINK);
	cr_expect_neq(script_sync_repo(repo, FALSE), 0);
	cr_expect_not_null(repo->error);
	gchar *link = script_repo_script_path(repo, "processing/link.py");
	cr_expect_not(g_file_test(link, G_FILE_TEST_IS_SYMLINK));
	g_free(link);
	commit(REMOTE, "processing/link.py", NULL, DELETE);
	cr_expect_eq(script_sync_repo(repo, FALSE), 0);
	cr_expect_null(repo->error);

	/* nor a rewritten history, unless the user accepts it */
	commit(REMOTE, "processing/d.py", "import sirilpy\n", NO_PARENT);
	cr_expect_neq(script_sync_repo(repo, FALSE), 0);
	cr_expect_not(has(repo, "processing/d.py"));
	cr_expect(repo->update_available);
	cr_expect_eq(script_sync_apply_update(repo, NULL), 0);
	cr_expect(has(repo, "processing/d.py"));

	/* withdrawn: the scripts remain, without updates */
	repo->was_approved = TRUE;
	script_repos_save();
	cr_expect_eq(script_repo_get_state(repo), SCRIPT_REPO_WITHDRAWN);
	commit(REMOTE, "processing/e.py", "import sirilpy\n", 0);
	cr_expect_neq(script_sync_repo(repo, TRUE), 0);
	cr_expect_not(has(repo, "processing/e.py"));
	cr_expect_eq(repo->told, SCRIPT_REPO_WITHDRAWN);
	script_repo_keep_withdrawn(repo);
	cr_expect_eq(script_sync_repo(repo, TRUE), 0);
	cr_expect_eq(script_sync_apply_update(repo, NULL), 0);
	cr_expect(has(repo, "processing/e.py"));

	/* blocked */
	commit(REMOTE, "processing/f.py", "import sirilpy\n", 0);
	set_list(2, "", "{\"url\": \"" URL "\"}");
	cr_expect_neq(script_sync_repo(repo, TRUE), 0);
	cr_expect_neq(script_sync_apply_update(repo, NULL), 0);
	cr_expect_not(has(repo, "processing/f.py"));
	cr_expect_eq(repo->told, SCRIPT_REPO_BLOCKED);
}

/* Without a recent list, third-party repositories are not updated: they could have been
 * blocked. The list cannot be downloaded in the tests */
Test(script_sync, no_list) {
	commit(REMOTE, "processing/a.py", "import sirilpy\n", 0);
	commit(REMOTE, SCRIPT_MANIFEST, MANIFEST, 0);
	script_repo *repo = add_repo(URL);
	script_repo_set_updates(repo, REPO_UPDATE_AUTO);
	commit(REMOTE, "processing/b.py", "import sirilpy\n", 0);
	SCRIPT_TRUST_LIST_URL = "file:///nonexistent/list.json";
	cr_expect_neq(script_sync_repo(repo, FALSE), 0);
	cr_expect_not(has(repo, "processing/b.py"));
	set_list(1, "", "");
	cr_expect_eq(script_sync_repo(repo, FALSE), 0);
	cr_expect(has(repo, "processing/b.py"));
}

#define LEGACY_URL "https://gitlab.com/free-astro/siril-scripts-legacy"
#define LEGACY_ENTRY "{\"id\": \"legacy\", \"name\": \"Legacy\", \"url\": \"" LEGACY_URL "\", \"legacy\": true}"
#define TOOLS_ENTRY "{\"id\": \"tools\", \"name\": \"Tools\", \"url\": \"" URL "\", \"replaces\": [\"processing/moved.py\"]}"

/* Scripts that leave the official repository, then the legacy one */
Test(script_sync, moved) {
	commit("official", "processing/stays.py", "import sirilpy\n", 0);
	commit("official", "Author/legacy.py", "import sirilpy\n", 0);
	commit("official", "processing/moved.py", "import sirilpy\n", 0);
	commit("official", "processing/deleted.py", "import sirilpy\n", 0);
	commit("siril-scripts-legacy.git", "processing/legacy.py", "import sirilpy\n", 0);
	commit("siril-scripts-legacy.git", "processing/moved.py", "import sirilpy\n", 0);
	commit("siril-scripts-legacy.git", SCRIPT_MANIFEST, MANIFEST, 0);
	commit(REMOTE, "processing/moved.py", "import sirilpy\n", 0);
	commit(REMOTE, SCRIPT_MANIFEST, MANIFEST, 0);

	script_repo *official = script_repos_get_official();
	gchar *remote = g_build_filename(tmpdir, "official", NULL);
	g_free(official->url);
	official->url = g_filename_to_uri(remote, NULL, NULL);
	g_free(remote);
	set_list(1, LEGACY_ENTRY ", " TOOLS_ENTRY, "");
	cr_assert_eq(script_sync_repo(official, TRUE), 0);
	const char *selected[] = { "processing/stays.py", "Author/legacy.py", "processing/moved.py", "processing/deleted.py" };
	for (size_t i = 0; i < G_N_ELEMENTS(selected); i++)
		script_repo_set_selected(official, selected[i], TRUE);
	script_repo_set_startup(official, "Author/legacy.py", TRUE);
	GPtrArray *moved = script_sync_find_moved();
	cr_expect_eq(moved->len, 0);
	cr_expect_null(script_repos_find_url(LEGACY_URL));	// not needed
	g_ptr_array_unref(moved);

	commit("official", "Author/legacy.py", NULL, DELETE);
	commit("official", "processing/moved.py", NULL, DELETE);
	commit("official", "processing/deleted.py", NULL, DELETE);
	cr_assert_eq(script_sync_repo(official, TRUE), 0);
	moved = script_sync_find_moved();
	script_repo *legacy = script_repos_find_url(LEGACY_URL);
	cr_assert_not_null(legacy);
	cr_expect(g_hash_table_contains(legacy->selected, "processing/legacy.py"));
	cr_expect(g_hash_table_contains(legacy->startup, "processing/legacy.py"));
	cr_expect(g_hash_table_contains(legacy->selected, "processing/moved.py"));
	cr_assert_eq(moved->len, 1);
	const moved_scripts *deleted = g_ptr_array_index(moved, 0);
	cr_expect_null(deleted->url);
	cr_assert_eq(deleted->scripts->len, 1);
	cr_expect_str_eq(g_ptr_array_index(deleted->scripts, 0), "processing/deleted.py");
	script_sync_accept_moved(deleted);
	g_ptr_array_unref(moved);
	cr_expect_eq(g_hash_table_size(official->selected), 1);

	commit("siril-scripts-legacy.git", "processing/moved.py", NULL, DELETE);
	cr_assert_eq(script_sync_repo(legacy, TRUE), 0);
	moved = script_sync_find_moved();
	cr_assert_eq(moved->len, 1);
	cr_expect_str_eq(((moved_scripts *) g_ptr_array_index(moved, 0))->url, URL);
	g_ptr_array_unref(moved);
	script_repo *tools = add_repo(URL);
	cr_expect_eq(script_repo_get_state(tools), SCRIPT_REPO_APPROVED);
	moved = script_sync_find_moved();
	cr_expect_eq(moved->len, 0);
	cr_expect(g_hash_table_contains(tools->selected, "processing/moved.py"));
	cr_expect_not(g_hash_table_contains(legacy->selected, "processing/moved.py"));
	g_ptr_array_unref(moved);
}

#else
Test(script_sync, not_built) {
	cr_skip_test("built without libgit2");
}
#endif
