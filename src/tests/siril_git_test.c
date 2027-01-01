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

/* Tests of the local script and SPCC repositories management. All repositories are
 * local, in a temporary directory: nothing is downloaded. */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#include <utime.h>

/* for the static functions, and to change the URLs */
#include "../io/siril_git.c"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

#ifdef HAVE_LIBGIT2

static gchar *tmpdir = NULL;

static void setup(void) {
	tmpdir = g_dir_make_tmp("siril-git-test-XXXXXX", NULL);
	cr_assert_not_null(tmpdir);
	g_setenv("XDG_DATA_HOME", tmpdir, TRUE);
	g_setenv("GIO_USE_VFS", "local", TRUE); // gvfs would write its metadata there
	initialize_siril_directories();
	cr_assert(g_str_has_prefix(siril_get_scripts_repo_path(), tmpdir));
	cr_assert(g_str_has_prefix(siril_get_spcc_repo_path(), tmpdir));
	git_libgit2_init();
}

static void teardown(void) {
	git_libgit2_shutdown();
	GError *error = NULL;
	cr_expect(delete_directory(tmpdir, &error), "%s", error ? error->message : "");
	g_clear_error(&error);
	g_free(tmpdir);
}

TestSuite(siril_git, .init = setup, .fini = teardown);

static void write_file(const gchar *dir, const gchar *name, const gchar *content) {
	gchar *path = g_build_filename(dir, name, NULL);
	cr_assert(g_file_set_contents(path, content, -1, NULL));
	g_free(path);
}

static gboolean file_exists(const gchar *dir, const gchar *name) {
	gchar *path = g_build_filename(dir, name, NULL);
	gboolean exists = g_file_test(path, G_FILE_TEST_EXISTS);
	g_free(path);
	return exists;
}

/* Commits a file to a repository, creating it if needed. With broken the commit is
 * incomplete: one of its objects is missing. Returns the URL of the repository */
static gchar *commit_to_remote(const gchar *name, const gchar *file, gboolean broken) {
	gchar *path = g_build_filename(tmpdir, name, NULL);
	git_repository *repo = NULL;
	git_index *index = NULL;
	git_tree *tree = NULL;
	git_signature *sig = NULL;
	git_object *parent = NULL;
	git_oid tree_id, commit_id;

	cr_assert_eq(git_repository_init(&repo, path, 0), 0);
	write_file(path, file, "content\n");
	cr_assert_eq(git_repository_index(&index, repo), 0);
	cr_assert_eq(git_index_add_bypath(index, file), 0);
	cr_assert_eq(git_index_write(index), 0);
	cr_assert_eq(git_index_write_tree(&tree_id, index), 0);
	cr_assert_eq(git_tree_lookup(&tree, repo, &tree_id), 0);
	cr_assert_eq(git_signature_now(&sig, "test", "test@example.com"), 0);
	git_revparse_single(&parent, repo, "HEAD"); // fails for the first commit
	const git_commit *parents[] = { (git_commit *) parent };
	cr_assert_eq(git_commit_create(&commit_id, repo, "HEAD", sig, sig, NULL, "test", tree,
				parent ? 1 : 0, parents), 0);

	if (broken) {
		const char *id = git_oid_tostr_s(&tree_id);
		gchar *subdir = g_strndup(id, 2);
		gchar *object = g_build_filename(path, ".git", "objects", subdir, id + 2, NULL);
		cr_assert_eq(g_unlink(object), 0);
		g_free(object);
		g_free(subdir);
	}

	git_object_free(parent);
	git_signature_free(sig);
	git_tree_free(tree);
	git_index_free(index);
	git_repository_free(repo);
	gchar *url = g_filename_to_uri(path, NULL, NULL);
	g_free(path);
	return url;
}

static gboolean requires_ok(const gchar *line, const gchar *version) {
	gboolean compatible = FALSE;
	cr_expect(parse_requires_line(line, get_version_number_from_string(version), &compatible), "%s", line);
	return compatible;
}

Test(siril_git, requires) {
	cr_expect(requires_ok("requires 1.2.0", "1.5.0"));
	cr_expect(requires_ok("requires 1.5.0", "1.5.0"));
	cr_expect_not(requires_ok("requires 1.6.0", "1.5.0"));
	/* obsolete from the second version */
	cr_expect(requires_ok("requires 1.2.0 1.6.0", "1.5.0"));
	cr_expect_not(requires_ok("requires 1.2.0 1.5.0", "1.5.0"));
	cr_expect_not(requires_ok("requires 1.2.0 1.4.0", "1.5.0"));
	/* spacing, line endings and comments */
	cr_expect(requires_ok("  requires   1.2.0  \t 1.6.0 \r", "1.5.0"));
	cr_expect(requires_ok("requires 1.2.0\r", "1.5.0"));
	cr_expect(requires_ok("requires 1.2.0 # not 1.4.0", "1.5.0"));
	cr_expect_not(requires_ok("requires", "1.5.0"));

	gboolean compatible = FALSE;
	version_number v = get_version_number_from_string("1.5.0");
	cr_expect_not(parse_requires_line("# requires 1.2.0", v, &compatible));
	cr_expect_not(parse_requires_line("", v, &compatible));
	cr_expect_not(parse_requires_line("load requires", v, &compatible));
}

Test(siril_git, pyc_magic) {
	const gchar *dir = siril_get_scripts_repo_path();
	g_mkdir_with_parents(dir, 0755);
	write_file(dir, "good.pyc", "abcd");
	write_file(dir, "bad.pyc", "efgh");
	g_strlcpy(com.python_magic, "61626364", sizeof com.python_magic);
	cr_expect(pyscript_version_check(script_repos_get_official(), "good.pyc"));
	cr_expect_not(pyscript_version_check(script_repos_get_official(), "bad.pyc"));
}

static void set_age(const gchar *dir, const gchar *name, int seconds) {
	gchar *path = g_build_filename(dir, name, NULL);
	struct utimbuf times = { time(NULL) - seconds, time(NULL) - seconds };
	cr_assert_eq(g_utime(path, &times), 0);
	g_free(path);
}

/* A repository that cannot be opened is deleted, unless it is in use */
Test(siril_git, locks) {
	SPCC_REPOSITORY_URL = commit_to_remote("remote", "spcc.json", FALSE);
	const gchar *dir = siril_get_spcc_repo_path();
	gchar *git_dir = g_build_filename(dir, ".git", NULL);
	g_mkdir_with_parents(git_dir, 0755);
	write_file(git_dir, "index.lock", "");
	write_file(dir, "marker", "");

	cr_expect_neq(auto_update_gitspcc(TRUE), 0);
	cr_expect(file_exists(git_dir, "index.lock"));
	cr_expect(file_exists(dir, "marker"));
	cr_expect_not(com.spcc_repo_available);

	set_age(git_dir, "index.lock", 2 * GIT_LOCK_STALE_SECONDS);
	cr_expect_eq(auto_update_gitspcc(TRUE), 0);
	cr_expect_not(file_exists(dir, "marker"));
	cr_expect(file_exists(dir, "spcc.json"));
	cr_expect(com.spcc_repo_available);
	g_free(git_dir);
}

/* When fetching reports missing objects the repository is cloned again, from the URL
 * it is given: it used to be that of the scripts, also for the SPCC repository */
static void test_repair(gboolean can_clone) {
	gchar *url = commit_to_remote("broken", "old.json", FALSE);
	gchar *good_url = commit_to_remote("good", "spcc.json", FALSE);
	gchar *dir = g_build_filename(tmpdir, "local", NULL);
	git_repository *repo = NULL;
	cr_assert_eq(git_clone(&repo, url, dir, NULL), 0);
	cr_expect_eq(lg2_fetch(&repo, good_url), 0);
	cr_expect(file_exists(dir, "old.json"));

	g_free(commit_to_remote("broken", "new.json", TRUE));
	if (can_clone) {
		cr_expect_eq(lg2_fetch(&repo, good_url), REPO_REPAIRED);
		cr_expect_not(file_exists(dir, "old.json"));
		cr_expect(file_exists(dir, "spcc.json"));

		/* the handle must be that of the new repository */
		cr_assert_not_null(repo);
		git_object *commit = NULL;
		cr_expect_eq(git_revparse_single(&commit, repo, "HEAD"), 0);
		git_object_free(commit);
		git_repository_free(repo);
	} else {
		cr_expect_lt(lg2_fetch(&repo, "file:///nonexistent/siril-test"), 0);
		cr_expect_null(repo);
	}
	g_free(dir);
	g_free(url);
	g_free(good_url);
}

Test(siril_git, repair) {
	test_repair(TRUE);
}

/* The same through the update of the SPCC repository, which must not get the scripts */
Test(siril_git, repair_spcc) {
	gchar *broken_url = commit_to_remote("spcc", "spcc.json", FALSE);
	SPCC_REPOSITORY_URL = broken_url;
	SCRIPT_REPOSITORY_URL = commit_to_remote("scripts", "script.py", FALSE);
	const gchar *dir = siril_get_spcc_repo_path();
	cr_assert_eq(auto_update_gitspcc(TRUE), 0);
	cr_expect(com.spcc_repo_available);

	/* this remote cannot be cloned either */
	g_free(commit_to_remote("spcc", "new.json", TRUE));
	cr_expect_neq(auto_update_gitspcc(TRUE), 0);
	cr_expect_not(com.spcc_repo_available);
	cr_expect_not(file_exists(dir, "script.py"));
	g_free(broken_url);
}

/* A directory that is not a clone of the expected repository is replaced, local changes are discarded, and nothing is cloned offline */
Test(siril_git, sync) {
	gchar *url = commit_to_remote("remote", "a.py", FALSE);
	gchar *other_url = commit_to_remote("other", "b.py", FALSE);
	gchar *dir = g_build_filename(tmpdir, "local", NULL);
	git_repo_spec spec = { .name = "test", .url = url, .path = dir };
	gboolean available = TRUE;

	set_online_status(FALSE);
	cr_expect_neq(git_repo_sync(&spec, TRUE, &available), 0);
	cr_expect_not(available);
	set_online_status(TRUE);

	cr_expect_eq(git_repo_sync(&spec, TRUE, &available), 0);
	cr_expect(available);
	cr_expect(file_exists(dir, "a.py"));

	/* only updated on request */
	g_free(commit_to_remote("remote", "c.py", FALSE));
	write_file(dir, "a.py", "changed\n");
	cr_expect_eq(git_repo_sync(&spec, FALSE, &available), 0);
	cr_expect_not(file_exists(dir, "c.py"));
	cr_expect_eq(git_repo_sync(&spec, TRUE, &available), 0);
	cr_expect(file_exists(dir, "c.py"));
	gchar *path = g_build_filename(dir, "a.py", NULL), *content = NULL;
	cr_expect(g_file_get_contents(path, &content, NULL, NULL));
	cr_expect_str_eq(content, "content\n");
	g_free(content);
	g_free(path);

	/* another remote */
	spec.url = other_url;
	cr_expect_eq(git_repo_sync(&spec, TRUE, &available), 0);
	cr_expect(available);
	cr_expect(file_exists(dir, "b.py"));
	cr_expect_not(file_exists(dir, "a.py"));

	/* not a repository */
	cr_assert(delete_directory(dir, NULL));
	cr_assert_eq(g_mkdir(dir, 0755), 0);
	write_file(dir, "junk", "");
	cr_expect_eq(git_repo_sync(&spec, TRUE, &available), 0);
	cr_expect(available);
	cr_expect_not(file_exists(dir, "junk"));

	g_free(dir);
	g_free(url);
	g_free(other_url);
}

/* Incompatible scripts are only listed if they are selected: this very script, not one
 * whose path ends the same */
Test(siril_git, list_scripts) {
	SCRIPT_REPOSITORY_URL = commit_to_remote("scripts", "old.ssf", FALSE);
	g_free(commit_to_remote("scripts", "new.py", FALSE));
	const gchar *dir = siril_get_scripts_repo_path();
	gchar *other = g_build_filename(tmpdir, "mine", "old.ssf", NULL);
	com.pref.selected_scripts = g_slist_append(NULL, other);
	cr_assert_eq(auto_update_gitscripts(TRUE), 0);	// old.ssf has no requires command
	cr_expect_eq(g_slist_length(com.repo_scripts), 1);
	cr_expect_str_eq(com.repo_scripts->data, "new.py");

	gchar *selected = g_build_filename(dir, "old.ssf", NULL);
	com.pref.selected_scripts->data = selected;
	cr_assert_eq(auto_update_gitscripts(TRUE), 0);
	cr_expect_eq(g_slist_length(com.repo_scripts), 2);

	size_t size = 0;
	gchar *content = get_script_content_string_from_file_revision(selected, 0, &size, NULL, NULL);
	cr_expect_str_eq(content, "content\n");
	g_free(content);
	cr_expect_null(get_script_content_string_from_file_revision(other, 0, &size, NULL, NULL));

	g_slist_free_full(com.repo_scripts, g_free);
	g_slist_free(com.pref.selected_scripts);
	g_free(selected);
	g_free(other);
}

Test(siril_git, repair_fails) {
	test_repair(FALSE);
}

#else
Test(siril_git, not_built) {
	cr_skip_test("built without libgit2");
}
#endif
