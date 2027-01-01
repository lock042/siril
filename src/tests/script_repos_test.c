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

/* Tests of the identification of script repositories and of their scripts */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#ifndef _WIN32
#include <unistd.h>
#endif

#include "core/siril.h"
#include "core/proto.h"
#include "io/script_repos.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

static void expect_key(const char *url, const char *expected) {
	gchar *key = script_repo_url_key(url);
	cr_expect(!g_strcmp0(key, expected), "%s: got %s, expected %s", url,
			key ? key : "NULL", expected ? expected : "NULL");
	g_free(key);
}

Test(script_repos, url_key) {
	const char *same[] = {
		"https://gitlab.com/northlight/siril", "https://gitlab.com/northlight/siril.git",
		"https://gitlab.com/northlight/siril/", "https://gitlab.com/northlight/siril.git/",
		"https://GitLab.com/Northlight/Siril.GIT", "https://gitlab.com:443/northlight/siril",
		"https://gitlab.com./northlight/siril", "http://gitlab.com/northlight/siril",
		"https://user:pass@gitlab.com/northlight/siril", "https://gitlab.com//northlight/./siril",
		"https://gitlab.com/other/../northlight/siril", "https://gitlab.com/north%6Cight/siril",
		"https://gitlab.com/other/%2e%2e/northlight/siril",
		"https://gitlab.com/northlight/siril?a=b#c", "ssh://git@gitlab.com/northlight/siril.git"
	};
	for (size_t i = 0; i < G_N_ELEMENTS(same); i++)
		expect_key(same[i], "gitlab.com/northlight/siril");
	expect_key("https://gitlab.com/group/sub/siril", "gitlab.com/group/sub/siril");
	expect_key("https://gitlab.com/northlight/siril2", "gitlab.com/northlight/siril2");

	const char *invalid[] = { NULL, "", "siril", "https://", "https://gitlab.com", "https://gitlab.com/",
		"https://gitlab.com/..", "https://gitlab.com/.git", "git@gitlab.com:northlight/siril.git",
		"/home/user/siril", "https://gitlab.com/%zz" };
	for (size_t i = 0; i < G_N_ELEMENTS(invalid); i++)
		expect_key(invalid[i], NULL);
}

Test(script_repos, url_is_allowed) {
	cr_expect(script_repo_url_is_allowed("https://gitlab.com/northlight/siril"));
	cr_expect(script_repo_url_is_allowed("HTTPS://gitlab.com/northlight/siril.git"));
	const char *refused[] = { NULL, "", "http://gitlab.com/a/b", "ssh://git@gitlab.com/a/b", "git://gitlab.com/a/b",
		"file:///home/user/siril", "https://user@gitlab.com/a/b", "https://user:pass@gitlab.com/a/b",
		"https://gitlab.com/a/b?x=y", "https://gitlab.com/a/b#c", "https://gitlab.com" };
	for (size_t i = 0; i < G_N_ELEMENTS(refused); i++)
		cr_expect_not(script_repo_url_is_allowed(refused[i]), "%s", refused[i]);
}

Test(script_repos, dir_name) {
	gchar *a = script_repo_dir_name("https://gitlab.com/Northlight/siril.git");
	gchar *b = script_repo_dir_name("https://gitlab.com/northlight/siril");
	gchar *c = script_repo_dir_name("https://gitlab.com/northlight-siril");
	cr_expect(g_str_has_prefix(a, "gitlab.com-northlight-siril-"), "%s", a);
	cr_expect_str_eq(a, b);
	cr_expect_str_neq(a, c);	// only the hash differs
	cr_expect_null(script_repo_dir_name("nothing"));
	g_free(a);
	g_free(b);
	g_free(c);
}

static void expect_relative(const script_repo *repo, const gchar *path, const char *expected) {
	gchar *relative = script_repo_relative_path(repo, path);
	cr_expect(!g_strcmp0(relative, expected), "%s: got %s, expected %s", path,
			relative ? relative : "NULL", expected ? expected : "NULL");
	g_free(relative);
}

Test(script_repos, relative_path) {
	gchar *tmpdir = g_dir_make_tmp("siril-repos-test-XXXXXX", NULL);
	cr_assert_not_null(tmpdir);
	gchar *root = g_build_filename(tmpdir, "repo", NULL);
	gchar *dir = g_build_filename(root, "processing", NULL);
	gchar *script = g_build_filename(dir, "Foo.py", NULL);
	gchar *sibling = g_build_filename(tmpdir, "repo2", "processing", "Foo.py", NULL);
	gchar *missing = g_build_filename(dir, "Gone.py", NULL);
	gchar *dots = g_build_filename(dir, "..", "processing", "Foo.py", NULL);
	gchar *outside = g_build_filename(root, "..", "Foo.py", NULL);
	cr_assert_eq(g_mkdir_with_parents(dir, 0755), 0);
	cr_assert(g_file_set_contents(script, "", -1, NULL));
	script_repo repo = { .path = root };

	expect_relative(&repo, script, "processing/Foo.py");
	expect_relative(&repo, dots, "processing/Foo.py");
	expect_relative(&repo, missing, "processing/Gone.py");
	expect_relative(&repo, sibling, NULL);	// same script name in another directory
	expect_relative(&repo, outside, NULL);
	expect_relative(&repo, root, NULL);
	expect_relative(&repo, "", NULL);
	expect_relative(&repo, NULL, NULL);

	/* the lists of the preferences can have NULL entries */
	GSList *list = g_slist_append(NULL, sibling);
	list = g_slist_append(list, NULL);
	list = g_slist_append(list, dots);
	GHashTable *set = script_repo_relative_paths(&repo, list);
	cr_expect_eq(g_hash_table_size(set), 1);
	cr_expect(g_hash_table_contains(set, "processing/Foo.py"));
	g_hash_table_destroy(set);
	GSList *found = script_repo_find_script(&repo, list, "processing/Foo.py");
	cr_expect(found && found->data == dots);
	cr_expect_null(script_repo_find_script(&repo, list, "Foo.py"));
	g_slist_free(list);

#ifndef _WIN32
	/* links to the script, and to the repository */
	gchar *link = g_build_filename(tmpdir, "link.py", NULL);
	gchar *root_link = g_build_filename(tmpdir, "repolink", NULL);
	cr_assert_eq(symlink(script, link), 0);
	cr_assert_eq(symlink(root, root_link), 0);
	expect_relative(&repo, link, "processing/Foo.py");
	repo.path = root_link;
	expect_relative(&repo, script, "processing/Foo.py");
	g_unlink(root_link);
	g_free(link);
	g_free(root_link);
#endif

	cr_expect(delete_directory(tmpdir, NULL));
	g_free(tmpdir);
	g_free(root);
	g_free(dir);
	g_free(script);
	g_free(sibling);
	g_free(missing);
	g_free(dots);
	g_free(outside);
}
