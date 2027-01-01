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

/* Tests of the registry of script repositories and of their scripts, and of the list of
 * approved and blocked repositories */

#include <criterion/criterion.h>
#include <glib/gstdio.h>
#ifndef _WIN32
#include <unistd.h>
#endif

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_app_dirs.h"
#include "io/script_repos.h"
#include "io/script_trust.h"

/* for the static functions */
#include "../io/script_info.c"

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

static void expect_relative(const gchar *root, const gchar *path, const char *expected) {
	gchar *relative = script_path_below(root, path);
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

	expect_relative(root, script, "processing/Foo.py");
	expect_relative(root, dots, "processing/Foo.py");
	expect_relative(root, missing, "processing/Gone.py");
	expect_relative(root, sibling, NULL);	// same script name in another directory
	expect_relative(root, outside, NULL);
	expect_relative(root, root, NULL);
	expect_relative(root, "", NULL);
	expect_relative(root, NULL, NULL);

#ifndef _WIN32
	/* links to the script, and to the repository */
	gchar *link = g_build_filename(tmpdir, "link.py", NULL);
	gchar *root_link = g_build_filename(tmpdir, "repolink", NULL);
	cr_assert_eq(symlink(script, link), 0);
	cr_assert_eq(symlink(root, root_link), 0);
	expect_relative(root, link, "processing/Foo.py");
	expect_relative(root_link, script, "processing/Foo.py");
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

#define LIST(serial, approved, blocked) "{\"schema\": 1, \"serial\": " serial \
	", \"repositories\": [" approved "], \"blocked\": [" blocked "]}"
#define NORTHLIGHT "{\"id\": \"northlight\", \"name\": \"Northlight\", \"url\": \"https://gitlab.com/northlight/siril.git\", " \
	"\"previous_urls\": [\"https://github.com/northlight/siril\"], \"replaces\": [\"processing/A.py\"]}"
#define LEGACY "{\"id\": \"legacy\", \"name\": \"Legacy\", \"url\": \"https://gitlab.com/free-astro/siril-scripts-legacy\", \"legacy\": true}"

static script_trust_list *parse(const char *json) {
	GError *error = NULL;
	script_trust_list *list = script_trust_list_parse(json, -1, &error);
	cr_expect((list != NULL) == (error == NULL));
	g_clear_error(&error);
	return list;
}

Test(script_trust, parse) {
	const char *invalid[] = { NULL, "", "[]", "{}", "{\"schema\": 1", "{\"schema\": 2, \"serial\": 1, \"repositories\": [], \"blocked\": []}",
		LIST("-1", "", ""), LIST("\"1\"", "", ""), LIST("1.5", "", ""),
		"{\"schema\": 1, \"serial\": 1, \"blocked\": []}", "{\"schema\": 1, \"serial\": 1, \"repositories\": []}" };
	for (size_t i = 0; i < G_N_ELEMENTS(invalid); i++) {
		script_trust_list *list = parse(invalid[i]);
		cr_expect_null(list, "%s", invalid[i]);
		script_trust_list_free(list);
	}

	/* invalid entries do not prevent the others from being used */
	script_trust_list *list = parse(LIST("3",
				"{\"id\": \"x\", \"name\": \"X\", \"url\": \"http://a.org/b\"}, {\"name\": \"Y\"}, 4, " NORTHLIGHT,
				"{\"url\": \"nothing\"}, {}, {\"url\": \"https://github.com/oldmill/scripts\", \"reason\": \"Compromised\"}"));
	cr_assert_not_null(list);
	cr_expect_eq(list->serial, 3);
	cr_assert_eq(list->approved->len, 1);
	const approved_repo *repo = script_trust_find_approved(list, "https://github.com/Northlight/siril.git");
	cr_assert_not_null(repo);
	cr_expect_str_eq(repo->id, "northlight");
	cr_expect_str_eq(repo->replaces[0], "processing/A.py");
	cr_expect_null(repo->branch);
	cr_expect_not(repo->legacy);
	const blocked_repo *block = script_trust_find_blocked(list, "https://github.com/OldMill/Scripts.git");
	cr_assert_not_null(block);
	cr_expect_str_eq(block->reason, "Compromised");

	/* older lists are refused */
	script_trust_list *older = parse(LIST("2", "", "")), *same = parse(LIST("3", "", ""));
	cr_expect(script_trust_list_supersedes(older, NULL));
	cr_expect(script_trust_list_supersedes(list, older));
	cr_expect(script_trust_list_supersedes(same, list));
	cr_expect_not(script_trust_list_supersedes(older, list));
	cr_expect_not(script_trust_list_supersedes(NULL, NULL));
	script_trust_list_free(older);
	script_trust_list_free(same);
	script_trust_list_free(list);
}

static void expect_state(const script_trust_list *list, const char *url, const char *origin,
		gboolean was_approved, script_repo_state expected) {
	script_repo_state state = script_trust_get_state(list, url, origin, was_approved);
	cr_expect_eq(state, expected, "%s (origin %s): got %d, expected %d", url,
			origin ? origin : "none", state, expected);
}

Test(script_trust, states) {
	const char *official = "https://gitlab.com/free-astro/siril-scripts";
	const char *north = "https://gitlab.com/northlight/siril", *other = "https://github.com/someuser/tools";

	/* no list yet */
	expect_state(NULL, official, NULL, FALSE, SCRIPT_REPO_OFFICIAL);
	expect_state(NULL, north, NULL, TRUE, SCRIPT_REPO_APPROVED);
	expect_state(NULL, other, NULL, FALSE, SCRIPT_REPO_UNREVIEWED);

	script_trust_list *list = parse(LIST("1", NORTHLIGHT ", " LEGACY, ""));
	expect_state(list, official, NULL, FALSE, SCRIPT_REPO_OFFICIAL);
	expect_state(list, north, NULL, TRUE, SCRIPT_REPO_APPROVED);
	expect_state(list, north, NULL, FALSE, SCRIPT_REPO_APPROVED);	// approved since it was added
	expect_state(list, "https://gitlab.com/free-astro/siril-scripts-legacy.git", NULL, TRUE, SCRIPT_REPO_LEGACY);
	expect_state(list, other, NULL, FALSE, SCRIPT_REPO_UNREVIEWED);
	expect_state(list, other, NULL, TRUE, SCRIPT_REPO_WITHDRAWN);
	script_trust_list_free(list);

	/* a block of any of the addresses wins over the approval */
	const char *blocks[] = { "https://gitlab.com/Northlight/Siril", "https://github.com/northlight/siril.git",
		"https://gitlab.com/northlight/*", "https://github.com/NorthLight/*" };
	for (size_t i = 0; i < G_N_ELEMENTS(blocks); i++) {
		gchar *json = g_strdup_printf(LIST("2", "%s", "{\"url\": \"%s\"}"), NORTHLIGHT, blocks[i]);
		list = parse(json);
		cr_assert_not_null(list);
		expect_state(list, north, NULL, TRUE, SCRIPT_REPO_BLOCKED);
		expect_state(list, "https://github.com/northlight/siril", NULL, FALSE, SCRIPT_REPO_BLOCKED);
		expect_state(list, other, north, FALSE, SCRIPT_REPO_BLOCKED);	// from its clone
		expect_state(list, other, NULL, FALSE, SCRIPT_REPO_UNREVIEWED);
		expect_state(list, "https://gitlab.com/northlight2/siril", NULL, FALSE, SCRIPT_REPO_UNREVIEWED);
		script_trust_list_free(list);
		g_free(json);
	}

	cr_expect(script_repo_state_can_run(SCRIPT_REPO_WITHDRAWN));
	cr_expect_not(script_repo_state_can_run(SCRIPT_REPO_BLOCKED));
}

/************************* files *************************/

static gboolean requires_ok(const gchar *line, const gchar *version) {
	gboolean compatible = FALSE;
	cr_expect(parse_requires_line(line, get_version_number_from_string(version), &compatible), "%s", line);
	return compatible;
}

Test(script_info, requires) {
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

static void expect_class(const char *path, gboolean official, int expected, const char *expected_folder) {
	script_category category = SCRIPT_CATEGORY_OTHER;
	gchar *folder = NULL;
	gboolean listed = script_repo_classify(path, official, &category, &folder);
	cr_expect_eq(listed ? (int) category : -1, expected, "%s: got %d", path, listed ? (int) category : -1);
	cr_expect(!g_strcmp0(folder, expected_folder), "%s: got %s", path, folder ? folder : "NULL");
	g_free(folder);
}

Test(script_repos, classify) {
	expect_class("processing/Foo.py", FALSE, SCRIPT_CATEGORY_PROCESSING, NULL);
	expect_class("preprocessing/Foo.ssf", FALSE, SCRIPT_CATEGORY_PREPROCESSING, NULL);
	expect_class("utility/Foo/Foo.py", FALSE, SCRIPT_CATEGORY_UTILITY, NULL);
	const char *ignored[] = { "Foo.py", "core/Foo.py", "processing/core/Foo.py", "utility/Foo/engine.py", "tests/Foo.py",
		"processing/a/b/b.py", "processing/Foo.pyc", "processing/README.md", "processing/py", "processing/.py/.py/x" };
	for (size_t i = 0; i < G_N_ELEMENTS(ignored); i++)
		expect_class(ignored[i], FALSE, -1, NULL);

	expect_class("core/Foo.py", TRUE, SCRIPT_CATEGORY_CORE, NULL);
	expect_class("VeraLux/Foo.py", TRUE, SCRIPT_CATEGORY_OTHER, "VeraLux");
	expect_class("a/processing/Foo.py", TRUE, SCRIPT_CATEGORY_PROCESSING, NULL);
	expect_class("processing/Foo.txt", TRUE, -1, NULL);
}

Test(script_repos, manifest) {
	const char *invalid[] = { NULL, "", "{}", "{\"schema\": 2, \"name\": \"A\", \"author\": \"B\"}", "{\"schema\": 1, \"name\": \"A\"}",
		"{\"schema\": 1, \"name\": \" \\n\", \"author\": \"B\"}" };
	for (size_t i = 0; i < G_N_ELEMENTS(invalid); i++) {
		GError *error = NULL;
		cr_expect_null(script_manifest_parse(invalid[i], -1, &error), "%zu", i);
		cr_expect_not_null(error);
		g_clear_error(&error);
	}
	/* line breaks and changes of the text direction are removed */
	script_manifest *manifest = script_manifest_parse("{\"schema\": 1, \"name\": \"A\\nB\\u202e\", \"author\": \"C\", \"other\": 1, "
			"\"scripts\": {\"processing/a.py\": {\"name\": \"Script A\", \"version\": \"1.0\"}}}", -1, NULL);
	cr_assert_not_null(manifest);
	cr_expect_str_eq(manifest->name, "A B");
	const repo_script *script = g_hash_table_lookup(manifest->scripts, "processing/a.py");
	cr_assert_not_null(script);
	cr_expect_str_eq(script->name, "Script A");
	cr_expect_null(script->summary);
	script_manifest_free(manifest);
}

/************************* registry *************************/

static gchar *tmpdir = NULL;

static void setup(void) {
	tmpdir = g_dir_make_tmp("siril-repos-test-XXXXXX", NULL);
	cr_assert_not_null(tmpdir);
	g_setenv("XDG_DATA_HOME", tmpdir, TRUE);
	g_setenv("GIO_USE_VFS", "local", TRUE);
	initialize_siril_directories();
	com.pref.use_scripts_repository = TRUE;
	com.pref.auto_script_update = TRUE;
}

static void teardown(void) {
	cr_expect(delete_directory(tmpdir, NULL));
	g_free(tmpdir);
}

TestSuite(registry, .init = setup, .fini = teardown);

static void add_scripts(script_repo *repo, const char *first, ...) {
	GPtrArray *paths = g_ptr_array_new();
	va_list args;
	va_start(args, first);
	for (const char *path = first; path; path = va_arg(args, const char *)) {
		gchar *full_path = script_repo_script_path(repo, path), *dir = g_path_get_dirname(full_path);
		cr_assert_eq(g_mkdir_with_parents(dir, 0755), 0);
		cr_assert(g_file_set_contents(full_path, g_str_has_suffix(path, ".ssf") ? "requires 1.0.0\n" : "import sirilpy\n", -1, NULL));
		g_free(dir);
		g_free(full_path);
		g_ptr_array_add(paths, (gpointer) path);
	}
	va_end(args);
	script_repo_set_scripts(repo, paths, NULL);
	g_ptr_array_unref(paths);
}

static gchar *read_registry_file(void) {
	gchar *path = g_build_filename(siril_get_script_repos_dir(), "repositories.json", NULL), *content = NULL;
	cr_assert(g_file_get_contents(path, &content, NULL, NULL));
	g_free(path);
	return content;
}

static void write_registry_file(const gchar *content) {
	gchar *path = g_build_filename(siril_get_script_repos_dir(), "repositories.json", NULL);
	cr_assert(g_file_set_contents(path, content, -1, NULL));
	g_free(path);
}

#define NORTH_URL "https://gitlab.com/northlight/siril"
#define OTHER_URL "https://github.com/someuser/tools"

/* The scripts chosen with a previous version, that are only those of its repository */
Test(registry, import) {
	gchar *user_script = g_build_filename(tmpdir, "mine", "a.py", NULL);
	com.pref.selected_scripts = g_slist_prepend(NULL, g_build_filename(siril_get_old_scripts_repo_path(), "processing", "a.py", NULL));
	com.pref.selected_scripts = g_slist_prepend(com.pref.selected_scripts, NULL);
	com.pref.startup_scripts = g_slist_prepend(NULL, g_build_filename(siril_get_old_scripts_repo_path(), "utility", "b.py", NULL));
	com.pref.startup_scripts = g_slist_prepend(com.pref.startup_scripts, user_script);

	script_repo *official = script_repos_get_official();
	cr_expect_eq(g_hash_table_size(official->selected), 1);
	cr_expect(g_hash_table_contains(official->selected, "processing/a.py"));
	cr_expect_eq(g_hash_table_size(official->startup), 1);
	cr_expect(g_hash_table_contains(official->startup, "utility/b.py"));

	/* at startup: those of the repository that exist, and the others */
	add_scripts(official, "utility/b.py", NULL);
	GSList *paths = script_repos_get_startup_paths();
	cr_assert_eq(g_slist_length(paths), 2);
	cr_expect(g_str_has_prefix(paths->data, siril_get_scripts_repo_path()));
	cr_expect_str_eq(paths->next->data, user_script);
	g_slist_free_full(paths, g_free);

	/* disabling the repositories does not stop the scripts of the user */
	com.pref.use_scripts_repository = FALSE;
	paths = script_repos_get_startup_paths();
	cr_assert_eq(g_slist_length(paths), 1);
	cr_expect_str_eq(paths->data, user_script);
	g_slist_free_full(paths, g_free);
}

Test(registry, stored) {
	cr_expect_null(script_repos_add("http://gitlab.com/a/b", NULL, "A", FALSE));
	script_repo *repo = script_repos_add(OTHER_URL, "stable", "Siril team", FALSE);
	cr_assert_not_null(repo);
	cr_expect_eq(script_repos_add(OTHER_URL ".git", NULL, "B", FALSE), repo);
	cr_expect_eq(script_repos_find_url("https://GitHub.com/SomeUser/tools/"), repo);
	cr_expect_str_eq(repo->id, "x-tools");
	script_repo *same_name = script_repos_add("https://github.com/another/tools", NULL, NULL, FALSE);
	cr_expect_str_eq(same_name->id, "x-tools-2");

	/* its name does not hide where it comes from */
	gchar *name = script_repo_display_name(repo);
	cr_expect_not_null(strstr(name, "github.com/someuser/tools"), "%s", name);
	g_free(name);
	cr_expect_not(script_repo_updates_automatically(repo));
	script_repo_set_updates(repo, REPO_UPDATE_AUTO);
	cr_expect(script_repo_updates_automatically(repo));
	script_repo_set_selected(repo, "processing/a.py", TRUE);

	/* changes of another instance are kept */
	gchar *content = read_registry_file();
	gchar **parts = g_strsplit(content, "\"processing/a.py\"", -1);
	cr_assert_eq(g_strv_length(parts), 2);
	gchar *changed = g_strjoinv("\"processing/a.py\", \"processing/other.py\"", parts);
	write_registry_file(changed);
	script_repo_set_startup(repo, "processing/b.py", TRUE);
	cr_expect(g_hash_table_contains(repo->selected, "processing/other.py"));
	g_free(changed);
	g_strfreev(parts);
	g_free(content);
	content = read_registry_file();
	cr_expect_not_null(strstr(content, "processing/other.py"));
	cr_expect_not_null(strstr(content, "processing/b.py"));
	cr_expect_not_null(strstr(content, "stable"));
	g_free(content);

	script_repos_remove(same_name);
	cr_expect_null(script_repos_find_id("x-tools-2"));
	script_repos_remove(script_repos_get_official());	// not possible
	cr_expect_str_eq(script_repos_get_official()->id, "siril");

	/* an invalid file is not fatal */
	write_registry_file("{\"schema\": 1");
	script_repo_set_selected(repo, "processing/c.py", TRUE);
	content = read_registry_file();
	cr_expect_not_null(strstr(content, "processing/c.py"));
	g_free(content);
}

static void expect_check(const gchar *path, gboolean expected) {
	gchar *reason = NULL;
	cr_expect_eq(script_repos_check_path(path, &reason), expected, "%s", path);
	cr_expect_eq(reason == NULL, expected);
	g_free(reason);
}

Test(registry, gate) {
	script_repo *official = script_repos_get_official();
	script_repo *repo = script_repos_add(OTHER_URL, NULL, "Tools", FALSE);
	add_scripts(official, "processing/a.py", NULL);
	add_scripts(repo, "processing/a.py", "core/c.py", NULL);
	cr_expect_eq(repo->scripts->len, 1);	// no core scripts
	gchar *path = script_repo_script_path(repo, "processing/a.py");
	gchar *official_path = script_repo_script_path(official, "processing/a.py");
	gchar *unknown = g_build_filename(siril_get_script_repos_dir(), "unknown", "a.py", NULL);
	gchar *mine = g_build_filename(tmpdir, "mine.py", NULL), *link = g_build_filename(tmpdir, "link.py", NULL);
	cr_assert(g_file_set_contents(mine, "", -1, NULL));
	script_repo_set_selected(repo, "processing/a.py", TRUE);
	script_repo_set_startup(repo, "processing/a.py", TRUE);

	expect_check(path, TRUE);
	expect_check(official_path, TRUE);
	expect_check(mine, TRUE);
	expect_check(unknown, FALSE);
	cr_expect(script_repo_in_menu(repo, g_ptr_array_index(repo->scripts, 0)));

	cr_expect(script_trust_apply(LIST("5", "", "{\"url\": \"https://github.com/SomeUser/*\", \"reason\": \"Compromised\"}"), -1));
	expect_check(path, FALSE);
	expect_check(official_path, TRUE);
	expect_check(mine, TRUE);
	cr_expect_not(script_repo_in_menu(repo, g_ptr_array_index(repo->scripts, 0)));
	cr_expect_not(script_repo_updates_automatically(repo));
#ifndef _WIN32
	cr_assert_eq(symlink(path, link), 0);
	expect_check(link, FALSE);
#endif
	/* an older list does not unblock it */
	cr_expect_not(script_trust_apply(LIST("4", "", ""), -1));
	expect_check(path, FALSE);
	cr_expect(script_trust_apply(LIST("6", "", ""), -1));
	expect_check(path, TRUE);
	g_free(path);
	g_free(official_path);
	g_free(unknown);
	g_free(mine);
	g_free(link);
}

static void expect_resolved(const char *name, const script_repo *repo, const char *path, gboolean has_error) {
	gchar *error = NULL;
	gchar *result = script_repos_resolve(name, &error);
	gchar *expected = repo ? script_repo_script_path(repo, path) : NULL;
	cr_expect(!g_strcmp0(result, expected), "%s: got %s", name, result ? result : "NULL");
	cr_expect_eq(error != NULL, has_error, "%s: %s", name, error ? error : "no error");
	g_free(error);
	g_free(result);
	g_free(expected);
}

Test(registry, resolve) {
	cr_assert(script_trust_apply(LIST("1", NORTHLIGHT, ""), -1));
	script_repo *official = script_repos_get_official();
	script_repo *other = script_repos_add(OTHER_URL, NULL, "Tools", FALSE);
	script_repo *other2 = script_repos_add("https://github.com/x/more", NULL, "More", FALSE);
	script_repo *north = script_repos_add(NORTH_URL, NULL, NULL, TRUE);
	cr_expect_str_eq(north->id, "northlight");
	add_scripts(official, "processing/a.py", "utility/s.ssf", NULL);
	add_scripts(north, "processing/a.py", "processing/b.py", NULL);
	add_scripts(other, "processing/a.py", "processing/b.py", "utility/c.py", "utility/d.py", NULL);
	add_scripts(other2, "processing/d.py", NULL);

	expect_resolved("a.py", official, "processing/a.py", FALSE);
	expect_resolved("b.py", north, "processing/b.py", FALSE);
	expect_resolved("c.py", other, "utility/c.py", FALSE);
	expect_resolved("d.py", NULL, NULL, TRUE);	// in two repositories of the same level
	expect_resolved("x-more:d.py", other2, "processing/d.py", FALSE);
	expect_resolved("northlight:a.py", north, "processing/a.py", FALSE);
	expect_resolved("northlight:processing/a.py", north, "processing/a.py", FALSE);
	expect_resolved("northlight:c.py", NULL, NULL, FALSE);
	expect_resolved("s.ssf", NULL, NULL, FALSE);	// not for pyscript
	expect_resolved("nothing.py", NULL, NULL, FALSE);
}

/* The identifiers of the list cannot be those given to the other repositories */
Test(script_trust, ids) {
	const char *refused[] = { "siril", "x-tools", "a:b", "" };
	for (size_t i = 0; i < G_N_ELEMENTS(refused); i++) {
		gchar *json = g_strdup_printf(LIST("1", "{\"id\": \"%s\", \"name\": \"A\", \"url\": \"https://a.org/b\"}", ""), refused[i]);
		script_trust_list *list = parse(json);
		cr_assert_not_null(list);
		cr_expect_eq(list->approved->len, 0, "%s", refused[i]);
		script_trust_list_free(list);
		g_free(json);
	}
}
