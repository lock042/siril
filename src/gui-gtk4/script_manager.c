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

#include "core/proto.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/python_gui.h"
#include "gui-gtk4/script_manager.h"
#include "gui-gtk4/script_menu.h"
#include "gui-gtk4/utils.h"
#include "io/script_repos.h"
#include "io/script_sync.h"
#include "io/script_trust.h"
#include "io/siril_git.h"

/* Window to choose the scripts of the menu and to manage their repositories.
 * All changes apply at once. The slow operations are done in a thread, one at a time. */

typedef enum { VIEW_ALL, VIEW_MENU, VIEW_UPDATES, VIEW_REPO } manager_view;

static GtkWidget *window = NULL;
static GtkWidget *sidebar, *script_list, *search_entry, *category_dropdown;
static GtkWidget *add_button, *update_button, *cancel_button, *spinner, *status_label;
static GtkWidget *repo_box, *repo_title, *repo_info, *repo_apply_button, *repo_keep_button, *repo_remove_button, *repo_auto_check;
static GtkWidget *details_box, *script_title, *script_info_label, *script_summary;
static GtkWidget *menu_check, *startup_check, *source_button, *revision_button;
static GtkWidget *empty_label;

static manager_view current_view = VIEW_ALL;
static script_repo *current_repo = NULL;	// for VIEW_REPO
static script_repo *shown_repo = NULL;		// of the script in the details
static gchar *shown_path = NULL;
static gboolean filling = FALSE;		// ignore the signals of the widgets being updated
static gboolean busy = FALSE;

static void fill_sidebar(void);
static void fill_scripts(void);

static void refresh_menu(void) {
	g_thread_unref(g_thread_new("refresh_script_menu", refresh_script_menu_in_thread, GINT_TO_POINTER(0)));
}

static const gchar *state_name(script_repo_state state) {
	switch (state) {
		case SCRIPT_REPO_OFFICIAL: return _("Official");
		case SCRIPT_REPO_APPROVED: return _("Approved");
		case SCRIPT_REPO_LEGACY: return _("Legacy");
		case SCRIPT_REPO_WITHDRAWN: return _("No longer approved");
		case SCRIPT_REPO_BLOCKED: return _("Blocked");
		default: return _("Unreviewed");
	}
}

static const gchar *state_class(script_repo_state state) {
	switch (state) {
		case SCRIPT_REPO_BLOCKED: return "state-bad";
		case SCRIPT_REPO_UNREVIEWED:
		case SCRIPT_REPO_WITHDRAWN: return "state-warning";
		default: return "state-good";
	}
}

static GtkWidget *new_label(const gchar *text, gboolean wrap) {
	GtkWidget *label = gtk_label_new(text);
	gtk_label_set_xalign(GTK_LABEL(label), 0.f);
	if (wrap) {
		gtk_label_set_wrap(GTK_LABEL(label), TRUE);
		gtk_label_set_wrap_mode(GTK_LABEL(label), PANGO_WRAP_WORD_CHAR);
	} else {
		gtk_label_set_ellipsize(GTK_LABEL(label), PANGO_ELLIPSIZE_END);
	}
	return label;
}

static GtkWidget *new_state_label(script_repo_state state) {
	GtkWidget *label = gtk_label_new(state_name(state));
	gtk_widget_add_css_class(label, state_class(state));
	gtk_widget_add_css_class(label, "caption");
	return label;
}

static void set_margins(GtkWidget *widget, int margin) {
	gtk_widget_set_margin_start(widget, margin);
	gtk_widget_set_margin_end(widget, margin);
	gtk_widget_set_margin_top(widget, margin);
	gtk_widget_set_margin_bottom(widget, margin);
}

static void set_bold(GtkWidget *label, const gchar *text) {
	gchar *markup = g_markup_printf_escaped("<b>%s</b>", text);
	gtk_label_set_markup(GTK_LABEL(label), markup);
	g_free(markup);
}

/************************* slow operations *************************/

typedef enum { TASK_UPDATE_ALL, TASK_UPDATE_REPO, TASK_DESCRIBE, TASK_APPLY, TASK_STAGE, TASK_ACCEPT, TASK_GET_LIST } task_type;

typedef struct {
	task_type type;
	script_repo *repo;
	gchar *url, *branch;
	staged_repo *staged;
	GPtrArray *urls;	// for TASK_ACCEPT, approved repositories to add
	moved_scripts *moved;
	/* results */
	int retval;
	gchar *text;
	GError *error;
} manager_task;

static void start_task(manager_task *task, const gchar *message);
static void show_add_dialog(void);
static void show_trust_dialog(staged_repo *staged);

static void set_busy(const gchar *message) {
	busy = message != NULL;
	if (!window)
		return;
	gtk_spinner_set_spinning(GTK_SPINNER(spinner), busy);
	gtk_widget_set_visible(cancel_button, busy);
	gtk_label_set_text(GTK_LABEL(status_label), message ? message : "");
	gtk_widget_set_sensitive(add_button, !busy);
	gtk_widget_set_sensitive(update_button, !busy);
	gtk_widget_set_sensitive(repo_box, !busy);
}

static void show_error(const gchar *title, const gchar *message) {
	siril_log_error("%s: %s\n", title, message);
	siril_message_dialog(GTK_MESSAGE_ERROR, (char *) title, (char *) message);
}

static void free_task(manager_task *task) {
	g_free(task->url);
	g_free(task->branch);
	g_free(task->text);
	if (task->urls)
		g_ptr_array_unref(task->urls);
	g_clear_error(&task->error);
	g_free(task);
}

static gboolean end_task(gpointer p) {
	manager_task *task = p;
	set_busy(NULL);

	switch (task->type) {
		case TASK_STAGE:
			if (task->staged)
				show_trust_dialog(task->staged);
			break;
		case TASK_GET_LIST:
			show_add_dialog();
			break;
		case TASK_DESCRIBE:
			if (!task->text) {
				siril_message_dialog(GTK_MESSAGE_INFO, _("No update"), _("This repository is up to date."));
			} else if (siril_confirm_data_dialog(GTK_MESSAGE_QUESTION, _("Update this repository?"),
						_("These are the changes of its scripts since your version:"), task->text, _("Update"))) {
				manager_task *apply = g_new0(manager_task, 1);
				apply->type = TASK_APPLY;
				apply->repo = task->repo;
				start_task(apply, _("Updating…"));
			}
			break;
		default:
			break;
	}
	if (task->error)
		show_error(_("Script repositories"), task->error->message);
	free_task(task);
	script_manager_refresh();
	return G_SOURCE_REMOVE;
}

static void accept_approved(manager_task *task) {
	for (guint i = 0; i < task->urls->len && !task->error; i++) {
		const gchar *url = g_ptr_array_index(task->urls, i);
		script_repos_lock();
		const approved_repo *entry = script_trust_find_approved(script_trust_get_current(), url);
		gchar *branch = entry ? g_strdup(entry->branch) : NULL;
		script_repos_unlock();
		GError *error = NULL;
		staged_repo *staged = entry ? script_sync_stage(url, branch, &error) : NULL;
		if (staged)
			script_sync_accept(staged, &error);
		if (error)
			g_propagate_prefixed_error(&task->error, error, "%s: ", url);
		g_free(branch);
	}
}

static gpointer run_task(gpointer p) {
	manager_task *task = p;
	switch (task->type) {
		case TASK_UPDATE_ALL:
			task->retval = script_sync_all(TRUE);
			break;
		case TASK_UPDATE_REPO:
			task->retval = script_sync_repo(task->repo, TRUE);
			break;
		case TASK_DESCRIBE:
			task->text = script_sync_describe_update(task->repo);
			break;
		case TASK_APPLY:
			task->retval = script_sync_apply_update(task->repo, &task->error);
			break;
		case TASK_STAGE:
			// to know if it is blocked or approved
			if (script_trust_refresh(60))
				task->staged = script_sync_stage(task->url, task->branch, &task->error);
			else g_set_error(&task->error, G_IO_ERROR, G_IO_ERROR_FAILED, "%s",
					_("The list of the Siril team could not be obtained, try again later"));
			break;
		case TASK_ACCEPT:
			if (task->staged)
				script_sync_accept(task->staged, &task->error);
			else accept_approved(task);
			break;
		case TASK_GET_LIST:
			script_trust_refresh(3600);
			break;
	}
	if (task->type != TASK_STAGE && task->type != TASK_GET_LIST && task->type != TASK_DESCRIBE)
		refresh_script_menu_in_thread(GINT_TO_POINTER(0));
	g_idle_add(end_task, task);
	return NULL;
}

static void start_task(manager_task *task, const gchar *message) {
	if (busy) {
		free_task(task);
		return;
	}
	set_busy(message);
	g_thread_unref(g_thread_new("script_manager", run_task, task));
}

static void start_repo_task(task_type type, script_repo *repo, const gchar *message) {
	manager_task *task = g_new0(manager_task, 1);
	task->type = type;
	task->repo = repo;
	start_task(task, message);
}

static void on_update_clicked(GtkButton *button, gpointer user_data) {
	start_repo_task(TASK_UPDATE_ALL, NULL, _("Checking for updates…"));
}

static void on_cancel_clicked(GtkButton *button, gpointer user_data) {
	script_sync_cancel();
}

/************************* adding a repository *************************/

static GtkWidget *new_dialog(const gchar *title, GtkWidget **box) {
	GtkWidget *dialog = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(dialog), title);
	gtk_window_set_modal(GTK_WINDOW(dialog), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(dialog), GTK_WINDOW(window && gtk_widget_get_visible(window) ?
				window : lookup_widget("control_window")));
	gtk_window_set_default_size(GTK_WINDOW(dialog), 480, -1);
	gtk_widget_add_css_class(dialog, "script-manager");
	*box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
	set_margins(*box, 12);
	gtk_window_set_child(GTK_WINDOW(dialog), *box);
	return dialog;
}

static GtkWidget *append_buttons(GtkWidget *dialog, GtkWidget *box, const gchar *accept) {
	GtkWidget *buttons = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(buttons, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_mnemonic(_("_Cancel"));
	g_signal_connect_swapped(cancel, "clicked", G_CALLBACK(gtk_window_close), dialog);
	GtkWidget *ok = gtk_button_new_with_label(accept);
	gtk_widget_add_css_class(ok, "suggested-action");
	gtk_box_append(GTK_BOX(buttons), cancel);
	gtk_box_append(GTK_BOX(buttons), ok);
	gtk_box_append(GTK_BOX(box), buttons);
	return ok;
}

static void on_add_approved(GtkButton *button, gpointer user_data) {
	GtkWidget *dialog = user_data;
	GtkWidget *entry = g_object_get_data(G_OBJECT(dialog), "entry");
	GPtrArray *checks = g_object_get_data(G_OBJECT(dialog), "checks");
	manager_task *task = g_new0(manager_task, 1);
	GPtrArray *urls = g_ptr_array_new_with_free_func(g_free);
	for (guint i = 0; i < checks->len; i++) {
		GtkWidget *check = g_ptr_array_index(checks, i);
		if (siril_toggle_get_active(check))
			g_ptr_array_add(urls, g_strdup(g_object_get_data(G_OBJECT(check), "url")));
	}
	gchar *url = g_strstrip(g_strdup(gtk_editable_get_text(GTK_EDITABLE(entry))));
	if (*url) {
		script_repos_lock();
		const approved_repo *approved = script_trust_find_approved(script_trust_get_current(), url);
		const blocked_repo *blocked = script_trust_find_blocked(script_trust_get_current(), url);
		const gchar *error = blocked ? _("The Siril team has blocked this repository.") :
			!script_repo_url_is_allowed(url) ? _("The address must be like https://gitlab.com/name/repository") :
			script_repos_find_url(url) ? _("You already have this repository.") : NULL;
		if (approved && !error)
			g_ptr_array_add(urls, g_strdup(approved->url));
		gboolean unreviewed = !approved && !error;
		script_repos_unlock();
		if (error) {
			show_error(_("Add a repository"), error);
			g_ptr_array_unref(urls);
			g_free(url);
			free_task(task);
			return;
		}
		if (unreviewed && urls->len) {
			siril_message_dialog(GTK_MESSAGE_INFO, _("Add a repository"),
					_("Add the approved repositories first, then the other one."));
			g_ptr_array_unref(urls);
			g_free(url);
			free_task(task);
			return;
		}
		if (unreviewed) {
			task->type = TASK_STAGE;
			task->url = g_strdup(url);
		}
	}
	g_free(url);
	if (!task->url && !urls->len) {
		g_ptr_array_unref(urls);
		free_task(task);
		return;
	}
	if (urls->len) {
		task->type = TASK_ACCEPT;
		task->urls = urls;
	} else {
		g_ptr_array_unref(urls);
	}
	gtk_window_close(GTK_WINDOW(dialog));
	start_task(task, _("Downloading…"));
}

static void show_add_dialog(void) {
	GtkWidget *box;
	GtkWidget *dialog = new_dialog(_("Add a repository"), &box);
	GPtrArray *checks = g_ptr_array_new();
	g_object_set_data_full(G_OBJECT(dialog), "checks", checks, (GDestroyNotify) g_ptr_array_unref);

	GtkWidget *list = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	script_repos_lock();
	const script_trust_list *trust = script_trust_get_current();
	for (guint i = 0; trust && i < trust->approved->len; i++) {
		const approved_repo *entry = g_ptr_array_index(trust->approved, i);
		if (script_repos_find_url(entry->url) || script_trust_find_blocked(trust, entry->url))
			continue;
		GtkWidget *row = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
		GtkWidget *check = gtk_check_button_new_with_label(entry->name);
		g_object_set_data_full(G_OBJECT(check), "url", g_strdup(entry->url), g_free);
		g_ptr_array_add(checks, check);
		gchar *text = entry->summary ? g_strdup_printf("%s\n%s", entry->summary, entry->url) : g_strdup(entry->url);
		GtkWidget *summary = new_label(text, TRUE);
		g_free(text);
		gtk_widget_add_css_class(summary, "dim-label");
		gtk_widget_set_margin_start(summary, 26);
		gtk_box_append(GTK_BOX(row), check);
		gtk_box_append(GTK_BOX(row), summary);
		gtk_box_append(GTK_BOX(list), row);
	}
	script_repos_unlock();

	GtkWidget *label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(label), 0.f);
	set_bold(label, _("Authors approved by the Siril team"));
	gtk_box_append(GTK_BOX(box), label);
	if (checks->len) {
		GtkWidget *scroll = gtk_scrolled_window_new();
		gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(scroll), TRUE);
		gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(scroll), 320);
		gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
		gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), list);
		gtk_box_append(GTK_BOX(box), scroll);
	} else {
		g_object_ref_sink(list);
		g_object_unref(list);
		gtk_box_append(GTK_BOX(box), new_label(_("There are no others to add."), TRUE));
	}

	label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(label), 0.f);
	set_bold(label, _("Somewhere else"));
	gtk_box_append(GTK_BOX(box), label);
	GtkWidget *entry = gtk_entry_new();
	gtk_entry_set_placeholder_text(GTK_ENTRY(entry), "https://");
	gtk_widget_set_tooltip_text(entry, _("Address of a git repository of Siril scripts"));
	g_object_set_data(G_OBJECT(dialog), "entry", entry);
	gtk_box_append(GTK_BOX(box), entry);

	GtkWidget *ok = append_buttons(dialog, box, _("Add"));
	g_signal_connect(ok, "clicked", G_CALLBACK(on_add_approved), dialog);
	g_signal_connect_swapped(entry, "activate", G_CALLBACK(gtk_widget_activate), ok);
	gtk_window_present(GTK_WINDOW(dialog));
}

static void on_add_clicked(GtkButton *button, gpointer user_data) {
	if (!is_online()) {
		show_error(_("Add a repository"), _("Siril is in offline mode."));
		return;
	}
	start_repo_task(TASK_GET_LIST, NULL, _("Getting the list of approved repositories…"));
}

static void on_trust_accepted(GtkButton *button, gpointer user_data) {
	GtkWidget *dialog = user_data;
	manager_task *task = g_new0(manager_task, 1);
	task->type = TASK_ACCEPT;
	task->staged = g_object_steal_data(G_OBJECT(dialog), "staged");
	gtk_window_close(GTK_WINDOW(dialog));
	start_task(task, _("Adding the repository…"));
}

static void on_trust_toggled(GtkCheckButton *check, gpointer user_data) {
	gtk_widget_set_sensitive(GTK_WIDGET(user_data), gtk_check_button_get_active(check));
}

/* Last step to add a repository that has not been reviewed: it has been downloaded, but
 * nothing of it can be run yet */
static void show_trust_dialog(staged_repo *staged) {
	GtkWidget *box;
	GtkWidget *dialog = new_dialog(_("Unreviewed repository"), &box);
	g_object_set_data_full(G_OBJECT(dialog), "staged", staged, (GDestroyNotify) script_sync_discard);

	int nb[SCRIPT_CATEGORY_OTHER + 1] = { 0 }, total = 0;
	for (guint i = 0; i < staged->files->len; i++) {
		script_category category;
		gchar *folder = NULL;
		if (script_repo_classify(g_ptr_array_index(staged->files, i), FALSE, &category, &folder)) {
			nb[category]++;
			total++;
		}
		g_free(folder);
	}
	GtkWidget *title = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(title), 0.f);
	set_bold(title, staged->manifest->name);
	gtk_box_append(GTK_BOX(box), title);
	gtk_box_append(GTK_BOX(box), new_label(staged->url, TRUE));
	if (staged->manifest->description)
		gtk_box_append(GTK_BOX(box), new_label(staged->manifest->description, TRUE));

	GString *text = g_string_new(NULL);
	g_string_append_printf(text, ngettext("%d script", "%d scripts", total), total);
	for (int i = 0; i < SCRIPT_CATEGORY_OTHER; i++) {
		if (nb[i])
			g_string_append_printf(text, "%s %s: %d", text->str[text->len - 1] == ')' ? "," : " –", script_category_name(i), nb[i]);
	}
	gtk_box_append(GTK_BOX(box), new_label(text->str, TRUE));
	g_string_free(text, TRUE);

	GtkWidget *warning = new_label(_("The Siril team has not reviewed this author. Python scripts can read, change and "
				"delete any of your files. Add it only if you trust the author."), TRUE);
	gtk_widget_add_css_class(warning, "state-warning");
	gtk_box_append(GTK_BOX(box), warning);
	GtkWidget *check = gtk_check_button_new_with_label(_("I trust this author"));
	gtk_box_append(GTK_BOX(box), check);
	GtkWidget *ok = append_buttons(dialog, box, _("Add repository"));
	gtk_widget_set_sensitive(ok, FALSE);
	g_signal_connect(check, "toggled", G_CALLBACK(on_trust_toggled), ok);
	g_signal_connect(ok, "clicked", G_CALLBACK(on_trust_accepted), dialog);
	gtk_window_present(GTK_WINDOW(dialog));
}

/************************* details of a script *************************/

static void on_menu_toggled(GtkCheckButton *check, gpointer user_data) {
	if (filling || !shown_repo)
		return;
	script_repo_set_selected(shown_repo, shown_path, gtk_check_button_get_active(check));
	refresh_menu();
}

static void on_startup_toggled(GtkCheckButton *check, gpointer user_data) {
	if (!filling && shown_repo)
		script_repo_set_startup(shown_repo, shown_path, gtk_check_button_get_active(check));
}

static void open_revision(int revision) {
	if (!shown_repo)
		return;
	gchar *path = script_repo_script_path(shown_repo, shown_path);
	size_t length = 0;
	gchar *contents = get_script_content_string_from_file_revision(path, revision, &length, NULL, NULL);
	if (contents && length > 0) {
		new_script(contents, length, get_filename_ext(path));
		editor_set_script_source(path);
	} else {
		show_error(_("Error"), _("The script could not be read"));
	}
	g_free(contents);
	g_free(path);
}

static void on_source_clicked(GtkButton *button, gpointer user_data) {
	open_revision(0);
}

static void on_revision_changed(GtkSpinButton *spin, gpointer user_data) {
	gchar *path = g_object_get_data(G_OBJECT(spin), "path"), *message = NULL;
	size_t length = 0, message_length = 0;
	gchar *contents = get_script_content_string_from_file_revision(path, gtk_spin_button_get_value_as_int(spin),
			&length, &message, &message_length);
	// this is the message of the change that is undone
	gtk_label_set_text(GTK_LABEL(user_data), gtk_spin_button_get_value_as_int(spin) == 0 ? _("Current version") :
			message && message_length ? message : _("(No commit message found for this revision)"));
	g_free(contents);
	g_free(message);
}

static void on_revision_open(GtkButton *button, gpointer user_data) {
	GtkWidget *dialog = user_data;
	int revision = gtk_spin_button_get_value_as_int(g_object_get_data(G_OBJECT(dialog), "spin"));
	gtk_window_close(GTK_WINDOW(dialog));
	open_revision(revision);
}

static void on_revision_clicked(GtkButton *button, gpointer user_data) {
	if (!shown_repo)
		return;
	GtkWidget *box;
	GtkWidget *dialog = new_dialog(_("Select Revision"), &box);
	gtk_box_append(GTK_BOX(box), new_label(_("If you have a problem with a script update, you can go back to earlier "
				"revisions. This only opens the previous version in the script editor: save it in one of your script "
				"folders to use it until the script is fixed."), TRUE));
	GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	GtkWidget *spin = gtk_spin_button_new_with_range(0, 999, 1);
	gtk_box_append(GTK_BOX(row), new_label(_("Revisions to go back:"), FALSE));
	gtk_box_append(GTK_BOX(row), spin);
	gtk_box_append(GTK_BOX(box), row);
	GtkWidget *message = new_label("", TRUE);
	gtk_label_set_yalign(GTK_LABEL(message), 0.f);
	GtkWidget *scroll = gtk_scrolled_window_new();
	gtk_scrolled_window_set_min_content_height(GTK_SCROLLED_WINDOW(scroll), 120);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), message);
	gtk_box_append(GTK_BOX(box), scroll);
	g_object_set_data_full(G_OBJECT(spin), "path", script_repo_script_path(shown_repo, shown_path), g_free);
	g_object_set_data(G_OBJECT(dialog), "spin", spin);
	g_signal_connect(spin, "value-changed", G_CALLBACK(on_revision_changed), message);
	on_revision_changed(GTK_SPIN_BUTTON(spin), message);
	GtkWidget *ok = append_buttons(dialog, box, _("Open in the editor"));
	g_signal_connect(ok, "clicked", G_CALLBACK(on_revision_open), dialog);
	gtk_window_present(GTK_WINDOW(dialog));
}

static void show_details(script_repo *repo, const gchar *path) {
	gchar *new_path = g_strdup(path);	// it can be shown_path
	g_free(shown_path);
	shown_path = new_path;
	shown_repo = repo;

	script_repos_lock();
	const repo_script *script = repo ? script_repo_get_script(repo, shown_path) : NULL;
	gtk_widget_set_visible(details_box, script != NULL);
	if (!script) {
		shown_repo = NULL;
		script_repos_unlock();
		return;
	}
	script_repo_state state = script_repo_get_state(repo);
	set_bold(script_title, script->name);
	gchar *name = script_repo_display_name(repo);
	GString *info = g_string_new(NULL);
	g_string_append_printf(info, "%s – %s\n%s", name, state_name(state), script->python ? _("Python script") : _("Siril Script File"));
	if (script->version)
		g_string_append_printf(info, ", %s", script->version);
	g_string_append_printf(info, "\n%s:%s", repo->id, script->path);
	if (!script->compatible && script->requirement)
		g_string_append_printf(info, _("\n\nNot compatible with this version of Siril: %s"), script->requirement);
	if (state == SCRIPT_REPO_BLOCKED)
		g_string_append_printf(info, "\n\n%s", _("The Siril team has blocked this repository: its scripts cannot be run."));
	gtk_label_set_text(GTK_LABEL(script_info_label), info->str);
	gtk_label_set_text(GTK_LABEL(script_summary), script->summary ? script->summary : "");
	gtk_widget_set_visible(script_summary, script->summary != NULL);
	g_string_free(info, TRUE);
	g_free(name);

	gboolean core = script->category == SCRIPT_CATEGORY_CORE;
	filling = TRUE;
	gtk_check_button_set_active(GTK_CHECK_BUTTON(menu_check), core || g_hash_table_contains(repo->selected, script->path));
	gtk_widget_set_sensitive(menu_check, !core && state != SCRIPT_REPO_BLOCKED);
	gtk_widget_set_visible(startup_check, script->startup_capable);
	gtk_widget_set_sensitive(startup_check, state != SCRIPT_REPO_BLOCKED);
	gtk_check_button_set_active(GTK_CHECK_BUTTON(startup_check), g_hash_table_contains(repo->startup, script->path));
	filling = FALSE;
	script_repos_unlock();
}

/************************* list of scripts *************************/

static void on_row_toggled(GtkCheckButton *check, gpointer user_data) {
	GtkWidget *row = user_data;
	script_repo *repo = g_object_get_data(G_OBJECT(row), "repo");
	const gchar *path = g_object_get_data(G_OBJECT(row), "path");
	script_repo_set_selected(repo, path, gtk_check_button_get_active(check));
	refresh_menu();
}

static void on_script_selected(GtkListBox *list, GtkListBoxRow *row, gpointer user_data) {
	if (!filling)
		show_details(row ? g_object_get_data(G_OBJECT(row), "repo") : NULL, row ? g_object_get_data(G_OBJECT(row), "path") : NULL);
}

static void on_script_activated(GtkListBox *list, GtkListBoxRow *row, gpointer user_data) {
	on_script_selected(list, row, NULL);
	open_revision(0);
}

static gboolean contains_text(const gchar *text, const gchar *needle) {
	if (!text)
		return FALSE;
	gchar *folded = g_utf8_casefold(text, -1);
	gboolean found = strstr(folded, needle) != NULL;
	g_free(folded);
	return found;
}

static GtkWidget *new_script_row(script_repo *repo, const repo_script *script, const gchar *repo_name, gboolean runnable) {
	GtkWidget *row = gtk_list_box_row_new();
	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
	set_margins(box, 4);
	gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(row), box);
	g_object_set_data(G_OBJECT(row), "repo", repo);
	g_object_set_data_full(G_OBJECT(row), "path", g_strdup(script->path), g_free);
	g_object_set_data(G_OBJECT(row), "category", GINT_TO_POINTER(script->category));

	gboolean core = script->category == SCRIPT_CATEGORY_CORE;
	GtkWidget *check = gtk_check_button_new();
	gtk_widget_set_tooltip_text(check, core ? _("Core scripts are always in the menu") : _("Show in the Scripts menu"));
	gtk_check_button_set_active(GTK_CHECK_BUTTON(check), core || g_hash_table_contains(repo->selected, script->path));
	gtk_widget_set_sensitive(check, !core && runnable);
	g_signal_connect(check, "toggled", G_CALLBACK(on_row_toggled), row);
	gtk_box_append(GTK_BOX(box), check);

	GtkWidget *texts = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
	gtk_widget_set_hexpand(texts, TRUE);
	gtk_box_append(GTK_BOX(texts), new_label(script->name, FALSE));
	gchar *second = !script->compatible && script->requirement ? g_strdup(script->requirement) :
		script->folder && !script->summary ? g_strdup(script->folder) : g_strdup(script->summary);
	if (second) {
		GtkWidget *label = new_label(second, FALSE);
		gtk_widget_add_css_class(label, script->compatible ? "dim-label" : "state-warning");
		gtk_box_append(GTK_BOX(texts), label);
		g_free(second);
	}
	gtk_box_append(GTK_BOX(box), texts);
	if (current_view != VIEW_REPO) {
		GtkWidget *label = new_label(repo_name, FALSE);
		gtk_widget_add_css_class(label, "dim-label");
		gtk_box_append(GTK_BOX(box), label);
	}
	if (script->version)
		gtk_box_append(GTK_BOX(box), new_label(script->version, FALSE));
	if (!script->compatible || !runnable)
		gtk_widget_add_css_class(texts, "dim-label");
	return row;
}

static void update_header(GtkListBoxRow *row, GtkListBoxRow *before, gpointer user_data) {
	int category = GPOINTER_TO_INT(g_object_get_data(G_OBJECT(row), "category"));
	if (before && GPOINTER_TO_INT(g_object_get_data(G_OBJECT(before), "category")) == category) {
		gtk_list_box_row_set_header(row, NULL);
		return;
	}
	GtkWidget *label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(label), 0.f);
	set_margins(label, 6);
	set_bold(label, script_category_name((script_category) category));
	gtk_list_box_row_set_header(row, label);
}

static void fill_repo_box(void) {
	gboolean shown = current_view == VIEW_REPO && current_repo;
	gtk_widget_set_visible(repo_box, shown);
	if (!shown)
		return;
	script_repos_lock();
	script_repo *repo = current_repo;
	script_repo_state state = script_repo_get_state(repo);
	gchar *name = script_repo_display_name(repo);
	set_bold(repo_title, name);
	GString *info = g_string_new(NULL);
	g_string_append_printf(info, "%s – %s\n", state_name(state), repo->url);
	if (repo->manifest && repo->manifest->description)
		g_string_append_printf(info, "%s\n", repo->manifest->description);
	if (repo->last_check) {
		GDateTime *date = g_date_time_new_from_unix_local(repo->last_check);
		gchar *text = g_date_time_format(date, "%x %H:%M");
		g_string_append_printf(info, _("Last checked: %s"), text);
		g_free(text);
		g_date_time_unref(date);
	} else {
		g_string_append(info, _("Never checked for updates"));
	}
	if (repo->error)
		g_string_append_printf(info, _("\nThe last check failed: %s"), repo->error);
	if (state == SCRIPT_REPO_BLOCKED) {
		const blocked_repo *block = script_trust_find_blocked(script_trust_get_current(), repo->url);
		g_string_append_printf(info, "\n%s", block && block->reason ? block->reason : "");
		if (block && block->info)
			g_string_append_printf(info, "\n%s", block->info);
	}
	gtk_label_set_text(GTK_LABEL(repo_info), info->str);
	g_string_free(info, TRUE);
	g_free(name);

	gboolean can_update = state != SCRIPT_REPO_BLOCKED && state != SCRIPT_REPO_WITHDRAWN;
	gtk_button_set_label(GTK_BUTTON(repo_apply_button), repo->update_available ? _("Review update…") : _("Check for updates"));
	gtk_widget_set_visible(repo_apply_button, can_update);
	gtk_widget_set_visible(repo_keep_button, state == SCRIPT_REPO_WITHDRAWN);
	gtk_widget_set_visible(repo_remove_button, !repo->official);
	gtk_widget_set_visible(repo_auto_check, can_update);
	gtk_widget_set_sensitive(repo_auto_check, com.pref.auto_script_update);
	filling = TRUE;
	gtk_check_button_set_active(GTK_CHECK_BUTTON(repo_auto_check), script_repo_updates_automatically(repo));
	filling = FALSE;
	script_repos_unlock();
}

/* The list is built again at each change: it has a few hundred rows at most */
static void fill_scripts(void) {
	gchar *needle = g_utf8_casefold(gtk_editable_get_text(GTK_EDITABLE(search_entry)), -1);
	int category = (int) gtk_drop_down_get_selected(GTK_DROP_DOWN(category_dropdown)) - 1;
	GtkListBoxRow *to_select = NULL;
	filling = TRUE;
	GtkWidget *child;
	while ((child = gtk_widget_get_first_child(script_list)))
		gtk_list_box_remove(GTK_LIST_BOX(script_list), child);

	int nb = 0;
	script_repos_lock();
	GPtrArray *repos = script_repos_get_all();
	// the headings need the scripts of each category to be together
	for (int c = SCRIPT_CATEGORY_CORE; c <= SCRIPT_CATEGORY_OTHER; c++) {
		if (category >= 0 && category != c)
			continue;
		for (guint i = 0; i < repos->len; i++) {
			script_repo *repo = g_ptr_array_index(repos, i);
			if ((current_view == VIEW_REPO && repo != current_repo) || (current_view == VIEW_UPDATES && !repo->update_available))
				continue;
			gchar *repo_name = script_repo_display_name(repo);
			gboolean runnable = script_repo_state_can_run(script_repo_get_state(repo));
			for (guint j = 0; j < repo->scripts->len; j++) {
				const repo_script *script = g_ptr_array_index(repo->scripts, j);
				if ((int) script->category != c || !script_repo_is_listed(repo, script) ||
						(current_view == VIEW_MENU && !script_repo_in_menu(repo, script)))
					continue;
				if (!contains_text(script->name, needle) && !contains_text(script->summary, needle) &&
						!contains_text(script->path, needle) && !contains_text(repo_name, needle))
					continue;
				GtkWidget *row = new_script_row(repo, script, repo_name, runnable);
				gtk_list_box_append(GTK_LIST_BOX(script_list), row);
				if (repo == shown_repo && !g_strcmp0(script->path, shown_path))
					to_select = GTK_LIST_BOX_ROW(row);
				nb++;
			}
			g_free(repo_name);
		}
	}
	script_repos_unlock();
	g_free(needle);
	gtk_label_set_text(GTK_LABEL(empty_label), com.pref.use_scripts_repository ? _("No scripts to show") :
			_("The online script repositories are disabled in the preferences."));
	gtk_widget_set_visible(empty_label, nb == 0 || !com.pref.use_scripts_repository);
	gtk_list_box_select_row(GTK_LIST_BOX(script_list), to_select);
	filling = FALSE;
	show_details(to_select ? shown_repo : NULL, to_select ? shown_path : NULL);
}

static void on_filter_changed(void) {
	if (!filling)
		fill_scripts();
}

/************************* list of repositories *************************/

static GtkWidget *new_sidebar_row(const gchar *text, int count, manager_view view, script_repo *repo) {
	GtkWidget *row = gtk_list_box_row_new();
	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
	set_margins(box, 6);
	GtkWidget *label = new_label(text, FALSE);
	gtk_widget_set_hexpand(label, TRUE);
	gtk_widget_set_tooltip_text(label, text);
	gtk_box_append(GTK_BOX(box), label);
	if (repo) {
		gtk_box_append(GTK_BOX(box), new_state_label(script_repo_get_state(repo)));
	} else {
		gchar *number = g_strdup_printf("%d", count);
		gtk_box_append(GTK_BOX(box), new_label(number, FALSE));
		g_free(number);
	}
	gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(row), box);
	g_object_set_data(G_OBJECT(row), "view", GINT_TO_POINTER(view));
	g_object_set_data(G_OBJECT(row), "repo", repo);
	gtk_list_box_append(GTK_LIST_BOX(sidebar), row);
	if (view == current_view && repo == current_repo)
		gtk_list_box_select_row(GTK_LIST_BOX(sidebar), GTK_LIST_BOX_ROW(row));
	return row;
}

static void fill_sidebar(void) {
	filling = TRUE;
	GtkWidget *child;
	while ((child = gtk_widget_get_first_child(sidebar)))
		gtk_list_box_remove(GTK_LIST_BOX(sidebar), child);

	int all = 0, menu = 0, updates = 0;
	gboolean found = FALSE;
	script_repos_lock();
	GPtrArray *repos = script_repos_get_all();
	for (guint i = 0; i < repos->len; i++) {
		const script_repo *repo = g_ptr_array_index(repos, i);
		found |= repo == current_repo;
		updates += repo->update_available;
		for (guint j = 0; j < repo->scripts->len; j++) {
			const repo_script *script = g_ptr_array_index(repo->scripts, j);
			all += script_repo_is_listed(repo, script);
			menu += script_repo_in_menu(repo, script);
		}
	}
	if (current_view == VIEW_REPO && !found) {	// it was removed
		current_view = VIEW_ALL;
		current_repo = NULL;
	}
	new_sidebar_row(_("All scripts"), all, VIEW_ALL, NULL);
	new_sidebar_row(_("In the menu"), menu, VIEW_MENU, NULL);
	new_sidebar_row(_("Repositories to update"), updates, VIEW_UPDATES, NULL);
	for (guint i = 0; i < repos->len; i++) {
		script_repo *repo = g_ptr_array_index(repos, i);
		gchar *name = script_repo_display_name(repo);
		new_sidebar_row(name, 0, VIEW_REPO, repo);
		g_free(name);
	}
	script_repos_unlock();
	filling = FALSE;
}

static void update_sidebar_header(GtkListBoxRow *row, GtkListBoxRow *before, gpointer user_data) {
	gboolean first_repo = g_object_get_data(G_OBJECT(row), "repo") && before && !g_object_get_data(G_OBJECT(before), "repo");
	if (!first_repo) {
		gtk_list_box_row_set_header(row, NULL);
		return;
	}
	GtkWidget *label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(label), 0.f);
	set_margins(label, 6);
	set_bold(label, _("Repositories"));
	gtk_list_box_row_set_header(row, label);
}

static void on_view_selected(GtkListBox *list, GtkListBoxRow *row, gpointer user_data) {
	if (filling || !row)
		return;
	current_view = (manager_view) GPOINTER_TO_INT(g_object_get_data(G_OBJECT(row), "view"));
	current_repo = g_object_get_data(G_OBJECT(row), "repo");
	fill_repo_box();
	fill_scripts();
}

/* Updates the window after any change. To be called in the GTK thread */
void script_manager_refresh(void) {
	if (!window || !gtk_widget_get_visible(window))
		return;
	GtkAdjustment *adjustment = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(
				gtk_widget_get_ancestor(script_list, GTK_TYPE_SCROLLED_WINDOW)));
	double position = gtk_adjustment_get_value(adjustment);
	fill_sidebar();
	fill_repo_box();
	fill_scripts();
	gtk_adjustment_set_value(adjustment, position);
}

static void on_repo_update_clicked(GtkButton *button, gpointer user_data) {
	if (!current_repo)
		return;
	if (current_repo->update_available)
		start_repo_task(TASK_DESCRIBE, current_repo, _("Looking at the changes…"));
	else start_repo_task(TASK_UPDATE_REPO, current_repo, _("Checking for updates…"));
}

static void on_repo_keep_clicked(GtkButton *button, gpointer user_data) {
	if (current_repo && siril_confirm_dialog(_("Keep this repository?"),
				_("It will be treated as a repository that the Siril team has not reviewed. You will be able to update it."),
				_("Keep"))) {
		script_repo_keep_withdrawn(current_repo);
		script_manager_refresh();
		refresh_menu();
	}
}

static void on_repo_remove_clicked(GtkButton *button, gpointer user_data) {
	if (!current_repo)
		return;
	gchar *name = script_repo_display_name(current_repo);
	gchar *message = g_strdup_printf(_("%s and its scripts will be removed from Siril, and its files deleted from this computer. "
				"Copies that you saved in your own folders are not affected."), name);
	if (siril_confirm_dialog(_("Remove this repository?"), message, _("Remove"))) {
		GError *error = NULL;
		if (!script_sync_remove(current_repo, TRUE, &error) && error)
			show_error(_("Remove this repository?"), error->message);
		g_clear_error(&error);
		script_manager_refresh();
		refresh_menu();
	}
	g_free(message);
	g_free(name);
}

static void on_repo_auto_toggled(GtkCheckButton *check, gpointer user_data) {
	if (!filling && current_repo)
		script_repo_set_updates(current_repo, gtk_check_button_get_active(check) ? REPO_UPDATE_AUTO : REPO_UPDATE_MANUAL);
}

/************************* window *************************/

static GtkWidget *new_list(GCallback on_selected, GtkListBoxUpdateHeaderFunc header, GtkWidget **scroll) {
	GtkWidget *list = gtk_list_box_new();
	gtk_list_box_set_header_func(GTK_LIST_BOX(list), header, NULL, NULL);
	gtk_list_box_set_activate_on_single_click(GTK_LIST_BOX(list), FALSE);
	g_signal_connect(list, "row-selected", on_selected, NULL);
	*scroll = gtk_scrolled_window_new();
	gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(*scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(*scroll), list);
	gtk_widget_set_vexpand(*scroll, TRUE);
	return list;
}

static GtkWidget *new_button(const gchar *label, GCallback on_clicked, GtkWidget *box) {
	GtkWidget *button = gtk_button_new_with_label(label);
	g_signal_connect(button, "clicked", on_clicked, NULL);
	gtk_box_append(GTK_BOX(box), button);
	return button;
}

static void on_window_shown(GtkWidget *widget, gpointer user_data) {
	script_manager_refresh();
	set_busy(busy ? _("Working…") : NULL);
}

static void build_window(void) {
	window = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(window), _("Script Manager"));
	gtk_window_set_default_size(GTK_WINDOW(window), 1000, 640);
	gtk_widget_add_css_class(window, "script-manager");
	gtk_window_set_transient_for(GTK_WINDOW(window), GTK_WINDOW(lookup_widget("control_window")));
	gtk_window_set_hide_on_close(GTK_WINDOW(window), TRUE);
	g_signal_connect(window, "close-request", G_CALLBACK(siril_widget_hide_on_delete), NULL);
	g_signal_connect_after(window, "show", G_CALLBACK(on_window_shown), NULL);

	GtkWidget *main_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	set_margins(main_box, 8);
	gtk_window_set_child(GTK_WINDOW(window), main_box);

	GtkWidget *bar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	add_button = new_button(_("Add repository…"), G_CALLBACK(on_add_clicked), bar);
	update_button = new_button(_("Check for updates"), G_CALLBACK(on_update_clicked), bar);
	spinner = gtk_spinner_new();
	gtk_box_append(GTK_BOX(bar), spinner);
	status_label = new_label("", FALSE);
	gtk_box_append(GTK_BOX(bar), status_label);
	cancel_button = new_button(_("Cancel"), G_CALLBACK(on_cancel_clicked), bar);
	gtk_box_append(GTK_BOX(main_box), bar);

	GtkWidget *paned = gtk_paned_new(GTK_ORIENTATION_HORIZONTAL);
	gtk_widget_set_vexpand(paned, TRUE);
	gtk_paned_set_position(GTK_PANED(paned), 250);
	gtk_paned_set_shrink_start_child(GTK_PANED(paned), FALSE);
	gtk_paned_set_shrink_end_child(GTK_PANED(paned), FALSE);
	gtk_box_append(GTK_BOX(main_box), paned);

	GtkWidget *scroll;
	sidebar = new_list(G_CALLBACK(on_view_selected), update_sidebar_header, &scroll);
	gtk_widget_set_size_request(scroll, 200, -1);
	gtk_paned_set_start_child(GTK_PANED(paned), scroll);

	GtkWidget *right = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
	gtk_widget_set_margin_start(right, 8);
	gtk_paned_set_end_child(GTK_PANED(paned), right);
	GtkWidget *center = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	gtk_widget_set_hexpand(center, TRUE);
	gtk_box_append(GTK_BOX(right), center);

	repo_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
	repo_title = new_label("", FALSE);
	repo_info = new_label("", TRUE);
	gtk_label_set_selectable(GTK_LABEL(repo_info), TRUE);
	gtk_box_append(GTK_BOX(repo_box), repo_title);
	gtk_box_append(GTK_BOX(repo_box), repo_info);
	repo_auto_check = gtk_check_button_new_with_label(_("Update automatically"));
	g_signal_connect(repo_auto_check, "toggled", G_CALLBACK(on_repo_auto_toggled), NULL);
	gtk_box_append(GTK_BOX(repo_box), repo_auto_check);
	GtkWidget *buttons = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	repo_apply_button = new_button(_("Check for updates"), G_CALLBACK(on_repo_update_clicked), buttons);
	repo_keep_button = new_button(_("Keep as unreviewed…"), G_CALLBACK(on_repo_keep_clicked), buttons);
	repo_remove_button = new_button(_("Remove…"), G_CALLBACK(on_repo_remove_clicked), buttons);
	gtk_box_append(GTK_BOX(repo_box), buttons);
	gtk_box_append(GTK_BOX(center), repo_box);

	GtkWidget *filters = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	search_entry = gtk_search_entry_new();
	gtk_search_entry_set_placeholder_text(GTK_SEARCH_ENTRY(search_entry), _("Search name, author, description"));
	gtk_widget_set_hexpand(search_entry, TRUE);
	g_signal_connect(search_entry, "search-changed", G_CALLBACK(on_filter_changed), NULL);
	gtk_box_append(GTK_BOX(filters), search_entry);
	const char *categories[] = { _("All categories"), script_category_name(SCRIPT_CATEGORY_CORE),
		script_category_name(SCRIPT_CATEGORY_PREPROCESSING), script_category_name(SCRIPT_CATEGORY_PROCESSING),
		script_category_name(SCRIPT_CATEGORY_UTILITY), script_category_name(SCRIPT_CATEGORY_OTHER), NULL };
	category_dropdown = gtk_drop_down_new_from_strings(categories);
	g_signal_connect(category_dropdown, "notify::selected", G_CALLBACK(on_filter_changed), NULL);
	gtk_box_append(GTK_BOX(filters), category_dropdown);
	gtk_box_append(GTK_BOX(center), filters);

	empty_label = new_label("", TRUE);
	gtk_box_append(GTK_BOX(center), empty_label);
	script_list = new_list(G_CALLBACK(on_script_selected), update_header, &scroll);
	g_signal_connect(script_list, "row-activated", G_CALLBACK(on_script_activated), NULL);
	gtk_box_append(GTK_BOX(center), scroll);

	GtkWidget *details = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
	gtk_widget_set_size_request(details, 260, -1);
	details_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_box_append(GTK_BOX(details), details_box);
	script_title = new_label("", TRUE);
	gtk_box_append(GTK_BOX(details_box), script_title);
	script_info_label = new_label("", TRUE);
	gtk_label_set_selectable(GTK_LABEL(script_info_label), TRUE);
	gtk_label_set_max_width_chars(GTK_LABEL(script_info_label), 34);
	gtk_box_append(GTK_BOX(details_box), script_info_label);
	script_summary = new_label("", TRUE);
	gtk_label_set_max_width_chars(GTK_LABEL(script_summary), 34);
	gtk_box_append(GTK_BOX(details_box), script_summary);
	menu_check = gtk_check_button_new_with_label(_("Show in the Scripts menu"));
	g_signal_connect(menu_check, "toggled", G_CALLBACK(on_menu_toggled), NULL);
	gtk_box_append(GTK_BOX(details_box), menu_check);
	startup_check = gtk_check_button_new_with_label(_("Run when Siril starts"));
	g_signal_connect(startup_check, "toggled", G_CALLBACK(on_startup_toggled), NULL);
	gtk_box_append(GTK_BOX(details_box), startup_check);
	source_button = new_button(_("View source"), G_CALLBACK(on_source_clicked), details_box);
	revision_button = new_button(_("Earlier versions…"), G_CALLBACK(on_revision_clicked), details_box);
	gtk_box_append(GTK_BOX(right), details);
	gtk_widget_set_visible(details_box, FALSE);
}

GtkWidget *get_script_manager() {
	if (!window)
		build_window();
	return window;
}

/************************* startup *************************/

static gboolean show_moved_idle(gpointer p) {
	GPtrArray *all = p;
	for (guint i = 0; i < all->len; i++) {
		const moved_scripts *moved = g_ptr_array_index(all, i);
		GString *message = g_string_new(NULL);
		if (moved->url)
			g_string_append_printf(message, _("These scripts that you use are now in the repository of %s, approved by the Siril team:"), moved->name);
		else g_string_append(message, _("These scripts that you use have been deleted from their repository:"));
		g_string_append_c(message, '\n');
		for (guint j = 0; j < moved->scripts->len; j++)
			g_string_append_printf(message, "\n%s", (const gchar *) g_ptr_array_index(moved->scripts, j));
		if (!moved->url) {
			siril_message_dialog(GTK_MESSAGE_INFO, _("Some of your scripts have been deleted"), message->str);
			script_sync_accept_moved(moved);
		} else if (siril_confirm_dialog(_("Some of your scripts have moved"), message->str, _("Add and keep my menu"))) {
			manager_task *task = g_new0(manager_task, 1);
			task->type = TASK_ACCEPT;
			task->urls = g_ptr_array_new_with_free_func(g_free);
			g_ptr_array_add(task->urls, g_strdup(moved->url));
			start_task(task, _("Downloading…"));
		}
		g_string_free(message, TRUE);
	}
	g_ptr_array_unref(all);
	return G_SOURCE_REMOVE;
}

/* Thread started with Siril, or when the repositories are enabled */
gpointer start_script_repositories(gpointer user_data) {
	script_sync_startup();
	if (com.pref.use_scripts_repository && is_online()) {
		GPtrArray *moved = script_sync_find_moved();
		refresh_script_menu_in_thread(GINT_TO_POINTER(0));
		if (moved->len)
			g_idle_add(show_moved_idle, moved);
		else g_ptr_array_unref(moved);
	}
	return NULL;
}

#endif
