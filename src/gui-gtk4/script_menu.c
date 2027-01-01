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

#ifdef _WIN32
#include <windows.h>
#include "core/OS_utils.h"
/* Constant available since Shell32.dll 4.72 */
#ifndef CSIDL_APPDATA
#define CSIDL_APPDATA 0x001a
#endif
#endif
#include <string.h>

#include "algos/sorting.h"
#include "core/command_line_processor.h"
#include "core/initfile.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/python_gui.h"
#include "gui-gtk4/script_manager.h"
#include "gui-gtk4/script_menu.h"
#include "gui-gtk4/utils.h"
#include "io/script_repos.h"
#include "io/siril_git.h"
#include "io/siril_pythonmodule.h"

#define CONFIRM_RUN_SCRIPTS _("You are about to use scripts. Note that scripts execute code with your current user privileges. While Siril Script Files can only execute Siril commands and a very small number of specific external programs, Python scripts are considerably more powerful and execute code not written by the Siril team. Ensure you obtain scripts from a reputable source.")

void on_get_scripts_clicked(gpointer user_data);
static GtkWidget *menuscript = NULL;
static GtkTextView *script_path_textview = NULL;
static GtkWidget *script_tab_conversion = NULL;
static GtkWidget *script_tab_sequence = NULL;
static GtkWidget *script_tab_calibration = NULL;
static GtkWidget *script_tab_registration = NULL;
static GtkWidget *script_tab_plot = NULL;
static GtkWidget *script_tab_stacking = NULL;
static GtkWidget *script_command_entry = NULL;
static GtkWidget *script_notebook1 = NULL;
static GtkWidget *script_headerbar = NULL;
static GtkWidget *script_toolbarbox = NULL;
static GtkStack *script_stack_pref = NULL;
static GtkWidget *script_scripts_page = NULL;

typedef struct {
	gchar *display_name;
	gchar *full_path;
} ScriptEntry;

static GSList *script_search_entries = NULL;
static GtkWidget *script_search_entry_widget = NULL;
static GtkWidget *script_search_listbox = NULL;
static GtkWidget *script_search_scroll = NULL;

static void script_dispatch(const gchar *user_data);
static void open_script_in_editor(const gchar *path);

static void free_script_entry(gpointer data) {
	ScriptEntry *e = data;
	if (!e) return;
	g_free(e->display_name);
	g_free(e->full_path);
	g_free(e);
}

static void add_to_script_search_list(const gchar *display_name, const gchar *full_path) {
	ScriptEntry *e = g_new(ScriptEntry, 1);
	e->display_name = g_strdup(display_name);
	e->full_path = g_strdup(full_path);
	script_search_entries = g_slist_prepend(script_search_entries, e);
}

static void on_script_search_row_activated(GtkListBox *box, GtkListBoxRow *row,
                                            gpointer user_data) {
	(void)user_data;
	if (!row) return;
	const gchar *path = g_object_get_data(G_OBJECT(row), "script-path");
	if (!path) return;
	GtkWidget *popover = gtk_widget_get_ancestor(GTK_WIDGET(box), GTK_TYPE_POPOVER);
	if (popover)
		gtk_popover_popdown(GTK_POPOVER(popover));
	script_dispatch(path);
}

static void on_script_search_row_secondary(GtkGestureClick *gesture, gint n_press,
                                            gdouble x, gdouble y, gpointer user_data) {
	(void)n_press; (void)x; (void)y;
	GtkWidget *row = GTK_WIDGET(user_data);
	const gchar *path = g_object_get_data(G_OBJECT(row), "script-path");
	if (!path || !*path) return;
	GtkWidget *popover = gtk_widget_get_ancestor(row, GTK_TYPE_POPOVER);
	if (popover)
		gtk_popover_popdown(GTK_POPOVER(popover));
	open_script_in_editor(path);
	gtk_gesture_set_state(GTK_GESTURE(gesture), GTK_EVENT_SEQUENCE_CLAIMED);
}

static void on_script_search_changed(GtkSearchEntry *entry, gpointer user_data) {
	(void)user_data;
	if (!script_search_listbox || !script_search_scroll)
		return;

	const gchar *text = gtk_editable_get_text(GTK_EDITABLE(entry));

	GtkWidget *child;
	while ((child = gtk_widget_get_first_child(script_search_listbox)) != NULL)
		gtk_list_box_remove(GTK_LIST_BOX(script_search_listbox), child);

	if (!text || !*text) {
		gtk_widget_set_visible(script_search_scroll, FALSE);
		return;
	}
	/* typed from a submenu: the entry lives on the main page */
	if (!gtk_widget_get_mapped(GTK_WIDGET(entry))) {
		GtkWidget *popover = gtk_widget_get_ancestor(GTK_WIDGET(entry), GTK_TYPE_POPOVER_MENU);
		if (popover)
			g_object_set(popover, "visible-submenu", "main", NULL);
	}

	gchar *needle = g_utf8_casefold(text, -1);
	gint count = 0;

	for (GSList *l = script_search_entries; l; l = l->next) {
		ScriptEntry *e = l->data;
		if (!e) continue;
		gchar *haystack = g_utf8_casefold(e->display_name, -1);
		if (g_strstr_len(haystack, -1, needle)) {
			GtkWidget *label = gtk_label_new(e->display_name);
			gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
			gtk_widget_set_margin_start(label, 6);
			gtk_widget_set_margin_end(label, 6);
			gtk_widget_set_margin_top(label, 3);
			gtk_widget_set_margin_bottom(label, 3);
			GtkWidget *lrow = gtk_list_box_row_new();
			gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(lrow), label);
			gtk_widget_set_tooltip_text(lrow, e->full_path);
			g_object_set_data_full(G_OBJECT(lrow), "script-path", g_strdup(e->full_path), g_free);
			GtkGesture *click = gtk_gesture_click_new();
			gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(click), GDK_BUTTON_SECONDARY);
			g_signal_connect(click, "pressed", G_CALLBACK(on_script_search_row_secondary), lrow);
			gtk_widget_add_controller(lrow, GTK_EVENT_CONTROLLER(click));
			gtk_list_box_append(GTK_LIST_BOX(script_search_listbox), lrow);
			count++;
		}
		g_free(haystack);
	}

	g_free(needle);
	gtk_widget_set_visible(script_search_scroll, count > 0);
}

/* keep the last query, selected so that typing replaces it */
static void on_script_popover_show(GtkEditable *entry) {
	gtk_editable_select_region(entry, 0, -1);
}

static GtkWidget *create_script_search_widget(void) {
	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
	gtk_widget_set_margin_start(box, 6);
	gtk_widget_set_margin_end(box, 6);
	gtk_widget_set_margin_top(box, 4);
	gtk_widget_set_margin_bottom(box, 6);

	script_search_entry_widget = gtk_search_entry_new();
	gtk_search_entry_set_placeholder_text(GTK_SEARCH_ENTRY(script_search_entry_widget),  _("Search scripts\xe2\x80\xa6"));
	gtk_box_append(GTK_BOX(box), script_search_entry_widget);

	script_search_listbox = gtk_list_box_new();
	gtk_list_box_set_selection_mode(GTK_LIST_BOX(script_search_listbox),  GTK_SELECTION_NONE);
	g_signal_connect(script_search_listbox, "row-activated",     G_CALLBACK(on_script_search_row_activated), NULL);

	script_search_scroll = gtk_scrolled_window_new();
	gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(script_search_scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
	gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(script_search_scroll), 250);
	gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(script_search_scroll), TRUE);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(script_search_scroll), script_search_listbox);
	gtk_widget_set_visible(script_search_scroll, FALSE);
	gtk_box_append(GTK_BOX(box), script_search_scroll);

	g_signal_connect(script_search_entry_widget, "search-changed", G_CALLBACK(on_script_search_changed), NULL);

	return box;
}

static void script_menu_init_statics(void) {
	if (menuscript) return;
	menuscript = GTK_WIDGET(gtk_builder_get_object(gui.builder, "header_scripts_button"));
	script_path_textview = GTK_TEXT_VIEW(gtk_builder_get_object(gui.builder, "GtkTxtScriptPath"));
	script_tab_conversion = GTK_WIDGET(gtk_builder_get_object(gui.builder, "conversion_tab"));
	script_tab_sequence = GTK_WIDGET(gtk_builder_get_object(gui.builder, "sequence_tab"));
	script_tab_calibration = GTK_WIDGET(gtk_builder_get_object(gui.builder, "calibration_tab"));
	script_tab_registration = GTK_WIDGET(gtk_builder_get_object(gui.builder, "registration_tab"));
	script_tab_plot = GTK_WIDGET(gtk_builder_get_object(gui.builder, "plot_tab"));
	script_tab_stacking = GTK_WIDGET(gtk_builder_get_object(gui.builder, "stacking_tab"));
	script_command_entry = GTK_WIDGET(gtk_builder_get_object(gui.builder, "command"));
	script_notebook1 = GTK_WIDGET(gtk_builder_get_object(gui.builder, "notebook1"));
	script_headerbar = GTK_WIDGET(gtk_builder_get_object(gui.builder, "headerbar"));
	script_toolbarbox = GTK_WIDGET(gtk_builder_get_object(gui.builder, "toolbarbox"));
	script_stack_pref = GTK_STACK(gtk_builder_get_object(gui.builder, "stack_pref"));
	script_scripts_page = GTK_WIDGET(gtk_builder_get_object(gui.builder, "scripts_page"));
}

static GSList *initialize_script_paths(){
	GSList *list = NULL;
#ifdef _WIN32
	list = g_slist_prepend(list, g_build_filename(get_special_folder(CSIDL_APPDATA), "siril", "scripts", NULL));

	gchar *execpath = g_win32_get_package_installation_directory_of_module(NULL);

	list = g_slist_prepend(list, g_build_filename(execpath, "scripts", NULL));
	g_free(execpath);
#else
	list = g_slist_prepend(list, g_build_filename(siril_get_system_data_dir(), "scripts", NULL));
	if (g_getenv("XDG_CONFIG_HOME") != NULL) {
		list = g_slist_prepend(list, g_build_filename(getenv("XDG_CONFIG_HOME"), "scripts", NULL));
	}
	list = g_slist_prepend(list, g_build_filename(g_get_home_dir(), ".siril", "scripts", NULL));
	list = g_slist_prepend(list, g_build_filename(g_get_home_dir(), "siril", "scripts", NULL));
#endif
	list = g_slist_reverse(list);
	return list;
}

static void add_path_to_gtkText(gchar *path) {
	script_menu_init_statics();
	GtkTextBuffer *tbuf = gtk_text_view_get_buffer(script_path_textview);
	GtkTextIter iter;

	gtk_text_buffer_get_end_iter(tbuf, &iter);
	gtk_text_buffer_insert(tbuf, &iter, path, strlen(path));
	gtk_text_buffer_insert(tbuf, &iter, "\n", strlen("\n"));

	/* scroll to end */
	gtk_text_buffer_get_end_iter(tbuf, &iter);
	GtkTextMark *insert_mark = gtk_text_buffer_get_insert(tbuf);
	gtk_text_buffer_place_cursor(tbuf, &iter);
	gtk_text_view_scroll_to_mark(script_path_textview, insert_mark, 0.0, TRUE, 0.0, 1.0);
}

static void clear_gtk_list() {
	script_menu_init_statics();
	GtkTextBuffer *tbuf = gtk_text_view_get_buffer(script_path_textview);
	GtkTextIter start_iter, end_iter;
	gtk_text_buffer_get_start_iter(tbuf, &start_iter);
	gtk_text_buffer_get_end_iter(tbuf, &end_iter);
	gtk_text_buffer_delete(tbuf, &start_iter, &end_iter);
}

void script_widgets_enable(gboolean status) {
	script_menu_init_statics();
	gtk_widget_set_sensitive(script_tab_conversion, status);
	gtk_widget_set_sensitive(script_tab_sequence, status);
	gtk_widget_set_sensitive(script_tab_calibration, status);
	gtk_widget_set_sensitive(script_tab_registration, status);
	gtk_widget_set_sensitive(script_tab_plot, status);
	gtk_widget_set_sensitive(script_tab_stacking, status);
	gtk_widget_set_sensitive(script_command_entry, status);
	gtk_widget_set_sensitive(script_notebook1, status);
	gtk_widget_set_sensitive(script_headerbar, status);
	gtk_widget_set_sensitive(script_toolbarbox, status);
}

gboolean script_widgets_idle(gpointer user_data) {
	script_widgets_enable(TRUE);
	return FALSE;
}

static GSList *search_script(const char *path) {
	GSList *list = NULL;
	GDir *dir;
	GError *error = NULL;
	const gchar *file;

	dir = g_dir_open(path, 0, &error);
	if (!dir) {
		g_print("scripts: %s\n", error->message);
		g_clear_error(&error);
		return NULL;
	}
	while ((file = g_dir_read_name(dir)) != NULL) {
		if (g_str_has_suffix(file, SCRIPT_EXT) || g_str_has_suffix(file, PYSCRIPT_EXT)) {
			list = g_slist_prepend(list, g_strdup(file));  // Keep the full filename with extension
		}
	}
	list = g_slist_sort(list, (GCompareFunc) strcompare);
	g_dir_close(dir);

	return list;
}

gboolean accept_script_warning_dialog() {
	if (com.pref.gui.warn_scripts_run) {
		gboolean dont_show_again;
		gboolean confirm = siril_confirm_dialog_and_remember(_("Please read me before using scripts"),
				CONFIRM_RUN_SCRIPTS, _("Run Script"), &dont_show_again);
		if (!confirm)
			return FALSE;

		com.pref.gui.warn_scripts_run = !dont_show_again;
		writeinitfile();
	}
	return TRUE;
}

/* Forward decls: defined further down. */
static void script_edit_action_cb(GSimpleAction *action, GVariant *parameter,
                                  gpointer user_data);
static void install_script_popover_rmb(void);

/* Set by the popover's capture-phase press handler; consulted by
 * script_execute_action_cb to decide whether to redirect to script-edit. */
static gint64 script_secondary_press_time = 0;

/* Checks that the repository of a script is not blocked, and warns before the first script
 * of each repository that has not been reviewed */
static gboolean check_repository(const gchar *path) {
	gchar *reason = NULL;
	if (!script_repos_check_path(path, &reason)) {
		gchar *message = g_strdup_printf(_("This script cannot be run: %s"), reason);
		siril_log_error("%s\n", message);
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Error"), message);
		g_free(message);
		g_free(reason);
		return FALSE;
	}
	script_repo *repo = script_repos_lookup_path(path, NULL);
	if (!repo || repo->warned || script_repo_get_state(repo) != SCRIPT_REPO_UNREVIEWED)
		return TRUE;
	gchar *name = script_repo_display_name(repo);
	gchar *message = g_strdup_printf(_("This is the first time that you run a script of %s. The Siril team has not "
				"reviewed this repository.\n\nPython scripts can read, change and delete any of your files. "
				"Only run it if you trust its author."), name);
	gboolean confirm = siril_confirm_dialog(_("Unreviewed repository"), message, _("Run Script"));
	if (confirm)
		script_repo_set_warned(repo);
	g_free(message);
	g_free(name);
	return confirm;
}

/* Phase 15: dispatch helper called from the GAction "script-execute"
 * activation handler.  The legacy `on_script_execution` GtkMenuItem
 * trampoline that GTK3 used was deleted — its callers no longer exist
 * (GMenuModel items invoke the GAction directly with the path packed
 * into the action target). */
static void script_dispatch(const gchar *user_data) {
	if (processing_is_job_active()) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return;
	}

	if (!check_repository(user_data) || !accept_script_warning_dialog())
		return;

	if (get_script_thread_run())
		wait_for_script_thread();

	/* Switch to console tab */
	control_window_switch_to_tab(OUTPUT_LOGS);

	gchar *script_file = g_strdup((gchar *)user_data);

	/* Run the script */
	siril_log_message(_("Starting script %s\n"), script_file);

	if (g_str_has_suffix(script_file, PYSCRIPT_EXT)) {
		// Run Python script
		execute_python_script(script_file, TRUE, FALSE, NULL, FALSE, FALSE, get_python_debug_mode());
		// script_file is freed by execute_python_script
	} else if (g_str_has_suffix(script_file, SCRIPT_EXT)) {
		/* Last thing before running the script, disable widgets except for Stop */
		script_widgets_enable(FALSE);
		// Run regular script
		GFile *file = g_file_new_for_path(script_file);
		GError *error = NULL;
		const GFileInfo *info = g_file_query_info(file, G_FILE_ATTRIBUTE_STANDARD_SIZE,
				G_FILE_QUERY_INFO_NONE, NULL, &error);
		if (info) {
			GInputStream *input_stream = (GInputStream*) g_file_read(file, NULL, &error);

			if (input_stream == NULL) {
				if (error != NULL) {
					g_clear_error(&error);
					siril_log_message(_("File [%s] does not exist\n"), script_file);
				}
				g_object_unref(file);
				script_widgets_enable(TRUE);
				g_free(script_file);
				return;
			}
			com.script_thread = g_thread_new("script", execute_script, input_stream);
		}
		g_free(script_file);
		g_object_unref(file);
	} else {
		siril_log_message(_("Unknown script type: %s\n"), script_file);
		script_widgets_enable(TRUE);
		g_free(script_file);
	}
}

/* GAction backer for the "win.script-execute" menu items.  Activation
 * parameter is a GVariant string holding the absolute script path.
 * If the most recent button press on the script popover was secondary
 * (within 500 ms), redirect to the edit action — see the comment on
 * script_secondary_press_time. */
static void script_execute_action_cb(GSimpleAction *action, GVariant *parameter,
                                     gpointer user_data) {
	if (!parameter)
		return;
	if (script_secondary_press_time != 0
	    && g_get_monotonic_time() - script_secondary_press_time < 500000) {
		script_secondary_press_time = 0;
		script_edit_action_cb(action, parameter, user_data);
		return;
	}
	script_secondary_press_time = 0;
	const gchar *path = g_variant_get_string(parameter, NULL);
	if (path && *path)
		script_dispatch(path);
}

/* GtkModelButton (the internal widget GtkPopoverMenu uses for each
 * menu entry) does NOT expose its bound action via the GtkActionable
 * interface — gtk_actionable_get_action_name returns NULL on it, so we
 * can't identify which script a click corresponds to by walking the
 * widget tree.  Worse, model-button activates on release of any mouse
 * button, and returning TRUE from a capture-phase legacy event handler
 * on the popover does not stop that release-time activation.
 *
 * Workaround: record the most recent button press from the script
 * popover and have script_execute_action_cb consult that flag.  If the
 * triggering press was secondary, redirect to script_edit_action_cb;
 * otherwise run the script as normal.  The 500 ms window is large
 * enough to outlast any plausible press-release latency but small
 * enough that a stale flag from an earlier interaction can't redirect
 * an unrelated future invocation. */
static gboolean on_script_popover_event(GtkEventControllerLegacy *ctl,
                                        GdkEvent *event,
                                        gpointer user_data) {
	(void) ctl; (void) user_data;
	if (gdk_event_get_event_type(event) != GDK_BUTTON_PRESS)
		return FALSE;
	guint button = gdk_button_event_get_button(event);
	if (button == GDK_BUTTON_SECONDARY)
		script_secondary_press_time = g_get_monotonic_time();
	else
		script_secondary_press_time = 0;  /* primary cancels any pending flag */
	return FALSE;  /* let the model-button activate; we redirect in the action cb */
}

/* Install the popover-level capture handler once per popover.
 * gtk_menu_button_get_popover may return NULL until the menu model is
 * set and (in some GTK builds) the menu has been opened at least once.
 * We retry from notify::active in case the popover wasn't there yet. */
static void install_capture_on_popover(GtkPopover *popover) {
	if (!popover) return;
	if (g_object_get_data(G_OBJECT(popover), "siril-rmb-installed"))
		return;
	GtkEventController *ctl = gtk_event_controller_legacy_new();
	gtk_event_controller_set_propagation_phase(ctl, GTK_PHASE_CAPTURE);
	g_signal_connect(ctl, "event", G_CALLBACK(on_script_popover_event), NULL);
	gtk_widget_add_controller(GTK_WIDGET(popover), ctl);
	g_object_set_data(G_OBJECT(popover), "siril-rmb-installed",
	                  GINT_TO_POINTER(1));
}

/* When the menu button becomes active, ensure the popover has its
 * capture-phase right-click handler attached.  Cheap on the second
 * and later opens (idempotent via the "siril-rmb-installed" flag). */
static void on_menuscript_active_notify(GObject *obj, GParamSpec *pspec,
                                        gpointer user_data) {
	(void)pspec; (void)user_data;
	GtkMenuButton *mb = GTK_MENU_BUTTON(obj);
	if (!gtk_menu_button_get_active(mb)) return;
	install_capture_on_popover(gtk_menu_button_get_popover(mb));
}

/* Called after every gtk_menu_button_set_menu_model.  Tries to install
 * the popover-level capture handler immediately; if the popover hasn't
 * been built yet, connects to notify::active to install on first open. */
static void install_script_popover_rmb(void) {
	if (!menuscript) return;
	install_capture_on_popover(gtk_menu_button_get_popover(GTK_MENU_BUTTON(menuscript)));
	if (g_object_get_data(G_OBJECT(menuscript), "siril-rmb-active-watch"))
		return;
	g_signal_connect(menuscript, "notify::active",
	                 G_CALLBACK(on_menuscript_active_notify), NULL);
	g_object_set_data(G_OBJECT(menuscript), "siril-rmb-active-watch",
	                  GINT_TO_POINTER(1));
}

void install_script_actions_once(GActionMap *map) {
	if (!map)
		return;
	if (!g_action_map_lookup_action(map, "script-execute")) {
		GSimpleAction *act = g_simple_action_new("script-execute",
		                                         G_VARIANT_TYPE_STRING);
		g_signal_connect(act, "activate", G_CALLBACK(script_execute_action_cb), NULL);
		g_action_map_add_action(map, G_ACTION(act));
		g_object_unref(act);
	}
	if (!g_action_map_lookup_action(map, "script-edit")) {
		GSimpleAction *act = g_simple_action_new("script-edit",
		                                         G_VARIANT_TYPE_STRING);
		g_signal_connect(act, "activate", G_CALLBACK(script_edit_action_cb), NULL);
		g_action_map_add_action(map, G_ACTION(act));
		g_object_unref(act);
	}
}

/* GAction backer for the "win.script-edit" menu items.  Activation
 * parameter is a GVariant string holding the absolute script path; we
 * read its contents and hand them to new_script() to pop the editor.
 * GTK4 GtkPopoverMenu doesn't expose a per-item right-click hook, so we
 * recreate the GTK3 secondary-button shortcut by attaching a
 * CAPTURE-phase secondary-click gesture to the popover (see
 * install_script_popover_rmb).  The gesture picks the button under the
 * cursor, reads its action target, and dispatches `win.script-edit`. */
static void script_edit_action_cb(GSimpleAction *action, GVariant *parameter,
                                  gpointer user_data) {
	(void)action; (void)user_data;
	if (!parameter) return;
	open_script_in_editor(g_variant_get_string(parameter, NULL));
}

/* Load `path`'s contents and pop the script editor with them. Shared by the
 * win.script-edit GAction and the search-list right-click handler. */
static void open_script_in_editor(const gchar *path) {
	if (!path || !*path) return;
	gchar *contents = NULL;
	gsize length = 0;
	GError *error = NULL;
	if (g_file_get_contents(path, &contents, &length, &error) && length > 0) {
		const char *ext = get_filename_ext(path);
		new_script(contents, length, ext);
		editor_set_script_source(path);
		g_free(contents);
	} else {
		gchar *msg = g_strdup_printf(_("Error loading script contents: %s\n"),
		                             error ? error->message : "");
		siril_log_error("%s", msg);
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Error"), msg);
		g_free(msg);
		/* g_file_get_contents() can succeed with length == 0, allocating an
		 * empty buffer that lands here unused; free it (NULL on real error). */
		g_free(contents);
		if (error) g_error_free(error);
	}
}

/* The entries of a submenu, with a heading for each group of them. They are only put in
 * the menu at the end, in the order of their rank. */
typedef struct {
	gchar *label;
	int rank;
	GPtrArray *sections;	// menu_group *
} menu_group;			// for a section, sections is NULL

typedef struct {
	menu_group group;
	GMenu *menu;
} menu_section;

/* Ranks of the submenus of Python scripts, and of the headings of Siril script files.
 * Those of the repository have the rank of their category */
#define RANK_OTHER SCRIPT_CATEGORY_OTHER
#define RANK_LOCAL (SCRIPT_CATEGORY_OTHER + 1)

static void free_menu_section(gpointer p) {
	menu_section *section = p;
	g_free(section->group.label);
	g_object_unref(section->menu);
	g_free(section);
}

static void free_menu_group(gpointer p) {
	menu_group *group = p;
	g_free(group->label);
	g_ptr_array_unref(group->sections);
	g_free(group);
}

/* Returns the group of a label. Submenus are found by label: it has to be unique, as
 * GtkPopoverMenu names its pages after them. */
static menu_group *get_submenu(GPtrArray *submenus, const gchar *label, int rank) {
	for (guint i = 0; i < submenus->len; i++) {
		menu_group *group = g_ptr_array_index(submenus, i);
		if (!strcmp(group->label, label))
			return group;
	}
	menu_group *group = g_new0(menu_group, 1);
	group->label = g_strdup(label);
	group->rank = rank;
	group->sections = g_ptr_array_new_with_free_func(free_menu_section);
	g_ptr_array_add(submenus, group);
	return group;
}

static GMenu *get_section(GPtrArray *sections, const gchar *label, int rank) {
	for (guint i = 0; i < sections->len; i++) {
		menu_section *section = g_ptr_array_index(sections, i);
		if (!g_strcmp0(section->group.label, label))
			return section->menu;
	}
	menu_section *section = g_new0(menu_section, 1);
	section->group.label = g_strdup(label);
	section->group.rank = rank;
	section->menu = g_menu_new();
	g_ptr_array_add(sections, section);
	return section->menu;
}

static gint compare_groups(gconstpointer a, gconstpointer b) {
	const menu_group *group_a = *(const menu_group * const *) a, *group_b = *(const menu_group * const *) b;
	if (group_a->rank != group_b->rank)
		return group_a->rank < group_b->rank ? -1 : 1;
	return g_strcmp0(group_a->label, group_b->label);
}

static void append_sections(GMenu *menu, GPtrArray *sections) {
	g_ptr_array_sort(sections, compare_groups);
	for (guint i = 0; i < sections->len; i++) {
		menu_section *section = g_ptr_array_index(sections, i);
		g_menu_append_section(menu, section->group.label, G_MENU_MODEL(section->menu));
	}
}

/* The categories first, then a separator and all others */
static void append_submenus(GMenu *menu, GPtrArray *submenus) {
	GMenu *parts[] = { g_menu_new(), g_menu_new() };
	g_ptr_array_sort(submenus, compare_groups);
	for (guint i = 0; i < submenus->len; i++) {
		menu_group *group = g_ptr_array_index(submenus, i);
		GMenu *submenu = g_menu_new();
		append_sections(submenu, group->sections);
		gchar *label = siril_menu_escape_underscores(group->label);
		g_menu_append_submenu(parts[group->rank >= RANK_OTHER], label, G_MENU_MODEL(submenu));
		g_free(label);
		g_object_unref(submenu);
	}
	for (int i = 0; i < 2; i++) {
		if (g_menu_model_get_n_items(G_MENU_MODEL(parts[i])))
			g_menu_append_section(menu, NULL, G_MENU_MODEL(parts[i]));
		g_object_unref(parts[i]);
	}
}

/* Append a script entry to a menu. Each item targets `win.script-execute` with the script
 * path packed into the action target.  Edit-on-right-click is wired via a CAPTURE-phase
 * gesture installed on the popover (see install_script_popover_rmb). */
static void append_script_entries(const gchar *display_name, const gchar *full_path,
                                  GMenu *menu) {
	gchar *menu_label = siril_menu_escape_underscores(display_name);
	GMenuItem *run = g_menu_item_new(menu_label, NULL);
	g_free(menu_label);
	g_menu_item_set_action_and_target_value(run, "win.script-execute",
	                                        g_variant_new_string(full_path));
	g_menu_append_item(menu, run);
	g_object_unref(run);
}

static gchar *capitalized(const gchar *name) {
	gchar *result = g_strdup(name);
	result[0] = g_ascii_toupper(result[0]);
	return result;
}

/* Scripts of the user's own folders. Python scripts are in a submenu with the name of
 * the folder. If it is that of a category, they are added to it */
static void add_folder_script(const gchar *folder_path, const gchar *name, GPtrArray *ssf_sections, GPtrArray *py_submenus) {
	gchar *full_path = g_build_filename(folder_path, name, NULL);
	add_to_script_search_list(name, full_path);
	if (g_str_has_suffix(name, "." SCRIPT_EXT)) {
		append_script_entries(name, full_path, get_section(ssf_sections, _("Local scripts"), RANK_LOCAL));
	} else {
		gchar *dir = g_path_get_dirname(full_path), *folder = g_path_get_basename(dir);
		const gchar *categories[] = { "core", "preprocessing", "processing", "utility" };
		GMenu *section = NULL;
		for (int i = 0; i < G_N_ELEMENTS(categories) && !section; i++) {
			if (!g_ascii_strcasecmp(folder, categories[i])) {
				menu_group *group = get_submenu(py_submenus, script_category_name((script_category) i), i);
				section = get_section(group->sections, _("Local scripts"), RANK_LOCAL);
			}
		}
		if (!section) {
			gchar *label = capitalized(folder);
			section = get_section(get_submenu(py_submenus, label, RANK_LOCAL)->sections, NULL, -1);
			g_free(label);
		}
		append_script_entries(name, full_path, section);
		g_free(folder);
		g_free(dir);
	}
	g_free(full_path);
}

static gint compare_repositories(gconstpointer a, gconstpointer b) {
	const script_repo *repo_a = *(const script_repo * const *) a, *repo_b = *(const script_repo * const *) b;
	if (repo_a->official != repo_b->official)
		return repo_a->official ? -1 : 1;
	gchar *name_a = script_repo_display_name(repo_a), *name_b = script_repo_display_name(repo_b);
	gint result = g_utf8_collate(name_a, name_b);
	g_free(name_a);
	g_free(name_b);
	return result;
}

static void add_repository_scripts(GPtrArray *ssf_sections, GPtrArray *py_submenus, gboolean verbose) {
	script_repos_lock();
	GPtrArray *repos = g_ptr_array_new();
	GPtrArray *all = script_repos_get_all();
	for (guint i = 0; i < all->len; i++)
		g_ptr_array_add(repos, g_ptr_array_index(all, i));
	g_ptr_array_sort(repos, compare_repositories);

	for (guint i = 0; i < repos->len; i++) {
		const script_repo *repo = g_ptr_array_index(repos, i);
		gchar *repo_name = repo->official ? NULL : script_repo_display_name(repo);
		for (guint j = 0; j < repo->scripts->len; j++) {
			const repo_script *script = g_ptr_array_index(repo->scripts, j);
			if (!script_repo_in_menu(repo, script))
				continue;
			gchar *full_path = script_repo_script_path(repo, script->path);
			gchar *long_name = repo_name ? g_strdup_printf("%s — %s", script->name, repo_name) : g_strdup(script->name);
			const gchar *category = script_category_name(script->category);
			add_to_script_search_list(long_name, full_path);
			if (script->python) {
				gchar *label = script->folder ? capitalized(script->folder) : g_strdup(category);
				menu_group *group = get_submenu(py_submenus, label, script->category);
				append_script_entries(script->name, full_path, get_section(group->sections, repo_name, i));
				g_free(label);
			} else {
				append_script_entries(long_name, full_path, get_section(ssf_sections, category, script->category));
			}
			if (verbose)
				siril_log_message(_("Loading script from repository: %s\n"), long_name);
			g_free(long_name);
			g_free(full_path);
		}
		g_free(repo_name);
	}
	g_ptr_array_unref(repos);
	script_repos_unlock();
}

static int initialize_script_menu(gboolean verbose) {
	GSList *list, *script_paths, *s;

	script_menu_init_statics();

	if (script_search_entries) {
		g_slist_free_full(script_search_entries, free_script_entry);
		script_search_entries = NULL;
	}
	script_search_entry_widget = NULL;
	script_search_listbox = NULL;
	script_search_scroll = NULL;

	/* Phase 15: install GAction backers once on the control window. */
	GtkWidget *control_window = lookup_widget("control_window");
	if (control_window && GTK_IS_APPLICATION_WINDOW(control_window))
		install_script_actions_once(G_ACTION_MAP(control_window));

	script_paths = set_list_to_preferences_dialog(com.pref.gui.script_path);

	/* Phase 15: build a GMenu instead of a GtkMenu — each script item
	 * targets the "win.script-execute" action with the full path as the
	 * activation parameter.  The right-click-to-edit shortcut on per
	 * menu items is dropped (no GtkPopoverMenu equivalent). */
	GMenu *menu = g_menu_new();
	GMenu *menu_ssf = g_menu_new();
	GMenu *menu_py  = g_menu_new();

	GPtrArray *ssf_sections = g_ptr_array_new_with_free_func(free_menu_section);
	GPtrArray *py_submenus = g_ptr_array_new_with_free_func(free_menu_group);

	GMenu *search_section = g_menu_new();
	GMenuItem *search_placeholder = g_menu_item_new(NULL, NULL);
	g_menu_item_set_attribute(search_placeholder, "custom", "s", "scripts-search");
	g_menu_append_item(search_section, search_placeholder);
	g_object_unref(search_placeholder);
	g_menu_append_section(menu, NULL, G_MENU_MODEL(search_section));
	g_object_unref(search_section);

	/* Wrap the submenu rows in their own (label-less) section so they sit at
	 * the same GtkPopoverMenu nesting depth as the "Script Manager…" tail
	 * section below.  A submenu appended directly to the top-level menu and
	 * an item appended inside a <section> render at different left insets on
	 * themes that indent sections, so the submenu labels and the tail item
	 * labels wouldn't line up.  Keeping both groups in sections makes every
	 * row align. */
	GMenu *head = g_menu_new();
	g_menu_append_submenu(head, _("Siril Script Files"), G_MENU_MODEL(menu_ssf));
	g_menu_append_submenu(head, _("Python Scripts"),     G_MENU_MODEL(menu_py));
	g_menu_append_section(menu, NULL, G_MENU_MODEL(head));
	g_object_unref(head);

	GMenu *tail = g_menu_new();
	g_menu_append(tail, _("Script Manager…"),               "win.script-getscripts");
	g_menu_append(tail, _("Script Editor…"),           "win.script-pythonpad");
	g_menu_append(tail, _("Enable Python debug mode"), "win.script-pythondebug");
	g_menu_append_section(menu, NULL, G_MENU_MODEL(tail));
	g_object_unref(tail);

	for (s = script_paths; s; s = s->next) {
		list = search_script(s->data);
		if (list) {
			if (verbose)
				siril_log_info(_("Searching for scripts in: \"%s\"...\n"), s->data);

			for (GSList *l = list; l; l = l->next) {
				if (l->data == NULL)
					continue;
				add_folder_script(s->data, l->data, ssf_sections, py_submenus);
				if (verbose)
					siril_log_message(_("Loading script: %s\n"), l->data);
			}
			g_slist_free_full(list, g_free);
		}
	}

	add_repository_scripts(ssf_sections, py_submenus, verbose);

	append_sections(menu_ssf, ssf_sections);
	append_submenus(menu_py, py_submenus);
	g_ptr_array_unref(ssf_sections);
	g_ptr_array_unref(py_submenus);

	// Phase 15: install the populated GMenuModel on the menu button.
	gtk_menu_button_set_menu_model(GTK_MENU_BUTTON(menuscript), G_MENU_MODEL(menu));

	GtkPopover *search_popover = gtk_menu_button_get_popover(GTK_MENU_BUTTON(menuscript));
	if (GTK_IS_POPOVER_MENU(search_popover)) {
		GtkWidget *search_widget = create_script_search_widget();
		gtk_popover_menu_add_child(GTK_POPOVER_MENU(search_popover),
		                           search_widget, "scripts-search");
		gtk_search_entry_set_key_capture_widget(GTK_SEARCH_ENTRY(script_search_entry_widget),
		                                        GTK_WIDGET(search_popover));
		g_signal_connect_object(search_popover, "show", G_CALLBACK(on_script_popover_show),
		                        script_search_entry_widget, G_CONNECT_SWAPPED);
	}

	install_script_popover_rmb();

	g_object_unref(menu_ssf);
	g_object_unref(menu_py);
	g_object_unref(menu);

	return 0;
}

// Called when the specified scripts directories are initialized. Just a wrapper so that the function
// has the right signature to be called in an idle in the GTK thread.
// You must call this from a secondary thread and call gui_mutex_lock() / unlock() around it
gboolean initialize_script_menu_idle(gpointer data) {
	gboolean state = (gboolean) GPOINTER_TO_INT(data);
	initialize_script_menu(state);
	return FALSE;
}

// This function updates the scripts menu, first removing the old one, it is called at startup
// after refreshing the repository
// You must call this from a secondary thread and call gui_mutex_lock() / unlock() around it
gboolean refresh_script_menu_idle(gpointer user_data) {
	gboolean verbose = (gboolean) GPOINTER_TO_INT(user_data);
	if (menuscript) {
		// Remove the popup while we refresh the menu
		gtk_menu_button_set_menu_model(GTK_MENU_BUTTON(menuscript), NULL);
	}
	initialize_script_menu(verbose);
#ifdef HAVE_LIBGIT2
	script_manager_refresh();
#endif
	return FALSE;
}

// This is called from preferences or the reloadscripts command to refresh the
// script menu.
gpointer refresh_scripts_in_thread(gpointer user_data) {
	GSList *list = get_list_from_preferences_dialog();
	// TODO: is there anything to stop refreshscripts being called from a script run by siril-cli?
	// if not, we need to prevent it as get_list_from_preferences_dialog() uses GTK code and will fail,
	// probably badly.

	if (list == NULL) {
		gchar *err = siril_log_error(_("Cannot refresh the scripts if the list is empty.\n"));
		queue_warning_message_dialog(_("Warning"), err);
		g_free(err);
	} else {
		g_slist_free_full(com.pref.gui.script_path, g_free);
		com.pref.gui.script_path = list;
		gui_mutex_lock();
		execute_idle_and_wait_for_it(initialize_script_menu_idle, GINT_TO_POINTER(1));
		gui_mutex_unlock();
	}
	return FALSE;
}

// Called from preferences to refresh the script menu
gpointer refresh_script_menu_in_thread(gpointer user_data) {
	gui_mutex_lock();
	execute_idle_and_wait_for_it(refresh_script_menu_idle, user_data);
	gui_mutex_unlock();
	return GINT_TO_POINTER(0);
}

GSList *get_list_from_preferences_dialog() {
	GSList *list = NULL;
	script_menu_init_statics();
	GtkTextBuffer *tbuf = gtk_text_view_get_buffer(script_path_textview);
	GtkTextIter start, end;
	gchar *txt;
	gint i = 0;
	gtk_text_buffer_get_bounds(tbuf, &start, &end);
	txt = gtk_text_buffer_get_text(tbuf, &start, &end, TRUE);
	if (txt) {
		gchar **token = g_strsplit(txt, "\n", -1);
		while (token[i]) {
			if (*token[i] != '\0')
				list = g_slist_prepend(list, g_strdup(token[i]));
			i++;
		}
		list = g_slist_reverse(list);
		g_strfreev(token);
	}

	return list;
}

GSList *set_list_to_preferences_dialog(GSList *list) {
	clear_gtk_list();
	if (list == NULL) {
		list = initialize_script_paths();
	}
	for (GSList *l = list; l; l = l->next) {
		add_path_to_gtkText((gchar *) l->data);
	}
	return list;
}

void on_get_scripts_clicked(gpointer user_data) {
#ifdef HAVE_LIBGIT2
	siril_open_dialog("script_manager");
#else
	siril_open_dialog("settings_window");
	script_menu_init_statics();
	gtk_stack_set_visible_child(script_stack_pref, script_scripts_page);
#endif
}
