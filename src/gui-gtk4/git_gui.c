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
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/script_menu.h"
#include "gui-gtk4/utils.h"
#include "io/siril_git.h"

/* Widgets of the preferences for the repositories. Scripts are in script_manager.c */

void on_open_script_manager_clicked(GtkButton *button, gpointer user_data) {
	on_get_scripts_clicked(NULL);
}

#ifdef HAVE_LIBGIT2

void on_manual_spcc_sync_button_clicked(GtkButton *button, gpointer user_data) {
	g_thread_unref(g_thread_new("update_spcc", update_spcc, NULL));
}

void on_pref_use_gitscripts_toggled(GtkCheckButton *button, gpointer user_data) {
	gboolean active = siril_toggle_get_active(GTK_WIDGET(button));
	gtk_widget_set_sensitive(lookup_widget("pref_script_automatic_updates"), active);
}

void on_spcc_repo_enable_toggled(GtkCheckButton *button, gpointer user_data) {
	com.pref.spcc.use_spcc_repository = siril_toggle_get_active(GTK_WIDGET(button));
	if (com.pref.spcc.use_spcc_repository) {
		g_thread_unref(g_thread_new("update_spcc", initialize_spcc, NULL));
	}
	gtk_widget_set_sensitive(lookup_widget("spcc_repo_sync_at_startup"), com.pref.spcc.use_spcc_repository);
	gtk_widget_set_sensitive(lookup_widget("spcc_repo_manual_sync"), com.pref.spcc.use_spcc_repository);
}

#else

void hide_git_widgets() {
	gtk_widget_set_visible(lookup_widget("frame_gitscripts"), FALSE);
}

void on_pref_use_gitscripts_toggled(GtkCheckButton *button, gpointer user_data) {
}

void on_spcc_repo_enable_toggled(GtkCheckButton *button, gpointer user_data) {
}

void on_manual_spcc_sync_button_clicked(GtkButton *button, gpointer user_data) {
}

#endif
