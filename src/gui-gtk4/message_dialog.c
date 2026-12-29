/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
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

/* Phase 14G.1: GtkMessageDialog removed in GTK 4.10.
 *
 * This module presents a synchronous-style API to the rest of Siril:
 *   siril_message_dialog (), siril_confirm_dialog (), …
 * but the GTK4 replacements (GtkAlertDialog and our custom GtkWindow)
 * are inherently asynchronous.  We bridge the gap by spinning a nested
 * GMainLoop while the dialog is shown — the loop quits when the user
 * picks a button or closes the window.
 *
 * Routing rules:
 *   plain message  / question with no extras → GtkAlertDialog
 *   message + scrollable text body          → custom GtkWindow
 *   confirm + "do not show again" checkbox  → custom GtkWindow
 */

#include <string.h>

#include "core/gui_iface.h"
#include "core/siril.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/splashscreen.h"
#include "gui-gtk4/utils.h"

static GtkWindow *msg_control_window = NULL;

static void message_dialog_init_statics(void) {
	if (msg_control_window) return;
	msg_control_window = GTK_WINDOW(GTK_APPLICATION_WINDOW(gtk_builder_get_object(gui.builder, "control_window")));
}

/* ── Startup deferral guard ──────────────────────────────────────────────
 *
 * The whole of siril_app_activate() runs synchronously before the main
 * window is mapped and before the GTK main loop starts.  A dialog raised in
 * that window resolves its transient parent to the splash (about to be
 * destroyed) or to the still-unmapped control_window, then spins a nested
 * GMainLoop on a *modal* surface.  A modal grab anchored to a doomed or
 * unmapped parent can wedge the entire desktop session on Wayland/KDE/Xorg
 * (pointer moves, no clicks land anywhere) — the same failure class as a
 * modal GtkWindow with no transient_for.  See reference: GTK4 modal
 * transient-parent gotcha.
 *
 * dialogs_can_run_now() is TRUE only once the splash is gone and the main
 * window is actually mapped, i.e. when it is safe to anchor a modal and run
 * its nested loop.  Fire-and-forget message/data dialogs raised before that
 * point are queued and flushed once the window is up; value-returning
 * confirm dialogs (which cannot be answered synchronously before the loop
 * runs) fall back to the safe "cancel" default rather than freezing. */
static gboolean dialogs_can_run_now(void) {
	if (is_splash_screen_active())
		return FALSE;
	GtkWidget *cw = GTK_WIDGET(gtk_builder_get_object(gui.builder, "control_window"));
	return cw && gtk_widget_get_mapped(cw);
}

struct pending_msg {
	GtkMessageType type;
	gchar *title;
	gchar *text;
	gchar *data;     /* NULL for a plain message dialog */
};

static GSList *pending_startup_dialogs = NULL;
static guint   pending_flush_source = 0;

static gboolean flush_pending_dialogs_cb(gpointer unused) {
	(void)unused;
	if (!dialogs_can_run_now())
		return G_SOURCE_CONTINUE;     /* re-check on the next tick */

	GSList *list = pending_startup_dialogs;
	pending_startup_dialogs = NULL;
	pending_flush_source = 0;

	for (GSList *l = list; l; l = l->next) {
		struct pending_msg *m = l->data;
		/* The window is mapped now, so these run normally (modal, properly
		 * parented) instead of re-deferring. */
		if (m->data)
			siril_data_dialog(m->type, m->title, m->text, m->data);
		else
			siril_message_dialog(m->type, m->title, m->text);
		g_free(m->title);
		g_free(m->text);
		g_free(m->data);
		g_free(m);
	}
	g_slist_free(list);
	return G_SOURCE_REMOVE;
}

static void defer_message_dialog(GtkMessageType type, const char *title,
		const char *text, const char *data) {
	struct pending_msg *m = g_new0(struct pending_msg, 1);
	m->type  = type;
	m->title = g_strdup(title);
	m->text  = g_strdup(text);
	m->data  = data ? g_strdup(data) : NULL;
	pending_startup_dialogs = g_slist_append(pending_startup_dialogs, m);
	if (!pending_flush_source)
		pending_flush_source = g_timeout_add(100, flush_pending_dialogs_cb, NULL);
}

gchar *strip_last_ret_char(gchar *str) {
	if (!str)
		return NULL;
	size_t len = strlen(str);
	if (len > 0 && str[len - 1] == '\n')
		str[len - 1] = '\0';
	return str;
}

/* ── Sync wrappers around the async GtkAlertDialog API ───────────────────── */

struct alert_sync_state {
	GMainLoop *loop;
	int        response;     /* button index, or -1 on error */
};

static void alert_sync_choose_cb(GObject *src, GAsyncResult *res, gpointer ud) {
	struct alert_sync_state *st = (struct alert_sync_state *)ud;
	GError *err = NULL;
	st->response = gtk_alert_dialog_choose_finish(GTK_ALERT_DIALOG(src), res, &err);
	if (err) {
		st->response = -1;
		g_clear_error(&err);
	}
	if (st->loop && g_main_loop_is_running(st->loop))
		g_main_loop_quit(st->loop);
}

/* If a modal dialog's parent toplevel is mapped but not the active window —
 * e.g. the user switched to another application while a dialog was queued
 * during startup — raise it so the modal appears in front of the user.  A
 * modal anchored to a background window can otherwise hold input focus behind
 * an unrelated window, which on KDE reads as a frozen desktop (the same class
 * as a leaked grab).  No-op when parent is NULL, unmapped, or already active,
 * so it never steals focus during normal foreground use. */
static void raise_parent_if_backgrounded(GtkWindow *parent) {
	if (parent && GTK_IS_WINDOW(parent)
			&& gtk_widget_get_mapped(GTK_WIDGET(parent))
			&& !gtk_window_is_active(parent))
		gtk_window_present(parent);
}

static int alert_choose_sync(GtkAlertDialog *ad, GtkWindow *parent) {
	struct alert_sync_state st = { g_main_loop_new(NULL, FALSE), -1 };
	raise_parent_if_backgrounded(parent);
	gtk_alert_dialog_choose(ad, parent, NULL, alert_sync_choose_cb, &st);
	g_main_loop_run(st.loop);
	g_main_loop_unref(st.loop);
	return st.response;
}

/* ── Custom GtkWindow used for dialogs that have extra content (text view
 *    or "do not show again" checkbox) ─────────────────────────────────── */

struct custom_dlg_state {
	GMainLoop *loop;
	int        result;       /* 0 = cancel, 1 = accept */
	GtkWidget *checkbtn;     /* may be NULL */
	gboolean   check_value;
};

static void custom_dlg_accept_cb(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct custom_dlg_state *st = (struct custom_dlg_state *)ud;
	st->result = 1;
	if (st->checkbtn)
		st->check_value = siril_toggle_get_active(GTK_WIDGET(GTK_CHECK_BUTTON(st->checkbtn)));
	if (st->loop && g_main_loop_is_running(st->loop))
		g_main_loop_quit(st->loop);
}

static void custom_dlg_cancel_cb(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct custom_dlg_state *st = (struct custom_dlg_state *)ud;
	st->result = 0;
	if (st->loop && g_main_loop_is_running(st->loop))
		g_main_loop_quit(st->loop);
}

static gboolean custom_dlg_close_request_cb(GtkWindow *win, gpointer ud) {
	(void)win;
	struct custom_dlg_state *st = (struct custom_dlg_state *)ud;
	st->result = 0;
	if (st->loop && g_main_loop_is_running(st->loop))
		g_main_loop_quit(st->loop);
	return FALSE;  /* allow default close handling */
}

/* Build and run a custom modal GtkWindow.  Returns 1 if user accepted,
 * 0 otherwise.  If checkbutton is TRUE *check_out_opt receives the
 * checkbox value on accept. */
static int run_custom_message_window(GtkWindow *parent,
		const char *title_text,
		const char *secondary_markup,
		const char *data_text_opt,
		const char *button_accept,
		gboolean    show_checkbutton,
		gboolean   *check_out_opt,
		gboolean    cancel_is_default) {
	struct custom_dlg_state st = { g_main_loop_new(NULL, FALSE), 0, NULL, FALSE };

	GtkWidget *win = gtk_window_new();
	gtk_window_set_modal(GTK_WINDOW(win), TRUE);
	gtk_window_set_destroy_with_parent(GTK_WINDOW(win), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(win), parent);
	gtk_window_set_title(GTK_WINDOW(win), title_text ? title_text : "");
	gtk_window_set_default_size(GTK_WINDOW(win), 480, -1);

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
	gtk_widget_set_margin_start(vbox, 18);
	gtk_widget_set_margin_end(vbox, 18);
	gtk_widget_set_margin_top(vbox, 18);
	gtk_widget_set_margin_bottom(vbox, 18);
	gtk_window_set_child(GTK_WINDOW(win), vbox);

	GtkWidget *primary = gtk_label_new(NULL);
	gchar *primary_markup = g_markup_printf_escaped("<big><b>%s</b></big>",
			title_text ? title_text : "");
	gtk_label_set_markup(GTK_LABEL(primary), primary_markup);
	g_free(primary_markup);
	gtk_label_set_xalign(GTK_LABEL(primary), 0);
	gtk_label_set_wrap(GTK_LABEL(primary), TRUE);
	gtk_box_append(GTK_BOX(vbox), primary);

	if (secondary_markup) {
		GtkWidget *sec = gtk_label_new(NULL);
		gtk_label_set_markup(GTK_LABEL(sec), secondary_markup);
		gtk_label_set_xalign(GTK_LABEL(sec), 0);
		gtk_label_set_wrap(GTK_LABEL(sec), TRUE);
		gtk_box_append(GTK_BOX(vbox), sec);
	}

	if (data_text_opt) {
		GtkWidget *tview = gtk_text_view_new();
		GtkTextBuffer *buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(tview));
		gtk_text_buffer_set_text(buf, data_text_opt, -1);
		gtk_text_view_set_cursor_visible(GTK_TEXT_VIEW(tview), FALSE);
		gtk_text_view_set_editable(GTK_TEXT_VIEW(tview), FALSE);
		/* long paths must not run out of sight */
		gtk_text_view_set_wrap_mode(GTK_TEXT_VIEW(tview), GTK_WRAP_WORD_CHAR);
		gtk_widget_set_margin_start(tview, 6);

		GtkWidget *swin = gtk_scrolled_window_new();
		gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(swin), tview);
		gtk_widget_set_size_request(swin, -1, 200);
		gtk_widget_set_hexpand(swin, TRUE);
		gtk_widget_set_vexpand(swin, TRUE);
		gtk_box_append(GTK_BOX(vbox), swin);
	}

	if (show_checkbutton) {
		st.checkbtn = gtk_check_button_new_with_mnemonic(_("_Do not show this dialog again"));
		gtk_box_append(GTK_BOX(vbox), st.checkbtn);
	}

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	gtk_box_append(GTK_BOX(vbox), bbox);

	GtkWidget *btn_cancel = gtk_button_new_with_mnemonic(_("_Cancel"));
	gtk_box_append(GTK_BOX(bbox), btn_cancel);
	g_signal_connect(btn_cancel, "clicked", G_CALLBACK(custom_dlg_cancel_cb), &st);

	GtkWidget *btn_accept = gtk_button_new_with_mnemonic(button_accept ? button_accept : _("_OK"));
	if (!cancel_is_default)
		gtk_widget_add_css_class(btn_accept, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), btn_accept);
	g_signal_connect(btn_accept, "clicked", G_CALLBACK(custom_dlg_accept_cb), &st);
	gtk_window_set_default_widget(GTK_WINDOW(win), cancel_is_default ? btn_cancel : btn_accept);
	if (cancel_is_default) {
		gtk_window_set_focus(GTK_WINDOW(win), btn_cancel);
		GtkEventController *esc = gtk_shortcut_controller_new();
		gtk_shortcut_controller_add_shortcut(GTK_SHORTCUT_CONTROLLER(esc),
				gtk_shortcut_new(gtk_keyval_trigger_new(GDK_KEY_Escape, 0),
				                 gtk_named_action_new("window.close")));
		gtk_widget_add_controller(win, esc);
	}

	g_signal_connect(win, "close-request", G_CALLBACK(custom_dlg_close_request_cb), &st);

	raise_parent_if_backgrounded(parent);
	gtk_window_present(GTK_WINDOW(win));
	g_main_loop_run(st.loop);
	g_main_loop_unref(st.loop);

	if (check_out_opt)
		*check_out_opt = st.check_value;

	/* Return focus/activation to whatever parent this dialog was transient
	 * for (a sub-dialog or the control window) before tearing it down. */
	reactivate_parent(win);
	gtk_window_destroy(GTK_WINDOW(win));
	return st.result;
}

/* ── Internal sync runners that pick GtkAlertDialog vs custom GtkWindow ──── */

static gboolean siril_confirm_data_dialog_internal(gpointer p, gchar *button_accept) {
	struct siril_dialog_data *args = (struct siril_dialog_data *) p;
	GtkWindow *parent = args->parent;
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}
	int r = run_custom_message_window(parent, args->primary_text,
			args->secondary_text, args->data, button_accept,
			FALSE, NULL, FALSE);
	return r == 1;
}

gboolean siril_confirm_data_dialog(GtkMessageType type, char *title, char *text, gchar *button_accept, gchar *data) {
	(void)type;  /* GtkAlertDialog/GtkWindow surrogate has no message-type icon */
	if (com.headless || com.script)
		return FALSE;
	if (!dialogs_can_run_now()) {
		/* Cannot run a modal nested loop before the main window is mapped
		 * without risking a session-wide grab; answer the safe default. */
		g_warning("Confirm dialog requested during startup ('%s'); returning cancel", title ? title : "");
		return FALSE;
	}
	struct siril_dialog_data *args = calloc(1, sizeof(struct siril_dialog_data));

	args->parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(args->parent)) {
		message_dialog_init_statics();
		args->parent = msg_control_window;
	}
	strip_last_ret_char(title);
	strip_last_ret_char(text);

	args->primary_text = title;
	args->secondary_text = text;
	args->data = data;
	args->type = type;
	gboolean retval = siril_confirm_data_dialog_internal(args, button_accept);
	free(args);
	return retval;
}

static gboolean show_modal_dialog(gpointer p) {
	struct siril_dialog_data *args = (struct siril_dialog_data *) p;
	GtkWindow *parent = args->parent;
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}

	if (args->data) {
		/* Information-style dialog with extra text body — custom window. */
		run_custom_message_window(parent, args->primary_text,
				args->secondary_text, args->data, _("_OK"),
				FALSE, NULL, FALSE);
	} else {
		/* Plain message — use GtkAlertDialog with a single OK button. */
		GtkAlertDialog *ad = gtk_alert_dialog_new("%s",
				args->primary_text ? args->primary_text : "");
		if (args->secondary_text)
			gtk_alert_dialog_set_detail(ad, args->secondary_text);
		const char *btns[] = { _("_OK"), NULL };
		gtk_alert_dialog_set_buttons(ad, btns);
		gtk_alert_dialog_set_default_button(ad, 0);
		gtk_alert_dialog_set_cancel_button (ad, 0);
		alert_choose_sync(ad, parent);
		g_object_unref(ad);
	}
	g_free(args);
	return FALSE;
}

/******* Public functions *****************/

void siril_message_dialog(GtkMessageType type, char *title, char *text) {
	(void)type;
	if (com.headless || com.script)
		return;
	if (!dialogs_can_run_now()) {
		defer_message_dialog(type, title, text, NULL);
		return;
	}
	struct siril_dialog_data *args = calloc(1, sizeof(struct siril_dialog_data));

	args->parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(args->parent)) {
		message_dialog_init_statics();
		args->parent = msg_control_window;
	}
	strip_last_ret_char(title);
	strip_last_ret_char(text);

	args->primary_text = title;
	args->secondary_text = text;
	args->data = NULL;
	args->type = type;
	show_modal_dialog(args);
}

gboolean siril_message_dialog_idle(gpointer p) {
	struct message_data *data = (struct message_data *) p;
	siril_message_dialog(data->type, data->title, data->text);
	free(data->title);
	free(data->text);
	free(data);
	return FALSE;
}

void queue_message_dialog(GtkMessageType type, const char *title, const char *text) {
	if (com.headless || com.script)
		return;
	struct message_data *data = calloc(1, sizeof(struct message_data));
	data->type = type;
	data->title = strdup(title);
	data->text = strdup(text);
	g_idle_add(siril_message_dialog_idle, data);
}

void queue_error_message_dialog(const char *title, const char *text) {
	queue_message_dialog(GTK_MESSAGE_ERROR, title, text);
}

void queue_warning_message_dialog(const char *title, const char *text) {
	queue_message_dialog(GTK_MESSAGE_WARNING, title, text);
}

void siril_data_dialog(GtkMessageType type, char *title, char *text, gchar *data) {
	(void)type;
	if (com.headless || com.script)
		return;
	if (!dialogs_can_run_now()) {
		defer_message_dialog(type, title, text, data);
		return;
	}
	struct siril_dialog_data *args = calloc(1, sizeof(struct siril_dialog_data));

	args->parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(args->parent)) {
		message_dialog_init_statics();
		args->parent = msg_control_window;
	}
	strip_last_ret_char(title);
	strip_last_ret_char(text);

	args->primary_text = title;
	args->secondary_text = text;
	args->data = data;
	args->type = type;
	show_modal_dialog(args);
}

static gboolean siril_confirm_dialog_internal(gchar *title, gchar *msg, gchar *button_accept, gboolean checkbutton, gboolean *user_data) {
	if (!dialogs_can_run_now()) {
		/* Cannot run a modal nested loop before the main window is mapped
		 * without risking a session-wide grab; answer the safe default. */
		g_warning("Confirm dialog requested during startup ('%s'); returning cancel", title ? title : "");
		if (user_data)
			*user_data = FALSE;
		return FALSE;
	}
	GtkWindow *parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}

	strip_last_ret_char(title);
	strip_last_ret_char(msg);

	if (checkbutton) {
		/* GtkAlertDialog has no extra-widget API, so the
		 * "do not show again" variant uses a custom window. */
		gboolean check_value = FALSE;
		int r = run_custom_message_window(parent, title, msg, NULL,
				button_accept, TRUE, &check_value, FALSE);
		if (user_data)
			*user_data = (r == 1) ? check_value : FALSE;
		return r == 1;
	}

	GtkAlertDialog *ad = gtk_alert_dialog_new("%s", title ? title : "");
	if (msg)
		gtk_alert_dialog_set_detail(ad, msg);
	const char *btns[] = { _("_Cancel"), button_accept ? button_accept : _("_OK"), NULL };
	gtk_alert_dialog_set_buttons(ad, btns);
	gtk_alert_dialog_set_default_button(ad, 1);
	gtk_alert_dialog_set_cancel_button (ad, 0);

	int r = alert_choose_sync(ad, parent);
	g_object_unref(ad);

	if (user_data)
		*user_data = FALSE;
	return r == 1;
}

gboolean siril_confirm_dialog(gchar *title, gchar *msg, gchar *button_accept) {
	return siril_confirm_dialog_internal(title, msg, button_accept, FALSE, NULL);
}

/* Three-button alert: "Cancel", choice A, choice B.  Returns 0 (cancel /
 * dialog dismissed), 1 (choice A picked), or 2 (choice B picked).
 * Default focus is choice B (the data-preserving option, by convention);
 * Cancel is wired to the close button. */
int siril_three_button_dialog(gchar *title, gchar *msg,
                              gchar *button_a, gchar *button_b) {
	GtkWindow *parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}
	strip_last_ret_char(title);
	strip_last_ret_char(msg);

	GtkAlertDialog *ad = gtk_alert_dialog_new("%s", title ? title : "");
	if (msg) gtk_alert_dialog_set_detail(ad, msg);
	const char *btns[] = {
		_("_Cancel"),
		button_a ? button_a : _("Option A"),
		button_b ? button_b : _("Option B"),
		NULL
	};
	gtk_alert_dialog_set_buttons(ad, btns);
	gtk_alert_dialog_set_default_button(ad, 2);   /* B is the preserve-data default */
	gtk_alert_dialog_set_cancel_button(ad, 0);

	int r = alert_choose_sync(ad, parent);
	g_object_unref(ad);
	if (r < 0 || r > 2) r = 0;  /* dismissed / error → treat as Cancel */
	return r;
}

/* Same as siril_confirm_dialog, but embeds an AVI Bayer-pattern dropdown in
 * a custom modal window (GTK4 has no gtk_dialog_run / GtkDialog content-area
 * append idiom). On Accept, *avi_bayer_pattern receives the selected
 * enum mpp_avi_bayer value (0..5; 0 = Auto). Runs a nested main loop, the
 * same synchronous pattern as run_custom_message_window. */
gboolean siril_confirm_dialog_with_avi_bayer(gchar *title, gchar *msg,
		gchar *button_accept, int *avi_bayer_pattern) {
	if (com.headless || com.script)
		return FALSE;

	GtkWindow *parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}
	strip_last_ret_char(title);
	strip_last_ret_char(msg);

	struct custom_dlg_state st = { g_main_loop_new(NULL, FALSE), 0, NULL, FALSE };

	GtkWidget *win = gtk_window_new();
	gtk_window_set_modal(GTK_WINDOW(win), TRUE);
	gtk_window_set_destroy_with_parent(GTK_WINDOW(win), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(win), parent);
	gtk_window_set_title(GTK_WINDOW(win), title ? title : "");
	gtk_window_set_default_size(GTK_WINDOW(win), 480, -1);

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
	gtk_widget_set_margin_start(vbox, 18);
	gtk_widget_set_margin_end(vbox, 18);
	gtk_widget_set_margin_top(vbox, 18);
	gtk_widget_set_margin_bottom(vbox, 18);
	gtk_window_set_child(GTK_WINDOW(win), vbox);

	GtkWidget *primary = gtk_label_new(NULL);
	gchar *primary_markup = g_markup_printf_escaped("<big><b>%s</b></big>", title ? title : "");
	gtk_label_set_markup(GTK_LABEL(primary), primary_markup);
	g_free(primary_markup);
	gtk_label_set_xalign(GTK_LABEL(primary), 0);
	gtk_label_set_wrap(GTK_LABEL(primary), TRUE);
	gtk_box_append(GTK_BOX(vbox), primary);

	if (msg) {
		GtkWidget *sec = gtk_label_new(msg);
		gtk_label_set_xalign(GTK_LABEL(sec), 0);
		gtk_label_set_wrap(GTK_LABEL(sec), TRUE);
		gtk_box_append(GTK_BOX(vbox), sec);
	}

	/* Bayer-pattern row: label + dropdown. Items mirror enum mpp_avi_bayer
	 * ordering so the selected index is the persisted value. */
	const char *patterns[] = { N_("Auto"), N_("None (mono)"), "RGGB", "BGGR",
	                           "GBRG", "GRBG", NULL };
	GtkWidget *hbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	GtkWidget *label = gtk_label_new(_("AVI Bayer pattern:"));
	GtkWidget *dropdown = gtk_drop_down_new_from_strings(patterns);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(dropdown), 0);
	gtk_widget_set_tooltip_text(dropdown,
		_("AVI containers carry no Bayer marker. Pick the camera's "
		  "Bayer pattern to stamp it onto the converted SER file "
		  "(or leave Auto for no override)."));
	gtk_box_append(GTK_BOX(hbox), label);
	gtk_box_append(GTK_BOX(hbox), dropdown);
	gtk_box_append(GTK_BOX(vbox), hbox);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	gtk_box_append(GTK_BOX(vbox), bbox);

	GtkWidget *btn_cancel = gtk_button_new_with_mnemonic(_("_Cancel"));
	gtk_box_append(GTK_BOX(bbox), btn_cancel);
	g_signal_connect(btn_cancel, "clicked", G_CALLBACK(custom_dlg_cancel_cb), &st);

	GtkWidget *btn_accept = gtk_button_new_with_mnemonic(button_accept ? button_accept : _("_OK"));
	gtk_widget_add_css_class(btn_accept, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), btn_accept);
	g_signal_connect(btn_accept, "clicked", G_CALLBACK(custom_dlg_accept_cb), &st);
	gtk_window_set_default_widget(GTK_WINDOW(win), btn_accept);

	g_signal_connect(win, "close-request", G_CALLBACK(custom_dlg_close_request_cb), &st);

	raise_parent_if_backgrounded(parent);
	gtk_window_present(GTK_WINDOW(win));
	g_main_loop_run(st.loop);
	g_main_loop_unref(st.loop);

	if (st.result == 1 && avi_bayer_pattern) {
		const guint v = gtk_drop_down_get_selected(GTK_DROP_DOWN(dropdown));
		*avi_bayer_pattern = (v <= 5) ? (int) v : 0;
	}

	gtk_window_destroy(GTK_WINDOW(win));
	return st.result == 1;
}

struct confirm_dialog_data {
    gchar *title;
    gchar *msg;
    gchar *button_accept;
    gboolean result;
};

static gboolean confirm_dialog_idle(gpointer arg) {
    struct confirm_dialog_data *data = (struct confirm_dialog_data *)arg;
    data->result = siril_confirm_dialog(data->title, data->msg, data->button_accept);
    return FALSE;
}

gboolean siril_confirm_dialog_async(gchar *title, gchar *msg, gchar *button_accept) {
    struct confirm_dialog_data data;
    data.title = title;
    data.msg = msg;
    data.button_accept = button_accept;
    data.result = FALSE;

    execute_idle_and_wait_for_it(confirm_dialog_idle, &data);

    return data.result;
}

struct script_run_dialog_data {
	const gchar *detail;
	gboolean result;
};

static gboolean script_run_dialog_idle(gpointer p) {
	struct script_run_dialog_data *d = p;
	if (!dialogs_can_run_now())
		return FALSE;   /* nobody can answer yet: no */
	GtkWindow *parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}
	gchar *text = g_markup_escape_text(
		_("To update the image, Siril has to run the script below again. "
		  "The history of the image names it, so if the image came from "
		  "someone else, they chose the script and its arguments.\n\n"
		  "It runs with your full permissions: it can read, change and delete "
		  "your files. Only agree if you know this script.\n\n"
		  "Your answer covers all the steps listed, until the image is closed."), -1);
	d->result = run_custom_message_window(parent, _("Run a script from the history?"),
			text, d->detail, _("_Run the script"), FALSE, NULL, TRUE) == 1;
	g_free(text);
	return FALSE;
}

/* Not for siril_confirm_dialog(): Enter and Escape must both mean no here. */
gboolean siril_confirm_script_run_dialog(const gchar *detail) {
	struct script_run_dialog_data d = { detail, FALSE };
	execute_idle_and_wait_for_it(script_run_dialog_idle, &d);
	return d.result;
}

/* The undo state of an operation could not be saved.  Abort is button 0 —
 * the default and what Escape/close give — because it is the one choice
 * that changes nothing. */
struct undo_failed_dialog_data {
	const gchar *what;
	int result;
};

static gboolean undo_failed_dialog_idle(gpointer p) {
	struct undo_failed_dialog_data *d = p;
	GtkWindow *parent = siril_get_active_window();
	if (!GTK_IS_WINDOW(parent)) {
		message_dialog_init_statics();
		parent = msg_control_window;
	}
	GtkAlertDialog *ad = gtk_alert_dialog_new(_("The undo state could not be saved"));
	gchar *detail = g_strdup_printf(
		_("%s cannot be undone if it goes ahead: its starting state could not "
		  "be written to the swap directory (it may be full).\n\n"
		  "Abort to leave the image unchanged."), d->what);
	gtk_alert_dialog_set_detail(ad, detail);
	g_free(detail);
	const char *btns[] = { _("_Abort"), _("Continue _without undo"),
	                       _("Continue and _don't ask again"), NULL };
	gtk_alert_dialog_set_buttons(ad, btns);
	gtk_alert_dialog_set_default_button(ad, 0);
	gtk_alert_dialog_set_cancel_button(ad, 0);
	int r = alert_choose_sync(ad, parent);
	g_object_unref(ad);
	d->result = (r == 1) ? UNDO_FAIL_CONTINUE
	          : (r == 2) ? UNDO_FAIL_CONTINUE_ALWAYS
	                     : UNDO_FAIL_ABORT;
	return FALSE;
}

int siril_undo_save_failed_dialog(const gchar *what) {
	struct undo_failed_dialog_data d = { what, UNDO_FAIL_ABORT };
	execute_idle_and_wait_for_it(undo_failed_dialog_idle, &d);
	return d.result;
}

gboolean siril_confirm_dialog_and_remember(gchar *title, gchar *msg, gchar *button_accept, gboolean *user_data) {
	return siril_confirm_dialog_internal(title, msg, button_accept, TRUE, user_data);
}

struct message_dialog_modal_data {
	GtkMessageType type;
	gchar *title;
	gchar *msg;
};

static gboolean message_dialog_modal_idle(gpointer arg) {
	struct message_dialog_modal_data *data = (struct message_dialog_modal_data *)arg;
	siril_message_dialog(data->type, data->title, data->msg);
	return FALSE;
}

/* Blocks the calling (worker) thread until the user dismisses the dialog,
 * by running siril_message_dialog() — which already spins its own nested
 * GMainLoop while shown — inside execute_idle_and_wait_for_it(). */
void siril_message_dialog_modal(GtkMessageType type, gchar *title, gchar *msg) {
	struct message_dialog_modal_data data = { type, title, msg };
	execute_idle_and_wait_for_it(message_dialog_modal_idle, &data);
}
