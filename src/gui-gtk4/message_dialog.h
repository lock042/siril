#ifndef SRC_MESSAGE_DIALOG_H_
#include <gtk/gtk.h>
#define SRC_MESSAGE_DIALOG_H_

struct siril_dialog_data {
	GtkWindow *parent;
	GtkMessageType type;
	gchar *data;
	const char *primary_text;
	const char *secondary_text;
	gpointer user_data;
};

struct message_data {
	GtkMessageType type;
	char *title;
	char *text;
};

gboolean siril_message_dialog_idle(gpointer p);
void siril_message_dialog(GtkMessageType type, char *title, char *text);
/* Same as siril_message_dialog(), but callable from a worker thread: it
 * dispatches to the main thread and blocks the caller until the dialog is
 * dismissed (same pattern as siril_confirm_dialog_async()). */
void siril_message_dialog_modal(GtkMessageType type, gchar *title, gchar *msg);
void queue_message_dialog(GtkMessageType type, const char *title, const char *text);
void queue_error_message_dialog(const char *title, const char *text);
void queue_warning_message_dialog(const char *title, const char *text);
void siril_data_dialog(GtkMessageType type, char *title, char *text, gchar *data);
gboolean siril_confirm_dialog(gchar *title, gchar *msg, gchar *button_accept);
gboolean siril_confirm_dialog_and_remember(gchar *title, gchar *msg, gchar *button_accept, gboolean *user_data);
gboolean siril_confirm_data_dialog(GtkMessageType type, char *title, char *text, gchar *button_accept, gchar *data);
gboolean siril_confirm_dialog_async(gchar *title, gchar *msg, gchar *button_accept);
/* Abort / continue without undo / continue and don't ask again, as an
 * undo_fail_answer (core/gui_iface.h).  Callable from worker threads. */
gboolean siril_confirm_script_run_dialog(const gchar *detail);
int siril_undo_save_failed_dialog(const gchar *what);

/* Three-button alert: 0 = Cancel/dismissed, 1 = button_a, 2 = button_b.
 * Default button is B (preserve-data convention); Escape / close → Cancel. */
int siril_three_button_dialog(gchar *title, gchar *msg,
                              gchar *button_a, gchar *button_b);

/* Same as siril_confirm_dialog, but also embeds an AVI Bayer-pattern
 * dropdown. On Accept, fills *avi_bayer_pattern with an `enum mpp_avi_bayer`
 * value (0..5; 0 = Auto). */
gboolean siril_confirm_dialog_with_avi_bayer(gchar *title, gchar *msg,
		gchar *button_accept, int *avi_bayer_pattern);
#endif
