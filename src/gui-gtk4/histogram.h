#ifndef _HIST_H_
#include <gtk/gtk.h>
#define _HIST_H_

#include "filters/ght.h"
#include "filters/mtf.h"
#include "gui-gtk4/histogram_utils.h"

#define NO_STRETCH_SET_YET 0
#define HISTO_STRETCH 1
#define GHT_STRETCH 2

/* struct mtf_data is defined in filters/mtf.h (included above) */
/* struct ght_data  is defined in filters/ght.h  (included above) */

typedef enum {
	SCALE_LOW,
	SCALE_MID,
	SCALE_HI
} ScaleType;

struct mtf_data* create_mtf_data();
struct ght_data* create_ght_data();
void destroy_mtf_data(void *args);
void destroy_ght_data(void *args);

gchar *invmtf_log_hook(gpointer p, log_hook_detail detail);
gchar *mtf_log_hook(gpointer p, log_hook_detail detail);
gchar *ght_log_hook(gpointer p, log_hook_detail detail);

int invmtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
int mtf_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
int ght_single_image_hook(struct generic_img_args *args, fits *fit, int threads);
gboolean mtf_single_image_idle(gpointer p);
gboolean ght_single_image_idle(gpointer p);

void histo_change_between_roi_and_image();
void update_gfit_histogram_if_needed();
void refresh_histogram_if_visible();
void histogram_active_layer_changed(void);
void histogram_icc_changed(void);
void apply_histo_cancel();
void toggle_histogram_window_visibility(int _invocation);

/* Open the dialog in amend mode for a history record (nde_editors registry,
 * convergence C5).  MTF edits a stretch.mtf record; GHS a stretch.ghs one. */
gboolean histogram_mtf_open_amend(gint64 record_id);
gboolean histogram_ghs_open_amend(gint64 record_id);

gboolean on_button_histo_close_clicked(GtkButton *button, gpointer user_data); // callback needed

void on_histoMidEntry_changed(GtkEditable *editable, gpointer user_data);
void on_histoShadEntry_changed(GtkEditable *editable, gpointer user_data);
void on_histoHighEntry_changed(GtkEditable *editable, gpointer user_data);
void on_histo_toggled(GtkToggleButton *togglebutton, gpointer user_data);

#endif
