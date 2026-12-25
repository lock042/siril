#ifndef SRC_FILTERS_REMIXER_H_
#include <gtk/gtk.h>
#define SRC_FILTERS_REMIXER_H_

gboolean on_remix_close_clicked(GtkButton *button, gpointer user_data); // callback needed
int toggle_remixer_window_visibility(void);
void remixer_image_closed(void);


#endif /* SRC_FILTERS_REMIXER_H_ */
