#ifndef SRC_GUI_SCNR_H_
#define SRC_GUI_SCNR_H_

#include <glib.h>

/* Open the dialog in amend mode for history record @record_id
 * (nde_editors registry, convergence C5). */
gboolean scnr_open_amend(gint64 record_id);
void apply_scnr_cancel(void);

#endif /* SRC_GUI_SCNR_H_ */
