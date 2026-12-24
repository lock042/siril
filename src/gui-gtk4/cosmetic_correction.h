#ifndef SRC_GUI_COSMETIC_CORRECTION_H_
#define SRC_GUI_COSMETIC_CORRECTION_H_

#include <glib.h>

/* Open the dialog in amend mode for history record @record_id
 * (nde_editors registry, convergence C5b). */
gboolean cosmetic_open_amend(gint64 record_id);
/* Leave the edition of a history step, if any, without changing it */
void cosmetic_end_amend(void);

#endif /* SRC_GUI_COSMETIC_CORRECTION_H_ */
