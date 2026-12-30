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

#ifndef SRC_CORE_NDE_NDE_DUPLICATE_H_
#define SRC_CORE_NDE_NDE_DUPLICATE_H_

#include <glib.h>

#include "core/nde/nde_history.h"

/* Duplicated layers.
 *
 * The step layer.duplicate is the first one of a duplicate.  It is no step of
 * its chain: this starts, as that of any other layer, from the stored state
 * before its first own step.  If the duplicate is LINKED, the step has pins on
 * its source: "source", the layer, and "source_lmask" and "source_pmask", its
 * masks, if the history knows them.  The parameters "lmask" and "pmask" are the
 * items that these masks are in the duplicate.  The place of the step in the
 * history says which steps of the source are before the duplication; the record
 * in the pin is for the graph only.
 *
 * What a linked duplicate starts from is the state of its source at this place.
 * If an edit, an undo or a redo changes that, the starting state is replaced and
 * the duplicate is made again from it (nde_trial.h).  Separating a duplicate
 * removes the pins and nothing else. */

/** The pin of @rec on the source, NULL if it is not the step of a linked duplicate. */
const nde_pin *nde_duplicate_source(const nde_record *rec);

/** If @mask_item is a mask of the linked duplicate that @rec made: the pin on
 *  the mask of the source that it is a copy of, else NULL. */
const nde_pin *nde_duplicate_mask_source(const nde_record *rec, gint mask_item);

/** The mask of the duplicate, as recorded, 0 if there is none. */
gint nde_duplicate_mask_item(const nde_record *rec, gboolean lmask);

/** The layer that @item_id is linked to, 0 if it is not linked. */
gint nde_duplicate_linked_to(gint item_id);

/** Separate the duplicate @item_id.  FALSE if it is not linked. */
gboolean nde_duplicate_unlink(gint item_id);

/** The layer @item_id is no longer there: separate its duplicates, and say so. */
void nde_duplicate_source_gone(gint item_id);

#endif /* SRC_CORE_NDE_NDE_DUPLICATE_H_ */
