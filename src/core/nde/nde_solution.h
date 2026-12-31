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
#ifndef _NDE_SOLUTION_H_
#define _NDE_SOLUTION_H_

#include <glib.h>
#include "core/siril.h"
#include "core/nde/nde_snapstore.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The plate solution of an image whose history is edited.  Solving is no step of the
 * history: the image keeps the solution that it has, and if the edit changes the
 * geometry, the solution moves with the pixels.  How they move is taken from the steps
 * only, nothing is calculated with pixels for it. */

/** What the geometry steps of an image do to the place of its pixels. */
typedef struct {
	gboolean   valid;        /* FALSE: this could not be found out */
	gint       item_id;      /* where it begins: the start of this item, or */
	gint64     record_id;    /* the stored result of this step, if not 0 */
	Homography H;            /* from there, in the coordinates of reframe_wcs() */
	guint      rx, ry;       /* the size at the end, 0: not known */
	gboolean   dropped;      /* a resampling removed the solution */
	gboolean   costly;       /* not valid only because @work was FALSE */
	fits      *start;        /* the solution there, no pixels; NULL: not known */
} nde_path;

/** The geometry of @item_id before the step number @before of @log.  @work: as far as it
 *  depends on the pixels (registrations that have to be done again, places of merged
 *  layers), calculate it; the calling thread must see @log then.  Clear it with
 *  nde_path_clear(). */
void nde_path_get(nde_path *p, const GPtrArray *log, guint before, gint item_id, gboolean work);
void nde_path_clear(nde_path *p);

/** The same from an image of @rx x @ry before the step number @from to the end of @log, without
 *  calculating with pixels; it has no start. */
void nde_path_from(nde_path *p, const GPtrArray *log, guint from, gint item_id, guint rx, guint ry);
/** From the end of @p to where it begins.  FALSE if that is not known. */
gboolean nde_path_back(const nde_path *p, Homography *H);

/** What @item_id was made from, before the step number @before of @log: the linked
 *  duplication or the merge and its number, NULL if it is not made from another image. */
const struct nde_record *nde_item_origin(const GPtrArray *log, guint before, gint item_id, guint *where);

/** Did @step, one of a script, move the pixels of the image, or can it have done it, without
 *  telling how? */
gboolean nde_step_moves_somehow(const struct nde_record *step);

/** Is @solution (NULL: none) the one that the start of @p leads to?  FALSE too if
 *  that is not known. */
gboolean nde_path_leads_to(const nde_path *p, const struct wcsprm *solution);

/** What moves a solution from the end of @from to the end of @to.  FALSE if they do not
 *  begin at the same place. */
gboolean nde_path_change(const nde_path *from, const nde_path *to, Homography *H);

/** The parameters of an opaque step of a script, NULL if there is nothing to say: @geometry,
 *  it changed the size or the place (@only_moved: only that of the layer on the canvas); @was
 *  and @is, the image before and after it.
 *  To be called before the step is in the history.  Heap string. */
gchar *nde_script_step_params(gint item_id, gboolean geometry, gboolean only_moved,
                              const nde_header *was, const nde_header *is);

/** For the parameters of a script that can be repeated: it only wrote pixels of another size. */
void nde_script_step_resizes(GString *kv, guint rx_was, guint ry_was, guint rx, guint ry);

/** Is @step, opaque, one that got an image which had been solved again before it?  Its
 *  result has that solution, the steps before it do not. */
gboolean nde_step_of_solved_again(const struct nde_record *step);

#ifdef __cplusplus
}
#endif

#endif
