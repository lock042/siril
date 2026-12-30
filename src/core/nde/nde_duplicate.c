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

/* Duplicated layers and what they are linked to: see nde_duplicate.h. */

#include "core/nde/nde_duplicate.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_flis.h"

const nde_pin *nde_duplicate_source(const nde_record *rec) {
	return rec && !g_strcmp0(rec->op_id, "layer.duplicate") ? nde_record_input(rec, "source") : NULL;
}

gint nde_duplicate_mask_item(const nde_record *rec, gboolean lmask) {
	GHashTable *kv = nde_kv_parse(rec->params);
	gint64 item = 0;
	nde_kv_get_int(kv, lmask ? "lmask" : "pmask", &item);
	g_hash_table_unref(kv);
	return (gint)item;
}

const nde_pin *nde_duplicate_mask_source(const nde_record *rec, gint mask_item) {
	if (mask_item <= 0 || !nde_duplicate_source(rec))
		return NULL;
	if (nde_duplicate_mask_item(rec, TRUE) == mask_item)
		return nde_record_input(rec, "source_lmask");
	if (nde_duplicate_mask_item(rec, FALSE) == mask_item)
		return nde_record_input(rec, "source_pmask");
	return NULL;
}

gint nde_duplicate_linked_to(gint item_id) {
	GPtrArray *log = nde_history_snapshot(NULL);
	gint source = 0;
	for (guint i = 0; log && i < log->len && !source; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		const nde_pin *pin = rec->target_item_id == item_id ? nde_duplicate_source(rec) : NULL;
		if (pin)
			source = pin->item_id;
	}
	if (log)
		g_ptr_array_unref(log);
	return source;
}

/* Separate the duplicate @item_id, or if it is 0 those of @source */
static guint unlink_duplicates(gint item_id, gint source) {
	GPtrArray *log = nde_history_snapshot(NULL);
	guint n = 0;
	for (guint i = 0; log && i < log->len; i++) {
		const nde_record *rec = g_ptr_array_index(log, i);
		const nde_pin *pin = nde_duplicate_source(rec);
		if (!pin || (item_id ? rec->target_item_id != item_id : pin->item_id != source))
			continue;
		nde_history_drop_inputs(rec->record_id, NULL);
		n++;
		const flis_layer_t *lay = flis_layer_get_by_id(rec->target_item_id);
		if (source && lay)
			siril_log_message(_("Layer '%s' was linked to a layer that is no longer there: it is separate now\n"),
			                  lay->layer_name ? lay->layer_name : "?");
	}
	if (log)
		g_ptr_array_unref(log);
	return n;
}

gboolean nde_duplicate_unlink(gint item_id) {
	return item_id > 0 && unlink_duplicates(item_id, 0) > 0;
}

void nde_duplicate_source_gone(gint item_id) {
	if (item_id > 0)
		unlink_duplicates(0, item_id);
}
