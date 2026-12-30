/*
 * This file is part of Siril, an astronomy image processor.
 *
 * Per-operation descriptors: the single source of truth for the generic
 * image-processing framework.  See op_descriptor.h for the design rationale.
 */

#include "core/op_descriptor.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/siril.h"
#include "core/siril_log.h"

gboolean op_descriptor_refuses(const op_descriptor *op, gconstpointer user) {
	gchar *why = op->check ? op->check(user) : NULL;
	if (!why)
		return FALSE;
	siril_log_error("%s\n", why);
	g_free(why);
	return TRUE;
}

/* Fill args fields from args->op, if set.  Called at the top of
 * generic_image_worker before any of the affected fields are read.  When
 * args->op is NULL (an un-migrated site) this is a no-op and the worker behaves
 * exactly as before. */
void op_descriptor_fill_img_args(struct generic_img_args *args) {
	if (!args->op)
		return;
	const op_descriptor *op = args->op;
	g_assert(op->image_hook != NULL);
	/* Setting both a descriptor and a per-site hook/log_hook is a programming
	 * error: migrated sites hand these to the descriptor exclusively. */
	g_assert(args->image_hook == NULL);
	g_assert(args->log_hook == NULL);
	args->image_hook = op->image_hook;
	args->log_hook = op->log_hook;             /* may be NULL */
	if (!args->description)
		args->description = _(op->description); /* site may pre-set to override */
	if (args->mem_ratio == 0.0f)
		args->mem_ratio = op->mem_ratio;       /* 0 in args means "use default" */
	if (op->flags & OP_GEOMETRY_CHANGING)
		args->geometry_changing = TRUE;        /* was per-site; descriptor owns it now */
	if (args->mask_aware)
		g_warn_if_fail(op->flags & OP_MASK_CAPABLE);
}

void op_descriptor_fill_mask_args(struct generic_mask_args *args) {
	if (!args->op)
		return;
	const op_descriptor *op = args->op;
	g_assert(op->mask_hook != NULL);
	g_assert(args->mask_hook == NULL);
	g_assert(args->log_hook == NULL);
	args->mask_hook = op->mask_hook;
	args->log_hook = op->log_hook;             /* may be NULL */
	if (!args->description)
		args->description = _(op->description);
	if (args->mem_ratio == 0.0f)
		args->mem_ratio = op->mem_ratio;
}

void op_descriptor_fill_layer_args(struct generic_layer_args *args) {
	if (!args->op)
		return;
	const op_descriptor *op = args->op;
	g_assert(op->layer_hook != NULL);
	g_assert(args->layer_hook == NULL);
	g_assert(args->log_hook == NULL);
	args->layer_hook = op->layer_hook;
	args->log_hook = op->log_hook;             /* may be NULL */
	if (!args->description)
		args->description = _(op->description);
	if (args->mem_ratio == 0.0f)
		args->mem_ratio = op->mem_ratio;
}

/* ---------------------------------------------------------------------------
 * Registry — every descriptor in the codebase.  The array is generated from
 * the single canonical list in op_descriptors.def (the same list that produces
 * the extern declarations in op_descriptors.h), so it can never drift.  Ordered
 * by id; op_descriptor_all() enumerates it (unit test today, NDE by-id registry
 * later).
 * ------------------------------------------------------------------------- */
static const op_descriptor *const descriptors[] = {
#define OP_DESC(name) &name,
#include "core/op_descriptors.def"
#undef OP_DESC
	NULL
};

const op_descriptor *const *op_descriptor_all(size_t *count) {
	/* -1 for the trailing NULL sentinel */
	if (count)
		*count = (sizeof(descriptors) / sizeof(descriptors[0])) - 1;
	return descriptors;
}

const op_descriptor *op_descriptor_by_id(const char *id) {
	static GHashTable *by_id;
	static gsize once;
	if (!id)
		return NULL;
	if (g_once_init_enter(&once)) {
		GHashTable *table = g_hash_table_new(g_str_hash, g_str_equal);
		for (const op_descriptor *const *p = descriptors; *p; p++)
			g_hash_table_insert(table, (gpointer)(*p)->id, (gpointer)*p);
		by_id = table;
		g_once_init_leave(&once, 1);
	}
	return g_hash_table_lookup(by_id, id);
}
