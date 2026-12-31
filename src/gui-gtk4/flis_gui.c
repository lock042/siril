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
 */

/*
 * flis_gui.c — FLIS layers panel.  Stage 4 §4.1 + §4.2.
 *
 * Organisation:
 *   • Row-model GObject (FlisRowItem) — wraps either a flis_layer_t* or
 *     flis_group_t* so a single GListStore can drive the GtkListView.
 *   • struct flis_panel — singleton holding every widget pointer the
 *     refresh path needs to touch.  Allocated lazily on first show.
 *   • Build helpers — one per major section (toolbar, list, property
 *     panel, mask sub-frame, context menu).  Each appends to the
 *     panel struct and registers its own signal handlers.
 *   • Refresh — rebuild the GListStore from com.uniq state and sync
 *     property widgets to the currently-selected layer.
 *   • Action handlers — every widget signal routes through a
 *     dispatch_op() helper that builds a generic_layer_args, sets
 *     invalidate_flags appropriately (per §3.4), and submits to
 *     generic_layer_worker.
 *
 * Why procedural: the layer list and property panel morph with
 * selection (no layer / single layer / group), the mask sub-frame
 * appears/disappears based on whether the layer has an lmask, and the
 * tint frame's sensitivity flips with mono/RGB.  Driving all that from
 * a static .ui file would require either layering signals onto
 * GtkBuilder templates with substantial code-side rewiring, or
 * embedding so many runtime widget swaps that the static description
 * adds little.  Construction and refresh stay co-located here.
 */

#include <float.h>
#include <math.h>

#include "algos/geometry.h"                /* verbose_rotate_image for canvas dialog */
#include "core/gui_iface.h"
#include "core/initfile.h"                 /* writeinitfile — persist "don't ask again" */
#include "core/nde/nde_composite.h"    /* the composite node's own editor */
#include "core/nde/nde_compositing.h"  /* nde_compositing_is_op */
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_graph.h"    /* nodes + edges behind the per-item step lists */
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"    /* joint records route to their own graph node */
#include "core/nde/nde_op_class.h"     /* one question per family */
#include "core/nde/nde_replay.h"   /* nde_record_amendable/deletable, amend/delete_start */
#include "core/op_descriptor.h" /* op_descriptor_by_id for the edit round-trip check */
#include "core/processing.h"
#include "core/proto.h"          /* gui_function */
#include "core/siril.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "gui-gtk4/callbacks.h"            /* set_GUI_CWD (header bar refresh) */
#include "gui-gtk4/file_browser.h"  /* SirilFileBrowser: the chooser with the preview */
#include "gui-gtk4/flis_gui.h"
#include "gui-gtk4/gui_state.h"            /* gui.flis_layer_dragging */
#include "gui-gtk4/image_interactions.h"   /* mouse_status, MOUSE_ACTION_FLIS_DRAG_LAYER */
#include "gui-gtk4/masks_gui.h"            /* masks_gui_refresh_target_combos */
#include "gui-gtk4/message_dialog.h"       /* siril_confirm_dialog */
#include "gui-gtk4/nde_editors.h"
#include "gui-gtk4/nde_graph_view.h"   /* the container that places them (#61) */
#include "gui-gtk4/open_dialog.h"   /* FITS_EXTENSIONS */
#include "gui-gtk4/utils.h"                /* siril_toggle_*, siril_drop_down_* */
#include "io/image_format_flis.h"
#include "io/single_image.h"
#include "registration/flis_register.h"    /* flis_register_layers primitive */

extern GtkWidget *lookup_widget(const gchar *widget_name);
extern gboolean is_current_image_flis(void);

/* =========================================================================
 * Row model: one GObject per layer or group, suitable for GListStore.
 * The model is reset on every refresh — layers / groups themselves are
 * borrowed pointers (lifetime owned by com.uniq).
 * ========================================================================= */

#define FLIS_ROW_KIND_LAYER  0
#define FLIS_ROW_KIND_GROUP  1
/* Not a row kind: g_panel->selected_kind marker for "more than one row
 * selected" (GtkMultiSelection).  Single-target flows treat it like no
 * selection; the multi-aware ones (Move to group) read the id list. */
#define FLIS_SEL_MULTI      (-2)

/* Set by the panel's Add-Layer / Duplicate handlers; consumed by the next
 * refresh_panel(), which then selects the freshly-added (= active) layer's
 * row instead of restoring the previous selection. */
static gboolean pending_select_new_layer = FALSE;
/* A plain FITS shown as the single layer it would become.  There is no
 * flis_layer_t behind it — the panel reads gfit directly — so row_layer()
 * and row_group() both return NULL for it, and everything that asks "which
 * layer is selected" keeps answering "none", which is the truth until the
 * image is promoted. */
#define FLIS_ROW_KIND_PLAIN  2

#define FLIS_TYPE_ROW_ITEM (flis_row_item_get_type())
G_DECLARE_FINAL_TYPE(FlisRowItem, flis_row_item, FLIS, ROW_ITEM, GObject)

struct _FlisRowItem {
	GObject parent_instance;
	int   kind;          /* FLIS_ROW_KIND_LAYER / _GROUP / _PLAIN */
	gint  item_id;       /* layer or group item_id (look up live each access) */
	int   indent_level;  /* 0 = flat row, 1 = grouped-layer (indent for hierarchy) */
};

G_DEFINE_TYPE(FlisRowItem, flis_row_item, G_TYPE_OBJECT)

static void flis_row_item_init       (FlisRowItem *self)       { (void)self; }
static void flis_row_item_class_init (FlisRowItemClass *klass) { (void)klass; }

static FlisRowItem *flis_row_item_new(int kind, gint item_id, int indent) {
	FlisRowItem *r = g_object_new(FLIS_TYPE_ROW_ITEM, NULL);
	r->kind         = kind;
	r->item_id      = item_id;
	r->indent_level = indent;
	return r;
}

/* Resolve the live layer/group from a row item.  Safe to call after
 * mutations — returns NULL if the item was removed in the interim. */
static flis_layer_t *row_layer(FlisRowItem *row) {
	if (!row || row->kind != FLIS_ROW_KIND_LAYER) return NULL;
	return flis_layer_get_by_id(row->item_id);
}
static flis_group_t *row_group(FlisRowItem *row) {
	if (!row || row->kind != FLIS_ROW_KIND_GROUP) return NULL;
	return flis_group_get_by_id(row->item_id);
}

/* ---- NdeHistRowItem: main-thread display mirror of one nde_record ------
 * Holds copied strings only (sketch §6a/§16): the bind path never touches
 * the canonical log, and the mirror survives records whose target layer
 * has since been deleted. */
#define NDE_TYPE_HIST_ROW_ITEM (nde_hist_row_item_get_type())
G_DECLARE_FINAL_TYPE(NdeHistRowItem, nde_hist_row_item, NDE, HIST_ROW_ITEM, GObject)

struct _NdeHistRowItem {
	GObject parent_instance;
	gchar   *badge;      /* "#7" (Tier B marked "#7·B") */
	gchar   *summary;
	gchar   *target;     /* layer name / "canvas" / "document" / "deleted layer" */
	gchar   *detail;     /* popover + tooltip text: what was done, in words */
	gchar   *brief;      /* the parameters on one line, shown dimmed on the row */
	gchar   *when;       /* "Applied <local date and time>" (NULL if unknown) */
	gchar   *tech;       /* record identity + raw parameters, for "Details" */
	gboolean dead;       /* beyond live_count (undone) → dimmed */
	/* Edit/Delete UI state (P3.D) — resolved at refresh from the snapshot. */
	gint64   record_id;
	gboolean amendable;  /* nde_record_amendable() — Tier A + deserializer */
	gboolean deletable;  /* nde_record_deletable() — not structural/compositing */
	gchar   *params;     /* raw kv blob copy (NULL when the record has none) */
	gchar   *op_id;      /* descriptor id — native-editor registry key (C4) */
	/* Phase-4 barrier freeze state (nde-phase4-plan.md P4.4), from the
	 * per-item chain verdicts computed once per distinct item in
	 * refresh_history — no per-row replay. */
	gboolean frozen;     /* at-or-before the item's last barrier (chain member) */
	gboolean barrier;    /* an opaque restart-point member */
	gboolean last_barrier;/* the most recent barrier: Edit off, Delete unlocks */
	/* Reorder state (C5): the adjacent CHAIN members of the same item (not the
	 * adjacent panel rows, which interleave other layers / structural records).
	 * record_id 0 means no such neighbour.  *_in_tail says the neighbour lies
	 * in the editable tail; in_tail says this row does. */
	gboolean in_tail;
	gint64   prev_member_id, next_member_id;
	gboolean prev_in_tail,  next_in_tail;
	/* The record's target item — drag-reorder is only valid between chain
	 * members of the SAME item. */
	gint     target_item_id;
	/* An item born of a merge has its origin composite as chain member 0, and
	 * it has to stay there: there is no state before it for anything else to
	 * run against (nde_replay.h). */
	gboolean is_origin;       /* this row IS that composite */
	gboolean prev_is_origin;  /* the member above it is */
};

G_DEFINE_TYPE(NdeHistRowItem, nde_hist_row_item, G_TYPE_OBJECT)

static void nde_hist_row_item_finalize(GObject *obj) {
	NdeHistRowItem *self = (NdeHistRowItem *)obj;
	g_free(self->badge);
	g_free(self->summary);
	g_free(self->target);
	g_free(self->detail);
	g_free(self->brief);
	g_free(self->when);
	g_free(self->tech);
	g_free(self->params);
	g_free(self->op_id);
	G_OBJECT_CLASS(nde_hist_row_item_parent_class)->finalize(obj);
}
static void nde_hist_row_item_class_init(NdeHistRowItemClass *klass) {
	G_OBJECT_CLASS(klass)->finalize = nde_hist_row_item_finalize;
}
static void nde_hist_row_item_init(NdeHistRowItem *self) { (void)self; }

/* =========================================================================
 * Panel singleton
 * ========================================================================= */

struct flis_panel {
	GtkWidget *window;

	/* Toolbar */
	GtkWidget *btn_add, *btn_remove, *btn_duplicate, *btn_group;
	GtkWidget *btn_drag, *btn_move_up, *btn_move_down;
	GtkWidget *btn_canvas;   /* opens the canvas properties dialog */
	GtkWidget *btn_menu;

	/* List */
	GListStore *list_store;         /* of FlisRowItem* */
	GtkMultiSelection *list_sel;
	GtkWidget *list_view;
	/* Drop zones over the top / bottom edge of the list.  Shown only while
	 * a row is being dragged. */
	GtkWidget *edge_drop_top;
	GtkWidget *edge_drop_bottom;
	GtkWidget *ctx_popover;         /* lazy; the row context menu */
	GSimpleActionGroup *actions;    /* the win.flis-* actions (owned) */

	/* Property panel */
	GtkWidget *prop_frame;
	GtkWidget *name_entry;
	GtkWidget *blend_dropdown;
	GtkWidget *opacity_scale;
	GtkWidget *opacity_spin;
	GtkAdjustment *opacity_adj;
	double opacity_shown;           /* the last value that was taken */

	/* Tint sub-frame */
	GtkWidget *tint_frame;
	GtkWidget *tint_check;
	GtkWidget *tint_color_btn;
	GtkWidget *tint_hint_label;

	/* Mask sub-frame */
	GtkWidget *mask_frame;
	GtkWidget *mask_status_btn;
	GtkWidget *mask_toggle_btn;
	GtkWidget *mask_move_btn;
	GtkWidget *mask_view_row;
	GtkWidget *mask_view_proc_radio;
	GtkWidget *mask_view_layer_radio;

	/* History section (NDE provenance, sketch §16) — a window of its own,
	 * raised from the header-bar clock button.  It began as a popover with
	 * an optional tear-off; the graph view retired that, since a graph two
	 * or three columns wide never fitted a popover and the tear-off had
	 * become the only place it was usable. */
	GtkWidget  *hist_content;       /* the content box */
	GtkWidget  *hist_win;           /* lazy; kept and reused across shows */
	GtkWidget  *hist_header;        /* step count line ("3 steps") */
	GtkWidget  *hist_scroller;      /* scrolled window holding the graph */
	GtkWidget  *hist_placeholder;   /* shown instead while there are no steps */
	GtkWidget  *hist_stale_revealer;
	GtkWidget  *hist_insert_revealer;   /* "inserting before step N" banner */
	GtkWidget  *hist_insert_label;
	GtkWidget  *hist_fits_hint;     /* plain-FITS: history is in-memory only */
	/* One NODE per history item, each holding that item's own ordered step
	 * list (design note §9.1).  A linear document has exactly one, so it
	 * looks like the single list this replaced. */
	GtkWidget  *hist_container;      /* vertical box of node frames */
	GPtrArray  *hist_nodes;          /* hist_node_ui*, rebuilt per refresh */
	GtkListItemFactory *hist_factory;/* shared by every node's list view */
	GtkWidget  *hist_popover;        /* lazy; parented to hist_container */
	GtkWidget  *hist_popover_title;  /* operation name */
	GtkWidget  *hist_popover_label;  /* what was done (capture summary, inputs) */
	GtkWidget  *hist_popover_when;   /* local date and time */
	GtkWidget  *hist_popover_expander;/* "Details" — collapsed on every show */
	GtkWidget  *hist_popover_tech;   /* record identity + raw parameters */
	GtkWidget  *hist_popover_actions;/* the button row; sets the window's minimum width */
	GtkWidget  *hist_edit_btn;       /* "Edit parameters…" in the popover */
	GtkWidget  *hist_insert_btn;     /* "Insert before…" in the popover */
	GtkWidget  *hist_delete_btn;     /* "Delete step" in the popover */
	GtkWidget  *hist_move_up_btn;    /* "Move up" in the popover (C5) */
	GtkWidget  *hist_move_down_btn;  /* "Move down" in the popover (C5) */
	NdeHistRowItem *hist_popover_row;/* row the popover currently targets (ref held) */

	/* Refresh suppression: TRUE while we're programmatically syncing
	 * widget state to the model, so signal handlers don't loop back. */
	gboolean   refreshing;
	/* Pending idle refresh ID (0 = none).  Coalesces multiple
	 * flis_gui_update_from_idle calls during a worker burst. */
	/* What the property panel's widgets currently target.  Set by
	 * on_selection_changed; read by name/blend/opacity handlers to
	 * dispatch to either flis_layer_set_* or flis_group_set_*. */
	int        selected_kind;       /* -1, FLIS_ROW_KIND_LAYER, FLIS_ROW_KIND_GROUP */
	gint       selected_item_id;
	gchar     *name_shown;          /* what name_entry says without an edit */
};

static struct flis_panel *g_panel;  /* NULL until first show */

/* Forward decls of the section builders / handlers. */
static void   build_panel(void);
static void   build_toolbar  (GtkWidget *box);
static void   build_list     (GtkWidget *box);
static void   build_property (GtkWidget *box);
static void   build_mask     (GtkWidget *box);
static void   build_history_popover(void);
static void   refresh_history(void);
static GMenu *build_context_menu(void);
static void   register_panel_actions(void);
static void   refresh_panel(void);
static void   refresh_panel_later(void);
static void   show_opacity(double percent);
static void   on_selection_changed(GtkSelectionModel *sel, guint pos, guint nitems, gpointer u);
static gboolean on_list_event(GtkEventControllerLegacy *c, GdkEvent *ev, gpointer u);
static gboolean opacity_scale_pressed;
/* The button is down on the list of layers: its rows stay, or the click is lost */
static gboolean list_pressed = FALSE;
struct panel_sel;
static void   sync_property_widgets(const struct panel_sel *s);
static void   update_toolbar_sensitivity(const struct panel_sel *s);
static void   update_action_sensitivity(const struct panel_sel *s);
static void   ensure_flis_css(void);
static flis_layer_t *current_selected_layer(void);
static void dispatch_ungroup(gint layer_id);
static flis_group_t *current_selected_group(void);

/* The stack for reading, for what the user has just asked for.  FALSE, with a
 * message, if an operation is working on the layers: the main thread does not
 * wait for it, and nothing is done.  No dialog is opened, no signal is emitted
 * and no job is started with the lock held: they can need it themselves.  A log
 * message only queues an idle. */
static gboolean stack_trylock_or_tell(void) {
	if (flis_stack_reader_trylock())
		return TRUE;
	siril_log_warning(_("The layers are in use, try again\n"));
	return FALSE;
}

/* =========================================================================
 * Public entry points
 * ========================================================================= */

void flis_gui_toggle_visible(void) {
	if (!g_panel) build_panel();
	if (!g_panel || !g_panel->window) return;
	if (gtk_widget_get_visible(g_panel->window)) {
		gtk_widget_set_visible(g_panel->window, FALSE);
	} else {
		refresh_panel();
		gtk_widget_set_visible(g_panel->window, TRUE);
		gtk_window_present(GTK_WINDOW(g_panel->window));
	}
}

void flis_gui_present_if_flis(void) {
	if (!is_current_image_flis()) return;
	if (!g_panel) build_panel();
	if (!g_panel || !g_panel->window) return;
	if (gtk_widget_get_visible(g_panel->window)) {
		/* Already up — just refresh to pick up the freshly-loaded stack. */
		refresh_panel();
		return;
	}
	refresh_panel();
	gtk_widget_set_visible(g_panel->window, TRUE);
	gtk_window_present(GTK_WINDOW(g_panel->window));
}

static void canvas_dialog_refresh_external(void);

/* Startup hook (initialize_all_GUI): build the history window and wire it to
 * the header-bar clock button (nde_history_button), which shows and hides it
 * and tracks its visibility.  Builds the panel structures too; the layers
 * window itself stays hidden. */
void flis_gui_history_popover_init(void) {
	if (!g_panel) build_panel();
	if (!g_panel) return;
	build_history_popover();
}

/* TRUE when the history window is on screen. */
static gboolean hist_panel_visible(void) {
	return g_panel && g_panel->hist_win && gtk_widget_get_visible(g_panel->hist_win);
}

/* Image-state feed from update_MenuItem: the history exists only for a single
 * loaded image — the clock button goes insensitive and the window is hidden
 * when the image goes away (image closed, sequence loaded).  Main thread. */
void flis_gui_history_notify_image_state(gboolean single_image_loaded) {
	GtkWidget *btn = lookup_widget("nde_history_button");
	if (btn)
		gtk_widget_set_sensitive(btn, single_image_loaded);
	if (single_image_loaded || !g_panel)
		return;
	if (g_panel->hist_win && gtk_widget_get_visible(g_panel->hist_win))
		gtk_widget_set_visible(g_panel->hist_win, FALSE);
}

/* Programmatic toggle (win.show-nde-history). */
void flis_gui_history_toggle_visible(void) {
	flis_gui_history_popover_init();
	if (!g_panel || !g_panel->hist_win) return;
	if (gtk_widget_get_visible(g_panel->hist_win))
		gtk_widget_set_visible(g_panel->hist_win, FALSE);
	else
		gtk_window_present(GTK_WINDOW(g_panel->hist_win));
}

/* Coalescing flag for refresh_idle_cb.  Atomic because
 * flis_gui_update_from_idle() is documented safe from worker threads: with
 * the old per-panel source-id scheme, the idle could run and zero the id
 * on the main loop BEFORE the worker's g_idle_add return value was stored,
 * leaving a stale nonzero id that silenced every future refresh.  The flag
 * is claimed with a CAS before queueing and released as the idle's first
 * action, so a state change landing mid-refresh queues a fresh idle. */
static gint refresh_pending = 0;

static gboolean refresh_idle_cb(gpointer p) {
	(void)p;
	g_atomic_int_set(&refresh_pending, 0);
	/* Title bar reflects FLIS active-layer state independently of the panel.
	 * Refresh it on every coalesced tick so name / count / active changes
	 * land in the header even when the layers panel is hidden. */
	gui_function(set_GUI_CWD, NULL);
	if (g_panel) {
		if (gtk_widget_get_visible(g_panel->window))
			refresh_panel();
	}
	/* Action sensitivity is keyed to the DOCUMENT as well as to gfit, and
	 * only the gfit half had a trigger.  uniq_set_active_layer() reconciles
	 * when gfit moves or changes channel count; the colour-calibration items
	 * additionally follow flis_panel_selected_colour_group(), which is a
	 * property of the layer stack.  Flatten a group of untinted mono layers
	 * and neither half fires — gfit stays the same mono pointer with the same
	 * one channel — but the group has stopped compositing to colour, so PCC
	 * and friends stayed enabled on a mono layer that they can do nothing
	 * with.  Every FLIS state change arrives here, panel visible or not, so
	 * this is where to ask again. */
	update_MenuItem(NULL);
	/* Same idle path repaints the canvas-properties dialog so it
	 * reflects any FLIS state change that happened underneath it
	 * (e.g. an undo / redo of a canvas op). */
	canvas_dialog_refresh_external();
	return G_SOURCE_REMOVE;
}

void flis_gui_update_from_idle(void) {
	if (!g_atomic_int_compare_and_exchange(&refresh_pending, 0, 1))
		return;  /* already pending */
	g_idle_add(refresh_idle_cb, NULL);
}

/* =========================================================================
 * Build helpers
 * ========================================================================= */

/* Remembered window sizes (preferences → "remember window positions").
 * GTK keeps a window's default-width/height properties in step with the
 * size the user gives it, so those are the values to follow; the init file
 * is written when the window is hidden, and only if the size changed. */
struct panel_size_slot {
	gint *w, *h;
	gboolean dirty;
};

static void on_panel_window_size_notify(GObject *o, GParamSpec *ps, gpointer u) {
	(void)ps;
	struct panel_size_slot *slot = u;
	int w = 0, h = 0;
	gtk_window_get_default_size(GTK_WINDOW(o), &w, &h);
	if (w <= 0 || h <= 0 || (w == *slot->w && h == *slot->h))
		return;
	*slot->w = w;
	*slot->h = h;
	slot->dirty = TRUE;
}

static void on_panel_window_hide(GtkWidget *w, gpointer u) {
	(void)w;
	struct panel_size_slot *slot = u;
	if (!slot->dirty || !com.pref.gui.remember_windows)
		return;
	slot->dirty = FALSE;
	writeinitfile();
}

static void panel_window_remember_size(GtkWindow *w, int def_w, int def_h,
                                       gint *pref_w, gint *pref_h) {
	const gboolean use = com.pref.gui.remember_windows && *pref_w > 0 && *pref_h > 0;
	gtk_window_set_default_size(w, use ? *pref_w : def_w, use ? *pref_h : def_h);
	struct panel_size_slot *slot = g_new0(struct panel_size_slot, 1);
	slot->w = pref_w;
	slot->h = pref_h;
	g_signal_connect(w, "notify::default-width",
	                 G_CALLBACK(on_panel_window_size_notify), slot);
	g_signal_connect(w, "notify::default-height",
	                 G_CALLBACK(on_panel_window_size_notify), slot);
	g_signal_connect_data(w, "hide", G_CALLBACK(on_panel_window_hide), slot,
	                      (GClosureNotify)g_free, 0);
}

static void build_panel(void) {
	if (g_panel) return;
	g_panel = g_new0(struct flis_panel, 1);
	ensure_flis_css();

	GtkWidget *w = gtk_window_new();
	g_panel->window = w;
	gtk_window_set_title(GTK_WINDOW(w), _("FLIS Layers"));
	/* Compact default size; the layer list inside the scrolled window
	 * absorbs vertical growth, so we don't need a tall initial window. */
	panel_window_remember_size(GTK_WINDOW(w), 320, 540,
			&com.pref.gui.layers_panel_w, &com.pref.gui.layers_panel_h);
	gtk_window_set_hide_on_close(GTK_WINDOW(w), TRUE);
	GtkWidget *main_w = lookup_widget("control_window");
	if (main_w)
		gtk_window_set_transient_for(GTK_WINDOW(w), GTK_WINDOW(main_w));

	GtkWidget *outer = gtk_box_new(GTK_ORIENTATION_VERTICAL, 3);
	gtk_widget_set_margin_start (outer, 4);
	gtk_widget_set_margin_end   (outer, 4);
	gtk_widget_set_margin_top   (outer, 4);
	gtk_widget_set_margin_bottom(outer, 4);
	gtk_window_set_child(GTK_WINDOW(w), outer);

	build_toolbar (outer);
	build_list    (outer);
	build_property(outer);
	build_mask    (outer);

	register_panel_actions();
}

/* ---- Toolbar -------------------------------------------------------- */

/* An icon-only button says nothing to a screen reader unless it is given a
 * name; the tooltip text is the obvious one. */
static void set_accessible_label(GtkWidget *w, const char *label) {
	gtk_accessible_update_property(GTK_ACCESSIBLE(w),
			GTK_ACCESSIBLE_PROPERTY_LABEL, label, -1);
}

static GtkWidget *icon_button(const char *icon, const char *tooltip) {
	GtkWidget *b = gtk_button_new_from_icon_name(icon);
	gtk_widget_set_tooltip_text(b, tooltip);
	set_accessible_label(b, tooltip);
	return b;
}

/* Four-way arrow for the "drag layer in canvas" toggle.  The stock icon
 * themes have no move glyph, so it is drawn here in the widget's own
 * foreground colour, which keeps it right in light and dark themes and in
 * the insensitive state. */
static void draw_move_icon(GtkDrawingArea *da, cairo_t *cr, int w, int h, gpointer u) {
	(void)u;
	GdkRGBA fg;
	gtk_widget_get_color(GTK_WIDGET(da), &fg);
	gdk_cairo_set_source_rgba(cr, &fg);
	const double s = MIN(w, h), cx = w / 2.0, cy = h / 2.0;
	const double r = s * 0.5 - 0.5;      /* tip distance from the centre */
	const double head = s * 0.22;        /* arrowhead half-width and depth */
	cairo_set_line_width(cr, MAX(1.5, s / 9.0));
	cairo_move_to(cr, cx - r + head, cy); cairo_line_to(cr, cx + r - head, cy);
	cairo_move_to(cr, cx, cy - r + head); cairo_line_to(cr, cx, cy + r - head);
	cairo_stroke(cr);
	static const int dir[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
	for (int i = 0; i < 4; i++) {
		const double dx = dir[i][0], dy = dir[i][1];
		const double tx = cx + dx * r, ty = cy + dy * r;          /* tip */
		const double bx = tx - dx * head, by = ty - dy * head;    /* base centre */
		cairo_move_to(cr, tx, ty);
		cairo_line_to(cr, bx - dy * head, by + dx * head);
		cairo_line_to(cr, bx + dy * head, by - dx * head);
		cairo_close_path(cr);
		cairo_fill(cr);
	}
}

static GtkWidget *move_toggle(const char *tooltip) {
	GtkWidget *b = gtk_toggle_button_new();
	GtkWidget *da = gtk_drawing_area_new();
	gtk_drawing_area_set_content_width (GTK_DRAWING_AREA(da), 16);
	gtk_drawing_area_set_content_height(GTK_DRAWING_AREA(da), 16);
	gtk_drawing_area_set_draw_func(GTK_DRAWING_AREA(da), draw_move_icon, NULL, NULL);
	gtk_widget_set_halign(da, GTK_ALIGN_CENTER);
	gtk_widget_set_valign(da, GTK_ALIGN_CENTER);
	gtk_button_set_child(GTK_BUTTON(b), da);
	gtk_widget_add_css_class(b, "image-button");
	gtk_widget_set_tooltip_text(b, tooltip);
	set_accessible_label(b, tooltip);
	return b;
}

/* Forward decls of toolbar handlers — defined below after dispatch_op. */
static void on_add_clicked       (GtkButton *b, gpointer u);
static void on_remove_clicked    (GtkButton *b, gpointer u);
static void on_duplicate_clicked (GtkButton *b, gpointer u);
static void on_group_clicked     (GtkButton *b, gpointer u);
static void on_canvas_clicked    (GtkButton *b, gpointer u);
static void on_drag_toggled      (GtkToggleButton *b, gpointer u);
static void on_move_up_clicked   (GtkButton *b, gpointer u);
static void on_move_down_clicked (GtkButton *b, gpointer u);

static void build_toolbar(GtkWidget *box) {
	GtkWidget *bar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 2);
	gtk_widget_add_css_class(bar, "toolbar");

	g_panel->btn_add       = icon_button("list-add-symbolic",        _("Add layer"));
	g_panel->btn_remove    = icon_button("list-remove-symbolic",     _("Remove selected layer or group (Delete)"));
	g_panel->btn_duplicate = icon_button("edit-copy-symbolic",       _("Duplicate selected layer (Ctrl+D)"));
	g_panel->btn_group     = icon_button("folder-new-symbolic",      _("Create group"));
	g_panel->btn_drag      = move_toggle(_("Drag the selected layer in the canvas"));
	g_panel->btn_move_up   = icon_button("go-up-symbolic",           _("Move up (Alt+Up)"));
	g_panel->btn_move_down = icon_button("go-down-symbolic",         _("Move down (Alt+Down)"));
	g_panel->btn_canvas    = icon_button("document-page-setup-symbolic",
	                                      _("Canvas properties — resize, fit, rotate, mirror…"));

	g_signal_connect(g_panel->btn_add,       "clicked", G_CALLBACK(on_add_clicked),       NULL);
	g_signal_connect(g_panel->btn_remove,    "clicked", G_CALLBACK(on_remove_clicked),    NULL);
	g_signal_connect(g_panel->btn_duplicate, "clicked", G_CALLBACK(on_duplicate_clicked), NULL);
	g_signal_connect(g_panel->btn_group,     "clicked", G_CALLBACK(on_group_clicked),     NULL);
	g_signal_connect(g_panel->btn_drag,      "toggled", G_CALLBACK(on_drag_toggled),      NULL);
	g_signal_connect(g_panel->btn_move_up,   "clicked", G_CALLBACK(on_move_up_clicked),   NULL);
	g_signal_connect(g_panel->btn_move_down, "clicked", G_CALLBACK(on_move_down_clicked), NULL);
	g_signal_connect(g_panel->btn_canvas,    "clicked", G_CALLBACK(on_canvas_clicked),    NULL);

	gtk_box_append(GTK_BOX(bar), g_panel->btn_add);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_remove);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_duplicate);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_group);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_drag);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_move_up);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_move_down);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_canvas);

	/* Push the menu button to the right-hand end. */
	GtkWidget *spacer = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 0);
	gtk_widget_set_hexpand(spacer, TRUE);
	gtk_box_append(GTK_BOX(bar), spacer);

	g_panel->btn_menu = gtk_menu_button_new();
	gtk_menu_button_set_icon_name(GTK_MENU_BUTTON(g_panel->btn_menu), "open-menu-symbolic");
	gtk_widget_set_tooltip_text(g_panel->btn_menu, _("Layer actions"));
	set_accessible_label(g_panel->btn_menu, _("Layer actions"));
	GMenu *ctx = build_context_menu();
	gtk_menu_button_set_menu_model(GTK_MENU_BUTTON(g_panel->btn_menu), G_MENU_MODEL(ctx));
	g_object_unref(ctx);
	gtk_box_append(GTK_BOX(bar), g_panel->btn_menu);

	gtk_box_append(GTK_BOX(box), bar);
}

/* ---- Layer list ---------------------------------------------------- */

static void on_row_visible_toggled  (GtkToggleButton *btn, gpointer u);
static void on_row_lock_toggled     (GtkToggleButton *btn, gpointer u);
static void on_group_expander_clicked(GtkButton *btn, gpointer u);
static void on_selection_changed    (GtkSelectionModel *sel, guint pos, guint nitems, gpointer u);

/* The row template — built procedurally rather than from a .ui file
 * since it's small.  Each row is a horizontal box of: expander (groups
 * only, invisible for layers), visibility toggle, lock toggle,
 * thumbnail, and name label. */
#define THUMB_SIZE 32

typedef struct {
	GtkWidget *row_box;
	GtkWidget *expander;          /* chevron button on group rows; hidden on layer rows */
	GtkWidget *visible_toggle;
	GtkWidget *lock_toggle;
	GtkWidget *thumb;
	GtkWidget *group_icon;        /* folder icon on group rows; hidden on layer rows */
	GtkWidget *name_label;
	GtkWidget *kind_badge;        /* "group" badge for group rows */
	gulong     vis_handler_id;
	gulong     lock_handler_id;
	gulong     exp_handler_id;
	/* Drag-to-reorder state — cached so bind can update item_id without
	 * tearing down the controllers each time. */
	GtkDragSource *drag_source;
	GtkDropTarget *drop_target;
	gint           current_item_id;
	int            current_kind;
} row_widgets_t;

/* Load global CSS for the panel — runs once per process.  Currently
 * styles the active-layer-row marker (subtle highlight tint) and the
 * "drop into stack edges" zones. */
static GtkCssProvider *g_flis_css_provider = NULL;
static void ensure_flis_css(void) {
	if (g_flis_css_provider) return;
	g_flis_css_provider = gtk_css_provider_new();
	gtk_css_provider_load_from_string(g_flis_css_provider,
		".flis-active-layer-row {"
		"  background-color: alpha(@accent_bg_color, 0.18);"
		"  border-left: 3px solid @accent_color;"
		"}"
		/* Shown over the list's top / bottom edge for the duration of a row
		 * drag, so they need an opaque background to stay readable. */
		".flis-edge-drop {"
		"  min-height: 20px;"
		"  background-color: @theme_base_color;"
		"  border: 1px dashed @theme_selected_bg_color;"
		"  border-radius: 4px;"
		"  margin: 2px 4px;"
		"  color: @theme_text_color;"
		"  font-size: 90%;"
		"}"
		".flis-edge-drop.drop-active {"
		"  background-color: @theme_selected_bg_color;"
		"  border-style: solid;"
		"  color: @theme_selected_fg_color;"
		"}"
		/* NDE history drag-reorder: rows the dragged step cannot be dropped
		 * on (frozen prefix before a Tier-B barrier, other items' records,
		 * undone rows) are de-highlighted for the drag's duration. */
		/* The step popover's delete button: marked as the destructive one
		 * by colour, legible on any popover background. */
		".nde-step-delete:not(:disabled) {"
		"  color: @error_color;"
		"}"
		".nde-drop-dim {"
		"  opacity: 0.35;"
		"}"
		/* Drag-reorder insertion indicator: a double-thickness green line at
		 * the edge of the hovered row showing where the step will land
		 * (top edge = before this row, bottom edge = after it). */
		".nde-drop-line-top {"
		"  box-shadow: inset 0 4px 0 0 #2ec27e;"
		"}"
		".nde-drop-line-bottom {"
		"  box-shadow: inset 0 -4px 0 0 #2ec27e;"
		"}"
		/* A graph node: one item and the steps applied to it.  Deliberately
		 * quiet — with a linear document there is exactly one, and it should
		 * read as a titled list rather than as a box demanding attention. */
		".nde-graph-node {"
		"  border-radius: 6px;"
		"}"
		".nde-graph-node > expander > box > label {"
		"  font-weight: bold;"
		"  padding: 2px 4px;"
		"}"
	);
	gtk_style_context_add_provider_for_display(gdk_display_get_default(),
		GTK_STYLE_PROVIDER(g_flis_css_provider),
		GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
}

/* Drag-source prepare callback: builds a content provider carrying the
 * source row's item_id as a G_TYPE_INT. */
static GdkContentProvider *row_drag_prepare(GtkDragSource *src,
                                             double x, double y, gpointer ud) {
	(void)src; (void)x; (void)y;
	row_widgets_t *rw = ud;
	if (!rw || rw->current_kind != FLIS_ROW_KIND_LAYER || rw->current_item_id == 0)
		return NULL;     /* groups don't drag-reorder yet */
	GValue v = G_VALUE_INIT;
	g_value_init(&v, G_TYPE_INT);
	g_value_set_int(&v, rw->current_item_id);
	GdkContentProvider *p = gdk_content_provider_new_for_value(&v);
	g_value_unset(&v);
	return p;
}

/* Drop target callback: invoked when a layer is dropped on this row.
 * Source item_id arrives in @value (G_TYPE_INT); target is rw's. */
static gboolean row_drop_received(GtkDropTarget *tgt, const GValue *value,
                                   double x, double y, gpointer ud) {
	(void)tgt; (void)x;
	row_widgets_t *rw = ud;
	if (!rw || rw->current_kind != FLIS_ROW_KIND_LAYER || rw->current_item_id == 0)
		return FALSE;     /* can't drop on group rows */
	if (!G_VALUE_HOLDS_INT(value)) return FALSE;
	const gint src_id = g_value_get_int(value);
	if (src_id == rw->current_item_id) return FALSE;  /* dropped on self */

	/* Drop-zone heuristic: top half of the row → place ABOVE target
	 * (higher z); bottom half → place BELOW.  Matches Photoshop's
	 * intuitive feel where the dropped layer ends up where the cursor
	 * landed in the list. */
	const int h = gtk_widget_get_height(rw->row_box);
	const gboolean place_above = (h > 0) ? (y < (double)h * 0.5) : TRUE;

	struct flis_reorder_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn  = flis_reorder_args_free;
	payload->target_id   = rw->current_item_id;
	payload->place_above = place_above;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_reorder_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Reorder layer"));
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = src_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
	return TRUE;
}

/* The edge drop zones exist only to receive a dragged row, so they are on
 * screen only while one is being dragged. */
static void edge_drop_zones_show(gboolean show) {
	if (!g_panel) return;
	if (g_panel->edge_drop_top) {
		gtk_widget_remove_css_class(g_panel->edge_drop_top, "drop-active");
		gtk_widget_set_visible(g_panel->edge_drop_top, show);
	}
	if (g_panel->edge_drop_bottom) {
		gtk_widget_remove_css_class(g_panel->edge_drop_bottom, "drop-active");
		gtk_widget_set_visible(g_panel->edge_drop_bottom, show);
	}
}

static void on_row_drag_begin(GtkDragSource *src, GdkDrag *drag, gpointer u) {
	(void)src; (void)drag; (void)u;
	list_pressed = FALSE;   /* the release goes to the drop */
	edge_drop_zones_show(TRUE);
}

static void on_row_drag_end(GtkDragSource *src, GdkDrag *drag, gboolean del, gpointer u) {
	(void)src; (void)drag; (void)del; (void)u;
	edge_drop_zones_show(FALSE);
}

static gboolean on_row_drag_cancel(GtkDragSource *src, GdkDrag *drag,
                                   GdkDragCancelReason reason, gpointer u) {
	(void)src; (void)drag; (void)reason; (void)u;
	edge_drop_zones_show(FALSE);
	return FALSE;
}

/* ---- Context menu popup --------------------------------------------- */

/* Pop the layer-actions menu up at (@x, @y) in @relative_to's coordinates.
 * The same GMenu model backs the toolbar's menu button, so the two can
 * never offer different things. */
static void panel_popup_context_menu(GtkWidget *relative_to, double x, double y) {
	if (!g_panel || !g_panel->list_view) return;
	GtkWidget *anchor = gtk_window_get_child(GTK_WINDOW(g_panel->window));
	if (!anchor) return;
	if (!g_panel->ctx_popover) {
		GMenu *m = build_context_menu();
		g_panel->ctx_popover = gtk_popover_menu_new_from_model(G_MENU_MODEL(m));
		g_object_unref(m);
		/* Parented to the window's content box, not to the list view: as a
		 * child of the (scrollable) list the menu was sized against it and
		 * came up clipped, with a scrollbar. */
		gtk_widget_set_parent(g_panel->ctx_popover, anchor);
		gtk_popover_set_has_arrow(GTK_POPOVER(g_panel->ctx_popover), FALSE);
		gtk_widget_set_halign(g_panel->ctx_popover, GTK_ALIGN_START);
	}
	graphene_point_t in = GRAPHENE_POINT_INIT((float)x, (float)y), out = in;
	if (!gtk_widget_compute_point(relative_to, anchor, &in, &out))
		out = in;
	const GdkRectangle r = { (int)out.x, (int)out.y, 1, 1 };
	gtk_popover_set_pointing_to(GTK_POPOVER(g_panel->ctx_popover), &r);
	gtk_popover_popup(GTK_POPOVER(g_panel->ctx_popover));
}

/* Right-click on a row: the menu acts on the selection, so a click on a row
 * outside it selects that row first; a click inside a multi-selection keeps
 * the set. */
static void on_row_secondary_pressed(GtkGestureClick *g, int n, double x, double y, gpointer ud) {
	(void)n;
	row_widgets_t *rw = ud;
	if (!g_panel || !rw) return;
	gtk_gesture_set_state(GTK_GESTURE(g), GTK_EVENT_SEQUENCE_CLAIMED);
	/* Translate the click to the list view NOW: selecting the row below can
	 * rebuild the list (the active layer moves with the selection), which
	 * takes this row widget out of the tree. */
	graphene_point_t in = GRAPHENE_POINT_INIT((float)x, (float)y), at = in;
	if (!gtk_widget_compute_point(rw->row_box, g_panel->list_view, &in, &at))
		at = GRAPHENE_POINT_INIT(0.f, 0.f);
	const guint nstore = g_list_model_get_n_items(G_LIST_MODEL(g_panel->list_store));
	for (guint i = 0; i < nstore; i++) {
		FlisRowItem *ri = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), i);
		const gboolean match = ri && ri->kind == rw->current_kind
		                          && ri->item_id == rw->current_item_id;
		if (ri) g_object_unref(ri);
		if (!match) continue;
		if (!gtk_selection_model_is_selected(GTK_SELECTION_MODEL(g_panel->list_sel), i))
			gtk_selection_model_select_item(GTK_SELECTION_MODEL(g_panel->list_sel), i, TRUE);
		break;
	}
	panel_popup_context_menu(g_panel->list_view, at.x, at.y);
}

/* Right-click on the list outside any row: same menu, selection untouched. */
static void on_list_secondary_pressed(GtkGestureClick *g, int n, double x, double y, gpointer ud) {
	(void)n; (void)ud;
	gtk_gesture_set_state(GTK_GESTURE(g), GTK_EVENT_SEQUENCE_CLAIMED);
	panel_popup_context_menu(g_panel->list_view, x, y);
}

static void on_row_setup(GtkListItemFactory *f, GtkListItem *item, gpointer u) {
	(void)f; (void)u;
	row_widgets_t *rw = g_new0(row_widgets_t, 1);

	rw->row_box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 4);
	gtk_widget_set_margin_start (rw->row_box, 2);
	gtk_widget_set_margin_end   (rw->row_box, 2);
	gtk_widget_set_margin_top   (rw->row_box, 1);
	gtk_widget_set_margin_bottom(rw->row_box, 1);

	/* Plain GtkButton (not toggle) — we don't track state on the widget,
	 * grp->collapsed is the source of truth; on click we just flip it
	 * and refresh.  Using a toggle button raced with the bind path's
	 * set_active call and produced a "two clicks needed" behaviour. */
	rw->expander = gtk_button_new_from_icon_name("pan-down-symbolic");
	gtk_widget_set_tooltip_text(rw->expander, _("Toggle group collapse"));
	set_accessible_label(rw->expander, _("Toggle group collapse"));
	gtk_widget_add_css_class(rw->expander, "flat");

	rw->visible_toggle = gtk_toggle_button_new();
	gtk_button_set_icon_name(GTK_BUTTON(rw->visible_toggle), "view-reveal-symbolic");
	gtk_widget_set_tooltip_text(rw->visible_toggle, _("Toggle visibility"));
	set_accessible_label(rw->visible_toggle, _("Toggle visibility"));
	gtk_widget_add_css_class(rw->visible_toggle, "flat");

	rw->lock_toggle = gtk_toggle_button_new();
	/* Initial icon = "allow edits" (unlocked).  sync_property_widgets
	 * swaps to "prevent" when the layer is locked. */
	gtk_button_set_icon_name(GTK_BUTTON(rw->lock_toggle), "changes-allow-symbolic");
	gtk_widget_set_tooltip_text(rw->lock_toggle, _("Unlocked — click to lock"));
	set_accessible_label(rw->lock_toggle, _("Lock layer"));
	gtk_widget_add_css_class(rw->lock_toggle, "flat");

	rw->thumb = gtk_picture_new();
	gtk_widget_set_size_request(rw->thumb, THUMB_SIZE, THUMB_SIZE);

	rw->group_icon = gtk_image_new_from_icon_name("folder-symbolic");

	rw->name_label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(rw->name_label), 0.0f);
	gtk_label_set_ellipsize(GTK_LABEL(rw->name_label), PANGO_ELLIPSIZE_END);
	gtk_widget_set_hexpand(rw->name_label, TRUE);

	rw->kind_badge = gtk_label_new(NULL);
	gtk_widget_add_css_class(rw->kind_badge, "dim-label");

	gtk_box_append(GTK_BOX(rw->row_box), rw->expander);
	gtk_box_append(GTK_BOX(rw->row_box), rw->visible_toggle);
	gtk_box_append(GTK_BOX(rw->row_box), rw->lock_toggle);
	gtk_box_append(GTK_BOX(rw->row_box), rw->thumb);
	gtk_box_append(GTK_BOX(rw->row_box), rw->group_icon);
	gtk_box_append(GTK_BOX(rw->row_box), rw->name_label);
	gtk_box_append(GTK_BOX(rw->row_box), rw->kind_badge);

	/* Drag source + drop target for drag-to-reorder (§4.3 slice 4).
	 * Attached once per row widget; bind updates rw->current_item_id
	 * so the callbacks see the right layer.  No teardown needed —
	 * controllers are owned by the row_box widget. */
	rw->drag_source = gtk_drag_source_new();
	gtk_drag_source_set_actions(rw->drag_source, GDK_ACTION_MOVE);
	g_signal_connect(rw->drag_source, "prepare",
	                 G_CALLBACK(row_drag_prepare), rw);
	g_signal_connect(rw->drag_source, "drag-begin",  G_CALLBACK(on_row_drag_begin),  NULL);
	g_signal_connect(rw->drag_source, "drag-end",    G_CALLBACK(on_row_drag_end),    NULL);
	g_signal_connect(rw->drag_source, "drag-cancel", G_CALLBACK(on_row_drag_cancel), NULL);
	gtk_widget_add_controller(rw->row_box, GTK_EVENT_CONTROLLER(rw->drag_source));

	rw->drop_target = gtk_drop_target_new(G_TYPE_INT, GDK_ACTION_MOVE);
	g_signal_connect(rw->drop_target, "drop",
	                 G_CALLBACK(row_drop_received), rw);
	gtk_widget_add_controller(rw->row_box, GTK_EVENT_CONTROLLER(rw->drop_target));

	GtkGesture *rc = gtk_gesture_click_new();
	gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(rc), GDK_BUTTON_SECONDARY);
	g_signal_connect(rc, "pressed", G_CALLBACK(on_row_secondary_pressed), rw);
	gtk_widget_add_controller(rw->row_box, GTK_EVENT_CONTROLLER(rc));

	g_object_set_data_full(G_OBJECT(item), "row-widgets", rw, g_free);
	gtk_list_item_set_child(item, rw->row_box);
}

/* ---- Row thumbnails -------------------------------------------------
 *
 * A layer of linear astronomical data mapped straight to 8 bits is a black
 * square: the sky sits a fraction of a percent above zero.  The thumbnail
 * therefore gets its own autostretch — the usual shadow clip at a few MADs
 * below the median plus a midtone transfer that puts the background at
 * THUMB_TARGET_BG — computed from a coarse sample grid so the cost stays
 * negligible on a hundred-megapixel layer.  Data that is already stretched
 * (median above THUMB_LINEAR_MEDIAN) is shown as it is. */
#define THUMB_STAT_GRID      64
#define THUMB_TARGET_BG      0.25f
#define THUMB_SHADOW_SIGMAS  2.8f
#define THUMB_LINEAR_MEDIAN  0.2f

static int thumb_float_cmp(const void *a, const void *b) {
	const float fa = *(const float *)a, fb = *(const float *)b;
	return (fa > fb) - (fa < fb);
}

/* Midtone transfer function, m in (0,1), x in [0,1]. */
static inline float thumb_mtf(float m, float x) {
	if (x <= 0.f) return 0.f;
	if (x >= 1.f) return 1.f;
	return ((m - 1.f) * x) / (((2.f * m - 1.f) * x) - m);
}

static inline float thumb_sample(const fits *f, int chan, size_t idx) {
	return f->type == DATA_FLOAT ? f->fpdata[chan][idx]
	                             : (float)f->pdata[chan][idx] / USHRT_MAX_SINGLE;
}

/* Shadow clip point and midtone balance for @f, linked across channels.
 * Exact zeros are the FLIS no-data value (registration borders) and are
 * left out of the statistics. */
static void thumb_stretch_params(const fits *f, int nchans, float *c0, float *m) {
	*c0 = 0.f;
	*m  = 0.5f;   /* identity */
	const int sw = (int)f->rx, sh = (int)f->ry;
	const int gx = MIN(sw, THUMB_STAT_GRID), gy = MIN(sh, THUMB_STAT_GRID);
	float *vals = g_new(float, (gsize)gx * gy * nchans);
	gsize n = 0;
	for (int c = 0; c < nchans; c++)
		for (int y = 0; y < gy; y++)
			for (int x = 0; x < gx; x++) {
				const size_t si = (size_t)(y * sh / gy) * sw + (size_t)(x * sw / gx);
				const float v = thumb_sample(f, c, si);
				if (v > 0.f && v == v)
					vals[n++] = v;
			}
	if (n >= 16) {
		qsort(vals, n, sizeof(float), thumb_float_cmp);
		const float med = vals[n / 2];
		if (med < THUMB_LINEAR_MEDIAN) {
			for (gsize i = 0; i < n; i++)
				vals[i] = fabsf(vals[i] - med);
			qsort(vals, n, sizeof(float), thumb_float_cmp);
			const float mad = vals[n / 2] * 1.4826f;
			const float shadows = CLAMP(med - THUMB_SHADOW_SIGMAS * mad, 0.f, 1.f);
			const float bg = (med - shadows) / (1.f - shadows);
			if (bg > 0.f && bg < THUMB_TARGET_BG) {
				*c0 = shadows;
				*m  = thumb_mtf(THUMB_TARGET_BG, bg);
			}
		}
	}
	g_free(vals);
}

/* Build a THUMB_SIZE² BGRA thumbnail of @f.  Nearest-neighbour downsample,
 * autostretched; when @tint is non-NULL (a tinted mono layer) the result is
 * coloured the way the layer contributes to the composite, so the R, G and B
 * layers of a composite can be told apart at a glance.  The texture is
 * freshly allocated on every call — GtkPicture takes its own ref. */
static GdkTexture *build_fits_thumb(const fits *f, const flis_tint_t *tint) {
	if (!f) return NULL;
	const int sw = (int)f->rx;
	const int sh = (int)f->ry;
	if (sw <= 0 || sh <= 0) return NULL;
	if (f->type == DATA_FLOAT ? !f->fpdata[0] : !f->pdata[0]) return NULL;
	const int tw = THUMB_SIZE, th = THUMB_SIZE;
	const gboolean is_rgb = (f->naxes[2] >= 3);
	const int nchans = is_rgb ? 3 : 1;

	float c0, m;
	thumb_stretch_params(f, nchans, &c0, &m);
	const float range = 1.f - c0;
	const float tr = tint ? (float)tint->r : 1.f;
	const float tg = tint ? (float)tint->g : 1.f;
	const float tb = tint ? (float)tint->b : 1.f;

	uint8_t *bgra = g_malloc((gsize)tw * th * 4);
	for (int y = 0; y < th; y++) {
		const int sy_disp = y * sh / th;
		const int sy_fits = sh - 1 - sy_disp;
		for (int x = 0; x < tw; x++) {
			const int sx = x * sw / tw;
			const size_t si = (size_t)sy_fits * sw + (size_t)sx;
			float rgb[3];
			for (int c = 0; c < 3; c++) {
				const float v = thumb_sample(f, is_rgb ? c : 0, si);
				rgb[c] = thumb_mtf(m, (v - c0) / range);
			}
			if (!is_rgb) {
				rgb[0] *= tr; rgb[1] *= tg; rgb[2] *= tb;
			}
			const size_t di = ((size_t)y * tw + (size_t)x) * 4;
			bgra[di + 0] = (uint8_t)CLAMP((int)(rgb[2] * 255.f + 0.5f), 0, 255);
			bgra[di + 1] = (uint8_t)CLAMP((int)(rgb[1] * 255.f + 0.5f), 0, 255);
			bgra[di + 2] = (uint8_t)CLAMP((int)(rgb[0] * 255.f + 0.5f), 0, 255);
			bgra[di + 3] = 255;
		}
	}
	GBytes *bytes = g_bytes_new_take(bgra, (gsize)tw * th * 4);
	GdkTexture *tex = gdk_memory_texture_new(tw, th, GDK_MEMORY_B8G8R8A8,
	                                          bytes, (gsize)tw * 4);
	g_bytes_unref(bytes);
	return tex;
}

/* The last thumbnail of each layer of this image (0: a plain image), shown while
 * an operation is writing the pixels. */
static GHashTable *last_thumbs = NULL;

void flis_gui_forget_thumbs(void) {
	g_clear_pointer(&last_thumbs, g_hash_table_destroy);
}

/* Put the thumbnail of @fit in the row of item @item_id.  The caller holds the
 * stack lock; that of the pixels is taken here, without waiting: if an operation
 * has it, the panel is refreshed when it is free. */
static void set_row_thumb(row_widgets_t *rw, gint item_id, fits *fit, const flis_tint_t *tint) {
	if (!last_thumbs)
		last_thumbs = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL, g_object_unref);
	if (fit && g_rw_lock_reader_trylock(&fit->rwlock)) {
		GdkTexture *thumb = build_fits_thumb(fit, fit->naxes[2] == 1 ? tint : NULL);
		g_rw_lock_reader_unlock(&fit->rwlock);
		if (thumb)
			g_hash_table_replace(last_thumbs, GINT_TO_POINTER(item_id), thumb);
		else
			g_hash_table_remove(last_thumbs, GINT_TO_POINTER(item_id));
	} else {
		refresh_panel_later();
	}
	gtk_picture_set_paintable(GTK_PICTURE(rw->thumb),
			g_hash_table_lookup(last_thumbs, GINT_TO_POINTER(item_id)));
}

static void bind_row(GtkListItem *item);

/* GTK binds rows when the model changes, in refresh_panel(), but also when it
 * scrolls or lays out the list, so the stack lock is taken here (again). */
static void on_row_bind(GtkListItemFactory *f, GtkListItem *item, gpointer u) {
	(void)f; (void)u;
	if (!flis_stack_reader_trylock()) {
		refresh_panel_later();
		return;
	}
	bind_row(item);
	flis_stack_reader_unlock();
}

static void bind_row(GtkListItem *item) {
	row_widgets_t *rw = g_object_get_data(G_OBJECT(item), "row-widgets");
	FlisRowItem   *ri = gtk_list_item_get_item(item);
	if (!rw || !ri) return;

	/* Disconnect previous handlers (rebind on scroll reuses rows). */
	if (rw->vis_handler_id) {
		g_signal_handler_disconnect(rw->visible_toggle, rw->vis_handler_id);
		rw->vis_handler_id = 0;
	}
	if (rw->lock_handler_id) {
		g_signal_handler_disconnect(rw->lock_toggle, rw->lock_handler_id);
		rw->lock_handler_id = 0;
	}
	if (rw->exp_handler_id) {
		g_signal_handler_disconnect(rw->expander, rw->exp_handler_id);
		rw->exp_handler_id = 0;
	}

	/* Reset row CSS classes (rebind may receive a row that previously
	 * displayed a group header or a different indent level / active
	 * state). */
	gtk_widget_remove_css_class(rw->row_box, "flis-group-header");
	gtk_widget_remove_css_class(rw->row_box, "flis-active-layer-row");

	/* Drag-reorder identity: callbacks read these to know which layer
	 * the row currently represents. */
	rw->current_item_id = ri->item_id;
	rw->current_kind    = ri->kind;

	/* Left padding gives the visual indent for grouped layers.  Group
	 * headers themselves sit flush left at indent_level=0. */
	const int indent_px = (ri->indent_level > 0) ? (16 * ri->indent_level + 4) : 4;
	gtk_widget_set_margin_start(rw->row_box, indent_px);

	if (ri->kind == FLIS_ROW_KIND_LAYER) {
		flis_layer_t *lay = row_layer(ri);
		if (!lay) {
			gtk_label_set_text(GTK_LABEL(rw->name_label), "?");
			return;
		}
		/* Highlight the active layer's row (the one bound to gfit).
		 * This may diverge from selection if the user clicks a group
		 * header, so it's a separate visual signal from selection. */
		flis_layer_t *active = flis_active_layer();
		if (active == lay)
			gtk_widget_add_css_class(rw->row_box, "flis-active-layer-row");
		gtk_widget_set_visible(rw->expander,       FALSE);
		gtk_widget_set_visible(rw->visible_toggle, TRUE);
		gtk_widget_set_visible(rw->lock_toggle,    TRUE);
		gtk_widget_set_visible(rw->thumb,          TRUE);
		gtk_widget_set_visible(rw->group_icon,     FALSE);
		gtk_widget_set_sensitive(rw->lock_toggle, TRUE);
		gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(rw->visible_toggle), lay->visible);
		/* Open / crossed-out eye to make the state unambiguous at a
		 * glance (the toggle button's pressed/unpressed visual alone
		 * is too subtle, especially in flat-button style). */
		gtk_button_set_icon_name(GTK_BUTTON(rw->visible_toggle),
			lay->visible ? "view-reveal-symbolic" : "view-conceal-symbolic");
		gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(rw->lock_toggle),    lay->locked);
		/* Same treatment as visibility: swap closed-padlock / open-padlock
		 * icons so the state is obvious at a glance.  changes-prevent =
		 * "edits prevented" (locked); changes-allow = "edits allowed". */
		gtk_button_set_icon_name(GTK_BUTTON(rw->lock_toggle),
			lay->locked ? "changes-prevent-symbolic" : "changes-allow-symbolic");
		gtk_widget_set_tooltip_text(rw->lock_toggle,
			lay->locked ? _("Locked — click to unlock")
			            : _("Unlocked — click to lock"));
		gtk_label_set_text(GTK_LABEL(rw->name_label),
		                   lay->layer_name ? lay->layer_name : _("(unnamed)"));

		set_row_thumb(rw, ri->item_id, lay->fit, lay->has_tint ? &lay->layer_tint : NULL);

		gtk_label_set_text(GTK_LABEL(rw->kind_badge), "");

		rw->vis_handler_id  = g_signal_connect(rw->visible_toggle, "toggled",
		                          G_CALLBACK(on_row_visible_toggled),
		                          GINT_TO_POINTER(ri->item_id));
		rw->lock_handler_id = g_signal_connect(rw->lock_toggle, "toggled",
		                          G_CALLBACK(on_row_lock_toggled),
		                          GINT_TO_POINTER(ri->item_id));
	} else if (ri->kind == FLIS_ROW_KIND_PLAIN) {
		/* The plain image, shown as the single layer it would become.  It is
		 * a picture of the document, not a control surface: there is nothing
		 * to hide it behind, nothing above it to lock it against, and no
		 * second layer for either to mean anything relative to.  So the
		 * toggles are hidden rather than shown doing nothing, and the name is
		 * the one flis_promote will give it, which makes the row an honest
		 * preview of what Add or Duplicate is about to produce. */
		gtk_widget_set_visible(rw->expander,       FALSE);
		gtk_widget_set_visible(rw->visible_toggle, FALSE);
		gtk_widget_set_visible(rw->lock_toggle,    FALSE);
		gtk_widget_set_visible(rw->thumb,          TRUE);
		gtk_widget_set_visible(rw->group_icon,     FALSE);
		gtk_widget_add_css_class(rw->row_box, "flis-active-layer-row");
		gtk_label_set_text(GTK_LABEL(rw->name_label), _("Background"));
		set_row_thumb(rw, 0, gfit, NULL);
		gtk_label_set_text(GTK_LABEL(rw->kind_badge), _("FITS"));
	} else {
		/* Group header row: distinguished visually so the hierarchy is
		 * obvious.  Bold label with a folder icon, no lock toggle,
		 * no thumbnail, header CSS class for any future theme styling. */
		flis_group_t *grp = row_group(ri);
		if (!grp) {
			gtk_label_set_text(GTK_LABEL(rw->name_label), "?");
			return;
		}
		gtk_widget_add_css_class(rw->row_box, "flis-group-header");
		gtk_widget_set_visible(rw->expander,    TRUE);
		gtk_widget_set_visible(rw->lock_toggle, FALSE);
		gtk_widget_set_visible(rw->thumb,       FALSE);
		gtk_widget_set_visible(rw->group_icon,  TRUE);
		gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(rw->visible_toggle), grp->visible);
		gtk_button_set_icon_name(GTK_BUTTON(rw->visible_toggle),
			grp->visible ? "view-reveal-symbolic" : "view-conceal-symbolic");
		/* Chevron orientation: pan-down when expanded (the contents
		 * are below), pan-end when collapsed (click to expand). */
		gtk_button_set_icon_name(GTK_BUTTON(rw->expander),
			grp->collapsed ? "pan-end-symbolic" : "pan-down-symbolic");
		gchar *markup = g_markup_printf_escaped("<b>%s</b>",
			grp->name ? grp->name : _("(group)"));
		gtk_label_set_markup(GTK_LABEL(rw->name_label), markup);
		g_free(markup);
		gtk_label_set_text(GTK_LABEL(rw->kind_badge), "");

		rw->vis_handler_id = g_signal_connect(rw->visible_toggle, "toggled",
		                         G_CALLBACK(on_row_visible_toggled),
		                         GINT_TO_POINTER(-ri->item_id));  /* negative encodes group */
		rw->exp_handler_id = g_signal_connect(rw->expander, "clicked",
		                         G_CALLBACK(on_group_expander_clicked),
		                         GINT_TO_POINTER(ri->item_id));
	}
}

/* Edge drop zones (top / bottom of list).  They let users
 * drag a layer out of a group with no external siblings (the row-
 * level drop targets all sit on layer rows, so there's no way to
 * express "drop outside any layer" without these).  Drops here also
 * force-clear the source's group_id, regardless of what the nearest
 * layer's group is. */
static gboolean edge_drop_received(GtkDropTarget *tgt, const GValue *value,
                                    double x, double y, gpointer ud) {
	(void)tgt; (void)x; (void)y;
	if (!G_VALUE_HOLDS_INT(value) || !stack_trylock_or_tell())
		return FALSE;
	const gint src_id = g_value_get_int(value);
	const gboolean to_top = (ud != NULL);  /* user_data: NULL = bottom, !NULL = top */

	/* Find the topmost / bottommost layer.  com.uniq->layers is sorted
	 * ascending by layer_order, so head = bottom, tail = top. */
	GSList *layers = com.uniq ? com.uniq->layers : NULL;
	const GSList *edge = to_top ? g_slist_last(layers) : layers;
	const flis_layer_t *anchor = edge ? edge->data : NULL;
	const gint anchor_id = anchor ? anchor->item_id : 0;
	const flis_layer_t *src = flis_layer_get_by_id(src_id);
	const gboolean in_group = src && src->group_id != 0;
	flis_stack_reader_unlock();
	if (!anchor_id) return FALSE;
	if (anchor_id == src_id) {
		/* Source is already at this edge — anchor would be itself.
		 * We still need to handle the "drag out of group" case: even
		 * if the layer is at the right end of the stack, its group_id
		 * might be non-zero and the user dragged it here precisely to
		 * unset that.  Use the anchor as a self-target with
		 * force_ungroup; the hook handles src == tgt as a no-op so we
		 * have to special-case the ungroup here. */
		if (in_group) {
			/* Dispatch through the worker: the lock check in
			 * flis_layer_set_group, the stack writer lock, and the
			 * invalidation all come from the shared path (the old
			 * inline group_id write bypassed all three). */
			dispatch_ungroup(src_id);
		}
		return TRUE;
	}

	struct flis_reorder_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn    = flis_reorder_args_free;
	payload->target_id     = anchor_id;
	payload->place_above   = to_top;
	payload->force_ungroup = TRUE;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_reorder_hook;
	args->user               = payload;
	args->description        = g_strdup(to_top ? _("Move layer to top")
	                                            : _("Move layer to bottom"));
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = src_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
	return TRUE;
}

/* GtkDropTarget signals "enter"/"leave" let us add a hover CSS class so
 * the dashed zone visibly fills with the accent colour when a drag
 * is overhead.  Plain UX nicety, no functional effect. */
static GdkDragAction edge_drop_motion(GtkDropTarget *tgt, double x, double y, gpointer ud) {
	(void)x; (void)y; (void)ud;
	GtkWidget *w = gtk_event_controller_get_widget(GTK_EVENT_CONTROLLER(tgt));
	if (w) gtk_widget_add_css_class(w, "drop-active");
	return GDK_ACTION_MOVE;
}
static void edge_drop_leave(GtkDropTarget *tgt, gpointer ud) {
	(void)ud;
	GtkWidget *w = gtk_event_controller_get_widget(GTK_EVENT_CONTROLLER(tgt));
	if (w) gtk_widget_remove_css_class(w, "drop-active");
}

static GtkWidget *make_edge_drop_zone(const gchar *label_text, gboolean to_top) {
	GtkWidget *lbl = gtk_label_new(label_text);
	gtk_widget_add_css_class(lbl, "flis-edge-drop");
	gtk_widget_set_halign(lbl, GTK_ALIGN_FILL);
	gtk_widget_set_valign(lbl, to_top ? GTK_ALIGN_START : GTK_ALIGN_END);
	gtk_widget_set_visible(lbl, FALSE);
	GtkDropTarget *dt = gtk_drop_target_new(G_TYPE_INT, GDK_ACTION_MOVE);
	g_signal_connect(dt, "drop",  G_CALLBACK(edge_drop_received), to_top ? GINT_TO_POINTER(1) : NULL);
	g_signal_connect(dt, "motion", G_CALLBACK(edge_drop_motion), NULL);
	g_signal_connect(dt, "leave",  G_CALLBACK(edge_drop_leave),  NULL);
	gtk_widget_add_controller(lbl, GTK_EVENT_CONTROLLER(dt));
	return lbl;
}

/* Put the keyboard focus in the name entry with its text selected — the
 * rename gesture (F2, double-click or Enter on a row). */
static void panel_begin_rename(void) {
	if (!g_panel || !g_panel->name_entry) return;
	if (g_panel->selected_kind != FLIS_ROW_KIND_LAYER
	    && g_panel->selected_kind != FLIS_ROW_KIND_GROUP)
		return;
	gtk_widget_grab_focus(g_panel->name_entry);
	gtk_editable_select_region(GTK_EDITABLE(g_panel->name_entry), 0, -1);
}

static void on_list_row_activated(GtkListView *lv, guint pos, gpointer u) {
	(void)lv; (void)pos; (void)u;
	panel_begin_rename();
}

static gboolean on_list_key_pressed(GtkEventControllerKey *c, guint keyval,
                                    guint keycode, GdkModifierType state, gpointer u) {
	(void)c; (void)keycode; (void)u;
	if (!g_panel) return FALSE;
	const GdkModifierType mods = state & (GDK_CONTROL_MASK | GDK_ALT_MASK | GDK_SHIFT_MASK);
	if (mods == 0 && (keyval == GDK_KEY_Delete || keyval == GDK_KEY_KP_Delete)) {
		if (gtk_widget_get_sensitive(g_panel->btn_remove))
			on_remove_clicked(NULL, NULL);
		return TRUE;
	}
	if (mods == 0 && keyval == GDK_KEY_F2) {
		panel_begin_rename();
		return TRUE;
	}
	if (mods == GDK_CONTROL_MASK && (keyval == GDK_KEY_d || keyval == GDK_KEY_D)) {
		if (gtk_widget_get_sensitive(g_panel->btn_duplicate))
			on_duplicate_clicked(NULL, NULL);
		return TRUE;
	}
	if (mods == GDK_ALT_MASK && (keyval == GDK_KEY_Up || keyval == GDK_KEY_KP_Up)) {
		if (gtk_widget_get_sensitive(g_panel->btn_move_up))
			on_move_up_clicked(NULL, NULL);
		return TRUE;
	}
	if (mods == GDK_ALT_MASK && (keyval == GDK_KEY_Down || keyval == GDK_KEY_KP_Down)) {
		if (gtk_widget_get_sensitive(g_panel->btn_move_down))
			on_move_down_clicked(NULL, NULL);
		return TRUE;
	}
	return FALSE;
}

static void build_list(GtkWidget *box) {
	g_panel->list_store = g_list_store_new(FLIS_TYPE_ROW_ITEM);
	/* Multi-selection: plain click selects one row, Ctrl/Shift-click
	 * extends — GtkListView handles the gestures.  Single-target flows
	 * see NULL/0 from the sole-row accessors when several rows are
	 * selected; multi-aware flows (Move to group) read the whole set. */
	g_panel->list_sel   = gtk_multi_selection_new(G_LIST_MODEL(g_panel->list_store));

	GtkListItemFactory *factory = gtk_signal_list_item_factory_new();
	g_signal_connect(factory, "setup", G_CALLBACK(on_row_setup), NULL);
	g_signal_connect(factory, "bind",  G_CALLBACK(on_row_bind),  NULL);

	g_panel->list_view = gtk_list_view_new(GTK_SELECTION_MODEL(g_panel->list_sel), factory);
	gtk_list_view_set_show_separators(GTK_LIST_VIEW(g_panel->list_view), TRUE);
	gtk_widget_set_vexpand(g_panel->list_view, TRUE);

	GtkWidget *sw = gtk_scrolled_window_new();
	gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(sw),
	                                GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(sw), g_panel->list_view);
	gtk_widget_set_vexpand(sw, TRUE);

	/* Edge drop zones over the list's top / bottom edge: the way to drag a
	 * layer to the very top / bottom of the stack and (most importantly) OUT
	 * of a group when no other ungrouped layer exists to drop on.  They are
	 * overlaid rather than packed around the list so that showing them at
	 * drag-begin does not shift the rows under the pointer. */
	g_panel->edge_drop_top    = make_edge_drop_zone(
		_("Move to top of stack, out of any group"),  TRUE);
	g_panel->edge_drop_bottom = make_edge_drop_zone(
		_("Move to bottom of stack, out of any group"), FALSE);
	GtkWidget *overlay = gtk_overlay_new();
	gtk_overlay_set_child(GTK_OVERLAY(overlay), sw);
	gtk_overlay_add_overlay(GTK_OVERLAY(overlay), g_panel->edge_drop_top);
	gtk_overlay_add_overlay(GTK_OVERLAY(overlay), g_panel->edge_drop_bottom);
	gtk_widget_set_vexpand(overlay, TRUE);
	gtk_box_append(GTK_BOX(box), overlay);

	/* Keyboard: Delete, F2, Ctrl+D, Alt+Up / Alt+Down.  Capture phase, so
	 * Alt+arrows reorder instead of moving the list cursor. */
	GtkEventController *kc = gtk_event_controller_key_new();
	gtk_event_controller_set_propagation_phase(kc, GTK_PHASE_CAPTURE);
	g_signal_connect(kc, "key-pressed", G_CALLBACK(on_list_key_pressed), NULL);
	gtk_widget_add_controller(g_panel->list_view, kc);

	GtkEventController *lc = gtk_event_controller_legacy_new();
	gtk_event_controller_set_propagation_phase(lc, GTK_PHASE_CAPTURE);
	g_signal_connect(lc, "event", G_CALLBACK(on_list_event), NULL);
	gtk_widget_add_controller(g_panel->list_view, lc);

	/* Double-click / Enter on a row: rename it. */
	g_signal_connect(g_panel->list_view, "activate",
	                 G_CALLBACK(on_list_row_activated), NULL);

	GtkGesture *rc = gtk_gesture_click_new();
	gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(rc), GDK_BUTTON_SECONDARY);
	g_signal_connect(rc, "pressed", G_CALLBACK(on_list_secondary_pressed), NULL);
	gtk_widget_add_controller(g_panel->list_view, GTK_EVENT_CONTROLLER(rc));

	g_signal_connect(g_panel->list_sel, "selection-changed",
	                 G_CALLBACK(on_selection_changed), NULL);
}

/* ---- Property panel ------------------------------------------------ */

static void on_name_activate     (GtkEntry *e,        gpointer u);
static void on_name_focus_leave  (GtkEventControllerFocus *c, gpointer u);
static void on_drag_toggled      (GtkToggleButton *b,  gpointer u);
static void on_blend_changed     (GtkDropDown *dd, GParamSpec *p, gpointer u);
static void on_opacity_changed   (GtkAdjustment *adj, gpointer u);
static void opacity_commit       (gboolean selection_moved);
static gboolean on_opacity_scale_event(GtkEventControllerLegacy *c, GdkEvent *ev, gpointer u);
static void on_name_changed      (GtkEditable *e, gpointer u);
static gboolean on_name_key_pressed(GtkEventControllerKey *c, guint keyval,
                                    guint keycode, GdkModifierType state, gpointer u);
static void on_tint_check_toggled(GtkCheckButton *btn, gpointer u);
static void on_tint_color_chosen (GtkColorDialogButton *btn, GParamSpec *p, gpointer u);

/* 18 GSK-equivalent FLIS blend modes — the dropdown's index order maps
 * to the FLIS_BLEND_* values via blend_mode_for_index(). */
static const char *blend_names[] = {
	N_("Normal"),       N_("Multiply"),   N_("Screen"),      N_("Overlay"),
	N_("Soft Light"),   N_("Hard Light"), N_("Color Dodge"), N_("Color Burn"),
	N_("Darken"),       N_("Lighten"),    N_("Difference"),  N_("Exclusion"),
	N_("Hue"),          N_("Saturation"), N_("Color"),       N_("Luminosity"),
	N_("Chroma (LRGB)"), N_("Pass-through"),
};
static const flis_blend_mode_t blend_mode_for_index_table[] = {
	FLIS_BLEND_NORMAL,      FLIS_BLEND_MULTIPLY,    FLIS_BLEND_SCREEN,      FLIS_BLEND_OVERLAY,
	FLIS_BLEND_SOFT_LIGHT,  FLIS_BLEND_HARD_LIGHT,  FLIS_BLEND_COLOR_DODGE, FLIS_BLEND_COLOR_BURN,
	FLIS_BLEND_DARKEN,      FLIS_BLEND_LIGHTEN,     FLIS_BLEND_DIFFERENCE,  FLIS_BLEND_EXCLUSION,
	FLIS_BLEND_HUE,         FLIS_BLEND_SATURATION,  FLIS_BLEND_COLOR,       FLIS_BLEND_LUMINOSITY,
	FLIS_BLEND_CHROMA,      FLIS_BLEND_PASS_THROUGH,
};
#define N_BLENDS (int)(sizeof(blend_names) / sizeof(blend_names[0]))

static int index_for_blend_mode(flis_blend_mode_t m) {
	for (int i = 0; i < N_BLENDS; i++)
		if (blend_mode_for_index_table[i] == m) return i;
	return 0;
}

static void build_property(GtkWidget *box) {
	g_panel->prop_frame = gtk_frame_new(_("Layer properties"));

	GtkWidget *grid = gtk_grid_new();
	gtk_grid_set_row_spacing   (GTK_GRID(grid), 3);
	gtk_grid_set_column_spacing(GTK_GRID(grid), 6);
	gtk_widget_set_margin_start (grid, 6);
	gtk_widget_set_margin_end   (grid, 6);
	gtk_widget_set_margin_top   (grid, 4);
	gtk_widget_set_margin_bottom(grid, 4);

	int row = 0;

	/* Name */
	gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Name")), 0, row, 1, 1);
	g_panel->name_entry = gtk_entry_new();
	gtk_entry_set_max_length(GTK_ENTRY(g_panel->name_entry), FLIS_NAME_MAX);
	g_signal_connect(g_panel->name_entry, "changed", G_CALLBACK(on_name_changed), NULL);
	{
		/* Escape abandons a rename in progress. */
		GtkEventController *kc = gtk_event_controller_key_new();
		g_signal_connect(kc, "key-pressed", G_CALLBACK(on_name_key_pressed), NULL);
		gtk_widget_add_controller(g_panel->name_entry, kc);
	}
	{
		/* Commit the edit when focus leaves the entry, not only on
		 * Enter — clicking elsewhere silently discarded the new name. */
		GtkEventController *fc = gtk_event_controller_focus_new();
		g_signal_connect(fc, "leave", G_CALLBACK(on_name_focus_leave), NULL);
		gtk_widget_add_controller(g_panel->name_entry, fc);
	}
	gtk_widget_set_hexpand(g_panel->name_entry, TRUE);
	gtk_grid_attach(GTK_GRID(grid), g_panel->name_entry, 1, row, 2, 1);
	g_signal_connect(g_panel->name_entry, "activate",
	                 G_CALLBACK(on_name_activate), NULL);
	row++;

	/* Blend mode */
	gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Blend")), 0, row, 1, 1);
	GtkStringList *bl = gtk_string_list_new(NULL);
	for (int i = 0; i < N_BLENDS; i++)
		gtk_string_list_append(bl, _(blend_names[i]));
	g_panel->blend_dropdown = gtk_drop_down_new(G_LIST_MODEL(bl), NULL);
	gtk_widget_set_hexpand(g_panel->blend_dropdown, TRUE);
	gtk_grid_attach(GTK_GRID(grid), g_panel->blend_dropdown, 1, row, 2, 1);
	g_signal_connect(g_panel->blend_dropdown, "notify::selected",
	                 G_CALLBACK(on_blend_changed), NULL);
	row++;

	/* Opacity */
	gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Opacity")), 0, row, 1, 1);
	g_panel->opacity_adj = gtk_adjustment_new(100, 0, 100, 1, 10, 0);
	g_panel->opacity_scale = gtk_scale_new(GTK_ORIENTATION_HORIZONTAL, g_panel->opacity_adj);
	gtk_widget_set_hexpand(g_panel->opacity_scale, TRUE);
	gtk_scale_set_draw_value(GTK_SCALE(g_panel->opacity_scale), FALSE);
	g_panel->opacity_spin  = gtk_spin_button_new(g_panel->opacity_adj, 1.0, 0);
	gtk_widget_set_tooltip_text(g_panel->opacity_scale,
		_("Layer opacity. The image follows the slider as it moves; the change "
		  "is recorded as a single undo step when the slider is released."));
	{
		/* Button state of the slider, so a drag commits once, on release
		 * (see the opacity section below).  A legacy controller in the
		 * capture phase sees the press and release whatever the scale's
		 * own gestures do with them. */
		GtkEventController *lc = gtk_event_controller_legacy_new();
		gtk_event_controller_set_propagation_phase(lc, GTK_PHASE_CAPTURE);
		g_signal_connect(lc, "event", G_CALLBACK(on_opacity_scale_event), NULL);
		gtk_widget_add_controller(g_panel->opacity_scale, lc);
	}
	gtk_grid_attach(GTK_GRID(grid), g_panel->opacity_scale, 1, row, 1, 1);
	gtk_grid_attach(GTK_GRID(grid), g_panel->opacity_spin,  2, row, 1, 1);
	g_signal_connect(g_panel->opacity_adj, "value-changed",
	                 G_CALLBACK(on_opacity_changed), NULL);
	row++;

	/* Tint frame */
	g_panel->tint_frame = gtk_frame_new(_("Tint"));
	GtkWidget *tbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_margin_start (tbox, 4);
	gtk_widget_set_margin_end   (tbox, 4);
	gtk_widget_set_margin_top   (tbox, 3);
	gtk_widget_set_margin_bottom(tbox, 3);
	gtk_frame_set_child(GTK_FRAME(g_panel->tint_frame), tbox);
	g_panel->tint_check    = gtk_check_button_new_with_label(_("Apply"));
	GtkColorDialog *cd     = gtk_color_dialog_new();
	g_panel->tint_color_btn = gtk_color_dialog_button_new(cd);
	g_panel->tint_hint_label = gtk_label_new(_("e.g. red for Hα"));
	gtk_widget_add_css_class(g_panel->tint_hint_label, "dim-label");
	gtk_box_append(GTK_BOX(tbox), g_panel->tint_check);
	gtk_box_append(GTK_BOX(tbox), g_panel->tint_color_btn);
	gtk_box_append(GTK_BOX(tbox), g_panel->tint_hint_label);
	g_signal_connect(g_panel->tint_check,     "toggled",        G_CALLBACK(on_tint_check_toggled), NULL);
	g_signal_connect(g_panel->tint_color_btn, "notify::rgba",   G_CALLBACK(on_tint_color_chosen),  NULL);
	gtk_grid_attach(GTK_GRID(grid), g_panel->tint_frame, 0, row, 3, 1);
	row++;

	gtk_frame_set_child(GTK_FRAME(g_panel->prop_frame), grid);
	gtk_box_append(GTK_BOX(box), g_panel->prop_frame);
}

/* ---- Mask sub-frame ------------------------------------------------ */

static void on_mask_status_clicked  (GtkButton *b, gpointer u);
static void on_mask_toggle_clicked  (GtkButton *b, gpointer u);
static void on_mask_move_clicked    (GtkButton *b, gpointer u);
static void on_mask_view_radio_toggled(GtkCheckButton *btn, gpointer u);

static void build_mask(GtkWidget *box) {
	g_panel->mask_frame = gtk_frame_new(_("Layer mask"));
	GtkWidget *mbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 3);
	gtk_widget_set_margin_start (mbox, 6);
	gtk_widget_set_margin_end   (mbox, 6);
	gtk_widget_set_margin_top   (mbox, 4);
	gtk_widget_set_margin_bottom(mbox, 4);
	gtk_frame_set_child(GTK_FRAME(g_panel->mask_frame), mbox);

	GtkWidget *row1 = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	g_panel->mask_status_btn = gtk_button_new_with_label(_("(no mask)"));
	gtk_widget_set_hexpand(g_panel->mask_status_btn, TRUE);
	gtk_widget_set_tooltip_text(g_panel->mask_status_btn,
		_("Click to enable or disable the layer mask"));
	g_panel->mask_toggle_btn = gtk_button_new_with_label(_("Add…"));
	g_panel->mask_move_btn   = gtk_button_new_with_label(_("Move…"));
	gtk_box_append(GTK_BOX(row1), g_panel->mask_status_btn);
	gtk_box_append(GTK_BOX(row1), g_panel->mask_toggle_btn);
	gtk_box_append(GTK_BOX(row1), g_panel->mask_move_btn);
	gtk_box_append(GTK_BOX(mbox), row1);

	g_panel->mask_view_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	GtkWidget *vl = gtk_label_new(_("Show mask:"));
	g_panel->mask_view_proc_radio  = gtk_check_button_new_with_label(_("Processing"));
	g_panel->mask_view_layer_radio = gtk_check_button_new_with_label(_("Layer"));
	gtk_check_button_set_group(GTK_CHECK_BUTTON(g_panel->mask_view_layer_radio),
	                            GTK_CHECK_BUTTON(g_panel->mask_view_proc_radio));
	gtk_box_append(GTK_BOX(g_panel->mask_view_row), vl);
	gtk_box_append(GTK_BOX(g_panel->mask_view_row), g_panel->mask_view_proc_radio);
	gtk_box_append(GTK_BOX(g_panel->mask_view_row), g_panel->mask_view_layer_radio);
	gtk_box_append(GTK_BOX(mbox), g_panel->mask_view_row);

	g_signal_connect(g_panel->mask_status_btn, "clicked", G_CALLBACK(on_mask_status_clicked), NULL);
	g_signal_connect(g_panel->mask_toggle_btn, "clicked", G_CALLBACK(on_mask_toggle_clicked), NULL);
	g_signal_connect(g_panel->mask_move_btn,   "clicked", G_CALLBACK(on_mask_move_clicked),   NULL);
	g_signal_connect(g_panel->mask_view_proc_radio,  "toggled",
	                 G_CALLBACK(on_mask_view_radio_toggled), GINT_TO_POINTER(0));
	g_signal_connect(g_panel->mask_view_layer_radio, "toggled",
	                 G_CALLBACK(on_mask_view_radio_toggled), GINT_TO_POINTER(1));

	gtk_box_append(GTK_BOX(box), g_panel->mask_frame);
}

/* ---- History section (NDE provenance, sketch §16) -------------------
 * Read-only mirror of the document's edit log.  All content is copied
 * strings prepared in refresh_history() from a snapshot — GTK callbacks
 * never read the canonical log. */

/* Popover/tooltip text for one record: identity, provenance metadata and
 * the parsed params, keys sorted for a stable display. */
static gchar *build_hist_detail(const nde_record *rec) {
	GString *s = g_string_new(NULL);
	/* The row shows the operation's name; the full capture summary —
	 * "Color saturation 0.34, threshold 1.00" — lives here. */
	if (rec->summary && *rec->summary)
		g_string_append_printf(s, "%s\n", rec->summary);
	/* Prefer the pin: it names WHICH mask and in what state, where
	 * mask_active only ever said that one existed.  Older records (and any
	 * captured before the mask had an item) still have only the flag. */
	gchar *pins = nde_pins_to_string(rec->inputs);
	if (pins)
		g_string_append_printf(s, _("Inputs: %s"), pins);
	else if (rec->mask_active)
		g_string_append(s, _("A mask was active"));
	g_free(pins);
	if (rec->tier == NDE_TIER_B) {
		if (s->len && s->str[s->len - 1] != '\n')
			g_string_append_c(s, '\n');
		g_string_append(s, _("Opaque step: it cannot be edited or re-run"));
	}
	if (s->len && s->str[s->len - 1] == '\n')
		g_string_truncate(s, s->len - 1);
	return g_string_free(s, FALSE);
}

/* The record's parameters on one line, for the row: the capture summary with
 * the operation's own name taken off the front ("Unsharp mask: sigma=2,
 * amount=0.5" → "sigma=2, amount=0.5"), since the row already shows the name.
 * NULL when the summary says nothing beyond the name. */
static gchar *build_hist_brief(const nde_record *rec, const gchar *name) {
	if (!rec->summary || !*rec->summary)
		return NULL;
	const gchar *p = rec->summary;
	if (name && *name) {
		const gsize n = strlen(name);
		if (!g_ascii_strncasecmp(p, name, n))
			p += n;
	}
	while (*p == ' ' || *p == ':' || *p == ',' || *p == '-' || *p == '(')
		p++;
	if (!*p)
		return NULL;
	gchar *out = g_strdup(p);
	/* Keep it to one line, and drop the bracket a "(...)" summary closes on. */
	gchar *nl = strpbrk(out, "\r\n");
	if (nl) *nl = '\0';
	gsize len = strlen(out);
	if (len && out[len - 1] == ')' && p > rec->summary && p[-1] == '(')
		out[len - 1] = '\0';
	g_strstrip(out);
	if (!*out) {
		g_free(out);
		return NULL;
	}
	return out;
}

/* "Applied <date and time>" in the user's locale and time zone; the record
 * stores UTC ISO 8601.  NULL when there is no (parsable) timestamp. */
static gchar *build_hist_when(const nde_record *rec) {
	if (!rec->timestamp || !*rec->timestamp)
		return NULL;
	GDateTime *utc = g_date_time_new_from_iso8601(rec->timestamp, NULL);
	if (!utc)
		return NULL;
	GDateTime *local = g_date_time_to_local(utc);
	gchar *stamp = g_date_time_format(local, "%c");
	gchar *out = stamp ? g_strdup_printf(_("Applied %s"), stamp) : NULL;
	g_free(stamp);
	g_date_time_unref(local);
	g_date_time_unref(utc);
	return out;
}

/* Recorded data, such as the PSF of a deconvolution, can take hundreds of
 * kilobytes of text: only its length is shown. It is also more than a GtkEntry
 * can hold, it would be truncated. */
#define HIST_MAX_SHOWN_VALUE 256

static gchar *hist_value_to_show(const char *value) {
	const size_t length = value ? strlen(value) : 0;
	return length > HIST_MAX_SHOWN_VALUE ?
			g_strdup_printf(_("(%zu characters)"), length) : g_strdup(value ? value : "");
}

/* Everything a bug report wants and a user normally does not: the record's
 * identity, the build that wrote it, the stored timestamp and the raw
 * parameter blob (keys sorted for a stable display).  Shown under the
 * popover's "Details" expander. */
static gchar *build_hist_tech(const nde_record *rec) {
	GString *s = g_string_new(NULL);
	const gchar *tier_label = rec->tier == NDE_TIER_A ? _("replayable") :
	                          rec->tier == NDE_TIER_C ? _("script, replayable") :
	                          _("opaque");
	g_string_append_printf(s, "record %" G_GINT64_FORMAT ": %s v%d (%s)\n",
	                       rec->record_id, rec->op_id ? rec->op_id : "?",
	                       rec->op_version, tier_label);
	if (rec->timestamp)
		g_string_append_printf(s, "%s\n", rec->timestamp);
	if (rec->impl)
		g_string_append_printf(s, "%s\n", rec->impl);
	if (rec->params && *rec->params) {
		g_string_append_c(s, '\n');
		GHashTable *kv = nde_kv_parse(rec->params);
		GList *keys = g_list_sort(g_hash_table_get_keys(kv), (GCompareFunc)g_strcmp0);
		for (GList *l = keys; l; l = l->next) {
			gchar *value = hist_value_to_show(g_hash_table_lookup(kv, l->data));
			g_string_append_printf(s, "%s: %s\n", (char *)l->data, value);
			g_free(value);
		}
		g_list_free(keys);
		g_hash_table_unref(kv);
	}
	if (s->len && s->str[s->len - 1] == '\n')
		g_string_truncate(s, s->len - 1);
	return g_string_free(s, FALSE);
}


/* Consequence line shown before any amend/delete runs: an edit recomputes
 * the image from the baseline and clears the undo stack (no meta-undo,
 * sketch §7 decision 1).  Shared by the delete confirmation and the edit
 * dialog so the wording stays identical. */
#define HIST_EDIT_CONSEQUENCE \
	_("This recomputes the image from the edit history and clears the undo history.")

/* Compositing-state steps (opacity/blend/visibility) are inputs to the
 * compositor, not pixel operations: editing one re-folds the layer's
 * properties and re-renders, recomputing nothing.  The undo stack is still
 * flushed, so only the first half of the shared wording changes. */
static const char *hist_edit_consequence(const NdeHistRowItem *r) {
	if (r && nde_compositing_is_op(r->op_id))
		return _("This re-renders the image and clears the undo history.");
	return HIST_EDIT_CONSEQUENCE;
}

/* ---- history drag-to-reorder (C5 via DnD) ------------------------------
 * Each row is both a drag source (when the step is movable) and a drop
 * target (when it is a same-item chain member in the editable tail).  While
 * a drag is live, invalid targets are de-highlighted via .nde-drop-dim.
 * The drop maps to the same engine call as the Move buttons:
 * nde_reorder_start(dragged, anchor=target row, after = lower half). */

static NdeHistRowItem *hist_drag_item;   /* ref held between begin and end */
static GtkWidget *hist_drop_line_row;    /* row currently showing the line */

/* ---- one graph node's widgets -----------------------------------------
 * A node is an item and the ordered steps applied to it.  Keeping a real
 * GtkListView per node (rather than sections in one list) is what lets the
 * existing row factory, drag-reorder and popovers carry over untouched — and
 * it is the shape a 2-D layout needs, since a node has to be positionable. */
typedef struct {
	gint        item_id;
	GtkWidget  *frame;      /* GtkFrame owning the whole node */
	GtkWidget  *expander;   /* collapse for tall nodes */
	GtkWidget  *list;       /* GtkListView over `store` */
	GListStore *store;      /* of NdeHistRowItem* */
} hist_node_ui;

static void hist_node_ui_free(gpointer p) {
	hist_node_ui *n = p;
	if (!n)
		return;
	g_clear_object(&n->store);
	g_free(n);
}

static void hist_clear_drop_line(void) {
	if (!hist_drop_line_row) return;
	gtk_widget_remove_css_class(hist_drop_line_row, "nde-drop-line-top");
	gtk_widget_remove_css_class(hist_drop_line_row, "nde-drop-line-bottom");
	g_object_remove_weak_pointer(G_OBJECT(hist_drop_line_row),
	                             (gpointer *)&hist_drop_line_row);
	hist_drop_line_row = NULL;
}

/* Show the insertion line on @row's top (@after FALSE) or bottom edge.
 * The static holds no ref — a weak pointer nulls it if the row is destroyed
 * under a live drag (refresh_history rebuilds every row when a background
 * capture lands mid-drag), so clearing later cannot touch a freed widget. */
static void hist_show_drop_line(GtkWidget *row, gboolean after) {
	if (hist_drop_line_row != row) {
		hist_clear_drop_line();
		hist_drop_line_row = row;
		g_object_add_weak_pointer(G_OBJECT(row),
		                          (gpointer *)&hist_drop_line_row);
	}
	gtk_widget_remove_css_class(row, after ? "nde-drop-line-top"
	                                       : "nde-drop-line-bottom");
	gtk_widget_add_css_class(row, after ? "nde-drop-line-bottom"
	                                    : "nde-drop-line-top");
}

static gboolean hist_row_draggable(NdeHistRowItem *r) {
	return r && !r->dead && !nde_history_is_stale() &&
	       !processing_is_job_active() && !nde_amend_preview_active() &&
	       r->amendable && r->deletable && r->in_tail;
}

static gboolean hist_drop_valid(const NdeHistRowItem *t) {
	return t && hist_drag_item && t->in_tail &&
	       t->target_item_id == hist_drag_item->target_item_id;
}

/* Walk one list view's realized rows; each internal list-item widget's first
 * child is the row box carrying the bound item via "hist-item". */
static void hist_set_drop_dim_on(GtkWidget *list, gboolean drag_active) {
	for (GtkWidget *c = gtk_widget_get_first_child(list); c;
	     c = gtk_widget_get_next_sibling(c)) {
		GtkWidget *row = gtk_widget_get_first_child(c);
		if (!row) continue;
		NdeHistRowItem *r = g_object_get_data(G_OBJECT(row), "hist-item");
		gboolean dim = drag_active && r && !hist_drop_valid(r);
		if (dim)
			gtk_widget_add_css_class(row, "nde-drop-dim");
		else
			gtk_widget_remove_css_class(row, "nde-drop-dim");
	}
}

/* Every node's rows, not just one list's: a drag is only valid within the
 * item it started in (hist_drop_valid), and the other nodes must say so. */
static void hist_set_drop_dim(gboolean drag_active);

static GdkContentProvider *on_hist_drag_prepare(GtkDragSource *s,
                                                double x, double y, gpointer row) {
	(void)s; (void)x; (void)y;
	NdeHistRowItem *r = g_object_get_data(G_OBJECT(row), "hist-item");
	if (!hist_row_draggable(r))
		return NULL;   /* cancels the drag */
	GValue v = G_VALUE_INIT;
	g_value_init(&v, G_TYPE_INT64);
	g_value_set_int64(&v, r->record_id);
	GdkContentProvider *p = gdk_content_provider_new_for_value(&v);
	g_value_unset(&v);
	return p;
}

static void on_hist_drag_begin(GtkDragSource *s, GdkDrag *drag, gpointer row) {
	(void)drag;
	NdeHistRowItem *r = g_object_get_data(G_OBJECT(row), "hist-item");
	if (!r) return;
	g_clear_object(&hist_drag_item);
	hist_drag_item = g_object_ref(r);
	GdkPaintable *pt = gtk_widget_paintable_new(GTK_WIDGET(row));
	gtk_drag_source_set_icon(s, pt, 0, 0);
	g_object_unref(pt);
	hist_set_drop_dim(TRUE);
}

static void on_hist_drag_end(GtkDragSource *s, GdkDrag *drag,
                             gboolean delete_data, gpointer row) {
	(void)s; (void)drag; (void)delete_data; (void)row;
	hist_clear_drop_line();
	hist_set_drop_dim(FALSE);
	g_clear_object(&hist_drag_item);
}

static GdkDragAction on_hist_drop_accept_motion(GtkDropTarget *t,
                                                double x, double y, gpointer row) {
	(void)t; (void)x;
	NdeHistRowItem *r = g_object_get_data(G_OBJECT(row), "hist-item");
	if (!hist_drop_valid(r)) {
		if (hist_drop_line_row == row)
			hist_clear_drop_line();
		return 0;
	}
	gboolean after = y > gtk_widget_get_height(GTK_WIDGET(row)) / 2.0;
	hist_show_drop_line(GTK_WIDGET(row), after);
	return GDK_ACTION_MOVE;
}

static void on_hist_drop_leave(GtkDropTarget *t, gpointer row) {
	(void)t;
	if (hist_drop_line_row == row)
		hist_clear_drop_line();
}

/* Shared confirm for drag-reorder drops (same wording + remembered pref as
 * the Move buttons).  @summary is passed in rather than read from
 * hist_drag_item: the confirm happens after the drag has ended (see
 * hist_drop_confirm_idle), by which point drag-end has dropped that ref. */
static gboolean hist_reorder_confirm(const gchar *summary) {
	if (com.pref.gui.silent_hist_move)
		return TRUE;
	gchar *msg = g_strdup_printf("%s\n\n%s", summary ? summary : "",
	                             HIST_EDIT_CONSEQUENCE);
	gboolean confirmed = siril_confirm_dialog_and_remember(_("Move this step?"),
			msg, _("_Move"), &com.pref.gui.silent_hist_move);
	g_free(msg);
	if (com.pref.gui.silent_hist_move)
		writeinitfile();
	return confirmed;
}

/* Deferred tail of a drag-reorder drop.
 *
 * A GtkDropTarget::drop handler must RETURN for GTK to finish the drop, and
 * siril_confirm_dialog_and_remember() runs a nested main loop: asking from
 * inside the handler keeps the drop "active" while that loop dispatches the
 * next drag the user starts, and gtk_drop_begin_event() aborts the process
 * on `assertion failed: (self->active == FALSE)`.  So capture the move and
 * ask from an idle, once the DnD sequence is over. */
struct hist_drop_req {
	gint64   dragged;
	gint64   anchor_id;
	gboolean after;
	gchar   *summary;
};

static gboolean hist_drop_confirm_idle(gpointer p) {
	struct hist_drop_req *req = (struct hist_drop_req *)p;
	if (hist_reorder_confirm(req->summary))
		nde_reorder_start(req->dragged, req->anchor_id, req->after);
	g_free(req->summary);
	g_free(req);
	return G_SOURCE_REMOVE;
}

static gboolean on_hist_drop(GtkDropTarget *t, const GValue *value,
                             double x, double y, gpointer row) {
	(void)t; (void)x;
	if (!G_VALUE_HOLDS(value, G_TYPE_INT64))
		return FALSE;
	gint64 dragged = g_value_get_int64(value);
	NdeHistRowItem *anchor = g_object_get_data(G_OBJECT(row), "hist-item");
	if (!hist_drop_valid(anchor) || anchor->record_id == dragged)
		return FALSE;
	/* Upper half: insert before the target member; lower half: after. */
	gboolean after = y > gtk_widget_get_height(GTK_WIDGET(row)) / 2.0;
	hist_clear_drop_line();

	struct hist_drop_req *req = g_new0(struct hist_drop_req, 1);
	req->dragged   = dragged;
	req->anchor_id = anchor->record_id;
	req->after     = after;
	req->summary   = g_strdup(hist_drag_item && hist_drag_item->summary ?
	                          hist_drag_item->summary : "");
	g_idle_add(hist_drop_confirm_idle, req);
	return TRUE;
}


static void on_hist_row_secondary_pressed(GtkGestureClick *g, int n, double x,
                                          double y, gpointer row);

static void on_hist_row_setup(GtkListItemFactory *f, GtkListItem *item, gpointer u) {
	(void)f; (void)u;
	GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_margin_start(row, 2);
	gtk_widget_set_margin_end  (row, 2);

	GtkWidget *badge = gtk_label_new(NULL);
	gtk_widget_add_css_class(badge, "dim-label");

	/* Lock indicator for frozen/barrier rows — matches the layer-lock icon
	 * used elsewhere in the panel.  Hidden on ordinary rows. */
	GtkWidget *lock = gtk_image_new_from_icon_name("changes-prevent-symbolic");
	gtk_widget_add_css_class(lock, "dim-label");
	gtk_widget_set_visible(lock, FALSE);

	GtkWidget *summary = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(summary), 0.0f);
	gtk_label_set_ellipsize(GTK_LABEL(summary), PANGO_ELLIPSIZE_END);
	/* A common width for the names, so the parameters after them line up
	 * down the node as a column. */
	gtk_label_set_width_chars(GTK_LABEL(summary), 16);

	/* The parameters, dimmed, after the name.  They take the rest of the
	 * row: the graph view shares the window's width between its columns, so
	 * a lone layer's parameters are shown in full and only crowded columns
	 * ellipsize them. */
	GtkWidget *brief = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(brief), 0.0f);
	gtk_label_set_ellipsize(GTK_LABEL(brief), PANGO_ELLIPSIZE_END);
	gtk_widget_set_hexpand(brief, TRUE);
	gtk_widget_add_css_class(brief, "dim-label");

	/* No per-row target column any more: the node this row lives in names
	 * the item, so repeating it on every row was duplication — and for an
	 * item the document no longer lists it printed "deleted layer", which
	 * of a live, still-listed step is simply untrue. */
	gtk_box_append(GTK_BOX(row), badge);
	gtk_box_append(GTK_BOX(row), lock);
	gtk_box_append(GTK_BOX(row), summary);
	gtk_box_append(GTK_BOX(row), brief);
	g_object_set_data(G_OBJECT(item), "hist-brief",   brief);
	g_object_set_data(G_OBJECT(item), "hist-badge",   badge);
	g_object_set_data(G_OBJECT(item), "hist-lock",    lock);
	g_object_set_data(G_OBJECT(item), "hist-summary", summary);

	/* Drag-to-reorder (C5): the row is both drag source and drop target. */
	GtkDragSource *dsrc = gtk_drag_source_new();
	gtk_drag_source_set_actions(dsrc, GDK_ACTION_MOVE);
	g_signal_connect(dsrc, "prepare",    G_CALLBACK(on_hist_drag_prepare), row);
	g_signal_connect(dsrc, "drag-begin", G_CALLBACK(on_hist_drag_begin),  row);
	g_signal_connect(dsrc, "drag-end",   G_CALLBACK(on_hist_drag_end),    row);
	gtk_widget_add_controller(row, GTK_EVENT_CONTROLLER(dsrc));

	GtkDropTarget *dtgt = gtk_drop_target_new(G_TYPE_INT64, GDK_ACTION_MOVE);
	g_signal_connect(dtgt, "enter",  G_CALLBACK(on_hist_drop_accept_motion), row);
	g_signal_connect(dtgt, "motion", G_CALLBACK(on_hist_drop_accept_motion), row);
	g_signal_connect(dtgt, "leave",  G_CALLBACK(on_hist_drop_leave), row);
	g_signal_connect(dtgt, "drop",   G_CALLBACK(on_hist_drop), row);
	gtk_widget_add_controller(row, GTK_EVENT_CONTROLLER(dtgt));

	/* Right-click opens the same step popover a click does. */
	GtkGesture *rc = gtk_gesture_click_new();
	gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(rc), GDK_BUTTON_SECONDARY);
	g_signal_connect(rc, "pressed", G_CALLBACK(on_hist_row_secondary_pressed), row);
	gtk_widget_add_controller(row, GTK_EVENT_CONTROLLER(rc));

	gtk_list_item_set_child(item, row);
}

static void on_hist_row_bind(GtkListItemFactory *f, GtkListItem *item, gpointer u) {
	(void)f; (void)u;
	NdeHistRowItem *r = gtk_list_item_get_item(item);
	GtkWidget *row     = gtk_list_item_get_child(item);
	GtkWidget *badge   = g_object_get_data(G_OBJECT(item), "hist-badge");
	GtkWidget *lock    = g_object_get_data(G_OBJECT(item), "hist-lock");
	GtkWidget *summary = g_object_get_data(G_OBJECT(item), "hist-summary");
	GtkWidget *brief   = g_object_get_data(G_OBJECT(item), "hist-brief");
	if (!r || !row) return;
	g_object_set_data(G_OBJECT(row), "hist-item", r);
	/* The graph view anchors a mask's span bracket on the rows it masked; the
	 * record id is how it finds them (nde_graph_view.h). */
	g_object_set_data_full(G_OBJECT(row), "nde-record-id",
	                       g_memdup2(&r->record_id, sizeof(gint64)), g_free);
	gtk_label_set_text(GTK_LABEL(badge),   r->badge   ? r->badge   : "");
	gtk_label_set_text(GTK_LABEL(summary), r->summary ? r->summary : "");
	gtk_label_set_text(GTK_LABEL(brief),   r->brief   ? r->brief   : "");
	gtk_widget_set_visible(brief, r->brief != NULL);
	{
		/* Tooltip: what was done and when; the popover has the rest. */
		gchar *tip = (r->detail && *r->detail && r->when)
				? g_strdup_printf("%s\n%s", r->detail, r->when)
				: g_strdup((r->detail && *r->detail) ? r->detail : r->when);
		gtk_widget_set_tooltip_text(row, tip);
		g_free(tip);
	}
	/* Barrier and frozen rows carry the lock icon (subtle, next to the
	 * badge); a dead row keeps its dimming — dead wins over frozen. */
	gtk_widget_set_visible(lock, r->barrier || r->frozen);
	/* Undone records (§16) and frozen prefixes both read as dimmed. */
	if (r->dead || r->frozen)
		gtk_widget_add_css_class(row, "dim-label");
	else
		gtk_widget_remove_css_class(row, "dim-label");
}


/* ---- parameter editor (amend) --------------------------------------------
 * A modal window with one GtkEntry per key (keys sorted), an inline error
 * label, and Cancel / Apply.  Apply folds the confirmation in: the
 * consequence line is shown permanently in the dialog, so a click on Apply
 * validates, then amends directly — no second confirm popup.  The window is
 * destroyed on close; no state outlives it. */
struct hist_edit_ctx {
	GtkWidget *window;
	GtkWidget *error_label;
	gint64     record_id;
	GPtrArray *keys;      /* gchar*, sorted — parallel to entries */
	GPtrArray *entries;   /* GtkWidget* (GtkEntry), same order */
};

static void hist_edit_ctx_free(gpointer p) {
	struct hist_edit_ctx *ctx = p;
	g_ptr_array_unref(ctx->keys);
	g_ptr_array_unref(ctx->entries);
	g_free(ctx);
}

static void on_hist_edit_cancel(GtkButton *b, gpointer u) {
	(void)b;
	struct hist_edit_ctx *ctx = u;
	gtk_window_destroy(GTK_WINDOW(ctx->window));
}

/* Client-side check of the assembled blob before the edit is submitted, so the
 * generic History editor refuses obvious nonsense without a round trip through
 * the conductor.  Whatever family the record belongs to (nde_op_class.h). */
static gboolean hist_params_valid(gint64 record_id, const gchar *blob) {
	const nde_record *rec = NULL;
	GPtrArray *snap = nde_history_snapshot(NULL);
	for (guint i = 0; snap && i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		if (r->record_id == record_id) { rec = r; break; }
	}
	gboolean ok = FALSE;
	if (rec) {
		gchar *why = NULL;
		ok = nde_op_class_params_valid(rec->op_id, rec->op_version,
		                               rec->params, blob, &why);
		g_free(why);
	}
	if (snap)
		g_ptr_array_unref(snap);
	return ok;
}

static void on_hist_edit_apply(GtkButton *b, gpointer u) {
	(void)b;
	struct hist_edit_ctx *ctx = u;
	/* Rebuild the blob over the entries in the SAME sorted key order; the
	 * builder re-escapes the values. */
	GString *kv = nde_kv_start();
	for (guint i = 0; i < ctx->keys->len; i++) {
		const char *key = g_ptr_array_index(ctx->keys, i);
		GtkWidget  *entry = g_ptr_array_index(ctx->entries, i);
		const char *val = g_object_get_data(G_OBJECT(entry), "hist-value");
		if (!val)
			val = gtk_editable_get_text(GTK_EDITABLE(entry));
		nde_kv_add_str(kv, key, val ? val : "");
	}
	gchar *blob = nde_kv_end(kv);

	if (!hist_params_valid(ctx->record_id, blob)) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label),
		                   _("These parameters are not valid for this operation"));
		gtk_widget_set_visible(ctx->error_label, TRUE);
		g_free(blob);
		return;   /* keep the dialog open */
	}

	/* refresh via nde_history_changed */
	const gboolean started = nde_amend_start(ctx->record_id, blob);
	g_free(blob);
	if (!started) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label),
		                   _("Not available while processing"));
		gtk_widget_set_visible(ctx->error_label, TRUE);
		return;   /* keep the dialog open */
	}
	gtk_window_destroy(GTK_WINDOW(ctx->window));   /* frees ctx via close */
}

static void open_hist_edit_dialog(NdeHistRowItem *r) {
	GtkWidget *window = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(window),
	                     r->summary ? r->summary : _("Edit parameters"));
	gtk_window_set_modal(GTK_WINDOW(window), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(window),
	                             GTK_WINDOW(lookup_widget("control_window")));
	gtk_window_set_default_size(GTK_WINDOW(window), 360, -1);

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (box, 12);
	gtk_widget_set_margin_end   (box, 12);
	gtk_widget_set_margin_top   (box, 12);
	gtk_widget_set_margin_bottom(box, 12);
	gtk_window_set_child(GTK_WINDOW(window), box);

	struct hist_edit_ctx *ctx = g_new0(struct hist_edit_ctx, 1);
	ctx->window    = window;
	ctx->record_id = r->record_id;
	ctx->keys      = g_ptr_array_new_with_free_func(g_free);
	ctx->entries   = g_ptr_array_new();

	GtkWidget *grid = gtk_grid_new();
	gtk_grid_set_row_spacing   (GTK_GRID(grid), 6);
	gtk_grid_set_column_spacing(GTK_GRID(grid), 8);

	GHashTable *kv = nde_kv_parse(r->params);   /* values already unescaped */
	GList *keys = g_list_sort(g_hash_table_get_keys(kv), (GCompareFunc)g_strcmp0);
	int row = 0;
	for (GList *l = keys; l; l = l->next, row++) {
		const char *key = l->data;
		const char *val = g_hash_table_lookup(kv, key);
		GtkWidget *label = gtk_label_new(key);
		gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
		GtkWidget *entry = gtk_entry_new();
		gchar *shown = hist_value_to_show(val);
		gtk_editable_set_text(GTK_EDITABLE(entry), shown);
		if (g_strcmp0(shown, val ? val : "")) {
			/* not editable: keep the value for Apply */
			gtk_widget_set_sensitive(entry, FALSE);
			g_object_set_data_full(G_OBJECT(entry), "hist-value", g_strdup(val), g_free);
		}
		g_free(shown);
		gtk_widget_set_hexpand(entry, TRUE);
		gtk_grid_attach(GTK_GRID(grid), label, 0, row, 1, 1);
		gtk_grid_attach(GTK_GRID(grid), entry, 1, row, 1, 1);
		g_ptr_array_add(ctx->keys, g_strdup(key));
		g_ptr_array_add(ctx->entries, entry);
	}
	g_list_free(keys);
	g_hash_table_unref(kv);
	gtk_box_append(GTK_BOX(box), grid);

	ctx->error_label = gtk_label_new(NULL);
	gtk_label_set_wrap(GTK_LABEL(ctx->error_label), TRUE);
	gtk_label_set_xalign(GTK_LABEL(ctx->error_label), 0.0f);
	gtk_widget_add_css_class(ctx->error_label, "error");
	gtk_widget_set_visible(ctx->error_label, FALSE);
	gtk_box_append(GTK_BOX(box), ctx->error_label);

	GtkWidget *consequence = gtk_label_new(hist_edit_consequence(r));
	gtk_label_set_wrap(GTK_LABEL(consequence), TRUE);
	gtk_label_set_xalign(GTK_LABEL(consequence), 0.0f);
	gtk_widget_add_css_class(consequence, "dim-label");
	gtk_box_append(GTK_BOX(box), consequence);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *apply  = gtk_button_new_with_label(_("Apply"));
	gtk_widget_add_css_class(apply, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), cancel);
	gtk_box_append(GTK_BOX(bbox), apply);
	gtk_box_append(GTK_BOX(box), bbox);

	/* ctx lifetime follows the window. */
	g_object_set_data_full(G_OBJECT(window), "hist-edit-ctx", ctx,
	                       hist_edit_ctx_free);
	g_signal_connect(cancel, "clicked", G_CALLBACK(on_hist_edit_cancel), ctx);
	g_signal_connect(apply,  "clicked", G_CALLBACK(on_hist_edit_apply),  ctx);
	gtk_window_present(GTK_WINDOW(window));
}

/* ---- editing a composite step (merge down / flatten) --------------------
 * Its params are not an operation's parameters but a record of the document
 * it consumed, most of which must not change (nde_composite.h).  The generic
 * kv grid would offer all of it as free text, so this dialog offers the part
 * that IS editable — how each consumed layer was composited — and rebuilds
 * the blob over the recorded one, leaving every other key alone.        */

struct comp_edit_row {
	guint      index;      /* input index, or group index when is_group */
	gboolean   is_group;   /* selects the "g%u_" key prefix over "i%u_" */
	GtkWidget *opacity;    /* GtkSpinButton */
	GtkWidget *blend;      /* GtkDropDown */
	GtkWidget *visible;    /* GtkCheckButton */
};

/* Pass-through is a group-only mode and a group is documented as either
 * pass-through or normal (image_format_flis.h).  Offering the full list to
 * both would only earn a validation failure on Apply. */
static gboolean comp_blend_offered(gboolean for_group, flis_blend_mode_t m) {
	return for_group ? (m == FLIS_BLEND_NORMAL || m == FLIS_BLEND_PASS_THROUGH)
	                 : (m != FLIS_BLEND_PASS_THROUGH);
}

static GtkWidget *comp_blend_dropdown_new(gboolean for_group, gint current) {
	GtkStringList *bl = gtk_string_list_new(NULL);
	guint sel = 0, n = 0;
	for (int k = 0; k < N_BLENDS; k++) {
		if (!comp_blend_offered(for_group, blend_mode_for_index_table[k]))
			continue;
		if (blend_mode_for_index_table[k] == (flis_blend_mode_t)current)
			sel = n;
		gtk_string_list_append(bl, _(blend_names[k]));
		n++;
	}
	GtkWidget *dd = gtk_drop_down_new(G_LIST_MODEL(bl), NULL);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(dd), sel);
	gtk_widget_set_hexpand(dd, TRUE);
	return dd;
}

/* The inverse: which blend mode the Nth offered entry stands for. */
static flis_blend_mode_t comp_blend_at(gboolean for_group, guint sel) {
	guint n = 0;
	for (int k = 0; k < N_BLENDS; k++) {
		if (!comp_blend_offered(for_group, blend_mode_for_index_table[k]))
			continue;
		if (n++ == sel)
			return blend_mode_for_index_table[k];
	}
	return FLIS_BLEND_NORMAL;
}

struct comp_edit_ctx {
	GtkWidget *window;
	GtkWidget *error_label;
	gint64     record_id;
	gchar     *params;     /* the recorded blob, overridden on apply */
	GArray    *rows;
};

static void comp_edit_ctx_free(gpointer p) {
	struct comp_edit_ctx *ctx = p;
	g_array_free(ctx->rows, TRUE);
	g_free(ctx->params);
	g_free(ctx);
}

static void on_comp_edit_cancel(GtkButton *b, gpointer u) {
	(void)b;
	struct comp_edit_ctx *ctx = u;
	gtk_window_destroy(GTK_WINDOW(ctx->window));
}

static void on_comp_edit_apply(GtkButton *b, gpointer u) {
	(void)b;
	struct comp_edit_ctx *ctx = u;
	GHashTable *kv = nde_kv_parse(ctx->params);
	for (guint i = 0; i < ctx->rows->len; i++) {
		const struct comp_edit_row *row = &g_array_index(ctx->rows, struct comp_edit_row, i);
		const char *p = row->is_group ? "g" : "i";
		const flis_blend_mode_t blend = comp_blend_at(row->is_group,
		                    gtk_drop_down_get_selected(GTK_DROP_DOWN(row->blend)));
		g_hash_table_insert(kv, g_strdup_printf("%s%u_opacity", p, row->index),
		                    g_strdup_printf("%.6f",
		                        gtk_spin_button_get_value(GTK_SPIN_BUTTON(row->opacity))));
		g_hash_table_insert(kv, g_strdup_printf("%s%u_blend", p, row->index),
		                    g_strdup_printf("%d", (int)blend));
		g_hash_table_insert(kv, g_strdup_printf("%s%u_visible", p, row->index),
		                    g_strdup_printf("%d",
		                        gtk_check_button_get_active(GTK_CHECK_BUTTON(row->visible)) ? 1 : 0));
	}
	/* Re-emit every key: the ones not touched above carry through unchanged,
	 * which is what keeps the edit from rewiring anything. */
	GString *out = nde_kv_start();
	GList *keys = g_list_sort(g_hash_table_get_keys(kv), (GCompareFunc)g_strcmp0);
	for (GList *l = keys; l; l = l->next)
		nde_kv_add_str(out, l->data, g_hash_table_lookup(kv, l->data));
	g_list_free(keys);
	g_hash_table_unref(kv);
	gchar *blob = nde_kv_end(out);

	gchar *why = NULL;
	if (!nde_composite_validate(ctx->params, blob, &why)) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label), why ? why : "");
		gtk_widget_set_visible(ctx->error_label, TRUE);
		g_free(why);
		g_free(blob);
		return;   /* keep the dialog open */
	}
	g_free(why);
	/* refresh via nde_history_changed */
	const gboolean started = nde_amend_start(ctx->record_id, blob);
	g_free(blob);
	if (!started) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label),
		                   _("Not available while processing"));
		gtk_widget_set_visible(ctx->error_label, TRUE);
		return;   /* keep the dialog open */
	}
	gtk_window_destroy(GTK_WINDOW(ctx->window));   /* frees ctx via close */
}

/* TRUE when the dialog was opened; FALSE when there is nothing it can offer
 * (a record from before the composite format, which is not amendable anyway). */
static gboolean open_composite_edit_dialog(NdeHistRowItem *r) {
	nde_composite_state *st = nde_composite_state_parse(r->params);
	if (!st)
		return FALSE;

	GtkWidget *window = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(window), r->summary ? r->summary : _("Edit step"));
	gtk_window_set_modal(GTK_WINDOW(window), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(window),
	                             GTK_WINDOW(lookup_widget("control_window")));
	gtk_window_set_default_size(GTK_WINDOW(window), 420, -1);

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (box, 12);
	gtk_widget_set_margin_end   (box, 12);
	gtk_widget_set_margin_top   (box, 12);
	gtk_widget_set_margin_bottom(box, 12);
	gtk_window_set_child(GTK_WINDOW(window), box);

	struct comp_edit_ctx *ctx = g_new0(struct comp_edit_ctx, 1);
	ctx->window    = window;
	ctx->record_id = r->record_id;
	ctx->params    = g_strdup(r->params);
	ctx->rows      = g_array_new(FALSE, TRUE, sizeof(struct comp_edit_row));

	GtkWidget *grid = gtk_grid_new();
	gtk_grid_set_row_spacing   (GTK_GRID(grid), 6);
	gtk_grid_set_column_spacing(GTK_GRID(grid), 8);
	int gridrow = 0;
	for (guint i = 0; i < st->inputs->len; i++) {
		const nde_composite_input *in = &g_array_index(st->inputs, nde_composite_input, i);
		/* Merge-down paints its bottom input raw and RETAINS its blend mode
		 * and opacity on the surviving layer, where the Layers panel already
		 * edits them.  Offering them here would be a second, dead control. */
		if (i == 0 && st->raw_first)
			continue;
		GtkWidget *name = gtk_label_new(in->name && *in->name ? in->name : _("(unnamed)"));
		gtk_label_set_xalign(GTK_LABEL(name), 0.0f);
		gtk_widget_add_css_class(name, "heading");
		gtk_grid_attach(GTK_GRID(grid), name, 0, gridrow++, 2, 1);

		struct comp_edit_row row = { .index = i };
		gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Opacity")), 0, gridrow, 1, 1);
		row.opacity = gtk_spin_button_new_with_range(0.0, 1.0, 0.01);
		gtk_spin_button_set_digits(GTK_SPIN_BUTTON(row.opacity), 3);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(row.opacity), in->opacity);
		gtk_widget_set_hexpand(row.opacity, TRUE);
		gtk_grid_attach(GTK_GRID(grid), row.opacity, 1, gridrow++, 1, 1);

		gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Blend")), 0, gridrow, 1, 1);
		row.blend = comp_blend_dropdown_new(FALSE, in->blend_mode);
		gtk_grid_attach(GTK_GRID(grid), row.blend, 1, gridrow++, 1, 1);

		row.visible = gtk_check_button_new_with_label(_("Visible"));
		gtk_check_button_set_active(GTK_CHECK_BUTTON(row.visible), in->visible);
		gtk_grid_attach(GTK_GRID(grid), row.visible, 1, gridrow++, 1, 1);
		g_array_append_val(ctx->rows, row);
	}
	/* Groups the composite pre-composited.  Their properties modify every
	 * member at once, and after a flatten the group is gone from the Layers
	 * panel, so this is the only place left that can reach them. */
	for (guint i = 0; i < st->groups->len; i++) {
		const nde_composite_group *g = &g_array_index(st->groups, nde_composite_group, i);
		gchar *title = g->name && *g->name ? g_strdup_printf(_("Group '%s'"), g->name)
		                                   : g_strdup(_("Group"));
		GtkWidget *name = gtk_label_new(title);
		g_free(title);
		gtk_label_set_xalign(GTK_LABEL(name), 0.0f);
		gtk_widget_add_css_class(name, "heading");
		gtk_grid_attach(GTK_GRID(grid), name, 0, gridrow++, 2, 1);

		struct comp_edit_row row = { .index = i, .is_group = TRUE };
		gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Opacity")), 0, gridrow, 1, 1);
		row.opacity = gtk_spin_button_new_with_range(0.0, 1.0, 0.01);
		gtk_spin_button_set_digits(GTK_SPIN_BUTTON(row.opacity), 3);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(row.opacity), g->opacity);
		gtk_widget_set_hexpand(row.opacity, TRUE);
		gtk_grid_attach(GTK_GRID(grid), row.opacity, 1, gridrow++, 1, 1);

		gtk_grid_attach(GTK_GRID(grid), gtk_label_new(_("Blend")), 0, gridrow, 1, 1);
		row.blend = comp_blend_dropdown_new(TRUE, g->blend_mode);
		gtk_grid_attach(GTK_GRID(grid), row.blend, 1, gridrow++, 1, 1);

		row.visible = gtk_check_button_new_with_label(_("Visible"));
		gtk_check_button_set_active(GTK_CHECK_BUTTON(row.visible), g->visible);
		gtk_grid_attach(GTK_GRID(grid), row.visible, 1, gridrow++, 1, 1);
		g_array_append_val(ctx->rows, row);
	}
	nde_composite_state_free(st);
	gtk_box_append(GTK_BOX(box), grid);

	ctx->error_label = gtk_label_new(NULL);
	gtk_label_set_wrap(GTK_LABEL(ctx->error_label), TRUE);
	gtk_label_set_xalign(GTK_LABEL(ctx->error_label), 0.0f);
	gtk_widget_add_css_class(ctx->error_label, "error");
	gtk_widget_set_visible(ctx->error_label, FALSE);
	gtk_box_append(GTK_BOX(box), ctx->error_label);

	GtkWidget *consequence = gtk_label_new(hist_edit_consequence(r));
	gtk_label_set_wrap(GTK_LABEL(consequence), TRUE);
	gtk_label_set_xalign(GTK_LABEL(consequence), 0.0f);
	gtk_widget_add_css_class(consequence, "dim-label");
	gtk_box_append(GTK_BOX(box), consequence);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *apply  = gtk_button_new_with_label(_("Apply"));
	gtk_widget_add_css_class(apply, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), cancel);
	gtk_box_append(GTK_BOX(bbox), apply);
	gtk_box_append(GTK_BOX(box), bbox);

	g_object_set_data_full(G_OBJECT(window), "comp-edit-ctx", ctx, comp_edit_ctx_free);
	g_signal_connect(cancel, "clicked", G_CALLBACK(on_comp_edit_cancel), ctx);
	g_signal_connect(apply,  "clicked", G_CALLBACK(on_comp_edit_apply),  ctx);
	gtk_window_present(GTK_WINDOW(window));
	return TRUE;
}

/* ---- editing a compositing-state step (opacity/blend/visible/tint) ------
 * One property each, and each has a natural control.  The generic kv grid
 * offered them as free text, which for a blend mode meant typing the enum
 * value — 512 for Lighten.                                              */

struct prop_edit_ctx {
	GtkWidget *window;
	GtkWidget *error_label;
	GtkWidget *control;    /* spin / dropdown / check, per op */
	gint64     record_id;
	gchar     *op_id;
};

static void prop_edit_ctx_free(gpointer p) {
	struct prop_edit_ctx *ctx = p;
	g_free(ctx->op_id);
	g_free(ctx);
}

static void on_prop_edit_cancel(GtkButton *b, gpointer u) {
	(void)b;
	struct prop_edit_ctx *ctx = u;
	gtk_window_destroy(GTK_WINDOW(ctx->window));
}

static void on_prop_edit_apply(GtkButton *b, gpointer u) {
	(void)b;
	struct prop_edit_ctx *ctx = u;
	GString *kv = nde_kv_start();
	if (!g_strcmp0(ctx->op_id, "layer.set_opacity")) {
		nde_kv_add_float(kv, "opacity",
		                 (float)gtk_spin_button_get_value(GTK_SPIN_BUTTON(ctx->control)));
	} else if (!g_strcmp0(ctx->op_id, "layer.set_blend")) {
		guint sel = gtk_drop_down_get_selected(GTK_DROP_DOWN(ctx->control));
		nde_kv_add_int(kv, "blend", (gint64)comp_blend_at(FALSE, sel));
	} else if (!g_strcmp0(ctx->op_id, "layer.set_tint")) {
		GtkWidget *chk = g_object_get_data(G_OBJECT(ctx->control), "tint-check");
		GtkWidget *btn = g_object_get_data(G_OBJECT(ctx->control), "tint-color");
		gboolean tinted = gtk_check_button_get_active(GTK_CHECK_BUTTON(chk));
		nde_kv_add_bool(kv, "tinted", tinted);
		if (tinted) {
			const GdkRGBA *rgba = gtk_color_dialog_button_get_rgba(
					GTK_COLOR_DIALOG_BUTTON(btn));
			nde_kv_add_double(kv, "r", rgba ? rgba->red   : 1.0);
			nde_kv_add_double(kv, "g", rgba ? rgba->green : 1.0);
			nde_kv_add_double(kv, "b", rgba ? rgba->blue  : 1.0);
		}
	} else {
		nde_kv_add_bool(kv, "visible",
		                gtk_check_button_get_active(GTK_CHECK_BUTTON(ctx->control)));
	}
	gchar *blob = nde_kv_end(kv);

	gchar *why = NULL;
	if (!nde_compositing_validate(ctx->op_id, blob, &why)) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label), why ? why : "");
		gtk_widget_set_visible(ctx->error_label, TRUE);
		g_free(why);
		g_free(blob);
		return;   /* keep the dialog open */
	}
	g_free(why);
	/* refresh via nde_history_changed */
	const gboolean started = nde_amend_start(ctx->record_id, blob);
	g_free(blob);
	if (!started) {
		gtk_label_set_text(GTK_LABEL(ctx->error_label),
		                   _("Not available while processing"));
		gtk_widget_set_visible(ctx->error_label, TRUE);
		return;   /* keep the dialog open */
	}
	gtk_window_destroy(GTK_WINDOW(ctx->window));   /* frees ctx via close */
}

static gboolean open_compositing_edit_dialog(NdeHistRowItem *r) {
	GHashTable *kv = nde_kv_parse(r->params);
	GtkWidget *control = NULL;
	const char *label = NULL;
	if (!g_strcmp0(r->op_id, "layer.set_opacity")) {
		float v = 1.f;
		nde_kv_get_float(kv, "opacity", &v);
		control = gtk_spin_button_new_with_range(0.0, 1.0, 0.01);
		gtk_spin_button_set_digits(GTK_SPIN_BUTTON(control), 3);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(control), v);
		label = _("Opacity");
	} else if (!g_strcmp0(r->op_id, "layer.set_blend")) {
		gint64 v = FLIS_BLEND_NORMAL;
		nde_kv_get_int(kv, "blend", &v);
		control = comp_blend_dropdown_new(FALSE, (gint)v);
		label = _("Blend");
	} else if (!g_strcmp0(r->op_id, "layer.set_visible")) {
		gboolean v = TRUE;
		nde_kv_get_bool(kv, "visible", &v);
		control = gtk_check_button_new_with_label(_("Visible"));
		gtk_check_button_set_active(GTK_CHECK_BUTTON(control), v);
	} else if (!g_strcmp0(r->op_id, "layer.set_tint")) {
		gboolean tinted = FALSE;
		double tr = 1.0, tg = 1.0, tb = 1.0;
		nde_kv_get_bool(kv, "tinted", &tinted);
		nde_kv_get_double(kv, "r", &tr);
		nde_kv_get_double(kv, "g", &tg);
		nde_kv_get_double(kv, "b", &tb);
		control = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
		GtkWidget *chk = gtk_check_button_new_with_label(_("Tinted"));
		gtk_check_button_set_active(GTK_CHECK_BUTTON(chk), tinted);
		GtkColorDialog *cd = gtk_color_dialog_new();
		GtkWidget *btn = gtk_color_dialog_button_new(cd);
		GdkRGBA rgba = { (float)tr, (float)tg, (float)tb, 1.0f };
		gtk_color_dialog_button_set_rgba(GTK_COLOR_DIALOG_BUTTON(btn), &rgba);
		gtk_box_append(GTK_BOX(control), chk);
		gtk_box_append(GTK_BOX(control), btn);
		g_object_set_data(G_OBJECT(control), "tint-check", chk);
		g_object_set_data(G_OBJECT(control), "tint-color", btn);
		label = _("Tint");
	}
	g_hash_table_unref(kv);
	if (!control)
		return FALSE;

	GtkWidget *window = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(window), r->summary ? r->summary : _("Edit step"));
	gtk_window_set_modal(GTK_WINDOW(window), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(window),
	                             GTK_WINDOW(lookup_widget("control_window")));
	gtk_window_set_default_size(GTK_WINDOW(window), 340, -1);

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (box, 12);
	gtk_widget_set_margin_end   (box, 12);
	gtk_widget_set_margin_top   (box, 12);
	gtk_widget_set_margin_bottom(box, 12);
	gtk_window_set_child(GTK_WINDOW(window), box);

	struct prop_edit_ctx *ctx = g_new0(struct prop_edit_ctx, 1);
	ctx->window    = window;
	ctx->control   = control;
	ctx->record_id = r->record_id;
	ctx->op_id     = g_strdup(r->op_id);

	GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
	if (label) {
		GtkWidget *lbl = gtk_label_new(label);
		gtk_label_set_xalign(GTK_LABEL(lbl), 0.0f);
		gtk_box_append(GTK_BOX(row), lbl);
	}
	gtk_widget_set_hexpand(control, TRUE);
	gtk_box_append(GTK_BOX(row), control);
	gtk_box_append(GTK_BOX(box), row);

	ctx->error_label = gtk_label_new(NULL);
	gtk_label_set_wrap(GTK_LABEL(ctx->error_label), TRUE);
	gtk_label_set_xalign(GTK_LABEL(ctx->error_label), 0.0f);
	gtk_widget_add_css_class(ctx->error_label, "error");
	gtk_widget_set_visible(ctx->error_label, FALSE);
	gtk_box_append(GTK_BOX(box), ctx->error_label);

	GtkWidget *consequence = gtk_label_new(hist_edit_consequence(r));
	gtk_label_set_wrap(GTK_LABEL(consequence), TRUE);
	gtk_label_set_xalign(GTK_LABEL(consequence), 0.0f);
	gtk_widget_add_css_class(consequence, "dim-label");
	gtk_box_append(GTK_BOX(box), consequence);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *apply  = gtk_button_new_with_label(_("Apply"));
	gtk_widget_add_css_class(apply, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), cancel);
	gtk_box_append(GTK_BOX(bbox), apply);
	gtk_box_append(GTK_BOX(box), bbox);

	g_object_set_data_full(G_OBJECT(window), "prop-edit-ctx", ctx, prop_edit_ctx_free);
	g_signal_connect(cancel, "clicked", G_CALLBACK(on_prop_edit_cancel), ctx);
	g_signal_connect(apply,  "clicked", G_CALLBACK(on_prop_edit_apply),  ctx);
	gtk_window_present(GTK_WINDOW(window));
	return TRUE;
}

static void on_hist_edit_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!g_panel || !g_panel->hist_popover_row)
		return;
	NdeHistRowItem *r = g_panel->hist_popover_row;
	if (!r->amendable || !r->params)
		return;
	gtk_popover_popdown(GTK_POPOVER(g_panel->hist_popover));
	/* A composite step's own editor: what it consumed is in its params too,
	 * and only some of it may change. */
	if (nde_composite_is_op(r->op_id) && open_composite_edit_dialog(r))
		return;
	/* A compositing-state step: one property, and a blend mode means a name
	 * rather than the enum value the kv grid would put in an entry box. */
	if (nde_compositing_is_op(r->op_id) && open_compositing_edit_dialog(r))
		return;
	/* Native editor next.  A layer merged or flattened away keeps its editors:
	 * it cannot be made active, so a live-preview amend borrows the display
	 * and the change reaches the image through the composite that consumed the
	 * layer (nde_replay.h). */
	if (nde_editor_open(r->op_id, r->record_id))
		return;
	open_hist_edit_dialog(r);
}

static const char *hist_move_disabled_reason(const NdeHistRowItem *r,
                                             gboolean up);

/* Open an insertion point before the popover's row: the image reverts to the
 * state just before that step and whatever the user does next is recorded
 * there.  The banner in the panel carries the two exits. */
static void on_hist_insert_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!g_panel || !g_panel->hist_popover_row)
		return;
	NdeHistRowItem *r = g_panel->hist_popover_row;
	gtk_popover_popdown(GTK_POPOVER(g_panel->hist_popover));
	/* Same consequence as any other history edit, plus the mode itself. */
	gchar *msg = g_strdup_printf("%s\n\n%s",
	                             r->summary ? r->summary : "",
	                             _("The image will show the state just before this step. "
	                               "Operations you apply are inserted here, and finishing "
	                               "recomputes this step and everything after it.\n\n"
	                               "This clears the undo history."));
	gboolean confirmed = siril_confirm_dialog(_("Insert steps before this one?"), msg,
	                                          _("_Insert here"));
	g_free(msg);
	if (confirmed)
		nde_edit_at_start(r->record_id, NULL, NULL);   /* banner via nde_history_changed */
}

static void on_hist_insert_done(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	nde_edit_at_end(TRUE);
}

static void on_hist_insert_cancel(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	nde_edit_at_end(FALSE);
}

static void on_hist_delete_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!g_panel || !g_panel->hist_popover_row)
		return;
	NdeHistRowItem *r = g_panel->hist_popover_row;
	gtk_popover_popdown(GTK_POPOVER(g_panel->hist_popover));

	/* Undoing a merge or a flatten is not deleting a step, it is a bulk undo
	 * to just before it: the consumed layers come back and everything built
	 * on the result goes.  It is asked EVERY time and never remembered — the
	 * amount of work it can discard varies with each one, so a decision made
	 * once is not a decision made for the next. */
	if (nde_composite_is_op(r->op_id)) {
		guint n_layers = 0, n_discarded = 0;
		gchar *err = NULL;
		gchar *steps = nde_composite_undo_describe(r->record_id, &n_layers,
		                                          &n_discarded, &err);
		if (!steps) {
			siril_message_dialog(GTK_MESSAGE_WARNING,
			                     _("This step cannot be undone"),
			                     err ? err : _("the reason is not known"));
			g_free(err);
			return;
		}
		g_free(err);
		gchar *msg = g_strdup_printf(
			ngettext("%u layer will come back, and everything done since will "
			         "be discarded — %u step:\n\n%s\nThis cannot be undone in "
			         "its turn.",
			         "%u layers will come back, and everything done since will "
			         "be discarded — %u steps:\n\n%s\nThis cannot be undone in "
			         "its turn.", n_layers),
			n_layers, n_discarded, steps);
		g_free(steps);
		gboolean confirmed = siril_confirm_dialog(_("Undo this merge?"), msg,
		                                          _("_Undo the merge"));
		g_free(msg);
		if (confirmed)
			nde_composite_undo_start(r->record_id);
		return;
	}

	if (!r->deletable)
		return;
	gchar *msg = g_strdup_printf("%s\n\n%s",
	                             r->summary ? r->summary : "",
	                             hist_edit_consequence(r));
	gboolean confirmed = siril_confirm_dialog(_("Delete this step?"), msg,
	                                          _("_Delete"));
	g_free(msg);
	if (confirmed)
		nde_delete_start(r->record_id);   /* refresh via nde_history_changed */
}

/* Move the popover's row before its previous chain member (@up) or after its
 * next chain member.  The anchor is the ADJACENT CHAIN MEMBER of the same
 * item, not the adjacent panel row.  Confirms first (a move rewrites the
 * lineage, like Delete). */
static void hist_move_clicked(gboolean up) {
	if (!g_panel || !g_panel->hist_popover_row)
		return;
	NdeHistRowItem *r = g_panel->hist_popover_row;
	if (hist_move_disabled_reason(r, up) != NULL)
		return;
	gint64 anchor = up ? r->prev_member_id : r->next_member_id;
	if (!anchor)
		return;
	gint64 record_id = r->record_id;
	gtk_popover_popdown(GTK_POPOVER(g_panel->hist_popover));

	gboolean confirmed = TRUE;
	if (!com.pref.gui.silent_hist_move) {
		gchar *msg = g_strdup_printf("%s\n\n%s",
		                             r->summary ? r->summary : "",
		                             HIST_EDIT_CONSEQUENCE);
		confirmed = siril_confirm_dialog_and_remember(
				up ? _("Move this step up?") : _("Move this step down?"),
				msg, _("_Move"), &com.pref.gui.silent_hist_move);
		g_free(msg);
		if (com.pref.gui.silent_hist_move)
			writeinitfile();   /* persist "don't ask again" right away */
	}
	if (confirmed)
		/* Move up = before the previous member; Move down = after the next
		 * member.  Refresh arrives via nde_history_changed. */
		nde_reorder_start(record_id, anchor, /*after=*/ up ? FALSE : TRUE);
}

static void on_hist_move_up_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	hist_move_clicked(TRUE);
}

static void on_hist_move_down_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	hist_move_clicked(FALSE);
}

/* First applicable reason a row's Edit/Delete button is greyed out, in plain
 * language; NULL when the button is enabled.  @is_edit selects the extra
 * amendable/deletable requirement. */
static const char *hist_action_disabled_reason(const NdeHistRowItem *r,
                                                gboolean is_edit) {
	if (r->dead)
		return _("This step has been undone");
	if (nde_history_is_stale())
		return _("The image was modified outside the recorded history");
	if (processing_is_job_active())
		return _("Not available while processing");
	if (nde_amend_preview_active())
		return _("Another history step is being edited");
	/* A frozen prefix step (before the last opaque step) is fully locked;
	 * the last opaque step itself can still be deleted to unlock the rest. */
	if (r->frozen && !r->last_barrier)
		return _("Locked by a later opaque step");
	if (r->last_barrier && is_edit)
		return _("Opaque steps cannot be edited");
	if (is_edit && (!r->amendable || !r->params))
		return _("Opaque steps cannot be edited");
	/* A composite is not deletable as a step — nde_record_deletable refuses
	 * every DOCUMENT-scope record and should — but it CAN be undone, which
	 * restores the document rather than editing a chain.  The button offers
	 * that instead, and says so. */
	if (!is_edit && nde_composite_is_op(r->op_id))
		return NULL;
	if (!is_edit && !r->deletable)
		return _("Structural steps cannot be deleted");
	return NULL;
}

/* First applicable reason a row's Move up/down button is greyed out, in plain
 * language; NULL when the button is enabled.  A move re-orders the record
 * relative to its ADJACENT CHAIN MEMBER (@up: the previous member; else the
 * next member).  The engine re-validates anyway; this mirrors it so the
 * tooltip explains the first blocker.  Shares the generic disables with the
 * Edit/Delete path. */
static const char *hist_move_disabled_reason(const NdeHistRowItem *r,
                                             gboolean up) {
	if (r->dead)
		return _("This step has been undone");
	if (nde_history_is_stale())
		return _("The image was modified outside the recorded history");
	if (processing_is_job_active())
		return _("Not available while processing");
	if (nde_amend_preview_active())
		return _("Another history step is being edited");
	/* A move rewrites the pixel lineage, so it obeys the amend/delete policy:
	 * the record must be amendable and deletable, and both it and the target
	 * neighbour must lie in the editable tail (crossing an opaque barrier is
	 * refused). */
	/* Opacity, blend and visibility are not pixel-chain members: the
	 * compositor reads whatever they stand at, it does not replay them in
	 * order, so moving one would change nothing.  Saying "only steps after
	 * the last opaque step can be moved" was simply untrue of them. */
	if (nde_compositing_is_op(r->op_id))
		return _("Opacity, blend mode and visibility are read as they stand "
		         "rather than replayed in order, so moving this step would "
		         "change nothing");
	/* The merge that produced an item is where that item begins; nothing can
	 * precede it, in either direction of travel.  The same rule "Insert
	 * before…" states below.  The engine refuses both regardless — a
	 * composite is not a reorderable record, and nde_reorder_execute rejects
	 * a destination of 0 on a merge-born chain — so this is the tooltip, not
	 * the enforcement. */
	if (r->is_origin)
		return _("This step produced the image, so it has to stay first");
	if (up && r->prev_is_origin)
		return _("The step above produced the image, so nothing can come "
		         "before it. Move this step within one of the layers the "
		         "merge consumed instead.");
	if (!r->amendable || !r->deletable || !r->in_tail)
		return _("Only steps after the last opaque step can be moved");
	gint64 neighbour = up ? r->prev_member_id : r->next_member_id;
	gboolean neighbour_in_tail = up ? r->prev_in_tail : r->next_in_tail;
	if (!neighbour)
		return up ? _("This is already the first movable step")
		          : _("This is already the last movable step");
	if (!neighbour_in_tail)
		return _("Only steps after the last opaque step can be moved");
	return NULL;
}

/* First applicable reason the row's "Insert before…" button is greyed out.
 * An insertion is closed by re-running the anchor over the inserted work, so
 * the anchor must be a replayable chain member in the editable tail — which
 * an opaque step never is, even though it is a perfectly good row to look at. */
static const char *hist_insert_disabled_reason(const NdeHistRowItem *r) {
	if (r->dead)
		return _("This step has been undone");
	if (nde_history_is_stale())
		return _("The image was modified outside the recorded history");
	if (processing_is_job_active())
		return _("Not available while processing");
	if (nde_amend_preview_active())
		return _("Another history step is being edited");
	if (r->barrier)
		return _("Opaque steps cannot be recomputed, so nothing can be inserted before them");
	if (!r->in_tail)
		return _("Only steps after the last opaque step can host an insertion");
	/* A composite is the first record of the item it produced, so there is no
	 * position before it to insert into — the steps that came earlier belong
	 * to the inputs it consumed, not to this item. */
	if (nde_composite_is_op(r->op_id))
		return _("This step produced the image, so nothing can come before it. "
		         "Insert into one of the layers it consumed instead.");
	return NULL;
}

/* Build the step popover (once).  Its button row is also what sets the
 * history window's minimum width — see hist_window_fit_actions(). */
static void hist_popover_ensure(void) {
	if (g_panel->hist_popover)
		return;
	g_panel->hist_popover = gtk_popover_new();
	/* Parented to the CONTAINER, not to the list view that raised the
	 * popover: node list views are destroyed and rebuilt on every
	 * refresh, and the popover outlives them. */
	gtk_widget_set_parent(g_panel->hist_popover, g_panel->hist_container);

	GtkWidget *pbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	gtk_widget_set_margin_start (pbox, 6);
	gtk_widget_set_margin_end   (pbox, 6);
	gtk_widget_set_margin_top   (pbox, 6);
	gtk_widget_set_margin_bottom(pbox, 6);

	/* What the step is and did, in words. */
	g_panel->hist_popover_title = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_popover_title), 0.0f);
	gtk_widget_add_css_class(g_panel->hist_popover_title, "heading");
	gtk_box_append(GTK_BOX(pbox), g_panel->hist_popover_title);

	g_panel->hist_popover_label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_popover_label), 0.0f);
	gtk_label_set_wrap(GTK_LABEL(g_panel->hist_popover_label), TRUE);
	gtk_label_set_max_width_chars(GTK_LABEL(g_panel->hist_popover_label), 60);
	gtk_box_append(GTK_BOX(pbox), g_panel->hist_popover_label);

	g_panel->hist_popover_when = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_popover_when), 0.0f);
	gtk_widget_add_css_class(g_panel->hist_popover_when, "dim-label");
	gtk_box_append(GTK_BOX(pbox), g_panel->hist_popover_when);

	/* The record's identity and raw parameters, out of the way.  One line
	 * per recorded parameter, and a composite records fifteen of them PER
	 * INPUT — a three-layer flatten runs to fifty lines.  A bare label
	 * cannot shrink (its minimum height is its natural height), so such a
	 * popover asked for more than the window had and GTK simply never
	 * mapped it.  Scrolled, its minimum is small and it fits. */
	g_panel->hist_popover_tech = gtk_label_new(NULL);
	gtk_label_set_selectable(GTK_LABEL(g_panel->hist_popover_tech), TRUE);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_popover_tech), 0.0f);
	gtk_label_set_max_width_chars(GTK_LABEL(g_panel->hist_popover_tech), 60);
	gtk_widget_add_css_class(g_panel->hist_popover_tech, "monospace");
	GtkWidget *detail_sw = gtk_scrolled_window_new();
	gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(detail_sw),
	                               GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
	gtk_scrolled_window_set_propagate_natural_width(GTK_SCROLLED_WINDOW(detail_sw), TRUE);
	gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(detail_sw), TRUE);
	gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(detail_sw), 220);
	gtk_scrolled_window_set_max_content_width(GTK_SCROLLED_WINDOW(detail_sw), 520);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(detail_sw),
	                              g_panel->hist_popover_tech);
	g_panel->hist_popover_expander = gtk_expander_new(_("Details"));
	gtk_expander_set_child(GTK_EXPANDER(g_panel->hist_popover_expander), detail_sw);
	gtk_box_append(GTK_BOX(pbox), g_panel->hist_popover_expander);

	GtkWidget *actions = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	g_panel->hist_popover_actions = actions;
	gtk_widget_set_halign(actions, GTK_ALIGN_END);
	gtk_widget_set_margin_top(actions, 4);
	g_panel->hist_move_up_btn   = gtk_button_new_with_label(_("Move up"));
	g_panel->hist_move_down_btn = gtk_button_new_with_label(_("Move down"));
	g_panel->hist_edit_btn   = gtk_button_new_with_label(_("Edit parameters…"));
	g_panel->hist_insert_btn = gtk_button_new_with_label(_("Insert before…"));
	g_panel->hist_delete_btn = gtk_button_new_with_label(_("Delete step"));
	/* Not "destructive-action": inside a popover that class drew the label
	 * in the destructive foreground colour (white) on the popover's own
	 * background, i.e. an invisible button. */
	gtk_widget_add_css_class(g_panel->hist_delete_btn, "nde-step-delete");
	gtk_box_append(GTK_BOX(actions), g_panel->hist_move_up_btn);
	gtk_box_append(GTK_BOX(actions), g_panel->hist_move_down_btn);
	gtk_box_append(GTK_BOX(actions), g_panel->hist_edit_btn);
	gtk_box_append(GTK_BOX(actions), g_panel->hist_insert_btn);
	gtk_box_append(GTK_BOX(actions), g_panel->hist_delete_btn);
	gtk_box_append(GTK_BOX(pbox), actions);

	g_signal_connect(g_panel->hist_move_up_btn,   "clicked",
	                 G_CALLBACK(on_hist_move_up_clicked),   NULL);
	g_signal_connect(g_panel->hist_move_down_btn, "clicked",
	                 G_CALLBACK(on_hist_move_down_clicked), NULL);
	g_signal_connect(g_panel->hist_edit_btn,   "clicked",
	                 G_CALLBACK(on_hist_edit_clicked),   NULL);
	g_signal_connect(g_panel->hist_insert_btn, "clicked",
	                 G_CALLBACK(on_hist_insert_clicked), NULL);
	g_signal_connect(g_panel->hist_delete_btn, "clicked",
	                 G_CALLBACK(on_hist_delete_clicked), NULL);

	gtk_popover_set_child(GTK_POPOVER(g_panel->hist_popover), pbox);
}

/* A popover cannot be wider than the window it belongs to has room for, and
 * the step popover's five buttons are wider than a narrow history window —
 * the last one ("Delete step") was simply cut off.  So the window's content
 * is given a minimum width that the button row, at its widest label, fits in.
 * Measured rather than hard-coded: it depends on the translation and the
 * font scale. */
#define HIST_POPOVER_CHROME_PX 48   /* popover padding, shadow and box margins */
static void hist_window_fit_actions(void) {
	if (!g_panel || !g_panel->hist_content)
		return;
	hist_popover_ensure();
	/* The delete button has two labels; measure with the longer. */
	const char *del_a = _("Delete step"), *del_b = _("Undo the merge…");
	gtk_button_set_label(GTK_BUTTON(g_panel->hist_delete_btn),
	                     g_utf8_strlen(del_b, -1) > g_utf8_strlen(del_a, -1) ? del_b : del_a);
	int min_w = 0, nat_w = 0;
	gtk_widget_measure(g_panel->hist_popover_actions, GTK_ORIENTATION_HORIZONTAL,
	                   -1, &min_w, &nat_w, NULL, NULL);
	if (nat_w > 0)
		gtk_widget_set_size_request(g_panel->hist_content,
		                            nat_w + HIST_POPOVER_CHROME_PX, -1);
}

/* Show the step popover for @r, pointing at @row_widget (the list item
 * widget holding the row; may be NULL, in which case the popover takes its
 * default anchor). */
static void hist_popover_show_for(NdeHistRowItem *r, GtkWidget *row_widget) {
	if (!r) return;
	hist_popover_ensure();
	gtk_label_set_text(GTK_LABEL(g_panel->hist_popover_title),
	                   r->summary ? r->summary : "");
	gtk_label_set_text(GTK_LABEL(g_panel->hist_popover_label),
	                   r->detail ? r->detail : "");
	gtk_widget_set_visible(g_panel->hist_popover_label, r->detail && *r->detail);
	gtk_label_set_text(GTK_LABEL(g_panel->hist_popover_when), r->when ? r->when : "");
	gtk_widget_set_visible(g_panel->hist_popover_when, r->when != NULL);
	gtk_label_set_text(GTK_LABEL(g_panel->hist_popover_tech), r->tech ? r->tech : "");
	gtk_expander_set_expanded(GTK_EXPANDER(g_panel->hist_popover_expander), FALSE);

	/* Remember the targeted row for the action callbacks. */
	g_clear_object(&g_panel->hist_popover_row);
	g_panel->hist_popover_row = g_object_ref(r);

	/* Merge and flatten rows offer an undo, not a deletion; the verb has to
	 * match what will happen to the document. */
	gtk_button_set_label(GTK_BUTTON(g_panel->hist_delete_btn),
	                     nde_composite_is_op(r->op_id) ? _("Undo the merge…")
	                                                   : _("Delete step"));
	const char *edit_off = hist_action_disabled_reason(r, TRUE);
	const char *del_off  = hist_action_disabled_reason(r, FALSE);
	const char *ins_off  = hist_insert_disabled_reason(r);
	const char *up_off   = hist_move_disabled_reason(r, TRUE);
	const char *down_off = hist_move_disabled_reason(r, FALSE);
	gtk_widget_set_sensitive(g_panel->hist_edit_btn,   edit_off == NULL);
	gtk_widget_set_sensitive(g_panel->hist_insert_btn, ins_off == NULL);
	gtk_widget_set_sensitive(g_panel->hist_delete_btn, del_off == NULL);
	gtk_widget_set_sensitive(g_panel->hist_move_up_btn,   up_off == NULL);
	gtk_widget_set_sensitive(g_panel->hist_move_down_btn, down_off == NULL);
	gtk_widget_set_tooltip_text(g_panel->hist_move_up_btn,   up_off);
	gtk_widget_set_tooltip_text(g_panel->hist_move_down_btn, down_off);
	gtk_widget_set_tooltip_text(g_panel->hist_edit_btn,   edit_off);
	gtk_widget_set_tooltip_text(g_panel->hist_insert_btn, ins_off ? ins_off :
			_("Show the image as it was before this step and insert new steps there"));
	/* Deleting the last opaque step is the moment the freeze feature is
	 * discoverable — spell out that it unlocks the earlier steps. */
	gtk_widget_set_tooltip_text(g_panel->hist_delete_btn,
	                            del_off ? del_off :
	                            (r->last_barrier
	                             ? _("Deleting this opaque step unlocks the steps before it")
	                             : NULL));

	/* Point the popover at the row (rather than the container's default
	 * anchor at its bottom edge).  Bounds in the container's coordinates,
	 * which is what the popover is parented to. */
	gtk_popover_set_pointing_to(GTK_POPOVER(g_panel->hist_popover), NULL);
	graphene_rect_t b;
	if (row_widget
	    && gtk_widget_compute_bounds(row_widget, g_panel->hist_container, &b)) {
		GdkRectangle rect = { (int)b.origin.x, (int)b.origin.y,
		                      (int)b.size.width, (int)b.size.height };
		gtk_popover_set_pointing_to(GTK_POPOVER(g_panel->hist_popover), &rect);
	}

	gtk_popover_popup(GTK_POPOVER(g_panel->hist_popover));
}

/* A click (the lists are single-click-activate), Enter or Space on a row. */
static void on_hist_row_activate(GtkListView *lv, guint position, gpointer u) {
	(void)u;
	GListModel *model = G_LIST_MODEL(gtk_list_view_get_model(lv));
	NdeHistRowItem *r = g_list_model_get_item(model, position);
	if (!r) return;
	/* The bound item on a realized row's box is the same object instance
	 * as the model item, so a pointer compare finds the right row. */
	GtkWidget *row_widget = NULL;
	for (GtkWidget *c = gtk_widget_get_first_child(GTK_WIDGET(lv)); c;
	     c = gtk_widget_get_next_sibling(c)) {
		GtkWidget *rowbox = gtk_widget_get_first_child(c);
		if (rowbox && g_object_get_data(G_OBJECT(rowbox), "hist-item") == r) {
			row_widget = c;
			break;
		}
	}
	hist_popover_show_for(r, row_widget);
	g_object_unref(r);
}

static void on_hist_row_secondary_pressed(GtkGestureClick *g, int n, double x,
                                          double y, gpointer row) {
	(void)n; (void)x; (void)y;
	NdeHistRowItem *r = g_object_get_data(G_OBJECT(row), "hist-item");
	if (!r || !g_panel) return;
	gtk_gesture_set_state(GTK_GESTURE(g), GTK_EVENT_SEQUENCE_CLAIMED);
	hist_popover_show_for(r, gtk_widget_get_parent(GTK_WIDGET(row)));
}

/* Per-record freeze marks derived from the P4.1 chain verdicts (P4.4).
 * frozen/barrier/last_barrier mirror NdeHistRowItem; keyed by record_id.
 * The reorder fields (C5) carry the adjacent same-chain members. */
typedef struct {
	gboolean frozen, barrier, last_barrier;
	gboolean in_tail;
	gint64   prev_member_id, next_member_id;
	gboolean prev_in_tail, next_in_tail;
	gboolean is_origin, prev_is_origin;
	/* Why the WHOLE chain cannot be replayed, when that is the case (a
	 * merged-away layer whose baseline went with it, a file older than
	 * baselines).  OWNED: the chain it came from is freed before the rows
	 * are built. */
	gchar   *chain_blocker;
	gchar   *lock_cause;   /* why the later step locks this one, OWNED */
} hist_freeze_mark;

static void hist_freeze_mark_free(gpointer p) {
	hist_freeze_mark *m = p;
	if (!m)
		return;
	g_free(m->chain_blocker);
	g_free(m->lock_cause);
	g_free(m);
}

/* Fold one item's chain into @map (record_id → hist_freeze_mark).  A chain
 * member at index < tail_start is frozen; the member at tail_start-1 that is
 * itself a barrier is "the last barrier" (frozen for Edit, still deletable).
 * A mark is stashed for EVERY member (C5 reorder needs the tail members too);
 * it records each member's adjacent chain members and their tail membership.
 * Non-member records (structural/document-wide) never appear here. */
static void hist_fold_chain_marks(GHashTable *map, const nde_chain *chain) {
	if (!chain || !chain->records)
		return;
	guint tail = chain->tail_start;
	guint len = chain->records->len;
	const gchar *blocked = (!chain->replayable && chain->reasons && chain->reasons->len)
	                     ? g_ptr_array_index(chain->reasons, 0) : NULL;
	gchar *cause = tail && !blocked ? nde_chain_lock_cause(chain) : NULL;
	for (guint i = 0; i < len; i++) {
		const nde_record *rec = g_ptr_array_index(chain->records, i);
		guint8 flags = (chain->member_flags && i < chain->member_flags->len)
		             ? g_array_index(chain->member_flags, guint8, i) : 0;
		gboolean is_barrier = (flags & NDE_CHAIN_MEMBER_BARRIER) != 0;
		hist_freeze_mark *m = g_new0(hist_freeze_mark, 1);
		/* A chain-level blocker freezes EVERY member, whatever tail_start
		 * says.  Without this the rows of an item whose baseline is gone —
		 * a layer merged away, say — carried no marks at all and so read as
		 * fully editable, offering an Edit that could only fail.  A step
		 * that cannot be re-run must look like one. */
		m->frozen  = (blocked != NULL) || (i < tail);
		m->barrier = is_barrier;
		m->chain_blocker = g_strdup(blocked);
		m->lock_cause = i < tail ? g_strdup(cause) : NULL;
		/* The barrier immediately before the tail is the one whose deletion
		 * regains editability of the prefix. */
		m->last_barrier = !blocked && is_barrier && (i == tail - 1);
		m->in_tail = !blocked && (i >= tail);
		/* from_composite says member 0 is the composite that produced this
		 * item, so it anchors the chain and member 1 has nowhere above it. */
		m->is_origin      = chain->from_composite && i == 0;
		m->prev_is_origin = chain->from_composite && i == 1;
		if (i > 0) {
			const nde_record *p = g_ptr_array_index(chain->records, i - 1);
			m->prev_member_id = p->record_id;
			m->prev_in_tail   = ((i - 1) >= tail);
		}
		if (i + 1 < len) {
			const nde_record *n = g_ptr_array_index(chain->records, i + 1);
			m->next_member_id = n->record_id;
			m->next_in_tail   = ((i + 1) >= tail);
		}
		g_hash_table_insert(map, g_memdup2(&rec->record_id, sizeof(gint64)), m);
	}
	g_free(cause);
}

/* A mask is laid out as a SATELLITE: beside the item it belongs to, and before
 * the band's next node, instead of in a band of its own.  A mask is an aside to
 * one item's history rather than a stage of the document's, and giving it a
 * band of its own put it after every layer, with its connectors crossing the
 * layers in between to get back.
 *
 * A PROCESSING mask masked a run of its host's steps, and gets a bracket around
 * that run — which is also what shows where the run ENDED: a later step outside
 * it ran after the mask was cleared or replaced, which mere item-to-item edges
 * cannot say.  A LAYER mask has no such run (it applies where the layer is
 * composited), so it carries no spans and adjacency alone says whose it is.
 *
 * item_id → hist_sat_info, populated (and valid) only inside refresh_history;
 * hist_node_get consults it to route the widget and to skip the "uses" line
 * the connector replaces. */
typedef struct {
	gint64 first_rec;   /* host record this run's bracket opens above */
	gint64 last_rec;    /* ... and closes below */
} hist_sat_span;

typedef struct {
	gint    host;
	GArray *spans;      /* hist_sat_span; one per CONTIGUOUS run of masked
	                     * host rows — a mask disabled for a step and
	                     * re-enabled after it gets a bracket per run, not
	                     * one that claims it covered the gap.  spans[0]
	                     * anchors the satellite's placement.  EMPTY for a
	                     * layer mask, which brackets nothing. */
} hist_sat_info;

static void hist_sat_info_free(gpointer p) {
	hist_sat_info *si = p;
	g_array_unref(si->spans);
	g_free(si);
}

static GHashTable *hist_sats;

/* Find or create the node whose steps target @item_id, appending its frame in
 * graph order.  Nodes are rebuilt per refresh; the graph's own node ordering
 * (by each item's first record) is what keeps them from reshuffling. */
static hist_node_ui *hist_node_get(gint item_id, const nde_graph_node *gn,
                                   const nde_graph *graph) {
	for (guint i = 0; i < g_panel->hist_nodes->len; i++) {
		hist_node_ui *n = g_ptr_array_index(g_panel->hist_nodes, i);
		if (n->item_id == item_id)
			return n;
	}

	hist_node_ui *n = g_new0(hist_node_ui, 1);
	n->item_id = item_id;
	n->store = g_list_store_new(NDE_TYPE_HIST_ROW_ITEM);

	GtkSingleSelection *sel = gtk_single_selection_new(
			G_LIST_MODEL(g_object_ref(n->store)));
	gtk_single_selection_set_autoselect(sel, FALSE);
	gtk_single_selection_set_can_unselect(sel, TRUE);
	n->list = gtk_list_view_new(GTK_SELECTION_MODEL(sel),
	                            g_object_ref(g_panel->hist_factory));
	/* One click opens the step's popover: the actions on a step were
	 * otherwise behind an undiscoverable double-click. */
	gtk_list_view_set_single_click_activate(GTK_LIST_VIEW(n->list), TRUE);
	g_signal_connect(n->list, "activate", G_CALLBACK(on_hist_row_activate), NULL);

	/* Header: what the item is, and — the thing the flat list could not say
	 * — what it is joined to.  A node with no edges shows no edge line, so a
	 * linear document reads as a plain titled list.  No orphan suffix: "Mask
	 * of X" already says it is not a layer. */
	GString *title = g_string_new(gn && gn->label ? gn->label : _("Steps"));

	n->expander = gtk_expander_new(NULL);
	gtk_expander_set_label_widget(GTK_EXPANDER(n->expander),
	                              gtk_label_new(title->str));
	gtk_expander_set_expanded(GTK_EXPANDER(n->expander), TRUE);
	g_string_free(title, TRUE);

	GtkWidget *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);

	const hist_sat_info *si = hist_sats ?
			g_hash_table_lookup(hist_sats, GINT_TO_POINTER(item_id)) : NULL;

	if (graph && gn) {
		GString *edges = g_string_new(NULL);
		GPtrArray *ins = nde_graph_inputs_of(graph, item_id);
		for (guint i = 0; i < ins->len; i++) {
			const nde_graph_edge *e = g_ptr_array_index(ins, i);
			/* The satellite bracket says both halves of a mask's relationship
			 * to its host — derivation out, application back — so the "uses"
			 * lines repeating it on each node are dropped. */
			if (si && e->src_item_id == si->host)
				continue;
			const hist_sat_info *src_si = hist_sats ?
					g_hash_table_lookup(hist_sats, GINT_TO_POINTER(e->src_item_id)) : NULL;
			if (src_si && src_si->host == item_id)
				continue;
			const nde_graph_node *src = nde_graph_node_for(graph, e->src_item_id);
			if (!src || !src->label)
				continue;
			if (strstr(edges->str, src->label))
				continue;   /* several steps may share one source */
			if (edges->len)
				g_string_append(edges, ", ");
			g_string_append(edges, src->label);
		}
		g_ptr_array_unref(ins);
		if (edges->len) {
			gchar *txt = g_strdup_printf(_("uses %s"), edges->str);
			GtkWidget *lbl = gtk_label_new(txt);
			g_free(txt);
			gtk_label_set_xalign(GTK_LABEL(lbl), 0.0f);
			gtk_widget_add_css_class(lbl, "dim-label");
			gtk_box_append(GTK_BOX(body), lbl);
		}
		g_string_free(edges, TRUE);
	}

	gtk_box_append(GTK_BOX(body), n->list);
	gtk_expander_set_child(GTK_EXPANDER(n->expander), body);

	n->frame = gtk_frame_new(NULL);
	gtk_frame_set_child(GTK_FRAME(n->frame), n->expander);
	gtk_widget_add_css_class(n->frame, "nde-graph-node");
	if (si) {
		const hist_sat_span *sp0 = si->spans->len
				? &g_array_index(si->spans, hist_sat_span, 0) : NULL;
		nde_graph_view_add_satellite(NDE_GRAPH_VIEW(g_panel->hist_container),
		                             item_id, si->host,
		                             sp0 ? sp0->first_rec : 0,
		                             sp0 ? sp0->last_rec : 0, n->frame);
		for (guint k = 1; k < si->spans->len; k++) {
			const hist_sat_span *s = &g_array_index(si->spans, hist_sat_span, k);
			nde_graph_view_satellite_add_span(
					NDE_GRAPH_VIEW(g_panel->hist_container),
					item_id, s->first_rec, s->last_rec);
		}
	} else if (gn && gn->spanning) {
		/* A joint record (nde_joint.h): one operation across the layers it
		 * read, drawn as a band spanning their columns rather than as a
		 * node with edges. */
		nde_graph_view_add_span_node(NDE_GRAPH_VIEW(g_panel->hist_container),
		                             item_id, gn->level,
		                             gn->span_items, gn->n_span_items,
		                             n->frame);
	} else {
		/* A SEGMENT — an item's steps continuing below a joint band — has a
		 * pseudo item_id, so the layout needs telling which real item's column
		 * it belongs in; otherwise it is left-aligned in its own band and
		 * reads as a step of whichever layer is leftmost (badorder.png). */
		const gint align = gn ? gn->column_item : 0;
		/* Only a DELETED layer steps aside. One consumed by a flatten or
		 * merge is where the surviving image came from, so it stays among
		 * the live columns with the composite below it. */
		const gboolean retired = gn && gn->deleted;
		nde_graph_view_add_item_node(NDE_GRAPH_VIEW(g_panel->hist_container),
		                             item_id, gn ? gn->level : 0, align,
		                             retired, n->frame);
	}

	g_ptr_array_add(g_panel->hist_nodes, n);
	return n;
}

static void hist_set_drop_dim(gboolean drag_active) {
	if (!g_panel || !g_panel->hist_nodes) return;
	for (guint i = 0; i < g_panel->hist_nodes->len; i++) {
		hist_node_ui *n = g_ptr_array_index(g_panel->hist_nodes, i);
		hist_set_drop_dim_on(n->list, drag_active);
	}
}

/* Rebuild the mirror stores from a snapshot.  Main thread only. */
static void refresh_history(void) {
	if (!g_panel || !g_panel->hist_content || !g_panel->hist_container)
		return;
	guint live = 0;
	GPtrArray *snap = nde_history_snapshot_all(&live);
	guint total = snap ? snap->len : 0;

	/* A rebuild can land mid-drag (a background capture notifies from any
	 * thread and this runs from an idle): drop the transient drag visuals
	 * while their rows still exist.  The drag itself degrades gracefully —
	 * with hist_drag_item gone every rebuilt row refuses the drop, and
	 * on_hist_drag_end's clears are NULL-safe. */
	hist_clear_drop_line();
	g_clear_object(&hist_drag_item);

	/* Drop every node widget and rebuild: the set of items and their order
	 * both change as records come and go, and a handful of frames is not
	 * worth an incremental diff. */
	nde_graph_view_reset(NDE_GRAPH_VIEW(g_panel->hist_container));
	g_ptr_array_set_size(g_panel->hist_nodes, 0);

	/* The graph supplies the node set, their labels and their edges; the
	 * snapshot supplies the rows.  Built from the LIVE history, so the dead
	 * tail below lands in whatever node its target names. */
	nde_graph *graph = nde_graph_build();

	/* Satellites (see hist_sat_info): an item whose OUTGOING edges are all
	 * per-op "mask" pins into one host.  A mask also feeding a composite, or
	 * one masking two items, keeps its band — the bracket has no single span
	 * to enclose then.  Spans are contiguous runs of the host's rows IN LOG
	 * ORDER (ids won't do: insertion hands them out out of order), broken by
	 * any host row that did not consume the mask.
	 *
	 * A mask with no such run — a LAYER mask, whose only edge runs to the
	 * composite that applied it — still belongs beside its layer, which the
	 * document says outright (nde_graph_node.owner_item) whatever the edges
	 * do.  It becomes a spanless satellite: adjacent, unbracketed, and with
	 * its edge to the composite still drawn. */
	hist_sats = g_hash_table_new_full(g_direct_hash, g_direct_equal, NULL,
	                                  hist_sat_info_free);
	for (guint i = 0; i < graph->nodes->len; i++) {
		const nde_graph_node *gn = g_ptr_array_index(graph->nodes, i);
		gint host = 0;
		gboolean ok = FALSE;
		GHashTable *used_by = g_hash_table_new_full(g_int64_hash, g_int64_equal,
		                                            g_free, NULL);
		for (guint e = 0; e < graph->edges->len; e++) {
			const nde_graph_edge *ed = g_ptr_array_index(graph->edges, e);
			if (ed->src_item_id != gn->item_id)
				continue;
			if (g_strcmp0(ed->role, "mask") ||
			    (host && host != ed->dst_item_id)) {
				ok = FALSE;
				break;
			}
			host = ed->dst_item_id;
			ok = TRUE;
			gint64 *k = g_new(gint64, 1);
			*k = ed->dst_record_id;
			g_hash_table_add(used_by, k);
		}
		if (ok && host) {
			GArray *spans = g_array_new(FALSE, TRUE, sizeof(hist_sat_span));
			hist_sat_span run = { 0, 0 };
			for (guint r = 0; snap && r < live; r++) {
				const nde_record *rec = g_ptr_array_index(snap, r);
				if (rec->target_item_id != host)
					continue;
				if (g_hash_table_contains(used_by, &rec->record_id)) {
					if (!run.first_rec)
						run.first_rec = rec->record_id;
					run.last_rec = rec->record_id;
				} else if (run.first_rec) {
					g_array_append_val(spans, run);
					run.first_rec = run.last_rec = 0;
				}
			}
			if (run.first_rec)
				g_array_append_val(spans, run);
			if (spans->len) {
				hist_sat_info *si = g_new0(hist_sat_info, 1);
				si->host = host;
				si->spans = spans;
				g_hash_table_insert(hist_sats, GINT_TO_POINTER(gn->item_id), si);
				g_hash_table_destroy(used_by);
				continue;
			}
			g_array_unref(spans);
		}
		g_hash_table_destroy(used_by);

		/* No bracketable run: fall back to what the document says this mask
		 * belongs to. */
		if ((gn->kind != NDE_NODE_MASK && gn->kind != NDE_NODE_LAYERMASK) ||
		    !gn->owner_item || gn->owner_item == gn->item_id ||
		    !nde_graph_node_for(graph, gn->owner_item))
			continue;
		hist_sat_info *si = g_new0(hist_sat_info, 1);
		si->host = gn->owner_item;
		si->spans = g_array_new(FALSE, TRUE, sizeof(hist_sat_span));
		g_hash_table_insert(hist_sats, GINT_TO_POINTER(gn->item_id), si);
	}

	for (guint i = 0; i < graph->nodes->len; i++) {
		const nde_graph_node *gn = g_ptr_array_index(graph->nodes, i);
		hist_node_get(gn->item_id, gn, graph);
	}
	/* Edges are added after every node exists, since one is drawn between two
	 * of them.  Several records may consume the same item; the view keeps one
	 * line per pair.  A satellite's edges to its host are the bracket's job. */
	for (guint i = 0; i < graph->edges->len; i++) {
		const nde_graph_edge *e = g_ptr_array_index(graph->edges, i);
		const hist_sat_info *ss = g_hash_table_lookup(hist_sats,
				GINT_TO_POINTER(e->src_item_id));
		const hist_sat_info *ds = g_hash_table_lookup(hist_sats,
				GINT_TO_POINTER(e->dst_item_id));
		if ((ss && ss->host == e->dst_item_id) ||
		    (ds && ds->host == e->src_item_id))
			continue;
		nde_graph_view_add_edge_aligned(NDE_GRAPH_VIEW(g_panel->hist_container),
		                                e->src_item_id, e->dst_item_id,
		                                nde_graph_edge_is_feedback(graph, e),
		                                e->src_align_item);
	}

	/* Build the freeze-verdict map once per DISTINCT target item present in
	 * the snapshot (records are tens, items a handful): reuse the real P4.1
	 * chain verdicts rather than re-deriving the barrier rules here.  This is
	 * a snapshot+validate pass only (nde_chain_build never replays). */
	GHashTable *freeze = g_hash_table_new_full(g_int64_hash, g_int64_equal,
	                                           g_free, hist_freeze_mark_free);
	if (snap) {
		GHashTable *seen = g_hash_table_new(g_direct_hash, g_direct_equal);
		for (guint i = 0; i < snap->len; i++) {
			const nde_record *rec = g_ptr_array_index(snap, i);
			gpointer key = GINT_TO_POINTER(rec->target_item_id);
			if (g_hash_table_contains(seen, key))
				continue;
			g_hash_table_add(seen, key);
			nde_chain *chain = nde_chain_build(rec->target_item_id);
			hist_fold_chain_marks(freeze, chain);
			nde_chain_free(chain);
		}
		g_hash_table_destroy(seen);
	}

	/* Step numbers are now per node, because that is the sequence the user
	 * reads and reorders; a global index would count steps belonging to other
	 * items and leave gaps in every node. */
	GHashTable *seq = g_hash_table_new(g_direct_hash, g_direct_equal);

	const gint64 anchor = nde_edit_at_record_id();
	guint anchor_pos = 0;	/* its number in the list */

	if (snap) {
		for (guint i = 0; i < snap->len; i++) {
			const nde_record *rec = g_ptr_array_index(snap, i);
			/* The graph says which node shows this row: an item split into
			 * SEGMENTS by a joint band routes its later steps to the segment
			 * below it, and the joint record itself to its spanning band.
			 * Dead-tail rows are not in the live graph — they land in
			 * whatever node their target names.  Step numbers count per
			 * ITEM, so a column's sequence reads on across the bands. */
			gint route_item = nde_graph_route_for_record(graph, rec->record_id);
			if (!route_item)
				route_item = rec->target_item_id;
			gpointer key = GINT_TO_POINTER(rec->target_item_id);
			guint pos = GPOINTER_TO_UINT(g_hash_table_lookup(seq, key)) + 1;
			g_hash_table_insert(seq, key, GUINT_TO_POINTER(pos));
			if (anchor && rec->record_id == anchor)
				anchor_pos = pos;
			NdeHistRowItem *item = g_object_new(NDE_TYPE_HIST_ROW_ITEM, NULL);
			item->badge   = g_strdup_printf(rec->tier == NDE_TIER_B ? "#%u·B" :
			                                rec->tier == NDE_TIER_C ? "#%u·C" : "#%u", pos);
			/* The operation's NAME, not its capture summary: "Color
			 * saturation", not "Color saturation 0.34, threshold 1.00".  The
			 * graph pays for every node's widest row in layout width; the
			 * parameters live in the tooltip/popover detail.  Records with no
			 * descriptor (composites, foreign ops) keep their summary — it is
			 * the only name they have. */
			const op_descriptor *od = op_descriptor_by_id(rec->op_id);
			item->summary = (od && od->description)
					? g_strdup(_(od->description))
					: g_strdup(rec->summary ? rec->summary : rec->op_id);
			item->detail  = build_hist_detail(rec);
			item->brief   = build_hist_brief(rec, item->summary);
			item->when    = build_hist_when(rec);
			item->tech    = build_hist_tech(rec);
			item->dead    = (i >= live);
			item->record_id = rec->record_id;
			item->amendable = nde_record_amendable(rec);
			item->deletable = nde_record_deletable(rec);
			item->params    = (rec->params && *rec->params) ? g_strdup(rec->params) : NULL;
			item->op_id     = g_strdup(rec->op_id);
			item->target_item_id = rec->target_item_id;
			const hist_freeze_mark *m = g_hash_table_lookup(freeze, &rec->record_id);
			if (m) {
				item->frozen       = m->frozen;
				item->barrier      = m->barrier;
				item->last_barrier = m->last_barrier;
				item->in_tail        = m->in_tail;
				item->prev_member_id = m->prev_member_id;
				item->next_member_id = m->next_member_id;
				item->prev_in_tail   = m->prev_in_tail;
				item->next_in_tail   = m->next_in_tail;
				item->is_origin      = m->is_origin;
				item->prev_is_origin = m->prev_is_origin;
			}
			/* Frozen rows explain why they are locked in the detail text.
			 * A chain-level blocker gets its own reason: "a later opaque
			 * step" would be wrong for a layer whose original pixels are
			 * simply gone. */
			if (m && m->chain_blocker) {
				gchar *d = g_strconcat(item->detail, "\n",
				                       _("Cannot be re-run: "), m->chain_blocker, NULL);
				g_free(item->detail);
				item->detail = d;
			} else if (item->frozen && !item->last_barrier) {
				const gchar *cause = m ? m->lock_cause : NULL;
				gchar *d = g_strconcat(item->detail, "\n",
				                       _("Locked by a later opaque step"),
				                       cause ? ": " : NULL, cause, NULL);
				g_free(item->detail);
				item->detail = d;
			}
			/* A dead-tail record may name an item the LIVE graph no longer
			 * has a node for; give it one so undone steps stay visible. */
			hist_node_ui *node = hist_node_get(route_item,
			                                   nde_graph_node_for(graph, route_item),
			                                   graph);
			g_list_store_append(node->store, item);
			g_object_unref(item);
		}
		g_ptr_array_unref(snap);
	}
	g_hash_table_destroy(seq);
	nde_graph_free(graph);
	g_hash_table_destroy(freeze);
	g_clear_pointer(&hist_sats, g_hash_table_destroy);
	gtk_revealer_set_reveal_child(GTK_REVEALER(g_panel->hist_stale_revealer),
	                              nde_history_is_stale());
	if (anchor) {
		gchar *msg = g_strdup_printf(
				_("Inserting before step #%u. The image shows the "
				  "state just before it; operations you apply now are recorded here."),
				anchor_pos);
		gtk_label_set_text(GTK_LABEL(g_panel->hist_insert_label), msg);
		g_free(msg);
	}
	gtk_revealer_set_reveal_child(GTK_REVEALER(g_panel->hist_insert_revealer),
	                              anchor != 0);
	gtk_widget_set_visible(g_panel->hist_fits_hint,
	                       total > 0 && !is_current_image_flis());
	gchar *lbl = g_strdup_printf(ngettext("%u step", "%u steps", live), live);
	gtk_label_set_text(GTK_LABEL(g_panel->hist_header), lbl);
	g_free(lbl);
	/* Nothing recorded yet: say what this window is for instead of showing
	 * an empty pane. */
	gtk_widget_set_visible(g_panel->hist_header,      total > 0);
	gtk_widget_set_visible(g_panel->hist_scroller,    total > 0);
	gtk_widget_set_visible(g_panel->hist_placeholder, total == 0);
}

/* Coalesced cross-thread refresh — same CAS pattern as refresh_pending
 * above; gui_iface.nde_history_changed routes here from any thread. */
static gint history_refresh_pending = 0;

static gboolean history_refresh_idle_cb(gpointer p) {
	(void)p;
	g_atomic_int_set(&history_refresh_pending, 0);
	if (hist_panel_visible())
		refresh_history();
	return G_SOURCE_REMOVE;
}

void flis_gui_history_update_from_idle(void) {
	if (!g_atomic_int_compare_and_exchange(&history_refresh_pending, 0, 1))
		return;  /* already pending */
	g_idle_add(history_refresh_idle_cb, NULL);
}

/* Refresh when the popover opens — while it is closed the coalesced idle
 * skips refreshes, so the store may be stale. */
static void on_hist_pop_show(GtkWidget *pop, gpointer user_data) {
	(void)pop; (void)user_data;
	refresh_history();
}

/* The history lives in a window of its own.  It was a popover with an
 * optional tear-off; the graph view retired the popover, because a graph two
 * or three columns wide never fitted one and the tear-off had become the only
 * place it was usable.  The window is created once and reused: hiding it
 * keeps the built content, the expanders and the scroll position. */
/* Closing hides rather than destroys: the window is reused, and with it the
 * built nodes, their expander state and the scroll position. */
static gboolean on_hist_win_close_request(GtkWindow *w, gpointer u) {
	(void)u;
	gtk_widget_set_visible(GTK_WIDGET(w), FALSE);
	return TRUE;
}

/* ---- Keeping the clock button and the window in step ----------------
 *
 * The window's visibility is the single source of truth, and every route
 * that changes it — the button, the win.show-nde-history action, the "X"
 * decoration, the image going away — passes through notify::visible.  The
 * button merely mirrors it.
 *
 * It has to be that way round.  The button used to be a GtkMenuButton with
 * no popover attached, kept only for its create-popup hook; GTK lit its
 * toggle on click and, with no popover to pop down, nothing ever cleared it
 * again.  Closing the window from its own decoration left the button stuck
 * active. */
static gboolean hist_button_syncing = FALSE;

static void hist_button_set_active(gboolean on) {
	GtkWidget *btn = lookup_widget("nde_history_button");
	if (!btn || !GTK_IS_TOGGLE_BUTTON(btn))
		return;
	if (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(btn)) == on)
		return;
	/* Guard the write-back: without it the button's own "toggled" handler
	 * would fire and re-present the window we are reacting to hiding. */
	hist_button_syncing = TRUE;
	gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(btn), on);
	hist_button_syncing = FALSE;
}

static void on_hist_win_notify_visible(GObject *w, GParamSpec *ps, gpointer u) {
	(void)ps; (void)u;
	hist_button_set_active(gtk_widget_get_visible(GTK_WIDGET(w)));
}

static GtkWidget *hist_window_get(void) {
	if (g_panel->hist_win)
		return g_panel->hist_win;
	GtkWidget *w = gtk_window_new();
	g_panel->hist_win = w;
	gtk_window_set_title(GTK_WINDOW(w), _("Nondestructive History"));
	panel_window_remember_size(GTK_WINDOW(w), 720, 560,
			&com.pref.gui.nde_history_w, &com.pref.gui.nde_history_h);
	GtkWidget *main_w = lookup_widget("control_window");
	if (main_w)
		gtk_window_set_transient_for(GTK_WINDOW(w), GTK_WINDOW(main_w));
	g_signal_connect(w, "close-request",
	                 G_CALLBACK(on_hist_win_close_request), NULL);
	g_signal_connect(w, "show", G_CALLBACK(on_hist_pop_show), NULL);
	g_signal_connect(w, "notify::visible",
	                 G_CALLBACK(on_hist_win_notify_visible), NULL);
	return w;
}

/* The clock button drives the window; notify::visible drives it back. */
static void on_hist_button_toggled(GtkToggleButton *btn, gpointer u) {
	(void)u;
	if (hist_button_syncing || !g_panel)
		return;
	if (gtk_toggle_button_get_active(btn))
		gtk_window_present(GTK_WINDOW(hist_window_get()));
	else if (g_panel->hist_win)
		gtk_widget_set_visible(g_panel->hist_win, FALSE);
}

/* The Nondestructive History: its own window, raised from the header-bar
 * clock button (nde_history_button).  Separate from the layers panel because
 * the edit history is document-wide, not layer-specific — it applies to plain
 * FITS images too. */
static void build_history_popover(void) {
	if (g_panel->hist_content) return;

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 3);
	g_panel->hist_content = vbox;
	gtk_widget_set_margin_start (vbox, 4);
	gtk_widget_set_margin_end   (vbox, 4);
	gtk_widget_set_margin_top   (vbox, 4);
	gtk_widget_set_margin_bottom(vbox, 4);
	gtk_window_set_child(GTK_WINDOW(hist_window_get()), vbox);

	GtkWidget *hdr = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	/* The title bar already names the window; this line carries the count. */
	g_panel->hist_header = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_header), 0.0f);
	gtk_widget_set_hexpand(g_panel->hist_header, TRUE);
	gtk_widget_add_css_class(g_panel->hist_header, "dim-label");
	gtk_box_append(GTK_BOX(hdr), g_panel->hist_header);
	gtk_box_append(GTK_BOX(vbox), hdr);

	g_panel->hist_stale_revealer = gtk_revealer_new();
	gtk_revealer_set_transition_type(GTK_REVEALER(g_panel->hist_stale_revealer),
	                                 GTK_REVEALER_TRANSITION_TYPE_SLIDE_DOWN);
	GtkWidget *stale = gtk_label_new(_("Pixels were modified outside the recorded history"));
	gtk_label_set_wrap(GTK_LABEL(stale), TRUE);
	gtk_label_set_xalign(GTK_LABEL(stale), 0.0f);
	gtk_widget_add_css_class(stale, "warning");
	gtk_revealer_set_child(GTK_REVEALER(g_panel->hist_stale_revealer), stale);
	gtk_box_append(GTK_BOX(vbox), g_panel->hist_stale_revealer);

	/* Insertion-point banner.  It carries the only two exits from the mode,
	 * so it must be visible wherever the panel is — hence a revealer in the
	 * shared content box rather than something attached to a row. */
	g_panel->hist_insert_revealer = gtk_revealer_new();
	gtk_revealer_set_transition_type(GTK_REVEALER(g_panel->hist_insert_revealer),
	                                 GTK_REVEALER_TRANSITION_TYPE_SLIDE_DOWN);
	GtkWidget *ins = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	g_panel->hist_insert_label = gtk_label_new(NULL);
	gtk_label_set_wrap(GTK_LABEL(g_panel->hist_insert_label), TRUE);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_insert_label), 0.0f);
	gtk_widget_add_css_class(g_panel->hist_insert_label, "accent");
	gtk_box_append(GTK_BOX(ins), g_panel->hist_insert_label);
	GtkWidget *ins_actions = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(ins_actions, GTK_ALIGN_END);
	GtkWidget *ins_cancel = gtk_button_new_with_label(_("Discard"));
	GtkWidget *ins_done   = gtk_button_new_with_label(_("Finish inserting"));
	gtk_widget_add_css_class(ins_done, "suggested-action");
	gtk_widget_set_tooltip_text(ins_cancel,
			_("Throw away the inserted steps and put the image back as it was"));
	gtk_widget_set_tooltip_text(ins_done,
			_("Keep the inserted steps and recompute everything that follows them"));
	gtk_box_append(GTK_BOX(ins_actions), ins_cancel);
	gtk_box_append(GTK_BOX(ins_actions), ins_done);
	gtk_box_append(GTK_BOX(ins), ins_actions);
	g_signal_connect(ins_cancel, "clicked", G_CALLBACK(on_hist_insert_cancel), NULL);
	g_signal_connect(ins_done,   "clicked", G_CALLBACK(on_hist_insert_done),   NULL);
	gtk_revealer_set_child(GTK_REVEALER(g_panel->hist_insert_revealer), ins);
	gtk_box_append(GTK_BOX(vbox), g_panel->hist_insert_revealer);

	/* Plain FITS images keep their history in memory only (sketch §13.2);
	 * shown whenever records exist for a non-FLIS image. */
	g_panel->hist_fits_hint = gtk_label_new(
			_("Kept in memory only — save as FLIS to persist this history"));
	gtk_label_set_wrap(GTK_LABEL(g_panel->hist_fits_hint), TRUE);
	gtk_label_set_xalign(GTK_LABEL(g_panel->hist_fits_hint), 0.0f);
	gtk_widget_add_css_class(g_panel->hist_fits_hint, "dim-label");
	gtk_widget_set_visible(g_panel->hist_fits_hint, FALSE);
	gtk_box_append(GTK_BOX(vbox), g_panel->hist_fits_hint);

	/* One factory shared by every node's list view: the rows are identical
	 * wherever they live, and sharing it keeps drag-reorder, the popover and
	 * the amend dialogs working untouched across the split. */
	g_panel->hist_factory = gtk_signal_list_item_factory_new();
	g_signal_connect(g_panel->hist_factory, "setup", G_CALLBACK(on_hist_row_setup), NULL);
	g_signal_connect(g_panel->hist_factory, "bind",  G_CALLBACK(on_hist_row_bind),  NULL);

	g_panel->hist_nodes = g_ptr_array_new_with_free_func(hist_node_ui_free);
	g_panel->hist_container = nde_graph_view_new();

	GtkWidget *sw = gtk_scrolled_window_new();
	/* Horizontal scrolling now has something to scroll: a document with masks
	 * or retained inputs is more than one column wide. */
	gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(sw),
	                               GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
	gtk_scrolled_window_set_min_content_height(GTK_SCROLLED_WINDOW(sw), 140);
	gtk_widget_set_vexpand(sw, TRUE);
	gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(sw), g_panel->hist_container);
	gtk_box_append(GTK_BOX(vbox), sw);
	g_panel->hist_scroller = sw;

	/* Empty state. */
	GtkWidget *ph = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_valign(ph, GTK_ALIGN_CENTER);
	gtk_widget_set_vexpand(ph, TRUE);
	gtk_widget_set_margin_start(ph, 24);
	gtk_widget_set_margin_end  (ph, 24);
	GtkWidget *ph_icon = gtk_image_new_from_icon_name("document-open-recent-symbolic");
	gtk_image_set_pixel_size(GTK_IMAGE(ph_icon), 48);
	gtk_widget_add_css_class(ph_icon, "dim-label");
	GtkWidget *ph_title = gtk_label_new(_("No processing steps yet"));
	gtk_widget_add_css_class(ph_title, "heading");
	GtkWidget *ph_text = gtk_label_new(
			_("Each operation applied to this image is recorded here as a step. "
			  "Click a step to see its settings, change them, move it, insert "
			  "new steps before it or delete it; the image is recomputed to match."));
	gtk_label_set_wrap(GTK_LABEL(ph_text), TRUE);
	gtk_label_set_justify(GTK_LABEL(ph_text), GTK_JUSTIFY_CENTER);
	gtk_label_set_max_width_chars(GTK_LABEL(ph_text), 50);
	gtk_widget_add_css_class(ph_text, "dim-label");
	gtk_box_append(GTK_BOX(ph), ph_icon);
	gtk_box_append(GTK_BOX(ph), ph_title);
	gtk_box_append(GTK_BOX(ph), ph_text);
	gtk_widget_set_visible(ph, FALSE);
	gtk_box_append(GTK_BOX(vbox), ph);
	g_panel->hist_placeholder = ph;

	hist_window_fit_actions();

	GtkWidget *btn = lookup_widget("nde_history_button");
	if (btn && GTK_IS_TOGGLE_BUTTON(btn))
		g_signal_connect(btn, "toggled",
		                 G_CALLBACK(on_hist_button_toggled), NULL);
}

/* ---- Context menu -------------------------------------------------- */

/* Stub action callback shared by all context menu items.  The body is
 * replaced piecewise as the wiring lands; for now each prints a
 * targeted "TODO: <verb>" log so users see why the menu item didn't
 * do what they expected.  Merge Down and Flatten Image have working
 * primitives (flis_merge_down_layer / flis_flatten_all) so they
 * dispatch through the worker directly. */
static void on_ctx_merge_down(GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_flatten   (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_move_to_group (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_export_layer  (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_layers_match  (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_register_layers(GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_delete_group  (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_duplicate     (GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_duplicate_linked(GSimpleAction *a, GVariant *v, gpointer u);
static void on_ctx_unlink        (GSimpleAction *a, GVariant *v, gpointer u);

/* Labels follow the capitalisation of Siril's existing menus (title case).
 * Sections: export / duplicates / alignment / grouping / destructive. */
static GMenu *build_context_menu(void) {
	GMenu *m = g_menu_new();
	GMenu *sec = g_menu_new();
	g_menu_append(sec, _("Export Current Layer as FITS…"), "win.flis-export-layer");
	g_menu_append_section(m, NULL, G_MENU_MODEL(sec));
	g_object_unref(sec);
	sec = g_menu_new();
	g_menu_append(sec, _("Duplicate"),                     "win.flis-duplicate");
	g_menu_append(sec, _("Duplicate (linked)"),            "win.flis-duplicate-linked");
	g_menu_append(sec, _("Separate from source"),          "win.flis-unlink");
	g_menu_append_section(m, NULL, G_MENU_MODEL(sec));
	g_object_unref(sec);
	sec = g_menu_new();
	g_menu_append(sec, _("Register Layers…"),              "win.flis-register-layers");
	g_menu_append(sec, _("Layers Match…"),                 "win.flis-layers-match");
	g_menu_append_section(m, NULL, G_MENU_MODEL(sec));
	g_object_unref(sec);
	sec = g_menu_new();
	g_menu_append(sec, _("Move Layer to Group…"),          "win.flis-move-to-group");
	g_menu_append(sec, _("Delete Group…"),                 "win.flis-delete-group");
	g_menu_append_section(m, NULL, G_MENU_MODEL(sec));
	g_object_unref(sec);
	sec = g_menu_new();
	g_menu_append(sec, _("Merge Down…"),                   "win.flis-merge-down");
	g_menu_append(sec, _("Flatten Image…"),                "win.flis-flatten");
	g_menu_append_section(m, NULL, G_MENU_MODEL(sec));
	g_object_unref(sec);
	return m;
}

static const GActionEntry flis_panel_actions[] = {
	{ "flis-export-layer",   on_ctx_export_layer, NULL, NULL, NULL },
	{ "flis-duplicate",      on_ctx_duplicate,        NULL, NULL, NULL },
	{ "flis-duplicate-linked", on_ctx_duplicate_linked, NULL, NULL, NULL },
	{ "flis-unlink",         on_ctx_unlink,           NULL, NULL, NULL },
	{ "flis-register-layers",on_ctx_register_layers, NULL, NULL, NULL },
	{ "flis-layers-match",   on_ctx_layers_match,    NULL, NULL, NULL },
	{ "flis-move-to-group",  on_ctx_move_to_group, NULL, NULL, NULL },
	{ "flis-delete-group",   on_ctx_delete_group,  NULL, NULL, NULL },
	{ "flis-merge-down",     on_ctx_merge_down, NULL, NULL, NULL },
	{ "flis-flatten",        on_ctx_flatten,    NULL, NULL, NULL },
};

static void register_panel_actions(void) {
	/* GTK4 resolves "win.*" action names by walking up from the
	 * widget invoking the action (the GtkMenuButton inside the
	 * panel) to its root window — which is g_panel->window.  Our
	 * panel is a plain GtkWindow (not GtkApplicationWindow) so it
	 * isn't a GActionMap by default; install a GSimpleActionGroup
	 * under the "win" prefix so "win.flis-*" resolves locally. */
	if (!g_panel || !g_panel->window) return;
	GSimpleActionGroup *group = g_simple_action_group_new();
	g_action_map_add_action_entries(G_ACTION_MAP(group),
	                                 flis_panel_actions,
	                                 G_N_ELEMENTS(flis_panel_actions),
	                                 NULL);
	gtk_widget_insert_action_group(g_panel->window, "win",
	                                G_ACTION_GROUP(group));
	g_panel->actions = group;   /* kept: update_action_sensitivity() */
}

/* =========================================================================
 * Refresh: rebuild the GListStore from com.uniq, sync property widgets
 * to the currently-selected layer.
 * ========================================================================= */

/* Position of the SOLE selected row, or GTK_INVALID_LIST_POSITION when
 * zero or several rows are selected.  Single-target flows key off this so
 * a multi-selection reads as "no (single) selection" to them. */
static guint panel_sole_selected_pos(void) {
	if (!g_panel || !g_panel->list_sel) return GTK_INVALID_LIST_POSITION;
	GtkBitset *bs = gtk_selection_model_get_selection(
			GTK_SELECTION_MODEL(g_panel->list_sel));
	guint pos = GTK_INVALID_LIST_POSITION;
	if (gtk_bitset_get_size(bs) == 1)
		pos = gtk_bitset_get_nth(bs, 0);
	gtk_bitset_unref(bs);
	return pos;
}

/* Number of selected rows (of any kind). */
static guint panel_selected_count(void) {
	if (!g_panel || !g_panel->list_sel) return 0;
	GtkBitset *bs = gtk_selection_model_get_selection(
			GTK_SELECTION_MODEL(g_panel->list_sel));
	guint n = (guint)gtk_bitset_get_size(bs);
	gtk_bitset_unref(bs);
	return n;
}

/* item_ids of every selected LAYER row, in list (top-down) order.
 * Caller owns the returned GArray (may be empty, never NULL). */
static GArray *panel_selected_layer_ids(void) {
	GArray *ids = g_array_new(FALSE, FALSE, sizeof(gint));
	if (!g_panel || !g_panel->list_sel) return ids;
	GtkBitset *bs = gtk_selection_model_get_selection(
			GTK_SELECTION_MODEL(g_panel->list_sel));
	guint64 n = gtk_bitset_get_size(bs);
	for (guint64 k = 0; k < n; k++) {
		guint pos = gtk_bitset_get_nth(bs, (guint)k);
		GObject *obj = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), pos);
		if (!obj) continue;
		FlisRowItem *ri = (FlisRowItem *)obj;
		if (ri->kind == FLIS_ROW_KIND_LAYER)
			g_array_append_val(ids, ri->item_id);
		g_object_unref(obj);
	}
	gtk_bitset_unref(bs);
	return ids;
}

static flis_layer_t *current_selected_layer(void) {
	guint pos = panel_sole_selected_pos();
	if (pos == GTK_INVALID_LIST_POSITION) return NULL;
	GObject *obj = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), pos);
	if (!obj) return NULL;
	FlisRowItem *ri = (FlisRowItem *)obj;
	flis_layer_t *lay = row_layer(ri);
	g_object_unref(obj);
	return lay;
}

/* What the panel needs of the selected row and of the stack, copied while the
 * stack is locked: a layer or a group may be gone as soon as it is not. */
struct panel_sel {
	int      kind;      /* of the only selected row: FLIS_ROW_KIND_LAYER or _GROUP;
	                     * -1 if none or several are selected or it is gone */
	gint     item_id;
	gchar   *name;      /* can be NULL */
	guint    n_layers;  /* in the image */
	guint    n_members; /* in the selected group */
	/* of the layer */
	gboolean is_active, is_lowest, is_mono;
	gboolean has_lmask, lmask_has_data, lmask_active;
	size_t   lmask_w, lmask_h;
	/* of the layer or group, or of the first of several selected layers */
	gboolean has_props;
	flis_blend_mode_t blend_mode;
	gfloat   opacity;
	gboolean has_tint;
	flis_tint_t tint;
};

/* The caller holds the stack lock, and calls panel_sel_clear() at the end. */
static void panel_selection_read(struct panel_sel *s) {
	memset(s, 0, sizeof *s);
	s->kind = -1;
	s->n_layers = com.uniq ? g_slist_length(com.uniq->layers) : 0;
	const flis_layer_t *lay = current_selected_layer();
	const flis_group_t *grp = lay ? NULL : current_selected_group();
	if (lay) {
		s->kind = FLIS_ROW_KIND_LAYER;
		s->item_id = lay->item_id;
		s->name = g_strdup(lay->layer_name);
		s->is_active = lay == flis_active_layer();
		s->is_lowest = com.uniq->layers->data == lay;
		s->is_mono = lay->fit && lay->fit->naxes[2] == 1;
		s->lmask_active = lay->lmask_active;
		if (lay->lmask) {
			s->has_lmask = TRUE;
			s->lmask_has_data = lay->lmask->data != NULL;
			s->lmask_w = lay->lmask->w;
			s->lmask_h = lay->lmask->h;
		}
	} else if (grp) {
		s->kind = FLIS_ROW_KIND_GROUP;
		s->item_id = grp->item_id;
		s->name = g_strdup(grp->name);
		GSList *members = flis_group_get_layers(grp);
		s->n_members = g_slist_length(members);
		g_slist_free(members);
		s->has_props = TRUE;
		s->blend_mode = grp->blend_mode;
		s->opacity = grp->opacity;
	} else if (panel_selected_count() > 1) {
		GArray *ids = panel_selected_layer_ids();
		if (ids->len)
			lay = flis_layer_get_by_id(g_array_index(ids, gint, 0));
		g_array_unref(ids);
	}
	if (lay) {
		s->has_props = TRUE;
		s->blend_mode = lay->blend_mode;
		s->opacity = lay->opacity;
		s->has_tint = lay->has_tint;
		s->tint = lay->layer_tint;
	}
}

static void panel_sel_clear(struct panel_sel *s) {
	g_clear_pointer(&s->name, g_free);
}

/* The same for what the user has just asked for, see stack_trylock_or_tell() */
static gboolean panel_selection(struct panel_sel *s) {
	if (!stack_trylock_or_tell())
		return FALSE;
	panel_selection_read(s);
	flis_stack_reader_unlock();
	return TRUE;
}

static void panel_action_set_enabled(const char *name, gboolean enabled) {
	GAction *a = g_action_map_lookup_action(G_ACTION_MAP(g_panel->actions), name);
	if (a)
		g_simple_action_set_enabled(G_SIMPLE_ACTION(a), enabled);
}

/* Enable each layer-menu action only where its handler would do something.
 * The conditions mirror the early-outs in the on_ctx_* handlers, which stay
 * as a backstop. */
static void update_action_sensitivity(const struct panel_sel *s) {
	if (!g_panel || !g_panel->actions) return;
	const gboolean is_flis = is_current_image_flis();
	const gboolean sel_lay = is_flis && s->kind == FLIS_ROW_KIND_LAYER;
	const gboolean sel_grp = is_flis && s->kind == FLIS_ROW_KIND_GROUP;
	const guint n_layers = is_flis ? s->n_layers : 0;
	GArray *ids = panel_selected_layer_ids();
	const gboolean any_layer_selected = is_flis && ids->len > 0;
	g_array_unref(ids);

	/* Merge Down: a group of two or more, or a layer with one beneath it
	 * (com.uniq->layers is bottom-first). */
	const gboolean can_merge = sel_grp ? s->n_members >= 2 : sel_lay && !s->is_lowest;

	panel_action_set_enabled("flis-export-layer",    sel_lay);
	const gboolean plain_row = !is_flis && com.uniq && gfit;
	panel_action_set_enabled("flis-duplicate",       sel_lay || plain_row);
	panel_action_set_enabled("flis-duplicate-linked", sel_lay || plain_row);
	panel_action_set_enabled("flis-unlink",          sel_lay && nde_duplicate_linked_to(s->item_id));
	panel_action_set_enabled("flis-register-layers", (sel_grp ? s->n_members : n_layers) >= 2);
	panel_action_set_enabled("flis-layers-match",    n_layers >= 2);
	panel_action_set_enabled("flis-move-to-group",   any_layer_selected);
	panel_action_set_enabled("flis-delete-group",    sel_grp);
	panel_action_set_enabled("flis-merge-down",      can_merge);
	panel_action_set_enabled("flis-flatten",         n_layers >= 1);
}

/* Compute toolbar button sensitivity from current selection + image
 * state.  Called from refresh_panel and on_selection_changed so the
 * buttons re-enable as soon as the user picks a different row, not
 * only after a panel rebuild. */
static void update_toolbar_sensitivity(const struct panel_sel *s) {
	if (!g_panel) return;
	const gboolean is_flis  = is_current_image_flis();
	const gboolean sel_lay  = s->kind == FLIS_ROW_KIND_LAYER;
	const gboolean have_sel = sel_lay || s->kind == FLIS_ROW_KIND_GROUP;

	/* The plain-image row has no flis_layer_t behind it, so sel_lay is FALSE
	 * for it — but Duplicate is exactly the button that should work there,
	 * promoting first.  Remove and the move buttons stay off: there is
	 * nothing to remove it from and nowhere to move it to. */
	const gboolean plain_row = !is_flis && com.uniq && gfit;
	gtk_widget_set_sensitive(g_panel->btn_remove,    have_sel);
	gtk_widget_set_sensitive(g_panel->btn_duplicate, sel_lay || plain_row);
	gtk_widget_set_sensitive(g_panel->btn_move_up,   have_sel);
	gtk_widget_set_sensitive(g_panel->btn_move_down, have_sel);
	gtk_widget_set_sensitive(g_panel->btn_drag,      sel_lay);
	gtk_widget_set_sensitive(g_panel->btn_add,       com.uniq != NULL);
	gtk_widget_set_sensitive(g_panel->btn_group,     is_flis);

	update_action_sensitivity(s);

	/* Resync the drag toggle to the actual mouse mode — the mode can be
	 * switched away from FLIS drag via the mouse-actions UI, which left
	 * the toggle visually stuck on. */
	gboolean drag_on = (mouse_status == MOUSE_ACTION_FLIS_DRAG_LAYER);
	if (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(g_panel->btn_drag)) != drag_on) {
		g_signal_handlers_block_by_func(g_panel->btn_drag, on_drag_toggled, NULL);
		gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(g_panel->btn_drag), drag_on);
		g_signal_handlers_unblock_by_func(g_panel->btn_drag, on_drag_toggled, NULL);
	}
}

static flis_group_t *current_selected_group(void) {
	guint pos = panel_sole_selected_pos();
	if (pos == GTK_INVALID_LIST_POSITION) return NULL;
	GObject *obj = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), pos);
	if (!obj) return NULL;
	FlisRowItem *ri = (FlisRowItem *)obj;
	flis_group_t *grp = row_group(ri);
	g_object_unref(obj);
	return grp;
}

/* TRUE when more than one panel row is selected — GUI-initiated image ops
 * refuse then, exactly like the group-selected guard (the op would apply
 * to the active layer only, which is misleading with several selected).
 * Reads the cached selection kind so it is safe from worker threads. */
gboolean flis_panel_multi_is_selected(void) {
	return g_panel && g_panel->selected_kind == FLIS_SEL_MULTI;
}

gboolean flis_panel_group_is_selected(void) {
	return g_panel && g_panel->selected_kind == FLIS_ROW_KIND_GROUP;
}

/* item_id of the selected group row, 0 when the selection is not a group.
 * Used by the colour-calibration dialogs to route to the group path. */
gint flis_panel_selected_group_id(void) {
	if (!flis_panel_group_is_selected())
		return 0;
	if (!flis_stack_reader_trylock())
		return g_panel->selected_item_id;   /* who uses it looks it up */
	const flis_group_t *grp = current_selected_group();
	const gint id = grp ? grp->item_id : 0;
	flis_stack_reader_unlock();
	return id;
}

/* TRUE when the panel selection is a group that plausibly composites to a
 * colour image — drives the colour-calibration menu sensitivity. */
gboolean flis_panel_selected_colour_group(void) {
	/* The last answer stands while the layers are in use: the end of the
	 * operation asks again. */
	static gboolean colour = FALSE;
	if (!flis_panel_group_is_selected())
		return colour = FALSE;
	if (flis_stack_reader_trylock()) {
		colour = flis_group_composites_to_colour(current_selected_group());
		flis_stack_reader_unlock();
	}
	return colour;
}

/* Main thread only, like all of the panel */
static gboolean refresh_later_pending = FALSE;
static gboolean own_edit = FALSE;   /* a short edit of the panel was started, see own_edit_runs() */
static gboolean select_waits = FALSE;   /* a click on another layer, for the end of it */
static GtkBitset *followed_rows = NULL;   /* the selection that the panel shows */

static gboolean refresh_panel_retry(gpointer u) {
	(void)u;
	/* A release that did not come here: ask the mouse.  Not only once, as the
	 * release can be on its way. */
	static int released = 0;
	if (list_pressed) {
		GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(g_panel->window));
		GdkSeat *seat = gdk_display_get_default_seat(gtk_widget_get_display(g_panel->window));
		GdkDevice *mouse = seat ? gdk_seat_get_pointer(seat) : NULL;
		GdkModifierType state = 0;   /* gdk_device_get_modifier_state() is always 0 with X11 */
		if (surface && mouse)
			gdk_surface_get_device_position(surface, mouse, NULL, NULL, &state);
		if (state & GDK_BUTTON1_MASK)
			released = 0;
		else if (++released > 2)
			list_pressed = FALSE;
		return G_SOURCE_CONTINUE;
	}
	released = 0;
	/* gfit is one of the layers, or the plain image */
	fits *fit = gfit_reader_trylock();
	if (!fit)
		return G_SOURCE_CONTINUE;
	GSList *layers = com.uniq ? com.uniq->layers : NULL;
	const gboolean is_free = flis_layers_reader_trylock(layers);
	if (is_free)
		flis_layers_reader_unlock(layers);
	gfit_reader_unlock(fit);
	if (!is_free)
		return G_SOURCE_CONTINUE;
	refresh_later_pending = FALSE;
	refresh_panel();
	return G_SOURCE_REMOVE;
}

/* Refresh the panel when no operation is working on the layers or their pixels,
 * and no row is being clicked. */
static void refresh_panel_later(void) {
	if (refresh_later_pending)
		return;
	refresh_later_pending = TRUE;
	g_timeout_add(100, refresh_panel_retry, NULL);
}

static void remember_selection(void) {
	g_clear_pointer(&followed_rows, gtk_bitset_unref);
	GtkBitset *rows = gtk_selection_model_get_selection(GTK_SELECTION_MODEL(g_panel->list_sel));
	followed_rows = gtk_bitset_copy(rows);   /* rows follows the model */
	gtk_bitset_unref(rows);
}

static void refresh_panel(void) {
	if (!g_panel) return;
	/* M-F12: the rebuild walks com.uniq->layers/groups and reads layer
	 * fields; hold the stack reader lock so a worker hook can't free a
	 * layer mid-walk.  Main thread only; no fits/cairo locks and no
	 * blocking calls are made inside (GTK widget setters only).
	 *
	 * TRYLOCK (see flis_composite_ensure_built): a long layer operation
	 * holds the writer lock throughout, and blocking here would freeze the
	 * panel — and, through it, the main loop — for the whole operation.
	 * Reschedule instead; the op's own completion refreshes too, and the
	 * retry catches any path that does not. */
	if (list_pressed || !flis_stack_reader_trylock()) {
		refresh_panel_later();
		return;
	}
	g_panel->refreshing = TRUE;

	const gboolean is_flis = is_current_image_flis();

	/* Remember which rows were selected so we can restore them after the
	 * rebuild — otherwise every refresh (triggered by any mutation)
	 * silently drops the user's selection.  With multi-selection the
	 * whole set is snapshotted as (kind, item_id) pairs. */
	GArray *prev_sel = g_array_new(FALSE, FALSE, sizeof(gint) * 2);
	{
		GtkBitset *bs = gtk_selection_model_get_selection(
				GTK_SELECTION_MODEL(g_panel->list_sel));
		guint64 nsel = gtk_bitset_get_size(bs);
		for (guint64 k = 0; k < nsel; k++) {
			guint psel = gtk_bitset_get_nth(bs, (guint)k);
			GObject *po = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), psel);
			if (po) {
				FlisRowItem *pri = (FlisRowItem *)po;
				gint pair[2] = { pri->kind, pri->item_id };
				g_array_append_val(prev_sel, pair);
				g_object_unref(po);
			}
		}
		gtk_bitset_unref(bs);
	}

	/* Rebuild the row model.  Cheap (2-8 layers typical).
	 *
	 * Display convention (Photoshop / GIMP standard):
	 *   - Top of stack (highest layer_order) at the VISUAL top of list
	 *   - Base layer (lowest layer_order) at the VISUAL bottom
	 *
	 * com.uniq->layers is sorted ascending by layer_order — i.e.,
	 * com.uniq->layers->data is the BASE.  To render top-down we walk
	 * back-to-front: collect into an array, then iterate from index
	 * (n-1) down to 0.
	 *
	 * Group rendering: when we cross from one group_id to a different
	 * one (going top-down), we emit a group HEADER row right above
	 * the first child layer we see for that group.  Child layers get
	 * indent_level=1.  A layer with group_id==0 stays flat
	 * (indent_level=0, no header). */
	g_list_store_remove_all(g_panel->list_store);
	if (!is_flis && com.uniq && gfit) {
		/* A plain FITS is a stack of one, and saying so is what makes the
		 * panel's toolbar mean anything before the image is promoted: an
		 * empty list read as "layers are not for this image" when in fact
		 * Add and Duplicate are one promote away. */
		FlisRowItem *ri = flis_row_item_new(FLIS_ROW_KIND_PLAIN, 0, 0);
		g_list_store_append(g_panel->list_store, ri);
		g_object_unref(ri);
	}
	if (is_flis && com.uniq && com.uniq->layers) {
		/* Snapshot to a pointer array for index-based reverse walk. */
		const guint n = g_slist_length(com.uniq->layers);
		flis_layer_t **arr = g_new(flis_layer_t *, n);
		guint i = 0;
		for (GSList *l = com.uniq->layers; l; l = l->next, i++)
			arr[i] = (flis_layer_t *)l->data;

		GHashTable *emitted_groups = g_hash_table_new(g_direct_hash, g_direct_equal);

		/* Walk top-down (highest layer_order → lowest). */
		for (gint k = (gint)n - 1; k >= 0; k--) {
			flis_layer_t *lay = arr[k];
			if (!lay) continue;
			const gint gid = lay->group_id;
			flis_group_t *grp = (gid != 0) ? flis_group_get_by_id(gid) : NULL;
			if (gid != 0 &&
			    !g_hash_table_contains(emitted_groups, GINT_TO_POINTER(gid))) {
				FlisRowItem *hri = flis_row_item_new(FLIS_ROW_KIND_GROUP, gid, 0);
				g_list_store_append(g_panel->list_store, hri);
				g_object_unref(hri);
				g_hash_table_insert(emitted_groups, GINT_TO_POINTER(gid),
				                     GINT_TO_POINTER(1));
			}
			/* Skip member rows when the group is collapsed — the header
			 * row's chevron is the user's affordance to expand. */
			if (grp && grp->collapsed) continue;
			FlisRowItem *ri = flis_row_item_new(FLIS_ROW_KIND_LAYER, lay->item_id,
			                                     gid != 0 ? 1 : 0);
			g_list_store_append(g_panel->list_store, ri);
			g_object_unref(ri);
		}
		g_hash_table_destroy(emitted_groups);
		g_free(arr);
	}

	/* Restore the previously-selected rows by item_id (matches across
	 * the rebuild — the same layer/group keeps its identity even if
	 * its index in the store moved due to other layers being added /
	 * removed / reordered).
	 *
	 * A pending "select the newly added layer" request overrides the
	 * restore: the add/duplicate hooks make the new layer ACTIVE, so
	 * selecting the active layer's row lands on it. */
	if (prev_sel->len == 1) {
		/* One selected layer is the active one.  If a script or a command
		 * has made another one active, the selection follows: a click on the
		 * row that is still selected would do nothing.  Not if the user has
		 * just selected it and it becomes the active one in a moment. */
		const gint *pair = &g_array_index(prev_sel, gint, 0);
		const flis_layer_t *act = flis_active_layer();
		if (act && !select_waits && pair[0] == FLIS_ROW_KIND_LAYER
				&& pair[1] != act->item_id && flis_layer_get_by_id(pair[1]))
			pending_select_new_layer = TRUE;
	}
	guint restored = 0;
	if (!pending_select_new_layer && prev_sel->len > 0) {
		gtk_selection_model_unselect_all(GTK_SELECTION_MODEL(g_panel->list_sel));
		const guint nstore = g_list_model_get_n_items(G_LIST_MODEL(g_panel->list_store));
		for (guint i = 0; i < nstore; i++) {
			GObject *o = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), i);
			FlisRowItem *ri = (FlisRowItem *)o;
			gboolean match = FALSE;
			for (guint k = 0; k < prev_sel->len && !match; k++) {
				gint *pair = &g_array_index(prev_sel, gint, k * 2);
				match = (ri->kind == pair[0] && ri->item_id == pair[1]);
			}
			g_object_unref(o);
			if (match) {
				gtk_selection_model_select_item(
						GTK_SELECTION_MODEL(g_panel->list_sel), i, FALSE);
				restored++;
			}
		}
	}
	/* Nothing is selected when an image is shown for the first time, or when the
	 * selected rows are gone: then it is the active layer. */
	if (!restored) {
		pending_select_new_layer = FALSE;
		flis_layer_t *act = flis_active_layer();
		if (act) {
			const guint nstore = g_list_model_get_n_items(G_LIST_MODEL(g_panel->list_store));
			for (guint i = 0; i < nstore; i++) {
				GObject *o = g_list_model_get_item(G_LIST_MODEL(g_panel->list_store), i);
				FlisRowItem *ri = (FlisRowItem *)o;
				gboolean match = (ri->kind == FLIS_ROW_KIND_LAYER
				                  && ri->item_id == act->item_id);
				g_object_unref(o);
				if (match) {
					gtk_selection_model_select_item(
							GTK_SELECTION_MODEL(g_panel->list_sel), i, TRUE);
					/* The refreshing gate suppresses on_selection_changed;
					 * mirror what it would have recorded. */
					g_panel->selected_kind    = FLIS_ROW_KIND_LAYER;
					g_panel->selected_item_id = act->item_id;
					break;
				}
			}
		}
	}
	g_array_unref(prev_sel);

	struct panel_sel s;
	panel_selection_read(&s);
	flis_stack_reader_unlock();

	if (s.kind >= 0) {
		g_panel->selected_kind = s.kind;
		g_panel->selected_item_id = s.item_id;
	}

	/* Sync property widgets to selection. */
	sync_property_widgets(&s);

	/* Sensitivity of toolbar buttons. */
	update_toolbar_sensitivity(&s);

	panel_sel_clear(&s);
	if (!select_waits)
		remember_selection();
	g_panel->refreshing = FALSE;

	/* The mask dialogs' "Target" dropdowns list the same layer stack, and were
	 * built when each dialog was shown: a dialog left open across an add,
	 * duplicate, remove or rename offered the old stack, so the mask went to
	 * the wrong layer.  Rebuilt here for the same reason the panel is. */
	masks_gui_refresh_target_combos();

	/* History section mirrors the provenance log; refreshed with the stack
	 * lock released (its snapshot takes only the nde leaf mutex; target
	 * name resolution re-reads the live stack lock-free like the rest of
	 * the panel's main-thread accessors). */
	refresh_history();
}

/* The name in the entry, which on_name_activate() compares with what is there. */
static void show_name(const gchar *name) {
	g_free(g_panel->name_shown);
	g_panel->name_shown = g_strdup(name ? name : "");
	gtk_editable_set_text(GTK_EDITABLE(g_panel->name_entry), g_panel->name_shown);
}

static void show_opacity(double percent) {
	g_panel->opacity_shown = percent;
	gtk_adjustment_set_value(g_panel->opacity_adj, percent);
}

/* Set the property panel to a "nothing selected" state. */
static void sync_property_widgets_empty(void) {
	gtk_widget_set_sensitive(g_panel->prop_frame, FALSE);
	gtk_widget_set_sensitive(g_panel->mask_frame, FALSE);
	show_name("");
	gtk_button_set_label(GTK_BUTTON(g_panel->mask_status_btn), _("(no mask)"));
	gtk_widget_set_sensitive(g_panel->tint_frame, FALSE);
}

/* Fill the property panel widgets for a selected LAYER. */
static void sync_property_widgets_for_layer(const struct panel_sel *s) {
	gtk_widget_set_sensitive(g_panel->prop_frame, TRUE);
	gtk_widget_set_sensitive(g_panel->mask_frame, TRUE);

	show_name(s->name);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(g_panel->blend_dropdown),
	                            index_for_blend_mode(s->blend_mode));
	show_opacity(s->opacity * 100.0f);

	/* Tint sub-frame sensitivity: only mono layers can be tinted. */
	gtk_widget_set_sensitive(g_panel->tint_frame, s->is_mono);
	gtk_check_button_set_active(GTK_CHECK_BUTTON(g_panel->tint_check), s->has_tint);
	if (s->has_tint) {
		GdkRGBA rgba = {
			(float)s->tint.r,
			(float)s->tint.g,
			(float)s->tint.b,
			1.0f
		};
		gtk_color_dialog_button_set_rgba(GTK_COLOR_DIALOG_BUTTON(g_panel->tint_color_btn), &rgba);
	}

	/* Mask sub-frame */
	if (s->has_lmask) {
		gchar *txt = g_strdup_printf(_("Layer mask (%zux%zu, %s)"),
			s->lmask_w, s->lmask_h,
			s->lmask_active ? _("active") : _("inactive"));
		gtk_button_set_label(GTK_BUTTON(g_panel->mask_status_btn), txt);
		g_free(txt);
		gtk_button_set_label(GTK_BUTTON(g_panel->mask_toggle_btn), _("Remove…"));
		gtk_widget_set_sensitive(g_panel->mask_move_btn, TRUE);
	} else {
		gtk_button_set_label(GTK_BUTTON(g_panel->mask_status_btn), _("(no mask)"));
		gtk_button_set_label(GTK_BUTTON(g_panel->mask_toggle_btn), _("Add…"));
		gtk_widget_set_sensitive(g_panel->mask_move_btn, FALSE);
	}

	/* View-row visible only when both a processing mask and a layer
	 * mask exist — picks which one the global mask tab and the tint
	 * overlay on the image vports source from. */
	fits *locked = gfit_reader_trylock();
	const gboolean has_proc_mask = (locked && locked->mask && locked->mask->data);
	if (locked)
		gfit_reader_unlock(locked);
	else
		refresh_panel_later();
	const gboolean both_masks    = has_proc_mask && s->lmask_has_data;
	gtk_widget_set_visible(g_panel->mask_view_row, both_masks);

	/* Sync the radio state to com.uniq's view enum without firing
	 * the toggled handlers (which would loop back into the model). */
	if (both_masks && com.uniq) {
		GtkCheckButton *want = (com.uniq->flis_mask_view == 1)
		    ? GTK_CHECK_BUTTON(g_panel->mask_view_layer_radio)
		    : GTK_CHECK_BUTTON(g_panel->mask_view_proc_radio);
		if (!siril_toggle_get_active(GTK_WIDGET(want))) {
			g_signal_handlers_block_by_func(
			    g_panel->mask_view_proc_radio,
			    on_mask_view_radio_toggled, GINT_TO_POINTER(0));
			g_signal_handlers_block_by_func(
			    g_panel->mask_view_layer_radio,
			    on_mask_view_radio_toggled, GINT_TO_POINTER(1));
			gtk_check_button_set_active(want, TRUE);
			g_signal_handlers_unblock_by_func(
			    g_panel->mask_view_proc_radio,
			    on_mask_view_radio_toggled, GINT_TO_POINTER(0));
			g_signal_handlers_unblock_by_func(
			    g_panel->mask_view_layer_radio,
			    on_mask_view_radio_toggled, GINT_TO_POINTER(1));
		}
	}
}

/* Fill the property panel widgets for a selected GROUP.  Groups support
 * name / blend mode / opacity (the same three widgets as layers).
 * Tint and mask are layer-only concepts — disable / hide them. */
static void sync_property_widgets_for_group(const struct panel_sel *s) {
	gtk_widget_set_sensitive(g_panel->prop_frame, TRUE);
	gtk_widget_set_sensitive(g_panel->mask_frame, FALSE);

	show_name(s->name);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(g_panel->blend_dropdown),
	                            index_for_blend_mode(s->blend_mode));
	show_opacity(s->opacity * 100.0f);

	/* Tint sub-frame: not applicable to groups. */
	gtk_widget_set_sensitive(g_panel->tint_frame, FALSE);
	gtk_check_button_set_active(GTK_CHECK_BUTTON(g_panel->tint_check), FALSE);

	/* Mask sub-frame: groups don't carry their own lmask. */
	gtk_button_set_label(GTK_BUTTON(g_panel->mask_status_btn), _("(groups have no mask)"));
	gtk_widget_set_visible(g_panel->mask_view_row, FALSE);
}

/* Multi-selection: blend / opacity / tint edits apply to every selected
 * layer, so those widgets stay live.  Name and mask are single-layer
 * concepts.  Values shown are the FIRST selected layer's, as a reference. */
static void sync_property_widgets_for_multi(const struct panel_sel *s) {
	gtk_widget_set_sensitive(g_panel->prop_frame, TRUE);
	gtk_widget_set_sensitive(g_panel->mask_frame, FALSE);
	gtk_widget_set_sensitive(g_panel->tint_frame, TRUE);

	show_name(_("(multiple layers)"));
	if (s->has_props) {
		gtk_drop_down_set_selected(GTK_DROP_DOWN(g_panel->blend_dropdown),
		                            index_for_blend_mode(s->blend_mode));
		show_opacity(s->opacity * 100.0f);
		gtk_check_button_set_active(GTK_CHECK_BUTTON(g_panel->tint_check),
		                             s->has_tint);
	}
	gtk_button_set_label(GTK_BUTTON(g_panel->mask_status_btn), _("(no mask)"));
	gtk_widget_set_visible(g_panel->mask_view_row, FALSE);
}

/* Sync the property panel to current selection (layer, group, multi, or
 * none).  Guards against the cascade of widget "changed" signals firing
 * dispatch_op while we're updating display state. */
static void sync_property_widgets(const struct panel_sel *s) {
	const gboolean was_refreshing = g_panel->refreshing;
	g_panel->refreshing = TRUE;

	if (s->kind == FLIS_ROW_KIND_LAYER)
		sync_property_widgets_for_layer(s);
	else if (s->kind == FLIS_ROW_KIND_GROUP)
		sync_property_widgets_for_group(s);
	else if (g_panel->selected_kind == FLIS_SEL_MULTI)
		sync_property_widgets_for_multi(s);
	else
		sync_property_widgets_empty();

	g_panel->refreshing = was_refreshing;
}

/* =========================================================================
 * Operation dispatch helpers
 *
 * Every panel mutation routes through generic_layer_worker (§1.5).  The
 * hook is a tiny closure over (target_item_id, op_kind, payload) — when
 * com.script is set the worker short-circuits the undo gate, matching
 * the headless command-driven path.
 *
 * For property-only mutations (visibility, blend, opacity, tint), the
 * hook calls the matching flis_layer_set_* primitive.  The dispatch
 * helper sets invalidate_flags to the narrowest applicable
 * FLIS_INV_* combination (§3.4).
 * ========================================================================= */

enum op_kind {
	OP_SET_VISIBLE, OP_SET_LOCKED, OP_SET_NAME, OP_SET_BLEND,
	OP_SET_OPACITY, OP_SET_TINT, OP_CLEAR_TINT,
	OP_SET_LMASK_ACTIVE, OP_UNGROUP,
	OP_GROUP_SET_VISIBLE, OP_GROUP_SET_NAME, OP_GROUP_SET_BLEND, OP_GROUP_SET_OPACITY,
	OP_LAYER_REMOVE, OP_LAYER_DUPLICATE, OP_LAYER_UNLINK,
	OP_LAYER_MOVE_UP, OP_LAYER_MOVE_DOWN,
};

struct op_payload {
	destructor    destroy_fn;
	gint          target_id;
	enum op_kind  kind;
	gboolean      bool_v;
	gchar        *str_v;
	flis_blend_mode_t blend_v;
	gfloat        float_v;
	double        r, g, b;
	GArray       *extra_ids;     /* multi-select: further layer item_ids the
	                              * same PROPERTY op applies to (owned, may be
	                              * NULL).  Only the property kinds honour it. */
	gboolean      own_edit;      /* it is the one of own_edit */
};

static gboolean select_again(gpointer p) {
	(void)p;
	if (g_panel && select_waits)
		on_selection_changed(NULL, 0, 0, NULL);
	return G_SOURCE_REMOVE;
}

static void op_payload_free(gpointer p) {
	struct op_payload *op = p;
	if (!op) return;
	if (op->own_edit) {   /* it has ended, on this thread */
		own_edit = FALSE;
		g_idle_add(select_again, NULL);
	}
	if (op->extra_ids)
		g_array_unref(op->extra_ids);
	g_free(op->str_v);
	g_free(op);
}

/* Apply a PROPERTY op to one layer.  Shared by the primary target and the
 * multi-select extras.  Returns non-zero on failure. */
static int apply_layer_prop(struct op_payload *op, flis_layer_t *lay) {
	if (!lay) return 1;
	switch (op->kind) {
		case OP_SET_NAME:    return flis_layer_set_name(lay, op->str_v);
		case OP_SET_LMASK_ACTIVE:
			if (!lay->lmask) return 1;
			lay->lmask_active = op->bool_v;
			flis_layer_touch_modified(lay);
			return 0;
		case OP_SET_VISIBLE: return flis_layer_set_visible(lay, op->bool_v);
		case OP_SET_LOCKED:  return flis_layer_set_locked(lay, op->bool_v);
		case OP_SET_BLEND:   return flis_layer_set_blend_mode(lay, op->blend_v);
		case OP_SET_OPACITY: return flis_layer_set_opacity(lay, op->float_v);
		case OP_SET_TINT:    return flis_layer_set_tint(lay, op->r, op->g, op->b);
		case OP_CLEAR_TINT:  return flis_layer_clear_tint(lay);
		default:             return 1;
	}
}

/* NDE record for a PROPERTY op on @item_id — the compositing kinds only
 * (sketch §13.2 records visibility/blend/opacity; lock/tint are display
 * attributes not recorded in phase 1).  Returns the record id, 0 when the
 * kind captures nothing. */
static gint64 capture_layer_prop(struct op_payload *op, gint item_id) {
	GString *kv;
	switch (op->kind) {
		case OP_SET_OPACITY:
			kv = nde_kv_start();
			nde_kv_add_float(kv, "opacity", op->float_v);
			return nde_capture_structural("layer.set_opacity", NDE_SCOPE_LAYER,
			                              item_id, nde_kv_end(kv), _("Set opacity"));
		case OP_SET_BLEND:
			/* blend value is the frozen flis_blend_mode_t enum (int). */
			kv = nde_kv_start();
			nde_kv_add_int(kv, "blend", op->blend_v);
			return nde_capture_structural("layer.set_blend", NDE_SCOPE_LAYER,
			                              item_id, nde_kv_end(kv), _("Set blend mode"));
		case OP_SET_VISIBLE:
			kv = nde_kv_start();
			nde_kv_add_bool(kv, "visible", op->bool_v);
			return nde_capture_structural("layer.set_visible", NDE_SCOPE_LAYER,
			                              item_id, nde_kv_end(kv), _("Set visibility"));
		case OP_SET_TINT:
			kv = nde_kv_start();
			nde_kv_add_bool(kv, "tinted", TRUE);
			nde_kv_add_double(kv, "r", op->r);
			nde_kv_add_double(kv, "g", op->g);
			nde_kv_add_double(kv, "b", op->b);
			return nde_capture_structural("layer.set_tint", NDE_SCOPE_LAYER,
			                              item_id, nde_kv_end(kv), _("Set tint"));
		case OP_CLEAR_TINT:
			kv = nde_kv_start();
			nde_kv_add_bool(kv, "tinted", FALSE);
			return nde_capture_structural("layer.set_tint", NDE_SCOPE_LAYER,
			                              item_id, nde_kv_end(kv), _("Clear tint"));
		default:
			return 0;
	}
}

/* A PROPERTY op on all its layers: one undo entry, if something changed, and one
 * record per layer. */
static int layer_props_hook(struct op_payload *op, const char *desc) {
	GSList *targets = NULL;
	for (guint i = 0; i <= (op->extra_ids ? op->extra_ids->len : 0); i++) {
		const gint id = i ? g_array_index(op->extra_ids, gint, i - 1) : op->target_id;
		flis_layer_t *lay = flis_layer_get_by_id(id);
		if (lay)
			targets = g_slist_append(targets, lay);
		else
			siril_log_warning(_("FLIS: layer id %d vanished — property not applied\n"), id);
	}
	if (!targets)
		return 1;
	historic *undo = NULL;
	if (undo_prepare_flis_layers(targets, NULL, 0, desc, &undo)) {
		g_slist_free(targets);
		return undo_storage_refused(desc);
	}
	int rc = 0;
	guint changes = 0;
	for (GSList *l = targets; l; l = l->next) {
		flis_layer_t *lay = (flis_layer_t *)l->data;
		flis_layer_props_t pre;
		flis_layer_capture_props(lay, &pre);
		if (apply_layer_prop(op, lay)) {
			rc = 1;
			continue;
		}
		const guint changed = undo_props_changed(&pre, lay);
		if (changed)
			capture_layer_prop(op, lay->item_id);
		changes |= changed;
	}
	g_slist_free(targets);
	if (changes) {
		undo_drop_redo();
		undo_prepared_set_changes(undo, changes);
		undo_commit_recorded(undo);
	} else {
		undo_discard(undo);
	}
	return rc;
}

static int op_hook(struct generic_layer_args *args) {
	struct op_payload *op = (struct op_payload *)args->user;
	const gboolean is_group_op =
		(op->kind == OP_GROUP_SET_VISIBLE ||
		 op->kind == OP_GROUP_SET_NAME    ||
		 op->kind == OP_GROUP_SET_BLEND   ||
		 op->kind == OP_GROUP_SET_OPACITY);
	flis_layer_t *lay = is_group_op ? NULL : flis_layer_get_by_id(op->target_id);
	flis_group_t *grp = is_group_op ? flis_group_get_by_id(op->target_id) : NULL;

	int rc;
	switch (op->kind) {
		case OP_SET_VISIBLE:
		case OP_SET_LOCKED:
		case OP_SET_NAME:
		case OP_SET_BLEND:
		case OP_SET_OPACITY:
		case OP_SET_TINT:
		case OP_CLEAR_TINT:
		case OP_SET_LMASK_ACTIVE:
			rc = layer_props_hook(op, args->description); break;
		case OP_UNGROUP:
			if (lay && lay->group_id == 0) { rc = 0; break; }
			rc = lay ? flis_layer_set_group(lay, 0) : 1;
			if (!rc) undo_changed_without(args->description);
			break;
		case OP_GROUP_SET_VISIBLE: rc = grp ? flis_group_set_visible(grp, op->bool_v) : 1; break;
		case OP_GROUP_SET_NAME:    rc = grp ? flis_group_set_name(grp, op->str_v)    : 1; break;
		case OP_GROUP_SET_BLEND:   rc = grp ? flis_group_set_blend_mode(grp, op->blend_v) : 1; break;
		case OP_GROUP_SET_OPACITY: rc = grp ? flis_group_set_opacity(grp, op->float_v)   : 1; break;
		case OP_LAYER_REMOVE: rc = lay ? flis_layer_remove_recorded(lay) : 1; break;
		case OP_LAYER_DUPLICATE: {
			/* target_id 0 is the plain-image row: promote first, then
			 * duplicate the base layer that promotion just made.  Same
			 * bargain flis_addlayer_hook strikes, for the same reason —
			 * duplicating a plain image can only mean this. */
			if (!lay && op->target_id == 0 && !is_current_image_flis()) {
				if (flis_promote_from_gfit(NULL)) { rc = 1; break; }
				lay = flis_active_layer();
			}
			if (!lay) { rc = 1; break; }
			rc = (op->bool_v ? flis_layer_duplicate_linked(lay) : flis_layer_duplicate_recorded(lay)) ? 0 : 1;
			break;
		}
		case OP_LAYER_UNLINK: rc = lay ? flis_layer_unlink(lay) : 1; break;
		case OP_LAYER_MOVE_UP:   rc = lay ? flis_layer_move_up(lay)   : 1; break;
		case OP_LAYER_MOVE_DOWN: rc = lay ? flis_layer_move_down(lay) : 1; break;
		default: rc = 1; break;
	}

	/* NDE provenance capture (sketch §13.2) — intent-site: this GUI funnel is
	 * reached only from user intent, whereas the low-level flis_layer_set_*
	 * setters are ALSO called by load and by test fixtures, so capture must
	 * NOT live in them.  Capture here, after the mutation succeeded.
	 * move_up/move_down/set_name/set_locked/lmask-active/ungroup and the
	 * group ops are deliberately excluded here: move_up/down self-record
	 * in the backend; the rest are display attributes not recorded
	 * (tint joined the recorded compositing set alongside
	 * visibility/blend/opacity — sketch §13.2 as extended).
	 * layer_props_hook() records what it changes. */
	if (rc == 0) {
		switch (op->kind) {
			case OP_GROUP_SET_VISIBLE:
			case OP_GROUP_SET_NAME:
			case OP_GROUP_SET_BLEND:
			case OP_GROUP_SET_OPACITY:
				/* No group-props undo record type exists yet; until then, at
				 * least tell the user instead of silently doing nothing on
				 * Ctrl-Z. */
				undo_drop_redo();
				if (!com.script)
					siril_log_message(_("Note: group property changes cannot be undone yet\n"));
				break;
			default: break;
		}
	}
	return rc;
}

/* TRUE if @op changes a layer that is locked, see flis_lock_refuses_op(), or if
 * that cannot be asked now */
static gboolean op_refused_by_lock(const struct op_payload *op, const char *desc) {
	switch (op->kind) {
		case OP_SET_VISIBLE:
		case OP_SET_LOCKED:
		case OP_LAYER_DUPLICATE:
		case OP_LAYER_UNLINK:
		case OP_GROUP_SET_VISIBLE:
		case OP_GROUP_SET_NAME:
		case OP_GROUP_SET_BLEND:
		case OP_GROUP_SET_OPACITY:
			return FALSE;
		default:
			break;
	}
	if (!stack_trylock_or_tell())
		return TRUE;
	gboolean refused = flis_lock_refuses_op(flis_layer_get_by_id(op->target_id), desc);
	for (guint i = 0; !refused && op->extra_ids && i < op->extra_ids->len; i++)
		refused = flis_lock_refuses_op(flis_layer_get_by_id(
				g_array_index(op->extra_ids, gint, i)), desc);
	flis_stack_reader_unlock();
	return refused;
}

static gboolean dispatch_op(struct op_payload *op, const char *desc,
                         int invalidate_flags) {
	if (nde_amend_refuses_op(desc) || op_refused_by_lock(op, desc)) {
		/* a new opacity was shown already */
		gui_iface.flis_display_invalidate(invalidate_flags, op->target_id);
		flis_drag_tick_refresh();
		op_payload_free(op);
		flis_gui_update_from_idle();   /* show the unchanged value again */
		return FALSE;
	}
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer        = NULL;     /* hook resolves layer from op->target_id */
	args->layer_hook   = op_hook;
	args->user         = op;
	args->description  = g_strdup(desc);
	args->verbose      = FALSE;
	args->invalidate_flags   = invalidate_flags;
	args->invalidate_item_id = op->target_id;
	if (nde_amend_refuses_op(desc) || !start_in_new_thread(generic_layer_worker, args)) {
		/* nothing ran: show the unchanged value again, in the image too where
		 * a new opacity was shown already */
		gui_iface.flis_display_invalidate(invalidate_flags, op->target_id);
		flis_drag_tick_refresh();
		flis_gui_update_from_idle();
		free_generic_layer_args(args);
		return FALSE;
	}
	/* op is freed on this thread, so not yet */
	op->own_edit = op->kind != OP_LAYER_REMOVE && op->kind != OP_LAYER_DUPLICATE
		&& op->kind != OP_LAYER_UNLINK;
	own_edit = op->own_edit;
	return TRUE;
}

/* Whether the operation that is using the layers is such an edit.  To be asked
 * when they are in use: its job is active then. */
static gboolean own_edit_runs(void) {
	if (!processing_is_used_by_another())
		own_edit = FALSE;
	return own_edit;
}

/* Fill op->target_id (and extra_ids for a multi-selection) with the LAYER
 * targets of a property edit.  Returns FALSE when no layer is selected. */
static gboolean op_fill_layer_targets(struct op_payload *op) {
	if (g_panel->selected_kind == FLIS_SEL_MULTI) {
		GArray *ids = panel_selected_layer_ids();
		if (ids->len == 0) {
			g_array_unref(ids);
			return FALSE;
		}
		op->target_id = g_array_index(ids, gint, 0);
		if (ids->len > 1) {
			op->extra_ids = g_array_sized_new(FALSE, FALSE, sizeof(gint),
			                                  ids->len - 1);
			for (guint i = 1; i < ids->len; i++) {
				gint id = g_array_index(ids, gint, i);
				g_array_append_val(op->extra_ids, id);
			}
		}
		g_array_unref(ids);
		return TRUE;
	}
	if (g_panel->selected_kind == FLIS_ROW_KIND_LAYER
	    && g_panel->selected_item_id != 0) {
		op->target_id = g_panel->selected_item_id;
		return TRUE;
	}
	return FALSE;
}

/* Ungroup helper usable from code that sits above the op_payload
 * definition (the drag-and-drop edge handler). */
static void dispatch_ungroup(gint layer_id) {
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id  = layer_id;
	op->kind       = OP_UNGROUP;
	dispatch_op(op, _("Remove from group"), FLIS_INV_STACK);
}

/* =========================================================================
 * Signal handlers
 * ========================================================================= */

static void on_row_visible_toggled(GtkToggleButton *btn, gpointer u) {
	if (g_panel && g_panel->refreshing) return;
	gint encoded = GPOINTER_TO_INT(u);
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->bool_v = gtk_toggle_button_get_active(btn);
	if (encoded < 0) {
		op->target_id = -encoded;
		op->kind = OP_GROUP_SET_VISIBLE;
		dispatch_op(op, _("Group visibility"), FLIS_INV_STACK);
	} else {
		op->target_id = encoded;
		op->kind = OP_SET_VISIBLE;
		dispatch_op(op, _("Layer visibility"), FLIS_INV_STACK);
	}
}

static void on_row_lock_toggled(GtkToggleButton *btn, gpointer u) {
	if (g_panel && g_panel->refreshing) return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = GPOINTER_TO_INT(u);
	op->kind = OP_SET_LOCKED;
	op->bool_v = gtk_toggle_button_get_active(btn);
	/* Locked is editorial state — no display invalidation needed but
	 * the panel needs a refresh; use LAYER_PROPS as the narrowest
	 * flag that still triggers the refresh cycle. */
	dispatch_op(op, _("Layer locked"), FLIS_INV_LAYER_PROPS);
}

/* Group header chevron toggle.  Pure UI state — flips
 * flis_group_t.collapsed and refreshes the panel.  No worker dispatch
 * (the collapse state is panel-only; the composite is unaffected). */
static void on_group_expander_clicked(GtkButton *btn, gpointer u) {
	(void)btn;
	if (g_panel && g_panel->refreshing) return;
	const gint gid = GPOINTER_TO_INT(u);
	if (!stack_trylock_or_tell()) return;
	flis_group_t *grp = flis_group_get_by_id(gid);
	if (grp)
		grp->collapsed = !grp->collapsed;   /* used by this thread only */
	flis_stack_reader_unlock();
	if (grp)
		refresh_panel();
}

/* Not in the handler of a click, and without a lock.  One box at a time: a drag
 * goes on until it has the focus. */
static gboolean busy_box_open = FALSE;

static gboolean busy_box(gpointer text) {
	siril_message_dialog(GTK_MESSAGE_WARNING, _("Operation in progress"), text);
	if (com.script)
		siril_log_warning("%s\n", (const char *)text);   /* there is no box then */
	opacity_scale_pressed = FALSE;   /* the box got the release */
	busy_box_open = FALSE;
	return G_SOURCE_REMOVE;
}

static void tell_busy(const char *text) {
	if (!busy_box_open)
		g_idle_add(busy_box, (gpointer)text);
	busy_box_open = TRUE;
}

/* Layers are not added, removed or merged while a processing dialog is open: its
 * preview and Apply are about the active layer. */
static gboolean refused_by_dialog(void) {
	if (!gui_iface.is_dialog_open())
		return FALSE;
	tell_busy(flis_layer_change_refused());
	return TRUE;
}

/* A refused selection: select what is shown.  The rows are the same, as only
 * refresh_panel() makes others. */
static gboolean show_followed_selection(gpointer p) {
	(void)p;
	if (!g_panel || !followed_rows)
		return G_SOURCE_REMOVE;
	GtkBitset *all = gtk_bitset_new_range(0, g_list_model_get_n_items(G_LIST_MODEL(g_panel->list_store)));
	g_panel->refreshing = TRUE;
	gtk_selection_model_set_selection(GTK_SELECTION_MODEL(g_panel->list_sel), followed_rows, all);
	g_panel->refreshing = FALSE;
	gtk_bitset_unref(all);
	return G_SOURCE_REMOVE;
}

/* Make what the panel shows, and the active layer, follow the selection.  If that
 * is not possible, nothing is changed and the reason is returned. */
static const char *follow_selection(void) {
	if (!flis_stack_reader_trylock())
		return _("Cannot change the selected layer while an operation is in progress");
	struct panel_sel s;
	panel_selection_read(&s);
	const flis_layer_t *lay = flis_layer_get_by_id(s.item_id);
	const gint index = lay ? flis_layer_get_index(lay) : -1;
	flis_stack_reader_unlock();
	const gboolean other_layer = s.kind == FLIS_ROW_KIND_LAYER && !s.is_active;
	const gboolean switched = other_layer && index >= 0;
	const char *refused = switched ? flis_switch_active_layer_gui(index) : NULL;
	if (refused) {
		panel_sel_clear(&s);
		return refused;
	}
	/* Several rows selected: single-target state reads as "nothing",
	 * multi-aware flows read the whole set via panel_selected_layer_ids.
	 * The explicit kind marker is what the worker guard and Move-to-group
	 * check. */
	g_panel->selected_kind = panel_selected_count() > 1 ? FLIS_SEL_MULTI : s.kind;
	g_panel->selected_item_id = s.item_id;
	remember_selection();

	/* §4.5 checkoff: selecting a layer rebinds gfit (and uniq->fit,
	 * uniq->chans, uniq->active_layer) so tools that operate on gfit
	 * — asinh, GHS, MTF, histogram, etc. — act on the right layer.
	 * Composite cache is intentionally NOT rebuilt; the display still
	 * shows the composite, so the active-layer switch is invisible
	 * on screen until a tool touches gfit.
	 * Preview/ROI-coherent switch: reverts a live preview on the outgoing
	 * layer and re-arms it on this one, and refreshes the ROI pixel cache
	 * (see flis_switch_active_layer_gui). */
	sync_property_widgets(&s);
	update_toolbar_sensitivity(&s);   /* re-enable Remove/Duplicate/etc. */
	panel_sel_clear(&s);
	/* The colour-calibration menu items follow the panel selection (a
	 * colour group widens their sensitivity); a group selection changes
	 * no active layer, so refresh the action state explicitly. */
	update_MenuItem(NULL);

	if (switched) {
		gui_iface.redraw_image(REDRAW_ALL);
		/* Refresh so the active-layer-row CSS class moves to the
		 * newly active row.  Selection is preserved across the
		 * rebuild by refresh_panel's snapshot/restore. */
		refresh_panel();
	}
	/* An opacity edit still settling belongs to the outgoing item: commit it
	 * now rather than lose it.  Last, because it starts an operation that
	 * needs the layers for itself. */
	opacity_commit(TRUE);
	return NULL;
}

static void on_selection_changed(GtkSelectionModel *sel, guint pos, guint nitems, gpointer u) {
	(void)sel; (void)pos; (void)nitems; (void)u;
	if (!g_panel || g_panel->refreshing) return;
	select_waits = FALSE;
	const char *refused = follow_selection();
	if (!refused)
		return;
	if (own_edit_runs()) {
		/* A name or an opacity from just before: it goes to its own layer */
		opacity_commit(TRUE);
		select_waits = TRUE;
		return;
	}
	g_idle_add(show_followed_selection, NULL);
	/* a script that has the image has a message of its own */
	if (gui_iface.is_dialog_open() || !processing_script_refuses(_("Selecting another layer")))
		tell_busy(refused);
}

/* Press and release on the list.  Never consumes the event. */
static gboolean on_list_event(GtkEventControllerLegacy *c, GdkEvent *ev, gpointer u) {
	(void)c; (void)u;
	switch (gdk_event_get_event_type(ev)) {
		case GDK_BUTTON_PRESS:
			if (gdk_button_event_get_button(ev) == GDK_BUTTON_PRIMARY)
				list_pressed = TRUE;
			break;
		case GDK_BUTTON_RELEASE:
			if (gdk_button_event_get_button(ev) == GDK_BUTTON_PRIMARY)
				list_pressed = FALSE;
			break;
		default:
			break;
	}
	return GDK_EVENT_PROPAGATE;
}

/* Property handlers */

/* The name is capped by the on-disk format (flis_layer_props_t::name).
 * GtkEntry simply stops accepting characters at max-length, which reads as
 * a stuck keyboard; say why. */
static void on_name_changed(GtkEditable *e, gpointer u) {
	(void)u;
	const gboolean full =
		strlen(gtk_editable_get_text(e)) >= FLIS_NAME_MAX;   /* bytes */
	gtk_entry_set_icon_from_icon_name(GTK_ENTRY(e), GTK_ENTRY_ICON_SECONDARY,
	                                  full ? "dialog-warning-symbolic" : NULL);
	if (full) {
		gchar *tip = g_strdup_printf(
			_("Layer and group names are limited to %d characters"),
			FLIS_NAME_MAX);
		gtk_entry_set_icon_tooltip_text(GTK_ENTRY(e), GTK_ENTRY_ICON_SECONDARY, tip);
		g_free(tip);
	}
}

/* Escape in the name entry: put the current name back (so the focus-leave
 * commit sees no change) and hand the focus back to the list. */
static gboolean on_name_key_pressed(GtkEventControllerKey *c, guint keyval,
                                    guint keycode, GdkModifierType state, gpointer u) {
	(void)c; (void)keycode; (void)state; (void)u;
	if (keyval != GDK_KEY_Escape || !g_panel) return FALSE;
	gtk_editable_set_text(GTK_EDITABLE(g_panel->name_entry),
	                      g_panel->name_shown ? g_panel->name_shown : "");
	gtk_widget_grab_focus(g_panel->list_view);
	return TRUE;
}

static void on_name_focus_leave(GtkEventControllerFocus *c, gpointer u) {
	(void)c; (void)u;
	if (g_panel && g_panel->name_entry)
		on_name_activate(GTK_ENTRY(g_panel->name_entry), NULL);
}

static void on_name_activate(GtkEntry *e, gpointer u) {
	(void)u;
	if (g_panel && g_panel->refreshing) return;
	if (g_panel->selected_item_id == 0) return;
	/* Skip no-op renames — this also runs from the focus-leave
	 * controller, which fires on every focus change. */
	const char *txt = gtk_editable_get_text(GTK_EDITABLE(e));
	const char *cur = g_panel->name_shown ? g_panel->name_shown : "";
	if (!strcmp(txt, cur))
		return;
	if (flis_name_refused(txt)) {
		gtk_editable_set_text(GTK_EDITABLE(e), cur);
		return;
	}
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = g_panel->selected_item_id;
	op->kind = (g_panel->selected_kind == FLIS_ROW_KIND_GROUP)
	             ? OP_GROUP_SET_NAME : OP_SET_NAME;
	op->str_v = g_strdup(txt);
	/* the focus can leave before the panel is refreshed: not again then */
	g_free(g_panel->name_shown);
	g_panel->name_shown = g_strdup(txt);
	dispatch_op(op,
		(g_panel->selected_kind == FLIS_ROW_KIND_GROUP) ? _("Group name") : _("Layer name"),
		FLIS_INV_LAYER_PROPS);
}

static void on_blend_changed(GtkDropDown *dd, GParamSpec *p, gpointer u) {
	(void)p; (void)u;
	if (g_panel && g_panel->refreshing) return;
	int idx = (int)gtk_drop_down_get_selected(dd);
	if (idx < 0 || idx >= N_BLENDS) return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->blend_v = blend_mode_for_index_table[idx];
	if (g_panel->selected_kind == FLIS_ROW_KIND_GROUP) {
		if (g_panel->selected_item_id == 0) { op_payload_free(op); return; }
		op->target_id = g_panel->selected_item_id;
		op->kind = OP_GROUP_SET_BLEND;
		dispatch_op(op, _("Group blend mode"), FLIS_INV_LAYER_PROPS);
		return;
	}
	op->kind = OP_SET_BLEND;
	if (!op_fill_layer_targets(op)) { op_payload_free(op); return; }
	dispatch_op(op, op->extra_ids ? _("Layer blend modes") : _("Layer blend mode"),
	            FLIS_INV_LAYER_PROPS);
}

/* Coalesced display refresh for per-motion drag ticks (opacity slider,
 * canvas layer drag).  Running the full notify_gfit_data_modified
 * pipeline (stats + histogram + CPU composite rebuild + remap) on every
 * motion event stalls the main thread on large canvases; queueing it at
 * idle priority collapses a burst of ticks into one rebuild once the
 * event queue drains, while an immediate paint keeps the GPU compose
 * path (which reads live property values per frame) fluid. */
static gint drag_refresh_pending = 0;
static gboolean drag_refresh_idle_cb(gpointer p) {
	(void)p;
	g_atomic_int_set(&drag_refresh_pending, 0);
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	return G_SOURCE_REMOVE;
}
void flis_drag_tick_refresh(void) {
	gui_iface.redraw_image(REDRAW_ALL);
	if (!g_atomic_int_compare_and_exchange(&drag_refresh_pending, 0, 1))
		return;
	g_idle_add_full(G_PRIORITY_DEFAULT_IDLE, drag_refresh_idle_cb, NULL, NULL);
}

/* Opacity edits preview live and commit by themselves.
 *
 * Slider / spin-button ticks write the property directly (plus the coalesced
 * display refresh) and never touch the worker or the undo stack.  The edit
 * is COMMITTED — the pre-edit value is restored and a single worker op
 * dispatched, so the undo snapshot records the true pre-edit state — when:
 *   - the slider is released after a drag;
 *   - the value has stopped changing for OPACITY_COMMIT_DELAY_MS (spin
 *     button, keyboard, scroll wheel); or
 *   - the selection moves to another row.
 * One gesture therefore makes one undo step, and no change is ever lost
 * for want of pressing a button.
 *
 * (Historical note: dispatching a worker op per adjustment tick tripped
 * start_in_new_thread's busy guard — "The processing thread is busy" —
 * which spammed the log and dropped the refused ops; a per-tick commit
 * also produced one undo entry per tick.  An earlier design committed only
 * from an Apply button and reverted the preview on a selection change,
 * which silently discarded edits.) */
#define OPACITY_COMMIT_DELAY_MS 400

/* Un-committed edit; id == 0 means none pending. */
static struct {
	gint     id;
	gboolean is_group;
	gfloat   start;      /* property value before the edit, for the undo snapshot; NAN: not read yet */
	gfloat   last;       /* the value that is shown */
	gboolean unseen;     /* last is not in the layer yet, which another edit was using */
} opacity_edit = { 0, FALSE, 0.0f, 0.0f, FALSE };

/* The opacity of the layer or group @id, or NULL.  The caller has the stack lock.
 * Only this thread and the operations, which have the writer lock, change it. */
static gfloat *opacity_of(gint id, gboolean is_group) {
	if (is_group) {
		flis_group_t *grp = flis_group_get_by_id(id);
		return grp ? &grp->opacity : NULL;
	}
	flis_layer_t *lay = flis_layer_get_by_id(id);
	return lay ? &lay->opacity : NULL;
}

/* A multi-selection has no live preview; this marks that the widget value
 * is waiting to be applied to every selected layer. */
static gboolean opacity_multi_pending = FALSE;
static guint    opacity_commit_source = 0;
static gboolean opacity_scale_pressed = FALSE;

static void opacity_edit_clear(void) {
	opacity_edit.id = 0;
	opacity_multi_pending = FALSE;
	if (opacity_commit_source) {
		g_source_remove(opacity_commit_source);
		opacity_commit_source = 0;
	}
}

/* Commit payload captured at commit time, so a later selection change
 * cannot disturb a commit that is waiting out a busy worker. */
struct opacity_apply {
	gint     id;
	gboolean is_group;
	gfloat   start, final;
};

static gboolean opacity_apply_cb(gpointer p) {
	struct opacity_apply *a = (struct opacity_apply *)p;
	if (processing_is_job_active() || !flis_stack_reader_trylock())
		return G_SOURCE_CONTINUE;   /* worker busy: retry, don't drop */
	/* Restore the pre-edit value so the worker-side undo snapshot
	 * records it; the worker re-applies the final value under the
	 * stack lock. */
	gfloat *opacity = opacity_of(a->id, a->is_group);
	if (opacity && !isnan(a->start))
		*opacity = a->start;
	flis_stack_reader_unlock();
	if (!opacity) goto DONE;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = a->id;
	op->kind = a->is_group ? OP_GROUP_SET_OPACITY : OP_SET_OPACITY;
	op->float_v = a->final;
	dispatch_op(op,
		a->is_group ? _("Group opacity") : _("Layer opacity"),
		FLIS_INV_LAYER_PROPS);
DONE:
	g_free(a);
	return G_SOURCE_REMOVE;
}

/* Commit whatever opacity edit is pending.  @selection_moved: called from
 * the selection-changed handler, i.e. the rows the edit was made against
 * are no longer the selected ones. */
static void opacity_commit(gboolean selection_moved) {
	const gboolean multi = opacity_multi_pending;
	if (multi) {
		opacity_edit_clear();
		/* The multi-selection targets are read from the selection itself,
		 * so once it has moved there is nothing left to apply to; nothing
		 * was previewed either, so nothing needs putting back. */
		if (selection_moved || !g_panel || g_panel->selected_kind != FLIS_SEL_MULTI)
			return;
		struct op_payload *op = g_new0(struct op_payload, 1);
		op->destroy_fn = op_payload_free;
		op->kind = OP_SET_OPACITY;
		op->float_v = opacity_edit.last;
		if (!op_fill_layer_targets(op)) { op_payload_free(op); return; }
		dispatch_op(op, _("Layer opacities"), FLIS_INV_LAYER_PROPS);
		return;
	}
	if (opacity_edit.id == 0) return;
	gfloat final_v = opacity_edit.last;
	if (flis_stack_reader_trylock()) {
		const gfloat *opacity = opacity_of(opacity_edit.id, opacity_edit.is_group);
		if (opacity && !opacity_edit.unseen)
			final_v = *opacity;
		flis_stack_reader_unlock();
		if (!opacity) { opacity_edit_clear(); return; }
	}
	if (final_v == opacity_edit.start) {
		opacity_edit_clear();
		return;
	}
	struct opacity_apply *a = g_new0(struct opacity_apply, 1);
	a->id       = opacity_edit.id;
	a->is_group = opacity_edit.is_group;
	a->start    = opacity_edit.start;
	a->final    = final_v;
	opacity_edit_clear();
	/* Immediate first attempt; falls back to polling only if the
	 * worker is busy right now. */
	if (opacity_apply_cb(a) == G_SOURCE_CONTINUE)
		g_timeout_add(100, opacity_apply_cb, a);
}

static gboolean opacity_commit_timeout_cb(gpointer u) {
	(void)u;
	/* Mid-drag with the pointer held still: not finished yet. */
	if (opacity_scale_pressed)
		return G_SOURCE_CONTINUE;
	opacity_commit_source = 0;
	opacity_commit(FALSE);
	return G_SOURCE_REMOVE;
}

static void opacity_commit_schedule(guint delay_ms) {
	if (opacity_commit_source)
		g_source_remove(opacity_commit_source);
	opacity_commit_source = g_timeout_add(delay_ms, opacity_commit_timeout_cb, NULL);
}

/* Press / release on the opacity slider.  The release is what ends a drag;
 * the short delay lets the final value-changed of the gesture land first.
 * Never consumes the event. */
static gboolean on_opacity_scale_event(GtkEventControllerLegacy *c, GdkEvent *ev, gpointer u) {
	(void)c; (void)u;
	switch (gdk_event_get_event_type(ev)) {
		case GDK_BUTTON_PRESS:
		case GDK_TOUCH_BEGIN:
			opacity_scale_pressed = TRUE;
			break;
		case GDK_BUTTON_RELEASE:
		case GDK_TOUCH_END:
		case GDK_TOUCH_CANCEL:
			opacity_scale_pressed = FALSE;
			if (opacity_edit.id != 0 || opacity_multi_pending)
				opacity_commit_schedule(50);
			break;
		default:
			break;
	}
	return GDK_EVENT_PROPAGATE;   /* observe only: the scale handles it */
}

/* Show the opacity @v and begin or continue the edit */
static void opacity_preview(gint id, gboolean is_group, gfloat v) {
	/* Shouldn't happen (a selection change commits first), but never let
	 * an edit of one item adopt another item's start value. */
	if (opacity_edit.id != 0 &&
	    (opacity_edit.id != id || opacity_edit.is_group != is_group))
		opacity_commit(TRUE);

	if (flis_stack_reader_trylock()) {
		gfloat *opacity = opacity_of(id, is_group);
		const gboolean found = opacity != NULL;
		if (found) {
			if (opacity_edit.id == 0 || isnan(opacity_edit.start))
				opacity_edit.start = *opacity;
			*opacity = v;
		}
		flis_stack_reader_unlock();
		if (!found)
			return;
		opacity_edit.unseen = FALSE;
		gui_iface.flis_display_invalidate(FLIS_INV_LAYER_PROPS, id);
		flis_drag_tick_refresh();
	} else {
		if (opacity_edit.id == 0)
			opacity_edit.start = NAN;
		opacity_edit.unseen = TRUE;
	}
	opacity_edit.id = id;
	opacity_edit.is_group = is_group;
	opacity_edit.last = v;
	opacity_commit_schedule(OPACITY_COMMIT_DELAY_MS);
}

static void on_opacity_changed(GtkAdjustment *adj, gpointer u) {
	(void)u;
	if (!g_panel || g_panel->refreshing) return;
	/* Before the layer shows the new value.  Told once while the slider is held. */
	static gboolean told = FALSE;
	const double percent = gtk_adjustment_get_value(adj);
	/* GTK calls this again after a value was put back here */
	if (percent == g_panel->opacity_shown) return;
	if (processing_is_reserved_for_python()) {
		if (!told)
			processing_script_refuses(_("Changing the opacity"));
		told = opacity_scale_pressed;
		show_opacity(g_panel->opacity_shown);
		return;
	}
	told = FALSE;
	if (flis_stack_reader_trylock()) {
		flis_stack_reader_unlock();
	} else if (!own_edit_runs()) {
		show_opacity(g_panel->opacity_shown);
		tell_busy(_("Cannot change the opacity while an operation is in progress"));
		return;
	}
	g_panel->opacity_shown = percent;
	const gfloat v = (gfloat)(percent / 100.0);
	if (g_panel->selected_kind == FLIS_SEL_MULTI) {
		/* No live preview across a multi-selection — the value is applied
		 * to every selected layer when the edit settles. */
		opacity_multi_pending = TRUE;
		opacity_edit.last = v;
		opacity_commit_schedule(OPACITY_COMMIT_DELAY_MS);
		return;
	}
	if (g_panel->selected_item_id == 0) return;
	const gboolean is_group = (g_panel->selected_kind == FLIS_ROW_KIND_GROUP);
	opacity_preview(g_panel->selected_item_id, is_group, v);
}

static void on_tint_check_toggled(GtkCheckButton *btn, gpointer u) {
	(void)u;
	if (g_panel && g_panel->refreshing) return;
	gboolean want = gtk_check_button_get_active(btn);
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	if (want) {
		op->kind = OP_SET_TINT;
		/* Apply the colour the swatch is showing — enabling with the
		 * neutral broadcast while a colour is visibly selected was a
		 * "nothing happened" surprise. */
		const GdkRGBA *rgba = (g_panel && g_panel->tint_color_btn)
			? gtk_color_dialog_button_get_rgba(
				GTK_COLOR_DIALOG_BUTTON(g_panel->tint_color_btn))
			: NULL;
		if (rgba) {
			op->r = rgba->red;
			op->g = rgba->green;
			op->b = rgba->blue;
		} else {
			op->r = op->g = op->b = 1.0;
		}
	} else {
		op->kind = OP_CLEAR_TINT;
	}
	if (!op_fill_layer_targets(op)) { op_payload_free(op); return; }
	dispatch_op(op, _("Layer tint"), FLIS_INV_LAYER_PIXELS);
}

static void on_tint_color_chosen(GtkColorDialogButton *btn, GParamSpec *p, gpointer u) {
	(void)p; (void)u;
	if (g_panel && g_panel->refreshing) return;
	const GdkRGBA *rgba = gtk_color_dialog_button_get_rgba(btn);
	if (!rgba) return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->kind = OP_SET_TINT;
	op->r = rgba->red; op->g = rgba->green; op->b = rgba->blue;
	if (!op_fill_layer_targets(op)) { op_payload_free(op); return; }
	dispatch_op(op, _("Layer tint color"), FLIS_INV_LAYER_PIXELS);
}

/* Toolbar handlers — these are stubs that print a TODO until the
 * matching flis_* commands ship in §4.3.  The structural wiring is in
 * place; only the body of each handler awaits its command. */
/* Builds the same flis_addlayer_args + generic_layer_args struct the
 * flis_addlayer command builds, then submits to generic_layer_worker
 * — guaranteed parity with the command path.  Takes ownership of @path. */
static void flis_add_layer_from_path(gchar *path) {
	if (!path) return;
	if (refused_by_dialog()) {
		g_free(path);
		return;
	}

	struct flis_addlayer_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_addlayer_args_free;
	payload->filename   = path;     /* takes ownership */
	payload->name       = NULL;     /* hook derives from basename */

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_addlayer_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Add layer"));
	args->invalidate_flags   = FLIS_INV_ALL;
	args->invalidate_item_id = 0;
	if (start_in_new_thread(generic_layer_worker, args)) {
		/* The hook makes the new layer active; the panel refresh that
		 * follows selects it (natural UX for a just-added layer). */
		pending_select_new_layer = TRUE;
	} else {
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
	}
}

static void on_add_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	/* A plain FITS is no longer turned away: flis_addlayer_hook promotes it
	 * on the way in, so the user gets the two layers they asked for instead
	 * of an instruction to go and run a command first. */
	if (!com.uniq || !gfit) {
		siril_log_message(_("FLIS: Add Layer needs an image to add to\n"));
		return;
	}
	if (refused_by_dialog())
		return;
	/* Siril's own browser, not GtkFileDialog: picking a layer is picking an
	 * image, and the autostretched preview is how you tell one calibrated
	 * stack from another when the filenames do not. Same chooser the Open
	 * Image path uses (open_dialog.c). */
	SirilFileBrowser *fb = siril_file_browser_new(
			g_panel ? GTK_WINDOW(g_panel->window) : NULL,
			_("Add layer from FITS file"));
	siril_file_browser_add_filter_pattern(fb,
			_("FITS Files (*.fit, *.fits, *.fts, *.fit.fz, *.fits.fz, *.fts.fz)"),
			FITS_EXTENSIONS, TRUE);
	if (com.wd && *com.wd)
		siril_file_browser_set_initial_folder(fb, com.wd);
	if (siril_file_browser_run(fb) == GTK_RESPONSE_ACCEPT)
		flis_add_layer_from_path(siril_file_browser_get_path(fb));
}
/* Confirmation dialog callback for Remove Layer.  Remove is destructive
 * and not undoable on this branch (the §1.4 undo plumbing for layer
 * removal was deemed too costly given typical FLIS sizes), so a
 * GtkAlertDialog warns before dispatching. */
static void on_remove_confirm_resp(GObject *src, GAsyncResult *res, gpointer ud) {
	GtkAlertDialog *ad = GTK_ALERT_DIALOG(src);
	gint chosen = gtk_alert_dialog_choose_finish(ad, res, NULL);
	const gint id = GPOINTER_TO_INT(ud);
	/* Button 0 = Remove, 1 = Cancel.  Esc / close → -1. */
	if (chosen != 0 || refused_by_dialog()) return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = id;
	op->kind = OP_LAYER_REMOVE;
	dispatch_op(op, _("Remove layer"), FLIS_INV_ALL);
}

static void on_remove_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	struct panel_sel s;
	if (refused_by_dialog() || !panel_selection(&s)) return;
	if (s.kind != FLIS_ROW_KIND_LAYER) {
		panel_sel_clear(&s);
		/* A group header is selected: Remove means "delete this group",
		 * which has its own keep-or-delete-the-members question. */
		if (s.kind == FLIS_ROW_KIND_GROUP)
			on_ctx_delete_group(NULL, NULL, NULL);
		return;
	}
	GtkAlertDialog *ad = gtk_alert_dialog_new(
		_("Remove layer '%s'?"),
		s.name ? s.name : _("(unnamed)"));
	panel_sel_clear(&s);
	gtk_alert_dialog_set_detail(ad,
		_("This action cannot be undone.  The layer's pixel data and "
		  "mask will be discarded."));
	const char *buttons[] = { _("Remove"), _("Cancel"), NULL };
	gtk_alert_dialog_set_buttons(ad, buttons);
	gtk_alert_dialog_set_default_button(ad, 1);   /* Cancel is default */
	gtk_alert_dialog_set_cancel_button(ad, 1);
	gtk_alert_dialog_choose(ad,
		g_panel ? GTK_WINDOW(g_panel->window) : NULL,
		NULL, on_remove_confirm_resp, GINT_TO_POINTER(s.item_id));
	g_object_unref(ad);
}
static void duplicate_selected(gboolean linked) {
	struct panel_sel s;
	if (refused_by_dialog() || !panel_selection(&s)) return;
	panel_sel_clear(&s);
	const gboolean is_layer = s.kind == FLIS_ROW_KIND_LAYER;
	/* No layer, but a loaded plain image: the row on screen is that image,
	 * and target_id 0 tells the hook to promote it and duplicate the result. */
	if (!is_layer && !(com.uniq && gfit && !is_current_image_flis()))
		return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = is_layer ? s.item_id : 0;
	op->kind = OP_LAYER_DUPLICATE;
	op->bool_v = linked;
	/* Select the copy (the hook activates it) on the follow-up refresh. */
	if (dispatch_op(op, _("Duplicate layer"), FLIS_INV_ALL))
		pending_select_new_layer = TRUE;
}
static void on_duplicate_clicked(GtkButton *b, gpointer u) {
	duplicate_selected(FALSE);
}
static void on_ctx_duplicate(GSimpleAction *a, GVariant *v, gpointer u) {
	duplicate_selected(FALSE);
}
static void on_ctx_duplicate_linked(GSimpleAction *a, GVariant *v, gpointer u) {
	duplicate_selected(TRUE);
}
static void on_ctx_unlink(GSimpleAction *a, GVariant *v, gpointer u) {
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	panel_sel_clear(&s);
	if (s.kind != FLIS_ROW_KIND_LAYER)
		return;
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id = s.item_id;
	op->kind = OP_LAYER_UNLINK;
	dispatch_op(op, _("Separate from source"), FLIS_INV_STACK);
}
static void on_group_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!is_current_image_flis()) return;
	/* No name prompt — the hook picks "Group N" with the smallest N
	 * not in use.  Users rename via the (future) group properties UI
	 * or by editing inline once group rows are made editable. */
	struct flis_addgroup_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_addgroup_args_free;
	payload->name       = NULL;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_addgroup_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Create group"));
	args->invalidate_flags   = FLIS_INV_STACK;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}
static void on_drag_toggled(GtkToggleButton *b, gpointer u) {
	(void)u;
	const gboolean want = gtk_toggle_button_get_active(b);
	if (want) {
		mouse_status = MOUSE_ACTION_FLIS_DRAG_LAYER;
		siril_log_message(_("FLIS: Canvas drag mode on — click and drag on the "
		                    "image to reposition the active layer\n"));
	} else {
		/* Defensive: if a drag was in flight when the user toggled off,
		 * end it cleanly without committing.  The current in-progress
		 * position stays — the user can toggle on again to continue or
		 * commit via flis_setposition. */
		gui.flis_layer_dragging = FALSE;
		/* Return to the default rectangular-select mouse mode, not to
		 * MOUSE_ACTION_NONE — leaving it at NONE leaves the user with
		 * no usable mouse action until they pick something else from
		 * the mouse-actions menu. */
		init_mouse();
		siril_log_message(_("FLIS: Canvas drag mode off\n"));
	}
}
/* Single-layer up/down — go through the slice-4 reorder hook with the
 * immediate visual neighbour as target.  The buttons change the order, never
 * the group: a member stays among the members, and any other layer goes past a
 * whole group. */
static void move_relative(gint layer_id, gboolean direction_up) {
	if (!stack_trylock_or_tell()) return;
	const flis_layer_t *lay = flis_layer_get_by_id(layer_id);
	if (!lay) {
		flis_stack_reader_unlock();
		return;
	}
	flis_layer_t *neighbour = NULL;
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		flis_layer_t *cand = (flis_layer_t *)l->data;
		if (!cand || cand == lay) continue;
		if (direction_up) {
			if (cand->layer_order <= lay->layer_order) continue;
			/* lowest-order layer that's still above us */
			if (!neighbour || cand->layer_order < neighbour->layer_order)
				neighbour = cand;
		} else {
			if (cand->layer_order >= lay->layer_order) continue;
			/* highest-order layer that's still below us */
			if (!neighbour || cand->layer_order > neighbour->layer_order)
				neighbour = cand;
		}
	}
	if (!neighbour) {  /* already at the top/bottom of the visual list */
		flis_stack_reader_unlock();
		return;
	}
	if (neighbour->group_id != lay->group_id) {
		if (lay->group_id) {
			siril_log_message(_("Layer '%s' is already at the %s of its group\n"),
			                  lay->layer_name ? lay->layer_name : "?",
			                  direction_up ? _("top") : _("bottom"));
			flis_stack_reader_unlock();
			return;
		}
		/* the far end of the group; other layers may be between its members */
		for (GSList *l = com.uniq->layers; l; l = l->next) {
			flis_layer_t *cand = (flis_layer_t *)l->data;
			if (cand && cand != lay && cand->group_id == neighbour->group_id &&
			    (direction_up ? cand->layer_order > neighbour->layer_order
			                  : cand->layer_order < neighbour->layer_order))
				neighbour = cand;
		}
	}
	const gint neighbour_id = neighbour->item_id;
	const gboolean in_group = lay->group_id != 0;
	flis_stack_reader_unlock();

	struct flis_reorder_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn  = flis_reorder_args_free;
	payload->target_id   = neighbour_id;
	payload->place_above = direction_up;
	payload->force_ungroup = !in_group;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_reorder_hook;
	args->user               = payload;
	args->description        = g_strdup(direction_up ? _("Move layer up")
	                                                  : _("Move layer down"));
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = layer_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

/* Dispatch a "move group as a whole" op via flis_group_reorder_hook. */
static void move_group_relative(gint group_id, gboolean direction_up) {
	struct flis_group_reorder_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn   = flis_group_reorder_args_free;
	payload->direction_up = direction_up;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_group_reorder_hook;
	args->user               = payload;
	args->description        = g_strdup(direction_up ? _("Move group up")
	                                                  : _("Move group down"));
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = group_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

static void move_selected(gboolean direction_up) {
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	panel_sel_clear(&s);
	if (s.kind == FLIS_ROW_KIND_LAYER)
		move_relative(s.item_id, direction_up);
	else if (s.kind == FLIS_ROW_KIND_GROUP)
		move_group_relative(s.item_id, direction_up);
}

static void on_move_up_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	move_selected(TRUE);
}
static void on_move_down_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	move_selected(FALSE);
}
/* Mask sub-frame handlers (slice 2).
 *
 * status_btn click  → toggles lmask_active on the selected layer
 * toggle_btn click  → if layer has a mask: removes it via flis_clearmask_hook
 *                     if layer has no mask: opens FITS chooser → flis_setmask_hook
 * move_btn click    → stub (needs a layer chooser; deferred)
 *
 * Both worker dispatches mirror the flis_setmask / flis_clearmask
 * commands' args so panel and CLI paths produce identical state. */

static void dispatch_clearmask(gint layer_id) {
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_clearmask_hook;
	args->description        = g_strdup(_("Remove layer mask"));
	args->updates_lmask      = TRUE;
	args->invalidate_flags   = FLIS_INV_LAYER_PIXELS;
	args->invalidate_item_id = layer_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

/* Takes ownership of @path. */
static void flis_set_mask_from_path(gint target_id, gchar *path) {
	if (!path) return;

	struct flis_setmask_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_setmask_args_free;
	payload->filename   = path;     /* takes ownership */
	payload->bitpix     = com.pref.default_mask_bitpix > 0
	                       ? com.pref.default_mask_bitpix : 8;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_setmask_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Set layer mask"));
	args->updates_lmask      = TRUE;
	args->invalidate_flags   = FLIS_INV_LAYER_PIXELS;
	args->invalidate_item_id = target_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

static void on_mask_status_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	panel_sel_clear(&s);
	if (s.kind != FLIS_ROW_KIND_LAYER || !s.has_lmask) return;
	/* Dispatch through the worker like every other mutation: undo
	 * (lmask_active is part of the props snapshot), the stack writer
	 * lock, and invalidation all come from the shared path. */
	struct op_payload *op = g_new0(struct op_payload, 1);
	op->destroy_fn = op_payload_free;
	op->target_id  = s.item_id;
	op->kind       = OP_SET_LMASK_ACTIVE;
	op->bool_v     = !s.lmask_active;
	dispatch_op(op, _("Layer mask active"), FLIS_INV_LAYER_PIXELS);
}

static void on_mask_toggle_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	panel_sel_clear(&s);
	if (s.kind != FLIS_ROW_KIND_LAYER) return;
	if (s.has_lmask) {
		dispatch_clearmask(s.item_id);
		return;
	}
	/* A mask is an image too, and picking the wrong one is easy without the
	 * preview — see the Add Layer button above. */
	SirilFileBrowser *fb = siril_file_browser_new(
			g_panel ? GTK_WINDOW(g_panel->window) : NULL,
			_("Add layer mask from FITS file"));
	siril_file_browser_add_filter_pattern(fb,
			_("FITS Files (*.fit, *.fits, *.fts, *.fit.fz, *.fits.fz, *.fts.fz)"),
			FITS_EXTENSIONS, TRUE);
	if (com.wd && *com.wd)
		siril_file_browser_set_initial_folder(fb, com.wd);
	if (siril_file_browser_run(fb) == GTK_RESPONSE_ACCEPT)
		flis_set_mask_from_path(s.item_id, siril_file_browser_get_path(fb));
}

/* Mask Move dialog — same shape as Move-to-group: small modal with a
 * dropdown of layers OTHER than the source, plus OK/Cancel.  Dispatches
 * flis_movemask_hook on confirm.  flis_layer_move_lmask handles the
 * size-mismatch check itself. */
struct move_mask_ctx {
	GtkWidget *dialog;
	GtkWidget *dropdown;
	gint       from_id;
	GArray    *to_ids;       /* parallel to dropdown items: each is a layer item_id */
};

static void on_move_mask_ok(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct move_mask_ctx *ctx = ud;
	guint idx = gtk_drop_down_get_selected(GTK_DROP_DOWN(ctx->dropdown));
	if (idx >= ctx->to_ids->len) {
		gtk_window_destroy(GTK_WINDOW(ctx->dialog));
		g_array_unref(ctx->to_ids);
		g_free(ctx);
		return;
	}
	gint to_id = g_array_index(ctx->to_ids, gint, idx);

	struct flis_movemask_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn  = flis_movemask_args_free;
	payload->to_layer_id = to_id;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_movemask_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Move layer mask"));
	args->updates_lmask      = TRUE;
	args->invalidate_flags   = FLIS_INV_LAYER_PIXELS;
	args->invalidate_item_id = ctx->from_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */

	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->to_ids);
	g_free(ctx);
}

static void on_move_mask_cancel(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct move_mask_ctx *ctx = ud;
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->to_ids);
	g_free(ctx);
}

/* The names and ids of @layers without the layer @except, for a list to choose
 * from.  The caller has the stack lock and frees both. */
static void copy_names_and_ids(GSList *layers, gint except, GStrv *names, GArray **ids) {
	GPtrArray *strings = g_ptr_array_new();
	*ids = g_array_new(FALSE, FALSE, sizeof(gint));
	for (GSList *l = layers; l; l = l->next) {
		const flis_layer_t *lay = (const flis_layer_t *)l->data;
		if (!lay || lay->item_id == except) continue;
		g_ptr_array_add(strings, g_strdup(lay->layer_name ? lay->layer_name : _("(unnamed)")));
		g_array_append_val(*ids, lay->item_id);
	}
	g_ptr_array_add(strings, NULL);
	*names = (GStrv)g_ptr_array_free(strings, FALSE);
}

static void on_mask_move_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!stack_trylock_or_tell()) return;
	struct panel_sel s;
	panel_selection_read(&s);
	/* Size mismatch can be enforced at dispatch time but show all
	 * candidates so the user knows which to fix sizes for. */
	GStrv names = NULL;
	GArray *to_ids = NULL;
	copy_names_and_ids(com.uniq ? com.uniq->layers : NULL, s.item_id, &names, &to_ids);
	flis_stack_reader_unlock();
	if (s.kind != FLIS_ROW_KIND_LAYER || !s.has_lmask) {
		if (s.kind == FLIS_ROW_KIND_LAYER)
			siril_log_message(_("FLIS: Move mask — selected layer has no mask\n"));
		g_strfreev(names);
		g_array_unref(to_ids);
		panel_sel_clear(&s);
		return;
	}

	GtkWidget *dialog = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(dialog), _("Move layer mask"));
	gtk_window_set_modal(GTK_WINDOW(dialog), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(dialog),
	                              g_panel ? GTK_WINDOW(g_panel->window) : NULL);
	gtk_window_set_default_size(GTK_WINDOW(dialog), 320, 120);

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (box, 12);
	gtk_widget_set_margin_end   (box, 12);
	gtk_widget_set_margin_top   (box, 12);
	gtk_widget_set_margin_bottom(box, 12);
	gtk_window_set_child(GTK_WINDOW(dialog), box);

	gchar *prompt = g_strdup_printf(_("Move mask of '%s' to:"),
		s.name ? s.name : "");
	panel_sel_clear(&s);
	GtkWidget *label = gtk_label_new(prompt);
	g_free(prompt);
	gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
	gtk_box_append(GTK_BOX(box), label);

	GtkStringList *items = gtk_string_list_new((const char * const *)names);
	g_strfreev(names);
	if (to_ids->len == 0) {
		GtkWidget *no_targets = gtk_label_new(_("(no other layers available)"));
		gtk_widget_add_css_class(no_targets, "dim-label");
		gtk_box_append(GTK_BOX(box), no_targets);
		g_array_unref(to_ids);
		g_object_unref(items);
		GtkWidget *close_btn = gtk_button_new_with_label(_("Close"));
		gtk_widget_set_halign(close_btn, GTK_ALIGN_END);
		g_signal_connect_swapped(close_btn, "clicked",
		                          G_CALLBACK(gtk_window_destroy), dialog);
		gtk_box_append(GTK_BOX(box), close_btn);
		gtk_window_present(GTK_WINDOW(dialog));
		return;
	}

	GtkWidget *dd = gtk_drop_down_new(G_LIST_MODEL(items), NULL);
	gtk_box_append(GTK_BOX(box), dd);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *ok     = gtk_button_new_with_label(_("Move"));
	gtk_widget_add_css_class(ok, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), cancel);
	gtk_box_append(GTK_BOX(bbox), ok);
	gtk_box_append(GTK_BOX(box), bbox);

	struct move_mask_ctx *ctx = g_new0(struct move_mask_ctx, 1);
	ctx->dialog   = dialog;
	ctx->dropdown = dd;
	ctx->from_id  = s.item_id;
	ctx->to_ids   = to_ids;
	g_signal_connect(ok,     "clicked", G_CALLBACK(on_move_mask_ok),     ctx);
	g_signal_connect(cancel, "clicked", G_CALLBACK(on_move_mask_cancel), ctx);
	gtk_window_present(GTK_WINDOW(dialog));
}
static void on_mask_view_radio_toggled(GtkCheckButton *btn, gpointer u) {
	/* GINT_TO_POINTER(0) → Processing radio (view = 0)
	 * GINT_TO_POINTER(1) → Layer radio      (view = 1)
	 * Both radios in the same group emit "toggled" — handle the on
	 * transition only so we don't fire twice per click. */
	if (!siril_toggle_get_active(GTK_WIDGET(btn))) return;
	if (!is_current_image_flis() || !com.uniq) return;

	gint view = GPOINTER_TO_INT(u);
	if (com.uniq->flis_mask_view == view) return;
	com.uniq->flis_mask_view = view;

	/* Redraw both the mask tab and (if tint overlays are enabled) the
	 * image vports so the swap is immediately visible. */
	gui_iface.redraw_mask_idle(TRUE); // mask view swapped: tints are stale
	if (com.pref.gui.mask_tints_vports)
		gui_iface.redraw_image(REDRAW_ALL);
}

/* Context menu action handlers ---------------------------------- */

static int op_merge_down_hook(struct generic_layer_args *args) {
	flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
	if (!lay) return 1;
	int rv = flis_merge_down_layer(lay);
	if (!rv) undo_changed_without(args->description);
	return rv;
}

static int op_merge_group_hook(struct generic_layer_args *args) {
	int rv = flis_merge_group(flis_group_get_by_id(args->invalidate_item_id));
	if (!rv) undo_changed_without(args->description);
	return rv;
}

/* What the question before a merge adds when the picture cannot be kept. */
static const char *merge_warning(gboolean changes) {
	return changes ? _("\n\nThe picture can change: the layers are partly transparent or "
	                   "blended with what is below them, and the merged layer cannot keep that. "
	                   "Flattening the image does not change the picture.") : "";
}

/* TRUE, with a message, if an operation is running or a script has the image */
static gboolean merge_refused_as_busy(const char *what) {
	if (refused_by_dialog() || processing_script_refuses(what))
		return TRUE;
	if (!processing_is_job_active() && !processing_is_reserved_for_replay())
		return FALSE;
	PRINT_ANOTHER_THREAD_RUNNING;
	return TRUE;
}

/* The question before a merge.  What it says about the layers has to be true still
 * when it is answered: an operation meanwhile refuses the merge, even if it has ended. */
static gboolean merge_confirmed(const char *what, gchar *title, gchar *msg, gchar *button) {
	const gint uses = processing_use_count();
	if (!siril_confirm_dialog(title, msg, button) || merge_refused_as_busy(what))
		return FALSE;
	if (uses == processing_use_count())
		return TRUE;
	siril_log_warning(_("%s: another operation has used the image in the meantime, try again\n"), what);
	return FALSE;
}

static void on_ctx_merge_down(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	if (merge_refused_as_busy(_("Merging layers")))
		return;
	if (!stack_trylock_or_tell())
		return;
	struct panel_sel s;
	panel_selection_read(&s);
	/* only compared with those in the image if they are gone when they are used */
	flis_layer_t *lay = current_selected_layer();
	flis_group_t *grp = current_selected_group();
	flis_stack_reader_unlock();
	if (grp) {
		if (s.n_members < 2) {
			panel_sel_clear(&s);
			siril_log_message(
			    _("FLIS: Merge Down on group — group has fewer than 2 "
			      "members; nothing to merge\n"));
			return;
		}
		gchar *msg = g_strdup_printf(_(
		    "Merge all %u layers in group '%s' into the bottom-most "
		    "member and remove the group?\n\n"
		    "Undo for the merged layers is purged.%s"),
		    s.n_members, s.name ? s.name : "?",
		    merge_warning(flis_group_merge_changes_picture(grp)));
		panel_sel_clear(&s);
		gboolean ok = merge_confirmed(_("Merging layers"), _("Merge Group"), msg, _("Merge"));
		g_free(msg);
		if (!ok) return;
		struct generic_layer_args *args = calloc(1, sizeof(*args));
		args->layer = NULL;
		args->layer_hook = op_merge_group_hook;
		args->description = g_strdup(_("Merge group"));
		args->invalidate_flags   = FLIS_INV_ALL;
		args->invalidate_item_id = s.item_id;
		if (start_in_new_thread(generic_layer_worker, args)) {
			/* The group row is about to disappear; select the merge
			 * RESULT (left active by the hook) instead. */
			pending_select_new_layer = TRUE;
		} else {
			free_generic_layer_args(args);   /* busy refusal: nothing ran */
		}
		return;
	}

	panel_sel_clear(&s);
	if (!lay) {
		siril_log_message(_("FLIS: Merge Down — no layer or group selected\n"));
		return;
	}
	gchar *msg = g_strconcat(_("Merge the active layer into the one beneath it?\n\n"
	                           "Undo for both layers is purged after the merge."),
	                         merge_warning(flis_merge_changes_picture(lay)), NULL);
	const gboolean ok = merge_confirmed(_("Merging layers"), _("Merge Down"), msg, _("Merge"));
	g_free(msg);
	if (!ok) return;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer = NULL;
	args->layer_hook = op_merge_down_hook;
	args->description = g_strdup(_("Merge Down"));
	args->invalidate_flags   = FLIS_INV_ALL;
	args->invalidate_item_id = s.item_id;
	if (start_in_new_thread(generic_layer_worker, args)) {
		/* The merged-away row disappears; select the surviving layer
		 * (left active by the hook). */
		pending_select_new_layer = TRUE;
	} else {
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
	}
}

/* ---- Delete group dialog ---------------------------------------------
 *
 * Two-action choice: "Just remove group" (members become ungrouped,
 * layer pixel data preserved) vs "Delete group and members" (both
 * the group AND its member layers are destroyed).  Neither path is
 * undoable — group ops don't have an undo flavour yet. */

struct delete_group_ctx {
	GtkWidget *dialog;
	gint       group_id;
};

static int op_group_remove_hook(struct generic_layer_args *args) {
	flis_group_t *grp = flis_group_get_by_id(args->invalidate_item_id);
	int rv = grp ? flis_group_remove(grp) : 1;
	if (!rv) undo_changed_without(args->description);
	return rv;
}

static int op_group_delete_with_layers_hook(struct generic_layer_args *args) {
	flis_group_t *grp = flis_group_get_by_id(args->invalidate_item_id);
	int rv = grp ? flis_group_delete_with_layers(grp) : 1;
	if (!rv) undo_changed_without(args->description);
	return rv;
}

static void delete_group_dispatch(gint group_id,
                                  gboolean delete_members) {
	if (delete_members && refused_by_dialog())
		return;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer              = NULL;
	args->layer_hook         = delete_members
	                           ? op_group_delete_with_layers_hook
	                           : op_group_remove_hook;
	args->user               = NULL;
	args->description        = g_strdup(delete_members
	                                    ? _("Delete group and members")
	                                    : _("Delete group (ungroup members)"));
	args->invalidate_flags   = FLIS_INV_ALL;
	args->invalidate_item_id = group_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

static void on_delete_group_just_remove(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct delete_group_ctx *ctx = ud;
	delete_group_dispatch(ctx->group_id, FALSE);
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_free(ctx);
}

static void on_delete_group_with_members(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct delete_group_ctx *ctx = ud;
	if (!stack_trylock_or_tell()) return;  /* keep the chooser dialog open */
	flis_group_t *grp = flis_group_get_by_id(ctx->group_id);
	GSList *members = grp ? flis_group_get_layers(grp) : NULL;
	flis_stack_reader_unlock();   /* only the number is used */
	guint n_members = g_slist_length(members);
	g_slist_free(members);
	if (n_members > 0) {
		gchar *msg = g_strdup_printf(_(
		    "Permanently delete the group and all %u member layers?\n\n"
		    "Undo is not available for this operation."), n_members);
		gboolean ok = siril_confirm_dialog(_("Delete group and members"),
		                                    msg, _("Delete"));
		g_free(msg);
		if (!ok) return;  /* keep the chooser dialog open */
	}
	delete_group_dispatch(ctx->group_id, TRUE);
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_free(ctx);
}

static void on_delete_group_cancel(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct delete_group_ctx *ctx = ud;
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_free(ctx);
}

static void on_ctx_delete_group(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	if (s.kind != FLIS_ROW_KIND_GROUP) {
		panel_sel_clear(&s);
		siril_log_message(_("FLIS: Delete group — no group selected "
		                    "(select a group header row first)\n"));
		return;
	}

	struct delete_group_ctx *ctx = g_new0(struct delete_group_ctx, 1);
	ctx->group_id = s.item_id;
	ctx->dialog   = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(ctx->dialog), _("Delete group"));
	gtk_window_set_modal(GTK_WINDOW(ctx->dialog), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(ctx->dialog),
	                             GTK_WINDOW(g_panel->window));
	gtk_window_set_default_size(GTK_WINDOW(ctx->dialog), 380, -1);

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (vbox, 12);
	gtk_widget_set_margin_end   (vbox, 12);
	gtk_widget_set_margin_top   (vbox, 12);
	gtk_widget_set_margin_bottom(vbox, 12);
	gtk_window_set_child(GTK_WINDOW(ctx->dialog), vbox);

	gchar *prompt = g_strdup_printf(
	    _("How should group '%s' be deleted?"),
	    s.name ? s.name : "?");
	panel_sel_clear(&s);
	GtkWidget *label = gtk_label_new(prompt);
	gtk_label_set_wrap(GTK_LABEL(label), TRUE);
	gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
	gtk_box_append(GTK_BOX(vbox), label);
	g_free(prompt);

	GtkWidget *hint = gtk_label_new(_(
	    "• Just remove group — member layers are kept and become "
	    "ungrouped.\n"
	    "• Delete group and members — group AND every member layer "
	    "are permanently removed.\n\n"
	    "Neither action is undoable."));
	gtk_label_set_wrap(GTK_LABEL(hint), TRUE);
	gtk_label_set_xalign(GTK_LABEL(hint), 0.0f);
	gtk_widget_add_css_class(hint, "dim-label");
	gtk_box_append(GTK_BOX(vbox), hint);

	GtkWidget *btn_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(btn_row, GTK_ALIGN_END);
	GtkWidget *cancel_btn = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *remove_btn = gtk_button_new_with_label(_("Just remove group"));
	GtkWidget *delete_btn = gtk_button_new_with_label(_("Delete group and members"));
	gtk_widget_add_css_class(delete_btn, "destructive-action");
	gtk_box_append(GTK_BOX(btn_row), cancel_btn);
	gtk_box_append(GTK_BOX(btn_row), remove_btn);
	gtk_box_append(GTK_BOX(btn_row), delete_btn);
	gtk_box_append(GTK_BOX(vbox), btn_row);

	g_signal_connect(cancel_btn, "clicked",
	                 G_CALLBACK(on_delete_group_cancel), ctx);
	g_signal_connect(remove_btn, "clicked",
	                 G_CALLBACK(on_delete_group_just_remove), ctx);
	g_signal_connect(delete_btn, "clicked",
	                 G_CALLBACK(on_delete_group_with_members), ctx);

	gtk_window_present(GTK_WINDOW(ctx->dialog));
}

static void on_ctx_flatten(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	if (!is_current_image_flis()) {
		siril_log_message(_("FLIS: Flatten — current image is not a FLIS\n"));
		return;
	}
	if (merge_refused_as_busy(_("Flatten Image")))
		return;
	/* As destructive as Merge Down / Remove layer, which both confirm. */
	if (!merge_confirmed(_("Flatten Image"),
	        _("Flatten Image"),
	        _("Flatten all visible layers into a single layer?\n\n"
	          "All other layers, masks and groups are removed, and the "
	          "undo history is purged."),
	        _("Flatten"))) {
		return;
	}
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer = NULL;
	args->layer_hook = flis_flatten_hook;
	args->description = g_strdup(_("Flatten Image"));
	args->invalidate_flags = FLIS_INV_ALL;
	if (start_in_new_thread(generic_layer_worker, args)) {
		/* The flatten leaves its RESULT layer active; select its row on
		 * the follow-up refresh (the previously selected rows are gone). */
		pending_select_new_layer = TRUE;
	} else {
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
	}
}

/* Move-to-group dialog — a tiny modal window with a dropdown of
 * existing groups (plus "(none — remove from group)") and OK/Cancel.
 * On OK we dispatch flis_setgroup_hook with the chosen group_id.
 * With several layer rows selected (multi-selection) all of them are
 * moved in ONE worker op. */
struct move_to_group_ctx {
	GtkWidget *dialog;
	GtkWidget *dropdown;
	GArray    *layer_ids;  /* item_ids of the layers to move (≥ 1) */
	GArray    *group_ids;  /* parallel to dropdown items: [0] = 0 (none), [n] = item_id */
};

static void on_move_to_group_ok(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct move_to_group_ctx *ctx = ud;
	guint idx = gtk_drop_down_get_selected(GTK_DROP_DOWN(ctx->dropdown));
	gint chosen_id = 0;
	if (idx < ctx->group_ids->len)
		chosen_id = g_array_index(ctx->group_ids, gint, idx);

	struct flis_setgroup_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_setgroup_args_free;
	payload->group_id   = chosen_id;
	/* First layer rides in invalidate_item_id (the hook's primary
	 * target); the rest travel in the payload so the whole selection
	 * moves in one worker op (a dispatch per layer would trip the
	 * busy guard). */
	if (ctx->layer_ids->len > 1) {
		payload->extra_ids = g_array_sized_new(FALSE, FALSE, sizeof(gint),
		                                       ctx->layer_ids->len - 1);
		for (guint i = 1; i < ctx->layer_ids->len; i++) {
			gint id = g_array_index(ctx->layer_ids, gint, i);
			g_array_append_val(payload->extra_ids, id);
		}
	}
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_setgroup_hook;
	args->user               = payload;
	args->description        = g_strdup(ctx->layer_ids->len > 1
	                                    ? _("Move layers to group")
	                                    : _("Move layer to group"));
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = g_array_index(ctx->layer_ids, gint, 0);
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */

	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->group_ids);
	g_array_unref(ctx->layer_ids);
	g_free(ctx);
}

static void on_move_to_group_cancel(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct move_to_group_ctx *ctx = ud;
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->group_ids);
	g_array_unref(ctx->layer_ids);
	g_free(ctx);
}

static void on_ctx_move_to_group(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	/* Single selection OR multi-selection of layer rows — every selected
	 * layer moves together.  Group rows in a mixed selection are ignored. */
	GArray *layer_ids = panel_selected_layer_ids();
	if (layer_ids->len == 0) {
		siril_log_message(_("FLIS: Move to group — no layer selected\n"));
		g_array_unref(layer_ids);
		return;
	}
	if (!stack_trylock_or_tell()) {
		g_array_unref(layer_ids);
		return;
	}
	const flis_layer_t *lay = flis_layer_get_by_id(g_array_index(layer_ids, gint, 0));
	if (!lay) {
		flis_stack_reader_unlock();
		g_array_unref(layer_ids);
		return;
	}
	gchar *layer_name = g_strdup(lay->layer_name ? lay->layer_name : "");
	const gint layer_group = lay->group_id;
	GPtrArray *group_names = g_ptr_array_new_with_free_func(g_free);
	GArray *group_ids = g_array_new(FALSE, FALSE, sizeof(gint));
	gint zero = 0;
	g_array_append_val(group_ids, zero);
	for (GSList *g = com.uniq ? com.uniq->groups : NULL; g; g = g->next) {
		const flis_group_t *grp = (const flis_group_t *)g->data;
		if (!grp) continue;
		g_ptr_array_add(group_names, g_strdup(grp->name ? grp->name : _("(unnamed)")));
		g_array_append_val(group_ids, grp->item_id);
	}
	flis_stack_reader_unlock();

	GtkWidget *dialog = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(dialog), layer_ids->len > 1
	                     ? _("Move layers to group") : _("Move layer to group"));
	gtk_window_set_modal(GTK_WINDOW(dialog), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(dialog),
	                              g_panel ? GTK_WINDOW(g_panel->window) : NULL);
	gtk_window_set_default_size(GTK_WINDOW(dialog), 320, 120);

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (box, 12);
	gtk_widget_set_margin_end   (box, 12);
	gtk_widget_set_margin_top   (box, 12);
	gtk_widget_set_margin_bottom(box, 12);
	gtk_window_set_child(GTK_WINDOW(dialog), box);

	gchar *prompt = layer_ids->len > 1
		? g_strdup_printf(_("Move %u layers to:"), layer_ids->len)
		: g_strdup_printf(_("Move layer '%s' to:"),
			layer_name);
	g_free(layer_name);
	GtkWidget *label = gtk_label_new(prompt);
	g_free(prompt);
	gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
	gtk_box_append(GTK_BOX(box), label);

	GtkStringList *items = gtk_string_list_new(NULL);
	gtk_string_list_append(items, _("(none — remove from group)"));
	for (guint i = 0; i < group_names->len; i++)
		gtk_string_list_append(items, g_ptr_array_index(group_names, i));
	g_ptr_array_unref(group_names);
	GtkWidget *dd = gtk_drop_down_new(G_LIST_MODEL(items), NULL);
	/* Pre-select the layer's current group if any. */
	for (guint i = 0; i < group_ids->len; i++) {
		if (g_array_index(group_ids, gint, i) == layer_group) {
			gtk_drop_down_set_selected(GTK_DROP_DOWN(dd), i);
			break;
		}
	}
	gtk_box_append(GTK_BOX(box), dd);

	GtkWidget *bbox = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(bbox, GTK_ALIGN_END);
	GtkWidget *cancel = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *ok     = gtk_button_new_with_label(_("OK"));
	gtk_widget_add_css_class(ok, "suggested-action");
	gtk_box_append(GTK_BOX(bbox), cancel);
	gtk_box_append(GTK_BOX(bbox), ok);
	gtk_box_append(GTK_BOX(box), bbox);

	struct move_to_group_ctx *ctx = g_new0(struct move_to_group_ctx, 1);
	ctx->dialog    = dialog;
	ctx->dropdown  = dd;
	ctx->layer_ids = layer_ids;   /* ownership transferred */
	ctx->group_ids = group_ids;
	g_signal_connect(ok,     "clicked", G_CALLBACK(on_move_to_group_ok),     ctx);
	g_signal_connect(cancel, "clicked", G_CALLBACK(on_move_to_group_cancel), ctx);
	gtk_window_present(GTK_WINDOW(dialog));
}

/* Export-layer context menu action.  Opens a GtkFileDialog save-as
 * dialog; on confirm, dispatches flis_exportlayer_hook through the
 * worker so the panel and the flis_exportlayer command share the same
 * code path. */
/* Takes ownership of @path. */
static void flis_export_layer_to_path(gint target_id, gchar *path) {
	if (!path) return;

	struct flis_exportlayer_args *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = flis_exportlayer_args_free;
	payload->filename   = path;       /* takes ownership */
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	args->layer_hook         = flis_exportlayer_hook;
	args->user               = payload;
	args->description        = g_strdup(_("Export layer"));
	args->read_only          = TRUE;
	args->invalidate_item_id = target_id;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

static void on_ctx_export_layer(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	struct panel_sel s;
	if (!panel_selection(&s)) return;
	if (s.kind != FLIS_ROW_KIND_LAYER) {
		panel_sel_clear(&s);
		siril_log_message(_("FLIS: Export Layer — no layer selected\n"));
		return;
	}
	/* Save mode of the same browser Save As uses (save_dialog.c), so the
	 * export lands in the same place and looks the same as every other
	 * file Siril writes. */
	SirilFileBrowser *fb = siril_file_browser_new(
			g_panel ? GTK_WINDOW(g_panel->window) : NULL,
			_("Export layer as FITS file"));
	siril_file_browser_set_save_mode(fb, TRUE);
	gchar *suggested = g_strdup_printf("%s.fit",
		s.name && *s.name ? s.name : "layer");
	panel_sel_clear(&s);
	siril_file_browser_set_suggested_name(fb, suggested);
	g_free(suggested);
	siril_file_browser_add_filter_pattern(fb,
			_("FITS Files (*.fit, *.fits, *.fts, *.fit.fz, *.fits.fz, *.fts.fz)"),
			FITS_EXTENSIONS, TRUE);
	if (com.wd && *com.wd)
		siril_file_browser_set_initial_folder(fb, com.wd);
	if (siril_file_browser_run(fb) == GTK_RESPONSE_ACCEPT)
		flis_export_layer_to_path(s.item_id, siril_file_browser_get_path(fb));
}

/* ---- Layers match (§5.7 — background neutralise) ---------------------
 *
 * Wraps flis_background_neutralise_layers in a generic_layer_worker
 * so progress / logging / completion idle all behave like other layer
 * ops.  When a group is currently selected in the panel we restrict
 * the operation to that group's layers (mirroring the GTK3 dialog's
 * implicit behaviour); otherwise every mono layer participates. */

struct ctx_layers_match_payload {
	destructor destroy_fn;
	gint       group_id;    /* 0 = all layers */
};

static void ctx_layers_match_payload_free(void *p) {
	free(p);
}

/* The layers of the group @group_id, to be freed; NULL if it has none or is gone. */
static GSList *layers_of_group(gint group_id) {
	flis_group_t *grp = flis_group_get_by_id(group_id);
	return grp ? flis_group_get_layers(grp) : NULL;
}

static int op_layers_match_hook(struct generic_layer_args *args) {
	struct ctx_layers_match_payload *a =
	    (struct ctx_layers_match_payload *)args->user;
	if (!is_current_image_flis())
		return 1;
	GSList *subset = a->group_id ? layers_of_group(a->group_id) : NULL;
	if (a->group_id && !subset) {
		siril_log_error(_("Layers match: the group is not there any more\n"));
		return 1;
	}
	GSList *layers = subset ? subset : com.uniq->layers;
	historic *undo = NULL;
	if (undo_prepare_flis_layers(layers, layers, UNDO_PIXELS, args->description, &undo)) {
		g_slist_free(subset);
		return undo_storage_refused(args->description);
	}
	int rv = flis_background_neutralise_layers(subset);
	undo_conclude_layers(undo, rv);
	g_slist_free(subset);
	return rv;
}

static void on_ctx_layers_match(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	if (!is_current_image_flis()) {
		siril_log_message(_("FLIS: Layers match — current image is not a FLIS\n"));
		return;
	}
	if (!stack_trylock_or_tell())
		return;
	const guint n_layers = g_slist_length(com.uniq->layers);
	const flis_group_t *grp = current_selected_group();
	const gint group_id = grp ? grp->item_id : 0;   /* only its layers */
	flis_stack_reader_unlock();
	if (n_layers < 2) {
		siril_log_message(_("FLIS: Layers match — need at least two layers\n"));
		return;
	}
	if (!siril_confirm_dialog(
	        _("Layers match"),
	        _("Background-neutralise mono layers so their tinted "
	          "contributions sum to a neutral grey background. Layer "
	          "pixel data will be modified (undoable in one step)."),
	        _("Match"))) {
		return;
	}

	if (nde_amend_refuses_op(_("Layers match")) || !stack_trylock_or_tell())
		return;
	GSList *subset = group_id ? layers_of_group(group_id) : NULL;
	const gboolean locked = flis_locks_refuse_op(subset, _("Layers match"));
	g_slist_free(subset);
	flis_stack_reader_unlock();
	if (locked)
		return;
	struct ctx_layers_match_payload *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = ctx_layers_match_payload_free;
	payload->group_id   = group_id;

	struct generic_layer_args *gargs = calloc(1, sizeof(*gargs));
	gargs->layer             = NULL;       /* multi-layer op */
	gargs->layer_hook        = op_layers_match_hook;
	gargs->user              = payload;
	gargs->description       = g_strdup(_("Layers match"));
	gargs->invalidate_flags  = FLIS_INV_ALL;
	if (!start_in_new_thread(generic_layer_worker, gargs))
		free_generic_layer_args(gargs);  /* busy refusal: nothing ran */
}

/* ---- Register layers (§5.6) -----------------------------------------
 *
 * Tiny procedural dialog: reference layer dropdown + interpolation
 * dropdown + clamp toggle, then Cancel / Register.  On Register, the
 * primitive runs in a worker thread, with a multi-layer undo snapshot
 * so that the operation reverts in one step. */

struct ctx_register_args_dialog {
	GtkWidget *dialog;
	GtkWidget *method_dropdown;
	GtkWidget *ref_dropdown;
	GtkWidget *interp_dropdown;
	GtkWidget *clamp_toggle;
	GtkWidget *requirement_label;  /* dim label showing the current method's
	                                * selection requirement */
	GArray    *ref_ids;     /* parallel to ref_dropdown items: layer item_ids */
	gint       group_id;    /* 0 = register every layer; otherwise restrict
	                         * to this group's members.  Set from the panel
	                         * selection when the dialog opens; passed
	                         * through to op_register_layers_hook. */
};

struct ctx_register_payload {
	destructor   destroy_fn;
	gint         ref_item_id;       /* 0 = use current active */
	gint         group_id;          /* 0 = register all layers; otherwise
	                                 * restrict to this group's members */
	flis_reg_method_id   method_id;
	opencv_interpolation interp;
	gboolean     clamp;
};

static void ctx_register_payload_free(void *p) {
	free(p);
}

static int op_register_layers_hook(struct generic_layer_args *args) {
	struct ctx_register_payload *p = (struct ctx_register_payload *)args->user;
	flis_layer_t *ref = p->ref_item_id ? flis_layer_get_by_id(p->ref_item_id)
	                                   : flis_active_layer();
	selection_type sel;
	transformation_type tx;
	registration_function method = flis_register_resolve_method(
	    p->method_id, &sel, &tx);

	/* Group-scoped registration: pull just this group's members from
	 * com.uniq->layers so flis_register_layers builds its internal
	 * sequence over the subset only.  NULL → register all layers. */
	GSList *targets = NULL;
	gboolean owned = FALSE;
	if (p->group_id != 0) {
		targets = layers_of_group(p->group_id);
		owned = TRUE;
		if (!targets) {
			siril_log_error(_("Register layers: the group is not there any more\n"));
			return 1;
		}
	}

	/* The places of all layers go with the canvas in the entry */
	historic *undo = NULL;
	if (undo_prepare_flis_layers(com.uniq->layers, targets ? targets : com.uniq->layers,
	                             UNDO_POSITION | UNDO_CANVAS, args->description, &undo)) {
		if (owned) g_slist_free(targets);
		return undo_storage_refused(args->description);
	}
	int rv = flis_register_layers_to(ref, targets, method, sel, tx,
	                              p->interp, p->clamp, p->method_id);
	undo_conclude_layers(undo, rv);
	if (owned) g_slist_free(targets);
	return rv == FLIS_REG_ALIGNED ? 0 : rv;
}

static const opencv_interpolation REGISTER_INTERP_VALUES[] = {
	OPENCV_NEAREST, OPENCV_LINEAR, OPENCV_CUBIC, OPENCV_AREA, OPENCV_LANCZOS4
};
static const char *REGISTER_INTERP_NAMES[] = {
	N_("Nearest"), N_("Linear"), N_("Cubic"), N_("Area"), N_("Lanczos4")
};
#define REGISTER_INTERP_DEFAULT_IDX 4   /* Lanczos4 */

static const flis_reg_method_id REGISTER_METHOD_VALUES[] = {
	FLIS_REG_GLOBAL, FLIS_REG_2PASS, FLIS_REG_DFT, FLIS_REG_KOMBAT
};
static const char *REGISTER_METHOD_NAMES[] = {
	N_("Global star alignment (1-pass, recommended)"),
	N_("Global star alignment (2-pass)"),
	N_("Image pattern (DFT shift — needs a selection)"),
	N_("KOMBAT pattern match (needs a selection)"),
};

/* Refresh the requirement-label below the method dropdown so the user
 * sees at a glance whether the chosen method needs a selection on the
 * image and whether the current com.selection satisfies it. */
static void update_register_requirement_hint(struct ctx_register_args_dialog *ctx) {
	guint idx = gtk_drop_down_get_selected(GTK_DROP_DOWN(ctx->method_dropdown));
	if (idx >= G_N_ELEMENTS(REGISTER_METHOD_VALUES)) idx = 0;
	selection_type sel;
	(void)flis_register_resolve_method(REGISTER_METHOD_VALUES[idx], &sel, NULL);
	const gboolean has_sel = (com.selection.w > 0 && com.selection.h > 0);
	const char *txt = "";
	switch (sel) {
		case REQUIRES_NO_SELECTION:
			txt = _("No selection needed.");
			break;
		case REQUIRES_ANY_SELECTION:
		case REQUIRES_SQUARED_SELECTION:
			txt = has_sel
			    ? _("Selection ✓ — any size works.")
			    : _("Needs a selection — drag a rectangle on the image first.");
			break;
	}
	gtk_label_set_text(GTK_LABEL(ctx->requirement_label), txt);
}

static void on_register_method_changed(GObject *obj, GParamSpec *p,
                                       gpointer ud) {
	(void)obj; (void)p;
	update_register_requirement_hint((struct ctx_register_args_dialog *)ud);
}

static void on_register_dialog_ok(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct ctx_register_args_dialog *ctx = ud;

	guint ref_idx = gtk_drop_down_get_selected(GTK_DROP_DOWN(ctx->ref_dropdown));
	gint  ref_id = 0;
	if (ref_idx < ctx->ref_ids->len)
		ref_id = g_array_index(ctx->ref_ids, gint, ref_idx);

	guint method_idx = gtk_drop_down_get_selected(
	    GTK_DROP_DOWN(ctx->method_dropdown));
	if (method_idx >= G_N_ELEMENTS(REGISTER_METHOD_VALUES)) method_idx = 0;
	flis_reg_method_id method_id = REGISTER_METHOD_VALUES[method_idx];

	guint interp_idx = gtk_drop_down_get_selected(
	    GTK_DROP_DOWN(ctx->interp_dropdown));
	if (interp_idx >= G_N_ELEMENTS(REGISTER_INTERP_VALUES))
		interp_idx = REGISTER_INTERP_DEFAULT_IDX;

	gboolean clamp = siril_toggle_get_active(ctx->clamp_toggle);

	/* Up-front selection requirement check — duplicates the inside
	 * flis_register_layers check, but gives the user immediate feedback
	 * without closing the dialog or starting the worker. */
	selection_type sel_req;
	(void)flis_register_resolve_method(method_id, &sel_req, NULL);
	const gboolean has_sel = (com.selection.w > 0 && com.selection.h > 0);
	if (sel_req != REQUIRES_NO_SELECTION && !has_sel) {
		siril_log_error(_("Register layers: this method requires an "
		                  "image selection — drag a rectangle on the "
		                  "image first.\n"));
		return;
	}

	if (!stack_trylock_or_tell())
		return;
	GSList *targets = ctx->group_id ? layers_of_group(ctx->group_id)
	                                : com.uniq ? com.uniq->layers : NULL;
	const gboolean fits_layers = flis_register_check_selection(sel_req,
			ref_id ? flis_layer_get_by_id(ref_id) : flis_active_layer(), targets);
	const gboolean locked = fits_layers && flis_locks_refuse_op(targets, _("Register layers"));
	if (ctx->group_id)
		g_slist_free(targets);
	flis_stack_reader_unlock();
	if (!fits_layers || locked || nde_amend_refuses_op(_("Register layers")))
		return;
	struct ctx_register_payload *payload = calloc(1, sizeof(*payload));
	payload->destroy_fn = ctx_register_payload_free;
	payload->ref_item_id = ref_id;
	payload->group_id    = ctx->group_id;
	payload->method_id   = method_id;
	payload->interp = REGISTER_INTERP_VALUES[interp_idx];
	payload->clamp = clamp;

	struct generic_layer_args *gargs = calloc(1, sizeof(*gargs));
	gargs->layer             = NULL;
	gargs->layer_hook        = op_register_layers_hook;
	gargs->user              = payload;
	gargs->description       = g_strdup(_("Register layers"));
	gargs->invalidate_flags  = FLIS_INV_ALL;
	if (!start_in_new_thread(generic_layer_worker, gargs))
		free_generic_layer_args(gargs);  /* busy refusal: nothing ran */

	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->ref_ids);
	g_free(ctx);
}

static void on_register_dialog_cancel(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct ctx_register_args_dialog *ctx = ud;
	gtk_window_destroy(GTK_WINDOW(ctx->dialog));
	g_array_unref(ctx->ref_ids);
	g_free(ctx);
}

static void on_ctx_register_layers(GSimpleAction *a, GVariant *v, gpointer u) {
	(void)a; (void)v; (void)u;
	if (!is_current_image_flis()) {
		siril_log_message(_("FLIS: Register layers — current image is not a FLIS\n"));
		return;
	}

	/* Scope: when a group is currently selected in the panel, register
	 * only the group's members.  Otherwise register every layer. */
	if (!stack_trylock_or_tell())
		return;
	struct panel_sel s;
	panel_selection_read(&s);
	const gboolean sel_grp = s.kind == FLIS_ROW_KIND_GROUP;
	GSList *scope_layers = sel_grp ? layers_of_group(s.item_id)
	                               : com.uniq ? com.uniq->layers : NULL;
	GStrv names = NULL;
	GArray *ref_ids = NULL;
	copy_names_and_ids(scope_layers, 0, &names, &ref_ids);
	const flis_layer_t *act = flis_active_layer();
	const gint active_id = act ? act->item_id : 0;
	if (sel_grp)
		g_slist_free(scope_layers);
	flis_stack_reader_unlock();
	const guint scope_n = ref_ids->len;

	if (scope_n < 2) {
		siril_log_message(_("FLIS: Register layers — need at least two "
		                    "layers in %s\n"),
		                  sel_grp ? _("the selected group") : _("the FLIS"));
		g_strfreev(names);
		g_array_unref(ref_ids);
		panel_sel_clear(&s);
		return;
	}

	struct ctx_register_args_dialog *ctx = g_new0(struct ctx_register_args_dialog, 1);
	ctx->ref_ids  = ref_ids;
	ctx->group_id = sel_grp ? s.item_id : 0;

	ctx->dialog = gtk_window_new();
	gtk_window_set_title(GTK_WINDOW(ctx->dialog), _("Register layers"));
	gtk_window_set_modal(GTK_WINDOW(ctx->dialog), TRUE);
	gtk_window_set_transient_for(GTK_WINDOW(ctx->dialog),
	                             GTK_WINDOW(g_panel->window));
	gtk_window_set_default_size(GTK_WINDOW(ctx->dialog), 360, -1);

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
	gtk_widget_set_margin_start (vbox, 12);
	gtk_widget_set_margin_end   (vbox, 12);
	gtk_widget_set_margin_top   (vbox, 12);
	gtk_widget_set_margin_bottom(vbox, 12);
	gtk_window_set_child(GTK_WINDOW(ctx->dialog), vbox);

	gtk_box_append(GTK_BOX(vbox),
	    gtk_label_new(_("Aligns the chosen layers to a reference, "
	                    "resampling pixel data and updating canvas offsets. "
	                    "Undoable in one step.")));

	/* Scope indicator — make it obvious which layers will be touched. */
	gchar *scope_txt = sel_grp
	    ? g_strdup_printf(_("Scope: %u layers in group '%s'"),
	                      scope_n, s.name ? s.name : "?")
	    : g_strdup_printf(_("Scope: all %u layers in the FLIS "
	                        "(select a group row in the panel before opening "
	                        "this dialog to register just that group)"),
	                      scope_n);
	GtkWidget *scope_label = gtk_label_new(scope_txt);
	gtk_label_set_xalign(GTK_LABEL(scope_label), 0.0f);
	gtk_label_set_wrap(GTK_LABEL(scope_label), TRUE);
	gtk_widget_add_css_class(scope_label, "dim-label");
	gtk_box_append(GTK_BOX(vbox), scope_label);
	g_free(scope_txt);
	panel_sel_clear(&s);

	/* Method dropdown — default to single-pass global star alignment so
	 * the dialog works on a freshly-loaded FLIS without any selection.
	 * DFT and KOMBAT need a selection; the requirement hint below the
	 * dropdown updates live as the user picks. */
	GtkWidget *method_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_box_append(GTK_BOX(method_row), gtk_label_new(_("Method:")));
	ctx->method_dropdown = gtk_drop_down_new(NULL, NULL);
	gtk_widget_set_hexpand(ctx->method_dropdown, TRUE);
	for (guint i = 0; i < G_N_ELEMENTS(REGISTER_METHOD_NAMES); i++)
		siril_drop_down_append_text(GTK_DROP_DOWN(ctx->method_dropdown),
		                            _(REGISTER_METHOD_NAMES[i]));
	gtk_drop_down_set_selected(GTK_DROP_DOWN(ctx->method_dropdown), 0);
	gtk_box_append(GTK_BOX(method_row), ctx->method_dropdown);
	gtk_box_append(GTK_BOX(vbox), method_row);

	ctx->requirement_label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(ctx->requirement_label), 0.0f);
	gtk_label_set_wrap(GTK_LABEL(ctx->requirement_label), TRUE);
	gtk_widget_add_css_class(ctx->requirement_label, "dim-label");
	gtk_box_append(GTK_BOX(vbox), ctx->requirement_label);
	g_signal_connect(ctx->method_dropdown, "notify::selected",
	                 G_CALLBACK(on_register_method_changed), ctx);
	update_register_requirement_hint(ctx);

	/* Reference layer dropdown — only the layers in scope are listed
	 * (all layers, or the group's members when a group is selected). */
	GtkWidget *ref_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_box_append(GTK_BOX(ref_row), gtk_label_new(_("Reference:")));
	ctx->ref_dropdown = gtk_drop_down_new(NULL, NULL);
	gtk_widget_set_hexpand(ctx->ref_dropdown, TRUE);
	guint active_idx = 0;
	for (guint i = 0; i < ref_ids->len; i++) {
		siril_drop_down_append_text(GTK_DROP_DOWN(ctx->ref_dropdown), names[i]);
		if (g_array_index(ref_ids, gint, i) == active_id) active_idx = i;
	}
	g_strfreev(names);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(ctx->ref_dropdown), active_idx);
	gtk_box_append(GTK_BOX(ref_row), ctx->ref_dropdown);
	gtk_box_append(GTK_BOX(vbox), ref_row);

	/* Interpolation dropdown. */
	GtkWidget *interp_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_box_append(GTK_BOX(interp_row), gtk_label_new(_("Interpolation:")));
	ctx->interp_dropdown = gtk_drop_down_new(NULL, NULL);
	gtk_widget_set_hexpand(ctx->interp_dropdown, TRUE);
	for (guint i = 0; i < G_N_ELEMENTS(REGISTER_INTERP_NAMES); i++)
		siril_drop_down_append_text(GTK_DROP_DOWN(ctx->interp_dropdown),
		                            _(REGISTER_INTERP_NAMES[i]));
	gtk_drop_down_set_selected(GTK_DROP_DOWN(ctx->interp_dropdown),
	                           REGISTER_INTERP_DEFAULT_IDX);
	gtk_box_append(GTK_BOX(interp_row), ctx->interp_dropdown);
	gtk_box_append(GTK_BOX(vbox), interp_row);

	/* Clamp toggle (only meaningful for cubic / lanczos). */
	ctx->clamp_toggle = gtk_check_button_new_with_label(
	    _("Clamp cubic/Lanczos to suppress ringing"));
	siril_toggle_set_active(ctx->clamp_toggle, TRUE);
	gtk_box_append(GTK_BOX(vbox), ctx->clamp_toggle);

	/* Buttons row. */
	GtkWidget *btn_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(btn_row, GTK_ALIGN_END);
	GtkWidget *cancel_btn = gtk_button_new_with_label(_("Cancel"));
	GtkWidget *ok_btn     = gtk_button_new_with_label(_("Register"));
	gtk_widget_add_css_class(ok_btn, "suggested-action");
	gtk_box_append(GTK_BOX(btn_row), cancel_btn);
	gtk_box_append(GTK_BOX(btn_row), ok_btn);
	gtk_box_append(GTK_BOX(vbox), btn_row);

	g_signal_connect(cancel_btn, "clicked",
	                 G_CALLBACK(on_register_dialog_cancel), ctx);
	g_signal_connect(ok_btn, "clicked",
	                 G_CALLBACK(on_register_dialog_ok), ctx);

	gtk_window_present(GTK_WINDOW(ctx->dialog));
}

/* =========================================================================
 * Canvas properties dialog (§7 GUI)
 *
 * One modeless dialog holding every canvas-scoped operation: resize,
 * fit-to-layers, rotate, mirror.  The dialog stays open so the user can
 * chain several ops; the "Current" label refreshes after each one.
 * Each op saves a multi-layer-props undo entry before running so the
 * layer positions revert atomically (canvas dim change is not yet part
 * of the undo bundle — same caveat as the canvas commands per §7.10
 * deferred).
 * ========================================================================= */

/* Drag modes for the resize-preview drawingarea.  RESIZE_* corresponds
 * to a canvas-frame handle (compass directions).  MOVE drags the whole
 * canvas frame; ROTATE drags the dedicated rotation handle above the
 * (rotated) top edge.  NONE means no drag in progress / pointer landed
 * outside any actionable region. */
enum canvas_drag_mode {
	CDRAG_NONE = 0,
	CDRAG_MOVE,
	CDRAG_RESIZE_N, CDRAG_RESIZE_S, CDRAG_RESIZE_E, CDRAG_RESIZE_W,
	CDRAG_RESIZE_NE, CDRAG_RESIZE_NW, CDRAG_RESIZE_SE, CDRAG_RESIZE_SW,
	CDRAG_ROTATE,
};

struct canvas_dialog {
	GtkWidget *window;
	GtkWidget *current_label;
	GtkWidget *spin_w, *spin_h;
	GtkWidget *include_invisible;
	GtkWidget *spin_angle;

	/* Interactive resize preview ------------------------------------- */
	GtkWidget *preview_da;          /* GtkDrawingArea */

	/* Pending canvas geometry, in image coords.  The canvas top-left
	 * starts at (0,0) (same as the FLIS document); dragging the canvas
	 * frame shifts (cx,cy) so layers visually stay put.  Resize handles
	 * change (cw,ch) and possibly (cx,cy) when a top/left edge moves. */
	gint pending_cx, pending_cy;
	gint pending_cw, pending_ch;

	/* Pending rotation about to be applied, in degrees.  Visualised in
	 * the preview by rotating the canvas frame + layer outlines around
	 * the (pending) canvas centre; committed by the Rotate Apply
	 * button.  Sign matches flis_canvas_rotate (positive = CW in image
	 * y-down coords). */
	double pending_angle;

	/* Drag state ----------------------------------------------------- */
	enum canvas_drag_mode drag_mode;
	double drag_anchor_x, drag_anchor_y;     /* widget-space drag origin */
	gint   drag_start_cx, drag_start_cy;
	gint   drag_start_cw, drag_start_ch;
	/* Rotation drag: anchor angle (pointer→canvas-centre vector at the
	 * drag start, radians) and the pending_angle snapshot at that
	 * instant — we add (current_pointer_angle − anchor) to the start. */
	double drag_start_angle;          /* pending_angle at drag begin (deg) */
	double drag_anchor_rad;           /* pointer→centre at drag begin (rad) */

	gboolean syncing_spins;          /* re-entrancy guard for value-changed */

	/* From the image to the drawing area, as last drawn: what the pointer
	 * is on.  The layers are not needed for it. */
	double view_scale, view_ox, view_oy;
};

static void canvas_dialog_reset_pending(struct canvas_dialog *cd);

/* Singleton pointer to the currently-open canvas dialog (NULL when
 * the dialog isn't on screen).  Used by canvas_dialog_refresh_external
 * to repaint the preview when FLIS state changes underneath the dialog
 * — most importantly an undo / redo that reverts a canvas op. */
static struct canvas_dialog *g_canvas_dialog;

static void canvas_dialog_refresh_current(struct canvas_dialog *cd) {
	if (!cd || !cd->current_label) return;
	gchar *txt = g_strdup_printf(_("Current canvas: %u × %u"),
	    flis_canvas_rx(), flis_canvas_ry());
	gtk_label_set_text(GTK_LABEL(cd->current_label), txt);
	g_free(txt);
}

/* ---- Preview-area helpers --------------------------------------------
 *
 * Coordinate model: the document is laid out in image-space pixels.
 * Layers sit at (lay->position_x, lay->position_y) with size
 * (lay->fit->rx, lay->fit->ry).  The pending canvas sits at
 * (cd->pending_cx, cd->pending_cy) with size (cd->pending_cw,
 * cd->pending_ch).  The drawingarea fits the union of all those rects
 * (plus a margin) into its widget rect; widget→image and image→widget
 * conversions both use the same uniform scale + offset.
 * --------------------------------------------------------------------- */

#define CDRAG_HANDLE_PX  7.0   /* widget-space hit radius for edge / corner handles */
#define CROT_HANDLE_PX   8.0   /* widget-space hit radius for rotation handle */
#define CROT_OFFSET_PX  26.0   /* widget-space gap from top-centre of canvas to handle */

/* Image-space rotation of (*px,*py) around (cx,cy) by angle_rad.
 * Standard 2D rotation matrix — in image (y-down) coords, positive
 * angle = CW visually. */
static inline void rotate_pt(double cx, double cy, double angle_rad,
                              double *px, double *py) {
	double dx = *px - cx, dy = *py - cy;
	double c = cos(angle_rad), s = sin(angle_rad);
	*px = cx + dx * c - dy * s;
	*py = cy + dx * s + dy * c;
}

/* Centre of the pending canvas in image coords — also the pivot used
 * when applying the staged rotation to layer positions.  Conceptual
 * model: the canvas is the user's viewport, fixed and axis-aligned;
 * rotating the canvas by +θ is the same as rotating every layer's
 * position by -θ around this pivot.  Layer pixel content itself
 * never rotates (per the dialog's note). */
static inline void canvas_dialog_pivot(const struct canvas_dialog *cd,
                                        double *px, double *py) {
	*px = (double)cd->pending_cx + 0.5 * (double)cd->pending_cw;
	*py = (double)cd->pending_cy + 0.5 * (double)cd->pending_ch;
}

/* The 4 corners of a layer's outline in image coords, after the pending
 * canvas rotation has been applied.  Canvas-rotates-+θ is realised by
 * rotating every layer (position + pixel content) by -θ around the
 * canvas centre, so the corners of the original axis-aligned rect get
 * rotated together — producing a tilted quadrilateral the dialog can
 * draw as the layer's preview outline. */
static void canvas_dialog_rotated_layer_corners(const struct canvas_dialog *cd,
                                                 const flis_layer_t *lay,
                                                 double xs[4], double ys[4]) {
	double pcx, pcy;
	canvas_dialog_pivot(cd, &pcx, &pcy);
	double rad = -cd->pending_angle * M_PI / 180.0;
	double lx = lay->position_x, ly = lay->position_y;
	double lw = lay->fit->rx,    lh = lay->fit->ry;
	xs[0] = lx;        ys[0] = ly;
	xs[1] = lx + lw;   ys[1] = ly;
	xs[2] = lx + lw;   ys[2] = ly + lh;
	xs[3] = lx;        ys[3] = ly + lh;
	for (int i = 0; i < 4; i++)
		rotate_pt(pcx, pcy, rad, &xs[i], &ys[i]);
}

/* Union of the (axis-aligned) canvas frame and every layer's rotated
 * polygon corners.  Returns FALSE if the scene is empty. */
static gboolean canvas_dialog_scene_bbox(const struct canvas_dialog *cd,
                                          double *x0, double *y0,
                                          double *x1, double *y1) {
	if (!is_current_image_flis()) return FALSE;
	double bx0 = (double)cd->pending_cx;
	double by0 = (double)cd->pending_cy;
	double bx1 = bx0 + (double)cd->pending_cw;
	double by1 = by0 + (double)cd->pending_ch;
	for (GSList *l = com.uniq ? com.uniq->layers : NULL; l; l = l->next) {
		const flis_layer_t *lay = (const flis_layer_t *)l->data;
		if (!lay || !lay->fit) continue;
		double xs[4], ys[4];
		canvas_dialog_rotated_layer_corners(cd, lay, xs, ys);
		for (int i = 0; i < 4; i++) {
			if (xs[i] < bx0) bx0 = xs[i];
			if (ys[i] < by0) by0 = ys[i];
			if (xs[i] > bx1) bx1 = xs[i];
			if (ys[i] > by1) by1 = ys[i];
		}
	}
	*x0 = bx0; *y0 = by0; *x1 = bx1; *y1 = by1;
	return (bx1 > bx0) && (by1 > by0);
}

/* Uniform image→widget transform fitting the scene bbox into the widget
 * with a small margin.  Returned via out params; (sx,sy) is the offset
 * of image-origin in widget coords, scale is widget-pixels per image-px.
 *
 * Computes scale from the more constrained axis so aspect is preserved
 * and centres the scene in the unused axis. */
static void canvas_dialog_compute_transform(const struct canvas_dialog *cd,
                                             int da_w, int da_h,
                                             double *out_scale,
                                             double *out_ox, double *out_oy) {
	/* Margin sized to keep the rotation handle (tethered CROT_OFFSET_PX
	 * past the canvas top edge) inside the widget at angle=0; rotated
	 * angles can only be tighter because the rotated bbox grows. */
	const double margin = CROT_OFFSET_PX + 8.0;
	double sx0, sy0, sx1, sy1;
	if (!canvas_dialog_scene_bbox(cd, &sx0, &sy0, &sx1, &sy1) ||
	    da_w <= 2 * margin || da_h <= 2 * margin) {
		*out_scale = 1.0; *out_ox = 0.0; *out_oy = 0.0;
		return;
	}
	double scene_w = sx1 - sx0;
	double scene_h = sy1 - sy0;
	double avail_w = (double)da_w - 2.0 * margin;
	double avail_h = (double)da_h - 2.0 * margin;
	double s = MIN(avail_w / scene_w, avail_h / scene_h);
	if (s <= 0.0) s = 1.0;
	/* Centre. */
	double used_w = scene_w * s;
	double used_h = scene_h * s;
	*out_scale = s;
	*out_ox = margin + 0.5 * (avail_w - used_w) - sx0 * s;
	*out_oy = margin + 0.5 * (avail_h - used_h) - sy0 * s;
}

/* Convert a widget-space delta to an integer image-space delta given
 * the current transform.  Rounds to nearest. */
static gint widget_delta_to_image(double dpx, double scale) {
	if (scale <= 0.0) return 0;
	double v = dpx / scale;
	return (gint)(v >= 0.0 ? v + 0.5 : v - 0.5);
}

/* Position of the rotation handle in widget coords.  It hovers above the
 * (rotated) top-centre of the canvas frame, anchored to the canvas so
 * the user grabs the same point as the frame turns. */
static void canvas_dialog_rot_handle_pos(const struct canvas_dialog *cd,
                                          double scale, double ox, double oy,
                                          double *hx, double *hy) {
	double pcx_img, pcy_img;
	canvas_dialog_pivot(cd, &pcx_img, &pcy_img);
	double pcx_w = ox + pcx_img * scale;
	double pcy_w = oy + pcy_img * scale;
	double r_w   = 0.5 * (double)cd->pending_ch * scale + CROT_OFFSET_PX;
	double rad   = cd->pending_angle * M_PI / 180.0;
	/* "Up" in image-y-down coords is -y; rotating the unit -y vector
	 * by rad gives (sin rad, -cos rad) — that's the direction the
	 * handle sits from the canvas centre. */
	*hx = pcx_w + sin(rad) * r_w;
	*hy = pcy_w - cos(rad) * r_w;
}

/* Hit-test the pending canvas frame.  (wx,wy) are widget-space.  The
 * canvas frame is axis-aligned in the preview (it represents the
 * viewport, which never tilts), so the tests are straight axis-aligned
 * bounds.  The rotation handle takes priority because it can sit close
 * to the top edge at small canvases. */
static enum canvas_drag_mode
canvas_dialog_hit_test(const struct canvas_dialog *cd,
                       double wx, double wy,
                       double scale, double ox, double oy) {
	double hx, hy;
	canvas_dialog_rot_handle_pos(cd, scale, ox, oy, &hx, &hy);
	if (hypot(wx - hx, wy - hy) <= CROT_HANDLE_PX) return CDRAG_ROTATE;

	double cx0 = ox + (double)cd->pending_cx * scale;
	double cy0 = oy + (double)cd->pending_cy * scale;
	double cx1 = cx0 + (double)cd->pending_cw  * scale;
	double cy1 = cy0 + (double)cd->pending_ch  * scale;
	const double r = CDRAG_HANDLE_PX;

	gboolean near_l = fabs(wx - cx0) <= r && wy >= cy0 - r && wy <= cy1 + r;
	gboolean near_r = fabs(wx - cx1) <= r && wy >= cy0 - r && wy <= cy1 + r;
	gboolean near_t = fabs(wy - cy0) <= r && wx >= cx0 - r && wx <= cx1 + r;
	gboolean near_b = fabs(wy - cy1) <= r && wx >= cx0 - r && wx <= cx1 + r;
	if (near_t && near_l) return CDRAG_RESIZE_NW;
	if (near_t && near_r) return CDRAG_RESIZE_NE;
	if (near_b && near_l) return CDRAG_RESIZE_SW;
	if (near_b && near_r) return CDRAG_RESIZE_SE;
	if (near_l) return CDRAG_RESIZE_W;
	if (near_r) return CDRAG_RESIZE_E;
	if (near_t) return CDRAG_RESIZE_N;
	if (near_b) return CDRAG_RESIZE_S;
	if (wx >= cx0 && wx <= cx1 && wy >= cy0 && wy <= cy1) return CDRAG_MOVE;
	return CDRAG_NONE;
}

/* Draw callback.  The canvas is the user's viewport — always axis-
 * aligned — so the yellow frame, its resize handles, and the layer
 * outlines (which never tilt because layer pixels stay axis-aligned)
 * are all drawn as axis-aligned rectangles.  The rotation only moves
 * each layer's centre by −pending_angle around the canvas pivot,
 * showing the user where the layers will end up relative to the
 * fixed canvas frame.  The rotation handle is a blue dot tethered
 * from the canvas centre out into the rotation direction. */
static void canvas_preview_draw(struct canvas_dialog *cd, cairo_t *cr,
                                int width, int height) {
	double scale, ox, oy;
	canvas_dialog_compute_transform(cd, width, height, &scale, &ox, &oy);
	cd->view_scale = scale;
	cd->view_ox = ox;
	cd->view_oy = oy;
	double pcx_img, pcy_img;
	canvas_dialog_pivot(cd, &pcx_img, &pcy_img);

	/* Background. */
	cairo_set_source_rgb(cr, 0.12, 0.12, 0.13);
	cairo_rectangle(cr, 0, 0, width, height);
	cairo_fill(cr);

	/* Layers in light grey: each drawn as the 4-corner polygon you get
	 * from rotating the layer's axis-aligned rect by -pending_angle
	 * around the canvas centre.  This mirrors what Apply will produce
	 * (pixel content rotated, layer dims = rotated bbox, centre moved
	 * to the rotated position). */
	for (GSList *l = com.uniq ? com.uniq->layers : NULL; l; l = l->next) {
		const flis_layer_t *lay = (const flis_layer_t *)l->data;
		if (!lay || !lay->fit) continue;
		double xs[4], ys[4];
		canvas_dialog_rotated_layer_corners(cd, lay, xs, ys);
		cairo_move_to(cr, ox + xs[0] * scale, oy + ys[0] * scale);
		for (int i = 1; i < 4; i++)
			cairo_line_to(cr, ox + xs[i] * scale, oy + ys[i] * scale);
		cairo_close_path(cr);
		cairo_set_source_rgba(cr, 0.78, 0.78, 0.78, 0.18);
		cairo_fill_preserve(cr);
		cairo_set_source_rgba(cr, 0.85, 0.85, 0.85, 0.85);
		cairo_set_line_width(cr, 1.0);
		cairo_stroke(cr);
	}

	/* Canvas frame in yellow, axis-aligned. */
	double cx = ox + (double)cd->pending_cx * scale;
	double cy = oy + (double)cd->pending_cy * scale;
	double cw = (double)cd->pending_cw * scale;
	double ch = (double)cd->pending_ch * scale;
	cairo_set_source_rgba(cr, 1.0, 0.85, 0.10, 1.0);
	cairo_set_line_width(cr, 2.0);
	cairo_rectangle(cr, cx, cy, cw, ch);
	cairo_stroke(cr);

	/* Resize handles: 8 small filled squares on the axis-aligned frame
	 * (corners + edge midpoints). */
	const double hs = 4.0;
	const double mids_x[] = { cx, cx + cw * 0.5, cx + cw };
	const double mids_y[] = { cy, cy + ch * 0.5, cy + ch };
	cairo_set_source_rgb(cr, 1.0, 0.85, 0.10);
	for (int i = 0; i < 3; i++) {
		for (int j = 0; j < 3; j++) {
			if (i == 1 && j == 1) continue;  /* skip centre */
			cairo_rectangle(cr, mids_x[i] - hs, mids_y[j] - hs, 2 * hs, 2 * hs);
			cairo_fill(cr);
		}
	}

	/* Rotation handle: tether from canvas centre out to the angle
	 * indicator.  At pending_angle = 0 the handle sits straight above
	 * the top edge; positive angles swing it CW around the centre. */
	double pcx_w = ox + pcx_img * scale;
	double pcy_w = oy + pcy_img * scale;
	double rh_x, rh_y;
	canvas_dialog_rot_handle_pos(cd, scale, ox, oy, &rh_x, &rh_y);
	cairo_set_source_rgba(cr, 0.55, 0.85, 1.0, 0.85);
	cairo_set_line_width(cr, 1.5);
	cairo_move_to(cr, pcx_w, pcy_w);
	cairo_line_to(cr, rh_x, rh_y);
	cairo_stroke(cr);
	cairo_arc(cr, rh_x, rh_y, 5.0, 0.0, 2.0 * M_PI);
	cairo_fill(cr);
}

static gboolean canvas_preview_draw_later(gpointer area) {
	gtk_widget_queue_draw(GTK_WIDGET(area));
	return G_SOURCE_REMOVE;
}

static void on_canvas_preview_draw(GtkDrawingArea *area, cairo_t *cr,
                                    int width, int height, gpointer user_data) {
	/* the outlines are those of the layers */
	if (flis_stack_reader_trylock()) {
		canvas_preview_draw(user_data, cr, width, height);
		flis_stack_reader_unlock();
	} else {
		g_timeout_add_full(G_PRIORITY_DEFAULT, 100, canvas_preview_draw_later,
				g_object_ref(area), g_object_unref);
	}
}

/* Push the pending (cw,ch) into the width/height spinbuttons without
 * triggering their value-changed handlers. */
static void canvas_dialog_sync_spins_from_pending(struct canvas_dialog *cd) {
	if (!cd->spin_w || !cd->spin_h) return;
	cd->syncing_spins = TRUE;
	gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_w), (double)cd->pending_cw);
	gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_h), (double)cd->pending_ch);
	cd->syncing_spins = FALSE;
}

/* Same, for the angle spinner. */
static void canvas_dialog_sync_angle_from_pending(struct canvas_dialog *cd) {
	if (!cd->spin_angle) return;
	cd->syncing_spins = TRUE;
	gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_angle), cd->pending_angle);
	cd->syncing_spins = FALSE;
}

/* Spinbutton value-changed handler.  Pulls the new width/height into the
 * pending state and redraws the preview.  Width/height adjustments via
 * the spinners hold the canvas's top-left fixed (pending_cx/cy unchanged) —
 * this matches the "drag the SE handle" convention. */
static void on_canvas_size_spin_changed(GtkSpinButton *sb, gpointer ud) {
	struct canvas_dialog *cd = ud;
	if (cd->syncing_spins) return;
	cd->pending_cw = (gint)gtk_spin_button_get_value(GTK_SPIN_BUTTON(cd->spin_w));
	cd->pending_ch = (gint)gtk_spin_button_get_value(GTK_SPIN_BUTTON(cd->spin_h));
	if (cd->pending_cw < 1) cd->pending_cw = 1;
	if (cd->pending_ch < 1) cd->pending_ch = 1;
	(void)sb;
	if (cd->preview_da) gtk_widget_queue_draw(cd->preview_da);
}

/* Gesture drag callbacks ------------------------------------------------ */

static void on_canvas_preview_drag_begin(GtkGestureDrag *g,
                                          double start_x, double start_y,
                                          gpointer ud) {
	struct canvas_dialog *cd = ud;
	const double scale = cd->view_scale, ox = cd->view_ox, oy = cd->view_oy;
	cd->drag_mode = canvas_dialog_hit_test(cd, start_x, start_y, scale, ox, oy);
	cd->drag_anchor_x = start_x;
	cd->drag_anchor_y = start_y;
	cd->drag_start_cx = cd->pending_cx;
	cd->drag_start_cy = cd->pending_cy;
	cd->drag_start_cw = cd->pending_cw;
	cd->drag_start_ch = cd->pending_ch;
	if (cd->drag_mode == CDRAG_ROTATE) {
		/* Snapshot the pointer→pivot angle so the user's full drag arc
		 * maps 1:1 onto the rotation delta, regardless of where they
		 * grabbed the handle. */
		double pcx_img, pcy_img;
		canvas_dialog_pivot(cd, &pcx_img, &pcy_img);
		double pcx_w = ox + pcx_img * scale;
		double pcy_w = oy + pcy_img * scale;
		cd->drag_anchor_rad = atan2(start_y - pcy_w, start_x - pcx_w);
		cd->drag_start_angle = cd->pending_angle;
	}
	if (cd->drag_mode == CDRAG_NONE)
		gtk_gesture_set_state(GTK_GESTURE(g), GTK_EVENT_SEQUENCE_DENIED);
}

static void on_canvas_preview_drag_update(GtkGestureDrag *g,
                                           double offx, double offy,
                                           gpointer ud) {
	(void)g;
	struct canvas_dialog *cd = ud;
	if (cd->drag_mode == CDRAG_NONE) return;
	const double scale = cd->view_scale, ox = cd->view_ox, oy = cd->view_oy;

	if (cd->drag_mode == CDRAG_ROTATE) {
		double pcx_img, pcy_img;
		canvas_dialog_pivot(cd, &pcx_img, &pcy_img);
		double pcx_w = ox + pcx_img * scale;
		double pcy_w = oy + pcy_img * scale;
		double now_x = cd->drag_anchor_x + offx;
		double now_y = cd->drag_anchor_y + offy;
		double now_rad = atan2(now_y - pcy_w, now_x - pcx_w);
		double delta_deg = (now_rad - cd->drag_anchor_rad) * 180.0 / M_PI;
		cd->pending_angle = cd->drag_start_angle + delta_deg;
		/* Normalise to (-180, 180] so the spinner doesn't drift across
		 * many turns; the rotation op only cares about the mod-360
		 * residue anyway. */
		while (cd->pending_angle >  180.0) cd->pending_angle -= 360.0;
		while (cd->pending_angle <= -180.0) cd->pending_angle += 360.0;
		canvas_dialog_sync_angle_from_pending(cd);
		gtk_widget_queue_draw(cd->preview_da);
		return;
	}

	/* Move / resize: canvas frame is axis-aligned in the preview, so
	 * widget-space deltas map straight to image-space deltas. */
	gint dxi = widget_delta_to_image(offx, scale);
	gint dyi = widget_delta_to_image(offy, scale);

	gint nx = cd->drag_start_cx;
	gint ny = cd->drag_start_cy;
	gint nw = cd->drag_start_cw;
	gint nh = cd->drag_start_ch;

	switch (cd->drag_mode) {
	case CDRAG_MOVE:
		nx += dxi; ny += dyi;
		break;
	/* Edge / corner drags: a north or west edge shifts the origin AND
	 * adjusts the dimension by the opposite amount; south / east just
	 * change the dimension. */
	case CDRAG_RESIZE_N:  ny += dyi; nh -= dyi; break;
	case CDRAG_RESIZE_S:  nh += dyi;            break;
	case CDRAG_RESIZE_W:  nx += dxi; nw -= dxi; break;
	case CDRAG_RESIZE_E:  nw += dxi;            break;
	case CDRAG_RESIZE_NW: nx += dxi; nw -= dxi; ny += dyi; nh -= dyi; break;
	case CDRAG_RESIZE_NE: nw += dxi;            ny += dyi; nh -= dyi; break;
	case CDRAG_RESIZE_SW: nx += dxi; nw -= dxi; nh += dyi;            break;
	case CDRAG_RESIZE_SE: nw += dxi;            nh += dyi;            break;
	default: return;
	}
	/* Clamp dimensions; an edge drag that would invert the rect pins
	 * that edge at the opposite side instead of producing a 0/negative
	 * extent (which would also confuse subsequent hit-tests). */
	if (nw < 1) {
		if (cd->drag_mode == CDRAG_RESIZE_W || cd->drag_mode == CDRAG_RESIZE_NW ||
		    cd->drag_mode == CDRAG_RESIZE_SW)
			nx = cd->drag_start_cx + cd->drag_start_cw - 1;
		nw = 1;
	}
	if (nh < 1) {
		if (cd->drag_mode == CDRAG_RESIZE_N || cd->drag_mode == CDRAG_RESIZE_NW ||
		    cd->drag_mode == CDRAG_RESIZE_NE)
			ny = cd->drag_start_cy + cd->drag_start_ch - 1;
		nh = 1;
	}
	cd->pending_cx = nx;
	cd->pending_cy = ny;
	cd->pending_cw = nw;
	cd->pending_ch = nh;
	canvas_dialog_sync_spins_from_pending(cd);
	gtk_widget_queue_draw(cd->preview_da);
}

static void on_canvas_preview_drag_end(GtkGestureDrag *g,
                                        double offx, double offy,
                                        gpointer ud) {
	(void)g; (void)offx; (void)offy;
	struct canvas_dialog *cd = ud;
	cd->drag_mode = CDRAG_NONE;
}

/* Reset the pending resize state to match the current canvas.  Called
 * on dialog open and after every successful canvas op so the preview
 * starts from a clean slate (canvas at (0,0), layers unmoved). */
static void canvas_dialog_reset_pending(struct canvas_dialog *cd) {
	cd->pending_cx = 0;
	cd->pending_cy = 0;
	cd->pending_cw = (gint)flis_canvas_rx();
	cd->pending_ch = (gint)flis_canvas_ry();
	cd->pending_angle = 0.0;
	cd->drag_mode = CDRAG_NONE;
}

/* Combined apply: resize (move + dim change) then resample each layer's
 * pixel data + reposition it around the NEW canvas centre, all under
 * one full-pixel undo entry so the user can undo back to the pre-Apply
 * state in a single step.
 *
 * The heavy work — full-pixel undo snapshots of every layer plus a
 * Lanczos4 resample per layer for rotation — runs on the processing
 * worker via generic_layer_worker: the GTK main thread stays live, the
 * worker's busy-guard refuses the op while another job runs, and the
 * hook executes under the FLIS stack writer lock like every other
 * layer mutation.  The default end idle plus the coalesced
 * flis_gui_update → canvas_dialog_refresh_external() update the image and
 * the dialog. */
struct canvas_apply_args {
	destructor destroy_fn;
	gint   cw, ch, cx, cy;
	double angle;
};

static void canvas_apply_args_free(gpointer p) {
	g_free(p);
}

static int canvas_apply_hook(struct generic_layer_args *args) {
	struct canvas_apply_args *a = (struct canvas_apply_args *)args->user;
	if (!a || !is_current_image_flis()) return 1;
	gboolean want_resize = (a->cx != 0 || a->cy != 0 ||
	                         a->cw != (gint)flis_canvas_rx() ||
	                         a->ch != (gint)flis_canvas_ry());
	gboolean want_rotate = (fabs(a->angle) >= 1e-9);
	if (!want_resize && !want_rotate) return 0;

	if (want_rotate && flis_locks_refuse_op(NULL, _("Rotating the canvas")))
		return 1;

	/* Full pixel undo when rotation is involved (each layer's pixel
	 * data changes); props-only is enough for resize alone. */
	historic *undo = NULL;
	if (undo_prepare_flis_layers(com.uniq->layers, want_rotate ? com.uniq->layers : NULL,
	                             UNDO_POSITION | UNDO_CANVAS, args->description, &undo))
		return undo_storage_refused(args->description);

	if (want_resize) {
		/* Canvas-moves-by-(cx,cy) ⇒ layer-shifts-by-the-opposite, so
		 * layers visually stay put.  flis_canvas_resize adds its dx/dy
		 * to each position. */
		if (flis_canvas_resize((guint)a->cw, (guint)a->ch,
		                       -a->cx, -a->cy) != 0) {
			undo_discard(undo);
			return 1;
		}
	}
	if (want_rotate) {
		/* A canvas turning by the angle sees the layers turn the other way. */
		gint64 first = 0, last = 0;
		int rotate_ret = flis_canvas_rotate_layers(-a->angle, &first, &last);
		undo_conclude_layers(undo, want_resize ? MIN(rotate_ret, 0) : rotate_ret);
		if (rotate_ret) {
			/* The canvas may have been resized: refresh the display anyway
			 * (the end idle skips invalidation on failure). */
			gui_iface.flis_invalidate_composite();
			gui_iface.flis_gui_update();
			return 1;
		}
	} else {
		flis_canvas_conclude_undo(undo, 0);
	}
	return 0;
}

static void on_canvas_apply_click(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct canvas_dialog *cd = ud;
	if (!is_current_image_flis()) return;
	if (cd->pending_cw <= 0 || cd->pending_ch <= 0) {
		siril_log_error(_("Canvas dims must be positive (got %dx%d)\n"),
		                cd->pending_cw, cd->pending_ch);
		return;
	}
	gboolean want_resize = (cd->pending_cx != 0 || cd->pending_cy != 0 ||
	                         cd->pending_cw != (gint)flis_canvas_rx() ||
	                         cd->pending_ch != (gint)flis_canvas_ry());
	gboolean want_rotate = (fabs(cd->pending_angle) >= 1e-9);
	if (!want_resize && !want_rotate) return;

	struct canvas_apply_args *payload = g_new0(struct canvas_apply_args, 1);
	payload->destroy_fn = canvas_apply_args_free;
	payload->cw    = cd->pending_cw;
	payload->ch    = cd->pending_ch;
	payload->cx    = cd->pending_cx;
	payload->cy    = cd->pending_cy;
	payload->angle = cd->pending_angle;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { canvas_apply_args_free(payload); return; }
	args->layer_hook       = canvas_apply_hook;
	args->user             = payload;
	args->description      = g_strdup(_("Adjust canvas"));
	args->invalidate_flags = FLIS_INV_ALL;
	if (!start_in_new_thread(generic_layer_worker, args)) {
		/* Busy-guard refusal: another job owns the worker.  Free the
		 * args; nothing was mutated and no undo entry was pushed. */
		free_generic_layer_args(args);
	}
}

/* Fit and mirror: like Apply */
enum canvas_op { CANVAS_FIT, CANVAS_FIT_ALL, CANVAS_MIRROR_X, CANVAS_MIRROR_Y };

struct canvas_op_args {
	destructor     destroy_fn;
	enum canvas_op op;
};

static int canvas_op_hook(struct generic_layer_args *args) {
	const enum canvas_op op = ((struct canvas_op_args *)args->user)->op;
	historic *undo = NULL;
	if (!is_current_image_flis()) return 1;
	if (flis_canvas_prepare_undo(args->description, &undo))
		return undo_storage_refused(args->description);
	int ret;
	switch (op) {
		case CANVAS_MIRROR_X: ret = flis_canvas_mirrorx(); break;
		case CANVAS_MIRROR_Y: ret = flis_canvas_mirrory(); break;
		default:              ret = flis_canvas_fit_to_layers(op == CANVAS_FIT_ALL);
	}
	flis_canvas_conclude_undo(undo, ret);
	return ret;
}

static void dispatch_canvas_op(enum canvas_op op, const char *desc) {
	if (!is_current_image_flis() || nde_amend_refuses_op(desc)) return;
	if (op == CANVAS_MIRROR_X || op == CANVAS_MIRROR_Y) {
		if (!stack_trylock_or_tell()) return;
		const gboolean locked = flis_locks_refuse_op(NULL, desc);
		flis_stack_reader_unlock();
		if (locked) return;
	}
	struct canvas_op_args *payload = g_new0(struct canvas_op_args, 1);
	payload->destroy_fn = g_free;
	payload->op = op;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { g_free(payload); return; }
	args->layer_hook       = canvas_op_hook;
	args->user             = payload;
	args->description      = g_strdup(desc);
	args->invalidate_flags = FLIS_INV_ALL;
	if (!start_in_new_thread(generic_layer_worker, args))
		free_generic_layer_args(args);   /* busy refusal: nothing ran */
}

static void on_canvas_fit_click(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct canvas_dialog *cd = ud;
	dispatch_canvas_op(siril_toggle_get_active(cd->include_invisible) ? CANVAS_FIT_ALL : CANVAS_FIT,
	                   _("Fit canvas to layers"));
}

/* Rotation is now staged into pending_angle and previewed live; the
 * quick-rotate buttons increment the pending angle, the spinner edits
 * it directly, and dragging the rotation handle drives it from the
 * drawing area.  Apply commits via flis_canvas_rotate. */
static void canvas_dialog_bump_angle(struct canvas_dialog *cd, double delta) {
	cd->pending_angle += delta;
	while (cd->pending_angle >  180.0) cd->pending_angle -= 360.0;
	while (cd->pending_angle <= -180.0) cd->pending_angle += 360.0;
	canvas_dialog_sync_angle_from_pending(cd);
	if (cd->preview_da) gtk_widget_queue_draw(cd->preview_da);
}
static void on_canvas_rotate_minus_90(GtkButton *b, gpointer ud) { (void)b; canvas_dialog_bump_angle(ud,  -90.0); }
static void on_canvas_rotate_180     (GtkButton *b, gpointer ud) { (void)b; canvas_dialog_bump_angle(ud, 180.0); }
static void on_canvas_rotate_plus_90 (GtkButton *b, gpointer ud) { (void)b; canvas_dialog_bump_angle(ud,  90.0); }

static void on_canvas_angle_spin_changed(GtkSpinButton *sb, gpointer ud) {
	struct canvas_dialog *cd = ud;
	(void)sb;
	if (cd->syncing_spins) return;
	cd->pending_angle = gtk_spin_button_get_value(GTK_SPIN_BUTTON(cd->spin_angle));
	if (cd->preview_da) gtk_widget_queue_draw(cd->preview_da);
}

static void on_canvas_mirrorx_click(GtkButton *btn, gpointer ud) {
	(void)btn; (void)ud;
	dispatch_canvas_op(CANVAS_MIRROR_X, _("Mirror canvas X"));
}
static void on_canvas_mirrory_click(GtkButton *btn, gpointer ud) {
	(void)btn; (void)ud;
	dispatch_canvas_op(CANVAS_MIRROR_Y, _("Mirror canvas Y"));
}

static void on_canvas_dialog_close(GtkButton *btn, gpointer ud) {
	(void)btn;
	struct canvas_dialog *cd = ud;
	/* cd ownership transfers to the window's "destroy" signal handler
	 * (canvas_dialog_window_destroyed), which clears the global pointer
	 * and frees the struct.  Just trigger the destroy here so X-button
	 * close and Close-button close take the same path. */
	gtk_window_destroy(GTK_WINDOW(cd->window));
}

/* Window-destroy hook.  Fires for any reason the dialog window goes
 * away (Close button, title-bar X, programmatic destroy).  Clears the
 * singleton pointer so future external refreshes know there's no
 * dialog to repaint, and frees the struct. */
static void canvas_dialog_window_destroyed(GtkWidget *win, gpointer ud) {
	(void)win;
	struct canvas_dialog *cd = ud;
	if (g_canvas_dialog == cd) g_canvas_dialog = NULL;
	g_free(cd);
}

/* External refresh entry point.  When FLIS state changes underneath
 * the dialog (e.g. undo / redo reverts a canvas op), reset the pending
 * preview to match the now-current canvas dims, resync the spinners,
 * and queue a redraw of the preview drawing area.  No-op when the
 * dialog isn't open. */
static void canvas_dialog_refresh_external(void) {
	struct canvas_dialog *cd = g_canvas_dialog;
	if (!cd || !is_current_image_flis()) return;
	canvas_dialog_reset_pending(cd);
	cd->syncing_spins = TRUE;
	if (cd->spin_w)
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_w),
		                          (double)cd->pending_cw);
	if (cd->spin_h)
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_h),
		                          (double)cd->pending_ch);
	if (cd->spin_angle)
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_angle), 0.0);
	cd->syncing_spins = FALSE;
	canvas_dialog_refresh_current(cd);
	if (cd->preview_da)
		gtk_widget_queue_draw(cd->preview_da);
}

/* Small helper to wrap a labelled section in a frame.  Keeps the
 * dialog layout compact while making each operation visually
 * distinct. */
static GtkWidget *canvas_section(const char *title, GtkWidget *body) {
	GtkWidget *frame = gtk_frame_new(title);
	gtk_widget_set_margin_start (body, 6);
	gtk_widget_set_margin_end   (body, 6);
	gtk_widget_set_margin_top   (body, 4);
	gtk_widget_set_margin_bottom(body, 4);
	gtk_frame_set_child(GTK_FRAME(frame), body);
	return frame;
}

static void on_canvas_clicked(GtkButton *b, gpointer u) {
	(void)b; (void)u;
	if (!is_current_image_flis()) {
		siril_log_message(_("FLIS: Canvas properties — current image is not a FLIS\n"));
		return;
	}
	if (g_canvas_dialog) {
		/* Already open — bring it forward instead of opening a second
		 * one (which would race against the singleton refresh path). */
		gtk_window_present(GTK_WINDOW(g_canvas_dialog->window));
		return;
	}

	struct canvas_dialog *cd = g_new0(struct canvas_dialog, 1);
	cd->view_scale = 1.0;
	g_canvas_dialog = cd;
	cd->window = gtk_window_new();
	g_signal_connect(cd->window, "destroy",
	                 G_CALLBACK(canvas_dialog_window_destroyed), cd);
	gtk_window_set_title(GTK_WINDOW(cd->window), _("Canvas properties"));
	gtk_window_set_transient_for(GTK_WINDOW(cd->window),
	                             GTK_WINDOW(g_panel->window));
	gtk_window_set_default_size(GTK_WINDOW(cd->window), 380, -1);

	GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	gtk_widget_set_margin_start (vbox, 10);
	gtk_widget_set_margin_end   (vbox, 10);
	gtk_widget_set_margin_top   (vbox, 10);
	gtk_widget_set_margin_bottom(vbox, 10);
	gtk_window_set_child(GTK_WINDOW(cd->window), vbox);

	cd->current_label = gtk_label_new(NULL);
	gtk_label_set_xalign(GTK_LABEL(cd->current_label), 0.0f);
	gtk_widget_add_css_class(cd->current_label, "dim-label");
	canvas_dialog_refresh_current(cd);
	gtk_box_append(GTK_BOX(vbox), cd->current_label);

	/* Resize section: interactive preview + numeric controls.  The
	 * drawingarea shows the canvas frame (yellow) over light-grey layer
	 * outlines; drag inside the frame to reposition the canvas relative
	 * to the layers, drag a handle to resize.  Numeric W/H spinners
	 * mirror the frame.  Layers visually stay put; the net shift is
	 * applied to every layer's position when Apply is pressed. */
	canvas_dialog_reset_pending(cd);
	{
		GtkWidget *vb = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);

		cd->preview_da = gtk_drawing_area_new();
		gtk_widget_set_size_request(cd->preview_da, 320, 200);
		gtk_widget_set_hexpand(cd->preview_da, TRUE);
		gtk_drawing_area_set_draw_func(GTK_DRAWING_AREA(cd->preview_da),
		    on_canvas_preview_draw, cd, NULL);
		GtkGesture *drag = gtk_gesture_drag_new();
		gtk_widget_add_controller(cd->preview_da, GTK_EVENT_CONTROLLER(drag));
		g_signal_connect(drag, "drag-begin",
		                 G_CALLBACK(on_canvas_preview_drag_begin),  cd);
		g_signal_connect(drag, "drag-update",
		                 G_CALLBACK(on_canvas_preview_drag_update), cd);
		g_signal_connect(drag, "drag-end",
		                 G_CALLBACK(on_canvas_preview_drag_end),    cd);
		gtk_box_append(GTK_BOX(vb), cd->preview_da);

		GtkWidget *row = gtk_grid_new();
		gtk_grid_set_row_spacing   (GTK_GRID(row), 4);
		gtk_grid_set_column_spacing(GTK_GRID(row), 6);
		gtk_grid_attach(GTK_GRID(row), gtk_label_new(_("Width")),  0, 0, 1, 1);
		cd->spin_w = gtk_spin_button_new_with_range(1, 100000, 1);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_w), (double)cd->pending_cw);
		gtk_grid_attach(GTK_GRID(row), cd->spin_w,                 1, 0, 1, 1);
		gtk_grid_attach(GTK_GRID(row), gtk_label_new(_("Height")), 2, 0, 1, 1);
		cd->spin_h = gtk_spin_button_new_with_range(1, 100000, 1);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_h), (double)cd->pending_ch);
		gtk_grid_attach(GTK_GRID(row), cd->spin_h,                 3, 0, 1, 1);
		g_signal_connect(cd->spin_w, "value-changed",
		                 G_CALLBACK(on_canvas_size_spin_changed), cd);
		g_signal_connect(cd->spin_h, "value-changed",
		                 G_CALLBACK(on_canvas_size_spin_changed), cd);
		gtk_box_append(GTK_BOX(vb), row);

		gtk_box_append(GTK_BOX(vbox),
		    canvas_section(_("Canvas size & position"), vb));
	}

	/* Fit-to-layers section */
	{
		GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
		cd->include_invisible = gtk_check_button_new_with_label(
		    _("Include hidden layers"));
		GtkWidget *btn_fit = gtk_button_new_with_label(_("Fit"));
		gtk_widget_set_hexpand(cd->include_invisible, TRUE);
		gtk_widget_set_halign(btn_fit, GTK_ALIGN_END);
		gtk_box_append(GTK_BOX(row), cd->include_invisible);
		gtk_box_append(GTK_BOX(row), btn_fit);
		g_signal_connect(btn_fit, "clicked",
		                 G_CALLBACK(on_canvas_fit_click), cd);
		gtk_box_append(GTK_BOX(vbox),
		    canvas_section(_("Fit canvas to layers"), row));
	}

	/* Rotate section */
	{
		GtkWidget *vb = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
		GtkWidget *quick = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
		GtkWidget *b_m90 = gtk_button_new_with_label("−90°");
		GtkWidget *b_180 = gtk_button_new_with_label("180°");
		GtkWidget *b_p90 = gtk_button_new_with_label("+90°");
		gtk_box_append(GTK_BOX(quick), b_m90);
		gtk_box_append(GTK_BOX(quick), b_180);
		gtk_box_append(GTK_BOX(quick), b_p90);
		gtk_box_append(GTK_BOX(vb), quick);

		GtkWidget *free_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
		gtk_box_append(GTK_BOX(free_row), gtk_label_new(_("Angle")));
		cd->spin_angle = gtk_spin_button_new_with_range(-180.0, 180.0, 1.0);
		gtk_spin_button_set_digits(GTK_SPIN_BUTTON(cd->spin_angle), 2);
		gtk_spin_button_set_value(GTK_SPIN_BUTTON(cd->spin_angle), 0.0);
		gtk_widget_set_hexpand(cd->spin_angle, TRUE);
		gtk_box_append(GTK_BOX(free_row), cd->spin_angle);
		gtk_box_append(GTK_BOX(vb), free_row);

		g_signal_connect(b_m90, "clicked", G_CALLBACK(on_canvas_rotate_minus_90), cd);
		g_signal_connect(b_180, "clicked", G_CALLBACK(on_canvas_rotate_180),      cd);
		g_signal_connect(b_p90, "clicked", G_CALLBACK(on_canvas_rotate_plus_90),  cd);
		g_signal_connect(cd->spin_angle, "value-changed",
		                 G_CALLBACK(on_canvas_angle_spin_changed), cd);
		gtk_box_append(GTK_BOX(vbox),
		    canvas_section(_("Rotate canvas"), vb));
	}

	/* Mirror section */
	{
		GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
		GtkWidget *btn_h = gtk_button_new_with_label(_("Flip horizontal"));
		GtkWidget *btn_v = gtk_button_new_with_label(_("Flip vertical"));
		gtk_box_append(GTK_BOX(row), btn_h);
		gtk_box_append(GTK_BOX(row), btn_v);
		g_signal_connect(btn_h, "clicked", G_CALLBACK(on_canvas_mirrory_click), cd);
		g_signal_connect(btn_v, "clicked", G_CALLBACK(on_canvas_mirrorx_click), cd);
		gtk_box_append(GTK_BOX(vbox),
		    canvas_section(_("Mirror canvas"), row));
	}

	/* Note + Apply + Close.  Apply commits the staged resize and the
	 * staged rotation together as one undo entry; Close is destructive
	 * for whatever's still in the preview. */
	GtkWidget *note = gtk_label_new(_(
	    "Resize / position changes update layer offsets only.  Rotation "
	    "is a full-pixel operation: every layer's pixel data is "
	    "resampled and its position updated together so the composition "
	    "stays coherent.  Repeated rotations are lossy due to "
	    "resampling — undo to revert."));
	gtk_label_set_wrap(GTK_LABEL(note), TRUE);
	gtk_label_set_max_width_chars(GTK_LABEL(note), 50);
	gtk_widget_add_css_class(note, "dim-label");
	gtk_box_append(GTK_BOX(vbox), note);

	GtkWidget *action_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	gtk_widget_set_halign(action_row, GTK_ALIGN_END);
	GtkWidget *apply_btn = gtk_button_new_with_label(_("Apply"));
	GtkWidget *close_btn = gtk_button_new_with_label(_("Close"));
	gtk_box_append(GTK_BOX(action_row), apply_btn);
	gtk_box_append(GTK_BOX(action_row), close_btn);
	gtk_box_append(GTK_BOX(vbox), action_row);
	g_signal_connect(apply_btn, "clicked",
	                 G_CALLBACK(on_canvas_apply_click), cd);
	g_signal_connect(close_btn, "clicked",
	                 G_CALLBACK(on_canvas_dialog_close), cd);

	gtk_window_present(GTK_WINDOW(cd->window));
}
