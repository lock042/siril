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

/*
 * GTK-backed implementations of the SirilGuiInterface vtable.
 *
 * Compiled only in GUI builds (listed under src_files_gui in meson.build).
 * main.c calls siril_register_gui_iface() after load_ui_files() to replace
 * the no-op stubs from gui_iface_stubs.c with these implementations.
 */

#include <gtk/gtk.h>

#include "algos/background_extraction.h"
#include "algos/ccd-inspector.h"
#include "algos/siril_wcs.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/processing.h"
#include "core/proto.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/ccd-inspector.h"
#include "gui-gtk4/curves.h"
#include "gui-gtk4/cut.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/geometry.h"
#include "gui-gtk4/gui_state.h"
#include "gui-gtk4/histogram.h"
#include "gui-gtk4/histogram_utils.h"
#include "gui-gtk4/icc_profile.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/image_interactions.h"
#include "gui-gtk4/keywords_tree.h"
#include "gui-gtk4/masks_gui.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/mpp_shift_viewer.h"
#include "gui-gtk4/open_dialog.h"
#include "gui-gtk4/photometric_cc.h"
#include "gui-gtk4/plot.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/PSF_list.h"
#include "gui-gtk4/registration.h"
#include "gui-gtk4/registration_preview.h"
#include "gui-gtk4/remixer.h"
#include "gui-gtk4/script_console.h"
#include "gui-gtk4/script_menu.h"
#include "gui-gtk4/sequence_list.h"
#include "gui-gtk4/siril-window.h"
#include "gui-gtk4/siril_actions.h"
#include "gui-gtk4/siril_plot.h"
#include "gui-gtk4/siril_preview.h"
#include "gui-gtk4/stacking.h"
#include "gui-gtk4/user_polygons.h"
#include "gui-gtk4/utils.h"
#include "gui-gtk4/wavelets.h"
#include "io/annotation_catalogues.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "livestacking/gui.h"

/* ── Main-thread dispatch helpers ────────────────────────────────────────────
 *
 * Script and python-bridge commands execute on worker threads (the python
 * connection worker, the script thread), and several core paths call into
 * this vtable from processing threads.  GTK/cairo/pixman are main-thread-only:
 * touching a widget from a worker corrupts pixman's shared state and crashes
 * (SIGBUS/SIGSEGV under pixman_op / composite, see the process_save →
 * display_filename → gtk_label_set_text crash reports).  Every impl that
 * touches GTK must therefore dispatch: asynchronously via gui_function() for
 * fire-and-forget display updates, or synchronously via
 * execute_idle_and_wait_for_it() when the caller needs a result or relies on
 * the update completing before it continues.  Both helpers run the callback
 * directly when already on the main thread, so main-thread callers are
 * unaffected. */

/* Idle trampoline for void(void) GUI helpers: the target function pointer
 * travels through the gpointer (GLib guarantees function pointers round-trip
 * through gpointer — GModule relies on it). */
static gboolean run_void_gui_helper(gpointer func) {
	((void (*)(void)) func)();
	return FALSE;
}

/* Run a void(void) GUI helper now if on the main thread, else as an idle. */
static void dispatch_void_gui_helper(void (*func)(void)) {
	gui_function(run_void_gui_helper, (gpointer) func);
}

static gboolean in_main_thread(void) {
	return g_main_context_is_owner(g_main_context_default());
}

/* ── Group A: Progress ───────────────────────────────────────────────────── */

static void impl_set_progress(double fraction, const char *msg) {
	set_progress_bar_data(msg, fraction);
}

static void impl_set_busy(gboolean busy) {
	set_cursor_waiting(busy);
}

/* ── Group B: Logging ────────────────────────────────────────────────────── */

static void impl_log_message(const char *msg, const char *color) {
	gui_log_message(msg, color);
}

/* ── Group C: Dialogs ────────────────────────────────────────────────────── */

static GtkMessageType to_gtk_msg_type(SirilMessageType type) {
	switch (type) {
		case SIRIL_MSG_WARNING:  return GTK_MESSAGE_WARNING;
		case SIRIL_MSG_ERROR:    return GTK_MESSAGE_ERROR;
		case SIRIL_MSG_QUESTION: return GTK_MESSAGE_QUESTION;
		default:                 return GTK_MESSAGE_INFO;
	}
}

static void impl_message_dialog(SirilMessageType type, const char *title,
                                const char *text) {
	queue_message_dialog(to_gtk_msg_type(type), title, text);
}

static void impl_message_dialog_modal(SirilMessageType type, const char *title,
                                      const char *text) {
	/* callable from worker threads (python bridge): blocks until the user
	 * dismisses the dialog, mirroring the confirm_dialog_async pattern */
	siril_message_dialog_modal(to_gtk_msg_type(type), (gchar *)title, (gchar *)text);
}

static gboolean impl_confirm_dialog(const char *title, const char *msg,
                                    const char *button_accept) {
	/* callable from worker threads (python bridge, icc command handlers):
	 * the _async variant runs the dialog in a main-thread idle and blocks
	 * until answered; it runs directly when already on the main thread */
	return siril_confirm_dialog_async((gchar *)title, (gchar *)msg,
	                                  (gchar *)button_accept);
}

struct avi_bayer_dialog_args {
	const char *title, *msg, *button_accept;
	int *avi_bayer_pattern;
	gboolean result;
};

static gboolean confirm_dialog_with_avi_bayer_idle(gpointer p) {
	struct avi_bayer_dialog_args *args = p;
	args->result = siril_confirm_dialog_with_avi_bayer((gchar *)args->title,
			(gchar *)args->msg, (gchar *)args->button_accept,
			args->avi_bayer_pattern);
	return FALSE;
}

static gboolean impl_confirm_dialog_with_avi_bayer(const char *title,
		const char *msg, const char *button_accept, int *avi_bayer_pattern) {
	/* reachable from the script/python worker via sequence loading */
	struct avi_bayer_dialog_args args = { title, msg, button_accept,
		avi_bayer_pattern, FALSE };
	execute_idle_and_wait_for_it(confirm_dialog_with_avi_bayer_idle, &args);
	return args.result;
}

static void impl_open_dialog(const char *id) {
	siril_open_dialog((gchar *)id);
}

static void impl_close_dialog(const char *id) {
	siril_close_dialog((gchar *)id);
}

static gboolean impl_is_dialog_open(void) {
	return is_an_image_processing_dialog_opened();
}

/* ── Group D: Image display ──────────────────────────────────────────────── */

static void impl_redraw_image(SirilRedrawType remap) {
	/* redraw() ends in gtk_widget_queue_draw and must stay on the main
	 * thread; worker callers (visu/register/show commands, python polygon
	 * handler) get the queued equivalent */
	if (in_main_thread())
		redraw((remap_type)remap);
	else
		queue_redraw((remap_type)remap);
}

static void impl_redraw_image_async(SirilRedrawType remap) {
	queue_redraw((remap_type)remap);
}

static void impl_redraw_image_sync(SirilRedrawType remap) {
	queue_redraw_and_wait_for_it((remap_type)remap);
}

static gboolean delete_selected_area_idle(gpointer p) {
	delete_selected_area();
	return FALSE;
}

static void impl_delete_selection(void) {
	/* synchronous: worker callers (upscaling, 3stars, fft, boxselect)
	 * continue on the assumption that com.selection is already cleared,
	 * and the ROI-auto branch inside ends in redraw() */
	execute_idle_and_wait_for_it(delete_selected_area_idle, NULL);
}

static void impl_queue_redraw_mask(gboolean remap_tints) {
	queue_redraw_mask(remap_tints);
}

/* ── Groups E, F: no-op placeholders (filled in by 6.1/6.2 impls below) ── */

static void impl_set_suppress_redraws(gboolean suppress);   /* defined below */

/* Called after stacking completes successfully on the GTK main thread.
 * Consolidates all display-state update calls that were previously scattered
 * through end_stacking() in stacking.c. */
static void impl_on_stack_complete(void) {
	clear_stars_list(TRUE);
	initialize_display_mode();
	sliders_mode_set_state(gui.sliders);
	/* Writer lock: this section reads gfit (set_cutoff_sliders_max_values()
	 * reads gfit->type/orig_bitpix) and also writes it (the hi/lo assignment).
	 * The lock must be acquired and released as a writer on both counts -
	 * mixing reader_lock with writer_unlock corrupts the lock on platforms
	 * where the two unlock primitives differ (e.g. Windows SRWLOCK).
	 * Quiesce the materialise pool first — the freshly stacked result may
	 * already have the pool churning reader-locked tile fills, which would
	 * starve this writer (writer-starvation protocol, counting suppression). */
	impl_set_suppress_redraws(TRUE);
	g_rw_lock_writer_lock(&gfit->rwlock);
	display_filename();
	gui_function(set_precision_switch, NULL);
	set_cutoff_sliders_max_values();
	/* Derive the display range from the result image rather than persisting
	 * the previous image's gui.hi/gui.lo. After an 8-bit -> 16-bit stack the
	 * old values are stale (e.g. hi=255 on a 0-65535 result, so the image
	 * shows white). Passing a non-USER mode forces init_layers_hi_and_lo_values
	 * to recompute even when the sliders were left in USER mode by a manual
	 * stretch: MIPSLOHI uses the result's hi/lo keywords, falling back to
	 * MINMAX when they are absent. The recomputed gui.hi/gui.lo are then
	 * persisted to the result's keywords. */
	init_layers_hi_and_lo_values(MIPSLOHI);
	gfit->keywords.hi = gui.hi;
	gfit->keywords.lo = gui.lo;
	g_rw_lock_writer_unlock(&gfit->rwlock);
	impl_set_suppress_redraws(FALSE);
	gfit_modified_update_gui();
	set_display_mode();
	gui_function(update_MenuItem, NULL);
	/* Refresh notebook tab visibility for the result's channel count —
	 * a Bayer-drizzle stack turns a mono Bayer SER sequence into a
	 * 3-channel result, so the R/G/B/RGB tabs need to be re-shown
	 * (otherwise the RGB result keeps displaying through the mono viewport). */
	gui_function(close_tab, NULL);
	gui_function(init_right_tab, NULL);
	/* The worker's notify_gfit_data_modified() remapped the Cairo buffers
	 * while gui.hi was still the previous image's (stale) value, and
	 * REDRAW_ALL no longer remaps (post REMAP_ALL->REDRAW_ALL rename). Re-remap
	 * now that init_layers_hi_and_lo_values() has set the correct range,
	 * otherwise the first paint shows white until the user nudges a slider. */
	if (g_rw_lock_reader_trylock(&gfit->rwlock)) {
		remap_all();
		g_rw_lock_reader_unlock(&gfit->rwlock);
	}
	redraw(REDRAW_ALL);
	gui_function(redraw_previews, NULL);
	sequence_list_change_current();
	update_stack_interface(TRUE);
}

static void impl_update_sequences_list(const char *seqname) {
	update_sequences_list(seqname);
}

/* ── Group F: Panel / tab switching ─────────────────────────────────────── */

static void impl_show_panel(const char *panel_name, gboolean visible) {
	if (g_strcmp0(panel_name, "output_logs") == 0) {
		if (visible)
			control_window_switch_to_tab(OUTPUT_LOGS);
		return;
	}
	(void)visible;
}

static void impl_script_widgets_enable(gboolean enable) {
	script_widgets_enable(enable);
}

static void impl_set_seq_browser_active(gboolean active) {
	gui_function(set_seq_browser_active, GINT_TO_POINTER(active));
}

/* ── Group G: Misc GUI state ─────────────────────────────────────────────── */

static void impl_update_status_bar(void) {
	gui_function(update_zoom_label_idle, NULL);
}

static void impl_update_menu_state(void) {
	gui_function(update_MenuItem, NULL);
}

static gboolean set_display_mode_menu_sensitive_idle(gpointer p) {
	gtk_widget_set_sensitive(
		GTK_WIDGET(gtk_builder_get_object(gui.builder, "menu_display_button")),
		GPOINTER_TO_INT(p));
	return FALSE;
}

/* Suppression is COUNTING: several independent sections bracket
 * gfit-writer-lock acquisitions with suppress(TRUE)/suppress(FALSE) to
 * quiesce the lazy-tile materialise pool (GRWLock has no writer
 * preference, so an unquiesced writer starves behind the pool's
 * back-to-back reader-locked tile fills on a large image).  Those
 * sections nest — e.g. a preview hook inside the generic worker's
 * swap-path suppression — so a plain boolean would be cleared by the
 * inner section's exit.  The visible flag the pool workers poll
 * (gui.suppress_drawarea_redraw) flips only on 0↔1 transitions. */
static gint suppress_redraw_count = 0;

static void impl_set_suppress_redraws(gboolean suppress) {
	if (suppress) {
		if (g_atomic_int_add(&suppress_redraw_count, 1) == 0) {
			g_atomic_int_set(&gui.suppress_drawarea_redraw, 1);
			siril_add_idle(set_display_mode_menu_sensitive_idle, GINT_TO_POINTER(FALSE));
		}
	} else {
		gint prev = g_atomic_int_add(&suppress_redraw_count, -1);
		if (prev <= 0) {
			/* Unbalanced release — repair and complain rather than
			 * leaving the count negative (which would make the next
			 * suppress(TRUE) a no-op and re-expose the starvation). */
			g_atomic_int_set(&suppress_redraw_count, 0);
			siril_log_debug("unbalanced set_suppress_redraws(FALSE)\n");
		}
		if (prev == 1) {
			g_atomic_int_set(&gui.suppress_drawarea_redraw, 0);
			/* Symmetrically re-enable the display-mode menu: the matching
			 * re-enable in end_gfit_operation() does not run for every op
			 * that suppressed redraws (e.g. a command with argfit == gfit but
			 * command_updates_gfit == FALSE completes via end_generic_image()),
			 * which would otherwise leave the menu permanently insensitive. */
			siril_add_idle(set_display_mode_menu_sensitive_idle, GINT_TO_POINTER(TRUE));
		}
	}
}

static gboolean impl_get_suppress_redraws(void) {
	return g_atomic_int_get(&gui.suppress_drawarea_redraw) != 0;
}

extern void materialise_pool_drain(void);  /* image_display.c */

static void impl_drain_tile_workers(void) {
	materialise_pool_drain();
}

/* ── Group H: Geometry / ROI / Mask state ────────────────────────────────── */

static gboolean clear_roi_idle(gpointer p) {
	on_clear_roi();
	return FALSE;
}

/* Synchronous: geometry ops (rotate/mirror/crop) clear the ROI before
 * mutating gfit, so the ROI must not outlive the old geometry; on_clear_roi
 * also ends in redraw() which is main-thread-only. */
static void clear_roi_threadsafe(void) {
	execute_idle_and_wait_for_it(clear_roi_idle, NULL);
}

static void impl_on_geometry_changed(void) {
	clear_roi_threadsafe();
}

static void impl_on_mask_state_changed(void) {
	show_or_hide_mask_tab();
}

static void impl_on_crop_complete(void) {
	gui_function(crop_gui_updates, NULL);
}

/* ── Group I: Statistics ─────────────────────────────────────────────────── */

static void impl_on_stats_ready(void) {
	computeStat();
	siril_open_dialog("StatWindow");
}

static void impl_curves_reset_after_undo(void) {
	curves_reset_after_undo();
}

/* ── Group J: Photometry ─────────────────────────────────────────────────── */

static void impl_on_photometry_changed(void) {
	drawPlot();
	notify_new_photometry();
	redraw(REDRAW_OVERLAY);
}

static void impl_show_siril_plot(gpointer spl_data) {
	siril_add_pythonsafe_idle(create_new_siril_plot_window, spl_data);
}

static void impl_show_siril_plot_group(gpointer group) {
	siril_add_pythonsafe_idle(create_new_siril_plot_group_window, group);
}

/* ── Group M: Thread utilities ───────────────────────────────────────────── */

static void impl_execute_idle_sync(GSourceFunc func, gpointer data) {
	execute_idle_and_wait_for_it(func, data);
}

static GPid impl_select_child_process(GSList *children) {
	return show_child_process_selection_dialog(children);
}

/* ── Steps 6.1–6.4: sequence / image / command / console slots ──────────── */

/* Helper: free the sequence comboboxreglayer before closing a sequence. */
static void free_cbbt_layers(void) {
	GtkDropDown *cbbt = GTK_DROP_DOWN(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "comboboxreglayer")));
	siril_drop_down_clear_strings(cbbt);
}

/* Helper: fill the AVI-export size fields from the current sequence. */
static void fillSeqAviExport(void) {
	char width[6], height[6];
	GtkEntry *heightEntry = GTK_ENTRY(GTK_WIDGET(gtk_builder_get_object(gui.builder, "entryAviHeight")));
	GtkEntry *widthEntry  = GTK_ENTRY(GTK_WIDGET(gtk_builder_get_object(gui.builder, "entryAviWidth")));
	g_snprintf(width,  sizeof(width),  "%d", com.seq.rx);
	g_snprintf(height, sizeof(height), "%d", com.seq.ry);
	gtk_editable_set_text(GTK_EDITABLE(widthEntry), width);
	gtk_editable_set_text(GTK_EDITABLE(heightEntry), height);
	if (com.seq.type == SEQ_SER && com.seq.ser_file) {
		GtkEntry *fpsEntry = GTK_ENTRY(GTK_WIDGET(gtk_builder_get_object(gui.builder, "entryAviFps")));
		char fps[7];
		if (com.seq.ser_file->fps <= 0.0)
			g_snprintf(fps, sizeof(fps), "25.000");
		else
			g_snprintf(fps, sizeof(fps), "%2.3lf", com.seq.ser_file->fps);
		gtk_editable_set_text(GTK_EDITABLE(fpsEntry), fps);
	}
}

/* GTK idle: update all GUI widgets after a sequence is opened. */
static gboolean set_seq_gui(gpointer user_data) {
	sequence *seq = (sequence *) user_data;
	init_layers_hi_and_lo_values(MIPSLOHI);
	set_cutoff_sliders_max_values();
	set_cutoff_sliders_values();
	int layer = set_layers_for_registration();
	update_seqlist(layer);
	fill_sequence_list(seq, max(layer, 0), FALSE);
	set_output_filename_to_sequence_name();
	sliders_mode_set_state(gui.sliders);
	initialize_display_mode();
	update_zoom_label();
	reset_plot();
	reset_3stars();
	set_display_mode();
	display_filename();
	gui_function(set_precision_switch, NULL);
	adjust_refimage(seq->current);
	update_prepro_interface(seq->type == SEQ_REGULAR ||
	                        seq->type == SEQ_FITSEQ ||
	                        seq->type == SEQ_SER);
	update_reg_interface(FALSE);
	update_stack_interface(FALSE);
	adjust_reginfo();
	update_gfit_histogram_if_needed();
	adjust_sellabel();
	fillSeqAviExport();
	update_MenuItem(NULL);
	set_GUI_CAMERA();
	mpp_update_edit_button_sensitivity();         /* sidecar auto-load may have populated com.mpp_run */
	mpp_sync_widgets_from_cached_run();           /* reflect a loaded sidecar's AP-placement settings */
	mpp_shift_viewer_update_button_sensitivity();
	gui_function(close_tab, NULL);
	gui_function(init_right_tab, NULL);
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	drawPlot();
	return FALSE;
}

/* GTK idle: clean up GUI state when a sequence is closed. */
static gboolean close_sequence_idle(gpointer data) {
	free_cbbt_layers();
	clear_sequence_list();
	clear_stars_list(TRUE);
	reset_3stars();
	clear_previews();
	free_reference_image();
	update_stack_interface(TRUE);
	adjust_sellabel();
	update_seqlist(-1);
	initialize_cut_struct(&gui.cut);
	reset_cut_gui(NULL);
	mpp_update_edit_button_sensitivity();   /* MPP run was cleared in close_sequence */
	mpp_shift_viewer_update_button_sensitivity();
	if (!data) {
		GtkDropDown *seqcombo = GTK_DROP_DOWN(GTK_WIDGET(
			gtk_builder_get_object(gui.builder, "sequence_list_combobox")));
		/* A GtkDropDown cannot show an empty selection, so reflect "no sequence
		 * loaded" by selecting the "(None)" entry (inserting it first if the
		 * drop-down does not already carry it). */
		g_signal_handlers_block_by_func(seqcombo, on_seqproc_entry_changed, NULL);
		siril_drop_down_prepend_none(seqcombo);
		gtk_drop_down_set_selected(seqcombo, 0);
		g_signal_handlers_unblock_by_func(seqcombo, on_seqproc_entry_changed, NULL);
	}
	return FALSE;
}

/* GTK idle: populate the sequence selector with a single entry. */
static gboolean populate_seqcombo(gpointer user_data) {
	const gchar *realname = (const gchar *) user_data;
	control_window_switch_to_tab(IMAGE_SEQ);
	GtkDropDown *combo = GTK_DROP_DOWN(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "sequence_list_combobox")));
	/* Block "notify::selected" across the whole rebuild: emptying the model and
	 * appending "(None)" at position 0 makes GtkDropDown's autoselect snap the
	 * selection to that entry and emit the signal. If the handler were live it
	 * would read "(None)" and immediately close the sequence we just opened.
	 * Only the explicit set_selected(1) below should stand. */
	g_signal_handlers_block_by_func(GTK_DROP_DOWN(combo),
		on_seqproc_entry_changed, NULL);
	siril_drop_down_clear_strings(combo);
	/* keep "(None)" at position 0 for consistency with the sequence search; the
	 * opened sequence sits at position 1 and is the selected one. */
	siril_drop_down_append_text(combo, siril_seqlist_none_text());
	gchar *rname = g_path_get_basename(realname);
	siril_drop_down_append_text(combo, rname);
	gtk_drop_down_set_selected(GTK_DROP_DOWN(combo), 1);
	g_signal_handlers_unblock_by_func(GTK_DROP_DOWN(combo),
		on_seqproc_entry_changed, NULL);
	g_free(rname);
	return FALSE;
}

static void impl_on_sequence_opened(void) {
	if (g_main_context_is_owner(g_main_context_default()))
		set_seq_gui(&com.seq);
	else
		execute_idle_and_wait_for_it(set_seq_gui, &com.seq);
}

static void impl_on_sequence_closed(gboolean loading_next) {
	if (g_main_context_is_owner(g_main_context_default()))
		close_sequence_idle(GINT_TO_POINTER(loading_next));
	else
		execute_idle_and_wait_for_it(close_sequence_idle,
		                             GINT_TO_POINTER(loading_next));
}

static gboolean sequence_frame_refused_idle(gpointer p) {
	int index = GPOINTER_TO_INT(p);
	if (!sequence_is_loaded() || index >= com.seq.number)
		return FALSE;
	sequence_list_frame_refused(index);
	adjust_refimage(com.seq.current);
	update_reg_interface(FALSE);
	update_stack_interface(FALSE);
	adjust_sellabel();
	drawPlot();
	redraw(REDRAW_OVERLAY);
	return FALSE;
}

/* This can come from the selection-changed signal of the sequence list, which must not
 * change the selection itself. The priority is for the list to be right before the
 * next click. */
static void impl_on_sequence_frame_refused(int index) {
	g_idle_add_full(G_PRIORITY_HIGH, sequence_frame_refused_idle, GINT_TO_POINTER(index), NULL);
}

static void impl_populate_seq_combo(const char *realname) {
	gui_function(populate_seqcombo, (gpointer)realname);
}

/* Changes each time an image is closed */
static guint document_serial = 0;

guint get_document_serial(void) {
	return document_serial;
}

/* GTK idle: free_image_data_gui — moved from io/single_image.c */
static gboolean free_image_data_gui(gpointer p) {
	disable_iso12646_conditions(TRUE, FALSE, FALSE);
	clear_user_polygons();
	delete_selected_area();
	reset_plot();
	document_serial++;
	siril_close_preview_dialogs();
	remixer_image_closed();
	display_filename();
	update_zoom_label();
	update_display_fwhm();
	adjust_sellabel();
	gui_function(update_MenuItem, NULL);
	reset_3stars();
	gui_function(close_tab, NULL);

	GtkDropDown *binning = GTK_DROP_DOWN(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "combobinning")));
	GtkEntry *focal_entry  = GTK_ENTRY(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "focal_entry")));
	GtkEntry *pitchX_entry = GTK_ENTRY(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "pitchX_entry")));
	GtkEntry *pitchY_entry = GTK_ENTRY(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "pitchY_entry")));
	g_signal_handlers_block_by_func(focal_entry,  on_focal_entry_changed,  NULL);
	g_signal_handlers_block_by_func(pitchX_entry, on_pitchX_entry_changed, NULL);
	g_signal_handlers_block_by_func(pitchY_entry, on_pitchY_entry_changed, NULL);
	g_signal_handlers_block_by_func(binning,       on_combobinning_changed, NULL);

	clear_stars_list(TRUE);
	clear_backup();
	clear_sampling_setting_box();
	sample_mutex_lock();
	free_background_sample_list(com.grad_samples);
	com.grad_samples = NULL;
	sample_mutex_unlock();
	cleanup_annotation_catalogues(TRUE);
	reset_display_offset();
	reset_menu_toggle_button();
	reset_zoom_default();
	free(gui.qphot);
	gui.qphot = NULL;
	gui.show_wcs_disto = FALSE;
	clear_sensor_tilt();

	g_signal_handlers_unblock_by_func(focal_entry,  on_focal_entry_changed,  NULL);
	g_signal_handlers_unblock_by_func(pitchX_entry, on_pitchX_entry_changed, NULL);
	g_signal_handlers_unblock_by_func(pitchY_entry, on_pitchY_entry_changed, NULL);
	g_signal_handlers_unblock_by_func(binning,       on_combobinning_changed, NULL);
	siril_log_debug("free_image_data_idle() complete\n");

	/* Hold gui.cairo_mutex across the whole teardown.  This is the same race
	 * free_image_data() closes with gfit's writer lock, one indirection out:
	 * materialise_worker() (image_display.c) walks view->tiles under this
	 * mutex, so g_free()ing the array from here without it hands a worker a
	 * freed tile grid.  It is narrower than the pixel-data window — the worker
	 * only touches the grid in its short pick/assign sections, not across the
	 * fill — which is why the reported backtraces land in the remap instead.
	 *
	 * Nulling the pointers under the mutex is enough on its own: every worker
	 * phase re-tests view->tiles and view->lazy after re-acquiring it, so an
	 * in-flight fill simply discards its finished texture and exits.  Nothing
	 * has to drain, and there is no lock inversion — workers take gfit's
	 * reader lock BEFORE this mutex, and this runs from on_image_closed(),
	 * i.e. before free_image_data() takes the writer lock, so no lock a worker
	 * could be waiting on is held here. */
	g_mutex_lock(&gui.cairo_mutex);
	for (int vport = 0; vport < MAXVPORT; vport++) {
		struct image_view *view = &gui.view[vport];
		/* Drop tile textures.  Per-tile bytes (lazy mode) and the eager
		 * view->buf are owned by the textures' GBytes / view->buf_gbytes
		 * respectively, so they're reclaimed automatically once GSK
		 * releases its references. */
		if (view->tiles) {
			int n = view->tile_cols * view->tile_rows;
			for (int i = 0; i < n; i++) {
				if (view->tiles[i].texture) {
					g_object_unref(view->tiles[i].texture);
					view->tiles[i].texture = NULL;
				}
				view->tiles[i].data = NULL;
			}
			g_free(view->tiles);
			view->tiles = NULL;
		}
		view->tile_dim = view->tile_cols = view->tile_rows = 0;
		view->lazy = FALSE;
		view->lazy_bytes_used = 0;
		if (view->buf_gbytes) {
			g_bytes_unref(view->buf_gbytes);
			view->buf_gbytes = NULL;
		}
		view->buf = NULL;
		g_clear_pointer(&view->mask_pixels, g_bytes_unref);
		view->buf_stride = 0;
		view->buf_height = 0;
		view->view_width = -1;
		view->view_height = -1;
	}
	g_mutex_unlock(&gui.cairo_mutex);
	clear_previews();
	free_reference_image();
	siril_log_debug("free_image_data_gui() complete\n");
	return FALSE;
}

static void impl_on_image_closed(void) {
	if (com.script || com.python_command)
		execute_idle_and_wait_for_it(free_image_data_gui, NULL);
	else if (!g_main_context_is_owner(g_main_context_default()))
		siril_add_idle(free_image_data_gui, NULL);
	else
		free_image_data_gui(NULL);
}

static void impl_on_image_loaded(void) {
	if (g_main_context_is_owner(g_main_context_default()))
		open_single_image_from_gfit(NULL);
	else
		execute_idle_and_wait_for_it(open_single_image_from_gfit, NULL);

	/* Register the freshly-opened single image with GtkRecentManager and
	 * rebuild the header recent-files menu so the new entry appears
	 * immediately.  Only FITS and TIFF are added — other formats are not
	 * shown in the recent-files menu.  Use add_full() with an explicit MIME
	 * type so the entry is stored reliably even when application/fits is not
	 * registered in the system MIME database (which is common on Linux). */
	if (com.uniq && com.uniq->filename && *com.uniq->filename) {
		image_type t = get_type_from_filename(com.uniq->filename);
		const gchar *mime = NULL;
		if (t == TYPEFITS)       mime = "application/fits";
		else if (t == TYPETIFF)  mime = "image/tiff";
		if (mime) {
			gchar *uri = g_filename_to_uri(com.uniq->filename, NULL, NULL);
			if (uri) {
				GtkRecentData rd = {
					.display_name = NULL,
					.description  = NULL,
					.mime_type    = (gchar *) mime,
					.app_name     = (gchar *) g_get_application_name(),
					.app_exec     = (gchar *) "siril %u",
					.groups       = NULL,
					.is_private   = FALSE,
				};
				gtk_recent_manager_add_full(
					gtk_recent_manager_get_default(), uri, &rd);
				g_free(uri);
			}
			populate_recent_files_menu();
		}
	}
}

/* ── Clear-log-buffer idle (moved from command.c) ────────────────────────── */
static gboolean clear_log_buffer_idle(gpointer user_data) {
	GtkTextView *text = GTK_TEXT_VIEW(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "output")));
	GtkTextBuffer *tbuf = gtk_text_view_get_buffer(text);
	GtkTextIter start_iter, end_iter;
	gtk_text_buffer_get_start_iter(tbuf, &start_iter);
	gtk_text_buffer_get_end_iter(tbuf, &end_iter);
	gtk_text_buffer_delete(tbuf, &start_iter, &end_iter);
	return FALSE;
}

/* ── 6.1–6.4 slot implementations ────────────────────────────────────────── */

static void impl_set_gui_cwd(void) {
	gui_function(set_GUI_CWD, NULL);
}

static void impl_refresh_keywords_dialog(void) {
	gui_function(refresh_keywords_dialog, NULL);
}

static void impl_set_wcs_overlay(gboolean show) {
	gui.show_wcs_disto = show;
}

static void impl_launch_clipboard_survey(void) {
	gui_function(launch_clipboard_survey, NULL);
}

static void impl_clear_log_buffer(void) {
	gui_function(clear_log_buffer_idle, NULL);
}

static void impl_update_spin_cpu(void) {
	gui_function(update_spinCPU, GINT_TO_POINTER(0));
}

static void impl_new_selection_zone(void) {
	gui_function(new_selection_zone, NULL);
}

static int impl_get_active_vport(void) {
	return select_vport(gui.cvport);
}

static void impl_console_set_status(const char *msg, int line) {
	console_log_status(msg, line);
}

static void impl_console_clear_status(void) {
	gui_function((GSourceFunc)console_clear_status_bar, NULL);
}

static void impl_end_script_gui(void) {
	gui_function(end_script, NULL);
}

static gboolean impl_get_star_follow_state(void) {
	GtkCheckButton *follow = GTK_CHECK_BUTTON(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "followStarCheckButton")));
	return siril_toggle_get_active(GTK_WIDGET(follow));
}

static void impl_show_command_help(void) {
	/* show_command_help_popup is in command_line_processor.c; route via gui_function
	 * by calling it with the "command" entry widget as the argument. */
	GtkEntry *entry = GTK_ENTRY(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "command")));
	gui_function((GSourceFunc)show_command_help_popup, entry);
}

/* ── Steps 5.6–5.10: additional slots ───────────────────────────────────── */

/* Group C addition */
static void impl_data_dialog(SirilMessageType type, const char *title,
                             const char *text, const char *data) {
	siril_data_dialog(to_gtk_msg_type(type), (char *)title, (char *)text,
	                  (gchar *)data);
}

/* Group D addition */
static void impl_redraw_previews(void) {
	gui_function(redraw_previews, NULL);
}

/* Group E addition */
static void impl_open_single_image_from_gfit(void) {
	gui_function(open_single_image_from_gfit, NULL);
}

/* Group G additions */
static void impl_update_mem_usage(guint64 used_bytes) {
	set_GUI_MEM(used_bytes, "labelmem");
}

static void impl_update_disk_space(gint64 space_bytes, const char *label_id) {
	set_GUI_DiskSpace(space_bytes, label_id);
}

static void impl_update_mask_enable(gboolean state) {
	gui_function(set_mask_active_idle, GINT_TO_POINTER(state));
}

static void impl_set_display_range(int lo, int hi) {
	/* USER mode so that the next remap does not recompute hi/lo */
	g_mutex_lock(&com.mutex);
	gui.sliders = USER;
	gui.lo = lo;
	gui.hi = hi;
	g_mutex_unlock(&com.mutex);
	gui_iface.sliders_mode_set_state(USER);
	dispatch_void_gui_helper(set_cutoff_sliders_values);
}

static void impl_check_gaia_status(void) {
	/* sets GtkImages; called from the GUI thread (the SPCC mirror list fetch) */
	dispatch_void_gui_helper(check_gaia_archive_status);
}

/* ── Steps 5.11–5.15: additional slots ───────────────────────────────────── */

static void impl_remap_all_vports(void) {
	remap_all();
}

static void impl_drop_lazy_tile_textures(void) {
	drop_lazy_tile_textures();
}

static void impl_quit_application(void) {
	/* GTK4: gtk_main_quit removed.  Quit via the application instance. */
	GApplication *app = g_application_get_default();
	if (app)
		g_application_quit(app);
}

static void impl_refresh_script_menu(void) {
	gui_mutex_lock();
	execute_idle_and_wait_for_it(refresh_script_menu_idle, NULL);
	gui_mutex_unlock();
}

static void impl_clear_backup(void) {
	clear_backup();
}

struct ls_setup_args {
	gboolean has_dark, has_flat;
	int reg_type;
};

static gboolean livestacking_setup_gui_idle(gpointer p) {
	struct ls_setup_args *args = p;
	gui.rendering_mode = STF_DISPLAY;
	set_display_mode();
	force_unlinked_channels();
	GtkWidget *toolbar = GTK_WIDGET(gtk_builder_get_object(gui.builder, "GtkToolMainBar"));
	if (gtk_widget_is_visible(toolbar))
		show_hide_toolbox();
	livestacking_display_config(args->has_dark, args->has_flat,
			(transformation_type)args->reg_type);
	return FALSE;
}

static void impl_livestacking_setup_gui(gboolean has_dark, gboolean has_flat,
                                        int reg_type) {
	/* reachable from the start_ls command handler (script/python worker);
	 * synchronous so the display is configured before frames arrive */
	struct ls_setup_args args = { has_dark, has_flat, reg_type };
	execute_idle_and_wait_for_it(livestacking_setup_gui_idle, &args);
}

static gboolean livestacking_teardown_gui_idle(gpointer p) {
	GtkWidget *toolbar = GTK_WIDGET(gtk_builder_get_object(gui.builder, "GtkToolMainBar"));
	if (!gtk_widget_is_visible(toolbar))
		show_hide_toolbox();
	return FALSE;
}

static void impl_livestacking_teardown_gui(void) {
	/* reachable from the stop_ls command handler */
	gui_function(livestacking_teardown_gui_idle, NULL);
}

/* ── Group D additions: Histogram / image modification state ─────────────── */

static void impl_invalidate_histogram(void) {
	invalidate_gfit_histogram();
}

static void impl_update_histogram(void) {
	dispatch_void_gui_helper(update_gfit_histogram_if_needed);
}

static void impl_redraw_mask_idle(gboolean remap_tints) {
	/* called synchronously from the python worker; off-main, queue the
	 * idle instead of invoking the callback (which ends in redraw()) */
	if (in_main_thread())
		redraw_mask_idle(GINT_TO_POINTER(remap_tints));
	else
		queue_redraw_mask(remap_tints);
}

/* FLIS composite invalidation — stage 1.2 no-op stub.  Replaced in
 * stage 3.4 with a real implementation that drops per-layer GdkTexture
 * tile caches and queues a snapshot redraw via flis_display_invalidate(). */
/* Stage 3.1 — the FLIS display composite cache lives in image_display.c
 * as static state.  These wrappers expose only the cache-management
 * operations to gui_iface so non-GUI code (image_format_flis primitives,
 * single_image close path) can invalidate / release without including
 * image_display.h. */
extern void flis_display_invalidate_composite(void);
extern void flis_display_composite_free(void);
extern void flis_display_invalidate(int flags, int item_id);
extern fits *flis_display_get_composite(void);

static void impl_flis_invalidate_composite(void) {
	flis_display_invalidate_composite();
}

static void impl_flis_composite_free(void) {
	flis_display_composite_free();
}

static void impl_flis_display_invalidate(int flags, int item_id) {
	flis_display_invalidate(flags, item_id);
}

static void *impl_flis_get_composite(void) {
	return flis_display_get_composite();
}


extern void flis_gui_update_from_idle(void);  /* flis_gui.h, stage 4 */

/* ── Active-layer-change reconciler ──────────────────────────────────────
 *
 * Single chokepoint for everything keyed to WHICH layer gfit points at.
 * uniq_set_active_layer() fires gui_iface.on_active_layer_changed() on
 * every retarget; this queues one coalesced main-thread idle (async by
 * contract — the caller may hold the FLIS stack writer lock, so nothing
 * here may take locks or block).  The idle then:
 *
 *   - re-arms a live preview whose backup was taken from another layer
 *     (identity-checked; restores and preview ticks are blocked by the
 *     owner gate in siril_preview.c until this runs);
 *   - retests mask-tab visibility (lmask presence differs per layer);
 *   - refreshes the layers panel / header / canvas dialog.
 */
static gint active_layer_reconcile_pending = 0;

static gboolean active_layer_reconcile_idle(gpointer p) {
	(void)p;
	g_atomic_int_set(&active_layer_reconcile_pending, 0);
	if (is_preview_active() && get_preview_backup_owner() != gfit) {
		clear_backup();
		copy_gfit_to_backup();
	}
	/* The wavelets tool's decomposition (held transform + .wave files) is
	 * keyed to gfit's pixels but guarded only by geometry — another layer of
	 * the same size would pass the guard and reconstruct the OLD layer's
	 * pixels into the new one.  Invalidate the tool: it must recompute. */
	wavelets_active_layer_changed();
	/* What these two keep of the image: its histograms, its original pixels */
	histogram_active_layer_changed();
	curves_active_layer_changed();
	show_or_hide_mask_tab();
	flis_gui_update_from_idle();
	/* Action sensitivity is keyed to gfit (has_wcs & co) and would
	 * otherwise go stale when the active layer changes; this also
	 * untoggles the WCS overlays if the new layer carries no solve. */
	update_MenuItem(NULL);
	/* The found-objects overlay was computed from the outgoing layer's
	 * WCS; recompute it against the incoming one while the annotate
	 * toggle stays on (update_MenuItem has already cleared it if the
	 * new layer has no solve). */
	GActionMap *map = G_ACTION_MAP(gtk_builder_get_object(gui.builder, "control_window"));
	GAction *annotate = g_action_map_lookup_action(map, "annotate-object");
	if (annotate) {
		GVariant *st = g_action_get_state(annotate);
		if (g_variant_get_boolean(st) && has_wcs(gfit))
			refresh_found_objects();
		g_variant_unref(st);
	}
	redraw(REDRAW_OVERLAY);
	return G_SOURCE_REMOVE;
}

static void impl_on_active_layer_changed(void) {
	if (!g_atomic_int_compare_and_exchange(&active_layer_reconcile_pending, 0, 1))
		return;
	g_idle_add(active_layer_reconcile_idle, NULL);
}
extern gboolean flis_panel_group_is_selected(void);  /* flis_gui.h */
extern gboolean flis_panel_multi_is_selected(void);  /* flis_gui.h */
extern void flis_gui_present_if_flis(void);
extern void flis_gui_history_update_from_idle(void);

static void impl_flis_gui_update(void) {
	flis_gui_update_from_idle();
}
static void impl_flis_gui_present_if_flis(void) {
	flis_gui_present_if_flis();
}
static void impl_nde_history_changed(void) {
	flis_gui_history_update_from_idle();
}

/* ── Group G additions: Channel / precision display state ────────────────── */

static void impl_on_channel_count_changed(void) {
	gui_function(close_tab, NULL);
}

static void impl_on_precision_changed(void) {
	gui_function(set_precision_switch, NULL);
}

/* ── Group H additions: ROI state getters/setters ────────────────────────── */

static gboolean impl_roi_is_active(void) {
	return gui.roi.active;
}

static gboolean impl_roi_operation_supports(void) {
	return gui.roi.operation_supports_roi;
}

static void impl_get_roi_selection(rectangle *rect) {
	memcpy(rect, &gui.roi.selection, sizeof(rectangle));
}

static void impl_clear_roi(void) {
	clear_roi_threadsafe();
}

static gboolean impl_roi_active_layer_rect(rectangle *rect) {
	if (!gui.roi.active || !rect)
		return FALSE;
	return flis_display_to_active_layer_rect(&gui.roi.selection, rect, TRUE);
}

static void impl_reset_display_transform(void) {
	lock_display_transform();
	clear_proofing_transforms();
	unlock_display_transform();
}

/* ── Group N: Preview / backup state ─────────────────────────────────────── */

static gboolean impl_is_preview_active(void) {
	return is_preview_active();
}

static void impl_hide_preview(void) {
	siril_preview_hide();
}

static void impl_copy_gfit_to_backup(void) {
	copy_gfit_to_backup();
}

static void impl_copy_gfit_icc_to_backup(void) {
	copy_gfit_icc_to_backup();
}

/* ── Group O: ICC information callbacks ──────────────────────────────────── */

static void impl_check_icc_identical_to_monitor(void) {
	check_gfit_profile_identical_to_monitor();
}

static void impl_set_source_information(void) {
	dispatch_void_gui_helper(set_source_information);
}

/* ── Groups K, L: Star list / Registration state ─────────────────────────── */

static void impl_update_star_list(psf_star **stars, gboolean update_psf_list,
                                  gboolean wait) {
	update_star_list(stars, update_psf_list, wait);
}

static void impl_clear_star_list(void) {
	dispatch_void_gui_helper(clear_psf_list_display);
}

static int impl_get_reg_layer(void) {
	return get_registration_layer_from_GUI(&com.seq);
}

/* ── SC: Annotation display ──────────────────────────────────────────────── */

static void impl_activate_annotation_display(void) {
	/* the annotate button is bound to the win.annotate-object action;
	 * unlike GTK3, setting the toggle active in GTK4 does not activate
	 * the action, so drive the action state directly */
	GActionMap *map = G_ACTION_MAP(gtk_builder_get_object(gui.builder, "control_window"));
	GAction *annotate = g_action_map_lookup_action(map, "annotate-object");
	refresh_annotation_visibility();
	GVariant *state = g_action_get_state(annotate);
	if (!g_variant_get_boolean(state)) {
		g_action_change_state(annotate, g_variant_new_boolean(TRUE));
	} else {
		refresh_found_objects();
		gui_iface.redraw_image(REDRAW_OVERLAY);
	}
	g_variant_unref(state);
}


/* ── U: ICC status icon ──────────────────────────────────────────────────── */

struct icc_status {
	gboolean active;
	gchar *tooltip;
};

static gboolean icc_status_idle(gpointer user_data) {
	struct icc_status *status = (struct icc_status *) user_data;
	GtkWidget *image = GTK_WIDGET(gtk_builder_get_object(gui.builder, "color_managed_icon"));
	GtkWidget *button = GTK_WIDGET(gtk_builder_get_object(gui.builder, "icc_main_window_button"));
	gtk_image_set_from_resource((GtkImage *) image, status->active ?
			"/org/siril/ui/pixmaps/color_management.svg" :
			"/org/siril/ui/pixmaps/color_management_off.svg");
	gtk_widget_set_tooltip_text(button, status->tooltip);
	g_free(status->tooltip);
	g_free(status);
	return G_SOURCE_REMOVE;
}

/* Never waits for the GTK main thread: this is called by jobs that hold gfit's
 * writer lock, for which the main thread may be waiting.  The text is made here,
 * as the caller may replace the profile next, and the widgets are updated from an
 * idle even on the main thread, so that the last call is the last applied. */
static void impl_update_icc_status_icon(gpointer p G_GNUC_UNUSED, gboolean active) {
	gchar *buffer = NULL, *monitor = NULL, *proof = NULL;
	gchar *tooltip = NULL;
	if (active) {
		/* Read the current image's profile from com.uniq (the fit
		 * pointer the caller passed is no longer used — the accessors
		 * own the profile state). */
		cmsHPROFILE current = current_icc_profile();
		if (current) {
			buffer = siril_color_profile_get_description(current);
			monitor = siril_color_profile_get_description(com.gui_icc.monitor);
		}
		if (com.gui_icc.soft_proof)
			proof = siril_color_profile_get_description(com.gui_icc.soft_proof);
		else
			proof = g_strdup(monitor);
		tooltip = g_strdup_printf(_("Image is color managed\nImage profile: %s\nMonitor profile: %s\nSoft proofing profile: %s"), buffer, monitor, proof);
		if (!tooltip)
			tooltip = g_strdup(_("Image is color managed\n\nLeft click: Color management dialog\nRight click: toggle ISO12646 color assessment mode"));
	} else {
		tooltip = g_strdup(_("Image is not color managed\n\nLeft click: Color management dialog\nRight click: toggle ISO12646 color assessment mode"));
	}
	g_free(buffer);
	g_free(monitor);
	g_free(proof);

	struct icc_status *status = g_new(struct icc_status, 1);
	status->active = active;
	status->tooltip = tooltip;
	g_idle_add(icc_status_idle, status);
}

/* ── V: Registration panel status ────────────────────────────────────────── */

static gboolean update_registration_status_idle(gpointer p) {
	gchar *msg = (gchar *) p;
	registration_update_label(msg);
	g_free(msg);
	return FALSE;
}

static void impl_update_registration_status(const gchar *msg) {
	/* called from sequence finalize hooks on the processing thread */
	if (in_main_thread())
		registration_update_label(msg);
	else
		siril_add_pythonsafe_idle(update_registration_status_idle, g_strdup(msg));
}

/* ── Group S: Pixel-math status ──────────────────────────────────────────── */

static void impl_update_pixel_math_status(int ret) {
	GtkLabel *label = GTK_LABEL(GTK_WIDGET(
		gtk_builder_get_object(gui.builder, "pixel_math_status")));
	if (!label) return;
	gtk_label_set_text(label, ret == 0 ? "" : _("Syntax error"));
}

/* ── Group R: Python bridge UI ───────────────────────────────────────────── */

static void impl_update_single_image_display(void) {
	if (g_main_context_is_owner(g_main_context_default()))
		update_single_image_from_gfit(NULL);
	else
		execute_idle_and_wait_for_it(update_single_image_from_gfit, NULL);
}

static int impl_seq_redisplay_frame(int index) {
	int arg = index;
	execute_idle_and_wait_for_it(seq_load_image_in_thread, &arg);
	return arg;
}

static void impl_set_poly_drawing(guint32 color, gboolean fill) {
	gui.poly_fill = fill;
	gui.poly_ink  = uint32_to_gdk_rgba(color);
	init_draw_poly();
}

static void impl_set_rendering_mode(int mode) {
	gui.rendering_mode = (display_mode)mode;
	execute_idle_and_wait_for_it(set_display_mode_idle, NULL);
}

static void impl_set_channels_linked(gboolean state) {
	gui.unlink_channels = !state;
	execute_idle_and_wait_for_it(chain_channels_idle_callback, GINT_TO_POINTER(state));
}

static void impl_set_sliders_mode(int mode) {
	sliders_mode sliders = (sliders_mode)mode;
	execute_idle_and_wait_for_it(sliders_mode_set_state_idle, &sliders);
}

static void impl_set_cutoff_values(int lo, int hi) {
	gui.lo = lo;
	gui.hi = hi;
	execute_idle_and_wait_for_it(set_cutoff_sliders_values_idle, NULL);
}

static void impl_update_zoom_label(void) {
	execute_idle_and_wait_for_it(update_zoom_label_idle, NULL);
}

static gboolean get_zoom_value_idle(gpointer p) {
	*((double *) p) = get_zoom_val();
	return FALSE;
}

static double impl_get_zoom_value(void) {
	/* explicit zoom is a plain read, but fit-to-window makes get_zoom_val()
	 * read widget allocations; python zoom queries arrive on the connection
	 * worker thread */
	if (gui.zoom_value > 0.)
		return gui.zoom_value;
	if (in_main_thread())
		return get_zoom_val();
	double zoom = 1.0;
	execute_idle_and_wait_for_it(get_zoom_value_idle, &zoom);
	return zoom;
}

static int impl_activate_action(const char *name, gboolean appmap) {
	return (int)queue_activate_action_if_enabled(name, appmap);
}

static void impl_reset_display_offset(void) {
	reset_display_offset();
}

static void impl_enable_display_mode_menu(void) {
	gtk_widget_set_sensitive(
		GTK_WIDGET(gtk_builder_get_object(gui.builder, "menu_display_button")),
		TRUE);
}

static void impl_switch_to_tab(int tab) {
	control_window_switch_to_tab((main_tabs)tab);
}

/* ── SG: Miscellaneous single-file accesses ─────────────────────────────── */

static void impl_set_last_opened_filetype(int type) {
	gui.file_ext_filter = type;
}

static void impl_free_reference_image_display(void) {
	if (gui.refimage_regbuffer) {
		free(gui.refimage_regbuffer);
		gui.refimage_regbuffer = NULL;
	}
}

static psf_star *impl_get_qphot_result(void) {
	return gui.qphot;
}

/* ── SF: Python IPC display state ───────────────────────────────────────── */

static int impl_get_channel_for_vport(void) {
	return match_drawing_area_widget(gui.view[select_vport(gui.cvport)].drawarea, FALSE);
}

static int impl_get_rendering_mode(void) {
	return (int)gui.rendering_mode;
}

static gboolean impl_get_channels_linked(void) {
	return !gui.unlink_channels;
}

static void impl_get_display_offset(double *x, double *y) {
	if (x) *x = gui.display_offset.x;
	if (y) *y = gui.display_offset.y;
}

static void impl_set_display_offset(double x, double y) {
	gui.display_offset.x = x;
	gui.display_offset.y = y;
}

static void impl_set_zoom_value(double zoom) {
	gui.zoom_value = zoom;
}

static GSList *impl_get_user_polygons(void) {
	return gui.user_polygons;
}

static void impl_add_user_polygon_to_list(gpointer polygon) {
	gui.user_polygons = g_slist_append(gui.user_polygons, polygon);
}

/* ── SD: Display range state ─────────────────────────────────────────────── */

static void impl_get_display_lo_hi(int *lo, int *hi) {
	if (lo) *lo = (int)gui.lo;
	if (hi) *hi = (int)gui.hi;
}

static int impl_get_sliders_mode(void) {
	return (int)gui.sliders;
}

static void impl_update_display_range_after_load(int sliders, int lo, int hi) {
	gui.sliders = (sliders_mode)sliders;
	gui.lo = (WORD)lo;
	gui.hi = (WORD)hi;
}

/* ── Phase 3: display / slider / sequence state slots ────────────────────── */

static gboolean sliders_mode_set_state_gint_idle(gpointer p) {
	sliders_mode_set_state((sliders_mode) GPOINTER_TO_INT(p));
	return FALSE;
}

static void impl_sliders_mode_set_state(int mode) {
	gui_function(sliders_mode_set_state_gint_idle, GINT_TO_POINTER(mode));
}

static void impl_set_cutoff_sliders_max_values(void) {
	dispatch_void_gui_helper(set_cutoff_sliders_max_values);
}

static void impl_set_cutoff_sliders_values(void) {
	dispatch_void_gui_helper(set_cutoff_sliders_values);
}

static void impl_update_display_mode_state(void) {
	gui_function(set_display_mode_idle, NULL);
}

static void impl_compute_histo_for_fit(gpointer fit) {
	compute_histo_for_fit((fits *)fit);
}

static void impl_refresh_histogram_if_visible(void) {
	dispatch_void_gui_helper(refresh_histogram_if_visible);
}

static void impl_fill_sequence_list(gpointer seq, int layer, gboolean as_idle) {
	fill_sequence_list((sequence *)seq, layer, as_idle);
}

static void impl_sequence_list_change_current(void) {
	dispatch_void_gui_helper(sequence_list_change_current);
}

static gboolean enable_view_reference_checkbox_idle(gpointer p) {
	enable_view_reference_checkbox(GPOINTER_TO_INT(p));
	return FALSE;
}

static void impl_enable_view_reference_checkbox(gboolean status) {
	gui_function(enable_view_reference_checkbox_idle, GINT_TO_POINTER(status));
}

static void impl_close_tab(void) {
	gui_function(close_tab, NULL);
}

static void impl_sync_colour_vports(void) {
	gui_function(sync_colour_vports, NULL);
}

static void impl_init_right_tab(void) {
	gui_function(init_right_tab, NULL);
}

static void impl_initialize_display_mode(void) {
	dispatch_void_gui_helper(initialize_display_mode);
}

/* The crash path from the bug reports: script/python `save` runs process_save
 * on the connection worker thread, which called display_filename() →
 * gtk_label_set_text() concurrently with main-thread painting, corrupting
 * pixman state (SIGBUS/SIGSEGV in pixman_op / composite_boxes). */
static void impl_display_filename(void) {
	dispatch_void_gui_helper(display_filename);
}

static void impl_update_display_fwhm(void) {
	dispatch_void_gui_helper(update_display_fwhm);
}

static gboolean update_prepro_interface_idle(gpointer p) {
	update_prepro_interface(GPOINTER_TO_INT(p));
	return FALSE;
}

static void impl_update_prepro_interface(gboolean allow_debayer) {
	gui_function(update_prepro_interface_idle, GINT_TO_POINTER(allow_debayer));
}

static void impl_adjust_sellabel(void) {
	dispatch_void_gui_helper(adjust_sellabel);
}

static void impl_adjust_reginfo(void) {
	dispatch_void_gui_helper(adjust_reginfo);
}

static gboolean adjust_refimage_idle(gpointer p) {
	adjust_refimage(GPOINTER_TO_INT(p));
	return FALSE;
}

static void impl_adjust_refimage(int n) {
	gui_function(adjust_refimage_idle, GINT_TO_POINTER(n));
}

static gboolean set_layers_for_registration_idle(gpointer p) {
	*((int *) p) = set_layers_for_registration();
	return FALSE;
}

static int impl_set_layers_for_registration(void) {
	/* reads a GtkDropDown; synchronous because it returns a value */
	int result = -1;
	execute_idle_and_wait_for_it(set_layers_for_registration_idle, &result);
	return result;
}

static void impl_set_precision_switch(void) {
	gui_function(set_precision_switch, NULL);
}

static void impl_set_GUI_CAMERA(void) {
	dispatch_void_gui_helper(set_GUI_CAMERA);
}

static void impl_update_menu_item(void) {
	gui_function(update_MenuItem, NULL);
}

static gboolean update_seqlist_idle(gpointer p) {
	update_seqlist(GPOINTER_TO_INT(p));
	return FALSE;
}

static void impl_update_seqlist(int layer) {
	gui_function(update_seqlist_idle, GINT_TO_POINTER(layer));
}

static void impl_update_sequence_overlay_async(void) {
	GThread *t = g_thread_new("update_sequence_overlay",
	                           update_seq_gui_idle_thread_func, NULL);
	g_thread_join(t);
}

static void impl_ensure_seqlist_dialog_closed(void) {
	ensure_seqlist_dialog_closed();
}


static void impl_lock_roi_mutex(void) {
	lock_roi_mutex();
}

static void impl_unlock_roi_mutex(void) {
	unlock_roi_mutex();
}

static void impl_show_or_hide_mask_tab(void) {
	show_or_hide_mask_tab();
}

static void impl_show_or_hide_mask_tab_async(void) {
	siril_add_idle(show_or_hide_mask_tab_idle, NULL);
}

static int impl_number_of_dialogs(void) {
	return number_of_dialogs();
}

static void impl_clear_previews(void) {
	dispatch_void_gui_helper(clear_previews);
}

static gboolean impl_heif_dialog(gpointer heif, uint32_t *selected_image) {
#ifdef HAVE_LIBHEIF
	return heif_dialog((struct heif_context *)heif, selected_image);
#else
	(void)heif; (void)selected_image;
	return FALSE;
#endif
}

/* ── Display / plot ─────────────────────────────────────────────── */
static void impl_clear_all_photometry_and_plot(void) {
	dispatch_void_gui_helper(clear_all_photometry_and_plot);
}
static void impl_draw_plot(void) { dispatch_void_gui_helper(drawPlot); }
static void impl_notify_new_photometry(void) {
	dispatch_void_gui_helper(notify_new_photometry);
}
static void impl_init_plot_colors(void) { init_plot_colors(); }

struct plot_clipboard_args {
	siril_plot_data *spl_data;
	int w, h;
	gboolean result;
};

static gboolean save_plot_to_clipboard_idle(gpointer p) {
	struct plot_clipboard_args *args = p;
	args->result = save_siril_plot_to_clipboard(args->spl_data, args->w, args->h);
	return FALSE;
}

static gboolean impl_save_siril_plot_to_clipboard(gpointer s, int w, int h) {
	/* GdkClipboard access; called from the python connection worker */
	struct plot_clipboard_args args = { (siril_plot_data*)s, w, h, FALSE };
	execute_idle_and_wait_for_it(save_plot_to_clipboard_idle, &args);
	return args.result;
}
/* Cut */
static void impl_reset_cut_gui_filedependent(gpointer u) {
	/* reachable from read_single_image on the script/python worker */
	gui_function(reset_cut_gui_filedependent, u);
}
/* Preview */
static int impl_copy_backup_to_gfit(void) { return copy_backup_to_gfit(); }
static gpointer impl_get_preview_gfit_backup(void) { return (gpointer)get_preview_gfit_backup(); }
static gpointer impl_get_preop_gfit(void) { return (gpointer)get_preop_gfit(); }
static void impl_preview_note_gfit_change(const rectangle *r) { preview_note_gfit_change(r); }
/* Registration */
static gboolean update_reg_interface_idle(gpointer p) {
	update_reg_interface(GPOINTER_TO_INT(p));
	return FALSE;
}
static void impl_update_reg_interface(gboolean b) {
	gui_function(update_reg_interface_idle, GINT_TO_POINTER(b));
}
static void impl_reset_3stars_gui(void) { dispatch_void_gui_helper(reset_3stars); }
/* Stacking */
static gboolean update_stack_interface_idle(gpointer p) {
	update_stack_interface(GPOINTER_TO_INT(p));
	return FALSE;
}
static void impl_update_stack_interface(gboolean b) {
	gui_function(update_stack_interface_idle, GINT_TO_POINTER(b));
}
/* Scripts */
static void impl_refresh_scripts_in_thread(void) {
	g_thread_unref(g_thread_new("refresh_scripts", refresh_scripts_in_thread, NULL));
}
static void impl_script_widgets_async(gboolean e) {
	siril_add_idle(script_widgets_idle, GINT_TO_POINTER(e));
}
static gchar *impl_get_log_as_string(void) { return get_log_as_string(); }
/* CCD */
static void impl_compute_aberration_inspector(void) {
	dispatch_void_gui_helper(compute_aberration_inspector);
}

/* ── Registration ────────────────────────────────────────────────────────── */

static void impl_apply_display_icc_compensation(gpointer p);

void siril_register_gui_iface(void) {
	gui_iface.set_progress          = impl_set_progress;
	gui_iface.set_busy              = impl_set_busy;
	gui_iface.log_message           = impl_log_message;
	gui_iface.message_dialog        = impl_message_dialog;
	gui_iface.message_dialog_modal  = impl_message_dialog_modal;
	gui_iface.confirm_dialog        = impl_confirm_dialog;
	gui_iface.confirm_script_run    = siril_confirm_script_run_dialog;
	gui_iface.undo_save_failed_dialog = siril_undo_save_failed_dialog;
	gui_iface.confirm_dialog_with_avi_bayer = impl_confirm_dialog_with_avi_bayer;
	gui_iface.open_dialog            = impl_open_dialog;
	gui_iface.close_dialog           = impl_close_dialog;
	gui_iface.is_dialog_open         = impl_is_dialog_open;
	gui_iface.redraw_image           = impl_redraw_image;
	gui_iface.redraw_image_async     = impl_redraw_image_async;
	gui_iface.redraw_image_sync      = impl_redraw_image_sync;
	gui_iface.delete_selection       = impl_delete_selection;
	gui_iface.queue_redraw_mask      = impl_queue_redraw_mask;
	gui_iface.on_sequence_opened      = impl_on_sequence_opened;
	gui_iface.on_sequence_closed      = impl_on_sequence_closed;
	gui_iface.on_sequence_frame_refused = impl_on_sequence_frame_refused;
	gui_iface.populate_seq_combo      = impl_populate_seq_combo;
	gui_iface.on_image_loaded         = impl_on_image_loaded;
	gui_iface.on_image_closed         = impl_on_image_closed;
	gui_iface.set_gui_cwd             = impl_set_gui_cwd;
	gui_iface.refresh_keywords_dialog = impl_refresh_keywords_dialog;
	gui_iface.set_wcs_overlay         = impl_set_wcs_overlay;
	gui_iface.launch_clipboard_survey = impl_launch_clipboard_survey;
	gui_iface.clear_log_buffer        = impl_clear_log_buffer;
	gui_iface.update_spin_cpu         = impl_update_spin_cpu;
	gui_iface.new_selection_zone      = impl_new_selection_zone;
	gui_iface.get_active_vport        = impl_get_active_vport;
	gui_iface.console_set_status      = impl_console_set_status;
	gui_iface.console_clear_status    = impl_console_clear_status;
	gui_iface.end_script_gui          = impl_end_script_gui;
	/* on_image_loaded and on_image_closed are wired above in the 6.1/6.2 block */
	gui_iface.on_stack_complete      = impl_on_stack_complete;
	gui_iface.update_sequences_list  = impl_update_sequences_list;
	gui_iface.show_panel             = impl_show_panel;
	gui_iface.script_widgets_enable  = impl_script_widgets_enable;
	gui_iface.set_seq_browser_active = impl_set_seq_browser_active;
	gui_iface.update_status_bar      = impl_update_status_bar;
	gui_iface.update_menu_state      = impl_update_menu_state;
	gui_iface.dismiss_autohide_popovers = close_open_autohide_popovers;
	gui_iface.set_suppress_redraws   = impl_set_suppress_redraws;
	gui_iface.get_suppress_redraws   = impl_get_suppress_redraws;
	gui_iface.drain_tile_workers     = impl_drain_tile_workers;
	gui_iface.on_geometry_changed    = impl_on_geometry_changed;
	gui_iface.on_mask_state_changed  = impl_on_mask_state_changed;
	gui_iface.on_crop_complete       = impl_on_crop_complete;
	gui_iface.on_stats_ready         = impl_on_stats_ready;
	gui_iface.curves_reset_after_undo = impl_curves_reset_after_undo;
	gui_iface.on_photometry_changed  = impl_on_photometry_changed;
	gui_iface.show_siril_plot        = impl_show_siril_plot;
	gui_iface.show_siril_plot_group  = impl_show_siril_plot_group;
	gui_iface.update_star_list       = impl_update_star_list;
	gui_iface.clear_star_list        = impl_clear_star_list;
	gui_iface.get_reg_layer          = impl_get_reg_layer;
	gui_iface.execute_idle_sync           = impl_execute_idle_sync;
	gui_iface.select_child_process        = impl_select_child_process;
	gui_iface.invalidate_histogram        = impl_invalidate_histogram;
	gui_iface.update_histogram            = impl_update_histogram;
	gui_iface.redraw_mask_idle            = impl_redraw_mask_idle;
	gui_iface.flis_invalidate_composite   = impl_flis_invalidate_composite;
	gui_iface.flis_display_invalidate     = impl_flis_display_invalidate;
	gui_iface.flis_get_composite          = impl_flis_get_composite;
	gui_iface.flis_composite_free         = impl_flis_composite_free;
	gui_iface.flis_gui_update             = impl_flis_gui_update;
	gui_iface.on_active_layer_changed     = impl_on_active_layer_changed;
	gui_iface.flis_group_is_selected      = flis_panel_group_is_selected;
	gui_iface.flis_multi_is_selected      = flis_panel_multi_is_selected;
	gui_iface.flis_gui_present_if_flis    = impl_flis_gui_present_if_flis;
	gui_iface.nde_history_changed         = impl_nde_history_changed;
	gui_iface.on_channel_count_changed    = impl_on_channel_count_changed;
	gui_iface.on_precision_changed        = impl_on_precision_changed;
	gui_iface.roi_is_active               = impl_roi_is_active;
	gui_iface.roi_operation_supports      = impl_roi_operation_supports;
	gui_iface.get_roi_selection           = impl_get_roi_selection;
	gui_iface.clear_roi                   = impl_clear_roi;
	gui_iface.roi_active_layer_rect       = impl_roi_active_layer_rect;
	gui_iface.reset_display_transform     = impl_reset_display_transform;
	gui_iface.is_preview_active           = impl_is_preview_active;
	gui_iface.hide_preview                = impl_hide_preview;
	gui_iface.copy_gfit_to_backup         = impl_copy_gfit_to_backup;
	gui_iface.copy_gfit_icc_to_backup     = impl_copy_gfit_icc_to_backup;
	gui_iface.check_icc_identical_to_monitor = impl_check_icc_identical_to_monitor;
	gui_iface.set_source_information         = impl_set_source_information;
	gui_iface.apply_display_icc_compensation = impl_apply_display_icc_compensation;
	gui_iface.data_dialog                 = impl_data_dialog;
	gui_iface.redraw_previews             = impl_redraw_previews;
	gui_iface.open_single_image_from_gfit = impl_open_single_image_from_gfit;
	gui_iface.update_mem_usage            = impl_update_mem_usage;
	gui_iface.update_disk_space           = impl_update_disk_space;
	gui_iface.update_mask_enable          = impl_update_mask_enable;
	gui_iface.set_display_range           = impl_set_display_range;
	gui_iface.check_gaia_status           = impl_check_gaia_status;
	gui_iface.remap_all_vports            = impl_remap_all_vports;
	gui_iface.drop_lazy_tile_textures     = impl_drop_lazy_tile_textures;
	gui_iface.quit_application            = impl_quit_application;
	gui_iface.refresh_script_menu         = impl_refresh_script_menu;
	gui_iface.clear_backup                = impl_clear_backup;
	gui_iface.livestacking_setup_gui      = impl_livestacking_setup_gui;
	gui_iface.livestacking_teardown_gui   = impl_livestacking_teardown_gui;
	gui_iface.get_star_follow_state       = impl_get_star_follow_state;
	gui_iface.show_command_help           = impl_show_command_help;
	gui_iface.update_pixel_math_status    = impl_update_pixel_math_status;
	gui_iface.activate_annotation_display = impl_activate_annotation_display;
	gui_iface.update_icc_status_icon      = impl_update_icc_status_icon;
	gui_iface.update_registration_status  = impl_update_registration_status;
	gui_iface.update_single_image_display = impl_update_single_image_display;
	gui_iface.seq_redisplay_frame         = impl_seq_redisplay_frame;
	gui_iface.set_poly_drawing            = impl_set_poly_drawing;
	gui_iface.set_rendering_mode          = impl_set_rendering_mode;
	gui_iface.set_channels_linked         = impl_set_channels_linked;
	gui_iface.set_sliders_mode            = impl_set_sliders_mode;
	gui_iface.set_cutoff_values           = impl_set_cutoff_values;
	gui_iface.update_zoom_label           = impl_update_zoom_label;
	gui_iface.get_zoom_value              = impl_get_zoom_value;
	gui_iface.activate_action             = impl_activate_action;
	gui_iface.reset_display_offset        = impl_reset_display_offset;
	gui_iface.enable_display_mode_menu        = impl_enable_display_mode_menu;
	gui_iface.switch_to_tab                   = impl_switch_to_tab;
	gui_iface.set_last_opened_filetype        = impl_set_last_opened_filetype;
	gui_iface.free_reference_image_display    = impl_free_reference_image_display;
	gui_iface.get_qphot_result                = impl_get_qphot_result;
	gui_iface.get_channel_for_vport           = impl_get_channel_for_vport;
	gui_iface.get_rendering_mode              = impl_get_rendering_mode;
	gui_iface.get_channels_linked             = impl_get_channels_linked;
	gui_iface.get_display_offset              = impl_get_display_offset;
	gui_iface.set_display_offset              = impl_set_display_offset;
	gui_iface.set_zoom_value                  = impl_set_zoom_value;
	gui_iface.get_user_polygons               = impl_get_user_polygons;
	gui_iface.add_user_polygon_to_list        = impl_add_user_polygon_to_list;
	gui_iface.get_display_lo_hi               = impl_get_display_lo_hi;
	gui_iface.get_sliders_mode                = impl_get_sliders_mode;
	gui_iface.update_display_range_after_load = impl_update_display_range_after_load;

	/* Phase 3 */
	gui_iface.sliders_mode_set_state          = impl_sliders_mode_set_state;
	gui_iface.set_cutoff_sliders_max_values   = impl_set_cutoff_sliders_max_values;
	gui_iface.set_cutoff_sliders_values       = impl_set_cutoff_sliders_values;
	gui_iface.update_display_mode_state       = impl_update_display_mode_state;
	gui_iface.compute_histo_for_fit           = impl_compute_histo_for_fit;
	gui_iface.refresh_histogram_if_visible    = impl_refresh_histogram_if_visible;
	gui_iface.fill_sequence_list              = impl_fill_sequence_list;
	gui_iface.sequence_list_change_current    = impl_sequence_list_change_current;
	gui_iface.enable_view_reference_checkbox  = impl_enable_view_reference_checkbox;
	gui_iface.close_tab                       = impl_close_tab;
	gui_iface.init_right_tab                  = impl_init_right_tab;
	gui_iface.sync_colour_vports              = impl_sync_colour_vports;
	gui_iface.initialize_display_mode         = impl_initialize_display_mode;
	gui_iface.display_filename                = impl_display_filename;
	gui_iface.update_display_fwhm             = impl_update_display_fwhm;
	gui_iface.update_prepro_interface         = impl_update_prepro_interface;
	gui_iface.adjust_sellabel                 = impl_adjust_sellabel;
	gui_iface.adjust_reginfo                  = impl_adjust_reginfo;
	gui_iface.adjust_refimage                 = impl_adjust_refimage;
	gui_iface.set_layers_for_registration     = impl_set_layers_for_registration;
	gui_iface.set_precision_switch            = impl_set_precision_switch;
	gui_iface.set_GUI_CAMERA                  = impl_set_GUI_CAMERA;
	gui_iface.update_menu_item                = impl_update_menu_item;
	gui_iface.update_seqlist                  = impl_update_seqlist;
	gui_iface.update_sequence_overlay_async   = impl_update_sequence_overlay_async;
	gui_iface.ensure_seqlist_dialog_closed    = impl_ensure_seqlist_dialog_closed;
	gui_iface.lock_roi_mutex                  = impl_lock_roi_mutex;
	gui_iface.unlock_roi_mutex                = impl_unlock_roi_mutex;
	gui_iface.show_or_hide_mask_tab           = impl_show_or_hide_mask_tab;
	gui_iface.show_or_hide_mask_tab_async     = impl_show_or_hide_mask_tab_async;
	gui_iface.number_of_dialogs               = impl_number_of_dialogs;
	gui_iface.clear_previews                  = impl_clear_previews;
	gui_iface.heif_dialog                     = impl_heif_dialog;

	/* Display / plot notifications */
	gui_iface.clear_all_photometry_and_plot  = impl_clear_all_photometry_and_plot;
	gui_iface.draw_plot                      = impl_draw_plot;
	gui_iface.notify_new_photometry          = impl_notify_new_photometry;
	gui_iface.init_plot_colors               = impl_init_plot_colors;
	gui_iface.save_siril_plot_to_clipboard   = impl_save_siril_plot_to_clipboard;
	/* Cut */
	gui_iface.reset_cut_gui_filedependent    = impl_reset_cut_gui_filedependent;
	/* Preview */
	gui_iface.copy_backup_to_gfit            = impl_copy_backup_to_gfit;
	gui_iface.get_preview_gfit_backup        = impl_get_preview_gfit_backup;
	gui_iface.get_preop_gfit                 = impl_get_preop_gfit;
	gui_iface.preview_note_gfit_change       = impl_preview_note_gfit_change;
	/* Registration */
	gui_iface.update_reg_interface           = impl_update_reg_interface;
	gui_iface.reset_3stars_gui               = impl_reset_3stars_gui;
	/* Stacking */
	gui_iface.update_stack_interface         = impl_update_stack_interface;
	/* Scripts */
	gui_iface.refresh_scripts_in_thread      = impl_refresh_scripts_in_thread;
	gui_iface.script_widgets_async           = impl_script_widgets_async;
	gui_iface.get_log_as_string              = impl_get_log_as_string;
	/* CCD */
	gui_iface.compute_aberration_inspector   = impl_compute_aberration_inspector;

	/* Last: from here on there is a display, so code that must defer work to
	 * the main loop rather than doing it inline can tell. */
	gui_iface.gui_registered = TRUE;
}

static void impl_apply_display_icc_compensation(gpointer p) {
	fits *fit = (fits *)p;
	if (!fit || !com.gui_icc.monitor) return;
	int depth = fit->naxes[2];
	if (depth == 1) {
		fits_change_depth(fit, 3);
		if (fit->type == DATA_FLOAT) {
			memcpy(fit->fpdata[1], fit->fdata, fit->rx * fit->ry * sizeof(float));
			memcpy(fit->fpdata[2], fit->fdata, fit->rx * fit->ry * sizeof(float));
		} else {
			memcpy(fit->pdata[1], fit->data, fit->rx * fit->ry * sizeof(WORD));
			memcpy(fit->pdata[2], fit->data, fit->rx * fit->ry * sizeof(WORD));
		}
	}
	/* Only the current image has profile state to compensate against
	 * the monitor.  For anything else this operation is a no-op. */
	if (fit_is_current_image(fit) && current_image_color_managed() && current_icc_profile()) {
		cmsHPROFILE temp = copyICCProfile(current_icc_profile());
		current_image_set_icc_profile(copyICCProfile(com.gui_icc.monitor));
		siril_colorspace_transform(fit, temp);
		current_image_set_icc_profile(temp);  /* takes ownership */
	}
	if (depth == 1) {
		size_t npixels = fit->rx * fit->ry;
		if (fit->type == DATA_FLOAT) {
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static)
#endif
			for (size_t i = 0; i < npixels; i++)
				fit->fdata[i] = (fit->fpdata[0][i] + fit->fpdata[1][i] + fit->fpdata[2][i]) / 3.f;
		} else {
#ifdef _OPENMP
#pragma omp parallel for simd num_threads(com.max_thread) schedule(static)
#endif
			for (size_t i = 0; i < npixels; i++)
				fit->data[i] = (fit->pdata[0][i] + fit->pdata[1][i] + fit->pdata[2][i]) / 3;
		}
		fits_change_depth(fit, 1);
	}
}
