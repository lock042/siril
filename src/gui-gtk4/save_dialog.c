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

#include <ctype.h>
#include <string.h>

#include "core/gui_iface.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_date.h"
#include "core/siril_log.h"
#include "core/undo.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/file_browser.h"
#include "gui-gtk4/icc_profile.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/save_dialog.h"
#include "gui-gtk4/utils.h"
#include "io/Astro-TIFF.h"
#include "io/flis_compose.h"
#include "io/image_format_fits.h"
#include "core/nde/nde_replay.h"   /* nde_history_edit_refuses_op */
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"

static image_type type_of_image = TYPEUNDEF;

static GtkNotebook *sd_notebook_format = NULL;
static GtkWidget *sd_savepopup = NULL;
static GtkWidget *sd_filenameframe = NULL;
static GtkWidget *sd_button_savepopup = NULL;
static GtkWindow *sd_control_window = NULL;
static GtkEntry *sd_savetxt_entry = NULL;
static GtkCheckButton *sd_fits_8 = NULL, *sd_fits_16s = NULL, *sd_fits_16 = NULL;
static GtkCheckButton *sd_fits_32f = NULL;
static GtkCheckButton *sd_update_hilo = NULL, *sd_checksum = NULL;
static GtkEntry *sd_size_estimate_entry = NULL;
static GtkWidget *sd_header_snapshot_btn = NULL;
static GtkScrolledWindow *sd_scrolledwindow3 = NULL;
/* "File format" choice on the FITS page (built in code, see
 * build_fits_format_choice): standard FITS first, FLIS second, always in
 * that order; which one is preselected follows the document. */
static GtkWidget *sd_format_frame = NULL;
static GtkCheckButton *sd_format_fits = NULL, *sd_format_flis = NULL;
static GtkWidget *sd_format_hint = NULL;

/* The line under the two radios: what the selected format keeps or drops
 * for THIS document. */
static void update_fits_format_hint(void) {
	if (!sd_format_hint || !sd_format_flis)
		return;
	const gboolean flis = siril_toggle_get_active(GTK_WIDGET(sd_format_flis));
	const char *txt;
	if (flis)
		txt = _("Keeps layers, masks, blend settings and the edit history. "
		        "A FLIS is still a valid FITS file: other software reads a "
		        "preview of the composite from it.");
	else if (is_current_image_flis() && flis_save_default_is_flis())
		txt = _("Writes a flattened copy of the visible layers. Layers, masks "
		        "and the edit history are not saved; the image stays layered "
		        "in Siril.");
	else
		txt = _("A single image, readable by any FITS software. The edit "
		        "history is not saved.");
	gtk_label_set_text(GTK_LABEL(sd_format_hint), txt);
}

static void on_fits_format_toggled(GtkCheckButton *b, gpointer u) {
	(void)b; (void)u;
	update_fits_format_hint();
}

/* Add the format choice above the "Sample Format" frame of the FITS page. */
static void build_fits_format_choice(void) {
	GtkWidget *page = GTK_WIDGET(gtk_builder_get_object(gui.builder, "box65"));
	if (!page || sd_format_frame)
		return;
	sd_format_frame = gtk_frame_new(NULL);
	{
		/* Bold, like the page's other frame titles. */
		GtkWidget *title = gtk_label_new(NULL);
		gchar *markup = g_markup_printf_escaped("<b>%s</b>", _("File Format"));
		gtk_label_set_markup(GTK_LABEL(title), markup);
		g_free(markup);
		gtk_frame_set_label_widget(GTK_FRAME(sd_format_frame), title);
	}
	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
	gtk_widget_set_margin_start (box, 6);
	gtk_widget_set_margin_end   (box, 6);
	gtk_widget_set_margin_top   (box, 5);
	gtk_widget_set_margin_bottom(box, 5);
	sd_format_fits = GTK_CHECK_BUTTON(gtk_check_button_new_with_label(
			_("Standard FITS image")));
	sd_format_flis = GTK_CHECK_BUTTON(gtk_check_button_new_with_label(
			_("FLIS layered image")));
	gtk_check_button_set_group(sd_format_flis, sd_format_fits);
	sd_format_hint = gtk_label_new(NULL);
	gtk_label_set_wrap(GTK_LABEL(sd_format_hint), TRUE);
	gtk_label_set_xalign(GTK_LABEL(sd_format_hint), 0.0f);
	gtk_label_set_max_width_chars(GTK_LABEL(sd_format_hint), 48);
	gtk_widget_add_css_class(sd_format_hint, "dim-label");
	gtk_box_append(GTK_BOX(box), GTK_WIDGET(sd_format_fits));
	gtk_box_append(GTK_BOX(box), GTK_WIDGET(sd_format_flis));
	gtk_box_append(GTK_BOX(box), sd_format_hint);
	gtk_frame_set_child(GTK_FRAME(sd_format_frame), box);
	gtk_box_prepend(GTK_BOX(page), sd_format_frame);
	g_signal_connect(sd_format_fits, "toggled", G_CALLBACK(on_fits_format_toggled), NULL);
	g_signal_connect(sd_format_flis, "toggled", G_CALLBACK(on_fits_format_toggled), NULL);
}

/* Preselect the format for the image about to be saved.  Run every time the
 * popup is shown: the default is a property of the document, never of what
 * was chosen last time. */
static void reset_fits_format_choice(void) {
	if (!sd_format_frame)
		return;
	/* A frame of a sequence is always a standard FITS image. */
	const gboolean offer = single_image_is_loaded();
	gtk_widget_set_visible(sd_format_frame, offer);
	const gboolean flis = offer && flis_save_proposes_flis();
	siril_toggle_set_active(GTK_WIDGET(flis ? sd_format_flis : sd_format_fits), TRUE);
	update_fits_format_hint();
}

static void save_dialog_init_statics(void) {
	if (sd_notebook_format) return;
	sd_notebook_format = GTK_NOTEBOOK(gtk_builder_get_object(gui.builder, "notebookFormat"));
	sd_savepopup = GTK_WIDGET(gtk_builder_get_object(gui.builder, "savepopup"));
	sd_filenameframe = GTK_WIDGET(gtk_builder_get_object(gui.builder, "filenameframe"));
	sd_button_savepopup = GTK_WIDGET(gtk_builder_get_object(gui.builder, "button_savepopup"));
	sd_control_window = GTK_WINDOW(GTK_APPLICATION_WINDOW(gtk_builder_get_object(gui.builder, "control_window")));
	sd_savetxt_entry = GTK_ENTRY(gtk_builder_get_object(gui.builder, "savetxt"));
	sd_fits_8 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton_save_fit8"));
	sd_fits_16s = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton_save_fit16s"));
	sd_fits_16 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton_save_fit16"));
	sd_fits_32f = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton_save_fit32f"));
	sd_update_hilo = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "checkbutton_update_hilo"));
	sd_checksum = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "checkbutton_chksum"));
	sd_size_estimate_entry = GTK_ENTRY(gtk_builder_get_object(gui.builder, "size_estimate_entry"));
	sd_header_snapshot_btn = GTK_WIDGET(gtk_builder_get_object(gui.builder, "header_snapshot_button"));
	sd_scrolledwindow3 = GTK_SCROLLED_WINDOW(gtk_builder_get_object(gui.builder, "scrolledwindow3"));
	build_fits_format_choice();
}

/* Populate the save browser's "Save as type" dropdown, one filter per writable
 * format in a fixed order.  Each filter's FIRST "*.ext" token is what the
 * browser appends when the user types a name without an extension, so it leads
 * with the preferred extension (com.pref.ext for FITS; .pgm vs .ppm chosen by
 * the image's channel count for Netpbm).  Upper-case variants follow only so
 * the file list matches existing files.  `suggested` marks the matching filter
 * default so the dropdown agrees with the pre-filled name.
 *
 * A FLIS is a FITS file (spec §10.5) and carries a FITS extension; whether a
 * save writes a FLIS or a standard FITS image is chosen in the format popup,
 * not by the extension. */
static void set_filters_save_browser(SirilFileBrowser *fb, image_type suggested) {
	gchar *fits_filter = g_strdup_printf(
			"*%s;*.fit;*.FIT;*.fits;*.FITS;*.fts;*.FTS;"
			"*.fit.fz;*.fits.fz;*.fts.fz", com.pref.ext);
	siril_file_browser_add_filter_pattern(fb, _("FITS Files (*.fit, *.fits, *.fts)"),
			fits_filter, suggested == TYPEFITS || suggested == TYPEUNDEF);
	g_free(fits_filter);

	siril_file_browser_add_filter_pattern(fb, _("BMP Files (*.bmp)"),
			"*.bmp;*.BMP", suggested == TYPEBMP);
#ifdef HAVE_LIBTIFF
	siril_file_browser_add_filter_pattern(fb, _("TIFF Files (*.tif, *.tiff)"),
			"*.tif;*.TIF;*.tiff;*.TIFF", suggested == TYPETIFF);
#endif
#ifdef HAVE_LIBJPEG
	siril_file_browser_add_filter_pattern(fb, _("JPEG Files (*.jpg, *.jpeg)"),
			"*.jpg;*.JPG;*.jpeg;*.JPEG", suggested == TYPEJPG);
#endif
#ifdef HAVE_LIBJXL
	siril_file_browser_add_filter_pattern(fb, _("JPEG XL Files (*.jxl)"),
			"*.jxl;*.JXL", suggested == TYPEJXL);
#endif
#ifdef HAVE_LIBPNG
	siril_file_browser_add_filter_pattern(fb, _("PNG Files (*.png)"),
			"*.png;*.PNG", suggested == TYPEPNG);
#endif
	/* Netpbm: the writer chooses .pgm (mono) or .ppm (colour) by channel
	 * count, so lead with the matching one for a coherent default name. */
	gboolean mono = gfit->naxes[2] == 1;
	siril_file_browser_add_filter_pattern(fb, _("Netpbm Files (*.ppm, *.pnm, *.pgm)"),
			mono ? "*.pgm;*.PGM;*.pnm;*.PNM;*.ppm;*.PPM"
			     : "*.ppm;*.PPM;*.pnm;*.PNM;*.pgm;*.PGM",
			suggested == TYPEPNM);
}

static void set_copyright_in_TIFF() {
	static GtkTextView *TIFF_txt = NULL;
	GtkTextBuffer *tbuf;
	GtkTextIter itStart, itEnd;
	gchar *copyright;

	if (TIFF_txt == NULL)
		TIFF_txt = GTK_TEXT_VIEW(gtk_builder_get_object(gui.builder, "Copyright_txt"));

	tbuf = gtk_text_view_get_buffer(TIFF_txt);

	if (com.pref.copyright && (com.pref.copyright[0] != '\0')) {
		copyright = g_strdup(com.pref.copyright);
	} else {
		copyright = g_strdup_printf("%c%s v%s", toupper(PACKAGE[0]), (char *)PACKAGE + 1, VERSION);
	}

	gtk_text_buffer_get_bounds(tbuf, &itStart, &itEnd);
	gtk_text_buffer_delete(tbuf, &itStart, &itEnd);
	gtk_text_buffer_set_text(tbuf, copyright, strlen(copyright));

	g_free(copyright);
}

static void set_description_in_TIFF() {
	static GtkTextView *TIFF_txt = NULL;
	GtkTextIter itStart, itEnd;

	if (TIFF_txt == NULL)
		TIFF_txt = GTK_TEXT_VIEW(gtk_builder_get_object(gui.builder, "Description_txt"));

	GtkTextBuffer *tbuf = gtk_text_view_get_buffer(TIFF_txt);

	gtk_text_buffer_get_bounds(tbuf, &itStart, &itEnd);
	gtk_text_buffer_delete(tbuf, &itStart, &itEnd);

	if (gtk_drop_down_get_selected(GTK_DROP_DOWN(gtk_builder_get_object(gui.builder, "combo_type_of_tiff"))) == 0) {
		gchar *astro_tiff = AstroTiff_build_header(gfit);

		gtk_text_buffer_get_end_iter(tbuf, &itEnd);
		gtk_text_buffer_insert(tbuf, &itEnd, astro_tiff, -1);
		gtk_text_buffer_get_end_iter(tbuf, &itEnd);
		gtk_text_buffer_insert(tbuf, &itEnd, "\n", 1);
		g_free(astro_tiff);
	} else {
		/* History already written in header */
		if (gfit->history) {
			GSList *list;
			for (list = gfit->history; list; list = list->next) {
				gtk_text_buffer_get_end_iter(tbuf, &itEnd);
				gtk_text_buffer_insert(tbuf, &itEnd, (gchar *)list->data, -1);
				gtk_text_buffer_get_end_iter(tbuf, &itEnd);
				gtk_text_buffer_insert(tbuf, &itEnd, "\n", 1);
			}
		}
		/* New history.  The undo stack is head=most-recent; walk it
		 * back-to-front so the TIFF description reads in chronological
		 * order. */
		for (GList *l = g_list_last(undo_get_stack(UNDO)); l; l = l->prev) {
			historic *h = (historic *)l->data;
			if (h->history[0] != '\0') {
				gtk_text_buffer_get_end_iter(tbuf, &itEnd);
				gtk_text_buffer_insert(tbuf, &itEnd, h->history, strlen(h->history));
				gtk_text_buffer_get_end_iter(tbuf, &itEnd);
				gtk_text_buffer_insert(tbuf, &itEnd, "\n", 1);
			}
		}
	}
}

static void prepare_savepopup() {
	GtkWidget *savepopup = sd_savepopup;
	GtkWidget *savetxt = sd_filenameframe;
	GtkWidget *button_savepopup = sd_button_savepopup;
	int tab;

	GtkWindow *parent = sd_control_window;

	switch (type_of_image) {
	case TYPEBMP:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving BMP"));
		tab = PAGE_MISC;
		break;
	case TYPEPNG:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving PNG"));
		tab = PAGE_MISC;
		break;
	case TYPEPNM:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving Netpbm"));
		tab = PAGE_MISC;
		break;
	case TYPEJPG:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving JPG"));
		tab = PAGE_JPG;
		break;
	case TYPEJXL:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving JPEG XL"));
		tab = PAGE_JXL;
		break;
	case TYPETIFF:
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving TIFF"));
		set_copyright_in_TIFF();
		set_description_in_TIFF();
		set_icc_description_in_TIFF();
		tab = PAGE_TIFF;
		break;
	default:
	case TYPEFITS:
		/* Same notebook page handles standard FITS and FLIS: bitpix and
		 * checksum apply equally to FLIS layer HDUs, and the page's
		 * "File Format" choice says which of the two is written. */
		gtk_window_set_title(GTK_WINDOW(savepopup), _("Saving FITS"));
		tab = PAGE_FITS;
	}

	gtk_window_set_transient_for(GTK_WINDOW(savepopup), parent);

	gtk_widget_set_visible(savetxt, FALSE);
	gtk_notebook_set_current_page(sd_notebook_format, tab);
	gtk_widget_grab_focus(button_savepopup);
}

static gchar *get_filename_and_replace_ext() {
	gchar *basename = NULL;

	/* com.seq.current is negative for anything that is not a frame of the sequence
	 * (RESULT_IMAGE, UNRELATED_IMAGE, SCALED_IMAGE); seq_get_image_filename() then
	 * returns NULL without writing into the buffer */
	if (sequence_is_loaded() && com.seq.current >= 0) {
		char fname[256] = "";
		/* set the output file name default as the current image.jpg */
		if (seq_get_image_filename(&com.seq, com.seq.current, fname))
			basename = g_path_get_basename(fname);
	}
	if (!basename)
		basename = g_path_get_basename(com.uniq && com.uniq->filename ?
				com.uniq->filename : "image");

	gboolean is_format_valid = get_type_from_filename(basename)
			& (TYPEFITS | TYPEBMP | TYPETIFF | TYPEPNG | TYPEJPG | TYPEPNM);
	if (!is_format_valid) {
		char *file_no_ext = remove_ext_from_filename(basename);
		g_free(basename);
		basename = g_strdup_printf("%s%s", file_no_ext, com.pref.ext);
		free(file_no_ext);
	}

	return basename;
}

/* Custom Save-As browser (SirilFileBrowser in save mode).  The native
 * GtkFileDialog can't report which "Save as type" filter the user picked, so
 * choosing a format no longer changed the extension — that logic now lives in
 * the browser, which owns the format dropdown and guarantees the returned path
 * carries a valid extension.  The savepopup (format-specific options) stays a
 * separate dialog, launched afterwards by on_header_save_as_button_clicked. */
static int save_dialog() {
	save_dialog_init_statics();

	GtkWindow *parent = GTK_WINDOW(sd_control_window);
	if (!GTK_IS_WINDOW(parent))
		parent = siril_get_active_window();

	SirilFileBrowser *fb = siril_file_browser_new(parent, _("Save As"));
	siril_file_browser_set_save_mode(fb, TRUE);

	gchar *fname = get_filename_and_replace_ext();
	set_filters_save_browser(fb, get_type_from_filename(fname));
	siril_file_browser_set_suggested_name(fb, fname);
	g_free(fname);
	if (com.wd)
		siril_file_browser_set_initial_folder(fb, com.wd);

	gint res = siril_file_browser_run(fb);
	if (res != GTK_RESPONSE_ACCEPT)
		return res;

	gchar *path = siril_file_browser_get_path(fb);
	if (!path)
		return GTK_RESPONSE_CANCEL;

	/* The browser guarantees a valid extension, so the format is simply read
	 * back from the path (falling back to FITS should it ever be unknown). */
	type_of_image = get_type_from_filename(path);
	if (type_of_image == TYPEUNDEF)
		type_of_image = TYPEFITS;

	gtk_editable_set_text(GTK_EDITABLE(sd_savetxt_entry), path);
	prepare_savepopup();
	g_free(path);

	return GTK_RESPONSE_ACCEPT;
}

// idle function executed at the end of the Save Data processing
static gboolean end_save(gpointer p) {
	struct savedial_data *args = (struct savedial_data *) p;
	stop_processing_thread();

	if (args->retval)
		siril_message_dialog(GTK_MESSAGE_ERROR, _("Error"), _("File saving failed. Check the logs for more info."));

	gtk_editable_set_text(GTK_EDITABLE(args->entry), "");
	gtk_widget_set_visible(sd_savepopup, FALSE);
	reactivate_parent(sd_savepopup);
	display_filename(); // update filename display
	adjust_sellabel();
	gui_function(set_precision_switch, NULL);
	set_cursor_waiting(FALSE);
	gui_function(update_MenuItem, NULL);

	g_free(args->copyright);
	g_free(args->description);
	free(args);
	return FALSE;
}

static gboolean test_for_viewer_mode() {
	gboolean confirm = TRUE;
	if (get_display_mode_from_menu() != LINEAR_DISPLAY && !com.pref.gui.silent_linear) {
		confirm = siril_confirm_dialog_and_remember(_("Viewer mode is not linear"),
				_("You are saving an image that is displayed in a non linear mode. "
						"What you see is not what you will get. Switch the viewer mode to linear to save what you see."), _("Save Anyway"), &com.pref.gui.silent_linear);
	}
	return confirm;
}

/* FALSE if the user does not want to lose what is still in a damaged file. */
static gboolean may_save_over(const gchar *filename) {
	gchar *lost = flis_save_would_lose(filename);
	if (!lost)
		return TRUE;
	gchar *name = g_path_get_basename(filename);
	gchar *text = g_strdup_printf(_("Some parts of %s could not be read when it was opened: %s.\n\n"
			"Saving the image under this name replaces the file, and these parts are lost for good. "
			"Save under another name to keep the file."), name, lost);
	const gboolean confirm = siril_confirm_dialog(_("Replace an incompletely read file?"), text, _("Save"));
	g_free(text);
	g_free(name);
	g_free(lost);
	return confirm;
}

static void initialize_data(gpointer p) {
	struct savedial_data *args = (struct savedial_data *) p;

	save_dialog_init_statics();
	GtkCheckButton *fits_8 = sd_fits_8;
	GtkCheckButton *fits_16s = sd_fits_16s;
	GtkCheckButton *fits_16 = sd_fits_16;
	GtkCheckButton *update_hilo = sd_update_hilo;
	GtkCheckButton *checksum = sd_checksum;
#ifdef HAVE_LIBJPEG
	GtkSpinButton *qlty_spin_button = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "quality_spinbutton"));
	args->quality = gtk_spin_button_get_value_as_int(qlty_spin_button);
#endif
#ifdef HAVE_LIBJXL
	GtkSpinButton *quality_spin_button = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "jxl_quality_spinbutton"));
	args->jxl_quality = gtk_spin_button_get_value_as_int(quality_spin_button);
	GtkSpinButton *effort_spin_button = GTK_SPIN_BUTTON(gtk_builder_get_object(gui.builder, "jxl_effort_spinbutton"));
	args->jxl_effort = gtk_spin_button_get_value_as_int(effort_spin_button);
	GtkCheckButton *toggle_button_8bit = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "jxl_force_8bit"));
	args->jxl_force_8bit = siril_toggle_get_active(GTK_WIDGET(toggle_button_8bit));
#endif
#ifdef HAVE_LIBTIFF
	GtkCheckButton *button_8 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton8bits"));
	GtkCheckButton *button_32 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton32bits"));
	args->bitspersamples = siril_toggle_get_active(GTK_WIDGET(button_8)) ? 8 : siril_toggle_get_active(GTK_WIDGET(button_32)) ? 32 : 16;
	get_tif_data_from_ui(gfit, &args->description, &args->copyright);
	args->tiff_compression = get_tiff_compression();
#endif
	args->entry = sd_savetxt_entry;
	args->filename = gtk_editable_get_text(GTK_EDITABLE(args->entry));
	/* FITS only (the worker ignores it otherwise).  A sequence frame has no
	 * format choice and is always a standard FITS image. */
	args->flis_save_choice =
		(single_image_is_loaded() && sd_format_flis
		 && siril_toggle_get_active(GTK_WIDGET(sd_format_flis)))
			? FLIS_SAVE_AS_FLIS : FLIS_SAVE_FLATTEN;

	if (siril_toggle_get_active(GTK_WIDGET(fits_8)))
		args->bitpix = BYTE_IMG;
	else if (siril_toggle_get_active(GTK_WIDGET(fits_16s)))
		args->bitpix = SHORT_IMG;
	else if (siril_toggle_get_active(GTK_WIDGET(fits_16)))
		args->bitpix = USHORT_IMG;
	else
		args->bitpix = FLOAT_IMG;

	args->update_hilo = siril_toggle_get_active(GTK_WIDGET(update_hilo));
	args->checksum = siril_toggle_get_active(GTK_WIDGET(checksum));
}

#ifdef HAVE_LIBJPEG
static long calculate_jpeg_size(struct savedial_data *args) {
    gchar *tmp_template;
    int fd;
    long file_size = -1;

    /* Build a secure temporary filename template */
    tmp_template = g_build_filename(
        g_get_tmp_dir(),
        "siril-preview-XXXXXX.jpg",
        NULL
    );

    fd = g_mkstemp(tmp_template);
    if (fd == -1) {
        g_warning("Failed to create temporary file: %s", g_strerror(errno));
        g_free(tmp_template);
        return -1;
    }

    /* We only need the filename; savejpg() will reopen it */
    close(fd);

    /* Save JPEG */
    fits *image = flis_export_image_trial();
    const int failed = !image || savejpg(tmp_template, image, args->quality, FALSE);
    flis_export_image_free(image);
    if (failed) {
        siril_log_debug("Failed to save JPEG to temporary file");
        goto cleanup;
    }

    /* Get file size */
    GStatBuf stat_buf;
    if (g_stat(tmp_template, &stat_buf) == 0) {
        file_size = (long) stat_buf.st_size;
    } else {
        g_warning("Unable to stat '%s': %s", tmp_template, g_strerror(errno));
    }

cleanup:
    if (g_unlink(tmp_template) != 0) {
        siril_log_debug("g_unlink() failed for temp file\n");
    }

    g_free(tmp_template);
    return file_size;
}

struct jpeg_size_result {
    struct savedial_data *args;
    gchar *txt;
};

static gboolean end_calculate_jpeg_size(gpointer p) {
    struct jpeg_size_result *res = p;

    gtk_editable_set_text(GTK_EDITABLE(sd_size_estimate_entry), res->txt);

    stop_processing_thread();
    set_cursor_waiting(FALSE);

    g_free(res->txt);
    g_free(res->args->copyright);
    g_free(res->args->description);
    free(res->args);
    g_free(res);

    return FALSE;
}

static gpointer calculate_jpeg_size_thread(gpointer p) {
    struct savedial_data *args = p;
    long file_size = calculate_jpeg_size(args);

    struct jpeg_size_result *res = g_new0(struct jpeg_size_result, 1);
    res->args = args;
    res->txt = g_format_size_full(file_size, G_FORMAT_SIZE_IEC_UNITS);

    siril_add_idle(end_calculate_jpeg_size, res);
    return NULL;
}

#else

static gboolean end_calculate_jpeg_size(gpointer p) {
    stop_processing_thread();
    set_cursor_waiting(FALSE);
    return FALSE;
}

static gpointer calculate_jpeg_size_thread(gpointer p) {
	printf("Should not happen\n");
	siril_add_idle(end_calculate_jpeg_size, NULL);
	return NULL;
}

#endif

static gpointer mini_save_dialog(gpointer p) {
	struct savedial_data *args = (struct savedial_data *) p;
#ifdef HAVE_LIBPNG
	uint32_t bytes_per_sample;
#endif
	args->retval = 0;
	gui_iface.preview_op_begin();

	if (args->filename[0] != '\0') {
		/* The formats without layers get what is on screen; the FITS case
		 * below has its own rules (flis_save_document). */
		fits *image = type_of_image == TYPEFITS ? gfit : flis_export_image_new();
		if (!image) {
			args->retval = 1;
			gui_iface.preview_op_end(FALSE);
			siril_add_idle(end_save, args);
			return NULL;
		}
		switch (type_of_image) {
		case TYPEBMP:
			args->retval = savebmp(args->filename, image);
			break;
#ifdef HAVE_LIBJPEG
		case TYPEJPG:;
			args->retval = savejpg(args->filename, image, args->quality, TRUE);
			break;
#endif
#ifdef HAVE_LIBJXL
		case TYPEJXL:
			args->retval = savejxl(args->filename, image, args->jxl_effort, args->jxl_quality, args->jxl_force_8bit);
			break;
#endif
#ifdef HAVE_LIBTIFF
		case TYPETIFF:
			args->retval = savetif(args->filename, image, args->bitspersamples, args->description, args->copyright, args->tiff_compression, TRUE, TRUE);
			break;
#endif
#ifdef HAVE_LIBPNG
		case TYPEPNG:
			bytes_per_sample = gfit->orig_bitpix != BYTE_IMG ? 2 : 1;
			args->retval = savepng(args->filename, image, bytes_per_sample, image->naxes[2] == 3);
			break;
#endif
		default:
			type_of_image = TYPEFITS;
			/* no break */
		case TYPEFITS:;
			/* A flattened copy leaves the depth of the layers alone */
			const gboolean layered = is_current_image_flis();
			GArray *depths = NULL;
			if (layered && args->flis_save_choice != FLIS_SAVE_AS_FLIS) {
				depths = g_array_new(FALSE, FALSE, sizeof(int));
				for (GSList *l = com.uniq->layers; l; l = l->next)
					g_array_append_val(depths, ((flis_layer_t *)l->data)->fit->bitpix);
			}
			gfit->bitpix = args->bitpix;
			/* Check if MIPS-HI and MIPS-LO must be updated. If yes,
			 * Values are taken from the layer 0 */
			if (args->update_hilo) {
				gfit->keywords.hi = gui.hi;
				gfit->keywords.lo = gui.lo;
				if (gfit->orig_bitpix == BYTE_IMG
						&& (gfit->keywords.hi > UCHAR_MAX || gfit->keywords.lo > UCHAR_MAX)) {
					gfit->keywords.hi = UCHAR_MAX;
					gfit->keywords.lo = 0;
				} else if (gfit->orig_bitpix == SHORT_IMG
						&& (gfit->keywords.hi > SHRT_MAX || gfit->keywords.lo > SHRT_MAX)) {
					gfit->keywords.hi = UCHAR_MAX;
					gfit->keywords.lo = 0;
				}
				if (gfit->orig_bitpix == BYTE_IMG && gfit->bitpix != BYTE_IMG) {
					gfit->keywords.hi = USHRT_MAX;
					gfit->keywords.lo = 0;
				}
			} else {
				gfit->keywords.hi = 0;
				gfit->keywords.lo = 0;
			}
			gfit->checksum = args->checksum;
			/* the depth was chosen for the file, not for the active layer */
			if (layered) {
				for (GSList *l = com.uniq->layers; l; l = l->next)
					((flis_layer_t *)l->data)->fit->bitpix = args->bitpix;
			}
			/* The format was chosen on the main thread (the popup's "File
			 * Format" radios, read by initialize_data) — GTK calls must
			 * never happen here, this runs on a worker thread.
			 * flis_save_document() covers the four cases (FLIS or standard
			 * FITS, from a layered or a plain image) and records the
			 * resulting file state on com.uniq. */
			if (single_image_is_loaded())
				args->retval = flis_save_document(args->filename,
						args->flis_save_choice == FLIS_SAVE_AS_FLIS);
			else
				args->retval = savefits(args->filename, gfit);
			if (depths) {
				guint i = 0;
				for (GSList *l = com.uniq->layers; l; l = l->next, i++)
					((flis_layer_t *)l->data)->fit->bitpix = g_array_index(depths, int, i);
				g_array_free(depths, TRUE);
			}
			break;
		case TYPEPNM:
			args->retval = saveNetPBM(args->filename, image);
			break;
		}
		flis_export_image_free(image);
	}
	gui_iface.preview_op_end(FALSE);
	siril_add_idle(end_save, args);
	return NULL;
}

void set_entry_filename() {
	if (sequence_is_loaded() && !single_image_is_loaded()) {
		char filename[256] = "";
		/* set the output file name default as the current image.jpg */
		GtkEntry *entry = sd_savetxt_entry;
		if (!seq_get_image_filename(&com.seq, com.seq.current, filename))
			return;
		char *file_no_ext = remove_ext_from_filename(filename);
		gtk_editable_set_text(GTK_EDITABLE(entry), file_no_ext);
		free(file_no_ext);
	}
}

void on_savetxt_changed(GtkEditable *editable, gpointer user_data) {
	GtkEntry *entry = GTK_ENTRY(editable);
	GtkWidget *button = sd_button_savepopup;

	const gchar *name = gtk_editable_get_text(GTK_EDITABLE(entry));
	gtk_widget_set_sensitive(button, (*name != '\0'));
}

void on_size_estimate_toggle_toggled(GtkCheckButton *button, gpointer user_data) {
	struct savedial_data *args = calloc(1, sizeof(struct savedial_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return;
	}
	initialize_data(args);

	if (!processing_is_job_active() && siril_toggle_get_active(GTK_WIDGET(button))) {
		if (!processing_is_job_active()) {
			if (!start_in_new_thread(calculate_jpeg_size_thread, args)) {
				g_free(args->copyright);
				g_free(args->description);
				free(args);
			}
			return;
		}
	}
	// Clear preview size
	gtk_editable_set_text(GTK_EDITABLE(sd_size_estimate_entry), "");

	g_free(args->description);
	g_free(args->copyright);
	free (args);
}

void on_quality_spinbutton_value_changed(GtkSpinButton *button, gpointer user_data) {
	if (siril_toggle_get_active(GTK_WIDGET(GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "size_estimate_toggle"))))) {
		struct savedial_data *args = calloc(1, sizeof(struct savedial_data));
		if (!args) {
			PRINT_ALLOC_ERR;
			return;
		}
		initialize_data(args);
		if (!processing_is_job_active()) {
			if (!start_in_new_thread(calculate_jpeg_size_thread, args)) {
				g_free(args->copyright);
				g_free(args->description);
				free(args);
			}
		} else {
			g_free(args->description);
			g_free(args->copyright);
			free (args);
			return;
		}
	}
}

static gboolean save_from_popup(gpointer p) {
	struct savedial_data *args = calloc(1, sizeof(struct savedial_data));

	set_cursor_waiting(TRUE);
	initialize_data(args);
	if (test_for_viewer_mode() && (!(type_of_image & (TYPEFITS | TYPEUNDEF)) || may_save_over(args->filename))) {
		if (!start_in_new_thread(mini_save_dialog, args)) {
			g_free(args->copyright);
			g_free(args->description);
			free(args);
		}
	} else {
		g_free(args->copyright);
		g_free(args->description);
		free(args);
		siril_add_idle(end_generic, NULL);
	}
	return G_SOURCE_REMOVE;
}

void on_button_savepopup_clicked(GtkButton *button, gpointer user_data) {
	g_idle_add(save_from_popup, NULL);	/* it can ask: not within the click */
}

void on_savetxt_activate(GtkEntry *entry, gpointer user_data) {
	g_idle_add(save_from_popup, NULL);
}

void on_button_cancelpopup_clicked(GtkButton *button, gpointer user_data) {
	gtk_widget_set_visible(sd_savepopup, FALSE);
	reactivate_parent(sd_savepopup);
}

void on_header_save_as_button_clicked() {
	if (single_image_is_loaded() || sequence_is_loaded()) {
		if (nde_history_edit_refuses_op(_("Saving")))
			return;
		/* Ensure the savepopup statics are populated before
		 * save_dialog() touches sd_savetxt_entry on its first run.
		 * prepare_savepopup() also calls save_dialog_init_statics(),
		 * but it runs AFTER the use site below — so on the first Save
		 * As of a session those widgets are NULL and GTK_CRITICAL
		 * warnings fire.  Init here is idempotent (the helper guards
		 * on sd_notebook_format). */
		save_dialog_init_statics();
		if (save_dialog() != GTK_RESPONSE_ACCEPT) {
			/* Native file dialog dismissed without a selection.  Focus is
			 * already handed back to the parent inside siril_fc_run(); just
			 * bail out without showing the format popup. */
			return;
		}
		{
			GtkWidget *savepopup = sd_savepopup;
			/* now it is not needed for some formats */
			if (type_of_image & (TYPEBMP | TYPEPNG | TYPEPNM)) {
				struct savedial_data *args = calloc(1, sizeof(struct savedial_data));

				set_cursor_waiting(TRUE);
				initialize_data(args);
				if (test_for_viewer_mode()) {
					if (!start_in_new_thread(mini_save_dialog, args)) {
						g_free(args->description);
						g_free(args->copyright);
						free(args);
					}
				} else {
					g_free(args->copyright);
					g_free(args->description);
					free(args);
					siril_add_idle(end_generic, NULL);
				}
			} else {
				GtkWindow *parent = siril_get_active_window();
				if (!GTK_IS_WINDOW(parent)) {
					parent = sd_control_window;
				}
				gtk_window_set_transient_for(GTK_WINDOW(savepopup), parent);
				gtk_widget_set_visible(savepopup, TRUE);
				gtk_window_present(GTK_WINDOW(savepopup));
			}
		}
	}
}

static gboolean snapshot_notification_close(gpointer user_data) {
	GtkWidget *popover = GTK_WIDGET(user_data);
	/* gtk_widget_set_visible(FALSE) hides the popover widget but does
	 * NOT release the GTK4 popover input grab — that grab keeps
	 * swallowing every click in the application until the popover is
	 * finalised.  gtk_popover_popdown() ends the grab cleanly; we then
	 * unparent so the popover is freed once its remaining refs (the
	 * paintable / Cairo surface chain) drop. */
	if (GTK_IS_POPOVER(popover)) {
		gtk_popover_popdown(GTK_POPOVER(popover));
		gtk_widget_unparent(popover);
	}
	return FALSE;
}

/* Build a self-contained notification popover.
 *
 * Parented to the headerbar (the only ancestor that reliably makes the
 * popover surface appear in GTK4 for this caller — control_window
 * parenting silently fails to popup, and parenting directly to the
 * snapshot GtkMenuButton crashes inside realize because GtkMenuButton
 * already owns its own popover machinery).
 *
 * For the pointing_to anchor we use `snapshot_button_box` — the plain
 * GtkBox inside the menubutton.  Its bounds are equivalent to the
 * menubutton's for positioning purposes, and as a regular widget it
 * doesn't have any of the menubutton-specific gotchas that the earlier
 * compute_bounds(menubutton, headerbar) call appeared to trip on
 * (which silently produced wrong coordinates → popover anchored at
 * the centre of the headerbar instead of under the button). */
static GtkWidget *snapshot_notification(GtkWidget *anchor_btn, const gchar *filename, GdkPaintable *paintable) {
	gchar *text;
	if (filename)
		text = g_strdup_printf(_("Snapshot <b>%s</b> was saved into the working directory."), filename);
	else
		text = g_strdup(_("Snapshot was saved into the clipboard."));

	GtkWidget *popover = gtk_popover_new();
	/* Don't grab input — this is a transient toast that shouldn't
	 * dismiss when the user clicks elsewhere in the app. */
	gtk_popover_set_autohide(GTK_POPOVER(popover), FALSE);

	/* Walk up from the snapshot button to its containing headerbar. */
	GtkWidget *parent = NULL;
	if (anchor_btn) {
		for (GtkWidget *p = gtk_widget_get_parent(anchor_btn); p; p = gtk_widget_get_parent(p)) {
			if (GTK_IS_HEADER_BAR(p)) { parent = p; break; }
		}
	}
	if (!parent && gui.builder) {
		GObject *obj = gtk_builder_get_object(gui.builder, "headerbar");
		if (GTK_IS_WIDGET(obj)) parent = GTK_WIDGET(obj);
	}
	if (parent) {
		gtk_widget_set_parent(popover, parent);
		/* Anchor on the menubutton's inner GtkBox rather than the
		 * menubutton itself.  Inner-widget bounds compute reliably,
		 * the menubutton's apparently don't. */
		GtkWidget *anchor_widget = NULL;
		if (gui.builder) {
			GObject *box_obj = gtk_builder_get_object(gui.builder, "snapshot_button_box");
			if (GTK_IS_WIDGET(box_obj)) anchor_widget = GTK_WIDGET(box_obj);
		}
		if (!anchor_widget) anchor_widget = anchor_btn;
		if (anchor_widget && anchor_widget != parent) {
			graphene_rect_t bounds;
			if (gtk_widget_compute_bounds(anchor_widget, parent, &bounds)) {
				GdkRectangle rect = {
					(int) bounds.origin.x, (int) bounds.origin.y,
					(int) bounds.size.width, (int) bounds.size.height,
				};
				gtk_popover_set_pointing_to(GTK_POPOVER(popover), &rect);
			}
		}
	}

	GtkWidget *box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
	GtkWidget *image;
	if (paintable) {
		int iw = gdk_paintable_get_intrinsic_width(paintable);
		int ih = gdk_paintable_get_intrinsic_height(paintable);
		/* Fit the thumbnail into a 256-px square: scale so the larger
		 * dimension hits 256 and the other shrinks proportionally. */
		const int MAX_DIM = 256;
		int tw = MAX_DIM, th = MAX_DIM;
		if (iw > 0 && ih > 0) {
			if (iw >= ih) {
				tw = MAX_DIM;
				th = (int) ((float) ih * MAX_DIM / (float) iw);
			} else {
				th = MAX_DIM;
				tw = (int) ((float) iw * MAX_DIM / (float) ih);
			}
		}
		image = gtk_picture_new_for_paintable(paintable);
		gtk_picture_set_content_fit(GTK_PICTURE(image), GTK_CONTENT_FIT_CONTAIN);
		gtk_picture_set_can_shrink(GTK_PICTURE(image), TRUE);
		gtk_widget_set_size_request(image, tw, th);
	} else {
		image = gtk_image_new_from_icon_name("dialog-information-symbolic");
	}
	gtk_widget_set_margin_start(image, 10);
	gtk_widget_set_margin_end(image, 10);
	gtk_widget_set_margin_top(image, 10);
	gtk_widget_set_margin_bottom(image, 10);
	gtk_box_append(GTK_BOX(box), image);

	GtkWidget *label = gtk_label_new(NULL);
	gtk_label_set_markup(GTK_LABEL(label), text);
	gtk_label_set_wrap(GTK_LABEL(label), TRUE);
	gtk_label_set_wrap_mode(GTK_LABEL(label), PANGO_WRAP_WORD);
	/* With wrap enabled, GTK4 derives the label's natural width from
	 * width-chars.  Without it, the natural width collapses to the
	 * longest single word and the popover-box ends up squeezing the
	 * label down to a one-word-per-line column.  width-chars sets the
	 * target line length; max-width-chars caps growth on very long
	 * filenames. */
	gtk_label_set_width_chars(GTK_LABEL(label), 30);
	gtk_label_set_max_width_chars(GTK_LABEL(label), 50);
	gtk_label_set_xalign(GTK_LABEL(label), 0.0f);
	/* xalign positions the text inside the label's allocation but
	 * doesn't shrink the allocation itself.  halign=START + hexpand=FALSE
	 * makes the label widget request just its natural width so the
	 * popover doesn't carry a wide empty strip on the right. */
	gtk_widget_set_halign(label, GTK_ALIGN_START);
	gtk_widget_set_hexpand(label, FALSE);
	gtk_widget_set_margin_start(label, 10);
	gtk_widget_set_margin_end(label, 10);
	gtk_widget_set_margin_top(label, 10);
	gtk_widget_set_margin_bottom(label, 10);
	gtk_box_append(GTK_BOX(box), label);

	gtk_popover_set_child(GTK_POPOVER(popover), box);
	gtk_popover_popup(GTK_POPOVER(popover));
	g_free(text);
	return popover;
}

void on_header_snapshot_button_clicked(gboolean clipboard) {
	gchar *timestamp, *filename;
	GtkWidget *widget;
	const gchar *area[] = {"drawingarear", "drawingareag", "drawingareab", "drawingareargb" };

	/* Dismiss the snapshot menu popover (it doesn't auto-popdown on
	 * action-button clicks the way GtkPopoverMenu would).  Without this
	 * the popover's input grab swallows every subsequent click and the
	 * application appears frozen until the menu times out — which it
	 * won't, since it has no timeout.  Safe to call when invoked from
	 * a keyboard shortcut (the popover is hidden/popped-down already). */
	GObject *snap_menu = gtk_builder_get_object(gui.builder, "snapshot_menu");
	if (snap_menu && GTK_IS_POPOVER(snap_menu))
		gtk_popover_popdown(GTK_POPOVER(snap_menu));

	widget = GTK_WIDGET(gtk_builder_get_object(gui.builder, area[gui.cvport]));
	timestamp = build_timestamp_filename();
	filename = g_strdup_printf("%s.png", timestamp);

	g_free(timestamp);
	/* create cr from the surface */
	int width = max(gfit->rx, gtk_widget_get_width(widget));
	int height = max(gfit->ry, gtk_widget_get_height(widget));
	/* Phase 2 removed view->full_surface; create a fresh image surface
	 * (cairo_surface_create_similar needed a non-NULL template). */
	cairo_surface_t *surface = cairo_image_surface_create(CAIRO_FORMAT_ARGB32, width, height);
	cairo_t *cr = cairo_create(surface);

	/* add image and all annotations if available */
	add_image_and_label_to_cairo(cr, gui.cvport);

	cairo_destroy(cr);

	double z = get_zoom_val();

	gint x1 = max(0, (int) gui.display_offset.x);
	gint y1 = max(0, (int) gui.display_offset.y);

	/* crop to the displayed image, not the canvas around it */
	gint x2 = min(gfit->rx * z + (int) gui.display_offset.x, gtk_widget_get_width(widget));
	gint y2 = min(gfit->ry * z + (int) gui.display_offset.y, gtk_widget_get_height(widget));
	if (x2 <= x1 || y2 <= y1) {
		cairo_surface_destroy(surface);
		g_free(filename);
		return;
	}

	/* Crop into a fresh ARGB32 image surface, then build a GdkTexture
	 * from it.  Cairo sub-surfaces aren't image surfaces and don't have
	 * a get_data accessor, so we paint the cropped region into a new
	 * image surface that the memory-texture helper can wrap. */
	cairo_surface_t *sub = cairo_image_surface_create(
		CAIRO_FORMAT_ARGB32, x2 - x1, y2 - y1);
	cairo_t *scr = cairo_create(sub);
	cairo_set_source_surface(scr, surface, -x1, -y1);
	cairo_paint(scr);
	cairo_destroy(scr);
	cairo_surface_destroy(surface);

	GdkTexture *tex = siril_texture_from_cairo_surface(sub);

	/* Build a small thumbnail texture (max 256 px on the long edge) for
	 * the notification popover.  Without this the popover would size
	 * itself to the snapshot's intrinsic dimensions — GtkPicture's
	 * natural size is its paintable's intrinsic size, and set_size_request
	 * only sets the minimum.  Done before destroying `sub` so we can
	 * scale in cairo. */
	GdkTexture *thumb_tex = NULL;
	{
		const int MAX_DIM = 256;
		int w = x2 - x1, h = y2 - y1;
		if (w > 0 && h > 0) {
			int tw, th;
			if (w >= h) { tw = MAX_DIM; th = (int) ((float) h * MAX_DIM / (float) w); }
			else        { th = MAX_DIM; tw = (int) ((float) w * MAX_DIM / (float) h); }
			if (tw < 1) tw = 1;
			if (th < 1) th = 1;
			cairo_surface_t *thumb_surf = cairo_image_surface_create(
				CAIRO_FORMAT_ARGB32, tw, th);
			cairo_t *tcr = cairo_create(thumb_surf);
			cairo_scale(tcr, (double) tw / (double) w, (double) th / (double) h);
			cairo_set_source_surface(tcr, sub, 0, 0);
			cairo_paint(tcr);
			cairo_destroy(tcr);
			thumb_tex = siril_texture_from_cairo_surface(thumb_surf);
			cairo_surface_destroy(thumb_surf);
		}
	}
	cairo_surface_destroy(sub);

	if (!tex) {
		if (thumb_tex) g_object_unref(thumb_tex);
		g_free(filename);
		return;
	}

	GdkPaintable *thumb_paintable = thumb_tex ? GDK_PAINTABLE(thumb_tex) : GDK_PAINTABLE(tex);

	if (clipboard) {
		GdkClipboard *cb = gdk_display_get_clipboard(gdk_display_get_default());
		gdk_clipboard_set_texture(cb, tex);
		siril_log_message(_("Snapshot copied to clipboard.\n"));
		GtkWidget *popover = snapshot_notification(sd_header_snapshot_btn, NULL,
		                                           thumb_paintable);
		g_timeout_add(5000, (GSourceFunc) snapshot_notification_close, (gpointer) popover);
	} else {
		GFile *file = g_file_new_build_filename(com.wd, filename, NULL);
		gchar *path = g_file_get_path(file);
		/* gdk_texture_save_to_png is synchronous, but PNG-encoding a
		 * screen-sized snapshot is fast enough (single-digit ms) that
		 * the async dance with gdk_pixbuf_save_to_stream_async isn't
		 * worth keeping just to dodge a brief main-loop hitch. */
		gboolean ok = path && gdk_texture_save_to_png(tex, path);
		if (ok) {
			gchar *basename = g_file_get_basename(file);
			siril_log_message(_("Snapshot %s saved into the working directory.\n"), basename);
			GtkWidget *popover = snapshot_notification(sd_header_snapshot_btn,
			                                           basename, thumb_paintable);
			g_timeout_add(5000, (GSourceFunc) snapshot_notification_close, (gpointer) popover);
			g_free(basename);
		} else {
			siril_log_message(_("Cannot take snapshot\n"));
		}
		g_free(path);
		g_object_unref(file);
	}
	g_object_unref(tex);
	if (thumb_tex) g_object_unref(thumb_tex);
	g_free(filename);
}

#undef NEW_SIZE

/* The header "Save" button: overwrite the current file without a dialog —
 * when it is clear what should be written.
 *   - The file was last read or written as a FLIS: it stays a FLIS.
 *   - Otherwise, a plain image with no mask: a standard FITS image.
 *   - Otherwise the file is a standard FITS image but the document has since
 *     become layered or gained masks, which that format cannot hold: ask, with the
 *     same format popup Save As uses (FLIS preselected). */
void on_header_save_button_clicked() {
	if (!single_image_is_loaded() || !com.uniq->fileexist)
		return;
	if (nde_history_edit_refuses_op(_("Saving")))
		return;

	gboolean as_flis;
	if (com.uniq->file_is_flis) {
		as_flis = TRUE;
	} else if (!flis_save_proposes_flis()) {
		as_flis = FALSE;
	} else {
		save_dialog_init_statics();
		type_of_image = TYPEFITS;
		gtk_editable_set_text(GTK_EDITABLE(sd_savetxt_entry), com.uniq->filename);
		prepare_savepopup();
		GtkWindow *parent = siril_get_active_window();
		if (!GTK_IS_WINDOW(parent))
			parent = sd_control_window;
		gtk_window_set_transient_for(GTK_WINDOW(sd_savepopup), parent);
		gtk_widget_set_visible(sd_savepopup, TRUE);
		gtk_window_present(GTK_WINDOW(sd_savepopup));
		return;
	}
	if (!may_save_over(com.uniq->filename) || !single_image_is_loaded())
		return;
	set_cursor_waiting(TRUE);
	gui_iface.preview_op_begin();
	flis_save_document(com.uniq->filename, as_flis);
	gui_iface.preview_op_end(FALSE);
	set_cursor_waiting(FALSE);
}

void on_savepopup_show(GtkWidget *widget, gpointer user_data) {
	save_dialog_init_statics();
	GtkScrolledWindow *scrolled_window = sd_scrolledwindow3;
	gint height, width;

	if (type_of_image & TYPETIFF) {
		GtkCheckButton *b16 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton16bits"));
		GtkCheckButton *b32 = GTK_CHECK_BUTTON(gtk_builder_get_object(gui.builder, "radiobutton32bits"));
		siril_toggle_set_active(GTK_WIDGET(b32), gfit->type == DATA_FLOAT);
		siril_toggle_set_active(GTK_WIDGET(b16), gfit->type == DATA_USHORT);
		width = 400;
		height = 100;
	} else {
		width = 100;
		height = 50;
	}
	/* we need to handle TYPEUNDEF in the case the extension
	 * is not explicitly written. In this case the FITS format will be chosen
	 */
	if (type_of_image & (TYPEFITS | TYPEUNDEF)) {
		GtkCheckButton *b16bitu = sd_fits_16;
		GtkCheckButton *b32bits = sd_fits_32f;
		siril_toggle_set_active(GTK_WIDGET(b32bits), gfit->type == DATA_FLOAT);
		siril_toggle_set_active(GTK_WIDGET(b16bitu), gfit->type == DATA_USHORT);
		reset_fits_format_choice();
	}

	gtk_scrolled_window_set_min_content_height(scrolled_window, height);
	gtk_scrolled_window_set_min_content_width(scrolled_window, width);
}

void on_combo_type_of_tiff_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	(void)obj;
	(void)pspec;
	set_description_in_TIFF();
}

gboolean get_tiff_compression(void) {
	if (!com.headless) {
		GtkCheckButton *button = GTK_CHECK_BUTTON(GTK_WIDGET(gtk_builder_get_object(gui.builder, "radiobuttonCompDeflate")));
		if (siril_toggle_get_active(GTK_WIDGET(button)))
			return TRUE;
	}
	return FALSE;
}

void get_tif_data_from_ui(fits *fit, gchar **description, gchar **copyright) {
	if (!com.script && !com.headless) {
		/*******************************************************************
		 * If the user saves a tif from the graphical menu, he can set
		 * the Description and the Copyright of the Image
		 ******************************************************************/

		GtkTextIter itDebut;
		GtkTextIter itFin;

		GtkTextView *description_txt_view = GTK_TEXT_VIEW(GTK_WIDGET(gtk_builder_get_object(gui.builder, "Description_txt")));
		GtkTextBuffer *desbuf = gtk_text_view_get_buffer(description_txt_view);
		gtk_text_buffer_get_start_iter(desbuf, &itDebut);
		gtk_text_buffer_get_end_iter(desbuf, &itFin);
		*description = gtk_text_buffer_get_text(desbuf, &itDebut, &itFin, TRUE);

		GtkTextView *copyright_txt_view = GTK_TEXT_VIEW(GTK_WIDGET(gtk_builder_get_object(gui.builder, "Copyright_txt")));
		GtkTextBuffer *copybuf = gtk_text_view_get_buffer(copyright_txt_view);
		gtk_text_buffer_get_start_iter(copybuf, &itDebut);
		gtk_text_buffer_get_end_iter(copybuf, &itFin);
		*copyright = gtk_text_buffer_get_text(copybuf, &itDebut, &itFin, TRUE);

	}
}
