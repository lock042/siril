/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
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

#include <float.h>
#include <stdio.h>
#include <string.h>

#include "algos/astrometry_solver.h"
#include "algos/photometric_cc.h"
#include "algos/siril_wcs.h"
#include "algos/spcc.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_joint.h"
#include "core/nde/nde_replay.h"
#include "core/op_descriptors.h"
#include "core/processing.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "core/siril_update.h"
#include "core/undo.h"
#include "gui-gtk4/dialogs.h"
#include "gui-gtk4/flis_gui.h"
#include "gui-gtk4/image_interactions.h"
#include "gui-gtk4/message_dialog.h"
#include "gui-gtk4/nde_editors.h"
#include "gui-gtk4/photometric_cc.h"
#include "gui-gtk4/progress_and_log.h"
#include "gui-gtk4/siril_plot.h"
#include "gui-gtk4/utils.h"
#include "io/healpix/fluxcache_cat.h"
#include "io/healpix/healpix_cat.h"
#include "io/image_format_flis.h"
#include "io/local_catalogues.h"

#define MIN_PLOT 336.0
#define MAX_PLOT 1020.0

// Uncomment the next line to enable more verbose debug reporting
//#define SPCC_DEBUG_TEST

#ifdef SPCC_DEBUG_TEST
#define DEBUG_SPCC 1
#else
#define DEBUG_SPCC 0
#endif
#define spcc_debug_print(fmt, ...) \
	do { if (DEBUG_TEST && DEBUG_SPCC) fprintf(stdout, fmt, ##__VA_ARGS__); } while (0)

static gboolean spcc_filters_initialized = FALSE;
static int get_spcc_catalog_from_GUI();
static rectangle get_bkg_selection();
void on_combophoto_catalog_changed(GObject *obj, GParamSpec *pspec, gpointer user_data);
void on_ComboBoxSPCCCatalog_changed(GObject *obj, GParamSpec *pspec, gpointer user_data);
static void set_bg_sigma(struct photometric_cc_data *args);
static void read_spcc_args(struct photometric_cc_data *args);
static gboolean spcc_args_are_complete(struct photometric_cc_data *args);
gboolean populate_spcc_combos(gpointer user_data);
void populate_nb_spinbuttons();
void on_spcc_toggle_nb_toggled(GtkCheckButton *button, gpointer user_data);
void on_spcc_sensor_switch_state_set(GtkSwitch *widget, gboolean state, gpointer user_data);


void reset_spcc_filters() {
	spcc_filters_initialized = FALSE;
}

/* ---- NDE amend mode (nde_editors.c) -------------------------------------
 * Editing a recorded PCC/SPCC step — single-image or a group joint record —
 * reopens THIS dialog pre-filled from the record; OK routes the new
 * parameters through the ordinary amend, whose replay re-runs the analysis
 * against the record's embedded star catalogue.  No live preview: the
 * pipeline runs at commit, and a joint record writes to several layers. */
static struct {
	gint64   record_id;   /* 0 = not amending */
	gboolean is_joint;
	siril_cat_index spcc_catalog;	/* that of the record, then the chosen one */
	/* What the dialog showed after it was filled in.  A setting that still is
	 * the same at the end is that of the record: the dialog cannot show each. */
	struct photometric_cc_data *shown;
	/* An SPCC step: what the controls use in place of the user's favourites */
	gboolean own_favourites;
	struct spcc_favourites favourites;
	/* GtkDropDown cannot show that nothing is selected.  A recorded entry
	 * that the database does not have is a last item, after those of the
	 * database, until the edit ends */
	gboolean has_missing_entry[SPCC_NB_ENTRIES];
} pcc_amend;

static const char *spcc_combo[SPCC_NB_ENTRIES] = {
	[SPCC_MONO_SENSOR] = "combo_spcc_sensors_mono",
	[SPCC_FILTER_R] = "combo_spcc_filters_r",
	[SPCC_FILTER_G] = "combo_spcc_filters_g",
	[SPCC_FILTER_B] = "combo_spcc_filters_b",
	[SPCC_OSC_SENSOR] = "combo_spcc_sensors_osc",
	[SPCC_FILTER_OSC] = "combo_spcc_filters_osc",
	[SPCC_FILTER_LPF] = "combo_spcc_filters_lpf",
	[SPCC_WHITE_REF] = "combo_spcc_whitepoint",
};

static gboolean pcc_amending(void) {
	return pcc_amend.record_id != 0;
}

/* The controls of the sensors and filters write what they show there, and read
 * from there which of them are visible.  While a step is edited, this is not to
 * change the preferences, which can be saved or used by a command meanwhile. */
static struct spcc_favourites *favourites(void) {
	return pcc_amend.own_favourites ? &pcc_amend.favourites : &com.pref.spcc;
}

static void free_own_favourites(void) {
	struct spcc_favourites *f = &pcc_amend.favourites;
	gchar **names[] = { &f->redpref, &f->greenpref, &f->bluepref, &f->lpfpref,
			&f->oscfilterpref, &f->monosensorpref, &f->oscsensorpref };
	for (guint i = 0; i < G_N_ELEMENTS(names); i++)
		g_clear_pointer(names[i], g_free);
}

static void copy_favourites(void) {
	struct spcc_favourites *f = &pcc_amend.favourites;
	free_own_favourites();
	*f = com.pref.spcc;
	gchar **names[] = { &f->redpref, &f->greenpref, &f->bluepref, &f->lpfpref,
			&f->oscfilterpref, &f->monosensorpref, &f->oscsensorpref };
	for (guint i = 0; i < G_N_ELEMENTS(names); i++)
		*names[i] = g_strdup(*names[i]);
	pcc_amend.own_favourites = TRUE;
}

/* The settings that are no preferences, with what they were before the edit */
static struct { const char *name; double value; } other_settings[] = {
	{ "ComboBoxPCCCatalog" }, { "combo_spcc_whitepoint" },
	{ "S_PCC_Mag_Limit" }, { "GtkSpinPCC_Mag_Limit" },
	{ "bg_tol_lower" }, { "bg_tol_upper" }, { "button_cc_bkg_auto" },
	{ "spin_cc_bkg_x" }, { "spin_cc_bkg_y" }, { "spin_cc_bkg_w" }, { "spin_cc_bkg_h" },
	{ "spcc_atmos_corr" }, { "spcc_height" }, { "spcc_pressure" }, { "spcc_pressure_is_slp" },
};

static void remember_other_settings(void) {
	for (guint i = 0; i < G_N_ELEMENTS(other_settings); i++) {
		GtkWidget *w = lookup_widget(other_settings[i].name);
		other_settings[i].value = GTK_IS_DROP_DOWN(w) ? gtk_drop_down_get_selected(GTK_DROP_DOWN(w)) :
				GTK_IS_SPIN_BUTTON(w) ? gtk_spin_button_get_value(GTK_SPIN_BUTTON(w)) :
				siril_toggle_get_active(w);
	}
}

static void show_other_settings_again(void) {
	for (guint i = 0; i < G_N_ELEMENTS(other_settings); i++) {
		GtkWidget *w = lookup_widget(other_settings[i].name);
		const double value = other_settings[i].value;
		if (GTK_IS_SPIN_BUTTON(w))
			gtk_spin_button_set_value(GTK_SPIN_BUTTON(w), value);
		else if (!GTK_IS_DROP_DOWN(w))
			siril_toggle_set_active(w, value != 0.0);
		else if (value != GTK_INVALID_LIST_POSITION)	/* the list was empty */
			gtk_drop_down_set_selected(GTK_DROP_DOWN(w), value);
	}
}

/* The controls show the user's favourites again.  They still write to the copy
 * while they are set. */
static void show_favourites_again(void) {
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
		if (pcc_amend.has_missing_entry[e]) {
			GListModel *items = gtk_drop_down_get_model(GTK_DROP_DOWN(lookup_widget(spcc_combo[e])));
			gtk_string_list_remove(GTK_STRING_LIST(items), g_list_model_get_n_items(items) - 1);
		}
		pcc_amend.has_missing_entry[e] = FALSE;
	}
	copy_favourites();
	populate_spcc_combos(NULL);
	siril_toggle_set_active(lookup_widget("spcc_toggle_nb"), favourites()->nb_mode);
	populate_nb_spinbuttons();
	pcc_amend.own_favourites = FALSE;
	free_own_favourites();
}

/* A text that was not entered yet would be read when the dialog is hidden */
static void enter_texts(GtkWidget *widget) {
	if (GTK_IS_SPIN_BUTTON(widget))
		gtk_spin_button_update(GTK_SPIN_BUTTON(widget));
	for (GtkWidget *w = gtk_widget_get_first_child(widget); w; w = gtk_widget_get_next_sibling(w))
		enter_texts(w);
}

static void pcc_amend_apply(gboolean spcc);

void pcc_end_amend(void) {
	if (!pcc_amending())
		return;
	enter_texts(lookup_widget("s_pcc_dialog"));
	nde_editor_restore_ranges();
	if (pcc_amend.own_favourites)
		show_favourites_again();
	show_other_settings_again();
	pcc_amend.record_id = 0;
	if (pcc_amend.shown)
		free_photometric_cc_data(pcc_amend.shown);
	pcc_amend.shown = NULL;
}

void on_buttonPCC_close_clicked(GtkButton *button, gpointer user_data) {
	pcc_end_amend();
	flux_cache_close_all();
	siril_close_dialog("s_pcc_dialog");
}

gboolean s_pcc_hide_on_delete(GtkWidget *widget) {
	pcc_end_amend();
	siril_close_dialog("s_pcc_dialog");
	return TRUE;
}

static void get_mag_settings_from_GUI(limit_mag_mode *mag_mode, double *magnitude_arg) {
	GtkCheckButton *autobutton = GTK_CHECK_BUTTON(lookup_widget("S_PCC_Mag_Limit"));
	gboolean autob = siril_toggle_get_active(GTK_WIDGET(autobutton));
	if (autob)
		*mag_mode = LIMIT_MAG_AUTO;
	else {
		GtkSpinButton *magButton = GTK_SPIN_BUTTON(lookup_widget("GtkSpinPCC_Mag_Limit"));
		*magnitude_arg = gtk_spin_button_get_value(magButton);
		*mag_mode = LIMIT_MAG_ABSOLUTE;
	}
}

void on_S_PCC_Mag_Limit_toggled(GtkCheckButton *button, gpointer user) {
	GtkWidget *spinmag;

	spinmag = lookup_widget("GtkSpinPCC_Mag_Limit");
	gtk_widget_set_sensitive(spinmag, !siril_toggle_get_active(GTK_WIDGET(button)));
}

/* ── SPCC catalogue choices ──────────────────────────────────────────────────
 * The catalogue drop-down lists only what is available: the local
 * photometric catalogue under the release it actually holds (DR3 xp_sampled
 * or DR4 xp_continuous; both if the directory holds both), and each remote
 * release that at least one SPCC mirror serves. Order is also the default
 * preference: local before remote, DR4 before DR3. */
#define SPCC_MAX_CHOICES 5
static siril_cat_index spcc_choice_cat[SPCC_MAX_CHOICES];
static guint spcc_nchoices = 0;
/* The catalogue the user picked, kept while it stays available; otherwise
 * the first (preferred) choice is selected, as the choices change when the
 * mirror probe ends */
static siril_cat_index spcc_user_choice = CAT_UNDEF;
static gboolean spcc_populating = FALSE;

static const gchar *spcc_choice_label(siril_cat_index cat) {
	switch (cat) {
		case CAT_LOCAL_GAIA_XPCTS:
			return _("Gaia DR4 (local catalogue)");
		case CAT_LOCAL_GAIA_XPSAMP:
			return _("Gaia DR3 (local catalogue)");
		case CAT_REMOTE_GAIA_XPCTS:
			return _("Gaia DR4 (remote catalogue)");
		case CAT_REMOTE_GAIA_XPSAMP:
			return _("Gaia DR3 (remote catalogue)");
		default:
			return _("No Gaia catalogue available");
	}
}

static void populate_spcc_catalogue_choices(void) {
	GtkDropDown *combo = GTK_DROP_DOWN(lookup_widget("ComboBoxSPCCCatalog"));
	GtkStringList *model = GTK_STRING_LIST(gtk_drop_down_get_model(combo));
	int local = spcc_local_catalogue_releases();
	int remote = spcc_remote_catalogue_releases();
	spcc_nchoices = 0;
	if (local & SPCC_RELEASE_DR4)
		spcc_choice_cat[spcc_nchoices++] = CAT_LOCAL_GAIA_XPCTS;
	if (local & SPCC_RELEASE_DR3)
		spcc_choice_cat[spcc_nchoices++] = CAT_LOCAL_GAIA_XPSAMP;
	if (remote & SPCC_RELEASE_DR4)
		spcc_choice_cat[spcc_nchoices++] = CAT_REMOTE_GAIA_XPCTS;
	if (remote & SPCC_RELEASE_DR3)
		spcc_choice_cat[spcc_nchoices++] = CAT_REMOTE_GAIA_XPSAMP;
	/* the recorded one is shown even if it is not available now */
	const siril_cat_index wanted = pcc_amending() ? pcc_amend.spcc_catalog : spcc_user_choice;
	if (pcc_amending() && wanted != CAT_UNDEF) {
		guint i = 0;
		while (i < spcc_nchoices && spcc_choice_cat[i] != wanted)
			i++;
		if (i == spcc_nchoices)
			spcc_choice_cat[spcc_nchoices++] = wanted;
	}
	gboolean none = spcc_nchoices == 0;
	if (none)
		spcc_choice_cat[spcc_nchoices++] = CAT_UNDEF;

	const gchar *labels[SPCC_MAX_CHOICES + 1] = { NULL };
	guint restore = 0;
	for (guint i = 0; i < spcc_nchoices; i++) {
		labels[i] = spcc_choice_label(spcc_choice_cat[i]);
		if (spcc_choice_cat[i] == wanted)
			restore = i;
	}

	g_signal_handlers_block_by_func(combo, on_ComboBoxSPCCCatalog_changed, NULL);
	gtk_string_list_splice(model, 0, g_list_model_get_n_items(G_LIST_MODEL(model)), labels);
	gtk_drop_down_set_selected(combo, restore);
	g_signal_handlers_unblock_by_func(combo, on_ComboBoxSPCCCatalog_changed, NULL);
	gtk_widget_set_sensitive(GTK_WIDGET(combo), !none);
	/* amending a recorded step needs no catalogue: its replay recomputes
	 * from the record's embedded star data */
	gtk_widget_set_sensitive(lookup_widget("button_spcc_ok"), !none || pcc_amending());
	spcc_populating = TRUE;
	on_ComboBoxSPCCCatalog_changed(G_OBJECT(combo), NULL, NULL);
	spcc_populating = FALSE;
}

static gchar *remote_status_text(const char *name, int ms) {
	if (ms == SPCC_REMOTE_UNKNOWN)
		return g_strdup_printf(_("%s remote catalogue: not checked yet"), name);
	if (ms < 0)
		return g_strdup_printf(_("%s remote catalogue: not available from any mirror"), name);
	if (ms < 500)
		return g_strdup_printf(_("%s remote catalogue: available, response %d ms"), name, ms);
	if (ms < 1000)
		return g_strdup_printf(_("%s remote catalogue: slow, response %d ms"), name, ms);
	return g_strdup_printf(_("%s remote catalogue: very slow, response %d ms"), name, ms);
}

static gboolean end_gaiacheck_idle(gpointer p) {
	(void) p;
	GtkWidget *image = lookup_widget("gaia_status_widget");
	int ms4 = spcc_remote_catalogue_status(CAT_REMOTE_GAIA_XPCTS);
	int ms3 = spcc_remote_catalogue_status(CAT_REMOTE_GAIA_XPSAMP);
	/* the icon reflects the fastest available release */
	int best = (ms4 >= 0 && (ms3 < 0 || ms4 <= ms3)) ? ms4 : ms3;
	const gchar *icon;
	if (best < 0)
		icon = "/org/siril/ui/pixmaps/status_red.svg";
	else if (best < 500)
		icon = "/org/siril/ui/pixmaps/status_green.svg";
	else if (best < 1000)
		icon = "/org/siril/ui/pixmaps/status_yellow.svg";
	else
		icon = "/org/siril/ui/pixmaps/status_red.svg";
	gchar *t4 = remote_status_text("Gaia DR4", ms4);
	gchar *t3 = remote_status_text("Gaia DR3", ms3);
	gchar *text = g_strdup_printf("%s\n%s", t4, t3);
	gtk_image_set_from_resource(GTK_IMAGE(image), icon);
	gtk_widget_set_tooltip_text(image, text);
	gtk_widget_set_visible(image, TRUE);
	if (best < 0)
		siril_log_error(_("No remote SPCC catalogue is available.\n"));
	g_free(t4);
	g_free(t3);
	g_free(text);
	populate_spcc_catalogue_choices();
	return FALSE;
}

static gpointer gaia_check(gpointer user_data) {
	(void) user_data;
	spcc_probe_mirrors();
	execute_idle_and_wait_for_it(end_gaiacheck_idle, NULL);
	return NULL;
}

void check_gaia_archive_status() {
	GtkWidget *image = lookup_widget("gaia_status_widget");
	if (!is_online()) {
		gtk_image_set_from_resource(GTK_IMAGE(image), "/org/siril/ui/pixmaps/status_red.svg");
		const gchar *text = N_("Siril is offline or built without networking. The remote Gaia catalogues are unavailable.\n");
		gtk_widget_set_tooltip_text(image, text);
		siril_log_error("%s", text);
		populate_spcc_catalogue_choices();
		return;
	}
	gtk_image_set_from_resource(GTK_IMAGE(image), "/org/siril/ui/pixmaps/status_grey.svg");
	gtk_widget_set_tooltip_text(image, _("Checking the SPCC mirrors for the remote Gaia catalogues..."));
	gtk_widget_set_visible(image, TRUE);
	g_thread_unref(g_thread_new("gaia-status-check", gaia_check, NULL));
}

/* Updates the remote catalogue status of the SPCC dialog. The mirrors are
 * probed once per session (by the first opening of the dialog or the first
 * spcc command), assuming a mirror that was good at the start of the session
 * stays good; force probes them again (the status button). The mirror list is
 * fetched first if this session has not done it yet. */
static void refresh_spcc_remote_status(gboolean force) {
	if (!force && is_online() && spcc_mirrors_have_been_probed()) {
		end_gaiacheck_idle(NULL);	/* show the results we have */
		return;
	}
#ifdef HAVE_LIBCURL
	siril_check_spcc_mirrors(TRUE, FALSE);
#else
	check_gaia_archive_status();
#endif
}

/* The dialog's state as a fresh params struct */
static struct photometric_cc_data *pcc_args_from_widgets(gboolean spcc) {
	GtkCheckButton *auto_bkg = GTK_CHECK_BUTTON(lookup_widget("button_cc_bkg_auto"));
	struct photometric_cc_data *pcc_args = calloc(1, sizeof(struct photometric_cc_data));
	set_bg_sigma(pcc_args);
	pcc_args->spcc = spcc;
	pcc_args->catalog = spcc ? get_spcc_catalog_from_GUI() : get_photometry_catalog_from_GUI();
	if (spcc)
		read_spcc_args(pcc_args);
	pcc_args->bg_auto = siril_toggle_get_active(GTK_WIDGET(auto_bkg));
	pcc_args->bg_area = get_bkg_selection();
	pcc_args->mag_mode = LIMIT_MAG_AUTO;
	get_mag_settings_from_GUI(&pcc_args->mag_mode, &pcc_args->magnitude_arg);
	pcc_args->destroy_fn = free_photometric_cc_data;
	return pcc_args;
}

/* The dialog shows the area on the canvas.  A recorded step on a layer has it in
 * coordinates of that layer, one on a group on the canvas already. */
static void pcc_amend_layer_offset(int *ox, int *oy) {
	*ox = *oy = 0;
	if (pcc_amend.is_joint || !is_current_image_flis())
		return;
	GPtrArray *snap = nde_history_snapshot(NULL);
	for (guint i = 0; snap && i < snap->len; i++) {
		const nde_record *rec = g_ptr_array_index(snap, i);
		if (rec->record_id != pcc_amend.record_id)
			continue;
		const flis_layer_t *layer = flis_layer_get_by_id(rec->target_item_id);
		if (layer) {
			*ox = layer->position_x;
			*oy = layer->position_y;
		}
	}
	if (snap)
		g_ptr_array_unref(snap);
}

static void start_photometric_cc(gboolean spcc) {
	if (pcc_amend.record_id) {
		pcc_amend_apply(spcc);
		return;
	}

	/* Group path: with a layer group selected the calibration runs on the
	 * group's colour composite (WCS transplanted from a solved layer by the
	 * hook), so gfit itself need not be solved. */
	gint gid = is_current_image_flis() ? flis_panel_selected_group_id() : 0;

	if (!gid && !has_wcs(gfit)) {
		siril_log_error(_("There is no valid WCS information in the header. Please platesolve first.\n"));
		return;
	}

	struct photometric_cc_data *pcc_args = pcc_args_from_widgets(spcc);
	if (spcc && pcc_args->catalog == CAT_UNDEF) {
		free_photometric_cc_data(pcc_args);
		siril_message_dialog(GTK_MESSAGE_ERROR, _("No catalogue available"),
				_("No local photometric catalogue is configured and no remote Gaia catalogue is available."));
		return;
	}
	if (spcc && !spcc_args_are_complete(pcc_args)) {
		free_photometric_cc_data(pcc_args);
		return;
	}
	pcc_args->fit = gfit;
	/* The field is on the canvas, like the composite of a group; here it is for
	 * the active layer */
	if (!gid && !pcc_args->bg_auto &&
			flis_area_on_active_layer(&pcc_args->bg_area, &pcc_args->bg_area) != SELECTION_ON_LAYER) {
		free_photometric_cc_data(pcc_args);
		return;
	}

	set_cursor_waiting(TRUE);
	control_window_switch_to_tab(OUTPUT_LOGS);

	if (gid) {
		const char *label = spcc ? _("Spectrophotometric CC (group)")
		                         : _("Photometric CC (group)");
		flis_group_t *grp = flis_group_get_by_id(gid);
		GSList *members = grp ? flis_group_get_layers(grp) : NULL;
		if (!members) {
			siril_log_error(_("%s: the selected group has no layers\n"), label);
			free_photometric_cc_data(pcc_args);
			set_cursor_waiting(FALSE);
			return;
		}
		const gboolean locked = flis_locks_refuse_op(members, label);
		if (locked || processing_is_job_active()) {
			if (!locked)
				PRINT_ANOTHER_THREAD_RUNNING;
			g_slist_free(members);
			free_photometric_cc_data(pcc_args);
			set_cursor_waiting(FALSE);
			return;
		}
		g_slist_free(members);

		pcc_args->fit = NULL;	/* the hook renders and owns the composite */
		struct flis_group_calib_args *p = new_flis_group_calib_args();
		if (!p) {
			free_photometric_cc_data(pcc_args);
			set_cursor_waiting(FALSE);
			PRINT_ALLOC_ERR;
			return;
		}
		p->kind = spcc ? FLIS_GROUP_CALIB_SPCC : FLIS_GROUP_CALIB_PCC;
		p->group_id = gid;
		p->pcc = pcc_args;	/* ownership transferred */

		struct generic_layer_args *gargs = calloc(1, sizeof(*gargs));
		if (!gargs) {
			free_flis_group_calib_args(p);
			set_cursor_waiting(FALSE);
			PRINT_ALLOC_ERR;
			return;
		}
		gargs->layer = NULL;	/* multi-layer op */
		gargs->layer_hook = flis_group_calibration_hook;
		gargs->user = p;
		gargs->description = g_strdup(label);
		gargs->invalidate_flags = FLIS_INV_ALL;
		if (!start_in_new_thread(generic_layer_worker, gargs)) {
			free_generic_layer_args(gargs);
			set_cursor_waiting(FALSE);
		}
		return;
	}

	struct generic_img_args *img_args = calloc(1, sizeof(struct generic_img_args));
	img_args->fit = gfit;
	img_args->op = &op_desc_photometric_cc;
	img_args->description = spcc ? _("SPCC") : _("PCC");  // override: variant label
	img_args->verbose = TRUE;
	img_args->user = pcc_args;
	if (!start_in_new_thread(generic_image_worker, img_args)) {
		free_generic_img_args(img_args);
		set_cursor_waiting(FALSE);
	}
}

static rectangle get_bkg_selection() {
	static GtkSpinButton *selection_black_value[4] = { NULL, NULL, NULL, NULL };
	if (!selection_black_value[0]) {
		selection_black_value[0] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_x"));
		selection_black_value[1] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_y"));
		selection_black_value[2] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_w"));
		selection_black_value[3] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_h"));
	}

	rectangle black_selection;
	black_selection.x = gtk_spin_button_get_value(selection_black_value[0]);
	black_selection.y = gtk_spin_button_get_value(selection_black_value[1]);
	black_selection.w = gtk_spin_button_get_value(selection_black_value[2]);
	black_selection.h = gtk_spin_button_get_value(selection_black_value[3]);
	return black_selection;
}

static gboolean is_selection_ok() {
	rectangle selection = get_bkg_selection();
	return selection.w != 0 && selection.h != 0;
}

/****
 * PUBLIC FUNCTIONS
 */

void initialize_photometric_cc_dialog() {
	GtkWidget *button_cc_ok, *button_spcc_ok, *catalog_label,
			*pcc_catalog_label, *catalog_box_pcc, *catalog_box_spcc, *frame_cc_bkg,
			*catalog_label_pcc, *spcc_options, *spcc_do_plot, *spcc_nb_controls,
			*spcc_toggle_nb, *gaia_status_check;
	GtkWindow *parent;
	GtkAdjustment *selection_cc_black_adjustment[4];

	button_cc_ok = lookup_widget("button_cc_ok");
	button_spcc_ok = lookup_widget("button_spcc_ok");
	catalog_label = lookup_widget("GtkLabelCatalog");
	pcc_catalog_label = lookup_widget("photometric_catalog_label");
	catalog_label_pcc = lookup_widget("GtkLabelCatalogPCC");
	catalog_box_pcc = lookup_widget("ComboBoxPCCCatalog");
	catalog_box_spcc = lookup_widget("ComboBoxSPCCCatalog");
	frame_cc_bkg = lookup_widget("frame_cc_background");
	spcc_options = lookup_widget("spcc_options");
	spcc_do_plot = lookup_widget("spcc_plot_fits");
	spcc_nb_controls = lookup_widget("spcc_nb_controls");
	spcc_toggle_nb = lookup_widget("spcc_toggle_nb");
	gaia_status_check = lookup_widget("button_gaia_status_check");

	parent = GTK_WINDOW(lookup_widget("s_pcc_dialog"));

	selection_cc_black_adjustment[0] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_x"));
	selection_cc_black_adjustment[1] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_y"));
	selection_cc_black_adjustment[2] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_w"));
	selection_cc_black_adjustment[3] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_h"));

	gtk_widget_set_visible(button_cc_ok, TRUE);
	gtk_widget_set_visible(button_spcc_ok, FALSE);
	gtk_widget_set_visible(catalog_label, FALSE);
	gtk_widget_set_visible(pcc_catalog_label, TRUE);
	gtk_widget_set_visible(catalog_label_pcc, TRUE);
	gtk_widget_set_visible(catalog_box_pcc, TRUE);
	gtk_widget_set_visible(catalog_box_spcc, FALSE);
	gtk_widget_set_visible(frame_cc_bkg, TRUE);
	gtk_widget_set_visible(spcc_options, FALSE);
	gtk_widget_set_visible(spcc_do_plot, FALSE);
	gtk_widget_set_visible(spcc_nb_controls, FALSE);
	gtk_widget_set_visible(spcc_toggle_nb, FALSE);
	gtk_widget_set_visible(gaia_status_check, FALSE);
	gtk_widget_grab_focus(button_cc_ok);

	gtk_window_set_title(parent, _("Photometric Color Calibration"));

	gtk_adjustment_set_upper(selection_cc_black_adjustment[0], flis_canvas_rx());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[1], flis_canvas_ry());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[2], flis_canvas_rx());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[3], flis_canvas_ry());
	gtk_adjustment_set_value(selection_cc_black_adjustment[0], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[1], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[2], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[3], 0);

	update_gaia_catalogue_labels();
	gtk_drop_down_set_selected(GTK_DROP_DOWN(catalog_box_pcc), local_gaia_available() ? 2 : (local_kstars_available() ? 0 : 2));
	gtk_label_set_text(GTK_LABEL(lookup_widget("astrometry_catalog_label")), "");
}

void populate_nb_spinbuttons() {
	GtkSpinButton *button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_wl"));
	gtk_spin_button_set_value(button, favourites()->red_wl);
	button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_wl"));
	gtk_spin_button_set_value(button, favourites()->green_wl);
	button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_wl"));
	gtk_spin_button_set_value(button, favourites()->blue_wl);
	button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_bw"));
	gtk_spin_button_set_value(button, favourites()->red_bw);
	button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_bw"));
	gtk_spin_button_set_value(button, favourites()->green_bw);
	button = GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_bw"));
	gtk_spin_button_set_value(button, favourites()->blue_bw);
}

void initialize_spectrophotometric_cc_dialog() {
	refresh_spcc_remote_status(FALSE);
	GtkWidget *button_cc_ok, *button_spcc_ok, *catalog_label,
			*pcc_catalog_label, *catalog_box_pcc, *catalog_box_spcc, *frame_cc_bkg,
			*catalog_label_pcc, *spcc_options, *spcc_do_plot, *spcc_nb_controls,
			*spcc_toggle_nb, *gaia_status_check;
	GtkSwitch *monoselector;
	GtkWindow *parent;
	GtkAdjustment *selection_cc_black_adjustment[4];

	button_cc_ok = lookup_widget("button_cc_ok");
	button_spcc_ok = lookup_widget("button_spcc_ok");
	catalog_label = lookup_widget("GtkLabelCatalog");
	pcc_catalog_label = lookup_widget("photometric_catalog_label");
	catalog_label_pcc = lookup_widget("GtkLabelCatalogPCC");
	catalog_box_pcc = lookup_widget("ComboBoxPCCCatalog");
	catalog_box_spcc = lookup_widget("ComboBoxSPCCCatalog");
	frame_cc_bkg = lookup_widget("frame_cc_background");
	spcc_options = lookup_widget("spcc_options");
	spcc_do_plot = lookup_widget("spcc_plot_fits");
	spcc_nb_controls = lookup_widget("spcc_nb_controls");
	spcc_toggle_nb = lookup_widget("spcc_toggle_nb");
	monoselector = GTK_SWITCH(lookup_widget("spcc_sensor_switch"));
	gaia_status_check = lookup_widget("button_gaia_status_check");
	GtkWidget *spcc_airmass_entry = lookup_widget("spcc_airmass_entry");
	GtkSpinButton *spcc_height = GTK_SPIN_BUTTON(lookup_widget("spcc_height"));

	parent = GTK_WINDOW(lookup_widget("s_pcc_dialog"));

	selection_cc_black_adjustment[0] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_x"));
	selection_cc_black_adjustment[1] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_y"));
	selection_cc_black_adjustment[2] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_w"));
	selection_cc_black_adjustment[3] = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, "adjustment_cc_bkg_h"));

	gtk_widget_set_visible(button_cc_ok, FALSE);
	gtk_widget_set_visible(button_spcc_ok, TRUE);
	gtk_widget_set_visible(catalog_label, FALSE);
	gtk_widget_set_visible(pcc_catalog_label, TRUE);
	gtk_widget_set_visible(catalog_label_pcc, TRUE);
	gtk_widget_set_visible(catalog_box_pcc, FALSE);
	gtk_widget_set_visible(catalog_box_spcc, TRUE);
	gtk_widget_set_visible(frame_cc_bkg, TRUE);
	gtk_widget_set_visible(spcc_options, TRUE);
	gtk_widget_set_visible(spcc_do_plot, TRUE);
	gtk_widget_grab_focus(button_spcc_ok);
	gtk_widget_set_visible(gaia_status_check, TRUE);
	gtk_widget_set_visible(spcc_nb_controls, favourites()->nb_mode);
	siril_toggle_set_active(GTK_WIDGET(spcc_toggle_nb), favourites()->nb_mode);
	gtk_widget_set_visible(spcc_toggle_nb, TRUE);
	gtk_expander_set_expanded(GTK_EXPANDER(spcc_options), TRUE);

	gtk_window_set_title(parent, _("Spectrophotometric Color Calibration"));

	gtk_adjustment_set_upper(selection_cc_black_adjustment[0], flis_canvas_rx());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[1], flis_canvas_ry());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[2], flis_canvas_rx());
	gtk_adjustment_set_upper(selection_cc_black_adjustment[3], flis_canvas_ry());
	gtk_adjustment_set_value(selection_cc_black_adjustment[0], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[1], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[2], 0);
	gtk_adjustment_set_value(selection_cc_black_adjustment[3], 0);

	/* filled again when the mirror probe started above, if any, ends */
	populate_spcc_catalogue_choices();

	gchar *tooltip = NULL;
	double airmass, centalt = gfit->keywords.centalt, height = gfit->keywords.siteelev;
	if (gfit->keywords.airmass > 0.0) {
		airmass = gfit->keywords.airmass;
		tooltip = g_strdup(N_("Airmass read from FITS header AIRMASS card"));
	} else if (centalt > 0.0 && centalt < 90.0) {
		airmass = compute_airmass(90.0 - centalt);
		tooltip = g_strdup(N_("Airmass computed from FITS header CENTALT card"));
	} else {
		airmass = compute_airmass(41.9);
		tooltip = g_strdup(N_("No airmass data available or computable. Estimating airmass based on average observation height of 48.1°"));
	}
	if (height != DEFAULT_DOUBLE_VALUE) {
		gtk_spin_button_set_value(spcc_height, height);
		gtk_widget_set_tooltip_text(GTK_WIDGET(spcc_height), N_("Observer height read from FITS header SITEELEV card"));
		gtk_widget_set_sensitive(GTK_WIDGET(spcc_height), FALSE);
	} else {
		gtk_spin_button_set_value(spcc_height, 10.0);
		gtk_widget_set_tooltip_text(GTK_WIDGET(spcc_height), "");
		gtk_widget_set_sensitive(GTK_WIDGET(spcc_height), TRUE);
	}
	gchar *txt = g_strdup_printf("%.3f", airmass);
	gtk_editable_set_text(GTK_EDITABLE(spcc_airmass_entry), txt);
	gtk_widget_set_tooltip_text(spcc_airmass_entry, tooltip);
	g_free(txt);
	g_free(tooltip);

	gtk_label_set_text(GTK_LABEL(lookup_widget("astrometry_catalog_label")), "");
	g_signal_handlers_block_by_func(G_OBJECT(monoselector), on_spcc_sensor_switch_state_set, NULL);
	gtk_switch_set_active(monoselector, favourites()->is_mono);
	g_signal_handlers_unblock_by_func(G_OBJECT(monoselector), on_spcc_sensor_switch_state_set, NULL);
	on_spcc_sensor_switch_state_set(monoselector, favourites()->is_mono, lookup_widget("spcc_label_switch"));
	g_signal_handlers_block_by_func(G_OBJECT(spcc_toggle_nb), on_spcc_toggle_nb_toggled, NULL);
	siril_toggle_set_active(GTK_WIDGET(spcc_toggle_nb), favourites()->nb_mode);
	g_signal_handlers_unblock_by_func(G_OBJECT(spcc_toggle_nb), on_spcc_toggle_nb_toggled, NULL);
	populate_nb_spinbuttons();
}

int get_photometry_catalog_from_GUI() {
	GtkDropDown *box = GTK_DROP_DOWN(lookup_widget("ComboBoxPCCCatalog"));
	if (gtk_drop_down_get_selected(box) == 2) {
		if (local_gaia_available())
			return CAT_LOCAL_GAIA_ASTRO;
		else
			return CAT_GAIADR3;
	}
	else if (gtk_drop_down_get_selected(box) == 1)
		return CAT_APASS;
	if (local_kstars_available())
		return CAT_LOCAL_KSTARS;
	return CAT_NOMAD;
	
}

int get_spcc_catalog_from_GUI() {
	GtkDropDown *box = GTK_DROP_DOWN(lookup_widget("ComboBoxSPCCCatalog"));
	guint sel = gtk_drop_down_get_selected(box);
	return sel < spcc_nchoices ? spcc_choice_cat[sel] : CAT_UNDEF;
}
/*****
 * CALLBACKS FUNCTIONS
 */

void on_button_cc_ok_clicked(GtkButton *button, gpointer user_data) {
	GtkCheckButton *auto_bkg;

	auto_bkg = GTK_CHECK_BUTTON(lookup_widget("button_cc_bkg_auto"));

	if ((!siril_toggle_get_active(GTK_WIDGET(auto_bkg))) && (!is_selection_ok())) {
		siril_message_dialog(GTK_MESSAGE_WARNING, _("There is no selection"),
				_("Make a selection of the background area"));
	}
	else start_photometric_cc(FALSE);
}

void on_button_spcc_ok_clicked(GtkButton *button, gpointer user_data) {
	GtkCheckButton *auto_bkg;

	auto_bkg = GTK_CHECK_BUTTON(lookup_widget("button_cc_bkg_auto"));

	if ((!siril_toggle_get_active(GTK_WIDGET(auto_bkg))) && (!is_selection_ok())) {
		siril_message_dialog(GTK_MESSAGE_WARNING, _("There is no selection"),
				_("Make a selection of the background area"));
	}
	else start_photometric_cc(TRUE);
}

/* ---- NDE amend mode: record access, prefill, apply ---------------------- */

/* The recorded photometric params of @record_id — deserialized from the
 * record itself (single-image) or from the pcc blob nested inside a group
 * joint record.  Caller frees via destroy_fn. */
static struct photometric_cc_data *record_pcc_params(gint64 record_id,
                                                     gboolean *is_joint) {
	gchar *op_id = NULL, *params = NULL;
	int op_version = 0;
	GPtrArray *snap = nde_history_snapshot(NULL);
	for (guint i = 0; snap && i < snap->len; i++) {
		const nde_record *rec = g_ptr_array_index(snap, i);
		if (rec->record_id == record_id) {
			op_id = g_strdup(rec->op_id);
			params = g_strdup(rec->params);
			op_version = rec->op_version;
			break;
		}
	}
	if (snap)
		g_ptr_array_unref(snap);
	struct photometric_cc_data *d = NULL;
	/* The RECORD's version for the record's own blob: this deserializer
	 * branches on it (a v1 record is exact, a v2 one recomputes), so passing
	 * the descriptor's current version would silently re-interpret every
	 * older record.
	 *
	 * The NESTED blob is a different version namespace — it was written by
	 * the photometric_cc serializer, not the group one, and the wrapper does
	 * not record which version that was.  The descriptor's current version is
	 * therefore the only available answer, and it is right for anything this
	 * build captured.  If flis.group_calibration ever gains a v2, store the
	 * nested blob's version alongside it rather than reusing the wrapper's. */
	if (op_id && params && !g_strcmp0(op_id, "color.photometric_cc")) {
		*is_joint = FALSE;
		d = op_desc_photometric_cc.deserialize(params, op_version);
	} else if (op_id && params && !g_strcmp0(op_id, "flis.group_calibration")) {
		*is_joint = TRUE;
		struct nde_joint_group_calib_data *gd =
				op_desc_flis_group_calibration.deserialize(params, op_version);
		if (gd && gd->pcc_blob)
			d = op_desc_photometric_cc.deserialize(gd->pcc_blob,
					op_desc_photometric_cc.version);
		if (gd)
			nde_joint_group_calib_data_free(gd);
	}
	g_free(op_id);
	g_free(params);
	return d;
}

/* The entry of the list of PCC catalogues, see get_photometry_catalog_from_GUI() */
static guint pcc_catalog_position(siril_cat_index cat) {
	switch (cat) {
		case CAT_NOMAD:
		case CAT_LOCAL_KSTARS:
			return 0;
		case CAT_APASS:
			return 1;
		case CAT_GAIADR3:
		case CAT_GAIADR3_DIRECT:
		case CAT_LOCAL_GAIA_ASTRO:
			return 2;
		default:
			return GTK_INVALID_LIST_POSITION;
	}
}

/* Push the recorded parameters onto the dialog's widgets.  The SPCC catalogue is
 * set where its list is filled, populate_spcc_catalogue_choices(). */
static void pcc_prefill_from(struct photometric_cc_data *d) {
	if (!d->spcc)
		gtk_drop_down_set_selected(GTK_DROP_DOWN(lookup_widget("ComboBoxPCCCatalog")),
		                           pcc_catalog_position(d->catalog));
	siril_toggle_set_active(lookup_widget("button_cc_bkg_auto"), d->bg_auto);
	if (!d->bg_auto) {
		int ox, oy;
		pcc_amend_layer_offset(&ox, &oy);
		const char *adj[4] = { "adjustment_cc_bkg_x", "adjustment_cc_bkg_y",
		                       "adjustment_cc_bkg_w", "adjustment_cc_bkg_h" };
		const int vals[4] = { d->bg_area.x + ox, d->bg_area.y + oy,
		                      d->bg_area.w, d->bg_area.h };
		for (int i = 0; i < 4; i++) {
			GtkAdjustment *a = GTK_ADJUSTMENT(gtk_builder_get_object(gui.builder, adj[i]));
			/* it can be in a part of the layer that is outside the canvas */
			nde_editor_set_value(a, vals[i]);
		}
	}
	siril_toggle_set_active(lookup_widget("S_PCC_Mag_Limit"),
	                        d->mag_mode != LIMIT_MAG_ABSOLUTE);
	if (d->mag_mode == LIMIT_MAG_ABSOLUTE)
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("GtkSpinPCC_Mag_Limit")),
		                          d->magnitude_arg);
	nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("bg_tol_lower")), 0.0 - d->t0);
	nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("bg_tol_upper")), d->t1);
	if (!d->spcc)
		return;
	gtk_switch_set_active(GTK_SWITCH(lookup_widget("spcc_sensor_switch")),
	                      d->spcc_mono_sensor);
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
		if (!d->entry_name[e])	/* not used by the step: the favourite stays */
			continue;
		GtkDropDown *combo = GTK_DROP_DOWN(lookup_widget(spcc_combo[e]));
		int position = *spcc_entry_position(d, e);
		if (position < 0) {
			position = g_list_model_get_n_items(gtk_drop_down_get_model(combo));
			gchar *text = g_strdup_printf(_("%s (not in the database)"), d->entry_name[e]);
			siril_drop_down_append_text(combo, text);
			g_free(text);
			pcc_amend.has_missing_entry[e] = TRUE;
		}
		gtk_drop_down_set_selected(combo, position);
	}
	siril_toggle_set_active(lookup_widget("spcc_atmos_corr"), d->atmos_corr);
	if (d->atmos_corr) {	/* else they are not recorded */
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_height")),
		                          d->atmos_obs_height);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_pressure")),
		                          d->atmos_pressure);
		siril_toggle_set_active(lookup_widget("spcc_pressure_is_slp"),
		                        d->atmos_pressure_is_slp);
	}
	siril_toggle_set_active(lookup_widget("spcc_toggle_nb"), d->nb_mode);
	if (d->nb_mode) {
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_wl")), d->nb_center[RLAYER]);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_wl")), d->nb_center[GLAYER]);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_wl")), d->nb_center[BLAYER]);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_bw")), d->nb_bandwidth[RLAYER]);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_bw")), d->nb_bandwidth[GLAYER]);
		nde_editor_set_value(GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_bw")), d->nb_bandwidth[BLAYER]);
	}
}

gboolean pcc_open_amend(gint64 record_id) {
	gboolean is_joint = FALSE;
	struct photometric_cc_data *d = record_pcc_params(record_id, &is_joint);
	if (!d)
		return FALSE;   /* kv-grid fallback still shows the raw blob */
	/* set before the dialog is initialised: the catalogue choices consult it */
	pcc_end_amend();
	remember_other_settings();
	pcc_amend.record_id = record_id;
	pcc_amend.is_joint = is_joint;
	pcc_amend.spcc_catalog = d->catalog;
	if (d->spcc) {
		copy_favourites();
		/* The sensor/filter combos fill from the SPCC metadata, which may
		 * not have been touched this session — synchronously here (main
		 * thread), so the prefill below lands on populated models. */
		if (!spcc_find_entries(d, FALSE))
			siril_log_debug("the SPCC database does not have all that the step uses\n");
		populate_spcc_combos(NULL);
		initialize_spectrophotometric_cc_dialog();
	} else {
		initialize_photometric_cc_dialog();
	}
	siril_open_dialog("s_pcc_dialog");
	pcc_prefill_from(d);
	pcc_amend.shown = pcc_args_from_widgets(d->spcc);
	if (d->destroy_fn)
		d->destroy_fn(d);
	return TRUE;
}

static void keep_recorded_entries(struct photometric_cc_data *pa, const struct photometric_cc_data *old) {
	/* An unchanged selection keeps its recorded name, also if the database
	 * does not have it */
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
		const gboolean kept = *spcc_entry_position(pa, e) == *spcc_entry_position(pcc_amend.shown, e);
		if (kept && old->entry_name[e])
			spcc_entry_set_name(pa, e, old->entry_name[e], old->entry_model[e]);
		else
			spcc_name_entry(pa, e);
		if (kept && old->entry_name[e] && e == SPCC_OSC_SENSOR)
			pa->is_dslr = old->is_dslr;	/* belongs to the sensor */
	}
}

/* Take each setting that was not changed in the dialog from the record */
static void keep_recorded_settings(struct photometric_cc_data *pa, const struct photometric_cc_data *old) {
	const struct photometric_cc_data *shown = pcc_amend.shown;
#define KEEP(setting) do { if (pa->setting == shown->setting) pa->setting = old->setting; } while (0)
	KEEP(t0);
	KEEP(t1);
	if (pa->mag_mode == shown->mag_mode && pa->magnitude_arg == shown->magnitude_arg) {
		pa->mag_mode = old->mag_mode;
		pa->magnitude_arg = old->magnitude_arg;
	}
	/* the same catalogue can be local now, or not available */
	KEEP(catalog);
	if (!pa->spcc)
		return;
	keep_recorded_entries(pa, old);
	if (old->atmos_corr) {	/* else they are not recorded */
		KEEP(atmos_obs_height);
		KEEP(atmos_pressure);
	}
	for (int c = 0; old->nb_mode && c < 3; c++) {
		KEEP(nb_center[c]);
		KEEP(nb_bandwidth[c]);
	}
#undef KEEP
}

/* OK while amending: serialize the dialog's state into the record — the
 * replay re-runs the pipeline with it, against the embedded catalogue. */
static void pcc_amend_apply(gboolean spcc) {
	const gint64 rid = pcc_amend.record_id;
	const gboolean joint = pcc_amend.is_joint;
	struct photometric_cc_data *pa = pcc_args_from_widgets(spcc);
	int ox, oy;
	pcc_amend_layer_offset(&ox, &oy);
	pa->bg_area.x -= ox;
	pa->bg_area.y -= oy;
	/* The old record's computed coefficients stay recorded as the offline
	 * fallback (photometric_cc.c serializer contract). */
	gboolean was_joint = FALSE;
	struct photometric_cc_data *old = record_pcc_params(rid, &was_joint);
	if (old) {
		keep_recorded_settings(pa, old);
		memcpy(pa->eff_kw, old->eff_kw, sizeof(pa->eff_kw));
		memcpy(pa->eff_bg, old->eff_bg, sizeof(pa->eff_bg));
		pa->have_fallback = old->have_fallback || old->have_effective;
		/* the preferences of then, which the dialog does not show */
		pa->have_settings = old->have_settings;
		pa->star_conf = old->star_conf;
		pa->aperture_factor = old->aperture_factor;
		pa->minval = old->minval;
		pa->maxval = old->maxval;
		pa->cmf = old->cmf;
		if (old->destroy_fn)
			old->destroy_fn(old);
	}
	if (spcc && !spcc_args_are_complete(pa)) {
		free_photometric_cc_data(pa);
		return;   /* reported; the dialog stays open */
	}
	gchar *pblob = op_desc_photometric_cc.serialize(pa);
	gchar *blob = pblob;
	if (joint) {
		gchar *jparams = NULL;
		GPtrArray *snap = nde_history_snapshot(NULL);
		for (guint i = 0; snap && i < snap->len; i++) {
			const nde_record *rec = g_ptr_array_index(snap, i);
			if (rec->record_id == rid)
				jparams = g_strdup(rec->params);
		}
		if (snap)
			g_ptr_array_unref(snap);
		struct nde_joint_group_calib_data *gd = jparams ?
				op_desc_flis_group_calibration.deserialize(jparams,
						op_desc_flis_group_calibration.version) : NULL;
		g_free(jparams);
		if (!gd) {
			siril_log_error(_("The recorded step could not be re-read — nothing was changed\n"));
			g_free(pblob);
			free_photometric_cc_data(pa);
			return;
		}
		g_free(gd->pcc_blob);
		gd->pcc_blob = pblob;   /* ownership moves; freed with gd */
		blob = op_desc_flis_group_calibration.serialize(gd);
		nde_joint_group_calib_data_free(gd);
	}
	free_photometric_cc_data(pa);
	/* refresh via nde_history_changed.  If refused, the dialog stays open to try
	 * again. */
	if (nde_amend_start_serialized(rid, blob)) {
		pcc_end_amend();
		siril_close_dialog("s_pcc_dialog");
	}
	g_free(blob);
}

void on_button_cc_bkg_auto_toggled(GtkCheckButton *button,
		gpointer user_data) {
	GtkWidget *box_cc_manual_bkg;

	box_cc_manual_bkg = lookup_widget("box_cc_manual_bkg");
	gtk_widget_set_sensitive(box_cc_manual_bkg, !siril_toggle_get_active(GTK_WIDGET(button)));
}

void on_button_cc_bkg_selection_clicked(GtkButton *button, gpointer user_data) {
	static GtkSpinButton *selection_cc_bkg_value[4] = { NULL, NULL, NULL, NULL };

	if ((!com.selection.h) || (!com.selection.w)) {
		siril_message_dialog(GTK_MESSAGE_WARNING, _("There is no selection"),
				_("Make a selection of the background area"));
		return;
	}

	if (!selection_cc_bkg_value[0]) {
		selection_cc_bkg_value[0] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_x"));
		selection_cc_bkg_value[1] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_y"));
		selection_cc_bkg_value[2] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_w"));
		selection_cc_bkg_value[3] = GTK_SPIN_BUTTON(lookup_widget("spin_cc_bkg_h"));
	}

	gtk_spin_button_set_value(selection_cc_bkg_value[0], com.selection.x);
	gtk_spin_button_set_value(selection_cc_bkg_value[1], com.selection.y);
	gtk_spin_button_set_value(selection_cc_bkg_value[2], com.selection.w);
	gtk_spin_button_set_value(selection_cc_bkg_value[3], com.selection.h);

	delete_selected_area(); // needed because we don't want the selection being used for astrometry
}

void on_combophoto_catalog_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	static GtkLabel *photocat_label = NULL;
	if (!photocat_label) {
		photocat_label = GTK_LABEL(lookup_widget("photometric_catalog_label"));
	}
	switch (gtk_drop_down_get_selected(combo)) {
		case 0: // NOMAD
			gtk_label_set_text(photocat_label, local_kstars_available() ? _("(local catalogue)") : _("(online catalogue)"));
			break;
		case 1: // APASS
			gtk_label_set_text(photocat_label, _("(online catalogue)"));
			break;
		case 2: // GAIA
			gtk_label_set_text(photocat_label, local_gaia_available() ? ("(local catalogue)"): _("(online catalogue)"));
			break;
		default:
			break;
	}
}

void on_ComboBoxSPCCCatalog_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	(void)obj;
	(void)pspec;
	GtkLabel *photocat_label = GTK_LABEL(lookup_widget("photometric_catalog_label"));
	siril_cat_index cat = get_spcc_catalog_from_GUI();
	if (!spcc_populating && pcc_amending())
		pcc_amend.spcc_catalog = cat;
	else if (!spcc_populating)
		spcc_user_choice = cat;
	switch (cat) {
		case CAT_REMOTE_GAIA_XPCTS:
		case CAT_REMOTE_GAIA_XPSAMP:
			gtk_label_set_text(photocat_label, _("(online catalogue)"));
			break;
		case CAT_LOCAL_GAIA_XPCTS:
		case CAT_LOCAL_GAIA_XPSAMP:
			gtk_label_set_text(photocat_label, _("(local catalogue)"));
			break;
		default:
			gtk_label_set_text(photocat_label, "");
			break;
	}
}

static void set_bg_sigma(struct photometric_cc_data *args) {
	GtkWidget *lower_widget = lookup_widget("bg_tol_lower");
	GtkWidget *upper_widget = lookup_widget("bg_tol_upper");
	args->t0 = 0.f - gtk_spin_button_get_value(GTK_SPIN_BUTTON(lower_widget));
	args->t1 = gtk_spin_button_get_value(GTK_SPIN_BUTTON(upper_widget));
}

static void read_spcc_args(struct photometric_cc_data *args) {
	GtkWidget *mono_sensor_check = lookup_widget("spcc_sensor_switch");
	GtkWidget *whiteref = lookup_widget("combo_spcc_whitepoint");
	GtkWidget *monosensor = lookup_widget("combo_spcc_sensors_mono");
	GtkWidget *oscsensor = lookup_widget("combo_spcc_sensors_osc");
	GtkWidget *filters_r = lookup_widget("combo_spcc_filters_r");
	GtkWidget *filters_g = lookup_widget("combo_spcc_filters_g");
	GtkWidget *filters_b = lookup_widget("combo_spcc_filters_b");
	GtkWidget *filters_osc = lookup_widget("combo_spcc_filters_osc");
	GtkWidget *filters_lpf = lookup_widget("combo_spcc_filters_lpf");
	GtkWidget *spcc_plot = lookup_widget("spcc_plot_fits");
	GtkWidget *nb_mode = lookup_widget("spcc_toggle_nb");
	GtkWidget *nb_r_wl = lookup_widget("spcc_nb_r_wl");
	GtkWidget *nb_g_wl = lookup_widget("spcc_nb_g_wl");
	GtkWidget *nb_b_wl = lookup_widget("spcc_nb_b_wl");
	GtkWidget *nb_r_bw = lookup_widget("spcc_nb_r_bw");
	GtkWidget *nb_g_bw = lookup_widget("spcc_nb_g_bw");
	GtkWidget *nb_b_bw = lookup_widget("spcc_nb_b_bw");
	GtkWidget *spcc_atmos_corr = lookup_widget("spcc_atmos_corr");
	GtkWidget *spcc_height = lookup_widget("spcc_height");
	GtkWidget *spcc_pressure = lookup_widget("spcc_pressure");
	GtkWidget *spcc_pressure_is_slp = lookup_widget("spcc_pressure_is_slp");

	args->atmos_corr = siril_toggle_get_active(GTK_WIDGET(spcc_atmos_corr));
	args->atmos_obs_height = gtk_spin_button_get_value(GTK_SPIN_BUTTON(spcc_height));
	args->atmos_pressure = gtk_spin_button_get_value(GTK_SPIN_BUTTON(spcc_pressure));
	args->atmos_pressure_is_slp = siril_toggle_get_active(GTK_WIDGET(spcc_pressure_is_slp));
	args->spcc_mono_sensor = gtk_switch_get_active(GTK_SWITCH(mono_sensor_check));
	args->selected_white_ref = gtk_drop_down_get_selected(GTK_DROP_DOWN(whiteref));
	args->selected_sensor_m = gtk_drop_down_get_selected(GTK_DROP_DOWN(monosensor));
	args->selected_sensor_osc = gtk_drop_down_get_selected(GTK_DROP_DOWN(oscsensor));
	args->selected_filter_r = gtk_drop_down_get_selected(GTK_DROP_DOWN(filters_r));
	args->selected_filter_g = gtk_drop_down_get_selected(GTK_DROP_DOWN(filters_g));
	args->selected_filter_b = gtk_drop_down_get_selected(GTK_DROP_DOWN(filters_b));
	args->selected_filter_osc = gtk_drop_down_get_selected(GTK_DROP_DOWN(filters_osc));
	GList *osc = g_list_nth(com.spcc_data.osc_sensors, args->selected_sensor_osc);
	if (osc) {
		osc_sensor *oscsen = (osc_sensor*) osc->data;
		args->is_dslr = oscsen->channel[0].is_dslr;
	} else {
		args->is_dslr = favourites()->is_dslr;
	}

	args->selected_filter_lpf = gtk_drop_down_get_selected(GTK_DROP_DOWN(filters_lpf));
	args->do_plot = siril_toggle_get_active(GTK_WIDGET(spcc_plot));
	args->nb_mode = siril_toggle_get_active(GTK_WIDGET(nb_mode));
	args->nb_center[RLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_r_wl));
	args->nb_center[GLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_g_wl));
	args->nb_center[BLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_b_wl));
	args->nb_bandwidth[RLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_r_bw));
	args->nb_bandwidth[GLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_g_bw));
	args->nb_bandwidth[BLAYER] = gtk_spin_button_get_value(GTK_SPIN_BUTTON(nb_b_bw));
}

/* FALSE, with a message, if something is not selected */
static gboolean spcc_args_are_complete(struct photometric_cc_data *args) {
	for (spcc_entry e = 0; e < SPCC_NB_ENTRIES; e++) {
		/* the name: of a step in the history, which can be missing */
		if (!spcc_entry_is_used(args, e) || args->entry_name[e] || *spcc_entry_position(args, e) != -1)
			continue;
		if (args->spcc_mono_sensor)
			siril_log_error(_("Error: ensure mono sensor, R, G and B filters and white reference are selected.\n"));
		else
			siril_log_error(_("Error: ensure OSC sensor, OSC filter or NB filter values, and white reference are selected.\n"));
		return FALSE;
	}
	return TRUE;
}

void on_spcc_combo_changed(GObject *obj, GParamSpec *pspec, gpointer user_data);

/**
 * Validates a string for safe use in GTK widgets
 * @param str The string to validate
 * @return TRUE if string is valid, FALSE otherwise
 */
static gboolean is_valid_string(const char *str) {
	// Check for NULL pointer
	if (!str) {
		return FALSE;
	}

	// Check for empty string
	if (strlen(str) == 0) {
		return FALSE;
	}

	// Check for reasonable length (prevent buffer overflows/memory issues)
	if (strlen(str) > 1000) {
		return FALSE;
	}

	return TRUE;
}

void fill_combo_from_glist(GtkWidget *widget, GList *list, int channel, const gchar *favourite) {
	// Input validation
	if (!widget) {
		siril_log_debug("fill_combo_from_glist: widget is NULL\n");
		return;
	}

	if (!GTK_IS_DROP_DOWN(widget)) {
		siril_log_debug("fill_combo_from_glist: widget is not a GtkDropDown\n");
		return;
	}

	// Critical: Check if list is NULL
	if (!list) {
		siril_log_debug("fill_combo_from_glist: list is NULL, cannot populate combo\n");
		return;
	}

	GtkDropDown *combo = GTK_DROP_DOWN(widget);

	// Block our handler while we rebuild the model, not those of GTK, which
	// come and go with the entries.
	g_signal_handlers_block_matched(combo, G_SIGNAL_MATCH_FUNC, 0, 0, NULL,
			on_spcc_combo_changed, NULL);

	// Clear the model
	siril_drop_down_clear_strings(combo);

	GList *iterator = list;
	int active_index = -1;
	int item_count = 0;

	// Validate list length to prevent infinite loops
	int max_items = 10000; // reasonable upper limit
	GList *temp_iter = list;
	int list_length = 0;
	while (temp_iter && list_length < max_items) {
		list_length++;
		temp_iter = temp_iter->next;
	}

	if (list_length >= max_items) {
		siril_log_debug("fill_combo_from_glist: list appears to be corrupted (too long or circular)\n");
		goto cleanup;
	}

	if (list == com.spcc_data.osc_sensors) {
		spcc_debug_print("fill_combo_from_glist: populating OSC sensors (%d items)\n", list_length);

		while (iterator && item_count < max_items) {
			// Validate iterator and its data
			if (!iterator->data) {
				siril_log_debug("fill_combo_from_glist: NULL data in osc_sensors list at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			osc_sensor *object = (osc_sensor *)iterator->data;

			// Comprehensive validation of osc_sensor object
			if (!object) {
				siril_log_debug("fill_combo_from_glist: NULL osc_sensor object at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			if (!object->channel[0].model) {
				siril_log_debug("fill_combo_from_glist: NULL model string in osc_sensor at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			// Validate string
			if (!is_valid_string(object->channel[0].model)) {
				siril_log_debug("fill_combo_from_glist: invalid string in osc_sensor at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			// Attempt to add to combo box
			siril_drop_down_append_text(combo, object->channel[0].model);
			iterator = iterator->next;
			item_count++;
		}

		// Get favourite index with validation
		if (favourite) {
			active_index = get_favourite_oscsensor(list, favourite);
		}

	} else {
		spcc_debug_print("fill_combo_from_glist: populating SPCC objects (%d items)\n", list_length);

		while (iterator && item_count < max_items) {
			// Validate iterator and its data
			if (!iterator->data) {
				gchar *listname = NULL;
				if (list == com.spcc_data.osc_sensors)
					listname = g_strdup("ocs_sensors");
				else if (list == com.spcc_data.mono_sensors)
					listname = g_strdup("mono_sensors");
				else if (list == com.spcc_data.osc_filters)
					listname = g_strdup("osc_filters");
				else if (list == com.spcc_data.wb_ref)
					listname = g_strdup("wb_ref");
				else if (list == com.spcc_data.osc_lpf)
					listname = g_strdup("osc_lpf");
				else if (list == com.spcc_data.mono_filters[RLAYER])
					listname = g_strdup("mono filters (red)");
				else if (list == com.spcc_data.mono_filters[GLAYER])
					listname = g_strdup("mono filters (green)");
				else if (list == com.spcc_data.mono_filters[BLAYER])
					listname = g_strdup("mono filters (blue)");
				siril_log_debug("fill_combo_from_glist: NULL data in spcc_object list %s at item %d\n", listname, item_count);
				g_free(listname);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			spcc_object *object = (spcc_object *)iterator->data;

			// Comprehensive validation of spcc_object
			if (!object) {
				siril_log_debug("fill_combo_from_glist: NULL spcc_object at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			if (!object->name) {
				siril_log_debug("fill_combo_from_glist: NULL name in spcc_object at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			// Validate string
			if (!is_valid_string(object->name)) {
				siril_log_debug("fill_combo_from_glist: invalid string in spcc_object at item %d\n", item_count);
				iterator = iterator->next;
				item_count++;
				continue;
			}

			// Attempt to add to combo box
			siril_drop_down_append_text(combo, object->name);
			iterator = iterator->next;
			item_count++;
		}

		// Get favourite index with validation
		if (favourite) {
			active_index = get_favourite_spccobject(list, favourite);
		}
	}

	spcc_debug_print("fill_combo_from_glist: successfully added %d items to combo\n", item_count);

cleanup:
	g_signal_handlers_unblock_matched(combo, G_SIGNAL_MATCH_FUNC, 0, 0, NULL,
			on_spcc_combo_changed, NULL);

	// Set active index with validation
	if (active_index >= 0 && active_index < item_count) {
		gtk_drop_down_set_selected(GTK_DROP_DOWN(combo), active_index);
		spcc_debug_print("fill_combo_from_glist: set active index to %d\n", active_index);
	} else if (active_index >= 0) {
		siril_log_debug("fill_combo_from_glist: favourite index %d is out of range (max: %d)\n", active_index, item_count - 1);
	}
}

gboolean populate_spcc_combos(gpointer user_data) {
	siril_log_debug("populate_spcc_combos: starting\n");

	// Validate we're on the main thread
	if (!g_main_context_is_owner(g_main_context_default())) {
		siril_log_debug("populate_spcc_combos: ERROR - not called from main thread!\n");
		goto end;
	}

	// Comprehensive validation of critical data structures before use
	if (!com.spcc_data.osc_sensors) {
		siril_log_debug("populate_spcc_combos: ERROR - osc_sensors is NULL\n");
		goto end;
	}
	if (!com.spcc_data.mono_sensors) {
		siril_log_debug("populate_spcc_combos: ERROR - mono_sensors is NULL\n");
		goto end;
	}
	if (!com.spcc_data.osc_filters) {
		siril_log_debug("populate_spcc_combos: ERROR - osc_filters is NULL\n");
		goto end;
	}
	if (!com.spcc_data.wb_ref) {
		siril_log_debug("populate_spcc_combos: ERROR - wb_ref is NULL\n");
		goto end;
	}
	if (!com.spcc_data.osc_lpf) {
		siril_log_debug("populate_spcc_combos: ERROR - osc_lpf is NULL\n");
		goto end;
	}
	// Check individual filter arrays
	if (!com.spcc_data.mono_filters[RLAYER]) {
		siril_log_debug("populate_spcc_combos: ERROR - red filters (RLAYER) is NULL\n");
		goto end;
	}
	if (!com.spcc_data.mono_filters[GLAYER]) {
		siril_log_debug("populate_spcc_combos: ERROR - green filters (GLAYER) is NULL\n");
		goto end;
	}
	if (!com.spcc_data.mono_filters[BLAYER]) {
		siril_log_debug("populate_spcc_combos: ERROR - blue filters (BLAYER) is NULL\n");
		goto end;
	}
	// Look up all the widgets here with validation
	GtkWidget *oscfilters = lookup_widget("combo_spcc_filters_osc");
	if (!oscfilters) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_filters_osc widget\n");
		goto end;
	}
	GtkWidget *rfilters = lookup_widget("combo_spcc_filters_r");
	if (!rfilters) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_filters_r widget\n");
		goto end;
	}
	GtkWidget *gfilters = lookup_widget("combo_spcc_filters_g");
	if (!gfilters) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_filters_g widget\n");
		goto end;
	}
	GtkWidget *bfilters = lookup_widget("combo_spcc_filters_b");
	if (!bfilters) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_filters_b widget\n");
		goto end;
	}
	GtkWidget *lpfilters = lookup_widget("combo_spcc_filters_lpf");
	if (!lpfilters) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_filters_lpf widget\n");
		goto end;
	}
	GtkWidget *monosensors = lookup_widget("combo_spcc_sensors_mono");
	if (!monosensors) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_sensors_mono widget\n");
		goto end;
	}
	GtkWidget *oscsensors = lookup_widget("combo_spcc_sensors_osc");
	if (!oscsensors) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_sensors_osc widget\n");
		goto end;
	}
	GtkWidget *whitepoint = lookup_widget("combo_spcc_whitepoint");
	if (!whitepoint) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find combo_spcc_whitepoint widget\n");
		goto end;
	}
	GtkWidget *switch_widget_lookup = lookup_widget("spcc_sensor_switch");
	if (!switch_widget_lookup) {
		siril_log_debug("populate_spcc_combos: ERROR - could not find spcc_sensor_switch widget\n");
		goto end;
	}
	GtkSwitch *switch_widget = GTK_SWITCH(switch_widget_lookup);
	if (!GTK_IS_SWITCH(switch_widget)) {
		siril_log_debug("populate_spcc_combos: ERROR - spcc_sensor_switch is not a GtkSwitch\n");
		goto end;
	}
	// Validate preferences exist (basic check)
	if (!favourites()->oscfilterpref) {
		siril_log_debug("populate_spcc_combos: WARNING - oscfilterpref is NULL\n");
	}

	// Initialize filters with error handling
	spcc_debug_print("populate_spcc_combos: populating OSC filters\n");
	fill_combo_from_glist(oscfilters, com.spcc_data.osc_filters, -1, favourites()->oscfilterpref);

	spcc_debug_print("populate_spcc_combos: populating red filters\n");
	fill_combo_from_glist(rfilters, com.spcc_data.mono_filters[RLAYER], RLAYER, favourites()->redpref);

	spcc_debug_print("populate_spcc_combos: populating green filters\n");
	fill_combo_from_glist(gfilters, com.spcc_data.mono_filters[GLAYER], GLAYER, favourites()->greenpref);

	spcc_debug_print("populate_spcc_combos: populating blue filters\n");
	fill_combo_from_glist(bfilters, com.spcc_data.mono_filters[BLAYER], BLAYER, favourites()->bluepref);

	spcc_debug_print("populate_spcc_combos: populating LP filters\n");
	fill_combo_from_glist(lpfilters, com.spcc_data.osc_lpf, -1, favourites()->lpfpref);

	spcc_debug_print("populate_spcc_combos: populating mono sensors\n");
	fill_combo_from_glist(monosensors, com.spcc_data.mono_sensors, -1, favourites()->monosensorpref);

	spcc_debug_print("populate_spcc_combos: populating OSC sensors\n");
	fill_combo_from_glist(oscsensors, com.spcc_data.osc_sensors, -1, favourites()->oscsensorpref);

	spcc_debug_print("populate_spcc_combos: populating white point\n");
	fill_combo_from_glist(whitepoint, com.spcc_data.wb_ref, -1, "Average Spiral Galaxy");

	spcc_debug_print("populate_spcc_combos: setting switch state\n");
	gtk_switch_set_active(switch_widget, favourites()->is_mono);

	siril_log_debug("populate_spcc_combos: completed successfully\n");
end:
	return FALSE;
}

gpointer populate_spcc_combos_async(gpointer user_data) {
	load_spcc_metadata_if_needed();
	// update combos back in the GTK thread
	gui_mutex_lock(); // force deconfliction with other GUI updates (specifically the script menu)
	execute_idle_and_wait_for_it(populate_spcc_combos, NULL);
	gui_mutex_unlock();
	return GINT_TO_POINTER(0);
}

static void set_osc_lpf_visibility() {
	gboolean sensor_is_osc = !gtk_switch_get_active(GTK_SWITCH(lookup_widget("spcc_sensor_switch")));
	gboolean is_dslr;
	GList *osc = g_list_nth(com.spcc_data.osc_sensors, gtk_drop_down_get_selected(GTK_DROP_DOWN(lookup_widget("combo_spcc_sensors_osc"))));
	if (osc) {
		osc_sensor *oscsensor = (osc_sensor*) osc->data;
		is_dslr = oscsensor->channel[0].is_dslr;
	} else {
		is_dslr = favourites()->is_dslr;
	}
	GtkWidget *widget = lookup_widget("label_spcc_filters_lpf");
	gtk_widget_set_visible(widget, (is_dslr && sensor_is_osc));
	widget = lookup_widget("combo_spcc_filters_lpf");
	gtk_widget_set_visible(widget, (is_dslr && sensor_is_osc));
	widget = lookup_widget("details_spcc_filters_lpf");
	gtk_widget_set_visible(widget, (is_dslr && sensor_is_osc));
}

void on_spcc_sensor_switch_state_set(GtkSwitch *widget, gboolean state, gpointer user_data) {
	favourites()->is_mono = state;
	GtkLabel *label = GTK_LABEL(user_data);
    GtkWidget *w;

    state ? gtk_label_set_text(label, _("mono")) : gtk_label_set_text(label, _("one-shot color (OSC)"));

	w = lookup_widget("label_spcc_sensors_osc");
	gtk_widget_set_visible(w, !state);
	w = lookup_widget("combo_spcc_sensors_osc");
	gtk_widget_set_visible(w, !state);
	w = lookup_widget("details_spcc_sensors_osc");
	gtk_widget_set_visible(w, !state);
	w = lookup_widget("label_spcc_filters_osc");
	gtk_widget_set_visible(w, !state && !favourites()->nb_mode);
	w = lookup_widget("combo_spcc_filters_osc");
	gtk_widget_set_visible(w, !state && !favourites()->nb_mode);
	w = lookup_widget("details_spcc_filters_osc");
	gtk_widget_set_visible(w, !state && !favourites()->nb_mode);
	w = lookup_widget("combo_spcc_sensors_mono");
	gtk_widget_set_visible(w, state);
	w = lookup_widget("label_spcc_sensors_mono");
	gtk_widget_set_visible(w, state);
	w = lookup_widget("details_spcc_sensors_mono");
	gtk_widget_set_visible(w, state);
	w = lookup_widget("combo_spcc_filters_r");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("label_spcc_filters_r");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("details_spcc_filters_r");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("combo_spcc_filters_g");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("label_spcc_filters_g");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("details_spcc_filters_g");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("combo_spcc_filters_b");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("label_spcc_filters_b");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	w = lookup_widget("details_spcc_filters_b");
	gtk_widget_set_visible(w, state && !favourites()->nb_mode);
	set_osc_lpf_visibility();
}

void on_osc_filter_enable_toggled(GtkToggleButton *button, gpointer user_data) {
	int state = siril_toggle_get_active(GTK_WIDGET(button));
	GtkWidget *widget = lookup_widget("combo_spcc_filters_osc");
	gtk_widget_set_sensitive(widget, state);
}

static spcc_object *cbdata = NULL;

void on_spcc_details_plot_clicked(GtkButton *button, gpointer user_data);

void on_spcc_details_clicked(GtkButton *button, gpointer user_data) {
	GtkWidget *win = lookup_widget("spcc_details");
	gtk_widget_set_visible(win, FALSE);
	GtkWidget *widget = GTK_WIDGET(button);
	GtkDropDown *combo = NULL;
	int n;
	GList *list = NULL;
	spcc_object *object = NULL;
	if (widget == lookup_widget("details_spcc_sensors_osc")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_sensors_osc"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.osc_sensors, n);
	} else if (widget == lookup_widget("details_spcc_sensors_mono")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_sensors_mono"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.mono_sensors, n);
	} else if (widget == lookup_widget("details_spcc_filters_osc")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_osc"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.osc_filters, n);
	} else if (widget == lookup_widget("details_spcc_filters_r")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_r"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.mono_filters[RLAYER], n);
	} else if (widget == lookup_widget("details_spcc_filters_g")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_g"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.mono_filters[GLAYER], n);
	} else if (widget == lookup_widget("details_spcc_filters_b")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_b"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.mono_filters[BLAYER], n);
	} else if (widget == lookup_widget("details_spcc_filters_lpf")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_lpf"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.osc_lpf, n);
	} else if (widget == lookup_widget("details_spcc_wb")) {
		combo = GTK_DROP_DOWN(lookup_widget("combo_spcc_whitepoint"));
		n = gtk_drop_down_get_selected(combo);
		if (n == -1)
			goto no_selection;
		list = g_list_nth(com.spcc_data.wb_ref, n);
	}
	if (!list)
		goto no_selection;
	// For OSC sensors which use the osc_sensor data structure this is a bit cheeky
	// but it works because the first element of the struct is a spcc_object, and
	// saves handling them differently.
	object = (spcc_object*) list->data;

	GtkLabel *label = GTK_LABEL(lookup_widget("spcc_details_name"));
	gtk_label_set_text(label, object->type == OSC_SENSORS ? object->model : object->name);
	label = GTK_LABEL(lookup_widget("spcc_details_mfr"));
	gtk_label_set_text(label, object->manufacturer);
	label = GTK_LABEL(lookup_widget("spcc_details_version"));
	gchar *version_text = g_strdup_printf("%d", object->version);
	gtk_label_set_text(label, version_text);
	g_free(version_text);
	label = GTK_LABEL(lookup_widget("spcc_details_source"));
	gtk_label_set_text(label, object->source);
	label = GTK_LABEL(lookup_widget("spcc_details_nsamples"));
	gchar *nsamples_text = g_strdup_printf("%d", object->n);
	gtk_label_set_text(label, nsamples_text);
	g_free(nsamples_text);
	label = GTK_LABEL(lookup_widget("spcc_details_comment"));
	gboolean comment_visible;
	if (object->comment != NULL) {
		gtk_label_set_text(label, object->comment);
		comment_visible = TRUE;
	} else {
		comment_visible = FALSE;
	}
	gtk_widget_set_visible(GTK_WIDGET(label), comment_visible);
	gtk_widget_set_visible(GTK_WIDGET(lookup_widget("spcc_details_comment_label")), comment_visible);
	cbdata = object;

	gtk_window_set_transient_for(GTK_WINDOW(win), GTK_WINDOW(lookup_widget("s_pcc_dialog")));
	/* Here this is wanted that we do not use siril_open_dialog */
	gtk_widget_set_visible(win, TRUE);
	return;
	no_selection:
	siril_message_dialog( GTK_MESSAGE_WARNING, _("Warning"), _("No selection made: no details to show."));
	return;
}

static void normalize_y(spcc_object *object, double min_wl, double max_wl) {
	int i = 0, j = 0;
	double maximum = -DBL_MAX;
	if (min_wl < object->x[0] || max_wl > object->x[object->n-1])
		return;

	while (object->x[i] < min_wl)
		i++;
	while (object->x[j] < max_wl)
		j++;
	for (int k = i ; k < j ; k++) {
		if (object->y[k] > maximum)
			maximum = object->y[k];
	}
	for (int k = 0 ; k < object->n ; k++)
		object->y[k] /= maximum;
}

void on_spcc_plot_all_clicked(GtkButton *button, gpointer user_data) {
	struct photometric_cc_data args = { 0 };
	read_spcc_args(&args);
	if (!spcc_args_are_complete(&args))
		return;
	GList *sensor_list = args.spcc_mono_sensor ? com.spcc_data.mono_sensors : com.spcc_data.osc_sensors;
	GList *filter_list_r = com.spcc_data.mono_filters[RLAYER];
	GList *filter_list_g = com.spcc_data.mono_filters[GLAYER];
	GList *filter_list_b = com.spcc_data.mono_filters[BLAYER];
	GList *filter_list_lpf = com.spcc_data.osc_lpf;
	GList *filter_list_osc = com.spcc_data.osc_filters;
	GList *whiteref_list = com.spcc_data.wb_ref;
	siril_plot_data *spl_data = init_siril_plot_data();
	if (!spl_data)
		return;
	siril_plot_set_xlabel(spl_data, _("Wavelength / nm"));
	siril_plot_set_savename(spl_data, "SPCC_data");
	siril_plot_set_title(spl_data, _("SPCC Data"));
	siril_plot_set_ylabel(spl_data, _("Quantum Efficiency / Transmittance / Rel. Photon Count"));

	int i = 0;
	if (args.spcc_mono_sensor) {
		spcc_object *sensor = NULL, *filter_r = NULL, *filter_g = NULL, *filter_b = NULL, *whiteref = NULL;
		if (args.selected_sensor_m >= 0 && args.selected_sensor_m < g_list_length (sensor_list))
			sensor = (spcc_object*) g_list_nth(sensor_list, args.selected_sensor_m)->data;
		if (!args.nb_mode) {
			if (args.selected_filter_r >= 0 && args.selected_filter_r < g_list_length (filter_list_r))
				filter_r = (spcc_object*) g_list_nth(filter_list_r, args.selected_filter_r)->data;
			if (args.selected_filter_g >= 0 && args.selected_filter_g < g_list_length (filter_list_g))
				filter_g = (spcc_object*) g_list_nth(filter_list_g, args.selected_filter_g)->data;
			if (args.selected_filter_b >= 0 && args.selected_filter_b < g_list_length (filter_list_b))
				filter_b = (spcc_object*) g_list_nth(filter_list_b, args.selected_filter_b)->data;
		}
		if (args.selected_white_ref >= 0 && args.selected_white_ref < g_list_length (whiteref_list))
			whiteref = (spcc_object*) g_list_nth(whiteref_list, args.selected_white_ref)->data;
		// there must not be any NULL spcc_object*s with non-NULL ones after them
		// (these should all be populated anyway)
		spcc_object* structs[6] = {  whiteref, sensor, filter_r, filter_g, filter_b, NULL };
		while (structs[i]) {
			load_spcc_object_arrays(structs[i]);
			if (structs[i] == whiteref)
				normalize_y(structs[i], 400, 700);
			gchar *spl_legend = g_strdup(structs[i]->name);
			siril_plot_add_xydata(spl_data, spl_legend, structs[i]->n, structs[i]->x, structs[i]->y, NULL, NULL);
			siril_plot_set_nth_color(spl_data, i+1, (double[3]){(double) (i == 2), (double) ((i == 3) + ((i == 1) * 0.5)), (double) ((i == 4) + ((i == 1) * 0.5)) });
			g_free(spl_legend);
			spcc_object_free_arrays(structs[i]);
			i++;
		}
		if (args.nb_mode) {
			double nbx[14] = {400.0,
				args.nb_center[0] - 0.5*args.nb_bandwidth[0], args.nb_center[0] - 0.5*args.nb_bandwidth[0],
				args.nb_center[0] + 0.5*args.nb_bandwidth[0], args.nb_center[0] + 0.5*args.nb_bandwidth[0],
				args.nb_center[1] - 0.5*args.nb_bandwidth[1], args.nb_center[1] - 0.5*args.nb_bandwidth[1],
				args.nb_center[1] + 0.5*args.nb_bandwidth[1], args.nb_center[1] + 0.5*args.nb_bandwidth[1],
				args.nb_center[2] - 0.5*args.nb_bandwidth[2], args.nb_center[2] - 0.5*args.nb_bandwidth[2],
				args.nb_center[2] + 0.5*args.nb_bandwidth[2], args.nb_center[2] + 0.5*args.nb_bandwidth[2], 1000.0};
			double nby[14] = { 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
			siril_plot_add_xydata(spl_data, _("Narrowband filters"), 14, nbx, nby, NULL, NULL);
			siril_plot_set_nth_color(spl_data, i+1, (double[3]){0.8, 0.8, 0.0});
		}
	} else {
		spcc_object *sensor_r = NULL, *sensor_g = NULL, *sensor_b = NULL, *filter_osc = NULL, *filter_lpf = NULL, *whiteref = NULL;
		if (args.selected_sensor_osc >= 0 && args.selected_sensor_osc < g_list_length (sensor_list)) {
			osc_sensor *osc = (osc_sensor*) g_list_nth(sensor_list, args.selected_sensor_osc)->data;
			sensor_r = &osc->channel[RLAYER];
			sensor_g = &osc->channel[GLAYER];
			sensor_b = &osc->channel[BLAYER];
		}
		if (!args.nb_mode) {
			if (args.selected_filter_osc >= 0 && args.selected_filter_osc < g_list_length (filter_list_osc))
				filter_osc = (spcc_object*) g_list_nth(filter_list_osc, args.selected_filter_osc)->data;
		}
		if (args.selected_filter_lpf >= 0 && args.selected_filter_lpf < g_list_length (filter_list_lpf))
			filter_lpf = (spcc_object*) g_list_nth(filter_list_lpf, args.selected_filter_lpf)->data;
		if (args.selected_white_ref >= 0 && args.selected_white_ref < g_list_length (whiteref_list))
			whiteref = (spcc_object*) g_list_nth(whiteref_list, args.selected_white_ref)->data;
		// there must not be any NULL spcc_object*s with non-NULL ones after them
		spcc_object* structs[7] = { whiteref, sensor_r, sensor_g, sensor_b, filter_osc, filter_lpf, NULL };
		while (structs[i]) {
			load_spcc_object_arrays(structs[i]);
			if (structs[i] == whiteref)
				normalize_y(structs[i], 400, 700);
			gchar *spl_legend = g_strdup(structs[i]->name);
			siril_plot_add_xydata(spl_data, spl_legend, structs[i]->n, structs[i]->x, structs[i]->y, NULL, NULL);
			siril_plot_set_nth_color(spl_data, i+1, (double[3]){(double) (i == 1 || i == 4), (double) ((i == 2) + ((i == 5) * 0.5)), (double) ((i == 3 || i == 4) + ((i == 5) * 0.5)) });
			g_free(spl_legend);
			spcc_object_free_arrays(structs[i]);
			i++;
		}
		if (args.nb_mode) {
			double nbx[14] = {400.0,
				args.nb_center[0] - 0.5*args.nb_bandwidth[0], args.nb_center[0] - 0.5*args.nb_bandwidth[0],
				args.nb_center[0] + 0.5*args.nb_bandwidth[0], args.nb_center[0] + 0.5*args.nb_bandwidth[0],
				args.nb_center[1] - 0.5*args.nb_bandwidth[1], args.nb_center[1] - 0.5*args.nb_bandwidth[1],
				args.nb_center[1] + 0.5*args.nb_bandwidth[1], args.nb_center[1] + 0.5*args.nb_bandwidth[1],
				args.nb_center[2] - 0.5*args.nb_bandwidth[2], args.nb_center[2] - 0.5*args.nb_bandwidth[2],
				args.nb_center[2] + 0.5*args.nb_bandwidth[2], args.nb_center[2] + 0.5*args.nb_bandwidth[2], 1000.0};
			double nby[14] = { 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0};
			siril_plot_add_xydata(spl_data, _("Narrowband filters"), 14, nbx, nby, NULL, NULL);
			siril_plot_set_nth_color(spl_data, i+1, (double[3]){0.8, 0.8, 0.0});
		}
	}
	if (args.atmos_corr) {
		if (!args.fit) args.fit = gfit;
		xpsampled atmos = init_xpsampled();
		fill_xpsampled_from_atmos_model(&atmos, &args);
		gchar *spl_legend = g_strdup(_("Atmosphere model"));
		siril_plot_add_xydata(spl_data, spl_legend, XPSAMPLED_LEN, atmos.x, atmos.y, NULL, NULL);
		siril_plot_set_nth_color(spl_data, i, (double[3]){ 0.67, 0.67, 1.0 } );
		g_free(spl_legend);
	}
	spl_data->datamin.x = MIN_PLOT;
	spl_data->datamax.x = MAX_PLOT;
	spl_data->datamax.y = min(spl_data->datamax.y, 1.2);
	spl_data->cfgdata.line.sz = 2;
	siril_add_pythonsafe_idle(create_new_siril_plot_window, spl_data);
	siril_add_idle(end_generic, NULL);
}

void on_spcc_details_plot_clicked(GtkButton *button, gpointer user_data) {
	gboolean is_osc_sensor = (cbdata->type == OSC_SENSORS);
	siril_plot_data *spl_data = init_siril_plot_data();
	if (!spl_data)
		return;
	siril_plot_set_xlabel(spl_data, _("Wavelength / nm"));
	siril_plot_set_savename(spl_data, "SPCC_data");
	if (is_osc_sensor) {
		osc_sensor *osc = (osc_sensor*) cbdata;
		gchar *title = g_strdup_printf(_("SPCC Data: %s"), osc->channel[0].model);
		siril_plot_set_title(spl_data, title);
		siril_plot_set_ylabel(spl_data, _("Quantum Efficiency"));
		for (int i = 0 ; i <3 ; i++) {
			load_spcc_object_arrays(&osc->channel[i]);
			gchar *spl_legend = g_strdup(osc->channel[i].name);
			siril_plot_add_xydata(spl_data, spl_legend, osc->channel[i].n, osc->channel[i].x, osc->channel[i].y, NULL, NULL);
			siril_plot_set_nth_color(spl_data, i+1, (double[3]){(double) i == 0, (double) i == 1, (double) i == 2});
			g_free(spl_legend);
			spcc_object_free_arrays(&osc->channel[i]);
		}
		g_free(title);
	} else {
		spcc_object *object = (spcc_object*) cbdata;
		load_spcc_object_arrays(object);
		gchar *title = g_strdup_printf(_("SPCC Data: %s"), object->name);
		siril_plot_set_title(spl_data, title);
		g_free(title);
		siril_plot_set_ylabel(spl_data, (object->type == MONO_SENSORS || object->type == OSC_SENSORS) ? _("Quantum Efficiency") : object->type == WB_REFS ? _("Relative photon count") : _("Transmittance"));

		siril_plot_add_xydata(spl_data, object->name, object->n, object->x, object->y, NULL, NULL);
		spcc_object_free_arrays(object);
	}
	spl_data->datamin.x = MIN_PLOT;
	if (cbdata->type != WB_REFS)
		spl_data->datamax.x = MAX_PLOT;
	spl_data->cfgdata.line.sz = 2;
	siril_add_pythonsafe_idle(create_new_siril_plot_window, spl_data);
	siril_add_idle(end_generic, NULL);
}

void on_spcc_details_close_clicked(GtkButton *button, gpointer user_data) {
	GtkWidget *win = lookup_widget("spcc_details");
	gtk_widget_set_visible(win, FALSE);
}

void on_spcc_combo_changed(GObject *obj, GParamSpec *pspec, gpointer user_data) {
	GtkDropDown *combo = GTK_DROP_DOWN(obj);
	(void)pspec;
	if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_sensors_osc"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->oscsensorpref) {
			g_free(favourites()->oscsensorpref);
			favourites()->oscsensorpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.osc_sensors, index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->oscsensorpref = g_strdup(object->model);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_sensors_mono"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->monosensorpref) {
			g_free(favourites()->monosensorpref);
			favourites()->monosensorpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.mono_sensors, index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->monosensorpref = g_strdup(object->name);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_osc"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->oscfilterpref) {
			g_free(favourites()->oscfilterpref);
			favourites()->oscfilterpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.osc_filters, index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->oscfilterpref = g_strdup(object->name);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_r"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->redpref) {
			g_free(favourites()->redpref);
			favourites()->redpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.mono_filters[RLAYER], index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->redpref = g_strdup(object->name);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_g"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->greenpref) {
			g_free(favourites()->greenpref);
			favourites()->greenpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.mono_filters[GLAYER], index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->greenpref = g_strdup(object->name);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_b"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->bluepref) {
			g_free(favourites()->bluepref);
			favourites()->bluepref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.mono_filters[BLAYER], index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->bluepref = g_strdup(object->name);
		}
	} else if (combo == GTK_DROP_DOWN(lookup_widget("combo_spcc_filters_lpf"))) {
		int index = gtk_drop_down_get_selected(combo);
		if (favourites()->lpfpref) {
			g_free(favourites()->lpfpref);
			favourites()->lpfpref = NULL;
		}
		GList *list = g_list_nth(com.spcc_data.osc_lpf, index);
		if (list) {
			spcc_object* object = (spcc_object*) list->data;
			favourites()->lpfpref = g_strdup(object->name);
		}
	}
	set_osc_lpf_visibility();
}

void on_spcc_toggle_nb_toggled(GtkCheckButton *button, gpointer user_data) {
	gboolean state = siril_toggle_get_active(GTK_WIDGET(button));
	favourites()->nb_mode = state;
	gtk_widget_set_visible(lookup_widget("spcc_nb_controls"), state);
	gtk_widget_set_visible(lookup_widget("label_spcc_filters_r"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("combo_spcc_filters_r"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("details_spcc_filters_r"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("label_spcc_filters_g"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("combo_spcc_filters_g"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("details_spcc_filters_g"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("label_spcc_filters_b"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("combo_spcc_filters_b"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("details_spcc_filters_b"), !state && favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("label_spcc_filters_osc"), !state && !favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("combo_spcc_filters_osc"), !state && !favourites()->is_mono);
	gtk_widget_set_visible(lookup_widget("details_spcc_filters_osc"), !state && !favourites()->is_mono);
}

void on_nb_spin_changed(GtkSpinButton *button, gpointer user_data) {
	if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_wl"))) {
		favourites()->red_wl = gtk_spin_button_get_value(button);
	} else if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_wl"))) {
		favourites()->green_wl = gtk_spin_button_get_value(button);
	} else if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_wl"))) {
		favourites()->blue_wl = gtk_spin_button_get_value(button);
	} else if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_r_bw"))) {
		favourites()->red_bw = gtk_spin_button_get_value(button);
	} else if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_g_bw"))) {
		favourites()->green_bw = gtk_spin_button_get_value(button);
	} else if (button == GTK_SPIN_BUTTON(lookup_widget("spcc_nb_b_bw"))) {
		favourites()->blue_bw = gtk_spin_button_get_value(button);
	}
}

void on_button_gaia_status_check_clicked(GtkButton *button, gpointer user_data) {
	refresh_spcc_remote_status(TRUE);
}

void on_spcc_atmos_corr_toggled(GtkCheckButton *button, gpointer user_data) {
	gtk_expander_set_expanded(GTK_EXPANDER(lookup_widget("spcc_atmos_widgets")), siril_toggle_get_active(GTK_WIDGET(button)));
}

void on_spcc_plot_atmos_clicked(GtkButton* button, gpointer user_data) {
	siril_plot_data *spl_data = init_siril_plot_data();
	if (!spl_data)
		return;

	siril_plot_set_xlabel(spl_data, _("Wavelength / nm"));
	siril_plot_set_savename(spl_data, "SPCC_data");
	gchar *title = g_strdup_printf(_("SPCC Data: Atmospheric model"));
	siril_plot_set_title(spl_data, title);
	g_free(title);
	siril_plot_set_ylabel(spl_data, _("Transmittance"));

	// Generate data
	xpsampled data = init_xpsampled();
	struct photometric_cc_data args = { 0 };
	read_spcc_args(&args);
	args.fit = gfit;
	fill_xpsampled_from_atmos_model(&data, &args);
	gchar *spl_legend = g_strdup_printf(_("Atmospheric model\nHeight: %d m\nPressure: %.2f hPa (%s)"), (int) args.atmos_obs_height, args.atmos_pressure, args.atmos_pressure_is_slp ? N_("sea level") : N_("local"));
	siril_plot_add_xydata(spl_data, spl_legend, XPSAMPLED_LEN, data.x, data.y, NULL, NULL);
	g_free(spl_legend);
	spl_data->datamin.x = MIN_PLOT;
	spl_data->datamax.x = MAX_PLOT;
	spl_data->cfgdata.line.sz = 2;
	siril_add_pythonsafe_idle(create_new_siril_plot_window, spl_data);
	siril_add_idle(end_generic, NULL);
}
