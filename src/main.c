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

#define MAIN
#ifdef HAVE_CONFIG_H
#  include <config.h>
#endif

// #define DEBUG_MAIN

#include <locale.h>
#include <stdio.h>
#include <string.h>

#include <fftw3.h>
#include <gsl/gsl_errno.h>
#include <gtk/gtk.h>

#include "gui-gtk4/histo_display.h"
#ifdef OS_OSX
#import <AppKit/AppKit.h>
#if defined(ENABLE_RELOCATABLE_RESOURCES)
#include <sys/param.h> /* PATH_MAX */
#include <libgen.h> /* dirname */
#include <sys/stat.h>
#endif /* ENABLE_RELOCATABLE_RESOURCES */
#elif _WIN32
#include <windows.h>
#endif

#ifdef HAVE_LIBCURL
#include <curl/curl.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef HAVE_LIBGIT2
#include <git2.h>
#endif

#include "algos/photometric_cc.h"
#include "algos/siril_random.h"
#include "core/command_line_processor.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/initfile.h"
#include "core/OS_utils.h"
#include "core/pipe.h"
#include "core/processing_thread.h"
#include "core/proto.h"
#include "core/signals.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_language.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "core/siril_update.h"
#include "git-version.h"
#include "gui-gtk4/callbacks.h"
#include "gui-gtk4/file_browser.h"
#include "gui-gtk4/gui_state.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/siril_actions.h"
#include "gui-gtk4/siril_css.h"
#include "gui-gtk4/splashscreen.h"
#include "gui-gtk4/ui_files.h"
#include "gui-gtk4/utils.h"
#include "io/conversion.h"
#include "io/script_repos.h"
#include "io/script_sync.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_pythonmodule.h"
#include "siril_resource.h"

/* initialize_spcc_mirrors() declared in algos/photometric_cc.h (via gui-gtk4/photometric_cc.h) */
void force_paned_restore();

/* the global variables of the whole project */
cominfo com = { 0 };	// the core data struct
guiinfo gui = { 0 };	// the gui data struct
fits *gfit = NULL;	// currently loaded image

/* File passed by the OS via the GApplication "open" signal (e.g. Finder's
 * "Open With" on macOS, or a file argument on Linux).  On macOS the "open"
 * signal fires re-entrantly inside the GApplication "startup" emission —
 * GTK's quartz backend calls [NSApp finishLaunching] from its startup handler
 * and the launch Apple Event is dispatched there — i.e. before the main loop
 * runs and before the window is mapped.  Opening the image straight from the
 * handler then renders into a surface that is never shown, leaving a blank
 * window.  We therefore stash the path here and open it from
 * close_splash_and_show_window_cb, after the window is actually visible and
 * on a normal main-loop iteration. */
static gchar *pending_open_path = NULL;
static gboolean main_window_shown = FALSE;
static gboolean process_pending_open_idle(gpointer user_data);

/* Callback to close splash screen and show main window after delay */
static gboolean close_splash_and_show_window_cb(gpointer user_data) {
	close_splash_screen();

	/* Make window visible.  GTK4: the .ui no longer carries visible=1 on
	 * GtkApplicationWindow (that triggered realisation before the
	 * <child type="titlebar"> was attached, producing the
	 * "gtk_window_set_titlebar() called on a realized window" warning).
	 * Show the window explicitly here. */
	GtkWidget *control_window = GTK_WIDGET(gtk_builder_get_object(gui.builder, "control_window"));
	gtk_widget_set_opacity(control_window, 1.0);
	gtk_widget_set_visible(control_window, TRUE);

	force_paned_restore();

	g_idle_add(first_start_cb, NULL);

	/* Now that the window is visible, open any file the OS handed us at
	 * launch.  Scheduling it as an idle (rather than running it inline)
	 * lets the window-show above complete first, so the image renders into
	 * a realised, on-screen surface.  The flag also tells siril_app_open
	 * that a later-arriving "open" can schedule itself directly. */
	main_window_shown = TRUE;
	if (pending_open_path)
		g_idle_add(process_pending_open_idle, NULL);

	return G_SOURCE_REMOVE;
}

static gchar *main_option_directory = NULL;
static gchar *main_option_script = NULL;
static gchar *main_option_initfile = NULL;
static gchar *main_option_rpipe_path = NULL;
static gchar *main_option_wpipe_path = NULL;
static gboolean main_option_pipe = FALSE;
static gboolean main_option_sync_spcc = FALSE;
static gboolean main_option_sync_scripts = FALSE;

static gboolean _print_version_and_exit(const gchar *option_name,
		const gchar *value, gpointer data, GError **error) {
#ifdef SIRIL_UNSTABLE
	g_print("%s %s-%s\n", PACKAGE, VERSION, SIRIL_GIT_VERSION_ABBREV);
#else
	g_print("%s %s\n", PACKAGE, VERSION);
#endif
	exit(EXIT_SUCCESS);
	return TRUE;
}

static gboolean _print_copyright_and_exit(const gchar *option_name,
		const gchar *value, gpointer data, GError **error) {
	g_print("Copyright © 2012-%s team free-astro\n", SIRIL_GIT_LAST_COMMIT_YEAR);
	exit(EXIT_SUCCESS);
	return TRUE;
}

static gboolean _print_list_of_formats_and_exit(const gchar *option_name,
		const gchar *value, gpointer data, GError **error) {
	list_format_available();
	exit(EXIT_SUCCESS);
	return TRUE;
}

static gboolean _set_offline(const gchar *option_name,
		const gchar *value, gpointer data, GError **error) {
	set_online_status(FALSE);
	return TRUE;
}

static GOptionEntry main_option[] = {
	{ "directory", 'd', 0, G_OPTION_ARG_FILENAME, &main_option_directory, N_("changing the current working directory as the argument"), NULL },
	{ "script", 's', 0, G_OPTION_ARG_FILENAME, &main_option_script, N_("run the siril commands script in console mode. If argument is equal to \"-\", then siril will read stdin input"), NULL },
	{ "initfile", 'i', 0, G_OPTION_ARG_FILENAME, &main_option_initfile, N_("load configuration from file name instead of the default configuration file"), NULL },
	{ "pipe", 'p', 0, G_OPTION_ARG_NONE, &main_option_pipe, N_("run in console mode with command and log stream through named pipes"), NULL },
	{ "inpipe", 'r', 0, G_OPTION_ARG_FILENAME, &main_option_rpipe_path, N_("specify the path for the read pipe, the one receiving commands"), NULL },
	{ "outpipe", 'w', 0, G_OPTION_ARG_FILENAME, &main_option_wpipe_path, N_("specify the path for the write pipe, the one outputting messages"), NULL },
	{ "sync_spcc", 0, 0, G_OPTION_ARG_NONE, &main_option_sync_spcc, N_("fetch the current SPCC mirror list from the internet and cache it locally, then exit"), NULL },
	{ "sync_scripts", 0, 0, G_OPTION_ARG_NONE, &main_option_sync_scripts, N_("update the list of approved script repositories and the script repositories, then exit"), NULL },
	{ "format", 'f', G_OPTION_FLAG_NO_ARG, G_OPTION_ARG_CALLBACK, _print_list_of_formats_and_exit, N_("print all supported image file formats (depending on installed libraries)" ), NULL },
	{ "offline", 'o', G_OPTION_FLAG_NO_ARG, G_OPTION_ARG_CALLBACK, _set_offline, N_("start in offline mode"), NULL },
	{ "version", 'v', G_OPTION_FLAG_NO_ARG, G_OPTION_ARG_CALLBACK, _print_version_and_exit, N_("print the application’s version"), NULL},
	{ "copyright", 'c', G_OPTION_FLAG_NO_ARG, G_OPTION_ARG_CALLBACK, _print_copyright_and_exit, N_("print the copyright"), NULL},
	{ NULL },
};

/* App-level actions available in every build.  Toolkit-specific extras
 * (e.g. GTK4's "open-recent" parameterised action) are registered by
 * register_toolkit_app_actions(), implemented per-toolkit in
 * src/gui/callbacks.c or src/gui-gtk4/callbacks.c, so main.c never
 * references symbols that live in only one of the two GUI trees. */
static GActionEntry app_entries[] = {
	{ "quit", quit_action_activate },
	{ "preferences", preferences_action_activate },
	{ "open",  open_action_activate },
	{ "save", save_action_activate },
	{ "save-as", save_as_action_activate },
	{ "about", about_action_activate }
};

gboolean builder_add_from_resource_with_replace(GtkBuilder *builder, const gchar* resource_path, GError** error) {
	// Load the resource data
	GBytes* resource_data = g_resources_lookup_data(resource_path, G_RESOURCE_LOOKUP_FLAGS_NONE, error);
	if (!resource_data) {
		return FALSE;
	}

	// Get the data as a string
	gsize data_size;
	const gchar* data = g_bytes_get_data(resource_data, &data_size);
#ifdef __APPLE__
	// Create a GString from the data
	GString *str = g_string_new_len(data, data_size);

	// Perform the replacement - no limit on number of replacements
	g_string_replace(str, "GDK_CONTROL_MASK", "GDK_META_MASK", 0);

	// Get the modified result
	const gchar *result = str->str;
#else
	const gchar* result = data;
#endif

	// Create and load the builder
	gboolean success = gtk_builder_add_from_string(builder, result, -1, error);

	// Clean up
#ifdef __APPLE__
	g_string_free(str, TRUE);  // TRUE to free the string data as well
#endif
	g_bytes_unref(resource_data);

	if (!success) {
		g_object_unref(builder);
		return FALSE;
	}

	return TRUE;
}

void load_ui_files() {
	GError *err = NULL;
	gboolean retval;

	/* try to load the first UI file, from the sources defined above */
	gui.builder = gtk_builder_new_from_resource(ui_files[0]);
	if (!gui.builder) {
		g_error(_("%s was not found or contains errors, "
					"cannot render GUI.\n Exiting.\n"), ui_files[0]);
		exit(EXIT_FAILURE);
	}
#ifdef DEBUG_MAIN
	siril_log_debug("Successfully loaded '%s'\n", ui_files[0]);
#endif

	uint32_t i = 1;
	while (*ui_files[i]) {

		/* try to load each successive UI file from ui_files */
		retval = gtk_builder_add_from_resource(gui.builder, ui_files[i], &err);
		if (!retval) {
			g_error(_("%s was not found or contains errors, "
						"cannot render GUI:\n%s\n Exiting.\n"), ui_files[i], err->message);
			g_clear_error(&err);
			exit(EXIT_FAILURE);
		}
#ifdef DEBUG_MAIN
		siril_log_debug("Successfully loaded '%s'\n", ui_files[i]);
#endif
		i++;
	}
	/* Now we load any UI files that use the primary accelerator.
	   These get processed specially so that on MacOS GDK_CONTROL_MASK is replaced
	   with GDK_META_MASK so that shortcuts work with Cmd as expected on that OS. */
	i = 0;
	while (*ui_files_with_primary_accelerator[i]) {
		retval = builder_add_from_resource_with_replace(gui.builder, ui_files_with_primary_accelerator[i], &err);
		if (!retval) {
			g_error(_("%s was not found or contains errors, "
			"cannot render GUI:\n%s\n Exiting.\n"), ui_files[i], err->message);
			g_clear_error(&err);
			exit(EXIT_FAILURE);
		}
		#ifdef DEBUG_MAIN
		siril_log_debug("Successfully loaded '%s'\n", ui_files[i]);
		#endif
		i++;
	}
}

#if defined (HAVE_FFTW3F_THREADS) && (_OPENMP)
void parallel_loop(void *(*work)(char *), char *jobdata, size_t elsize, int njobs, void *data)
{
#pragma omp parallel for
	for (int i = 0; i < njobs; ++i)
		work(jobdata + elsize * i);
}
#endif

static void global_initialization() {
	gsl_set_error_handler_off();
	com.star_is_seqdata = FALSE;
	com.stars = NULL;
	com.tilt = NULL;
	com.uniq = NULL;
	com.kernel = NULL;
	com.kernelsize = 0;
	com.kernelchannels = 0;
	com.spcc_remote_catalogue = g_strdup("https://zenodo.org/records/17988559/files");
	com.spcc_remote_catalogue_xpcts = NULL;	/* set by spcc_probe_mirrors() if a mirror serves it */
	memset(&com.spcc_data, 0, sizeof(struct spcc_data_store));
	memset(&com.selection, 0, sizeof(rectangle));
	memset(com.layers_hist, 0, sizeof(com.layers_hist));
	gui.selected_star = -1;
	gui.qphot = NULL;
	gui.draw_extra = NULL;
	gui.cvport = RED_VPORT;
	gui.show_excluded = TRUE;
	gui.sliders = MINMAX;
	gui.zoom_value = ZOOM_DEFAULT;
	gui.ratio = 0.0;
	gui.use_hd_remap = FALSE;
	for (int i = 0; i < 3 ; i++)
		gui.hd_remap_index[i] = NULL;

	siril_log_debug("Initializing processing thread...\n");
	processing_system_init();

	initialize_default_settings();	// com.pref
#ifdef HAVE_FFTW3F_MULTITHREAD
	fprintf(stdout, _("Initializing FFTW multithreading support...\n"));
	fftwf_init_threads(); // Should really only be called once so do it at startup
#endif
#if defined (HAVE_FFTW3F_THREADS) && (_OPENMP)
	// If we are using FFTW built against pthreads but are using OpenMP for other aspects of the
	// program, replace the parallel loop to avoid competing threads.
	// See https://www.fftw.org/fftw3_doc/Usage-of-Multi_002dthreaded-FFTW.html
	void fftw_threads_set_callback(
		void (*parallel_loop)(void *(*work)(char *), char *jobdata, size_t elsize, int njobs,
		void *data), void *data);
#endif

#ifdef _OPENMP
	omp_set_max_active_levels(2);
#endif

#ifdef HAVE_LIBGIT2
	git_libgit2_init();
#endif
}

static void siril_app_startup(GApplication *application) {
	/* Hybrid: this fires before siril_register_gui_iface() runs (inside
	 * activate), so siril_log_warning() hits the no-op log stub and never
	 * reaches the GUI log.  Keep an stderr copy too — on a macOS Finder
	 * launch that lands in Console.app / the unified log
	 * (log stream --predicate 'process == "siril"'). */
	signals_init();
	/*
	 * Force C locale for numbers to avoid "," being used as decimal separator.
	 * Called here and not in main() because setlocale(LC_ALL, "") is called as
	 * part of g_application_run().
	 */
	setlocale(LC_NUMERIC, "C");

#ifdef _WIN32
	GtkSettings *settings = gtk_settings_get_default();
	g_object_set(settings, "gtk-im-module", "ime", NULL);
#endif

	g_set_application_name(PACKAGE_NAME);
	/* Register our pixmaps resource directory with the icon theme so
	 * that named-icon lookups (e.g. "siril" for the window's titlebar
	 * icon) find /org/siril/ui/pixmaps/siril.svg.  Without this, a
	 * stock-iconless dev build falls back to the broken-image / no-entry
	 * placeholder.
	 */
	gtk_icon_theme_add_resource_path(
		gtk_icon_theme_get_for_display(gdk_display_get_default()),
		"/org/siril/ui/pixmaps");
	gtk_window_set_default_icon_name("siril");
	g_application_set_resource_base_path(application, "/org/siril/Siril/pixmaps/");

	g_action_map_add_action_entries(G_ACTION_MAP(application), app_entries,
			G_N_ELEMENTS(app_entries), application);
	register_toolkit_app_actions(application);
	/* GtkSourceView 5 auto-initialises, so no gtk_source_init() call is needed. */

#if defined(OS_OSX)
	/* GTK4's macOS backend dropped the GTK3 quartz workaround that forwarded
	 * performKeyEquivalent: to keyDown:.  Re-install it so Cmd+key shortcuts
	 * reach GTK4's shortcut controller without requiring a native menu bar. */
	siril_macos_fix_keyboard_shortcuts();
	/* GTK4's macOS backend leaves autohide popovers stuck open once their
	 * outside-click grab is lost; a local NSEvent monitor restores click-to-
	 * dismiss (see siril_macos_fix_popover_autohide). */
	siril_macos_fix_popover_autohide();
#endif
}

static gboolean siril_app_activated = FALSE;

static void siril_app_activate(GApplication *application) {
	/* Hybrid (see siril_app_startup): the BEGIN line precedes
	 * siril_register_gui_iface(), so keep an stderr copy. */
	if (siril_app_activated) return;
	siril_app_activated = TRUE;
	/* the first thing we need to do is to know if we are headless or not */
	if (main_option_script || main_option_pipe || main_option_sync_spcc || main_option_sync_scripts) {
		com.script = TRUE;
		com.headless = TRUE;
	}

	/* Show splash screen only in GUI mode */
	if (!com.headless) {
		show_splash_screen();
		update_splash_progress(_("Initializing..."), 0.0);
	}

#if defined(_WIN32) && !defined(SIRIL_UNSTABLE)
	ShowWindow(GetConsoleWindow(), SW_MINIMIZE); //hiding the console
#endif

	init_num_procs();

	if (!com.headless)
		update_splash_progress(_("Initializing random number generator..."), 0.05);
	siril_initialize_rng();

	if (!com.headless)
		update_splash_progress(_("Global initialization..."), 0.10);
	global_initialization();

	/* initialize sequence-related stuff */
	if (!com.headless)
		update_splash_progress(_("Initializing sequences..."), 0.15);
	initialize_sequence(&com.seq, TRUE);

	if (main_option_initfile) {
		com.initfile = g_strdup(main_option_initfile);
	}

	if (!com.headless)
		update_splash_progress(_("Loading configuration..."), 0.25);
	if (checkinitfile()) {
		fprintf(stderr,	_("Could not load or create settings file, exiting.\n"));
		exit(EXIT_FAILURE);
	}

	// After this point com.pref is populated
	if (!com.headless)
		update_splash_progress(_("Initializing language..."), 0.30);
	siril_language_parser_init();
	/* called unconditionally: an empty preference means "System Language",
	 * which still needs negotiating on platforms that give us no locale
	 * environment to inherit */
	language_init(com.pref.lang);
	if (com.headless)
		language_report_negotiation();	// no GUI log to wait for

	/* initialize converters (utilities used for different image types importing) */
	if (!com.headless)
		update_splash_progress(_("Loading image converters..."), 0.20);
	gchar *supported_files = initialize_converters();


	if (main_option_directory) {
		gchar *cwd_forced;
		if (!g_path_is_absolute(main_option_directory))
			cwd_forced = g_build_filename(g_get_current_dir(), main_option_directory, NULL);
		else cwd_forced = g_strdup(main_option_directory);

		siril_change_dir(cwd_forced, NULL);
		if (com.pref.wd)
			g_free(com.pref.wd);
		com.pref.wd = g_strdup(cwd_forced);
		// if provided to the command line, make it persistent
		g_free(cwd_forced);
	}
	else {
		if (com.pref.wd && com.pref.wd[0] != '\0')
			siril_change_dir(com.pref.wd, NULL);
		else {
			// no other option
			siril_change_dir(siril_get_startup_dir(), NULL);
		}
	}

	/* Must precede execute_script() / read_pipe(): both run the commands
	 * synchronously here, and SPCC needs the default mirror list in place
	 * before it reads the cached mirror list and probes the mirrors. */
	initialize_spcc_mirrors();

	/* --sync_spcc is a standalone action (it implies headless, see above):
	 * handle it before any script, pipe or GUI start-up. */
	if (main_option_sync_spcc) {
#if defined(HAVE_LIBCURL)
		curl_global_init(CURL_GLOBAL_ALL);
		siril_check_spcc_mirrors(TRUE, TRUE);
		g_free(supported_files);
		exit(EXIT_SUCCESS);
#else
		siril_log_error(_("This version of Siril was built without networking support, cannot sync SPCC mirrors.\n"));
		g_free(supported_files);
		exit(EXIT_FAILURE);
#endif
	}

	/* Standalone too. Without this option, the list and the repositories are not
	 * updated in headless mode */
	if (main_option_sync_scripts) {
		int retval = EXIT_FAILURE;
#if defined(HAVE_LIBCURL) && defined(HAVE_LIBGIT2)
		curl_global_init(CURL_GLOBAL_ALL);
		retval = script_sync_command_line() ? EXIT_FAILURE : EXIT_SUCCESS;
#else
		siril_log_error(_("This version of Siril was built without networking or git support, cannot update the script repositories.\n"));
#endif
		g_free(supported_files);
		exit(retval);
	}
#ifdef HAVE_LIBGIT2
	if (com.headless && com.pref.use_scripts_repository && script_trust_get_age() < 0)
		siril_log_warning(_("The script repositories have not been cloned: run siril-cli --sync_scripts to do it\n"));
#endif

	if (com.headless) {
		/* The python venv initialisation is not started on the headless path:
		 * the first `pyscript` starts it and waits for it (see
		 * execute_python_script() and main-cli.c, #2021). */
		if (main_option_script) {
			GInputStream *input_stream = NULL;

			if (g_strcmp0(main_option_script, "-") == 0) {
				input_stream = siril_input_stream_from_stdin();
			} else {
				GError *error = NULL;
				gchar *reason = NULL;
				if (!script_repos_check_path(main_option_script, &reason)) {
					siril_log_error(_("This script cannot be run: %s\n"), reason);
					exit(EXIT_FAILURE);
				}
				GFile *file = g_file_new_for_path(main_option_script);
				if (file)
					input_stream = (GInputStream *)g_file_read(file, NULL, &error);
				if (!input_stream) {
					if (error != NULL) {
						g_clear_error(&error);
						siril_log_message(_("File [%s] does not exist (from CWD, use absolute path?)\n"), main_option_script);
					}
					g_object_unref(file);
					exit(EXIT_FAILURE);
				}
				g_object_unref(file);
			}
#ifdef _WIN32
			ReconnectIO(1);
#endif
			if (execute_script(input_stream)) {
				exit(EXIT_FAILURE);
			}
		} else {
			pipe_start(main_option_rpipe_path, main_option_wpipe_path);
			read_pipe(main_option_rpipe_path);
		}
	}

	if (!com.headless) {
		/* Load GResource */
		update_splash_progress(_("Loading resources..."), 0.50);
		com.resource = siril_resource_get_resource();

		/* Load preferred theme */
		update_splash_progress(_("Loading theme..."), 0.55);
		load_prefered_theme(com.pref.gui.combo_theme);
		siril_set_animations(com.pref.gui.enable_animations);

		/* Load the css sheet for general style */
		update_splash_progress(_("Loading styles..."), 0.60);
		load_css_style_sheet();

		/* Load UI files */
		update_splash_progress(_("Loading user interface..."), 0.65);
		/* Register custom widget types before the builder reads any XML
		 * that references them. */
		siril_image_view_register();
		load_ui_files();
		init_histogram_overlay();
		siril_register_gui_iface();

		/* Make window transparent to keep splash on top but allow GTK calculations */
		GtkWidget *control_window = GTK_WIDGET(gtk_builder_get_object(gui.builder, "control_window"));
		gtk_widget_set_opacity(control_window, 0.0);

		/* Passing GApplication to the control center */
		gtk_window_set_application(GTK_WINDOW(GTK_APPLICATION_WINDOW(control_window)), GTK_APPLICATION(application));

#if defined(OS_OSX) && GTK_CHECK_VERSION(4, 18, 0)
		/* Enable macOS-native traffic-light window controls on the headerbar.
		 * Available since GTK 4.18; renders the close/minimise/maximise buttons
		 * as native Cocoa widgets in the top-left corner instead of GTK-drawn
		 * ones on the right. */
		GtkHeaderBar *bar = GTK_HEADER_BAR(gtk_builder_get_object(gui.builder, "headerbar"));
		gtk_header_bar_set_use_native_controls(bar, TRUE);
#endif

#if defined(OS_OSX)
		/* GTK4's macOS backend automatically adds app.preferences and app.about
		 * to the native Application menu, so hide them from the hamburger menu
		 * to avoid duplicates. The separator between Preferences and the help
		 * items is also hidden since it would otherwise appear at the top of the
		 * menu with nothing above it. */
		gtk_widget_set_visible(GTK_WIDGET(gtk_builder_get_object(gui.builder, "main_menu_preferences")), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(gtk_builder_get_object(gui.builder, "main_menu_separator")), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(gtk_builder_get_object(gui.builder, "main_menu_about")), FALSE);
#endif

		/* Load state of the main windows (position and maximized) */
		update_splash_progress(_("Restoring window state..."), 0.75);
		gui_function(load_main_window_state, NULL);

		update_splash_progress(_("Initializing SPCC..."), 0.80);
#if defined(HAVE_LIBCURL)
		curl_global_init(CURL_GLOBAL_ALL);
		/* Check for update */
		if (is_online()) {
			update_splash_progress(_("Checking for updates..."), 0.85);
			if (com.pref.check_update) {
				siril_check_updates(FALSE);
			}
			siril_check_notifications(FALSE);
		}

#else
		gtk_widget_set_visible(GTK_WIDGET(gtk_builder_get_object(gui.builder, "main_menu_updates")), FALSE);
		gtk_widget_set_visible(GTK_WIDGET(gtk_builder_get_object(gui.builder, "frame24")), FALSE);
#endif
	}

	if (!com.headless) {
		update_splash_progress(_("Initializing interface components..."), 0.90);
		/* GTK4: gtk_builder_connect_signals removed; the default GtkBuilderCScope
		 * auto-resolves <signal handler="..."> entries via GModule when widgets
		 * are constructed. */

		gchar *version_string = get_siril_version_string();
		siril_log_message(_("Welcome to %s - GUI\n"), version_string);
		g_free(version_string);
		language_report_negotiation();	// now that the GUI log can show it

		log_num_procs();
		siril_log_message(_("Supported file types: %s\n"), supported_files);
		initialize_all_GUI(supported_files);

		/* Warm GIO's volume monitor off the critical path.  The first
		 * g_volume_monitor_get() spins up the native backend (D-Bus to
		 * gvfs/udisks on Linux) and was the main reason the first Open
		 * dialog was slow to appear.  A low-priority main-loop idle folds
		 * that cost into idle launch time; it has to be the main thread
		 * (GVolumeMonitor is not thread-default-context aware), not a
		 * worker thread. */
		g_idle_add_full(G_PRIORITY_LOW, siril_file_browser_prewarm, NULL, NULL);

		/* Show "Ready!" message then close splash and show window after 200ms */
		update_splash_progress(_("Ready!"), 1.0);
		g_timeout_add(200, close_splash_and_show_window_cb, NULL);
	}

	/* last initialization because now, GUI is built and logs can be displayed */
	initialize_profiles_and_transforms(); // color management
	/* Headless runs start it lazily, from the first `pyscript`. */
	if (!com.headless)
		initialize_python_venv_in_thread();

	g_free(supported_files);
}

/* Actually open the file the OS handed us (a sequence or a single image).
 * Split out of siril_app_open so it can be deferred to after the window is
 * shown — see pending_open_path. */
static void do_open_file(gchar *path) {
	if (!path)
		return;
	const char *ext = get_filename_ext(path);
	if (ext && !g_ascii_strncasecmp(ext, "seq", 4)) {
		gchar *sequence_dir = g_path_get_dirname(path);
		if (!siril_change_dir(sequence_dir, NULL)) {
			if (check_seq()) {
				siril_log_message(_("No sequence `%s' found.\n"), path);
			} else {
				set_seq(path);
				if (!com.script) {
					gui_iface.populate_seq_combo(path);
					gui_iface.set_gui_cwd();
				}
			}
			g_free(sequence_dir);
		}
	} else {
		image_type type = get_type_from_filename(path);
		if (!main_option_directory && type != TYPEAVI && type != TYPESER
				&& type != TYPEUNDEF) {
			gchar *image_dir = g_path_get_dirname(path);
			siril_change_dir(image_dir, NULL);
			g_free(image_dir);
		}
		if (!com.script)
			gui_function(set_GUI_CWD, NULL);
		open_single_image(path);
	}
}

/* Idle scheduled from close_splash_and_show_window_cb once the window is
 * visible.  Opens the file stashed by siril_app_open. */
static gboolean process_pending_open_idle(gpointer user_data) {
	gchar *path = g_steal_pointer(&pending_open_path);
	do_open_file(path);
	g_free(path);
	return G_SOURCE_REMOVE;
}

static void siril_app_open(GApplication *application, GFile **files, gint n_files, const gchar *hint) {
	/* NB: gui_iface.redraw_image is always non-NULL — it defaults to a no-op
	 * stub (gui_iface_stubs.c) and is only swapped for the real GUI impl by
	 * siril_register_gui_iface(), which runs inside siril_app_activate().  So
	 * "activated" (has activate run yet?) is the meaningful signal here, not
	 * the pointer. */
	/* Hybrid (see siril_app_startup): this entry line can fire before
	 * activate has registered the real GUI logger (activated=0), so keep an
	 * stderr copy.  This is the line that proves the open/activate ordering
	 * on macOS. */
	/* Always activate first — on macOS, GApplication emits startup→open without
	 * activate when files are passed as arguments.  siril_app_activate() is
	 * guarded by siril_app_activated so a double call is a no-op. */
	g_application_activate(application);

	if (n_files > 0) {
		gchar *path = g_file_get_path(files[0]);
		/* In GUI mode, defer the open until the window is shown
		 * (close_splash_and_show_window_cb picks up pending_open_path).
		 * Opening inline here would render into a not-yet-mapped surface on
		 * macOS, where "open" fires re-entrantly during startup, giving a
		 * blank window.  In headless/script mode there is no window to wait
		 * for, so open immediately. */
		if (com.headless) {
			do_open_file(path);
			g_free(path);
		} else {
			g_free(pending_open_path);
			pending_open_path = path;  /* ownership transferred */
			/* If the window was already shown (activate ran and its splash
			 * timer fired before this "open" arrived), schedule the open
			 * now — close_splash_and_show_window_cb won't run again. */
			if (main_window_shown)
				g_idle_add(process_pending_open_idle, NULL);
		}
	}
}

#if defined(ENABLE_RELOCATABLE_RESOURCES) && defined(OS_OSX)
static void siril_macos_setenv(const char *progname) {
	/* helper to set environment variables for Siril to be relocatable.
	 * Due to the latest changes in Catalina it is not recommended
	 * to set it in the shell wrapper anymore.
	 */
	gchar resolved_path[PATH_MAX];

	if (realpath(progname, resolved_path)) {
		gchar tmp[PATH_MAX];
		gchar *exe_dir;           /* executable directory */
		gchar res_dir[PATH_MAX];  /* resources directory  */
		gchar fra_dir[PATH_MAX];  /* frameworks directory */

		exe_dir = g_path_get_dirname(resolved_path);

		/* check if running inside an application bundle and
		 * set set res_dir and fra_dir accordingly
		 */
		g_snprintf(tmp, sizeof(tmp), "%s/../Resources", exe_dir);
 	  struct stat sb;
		if (realpath(tmp, res_dir) && !stat(res_dir, &sb) && S_ISDIR(sb.st_mode)) {
			g_print("Siril is started as macOS application\n");
			g_snprintf(tmp, sizeof(tmp), "%s/../Frameworks", exe_dir);
			realpath(tmp, fra_dir);
		}
		else {
			g_free(exe_dir);
			return;
		}

		g_mutex_lock(&com.env_mutex);
		/* store canonical path to resources directory in environment variable. */
		g_setenv("SIRIL_RELOCATED_RES_DIR", res_dir, TRUE);

		/* prepend PATH with our exe_dir (Foo.app/Contents/MacOS) */
		gchar *path = g_try_malloc(PATH_MAX);
		if (path == NULL) {
			g_warning("Failed to allocate memory");
			exit(EXIT_FAILURE);
		}
		if (g_getenv("PATH"))
			g_snprintf(path, PATH_MAX, "%s:%s", exe_dir, g_getenv("PATH"));
		else
			g_snprintf(path, PATH_MAX, "%s", exe_dir);
		g_setenv("PATH", path, TRUE);
		g_free(path);
		g_free(exe_dir);

		/* set XDG base directory specification variables */
		g_snprintf(tmp, sizeof(tmp), "%s/share", res_dir);
		g_setenv("XDG_DATA_DIRS", tmp, TRUE);
		if (g_getenv("HOME") != NULL) {
			g_snprintf (tmp, sizeof(tmp), "%s/Library/Caches/org.siril.Siril", g_getenv("HOME"));
			g_setenv ("XDG_CACHE_HOME", tmp, TRUE);
			g_snprintf(tmp, sizeof(tmp), "%s/Library/Application Support/org.siril.Siril", g_getenv("HOME"));
			g_setenv("XDG_CONFIG_HOME", tmp, TRUE);
			g_setenv("XDG_DATA_HOME", tmp, TRUE);
		}

		/* set GTK related environment variables */
		g_snprintf(tmp, sizeof(tmp), "%s", fra_dir);
		g_setenv("GTK_EXE_PREFIX", tmp, TRUE);
		g_snprintf(tmp, sizeof(tmp), "%s", res_dir);
		g_setenv("GTK_DATA_PREFIX", tmp, TRUE);
		g_snprintf(tmp, sizeof(tmp), "%s/etc/loaders.cache", res_dir);
		g_setenv("GDK_PIXBUF_MODULE_FILE", tmp, TRUE);
		g_snprintf(tmp, sizeof(tmp), "%s/etc/immodules.cache", res_dir);
		g_setenv("GTK_IM_MODULE_FILE", tmp, TRUE);

		/* GObject introspection */
		g_snprintf(tmp, sizeof(tmp), "%s/lib/girepository-1.0", res_dir);
		g_setenv("GI_TYPELIB_PATH", tmp, TRUE);

		/* set fontconfig related variables */
		g_snprintf(tmp, sizeof(tmp), "%s/etc/fonts", res_dir);
		g_setenv("FONTCONFIG_PATH", tmp, TRUE);

		/* set SSL related variables */
		g_snprintf(tmp, sizeof(tmp), "%s/lib/python3.12/site-packages/certifi/cacert.pem", res_dir);
		g_setenv("CURL_CA_BUNDLE", tmp, TRUE);
		g_setenv("SSL_CERT_FILE", tmp, TRUE);

		/* set PYTHONPAH to our bundled packages */
		g_snprintf(tmp, sizeof(tmp), "%s/lib/python3.12/site-packages", res_dir);
		g_setenv("PYTHONPATH", tmp, TRUE);
		g_mutex_unlock(&com.env_mutex);

		/* astropy does not create its director itself */
		g_snprintf(tmp, sizeof(tmp), "%s/astropy", g_getenv("XDG_CONFIG_HOME"));
		siril_mkdir_with_parents(tmp, S_IRWXU|S_IRGRP|S_IXGRP|S_IROTH|S_IXOTH); // perm 755
	}
}
#endif


/* GTK4 emits a sustained storm of internal GtkDropTarget(Async)
 * assertion warnings ("self->drop == crossing->drop") during external
 * file-drags.  On X11 this comes from the upstream X11-backend DnD bug
 * that breaks our own drop target after a window state change (see
 * dnd-investigation.md).  On Wayland it comes from GTK's own internal
 * GtkDropTargetAsync controllers attached to stock widgets
 * (GtkListView etc.) that the drag passes over en route to our target
 * — the drop on our target still succeeds.  Either way the warnings
 * are harmless noise; suppressed at the log-writer level so other
 * criticals still surface normally. */
static GLogWriterOutput siril_log_writer_filter(GLogLevelFlags log_level,
                                                const GLogField *fields,
                                                gsize n_fields,
                                                gpointer user_data) {
	(void)user_data;
	for (gsize i = 0; i < n_fields; i++) {
		if (g_strcmp0(fields[i].key, "MESSAGE") != 0) continue;
		const char *msg = fields[i].value;
		if (msg && (strstr(msg, "gtk_drop_target_handle_crossing") ||
		            strstr(msg, "gtk_drop_target_handle_event") ||
		            strstr(msg, "gtk_drop_target_async_handle_crossing") ||
		            strstr(msg, "gtk_drop_target_async_handle_event")))
			return G_LOG_WRITER_HANDLED;
		break;
	}
	return g_log_writer_default(log_level, fields, n_fields, NULL);
}

int main(int argc, char *argv[]) {
	GtkApplication *app;
	const gchar *dir;
	gint status;
	gfit = calloc(1, sizeof(fits));
	g_log_set_writer_func(siril_log_writer_filter, NULL, NULL);

#if defined(ENABLE_RELOCATABLE_RESOURCES) && defined(OS_OSX)
	// Remove macOS session identifier from command line arguments.
	// Code adopted from GIMP's app/main.c

	int new_argc = 0;
	for (int i = 0; i < argc; i++) {
		// Rewrite argv[] without "-psn_..." argument.
		if (!g_str_has_prefix(argv[i], "-psn_")) {
			argv[new_argc] = argv[i];
			new_argc++;
		}
	}
	if (argc > new_argc) {
		argv[new_argc] = NULL; // glib expects null-terminated array
		argc = new_argc;
	}

	siril_macos_setenv(argv[0]);
#elif _WIN32
	// suppression of annoying error boxes, hack from RawTherapee
	SetErrorMode(SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX | SEM_NOOPENFILEERRORBOX);
	// avoid Python interfering with Siril's embedded Python
	g_unsetenv("PYTHONPATH");
	g_unsetenv("PYTHONHOME");
#endif

#ifdef _WIN32
	// Turn off buffering for output to console on MSYS terminal on Windows
	setvbuf(stdout, NULL, _IONBF, 0);
	setvbuf(stderr, NULL, _IONBF, 0);
#endif

	initialize_siril_directories();

	dir = siril_get_locale_dir();
	setlocale(LC_ALL, "");
	bindtextdomain(PACKAGE, dir);
	bind_textdomain_codeset(PACKAGE, "UTF-8");
	textdomain(PACKAGE);

#if GLIB_CHECK_VERSION(2,74,0)
	app = gtk_application_new("org.siril.Siril", G_APPLICATION_DEFAULT_FLAGS | G_APPLICATION_HANDLES_OPEN | G_APPLICATION_NON_UNIQUE);
#else
	app = gtk_application_new("org.siril.Siril", G_APPLICATION_FLAGS_NONE | G_APPLICATION_HANDLES_OPEN | G_APPLICATION_NON_UNIQUE);
#endif

	g_signal_connect(app, "startup", G_CALLBACK(siril_app_startup), NULL);
	g_signal_connect(app, "activate", G_CALLBACK(siril_app_activate), NULL);
	g_signal_connect(app, "open", G_CALLBACK(siril_app_open), NULL);

	g_application_set_option_context_summary(G_APPLICATION(app), _("Siril - A free astronomical image processing software."));
	g_application_add_main_option_entries(G_APPLICATION(app), main_option);

	GValue value = G_VALUE_INIT;
	g_value_init(&value, G_TYPE_BOOLEAN);
	g_value_set_boolean(&value, TRUE);
	g_object_set_property(G_OBJECT(app), "register-session", &value);
	g_value_unset(&value);

	status = g_application_run(G_APPLICATION(app), argc, argv);
	if (status) {
		gchar *help_msg;

		help_msg = g_strdup_printf(_("Run “%s --help” to see a full "
					"list of available command line "
					"options."), argv[0]);
		g_printerr("%s\n", help_msg);
		g_free(help_msg);
	}

	// Shut down the processing thread
	processing_system_shutdown();

#ifdef HAVE_LIBGIT2
	git_libgit2_shutdown();
#endif
	pipe_stop();		// close the pipes and their threads
	g_object_unref(app);
	return status;
}
