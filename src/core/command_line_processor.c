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
#include <stdio.h>
#include <stdlib.h>

#include "algos/statistics.h"
#include "core/gui_iface.h"
#include "core/initfile.h"
#include "core/OS_utils.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
/* gui_calls.h removed: no direct calls remain */
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/command_list.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/processing.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/ser.h"
#include "io/single_image.h"
#include "livestacking/livestacking.h"

const char *cmd_err_to_str(cmd_errors err) {
	switch (err) {
		case CMD_NOT_FOUND:
			return _("unknown command name");
		case CMD_NO_WAIT:
			return _("non-blocking command, no error");
		case CMD_NO_CWD:
			return _("current working directory is invalid");
		case CMD_NOT_SCRIPTABLE:
			return _("command cannot be used in a script");
		case CMD_WRONG_N_ARG:
			return _("invalid number of arguments");
		case CMD_ARG_ERROR:
			return _("invalid arguments");
		case CMD_SELECTION_ERROR:
			return _("invalid image area selection");
		case CMD_OK:
			return _("command succeeded");
		default:
		case CMD_GENERIC_ERROR:
			return _("generic error");
		case CMD_IMAGE_NOT_FOUND:
			return _("input image not found");
		case CMD_SEQUENCE_NOT_FOUND:
			return _("invalid input sequence");
		case CMD_INVALID_IMAGE:
			return _("invalid input image");
		case CMD_LOAD_IMAGE_FIRST:
			return _("load an image or sequence first");
		case CMD_ONLY_SINGLE_IMAGE:
			return _("command is only for a loaded single image");
		case CMD_ONLY_FLIS_IMAGE:
			return _("command requires a FLIS layered image to be loaded");
		case CMD_NOT_FOR_SINGLE:
			return _("command is only for a sequence");
		case CMD_NOT_FOR_MONO:
			/* A layered image can look like a colour image on screen while
			 * the layer the command would act on is one of its mono
			 * channels; the bare refusal reads as a contradiction then. */
			if (is_current_image_flis() && flis_layer_count() > 1)
				return _("command is not for monochrome images: the active layer of "
				         "this layered image is monochrome, so select a colour layer first");
			return _("command is not for monochrome images");
		case CMD_NOT_FOR_RGB:
			return _("command is not for color images");
		case CMD_FOR_CFA_IMAGE:
			return _("command is only for OSC CFA images");
		case CMD_FILE_NOT_FOUND:
			return _("file not found");
		case CMD_FOR_PLATE_SOLVED:
			return _("command is only for plate solved images");
		case CMD_NEED_INIT_FIRST:
			return _("command requires a preliminary step");
		case CMD_ALLOC_ERROR:
			return _("memory allocation error");
		case CMD_THREAD_RUNNING:
			return _("a processing is already running");
        case CMD_DIR_NOT_FOUND:
			return _("directory not found");
	}
}

void parse_line(char *myline, int len, int *nb) {
	int i = 0, wordnb = 0;
	char string_starter = '\0';	// quotes don't split words on spaces
	gboolean inside_word;		// the quotes are around a part of the word only
	word[0] = NULL;

	do {
		while (i < len && isblank(myline[i]))
			i++;
		inside_word = FALSE;
		if (myline[i] == '"' || myline[i] == '\'')
			string_starter = myline[i++];
		if (myline[i] == '\0' || myline[i] == '\n' || myline[i] == '\r')
			break;
		word[wordnb++] = myline + i;	// the beginning of the word
		word[wordnb] = NULL;		// put next word to NULL
		if (string_starter != '\0' && myline[i] == string_starter) {
			string_starter = '\0';	// "", an empty word
			myline[i++] = '\0';
			continue;
		}
		do {
			i++;
			if (string_starter != '\0' && myline[i] == string_starter) {
				string_starter = '\0';
				if (!inside_word)
					break;
				inside_word = FALSE;
			}
			/* Support -opt="value with spaces": a quote immediately
			 * following '=' inside a word opens string mode, so the
			 * quoted value (spaces included) stays in one word.  Both
			 * quotes remain in the word, which ends at the next blank:
			 * unquote_option_values() removes them. */
			else if (string_starter == '\0'
					&& (myline[i] == '"' || myline[i] == '\'')
					&& myline[i - 1] == '=') {
				string_starter = myline[i];
				inside_word = TRUE;
			}
		} while (i < len && (!isblank(myline[i]) || string_starter != '\0')
				&& myline[i] != '\r' && myline[i] != '\n');
		if (myline[i] == '\0')	// the end of the word and line (i == len)
			break;
		myline[i++] = '\0';		// the end of the word
	} while (wordnb < MAX_COMMAND_WORDS - 1);
	*nb = wordnb;
}

void remove_trailing_cr(char *str) {
	if (str == NULL || str[0] == '\0')
		return;
	int length = strlen(str);
	if (str[length - 1] == '\r')
		str[length - 1] = '\0';
}

/* -opt="value" is the same as -opt=value.  parse_line() keeps the quotes that are
 * inside of a word; the commands expect the value without them. */
static void unquote_option_values(int nb) {
	const gboolean is_set = !g_ascii_strcasecmp(word[0], "set");
	for (int i = 1; i < nb && word[i]; i++) {
		if (word[i][0] != '-' && !is_set)
			continue;
		for (char *c = strchr(word[i], '='); c && *c; c++) {
			char *end;
			if (*c != '=' || (c[1] != '"' && c[1] != '\'') || !(end = strchr(c + 2, c[1])))
				continue;
			memmove(end, end + 1, strlen(end));
			memmove(c + 1, c + 2, strlen(c + 1));
			c = end - 2;	/* the last character of the value, or the = */
		}
	}
}

static gboolean flis_command_changes_document(const char *name) {
	static const char *reading[] = { "flis_group_info", "flis_group_list", "flis_history",
		"flis_info", "flis_layer_info", "flis_layer_list" };
	if (!g_str_has_prefix(name, "flis_"))
		return FALSE;
	for (int i = 0; i < G_N_ELEMENTS(reading); i++)
		if (!strcmp(name, reading[i]))
			return FALSE;
	return TRUE;
}

/* Commands that add or remove layers or select another one */
static gboolean command_changes_active_layer(const char *name, int wordnb) {
	static const char *names[] = { "flis_addlayer", "flis_duplicate", "flis_flatten",
		"flis_mergedown", "flis_mergegroup", "flis_removelayer" };
	for (int i = 0; i < G_N_ELEMENTS(names); i++)
		if (!strcmp(name, names[i]))
			return TRUE;
	return !strcmp(name, "flis_active_layer") && wordnb > 1;
}

/* Commands that replace the image, or change it without a job */
static gboolean command_changes_image_itself(const char *name) {
	static const char *names[] = { "close", "load", "load_seq", "new", "setref", "update_key" };
	for (int i = 0; i < G_N_ELEMENTS(names); i++)
		if (!strcmp(name, names[i]))
			return TRUE;
	return flis_command_changes_document(name);
}

/* Commands that read the image to write it to a file, or change something of it
 * without one of the generic workers, which do this themselves. */
static gboolean command_needs_image_without_preview(const char *name) {
	static const char *names[] = { "addwcs", "platesolve", "rgbalign" };
	if (g_str_has_prefix(name, "save") || flis_command_changes_document(name))
		return TRUE;
	for (int i = 0; i < G_N_ELEMENTS(names); i++)
		if (!strcmp(name, names[i]))
			return TRUE;
	return FALSE;
}

static int execute_command_on_image(int i, int wordnb);

int execute_command(int wordnb) {
	// search for the command in the list
	if (word[0] == NULL) return 1;
	int i = G_N_ELEMENTS(commands);
	while (g_ascii_strcasecmp(commands[--i].name, word[0])) {
		if (i == 0) {
			siril_log_message(_("Unknown command: '%s' or not implemented yet\n"), word[0]);
			return CMD_NOT_FOUND;
		}
	}

	// verify argument count
	if (wordnb - 1 < commands[i].nbarg) {
		siril_log_message(_("Usage: %s\n"), commands[i].usage);
		return CMD_WRONG_N_ARG;
	}

	// verify if command is scriptable
	if (com.script) {
		if (!commands[i].scriptable) {
			siril_log_warning(_("This command cannot be used in a script: %s\n"), commands[i].name);
			return CMD_NOT_SCRIPTABLE;
		}
	}

	/* before anything is read from the image: the script that has claimed the
	 * thread can still change it, or select another layer */
	const gboolean needs_image = command_changes_image_itself(commands[i].name) ||
		(commands[i].prerequires & (REQ_CMD_SINGLE_IMAGE | REQ_CMD_SEQUENCE | REQ_CMD_NO_THREAD));
	int retval = CMD_GENERIC_ERROR;
	if (!needs_image || processing_image_command_begin())
		retval = execute_command_on_image(i, wordnb);
	processing_image_command_end();
	return retval;
}

/* @i: its number in the list */
static int execute_command_on_image(int i, int wordnb) {
	/* verify prerequires */
	/* we check that (REQ_CMD_SINGLE_IMAGE | REQ_CMD_SEQUENCE) is inside the bitmask */
	if ((commands[i].prerequires & (REQ_CMD_SINGLE_IMAGE | REQ_CMD_SEQUENCE)) == (REQ_CMD_SINGLE_IMAGE | REQ_CMD_SEQUENCE)) {
		if (!single_image_is_loaded() && !sequence_is_loaded()) {
			return CMD_LOAD_IMAGE_FIRST;
		}
	} else if ((commands[i].prerequires & REQ_CMD_SINGLE_IMAGE) == REQ_CMD_SINGLE_IMAGE) {
		if (!single_image_is_loaded()) {
			return CMD_ONLY_SINGLE_IMAGE;
		}
	} else if ((commands[i].prerequires & REQ_CMD_SEQUENCE) == REQ_CMD_SEQUENCE) {
		if (!sequence_is_loaded()) {
			return CMD_NOT_FOR_SINGLE;
		}
	}

	/* REQ_CMD_FLIS_IMAGE: the command needs a FLIS file loaded.  Implies
	 * REQ_CMD_SINGLE_IMAGE — we additionally require that single is FLIS. */
	if ((commands[i].prerequires & REQ_CMD_FLIS_IMAGE) == REQ_CMD_FLIS_IMAGE) {
		if (!single_image_is_loaded()) {
			return CMD_ONLY_SINGLE_IMAGE;
		}
		if (!is_current_image_flis()) {
			return CMD_ONLY_FLIS_IMAGE;
		}
	}

	if ((commands[i].prerequires & REQ_CMD_FOR_CFA) == REQ_CMD_FOR_CFA) {
		if (isrgb(gfit)) {
			return CMD_FOR_CFA_IMAGE;
		}
	} else if ((commands[i].prerequires & REQ_CMD_FOR_MONO) != 0) {
		if (isrgb(gfit)) {
			return CMD_NOT_FOR_RGB;
		}
	} else if ((commands[i].prerequires & REQ_CMD_FOR_RGB) != 0) {
		if (!isrgb(gfit)) {
			return CMD_NOT_FOR_MONO;
		}
	}

	/* the other commands are refused when they submit their job */
	if (command_changes_image_itself(commands[i].name) && processing_script_refuses(commands[i].name))
		return CMD_GENERIC_ERROR;

	/* a script that runs again for the history has the pixels of a step in the
	 * place of the image: only they may change (flis_active_layer checks itself) */
	if (command_changes_image_itself(commands[i].name) && processing_is_reserved_for_replay() &&
			strcmp(commands[i].name, "update_key") && strcmp(commands[i].name, "flis_active_layer")) {
		siril_log_error(_("%s cannot be used while the edit history is being recomputed\n"), commands[i].name);
		return CMD_GENERIC_ERROR;
	}

	/* Before anything waits for the image.  The others that change the active
	 * layer are operations, which are refused if one runs already. */
	if (command_changes_active_layer(commands[i].name, wordnb) && !processing_is_reserved_for_replay()) {
		const char *refused = gui_iface.is_dialog_open() || !strcmp(commands[i].name, "flis_active_layer")
				? flis_layer_change_refused() : NULL;
		if (refused) {
			siril_log_error("%s: %s\n", commands[i].name, refused);
			return CMD_GENERIC_ERROR;
		}
	}

	/* the generic workers refuse for the other commands */
	if (flis_command_changes_document(commands[i].name) && nde_amend_refuses_op(commands[i].name))
		return CMD_GENERIC_ERROR;

	if ((commands[i].prerequires & REQ_CMD_NO_THREAD) != 0) {
		if (processing_is_job_active()) {
			return CMD_THREAD_RUNNING;
		}
	}

	/* the GUI does this when the image changes; the selection is on the canvas,
	 * whichever layer is active */
	if (com.headless && (commands[i].prerequires & REQ_CMD_SINGLE_IMAGE) && single_image_is_loaded() &&
			com.selection.w > 0 && com.selection.h > 0 &&
			(com.selection.x + com.selection.w > (int)flis_canvas_rx() || com.selection.y + com.selection.h > (int)flis_canvas_ry())) {
		siril_log_warning(_("The selection is not in the current image, removing it\n"));
		gui_iface.delete_selection();
	}

	unquote_option_values(wordnb);

	// process the command
	siril_log_warning(_("Running command: %s\n"), word[0]);
	fprintf(stdout, "%lu: running command %s\n", time(NULL), word[0]);
	const gboolean takes_preview_out = command_needs_image_without_preview(commands[i].name);
	if (takes_preview_out) {
		gui_iface.preview_op_begin();
		/* what a script did until now is saved, or comes before this */
		nde_script_step_close();
	}
	/* pyscript only waits for the script, whose commands count themselves */
	const gboolean counts = strcmp(commands[i].name, "pyscript") != 0;
	if (counts)
		processing_command_begin();
	int retval = commands[i].process(wordnb);
	if (counts)
		processing_command_end();
	if (takes_preview_out)
		gui_iface.preview_op_end(!g_str_has_prefix(commands[i].name, "save"));
	if (retval & CMD_NOTIFY_GFIT_MODIFIED) {
		// we can't proceed until the generic_image_Worker is done
		const int job_retval = GPOINTER_TO_INT(waiting_for_thread());
		if (!com.python_script) {
			gfit_modified_update_gui();
		} else {
			invalidate_stats_from_fit(gfit);
			gui_iface.invalidate_histogram();
			gui_iface.execute_idle_sync(end_gfit_operation, NULL);
		}
		retval = retval & ~CMD_NOTIFY_GFIT_MODIFIED;
		/* the callers cannot get the result of the job any more */
		if (job_retval && retval == CMD_OK)
			retval = CMD_GENERIC_ERROR;
	}
	return (int) retval & ~CMD_NOTIFY_GFIT_MODIFIED;
}

/* update_log_icon, log_status_bar_idle_callback, display_command_on_status_bar,
 * clear_status_bar, end_script moved to gui/script_console.c */

int check_requires(gboolean *checked_requires, gboolean is_required) {
	int retval = CMD_OK;
	/* check for requires command */
	if (!g_ascii_strcasecmp(word[0], "requires")) {
		*checked_requires = TRUE;
	} else if (is_required && !*checked_requires) {
		siril_log_error(_("The \"requires\" command is missing at the top of the script file."
					" This command is needed to check script compatibility.\n"));
		retval = CMD_GENERIC_ERROR;
	}
	return retval;
}

int check_command_mode() {
	/* until we have a proper implementation of modes, we just forbid other
	 * commands to be run during live stacking */
	int retval = 0;
	if (livestacking_is_started()) {
		retval = g_ascii_strcasecmp(word[0], "livestack") &&
			g_ascii_strcasecmp(word[0], "stop_ls") &&
			g_ascii_strcasecmp(word[0], "exit");
		if (retval)
			siril_log_warning(_("This command cannot be run while live stacking is active, ignoring.\n"));

	}
	return retval;
}

gpointer execute_script(gpointer p) {
	GInputStream *input_stream = (GInputStream*) p;
	gboolean checked_requires = FALSE;
	gchar *buffer;
	int line = 0, retval = 0;
	int wordnb;
	int startmem, endmem;
	struct timeval t_start, t_end;

	com.script = TRUE;
	processing_set_script_kind(COMMAND_SCRIPT);
	com.stop_script = FALSE;
	com.script_thread_exited = FALSE;

	gettimeofday(&t_start, NULL);

	/* Now we want to save the cwd in order to come back after
	 * script execution
	 */
	gchar *saved_cwd = g_strdup(com.wd);
	startmem = get_available_memory() / BYTES_IN_A_MB;
	gsize length = 0;
	GDataInputStream *data_input = g_data_input_stream_new(input_stream);
	while ((buffer = g_data_input_stream_read_line_utf8(data_input, &length,
			NULL, NULL))) {
		++line;
		if (com.stop_script) {
			retval = 1;
			g_free (buffer);
			break;
		}
		/* Displays comments */
		if (buffer[0] == '#') {
			siril_log_status("%s\n", buffer);
			g_free (buffer);
			continue;
		}

		/* in Windows case, remove trailing CR */
		remove_trailing_cr(buffer);
		g_strstrip(buffer);

		if (buffer[0] == '\0') {
			g_free (buffer);
			continue;
		}

		gui_iface.console_set_status(buffer, line);
		parse_line(buffer, length, &wordnb);
		if (check_requires(&checked_requires, com.pref.script_check_requires)) {
			g_free (buffer);
			break;
		}
		if (check_command_mode()) {
			g_free (buffer);
			continue;
		};

		retval = execute_command(wordnb);
		remove_child_from_children((GPid) -2); // remove the processing thread child
		// reference (speculative - not always necessary, but simplest to
		// call it every time just in case the command ran in the thread.)
		if (retval && retval != CMD_NO_WAIT) {
			siril_log_error(_("Error in line %d ('%s'): %s.\n"), line, buffer, cmd_err_to_str(retval));
			siril_log_message(_("Exiting batch processing.\n"));
			g_free (buffer);
			break;
		}
		if (retval != CMD_NO_WAIT && waiting_for_thread()) {
			retval = 1;
			if (!com.stop_script) {
				siril_log_error(_("Error in line %d ('%s'): %s.\n"), line, buffer, cmd_err_to_str(CMD_GENERIC_ERROR));
				siril_log_message(_("Exiting batch processing.\n"));
			}
			g_free (buffer);
			break;	// abort script on command failure
		}
		endmem = get_available_memory() / BYTES_IN_A_MB;
		siril_log_debug("End of command %s, memory difference: %d MB\n", word[0], startmem - endmem);
		startmem = endmem;
		memset(word, 0, sizeof word);
		g_free (buffer);
	}
	g_object_unref(data_input);
	g_object_unref(input_stream);

	if (!com.headless) {
		com.script = FALSE;
		/* what follows is for the window, also if another script works */
		processing_set_script_kind(NOT_A_SCRIPT);
		notify_gfit_data_modified();
		gui_iface.end_script_gui();
	}

	/* Now we want to restore the saved cwd */
	siril_change_dir(saved_cwd, NULL);
	writeinitfile();
	if (!retval) {
		siril_log_message(_("Script execution finished successfully.\n"));
		gettimeofday(&t_end, NULL);
		show_time_msg(t_start, t_end, _("Total execution time"));
	} else {
		char *msg = siril_log_error(_("Script execution failed.\n"));
		msg[strlen(msg) - 1] = '\0';
		gui_iface.set_progress(PROGRESS_DONE, msg);
	}
	g_free(saved_cwd);

	if (com.script_thread) {
		siril_log_debug("Script thread exiting\n");
		com.script_thread_exited = TRUE;
	}
	/* If called from the GUI, re-enable widgets blocked during the script */
	gui_iface.script_widgets_async(TRUE);
	return GINT_TO_POINTER(retval);
}

/* show_command_help_popup, on_command_key_press_event moved to gui/script_console.c */

int processcommand(const char *line, gboolean wait_for_completion) {
	int wordnb = 0;
	GError *error = NULL;
	int ret = 0;

	if (line[0] == '\0' || line[0] == '\n')
		return CMD_NOT_FOUND;
	if (line[0] == '@') { // case of files
		if (processing_is_job_active() || (get_script_thread_run() && !com.script_thread_exited)) {
			PRINT_ANOTHER_THREAD_RUNNING;
			return CMD_THREAD_RUNNING;
		}
		if (get_script_thread_run())
			wait_for_script_thread();

		/* Switch to console tab */
		gui_iface.show_panel("output_logs", TRUE);

		char filename[256];
		g_strlcpy(filename, line + 1, 250);
		expand_home_in_filename(filename, 256);

		GFile *file = g_file_new_for_path(filename);
		GInputStream *input_stream = (GInputStream *)g_file_read(file, NULL, &error);

		if (input_stream == NULL) {
			if (error != NULL) {
				g_clear_error(&error);
				siril_log_message(_("File [%s] does not exist\n"), filename);
			}

			g_object_unref(file);
			return CMD_FILE_NOT_FOUND;
		}
		/* Run the script */
		siril_log_message(_("Starting script %s\n"), filename);
		com.script_thread = g_thread_new("script", execute_script, input_stream);
		g_object_unref(file);
	} else {
		/* Switch to console tab */
		gui_iface.show_panel("output_logs", TRUE);

		gchar *myline = strdup(line);
		int len = strlen(line);
		if (len > 0)
			g_print("input command:%s\n", myline);

		gui_iface.console_set_status(myline, 0);

		parse_line(myline, len, &wordnb);
		ret = execute_command(wordnb);

		if (ret) {
			siril_log_error(_("Command execution failed: %s.\n"), cmd_err_to_str(ret));
			if (!(com.script || com.python_script) && !com.headless &&
				(ret == CMD_WRONG_N_ARG || ret == CMD_ARG_ERROR)) {
				gui_iface.show_command_help();
			}
			gui_iface.console_clear_status();
			free(myline);
			return ret;
		}

		if (wait_for_completion && ret != CMD_NO_WAIT) {
			remove_child_from_children((GPid) -2);   /* tidy child list first    */
			gpointer job_retval = waiting_for_thread();
			if (GPOINTER_TO_INT(job_retval))
				ret = CMD_GENERIC_ERROR;
		}

		if (ret != CMD_NO_WAIT && !processing_is_job_active())
			gui_iface.console_clear_status();
		free(myline);
	}

	return ret;
}

// loads the sequence from com.wd
sequence *load_sequence(const char *name, char **get_filename) {
	gchar *file = NULL;
	gchar *altfile = NULL;
	if (name[0] == '.' && g_utf8_strlen(name, -1) == 1 && sequence_is_loaded())
		file = g_strdup(com.seq.seqname);
	else {
		file = g_strdup(name);
		if (!g_str_has_suffix(name, ".seq")) {
			str_append(&file, ".seq");
			if (!g_str_has_suffix(name, "_"))
				altfile = g_strdup_printf("%s_.seq", name);
		}
	}
	if (!is_readable_file(file) && (!altfile || !is_readable_file(altfile))) {
		if (check_seq()) {
			siril_log_error(_("No sequence `%s' found.\n"), name);
			g_free(file);
			g_free(altfile);
			return NULL;
		}
	}

	sequence *seq = NULL;
	if ((seq = readseqfile(file))) {
		if (get_filename) {
			*get_filename = file;
			file = NULL; // do not free
		}
	}
	else if (altfile && (seq = readseqfile(altfile))) {
		if (get_filename) {
			*get_filename = altfile;
			altfile = NULL; // do not free
		}
	}
	if (!seq)
		siril_log_error(_("Loading sequence `%s' failed.\n"), name);
	else {
		if (seq_check_basic_data(seq, FALSE) == -1) {
			free(seq);
			seq = NULL;
		}
		else if (seq->type == SEQ_SER)
			ser_display_info(seq->ser_file);
	}
	g_free(file);
	g_free(altfile);
	return seq;
}

/* callback functions */

/* COMPLETION_COLUMN, completion helpers, init_command, on_GtkCommandHelper moved to gui/script_console.c */

void log_several_lines(char *text) {
	char *line = text;
	do {
		char *eol = strchr(line, '\n');
		if (eol)
			*eol = '\0';
		siril_log_message("%s\n", line);
		if (!eol)
			break;
		line = eol+1;
	} while (line[0] != '\0');
}
