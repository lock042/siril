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

#include <string.h>

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_update.h" // for the version_number struct
#include "io/script_info.h"

/* Checks a line of a Siril script for the requires command, whose arguments are
 * the minimum version of Siril and optionally the version from which the script is
 * obsolete, as in process_requires().
 * Returns TRUE if the line is a requires command, and sets compatible */
static gboolean parse_requires_line(const gchar *line, version_number current_version, gboolean *compatible) {
	// Ignore comments, and the carriage return of files with Windows line endings
	gchar *command = g_strndup(line, strcspn(line, "#\r"));
	gchar **tokens = g_strsplit_set(command, " \t", -1);
	const gchar *args[3] = { NULL };
	int nb = 0;
	for (int i = 0; tokens[i] && nb < 3; i++) {
		if (*tokens[i])
			args[nb++] = tokens[i];
	}

	gboolean found = nb > 0 && !g_ascii_strcasecmp(args[0], "requires");
	if (found) {
		*compatible = nb > 1 &&
			compare_version(current_version, get_version_number_from_string(args[1])) >= 0 &&
			(nb < 3 || compare_version(current_version, get_version_number_from_string(args[2])) < 0);
	}
	g_strfreev(tokens);
	g_free(command);
	return found;
}

static version_number parse_version_string(const gchar *version_str) {
	version_number version = { 0 };
	gchar **parts = g_strsplit(version_str, ".", 4);
	guint nb = g_strv_length(parts);
	if (nb > 0) version.major_version = atoi(parts[0]);
	if (nb > 1) version.minor_version = atoi(parts[1]);
	if (nb > 2) version.micro_version = atoi(parts[2]);
	if (nb > 3) version.patched_version = atoi(parts[3]);
	g_strfreev(parts);
	return version;
}

/* Checks the version of the sirilpy module against the argument of
 * check_module_version(), such as ">=1.0,<2.0", which can be empty. All the conditions
 * must be met; those that are not understood are ignored */
static gboolean check_module_version_constraint(const gchar *version_spec) {
	static const gchar *operators[] = { "==", "!=", ">=", "<=", ">", "<" };	// longest first
	gboolean result = TRUE;
	gchar **constraints = g_strsplit(version_spec ? version_spec : "", ",", -1);
	for (int i = 0; constraints[i] && result; i++) {
		const gchar *constraint = g_strstrip(constraints[i]);
		for (guint op = 0; op < G_N_ELEMENTS(operators); op++) {
			if (!g_str_has_prefix(constraint, operators[op]))
				continue;
			int cmp = compare_version(com.python_version,
					parse_version_string(constraint + strlen(operators[op])));
			switch (op) {
				case 0: result = cmp == 0; break;
				case 1: result = cmp != 0; break;
				case 2: result = cmp >= 0; break;
				case 3: result = cmp <= 0; break;
				case 4: result = cmp > 0; break;
				case 5: result = cmp < 0; break;
			}
			break;
		}
	}
	g_strfreev(constraints);
	return result;
}

/* Python scripts that can run at startup say it in their first comments */
#define STARTUP_TAG "STARTUP_CAPABLE"

static gboolean inspect_ssf(gchar **lines, script_info *info) {
	version_number current_version = get_current_version_number();
	for (int i = 0; lines[i]; i++) {
		if (parse_requires_line(lines[i], current_version, &info->compatible)) {
			if (!info->compatible)
				info->requirement = g_strstrip(g_strndup(lines[i], strcspn(lines[i], "#\r")));
			return TRUE;
		}
	}
	// the command is mandatory
	info->compatible = FALSE;
	info->requirement = g_strdup(_("no requires command"));
	return TRUE;
}

static gboolean inspect_python(gchar **lines, script_info *info) {
	for (int i = 0; lines[i] && lines[i][0] == '#'; i++) {
		if (strstr(lines[i], STARTUP_TAG)) {
			info->startup_capable = TRUE;
			break;
		}
	}

	version_number unknown = { 0 };
	if (compare_version(com.python_version, unknown) <= 0)
		return TRUE;	// the version of the module is not known yet
	GRegex *regex = g_regex_new("check_module_version\\(\"([^\"]+)?\"\\)", 0, 0, NULL);
	for (int i = 0; lines[i]; i++) {
		GMatchInfo *match_info = NULL;
		gboolean found = g_regex_match(regex, lines[i], 0, &match_info);
		if (found) {
			gchar *spec = g_match_info_fetch(match_info, 1);
			info->compatible = check_module_version_constraint(spec);
			if (!info->compatible)
				info->requirement = g_strdup_printf("sirilpy %s", spec);
			g_free(spec);
		}
		g_match_info_free(match_info);
		if (found)
			break;
	}
	g_regex_unref(regex);
	return TRUE;
}

/* Reads what a script says about itself. Returns FALSE if it cannot be read, or is not
 * a script */
gboolean script_info_read(const gchar *path, script_info *info) {
	memset(info, 0, sizeof *info);
	info->python = g_str_has_suffix(path, "." PYSCRIPT_EXT);
	if (!info->python && !g_str_has_suffix(path, "." SCRIPT_EXT))
		return FALSE;

	gchar *content = NULL;
	if (!g_file_get_contents(path, &content, NULL, NULL))
		return FALSE;
	info->compatible = TRUE;
	gchar **lines = g_strsplit(content, "\n", -1);
	gboolean retval = info->python ? inspect_python(lines, info) : inspect_ssf(lines, info);
	g_strfreev(lines);
	g_free(content);
	return retval;
}

void script_info_clear(script_info *info) {
	g_clear_pointer(&info->requirement, g_free);
}
