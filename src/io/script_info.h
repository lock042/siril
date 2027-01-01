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
#ifndef SRC_IO_SCRIPT_INFO_H_
#define SRC_IO_SCRIPT_INFO_H_

#include <glib.h>

typedef struct {
	gboolean python;
	gboolean compatible;		// with this version of Siril and of sirilpy
	gchar *requirement;		// what makes it incompatible, otherwise NULL
	gboolean startup_capable;	// can be run when Siril starts
} script_info;

gboolean script_info_read(const gchar *path, script_info *info);
void script_info_clear(script_info *info);

#endif
