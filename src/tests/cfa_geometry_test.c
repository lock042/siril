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

/* The CFA pattern in the header must still describe the pixels after an
 * operation that moves them. */

#include <criterion/criterion.h>
#include <stdio.h>
#include <string.h>

#include "core/siril.h"
#include "core/settings.h"
#include "algos/demosaicing.h"
#include "algos/geometry.h"
#include "io/image_format_fits.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

static const char *orders[] = { "TOP-DOWN", "BOTTOM-UP" };

static void init(void) {
	// the debug messages of thousands of operations hide the other tests in the logs of the CI
#ifdef _WIN32
	cr_assert_not_null(freopen("NUL", "w", stdout));
#else
	cr_assert_not_null(freopen("/dev/null", "w", stdout));
#endif
	com.pref.debayer.use_bayer_header = TRUE;
	com.pref.debayer.orientation = ROW_ORDER_HEADER_TOPDOWN;
	com.max_thread = 1;
}

/* each pixel has the index of its filter as value */
static fits *cfa_image(int rx, int ry, int pattern, const char *order, gboolean checked) {
	fits *fit = NULL;
	cr_assert(!new_fit_image(&fit, rx, ry, 1, DATA_USHORT));
	snprintf(fit->keywords.bayer_pattern, FLEN_VALUE, "%s", filter_pattern[pattern]);
	snprintf(fit->keywords.row_order, FLEN_VALUE, "%s", order);
	fit->keywords.bayer_xoffset = fit->keywords.bayer_yoffset = DEFAULT_INT_VALUE;
	fit->debayer_checked = checked;
	fit->top_down = checked;
	BYTE cfa[36];
	int size;
	cr_assert(!get_compiled_pattern(fit, cfa, &size, FALSE));
	for (int y = 0; y < ry; y++)
		for (int x = 0; x < rx; x++)
			fit->data[y * rx + x] = FC_array(y, x, cfa, size);
	return fit;
}

static void check(fits *fit, const char *op, int pattern, const char *order) {
	BYTE cfa[36];
	int size;
	cr_assert(!get_compiled_pattern(fit, cfa, &size, FALSE), "%s %s %s: no pattern",
			op, filter_pattern[pattern], order);
	for (int y = 0; y < fit->ry; y++)
		for (int x = 0; x < fit->rx; x++)
			cr_assert(fit->data[y * fit->rx + x] == FC_array(y, x, cfa, size),
					"%s %s %s %ux%u: wrong filter at %d, %d", op,
					filter_pattern[pattern], order, fit->rx, fit->ry, x, y);
}

static void run_all(int pattern, gboolean checked) {
	const char *names[] = { "mirrorx", "mirrory", "rotate 90", "rotate 180", "rotate -90", "crop", "crop + mirrory" };
	for (int o = 0; o < (checked ? 1 : 2); o++) {
		for (int rx = 24; rx < 30; rx++) {
			for (int ry = 24; ry < 30; ry++) {
				for (int op = 0; op < G_N_ELEMENTS(names); op++) {
					fits *fit = cfa_image(rx, ry, pattern, orders[o], checked);
					rectangle area = { 7, 5, 13, 14 };
					switch (op) {
						case 0: mirrorx(fit, FALSE); break;
						case 1: mirrory(fit, FALSE); break;
						case 2: cr_assert(!verbose_rotate_fast(fit, 90)); break;
						case 3: cr_assert(!verbose_rotate_fast(fit, 180)); break;
						case 4: cr_assert(!verbose_rotate_fast(fit, -90)); break;
						case 5: cr_assert(!crop(fit, &area)); break;
						case 6: cr_assert(!crop(fit, &area)); mirrory(fit, FALSE); break;
					}
					check(fit, names[op], pattern, orders[o]);
					clearfits(fit);
					free(fit);
				}
			}
		}
	}
}

TestSuite(cfa_geometry, .init = init);
Test(cfa_geometry, bayer) {
	for (int p = BAYER_FILTER_MIN; p <= BAYER_FILTER_MAX; p++)
		run_all(p, FALSE);
}
Test(cfa_geometry, bayer_from_ser) {
	for (int p = BAYER_FILTER_MIN; p <= BAYER_FILTER_MAX; p++)
		run_all(p, TRUE);
}
Test(cfa_geometry, xtrans) {
	for (int p = XTRANS_FILTER_1; p <= XTRANS_FILTER_4; p++)
		run_all(p, FALSE);
}
