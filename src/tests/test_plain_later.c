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
 * test_plain_later — written after the fixes of batch 15, by who made them:
 * cases that the tests written before do not have.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "core/pixel_hash.h"
#include "io/conversion.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(TRUE);
	com.headless = TRUE;
	g_free(initialize_converters());
	initialize_profiles_and_transforms();
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
}
TestSuite(plain_later, .init = setup, .fini = session_end, .timeout = 60);

/* The hash of a file is the one of its bytes, whatever the size of the parts read */
Test(plain_later, hash_of_a_file) {
	const gsize sizes[] = { 0, 1, 31, 32, 33, 65536, 1048576, 1048577, 3000001 };
	for (int i = 0; i < G_N_ELEMENTS(sizes); i++) {
		guchar *raw = g_malloc(sizes[i] + 1);
		for (gsize k = 0; k < sizes[i]; k++)
			raw[k] = (guchar)(k * 131 + (k >> 9));
		cr_assert(g_file_set_contents("h.bin", (gchar *)raw, sizes[i], NULL));
		guint64 h = 0;
		cr_expect(siril_xxh64_file("h.bin", &h), "%zu bytes: not read", sizes[i]);
		cr_expect_eq(h, siril_xxh64(raw, sizes[i], 1), "%zu bytes: another value", sizes[i]);
		g_free(raw);
	}
}

/* The parts of the history can come in another order after another program: this is no loss */
Test(plain_later, states_before_the_history) {
	DO("load a"); DO("flis_promote -name=A"); DO("fmul 0.5"); DO("save doc");
	fitsfile *in, *out;
	int status = 0, n = 0, hist = 0;
	fits_open_diskfile(&in, "doc.fit", READONLY, &status);
	fits_create_diskfile(&out, "moved.fit", &status);
	fits_get_num_hdus(in, &n, &status);
	for (int h = 1; h <= n; h++) {
		char name[FLEN_VALUE] = "";
		int none = 0;
		fits_movabs_hdu(in, h, NULL, &status);
		fits_read_key(in, TSTRING, "EXTNAME", name, NULL, &none);
		if (!strcmp(name, "FLIS_HIST"))
			hist = h;
		else
			fits_copy_hdu(in, out, 0, &status);
	}
	cr_assert(hist && hist < n, "setup: the table is not before the states");
	fits_movabs_hdu(in, hist, NULL, &status);
	fits_copy_hdu(in, out, 0, &status);
	fits_close_file(in, &status);
	fits_close_file(out, &status);
	cr_assert_eq(status, 0, "setup: %d", status);

	DO("load moved");
	cr_expect(!strstr(said->str, "damaged"), "%s", said->str);
	DO("flis_replay_check");
}

/* A layer merged from one that was read with loss, in a file that no longer has that layer */
Test(plain_later, merged_from_a_lossy_layer) {
	const char *lines[] = { "load a", "flis_promote -name=A", "asinh 5", "flis_addlayer b.fit -name=B",
		"setcompress 1 -type=rice 4", "save lossy", "setcompress 0", "load lossy.fit.fz",
		"flis_mergedown B", "save merged -flis", "load merged" };
	for (int i = 0; i < G_N_ELEMENTS(lines); i++)
		DO("%s", lines[i]);
	cr_expect_eq(do_and_wait("flis_replay_check"), 0, "%s", said->str);
	cr_expect(strstr(said->str, "lossy compression"), "%s", said->str);
}
