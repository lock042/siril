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
 * test_document_memory — opening layered images again and again; and the
 * statistics of an image that changes while they are read.
 *
 * Expectations: what belongs to an image that was replaced is freed, so the
 * memory in use does not grow by a whole fits structure with each image opened.
 * And (Locking.rst) what belongs to the image is changed under its lock: a
 * thread that holds the reader lock of the image can use its statistics.
 */

#include <criterion/criterion.h>
#include <malloc.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "algos/statistics.h"
#include "core/processing.h"
#include "tests/command_session.h"

static void setup(void) {
	session_begin(TRUE);
	for (int i = 0; i < 2; i++) {
		fits *f = flis_test_make_mono_fits(64, 48, 0.2f + 0.1f * i);
		for (int k = 0; k < 64 * 48; k++)
			f->fdata[k] += (k * 7919 % 1000) * 1e-4f;
		cr_assert_eq(savefits(i ? "b.fit" : "a.fit", f), 0);
		clearfits(f);
		free(f);
	}
	DO("load a.fit");
	DO("flis_promote -name=A");
	DO("flis_addlayer b.fit -name=B");
	DO("save doc.fit -flis");
	DO("close");
}
TestSuite(document_memory, .init = setup, .fini = session_end, .timeout = 120);

static size_t in_use(void) {
	struct mallinfo2 m = mallinfo2();
	return m.uordblks + m.hblkhd;
}

#define ROUNDS 60
static void grows(const char *const *lines) {
	for (int warm = 0; warm < 10; warm++)
		for (const char *const *l = lines; *l; l++)
			DO(*l);
	const size_t before = in_use();
	for (int i = 0; i < ROUNDS; i++)
		for (const char *const *l = lines; *l; l++)
			DO(*l);
	const double each = ((double)in_use() - (double)before) / ROUNDS;
	printf("grows by %.0f bytes each time, a fits structure has %zu\n", each, sizeof(fits));
	cr_expect_lt(each, 0.5 * sizeof(fits), "%.0f bytes more with each round, a fits structure has %zu", each, sizeof(fits));
}
#define L(...) (const char *const[]) { __VA_ARGS__, NULL }
Test(document_memory, layered_images_one_after_the_other) { grows(L("load doc.fit")); }
Test(document_memory, layered_after_plain) { grows(L("load a.fit", "load doc.fit")); }
Test(document_memory, layered_opened_and_closed) { grows(L("load doc.fit", "close")); }
Test(document_memory, control_plain_images) { grows(L("load a.fit", "load b.fit")); }
Test(document_memory, control_plain_opened_and_closed) { grows(L("load a.fit", "close")); }
