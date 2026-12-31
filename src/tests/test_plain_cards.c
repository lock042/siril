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
 * test_plain_cards — the HISTORY cards of a plain FITS image, and what they
 * must not decide.
 *
 * Source of the expectations: decision for batch 15 of the final audit.  The
 * cards have no "Opened" card, and the full text with all values as the version
 * before layers and history (7c761ced3) wrote it in a script; all steps are
 * there, in the order in which they were done, also after undo and after an
 * edit of the history.  The texts below are the output of that version.  A file
 * name never decides about a colour profile.
 */

#include <criterion/criterion.h>
#include "core/siril.h"

cominfo com;
fits *gfit;

#include "io/conversion.h"
#include "tests/command_session.h"
#include "tests/session_state.h"

static void setup(void) {
	session_begin(FALSE);
	g_free(initialize_converters());	/* names without extension */
	initialize_profiles_and_transforms();
	write_start_image("a.fit", 0, 3);
	write_start_image("b.fit", 1, 3);
}
TestSuite(plain_cards, .init = setup, .fini = session_end, .timeout = 60);

enum { SIRIL_CLI, WINDOW };
static const char *const where[] = { "siril-cli", "window" };

static void session_is(int kind) {
	com.headless = com.script = kind == SIRIL_CLI;
}

/* All the text of the cards of @file.  A long text goes on in the next card, and
 * blanks at the end of a card are lost: so without blanks. */
static gchar *cards_of(const char *file) {
	GString *s = g_string_new(NULL);
	fitsfile *f;
	int status = 0, n = 0;
	char card[FLEN_CARD];
	fits_open_diskfile(&f, file, READONLY, &status);
	fits_get_hdrspace(f, &n, NULL, &status);
	for (int i = 1; i <= n && !status; i++) {
		fits_read_record(f, i, card, &status);
		if (g_str_has_prefix(card, "HISTORY "))
			for (const char *p = card + 8; *p; p++)
				if (*p != ' ')
					g_string_append_c(s, *p);
	}
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s cannot be read", file);
	return g_string_free(s, FALSE);
}

static gchar *cards_now(void) {
	g_unlink("now.fit");
	DO("save now");
	return cards_of("now.fit");
}

/* @wanted: the texts, one after the other */
static void expect_cards(const char *wanted, const char *kind, const char *when) {
	gchar *is = cards_now(), **w = g_strsplit(wanted, " ", -1), *want = g_strjoinv("", w);
	cr_expect_str_eq(is, want, "%s, %s: the cards are\n  %s\nexpected\n  %s", kind, when, is, want);
	g_free(is);
	g_strfreev(w);
	g_free(want);
}

static void run(const char *lines) {
	gchar **l = g_strsplit(lines, ";", -1);
	for (int i = 0; l[i]; i++)
		DO("%s", l[i]);
	g_strfreev(l);
}

#define PSF "makepsf manual -gaussian -fwhm=2.5;"
static const char *const texts[][2] = {
	{ "rotate 17", "Rotation (17.0deg, cropped=TRUE, clamped=TRUE, Lanczos4 interpolation)" },
	{ "rotate 17 -interp=cu -noclamp -nocrop", "Rotation (17.0deg, cropped=FALSE, clamped=FALSE, Bicubic interpolation)" },
	{ "ccm 0.912 0.1 0 0 1.234 0 0 0 1 1.5", "CCM applied successfully: [[0.912000 0.100000 0.000000][0.000000 1.234000 0.000000][0.000000 0.000000 1.000000]], pwr: 1.500000" },
	{ "iadd b", "Image addition of b" },
	{ "isub b", "Image subtraction of b" },
	{ "imul b", "Image multiplication by b" },
	{ "idiv b", "Image division by b" },
	{ "epf -d=3 -si=0.02 -ss=0.02", "Bilateral filter: d=3.000, sigma_col=0.020, sigma_spatial=0.020, mod=1.000" },
	{ PSF "rl -iters=2", "Multiplicative Richardson-Lucy deconvolution: alpha=1000, iters=2, wavelet regularization, stars protected from ringing, independent channels" },
	/* these are complete today */
	{ "fmul 0.5", "Scalar multiplication: factor 0.500000" },
	{ "gauss 1.5", "Gaussian blur: sigma = 1.500000" },
	{ "crop 4 4 30 20", "Crop (x=4, y=4, w=30, h=20)" },
	{ "binxy 2", "Binning x2 (average)" },
	{ "fdiv b 0.5", "Image division with normalization: 0.500000" },
	{ "asinh 10", "Asinh Transformation: (stretch=  10.0, bp=0.00000)" },
};

static void full_text(int kind) {
	session_is(kind);
	for (int i = 0; i < G_N_ELEMENTS(texts); i++) {
		DO("load a");
		run(texts[i][0]);
		expect_cards(texts[i][1], where[kind], texts[i][0]);
	}
	/* the values of each channel; the last digits may differ between machines */
	static const double lo[3] = { 0.100226, 0.130226, 0.160226 };
	DO("load a");
	DO("autostretch");
	gchar *s = cards_now(), *p = s;
	for (int c = 0; c < 3; c++) {
		p = strstr(p, "lo=");
		cr_assert_not_null(p, "%s: autostretch has not the values of each channel: %s", where[kind], s);
		p += 3;
		cr_expect_float_eq(g_ascii_strtod(p, NULL), lo[c], 2e-4, "%s: channel %d: %s", where[kind], c, s);
	}
	g_free(s);
}
Test(plain_cards, full_text_siril_cli) { full_text(SIRIL_CLI); }
Test(plain_cards, full_text_window) { full_text(WINDOW); }

/* ---- which cards, and their order ----------------------------------------- */

#define HALF "Scalar multiplication: factor 0.500000 "
#define NINE "Scalar multiplication: factor 0.900000 "
#define TURN "Rotation (17.0deg, cropped=TRUE, clamped=TRUE, Lanczos4 interpolation) "
#define PROFILE "Assigned ICC profile: Rec2020-elle-V4-rec709.icc "

static void which(int kind) {
	const char *k = where[kind];
	session_is(kind);
	DO("load a");
	expect_cards("", k, "nothing done");
	for (int i = 0; i < 3; i++) {
		DO("save o");
		DO("load o");
	}
	expect_cards("", k, "loaded and saved three times");
	run("load a;fmul 0.5;icc_assign rec2020;fmul 0.9");
	expect_cards(HALF PROFILE NINE, k, "a profile between two steps");
	run("save o;load o;offset 100");
	expect_cards(HALF PROFILE NINE "Offset: 100", k, "a step after loading again");
}
Test(plain_cards, which_and_order_siril_cli) { which(SIRIL_CLI); }
Test(plain_cards, which_and_order_window) { which(WINDOW); }

Test(plain_cards, after_undo_and_redo) {
	session_is(WINDOW);
	run("load a;fmul 0.5;save o;load o;rotate 17;fmul 0.9");
	cr_assert_eq(undo_display_data(UNDO), 0);
	expect_cards(HALF TURN, "window", "one step undone");
	cr_assert_eq(undo_display_data(UNDO), 0);
	expect_cards(HALF, "window", "both steps undone");
	cr_assert_eq(undo_display_data(REDO), 0);
	cr_assert_eq(undo_display_data(REDO), 0);
	expect_cards(HALF TURN NINE, "window", "both steps done again");
}

Test(plain_cards, after_an_edit_of_the_history) {
	session_is(WINDOW);
	run("load a;fmul 0.5;save o;load o;fmul 0.7;rotate 17;offset 100");
	DO("flis_amend %" G_GINT64_FORMAT " coeff=0.9", step_of("arith.fmul", 0, 1));
	expect_cards(HALF NINE TURN "Offset: 100", "window", "a value changed");
	DO("flis_hist_delete %" G_GINT64_FORMAT, step_of("arith.offset", 0, 1));
	expect_cards(HALF NINE TURN, "window", "a step deleted");
}

/* ---- file names do not decide about a profile ------------------------------ */

static gboolean has_profile(void) { return current_icc_profile() != NULL; }

static const char *const names[] = { "M31_GHS_test", "linear_Asinh_test", "x_Autostretch", "Midtones" };

/* In every session: opening a file without profile looks for the words */
static void name_of_the_image(int kind) {
	session_is(kind);
	for (int i = 0; i < G_N_ELEMENTS(names); i++) {
		gchar *file = g_strdup_printf("%s.fit", names[i]);
		write_start_image(file, 0, 3);
		g_free(file);
		DO("load %s", names[i]);
		cr_assert(!has_profile(), "setup");
		run("fmul 0.5;save o;load o");
		cr_expect(!has_profile(), "%s: the image was in the file %s: it gets a profile", where[kind], names[i]);
		run("load a");
		DO("isub %s", names[i]);
		run("save o;load o");
		cr_expect(!has_profile(), "%s: %s was subtracted: the image gets a profile", where[kind], names[i]);
	}
}
Test(plain_cards, profile_not_from_a_name_siril_cli) { name_of_the_image(SIRIL_CLI); }
Test(plain_cards, profile_not_from_a_name_window) { name_of_the_image(WINDOW); }

/* The version before wrote the name of the operand, too */
Test(plain_cards, profile_not_from_a_name_in_an_old_file) {
	static const char *const old[] = { "Image subtraction of dark_GHS", "Image division by flat_Asinh.fit" };
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(old); i++) {
		fitsfile *f;
		int status = 0;
		write_start_image("old.fit", 0, 3);
		fits_open_diskfile(&f, "old.fit", READWRITE, &status);
		fits_write_history(f, old[i], &status);
		fits_close_file(f, &status);
		cr_assert_eq(status, 0, "setup");
		DO("load old");
		cr_expect(!has_profile(), "the card is \"%s\": the image gets a profile", old[i]);
	}
}

/* As before: an image that was stretched and has no profile gets one */
Test(plain_cards, control_profile_of_a_stretched_image) {
	static const char *const stretch[] = { "asinh 10", "ght -D=1 -B=1 -SP=0.2" };
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(stretch); i++) {
		run("load a;isub b");
		DO("%s", stretch[i]);
		run("save o;load o");
		cr_expect(has_profile(), "%s", stretch[i]);
	}
}

/* A channel of a colour image gets no profile by itself when it is stretched
 * (icc_auto_assign_or_convert()); its file tells that it is one */
Test(plain_cards, extracted_channel) {
	for (int again = 0; again < 2; again++) {
		session_is(SIRIL_CLI);
		run("load a;split r g b;load r");
		if (again)
			run("save o;load o");
		session_is(WINDOW);
		com.pref.icc.autoassignment = ICC_ASSIGN_ON_STRETCH;
		icc_auto_assign_or_convert(gfit, ICC_ASSIGN_ON_STRETCH);
		cr_expect(!has_profile(), "a channel%s gets a profile", again ? ", saved and loaded once more," : "");
	}
	write_start_image("mono.fit", 0, 1);
	DO("load mono");
	icc_auto_assign_or_convert(gfit, ICC_ASSIGN_ON_STRETCH);
	cr_expect(has_profile(), "control: another image gets none");
}

/* ---- cards of a Siril in another language ---------------------------------- */

/* @file: the start image with one HISTORY card.  A card is ASCII: the bytes of
 * other letters are blanks in the file (cfitsio writes them so) */
static void write_with_card(const char *file, int channels, const char *text) {
	fitsfile *f;
	int status = 0;
	char card[FLEN_CARD];
	write_start_image(file, 0, channels);
	fits_open_diskfile(&f, file, READWRITE, &status);
	fits_write_history(f, text, &status);
	fits_read_card(f, "HISTORY", card, &status);
	fits_close_file(f, &status);
	cr_assert_eq(status, 0, "setup: %s", text);
	cr_assert(g_str_is_ascii(card), "setup: %s", card);
}

/* A stretch in the window, with the default preference */
static gboolean gets_profile_when_stretched(void) {
	session_is(WINDOW);
	com.pref.icc.autoassignment = ICC_ASSIGN_ON_STRETCH;
	icc_auto_assign_or_convert(gfit, ICC_ASSIGN_ON_STRETCH);
	session_is(SIRIL_CLI);
	return has_profile();
}

/* po/<language>.po, "%s: extract RGB channel" and the same with HSL, HSV, LAB; all
 * that are not fuzzy (a fuzzy text is not used).  "%s" is always "Extraction", and
 * the number of the channel follows (extract_channels_worker()). */
static const char *const extraction[][2] = {
	{ "en", "%s: extract RGB channel" },
	{ "de", "%s: RGB-Kanal extrahieren" },
	{ "de", "%s: HSL-Kanal extrahieren" },
	{ "de", "%s: HSV-Kanal extrahieren" },
	{ "de", "%s: LAB-Kanal extrahieren" },
	{ "fr", "%s : extraction du canal RVB" },
	{ "fr", "%s : extraction du canal TSL" },
	{ "fr", "%s : extraction du canal TSV" },
	{ "fr", "%s : extraction du canal LAB" },
	{ "pt_BR", "%s: extrair canal RGB" },
	{ "pt_BR", "%s: extrair canal HSL" },
	{ "pt_BR", "%s: extrair canal HSV" },
	{ "pt_BR", "%s: extrai o canal LAB" },
	{ "ru", "%s: извлечь канал RGB" },
	{ "ru", "%s: извлечь канал HSL" },
	{ "ru", "%s: извлечь канал HSV" },
	{ "ru", "%s: извлечь канал LAB" },
	{ "zh_CN", "%s：提取RGB通道" },
	{ "zh_CN", "%s：提取HSL通道" },
	{ "zh_CN", "%s：提取 HSV 通道" },
	{ "zh_CN", "%s：提取LAB通道" },
	{ "zh_TW", "%s：提取 RGB 通道" },
	{ "zh_TW", "%s：提取 HSL 通道" },
	{ "zh_TW", "%s：提取 HSV 通道" },
	{ "zh_TW", "%s：提取 LAB 通道" },
};

static void load_channel(int i) {
	gchar *text = g_strdup_printf(extraction[i][1], "Extraction");
	gchar *card = g_strdup_printf("%s %d", text, i % 3);
	write_with_card("channel.fit", 1, card);
	DO("load channel");
	cr_assert(!has_profile(), "setup");
	g_free(card);
	g_free(text);
}

/* The rule of extracted_channel does not depend on the language.  7c761ced3 looked
 * for the word "Extraction", which all translations have. */
Test(plain_cards, extracted_channel_in_every_language) {
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(extraction); i++) {
		load_channel(i);
		cr_expect(!gets_profile_when_stretched(), "%s, \"%s\": a channel gets a profile", extraction[i][0], extraction[i][1]);
	}
}

/* Only the last card tells it: an image that was processed afterwards is another one */
Test(plain_cards, processed_channel_in_every_language) {
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(extraction); i++) {
		load_channel(i);
		run("fmul 0.5;save o;load o");
		cr_expect(gets_profile_when_stretched(), "%s, \"%s\", then fmul: no profile", extraction[i][0], extraction[i][1]);
	}
}

/* Decision for batch 15: the name of a file or a script decides nothing */
Test(plain_cards, no_extracted_channel_from_a_name) {
	static const char *const cards[] = { "Image subtraction of Extraction.fit", "Image addition of Extraction 1.fit",
		"Soustraction d'image de Extraction 1.fit" /* po/fr.po, "Image subtraction of %s" */,
		"Extraction.py", "Extraction_Ha.py", "Extraction RGB.py" };
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(cards); i++) {
		write_with_card("mono.fit", 1, cards[i]);
		DO("load mono");
		cr_expect(gets_profile_when_stretched(), "\"%s\": taken for a channel", cards[i]);
	}
}

/* po/<language>.po, "Asinh Transformation: (stretch=%6.1lf, bp=%7.5lf)" and
 * "GHS ... pivot: ...": the translations with "Asinh" or "GHS" and values.  The fuzzy
 * ones too: they were in use before a3b9ed058, and such files exist.  Of the eight texts
 * for GHS, with and without ASINH, INV and SAT, one of each wording.  Not here: French
 * and Russian with "asinh" in small letters, which 7c761ced3 did not find either. */
static const char *const stretched[][2] = {
	{ "en", "Asinh Transformation: (stretch=%6.1lf, bp=%7.5lf)" },
	{ "de", "Asinh Transformation: (stretch=%6.1lf, bp=%7.5lf)" },
	{ "el", "Μετασχηματισμός Asinh: (τέντωμα=%6.1lf, bp=%7.5lf)" },
	{ "es_ES", "Transformación Asinh: (stretch=%6.1lf, bp=%7.5lf)" },
	{ "it_IT", "Trasformazione Asinh: (stretch=%6.1lf, punto di nero=%7.5lf)" },
	{ "nl_BE", "Asinh-transformatie: (stretch=%6.1lf, bp=%7.5lf)" },
	{ "en", "GHS pivot: %.6f, amount: %.6f, local: %.6f [%.6f %.6f]" },
	{ "de", "GHS Pivot: %.3f, Stärke: %.2f, Lokal: %.2f [%.2f %.2f]" },
	{ "fr", "GHS pivot\u00a0: %.6f, montant\u00a0: %.6f, local\u00a0: %.6f [%.6f %.6f]" },
	{ "it_IT", "Pivot GHS: %.3f, importo: %.2f, locale: %.2f [%.2f %.2f]" },
	{ "it_IT", "Pivot GHS Inv Sat: %.3f, importo: %.2f, locale: %.2f [%.2f %.2f]" },
	{ "it_IT", "GHS INV pivot: %.3f, importo: %.2f, locale: %.2f [%.2f %.2f]" },
	{ "nl_BE", "GHS pivot: %.3f, hoeveelheid: %.2f, lokaal: %.2f [%.2f %.2f]" },
	{ "nl_BE", "GHS ASINH INV SAT spil: %.3f, hoeveelheid: %.2f [%.2f %.2f]" },
	{ "ru", "GHS ASINH INV SAT точка симметрии: %.3f, сила: %.2f [%.2f %.2f]" },
	{ "uk", "Точка симетрії GHS: %.3f, сила: %.2f, локально: %.2f [%.2f %.2f]" },
	{ "uk", "Точка симетрії GHS INV: %.3f, сила: %.2f, локально: %.2f [%.2f %.2f]" },
	{ "zh_CN", "GHS ASINH INV SAT 拐点: %.3f, 量: %.2f [%.2f %.2f]" },
};

/* As control_profile_of_a_stretched_image; 7c761ced3 looked for the words only */
Test(plain_cards, stretched_image_in_every_language) {
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(stretched); i++) {
		gchar *card = g_strdup_printf(stretched[i][1], 0.2, 0.1, 0.3, 0.0, 1.0);
		write_with_card("old.fit", 3, card);
		DO("load old");
		cr_expect(has_profile(), "%s, \"%s\": not taken for stretched", stretched[i][0], card);
		g_free(card);
	}
}

/* Names (decision for batch 15), and the linear step of GHS, which 7c761ced3 left out */
Test(plain_cards, no_stretch_from_a_name_or_a_linear_step) {
	static const char *const cards[] = { "Asinh-test.py", "GHS-stretch 2.py", "M31-Asinh-GHS.py",
		"Image subtraction of Asinh-gain=100.fit", "Image division by dark-GHS-gain=100.fit",
		"Soustraction d'image de Asinh-gain=100.fit" /* po/fr.po, "Image subtraction of %s" */,
		"GHS LINEAR BP: 0.10" /* also po/nl_BE.po, po/zh_CN.po */ };
	session_is(SIRIL_CLI);
	for (int i = 0; i < G_N_ELEMENTS(cards); i++) {
		write_with_card("old.fit", 3, cards[i]);
		DO("load old");
		cr_expect(!has_profile(), "\"%s\": taken for stretched", cards[i]);
	}
}
