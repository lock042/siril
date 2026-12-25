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

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

/* useful if no libcurl */
#include <stdlib.h>

#include "yyjson.h"

#include "core/siril.h"
#include "core/proto.h"
#include "core/arithm.h"
#include "core/siril_networking.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/siril_date.h"
#include "core/processing.h"
#include "algos/astrometry_solver.h"
#include "io/siril_catalogues.h"
#include "io/remote_catalogues.h"
#include "io/healpix/healpix_cat.h"

// These statics define the formatting for some fields used when writing catalog names
static const gchar *catcodefmt = "%02d", *rafmt = "%08.4f", *decfmt = "%+08.4f",
					*radiusfmt = "%3.2f", *limitmagfmt = "%3.1f";

#define PGC_DIAMETER_EXPR "EXP(logD25)/10"

static const gchar *simbad_servers[SIMBAD_MIRROR_NB] = {
	"https://simbad.cds.unistra.fr",
	"https://simbad.cfa.harvard.edu",
	"https://simbad.idia.ac.za"
};

// NULL for the CDS: queried with TAPVizieR, which the mirrors don't provide (they use ASU)
static const gchar *vizier_mirrors[VIZIER_MIRROR_NB] = {
	NULL,
	"https://vizier.cfa.harvard.edu",
	"https://vizier.idia.ac.za",
	"https://vizier.nao.ac.jp",
	"https://vizier.china-vo.org"
};

const gchar *get_simbad_server() {
	int i = com.pref.astrometry.simbad_mirror;
	return simbad_servers[(i > 0 && i < SIMBAD_MIRROR_NB) ? i : SIMBAD_MIRROR_CDS];
}

const gchar *get_vizier_mirror() {
	int i = com.pref.astrometry.vizier_mirror;
	return vizier_mirrors[(i > 0 && i < VIZIER_MIRROR_NB) ? i : VIZIER_MIRROR_CDS];
}

// this function returns a heap-allocated structure cat_tap_query_fields
// cointaining the fields to be queried through TAP (only!)
// to be freed by the caller
// When adding a new catalog that can be queried through TAP:
// - the required query fields, catalogue code and server need to be added
// - it needs to be added to the siril_cat_index enum
// Warning: For Vizier, the catcode needs to be enclosed between ", hence the %22 chars
static cat_tap_query_fields *catalog_to_tap_fields(siril_cat_index cat) {
	cat_tap_query_fields *tap = calloc(1, sizeof(cat_tap_query_fields));
	switch (cat) {
		case CAT_TYCHO2:
			tap->catcode = g_strdup("%22I/259/tyc2%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAmdeg");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEmdeg");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("VTmag");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("BTmag");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmRA");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmDE");
			break;
		case CAT_NOMAD:
			tap->catcode = g_strdup("%22I/297/out%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmRA");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmDE");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Vmag");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("Bmag");
			break;
		case CAT_GAIADR3:
			tap->catcode = g_strdup("%22I/355/gaiadr3%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmRA");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmDE");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Gmag");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("BPmag");
			tap->tap_columns[CAT_FIELD_TEFF] = g_strdup("Teff");
			break;
		case CAT_GAIADR3_DIRECT:
			tap->catcode = g_strdup("gaiadr3.gaia_source");
			tap->tap_server = g_strdup(GAIA_DR3_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("ra");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("dec");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmra");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmdec");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("phot_g_mean_mag");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("phot_bp_mean_mag");
			tap->tap_columns[CAT_FIELD_TEFF] = g_strdup("teff_gspphot");
			tap->tap_columns[CAT_FIELD_GAIASOURCEID] = g_strdup("source_id");
			break;
		case CAT_PPMXL:
			tap->catcode = g_strdup("%22I/317/sample%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmRA");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmDE");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Jmag");
			break;
		case CAT_BSC:
			tap->catcode = g_strdup("%22V/50/catalog%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmRA");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmDE");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Vmag");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("Name");
			break;
		case CAT_APASS:
			tap->catcode = g_strdup("%22II/336/apass9%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Vmag");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("Bmag");
			tap->tap_columns[CAT_FIELD_E_MAG] = g_strdup("e_Vmag");
			tap->tap_columns[CAT_FIELD_E_BMAG] = g_strdup("e_Bmag");
			break;
		case CAT_GCVS:
			tap->catcode = g_strdup("%22B/gcvs/gcvs_cat%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("magMax");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("VarName");
			break;
		case CAT_VSX:
			tap->catcode = g_strdup("%22B/vsx/vsx%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("max");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("Name");
			break;
		case CAT_SIMBAD:
			tap->catcode = g_strdup("basic+JOIN+allfluxes+ON+oidref+=+oid");
			tap->tap_server = g_strdup_printf("%s%s", get_simbad_server(), SIMBAD_TAP_PATH);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("ra");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("dec");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("V");
			tap->tap_columns[CAT_FIELD_BMAG] = g_strdup("B");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("pmra");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("pmdec");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("main_id");
			break;
		case CAT_VARISUM:
			tap->catcode = g_strdup("%22I/358/varisum%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RA_ICRS");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DE_ICRS");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("Gmagmax");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("Source");
			break;
		case CAT_PGC:
			tap->catcode = g_strdup("%22VII/237/pgc%22");
			tap->tap_server = g_strdup(VIZIER_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("RAJ2000");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("DEJ2000");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("PGC");
			tap->tap_columns[CAT_FIELD_DIAMETER] = g_strdup(PGC_DIAMETER_EXPR); // diameter in arcmin
			break;
		case CAT_EXOPLANETARCHIVE:
			tap->catcode = g_strdup("pscomppars"); // we query pscomppars instead of ps to get a single entry per planet
			tap->tap_server = g_strdup(EXOPLANETARCHIVE_TAP_QUERY);
			tap->tap_columns[CAT_FIELD_RA] = g_strdup("ra");
			tap->tap_columns[CAT_FIELD_DEC] = g_strdup("dec");
			tap->tap_columns[CAT_FIELD_PMRA] = g_strdup("sy_pmra");
			tap->tap_columns[CAT_FIELD_PMDEC] = g_strdup("sy_pmdec");
			tap->tap_columns[CAT_FIELD_MAG] = g_strdup("sy_vmag");
			tap->tap_columns[CAT_FIELD_NAME] = g_strdup("pl_name");
			break;
		default:
			free(tap);
			return NULL;
	}
	return tap;
}

static void free_cat_tap_query_fields(cat_tap_query_fields *tap) {
	if (!tap)
		return;
	g_free(tap->tap_server);
	g_free(tap->catcode);
	for (int i = 0; i < MAX_TAP_QUERY_COLUMNS; i++) {
		g_free(tap->tap_columns[i]);
	}
	free(tap);
}

// TRUE if the VizieR catalogue must be queried with ASU on a mirror instead of TAPVizieR
static gboolean use_vizier_asu(siril_cat_index cat) {
	if (!get_vizier_mirror())
		return FALSE;
	cat_tap_query_fields *fields = catalog_to_tap_fields(cat);
	gboolean asu = fields && !g_strcmp0(fields->tap_server, VIZIER_TAP_QUERY);
	free_cat_tap_query_fields(fields);
	return asu;
}

// ASU cannot evaluate ADQL expressions: the raw column is fetched and converted when parsing
static const gchar *asu_column(const gchar *tap_column) {
	return g_strcmp0(tap_column, PGC_DIAMETER_EXPR) ? tap_column : "logD25";
}

static gchar *vizier_asu_get_url(siril_catalogue *siril_cat, cat_tap_query_fields *fields, uint32_t catcols) {
	const gchar *code = fields->catcode;
	gsize len = strlen(code);
	gchar *source = (len > 6 && g_str_has_prefix(code, "%22") && g_str_has_suffix(code, "%22")) ?
		g_strndup(code + 3, len - 6) : g_strdup(code);
	GString *url = g_string_new(get_vizier_mirror());
	g_string_append_printf(url, "/viz-bin/asu-tsv?-source=%s&-out.max=unlimited&-out=", source);
	g_free(source);
	gboolean first = TRUE;
	for (int i = 0; i < MAX_TAP_QUERY_COLUMNS; i++) {
		if (fields->tap_columns[i]) {
			g_string_append_printf(url, "%s%s", first ? "" : ",", asu_column(fields->tap_columns[i]));
			first = FALSE;
		}
	}
	g_string_append_printf(url, "&-c.ra=%.6f&-c.dec=%.6f&-c.rd=%.4f",
			siril_cat->center_ra, siril_cat->center_dec, siril_cat->radius / 60.);
	if (siril_cat->limitmag > 0 && catcols & (1 << CAT_FIELD_MAG))
		g_string_append_printf(url, "&%s=%%3C%%3D%.1f", fields->tap_columns[CAT_FIELD_MAG], siril_cat->limitmag);
	return g_string_free(url, FALSE);
}

/// Returns url to be queried based on catalog type and query
static gchar *siril_catalog_conesearch_get_url(siril_catalogue *siril_cat) {
	GString *url;
	gchar *fmtstr, *dt;
	const gchar **cat_columns = get_cat_colums_names();
	switch (siril_cat->cat_index){
		/////////////////////////////////////////////////////////////
		// TAP QUERY to csv - preferred way as it requires no parsing
		/////////////////////////////////////////////////////////////
		case CAT_TYCHO2 ... CAT_EXOPLANETARCHIVE:;
			cat_tap_query_fields *fields = catalog_to_tap_fields(siril_cat->cat_index);
			uint32_t catcols = siril_catalog_columns(siril_cat->cat_index);
			if (use_vizier_asu(siril_cat->cat_index)) {
				gchar *asu_url = vizier_asu_get_url(siril_cat, fields, catcols);
				free_cat_tap_query_fields(fields);
				return asu_url;
			}
			url = g_string_new(fields->tap_server);
			gboolean first = TRUE;
			for (int i = 0; i < MAX_TAP_QUERY_COLUMNS; i++) {
				if (fields->tap_columns[i]) {
					g_string_append_printf(url, "%s%s+as+%s", (first) ? "" : ",", fields->tap_columns[i], cat_columns[i]);
					if (first)
						first = FALSE;
				}
			}
			g_string_append_printf(url,"+FROM+%s", fields->catcode);
			g_string_append_printf(url,"+WHERE+CONTAINS(POINT('ICRS',%s,%s),", fields->tap_columns[CAT_FIELD_RA], fields->tap_columns[CAT_FIELD_DEC]);
			fmtstr = g_strdup_printf("CIRCLE('ICRS',%s,%s,%s))=1", rafmt, decfmt, radiusfmt);
			g_string_append_printf(url, fmtstr, siril_cat->center_ra, siril_cat->center_dec, siril_cat->radius / 60.);
			g_free(fmtstr);
			if (siril_cat->limitmag > 0 && catcols & (1 << CAT_FIELD_MAG)) {
				fmtstr = g_strdup_printf("+AND+(%%s<=%s)", limitmagfmt);
				g_string_append_printf(url, fmtstr,  fields->tap_columns[CAT_FIELD_MAG], siril_cat->limitmag);
				g_free(fmtstr);
			}
			free_cat_tap_query_fields(fields);
			return g_string_free(url, FALSE);
		//////////////////////////////////
		// AAVSO chart of comparison stars
		//////////////////////////////////
		case CAT_AAVSO_CHART:
			url = g_string_new(AAVSOCHART_QUERY);
			fmtstr = g_strdup_printf("&ra=%s&dec=%s&fov=%s&maglimit=%s", rafmt, decfmt, radiusfmt, limitmagfmt);
			g_string_append_printf(url, fmtstr, siril_cat->center_ra, siril_cat->center_dec, 2. * siril_cat->radius, siril_cat->limitmag);
			g_free(fmtstr);
			return g_string_free(url, FALSE);
		////////////////////////////
		// IMCCE - skybot conesearch
		////////////////////////////
		case CAT_IMCCE:
			if (!siril_cat->dateobs) { // should have been caught before... just in case
				siril_log_color_message(_("This command only works on images that have observation date information\n"), "red");
				return NULL;
			}
			url = g_string_new(IMCCE_QUERY);
			dt = date_time_to_FITS_date(siril_cat->dateobs);
			g_string_append_printf(url,"&-ep=%s", dt);
			g_free(dt);
			fmtstr = g_strdup_printf("&-ra=%s&-dec=%s&-rd=%s", rafmt, decfmt, radiusfmt);
			g_string_append_printf(url, fmtstr, siril_cat->center_ra, siril_cat->center_dec, 2. * siril_cat->radius / 60.); // request uses diameter not radius (despite what's written in the doc)
			g_free(fmtstr);
			g_string_append_printf(url,"&-observer=%s", (siril_cat->IAUcode) ? siril_cat->IAUcode : "500");
			return g_string_free(url, FALSE);
		default:
			break;
	}
	return NULL;
}

// Parsers for non-TAP queries
// VizieR ASU tsv (mirrors) converted to the csv returned by TAPVizieR
static gboolean parse_ASU_buffer(const gchar *buffer, siril_cat_index cat, GOutputStream *output_stream) {
	if (!buffer || buffer[0] != '#') {
		siril_log_color_message(_("VizieR mirror returned an unexpected answer\n"), "red");
		return FALSE;
	}
	cat_tap_query_fields *fields = catalog_to_tap_fields(cat);
	if (!fields)
		return FALSE;
	const gchar **cat_columns = get_cat_colums_names();
	int fieldidx[MAX_TAP_QUERY_COLUMNS];
	gboolean sexa[MAX_TAP_QUERY_COLUMNS] = { FALSE };
	int nbfields = 0;
	GString *out = g_string_new(NULL);
	for (int i = 0; i < MAX_TAP_QUERY_COLUMNS; i++) {
		if (fields->tap_columns[i]) {
			g_string_append_printf(out, "%s%s", nbfields ? "," : "", cat_columns[i]);
			fieldidx[nbfields++] = i;
		}
	}
	g_string_append_c(out, '\n');

	// after comments: column names, units, dashes, then data
	int header_lines = 0;
	gchar **lines = g_strsplit(buffer, "\n", -1);
	for (int l = 0; lines[l]; l++) {
		gchar *line = lines[l];
		g_strchomp(line);
		if (line[0] == '#' || line[0] == '\0')
			continue;
		gchar **vals = g_strsplit(line, "\t", -1);
		if (g_strv_length(vals) != nbfields) {
			g_strfreev(vals);
			continue;
		}
		if (header_lines < 3) {
			if (header_lines == 1) {
				for (int j = 0; j < nbfields; j++)
					sexa[j] = strstr(vals[j], "h:m:s") || strstr(vals[j], "d:m:s");
			}
			header_lines++;
			g_strfreev(vals);
			continue;
		}
		for (int j = 0; j < nbfields; j++) {
			gchar *v = g_strstrip(vals[j]);
			int field = fieldidx[j];
			if (j)
				g_string_append_c(out, ',');
			if (v[0] == '\0')
				continue;
			gchar num[G_ASCII_DTOSTR_BUF_SIZE];
			if (sexa[j]) {
				double val = (field == CAT_FIELD_RA) ? parse_hms(v) : parse_dms(v);
				if (!isnan(val))
					g_string_append(out, g_ascii_formatd(num, sizeof(num), "%.7f", val));
			} else if (!g_strcmp0(fields->tap_columns[field], PGC_DIAMETER_EXPR)) {
				g_string_append(out, g_ascii_formatd(num, sizeof(num), "%.4f", exp(g_ascii_strtod(v, NULL)) / 10.));
			} else {
				gchar *end = NULL;
				g_ascii_strtod(v, &end);
				if (end && *end == '\0') {
					g_string_append(out, v);
				} else { // quoted like TAP strings, commas would break the csv
					g_strdelimit(v, ",\"", ' ');
					g_string_append_printf(out, "\"%s\"", v);
				}
			}
		}
		g_string_append_c(out, '\n');
		g_strfreev(vals);
	}
	g_strfreev(lines);
	free_cat_tap_query_fields(fields);

	GError *error = NULL;
	gboolean ret = g_output_stream_write_all(output_stream, out->str, out->len, NULL, NULL, &error);
	if (!ret) {
		g_warning("%s\n", error->message);
		g_clear_error(&error);
	}
	g_string_free(out, TRUE);
	return ret;
}

// IMCCE skybot - txt input delimited with " | " parsed to csv
static gboolean parse_IMCCE_buffer(gchar *buffer, GOutputStream *output_stream) {
	if (!buffer || buffer[0] == '\0' || !g_str_has_prefix(buffer, "# Flag:"))
		return FALSE;
	if (!g_str_has_prefix(buffer, "# Flag: 1") && !g_str_has_prefix(buffer, "# Flag: 0")) {
		siril_log_color_message(_("IMCCE server returned:\n"), "red");
		gchar **err_lines = g_strsplit(buffer, "\n", -1);
		int n_err = min(g_strv_length(err_lines), 3); // displaying max 3 lines
		for (int i = 0; i < n_err; i++) {
			if (err_lines[i][0] != '\0')
				siril_log_color_message("%s\n", "red", err_lines[i]);
		}
		g_strfreev(err_lines);
		return FALSE;
	}
	// we fill a siril_catalogue struct to use the generic catalogue writer
	// may be a bit slower than direct write to the output_stream but will ease maintenance
	// anyway, those catalogs are usually small so little impact on performance is to be expected
	siril_catalogue *siril_cat = siril_catalog_new(CAT_IMCCE);
	gchar **token = g_strsplit(buffer, "\n", -1);
	int nb_lines = g_strv_length(token);
	int nstars = nb_lines - 3;
	if (g_str_has_prefix(buffer, "# Flag: 0") || !nstars) {
		siril_debug_print("No items in the IMCCE catalog, will just write header\n");
		nstars = 0;
	}
	cat_item *cat_items = NULL;
	int n = 0;
	for (int i = 3; i < nb_lines; i++) {
		if (i == 3) {
			cat_items = calloc(nstars, sizeof(cat_item));
			if (!cat_items) {
				PRINT_ALLOC_ERR;
				siril_catalog_free(siril_cat);
				return FALSE;
			}
		}
		// format is '# Num | Name | RA(h) | DE(deg) | Class | Mv | Err(arcsec) | d(arcsec) | dRA(arcsec/h) | dDEC(arcsec/h) | Dg(ua) | Dh(ua)'
		gchar **vals = g_strsplit(token[i], " | ", -1);
		if (g_strv_length(vals) != 12) {
			g_strfreev(vals);
			continue;
		}
		double ra = parse_hms(vals[2]);	// in hours
		double dec = parse_dms(vals[3]);
		if (!isnan(ra) && !isnan(dec)) {
			cat_items[n].ra = ra;
			cat_items[n].dec = dec;
			cat_items[n].mag = (float)g_strtod(vals[5], NULL);
			cat_items[n].name = g_strdup(vals[1]);
			cat_items[n].vra = (float)g_strtod(vals[8], NULL);
			cat_items[n].vdec = (float)g_strtod(vals[9], NULL);
			cat_items[n].type = g_strdup(vals[4]);
			n++;
		}
		g_strfreev(vals);
	}
	g_strfreev(token);
	if (nstars && n < nstars) {
		if (!n) {
			free(cat_items);
			cat_items = NULL;
		} else {
			cat_item *new_array = realloc(cat_items, n * sizeof(cat_item));
			if (!new_array) {
				PRINT_ALLOC_ERR;
				siril_catalog_free(siril_cat);
				return FALSE;
			}
			cat_items = new_array;
		}
	}
	siril_cat->cat_items = cat_items;
	siril_cat->nbitems = n;
	gboolean ret = siril_catalog_write_to_output_stream(siril_cat, output_stream);
	siril_catalog_free(siril_cat);
	return ret;
}

static gboolean parse_AAVSO_Chart_buffer(gchar *buffer, GOutputStream *output_stream) {
	// Parse JSON data
	yyjson_read_err err = { 0 };
	yyjson_doc *doc = yyjson_read(buffer, strlen(buffer), YYJSON_READ_NOFLAG);
	if (!doc) {
		siril_log_color_message(_("Could not parse AAVSO chart buffer: %s\n"), "red", err.msg);
		return FALSE;
	}

	// we fill a siril_catalogue struct to use the generic catalogue writer
	// may be a bit slower than direct write to the output_stream but will ease maintenance
	// anyway, those catalogs are usually small so little impact on performance is to be expected
	siril_catalogue *siril_cat = siril_catalog_new(CAT_AAVSO_CHART);

	// Get root object and parse chart ID
	yyjson_val *root = yyjson_doc_get_root(doc);
	yyjson_val *chartid = yyjson_obj_get(root, "chartid");
	const char *id = yyjson_get_str(chartid);
	siril_cat->header = g_strdup_printf("#ChartID:%s", id);

	// Get photometry array
	yyjson_val *photometry = yyjson_obj_get(root, "photometry");
	size_t nstars = yyjson_arr_size(photometry);
	int n = 0;
	cat_item *cat_items = NULL;
	if (nstars > 0) {
		cat_items = calloc(nstars, sizeof(cat_item));
	}

	// Iterate through stars
	yyjson_val *star;
	size_t idx, max;
	yyjson_arr_foreach(photometry, idx, max, star) {
		const char *name = NULL;
		double ra = NAN, dec = NAN;
		double mag = 0., e_mag = 0., bmag = 0., e_bmag = 0.;

		// Get basic star information
		yyjson_val *auid = yyjson_obj_get(star, "auid");
		if (auid) name = yyjson_get_str(auid);
		yyjson_val *ra_val = yyjson_obj_get(star, "ra");
		if (ra_val) ra = parse_hms(yyjson_get_str(ra_val));  // in hours
		yyjson_val *dec_val = yyjson_obj_get(star, "dec");
		if (dec_val) dec = parse_dms(yyjson_get_str(dec_val));

		// Process bands array
		yyjson_val *bands = yyjson_obj_get(star, "bands");
		if (bands) {
			yyjson_val *band_obj;
			size_t bidx, bmax;  // Separate iteration variables for bands
			yyjson_arr_foreach(bands, bidx, bmax, band_obj) {
				yyjson_val *band_val = yyjson_obj_get(band_obj, "band");
				const char *band = yyjson_get_str(band_val);

				if (band && !strcmp(band, "V")) {
					yyjson_val *mag_val = yyjson_obj_get(band_obj, "mag");
					if (mag_val) {
						mag = (double) yyjson_get_num(mag_val);
					}
					yyjson_val *err_val = yyjson_obj_get(band_obj, "error");
					if (err_val && !yyjson_is_null(err_val)) {
						e_mag = (double) yyjson_get_num(err_val);
					}
				}
				else if (band && !strcmp(band, "B")) {
					yyjson_val *mag_val = yyjson_obj_get(band_obj, "mag");
					if (mag_val) {
						bmag = (double) yyjson_get_num(mag_val);
					}
					yyjson_val *err_val = yyjson_obj_get(band_obj, "error");
					if (err_val && !yyjson_is_null(err_val)) {
						e_bmag = (double) yyjson_get_num(err_val);
					}
				}
			}
		}

		// Add star to catalog if we have valid coordinates
		if (!isnan(ra) && !isnan(dec)) {
			cat_items[n].ra = ra;
			cat_items[n].dec = dec;
			cat_items[n].mag = mag;
			cat_items[n].bmag = bmag;
			cat_items[n].e_mag = e_mag;
			cat_items[n].e_bmag = e_bmag;
			cat_items[n].name = g_strdup(name);
			n++;
		}
	}

	// Free JSON document
	yyjson_doc_free(doc);

	// Resize array if needed
	if (nstars && n < nstars) {
		if (!n) {
			free(cat_items);
			cat_items = NULL;
		} else {
			cat_item *new_array = realloc(cat_items, n * sizeof(cat_item));
			if (!new_array) {
				PRINT_ALLOC_ERR;
				siril_catalog_free(siril_cat);
				return FALSE;
			}
			cat_items = new_array;
		}
	}

	// Set catalog items and write
	siril_cat->cat_items = cat_items;
	siril_cat->nbitems = n;
	gboolean ret = siril_catalog_write_to_output_stream(siril_cat, output_stream);
	siril_catalog_free(siril_cat);
	return ret;
}

static gchar *parse_remote_catalogue_filename(siril_catalogue *siril_cat, retrieval_type datalink_product) {
	gchar *filename = NULL;
	gchar *dt = NULL, *fmtstr = NULL;
	gchar *ext = NULL;
	if (datalink_product == NO_DATALINK_RETRIEVAL || siril_cat->cat_index != CAT_GAIADR3_DIRECT) {
		ext = g_strdup(".csv");
	} else {
		ext = g_strdup_printf("_%d.fit", datalink_product);
	}
	switch (siril_cat->cat_index) {
		case CAT_TYCHO2 ... CAT_AAVSO_CHART:
			fmtstr = g_strdup_printf("cat_%s_%s_%s_%s_%s%s", catcodefmt, rafmt, decfmt, radiusfmt, limitmagfmt, ext);
			filename = g_strdup_printf(fmtstr,
				(int)siril_cat->cat_index,
				siril_cat->center_ra,
				siril_cat->center_dec,
				siril_cat->radius,
				siril_cat->limitmag);
			g_free(fmtstr);
			g_free(ext);
			return filename;
			break;
		case CAT_IMCCE:
			if (!siril_cat->IAUcode || !siril_cat->dateobs) {
				siril_debug_print("Queries for solar system should pass date and location code\n");
				g_free(ext);
				return NULL;
			}
			dt = date_time_to_date_time(siril_cat->dateobs);
			fmtstr = g_strdup_printf("cat_%s_%s_%s_%s_%%s_%%s.csv", catcodefmt, rafmt, decfmt, radiusfmt);
			filename = g_strdup_printf(fmtstr,
				(int)siril_cat->cat_index,
				siril_cat->center_ra,
				siril_cat->center_dec,
				siril_cat->radius,
				dt,
				siril_cat->IAUcode);
			g_free(fmtstr);
			g_free(dt);
			g_free(ext);
			return filename;
			break;
		default:
			siril_debug_print("should not happen, download_catalog should only be called for online calls\n");
			g_free(ext);
			break;
	}
	return NULL;
}

// Parses the catalogue name and checks if it exists in cache
// Returns the path to write to (if in_cache is FALSE)
// or the path to read directly (if in_cache is TRUE)
static gchar *get_remote_catalogue_cached_path(siril_catalogue *siril_cat, gboolean *in_cache, retrieval_type datalink_product) {
	GError *error = NULL;
	GFile *file = NULL;
	*in_cache = FALSE;
	gchar *filename = parse_remote_catalogue_filename(siril_cat, datalink_product);
	if (!filename)
		return NULL;
	siril_debug_print("Catalogue file: %s\n", filename);

	// check if download_cache folder exists, create it otherwise
	gchar *root = g_build_filename(siril_get_config_dir(), PACKAGE, "download_cache", NULL);
	gchar *filepath = g_build_filename(root, filename, NULL);

	if (!g_file_test(root, G_FILE_TEST_EXISTS)) {
		if (siril_mkdir_with_parents(root, 0755) < 0) {
			g_free(filepath);
			g_free(root);
			return NULL; // we won't be able to write to the file
		}
	}
	g_free(root);

	if (g_file_test(filepath, G_FILE_TEST_EXISTS)) { // file already exists in cache
		file = g_file_new_for_path(filepath);
		GFileInfo *info = g_file_query_info(file, G_FILE_ATTRIBUTE_TIME_MODIFIED "," G_FILE_ATTRIBUTE_STANDARD_SIZE, 0, NULL, NULL);
		if ((g_file_info_get_size(info)) == 0) { // test if not empty and delete in case it is
			if (!g_file_delete(file, NULL, &error)) {
				siril_log_color_message(_("A corrupted version of %s was found in cache but cannot be deleted, aborting\n"), "red", filepath);
				g_free(filepath);
				return NULL;
			}
			return filepath; // the corrupted version was successfully deleted, passing the filepath
		} else {
			*in_cache = TRUE;
			return filepath;
		}
	}
	// TODO: expand cache search to find catalogs matching query within certain criteria:
	// - same catalog type
	// - sufficient overlap of the sky region
	// - large enough mag
	// - valid date and sitelocation (for sso)
	return filepath;
}

/* Downloads and writes to download_cache (if required) the online catalogue
   as per given catalogue type, center, radius, limit mag (optionnaly obscode and date obs for sso)
   Returns the path to the file (whether already cached or downloaded)
*/
static gchar *download_catalog(siril_catalogue *siril_cat) {
	gchar *str = NULL, *filepath = NULL, *url = NULL, *buffer = NULL;
	GError *error = NULL;
	GOutputStream *output_stream = NULL;
	GFile *file = NULL;
	gboolean remove_file = FALSE, catalog_is_in_cache = FALSE;
	int fetch_url_error = 0;

	/* check if catalogue already exists in cache */
	filepath = get_remote_catalogue_cached_path(siril_cat, &catalog_is_in_cache, NO_DATALINK_RETRIEVAL);
	g_free(str);

	if (catalog_is_in_cache) {
		siril_log_message(_("Using already downloaded catalogue %s\n"), catalog_to_str(siril_cat->cat_index));
		return filepath;
	}
	if (!filepath) { // if the path is NULL, an error was caught earlier, just free and abort
		g_free(str);
		return NULL;
	}
	if (!is_online()) {
		siril_log_message(_("Offline: cannot download catalog\n"));
		return NULL;
	}

	// the catalog needs to be downloaded, prepare the output stream
	file = g_file_new_for_path(filepath);
	output_stream = (GOutputStream*) g_file_create(file, G_FILE_CREATE_NONE, NULL, &error);
	if (!output_stream) {
		goto download_error;
	}

	/* download */
	url = siril_catalog_conesearch_get_url(siril_cat);
	if (!url) {
		remove_file = TRUE;
		goto download_error;
	}
	siril_debug_print("URL: %s\n", url);
	siril_log_message(_("Contacting server\n"));
	gsize length;
	buffer = fetch_url(url, &length, &fetch_url_error, FALSE);

	/* save (and parse if required)*/
	if (buffer && !error) {
		switch (siril_cat->cat_index) {
			case CAT_TYCHO2 ... CAT_EXOPLANETARCHIVE: // TAP query, no parsing, we just write the whole buffer to the output stream
				if (use_vizier_asu(siril_cat->cat_index)) {
					if (!parse_ASU_buffer(buffer, siril_cat->cat_index, output_stream)) {
						remove_file = TRUE;
						goto download_error;
					}
					break;
				}
				if (!g_output_stream_write_all(output_stream, buffer, strlen(buffer), NULL, NULL, &error)) {
					g_warning("%s\n", error->message);
					remove_file = TRUE;
					goto download_error;
				}
				break;
			case CAT_IMCCE:
				if (!parse_IMCCE_buffer(buffer, output_stream)) {
					remove_file = TRUE;
					goto download_error;
				}
				break;
			case CAT_AAVSO_CHART:
				if (!parse_AAVSO_Chart_buffer(buffer, output_stream)) {
					remove_file = TRUE;
					goto download_error;
				}
				break;
			default:
				break;
		}
		g_object_unref(output_stream);
		g_free(buffer);
	} else { // remove the file from cache
		remove_file = TRUE;
		goto download_error;
	}

	g_free(url);
	return filepath;

download_error:
	if (fetch_url_error) {
		siril_log_color_message(_("Error: unable to retrieve the remote catalogue from the server at %s. "
			"This is not a Siril bug. It means the catalogue server is unavailable. This is usually a "
			"short-lived problem however this server is not affiliated with Siril and the Siril team do "
			"not control it. We highly recommend using a local server such as the optimized Siril extract "
			"from Gaia DR3, installable using the Catalog_Installer.py script. This is faster and does not "
			"rely on third party servers.\n"), "red", url);
	}
	g_free(url);

	if (error) {
		siril_log_color_message(_("Cannot create catalogue file %s (%s)\n"), "red", filepath, error->message);
		g_clear_error(&error);
	} else {
		siril_log_color_message(_("Cannot create catalogue file %s (generic error)\n"), "red", filepath);
	}
	g_free(buffer);
	if (output_stream)
		g_object_unref(output_stream);
	if (file) {
		if (remove_file)
			if (g_unlink(g_file_peek_path(file)))
				siril_debug_print(("Cannot delete catalogue file %s\n"), filepath);
		g_object_unref(file);
	}
	if (filepath)
		g_free(filepath);
	return NULL;
}

/* This function is the main interface to collect an online catalogue
   It sends a conesearch around given center, within given radius and for stars below limit_mag
   Internally, it uses download_catalog to search cache and download catalog as required
   The cache folder (named download_cache) stores all downloaded queries in the form
   of csv files, named as 'cat-cat_index-ra-dec-radius[-mag].csv' or
   'cat-cat_index-ra-dec-radius-date-obscode.csv' for solar syatem queries (IMCCE)
   It fills the siril_catalogue given in input
   Returns the number of stars fetched, -1 if successful but empty, 0 otherwise
*/
int siril_catalog_get_stars_from_online_catalogues(siril_catalogue *siril_cat) {
	if (!siril_cat)
		return 0;
	if (siril_cat->cat_index >= CAT_AN_MESSIER) {
		siril_debug_print("Online cat query - Should not happen\n");
		return 0;
	}

	if (siril_cat->cat_index == CAT_REMOTE_GAIA_XPSAMP) {
		uint32_t nb_stars;
		double ra_mult = siril_catalog_ra_multiplier(siril_cat->cat_index);
		double dec_mult = siril_catalog_dec_multiplier(siril_cat->cat_index);
		SourceEntryXPsamp *stars = NULL;
		if (get_raw_stars_from_remote_gaia_xpsampled_catalogue(siril_cat->center_ra, siril_cat->center_dec, siril_cat->radius, siril_cat->limitmag, &stars, &nb_stars, &siril_cat->epoch))
			return 0;
		siril_cat->nbitems = (int)nb_stars;
		siril_cat->nbincluded = (int)nb_stars;
		siril_cat->cat_items = calloc(siril_cat->nbitems, sizeof(cat_item));
		for (int i = 0; i < siril_cat->nbitems; i++) {
			siril_cat->cat_items[i].xp_sampled = malloc(XPSAMPLED_LEN * sizeof(double));
			siril_cat->cat_items[i].ra = (double)stars[i].ra_scaled * ra_mult;
			siril_cat->cat_items[i].dec = (double)stars[i].dec_scaled * dec_mult;
			siril_cat->cat_items[i].pmra = (double)stars[i].dra_scaled;
			siril_cat->cat_items[i].pmdec = (double)stars[i].ddec_scaled;
			siril_cat->cat_items[i].mag = (float)stars[i].mag_scaled * 0.001;
			float powexp = pow(10.f, stars[i].fexpo);
			for (int j = 0 ; j < XPSAMPLED_LEN ; j++) {
				float d = half_to_float(stars[i].flux[j]);
				siril_cat->cat_items[i].xp_sampled[j] = d / powexp;
			}
			siril_cat->cat_items[i].included = TRUE;
		}
		free(stars);
		if (!siril_cat->nbitems)
			return -1;
		return siril_cat->nbitems;
	}

	if (siril_cat->cat_index == CAT_REMOTE_GAIA_XPCTS) {
		uint32_t nb_stars;
		double ra_mult = siril_catalog_ra_multiplier(siril_cat->cat_index);
		double dec_mult = siril_catalog_dec_multiplier(siril_cat->cat_index);
		SourceEntryXPcts *stars = NULL;
		if (get_raw_stars_from_remote_gaia_xpcontinuous_catalogue(siril_cat->center_ra, siril_cat->center_dec, siril_cat->radius, siril_cat->limitmag, &stars, &nb_stars, &siril_cat->epoch))
			return 0;
		siril_cat->nbitems = (int)nb_stars;
		siril_cat->nbincluded = (int)nb_stars;
		siril_cat->cat_items = calloc(siril_cat->nbitems, sizeof(cat_item));
		for (int i = 0; i < siril_cat->nbitems; i++) {
			siril_cat->cat_items[i].xp_sampled = malloc(XPSAMPLED_LEN * sizeof(double));
			siril_cat->cat_items[i].ra = (double)stars[i].ra_scaled * ra_mult;
			siril_cat->cat_items[i].dec = (double)stars[i].dec_scaled * dec_mult;
			siril_cat->cat_items[i].pmra = (double)stars[i].dra_scaled;
			siril_cat->cat_items[i].pmdec = (double)stars[i].ddec_scaled;
			siril_cat->cat_items[i].mag = (float)stars[i].mag_scaled * 0.001;
			/* Reconstruct xp_sampled flux from continuous coefficients
			 * (Gaia DR4: 51 BP + 55 RP) via the baked external-calibration
			 * design matrices, after the DR4 input coefficient correction. */
			xpcts_to_xpsampled(&stars[i], 0 /* full bases */, siril_cat->cat_items[i].xp_sampled);
			siril_cat->cat_items[i].included = TRUE;
		}
		free(stars);
		if (!siril_cat->nbitems)
			return -1;
		return siril_cat->nbitems;
	}

	gchar *catfile = download_catalog(siril_cat);
	if (!catfile)
		return 0;
	int retval = siril_catalog_load_from_file(siril_cat, catfile);
	if (!retval)
		return siril_cat->nbitems;
	if (retval == -1)
		return -1; // empty but not failed
	return 0;
}
