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

#include <errno.h>
#include <ctype.h>
#include <dirent.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#include <glib.h>
#include <gsl/gsl_histogram.h>
#ifdef _WIN32
#include <windows.h>
#include <tchar.h>
#endif
#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#include "core/arithm.h"
#include "core/cut.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/initfile.h"
#include "core/masks.h"
#include "core/op_descriptors.h"
#include "core/OS_utils.h"
#include "core/preprocess.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/sequence_filtering.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_date.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "core/siril_update.h"
#include "core/undo.h"
#include "drizzle/cdrizzleutil.h"
#include "filters/synthstar.h"
#include "io/annotation_catalogues.h"
#include "io/Astro-TIFF.h"
#include "io/conversion.h"
#include "io/fits_keywords.h"
#include "io/FITS_symlink.h"
#include "io/gps_parser.h"
#include "io/image_format_fits.h"
#include "io/local_catalogues.h"
#include "io/path_parse.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_catalogues.h"
#include "io/siril_pythonmodule.h"

#include "yyjson.h"
/* gui_calls.h removed: all former direct calls now route through gui_iface */
#include "algos/astrometry_solver.h"
#include "algos/background_extraction.h"
#include "algos/ccd-inspector.h"
#include "algos/colors.h"
#include "algos/comparison_stars.h"
#include "algos/Def_Wavelet.h"
#include "algos/demosaicing.h"
#include "algos/extraction.h"
#include "algos/fix_xtrans_af.h"
#include "algos/geometry.h"
#include "algos/noise.h"
#include "algos/photometric_cc.h"
#include "algos/PSF.h"
#include "algos/quality.h"
#include "algos/siril_wcs.h"
#include "algos/sorting.h"
#include "algos/spcc.h"
#include "algos/star_finder.h"
#include "algos/statistics.h"
#include "algos/streaks.h"
#include "compositing/align_rgb.h"
#include "compositing/hdr.h"
#include "core/command.h"
#include "core/command_line_processor.h"
#include "core/command_list.h"
#include "core/nde/nde_composite.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_duplicate.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "filters/asinh.h"
#include "filters/banding.h"
#include "filters/clahe.h"
#include "filters/cosmetic_correction.h"
#include "filters/deconvolution/deconvolution.h"
#include "filters/epf.h"
#include "filters/fft.h"
#include "filters/ght.h"
#include "filters/linear_match.h"
#include "filters/median.h"
#include "filters/mtf.h"
#include "filters/nlbayes/call_nlbayes.h"
#include "filters/rgradient.h"
#include "filters/saturation.h"
#include "filters/scnr.h"
#include "filters/unpurple.h"
#include "filters/wavelets.h"
#include "io/healpix/healpix_cat.h"
#include "io/healpix/healpix_image.h"
#include "io/image_format_flis.h"
#include "livestacking/livestacking.h"
#include "pixelMath/pixel_math_runner.h"
#include "registration/flis_register.h"
#include "registration/mpp.h"
#include "registration/mpp/mpp_ap.h"
#include "registration/mpp/mpp_config.h"
#include "registration/mpp/mpp_shift.h"
#include "registration/mpp/mpp_sidecar.h"
#include "registration/registration.h"
#include "stacking/stacking.h"
#include "stacking/sum.h"

/* The op_descriptors for command.c's ops are declared in core/op_descriptors.h
 * (included above) and defined at the end of this file, after their static
 * hook functions. */

/* Shared NDE serializer for paramless ops (stretch.log, arith.neg,
 * color.grey_flat, cfa.fix_xtrans): the hook takes no user parameters and is a
 * pure function of the input pixels.  serialize emits an empty blob; the
 * generic paramless deserializer returns a minimal destructor-first heap struct
 * so replay has a valid (freeable) user pointer, even though the hook ignores
 * it.  Any blob (including "") is accepted; only a newer format version fails,
 * which is the version-gated wrapper's job. */
struct paramless_data { destructor destroy_fn; };

static gchar *paramless_serialize(gconstpointer user) {
	(void)user;
	GString *kv = nde_kv_start();
	return nde_kv_end(kv);   /* "" */
}

static gpointer paramless_deserialize_v1(const gchar *blob, int version) {
	if (version > 1)
		return NULL;
	(void)blob;   /* no keys required — any blob (incl. "") is accepted */
	struct paramless_data *d = calloc(1, sizeof(*d));
	if (d)
		d->destroy_fn = free;
	return d;
}

#define PRINT_DEPRECATED_WARNING(__new_function__) siril_log_error(_("This command is deprecated: %s should be used instead.\n"), __new_function__)
#define PRINT_DEPRECATED_OPTION_WARNING(__option__, __new_function__) siril_log_error(_("The %s option is deprecated: %s should be used instead.\n"), __option__, __new_function__)

/* process_command functions take the number of arguments (like argc) as
 * parameter and will be able to access the equivalent of argv with `word'
 * they return CMD_OK on success
 */

char *(*command_words(void))[MAX_COMMAND_WORDS] {
	static _Thread_local char *words[MAX_COMMAND_WORDS];
	return &words;
}

// Returns TRUE if the sequence does not contain CFA images
// Otherwise, returns FALSE and prints a warning
static gboolean sequence_cfa_warning_check(sequence* seq) {
	gboolean retval;
	fits tmpfit = { 0 };
	if (seq_read_frame_metadata(seq, sequence_find_refimage(seq), &tmpfit)) {
		return TRUE; // something has gone wrong but we will not highlight it here, the error will be detected and dealt with later
	}
	gboolean mono = (tmpfit.naxes[2] == 1);
	gboolean cfa = (tmpfit.keywords.bayer_pattern[0] != '\0');
	clearfits(&tmpfit);
	if (mono && cfa) {
		gui_iface.switch_to_tab(OUTPUT_LOGS);
		siril_log_warning(_("Warning: sequence contains undebayered CFA images. Applying a sequence function not intended for this kind of image. This is likely to give poor results: check your intended workflow.\n"));
		retval = FALSE;
	} else {
		retval = TRUE;
	}
	return retval;
}

// Returns TRUE if gfit does not contain a CFA image
// Otherwise, returns FALSE and prints a warning
gboolean image_cfa_warning_check() {
	gboolean retval;
	if (gfit->naxes[2] == 1 && gfit->keywords.bayer_pattern[0] != '\0') {
		gui_iface.switch_to_tab(OUTPUT_LOGS);
		siril_log_warning(_("Warning: an undebayered CFA image is loaded. Applying an image function not intended for this kind of image. This is likely to give poor results: check your intended workflow.\n"));
		retval = FALSE;
	} else {
		retval = TRUE;
	}
	return retval;
}

int process_load(int nb){
	long maxpath = get_pathmax();
	char filename[maxpath];
	size_t len = strlen(word[1]);
	strncpy(filename, word[1], maxpath - 1);
	filename[maxpath - 1] = '\0';
	for (int i = 1; i < nb - 1; ++i) {
		strncat(filename, " ", maxpath - 1 - len);
		len += 1;
		strncat(filename, word[i + 1], len);
	}
	expand_home_in_filename(filename, maxpath);

	int retval = open_single_image(filename);
	gui_iface.launch_clipboard_survey();
	return (retval == 0) ? CMD_OK : CMD_FILE_NOT_FOUND;
}

int process_load_seq(int nb) {
	close_sequence(FALSE);
	close_single_image();

	// Load the sequence into com.seq
	set_seq(word[1]);
	if (com.seq.seqname) {
		siril_log_debug("Sequence loaded ok\n");
		return CMD_OK;
	} else {
		return CMD_GENERIC_ERROR;
	}
}

int process_dumpheader(int nb) {
	if (!gfit->header || gfit->header[0] == '\0') {
		siril_log_message(_("Currently loaded image has no FITS header\n"));
	} else {
		siril_log_message(_("=FITS header for currently loaded image=\n"));
		char *header = strdup(gfit->header);
		log_several_lines(header);
		free(header);
	}
	return CMD_OK;
}

int process_seq_clean(int nb) {
	gboolean cleanreg = FALSE, cleanstat = FALSE, cleansel = FALSE, cleanmpp = FALSE;

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	if (nb > 2) {
		for (int i = 2; i < nb; i++) {
			if (word[i]) {
				if (!strcmp(word[i], "-reg")) {
					cleanreg = TRUE;
				}
				else if (!strcmp(word[i], "-stat")) {
					cleanstat = TRUE;
				}
				else if (!strcmp(word[i], "-sel")) {
					cleansel = TRUE;
				}
				else if (!strcmp(word[i], "-mpp")) {
					cleanmpp = TRUE;
				}
				else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					return CMD_ARG_ERROR;
				}
			}
		}
	} else {
		cleanreg = TRUE;
		cleanstat = TRUE;
		cleansel = TRUE;
		cleanmpp = TRUE;
	}

	clean_sequence(seq, cleanreg, cleanstat, cleansel, cleanmpp);
	if (check_seq_is_comseq(seq)) {
		if (cleanmpp) {
			/* The sidecar is gone — forget any in-memory Stage-A run so the
			 * AP overlay and a later Multipoint stack don't use stale data
			 * (mirrors the Clean Sequence GUI button). */
			mpp_clear_cached_run();
			gui_iface.redraw_image_async(REDRAW_OVERLAY);
		}
		fix_selnum(&com.seq, FALSE);
		gui_iface.update_stack_interface(TRUE);
		gui_iface.update_reg_interface(FALSE);
		gui_iface.adjust_sellabel();
		gui_iface.set_layers_for_registration();
		gui_iface.update_seqlist(get_registration_layer(&com.seq));
		gui_iface.draw_plot();
	} else {
		free_sequence(seq, TRUE);
	}
	return CMD_OK;
}

int process_satu(int nb) {
	gboolean mask_aware = FALSE;
	const char *num_args[3] = { NULL, NULL, NULL };
	int num_index = 0;
	gchar *end;

	/* Scan arguments (order-independent for -mask) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (num_index < 3) {
			num_args[num_index++] = word[i];
		} else {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	/* coeff (required) */
	if (num_index < 1) {
		siril_log_message(_("Missing saturation coefficient\n"));
		return CMD_ARG_ERROR;
	}

	double coeff = g_ascii_strtod(num_args[0], &end);
	if (end == num_args[0]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[0]);
		return CMD_ARG_ERROR;
	}

	/* background_factor (optional) */
	double background_factor = 1.0;
	if (num_index > 1) {
		background_factor = g_ascii_strtod(num_args[1], &end);
		if (end == num_args[1]) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[1]);
			return CMD_ARG_ERROR;
		}
	}

	/* satu_hue_type (optional) */
	int satu_hue_type = 6;
	if (num_index > 2) {
		satu_hue_type = g_ascii_strtoull(num_args[2], &end, 10);
		if (end == num_args[2] || satu_hue_type > 6) {
			siril_log_message(_("Hue range must be [0, 6]\n"));
			return CMD_ARG_ERROR;
		}
	}

	/* Allocate parameters */
	saturation_params *params = calloc(1, sizeof(saturation_params));
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->free = free; // Destructor
	params->coeff = coeff;
	params->background_factor = background_factor;
	satu_set_hues_from_types(params, satu_hue_type);
	if (op_descriptor_refuses(&op_desc_saturation, params)) {
		free(params);
		return CMD_ARG_ERROR;
	}

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_saturation;
	args->idle_function = NULL; // Synchronous execution
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = FALSE;
	args->user = params;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	/* Run synchronously */
	gui_iface.set_busy(TRUE);
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	/* Read the result from the worker's cached return value, not from args:
	 * generic_image_worker frees args via a synchronous completion idle before
	 * start_in_new_thread returns (see the note in process_asinh), so
	 * args->retval would be a use-after-free. */
	int retval = GPOINTER_TO_INT(waiting_for_thread());

	if (retval != 0) {
		siril_log_error(_("Saturation enhancement failed\n"));
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_save(int nb){
	if (nde_history_edit_refuses_op(_("Saving")))
		return CMD_GENERIC_ERROR;
	gchar *filename = g_strdup(word[1]);
	int status, retval;

	gfit->checksum = FALSE;
	/* Format: the default follows the document (flis_save_proposes_flis);
	 * -flis and -fits override it. */
	gboolean force_flis = FALSE, force_fits = FALSE;
	for (int i = 2; i < nb; i++) {
		if (!word[i] || !*word[i])
			continue;
		if (!g_strcmp0(word[i], "-chksum")) {
			gfit->checksum = TRUE;
		} else if (!g_strcmp0(word[i], "-flis")) {
			force_flis = TRUE;
		} else if (!g_strcmp0(word[i], "-fits")) {
			force_fits = TRUE;
		} else if (word[i][0] == '-') {	// ignored before, so scripts may have some
			siril_log_warning(_("save: the unknown option '%s' has no effect\n"), word[i]);
		} else {
			siril_log_error(_("save: unknown argument '%s'\n"), word[i]);
			g_free(filename);
			return CMD_ARG_ERROR;
		}
	}
	if (force_flis && force_fits) {
		siril_log_error(_("save: -flis and -fits are mutually exclusive\n"));
		g_free(filename);
		return CMD_ARG_ERROR;
	}
	if (force_flis && !single_image_is_loaded()) {
		siril_log_error(_("save: -flis needs a single image, not a sequence frame\n"));
		g_free(filename);
		return CMD_ARG_ERROR;
	}

	if (!com.script) {
		int ilo = 0, ihi = 0xFFFF;
		gui_iface.get_display_lo_hi(&ilo, &ihi);
		gfit->keywords.lo = (WORD)ilo;
		gfit->keywords.hi = (WORD)ihi;
	}

	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		/* Same rule as the GUI save paths: FLIS when the document is layered
		 * or has a mask, a standard FITS image otherwise,
		 * unless -flis / -fits says differently.  A standard FITS save of
		 * a layered document writes a flattened copy and leaves the
		 * document layered. */
		if (single_image_is_loaded()) {
			const gboolean as_flis = force_flis
					|| (!force_fits && flis_save_proposes_flis());
			if (as_flis && !force_flis && !is_current_image_flis())
				siril_log_message(_("The image has a mask, which a standard FITS image cannot store: "
							"saving it as a FLIS layered image. Clear the mask or use -fits to avoid it.\n"));
			retval = flis_save_document(savename, as_flis) ? CMD_GENERIC_ERROR : CMD_OK;
		} else {
			retval = savefits(savename, gfit) ? CMD_GENERIC_ERROR : CMD_OK;
		}
		gui_iface.set_busy(FALSE);
	}
	if (com.uniq && !com.headless) {
		gui_iface.display_filename();
		gui_iface.adjust_sellabel();
	}
	gui_iface.on_precision_changed();

	g_free(filename);
	g_free(savename);
	return retval;
}

int process_savebmp(int nb){
	gchar *filename = g_strdup_printf("%s.bmp", word[1]);
	int status, retval;
	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		fits *image = flis_export_image_new();
		retval = !image || savebmp(savename, image) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	g_free(filename);
	g_free(savename);
	return retval;
}

int process_synthstar(int nb) {
	image_cfa_warning_check();
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_synthstar;
	args->user = new_synthstar_data();  /* stashes the effective star list for NDE replay */
	args->verbose = TRUE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_unclip(int nb) {
	image_cfa_warning_check();
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_unclip;
	args->user = new_synthstar_data();  /* records the detection conf for NDE replay */
	args->verbose = TRUE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

gchar *denoise_log_hook(gpointer p, log_hook_detail detail) {
	denoise_args *args = (denoise_args *) p;

	GString *gs = g_string_new(NULL);

	/* Base message */
	g_string_append_printf(gs, _("NL-Bayes denoise (mod=%.3f"), args->modulation);

	/* Optional DA3D / SOS / VST info */
	if (args->da3d) {
		g_string_append(gs, _(", DA3D enabled"));
	} else if (args->sos > 1) {
		g_string_append_printf(gs, _(", SOS enabled (iters=%d, rho=%.3f)"),
							args->sos, args->rho);
	} else if (args->do_anscombe) {
		g_string_append(gs, _(", VST enabled"));
	}

	/* Optional CC info */
	if (args->do_cosme) {
		g_string_append(gs, _(", CC enabled)"));
	} else {
		g_string_append(gs, _(")"));
	}

	/* Convert to gchar* */
	gchar *result = g_strdup(gs->str);
	g_string_free(gs, TRUE);

	return result;  /* caller must g_free() */
}

/*****************************************************************************
 *      D E N O I S E   A L L O C A T O R   A N D   D E S T R U C T O R     *
 ****************************************************************************/

/* Allocator for denoise_args */
struct denoise_args *new_denoise_args() {
	struct denoise_args *args = calloc(1, sizeof(struct denoise_args));
	if (args) {
		args->destroy_fn = free_denoise_args;
		// Set default values
		args->modulation = 1.0f;
		args->sos = 1;
		args->rho = 0.2f;
		args->da3d = 0;
		args->do_anscombe = FALSE;
		args->do_cosme = TRUE;
		args->suppress_artefacts = FALSE;
		args->tiles = com.max_thread;
		args->previewing = FALSE;
	}
	return args;
}

/* Destructor for denoise_args */
void free_denoise_args(void *ptr) {
	struct denoise_args *args = (struct denoise_args *)ptr;
	if (!args)
		return;
	free(ptr);
}

/*****************************************************************************
 *      D E N O I S E   P R O C E S S I N G   H O O K                       *
 ****************************************************************************/

/* The actual denoising processing hook */
int denoise_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct denoise_args *params = (struct denoise_args *)args->user;
	if (!params) {
		siril_log_error(_("Denoising failed: invalid parameters\n"));
		return 1;
	}

	// Update fit pointer to the one being processed
	params->fit = fit;

	// Log what we're doing (only if verbose)
	if (args->verbose) {
		if (params->do_anscombe)
			siril_log_message(_("Applying generalised Anscombe variance stabilising transform.\n"));
		if (params->da3d)
			siril_log_message(_("Carrying out final stage DA3D denoising.\n"));
		if (params->sos > 1)
			siril_log_message(_("Performing %d SOS iterations with rho=%.2f.\n"), params->sos, params->rho);
		siril_log_message(_("Cosmetic correction: %s, Suppress artefacts: %s\n"),
		                  params->do_cosme ? _("enabled") : _("disabled"),
		                  params->suppress_artefacts ? _("enabled") : _("disabled"));
	}

	int retval = 0;

	/* Cosmetic correction runs first, in place on the work buffer. */
	if (params->do_cosme)
		denoise_hook_cosmetic(fit);

	/* Artefact suppression: denoise each colour channel independently (as a
	 * mono image) so NL-Bayes cannot introduce cross-channel colour artefacts.
	 * Operates on `fit` — the worker's private buffer on the swap path — so it
	 * must be gated on the channel count, never on the legacy `fit == gfit`
	 * guard, which is always false here and silently disabled the feature. */
	if (params->suppress_artefacts && fit->naxes[2] == 3) {
		fits *loop = NULL;
		if (new_fit_image(&loop, fit->rx, fit->ry, 1, fit->type)) {
			retval = 1;
		} else {
			const size_t npixels = fit->naxes[0] * fit->naxes[1];
			if (fit->type == DATA_FLOAT) {
				for (size_t i = 0; i < 3 && retval == 0; i++) {
					memcpy(loop->fdata, fit->fpdata[i], npixels * sizeof(float));
					retval = do_nlbayes(loop, params->modulation, params->sos,
					                    params->da3d, params->rho, params->do_anscombe, params->tiles);
					memcpy(fit->fpdata[i], loop->fdata, npixels * sizeof(float));
				}
			} else {
				for (size_t i = 0; i < 3 && retval == 0; i++) {
					memcpy(loop->data, fit->pdata[i], npixels * sizeof(WORD));
					retval = do_nlbayes(loop, params->modulation, params->sos,
					                    params->da3d, params->rho, params->do_anscombe, params->tiles);
					memcpy(fit->pdata[i], loop->data, npixels * sizeof(WORD));
				}
			}
			clearfits(loop);
			free(loop);   /* clearfits frees the buffers; the struct is heap-allocated */
		}
	} else {
		retval = do_nlbayes(fit, params->modulation, params->sos, params->da3d,
		                    params->rho, params->do_anscombe, params->tiles);
	}

	if (retval != 0 && args->verbose) {
		siril_log_error(_("NL-Bayes denoising failed.\n"));
	}

	return retval;
}

/* NDE serializers for filters.denoise.  The hook reads modulation, sos, da3d,
 * rho, do_anscombe, do_cosme and suppress_artefacts; fit and previewing are
 * runtime context and are skipped. */
static gchar *denoise_serialize(gconstpointer user) {
	const struct denoise_args *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "modulation", d->modulation);
	nde_kv_add_int(kv, "sos", d->sos);
	nde_kv_add_int(kv, "da3d", d->da3d);
	nde_kv_add_float(kv, "rho", d->rho);
	nde_kv_add_bool(kv, "do_anscombe", d->do_anscombe);
	nde_kv_add_bool(kv, "do_cosme", d->do_cosme);
	nde_kv_add_bool(kv, "suppress_artefacts", d->suppress_artefacts);
	nde_kv_add_int(kv, "tiles", d->tiles);
	return nde_kv_end(kv);
}

static gpointer denoise_deserialize(const gchar *blob, int version) {
	if (version > op_desc_denoise.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float modulation, rho;
	gint64 sos, da3d;
	gboolean do_anscombe, do_cosme, suppress_artefacts;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "modulation", &modulation) &&
	                   nde_kv_get_int(kv, "sos", &sos) &&
	                   nde_kv_get_int(kv, "da3d", &da3d) &&
	                   nde_kv_get_float(kv, "rho", &rho) &&
	                   nde_kv_get_bool(kv, "do_anscombe", &do_anscombe) &&
	                   nde_kv_get_bool(kv, "do_cosme", &do_cosme) &&
	                   nde_kv_get_bool(kv, "suppress_artefacts", &suppress_artefacts));
	struct denoise_args *d = new_denoise_args();
	if (d) {
		d->modulation = modulation;
		d->sos = (unsigned int)sos;
		d->da3d = (int)da3d;
		d->rho = rho;
		d->do_anscombe = do_anscombe;
		d->do_cosme = do_cosme;
		d->suppress_artefacts = suppress_artefacts;
		gint64 tiles = 0;	/* absent in older histories */
		nde_kv_get_int(kv, "tiles", &tiles);
		d->tiles = (int)tiles;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *denoise_check(gconstpointer user) {
	const struct denoise_args *d = user;
	if (!(d->modulation > 0.f && d->modulation <= 1.f))
		return g_strdup(_("Error: modulation must be > 0.0 and <= 1.0."));
	if (!(d->rho > 0.f && d->rho < 1.f))
		return g_strdup(_("Error in rho parameter: must be strictly > 0 and < 1, aborting."));
	if (d->sos < 1 || d->sos > 1000)
		return g_strdup(_("The number of SOS iterations must be in the range [1, 1000]."));
	if (d->tiles < 0 || d->tiles > 1024)
		return g_strdup(_("The number of tiles must be in the range [1, 1024], or 0 for one per thread."));
	if (d->do_anscombe && (d->sos != 1 || d->da3d))
		return g_strdup(_("Error: will not carry out DA3D or SOS iterations with Anscombe transform VST selected. Aborting."));
	return NULL;
}

/*****************************************************************************
 *      C O M M A N D   P R O C E S S I N G                                 *
 ****************************************************************************/

int process_denoise(int nb) {
	gui_iface.set_busy(TRUE);

	gboolean mask_aware = FALSE;

	// Allocate parameters
	struct denoise_args *params = new_denoise_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		gui_iface.set_busy(FALSE);
		return CMD_ALLOC_ERROR;
	}

	// Scan arguments (order-independent)
	for (int i = 1; i < nb; i++) {
		char *arg = word[i], *end;
		if (!arg)
			continue;

		if (!g_strcmp0(arg, "-mask")) {
			mask_aware = TRUE;
		}
		else if (g_str_has_prefix(arg, "-vst")) {
			params->do_anscombe = TRUE;
		}
		else if (g_str_has_prefix(arg, "-da3d")) {
			params->da3d = 1;
		}
		else if (g_str_has_prefix(arg, "-indep")) {
			params->suppress_artefacts = TRUE;
		}
		else if (g_str_has_prefix(arg, "-nocosmetic")) {
			params->do_cosme = FALSE;
		}
		else if (g_str_has_prefix(arg, "-mod=")) {
			arg += 5;
			float mod = (float) g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[i]);
				free_denoise_args(params);
				gui_iface.set_busy(FALSE);
				return CMD_ARG_ERROR;
			}
			params->modulation = mod;
		}
		else if (g_str_has_prefix(arg, "-rho=")) {
			arg += 5;
			float rho = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[i]);
				free_denoise_args(params);
				gui_iface.set_busy(FALSE);
				return CMD_ARG_ERROR;
			}
			params->rho = rho;
		}
		else if (g_str_has_prefix(arg, "-sos=")) {
			arg += 5;
			unsigned sos = (unsigned) g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Error parsing SOS iterations.\n"));
				free_denoise_args(params);
				gui_iface.set_busy(FALSE);
				return CMD_ARG_ERROR;
			} else if (sos < 1) {
				siril_log_message(_("Note: SOS iterations < 1. Defaulting to 1.\n"));
				sos = 1;
			} else if (sos > 10) {
				siril_log_message(_("Note: high number of SOS iterations. Processing time may be lengthy...\n"));
			}
			params->sos = sos;
		}
		else {
			siril_log_message(_("Unknown argument %s\n"), arg);
			free_denoise_args(params);
			gui_iface.set_busy(FALSE);
			return CMD_ARG_ERROR;
		}
	}

	// Validate parameter combinations
	if (op_descriptor_refuses(&op_desc_denoise, params)) {
		free_denoise_args(params);
		gui_iface.set_busy(FALSE);
		return CMD_ARG_ERROR;
	}

	if (params->do_anscombe)
		siril_log_message(_("Will apply generalised Anscombe variance stabilising transform.\n"));

	if (params->da3d) {
		siril_log_message(_("Will carry out final stage DA3D denoising.\n"));
		if (params->sos != 1) {
			siril_log_message(_("Will not carry out both DA3D and SOS. SOS iterations set to 1.\n"));
			params->sos = 1;
		}
	}

	image_cfa_warning_check();

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_denoise_args(params);
		gui_iface.set_busy(FALSE);
		return CMD_ALLOC_ERROR;
	}

	// Set up generic_img_args
	args->fit = gfit;
	args->op = &op_desc_denoise;
	args->idle_function = denoise_apply_idle;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;
	args->mask_aware = mask_aware;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	gui_iface.set_busy(FALSE);

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

#ifdef HAVE_LIBJPEG
int process_savejpg(int nb){
	int quality = 100;

	if (nb == 3) {
		gchar *end;
		quality = g_ascii_strtoull(word[2], &end, 10);
		if (end == word[2] || quality < 10 || quality > 100) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
			return CMD_ARG_ERROR;
		}
	}

	gchar *filename = g_strdup_printf("%s.jpg", word[1]);
	int status, retval;
	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		fits *image = flis_export_image_new();
		retval = !image || savejpg(savename, image, quality, TRUE) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	g_free(filename);
	g_free(savename);
	return retval;
}
#endif

/* Whether @text is a number from @min to @max.  Tells it to the user if not; @what
 * is the argument as it was typed. */
static gboolean number_in_range(const char *text, const char *what, double min, double max, double *value) {
	gchar *end;
	*value = g_ascii_strtod(text, &end);
	if (end != text && *value >= min && *value <= max)	/* not for nan */
		return TRUE;
	siril_log_error(_("Invalid argument %s: it must be a number from %g to %g.\n"), what, min, max);
	return FALSE;
}

#ifdef HAVE_LIBJXL
int process_savejxl(int nb){
	int effort = 7;
	double quality = 94.0;
	gboolean force_8bit = FALSE;
	for (int i = 2; i < nb; i++) {
		char *arg = word[i], *end;
		if (!word[i])
			break;
		if (g_str_has_prefix(arg, "-8bit")) {
			force_8bit = TRUE;
		}
		else if (g_str_has_prefix(arg, "-quality=")) {
			arg += 9;
			quality = g_ascii_strtod(arg, &end);
			if (!(quality > 0.0 && quality <= 100.0)) {
				siril_log_error(_("Error: quality must be >= 0.0 and <= 100.0.\n"));
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-effort=")) {
			arg += 8;
			effort = (int) g_ascii_strtod(arg, &end);
			if (effort < 1.0 || effort > 9.0) {
				siril_log_error(_("Error: effort must be an integer between 1 and 9.\n"));
				return CMD_ARG_ERROR;
			}
		}
	}

	gchar *filename = g_strdup_printf("%s.jxl", word[1]);
	int status, retval = CMD_OK;
	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		fits *image = flis_export_image_new();
		retval = !image || savejxl(savename, image, effort, quality, force_8bit) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	g_free(filename);
	g_free(savename);
	return retval;
}
#endif

#ifdef HAVE_LIBPNG
int process_savepng(int nb){
	gchar *filename = g_strdup_printf("%s.png", word[1]);
	int status, retval;
	gchar *savename =update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		uint32_t bytes_per_sample = gfit->orig_bitpix != BYTE_IMG ? 2 : 1;
		fits *image = flis_export_image_new();
		retval = !image || savepng(savename, image, bytes_per_sample, image->naxes[2] == 3) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	g_free(filename);
	g_free(savename);
	return retval;
}
#endif

#ifdef HAVE_LIBTIFF
int process_savetif(int nb){
	uint16_t bitspersample = 16;
	gboolean tiff_compression = FALSE;
	gchar *astro_tiff = NULL;

	if (strcasecmp(word[0], "savetif8") == 0)
		bitspersample = 8;
	else if (strcasecmp(word[0], "savetif32") == 0)
		bitspersample = 32;

	for (int i = 2; i < nb; i++) {
		if (word[i] && !g_strcmp0(word[i], "-astro")) {
			if (astro_tiff)
				g_free(astro_tiff);
			astro_tiff = AstroTiff_build_header(gfit);
		} else if (word[i] && !g_strcmp0(word[i], "-deflate")) {
			tiff_compression = TRUE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			if (astro_tiff)
				g_free(astro_tiff);
			return CMD_ARG_ERROR;
		}
	}

	gchar *filename = g_strdup_printf("%s.tif", word[1]);
	int status, retval;
	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		fits *image = flis_export_image_new();
		retval = !image || savetif(savename, image, bitspersample, astro_tiff, com.pref.copyright, tiff_compression, TRUE, TRUE) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	free(astro_tiff);
	g_free(filename);
	g_free(savename);
	return retval;
}
#endif

int process_savepnm(int nb){
	gchar *filename = g_strdup(word[1]);
	int status, retval;
	gchar *savename = update_header_and_parse(gfit, filename, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
	if (status > 0) {
		retval = CMD_GENERIC_ERROR;
	} else {
		gui_iface.set_busy(TRUE);
		fits *image = flis_export_image_new();
		retval = !image || saveNetPBM(savename, image) ? CMD_GENERIC_ERROR : CMD_OK;
		flis_export_image_free(image);
		gui_iface.set_busy(FALSE);
	}
	g_free(filename);
	g_free(savename);
	return retval;
}

static char* normalize_rebayerfilename(char *filename_buffer, const char *input, long int maxpath) {
	strncpy(filename_buffer, input, maxpath);
	filename_buffer[maxpath-1] = '\0';
	expand_home_in_filename(filename_buffer, maxpath);
	return filename_buffer;
}

struct rebayer_cmd_data {
	char *f_cfa0, *f_cfa1, *f_cfa2, *f_cfa3;
	sensor_pattern pattern;
};

static void free_rebayer_cmd_data(struct rebayer_cmd_data *data) {
	free(data->f_cfa0);
	free(data->f_cfa1);
	free(data->f_cfa2);
	free(data->f_cfa3);
	free(data);
}

static gpointer rebayer_cmd_worker(gpointer p) {
	struct rebayer_cmd_data *data = (struct rebayer_cmd_data *)p;
	fits c0 = { 0 }, c1 = { 0 }, c2 = { 0 }, c3 = { 0 };
	int retval = readfits_plain(data->f_cfa0, &c0, FALSE);
	retval += readfits_plain(data->f_cfa1, &c1, FALSE);
	retval += readfits_plain(data->f_cfa2, &c2, FALSE);
	retval += readfits_plain(data->f_cfa3, &c3, FALSE);
	if (retval) {
		siril_log_error(_("Error loading files!\n"));
		clearfits(&c0); clearfits(&c1); clearfits(&c2); clearfits(&c3);
		free_rebayer_cmd_data(data);
		siril_add_idle(end_generic, NULL);
		return GINT_TO_POINTER(1);
	}
	fits *out = merge_cfa(&c0, &c1, &c2, &c3, data->pattern);
	clearfits(&c0); clearfits(&c1); clearfits(&c2); clearfits(&c3);
	if (!out) {
		siril_log_error(_("Merge CFA failed.\n"));
		free_rebayer_cmd_data(data);
		siril_add_idle(end_generic, NULL);
		return GINT_TO_POINTER(1);
	}
	siril_log_message("Bayer pattern produced: 1 layer, %dx%d pixels\n", out->rx, out->ry);
	/* Quiesce the lazy-tile materialise pool before gfit's writer lock
	 * (writer-starvation protocol, gui_iface_impl.c).
	 *
	 * close_single_image() must stay OUTSIDE that lock: it takes the same
	 * non-recursive lock itself, inside free_image_data(), to clear gfit.
	 * Closing from within the locked region makes GLib refuse the nested
	 * acquisition — "Failed to get RW lock: Resource deadlock avoided" on
	 * glibc, a hard hang where the platform has no such check — after which
	 * the unlock paired with it releases the lock taken HERE, leaving the
	 * swap below running unguarded and the final unlock with nothing to
	 * release. */
	gui_iface.set_suppress_redraws(TRUE);
	close_single_image();
	fits *locked_fit = gfit;
	g_rw_lock_writer_lock(&locked_fit->rwlock);
	copyfits(out, gfit, CP_ALLOC | CP_COPYA | CP_FORMAT, -1);
	copy_fits_metadata(out, gfit);
	update_sampling_information(gfit, 0.5f);
	update_bayer_pattern_information(gfit, data->pattern);
	free_wcs(gfit);
	update_fits_header(gfit);
	g_rw_lock_writer_unlock(&locked_fit->rwlock);
	gui_iface.set_suppress_redraws(FALSE);
	clearfits(out);
	free(out);
	clear_stars_list(TRUE);
	com.seq.current = UNRELATED_IMAGE;
	if (!create_uniq_from_gfit(strdup(_("Unsaved Bayer pattern merge")), FALSE, "generated"))
		com.uniq->comment = strdup(_("Bayer pattern merge"));
	if (!com.script) {
		gui_iface.on_image_loaded();
	}
	free_rebayer_cmd_data(data);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(0);
}

int process_rebayer(int nb){
	long maxpath = get_pathmax();
	char filename[maxpath];
	sensor_pattern pattern = -1;
	if (nb < 5) {
		siril_log_error(_("Error, requires at least 4 arguments to specify the 4 files!\n"));
		return CMD_WRONG_N_ARG;
	}

	if (!strcmp(word[5], "RGGB")) {
		pattern = BAYER_FILTER_RGGB;
		siril_log_message(_("Reconstructing RGGB Bayer matrix.\n"));
	} else if (!strcmp(word[5], "BGGR")) {
		pattern = BAYER_FILTER_BGGR;
		siril_log_message(_("Reconstructing BGGR Bayer matrix.\n"));
	} else if (!strcmp(word[5], "GBRG")) {
		pattern = BAYER_FILTER_GBRG;
		siril_log_message(_("Reconstructing GBRG Bayer matrix.\n"));
	} else if (!strcmp(word[5], "GRBG")) {
		pattern = BAYER_FILTER_GRBG;
		siril_log_message(_("Reconstructing GRBG Bayer matrix.\n"));
	} else {
		siril_log_error(_("Invalid Bayer matrix specified!\n"));
		return CMD_ARG_ERROR;
	}

	struct rebayer_cmd_data *args = calloc(1, sizeof(struct rebayer_cmd_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->f_cfa0 = strdup(normalize_rebayerfilename(filename, word[1], maxpath));
	args->f_cfa1 = strdup(normalize_rebayerfilename(filename, word[2], maxpath));
	args->f_cfa2 = strdup(normalize_rebayerfilename(filename, word[3], maxpath));
	args->f_cfa3 = strdup(normalize_rebayerfilename(filename, word[4], maxpath));
	args->pattern = pattern;

	gui_iface.set_busy(TRUE);
	if (!start_in_new_thread(rebayer_cmd_worker, args)) {
		free_rebayer_cmd_data(args);
		gui_iface.set_busy(FALSE);
		return CMD_GENERIC_ERROR;
	}
	gui_iface.set_busy(FALSE);
	return CMD_OK;
}

int process_hdr(int nb) {
	struct hdr_args *args = calloc(1, sizeof(struct hdr_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	hdr_params_init(&args->params);
	for (int i = 1; i < nb; i++) {
		char *end = NULL;
		if (g_str_has_prefix(word[i], "-feather=")) {
			args->params.feather = (int) g_ascii_strtoll(word[i] + 9, &end, 10);
			if (end == word[i] + 9 || *end || args->params.feather < 0 || args->params.feather > 100) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				free_hdr_args(args);
				return CMD_ARG_ERROR;
			}
		} else if (word[i][0] == '-') {
			siril_log_error(_("Invalid argument %s\n"), word[i]);
			free_hdr_args(args);
			return CMD_ARG_ERROR;
		} else {
			image_type type;
			char *realname = NULL;
			long maxpath = get_pathmax();
			char name[maxpath];
			normalize_rebayerfilename(name, word[i], maxpath);
			if (stat_file(name, &type, &realname) || type != TYPEFITS) {
				siril_log_error(_("%s is not a FITS image\n"), name);
				free(realname);
				free_hdr_args(args);
				return CMD_FILE_NOT_FOUND;
			}
			/* readfits on a private fits would only see the 8-bit thumbnail */
			if (is_flis_file(realname)) {
				siril_log_error(_("%s is a FLIS file: HDR composition needs plain linear FITS images\n"), name);
				free(realname);
				free_hdr_args(args);
				return CMD_ARG_ERROR;
			}
			args->files = g_slist_append(args->files, g_strdup(realname));
			free(realname);
		}
	}
	if (g_slist_length(args->files) < 2) {
		siril_log_error(_("HDR composition needs at least two images\n"));
		free_hdr_args(args);
		return CMD_WRONG_N_ARG;
	}
	if (!start_in_new_thread(hdr_worker, args)) {
		free_hdr_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

// Structure to hold imoper-specific data
struct imoper_data {
	void (*destructor)(void *);  // Required as first member
	image_operator oper;
	char *filename;
	gboolean force_to_float;
};

// Destructor for imoper_data
static void free_imoper_data(void *data) {
	struct imoper_data *imoper = (struct imoper_data *)data;
	if (!imoper)
		return;
	free(imoper->filename);
	free(imoper);
}

/* NDE serializers (file operands).  imoper_image_hook
 * loads the operand from data->filename itself, so the serializer just PINS
 * that path (hash+size computed from the file at capture) and replay_pre only
 * VERIFIES it — no filesystem load here.  oper/force_to_float are POD. */
static gchar *imoper_serialize(gconstpointer user) {
	const struct imoper_data *d = user;
	GString *kv = nde_kv_start();
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "oper", d->oper);
	nde_kv_add_bool(kv, "force_to_float", d->force_to_float);
	nde_kv_add_operand(kv, d->filename);
	return nde_kv_end(kv);
}

static gpointer imoper_deserialize(const gchar *blob, int version) {
	if (version > op_desc_imoper.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 oper;
	gboolean force_to_float;
	const char *path = nde_kv_get_str(kv, "operand_path");
	/* records of older versions lack the operand keys → not
	 * replayable (they stay honestly Tier B-flagged at capture time). */
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "oper", &oper) &&
	                   nde_kv_get_bool(kv, "force_to_float", &force_to_float) &&
	                   path && *path);
	struct imoper_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free_imoper_data;
		d->oper = (image_operator)oper;
		d->force_to_float = force_to_float;
		d->filename = strdup(path);
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *imoper_check(gconstpointer user) {
	const struct imoper_data *d = user;
	if (d->oper < OPER_ADD || d->oper > OPER_DIV)
		return g_strdup(_("Unknown operation between two images."));
	return NULL;
}

/* replay_pre: the replay has checked the operand file (nde_operand_resolve); the hook
 * itself reads data->filename, so nothing is loaded here. */
static int imoper_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)user; (void)target;
	return nde_operand_get(kv) ? 0 : 1;
}

// Image processing hook for imoper
static int imoper_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct imoper_data *data = (struct imoper_data *)args->user;

	// Read the second image
	fits operand = { 0 };
	if (readfits(data->filename, &operand, NULL, data->force_to_float)) {
		siril_log_error(_("Failed to read operand image\n"));
		return 1;
	}

	// Perform the operation
	fits_match_8bit(fit, &operand);
	int retval = imoper(fit, &operand, data->oper, data->force_to_float);
	fits_clip_8bit(fit);

	clearfits(&operand);
	return retval;
}

static gchar* imoper_log_hook(gpointer p, log_hook_detail detail) {
	struct imoper_data *data = (struct imoper_data*) p;
	gchar *message = NULL;
	if (detail == SUMMARY) {
	switch (data->oper) {
		case OPER_ADD:
			message = g_strdup_printf(_("Image addition"));
			break;
		case OPER_SUB:
			message = g_strdup_printf(_("Image subtraction"));
			break;
		case OPER_MUL:
			message = g_strdup_printf(_("Image multiplication"));
			break;
		default:
			message = g_strdup_printf(_("Image division"));
	}	} else {
		switch (data->oper) {
			case OPER_ADD:
				message = g_strdup_printf(_("Image addition of %s"), data->filename);
				break;
			case OPER_SUB:
				message = g_strdup_printf(_("Image subtraction of %s"), data->filename);
				break;
			case OPER_MUL:
				message = g_strdup_printf(_("Image multiplication by %s"), data->filename);
				break;
			default:
				message = g_strdup_printf(_("Image division by %s"), data->filename);
		}
	}
	return message;
}

// Main command function
int process_imoper(int nb) {
	gboolean mask_aware = FALSE;
	const char *filename = NULL;

	/* Scan arguments (order-independent) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!filename) {
			filename = word[i];
		} else {
			siril_log_error(_("Invalid argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (!filename) {
		siril_log_error(_("Missing operand image filename\n"));
		return CMD_ARG_ERROR;
	}

	image_operator oper;
	switch (word[0][1]) {
		case 'a':
		case 'A':
			oper = OPER_ADD;
			break;
		case 's':
		case 'S':
			oper = OPER_SUB;
			break;
		case 'm':
		case 'M':
			oper = OPER_MUL;
			break;
		case 'd':
		case 'D':
			oper = OPER_DIV;
			break;
		default:
			siril_log_error(_("Could not understand the requested operator\n"));
			return CMD_ARG_ERROR;
	}

	/* Allocate and initialize user data */
	struct imoper_data *imoper = calloc(1, sizeof(struct imoper_data));
	if (!imoper) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	imoper->destructor = free_imoper_data;
	imoper->oper = oper;
	imoper->filename = strdup(filename);
	imoper->force_to_float = !com.pref.force_16bit;

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free_imoper_data(imoper);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_imoper;
	args->idle_function = NULL;  // Use default
	switch (oper) {
		case OPER_ADD:
			args->description = _("Image addition");
			break;
		case OPER_SUB:
			args->description = _("Image subtraction");
			break;
		case OPER_MUL:
			args->description = _("Image multiplication");
			break;
		default:
			args->description = _("Image division");
	}
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;  // This command modifies gfit
	args->command = TRUE; // calling as command, not from GUI
	args->user = imoper;
	args->max_threads = 1;  // imoper likely doesn't need multi-threading
	args->for_preview = FALSE;
	args->mask_aware = mask_aware;

	/* Start the worker thread */
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct addmax_data {
	void (*destructor)(void *);
	fits *operand_fit;
	char *operand_path;      /* pinned operand path */
	gboolean force_to_float; /* readfits force_float used at construction */
};

static void addmax_destructor(void *p) {
	struct addmax_data *data = (struct addmax_data *)p;
	if (data->operand_fit) {
		clearfits(data->operand_fit);
		free(data->operand_fit);
	}
	free(data->operand_path);
	free(data);
}

static int addmax_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct addmax_data *data = (struct addmax_data *)args->user;
	fits_match_8bit(fit, data->operand_fit);
	return addmax(fit, data->operand_fit);
}

static gchar *addmax_log_hook(gpointer p, log_hook_detail detail) {
	return g_strdup_printf(_("Add max operation"));
}

/* NDE serializers.  The hook consumes a pre-loaded
 * operand_fit; the params struct pins the source path (+hash/size) and
 * replay_pre readfits() it into operand_fit (freed by addmax_destructor). */
static gchar *addmax_serialize(gconstpointer user) {
	const struct addmax_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "force_to_float", d->force_to_float);
	nde_kv_add_operand(kv, d->operand_path);
	return nde_kv_end(kv);
}

static gpointer addmax_deserialize(const gchar *blob, int version) {
	if (version > op_desc_addmax.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gboolean force_to_float;
	const char *path = nde_kv_get_str(kv, "operand_path");
	NDE_KV_REQUIRE(kv, nde_kv_get_bool(kv, "force_to_float", &force_to_float) && path && *path);
	struct addmax_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = addmax_destructor;
		d->force_to_float = force_to_float;
		d->operand_path = strdup(path);
	}
	g_hash_table_unref(kv);
	return d;
}

static int addmax_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)target;
	struct addmax_data *d = user;
	const char *path = nde_operand_get(kv);
	if (!path)
		return 1;
	fits *operand_fit = calloc(1, sizeof(fits));
	if (!operand_fit)
		return 1;
	if (readfits(path, operand_fit, NULL, d->force_to_float)) {
		free(operand_fit);
		return 1;
	}
	d->operand_fit = operand_fit;   /* freed by addmax_destructor */
	return 0;
}

int process_addmax(int nb) {
	if (nb < 2) {
		siril_log_message(_("Missing operand filename\n"));
		return CMD_ARG_ERROR;
	}

	gboolean mask_aware = FALSE;
	char *filename = NULL;

	/* Scan arguments (order-independent) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!filename) {
			filename = word[i];
		} else {
			siril_log_message(_("Unknown argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (!filename) {
		siril_log_message(_("Operand filename not specified\n"));
		return CMD_ARG_ERROR;
	}

	/* Allocate and read operand fits */
	fits *operand_fit = calloc(1, sizeof(fits));
	if (!operand_fit) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	gboolean force_to_float = (gfit->type == DATA_FLOAT);
	if (readfits(filename, operand_fit, NULL, force_to_float)) {
		free(operand_fit);
		return CMD_INVALID_IMAGE;
	}

	/* Allocate and initialize user data */
	struct addmax_data *data = calloc(1, sizeof(struct addmax_data));
	if (!data) {
		clearfits(operand_fit);
		free(operand_fit);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	data->destructor = addmax_destructor;
	data->operand_fit = operand_fit;
	/* pin the operand for NDE replay */
	data->operand_path = strdup(filename);
	data->force_to_float = force_to_float;

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		addmax_destructor(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_addmax;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct fdiv_data {
	void (*destructor)(void *);
	fits *operand_fit;
	float norm;
	char *operand_path;      /* pinned operand path */
	gboolean force_to_float; /* readfits force_float used at construction */
};

static void fdiv_destructor(void *p) {
	struct fdiv_data *data = (struct fdiv_data *)p;
	if (data->operand_fit) {
		clearfits(data->operand_fit);
		free(data->operand_fit);
	}
	free(data->operand_path);
	free(data);
}

static int fdiv_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct fdiv_data *data = (struct fdiv_data *)args->user;
	fits_match_8bit(fit, data->operand_fit);
	const int retval = siril_fdiv(fit, data->operand_fit, data->norm, data->force_to_float || fit->type == DATA_FLOAT);
	fits_clip_8bit(fit);
	return retval;
}

static gchar *fdiv_log_hook(gpointer p, log_hook_detail detail) {
	struct fdiv_data *args = (struct fdiv_data*) p;
	return g_strdup_printf(_("Image division with normalization: %.6f"), args->norm);
}

/* NDE serializers.  norm is POD; the operand is
 * pinned by path and readfits()-loaded by replay_pre into operand_fit (freed
 * by fdiv_destructor). */
static gchar *fdiv_serialize(gconstpointer user) {
	const struct fdiv_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "norm", d->norm);
	nde_kv_add_bool(kv, "force_to_float", d->force_to_float);
	nde_kv_add_operand(kv, d->operand_path);
	return nde_kv_end(kv);
}

static gpointer fdiv_deserialize(const gchar *blob, int version) {
	if (version > op_desc_fdiv.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float norm;
	gboolean force_to_float;
	const char *path = nde_kv_get_str(kv, "operand_path");
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "norm", &norm) &&
	                   nde_kv_get_bool(kv, "force_to_float", &force_to_float) &&
	                   path && *path);
	struct fdiv_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = fdiv_destructor;
		d->norm = norm;
		d->force_to_float = force_to_float;
		d->operand_path = strdup(path);
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *fdiv_check(gconstpointer user) {
	const struct fdiv_data *d = user;
	if (!isfinite(d->norm))
		return g_strdup(_("The norm must be a finite number."));
	return NULL;
}

static int fdiv_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)target;
	struct fdiv_data *d = user;
	const char *path = nde_operand_get(kv);
	if (!path)
		return 1;
	fits *operand_fit = calloc(1, sizeof(fits));
	if (!operand_fit)
		return 1;
	if (readfits(path, operand_fit, NULL, d->force_to_float)) {
		free(operand_fit);
		return 1;
	}
	d->operand_fit = operand_fit;   /* freed by fdiv_destructor */
	return 0;
}

int process_fdiv(int nb) {
	if (nb < 3) {
		siril_log_message(_("Missing arguments: <operand> <norm>\n"));
		return CMD_ARG_ERROR;
	}

	gboolean mask_aware = FALSE;
	char *filename = NULL;
	char *norm_arg = NULL;

	/* Scan arguments (order-independent) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!filename) {
			filename = word[i];
		} else if (!norm_arg) {
			norm_arg = word[i];
		} else {
			siril_log_message(_("Unknown argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (!filename || !norm_arg) {
		siril_log_message(_("Missing operand filename or normalization factor.\n"));
		return CMD_ARG_ERROR;
	}

	/* Parse norm */
	gchar *end;
	float norm = g_ascii_strtod(norm_arg, &end);
	if (end == norm_arg) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), norm_arg);
		return CMD_ARG_ERROR;
	}

	/* Allocate and read operand fits */
	fits *operand_fit = calloc(1, sizeof(fits));
	if (!operand_fit) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	gboolean force_to_float = !com.pref.force_16bit;
	if (readfits(filename, operand_fit, NULL, force_to_float)) {
		free(operand_fit);
		return CMD_INVALID_IMAGE;
	}

	/* Allocate and initialize user data */
	struct fdiv_data *data = calloc(1, sizeof(struct fdiv_data));
	if (!data) {
		clearfits(operand_fit);
		free(operand_fit);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	data->destructor = fdiv_destructor;
	data->operand_fit = operand_fit;
	data->norm = norm;
	/* pin the operand for NDE replay */
	data->operand_path = strdup(filename);
	data->force_to_float = force_to_float;
	if (op_descriptor_refuses(&op_desc_fdiv, data)) {
		fdiv_destructor(data);
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		fdiv_destructor(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_fdiv;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

// Structure to hold fmul-specific data
struct fmul_data {
	void (*destructor)(void *);  // Required as first member
	float coeff;
	gboolean from8b;
};

// Image processing hook for fmul
static int fmul_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct fmul_data *data = (struct fmul_data *)args->user;

	// Perform the scalar multiplication
	int retval = soper(fit, data->coeff, OPER_MUL, TRUE);

	if (data->from8b) {
		// Image is now 32b, need to reset slider max and update hi/lo
		invalidate_stats_from_fit(fit);
		image_find_minmax(fit);
		fit->keywords.hi = (WORD)(fit->maxi * USHRT_MAX_SINGLE);
		fit->keywords.lo = (WORD)(fit->mini * USHRT_MAX_SINGLE);
		gui_iface.set_cutoff_sliders_max_values();
	}

	return retval;
}

static gchar *fmul_log_hook(gpointer p, log_hook_detail detail) {
	struct fmul_data *args = (struct fmul_data*) p;
	return g_strdup_printf(_("Scalar multiplication: factor %.6f"), args->coeff);
}

/* NDE serializers for arith.fmul.  The hook's pixel math is soper(fit, coeff,
 * OPER_MUL): only coeff affects output pixels.  from8b is a runtime-derived
 * flag (the source image was 8-bit) that only triggers slider/stats UI
 * refresh, not pixel values, so it is not serialized. */
static gchar *fmul_serialize(gconstpointer user) {
	const struct fmul_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "coeff", d->coeff);
	return nde_kv_end(kv);
}

static gpointer fmul_deserialize(const gchar *blob, int version) {
	if (version > op_desc_fmul.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float coeff;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "coeff", &coeff));
	struct fmul_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->coeff = coeff;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *fmul_check(gconstpointer user) {
	const struct fmul_data *d = user;
	if (!(d->coeff > 0.f) || !isfinite(d->coeff))
		return g_strdup(_("Multiplying by a coefficient less than or equal to 0 is not possible."));
	return NULL;
}

// Main command function for fmul
int process_fmul(int nb) {
	gchar *end;
	gboolean mask_aware = FALSE;

	float coeff = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}

	if (word[2] && !g_strcmp0(word[2], "-mask")) {
		mask_aware = TRUE;
	}
	// Allocate and initialize user data
	struct fmul_data *data = calloc(1, sizeof(struct fmul_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->coeff = coeff;
	data->from8b = (gfit->orig_bitpix == BYTE_IMG);
	if (op_descriptor_refuses(&op_desc_fmul, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_fmul;
	args->idle_function = NULL;  // Use default
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;  // This command modifies gfit
	args->command = TRUE; // calling as command, not from GUI
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;  // soper doesn't need multi-threading
	args->for_preview = FALSE;

	// Start the worker thread
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

// Structure to hold gauss-specific data
struct gauss_data {
	void (*destructor)(void *);  // Required as first member
	double sigma;
};

// Image processing hook for gauss
static int gauss_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct gauss_data *data = (struct gauss_data *)args->user;

	// Perform the Gaussian blur
	int retval = unsharp(fit, data->sigma, 0.0, TRUE);

	return retval;
}

static gchar *gauss_log_hook(gpointer p, log_hook_detail detail) {
	struct gauss_data *data = (struct gauss_data*) p;
	return g_strdup_printf(_("Gaussian blur: sigma = %f"), data->sigma);
}

/* NDE serializers for filters.gauss.  The hook reads only sigma
 * (unsharp(fit, sigma, 0.0, TRUE)); the mask/from8b context is not part of
 * this struct. */
static gchar *gauss_serialize(gconstpointer user) {
	const struct gauss_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_double(kv, "sigma", d->sigma);
	return nde_kv_end(kv);
}

static gpointer gauss_deserialize(const gchar *blob, int version) {
	if (version > op_desc_gauss.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	double sigma;
	NDE_KV_REQUIRE(kv, nde_kv_get_double(kv, "sigma", &sigma));
	struct gauss_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->sigma = sigma;
	}
	g_hash_table_unref(kv);
	return d;
}

/* The time for a blur grows with sigma, and beyond the size of an image it does
 * not change the result any more. */
#define MAX_BLUR_SIGMA 10000.0

static gchar *gauss_check(gconstpointer user) {
	const struct gauss_data *d = user;
	if (!(d->sigma > 0.0 && d->sigma <= MAX_BLUR_SIGMA))
		return g_strdup_printf(_("Sigma must be greater than 0 and at most %g."), MAX_BLUR_SIGMA);
	return NULL;
}

// Main command function for gauss
int process_gauss(int nb) {
	gchar *end;
	gboolean mask_aware = FALSE;
	double sigma = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	if (word[2] && !g_strcmp0(word[2], "-mask")) {
		mask_aware = TRUE;
	}

	image_cfa_warning_check();

	// Allocate and initialize user data
	struct gauss_data *data = calloc(1, sizeof(struct gauss_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->sigma = sigma;
	if (op_descriptor_refuses(&op_desc_gauss, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_gauss;
	args->idle_function = NULL;  // Use default
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;  // This command modifies gfit
	args->command = TRUE; // calling as command, not from GUI
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;  // Gaussian blur can benefit from multi-threading
	args->for_preview = FALSE;

	// Start the worker thread
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct entropy_data {
	void (*destructor)(void *);
	rectangle area;
	gboolean has_selection;
	float total_entropy;
};

static int entropy_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct entropy_data *data = (struct entropy_data *)args->user;
	float e = 0.f;

	image_cfa_warning_check();

	if (data->has_selection) {
		rectangle area = data->area;
		if (!area_is_in_image(&area, fit)) {
			siril_log_error(_("The selection is not entirely inside the image or layer\n"));
			return 1;
		}
		for (int c = 0; c < fit->naxes[2]; c++)
			e += entropy(fit, c, &area, NULL);
	} else {
		for (int c = 0; c < fit->naxes[2]; c++)
			e += entropy(fit, c, NULL, NULL);
	}

	data->total_entropy = e;
	return 0;
}

static gchar *entropy_log_hook(gpointer p, log_hook_detail detail) {
	struct entropy_data *args = (struct entropy_data*) p;
	if (detail == DETAILED) {
		return g_strdup_printf(_("Entropy: %.3f"), args->total_entropy);
	}
	return g_strdup(_("Entropy computation"));
}

int process_entropy(int nb) {
	// Allocate and initialize user data
	struct entropy_data *data = calloc(1, sizeof(struct entropy_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	flis_selection_part part = flis_selection_on_active_layer(&data->area);
	if (part == SELECTION_OFF_LAYER) {
		free(data);
		return CMD_SELECTION_ERROR;
	}
	data->has_selection = part == SELECTION_ON_LAYER;
	data->total_entropy = 0.f;

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_entropy;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = FALSE;  // This doesn't modify gfit
	args->skip_generic_undo = TRUE;  // measurement-only: no undo state
	args->command = TRUE;
	args->user = data;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_unpurple(int nb) {
	gboolean mask_aware = FALSE;
	gboolean withstarmask = FALSE;
	double mod = 1.0, thresh = 0.0;

	/* Scan arguments (order-independent) */
	for (int i = 1; i < nb; i++) {
		gchar *arg = word[i];

		if (!g_strcmp0(arg, "-mask")) {
			mask_aware = TRUE;
		}
		else if (!g_strcmp0(arg, "-starmask")) {
			withstarmask = TRUE;
		}
		else if (g_str_has_prefix(arg, "-mod=")) {
			gchar *val = arg + 5;
			gchar *end;
			mod = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-thresh=")) {
			gchar *val = arg + 8;
			gchar *end;
			thresh = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
		}
		else {
			siril_log_error(_("Unknown argument %s\n"), arg);
			return CMD_ARG_ERROR;
		}
	}

	/* Allocate parameters */
	struct unpurpleargs *params = new_unpurple_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_GENERIC_ERROR;
	}

	params->mod_b = mod;
	params->thresh = thresh;
	params->withstarmask = withstarmask;
	params->fit = gfit;
	params->verbose = TRUE;
	params->applying = TRUE;

	/* Set up starmask if needed */
	params->starmask_needs_freeing = FALSE;
	if (withstarmask) {
		params->starmask = calloc(1, sizeof(fits));
		if (!params->starmask) {
			PRINT_ALLOC_ERR;
			free_unpurple_args(params);
			return CMD_GENERIC_ERROR;
		}

		if (generate_binary_starmask(gfit, &params->starmask, thresh,
				&params->stars_blob, &params->star_auto, &params->star_conf, NULL)) {
			free_unpurple_args(params);
			return CMD_GENERIC_ERROR;
		}
		params->starmask_needs_freeing = TRUE;
	} else {
		params->starmask = NULL;
	}

	/* Allocate worker args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_unpurple_args(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_unpurple;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;
	args->mask_aware = mask_aware;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	siril_log_message(_("Unpurple mod: %.2f, threshold: %.2f, withstarmask: %d, mask_aware: %d\n"),
		mod, thresh, withstarmask, mask_aware);

	return CMD_OK;
}

int process_epf(int nb) {
	gchar *end;
	double	d = 0.0, mod = 1.0,
			sigma_col = 11.0,
			sigma_space = 11.0;
	ep_filter_t filter = EP_BILATERAL;
	gchar *filename = NULL;
	fits *guidefit = NULL;
	gboolean guide_needs_freeing = FALSE;
	gboolean mask_aware = FALSE;

	for (int i = 1 ; i < nb ; i++) {
		gchar *arg = word[i];
		if (!g_strcmp0(arg, "-guided")) {
			filter = EP_GUIDED;
		}
		else if (!g_strcmp0(arg, "-mask")) {
			mask_aware = TRUE;
		}
		else if (g_str_has_prefix(arg, "-guideimage=")) {
			gchar *val = arg + 12;
			if (filename) {
				g_free(filename);
			}
			filename = g_strdup(val);
		}
		else if (g_str_has_prefix(arg, "-d=")) {
			gchar *val = arg + 3;
			d = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				g_free(filename);
				return CMD_ARG_ERROR;
			}
			if (d > 25)
				siril_log_warning(_("Warning: d > approx. 25 may result in lengthy execution times.\n"));
		}
		else if (g_str_has_prefix(arg, "-mod=")) {
			gchar *val = arg + 5;
			mod = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				g_free(filename);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-si=")) {
			gchar *val = arg + 4;
			sigma_col = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				g_free(filename);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-ss=")) {
			gchar *val = arg + 4;
			sigma_space = g_ascii_strtod(val, &end);
			if (end == val) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
				g_free(filename);
				return CMD_ARG_ERROR;
			}
		}
	}
	const struct epfargs typed = { .d = d, .sigma_col = sigma_col, .sigma_space = sigma_space, .mod = mod, .filter = filter };
	if (op_descriptor_refuses(&op_desc_epf, &typed)) {
		 g_free(filename);
		 return CMD_ARG_ERROR;
	}
	if (sigma_space > 20.0 && d == 0)
			siril_log_warning(_("Warning: spatial sigma > approx. 20 with auto diameter may result in lengthy execution times.\n"));

	gchar *guide_path = NULL;   /* pinned guide path for NDE replay */
	if (filename != NULL)
		filter = EP_GUIDED; // passing guideimage name is enough to set to guided
	if (filter == EP_GUIDED) {
		if (filename) {
			guidefit = calloc(1, sizeof(fits));
			if (readfits(filename, guidefit, NULL, FALSE)) {
				siril_log_error(_("Error: guide image could not be loaded\n"));
				clearfits(guidefit);
				free(guidefit);
				g_free(filename);
				return CMD_ARG_ERROR;
			}
			guide_path = filename;   /* take ownership; freed below */
			filename = NULL;
			guide_needs_freeing = TRUE;
		} else {
			guidefit = gfit;
		}
		if (guidefit->rx != gfit->rx || guidefit->ry != gfit->ry) {
			siril_log_error(_("Error: guide image dimensions do not match\n"));
			if (guide_needs_freeing) {
				clearfits(guidefit);
				free(guidefit);
			}
			g_free(guide_path);
			return CMD_ARG_ERROR;
		}
	}
	if (filter == EP_GUIDED && d == 0.0) {
		siril_log_warning(_("Warning: d = 0.0 cannot be used to specify automatic diameter when using a guided filter. Setting d to default value of 5.\n"));
		d = 5.0;
	}

	// Allocate parameters using the allocator
	struct epfargs *params = new_epf_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		if (guide_needs_freeing) {
			clearfits(guidefit);
			free(guidefit);
		}
		g_free(guide_path);
		return CMD_GENERIC_ERROR;
	}

	params->fit = gfit;
	params->guidefit = guidefit;
	params->guide_needs_freeing = guide_needs_freeing;
	params->d = d;
	params->sigma_col = sigma_col;
	params->sigma_space = sigma_space;
	params->mod = mod;
	params->filter = filter;
	params->verbose = TRUE;
	params->applying = TRUE;
	/* pin a separate guide image for NDE replay;
	 * self-guide (guidefit == gfit) needs no path.  Takes ownership. */
	params->guide_path = guide_path;   /* NULL for self/non-guided */

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_epf_args(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_epf;
	args->idle_function = NULL; // Use default idle function for command-line
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->user = params;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_getref(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		siril_log_error(_("Error: cannot open sequence\n"));
		return CMD_SEQUENCE_NOT_FOUND;
	}

	int ref_image = seq->reference_image;
	if (seq->reference_image < 0) {
		siril_log_message(_("Reference image is undefined, the following would be used:\n"));
		ref_image = sequence_find_refimage(seq);
	}

	if (seq->type == SEQ_REGULAR) {
		long maxpath = get_pathmax();
		char filename[maxpath];
		fit_sequence_get_image_filename_checkext(seq, ref_image, filename);
		siril_log_message(_("Image %d: '%s'\n"), ref_image, filename);
	}
	else siril_log_message(_("Image %d\n"), ref_image);

	if (!seq->imgparam[ref_image].incl)
		siril_log_warning(_("Warning: this image is excluded from the sequence main processing list\n"));
	gfit_modified_update_gui();
	return CMD_OK;
}

static int grey_flat_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	compute_grey_flat(fit);
	return 0;
}

int process_grey_flat(int nb) {
	if (isrgb(gfit)) {
		return CMD_FOR_CFA_IMAGE;
	}

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_grey_flat;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* Wrapper hook for command-line PSF estimation with dynamic estk_data */
int estimate_only_cmd_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct estk_data *data = (struct estk_data *)args->user;
	if (!data)
		return 1;
	return GPOINTER_TO_INT(estimate_only(data));
}

/* Idle function for command-line PSF estimation */
gboolean estimate_only_cmd_idle(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;

	// PSF estimation doesn't modify gfit directly, but may update the kernel
	// No need to gfit_modified_update_gui() here

	// Free using the generic cleanup which will call the destructor
	free_generic_img_args(args);

	stop_processing_thread();
	return FALSE;
}

int process_makepsf(int nb) {
	gboolean error = FALSE;
	// Use the new allocator to ensure function pointers (destructor) are set
	estk_data* data = alloc_estk_data();
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_GENERIC_ERROR;
	}

	reset_conv_args(data);
	data->independent_channels = FALSE; // unlike the dialog
	data->fit = gfit; // Explicitly enforce gfit per instructions

	cmd_errors status = CMD_OK;

	char *arg_1 = word[1];
	if (!g_strcmp0(arg_1, "clear")) {
		if (processing_is_job_active()) {
			siril_log_error(_("Error: will not clear the PSF while a sequence is running.\n"));
			status = CMD_GENERIC_ERROR;
			goto terminate_makepsf;
		}
		reset_conv_kernel();
		siril_log_info(_("Deconvolution kernel cleared.\n"));
		goto terminate_makepsf;
	} else {
		if (!g_strcmp0(arg_1, "save")) {
			siril_log_message(_("Save PSF to file:\n"));
			if (!word[2] || word[2][0] == '\0') {
				// We cannot call on_bdeconv_savekernel_clicked here as it now reads from GUI widgets.
				// Enforce filename argument in command line mode.
				siril_log_error(_("Error: a filename must be specified when saving a PSF from the command line.\n"));
				status = CMD_ARG_ERROR;
			} else {
				if (!(g_str_has_suffix(word[2], ".fit") || g_str_has_suffix(word[2], ".fits") || g_str_has_suffix(word[2], ".fts") || g_str_has_suffix(word[2], ".tif"))) {
					siril_log_error(_("Error: filename must have the extension \".fit\", \".fits\", \".fts\" or \".tif\"\n"));
					status = CMD_ARG_ERROR;
					goto terminate_makepsf;
				}
				// Update: pass data to save_kernel
				save_kernel(word[2], data);
			}
			goto terminate_makepsf;
		}

		// If we aren't loading, we are generating, so reset previous
		if (g_strcmp0(arg_1, "load") != 0) {
			reset_conv_kernel();
		}

		status = CMD_ARG_ERROR; // setting to this value as it will be the most likely error from now on

		if (!g_strcmp0(arg_1, "blind")) {
			if (!(single_image_is_loaded() || sequence_is_loaded())) {
				siril_log_error(_("Error: image or sequence must be loaded to carry out %s PSF estimation, aborting...\n"), "blind");
				status = CMD_GENERIC_ERROR;
				goto terminate_makepsf;
			}
			data->psftype = PSF_BLIND;
			siril_log_message(_("Blind kernel estimation:\n"));
			for (int i = 2; i < nb; i++) {
				char *arg = word[i], *end;
				if (!word[i])
					break;
				if (!g_strcmp0(arg, "-l0")) {
					siril_log_message(_("ℓ0 descent prior method\n"));
					data->blindtype = BLIND_L0;
				}
				else if (!g_strcmp0(arg, "-si")) {
					siril_log_message(_("spectral irregularity method\n"));
					PRINT_DEPRECATED_OPTION_WARNING("-si", "-l0");
					data->blindtype = BLIND_SI;
				}
				else if (!g_strcmp0(arg, "-independent")) {
					data->independent_channels = TRUE;
				}
				else if (!g_strcmp0(arg, "-multiscale")) {
					siril_log_message(_("multiscale estimation\n"));
					data->multiscale = TRUE;
				}
				else if (g_str_has_prefix(arg, "-lambda=")) {
					arg += 8;
					float lambda = (float) g_ascii_strtod(arg, &end);
					if (arg == end)
						goto terminate_makepsf;
					if (error || !(lambda >= 1.f && lambda <= 100000.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "lambda", "[1,100000]");
						goto terminate_makepsf;
					}
					// same convention as the GUI: a weight, whose inverse is the lambda of the l0 method
					data->lambda = 1.f / lambda;
					data->finaldeconvolutionweight = lambda;
					data->intermediatedeconvolutionweight = lambda;
				}
				else if (g_str_has_prefix(arg, "-comp=")) {
					arg += 6;
					float comp = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if (comp < 1.f || comp > 100000.f) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "compensation factor", "]1,10000[");
						goto terminate_makepsf;
					}
					data->compensationfactor = comp;
				}
				else if (g_str_has_prefix(arg, "-ks=")) {
					arg += 4;
					int ks = (int) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if (ks < 3 || !(ks %2) || ks > min(gfit->rx, gfit->ry)) {
						siril_log_error(_("Error in ks parameter: must be odd and between 3 and minimum of (image height, image width), aborting.\n"));
						goto terminate_makepsf;
					}
					data->ks = ks;
				}
				else if (g_str_has_prefix(arg, "-savepsf=")) {
					if (data->savepsf_filename) {
						g_free(data->savepsf_filename);
						data->savepsf_filename = NULL;
					}
					arg += 9;
					if (arg[0] == '\0') {
						siril_log_error(_("Error: no filename specified, aborting.\n"));
						goto terminate_makepsf;
					} else {
						if (!(g_str_has_suffix(arg, ".fit") || g_str_has_suffix(arg, ".fits") || g_str_has_suffix(arg, ".fts") || g_str_has_suffix(arg, ".tif"))) {
							siril_log_error(_("Error: filename must have the extension \".fit\", \".fits\", \".fts\" or \".tif\"\n"));
							goto terminate_makepsf;
						}
						data->savepsf_filename = g_strdup(arg);
						data->save_after = TRUE;
					}
				} else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
					goto terminate_makepsf;
				}
			}
			image_cfa_warning_check();

			// Allocate generic worker args
			struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
			if (!args) {
				PRINT_ALLOC_ERR;
				if (data->destroy_fn) data->destroy_fn(data);
				return CMD_GENERIC_ERROR;
			}

			args->fit = gfit;
			args->op = &op_desc_psf_estimate;
			/* Measurement-only: the estimator fills com.kernel and leaves the
			 * pixels alone, so an undo state would be meaningless — and without
			 * this the swap path captures an opaque NDE record, planting a
			 * permanent replay barrier for an op that changed nothing.  The GUI
			 * Estimate button has always guarded itself (newdeconv.c). */
			args->skip_generic_undo = TRUE;
			args->idle_function = NULL;
			args->description = _("PSF Estimation (Blind)");
			args->verbose = TRUE;
			args->user = data; // Dynamic estk_data managed by generic worker
			args->max_threads = com.max_thread;
			args->for_preview = FALSE;

			if (!start_in_new_thread(generic_image_worker, args)) {
				// Free both args and data on thread start failure
				free_generic_img_args(args);
				return CMD_GENERIC_ERROR;
			}
			return CMD_OK;
		} else if (!g_strcmp0(arg_1, "stars")) {
			data->recalc_ks = FALSE;
			gboolean force_ks = FALSE;
			if (!(single_image_is_loaded() || sequence_is_loaded())) {
				siril_log_error(_("Error: image or sequence must be loaded to carry out %s PSF estimation, aborting...\n"), "star-based");
				status = CMD_GENERIC_ERROR;
				goto terminate_makepsf;
			}
			data->psftype = PSF_STARS;
			for (int i = 2; i < nb; i++) {
				char *arg = word[i], *end;
				if (!word[i])
					break;
				if (!g_strcmp0(arg, "-sym")) {
					siril_log_message(_("symmetric kernel\n"));
					data->symkern = TRUE;
				}
				else if (!g_strcmp0(arg, "-varying")) {
					data->varying_psf = TRUE;
				}
				else if (!g_strcmp0(arg, "-independent")) {
					data->independent_channels = TRUE;
				}
				else if (g_str_has_prefix(arg, "-ks=")) {
					arg += 4;
					int ks = (int) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if (ks < 3 || !(ks %2) || ks > min(gfit->rx, gfit->ry)) {
						siril_log_error(_("Error in ks parameter: must be odd and between 3 and minimum of (image height, image width), aborting.\n"));
						goto terminate_makepsf;
					}
					data->ks = ks;
					force_ks = TRUE;
				}
				else if (g_str_has_prefix(arg, "-savepsf=")) {
					if (data->savepsf_filename) {
						g_free(data->savepsf_filename);
						data->savepsf_filename = NULL;
					}
					arg += 9;
					if (arg[0] == '\0') {
						siril_log_error(_("Error: no filename specified, aborting.\n"));
						goto terminate_makepsf;
					} else {
						if (!(g_str_has_suffix(arg, ".fit") || g_str_has_suffix(arg, ".fits") || g_str_has_suffix(arg, ".fts") || g_str_has_suffix(arg, ".tif"))) {
							siril_log_error(_("Error: filename must have the extension \".fit\", \".fits\", \".fts\" or \".tif\"\n"));
							goto terminate_makepsf;
						}
						data->savepsf_filename = g_strdup(arg);
						data->save_after = TRUE;
					}
				} else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
					goto terminate_makepsf;
				}
			}
			if (!force_ks) {
				data->recalc_ks = TRUE;
			}
			image_cfa_warning_check();

			// Allocate generic worker args
			struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
			if (!args) {
				PRINT_ALLOC_ERR;
				if (data->destroy_fn) data->destroy_fn(data);
				return CMD_GENERIC_ERROR;
			}

			args->fit = gfit;
			args->op = &op_desc_psf_estimate;
			/* Measurement-only: the estimator fills com.kernel and leaves the
			 * pixels alone, so an undo state would be meaningless — and without
			 * this the swap path captures an opaque NDE record, planting a
			 * permanent replay barrier for an op that changed nothing.  The GUI
			 * Estimate button has always guarded itself (newdeconv.c). */
			args->skip_generic_undo = TRUE;
			args->idle_function = NULL;
			args->description = _("PSF Estimation (Stars)");
			args->verbose = TRUE;
			args->user = data; // Dynamic estk_data managed by generic worker
			args->max_threads = com.max_thread;
			args->for_preview = FALSE;

			if (!start_in_new_thread(generic_image_worker, args)) {
				// Free both args and data on thread start failure
				free_generic_img_args(args);
				return CMD_GENERIC_ERROR;
			}
			return CMD_OK;
		} else if (!g_strcmp0(arg_1, "manual")) {
			siril_log_message(_("Manual PSF generation:\n"));
			data->psftype = PSF_MANUAL;
			for (int i = 2; i < nb; i++) {
				char *arg = word[i], *end;
				if (!word[i])
					break;
				if (!g_strcmp0(arg, "-gaussian")) {
					siril_log_message(_("Gaussian PSF\n"));
					data->profile = 0;
				}
				else if (!g_strcmp0(arg, "-moffat")) {
					siril_log_message(_("Moffat PSF\n"));
					data->profile = 1;
				}
				else if (!g_strcmp0(arg, "-disc")) {
					siril_log_message(_("Disc PSF\n"));
					data->profile = 2;
				}
				else if (!g_strcmp0(arg, "-airy")) {
					siril_log_message(_("Airy disc PSF\n"));
					data->profile = 3;
				}
				else if (g_str_has_prefix(arg, "-fwhm=")) {
					arg += 6;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val <= 0.f) || (val > 100.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "fwhm", "]0,100]");
						goto terminate_makepsf;
					}
					data->psf_fwhm = val;
				}
				else if (g_str_has_prefix(arg, "-angle=")) {
					arg += 7;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val <= -360.f) || (val > 360.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "angle", "]-360,360]");
						goto terminate_makepsf;
					}
					data->psf_angle = val;
				}
				else if (g_str_has_prefix(arg, "-ratio=")) {
					arg += 7;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					else if ((val < 1.f) || (val > 5.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "ratio", "[1,5]");
						goto terminate_makepsf;
					}
					data->psf_ratio = val;
				}
				else if (g_str_has_prefix(arg, "-beta=")) {
					arg += 6;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val <= 0.f) || (val > 10.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "beta", "]0,10]");
						goto terminate_makepsf;;
					}
					data->psf_beta = val;
				}
				else if (g_str_has_prefix(arg, "-dia=")) {
					arg += 5;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val <= 0.f) || (val > 5000.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "dia", "]0,5000]");
						goto terminate_makepsf;
					}
					data->airy_diameter = val;
				}
				else if (g_str_has_prefix(arg, "-fl=")) {
					arg += 4;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val <= 0.f) || (val > 60000.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "fl", "]0,60000]");
						goto terminate_makepsf;
					}
					data->airy_fl = val;
				}
				else if (g_str_has_prefix(arg, "-wl=")) {
					arg += 4;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val < 100.f) || (val > 30000.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "wl", "[100,30000]");
						goto terminate_makepsf;
					}
					data->airy_wl = val;
				}
				else if (g_str_has_prefix(arg, "-pixelsize=")) {
					arg += 11;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if ((val < 1.f) || (val > 30.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "pixelsize", "[1,30]");
						goto terminate_makepsf;
					}
					data->airy_pixelsize = val;
				}
				else if (g_str_has_prefix(arg, "-obstruct=")) {
					arg += 10;
					float val = (float) g_ascii_strtod(arg, &end);
					if (arg == end) error = TRUE;
					else if ((val < 0.f) || (val >= 100.f)) {
						siril_log_error(_("Error in %s parameter: must be in %s, aborting.\n"), "obstruct", "[0,100[");
						goto terminate_makepsf;
					}
					data->airy_obstruction = val;
				}
				else if (g_str_has_prefix(arg, "-ks=")) {
					arg += 4;
					int ks = (int) g_ascii_strtod(arg, &end);
					if (arg == end) goto terminate_makepsf;
					if (ks < 3 || !(ks %2) || ks > min(gfit->rx, gfit->ry)) {
						siril_log_error(_("Error in ks parameter: must be odd and between 3 and minimum of (image height, image width), aborting.\n"));
						goto terminate_makepsf;
					}
					data->ks = ks;
				}
				else if (g_str_has_prefix(arg, "-savepsf=")) {
					if (data->savepsf_filename) {
						g_free(data->savepsf_filename);
						data->savepsf_filename = NULL;
					}
					arg += 9;
					if (arg[0] == '\0') {
						siril_log_error(_("Error: no filename specified, aborting.\n"));
						goto terminate_makepsf;
					} else {
						if (!(g_str_has_suffix(arg, ".fit") || g_str_has_suffix(arg, ".fits") || g_str_has_suffix(arg, ".fts") || g_str_has_suffix(arg, ".tif"))) {
							siril_log_error(_("Error: filename must have the extension \".fit\", \".fits\", \".fts\" or \".tif\"\n"));
							goto terminate_makepsf;
						}
						data->savepsf_filename = g_strdup(arg);
						data->save_after = TRUE;
					}
				} else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
					goto terminate_makepsf;
				}
			}

			// Allocate generic worker args
			struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
			if (!args) {
				PRINT_ALLOC_ERR;
				if (data->destroy_fn) data->destroy_fn(data);
				return CMD_GENERIC_ERROR;
			}

			args->fit = gfit;
			args->op = &op_desc_psf_estimate;
			/* Measurement-only: the estimator fills com.kernel and leaves the
			 * pixels alone, so an undo state would be meaningless — and without
			 * this the swap path captures an opaque NDE record, planting a
			 * permanent replay barrier for an op that changed nothing.  The GUI
			 * Estimate button has always guarded itself (newdeconv.c). */
			args->skip_generic_undo = TRUE;
			args->idle_function = NULL;
			args->description = _("PSF Estimation (Manual)");
			args->verbose = TRUE;
			args->user = data; // Dynamic estk_data managed by generic worker
			args->max_threads = com.max_thread;
			args->for_preview = FALSE;

			if (!start_in_new_thread(generic_image_worker, args)) {
				// Free both args and data on thread start failure
				free_generic_img_args(args);
				return CMD_GENERIC_ERROR;
			}
			return CMD_OK;
		} else if (!g_strcmp0(arg_1, "load")) {
			siril_log_message(_("Load PSF from file:\n"));
			if (word[2] && word[2][0] != '\0') {
				// Update: pass data to load_kernel
				if (load_kernel(word[2], data)) {
					siril_log_error(_("Error loading PSF.\n"));
					status = CMD_FILE_NOT_FOUND;
					goto terminate_makepsf;
				}
			}
			data->psftype = PSF_PREVIOUS;
			status = CMD_OK;
			goto terminate_makepsf;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), arg_1);
		}
	}
terminate_makepsf:
	// If we reached here, the data struct was not handed off to a worker thread.
	// Clean it up.
	if (data->destroy_fn)
		data->destroy_fn(data);
	else {
		// Fallback if destructor missing (shouldn't happen with alloc_estk_data)
		g_free(data->savepsf_filename);
		free(data);
	}
	return status;
}

int parse_deconvolve(int first_arg, int nb, estk_data* data, nonblind_t type) {
	gboolean error = FALSE;
	gboolean kernel_loaded = FALSE;

	reset_conv_args(data);
	data->fit = gfit; // Ensure we operate on the global fit for commands

	// Richardson-Lucy has the same defaults as in the dialog, for star fields. The other methods
	// set alpha from the noise and only process the luminance, unless the PSF has three channels
	gboolean multiplicative = FALSE, gradient_descent = FALSE, luminance = FALSE;
	if (type != DECONV_RL)
		data->independent_channels = FALSE;

	// If a kernel already exists globally, sync the kernel size to the struct
	if (com.kernel && com.kernelsize > 0)
		data->ks = com.kernelsize;

	if (type == DECONV_SB)
		data->finaliters = 3;

	for (int i = first_arg; i < nb; i++) {
		char *arg = word[i], *end;
		if (!word[i])
			break;

		if (g_str_has_prefix(arg, "-loadpsf=")) {
			arg += 9;
			// UPDATE: pass 'data' to load_kernel
			if (arg[0] != '\0' && load_kernel(arg, data)) {
				siril_log_error(_("Error loading PSF.\n"));
				return CMD_FILE_NOT_FOUND;
			}
			kernel_loaded = TRUE;
		}
		else if (!g_strcmp0(arg, "-mask")) {
			data->mask_aware = TRUE;
		}
		else if (g_str_has_prefix(arg, "-alpha=")) {
			arg += 7;
			float alpha = (float) g_ascii_strtod(arg, &end);
			if (arg == end) error = TRUE;
			else if (!(alpha >= 0.001f && alpha <= 100000.f)) {
				siril_log_error(_("Error in alpha parameter: must be between 0.001 and 1e5, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!error) {
				data->alpha = 1.f / alpha;
				data->auto_alpha = FALSE;
			}
		}
		else if (g_str_has_prefix(arg, "-iters=")) {
			arg += 7;
			float iters = (int) g_ascii_strtod(arg, &end);
			if (arg == end) error = TRUE;
			else if ((iters < 1) || (iters > 100000)) {
				siril_log_error(_("Error in iterations parameter: must be between 1 and 1e5, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!error) {
				data->finaliters = iters;
			}
		}
		else if (g_str_has_prefix(arg, "-stop=")) {
			arg += 6;
			float stopcriterion = (float) g_ascii_strtod(arg, &end);
			if (arg == end) error = TRUE;
			else if ((stopcriterion < 0.f) || (stopcriterion > 100.f)) {
				siril_log_error(_("Error in stop parameter: must be between 0 and 100, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!error) {
				data->stopcriterion = stopcriterion;
				data->stopcriterion_active = TRUE;
			}
		}
		else if (g_str_has_prefix(arg, "-gdstep=")) {
			arg += 8;
			float stepsize = (float) g_ascii_strtod(arg, &end);
			if (arg == end) error = TRUE;
			else if (!(stepsize >= 0.f && stepsize <= 1.f)) {
				siril_log_error(_("Error in step size parameter: must be between 0 and 1, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!error) {
				data->stepsize = stepsize;
				gradient_descent = TRUE;
			}
		}
		else if (!g_strcmp0(arg, "-tv")) {
			data->regtype = REG_TV_GRAD;
		}
		else if (!g_strcmp0(arg, "-mul")) {
			multiplicative = TRUE;
		}
		else if (!g_strcmp0(arg, "-dering")) {
			data->protect_stars = TRUE;
		}
		else if (!g_strcmp0(arg, "-nodering")) {
			data->protect_stars = FALSE;
		}
		else if (!g_strcmp0(arg, "-nostop")) {
			data->stopcriterion_active = FALSE;
		}
		else if (!g_strcmp0(arg, "-independent")) {
			data->independent_channels = TRUE;
		}
		else if (type == DECONV_RL && !g_strcmp0(arg, "-keepflux")) {
			data->keep_flux = TRUE;
		}
		else if (type == DECONV_RL && !g_strcmp0(arg, "-varying")) {
			data->varying_psf = TRUE;
		}
		else if (!g_strcmp0(arg, "-luminance")) {
			data->independent_channels = FALSE;
			luminance = TRUE;
		}
		else if (!g_strcmp0(arg, "-noreg")) {
			data->regtype = REG_NONE_GRAD;
		}
		else if (!g_strcmp0(arg, "-fh")) {
			PRINT_DEPRECATED_OPTION_WARNING("-fh", "-wavelet / -tv");
			data->regtype = REG_FH_GRAD;
		}
		else if (!g_strcmp0(arg, "-wavelet")) {
			data->regtype = REG_WAVELET_GRAD;
		}
		else if (g_str_has_prefix(arg, "-sigma=")) {
			arg += 7;
			float sigma = (float) g_ascii_strtod(arg, &end);
			if (arg == end) error = TRUE;
			else if (!(sigma >= 0.f && sigma <= 10.f)) {
				siril_log_error(_("Error in sigma parameter: must be between 0 and 10, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!error) {
				data->noise_threshold = sigma;
			}
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
			return CMD_ARG_ERROR;
		}
	}

	if (error) {
		return CMD_ARG_ERROR;
	}

	if (data->keep_flux && data->regtype != REG_WAVELET_GRAD)
		siril_log_warning(_("-keepflux is only used by the wavelet regularization, ignoring it.\n"));

	// A step size is only used by gradient descent
	data->rl_method = gradient_descent && !multiplicative ? RL_GD : RL_MULT;
	if (data->rl_method == RL_GD)
		PRINT_DEPRECATED_OPTION_WARNING("-gdstep=", "-mul");

	// Guess the user's intentions for a kernel:
	// Order of preference is: if a PSF has specifically been loaded, use that, else
	// if com.stars is populated, assume the user wants to make a PSF from stars and
	// use that. If not, if com.kernel is already populated then use it. Otherwise,
	// do a blind deconvolution using the default parameters (and default l0 method).
	// A manual PSF, if required, must be created using the makepsf command and then rl
	// will detect it as an existing kernel and use it.

	g_rw_lock_reader_lock(&com.stars_lock);
	gboolean has_stars = (com.stars && com.stars[0]);
	g_rw_lock_reader_unlock(&com.stars_lock);

	if (kernel_loaded && data->varying_psf) {
		siril_log_error(_("Error: a PSF that varies across the image is made from its stars, it can't be loaded, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (kernel_loaded)
		data->psftype = PSF_PREVIOUS; // use loaded (existing) kernel
	else if (type == DECONV_RL && previous_psf_is_varying())
		data->psftype = PSF_PREVIOUS; // made on purpose with makepsf stars -varying. It is made again if needed
	else if (data->varying_psf)
		data->psftype = PSF_STARS;
	else if (has_stars)
		data->psftype = PSF_STARS; // PSF from stars
	else if (com.kernel && (com.kernelsize != 0))
		data->psftype = PSF_PREVIOUS; // use existing kernel
	else
		data->psftype = PSF_BLIND; // blind deconvolve

	// A PSF with a channel for each one of the image is meant for deconvolving them separately
	if (data->psftype == PSF_PREVIOUS && com.kernelchannels > 1 && !luminance)
		data->independent_channels = TRUE;

	data->nonblindtype = type;
	return CMD_OK;
}

int process_deconvolve(int nb, nonblind_t type) {
	// Use the new allocator
	estk_data* data = alloc_estk_data();
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	// Explicitly set gfit
	data->fit = gfit;

	int ret = parse_deconvolve(1, nb, data, type);
	if (ret == CMD_OK) {
		image_cfa_warning_check();

		// Allocate generic worker args
		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		if (!args) {
			PRINT_ALLOC_ERR;
			if (data->destroy_fn)
				data->destroy_fn(data);
			return CMD_ALLOC_ERROR;
		}

		args->fit = gfit;
		args->op = &op_desc_deconvolve;
		args->idle_function = NULL;
		args->command_updates_gfit = TRUE;
		args->command = TRUE; // calling as command, not from GUI
		args->verbose = TRUE;
		args->user = data; // Dynamic estk_data managed by generic worker
		args->mask_aware = data->mask_aware;
		args->max_threads = com.max_thread;
		args->for_preview = FALSE;

		if (!start_in_new_thread(generic_image_worker, args)) {
			// Free both args and data on thread start failure
			free_generic_img_args(args);
			return CMD_GENERIC_ERROR;
		}
		return CMD_OK;
	}

	// Call destructor on data if parse failed or thread didn't start
	if (data->destroy_fn)
		data->destroy_fn(data);
	return ret;
}

int process_seqdeconvolve(int nb, nonblind_t type) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	estk_data* data = alloc_estk_data();
	if (!data) {
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ALLOC_ERROR;
	}

	int ret = parse_deconvolve(2, nb, data, type);
	if (ret == CMD_OK){
		sequence_cfa_warning_check(seq);
		deconvolve_sequence_command(data, seq);
		return CMD_OK;
	}

	if (!check_seq_is_comseq(seq))
		free_sequence(seq, TRUE);
	data->destroy_fn(data);
	return ret;
}

int process_sb(int nb) {
	return process_deconvolve(nb, DECONV_SB);
}

int process_rl(int nb) {
	return process_deconvolve(nb, DECONV_RL);
}

int process_wiener(int nb) {
	return process_deconvolve(nb, DECONV_WIENER);
}

int process_seq_sb(int nb) {
	return process_seqdeconvolve(nb, DECONV_SB);
}

int process_seq_rl(int nb) {
	return process_seqdeconvolve(nb, DECONV_RL);
}

int process_seq_wiener(int nb) {
	return process_seqdeconvolve(nb, DECONV_WIENER);
}

// Structure to hold unsharp-specific data
struct unsharp_data {
	void (*destructor)(void *);  // Required as first member
	double sigma;
	double multi;
};

// Image processing hook for unsharp
static int unsharp_cmd_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct unsharp_data *data = (struct unsharp_data *)args->user;

	// Perform the unsharp mask operation
	int retval = unsharp(fit, data->sigma, data->multi, TRUE);

	return retval;
}

static gchar *unsharp_log_hook(gpointer p, log_hook_detail detail) {
	struct unsharp_data *data = (struct unsharp_data *) p;
	return g_strdup_printf(_("Unsharp mask: sigma=%f, amount=%f"), data->sigma, data->multi);
}

/* NDE serializers for filters.unsharp.  The hook reads sigma and multi. */
static gchar *unsharp_serialize(gconstpointer user) {
	const struct unsharp_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_double(kv, "sigma", d->sigma);
	nde_kv_add_double(kv, "multi", d->multi);
	return nde_kv_end(kv);
}

static gpointer unsharp_deserialize(const gchar *blob, int version) {
	if (version > op_desc_unsharp.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	double sigma, multi;
	NDE_KV_REQUIRE(kv, nde_kv_get_double(kv, "sigma", &sigma) &&
	                   nde_kv_get_double(kv, "multi", &multi));
	struct unsharp_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->sigma = sigma;
		d->multi = multi;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *unsharp_check(gconstpointer user) {
	const struct unsharp_data *d = user;
	if (!(d->sigma > 0.0 && d->sigma <= MAX_BLUR_SIGMA))
		return g_strdup_printf(_("Sigma must be greater than 0 and at most %g."), MAX_BLUR_SIGMA);
	if (!(fabs(d->multi) <= 1e6))
		return g_strdup(_("The amount must be a number from -1e6 to 1e6."));
	return NULL;
}

// Main command function for unsharp
int process_unsharp(int nb) {
	gchar *end;
	double sigma = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	double multi = g_ascii_strtod(word[2], &end);
	if (end == word[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
		return CMD_ARG_ERROR;
	}
	gboolean mask_aware = FALSE;
	if (word[3] && !g_strcmp0(word[3], "-mask")) {
		mask_aware = TRUE;
	}
	// Allocate and initialize user data
	struct unsharp_data *data = calloc(1, sizeof(struct unsharp_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}


	data->sigma = sigma;
	data->multi = multi;
	if (op_descriptor_refuses(&op_desc_unsharp, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_unsharp;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	// Start the worker thread
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

#define CHECK_KEY_LENGTH(__key__) \
	do { \
		if (strlen(__key__) > 8) { \
			siril_log_error(_("The size of the key can't exceed 8 characters.\n")); \
			g_free(__key__); \
			return CMD_ARG_ERROR; \
		} \
	} while(0)

/**
 * update_key key value [comment]
 * update_key -delete key
 * update_key -modify key newkey
 * update_key -comment comment
 */
int process_update_key(int nb) {
	gchar *key = NULL, *value = NULL, *comment = NULL;

	if (nde_history_edit_refuses_op(_("Changing the header")))
		return CMD_GENERIC_ERROR;

	/* manage options */
	if (word[1][0] == '-') {
		if (!g_strcmp0(word[1], "-delete") && word[2]) {
			key = replace_wide_char(word[2]);
			CHECK_KEY_LENGTH(key);
			updateFITSKeyword(gfit, key, NULL, NULL, NULL, TRUE, FALSE);
		} else if (!g_strcmp0(word[1], "-modify") && word[2] && word[3]) {
			key = replace_wide_char(word[2]);
			CHECK_KEY_LENGTH(key);
			value = replace_wide_char(word[3]);
			updateFITSKeyword(gfit, key, value, NULL, NULL, TRUE, FALSE);
		} else if (!g_strcmp0(word[1], "-comment") && word[2]) {
			comment = replace_wide_char(word[2]);
			updateFITSKeyword(gfit, NULL, NULL, NULL, comment, TRUE, FALSE);
		} else {
			return CMD_ARG_ERROR;
		}

	/* without options */
	} else {
		char valstring[FLEN_VALUE];

		key = replace_wide_char(word[1]);
		CHECK_KEY_LENGTH(key);
		value = replace_wide_char(word[2]);

		process_keyword_string_value(value, valstring, string_has_space(value));

		if (nb == 4)
			comment = replace_wide_char(word[3]);

		updateFITSKeyword(gfit, key, NULL, valstring, comment, TRUE, FALSE);
	}
	gui_iface.refresh_keywords_dialog();

	g_free(key);
	g_free(value);
	g_free(comment);

	return CMD_OK;
}

#define CHECK_KEY_LENGTH_SEQ(__key__, __seq__, __args__) \
	do { \
		if (strlen(__key__) > 8) { \
			siril_log_error(_("The size of the key can't exceed 8 characters.\n")); \
			g_free(__key__); \
			if (!check_seq_is_comseq(__seq__)) \
				free_sequence(__seq__, TRUE); \
			free(__args__); \
			return CMD_ARG_ERROR; \
		} \
	} while(0)

int process_seq_update_key(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	struct keywords_data *args = calloc(1, sizeof(struct keywords_data));
	if (!args) {
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	siril_log_info(_("Updating keywords...\n"));

	/* manage options */
	if (word[2][0] == '-') {
		if (!g_strcmp0(word[2], "-delete") && word[3]) {
			args->FITS_key = replace_wide_char(word[3]);
			CHECK_KEY_LENGTH_SEQ(args->FITS_key, seq, args);
		} else if (!g_strcmp0(word[2], "-modify") && word[3] && word[4]) {
			args->FITS_key = replace_wide_char(word[3]);
			CHECK_KEY_LENGTH_SEQ(args->FITS_key, seq, args);
			args->newkey = replace_wide_char(word[4]);
		} else if (!g_strcmp0(word[2], "-comment") && word[3]) {
			args->comment = replace_wide_char(word[3]);
		} else {
			free(args);
			return CMD_ARG_ERROR;
		}
	/* without options */
	} else {
		char valstring[FLEN_VALUE];

		args->FITS_key = replace_wide_char(word[2]);
		CHECK_KEY_LENGTH_SEQ(args->FITS_key, seq, args);

		args->value = replace_wide_char(word[3]);
		process_keyword_string_value(args->value, valstring, string_has_space(args->value));

		g_free(args->value);
		args->value = g_strdup(valstring);

		if (nb == 5)
			args->comment = replace_wide_char(word[4]);
	}
	start_sequence_keywords(seq, args);

	return CMD_OK;
}

/* Command interpreter function for CCM using generic_image_worker */
int process_ccm(int nb) {
	sequence *seq = NULL;
	char *prefix = NULL;
	int arg_index = 1, offset;
	gboolean is_sequence = (word[0][2] == 'q');

	if (is_sequence) {
		arg_index = 2;
		offset = 1;
		seq = load_sequence(word[1], NULL);
		if (!seq) {
			return CMD_SEQUENCE_NOT_FOUND;
		}
	} else {
		offset = 0;
		if (!single_image_is_loaded())
			return CMD_IMAGE_NOT_FOUND;
	}

	arg_index++;

	// Parse prefix argument for sequences
	while (arg_index < nb && word[arg_index]) {
		char *arg = word[arg_index];
		if (is_sequence && g_str_has_prefix(arg, "-prefix=")) {
			if (prefix) {
				siril_log_message(_("There can be only one prefix argument"));
				free(prefix);
				return CMD_ARG_ERROR;
			}
			char *value = arg + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
			prefix = strdup(value);
		}
		arg_index++;
	}

	// Allocate ccm_data structure
	struct ccm_data *args = new_ccm_data();
	if (!args) {
		PRINT_ALLOC_ERR;
		free(prefix);
		return CMD_GENERIC_ERROR;
	}

	// Parse matrix elements
	gchar *end;
	for (int i = 0; i < 3; i++) {
		for (int j = 0; j < 3; j++) {
			int word_index = 3 * i + j + 1 + offset;
			args->matrix[i][j] = g_ascii_strtod(word[word_index], &end);
			if (end == word[word_index]) {
				siril_log_error(_("Invalid matrix element (%d, %d) %s, aborting.\n"), i, j, word[word_index]);
				free(prefix);
				free_ccm_data(args);
				return CMD_ARG_ERROR;
			}
		}
	}

	// Parse power parameter (optional)
	if (nb > 10 + offset && !g_str_has_prefix(word[10 + offset], "-prefix=")) {
		args->power = g_ascii_strtod(word[10 + offset], &end);
		if (end == word[10 + offset]) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[10 + offset]);
			free(prefix);
			free_ccm_data(args);
			return CMD_ARG_ERROR;
		}
	}

	if (op_descriptor_refuses(&op_desc_ccm, args)) {
		free(prefix);
		free_ccm_data(args);
		return CMD_ARG_ERROR;
	}

	if (is_sequence) {
		// Sequence processing
		args->seq = seq;
		args->seqEntry = prefix ? prefix : strdup("ccm_");
		apply_ccm_to_sequence(args);
		return CMD_OK;
	} else {
		// Single image processing
		if (!isrgb(gfit)) {
			siril_log_error(_("Color Conversion Matrices can only be applied to 3-channel images.\n"));
			free(prefix);
			free_ccm_data(args);
			return CMD_INVALID_IMAGE;
		}

		// Allocate worker args
		struct generic_img_args *worker_args = calloc(1, sizeof(struct generic_img_args));
		if (!worker_args) {
			PRINT_ALLOC_ERR;
			free(prefix);
			free_ccm_data(args);
			return CMD_GENERIC_ERROR;
		}

		worker_args->fit = gfit;
		worker_args->op = &op_desc_ccm;
		worker_args->idle_function = NULL; // Use default idle for commands
		worker_args->verbose = TRUE;
		worker_args->user = args;
		worker_args->max_threads = com.max_thread;
		worker_args->command = TRUE;  // This is being called from a command
		worker_args->command_updates_gfit = TRUE;  // We need gfit to be updated

		free(prefix);

		if (!start_in_new_thread(generic_image_worker, worker_args)) {
			free_generic_img_args(worker_args);
			return CMD_GENERIC_ERROR;
		}

		// Note: We do NOT return CMD_NOTIFY_GFIT_MODIFIED here because
		// command_updates_gfit is set to TRUE, which handles the notification
		return CMD_OK;
	}
}

int process_cd(int nb) {
	long maxpath = get_pathmax();
	char filename[maxpath];
	int retval;

	g_strlcpy(filename, word[1], maxpath - 1);

	expand_home_in_filename(filename, maxpath);
	retval = siril_change_dir(filename, NULL);
	if (!retval){                   /* chdir ok */
		if (!com.script) {          /* if not a script, change GUI WD*/
			if (com.pref.wd)
				g_free(com.pref.wd);
			com.pref.wd = g_strdup(com.wd);
			writeinitfile();
		}
		gui_iface.set_gui_cwd();
	}
	else {   /* chdir failed */
	/*
	 *  if filename does not exist, siril_change_dir(filename, NULL) returns 2,
	 *  ie CMD_NO_WAIT which is "no error"; in a script such an error should be
	 *  considered fatal and end the script.
	 *  So we return CMD_DIR_NOT_FOUND instead:
	 */
		retval = CMD_DIR_NOT_FOUND;
	}
	return retval;
}

int process_wrecons(int nb) {

	float coef[7] = { 0 };

	int nb_chan = gfit->naxes[2];

	g_assert(nb_chan == 1 || nb_chan == 3);

	struct denoise_params denoise;
	denoise_params_init(&denoise);

	int ncoef = 0;
	double number;
	int i = 1;
	/* positional per-layer coefficients (numbers, possibly negative) */
	for (; i < nb && word[i]; i++) {
		if (word[i][0] == '-' && word[i][1] != '\0'
				&& !g_ascii_isdigit((guchar) word[i][1]) && word[i][1] != '.')
			break; /* reached the optional denoising flags */
		if (ncoef >= 7) {
			siril_log_message(_("Too many coefficients (max 7).\n"));
			return CMD_ARG_ERROR;
		}
		if (!number_in_range(word[i], word[i], -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
			return CMD_ARG_ERROR;
		coef[ncoef++] = number;
	}
	/* optional denoising flags */
	for (; i < nb && word[i]; i++) {
		char *arg = word[i];
		if (!strcmp(arg, "-denoise"))
			denoise.enabled = TRUE;
		else if (!strcmp(arg, "-bishrink"))
			denoise.method = WD_BISHRINK;
		else if (!strcmp(arg, "-threshold"))
			denoise.method = WD_THRESHOLD;
		else if (!strcmp(arg, "-soft"))
			denoise.soft = TRUE;
		else if (!strcmp(arg, "-hard"))
			denoise.soft = FALSE;
		else if (!strcmp(arg, "-perband"))
			denoise.sigma_source = WD_SIGMA_PER_BAND;
		else if (!strcmp(arg, "-anscombe"))
			denoise.anscombe = TRUE;
		else if (g_str_has_prefix(arg, "-k=")) {
			if (!number_in_range(arg + 3, arg, -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
				return CMD_ARG_ERROR;
			denoise.k = number;
		} else if (arg[0] == '-' && arg[1] == 'f' && g_ascii_isdigit((guchar) arg[2])
				&& arg[3] == '=') {
			int idx = arg[2] - '1';
			if (idx < 0 || idx > 5) {
				siril_log_message(_("Wrong parameters.\n"));
				return CMD_ARG_ERROR;
			}
			if (!number_in_range(arg + 4, arg, -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
				return CMD_ARG_ERROR;
			denoise.f[idx] = number;
		} else {
			siril_log_message(_("Unknown parameter %s.\n"), arg);
			return CMD_ARG_ERROR;
		}
	}

	struct wrecons_data *wrecons_args = calloc(1, sizeof(struct wrecons_data));
	wrecons_args->destroy_fn = free_wrecons_data;
	wrecons_args->nb_chan = nb_chan;
	for (int j = 0; j < 7; j++)
		wrecons_args->coef[j] = coef[j];
	wrecons_args->denoise = denoise;

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_wrecons;
	args->verbose = TRUE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	args->user = wrecons_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* Shared option parsing for the atrous / seqatrous commands. Starting at word
 * index `start`, reads optional positional per-layer reconstruction coefficients
 * (numbers, possibly negative; default 1.0 = neutral) followed by the denoising
 * flags. When allow_prefix is set, -prefix= is accepted and written to *prefix
 * (freeing the previous value). Returns CMD_OK or an error code. */
static int parse_atrous_options(int start, int nb, float coef[7],
		gboolean *anscombe, struct denoise_params *denoise,
		gboolean allow_prefix, char **prefix) {
	int i = start;
	int ncoef = 0;
	double number;
	/* positional per-layer coefficients (numbers, possibly negative) */
	for (; i < nb && word[i]; i++) {
		if (word[i][0] == '-' && word[i][1] != '\0'
				&& !g_ascii_isdigit((guchar) word[i][1]) && word[i][1] != '.')
			break; /* reached the optional flags */
		if (ncoef >= 7) {
			siril_log_message(_("Too many coefficients (max 7).\n"));
			return CMD_ARG_ERROR;
		}
		if (!number_in_range(word[i], word[i], -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
			return CMD_ARG_ERROR;
		coef[ncoef++] = number;
	}
	/* optional flags */
	for (; i < nb && word[i]; i++) {
		char *arg = word[i];
		if (!strcmp(arg, "-denoise"))
			denoise->enabled = TRUE;
		else if (!strcmp(arg, "-bishrink"))
			denoise->method = WD_BISHRINK;
		else if (!strcmp(arg, "-threshold"))
			denoise->method = WD_THRESHOLD;
		else if (!strcmp(arg, "-soft"))
			denoise->soft = TRUE;
		else if (!strcmp(arg, "-hard"))
			denoise->soft = FALSE;
		else if (!strcmp(arg, "-perband"))
			denoise->sigma_source = WD_SIGMA_PER_BAND;
		else if (!strcmp(arg, "-anscombe"))
			*anscombe = TRUE;
		else if (g_str_has_prefix(arg, "-k=")) {
			if (!number_in_range(arg + 3, arg, -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
				return CMD_ARG_ERROR;
			denoise->k = number;
		} else if (arg[0] == '-' && arg[1] == 'f' && g_ascii_isdigit((guchar) arg[2])
				&& arg[3] == '=') {
			int idx = arg[2] - '1';
			if (idx < 0 || idx > 5) {
				siril_log_message(_("Wrong parameters.\n"));
				return CMD_ARG_ERROR;
			}
			if (!number_in_range(arg + 4, arg, -MAX_ATROUS_VALUE, MAX_ATROUS_VALUE, &number))
				return CMD_ARG_ERROR;
			denoise->f[idx] = number;
		} else if (allow_prefix && g_str_has_prefix(arg, "-prefix=")) {
			char *value = arg + 8;
			if (value[0] == '\0') {
				siril_log_message(_("Missing argument to %s.\n"), arg);
				return CMD_ARG_ERROR;
			}
			free(*prefix);
			*prefix = strdup(value);
		} else {
			siril_log_message(_("Unknown parameter %s.\n"), arg);
			return CMD_ARG_ERROR;
		}
	}
	/* the reconstruction must invert the same domain the decomposition used */
	denoise->anscombe = *anscombe;
	return CMD_OK;
}

int process_atrous(int nb) {
	gchar *end1, *end2;
	int nbr_plan = g_ascii_strtoull(word[1], &end1, 10);
	int type = g_ascii_strtoull(word[2], &end2, 10);

	if (end2 == word[2] || (type != TO_PAVE_LINEAR && type != TO_PAVE_BSPLINE)) {
		siril_log_message(_("Wavelet: type must be %d or %d\n"), TO_PAVE_LINEAR, TO_PAVE_BSPLINE);
		return CMD_ARG_ERROR;
	}
	int mins = min(gfit->rx, gfit->ry);
	int maxplan = log(mins) / log(2) - 2;
	if (end1 == word[1] || nbr_plan < 2 || nbr_plan > maxplan) {
		siril_log_message(_("Wavelet: number of plans must be between 2 and %d for this image size\n"),
				maxplan);
		return CMD_ARG_ERROR;
	}

	image_cfa_warning_check();

	struct atrous_data *args = calloc(1, sizeof(struct atrous_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->destroy_fn = free_atrous_data;
	args->fit = gfit;
	args->nbr_plan = nbr_plan;
	args->type = type;
	for (int i = 0; i < 7; i++)
		args->coef[i] = 1.f;
	denoise_params_init(&args->denoise);

	int ret = parse_atrous_options(3, nb, args->coef, &args->anscombe,
			&args->denoise, FALSE, NULL);
	if (ret != CMD_OK) {
		free_atrous_data(args);
		return ret;
	}

	struct generic_img_args *gargs = calloc(1, sizeof(struct generic_img_args));
	gargs->fit = gfit;
	gargs->op = &op_desc_atrous;
	gargs->verbose = TRUE;
	gargs->command = TRUE;
	gargs->command_updates_gfit = TRUE;
	gargs->user = args;
	if (!start_in_new_thread(generic_image_worker, gargs)) {
		free_generic_img_args(gargs); /* also frees args via its destructor */
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_seqatrous(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;

	gchar *end1, *end2;
	int nbr_plan = g_ascii_strtoull(word[2], &end1, 10);
	int type = g_ascii_strtoull(word[3], &end2, 10);

	if (end2 == word[3] || (type != TO_PAVE_LINEAR && type != TO_PAVE_BSPLINE)) {
		siril_log_message(_("Wavelet: type must be %d or %d\n"), TO_PAVE_LINEAR, TO_PAVE_BSPLINE);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	int mins = min(seq->rx, seq->ry);
	int maxplan = log(mins) / log(2) - 2;
	if (end1 == word[2] || nbr_plan < 2 || nbr_plan > maxplan) {
		siril_log_message(_("Wavelet: number of plans must be between 2 and %d for this image size\n"),
				maxplan);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	struct atrous_data *args = calloc(1, sizeof(struct atrous_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ALLOC_ERROR;
	}
	args->destroy_fn = free_atrous_data;
	args->seq = seq;
	args->nbr_plan = nbr_plan;
	args->type = type;
	args->seqEntry = strdup("wv_");
	for (int i = 0; i < 7; i++)
		args->coef[i] = 1.f;
	denoise_params_init(&args->denoise);

	int ret = parse_atrous_options(4, nb, args->coef, &args->anscombe,
			&args->denoise, TRUE, &args->seqEntry);
	if (ret != CMD_OK) {
		free_atrous_data(args); /* frees seqEntry */
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return ret;
	}

	sequence_cfa_warning_check(seq);
	apply_atrous_to_sequence(args);
	return CMD_OK;
}

int process_ght_args(int nb, gboolean ght_seq, gboolean *mask_aware, int stretchtype, ght_params *params, struct ght_data *seqdata) {
	int stretch_colourmodel = COL_INDEP;
	gboolean do_red = TRUE;
	gboolean do_green = TRUE;
	gboolean do_blue = TRUE;
	clip_mode_t clip_mode = RGBBLEND;
	*mask_aware = FALSE;
	double D = NAN, B = 0.0 , LP = 0.0, SP = 0.0, HP = 1.0, BP = NAN;

	for (int i = (ght_seq ? 2 : 1) ; i < nb ; i++) {
		char *arg = word[i], *end;
		if (!word[i])
			break;
		if (!strcmp(arg, "R")) {
			do_green = FALSE;
			do_blue = FALSE;
		}
		else if (!strcmp(arg, "G")) {
			do_red = FALSE;
			do_blue = FALSE;
		}
		else if (!strcmp(arg, "B")) {
			do_green = FALSE;
			do_red = FALSE;
		}
		else if (!strcmp(arg, "RG")) {
			do_blue = FALSE;
		}
		else if (!strcmp(arg, "RB")) {
			do_green = FALSE;
		}
		else if (!strcmp(arg, "GB")) {
			do_red = FALSE;
		}
		else if (!g_strcmp0(arg, "-mask")) {
			*mask_aware = TRUE;
		}
		else if (g_str_has_prefix(word[i], "-clipmode=")) {
			char *argument = word[i] + 10;
			if (!g_ascii_strncasecmp(argument, "clip", 4))
				clip_mode = CLIP;
			else if (!g_ascii_strncasecmp(argument, "rescale", 7))
				clip_mode = RESCALE;
			else if (!g_ascii_strncasecmp(argument, "globalrescale", 13))
				clip_mode = RESCALEGLOBAL;
			else if (!g_ascii_strncasecmp(argument, "rgbblend", 8))
				clip_mode = RGBBLEND;
			else {
				siril_log_error(_("Error, unknown clip mode %s specified\n"), argument);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[i], "-prefix=")) {
			if (ght_seq) {
				char *current = word[i], *value;
				value = current + 8;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
				seqdata->seqEntry = strdup(value);
			} else {
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg,"-BP=")) {
			if (stretchtype == STRETCH_LINEAR) {
				arg += 4;
				BP = g_ascii_strtod(arg, &end);
			} else {
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-sat")) {
			stretch_colourmodel = COL_SAT;
		}
		else {
			if (stretchtype == STRETCH_LINEAR) {
				return CMD_ARG_ERROR;
			}
			else if (g_str_has_prefix(arg, "-human")) {
				stretch_colourmodel = COL_HUMANLUM;
			}
			else if (g_str_has_prefix(arg, "-even")) {
				stretch_colourmodel = COL_EVENLUM;
			}
			else if (g_str_has_prefix(arg, "-indep")) {
				stretch_colourmodel = COL_INDEP;
			}
			else if (g_str_has_prefix(arg,"-D=")) {
				arg += 3;
				D = g_ascii_strtod(arg, &end);
			}
			else if (g_str_has_prefix(arg,"-B=")) {
				if (stretchtype == STRETCH_PAYNE_NORMAL || stretchtype == STRETCH_PAYNE_INVERSE) {
					arg += 3;
					B = g_ascii_strtod(arg, &end);
					if (fabs(B) < 1.e-3f)
						B = 0.f;
				} else {
					return CMD_ARG_ERROR;
				}
			}
			else if (g_str_has_prefix(arg,"-LP=")) {
				arg += 4;
				LP = g_ascii_strtod(arg, &end);
			}
			else if (g_str_has_prefix(arg,"-SP=")) {
				arg += 4;
				SP = g_ascii_strtod(arg, &end);
			}
			else if (g_str_has_prefix(arg,"-HP=")) {
				arg += 4;
				HP = g_ascii_strtod(arg, &end);
			}
		}
	}
	if (stretchtype == STRETCH_LINEAR) {
		if (BP != BP) {
			siril_log_error(_("Error: BP must be specified between 0.0 and 1.0 using -BP=\n"));
			return CMD_WRONG_N_ARG;
		}
		D = 0.0;
		B = 0.0;
		LP = 0.0;
		SP = 0.0;
		HP = 0.0;
	} else {
		if (D != D) {
			siril_log_error(_("Error: D must be specified between 0.0 and 1.0 using -D=\n"));
			return CMD_WRONG_N_ARG;
		}

		if (stretchtype != STRETCH_PAYNE_NORMAL && stretchtype != STRETCH_PAYNE_INVERSE)
			B = 0.0;
		if (D <= 0. || D > 10.) {
			siril_log_error(_("Error: D must be > 0.0 and <= 10.0.\n"));
			return CMD_ARG_ERROR;
		}
		BP = 0.0;
	}

	params->B = (float) B;
	params->D = (float) expm1(D);
	params->LP = (float) LP;
	params->SP = (float) SP;
	params->HP = (float) HP;
	params->BP = (float) BP;
	params->stretchtype = stretchtype;
	params->payne_colourstretchmodel = stretch_colourmodel;
	params->do_red = do_red;
	params->do_green = do_green;
	params->do_blue = do_blue;
	params->clip_mode = clip_mode;

	const struct ght_data typed = { .params_ght = params };
	if (op_descriptor_refuses(&op_desc_ghs, &typed))
		return CMD_ARG_ERROR;
	gui_iface.set_busy(TRUE);
	return CMD_OK;
}

int process_seq_ghs(int nb, int stretchtype) {

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		siril_log_error(_("Error: cannot open sequence\n"));
		return CMD_SEQUENCE_NOT_FOUND;
	}

	ght_params *params = calloc(1, sizeof(ght_params));
	if (!params) {
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_ALLOC_ERROR;
	}

	struct ght_data *seqdata = calloc(1, sizeof(struct ght_data));
	if (!seqdata) {
		free(params);
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_ALLOC_ERROR;
	} else {
		seqdata->seq = seq;
		seqdata->params_ght = params;
	}

	gboolean mask_aware; // we don't use it for the sequence processing but need to provide it to process_ght_args
	int retval = process_ght_args(nb, TRUE, &mask_aware, stretchtype, params, seqdata);
	if (retval) {
		free(params);
		free(seqdata->seqEntry);
		free(seqdata);
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	if (params->payne_colourstretchmodel == COL_SAT && seq->nb_layers != 3) {
		siril_log_error(_("Error: cannot apply saturation stretch to mono images.\n"));
		free(params);
		free(seqdata->seqEntry);
		free(seqdata);
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	if (!seqdata->seqEntry)
		seqdata->seqEntry = strdup("stretch_");
	sequence_cfa_warning_check(seq);
	apply_ght_to_sequence(seqdata);
	return CMD_OK;
}

int process_seq_ght(int nb) {
	return process_seq_ghs(nb, STRETCH_PAYNE_NORMAL);
}

int process_seq_invght(int nb) {
	return process_seq_ghs(nb, STRETCH_PAYNE_INVERSE);
}

int process_seq_modasinh(int nb) {
	return process_seq_ghs(nb, STRETCH_ASINH);
}

int process_seq_invmodasinh(int nb) {
	return process_seq_ghs(nb, STRETCH_INVASINH);
}

int process_seq_linstretch(int nb) {
	return process_seq_ghs(nb, STRETCH_LINEAR);
}

int process_mtf(int nb) {
	struct mtf_params params;
	gboolean inverse = word[0][0] == 'i' || word[0][0] == 'I';
	gboolean mask_aware = FALSE;
	gchar *end1, *end2, *end3;
	params.shadows = g_ascii_strtod(word[1], &end1);
	params.midtones = g_ascii_strtod(word[2], &end2);
	params.highlights = g_ascii_strtod(word[3], &end3);
	params.do_red = TRUE;
	params.do_green = TRUE;
	params.do_blue = TRUE;

	const struct mtf_data typed = { .params = params, .linked = TRUE };
	if (end1 == word[1] || end2 == word[2] || end3 == word[3] || op_descriptor_refuses(&op_desc_mtf, &typed)) {
		siril_log_error(_("Invalid argument to %s, aborting.\n"), word[0]);
		return CMD_ARG_ERROR;
	}

	// Parse optional arguments (channel and/or -mask flag)
	for (int i = 4; word[i]; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!strcmp(word[i], "R")) {
			params.do_green = FALSE;
			params.do_blue = FALSE;
		} else if (!strcmp(word[i], "G")) {
			params.do_red = FALSE;
			params.do_blue = FALSE;
		} else if (!strcmp(word[i], "B")) {
			params.do_green = FALSE;
			params.do_red = FALSE;
		} else if (!strcmp(word[i], "RG")) {
			params.do_blue = FALSE;
		} else if (!strcmp(word[i], "RB")) {
			params.do_green = FALSE;
		} else if (!strcmp(word[i], "GB")) {
			params.do_red = FALSE;
		}
	}

	image_cfa_warning_check();

	// Create data structure
	struct mtf_data *data = create_mtf_data();
	if (!data) {
		return CMD_ALLOC_ERROR;
	}

	data->fit = gfit;
	data->params = params;
	data->auto_display_compensation = FALSE;
	data->is_preview = FALSE;

	// Create generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		destroy_mtf_data(data);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = inverse ? &op_desc_mtf_inverse : &op_desc_mtf;
	args->idle_function = NULL;  // No idle in command mode
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	siril_log_message(_("Applying MTF with values %f, %f, %f\n"),
		params.shadows, params.midtones, params.highlights);

	return CMD_OK;
}

int process_ghs(int nb, int stretchtype) {
	ght_params *params = calloc(1, sizeof(ght_params));
	if (!params)
		return CMD_ALLOC_ERROR;

	struct ght_data *seqdata = NULL;
	gboolean mask_aware;
	int retval = process_ght_args(nb, FALSE, &mask_aware, stretchtype, params, seqdata);
	if (retval) {
		free(params);
		return CMD_ARG_ERROR;
	}

	if (params->payne_colourstretchmodel == COL_SAT && gfit->naxes[2] != 3) {
		siril_log_error(_("Error: cannot apply saturation stretch to a mono image.\n"));
		free(params);
		return CMD_ARG_ERROR;
	}

	image_cfa_warning_check();

	// Create data structure
	struct ght_data *data = create_ght_data();
	if (!data) {
		free(params);
		return CMD_ALLOC_ERROR;
	}

	data->fit = gfit;
	data->params_ght = params;  // Take ownership of params
	data->auto_display_compensation = FALSE;
	data->is_preview = FALSE;

	// Create generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		destroy_ght_data(data);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_ghs;
	args->mem_ratio = (params->payne_colourstretchmodel == COL_SAT) ? 2.0f : 1.0f;
	args->idle_function = NULL;  // No idle in command mode
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	/* The worker fills HISTORY, and frees params */

	return CMD_OK;
}

/* Data, hook, and log_hook for the unlinked autoghs path */
struct autoghs_unlinked_data {
	void (*destroy_fn)(void *);  /* Must be first member */
	float shadows_clipping;
	float amount;
	float b, hp, lp;
	clip_mode_t clip_mode;
};

static int autoghs_unlinked_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct autoghs_unlinked_data *data = (struct autoghs_unlinked_data *)args->user;
	int nb_channels = (int)fit->naxes[2];
	imstats *stats[3] = { NULL };
	int ret = compute_all_channels_statistics_single_image(fit, STATS_BASIC, MULTI_THREADED, stats);
	if (ret) {
		for (int i = 0; i < nb_channels; ++i)
			free_stats(stats[i]);
		return 1;
	}
	for (int i = 0; i < nb_channels; ++i) {
		if (stats[i]) {
			float SP = stats[i]->median + data->shadows_clipping * stats[i]->sigma;
			if (fit->type == DATA_USHORT)
				SP *= (fit->orig_bitpix == BYTE_IMG) ? INV_UCHAR_MAX_SINGLE : INV_USHRT_MAX_SINGLE;
			SP = autoghs_limit_SP(SP, data->lp, data->hp);
			siril_log_message(_("Symmetry point for channel %d: SP=%f\n"), i, SP);
			ght_params params = {
				.B = data->b, .D = data->amount, .LP = data->lp, .SP = SP,
				.HP = data->hp, .BP = 0.0f,
				.stretchtype = STRETCH_PAYNE_NORMAL,
				.payne_colourstretchmodel = COL_INDEP,
				.do_red = TRUE, .do_green = TRUE, .do_blue = TRUE,
				.clip_mode = data->clip_mode
			};
			apply_ght_to_fits_channel(fit, fit, i, &params, TRUE);
			free_stats(stats[i]);
		}
	}
	return 0;
}

static gchar *autoghs_unlinked_log_hook(gpointer p, log_hook_detail detail) {
	struct autoghs_unlinked_data *data = (struct autoghs_unlinked_data *)p;
	return g_strdup_printf("AutoGHS (k.sigma: %.2f, amount: %.2f, local: %.1f [%.2f, %.2f])",
			data->shadows_clipping, data->amount, data->b, data->lp, data->hp);
}

/* NDE serializers.  autoghs_unlinked_hook reads
 * shadows_clipping, amount, b, hp, lp, clip_mode; SP is derived per-channel
 * from image statistics at replay time, not stored.  The struct uses
 * destroy_fn = free (POD, no owned pointers). */
static gchar *autoghs_unlinked_serialize(gconstpointer user) {
	const struct autoghs_unlinked_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "shadows_clipping", d->shadows_clipping);
	nde_kv_add_float(kv, "amount", d->amount);
	nde_kv_add_float(kv, "b", d->b);
	nde_kv_add_float(kv, "hp", d->hp);
	nde_kv_add_float(kv, "lp", d->lp);
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "clip_mode", d->clip_mode);
	return nde_kv_end(kv);
}

static gpointer autoghs_unlinked_deserialize(const gchar *blob, int version) {
	if (version > op_desc_autoghs_unlinked.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	struct autoghs_unlinked_data tmp = { 0 };
	gint64 clip_mode;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "shadows_clipping", &tmp.shadows_clipping) &&
	                   nde_kv_get_float(kv, "amount", &tmp.amount) &&
	                   nde_kv_get_float(kv, "b", &tmp.b) &&
	                   nde_kv_get_float(kv, "hp", &tmp.hp) &&
	                   nde_kv_get_float(kv, "lp", &tmp.lp) &&
	                   nde_kv_get_int(kv, "clip_mode", &clip_mode));
	struct autoghs_unlinked_data *d = calloc(1, sizeof(*d));
	if (d) {
		*d = tmp;
		d->clip_mode = (clip_mode_t)clip_mode;
		d->destroy_fn = free;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *autoghs_unlinked_check(gconstpointer user) {
	const struct autoghs_unlinked_data *d = user;
	if (!isfinite(d->shadows_clipping))
		return g_strdup(_("The shadows clipping must be a finite number."));
	if (!(d->amount >= 0.f && d->amount <= 22100.f))
		return g_strdup(_("The stretch amount must be in the range [0, 22026], which is exp(10) - 1."));
	if (!(d->b >= -5.f && d->b <= 15.f))
		return g_strdup(_("Error: B must be >= -5.0 and <= 15.0."));
	if (!(d->lp >= 0.f && d->lp <= 1.f && d->hp >= 0.f && d->hp <= 1.f))
		return g_strdup(_("The protections of shadows and highlights must be in the range [0, 1]."));
	if (d->lp > d->hp)
		return g_strdup(_("The shadow protection must be lower than the highlight protection, aborting."));
	if (d->clip_mode < CLIP || d->clip_mode > RESCALEGLOBAL)
		return g_strdup(_("Unknown clip mode."));
	return NULL;
}

int process_autoghs(int nb) {
	int argidx = 1;
	gboolean linked = FALSE, mask_aware = FALSE;
	clip_mode_t clip_mode = RGBBLEND;
	float shadows_clipping, b = 13.0f, hp = 0.7f, lp = 0.0f;

	if (!g_strcmp0(word[1], "-linked")) {
		linked = TRUE;
		argidx++;
	}

	gchar *end = NULL;
	shadows_clipping = g_ascii_strtod(word[argidx], &end);
	if (end == word[argidx]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
		return CMD_ARG_ERROR;
	}
	argidx++;

	float amount = g_ascii_strtod(word[argidx], &end);
	if (end == word[argidx]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
		return CMD_ARG_ERROR;
	}
	argidx++;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-b=")) {
			char *arg = word[argidx] + 3;
			b = g_ascii_strtod(arg, &end);
			if (fabsf(b) < 1.e-3f)
				b = 0.f;
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-hp=")) {
			char *arg = word[argidx] + 4;
			hp = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-lp=")) {
			char *arg = word[argidx] + 4;
			lp = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-clipmode=")) {
			char *argument = word[argidx] + 10;
			if (!g_ascii_strncasecmp(argument, "clip", 4))
				clip_mode = CLIP;
			else if (!g_ascii_strncasecmp(argument, "rescale", 7))
				clip_mode = RESCALE;
			else if (!g_ascii_strncasecmp(argument, "globalrescale", 13))
				clip_mode = RESCALEGLOBAL;
			else if (!g_ascii_strncasecmp(argument, "rgbblend", 8))
				clip_mode = RGBBLEND;
			else {
				siril_log_error(_("Error, unknown clip mode %s specified\n"), argument);
				return CMD_ARG_ERROR;
			}
		}
		else if (!g_strcmp0(word[argidx], "-mask")) {
			mask_aware = TRUE;
		}
		argidx++;
	}
	const struct autoghs_unlinked_data typed = { .shadows_clipping = shadows_clipping, .amount = amount,
		.b = b, .hp = hp, .lp = lp, .clip_mode = clip_mode };
	if (op_descriptor_refuses(&op_desc_autoghs_unlinked, &typed))
		return CMD_ARG_ERROR;

	image_cfa_warning_check();

	if (linked) {
		float SP;
		if (!autoghs_linked_SP(gfit, shadows_clipping, lp, hp, &SP))
			return CMD_GENERIC_ERROR;

		// Create data structure for linked processing
		struct ght_data *data = create_ght_data();
		if (!data) {
			return CMD_ALLOC_ERROR;
		}

		data->fit = gfit;
		data->params_ght = malloc(sizeof(ght_params));
		if (!data->params_ght) {
			destroy_ght_data(data);
			return CMD_ALLOC_ERROR;
		}

		data->params_ght->B = b;
		data->params_ght->D = amount;
		data->params_ght->LP = lp;
		data->params_ght->SP = SP;
		data->params_ght->HP = hp;
		data->params_ght->BP = 0.0;
		data->params_ght->stretchtype = STRETCH_PAYNE_NORMAL;
		data->params_ght->payne_colourstretchmodel = COL_INDEP;
		data->params_ght->do_red = TRUE;
		data->params_ght->do_green = TRUE;
		data->params_ght->do_blue = TRUE;
		data->params_ght->clip_mode = clip_mode;
		data->automatic = TRUE;
		data->shadows_clipping = shadows_clipping;
		data->auto_display_compensation = FALSE;
		data->is_preview = FALSE;

		// Create generic_img_args
		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		if (!args) {
			destroy_ght_data(data);
			return CMD_ALLOC_ERROR;
		}

		args->fit = gfit;
		args->op = &op_desc_autoghs;
		args->idle_function = NULL;  // No idle in command mode
		args->command_updates_gfit = TRUE;
		args->command = TRUE;
		args->verbose = TRUE;
		args->user = data;
		args->mask_aware = mask_aware;
		args->max_threads = com.max_thread;

		if (!start_in_new_thread(generic_image_worker, args)) {
			free_generic_img_args(args);
			return CMD_GENERIC_ERROR;
		}

	} else {
		/* Unlinked mode: the hook computes the statistics of the image it
		 * receives, keeping all gfit access inside the worker */
		struct autoghs_unlinked_data *data = calloc(1, sizeof(struct autoghs_unlinked_data));
		if (!data)
			return CMD_ALLOC_ERROR;
		data->destroy_fn = free;
		data->shadows_clipping = shadows_clipping;
		data->amount = amount;
		data->b = b;
		data->hp = hp;
		data->lp = lp;
		data->clip_mode = clip_mode;

		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		if (!args) {
			free(data);
			return CMD_ALLOC_ERROR;
		}
		args->fit = gfit;
		args->op = &op_desc_autoghs_unlinked;
		args->command_updates_gfit = TRUE;
		args->command = TRUE;
		args->verbose = TRUE;
		args->user = data;
		args->mask_aware = mask_aware;
		args->max_threads = com.max_thread;

		if (!start_in_new_thread(generic_image_worker, args)) {
			free_generic_img_args(args);
			return CMD_GENERIC_ERROR;
		}
	}

	return CMD_OK;
}

int process_autostretch(int nb) {
	int arg_index = 1;
	gboolean linked = FALSE;
	gboolean mask_aware = FALSE;

	/* Parse optional flags (order-independent) */
	while (arg_index < nb) {
		if (!strcmp(word[arg_index], "-linked")) {
			linked = TRUE;
			arg_index++;
		} else if (!strcmp(word[arg_index], "-mask")) {
			mask_aware = TRUE;
			arg_index++;
		} else {
			break; /* first non-flag argument */
		}
	}

	gchar *end = NULL;
	float shadows_clipping = AS_DEFAULT_SHADOWS_CLIPPING;
	if (nb > arg_index) {
		shadows_clipping = g_ascii_strtod(word[arg_index], &end);
		if (end == word[arg_index]) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[arg_index]);
			return CMD_ARG_ERROR;
		}
		arg_index++;
	}

	float target_bg = AS_DEFAULT_TARGET_BACKGROUND;
	if (nb > arg_index) {
		target_bg = g_ascii_strtod(word[arg_index], &end);
		if (end == word[arg_index]) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[arg_index]);
			return CMD_ARG_ERROR;
		}
	}
	const struct mtf_data typed = { .automatic = TRUE, .shadows_clipping = shadows_clipping, .target_bg = target_bg };
	if (op_descriptor_refuses(&op_desc_mtf, &typed))
		return CMD_ARG_ERROR;

	siril_log_message(_("Computing %s auto-stretch with values %f and %f\n"),
			linked ? _("linked") : _("unlinked"), shadows_clipping, target_bg);

	image_cfa_warning_check();

	/* Create data structure */
	struct mtf_data *data = create_mtf_data();
	if (!data) {
		return CMD_ALLOC_ERROR;
	}
	data->fit = gfit;
	data->auto_display_compensation = FALSE;
	data->is_preview = FALSE;
	data->linked = linked;

	/* Create generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		destroy_mtf_data(data);
		return CMD_ALLOC_ERROR;
	}

	/* Compute the autostretch parameters */
	data->automatic = TRUE;
	data->shadows_clipping = shadows_clipping;
	data->target_bg = target_bg;
	if (mtf_calculate_automatic(data, gfit)) {
		siril_log_error(_("Autostretch: there is not enough memory for the statistics of the image\n"));
		destroy_mtf_data(data);
		free(args);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_mtf;
	args->idle_function = NULL;  // No idle in command mode
	args->description = _("Autostretch");
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_ght(int nb) {
	return process_ghs(nb, STRETCH_PAYNE_NORMAL);
}

int process_invght(int nb) {
	return process_ghs(nb, STRETCH_PAYNE_INVERSE);
}

int process_modasinh(int nb) {
	return process_ghs(nb, STRETCH_ASINH);
}

int process_invmodasinh(int nb) {
	return process_ghs(nb, STRETCH_INVASINH);
}

int process_linstretch(int nb) {
	return process_ghs(nb, STRETCH_LINEAR);
}

int process_wavelet(int nb) {
	gchar *end1, *end2;
	int Nbr_Plan = g_ascii_strtoull(word[1], &end1, 10);
	int Type_Transform = g_ascii_strtoull(word[2], &end2, 10);

	if (end2 == word[2] || (Type_Transform != TO_PAVE_LINEAR && Type_Transform != TO_PAVE_BSPLINE)) {
		siril_log_message(_("Wavelet: type must be %d or %d\n"), TO_PAVE_LINEAR, TO_PAVE_BSPLINE);
		return CMD_ARG_ERROR;
	}

	/* Dimension-based plan validation: read rx/ry briefly for argument checking */
	int mins = min(gfit->rx, gfit->ry);
	int maxplan = log(mins) / log(2) - 2;
	if (end1 == word[1] || Nbr_Plan < 1) {
		siril_log_error(_("Wavelet: the number of plans must be at least 1\n"));
		return CMD_ARG_ERROR;
	}
	if (Nbr_Plan > maxplan) {
		siril_log_message(_("Wavelet: maximum number of plans for this image size is %d\n"),
				maxplan);
		return CMD_ARG_ERROR;
	}

	image_cfa_warning_check();

	struct wavelet_transform_data *args = calloc(1, sizeof(struct wavelet_transform_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->Nbr_Plan = Nbr_Plan;
	args->Type_Transform = Type_Transform;
	for (int i = 3; i < nb && word[i]; i++) {
		if (!strcmp(word[i], "-anscombe"))
			args->anscombe = TRUE;
		else {
			siril_log_message(_("Unknown parameter %s.\n"), word[i]);
			free(args);
			return CMD_ARG_ERROR;
		}
	}

	if (!start_in_new_thread(wavelet_transform_worker, args)) {
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

static int log_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	return loglut(fit);
}

/* stretch.log is paramless (args->user is NULL, the hook calls loglut(fit)
 * unconditionally); it uses the shared paramless serializer pair. */

int process_log(int nb){
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_logstretch;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->verbose = FALSE;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_linear_match(int nb) {
	gchar *end1, *end2;
	double low = g_ascii_strtod(word[2], &end1);
	double high = g_ascii_strtod(word[3], &end2);

	if (end1 == word[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
		return CMD_ARG_ERROR;
	}

	if (end2 == word[3]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[3]);
		return CMD_ARG_ERROR;
	}

	const struct linear_match_data typed = { .low = low, .high = high };
	if (op_descriptor_refuses(&op_desc_linear_match, &typed))
		return CMD_ARG_ERROR;

	fits ref = { 0 };
	if (readfits(word[1], &ref, NULL, gfit->type == DATA_FLOAT))
		return CMD_INVALID_IMAGE;

	struct linear_match_data *data = new_linear_match_data(&ref, low, high, word[1]);
	if (!data) {
		clearfits(&ref);
		return CMD_ALLOC_ERROR;
	}

	image_cfa_warning_check();

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free_linear_match_data(data);
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_linear_match;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->verbose = TRUE;
	args->user = data;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_asinh(int nb) {
	gboolean human_luminance = FALSE;
	clip_mode_t clip_mode = RGBBLEND;
	gchar *end;
	int arg_offset = 1;
	if (!strcmp(word[1], "-human")) {
		human_luminance = TRUE;
		arg_offset++;
	}
	if (nb <= arg_offset)
		return CMD_WRONG_N_ARG;
	double beta = g_ascii_strtod(word[arg_offset], &end);
	if (end == word[arg_offset] || beta < 1.0) {
		siril_log_error(_("Stretch must be greater than or equal to 1\n"));
		return CMD_ARG_ERROR;
	}
	arg_offset++;

	double offset = 0.0;
	gboolean use_mask = FALSE;
	while (arg_offset < nb) {
		if (g_str_has_prefix(word[arg_offset], "-clipmode=")) {
			char *argument = word[arg_offset] + 10;
			if (!g_ascii_strncasecmp(argument, "clip", 4))
				clip_mode = CLIP;
			else if (!g_ascii_strncasecmp(argument, "rescale", 7))
				clip_mode = RESCALE;
			else if (!g_ascii_strncasecmp(argument, "globalrescale", 13))
				clip_mode = RESCALEGLOBAL;
			else if (!g_ascii_strncasecmp(argument, "rgbblend", 8))
				clip_mode = RGBBLEND;
			else {
				siril_log_error(_("Invalid clip mode %s, aborting.\n"), argument);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(word[arg_offset], "-mask")) {
			use_mask = TRUE;
		} else {
			offset = g_ascii_strtod(word[arg_offset], &end);
			if (end == word[arg_offset]) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[arg_offset]);
				return CMD_ARG_ERROR;
			}
		}
		arg_offset++;
	}
	const asinh_params typed = { .beta = beta, .offset = offset, .clip_mode = clip_mode };
	if (op_descriptor_refuses(&op_desc_asinh, &typed))
		return CMD_ARG_ERROR;

	gui_iface.set_busy(TRUE);
	image_cfa_warning_check();

	// Allocate parameters
	asinh_params *params = calloc(1, sizeof(asinh_params));
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->beta = beta;
	params->offset = offset;
	params->human_luminance = human_luminance;
	params->clip_mode = clip_mode;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_asinh;
	args->idle_function = NULL; // No idle function for synchronous execution
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = FALSE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->mask_aware = use_mask;
	args->for_preview = FALSE;

	// Run synchronously by calling the worker directly
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	/* Read the return value from the worker's cached result, NOT from args:
	 * for a command in GUI mode generic_image_worker disposes of args through a
	 * synchronous completion idle (execute_idle_sync → free_generic_img_args)
	 * before start_in_new_thread returns, so args->retval here is a
	 * use-after-free.  It is benign headless (the freed value stays 0) but the
	 * live GUI main loop can reuse the block, yielding a spurious non-zero and
	 * a false "failed" (seen intermittently from python scripts). */
	int retval = GPOINTER_TO_INT(waiting_for_thread());

	// Resources are freed at the end of the generic image worker

	if (retval != 0) {
		siril_log_error(_("Asinh stretch failed\n"));
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_clahe(int nb) {
	gchar *end;
	double clip_limit = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	int size = g_ascii_strtoull(word[2], &end, 10);
	if (end == word[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
		return CMD_ARG_ERROR;
	}

	image_cfa_warning_check();

	// Allocate parameters
	clahe_params *params = calloc(1, sizeof(clahe_params));
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_GENERIC_ERROR;
	}

	params->clip = clip_limit;
	params->tileSize = size;
	if (op_descriptor_refuses(&op_desc_clahe, params)) {
		free(params);
		return CMD_ARG_ERROR;
	}

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_clahe;
	args->idle_function = NULL; // Use default idle function for command-line
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = TRUE;
	args->user = params;
	args->mask_aware = word[3] && g_strcmp0(word[3], "-mask") == 0; // handle the -mask flag to set mask_aware state
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free(params);
		free(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_ls(int nb){
	gchar *path = NULL;

	/* If a path is given in argument */
	if (nb > 1) {
		if (word[1][0] != '\0') {
			/* Absolute path */
			if (word[1][0] == G_DIR_SEPARATOR || word[1][0] == '~') {
				long maxpath = get_pathmax();
				char filename[maxpath];

				g_strlcpy(filename, word[1], 250);
				expand_home_in_filename(filename, maxpath);
				path = g_build_filename(filename, NULL);
			}
			/* Relative path */
			else {
				path = g_build_filename(com.wd, word[1], NULL);
			}
		}
		/* Should not happen */
		else {
			printf("Cannot list files in %s\n", word[1]);
			return CMD_GENERIC_ERROR;
		}
	}
	/* No paths are given in argument */
	else {
		if (!com.wd) {
			siril_log_message(_("Cannot list files, set working directory first.\n"));
			return CMD_GENERIC_ERROR;
		}
		path = g_strdup(com.wd);
	}
	if (path == NULL) {
		siril_log_message(_("Siril cannot open the directory.\n"));
		return CMD_NO_CWD;
	}

#ifndef _WIN32
	struct dirent **list = NULL;

	int n = scandir(path, &list, 0, alphasort);
	if (n < 0) {
		perror("scandir");
		siril_log_message(_("Siril cannot open the directory.\n"));
		g_free(path);
		return CMD_NO_CWD;
	}

	/* List the entries */
	for (int i = 0; i < n; ++i) {
		GStatBuf entrystat;
		gchar *filename;
		const char *ext;
		if (list[i]->d_name[0] == '.')
			continue; /* no hidden files */

		filename = g_build_filename(path, list[i]->d_name, NULL);

		if (g_lstat(filename, &entrystat)) {
			perror("stat");
			g_free(filename);
			break;
		}
		g_free(filename);
		if (S_ISLNK(entrystat.st_mode)) {
			siril_log_bold(_("Link: %s\n"), list[i]->d_name);
			continue;
		}
		if (S_ISDIR(entrystat.st_mode)) {
			siril_log_info(_("Directory: %s\n"),
					list[i]->d_name);
			continue;
		}
		ext = get_filename_ext(list[i]->d_name);
		if (!ext)
			continue;
		image_type type = get_type_for_extension(ext);
		if (type != TYPEUNDEF) {
			if (type == TYPEAVI || type == TYPESER)
				siril_log_warning(_("Sequence: %s\n"),
						list[i]->d_name);
			else if (type == TYPEFITS)
				siril_log_status(_("Image: %s\n"), list[i]->d_name);
			else
				siril_log_error(_("Image: %s\n"), list[i]->d_name);
		} else if (!g_ascii_strncasecmp(ext, "seq", 3))
			siril_log_status(_("Sequence: %s\n"), list[i]->d_name);
	}
	for (int i = 0; i < n; i++)
		free(list[i]);
	free(list);
#else
	WIN32_FIND_DATAW fdFile;
	HANDLE hFind = NULL;
	char sPath[2048];

	//Specify a file mask. *.* = We want everything
	sprintf(sPath, "%s\\*.*", path);

	wchar_t *wpath = g_utf8_to_utf16(sPath, -1, NULL, NULL, NULL);
	if (wpath == NULL)
		return CMD_ALLOC_ERROR;

	if ((hFind = FindFirstFileW(wpath, &fdFile)) == INVALID_HANDLE_VALUE) {
		siril_log_message(_("Siril cannot open the directory.\n"));
		g_free(wpath);
		return CMD_NO_CWD;
	}

	g_free(wpath);
	do {
		//Find first file will always return "."
		//    and ".." as the first two directories.
		if (wcscmp(fdFile.cFileName, L".") != 0
				&& wcscmp(fdFile.cFileName, L"..") != 0) {

			gchar *filename = g_utf16_to_utf8(fdFile.cFileName, -1, NULL, NULL, NULL);
			//Is the entity a File or Folder?
			if (fdFile.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) {
				siril_log_info(_("Directory: %s\n"), filename);
			} else {
				const char *ext = get_filename_ext(filename);
				if (!ext)
					continue;
				image_type type = get_type_for_extension(ext);
				if (type != TYPEUNDEF) {
					if (type == TYPEAVI || type == TYPESER)
						siril_log_warning(_("Sequence: %s\n"), filename);
					else if (type == TYPEFITS)
						siril_log_status(_("Image: %s\n"), filename);
					else
						siril_log_error(_("Image: %s\n"), filename);
				} else if (!g_ascii_strncasecmp(ext, "seq", 3))
					siril_log_status(_("Sequence: %s\n"), filename);

			}
			g_free(filename);
		}
	} while(FindNextFileW(hFind, &fdFile)); //Find the next file.

	FindClose(hFind); // Clean things up!
#endif
	siril_log_message(_("********* END OF THE LIST *********\n"));
	g_free(path);

	return CMD_OK;
}

int process_merge(int nb) {
	int retval = 0, nb_seq = nb-2;
	if (!com.wd) {
		siril_log_message(_("Merge: no working directory set.\n"));
		gui_iface.set_busy(FALSE);
		return CMD_NO_CWD;
	}
	if (file_name_has_invalid_chars(word[nb - 1])) {
		siril_log_error(_("Specified output name %s contains forbidden characters, aborting\n"), word[nb - 1]);
		return CMD_ARG_ERROR;
	}
	char *dest_dir = strdup(com.wd);
	char *outseq_name = NULL;
	sequence **seqs = calloc(nb_seq, sizeof(sequence *));
	GList *list = NULL;
	for (int i = 0; i < nb_seq; i++) {
		char *seqpath1 = strdup(word[i + 1]), *seqpath2 = strdup(word[i + 1]);
		char *dir = g_path_get_dirname(seqpath1);
		char *seqname = g_path_get_basename(seqpath2);
#ifdef _WIN32
		gchar **token = g_strsplit(dir, "/", -1);
		g_free(dir);
		dir = g_strjoinv(G_DIR_SEPARATOR_S, token);
		g_strfreev(token);
#endif
		if (dir[0] != '\0' && !(dir[0] == '.' && dir[1] == '\0'))
			siril_change_dir(dir, NULL);
		if (!(seqs[i] = load_sequence(seqname, NULL))) {
			siril_log_error(_("Could not open sequence `%s' for merging\n"), word[i + 1]);
			retval = CMD_SEQUENCE_NOT_FOUND;
			free(seqpath1); free(seqpath2);	g_free(seqname); g_free(dir);
			goto merge_clean_up;
		}
		g_free(seqname);
		if (seq_check_basic_data(seqs[i], FALSE) < 0) {
			siril_log_message(_("Sequence `%s' is invalid, could not merge\n"), word[i + 1]);
			retval = CMD_GENERIC_ERROR;
			free(seqpath1); free(seqpath2); g_free(dir);
			goto merge_clean_up;
		}

		if (i != 0 && (seqs[i]->rx != seqs[0]->rx ||
					seqs[i]->ry != seqs[0]->ry ||
					seqs[i]->nb_layers != seqs[0]->nb_layers ||
					seqs[i]->bitpix != seqs[0]->bitpix ||
					seqs[i]->type != seqs[0]->type)) {
			siril_log_message(_("All sequences must be the same format for merging. Sequence `%s' is different\n"), word[i + 1]);
			retval = CMD_GENERIC_ERROR;
			free(seqpath1); free(seqpath2); g_free(dir);
			goto merge_clean_up;
		}

		if (seqs[i]->type == SEQ_REGULAR) {
			// we need to build the list of files
			long maxpath = get_pathmax();
			char filename[maxpath];
			for (int image = 0; image < seqs[i]->number; image++) {
				fit_sequence_get_image_filename_checkext(seqs[i], image, filename);
				list = g_list_append(list, g_build_filename(dir, filename, NULL));
			}
		}
		free(seqpath1); free(seqpath2); g_free(dir);
		siril_change_dir(dest_dir, NULL);	// they're all relative to this one
	}

	struct ser_struct out_ser;
	struct _convert_data *args = NULL;
	fitseq out_fitseq;
	char *destroot;
	switch (seqs[0]->type) {
		case SEQ_REGULAR:
			// use the conversion, it makes symbolic links or copies as a fallback
			destroot = strdup(word[nb - 1]);
			args = calloc(1, sizeof(struct _convert_data));
			args->start = 0;
			args->total = 0; // init to get it from glist_to_array()
			args->list = glist_to_array(list, &args->total);
			args->destroot = destroot;
			args->input_has_a_seq = FALSE;
			args->input_has_a_film = FALSE;
			args->debayer = FALSE;
			args->multiple_output = FALSE;
			args->output_type = SEQ_REGULAR;
			args->make_link = TRUE;
			gettimeofday(&(args->t_start), NULL);
			if (!start_in_new_thread(convert_thread_worker, args)) {
				free(args->destroot);
				g_strfreev(args->list);
				free(args);
			}
			break;

		case SEQ_SER:
			if (g_str_has_suffix(word[nb - 1], ".ser"))
				outseq_name = g_strdup(word[nb - 1]);
			else outseq_name = g_strdup_printf("%s.ser", word[nb - 1]);
			if (ser_create_file(outseq_name, &out_ser, TRUE, seqs[0]->ser_file)) {
				siril_log_error(_("Failed to create the output SER file `%s'\n"), word[nb - 1]);
				retval = CMD_GENERIC_ERROR;
				goto merge_clean_up;
			}
			seqwriter_set_max_active_blocks(2);
			int written_frames = 0;
			for (int i = 0; i < nb_seq; i++) {
				for (unsigned int frame = 0; frame < seqs[i]->number; frame++) {
					seqwriter_wait_for_memory(-1);
					fits *fit = calloc(1, sizeof(fits));
					if (ser_read_frame(seqs[i]->ser_file, frame, fit, FALSE, com.pref.debayer.open_debayer)) {
						siril_log_error(_("Failed to read frame %d from input sequence `%s'\n"), frame, word[i + 1]);
						retval = CMD_INVALID_IMAGE;
						seqwriter_release_memory();
						ser_close_and_delete_file(&out_ser);
						goto merge_clean_up;
					}

					if (ser_write_frame_from_fit(&out_ser, fit, written_frames)) {
						siril_log_error(_("Failed to write frame %d in merged sequence\n"), written_frames);
						retval = CMD_GENERIC_ERROR;
						seqwriter_release_memory();
						ser_close_and_delete_file(&out_ser);
						goto merge_clean_up;
					}
					written_frames++;
				}
			}
			if (ser_write_and_close(&out_ser)) {
				siril_log_error(_("Error while finalizing the merged sequence\n"));
				retval = CMD_GENERIC_ERROR;
			}
			break;

		case SEQ_FITSEQ:
			if (g_str_has_suffix(word[nb - 1], com.pref.ext))
				outseq_name = g_strdup(word[nb - 1]);
			else outseq_name = g_strdup_printf("%s%s", word[nb - 1], com.pref.ext);
			if (fitseq_create_file(outseq_name, &out_fitseq, -1)) {
				siril_log_error(_("Failed to create the output SER file `%s'\n"), word[nb - 1]);
				retval = CMD_GENERIC_ERROR;
				goto merge_clean_up;
			}
			g_free(outseq_name);
			outseq_name = NULL;
			seqwriter_set_max_active_blocks(2);
			written_frames = 0;
			for (int i = 0; i < nb_seq; i++) {
				for (unsigned int frame = 0; frame < seqs[i]->number; frame++) {
					seqwriter_wait_for_memory(-1);
					fits *fit = calloc(1, sizeof(fits));
					if (fitseq_read_frame(seqs[i]->fitseq_file, frame, fit, FALSE, -1)) {
						siril_log_error(_("Failed to read frame %d from input sequence `%s'\n"), frame, word[i + 1]);
						retval = CMD_INVALID_IMAGE;
						seqwriter_release_memory();
						fitseq_close_and_delete_file(&out_fitseq);
						goto merge_clean_up;
					}

					if (fitseq_write_image(&out_fitseq, fit, written_frames)) {
						siril_log_error(_("Failed to write frame %d in merged sequence\n"), written_frames);
						retval = CMD_GENERIC_ERROR;
						seqwriter_release_memory();
						fitseq_close_and_delete_file(&out_fitseq);
						goto merge_clean_up;
					}
					written_frames++;
				}
			}
			if (fitseq_close_file(&out_fitseq)) {
				siril_log_error(_("Error while finalizing the merged sequence\n"));
				retval = CMD_GENERIC_ERROR;
			}
			break;
		default:
			siril_log_error(_("This type of sequence cannot be created by Siril, aborting the merge\n"));
			retval = CMD_GENERIC_ERROR;
	}

merge_clean_up:
	for (int i = 0; i < nb_seq; i++) {
		if (seqs[i])
			free_sequence(seqs[i], TRUE);
	}
	free(seqs);
	g_free(outseq_name);
	siril_change_dir(dest_dir, NULL);
	free(dest_dir);
	return retval;
}

/* Geometry operation image commands (updated to use generic_image_worker) */

int process_mirrorx_single(int nb){
	image_type imagetype;
	char *realname = NULL;
	if (stat_file(word[1], &imagetype, &realname)) {
		siril_log_error(_("Error opening image %s: file not found or not supported.\n"), word[1]);
		free(realname);
		return CMD_FILE_NOT_FOUND;
	}
	if (imagetype != TYPEFITS && imagetype != TYPETIFF) {
		siril_log_error(_("This command is only supported with FITS and TIFF, able to contain orientation information\n"));
		free(realname);
		return CMD_INVALID_IMAGE;
	}
	if (imagetype == TYPEFITS && fitseq_is_fitseq(realname, NULL)) {
		siril_log_error(_("This command is only supported with single FITS images, for the first HDU, not a FITS cube.\n"));
		free(realname);
		return CMD_INVALID_IMAGE;
	}

	if (imagetype == TYPEFITS && is_flis_file(realname)) {
		/* what is read of it is a preview, which would replace the layers */
		siril_log_error(_("%s is a FLIS layered image, open it to mirror it.\n"), realname);
		free(realname);
		return CMD_INVALID_IMAGE;
	}

	fits fit = { 0 };
	if (read_fits_metadata_from_path(realname, &fit)) {
		siril_log_error(_("Could not open file: %s\n"), realname);
		clearfits(&fit);
		free(realname);
		return CMD_ARG_ERROR;
	}
	if (!strcmp(fit.keywords.row_order, "BOTTOM-UP")) {
		siril_log_message(_("Image data is already bottom-up\n"));
		clearfits(&fit);
		free(realname);
		return CMD_OK;
	}
	clearfits(&fit);
	siril_log_message(_("Mirroring image to convert to bottom-up data\n"));
	struct icc_own_profile own_icc;
	icc_own_profile_begin(&own_icc, &fit);
	if (readfits(realname, &fit, NULL, FALSE)) {
		siril_log_error(_("Could not open file: %s\n"), realname);
		icc_own_profile_end(&own_icc);
		clearfits(&fit);
		free(realname);
		return CMD_ARG_ERROR;
	}

	mirrorx(&fit, TRUE);

	int retval = CMD_OK;
	if (savefits_unrelated(realname, &fit)) {
		siril_log_error(_("Could not save mirrored image: %s\n"), realname);
		retval = CMD_ARG_ERROR;
	}
	icc_own_profile_end(&own_icc);
	clearfits(&fit);
	free(realname);
	return retval;
}

int process_mirrorx(int nb){
	if (nb == 2 && !strcmp(word[1], "-bottomup")) {
		if (!strcmp(gfit->keywords.row_order, "BOTTOM-UP")) {
			siril_log_message(_("Image data is already bottom-up\n"));
			return CMD_OK;
		}
		siril_log_message(_("Mirroring image to convert to bottom-up data\n"));
	}

	// Allocate parameters
	struct mirror_args *params = new_mirror_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->x_axis = TRUE;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_mirror_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_mirrorx;
	args->idle_function = NULL;  // Use default
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;  // Don't add CMD_NOTIFY_GFIT_MODIFIED - handled by worker
}

int process_mirrory(int nb){
	// Allocate parameters
	struct mirror_args *params = new_mirror_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->x_axis = FALSE;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_mirror_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_mirrory;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_binxy(int nb) {
	gchar *end;
	int factor = g_ascii_strtoull(word[1], &end, 10);
	if (end == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	gboolean mean = TRUE;

	if (nb > 2 && !g_ascii_strncasecmp(word[2], "-sum", 4)) {
		mean = FALSE;
	}
	image_cfa_warning_check();

	// Allocate parameters
	struct binning_args *params = new_binning_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->factor = factor;
	params->mean = mean;
	if (op_descriptor_refuses(&op_desc_binning, params)) {
		free_binning_args(params);
		return CMD_ARG_ERROR;
	}

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_binning_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_binning;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_resample(int nb) {
	gchar *end;
	gboolean clamp = TRUE;
	opencv_interpolation interpolation = OPENCV_LANCZOS4;
	int toX, toY;

	if (word[1][0] == '-') {
		if (g_str_has_prefix(word[1], "-height=")) {
			toY = g_ascii_strtoull(word[1] + 8, &end, 10);
			if (end == word[1] + 8 || toY <= 0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[1]);
				return CMD_ARG_ERROR;
			}
			toX = round_to_int(gfit->rx * (double)toY / gfit->ry);
		} else if (g_str_has_prefix(word[1], "-width=")) {
			toX = g_ascii_strtoull(word[1] + 7, &end, 10);
			if (end == word[1] + 7 || toX <= 0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[1]);
				return CMD_ARG_ERROR;
			}
			toY = round_to_int(gfit->ry * (double)toX / gfit->rx);
		} else if (g_str_has_prefix(word[1], "-maxdim=")) {
			double maxdim = g_ascii_strtoull(word[1] + 8, &end, 10);
			if (end == word[1] + 8 || maxdim <= 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[1]);
				return CMD_ARG_ERROR;
			}
			if (gfit->rx > gfit->ry) {
				toX = maxdim;
				toY = round_to_int(gfit->ry * (double)toX / gfit->rx);
			} else {
				toY = maxdim;
				toX = round_to_int(gfit->rx * (double)toY / gfit->ry);
			}
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[1]);
			return CMD_ARG_ERROR;
		}
	} else {
		double factor = g_ascii_strtod(word[1], &end);
		if (end == word[1] || factor <= 0.2 || factor > 5.0) {
			siril_log_message(_("Scale %lf not allowed. Should be between 0.2 and 5.0.\n"), factor);
			return CMD_ARG_ERROR;
		}
		if (factor == 1.0) {
			siril_log_message(_("Scale is 1.0. Not doing anything.\n"));
			return CMD_ARG_ERROR;
		}
		toX = round_to_int(factor * gfit->rx);
		toY = round_to_int(factor * gfit->ry);
	}

	for (int i = 2; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-interp=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				return CMD_ARG_ERROR;
			}
			if(!g_ascii_strncasecmp(value, "nearest", 7) || !g_ascii_strncasecmp(value, "ne", 2)) {
				interpolation = OPENCV_NEAREST;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "cubic", 5) || !g_ascii_strncasecmp(value, "cu", 2)) {
				interpolation = OPENCV_CUBIC;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "lanczos4", 8) || !g_ascii_strncasecmp(value, "la", 2)) {
				interpolation = OPENCV_LANCZOS4;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "linear", 6) || !g_ascii_strncasecmp(value, "li", 2)) {
				interpolation = OPENCV_LINEAR;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "area", 4) || !g_ascii_strncasecmp(value, "ar", 2)) {
				interpolation = OPENCV_AREA;
				continue;
			}
			siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
			return CMD_ARG_ERROR;
		} else if (!strcmp(word[i], "-noclamp")) {
			clamp = FALSE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	const struct resample_args typed = { .toX = toX, .toY = toY, .interpolation = interpolation };
	if (op_descriptor_refuses(&op_desc_resample, &typed))
		return CMD_ARG_ERROR;
	image_cfa_warning_check();
	gui_iface.set_busy(TRUE);

	// Allocate parameters
	struct resample_args *params = new_resample_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		gui_iface.set_busy(FALSE);
		return CMD_ALLOC_ERROR;
	}

	params->toX = toX;
	params->toY = toY;
	params->interpolation = interpolation;
	params->clamp = clamp;
	params->update_wcs = TRUE;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_resample_args(params);
		gui_iface.set_busy(FALSE);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_resample;
	args->mem_ratio = 1.0f + ((toX / gfit->rx) * (toY / gfit->ry));  // override: computed
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		gui_iface.set_busy(FALSE);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* @gps: see struct crop_args */
static int start_crop(rectangle area, gboolean gps) {
	// Allocate parameters
	struct crop_args *params = new_crop_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->area = area;
	params->gps = gps;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_crop_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_crop;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = 1;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

/* Reads x, y, width and height in coordinates of the active layer from four
 * arguments.  FALSE if they are not an area in the image. */
static gboolean read_typed_area(char **args, rectangle *area) {
	gint64 v[4];
	for (int i = 0; i < 4; i++) {
		gchar *end;
		v[i] = g_ascii_strtoll(args[i], &end, 10);
		if (end == args[i] || v[i] < 0 || v[i] > G_MAXINT)
			return FALSE;
	}
	*area = (rectangle){ (int)v[0], (int)v[1], (int)v[2], (int)v[3] };
	return area_is_in_image(area, gfit);
}

int process_crop(int nb) {
	if (gui_iface.is_preview_active()) {
		siril_log_message(_("It is impossible to crop the image when a filter with preview session is active. "
						"Please consider to close the filter dialog first.\n"));
		return CMD_GENERIC_ERROR;
	}

	rectangle area;
	/* a typed area wins over the selection */
	if (nb == 5) {
		if (!read_typed_area(word + 1, &area)) {
			siril_log_error(_("Crop: x, y, width and height must be an area inside the image or layer of %d x %d pixels.\n"), gfit->rx, gfit->ry);
			return CMD_ARG_ERROR;
		}
		return start_crop(area, FALSE);
	}
	flis_selection_part part = nb == 1 ? flis_selection_on_active_layer(&area) : SELECTION_NONE;
	if (part == SELECTION_OFF_LAYER)
		return CMD_ARG_ERROR;
	if (part == SELECTION_NONE) {
		siril_log_message(_("Crop: select a region or provide x, y, width, height\n"));
		return CMD_ARG_ERROR;
	}
	flis_warn_hidden_part();

	return start_crop(area, FALSE);
}

int process_rotate(int nb) {
	gchar *end;
	int crop = 1;
	gboolean has_selection = FALSE;
	rectangle area;
	flis_selection_part part = flis_selection_on_active_layer(&area);
	if (part == SELECTION_OFF_LAYER)
		return CMD_ARG_ERROR;
	if (part == SELECTION_ON_LAYER) {
		siril_log_warning(_("Rotation will apply only to current selection, the resulting image will be cropped.\n"));
		has_selection = TRUE;
	}

	gboolean clamp = TRUE;
	int interpolation = OPENCV_LANCZOS4;
	double angle=0.0;

	angle = g_ascii_strtod(word[1], &end);
	if (end == word[1] || angle < 0.0 || angle > 360.0) {
		siril_log_message(_("Angle %lf not allowed. Should be between 0.0 and 360.0.\n"), angle);
		return CMD_ARG_ERROR;
	}

	for (int i = 2; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-interp=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				return CMD_ARG_ERROR;
			}
			if(!g_ascii_strncasecmp(value, "nearest", 7) || !g_ascii_strncasecmp(value, "ne", 2)) {
				interpolation = OPENCV_NEAREST;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "cubic", 5) || !g_ascii_strncasecmp(value, "cu", 2)) {
				interpolation = OPENCV_CUBIC;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "lanczos4", 8) || !g_ascii_strncasecmp(value, "la", 2)) {
				interpolation = OPENCV_LANCZOS4;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "linear", 6) || !g_ascii_strncasecmp(value, "li", 2)) {
				interpolation = OPENCV_LINEAR;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "area", 4) || !g_ascii_strncasecmp(value, "ar", 2)) {
				interpolation = OPENCV_AREA;
				continue;
			}
			siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
			return CMD_ARG_ERROR;
		} else if (!strcmp(word[i], "-noclamp")) {
			clamp = FALSE;
		} else if (!strcmp(word[i], "-nocrop")) {
			if (has_selection) {
				siril_log_error(_("-nocrop option is not valid if a selection is active. Ignoring\n"));
			} else crop = 0;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (angle == 0.0 || angle == 360.0) {
		siril_log_message(_("Angle is 0.0 or 360.0 degrees. Doing nothing...\n"));
		return CMD_ARG_ERROR;
	}
	if (angle != 90.0 && angle != 180.0 && angle != 270.0)
		image_cfa_warning_check();
	flis_warn_hidden_part();

	// Allocate parameters
	struct rotation_args *params = new_rotation_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->area = area;
	params->angle = angle;
	params->interpolation = interpolation;
	params->cropped = crop;
	params->clamp = clamp;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_rotation_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_rotation;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	gui_iface.set_busy(TRUE);
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		gui_iface.set_busy(FALSE);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_rotatepi(int nb){
	// Allocate parameters
	struct rotation_args *params = new_rotation_args();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->area = (rectangle){0, 0, gfit->rx, gfit->ry};
	params->angle = 180.0;
	params->interpolation = -1;  // Fast rotation
	params->cropped = 0;
	params->clamp = FALSE;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_rotation_args(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_rotation;
	args->mem_ratio = 1.5f;                  // override: fast 180° needs less
	args->idle_function = NULL;
	args->description = _("Rotation 180°");  // override: variant label
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = 1;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_rgradient(int nb) {
	if (gfit->orig_bitpix == BYTE_IMG) {
		siril_log_error(_("This process cannot be applied to 8b images\n"));
		return CMD_INVALID_IMAGE;
	}
	// Parse arguments
	gchar *endxc, *endyc, *enddR, *endda;
	double xc = g_ascii_strtod(word[1], &endxc);
	double yc = g_ascii_strtod(word[2], &endyc);
	double dR = g_ascii_strtod(word[3], &enddR);
	double da = g_ascii_strtod(word[4], &endda);
	gboolean mask_aware = FALSE;

	// Validate arguments
	if (endxc == word[1] || endyc == word[2] || enddR == word[3] || endda == word[4]) {
		siril_log_message(_("Invalid numeric arguments. Usage: rgradient xc yc dR da\n"));
		return CMD_ARG_ERROR;
	}
	if (xc >= gfit->rx || yc >= gfit->ry) {
		siril_log_message(_("The coordinates cannot be greater than the size of the image. "
			"Please change their values and retry.\n"));
		return CMD_ARG_ERROR;
	}

	// Check for optional -mask flag
	if (word[5] && !strcmp(word[5], "-mask")) {
		mask_aware = TRUE;
	}

	image_cfa_warning_check();
	// Allocate parameters
	struct rgradient_data *params = new_rgradient_data();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	// Set parameters
	params->xc = xc;
	params->yc = yc;
	params->dR = dR;
	params->da = da;
	if (op_descriptor_refuses(&op_desc_rgradient, params)) {
		free_rgradient_data(params);
		return CMD_ARG_ERROR;
	}
	params->fit = gfit;
	params->verbose = TRUE;
	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_rgradient_data(params);
		return CMD_ALLOC_ERROR;
	}
	// Set up generic_img_args
	args->fit = gfit;
	args->op = &op_desc_rgradient;
	args->verbose = TRUE;
	args->user = params;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->command_updates_gfit = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* Settings that are kept in another form too */
static void settings_changed(void) {
	if (!icc_update_rendering_flags())
		return;
	if (!com.headless && single_image_is_loaded()) {
		refresh_icc_transforms();
		gui_iface.remap_all_vports();
		gui_iface.redraw_image_async(REDRAW_ALL);
	}
}

int process_set(int nb) {
	gboolean is_get = word[0][0] == 'g' || word[0][0] == 'G';
	char *input = word[1];
	if (input[0] == '-') {
		if (is_get) {
			if (!strcmp(input, "-a"))
				return print_all_settings(FALSE);
			if (!strcmp(input, "-A"))
				return print_all_settings(TRUE);
			else return CMD_ARG_ERROR;
		}
		else {
			if (g_str_has_prefix(input, "-import=")) {
				char *filename = g_strdup(input + 8);
				if (!filename || filename[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), input);
					return CMD_ARG_ERROR;
				}
				int retval = readinitfile(filename);
				g_free(filename);
				settings_changed();
				return retval;
			}
			else return CMD_ARG_ERROR;
		}
	}

	/* parsing a single variable command */
	int sep, len = strlen(input);
	for (sep = 1; sep < len; sep++)
		if (input[sep] == '.')
			break;
	if (sep == len) {
		siril_log_message("syntax: group.key=value\n");
		return CMD_ARG_ERROR;
	}
	input[sep] = '\0';
	if (is_get) {
		print_settings_key(input, input+sep+1, FALSE);
	} else {
		/* set */
		char fakefile[1024];
		int filelen = snprintf(fakefile, 1024, "[%s]\n%s\n", input, input+sep+1);
		GKeyFile *kf = g_key_file_new();
		g_key_file_load_from_data(kf, fakefile, filelen, G_KEY_FILE_NONE, NULL);
		g_rw_lock_writer_lock(&com.pref_rwlock);
		int nb_read = read_keyfile(kf);
		g_rw_lock_writer_unlock(&com.pref_rwlock);
		settings_changed();
		return nb_read == 0 ? CMD_ARG_ERROR : CMD_OK;
	}
	return 0;
}

/* the selected part of the active layer, if it can be the area around a star */
static gboolean get_selected_star_area(rectangle *area) {
	flis_selection_part part = flis_selection_on_active_layer(area);
	if (part == SELECTION_NONE)
		siril_log_message(_("Select an area first\n"));
	if (part != SELECTION_ON_LAYER)
		return FALSE;
	if (area->w > 300 || area->h > 300) {
		siril_log_message(_("Current selection is too large. To determine the PSF, please make a selection around a single star.\n"));
		return FALSE;
	}
	return TRUE;
}

int process_set_mag(int nb) {
	gchar *end;
	double mag_reference = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_message(_("Wrong magnitude value.\n"));
		return CMD_ARG_ERROR;
	}

	gboolean found = FALSE;
	double mag = 0.0;
	psf_star *qphot = gui_iface.get_qphot_result();
	if (qphot) {
		mag = qphot->phot->mag;
		found = TRUE;
	} else {
		rectangle area;
		if (!get_selected_star_area(&area))
			return CMD_SELECTION_ERROR;
		psf_error error = PSF_NO_ERR;
		struct phot_config *ps = phot_set_adjusted_for_image(gfit);
		psf_star *result = psf_get_minimisation(gfit, gui_iface.get_active_vport(), &area, TRUE, FALSE, ps, TRUE, com.pref.starfinder_conf.profile, &error);
		free(ps);
		if (result && result->phot_is_valid && error == PSF_NO_ERR) {
			found = TRUE;
			mag = result->phot->mag;
		}
		else
			siril_log_error(_("PSF minimisation failed with error %d\n"), error);
		free_psf(result);
	}
	if (found) {
		com.magOffset = mag_reference - mag;
		siril_log_message(_(
					"Relative magnitude: %.3lf, "
					"True reduced magnitude: %.3lf, "
					"Offset: %.3lf\n"
				   ), mag, mag_reference, com.magOffset);
	}
	return CMD_OK;
}

int process_set_photometry(int nb) {
	double inner = -1.0, outer = -1.0, aperture = -1.0, gain = -1.0, force = -1.0;
	int min = -65536, max = -1;
	gboolean error = FALSE, has_dyn_ratio = FALSE;

	if (nb > 0) {
		for (int i = 1; i < nb; i++) {
			char *arg = word[i], *end;
			if (!word[i])
				break;
			if (g_str_has_prefix(arg, "-inner=")) {
				arg += 7;
				inner = g_ascii_strtod(arg, &end);
				if (arg == end) error = TRUE;
				else if (inner < 1.0) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-outer=")) {
				arg += 7;
				outer = g_ascii_strtod(arg, &end);
				if (arg == end) error = TRUE;
				else if (outer < 2.0) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-aperture=")) {
				arg += 10;
				aperture = g_ascii_strtod(arg, &end);
				if (arg == end) error = TRUE;
				else if (aperture < 1.0) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-gain=")) {
				arg += 6;
				gain = g_ascii_strtod(arg, &end);
				if (arg == end) error = TRUE;
				else if (gain <= 0.0) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-min_val=")) {
				arg += 9;
				min = g_ascii_strtoll(arg, &end, 10);
				if (arg == end) error = TRUE;
				else if (min >= 65535) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-max_val=")) {
				arg += 9;
				max = g_ascii_strtoull(arg, &end, 10);
				if (arg == end) error = TRUE;
				else if (max == 0 || max > 65535) error = TRUE;
			}
			else if (g_str_has_prefix(arg, "-dyn_ratio=")) {
				arg += 11;
				force = g_ascii_strtod(arg, &end);
				if (arg == end) error = TRUE;
				has_dyn_ratio = TRUE;
			}
			else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
		}

		if (error) {
			siril_log_error(_("Error parsing arguments, aborting.\n"));
			return CMD_ARG_ERROR;
		}
	}

	g_rw_lock_writer_lock(&com.pref_rwlock);

	if (nb > 0) {
		// rings and aperture are validated together and applied only if all valid
		double new_inner = inner > 0.0 ? inner : com.pref.phot_set.inner;
		double new_outer = outer > 0.0 ? outer : com.pref.phot_set.outer;
		gboolean rings_ok = new_inner < new_outer;
		if ((inner > 0.0 || outer > 0.0) && !rings_ok) {
			siril_log_message(_("Inner radius value must be less than outer. Please change the value."));
			error = TRUE;
		}
		// the aperture mode only changes if requested: a ratio in range makes it
		// dynamic, a ratio out of range (or NaN) or an explicit aperture forces it
		gboolean new_force = com.pref.phot_set.force_radius;
		if (has_dyn_ratio)
			new_force = !(force >= 1.0 && force <= 5.0);
		else if (aperture > 0.0)
			new_force = TRUE;
		double new_aperture = aperture > 0.0 ? aperture : com.pref.phot_set.aperture;
		// only checked if one of the related values is changed, to not break unrelated calls
		if (!error && (inner > 0.0 || aperture > 0.0 || has_dyn_ratio) &&
				new_force && new_aperture >= new_inner) {
			siril_log_message(_("The aperture radius must be smaller than the inner radius of the background annulus.\n"));
			error = TRUE;
		}
		if (!error) {
			com.pref.phot_set.inner = new_inner;
			com.pref.phot_set.outer = new_outer;
			com.pref.phot_set.aperture = new_aperture;
			com.pref.phot_set.force_radius = new_force;
			if (!new_force && has_dyn_ratio)
				com.pref.phot_set.auto_aperture_factor = force;
		}

		if (gain > 0.0)
			com.pref.phot_set.gain = gain;
		if (min >= -65536) {
			if (max > 0) {
				if (min < max) {
					com.pref.phot_set.minval = (double)min;
					com.pref.phot_set.maxval = (double)max;
				} else {
					siril_log_message(_("minimum value must be smaller than the maximum\n"));
					error = TRUE;
				}
			} else {
				if ((double)min < com.pref.phot_set.maxval) {
					com.pref.phot_set.minval = (double)min;
				} else {
					siril_log_message(_("minimum value must be smaller than the maximum\n"));
					error = TRUE;
				}
			}
		} else if (max > 0) {
			if (com.pref.phot_set.minval < max) {
				com.pref.phot_set.maxval = max;
			} else {
				siril_log_message(_("minimum value must be smaller than the maximum\n"));
				error = TRUE;
			}
		}

		if (error) {
			g_rw_lock_writer_unlock(&com.pref_rwlock);
			siril_log_error(_("Error parsing arguments, aborting.\n"));
			return CMD_ARG_ERROR;
		}
	}

	siril_log_message(_("Local background annulus radius: %.1f to %.1f, %s: %.1f (%s), camera conversion gain: %f e-/ADU, using pixels with values ]%f, %f[\n"),
			com.pref.phot_set.inner,
			com.pref.phot_set.outer,
			com.pref.phot_set.force_radius ? _("aperture") : _("dynamic aperture"),
			com.pref.phot_set.force_radius ? com.pref.phot_set.aperture : com.pref.phot_set.auto_aperture_factor,
			com.pref.phot_set.force_radius ? _("forced") : _("times the half-FWHM"),
			com.pref.phot_set.gain,
			com.pref.phot_set.minval,
			com.pref.phot_set.maxval);
	g_rw_lock_writer_unlock(&com.pref_rwlock);
	return CMD_OK;
}

int process_set_ref(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	gchar *end;

	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}
	int n = g_ascii_strtoull(word[2], &end, 10) - 1;
	if (end == word[2] || n < 0 || n >= seq->number) {
		siril_log_message(_("The reference image must be set between 1 and %d\n"), seq->number);
		return CMD_ARG_ERROR;
	}
	if (seq_frame_is_flis(seq, n)) {
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}

	seq->reference_image = n;
	// a reference image should not be excluded to avoid confusion
	if (!seq->imgparam[seq->reference_image].incl) {
		seq->imgparam[seq->reference_image].incl = TRUE;
	}

	fix_selnum(seq, FALSE);
	writeseqfile(seq);
	if (check_seq_is_comseq(seq)) {
		seq_load_image(&com.seq, n, TRUE);
		gui_iface.update_stack_interface(TRUE);
		gui_iface.update_reg_interface(FALSE);
		gui_iface.adjust_sellabel();
		gui_iface.draw_plot();
	} else {
		free_sequence(seq, FALSE);
	}

	return CMD_OK;
}

int process_unset_mag(int nb) {
	com.magOffset = 0.0;
	return CMD_OK;
}

int process_set_mag_seq(int nb) {
	gchar *end;
	double mag = g_ascii_strtod(word[1], &end);
	if (end == word[1]) {
		siril_log_message(_("Wrong magnitude value.\n"));
		return CMD_ARG_ERROR;
	}

	int i;
	for (i = 0; i < MAX_SEQPSF && com.seq.photometry[i]; i++);
	com.seq.reference_star = i - 1;
	if (i == 0) {
		siril_log_message(_("Run a PSF for the sequence first (see seqpsf)\n"));
		return CMD_NEED_INIT_FIRST;
	}
	com.seq.reference_mag = mag;
	siril_log_message(_("Reference magnitude has been set for star %d to %f and will be computed for each image\n"), i - 1, mag);
	gui_iface.draw_plot();
	return CMD_OK;
}

int process_set_ext(int nb) {
	if (word[1]) {
		gchar *lower = g_ascii_strdown(word[1], -1);
		gchar *new_ext = g_strconcat(lower[0] == '.' ? "" : ".", lower, NULL);
		g_free(lower);
		if (!is_valid_fits_extension(new_ext)) {
			siril_log_message(_("FITS extension unknown: %s\n"), word[1]);
			g_free(new_ext);
			return CMD_ARG_ERROR;
		}

		g_rw_lock_writer_lock(&com.pref_rwlock);
		g_free(com.pref.ext);
		com.pref.ext = new_ext;
		writeinitfile();
		g_rw_lock_writer_unlock(&com.pref_rwlock);
	}

	return CMD_OK;
}

int process_set_findstar(int nb) {
	int startoptargs = 1;
	double sigma = com.pref.starfinder_conf.sigma;
	double minbeta = com.pref.starfinder_conf.min_beta;
	double roundness = com.pref.starfinder_conf.roundness;
	int radius = com.pref.starfinder_conf.radius;
	double focal_length = com.pref.starfinder_conf.focal_length;
	double pixel_size_x = com.pref.starfinder_conf.pixel_size_x;
	gboolean relax_checks = com.pref.starfinder_conf.relax_checks;
	int convergence = com.pref.starfinder_conf.convergence;
	starprofile profile = com.pref.starfinder_conf.profile;
	double minA = com.pref.starfinder_conf.min_A;
	double maxA = com.pref.starfinder_conf.max_A;
	double maxr = com.pref.starfinder_conf.max_r;
	gchar *end;

	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			char *current = word[i], *value;
			if (current) {
				if (g_str_has_prefix(current, "-radius=")) {
					value = current + 8;
					radius = g_ascii_strtoull(value, &end, 10);
					if (end == value || radius < 3 || radius > 50) {
						siril_log_error(_("Wrong parameter values. Radius must be between 3 and 50, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-sigma=")) {
					value = current + 7;
					sigma = g_ascii_strtod(value, &end);
					if (end == value || sigma < 0.05) {
						siril_log_error(_("Wrong parameter values. Sigma must be greater than 0.05, aborting\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-minbeta=")) {
					value = current + 9;
					minbeta = g_ascii_strtod(value, &end);
					if (end == value || minbeta < 0.0 || minbeta >= MOFFAT_BETA_UBOUND) {
						siril_log_error(_("Wrong parameter values. Minimum beta must be greater than or equal to 0.0 and less than %.0f, aborting\n"), MOFFAT_BETA_UBOUND);
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-gaussian")) {
					profile = PSF_GAUSSIAN;
				} else if (g_str_has_prefix(current, "-moffat")) {
					profile = PSF_MOFFAT_BFREE;
				} else if (g_str_has_prefix(current, "-roundness=")) {
					value = current + 11;
					roundness = g_ascii_strtod(value, &end);
					if (end == value || roundness < 0.0 || roundness > 0.95) {
						siril_log_error(_("Wrong parameter values. Roundness must be between 0 and 0.95, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-focal=")) {
					value = current + 7;
					focal_length = g_ascii_strtod(value, &end);
					if (end == value || focal_length < 0) {
						siril_log_error(_("Wrong parameter values. Focal length must be greater than 0, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-pixelsize=")) {
					value = current + 11;
					pixel_size_x = g_ascii_strtod(value, &end);
					if (end == value || pixel_size_x < 0) {
						siril_log_error(_("Wrong parameter values. Pixel size must be greater than 0, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-relax=")) {
					value = current + 7;
					if (!(g_ascii_strcasecmp(value, "on"))) relax_checks = TRUE;
					else if (!(g_ascii_strcasecmp(value, "off"))) relax_checks = FALSE;
					else {
						siril_log_error(_("Wrong parameter values. Relax must be set to on or off, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-convergence=")) {
					value = current + 13;
					convergence = g_ascii_strtoull(value, &end, 10);
					if (end == value || convergence < 1 || convergence > 3) {
						siril_log_error(_("Wrong parameter values. Convergence must be between 1 and 3, aborting.\n"));
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-minA=")) {
					value = current + 6;
					minA = g_ascii_strtod(value, &end);
					if (end == value) {
						siril_log_message(_("Wrong parameter value %s.\n"), current);
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-maxA=")) {
					value = current + 6;
					maxA = g_ascii_strtod(value, &end);
					if (end == value) {
						siril_log_message(_("Wrong parameter value %s.\n"), current);
						return CMD_ARG_ERROR;
					}
				} else if (g_str_has_prefix(current, "-maxR=")) {
					value = current + 6;
					maxr = g_ascii_strtod(value, &end);
					if (end == value || maxr <= 0.0 || maxr > 1.0) {
						siril_log_message(_("Wrong parameter value %s.\n"), current);
						return CMD_ARG_ERROR;
					}
				} else if (!g_ascii_strcasecmp(current, "reset")) {
					siril_log_message(_("Resetting findstar parameters to default values.\n"));
					sigma = 1.;
					roundness = 0.5;
					radius = DEF_BOX_RADIUS;
					focal_length = 0.;
					pixel_size_x = 0.;
					relax_checks = FALSE;
					convergence = 1;
					profile = PSF_GAUSSIAN;
					minbeta = 1.5;
					minA = 0.0;
					maxA = 0.0;
					maxr = 1.0;
				} else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
			}
		}
	}

	siril_log_message(_("sigma = %3.2f\n"), sigma);
	if (maxr != 1.0 && maxr > roundness)
		siril_log_message(_("roundness range = [%f, %f]\n"), roundness, maxr);
	else {
		siril_log_message(_("roundness = %3.2f\n"), roundness);
		maxr = 1.0;
	}
	siril_log_message(_("radius = %d\n"), radius);
	if ((minA > 0.0 || maxA > 0.0) && minA < maxA)
		siril_log_message(_("amplitude range = [%f, %f]\n"), minA, maxA);
	else {
		siril_log_message(_("amplitude range unlimited\n"));
		minA = 0.0; maxA = 0.0;
	}
	siril_log_message(_("convergence = %d\n"), convergence);
	siril_log_message(_("focal = %3.1f\n"), focal_length);
	siril_log_message(_("pixelsize = %3.2f\n"), pixel_size_x);
	siril_log_message(_("relax = %s\n"), (relax_checks) ? "on" : "off");
	siril_log_message(_("profile = %s\n"), (profile == PSF_GAUSSIAN) ? "Gaussian" : "Moffat");
	if (profile != PSF_GAUSSIAN)
		siril_log_message(_("minimum beta = %3.2f\n"), minbeta);

	g_rw_lock_writer_lock(&com.pref_rwlock);
	com.pref.starfinder_conf.sigma = sigma;
	com.pref.starfinder_conf.roundness = roundness;
	com.pref.starfinder_conf.max_r = maxr;
	com.pref.starfinder_conf.radius = radius;
	com.pref.starfinder_conf.min_A = minA;
	com.pref.starfinder_conf.max_A = maxA;
	com.pref.starfinder_conf.convergence = convergence;
	com.pref.starfinder_conf.focal_length = focal_length;
	com.pref.starfinder_conf.pixel_size_x = pixel_size_x;
	com.pref.starfinder_conf.relax_checks = relax_checks;
	com.pref.starfinder_conf.profile = profile;
	if (profile != PSF_GAUSSIAN)
		com.pref.starfinder_conf.min_beta = minbeta;
	g_rw_lock_writer_unlock(&com.pref_rwlock);
	return CMD_OK;
}

int process_unset_mag_seq(int nb) {
	com.seq.reference_star = -1;
	com.seq.reference_mag = -1001.0;
	siril_log_message(_("Reference magnitude unset for sequence\n"));
	gui_iface.draw_plot();
	return CMD_OK;
}

int process_pm(int nb) {
	/* the result replaces the active layer */
	if (flis_fit_lock_refuses_op(gfit, _("Pixel Math")))
		return CMD_GENERIC_ERROR;

	/* First we want to replace all variable by filename if exist. Return error if not
	 * Variables start and end by $ token.
	 */
	gchar *expression = g_shell_unquote(word[1], NULL);
	gchar *next, *cur;
	int count = 0;
	float min = -1.f;
	float max = -1.f;
	gboolean do_sum = TRUE;
	gboolean has_gfit = FALSE;

	// first replace $T with "gfit"
	GRegex *regex = g_regex_new("\\$T(?![A-Za-z0-9_])", 0, 0, NULL);
	gchar *cleaned_expression = g_regex_replace(regex, expression, -1, 0, "gfit", 0, NULL);
	g_regex_unref(regex);

	// Check if a replacement was made to set some flags and check if an image is really loaded
	if (g_strcmp0(expression, cleaned_expression) != 0) {
		if (!single_image_is_loaded()) {
			g_free(cleaned_expression);
			return CMD_ARG_ERROR;
		}
		has_gfit = TRUE;
	}

    g_free(expression);

    /* cleaned_expression is the expression we need to keep to work on it
     * Let's free it at the end
     */
    expression = g_strdup(cleaned_expression);

    /* as $T has already be changed, the number of tokens '$' must be even
     * Let's count them
     */
    cur = expression;
	while ((next = strchr(cur, '$')) != NULL) {
		cur = next + 1;
		count++;
	}

	if (count == 0 && !has_gfit) {
		siril_log_message(_("You need to add at least a loaded image or one image as variable. Use $ tokens to surround the file names .\n"));
		g_free(expression);
		g_free(cleaned_expression);
		return CMD_ARG_ERROR;
	} else if (count % 2 != 0) {
		siril_log_message(_("There is an unmatched $. Please check the expression.\n"));
		g_free(expression);
		g_free(cleaned_expression);
		return CMD_ARG_ERROR;
	}

	/* parse rescale and nosum options if they exist */
	if (nb > 1) {
		for (int i = 2; i < 5; i++) {
			if (!g_strcmp0(word[i], "-rescale")) {
				if (nb == 5) {
					gchar *end;
					min = g_ascii_strtod(word[i + 1], &end);
					if (end == word[i + 1] || min < 0 || min > 1) {
						siril_log_message(_("Rescale can only be done in the [0, 1] range.\n"));
						g_free(expression);
						g_free(cleaned_expression);
						return CMD_ARG_ERROR;
					}
					max = g_ascii_strtod(word[i + 2], &end);
					if (end == word[i + 2] || max < 0 || max > 1) {
						siril_log_message(_("Rescale can only be done in the [0, 1] range.\n"));
						g_free(expression);
						g_free(cleaned_expression);
						return CMD_ARG_ERROR;
					}
				} else {
					min = 0.f;
					max = 1.f;
				}
			} else if (!g_strcmp0(word[i], "-nosum")) {
				do_sum = FALSE;
			}
		}
	}

	struct pixel_math_data *args = calloc(1, sizeof(struct pixel_math_data));
	args->nb_rows = count / 2; // this is the number of variable
	args->varname = calloc(args->nb_rows, sizeof(gchar *));

	cur = expression;

	/* List all variables */
	char *start = cur;
	char *end = cur;
	gboolean first = TRUE;
	int i = 0;
	while (*cur) {
		if (*cur == '$') {
			if (first) {
				start = cur;
				first = FALSE;
			} else {
				end = cur;
				first = TRUE;
			}
		}
		if (start < end && *start) {
			*end = 0;
			gboolean found = FALSE;
			for (int j = 0; j < i; j++) {
/*				gchar *test = g_strrstr(args->varname[j], start + 1);
				if (test)*/
				if (!g_strcmp0(args->varname[j], start + 1))
					found = TRUE;
			}
			if (!found)
				args->varname[i++] = g_strdup(start + 1);
			start = cur = end;
		}
		cur++;
	}
	args->nb_rows = i; // this is the final number of variables
	args->varname = realloc(args->varname, i * sizeof(gchar *));

	int width = -1;
	int height = -1;
	int channel = -1;

	for (int j = 0; j < args->nb_rows; j++) {
		int w, h, c;
		if (args->varname && load_pm_var(args->varname[j], j, &w, &h, &c)) {
			if (j > 0)
				free_pm_var(j - 1);
			g_free(expression);
			g_free(cleaned_expression);
			free(args->varname);
			free(args);
			return CMD_INVALID_IMAGE;
		}

		if (channel == -1) {
			width = w;
			height = h;
			channel = c;
		} else {
			if (w != width || height != h || channel != c) {
				siril_log_message(_("Image must have same dimension\n"));
				free_pm_var(args->nb_rows);
				g_free(expression);
				g_free(cleaned_expression);
				free(args->varname);
				free(args);
				return CMD_INVALID_IMAGE;
			}
		}
	}

	/* gfit image MUST have same size of the others */
	if (has_gfit) {
		if (width == -1) {
			width = gfit->rx;
			height = gfit->ry;
			channel = gfit->naxes[2];
		}
		if (gfit->rx != width || height != gfit->ry || channel != gfit->naxes[2]) {
			siril_log_message(_("Image must have same dimension\n"));
			free_pm_var(args->nb_rows);
			g_free(expression);
			g_free(cleaned_expression);
			free(args->varname);
			free(args);
			return CMD_INVALID_IMAGE;
		}
	}

	/* OK. Now all prerequisites are ok. Let's remove the tokens
	 * cleaned_expression can be freed right after its last used
	 */
	g_free(expression);
	expression = g_shell_unquote(cleaned_expression, NULL);
	g_free(cleaned_expression);

	/* We must now replace the original variable names between the $ signs in the expression with
	 * the new generic variable names.
	 * This ensures that the variable names in the expression passed to pm match the variable names
	 * stored in args->varname
	 */
	gchar **chunks = g_strsplit(expression, "$", count + 1);
	for (int i = 0, j = 1; i < count / 2; i++) {
		int idx = 0;
		int k;
		for (k = 0; k < args->nb_rows; k++) {
			if (!g_strcmp0(chunks[2 * i + 1], args->varname[k])) {
				idx = k + 1;
				break;
			}
		}
		if (idx != k + 1) idx = j;
		g_free(chunks[2 * i + 1]);
		chunks[2 * i + 1] = g_strdup_printf("var_%d", idx);
		j++;
	}
	g_free(expression);
	expression = g_strjoinv(NULL, chunks);
	g_strfreev(chunks);

	/* Rewrite the variable names to var_1, var_2 etc. now the files are loaded.
	 * This avoids conflicts where characters are permitted in filenames but cannot
	 * be used in pixelmath variable names.
	 * We will amend the expression to match below.
	 */
	for (int j = 0; j < args->nb_rows; j++) {
		g_free(args->varname[j]);
		args->varname[j] = g_strdup_printf("var_%d", j + 1);
	}

	remove_spaces_from_str(expression);

	fits *fit = NULL;
	if (new_fit_image(&fit, width, height, channel, com.pref.force_16bit ? DATA_USHORT : DATA_FLOAT)) {
		free_pm_var(args->nb_rows);
		free(args->varname);
		free(args);
		return CMD_GENERIC_ERROR;
	}

	args->expression1 = expression;
	args->expression2 = NULL;
	args->expression3 = NULL;
	args->single_rgb = TRUE;
	args->fit = fit;
	args->ret = 0;
	args->from_ui = FALSE;
	args->do_sum = do_sum;
	args->has_gfit = has_gfit;
	if (min >= 0.f) {
		args->rescale = TRUE;
		args->min = min;
		args->max = max;
	} else {
		args->rescale = FALSE;
	}

	if (!start_in_new_thread(apply_pixel_math_operation, args)) {
		g_free(args->expression1);
		clearfits(fit);
		g_strfreev(args->varname);
		free(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct psf_cmd_data {
	fits *fit;
	int channel;
	rectangle selection;
};

static gpointer psf_cmd_worker(gpointer p) {
	struct psf_cmd_data *args = (struct psf_cmd_data *)p;
	starprofile profile = com.pref.starfinder_conf.profile;
	psf_error error = PSF_NO_ERR;
	fits *fit = args->fit;
	g_rw_lock_reader_lock(&fit->rwlock);
	struct phot_config *ps = phot_set_adjusted_for_image(fit);
	psf_star *result = psf_get_minimisation(fit, args->channel, &args->selection, TRUE, FALSE, ps, TRUE, profile, &error);
	free(ps);
	if (result) {
		gchar *str = format_psf_result(result, &args->selection, fit, NULL);
		siril_log_message("%s\n", str);
		g_free(str);
	}
	g_rw_lock_reader_unlock(&fit->rwlock);
	free_psf(result);
	free(args);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(0);
}

int process_psf(int nb){
	rectangle area;
	if (!get_selected_star_area(&area))
		return CMD_SELECTION_ERROR;

	if (gfit->naxes[2] > 1 && nb == 1 && com.headless) {
		siril_log_error(_("Please display the channel on which you want to compute the PSF or use -channel argument\n"));
		return CMD_GENERIC_ERROR;
	}

	int channel = gui_iface.get_active_vport();
	if (nb == 2) {
		gchar *next;
		channel = g_ascii_strtoull(word[1], &next, 10);
		if (word[1] == next || channel < 0 || channel >= (int)gfit->naxes[2]) {
			siril_log_message(_("Please provide the channel number starting from 0 for red\n"));
			return CMD_ARG_ERROR;
		}
	}

	struct psf_cmd_data *args = calloc(1, sizeof(struct psf_cmd_data));
	args->fit = gfit;
	args->channel = channel;
	args->selection = area;
	if (!start_in_new_thread(psf_cmd_worker, args)) {
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_seq_tilt(int nb) {
	gboolean draw_polygon = FALSE;

	sequence *seq;
	seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
		draw_polygon = TRUE;
	}
	// through GUI, in case the specified sequence is not the loaded sequence
	// load it before running
	if (!com.script && !com.python_script && !check_seq_is_comseq(seq)) {
		gui_iface.execute_idle_sync(set_seq, seq->seqname);
		free_sequence(seq, TRUE);
		seq = &com.seq;
		draw_polygon = TRUE;
	}

	struct tilt_data *args = calloc(sizeof(struct tilt_data), 1);
	args->seq = seq;
	args->draw_polygon = draw_polygon;

	apply_tilt_to_sequence(args);
	return CMD_OK;
}

/* outer is the outer ring radius used for the run, it sets the size of the area */
static int parse_star_position_arg(char *arg, sequence *seq, fits *first, double outer, rectangle *seqpsf_area, gchar **target_descr) {
	rectangle area;
	if (g_str_has_prefix(arg, "-at=") || g_str_has_prefix(arg, "-refat=")) {
		gchar *value, *end;
		if (arg[1] == 'a')
			value = arg + 4;
		else value = arg + 7;
		int x = g_ascii_strtoull(value, &end, 10);
		if (end == value) return CMD_ARG_ERROR;
		if (*end != ',') return CMD_ARG_ERROR;
		end++;
		value = end;
		int y = g_ascii_strtoull(value, &end, 10);
		if (end == value) return CMD_ARG_ERROR;

		double start = 1.5 * outer;
		double size = 3 * outer;

		area.x = x - start;
		area.y = y - start;
		area.w = size;
		area.h = size;
		if (area.x < 0 || area.y < 0 ||
				area.h <= 0 || area.w <= 0 ||
				area.x + area.w >= first->rx ||
				area.y + area.h >= first->ry) {
			siril_log_error(_("The given coordinates are not in the image, aborting\n"));
			return CMD_ARG_ERROR;
		}

		if (enforce_area_in_image(&area, seq, 0)) {
			siril_log_error(_("Selection was not completely inside the first image of the sequence, aborting.\n"));
			return CMD_SELECTION_ERROR;
		}
		if (target_descr && arg[1] != 'a')
			*target_descr = g_strdup_printf("at %d, %d", x, y);
	}
	else if (g_str_has_prefix(arg, "-wcs=") || g_str_has_prefix(arg, "-refwcs=")) {
		char *value;
		if (arg[1] == 'w')
			value = arg + 5;
		else value = arg + 8;
		char *sep = strchr(value, ',');
		if (!sep) {
			siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
			return CMD_ARG_ERROR;
		}
		*sep++ = '\0';
		char *end;
		double ra = g_ascii_strtod(value, &end);
		if (end == value) {
			siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
			return CMD_ARG_ERROR;
		}
		double dec = g_ascii_strtod(sep, &end);
		if (end == sep) {
			siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
			return CMD_ARG_ERROR;
		}

		if (!has_wcs(first)) {
			siril_log_message(_("The reference image of the sequence does not have the WCS information required for star selection by equatorial coordinates\n"));
			return CMD_FOR_PLATE_SOLVED;
		}
		double fx, fy;
		if (wcs2pix(first, ra, dec, &fx, &fy)) {
			siril_log_error(_("The given coordinates are not in the image, aborting\n"));
			return CMD_ARG_ERROR;
		}
		double dx, dy;
		siril_to_display(fx, fy, &dx, &dy, first->ry);
		double start = 1.5 * outer;
		double size = 3 * outer;
		area.x = dx - start;
		area.y = dy - start;
		area.w = size;
		area.h = size;
		if (area.x < 0 || area.y < 0 ||
				area.h <= 0 || area.w <= 0 ||
				area.x + area.w >= first->rx ||
				area.y + area.h >= first->ry) {
			siril_log_error(_("The given coordinates are not in the image, aborting\n"));
			return CMD_ARG_ERROR;
		}
		siril_log_message(_("Coordinates of the star: %.1f, %.1f\n"), dx, dy);
		if (target_descr && arg[1] != 'a')
			*target_descr = g_strdup_printf("at %f, %f", ra, dec);
	}
	else {
		siril_log_error(_("Invalid argument %s, aborting.\n"), arg);
		return CMD_ARG_ERROR;
	}
	*seqpsf_area = area;
	return CMD_OK;
}


/* seqpsf sequencename [channel] [{ -at=x,y | -wcs=ra,dec }] [-followstar] */
int process_seq_psf(int nb) {
	// Must have at least sequence name argument
	if (nb < 2) {
		siril_log_message(_("Sequence name is required as first argument (use '.' for current sequence)\n"));
		return CMD_ARG_ERROR;
	}

	sequence *seq = NULL;
	int layer = -1;
	gboolean has_area = FALSE;
	rectangle area = { 0 };
	gboolean followstar_set = FALSE;

	// First argument is always sequence name
	seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	gboolean use_current_seq = check_seq_is_comseq(seq);
	if (!com.script && !com.python_script && !use_current_seq) {
		gui_iface.execute_idle_sync(set_seq, seq->seqname);
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	// Parse remaining arguments in any order
	for (int i = 2; i < nb; i++) {
		if (strcmp(word[i], "-followstar") == 0) {
			followstar_set = TRUE;
		} else if (layer == -1) {
			// Try to parse as layer number
			gchar *end;
			int potential_layer = g_ascii_strtoull(word[i], &end, 10);
			if (end != word[i] && potential_layer < seq->nb_layers) {
				layer = potential_layer;
			} else {
				// Not a valid layer number, try as star position
				if (!has_area) {
					fits first = { 0 };
					if (seq_read_frame_metadata(seq, 0, &first)) {
						if (seq != &com.seq) free_sequence(seq, TRUE);
						return CMD_GENERIC_ERROR;
					}
					seq->current = 0;

					if (parse_star_position_arg(word[i], seq, &first, com.pref.phot_set.outer, &area, NULL) == 0) {
						has_area = TRUE;
						clearfits(&first);
					} else {
						clearfits(&first);
						siril_log_message(_("Invalid argument: %s\n"), word[i]);
						if (seq != &com.seq) free_sequence(seq, TRUE);
						return CMD_ARG_ERROR;
					}
				} else {
					siril_log_message(_("Invalid argument: %s\n"), word[i]);
					if (seq != &com.seq) free_sequence(seq, TRUE);
					return CMD_ARG_ERROR;
				}
			}
		} else if (!has_area) {
			// Try to parse as star position
			fits first = { 0 };
			if (seq_read_frame_metadata(seq, 0, &first)) {
				if (seq != &com.seq)
					free_sequence(seq, TRUE);
				return CMD_GENERIC_ERROR;
			}
			seq->current = 0;

			if (parse_star_position_arg(word[i], seq, &first, com.pref.phot_set.outer, &area, NULL) == 0) {
				has_area = TRUE;
				clearfits(&first);
			} else {
				clearfits(&first);
				siril_log_message(_("Invalid argument: %s\n"), word[i]);
				if (seq != &com.seq) free_sequence(seq, TRUE);
				return CMD_ARG_ERROR;
			}
		} else {
			siril_log_message(_("Invalid argument: %s\n"), word[i]);
			if (seq != &com.seq) free_sequence(seq, TRUE);
			return CMD_ARG_ERROR;
		}
	}

	// Set defaults for missing arguments
	if (layer == -1) {
		if (use_current_seq) {
			layer = gui_iface.get_active_vport();
		} else {
			layer = 0; // Default to first layer
		}
	}

	if (!has_area) {
		// a typed position wins over the selection
		if (com.selection.w > 0 && com.selection.h > 0) {
			area = com.selection;
			has_area = TRUE;
		} else {
			if (com.script) {
				siril_log_message(_("Layer and star position arguments are required when called from a script\n"));
				if (seq != &com.seq) free_sequence(seq, TRUE);
				return CMD_ARG_ERROR;
			}
			if (!com.headless) {
				siril_log_message(_("Layer and star position arguments are required, or make a selection around a star\n"));
				if (seq != &com.seq) free_sequence(seq, TRUE);
				return CMD_ARG_ERROR;
			}
		}
	}

	// Validate layer
	if (layer >= seq->nb_layers) {
		siril_log_message(_("PSF cannot be computed on channel %d for this sequence of %d channels\n"), layer, seq->nb_layers);
		if (seq != &com.seq) free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	// Validate selection area
	if (has_area) {
		if (area.w > 300 || area.h > 300) {
			siril_log_message(_("Current selection is too large. To determine the PSF, please make a selection around a single star.\n"));
			if (seq != &com.seq) free_sequence(seq, TRUE);
			return CMD_SELECTION_ERROR;
		}
		if (area.w <= 0 || area.h <= 0) {
			siril_log_message(_("Select an area first\n"));
			if (seq != &com.seq) free_sequence(seq, TRUE);
			return CMD_SELECTION_ERROR;
		}
		g_mutex_lock(&com.mutex);
		com.selection = area;
		g_mutex_unlock(&com.mutex);
	}

	// Set framing mode
	framing_mode framing = ORIGINAL_FRAME;
	if (followstar_set) {
		framing = FOLLOW_STAR_FRAME;
	} else {
		// Try registered frame first if available
		if (seq->regparam[layer]) {
			framing = REGISTERED_FRAME;
		}
	}

	siril_log_message(_("Running the PSF on the sequence, layer %d\n"), layer);
	int retval = seqpsf(seq, layer, FALSE, FALSE, FALSE, framing, TRUE, (com.script || com.python_script)) ? CMD_GENERIC_ERROR : CMD_OK;
	return retval;
}

// light_curve sequencename channel [-autoring] { -ninalist=file | [-auto] { -at=x,y | -wcs=ra,dec [-refat=x,y] [-refwcs=ra,dec] ... } }
int process_light_curve(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;
	gboolean has_GUI = FALSE;
	gboolean seq_has_wcs = FALSE;
	int refimage = sequence_find_refimage(seq);
	if (check_seq_is_comseq(seq)) { // we are in GUI
		free_sequence(seq, TRUE);
		seq = &com.seq;
		gui_iface.clear_all_photometry_and_plot(); // calls GTK+ code, but we're not in a script here
		gui_iface.init_plot_colors();
		has_GUI = TRUE;
		seq_has_wcs = has_wcs(gfit);
	} else { // we are in script or headless, loading the seq has loaded the ref image, we check if it has wcs info
		siril_log_debug("reference image in seqfile is %d\n", refimage);
		seq_has_wcs = sequence_ref_has_wcs(seq);
		seq->current = refimage;
	}

	gchar *end;
	int layer = g_ascii_strtoull(word[2], &end, 10);
	if (end == word[2] || layer >= seq->nb_layers) {
		siril_log_message(_("PSF cannot be computed on channel %d for this sequence of %d channels\n"), layer, seq->nb_layers);
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	if (sequence_drifts(seq, layer, seq->rx / 4))
		return CMD_GENERIC_ERROR;

	int argidx = 3;
	gboolean autoring = FALSE;
	if (!g_strcmp0(word[argidx], "-autoring")) {
		autoring = TRUE;
		if (nb == 3) {
			siril_log_message(_("Missing argument to command\n"));
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			return CMD_ARG_ERROR;
		}
		argidx++;
	}

	fits reffit = { 0 };
	double ring_inner = com.pref.phot_set.inner, ring_outer = com.pref.phot_set.outer;
	if (autoring) { // we detect the stars in the reference frame
		// reffit is kept until the end: its WCS is used to find the stars in headless mode
		if (seq_read_frame(seq, refimage, &reffit, FALSE, -1)) {
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			return CMD_GENERIC_ERROR;
		}
		float fwhm = measure_image_FWHM(&reffit, layer, NULL);
		if (fwhm <= 0.0f) {
			siril_log_error(_("Could not find stars in the reference image, aborting.\n"));
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			clearfits(&reffit);
			return CMD_GENERIC_ERROR;
		}
		/* automatic aperture is 2 times each star's FWHM, which can be
		 * significantly larger than the mean FWHM that we get here */
		ring_inner = com.pref.phot_set.auto_inner_factor * fwhm;
		ring_outer = com.pref.phot_set.auto_outer_factor * fwhm;
		siril_log_message(_("Setting inner and outer photometry ring radii to %.1f and %.1f (FWHM is %f)\n"),
				ring_inner, ring_outer, fwhm);
		if (com.pref.phot_set.force_radius && com.pref.phot_set.aperture >= ring_inner) {
			siril_log_error(_("The forced aperture radius (%.1f) is not smaller than the inner radius computed by -autoring (%.1f). Use a dynamic or a smaller aperture, aborting.\n"),
					com.pref.phot_set.aperture, ring_inner);
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			clearfits(&reffit);
			return CMD_ARG_ERROR;
		}
	} else {
		if (seq_read_frame_metadata(seq, refimage, &reffit)) {
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			return CMD_GENERIC_ERROR;
		}
		siril_log_message(_("Using preconfigured inner and outer photometry ring radii of %.1f and %.1f\n"),
				com.pref.phot_set.inner, com.pref.phot_set.outer);
	}
	g_assert(ring_inner < ring_outer);

	struct light_curve_args *args = calloc(1, sizeof(struct light_curve_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		if (seq != &com.seq)
			free_sequence(seq, TRUE);
		clearfits(&reffit);
		return CMD_ALLOC_ERROR;
	}
	// the settings are not modified, the radii are only used for this run
	args->inner = ring_inner;
	args->outer = ring_outer;

	/* we have a sequence and channel, now we iterate with seqpsf on the list of stars */
	if (g_str_has_prefix(word[argidx], "-ninastars=")) {
		char *file = word[argidx] + 11;
		int max_refs = DEFAULT_MAX_REF_STARS;
		if (argidx + 1 < nb && g_str_has_prefix(word[argidx + 1], "-maxrefs=")) {
			gchar *value = word[argidx + 1] + 9, *end_val;
			max_refs = g_ascii_strtoll(value, &end_val, 10);
			if (end_val == value || *end_val != '\0' || max_refs < 1 || max_refs > MAX_REF_STARS - 1) {
				siril_log_error(_("Invalid argument to %s, it must be between 1 and %d, aborting.\n"), "-maxrefs=", MAX_REF_STARS - 1);
				free_light_curve_args(args);
				if (seq != &com.seq)
					free_sequence(seq, TRUE);
				clearfits(&reffit);
				return CMD_ARG_ERROR;
			}
		}
		if (file[0] == '\0') {
			siril_log_error(_("Missing argument to %s, aborting.\n"), word[argidx]);
			free_light_curve_args(args);
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			clearfits(&reffit);
			return CMD_GENERIC_ERROR;
		}
		if (!seq_has_wcs) {
			siril_log_message(_("No image in the sequence was found with the WCS information required for star selection by equatorial coordinates, plate solve the reference or the current\n"));
			free_light_curve_args(args);
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			clearfits(&reffit);
			return CMD_FOR_PLATE_SOLVED;
		}
		if (parse_nina_stars_file_using_WCS(args, file, TRUE, TRUE, max_refs, has_GUI ? gfit : &reffit)) {
			if (seq != &com.seq)
				free_sequence(seq, TRUE);
			free_light_curve_args(args);
			clearfits(&reffit);
			return CMD_GENERIC_ERROR;
		}
	} else {
		args->areas = malloc((nb - argidx) * sizeof(rectangle));
		for (int arg_index = argidx; arg_index < nb; arg_index++) {
			if (parse_star_position_arg(word[arg_index], seq, has_GUI ? gfit : &reffit, ring_outer,
						&args->areas[arg_index - argidx], &args->target_descr)) {
				free_light_curve_args(args);
				if (seq != &com.seq)
					free_sequence(seq, TRUE);
				clearfits(&reffit);
				return CMD_ARG_ERROR;
			}
		}
		args->nb = nb - argidx;
	}
	clearfits(&reffit);
	args->seq = seq;
	args->layer = layer;
	args->display_graph = has_GUI;
	siril_log_debug("starting PSF analysis of %d stars\n", args->nb);

	if (!start_in_new_thread(light_curve_worker, args)) {
		free_light_curve_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_seq_crop(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	rectangle area;

	int startoptargs = 6;

	if (nb >= startoptargs) {
		gchar *endx, *endy, *endw, *endh;

		area.x = g_ascii_strtoull(word[2], &endx, 10);
		area.y = g_ascii_strtoull(word[3], &endy, 10);
		area.w = g_ascii_strtoull(word[4], &endw, 10);
		area.h = g_ascii_strtoull(word[5], &endh, 10);

		if (endx == word[2] || endy == word[3] || area.x < 0 || area.y < 0) {
			siril_log_message(_("Crop: x and y must be positive values.\n"));
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
			return CMD_ARG_ERROR;
		}
		if (endw == word[4] || endh == word[5] || area.w <= 0 || area.h <= 0) {
			siril_log_message(_("Crop: width and height must be greater than 0.\n"));
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
			return CMD_ARG_ERROR;
		}
	} else {
		siril_log_message(_("Crop: select a region or provide x, y, width, height\n"));
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	gchar *end1, *end2;
	int rx = g_ascii_strtoull(word[4], &end1, 10);
	int ry = g_ascii_strtoull(word[5], &end2, 10);

	if (end1 == word[4] || end2 == word[5] || rx > seq->rx || ry > seq->ry) {
		siril_log_message(_("Crop: width and height, respectively, must be less than %d and %d.\n"),
				seq->rx, seq->ry);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	struct crop_sequence_data *args = calloc(1, sizeof(struct crop_sequence_data));

	args->seq = seq;
	args->area = area;
	args->prefix = strdup("cropped_");

	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (g_str_has_prefix(word[i], "-prefix=")) {
					char *current = word[i], *value;
					value = current + 8;
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), current);
						free(args->prefix);
						free(args);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						return CMD_ARG_ERROR;
					}
					free(args->prefix);
					args->prefix = strdup(value);
				}
			}
		}
	}

	crop_sequence(args);
	return CMD_OK;
}

int process_seq_resample(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	struct scale_sequence_data *args = calloc(1, sizeof(struct scale_sequence_data));

	args->seq = seq;
	args->prefix = strdup("scaled_");
	args->scale = 1.0;
	args->interpolation = OPENCV_AREA;
	args->clamp = FALSE;

	for (int i = 2; i < nb; i++) {
		if (word[i]) {
			if (g_str_has_prefix(word[i], "-prefix=")) {
				char *current = word[i], *value;
				value = current + 8;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), current);
					free(args->prefix);
					free(args);
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					return CMD_ARG_ERROR;
				}
				free(args->prefix);
				args->prefix = strdup(value);
			}
			else if (g_str_has_prefix(word[i], "-height=")) {
				char *current = word[i] + 8, *end;
				double toY = g_ascii_strtod(current, &end);
				if (toY < 10) {
					siril_log_error(_("Error: height cannot be less than 10, aborting.\n"));
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					free(args->prefix);
					return CMD_ARG_ERROR;
				}
				args->scale = toY / (double) seq->ry;
			}
			else if (g_str_has_prefix(word[i], "-width=")) {
				char *current = word[i] + 7, *end;
				double toX = g_ascii_strtod(current, &end);
				if (toX < 10) {
					siril_log_error(_("Error: width cannot be less than 10, aborting.\n"));
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					free(args->prefix);
					return CMD_ARG_ERROR;
				}
				args->scale = toX / (double) seq->rx;
			} else if (g_str_has_prefix(word[i], "-maxdim=")) {
				char *current = word[i] + 8, *end;
				double maxdim = g_ascii_strtoull(current, &end, 10);
				if (maxdim < 10) {
					siril_log_error(_("Error: max dimension cannot be less than 10, aborting.\n"));
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						free(args->prefix);
					return CMD_ARG_ERROR;
				}
				if (seq->rx > seq->ry) {
					args->scale = maxdim / (double) seq->rx;
				} else {
					args->scale = maxdim / (double) seq->ry;
				}
			} else if (g_str_has_prefix(word[i], "-scale=")) {
				char *current = word[i] + 7, *end;
				args->scale = g_ascii_strtod(current, &end);
				if (args->scale < 0.01) {
					siril_log_error(_("Error: scale cannot be less than 0.01, aborting.\n"));
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					free(args->prefix);
					return CMD_ARG_ERROR;
				}
				if (current == end) {
					siril_log_error(_("Error parsing argument to -scale= (%s), aborting.\n"), current);
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					free(args->prefix);
					return CMD_ARG_ERROR;
				}
			}
			else if (g_str_has_prefix(word[i], "-interp=")) {
				char *current = word[i], *value;
				value = current + 8;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
				if(!g_ascii_strncasecmp(value, "nearest", 7) || !g_ascii_strncasecmp(value, "ne", 2)) {
					args->interpolation = OPENCV_NEAREST;
					args->clamp = FALSE;
					continue;
				}
				if(!g_ascii_strncasecmp(value, "cubic", 5) || !g_ascii_strncasecmp(value, "cu", 2)) {
					args->interpolation = OPENCV_CUBIC;
					args->clamp = TRUE;
					continue;
				}
				if(!g_ascii_strncasecmp(value, "lanczos4", 8) || !g_ascii_strncasecmp(value, "la", 2)) {
					args->interpolation = OPENCV_LANCZOS4;
					args->clamp = TRUE;
					continue;
				}
				if(!g_ascii_strncasecmp(value, "linear", 6) || !g_ascii_strncasecmp(value, "li", 2)) {
					args->interpolation = OPENCV_LINEAR;
					args->clamp = FALSE;
					continue;
				}
				if(!g_ascii_strncasecmp(value, "area", 4) || !g_ascii_strncasecmp(value, "ar", 2)) {
					args->interpolation = OPENCV_AREA;
					args->clamp = FALSE;
					continue;
				}
				siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
				return CMD_ARG_ERROR;
			}
		}
	}
	if (args->scale < 0.1) {
		siril_log_error(_("Error: scale cannot be less than 0.01, aborting.\n"));
		free(args->prefix);
		free(args);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}
	if (fabs(args->scale - 1.0) < 1.e-10) {
		siril_log_message(_("Scale is 1.0, nothing to do.\n"));
		free(args->prefix);
		free(args);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}

	scale_sequence(args);
	return CMD_OK;
}

// ============================================================================
// BG (Background)
// ============================================================================
struct bg_data {
	void (*destructor)(void *);
	rectangle selection;
	gboolean has_selection;
	double bg_values[3];  // Store background for up to 3 channels
	WORD us_bg_values[3];
	int nchannels;
};

/* All pixels are 0 or not a number.  There are no statistics then, which is not an
 * error like the lack of memory for them. */
static gboolean channel_has_no_data(const fits *fit, int layer, const rectangle *selection) {
	const rectangle area = selection ? *selection : (rectangle){ 0, 0, fit->rx, fit->ry };
	for (size_t y = fit->ry - area.y - area.h; y < fit->ry - area.y; y++) {
		for (size_t i = y * fit->rx + area.x; i < y * fit->rx + area.x + area.w; i++)
			if (fit->type == DATA_USHORT ? fit->pdata[layer][i] != 0 : fit->fpdata[layer][i] != 0.f && !isnan(fit->fpdata[layer][i]))
				return FALSE;
	}
	return TRUE;
}

static int bg_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct bg_data *data = (struct bg_data *)args->user;

	image_cfa_warning_check();

	rectangle *sel_ptr = data->has_selection ? &data->selection : NULL;
	data->nchannels = fit->naxes[2];
	if (sel_ptr && !area_is_in_image(sel_ptr, fit)) {
		siril_log_error(_("The selection is not entirely inside the image or layer\n"));
		return 1;
	}

	for (int layer = 0; layer < fit->naxes[2]; layer++) {
		double bg = channel_has_no_data(fit, layer, sel_ptr) ? 0.0 : background(fit, layer, sel_ptr, MULTI_THREADED);
		if (bg == -1.0)
			return 1;
		data->bg_values[layer] = bg;

		if (fit->type == DATA_USHORT) {
			data->us_bg_values[layer] = round_to_WORD(bg);
			data->bg_values[layer] = bg / get_normalized_value(fit);
		} else if (fit->type == DATA_FLOAT) {
			data->us_bg_values[layer] = float_to_ushort_range(bg);
		}
	}

	return 0;
}
/*
static void bg_idle_function(gpointer p) {
	struct generic_img_args *args = (struct generic_img_args *)p;
	struct bg_data *data = (struct bg_data *)args->user;

	for (int layer = 0; layer < data->nchannels; layer++) {
		siril_log_message(_("Background value (channel: #%d): %d (%.3e)\n"),
						  layer, data->us_bg_values[layer], data->bg_values[layer]);
	}
}
*/
static gchar *bg_log_hook(gpointer p, log_hook_detail detail) {
	struct bg_data *args = (struct bg_data*) p;
	if (detail == DETAILED && args->nchannels > 0) {
		if (args->nchannels == 1) {
			return g_strdup_printf(_("Background: %d (%.3e)"),
								   args->us_bg_values[0], args->bg_values[0]);
		} else {
			return g_strdup_printf(_("Background (RGB): %d, %d, %d"),
								   args->us_bg_values[0],
								   args->us_bg_values[1],
								   args->us_bg_values[2]);
		}
	}
	return g_strdup(_("Background computation"));
}

int process_bg(int nb) {
	// Allocate and initialize user data
	struct bg_data *data = calloc(1, sizeof(struct bg_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	flis_selection_part part = flis_selection_on_active_layer(&data->selection);
	if (part == SELECTION_OFF_LAYER) {
		free(data);
		return CMD_SELECTION_ERROR;
	}
	data->has_selection = part == SELECTION_ON_LAYER;
	data->nchannels = 0;

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_bg;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = FALSE;  // This doesn't modify gfit
	args->skip_generic_undo = TRUE;  // measurement-only: no undo state
	args->command = TRUE;
	args->user = data;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

static int bgnoise_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct noise_data *data = (struct noise_data *)args->user;

	image_cfa_warning_check();

	// Call the noise worker directly
	noise_worker(data);

	return 0;
}

static gchar *bgnoise_log_hook(gpointer p, log_hook_detail detail) {
	return g_strdup(_("Background noise estimation"));
}

int process_bgnoise(int nb) {
	// Allocate noise_data
	struct noise_data *noise_args = calloc(1, sizeof(struct noise_data));
	if (!noise_args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	noise_args->fit = gfit;
	noise_args->use_idle = FALSE;
	noise_args->display_results = TRUE;
	noise_args->display_start_end = TRUE;
	memset(noise_args->bgnoise, 0.0, sizeof(double[3]));

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(noise_args);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_bgnoise;
	args->idle_function = NULL;  // noise_worker handles its own idle function
	args->verbose = TRUE;
	args->command_updates_gfit = FALSE;  // This doesn't modify gfit
	args->skip_generic_undo = TRUE;  // measurement-only: no undo state
	args->command = TRUE;
	args->user = noise_args;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

struct histo_cmd_data {
	fits *fit;
	int nlayer;
};

static gpointer histo_cmd_worker(gpointer p) {
	struct histo_cmd_data *args = (struct histo_cmd_data *)p;
	GError *error = NULL;
	const gchar *clayer;

	fits *fit = args->fit;
	g_rw_lock_reader_lock(&fit->rwlock);
	image_cfa_warning_check();
	gsl_histogram *histo = computeHisto(fit, args->nlayer);
	if (!isrgb(fit))
		clayer = "bw";		//if B&W
	else
		clayer = channel_number_to_name(args->nlayer);
	g_rw_lock_reader_unlock(&fit->rwlock);
	gchar *filename = g_strdup_printf("histo_%s.dat", clayer);

	GFile *file = g_file_new_for_path(filename);
	g_free(filename);

	GOutputStream *output_stream = (GOutputStream*) g_file_replace(file, NULL, FALSE,
			G_FILE_CREATE_NONE, NULL, &error);

	if (output_stream == NULL) {
		if (error != NULL) {
			g_warning("%s\n", error->message);
			g_clear_error(&error);
			fprintf(stderr, "Cannot save histo\n");
		}
		g_object_unref(file);
		gsl_histogram_free(histo);
		free(args);
		siril_add_idle(end_generic, NULL);
		return GINT_TO_POINTER(1);
	}
	gint retval = 0;
	for (size_t i = 0; i < USHRT_MAX + 1; i++) {
		gchar *buffer = g_strdup_printf("%zu %d\n", i, (int) gsl_histogram_get(histo, i));

		if (!g_output_stream_write_all(output_stream, buffer, strlen(buffer), NULL, NULL, &error)) {
			g_warning("%s\n", error->message);
			g_free(buffer);
			g_clear_error(&error);
			g_object_unref(output_stream);
			g_object_unref(file);
			gsl_histogram_free(histo);
			free(args);
			siril_add_idle(end_generic, NULL);
			return GINT_TO_POINTER(1);
		}
		g_free(buffer);
	}

	siril_log_message(_("The file %s has been created for the %s layer.\n"), g_file_peek_path(file), clayer);

	g_object_unref(output_stream);
	g_object_unref(file);
	gsl_histogram_free(histo);
	free(args);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(retval);
}

int process_healpix(int nb) {
	if (!has_wcs(gfit)) {
		siril_log_error(_("This command only works on plate solved images\n"));
		return CMD_FOR_PLATE_SOLVED;
	}
	if (log_image_healpixels(gfit) != 0)
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

int process_histo(int nb) {
	gchar *end;
	int nlayer = g_ascii_strtoull(word[1], &end, 10);

	if (end == word[1] || nlayer > 3 || nlayer < 0)
		return CMD_INVALID_IMAGE;

	struct histo_cmd_data *args = calloc(1, sizeof(struct histo_cmd_data));
	args->fit = gfit;
	args->nlayer = nlayer;
	if (!start_in_new_thread(histo_cmd_worker, args)) {
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_tilt(int nb) {
	if (word[1] && !g_ascii_strcasecmp(word[1], "clear")) {
		clear_sensor_tilt();
		siril_log_message(_("Clearing tilt information\n"));
		gui_iface.redraw_image_async(REDRAW_OVERLAY);
	} else {
		gui_iface.set_busy(TRUE);
		draw_sensor_tilt(gfit);
		gui_iface.set_busy(FALSE);
	}

	return CMD_OK;
}

int process_inspector(int nb) {
	if (com.headless) {
		siril_log_error(_("Error: cannot run inspector while headless"));
		return CMD_ARG_ERROR;
	}
	gui_iface.compute_aberration_inspector();
	return CMD_OK;
}

// Enum to distinguish threshold operations
typedef enum {
	THRESH_BOTH,
	THRESH_LO,
	THRESH_HI
} thresh_type;

// Structure to hold threshold-specific data
struct thresh_data {
	void (*destructor)(void *);  // Required as first member
	thresh_type type;
	int lo;
	int hi;
};

// Image processing hook for threshold operations
static int thresh_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct thresh_data *data = (struct thresh_data *)args->user;

	// Perform the threshold operation(s)
	if (data->type == THRESH_BOTH || data->type == THRESH_LO) {
		threshlo(fit, data->lo);
	}
	if (data->type == THRESH_BOTH || data->type == THRESH_HI) {
		threshhi(fit, data->hi);
	}

	return 0;
}

static gchar *thresh_log_hook(gpointer p, log_hook_detail detail) {
	struct thresh_data *args = (struct thresh_data *) p;
	if (args->type == THRESH_LO) {
		return g_strdup_printf(_("Low threshold: %d"), args->lo);
	} else if (args->type == THRESH_HI) {
		return g_strdup_printf(_("High threshold: %d"), args->hi);
	}
	return g_strdup_printf(_("Threshold: lo = %d, hi = %d"), args->lo, args->hi);
}

/* NDE serializers for arith.thresh.  The hook reads type, lo, hi. */
static gchar *thresh_serialize(gconstpointer user) {
	const struct thresh_data *d = user;
	GString *kv = nde_kv_start();
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "type", d->type);
	nde_kv_add_int(kv, "lo", d->lo);
	nde_kv_add_int(kv, "hi", d->hi);
	return nde_kv_end(kv);
}

static gpointer thresh_deserialize(const gchar *blob, int version) {
	if (version > op_desc_thresh.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 type, lo, hi;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "type", &type) &&
	                   nde_kv_get_int(kv, "lo", &lo) &&
	                   nde_kv_get_int(kv, "hi", &hi));
	struct thresh_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->type = (thresh_type)type;
		d->lo = (int)lo;
		d->hi = (int)hi;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *thresh_check(gconstpointer user) {
	const struct thresh_data *d = user;
	if (d->type < THRESH_BOTH || d->type > THRESH_HI)
		return g_strdup(_("Unknown type of threshold."));
	if (d->type != THRESH_HI && (d->lo < 0 || d->lo > USHRT_MAX))
		return g_strdup(_("The low threshold must be in the range [0, 65535]."));
	if (d->type != THRESH_LO && (d->hi < 0 || d->hi > USHRT_MAX))
		return g_strdup(_("The high threshold must be in the range [0, 65535]."));
	if (d->type == THRESH_BOTH && d->lo >= d->hi)
		return g_strdup(_("lo must be strictly smaller than hi"));
	return NULL;
}

// Unified threshold processing function
int process_thresh(int nb) {
	gboolean mask_aware = FALSE;
	const char *num_args[2] = { NULL, NULL };
	int num_index = 0;
	gchar *end1, *end2;

	const gboolean is_8bit = gfit->orig_bitpix == BYTE_IMG;
	const int maxlevel = UCHAR_MAX;	// of 8-bit images
	thresh_type type;
	int lo = 0, hi = maxlevel;

	/* Scan arguments (order-independent for -mask) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (num_index < 2) {
			num_args[num_index++] = word[i];
		} else {
			siril_log_message(_("Invalid argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	/* Determine operation type by command name */
	if (strcmp(word[0], "thresh") == 0) {
		if (num_index != 2)
			return CMD_ARG_ERROR;

		type = THRESH_BOTH;

		lo = g_ascii_strtoull(num_args[0], &end1, 10);
		if (end1 == num_args[0] || (is_8bit && lo > maxlevel)) {
			siril_log_message(_("Replacement value is out of range (0 - %d)\n"), maxlevel);
			return CMD_ARG_ERROR;
		}

		hi = g_ascii_strtoull(num_args[1], &end2, 10);
		if (end2 == num_args[1] || (is_8bit && hi > maxlevel)) {
			siril_log_message(_("Replacement value is out of range (0 - %d)\n"), maxlevel);
			return CMD_ARG_ERROR;
		}

	} else if (strcmp(word[0], "threshlo") == 0) {
		if (num_index != 1)
			return CMD_ARG_ERROR;

		type = THRESH_LO;

		lo = g_ascii_strtoull(num_args[0], &end1, 10);
		if (end1 == num_args[0] || (is_8bit && lo > maxlevel)) {
			siril_log_message(_("Replacement value is out of range (0 - %d)\n"), maxlevel);
			return CMD_ARG_ERROR;
		}

	} else if (strcmp(word[0], "threshhi") == 0) {
		if (num_index != 1)
			return CMD_ARG_ERROR;

		type = THRESH_HI;

		hi = g_ascii_strtoull(num_args[0], &end1, 10);
		if (end1 == num_args[0] || (is_8bit && hi > maxlevel)) {
			siril_log_message(_("Replacement value is out of range (0 - %d)\n"), maxlevel);
			return CMD_ARG_ERROR;
		}

	} else {
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize user data */
	struct thresh_data *data = calloc(1, sizeof(struct thresh_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}


	data->type = type;
	data->lo = lo;
	data->hi = hi;
	if (op_descriptor_refuses(&op_desc_thresh, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_thresh;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	/* Start the worker thread */
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}


// Structure for neg operation (simple, no extra data needed)
struct neg_data {
	void (*destructor)(void *);  // Required as first member
};

// Image processing hook for neg
static int neg_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	pos_to_neg(fit);
	return 0;
}

// Main command function for neg
int process_neg(int nb) {
	// Allocate and initialize user data
	struct neg_data *data = calloc(1, sizeof(struct neg_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	gboolean use_mask = FALSE;
	if (!g_strcmp0(word[1], "-mask")) {
		use_mask = TRUE;
	}


	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_neg;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->user = data;
	args->mask_aware = use_mask;
	// No log_hook required here as the basic description is enough
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	// Start the worker thread
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct nozero_data {
	void (*destructor)(void *);
	int level;
};

static int nozero_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct nozero_data *data = (struct nozero_data *)args->user;
	nozero(fit, (WORD)data->level);
	return 0;
}

static gchar *nozero_log_hook(gpointer p, log_hook_detail detail) {
	struct nozero_data *args = (struct nozero_data*) p;
	return g_strdup_printf(_("Replace zeros with %d"), args->level);
}

/* NDE serializers for arith.nozero.  The hook reads level. */
static gchar *nozero_serialize(gconstpointer user) {
	const struct nozero_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "level", d->level);
	return nde_kv_end(kv);
}

static gpointer nozero_deserialize(const gchar *blob, int version) {
	if (version > op_desc_nozero.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 level;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "level", &level));
	struct nozero_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->level = (int)CLAMP(level, -1, G_MAXINT);
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *nozero_check(gconstpointer user) {
	const struct nozero_data *d = user;
	if (d->level < 0 || d->level > USHRT_MAX)
		return g_strdup(_("The replacement value must be in the range [0, 65535]."));
	return NULL;
}

int process_nozero(int nb) {
	gchar *end;
	int level = g_ascii_strtoull(word[1], &end, 10);
	if (end == word[1] || (gfit->orig_bitpix == BYTE_IMG && level > UCHAR_MAX)) {
		siril_log_message(_("Replacement value is out of range (0 - %d)\n"), gfit->orig_bitpix == BYTE_IMG ? UCHAR_MAX : USHRT_MAX);
		return CMD_ARG_ERROR;
	}

	// Allocate and initialize user data
	struct nozero_data *data = calloc(1, sizeof(struct nozero_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->level = level;
	if (op_descriptor_refuses(&op_desc_nozero, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_nozero;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

// Structure to hold DDP-specific data
struct ddp_data {
	void (*destructor)(void *);  // Required as first member, can be NULL
	float level;
	float coeff;
	float sigma;
};

// Image processing hook for DDP
static int ddp_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct ddp_data *data = (struct ddp_data *)args->user;

	// Perform the DDP operation
	int retval = ddp(fit, data->level, data->coeff, data->sigma);

	return retval;
}

static gchar *ddp_log_hook(gpointer p, log_hook_detail detail) {
	struct ddp_data *args = (struct ddp_data*) p;
	if (detail == SUMMARY) {
		return g_strdup_printf(_("DDP: level %.3f, coeff %.3f, Sigma %.3f"), args->level, args->coeff, args->sigma);
	}
	return g_strdup_printf(_("Digital Development Processing: level %.3f, coeff %.3f, Sigma %.3f"), args->level, args->coeff, args->sigma);
}

/* NDE serializers for filters.ddp.  The hook reads level, coeff, sigma. */
static gchar *ddp_serialize(gconstpointer user) {
	const struct ddp_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "level", d->level);
	nde_kv_add_float(kv, "coeff", d->coeff);
	nde_kv_add_float(kv, "sigma", d->sigma);
	return nde_kv_end(kv);
}

static gpointer ddp_deserialize(const gchar *blob, int version) {
	if (version > op_desc_ddp.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float level, coeff, sigma;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "level", &level) &&
	                   nde_kv_get_float(kv, "coeff", &coeff) &&
	                   nde_kv_get_float(kv, "sigma", &sigma));
	struct ddp_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->level = level;
		d->coeff = coeff;
		d->sigma = sigma;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *ddp_check(gconstpointer user) {
	const struct ddp_data *d = user;
	if (!(d->level >= 0.f && d->level <= USHRT_MAX_SINGLE))
		return g_strdup(_("Level value is incorrect"));
	if (!(d->coeff >= 0.f) || !isfinite(d->coeff))
		return g_strdup(_("Coeff value is incorrect"));
	if (!(d->sigma >= 0.f) || !isfinite(d->sigma))
		return g_strdup(_("Sigma value is incorrect"));
	return NULL;
}

// Main command function
int process_ddp(int nb) {
	gboolean mask_aware = FALSE;
	const char *num_args[3] = { NULL, NULL, NULL };
	int num_index = 0;
	gchar *end;

	/* Scan arguments (order-independent for -mask) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (num_index < 3) {
			num_args[num_index++] = word[i];
		} else {
			siril_log_message(_("Invalid argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (num_index != 3) {
		siril_log_message(_("DDP requires 3 numeric arguments: level coeff sigma\n"));
		return CMD_ARG_ERROR;
	}

	float level = (float) g_ascii_strtod(num_args[0], &end);
	if (end == num_args[0]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[0]);
		return CMD_ARG_ERROR;
	}

	float coeff = g_ascii_strtod(num_args[1], &end);
	if (end == num_args[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[1]);
		return CMD_ARG_ERROR;
	}

	float sigma = g_ascii_strtod(num_args[2], &end);
	if (end == num_args[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[2]);
		return CMD_ARG_ERROR;
	}

	image_cfa_warning_check();

	/* Allocate and initialize user data */
	struct ddp_data *ddp_args = calloc(1, sizeof(struct ddp_data));
	if (!ddp_args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	ddp_args->destructor = NULL;  // Use default free()
	ddp_args->level = level;
	ddp_args->coeff = coeff;
	ddp_args->sigma = sigma;
	if (op_descriptor_refuses(&op_desc_ddp, ddp_args)) {
		free(ddp_args);
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(ddp_args);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_ddp;
	args->idle_function = NULL;  // Use default
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;  // This command modifies gfit
	args->command = TRUE; // calling as command, not from GUI
	args->user = ddp_args;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	/* Start the worker thread */
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}


int process_new(int nb){
	int width, height, layers;
	gchar *end, *endw, *endh;
	char *filename = NULL;

	width = g_ascii_strtod(word[1], &endw);
	height = g_ascii_strtod(word[2], &endh);
	layers = g_ascii_strtoull(word[3], &end, 10);
	if (end == word[3] || (layers != 1 && layers != 3)) {
		siril_log_message(_("Number of layers MUST be 1 or 3\n"));
		return CMD_ARG_ERROR;
	}
	if (endw == word[1] || endh == word[2] || !height || !width) {
		siril_log_message(_("Width and Height must be positive values.\n"));
		return CMD_ARG_ERROR;
	}

	/* If a filename has been set */
	if (nb == 5 && (word[4][0] != '\0')) {
		filename = strdup(word[4]);
	} else {
		filename = strdup(_("new empty image"));
	}

	close_single_image();
	close_sequence(FALSE);

	fits *fit = NULL;
	if (new_fit_image(&fit, width, height, layers, DATA_FLOAT)) {
		free(filename);
		return CMD_GENERIC_ERROR;
	}
	memset(fit->fdata, 0, width * height * layers * sizeof(float));
	swap_into_gfit(fit);
	clearfits(fit);
	free(fit);

	com.seq.current = UNRELATED_IMAGE;
	create_uniq_from_gfit(filename, FALSE, "generated");
	if (!com.headless)
		gui_iface.on_image_loaded();
	return CMD_OK;
}

int process_visu(int nb) {
	gchar *end1, *end2;
	int low = g_ascii_strtoull(word[1], &end1, 10);
	int high = g_ascii_strtoull(word[2], &end2, 10);
	if ((end2 == word[2] || high > USHRT_MAX) || (end1 == word[1] || low < 0)) {
		siril_log_message(_("Values must be positive and less than %d.\n"), USHRT_MAX);
		return CMD_ARG_ERROR;
	}
	visu(gfit, low, high);
	return CMD_OK;
}

struct ffill_data {
	void (*destructor)(void *);
	int level;
	rectangle area;
};

static int ffill_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct ffill_data *data = (struct ffill_data *)args->user;
	rectangle area = data->area;

	int retval = fill(fit, data->level, &area);
	if (retval) {
		return retval;
	}

	// Mirror operation
	area.x = fit->rx - area.x - area.w;
	area.y = fit->ry - area.y - area.h;
	return fill(fit, data->level, &area);
}

static gchar *ffill_log_hook(gpointer p, log_hook_detail detail) {
	struct ffill_data *args = (struct ffill_data*) p;
	return g_strdup_printf(_("Fill mirrored region with level %d"), args->level);
}

/* NDE serializers for arith.ffill.  The hook reads level and the area
 * rectangle (the mirrored region is derived from area at replay time). */
static gchar *ffill_serialize(gconstpointer user) {
	const struct ffill_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "level", d->level);
	nde_kv_add_int(kv, "x", d->area.x);
	nde_kv_add_int(kv, "y", d->area.y);
	nde_kv_add_int(kv, "w", d->area.w);
	nde_kv_add_int(kv, "h", d->area.h);
	return nde_kv_end(kv);
}

static gpointer ffill_deserialize(const gchar *blob, int version) {
	if (version > op_desc_ffill.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 level, x, y, w, h;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "level", &level) &&
	                   nde_kv_get_int(kv, "x", &x) &&
	                   nde_kv_get_int(kv, "y", &y) &&
	                   nde_kv_get_int(kv, "w", &w) &&
	                   nde_kv_get_int(kv, "h", &h));
	struct ffill_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->level = (int)level;
		d->area.x = (int)x; d->area.y = (int)y;
		d->area.w = (int)w; d->area.h = (int)h;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *ffill_check(gconstpointer user) {
	const struct ffill_data *d = user;
	if (d->level < 0 || d->level > USHRT_MAX)
		return g_strdup(_("The fill value must be in the range [0, 65535]."));
	return NULL;
}

/* The arguments of fill and ffill: value [x y width height] [-mask].  Without
 * coordinates typed is FALSE and area is not set.  fill has always ignored more
 * numbers (more_allowed). */
static gboolean read_fill_arguments(int nb, gboolean more_allowed, int *level, rectangle *area, gboolean *typed, gboolean *mask_aware) {
	char *args[5];
	int n = 0;
	*mask_aware = FALSE;
	for (int i = 1; i < nb; i++) {
		if (!g_strcmp0(word[i], "-mask"))
			*mask_aware = TRUE;
		else if (n < 5)
			args[n++] = word[i];
		else if (!more_allowed) {
			siril_log_message(_("Unknown argument %s\n"), word[i]);
			return FALSE;
		}
	}
	if (n == 0) {
		siril_log_message(_("Missing fill value argument.\n"));
		return FALSE;
	}
	gchar *end;
	guint64 value = g_ascii_strtoull(args[0], &end, 10);
	if (end == args[0] || value > USHRT_MAX) {
		siril_log_message(_("Value must be positive and less than %d.\n"), USHRT_MAX);
		return FALSE;
	}
	*level = (int)value;
	*typed = n > 1;
	if (*typed && (n < 5 || !read_typed_area(args + 1, area))) {
		siril_log_error(_("x, y, width and height must be an area inside the image or layer of %d x %d pixels.\n"), gfit->rx, gfit->ry);
		return FALSE;
	}
	return TRUE;
}

int process_ffill(int nb) {
	gboolean mask_aware, typed;
	rectangle area;
	int level;
	if (!read_fill_arguments(nb, FALSE, &level, &area, &typed, &mask_aware))
		return CMD_ARG_ERROR;

	/* a typed area wins over the selection */
	if (!typed) {
		flis_selection_part part = flis_selection_on_active_layer(&area);
		if (part == SELECTION_OFF_LAYER)
			return CMD_SELECTION_ERROR;
		if (part == SELECTION_NONE) {
			siril_log_message(_("Fill2: select a region or provide x, y, width, height\n"));
			return CMD_ARG_ERROR;
		}
		flis_warn_hidden_part();
	}

	/* Allocate and initialize user data */
	struct ffill_data *data = calloc(1, sizeof(struct ffill_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->level = level;
	data->area = area;

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_ffill;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

cmd_errors parse_findstar(struct starfinder_data *args, int start, int nb) {
	for (int i = start; i < nb; i++) {
		char *current = word[i], *value;
		if (g_str_has_prefix(current, "-out=")) {
			value = current + 5;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				return CMD_ARG_ERROR;
			}
			/* Make sure path exists */
			gchar *dirname = g_path_get_dirname(value);
			if (siril_mkdir_with_parents(dirname, 0755) < 0) {
				g_free(dirname);
				return CMD_GENERIC_ERROR;
			}
			g_free(dirname);
			args->starfile = g_strdup(value);
			siril_log_debug("Findstar: saving at %s\n", args->starfile);
		} else if (g_str_has_prefix(word[i], "-layer=")) {
			int nb_layers = (start == 2) ? args->im.from_seq->nb_layers : args->im.fit->naxes[2];
			if (nb_layers == 1) {  // handling mono case
				siril_log_message(_("This sequence is mono, ignoring layer number.\n"));
				continue;
			}
			value = current + 7;
			gchar *end;
			int layer = g_ascii_strtoull(value, &end, 10);
			if (end == value || layer < 0 || layer > 2) {
				siril_log_message(_("Unknown layer number %s, must be between 0 and 2, will use green layer.\n"), value);
				layer = GLAYER;
				continue;
			}
			args->layer = layer;
		} else if (g_str_has_prefix(word[i], "-maxstars=")) {
			char *current = word[i], *value;
			value = current + 10;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				return CMD_ARG_ERROR;
			}
			gchar *end;
			int max_stars = g_ascii_strtoull(value, &end, 10);
			if (end == value || max_stars > MAX_STARS_FITTED || max_stars < MIN_STARS_FITTED) {
				// limiting values to avoid too long computation or too low number of candidates
				siril_log_message(_("Max number of stars %s not allowed. Should be between %d and %d.\n"), value, MIN_STARS_FITTED, MAX_STARS_FITTED);
				return CMD_ARG_ERROR;
			}
			args->max_stars_fitted = max_stars;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	}
	return CMD_OK;
}

int process_findstar(int nb) {
	int layer;
	if (!(com.script || (com.python_script && !com.headless))) {
		layer = gui_iface.get_active_vport();
	} else {
		layer = (gfit->naxes[2] > 1) ? GLAYER : RLAYER;
	}

	struct starfinder_data *args = calloc(1, sizeof(struct starfinder_data));
	/* Clamp out-of-range vports to a real channel: for FLIS the active
	 * layer can be mono even though the GUI displays the RGB composite,
	 * and for plain RGB images the RGB vport (3) has no channel of its
	 * own — master passed it straight into statistics(), an
	 * out-of-bounds pdata access.  Pick the same channel the scripted
	 * path uses (green for multi-channel, red for mono) so GUI and
	 * script results agree. */
	if (layer >= (int)gfit->naxes[2])
		layer = (gfit->naxes[2] > 1) ? GLAYER : RLAYER;
	args->layer = layer;
	args->im.fit = gfit;
	if (sequence_is_loaded() && com.seq.current >= 0) {
		args->im.from_seq = &com.seq;
		args->im.index_in_seq = com.seq.current;
	} else {
		args->im.from_seq = NULL;
		args->im.index_in_seq = -1;
	}

	// initializing args
	args->starfile = NULL;
	args->max_stars_fitted = 0;
	args->threading = MULTI_THREADED;
	args->update_GUI = !com.script || com.python_script;
	siril_log_debug("findstar profiling %s stars\n", (com.pref.starfinder_conf.profile == PSF_GAUSSIAN) ? "Gaussian" : "Moffat");

	cmd_errors argparsing = parse_findstar(args, 1, nb);

	if (argparsing) {
		if (args->starfile) g_free(args->starfile);
		free(args);
		return argparsing;
	}
	if (!com.script) {
		rectangle area;
		flis_selection_part part = flis_selection_on_active_layer(&area);
		if (part == SELECTION_OFF_LAYER) {
			g_free(args->starfile);
			free(args);
			return CMD_SELECTION_ERROR;
		}
		if (part == SELECTION_ON_LAYER)
			args->selection = area;
	}
	if (has_wcs(args->im.fit) && (args->starfile || args->update_GUI)) {
		args->save_eqcoords = TRUE;
		args->ref_wcs = args->im.fit->keywords.wcslib;
	} else {
		args->save_eqcoords = FALSE;
	}

	if (!start_in_new_thread(findstar_worker, args)) {
		g_free(args->starfile);
		free(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_seq_findstar(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	struct starfinder_data *args = calloc(1, sizeof(struct starfinder_data));
	int layer;
	if (!(com.script || (com.python_script && !com.headless)) && check_seq_is_comseq(seq)) { // we use vport only if seq is com.seq
		layer = gui_iface.get_active_vport();
	} else {
		layer = (seq->nb_layers > 1) ? GLAYER : RLAYER;
	}
	// initializing findstar args
	args->layer = layer;
	args->im.fit = NULL;
	args->im.from_seq = seq;
	args->im.index_in_seq = -1;
	args->max_stars_fitted = 0;
	args->update_GUI = FALSE;
	args->save_to_file = TRUE;
	args->save_eqcoords = TRUE;	// managed in apply_findstar_to_sequence()

	args->starfile = NULL;
	cmd_errors argparsing = parse_findstar(args, 2, nb);

	if (argparsing) {
		if (args->starfile) g_free(args->starfile);
		free(args);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return argparsing;
	}
	if (args->starfile) {
		siril_log_message(_("Option -out= is not available for sequences, ignoring\n"));
		g_free(args->starfile);
		args->starfile = NULL;
	}

	fits tmpfit = { 0 };
	seq_read_frame_metadata(seq, sequence_find_refimage(seq), &tmpfit);
	gboolean mono = (tmpfit.naxes[2] == 1);
	gboolean cfa = (tmpfit.keywords.bayer_pattern[0] != '\0');
	clearfits(&tmpfit);
	if (mono && cfa) {
		gui_iface.switch_to_tab(OUTPUT_LOGS);
		siril_log_warning(_("Warning: sequence contains undebayered CFA images. Star detection may produce results for this sequence but will not perform optimally and star parameters may be inaccurate.\n"));
	}

	return apply_findstar_to_sequence(args);
}

struct findhot_data {
	destructor destroy_fn;
	double sig[2];
	gchar *filename;
};

static void free_findhot_data(void *p) {
	struct findhot_data *data = (struct findhot_data *)p;
	g_free(data->filename);
	free(data);
}

static int findhot_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct findhot_data *data = (struct findhot_data *)args->user;
	GError *error = NULL;
	long icold, ihot;

	deviant_pixel *dev = find_deviant_pixels(fit, data->sig, &icold, &ihot, FALSE);
	siril_log_message(_("%ld cold and %ld hot pixels\n"), icold, ihot);

	GFile *file = g_file_new_for_path(data->filename);
	GOutputStream *output_stream = (GOutputStream *) g_file_replace(file, NULL, FALSE,
			G_FILE_CREATE_NONE, NULL, &error);

	if (!output_stream) {
		if (error) {
			g_warning("%s\n", error->message);
			g_clear_error(&error);
			siril_log_error(_("Could not open file: %s\n"), data->filename);
		}
		g_object_unref(file);
		free(dev);
		return CMD_FILE_NOT_FOUND;
	}

	int ret = 0;
	for (int i = 0; i < icold + ihot; i++) {
		int y = fit->ry - (int) dev[i].p.y - 1;  /* FITS is stored bottom to top */
		char type = (dev[i].type == HOT_PIXEL) ? 'H' : 'C';
		gchar *buffer = g_strdup_printf("P %d %d %c\n", (int) dev[i].p.x, y, type);
		if (!g_output_stream_write_all(output_stream, buffer, strlen(buffer), NULL, NULL, &error)) {
			g_warning("%s\n", error->message);
			g_free(buffer);
			g_clear_error(&error);
			ret = CMD_GENERIC_ERROR;
			break;
		}
		g_free(buffer);
	}

	free(dev);
	g_object_unref(output_stream);
	g_object_unref(file);
	return ret;
}

int process_findhot(int nb){
	if (gfit->naxes[2] != 1) {
		siril_log_message(_("find_hot must be applied on an one-channel master-dark frame"));
		return CMD_NEED_INIT_FIRST;
	}
	gchar *end;

	struct findhot_data *data = calloc(1, sizeof(struct findhot_data));
	data->destroy_fn = free_findhot_data;
	data->sig[0] = g_ascii_strtod(word[2], &end);
	if (end == word[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
		free_findhot_data(data);
		return CMD_ARG_ERROR;
	}
	data->sig[1] = g_ascii_strtod(word[3], &end);
	if (end == word[3]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[3]);
		free_findhot_data(data);
		return CMD_ARG_ERROR;
	}
	data->filename = g_strdup_printf("%s.lst", word[1]);

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_findhot;
	args->verbose = TRUE;
	args->command = TRUE;
	args->skip_generic_undo = TRUE;
	args->user = data;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

static int fix_xtrans_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	return fix_xtrans_ac(fit);
}

int process_fix_xtrans(int nb) {
	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_fix_xtrans;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_cosme(int nb) {
	gchar *filename;
	if (!g_str_has_suffix(word[1], ".lst")) {
		filename = g_strdup_printf("%s.lst", word[1]);
	} else {
		filename = g_strdup(word[1]);
	}

	if (!g_file_test(filename, G_FILE_TEST_EXISTS)) {
		siril_log_error(_("File [%s] does not exist.\n"), filename);
		g_free(filename);
		return CMD_FILE_NOT_FOUND;
	}

	GFile *file = g_file_new_for_path(filename);
	g_free(filename);

	int is_cfa = (word[0][5] == '_') ? 1 : 0;

	// Allocate parameters using the new allocator
	struct cosme_data *params = new_cosme_data();
	if (!params) {
		PRINT_ALLOC_ERR;
		g_object_unref(file);
		return CMD_GENERIC_ERROR;
	}

	params->file = file;  // Transfer ownership
	params->is_cfa = is_cfa;
	params->fit = NULL;  // Not used in this context
	params->seq = NULL;  // Not used in this context
	params->prefix = NULL;  // Not used in this context

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_cosme_data(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_cosme;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_seq_cosme(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	gchar *filename;

	if (!g_str_has_suffix(word[2], ".lst")) {
		filename = g_strdup_printf("%s.lst", word[2]);
	} else {
		filename = g_strdup(word[2]);
	}

	if (!g_file_test(filename, G_FILE_TEST_EXISTS)) {
		siril_log_error(_("File [%s] does not exist.\n"), filename);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		g_free(filename);
		return CMD_FILE_NOT_FOUND;
	}

	GFile *file = g_file_new_for_path(filename);
	g_free(filename);

	struct cosme_data *args = calloc(1, sizeof(struct cosme_data));
	args->prefix = strdup("cosme_");

	if (g_str_has_prefix(word[3], "-prefix=")) {
		char *current = word[3], *value;
		value = current + 8;
		if (value[0] == '\0') {
			g_object_unref(file);
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
			free(args->prefix);
			free(args);
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
		free(args->prefix);
		args->prefix = strdup(value);
	}

	args->seq = seq;
	args->is_cfa = (word[0][8] == '_') ? 1 : 0;
	args->file = file;
	args->fit = gfit;

	apply_cosme_to_sequence(args);

	return CMD_OK;
}

int process_fmedian(int nb) {
	gboolean mask_aware = FALSE;
	const char *num_args[2] = { NULL, NULL };
	int num_index = 0;
	gchar *end1, *end2;

	/* Scan arguments (order-independent for -mask) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (num_index < 2) {
			num_args[num_index++] = word[i];
		} else {
			siril_log_message(_("Invalid argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (num_index != 2) {
		siril_log_message(_("Median filter requires 2 arguments: ksize amount\n"));
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize parameters */
	struct median_filter_data *params = calloc(1, sizeof(struct median_filter_data));
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	params->ksize = g_ascii_strtoull(num_args[0], &end1, 10);
	if (end1 == num_args[0]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[0]);
		free(params);
		return CMD_ARG_ERROR;
	}

	params->amount = g_ascii_strtod(num_args[1], &end2);
	if (end2 == num_args[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[1]);
		free(params);
		return CMD_ARG_ERROR;
	}

	params->iterations = 1;
	if (op_descriptor_refuses(&op_desc_median, params)) {
		free(params);
		return CMD_ARG_ERROR;
	}
	params->fit = gfit;

	/* Allocate worker args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free(params);
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_median;
	args->mem_ratio = 1.0f;  // override: differs from descriptor default
	args->idle_function = NULL;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->verbose = FALSE;
	args->user = params;
	args->mask_aware = mask_aware;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	image_cfa_warning_check();

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

/* The name of this command should be COG in english but this choice
 * was done to be consistent with IRIS
 */
struct cdg_data {
	void (*destructor)(void *);
	float x_avg;
	float y_avg;
	gboolean success;
};

static int cdg_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct cdg_data *data = (struct cdg_data *)args->user;
	data->success = !FindCentre(fit, &data->x_avg, &data->y_avg);
	if (data->success) {
		siril_log_message(_("Center of gravity coordinates are (%.3lf, %.3lf)\n"),
						  data->x_avg, data->y_avg);
	}
	return 0;
}

static gchar *cdg_log_hook(gpointer p, log_hook_detail detail) {
	struct cdg_data *args = (struct cdg_data*) p;
	if (detail == DETAILED && args->success) {
		return g_strdup_printf(_("Center of gravity: (%.3f, %.3f)"),
							   args->x_avg, args->y_avg);
	}
	return g_strdup(_("Center of gravity computation"));
}

int process_cdg(int nb) {
	// Allocate and initialize user data
	struct cdg_data *data = calloc(1, sizeof(struct cdg_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->success = FALSE;

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_cdg;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = FALSE;  // This doesn't modify gfit
	args->skip_generic_undo = TRUE;  // measurement-only: no undo state
	args->command = TRUE;
	args->user = data;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* clear_log_buffer moved to gui/gui_iface_impl.c (clear_log_buffer_idle) */

int process_clear(int nb) {
	gui_iface.clear_log_buffer();
	return CMD_OK;
}

int process_clearstar(int nb){
	gui_iface.execute_idle_sync(clear_stars_list_as_idle, GINT_TO_POINTER(TRUE));
	gfit_modified_update_gui();
	gui_iface.redraw_image_async(REDRAW_OVERLAY);
	gui_iface.redraw_previews();
	return CMD_OK;
}

int process_close(int nb) {
	close_sequence(FALSE);
	close_single_image();
	return CMD_OK;
}

struct fill_data {
	void (*destructor)(void *);
	int level;
	rectangle area;
};

static int fill_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct fill_data *data = (struct fill_data *)args->user;
	rectangle area = data->area;
	return fill(fit, data->level, &area);
}

static gchar *fill_log_hook(gpointer p, log_hook_detail detail) {
	struct fill_data *args = (struct fill_data*) p;
	return g_strdup_printf(_("Fill region with level %d"), args->level);
}

/* NDE serializers for arith.fill.  The hook reads level and the area
 * rectangle. */
static gchar *fill_serialize(gconstpointer user) {
	const struct fill_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "level", d->level);
	nde_kv_add_int(kv, "x", d->area.x);
	nde_kv_add_int(kv, "y", d->area.y);
	nde_kv_add_int(kv, "w", d->area.w);
	nde_kv_add_int(kv, "h", d->area.h);
	return nde_kv_end(kv);
}

static gpointer fill_deserialize(const gchar *blob, int version) {
	if (version > op_desc_fill.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 level, x, y, w, h;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "level", &level) &&
	                   nde_kv_get_int(kv, "x", &x) &&
	                   nde_kv_get_int(kv, "y", &y) &&
	                   nde_kv_get_int(kv, "w", &w) &&
	                   nde_kv_get_int(kv, "h", &h));
	struct fill_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->level = (int)level;
		d->area.x = (int)x; d->area.y = (int)y;
		d->area.w = (int)w; d->area.h = (int)h;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *fill_check(gconstpointer user) {
	const struct fill_data *d = user;
	if (d->level < 0 || d->level > USHRT_MAX)
		return g_strdup(_("The fill value must be in the range [0, 65535]."));
	return NULL;
}

int process_fill(int nb) {
	gboolean mask_aware, typed;
	rectangle area;
	int level;
	if (!read_fill_arguments(nb, TRUE, &level, &area, &typed, &mask_aware))
		return CMD_ARG_ERROR;

	/* a typed area wins over the selection; without both it is the whole image */
	if (!typed) {
		if (flis_selection_on_active_layer(&area) == SELECTION_OFF_LAYER)
			return CMD_SELECTION_ERROR;
		flis_warn_hidden_part();
	}

	/* Allocate and initialize user data */
	struct fill_data *data = calloc(1, sizeof(struct fill_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->level = level;
	data->area = area;

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_fill;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

struct offset_data {
	void (*destructor)(void *);
	float level;
};

static int offset_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct offset_data *data = (struct offset_data *)args->user;
	off(fit, data->level);
	return 0;
}

static gchar *offset_log_hook(gpointer p, log_hook_detail detail) {
	struct offset_data *args = (struct offset_data*) p;
	return g_strdup_printf(_("Offset: %.0f"), args->level);
}

/* NDE serializers for arith.offset.  The hook reads level (a float). */
static gchar *offset_serialize(gconstpointer user) {
	const struct offset_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "level", d->level);
	return nde_kv_end(kv);
}

static gpointer offset_deserialize(const gchar *blob, int version) {
	if (version > op_desc_offset.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	float level;
	NDE_KV_REQUIRE(kv, nde_kv_get_float(kv, "level", &level));
	struct offset_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destructor = free;
		d->level = level;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *offset_check(gconstpointer user) {
	const struct offset_data *d = user;
	if (!isfinite(d->level))
		return g_strdup(_("Invalid offset level argument."));
	return NULL;
}

int process_offset(int nb) {
	if (nb < 2) {
		siril_log_message(_("Missing offset level argument.\n"));
		return CMD_ARG_ERROR;
	}

	gboolean mask_aware = FALSE;
	char *level_arg = NULL;

	/* Scan arguments (order-independent) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!level_arg) {
			level_arg = word[i];
		} else {
			siril_log_message(_("Unknown argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (!level_arg) {
		siril_log_message(_("Offset level argument not specified.\n"));
		return CMD_ARG_ERROR;
	}

	/* Parse level */
	gchar *end;
	int level = g_ascii_strtoull(level_arg, &end, 10);
	if (end == level_arg) {
		siril_log_message(_("Invalid offset level argument.\n"));
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize user data */
	struct offset_data *data = calloc(1, sizeof(struct offset_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	data->level = (float)level;
	if (op_descriptor_refuses(&op_desc_offset, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	/* Allocate and initialize generic_img_args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_offset;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->mask_aware = mask_aware;
	args->max_threads = 1;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

/* Command interpreter function for SCNR using generic_image_worker */
int process_scnr(int nb) {
	gboolean mask_aware = FALSE;
	gboolean preserve = TRUE;

	const char *num_args[2] = { NULL, NULL };
	int num_index = 0;

	/* Scan arguments (order-independent flags) */
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-mask")) {
			mask_aware = TRUE;
		} else if (!strcmp(word[i], "-nopreserve")) {
			preserve = FALSE;
		} else if (num_index < 2) {
			num_args[num_index++] = word[i];
		} else {
			siril_log_message(_("Invalid argument %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	scnr_type type = SCNR_AVERAGE_NEUTRAL;
	double amount = 0.0;

	/* Parse type (optional) */
	if (num_index >= 1) {
		gchar *end;
		type = g_ascii_strtoull(num_args[0], &end, 10);
		if (end == num_args[0] || type > 3) {
			siril_log_message(
				_("Type can either be 0 (average neutral), "
				  "1 (maximum neutral), 2 (maximum mask) or 3 (additive mask)\n"));
			return CMD_ARG_ERROR;
		}
	}

	/* Parse amount (required only for mask types) */
	if (type == SCNR_MAXIMUM_MASK || type == SCNR_ADDITIVE_MASK) {
		if (num_index < 2) {
			siril_log_message(_("Amount argument is required for mask modes\n"));
			return CMD_ARG_ERROR;
		}

		gchar *end;
		amount = g_ascii_strtod(num_args[1], &end);
		if (end == num_args[1]) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), num_args[1]);
			return CMD_ARG_ERROR;
		}
	} else if (num_index > 1) {
		/* Too many numeric arguments */
		siril_log_message(_("Too many arguments\n"));
		return CMD_ARG_ERROR;
	}

	/* Allocate parameters */
	struct scnr_data *params = new_scnr_data();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_GENERIC_ERROR;
	}

	params->type = type;
	params->amount = amount;
	params->preserve = preserve;
	if (op_descriptor_refuses(&op_desc_scnr, params)) {
		free_scnr_data(params);
		return CMD_ARG_ERROR;
	}
	params->verbose = TRUE;
	params->applying = TRUE;

	/* Allocate worker args */
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_scnr_data(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_scnr;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;
	args->mask_aware = mask_aware;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_fft(int nb){
	struct fft_data *fft_args = calloc(1, sizeof(struct fft_data));
	fft_args->destroy_fn = free_fft_data;
	fft_args->fit = gfit;
	fft_args->type = g_strdup(word[0]);
	fft_args->modulus = g_strdup(word[1]);
	fft_args->phase = g_strdup(word[2]);
	fft_args->type_order = 0;
	image_cfa_warning_check();

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_fft;
	args->verbose = TRUE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	args->user = fft_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_fixbanding(int nb) {
	gchar *end1, *end2;
	double amount = g_ascii_strtod(word[1], &end1);
	if (end1 == word[1]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	double sigma = g_ascii_strtod(word[2], &end2);
	if (end2 == word[2]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
		return CMD_ARG_ERROR;
	}

	gboolean vertical = FALSE;
	if (nb > 3) {
		int arg_index = 3;
		while (arg_index < nb && word[arg_index]) {
			char *arg = word[arg_index];
			if (!g_strcmp0(arg, "-vert") || !g_strcmp0(arg, "-vertical")) {
				vertical = TRUE;
			} else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
			arg_index++;
		}
	}

	image_cfa_warning_check();

	// Allocate parameters using the allocator
	struct banding_data *params = new_banding_data();
	if (!params) {
		PRINT_ALLOC_ERR;
		return CMD_GENERIC_ERROR;
	}

	params->protect_highlights = sigma > 0;
	params->amount = amount;
	params->sigma = sigma;
	params->vertical = vertical;
	if (op_descriptor_refuses(&op_desc_banding, params)) {
		free(params);
		return CMD_ARG_ERROR;
	}
	params->seqEntry = NULL;
	params->seq = NULL;
	params->fit = NULL;

	// Allocate worker args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		free_banding_data(params);
		return CMD_GENERIC_ERROR;
	}

	args->fit = gfit;
	args->op = &op_desc_banding;
	args->idle_function = NULL; // Use default idle function for command-line
	args->command_updates_gfit = TRUE;
	args->command = TRUE; // calling as command, not from GUI
	args->verbose = TRUE;
	args->user = params;
	args->max_threads = com.max_thread;
	args->for_preview = FALSE;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_banding_data(params);
		free(args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_seq_fixbanding(int nb) {
	struct banding_data *args = calloc(1, sizeof(struct banding_data));
	gchar *end1 = NULL, *end2 = NULL;
	args->seq = NULL;

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		free (args);
		return CMD_SEQUENCE_NOT_FOUND;
	}
	args->seq = seq;
	args->amount = g_ascii_strtod(word[2], &end1);
	if (end1 == word[2] || args->amount <= 0 || args->amount > 4) {
		siril_log_message(_("Amount value must be in the ]0, 4] range.\n"));
		if (!check_seq_is_comseq(args->seq))
			free_sequence(args->seq, TRUE);
		free(args);
		return CMD_ARG_ERROR;
	}
	args->sigma = g_ascii_strtod(word[3], &end2);
	if (end2 == word[3] || args->sigma < 0 || args->sigma > 5) {
		siril_log_message(_("1/sigma value must be in the [0, 5] range.\n"));
		if (!check_seq_is_comseq(args->seq))
			free_sequence(args->seq, TRUE);
		free(args);
		return CMD_ARG_ERROR;
	}
	// settings default optional values
	args->vertical = FALSE;
	args->fit = NULL;
	args->protect_highlights = args->sigma > 0;

	if (nb > 4) {
		int arg_index = 4;
		while (arg_index < nb && word[arg_index]) {
			char *arg = word[arg_index];
			if (g_str_has_prefix(arg, "-prefix=")) {
				char *value = arg + 8;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), arg);
					if (!check_seq_is_comseq(args->seq))
						free_sequence(args->seq, TRUE);
					free((char*) args->seqEntry);
					free(args);
					return CMD_ARG_ERROR;
				}
				args->seqEntry = strdup(value);
			} else if (!g_strcmp0(arg, "-vert") || !g_strcmp0(arg, "-vertical")) {
				args->vertical = TRUE;
			} else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
				free((char*) args->seqEntry);
				printf("seqEntry freed");
				if (!check_seq_is_comseq(args->seq))
					free_sequence(args->seq, TRUE);
				free(args);
				return CMD_ARG_ERROR;
			}
			arg_index++;
		}
	}
	if (!args->seqEntry)
		args->seqEntry = strdup("unband_");
	sequence_cfa_warning_check(seq);
	apply_banding_to_sequence(args);
	return CMD_OK;
}

int process_subsky(int nb) {
	sequence *seq = NULL;
	int degree = 0, samples = 20;
	double tolerance = 1.0, smooth = 0.5;
	gboolean dithering;
	background_interpolation interp;
	char *prefix = NULL;
	gboolean use_existing = FALSE;
	gboolean randomize = FALSE;
	gboolean grad_descent = FALSE;

	double border_value = 0.0;
	gboolean border_is_percent = FALSE;
	int arg_index = 1;
	gboolean is_sequence = (word[0][2] == 'q');

	if (is_sequence) {
		arg_index = 2;
		dithering = TRUE;
		seq = load_sequence(word[1], NULL);
		if (!seq) {
			return CMD_SEQUENCE_NOT_FOUND;
		}
		if (check_seq_is_comseq(seq)) {
			free_sequence(seq, TRUE);
			seq = &com.seq;
		}
	} else {
		if (!single_image_is_loaded()) return CMD_IMAGE_NOT_FOUND;
		dithering = FALSE;
	}

	/* Automatic (sample-free) model: SUBSKY [-auto] places no samples and fits
	 * the background on every pixel surviving an iterative robust rejection. It
	 * shares only the correction mode with the sample-based method. */
	if (word[arg_index] && !g_strcmp0(word[arg_index], "-auto")) {
		struct autograd_data ag = {
			.scale = 5.0, .smoothness = 1.0, .protect = TRUE,
			.protect_threshold = 0.05, .protect_amount = 0.5,
			.simplified = FALSE, .degree = 1, .downsample = 4,
		};
		background_correction mode = BACKGROUND_CORRECTION_SUBTRACT;
		arg_index++;
		while (arg_index < nb && word[arg_index]) {
			char *arg = word[arg_index];
			char *next, *value;
			if (is_sequence && g_str_has_prefix(arg, "-prefix=")) {
				value = arg + 8;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), arg);
					return CMD_ARG_ERROR;
				}
				free(prefix);
				prefix = strdup(value);
			} else if (g_str_has_prefix(arg, "-scale=")) {
				value = arg + 7;
				ag.scale = g_ascii_strtod(value, &next);
				if (next == value || ag.scale < 1.0 || ag.scale > 10.0) {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (g_str_has_prefix(arg, "-smoothness=")) {
				value = arg + 12;
				ag.smoothness = g_ascii_strtod(value, &next);
				if (next == value || ag.smoothness < 0.0) {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (!g_strcmp0(arg, "-noprotect")) {
				ag.protect = FALSE;
			} else if (g_str_has_prefix(arg, "-protect_threshold=")) {
				value = arg + 19;
				ag.protect_threshold = g_ascii_strtod(value, &next);
				if (next == value || ag.protect_threshold < 0.0 || ag.protect_threshold > 1.0) {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (g_str_has_prefix(arg, "-protect_amount=")) {
				value = arg + 16;
				ag.protect_amount = g_ascii_strtod(value, &next);
				if (next == value || ag.protect_amount < 0.0 || ag.protect_amount > 1.0) {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (!g_strcmp0(arg, "-simplified")) {
				ag.simplified = TRUE;
			} else if (g_str_has_prefix(arg, "-degree=")) {
				value = arg + 8;
				ag.degree = g_ascii_strtoull(value, &next, 10);
				if (next == value || ag.degree < 1 || ag.degree > 6) {
					siril_log_error(_("Polynomial degree must be within the [1, 6] range.\n"));
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (g_str_has_prefix(arg, "-downsample=")) {
				value = arg + 12;
				ag.downsample = g_ascii_strtoull(value, &next, 10);
				if (next == value || (ag.downsample != 1 && ag.downsample != 2 &&
						ag.downsample != 4 && ag.downsample != 8)) {
					siril_log_error(_("Downsample must be one of 1, 2, 4, 8.\n"));
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (g_str_has_prefix(arg, "-mode=")) {
				value = arg + 6;
				if (!g_strcmp0(value, "subtract"))
					mode = BACKGROUND_CORRECTION_SUBTRACT;
				else if (!g_strcmp0(value, "divide"))
					mode = BACKGROUND_CORRECTION_DIVIDE;
				else {
					siril_log_error(_("Mode must be 'subtract' or 'divide'.\n"));
					free(prefix);
					return CMD_ARG_ERROR;
				}
			} else if (is_sequence && !g_strcmp0(arg, "-nodither")) {
				dithering = FALSE;
			} else if (!is_sequence && !g_strcmp0(arg, "-dither")) {
				dithering = TRUE;
			} else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
			arg_index++;
		}

		struct background_data *bkg_args = calloc(1, sizeof(struct background_data));
		bkg_args->destroy_fn = free_background_data;
		bkg_args->method = BACKGROUND_METHOD_AUTO;
		bkg_args->correction = mode;
		bkg_args->autograd = ag;
		bkg_args->threads = com.max_thread;
		bkg_args->dither = dithering;
		bkg_args->from_ui = FALSE;

		if (is_sequence) {
			bkg_args->seq = seq;
			bkg_args->seqEntry = prefix ? prefix : strdup("bkg_");
			apply_background_extraction_to_sequence(bkg_args);
		} else {
			bkg_args->seq = NULL;
			bkg_args->seqEntry = NULL;
			bkg_args->fit = gfit;
			struct generic_img_args *iargs = calloc(1, sizeof(struct generic_img_args));
			iargs->fit = gfit;
			iargs->op = &op_desc_remove_gradient;
			iargs->description = _("Automatic gradient removal");
			iargs->verbose = TRUE;
			iargs->command = TRUE;
			iargs->command_updates_gfit = TRUE;
			iargs->user = bkg_args;
			if (!start_in_new_thread(generic_image_worker, iargs)) {
				free_generic_img_args(iargs);
				return CMD_GENERIC_ERROR;
			}
		}
		return CMD_OK;
	}

	if (!strcmp(word[arg_index], "-rbf"))
		interp = BACKGROUND_INTER_RBF;
	else {
		gchar *end;
		interp = BACKGROUND_INTER_POLY;
		degree = g_ascii_strtoull(word[arg_index], &end, 10);
		if (end == word[arg_index] || degree < 1 || degree > 4) {
			siril_log_message(_("Polynomial degree order must be within the [1, 4] range.\n"));
			return CMD_ARG_ERROR;
		}
	}

	arg_index++;
	while (arg_index < nb && word[arg_index]) {
		char *arg = word[arg_index];
		if (is_sequence && g_str_has_prefix(arg, "-prefix=")) {
			if (prefix) {
				siril_log_message(_("There can be only one prefix argument"));
				free(prefix);
				return CMD_ARG_ERROR;
			}
			char *value = arg + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), arg);
				return CMD_ARG_ERROR;
			}
			prefix = strdup(value);
		}
		else if (g_str_has_prefix(arg, "-samples=")) {
			gchar *end;
			char *value = arg + 9;
			samples = g_ascii_strtoull(value, &end, 10);
			if (end == value || samples <= 1) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-tolerance=")) {
			char *next, *value = arg + 11;
			tolerance = g_ascii_strtod(value, &next);
			if (next == value || tolerance < 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(arg, "-smooth=")) {
			char *next, *value = arg + 8;
			smooth = g_ascii_strtod(value, &next);
			if (next == value || !(smooth >= 0.0 && smooth <= 1.0)) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
			if (interp != BACKGROUND_INTER_RBF)
				siril_log_warning(_("smooth parameter is unused with the polynomial model, ignoring.\n"));
		}
		else if (is_sequence && !g_strcmp0(arg, "-nodither")) {
			dithering = FALSE;
		}
		else if (!is_sequence && !g_strcmp0(arg, "-dither")) {
			dithering = TRUE;
		}
		else if (!is_sequence && !g_strcmp0(arg, "-existing")) {
			use_existing = TRUE;
		}
		else if (!g_strcmp0(arg, "-random")) {
			randomize = TRUE;
		}
		else if (!g_strcmp0(arg, "-gradient")) {
			grad_descent = TRUE;
		}
		else if (g_str_has_prefix(arg, "-border=")) {
			char *next, *value = arg + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
			border_value = g_ascii_strtod(value, &next);
			if (next == value || border_value < 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
			if (*next == '%') {
				border_is_percent = TRUE;
				next++;
			}
			if (*next != '\0') {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), arg);
				free(prefix);
				return CMD_ARG_ERROR;
			}
		}
		else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), arg);
			free(prefix);
			return CMD_ARG_ERROR;
		}
		arg_index++;
	}

	struct background_data *bkg_args = calloc(1, sizeof(struct background_data));
	bkg_args->destroy_fn = free_background_data;
	bkg_args->nb_of_samples = samples;
	bkg_args->tolerance = tolerance;
	bkg_args->correction = BACKGROUND_CORRECTION_SUBTRACT;
	bkg_args->interpolation_method = interp;
	bkg_args->degree = (poly_order) (degree - 1);
	bkg_args->smoothing = smooth;
	bkg_args->threads = com.max_thread;
	bkg_args->dither = dithering;
	bkg_args->from_ui = FALSE;
	bkg_args->randomize = randomize;
	bkg_args->grad_descent = grad_descent;
	bkg_args->border_value = border_value;
	bkg_args->border_is_percent = border_is_percent;
	siril_log_debug("dithering: %s\n", dithering ? "enabled" : "disabled");

	if (is_sequence) {
		bkg_args->seq = seq;
		bkg_args->seqEntry = prefix ? prefix : strdup("bkg_");
		apply_background_extraction_to_sequence(bkg_args);
	} else {
		bkg_args->seq = NULL;
		bkg_args->seqEntry = NULL;
		bkg_args->fit = gfit;

		// Check if the image has a Bayer CFA pattern
		sensor_pattern pattern = get_cfa_pattern_index_from_string(gfit->keywords.bayer_pattern);
		bkg_args->is_cfa = gfit->naxes[2] == 1 && pattern >= BAYER_FILTER_MIN && pattern <= BAYER_FILTER_MAX;

		int retval = 1;
		if (use_existing) {
			if (!com.grad_samples) {
				siril_log_error(_("Error, no existing samples available\n"));
				free_background_data(bkg_args);
				return CMD_GENERIC_ERROR;
			} else {
				retval = 0;
			}
		} else {
			rectangle border_bbox;
			const rectangle *override_bbox = NULL;
			if (border_value > 0.0) {
				int bx, by;
				if (border_is_percent) {
					bx = (int)(gfit->rx * border_value / 100.0 + 0.5);
					by = (int)(gfit->ry * border_value / 100.0 + 0.5);
				} else {
					bx = (int)(border_value + 0.5);
					by = (int)(border_value + 0.5);
				}
				if (bx >= (int)gfit->rx / 2) bx = (int)gfit->rx / 2 - 1;
				if (by >= (int)gfit->ry / 2) by = (int)gfit->ry / 2 - 1;
				border_bbox = (rectangle){ bx, by, (int)gfit->rx - 2 * bx, (int)gfit->ry - 2 * by };
				override_bbox = &border_bbox;
			}
			retval = generate_background_samples(samples, tolerance, randomize, grad_descent, override_bbox);
		}
		if (!retval) {
			struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
			args->fit = gfit;
			args->op = &op_desc_remove_gradient;
			args->verbose = TRUE;
			args->command = TRUE;
			args->command_updates_gfit = TRUE;
			args->user = bkg_args;
			if (!start_in_new_thread(generic_image_worker, args)) {
				free_generic_img_args(args);
				return CMD_GENERIC_ERROR;
			}
		} else {
			siril_log_error(_("Error generating background samples\n"));
			free_background_data(bkg_args);
			return CMD_GENERIC_ERROR;
		}
	}

	return CMD_OK;
}

int process_findcosme(int nb) {
	sequence *seq = NULL;
	int i = 0;

	gboolean is_sequence = (word[0][0] == 's');

	if (is_sequence) {
		seq = load_sequence(word[1], NULL);
		if (!seq) {
			return CMD_SEQUENCE_NOT_FOUND;
		}
		i++;
	}

	struct cosmetic_data *cosme_args = calloc(1, sizeof(struct cosmetic_data));
	cosme_args->destroy_fn = free_cosmetic_data;
	gchar *end1, *end2;

	cosme_args->seq = seq;
	cosme_args->sigma[0] = g_ascii_strtod(word[1 + i], &end1);
	if (end1 == word[1 + i]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1 + i]);
		free(cosme_args);
		return CMD_ARG_ERROR;
	}
	cosme_args->sigma[1] = g_ascii_strtod(word[2 + i], &end2);
	if (end2 == word[2 + i]) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[2 + i]);
		free(cosme_args);
		return CMD_ARG_ERROR;
	}

	cosme_args->is_cfa = (word[0][10] == '_' || word[0][13] == '_');	// find_cosme_cfa or seqfind_cosme_cfa
	cosme_args->amount = 1.0;
	if (op_descriptor_refuses(&op_desc_cosmetic, cosme_args)) {
		free(cosme_args);
		return CMD_ARG_ERROR;
	}
	cosme_args->fit = gfit;

	if (is_sequence) {
		cosme_args->seqEntry = strdup("cc_");
		cosme_args->threading = SINGLE_THREADED;

		int startoptargs = i + 3;
		int nb_command_max = i + 4;
		if (nb > startoptargs) {
			for (int j = startoptargs; j < nb_command_max; j++) {
				if (word[j]) {
					if (g_str_has_prefix(word[j], "-prefix=")) {
						char *current = word[j], *value;
						value = current + 8;
						if (value[0] == '\0') {
							siril_log_error(_("Missing argument to %s, aborting.\n"), current);
							return CMD_ARG_ERROR;
						}
						cosme_args->seqEntry = strdup(value);
					}
				}
			}
		}
		apply_cosmetic_to_sequence(cosme_args);
	} else {
		cosme_args->threading = MULTI_THREADED;
		struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
		args->fit = gfit;
		args->op = &op_desc_cosmetic;
		args->verbose = TRUE;
		args->command = TRUE;
		args->command_updates_gfit = TRUE;
		args->user = cosme_args;
		if (!start_in_new_thread(generic_image_worker, args)) {
			free_generic_img_args(args);
			return CMD_GENERIC_ERROR;
		}
	}

	return CMD_OK;
}

static gboolean select_update_gui(gpointer user_data) {
	gui_iface.update_stack_interface(TRUE);
	gui_iface.update_reg_interface(FALSE);
	gui_iface.adjust_sellabel();
	gui_iface.draw_plot();
	return FALSE;
}

int select_unselect(gboolean select) {
	char *end1, *end2;
	int from = g_ascii_strtoull(word[2], &end1, 10);
	int to = g_ascii_strtoull(word[3], &end2, 10);
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}
	if (end1 == word[2] || from < 1 || from > seq->number) {
		siril_log_message(_("The second argument must be between 1 and the number of images.\n"));
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	if (end2 == word[3] || to < from) {
		siril_log_message(_("The third argument must be larger or equal than the \"from\" argument.\n"));
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}
	if (to > seq->number) {
		siril_log_warning(_("The third argument is larger than the number of images.\n"));
		siril_log_message(_("Re-adjusting to %d.\n"), "salmon", seq->number);
		to = seq->number;
	}
	for (int i = from - 1; i <= to - 1; i++) { // use real index
		if (i >= seq->number) break;
		if (seq->imgparam[i].incl != select) {
			seq->imgparam[i].incl = select;
			if (select)
				seq->selnum++;
			else
				seq->selnum--;
		}
		if (!select && seq->reference_image == i) {
			seq->reference_image = -1;
		}
	}
	writeseqfile(seq);
	if (check_seq_is_comseq(seq)) {
		fix_selnum(&com.seq, FALSE);
		if (!com.headless)
			gui_iface.execute_idle_sync(select_update_gui, NULL);
	}
	siril_log_message(_("Selection update finished, %d images are selected in the sequence\n"), seq->selnum);

	if (!check_seq_is_comseq(seq))
		free_sequence(seq, TRUE);

	return CMD_OK;
}

int process_select(int nb){
	return select_unselect(TRUE);
}

int process_unselect(int nb){
	return select_unselect(FALSE);
}

int process_split(int nb){
	struct extract_channels_data *args = calloc(1, sizeof(struct extract_channels_data));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}

	args->channel[0] = g_strdup_printf("%s%s", word[1], com.pref.ext);
	args->channel[1] = g_strdup_printf("%s%s", word[2], com.pref.ext);
	args->channel[2] = g_strdup_printf("%s%s", word[3], com.pref.ext);

	args->fit = calloc(1, sizeof(fits));
	if (copyfits(gfit, args->fit, CP_ALLOC | CP_COPYA | CP_FORMAT | CP_WCS | CP_UNKNOWNKEYS | CP_DATES, -1)) {
		siril_log_error(_("Could not copy the input image, aborting.\n"));
		clearfits(args->fit);
		free(args->fit);
		free(args->channel[0]);
		free(args->channel[1]);
		free(args->channel[2]);
		free(args);
		return CMD_ALLOC_ERROR;
	}

	if (nb > 4) {
		if (!g_ascii_strcasecmp(word[4], "-hsl")) {
			args->type = EXTRACT_HSL;
			args->str_type = _("HSL");
		} else if (!g_ascii_strcasecmp(word[4], "-hsv")) {
			args->type = EXTRACT_HSV;
			args->str_type = _("HSV");
		} else if (!g_ascii_strcasecmp(word[4], "-lab")) {
			args->type = EXTRACT_CIELAB;
			args->str_type = _("CieLAB");
		} else {
			args->type = EXTRACT_RGB;
			args->str_type = _("RGB");
		}
	} else {
		args->type = EXTRACT_RGB;
		args->str_type = _("RGB");
	}

	args->fit->keywords.bayer_pattern[0] = '\0'; // Mark this as no longer having a Bayer pattern

	args->profile = copyICCProfile(current_icc_profile());
	if (!start_in_new_thread(extract_channels, args)) {
		if (args->profile)
			cmsCloseProfile(args->profile);
		clearfits(args->fit);
		free(args->fit);
		free(args->channel[0]);
		free(args->channel[1]);
		free(args->channel[2]);
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_split_cfa(int nb) {
	gchar *filename = NULL;
	if (sequence_is_loaded() && !single_image_is_loaded()) {
		filename = g_path_get_basename(com.seq.seqname);
	} else if (com.uniq && com.uniq->filename) {
		char *tmp = remove_ext_from_filename(com.uniq->filename);
		filename = g_path_get_basename(tmp);
		free(tmp);
	}

	struct cfa_extract_args *cfa_args = calloc(1, sizeof(struct cfa_extract_args));
	cfa_args->destroy_fn = free_cfa_extract_args;
	cfa_args->operation = 0;
	cfa_args->channel[0] = g_strdup_printf("CFA0_%s%s", filename, com.pref.ext);
	cfa_args->channel[1] = g_strdup_printf("CFA1_%s%s", filename, com.pref.ext);
	cfa_args->channel[2] = g_strdup_printf("CFA2_%s%s", filename, com.pref.ext);
	cfa_args->channel[3] = g_strdup_printf("CFA3_%s%s", filename, com.pref.ext);
	g_free(filename);

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_cfa_split;
	args->verbose = TRUE;
	args->command = TRUE;
	args->skip_generic_undo = TRUE;
	args->user = cfa_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_extractGreen(int nb) {
	sensor_pattern pattern = get_validated_cfa_pattern(gfit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_error(_("This image does not have a Bayer CFA pattern, cannot extract green channel.\n"));
		return CMD_INVALID_IMAGE;
	}

	gchar *filename = NULL;
	if (sequence_is_loaded() && !single_image_is_loaded()) {
		filename = g_path_get_basename(com.seq.seqname);
	} else if (com.uniq && com.uniq->filename) {
		char *tmp = remove_ext_from_filename(com.uniq->filename);
		filename = g_path_get_basename(tmp);
		free(tmp);
	}

	struct cfa_extract_args *cfa_args = calloc(1, sizeof(struct cfa_extract_args));
	cfa_args->destroy_fn = free_cfa_extract_args;
	cfa_args->operation = 3;
	cfa_args->channel[0] = g_strdup_printf("Green_%s%s", filename, com.pref.ext);
	cfa_args->pattern = pattern;
	g_free(filename);

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_cfa_extract_green;
	args->verbose = TRUE;
	args->command = TRUE;
	args->skip_generic_undo = TRUE;
	args->user = cfa_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_extractHa(int nb) {
	extraction_scaling scaling = SCALING_NONE;
	if (word[1] && g_str_has_prefix(word[1], "-upscale")) {
		scaling = SCALING_HA_UP;
		siril_log_message(_("Upscaling x2\n"));
	}

	sensor_pattern pattern = get_validated_cfa_pattern(gfit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_error(_("This image does not have a Bayer CFA pattern, cannot extract Ha.\n"));
		return CMD_INVALID_IMAGE;
	}

	gchar *filename = NULL;
	if (sequence_is_loaded() && !single_image_is_loaded()) {
		filename = g_path_get_basename(com.seq.seqname);
	} else if (com.uniq && com.uniq->filename) {
		char *tmp = remove_ext_from_filename(com.uniq->filename);
		filename = g_path_get_basename(tmp);
		free(tmp);
	}

	struct cfa_extract_args *cfa_args = calloc(1, sizeof(struct cfa_extract_args));
	cfa_args->destroy_fn = free_cfa_extract_args;
	cfa_args->operation = 1;
	cfa_args->channel[0] = g_strdup_printf("Ha_%s%s", filename, com.pref.ext);
	cfa_args->pattern = pattern;
	cfa_args->scaling = scaling;
	g_free(filename);

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_cfa_extract_ha;
	args->verbose = TRUE;
	args->command = TRUE;
	args->skip_generic_undo = TRUE;
	args->user = cfa_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_extractHaOIII(int nb) {
	extraction_scaling scaling = SCALING_NONE;
	if (word[1]) {
		if (g_str_has_prefix(word[1], "-resample=")) {
			char *current = word[1], *value;
			value = current + 10;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[1]);
				return CMD_ARG_ERROR;
			} else if (!strcasecmp(value, "ha")) {
				scaling = SCALING_HA_UP;
			} else if (!strcasecmp(value, "oiii")) {
				scaling = SCALING_OIII_DOWN;
			}
		}
	}

	sensor_pattern pattern = get_validated_cfa_pattern(gfit, FALSE, FALSE);
	if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
		siril_log_error(_("This image does not have a Bayer CFA pattern, cannot extract Ha/OIII channels.\n"));
		return CMD_INVALID_IMAGE;
	}

	gchar *filename = NULL;
	if (sequence_is_loaded() && !single_image_is_loaded()) {
		filename = g_path_get_basename(com.seq.seqname);
	} else if (com.uniq && com.uniq->filename) {
		char *tmp = remove_ext_from_filename(com.uniq->filename);
		filename = g_path_get_basename(tmp);
		free(tmp);
	}

	struct cfa_extract_args *cfa_args = calloc(1, sizeof(struct cfa_extract_args));
	cfa_args->destroy_fn = free_cfa_extract_args;
	cfa_args->operation = 2;
	cfa_args->channel[0] = g_strdup_printf("Ha_%s%s", filename, com.pref.ext);
	cfa_args->channel[1] = g_strdup_printf("OIII_%s%s", filename, com.pref.ext);
	cfa_args->pattern = pattern;
	cfa_args->scaling = scaling;
	g_free(filename);

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_cfa_extract_haoiii;
	args->verbose = TRUE;
	args->command = TRUE;
	args->skip_generic_undo = TRUE;
	args->user = cfa_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_seq_mtf(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	struct mtf_data *args = calloc(1, sizeof(struct mtf_data));

	args->seq = seq;
	args->fit = gfit;
	args->seqEntry = strdup("mtf_");
	gchar *end1, *end2, *end3;
	args->params.shadows = g_ascii_strtod(word[2], &end1);
	args->params.midtones = g_ascii_strtod(word[3], &end2);
	args->params.highlights = g_ascii_strtod(word[4], &end3);
	args->params.do_red = TRUE;
	args->params.do_green = TRUE;
	args->params.do_blue = TRUE;
	if (end1 == word[2] || end2 == word[3] || end3 == word[4] ||
			args->params.shadows < 0.0 || args->params.midtones <= 0.0 || args->params.highlights <= 0.0 ||
			args->params.shadows >= 1.0 || args->params.midtones >= 1.0 || args->params.highlights > 1.0) {
		siril_log_error(_("Invalid argument to %s, aborting.\n"), word[0]);
		free(args->seqEntry);
		free(args);
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	int startoptargs = 5;
	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (!strcmp(word[i], "R")) {
					args->params.do_green = FALSE;
					args->params.do_blue = FALSE;
				}
				if (!strcmp(word[i], "G")) {
					args->params.do_red = FALSE;
					args->params.do_blue = FALSE;
				}
				if (!strcmp(word[i], "B")) {
					args->params.do_green = FALSE;
					args->params.do_red = FALSE;
				}
				if (!strcmp(word[i], "RG")) {
					args->params.do_blue = FALSE;
				}
				if (!strcmp(word[i], "RB")) {
					args->params.do_green = FALSE;
				}
				if (!strcmp(word[i], "GB")) {
					args->params.do_red = FALSE;
				}
				if (g_str_has_prefix(word[i], "-prefix=")) {
					char *current = word[i], *value;
					value = current + 8;
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), current);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						return CMD_ARG_ERROR;
					}
					args->seqEntry = strdup(value);
				}
			}
		}
	}
	sequence_cfa_warning_check(seq);
	apply_mtf_to_sequence(args);

	return CMD_OK;
}

int process_seq_split_cfa(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	if (seq->nb_layers > 1) {
		return CMD_FOR_CFA_IMAGE;
	}

	struct multi_output_data *args = calloc(1, sizeof(struct multi_output_data));

	args->seq = seq;
	args->seqEntry = strdup("CFA"); // propose to default to "CFA" for consistency of output names with single image split_cfa
	args->n = 4;
	args->prefixes = calloc(5, sizeof(const char*));

	int startoptargs = 2;
	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (g_str_has_prefix(word[i], "-prefix=")) {
					char *current = word[i], *value;
					value = current + 8;
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						free(args->seqEntry);
						free(args->prefixes);
						free(args);
						return CMD_ARG_ERROR;
					}
					free(args->seqEntry);
					args->seqEntry = strdup(value);
				}
			}
			else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
				if (!check_seq_is_comseq(seq))
					free_sequence(seq, TRUE);
				free(args->seqEntry);
				free(args->prefixes);
				free(args);
				return CMD_ARG_ERROR;
			}
		}
	}
	if (args->seqEntry && args->seqEntry[0] == '\0') {
		free(args->seqEntry);
		args->seqEntry = strdup("CFA");
	}
	for (int i = 0 ; i < 4 ; i++) {
		args->prefixes[i] = g_strdup_printf("%s%d_", args->seqEntry, i);
	}

	apply_split_cfa_to_sequence(args);

	return CMD_OK;
}

int process_seq_merge_cfa(int nb) {
	sequence *seq0 = load_sequence(word[1], NULL);
	if (!seq0)
		return CMD_SEQUENCE_NOT_FOUND;
	if (seq0->nb_layers > 1) {
		if (!check_seq_is_comseq(seq0))
			free_sequence(seq0, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	sequence *seq1 = load_sequence(word[2], NULL);
	if (!seq1)
		return CMD_SEQUENCE_NOT_FOUND;
	if (seq1->nb_layers > 1) {
		if (!check_seq_is_comseq(seq0)) {
			free_sequence(seq0, TRUE);
		}
		free_sequence(seq1, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	sequence *seq2 = load_sequence(word[3], NULL);
	if (!seq2)
		return CMD_SEQUENCE_NOT_FOUND;
	if (seq2->nb_layers > 1) {
		if (!check_seq_is_comseq(seq0)) {
			free_sequence(seq0, TRUE);
		}
		free_sequence(seq1, TRUE);
		free_sequence(seq2, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	sequence *seq3 = load_sequence(word[4], NULL);
	if (!seq3)
		return CMD_SEQUENCE_NOT_FOUND;

	if (seq3->nb_layers > 1) {
		if (!check_seq_is_comseq(seq0)) {
			free_sequence(seq0, TRUE);
		}
		free_sequence(seq1, TRUE);
		free_sequence(seq2, TRUE);
		free_sequence(seq3, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}
	if (seq3->nb_layers > 1) {
		if (!check_seq_is_comseq(seq3))
			free_sequence(seq3, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	if ((seq0->rx != seq1->rx || seq0->rx != seq2->rx || seq0->rx != seq3->rx) ||
	(seq0->ry != seq1->ry || seq0->ry != seq2->ry || seq0->ry != seq3->ry) ||
	(seq0->nb_layers != seq1->nb_layers || seq0->nb_layers != seq2->nb_layers || seq0->nb_layers != seq3->nb_layers) ||
	(seq0->bitpix != seq1->bitpix || seq0->bitpix != seq2->bitpix || seq0->bitpix != seq3->bitpix) ||
	(seq0->number != seq1->number || seq0->number != seq2->number || seq0->number != seq3->number)) {
		siril_log_error(_("Error: sequences don't match (dimensions, bitdepth, number of images must all be the same)\n"));
		if (!check_seq_is_comseq(seq0))
			free_sequence(seq0, TRUE);
		free_sequence(seq0, TRUE);
		free_sequence(seq1, TRUE);
		free_sequence(seq2, TRUE);
		return CMD_GENERIC_ERROR;
	}

	struct merge_cfa_data *args = calloc(1, sizeof(struct merge_cfa_data));
	if(!args) {
		if (!check_seq_is_comseq(seq0))
			free_sequence(seq0, TRUE);
		free_sequence(seq0, TRUE);
		free_sequence(seq1, TRUE);
		free_sequence(seq2, TRUE);
		return CMD_ALLOC_ERROR;
	}
	args->seq0 = seq0;
	args->seq1 = seq1;
	args->seq2 = seq2;
	args->seq3 = seq3;

	if (!strcmp(word[5], "RGGB")) {
		args->pattern = BAYER_FILTER_RGGB;
	} else if (!strcmp(word[5], "BGGR")) {
		args->pattern = BAYER_FILTER_BGGR;
	} else if (!strcmp(word[5], "GBRG")) {
		args->pattern = BAYER_FILTER_GBRG;
	} else if (!strcmp(word[5], "GRBG")) {
		args->pattern = BAYER_FILTER_GRBG;
	} else {
		siril_log_error(_("Invalid Bayer matrix specified!\n"));
		if (!check_seq_is_comseq(seq0))
			free_sequence(seq0, TRUE);
		free_sequence(seq1, TRUE);
		free_sequence(seq2, TRUE);
		free_sequence(seq3, TRUE);
		free(args);
		return CMD_ARG_ERROR;
	}
	siril_log_message(_("Reconstructing %s Bayer matrix.\n"), word[2]);
	args->seqEntryOut = strdup("mCFA_");

	int startoptargs = 6;
	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (g_str_has_prefix(word[i], "-prefixout=") || g_str_has_prefix(word[i], "-outprefix=")) {
					char *current = word[i], *value;
					value = current + strlen("-prefixout="); // same length
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
						if (!check_seq_is_comseq(seq0))
							free_sequence(seq0, TRUE);
						free_sequence(seq1, TRUE);
						free_sequence(seq2, TRUE);
						free_sequence(seq3, TRUE);
						free(args->seqEntryOut);
						free(args);
						return CMD_ARG_ERROR;
					}
					if (args->seqEntryOut)
						free(args->seqEntryOut);
					args->seqEntryOut = strdup(value);
				}
			}
			else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
				if (!check_seq_is_comseq(seq0))
					free_sequence(seq0, TRUE);
				free_sequence(seq1, TRUE);
				free_sequence(seq2, TRUE);
				free_sequence(seq3, TRUE);
				free(args->seqEntryOut);
				free(args);
				return CMD_ARG_ERROR;
			}
		}
	}

	apply_mergecfa_to_sequence(args);

	return CMD_OK;
}

int process_seq_extractHa(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	if (seq->nb_layers > 1) {
		free_sequence(seq, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	struct simple_extract_data *args = calloc(1, sizeof(struct simple_extract_data));

	args->seq = seq;
	args->seqEntry = strdup("Ha_");

	int startoptargs = 2;
	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (g_str_has_prefix(word[i], "-prefix=")) {
					char *current = word[i], *value;
					value = current + 8;
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
						free(args->seqEntry);
						free(args);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						return CMD_ARG_ERROR;
					}
					free(args->seqEntry);
					args->seqEntry = strdup(value);
				}
				else if (g_str_has_prefix(word[i], "-upscale")) {
					args->scaling = SCALING_HA_UP;
				}
				else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
					free(args->seqEntry);
					free(args);
					return CMD_ARG_ERROR;
				}
			}
		}
	}

	apply_extractHa_to_sequence(args);

	return CMD_OK;
}

int process_seq_extractGreen(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	if (seq->nb_layers > 1) {
		free_sequence(seq, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	struct simple_extract_data *args = calloc(1, sizeof(struct simple_extract_data));

	args->seq = seq;
	args->seqEntry = strdup("Green_");

	int startoptargs = 2;
	if (nb > startoptargs) {
		for (int i = startoptargs; i < nb; i++) {
			if (word[i]) {
				if (g_str_has_prefix(word[i], "-prefix=")) {
					char *current = word[i], *value;
					value = current + 8;
					if (value[0] == '\0') {
						siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
						free(args->seqEntry);
						free(args);
						if (!check_seq_is_comseq(seq))
							free_sequence(seq, TRUE);
						return CMD_ARG_ERROR;
					}
					if (args->seqEntry) {
						free(args->seqEntry);
						args->seqEntry = strdup(value);
					}
				}
				else {
					siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
					if (!check_seq_is_comseq(seq))
						free_sequence(seq, TRUE);
					free(args->seqEntry);
					free(args);
					return CMD_ARG_ERROR;
				}
			}
		}
	}

	apply_extractGreen_to_sequence(args);

	return CMD_OK;
}

int process_seq_extractHaOIII(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	if (seq->nb_layers > 1) {
		free_sequence(seq, TRUE);
		return CMD_FOR_CFA_IMAGE;
	}

	struct multi_output_data *args = calloc(1, sizeof(struct multi_output_data));
	args->user_data = calloc(1, sizeof(extraction_scaling));
	*(extraction_scaling *) args->user_data = (extraction_scaling) SCALING_NONE;
	args->seq = seq;
	args->seqEntry = strdup("CFA"); // propose to default to "CFA" for consistency of output names with single image split_cfa
	args->n = 2;
	if (word[2]) {
		if (g_str_has_prefix(word[2], "-resample=")) {
			char *current = word[2], *value;
			value = current + 10;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[2]);
				if (!check_seq_is_comseq(seq))
					free_sequence(seq, TRUE);
				free(args->seqEntry);
				free(args->user_data);
				free(args);
				return CMD_ARG_ERROR;
			} else if (!strcmp(value, "ha")) {
				*(extraction_scaling*) args->user_data = SCALING_HA_UP;
			} else if (!strcmp(value, "oiii")) {
				*(extraction_scaling*) args->user_data = SCALING_OIII_DOWN;
			}
		}
	}
	args->prefixes = calloc(3, sizeof(char*));
	args->prefixes[0] = g_strdup("Ha_");
	args->prefixes[1] = g_strdup("OIII_");

	apply_extractHaOIII_to_sequence(args);

	return CMD_OK;
}

static int stat_cmd_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct stat_data *data = (struct stat_data *)args->user;
	rectangle *sel_ptr = data->has_selection ? &data->selection : NULL;

	if (sel_ptr && !area_is_in_image(sel_ptr, fit)) {
		siril_log_error(_("The selection is not entirely inside the image or layer\n"));
		return 1;
	}
	for (int layer = 0; layer < data->nplane; layer++) {
		int super_layer = layer;
		if (data->cfa)
			super_layer = -layer - 1;

		data->stats[layer] = statistics(NULL, -1, fit, super_layer, sel_ptr, STATS_MAIN, MULTI_THREADED);
		if (!data->stats[layer]) {
			siril_log_error(_("Statistics computation failed for channel %d (all nil?).\n"), layer);
		}
	}

	return 0;
}

static gchar *stat_log_hook(gpointer p, log_hook_detail detail) {
	struct stat_data *data = (struct stat_data *)p;

	if (detail == SUMMARY) {
		if (data->cfa)
			return g_strdup(_("Statistics (CFA)"));
		else if (data->option == STATS_MAIN)
			return g_strdup(_("Statistics (main)"));
		else
			return g_strdup(_("Statistics"));
	}

	// DETAILED - recompute stats for logging
	int nplane = data->cfa ? 3 : data->fit->naxes[2];
	rectangle *sel_ptr = (data->selection.w > 0 && data->selection.h > 0) ? &data->selection : NULL;

	GString *result = g_string_new("");

	for (int layer = 0; layer < nplane; layer++) {
		int super_layer = layer;
		if (data->cfa)
			super_layer = -layer - 1;

		imstats *stat = statistics(NULL, -1, data->fit, super_layer, sel_ptr, STATS_MAIN, MULTI_THREADED);
		if (!stat)
			continue;

		const char *layername;
		switch (layer) {
			case 0:
				layername = (nplane == 1) ? "B&W" : "Red";
				break;
			case 1:
				layername = "Green";
				break;
			case 2:
				layername = "Blue";
				break;
			default:
				layername = "Unknown";
		}

		if (layer > 0)
			g_string_append(result, "\n");

		if (data->option == STATS_BASIC) {
			if (data->fit->type == DATA_USHORT) {
				g_string_append_printf(result,
					_("%s layer: Mean: %0.6f, Median: %0.1f, Sigma: %0.6f, "
					  "Min: %0.1f, Max: %0.1f, bgnoise: %0.6f"),
					layername, stat->mean, stat->median, stat->sigma,
					stat->min, stat->max, stat->bgnoise);
			} else {
				g_string_append_printf(result,
					_("%s layer: Mean: %0.1f, Median: %0.1f, Sigma: %0.1f, "
					  "Min: %0.1f, Max: %0.1f, bgnoise: %0.1f"),
					layername, stat->mean * USHRT_MAX_DOUBLE,
					stat->median * USHRT_MAX_DOUBLE,
					stat->sigma * USHRT_MAX_DOUBLE,
					stat->min * USHRT_MAX_DOUBLE,
					stat->max * USHRT_MAX_DOUBLE,
					stat->bgnoise * USHRT_MAX_DOUBLE);
			}
		} else if (data->option == STATS_MAIN) {
			if (data->fit->type == DATA_USHORT) {
				g_string_append_printf(result,
					_("%s layer: Mean: %0.1f, Median: %0.1f, Sigma: %0.1f, "
					  "Min: %0.1f, Max: %0.1f, bgnoise: %0.1f, "
					  "avgDev: %0.1f, MAD: %0.1f, sqrt(BWMV): %0.1f"),
					layername, stat->mean, stat->median, stat->sigma,
					stat->min, stat->max, stat->bgnoise, stat->avgDev,
					stat->mad, stat->sqrtbwmv);
			} else {
				g_string_append_printf(result,
					_("%s layer: Mean: %0.1f, Median: %0.1f, Sigma: %0.1f, "
					  "Min: %0.1f, Max: %0.1f, bgnoise: %0.1f, "
					  "avgDev: %0.1f, MAD: %0.1f, sqrt(BWMV): %0.1f"),
					layername, stat->mean * USHRT_MAX_DOUBLE,
					stat->median * USHRT_MAX_DOUBLE,
					stat->sigma * USHRT_MAX_DOUBLE,
					stat->min * USHRT_MAX_DOUBLE,
					stat->max * USHRT_MAX_DOUBLE,
					stat->bgnoise * USHRT_MAX_DOUBLE,
					stat->avgDev * USHRT_MAX_DOUBLE,
					stat->mad * USHRT_MAX_DOUBLE,
					stat->sqrtbwmv * USHRT_MAX_DOUBLE);
			}
		}

		free_stats(stat);
	}

	return g_string_free(result, FALSE);
}

int process_stat(int nb) {
	int nplane = gfit->naxes[2];
	gboolean cfa = FALSE;
	int option = STATS_BASIC;
	int argidx = 1;
	rectangle area;
	flis_selection_part part = flis_selection_on_active_layer(&area);
	if (part == SELECTION_OFF_LAYER)
		return CMD_SELECTION_ERROR;

	if (nb == 2 && !g_strcmp0(word[1], "-cfa") && nplane == 1 && gfit->keywords.bayer_pattern[0] != '\0') {
		siril_log_debug("Running stats on CFA\n");
		nplane = 3;
		cfa = TRUE;
		if (part == SELECTION_ON_LAYER && (area.w < 2 || area.h < 2)) {
			siril_log_error(_("Statistics cannot be made on CFA images with a selection smaller than a 2x2 square, aborting\n"));
			return CMD_GENERIC_ERROR;
		}
		argidx++;
	}

	if (nb == argidx + 1 && !g_strcmp0(word[argidx], "main"))
		option = STATS_MAIN;

	// Allocate and initialize user data
	struct stat_data *data = alloc_stat_data();
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	data->destroy_fn = free_stat_data;
	data->has_selection = part == SELECTION_ON_LAYER;
	if (data->has_selection) {
		data->selection = area;
	}
	data->fit = gfit;
	data->option = option;
	data->cfa = cfa;
	data->nplane = nplane;
	memset(data->stats, 0, sizeof(data->stats));

	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free_stat_data(data);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_stat;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = 1;
	args->skip_generic_undo = TRUE;  // measurement-only: no undo state

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_seq_stat(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	struct stat_data *args = calloc(1, sizeof(struct stat_data));
	args->seq = seq;
	args->csv_name = g_strdup(word[2]);
	args->selection = com.selection;
	args->option = STATS_MAIN;
	args->cfa = FALSE;

	if (nb > 3) {
		if (!g_strcmp0(word[3], "main")) {
			args->option = STATS_MAIN;
		} else if (!g_strcmp0(word[3], "full")) {
			args->option = STATS_NORM | STATS_MAIN; // adding STATS_MAIN to include also AVGDEV and SQRTBWMV
		} else if (!g_strcmp0(word[3], "basic")) {
			args->option = STATS_BASIC;
		} else if (!g_strcmp0(word[3], "-cfa")) {
			args->cfa = TRUE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[3]);
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
			g_free(args->csv_name);
			free(args);
			return CMD_ARG_ERROR;
		}
		if (nb > 4) {
			if (!g_strcmp0(word[4], "-cfa")) {
				args->cfa = TRUE;
			} else {
				siril_log_error(_("Unknown parameter %s, aborting.\n"), word[4]);
				if (!check_seq_is_comseq(seq))
					free_sequence(seq, TRUE);
				g_free(args->csv_name);
				free(args);
				return CMD_ARG_ERROR;
			}
		}
	}

	apply_stats_to_sequence(args);

	return CMD_OK;
}

// Only for FITS images
int process_jsonmetadata(int nb) {
	char *input_filename = word[1];
	gchar *output_filename = NULL;
	gboolean use_gfit = FALSE, compute_stats = TRUE;

	// Process command arguments
	for (int i = 2; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-out=") && word[i][5] != '\0') {
			if (output_filename) g_free(output_filename);
			output_filename = g_strdup(word[i] + 5);
		} else if (!strcmp(word[i], "-stats_from_loaded")) {
			use_gfit = TRUE;
			if (!gfit->rx || !gfit->ry) {
				siril_log_warning(_("No image appears to be loaded, reloading from '%s'\n"), input_filename);
				use_gfit = FALSE;
			}
		} else if (!strcmp(word[i], "-nostats"))
			compute_stats = FALSE;
		else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			g_free(output_filename);
			return CMD_ARG_ERROR;
		}
	}

	if (!output_filename)
		output_filename = replace_ext(input_filename, ".json");

	int status = 0;
	fitsfile *fptr;
	if (siril_fits_open_diskfile_img(&fptr, input_filename, READONLY, &status)) {
		report_fits_error(status);
		g_free(output_filename);
		return CMD_GENERIC_ERROR;
	}

	GSList *header = read_header_keyvals_strings(fptr);

	imstats *stats[3] = { NULL };
	int nb_channels = 0;
	if (compute_stats) {
		if (use_gfit) {
			compute_all_channels_statistics_single_image(gfit, STATS_BASIC | STATS_FOR_CFA, MULTI_THREADED, stats);
			gboolean cfa = gfit->keywords.bayer_pattern[0] != '\0';
			nb_channels = cfa ? 3 : (int)gfit->naxes[2];
		} else {
			fits fit = { 0 };
			fit.fptr = fptr;
			if (read_fits_metadata(&fit) || read_fits_with_convert(&fit, input_filename, FALSE)) {
				fits_close_file(fptr, &status);
				return CMD_GENERIC_ERROR;
			}
			compute_all_channels_statistics_single_image(&fit, STATS_BASIC | STATS_FOR_CFA, MULTI_THREADED, stats);
			gboolean cfa = fit.keywords.bayer_pattern[0] != '\0';
			nb_channels = cfa ? 3 : (int)fit.naxes[2];
			clearfits(&fit);
		}
	}
	fits_close_file(fptr, &status);

	// Create the root object
	yyjson_mut_doc *doc = yyjson_mut_doc_new(NULL);
	yyjson_mut_val *root = yyjson_mut_obj(doc);
	yyjson_mut_doc_set_root(doc, root);

	// Add headers array
	yyjson_mut_val *headers_arr = yyjson_mut_arr(doc);
	yyjson_mut_obj_add_val(doc, root, "headers", headers_arr);

	// Add header records
	GSList *ptr = header;
	while (ptr) {
		header_record *r = ptr->data;
		yyjson_mut_val *header_obj = yyjson_mut_obj(doc);
		yyjson_mut_val *key_str = yyjson_mut_str(doc, r->key);
		yyjson_mut_val *value_str = yyjson_mut_str(doc, r->value);
		yyjson_mut_obj_add_val(doc, header_obj, "key", key_str);
		yyjson_mut_obj_add_val(doc, header_obj, "value", value_str);
		yyjson_mut_arr_append(headers_arr, header_obj);
		ptr = ptr->next;
	}

	// Add statistics if computed
	if (compute_stats) {
		yyjson_mut_val *stats_obj = yyjson_mut_obj(doc);
		yyjson_mut_obj_add_val(doc, root, "statistics", stats_obj);

		for (int i = 0; i < nb_channels; ++i) {
			if (stats[i]) {
				char channame[20];
				sprintf(channame, "channel%d", i);

				yyjson_mut_val *chan_obj = yyjson_mut_obj(doc);
				yyjson_mut_obj_add_val(doc, stats_obj, channame, chan_obj);

				yyjson_mut_val *mean_val = yyjson_mut_real(doc, stats[i]->mean);
				yyjson_mut_val *median_val = yyjson_mut_real(doc, stats[i]->median);
				yyjson_mut_val *sigma_val = yyjson_mut_real(doc, stats[i]->sigma);
				yyjson_mut_val *noise_val = yyjson_mut_real(doc, stats[i]->bgnoise);
				yyjson_mut_val *min_val = yyjson_mut_real(doc, stats[i]->min);
				yyjson_mut_val *max_val = yyjson_mut_real(doc, stats[i]->max);
				yyjson_mut_val *total_val = yyjson_mut_real(doc, stats[i]->total);
				yyjson_mut_val *good_val = yyjson_mut_real(doc, stats[i]->ngoodpix);

				yyjson_mut_obj_add_val(doc, chan_obj, "mean", mean_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "median", median_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "sigma", sigma_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "noise", noise_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "min", min_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "max", max_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "total_pix_count", total_val);
				yyjson_mut_obj_add_val(doc, chan_obj, "good_pix_count", good_val);

				free_stats(stats[i]);
			}
		}
	}

	// Write the JSON to file with pretty formatting
	yyjson_write_flag flg = YYJSON_WRITE_PRETTY;
	yyjson_write_err err;
	int retval = CMD_OK;

	if (!yyjson_mut_write_file(output_filename, doc, flg, NULL, &err)) {
		siril_log_error(_("Failed to save the JSON file %s: %s\n"),
						  output_filename, err.msg);
		retval = CMD_GENERIC_ERROR;
	} else {
		siril_log_message(_("Save metadata to the JSON file '%s'\n"), output_filename);
	}

	#ifdef DEBUG_TEST
	size_t len;
	char *json_str = yyjson_mut_write(doc, flg, &len);
	if (json_str) {
		printf("JSON:\n%s\n", json_str);
		free(json_str);
	}
	#endif

	yyjson_mut_doc_free(doc);
	g_free(output_filename);
	return retval;
}

int header_hook(struct generic_seq_metadata_args *args, fitsfile *fptr, int index) {
	GString *string = g_string_new(NULL);
	int status = 0;
	GSList *list = args->keys;

	for (int i = 0; i < g_slist_length(args->keys); i++) {
		char str[FLEN_VALUE] = { 0 };

		gchar *key = (gchar *)list->data;
		fits_read_keyword(fptr, key, str, NULL, &status);
		if (status) {
			strcpy(str, "N/A");
			status = 0;
		} else {
			if (i > 0) string = g_string_append(string, ",");
			string = g_string_append(string, str);
		}
		list = list->next;
	}

	if (args->output_stream) {
		GError *error = NULL;
		if (!g_output_stream_printf(args->output_stream, NULL, NULL, &error, "%d,%s\n", index + 1, string->str)) {
			g_warning("%s\n", error->message);
			g_clear_error(&error);
			g_string_free(string, TRUE);
			return 1;
		}
	}
	else {
		gchar **token_keys = g_strsplit (args->header, ",", -1);
		gchar **token_values = g_strsplit (string->str, ",", -1);
		g_string_free(string, TRUE);
		gchar *output = NULL;
		for (int i = 0; i < g_strv_length(token_keys) && token_keys[i] && token_values[i]; i++) {
			gchar *tmp = g_strdup_printf("%s = %s,", token_keys[i], token_values[i]);
			if (output == NULL) {
				output = g_strdup(tmp);
			} else {
				gchar *old_output = output;
				output = g_strconcat(old_output, tmp, NULL);
				g_free(old_output);
			}
			g_free(tmp);
		}
		if (output) {
			siril_log_message(_("Image %d, %s\n"), index + 1, output);
			g_free(output);
		}
		g_strfreev(token_keys);
		g_strfreev(token_values);
	}
	return status;
}

int process_seq_header(int nb) {
	sequence *seq = load_sequence(word[1], NULL);
	gboolean filter = FALSE;
	GSList *list = NULL;
	int key;
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;
	if (seq->type != SEQ_REGULAR && seq->type != SEQ_FITSEQ) {
		siril_log_message(_("This command can only run for FITS images\n"));
		if (!check_seq_is_comseq(seq))
			free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}

	GString *list_of_keys = g_string_new(NULL);

	for (key = 2; key < nb; key++) {
		if (!word[key] || word[key][0] == '-') {
			break;
		}
		list = g_slist_prepend(list, g_strdup(word[key]));
		if (key > 2) list_of_keys = g_string_append(list_of_keys, ", ");
		list_of_keys = g_string_append(list_of_keys, word[key]);
	}

	list = g_slist_reverse(list);
	gchar *header = g_string_free(list_of_keys, FALSE);

	if (!header) {
		return CMD_ARG_ERROR;
	}

	GOutputStream* output_stream = NULL;
	for (int i = key; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-out=")) {
			const char *arg = word[i] + 5;
			if (arg[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
				return CMD_ARG_ERROR;
			}
			GFile *file = g_file_new_for_path(arg);
			GError *error = NULL;
			output_stream = (GOutputStream*) g_file_replace(file, NULL, FALSE, G_FILE_CREATE_NONE, NULL, &error);
			g_object_unref(file);
			if (!output_stream) {
				if (error) {
					siril_log_error(_("Failed to create output file: %s\n"), error->message);
					g_clear_error(&error);
				}
				return CMD_ARG_ERROR;
			}
			if (!g_output_stream_printf(output_stream, NULL, NULL, NULL, "# image number,%s\n", header)) {
				siril_log_error(_("Failed to write to output file\n"));
				return CMD_ARG_ERROR;
			}
			siril_log_message(_("The file %s has been created.\n"), arg);
		} else if (!g_strcmp0(word[i], "-sel")) {
			filter = TRUE;
		}
	}

	struct generic_seq_metadata_args *args = calloc(1, sizeof(struct generic_seq_metadata_args));
	args->seq = seq;
	args->keys = list;
	args->image_hook = header_hook;
	args->output_stream = output_stream;
	args->header = header;
	args->filtering_criterion = filter ? seq_filter_included : seq_filter_all;
	if (!start_in_new_thread(generic_sequence_metadata_worker, args)) {
		g_slist_free_full(args->keys, g_free);
		g_free(header);
		g_object_unref(args->output_stream);
		free(args);
	}
	return 0;
}

struct file_time {
	gchar *file;
	GDateTime *time;
};
static gint sort_date(gconstpointer a, gconstpointer b) {
	return g_date_time_compare(((struct file_time*) a)->time,
			((struct file_time*) b)->time);
}
static gpointer extract(gconstpointer src, gpointer data) {
	g_date_time_unref(((struct file_time*) src)->time);
	return ((struct file_time*) src)->file;
}

int process_link(int nb) {
	if (word[1][0] == '-') {
		siril_log_message(_("First argument is the converted sequence name and shall not start with a -\n"));
		return CMD_ARG_ERROR;
	}
	if (file_name_has_invalid_chars(word[1])) {
		siril_log_error(_("Specified output name %s contains forbidden characters, aborting\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	char *destroot = strdup(word[1]);
	int idx = 1;
	gboolean sort_dateobs = FALSE;

	for (int i = 2; i < nb; i++) {
		char *current = word[i], *value;
		if (g_str_has_prefix(current, "-start=")) {
			value = current + 7;
			gchar *end;
			idx = g_ascii_strtoull(value, &end, 10);
			if (end == value || idx <= 0 || idx >= INDEX_MAX) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), current);
				free(destroot);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(current, "-out=")) {
			value = current + 5;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				free(destroot);
				return CMD_ARG_ERROR;
			}
			if (!g_file_test(value, G_FILE_TEST_EXISTS)) {
				if (siril_mkdir_with_parents(value, 0755) < 0) {
					free(destroot);
					return CMD_GENERIC_ERROR;
				}
			}
			gchar *filename = g_build_filename(value, destroot, NULL);
			free(destroot);
			destroot = strdup(filename);
			g_free(filename);
		}
		else if (!g_strcmp0(current, "-date")) {
			sort_dateobs = TRUE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), current);
			free(destroot);
			return CMD_ARG_ERROR;
		}
	}

	GDir *dir;
	GError *error = NULL;
	if ((dir = g_dir_open(com.wd, 0, &error)) == NULL){
		siril_log_message(_("Link: error opening working directory %s.\n"), com.wd);
		fprintf (stderr, "Link: %s\n", error->message);
		g_clear_error(&error);
		gui_iface.set_busy(FALSE);
		free(destroot);
		return CMD_GENERIC_ERROR;
	}

	int count = 0;
	const gchar *file;
	GList *list = NULL;
	while ((file = g_dir_read_name(dir)) != NULL) {
		const char *ext = get_filename_ext(file);
		if (!ext || file[0] == '.')
			continue;
		image_type type = get_type_for_extension(ext);
		if (type == TYPEFITS) {
			list = g_list_append(list, g_build_filename(com.wd, file, NULL));
			count++;
		}
	}
	g_dir_close(dir);
	if (!count) {
		siril_log_message(_("No FITS files were found for link\n"));
		free(destroot);
		return CMD_GENERIC_ERROR;
	}
	/* sort list */
	if (sort_dateobs) {
		GList *cur = list;
		GList *timed = NULL;
		gboolean failed = FALSE;
		siril_log_message("Sorting FITS files using DATE-OBS\n");
		while (cur) {
			gchar *filename = (gchar*) cur->data;
			GDateTime *date = get_date_from_fits(filename);
			if (!date) {
				siril_log_error(_("Sorting by date could not be done, file %s doesn't have DATE-OBS, not sorting\n"), filename);
				failed = TRUE;
				break;
			}
			struct file_time *ft = calloc(1, sizeof(struct file_time));
			ft->file = filename;
			ft->time = date;
			timed = g_list_append(timed, ft);
			cur = cur->next;
		}
		if (!failed) {
			timed = g_list_sort(timed, (GCompareFunc) sort_date);
			list = g_list_copy_deep(timed, extract, NULL);
			g_list_free_full(timed, free);
		}
	} else {
		list = g_list_sort(list, (GCompareFunc) strcompare);
	}
	/* convert the list to an array for parallel processing */
	gchar **files_to_link = glist_to_array(list, &count);

	int nb_allowed;
	if (!allow_to_open_files(count, &nb_allowed)) {
		siril_log_message(_("Too many files: you should use the 'convert' command and pass the argument -fitseq to convert your sequence to fitseq format.\n"));
		g_strfreev(files_to_link);
		free(destroot);
		return CMD_GENERIC_ERROR;
	}

	gchar *str = ngettext("Link: processing %d FITS file...\n", "Link: processing %d FITS files...\n", count);
	str = g_strdup_printf(str, count);
	siril_log_info(str);
	g_free(str);

	if (!com.wd) {
		siril_log_message(_("Link: no working directory set.\n"));
		g_strfreev(files_to_link);
		free(destroot);
		return CMD_GENERIC_ERROR;
	}

	struct _convert_data *args = calloc(1, sizeof(struct _convert_data));
	args->start = idx;
	args->list = files_to_link;
	args->total = count;
	args->destroot = destroot;
	args->input_has_a_seq = FALSE;
	args->input_has_a_film = FALSE;
	args->debayer = FALSE;
	args->multiple_output = FALSE;
	args->output_type = SEQ_REGULAR; // fallback if symlink does not work
	args->make_link = TRUE;
	gettimeofday(&(args->t_start), NULL);
	if (!start_in_new_thread(convert_thread_worker, args)) {
		free(args->destroot);
		g_strfreev(args->list);
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_convert(int nb) {
	gboolean raw_only = word[0][7] != '\0';
	if (!com.wd) {
		siril_log_message(_("Conversion: no working directory set.\n"));
		return CMD_NO_CWD;
	}

	if (word[1][0] == '-') {
		siril_log_message(_("First argument is the converted sequence name and shall not start with a -\n"));
		return CMD_ARG_ERROR;
	}
	if (file_name_has_invalid_chars(word[1])) {
		siril_log_error(_("Specified output name %s contains forbidden characters, aborting\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	gchar *destroot = g_strdup(word[1]);
	int idx = 1;
	gboolean debayer = FALSE;
	gboolean make_link = !raw_only;
	sequence_type output = SEQ_REGULAR;
	gboolean in_cwd = TRUE;

	for (int i = 2; i < nb; i++) {
		char *current = word[i], *value;
		if (!strcmp(current, "-debayer")) {
			debayer = TRUE;
			make_link = FALSE;
		} else if (!strcmp(current, "-fitseq")) {
			output = SEQ_FITSEQ;
			if (!g_str_has_suffix(destroot, com.pref.ext))
				str_append(&destroot, com.pref.ext);
		} else if (!strcmp(current, "-ser")) {
			output = SEQ_SER;
			if (!g_str_has_suffix(destroot, ".ser"))
				str_append(&destroot, ".ser");
		} else if (g_str_has_prefix(current, "-start=")) {
			value = current + 7;
			gchar *end;
			idx = g_ascii_strtoull(value, &end, 10);
			if (end == value || idx <= 0 || idx >= INDEX_MAX) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), current);
				free(destroot);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(current, "-out=")) {
			value = current + 5;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				free(destroot);
				return CMD_ARG_ERROR;
			}
			if (!g_file_test(value, G_FILE_TEST_EXISTS)) {
				if (siril_mkdir_with_parents(value, 0755) < 0) {
					free(destroot);
					return CMD_GENERIC_ERROR;
				}
			}
			gchar *filename = g_build_filename(value, destroot, NULL);
			g_free(destroot);
			destroot = strdup(filename);
			g_free(filename);
			in_cwd = FALSE;
		}
		else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), current);
			free(destroot);
			return CMD_ARG_ERROR;
		}
	}

	GDir *dir;
	GError *error = NULL;
	if ((dir = g_dir_open(com.wd, 0, &error)) == NULL){
		siril_log_message(_("Conversion: error opening working directory %s.\n"), com.wd);
		fprintf (stderr, "Conversion: %s\n", error->message);
		g_clear_error(&error);
		gui_iface.set_busy(FALSE);
		free(destroot);
		return CMD_NO_CWD;
	}

	if (in_cwd && (output == SEQ_SER || output == SEQ_FITSEQ) && g_file_test(destroot, G_FILE_TEST_EXISTS)) {
		siril_log_error(_("Destination sequence %s already exists in the current folder, cannot proceed.\n"), destroot);
		free(destroot);
		g_dir_close(dir);
		return CMD_GENERIC_ERROR;
	}

	int count = 0;
	const gchar *file;
	GList *list = NULL;
	while ((file = g_dir_read_name(dir)) != NULL) {
		const char *ext = get_filename_ext(file);
		if (!ext || file[0] == '.')
			continue;
		image_type type = get_type_for_extension(ext);
		if (type == TYPERAW && output == SEQ_SER && !g_ascii_strcasecmp(ext, "raf") && !debayer) {
			siril_log_message(_("FujiFilm XTRANS sensors are not supported by SER v2 (CFA-style) standard. You may use FITS sequences instead."));
			g_list_free_full(list, g_free);
			free(destroot);
			return CMD_GENERIC_ERROR;
		}
		if ((raw_only && type == TYPERAW) ||
				(!raw_only && type != TYPEUNDEF && type != TYPEAVI && type != TYPESER)) {
			list = g_list_append(list, g_build_filename(com.wd, file, NULL));
			count++;
		}
	}
	g_dir_close(dir);
	if (!count) {
		if (raw_only)
			siril_log_message(_("No RAW files were found for conversion\n"));
		else siril_log_message(_("No files were found for conversion\n"));
		free(destroot);
		return CMD_GENERIC_ERROR;
	}
	/* sort list */
	list = g_list_sort(list, (GCompareFunc) strcompare);
	/* convert the list to an array for parallel processing */
	gchar **files_to_convert = glist_to_array(list, &count);

	int nb_allowed;
	if (!allow_to_open_files(count, &nb_allowed) && output == SEQ_REGULAR) {
		siril_log_message(_("You should pass an extra argument -fitseq to convert your sequence to fitseq format.\n"));
		g_strfreev(files_to_convert);
		free(destroot);
		return CMD_GENERIC_ERROR;
	}

	gchar *str = ngettext("Convert: processing %d file...\n", "Convert: processing %d files...\n", count);
	siril_log_info(str, count);

	struct _convert_data *args = calloc(1, sizeof(struct _convert_data));
	args->start = idx;
	args->list = files_to_convert;
	args->total = count;
	args->destroot = destroot;
	args->input_has_a_seq = FALSE;
	args->input_has_a_film = FALSE;
	args->debayer = debayer;
	args->output_type = output;
	args->multiple_output = FALSE;
	args->make_link = make_link;
	gettimeofday(&(args->t_start), NULL);
	if (!start_in_new_thread(convert_thread_worker, args)) {
		free(args->destroot);
		g_strfreev(args->list);
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_register(int nb) {
	cmd_errors errval = CMD_ARG_ERROR;
	struct registration_args *regargs = NULL;
	struct registration_method *method = NULL;
	char *msg = NULL;
	gboolean drizzle = FALSE;

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	regargs = calloc(1, sizeof(struct registration_args));

	/* filling the arguments for registration */
	regargs->seq = seq;
	regargs->reference_image = sequence_find_refimage(seq);
	regargs->follow_star = FALSE;
	regargs->matchSelection = FALSE;
	regargs->no_output = FALSE;
	regargs->output_scale = 1.f;
	regargs->prefix = strdup("r_");
	regargs->min_pairs = 10; // 10 is good enough to ensure good matching
	regargs->max_stars_candidates = MAX_STARS_FITTED;
	regargs->type = HOMOGRAPHY_TRANSFORMATION;
	regargs->layer = (regargs->seq->nb_layers == 3) ? 1 : 0;
	regargs->interpolation = OPENCV_LANCZOS4;
	regargs->clamp = TRUE;
	regargs->undistort = DISTO_UNDEF;

	struct driz_args_t *driz = calloc(1, sizeof(struct driz_args_t));
	// Default values for the driz_args_t
	driz->use_flats = FALSE;
	driz->scale = 1.f;
	driz->kernel = kernel_square;
	driz->weight_scale = 1.f;
	driz->pixel_fraction = 1.f;

	/* check for options */
	for (int i = 2; i < nb; i++) {
		if (!strcmp(word[i], "-2pass")) {
			regargs->two_pass = TRUE;
			regargs->no_output = TRUE;
		} else if (!strcmp(word[i], "-noclamp")) {
			regargs->clamp = FALSE;
		} else if (!strcmp(word[i], "-nostarlist")) {
			regargs->no_starlist = TRUE;
		} else if (!strcmp(word[i], "-selected")) {
			regargs->filters.filter_included = TRUE;
		} else if (g_str_has_prefix(word[i], "-transf=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if(!g_ascii_strncasecmp(value, "shift", 5)) {
#ifdef HAVE_CV44
				regargs->type = SHIFT_TRANSFORMATION;
				continue;
#else
				siril_log_error(_("Shift-only registration is only possible with OpenCV 4.4\n"));
				goto terminate_register_on_error;
#endif
			}
			if(!g_ascii_strncasecmp(value, "similarity", 10)) {
				regargs->type = SIMILARITY_TRANSFORMATION;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "affine", 6)) {
				regargs->type = AFFINE_TRANSFORMATION;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "homography", 10)) {
				regargs->type = HOMOGRAPHY_TRANSFORMATION;
				continue;
			}
			siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
			goto terminate_register_on_error;
		} else if (g_str_has_prefix(word[i], "-layer=")) {
			if (regargs->seq->nb_layers == 1) {  // handling mono case
				siril_log_message(_("This sequence is mono, ignoring layer number.\n"));
				continue;
			}
			char *current = word[i], *value;
			value = current + 7;
			gchar *end;
			int layer = g_ascii_strtoull(value, &end, 10);
			if (end == value || layer < 0 || layer > 2) {
				siril_log_message(_("Unknown layer number %s, must be between 0 and 2, will use green layer.\n"), value);
				if (end == value) break;
				else continue;
			}
			regargs->layer = layer;
		} else if (g_str_has_prefix(word[i], "-prefix=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if (regargs->prefix)
				free(regargs->prefix);
			regargs->prefix = strdup(value);
		} else if (g_str_has_prefix(word[i], "-minpairs=")) {
			char *current = word[i], *value;
			value = current + 10;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			gchar *end;
			int min_pairs = g_ascii_strtoull(value, &end, 10);
			if (end == value || min_pairs < 4) { // using absolute min_pairs required by homography
				gchar *str = g_strdup_printf(_("%d smaller than minimum allowable star pairs: %d, aborting.\n"), min_pairs, regargs->min_pairs);
				siril_log_message(str);
				g_free(str);
				goto terminate_register_on_error;
			}
			regargs->min_pairs = min_pairs;
		} else if (g_str_has_prefix(word[i], "-maxstars=")) {
			char *current = word[i], *value;
			value = current + 10;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			gchar *end;
			int max_stars = g_ascii_strtoull(value, &end, 10);
			if (end == value || max_stars > MAX_STARS_FITTED || max_stars < MIN_STARS_FITTED) {
				// limiting values to avoid too long computation or too low number of candidates
				siril_log_message(_("Max number of stars %s not allowed. Should be between %d and %d.\n"), value, MIN_STARS_FITTED, MAX_STARS_FITTED);
				goto terminate_register_on_error;
			}
			regargs->max_stars_candidates = max_stars;
		} else if (g_str_has_prefix(word[i], "-interp=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if(!g_ascii_strncasecmp(value, "nearest", 7) || !g_ascii_strncasecmp(value, "ne", 2)) {
				regargs->interpolation = OPENCV_NEAREST;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "cubic", 5) || !g_ascii_strncasecmp(value, "cu", 2)) {
				regargs->interpolation = OPENCV_CUBIC;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "lanczos4", 8) || !g_ascii_strncasecmp(value, "la", 2)) {
				regargs->interpolation = OPENCV_LANCZOS4;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "linear", 6) || !g_ascii_strncasecmp(value, "li", 2)) {
				regargs->interpolation = OPENCV_LINEAR;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "none", 4) || !g_ascii_strncasecmp(value, "no", 2)) {
				regargs->interpolation = OPENCV_NONE;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "area", 4) || !g_ascii_strncasecmp(value, "ar", 2)) {
				regargs->interpolation = OPENCV_AREA;
				continue;
			}
			siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
			goto terminate_register_on_error;
		} else if (g_str_has_prefix(word[i], "-disto=")) {
			char *current = word[i], *value;
			value = current + 7;
			gchar *filename = NULL;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if (!g_ascii_strncasecmp(value, "image", 5)) {
				regargs->undistort = DISTO_IMAGE;
			} else if (!g_ascii_strncasecmp(value, "file", 4)) {
				regargs->undistort = DISTO_FILE;
				if (i + 1 >= nb) {
					siril_log_error(_("Missing argument to %s, aborting.\n"), current);
					goto terminate_register_on_error;
				}
				filename = word[i + 1];
			} else if (!g_ascii_strncasecmp(value, "master", 6)) {
				regargs->undistort = DISTO_MASTER;
			} else {
				siril_log_error(_("Unknown distortion type %s, aborting.\n"), value);
				goto terminate_register_on_error;
			}
			// we now check the distortion params are ok
			fits reffit = { 0 };
			fits *preffit = &reffit;
			if (!check_seq_is_comseq(seq)) { // processing an image from the current sequence
				int image_to_load = sequence_find_refimage(seq);
				if (seq_read_frame_metadata(seq, image_to_load, preffit)) {
					siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
					goto terminate_register_on_error;
				}
			} else
				preffit = gfit;
			gchar *msgdisto = NULL;
			gboolean disto_valid = validate_disto_params(preffit, filename, regargs->undistort, &msgdisto, NULL);
			if (preffit != gfit)
				clearfits(preffit);
			if (!disto_valid) {
				siril_log_error("%s\n", msgdisto);
				g_free(msgdisto);
				goto terminate_register_on_error;
			} else if(regargs->undistort == DISTO_FILE) {
				i++; // we have consumed one more argument for the filename
			}
			regargs->distoparam.index = regargs->undistort;
			if (filename) {
				regargs->distoparam.filename = g_strdup(filename);
			}
		} else if (!strcmp(word[i], "-drizzle")) {
			if (regargs->seq->nb_layers != 1) {  // handling mono case
				siril_log_message(_("This sequence is not mono / CFA, cannot drizzle.\n"));
				goto terminate_register_on_error;
			}
			drizzle = TRUE;
		// Drizzle options
		} else if (g_str_has_prefix(word[i], "-scale=")) {
			char *arg = word[i] + 7;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg || value < 0.1 || value > 3.) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
			regargs->output_scale = (float)value;
			driz->scale = (float)value;
		} else if (g_str_has_prefix(word[i], "-pixfrac=")) {
			char *arg = word[i] + 9;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
			driz->pixel_fraction = (float) value;
		} else if (g_str_has_prefix(word[i], "-kernel=")) {
			char *arg = word[i] + 8;
			if (!g_ascii_strncasecmp(arg, "point", 5))
				driz->kernel = kernel_point;
			else if (!g_ascii_strncasecmp(arg, "turbo", 5))
				driz->kernel = kernel_turbo;
			else if (!g_ascii_strncasecmp(arg, "square", 6))
				driz->kernel = kernel_square;
			else if (!g_ascii_strncasecmp(arg, "gaussian", 8))
				driz->kernel = kernel_gaussian;
			else if (!g_ascii_strncasecmp(arg, "lanczos2", 8))
				driz->kernel = kernel_lanczos2;
			else if (!g_ascii_strncasecmp(arg, "lanczos3", 8))
				driz->kernel = kernel_lanczos3;
			else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
		} else if (g_str_has_prefix(word[i], "-flat=")) {
			if (driz->flat) {
				siril_log_error(_("Error: flat image already set. Aborting.\n"));
				goto terminate_register_on_error;
			}
			if (seq->is_variable) {
				siril_log_error(_("Error: flat image cannot work with variable sized sequence.\n"));
				goto terminate_register_on_error;
			}
			char *flat_filename = word[i] + 6;
			fits reffit = { 0 };
			gchar *error = NULL;
			int status;
			if (seq_read_frame_metadata(seq, regargs->reference_image, &reffit)) {
				siril_log_error(_("NOT USING FLAT: Could not load reference image\n"));
				clearfits(&reffit);
				goto terminate_register_on_error;
			}
			gchar *expression = path_parse(&reffit, flat_filename, PATHPARSE_MODE_READ, &status);
			clearfits(&reffit);
			if (status) {
				error = _("NOT USING FLAT: could not parse the expression");
				// no need to free expression as we do not call path_parse with the NOFAIL mode
				goto terminate_register_on_error;
			} else {
				if (expression[0] == '\0') {
					siril_log_error(_("Error: no master flat specified in the preprocessing tab.\n"));
					g_free(expression);
					goto terminate_register_on_error;
				} else {
					driz->flat = calloc(1, sizeof(fits));
					if (!readfits_plain(expression, driz->flat, TRUE)) {
						if (driz->flat->naxes[2] != seq->nb_layers) {
							error = _("NOT USING FLAT: number of channels is different");
						} else if (driz->flat->naxes[0] != seq->rx ||
								driz->flat->naxes[1] != seq->ry) {
							error = _("NOT USING FLAT: image dimensions are different");
						} else {
							// no need to deal with bitdepth conversion as readfits has already forced conversion to float
							siril_log_message(_("Master flat read for use as initial pixel weight\n"));
						}

					} else error = _("NOT USING FLAT: cannot open the file");
					g_free(expression);
					if (error) {
						goto terminate_register_on_error;
					}
				}
			}
		} else if (g_str_has_prefix(word[i], "-extref=")) {
			char *value = word[i] + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
			fits reffit = { 0 };
			if (read_fits_metadata_from_path_first_HDU(value, &reffit)) {
				siril_log_error(_("External reference path %s could not be loaded, aborting.\n"), value);
				goto terminate_register_on_error;
			}
			clearfits(&reffit);
			if (regargs->external_ref_path)
				g_free(regargs->external_ref_path);
			regargs->external_ref_path = g_strdup(value);
			regargs->use_external_ref = TRUE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			goto terminate_register_on_error;
		}
	}

	if (drizzle) {
		if (seq->is_variable) {
			siril_log_error(_("Cannot drizzle sequences with images of different sizes, aborting.\n"));
			goto terminate_register_on_error;
		}
		regargs->driz = driz;
		// we now check the drizzle params are ok
		fits reffit = { 0 };
		fits *preffit = &reffit;
		if (!check_seq_is_comseq(seq)) { // processing an image from the current sequence
			int image_to_load = sequence_find_refimage(seq);
			if (seq_read_frame_metadata(seq, image_to_load, preffit)) {
				siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
				goto terminate_register_on_error;
			}
		} else
			preffit = gfit;
		if (preffit->naxes[2] == 1 && preffit->keywords.bayer_pattern[0] != '\0') {
			// TODO: same remark as in gui/registration.c
			sensor_pattern pattern = get_cfa_pattern_index_from_string(preffit->keywords.bayer_pattern);
			if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
				siril_log_error(_("Cannot use drizzle on non-bayer sensors, aborting.\n"));
				if (preffit != gfit)
					clearfits(preffit);
				goto terminate_register_on_error;
			}
			driz->is_bayer = TRUE;
		}
		if (preffit != gfit)
			clearfits(preffit);
	} else {
		free(driz);
		driz = NULL;
	}

	/* getting the selected registration method */
	method = calloc(1, sizeof(struct registration_method));
	if (regargs->two_pass) {
		method->name = _("Two-Pass Global Star Alignment (deep-sky)");
		method->method_ptr = &register_multi_step_global;
	} else {
		method->name = _("Global Star Alignment (deep-sky)");
		method->method_ptr = &register_star_alignment;
	}
	method->sel = REQUIRES_NO_SELECTION;
	method->type = REGTYPE_DEEPSKY;
	regargs->func = method->method_ptr;

	if (regargs->no_output && regargs->output_scale != 1.f) {
		siril_log_warning(_("Scaling a sequence with -2pass has no effect, ignoring\n"));
	}

	if (regargs->interpolation == OPENCV_NONE && !(regargs->type == SHIFT_TRANSFORMATION)) {
#ifdef HAVE_CV44
		regargs->type = SHIFT_TRANSFORMATION;
		siril_log_warning(_("Forcing the registration transformation to shift, which is the only transformation compatible with no interpolation\n"));

#else
		siril_log_error(_("Forcing the registration transformation to shift, which is the only transformation compatible with no interpolation, is not compatible with OpenCV below 4.4. Aborting\n"));
		goto terminate_register_on_error;
#endif
	}

	if (regargs->interpolation == OPENCV_NONE && (regargs->output_scale != 1.f || regargs->seq->is_variable)) {
		siril_log_error(_("When interpolation is set to None, the images must be of same size and no scaling can be applied. Aborting\n"));
		goto terminate_register_on_error;
	}

	get_the_registration_area(regargs, method);	// sets selection
	regargs->run_in_thread = TRUE;
	regargs->load_new_sequence = FALSE;	// don't load it for command line execution

	msg = siril_log_info(_("Registration: processing using method: %s\n"), method->name);
	free(method);
	msg[strlen(msg) - 1] = '\0';

	if (regargs->interpolation == OPENCV_AREA ||
			regargs->interpolation == OPENCV_LINEAR ||
			regargs->interpolation == OPENCV_NEAREST ||
			regargs->interpolation == OPENCV_NONE ||
			regargs->no_output || drizzle)
		regargs->clamp = FALSE;
	if (regargs->clamp)
		siril_log_message(_("Interpolation clamping active\n"));

	gui_iface.set_progress(PROGRESS_RESET, msg);

	if (!start_in_new_thread(register_thread_func, regargs)) {
		errval = CMD_GENERIC_ERROR;
		goto terminate_register_on_error;
	}
	return CMD_OK;

terminate_register_on_error:
	free(regargs->prefix);
	g_free(regargs->external_ref_path);
	free(regargs);
	if (!check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
	}
	free(driz);
	free(method);
	return errval;
}

// returns 1 if arg was parsed
static int parse_filter_args(char *current, struct seq_filter_config *arg) {
	char *value;
	if (g_str_has_prefix(current, "-filter-fwhm=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_fwhm_p = val;
				arg->f_fwhm_k = (*end == 'k');
			}
			else arg->f_fwhm = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-wfwhm=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_wfwhm_p = val;
				arg->f_wfwhm_k = (*end == 'k');
			}
			else arg->f_wfwhm = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-round=") ||
			g_str_has_prefix(current, "-filter-roundness=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_round_p = val;
				arg->f_round_k = (*end == 'k');
			}
			else arg->f_round = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-qual=") ||
			g_str_has_prefix(current, "-filter-quality=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_quality_p = val;
				arg->f_quality_k = (*end == 'k');
			}
			else arg->f_quality = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-bkg=") ||
			g_str_has_prefix(current, "-filter-background=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_bkg_p = val;
				arg->f_bkg_k = (*end == 'k');
			}
			else arg->f_bkg = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-nbstars=")) {
		value = strchr(current, '=') + 1;
		if (value[0] != '\0') {
			char *end;
			float val = strtof(value, &end);
			if (end == value) {
				siril_log_error(_("Could not parse argument `%s' to the filter `%s', aborting.\n"), value, current);
				return CMD_ARG_ERROR;
			}
			if (*end == '%' || *end == 'k') {
				arg->f_nbstars_p = val;
				arg->f_nbstars_k = (*end == 'k');
			}
			else arg->f_nbstars = val;
		} else {
			siril_log_error(_("Missing argument to %s, aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(current, "-filter-incl") ||
			g_str_has_prefix(current, "-filter-included")) {
		arg->filter_included = TRUE;
	}
	else return 0;
	return 1;
}

int process_seq_applyreg(int nb) {
	cmd_errors errval = CMD_ARG_ERROR;
	struct registration_args *regargs = NULL;
	gboolean drizzle = FALSE;

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq)
		return CMD_SEQUENCE_NOT_FOUND;

	regargs = calloc(1, sizeof(struct registration_args));
	struct driz_args_t *driz = calloc(1, sizeof(struct driz_args_t));
	// Default values for the driz_args_t
	driz->use_flats = FALSE;
	driz->scale = 1.f;
	driz->kernel = kernel_square;
	driz->weight_scale = 1.f;
	driz->pixel_fraction = 1.f;

	// check that registration exists for one layer at least
	int layer = -1;
	if (seq->regparam) {
		for (int i = 0; i < seq->nb_layers; i++) {
			if (seq->regparam[i]) {
				layer = i;
				break;
			}
		}
	}
	if (layer == -1) {
		siril_log_error(_("No registration data exists for this sequence, aborting\n"));
		goto terminate_register_on_error;
	}

	/* filling the arguments for registration */
	regargs->func = &register_apply_reg;
	regargs->seq = seq;
	regargs->reference_image = sequence_find_refimage(seq);
	regargs->no_output = FALSE;
	regargs->prefix = strdup("r_");
	regargs->layer = layer;
	regargs->interpolation = OPENCV_LANCZOS4;
	regargs->clamp = TRUE;
	regargs->framing = FRAMING_CURRENT;
	regargs->output_scale = 1.f;

	/* check for options */
	for (int i = 2; i < nb; i++) {
		if (!strcmp(word[i], "-drizzle")) {
			if (regargs->seq->nb_layers != 1) {  // handling mono case
				siril_log_message(_("This sequence is not mono / CFA, cannot drizzle.\n"));
				goto terminate_register_on_error;
			}
			drizzle = TRUE;
		// Drizzle options
		} else if (g_str_has_prefix(word[i], "-scale=")) {
			char *arg = word[i] + 7;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg || value < 0.1 || value > 3.) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
			regargs->output_scale = (float)value;
			driz->scale = (float)value;
		} else if (g_str_has_prefix(word[i], "-pixfrac=")) {
			char *arg = word[i] + 9;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
			driz->pixel_fraction = (float) value;
		} else if (g_str_has_prefix(word[i], "-kernel=")) {
			char *arg = word[i] + 8;
			if (!g_ascii_strncasecmp(arg, "point", 5))
				driz->kernel = kernel_point;
			else if (!g_ascii_strncasecmp(arg, "turbo", 5))
				driz->kernel = kernel_turbo;
			else if (!g_ascii_strncasecmp(arg, "square", 6))
				driz->kernel = kernel_square;
			else if (!g_ascii_strncasecmp(arg, "gaussian", 8))
				driz->kernel = kernel_gaussian;
			else if (!g_ascii_strncasecmp(arg, "lanczos2", 8))
				driz->kernel = kernel_lanczos2;
			else if (!g_ascii_strncasecmp(arg, "lanczos3", 8))
				driz->kernel = kernel_lanczos3;
			else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[i]);
				goto terminate_register_on_error;
			}
		} else if (g_str_has_prefix(word[i], "-flat=")) {
			if (driz->flat) {
				siril_log_error(_("Error: flat image already set. Aborting.\n"));
				goto terminate_register_on_error;
			}
			if (seq->is_variable) {
				siril_log_error(_("Error: flat image cannot work with variable sized sequence.\n"));
				goto terminate_register_on_error;
			}
			char *flat_filename = word[i] + 6;
			fits reffit = { 0 };
			gchar *error = NULL;
			int status;
			if (seq_read_frame_metadata(seq, seq->reference_image, &reffit)) {
				siril_log_error(_("NOT USING FLAT: Could not load reference image\n"));
				clearfits(&reffit);
				goto terminate_register_on_error;
			}
			gchar *expression = path_parse(&reffit, flat_filename, PATHPARSE_MODE_READ, &status);
			clearfits(&reffit);
			if (status) {
				g_free(expression);
				error = _("NOT USING FLAT: could not parse the expression");
				// no need to free expression as we don't call path_parse with the NOFAIL mode
				goto terminate_register_on_error;
			} else {
				if (expression[0] == '\0') {
					siril_log_error(_("Error: no master flat specified in the preprocessing tab.\n"));
					g_free(expression);
					goto terminate_register_on_error;
				} else {
					driz->flat = calloc(1, sizeof(fits));
					if (!readfits_plain(expression, driz->flat, TRUE)) {
						if (driz->flat->naxes[2] != seq->nb_layers) {
							error = _("NOT USING FLAT: number of channels is different");
						} else if (driz->flat->naxes[0] != seq->rx ||
								driz->flat->naxes[1] != seq->ry) {
							error = _("NOT USING FLAT: image dimensions are different");
						} else {
							// no need to deal with bitdepth conversion as readfits has already forced conversion to float
							siril_log_message(_("Master flat read for use as initial pixel weight\n"));
						}

					} else error = _("NOT USING FLAT: cannot open the file");
					g_free(expression);
					if (error) {
						goto terminate_register_on_error;
					}
				}
			}
		// Other registration options
		} else if (g_str_has_prefix(word[i], "-prefix=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			regargs->prefix = strdup(value);
		} else if (!strcmp(word[i], "-noclamp")) {
			regargs->clamp = FALSE;
		} else if (g_str_has_prefix(word[i], "-interp=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if(!g_ascii_strncasecmp(value, "nearest", 7) || !g_ascii_strncasecmp(value, "ne", 2)) {
				regargs->interpolation = OPENCV_NEAREST;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "cubic", 5) || !g_ascii_strncasecmp(value, "cu", 2)) {
				regargs->interpolation = OPENCV_CUBIC;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "lanczos4", 8) || !g_ascii_strncasecmp(value, "la", 2)) {
				regargs->interpolation = OPENCV_LANCZOS4;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "linear", 6) || !g_ascii_strncasecmp(value, "li", 2)) {
				regargs->interpolation = OPENCV_LINEAR;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "none", 4) || !g_ascii_strncasecmp(value, "no", 2)) {
				regargs->interpolation = OPENCV_NONE;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "area", 4) || !g_ascii_strncasecmp(value, "ar", 2)) {
				regargs->interpolation = OPENCV_AREA;
				continue;
			}
			siril_log_error(_("Unknown transformation type %s, aborting.\n"), value);
			goto terminate_register_on_error;
		} else if (g_str_has_prefix(word[i], "-framing=")) {
			char *current = word[i], *value;
			value = current + 9;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				goto terminate_register_on_error;
			}
			if(!g_ascii_strncasecmp(value, "current", 7)) {
				regargs->framing = FRAMING_CURRENT;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "min", 3)) {
				regargs->framing = FRAMING_MIN;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "max", 3)) {
				regargs->framing = FRAMING_MAX;
				continue;
			}
			if(!g_ascii_strncasecmp(value, "cog", 3)) {
				regargs->framing = FRAMING_COG;
				continue;
			}
			siril_log_error(_("Unknown framing type %s, aborting.\n"), value);
			goto terminate_register_on_error;
		} else if (g_str_has_prefix(word[i], "-layer=")) {
			if (regargs->seq->nb_layers == 1) {  // handling mono case
				siril_log_message(_("This sequence is mono, ignoring layer number.\n"));
				continue;
			}
			char *current = word[i], *value;
			value = current + 7;
			gchar *end;
			int layer2 = g_ascii_strtoull(value, &end, 10);
			if (end == value) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), value);
				continue;
			}
			if (!(seq->regparam[layer2])) {
				siril_log_error(_("Registration data does not exist for layer #%d, will use layer #%d instead.\n"), layer2, layer);
				continue;
			}
			regargs->layer = layer2;
		} else if (parse_filter_args(word[i], &regargs->filters)) {
			;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			goto terminate_register_on_error;
		}
	}

	if (seq->ext_ref && regargs->framing != FRAMING_CURRENT) {
		siril_log_message(_("External reference alignment detected: forcing framing to 'current'\n"));
		regargs->framing = FRAMING_CURRENT;
	}

	if (drizzle) {
		regargs->driz = driz;
		// we now check the distortion params are ok
		fits reffit = { 0 };
		fits *preffit = &reffit;
		if (!check_seq_is_comseq(seq)) { // processing an image from the current sequence
			int image_to_load = sequence_find_refimage(seq);
			if (seq_read_frame_metadata(seq, image_to_load, preffit)) {
				siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
				goto terminate_register_on_error;
			}
		} else
			preffit = gfit;
		if (preffit->naxes[2] == 1 && preffit->keywords.bayer_pattern[0] != '\0') {
			sensor_pattern pattern = get_cfa_pattern_index_from_string(preffit->keywords.bayer_pattern);
			if (pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
				siril_log_error(_("Cannot use drizzle on non-bayer sensors, aborting.\n"));
				if (preffit != gfit)
					clearfits(preffit);
				goto terminate_register_on_error;
			}
			driz->is_bayer = TRUE;
		}
		if (preffit != gfit)
			clearfits(preffit);
	} else {
		free(driz);
		driz = NULL;
	}
	// sanity checks are done in register_apply_reg

	regargs->run_in_thread = TRUE;
	regargs->load_new_sequence = FALSE;	// don't load it for command line execution

	if (regargs->interpolation == OPENCV_AREA || regargs->interpolation == OPENCV_LINEAR || regargs->interpolation == OPENCV_NEAREST || regargs->interpolation == OPENCV_NONE)
		regargs->clamp = FALSE;
	if (regargs->clamp && !drizzle)
		siril_log_message(_("Interpolation clamping active\n"));

	gui_iface.set_progress(PROGRESS_RESET, _("Registration: Applying existing data"));

	if (!start_in_new_thread(register_thread_func, regargs)) {
		errval = CMD_GENERIC_ERROR;
		goto terminate_register_on_error;
	}
	return CMD_OK;

terminate_register_on_error:
	free(driz);
	if (!check_seq_is_comseq(seq))
		free_sequence(seq, TRUE);
	free(regargs->prefix);
	free(regargs->new_seq_name);
	free(regargs);
	return errval;
}

// parse normalization and filters from the stack command line, starting at word `first'
static int parse_stack_command_line(struct stacking_configuration *arg, int first,
		gboolean med_options_allowed, gboolean rej_options_allowed, gboolean out_allowed) {
	while (word[first]) {
		char *current = word[first], *value;
		if (!strcmp(current, "-nonorm") || !strcmp(current, "-no_norm"))
			arg->force_no_norm = TRUE;
		else if (!strcmp(current, "-output_norm")) {
			if (!med_options_allowed) {
				siril_log_message(_("Output normalization is allowed only with median or mean stacking, ignoring.\n"));
			} else {
				arg->output_norm = TRUE;
			}
		} else if (!strcmp(current, "-32b")) {
			arg->force32b = TRUE;
		} else if (!strcmp(current, "-overlap_norm")) {
			if (!rej_options_allowed) {
				siril_log_message(_("Overlap normalization is allowed only with mean stacking, ignoring.\n"));
			} else {
				arg->overlap_norm = TRUE;
			}
		} else if (g_str_has_prefix(current, "-weight=")) {
			if (!rej_options_allowed) {
				siril_log_message(_("Weighting is allowed only with mean stacking, ignoring.\n"));
			} else {
				value = current + 8;
				if (!strcmp(value, "noise"))
					arg->weighting_type = NOISE_WEIGHT;
				else if (!strcmp(value, "nbstars"))
					arg->weighting_type = NBSTARS_WEIGHT;
				else if (!strcmp(value, "nbstack"))
					arg->weighting_type = NBSTACK_WEIGHT;
				else if (!strcmp(value, "wfwhm"))
					arg->weighting_type = WFWHM_WEIGHT;
				else if (!strcmp(value, "psfsw"))
					arg->weighting_type = PSFSW_WEIGHT;
				else if (!strcmp(value, "psfsnr"))
					arg->weighting_type = PSFSNR_WEIGHT;
				else {
					siril_log_error(_("Unknown argument to %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
			}
		} else if (!strcmp(current, "-fastnorm")) {
			if (!med_options_allowed) {
				siril_log_message(_("Fast normalization is allowed only with average stacking, ignoring.\n"));
			} else if (arg->norm == NO_NORM) {
				siril_log_message(_("Fast normalization is allowed only if normalization has been activated, ignoring.\n"));
			} else {
				arg->lite_norm = TRUE;
			}
		} else if (g_str_has_prefix(current, "-norm=")) {
			if (!med_options_allowed) {
				siril_log_message(_("Normalization options are not allowed in this context, ignoring.\n"));
			} else {
				value = current + 6;
				if (!strcmp(value, "add"))
					arg->norm = ADDITIVE;
				else if (!strcmp(value, "addscale"))
					arg->norm = ADDITIVE_SCALING;
				else if (!strcmp(value, "mul"))
					arg->norm = MULTIPLICATIVE;
				else if (!strcmp(value, "mulscale"))
					arg->norm = MULTIPLICATIVE_SCALING;
			}
		} else if (g_str_has_prefix(current, "-feather=")) {
			if (!rej_options_allowed) {
				siril_log_message(_("Blending option is not allowed in this context, ignoring.\n"));
			} else {
				gchar *end;
				value = current + 9;
				int dist = g_ascii_strtoull(value, &end, 10);
				if (end == value || dist < 0) {
					siril_log_error(_("Unknown argument to %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
				if (dist > 2000) {
					siril_log_message(_("Blending distance must be between 0 and 2000 pixels, got %d, forcing to 2000.\n"), value);
					dist = 2000;
				}
				arg->feather_dist = dist;
			}
		} else if (!strcmp(current, "-rgb_equal")) {
			if (!med_options_allowed) {
				siril_log_message(_("RGB equalization is allowed only with average stacking, ignoring.\n"));
			} else if (arg->norm == NO_NORM) {
				siril_log_message(_("RGB equalization is allowed only if normalization has been activated, ignoring.\n"));
			} else {
				arg->equalizeRGB = TRUE;
			}
		} else if (parse_filter_args(current, &arg->filters)) {
			;
		} else if (g_str_has_prefix(current, "-out=")) {
			if (out_allowed) {
				value = current + 5;
				if (value[0] == '\0') {
					siril_log_error(_("Missing argument to %s, aborting.\n"), current);
					return CMD_ARG_ERROR;
				}
				arg->result_file = g_strdup(value);
			}
			else {
				siril_log_message(_("Output filename option is not allowed in this context, ignoring.\n"));
			}
		} else if (g_str_has_prefix(current, "-rejmap")) {
			if (!rej_options_allowed) {
				siril_log_message(_("Rejection maps can only be created with rejection stacking, ignoring.\n"));
			} else if (arg->type_of_rejection == NO_REJEC) {
				siril_log_message(_("Rejection maps can only be created if rejection has been activated, ignoring.\n"));
			} else {
				arg->create_rejmaps = TRUE;
				arg->merge_lowhigh_rejmaps = TRUE;
				if (current[strlen(current)-1] == 's')
					arg->merge_lowhigh_rejmaps = FALSE;
			}
		} else if (!strcmp(current, "-maximize")) {
			arg->maximize_framing = TRUE;
		} else if (!strcmp(current, "-upscale")) {
			arg->upscale_at_stacking = TRUE;
		} else {
			siril_log_error(_("Unexpected argument to stacking `%s', aborting.\n"), current);
			return CMD_ARG_ERROR;
		}
		first++;
	}
	return CMD_OK;
}

static gboolean stack_stop_thread(gpointer user_data) {
	stop_processing_thread();
	return FALSE;
}

static int stack_one_seq(struct stacking_configuration *arg) {
	sequence *seq = readseqfile(arg->seqfile);
	if (!seq) {
		siril_log_message(_("No sequence `%s' found.\n"), arg->seqfile);
		return -1;
	}
	gchar *error = NULL;
	if (seq_check_basic_data(seq, FALSE) == -1) {
		free(seq);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("Stacking sequence %s\n"), seq->seqname);

	struct stacking_args args = { 0 };
	init_stacking_args(&args);
	args.seq = seq;
	args.ref_image = sequence_find_refimage(seq);
	// the three below: used only if method is average w/ rejection
	if (arg->method == stack_mean_with_rejection && (arg->sig[0] != 0.0 || arg->sig[1] != 0.0)) {
		args.sig[0] = arg->sig[0];
		args.sig[1] = arg->sig[1];
		args.type_of_rejection = arg->type_of_rejection;
		args.create_rejmaps = arg->create_rejmaps;
		args.merge_lowhigh_rejmaps = arg->merge_lowhigh_rejmaps;
	} else {
		args.type_of_rejection = NO_REJEC;
		siril_log_message(_("Not using rejection for stacking\n"));
	}
	if (!arg->force_no_norm &&
			(arg->method == stack_median || arg->method == stack_mean_with_rejection))
		args.normalize = arg->norm;
	else args.normalize = NO_NORM;
	args.method = arg->method;
	args.output_norm = arg->output_norm;
	args.equalizeRGB = arg->equalizeRGB;
	args.lite_norm = arg->lite_norm;
	args.reglayer = get_registration_layer(args.seq);
	args.feather_dist = arg->feather_dist;
	args.overlap_norm = arg->overlap_norm;
	args.weighting_type = (arg->method == stack_mean_with_rejection) ? arg->weighting_type : NO_WEIGHT;

	// manage registration data
	if (!test_regdata_is_valid_and_shift(args.seq, args.reglayer)) {
		siril_log_error(_("Stacking has detected registration data on layer %d with more than simple shifts. You should apply existing registration before stacking\n"), args.reglayer);
		free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}
	// manage reframing and upscale
	gboolean can_reframe = layer_has_usable_registration(seq, args.reglayer);
	gboolean can_upscale = can_reframe && !seq->is_variable && !seq->is_drizzle;
	gboolean must_reframe = can_reframe && seq->is_variable;
	args.maximize_framing = arg->maximize_framing;
	args.upscale_at_stacking = arg->upscale_at_stacking;
	if (args.maximize_framing && !can_reframe) {
		siril_log_error(_("No registration data in the sequence. Maximize framing will be ignored\n"));
		args.maximize_framing = FALSE;
	}
	if (!args.maximize_framing && must_reframe) {
		siril_log_error(_("The sequence has different image sizes and registration data. Forcing to maximize framing\n"));
		args.maximize_framing = TRUE;
	}
	if (!can_reframe && seq->is_variable) {
		siril_log_error(_("The sequence has different image sizes but no registration data, cannot stack. Aborting\n"));
		free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}
	if (args.upscale_at_stacking && !can_upscale) {
		siril_log_error(_("No registration data in the sequence or images with different sizes or drizzled. Upscale at stacking will be ignored\n"));
		args.upscale_at_stacking = FALSE;
	}
	if ((args.upscale_at_stacking || args.maximize_framing) && arg->method == stack_median) {
		siril_log_error(_("Cannot upscale or maximize framing with median stacking. Disabling\n"));
		args.maximize_framing = FALSE;
		args.upscale_at_stacking = FALSE;
	}
	if (!args.maximize_framing && args.overlap_norm) {
		siril_log_error(_("Cannot compute overlap statistics if -maximize is not enabled. Disabling\n"));
		args.overlap_norm = FALSE;
	}
	if (args.normalize == NO_NORM && (args.weighting_type == NOISE_WEIGHT)) {
		siril_log_error(_("Weighting by noise is allowed only if normalization has been activated, ignoring weights.\n"));
		args.weighting_type = NO_WEIGHT;
	}
	if (args.overlap_norm && (args.weighting_type == NOISE_WEIGHT)) {
		siril_log_error(_("Weighting by noise cannot be used with overlap normalization, ignoring weights.\n"));
		args.weighting_type = NO_WEIGHT;
	}


	// manage filters
	if (convert_parsed_filter_to_filter(&arg->filters, seq,
				&args.filtering_criterion, &args.filtering_parameter) ||
			setup_filtered_data(&args)) {
		free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}
	args.description = describe_filter(seq, args.filtering_criterion, args.filtering_parameter);
	args.use_32bit_output = arg->force32b || evaluate_stacking_should_output_32bits(args.method,
			args.seq, args.nb_images_to_stack, &error);
	if (error) {
		siril_log_error(error);
		free_sequence(seq, TRUE);
		return CMD_GENERIC_ERROR;
	}
	if (args.overlap_norm && args.nb_images_to_stack > MAX_IMAGES_FOR_OVERLAP) {
		siril_log_warning(_("Normalizing on overlaps for more than %d images can be slow\n"), MAX_IMAGES_FOR_OVERLAP);
	}

	main_stack(&args);

	int retval = args.retval ? CMD_GENERIC_ERROR : CMD_OK;
	clean_end_stacking(&args);
	free(args.image_indices);
	free(args.description);
	free(args.critical_value);

	if (retval == CMD_OK) {
		gui_iface.execute_idle_sync(stack_stop_thread, NULL);
		bgnoise_async(&args.result, TRUE);
		// preparing the output filename
		// needs to be done after stack is completed to have
		// stack-specific keywords available for parsing if needed
		long maxpath = get_pathmax();
		if (!arg->result_file) {
			char filename[maxpath];
			char *suffix = g_str_has_suffix(seq->seqname, "_") ||
				g_str_has_suffix(seq->seqname, "-") ? "" : "_";
			snprintf(filename, maxpath - 1, "%s%sstacked%s", seq->seqname, suffix, com.pref.ext);
			arg->result_file = g_strdup(filename);
		} else { // the name is to be parsed (including folder creation if required)
			int status = PATHPARSE_ERR_OK;
			gchar *expression = g_strdup(arg->result_file);
			gchar *parsedname = update_header_and_parse(&args.result, expression, PATHPARSE_MODE_WRITE_NOFAIL, TRUE, &status);
			char filename[maxpath];
			if (!parsedname || parsedname[0] == '\0') { // we cannot handout a NULL filename
				snprintf(filename, maxpath - 1, "unknown");
			} else {
				snprintf(filename, maxpath - 1, "%s", parsedname);
			}
			g_free(arg->result_file);
			arg->result_file = g_strdup(filename);
			g_free(parsedname);
			g_free(expression);
		}
		/* Make sure path exists */
		gchar *dirname = g_path_get_dirname(arg->result_file);
		if (siril_mkdir_with_parents(dirname, 0755) < 0) {
			g_free(dirname);
			retval = CMD_GENERIC_ERROR;
		}
		g_free(dirname);
		if (savefits_unrelated(arg->result_file, &args.result)) {
			siril_log_error(_("Could not save the stacking result %s\n"), arg->result_file);
			retval = CMD_GENERIC_ERROR;
		}
		else ++arg->number_of_loaded_sequences;

		if (args.create_rejmaps) {
			siril_log_message(_("Saving rejection maps\n"));
			if (args.merge_lowhigh_rejmaps) {
				char new_ext[30];
				sprintf(new_ext, "_low+high_rejmap%s", com.pref.ext);
				gchar *low_filename = replace_ext(arg->result_file, new_ext);
				soper_unscaled_div_ushort_to_float(args.rejmap_low, args.nb_images_to_stack);
				describe_stack_for_history(&args, &args.rejmap_low->history, TRUE, FALSE);
				savefits_unrelated(low_filename, args.rejmap_low);
				g_free(low_filename);
			} else {
				char new_ext[30];
				sprintf(new_ext, "_low_rejmap%s", com.pref.ext);
				gchar *low_filename = replace_ext(arg->result_file, new_ext);
				soper_unscaled_div_ushort_to_float(args.rejmap_low, args.nb_images_to_stack);
				describe_stack_for_history(&args, &args.rejmap_low->history, TRUE, TRUE);
				savefits_unrelated(low_filename, args.rejmap_low);
				g_free(low_filename);

				sprintf(new_ext, "_high_rejmap%s", com.pref.ext);
				gchar *high_filename = replace_ext(arg->result_file, new_ext);
				soper_unscaled_div_ushort_to_float(args.rejmap_high, args.nb_images_to_stack);
				describe_stack_for_history(&args, &args.rejmap_low->history, TRUE, FALSE);
				savefits_unrelated(high_filename, args.rejmap_high);
				g_free(high_filename);
			}
		}

		bgnoise_await();
	} else {
		siril_log_error(_("Stacking failed, please check the log to fix your issue.\n"));
	}

	free_sequence(seq, TRUE);
	clearfits(&args.result);
	if (args.create_rejmaps) {
		clearfits(args.rejmap_low);
		free(args.rejmap_low);
		if (!args.merge_lowhigh_rejmaps) {
			clearfits(args.rejmap_high);
			free(args.rejmap_high);
		}
	}
	return retval;
}

static gpointer stackall_worker(gpointer garg) {
	GDir *dir;
	GError *error = NULL;
	const gchar *file;
	struct timeval t_end;
	struct stacking_configuration *arg = (struct stacking_configuration *)garg;
	gboolean was_in_script = com.script;
	com.script = TRUE;
	const script_kind_t kind = processing_set_script_kind(COMMAND_SCRIPT);

	siril_log_message(_("Looking for sequences in current working directory...\n"));
	if (check_seq() || (dir = g_dir_open(com.wd, 0, &error)) == NULL) {
		siril_log_error(_("Error while searching sequences or opening the directory.\n"));
		if (error) {
			fprintf(stderr, "stackall: %s\n", error->message);
			g_clear_error(&error);
		}
		com.script = was_in_script;
		processing_set_script_kind(kind);
		siril_add_idle(end_generic, NULL);
		return NULL;
	}

	siril_log_message(_("Starting stacking of found sequences...\n"));
	while ((file = g_dir_read_name(dir)) != NULL) {
		if (g_str_has_suffix(file, ".seq")) {
			arg->seqfile = strdup(file);
			stack_one_seq(arg);

			g_free(arg->result_file);
			arg->result_file = NULL;
			g_free(arg->seqfile);
		}
	}

	siril_log_message(_("Stacked %d sequences successfully.\n"), arg->number_of_loaded_sequences);
	gettimeofday(&t_end, NULL);
	show_time(arg->t_start, t_end);
	g_dir_close(dir);
	free(arg);
	com.script = was_in_script;
	processing_set_script_kind(kind);
	siril_add_idle(end_generic, NULL);
	return NULL;
}

int process_stackall(int nb) {
	struct stacking_configuration *arg;

	arg = calloc(1, sizeof(struct stacking_configuration));
	arg->norm = NO_NORM;

	// stackall { sum | min | max } [-filter-fwhm=value[%|k]] [-filter-wfwhm=value[%|k]] [-filter-round=value[%|k]] [-filter-quality=value[%|k]] [-filter-bkg=value[%|k]] [-filter-nbstars=value[%|k]] [-filter-incl[uded]]
	// stackall { med | median } [-nonorm, norm=] [-filter-incl[uded]]
	// stackall { rej | mean } sigma_low sigma_high [-nonorm, norm=] [-filter-fwhm=value[%|k]] [-filter-round=value[%|k]] [-filter-bkg=value[%|k]] [-filter-nbstars=value[%|k]] [-filter-quality=value[%|k]] [-filter-incl[uded]] [-weighted]
	if (!word[1]) {
		arg->method = stack_summing_generic;
	} else {
		int start_arg_opt = 2;
		gboolean allow_rej_options = FALSE, allow_med_options = FALSE;
		if (!strcmp(word[1], "sum")) {
			arg->method = stack_summing_generic;
		} else if (!strcmp(word[1], "max")) {
			arg->method = stack_addmax;
		} else if (!strcmp(word[1], "min")) {
			arg->method = stack_addmin;
		} else if (!strcmp(word[1], "med") || !strcmp(word[1], "median")) {
			arg->method = stack_median;
			allow_med_options = TRUE;
		} else if (!strcmp(word[1], "rej") || !strcmp(word[1], "mean")) {
			int shift = 1;
			gchar *end1, *end2;

			if (!strcmp(word[3], "p") || !strcmp(word[3], "percentile")) {
				arg->type_of_rejection = PERCENTILE;
			} else if (!strcmp(word[3], "s") || !strcmp(word[3], "sigma")) {
				arg->type_of_rejection = SIGMA;
			} else if (!strcmp(word[3], "a") || !strcmp(word[3], "mad")) {
				arg->type_of_rejection = MAD;
			} else if (!strcmp(word[3], "m") || !strcmp(word[3], "median")) {
				arg->type_of_rejection = SIGMEDIAN;
			} else if (!strcmp(word[3], "l") || !strcmp(word[3], "linear")) {
				arg->type_of_rejection = LINEARFIT;
			} else if (!strcmp(word[3], "w") || !strcmp(word[3], "winsorized")) {
				arg->type_of_rejection = WINSORIZED;
			} else if (!strcmp(word[3], "g") || !strcmp(word[3], "generalized")) {
				arg->type_of_rejection = GESDT;
			} else {
				arg->type_of_rejection = WINSORIZED;
				shift = 0;
			}
			if (!word[2 + shift] || !word[3 + shift] || (arg->sig[0] = g_ascii_strtod(word[2 + shift], &end1)) < 0.0
					|| (arg->sig[1] = g_ascii_strtod(word[3 + shift], &end2)) < 0.0 || end1 == word[2 + shift] || end2 == word[3 + shift]) {
				siril_log_error(_("The average stacking with rejection requires two extra arguments: sigma low and high.\n"));
				goto failure;
			}
			if (((arg->type_of_rejection == GESDT))
					&& (arg->sig[0] > 1.0 || (arg->sig[1] > 1.0))) {
				siril_log_error(_("Extra parameters of GESDT rejection algorithm must be between 0 and 1, default is 0.3 and 0.05.\n"));
				goto failure;
			}
			if (((arg->type_of_rejection == PERCENTILE))
					&& (arg->sig[0] > 1.0 || (arg->sig[1] > 1.0))) {
				siril_log_error(_("Extra parameters of percentile rejection algorithm must be between 0 and 1, default is 0.2 and 0.1.\n"));
				goto failure;
			}
			arg->method = stack_mean_with_rejection;
			start_arg_opt = 4 + shift;
			allow_med_options = TRUE;
			allow_rej_options = TRUE;
		}
		else {
			siril_log_error(_("Stacking method type '%s' is invalid\n"), word[2]);
			goto failure;
		}
		if (parse_stack_command_line(arg, start_arg_opt, allow_med_options, allow_rej_options, FALSE))
			goto failure;
	}

	gettimeofday(&arg->t_start, NULL);

	if (!start_in_new_thread(stackall_worker, arg)) {
		g_free(arg->seqfile);
		g_free(arg->result_file);
		free(arg);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;

failure:
	g_free(arg->result_file);
	g_free(arg->seqfile);
	free(arg);
	return CMD_ARG_ERROR;
}

static gpointer stackone_worker(gpointer garg) {
	int retval = 0;
	struct timeval t_end;
	struct stacking_configuration *arg = (struct stacking_configuration *)garg;
	gboolean was_in_script = com.script;
	com.script = TRUE;
	const script_kind_t kind = processing_set_script_kind(COMMAND_SCRIPT);

	retval = stack_one_seq(arg);

	if (retval) {
		if (retval == ST_ALLOC_ERROR) {
			siril_log_message(_("It looks like there is a memory allocation error, change memory settings and try to fix it.\n"));
		}
	} else {
		siril_log_message(_("Stacked sequence successfully.\n"));
	}

	gettimeofday(&t_end, NULL);
	show_time(arg->t_start, t_end);

	g_free(arg->result_file);
	g_free(arg->seqfile);
	free(arg);
	com.script = was_in_script;
	processing_set_script_kind(kind);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(retval);
}

int process_stackone(int nb) {
	struct stacking_configuration *arg = calloc(1, sizeof(struct stacking_configuration));
	arg->norm = NO_NORM;

	sequence *seq = load_sequence(word[1], &arg->seqfile);
	if (!seq)
		goto failure;
	free_sequence(seq, TRUE);

	// stack seqfilename { sum | min | max } [-filter-fwhm=value[%|k]] [-filter-wfwhm=value[%|k]] [-filter-round=value[%|k]] [-filter-quality=value[%|k]] [-filter-bkg=value[%|k]] [-filter-nbstars=value[%|k]] [-filter-incl[uded]] [-out=result_filename]
	// stack seqfilename { med | median } [-nonorm, norm=] [-filter-incl[uded]] [-out=result_filename]
	// stack seqfilename { rej | mean } [type_of_rejection] sigma_low sigma_high [-nonorm, norm=] [-filter-fwhm=value[%|k]] [-filter-round=value[%|k]] [-filter-quality=value[%|k]] [-filter-bkg=value[%|k]] [-filter-nbstars=value[%|k]] [-filter-incl[uded]] [-weighted] [-out=result_filename]
	if (!word[2]) {
		arg->method = stack_summing_generic;
	} else {
		int start_arg_opt = 3;
		gchar *end1, *end2;
		gboolean allow_rej_options = FALSE, allow_med_options = FALSE;
		if (!strcmp(word[2], "sum")) {
			arg->method = stack_summing_generic;
		} else if (!strcmp(word[2], "max")) {
			arg->method = stack_addmax;
		} else if (!strcmp(word[2], "min")) {
			arg->method = stack_addmin;
		} else if (!strcmp(word[2], "med") || !strcmp(word[2], "median")) {
			arg->method = stack_median;
			allow_med_options = TRUE;
		} else if (!strcmp(word[2], "rej") || !strcmp(word[2], "mean")) {
			int shift = 1, base_shift = 5;
			if (nb < 4) {
				siril_log_error(_("Missing arguments for rejection stacking.\n"));
				goto failure;
			}
			if (!strcmp(word[3], "p") || !strcmp(word[3], "percentile")) {
				arg->type_of_rejection = PERCENTILE;
			} else if (!strcmp(word[3], "s") || !strcmp(word[3], "sigma")) {
				arg->type_of_rejection = SIGMA;
			} else if (!strcmp(word[3], "a") || !strcmp(word[3], "mad")) {
				arg->type_of_rejection = MAD;
			} else if (!strcmp(word[3], "m") || !strcmp(word[3], "median")) {
				arg->type_of_rejection = SIGMEDIAN;
			} else if (!strcmp(word[3], "l") || !strcmp(word[3], "linear")) {
				arg->type_of_rejection = LINEARFIT;
			} else if (!strcmp(word[3], "w") || !strcmp(word[3], "winsorized")) {
				arg->type_of_rejection = WINSORIZED;
			} else if (!strcmp(word[3], "g") || !strcmp(word[3], "generalized")) {
				arg->type_of_rejection = GESDT;
			} else if (!strcmp(word[3], "n") || !strcmp(word[3], "none")) {
				arg->type_of_rejection = NO_REJEC;
			} else {
				arg->type_of_rejection = WINSORIZED;
				shift = 0;
			}
			if ((nb < 4 + shift + 1) || !word[3 + shift] || !word[4 + shift] ||
					!string_is_a_number(word[3 + shift]) ||
					!string_is_a_number(word[4 + shift]) ||
					(arg->sig[0] = g_ascii_strtod(word[3 + shift], &end1)) < 0.0 ||
					(arg->sig[1] = g_ascii_strtod(word[4 + shift], &end2)) < 0.0 ||
					end1 == word[3 + shift] || end2 == word[4 + shift]) {
				if (arg->type_of_rejection != NO_REJEC) {
					siril_log_error(_("The average stacking with rejection requires two extra arguments: sigma low and high.\n"));
					goto failure;
				} else {
					base_shift = 3;
				}
			}
			if (((arg->type_of_rejection == GESDT))
					&& (arg->sig[0] > 1.0 || (arg->sig[1] > 1.0))) {
				siril_log_error(_("Extra parameters of GESDT rejection algorithm must be between 0 and 1, default is 0.3 and 0.05.\n"));
				goto failure;
			}
			if (((arg->type_of_rejection == PERCENTILE))
					&& (arg->sig[0] > 1.0 || (arg->sig[1] > 1.0))) {
				siril_log_error(_("Extra parameters of percentile rejection algorithm must be between 0 and 1, default is 0.2 and 0.1.\n"));
				goto failure;
			}
			arg->method = stack_mean_with_rejection;
			start_arg_opt = base_shift + shift;
			allow_med_options = TRUE;
			allow_rej_options = TRUE;
		}
		else {
			siril_log_error(_("Stacking method type '%s' is invalid\n"), word[2]);
			goto failure;
		}
		if (parse_stack_command_line(arg, start_arg_opt, allow_med_options, allow_rej_options, TRUE))
			goto failure;
	}

	gettimeofday(&arg->t_start, NULL);

	if (!start_in_new_thread(stackone_worker, arg)) {
		g_free(arg->result_file);
		g_free(arg->seqfile);
		free(arg);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;

failure:
	g_free(arg->result_file);
	g_free(arg->seqfile);
	free(arg);
	return CMD_ARG_ERROR;
}

/* calibrate sequencename [-bias=filename|value] [-dark=filename] [-flat=filename] [-cc=dark [siglo sighi] || -cc=bpm bpmfile] [-cfa] [-debayer] [-fix_xtrans] [-equalize_cfa] [-opt[=exp]] [-prefix=] [-fitseq]
 * calibrate_single filename [-bias=filename|value] [-dark=filename] [-flat=filename] [-cc=dark [siglo sighi] || -cc=bpm bpmfile] [-cfa] [-debayer] [-fix_xtrans] [-equalize_cfa] [-opt] [-prefix=]
 */
struct preprocessing_data *parse_calibrate_args(int nb, sequence *seq) {
	int retvalue = 0;
	struct preprocessing_data *args = calloc(1, sizeof(struct preprocessing_data));
	fits reffit = { 0 };
	int bitpix;
	char *realname = NULL;
	image_type imagetype;
	if (seq) {
		if (seq->type == SEQ_SER) {
			// to be able to check allow_32bit_output. Overridden by -fitseq if required
			args->output_seqtype = SEQ_SER;
		}
		args->seq = seq;
		args->is_sequence = TRUE;
		bitpix = seq->bitpix;
		// loading the sequence reference image's metadata in case it's needed
		int image_to_load = sequence_find_refimage(seq);
		if (seq_read_frame_metadata(seq, image_to_load, &reffit)) {
			siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
			retvalue = CMD_INVALID_IMAGE;
			goto prepro_parse_end;
		}
	}
	else {
		if (stat_file(word[1], &imagetype, &realname)) {
			siril_log_error(_("Error opening image %s: file not found or not supported.\n"), word[1]);
			retvalue = CMD_FILE_NOT_FOUND;
			goto prepro_parse_end;
		}
		if (read_fits_metadata_from_path(realname, &reffit)) {
			siril_log_error(_("Could not load the image, aborting.\n"));
			retvalue = CMD_INVALID_IMAGE;
			goto prepro_parse_end;
		}
		bitpix = reffit.bitpix;
	}
	args->ppprefix = "pp_";
	args->bias_level = FLT_MAX;

	//cosmetic_correction init
	args->sigma[0] = -1.00; /* cold pixels */
	args->sigma[1] =  3.00; /* hot pixels - used if -cc=dark but not sigmas specified */
	args->use_cosmetic_correction = FALSE;// dy default, CC is not activated
	args->cc_from_dark = FALSE;
	args->bad_pixel_map_file = NULL;
	args->ignore_exclusion = FALSE;

	/* checking for options */
	for (int i = 2; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-bias=")) {
			gchar *expression = g_strdup(word[i] + 6);
			if (expression && expression[0] == '=') {
				// parsing offset level
				int offsetlevel = evaluateoffsetlevel(expression + 1, &reffit);
				if (!offsetlevel) {
					siril_log_error(_("The offset value could not be parsed from expression: %s, aborting.\n"), expression +1);
					retvalue = 1;
					g_free(expression);
					break;
				} else {
					g_free(expression);
					siril_log_message(_("Synthetic offset: Level = %d\n"), offsetlevel);
					int maxlevel = (bitpix == BYTE_IMG) ? UCHAR_MAX : USHRT_MAX;
					if ((offsetlevel > maxlevel) || (offsetlevel < -maxlevel) ) {   // not excluding all neg values here to allow defining a pedestal
						siril_log_error(_("The offset value is out of allowable bounds [-%d,%d], aborting.\n"), maxlevel, maxlevel);
						retvalue = CMD_ARG_ERROR;
						break;
					} else {
						args->bias_level = (float)offsetlevel;
						args->bias_level *= (bitpix == BYTE_IMG) ? INV_UCHAR_MAX_SINGLE : INV_USHRT_MAX_SINGLE; //converting to [0 1] to use with soper
						args->use_bias = TRUE;
					}
				}
			} else {
				g_free(expression);
				expression = NULL;
				int status;
				expression = path_parse(&reffit, word[i] + 6, PATHPARSE_MODE_READ, &status);
				if (status) {
					g_free(expression);
					retvalue = CMD_GENERIC_ERROR;
					break;
				}
				args->bias = calloc(1, sizeof(fits));
				if (!readfits_plain(expression, args->bias, !com.pref.force_16bit)) {
					args->use_bias = TRUE;
					// if input is 8b, we assume 32b master needs to be rescaled
					if ((args->bias->type == DATA_FLOAT) && (bitpix == BYTE_IMG)) {
						soper(args->bias, USHRT_MAX_SINGLE / UCHAR_MAX_SINGLE, OPER_MUL, TRUE);
					}
				} else {
					retvalue = CMD_INVALID_IMAGE;
					free(args->bias);
					g_free(expression);
					break;
				}
				g_free(expression);
			}
		} else if (g_str_has_prefix(word[i], "-dark=")) {
			args->dark = calloc(1, sizeof(fits));
			int status;
			gchar *expression = path_parse(&reffit, word[i] + 6, PATHPARSE_MODE_READ, &status);
			if (status > 0) { // negative status are warnings
				retvalue = CMD_GENERIC_ERROR;
				g_free(expression);
				free(args->dark);
				break;
			}
			if (!readfits_plain(expression, args->dark, !com.pref.force_16bit)) {
				args->use_dark = TRUE;
				// if input is 8b, we assume 32b master needs to be rescaled
				if ((args->dark->type == DATA_FLOAT) && (bitpix == BYTE_IMG)) {
					soper(args->dark, USHRT_MAX_SINGLE / UCHAR_MAX_SINGLE, OPER_MUL, TRUE);
				}
			} else {
				retvalue = CMD_INVALID_IMAGE;
				free(args->dark);
				g_free(expression);
				break;
			}
			g_free(expression);
		} else if (g_str_has_prefix(word[i], "-flat=")) {
			args->flat = calloc(1, sizeof(fits));
			int status;
			gchar *expression = path_parse(&reffit, word[i] + 6, PATHPARSE_MODE_READ, &status);
			if (status) {
				retvalue = CMD_GENERIC_ERROR;
				free(args->flat);
				g_free(expression);
				break;
			}
			if (!readfits_plain(expression, args->flat, !com.pref.force_16bit)) {
				args->use_flat = TRUE;
				// no need to deal with bitdepth conversion as flat is just a division (unlike darks which need to be on same scale)
			} else {
				retvalue = CMD_INVALID_IMAGE;
				free(args->flat);
				g_free(expression);
				break;
			}
			g_free(expression);
		} else if (g_str_has_prefix(word[i], "-prefix=")) {
			char *current = word[i], *value;
			value = current + 8;
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				retvalue = CMD_ARG_ERROR;
				break;
			}
			args->ppprefix = strdup(value);
		} else if (!strcmp(word[i], "-opt") || g_str_has_prefix(word[i], "-opt=")) {
			if (bitpix == BYTE_IMG) {
				siril_log_error(_("Dark optimization: This process cannot be applied to 8b images\n"));
				retvalue = CMD_INVALID_IMAGE;
				break;
			}
			args->use_exposure = FALSE;
			if (word[i][4] == '=') {
				char *current = word[i], *value;
				value = current + 5;
				if (value[0] == '\0' || strcmp(value, "exp")) {
					siril_log_error(_("Missing or wrong argument to %s, aborting.\n"), current);
					retvalue = CMD_ARG_ERROR;
					break;
				}
				args->use_exposure = TRUE;
			}
			args->use_dark_optim = TRUE;
		} else if (!strcmp(word[i], "-fix_xtrans")) {
			args->fix_xtrans = TRUE;
		} else if (!strcmp(word[i], "-all")) {
			args->ignore_exclusion = TRUE;
		} else if (!strcmp(word[i], "-cfa")) {
			args->is_cfa = TRUE;
		} else if (!strcmp(word[i], "-debayer")) {
			args->debayer = TRUE;
		} else if (!strcmp(word[i], "-equalize_cfa")) {
			args->equalize_cfa = TRUE;
		} else if (seq && !strcmp(word[i], "-fitseq")) {
			args->output_seqtype = SEQ_FITSEQ;
		} else if (g_str_has_prefix(word[i], "-cc=")) {
			char *current = word[i], *value;
			value = current + 4;
			args->use_cosmetic_correction = TRUE;// dy default, CC is not activated
			if (value[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), current);
				retvalue = CMD_ARG_ERROR;
				break;
			}
			if (!strcmp(value, "dark")) {
				if (!args->use_dark){
					siril_log_error(_("You must specify a masterdark with -dark= before activating this option, aborting.\n"));
					retvalue = CMD_ARG_ERROR;
					break;
				}
				args->cc_from_dark = TRUE;
				//either we use the default sigmas or we try to read the next two checking for sigma low and high
				if (i + 2 < nb) {
					gchar *end1 = NULL, *end2 = NULL;
					double sigma0 = g_ascii_strtod(word[i + 1], &end1);
					double sigma1 = g_ascii_strtod(word[i + 2], &end2);
					if (word[i + 1] && word[i + 2] && word[i + 1] != end1
							&& word[i + 2] != end2) {
						i += 2;
						args->sigma[0] = (sigma0 == 0.0) ? -1.00 : sigma0;
						args->sigma[1] = (sigma1 == 0.0) ? -1.00 : sigma1;
					}
				}
				if (args->sigma[0] > 0)
					siril_log_message(_("Cosmetic correction from masterdark: using sigma %.2lf for cold pixels.\n"), args->sigma[0]);
				else
					siril_log_message(_("Cosmetic correction from masterdark: deactivated for cold pixels.\n"));
				if (args->sigma[1] > 0)
					siril_log_message(_("Cosmetic correction from masterdark: using sigma %.2lf for hot pixels.\n"), args->sigma[1]);
				else
					siril_log_message(_("Cosmetic correction from masterdark: deactivated for hot pixels.\n"));
			} else if (!strcmp(value, "bpm")) {
				if (word[i + 1] && word[i + 1][0] != '\0') {
					args->bad_pixel_map_file = g_file_new_for_path(word[i + 1]);
					if (!check_for_cosme_file_sanity(args->bad_pixel_map_file)) {
						//g_object_unref(args->bad_pixel_map_file); // This is unreferenced in check_for_cosme_file_sanity
						args->bad_pixel_map_file = NULL;
						siril_log_error(_("Could not open file %s, aborting.\n"), word[i + 1]);
						retvalue = 1;
						break;
					} else {
						siril_log_message(_("Cosmetic correction from Bad Pixel Map: %s.\n"), word[i + 1]);
						i++;
					}
				} else {
					siril_log_error(_("You must specify a bad pixel map file with -cc=bpm option, aborting.\n"));
					retvalue = CMD_ARG_ERROR;
					break;
				}
			} else {
				siril_log_error(_("Unknown argument %s, aborting.\n"), word[i]);
				retvalue = CMD_ARG_ERROR;
				break;
			}
		}
		else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[i]);
			retvalue = CMD_ARG_ERROR;
			break;
		}
	}

prepro_parse_end:
	clearfits(&reffit);
	free(realname);
	if (retvalue) {
		clear_preprocessing_data(args);
		free(args);
		return NULL;
	}
	return args;
}

int process_calibrate(int nb) {
	if (word[1][0] == '\0')
		return CMD_ARG_ERROR;

	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}

	struct preprocessing_data *args = parse_calibrate_args(nb, seq);
	if (!args) {
		free_sequence(seq, TRUE);
		return CMD_ARG_ERROR;
	}

	siril_log_info(_("Preprocessing...\n"));
	args->autolevel = TRUE;
	args->normalisation = 1.0f;	// will be updated anyway
	args->allow_32bit_output = (args->output_seqtype == SEQ_REGULAR
			|| args->output_seqtype == SEQ_FITSEQ) && !com.pref.force_16bit;

	start_sequence_preprocessing(args);
	return CMD_OK;
}

struct calibrate_single_data {
	gchar *filename;
	struct preprocessing_data *prepro_args;
};

static gpointer calibrate_single_worker(gpointer p) {
	struct calibrate_single_data *data = (struct calibrate_single_data *)p;
	int retval = preprocess_given_image(data->filename, data->prepro_args);
	/* preprocess_given_image calls clear_preprocessing_data() internally */
	g_free(data->filename);
	free(data->prepro_args);
	free(data);
	siril_add_idle(end_generic, NULL);
	return GINT_TO_POINTER(retval);
}

int process_calibrate_single(int nb) {
	if (word[1][0] == '\0')
		return CMD_ARG_ERROR;

	struct preprocessing_data *prepro = parse_calibrate_args(nb, NULL);
	if (!prepro)
		return CMD_ARG_ERROR;

	siril_log_info(_("Preprocessing...\n"));
	prepro->autolevel = TRUE;
	prepro->normalisation = 1.0f;
	prepro->allow_32bit_output = !com.pref.force_16bit;

	struct calibrate_single_data *data = calloc(1, sizeof(struct calibrate_single_data));
	data->filename = g_strdup(word[1]);
	data->prepro_args = prepro;

	if (!start_in_new_thread(calibrate_single_worker, data)) {
		clear_preprocessing_data(prepro);
		free(prepro);
		g_free(data->filename);
		free(data);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_set_32bits(int nb) {
	gboolean force_16bit = word[0][3] == '1';
	g_rw_lock_writer_lock(&com.pref_rwlock);
	com.pref.force_16bit = force_16bit;
	writeinitfile();
	g_rw_lock_writer_unlock(&com.pref_rwlock);
	if (force_16bit)
		siril_log_message(_("16-bit per channel in processed images mode is active\n"));
	else siril_log_message(_("32-bit per channel in processed images mode is active\n"));
	return CMD_OK;
}

int process_set_compress(int nb) {
	if (word[1][0] != '0' && word[1][0] != '1' && word[1][0] != 'y' && word[1][0] != 'n' && word[1][1] != '\0') {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	gboolean compress = word[1][0] == '1' || word[1][0] == 'y';
	int method = 0;
	double q = 16.0, hscale= 4.0;

	if (compress) {
		gchar *comp = NULL;
		if (!word[2] || !word[3] || (!g_str_has_prefix(word[2], "-type="))) {
			// take values from pref if arguments are missing
			method = com.pref.comp.fits_method;
			q = com.pref.comp.fits_quantization;
			comp = method == RICE_COMP ? g_strdup("rice") : (method == GZIP1_COMP ? g_strdup("GZIP1") : g_strdup("GZIP2"));
		} else {
			if (!g_ascii_strncasecmp(word[2] + 6, "rice", 4)) {
				method = RICE_COMP;
				comp = g_strdup("rice");
			} else if (!g_ascii_strncasecmp(word[2] + 6, "gzip1", 5)) {
				method = GZIP1_COMP;
				comp = g_strdup("GZIP1");
			} else if (!g_ascii_strncasecmp(word[2] + 6, "gzip2", 5)) {
				method = GZIP2_COMP;
				comp = g_strdup("GZIP2");
			}
			// hcompress with mode 2 is not working in cfitsio
			// see https://gitlab.com/free-astro/siril/-/issues/696#note_932398268
			/*else if (!g_ascii_strncasecmp(word[2] + 6, "hcompress", 9)) {
				method = HCOMPRESS_COMP;
				if (!word[4]) {
					siril_log_message(_("Please specify the value of hcompress scale factor.\n"));
					g_free(comp);
					return CMD_GENERIC_ERROR;
				}
				hscale = g_ascii_strtod(word[4], NULL);
				comp = g_strdup_printf("hcompress (scale factor = %.2lf) ", hscale);
			}*/ else {
	//			siril_log_message(_("Wrong type of compression. Choices are rice, gzip1, gzip2 or hcompress\n"));
				siril_log_message(_("Wrong type of compression. Choices are rice, gzip1, gzip2\n"));
				return CMD_ARG_ERROR;
			}

			gchar *end;
			q = g_ascii_strtod(word[3], &end);
			if (end == word[3] || (q == 0.0 && (method == RICE_COMP || method == HCOMPRESS_COMP))) {
				siril_log_message(_("Quantization can only be equal to 0 for GZIP1 and GZIP2 algorithms.\n"));
				g_free(comp);

				return CMD_ARG_ERROR;
			}
		}
		siril_log_message(_("Compression enabled with the %s algorithm and a quantization value of %.2lf\n"), comp, q);
		g_free(comp);
	} else {
		siril_log_message(_("No compression enabled.\n"));
	}
	g_rw_lock_writer_lock(&com.pref_rwlock);
	com.pref.comp.fits_enabled = compress;
	com.pref.comp.fits_method = method;
	com.pref.comp.fits_quantization = q;
	com.pref.comp.fits_hcompress_scale = hscale;
	writeinitfile();
	g_rw_lock_writer_unlock(&com.pref_rwlock);
	return CMD_OK;
}

#ifdef _OPENMP
int process_set_cpu(int nb){
	int proc_in, proc_out, proc_max;
	gchar *end;

	proc_in = g_ascii_strtoull(word[1], &end, 10);
	proc_max = omp_get_num_procs();
	if (end == word[1] || proc_in > proc_max || proc_in < 1) {
		siril_log_message(_("Number of logical processors MUST be greater "
				"than 0 and lower or equal to %d.\n"), proc_max);
		return CMD_ARG_ERROR;
	}
	omp_set_num_threads(proc_in);

#pragma omp parallel
	{
		proc_out = omp_get_num_threads();
	}

	gchar *str = ngettext("Using now %d logical processor\n", "Using now %d logical processors\n", proc_out);
	str = g_strdup_printf(str, proc_out);
	siril_log_message(str);
	g_free(str);

	com.max_thread = proc_out;
	gui_iface.update_spin_cpu();

	return CMD_OK;
}
#endif

int process_set_mem(int nb) {
	gchar *end;
	double ratio = g_ascii_strtod(word[1], &end);
	if (end == word[1] || ratio < 0.05 || ratio > 4.0) {
		siril_log_message(_("The accepted range for the ratio of memory used for stacking is [0.05, 4], with values below the available memory recommended\n"));
		return CMD_ARG_ERROR;
	}
	if (ratio > 1.0) {
		siril_log_message(_("Setting the ratio of memory used for stacking above 1 will require the use of on-disk memory, which can be very slow and is not recommended (%g requested)\n"), ratio);
	}
	g_rw_lock_writer_lock(&com.pref_rwlock);
	com.pref.memory_ratio = ratio;
	com.pref.mem_mode = RATIO;
	writeinitfile();
	g_rw_lock_writer_unlock(&com.pref_rwlock);
	siril_log_message(_("Usable memory for stacking changed to %g\n"), ratio);
	return CMD_OK;
}

int process_help(int nb) {
	command *current = commands;
	if (nb == 1)
		siril_log_message(_("********* LIST OF AVAILABLE COMMANDS *********\n"));
	while (current->process) {
		if (nb == 2) {
			if (!g_ascii_strcasecmp(current->name, word[1])) {
				siril_log_message("%s\n", current->usage);
				/* the definitions are markup, where these three are special */
				GString *def = g_string_new(current->definition);
				g_string_replace(def, "&lt;", "<", 0);
				g_string_replace(def, "&gt;", ">", 0);
				g_string_replace(def, "&amp;", "&", 0);
				log_several_lines(def->str);
				g_string_free(def, TRUE);
				siril_log_message(_("Can be used in a script: %s\n"), current->scriptable ? _("YES") : _("NO"));
				break;
			}
		}
		else siril_log_message("%s\n", current->usage);
		current++;
	}
	if (nb == 1)
		siril_log_message(_("********* END OF THE LIST *********\n"));
	if (nb == 2 && !current->process)
		siril_log_error(_("Error: command %s is not available\n"), word[1]);
	return CMD_OK;
}

int process_capabilities(int nb) {
	// don't translate these strings, they must be easy to parse
	gchar *version_string = get_siril_version_string();
	siril_log_message("%s\n", version_string);
	g_free(version_string);
#ifdef _OPENMP
	siril_log_message("OpenMP available (%d %s)\n", com.max_thread,
			ngettext("processor", "processors", com.max_thread));
#else
	siril_log_message("OpenMP unavailable\n");
#endif
	siril_log_message("Detected system available memory: %d MB\n", (int)(get_available_memory() / BYTES_IN_A_MB));
	siril_log_message("Can%s create symbolic links\n", test_if_symlink_is_ok(FALSE) ? "" : "not");
#ifdef _WIN32
	int open_max = _getmaxstdio();
	if (open_max < 8192) {
		/* extend the limit to 8192 if possible
		 * 8192 is the maximum on WINDOWS */
		int ret = _setmaxstdio(8192);
		if (ret == -1) {
			/* fallback to 2048 */
			_setmaxstdio(2048);
		}
		open_max = _getmaxstdio();
	}
	siril_log_message("Can open %d files simultaneously\n", open_max);
#endif
#ifndef HAVE_CV44
	siril_log_message("OpenCV 4.2 used, shift-only registration transformation unavailable\n");
#endif
#ifdef HAVE_LIBCURL
	siril_log_message("Built with libcurl\n");
#endif
#ifdef HAVE_EXIV2
	siril_log_message("Built with exiv2\n");
#endif

	siril_log_message("Can read and write FITS files\n");
	siril_log_message("Can read and write SER files\n");
	siril_log_message("Can read and write BMP files\n");
	siril_log_message("Can read and write NetPBM files\n");
#ifdef HAVE_LIBRAW
	siril_log_message("Can read DSLR RAW files\n");
#endif
#ifdef HAVE_LIBJPEG
	siril_log_message("Can read and write JPEG files\n");
#endif
#ifdef HAVE_LIBJXL
	siril_log_message("Can read and write JPEG XL files\n");
#endif
#ifdef HAVE_LIBPNG
	siril_log_message("Can read and write PNG files\n");
#endif
#ifdef HAVE_LIBTIFF
	siril_log_message("Can read and write TIFF and Astro-TIFF files\n");
#endif
#ifdef HAVE_LIBXISF
	siril_log_message("Can read XISF files\n");
#endif
#ifdef HAVE_LIBHEIF
	siril_log_message("Can read and write HEIF and AVIF files\n");
#endif
	siril_log_message("Can read IRIS PIC files\n");
#ifdef HAVE_FFMS2
	siril_log_message("Can read films\n");
#endif
#ifdef HAVE_FFMPEG
	siril_log_message("Can export films\n");
#endif
	siril_log_message("Can export uncompressed AVI\n");
	return CMD_OK;
}

int process_exit(int nb) {
	// This GTK function is OK to call regardless of thread, as it will quit the GTK main loop
	// and hand control back to main.c and the application will terminate.
	gui_iface.quit_application();
	return CMD_OK;
}

int process_extract(int nb) {
	int Nbr_Plan, maxplan, mins;
	gchar *end;

	Nbr_Plan = g_ascii_strtoull(word[1], &end, 10);

	mins = min (gfit->rx, gfit->ry);
	maxplan = log(mins) / log(2) - 2;

	if (end == word[1] || Nbr_Plan > maxplan){
		siril_log_message(_("Wavelet: maximum number of plans for this image size is %d\n"),
				maxplan);
		return CMD_GENERIC_ERROR;
	}

	struct wavelets_filter_data *args = calloc(1, sizeof(struct wavelets_filter_data));

	args->Type = TO_PAVE_BSPLINE;
	args->Nbr_Plan = Nbr_Plan;
	args->fit = gfit;
	siril_log_message(_("Extracting wavelets (%d plans)\n"), Nbr_Plan);
	if (!start_in_new_thread(extract_plans, args)) {
		free(args);
		return CMD_ARG_ERROR;
	}

	return CMD_OK;
}

int process_reloadscripts(int nb){
	if (com.headless) {
		siril_log_error(_("Error: cannot reload script menu when running headless\n"));
		return CMD_GENERIC_ERROR;
	} else {
		gui_iface.refresh_scripts_in_thread();
	}
	return CMD_OK;
}

int process_requires(int nb) {
	version_number current_version = get_current_version_number();
	version_number required_version = get_version_number_from_string(word[1]);
	version_number expired_version = { 0 };
	int new_enough = compare_version(current_version, required_version);
	int too_new = -1;
	if (word[2]) {
		expired_version = get_version_number_from_string(word[2]);
		too_new = compare_version(current_version, expired_version);
	}
	if (new_enough < 0) {
		siril_log_error(_("A newer version (>= %lu.%lu.%lu-%s%lu) of Siril is required in order to run this script: please update your installation.\n"), required_version.major_version, required_version.minor_version, required_version.micro_version, required_version.beta_version ? _("beta"): required_version.rc_version ?_("RC"): "", required_version.patched_version);
		return CMD_GENERIC_ERROR;
	} else if (too_new >= 0) {
		siril_log_error(_("This script has been marked as obsolete for this version of Siril, please check for an update to the script.\n"));
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("OK! This script is compatible with this version of Siril.\n"));
	return CMD_OK;
}

/* boxselect and layerboxselect: the selection is always on the canvas, the
 * coordinates given and printed are those of the canvas or of the active
 * layer, whose corner is at (ox, oy) on the canvas */
static int set_or_print_selection(int nb, gboolean on_layer) {
	gint ox = 0, oy = 0;
	if (on_layer)
		flis_active_layer_offset(&ox, &oy);

	/* first case: no argument, printing current selection */
	if (nb == 1) {
		if (com.selection.w > 0 && com.selection.h > 0)
			siril_log_message(_("Current selection [x, y, w, h]: %d %d %d %d\n"),
					com.selection.x - ox, com.selection.y - oy,
					com.selection.w, com.selection.h);
		else siril_log_message(_("No current selection in image\n"));
		return CMD_OK;
	}

	/* second case: clearing the selection */
	if (nb > 1 && !strcmp(word[1], "-clear")) {
		if (nb > 2) {
			siril_log_message(_("Too many arguments to %s, use either -clear or the coordinates, not both.\n"),
					on_layer ? "layerboxselect" : "boxselect");
			return CMD_ARG_ERROR;
		}
		gui_iface.delete_selection();
		siril_log_message(_("Selected area in image was cleared\n"));
		return CMD_OK;
	}

	/* third case: setting a new selection */
	if (nb != 5) {
		siril_log_error(_("Please specify x, y, w and h, aborting\n"));
		return CMD_ARG_ERROR;
	}

	gboolean parse_error = FALSE;
	int x, y, w, h;
	char *end;
	x = g_ascii_strtoull(word[1], &end, 10);
	if (word[1] == end) parse_error = TRUE;
	y = g_ascii_strtoull(word[2], &end, 10);
	if (word[2] == end) parse_error = TRUE;
	w = g_ascii_strtoull(word[3], &end, 10);
	if (word[3] == end) parse_error = TRUE;
	h = g_ascii_strtoull(word[4], &end, 10);
	if (word[4] == end) parse_error = TRUE;
	if (parse_error || w == 0 || h == 0) {
		siril_log_error(_("Please specify x, y, w and h, aborting\n"));
		return CMD_ARG_ERROR;
	}
	const int limit_w = on_layer ? gfit->rx : flis_canvas_rx(), limit_h = on_layer ? gfit->ry : flis_canvas_ry();
	if (x < 0 || y < 0 || w < 0 || h < 0 || x >= limit_w || y >= limit_h || w > limit_w - x || h > limit_h - y) {
		siril_log_message(_("The provided coordinates are outside the dimension of the currently loaded image (%d x %d).\n"), limit_w, limit_h);
		return CMD_ARG_ERROR;
	}
	rectangle area = { x, y, w, h };
	if (on_layer && !flis_active_layer_to_canvas_rect(&area, &area))
		return CMD_ARG_ERROR;

	if (com.selection.w > 0 && com.selection.h > 0)
		siril_log_message(_("Overriding previous selection\n"));

	g_mutex_lock(&com.mutex);
	com.selection = area;
	g_mutex_unlock(&com.mutex);
	siril_log_message(_("Current selection [x, y, w, h]: %d %d %d %d\n"), area.x - ox, area.y - oy, area.w, area.h);
	if (!com.script)
		gui_iface.new_selection_zone();
	return CMD_OK;
}

int process_boxselect(int nb) {
	return set_or_print_selection(nb, FALSE);
}

int process_layerboxselect(int nb) {
	return set_or_print_selection(nb, TRUE);
}

int process_rgbalign(int nb) {
	rgb_align_method method = RGBALIGN_GLOBAL;
	gboolean method_given = FALSE;

	for (int i = 1; i < nb; i++) {
		rgb_align_method m;
		if (!g_strcmp0(word[i], "-global"))
			m = RGBALIGN_GLOBAL;
		else if (!g_strcmp0(word[i], "-psf"))
			m = RGBALIGN_PSF;
		else if (!g_strcmp0(word[i], "-dft"))
			m = RGBALIGN_DFT;
		else if (!g_strcmp0(word[i], "-kombat"))
			m = RGBALIGN_KOMBAT;
		else {
			siril_log_message(_("Invalid argument %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
		if (method_given) {
			siril_log_message(_("Only one alignment method can be given.\n"));
			return CMD_ARG_ERROR;
		}
		method = m;
		method_given = TRUE;
	}

	if (!rgb_align_prerequisites_met(method))
		return CMD_ARG_ERROR;

	if (flis_fit_lock_refuses_op(gfit, _("RGB alignment")))
		return CMD_GENERIC_ERROR;

	gchar *summary = g_strdup_printf(_("RGB alignment (%s)"), rgb_align_method_name(method));
	int retval = rgb_align_and_capture(method, summary);
	g_free(summary);
	if (retval)
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

static int rgb_extract_last_options(int next_arg, gchar **result_filename,
		const gchar *default_filename, gboolean *do_sum, gboolean has_lum,
		coloring_type_enum *coloring) {
	gchar *filename = NULL;
	*do_sum = TRUE;
	*coloring = COLORING_HSL;

	for (int i = next_arg; word[i]; i++) {
		gboolean is_coloring = FALSE;
		if (g_str_has_prefix(word[i], "-out=") && word[i][5] != '\0') {
			gchar* val = word[i] + 5;
			if (filename) g_free(filename);
			if (g_str_has_suffix(val, com.pref.ext)) {
				filename = g_strdup(val);
			} else {
				filename = g_strdup_printf("%s%s", val, com.pref.ext);
			}
		} else if (!g_strcmp0(word[i], "-nosum")) {
			*do_sum = FALSE;
		} else if (!g_strcmp0(word[i], "-hsl")) {
			*coloring = COLORING_HSL;
			is_coloring = TRUE;
		} else if (!g_strcmp0(word[i], "-hsv")) {
			*coloring = COLORING_HSV;
			is_coloring = TRUE;
		} else if (!g_strcmp0(word[i], "-lab")) {
			*coloring = COLORING_CIELAB;
			is_coloring = TRUE;
		} else {
			g_free(filename);
			siril_log_message(_("Invalid argument %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
		/* the colour space only has a meaning when a luminance is substituted */
		if (is_coloring && !has_lum) {
			g_free(filename);
			siril_log_message(_("The %s option only applies to LRGB composition, "
						"it requires a luminance image given with -lum=\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	if (filename == NULL) {
		filename = g_strdup_printf("%s%s", default_filename, com.pref.ext);
	}
	*result_filename = filename;
	return CMD_OK;
}

int process_rgbcomp(int nb) {
	fits r = { 0 }, g = { 0 }, b = { 0 };
	fits rgb = { 0 }, *rgbptr = &rgb;
	int retval = 0, next_arg;
	gboolean do_sum;
	gchar *result_filename;
	coloring_type_enum coloring;

	if (g_str_has_prefix(word[1], "-lum=")) {
		char *lum_file = word[1] + 5;
		if (nb < 3) {
			return CMD_WRONG_N_ARG;
		}

		gboolean had_an_rgb_image = FALSE;
		fits l = { 0 };
		if (readfits_plain(lum_file, &l, TRUE)) return CMD_INVALID_IMAGE;
		if (readfits_plain(word[2], &r, TRUE)) { clearfits(&l); return CMD_INVALID_IMAGE; }
		/* colors can be a single color image or 3 mono */
		if (r.naxis == 3) {
			extract_fits(&r, &g, 1, FALSE);
			extract_fits(&r, &b, 2, FALSE);
			keep_only_first_channel(&r);
			had_an_rgb_image = TRUE;
			next_arg = 3;
		} else {
			if (nb < 5) {
				return CMD_WRONG_N_ARG;
			}
			if (readfits_plain(word[3], &g, TRUE)) {
				clearfits(&l); clearfits(&r);
				return CMD_INVALID_IMAGE;
			}
			if (readfits_plain(word[4], &b, TRUE)) {
				clearfits(&l); clearfits(&r); clearfits(&g);
				return CMD_INVALID_IMAGE;
			}
			next_arg = 5;
		}

		if (l.naxes[2] != 1 || check_loaded_fits_params(&l, &r, &g, &b, NULL)) {
			clearfits(&l); clearfits(&r); clearfits(&g); clearfits(&b);
			siril_log_message(_("Image must all have the same dimensions and be monochrome\n"));
			return CMD_ARG_ERROR;
		}

		if (new_fit_image(&rgbptr, l.rx, l.ry, 3, DATA_FLOAT)) {
			clearfits(&l); clearfits(&r); clearfits(&g); clearfits(&b);
			PRINT_ALLOC_ERR;
			return CMD_ALLOC_ERROR;
		}

		/* we need to parse last parameters before merge_fits_headers_to_result */
		retval = rgb_extract_last_options(next_arg, &result_filename, "composed_lrgb",
				&do_sum, TRUE, &coloring);
		if (retval) {
			clearfits(&l); clearfits(&r); clearfits(&g); clearfits(&b); clearfits(rgbptr);
			return retval;
		}

		if (had_an_rgb_image)
			merge_fits_headers_to_result(rgbptr, do_sum, &l, &r, NULL);
		else merge_fits_headers_to_result(rgbptr, do_sum, &l, &r, &g, &b, NULL);
		rgbptr->history = g_slist_append(rgbptr->history,
				g_strdup_printf("LRGB composition (%s)", coloring_type_to_str(coloring)));

		size_t nbpix = l.naxes[0] * l.naxes[1];
		for (size_t i = 0; i < nbpix; i++) {
			gdouble rd, gd, bd;
			merge_luminance(r.fdata[i], g.fdata[i], b.fdata[i], l.fdata[i], coloring, &rd, &gd, &bd);
			/* the HSV and L*a*b* paths can send values slightly out of range */
			rgb.fpdata[RLAYER][i] = set_float_in_interval((float)rd, 0.f, 1.f);
			rgb.fpdata[GLAYER][i] = set_float_in_interval((float)gd, 0.f, 1.f);
			rgb.fpdata[BLAYER][i] = set_float_in_interval((float)bd, 0.f, 1.f);
		}
		siril_log_message(_("LRGB composition using %s\n"), coloring_type_to_str(coloring));
		clearfits(&l);
	} else {
		if (readfits_plain(word[1], &r, TRUE)) return CMD_INVALID_IMAGE;
		if (readfits_plain(word[2], &g, TRUE)) { clearfits(&r); return CMD_INVALID_IMAGE; }
		if (readfits_plain(word[3], &b, TRUE)) { clearfits(&r); clearfits(&g); return CMD_INVALID_IMAGE; }
		if (r.naxes[2] != 1 || check_loaded_fits_params(&r, &g, &b, NULL)) {
			clearfits(&r); clearfits(&g); clearfits(&b);
			siril_log_message(_("Image must all have the same dimensions and be monochrome\n"));
			return CMD_ARG_ERROR;
		}

		if (new_fit_image(&rgbptr, r.rx, r.ry, 3, DATA_FLOAT)) {
			clearfits(&r); clearfits(&g); clearfits(&b);
			PRINT_ALLOC_ERR;
			return CMD_ALLOC_ERROR;
		}
		next_arg = 4;
		retval = rgb_extract_last_options(next_arg, &result_filename, "composed_rgb",
				&do_sum, FALSE, &coloring);
		if (retval) {
			clearfits(&r); clearfits(&g); clearfits(&b); clearfits(rgbptr);
			return retval;
		}

		merge_fits_headers_to_result(rgbptr, do_sum, &r, &g, &b, NULL);
		rgbptr->history = g_slist_append(rgbptr->history, g_strdup("RGB composition"));
		size_t nbpix = r.naxes[0] * r.naxes[1];
		for (size_t i = 0; i < nbpix; i++) {
			rgb.fpdata[RLAYER][i] = r.fdata[i];
			rgb.fpdata[GLAYER][i] = g.fdata[i];
			rgb.fpdata[BLAYER][i] = b.fdata[i];
		}
		next_arg = 4;
	}

	clearfits(&r); clearfits(&g); clearfits(&b);

	retval = savefits_unrelated(result_filename, rgbptr);
	siril_log_message(_("Successful RGB composition with metadata accumulate option %s.\n"), do_sum ? "enable" : "disabled");
	g_free(result_filename);
	clearfits(rgbptr);

	return retval ? CMD_GENERIC_ERROR : CMD_OK;
}

// used for PCC and SPCC commands
/* The local catalogue the spcc command uses, or CAT_UNDEF if it must use the
 * remote one of the same release, which the worker thread chooses (see
 * spcc_resolve_remote_catalogue()) because that may block on the network.
 * automatic: no -catalog= given: local if there is one, else remote.
 * local / release: from -catalog={local}gaia{dr3|dr4}, release 0 meaning any.
 * When both releases are available DR4 is used. A local request falls back to
 * the remote catalogue of the same release. */
static siril_cat_index spcc_command_local_catalogue(gboolean automatic, gboolean local, int release) {
	const char *relname = release == SPCC_RELEASE_DR3 ? "Gaia DR3" : release == SPCC_RELEASE_DR4 ? "Gaia DR4" : "Gaia";
	siril_cat_index cat = CAT_UNDEF;
	if (automatic || local) {
		cat = spcc_catalogue_for(TRUE, release);
		if (cat != CAT_UNDEF)
			return cat;
		if (local) {
			if (spcc_local_catalogue_releases())
				siril_log_warning(_("The local photometric catalogue is not %s, trying the remote catalogue\n"), relname);
			else
				siril_log_warning(_("No local photometric catalogue is available, trying the remote catalogue\n"));
		}
	}
	return CAT_UNDEF;
}

static gboolean is_in_spcc_list(GList *list, int position) {
	return position >= 0 && g_list_nth(list, position);
}

static int do_pcc(int nb, gboolean spectro) {
	if (!has_wcs(gfit)) {
		siril_log_error(_("This command only works on plate solved images\n"));
		return CMD_FOR_PLATE_SOLVED;
	}
	siril_cat_index cat = CAT_AUTO;
	gboolean spcc_local = FALSE;	/* spcc -catalog= source and release */
	int spcc_release = 0;
	double mag_offset = 0.0, target_mag = -1.0;
	gchar *monosensor = NULL, *oscsensor = NULL, *rfilter = NULL, *gfilter = NULL, *bfilter = NULL, *oscfilter = NULL, *osclpf = NULL, *whiteref = NULL;
	gchar **spcc_strings_to_free[8] = { &oscsensor, &oscfilter, &osclpf, &monosensor, &rfilter, &gfilter, &bfilter, &whiteref };
	int mono_or_osc = com.pref.spcc.is_mono == 1 ? -1 : 1;
	int dslr; // for SPCC
	gboolean nb_mode = FALSE; // for SPCC
	double wl[3] = { -1.0 , -1.0, -1.0}; // for SPCC
	double bw[3] = { -1.0 , -1.0, -1.0}; // for SPCC
	double t0 = -2.8, t1 = 2.0; // background correction tolerance

	gboolean atmos = FALSE, slp = TRUE, slp_flag = FALSE;
	double pressure = 1013.25; // standard atmosphere
	double obsheight = gfit->keywords.siteelev != DEFAULT_DOUBLE_VALUE ? gfit->keywords.siteelev : 10.0;
	gboolean local_kstars = local_kstars_available();
	gboolean local_gaia = local_gaia_available();
	int next_arg = 1;

	while (nb > next_arg && word[next_arg]) {
		if (g_str_has_prefix(word[next_arg], "-bgtol=")) {
			char *arg = word[next_arg] + 7;
			gchar *end;
			t0 = g_ascii_strtod(arg, &end);
			gchar *arg2 = end + 1;
			t1 = g_ascii_strtod(arg2, &end);
			if (end == arg || end == arg2 || t0 < 0.1 || t0 > 10.0 || t1 < 0.1 || t1 > 10.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				return CMD_ARG_ERROR;
			}
			t0 = 0.0 - t0;
		} else if (g_str_has_prefix(word[next_arg], "-limitmag=")) {
			char *arg = word[next_arg] + 10;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				return CMD_ARG_ERROR;
			}
			if (arg[0] == '-' || arg[0] == '+')
				mag_offset = value;
			else target_mag = value;
		} else if (g_str_has_prefix(word[next_arg], "-catalog=")) {
			if (!spectro) {
				char *arg = word[next_arg] + 9;
				if (!g_strcmp0(arg, "nomad"))
					cat = local_kstars ? CAT_LOCAL_KSTARS : CAT_NOMAD;
				else if (!g_strcmp0(arg, "gaia"))
					cat = CAT_GAIADR3;
				else if (!g_strcmp0(arg, "localgaia")) {
					cat = local_gaia ? CAT_LOCAL_GAIA_ASTRO : CAT_GAIADR3;
					if (cat == CAT_GAIADR3) {
						siril_log_warning(_("Local Gaia catalog is unavailable, reverting to online Gaia catalog via Vizier\n"));
					}
				}
				else if (!g_strcmp0(arg, "apass"))
					cat = CAT_APASS;
				else {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
					for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
					return CMD_ARG_ERROR;
				}
			} else {
				/* {local}gaia{dr3|dr4}: source and optional release; resolved
				 * against what is actually available after argument parsing */
				char *arg = word[next_arg] + 9;
				spcc_local = g_str_has_prefix(arg, "local");
				if (spcc_local)
					arg += 5;
				if (!g_strcmp0(arg, "gaia"))
					spcc_release = 0;
				else if (!g_strcmp0(arg, "gaiadr3"))
					spcc_release = SPCC_RELEASE_DR3;
				else if (!g_strcmp0(arg, "gaiadr4"))
					spcc_release = SPCC_RELEASE_DR4;
				else {
					arg = NULL;
				}
				if (arg)
					cat = CAT_UNDEF;	/* marks "spcc catalogue requested" */
				else {
					siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
					for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
					return CMD_ARG_ERROR;
				}
			}
		} else if (spectro && !g_strcmp0(word[next_arg], "-narrowband")) {
			nb_mode = TRUE;
		} else if (spectro && g_str_has_prefix(word[next_arg], "-rwl=")) {
			char *arg = word[next_arg] + 5;
			wl[RLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-gwl=")) {
			char *arg = word[next_arg] + 5;
			wl[GLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-bwl=")) {
			char *arg = word[next_arg] + 5;
			wl[BLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-rbw=")) {
			char *arg = word[next_arg] + 5;
			bw[RLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-gbw=")) {
			char *arg = word[next_arg] + 5;
			bw[GLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-bbw=")) {
			char *arg = word[next_arg] + 5;
			bw[BLAYER] = g_ascii_strtod(arg, NULL);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-monosensor=")) {
			char *arg = word[next_arg] + 12;
			if (monosensor) g_free(monosensor);
			monosensor = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-oscsensor=")) {
			char *arg = word[next_arg] + 11;
			if (oscsensor) g_free(oscsensor);
			oscsensor = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-rfilter=")) {
			char *arg = word[next_arg] + 9;
			if (rfilter) g_free(rfilter);
			rfilter = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-gfilter=")) {
			char *arg = word[next_arg] + 9;
			if (gfilter) g_free(gfilter);
			gfilter = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-bfilter=")) {
			char *arg = word[next_arg] + 9;
			if (bfilter) g_free(bfilter);
			bfilter = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-oscfilter=")) {
			char *arg = word[next_arg] + 11;
			if (oscfilter) g_free(oscfilter);
			oscfilter = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-osclpf=")) {
			char *arg = word[next_arg] + 8;
			if (osclpf) g_free(osclpf);
			osclpf = g_strdup(arg);
		} else if (spectro && g_str_has_prefix(word[next_arg], "-whiteref=")) {
			char *arg = word[next_arg] + 10;
			if (whiteref) g_free(whiteref);
			whiteref = g_strdup(arg);
		} else if (spectro && !g_strcmp0(word[next_arg], "-atmos")) {
			atmos = TRUE;
		} else if (spectro && !g_strcmp0(word[next_arg], "-slp")) {
			slp_flag = TRUE;	/* the value of -pressure= is at sea level */
		} else if (spectro && g_str_has_prefix(word[next_arg], "-obsheight=")) {
			char *arg = word[next_arg] + 11, *end;
			obsheight = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				return CMD_ARG_ERROR;
			}
		} else if (spectro && (g_str_has_prefix(word[next_arg], "-pressure=") || g_str_has_prefix(word[next_arg], "-slp="))) {
			char *arg = strchr(word[next_arg], '=') + 1, *end;
			slp = word[next_arg][1] == 's';
			pressure = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				return CMD_ARG_ERROR;
			}
		} else {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
			for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
			return CMD_ARG_ERROR;
		}
		next_arg++;
	}

	if (gfit->keywords.wcslib->lin.dispre == NULL) {
		siril_log_message(_("Found linear plate solve data, you may need to solve your image with distortions to ensure correct calibration of stars near image corners.\n"));
	}

	if (spectro && nb_mode) {
		wl[RLAYER] = wl[RLAYER] < 0.0 ? com.pref.spcc.red_wl : wl[RLAYER];
		wl[GLAYER] = wl[GLAYER] < 0.0 ? com.pref.spcc.green_wl : wl[GLAYER];
		wl[BLAYER] = wl[BLAYER] < 0.0 ? com.pref.spcc.blue_wl : wl[BLAYER];
		bw[RLAYER] = bw[RLAYER] < 0.0 ? com.pref.spcc.red_bw : bw[RLAYER];
		bw[GLAYER] = bw[GLAYER] < 0.0 ? com.pref.spcc.green_bw : bw[GLAYER];
		bw[BLAYER] = bw[BLAYER] < 0.0 ? com.pref.spcc.blue_bw : bw[BLAYER];
		if (wl[RLAYER] < 380.0 || wl[RLAYER] > 700.0 || wl[GLAYER] < 380.0 || wl[GLAYER] > 700.0 || wl[BLAYER] < 380.0 || wl[BLAYER] > 700.0) {
		siril_log_message(_("NB wavelength out of range (must be 380 <= wl <= 700)\n"));
			for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
			return CMD_ARG_ERROR;
		}
		if (bw[RLAYER] < 1.0 || bw[RLAYER] > 40.0 || bw[GLAYER] < 1.0 || bw[GLAYER] > 40.0 || bw[BLAYER] < 1.0 || bw[BLAYER] > 40.0) {
			siril_log_message(_("NB bandwidth out of range (must be 1.0 <= wl <= 40.0)\n"));
			for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
			return CMD_ARG_ERROR;
		}
	}

	if (!spectro && cat == CAT_AUTO) {
		cat = local_kstars ? CAT_LOCAL_KSTARS : CAT_NOMAD;
	} else if (spectro) {
		/* CAT_UNDEF: remote, chosen by the worker thread */
		cat = spcc_command_local_catalogue(cat == CAT_AUTO, spcc_local, spcc_release);
	}
	if (!spectro && local_kstars && cat != CAT_LOCAL_KSTARS) {
		siril_log_warning(_("Using remote %s instead of local NOMAD catalogue\n"), catalog_to_str(cat));
		local_kstars = FALSE;
	}

	struct photometric_cc_data *pcc_args = NULL;	// filled only if pcc_command

	pcc_args = calloc(1, sizeof(struct photometric_cc_data));
	pcc_args->fit = gfit;
	pcc_args->bg_auto = TRUE;
	pcc_args->spcc = spectro;
	pcc_args->t0 = t0;
	pcc_args->t1 = t1;
	if (spectro) {
		load_spcc_metadata_if_needed();	/* before the names are looked up */
		pcc_args->nb_mode = nb_mode;
		if (nb_mode) {
			memcpy(&pcc_args->nb_center, wl, sizeof(double[3]));
			memcpy(&pcc_args->nb_bandwidth, bw, sizeof(double[3]));
		}
		pcc_args->atmos_corr = atmos;
		pcc_args->atmos_obs_height = obsheight;
		pcc_args->atmos_pressure = pressure;
		pcc_args->atmos_pressure_is_slp = slp || slp_flag;
		if (oscsensor || (!monosensor && mono_or_osc == 1)) {
			pcc_args->selected_sensor_osc = get_favourite_oscsensor(com.spcc_data.osc_sensors, oscsensor ? oscsensor : com.pref.spcc.oscsensorpref);
			GList *osc = g_list_nth(com.spcc_data.osc_sensors, pcc_args->selected_sensor_osc);
			if (osc) {
				osc_sensor *oscsensor = (osc_sensor*) osc->data;
				dslr = oscsensor->channel[0].is_dslr;
			} else {
				dslr = com.pref.spcc.is_dslr;
			}
			pcc_args->is_dslr = dslr == 1 ? TRUE : dslr == -1 ? FALSE : com.pref.spcc.is_dslr;
			pcc_args->selected_filter_osc = get_favourite_spccobject(com.spcc_data.osc_filters, oscfilter ? oscfilter : com.pref.spcc.oscfilterpref ? com.pref.spcc.oscfilterpref : "No filter");
			pcc_args->selected_filter_lpf = get_favourite_spccobject(com.spcc_data.osc_lpf, osclpf ? osclpf : com.pref.spcc.lpfpref ? com.pref.spcc.lpfpref : "Full spectrum");
			/* narrowband mode does not use the filters, but the LPF */
			if (!osc || (!nb_mode && !is_in_spcc_list(com.spcc_data.osc_filters, pcc_args->selected_filter_osc)) ||
					(pcc_args->is_dslr && !is_in_spcc_list(com.spcc_data.osc_lpf, pcc_args->selected_filter_lpf))) {
				siril_log_message(_("Either the sensor or a filter / LPF was not specified as argument or guessable from previous use. Ensure all necessary data is set.\n"));
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				free(pcc_args);
				return CMD_ARG_ERROR;
			}
			pcc_args->spcc_mono_sensor = FALSE;
			if (dslr)
				siril_log_message(_("SPCC will use OSC sensor \"%s\", filter \"%s\" and DSLR LPF \"%s\"\n"), oscsensor ? oscsensor : com.pref.spcc.oscsensorpref, oscfilter ? oscfilter : com.pref.spcc.oscfilterpref ? com.pref.spcc.oscfilterpref : "No filter", osclpf ? osclpf : com.pref.spcc.lpfpref ? com.pref.spcc.lpfpref : "Full spectrum");
			else
				siril_log_message(_("SPCC will use OSC sensor \"%s\" and filter \"%s\"\n"), oscsensor ? oscsensor : com.pref.spcc.oscsensorpref, oscfilter ? oscfilter : com.pref.spcc.oscfilterpref ? com.pref.spcc.oscfilterpref : "No filter");
		} else {
			pcc_args->selected_sensor_m = get_favourite_spccobject(com.spcc_data.mono_sensors, monosensor ? monosensor : com.pref.spcc.monosensorpref);
			pcc_args->selected_filter_r = get_favourite_spccobject(com.spcc_data.mono_filters[0], rfilter ? rfilter : com.pref.spcc.redpref);
			pcc_args->selected_filter_g = get_favourite_spccobject(com.spcc_data.mono_filters[1], gfilter ? gfilter : com.pref.spcc.greenpref);
			pcc_args->selected_filter_b = get_favourite_spccobject(com.spcc_data.mono_filters[2], bfilter ? bfilter : com.pref.spcc.bluepref);
			if (!is_in_spcc_list(com.spcc_data.mono_sensors, pcc_args->selected_sensor_m) || (!nb_mode &&
					(!is_in_spcc_list(com.spcc_data.mono_filters[0], pcc_args->selected_filter_r) ||
					 !is_in_spcc_list(com.spcc_data.mono_filters[1], pcc_args->selected_filter_g) ||
					 !is_in_spcc_list(com.spcc_data.mono_filters[2], pcc_args->selected_filter_b)))) {
				siril_log_message(_("Either the sensor or a filter was not specified as argument or guessable from previous use. Ensure all necessary data is set.\n"));
				for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
				free(pcc_args);
				return CMD_ARG_ERROR;
			}
			pcc_args->spcc_mono_sensor = TRUE;
			siril_log_message(_("SPCC will use mono sensor \"%s\" and filters \"%s\", \"%s\" and \"%s\"\n"), monosensor ? monosensor : com.pref.spcc.monosensorpref, rfilter ? rfilter : com.pref.spcc.redpref, gfilter ? gfilter : com.pref.spcc.greenpref, bfilter ? bfilter : com.pref.spcc.bluepref);
		}
		pcc_args->selected_white_ref = get_favourite_spccobject(com.spcc_data.wb_ref, whiteref ? whiteref : "Average Spiral Galaxy");
		if (!is_in_spcc_list(com.spcc_data.wb_ref, pcc_args->selected_white_ref)) {
			siril_log_error(_("The white reference \"%s\" is not in the SPCC database\n"), whiteref ? whiteref : "Average Spiral Galaxy");
			for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }
			free(pcc_args);
			return CMD_ARG_ERROR;
		}
		pcc_args->do_plot = FALSE; // TODO: do we want to enable if from GUI?
	}
	for (int z = 0 ; z < 8 ; z++) { g_free(*spcc_strings_to_free[z]); }

	if (target_mag > -1.0) {
		pcc_args->mag_mode = LIMIT_MAG_ABSOLUTE;
		pcc_args->magnitude_arg = target_mag;
	} else if (mag_offset != 0.0) {
		pcc_args->mag_mode = LIMIT_MAG_AUTO_WITH_OFFSET;
		pcc_args->magnitude_arg = mag_offset;
	}else {
		pcc_args->mag_mode = LIMIT_MAG_AUTO;
	}

	pcc_args->catalog = cat;
	pcc_args->spcc_resolve_remote = spectro && cat == CAT_UNDEF;
	pcc_args->spcc_release = spcc_release;

	pcc_args->destroy_fn = free_photometric_cc_data;

	struct generic_img_args *img_args = calloc(1, sizeof(struct generic_img_args));
	img_args->fit = gfit;
	img_args->op = &op_desc_photometric_cc;
	img_args->description = spectro ? _("SPCC") : _("PCC");
	img_args->verbose = TRUE;
	img_args->command = TRUE;
	img_args->command_updates_gfit = TRUE;
	img_args->user = pcc_args;
	if (!start_in_new_thread(generic_image_worker, img_args)) {
		free_generic_img_args(img_args);
		return CMD_GENERIC_ERROR;
	}

	return CMD_OK;
}

int process_pcc(int nb) {
	return do_pcc(nb, FALSE);
}

int process_spcc(int nb) {
	/* the mirror list is fetched by the worker thread, if the remote
	 * catalogue is needed */
	return do_pcc(nb, TRUE);
}

// used for platesolve and seqplatesolve commands
int process_platesolve(int nb) {
	gboolean noflip = FALSE, force = FALSE, downsample = FALSE, autocrop = TRUE, nocache = FALSE,
		asnet_blind_pos = FALSE, asnet_blind_res = FALSE, noreg = FALSE;
	gboolean forced_metadata[3] = { 0 }; // used for sequences in the image hook, for center, pixel and focal
	SirilWorldCS *target_coords = NULL;
	double forced_focal = -1.0, forced_pixsize = -1.0;
	double mag_offset = 0.0, target_mag = -1.0, searchradius = com.pref.astrometry.radius_degrees;
	int order = com.pref.astrometry.sip_correction_order; // we default to the pref value
	siril_cat_index cat = CAT_AUTO;
	gboolean seqps = word[0][0] == 's';
	sequence *seq = NULL;
	platesolve_solver solver = SOLVER_SIRIL;
	gchar *distofilename = NULL;
	cmd_errors retval = CMD_OK;
	struct astrometry_data *args = NULL;

	int next_arg = 1;
	if (seqps) {
		if (!(seq = load_sequence(word[1], NULL)))
			return CMD_SEQUENCE_NOT_FOUND;
		if (seq->type == SEQ_SER) {
			siril_log_warning(_("SER cannot contain WCS info, plate solving will export to FITS cube format\n"));
		}
		next_arg++;
		if (check_seq_is_comseq(seq)) {
			free_sequence(seq, TRUE);
			seq = &com.seq;
		}
	} else {
		force = !has_wcs(gfit);
	}

	// check if we have target_coords
	if (nb > next_arg && (word[next_arg][0] != '-' || (word[next_arg][1] >= '0' && word[next_arg][1] <= '9'))) {
		char *sep = strchr(word[next_arg], ',');
		if (!sep) {
			if (nb == 2) {
				siril_log_message(_("Could not parse target coordinates\n"));
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			target_coords = siril_world_cs_new_from_objct_ra_dec(word[next_arg], word[next_arg+1]);
			next_arg += 2;
		}
		else {
			*sep++ = '\0';
			target_coords = siril_world_cs_new_from_objct_ra_dec(word[next_arg], sep);
			next_arg++;
		}
		if (!target_coords) {
			siril_log_message(_("Could not parse target coordinates\n"));
			retval = CMD_ARG_ERROR;
			goto clean_and_exit_platesolve;
		}
		forced_metadata[FORCED_CENTER] = TRUE;
	}

	while (nb > next_arg && word[next_arg]) {
		if (!strcmp(word[next_arg], "-noflip"))
			noflip = TRUE;
		else if (!strcmp(word[next_arg], "-nocrop"))
			autocrop = FALSE;
		else if (!strcmp(word[next_arg], "-force"))
			force = TRUE;
		else if (!strcmp(word[next_arg], "-downscale"))
			downsample = TRUE;
		else if (!strcmp(word[next_arg], "-nocache"))
			nocache = TRUE;
		else if (!strcmp(word[next_arg], "-noreg"))
			noreg = TRUE;
		else if (!strcmp(word[next_arg], "-blindpos"))
			asnet_blind_pos = TRUE;
		else if (!strcmp(word[next_arg], "-blindres"))
			asnet_blind_res = TRUE;
		else if (g_str_has_prefix(word[next_arg], "-focal=")) {
			char *arg = word[next_arg] + 7;
			gchar *end;
			forced_focal = g_ascii_strtod(arg, &end);
			if (end == arg || forced_focal <= 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			forced_metadata[FORCED_FOCAL] = TRUE;
		}
		else if (g_str_has_prefix(word[next_arg], "-pixelsize=")) {
			char *arg = word[next_arg] + 11;
			gchar *end;
			forced_pixsize = g_ascii_strtod(arg, &end);
			if (end == arg || forced_pixsize <= 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			forced_metadata[FORCED_PIXEL] = TRUE;
		}
		else if (g_str_has_prefix(word[next_arg], "-limitmag=")) {
			char *arg = word[next_arg] + 10;
			gchar *end;
			double value;
			value = g_ascii_strtod(arg, &end);
			if (end == arg) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			if (arg[0] == '-' || arg[0] == '+')
				mag_offset = value;
			else target_mag = value;
		}
		else if (g_str_has_prefix(word[next_arg], "-order=")) {
			char *arg = word[next_arg] + 7;
			gchar *end;
			int value = g_ascii_strtoull(arg, &end, 10);
			if (end == arg || value < 1 || value > 5) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			order = value;
		}
		else if (g_str_has_prefix(word[next_arg], "-radius=")) {
			char *arg = word[next_arg] + 8;
			gchar *end;
			searchradius = g_ascii_strtod(arg, &end);
			if (end == arg || searchradius < 0.0 || searchradius > 30.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
		}
		else if (g_str_has_prefix(word[next_arg], "-catalog=")) {
			char *arg = word[next_arg] + 9;
			if (!g_strcmp0(arg, "tycho2"))
				cat = CAT_TYCHO2;
			else if (!g_strcmp0(arg, "nomad"))
				cat = CAT_NOMAD;
			else if (!g_strcmp0(arg, "gaia"))
				cat = CAT_GAIADR3;
			else if (!g_strcmp0(arg, "localgaia")) {
				if (local_gaia_available())
					cat = CAT_LOCAL_GAIA_ASTRO;
				else {
					cat = CAT_GAIADR3;
					siril_log_warning(_("Local Gaia catalog is unavailable, reverting to online Gaia catalog via Vizier\n"));
				}
			}
			else if (!g_strcmp0(arg, "ppmxl"))
				cat = CAT_PPMXL;
			else if (!g_strcmp0(arg, "bsc"))
				cat = CAT_BSC;
			else if (!g_strcmp0(arg, "apass"))
				cat = CAT_APASS;
			else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
		}
		else if (g_str_has_prefix(word[next_arg], "-disto=")) {
			gchar *arg  = word[next_arg] + 7;
			if (arg[0] == '\0') {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[next_arg]);
				retval = CMD_ARG_ERROR;
				goto clean_and_exit_platesolve;
			}
			if (distofilename)
				g_free(distofilename); // in case -disto= is passed twice, don't leak distofilename
			distofilename = g_strdup(arg);
		}
		else if (!g_ascii_strcasecmp(word[next_arg], "-localasnet")) {
			if (cat != CAT_AUTO)
				siril_log_message(_("Specifying a catalog has no effect for astrometry.net solving\n"));
			solver = SOLVER_LOCALASNET;
		} else {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
			retval = CMD_ARG_ERROR;
			goto clean_and_exit_platesolve;
		}
		next_arg++;
	}

	if (!seqps && !force) {
		siril_log_message(_("Image is already plate solved. Nothing will be done.\n"));
		goto clean_and_exit_platesolve; // not an arror, retval is CMD_OK
	}

	if (solver == SOLVER_LOCALASNET && !asnet_is_available()) {
		siril_log_error(_("The local astrometry.net solver was not found, aborting. Please check the settings.\n"));
		retval = CMD_GENERIC_ERROR;
		goto clean_and_exit_platesolve;
	}

	fits reffit = { 0 };
	fits *preffit = &reffit;
	if (seqps) {
		int image_to_load = sequence_find_refimage(seq);
		seq->reference_image = sequence_find_refimage(seq);
		if (seq_read_frame_metadata(seq, image_to_load, preffit)) {
			siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
			retval = CMD_SEQUENCE_NOT_FOUND;
			goto clean_and_exit_platesolve;
		}
	} else
		preffit = gfit;

	if (solver == SOLVER_SIRIL) {
		if (asnet_blind_pos) {
			siril_log_warning(_("Siril internal solver cannot be set blind in %s\n"), _("position"));
			asnet_blind_pos = FALSE;
		}
		if (asnet_blind_res) {
			siril_log_warning(_("Siril internal solver cannot be set blind in %s\n"), _("resolution"));
			asnet_blind_res = FALSE;
		}
	}

	if (!target_coords) {
		target_coords = get_eqs_from_header(preffit);
		if (solver != SOLVER_LOCALASNET && !target_coords) {
			siril_log_error(_("Cannot plate solve, no target coordinates passed and image header doesn't contain any either\n"));
			if (seqps)
				clearfits(preffit);
			retval = CMD_INVALID_IMAGE;
			goto clean_and_exit_platesolve;
		}
		if (target_coords) {
			siril_log_message(_("Using target coordinate from image header: %f, %f\n"),
			siril_world_cs_get_alpha(target_coords),
			siril_world_cs_get_delta(target_coords));
		} else {
			asnet_blind_pos = TRUE;
		}
	}
	if (target_coords && asnet_blind_pos) {
		if (forced_metadata[FORCED_CENTER]) {
			siril_log_warning(_("%s is ignored when using local astrometry.net blind in %s\n"), _("Center position"), _("position"));
			forced_metadata[FORCED_CENTER] = FALSE;
		}
		siril_world_cs_unref(target_coords);
		target_coords = NULL;
	}
	gboolean iscfa = preffit->keywords.bayer_pattern[0] != '\0';

	// we are now ready to fill the structure
	args = calloc(1, sizeof(struct astrometry_data));

	if (asnet_blind_res) {
		if (forced_metadata[FORCED_PIXEL]) {
			siril_log_warning(_("%s is ignored when using local astrometry.net blind in %s\n"), _("Pixel size"), _("resolution"));
			forced_metadata[FORCED_PIXEL] = FALSE;
		}
		args->pixel_size = 0.;
	} else if (forced_pixsize > 0.0) {
		args->pixel_size = forced_pixsize;
		siril_log_message(_("Using provided pixel size: %.2f\n"), args->pixel_size);
	} else {
		args->pixel_size = max(preffit->keywords.pixel_size_x, preffit->keywords.pixel_size_y);
		if (args->pixel_size <= 0.0) {
			args->pixel_size = com.pref.starfinder_conf.pixel_size_x;
			if (args->pixel_size <= 0.0) {
				siril_log_error(_("Pixel size not found in image or in settings, cannot proceed\n"));
				if (seqps)
					clearfits(preffit);
				retval = CMD_INVALID_IMAGE;
				goto clean_and_exit_platesolve;
			}
			siril_log_message(_("Using pixel size from preferences: %.2f\n"), args->pixel_size);
		}
		else siril_log_message(_("Using pixel size from image: %.2f\n"), args->pixel_size);
	}

	if (asnet_blind_res) {
		if (forced_metadata[FORCED_FOCAL]) {
			siril_log_warning(_("%s is ignored when using local astrometry.net blind in %s\n"), _("Focal length"), _("resolution"));
			forced_metadata[FORCED_FOCAL] = FALSE;
		}
		args->focal_length = 0.;
	} else if (forced_focal > 0.0) {
		args->focal_length = forced_focal;
		siril_log_message(_("Using provided focal length: %.2f\n"), args->focal_length);
	} else {
		args->focal_length = preffit->keywords.focal_length;
		if (args->focal_length <= 0.0) {
			args->focal_length = com.pref.starfinder_conf.focal_length;
			if (args->focal_length <= 0.0) {
				siril_log_error(_("Focal length not found in image or in settings, cannot proceed\n"));
				if (seqps)
					clearfits(preffit);
				retval = CMD_INVALID_IMAGE;
				goto clean_and_exit_platesolve;
			}
			siril_log_message(_("Using focal length from preferences: %.2f\n"), args->focal_length);
		}
		else siril_log_message(_("Using focal length from image: %.2f\n"), args->focal_length);
	}

	if (target_mag > -1.0) {
		if (solver != SOLVER_SIRIL)
			siril_log_message(_("Magnitude alteration arguments are useless for astrometry.net plate solving\n"));
		else {
			args->mag_mode = LIMIT_MAG_ABSOLUTE;
			args->magnitude_arg = target_mag;
		}
	} else if (mag_offset != 0.0) {
		if (solver != SOLVER_SIRIL)
			siril_log_message(_("Magnitude alteration arguments are useless for astrometry.net plate solving\n"));
		else {
			args->mag_mode = LIMIT_MAG_AUTO_WITH_OFFSET;
			args->magnitude_arg = mag_offset;
		}
	} else {
		args->mag_mode = LIMIT_MAG_AUTO;
	}

	if (seqps)
		clearfits(preffit);
	args->solver = solver;
	args->downsample = downsample;
	args->autocrop = autocrop && solver == SOLVER_SIRIL; // we don't crop fov when using asnet
	args->nocache = nocache || 
					solver == SOLVER_LOCALASNET || 
					((cat == CAT_AUTO || cat == CAT_GAIADR3 || cat == CAT_NOMAD || cat == CAT_TYCHO2) && local_catalogues_available());
	if (!searchradius && solver == SOLVER_LOCALASNET && !asnet_blind_pos) {
		args->searchradius = com.pref.astrometry.radius_degrees;
		siril_log_error(_("Cannot force null radius for localasnet if not blind solving, using default instead\n"));
	} else {
		args->searchradius = searchradius;
	}

	if (!com.script && com.selection.w > 0 && com.selection.h > 0 && (!seqps || !seq->is_variable)) {
		if (seqps) {
			args->solvearea = com.selection;
		} else if (flis_selection_on_active_layer(&args->solvearea) == SELECTION_OFF_LAYER) {
			retval = CMD_SELECTION_ERROR;
			goto clean_and_exit_platesolve;
		}
		args->autocrop = FALSE;
	}

	if (distofilename) {
		args->distofilename = distofilename;
	}
	args->force = force;
	memcpy(&args->forced_metadata, forced_metadata, 3 * sizeof(gboolean));
	if (seqps || sequence_is_loaded()) { // we are platesolving an image from a sequence or a sequence, we can't allow to flip (may be registered)
		noflip = TRUE;
		siril_log_debug("forced no flip for solving an image from a sequence\n");
	}
	if (iscfa) { // prevent flipping for bayered images
		noflip = TRUE;
		siril_log_debug("forced no flip for CFA image\n");
	}
	args->flip_image = !noflip;
	args->manual = FALSE;
	args->trans_order = order;
	if (target_coords) {
		args->cat_center = target_coords;
	}
	// catalog query parameters
	if (solver == SOLVER_SIRIL) {
		args->ref_stars = siril_catalog_new(cat);
		args->ref_stars->phot = FALSE;
		args->ref_stars->center_ra = siril_world_cs_get_alpha(target_coords);
		args->ref_stars->center_dec = siril_world_cs_get_delta(target_coords);
	} else {
		args->asnet_blind_pos = asnet_blind_pos;
		args->asnet_blind_res = asnet_blind_res;
	}

	args->for_sequence = seqps;
	args->verbose = !seqps;
	args->asnet_checked = TRUE;

	// sequence
	if (seqps) {
		args->update_reg = !noreg && !(seq->type == SEQ_FITSEQ || seq->type == SEQ_SER);
		args->sfargs = calloc(1, sizeof(struct starfinder_data));
		args->sfargs->im.from_seq = seq;
		args->sfargs->layer = -1;
		args->sfargs->keep_stars = TRUE;
		args->sfargs->save_to_file = TRUE;
		args->sfargs->max_stars_fitted = BRIGHTEST_STARS;
		start_sequence_astrometry(seq, args);
		return CMD_OK;
	}
	// single-image
	if (solver == SOLVER_LOCALASNET) { // see !432
		if (single_image_is_loaded() && com.uniq && com.uniq->filename) {
			args->filename = g_strdup(com.uniq->filename);
		} else if (sequence_is_loaded()) {
			args->filename = g_strdup_printf("%s%.5d", com.seq.seqname, com.seq.current + 1);
		} else {
			args->filename = g_strdup_printf("image");
		}
	}
	if (nde_amend_refuses_op(_("Plate solving"))) {
		retval = CMD_GENERIC_ERROR;
		goto clean_and_exit_platesolve;
	}
	args->fit = gfit;
	args->numthreads = com.max_thread;
	process_plate_solver_input(args);
	if (!start_in_new_thread(plate_solver, args)) {
		retval = CMD_GENERIC_ERROR;
		goto clean_and_exit_platesolve;
	}
	return CMD_OK;
clean_and_exit_platesolve:
	if (seq && !check_seq_is_comseq(seq))
		free_sequence(seq, TRUE);
	if (target_coords)
		siril_world_cs_unref(target_coords);
	if (args)
		free_astrometry_data(args);
	if (distofilename)
		g_free(distofilename);
	return retval;

}

static conesearch_params* parse_conesearch_args(int nb) {
	conesearch_params *params = init_conesearch_params();
	gboolean local_kstars = local_kstars_available();

	if (!has_wcs(gfit)) {
		siril_log_error(_("This command only works on plate solved images\n"));
		g_free(params->obscode);
		g_free(params);
		return NULL;
	}

	int arg_idx = 1;
	while (arg_idx < nb) {
		if (g_str_has_prefix(word[arg_idx], "-cat=")) {
			char *arg = word[arg_idx] + 5;
			if (!g_strcmp0(arg, "tycho2"))
				params->cat = CAT_TYCHO2;
			else if (!g_strcmp0(arg, "nomad"))
				params->cat = CAT_NOMAD;
			else if (!g_strcmp0(arg, "gaia"))
				params->cat = CAT_GAIADR3;
			else if (!g_strcmp0(arg, "localgaia"))
				params->cat = CAT_LOCAL_GAIA_ASTRO;
			else if (!g_strcmp0(arg, "ppmxl"))
				params->cat = CAT_PPMXL;
			else if (!g_strcmp0(arg, "bsc"))
				params->cat = CAT_BSC;
			else if (!g_strcmp0(arg, "apass"))
				params->cat = CAT_APASS;
			else if (!g_strcmp0(arg, "gcvs"))
				params->cat = CAT_GCVS;
			else if (!g_strcmp0(arg, "vsx"))
				params->cat = CAT_VSX;
			else if (!g_strcmp0(arg, "varisum"))
				params->cat = CAT_VARISUM;
			else if (!g_strcmp0(arg, "simbad"))
				params->cat = CAT_SIMBAD;
			else if (!g_strcmp0(arg, "exo"))
				params->cat = CAT_EXOPLANETARCHIVE;
			else if (!g_strcmp0(arg, "pgc"))
				params->cat = CAT_PGC;
			else if (!g_strcmp0(arg, "aavso_chart"))
				params->cat = CAT_AAVSO_CHART;
			else if (!g_strcmp0(arg, "solsys")) {
				params->cat = CAT_IMCCE;
				if (!gfit->keywords.date_obs) {
					siril_log_error(_("This option only works on images that have observation date information\n"));
					g_free(params->obscode);
					g_free(params);
					return NULL;
				}
			} else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
		} else if (g_str_has_prefix(word[arg_idx], "-obscode=")) {
			char *arg = word[arg_idx] + 9;
			if (strlen(arg) != 3) {
				siril_log_error(_("The observatory should be coded as a 3-letter word\n"));
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
			if (params->obscode)
				g_free(params->obscode);
			params->default_obscode_used = FALSE;
			params->obscode = g_strdup(arg);
		} else if (g_str_has_prefix(word[arg_idx], "-trix=")) {
			if (!local_kstars) {
				siril_log_error(_("No local catalogues found, ignoring -trix option\n"));
				continue;
			}
			gchar *end;
			int trix = (int) g_ascii_strtoull(word[arg_idx] + 6, &end, 10);
			if (trix < 0 || trix > 511) {
				siril_log_error(_("Trixel number must be between 0 and 511\n"));
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
			params->trixel = trix;
		} else if (!strcmp(word[arg_idx], "-phot")) {
			params->photometric = TRUE;
		} else if (g_str_has_prefix(word[arg_idx], "-log=")) {
			char *arg = word[arg_idx] + 5;
			if (!(g_ascii_strcasecmp(arg, "on")))
				params->display_log = BOOL_TRUE;
			else if (!(g_ascii_strcasecmp(arg, "off")))
				params->display_log = BOOL_FALSE;
			else {
				siril_log_error(_("Wrong parameter values. Log must be set to on or off, aborting.\n"));
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
		} else if (g_str_has_prefix(word[arg_idx], "-tag=")) {
			char *arg = word[arg_idx] + 5;
			if (!(g_ascii_strcasecmp(arg, "on")))
				params->display_tag = BOOL_TRUE;
			else if (!(g_ascii_strcasecmp(arg, "off")))
				params->display_tag = BOOL_FALSE;
			else {
				siril_log_error(_("Wrong parameter values. Tag must be set to on or off, aborting.\n"));
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
		} else if (g_str_has_prefix(word[arg_idx], "-out=")) {
			char *arg = word[arg_idx] + 5;
			if (arg[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[arg_idx]);
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
			params->outfilename = g_strdup(arg);
		} else if (!(g_ascii_strcasecmp(word[arg_idx], "-compare"))) {
			params->compare = TRUE;
		} else {
			gchar *end;
			params->limit_mag = g_ascii_strtod(word[arg_idx], &end);
			if (end == word[arg_idx]) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[arg_idx]);
				g_free(params->obscode);
				g_free(params);
				return NULL;
			}
		}
		arg_idx++;
	}

	if (params->cat == CAT_AUTO) {
		params->cat = (local_kstars) ? CAT_LOCAL_KSTARS : CAT_NOMAD;
		if (params->trixel >= 0 && params->cat == CAT_LOCAL_KSTARS)
			params->cat = CAT_LOCAL_TRIX;
	}

	if (params->compare && !is_star_catalogue(params->cat)) {
		siril_log_message(_("Cannot use -compare argument with non-star catalogues, ignoring.\n"));
		params->compare = FALSE;
	}

	return params;
}


int process_catquery(int nb) {
	// catquery [limit_magnitude] [-cat=] [-ra=] [-dec=] [-radius=] [-obscode=] -out=filename
	gboolean local_gaia = local_gaia_available();
	gboolean local_kstars = local_kstars_available();
	siril_cat_index cat = CAT_AUTO;
	float limit_mag = -1.0f;
	gboolean have_limit_mag = FALSE;
	double ra = 0.0, dec = 0.0, radius = 0.0;
	gboolean have_ra = FALSE, have_dec = FALSE, have_radius = FALSE;
	gchar *outfilename = NULL;
	gchar *obscode = com.pref.astrometry.default_obscode ? g_strdup(com.pref.astrometry.default_obscode) : NULL;
	gboolean default_obscode_used = obscode != NULL;

	int arg_idx = 1;
	while (arg_idx < nb) {
		if (g_str_has_prefix(word[arg_idx], "-cat=")) {
			char *arg = word[arg_idx] + 5;
			if (!g_strcmp0(arg, "tycho2"))
				cat = CAT_TYCHO2;
			else if (!g_strcmp0(arg, "nomad"))
				cat = CAT_NOMAD;
			else if (!g_strcmp0(arg, "gaia"))
				cat = CAT_GAIADR3;
			else if (!g_strcmp0(arg, "localgaia"))
				cat = CAT_LOCAL_GAIA_ASTRO;
			else if (!g_strcmp0(arg, "ppmxl"))
				cat = CAT_PPMXL;
			else if (!g_strcmp0(arg, "bsc"))
				cat = CAT_BSC;
			else if (!g_strcmp0(arg, "apass"))
				cat = CAT_APASS;
			else if (!g_strcmp0(arg, "gcvs"))
				cat = CAT_GCVS;
			else if (!g_strcmp0(arg, "vsx"))
				cat = CAT_VSX;
			else if (!g_strcmp0(arg, "varisum"))
				cat = CAT_VARISUM;
			else if (!g_strcmp0(arg, "simbad"))
				cat = CAT_SIMBAD;
			else if (!g_strcmp0(arg, "exo"))
				cat = CAT_EXOPLANETARCHIVE;
			else if (!g_strcmp0(arg, "pgc"))
				cat = CAT_PGC;
			else if (!g_strcmp0(arg, "aavso_chart"))
				cat = CAT_AAVSO_CHART;
			else if (!g_strcmp0(arg, "solsys"))
				cat = CAT_IMCCE;
			else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(word[arg_idx], "-obscode=")) {
			char *arg = word[arg_idx] + 9;
			if (strlen(arg) != 3) {
				siril_log_error(_("The observatory should be coded as a 3-letter word\n"));
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			g_free(obscode);
			obscode = g_strdup(arg);
			default_obscode_used = FALSE;
		} else if (g_str_has_prefix(word[arg_idx], "-ra=")) {
			gchar *end;
			ra = g_ascii_strtod(word[arg_idx] + 4, &end);
			if (end == word[arg_idx] + 4 || ra < 0.0 || ra >= 360.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			have_ra = TRUE;
		} else if (g_str_has_prefix(word[arg_idx], "-dec=")) {
			gchar *end;
			dec = g_ascii_strtod(word[arg_idx] + 5, &end);
			if (end == word[arg_idx] + 5 || dec < -90.0 || dec > 90.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			have_dec = TRUE;
		} else if (g_str_has_prefix(word[arg_idx], "-radius=")) {
			gchar *end;
			radius = g_ascii_strtod(word[arg_idx] + 8, &end);
			if (end == word[arg_idx] + 8 || radius <= 0.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			have_radius = TRUE;
		} else if (g_str_has_prefix(word[arg_idx], "-out=")) {
			char *arg = word[arg_idx] + 5;
			if (arg[0] == '\0') {
				siril_log_error(_("Missing argument to %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			g_free(outfilename);
			outfilename = g_strdup(arg);
		} else {
			gchar *end;
			limit_mag = g_ascii_strtod(word[arg_idx], &end);
			if (end == word[arg_idx]) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[arg_idx]);
				g_free(obscode);
				g_free(outfilename);
				return CMD_ARG_ERROR;
			}
			have_limit_mag = TRUE;
		}
		arg_idx++;
	}

	if (!outfilename)
		outfilename = g_strdup("cat.csv");

	if (have_ra != have_dec) {
		siril_log_error(_("-ra= and -dec= must be provided together, aborting.\n"));
		g_free(obscode);
		g_free(outfilename);
		return CMD_ARG_ERROR;
	}

	gboolean has_image = (single_image_is_loaded() || (sequence_is_loaded() && com.seq.current >= 0))
			&& gfit->rx > 0 && gfit->ry > 0;

	if (!have_ra && has_image &&
			(gfit->keywords.wcsdata.ra > DEFAULT_DOUBLE_VALUE || strlen(gfit->keywords.wcsdata.objctra) > 0) &&
			(gfit->keywords.wcsdata.dec > DEFAULT_DOUBLE_VALUE || strlen(gfit->keywords.wcsdata.objctdec) > 0)) {
		if (strlen(gfit->keywords.wcsdata.objctra) > 0 && strlen(gfit->keywords.wcsdata.objctdec) > 0) {
			ra = parse_hms(gfit->keywords.wcsdata.objctra);
			dec = parse_dms(gfit->keywords.wcsdata.objctdec);
		} else {
			ra = gfit->keywords.wcsdata.ra;
			dec = gfit->keywords.wcsdata.dec;
		}
		have_ra = have_dec = !isnan(ra) && !isnan(dec) && ra >= 0.0 && ra < 360.0 && dec >= -90.0 && dec <= 90.0;
	}

	if (!have_radius && has_image) {
		double resolution = get_wcs_image_resolution(gfit) * 3600.0; // arcsec/px
		if (resolution > 0.0) {
			radius = get_radius_deg(resolution, gfit->rx, gfit->ry);
			have_radius = TRUE;
		}
	}

	if (!have_ra) {
		siril_log_error(_("No RA/Dec provided and none could be determined from the loaded image, use -ra= and -dec=, aborting.\n"));
		g_free(obscode);
		g_free(outfilename);
		return CMD_ARG_ERROR;
	}
	if (!have_radius) {
		siril_log_error(_("No radius provided and none could be computed from the loaded image (needs a plate solve, or a focal length and pixel size), use -radius=, aborting.\n"));
		g_free(obscode);
		g_free(outfilename);
		return CMD_ARG_ERROR;
	}

	if (cat == CAT_AUTO)
		cat = local_gaia ? CAT_LOCAL_GAIA_ASTRO : local_kstars ? CAT_LOCAL_KSTARS : CAT_NOMAD;

	if (cat == CAT_IMCCE && !(has_image && gfit->keywords.date_obs)) {
		siril_log_error(_("The solsys catalogue requires observation date information from a loaded image, aborting.\n"));
		g_free(obscode);
		g_free(outfilename);
		return CMD_ARG_ERROR;
	}

	if (limit_mag == -1.0f) {
		if (cat == CAT_GAIADR3 || cat == CAT_LOCAL_KSTARS || cat == CAT_LOCAL_GAIA_ASTRO || cat == CAT_NOMAD) {
			limit_mag = (float) compute_mag_limit_from_position_and_fov(ra, dec, radius * 2.0, BRIGHTEST_STARS);
			have_limit_mag = TRUE;
		} else {
			siril_log_warning(_("Limit mag of -1 is only available for GAIA, KStars, and NOMAD catalogues, ignoring.\n"));
			have_limit_mag = FALSE;
		}
}
	if (!have_limit_mag)
		limit_mag = siril_catalog_get_default_limit_mag(cat);

	siril_catalogue *siril_cat = siril_catalog_new(cat);
	siril_cat->center_ra = ra;
	siril_cat->center_dec = dec;
	siril_cat->radius = radius * 60.0; // degrees to arcmin
	siril_cat->limitmag = limit_mag;
	if (cat == CAT_IMCCE) {
		siril_cat->dateobs = gfit->keywords.date_obs;
		if (obscode) {
			siril_cat->IAUcode = obscode;
			obscode = NULL;
			if (default_obscode_used)
				siril_log_message(_("Using default observatory code %s\n"), siril_cat->IAUcode);
		} else {
			siril_cat->IAUcode = g_strdup("500");
			siril_log_warning(_("Did not specify an observatory code, using geocentric by default, positions may not be accurate\n"));
		}
	}
	g_free(obscode);

	catquery_args *args = calloc(1, sizeof(catquery_args));
	if (!args) {
		siril_catalog_free(siril_cat);
		g_free(outfilename);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->siril_cat = siril_cat;
	args->outfilename = outfilename;

	if (!start_in_new_thread(catquery_worker, args)) {
		free_catquery_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_conesearch(int nb) {
	conesearch_params *params = parse_conesearch_args(nb);
	if (!params)
		return CMD_ARG_ERROR;
	return execute_conesearch(params);
}

int process_catsearch(int nb) {
	if (!has_wcs(gfit)) {
		siril_log_error(_("This command only works on plate solved images\n"));
		return CMD_FOR_PLATE_SOLVED;
	}

	sky_object_query_args *query_args = init_sky_object_query();
	query_args->fit = gfit;
	if (nb > 2) {
		query_args->name = build_string_from_words(word + 1);
	} else {
		query_args->name = g_strdup(word[1]);
	}
	// Allocate and initialize generic_img_args
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free_sky_object_query(query_args);
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_catsearch;
	args->verbose = TRUE;
	args->command = TRUE;
	/* Measurement-only: the hook writes an annotation catalogue, never the
	 * pixels.  See the makepsf sites — without this the swap path captures an
	 * opaque record and freezes the chain around a search. */
	args->skip_generic_undo = TRUE;
	args->user = query_args;

	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_findcompstars(int nb) {
	// findcompstars star_name [-narrow] [-catalog={nomad|apass}] [-dvmag=3] [-dbv=0.5] [-emag=0.03] [-out=nina_file.csv]
	if (!has_wcs(gfit)) {
		siril_log_error(_("This command only works on plate solved images\n"));
		return CMD_FOR_PLATE_SOLVED;
	}
	const char *target = word[1];
	gboolean narrow = FALSE;
	siril_cat_index used_cat = CAT_APASS;
	double delta_Vmag = 3.0, delta_BV = 0.5, emag = 0.03;
	const char *nina_file = NULL;

	int arg_idx = 2;
	while (arg_idx < nb) {
		if (!g_strcmp0(word[arg_idx], "-narrow"))
			narrow = TRUE;
		else if (g_str_has_prefix(word[arg_idx], "-catalog=")) {
			const char *cat = word[arg_idx] + 9;
			if (!g_ascii_strcasecmp(cat, "nomad"))
				used_cat = CAT_NOMAD;
			else if (!g_ascii_strcasecmp(cat, "apass"))
				used_cat = CAT_APASS;
			else {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (!g_ascii_strncasecmp(word[arg_idx], "-dvmag=", 7)) {
			const char *val = word[arg_idx] + 7;
			gchar *end;
			delta_Vmag = g_ascii_strtod(val, &end);
			if (end == val || delta_Vmag < 0.0 || delta_Vmag > 6.0) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (!g_ascii_strncasecmp(word[arg_idx], "-dbv=", 5)) {
			const char *val = word[arg_idx] + 5;
			gchar *end;
			delta_BV = g_ascii_strtod(val, &end);
			if (end == val || delta_BV < 0.0 || delta_BV > 0.7) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (!g_ascii_strncasecmp(word[arg_idx], "-emag=", 6)) {
			const char *val = word[arg_idx] + 6;
			gchar *end;
			emag = g_ascii_strtod(val, &end);
			if (end == val || emag < 0.0 || emag > 0.1) {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[arg_idx], "-out=")) {
			nina_file = word[arg_idx] + 5;
			if (nina_file[0] == '\0') {
				siril_log_error(_("Invalid argument to %s, aborting.\n"), word[arg_idx]);
				return CMD_ARG_ERROR;
			}
		}
		else {
			siril_log_message(_("Unknown option provided: %s\n"), word[arg_idx]);
			return CMD_ARG_ERROR;
		}
		arg_idx++;
	}

	struct compstars_arg *args = calloc(1, sizeof(struct compstars_arg));
	args->fit = gfit;
	args->target_name = g_strdup(target);
	args->narrow_fov = narrow;
	args->cat = used_cat;
	args->delta_Vmag = delta_Vmag;
	args->delta_BV = delta_BV;
	args->max_emag = emag;
	args->nina_file = g_strdup(nina_file);

	if (!start_in_new_thread(compstars_worker, args)) {
		g_free(args->target_name);
		g_free(args->nina_file);
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_start_ls(int nb) {
	// start_ls [-dark=filename] [-flat=filename] [-rotate] [-32bits] [-gradient_removal] [-watch_files]"
	gchar *dark_file = NULL, *flat_file = NULL;
	gboolean use_file_watcher = FALSE/*, remove_gradient = FALSE*/, shift_reg = TRUE, use_32b = FALSE;
	for (int i = 1; i < nb; i++) {
		if (!word[i])
			continue;
		if (g_str_has_prefix(word[i], "-dark="))
			dark_file = g_strdup(word[i] + 6);
		else if (g_str_has_prefix(word[i], "-flat="))
			flat_file = g_strdup(word[i] + 6);
		else if (!strcmp(word[i], "-gradient_removal")) {
			//remove_gradient = TRUE;
			siril_log_message("gradient removal in live stacking is not yet implemented\n");
			return CMD_GENERIC_ERROR;
		} else if (!strcmp(word[i], "-watch_files")) {
			//use_file_watcher = TRUE;
			siril_log_message("file watcher in headless live stacking is not yet implemented\n");
			return CMD_GENERIC_ERROR;
		} else if (!strcmp(word[i], "-rotate")) {
			shift_reg = FALSE;
		} else if (!strcmp(word[i], "-32bits")) {
			use_32b = TRUE;
		} else {
			siril_log_message(_("Unknown option provided: %s\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	return start_livestack_from_command(dark_file, flat_file, use_file_watcher/*, remove_gradient*/, shift_reg, use_32b);
}

int process_livestack(int nb) {
	// livestack filename [-out=result]
	if (!livestacking_is_started()) {
		siril_log_message(_("Live stacking needs to be initialized with the START_LS command first\n"));
		return CMD_NEED_INIT_FIRST;
	}
	if (livestacking_uses_filewatcher()) {
		siril_log_message(_("Live stacking was configured to use file watching, not this command\n"));
		return CMD_ARG_ERROR;
	}

	image_type type;
	char *filename;
	if (stat_file(word[1], &type, &filename)) {
		siril_log_error(_("Could not open file: %s\n"), word[1]);
		return CMD_INVALID_IMAGE;
	}

	livestacking_queue_file(filename);
	return CMD_NO_WAIT;
}

int process_stop_ls(int nb) {
	if (!livestacking_is_started()) {
		siril_log_message(_("Live stacking needs to be initialized with the START_LS command first\n"));
		return CMD_NEED_INIT_FIRST;
	}
	stop_live_stacking_engine();
	return CMD_OK;
}

int process_parse(int nb) {
	pathparse_mode mode = PATHPARSE_MODE_WRITE;
	if (nb == 3) {
		if (g_strcmp0(word[2], "-r")) {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[2]);
			return CMD_ARG_ERROR;
		}
		mode = PATHPARSE_MODE_READ;
	} else if (nb > 3) {
		return CMD_WRONG_N_ARG;
	}
	int status;
	gchar *expression = NULL;
	if (gfit->header) { // fits or astrotiff - do not update the header
		expression = path_parse(gfit, word[1], mode, &status);
	} else {
		expression = update_header_and_parse(gfit, word[1], mode, FALSE, &status);
	}
	siril_log_message(_("String in: %s\n"), word[1]);
	siril_log_message(_("String out: %s\n"), expression);
	g_free(expression);
	return CMD_OK;
}

static show_params* parse_show_args(int nb) {
	show_params *params = g_new0(show_params, 1);
	params->display_log = BOOL_NOT_SET;
	params->display_tag = BOOL_NOT_SET;
	int next_arg = 1;

	if (!g_strcmp0(word[next_arg], "-clear")) {
		params->clear = TRUE;
		next_arg++;
		if (nb == 2) {
			return params;
		}
	}

	//passing a list
	if (g_str_has_prefix(word[next_arg], "-list=")) {
		params->file = g_strdup(word[next_arg] + 6);
		next_arg++;
		while (next_arg < nb) {
			if (!g_ascii_strcasecmp(word[next_arg], "-nolog")) {
				params->display_log = BOOL_FALSE;
			} else if (!g_ascii_strcasecmp(word[next_arg], "-notag")) {
				params->display_tag = BOOL_FALSE;
			} else {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
				g_free(params->file);
				g_free(params);
				return NULL;
			}
			next_arg++;
		}
		return params;
	}

	if (nb > next_arg && !isalpha(word[next_arg][0])
			&& (isdigit(word[next_arg][0]) || isdigit(word[next_arg][1]))) {
		goto parse_coords;
	} else {
		if (nb > next_arg + 1) {
			params->name = g_strdup(word[next_arg]);
			next_arg++;
			goto parse_coords;
		} else {
			siril_log_error(_("Invalid argument %s, aborting.\n"), word[next_arg]);
			g_free(params);
			return NULL;
		}
	}

parse_coords:
	if (nb > next_arg && !isalpha(word[next_arg][0]) && (isdigit(word[next_arg][0]) || isdigit(word[next_arg][1]))) {
		char *sep = strchr(word[next_arg], ',');
		if (!sep) {
			params->coords = siril_world_cs_new_from_objct_ra_dec(word[next_arg], word[next_arg + 1]);
			next_arg += 2;
		} else {
			*sep++ = '\0';
			params->coords = siril_world_cs_new_from_objct_ra_dec(word[next_arg], sep);
			next_arg++;
		}
		if (!params->coords) {
			siril_log_message(_("Could not parse target coordinates\n"));
			g_free(params->name);
			g_free(params);
			return NULL;
		}
		if (nb > next_arg) {
			g_free(params->name);
			params->name = g_strdup(word[next_arg]);
		} else {
			g_free(params->name);
			params->name = g_strdup("object");
		}
	}

	return params;
}

int process_show(int nb) {
	show_params *params = parse_show_args(nb);
	if (!params) {
		return CMD_ARG_ERROR;
	}
	int result = execute_show_command(params);
	g_free(params->name);
	g_free(params->file);
	g_free(params);
	return result;
}

int read_cut_pair(char *value, point *pair) {
	char *end;
	pair->x = (double) g_ascii_strtoull(value, &end, 10);
	if (end == value)
		return CMD_ARG_ERROR;
	if (*end != ',')
		return CMD_ARG_ERROR;
	end++;
	value = end;
	pair->y = (double) g_ascii_strtoull(value, &end, 10);
	if (end == value)
		return CMD_ARG_ERROR;
	return CMD_OK;
}

cut_struct *parse_cut_args(int nb, sequence *seq, cmd_errors *err) {
	cut_struct *cut_args = calloc(1, sizeof(cut_struct));
	initialize_cut_struct(cut_args);
	int start = (seq) ? 2 : 1;
	*err = CMD_OK;
	if (seq)
		cut_args->seq = seq;
	else
		cut_args->fit = gfit;
	int nb_layers = (cut_args->seq) ? cut_args->seq->nb_layers : cut_args->fit->naxes[2];
	for (int i = start; i < nb; i++) {
		char *arg = word[i], *end;
		if (!word[i])
			break;
		if (g_str_has_prefix(word[i], "-tri")/* || g_str_has_prefix(word[i], "-bgremove")*/) {
			cut_args->tri = TRUE;
		}
		else if (g_str_has_prefix(word[i], "-cfa")) {
			fits reffit = { 0 };
			if (seq) {
				// loading the sequence reference image's metadata to read its bayer pattern
				int image_to_load = sequence_find_refimage(seq);
				if (seq_read_frame_metadata(seq, image_to_load, &reffit)) {
					siril_log_error(_("Could not load the reference image of the sequence, aborting.\n"));
					*err = CMD_SEQUENCE_NOT_FOUND;
					break;
				}
			} else {
				reffit = *gfit;
			}
			sensor_pattern pattern = get_cfa_pattern_index_from_string(reffit.keywords.bayer_pattern); // we don't need the validated value here because we just want to know if it's CFA or not
			if (reffit.naxes[2] > 1 || pattern < BAYER_FILTER_MIN || pattern > BAYER_FILTER_MAX) {
				siril_log_error(_("Error: CFA mode cannot be used with color images or mono images with no Bayer pattern.\n"));
				*err = CMD_ARG_ERROR;
				break;
			}
			cut_args->cfa = TRUE;
		}
		else if (g_str_has_prefix(word[i], "-savedat")) {
			cut_args->save_dat = TRUE;
		}
		else if (g_str_has_prefix(word[i], "-arcsec")) {
			cut_args->pref_as = TRUE;
		}
		else if (g_str_has_prefix(word[i], "-width=")) {
			double width;
			if (!number_in_range(arg + 7, arg, 1.0, 100000.0, &width)) {
				*err = CMD_ARG_ERROR;
				break;
			}
			cut_args->width = width;
		}
		else if (g_str_has_prefix(arg, "-spacing=")) {
			arg += 9;
			cut_args->step = g_ascii_strtod(arg, &end);
		}
		else if (g_str_has_prefix(arg, "-layer=")) {
			arg += 7;
			if (g_str_has_prefix(arg, "red"))
				cut_args->vport = 0;
			else if (g_str_has_prefix(arg, "green"))
				cut_args->vport = 1;
			else if (g_str_has_prefix(arg, "blue"))
				cut_args->vport = 2;
			else if (g_str_has_prefix(arg, "lum")) {
				if (nb_layers == 1) {
					cut_args->vport = 0;
					cut_args->mode = CUT_MONO;
				} else {
					cut_args->vport = 3;
					cut_args->mode = CUT_MONO;
				}
			} else if (g_str_has_prefix(arg, "col")) {
				cut_args->vport = 0;
				cut_args->mode = CUT_COLOR;
			} else {
				siril_log_error(_("Incorrect option follows -layer=, aborting.\n"));
				*err = CMD_ARG_ERROR;
				break;
			}
		}
/*		else if (g_str_has_prefix(arg, "-xaxis=wavenum")) {
			cut_args->plot_as_wavenumber = TRUE;
		}
		else if (g_str_has_prefix(arg, "-xaxis=wavelen")) {
			cut_args->plot_as_wavenumber = FALSE;
		}
		else if (g_str_has_prefix(arg, "-wavenumber1=")) {
			arg += 13;
			cut_args->wavenumber1 = g_ascii_strtod(arg, &end);
		}
		else if (g_str_has_prefix(arg, "-wavenumber2=")) {
			arg += 13;
			cut_args->wavenumber2 = g_ascii_strtod(arg, &end);
		}
		else if (g_str_has_prefix(arg, "-wavelength1=")) {
			arg += 13;
			cut_args->wavenumber1 = 10000000. / g_ascii_strtod(arg, &end);
		}
		else if (g_str_has_prefix(arg, "-wavelength2=")) {
			arg += 13;
			cut_args->wavenumber2 = 10000000. / g_ascii_strtod(arg, &end);
		}
		else if (g_str_has_prefix(arg, "-bgpoly=")) {
			arg += 8;
			cut_args->bg_poly_order = (int) g_ascii_strtod(arg, &end);
		}
*/		else if (g_str_has_prefix(arg, "-from=")) {
			gchar *value;
			value = arg + 6;
			if ((*err = read_cut_pair(value, &cut_args->cut_start))) {
				siril_log_error(_("Error: Could not parse -from values.\n"));
				break;
			}
		}
		else if (g_str_has_prefix(arg, "-to=")) {
			gchar *value;
			value = arg + 4;
			if ((*err = read_cut_pair(value, &cut_args->cut_end))) {
				siril_log_error(_("Error: Could not parse -to values.\n"));
				break;
			}
		}
/*		else if (g_str_has_prefix(arg, "-wn1at=")) {
			gchar *value;
			value = arg + 7;
			if ((*err = read_cut_pair(value, &cut_args->cut_wn1))) {
				siril_log_error(_("Error: Could not parse -wn1at values.\n"));
				break;
			}
		}
		else if (g_str_has_prefix(arg, "-wn2at=")) {
			gchar *value;
			value = arg + 7;
			if ((*err = read_cut_pair(value, &cut_args->cut_wn2))) {
				siril_log_error(_("Error: Could not parse -wn2at values.\n"));
				break;
			}
		}
*/		else if (g_str_has_prefix(arg, "-filename=")) {
			if (seq) {
				siril_log_error(_("Error: this option cannot be used for sequences.\n"));
				*err = CMD_ARG_ERROR;
				break;
			}
			arg += 10;
			if (cut_args->filename)
				g_free(cut_args->filename);
			cut_args->filename = g_strdup(arg);
			cut_args->save_dat = TRUE;
		}
		else if (g_str_has_prefix(arg, "-title=")) {
			arg += 7;
			if (arg && arg[0] != '\0') {
				if (cut_args->user_title)
					g_free(cut_args->user_title);
				cut_args->user_title = g_strdup(arg);
				siril_log_debug("title: %s\n", arg);
			}
		}
	}
	if (cut_args->vport == -1) {
		if (nb_layers == 1) {
			cut_args->vport = 0;
			cut_args->mode = CUT_MONO;
		} else {
			cut_args->vport = 3;
			cut_args->mode = CUT_COLOR;
		}
	}
	if (seq && seq->is_variable) {
		siril_log_error(_("Error: sequence has variable sized images.\n"));
		*err = CMD_GENERIC_ERROR;
	} else if (!cut_struct_is_valid(cut_args)) {
		*err = CMD_ARG_ERROR;
	}
	if (*err) {
		free_cut_args(cut_args);
		cut_args = NULL;
	}
	return cut_args;
}

int process_profile(int nb) {
	cmd_errors err;
	cut_struct *cut_args = parse_cut_args(nb, NULL, &err);
	if (err)
		return err;

	cut_args->display_graph = !com.script && !com.headless; // we can display the plot if not in a script
	cut_args->save_png_too = TRUE;

	if (cut_args->cfa) {
		if (!start_in_new_thread(cfa_cut, cut_args)) {
			free_cut_args(cut_args);
			return CMD_ARG_ERROR;
		}
	} else if (cut_args->tri) {
		if (!start_in_new_thread(tri_cut, cut_args)) {
			free_cut_args(cut_args);
			return CMD_ARG_ERROR;
		}
	} else {
		if (!start_in_new_thread(cut_profile, cut_args)) {
			free_cut_args(cut_args);
			return CMD_ARG_ERROR;
		}
	}
	return CMD_OK;
}

int process_seq_profile(int nb) {
	cmd_errors err;
	sequence *seq = load_sequence(word[1], NULL);
	if (!seq) {
		return CMD_SEQUENCE_NOT_FOUND;
	}
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	cut_struct *cut_args = parse_cut_args(nb, seq, &err);
	if (err)
		return err;

	cut_args->display_graph = FALSE;
	cut_args->save_png_too = FALSE;

	apply_cut_to_sequence(cut_args);

	return CMD_OK;
}

int process_icc_assign(int nb) {
	gui_iface.clear_roi();
	char *arg = word[1];
	/* The profile describes the current image: for a FLIS that is the
	 * always-RGB composite, not the (possibly mono) active layer. */
	gboolean mono = (is_current_image_flis()
	                 ? flis_composite_naxes2() : (guint)gfit->naxes[2]) == 1;
	cmsHPROFILE profile = NULL;
	if (!g_ascii_strncasecmp(arg, "srgblinear", 10)) {
		profile = mono ? gray_linear() : srgb_linear();
	} else if (!g_ascii_strncasecmp(arg, "srgb", 4)) {
		profile = mono ? gray_srgbtrc() : srgb_trc();
	} else if (!g_ascii_strncasecmp(arg, "rec2020linear", 13)) {
		profile = mono ? gray_linear() : rec2020_linear();
	} else if (!g_ascii_strncasecmp(arg, "rec2020", 7)) {
		profile = mono ? gray_rec709trc() : rec2020_trc();
	} else if (!g_ascii_strncasecmp(arg, "linear", 6)) {
		profile = mono ? gray_linear() : siril_color_profile_linear_from_color_profile(com.icc.working_standard);
	} else if (!g_ascii_strncasecmp(arg, "working", 7)) {
		profile = copyICCProfile(mono ? com.icc.mono_standard : com.icc.working_standard);
	} else if (g_file_test(arg, G_FILE_TEST_EXISTS) && g_file_test(arg, G_FILE_TEST_IS_REGULAR)) {
		profile = cmsOpenProfileFromFile(arg, "r");
	}
	if (!profile) {
		siril_log_error(_("Error opening target ICC profile.\n"));
		return CMD_GENERIC_ERROR;
	}

	/* Assign is a pure com.uniq state change: no pixel work, so no
	 * generic_image_worker (see icc_state_worker). */
	struct icc_state_args *args = calloc(1, sizeof(struct icc_state_args));
	args->destroy_fn = free_icc_state_args;
	args->profile = profile;  /* worker owns it */
	args->command = TRUE;
	if (!start_in_new_thread(icc_state_worker, args)) {
		free_icc_state_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_icc_convert_to(int nb) {
	gui_iface.clear_roi();
	char *arg = word[1];
	if (!current_icc_profile()) {
		siril_log_error(_("Image has no color profile assigned to convert from. Assign a profile first.\n"));
		return CMD_GENERIC_ERROR;
	}
	cmsUInt32Number intent = com.pref.icc.export_intent;
	if (word[2]) {
		if (!g_ascii_strcasecmp(word[2], "perceptual"))
			intent = INTENT_PERCEPTUAL;
		else if (!g_ascii_strcasecmp(word[2], "relative"))
			intent = INTENT_RELATIVE_COLORIMETRIC;
		else if (!g_ascii_strcasecmp(word[2], "saturation"))
			intent = INTENT_SATURATION;
		else if (!g_ascii_strcasecmp(word[2], "absolute"))
			intent = INTENT_ABSOLUTE_COLORIMETRIC;
		else {
			siril_log_error(_("Specified intent not recognized. Specify one of \"perceptual\", \"relative\", \"saturation\" or \"absolute\"\n"));
			return CMD_GENERIC_ERROR;
		}
	}
	/* NDE: resolve the profile via the shared source→profile
	 * helper and stash how it was obtained (builtin token, file path, or an
	 * embedded blob for the settings-dependent "working" profile) so the
	 * conversion can be replayed. */
	cmsHPROFILE profile = NULL;
	gchar *profile_source = NULL;
	static const char *icc_tokens[][2] = {
		/* longest-prefix first so "srgblinear" wins over "srgb", etc. */
		{ "srgblinear", "srgblinear" }, { "srgb", "srgb" },
		{ "rec2020linear", "rec2020linear" }, { "rec2020", "rec2020" },
		{ "graysrgb", "graysrgb" }, { "grayrec2020", "grayrec2020" },
		{ "graylinear", "graylinear" },
	};
	for (size_t i = 0; i < G_N_ELEMENTS(icc_tokens); i++) {
		if (!g_ascii_strncasecmp(arg, icc_tokens[i][0], strlen(icc_tokens[i][0]))) {
			profile_source = icc_source_for_builtin(icc_tokens[i][1]);
			profile = icc_profile_from_source(profile_source, NULL);
			break;
		}
	}
	if (!profile && !g_ascii_strncasecmp(arg, "working", 7)) {
		/* Composite-aware: a FLIS document is always RGB.  "working" floats
		 * with user settings, so embed the actual profile as a blob. */
		gboolean mono = (is_current_image_flis()
		                 ? flis_composite_naxes2() : (guint)gfit->naxes[2]) == 1;
		profile = copyICCProfile(mono ? com.icc.mono_standard : com.icc.working_standard);
		profile_source = icc_source_blob_from_profile(profile);
	}
	if (!profile && g_file_test(arg, G_FILE_TEST_EXISTS) && g_file_test(arg, G_FILE_TEST_IS_REGULAR)) {
		profile = cmsOpenProfileFromFile(arg, "r");
		profile_source = icc_source_for_file(arg);
	}
	if (!profile) {
		siril_log_error(_("Error opening ICC profile.\n"));
		g_free(profile_source);
		return CMD_GENERIC_ERROR;
	}

	struct icc_data *icc_args = calloc(1, sizeof(struct icc_data));
	icc_args->destroy_fn = free_icc_data;
	icc_args->profile = profile;
	icc_args->intent = intent;
	icc_args->profile_source = profile_source;

	if (is_current_image_flis()) {
		/* Converting a FLIS rewrites every layer's pixels — a layer-stack
		 * mutation, so it goes through generic_layer_worker (stack writer
		 * lock + multi-layer undo). */
		struct generic_layer_args *largs = calloc(1, sizeof(struct generic_layer_args));
		largs->op = &op_desc_icc_convert;   /* fills layer_hook/log_hook/description */
		largs->user = icc_args;
		largs->verbose = TRUE;
		largs->command = TRUE;
		if (!start_in_new_thread(generic_layer_worker, largs)) {
			free_generic_layer_args(largs);
			return CMD_GENERIC_ERROR;
		}
		return CMD_OK;
	}

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	args->fit = gfit;
	args->op = &op_desc_icc_convert;
	args->verbose = TRUE;
	args->command = TRUE;
	args->command_updates_gfit = TRUE;
	args->skip_generic_undo = TRUE;  /* the hook saves a combined pixels+ICC entry */
	args->user = icc_args;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_icc_remove(int nb) {
	gui_iface.clear_roi();
	/* Remove is a pure com.uniq state change: no pixel work, so no
	 * generic_image_worker (see icc_state_worker). */
	struct icc_state_args *args = calloc(1, sizeof(struct icc_state_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->destroy_fn = free_icc_state_args;
	args->profile = NULL;   /* NULL = remove */
	args->command = TRUE;
	if (!start_in_new_thread(icc_state_worker, args)) {
		free_icc_state_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_spcc_list(int nb) {
	GList *list = NULL;
	gboolean is_osc_sensor = FALSE;
	const gchar *list_name = NULL;
	load_spcc_metadata_if_needed();
	if (g_str_has_prefix(word[1], "oscsensor")) {
		list = com.spcc_data.osc_sensors;
		is_osc_sensor = TRUE;
		list_name = _("OSC Sensors");
	} else if (g_str_has_prefix(word[1], "monosensor")) {
		list = com.spcc_data.mono_sensors;
		list_name = _("Mono Sensors");
	} else if (g_str_has_prefix(word[1], "redfilter")) {
		list = com.spcc_data.mono_filters[RLAYER];
		list_name = _("Red Filters");
	} else if (g_str_has_prefix(word[1], "greenfilter")) {
		list = com.spcc_data.mono_filters[GLAYER];
		list_name = _("Green Filters");
	} else if (g_str_has_prefix(word[1], "bluefilter")) {
		list = com.spcc_data.mono_filters[BLAYER];
		list_name = _("Blue Filters");
	} else if (g_str_has_prefix(word[1], "oscfilter")) {
		list = com.spcc_data.osc_filters;
		list_name = _("OSC Filters");
	} else if (g_str_has_prefix(word[1], "osclpf")) {
		list = com.spcc_data.osc_lpf;
		list_name = _("OSC Low-Pass Filters");
	} else if (g_str_has_prefix(word[1], "whiteref")) {
		list = com.spcc_data.wb_ref;
		list_name = _("White References");
	} else {
		siril_log_message(_("Unknown SPCC list\n"));
		return CMD_ARG_ERROR;
	}
	siril_log_info("%s\n", list_name);
	while (list) {
		const spcc_object *object = (const spcc_object*) list->data;
		siril_log_message("%s\n", is_osc_sensor ? object->model : object->name);
		list = list->next;
	}
	return CMD_OK;
}

int process_addwcs(int nb) {
	if (nb > 3)
		return CMD_WRONG_N_ARG;
	if (nde_history_edit_refuses_op(_("Changing the plate solution")))
		return CMD_GENERIC_ERROR;

	if (nb == 1) {
		if (!has_wcs(gfit)) {
			siril_log_message(_("Image is not plate solved, nothing to remove\n"));
			return CMD_OK;
		}
		free_wcs(gfit);
		reset_wcsdata(gfit);
		update_fits_header(gfit);
		gfit_modified_update_gui();
		refresh_annotations(TRUE);
		gui_iface.update_menu_state();
		gui_iface.redraw_image_async(REDRAW_OVERLAY);
		siril_log_message(_("WCS solution removed\n"));
		return CMD_OK;
	}

	char *filename = word[1];
	if (!g_file_test(filename, G_FILE_TEST_EXISTS)) {
		siril_log_error(_("File [%s] does not exist.\n"), filename);
		return CMD_FILE_NOT_FOUND;
	}

	gboolean flip = FALSE;
	if (nb > 2) {
		if (!g_strcmp0(word[2], "-flip")) {
			flip = TRUE;
		} else {
			siril_log_error(_("Unknown parameter %s, aborting.\n"), word[2]);
			return CMD_ARG_ERROR;
		}
	}

	fits result = { 0 };
	if (read_fits_metadata_from_path_first_HDU(filename, &result)) {
		siril_log_error(_("Could not read the WCS solution from %s\n"), filename);
		clearfits(&result);
		return CMD_FILE_NOT_FOUND;
	}
	if (!result.keywords.wcslib) {
		siril_log_error(_("No WCS solution found in %s\n"), filename);
		clearfits(&result);
		return CMD_ARG_ERROR;
	}

	free_wcs(gfit);
	gfit->keywords.wcslib = result.keywords.wcslib;
	wcsset(gfit->keywords.wcslib);
	result.keywords.wcslib = NULL;
	clearfits(&result);

	if (flip) {
		flip_bottom_up_astrometry_data(gfit);
	}

	if (has_wcsdata(gfit))
		reset_wcsdata(gfit);
	gfit->keywords.wcsdata.pltsolvd = TRUE;
	g_snprintf(gfit->keywords.wcsdata.pltsolvd_comment, FLEN_COMMENT, "WCS loaded from file");
	update_wcsdata_from_wcs(gfit);
	update_fits_header(gfit);
	gfit_modified_update_gui();
	refresh_annotations(TRUE);
	gui_iface.update_menu_state();
	gui_iface.redraw_image_async(REDRAW_OVERLAY);
	siril_log_message(_("WCS solution loaded from %s\n"), filename);
	return CMD_OK;
}

int process_disto(int nb) {
	if (!has_wcs(gfit) || !gfit->keywords.wcslib->lin.dispre) {
		siril_log_error(_("This command only works on plate solved images with distortions included\n"));
		return CMD_FOR_PLATE_SOLVED;
	}
	if (nb > 2)
		return CMD_WRONG_N_ARG;
	if (nb == 1) {
		gui_iface.set_wcs_overlay(TRUE);
		gui_iface.redraw_image_async(REDRAW_OVERLAY);
		return CMD_OK;
	}
	if (!strcmp(word[1], "clear")) {
		gui_iface.set_wcs_overlay(FALSE);
		gui_iface.redraw_image_async(REDRAW_OVERLAY);
		return CMD_OK;
	} else {
		siril_log_error(_("Unknown parameter %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	return CMD_OK;
}

int process_trixel(int nb) {
	if (nb > 3)
		return CMD_WRONG_N_ARG;
	if (nb == 1) {
		if (!single_image_is_loaded())
			return CMD_LOAD_IMAGE_FIRST;
		if (!has_wcs(gfit))
			return CMD_FOR_PLATE_SOLVED;
		start_in_new_thread(list_trixels, NULL);
	} else if (!strcmp(word[2], "-p"))
		start_in_new_thread(write_trixels, NULL);
	else {
		siril_log_error(_("Unknown parameter %s, aborting.\n"), word[2]);
		return CMD_ARG_ERROR;
	}
	return CMD_OK;
}

static int limit_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct limit_data *data = (struct limit_data *)args->user;
	if (fit->type == DATA_USHORT) {
		siril_log_message(_("16-bit images cannot have out-of-range pixels: nothing to do.\n"));
		return 0;
	}
	double minval, maxval;
	if (quick_minmax(fit, &minval, &maxval))
		return 1;
	if (maxval <= 1.0 && minval >= 0.0) {
		siril_log_message(_("No pixels require clipping. Nothing to do...\n"));
		return 0;
	}
	apply_limits(fit, minval, maxval, data->method);
	return 0;
}

static gchar *limit_log_hook(gpointer p, log_hook_detail detail) {
	struct limit_data *data = (struct limit_data *)p;
	const gchar *method_str;
	switch (data->method) {
		case RESPONSE_CLIP:              method_str = _("clip"); break;
		case RESPONSE_RESCALE_CLIPNEG:   method_str = _("rescale positive"); break;
		case RESPONSE_RESCALE_ALL:       method_str = _("rescale all"); break;
		default:                         method_str = _("unknown"); break;
	}
	return g_strdup_printf(_("Limit pixels (%s)"), method_str);
}

/* NDE serializers for arith.limit.  The hook reads method (an
 * OverrangeResponse enum); the actual clip range is measured from the image at
 * apply time. */
static gchar *limit_serialize(gconstpointer user) {
	const struct limit_data *d = user;
	GString *kv = nde_kv_start();
	/* on-disk value: enum order is frozen by the NDE format — do not reorder */
	nde_kv_add_int(kv, "method", d->method);
	return nde_kv_end(kv);
}

static gpointer limit_deserialize(const gchar *blob, int version) {
	if (version > op_desc_limit.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	gint64 method;
	NDE_KV_REQUIRE(kv, nde_kv_get_int(kv, "method", &method));
	struct limit_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->method = (OverrangeResponse)method;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *limit_check(gconstpointer user) {
	const struct limit_data *d = user;
	if (d->method < RESPONSE_CLIP || d->method > RESPONSE_RESCALE_ALL)
		return g_strdup(_("Unknown method to limit the values."));
	return NULL;
}

int process_limit(int nb) {
	if (nb != 2)
		return CMD_WRONG_N_ARG;

	OverrangeResponse method;
	if (!g_ascii_strncasecmp(word[1], "-clip", 5)) {
		method = RESPONSE_CLIP;
	} else if (!g_ascii_strncasecmp(word[1], "-posrescale", 11)) {
		method = RESPONSE_RESCALE_CLIPNEG;
	} else if (!g_ascii_strncasecmp(word[1], "-rescale", 8)) {
		method = RESPONSE_RESCALE_ALL;
	} else {
		siril_log_error(_("Error: unknown argument!\n"));
		return CMD_ARG_ERROR;
	}

	struct limit_data *data = calloc(1, sizeof(struct limit_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	data->destroy_fn = free;
	data->method = method;

	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!args) {
		free(data);
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_limit;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->verbose = TRUE;
	args->user = data;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_online(int nb) {
	set_online_status(TRUE);
	return CMD_OK;
}

int process_offline(int nb) {
	set_online_status(FALSE);
	return CMD_OK;
}

/* ----- shared mpp CLI plumbing (used by `pss`, `register_mpp`, `stack_mpp`) -----
 *
 * `apply_mpp_flag` parses a single argv entry into `cfg`/`out_path`.
 * Flags fall into three categories driven by the matrix in pss_port_plan.md §6:
 *   register-time  — affect Stage A/B (AP placement + per-AP shift compute)
 *   stack-time     — affect Stage C  (top-N pick, output resize, blending, output)
 *   shared         — accepted everywhere
 * Each command passes `accept_register` and `accept_stack` to opt in/out.
 *
 * Returns 1 on a successful parse, 0 if the flag wasn't recognised in the
 * caller's mode, -1 on a value error. The caller logs the diagnostic message
 * appropriate to its command name. */
typedef enum {
	MPP_FLAG_OK            =  1,
	MPP_FLAG_NOT_FOR_MODE  =  0,
	MPP_FLAG_INVALID_VALUE = -1,
} mpp_flag_status;

static mpp_flag_status apply_mpp_flag(const char *arg, mpp_config_t *cfg,
                                      gchar **out_path,
                                      gboolean accept_register,
                                      gboolean accept_stack) {
	/* Frame inclusion is not a flag: the mpp pipeline always honours the
	 * sequence's frame-selector state (excluded frames are kept out of the
	 * reference build, AP placement, ranking and stack). There is therefore
	 * no -selected flag — the former one was a no-op. */

	/* stack-time */
	if (accept_stack && g_str_has_prefix(arg, "-out=")) {
		g_free(*out_path);
		*out_path = g_strdup(arg + 5);
		return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-scale=")) {
		/* Output scale factor in [1.0, 3.0]; fractional values are
		 * supported. Scaling is done by cv::resize in the classical stack. */
		const char *v = arg + 7;
		char *end = NULL;
		const double s = g_ascii_strtod(v, &end);
		if (end == v || *end != '\0' || s < 1.0 || s > 3.0)
			return MPP_FLAG_INVALID_VALUE;
		cfg->output_scale = s;
		return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-stack-percent=")) {
		cfg->stack_frame_percent = atoi(arg + 15); return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-stack-frames=")) {
		cfg->stack_frame_number = atoi(arg + 14); return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-engine=")) {
		/* Stage C stacking engine. patch (default) = classic per-AP
		 * patch mosaic; warp = experimental dense warp-field engine
		 * (one Lanczos remap per frame through a smooth displacement
		 * field interpolated from the per-AP shifts — no patch lattice,
		 * no blend seams). */
		const char *v = arg + 8;
		if      (!g_ascii_strcasecmp(v, "patch")) cfg->stack_method = MPP_STACK_PATCH;
		else if (!g_ascii_strcasecmp(v, "warp"))  cfg->stack_method = MPP_STACK_WARP;
		else return MPP_FLAG_INVALID_VALUE;
		return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-debayer=")) {
		/* Demosaicing algorithm for Stage C's CFA frame reads. Default
		 * lmmse (19% lower stacked chroma noise than the application-wide
		 * rcd on noisy CFA captures, identical luminance detail). */
		const char *v = arg + 9;
		if      (!g_ascii_strcasecmp(v, "bilinear")) cfg->debayer_method = BAYER_BILINEAR;
		else if (!g_ascii_strcasecmp(v, "vng"))      cfg->debayer_method = BAYER_VNG;
		else if (!g_ascii_strcasecmp(v, "ahd"))      cfg->debayer_method = BAYER_AHD;
		else if (!g_ascii_strcasecmp(v, "amaze"))    cfg->debayer_method = BAYER_AMAZE;
		else if (!g_ascii_strcasecmp(v, "dcb"))      cfg->debayer_method = BAYER_DCB;
		else if (!g_ascii_strcasecmp(v, "hphd"))     cfg->debayer_method = BAYER_HPHD;
		else if (!g_ascii_strcasecmp(v, "igv"))      cfg->debayer_method = BAYER_IGV;
		else if (!g_ascii_strcasecmp(v, "lmmse"))    cfg->debayer_method = BAYER_LMMSE;
		else if (!g_ascii_strcasecmp(v, "rcd"))      cfg->debayer_method = BAYER_RCD;
		else return MPP_FLAG_INVALID_VALUE;
		return MPP_FLAG_OK;
	}
	if (accept_stack && !strcmp(arg, "-skip-failed-aps")) {
		/* Drop (frame, AP) contributions whose Stage B shift measurement
		 * failed instead of stacking them at the coarse phase-1 estimate.
		 * Per-AP weight sums are reduced to match, so brightness is
		 * unaffected. */
		cfg->stack_skip_failed_aps = TRUE; return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-bg-fraction=")) {
		cfg->stack_frames_background_fraction = atof(arg + 13); return MPP_FLAG_OK;
	}
	if (accept_stack && g_str_has_prefix(arg, "-bg-blend=")) {
		cfg->stack_frames_background_blend_threshold = atof(arg + 10); return MPP_FLAG_OK;
	}
	if (accept_stack && !strcmp(arg, "-32b")) {
		/* Force the stacked output to 32-bit float. The merge always
		 * runs internally in 32-bit float; this only changes whether the
		 * saved result is packed down to 16-bit integer or kept as float
		 * (same effect as the stacking tab's "Force 32b output" checkbutton). */
		cfg->output_32bit = TRUE; return MPP_FLAG_OK;
	}

	/* register-time */
	if (accept_register && g_str_has_prefix(arg, "-half-box=")) {
		cfg->alignment_points_half_box_width = atoi(arg + 10); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-search-width=")) {
		cfg->alignment_points_search_width = atoi(arg + 14); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-search-global=")) {
		cfg->align_frames_search_width = atoi(arg + 15); return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-fast-changing")) {
		/* Build the reference frame from a short interval of best frames
		 * (for a fast-changing object). Default off. */
		cfg->align_frames_fast_changing_object = TRUE; return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-ref-percent=")) {
		/* %% of frames averaged into the reference frame (both modes). */
		cfg->align_frames_average_frame_percent = atoi(arg + 13); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-register-percent=")) {
		/* Register-time per-AP frame cap: how many top-quality frames per AP
		 * get a shift computed. Upper bound on what the stack can use. */
		cfg->alignment_points_frame_percent = atoi(arg + 18); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-min-brightness=")) {
		cfg->alignment_points_brightness_threshold = atoi(arg + 16); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-min-contrast=")) {
		cfg->alignment_points_contrast_threshold = atoi(arg + 14); return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-min-structure=")) {
		cfg->alignment_points_structure_threshold = atof(arg + 15); return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-no-shifts")) {
		cfg->alignment_points_de_warp = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-no-normalize")) {
		cfg->frames_normalization = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-no-float-rank")) {
		/* Revert the frame-quality measure to the classic quantised
		 * uint8 |Laplacian| (steps of 256 16-bit ADU, saturating);
		 * default is full float precision, which keeps the quality
		 * ordering exact on low-contrast data. */
		cfg->rank_float_precision = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-noseed")) {
		/* Disable auto-seeding the global aligner from existing .seq shift
		 * registration data (default on). */
		cfg->align_frames_seed_from_regdata = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-zero-mean")) {
		/* Opt-in: zero-mean NCC for the per-AP correlation. Invariant to
		 * the brightness gain/offset mismatch between frame and reference
		 * (transparency drift), but on low-SNR data it roughly doubles
		 * the Stage B failure rate and the fallbacks cost detail — hence
		 * off by default. */
		cfg->alignment_points_zero_mean = TRUE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-no-zero-mean")) {
		/* Explicit off (the default) — kept so scripts written against
		 * the earlier default-on behaviour keep working. */
		cfg->alignment_points_zero_mean = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && !strcmp(arg, "-no-refine")) {
		/* Disable the second registration pass against a stacked
		 * refined reference (default on). */
		cfg->alignment_points_refine_reference = FALSE; return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-refine-frames=")) {
		/* Per-AP frame count of the refinement reference stack.
		 * 0 = auto (clamp(ceil(5% of frames), 8, 32)). */
		const int v = atoi(arg + 15);
		if (v < 0) return MPP_FLAG_INVALID_VALUE;
		cfg->alignment_points_reference_frames = v; return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-shift-smooth=")) {
		/* Per-frame robust smoothing radius for the AP shift field, in
		 * grid-step units (0 disables). Measurement noise on individual
		 * per-AP shifts dominates the true differential warp, which is
		 * smooth at grid-step scale — the local robust fit averages the
		 * noise away without flattening genuine warp. */
		const char *v = arg + 14;
		char *end = NULL;
		const double r = g_ascii_strtod(v, &end);
		if (end == v || *end != '\0' || r < 0.0 || r > 20.0)
			return MPP_FLAG_INVALID_VALUE;
		cfg->alignment_points_smooth_radius = r; return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-ap-step=")) {
		/* AP grid pitch in px, decoupled from the correlation-box size
		 * (which stays 2 x half-box). 0 = auto (PSS geometry: 2.25 x
		 * half-box). Dense grids sample the warp field finer without
		 * starving the correlation of signal the way a smaller half-box
		 * does. */
		const int v = atoi(arg + 9);
		if (v != 0 && v < 8) return MPP_FLAG_INVALID_VALUE;
		cfg->alignment_points_step = v; return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-align=")) {
		/* Global frame alignment mode (see mpp_config.h enum mpp_align_mode).
		 * "planet" = brightness centroid (default), for discs on a dark
		 * background; "surface" = patch correlation, for detailed surfaces. */
		const char *v = arg + 7;
		if      (!g_ascii_strcasecmp(v, "surface")) cfg->align_frames_mode = MPP_ALIGN_SURFACE;
		else if (!g_ascii_strcasecmp(v, "planet"))  cfg->align_frames_mode = MPP_ALIGN_PLANET;
		else return MPP_FLAG_INVALID_VALUE;
		return MPP_FLAG_OK;
	}
	if (accept_register && g_str_has_prefix(arg, "-avi-bayer=")) {
		/* AVI Bayer-pattern hint (see mpp_config.h enum mpp_avi_bayer).
		 * Only consulted for SEQ_AVI sequences; ignored for SER/FITS. */
		const char *v = arg + 11;
		if      (!g_ascii_strcasecmp(v, "auto")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_AUTO;
		else if (!g_ascii_strcasecmp(v, "none")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_NONE;
		else if (!g_ascii_strcasecmp(v, "rggb")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_RGGB;
		else if (!g_ascii_strcasecmp(v, "bggr")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_BGGR;
		else if (!g_ascii_strcasecmp(v, "gbrg")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_GBRG;
		else if (!g_ascii_strcasecmp(v, "grbg")) cfg->avi_bayer_pattern = MPP_AVI_BAYER_GRBG;
		else return MPP_FLAG_INVALID_VALUE;
		return MPP_FLAG_OK;
	}

	return MPP_FLAG_NOT_FOR_MODE;
}

/* Peek at byte offset 18 of a `.ser` file (ColorID, little-endian int32) to
 * decide whether forcing the debayer pref is the right call. Returns TRUE
 * for SER files that need debayering (anything with a Bayer pattern), FALSE
 * for mono SERs (where Siril would otherwise reinterpret them as CFA using
 * the user's preferred Bayer pattern — wrong for true-mono planetary work),
 * and TRUE for non-SER inputs (no-op since their readers don't have this
 * footgun). */
static gboolean mpp_should_force_debayer(const char *name) {
	if (!name) return TRUE;
	/* Try the name as-is, then with .ser appended (sequences are typically
	 * referenced by basename). If neither exists or doesn't look like an SER,
	 * default to forcing debayer — non-SER readers handle their own colour
	 * logic and ignore the pref. */
	const gchar *dot = strrchr(name, '.');
	const gboolean has_ser_ext = dot && !g_ascii_strcasecmp(dot, ".ser");
	const gboolean has_other_ext = dot && !has_ser_ext;
	FILE *f = NULL;
	if (has_ser_ext) {
		f = g_fopen(name, "rb");
	} else if (!has_other_ext) {
		gchar *with_ext = g_strdup_printf("%s.ser", name);
		f = g_fopen(with_ext, "rb");
		g_free(with_ext);
	}
	if (!f) return TRUE;
	if (fseek(f, 18, SEEK_SET) != 0) { fclose(f); return TRUE; }
	int32_t color_id = -1;
	const size_t n = fread(&color_id, sizeof(color_id), 1, f);
	fclose(f);
	if (n != 1) return TRUE;
	/* SER ColorID 0 == SER_MONO. Anything else (Bayer or CYYM/YCMY family)
	 * is interpreted by Siril's reader; force debayer for those. */
	return color_id != 0;
}

/* `load_sequence_force_debayer` opens a sequence with `com.pref.debayer.open_debayer`
 * forced TRUE for Bayer SERs so they come back as 3-layer RGB regardless of
 * the user's saved preference. Mono SERs and non-SER inputs are loaded with
 * the saved preference untouched. Returns the sequence (caller may have to
 * substitute `&com.seq` via `check_seq_is_comseq`) or NULL. */
static sequence *load_sequence_force_debayer(const char *name) {
	const gboolean want_debayer = mpp_should_force_debayer(name);
	const gboolean saved = com.pref.debayer.open_debayer;
	if (want_debayer) com.pref.debayer.open_debayer = TRUE;
	sequence *seq = load_sequence(name, NULL);
	com.pref.debayer.open_debayer = saved;
	return seq;
}

int process_mpp(int nb) {
	/* `pss seqname [-out=file] [-scale=N (1.0..3.0)] [-stack-percent=N]
	 *              [-stack-frames=N] [-half-box=N] [-search-width=N]
	 *              [-search-global=N] [-align=K] [-fast-changing] [-ref-percent=N]
	 *              [-min-brightness=N] [-min-contrast=N] [-min-structure=F]
	 *              [-bg-fraction=F] [-bg-blend=F] [-no-shifts] [-no-normalize]
	 *              [-noseed] [-avi-bayer=K] [-skip-failed-aps] [-32b]`
	 *
	 * Runs the mpp pipeline (Stages A + B + C) end-to-end on the given
	 * sequence and writes the stacked output to a FITS file. See
	 * pss_port_plan.md §6 for the full design. */
	if (nb < 2) {
		siril_log_error(_("pss: missing sequence name\n"));
		return CMD_WRONG_N_ARG;
	}

	sequence *seq = load_sequence_force_debayer(word[1]);
	if (!seq) return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	mpp_config_t cfg;
	mpp_config_defaults(&cfg);
	cfg.bitdepth = mpp_bitdepth_from_fits_bitpix(seq->bitpix);

	gchar *out_path = NULL;
	for (int i = 2; i < nb; i++) {
		mpp_flag_status rc = apply_mpp_flag(word[i], &cfg, &out_path,
		                                    TRUE, TRUE);
		if (rc == MPP_FLAG_OK) continue;
		const char *err = (rc == MPP_FLAG_INVALID_VALUE) ? "invalid value for" : "unknown argument";
		siril_log_error(_("pss: %s '%s'\n"), err, word[i]);
		g_free(out_path);
		return CMD_ARG_ERROR;
	}

	siril_log_message(_("pss: %d frames, %dx%d, bitdepth=%d%s\n"),
	                  seq->number, seq->rx, seq->ry, cfg.bitdepth,
	                  cfg.output_scale > 1.001 ? " (upscaled)" : "");

	mpp_run_t *run = NULL;
	int rc = mpp_analyze(seq, &cfg, &run);
	if (rc != MPP_OK) {
		siril_log_error(_("pss: Stage A failed (code %d)\n"), rc);
		g_free(out_path);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("pss: Stage A done — best=%d, %d APs, stack_size=%d\n"),
	                  run->best_frame_idx, run->aps->count, run->stack_size);

	/* Phase 9.2: write quality into Siril's regdata so the frame selector
	 * and quality plot show PSS Laplace-σ. Layer 1 for RGB (green) / 0 for
	 * mono — matches the existing register_mpp(args) default. */
	mpp_write_quality_to_regdata(seq, seq->nb_layers == 3 ? 1 : 0, run);

	/* Per-AP frame ranking — deferred from Stage A; runs at Stage B entry. */
	rc = mpp_recompute_qualities(seq, run);
	if (rc != MPP_OK) {
		siril_log_error(_("pss: per-AP frame ranking failed (code %d)\n"), rc);
		mpp_run_free(run);
		g_free(out_path);
		return CMD_GENERIC_ERROR;
	}

	rc = mpp_compute_shifts(seq, &cfg, run);
	if (rc != MPP_OK) {
		siril_log_error(_("pss: Stage B failed (code %d)\n"), rc);
		mpp_run_free(run);
		g_free(out_path);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("pss: Stage B done — %d shift failures\n"),
	                  run->shifts ? run->shifts->failure_counter : -1);

	fits stacked = {0};
	rc = mpp_stack_apply(seq, &cfg, run, &stacked);
	if (rc != MPP_OK) {
		siril_log_error(_("pss: Stage C failed (code %d)\n"), rc);
		clearfits(&stacked);
		mpp_run_free(run);
		g_free(out_path);
		return CMD_GENERIC_ERROR;
	}

	gchar *resolved_out = out_path;
	if (!resolved_out) {
		resolved_out = g_strdup_printf("%s_stacked.fit", seq->seqname);
	}
	if (savefits_unrelated(resolved_out, &stacked)) {
		siril_log_error(_("pss: failed to save %s\n"), resolved_out);
		clearfits(&stacked);
		mpp_run_free(run);
		g_free(resolved_out);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("pss: stacked image saved to %s (%dx%d)\n"),
	                  resolved_out, stacked.rx, stacked.ry);

	clearfits(&stacked);
	mpp_run_free(run);
	g_free(resolved_out);
	return CMD_OK;
}

/* `register_mpp seqname [register-side flags...]`
 *
 * Runs the mpp pipeline Stages A + B (frame ranking, global alignment, AP
 * placement, per-AP per-frame shift compute) and writes a `<seqname>.mpp`
 * sidecar in the working directory. Consumed by `stack_mpp`. Mirrors the
 * register-side flag surface of `pss`; rejects stack-only flags. */
int process_register_mpp(int nb) {
	if (nb < 2) {
		siril_log_error(_("register_mpp: missing sequence name\n"));
		return CMD_WRONG_N_ARG;
	}

	sequence *seq = load_sequence_force_debayer(word[1]);
	if (!seq) return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	mpp_config_t cfg;
	mpp_config_defaults(&cfg);
	cfg.bitdepth = mpp_bitdepth_from_fits_bitpix(seq->bitpix);

	gchar *out_path = NULL;  /* unused by register; kept for shared parser */
	for (int i = 2; i < nb; i++) {
		mpp_flag_status fs = apply_mpp_flag(word[i], &cfg, &out_path,
		                                    TRUE, FALSE);
		if (fs == MPP_FLAG_OK) continue;
		const char *err = (fs == MPP_FLAG_INVALID_VALUE) ? "invalid value for" : "unknown argument";
		siril_log_error(_("register_mpp: %s '%s'\n"), err, word[i]);
		return CMD_ARG_ERROR;
	}

	siril_log_message(_("register_mpp: %d frames, %dx%d, bitdepth=%d\n"),
	                  seq->number, seq->rx, seq->ry, cfg.bitdepth);

	mpp_run_t *run = NULL;
	int rc = mpp_analyze(seq, &cfg, &run);
	if (rc != MPP_OK) {
		siril_log_error(_("register_mpp: Stage A failed (code %d)\n"), rc);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("register_mpp: Stage A done — best=%d, %d APs, stack_size=%d\n"),
	                  run->best_frame_idx, run->aps->count, run->stack_size);

	/* Phase 9.2: surface quality through Siril regdata for the frame selector. */
	mpp_write_quality_to_regdata(seq, seq->nb_layers == 3 ? 1 : 0, run);

	/* Per-AP frame ranking — deferred from Stage A; runs at Stage B entry. */
	rc = mpp_recompute_qualities(seq, run);
	if (rc != MPP_OK) {
		siril_log_error(_("register_mpp: per-AP frame ranking failed (code %d)\n"), rc);
		mpp_run_free(run);
		return CMD_GENERIC_ERROR;
	}

	rc = mpp_compute_shifts(seq, &cfg, run);
	if (rc != MPP_OK) {
		siril_log_error(_("register_mpp: Stage B failed (code %d)\n"), rc);
		mpp_run_free(run);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("register_mpp: Stage B done — %d shift failures\n"),
	                  run->shifts ? run->shifts->failure_counter : -1);

	gchar *sidecar_path = g_strdup_printf("%s.mpp", seq->seqname);
	rc = mpp_sidecar_write(sidecar_path, run);
	if (rc != MPP_OK) {
		siril_log_error(_("register_mpp: sidecar write to %s failed (code %d)\n"), sidecar_path, rc);
		g_free(sidecar_path);
		mpp_run_free(run);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("register_mpp: sidecar written to %s\n"), sidecar_path);

	g_free(sidecar_path);
	mpp_run_free(run);
	return CMD_OK;
}

/* `stack_mpp seqname [-out=file] [-scale=N (1.0..3.0)] [-stack-percent=N]
 *                   [-stack-frames=N] [-bg-fraction=F] [-bg-blend=F]
 *                   [-skip-failed-aps]`
 *
 * Reads the `<seqname>.mpp` sidecar written by `register_mpp`, runs Stage C
 * (per-AP remap, weighted merge, cv::resize upscale, background blend, uint16
 * cast), and writes the stacked FITS. */
int process_stack_mpp(int nb) {
	if (nb < 2) {
		siril_log_error(_("stack_mpp: missing sequence name\n"));
		return CMD_WRONG_N_ARG;
	}

	sequence *seq = load_sequence_force_debayer(word[1]);
	if (!seq) return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

	gchar *sidecar_path = g_strdup_printf("%s.mpp", seq->seqname);
	mpp_run_t *run = NULL;
	int rc = mpp_sidecar_read(sidecar_path, &run);
	if (rc != MPP_OK || !run) {
		siril_log_error(_("stack_mpp: cannot read sidecar %s (code %d) — "
		                          "did you run `register_mpp` first?\n"), sidecar_path, rc);
		g_free(sidecar_path);
		return CMD_GENERIC_ERROR;
	}
	g_free(sidecar_path);

	/* The sidecar carries the cfg snapshot from register-time. Apply only the
	 * stack-time flag overrides on top of it; never touch register-time
	 * settings here as those decisions are already baked into run->aps and
	 * run->shifts. */
	gchar *out_path = NULL;
	for (int i = 2; i < nb; i++) {
		mpp_flag_status fs = apply_mpp_flag(word[i], run->cfg, &out_path,
		                                    FALSE, TRUE);
		if (fs == MPP_FLAG_OK) continue;
		const char *err = (fs == MPP_FLAG_INVALID_VALUE) ? "invalid value for" : "unknown argument";
		siril_log_error(_("stack_mpp: %s '%s'\n"), err, word[i]);
		mpp_run_free(run);
		g_free(out_path);
		return CMD_ARG_ERROR;
	}

	siril_log_message(_("stack_mpp: %d frames, %dx%d, %d APs, bitdepth=%d%s\n"),
	                  run->num_frames, run->frame_cols, run->frame_rows,
	                  run->aps->count, run->bitdepth,
	                  run->cfg->output_scale > 1.001 ? " (upscaled)" : "");

	fits stacked = {0};
	rc = mpp_stack_apply(seq, run->cfg, run, &stacked);
	if (rc != MPP_OK) {
		siril_log_error(_("stack_mpp: Stage C failed (code %d)\n"), rc);
		clearfits(&stacked);
		mpp_run_free(run);
		g_free(out_path);
		return CMD_GENERIC_ERROR;
	}

	gchar *resolved_out = out_path;
	if (!resolved_out) {
		resolved_out = g_strdup_printf("%s_mpp_stacked.fit", seq->seqname);
	}
	if (savefits_unrelated(resolved_out, &stacked)) {
		siril_log_error(_("stack_mpp: failed to save %s\n"), resolved_out);
		clearfits(&stacked);
		mpp_run_free(run);
		g_free(resolved_out);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("stack_mpp: stacked image saved to %s (%dx%d)\n"),
	                  resolved_out, stacked.rx, stacked.ry);

	clearfits(&stacked);
	mpp_run_free(run);
	g_free(resolved_out);
	return CMD_OK;
}

int process_pwd(int nb) {
	siril_log_message(_("Current working directory: '%s'\n"), com.wd);
	return CMD_OK;
}

typedef struct _pyscript_data {
	gchar *script_name;
	gchar **argv_script;
	gboolean from_cli;
	script_kind_t kind;	/* who waits for the end of the script */
	gpointer parent;	/* the Python script that does, or NULL */
} pyscript_data;

gpointer execute_python_script_wrapper(gpointer user_data) {
	pyscript_data *data = (pyscript_data*) user_data;
	processing_set_script_kind(data->kind);
	processing_set_waiting_script(data->parent);
	execute_python_script(data->script_name, TRUE, TRUE, data->argv_script, FALSE, data->from_cli, FALSE, FALSE);
	// execute_python_script() frees data->script_name
	g_strfreev(data->argv_script);
	free(data);
	return GINT_TO_POINTER(0);
}

int process_pyscript(int nb) {
	gchar *script_name = NULL;
	GStatBuf statbuf;

	gboolean async = FALSE;
	int arg_offset = 1;

	// Check for -async as first argument
	if (nb >= 1 && g_strcmp0(word[1], "-async") == 0) {
		async = TRUE;
		arg_offset = 2;
	}

	/* Scripts run synchronously by design, and a headless Siril may exit as
	 * soon as the command returns, leaving the python child orphaned.  -async
	 * used to be silently ignored in a script (the thread was joined anyway);
	 * reject it so the caller is not misled about what it does. */
	if (async && (com.script || com.headless)) {
		siril_log_error(_("pyscript -async cannot be used in a script or in headless mode\n"));
		return CMD_ARG_ERROR;
	}

	// Ensure we still have a script name
	if (nb < arg_offset) {
		return CMD_GENERIC_ERROR;
	}

	// Resolve script name
	if (g_stat(word[arg_offset], &statbuf) == 0) {
		script_name = g_strdup(word[arg_offset]);
	} else {
		GSList *path = com.pref.gui.script_path;
		while (path) {
			siril_log_debug("Searching script path: %s\n", (gchar*) path->data);
			script_name = find_file_in_directory(word[arg_offset], (gchar*) path->data);
			if (script_name)
				break;
			path = path->next;
		}
		if (!script_name) {
			script_name = find_file_recursively(word[arg_offset], siril_get_scripts_repo_path());
		}
	}

	if (script_name) {
		gchar** argv_script = NULL;

		// Number of extra args after script name
		int extra_args = nb - arg_offset;

		if (extra_args > 0) {
			argv_script = calloc(extra_args + 1, sizeof(gchar*));
			for (int i = 0; i < extra_args; i++) {
				argv_script[i] = g_strdup(word[arg_offset + 1 + i]);
			}
		}

		pyscript_data *data = calloc(1, sizeof(pyscript_data));
		data->script_name = script_name;
		data->argv_script = argv_script;
		data->from_cli = TRUE;
		data->kind = async ? NOT_A_SCRIPT : processing_script_kind();
		data->parent = async ? NULL : processing_origin();

		// Cannot use start_in_new_thread here because of the possibility of the python script
		// calling siril.cmd() and running commands that themselves require the processing thread
		// so we use a generic GThread
		gboolean already_in_a_python_script = com.python_script;

		GThread *thread = g_thread_new("pyscript_thread", execute_python_script_wrapper, data);
		// data->script_name freed by execute_python_script_wrapper

		if (!thread) {
			free(data);
			g_free(script_name);
			g_strfreev(argv_script);
			return CMD_GENERIC_ERROR;
		} else {
			// Updated condition with async
			if (com.script || (already_in_a_python_script && !async)) {
				g_thread_join(thread);
			} else {
				g_thread_unref(thread);
			}
		}

		return CMD_OK;
	} else {
		return CMD_FILE_NOT_FOUND;
	}
}

/* QHY GPS: there are two use cases:
 * 1. we have images from a QHY global shutter camera (QHY174GPS and a few others) taken with any
 * software that is able to handle the specifics of acquisition of this type of camera like the
 * calibration and that keeps the metadata in the first row of pixels.
 * 	In that case, use the `gps` command to read the metadata (in parse_gps_image()) and replace
 * 	DATE-OBS and EXPOSURE in the image (in update_fit_from_qhy_header()), with another header
 * 	(DATE-GPS) anad history indicating that this operation has been done. The metadata line is also
 * 	removed to not cause statistics problems.
 * 	The `gps -ro` command only does the first part and prints out the parsed metadata, useful to
 * 	check if the GPS works on the camera and with the acquisition software.
 *
 * 2. we have images from a QHY rolling shutter camera (QHY268M-PRO, QHY600M-PRO and a few others) taken
 * by NINA. In that case we explicitly read and manage the headers that NINA set to be able to compute
 * timestamps if needed.
 *	The command `gps 1234` will compute the timestamp of the middle of the exposure for pixel row
 *	1234 for example.
 */

int process_gps(int nb) {
        int crop_rows = 1; // used to be 6 because of a QHY bug in 2023
        if (nb == 2 || nb == 3) {
                gchar *end;
                const char *arg = word[1];
                int pix_y = g_ascii_strtoull(arg, &end, 10);
                if (end == arg) {
			if (nb > 2) { // only one of those allowed
				siril_log_message(_("Error parsing arguments, aborting.\n"));
				return CMD_ARG_ERROR;
			}
			if (!g_strcmp0(word[1], "-header")) {
				/* read from header instead of from pixels */
				struct _qhy_struct qhy_header = { 0 };
				gchar *filename = get_image_filename_no_ext(NULL, -1);
				int retval = parse_gps_from_header(gfit, filename, &qhy_header);
				g_free(filename);
				if (retval >= 0) {
					print_qhy_data(&qhy_header);
					release_qhy_struct(&qhy_header);
					if (retval) retval = CMD_INVALID_IMAGE;
					return retval;
				}
				return CMD_INVALID_IMAGE;
			}
			if (!g_strcmp0(word[1], "-ro")) {
				/* gps -ro */
				struct _qhy_struct qhy_header = { 0 };
				int retval = parse_gps_image(gfit, &qhy_header);
				if (retval >= 0) {
					print_qhy_data(&qhy_header);
					release_qhy_struct(&qhy_header);
					if (retval) retval = CMD_INVALID_IMAGE;
					return retval;
				}
				return CMD_INVALID_IMAGE;
			}
			if (g_str_has_prefix(word[1], "-crop=")) {
				gchar *end;
				char *arg = word[1] + 6;
				crop_rows = g_ascii_strtoull(arg, &end, 10);
				if (end == arg || crop_rows > 6)
					return CMD_ARG_ERROR;
			}
			else return CMD_ARG_ERROR;
		} else {
			/* gps row_number */
			if (!gfit->keywords.gps_data) {
				siril_log_message(_("The loaded image does not have the expected QHY GPS headers from NINA\n"));
				return CMD_INVALID_IMAGE;
			}
			if (pix_y < 0 || pix_y >= gfit->ry) {
				siril_log_message(_("Line is outside image\n"));
				return CMD_ARG_ERROR;
			}
			enum timestamp_type moment = EXP_MIDDLE;
			char *moment_str = "middle";
			if (nb == 3) {
				if (!g_strcmp0(word[2], "start") || !g_strcmp0(word[2], "s")) {
					moment = EXP_START;
					moment_str = "start";
				}
				else if (!g_strcmp0(word[2], "end") || !g_strcmp0(word[2], "e")) {
					moment = EXP_END;
					moment_str = "end";
				}
				else if (!g_strcmp0(word[2], "middle") || !g_strcmp0(word[2], "m")) {
					moment = EXP_MIDDLE;
				}
				else {
					siril_log_message(_("Unknown parameter %s, aborting.\n"), word[2]);
					return CMD_ARG_ERROR;
				}
			}
			GDateTime *date = get_timestamp_for_pixel(gfit->keywords.gps_data, moment, 0, pix_y);
			if (date) {
				gchar *date_str = date_time_to_FITS_date(date);
				siril_log_message(_("%4d: %s (exposure %s)\n"), pix_y, date_str, moment_str);
				g_free(date_str);
				g_date_time_unref(date);
				return CMD_OK;
			}
			return CMD_ARG_ERROR;
		}
	}
	else if (nb > 3) {
		siril_log_message(_("Error parsing arguments, aborting.\n"));
		return CMD_ARG_ERROR;
	}
	// else, no argument, extract metadata and crop
	siril_log_message(_("Extracting the metadata and cropping %d row(s) of the image\n"), crop_rows);
	return start_crop(gps_crop_area(gfit, crop_rows), TRUE);
}

int process_seq_gps_extract(int nb) {
        sequence *seq = load_sequence(word[1], NULL);
        if (!seq) return CMD_SEQUENCE_NOT_FOUND;
	if (check_seq_is_comseq(seq)) {
		free_sequence(seq, TRUE);
		seq = &com.seq;
	}

        int crop_rows = 6; // matching the QHY bug on most cameras in 2023
        if (nb == 3) {
                if (g_str_has_prefix(word[2], "-crop=")) {
                        gchar *end;
                        char *arg = word[2] + 6;
                        crop_rows = g_ascii_strtoull(arg, &end, 10);
                        if (end == arg || crop_rows > 6) {
				if (!check_seq_is_comseq(seq))
					free_sequence(seq, TRUE);
                                return CMD_ARG_ERROR;
			}
                }
                else {
			if (!check_seq_is_comseq(seq))
				free_sequence(seq, TRUE);
			return CMD_ARG_ERROR;
		}

        }
        struct generic_seq_args *args = create_default_seqargs(seq);
        args->filtering_criterion = seq_filter_included;
        args->nb_filtered_images = seq->selnum;
        args->image_hook = gps_extract_image_hook;
        args->description = "GPS metadata extraction";
        args->has_output = TRUE;
        args->output_type = get_data_type(seq->bitpix);
        args->new_seq_prefix = strdup("gps_");
        args->load_new_sequence = TRUE;
        args->user = GINT_TO_POINTER(crop_rows);
        start_in_new_thread(generic_sequence_worker, args);
        return 0;
}

int process_eqcrop(int nb) {
        int image_size;
	if (!has_wcs(gfit)) {
		siril_log_error("Cannot run this command on this image because it has no WCS data or it is not supported\n");
		return CMD_FOR_PLATE_SOLVED;
	}
	image_size = max(gfit->rx, gfit->ry);

	int arg_idx = 1;
        SirilWorldCS *coords1 = siril_world_cs_new_from_objct_ra_dec(word[arg_idx], word[arg_idx+1]);
        arg_idx += 2;
        SirilWorldCS *coords2 = siril_world_cs_new_from_objct_ra_dec(word[arg_idx], word[arg_idx+1]);
        arg_idx += 2;
        if (!coords1 || !coords2) {
                siril_log_message(_("Could not parse the coordinates\n"));
                if (coords1) siril_world_cs_unref(coords1);
                if (coords2) siril_world_cs_unref(coords2);
                return CMD_ARG_ERROR;
        }

        int minsize = 0, margin_px = INT_MAX;
        double margin_asec = DBL_MAX;
        for (int i = arg_idx; i < nb; i++) {
                gchar *end;
                if (g_str_has_prefix(word[i], "-marginpx=")) {
                        const char *arg = word[i] + 10;
                        margin_px = g_ascii_strtoull(arg, &end, 10);
                        if (end == arg || margin_px >= image_size) {
                                siril_log_error("margin in pixels is incorrect (%s)\n", word[i]);
                                siril_world_cs_unref(coords1);
                                siril_world_cs_unref(coords2);
                                return CMD_ARG_ERROR;
                        }
                }
                else if (g_str_has_prefix(word[i], "-marginasec=")) {
                        const char *arg = word[i] + 12;
                        margin_asec = g_ascii_strtod(arg, &end);
                        if (end == arg || margin_asec >= 1000000.0) {
                                siril_log_error("margin in arcsec is incorrect (%s)\n", word[i]);
                                siril_world_cs_unref(coords1);
                                siril_world_cs_unref(coords2);
                                return CMD_ARG_ERROR;
                        }
                }
                else if (g_str_has_prefix(word[i], "-minsize=")) {
                        const char *arg = word[i] + 9;
                        minsize = g_ascii_strtoull(arg, &end, 10);
                        if (end == arg || minsize >= image_size) {
                                siril_log_error("minimal size in pixels is incorrect (%s)\n", word[i]);
                                siril_world_cs_unref(coords1);
                                siril_world_cs_unref(coords2);
                                return CMD_ARG_ERROR;
                        }
                }
                else {
                        siril_log_error(_("Invalid argument %s, aborting.\n"), word[i]);
                        siril_world_cs_unref(coords1);
                        siril_world_cs_unref(coords2);
                        return CMD_ARG_ERROR;
                }
        }

        if (margin_asec != DBL_MAX && margin_px != INT_MAX) {
                siril_log_error(_("Arguments for margins in arcsec or pixels are mutually exclusive\n"));
                siril_world_cs_unref(coords1);
                siril_world_cs_unref(coords2);
                return CMD_ARG_ERROR;
        }
        if (margin_asec == DBL_MAX && margin_px == INT_MAX)
                margin_px = 10;         // set a default margin value, 10 pixels

	double ra1 = siril_world_cs_get_alpha(coords1), dec1 = siril_world_cs_get_delta(coords1), ra2 = siril_world_cs_get_alpha(coords2), dec2 = siril_world_cs_get_delta(coords2);
	siril_world_cs_unref(coords1);
	siril_world_cs_unref(coords2);

	rectangle area;
	if (eqcrop_area(ra1, dec1, ra2, dec2, margin_px, margin_asec, minsize, gfit, &area))
		return CMD_GENERIC_ERROR;
	return start_crop(area, FALSE);
}

int process_catmag_mono(int nb) {
	// catmag [reftemp] [dtemp]
	/* find stars in image to set aperture photometry parameters and get the number of stars, gets
	 * NOMAD stars for the plate solved image, keep only those with B-V within [refbv-dbv, refbv+dbf]
	 * if provided and those bright enough to keep the same number as detected stars in the image,
	 * find the best fit for the magnitude offset for all measured and valid stars.
	 * Sun has a B-V of 0.65
	 */
	if (!has_wcs(gfit)) {
		siril_log_error(_("Image is not plate solved!\n"));
		return CMD_FOR_PLATE_SOLVED;
	}
	struct catmag_data *args = calloc(1, sizeof(struct catmag_data));
	gboolean limit_temperature = FALSE;
	float refT = 5555.0f, dT = 500.0f;
	if (nb > 1) { refT = g_ascii_strtod(word[1], NULL); limit_temperature = TRUE; }
	if (nb > 2) dT = g_ascii_strtod(word[2], NULL);

	if (limit_temperature && (refT < 2000.0f || refT > 10000.0f || dT < 10.0f || dT > 3000.0f)) {
		siril_log_error(_("Reference temperature is out of usual range [2000, 10000]K\n"));
		free(args);
		return CMD_ARG_ERROR;
	}

	if (local_gaia_available()) {
		args->refT = refT;
		args->dT = dT;
		args->limit_temperature = limit_temperature;
		args->catalogue = CAT_LOCAL_GAIA_ASTRO;
	}
	else if (local_kstars_available()) {
		gboolean limit_BV = FALSE;
		float refBV = 0.0f, dBV = 0.5f;
		if (limit_temperature) {
			refBV = T_to_BV(refT);
			limit_BV = TRUE;
			dBV = (T_to_BV(refT - dT) - T_to_BV(refT + dT)) / 2.0;
			siril_log_message(_("Converted provided temperatures to reference B-V of %.2f and dB-V of %.3f\n"), refBV, dBV);
		}

		if (limit_BV && (refBV < -0.5f || refBV > 1.5f || dBV < 0.001f || dBV > 2.0f)) {
			siril_log_error(_("Reference B-V index is out of usual range [-0.5, 1.5]\n"));
			free(args);
			return CMD_ARG_ERROR;
		}
		args->refBV = refBV;
		args->dBV = dBV;
		args->limit_BV = limit_BV;
		args->catalogue = CAT_LOCAL_KSTARS;
	}
	else {
		if (!is_online()) {
			siril_log_error(_("local catalogues not found and offline mode is enabled, cannot proceed\n"));
			free(args);
			return CMD_GENERIC_ERROR;
		}
		args->refT = refT;
		args->dT = dT;
		args->limit_temperature = limit_temperature;
		args->catalogue = CAT_GAIADR3;
	}
	args->fit = gfit;
	if (!start_in_new_thread(catmag_mono_worker, args)) {
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return 0;
}

// Process functions refactored

/* Forward decl of the layer-arg parser (defined further down in the
 * flis_* command block).  Lets the mask_from_* commands share the same
 * <id|"name"> resolution as the rest of the FLIS surface. */
static flis_layer_t *resolve_layer_arg(const char *arg);

/* Parse the value of a -layermask=<id|"name"> option.  Returns the
 * resolved layer's stable item_id, or 0 on failure (logging the cause).
 * Used by every mask_from_* command to honour the routing contract:
 * when present, the mask is stored on the named layer's lmask instead
 * of gfit's processing mask. */
static gint parse_layermask_value(const char *arg) {
	if (!is_current_image_flis()) {
		siril_log_error(_("-layermask= requires a FLIS image to be loaded\n"));
		return 0;
	}
	flis_layer_t *lay = resolve_layer_arg(arg);
	return lay ? lay->item_id : 0;
}

int process_mask_from_stars(int nb) {
	int argidx = 1;
	float r = 0.f, feather = 0.f;
	gboolean invert = FALSE;
	int bitdepth = com.pref.default_mask_bitpix;
	gint target_layer_id = 0;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-invert")) {
			invert = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-layermask=")) {
			target_layer_id = parse_layermask_value(word[argidx] + 11);
			if (!target_layer_id) return CMD_ARG_ERROR;
		}
		else if (g_str_has_prefix(word[argidx], "-r=")) {
			char *arg = word[argidx] + 3;
			r = g_ascii_strtod(arg, &end);
			if (arg == end || r <= 0.0f) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-feather=")) {
			char *arg = word[argidx] + 9;
			feather = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-bitdepth=")) {
			char *arg = word[argidx] + 10;
			bitdepth = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || (bitdepth != 8 && bitdepth != 16 && bitdepth != 32)) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		argidx++;
	}

	mask_from_stars_data *data = new_mask_from_stars_data();

	data->r = r;
	data->feather = feather;
	data->invert = invert;
	data->bitdepth = bitdepth;
	if (op_descriptor_refuses(&op_desc_mask_from_stars, data)) {
		data->destroy_fn(data);
		return CMD_ARG_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_stars;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->mask_creation = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->target_layer_id = target_layer_id;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_from_channel(int nb) {
	int argidx = 1;
	int channel = -1;
	gboolean autostretch = FALSE;
	gboolean invert = FALSE;
	int bitdepth = com.pref.default_mask_bitpix;
	gchar *filename = NULL;
	gint target_layer_id = 0;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-autostretch")) {
			autostretch = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-invert")) {
			invert = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-layermask=")) {
			target_layer_id = parse_layermask_value(word[argidx] + 11);
			if (!target_layer_id) return CMD_ARG_ERROR;
		}
		else if (g_str_has_prefix(word[argidx], "-channel=")) {
			char *arg = word[argidx] + 9;
			channel = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || channel < 0 || channel > 2) {
				siril_log_error(_("Invalid argument %s, channel must be 0-2, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-bitdepth=")) {
			char *arg = word[argidx] + 10;
			bitdepth = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || (bitdepth != 8 && bitdepth != 16 && bitdepth != 32)) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-filename=")) {
			filename = word[argidx] + 10;
		}
		argidx++;
	}

	if (channel == -1) {
		siril_log_error(_("Channel parameter (-channel=) is required, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	mask_from_channel_data *data = calloc(1, sizeof(mask_from_channel_data));

	data->channel = channel;
	data->autostretch = autostretch;
	data->invert = invert;
	data->bitpix = (uint8_t)bitdepth;
	/* `filename` borrows from the command-word array; the struct owns a copy. */
	data->filename = g_strdup(filename);
	data->destroy_fn = mask_from_channel_data_free;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_channel;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->mask_creation = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->target_layer_id = target_layer_id;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_from_lum(int nb) {
	int argidx = 1;
	float rw = -1.f, gw = -1.f, bw = -1.f;
	gboolean autostretch = FALSE;
	gboolean invert = FALSE;
	gboolean use_human = FALSE;
	gboolean use_even = FALSE;
	int bitdepth = com.pref.default_mask_bitpix;
	gchar *filename = NULL;
	gint target_layer_id = 0;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-autostretch")) {
			autostretch = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-invert")) {
			invert = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-layermask=")) {
			target_layer_id = parse_layermask_value(word[argidx] + 11);
			if (!target_layer_id) return CMD_ARG_ERROR;
		}
		else if (g_str_has_prefix(word[argidx], "-human")) {
			use_human = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-even")) {
			use_even = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-rw=")) {
			char *arg = word[argidx] + 4;
			rw = g_ascii_strtod(arg, &end);
			if (arg == end || rw < 0.0f || rw > 1.0f) {
				siril_log_error(_("Invalid argument %s, red weight must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-gw=")) {
			char *arg = word[argidx] + 4;
			gw = g_ascii_strtod(arg, &end);
			if (arg == end || gw < 0.0f || gw > 1.0f) {
				siril_log_error(_("Invalid argument %s, green weight must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-bw=")) {
			char *arg = word[argidx] + 4;
			bw = g_ascii_strtod(arg, &end);
			if (arg == end || bw < 0.0f || bw > 1.0f) {
				siril_log_error(_("Invalid argument %s, blue weight must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-bitdepth=")) {
			char *arg = word[argidx] + 10;
			bitdepth = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || (bitdepth != 8 && bitdepth != 16 && bitdepth != 32)) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-filename=")) {
			filename = word[argidx] + 10;
		}
		argidx++;
	}

	if (use_human && use_even) {
		siril_log_error(_("Cannot specify both -human and -even options, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if ((use_human || use_even) && (rw >= 0.f || gw >= 0.f || bw >= 0.f)) {
		siril_log_error(_("Cannot specify custom weights with -human or -even options, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	gboolean has_custom_weights = (rw >= 0.f || gw >= 0.f || bw >= 0.f);
	if (has_custom_weights && !(rw >= 0.f && gw >= 0.f && bw >= 0.f)) {
		siril_log_error(_("All three weights (-rw, -gw, -bw) must be specified, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (use_human) {
		rw = 0.2126f;
		gw = 0.7152f;
		bw = 0.0722f;
	}
	else if (use_even) {
		rw = 0.3333f;
		gw = 0.3333f;
		bw = 0.3334f;
	}
	else if (!has_custom_weights) {
		rw = 0.2126f;
		gw = 0.7152f;
		bw = 0.0722f;
	}

	mask_from_lum_data *data = calloc(1, sizeof(mask_from_lum_data));

	data->rw = rw;
	data->gw = gw;
	data->bw = bw;
	data->autostretch = autostretch;
	data->invert = invert;
	data->use_human = use_human;
	data->use_even = use_even;
	data->bitpix = (uint8_t)bitdepth;
	/* `filename` borrows from the command-word array; the struct owns a copy. */
	data->filename = g_strdup(filename);
	data->destroy_fn = mask_from_lum_data_free;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_luminance;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->mask_creation = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->target_layer_id = target_layer_id;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_clear_mask(int nb) {
	if (!gfit || !gfit->mask)
		return CMD_OK;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	if (!args) {
		PRINT_ALLOC_ERR;
		return CMD_ALLOC_ERROR;
	}
	args->fit = gfit;
	args->op = &op_desc_mask_clear;
	args->verbose = TRUE;
	args->command = TRUE;
	if (!start_in_new_thread(generic_mask_worker, args)) {
		free(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_threshold(int nb) {
	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}
	float maxrange;
	switch (gfit->mask->bitpix) {
		case 8:
			maxrange = 255.f;
			break;
		case 16:
			maxrange = 65535.f;
			break;
		case 32:
			maxrange = 1.f;
			break;
		default:
			siril_log_error(_("Unknown mask bit depth, aborting.\n"));
			return CMD_GENERIC_ERROR;
	}
	int argidx = 1;
	float lo = 0.f, hi = maxrange, fr = 0.f;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-lo=")) {
			char *arg = word[argidx] + 4;
			lo = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-hi=")) {
			char *arg = word[argidx] + 4;
			hi = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-fr=")) {
			char *arg = word[argidx] + 4;
			fr = g_ascii_strtod(arg, &end);
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		argidx++;
	}

	if (fr > maxrange) {
		siril_log_error(_("Feathering range is outside mask value range, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	mask_thresh_data *data = calloc(1, sizeof(mask_thresh_data));

	// mask_threshold() scales the limits if they are in [0, 1]
	data->min_val = lo;
	data->max_val = hi;
	data->range = fr >= 1.f ? fr : fr * maxrange;
	if (op_descriptor_refuses(&op_desc_mask_threshold, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_threshold;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_blur_mask(int nb) {
	int argidx = 1;
	float radius = -1.f;
	gboolean given = FALSE;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-r=")) {
			char *arg = word[argidx] + 3;
			radius = g_ascii_strtod(arg, &end);
			given = TRUE;
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		argidx++;
	}

	if (!given) {
		siril_log_error(_("Radius parameter (-radius=) is required, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	mask_blur_data *data = calloc(1, sizeof(mask_blur_data));

	data->radius = radius;
	if (op_descriptor_refuses(&op_desc_mask_blur, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_blur;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_feather_mask(int nb) {
	int argidx = 1;
	float distance = -1.f;
	gboolean given = FALSE;
	feather_mode mode = FEATHER_OUTER;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-dist=")) {
			char *arg = word[argidx] + 6;
			distance = g_ascii_strtod(arg, &end);
			given = TRUE;
			if (arg == end) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-mode=")) {
			char *arg = word[argidx] + 6;
			if (g_ascii_strcasecmp(arg, "inner") == 0) {
				mode = FEATHER_INNER;
			}
			else if (g_ascii_strcasecmp(arg, "outer") == 0) {
				mode = FEATHER_OUTER;
			}
			else if (g_ascii_strcasecmp(arg, "edge") == 0) {
				mode = FEATHER_EDGE;
			}
			else {
				siril_log_error(_("Invalid argument %s, mode must be 'inner', 'outer', or 'edge', aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		argidx++;
	}

	if (!given) {
		siril_log_error(_("Distance parameter (-distance=) is required, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	mask_feather_data *data = calloc(1, sizeof(mask_feather_data));

	data->distance = distance;
	data->mode = mode;
	if (op_descriptor_refuses(&op_desc_mask_feather, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_feather;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_fmul(int nb) {
	float factor = -1.f;
	char *end;

	char *arg = word[1];
	factor = g_ascii_strtod(arg, &end);
	if (arg == end) {
		siril_log_error(_("Invalid argument %s, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}

	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	mask_fmul_data *data = calloc(1, sizeof(mask_fmul_data));

	data->factor = factor;
	if (op_descriptor_refuses(&op_desc_mask_multiply, data)) {
		free(data);
		return CMD_ARG_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_multiply;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_invert_mask(int nb) {
	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_invert;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = NULL;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_autostretch_mask(int nb) {
	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_autostretch;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = NULL;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_bitpix(int nb) {
	uint8_t bitpix;
	char* end;
	char* arg = word[1];

	size_t bitdepth = g_ascii_strtoull(arg, &end, 10);
	if (arg == end || (bitdepth != 8 && bitdepth != 16 && bitdepth != 32)) {
		siril_log_error(_("Invalid argument %s, bitdepth must be 8, 16 or 32, aborting.\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	bitpix = (uint8_t) bitdepth;

	if (!gfit->mask || !gfit->mask->data) {
		siril_log_error(_("No mask present, aborting.\n"));
		return CMD_GENERIC_ERROR;
	}

	mask_bitpix_data *data = calloc(1, sizeof(mask_bitpix_data));

	data->bitpix = bitpix;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_bitpix;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

int process_mask_from_color(int nb) {
	int argidx = 1;
	float chrom_center_r = -1.f, chrom_center_g = -1.f, chrom_center_b = -1.f;
	float chrom_tolerance = -1.f;
	float lum_min = 0.f, lum_max = 1.f;
	int feather_radius = 0;
	gboolean invert = FALSE;
	int bitdepth = com.pref.default_mask_bitpix;
	gint target_layer_id = 0;
	char *end;

	while (argidx < nb) {
		if (g_str_has_prefix(word[argidx], "-invert")) {
			invert = TRUE;
		}
		else if (g_str_has_prefix(word[argidx], "-layermask=")) {
			target_layer_id = parse_layermask_value(word[argidx] + 11);
			if (!target_layer_id) return CMD_ARG_ERROR;
		}
		else if (g_str_has_prefix(word[argidx], "-cr=")) {
			char *arg = word[argidx] + 4;
			chrom_center_r = g_ascii_strtod(arg, &end);
			if (arg == end || chrom_center_r < 0.0f || chrom_center_r > 1.0f) {
				siril_log_error(_("Invalid argument %s, chroma center red must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-cg=")) {
			char *arg = word[argidx] + 4;
			chrom_center_g = g_ascii_strtod(arg, &end);
			if (arg == end || chrom_center_g < 0.0f || chrom_center_g > 1.0f) {
				siril_log_error(_("Invalid argument %s, chroma center green must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-cb=")) {
			char *arg = word[argidx] + 4;
			chrom_center_b = g_ascii_strtod(arg, &end);
			if (arg == end || chrom_center_b < 0.0f || chrom_center_b > 1.0f) {
				siril_log_error(_("Invalid argument %s, chroma center blue must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-tol=")) {
			char *arg = word[argidx] + 5;
			chrom_tolerance = g_ascii_strtod(arg, &end);
			if (arg == end || chrom_tolerance < 0.0f || chrom_tolerance > 1.0f) {
				siril_log_error(_("Invalid argument %s, chroma tolerance must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-lum_min=")) {
			char *arg = word[argidx] + 9;
			lum_min = g_ascii_strtod(arg, &end);
			if (arg == end || lum_min < 0.0f || lum_min > 1.0f) {
				siril_log_error(_("Invalid argument %s, luminance minimum must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-lum_max=")) {
			char *arg = word[argidx] + 9;
			lum_max = g_ascii_strtod(arg, &end);
			if (arg == end || lum_max < 0.0f || lum_max > 1.0f) {
				siril_log_error(_("Invalid argument %s, luminance maximum must be 0-1, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-fr=")) {
			char *arg = word[argidx] + 4;
			feather_radius = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || feather_radius < 0) {
				siril_log_error(_("Invalid argument %s, feather radius must be >= 0, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		else if (g_str_has_prefix(word[argidx], "-bitdepth=")) {
			char *arg = word[argidx] + 10;
			bitdepth = (int) g_ascii_strtoull(arg, &end, 10);
			if (arg == end || (bitdepth != 8 && bitdepth != 16 && bitdepth != 32)) {
				siril_log_error(_("Invalid argument %s, aborting.\n"), word[argidx]);
				return CMD_ARG_ERROR;
			}
		}
		argidx++;
	}

	if (chrom_center_r < 0.f || chrom_center_g < 0.f || chrom_center_b < 0.f) {
		siril_log_error(_("All three chroma center values (-cr, -cg, -cb) must be specified, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (chrom_tolerance < 0.f) {
		siril_log_error(_("Chroma tolerance (-tolerance) must be specified, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	if (lum_min > lum_max) {
		siril_log_error(_("Luminance minimum cannot be greater than luminance maximum, aborting.\n"));
		return CMD_ARG_ERROR;
	}

	mask_from_color_data *data = calloc(1, sizeof(mask_from_color_data));

	data->chrom_center_r = chrom_center_r;
	data->chrom_center_g = chrom_center_g;
	data->chrom_center_b = chrom_center_b;
	data->chrom_tolerance = chrom_tolerance;
	data->lum_min = lum_min;
	data->lum_max = lum_max;
	data->feather_radius = feather_radius;
	data->invert = invert;
	data->bitpix = (uint8_t)bitdepth;

	struct generic_mask_args *args = calloc(1, sizeof(struct generic_mask_args));
	args->fit =  gfit;
	args->op = &op_desc_mask_from_color;
	args->idle_function = NULL;
	args->verbose = TRUE;
	args->command = TRUE;
	args->mask_creation = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	args->target_layer_id = target_layer_id;

	if (!start_in_new_thread(generic_mask_worker, args)) {
		free_generic_mask_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* ===========================================================================
 * FLIS introspection commands
 * ===========================================================================
 *
 * Five read-only commands that expose FLIS state to scripts and to the
 * command console: a .ssf script can open a FLIS, dump its structure to CSV, run
 * an operation, and diff the post-state CSV against a golden file.  The
 * commands run from the command thread, take no locks beyond reading
 * com.uniq, and never mutate state.
 *
 *   flis_info               Canvas dimensions, layer/group count, ICC presence.
 *   flis_layer_list         Tabular dump of every layer.  -format=text|csv.
 *   flis_group_list         Tabular dump of every group.  -format=text|csv.
 *   flis_layer_info <id|"name">   Verbose dump of one layer.
 *   flis_group_info <gid|"name">  Verbose dump of one group.
 *
 * The REQ_CMD_FLIS_IMAGE prerequisite is set on all five; the parser
 * refuses each with a uniform "command requires a FLIS layered image"
 * message when no FLIS is loaded.
 */

/* Map a flis_blend_mode_t to its name in the file format. */
static const char *flis_blend_mode_name(flis_blend_mode_t m) {
	switch (m) {
		case FLIS_BLEND_NORMAL:       return "NORMAL";
		case FLIS_BLEND_MULTIPLY:     return "MULTIPLY";
		case FLIS_BLEND_SCREEN:       return "SCREEN";
		case FLIS_BLEND_OVERLAY:      return "OVERLAY";
		case FLIS_BLEND_SOFT_LIGHT:   return "SOFT_LIGHT";
		case FLIS_BLEND_HARD_LIGHT:   return "HARD_LIGHT";
		case FLIS_BLEND_COLOR_DODGE:  return "COLOR_DODGE";
		case FLIS_BLEND_COLOR_BURN:   return "COLOR_BURN";
		case FLIS_BLEND_DARKEN:       return "DARKEN";
		case FLIS_BLEND_LIGHTEN:      return "LIGHTEN";
		case FLIS_BLEND_DIFFERENCE:   return "DIFFERENCE";
		case FLIS_BLEND_EXCLUSION:    return "EXCLUSION";
		case FLIS_BLEND_HUE:          return "HUE";
		case FLIS_BLEND_SATURATION:   return "SATURATION";
		case FLIS_BLEND_COLOR:        return "COLOR";
		case FLIS_BLEND_LUMINOSITY:   return "LUMINOSITY";
		case FLIS_BLEND_CHROMA:       return "LRGB_COLOR";
		case FLIS_BLEND_PASS_THROUGH: return "PASS_THROUGH";
	}
	return "?";
}

/* Reverse of flis_blend_mode_name — case-insensitive lookup.  Returns
 * the matched mode or 0 (= invalid) on miss; caller checks. */
static flis_blend_mode_t flis_blend_mode_from_name(const char *s) {
	if (!s) return 0;
	if (!g_ascii_strcasecmp(s, "NORMAL"))       return FLIS_BLEND_NORMAL;
	if (!g_ascii_strcasecmp(s, "MULTIPLY"))     return FLIS_BLEND_MULTIPLY;
	if (!g_ascii_strcasecmp(s, "SCREEN"))       return FLIS_BLEND_SCREEN;
	if (!g_ascii_strcasecmp(s, "OVERLAY"))      return FLIS_BLEND_OVERLAY;
	if (!g_ascii_strcasecmp(s, "SOFT_LIGHT"))   return FLIS_BLEND_SOFT_LIGHT;
	if (!g_ascii_strcasecmp(s, "HARD_LIGHT"))   return FLIS_BLEND_HARD_LIGHT;
	if (!g_ascii_strcasecmp(s, "COLOR_DODGE"))  return FLIS_BLEND_COLOR_DODGE;
	if (!g_ascii_strcasecmp(s, "COLOR_BURN"))   return FLIS_BLEND_COLOR_BURN;
	if (!g_ascii_strcasecmp(s, "DARKEN"))       return FLIS_BLEND_DARKEN;
	if (!g_ascii_strcasecmp(s, "LIGHTEN"))      return FLIS_BLEND_LIGHTEN;
	if (!g_ascii_strcasecmp(s, "DIFFERENCE"))   return FLIS_BLEND_DIFFERENCE;
	if (!g_ascii_strcasecmp(s, "EXCLUSION"))    return FLIS_BLEND_EXCLUSION;
	if (!g_ascii_strcasecmp(s, "HUE"))          return FLIS_BLEND_HUE;
	if (!g_ascii_strcasecmp(s, "SATURATION"))   return FLIS_BLEND_SATURATION;
	if (!g_ascii_strcasecmp(s, "COLOR"))        return FLIS_BLEND_COLOR;
	if (!g_ascii_strcasecmp(s, "LUMINOSITY"))   return FLIS_BLEND_LUMINOSITY;
	if (!g_ascii_strcasecmp(s, "LRGB_COLOR"))   return FLIS_BLEND_CHROMA;
	if (!g_ascii_strcasecmp(s, "CHROMA"))       return FLIS_BLEND_CHROMA;
	if (!g_ascii_strcasecmp(s, "PASS_THROUGH")) return FLIS_BLEND_PASS_THROUGH;
	return 0;
}

/* Parse on / off / true / false / 1 / 0 → gboolean; returns -1 on
 * invalid input. */
static int parse_bool_arg(const char *s) {
	if (!s) return -1;
	if (!g_ascii_strcasecmp(s, "on")  || !g_ascii_strcasecmp(s, "true")  || !strcmp(s, "1")) return 1;
	if (!g_ascii_strcasecmp(s, "off") || !g_ascii_strcasecmp(s, "false") || !strcmp(s, "0")) return 0;
	return -1;
}

/* A whole number in [@min, @max], and nothing else */
static gboolean parse_int_arg(const char *s, gint min, gint max, gint *out) {
	char *end = NULL;
	errno = 0;
	const gint64 v = s ? g_ascii_strtoll(s, &end, 10) : 0;
	if (!s || end == s || *end || errno || v < min || v > max)
		return FALSE;
	*out = (gint)v;
	return TRUE;
}

/* A number in [@min, @max], and nothing else; not nan */
static gboolean parse_double_arg(const char *s, double min, double max, double *out) {
	char *end = NULL;
	const double v = s ? g_ascii_strtod(s, &end) : 0.;
	if (!s || end == s || *end || !(v >= min && v <= max))
		return FALSE;
	*out = v;
	return TRUE;
}

/* TRUE, with an error, if there are arguments after the first @known ones */
static gboolean flis_refuse_more_args(int nb, int known) {
	for (int i = known + 1; i < nb; i++) {
		if (word[i] && *word[i]) {
			siril_log_error(_("%s: unknown argument '%s'\n"), word[0], word[i]);
			return TRUE;
		}
	}
	return FALSE;
}

/* @s as a field of a CSV file; to g_free() */
static gchar *csv_quoted(const char *s) {
	GString *out = g_string_new("\"");
	for (; s && *s; s++) {
		if (*s == '"')
			g_string_append_c(out, '"');
		g_string_append_c(out, *s);
	}
	return g_string_free(g_string_append_c(out, '"'), FALSE);
}

/* Resolve an argument that is either a positive integer (item_id) or a
 * layer name in double quotes, e.g. `flis_layer_info 3` or
 * `flis_layer_info "Ha Narrowband"`.  Returns the layer or NULL with an
 * error logged. */
/* An identifier is either a bare item id or a name, and the name may arrive
 * quoted or not depending which parser path it came down.  Shared by the layer
 * and group resolvers and by the one that accepts either. */
static gboolean flis_ident_all_digits(const char *arg) {
	if (!arg || !*arg) return FALSE;
	for (const char *p = arg; *p; p++) if (!g_ascii_isdigit(*p)) return FALSE;
	return TRUE;
}

static gchar *flis_ident_unquote(const char *arg) {
	gchar *trimmed = g_strdup(arg);
	size_t len = strlen(trimmed);
	if (len >= 2 && trimmed[0] == '"' && trimmed[len-1] == '"') {
		trimmed[len-1] = '\0';
		memmove(trimmed, trimmed + 1, len - 1);
	}
	/* the layer has the name as it fits in the file */
	gchar *stored = flis_name_shortened(trimmed, "");
	g_free(trimmed);
	return stored;
}

static flis_group_t *flis_group_get_by_name(const char *name) {
	for (GSList *l = com.uniq ? com.uniq->groups : NULL; l; l = l->next) {
		flis_group_t *cand = (flis_group_t *)l->data;
		if (cand && cand->name && !strcmp(cand->name, name))
			return cand;
	}
	return NULL;
}

static flis_layer_t *resolve_layer_arg(const char *arg) {
	if (!arg || !*arg) {
		siril_log_error(_("flis: layer identifier required\n"));
		return NULL;
	}
	/* Integer form: digits only */
	if (flis_ident_all_digits(arg)) {
		gint64 id64 = g_ascii_strtoll(arg, NULL, 10);
		if (id64 <= 0 || id64 > G_MAXINT) {
			siril_log_error(_("flis: layer id '%s' out of range\n"), arg);
			return NULL;
		}
		gint id = (gint)id64;
		flis_layer_t *l = flis_layer_get_by_id(id);
		if (!l) siril_log_error(_("flis: no layer with id %d\n"), id);
		return l;
	}
	/* Name form: strip surrounding quotes if present (the command parser
	 * may or may not have done this for us depending on path). */
	gchar *trimmed = flis_ident_unquote(arg);
	flis_layer_t *l = flis_layer_get_by_name(trimmed);
	if (!l) siril_log_error(_("flis: no layer named \"%s\"\n"), trimmed);
	g_free(trimmed);
	return l;
}

static flis_group_t *resolve_group_arg(const char *arg) {
	if (!arg || !*arg) {
		siril_log_error(_("flis: group identifier required\n"));
		return NULL;
	}
	if (flis_ident_all_digits(arg)) {
		gint id = 0;
		flis_group_t *g = parse_int_arg(arg, 1, G_MAXINT, &id) ? flis_group_get_by_id(id) : NULL;
		if (!g) siril_log_error(_("flis: no group with id %s\n"), arg);
		return g;
	}
	gchar *trimmed = flis_ident_unquote(arg);
	flis_group_t *g = flis_group_get_by_name(trimmed);
	if (!g) siril_log_error(_("flis: no group named \"%s\"\n"), trimmed);
	g_free(trimmed);
	return g;
}

/* Resolve an identifier that may name EITHER a layer or a group.  The panel's
 * Blend dropdown serves both, and an LRGB stack wants Chroma on the group
 * holding R, G and B rather than on any one of them, so the command that
 * mirrors that dropdown has to accept both too.  Item ids are unique across
 * layers and groups, so an integer is unambiguous; a bare name is looked for
 * among layers first, which is the older meaning of the argument.  Exactly one
 * of @lay / @grp is set on success. */
static gboolean resolve_layer_or_group_arg(const char *arg, const char *cmdname,
                                           flis_layer_t **lay,
                                           flis_group_t **grp) {
	*lay = NULL;
	*grp = NULL;
	if (!arg || !*arg) {
		siril_log_error(_("%s: layer or group identifier required\n"), cmdname);
		return FALSE;
	}
	if (flis_ident_all_digits(arg)) {
		gint64 id64 = g_ascii_strtoll(arg, NULL, 10);
		if (id64 > 0 && id64 <= G_MAXINT) {
			*lay = flis_layer_get_by_id((gint)id64);
			if (!*lay) *grp = flis_group_get_by_id((gint)id64);
		}
		if (!*lay && !*grp)
			siril_log_error(_("%s: no layer or group with id %s\n"), cmdname, arg);
		return (*lay || *grp);
	}
	gchar *name = flis_ident_unquote(arg);
	*lay = flis_layer_get_by_name(name);
	if (!*lay)
		*grp = flis_group_get_by_name(name);
	if (!*lay && !*grp)
		siril_log_error(_("%s: no layer or group named \"%s\"\n"), cmdname, name);
	g_free(name);
	return (*lay || *grp);
}

/* Parse -format=text|csv option from word[1..nb-1]; default text. */
static int parse_format_arg(int nb) {
	for (int i = 1; i < nb; i++) {
		if (!word[i] || !*word[i]) continue;
		if (!g_str_has_prefix(word[i], "-format=")) {
			siril_log_error(_("%s: unknown argument '%s'\n"), word[0], word[i]);
			return -1;
		}
		const char *v = word[i] + 8;
		if (!g_ascii_strcasecmp(v, "csv"))  return 1;
		if (!g_ascii_strcasecmp(v, "text")) return 0;
		/* word[0] is the invoking command (flis_layer_list or
		 * flis_group_list) — don't hard-code one of them. */
		siril_log_error(_("%s: -format= must be text or csv\n"), word[0]);
		return -1;
	}
	return 0;
}

int process_flis_info(int nb) {
	if (flis_refuse_more_args(nb, 0)) return CMD_ARG_ERROR;
	guint nl = flis_layer_count();
	guint ng = flis_group_count();
	guint cw = flis_canvas_rx();
	guint ch = flis_canvas_ry();
	const gboolean icc = current_icc_profile() != NULL;
	siril_log_info(_("FLIS image: canvas %ux%u, layers=%u, groups=%u, ICC=%s\n"),
	               cw, ch, nl, ng, icc ? "yes" : "no");
	if (com.uniq->filename)
		siril_log_info(_("  source: %s\n"), com.uniq->filename);
	return CMD_OK;
}

int process_flis_layer_list(int nb) {
	int fmt = parse_format_arg(nb);
	if (fmt < 0) return CMD_ARG_ERROR;
	gboolean csv = (fmt == 1);

	if (csv) {
		siril_log_message("id,order,name,model,blend,opacity,visible,locked,has_tint,tint_r,tint_g,tint_b,has_lmask,lmask_active,group_id,pos_x,pos_y\n");
	} else {
		siril_log_info(_("%4s %5s %-24s %4s %-12s %5s %3s %3s %4s %4s %3s\n"),
		               "id", "order", "name", "mdl", "blend", "opac", "vis", "lck",
		               "tint", "lmsk", "grp");
	}
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		flis_layer_t *lay = (flis_layer_t *)l->data;
		if (!lay) continue;
		const char *mdl = (lay->fit && lay->fit->naxes[2] == 3) ? "RGB" : "MONO";
		const char *blend = flis_blend_mode_name(lay->blend_mode);
		if (csv) {
			gchar *name = csv_quoted(lay->layer_name);
			siril_log_message("%d,%d,%s,%s,%s,%.4f,%d,%d,%d,%.4f,%.4f,%.4f,%d,%d,%d,%d,%d\n",
			                  lay->item_id, lay->layer_order, name,
			                  mdl, blend, (double)lay->opacity,
			                  lay->visible ? 1 : 0, lay->locked ? 1 : 0,
			                  lay->has_tint ? 1 : 0,
			                  lay->layer_tint.r, lay->layer_tint.g, lay->layer_tint.b,
			                  lay->lmask ? 1 : 0, lay->lmask_active ? 1 : 0,
			                  lay->group_id, lay->position_x, lay->position_y);
			g_free(name);
		} else {
			siril_log_info(_("%4d %5d %-24.24s %4s %-12s %5.2f %3s %3s %4s %4s %3d\n"),
			               lay->item_id, lay->layer_order,
			               lay->layer_name ? lay->layer_name : "",
			               mdl, blend, (double)lay->opacity,
			               lay->visible ? "yes" : "no",
			               lay->locked ? "yes" : "no",
			               lay->has_tint ? "yes" : "no",
			               lay->lmask ? (lay->lmask_active ? "on" : "off") : "no",
			               lay->group_id);
		}
	}
	return CMD_OK;
}

int process_flis_group_list(int nb) {
	int fmt = parse_format_arg(nb);
	if (fmt < 0) return CMD_ARG_ERROR;
	gboolean csv = (fmt == 1);

	if (csv) {
		siril_log_message("id,name,visible,opacity,blend,members,collapsed\n");
	} else {
		siril_log_info(_("%4s %-24s %3s %5s %-12s %7s %3s\n"),
		               "id", "name", "vis", "opac", "blend", "members", "col");
	}
	for (GSList *l = com.uniq->groups; l; l = l->next) {
		flis_group_t *grp = (flis_group_t *)l->data;
		if (!grp) continue;
		guint members = 0;
		for (GSList *m = com.uniq->layers; m; m = m->next) {
			flis_layer_t *lay = (flis_layer_t *)m->data;
			if (lay && lay->group_id == grp->item_id) members++;
		}
		const char *blend = flis_blend_mode_name(grp->blend_mode);
		if (csv) {
			gchar *name = csv_quoted(grp->name);
			siril_log_message("%d,%s,%d,%.4f,%s,%u,%d\n",
			                  grp->item_id, name,
			                  grp->visible ? 1 : 0, (double)grp->opacity, blend,
			                  members, grp->collapsed ? 1 : 0);
			g_free(name);
		} else {
			siril_log_info(_("%4d %-24.24s %3s %5.2f %-12s %7u %3s\n"),
			               grp->item_id, grp->name ? grp->name : "",
			               grp->visible ? "yes" : "no", (double)grp->opacity, blend,
			               members, grp->collapsed ? "yes" : "no");
		}
	}
	return CMD_OK;
}

/* The parameters without the colour profiles in them, which can take a million
 * characters.  All else is complete: flis_amend needs it so. */
static gchar *params_to_show(const char *params) {
	const size_t max_shown = 1024;
	GString *s = g_string_new(NULL);
	for (const char *p = params; *p; ) {
		const char *end = p;
		while (*end && *end != ';')
			end += *end == '\\' && end[1] ? 2 : 1;
		const char *value = memchr(p, '=', end - p);
		if (s->len)
			g_string_append_c(s, ';');
		if (value && g_str_has_prefix(value, "=blob:") && (size_t)(end - value) > max_shown) {
			g_string_append_len(s, p, value + 1 - p);
			g_string_append_printf(s, _("(%zu characters)"), (size_t)(end - value - 1));
		} else {
			g_string_append_len(s, p, end - p);
		}
		p = *end ? end + 1 : end;
	}
	return g_string_free(s, FALSE);
}

/* flis_history [-format=text|csv] — print the nondestructive edit history of
 * the loaded image.  SINGLE_IMAGE-gated, not FLIS_IMAGE: a plain
 * image's in-memory log is inspectable too (it persists only if saved as
 * a FLIS). */
int process_flis_history(int nb) {
	int fmt = parse_format_arg(nb);
	if (fmt < 0) return CMD_ARG_ERROR;
	gboolean csv = (fmt == 1);

	gint64 next_id = 0;
	GPtrArray *snap = nde_history_snapshot(&next_id);
	if (!snap || snap->len == 0) {
		if (snap) g_ptr_array_unref(snap);
		siril_log_info(_("No edit history recorded for this image\n"));
		return CMD_OK;
	}

	/* Stale banner first, matching the load-time warning wording. */
	if (nde_history_is_stale())
		siril_log_warning(_("FLIS: layer pixels were modified outside the recorded history\n"));

	if (csv)
		siril_log_message("record_id,tier,op_id,op_version,scope,target,summary,params,inputs\n");

	for (guint i = 0; i < snap->len; i++) {
		nde_record *r = g_ptr_array_index(snap, i);
		const char *tier = r->tier == NDE_TIER_A ? "A" : r->tier == NDE_TIER_C ? "C" : "B";
		/* Target label: the item id whenever there is one — geometry
		 * records carry CANVAS scope but do target a layer, and calling
		 * that "canvas" hid which layer they belong to.  Matches the
		 * History panel's hist_target_label. */
		char target_buf[32];
		const char *target;
		if (r->target_item_id >= 0) {
			g_snprintf(target_buf, sizeof(target_buf), "%d", r->target_item_id);
			target = target_buf;
		} else if (r->scope == NDE_SCOPE_CANVAS)
			target = "canvas";
		else if (r->scope == NDE_SCOPE_DOCUMENT)
			target = "document";
		else
			target = "-1";
		if (csv) {
			gchar *pins = nde_pins_to_string(r->inputs);
			gchar *summary = csv_quoted(r->summary), *params = csv_quoted(r->params);
			gchar *inputs = csv_quoted(pins);
			siril_log_message("%" G_GINT64_FORMAT ",%s,%s,%d,%d,%s,%s,%s,%s\n",
			                  r->record_id, tier, r->op_id ? r->op_id : "",
			                  r->op_version, r->scope, target, summary, params, inputs);
			g_free(summary);
			g_free(params);
			g_free(inputs);
			g_free(pins);
		} else {
			siril_log_info(_("#%" G_GINT64_FORMAT " [%s] %s v%d target=%s  %s\n"),
			               r->record_id, tier, r->op_id ? r->op_id : "",
			               r->op_version, target, r->summary ? r->summary : "");
			if (r->params) {
				gchar *params = params_to_show(r->params);
				siril_log_info(_("    params: %s\n"), params);
				g_free(params);
			}
			/* Input edges beyond the implicit image the chain supplies. */
			gchar *pins = nde_pins_to_string(r->inputs);
			if (pins)
				siril_log_info(_("    inputs: %s\n"), pins);
			g_free(pins);
		}
	}
	g_ptr_array_unref(snap);
	return CMD_OK;
}

int process_flis_replay_check(int nb) {
	if (flis_refuse_more_args(nb, 0)) return CMD_ARG_ERROR;
	/* Runs on the conductor thread: the check replays under SLOT_REPLAY like every other replay path, which Tier-C script
	 * re-runs require.  The reservation refusal is logged there. */
	gint item_id = nde_checkpoint_active_item_id();
	if (!nde_replay_check_start(item_id))
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

/* Parse a decimal record id from an argument, rejecting garbage (trailing
 * junk, empty, non-numeric).  Records are identified by their record_id
 * (a positive integer as printed by flis_history). */
static gboolean parse_record_id_arg(const char *arg, gint64 *out) {
	if (!arg || !*arg) return FALSE;
	char *end = NULL;
	gint64 v = g_ascii_strtoll(arg, &end, 10);
	if (end == arg || !end || *end != '\0')
		return FALSE;
	*out = v;
	return TRUE;
}

/* flis_amend / flis_hist_delete: thin parsers
 * that funnel into the amend/delete commit machinery in nde_replay.c.  No
 * logic beyond argument parsing and the python-reservation guard; the
 * _start wrappers spawn the job and own the whole replay+swap+commit. */
int process_flis_amend(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_amend <record_id> <params>\n"));
		return CMD_WRONG_N_ARG;
	}
	gint64 record_id;
	if (!parse_record_id_arg(word[1], &record_id)) {
		siril_log_error(_("Invalid record id: '%s'\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	if (processing_is_reserved_for_python()) {
		siril_log_error(_("The processing thread is reserved by a Python script; try again later\n"));
		return CMD_GENERIC_ERROR;
	}
	if (!nde_amend_start(record_id, word[2]))
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

int process_flis_editat(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	if (nb < 2) {
		siril_log_error(_("Usage: flis_editat <record_id>|done|cancel\n"));
		return CMD_WRONG_N_ARG;
	}
	if (processing_is_reserved_for_python()) {
		siril_log_error(_("The processing thread is reserved by a Python script; try again later\n"));
		return CMD_GENERIC_ERROR;
	}
	gboolean done = !g_ascii_strcasecmp(word[1], "done");
	if (done || !g_ascii_strcasecmp(word[1], "cancel")) {
		if (!nde_edit_at_active()) {
			siril_log_error(_("No insertion point is open\n"));
			return CMD_GENERIC_ERROR;
		}
		if (!nde_edit_at_end(done))
			return CMD_GENERIC_ERROR;
		return CMD_OK;
	}
	gint64 record_id;
	if (!parse_record_id_arg(word[1], &record_id)) {
		siril_log_error(_("Invalid record id: '%s'\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	if (!nde_edit_at_start(record_id, NULL, NULL))
		return CMD_GENERIC_ERROR;
	/* The conductor only joins the begin worker in synchronous contexts
	 * (a command of a script); there the insertion point is already
	 * open by the time we get here, so nde_edit_at_active() reports the real
	 * outcome and the begin logs its own reason on failure. Typed into the GUI
	 * console the worker runs detached and completes later
	 * via the idle handler, so an inactive state here is merely "not yet", not a
	 * failure. */
	if (processing_script_kind() != NOT_A_SCRIPT && !nde_edit_at_active())
		return CMD_GENERIC_ERROR;
	if (processing_script_kind() == NOT_A_SCRIPT && !nde_edit_at_active()) {
		siril_log_message(_("Opening insertion point before step %" G_GINT64_FORMAT ": the display "
		                    "will change to the pre-step state; then run operations and "
		                    "'flis_editat done' to keep them or 'flis_editat cancel' to discard\n"),
		                  record_id);
		return CMD_OK;
	}
	siril_log_message(_("Inserting before step %" G_GINT64_FORMAT ": run operations, then "
	                    "'flis_editat done' to keep them or 'flis_editat cancel' to discard\n"),
	                  record_id);
	return CMD_OK;
}

int process_flis_hist_move(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_hist_move <record_id> {-before=<id>|-after=<id>}\n"));
		return CMD_WRONG_N_ARG;
	}
	gint64 record_id;
	if (!parse_record_id_arg(word[1], &record_id)) {
		siril_log_error(_("Invalid record id: '%s'\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	gint64 anchor_id = 0;
	gboolean after = FALSE;
	if (g_str_has_prefix(word[2], "-before=")) {
		if (!parse_record_id_arg(word[2] + 8, &anchor_id)) {
			siril_log_error(_("Invalid record id: '%s'\n"), word[2] + 8);
			return CMD_ARG_ERROR;
		}
	} else if (g_str_has_prefix(word[2], "-after=")) {
		after = TRUE;
		if (!parse_record_id_arg(word[2] + 7, &anchor_id)) {
			siril_log_error(_("Invalid record id: '%s'\n"), word[2] + 7);
			return CMD_ARG_ERROR;
		}
	} else {
		siril_log_error(_("Usage: flis_hist_move <record_id> {-before=<id>|-after=<id>}\n"));
		return CMD_ARG_ERROR;
	}
	if (processing_is_reserved_for_python()) {
		siril_log_error(_("The processing thread is reserved by a Python script; try again later\n"));
		return CMD_GENERIC_ERROR;
	}
	if (!nde_reorder_start(record_id, anchor_id, after))
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

static gboolean flis_record_is_composite(gint64 record_id) {
	GPtrArray *snap = nde_history_snapshot(NULL);
	gboolean composite = FALSE;
	for (guint i = 0; snap && i < snap->len; i++) {
		const nde_record *r = g_ptr_array_index(snap, i);
		if (r->record_id == record_id)
			composite = nde_composite_is_op(r->op_id);
	}
	if (snap)
		g_ptr_array_unref(snap);
	return composite;
}

int process_flis_hist_delete(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	if (nb < 2) {
		siril_log_error(_("Usage: flis_hist_delete <record_id>\n"));
		return CMD_WRONG_N_ARG;
	}
	gint64 record_id;
	if (!parse_record_id_arg(word[1], &record_id)) {
		siril_log_error(_("Invalid record id: '%s'\n"), word[1]);
		return CMD_ARG_ERROR;
	}
	if (processing_is_reserved_for_python()) {
		siril_log_error(_("The processing thread is reserved by a Python script; try again later\n"));
		return CMD_GENERIC_ERROR;
	}
	/* A merge or flatten is undone: the layers come back, and the steps that
	 * were done on the result go.  The panel asks, a command says so. */
	if (flis_record_is_composite(record_id)) {
		guint n_layers = 0, n_discarded = 0;
		gchar *err = NULL;
		gchar *steps = nde_composite_undo_describe(record_id, &n_layers, &n_discarded, &err);
		if (!steps) {
			siril_log_error(_("This step cannot be undone: %s\n"), err ? err : "?");
			g_free(err);
			return CMD_GENERIC_ERROR;
		}
		siril_log_message(_("Undoing the merge restores %u layers and discards these steps:\n%s"),
		                  n_layers, steps);
		g_free(steps);
		g_free(err);
		return nde_composite_undo_start(record_id) ? CMD_OK : CMD_GENERIC_ERROR;
	}
	if (!nde_delete_start(record_id))
		return CMD_GENERIC_ERROR;
	return CMD_OK;
}

int process_flis_layer_info(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	if (nb < 2) {
		siril_log_error(_("Usage: flis_layer_info <id|\"name\">\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	if (!lay) return CMD_ARG_ERROR;

	siril_log_info(_("Layer id %d: \"%s\"\n"),
	               lay->item_id, lay->layer_name ? lay->layer_name : "");
	siril_log_info(_("  order       : %d\n"), lay->layer_order);
	siril_log_info(_("  model       : %s\n"),
	               (lay->fit && lay->fit->naxes[2] == 3) ? "RGB" : "MONO");
	if (lay->fit)
		siril_log_info(_("  size        : %lu x %lu\n"),
		               (unsigned long)lay->fit->rx, (unsigned long)lay->fit->ry);
	siril_log_info(_("  position    : (%d, %d)\n"), lay->position_x, lay->position_y);
	siril_log_info(_("  blend mode  : %s\n"), flis_blend_mode_name(lay->blend_mode));
	siril_log_info(_("  opacity     : %.4f\n"), (double)lay->opacity);
	siril_log_info(_("  visible     : %s\n"), lay->visible ? "yes" : "no");
	siril_log_info(_("  locked      : %s\n"), lay->locked  ? "yes" : "no");
	if (lay->has_tint)
		siril_log_info(_("  tint        : (%.3f, %.3f, %.3f)\n"),
		               lay->layer_tint.r, lay->layer_tint.g, lay->layer_tint.b);
	else
		siril_log_info(_("  tint        : neutral\n"));
	/* Masks are items in their own right, so report the ids the edit
	 * history uses to name them (allocated on demand — printing one is a
	 * legitimate first use). */
	if (lay->lmask)
		siril_log_info(_("  layer mask  : %s (item id %d)\n"),
		               lay->lmask_active ? "active" : "inactive",
		               flis_layer_lmask_id(lay));
	else
		siril_log_info(_("  layer mask  : none\n"));
	if (lay->fit && lay->fit->mask && lay->fit->mask->data)
		siril_log_info(_("  proc mask   : present (item id %d)\n"),
		               flis_layer_pmask_id(lay));
	else
		siril_log_info(_("  proc mask   : none\n"));
	siril_log_info(_("  group_id    : %d\n"), lay->group_id);
	return CMD_OK;
}

/* Strip one leading and one trailing quote (single or double) from an
 * -opt= value, in place (word[] points into the mutable command line).
 * The tokenizer keeps both quotes of a -opt="..." value in the word. */
static char *strip_optval_quotes(char *v) {
	if (!v) return v;
	if (*v == '"' || *v == '\'')
		v++;
	size_t vl = strlen(v);
	if (vl > 0 && (v[vl - 1] == '"' || v[vl - 1] == '\''))
		v[vl - 1] = '\0';
	return v;
}

int process_flis_promote(int nb) {
	const char *name = NULL;
	for (int i = 1; i < nb; i++) {
		if (!word[i]) continue;
		if (g_str_has_prefix(word[i], "-name=")) {
			name = strip_optval_quotes(word[i] + 6);
		} else {
			siril_log_error(_("flis_promote: unknown argument '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	if (is_current_image_flis()) {
		siril_log_warning(_("flis_promote: image is already a FLIS — nothing to do\n"));
		return CMD_OK;
	}
	if (flis_promote_from_gfit(name)) {
		siril_log_error(_("flis_promote: failed to promote image to single-layer FLIS\n"));
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("flis_promote: image is now a single-layer FLIS (base: \"%s\")\n"),
	                  name ? name : "Background");
	return CMD_OK;
}

int process_flis_active_layer(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	/* No argument: report the currently active layer's id and name.
	 * One argument: set the active layer to that id or name. */
	if (nb < 2) {
		flis_layer_t *active = flis_active_layer();
		if (!active) {
			siril_log_error(_("flis_active_layer: no FLIS loaded\n"));
			return CMD_GENERIC_ERROR;
		}
		siril_log_message(_("Active layer: id=%d  name=\"%s\"\n"),
		                  active->item_id,
		                  active->layer_name ? active->layer_name : "");
		return CMD_OK;
	}

	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;

	gint idx = flis_layer_get_index(target);
	if (idx < 0) {
		siril_log_error(_("flis_active_layer: target layer not in stack\n"));
		return CMD_GENERIC_ERROR;
	}
	if (processing_is_reserved_for_replay()) {
		/* the script finds the pixels of its layer in any case */
		if (target->item_id == nde_replay_script_item())
			return CMD_OK;
		siril_log_error(_("flis_active_layer cannot be used while the edit history is being recomputed\n"));
		return CMD_GENERIC_ERROR;
	}
	const char *refused = flis_switch_active_layer_gui(idx);
	if (refused) {
		siril_log_error("flis_active_layer: %s\n", refused);
		return CMD_GENERIC_ERROR;
	}
	siril_log_message(_("Active layer: id=%d  name=\"%s\"\n"),
	                  target->item_id,
	                  target->layer_name ? target->layer_name : "");
	/* Switching the active layer changes which fits gfit points at, so
	 * any downstream display refresh needs to be triggered.  The mask
	 * tab visibility and right-tab activation are GUI-side concerns
	 * but the script command is normally invoked from headless paths
	 * where neither matters; no extra plumbing needed here. */
	return CMD_OK;
}

/* flis_addlayer <file> [-name="X"] — load a FITS from disk and add it
 * as a new layer on top of the current FLIS stack.  Mirrors the panel's
 * Add Layer toolbar button: both build a flis_addlayer_args payload and
 * submit through generic_layer_worker so undo, logging, HISTORY and
 * invalidation are identical between paths. */
int process_flis_addlayer(int nb) {
	if (nb < 2) {
		siril_log_error(_("Usage: flis_addlayer <file> [-name=\"X\"]\n"));
		return CMD_WRONG_N_ARG;
	}
	const char *path = word[1];
	const char *name = NULL;
	for (int i = 2; i < nb; i++) {
		if (!word[i]) continue;
		if (g_str_has_prefix(word[i], "-name=")) {
			name = strip_optval_quotes(word[i] + 6);
		} else {
			siril_log_error(_("flis_addlayer: unknown argument '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	struct flis_addlayer_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_addlayer_args_free;
	payload->filename   = g_strdup(path);
	payload->name       = name ? g_strdup(name) : NULL;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_addlayer_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_addlayer_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_addlayer");
	args->command            = TRUE;     /* script blocks until done */
	args->invalidate_flags   = FLIS_INV_ALL;
	args->invalidate_item_id = 0;        /* hook fills in the new layer's id */

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	/* CMD_NOTIFY_GFIT_MODIFIED makes the script processor wait for the
	 * worker to finish before running the next command. */
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_setmask <id|"name"> <file> [-bitpix=8|32] — load a mono FITS and
 * attach it as the named layer's mask.  Mirrors the panel's mask Add…
 * button via shared flis_setmask_hook. */
int process_flis_setmask(int nb) {
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setmask <id|\"name\"> <file> [-bitpix=8|32]\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;
	const char *path = word[2];
	int bitpix = 0;
	for (int i = 3; i < nb; i++) {
		if (!word[i]) continue;
		if (g_str_has_prefix(word[i], "-bitpix=")) {
			if (!parse_int_arg(word[i] + 8, 8, 32, &bitpix) || (bitpix != 8 && bitpix != 32)) {
				siril_log_error(_("flis_setmask: -bitpix must be 8 or 32\n"));
				return CMD_ARG_ERROR;
			}
		} else {
			siril_log_error(_("flis_setmask: unknown argument '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	struct flis_setmask_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_setmask_args_free;
	payload->filename   = g_strdup(path);
	payload->bitpix     = bitpix;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_setmask_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_setmask_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_setmask");
	args->command            = TRUE;
	args->updates_lmask      = TRUE;
	args->invalidate_flags   = FLIS_INV_LAYER_PIXELS;  /* lmask is per-layer */
	args->invalidate_item_id = target->item_id;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_clearmask <id|"name"> — strip the layer's mask.  Mirrors the
 * panel's mask Remove… button. */
int process_flis_clearmask(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	if (nb < 2) {
		siril_log_error(_("Usage: flis_clearmask <id|\"name\">\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) return CMD_ALLOC_ERROR;
	args->layer_hook         = flis_clearmask_hook;
	args->description        = g_strdup("flis_clearmask");
	args->command            = TRUE;
	args->updates_lmask      = TRUE;
	args->invalidate_flags   = FLIS_INV_LAYER_PIXELS;
	args->invalidate_item_id = target->item_id;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_flatten — composite all visible layers into a single base layer.
 * Mirrors the panel's Flatten Image context item via the shared
 * flis_flatten_hook.  This is the scripted counterpart the stacking /
 * livestacking refusal messages direct users to. */
int process_flis_flatten(int nb) {
	if (flis_refuse_more_args(nb, 0)) return CMD_ARG_ERROR;
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) return CMD_ALLOC_ERROR;
	args->layer_hook       = flis_flatten_hook;
	args->description      = g_strdup("flis_flatten");
	args->command          = TRUE;
	args->invalidate_flags = FLIS_INV_ALL;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_addgroup [-name="X"] — create a new layer group. */
int process_flis_addgroup(int nb) {
	const char *name = NULL;
	for (int i = 1; i < nb; i++) {
		if (!word[i]) continue;
		if (g_str_has_prefix(word[i], "-name=")) {
			name = strip_optval_quotes(word[i] + 6);
		} else {
			siril_log_error(_("flis_addgroup: unknown argument '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	struct flis_addgroup_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_addgroup_args_free;
	payload->name       = name ? g_strdup(name) : NULL;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_addgroup_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_addgroup_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_addgroup");
	args->command            = TRUE;
	args->invalidate_flags   = FLIS_INV_STACK;  /* groups affect z-order display */
	args->invalidate_item_id = 0;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_setgroup <layer-id|"name"> { <group-id|"name"> | -clear } */
int process_flis_setgroup(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setgroup <layer-id|\"name\"> "
		                  "{ <group-id|\"name\"> | -clear }\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;

	gint target_group = 0;
	if (!g_strcmp0(word[2], "-clear")) {
		target_group = 0;
	} else {
		flis_group_t *grp = resolve_group_arg(word[2]);
		if (!grp) return CMD_ARG_ERROR;
		target_group = grp->item_id;
	}

	struct flis_setgroup_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_setgroup_args_free;
	payload->group_id   = target_group;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_setgroup_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_setgroup_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_setgroup");
	args->command            = TRUE;
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = target->item_id;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_setposition <id|"name"> <x> <y> — move a layer to canvas (x,y). */
int process_flis_setposition(int nb) {
	if (flis_refuse_more_args(nb, 3)) return CMD_ARG_ERROR;
	if (nb < 4) {
		siril_log_error(_("Usage: flis_setposition <id|\"name\"> <x> <y>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;
	gint x, y;
	if (!parse_int_arg(word[2], -FLIS_COORD_MAX, FLIS_COORD_MAX, &x)
			|| !parse_int_arg(word[3], -FLIS_COORD_MAX, FLIS_COORD_MAX, &y)) {
		siril_log_error(_("flis_setposition: x and y must be integers from %d to %d\n"),
		                -FLIS_COORD_MAX, FLIS_COORD_MAX);
		return CMD_ARG_ERROR;
	}

	struct flis_setposition_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_setposition_args_free;
	payload->x = x;
	payload->y = y;

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_setposition_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_setposition_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_setposition");
	args->command            = TRUE;
	args->invalidate_flags   = FLIS_INV_STACK;
	args->invalidate_item_id = target->item_id;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_exportlayer <id|"name"> <file> — write the named layer to file. */
int process_flis_exportlayer(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_exportlayer <id|\"name\"> <file>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;

	struct flis_exportlayer_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn = flis_exportlayer_args_free;
	payload->filename   = g_strdup(word[2]);

	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) { flis_exportlayer_args_free(payload); return CMD_ALLOC_ERROR; }
	args->layer_hook         = flis_exportlayer_hook;
	args->user               = payload;
	args->description        = g_strdup("flis_exportlayer");
	args->command            = TRUE;
	args->read_only          = TRUE;
	args->invalidate_item_id = target->item_id;

	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* -----------------------------------------------------------------
 * Layer property commands — set name / blend mode /
 * opacity / visibility / locked / tint.  Thin wrappers around the
 * existing flis_layer_set_* primitives.  Following the pattern of
 * flis_active_layer, they call the primitive directly (no worker)
 * — these are fast property mutations and don't need the worker's
 * thread management.  Display refresh is the caller's
 * responsibility (the script processor flushes at end; interactive
 * GUI users see the panel's own widget feedback).
 * ----------------------------------------------------------------- */

/* A change of one property by the flis_set* commands: what goes in the undo entry
 * and, for a property that is part of the picture, in the history. */
struct layer_prop_cmd {
	flis_layer_t *target;
	flis_layer_props_t pre;
	historic *undo;
};

static void flis_prop_cmd_begin(struct layer_prop_cmd *c, flis_layer_t *target,
                                const char *label) {
	c->target = target;
	flis_layer_capture_props(target, &c->pre);
	GSList *layers = g_slist_append(NULL, target);
	undo_prepare_flis_layers(layers, NULL, 0, label, &c->undo);
	g_slist_free(layers);
}

/* @rc: what the setter returned.  Takes @kv, NULL if @op_id is.  Refreshes the
 * composite, the panel and the display as the panel does. */
static int flis_prop_cmd_finish(struct layer_prop_cmd *c, int rc, const char *op_id,
                                GString *kv, const char *summary) {
	gchar *params = kv ? nde_kv_end(kv) : NULL;
	const guint changes = undo_props_changed(&c->pre, c->target);
	if (rc || !changes) {
		g_free(params);
		undo_discard(c->undo);
		return rc ? CMD_GENERIC_ERROR : CMD_OK;
	}
	if (op_id)
		nde_capture_structural(op_id, NDE_SCOPE_LAYER, c->target->item_id, params, summary);
	else
		undo_drop_redo();
	undo_prepared_set_changes(c->undo, changes);
	undo_commit_recorded(c->undo);
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

/* The same for a group.  No group-props undo record type exists, and the panel
 * captures no provenance for group properties either (op_hook in flis_gui.c
 * excludes them deliberately).  Match that rather than invent a second answer
 * for the same operation. */
static int flis_group_cmd_finish(int rc) {
	if (rc)
		return CMD_GENERIC_ERROR;
	undo_drop_redo();
	if (!com.script)
		siril_log_message(_("Note: group property changes cannot be undone yet\n"));
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_flis_setname(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setname <layer-or-group-id|\"name\"> \"<new name>\"\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = NULL;
	flis_group_t *group = NULL;
	if (!resolve_layer_or_group_arg(word[1], "flis_setname", &target, &group))
		return CMD_ARG_ERROR;
	/* Strip surrounding quotes on the new name if present. */
	gchar *name = g_strdup(word[2]);
	size_t len = strlen(name);
	if (len >= 2 && name[0] == '"' && name[len-1] == '"') {
		name[len-1] = '\0';
		memmove(name, name + 1, len - 1);
	}
	if (group) {
		const int ret = flis_group_set_name(group, name);
		g_free(name);
		return flis_group_cmd_finish(ret);
	}
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer name"));
	int rv = flis_layer_set_name(target, name);
	g_free(name);
	return flis_prop_cmd_finish(&c, rv, NULL, NULL, NULL);
}

int process_flis_setblend(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setblend <layer-or-group-id|\"name\"> <mode>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = NULL;
	flis_group_t *group = NULL;
	if (!resolve_layer_or_group_arg(word[1], "flis_setblend", &target, &group))
		return CMD_ARG_ERROR;
	flis_blend_mode_t mode = flis_blend_mode_from_name(word[2]);
	if (!mode) {
		siril_log_error(_("flis_setblend: unknown blend mode '%s'\n"), word[2]);
		return CMD_ARG_ERROR;
	}
	if (group)
		return flis_group_cmd_finish(flis_group_set_blend_mode(group, mode));
	if (mode == FLIS_BLEND_PASS_THROUGH) {
		/* "Members composite directly at natural z-order" is a statement about
		 * a group's contents; a layer has none. */
		siril_log_error(_("flis_setblend: PASS_THROUGH applies to groups, not layers\n"));
		return CMD_ARG_ERROR;
	}
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer blend mode"));
	GString *kv = nde_kv_start();
	nde_kv_add_int(kv, "blend", mode);
	return flis_prop_cmd_finish(&c, flis_layer_set_blend_mode(target, mode),
	                            "layer.set_blend", kv, _("Set blend mode"));
}

int process_flis_setopacity(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setopacity <layer-or-group-id|\"name\"> <0.0-1.0>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = NULL;
	flis_group_t *group = NULL;
	if (!resolve_layer_or_group_arg(word[1], "flis_setopacity", &target, &group))
		return CMD_ARG_ERROR;
	double v;
	if (!parse_double_arg(word[2], 0., 1., &v)) {
		siril_log_error(_("flis_setopacity: opacity must be a float in [0.0, 1.0]\n"));
		return CMD_ARG_ERROR;
	}
	if (group)
		return flis_group_cmd_finish(flis_group_set_opacity(group, (gfloat)v));
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer opacity"));
	GString *kv = nde_kv_start();
	nde_kv_add_float(kv, "opacity", (gfloat)v);
	return flis_prop_cmd_finish(&c, flis_layer_set_opacity(target, (gfloat)v),
	                            "layer.set_opacity", kv, _("Set opacity"));
}

int process_flis_setvisible(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setvisible <layer-or-group-id|\"name\"> <on|off>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = NULL;
	flis_group_t *group = NULL;
	if (!resolve_layer_or_group_arg(word[1], "flis_setvisible", &target, &group))
		return CMD_ARG_ERROR;
	int b = parse_bool_arg(word[2]);
	if (b < 0) {
		siril_log_error(_("flis_setvisible: expected on/off/true/false/1/0\n"));
		return CMD_ARG_ERROR;
	}
	if (group)
		return flis_group_cmd_finish(flis_group_set_visible(group, b));
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer visibility"));
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "visible", b);
	return flis_prop_cmd_finish(&c, flis_layer_set_visible(target, b),
	                            "layer.set_visible", kv, _("Set visibility"));
}

int process_flis_setlocked(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	if (nb < 3) {
		siril_log_error(_("Usage: flis_setlocked <id|\"name\"> <on|off>\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;
	int b = parse_bool_arg(word[2]);
	if (b < 0) {
		siril_log_error(_("flis_setlocked: expected on/off/true/false/1/0\n"));
		return CMD_ARG_ERROR;
	}
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer locked"));
	return flis_prop_cmd_finish(&c, flis_layer_set_locked(target, b), NULL, NULL, NULL);
}

int process_flis_settint(int nb) {
	if (nb < 3) {
		siril_log_error(_("Usage: flis_settint <id|\"name\"> { -clear | <r> <g> <b> }\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;
	if (flis_refuse_more_args(nb, g_strcmp0(word[2], "-clear") ? 4 : 2)) return CMD_ARG_ERROR;
	if (!g_strcmp0(word[2], "-clear")) {
		/* Use the primitive so the locked-layer check, tint reset and
		 * modified stamp all apply — mirrors flis_layer_set_tint below. */
		struct layer_prop_cmd c;
		flis_prop_cmd_begin(&c, target, _("Layer tint"));
		GString *kv = nde_kv_start();
		nde_kv_add_bool(kv, "tinted", FALSE);
		return flis_prop_cmd_finish(&c, flis_layer_clear_tint(target),
		                            "layer.set_tint", kv, _("Clear tint"));
	}
	if (nb < 5) {
		siril_log_error(_("flis_settint: need three colour components (r g b) or -clear\n"));
		return CMD_WRONG_N_ARG;
	}
	double r, g, b;
	if (!parse_double_arg(word[2], 0., 1., &r) || !parse_double_arg(word[3], 0., 1., &g)
			|| !parse_double_arg(word[4], 0., 1., &b)) {
		siril_log_error(_("flis_settint: r g b must each be floats in [0.0, 1.0]\n"));
		return CMD_ARG_ERROR;
	}
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer tint"));
	GString *kv = nde_kv_start();
	nde_kv_add_bool(kv, "tinted", TRUE);
	nde_kv_add_double(kv, "r", r);
	nde_kv_add_double(kv, "g", g);
	nde_kv_add_double(kv, "b", b);
	return flis_prop_cmd_finish(&c, flis_layer_set_tint(target, r, g, b),
	                            "layer.set_tint", kv, _("Set tint"));
}

/* -----------------------------------------------------------------
 * The actions of the layers panel on whole layers, groups and masks.
 * Like the panel they run in the layer worker and call the same
 * functions, which check locked layers and record the step.
 * ----------------------------------------------------------------- */

/* For hooks whose function saves no undo entry; returns @ret */
static int changed_without_undo(const struct generic_layer_args *args, int ret) {
	if (!ret)
		undo_changed_without(args->description);
	return ret;
}

static int removelayer_hook(struct generic_layer_args *args) {
	return flis_layer_remove_recorded(flis_layer_get_by_id(args->invalidate_item_id));
}

static int duplicate_hook(struct generic_layer_args *args) {
	flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
	return lay && flis_layer_duplicate_recorded(lay) ? 0 : 1;
}

static int duplicate_linked_hook(struct generic_layer_args *args) {
	flis_layer_t *lay = flis_layer_get_by_id(args->invalidate_item_id);
	return lay && flis_layer_duplicate_linked(lay) ? 0 : 1;
}

static int unlink_hook(struct generic_layer_args *args) {
	return flis_layer_unlink(flis_layer_get_by_id(args->invalidate_item_id));
}

static int mergedown_hook(struct generic_layer_args *args) {
	return changed_without_undo(args, flis_merge_down_layer(flis_layer_get_by_id(args->invalidate_item_id)));
}

static int mergegroup_hook(struct generic_layer_args *args) {
	return changed_without_undo(args, flis_merge_group(flis_group_get_by_id(args->invalidate_item_id)));
}

static int removegroup_hook(struct generic_layer_args *args) {
	return changed_without_undo(args, flis_group_remove(flis_group_get_by_id(args->invalidate_item_id)));
}

static int removegroup_layers_hook(struct generic_layer_args *args) {
	return changed_without_undo(args, flis_group_delete_with_layers(flis_group_get_by_id(args->invalidate_item_id)));
}

/* Takes @user */
static int start_flis_layer_job(int (*hook)(struct generic_layer_args *), gint item_id,
                                int invalidate_flags, gpointer user) {
	struct generic_layer_args *args = calloc(1, sizeof(*args));
	if (!args) {
		if (user) (*(destructor *)user)(user);
		return CMD_ALLOC_ERROR;
	}
	args->layer_hook         = hook;
	args->user               = user;
	args->description        = g_strdup(word[0]);
	args->command            = TRUE;
	args->invalidate_flags   = invalidate_flags;
	args->invalidate_item_id = item_id;
	if (!start_in_new_thread(generic_layer_worker, args)) {
		free_generic_layer_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK | CMD_NOTIFY_GFIT_MODIFIED;
}

/* flis_removelayer <id|"name"> */
int process_flis_removelayer(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	return lay ? start_flis_layer_job(removelayer_hook, lay->item_id, FLIS_INV_ALL, NULL) : CMD_ARG_ERROR;
}

/* flis_duplicate <id|"name"> [-linked] */
int process_flis_duplicate(int nb) {
	const gboolean linked = nb > 2 && !g_strcmp0(word[2], "-linked");
	if (flis_refuse_more_args(nb, linked ? 2 : 1)) return CMD_ARG_ERROR;
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	return lay ? start_flis_layer_job(linked ? duplicate_linked_hook : duplicate_hook, lay->item_id,
	                                  FLIS_INV_ALL, NULL) : CMD_ARG_ERROR;
}

/* flis_unlink <id|"name"> */
int process_flis_unlink(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	if (!lay) return CMD_ARG_ERROR;
	if (!nde_duplicate_linked_to(lay->item_id)) {
		siril_log_error(_("flis_unlink: layer '%s' is not linked to another one\n"),
		                lay->layer_name ? lay->layer_name : "?");
		return CMD_ARG_ERROR;
	}
	return start_flis_layer_job(unlink_hook, lay->item_id, FLIS_INV_STACK, NULL);
}

/* flis_mergedown <id|"name"> */
int process_flis_mergedown(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	return lay ? start_flis_layer_job(mergedown_hook, lay->item_id, FLIS_INV_ALL, NULL) : CMD_ARG_ERROR;
}

/* flis_mergegroup <gid|"name"> */
int process_flis_mergegroup(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	flis_group_t *grp = resolve_group_arg(word[1]);
	return grp ? start_flis_layer_job(mergegroup_hook, grp->item_id, FLIS_INV_ALL, NULL) : CMD_ARG_ERROR;
}

/* flis_removegroup <gid|"name"> [-layers] */
int process_flis_removegroup(int nb) {
	const gboolean with_layers = nb > 2 && !g_strcmp0(word[2], "-layers");
	if (flis_refuse_more_args(nb, with_layers ? 2 : 1)) return CMD_ARG_ERROR;
	flis_group_t *grp = resolve_group_arg(word[1]);
	return grp ? start_flis_layer_job(with_layers ? removegroup_layers_hook : removegroup_hook,
	                                  grp->item_id, FLIS_INV_ALL, NULL) : CMD_ARG_ERROR;
}

/* flis_movelayer <id|"name"> { -above=<id|"name"> | -below=<id|"name"> | -top | -bottom } */
int process_flis_movelayer(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	flis_layer_t *lay = resolve_layer_arg(word[1]);
	if (!lay) return CMD_ARG_ERROR;
	flis_layer_t *next = NULL;
	const gboolean top = !strcmp(word[2], "-top"), bottom = !strcmp(word[2], "-bottom");
	const gboolean above = g_str_has_prefix(word[2], "-above=");
	if (top || bottom) {   /* next to the last or first of the others, outside of any group */
		for (GSList *l = com.uniq->layers; l; l = l->next) {
			if (l->data != lay && (top || !next))
				next = l->data;
		}
		if (!next) {
			siril_log_error(_("flis_movelayer: there is no other layer\n"));
			return CMD_GENERIC_ERROR;
		}
	} else if (above || g_str_has_prefix(word[2], "-below=")) {
		next = resolve_layer_arg(strip_optval_quotes(word[2] + 7));
		if (!next) return CMD_ARG_ERROR;
		if (next == lay) {
			siril_log_error(_("flis_movelayer: a layer cannot be moved next to itself\n"));
			return CMD_ARG_ERROR;
		}
	} else {
		siril_log_error(_("flis_movelayer: unknown argument '%s'\n"), word[2]);
		return CMD_ARG_ERROR;
	}
	struct flis_reorder_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn    = flis_reorder_args_free;
	payload->target_id     = next->item_id;
	payload->place_above   = top || above;
	payload->force_ungroup = top || bottom;
	return start_flis_layer_job(flis_reorder_hook, lay->item_id, FLIS_INV_STACK, payload);
}

/* flis_movemask <from> <to> */
int process_flis_movemask(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	flis_layer_t *from = resolve_layer_arg(word[1]);
	flis_layer_t *to = from ? resolve_layer_arg(word[2]) : NULL;
	if (!to) return CMD_ARG_ERROR;
	if (from == to || !from->lmask || from->lmask->w != (size_t)to->fit->rx
			|| from->lmask->h != (size_t)to->fit->ry) {
		siril_log_error(from == to ? _("flis_movemask: two different layers are needed\n")
			: !from->lmask ? _("flis_movemask: the first layer has no layer mask\n")
			: _("flis_movemask: the mask does not have the size of the second layer\n"));
		return CMD_ARG_ERROR;
	}
	struct flis_movemask_args *payload = calloc(1, sizeof(*payload));
	if (!payload) return CMD_ALLOC_ERROR;
	payload->destroy_fn  = flis_movemask_args_free;
	payload->to_layer_id = to->item_id;
	return start_flis_layer_job(flis_movemask_hook, from->item_id, FLIS_INV_ALL, payload);
}

/* flis_setmaskactive <id|"name"> <on|off> */
int process_flis_setmaskactive(int nb) {
	if (flis_refuse_more_args(nb, 2)) return CMD_ARG_ERROR;
	flis_layer_t *target = resolve_layer_arg(word[1]);
	if (!target) return CMD_ARG_ERROR;
	const int b = parse_bool_arg(word[2]);
	if (b < 0) {
		siril_log_error(_("flis_setmaskactive: expected on/off/true/false/1/0\n"));
		return CMD_ARG_ERROR;
	}
	if (!target->lmask) {
		siril_log_error(_("flis_setmaskactive: the layer has no layer mask\n"));
		return CMD_GENERIC_ERROR;
	}
	if (flis_lock_refuses_op(target, _("Switching the layer mask"))) return CMD_GENERIC_ERROR;
	struct layer_prop_cmd c;
	flis_prop_cmd_begin(&c, target, _("Layer mask on/off"));
	target->lmask_active = b;
	flis_layer_touch_modified(target);
	return flis_prop_cmd_finish(&c, 0, NULL, NULL, NULL);
}

int process_flis_group_info(int nb) {
	if (flis_refuse_more_args(nb, 1)) return CMD_ARG_ERROR;
	if (nb < 2) {
		siril_log_error(_("Usage: flis_group_info <gid|\"name\">\n"));
		return CMD_WRONG_N_ARG;
	}
	flis_group_t *grp = resolve_group_arg(word[1]);
	if (!grp) return CMD_ARG_ERROR;

	siril_log_info(_("Group id %d: \"%s\"\n"),
	               grp->item_id, grp->name ? grp->name : "");
	siril_log_info(_("  visible    : %s\n"), grp->visible ? "yes" : "no");
	siril_log_info(_("  opacity    : %.4f\n"), (double)grp->opacity);
	siril_log_info(_("  blend mode : %s\n"), flis_blend_mode_name(grp->blend_mode));
	siril_log_info(_("  collapsed  : %s\n"), grp->collapsed ? "yes" : "no");

	siril_log_info(_("  members    :\n"));
	for (GSList *l = com.uniq->layers; l; l = l->next) {
		flis_layer_t *lay = (flis_layer_t *)l->data;
		if (lay && lay->group_id == grp->item_id)
			siril_log_info(_("    [%d] \"%s\"\n"),
			               lay->item_id, lay->layer_name ? lay->layer_name : "");
	}
	return CMD_OK;
}

/* Parse a comma-separated `<id|"name">` list into a freshly-allocated
 * GSList of flis_layer_t* (no ownership transfer of the layers).  On any
 * resolution failure logs and returns NULL.  Caller frees the GSList
 * shell via g_slist_free (layer pointers are borrowed). */
static GSList *parse_layer_subset(const char *csv) {
	if (!csv || !*csv) {
		siril_log_error(_("-subset= requires a comma-separated list of "
				"layer ids or names\n"));
		return NULL;
	}
	/* Known limitation: the split is a plain comma split, so quoted
	 * layer names containing commas cannot be addressed here — use the
	 * numeric id for such layers. */
	GSList *out = NULL;
	gchar **toks = g_strsplit(csv, ",", -1);
	gboolean ok = TRUE;
	for (gchar **t = toks; *t && ok; t++) {
		gchar *trimmed = g_strstrip(*t);
		if (!*trimmed) continue;
		flis_layer_t *lay = resolve_layer_arg(trimmed);
		if (!lay) { ok = FALSE; break; }
		out = g_slist_append(out, lay);
	}
	g_strfreev(toks);
	if (!ok) { g_slist_free(out); return NULL; }
	return out;
}

int process_flis_layers_match(int nb) {
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_layers_match: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}

	GSList *subset = NULL;
	gboolean owned_subset = FALSE;
	for (int i = 1; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-subset=")) {
			if (owned_subset) g_slist_free(subset);  /* repeated option */
			subset = parse_layer_subset(word[i] + 8);
			if (!subset) return CMD_ARG_ERROR;
			owned_subset = TRUE;
		} else {
			siril_log_error(_("flis_layers_match: unknown option '%s'\n"), word[i]);
			if (owned_subset) g_slist_free(subset);
			return CMD_ARG_ERROR;
		}
	}

	/* This command mutates layer pixels on the calling thread
	 * (script / console), not through the layer worker — take the stack
	 * writer lock over the undo snapshot (which reads layer pixels) and
	 * the mutation together. */
	if (flis_locks_refuse_op(subset, _("Matching layers"))) {
		if (owned_subset) g_slist_free(subset);
		return CMD_GENERIC_ERROR;
	}
	flis_stack_writer_lock();
	/* Snapshot every affected layer for one-step undo. */
	GSList *snap_target = subset ? subset : com.uniq->layers;
	historic *undo = NULL;
	if (undo_prepare_flis_layers(snap_target, snap_target, UNDO_PIXELS, _("Layers match"), &undo)) {
		flis_stack_writer_unlock();
		if (owned_subset) g_slist_free(subset);
		undo_storage_refused(_("Layers match"));
		return CMD_GENERIC_ERROR;
	}

	int ret = flis_background_neutralise_layers(subset);
	undo_conclude_layers(undo, ret);
	flis_stack_writer_unlock();
	if (owned_subset) g_slist_free(subset);

	if (ret) {
		siril_log_error(_("flis_layers_match failed\n"));
		return CMD_GENERIC_ERROR;
	}

	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

/* Parse a -interp= argument string into an OpenCV interpolation constant.
 * Returns -1 on unknown value (caller logs and aborts). */
static int parse_interp_name(const char *s) {
	if (!s) return -1;
	if (!g_ascii_strcasecmp(s, "nearest")) return OPENCV_NEAREST;
	if (!g_ascii_strcasecmp(s, "linear"))  return OPENCV_LINEAR;
	if (!g_ascii_strcasecmp(s, "cubic"))   return OPENCV_CUBIC;
	if (!g_ascii_strcasecmp(s, "area"))    return OPENCV_AREA;
	if (!g_ascii_strcasecmp(s, "lanczos")) return OPENCV_LANCZOS4;
	if (!g_ascii_strcasecmp(s, "lanczos4")) return OPENCV_LANCZOS4;
	return -1;
}

static flis_reg_method_id parse_reg_method_name(const char *s) {
	if (!s) return (flis_reg_method_id)-1;
	if (!g_ascii_strcasecmp(s, "global")) return FLIS_REG_GLOBAL;
	if (!g_ascii_strcasecmp(s, "2pass"))  return FLIS_REG_2PASS;
	if (!g_ascii_strcasecmp(s, "dft"))    return FLIS_REG_DFT;
	if (!g_ascii_strcasecmp(s, "kombat")) return FLIS_REG_KOMBAT;
	return (flis_reg_method_id)-1;
}

int process_flis_register_layers(int nb) {
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_register_layers: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}

	flis_layer_t *ref = NULL;
	opencv_interpolation interp = OPENCV_LANCZOS4;
	gboolean clamp = TRUE;
	flis_reg_method_id method_id = FLIS_REG_GLOBAL;

	for (int i = 1; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-ref=")) {
			ref = resolve_layer_arg(word[i] + 5);
			if (!ref) return CMD_ARG_ERROR;
		} else if (g_str_has_prefix(word[i], "-method=")) {
			flis_reg_method_id m = parse_reg_method_name(word[i] + 8);
			if ((int)m < 0) {
				siril_log_error(_("flis_register_layers: unknown -method= "
				                  "value '%s' (expected one of: global, "
				                  "2pass, dft, kombat)\n"), word[i] + 8);
				return CMD_ARG_ERROR;
			}
			method_id = m;
		} else if (g_str_has_prefix(word[i], "-interp=")) {
			int v = parse_interp_name(word[i] + 8);
			if (v < 0) {
				siril_log_error(_("flis_register_layers: unknown -interp= value '%s'\n"),
				                word[i] + 8);
				return CMD_ARG_ERROR;
			}
			interp = (opencv_interpolation)v;
		} else if (!strcmp(word[i], "-noclamp")) {
			clamp = FALSE;
		} else {
			siril_log_error(_("flis_register_layers: unknown option '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	if (g_slist_length(com.uniq->layers) < 2) {
		siril_log_error(_("flis_register_layers: need at least two layers\n"));
		return CMD_GENERIC_ERROR;
	}

	/* Default reference: the currently active layer, unless the method has to
	 * take another one. */
	const gboolean ref_chosen = ref != NULL;
	if (!ref) ref = flis_active_layer();

	selection_type sel_req;
	transformation_type tx;
	registration_function method = flis_register_resolve_method(method_id, &sel_req, &tx);
	if (!method) {
		siril_log_error(_("flis_register_layers: internal — unresolved method\n"));
		return CMD_GENERIC_ERROR;
	}

	if (!flis_register_check_selection(sel_req, ref, com.uniq->layers))
		return CMD_SELECTION_ERROR;

	if (flis_locks_refuse_op(NULL, _("Registering layers")))
		return CMD_GENERIC_ERROR;

	/* Direct mutation on the calling thread — same exclusive
	 * discipline as the panel path (whose hook runs under the layer
	 * worker's stack writer lock). */
	flis_stack_writer_lock();
	/* Snapshot every layer for one-step undo (pixels change). */
	historic *undo = NULL;
	if (undo_prepare_flis_layers(com.uniq->layers, com.uniq->layers,
	                             UNDO_POSITION | UNDO_CANVAS, _("Register layers"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Register layers"));
		return CMD_GENERIC_ERROR;
	}
	int ret = (ref_chosen ? flis_register_layers_to : flis_register_layers)
			(ref, NULL, method, sel_req, tx, interp, clamp, method_id);
	undo_conclude_layers(undo, ret);
	flis_stack_writer_unlock();
	if (ret == FLIS_REG_ALIGNED)
		return CMD_OK;
	if (ret) {
		siril_log_error(_("flis_register_layers failed\n"));
		return CMD_GENERIC_ERROR;
	}

	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

/* =====================================================================
 * Canvas-scoped commands: act on the FLIS document's canvas
 * (com.uniq->canvas_w/h) and shift every layer's position to track
 * the change.  Layer pixel data is never touched.
 *
 * Each command snapshots the positions of all layers and the size of
 * the canvas for one-step undo (flis_canvas_prepare_undo()).
 * ===================================================================== */

int process_flis_canvas_resize(int nb) {
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_canvas_resize: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}
	gint w = 0, h = 0, dx = 0, dy = 0;
	for (int i = 1; i < nb; i++) {
		if (g_str_has_prefix(word[i], "-w=")) {
			if (!parse_int_arg(word[i] + 3, 1, FLIS_COORD_MAX, &w)) {
				siril_log_error(_("flis_canvas_resize: -w= must be a positive integer up to %d\n"), FLIS_COORD_MAX);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(word[i], "-h=")) {
			if (!parse_int_arg(word[i] + 3, 1, FLIS_COORD_MAX, &h)) {
				siril_log_error(_("flis_canvas_resize: -h= must be a positive integer up to %d\n"), FLIS_COORD_MAX);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(word[i], "-dx=")) {
			if (!parse_int_arg(word[i] + 4, -FLIS_COORD_MAX, FLIS_COORD_MAX, &dx)) {
				siril_log_error(_("flis_canvas_resize: -dx= must be an integer from %d to %d\n"),
				                -FLIS_COORD_MAX, FLIS_COORD_MAX);
				return CMD_ARG_ERROR;
			}
		} else if (g_str_has_prefix(word[i], "-dy=")) {
			if (!parse_int_arg(word[i] + 4, -FLIS_COORD_MAX, FLIS_COORD_MAX, &dy)) {
				siril_log_error(_("flis_canvas_resize: -dy= must be an integer from %d to %d\n"),
				                -FLIS_COORD_MAX, FLIS_COORD_MAX);
				return CMD_ARG_ERROR;
			}
		} else {
			siril_log_error(_("flis_canvas_resize: unknown option '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	if (w == 0 || h == 0) {
		siril_log_error(_("flis_canvas_resize: -w= and -h= are required\n"));
		return CMD_ARG_ERROR;
	}
	/* Direct mutation on the calling thread — writer lock over
	 * the undo snapshot and the canvas op together. */
	flis_stack_writer_lock();
	historic *undo = NULL;
	if (flis_canvas_prepare_undo(_("Resize canvas"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Resize canvas"));
		return CMD_GENERIC_ERROR;
	}
	int canvas_ret = flis_canvas_resize((guint)w, (guint)h, dx, dy);
	flis_canvas_conclude_undo(undo, canvas_ret);
	flis_stack_writer_unlock();
	if (canvas_ret) return CMD_GENERIC_ERROR;
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_flis_canvas_fit(int nb) {
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_canvas_fit: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}
	gboolean include_invisible = FALSE;
	for (int i = 1; i < nb; i++) {
		if (!strcmp(word[i], "-all")) {
			include_invisible = TRUE;
		} else {
			siril_log_error(_("flis_canvas_fit: unknown option '%s'\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}
	/* Direct mutation on the calling thread — writer lock over
	 * the undo snapshot and the canvas op together. */
	flis_stack_writer_lock();
	historic *undo = NULL;
	if (flis_canvas_prepare_undo(_("Fit canvas to layers"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Fit canvas to layers"));
		return CMD_GENERIC_ERROR;
	}
	int canvas_ret = flis_canvas_fit_to_layers(include_invisible);
	flis_canvas_conclude_undo(undo, canvas_ret);
	flis_stack_writer_unlock();
	if (canvas_ret) return CMD_GENERIC_ERROR;
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

/* flis_crop and flis_canvas_crop: [x y width height], or the selection. */
static int flis_crop_command(int nb, gboolean crop_layers) {
	if (!is_current_image_flis()) {
		siril_log_error(_("%s: requires a FLIS image\n"), word[0]);
		return CMD_GENERIC_ERROR;
	}
	if (gui_iface.is_preview_active()) {
		siril_log_message(_("It is impossible to crop the image when a filter with preview session is active. "
						"Please consider to close the filter dialog first.\n"));
		return CMD_GENERIC_ERROR;
	}
	rectangle area = com.selection;
	if (nb == 5) {
		int v[4];
		for (int i = 0; i < 4; i++) {
			if (!parse_int_arg(word[i + 1], i < 2 ? 0 : 1, FLIS_COORD_MAX, &v[i])) {
				siril_log_error(_("%s: invalid value '%s'\n"), word[0], word[i + 1]);
				return CMD_ARG_ERROR;
			}
		}
		area = (rectangle){ v[0], v[1], v[2], v[3] };
	} else if (nb != 1) {
		siril_log_error(_("Usage: %s [x y width height]\n"), word[0]);
		return CMD_WRONG_N_ARG;
	} else if (area.w <= 0 || area.h <= 0) {
		siril_log_error(_("%s: select a region or provide x, y, width, height\n"), word[0]);
		return CMD_ARG_ERROR;
	}
	if (flis_canvas_crop(&area, crop_layers)) return CMD_GENERIC_ERROR;
	gui_iface.on_crop_complete();
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	notify_gfit_data_modified();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_flis_crop(int nb) {
	return flis_crop_command(nb, TRUE);
}

int process_flis_canvas_crop(int nb) {
	return flis_crop_command(nb, FALSE);
}

int process_flis_canvas_rotate(int nb) {
	const gboolean with_layers = nb > 2 && !g_strcmp0(word[2], "-layers");
	if (flis_refuse_more_args(nb, with_layers ? 2 : 1)) return CMD_ARG_ERROR;
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_canvas_rotate: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}
	if (nb < 2) {
		siril_log_error(_("Usage: flis_canvas_rotate <angle-degrees> [-layers]\n"));
		return CMD_WRONG_N_ARG;
	}
	double angle;
	if (!parse_double_arg(word[1], -G_MAXFLOAT, G_MAXFLOAT, &angle)) {
		siril_log_error(_("flis_canvas_rotate: angle must be a number\n"));
		return CMD_ARG_ERROR;
	}
	if (flis_locks_refuse_op(NULL, _("Rotating the canvas"))) return CMD_GENERIC_ERROR;
	/* Direct mutation on the calling thread — writer lock over
	 * the undo snapshot and the canvas op together. */
	flis_stack_writer_lock();
	historic *undo = NULL;
	if (with_layers ? undo_prepare_flis_layers(com.uniq->layers, com.uniq->layers,
	                                           UNDO_POSITION | UNDO_CANVAS, _("Rotate canvas"), &undo)
			: flis_canvas_prepare_undo(_("Rotate canvas"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Rotate canvas"));
		return CMD_GENERIC_ERROR;
	}
	int canvas_ret;
	if (with_layers) {   /* counter-clockwise in the command */
		gint64 first = 0, last = 0;
		canvas_ret = flis_canvas_rotate_with_layers(-angle, &first, &last);
		undo_conclude_layers(undo, canvas_ret);
	} else {
		canvas_ret = flis_canvas_rotate(angle);
		flis_canvas_conclude_undo(undo, canvas_ret);
	}
	flis_stack_writer_unlock();
	if (canvas_ret) return CMD_GENERIC_ERROR;
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_flis_canvas_mirrorx(int nb) {
	if (flis_refuse_more_args(nb, 0)) return CMD_ARG_ERROR;
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_canvas_mirrorx: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}
	/* Direct mutation on the calling thread — writer lock over
	 * the undo snapshot and the canvas op together. */
	flis_stack_writer_lock();
	historic *undo = NULL;
	if (flis_canvas_prepare_undo(_("Mirror canvas X"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Mirror canvas X"));
		return CMD_GENERIC_ERROR;
	}
	int canvas_ret = flis_canvas_mirrorx();
	flis_canvas_conclude_undo(undo, canvas_ret);
	flis_stack_writer_unlock();
	if (canvas_ret) return CMD_GENERIC_ERROR;
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_flis_canvas_mirrory(int nb) {
	if (flis_refuse_more_args(nb, 0)) return CMD_ARG_ERROR;
	if (!is_current_image_flis()) {
		siril_log_error(_("flis_canvas_mirrory: requires a FLIS image\n"));
		return CMD_GENERIC_ERROR;
	}
	/* Direct mutation on the calling thread — writer lock over
	 * the undo snapshot and the canvas op together. */
	flis_stack_writer_lock();
	historic *undo = NULL;
	if (flis_canvas_prepare_undo(_("Mirror canvas Y"), &undo)) {
		flis_stack_writer_unlock();
		undo_storage_refused(_("Mirror canvas Y"));
		return CMD_GENERIC_ERROR;
	}
	int canvas_ret = flis_canvas_mirrory();
	flis_canvas_conclude_undo(undo, canvas_ret);
	flis_stack_writer_unlock();
	if (canvas_ret) return CMD_GENERIC_ERROR;
	gui_iface.flis_invalidate_composite();
	gui_iface.flis_gui_update();
	gui_iface.redraw_image(REDRAW_ALL);
	return CMD_OK;
}

int process_detect_streaks(int nb) {
	// detect_streaks [-out=csv_file] [-bright] [length]
	/*if (get_thread_run()) {
		PRINT_ANOTHER_THREAD_RUNNING;
		return 1;
	}*/

	int startnb = 1;
	gboolean bright_target = FALSE;
	int initial_segment_length = 0;

	for (int i = startnb; i < nb; i++) {
		if (!g_strcmp0(word[i], "-bright")) bright_target = TRUE;
		else if (word[i][0] != '-') {
			gchar *end;
			initial_segment_length = g_ascii_strtoull(word[i], &end, 10);
			if (word[i] == end) {
				siril_log_message(_("Invalid argument to %s, aborting.\n"), word[i]);
				return CMD_ARG_ERROR;
			}
		}
		else {
			siril_log_message(_("Invalid argument %s, aborting.\n"), word[i]);
			return CMD_ARG_ERROR;
		}
	}

	clear_stars_list(FALSE);
	detect_streaks_main(gfit, initial_segment_length, bright_target, com.uniq ? 0 : com.seq.current,
			get_image_filename_no_ext(NULL, -1), FALSE);
	return CMD_OK;
}

/* Simple star removal.  The stars are detected again at each run, with the
 * parameters of the detection that were in force for the first one. */
struct ssr_data {
	destructor destroy_fn;
	double knoise;
	star_finder_params star_conf;
};

static int ssr_image_hook(struct generic_img_args *args, fits *fit, int threads) {
	struct ssr_data *d = args->user;
	if (!d)
		return 1;
	const int layer = (fit->naxes[2] == 3) ? 1 : 0;
	WITH_STARFINDER_CONF(&d->star_conf,
			simple_star_removal(fit, layer, d->knoise, NULL, &d->star_conf));
	return 0;
}

static gchar *ssr_log_hook(gpointer p, log_hook_detail detail) {
	const struct ssr_data *d = p;
	return g_strdup_printf(_("Simple star removal: noise factor %g"), d->knoise);
}

static gchar *ssr_serialize(gconstpointer user) {
	const struct ssr_data *d = user;
	GString *kv = nde_kv_start();
	nde_kv_add_double(kv, "knoise", d->knoise);
	synthstar_conf_to_kv(kv, &d->star_conf);
	return nde_kv_end(kv);
}

static gpointer ssr_deserialize(const gchar *blob, int version) {
	if (version > op_desc_ssr.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	double knoise;
	star_finder_params conf = { 0 };
	NDE_KV_REQUIRE(kv, nde_kv_get_double(kv, "knoise", &knoise) &&
	                   synthstar_conf_from_kv(kv, &conf));
	struct ssr_data *d = calloc(1, sizeof(*d));
	if (d) {
		d->destroy_fn = free;
		d->knoise = knoise;
		d->star_conf = conf;
	}
	g_hash_table_unref(kv);
	return d;
}

static gchar *ssr_check(gconstpointer user) {
	const struct ssr_data *d = user;
	if (!isfinite(d->knoise))
		return g_strdup(_("The noise factor must be a finite number."));
	return NULL;
}

int process_ssr(int nb) {
	double knoise = -0.1;
	if (nb == 2)
		knoise = g_ascii_strtod(word[1], NULL);

	clear_stars_list(FALSE);
	struct ssr_data *data = calloc(1, sizeof(struct ssr_data));
	struct generic_img_args *args = calloc(1, sizeof(struct generic_img_args));
	if (!data || !args) {
		PRINT_ALLOC_ERR;
		free(data);
		free(args);
		return CMD_ALLOC_ERROR;
	}
	data->destroy_fn = free;
	data->knoise = knoise;
	data->star_conf = com.pref.starfinder_conf;

	args->fit = gfit;
	args->op = &op_desc_ssr;
	args->verbose = TRUE;
	args->command_updates_gfit = TRUE;
	args->command = TRUE;
	args->user = data;
	args->max_threads = com.max_thread;
	if (!start_in_new_thread(generic_image_worker, args)) {
		free_generic_img_args(args);
		return CMD_GENERIC_ERROR;
	}
	return CMD_OK;
}

/* ==========================================================================
 * Op descriptors owned by command.c.  Defined here, after the static hook
 * functions they reference.  Forward-declared near the top of the file.
 * mem_ratio 0 means "no memory check" for these ops (matches the legacy sites
 * that set no mem_ratio).  Descriptions marked "default" are overridden at
 * variant sites (e.g. imoper add/sub/mul/div).
 * ========================================================================== */
const op_descriptor op_desc_denoise = {
	.id = "filters.denoise", .version = 1, .image_hook = denoise_image_hook,
	.log_hook = denoise_log_hook, .description = N_("NL-Bayes Denoising"),
	.mem_ratio = 3.0f, .flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE,
	.serialize = denoise_serialize, .deserialize = denoise_deserialize,
	.check = denoise_check,
};
const op_descriptor op_desc_gauss = {
	.id = "filters.gauss", .version = 1, .image_hook = gauss_image_hook,
	.log_hook = gauss_log_hook, .description = N_("Gaussian blur"),
	.mem_ratio = 2.0f, .flags = OP_MASK_CAPABLE,
	.serialize = gauss_serialize, .deserialize = gauss_deserialize,
	.check = gauss_check,
};
const op_descriptor op_desc_unsharp = {
	.id = "filters.unsharp", .version = 1, .image_hook = unsharp_cmd_image_hook,
	.log_hook = unsharp_log_hook, .description = N_("Unsharp mask"),
	.mem_ratio = 2.0f, .flags = OP_MASK_CAPABLE,
	.serialize = unsharp_serialize, .deserialize = unsharp_deserialize,
	.check = unsharp_check,
};
const op_descriptor op_desc_imoper = {
	.id = "arith.imoper", .version = 1, .image_hook = imoper_image_hook,
	.log_hook = imoper_log_hook, .description = N_("Image addition"),
	.mem_ratio = 2.0f, .flags = OP_MASK_CAPABLE,
	.serialize = imoper_serialize, .deserialize = imoper_deserialize,
	.check = imoper_check,
	.replay_pre = imoper_replay_pre,
};
const op_descriptor op_desc_addmax = {
	.id = "arith.addmax", .version = 1, .image_hook = addmax_image_hook,
	.log_hook = addmax_log_hook, .description = N_("Add max"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = addmax_serialize, .deserialize = addmax_deserialize,
	.replay_pre = addmax_replay_pre,
};
const op_descriptor op_desc_fdiv = {
	.id = "arith.fdiv", .version = 1, .image_hook = fdiv_image_hook,
	.log_hook = fdiv_log_hook, .description = N_("Image division"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = fdiv_serialize, .deserialize = fdiv_deserialize,
	.check = fdiv_check,
	.replay_pre = fdiv_replay_pre,
};
const op_descriptor op_desc_fmul = {
	.id = "arith.fmul", .version = 1, .image_hook = fmul_image_hook,
	.log_hook = fmul_log_hook, .description = N_("Scalar multiplication"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = fmul_serialize, .deserialize = fmul_deserialize,
	.check = fmul_check,
};
const op_descriptor op_desc_ssr = {
	.id = "star.ssr", .version = 1, .image_hook = ssr_image_hook,
	.log_hook = ssr_log_hook, .description = N_("Simple star removal"),
	.mem_ratio = 1.0f, .flags = 0,
	.serialize = ssr_serialize, .deserialize = ssr_deserialize,
	.check = ssr_check,
};
const op_descriptor op_desc_thresh = {
	.id = "arith.thresh", .version = 1, .image_hook = thresh_image_hook,
	.log_hook = thresh_log_hook, .description = N_("Threshold operation"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = thresh_serialize, .deserialize = thresh_deserialize,
	.check = thresh_check,
};
/* neg has no log_hook (the op does not possess one); paramless serializer */
const op_descriptor op_desc_neg = {
	.id = "arith.neg", .version = 1, .image_hook = neg_image_hook,
	.description = N_("Negative"), .mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = paramless_serialize, .deserialize = paramless_deserialize_v1,
};
const op_descriptor op_desc_nozero = {
	.id = "arith.nozero", .version = 1, .image_hook = nozero_image_hook,
	.log_hook = nozero_log_hook, .description = N_("Replace zeros"),
	.mem_ratio = 1.0f, .flags = 0,
	.serialize = nozero_serialize, .deserialize = nozero_deserialize,
	.check = nozero_check,
};
const op_descriptor op_desc_ddp = {
	.id = "filters.ddp", .version = 1, .image_hook = ddp_image_hook,
	.log_hook = ddp_log_hook, .description = N_("Digital Development Processing"),
	.mem_ratio = 2.0f, .flags = OP_MASK_CAPABLE,
	.serialize = ddp_serialize, .deserialize = ddp_deserialize,
	.check = ddp_check,
};
const op_descriptor op_desc_ffill = {
	.id = "arith.ffill", .version = 1, .image_hook = ffill_image_hook,
	.log_hook = ffill_log_hook, .description = N_("Fill mirrored region"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = ffill_serialize, .deserialize = ffill_deserialize,
	.check = ffill_check,
};
const op_descriptor op_desc_fill = {
	.id = "arith.fill", .version = 1, .image_hook = fill_image_hook,
	.log_hook = fill_log_hook, .description = N_("Fill region"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = fill_serialize, .deserialize = fill_deserialize,
	.check = fill_check,
};
const op_descriptor op_desc_offset = {
	.id = "arith.offset", .version = 1, .image_hook = offset_image_hook,
	.log_hook = offset_log_hook, .description = N_("Offset"),
	.mem_ratio = 1.0f, .flags = OP_MASK_CAPABLE,
	.serialize = offset_serialize, .deserialize = offset_deserialize,
	.check = offset_check,
};
/* grey_flat has no log_hook; paramless serializer */
const op_descriptor op_desc_grey_flat = {
	.id = "color.grey_flat", .version = 1, .image_hook = grey_flat_image_hook,
	.description = N_("Grey flat"), .mem_ratio = 1.0f, .flags = 0,
	.serialize = paramless_serialize, .deserialize = paramless_deserialize_v1,
};
/* log stretch has no log_hook and does no memory check; paramless serializer */
const op_descriptor op_desc_logstretch = {
	.id = "stretch.log", .version = 1, .image_hook = log_image_hook,
	.description = N_("Log stretch"), .mem_ratio = 0.0f, .flags = 0,
	.serialize = paramless_serialize, .deserialize = paramless_deserialize_v1,
};
const op_descriptor op_desc_entropy = {
	.id = "stats.entropy", .version = 1, .image_hook = entropy_image_hook,
	.log_hook = entropy_log_hook, .description = N_("Entropy"),
	.mem_ratio = 1.0f, .flags = 0,
};
const op_descriptor op_desc_bg = {
	.id = "stats.bg", .version = 1, .image_hook = bg_image_hook,
	.log_hook = bg_log_hook, .description = N_("Background"),
	.mem_ratio = 1.0f, .flags = 0,
};
const op_descriptor op_desc_bgnoise = {
	.id = "stats.bgnoise", .version = 1, .image_hook = bgnoise_image_hook,
	.log_hook = bgnoise_log_hook, .description = N_("Background noise"),
	.mem_ratio = 1.0f, .flags = 0,
};
const op_descriptor op_desc_cdg = {
	.id = "stats.cdg", .version = 1, .image_hook = cdg_image_hook,
	.log_hook = cdg_log_hook, .description = N_("Center of gravity"),
	.mem_ratio = 1.0f, .flags = 0,
};
/* findhot has no log_hook and does no memory check */
const op_descriptor op_desc_findhot = {
	.id = "cfa.findhot", .version = 1, .image_hook = findhot_image_hook,
	.description = N_("Find Hot/Cold Pixels"), .mem_ratio = 0.0f, .flags = 0,
};
/* fix_xtrans has no log_hook; paramless serializer */
const op_descriptor op_desc_fix_xtrans = {
	.id = "cfa.fix_xtrans", .version = 1, .image_hook = fix_xtrans_image_hook,
	.description = N_("Fix X-Trans artefacts"), .mem_ratio = 1.0f,
	.flags = OP_REQ_MONO,   /* a CFA pattern only exists before debayering */
	.serialize = paramless_serialize, .deserialize = paramless_deserialize_v1,
};
const op_descriptor op_desc_limit = {
	.id = "arith.limit", .version = 1, .image_hook = limit_image_hook,
	.log_hook = limit_log_hook, .description = N_("Limit pixels"),
	.mem_ratio = 0.0f, .flags = 0,
	.serialize = limit_serialize, .deserialize = limit_deserialize,
	.check = limit_check,
};
const op_descriptor op_desc_stat = {
	.id = "stats.stat", .version = 1, .image_hook = stat_cmd_image_hook,
	.log_hook = stat_log_hook, .description = N_("Statistics"),
	.mem_ratio = 1.0f, .flags = 0,
};
const op_descriptor op_desc_autoghs_unlinked = {
	.id = "stretch.autoghs_unlinked", .version = 1, .image_hook = autoghs_unlinked_hook,
	.log_hook = autoghs_unlinked_log_hook, .description = N_("AutoGHS (unlinked)"),
	.mem_ratio = 0.0f, .flags = OP_MASK_CAPABLE,
	.serialize = autoghs_unlinked_serialize, .deserialize = autoghs_unlinked_deserialize,
	.check = autoghs_unlinked_check,
};
