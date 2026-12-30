/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
 * Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
 * Reference site is https://free-astro.org/index.php/Siril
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

#include <math.h>

#include "algos/colors.h"
#include "core/gui_iface.h"
#include "core/fits_region.h"
#include "core/nde/nde_history.h"
#include "core/op_descriptors.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "filters/synthstar.h"
#include "filters/unpurple.h"
#include "io/image_format_fits.h"
#include "opencv/opencv.h"

/* NDE serializers (phase 4.5 Convention 2 — captured effective star list).
 *
 * When withstarmask is TRUE the binary star mask is GENERATED from com.stars at
 * the construction site, so we stash the effective star list (`stars=` blob,
 * shared codec in synthstar.c) and regenerate the mask at replay:
 * generate_binary_starmask needs only the target fits + threshold + com.stars,
 * which replay_pre reinstalls from the blob before calling it.  When
 * withstarmask is FALSE there is no external input and the op serializes as
 * plain POD (no stars key). */
static gchar *unpurple_serialize(gconstpointer user) {
	const struct unpurpleargs *p = user;
	GString *kv = nde_kv_start();
	nde_kv_add_double(kv, "mod_b", p->mod_b);
	nde_kv_add_double(kv, "thresh", p->thresh);
	nde_kv_add_bool(kv, "withstarmask", p->withstarmask);
	if (p->withstarmask) {
		/* Provenance of the star set the mask was built from (see synthstar.h).
		 * EXPLICIT ⇒ pin the list; DELEGATED ⇒ record the detection params. */
		if (p->star_auto) {
			nde_kv_add_bool(kv, "stars_auto", TRUE);
			synthstar_conf_to_kv(kv, &p->star_conf);
		} else if (p->stars_blob && *p->stars_blob) {
			nde_kv_add_str(kv, "stars", p->stars_blob);
		}
	}
	return nde_kv_end(kv);
}

static gpointer unpurple_deserialize(const gchar *blob, int version) {
	if (version > op_desc_unpurple.version)
		return NULL;
	GHashTable *kv = nde_kv_parse(blob);
	double mod_b, thresh;
	gboolean withstarmask;
	NDE_KV_REQUIRE(kv, nde_kv_get_double(kv, "mod_b", &mod_b) &&
	                   nde_kv_get_double(kv, "thresh", &thresh) &&
	                   nde_kv_get_bool(kv, "withstarmask", &withstarmask));
	gboolean auto_d = FALSE;
	nde_kv_get_bool(kv, "stars_auto", &auto_d);
	const char *stars = nde_kv_get_str(kv, "stars");
	star_finder_params conf;
	/* A withstarmask record must carry a provenance: a pinned list (EXPLICIT)
	 * or a complete detection conf (DELEGATED).  Anything else (e.g. a
	 * pre-feature record) stays honestly non-replayable. */
	if (withstarmask) {
		if (auto_d) {
			NDE_KV_REQUIRE(kv, synthstar_conf_from_kv(kv, &conf));
		} else if (!stars || !*stars) {
			g_hash_table_unref(kv);
			return NULL;
		}
	}
	struct unpurpleargs *p = new_unpurple_args();
	if (p) {
		p->mod_b = mod_b;
		p->thresh = thresh;
		p->withstarmask = withstarmask;
		p->applying = TRUE;
		if (withstarmask && auto_d) {
			p->star_auto = TRUE;
			p->star_conf = conf;
		} else if (stars && *stars) {
			p->stars_blob = g_strdup(stars);
		}
	}
	g_hash_table_unref(kv);
	return p;
}

static gchar *unpurple_check(gconstpointer user) {
	const struct unpurpleargs *d = user;
	if (!isfinite(d->mod_b) || !isfinite(d->thresh))
		return g_strdup(_("The amount and the threshold must be finite numbers."));
	return NULL;
}

/* replay_pre: for the mask variant, rebuild the binary star mask against the
 * replay target.  EXPLICIT ⇒ reinstall com.stars from the pinned blob and let
 * the mask build consume it.  DELEGATED ⇒ re-detect with the recorded conf
 * (ignoring com.stars).  The POD variant (no mask) is a no-op. */
static int unpurple_replay_pre(gpointer user, GHashTable *kv, fits *target) {
	(void)kv;
	struct unpurpleargs *p = user;
	if (!p->withstarmask)
		return 0;
	if (!p->star_auto) {
		int nb = 0;
		psf_star **arr = synthstar_stars_from_blob(p->stars_blob, &nb);
		if (!arr || nb < 1)
			return 1;
		replace_com_stars(arr);   /* installs + frees any previous list */
	}
	p->starmask = calloc(1, sizeof(fits));
	if (!p->starmask)
		return 1;
	const star_finder_params *ov = p->star_auto ? &p->star_conf : NULL;
	if (generate_binary_starmask(target, &p->starmask, p->thresh, NULL, NULL, NULL, ov)) {
		free(p->starmask);
		p->starmask = NULL;
		return 1;
	}
	p->starmask_needs_freeing = TRUE;
	return 0;
}

/* Op descriptor — single source of truth for this operation (op_descriptor.h) */
const op_descriptor op_desc_unpurple = {
	.id = "filters.unpurple", .version = 1,
	.image_hook = unpurple_image_hook,
	.log_hook = unpurple_log_hook,
	.description = N_("Unpurple Filter"),
	.mem_ratio = 2.0f,
	.flags = OP_MASK_CAPABLE | OP_ROI_CAPABLE | OP_REQ_RGB,
	.serialize = unpurple_serialize, .deserialize = unpurple_deserialize,
	.check = unpurple_check,
	.replay_pre = unpurple_replay_pre,
};

/*****************************************************************************
 *      U N P U R P L E   A L L O C A T O R   A N D   D E S T R U C T O R    *
 ****************************************************************************/

/* Allocator for unpurpleargs */
struct unpurpleargs *new_unpurple_args() {
	struct unpurpleargs *args = calloc(1, sizeof(struct unpurpleargs));
	if (args) {
		args->destroy_fn = free_unpurple_args;
	}
	return args;
}

/* Destructor for unpurpleargs */
void free_unpurple_args(void *ptr) {
	struct unpurpleargs *args = (struct unpurpleargs *)ptr;
	if (!args)
		return;

	if (args->starmask_needs_freeing && args->starmask) {
		clearfits(args->starmask);
		free(args->starmask);
		args->starmask = NULL;
	}
	g_free(args->stars_blob);
	free(ptr);
}

// TODO: Perhaps we still need a better purple detector?
static gboolean is_purple(float red, float green, float blue) {
	float h, s, v;
	rgb_to_hsvf(red, green, blue, &h, &s, &v);

	return (h >= 0.40f && h <= 0.99f) && (s >= 0.0f) && (v >= 0.0f);
}

int generate_binary_starmask(fits *fit, fits **star_mask, double threshold,
                             gchar **stars_blob_out, gboolean *auto_out,
                             star_finder_params *conf_out,
                             const star_finder_params *conf_override) {
	gboolean stars_needs_freeing = FALSE;
	psf_star **stars = NULL;
	int channel = 1;
	int nb_stars = 0;
	/* DELEGATED replay: ignore com.stars and re-detect with the recorded conf.
	 * Capture / EXPLICIT replay: consume com.stars, auto-detecting when empty. */
	gboolean force_detect = (conf_override != NULL);
	gboolean auto_detected = FALSE;

	if (!force_detect) {
		// Private, reader-locked copy of com.stars so the starmask loop below can
		// run off the main thread without racing a concurrent free/replace.
		stars = snapshot_com_stars(&nb_stars);
		if (stars)
			stars_needs_freeing = TRUE;
	}

	int dimx = fit->naxes[0];
	int dimy = fit->naxes[1];
	int count = dimx * dimy;

	// Do we have stars from Dynamic PSF or not?
	if (nb_stars < 1) {
		auto_detected = TRUE;
		// snapshot_com_stars() can return a non-NULL (but empty) array if the
		// first duplicate_psf failed; free it before peaker() overwrites stars.
		// (stars / stars_needs_freeing are unconditionally reassigned just below.)
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		image *input_image = NULL;
		input_image = calloc(1, sizeof(image));
		input_image->fit = fit;
		input_image->from_seq = NULL;
		input_image->index_in_seq = -1;
		if (conf_override)
			WITH_STARFINDER_CONF(conf_override,
					stars = peaker(input_image, channel, &com.pref.starfinder_conf, &nb_stars,
							NULL, FALSE, FALSE, 0, com.pref.starfinder_conf.profile, com.max_thread));
		else
			stars = peaker(input_image, channel, &com.pref.starfinder_conf, &nb_stars,
							NULL, FALSE, FALSE, 0, com.pref.starfinder_conf.profile, com.max_thread);
		free(input_image);
		stars_needs_freeing = TRUE;
	}

	if (starcount(stars) < 1) {
		siril_log_error(_("No stars detected in the image.\n"));
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		return -1;
	}

	/* NDE Convention 2: record provenance for replay (capture only — an
	 * override implies we are already replaying).  EXPLICIT ⇒ pin the effective
	 * list; DELEGATED ⇒ record the detection params (the list is dropped, so
	 * replay re-detects against amended upstream pixels). */
	if (auto_out)
		*auto_out = auto_detected;
	if (!force_detect) {
		if (auto_detected) {
			if (conf_out)
				*conf_out = com.pref.starfinder_conf;
		} else if (stars_blob_out) {
			g_free(*stars_blob_out);
			*stars_blob_out = synthstar_stars_to_blob(stars, nb_stars);
		}
	}

	siril_log_message(_("Creating binary star mask for %d stars...\n"), nb_stars);
	if (new_fit_image(star_mask, dimx, dimy, 1, DATA_USHORT)) {
		if (stars_needs_freeing)
			free_fitted_stars(stars);
		return -1;
	}

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
	for (size_t i = 0; i < dimx * dimy; i++) {
		(*star_mask)->pdata[0][i] = 0;
	}

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread)
#endif
	for (int n = 0; n < nb_stars; n++) {
		int size = (int) 2 * max(stars[n]->fwhmx, stars[n]->fwhmy);

		// The fringe factor tries to adjust the star size to allow for the purple fringe
		// The threshold slider decides the scaling factor
		double base_fringe = 10.0;
		double fringe = base_fringe + threshold * pow(size, 1.5);
		size = sqrt(pow(size, 2) + pow(fringe, 2));

		if (size % 2 == 0)
			size++;

		int x0 = (int)(stars[n]->xpos - size / 2);
		int y0 = (int)((dimy - stars[n]->ypos) - size / 2);
		for (int y = 0; y < size; y++) {
			for (int x = 0; x < size; x++) {
				int px = x0 + x;
				int py = y0 + y;
				if (px >= 0 && px < dimx && py >= 0 && py < dimy) {
					int idx = py * dimx + px;
					if (idx >= 0 && idx < count) {
						double dx = x - (size / 2.0);
						double dy = y - (size / 2.0);
						double distance = sqrt(dx * dx + dy * dy);
						int is_star = (distance <= (size / 2.0)) ? 1 : 0;
						(*star_mask)->pdata[0][idx] = is_star ? USHRT_MAX : (*star_mask)->pdata[0][idx];
					}
				}
			}
		}
	}

	if (stars_needs_freeing)
		free_fitted_stars(stars);

	return 0;
}

gchar *unpurple_log_hook(gpointer p, log_hook_detail detail) {
	struct unpurpleargs *args = (struct unpurpleargs*) p;
	gchar *message = g_strdup_printf(_("Unpurple mod: %.2f, threshold: %.2f, starmask: %s"),
			args->mod_b, args->thresh, args->withstarmask ? _("true"): _("false"));
	return message;
}

//TODO improve this filter!
static int unpurple_filter(struct unpurpleargs *args) {
	fits *fit = args->fit;
	fits *starmask = args->starmask;
	double mod_b = args->mod_b;
	double thresh = args->thresh;
	gboolean withstarmask = args->withstarmask;

	if (mod_b < 1) {
		for (size_t j = 0; j < fit->ry; j++) {
			size_t offset = j * fit->rx;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(com.max_thread) if (com.max_thread > 1)
#endif
			for (size_t i = 0; i < fit->rx; i++) {
				float red, green, blue;
				if (fit->type == DATA_USHORT) {
					red = fit->pdata[RLAYER][i + offset] * INV_USHRT_MAX_SINGLE;
					green = fit->pdata[GLAYER][i + offset] * INV_USHRT_MAX_SINGLE;
					blue = fit->pdata[BLAYER][i + offset] * INV_USHRT_MAX_SINGLE;
				} else {
					red = fit->fpdata[RLAYER][i + offset];
					green = fit->fpdata[GLAYER][i + offset];
					blue = fit->fpdata[BLAYER][i + offset];
				}
				float luminance = 0.299f * red + 0.587f * green + 0.114f * blue;

				// Is this purple?
				if (is_purple(red, green, blue)) {

					// Only affect pixels that fall in the starmask or are greater than our background luminance threshold
					if ((withstarmask && starmask->pdata[RLAYER][i + offset] > 0) || (!withstarmask && luminance > thresh))  {

						// If we're modifying blue
						if (mod_b < 1.0) {
							// Scale colour values
							float target_blue = green * (0.587f / 0.114f);
							blue = blue * (float) mod_b + target_blue * (1.0f - (float) mod_b);

							// Scale luminance for blue channel. This is bloated from the chromatic aberration
							float luminance_factor = green;
							blue = blue * ((float) mod_b * luminance_factor + (float) mod_b);

							if (fit->type == DATA_USHORT) {
								fit->pdata[BLAYER][i + offset] = blue * USHRT_MAX_SINGLE;
							} else {
								fit->fpdata[BLAYER][i + offset] = blue;
							}
						}
					}
				}
			}
		}
	}


	if (fit == gfit && args->applying) {
		siril_log_info(_("Unpurple filter applied: mod_b=%.3f, threshold=%.3f, withstarmask=%d\n"),
								args->mod_b, args->thresh, args->withstarmask);
	}

	return 0;
}

/* The actual unpurple processing hook */
int unpurple_image_hook(struct generic_img_args *args, fits *fit, int nb_threads) {
	struct unpurpleargs *params = (struct unpurpleargs *)args->user;
	if (!params || (params->withstarmask && !params->starmask))
		return 1;
	params->fit = fit;
	if (args->for_roi && params->withstarmask) {
		/* fit is a crop of the image, the star mask is not */
		fits *full_mask = params->starmask, mask = { 0 };
		int retval = crop_fits_region(full_mask, &args->roi_rect, &mask);
		if (!retval) {
			params->starmask = &mask;
			retval = unpurple_filter(params);
			params->starmask = full_mask;
		}
		clearfits(&mask);
		return retval;
	}
	return unpurple_filter(params);
}

