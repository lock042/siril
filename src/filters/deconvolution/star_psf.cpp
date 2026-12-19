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

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_log.h"
extern "C" {
#include "algos/PSF.h"
#include "algos/star_finder.h"
}
#include "filters/deconvolution/deconvolution.h"
#include "filters/deconvolution/star_psf.hpp"

// Approximate positions and size of the stars of args->fit: the ones already detected if they
// come from this image, or by looking for them
static bool find_stars(const estk_data *args, std::vector<star_psf::position>& positions, double& fwhm) {
    const fits *fit = args->fit;
    std::vector<double> widths;
    auto add = [&](psf_star **stars) {
        for (int i = 0; stars && stars[i]; i++) {
            if (stars[i]->has_saturated)
                continue;
            // the coordinates of stars are from the top of the image
            positions.push_back({ stars[i]->xpos, fit->ry - 1 - stars[i]->ypos });
            widths.push_back(std::sqrt(std::fabs(stars[i]->fwhmx * stars[i]->fwhmy)));
        }
    };
    // ROIs and the images of sequences are not the one where com.stars was detected
    if (!sequence_is_running && gfit && fit->rx == gfit->rx && fit->ry == gfit->ry) {
        g_rw_lock_reader_lock(&com.stars_lock);
        add(com.stars);
        g_rw_lock_reader_unlock(&com.stars_lock);
    }
    if (positions.empty()) {
        static constexpr int MAX_DETECTED = 2000;
        siril_log_message(_("No stars detected. Finding suitable non-saturated stars...\n"));
        star_finder_params sfpar = com.pref.starfinder_conf;
        sfpar.min_A = sfpar.max_A = 0.0; // selected later, relatively to the noise and to the maximum of the image
        sfpar.profile = PSF_MOFFAT_BFREE;
        image input = {};
        input.fit = args->fit;
        input.from_seq = NULL;
        input.index_in_seq = -1;
        int nb_stars = 0;
        const int layer = fit->naxes[2] > 1 ? 1 : 0; // green for colour images
        psf_star **detected = peaker(&input, layer, &sfpar, &nb_stars, NULL, FALSE, TRUE, MAX_DETECTED, sfpar.profile, com.max_thread);
        if (detected && nb_stars > 0)
            add(detected);
        free_fitted_stars(detected);
    }
    if (positions.empty())
        return false;
    std::nth_element(widths.begin(), widths.begin() + widths.size() / 2, widths.end());
    fwhm = widths[widths.size() / 2];
    return true;
}

// Makes a PSF with the given number of channels, 1 or the number of channels of the image, from its stars.
// args->fdata must hold the pixels of args->fit. args->ks is increased if it is too small for the PSF,
// unless args->recalc_ks is FALSE. Returns NULL if there are no usable stars.
extern "C" float *estimate_kernel_from_stars(estk_data *args, int channels) {
    std::vector<star_psf::position> positions;
    double fwhm;
    const char *advice = _("No suitable stars in this image to make a PSF. Use a blind estimate or a manual PSF instead.\n");
    if (!find_stars(args, positions, fwhm)) {
        siril_log_error(advice);
        return NULL;
    }
    const int w = args->rx, h = args->ry, size = w * h;
    std::vector<star_psf::moffat> models;
    for (int c = 0; c < channels; c++) {
        img_t<float> f(w, h);
        const float *data = args->fdata + (size_t) c * size;
        if (channels == (int) args->nchans) {
            std::copy(data, data + size, f.data.begin());
        } else { // luminance
            for (int i = 0; i < size; i++) {
                float sum = 0.f;
                for (unsigned k = 0; k < args->nchans; k++)
                    sum += args->fdata[(size_t) k * size + i];
                f[i] = sum / args->nchans;
            }
        }
        models.push_back(star_psf::fit(f, positions, fwhm));
    }
    // a channel without stars gets the PSF of another one
    const auto valid = std::find_if(models.begin(), models.end(), [](const star_psf::moffat& m) { return m.nb_stars > 0; });
    if (valid == models.end()) {
        siril_log_error(advice);
        return NULL;
    }
    const star_psf::moffat fallback = *valid;
    for (int c = 0; c < channels; c++) {
        star_psf::moffat& model = models[c];
        if (model.nb_stars == 0) {
            siril_log_warning(_("No suitable stars in channel #%d, using the PSF of another channel\n"), c);
            model = fallback;
        }
        if (args->symkern)
            model.make_symmetric();
        args->star_fwhm[c] = std::sqrt(model.fwhm_max() * model.fwhm_min());
        args->star_beta[c] = model.beta;
        args->star_ratio[c] = model.fwhm_max() / model.fwhm_min();
        args->star_angle[c] = args->symkern ? 0.f : model.angle();
        if (channels > 1)
            siril_log_message(_("Channel #%d: %d stars with a FWHM of %.2f px, beta %.2f, elongation %.2f\n"), c, model.nb_stars, args->star_fwhm[c], args->star_beta[c], args->star_ratio[c]);
        else
            siril_log_message(_("%d stars with a FWHM of %.2f px, beta %.2f, elongation %.2f\n"), model.nb_stars, args->star_fwhm[c], args->star_beta[c], args->star_ratio[c]);
    }
    std::vector<star_psf::gaussian> psfs;
    int needed = 3;
    for (const star_psf::moffat& model : models) {
        psfs.emplace_back(model);
        needed = std::max(needed, psfs.back().kernel_size());
    }
    args->nb_star_psfs = channels;
    needed = std::min(needed, (std::min(w, h) - 1) / 2 * 2 + 1);
    if (args->ks < needed) {
        if (args->recalc_ks) {
            siril_log_message(_("PSF size increased from %d to %d for it to be complete\n"), args->ks, needed);
            args->ks = needed;
        } else {
            siril_log_warning(_("Warning: a PSF size of %d is too small for these stars. The recommended size is %d.\n"), args->ks, needed);
        }
    }
    float *kernel = (float *) malloc((size_t) args->ks * args->ks * channels * sizeof(float));
    if (!kernel) {
        PRINT_ALLOC_ERR;
        return NULL;
    }
    for (int c = 0; c < channels; c++)
        psfs[c].fill(kernel + (size_t) c * args->ks * args->ks, args->ks);
    return kernel;
}
