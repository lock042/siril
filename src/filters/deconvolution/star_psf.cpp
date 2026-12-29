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

#include <memory>

#include "core/siril.h"
#include "core/proto.h"
#include "core/siril_log.h"
extern "C" {
#include "algos/PSF.h"
#include "algos/star_finder.h"
}
#include "filters/deconvolution/deconvolution.h"
#include "filters/deconvolution/star_psf.hpp"
#include "filters/deconvolution/varying_psf.hpp"

// Approximate positions and size of the stars of args->fit: the ones already detected if they
// come from this image, or by looking for them. If everywhere, look for as many as possible, also in corners
// where they can be elongated
static bool find_stars(const estk_data *args, std::vector<star_psf::position>& positions, double& fwhm, bool everywhere = false) {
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
    if (!everywhere && !sequence_is_running && gfit && fit->rx == gfit->rx && fit->ry == gfit->ry) {
        g_rw_lock_reader_lock(&com.stars_lock);
        add(com.stars);
        g_rw_lock_reader_unlock(&com.stars_lock);
    }
    if (positions.empty()) {
        const int max_detected = everywhere ? 5000 : 2000;
        if (!everywhere)
            siril_log_message(_("No stars detected. Finding suitable non-saturated stars...\n"));
        star_finder_params sfpar = com.pref.starfinder_conf;
        sfpar.min_A = sfpar.max_A = 0.0; // selected later, relatively to the noise and to the maximum of the image
        sfpar.profile = PSF_MOFFAT_BFREE;
        if (everywhere)
            sfpar.roundness = std::min(sfpar.roundness, 0.3);
        image input = {};
        input.fit = args->fit;
        input.from_seq = NULL;
        input.index_in_seq = -1;
        int nb_stars = 0;
        const int layer = fit->naxes[2] > 1 ? 1 : 0; // green for colour images
        psf_star **detected = peaker(&input, layer, &sfpar, &nb_stars, NULL, FALSE, TRUE, max_detected, sfpar.profile, com.max_thread);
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

// A channel of args->fdata, or the luminance if there must be only one
static img_t<float> get_channel(const estk_data *args, int channels, int c) {
    const int size = args->rx * args->ry;
    img_t<float> f(args->rx, args->ry);
    const float *data = args->fdata + (size_t) c * size;
    if (channels == (int) args->nchans) {
        std::copy(data, data + size, f.data.begin());
    } else {
        for (int i = 0; i < size; i++) {
            float sum = 0.f;
            for (unsigned k = 0; k < args->nchans; k++)
                sum += args->fdata[(size_t) k * size + i];
            f[i] = sum / args->nchans;
        }
    }
    return f;
}

// Makes a PSF with the given number of channels, 1 or the number of channels of the image, from its stars.
// args->fdata must hold the pixels of args->fit. args->ks is increased if it is too small for the PSF,
// unless args->recalc_ks is FALSE. Returns NULL if there are no usable stars.
extern "C" float *estimate_kernel_from_stars(estk_data *args, int channels) try {
    std::vector<star_psf::position> positions;
    double fwhm;
    const char *advice = _("No suitable stars in this image to make a PSF. Use a blind estimate or a manual PSF instead.\n");
    if (!find_stars(args, positions, fwhm)) {
        siril_log_error(advice);
        return NULL;
    }
    const int w = args->rx, h = args->ry;
    std::vector<star_psf::moffat> models;
    for (int c = 0; c < channels; c++) {
        models.push_back(star_psf::fit(get_channel(args, channels, c), positions, fwhm));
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
} CATCH_OUT_OF_MEMORY(NULL)

extern "C" psf_field *make_psf_field(estk_data *args, int channels, float **kernel) try {
    static constexpr double STEP = 150.0; // pixels between the positions where the PSF is computed
    std::vector<star_psf::position> positions;
    double fwhm;
    *kernel = NULL;
    siril_log_message(_("Looking for stars in the whole image...\n"));
    std::vector<star_psf::profile_model> models;
    if (find_stars(args, positions, fwhm, true))
        for (int c = 0; c < channels; c++)
            models.emplace_back(get_channel(args, channels, c), positions, fwhm);
    if (models.empty() || std::any_of(models.begin(), models.end(), [](const star_psf::profile_model& m) { return !m.valid(); })) {
        siril_log_warning(_("Warning: there are fewer than %d suitable stars, not enough to measure how the PSF varies. Using the same PSF for the whole image.\n"), star_psf::profile_model::MIN_STARS);
        return NULL;
    }
    if (args->symkern)
        siril_log_warning(_("Warning: a PSF that varies is never made symmetric\n"));
    auto field = std::make_unique<psf_field>();
    field->ks = args->recalc_ks ? models[0].get_size() : args->ks;
    star_psf::init_field(*field, args->rx, args->ry, STEP, models);
    if (field->ks < field->profile_size)
        siril_log_warning(_("Warning: a PSF size of %d is too small for these stars. The recommended size is %d.\n"), field->ks, field->profile_size);
    const size_t pixels = (size_t) field->ks * field->ks, nodes = (size_t) field->nx * field->ny;
    *kernel = (float *) calloc(pixels * channels, sizeof(float));
    if (!*kernel) {
        PRINT_ALLOC_ERR;
        return NULL;
    }
    for (int c = 0; c < channels; c++) {
        const star_psf::field_summary s = star_psf::fill_field(*field, c, models[c]);
        if (channels > 1)
            siril_log_message(_("Channel #%d: PSF from %d stars, with a FWHM between %.2f and %.2f px depending on the position, elongation up to %.2f. They will be reduced to about %.2f px\n"),
                    c, models[c].nb_stars(), s.smallest, s.largest, s.elongation, s.target);
        else
            siril_log_message(_("PSF from %d stars, with a FWHM between %.2f and %.2f px depending on the position, elongation up to %.2f. They will be reduced to about %.2f px\n"),
                    models[c].nb_stars(), s.smallest, s.largest, s.elongation, s.target);
        siril_log_debug("polynomials of order %d\n", models[c].get_order());
        for (size_t i = 0; i < nodes * pixels; i++)
            (*kernel)[c * pixels + i % pixels] += field->kernels[(c * nodes) * pixels + i] / nodes;
    }
    args->ks = field->ks;
    return field.release();
} catch (const std::bad_alloc&) {
    free(*kernel);
    *kernel = NULL;
    siril_log_error(_("Error: not enough memory for deconvolution.\n"));
    return NULL;
}

// The header of exported values: size and channels of the image, step, size of kernels, flipped
static constexpr int EXPORT_HEADER = 6;

extern "C" double *psf_field_export(const psf_field *field, size_t *size) {
    *size = 0;
    if (!field || field->source.empty())
        return NULL;
    double *values = (double *) malloc((EXPORT_HEADER + field->source.size() - 1) * sizeof(double));
    if (!values) {
        PRINT_ALLOC_ERR;
        return NULL;
    }
    const double header[EXPORT_HEADER] = { (double) field->w, (double) field->h, (double) field->channels,
        field->source[0], (double) field->ks, field->flipped ? 1.0 : 0.0 };
    std::copy_n(header, EXPORT_HEADER, values);
    std::copy(field->source.begin() + 1, field->source.end(), values + EXPORT_HEADER);
    *size = EXPORT_HEADER + field->source.size() - 1;
    return values;
}

extern "C" psf_field *psf_field_import(const double *values, size_t size) try {
    static constexpr double MAX_IMAGE = 1e6, MAX_KERNEL = 1e4, MAX_VALUES = 4e9; // they can come from a bad file
    if (!values || size < EXPORT_HEADER || !std::all_of(values, values + EXPORT_HEADER, [](double v) { return std::isfinite(v); }))
        return NULL;
    const double w = values[0], h = values[1], channels = values[2], step = values[3], ks = values[4];
    if (w < 1.0 || w > MAX_IMAGE || h < 1.0 || h > MAX_IMAGE || (channels != 1.0 && channels != 3.0) || step < 10.0
            || ks < 1.0 || ks > MAX_KERNEL || std::fmod(ks, 2.0) != 1.0
            || (w / step + 2.0) * (h / step + 2.0) * ks * ks * channels > MAX_VALUES)
        return NULL;
    std::vector<star_psf::profile_model> models;
    const double *in = values + EXPORT_HEADER, *end = values + size;
    for (int c = 0; c < (int) channels; c++) {
        models.emplace_back(in, end);
        if (!in || models[c].get_size() != models[0].get_size())
            return NULL;
    }
    if (in != end)
        return NULL;
    auto field = std::make_unique<psf_field>();
    field->ks = ks;
    star_psf::init_field(*field, w, h, step, models);
    for (int c = 0; c < field->channels; c++)
        star_psf::fill_field(*field, c, models[c]);
    if (values[5] != 0.0)
        field->flip();
    return field.release();
} CATCH_OUT_OF_MEMORY(NULL)

extern "C" psf_field *psf_field_ref(psf_field *field) {
    if (field)
        field->references++;
    return field;
}

extern "C" void psf_field_unref(psf_field *field) {
    if (field && --field->references == 0)
        delete field;
}

extern "C" void psf_field_flip(psf_field *field) {
    if (field)
        field->flip();
}

extern "C" gboolean psf_field_matches(const psf_field *field, int width, int height, int channels) {
    return field && field->w == width && field->h == height && field->channels == channels;
}
