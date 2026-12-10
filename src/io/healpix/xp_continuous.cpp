/*
 * xp_continuous.cpp — runtime for Gaia DR4 XP-continuous external calibration.
 *
 * Per band: apply the DR4 input coefficient correction, then a pure GEMV:
 *     flux_band[i] = sum_k c[k] * D[k*N + i]
 * The design matrices D bake in everything else (B-spline evaluation,
 * dispersion spline, response normalisation), so the runtime has no
 * dependency beyond the static rodata blob in gaia_xp_design.c.
 *
 * BP and RP have different basis counts in DR4 (51 and 55).
 */
#include <algorithm>

#include "io/healpix/gaia_xp_design.h"
#include "io/healpix/xp_continuous.h"

static_assert(GAIA_XP_NSAMPLES == 343, "GAIA_XP_NSAMPLES must match XPSAMPLED_LEN");
static_assert(GAIA_XP_BP_NBASES == XPCTS_BP_NBASES, "BP basis count mismatch");
static_assert(GAIA_XP_RP_NBASES == XPCTS_RP_NBASES, "RP basis count mismatch");
static_assert(sizeof(SourceEntryXPcts) == 440,
              "SourceEntryXPcts on-disk size must match catalog format spec");

namespace {

/* Archive sources lacking one photometer end up with an all-zero coefficient
 * array in the catalogue. Such a band must stay at zero flux rather than pick
 * up the input-correction vector. */
template<int NB>
bool band_present(const float (&c)[NB]) {
    for (int k = 0; k < NB; ++k)
        if (c[k] != 0.0f)
            return true;
    return false;
}

/* Index of the correction bin for first coefficient x, mirroring GaiaXPy's
 * input_correction._get_correction_index: x is clipped to the table's outer
 * limits and bins are inclusive at both ends (contiguous bins share their
 * boundary value; the lower bin wins, as GaiaXPy would reject the tie). */
int correction_bin(double x, const double *mag_min, const double *mag_max, int nbins) {
    if (!(x > mag_min[0]))      /* also catches NaN */
        return 0;
    for (int b = 0; b < nbins; ++b)
        if (x <= mag_max[b])
            return b;
    return nbins - 1;
}

/* Corrected (double precision) coefficients for one band. */
template<int NB>
void corrected_coefficients(const float (&c)[NB], const double *mag_min, const double *mag_max,
                            const double *corr, int nbins, double (&out)[NB]) {
    const int b = correction_bin((double)c[0], mag_min, mag_max, nbins);
    const double *v = corr + (size_t)b * NB;
    for (int k = 0; k < NB; ++k)
        out[k] = (double)c[k] + v[k];
}

} // namespace

extern "C" void xpcts_to_xpsampled(const SourceEntryXPcts *src,
                                   int truncation,
                                   double *out)
{
    int bp_n;
    int rp_n;
    if (truncation == XPCTS_USE_HINT) {
        bp_n = src->bp_n_relevant ? src->bp_n_relevant : XPCTS_BP_NBASES;
        rp_n = src->rp_n_relevant ? src->rp_n_relevant : XPCTS_RP_NBASES;
    } else if (truncation <= 0) {
        bp_n = XPCTS_BP_NBASES;
        rp_n = XPCTS_RP_NBASES;
    } else {
        bp_n = truncation;
        rp_n = truncation;
    }
    bp_n = std::min(bp_n, (int)XPCTS_BP_NBASES);
    rp_n = std::min(rp_n, (int)XPCTS_RP_NBASES);

    /* The correction is applied to the full coefficient vector before
     * truncation, as GaiaXPy does. */
    double bp[XPCTS_BP_NBASES] = { 0.0 };
    double rp[XPCTS_RP_NBASES] = { 0.0 };
    if (band_present(src->bp_coefficients))
        corrected_coefficients(src->bp_coefficients, gaia_xp_bp_corr_mag_min, gaia_xp_bp_corr_mag_max,
                               gaia_xp_bp_corr, GAIA_XP_BP_CORR_NBINS, bp);
    else
        bp_n = 0;
    if (band_present(src->rp_coefficients))
        corrected_coefficients(src->rp_coefficients, gaia_xp_rp_corr_mag_min, gaia_xp_rp_corr_mag_max,
                               gaia_xp_rp_corr, GAIA_XP_RP_CORR_NBINS, rp);
    else
        rp_n = 0;

    constexpr int N = GAIA_XP_NSAMPLES;
    for (int i = 0; i < N; ++i) {
        double bp_flux = 0.0;
        double rp_flux = 0.0;
        for (int k = 0; k < bp_n; ++k)
            bp_flux += bp[k] * gaia_xp_bp_design[k * N + i];
        for (int k = 0; k < rp_n; ++k)
            rp_flux += rp[k] * gaia_xp_rp_design[k * N + i];
        out[i] = bp_flux * gaia_xp_bp_merge[i] + rp_flux * gaia_xp_rp_merge[i];
    }
}
