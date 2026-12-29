/*
 * xp_continuous.h — Gaia DR4 XP continuous spectra: catalogue struct and
 * external-calibration runtime.
 *
 * SourceEntryXPcts holds the per-source BP/RP basis coefficients (float32)
 * plus the GaiaXPy-recommended truncation hints. xpcts_to_xpsampled() is the
 * runtime that reconstructs the absolute, sampled spectrum on Siril's
 * 343-point 2 nm grid (336..1020 nm) — drop-in replacement for the
 * SourceEntryXPsamp.flux[] array consumed by SPCC.
 *
 * Gaia DR4 publishes 51 BP coefficients and 55 RP coefficients per source
 * (DR3 had 55 of each, in a different, incompatible basis), so the two
 * coefficient arrays have different lengths.
 *
 * Calibration uses the design matrices baked in gaia_xp_design.c.
 */
#ifndef SIRIL_XP_CONTINUOUS_H
#define SIRIL_XP_CONTINUOUS_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define XPCTS_BP_NBASES 51
#define XPCTS_RP_NBASES 55

/* The basis (and so the design matrix) is release specific: catalogues of
 * this type must carry this value in their header's gaia_version byte. */
#define XPCTS_GAIA_VERSION 4

#pragma pack(push, 1)
typedef struct _SourceEntryXPcts {
    int32_t  ra_scaled;                       /* hours * 1e6           */
    int32_t  dec_scaled;                      /* degrees * 1e5         */
    int16_t  dra_scaled;                      /* mas/yr                */
    int16_t  ddec_scaled;
    int16_t  mag_scaled;                      /* mag * 1000 (G band)   */
    uint8_t  bp_n_relevant;                   /* GaiaXPy truncation    */
    uint8_t  rp_n_relevant;                   /* hint, advisory only   */
    float    bp_coefficients[XPCTS_BP_NBASES]; /* 204 B                */
    float    rp_coefficients[XPCTS_RP_NBASES]; /* 220 B                */
} SourceEntryXPcts;                            /* total: 440 B         */
#pragma pack(pop)

/*
 * Reconstruct the absolute calibrated sampled spectrum for one source.
 *
 * The Gaia DR4 input coefficient correction (C5PPV-204, applied by default
 * by GaiaXPy) is added to the stored coefficients first, so catalogues store
 * the coefficients exactly as published in the Gaia archive. A band whose
 * coefficients are all zero is treated as missing and contributes no flux.
 *
 * `truncation` controls how many coefficients per band are used:
 *   0                    -> all of them (51 BP, 55 RP; recommended default)
 *   XPCTS_USE_HINT       -> honour src->bp_n_relevant / rp_n_relevant
 *   N > 0                -> force N for both bands (capped at each band's
 *                           basis count)
 *
 * Output `out` is exactly XPSAMPLED_LEN (=343) doubles in W*nm^-1*m^-2,
 * suitable as a drop-in for SourceEntryXPsamp.flux after the standard
 * fexpo decode.
 *
 * Samples outside each band's merge range are baked as 0.0 in the design
 * matrices and need no special handling.
 */
#define XPCTS_USE_HINT (-1)

void xpcts_to_xpsampled(const SourceEntryXPcts *src,
                        int truncation,
                        double *out /* [343] */);

#ifdef __cplusplus
}
#endif

#endif
