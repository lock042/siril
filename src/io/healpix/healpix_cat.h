#ifndef HEALPIX_CATALOGUES_H
#define HEALPIX_CATALOGUES_H

#include "io/healpix/xp_continuous.h"  /* SourceEntryXPcts + xpcts_to_xpsampled */
#include "io/siril_catalogues.h"

#ifdef __cplusplus
extern "C" {
#endif

/* All get_raw_stars_from_*_gaia_* loaders below take an optional (nullable)
 * epoch out-parameter. On success it receives the reference epoch of the
 * catalogue positions as a Julian Date, derived from the gaia_version byte
 * of the catalogue header, or 0.0 if the version has no known epoch (the
 * caller should then fall back to siril_catalog_epoch()). */

/* Photometric-catalogue kinds we can find in the user's gaia photo dir.
 * Values 2/3 mirror the cat_type byte at offset 50 of the on-disk header
 * (Siril HEALpix Catalog Format 1.0.0, https://zenodo.org/records/14697486).
 */
typedef enum {
    LOCAL_GAIA_PHOTO_NONE   =  0,  /* no chunks found / dir unreadable */
    LOCAL_GAIA_PHOTO_XPSAMP =  2,
    LOCAL_GAIA_PHOTO_XPCTS  =  3,
    LOCAL_GAIA_PHOTO_MIXED  = -1,  /* dir contains both kinds          */
    LOCAL_GAIA_PHOTO_BAD    = -2,  /* found chunks but headers bad     */
} local_gaia_photo_kind;

/* Probe the user's gaia photometric catalogue directory and report which
 * kind of catalogue it holds. Filename pattern narrows the candidates;
 * the cat_type byte in the first chunk's header confirms. */
local_gaia_photo_kind detect_local_gaia_photo_kind(const char *dir);

/* Backwards-compatible: returns non-zero iff *any* photometric chunk file
 * (xpsamp OR xpcts) is found in catalogue_paths[5]. */
int local_gaia_xpsamp_available();
/* Response time in ms if mirror serves the photometric catalogue of cat_type
 * (2 = DR3 xp_sampled, 3 = DR4 xp_continuous) with a valid header, else -1. */
int remote_gaia_xp_probe(const char *mirror, int cat_type);

/* New: distinct probes if a caller specifically wants one kind. */
int local_gaia_xpcts_available();

/* Returns non-zero iff catalogue_paths[4] holds a readable file whose header
 * really is a Siril Healpix catalogue header. */
int local_gaia_astro_available();

/* Gaia release designator (gaia_version header byte: 3 = DR3, 4 = DR4...) of
 * the catalogue in catalogue_paths[4], or -1 if it is not a readable Siril
 * Healpix catalogue. */
int local_gaia_astro_release();

int get_raw_stars_from_local_gaia_astro_catalogue(double ra,
												  double dec,
												  double radius,
												  double limitmag,
												  gboolean phot,
												  deepStarData **stars,
												  uint32_t *nb_stars,
												  double *epoch);

int get_raw_stars_from_local_gaia_xpsampled_catalogue(double ra,
													  double dec,
													  double radius,
													  double limitmag,
													  SourceEntryXPsamp **stars,
													  uint32_t *nb_stars,
													  double *epoch);

int get_raw_stars_from_remote_gaia_xpsampled_catalogue(double ra,
													  double dec,
													  double radius,
													  double limitmag,
													  SourceEntryXPsamp **stars,
													  uint32_t *nb_stars,
													  double *epoch);

/* xp_continuous variants. The local one reads chunked xpcts catalogue files
 * from catalogue_paths[5]. The remote one fetches via HTTP RANGE from the
 * online xpcts catalogue mirror (if/when published). */
int get_raw_stars_from_local_gaia_xpcontinuous_catalogue(double ra,
														 double dec,
														 double radius,
														 double limitmag,
														 SourceEntryXPcts **stars,
														 uint32_t *nb_stars,
														 double *epoch);

int get_raw_stars_from_remote_gaia_xpcontinuous_catalogue(double ra,
														  double dec,
														  double radius,
														  double limitmag,
														  SourceEntryXPcts **stars,
														  uint32_t *nb_stars,
														  double *epoch);


#ifdef __cplusplus
}
#endif

#endif
