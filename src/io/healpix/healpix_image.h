#ifndef SRC_IO_HEALPIX_HEALPIX_IMAGE_H_
#define SRC_IO_HEALPIX_HEALPIX_IMAGE_H_

#include <stddef.h>
#include <glib.h>

#ifdef __cplusplus
extern "C" {
#endif

struct ffit;
typedef struct ffit fits;

/* Reports, via siril_log_message, the level 1 (Nside=2) and level 8 (Nside=256)
 * NESTED HEALPix pixels that overlap with the footprint of the plate-solved
 * image. Level 8 pixels are grouped under their level 1 parent.
 *
 * Returns 0 on success, non-zero on failure. The fit must be plate-solved. */
int log_image_healpixels(fits *fit);

/* HEALPix overlay: the boundaries of the level 8 (Nside=256) NESTED pixels
 * overlapping the plate-solved image, projected to display coordinates
 * (origin at the top left of the image, y pointing down). */
typedef struct healpix_overlay_cell {
	int parent;		/* level 1 pixel containing this cell */
	int pix;		/* level 8 pixel number */
	int npts;		/* number of boundary points */
	const double *x;	/* boundary, closed implicitly */
	const double *y;
	double cx, cy;		/* projected pixel centre, for the labels */
	double size;		/* smaller side of the boundary's bounding box */
} healpix_overlay_cell;

/* Computes the overlay for fit, replacing any previous one. Returns 0 on
 * success; on failure the previous overlay is kept and errors are logged. */
int healpix_overlay_build(fits *fit);
/* Removes the overlay. Does not request a redraw. */
void healpix_overlay_clear(void);
gboolean healpix_overlay_is_active(void);
/* The cells may only be read between healpix_overlay_lock() and
 * healpix_overlay_unlock(). Returns the number of cells. */
void healpix_overlay_lock(void);
void healpix_overlay_unlock(void);
size_t healpix_overlay_get_cells(const healpix_overlay_cell **cells);

#ifdef __cplusplus
}
#endif

#endif /* SRC_IO_HEALPIX_HEALPIX_IMAGE_H_ */
