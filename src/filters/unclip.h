#ifndef SRC_FILTERS_UNCLIP_H_
#define SRC_FILTERS_UNCLIP_H_

#include "core/siril.h"

int unclip_stars(float *buf[3], int nb_channels, int rx, int ry, psf_star **stars[3],
		const int nb_stars[3], double norm, const double noise[3], int threads,
		int repaired[3], int failed[3]);

#endif /* SRC_FILTERS_UNCLIP_H_ */
