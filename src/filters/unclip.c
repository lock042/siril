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

/* Reconstruction of the clipped core of saturated stars.
 *
 * All the stars of an image share the same profile, so it can be measured on
 * the stars that are not clipped and then adjusted to what remains visible of
 * the clipped ones, their wings. Only the position, the amplitude and the
 * background have to be found for a clipped star. Letting the shape of the
 * profile free as well does not work: very different peaks fit the wings
 * equally well.
 *
 * The profile is a function of the elliptical radius, expressed in units of
 * the local FWHM: a Moffat function, which also gives the far wings, plus a
 * tabulated correction for what the Moffat function does not reproduce.
 *
 * The unclipped stars are too faint to show the far wings, which are all that
 * remains visible of a very bright star. They are measured in a second step on
 * the stars that were rebuilt with the first profile, see measure_far_wings().
 */

#include <math.h>
#include <gsl/gsl_linalg.h>

#include "core/siril.h"
#include "core/proto.h"
#include "core/processing.h"
#include "core/siril_log.h"
#include "algos/PSF.h"
#include "algos/sorting.h"
#include "filters/unclip.h"

#define MAX_PROFILE_STARS 150	// number of stars used to measure the profile
#define MAX_POOL 600		// number of stars among which they are chosen
#define MIN_PROFILE_STARS 3		// below this number the profile is not measured
#define NB_NEIGHBOURS 15	// number of stars giving the local shape
#define WIDTH_CONSTRAINT 10.	// weight of the expected width in the fit
#define REF_RADIUS 4.0		// radius of the measured profile, in FWHM
#define FIT_RADIUS 3.0		// width of the fitted wings, in FWHM
#define TABLE_STEP 0.1		// step of the correction table, in FWHM
#define TABLE_SIZE 41		// REF_RADIUS / TABLE_STEP + 1
#define MAX_CLIPPED_RADIUS 200	// in pixels
#define MAX_RATIO 100.		// highest amplitude, relative to the clipping level, without the checks below
#define MAX_MISFIT 0.4		// highest relative difference to the profile
#define MAX_COMMON_WIDTH 1.25	// a median correction of the width above this number of
				// standard deviations is applied to all the stars
#define FAR_START 2.0		// the measured far wings start here, in FWHM
#define FAR_SIZE 15		// number of radii, up to 10 * FAR_START
#define MAX_FAR_STARS 60	// number of stars used to measure the far wings
#define MIN_FAR_STARS 3
#define LARGE_RADIUS 2.5	// clipped radius of the very bright stars, in FWHM
// limits for the stars that exceed the previous ones or LARGE_RADIUS:
#define MAX_RATIO_LARGE 1.e5
#define MAX_MISFIT_LARGE 0.3	// on the median of rings
#define MAX_AREA_LARGE 1.4	// clipped area expected from the profile, relative to the real one
#define MAX_SKY_EXCESS 0.05	// background above the one of the other stars, relative to the clipping level
#define DOUBTFUL 1.5		// a star is doubtful up to this number of times these limits
#define MAX_ITER 50
#define NB_PARAMS 5		// amplitude, background, position (2), width

typedef struct {
	double lw;		// log of the FWHM (geometric mean of the axes)
	double e1, e2;		// elongation: log of the axis ratio, as a vector of twice the angle
} star_shape;

typedef struct {
	double cxx, cxy, cyy;	// squared elliptical radius = cxx.dx² + 2.cxy.dx.dy + cyy.dy²
	double fwhm;
} star_metric;

typedef struct {
	double alpha2, beta;	// Moffat function, radius in FWHM
	double corr[TABLE_SIZE];
	gboolean has_far;
	double far[FAR_SIZE];	// log of the profile at far_radius()
} star_profile;

typedef struct {
	double x, y, A, B;
	star_shape shape;
} ref_star;

typedef enum {
	STAR_FAILED,
	STAR_NOT_CLIPPED,
	STAR_DOUBTFUL,		// repaired only if it is a star in the other channels
	STAR_REPAIRED
} repair_status;

typedef struct {
	repair_status status;
	int x0, y0, w, h;	// box around the star
	unsigned char *mask;	// 0: usable, 1: next to the clipped area, 2: clipped
	double x, y, A, B;
	double width;		// log of the ratio to the expected FWHM
	double radius;		// mean radius of the clipped area, in FWHM
	star_metric metric;
} clipped_star;

typedef struct {
	const psf_star *star;
	double level;		// normalized
} candidate;

typedef struct {
	const float *buf;
	int rx, ry;
} channel;

/* star coordinates are given from the top of the image */
static inline float get_pixel(const channel *c, int x, int y) {
	return c->buf[(size_t) (c->ry - 1 - y) * c->rx + x];
}

static star_shape shape_from_star(const psf_star *s) {
	double t = 2. * s->angle * G_PI / 180.;
	double e = log(s->fwhmx / s->fwhmy);
	star_shape shape = { 0.5 * log(s->fwhmx * s->fwhmy), e * cos(t), e * sin(t) };
	return shape;
}

static star_metric metric_from_shape(const star_shape *s) {
	double e = hypot(s->e1, s->e2);
	double t = 0.5 * atan2(s->e2, s->e1);
	double fwhm = exp(s->lw);
	double a = exp(-e) / (fwhm * fwhm), b = exp(e) / (fwhm * fwhm);
	double ct = cos(t), st = sin(t);
	star_metric m = { a * ct * ct + b * st * st, (a - b) * ct * st, a * st * st + b * ct * ct, fwhm };
	return m;
}

static inline double sq_radius(const star_metric *m, double dx, double dy) {
	return m->cxx * dx * dx + 2. * m->cxy * dx * dy + m->cyy * dy * dy;
}

static inline double far_radius(int i) {
	return FAR_START * pow(10., (double) i / (FAR_SIZE - 1));
}

static double profile_value(const star_profile *p, double r2) {
	double far = 0., blend = 0.;
	if (p->has_far && r2 > FAR_START * FAR_START) {
		// linear in log-log, which continues as a power law after the last point
		double t = 0.5 * log10(r2 / (FAR_START * FAR_START)) * (FAR_SIZE - 1);
		int i = min((int) t, FAR_SIZE - 2);
		far = exp(p->far[i] + (t - i) * (p->far[i + 1] - p->far[i]));
		blend = sqrt(r2) - FAR_START;
		if (blend >= 1.)
			return far;
	}
	double v = pow(1. + r2 / p->alpha2, -p->beta);
	double r = sqrt(r2) / TABLE_STEP;
	int i = (int) r;
	if (i < TABLE_SIZE - 1)
		v += p->corr[i] + (r - i) * (p->corr[i + 1] - p->corr[i]);
	return v + blend * (far - v);
}

static void set_moffat(star_profile *p, double fwhm, double beta) {
	p->beta = beta;
	p->alpha2 = fwhm * fwhm / (4. * (pow(2., 1. / beta) - 1.));
}

/* standard deviation expected for the difference between a pixel and the model:
 * noise of the background, noise of the star and imperfection of the model */
static inline double expected_var(double signal, double scale, double noise) {
	return noise * noise + 1.e-4 * scale * scale + 2.5e-3 * signal * signal;
}

/***************** measure of the profile on unclipped stars *****************/

/* amplitude and background of a star for a given profile, returns the misfit */
static double scale_ref_star(const channel *c, ref_star *s, const star_metric *m,
		const star_profile *p, double noise) {
	int R = (int) ceil(REF_RADIUS * m->fwhm);
	int xc = (int) s->x, yc = (int) s->y;
	double misfit = 0.;
	for (int iter = 0; iter < 3; iter++) {
		double sw = 0., sm = 0., smm = 0., sd = 0., sdm = 0.;
		misfit = 0.;
		for (int y = yc - R; y <= yc + R; y++) {
			for (int x = xc - R; x <= xc + R; x++) {
				double r2 = sq_radius(m, x + 0.5 - s->x, y + 0.5 - s->y);
				if (r2 > REF_RADIUS * REF_RADIUS)
					continue;
				double v = profile_value(p, r2);
				double d = get_pixel(c, x, y);
				double res = d - s->B - s->A * v;
				double var = expected_var(s->A * v, s->A, noise);
				double chi2 = res * res / var;
				// less weight for outliers, but still enough to not ignore a whole part of the star
				double w = 1. / (var * sqrt(1. + chi2));
				misfit += sqrt(1. + chi2) - 1.;
				sw += w;
				sm += w * v;
				smm += w * v * v;
				sd += w * d;
				sdm += w * d * v;
			}
		}
		double det = sw * smm - sm * sm;
		if (det <= 0.)
			return DBL_MAX;
		double A = (sw * sdm - sm * sd) / det;
		if (!(A > 0.))
			return DBL_MAX;
		s->A = A;
		s->B = (smm * sd - sm * sdm) / det;
	}
	return misfit;
}

/* shape of the stars around a position */
static star_shape local_shape(const ref_star *refs, int nb, double x, double y) {
	double dist[MAX_PROFILE_STARS], v[3][NB_NEIGHBOURS];
	int n = min(nb, NB_NEIGHBOURS);
	for (int i = 0; i < nb; i++)
		dist[i] = hypot(refs[i].x - x, refs[i].y - y);
	for (int k = 0; k < n; k++) {
		int best = 0;
		for (int i = 1; i < nb; i++)
			if (dist[i] < dist[best])
				best = i;
		dist[best] = DBL_MAX;
		v[0][k] = refs[best].shape.lw;
		v[1][k] = refs[best].shape.e1;
		v[2][k] = refs[best].shape.e2;
	}
	star_shape s = { quickmedian_double(v[0], n), quickmedian_double(v[1], n), quickmedian_double(v[2], n) };
	return s;
}

/* Dispersion of the width of the stars around the local width, as a log */
static double width_dispersion(const ref_star *refs, int nb) {
	double dev[MAX_PROFILE_STARS];
	for (int i = 0; i < nb; i++)
		dev[i] = fabs(refs[i].shape.lw - local_shape(refs, nb, refs[i].x, refs[i].y).lw);
	return 1.4826 * quickmedian_double(dev, nb);
}

static int compare_psf_amplitudes(const void *a, const void *b) {
	double A1 = (*(const psf_star **) a)->A, A2 = (*(const psf_star **) b)->A;
	return (A1 < A2) - (A1 > A2);
}

/* Selects isolated and unclipped stars, sorted by decreasing amplitude.
 * They must not be chosen by their flux: as their peak is limited by the
 * clipping level, those with the highest flux are the widest, often blends. */
static int select_ref_stars(const channel *c, psf_star **stars, int nb_stars,
		double scale, double norm, double noise, ref_star *refs) {
	double minsat = norm;
	for (int i = 0; i < nb_stars; i++)
		if (stars[i]->sat < minsat)
			minsat = stars[i]->sat;
	int nb = 0;
	const psf_star **sorted = malloc(nb_stars * sizeof(psf_star *));
	ref_star *pool = malloc(MAX_POOL * sizeof(ref_star));
	if (!sorted || !pool) {
		PRINT_ALLOC_ERR;
		free(sorted);
		free(pool);
		return 0;
	}
	memcpy(sorted, stars, nb_stars * sizeof(psf_star *));
	qsort(sorted, nb_stars, sizeof(psf_star *), compare_psf_amplitudes);
	for (int i = 0; i < nb_stars && nb < MAX_POOL; i++) {
		const psf_star *s = sorted[i];
		if (s->sat < norm || s->A <= 0. || s->fwhmy <= 0.)
			continue;
		if (s->A * scale < 20. * noise || s->A < 10. * s->rmse)
			continue;
		double R = REF_RADIUS * s->fwhmx * 1.3 + 2.;
		if (s->xpos < R || s->ypos < R || s->xpos > c->rx - R || s->ypos > c->ry - R)
			continue;
		// the amplitude of the fit is often lower than the real peak
		float peak = 0.f;
		for (int y = (int) s->ypos - 2; y <= (int) s->ypos + 2; y++)
			for (int x = (int) s->xpos - 2; x <= (int) s->xpos + 2; x++)
				peak = max(peak, get_pixel(c, x, y));
		if (peak > 0.85 * minsat * scale)
			continue;
		gboolean isolated = TRUE;
		for (int j = 0; j < nb_stars && isolated; j++) {
			if (j == i)
				continue;
			double d = hypot(sorted[j]->xpos - s->xpos, sorted[j]->ypos - s->ypos) / s->fwhmx;
			// the wings of bright stars have an influence from further away
			double d2 = max(d - 2., 0.);
			if ((d < REF_RADIUS && sorted[j]->A > 0.05 * s->A) || sorted[j]->A * pow(1. + d2 * d2, -3.) > 0.005 * s->A)
				isolated = FALSE;
		}
		if (!isolated)
			continue;
		pool[nb].x = s->xpos;
		pool[nb].y = s->ypos;
		pool[nb].A = s->A * scale;
		pool[nb].B = s->B * scale;
		pool[nb].shape = shape_from_star(s);
		nb++;
	}
	free(sorted);

	// remove the objects that don't have the size of a star
	int kept = 0;
	if (nb >= MIN_PROFILE_STARS) {
		double w[MAX_POOL];
		for (int i = 0; i < nb; i++)
			w[i] = pool[i].shape.lw;
		double med = quickmedian_double(w, nb);
		for (int i = 0; i < nb; i++)
			w[i] = fabs(pool[i].shape.lw - med);
		double limit = max(min(3. * quickmedian_double(w, nb), 0.25), 0.05);
		for (int i = 0; i < nb && kept < MAX_PROFILE_STARS; i++)
			if (fabs(pool[i].shape.lw - med) <= limit)
				refs[kept++] = pool[i];
	}
	free(pool);
	return kept;
}

static int measure_profile(const channel *c, ref_star *refs, int nb, double noise,
		star_profile *profile, int threads) {
	star_metric metrics[MAX_PROFILE_STARS];
	size_t nb_pixels = 0;
	for (int i = 0; i < nb; i++) {
		metrics[i] = metric_from_shape(&refs[i].shape);
		size_t w = 2 * (size_t) ceil(REF_RADIUS * metrics[i].fwhm) + 1;
		int R = w / 2 + 1;
		if (refs[i].x < R || refs[i].y < R || refs[i].x > c->rx - R || refs[i].y > c->ry - R)
			metrics[i].fwhm = 0.;
		else nb_pixels += w * w;
	}

	// 1. the Moffat function that suits the stars best, 40 of them are enough
	const int skip = (nb + 39) / 40;
	double best = DBL_MAX, best_w = 1., best_b = 4.;
	const double betas[] = { 1.5, 2., 2.5, 3., 3.5, 4., 5., 6., 8., 12. };
	for (int ib = 0; ib < G_N_ELEMENTS(betas); ib++) {
		for (double w = 0.7; w < 1.25; w += 0.04) {
			star_profile p = { 0 };
			set_moffat(&p, w, betas[ib]);
			double total = 0.;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:total)
#endif
			for (int i = 0; i < nb; i += skip) {
				ref_star s = refs[i];
				if (metrics[i].fwhm > 0.)
					total += scale_ref_star(c, &s, &metrics[i], &p, noise);
			}
			if (total < best) {
				best = total;
				best_w = w;
				best_b = betas[ib];
			}
		}
	}
	if (best == DBL_MAX)
		return 1;
	memset(profile, 0, sizeof(star_profile));
	set_moffat(profile, best_w, best_b);
	siril_log_debug("unclip: profile from %d stars, Moffat FWHM ratio %.2f beta %.1f\n", nb, best_w, best_b);

	// 2. the correction: median of the differences in each range of radius
	float *diff[TABLE_SIZE] = { NULL };
	int count[TABLE_SIZE];
	int retval = 0;
	for (int k = 0; k < TABLE_SIZE; k++) {
		// a pixel is used for a range of two steps
		diff[k] = malloc(nb_pixels * sizeof(float));
		if (!diff[k]) {
			PRINT_ALLOC_ERR;
			retval = 1;
			goto END;
		}
	}
	for (int iter = 0; iter < 3; iter++) {
		memset(count, 0, sizeof count);
		for (int i = 0; i < nb; i++) {
			const star_metric *m = &metrics[i];
			ref_star *s = &refs[i];
			if (m->fwhm <= 0. || scale_ref_star(c, s, m, profile, noise) == DBL_MAX)
				continue;
			int R = (int) ceil(REF_RADIUS * m->fwhm);
			for (int y = (int) s->y - R; y <= (int) s->y + R; y++) {
				for (int x = (int) s->x - R; x <= (int) s->x + R; x++) {
					double r2 = sq_radius(m, x + 0.5 - s->x, y + 0.5 - s->y);
					if (r2 >= REF_RADIUS * REF_RADIUS)
						continue;
					float d = (get_pixel(c, x, y) - s->B) / s->A - profile_value(profile, r2);
					int k = (int) (sqrt(r2) / TABLE_STEP);
					diff[k][count[k]++] = d;
					if (k + 1 < TABLE_SIZE)
						diff[k + 1][count[k + 1]++] = d;
				}
			}
		}
		// the centre has too few pixels to be measured alone
		double change[TABLE_SIZE] = { 0. };
		for (int k = 1; k < TABLE_SIZE; k++)
			if (count[k] >= 5)
				change[k] = quickmedian_float(diff[k], count[k]);
		change[0] = (4. * change[1] - change[2]) / 3.; // null slope
		for (int k = 0; k < TABLE_SIZE; k++) {
			// reach the Moffat function progressively
			double taper = (TABLE_SIZE - 1 - k) * TABLE_STEP;
			profile->corr[k] += change[k] * min(taper, 1.);
		}
	}
	// normalize and make sure it never increases
	double top = 1. + profile->corr[0];
	double previous = DBL_MAX;
	for (int k = 0; k < TABLE_SIZE; k++) {
		double r2 = k * k * TABLE_STEP * TABLE_STEP;
		double moffat = pow(1. + r2 / profile->alpha2, -profile->beta);
		double v = min(moffat + profile->corr[k], previous);
		if (v < 0.)
			v = 0.;
		previous = v;
		profile->corr[k] = v - moffat;
	}
	siril_log_debug("unclip: value at the centre %.3f\n", top);
	if (!(top > 0.3 && top < 3.))
		retval = 1;
END:
	for (int k = 0; k < TABLE_SIZE; k++)
		free(diff[k]);
	return retval;
}

/*************************** fit of a clipped star ***************************/

static inline gboolean is_large(const clipped_star *s) {
	return s->radius > LARGE_RADIUS;
}

/* Width of the wings to fit, in FWHM. For a large star, the profile decreases
 * slowly around the clipped area, a wider range is needed to see it. */
static double fit_width(const clipped_star *s, gboolean has_far) {
	return has_far && is_large(s) ? max(FIT_RADIUS, 1.5 * s->radius) : FIT_RADIUS;
}

/* Finds the clipped pixels, connected to the centre of the star. The border of
 * this area is excluded from the fit too, because interpolation and stacking
 * mix clipped and valid pixels there. */
static int find_clipped_area(const channel *c, clipped_star *s, double xc, double yc,
		double level, double fwhm, gboolean has_far) {
	int xs = -1, ys = -1;
	for (int d = 0; d <= 2 && xs < 0; d++) {
		for (int y = (int) yc - d; y <= (int) yc + d && xs < 0; y++) {
			for (int x = (int) xc - d; x <= (int) xc + d; x++) {
				if (x >= 0 && y >= 0 && x < c->rx && y < c->ry && get_pixel(c, x, y) >= level) {
					xs = x;
					ys = y;
					break;
				}
			}
		}
	}
	if (xs < 0)
		return 1;

	// flood fill in a large box
	const int R = MAX_CLIPPED_RADIUS, W = 2 * R + 1;
	unsigned char *area = calloc((size_t) W * W, 1);
	int *stack = malloc((size_t) W * W * sizeof(int));
	int retval = 1, nb = 0, x1 = R, x2 = R, y1 = R, y2 = R;
	if (!area || !stack) {
		PRINT_ALLOC_ERR;
		goto END;
	}
	area[R * W + R] = 1;
	stack[nb++] = R * W + R;
	while (nb > 0) {
		int p = stack[--nb], px = p % W, py = p / W;
		if (px == 0 || py == 0 || px == W - 1 || py == W - 1)
			goto END; // too large
		x1 = min(x1, px);
		x2 = max(x2, px);
		y1 = min(y1, py);
		y2 = max(y2, py);
		for (int j = -1; j <= 1; j++) {
			for (int i = -1; i <= 1; i++) {
				int x = xs + px + i - R, y = ys + py + j - R, q = p + j * W + i;
				if (area[q] || x < 0 || y < 0 || x >= c->rx || y >= c->ry || get_pixel(c, x, y) < level)
					continue;
				area[q] = 1;
				stack[nb++] = q;
			}
		}
	}

	int n = 0;
	for (int i = 0; i < W * W; i++)
		n += area[i];
	s->radius = sqrt(n / G_PI) / fwhm;
	int margin = (int) ceil(fit_width(s, has_far) * fwhm) + 1;
	s->x0 = max(xs - R + x1 - margin, 0);
	s->y0 = max(ys - R + y1 - margin, 0);
	s->w = min(xs - R + x2 + margin, c->rx - 1) - s->x0 + 1;
	s->h = min(ys - R + y2 + margin, c->ry - 1) - s->y0 + 1;
	s->mask = calloc((size_t) s->w * s->h, 1);
	if (!s->mask) {
		PRINT_ALLOC_ERR;
		goto END;
	}
	double sx = 0., sy = 0.;
	for (int py = y1; py <= y2; py++) {
		for (int px = x1; px <= x2; px++) {
			if (!area[py * W + px])
				continue;
			int x = xs - R + px - s->x0, y = ys - R + py - s->y0;
			for (int j = max(y - 1, 0); j <= min(y + 1, s->h - 1); j++)
				for (int i = max(x - 1, 0); i <= min(x + 1, s->w - 1); i++)
					if (!s->mask[j * s->w + i])
						s->mask[j * s->w + i] = 1;
			s->mask[y * s->w + x] = 2;
			sx += x;
			sy += y;
		}
	}
	s->x = s->x0 + sx / n + 0.5;
	s->y = s->y0 + sy / n + 0.5;
	retval = 0;
END:
	free(area);
	free(stack);
	return retval;
}

/* Fits amplitude, background, position and width on the wings, with weights that
 * reduce the influence of neighbours and diffraction spikes.
 * fixed_width: the FWHM of shape is used as is
 * For the large stars only the amplitude and the background are fitted: the far
 * wings are a power law, for which a change of width is like a change of
 * amplitude, and their spikes and halos would move the position. */
static int fit_wings(const channel *c, clipped_star *s, const star_shape *shape, double dispersion, gboolean fixed_width,
		const star_profile *p, double level, double noise) {
	star_metric *m = &s->metric;
	const double xstart = s->x, ystart = s->y;
	double rmax = 0.;
	for (int y = 0; y < s->h; y++)
		for (int x = 0; x < s->w; x++)
			if (s->mask[y * s->w + x])
				rmax = max(rmax, sq_radius(m, s->x0 + x + 0.5 - s->x, s->y0 + y + 0.5 - s->y));
	const double limit = sqrt(rmax) + fit_width(s, p->has_far);
	const double maxshift = 0.5 * (sqrt(rmax) + 0.5) * m->fwhm;
	const double h = 0.05;	// for the derivatives, in pixels
	double A = 0., B = 0., width = 0.;	// width: log of the ratio to the expected width
	const gboolean fixed_position = is_large(s);
	gboolean converged = FALSE;

	if (fixed_position)
		fixed_width = TRUE;
	for (int iter = 0; iter < MAX_ITER && !converged; iter++) {
		double M[NB_PARAMS * NB_PARAMS] = { 0. }, V[NB_PARAMS] = { 0. };
		int n = 0;
		for (int y = 0; y < s->h; y++) {
			for (int x = 0; x < s->w; x++) {
				if (s->mask[y * s->w + x])
					continue;
				double dx = s->x0 + x + 0.5 - s->x, dy = s->y0 + y + 0.5 - s->y;
				double r2 = sq_radius(m, dx, dy);
				double d = get_pixel(c, s->x0 + x, s->y0 + y);
				if (r2 > limit * limit || d >= level)
					continue;
				double v = profile_value(p, r2);
				double g[NB_PARAMS] = { v, 1., 0., 0., 0. };
				double w;
				if (iter < 3) {
					// the amplitude is not known yet
					w = 1. / expected_var(d - s->B, level - s->B, noise);
				} else {
					double var = expected_var(A * v, level - B, noise);
					double res = d - B - A * v;
					w = 1. / (var * sqrt(1. + res * res / var));
					if (!fixed_position) {
						g[2] = A * (profile_value(p, sq_radius(m, dx - h, dy)) - profile_value(p, sq_radius(m, dx + h, dy))) / (2. * h);
						g[3] = A * (profile_value(p, sq_radius(m, dx, dy - h)) - profile_value(p, sq_radius(m, dx, dy + h))) / (2. * h);
					}
					if (!fixed_width)
						g[4] = A * (profile_value(p, r2 * (1. - 2. * h)) - profile_value(p, r2 * (1. + 2. * h))) / (2. * h);
				}
				for (int i = 0; i < NB_PARAMS; i++) {
					for (int j = 0; j < NB_PARAMS; j++)
						M[NB_PARAMS * i + j] += w * g[i] * g[j];
					V[i] += w * g[i] * d;
				}
				n++;
			}
		}
		if (n < 20)
			return 1;
		if (iter >= 3 && !fixed_width) {
			// the width is constrained by what is known from the other stars
			double w = WIDTH_CONSTRAINT / (dispersion * dispersion);
			M[NB_PARAMS * NB_PARAMS - 1] += w;
			V[NB_PARAMS - 1] -= w * width;
		}
		for (int i = 0; i < NB_PARAMS; i++)
			if (M[(NB_PARAMS + 1) * i] <= 0.)
				M[(NB_PARAMS + 1) * i] = 1.;	// not fitted
		// scale the system before solving it
		double q[NB_PARAMS];
		for (int i = 0; i < NB_PARAMS; i++)
			q[i] = 1. / sqrt(M[(NB_PARAMS + 1) * i]);
		for (int i = 0; i < NB_PARAMS; i++) {
			V[i] *= q[i];
			for (int j = 0; j < NB_PARAMS; j++)
				M[NB_PARAMS * i + j] *= q[i] * q[j];
			M[(NB_PARAMS + 1) * i] += 1.e-9;
		}
		gsl_matrix_view mv = gsl_matrix_view_array(M, NB_PARAMS, NB_PARAMS);
		gsl_vector_view vv = gsl_vector_view_array(V, NB_PARAMS);
		if (gsl_linalg_HH_svx(&mv.matrix, &vv.vector))
			return 1;
		double newA = V[0] * q[0], newB = V[1] * q[1];
		if (!isfinite(newA) || !isfinite(newB) || newA <= 0.)
			return 1;
		if (iter >= 3) {
			double dx = V[2] * q[2], dy = V[3] * q[3];
			double step = hypot(dx, dy), maxstep = 0.2 * m->fwhm;
			if (step > maxstep) {
				dx *= maxstep / step;
				dy *= maxstep / step;
			}
			s->x += dx;
			s->y += dy;
			if (hypot(s->x - xstart, s->y - ystart) > maxshift)
				return 1;
			double dw = max(min(V[4] * q[4], 0.05), -0.05);
			if (fabs(width + dw) > 4. * dispersion) {
				// keep it at the limit, only the other parameters are fitted from now on
				dw = copysign(4. * dispersion, dw) - width;
				fixed_width = TRUE;
			}
			width += dw;
			star_shape new_shape = *shape;
			new_shape.lw += width;
			*m = metric_from_shape(&new_shape);
			converged = step < 0.005 && fabs(dw) < 0.001 && fabs(newA - A) < 0.002 * A;
		}
		A = newA;
		B = newB;
	}
	siril_log_debug("unclip: width %.3f converged %d A %.2f shift %.2f\n", width, converged, A, hypot(s->x - xstart, s->y - ystart));
	s->A = A;
	s->B = B;
	s->width = width;
	return !converged;
}

/* Slope of the image versus the model for the pixels of the clipped area where
 * the model is above a value: 1 if they agree, 0 if the image is flat */
static double image_vs_model(const channel *c, const clipped_star *s, const star_profile *p, double minimum, int *nb) {
	double sm = 0., sd = 0., smm = 0., smd = 0.;
	int n = 0;
	for (int y = 0; y < s->h; y++) {
		for (int x = 0; x < s->w; x++) {
			if (s->mask[y * s->w + x] != 2)
				continue;
			double v = s->A * profile_value(p, sq_radius(&s->metric, s->x0 + x + 0.5 - s->x, s->y0 + y + 0.5 - s->y));
			if (v < minimum)
				continue;
			double d = get_pixel(c, s->x0 + x, s->y0 + y) - s->B;
			sm += v;
			sd += d;
			smm += v * v;
			smd += v * d;
			n++;
		}
	}
	*nb = n;
	double var = n > 0 ? smm - sm * sm / n : 0.;
	return var > 0. ? (smd - sm * sd / n) / var : 0.;
}

/* Relative difference between the wings and the profile for the large stars: the
 * median of rings is not sensitive to the diffraction spikes. */
static double rings_misfit(const channel *c, const clipped_star *s, const star_profile *p, double level) {
	enum { NB_RINGS = 8 };	// the model is divided by sqrt(2) in each
	const size_t size = (size_t) s->w * s->h;
	float *v = malloc(size * sizeof(float));
	if (!v) {
		PRINT_ALLOC_ERR;
		return DBL_MAX;
	}
	double total = 0.;
	int nb_rings = 0;
	for (int k = 0; k < NB_RINGS; k++) {
		const double high = 0.7 * (level - s->B) * pow(2., -0.5 * k), low = high * G_SQRT2 * 0.5;
		size_t n = 0;
		for (int y = 0; y < s->h; y++) {
			for (int x = 0; x < s->w; x++) {
				double m = s->A * profile_value(p, sq_radius(&s->metric, s->x0 + x + 0.5 - s->x, s->y0 + y + 0.5 - s->y));
				// clipped pixels are kept: without them the median would be too low
				if (m <= high && m > low)
					v[n++] = (get_pixel(c, s->x0 + x, s->y0 + y) - s->B) / m;
			}
		}
		if (n < 20)
			continue;
		double ratio = quickmedian_float(v, n);
		siril_log_debug("unclip: ring %.3f: %.2f (%zu)\n", high, ratio, n);
		total += fabs(ratio - 1.);
		nb_rings++;
	}
	free(v);
	return nb_rings >= NB_RINGS / 2 ? total / nb_rings : DBL_MAX;
}

/* Checks that the star is really clipped and that the result is plausible.
 * sky: background around the unclipped stars */
static repair_status check_fit(const channel *c, const clipped_star *s, const star_profile *p, double level, double sky) {
	double misfit = 0., total = 0., top = 0., model_top = 0.;
	int n = 0, inside = 0, expected = 0;
	for (int y = 0; y < s->h; y++) {
		for (int x = 0; x < s->w; x++) {
			int mask = s->mask[y * s->w + x];
			double r2 = sq_radius(&s->metric, s->x0 + x + 0.5 - s->x, s->y0 + y + 0.5 - s->y);
			double v = s->A * profile_value(p, r2);
			double d = get_pixel(c, s->x0 + x, s->y0 + y) - s->B;
			if (v + s->B > level)
				expected++;
			if (mask == 2) {
				top = max(top, d);
				model_top = max(model_top, v);
				n++;
				if (v + s->B > level)
					inside++;
			} else if (mask == 0 && v > 0.1 * (level - s->B)) {
				// next to the clipped area, the wings have to follow the profile
				misfit += fabs(d - v);
				total += v;
			}
		}
	}
	// the image has to be flat where the model is not. If only the very top is
	// clipped, it is not visible on the whole area
	int nb;
	double slope = image_vs_model(c, s, p, 0.95 * top, &nb);
	if (nb < 4)
		slope = image_vs_model(c, s, p, 0., &nb);
	siril_log_debug("unclip: expected area %.2f\n", (double) expected / n);
	siril_log_debug("unclip: %.1f %.1f A %.3f B %.3f level %.3f clipped pixels %d (%d%%) slope %.2f misfit %.3f top %.3f\n",
			s->x, s->y, s->A, s->B, level, n, 100 * inside / n, slope, total > 0. ? misfit / total : -1., model_top);
	if (slope > 0.6 || model_top < 1.05 * top)
		return STAR_NOT_CLIPPED;
	if (is_large(s) || s->A > MAX_RATIO * (level - s->B) || total <= 0. || misfit > MAX_MISFIT * total) {
		// Either the peak is far above what is visible, or there are spikes, a
		// halo or neighbours. For a star, both the wings and the size of the
		// clipped area agree with the profile. The core of a galaxy looks like
		// the wings of a star too bright for its clipped area.
		if (s->A > MAX_RATIO_LARGE * (level - s->B))
			return STAR_FAILED;
		// Without a measure of the far wings, the light around the core of a
		// galaxy can be mistaken for a high background
		if (!p->has_far && s->B - sky > MAX_SKY_EXCESS * (level - sky))
			return STAR_FAILED;
		double excess = rings_misfit(c, s, p, level) / MAX_MISFIT_LARGE;
		if (!is_large(s) && total > 0.)
			excess = min(excess, misfit / total / MAX_MISFIT);
		excess = max(excess, (double) expected / n / MAX_AREA_LARGE);
		if (excess > 1.)
			return excess < DOUBTFUL ? STAR_DOUBTFUL : STAR_FAILED;
	}
	return inside * 2 < n ? STAR_FAILED : STAR_REPAIRED;
}

static void replace_clipped_area(float *buf, int rx, int ry, const clipped_star *s, const star_profile *p) {
	for (int y = 0; y < s->h; y++) {
		for (int x = 0; x < s->w; x++) {
			if (!s->mask[y * s->w + x])
				continue;
			double r2 = sq_radius(&s->metric, s->x0 + x + 0.5 - s->x, s->y0 + y + 0.5 - s->y);
			float v = (float) (s->B + s->A * profile_value(p, r2));
			float *pixel = buf + (size_t) (ry - 1 - s->y0 - y) * rx + s->x0 + x;
			if (v > *pixel)
				*pixel = v;
		}
	}
}

static int compare_floats(const void *a, const void *b) {
	float f1 = *(const float *) a, f2 = *(const float *) b;
	return (f1 > f2) - (f1 < f2);
}

/* Lists the stars that are or could be clipped and the level above which their
 * pixels should not be trusted. The star finder sets a lower level for the
 * stars with a flat top, but it misses those with an uneven top, caused by the
 * interpolation or by the stacking of images saturating at different levels.
 * The other stars that are as bright are added, check_fit() decides for them. */
static int list_candidates(const channel *c, psf_star **stars, int nb_stars, double norm, candidate *list) {
	const double scale = 1. / norm;
	double minsat = norm;
	int nb = 0;
	for (int i = 0; i < nb_stars; i++)
		if (stars[i]->sat < minsat)
			minsat = stars[i]->sat;
	if (minsat >= norm)
		return 0;
	for (int i = 0; i < nb_stars; i++) {
		const psf_star *s = stars[i];
		int xc = (int) s->xpos, yc = (int) s->ypos;
		if (s->sat < norm) {
			list[nb++] = (candidate) { s, s->sat * scale };
		} else if (xc >= 1 && yc >= 1 && xc < c->rx - 1 && yc < c->ry - 1) {
			float v[9];
			for (int k = 0; k < 9; k++)
				v[k] = get_pixel(c, xc - 1 + k % 3, yc - 1 + k / 3);
			qsort(v, 9, sizeof(float), compare_floats);
			if (v[5] > 0.9 * minsat * scale)	// 4 pixels at least
				list[nb++] = (candidate) { s, s->B * scale + 0.75 * (v[5] - s->B * scale) };
		}
	}
	return nb;
}

typedef struct {
	channel c;
	double scale, noise, sky;	// noise and sky are normalized
	candidate *todo;
	clipped_star *clipped;		// results for todo
	int nb;				// size of todo and clipped
	ref_star refs[MAX_PROFILE_STARS];
	int nb_refs;
	gboolean measured;		// FALSE if a standard profile is used
	star_profile profile;
	double dispersion;		// of the width of the stars, as a log
} channel_data;

/* Finds the clipped stars of a channel and measures its profile */
static int prepare_channel(channel_data *data, psf_star **stars, int nb_stars, double norm, int threads) {
	if (nb_stars <= 0)
		return 0;
	data->todo = malloc(nb_stars * sizeof(candidate));
	if (!data->todo) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	data->nb = list_candidates(&data->c, stars, nb_stars, norm, data->todo);
	if (data->nb == 0)
		return 0;
	data->clipped = calloc(data->nb, sizeof(clipped_star));
	if (!data->clipped) {
		PRINT_ALLOC_ERR;
		data->nb = 0;
		return 1;
	}

	data->nb_refs = select_ref_stars(&data->c, stars, nb_stars, data->scale, norm, data->noise, data->refs);
	data->measured = data->nb_refs >= MIN_PROFILE_STARS
		&& !measure_profile(&data->c, data->refs, data->nb_refs, data->noise, &data->profile, threads);
	if (data->measured) {
		double B[MAX_PROFILE_STARS];
		for (int i = 0; i < data->nb_refs; i++)
			B[i] = data->refs[i].B;
		data->sky = quickmedian_double(B, data->nb_refs);
		data->dispersion = max(width_dispersion(data->refs, data->nb_refs), 0.005);
	} else {
		siril_log_warning(_("Not enough unclipped stars to measure the star profile, using a standard one: the result will be less accurate\n"));
		memset(&data->profile, 0, sizeof(star_profile));
		set_moffat(&data->profile, 1., 4.);
		data->dispersion = 0.1;
		data->sky = 0.;	// not known, only the stars that are not too bright can be repaired
	}
	siril_log_debug("unclip: dispersion of the width %.3f\n", data->dispersion);
	return 0;
}

typedef struct {
	double width;	// NAN if the star doesn't have to be fitted again
	double x, y;	// only used for the large stars
} shared_params;

/* Fits the clipped stars of a channel, without changing the image.
 * excess: difference between the width of these stars and of the ones used to
 * measure the profile, as a log. If shared is not NULL, it gives the width of
 * each star instead. */
static void fit_channel(channel_data *data, double excess, const shared_params *shared, int threads) {
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic)
#endif
	for (int i = 0; i < data->nb; i++) {
		if ((shared && isnan(shared[i].width)) || !processing_should_continue())
			continue;
		const candidate *cand = &data->todo[i];
		clipped_star *s = &data->clipped[i];
		free(s->mask);
		memset(s, 0, sizeof(clipped_star));
		s->x = cand->star->xpos;
		s->y = cand->star->ypos;
		s->B = cand->star->B * data->scale;
		star_shape shape = data->measured ? local_shape(data->refs, data->nb_refs, s->x, s->y) : shape_from_star(cand->star);
		double width = shared ? shared[i].width : excess;
		shape.lw += width;
		s->metric = metric_from_shape(&shape);
		if (!find_clipped_area(&data->c, s, s->x, s->y, cand->level, s->metric.fwhm, data->profile.has_far)) {
			if (shared && is_large(s)) {
				s->x = shared[i].x;
				s->y = shared[i].y;
			}
			if (!fit_wings(&data->c, s, &shape, data->dispersion, shared != NULL, &data->profile, cand->level, data->noise))
				s->status = check_fit(&data->c, s, &data->profile, cand->level, data->sky);
		}
		s->width += width;
		if (s->status != STAR_REPAIRED)
			siril_log_debug("unclip: star at %.1f %.1f not repaired (%d)\n", cand->star->xpos, cand->star->ypos, s->status);
	}
}

/* If the image is not perfectly linear, bright stars are wider than the ones
 * used to measure the profile. It is visible when most of the clipped stars
 * need the same correction of the width. Returns this correction or 0. */
static double common_width(const channel_data *data, int nb_channels) {
	double med[3], ratio[3];
	int n = 0;
	for (int k = 0; k < nb_channels; k++) {
		double *widths = malloc((data[k].nb + 1) * sizeof(double));
		int nb = 0;
		if (!widths) {
			PRINT_ALLOC_ERR;
			return 0.;
		}
		for (int i = 0; i < data[k].nb; i++)
			if (data[k].clipped[i].status == STAR_REPAIRED)
				widths[nb++] = data[k].clipped[i].width;
		if (data[k].measured && nb >= 5) {
			med[n] = quickmedian_double(widths, nb);
			ratio[n] = med[n] / data[k].dispersion;
			siril_log_debug("unclip: channel %d, %d stars, correction of the width %.3f\n", k, nb, med[n]);
			n++;
		}
		free(widths);
	}
	if (n == 0 || fabs(quickmedian_double(ratio, n)) < MAX_COMMON_WIDTH)
		return 0.;
	double width = quickmedian_double(med, n);
	return fabs(width) < 0.5 ? width : 0.;
}

static int compare_clipped(const void *a, const void *b) {
	double A1 = (*(const clipped_star **) a)->A, A2 = (*(const clipped_star **) b)->A;
	return (A1 < A2) - (A1 > A2);
}

/* Radius in FWHM from which the pixels are away from the clipped area */
static inline double min_ring_radius(const clipped_star *s) {
	return 1.3 * s->radius + 0.7;
}

/* Median of the pixels at the radii of the far wings, NAN if not available */
static int measure_rings(const channel *c, const clipped_star *s, double *rings) {
	const double step = pow(10., 1. / (FAR_SIZE - 1)), limit = far_radius(FAR_SIZE - 1) * sqrt(step);
	const int R = (int) ceil(limit * s->metric.fwhm * 1.2);
	const int xc = (int) s->x, yc = (int) s->y, W = 2 * R + 1;
	float *v = malloc((size_t) W * W * sizeof(float));
	unsigned char *ring = malloc((size_t) W * W);
	float *sorted = malloc((size_t) W * W * sizeof(float));
	int count[FAR_SIZE] = { 0 }, start[FAR_SIZE] = { 0 }, retval = 1;
	if (!v || !ring || !sorted) {
		PRINT_ALLOC_ERR;
		goto END;
	}
	size_t i = 0;
	for (int y = yc - R; y <= yc + R; y++) {
		for (int x = xc - R; x <= xc + R; x++, i++) {
			ring[i] = FAR_SIZE;
			if (x < 0 || y < 0 || x >= c->rx || y >= c->ry)
				continue;
			double r2 = sq_radius(&s->metric, x + 0.5 - s->x, y + 0.5 - s->y);
			if (r2 * step < FAR_START * FAR_START)
				continue;
			int k = (int) floor(0.5 * log10(r2 / (FAR_START * FAR_START)) * (FAR_SIZE - 1) + 0.5);
			if (k >= FAR_SIZE)
				continue;
			ring[i] = k;
			v[i] = get_pixel(c, x, y);
			count[k]++;
		}
	}
	for (int k = 1; k < FAR_SIZE; k++)
		start[k] = start[k - 1] + count[k - 1];
	int pos[FAR_SIZE];
	memcpy(pos, start, sizeof pos);
	for (i = 0; i < (size_t) W * W; i++)
		if (ring[i] < FAR_SIZE)
			sorted[pos[ring[i]]++] = v[i];
	for (int k = 0; k < FAR_SIZE; k++) {
		double r = far_radius(k), full = G_PI * r * r * (step - 1. / step) / sqrt(s->metric.cxx * s->metric.cyy - s->metric.cxy * s->metric.cxy);
		// away from the clipped area, and mostly inside the image
		rings[k] = r > min_ring_radius(s) && count[k] > 0.6 * full ? quickmedian_float(sorted + start[k], count[k]) : NAN;
	}
	retval = 0;
END:
	free(v);
	free(ring);
	free(sorted);
	return retval;
}

/* Measures the profile further away, on the brightest of the rebuilt stars */
static int measure_far_wings(channel_data *data, int threads) {
	const clipped_star **list = malloc((data->nb + 1) * sizeof(clipped_star *));
	double rings[MAX_FAR_STARS][FAR_SIZE], B[MAX_FAR_STARS], far[FAR_SIZE];
	int n = 0;
	if (!list) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	for (int i = 0; i < data->nb; i++)
		if (data->clipped[i].status == STAR_REPAIRED && !is_large(&data->clipped[i]))
			list[n++] = &data->clipped[i];
	qsort(list, n, sizeof(clipped_star *), compare_clipped);
	if (n > MAX_FAR_STARS) {
		// half of them are the brightest, half are the brightest of those that
		// are not clipped at the first radii
		int nb = MAX_FAR_STARS / 2;
		for (int i = nb; i < n && nb < MAX_FAR_STARS; i++)
			if (min_ring_radius(list[i]) < FAR_START)
				list[nb++] = list[i];
		n = nb;
	}
	int failed = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:failed)
#endif
	for (int i = 0; i < n; i++)
		failed += measure_rings(&data->c, list[i], rings[i]);
	if (failed) {
		free(list);
		return 1;
	}
	// remove the stars without a background
	int kept = 0;
	for (int i = 0; i < n; i++) {
		if (isnan(rings[i][FAR_SIZE - 1]))
			continue;
		if (kept != i) {
			memcpy(rings[kept], rings[i], sizeof rings[i]);
			list[kept] = list[i];
		}
		B[kept] = rings[kept][FAR_SIZE - 1];
		kept++;
	}
	n = kept;
	if (n < MIN_FAR_STARS) {
		free(list);
		return 0;
	}

	// the background can't be told from the last point of the profile: it is
	// extrapolated from the previous ones
	const int first = FAR_SIZE / 2, last = FAR_SIZE - 4;
	double end = 0.;
	for (int iter = 0; iter < 5; iter++) {
		for (int k = 0; k < FAR_SIZE; k++) {
			double v[MAX_FAR_STARS];
			int nb = 0;
			for (int i = 0; i < n; i++)
				if (!isnan(rings[i][k]))
					v[nb++] = (rings[i][k] - B[i]) / list[i]->A + end;
			far[k] = nb >= MIN_FAR_STARS ? quickmedian_double(v, nb) : NAN;
		}
		if (!(far[first] > 0.) || !(far[last] > 0.) || far[first] <= far[last])
			break;
		double slope = log(far[last] / far[first]) / (last - first);
		// between r^-2 and r^-4
		const double unit = log(10.) / (FAR_SIZE - 1);
		slope = max(min(slope, -2. * unit), -4. * unit);
		end = far[last] * exp(slope * (FAR_SIZE - 1 - last));
	}
	free(list);
	double previous = DBL_MAX;
	for (int k = 0; k < FAR_SIZE; k++) {
		if (!(far[k] > 0.)) {
			siril_log_debug("unclip: the far wings can't be measured (radius %.1f)\n", far_radius(k));
			return 0;
		}
		siril_log_debug("unclip: far wings %.2f: %.3e (%.3e)\n", far_radius(k), far[k], profile_value(&data->profile, far_radius(k) * far_radius(k)));
		previous = min(previous, far[k]);
		data->profile.far[k] = log(previous);
	}
	data->profile.has_far = TRUE;
	return 0;
}

static clipped_star *find_same_star(const channel_data *data, const clipped_star *star) {
	for (int i = 0; i < data->nb; i++) {
		clipped_star *s = &data->clipped[i];
		// the position of the large stars is not as accurate
		double limit = is_large(s) && is_large(star) ? 0.3 * star->radius * star->metric.fwhm : 0.;
		if (hypot(s->x - star->x, s->y - star->y) < max(limit, 3.))
			return s;
	}
	return NULL;
}

/* The width of a star relative to the others is the same in all the channels.
 * Small differences would have a visible effect on the colour of the core, so
 * the average is used for all, and for the position of the large stars too. */
static int share_params(channel_data *data, int nb_channels, int threads) {
	shared_params *shared[3] = { NULL };
	int retval = 0;
	for (int k = 0; k < nb_channels; k++) {
		shared[k] = malloc((data[k].nb + 1) * sizeof(shared_params));
		if (!shared[k]) {
			PRINT_ALLOC_ERR;
			retval = 1;
			goto END;
		}
		for (int i = 0; i < data[k].nb; i++) {
			const clipped_star *star = &data[k].clipped[i];
			double sw = 0., sum = 0., sx = 0., sy = 0.;
			int n = 0;
			shared[k][i].width = NAN;
			if (star->status != STAR_REPAIRED && star->status != STAR_DOUBTFUL)
				continue;
			for (int l = 0; l < nb_channels; l++) {
				const clipped_star *s = l == k ? star : find_same_star(&data[l], star);
				if (s && s->status == STAR_REPAIRED) {
					double w = 1. / (data[l].dispersion * data[l].dispersion);
					sum += w * s->width;
					sw += w;
					sx += s->x;
					sy += s->y;
					n++;
				}
			}
			if (n > 1)
				shared[k][i] = (shared_params) { sum / sw, sx / n, sy / n };
		}
	}
	for (int k = 0; k < nb_channels; k++)
		fit_channel(&data[k], 0., shared[k], threads);
END:
	for (int k = 0; k < nb_channels; k++)
		free(shared[k]);
	return retval;
}

/* A doubtful star is accepted if most channels show that it is a star */
static void resolve_doubtful_stars(channel_data *data, int nb_channels) {
	for (int k = 0; k < nb_channels; k++) {
		for (int i = 0; i < data[k].nb; i++) {
			clipped_star *same[3] = { &data[k].clipped[i] };
			int nb = 1, good = 0, doubtful = 0;
			if (same[0]->status != STAR_DOUBTFUL)
				continue;
			for (int l = 0; l < nb_channels; l++)
				if (l != k && (same[nb] = find_same_star(&data[l], same[0])))
					nb++;
			for (int l = 0; l < nb; l++) {
				good += same[l]->status == STAR_REPAIRED;
				doubtful += same[l]->status == STAR_DOUBTFUL;
			}
			for (int l = 0; l < nb; l++)
				if (same[l]->status == STAR_DOUBTFUL)
					same[l]->status = good > doubtful ? STAR_REPAIRED : STAR_FAILED;
		}
	}
}

/* A star repaired in some channels only would get a wrong colour */
static void discard_incomplete_stars(channel_data *data, int nb_channels) {
	gboolean changed = TRUE;
	while (changed) {
		changed = FALSE;
		for (int k = 0; k < nb_channels; k++) {
			for (int i = 0; i < data[k].nb; i++) {
				if (data[k].clipped[i].status != STAR_FAILED)
					continue;
				for (int l = 0; l < nb_channels; l++) {
					clipped_star *s = l == k ? NULL : find_same_star(&data[l], &data[k].clipped[i]);
					if (s && s->status == STAR_REPAIRED) {
						s->status = STAR_FAILED;
						changed = TRUE;
					}
				}
			}
		}
	}
}

/* Rebuilds the clipped core of the stars of an image.
 * buf: pixels of each channel, normalized: 1 is the white level of the image
 * stars, nb_stars: detected stars of each channel, in the units of the image
 * norm: white level in the units of the image
 * noise: standard deviation of the background of each channel, normalized
 * repaired, failed: number of stars for each channel
 * returns 0 on success, the image is not changed otherwise */
int unclip_stars(float *buf[3], int nb_channels, int rx, int ry, psf_star **stars[3],
		const int nb_stars[3], double norm, const double noise[3], int threads,
		int repaired[3], int failed[3]) {
	int retval = 0;
	channel_data *data = calloc(nb_channels, sizeof(channel_data));
	if (!data) {
		PRINT_ALLOC_ERR;
		return 1;
	}
	for (int k = 0; k < nb_channels && !retval; k++) {
		data[k].c = (channel) { buf[k], rx, ry };
		data[k].scale = 1. / norm;
		data[k].noise = noise[k];
		repaired[k] = failed[k] = 0;
		if (stars[k])
			retval = prepare_channel(&data[k], stars[k], nb_stars[k], norm, threads);
		if (!retval)
			fit_channel(&data[k], 0., NULL, threads);
	}
	double excess = 0.;
	if (!retval) {
		// only once, otherwise the width would drift
		excess = common_width(data, nb_channels);
		if (excess != 0.)
			for (int k = 0; k < nb_channels; k++)
				fit_channel(&data[k], excess, NULL, threads);
	}
	if (!retval) {
		for (int k = 0; k < nb_channels && !retval; k++)
			if (data[k].measured)
				retval = measure_far_wings(&data[k], threads);
		for (int k = 0; k < nb_channels && !retval; k++)
			if (data[k].profile.has_far)
				fit_channel(&data[k], excess, NULL, threads);
	}
	if (!retval && nb_channels > 1)
		retval = share_params(data, nb_channels, threads);
	if (!retval)
		resolve_doubtful_stars(data, nb_channels);
	if (!retval && nb_channels > 1)
		discard_incomplete_stars(data, nb_channels);
	if (!processing_should_continue())
		retval = 1;

	for (int k = 0; k < nb_channels; k++) {
		for (int i = 0; i < data[k].nb; i++) {
			clipped_star *s = &data[k].clipped[i];
			if (s->status == STAR_REPAIRED && !retval) {
				replace_clipped_area(buf[k], rx, ry, s, &data[k].profile);
				repaired[k]++;
			}
			else if (s->status == STAR_FAILED)
				failed[k]++;
			free(s->mask);
		}
		free(data[k].clipped);
		free(data[k].todo);
	}
	free(data);
	return retval;
}
