#include <fitsio.h>
#include <opencv2/core/core.hpp>
#include <opencv2/imgproc/imgproc.hpp>

#include "core/siril.h"
#include "core/siril_log.h"
#include "io/image_format_fits.h"
#include "io/sequence.h"
#include "opencv/kombat/kombat.h"
#include "opencv/opencv.h"
#include "registration/registration.h"

using namespace cv;
/****************************************************************************************\
*                                       KOMBAT                     *
 \****************************************************************************************/

/* TODO: A local, KOMBAT specific version of image_to_Mat()
     (formerly from opencv.cpp). Versions might be merged? */
 /* The pixels are not copied. Of a colour image, the green channel is used. */
 int image_to_Mat(fits *image, Mat& in)
 {
	 if (image->naxes[2] != 1 && image->naxes[2] != 3) {
		return -1;
	}
	const int layer = image->naxes[2] == 3 ? GLAYER : RLAYER;
	if (image->type == DATA_USHORT)
		in = Mat(image->ry, image->rx, CV_16UC1, image->pdata[layer]);
	else if (image->type == DATA_FLOAT)
		in = Mat(image->ry, image->rx, CV_32FC1, image->fpdata[layer]);
	else return -1;
	return 0;
}

/* 8-bit images are read as 16-bit integers too */
static bool fits_in_8_bits(const Mat& in)
{
	double max;
	if (in.depth() != CV_16U)
		return false;
	minMaxLoc(in, NULL, &max);
	return max <= UCHAR_MAX;
}

void image_crop_params(reg_kombat *templ_in_ref, int sel_w, int sel_h, int full_w, int full_h, Rect& roi, float percent_moved)
{
	/* we accept pixels to be moved of 25% of the image size;
	    smaller values give a great speed boost, but may prevent alignment if
		captures are noisy */
	float PC = percent_moved;

	roi.x = (int) (templ_in_ref->dx - full_w*PC/2);
	if (roi.x < 0) roi.x = 0;
	if (roi.x >= full_w) roi.x = full_w - 1;

	roi.width = sel_w + (int) (full_w*PC);
	if (roi.width+roi.x>=full_w) roi.width = full_w - roi.x - 1;
	/* matchTemplate() aborts if the image is smaller than the template */
	if (roi.width < sel_w) {
		roi.width = sel_w;
		roi.x = min(roi.x, full_w - sel_w);
	}

	roi.y = (int) (templ_in_ref->dy - full_h*PC/2);
	if (roi.y < 0) roi.y = 0;
	if (roi.y >= full_h) roi.y = full_h - 1;

	roi.height = sel_h + (int) (full_h*PC);
	if (roi.height+roi.y>=full_h) roi.height = full_h - roi.y - 1;
	if (roi.height < sel_h) {
		roi.height = sel_h;
		roi.y = min(roi.y, full_h - sel_h);
	}
}

typedef struct {
	Mat ref_mat;
	Mat ref_mat_t;	// 8 bits, exact if ref_8bit
	Mat ref_mat_f;	// 32 bits
	bool ref_8bit;
	Mat result;
	Rect crop_rect;
	int ready;
} kombat_cache;

int kombat_find_template(int idx, struct registration_args *args, fits *templ, fits *image,  reg_kombat *reg_param, reg_kombat *ref_align, void **vcache)
{
	kombat_cache *cache;
	Mat im;
	int ret = 0;

	Mat im_t;
	Mat ref_mat_t;

	if (!vcache) {
		cache = new kombat_cache();
		cache->ready = 0;
	} else {
		if (!*vcache) {
			(*vcache) = (void*) new kombat_cache();
			cache = (kombat_cache*) *vcache;
			cache->ready = 0;
		} else
			cache = (kombat_cache*) *vcache;
	}

	if (!cache->ready) {
		ret = image_to_Mat(templ, cache->ref_mat);
		cache->ref_mat.convertTo(cache->ref_mat_t, CV_8U);
		cache->ready = 1;
	}

	if (ret) {
		if (!vcache) delete(cache);
		return ret;
	}

	if ((int) image->rx < cache->ref_mat_t.cols || (int) image->ry < cache->ref_mat_t.rows) {
		if (!vcache) delete(cache);
		return 1;
	}
	/* if we have spoted template in reference frame, we will crop current image
		around template's spot to analyse less data and speed up process. The
		images can have different sizes. */
	if (ref_align)
		image_crop_params(ref_align, cache->ref_mat_t.cols,
				cache->ref_mat_t.rows, image->rx, image->ry,
				cache->crop_rect, args->percent_moved);

	ret = image_to_Mat(image, im);

	if (ret) {
		if (!vcache) delete(cache);
		return ret;
	}

	/* if we can crop, we do it. Only a small part of image will thus have to be analysed */
	if (ref_align)
		im = im(cache->crop_rect);

	/* matchTemplate() takes 8-bit integers or floats: other images would lose
	   most of their levels in 8 bits */
	if (cache->ref_mat_f.empty()) {
		cache->ref_mat.convertTo(cache->ref_mat_f, CV_32F);
		patchNaNs(cache->ref_mat_f);
		cache->ref_8bit = fits_in_8_bits(cache->ref_mat);
	}
	if (cache->ref_8bit && fits_in_8_bits(im)) {
		im.convertTo(im_t, CV_8U);
		matchTemplate( im_t,  cache->ref_mat_t, cache->result, TM_CCORR_NORMED );
	} else {
		im.convertTo(im_t, CV_32F);
		patchNaNs(im_t);
		matchTemplate( im_t,  cache->ref_mat_f, cache->result, TM_CCORR_NORMED );
	}

    /* few variables to analyse result just computed */
    double ignored1;
    double score;
    Point ignored2;
    Point matchLoc;

    /* score would be the matching score [0 .. 1.0] of pattern in img
         matchLoc.x and matchLoc.y store coordinates of pattern within img. */
    minMaxLoc( cache->result, &ignored1, &score, &ignored2, &matchLoc, Mat() );

	reg_param->dx = matchLoc.x;
	reg_param->dy = matchLoc.y;

	if (ref_align) {
		reg_param->dx += cache->crop_rect.x;
		reg_param->dy += cache->crop_rect.y;
	}

	ret = (score<0.70);

	if (!vcache) delete(cache);
	return(ret);
}

void kombat_done(void **vcache)
{
	if (vcache) {
			kombat_cache *cache = (kombat_cache*)  (*vcache);
			delete(cache);
			(*vcache) = NULL;
	}
}
