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

/*
 * Unit tests for the shared img_t image type and the harmonization ops
 * (branch harmonize_img_t). Built as a Criterion C++ test.
 */

#include <cstdint>
#include <cstdlib>
#include <random>
#include <vector>

#include <criterion/criterion.h>

#include "algos/img_t/image.hpp"
#include "algos/img_t/image_dft.hpp"
#include "algos/img_t/image_expr.hpp"
#include "algos/img_t/image_extension.hpp"
#include "algos/img_t/image_fft.hpp"
#include "algos/img_t/image_noise.hpp"
#include "algos/img_t/image_ops.hpp"
#include "algos/img_t/img_fits.hpp"
#include "filters/nlbayes/LibMatrix.h"

// The Siril core globals are not linked into the unit-test binary (see the
// other tests in this directory), so provide local definitions. img_t reads
// com.max_thread for OpenMP work-splitting and references sequence_is_running.
cominfo com;
int sequence_is_running = 0;
fits *gfit = nullptr;  // referenced by fits helpers (fit_replace_buffer -> invalidate_stats_from_fit)

// img_t uses com.max_thread for its OpenMP work splitting. In a unit-test
// process the global is zero-initialised and Siril is never started, so pin it
// to a sane value before any img_t op runs.
static void setup_threads(void) {
	com.max_thread = 1;
}

TestSuite(harmonize_img_t, .init = setup_threads);

Test(harmonize_img_t, construct_and_planar_index) {
	img_t<float> a(3, 2, 1); // w=3, h=2, 1 channel
	a.set_value(0.f);
	a(0, 0) = 1.f;
	a(2, 1) = 5.f;
	// planar single-channel index: data[x + w*y]
	cr_assert_float_eq(a.data[0], 1.f, 1e-6, "(0,0) maps to data[0]");
	cr_assert_float_eq(a.data[5], 5.f, 1e-6, "(2,1) maps to data[2 + 3*1] = data[5]");
	cr_assert_eq(a.w, 3);
	cr_assert_eq(a.h, 2);
	cr_assert_eq(a.d, 1);
}

Test(harmonize_img_t, planar_multichannel_layout) {
	img_t<float> a(2, 2, 3);
	a.set_value(0.f);
	// channel 1, pixel (1,0) -> data[x + w*(y + h*dd)] = data[1 + 2*(0 + 2*1)] = data[5]
	a(1, 0, 1) = 7.f;
	cr_assert_float_eq(a.data[5], 7.f, 1e-6, "planar channel offset");
}

Test(harmonize_img_t, sum_reduction) {
	img_t<float> a(4, 4, 1);
	a.set_value(2.f);
	cr_assert_float_eq(a.sum(), 32.f, 1e-4, "sum of 16 cells of 2.0");
}

/* ---- imgops: symmetric reflection ---- */

Test(imgops, symmetric_coordinate_half_sample) {
	// in range: identity
	cr_assert_eq(imgops::symmetric_coordinate(0, 5), 0);
	cr_assert_eq(imgops::symmetric_coordinate(4, 5), 4);
	// left of edge: -1 -> 0, -2 -> 1 (edge not duplicated)
	cr_assert_eq(imgops::symmetric_coordinate(-1, 5), 0);
	cr_assert_eq(imgops::symmetric_coordinate(-2, 5), 1);
	// right of edge: size -> size-1, size+1 -> size-2
	cr_assert_eq(imgops::symmetric_coordinate(5, 5), 4);
	cr_assert_eq(imgops::symmetric_coordinate(6, 5), 3);
}

Test(imgops, reflect_whole_sample_matches_deconv_inline) {
	// whole-sample reflection used by process_in_slices: -1 -> 1, size -> size-2
	cr_assert_eq(imgops::reflect_whole_sample(0, 5), 0);
	cr_assert_eq(imgops::reflect_whole_sample(4, 5), 4);
	cr_assert_eq(imgops::reflect_whole_sample(-1, 5), 1);
	cr_assert_eq(imgops::reflect_whole_sample(-2, 5), 2);
	cr_assert_eq(imgops::reflect_whole_sample(5, 5), 3); // 2*5 - 5 - 2
	cr_assert_eq(imgops::reflect_whole_sample(6, 5), 2); // 2*5 - 6 - 2
}

/* ---- imgops: monochrome ---- */

Test(imgops, is_monochrome) {
	img_t<float> mono(3, 3, 1);
	mono.set_value(0.5f);
	cr_assert(imgops::is_monochrome(mono), "single channel is monochrome");

	img_t<float> grey3(2, 2, 3);
	grey3.set_value(0.3f); // all channels equal everywhere
	cr_assert(imgops::is_monochrome(grey3), "equal channels => monochrome");

	img_t<float> colour(2, 2, 3);
	colour.set_value(0.3f);
	colour(1, 1, 2) = 0.9f; // one channel differs at one pixel
	cr_assert_not(imgops::is_monochrome(colour), "differing channel => not monochrome");
}

Test(imgops, make_monochrome_averages_channels) {
	img_t<float> c(1, 1, 3);
	c(0, 0, 0) = 0.0f;
	c(0, 0, 1) = 0.6f;
	c(0, 0, 2) = 0.9f;
	img_t<float> m = imgops::make_monochrome(c);
	cr_assert_eq(m.d, 1);
	cr_assert_float_eq(m(0, 0), 0.5f, 1e-6, "mean of 0,0.6,0.9 = 0.5");
}

/* ---- imgops: symmetric padding ---- */

Test(imgops, pad_symmetric_reflects_and_roundtrips) {
	img_t<float> in(3, 2, 1);
	// fill with distinct values: value = x + 10*y
	for (int y = 0; y < 2; ++y)
		for (int x = 0; x < 3; ++x)
			in(x, y) = (float)(x + 10 * y);

	const int b = 2;
	img_t<float> p = imgops::pad_symmetric(in, b);
	cr_assert_eq(p.w, 3 + 2 * b);
	cr_assert_eq(p.h, 2 + 2 * b);
	// interior is the original
	for (int y = 0; y < 2; ++y)
		for (int x = 0; x < 3; ++x)
			cr_assert_float_eq(p(x + b, y + b), in(x, y), 1e-6, "interior preserved");
	// left border reflects column 0,1 -> at padded x=b-1 we expect in col 0
	cr_assert_float_eq(p(b - 1, b), in(0, 0), 1e-6, "x=-1 reflects to col 0");
	cr_assert_float_eq(p(b - 2, b), in(1, 0), 1e-6, "x=-2 reflects to col 1");

	// unpad recovers the original exactly
	img_t<float> u = imgops::unpad(p, b);
	cr_assert_eq(u.w, 3);
	cr_assert_eq(u.h, 2);
	for (int y = 0; y < 2; ++y)
		for (int x = 0; x < 3; ++x)
			cr_assert_float_eq(u(x, y), in(x, y), 1e-6, "pad->unpad identity");
}

/* ---- imgops: tiling ---- */

Test(imgops, compute_tiling_cases) {
	imgops::tiling_t t1 = imgops::compute_tiling(8, 8, 4); // square, 4 tiles
	cr_assert_eq(t1.ny, 2);
	cr_assert_eq(t1.nx, 2);

	imgops::tiling_t t2 = imgops::compute_tiling(8, 8, 1);
	cr_assert_eq(t2.ny, 1);
	cr_assert_eq(t2.nx, 1);
}

Test(imgops, split_merge_roundtrip_uniform_weight) {
	img_t<float> in(6, 4, 1);
	for (int y = 0; y < 4; ++y)
		for (int x = 0; x < 6; ++x)
			in(x, y) = (float)(x + 10 * y);

	const int pad = 1;
	imgops::tiling_t tiling = imgops::compute_tiling(in.h, in.w, 4);
	std::vector<img_t<float>> tiles = imgops::split_tiles(in, pad, pad, tiling);

	// build {value, weight=1} pairs from the split tiles
	std::vector<std::pair<img_t<float>, img_t<float>>> merge_in;
	for (img_t<float>& t : tiles) {
		img_t<float> w(t.w, t.h, 1);
		w.set_value(1.f);
		merge_in.emplace_back(t, std::move(w)); // copy-construct value from tile
	}

	img_t<float> out = imgops::merge_tiles(merge_in, in.w, in.h, pad, pad, tiling);
	cr_assert_eq(out.w, 6);
	cr_assert_eq(out.h, 4);
	for (int y = 0; y < 4; ++y)
		for (int x = 0; x < 6; ++x)
			cr_assert_float_eq(out(x, y), in(x, y), 1e-5,
			                   "split->merge reconstructs original");
}

Test(imgops, merge_tiles_weighted_average) {
	// single tile covering the whole image: result = value / weight
	std::vector<std::pair<img_t<float>, img_t<float>>> merge_in;
	img_t<float> val(2, 2, 1);
	val.set_value(10.f);
	img_t<float> wgt(2, 2, 1);
	wgt.set_value(2.f);
	merge_in.emplace_back(std::move(val), std::move(wgt));

	imgops::tiling_t tiling{1, 1};
	img_t<float> out = imgops::merge_tiles(merge_in, 2, 2, 0, 0, tiling);
	for (int y = 0; y < 2; ++y)
		for (int x = 0; x < 2; ++x)
			cr_assert_float_eq(out(x, y), 5.f, 1e-6, "10/2 = 5");
}

/* ---- img_expr_t: axis reduce / broadcast ---- */

Test(img_expr, reduce_axis_d_matches_reduce_d) {
	img_t<float> a(2, 2, 3);
	for (int c = 0; c < 3; ++c)
		for (int y = 0; y < 2; ++y)
			for (int x = 0; x < 2; ++x)
				a(x, y, c) = (float)(c + 1); // channel values 1,2,3

	img_t<float> r;
	r.resize(2, 2, 1);
	r.map(reduce_axis(a, AXIS_D,
	                  std::function<float(float, float)>([](float u, float v){ return u + v; }), 0.f));
	for (int y = 0; y < 2; ++y)
		for (int x = 0; x < 2; ++x)
			cr_assert_float_eq(r(x, y), 6.f, 1e-6, "1+2+3 = 6 along channels");
}

Test(img_expr, reduce_axis_x_row_sums) {
	img_t<float> a(3, 2, 1);
	// row 0: 1,2,3 ; row 1: 10,20,30
	a(0,0)=1; a(1,0)=2; a(2,0)=3;
	a(0,1)=10; a(1,1)=20; a(2,1)=30;
	img_t<float> r;
	r.resize(1, 2, 1);
	r.map(reduce_axis(a, AXIS_X,
	                  std::function<float(float, float)>([](float u, float v){ return u + v; }), 0.f));
	cr_assert_eq(r.w, 1);
	cr_assert_eq(r.h, 2);
	cr_assert_float_eq(r(0, 0), 6.f, 1e-6, "row 0 sum");
	cr_assert_float_eq(r(0, 1), 60.f, 1e-6, "row 1 sum");
}

Test(img_expr, mean_axis_x) {
	img_t<float> a(4, 1, 1);
	a(0,0)=2; a(1,0)=4; a(2,0)=6; a(3,0)=8;
	img_t<float> m = imgops::mean_axis(a, AXIS_X);
	cr_assert_eq(m.w, 1);
	cr_assert_float_eq(m(0, 0), 5.f, 1e-6, "(2+4+6+8)/4 = 5");
}

Test(img_expr, broadcast_axis_repeats) {
	img_t<float> col(1, 2, 1);
	col(0, 0) = 7.f;
	col(0, 1) = 9.f;
	img_t<float> b;
	b.resize(3, 2, 1);
	b.map(broadcast_axis(col, AXIS_X, 3));
	for (int x = 0; x < 3; ++x) {
		cr_assert_float_eq(b(x, 0), 7.f, 1e-6, "row 0 broadcast");
		cr_assert_float_eq(b(x, 1), 9.f, 1e-6, "row 1 broadcast");
	}
}

Test(img_expr, center_data_via_reduce_broadcast) {
	// NL-Bayes style: group(nSimP=3 along x, pixels=2 along y); subtract the
	// per-pixel mean across patches (mean along x) broadcast back over x.
	img_t<float> group(3, 2, 1);
	group(0,0)=1; group(1,0)=2; group(2,0)=3;   // row 0 mean = 2
	group(0,1)=10; group(1,1)=30; group(2,1)=50; // row 1 mean = 30
	img_t<float> baricenter = imgops::mean_axis(group, AXIS_X);
	img_t<float> centered;
	centered.resize(3, 2, 1);
	centered.map(group - broadcast_axis(baricenter, AXIS_X, group.w));
	// each row of centered should now sum to ~0
	cr_assert_float_eq(centered(0,0) + centered(1,0) + centered(2,0), 0.f, 1e-5, "row0 centered");
	cr_assert_float_eq(centered(0,1) + centered(1,1) + centered(2,1), 0.f, 1e-5, "row1 centered");
	cr_assert_float_eq(centered(1,0), 0.f, 1e-6, "2 - 2 = 0");
	cr_assert_float_eq(centered(2,1), 20.f, 1e-5, "50 - 30 = 20");
}

/* ---- imgops: OPP colour transform ---- */

Test(imgops, color_transform_roundtrip) {
	img_t<float> im(2, 2, 3);
	for (int c = 0; c < 3; ++c)
		for (int i = 0; i < 4; ++i)
			im.data[i + c * 4] = 0.1f * (i + 1) + 0.2f * c; // distinct RGB per pixel
	img_t<float> orig = im;
	imgops::color_transform(im, true);   // RGB -> YUV
	imgops::color_transform(im, false);  // YUV -> RGB
	for (size_t i = 0; i < im.data.size(); ++i)
		cr_assert_float_eq(im.data[i], orig.data[i], 1e-5, "forward+inverse identity, idx %zu", i);
}

Test(imgops, color_transform_known_value) {
	img_t<float> im(1, 1, 3);
	im.data[0] = 0.6f; // R
	im.data[1] = 0.3f; // G
	im.data[2] = 0.9f; // B
	imgops::color_transform(im, true);
	const float a = 1.f / std::sqrt(3.f), b = 1.f / std::sqrt(2.f);
	cr_assert_float_eq(im.data[0], a * (0.6f + 0.3f + 0.9f), 1e-5, "Y = (R+G+B)/sqrt3");
	cr_assert_float_eq(im.data[1], b * (0.6f - 0.9f), 1e-5, "U = (R-B)/sqrt2");
	// V = (R - 2G + B)/sqrt6
	cr_assert_float_eq(im.data[2], (0.6f - 2.f*0.3f + 0.9f) / std::sqrt(6.f), 1e-5, "V = (R-2G+B)/sqrt6");
}

Test(imgops, color_transform_mono_noop) {
	img_t<float> im(2, 2, 1);
	im.set_value(0.5f);
	imgops::color_transform(im, true);
	for (int i = 0; i < 4; ++i)
		cr_assert_float_eq(im.data[i], 0.5f, 1e-6, "mono unchanged");
}

/* ---- imgops: general to_fits type conversion ---- */

Test(imgops, to_fits_float_into_ushort_fit_switches_to_float) {
	fits f = {};
	f.rx = f.naxes[0] = 2; f.ry = f.naxes[1] = 2; f.naxes[2] = 1; f.naxis = 2;
	f.type = DATA_USHORT; f.bitpix = USHORT_IMG; f.orig_bitpix = USHORT_IMG;
	f.data = (WORD*) malloc(4 * sizeof(WORD)); f.pdata[0] = f.data;

	img_t<float> im(2, 2, 1);
	im(0, 0) = 0.1f; im(1, 0) = 0.2f; im(0, 1) = 0.3f; im(1, 1) = 0.4f;
	imgops::to_fits(im, &f);

	cr_assert_eq(f.type, DATA_FLOAT, "type switched USHORT -> FLOAT");
	cr_assert_not_null(f.fdata, "fdata allocated");
	cr_assert_null(f.data, "old data buffer nulled");
	cr_assert_eq(f.bitpix, FLOAT_IMG);
	cr_assert_float_eq(f.fdata[0], 0.1f, 1e-6, "(0,0)");
	cr_assert_float_eq(f.fdata[3], 0.4f, 1e-6, "(1,1) at planar index 3");
	free(f.fdata);
}

Test(imgops, to_fits_double_narrows_to_float) {
	fits f = {};
	f.rx = f.naxes[0] = 2; f.ry = f.naxes[1] = 1; f.naxes[2] = 1; f.naxis = 2;
	f.type = DATA_FLOAT; f.bitpix = FLOAT_IMG; f.orig_bitpix = FLOAT_IMG;
	f.fdata = (float*) malloc(2 * sizeof(float)); f.fpdata[0] = f.fdata;

	img_t<double> im(2, 1, 1);
	im.data[0] = 0.123456789; im.data[1] = 0.9;
	imgops::to_fits(im, &f);

	cr_assert_eq(f.type, DATA_FLOAT);
	cr_assert_float_eq(f.fdata[0], (float)0.123456789, 1e-7, "narrowed to float");
	free(f.fdata);
}

Test(imgops, to_fits_uint8_casts_to_ushort_and_records_origin) {
	fits f = {};
	f.rx = f.naxes[0] = 2; f.ry = f.naxes[1] = 1; f.naxes[2] = 1; f.naxis = 2;
	f.type = DATA_FLOAT; f.bitpix = FLOAT_IMG; f.orig_bitpix = FLOAT_IMG;
	f.fdata = (float*) malloc(2 * sizeof(float)); f.fpdata[0] = f.fdata;

	img_t<uint8_t> im(2, 1, 1);
	im.data[0] = 200; im.data[1] = 50;
	imgops::to_fits(im, &f);

	cr_assert_eq(f.type, DATA_USHORT, "uint8 stored in uint16 container");
	cr_assert_not_null(f.data);
	cr_assert_null(f.fdata, "old fdata nulled");
	cr_assert_eq(f.bitpix, USHORT_IMG, "bitpix 20");
	cr_assert_eq(f.orig_bitpix, BYTE_IMG, "orig_bitpix records 8-bit origin");
	cr_assert_eq((int)f.data[0], 200, "value cast, not scaled");
	cr_assert_eq((int)f.data[1], 50);
	free(f.data);
}

Test(imgops, to_fits_channel_count_change) {
	fits f = {};
	f.rx = f.naxes[0] = 2; f.ry = f.naxes[1] = 2; f.naxes[2] = 1; f.naxis = 2;
	f.type = DATA_FLOAT; f.bitpix = FLOAT_IMG; f.orig_bitpix = FLOAT_IMG;
	f.fdata = (float*) malloc(4 * sizeof(float)); f.fpdata[0] = f.fdata;

	img_t<float> im(2, 2, 3);
	im.set_value(0.5f);
	imgops::to_fits(im, &f);

	cr_assert_eq(f.naxes[2], 3, "channel count updated");
	cr_assert_eq(f.naxis, 3, "naxis updated for RGB");
	cr_assert_not_null(f.fpdata[1], "G channel pointer set");
	cr_assert_not_null(f.fpdata[2], "B channel pointer set");
	cr_assert_float_eq(f.fpdata[2][0], 0.5f, 1e-6, "B channel data written");
	free(f.fdata);
}

/* ---- LibMatrix: span/template/OMP (Phase 2.5) ---- */

Test(libmatrix, transpose_involution) {
	std::vector<float> m = {1,2,3, 4,5,6, 7,8,9}; // 3x3 row-major
	transposeMatrix(m.data(), 3u);
	// row-major transpose: m[i*3+j] <-> m[j*3+i]
	std::vector<float> expect = {1,4,7, 2,5,8, 3,6,9};
	for (int i = 0; i < 9; ++i)
		cr_assert_float_eq(m[i], expect[i], 1e-6, "transpose element %d", i);
	transposeMatrix(m.data(), 3u);
	std::vector<float> orig = {1,2,3, 4,5,6, 7,8,9};
	for (int i = 0; i < 9; ++i)
		cr_assert_float_eq(m[i], orig[i], 1e-6, "double transpose = identity");
}

Test(libmatrix, covariance_matrix) {
	// N=2 pixels, nb=2 patches, layout i_patches[i*nb + k]
	// pixel0 across patches = {1,2}; pixel1 = {3,4}
	std::vector<float> patches = {1,2, 3,4};
	std::vector<float> cov(4, 0.f);
	covarianceMatrix(patches.data(), cov.data(), 2u, 2u);
	cr_assert_float_eq(cov[0], 2.5f, 1e-5, "(1^2+2^2)/2");
	cr_assert_float_eq(cov[3], 12.5f, 1e-5, "(3^2+4^2)/2");
	cr_assert_float_eq(cov[1], 5.5f, 1e-5, "(1*3+2*4)/2");
	cr_assert_float_eq(cov[2], 5.5f, 1e-5, "symmetric");
}

Test(libmatrix, product_matrix) {
	// C = A * B, row-major 2x2 each. A=[[1,2],[3,4]], B=[[5,6],[7,8]]
	std::vector<float> A = {1,2, 3,4};
	std::vector<float> B = {5,6, 7,8};
	std::vector<float> C(4, 0.f);
	productMatrix(C.data(), A.data(), B.data(), 2u, 2u, 2u);
	cr_assert_float_eq(C[0], 19.f, 1e-5, "1*5+2*7");
	cr_assert_float_eq(C[1], 22.f, 1e-5, "1*6+2*8");
	cr_assert_float_eq(C[2], 43.f, 1e-5, "3*5+4*7");
	cr_assert_float_eq(C[3], 50.f, 1e-5, "3*6+4*8");
}

Test(libmatrix, inverse_roundtrip) {
	// A symmetric positive definite; A * inv(A) ~ I
	std::vector<float> A = {2,1, 1,2};
	std::vector<float> inv = A; // inverseMatrix is in-place
	int rc = inverseMatrix(inv.data(), 2u);
	cr_assert_eq(rc, EXIT_SUCCESS, "PD inverse succeeds");
	cr_assert_float_eq(inv[0], 2.f/3.f, 1e-5, "inv[0,0]");
	cr_assert_float_eq(inv[1], -1.f/3.f, 1e-5, "inv[0,1]");
	std::vector<float> I(4, 0.f);
	productMatrix(I.data(), A.data(), inv.data(), 2u, 2u, 2u);
	cr_assert_float_eq(I[0], 1.f, 1e-5, "I[0,0]");
	cr_assert_float_eq(I[1], 0.f, 1e-5, "I[0,1]");
	cr_assert_float_eq(I[2], 0.f, 1e-5, "I[1,0]");
	cr_assert_float_eq(I[3], 1.f, 1e-5, "I[1,1]");
}

Test(libmatrix, inverse_not_pd_fails) {
	// non positive-definite -> EXIT_FAILURE
	std::vector<float> A = {1,2, 2,1}; // eigenvalues 3,-1
	cr_assert_eq(inverseMatrix(A.data(), 2u), EXIT_FAILURE, "non-PD rejected");
}

/* ---- imgops: patch DFT ---- */

Test(imgops, dft_patch_dc_component) {
	imgops::dft_patch p(8, 8, 1);
	p.space().set_value(3.f); // constant -> DC = sum, all other bins ~0
	p.to_freq();
	// DC term = sum of all samples = 3 * 64
	cr_assert_float_eq(p.freq(0, 0).real(), 3.f * 64.f, 1e-2, "DC = sum");
	cr_assert_float_eq(p.freq(0, 0).imag(), 0.f, 1e-3, "DC imag ~ 0");
	cr_assert_eq(p.fw(), 5); // 8/2 + 1
}

Test(imgops, dft_patch_roundtrip) {
	imgops::dft_patch p(16, 12, 2);
	// fill with a deterministic pattern
	for (int c = 0; c < 2; ++c)
		for (int y = 0; y < 12; ++y)
			for (int x = 0; x < 16; ++x)
				p.space(x, y, c) = std::sin(0.3f * x + 0.2f * y + c) + 0.5f * c;

	img_t<float> original = p.space(); // copy

	p.to_freq();
	p.to_space();

	for (int c = 0; c < 2; ++c)
		for (int y = 0; y < 12; ++y)
			for (int x = 0; x < 16; ++x)
				cr_assert_float_eq(p.space(x, y, c), original(x, y, c), 1e-4,
				                   "forward+inverse is identity");
}

// General purpose methods and tools, which other filters can use. Not all of them are used at the moment.

static const int thread_counts[] = { 1, 4 };

// A colour image of random values without symmetry
static img_t<float> random_image(int w, int h, int d, unsigned seed, float low = -1.f) {
	img_t<float> u(w, h, d);
	std::mt19937 generator(seed);
	std::uniform_real_distribution<float> uniform(low, 1.f);
	for (float& v : u)
		v = uniform(generator);
	return u;
}

static double dot(const img_t<float>& a, const img_t<float>& b) {
	double sum = 0.0;
	for (int i = 0; i < a.size; i++)
		sum += (double) a[i] * b[i];
	return sum;
}

static void assert_close(const img_t<float>& a, const img_t<float>& b, float tolerance, const char *what) {
	cr_assert(a.w == b.w && a.h == b.h && a.d == b.d && a.size == b.size, "%s: wrong size", what);
	for (int i = 0; i < a.size; i++)
		cr_assert(std::fabs(a[i] - b[i]) <= tolerance, "%s: %g instead of %g at %d", what, a[i], b[i], i);
}

Test(img_t_tools, assignment) {
	const img_t<float> a = random_image(5, 4, 3, 1);
	img_t<float> b, c(2, 2);
	b = c = a; // returns a reference
	assert_close(b, a, 0.f, "copy");
	assert_close(c, a, 0.f, "copy");
	b(0, 0) = 5.f;
	cr_assert(c(0, 0) == a(0, 0), "copies share their data");
	const img_t<float> moved(std::move(c));
	assert_close(moved, a, 0.f, "move");
	cr_assert(c.size == 0 && c.w == 0 && c.data.empty());
}

Test(img_t_tools, extrema) {
	img_t<float> u(3, 1);
	u[0] = 2.f; u[1] = 5.f; u[2] = 3.f;
	cr_assert(u.min() == 2.f && u.max() == 5.f, "positive: from %g to %g", u.min(), u.max());
	u.map(u * -1.f);
	cr_assert(u.min() == -5.f && u.max() == -2.f, "negative: from %g to %g", u.min(), u.max());
	for (int i = 0; i < 3; i++) {
		img_t<float> v(u);
		v[i] = NAN;
		cr_assert(v.min() == (i == 1 ? -3.f : -5.f) && v.max() == (i == 0 ? -3.f : -2.f), "NaN at %d: from %g to %g", i, v.min(), v.max());
	}
	cr_assert(img_t<float>().min() == 0.f && img_t<float>().max() == 0.f);
}

Test(img_t_tools, gradients_and_divergence) {
	const int w = 13, h = 9, d = 3;
	for (int threads : thread_counts) {
		com.max_thread = threads;
		const img_t<float> u = random_image(w, h, d, 1), px = random_image(w, h, d, 2), py = random_image(w, h, d, 3);
		img_t<float> gx(w, h, d), gy(w, h, d), div(w, h, d);
		gx.gradientx(u);
		gy.gradienty(u);
		cr_assert_float_eq(gx(4, 5, 2), u(5, 5, 2) - u(4, 5, 2), 1e-6);
		cr_assert_float_eq(gy(4, 5, 2), u(4, 6, 2) - u(4, 5, 2), 1e-6);
		// the divergence is minus the adjoint of the gradient
		div.divergence(px, py);
		const double expected = dot(gx, px) + dot(gy, py);
		cr_assert_float_eq(-dot(u, div), expected, 1e-4, "%d threads: not adjoint", threads);

		// the same with vectors, and with periodic borders
		img_t<vec2<float>> g(w, h, d), p(w, h, d);
		for (int i = 0; i < p.size; i++) {
			p[i][0] = px[i];
			p[i][1] = py[i];
		}
		for (bool circular : { false, true }) {
			img_t<float> vdiv(w, h, d);
			if (circular) {
				g.circular_gradients(u);
				vdiv.circular_divergence(p);
				cr_assert_float_eq(g(w - 1, 5, 1)[0], u(0, 5, 1) - u(w - 1, 5, 1), 1e-6);
			} else {
				g.gradients(u);
				vdiv.divergence(p);
				assert_close(vdiv, div, 1e-5f, "divergence of vectors");
			}
			double sum = 0.0;
			for (int i = 0; i < g.size; i++)
				sum += (double) g[i][0] * p[i][0] + (double) g[i][1] * p[i][1];
			cr_assert_float_eq(-dot(u, vdiv), sum, 1e-4, "circular %d, %d threads: not adjoint", circular, threads);
		}
	}
}

Test(img_t_tools, second_derivatives) {
	for (int threads : thread_counts) {
		com.max_thread = threads;
		img_t<float> u(11, 8, 2), xx(11, 8, 2), yy(11, 8, 2), xy(11, 8, 2);
		for (int l = 0; l < 2; l++)
			for (int y = 0; y < 8; y++)
				for (int x = 0; x < 11; x++)
					u(x, y, l) = (l + 1) * (x * x + 3.f * y * y + 5.f * x * y);
		xx.gradientxx(u);
		yy.gradientyy(u);
		xy.gradientxy(u);
		for (int l = 0; l < 2; l++)
			for (int y = 0; y < 8; y++)
				for (int x = 0; x < 11; x++) {
					cr_assert_float_eq(xx(x, y, l), x > 0 && x < 10 ? 2.f * (l + 1) : 0.f, 1e-3);
					cr_assert_float_eq(yy(x, y, l), y > 0 && y < 7 ? 6.f * (l + 1) : 0.f, 1e-3);
					cr_assert_float_eq(xy(x, y, l), x < 10 && y < 7 ? 5.f * (l + 1) : 0.f, 1e-3);
				}
	}
}

Test(img_t_tools, small_convolution) {
	for (int threads : thread_counts) {
		com.max_thread = threads;
		for (int w : { 2, 17 }) { // also narrower than the kernel
			const int h = 11;
			const img_t<float> u = random_image(w, h, 3, 1), K = random_image(5, 5, 1, 2);
			img_t<float> expected(w, h, 3), result(u);
			for (int l = 0; l < 3; l++)
				for (int y = 0; y < h; y++)
					for (int x = 0; x < w; x++)
						for (int j = -2; j <= 2; j++)
							for (int i = -2; i <= 2; i++)
								if (u.inside(x + i, y + j))
									expected(x, y, l) += K(i + 2, j + 2) * u(x + i, y + j, l);
			result.conv2(result, K); // in place
			assert_close(result, expected, 1e-5f, "correlation");
		}
	}
}

Test(img_t_tools, shifts_and_values) {
	for (int threads : thread_counts) {
		com.max_thread = threads;
		for (int w : { 6, 7 }) {
			for (int h : { 4, 5 }) {
				const img_t<float> u = random_image(w, h, 3, 1);
				img_t<float> v(u);
				v.fftshift();
				cr_assert(v(w / 2, h / 2, 2) == u(0, 0, 2), "the origin must move to the centre");
				v.ifftshift();
				assert_close(v, u, 0.f, "inverse shift");
			}
		}
		const img_t<float> u = random_image(6, 5, 3, 1);
		img_t<float> v(6, 5, 3);
		v.copy(u);
		assert_close(v, u, 0.f, "copy");
		v.mapf([](float x) { return 2.f * x; });
		cr_assert_float_eq(v(3, 2, 1), 2.f * u(3, 2, 1), 1e-6);
		v = u;
		v.desaturate();
		cr_assert(v.d == 1 && v.size == 30 && v.data.size() == 30, "size %d", v.size);
		for (int y = 0; y < 5; y++)
			for (int x = 0; x < 6; x++)
				cr_assert_float_eq(v(x, y), (u(x, y, 0) + u(x, y, 1) + u(x, y, 2)) / 3.f, 1e-6);
		double l1 = 0.0;
		for (int i = 0; i < u.size; i++)
			l1 += std::fabs(u[i]);
		cr_assert_float_eq(img::sumL1<float>(u), l1, 1e-4);
		cr_assert_float_eq(img::sumL2<float>(u), std::sqrt(dot(u, u)), 1e-4);
	}
}

// Transforms of colour images with one and several threads, large enough to use these
Test(img_t_tools, fourier_transform) {
	const int w = 210, h = 135, d = 3;
	const img_t<float> u = random_image(w, h, d, 1);
	for (int threads : thread_counts) {
		com.max_thread = com.fftw_max_thread = threads;
		img_t<float> buffer(w, h, d);
		img_t<std::complex<float>> freq(w / 2 + 1, h, d);
		const fft::real_plan plan(buffer, freq, FFTW_ESTIMATE);
		plan.forward(u, freq);
		for (int l = 0; l < d; l++) { // a frequency of each channel
			std::complex<double> expected = 0.0;
			for (int y = 0; y < h; y++)
				for (int x = 0; x < w; x++)
					expected += (double) u(x, y, l) * std::polar(1.0, -2.0 * M_PI * (7.0 * x / w + 4.0 * y / h));
			cr_assert(std::abs(expected - std::complex<double>(freq(7, 4, l))) < 1e-2, "%d threads, channel %d", threads, l);
		}
		plan.backward(freq, buffer);
		buffer.map(buffer / (float) (w * h));
		assert_close(buffer, u, 1e-5f, "inverse transform");
	}
}

Test(img_t_tools, noise_and_bands) {
	for (int threads : thread_counts) {
		com.max_thread = threads;
		img_t<float> f(300, 280);
		std::mt19937 generator(1);
		std::normal_distribution<float> normal(0.f, 0.01f);
		std::vector<int> visits(f.h);
		for (int i = 0; i < f.size; i++)
			f[i] = 0.3f + 0.1f * (i % f.w) / f.w + normal(generator);
		cr_assert_float_eq(imgops::noise_level(f), 0.01, 3e-4, "noise %g", imgops::noise_level(f));
		imgops::for_each_band(f.h, [&](int start, int end) {
			for (int y = start; y < end; y++)
				visits[y]++;
		});
		for (int count : visits)
			cr_assert(count == 1, "row processed %d times", count);
	}
}

// The added pixels must join the opposite borders, and leave the image as it was
Test(img_t_tools, extension) {
	com.max_thread = com.fftw_max_thread = 4;
	const int w = 150, h = 140, ks = 9;
	img_t<float> f(w, h), K(ks, ks);
	for (int y = 0; y < h; y++)
		for (int x = 0; x < w; x++)
			f(x, y) = 0.2f + 0.6f * x / w;
	for (int y = 0; y < ks; y++)
		for (int x = 0; x < ks; x++)
			K(x, y) = std::exp(-((x - 4) * (x - 4) + (y - 4) * (y - 4)) / 4.f);
	K.map(K / K.sum());
	int left, top;
	const img_t<float> x = boundary::extend(f, K, boundary::measure(f, K), 2 * ks, left, top);
	cr_assert(x.w >= w + 2 * ks && x.h >= h + 2 * ks);
	for (int j = 0; j < h; j++)
		for (int i = 0; i < w; i++)
			cr_assert(x(left + i, top + j) == f(i, j));
	float step = 0.f;
	for (int i = 0; i < x.w; i++)
		step = std::max(step, std::fabs(x((i + 1) % x.w, top + h / 2) - x(i, top + h / 2)));
	cr_assert(step < 0.15f, "jump of %g between the borders, which differ by 0.6", step);
}
