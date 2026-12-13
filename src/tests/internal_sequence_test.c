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

/* Runs internal sequences through generic_sequence_worker(). Frames of an
 * internal sequence share their pixel buffer with the sequence, so the worker
 * must never free it, and must hand the sequence any buffer a hook put in its
 * place. The frames are freed here at the end: a double free or a dangling
 * pointer left in the sequence makes the test crash (or fail under valgrind
 * or ASan). */

#include <criterion/criterion.h>

#include "core/siril.h"
#include "core/processing.h"
#include "io/image_format_fits.h"
#include "io/sequence.h"

cominfo com;	// the core data struct
guiinfo gui;	// the gui data struct
fits gfit;	// currently loaded image

#define NB_FRAMES 4
#define W 8
#define H 6

static sequence *seq;
static fits *frames[NB_FRAMES];
static WORD *orig_buffers[NB_FRAMES];

static WORD frame_value(int i) {
	return (WORD)(1000 * (i + 1));
}

static void make_sequence(int nb_layers_in_frames) {
	com.max_thread = 1;
	com.run_thread = TRUE;	// the 1.4 worker stops when this is not set
	seq = create_internal_sequence(NB_FRAMES);
	for (int i = 0; i < NB_FRAMES; i++) {
		frames[i] = NULL;
		cr_assert_eq(new_fit_image(&frames[i], W, H, nb_layers_in_frames, DATA_USHORT), 0);
		size_t n = (size_t)W * H * nb_layers_in_frames;
		for (size_t k = 0; k < n; k++)
			frames[i]->data[k] = frame_value(i);
		orig_buffers[i] = frames[i]->data;
		internal_sequence_set(seq, i, frames[i]);
	}
}

static void free_frames(void) {
	for (int i = 0; i < NB_FRAMES; i++) {
		clearfits(frames[i]);
		free(frames[i]);
	}
	free_sequence(seq, TRUE);
	seq = NULL;
}

static int run(int (*hook)(struct generic_seq_args *, int, int, fits *, rectangle *, int),
		gboolean has_output) {
	struct generic_seq_args *args = create_default_seqargs(seq);
	args->image_hook = hook;
	args->has_output = has_output;
	args->stop_on_error = FALSE;
	args->parallel = FALSE;
	args->max_parallel_images = 1;
	args->already_in_a_thread = TRUE;
	args->description = "internal sequence test";
	generic_sequence_worker(args);
	int retval = args->retval;
	free(args);
	return retval;
}

static void expect_ushort_frames_intact(void) {
	for (int i = 0; i < NB_FRAMES; i++) {
		fits *f = seq->internal_fits[i];
		cr_assert_eq(f, frames[i]);
		cr_expect_eq(f->type, DATA_USHORT);
		cr_assert_eq(f->data, orig_buffers[i], "frame %d lost its buffer", i);
		cr_expect_null(f->fdata);
		cr_expect_eq(f->data[0], frame_value(i));
		cr_expect_eq(f->data[W * H - 1], frame_value(i));
	}
}

static void expect_float_frames(void) {
	for (int i = 0; i < NB_FRAMES; i++) {
		fits *f = seq->internal_fits[i];
		cr_expect_eq(f->type, DATA_FLOAT, "frame %d", i);
		cr_expect_null(f->data, "frame %d kept a pointer to its freed buffer", i);
		cr_assert_not_null(f->fdata, "frame %d has no buffer", i);
		cr_expect_eq(f->fpdata[RLAYER], f->fdata);
		float expected = frame_value(i) / USHRT_MAX_SINGLE;
		cr_expect_float_eq(f->fdata[0], expected, 1e-6);
		cr_expect_float_eq(f->fdata[W * H - 1], expected, 1e-6);
	}
}

/* hooks */

static int nb_hook_calls;

static int read_only_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	g_atomic_int_inc(&nb_hook_calls);
	return fit->data[0] == frame_value(i) ? 0 : 1;
}

// converts the frame to float, which frees its shared ushort buffer
static void convert_to_float(fits *fit) {
	size_t n = (size_t)fit->rx * fit->ry * fit->naxes[2];
	float *newbuf = malloc(n * sizeof(float));
	for (size_t k = 0; k < n; k++)
		newbuf[k] = fit->data[k] / USHRT_MAX_SINGLE;
	fit_replace_buffer(fit, newbuf, DATA_FLOAT);
}

static int to_float_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	g_atomic_int_inc(&nb_hook_calls);
	convert_to_float(fit);
	return 0;
}

static int to_float_then_fail_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	g_atomic_int_inc(&nb_hook_calls);
	convert_to_float(fit);
	return 1;
}

static int fail_hook(struct generic_seq_args *args, int o, int i, fits *fit, rectangle *area, int threads) {
	g_atomic_int_inc(&nb_hook_calls);
	return 1;
}

/* tests */

Test(internal_sequence, read_only_hook_keeps_buffers) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_eq(run(read_only_hook, FALSE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_ushort_frames_intact();
	free_frames();
}

Test(internal_sequence, read_only_hook_with_output_keeps_buffers) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_eq(run(read_only_hook, TRUE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_ushort_frames_intact();
	free_frames();
}

Test(internal_sequence, failing_hook_keeps_buffers) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_neq(run(fail_hook, FALSE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_ushort_frames_intact();
	free_frames();
}

Test(internal_sequence, type_change_with_output) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_eq(run(to_float_hook, TRUE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_float_frames();
	free_frames();
}

Test(internal_sequence, type_change_without_output) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_eq(run(to_float_hook, FALSE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_float_frames();
	free_frames();
}

Test(internal_sequence, type_change_then_failure) {
	make_sequence(1);
	nb_hook_calls = 0;
	cr_expect_neq(run(to_float_then_fail_hook, TRUE), 0);
	cr_expect_eq(nb_hook_calls, NB_FRAMES);
	expect_float_frames();
	free_frames();
}

/* The frames have 3 channels but the sequence says 1: seq_read_frame() fails
 * after pointing the frame at the sequence's buffer. */
Test(internal_sequence, read_failure_keeps_buffers) {
	make_sequence(3);
	nb_hook_calls = 0;
	cr_expect_neq(run(read_only_hook, FALSE), 0);
	cr_expect_eq(nb_hook_calls, 0);
	for (int i = 0; i < NB_FRAMES; i++) {
		cr_assert_eq(seq->internal_fits[i]->data, orig_buffers[i], "frame %d lost its buffer", i);
		cr_expect_eq(seq->internal_fits[i]->data[0], frame_value(i));
	}
	free_frames();
}
