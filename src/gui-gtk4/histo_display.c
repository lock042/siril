/*
 * This file is part of Siril, an astronomy image processor.
 * Copyright (C) 2005-2025 Free Software Foundation, Inc.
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

#include <math.h>

#include "core/proto.h"
#include "core/siril.h"
#include "gui-gtk4/histo_display.h"
#include "gui-gtk4/image_display.h"
#include "gui-gtk4/utils.h"
#include "io/image_format_flis.h"

/* Global histogram overlay state */
histo_overlay_state histo_state = {
	.show_histo = FALSE,
	.x = 20,
	.y = 0,  /* Will be calculated in init to be bottom-left */
	.width = 256,
	.height = 195,  /* Increased for stats panel */
	.min_width = 150,
	.min_height = 140,  /* Minimum to show stats properly */
	.max_width = 600,
	.max_height = 400,
	.opacity = 0.85,
	.rgb_area = NULL,
	.r_area = NULL,
	.g_area = NULL,
	.b_area = NULL,
	.logarithmic = FALSE,  /* Start in linear mode */
	.mode_luminance = FALSE, /* Start in RGB mode */
	.show_red = TRUE,      /* Show red channel by default */
	.show_green = TRUE,    /* Show green channel by default */
	.show_blue = TRUE,     /* Show blue channel by default */
	.cursor_value_r = -1.0,  /* No cursor value yet */
	.cursor_value_g = -1.0,
	.cursor_value_b = -1.0,
	.is_dragging = FALSE,
	.is_resizing = FALSE,
	.resize_edge = RESIZE_NONE,
	.header_height = 20,
	.resize_border = 8
};

/* Cursor tracking for interactive histogram */
static struct {
	gboolean active;
	gint mouse_x;
	gint mouse_y;
} cursor_state = { .active = FALSE, .mouse_x = 0, .mouse_y = 0 };

/* Structure for histogram cache */
typedef struct {
	guint32 histo_r[UCHAR_MAX + 1];
	guint32 histo_g[UCHAR_MAX + 1];
	guint32 histo_b[UCHAR_MAX + 1];
	guint32 histo_lum[UCHAR_MAX + 1];  /* Luminance histogram */
	guint32 max_r, max_g, max_b, max_lum;
	gboolean is_valid;
	guint64 image_checksum;

	/* Statistics */
	double mean_r, mean_g, mean_b, mean_lum;
	double median_r, median_g, median_b, median_lum;
	double stddev_r, stddev_g, stddev_b, stddev_lum;
} histo_cache;

static histo_cache cache = { .is_valid = FALSE, .image_checksum = 0 };

/* Compute histogram for a single channel */
static void compute_histogram_for_channel(int channel, guint32 *histo, guint32 *max_val) {
	int i;
	guint32 max = 0;

	for (i = 0; i < UCHAR_MAX + 1; i++) {
		histo[i] = 0;
	}

	if (gfit->type == DATA_USHORT) {
		WORD *buf = gfit->pdata[channel];
		guint32 nb_pixels = gfit->rx * gfit->ry;

		for (i = 0; i < nb_pixels; i++) {
			int bin = buf[i] >> 8;
			histo[bin]++;
			if (histo[bin] > max)
				max = histo[bin];
		}
	} else if (gfit->type == DATA_FLOAT) {
		float *buf = gfit->fpdata[channel];
		guint32 nb_pixels = gfit->rx * gfit->ry;

		for (i = 0; i < nb_pixels; i++) {
			int bin = (int)(buf[i] * UCHAR_MAX);
			if (bin < 0) bin = 0;
			if (bin > UCHAR_MAX) bin = UCHAR_MAX;
			histo[bin]++;
			if (histo[bin] > max)
				max = histo[bin];
		}
	}

	*max_val = max;
}

/* Compute image checksum */
static guint64 compute_image_checksum(void) {

	guint64 checksum = 0;
	int step = (gfit->rx * gfit->ry) / 1000;
	if (step < 1) step = 1;

	if (gfit->type == DATA_USHORT) {
		for (int c = 0; c < gfit->naxes[2]; c++) {
			WORD *buf = gfit->pdata[c];
			for (int i = 0; i < gfit->rx * gfit->ry; i += step) {
				checksum = checksum * 31 + buf[i];
			}
		}
	} else if (gfit->type == DATA_FLOAT) {
		for (int c = 0; c < gfit->naxes[2]; c++) {
			float *buf = gfit->fpdata[c];
			for (int i = 0; i < gfit->rx * gfit->ry; i += step) {
				checksum = checksum * 31 + (guint64)(buf[i] * 65535.0f);
			}
		}
	}

	return checksum;
}

/* Update histogram cache if necessary.  With the locks of gfit. */
static void update_histogram_cache_locked(void) {
	guint64 current_checksum = compute_image_checksum();

	if (cache.is_valid && cache.image_checksum == current_checksum)
		return;

	int nchannels = gfit->naxes[2];

	compute_histogram_for_channel(RLAYER, cache.histo_r, &cache.max_r);

	if (nchannels == 3) {
		compute_histogram_for_channel(GLAYER, cache.histo_g, &cache.max_g);
		compute_histogram_for_channel(BLAYER, cache.histo_b, &cache.max_b);
	} else {
		memcpy(cache.histo_g, cache.histo_r, sizeof(cache.histo_r));
		memcpy(cache.histo_b, cache.histo_r, sizeof(cache.histo_r));
		cache.max_g = cache.max_r;
		cache.max_b = cache.max_r;
	}

	cache.image_checksum = current_checksum;
	cache.is_valid = TRUE;

	/* Compute luminance histogram (Rec. 709: L = 0.2126*R + 0.7152*G + 0.0722*B) */
	memset(cache.histo_lum, 0, sizeof(cache.histo_lum));
	cache.max_lum = 0;

	if (nchannels == 3) {
		/* RGB image: calculate weighted luminance */
		if (gfit->type == DATA_USHORT) {
			WORD *buf_r = gfit->pdata[RLAYER];
			WORD *buf_g = gfit->pdata[GLAYER];
			WORD *buf_b = gfit->pdata[BLAYER];
			guint32 nb_pixels = gfit->rx * gfit->ry;

			for (guint32 i = 0; i < nb_pixels; i++) {
				double r = (buf_r[i] >> 8) / 255.0;
				double g = (buf_g[i] >> 8) / 255.0;
				double b = (buf_b[i] >> 8) / 255.0;
				double lum = 0.2126 * r + 0.7152 * g + 0.0722 * b;
				int bin = (int)(lum * 255.0);
				if (bin > 255) bin = 255;
				if (bin < 0) bin = 0;
				cache.histo_lum[bin]++;
			}
		} else {  /* DATA_FLOAT */
			float *buf_r = gfit->fpdata[RLAYER];
			float *buf_g = gfit->fpdata[GLAYER];
			float *buf_b = gfit->fpdata[BLAYER];
			guint32 nb_pixels = gfit->rx * gfit->ry;

			for (guint32 i = 0; i < nb_pixels; i++) {
				double r = buf_r[i];
				double g = buf_g[i];
				double b = buf_b[i];
				double lum = 0.2126 * r + 0.7152 * g + 0.0722 * b;
				int bin = (int)(lum * 255.0);
				if (bin > 255) bin = 255;
				if (bin < 0) bin = 0;
				cache.histo_lum[bin]++;
			}
		}

		/* Find max for luminance */
		for (int i = 0; i <= UCHAR_MAX; i++) {
			if (cache.histo_lum[i] > cache.max_lum)
				cache.max_lum = cache.histo_lum[i];
		}
	} else {
		/* Mono image: luminance = R channel */
		memcpy(cache.histo_lum, cache.histo_r, sizeof(cache.histo_r));
		cache.max_lum = cache.max_r;
	}

	/* Compute statistics */
	guint64 total_pixels = (guint64)gfit->rx * gfit->ry;

	/* Mean, median, stddev for each channel */
	for (int ch = 0; ch < 3; ch++) {
		guint32 *histo = (ch == 0) ? cache.histo_r : (ch == 1) ? cache.histo_g : cache.histo_b;
		double mean = 0.0;
		double variance = 0.0;
		double median = 0.0;

		/* Calculate mean */
		for (int i = 0; i <= UCHAR_MAX; i++) {
			mean += (i / 255.0) * histo[i];
		}
		mean /= total_pixels;

		/* Calculate variance */
		for (int i = 0; i <= UCHAR_MAX; i++) {
			double diff = (i / 255.0) - mean;
			variance += diff * diff * histo[i];
		}
		variance /= total_pixels;

		/* Calculate median (50th percentile) */
		guint64 cumulative = 0;
		guint64 half = total_pixels / 2;
		for (int i = 0; i <= UCHAR_MAX; i++) {
			cumulative += histo[i];
			if (cumulative >= half) {
				median = i / 255.0;
				break;
			}
		}

		/* Store results */
		if (ch == 0) {
			cache.mean_r = mean;
			cache.median_r = median;
			cache.stddev_r = sqrt(variance);
		} else if (ch == 1) {
			cache.mean_g = mean;
			cache.median_g = median;
			cache.stddev_g = sqrt(variance);
		} else {
			cache.mean_b = mean;
			cache.median_b = median;
			cache.stddev_b = sqrt(variance);
		}
	}

	/* Compute luminance statistics */
	{
		double mean = 0.0;
		double variance = 0.0;
		double median = 0.0;

		/* Calculate mean */
		for (int i = 0; i <= UCHAR_MAX; i++) {
			mean += (i / 255.0) * cache.histo_lum[i];
		}
		mean /= total_pixels;

		/* Calculate variance */
		for (int i = 0; i <= UCHAR_MAX; i++) {
			double diff = (i / 255.0) - mean;
			variance += diff * diff * cache.histo_lum[i];
		}
		variance /= total_pixels;

		/* Calculate median (50th percentile) */
		guint64 cumulative = 0;
		guint64 half = total_pixels / 2;
		for (int i = 0; i <= UCHAR_MAX; i++) {
			cumulative += cache.histo_lum[i];
			if (cumulative >= half) {
				median = i / 255.0;
				break;
			}
		}

		cache.mean_lum = mean;
		cache.median_lum = median;
		cache.stddev_lum = sqrt(variance);
	}
}

static gboolean redraw_later_pending = FALSE;

static gboolean redraw_later(gpointer p) {
	redraw_later_pending = FALSE;
	redraw(REDRAW_OVERLAY);
	return FALSE;
}

/* Called while drawing: if an operation is writing the pixels, the histogram stays
 * what it is until a later frame. */
static void update_histogram_cache(void) {
	fits *locked = gfit_reader_trylock();
	if (locked) {
		update_histogram_cache_locked();
		gfit_reader_unlock(locked);
	} else if (!redraw_later_pending) {
		redraw_later_pending = TRUE;
		g_timeout_add(100, redraw_later, NULL);
	}
}

void invalidate_histogram_cache(void) {
	cache.is_valid = FALSE;
	cache.image_checksum = 0;
}

/* Draw tonal zones background (shadows, midtones, highlights) */
static void draw_tonal_zones(cairo_t *cr, double x, double y, double width, double height) {
	/* Shadows zone (0-85 / 0-33%) - dark background */
	cairo_rectangle(cr, x, y, width * 0.33, height);
	cairo_set_source_rgba(cr, 0.08, 0.08, 0.12, 0.3);
	cairo_fill(cr);

	/* Midtones zone (85-170 / 33%-66%) - medium background */
	cairo_rectangle(cr, x + width * 0.33, y, width * 0.33, height);
	cairo_set_source_rgba(cr, 0.12, 0.12, 0.15, 0.3);
	cairo_fill(cr);

	/* Highlights zone (170-255 / 66%-100%) - lighter background */
	cairo_rectangle(cr, x + width * 0.66, y, width * 0.34, height);
	cairo_set_source_rgba(cr, 0.15, 0.15, 0.18, 0.3);
	cairo_fill(cr);
}

/* Draw vertical grid lines */
static void draw_grid(cairo_t *cr, double x, double y, double width, double height) {
	cairo_set_source_rgba(cr, 0.3, 0.3, 0.3, 0.4);
	cairo_set_line_width(cr, 1.0);

	/* Vertical lines at 25%, 50%, 75% */
	for (int i = 1; i < 4; i++) {
		double grid_x = x + (width * i / 4.0);
		cairo_move_to(cr, grid_x, y);
		cairo_line_to(cr, grid_x, y + height);
	}
	cairo_stroke(cr);
}

/* Draw filled histogram with gradient for a channel */
static void draw_filled_channel(cairo_t *cr, double x, double y, double width, double height,
                                 guint32 *histo, guint32 max_val,
                                 double r, double g, double b) {
	if (max_val == 0)
		return;

	double display_values[UCHAR_MAX + 1];
	double display_max = 0.0;

	for (int i = 0; i <= UCHAR_MAX; i++) {
		double bin_val = (double)histo[i];

		/* Apply log to bin value if enabled (like Siril does) */
		if (histo_state.logarithmic && bin_val != 0.0) {
			bin_val = log(bin_val);  /* Natural log */
		}

		display_values[i] = bin_val;
		if (bin_val > display_max)
			display_max = bin_val;
	}

	if (display_max == 0.0)
		return;

	/* Create path for filled area */
	cairo_move_to(cr, x, y + height);

	for (int i = 0; i <= UCHAR_MAX; i++) {
		double bin_x = x + (i * width / (double)UCHAR_MAX);
		double normalized_height = display_values[i] / display_max;
		double bin_height = normalized_height * height;
		double bin_y = y + height - bin_height;
		cairo_line_to(cr, bin_x, bin_y);
	}

	cairo_line_to(cr, x + width, y + height);
	cairo_close_path(cr);

	/* Create gradient pattern - vertical gradient from transparent to color */
	cairo_pattern_t *gradient = cairo_pattern_create_linear(0, y, 0, y + height);
	cairo_pattern_add_color_stop_rgba(gradient, 0.0, r, g, b, 0.5);  /* Top: semi-transparent */
	cairo_pattern_add_color_stop_rgba(gradient, 1.0, r, g, b, 0.1);  /* Bottom: very transparent */

	cairo_set_source(cr, gradient);
	cairo_fill_preserve(cr);
	cairo_pattern_destroy(gradient);

	/* Draw outline */
	cairo_set_source_rgba(cr, r, g, b, 0.9);
	cairo_set_line_width(cr, 1.5);
	cairo_stroke(cr);
}

/* Draw statistics panel */
static void draw_statistics(cairo_t *cr, double x, double y, double width) {
	if (!cache.is_valid)
		return;

	cairo_set_source_rgba(cr, 0.15, 0.15, 0.15, 0.9);
	cairo_rectangle(cr, x, y, width, 25);
	cairo_fill(cr);

	/* Separator line */
	cairo_set_source_rgba(cr, 0.4, 0.4, 0.4, 0.8);
	cairo_set_line_width(cr, 1.0);
	cairo_move_to(cr, x, y);
	cairo_line_to(cr, x + width, y);
	cairo_stroke(cr);

	cairo_set_source_rgba(cr, 0.8, 0.8, 0.8, 0.9);
	cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_NORMAL);
	cairo_set_font_size(cr, 9.0);

	char stats_text[256];

	if (gfit->naxes[2] == 3 && histo_state.mode_luminance) {
		/* Luminance mode: show luminance stats */
		snprintf(stats_text, sizeof(stats_text),
		         "L - μ:%.3f  Med:%.3f  σ:%.3f",
		         cache.mean_lum, cache.median_lum, cache.stddev_lum);
	} else if (gfit->naxes[2] == 3) {
		/* RGB mode: show average across channels */
		double mean_avg = (cache.mean_r + cache.mean_g + cache.mean_b) / 3.0;
		double median_avg = (cache.median_r + cache.median_g + cache.median_b) / 3.0;
		double stddev_avg = (cache.stddev_r + cache.stddev_g + cache.stddev_b) / 3.0;

		snprintf(stats_text, sizeof(stats_text),
		         "μ:%.3f  Med:%.3f  σ:%.3f",
		         mean_avg, median_avg, stddev_avg);
	} else {
		/* Mono stats */
		snprintf(stats_text, sizeof(stats_text),
		         "μ:%.3f  Med:%.3f  σ:%.3f",
		         cache.mean_r, cache.median_r, cache.stddev_r);
	}

	cairo_move_to(cr, x + 5, y + 16);
	cairo_show_text(cr, stats_text);
}

/* Draw interactive cursor */
static void draw_interactive_cursor(cairo_t *cr, double x, double y, double width, double height) {
	if (!cursor_state.active || !cache.is_valid)
		return;

	/* Check if mouse is within histogram area */
	if (cursor_state.mouse_x < x || cursor_state.mouse_x > x + width ||
	    cursor_state.mouse_y < y || cursor_state.mouse_y > y + height)
		return;

	/* Calculate bin index from mouse position */
	double relative_x = cursor_state.mouse_x - x;
	int bin = (int)((relative_x / width) * UCHAR_MAX);
	if (bin < 0) bin = 0;
	if (bin > UCHAR_MAX) bin = UCHAR_MAX;

	/* Draw vertical cursor line */
	cairo_set_source_rgba(cr, 0.9, 0.9, 0.9, 0.7);
	cairo_set_line_width(cr, 1.0);
	cairo_move_to(cr, cursor_state.mouse_x, y);
	cairo_line_to(cr, cursor_state.mouse_x, y + height);
	cairo_stroke(cr);

	/* Draw tooltip with value and pixel count */
	char tooltip[128];
	double value = bin / 255.0;

	if (gfit->naxes[2] == 3) {
		snprintf(tooltip, sizeof(tooltip), "%.2f: R:%u G:%u B:%u",
		         value, cache.histo_r[bin], cache.histo_g[bin], cache.histo_b[bin]);
	} else {
		snprintf(tooltip, sizeof(tooltip), "%.2f: %u px",
		         value, cache.histo_r[bin]);
	}

	/* Draw tooltip background */
	cairo_set_source_rgba(cr, 0.1, 0.1, 0.1, 0.9);
	cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_NORMAL);
	cairo_set_font_size(cr, 9.0);

	cairo_text_extents_t extents;
	cairo_text_extents(cr, tooltip, &extents);

	/* Position tooltip above cursor, or below if near top */
	double tooltip_x = cursor_state.mouse_x - extents.width / 2.0;
	double tooltip_y = (cursor_state.mouse_y < y + 30) ? cursor_state.mouse_y + 20 : cursor_state.mouse_y - 10;

	/* Keep tooltip within bounds */
	if (tooltip_x < x + 2) tooltip_x = x + 2;
	if (tooltip_x + extents.width > x + width - 2) tooltip_x = x + width - extents.width - 2;

	cairo_rectangle(cr, tooltip_x - 3, tooltip_y - extents.height - 3,
	                extents.width + 6, extents.height + 6);
	cairo_fill(cr);

	/* Draw tooltip text */
	cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
	cairo_move_to(cr, tooltip_x, tooltip_y);
	cairo_show_text(cr, tooltip);
}

/* Draw clipping indicators */
static void draw_clipping_indicators(cairo_t *cr, double x, double y, double width, double height) {
	if (!cache.is_valid)
		return;

	/* Count clipped pixels (first and last bins) */
	guint32 black_clipped = cache.histo_r[0] + cache.histo_g[0] + cache.histo_b[0];
	guint32 white_clipped = cache.histo_r[255] + cache.histo_g[255] + cache.histo_b[255];

	/* Threshold: show warning if more than 0.1% of pixels are clipped */
	guint32 total_pixels = gfit->rx * gfit->ry * gfit->naxes[2];
	guint32 clip_threshold = total_pixels / 1000;

	if (black_clipped > clip_threshold) {
		/* Left clipping indicator - red triangle */
		cairo_set_source_rgba(cr, 1.0, 0.2, 0.2, 0.8);
		cairo_move_to(cr, x, y);
		cairo_line_to(cr, x + 8, y);
		cairo_line_to(cr, x + 4, y + 6);
		cairo_close_path(cr);
		cairo_fill(cr);
	}

	if (white_clipped > clip_threshold) {
		/* Right clipping indicator - blue triangle */
		cairo_set_source_rgba(cr, 0.3, 0.5, 1.0, 0.8);
		cairo_move_to(cr, x + width, y);
		cairo_line_to(cr, x + width - 8, y);
		cairo_line_to(cr, x + width - 4, y + 6);
		cairo_close_path(cr);
		cairo_fill(cr);
	}
}

/* Determine which edge/area is under cursor */
static ResizeEdge get_resize_edge(gint mouse_x, gint mouse_y, gboolean *in_header) {
	gint x = histo_state.x;
	gint y = histo_state.y;
	gint w = histo_state.width;
	gint h = histo_state.height;
	gint border = histo_state.resize_border;
	ResizeEdge edge = RESIZE_NONE;

	/* Check if in header (for dragging) */
	if (mouse_x >= x && mouse_x <= x + w &&
	    mouse_y >= y && mouse_y <= y + histo_state.header_height) {
		*in_header = TRUE;
		return RESIZE_NONE;
	}
	*in_header = FALSE;

	/* Check resize borders */
	if (mouse_x >= x - border && mouse_x <= x + border)
		edge |= RESIZE_LEFT;
	else if (mouse_x >= x + w - border && mouse_x <= x + w + border)
		edge |= RESIZE_RIGHT;

	if (mouse_y >= y - border && mouse_y <= y + border)
		edge |= RESIZE_TOP;
	else if (mouse_y >= y + h - border && mouse_y <= y + h + border)
		edge |= RESIZE_BOTTOM;

	return edge;
}

/* Check if mouse is over Lin/Log toggle button */
static gboolean is_over_log_button(gint mouse_x, gint mouse_y) {
	gint button_width = 35;
	gint button_height = 16;
	gint button_x = histo_state.x + histo_state.width - button_width - 5;
	gint button_y = histo_state.y + 2;

	return (mouse_x >= button_x && mouse_x <= button_x + button_width &&
	        mouse_y >= button_y && mouse_y <= button_y + button_height);
}

/* Check if mouse is over RGB channel buttons, returns 0=none, 1=R, 2=G, 3=B */
static gint is_over_rgb_button(gint mouse_x, gint mouse_y) {
	/* Only show RGB buttons for color images */
	if (gfit && gfit->naxes[2] != 3)
		return 0;

	gint button_size = 14;  /* Square buttons */
	gint button_spacing = 2;
	gint start_x = histo_state.x + 5;  /* Left side of header */
	gint button_y = histo_state.y + 3;

	/* Check Red button */
	if (mouse_x >= start_x && mouse_x <= start_x + button_size &&
	    mouse_y >= button_y && mouse_y <= button_y + button_size) {
		return 1;  /* Red */
	}

	/* Check Green button */
	start_x += button_size + button_spacing;
	if (mouse_x >= start_x && mouse_x <= start_x + button_size &&
	    mouse_y >= button_y && mouse_y <= button_y + button_size) {
		return 2;  /* Green */
	}

	/* Check Blue button */
	start_x += button_size + button_spacing;
	if (mouse_x >= start_x && mouse_x <= start_x + button_size &&
	    mouse_y >= button_y && mouse_y <= button_y + button_size) {
		return 3;  /* Blue */
	}

	return 0;  /* None */
}

/* Check if mouse is over RGB/K toggle button */
static gboolean is_over_rgb_k_button(gint mouse_x, gint mouse_y) {
	/* Only for color images */
	if (gfit && gfit->naxes[2] != 3)
		return FALSE;

	gint button_width = 42;  /* Match drawing function width */
	gint button_height = 16;
	gint button_x = histo_state.x + 60;
	gint button_y = histo_state.y + 2;

	return (mouse_x >= button_x && mouse_x <= button_x + button_width &&
	        mouse_y >= button_y && mouse_y <= button_y + button_height);
}

/* Check if mouse is over eyedropper button */
/* Draw RGB channel toggle buttons */
static void draw_rgb_channel_buttons(cairo_t *cr, double x, double y) {
	/* Only draw RGB buttons for color images */
	if (gfit->naxes[2] != 3)
		return;

	/* Buttons are inactive in luminance mode */
	gboolean buttons_active = !histo_state.mode_luminance;

	gint button_size = 14;
	gint button_spacing = 2;
	gint start_x = x + 5;
	gint button_y = y + 3;

	/* Red button */
	cairo_rectangle(cr, start_x, button_y, button_size, button_size);
	if (buttons_active && histo_state.show_red) {
		cairo_set_source_rgba(cr, 1.0, 0.0, 0.0, 0.9);  /* Opaque red when ON */
	} else if (buttons_active) {
		cairo_set_source_rgba(cr, 0.5, 0.0, 0.0, 0.4);  /* Dimmed when OFF */
	} else {
		cairo_set_source_rgba(cr, 0.3, 0.3, 0.3, 0.3);  /* Grayed out when disabled */
	}
	cairo_fill_preserve(cr);
	cairo_set_source_rgba(cr, 0.6, 0.6, 0.6, buttons_active ? 0.8 : 0.3);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Green button */
	start_x += button_size + button_spacing;
	cairo_rectangle(cr, start_x, button_y, button_size, button_size);
	if (buttons_active && histo_state.show_green) {
		cairo_set_source_rgba(cr, 0.0, 1.0, 0.0, 0.9);  /* Opaque green when ON */
	} else if (buttons_active) {
		cairo_set_source_rgba(cr, 0.0, 0.5, 0.0, 0.4);  /* Dimmed when OFF */
	} else {
		cairo_set_source_rgba(cr, 0.3, 0.3, 0.3, 0.3);  /* Grayed out when disabled */
	}
	cairo_fill_preserve(cr);
	cairo_set_source_rgba(cr, 0.6, 0.6, 0.6, buttons_active ? 0.8 : 0.3);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Blue button */
	start_x += button_size + button_spacing;
	cairo_rectangle(cr, start_x, button_y, button_size, button_size);
	if (buttons_active && histo_state.show_blue) {
		cairo_set_source_rgba(cr, 0.3, 0.5, 1.0, 0.9);  /* Opaque blue when ON */
	} else if (buttons_active) {
		cairo_set_source_rgba(cr, 0.15, 0.25, 0.5, 0.4);  /* Dimmed when OFF */
	} else {
		cairo_set_source_rgba(cr, 0.3, 0.3, 0.3, 0.3);  /* Grayed out when disabled */
	}
	cairo_fill_preserve(cr);
	cairo_set_source_rgba(cr, 0.6, 0.6, 0.6, buttons_active ? 0.8 : 0.3);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);
}

/* Draw RGB/K toggle button */
static void draw_rgb_k_toggle_button(cairo_t *cr, double x, double y) {
	/* Only show for color images */
	if (gfit->naxes[2] != 3)
		return;

	gint button_width = 42;  /* Wider for "RGB/K" text */
	gint button_height = 16;
	gint button_x = x + 60;  /* After RGB buttons */
	gint button_y = y + 2;

	/* Draw button background */
	cairo_rectangle(cr, button_x, button_y, button_width, button_height);
	if (!histo_state.mode_luminance) {
		cairo_set_source_rgba(cr, 0.3, 0.5, 0.7, 0.9);  /* Highlighted when RGB/K */
	} else {
		cairo_set_source_rgba(cr, 0.5, 0.6, 0.3, 0.9);  /* Green-ish when L */
	}
	cairo_fill_preserve(cr);

	/* Draw button border */
	cairo_set_source_rgba(cr, 0.5, 0.5, 0.5, 0.9);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Draw button text */
	cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
	cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
	cairo_set_font_size(cr, 9.0);

	const char *text = histo_state.mode_luminance ? "L" : "RGB/K";
	cairo_text_extents_t extents;
	cairo_text_extents(cr, text, &extents);

	double text_x = button_x + (button_width - extents.width) / 2.0;
	double text_y = button_y + (button_height + extents.height) / 2.0;

	cairo_move_to(cr, text_x, text_y);
	cairo_show_text(cr, text);
}

/* Draw eyedropper toggle button */
/* Draw Lin/Log toggle button in header */
static void draw_log_toggle_button(cairo_t *cr, double x, double y, double width) {
	gint button_width = 35;
	gint button_height = 16;
	gint button_x = x + width - button_width - 5;
	gint button_y = y + 2;

	/* Draw button background */
	cairo_rectangle(cr, button_x, button_y, button_width, button_height);
	if (histo_state.logarithmic) {
		cairo_set_source_rgba(cr, 0.3, 0.5, 0.7, 0.9);  /* Highlighted when log */
	} else {
		cairo_set_source_rgba(cr, 0.25, 0.25, 0.25, 0.9);  /* Darker when linear */
	}
	cairo_fill_preserve(cr);

	/* Draw button border */
	cairo_set_source_rgba(cr, 0.5, 0.5, 0.5, 0.9);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Draw button text */
	cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
	cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
	cairo_set_font_size(cr, 10.0);

	const char *text = histo_state.logarithmic ? "Log" : "Lin";
	cairo_text_extents_t extents;
	cairo_text_extents(cr, text, &extents);

	double text_x = button_x + (button_width - extents.width) / 2.0;
	double text_y = button_y + (button_height + extents.height) / 2.0;

	cairo_move_to(cr, text_x, text_y);
	cairo_show_text(cr, text);
}

/* Update cursor based on mouse position */
static void update_cursor(GtkWidget *widget, gint mouse_x, gint mouse_y) {
	GdkCursor *cursor = NULL;

	/* Check if over Lin/Log button first */
	if (is_over_log_button(mouse_x, mouse_y)) {
		cursor = gdk_cursor_new_from_name("pointer", NULL);
		gtk_widget_set_cursor(widget, cursor);
		if (cursor)
			g_object_unref(cursor);
		return;
	}

	/* Check if over RGB channel buttons */
	if (is_over_rgb_button(mouse_x, mouse_y) > 0) {
		cursor = gdk_cursor_new_from_name("pointer", NULL);
		gtk_widget_set_cursor(widget, cursor);
		if (cursor)
			g_object_unref(cursor);
		return;
	}

	/* Check if over RGB/K button */
	if (is_over_rgb_k_button(mouse_x, mouse_y)) {
		cursor = gdk_cursor_new_from_name("pointer", NULL);
		gtk_widget_set_cursor(widget, cursor);
		if (cursor)
			g_object_unref(cursor);
		return;
	}

	gboolean in_header = FALSE;
	ResizeEdge edge = get_resize_edge(mouse_x, mouse_y, &in_header);

	if (in_header) {
		cursor = gdk_cursor_new_from_name("move", NULL);
	} else if (edge == (RESIZE_LEFT | RESIZE_TOP) || edge == (RESIZE_RIGHT | RESIZE_BOTTOM)) {
		cursor = gdk_cursor_new_from_name("nw-resize", NULL);
	} else if (edge == (RESIZE_RIGHT | RESIZE_TOP) || edge == (RESIZE_LEFT | RESIZE_BOTTOM)) {
		cursor = gdk_cursor_new_from_name("ne-resize", NULL);
	} else if (edge & RESIZE_LEFT || edge & RESIZE_RIGHT) {
		cursor = gdk_cursor_new_from_name("ew-resize", NULL);
	} else if (edge & RESIZE_TOP || edge & RESIZE_BOTTOM) {
		cursor = gdk_cursor_new_from_name("ns-resize", NULL);
	}

	gtk_widget_set_cursor(widget, cursor);
	if (cursor)
		g_object_unref(cursor);
}

/* Returns TRUE if (x, y) lies inside the overlay rectangle (header
 * included).  Any inside-hit is claimed by the overlay's gesture so the
 * underlying image-interaction controllers don't also process it. */
static gboolean overlay_hit_test(double x, double y) {
	if (!histo_state.show_histo) return FALSE;
	return x >= histo_state.x && x <= histo_state.x + histo_state.width
	    && y >= histo_state.y && y <= histo_state.y + histo_state.height;
}

/* GTK4 overlay event-controller callbacks.  Replace the GTK3
 * button-press / button-release / motion-notify handlers — same logic,
 * but (x, y) come from the GtkGestureClick / GtkEventControllerMotion
 * directly rather than GdkEventButton/Motion.  Attached at CAPTURE phase
 * to each gray viewport drawingarea in init_histogram_overlay so they
 * see clicks before the image-display gestures and can intercept any
 * that land on the overlay. */
static void overlay_press_cb(GtkGestureClick *gesture, int n_press,
                             double x, double y, gpointer data) {
	(void)n_press; (void)data;
	if (!histo_state.show_histo) return;

	GtkWidget *widget = gtk_event_controller_get_widget(GTK_EVENT_CONTROLLER(gesture));

	gboolean handled = FALSE;
	if (is_over_log_button(x, y)) {
		histo_state.logarithmic = !histo_state.logarithmic;
		handled = TRUE;
	} else {
		gint rgb_button = is_over_rgb_button(x, y);
		if (rgb_button > 0 && !histo_state.mode_luminance) {
			switch (rgb_button) {
			case 1: histo_state.show_red   = !histo_state.show_red;   break;
			case 2: histo_state.show_green = !histo_state.show_green; break;
			case 3: histo_state.show_blue  = !histo_state.show_blue;  break;
			}
			handled = TRUE;
		} else if (is_over_rgb_k_button(x, y)) {
			histo_state.mode_luminance = !histo_state.mode_luminance;
			handled = TRUE;
		} else {
			gboolean in_header = FALSE;
			ResizeEdge edge = get_resize_edge(x, y, &in_header);
			if (in_header) {
				histo_state.is_dragging = TRUE;
				histo_state.drag_start_x = x;
				histo_state.drag_start_y = y;
				histo_state.drag_offset_x = x - histo_state.x;
				histo_state.drag_offset_y = y - histo_state.y;
				handled = TRUE;
			} else if (edge != RESIZE_NONE) {
				histo_state.is_resizing = TRUE;
				histo_state.resize_edge = edge;
				histo_state.resize_start_x = x;
				histo_state.resize_start_y = y;
				histo_state.resize_start_width  = histo_state.width;
				histo_state.resize_start_height = histo_state.height;
				histo_state.resize_start_pos_x  = histo_state.x;
				histo_state.resize_start_pos_y  = histo_state.y;
				handled = TRUE;
			} else if (overlay_hit_test(x, y)) {
				/* A click anywhere else over the overlay still gets
				 * claimed so it doesn't slip through to the image. */
				handled = TRUE;
			}
		}
	}
	if (handled) {
		gtk_widget_queue_draw(widget);
		gtk_gesture_set_state(GTK_GESTURE(gesture), GTK_EVENT_SEQUENCE_CLAIMED);
	}
}

static void overlay_release_cb(GtkGestureClick *gesture, int n_press,
                               double x, double y, gpointer data) {
	(void)gesture; (void)n_press; (void)x; (void)y; (void)data;
	histo_state.is_dragging = FALSE;
	histo_state.is_resizing = FALSE;
	histo_state.resize_edge = RESIZE_NONE;
}

/* Hover-only handler.  Early-returns when any mouse button is held so
 * overlay_drag_update_cb is the single source of truth for motion-
 * while-pressed on every platform — without the filter, on Linux this
 * handler would still fire during drag and the cursor_state.active
 * setting here would race the drag-update path which forces it FALSE. */
static void overlay_motion_cb(GtkEventControllerMotion *controller,
                              double x, double y, gpointer data) {
	(void)data;
	GdkModifierType state = gtk_event_controller_get_current_event_state(GTK_EVENT_CONTROLLER(controller));
	if (state & (GDK_BUTTON1_MASK | GDK_BUTTON2_MASK | GDK_BUTTON3_MASK))
		return;
	GtkWidget *widget = gtk_event_controller_get_widget(GTK_EVENT_CONTROLLER(controller));
	if (!histo_state.show_histo) {
		cursor_state.active = FALSE;
		return;
	}

	cursor_state.mouse_x = x;
	cursor_state.mouse_y = y;

	/* Interactive cursor / pointer-shape adjustment. */
	double hx = histo_state.x;
	double hy = histo_state.y + histo_state.header_height;
	double hw = histo_state.width;
	double hh = histo_state.height - histo_state.header_height - 25;
	if (x >= hx && x <= hx + hw && y >= hy && y <= hy + hh) {
		cursor_state.active = TRUE;
		gtk_widget_queue_draw(widget);
	} else {
		if (cursor_state.active) {
			cursor_state.active = FALSE;
			gtk_widget_queue_draw(widget);
		}
		update_cursor(widget, (gint)x, (gint)y);
	}
}

/* GtkGestureDrag drag-update — handles overlay move (is_dragging) and
 * resize (is_resizing).  Both states are set up by overlay_press_cb.
 * Receives an offset from drag-begin; computes the absolute widget-
 * local position the same way the old motion handler did. */
static void overlay_drag_update_cb(GtkGestureDrag *gesture,
                                   double offset_x, double offset_y,
                                   gpointer data) {
	(void)data;
	if (!histo_state.show_histo) return;
	if (!histo_state.is_dragging && !histo_state.is_resizing) return;
	GtkWidget *widget = gtk_event_controller_get_widget(GTK_EVENT_CONTROLLER(gesture));
	double sx, sy;
	gtk_gesture_drag_get_start_point(gesture, &sx, &sy);
	double x = sx + offset_x;
	double y = sy + offset_y;

	cursor_state.mouse_x = x;
	cursor_state.mouse_y = y;

	if (histo_state.is_dragging) {
		cursor_state.active = FALSE;
		histo_state.x = x - histo_state.drag_offset_x;
		histo_state.y = y - histo_state.drag_offset_y;
		gint ww = gtk_widget_get_width(widget);
		gint wh = gtk_widget_get_height(widget);
		if (histo_state.x < 0) histo_state.x = 0;
		if (histo_state.y < 0) histo_state.y = 0;
		if (histo_state.x + histo_state.width  > ww) histo_state.x = ww - histo_state.width;
		if (histo_state.y + histo_state.height > wh) histo_state.y = wh - histo_state.height;
		gtk_widget_queue_draw(widget);
		return;
	}
	/* is_resizing */
	cursor_state.active = FALSE;
	gint dx = x - histo_state.resize_start_x;
	gint dy = y - histo_state.resize_start_y;
	gint new_w = histo_state.resize_start_width;
	gint new_h = histo_state.resize_start_height;
	gint new_x = histo_state.resize_start_pos_x;
	gint new_y = histo_state.resize_start_pos_y;
	if (histo_state.resize_edge & RESIZE_LEFT)        { new_w -= dx; new_x += dx; }
	else if (histo_state.resize_edge & RESIZE_RIGHT)  { new_w += dx; }
	if (histo_state.resize_edge & RESIZE_TOP)         { new_h -= dy; new_y += dy; }
	else if (histo_state.resize_edge & RESIZE_BOTTOM) { new_h += dy; }
	if (new_w < histo_state.min_width) {
		if (histo_state.resize_edge & RESIZE_LEFT)
			new_x = histo_state.resize_start_pos_x + histo_state.resize_start_width - histo_state.min_width;
		new_w = histo_state.min_width;
	}
	if (new_w > histo_state.max_width) {
		if (histo_state.resize_edge & RESIZE_LEFT)
			new_x = histo_state.resize_start_pos_x + histo_state.resize_start_width - histo_state.max_width;
		new_w = histo_state.max_width;
	}
	if (new_h < histo_state.min_height) {
		if (histo_state.resize_edge & RESIZE_TOP)
			new_y = histo_state.resize_start_pos_y + histo_state.resize_start_height - histo_state.min_height;
		new_h = histo_state.min_height;
	}
	if (new_h > histo_state.max_height) {
		if (histo_state.resize_edge & RESIZE_TOP)
			new_y = histo_state.resize_start_pos_y + histo_state.resize_start_height - histo_state.max_height;
		new_h = histo_state.max_height;
	}
	histo_state.width  = new_w;
	histo_state.height = new_h;
	histo_state.x = new_x;
	histo_state.y = new_y;
	gtk_widget_queue_draw(widget);
}

/* Draw histogram overlay */
/* GTK4: paint helper called from the per-viewport draw_func in image_display.c
 * after the base image draw, replacing the GTK3 connect_after("draw") chain.
 *
 * The cairo context passed in has had `gui.display_matrix` applied (so all
 * the other overlay helpers can draw in image-space).  We reset that to
 * the identity so the histogram overlay lives in widget coordinates —
 * its `histo_state.x/y/width/height` must match the (widget-relative)
 * coordinates the GtkGesture* event controllers report, otherwise:
 *   - the overlay renders at `zoom * width` screen pixels (≈ 50% at
 *     typical zooms), and
 *   - mouse hits against the overlay rectangle never match, breaking
 *     every button / drag / resize interaction. */
void histogram_overlay_paint(GtkWidget *widget, cairo_t *cr) {
	if (!histo_state.show_histo)
		return;

	update_histogram_cache();

	if (!cache.is_valid)
		return;

	/* Auto-position to bottom-left on first draw if widget wasn't allocated during init */
	static gboolean positioned = FALSE;
	if (!positioned) {
		gint widget_height = gtk_widget_get_height(widget);
		if (widget_height > histo_state.height + 40) {
			histo_state.x = 20;
			histo_state.y = widget_height - histo_state.height - 20;
			positioned = TRUE;
		}
	}

	double x = histo_state.x;
	double y = histo_state.y;
	double width = histo_state.width;
	double height = histo_state.height;
	double header_height = histo_state.header_height;

	cairo_save(cr);
	cairo_identity_matrix(cr);  /* paint in widget coords, see header comment */

	/* Draw outer frame with rounded corners */
	double corner_radius = 8.0;
	cairo_new_sub_path(cr);
	cairo_arc(cr, x + corner_radius, y + corner_radius, corner_radius, G_PI, 3 * G_PI / 2);
	cairo_arc(cr, x + width - corner_radius, y + corner_radius, corner_radius, 3 * G_PI / 2, 2 * G_PI);
	cairo_arc(cr, x + width - corner_radius, y + height - corner_radius, corner_radius, 0, G_PI / 2);
	cairo_arc(cr, x + corner_radius, y + height - corner_radius, corner_radius, G_PI / 2, G_PI);
	cairo_close_path(cr);

	cairo_set_source_rgba(cr, 0.1, 0.1, 0.1, histo_state.opacity);
	cairo_fill_preserve(cr);

	cairo_set_source_rgba(cr, 0.5, 0.5, 0.5, histo_state.opacity);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Draw header (drag area) */
	cairo_rectangle(cr, x, y, width, header_height);
	cairo_set_source_rgba(cr, 0.2, 0.2, 0.2, histo_state.opacity);
	cairo_fill(cr);

	/* Draw header separator line */
	cairo_move_to(cr, x, y + header_height);
	cairo_line_to(cr, x + width, y + header_height);
	cairo_set_source_rgba(cr, 0.4, 0.4, 0.4, histo_state.opacity);
	cairo_set_line_width(cr, 1.0);
	cairo_stroke(cr);

	/* Draw "grip" dots in header */
	cairo_set_source_rgba(cr, 0.5, 0.5, 0.5, histo_state.opacity);
	for (int i = 0; i < 3; i++) {
		for (int j = 0; j < 2; j++) {
			double dot_x = x + width/2 - 6 + i * 6;
			double dot_y = y + header_height/2 - 2 + j * 4;
			cairo_arc(cr, dot_x, dot_y, 1.5, 0, 2 * G_PI);
			cairo_fill(cr);
		}
	}

	/* Draw RGB channel toggle buttons (left side) */
	draw_rgb_channel_buttons(cr, x, y);

	/* Draw RGB/K toggle button */
	draw_rgb_k_toggle_button(cr, x, y);

	/* Draw Lin/Log toggle button (right side) */
	draw_log_toggle_button(cr, x, y, width);

	/* Define histogram content area (below header, with space for stats panel) */
	double histo_y = y + header_height;
	double stats_height = 25;  /* Height of statistics panel */
	double histo_height = height - header_height - stats_height;

	/* Clip to histogram content area for cleaner drawing */
	cairo_rectangle(cr, x, histo_y, width, histo_height);
	cairo_clip(cr);

	/* Draw tonal zones background */
	draw_tonal_zones(cr, x, histo_y, width, histo_height);

	/* Draw vertical grid */
	draw_grid(cr, x, histo_y, width, histo_height);

	/* Draw filled histogram curves based on mode */
	if (gfit->naxes[2] == 3) {
		if (histo_state.mode_luminance) {
			/* Luminance mode: show luminance curve */
			draw_filled_channel(cr, x, histo_y, width, histo_height,
			                    cache.histo_lum, cache.max_lum, 0.9, 0.9, 0.6);  /* Yellow-ish for luminance */
		} else {
			/* RGB mode: show enabled channels */
			if (histo_state.show_blue) {
				draw_filled_channel(cr, x, histo_y, width, histo_height,
				                    cache.histo_b, cache.max_b, 0.3, 0.5, 1.0);  /* Blue */
			}
			if (histo_state.show_green) {
				draw_filled_channel(cr, x, histo_y, width, histo_height,
				                    cache.histo_g, cache.max_g, 0.0, 1.0, 0.0);  /* Green */
			}
			if (histo_state.show_red) {
				draw_filled_channel(cr, x, histo_y, width, histo_height,
				                    cache.histo_r, cache.max_r, 1.0, 0.0, 0.0);  /* Red */
			}
		}
	} else {
		/* Mono image: always white/gray */
		draw_filled_channel(cr, x, histo_y, width, histo_height,
		                    cache.histo_r, cache.max_r, 0.8, 0.8, 0.8);
	}

	/* Draw cursor value markers */
	if (!histo_state.mode_luminance && gfit->naxes[2] == 3) {
		/* RGB mode: Draw 3 colored bars */

		/* Red bar */
		if (histo_state.cursor_value_r >= 0.0) {
			double marker_x = x + (histo_state.cursor_value_r * width);

			/* Draw vertical line */
			cairo_set_source_rgba(cr, 1.0, 0.0, 0.0, 0.7);  /* Red */
			cairo_set_line_width(cr, 2.0);
			cairo_move_to(cr, marker_x, histo_y);
			cairo_line_to(cr, marker_x, histo_y + histo_height);
			cairo_stroke(cr);

			/* Draw value label */
			char value_text[32];
			snprintf(value_text, sizeof(value_text), "%.3f", histo_state.cursor_value_r);

			cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
			cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
			cairo_set_font_size(cr, 8.0);

			cairo_text_extents_t extents;
			cairo_text_extents(cr, value_text, &extents);

			double text_x = marker_x - extents.width / 2.0;
			double text_y = histo_y + 15;

			/* Draw background for text */
			cairo_rectangle(cr, text_x - 2, text_y - extents.height - 2, extents.width + 4, extents.height + 4);
			cairo_set_source_rgba(cr, 0.0, 0.0, 0.0, 0.8);
			cairo_fill(cr);

			/* Draw text */
			cairo_set_source_rgba(cr, 1.0, 0.0, 0.0, 1.0);
			cairo_move_to(cr, text_x, text_y);
			cairo_show_text(cr, value_text);
		}

		/* Green bar */
		if (histo_state.cursor_value_g >= 0.0) {
			double marker_x = x + (histo_state.cursor_value_g * width);

			/* Draw vertical line */
			cairo_set_source_rgba(cr, 0.0, 1.0, 0.0, 0.7);  /* Green */
			cairo_set_line_width(cr, 2.0);
			cairo_move_to(cr, marker_x, histo_y);
			cairo_line_to(cr, marker_x, histo_y + histo_height);
			cairo_stroke(cr);

			/* Draw value label */
			char value_text[32];
			snprintf(value_text, sizeof(value_text), "%.3f", histo_state.cursor_value_g);

			cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
			cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
			cairo_set_font_size(cr, 8.0);

			cairo_text_extents_t extents;
			cairo_text_extents(cr, value_text, &extents);

			double text_x = marker_x - extents.width / 2.0;
			double text_y = histo_y + 28;  /* Offset down from red */

			/* Draw background for text */
			cairo_rectangle(cr, text_x - 2, text_y - extents.height - 2, extents.width + 4, extents.height + 4);
			cairo_set_source_rgba(cr, 0.0, 0.0, 0.0, 0.8);
			cairo_fill(cr);

			/* Draw text */
			cairo_set_source_rgba(cr, 0.0, 1.0, 0.0, 1.0);
			cairo_move_to(cr, text_x, text_y);
			cairo_show_text(cr, value_text);
		}

		/* Blue bar */
		if (histo_state.cursor_value_b >= 0.0) {
			double marker_x = x + (histo_state.cursor_value_b * width);

			/* Draw vertical line */
			cairo_set_source_rgba(cr, 0.3, 0.5, 1.0, 0.7);  /* Blue */
			cairo_set_line_width(cr, 2.0);
			cairo_move_to(cr, marker_x, histo_y);
			cairo_line_to(cr, marker_x, histo_y + histo_height);
			cairo_stroke(cr);

			/* Draw value label */
			char value_text[32];
			snprintf(value_text, sizeof(value_text), "%.3f", histo_state.cursor_value_b);

			cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
			cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
			cairo_set_font_size(cr, 8.0);

			cairo_text_extents_t extents;
			cairo_text_extents(cr, value_text, &extents);

			double text_x = marker_x - extents.width / 2.0;
			double text_y = histo_y + 41;  /* Offset down from green */

			/* Draw background for text */
			cairo_rectangle(cr, text_x - 2, text_y - extents.height - 2, extents.width + 4, extents.height + 4);
			cairo_set_source_rgba(cr, 0.0, 0.0, 0.0, 0.8);
			cairo_fill(cr);

			/* Draw text */
			cairo_set_source_rgba(cr, 0.3, 0.5, 1.0, 1.0);
			cairo_move_to(cr, text_x, text_y);
			cairo_show_text(cr, value_text);
		}

	} else {
		/* Luminance mode or mono: Draw single bar */
		if (histo_state.cursor_value_r >= 0.0) {
			double marker_x = x + (histo_state.cursor_value_r * width);

			/* Draw vertical line */
			cairo_set_source_rgba(cr, 1.0, 0.0, 1.0, 0.8);  /* Magenta */
			cairo_set_line_width(cr, 2.0);
			cairo_move_to(cr, marker_x, histo_y);
			cairo_line_to(cr, marker_x, histo_y + histo_height);
			cairo_stroke(cr);

			/* Draw value label */
			char value_text[32];
			snprintf(value_text, sizeof(value_text), "%.3f", histo_state.cursor_value_r);

			cairo_set_source_rgba(cr, 1.0, 1.0, 1.0, 0.95);
			cairo_select_font_face(cr, "Sans", CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD);
			cairo_set_font_size(cr, 9.0);

			cairo_text_extents_t extents;
			cairo_text_extents(cr, value_text, &extents);

			double text_x = marker_x - extents.width / 2.0;
			double text_y = histo_y + 20;

			/* Draw background for text */
			cairo_rectangle(cr, text_x - 2, text_y - extents.height - 2, extents.width + 4, extents.height + 4);
			cairo_set_source_rgba(cr, 0.0, 0.0, 0.0, 0.7);
			cairo_fill(cr);

			/* Draw text */
			cairo_set_source_rgba(cr, 1.0, 0.0, 1.0, 1.0);
			cairo_move_to(cr, text_x, text_y);
			cairo_show_text(cr, value_text);
		}
	}

	/* Reset clip */
	cairo_reset_clip(cr);

	/* Draw statistics panel at bottom */
	draw_statistics(cr, x, y + height - stats_height, width);

	/* Draw clipping indicators */
	draw_clipping_indicators(cr, x, histo_y, width, histo_height);

	/* Draw interactive cursor if active */
	draw_interactive_cursor(cr, x, histo_y, width, histo_height);

	cairo_restore(cr);
}

/* Initialize histogram overlay */
void init_histogram_overlay(void) {
	siril_log_debug("Initializing histogram overlay...\n");

	/* Get all 4 drawing area widgets */
	histo_state.rgb_area = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingareargb"));
	histo_state.r_area = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingarear"));
	histo_state.g_area = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingareag"));
	histo_state.b_area = GTK_WIDGET(gtk_builder_get_object(gui.builder, "drawingareab"));

	histo_state.logarithmic = (com.pref.gui.display_histogram_mode == LOG_DISPLAY);

	/* Log which widgets were found */
	if (!histo_state.rgb_area)
		siril_log_debug("drawingareargb not found\n");
	if (!histo_state.r_area)
		siril_log_debug("drawingarear not found\n");
	if (!histo_state.g_area)
		siril_log_debug("drawingareag not found\n");
	if (!histo_state.b_area)
		siril_log_debug("drawingareab not found\n");

	if (!histo_state.rgb_area && !histo_state.r_area &&
	    !histo_state.g_area && !histo_state.b_area) {
		siril_log_debug("ERROR: Cannot find any drawing area widgets!\n");
		return;
	}

	/* Calculate initial position at bottom-left using first available widget */
	GtkWidget *ref_widget = histo_state.rgb_area ? histo_state.rgb_area :
	                        histo_state.r_area ? histo_state.r_area :
	                        histo_state.g_area ? histo_state.g_area : histo_state.b_area;
	gint widget_height = gtk_widget_get_height(ref_widget);
	if (widget_height > 0) {
		/* Position at bottom-left with margin */
		histo_state.x = 20;
		histo_state.y = widget_height - histo_state.height - 20;
		siril_log_debug("Initial histogram position: %dx%d at (%d,%d)\n",
		                  histo_state.width, histo_state.height,
		                  histo_state.x, histo_state.y);
	} else {
		/* Widget not yet allocated, use default that will be adjusted on first draw */
		histo_state.x = 20;
		histo_state.y = 300;
	}

	/* GTK4 event-controller wiring.  The overlay paints on top of every
	 * gray viewport drawing area via histogram_overlay_paint(); to make
	 * its buttons / drag header / resize edges interactive we attach
	 * three controllers per drawingarea at CAPTURE phase, so any
	 * sequence that lands on the overlay rectangle is handled here and
	 * claimed (gtk_gesture_set_state CLAIMED) before it reaches the
	 * image-interaction gestures wired in image_interactions.c.
	 *
	 *   click  — press/release; sets up is_dragging / is_resizing in
	 *            overlay_press_cb based on what was hit.
	 *   drag   — drag-update for moving / resizing the overlay; the
	 *            macOS-portable channel for motion-while-pressed.
	 *   motion — hover only: interactive cursor + pointer shape over
	 *            the overlay rectangle. */
	GtkWidget *areas[] = { histo_state.rgb_area, histo_state.r_area,
	                       histo_state.g_area, histo_state.b_area };
	for (size_t i = 0; i < G_N_ELEMENTS(areas); i++) {
		if (!areas[i]) continue;
		GtkGesture *click = gtk_gesture_click_new();
		gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(click),
		                              GDK_BUTTON_PRIMARY);
		gtk_event_controller_set_propagation_phase(
		    GTK_EVENT_CONTROLLER(click), GTK_PHASE_CAPTURE);
		g_signal_connect(click, "pressed",  G_CALLBACK(overlay_press_cb),  NULL);
		g_signal_connect(click, "released", G_CALLBACK(overlay_release_cb), NULL);
		gtk_widget_add_controller(areas[i], GTK_EVENT_CONTROLLER(click));

		GtkGesture *drag = gtk_gesture_drag_new();
		gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(drag),
		                              GDK_BUTTON_PRIMARY);
		gtk_event_controller_set_propagation_phase(
		    GTK_EVENT_CONTROLLER(drag), GTK_PHASE_CAPTURE);
		g_signal_connect(drag, "drag-update",
		                 G_CALLBACK(overlay_drag_update_cb), NULL);
		gtk_widget_add_controller(areas[i], GTK_EVENT_CONTROLLER(drag));

		/* Group click + drag so they share sequence state.  Without
		 * this, overlay_press_cb's gtk_gesture_set_state(click,
		 * CLAIMED) leaves drag (in its own default group) in the
		 * inverse DENIED state — and DENIED gestures stop processing
		 * subsequent events, so drag-update never fires.  Grouping
		 * keeps both controllers alive on the same sequence. */
		gtk_gesture_group(click, drag);

		GtkEventController *motion = gtk_event_controller_motion_new();
		gtk_event_controller_set_propagation_phase(
		    motion, GTK_PHASE_CAPTURE);
		g_signal_connect(motion, "motion", G_CALLBACK(overlay_motion_cb), NULL);
		gtk_widget_add_controller(areas[i], motion);
	}

	siril_log_debug("Histogram overlay initialized successfully!\n");
}

void set_histogram_overlay_visible(gboolean visible) {
	histo_state.show_histo = visible;

	/* Trigger redraw on all 4 widgets */
	if (histo_state.rgb_area)
		gtk_widget_queue_draw(histo_state.rgb_area);
	if (histo_state.r_area)
		gtk_widget_queue_draw(histo_state.r_area);
	if (histo_state.g_area)
		gtk_widget_queue_draw(histo_state.g_area);
	if (histo_state.b_area)
		gtk_widget_queue_draw(histo_state.b_area);
}

void update_histogram_display(void) {
	if (!histo_state.show_histo)
		return;

	invalidate_histogram_cache();
	update_histogram_cache();

	/* Trigger redraw on all 4 widgets (only the visible one will actually draw) */
	if (histo_state.rgb_area)
		gtk_widget_queue_draw(histo_state.rgb_area);
	if (histo_state.r_area)
		gtk_widget_queue_draw(histo_state.r_area);
	if (histo_state.g_area)
		gtk_widget_queue_draw(histo_state.g_area);
	if (histo_state.b_area)
		gtk_widget_queue_draw(histo_state.b_area);
}

/* Update cursor value from image coordinates (called on mouse motion).
 *
 * Holds gfit->rwlock as a reader for the duration of the read: a
 * concurrent operation (e.g. Resample) may be rewriting gfit->pdata
 * and updating gfit->rx/ry under the writer lock — without the reader
 * lock we can see new dimensions but a stale pdata pointer, indexing
 * past the buffer end and crashing.
 *
 * The lock is acquired via trylock so a long-running writer (image
 * processing op) doesn't stall the GUI thread.  If we can't grab the
 * reader immediately, skip the cursor read for this motion event; the
 * next one retries.  Keeps the canvas responsive during processing. */
void histogram_update_cursor_value(int x, int y) {
	fits *locked = gfit_reader_trylock();
	if (!locked)
		return;

	/* Re-clamp under the lock against the now-stable dimensions; the
	 * caller's clamp ran without the lock and may have used a torn
	 * (rx, ry) snapshot. */
	if (gfit->rx <= 0 || gfit->ry <= 0) {
		gfit_reader_unlock(locked);
		return;
	}
	if (x < 0) x = 0;
	if (y < 0) y = 0;
	if ((guint)x >= gfit->rx) x = (int)gfit->rx - 1;
	if ((guint)y >= gfit->ry) y = (int)gfit->ry - 1;

	/* Calculate pixel index (y-axis is flipped in image coordinates).
	 * Use size_t so very large images don't overflow int32 arithmetic. */
	const size_t index = (size_t)gfit->rx * ((size_t)gfit->ry - y - 1) + x;

	if (histo_state.mode_luminance && gfit->naxes[2] == 3) {
		/* Luminance mode: calculate weighted average and store in R */
		double value = 0.0;
		if (gfit->type == DATA_USHORT) {
			double r = gfit->pdata[RLAYER][index] / (double)USHRT_MAX;
			double g = gfit->pdata[GLAYER][index] / (double)USHRT_MAX;
			double b = gfit->pdata[BLAYER][index] / (double)USHRT_MAX;
			value = 0.2126 * r + 0.7152 * g + 0.0722 * b;
		} else if (gfit->type == DATA_FLOAT) {
			double r = gfit->fpdata[RLAYER][index];
			double g = gfit->fpdata[GLAYER][index];
			double b = gfit->fpdata[BLAYER][index];
			value = 0.2126 * r + 0.7152 * g + 0.0722 * b;
		}

		/* Clamp to 0-1 range */
		if (value < 0.0) value = 0.0;
		if (value > 1.0) value = 1.0;

		/* Store luminance in R, clear G and B */
		histo_state.cursor_value_r = value;
		histo_state.cursor_value_g = -1.0;
		histo_state.cursor_value_b = -1.0;

	} else if (gfit->naxes[2] == 3) {
		/* RGB mode: read all 3 channels */
		double r = 0.0, g = 0.0, b = 0.0;

		if (gfit->type == DATA_USHORT) {
			r = gfit->pdata[RLAYER][index] / (double)USHRT_MAX;
			g = gfit->pdata[GLAYER][index] / (double)USHRT_MAX;
			b = gfit->pdata[BLAYER][index] / (double)USHRT_MAX;
		} else if (gfit->type == DATA_FLOAT) {
			r = gfit->fpdata[RLAYER][index];
			g = gfit->fpdata[GLAYER][index];
			b = gfit->fpdata[BLAYER][index];
		}

		/* Clamp to 0-1 range */
		if (r < 0.0) r = 0.0;
		if (r > 1.0) r = 1.0;
		if (g < 0.0) g = 0.0;
		if (g > 1.0) g = 1.0;
		if (b < 0.0) b = 0.0;
		if (b > 1.0) b = 1.0;

		/* Store all 3 values */
		histo_state.cursor_value_r = r;
		histo_state.cursor_value_g = g;
		histo_state.cursor_value_b = b;

	} else {
		/* Mono mode: use R channel */
		double value = 0.0;

		if (gfit->type == DATA_USHORT) {
			value = gfit->pdata[RLAYER][index] / (double)USHRT_MAX;
		} else if (gfit->type == DATA_FLOAT) {
			value = gfit->fpdata[RLAYER][index];
		}

		/* Clamp to 0-1 range */
		if (value < 0.0) value = 0.0;
		if (value > 1.0) value = 1.0;

		/* Store in R, clear G and B */
		histo_state.cursor_value_r = value;
		histo_state.cursor_value_g = -1.0;
		histo_state.cursor_value_b = -1.0;
	}

	gfit_reader_unlock(locked);

	/* Redraw histogram to show the marker(s) */
	if (histo_state.rgb_area)
		gtk_widget_queue_draw(histo_state.rgb_area);
	if (histo_state.r_area)
		gtk_widget_queue_draw(histo_state.r_area);
	if (histo_state.g_area)
		gtk_widget_queue_draw(histo_state.g_area);
	if (histo_state.b_area)
		gtk_widget_queue_draw(histo_state.b_area);
}

/* Clear cursor value marker */
void histogram_clear_cursor_value(void) {
	histo_state.cursor_value_r = -1.0;
	histo_state.cursor_value_g = -1.0;
	histo_state.cursor_value_b = -1.0;

	/* Redraw histogram to remove the marker */
	if (histo_state.rgb_area)
		gtk_widget_queue_draw(histo_state.rgb_area);
	if (histo_state.r_area)
		gtk_widget_queue_draw(histo_state.r_area);
	if (histo_state.g_area)
		gtk_widget_queue_draw(histo_state.g_area);
	if (histo_state.b_area)
		gtk_widget_queue_draw(histo_state.b_area);
}