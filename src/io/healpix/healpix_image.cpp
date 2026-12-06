// Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
// Reference site is https://siril.org
// SPDX-License-Identifier: GPL-3.0-or-later

#ifdef HAVE_CONFIG_H
#  include <config.h>
#endif

#include "core/siril.h"
#include "core/siril_log.h"

extern "C" {
#include "io/healpix/healpix_image.h"

// Forward-declare the two helpers we need from algos/siril_wcs.h. Pulling in
// that header would also drag in <wcslib.h>, which conflicts with healpix's
// own typedefs (both define `int64`).
gboolean has_wcs(fits *fit);
void pix2wcs(fits *fit, double pixel_x, double pixel_y, double *world_x, double *world_y);
int wcs2pix(fits *fit, double ra, double dec, double *x, double *y);
}

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <mutex>
#include <string>
#include <vector>

#include <healpix_base.h>
#include <pointing.h>
#include <rangeset.h>
#include <vec3.h>

#ifndef G_PI
#define G_PI 3.14159265358979323846
#endif

namespace {

constexpr int LEVEL_LOW = 1;   // Nside = 2
constexpr int LEVEL_HIGH = 8;  // Nside = 256

// Convert RA/Dec in degrees to a healpix pointing (theta=colatitude, phi=longitude in radians).
pointing radec_to_pointing(double ra_deg, double dec_deg) {
    const double deg2rad = G_PI / 180.0;
    double theta = (90.0 - dec_deg) * deg2rad;
    double phi = ra_deg * deg2rad;
    while (phi < 0.0) phi += 2.0 * G_PI;
    while (phi >= 2.0 * G_PI) phi -= 2.0 * G_PI;
    if (theta < 0.0) theta = 0.0;
    if (theta > G_PI) theta = G_PI;
    return pointing(theta, phi);
}

// Projects the image footprint (its four corners) to the sky and queries the
// NESTED pixels at LEVEL_LOW and LEVEL_HIGH overlapping it. Errors are logged.
bool query_image_healpixels(fits *fit, std::vector<int> &low_pixels,
                            std::vector<int> &high_pixels) {
    if (!fit) {
        siril_log_error(_("No image loaded\n"));
        return false;
    }
    if (!has_wcs(fit)) {
        siril_log_error(_("This command only works on plate solved images\n"));
        return false;
    }

    const double w = static_cast<double>(fit->rx);
    const double h = static_cast<double>(fit->ry);
    if (w <= 0.0 || h <= 0.0) {
        siril_log_error(_("Image has no usable dimensions\n"));
        return false;
    }

    // Four corner pixel centres traversed counter-clockwise in pixel space.
    // pix2wcs applies SIP distortion if present.
    const double px[4] = { 0.0,      w - 1.0, w - 1.0, 0.0     };
    const double py[4] = { 0.0,      0.0,     h - 1.0, h - 1.0 };

    std::vector<pointing> vertices;
    vertices.reserve(4);
    for (int i = 0; i < 4; ++i) {
        double ra = 0.0, dec = 0.0;
        pix2wcs(fit, px[i], py[i], &ra, &dec);
        if (std::isnan(ra) || std::isnan(dec)) {
            siril_log_error(_("Failed to project image corner (%.0f, %.0f) to world coordinates\n"),
                            px[i], py[i]);
            return false;
        }
        vertices.push_back(radec_to_pointing(ra, dec));
    }

    try {
        T_Healpix_Base<int> base_low(LEVEL_LOW, NEST);
        T_Healpix_Base<int> base_high(LEVEL_HIGH, NEST);

        rangeset<int> set_low, set_high;
        // fact=4 is the typical conservative choice for inclusive polygon queries
        // in the NESTED scheme (must be a power of two).
        base_low.query_polygon_inclusive(vertices, set_low, 4);
        base_high.query_polygon_inclusive(vertices, set_high, 4);
        set_low.toVector(low_pixels);
        set_high.toVector(high_pixels);
    } catch (const std::exception &e) {
        siril_log_error(_("HEALPix query failed: %s\n"), e.what());
        return false;
    }
    return true;
}

// Overlay state. Written by the command (possibly from a script thread) and
// read by the GUI drawing code: guarded by overlay_mutex, which callers of
// healpix_overlay_get_cells() hold through healpix_overlay_lock().
struct overlay_cell_store {
    std::vector<double> x, y;
};

std::mutex overlay_mutex;
std::vector<overlay_cell_store> overlay_points;
std::vector<healpix_overlay_cell> overlay_cells;
bool overlay_active = false;

// Safety limit: beyond this the overlay would be an unreadable mesh and slow
// to redraw (a level 8 pixel covers about 0.05 square degrees).
constexpr size_t OVERLAY_MAX_CELLS = 20000;
// Points per pixel edge, so that the drawn boundaries follow the curvature of
// the HEALPix edges and the image distortion.
constexpr size_t OVERLAY_EDGE_STEP = 4;

} // namespace

extern "C" int log_image_healpixels(fits *fit) {
    std::vector<int> low_pixels;
    std::vector<int> high_pixels;
    if (!query_image_healpixels(fit, low_pixels, high_pixels))
        return 1;

    // In NESTED ordering, the level-1 parent of a level-N pixel is obtained by
    // shifting right by 2 * (N - 1) bits.
    const int shift = 2 * (LEVEL_HIGH - LEVEL_LOW);
    std::map<int, std::vector<int>> grouped;
    for (int p : high_pixels)
        grouped[p >> shift].push_back(p);

    // Ensure every level-1 pixel from the level-1 query is shown, even if its
    // group of level-8 children is empty (rare, but possible for very small
    // footprints when the two inclusive queries disagree at the margins).
    for (int p : low_pixels)
        grouped.emplace(p, std::vector<int>());

    siril_log_message(_("HEALPix coverage for image footprint (NESTED ordering)\n"));
    siril_log_message(_("Level 1 (Nside=2): %u pixel(s); level 8 (Nside=256): %u pixel(s)\n"),
                      (unsigned) grouped.size(), (unsigned) high_pixels.size());

    for (const auto &kv : grouped) {
        int parent = kv.first;
        const std::vector<int> &children = kv.second;
        siril_log_message(_("  Level 1 pixel %d (%u level 8 children):\n"),
                          parent, (unsigned) children.size());
        const size_t per_line = 8;
        for (size_t i = 0; i < children.size(); i += per_line) {
            std::string line = "    ";
            for (size_t j = i; j < std::min(i + per_line, children.size()); ++j) {
                char buf[32];
                snprintf(buf, sizeof(buf), "%d", children[j]);
                if (j > i) line += ", ";
                line += buf;
            }
            line += "\n";
            siril_log_message("%s", line.c_str());
        }
    }

    return 0;
}

extern "C" int healpix_overlay_build(fits *fit) {
    std::vector<int> low_pixels;
    std::vector<int> high_pixels;
    if (!query_image_healpixels(fit, low_pixels, high_pixels))
        return 1;

    if (high_pixels.size() > OVERLAY_MAX_CELLS) {
        siril_log_error(_("The image covers %u level 8 HEALPix pixels, too many to "
                          "draw (the limit is %u)\n"),
                        (unsigned) high_pixels.size(), (unsigned) OVERLAY_MAX_CELLS);
        return 1;
    }

    const int shift = 2 * (LEVEL_HIGH - LEVEL_LOW);
    const double ry = static_cast<double>(fit->ry);

    std::vector<overlay_cell_store> points;
    std::vector<healpix_overlay_cell> cells;
    points.reserve(high_pixels.size());
    cells.reserve(high_pixels.size());

    // wcs2pix returns 0 inside the image, 10 for a valid projection outside it,
    // and other values when the point cannot be projected at all.
    auto project = [fit, ry](const pointing &pt, double &x, double &y) -> bool {
        double ra = pt.phi * (180.0 / G_PI);
        double dec = 90.0 - pt.theta * (180.0 / G_PI);
        double fx, fy;
        int status = wcs2pix(fit, ra, dec, &fx, &fy);
        if (status != 0 && status != 10)
            return false;
        if (std::isnan(fx) || std::isnan(fy))
            return false;
        // convert to display coordinates (y axis pointing down)
        x = fx;
        y = ry - fy;
        return true;
    };

    try {
        T_Healpix_Base<int> base_high(LEVEL_HIGH, NEST);
        std::vector<vec3> boundary;
        for (int pix : high_pixels) {
            base_high.boundaries(pix, OVERLAY_EDGE_STEP, boundary);
            overlay_cell_store store;
            store.x.reserve(boundary.size());
            store.y.reserve(boundary.size());
            bool ok = true;
            double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300;
            for (const vec3 &v : boundary) {
                double x, y;
                if (!project(pointing(v), x, y)) {
                    ok = false;
                    break;
                }
                store.x.push_back(x);
                store.y.push_back(y);
                xmin = std::min(xmin, x);
                xmax = std::max(xmax, x);
                ymin = std::min(ymin, y);
                ymax = std::max(ymax, y);
            }
            double cx, cy;
            if (!ok || !project(base_high.pix2ang(pix), cx, cy))
                continue;

            healpix_overlay_cell cell;
            cell.parent = pix >> shift;
            cell.pix = pix;
            cell.npts = static_cast<int>(store.x.size());
            cell.x = nullptr;
            cell.y = nullptr;
            cell.cx = cx;
            cell.cy = cy;
            cell.size = std::min(xmax - xmin, ymax - ymin);
            points.push_back(std::move(store));
            cells.push_back(cell);
        }
    } catch (const std::exception &e) {
        siril_log_error(_("HEALPix query failed: %s\n"), e.what());
        return 1;
    }

    // The point vectors are final now: let the cells point into them.
    for (size_t i = 0; i < cells.size(); ++i) {
        cells[i].x = points[i].x.data();
        cells[i].y = points[i].y.data();
    }

    std::map<int, int> parents;
    for (const auto &c : cells)
        parents[c.parent]++;
    const size_t ncells = cells.size();

    {
        std::lock_guard<std::mutex> lock(overlay_mutex);
        overlay_points.swap(points);
        overlay_cells.swap(cells);
        overlay_active = true;
    }

    siril_log_message(_("HEALPix overlay: %u level 8 pixel(s) in %u level 1 pixel(s)\n"),
                      (unsigned) ncells, (unsigned) parents.size());
    return 0;
}

extern "C" void healpix_overlay_clear(void) {
    std::vector<overlay_cell_store> points;
    std::vector<healpix_overlay_cell> cells;
    std::lock_guard<std::mutex> lock(overlay_mutex);
    overlay_points.swap(points);
    overlay_cells.swap(cells);
    overlay_active = false;
}

extern "C" gboolean healpix_overlay_is_active(void) {
    std::lock_guard<std::mutex> lock(overlay_mutex);
    return overlay_active ? TRUE : FALSE;
}

extern "C" void healpix_overlay_lock(void) {
    overlay_mutex.lock();
}

extern "C" void healpix_overlay_unlock(void) {
    overlay_mutex.unlock();
}

extern "C" size_t healpix_overlay_get_cells(const healpix_overlay_cell **cells) {
    if (cells)
        *cells = overlay_cells.empty() ? nullptr : overlay_cells.data();
    return overlay_cells.size();
}
