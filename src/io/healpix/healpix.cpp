// Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
// Copyright (C) 2012-2026 team free-astro (see more in AUTHORS file)
// Reference site is https://siril.org
// SPDX-License-Identifier: GPL-3.0-or-later

#ifdef HAVE_CONFIG_H
#  include <config.h>
#endif
#ifdef HAVE_LIBCURL
#include <curl/curl.h> // needs to be included before siril.h for Windows
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <utility>
#include <vector>

#include <glib/gstdio.h>
#include <healpix_base.h>
#include <pointing.h>

#include "core/siril.h"
#include "core/siril_log.h"
#include "core/siril_networking.h"
#include "io/healpix/fluxcache.h"
#include "io/healpix/healpix_cat.h"
#include "io/healpix/xp_continuous.h"
#include "io/local_catalogues.h"
#include "io/siril_catalogues.h"
#ifndef G_PI
#define G_PI 3.14159265358979323846  /* pi */
#endif

//#define HEALPIX_DEBUG

#define ZENODO_GAIA_XPSAMP_RECORD_ID "YOUR_RECORD_ID_HERE"

/* SPCC mirror state, owned by algos/photometric_cc.c */
extern "C" {
    gchar **spcc_get_kind_mirrors(siril_cat_index kind);
    gchar *spcc_get_current_mirror(siril_cat_index kind);
    void spcc_set_current_mirror(siril_cat_index kind, const gchar *mirror);
}

// RAII handle for a C FILE* opened through g_fopen(). Unlike std::ifstream /
// std::ofstream / std::filesystem::path, g_fopen() correctly handles UTF-8
// paths that contain non-ASCII characters on Windows (it converts to UTF-16
// and uses the wide CRT, instead of mis-decoding the bytes in the legacy ANSI
// code page). All catalogue/cache file I/O in this file must go through it so
// that SPCC works for users whose data dir contains national characters.
using SirilFilePtr = std::unique_ptr<FILE, int(*)(FILE*)>;
static SirilFilePtr siril_fopen_utf8(const std::string& path, const char* mode) {
    return SirilFilePtr(g_fopen(path.c_str(), mode), fclose);
}

// 64-bit fseek/ftell: offsets into the catalogue files can exceed 2 GB, but
// plain fseek()/ftell() take a 32-bit long on Windows. (std::ifstream::seekg
// used a 64-bit std::streamoff, so we must preserve that here.)
static int siril_fseek64(FILE* f, gint64 offset, int whence) {
#if defined(_WIN32)
    return _fseeki64(f, offset, whence);
#elif defined(__GLIBC__) || defined(__gnu_hurd__)
    return fseeko64(f, offset, whence);
#else
    return fseeko(f, (off_t)offset, whence);
#endif
}

static gint64 siril_ftell64(FILE* f) {
#if defined(_WIN32)
    return _ftelli64(f);
#elif defined(__GLIBC__) || defined(__gnu_hurd__)
    return ftello64(f);
#else
    return (gint64)ftello(f);
#endif
}

// Enum for Gaia version designator
enum class GaiaVersion {
    DR1 = 0,
    DR2 = 1,
    EDR3 = 2,
    DR3 = 3,
    DR4 = 4,
    DR5 = 5
};

// Reference epoch of the positions published by each Gaia data release, as a
// Julian Date (Julian epochs: JD = 2451545.0 + (epoch - 2000.0) * 365.25).
// Siril catalogues store positions at the native epoch of the release they
// were built from, so this is what proper motions must be propagated from.
// Returns 0.0 for a release whose epoch is not known yet.
static double gaia_version_to_epoch(uint8_t gaia_version) {
    double year;
    switch (static_cast<GaiaVersion>(gaia_version)) {
        case GaiaVersion::DR1:  year = 2015.0; break;
        case GaiaVersion::DR2:  year = 2015.5; break;
        case GaiaVersion::EDR3:
        case GaiaVersion::DR3:  year = 2016.0; break;
        case GaiaVersion::DR4:  year = 2017.5; break;
        default:
            siril_log_warning(_("Unknown reference epoch for Gaia data release designator %u, "
                                "assuming the default catalogue epoch\n"), gaia_version);
            return 0.0;
    }
    return 2451545.0 + (year - 2000.0) * 365.25;
}

// Enum for Catalogue Type
enum class CatalogueType {
    Cat_None = 0,
    Astrometric = 1,
    Photometric_XP_Sampled = 2,
    Photometric_XP_Continuous = 3
};

static_assert(XPCTS_GAIA_VERSION == (int) GaiaVersion::DR4,
              "xp_continuous records and design matrices are Gaia DR4 specific");

// xp_continuous records hold coefficients in a release-specific basis, with a
// release-specific record layout (DR4: 51 BP + 55 RP coefficients). Only the
// release the baked design matrices were built for can be decoded; anything
// else would be misparsed silently, so reject it.
static bool xp_cat_release_supported(uint8_t cat_type, uint8_t gaia_version, const char *where) {
    if (cat_type != (uint8_t) CatalogueType::Photometric_XP_Continuous ||
            gaia_version == XPCTS_GAIA_VERSION)
        return true;
    siril_log_error(_("Error: xp_continuous catalogue at %s was built from Gaia data release "
                      "designator %u, but only Gaia DR4 (designator %d) is supported.\n"),
                    where, gaia_version, XPCTS_GAIA_VERSION);
    return false;
}

// Gaia release a remote catalogue of the given kind must hold: the only
// release Siril publishes (and, for xp_continuous, can decode) for that kind.
static uint8_t expected_gaia_release(uint8_t cat_type) {
    return cat_type == (uint8_t) CatalogueType::Photometric_XP_Continuous
        ? (uint8_t) XPCTS_GAIA_VERSION : (uint8_t) GaiaVersion::DR3;
}

// Catalogue file names are
//   siril_cat<chunk level>[_dr<N>]_healpix<level>_<type>_<chunk id>.dat
// The _dr<N> release element is used from Gaia DR4 onwards, so that catalogues
// built from different releases (whose record layouts may differ) never share
// a name. Its absence means DR3, so the DR3 files keep the names that older
// versions of Siril look for. It is a naming convention only: the release a
// file holds is always read from its header.
static std::string gaia_release_name_element(uint8_t gaia_version) {
    if (gaia_version <= (uint8_t) GaiaVersion::DR3)
        return "";
    return "_dr" + std::to_string(gaia_version);
}

static std::string cat_chunk_filename(unsigned chunk_level, const std::string& release_element,
                                      unsigned healpix_level, const char *type_tag, int chunk_id) {
    return "siril_cat" + std::to_string(chunk_level) + release_element + "_healpix"
        + std::to_string(healpix_level) + "_" + type_tag + "_" + std::to_string(chunk_id) + ".dat";
}

// Struct for the Healpix catalogue header
#pragma pack(push, 1)  // Ensure no padding between members
typedef struct HealpixCatHeader {
   char title[48];          // 48 bytes: Catalogue title
   uint8_t  gaia_version;   // 1 byte: Gaia version designator
   uint8_t  healpix_level;      // 1 byte: Healpix indexing level N
   uint8_t  cat_type;     // 1 byte: Catalogue type
   uint8_t  chunked;            // 1 byte to indicate whether the catalogue is chunked or not. Zero = monolithic, non-zero = chunked
   uint8_t  chunk_level;        // for chunked catalogues, the Healpix level it waas chunked at
   uint32_t chunk_healpix;     // for chunked catalogues, the chunk-level healpixel covered by this file
   uint32_t chunk_first_healpixel; // for chunked catalogues, the index-level healpixel number of the first healpixel in the catalogue
   uint32_t chunk_last_healpixel; // for chunked catalogues, the index-level healpixel number of the last healpixel in the catalogue
   uint8_t  spare[63]; // 63 bytes reserved for future use
} HealpixCatHeader;
#pragma pack(pop)

// Structure to represent a range of consecutive source IDs
struct HealPixelRange {
    uint64_t start_id;
    uint64_t end_id;
};

// This function creates a range of consecutive HEALpixels: we can scan these
// continuously in the file, rather than doing a binary search for the start of
// each HEALpixel in the range. It is used for both astrometric and photometric
// catalogues.

static std::vector<HealPixelRange> create_healpixel_ranges(const std::vector<int>& pixels) {
    std::vector<HealPixelRange> ranges;
    if (pixels.empty()) {
        return ranges;
    }

    HealPixelRange current_range{
        static_cast<uint64_t>(pixels[0]),
        static_cast<uint64_t>(pixels[0])
    };

    for (size_t i = 1; i < pixels.size(); ++i) {
        uint64_t next_pixel = static_cast<uint64_t>(pixels[i]);
        if (next_pixel == current_range.end_id + 1) {
            // Extend current range
            current_range.end_id = next_pixel;
        } else {
            // Start new range
            ranges.push_back(current_range);
            current_range = HealPixelRange{next_pixel, next_pixel};
        }
    }
    // Add last range
    ranges.push_back(current_range);
    return ranges;
}

// This function queries a catalogue of packed EntryType objects (the template allows
// use of SourceEntryAstro or SourceEntryXPsamp) for different uses. The catalogue MUST
// be sorted by source_id otherwise the method will fail. Each entry that matches the
// vector of source_id ranges is added to the result vector. Additional filtering (e.g.
// on magnitude) can be done by the caller.

template<typename EntryType>
static std::vector<EntryType> query_catalog(const std::string& filename, std::vector<HealPixelRange>& healpixel_ranges, const HealpixCatHeader& header) {
    constexpr size_t HEADER_SIZE = 128; // Fixed header size in bytes
    std::vector<EntryType> results;
    uint32_t nside = 1 << header.healpix_level; // Calculate NSIDE as 2^level
    uint32_t n_healpixels = 12 * nside * nside; // Total number of Healpixels

    if (header.chunked) {
        uint32_t nside_chunks = 1 << header.chunk_level;
        uint32_t n_chunks = 12 * nside_chunks * nside_chunks;
        n_healpixels /= n_chunks;
        for (auto& range : healpixel_ranges) {
            range.start_id -= header.chunk_first_healpixel;
            range.end_id -= header.chunk_first_healpixel;
        }
    }

    size_t INDEX_SIZE = (n_healpixels) * sizeof(uint32_t);

    // Open the catalog file in binary mode (g_fopen handles non-ASCII UTF-8 paths on Windows)
    SirilFilePtr file = siril_fopen_utf8(filename, "rb");
    if (!file) {
        siril_log_error(_("Failed to open file: %s\n"), filename.c_str());
        return results;
    }
    FILE* fp = file.get();
    // The offsets read from the index are checked against the file size below,
    // so that a corrupted index cannot make us request an absurd allocation
    if (siril_fseek64(fp, 0, SEEK_END) != 0) {
        siril_log_error(_("Failed to open file: %s\n"), filename.c_str());
        return results;
    }
    const gint64 file_size_signed = siril_ftell64(fp);
    if (file_size_signed < 0) {
        siril_log_error(_("Failed to open file: %s\n"), filename.c_str());
        return results;
    }
    const size_t file_size = (size_t) file_size_signed;
    bool read_error = false;

    // Function to read a single index entry at a specific position
    auto read_index_entry = [fp, &results, &read_error](uint32_t healpixel_id) -> uint32_t {
        uint32_t index_value;
        gint64 pos = (gint64)HEADER_SIZE + (gint64)healpixel_id * sizeof(uint32_t);
        if (siril_fseek64(fp, pos, SEEK_SET) != 0 ||
                fread(&index_value, sizeof(uint32_t), 1, fp) != 1) {
            siril_log_error(_("Failed to read catalog index entry.\n"));
            results.clear();
            read_error = true;
            return 0;
        }
        return index_value;
    };

    // Process each range
    for (const auto& range : healpixel_ranges) {
        uint32_t start_healpixel = range.start_id;
        uint32_t end_healpixel = range.end_id;

        if (start_healpixel >= n_healpixels || end_healpixel >= n_healpixels) {
            siril_log_error(_("ID range exceeds catalog bounds.\n"));
            results.clear();
            return results;
        }

        // Read the index entries, using previous healpixel's value for start
        uint32_t start_offset = (start_healpixel == 0) ? 0 : read_index_entry(start_healpixel - 1);
        if (start_healpixel != 0 && read_error) {
            results.clear();
            return results;
        }

        uint32_t end_offset = read_index_entry(end_healpixel);
        if (read_error) {
            results.clear();
            return results;
        }

        // Calculate position in the data section
        size_t data_start_pos = HEADER_SIZE + INDEX_SIZE + start_offset * sizeof(EntryType);

        // Read the required data entries
        size_t num_records = (end_offset > start_offset) ? end_offset - start_offset : 0;
        if (end_offset < start_offset ||
                data_start_pos + num_records * sizeof(EntryType) > file_size) {
            siril_log_error(_("Catalogue index is corrupted: %s\n"), filename.c_str());
            results.clear();
            return results;
        }
        std::vector<EntryType> buffer(num_records);

        if (siril_fseek64(fp, (gint64)data_start_pos, SEEK_SET) != 0 ||
                fread(buffer.data(), sizeof(EntryType), num_records, fp) != num_records) {
            siril_log_error(_("Failed to read data entries.\n"));
            results.clear();
            return results;
        }

        // Move entries to results vector
        results.insert(results.end(), buffer.begin(), buffer.end());
    }

    return results;
}

static bool header_compatible(HealpixCatHeader& a, HealpixCatHeader& b) {
    bool same_version = a.gaia_version == b.gaia_version;
    bool same_chunk_level = a.chunk_level == b.chunk_level;
    bool same_index_level = a.healpix_level == b.healpix_level;
    return same_version && same_chunk_level && same_index_level;
}

// The catalogues we distribute are indexed at Healpix level 8. Anything much
// larger is not a Siril catalogue: the index alone would be several GB. The
// limit mostly matters because an out-of-range level makes T_Healpix_Base throw
// a PlanckError, which, escaping through the extern "C" boundary, terminates
// Siril.
#define MAX_HEALPIX_CAT_LEVEL 13

// Sanity check on a header read from a file (or downloaded from a mirror): it
// tells apart a real catalogue from a truncated download, an error page or a
// file that simply isn't a Siril Healpix catalogue at all. Only clearly invalid
// values are rejected, so that catalogues built with other parameters than the
// ones we distribute still work.
static bool healpix_cat_header_is_valid(const HealpixCatHeader& header) {
    if (header.healpix_level < 1 || header.healpix_level > MAX_HEALPIX_CAT_LEVEL)
        return false;
    if (header.gaia_version > (uint8_t) GaiaVersion::DR5)
        return false;
    if (header.cat_type > (uint8_t) CatalogueType::Photometric_XP_Continuous)
        return false;
    if (header.chunked && header.chunk_level > header.healpix_level)
        return false;
    return true;
}

// Function to read the Healpix catalogue header. If quiet is true, an invalid
// header is reported through error_status only: this is used by the catalogue
// availability checks, which are called often and must not spam the log.
static HealpixCatHeader read_healpix_cat_header(const std::string& filename, int* error_status, bool quiet = false) {
    HealpixCatHeader header{};

    // Initialize error status
    if (error_status) {
        *error_status = 0;
    }

    // Open file in binary mode (g_fopen handles non-ASCII UTF-8 paths on Windows)
    SirilFilePtr file = siril_fopen_utf8(filename, "rb");
    if (!file) {
        if (error_status) {
            *error_status = -1; // File open error
        }
        return header;
    }

    // Read the header
    if (fread(&header, sizeof(header), 1, file.get()) != 1) {
        if (error_status)
            *error_status = READ_ERROR;
        return {};
    }

    if (!healpix_cat_header_is_valid(header)) {
        if (!quiet)
            siril_log_error(_("Error: %s is not a valid Siril Healpix catalogue file, "
                        "or it is corrupted. Check the catalogue paths in Preferences "
                        "and that the file downloaded completely.\n"), filename.c_str());
        if (error_status)
            *error_status = -4; // Invalid header
        return {}; // don't hand back a header nothing can be done with
    }

    return header;
}

#ifdef HAVE_LIBCURL
static HealpixCatHeader read_healpix_cat_header_http_with_curl(CURL* curl, const std::string& url, int* error_status) {
    if (error_status) *error_status = 0;

    // Setup Cache Path
    std::string tempdir = FluxCache::get_or_create_cache_dir();
    std::string filename = url.substr(url.find_last_of("/\\") + 1);
    gchar *cache_path_c = g_build_filename(tempdir.c_str(), (filename + ".header").c_str(), NULL);
    std::string cache_path(cache_path_c);
    g_free(cache_path_c);

    const size_t HEADER_SIZE = 128;

    bool cache_exists = false;

    // Validate the cache file
    GStatBuf st;
    if (g_stat(cache_path.c_str(), &st) == 0) {
        if ((size_t) st.st_size == HEADER_SIZE) {
            cache_exists = true;
        } else {
            siril_log_warning(_("Cache file %s is corrupted or incomplete. Deleting...\n"), cache_path.c_str());
            g_remove(cache_path.c_str());
        }
    }

    // Download if it doesn't exist
    if (!cache_exists) {
        siril_log_debug(_("Fetching header to cache: %s\n"), filename.c_str());

        gsize response_length;
        int error;
        char* buffer = fetch_url_range_with_curl((void*)curl, url.c_str(), 0, HEADER_SIZE, &response_length, &error, FALSE);

        if (error || !buffer || response_length < HEADER_SIZE) {
            if (error_status) *error_status = -1;
            free(buffer);
            return {}; // Return empty header
        }

        // Save to disk
        SirilFilePtr out = siril_fopen_utf8(cache_path, "wb");
        if (out) {
            fwrite(buffer, 1, HEADER_SIZE, out.get());
        }
        free(buffer);
    }

    HealpixCatHeader header = read_healpix_cat_header(cache_path, error_status);
    if (error_status && *error_status) {
        // the cached header is unusable (truncated download, error page from the
        // mirror...): drop it so that the next attempt fetches it again
        g_remove(cache_path.c_str());
    }
    return header;
}

template<typename EntryType>

static std::optional<std::vector<EntryType>> query_catalog_http_with_curl(CURL* curl,
                                                  const std::string& base_url,
                                                  const std::string& filename,
                                                  std::vector<HealPixelRange>& healpixel_ranges,
                                                  const HealpixCatHeader& header,
                                                  const char *type_tag) {
    constexpr size_t HEADER_SIZE = 128;
    std::vector<EntryType> results;
    uint32_t nside = 1 << header.healpix_level;
    uint32_t n_healpixels = 12 * nside * nside;

    // Do not mutate caller-owned ranges when converting to chunk-local IDs
    std::vector<HealPixelRange> local_ranges = healpixel_ranges;

    // Convert to chunk local range IDs if necessary
    if (header.chunked) {
        uint32_t nside_chunks = 1 << header.chunk_level;
        uint32_t n_chunks = 12 * nside_chunks * nside_chunks;
        n_healpixels /= n_chunks;

        for (auto& range : local_ranges) {
            range.start_id -= header.chunk_first_healpixel;
            range.end_id -= header.chunk_first_healpixel;
        }
    }

    size_t INDEX_SIZE = n_healpixels * sizeof(uint32_t);
    std::string full_url = base_url + "/" + filename;

    std::string tempdir = FluxCache::get_or_create_cache_dir();
    gchar *cache_path_c = g_build_filename(tempdir.c_str(), (filename + ".index").c_str(), NULL);
    std::string cache_path(cache_path_c);
    g_free(cache_path_c);

    // Load or download index
    std::vector<uint32_t> full_index(n_healpixels);

    bool cache_exists = false;
    GStatBuf st;
    if (g_stat(cache_path.c_str(), &st) == 0) {
        // Check if the size on disk matches our expected index size
        if ((size_t) st.st_size == INDEX_SIZE) {
            cache_exists = true;
        } else {
            siril_log_warning(_("Cache file %s is corrupted or incomplete. Deleting...\n"), cache_path.c_str());
            g_remove(cache_path.c_str());
        }
    }

    // Ensure cache exists; if not, fetch and create it
    if (!cache_exists) {
        siril_log_debug(_("Fetching index to cache\n"));

        gsize response_length;
        int error;

        char* buffer = fetch_url_range_with_curl(
            (void*)curl,
            full_url.c_str(),
            HEADER_SIZE,          // offset
            INDEX_SIZE,           // length
            &response_length,
            &error,
            FALSE
        );

        if (error || !buffer || response_length != INDEX_SIZE) {
            siril_log_error(_("Failed to download index via HTTP\n"));
            free(buffer);
            return std::nullopt;
        }

        // Write buffer to cache file
        SirilFilePtr out = siril_fopen_utf8(cache_path, "wb");
        if (!out) {
            siril_log_error(_("Failed to write index cache file\n"));
            free(buffer);
            return std::nullopt;
        }

        fwrite(buffer, 1, INDEX_SIZE, out.get());
        out.reset();
        free(buffer);
    }

    // At this point, the cache file is guaranteed to exist.
    siril_log_debug(_("Loading index from cache\n"));

    SirilFilePtr in = siril_fopen_utf8(cache_path, "rb");
    if (!in) {
        siril_log_error(_("Failed to read index cache file\n"));
        return std::nullopt;
    }

    if (fread(full_index.data(), 1, INDEX_SIZE, in.get()) != INDEX_SIZE) {
        siril_log_error(_("Failed to read index cache file\n"));
        return std::nullopt;
    }

    // Process each healpixel range
    for (const auto& range : local_ranges) {
        uint32_t start_healpixel = range.start_id;
        uint32_t end_healpixel = range.end_id;

        if (start_healpixel >= n_healpixels || end_healpixel >= n_healpixels) {
            siril_log_error(_("ID range exceeds catalog bounds.\n"));
            results.clear();
            return std::nullopt;
        }

        // Index lookup from cached index
        uint32_t index_start = (start_healpixel == 0) ? 0 : full_index[start_healpixel - 1];
        uint32_t index_end   = full_index[end_healpixel];

        // The index values come from a downloaded (potentially malicious or
        // MITM'd) index file: guard against underflow of the unsigned
        // subtraction, which would otherwise yield a ~4-billion record count.
        if (index_end < index_start) {
            siril_log_error(_("Catalog index is corrupt (non-monotonic offsets)\n"));
            results.clear();
            return std::nullopt;
        }
        size_t num_records = index_end - index_start;
	char* data_buffer = nullptr;

	// Only fetch via HTTP if there's something to fetch
	if (num_records > 0) {

            size_t data_start_pos =
                HEADER_SIZE + INDEX_SIZE + index_start * sizeof(EntryType);

            size_t data_length = num_records * sizeof(EntryType);

            // Fetch data entries via HTTP
            gsize data_response_length;
            int data_error;

            siril_log_debug(_("Fetching range %zu - %zu\n"), data_start_pos, data_length);
            data_buffer = fetch_url_range_with_curl(
                (void*)curl,
                full_url.c_str(),
                data_start_pos,
                data_length,
                &data_response_length,
                &data_error,
                FALSE
            );

            if (data_error || !data_buffer) {
                siril_log_error(_("Failed to read data entries via HTTP\n"));
                free(data_buffer);
                results.clear();
                return std::nullopt;
            }

            // The server controls how many bytes it actually returns for the
            // requested byte range. Require an exact match with the amount we
            // sized the destination vector for, otherwise the memcpy below
            // would overflow the heap (mirrors the index-fetch length check).
            if (data_response_length != data_length) {
                siril_log_error(_("Catalog data response size mismatch\n"));
                free(data_buffer);
                results.clear();
                return std::nullopt;
            }

           std::vector<EntryType> buffer(num_records);
           memcpy(buffer.data(), data_buffer, data_response_length);
           results.insert(results.end(), buffer.begin(), buffer.end());
	}

	// Get our data cache regardless. We always want to write a cache entry even if there's no data
	auto cache = FluxCache::getCache(header.chunk_level, header.healpix_level, header.chunk_healpix, type_tag,
	                                 gaia_release_name_element(header.gaia_version));
        std::vector<FluxCache::CacheSegment> segments;

	// Unfortunately, the binary data does not contain the healpix id so we need process it
	// to split it into healpixel chunks before we pass to the cache
        uint32_t range_base_record = (range.start_id == 0) ? 0 : full_index[range.start_id - 1];
        for (uint32_t local_hp = range.start_id; local_hp <= range.end_id; ++local_hp) {
            // Get the offsets from the local index
            uint32_t p_start = (local_hp == 0) ? 0 : full_index[local_hp - 1];
            uint32_t p_end   = full_index[local_hp];
            uint32_t count   = p_end - p_start;

            // Convert local_hp to global_hp if the file is chunked
            uint32_t global_hp = local_hp;
            if (header.chunked) {
                global_hp += header.chunk_first_healpixel;
            }

            // The per-healpixel offsets come from the downloaded index and must
            // be monotonic and within the fetched data buffer; otherwise the
            // unsigned subtractions underflow and produce an out-of-bounds
            // pointer/length handed to the cache.
            if (count > 0 && data_buffer &&
                    p_end >= p_start && p_start >= range_base_record &&
                    (size_t)(p_end - range_base_record) <= num_records) {
                // Calculate byte offset into the data_buffer
                size_t byte_offset = (size_t)(p_start - range_base_record) * sizeof(EntryType);
                segments.push_back({global_hp, data_buffer + byte_offset, (size_t)count * sizeof(EntryType)});
            } else {
                segments.push_back({global_hp, nullptr, 0});
	    }
        }

	// Commit to cache
	if (!segments.empty()) {
            siril_log_debug(_("Committing %zu pixels (%zu total records) to SQLite cache\n"),
                              segments.size(), num_records);
            cache->setCacheEntry(segments);
        } else {
            // Shouldn't happen
            siril_log_debug(_("No data found in range %u-%u to cache.\n"), start_healpixel, end_healpixel);
        }

        free(data_buffer);

    }

    return results;
}


// Original template function now wraps the new one with a temporary CURL handle
// TODO: Is this required?
/*
template<typename EntryType>
static std::vector<EntryType> query_catalog_http(const std::string& base_url,
                                                  const std::string& filename,
                                                  std::vector<HealPixelRange>& healpixel_ranges,
                                                  const HealpixCatHeader& header) {
    CURL* curl = curl_easy_init();
    if (!curl) {
        siril_log_error(_("Error initialising CURL handle\n"));
        return std::vector<EntryType>();
    }

    std::vector<EntryType> results = query_catalog_http_with_curl<EntryType>(curl, base_url, filename, healpixel_ranges, header);
    curl_easy_cleanup(curl);
    return results;
}
*/

/**
 * Try fetching from the current mirror, and if it fails, walk the supplied
 * mirror list. Updates *current_mirror_ptr in place to the working mirror so
 * subsequent calls in this session start there. Returns true if any mirror
 * succeeded, false otherwise. Caller-owned globals so the same code can
 * service xpsamp and xpcts catalogue kinds independently.
 */
static bool read_healpix_cat_header_http_with_fallback(CURL* curl, const char* path_suffix,
                                   HealpixCatHeader* header_out, int* error_status,
                                   gchar **mirrors, gchar **current_mirror_ptr) {
    if (!mirrors || !mirrors[0]) {
        *error_status = -1;
        return false;
    }
    std::string current_url = std::string(*current_mirror_ptr) + "/" + path_suffix;
    *header_out = read_healpix_cat_header_http_with_curl(curl, current_url, error_status);
    if (*error_status == 0) return true;

    siril_log_warning(_("Mirror %s failed, trying alternatives...\n"), *current_mirror_ptr);

    for (int i = 0; mirrors[i] != NULL; i++) {
        if (g_strcmp0(mirrors[i], *current_mirror_ptr) == 0) continue;

        std::string test_url = std::string(mirrors[i]) + "/" + path_suffix;
        siril_log_message(_("Trying mirror: %s\n"), mirrors[i]);
        *header_out = read_healpix_cat_header_http_with_curl(curl, test_url, error_status);

        if (*error_status == 0) {
            g_free(*current_mirror_ptr);
            *current_mirror_ptr = g_strdup(mirrors[i]);
            siril_log_info(_("Switched to working mirror: %s\n"), *current_mirror_ptr);
            return true;
        }
    }
    siril_log_error(_("All catalogue mirrors failed to respond.\n"));
    return false;
}

/**
 * Wrapper for query_catalog_http_with_curl that implements mirror fallback
 */
/**
 * Wrapper for query_catalog_http_with_curl that implements mirror fallback
 * Note: Makes a copy of healpixel_ranges since query_catalog_http_with_curl
 * modifies them in place based on chunk offsets
 */
template<typename EntryType>
static std::vector<EntryType> query_catalog_http_with_fallback(
                                    CURL* curl,
                                    const std::string& filename,
                                    const std::vector<HealPixelRange>& healpixel_ranges,
                                    const HealpixCatHeader& header,
                                    gchar **mirrors, gchar **current_mirror_ptr,
                                    const char *type_tag) {
    if (!mirrors || !mirrors[0]) return {};

    std::vector<HealPixelRange> ranges_copy = healpixel_ranges;
    std::string base_url(*current_mirror_ptr);
    auto response = query_catalog_http_with_curl<EntryType>(curl, base_url, filename,
                                                      ranges_copy, header, type_tag);
    if (response.has_value()) return response.value();

    siril_log_warning(_("Query failed on mirror %s, trying alternatives...\n"), *current_mirror_ptr);

    for (int i = 0; mirrors[i] != NULL; i++) {
        if (g_strcmp0(mirrors[i], *current_mirror_ptr) == 0) continue;

        siril_log_message(_("Trying mirror: %s\n"), mirrors[i]);
        std::string test_base_url(mirrors[i]);
        ranges_copy = healpixel_ranges;
        auto resp = query_catalog_http_with_curl<EntryType>(curl, test_base_url, filename,
                                                            ranges_copy, header, type_tag);
        if (resp.has_value()) {
            g_free(*current_mirror_ptr);
            *current_mirror_ptr = g_strdup(mirrors[i]);
            siril_log_info(_("Switched to working mirror: %s\n"), *current_mirror_ptr);
            return resp.value();
        }
    }

    siril_log_error(_("All catalogue mirrors failed for query.\n"));
    return {};
}

#endif


#ifdef HEALPIX_DEBUG
// Function to show entries for a specific healpixel
static void show_healpixel_entries(uint32_t healpixel_id) {
    try {
        std::string filename(com.pref.catalogue_paths[4]);
        // Create a single-element range for the requested healpixel
        std::vector<HealPixelRange> range = {{healpixel_id, healpixel_id}};

        // Read the header first to get the healpix level
        int status = 0;
        HealpixCatHeader header = read_healpix_cat_header(std::string(filename), &status);

        // Query the catalog for this healpixel
        auto entries = query_catalog<SourceEntryAstro>(std::string(filename), range, header);

        // Print each entry with the same formatting as Python
        for (const auto& entry : entries) {
            double ra = entry.ra_scaled * 1.67638063509e-07;
            double dec = entry.dec_scaled * 1.67638063509e-07;
            double mag = entry.mag_scaled / 1000.0;

            std::cout << "Record for healpixid " << healpixel_id
            << ": ra=" << std::fixed << std::setprecision(6) << ra
            << ", dec=" << std::fixed << std::setprecision(5) << dec
            << ", pmra=" << entry.dra_scaled
            << ", pmdex=" << entry.ddec_scaled
            << ", teff=" << entry.teff
            << ", mag=" << std::fixed << std::setprecision(3) << mag
            << std::endl;
        }

        std::cout << "Numrecords = " << entries.size() << std::endl;
        // Print catalog information (matching Python output)
        std::cout << "Catalogue Title: " << std::string_view(header.title, strnlen(header.title, sizeof(header.title))) << std::endl;
        std::cout << "Gaia Version: " << static_cast<int>(header.gaia_version) << std::endl;
        std::cout << "Healpix Level: " << static_cast<int>(header.healpix_level) << std::endl;
        std::cout << "Catalogue Type: " << static_cast<int>(header.cat_type) << std::endl;


    }
    catch (const std::exception& e) {
        std::cerr << "Error showing healpixel entries: " << e.what() << std::endl;
    }
}
#endif

static int convert_healpix_level(int pixel_index, int from_level, int to_level) {
    if (from_level < to_level) {
        // Going to a finer level - shift left
        // this returns the numerically first fine-level healpixel within the coarser healpixel
        return pixel_index << (2 * (to_level - from_level));
    } else {
        // Going to a coarser level - shift right
        return pixel_index >> (2 * (from_level - to_level));
    }
}

// Assuming convert_healpix_level is defined as:

static std::vector<std::vector<int>> group_pixels_by_chunk(
            const std::vector<int>& chunk_indices,
            const std::vector<int>& pixel_indices,
            int chunk_level,
            int healpix_base_level) {
    // Map chunks to their positions for quick lookup
    std::map<int, size_t> chunk_map;
    for (size_t i = 0; i < chunk_indices.size(); ++i) {
        chunk_map[chunk_indices[i]] = i;
    }

    // Initialize the vector of vectors for each chunk
    std::vector<std::vector<int>> pixels_in_chunks(chunk_indices.size());

    // Iterate over pixel_indices
    for (int pixel : pixel_indices) {
        // Convert pixel index from base level to chunk level
        int chunk_id = convert_healpix_level(pixel, healpix_base_level, chunk_level);

        // Check if the chunk ID exists in the chunk map
        auto it = chunk_map.find(chunk_id);
        if (it != chunk_map.end()) {
            // Add the pixel to the appropriate vector
            pixels_in_chunks[it->second].push_back(pixel);
        }
    }

    return pixels_in_chunks;
}

template <typename T>
static std::vector<T> flatten(const std::vector<std::vector<T>>& nested_vectors) {
    std::vector<T> flattened;

    // Reserve space in advance for optimization
    size_t total_size = 0;
    for (const auto& sub_vector : nested_vectors) {
        total_size += sub_vector.size();
    }
    flattened.reserve(total_size);

    // Insert elements from each sub-vector into the flattened vector
    for (const auto& sub_vector : nested_vectors) {
        flattened.insert(flattened.end(), sub_vector.begin(), sub_vector.end());
    }

    return flattened;
}

// Find a chunk file in `path` whose <type> field matches `type_tag` (nullptr
// accepts either photometric type, "xpsamp" or "xpcts"). File names with and
// without a release element are accepted; if both are present the newest
// release element wins, so the choice does not depend on directory order.
// *release_element receives the element of the file found ("" or e.g.
// "_dr4"): the other chunks of the same catalogue are named with it.
static std::string find_matching_cat_file(const std::string& path, const char *type_tag = "xpsamp",
                                          std::string *release_element = nullptr) {
    // siril_cat<chunk_level>[_dr<N>]_healpix<level>_<type>_<N>.dat
    std::string type_re = type_tag ? std::string(type_tag) : std::string("(?:xpsamp|xpcts)");
    std::regex file_regex("siril_cat(\\d+)(_dr(\\d{1,3}))?_healpix(\\d+)_" + type_re + "_(\\d+)\\.dat");

    // g_dir_open handles non-ASCII (UTF-8) directory paths on Windows, unlike
    // std::filesystem::directory_iterator constructed from a narrow string.
    GError *error = NULL;
    GDir *dir = g_dir_open(path.c_str(), 0, &error);
    if (!dir) {
        g_warning("Error accessing directory: %s", error ? error->message : "(unknown)");
        if (error)
            g_error_free(error);
        return "";
    }

    std::string best, best_element;
    int best_release = -1;
    const gchar *name;
    while ((name = g_dir_read_name(dir)) != NULL) {
        std::string filename(name);
        std::smatch matches;
        if (!std::regex_match(filename, matches, file_regex)) continue;
        gchar *full = g_build_filename(path.c_str(), name, NULL);
        gboolean is_regular = g_file_test(full, G_FILE_TEST_IS_REGULAR);
        g_free(full);
        if (!is_regular) continue;
        int release = matches[2].matched ? std::stoi(matches[3].str()) : (int) GaiaVersion::DR3;
        if (release > best_release) {
            best_release = release;
            best = filename;
            best_element = matches[2].str();
        }
    }
    g_dir_close(dir);

    if (release_element)
        *release_element = best_element;
    return best;
}

// This function is the main entry point and is declared extern "C" for ease of
// calling from the Siril C code. For integration into the code it will need to
// return an array of structs for use with SPCC, or possibly (maybe as a separate
// function) an array of deep_star structs for use with existing astrometry
// functions.

/* Templated local-loader body shared by the xpsamp and xpcts wrappers below.
 * Kept at namespace scope (templates can't have C linkage). EntryType must
 * be a packed struct with int32_t ra_scaled/dec_scaled and int16_t mag_scaled
 * at the start (true for both SourceEntryXPsamp and SourceEntryXPcts).
 * type_tag is the filename token ("xpsamp" or "xpcts"); expected_cat_type
 * is the cat_type byte we require in the on-disk header (2 = xp_sampled,
 * 3 = xp_continuous), per the Siril HEALpix Catalog Format 1.0.0 spec. */
template<typename EntryType>
static int local_gaia_xp_query_impl(double ra, double dec, double radius, double limitmag,
                                    const char *type_tag, uint8_t expected_cat_type,
                                    EntryType **stars, uint32_t *nb_stars, double *epoch) {
    radius /= 60.0; // arcmin -> deg, then radians below
    siril_log_debug("Search radius: %f deg\n", radius);
    const double DEG_TO_RAD = G_PI / 180.0;
    double radius_rad = radius * DEG_TO_RAD;
    double ra_rad = ra * DEG_TO_RAD;
    double dec_rad = dec * DEG_TO_RAD;
    double theta = G_PI / 2.0 - dec_rad;
    double phi = ra_rad;
    double radius_h = pow(sin(0.5 * radius_rad), 2);

    std::string chunkpath(com.pref.catalogue_paths[5]);
    std::string release_element;
    std::string first_chunk = find_matching_cat_file(chunkpath, type_tag, &release_element);
    if (first_chunk.empty()) {
        siril_log_error(_("Error: no %s chunks detected.\n"), type_tag);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }

    int status = 0;
    gchar *final_path_c = g_build_filename(chunkpath.c_str(), first_chunk.c_str(), NULL);
    std::string final_path(final_path_c);
    g_free(final_path_c);
    HealpixCatHeader header = read_healpix_cat_header(final_path, &status);
    if (status) {
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (header.cat_type != expected_cat_type) {
        siril_log_error(_("Error: catalogue at %s has cat_type=%d, expected %d for %s.\n"),
                        chunkpath.c_str(), header.cat_type, expected_cat_type, type_tag);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (!xp_cat_release_supported(header.cat_type, header.gaia_version, chunkpath.c_str())) {
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (epoch)
        *epoch = gaia_version_to_epoch(header.gaia_version);

    T_Healpix_Base<int> healpix_base(header.healpix_level, NEST);
    pointing point(theta, phi);
    std::vector<int> pixel_indices;
    healpix_base.query_disc_inclusive(point, radius_rad, pixel_indices);

    std::set<int> chunks;
    for (const int& healpix : pixel_indices)
        chunks.insert(convert_healpix_level(healpix, header.healpix_level, header.chunk_level));
    std::vector<int> chunk_indices(chunks.begin(), chunks.end());

    std::vector<std::vector<int>> chunked_pixel_indices =
        group_pixels_by_chunk(chunk_indices, pixel_indices, header.chunk_level, header.healpix_level);

    std::vector<std::vector<EntryType>> results_in_chunks(chunk_indices.size());

    bool file_error = false;
    for (size_t i = 0; i < chunk_indices.size(); ++i) {
        const int chunk_id = chunk_indices[i];
        const std::vector<int>& chunk_pixels = chunked_pixel_indices[i];
        std::vector<HealPixelRange> healpixel_ranges = create_healpixel_ranges(chunk_pixels);

        std::string chunkfile = cat_chunk_filename(header.chunk_level, release_element,
                                                   header.healpix_level, type_tag, chunk_id);
        gchar *this_chunk_path_c = g_build_filename(chunkpath.c_str(), chunkfile.c_str(), NULL);
        std::string this_chunk_path(this_chunk_path_c);
        g_free(this_chunk_path_c);

        if (!g_file_test(this_chunk_path.c_str(), G_FILE_TEST_EXISTS)) {
            siril_log_error(_("Chunk file not found: %s\n"), this_chunk_path.c_str());
            file_error = true;
            break;
        }
        int chunk_status = 0;
        HealpixCatHeader this_header = read_healpix_cat_header(this_chunk_path, &chunk_status);
        if (chunk_status) {
            file_error = true;
            break;
        }
        if (!header_compatible(header, this_header)) {
            siril_log_error(_("Error: catalog header values for chunk %lu are incompatible with previous values. All chunk files must have the same chunk level and indexing level and must represent the same Gaia data release\n"), (unsigned long)i);
            file_error = true;
            break;
        }
        results_in_chunks[i] = query_catalog<EntryType>(this_chunk_path, healpixel_ranges, this_header);
    }
    if (file_error) return 1;

    std::vector<EntryType> matches = flatten(results_in_chunks);
    if (matches.empty()) { *nb_stars = 0; *stars = nullptr; return 1; }

    double scaled_limitmag = limitmag * 1000.0;
    matches.erase(
        std::remove_if(matches.begin(), matches.end(),
                       [scaled_limitmag](const EntryType& entry) {
                           return entry.mag_scaled > scaled_limitmag;
                       }),
        matches.end());

    double scale = 360.0 / (double) INT32_MAX;
    matches.erase(
        std::remove_if(matches.begin(), matches.end(),
                       [scale, radius_h, ra, dec](const EntryType& entry) {
                           return compute_coords_distance_h(ra, dec,
                                                            (double)entry.ra_scaled * scale,
                                                            (double)entry.dec_scaled * scale) > radius_h;
                       }),
        matches.end());

    if (matches.empty()) { *nb_stars = 0; *stars = nullptr; return 1; }

    *nb_stars = matches.size();
    *stars = (EntryType*) malloc(*nb_stars * sizeof(EntryType));
    if (*stars == nullptr) return -1;
    std::copy(matches.begin(), matches.end(), *stars);
    return 0;
}

/* Nothing may escape into the C callers: the healpix library reports errors by
 * throwing, and an uncaught exception crossing the extern "C" boundary
 * terminates Siril. */
template<typename EntryType>
static int local_gaia_xp_query(double ra, double dec, double radius, double limitmag,
                               const char *type_tag, uint8_t expected_cat_type,
                               EntryType **stars, uint32_t *nb_stars, double *epoch) {
    try {
        return local_gaia_xp_query_impl<EntryType>(ra, dec, radius, limitmag,
                                                   type_tag, expected_cat_type, stars, nb_stars, epoch);
    } catch (const std::exception& e) {
        siril_log_error(_("Error querying the local %s catalogue: %s\n"), type_tag, e.what());
    } catch (...) {
        siril_log_error(_("Error querying the local %s catalogue\n"), type_tag);
    }
    *stars = nullptr;
    *nb_stars = 0;
    return 1;
}

extern "C" {
    int local_gaia_xpsamp_available() {
        // Back-compat: report 'available' if the photometric dir contains
        // either xpsamp OR xpcts chunks (callers route via the loader, which
        // converts xpcts to xp_sampled at load time).
        std::string chunkpath(com.pref.catalogue_paths[5]);
        std::string first_chunk = find_matching_cat_file(chunkpath, nullptr);
        return (!first_chunk.empty());
    }

    // Checks that the file configured as the local Gaia astrometric catalogue
    // really is one: this is what allows the callers to fall back to another
    // catalogue instead of failing the solve when the file is not usable.
    int local_gaia_astro_available() {
        if (!com.pref.catalogue_paths[4] || com.pref.catalogue_paths[4][0] == '\0')
            return 0;
        int status = 0;
        read_healpix_cat_header(std::string(com.pref.catalogue_paths[4]), &status, true);
        return status == 0;
    }

    int local_gaia_astro_release() {
        if (!com.pref.catalogue_paths[4] || com.pref.catalogue_paths[4][0] == '\0')
            return -1;
        int status = 0;
        HealpixCatHeader header = read_healpix_cat_header(std::string(com.pref.catalogue_paths[4]), &status, true);
        return status ? -1 : (int) header.gaia_version;
    }

    int local_gaia_xpcts_available() {
        std::string chunkpath(com.pref.catalogue_paths[5]);
        std::string first_chunk = find_matching_cat_file(chunkpath, "xpcts");
        return (!first_chunk.empty());
    }

    /* Walk the photometric catalogue directory and report which kind of
     * catalogue it holds. Filename pattern narrows candidates; the cat_type
     * byte in the first chunk's header confirms (per the Siril HEALpix
     * Catalog Format 1.0.0 spec). */
    local_gaia_photo_kind detect_local_gaia_photo_kind(const char *dir) {
        if (!dir || !*dir) return LOCAL_GAIA_PHOTO_NONE;
        std::string chunkpath(dir);
        std::string xpsamp_chunk = find_matching_cat_file(chunkpath, "xpsamp");
        std::string xpcts_chunk  = find_matching_cat_file(chunkpath, "xpcts");
        if (xpsamp_chunk.empty() && xpcts_chunk.empty())
            return LOCAL_GAIA_PHOTO_NONE;
        if (!xpsamp_chunk.empty() && !xpcts_chunk.empty())
            return LOCAL_GAIA_PHOTO_MIXED;

        std::string chosen = xpsamp_chunk.empty() ? xpcts_chunk : xpsamp_chunk;
        gchar *final_path_c = g_build_filename(chunkpath.c_str(), chosen.c_str(), NULL);
        std::string final_path(final_path_c);
        g_free(final_path_c);
        int status = 0;
        HealpixCatHeader header = read_healpix_cat_header(final_path, &status);
        if (status) return LOCAL_GAIA_PHOTO_BAD;

        if (header.cat_type == 2) return LOCAL_GAIA_PHOTO_XPSAMP;
        if (header.cat_type == 3) return LOCAL_GAIA_PHOTO_XPCTS;
        return LOCAL_GAIA_PHOTO_BAD;
    }

    static int get_raw_stars_from_local_gaia_astro_catalogue_impl(double ra, double dec, double radius, double limitmag, gboolean phot, deepStarData **stars, uint32_t *nb_stars, double *epoch) {

#ifdef HEALPIX_DEBUG
        show_healpixel_entries(0);
#endif

        radius /= 60.0; // the catalogue radius is in arcmin, we want it in degrees to convert to radians
        siril_log_debug("Search radius: %f deg\n", radius);
        const double DEG_TO_RAD = G_PI / 180.0;
        double radius_rad = radius * DEG_TO_RAD;
        double ra_rad = ra * DEG_TO_RAD;
        double dec_rad = dec * DEG_TO_RAD;
        double theta = G_PI / 2.0 - dec_rad;
        double phi = ra_rad;
        double radius_h = pow(sin(0.5 * radius_rad), 2);
        // Check the correct healpixel level and create our healpix_base
        std::string filename(com.pref.catalogue_paths[4]);
        int status = 0;
        HealpixCatHeader header = read_healpix_cat_header(filename, &status);
        if (status) {
            *stars = nullptr;
            *nb_stars = 0;
            return 1;
        }
        if (epoch)
            *epoch = gaia_version_to_epoch(header.gaia_version);
        T_Healpix_Base<int> healpix_base(header.healpix_level, NEST);

        pointing point(theta, phi);
        std::vector<int> pixel_indices;
        siril_log_debug("query_disc_inclusive params: theta = %f, phi = %f, rad = %f\n", point.theta, point.phi, radius_rad);

        // Perform the cone search
        healpix_base.query_disc_inclusive(point, radius_rad, pixel_indices);

        // Reduce the pixels to a list of continuous ranges
        std::vector<HealPixelRange> healpixel_ranges = create_healpixel_ranges(pixel_indices);

        // Query the catalogue for matches
        std::vector<SourceEntryAstro> matches = query_catalog<SourceEntryAstro>(filename, healpixel_ranges, header);

        // Check if no matches were found, return 1 in that case
        if (matches.empty()) {
            *nb_stars = 0;
            *stars = nullptr;
            return 1;
        }

        // Filter by magnitude
        double scaled_limitmag = limitmag * 1000.0;
        matches.erase(
            std::remove_if(matches.begin(), matches.end(),
                           [scaled_limitmag](const SourceEntryAstro& entry) {
                               return entry.mag_scaled > scaled_limitmag;
                           }
            ),
            matches.end()
        );

        // Filter by distance from the center of the cone
        double scale = 360.0 / (double) INT32_MAX;
        matches.erase(
            std::remove_if(matches.begin(), matches.end(),
                           [scale, radius_h, ra, dec](const SourceEntryAstro& entry) {
                               return compute_coords_distance_h(ra, dec, (double)entry.ra_scaled * scale, (double)entry.dec_scaled * scale) > radius_h;
                           }
            ),
            matches.end()
        );

        // If we are retrieving stars for PCC, remove any without a valid Teff entry
        if (phot) {
            matches.erase(
                std::remove_if(matches.begin(), matches.end(),
                               [](const SourceEntryAstro& entry) {
                                   return entry.teff <= 0;
                               }
                ),
                matches.end()
            );
        }

        // Check if no matches remain after filtering, again return 1 in that case
        if (matches.empty()) {
            *nb_stars = 0;
            *stars = nullptr;
            return 1;
        }

        // Populate return data
        *nb_stars = matches.size();
        *stars = (deepStarData*) malloc(*nb_stars * sizeof(deepStarData));
        if (*stars == nullptr) {
            return -1;  // Memory allocation failed, return -1
        }

        uint32_t i = 0;
        for (const auto& entry : matches) {
            (*stars)[i++] = (deepStarData) {
                .RA = entry.ra_scaled,
                .Dec = entry.dec_scaled,
                .dRA = entry.dra_scaled,
                .dDec = entry.ddec_scaled,
                .B = static_cast<int16_t>(entry.teff), // this knowingly abuses the struct, .B must be cast back to uint16_t on retrieval
                .V = entry.mag_scaled
            };
        }

        return 0;
    }

    int get_raw_stars_from_local_gaia_astro_catalogue(double ra, double dec, double radius, double limitmag, gboolean phot, deepStarData **stars, uint32_t *nb_stars, double *epoch) {
        try {
            return get_raw_stars_from_local_gaia_astro_catalogue_impl(ra, dec, radius, limitmag, phot, stars, nb_stars, epoch);
        } catch (const std::exception& e) {
            siril_log_error(_("Error querying the local Gaia astrometric catalogue: %s\n"), e.what());
        } catch (...) {
            siril_log_error(_("Error querying the local Gaia astrometric catalogue\n"));
        }
        *stars = nullptr;
        *nb_stars = 0;
        return 1;
    }

    int get_raw_stars_from_local_gaia_xpsampled_catalogue(double ra, double dec, double radius, double limitmag, SourceEntryXPsamp **stars, uint32_t *nb_stars, double *epoch) {
        return local_gaia_xp_query<SourceEntryXPsamp>(ra, dec, radius, limitmag, "xpsamp", 2, stars, nb_stars, epoch);
    }

    int get_raw_stars_from_local_gaia_xpcontinuous_catalogue(double ra, double dec, double radius, double limitmag, SourceEntryXPcts **stars, uint32_t *nb_stars, double *epoch) {
        return local_gaia_xp_query<SourceEntryXPcts>(ra, dec, radius, limitmag, "xpcts", 3, stars, nb_stars, epoch);
    }

#ifdef HAVE_LIBCURL
}  /* close extern "C" briefly so the template below can have C++ linkage */

/* Templated outer remote loader: fetches XP records by cone from a chunked
 * remote catalogue. Parameterised on:
 *   EntryType         - SourceEntryXPsamp or SourceEntryXPcts.
 *   type_tag          - "xpsamp" / "xpcts" - filename token AND user-facing
 *                       name in error messages.
 *   expected_cat_type - 2 (xpsamp) or 3 (xpcts) - cat_type byte we require.
 *   mirrors           - NULL-terminated mirror URL list for this kind.
 *   current_mirror_ptr- pointer to the gchar* holding the current preferred
 *                       mirror; updated in place when fallback succeeds.
 * Returns 0 on success, 1 on no-data or unrecoverable mirror failure, -1 on OOM. */
template<typename EntryType>
static int remote_gaia_xp_query_impl(double ra, double dec, double radius, double limitmag,
                                     const char *type_tag, uint8_t expected_cat_type,
                                     gchar **mirrors, gchar **current_mirror_ptr,
                                     EntryType **stars, uint32_t *nb_stars, double *epoch) {
    if (!mirrors || !mirrors[0] || !current_mirror_ptr || !*current_mirror_ptr) {
        siril_log_error(_("The remote %s catalogue is not available from any SPCC mirror.\n"), type_tag);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }

    radius /= 60.0;
    siril_log_debug("Search radius: %f deg\n", radius);
    const double DEG_TO_RAD = G_PI / 180.0;
    double radius_rad = radius * DEG_TO_RAD;
    double ra_rad = ra * DEG_TO_RAD;
    double dec_rad = dec * DEG_TO_RAD;
    double theta = G_PI / 2.0 - dec_rad;
    double phi = ra_rad;
    double radius_h = pow(sin(0.5 * radius_rad), 2);

    CURL* curl = curl_easy_init();
    if (!curl) {
        siril_log_error(_("Error initialising CURL handle\n"));
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }

    /* The first chunk is conventionally chunk_level=1 / healpix_level=8 / id=0.
     * We re-read the header once more per chunk below to pick up per-chunk values. */
    /* Remote file names carry the release element of the release this kind
     * must hold (see gaia_release_name_element()); the header check below
     * still decides whether the catalogue is accepted. */
    const std::string release_element = gaia_release_name_element(expected_gaia_release(expected_cat_type));
    std::string first_chunk_filename = cat_chunk_filename(1, release_element, 8, type_tag, 0);

    int status = 0;
    HealpixCatHeader header;
    if (!read_healpix_cat_header_http_with_fallback(curl, first_chunk_filename.c_str(),
                                                    &header, &status,
                                                    mirrors, current_mirror_ptr)) {
        curl_easy_cleanup(curl);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (header.cat_type != expected_cat_type) {
        siril_log_error(_("Remote catalogue at %s reports cat_type=%d, expected %d for %s.\n"),
                        *current_mirror_ptr, header.cat_type, expected_cat_type, type_tag);
        curl_easy_cleanup(curl);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (!xp_cat_release_supported(header.cat_type, header.gaia_version, *current_mirror_ptr)) {
        curl_easy_cleanup(curl);
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
    if (epoch)
        *epoch = gaia_version_to_epoch(header.gaia_version);
    curl_easy_cleanup(curl);

    T_Healpix_Base<int> healpix_base(header.healpix_level, NEST);
    pointing point(theta, phi);

    std::vector<int> pixel_indices;
    healpix_base.query_disc_inclusive(point, radius_rad, pixel_indices);

    std::set<int> chunks;
    for (const int& healpix : pixel_indices)
        chunks.insert(convert_healpix_level(healpix, header.healpix_level, header.chunk_level));
    std::vector<int> chunk_indices(chunks.begin(), chunks.end());

    std::vector<std::vector<int>> chunked_pixel_indices =
        group_pixels_by_chunk(chunk_indices, pixel_indices, header.chunk_level, header.healpix_level);

    std::vector<std::vector<EntryType>> results_in_chunks(chunk_indices.size());

    bool file_error = false;
    #pragma omp parallel for shared(file_error) num_threads(4)
    for (size_t i = 0; i < chunk_indices.size(); ++i) {
        if (file_error) continue;

        const int chunk_id = chunk_indices[i];
        const std::vector<int>& chunk_pixels = chunked_pixel_indices[i];

        auto cache = FluxCache::getCache(header.chunk_level, header.healpix_level, chunk_id, type_tag,
                                         gaia_release_name_element(header.gaia_version));
        std::vector<int> remaining_pixels;
        std::vector<EntryType> results_for_this_chunk;

        int cache_count = 0;
        for (int hp : chunk_pixels) {
            std::vector<char> cached_blob;
            // A blob that is not a whole number of records was written with a
            // different record layout: treat it as a miss and refetch.
            if (cache->getCacheEntry(static_cast<uint32_t>(hp), cached_blob) &&
                    cached_blob.size() % sizeof(EntryType) == 0) {
                if (!cached_blob.empty()) {
                    const EntryType* entries = reinterpret_cast<const EntryType*>(cached_blob.data());
                    size_t count = cached_blob.size() / sizeof(EntryType);
                    results_for_this_chunk.insert(results_for_this_chunk.end(), entries, entries + count);
                }
                cache_count++;
            } else {
                remaining_pixels.push_back(hp);
            }
        }

#ifdef HAVE_SQLITE
        siril_log_message(_("Chunk %d: %d healpixels from cache, %zu to fetch from remote\n"),
                          chunk_id, cache_count, remaining_pixels.size());
#endif

        if (remaining_pixels.empty()) {
            results_in_chunks[i] = std::move(results_for_this_chunk);
            continue;
        }

        CURL* thread_curl = curl_easy_init();
        if (!thread_curl) {
            #pragma omp atomic write
            file_error = true;
            continue;
        }

        std::vector<HealPixelRange> healpixel_ranges = create_healpixel_ranges(remaining_pixels);

        std::string chunk_filename = cat_chunk_filename(header.chunk_level, release_element,
                                                        header.healpix_level, type_tag, chunk_id);

        std::string chunk_url = std::string(*current_mirror_ptr) + "/" + chunk_filename;
        int chunk_status = 0;
        HealpixCatHeader this_header = read_healpix_cat_header_http_with_curl(thread_curl, chunk_url, &chunk_status);

        if (chunk_status != 0) {
            if (!read_healpix_cat_header_http_with_fallback(thread_curl, chunk_filename.c_str(),
                                                            &this_header, &chunk_status,
                                                            mirrors, current_mirror_ptr)) {
                siril_log_error(_("Failed to read header for chunk %d from any mirror\n"), chunk_id);
                #pragma omp atomic write
                file_error = true;
                curl_easy_cleanup(thread_curl);
                continue;
            }
        }

        if (!header_compatible(header, this_header)) {
            siril_log_error(_("Error: catalog header values for chunk %d are incompatible\n"), chunk_id);
            #pragma omp atomic write
            file_error = true;
            curl_easy_cleanup(thread_curl);
            continue;
        }

        std::vector<EntryType> remote_results = query_catalog_http_with_fallback<EntryType>(
            thread_curl, chunk_filename, healpixel_ranges, this_header,
            mirrors, current_mirror_ptr, type_tag);

        results_for_this_chunk.insert(results_for_this_chunk.end(),
                                      remote_results.begin(), remote_results.end());
        results_in_chunks[i] = std::move(results_for_this_chunk);

        if (results_in_chunks[i].empty() && !chunk_pixels.empty()) {
            siril_log_warning(_("Warning: No data retrieved for chunk %d\n"), chunk_id);
        }

        curl_easy_cleanup(thread_curl);
    }

    if (file_error) {
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }

    std::vector<EntryType> matches = flatten(results_in_chunks);
    if (matches.empty()) { *nb_stars = 0; *stars = nullptr; return 1; }

    double scaled_limitmag = limitmag * 1000.0;
    matches.erase(
        std::remove_if(matches.begin(), matches.end(),
                      [scaled_limitmag](const EntryType& entry) {
                          return entry.mag_scaled > scaled_limitmag;
                      }),
        matches.end());

    double scale = 360.0 / (double) INT32_MAX;
    matches.erase(
        std::remove_if(matches.begin(), matches.end(),
                      [scale, radius_h, ra, dec](const EntryType& entry) {
                          return compute_coords_distance_h(ra, dec,
                              (double)entry.ra_scaled * scale,
                              (double)entry.dec_scaled * scale) > radius_h;
                      }),
        matches.end());

    if (matches.empty()) { *nb_stars = 0; *stars = nullptr; return 1; }

    *nb_stars = matches.size();
    *stars = (EntryType*) malloc(*nb_stars * sizeof(EntryType));
    if (*stars == nullptr) return -1;
    std::copy(matches.begin(), matches.end(), *stars);
    return 0;
}

/* As for the local queries, no exception may reach the C callers.
 * The query works on private copies of the kind's mirror list (as probed by
 * spcc_probe_mirrors(), fastest first) and of its current mirror, and stores
 * back whichever mirror the fallback ended on. */
template<typename EntryType>
static int remote_gaia_xp_query(double ra, double dec, double radius, double limitmag,
                                const char *type_tag, uint8_t expected_cat_type,
                                siril_cat_index kind,
                                EntryType **stars, uint32_t *nb_stars, double *epoch) {
    gchar **mirrors = spcc_get_kind_mirrors(kind);
    gchar *current = spcc_get_current_mirror(kind);
    int retval = 1;
    try {
        retval = remote_gaia_xp_query_impl<EntryType>(ra, dec, radius, limitmag,
                                                      type_tag, expected_cat_type,
                                                      mirrors, &current, stars, nb_stars, epoch);
    } catch (const std::exception& e) {
        siril_log_error(_("Error querying the remote %s catalogue: %s\n"), type_tag, e.what());
        *stars = nullptr;
        *nb_stars = 0;
    } catch (...) {
        siril_log_error(_("Error querying the remote %s catalogue\n"), type_tag);
        *stars = nullptr;
        *nb_stars = 0;
    }
    if (current)
        spcc_set_current_mirror(kind, current);
    g_free(current);
    g_strfreev(mirrors);
    return retval;
}

/* Checks that a mirror really serves a photometric catalogue kind, by
 * fetching and validating the header of its first chunk. A bare HTTP status
 * check is not enough: some S3 "website" mirrors answer a range request for a
 * missing object with 206 and a slice of their HTML error page. The header
 * cache is deliberately bypassed (it is keyed by file name, not by mirror).
 * Returns the response time in ms, or -1 if the mirror does not serve it. */
extern "C" int remote_gaia_xp_probe(const char *mirror, int cat_type) {
    if (!mirror || !*mirror)
        return -1;
    const char *tag = cat_type == (int) CatalogueType::Photometric_XP_Continuous ? "xpcts" : "xpsamp";
    const uint8_t release = expected_gaia_release((uint8_t) cat_type);
    std::string first_chunk = cat_chunk_filename(1, gaia_release_name_element(release), 8, tag, 0);
    gchar *url = g_strdup_printf("%s/%s", mirror, first_chunk.c_str());
    CURL *curl = curl_easy_init();
    if (!curl) {
        g_free(url);
        return -1;
    }
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, 10L);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);
    gint64 t0 = g_get_monotonic_time();
    gsize len = 0;
    int error = 0;
    char *buffer = fetch_url_range_with_curl((void *) curl, url, 0, sizeof(HealpixCatHeader), &len, &error, TRUE);
    int ms = (int) ((g_get_monotonic_time() - t0) / 1000);
    curl_easy_cleanup(curl);
    g_free(url);

    bool ok = false;
    if (!error && buffer && len == sizeof(HealpixCatHeader)) {
        HealpixCatHeader header;
        memcpy(&header, buffer, sizeof(header));
        ok = healpix_cat_header_is_valid(header) && header.cat_type == (uint8_t) cat_type
            && header.healpix_level == 8 && header.gaia_version == release;
    }
    free(buffer);
    return ok ? ms : -1;
}

extern "C" {
    int get_raw_stars_from_remote_gaia_xpsampled_catalogue(double ra, double dec, double radius,
                                                           double limitmag, SourceEntryXPsamp **stars,
                                                           uint32_t *nb_stars, double *epoch) {
        return remote_gaia_xp_query<SourceEntryXPsamp>(ra, dec, radius, limitmag,
                                                       "xpsamp", 2, CAT_REMOTE_GAIA_XPSAMP,
                                                       stars, nb_stars, epoch);
    }
#else
    int remote_gaia_xp_probe(const char *mirror, int cat_type) {
        (void)mirror; (void)cat_type;
        return -1;
    }
    int get_raw_stars_from_remote_gaia_xpsampled_catalogue(double ra, double dec, double radius,
                                                           double limitmag, SourceEntryXPsamp **stars,
                                                           uint32_t *nb_stars, double *epoch) {
        (void)epoch;
        siril_log_error(_("Error: Siril was compiled without libcurl support. Remote catalogue access is unavailable.\n"));
        *stars = nullptr;
        *nb_stars = 0;
        return 1;
    }
#endif

    /* Remote xp_continuous loader: uses the mirrors that spcc_probe_mirrors()
     * found serving xpcts chunks ("no mirrors configured" if none). */
#ifdef HAVE_LIBCURL
    int get_raw_stars_from_remote_gaia_xpcontinuous_catalogue(double ra, double dec, double radius,
                                                              double limitmag, SourceEntryXPcts **stars,
                                                              uint32_t *nb_stars, double *epoch) {
        return remote_gaia_xp_query<SourceEntryXPcts>(ra, dec, radius, limitmag,
                                                      "xpcts", 3, CAT_REMOTE_GAIA_XPCTS,
                                                      stars, nb_stars, epoch);
    }
#else
    int get_raw_stars_from_remote_gaia_xpcontinuous_catalogue(double ra, double dec, double radius,
                                                              double limitmag, SourceEntryXPcts **stars,
                                                              uint32_t *nb_stars, double *epoch) {
        (void)ra; (void)dec; (void)radius; (void)limitmag; (void)epoch;
        siril_log_error(_("Error: Siril was compiled without libcurl support. Remote catalogue access is unavailable.\n"));
        *stars = nullptr; *nb_stars = 0;
        return 1;
    }
#endif
}
