// Copyright (C) 2005-2011 Francois Meyer (dulle at free.fr)
// Copyright (C) 2012-2027 team free-astro (see more in AUTHORS file)
// Reference site is https://siril.org
// SPDX-License-Identifier: GPL-3.0-or-later

#include <gio/gio.h>
#include <glib.h>
#ifdef _WIN32
#include <windows.h>
#include <gio/gwin32inputstream.h>
#include <process.h>
#define getpid _getpid
#else
#include <errno.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/socket.h>
#include <sys/stat.h>
#include <sys/un.h>
#include <unistd.h>

#include <gio/gunixinputstream.h>
#include <glib-unix.h>
#endif
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#include "algos/background_extraction.h"
#include "algos/siril_random.h"
#include "algos/statistics.h"
#include "core/gui_iface.h"
#include "core/icc_profile.h"
#include "core/masks.h"
#include "core/nde/nde_checkpoint.h"
#include "core/nde/nde_compositing.h"
#include "core/nde/nde_history.h"
#include "core/nde/nde_replay.h"
#include "core/nde/nde_script_scope.h"
#include "core/OS_utils.h"
#include "core/processing.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_app_dirs.h"
#include "core/siril_log.h"
#include "core/siril_update.h"
#include "core/undo.h"
#include "filters/mtf.h"
#include "gui-gtk4/user_polygons.h"
#include "io/image_format_fits.h"
#include "io/image_format_flis.h"
#include "io/sequence.h"
#include "io/single_image.h"
#include "io/siril_git.h"
#include "io/siril_plot.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"

// 65k buffer is enough for any object except pixel data and things
// that could be an arbitrary length. For pixel data, FITS header,
// history, ICC profile and unknown keys we use a shared memory region
// (and really it's massively conservative to use shm for FITS
// header / keys and  history, and probably for 99% of ICC profiles
// anyone is likely to use with Siril, though there are some large
// ones such as scanner profiles)...
#define BUFFER_SIZE 65536

#define PIP_TIMEOUT_SECONDS 300
#define PIP_MAX_RETRIES 3

#ifdef _WIN32
#define PYTHON_EXE "python.exe"
#else
#define PYTHON_EXE "python3"
#endif

#define MODULE_DIR "python_module"
// Statics

// Forward declarations
static void cleanup_connection(Connection *conn);
static gboolean wait_for_client(Connection *conn);
static gboolean handle_client_communication(Connection *conn);

gboolean send_response(Connection* conn, uint8_t status, const void* data, uint32_t length) {
	ResponseHeader header = {
		.status = status,
		.length = GUINT32_TO_BE(length)  // Convert to network byte order
	};
#ifdef _WIN32
    DWORD bytes_written = 0;

    // Allocate a single buffer with header and data
    size_t total_size = sizeof(header) + (data && length > 0 ? length : 0);
    void* combined_buffer = malloc(total_size);
    if (!combined_buffer) {
        siril_log_message("Memory allocation failed for combined write\n");
        return FALSE;
    }

    // Copy header to the start of the buffer
    memcpy(combined_buffer, &header, sizeof(header));

    // Copy data after the header if present
    if (data && length > 0) {
        memcpy((char*)combined_buffer + sizeof(header), data, length);
    }

    // Single WriteFile call for atomic transfer
    if (!WriteFile(conn->pipe_handle, combined_buffer, total_size, &bytes_written, NULL) ||
        bytes_written != total_size) {
        siril_log_error("Failed to send response: %lu\n", GetLastError());
        free(combined_buffer);
        return FALSE;
    }

    free(combined_buffer);
#else
	ssize_t bytes_written;

	// Send header
	bytes_written = write(conn->client_fd, &header, sizeof(header));
	if (bytes_written != sizeof(header)) {
		siril_log_debug("Failed to send response header: %s\n", g_strerror(errno));
		return FALSE;
	}

	// Send data if present
	if (data && length > 0) {
		bytes_written = write(conn->client_fd, data, length);
		if (bytes_written != length) {
			siril_log_debug("Failed to send response data: %s\n", g_strerror(errno));
			return FALSE;
		}
	}
#endif
	return TRUE;
}

#ifdef _WIN32
static gboolean create_shared_memory_win32(const char* name, size_t size, win_shm_handle_t* handle) {
    handle->mapping = CreateFileMapping(
        INVALID_HANDLE_VALUE,    // Use paging file
        NULL,                    // Default security
        PAGE_READWRITE,          // Read/write access
        (DWORD)(size >> 32),     // High-order DWORD of size
        (DWORD)(size & 0xFFFFFFFF), // Low-order DWORD of size
        name);                   // Name of mapping object

    if (handle->mapping == NULL) {
        printf("Failed to create file mapping: %lu\n", GetLastError());
        return FALSE;
    }

    handle->ptr = MapViewOfFile(
        handle->mapping,         // Handle to mapping object
        FILE_MAP_ALL_ACCESS,     // Read/write permission
        0,                       // Offset high
        0,                       // Offset low
        size);           // Number of bytes to map

    if (handle->ptr == NULL) {
        CloseHandle(handle->mapping);
        printf("Failed to map view of file: %lu\n", GetLastError());
        return FALSE;
    }
    return TRUE;
}

gboolean siril_allocate_shm(void** shm_ptr_ptr,
							char* shm_name_ptr,
							size_t total_bytes,
							win_shm_handle_t *win_handle) {
	void *shm_ptr = NULL;
	snprintf(shm_name_ptr, 30, "%08x%08x%08x%04x", siril_random_int(), siril_random_int(), siril_random_int(), siril_random_int());
	*win_handle = (win_shm_handle_t){ NULL, NULL };
	if (!create_shared_memory_win32(shm_name_ptr, total_bytes, win_handle)) {
		return FALSE;
	}
	shm_ptr = win_handle->ptr;
	*shm_ptr_ptr = shm_ptr;
	return TRUE;
}

#else

gboolean siril_allocate_shm(void** shm_ptr_ptr,
							char* shm_name_ptr,
							size_t total_bytes,
							int *fd) {

	void *shm_ptr = NULL;
	snprintf(shm_name_ptr, 30, "/%08x%08x%08x%04x", siril_random_int(), siril_random_int(), siril_random_int(), siril_random_int());
	*fd = shm_open(shm_name_ptr, O_CREAT | O_RDWR | O_EXCL, S_IRUSR | S_IWUSR);
	if (*fd == -1) {
		siril_log_error(_("Invalid file descriptor after shm_open: %s\n"), strerror(errno));
		return FALSE;
	}

	if (*fd < 0) {
		siril_log_error(_("Invalid file descriptor after shm_open\n"));
		shm_unlink(shm_name_ptr);
		return FALSE;
	}

	// Round total_bytes up to page size
	long page_size = sysconf(_SC_PAGESIZE);
	if (page_size <= 0) {
		siril_log_error(_("Invalid page size reported\n"));
		shm_unlink(shm_name_ptr);
		return FALSE;
	}
	off_t aligned_size = (total_bytes + page_size - 1) & ~(page_size - 1);
	siril_log_debug("SHM allocation: Original size: %zu, Aligned size: %" G_GOFFSET_FORMAT ", Page size: %ld\n",
		   total_bytes, aligned_size, page_size);

	siril_log_debug("Truncating shm file to %lu bytes\n", total_bytes);

	// Truncate to ensure exact size
#ifdef __linux__
	// really allocate it: writing to it would otherwise kill us if /dev/shm is full
	int alloc_error = posix_fallocate(*fd, 0, aligned_size);
	if (alloc_error) {
		siril_log_error(_("Failed to set shared memory size (total_bytes: %ld): %s\n"), (long) aligned_size, strerror(alloc_error));
		close(*fd);
		shm_unlink(shm_name_ptr);
		return FALSE;
	}
#endif
	if (ftruncate(*fd, aligned_size) == -1) {
		siril_log_error(_("Failed to set shared memory size (total_bytes: %ld): %s\n"), aligned_size, strerror(errno));
		close(*fd);
		shm_unlink(shm_name_ptr);
		return FALSE;
	}

	// then mmap
	shm_ptr = mmap(NULL, (size_t) aligned_size, PROT_READ | PROT_WRITE,
				MAP_SHARED, *fd, 0);
	if (shm_ptr == MAP_FAILED) {
		siril_log_error(_("Failed to map shared memory: %s\n"), strerror(errno));
		close(*fd);
		shm_unlink(shm_name_ptr);
		return FALSE;
	}

	*shm_ptr_ptr = shm_ptr;
	return TRUE;
}
#endif

// Initialize tracking system
static void init_shm_tracking(Connection *conn) {
	if (!conn->g_shm_initialized) {
		g_mutex_init(&conn->g_shm_mutex);
		conn->g_shm_initialized = TRUE;
	}
}

// Track new allocation
#ifdef _WIN32
static void track_shm_allocation(Connection *conn, const char* shm_name, void* shm_ptr, size_t size, win_shm_handle_t* handle) {
#else
static void track_shm_allocation(Connection *conn, const char* shm_name, void* shm_ptr, size_t size, int fd) {
#endif
	if (!conn->g_shm_initialized) init_shm_tracking(conn);

	// Using g_new0 and copying 255 chars ensures the last byte is 0
	shm_allocation_t* allocation = g_new0(shm_allocation_t, 1);
	memcpy(allocation->shm_name, shm_name, 255);

	allocation->shm_ptr = shm_ptr;
	allocation->size = size;
#ifdef _WIN32
	allocation->handle = *handle;
#else
	allocation->fd = fd;
#endif
	g_mutex_lock(&conn->g_shm_mutex);
	conn->g_shm_allocations = g_slist_append(conn->g_shm_allocations, allocation);
	g_mutex_unlock(&conn->g_shm_mutex);
}

// Helper function to match allocation by name
static gint find_allocation_by_name(gconstpointer a, gconstpointer b) {
	const shm_allocation_t* allocation = a;
	const char* name = b;
	return strcmp(allocation->shm_name, name);
}

// Cleanup allocation
void cleanup_shm_allocation(Connection *conn, const char* shm_name) {
	if (!conn->g_shm_initialized) return;

	g_mutex_lock(&conn->g_shm_mutex);

	GSList* link = g_slist_find_custom(conn->g_shm_allocations, shm_name, find_allocation_by_name);
	if (link) {
		shm_allocation_t* allocation = link->data;
#ifdef _WIN32
		UnmapViewOfFile(allocation->shm_ptr);
		CloseHandle(allocation->handle.mapping);
#else
		munmap(allocation->shm_ptr, allocation->size);
		close(allocation->fd);
		shm_unlink(allocation->shm_name);
#endif
		conn->g_shm_allocations = g_slist_remove(conn->g_shm_allocations, allocation);
		g_free(allocation);
	} else {
		siril_log_debug("Error cleaning shared memory! No allocation found\n");
	}

	g_mutex_unlock(&conn->g_shm_mutex);
}

static void cleanup_all_shm_allocations(Connection *conn) {
	if (!conn->g_shm_initialized) return;
	g_mutex_lock(&conn->g_shm_mutex);
	GSList* current = conn->g_shm_allocations;
	while (current) {
		shm_allocation_t* allocation = current->data;
#ifdef _WIN32
		UnmapViewOfFile(allocation->shm_ptr);
		CloseHandle(allocation->handle.mapping);
#else
		munmap(allocation->shm_ptr, allocation->size);
		close(allocation->fd);
		shm_unlink(allocation->shm_name);
#endif
		g_free(allocation);
		current = current->next;
	}
	g_slist_free(conn->g_shm_allocations);
	conn->g_shm_allocations = NULL;
	g_mutex_unlock(&conn->g_shm_mutex);
}

void cleanup_shm_resources(Connection *conn) {
	cleanup_all_shm_allocations(conn);
	if (conn->g_shm_initialized) {
		g_mutex_clear(&conn->g_shm_mutex);
		conn->g_shm_initialized = FALSE;
	}
}

// Handle a request for pixel data. We record the allocated SHM
// but leave clearup for another command
shared_memory_info_t* handle_pixeldata_request(Connection *conn, fits *fit, rectangle region, gboolean as_preview, gboolean linked) {
	if (!fit || (fit->type == DATA_USHORT && !fit->data) || (fit->type == DATA_FLOAT && !fit->fdata)) {
		const char* error_msg = _("Failed to retrieve pixel data - no FITS image");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
	/* The region is supplied by the (possibly untrusted) script. Validate it
	 * against the image bounds before it is used to compute memcpy offsets,
	 * otherwise a crafted x/y/w/h reads arbitrary heap into shared memory that
	 * the script can read back. Comparisons use subtraction to avoid int
	 * overflow. */
	if (region.w <= 0 || region.h <= 0 ||
			region.x < 0 || region.y < 0 ||
			region.w > (int)fit->rx || region.h > (int)fit->ry ||
			region.x > (int)fit->rx - region.w ||
			region.y > (int)fit->ry - region.h) {
		const char* error_msg = _("Failed to retrieve pixel data - region exceeds image bounds");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
	region.y = fit->ry - region.y - region.h; // Flip vertically

	// Calculate total size of pixel data
	size_t total_bytes, row_bytes;
	if (as_preview) {
		row_bytes = region.w;
		total_bytes = row_bytes * fit->naxes[2] * region.h;
	} else if (fit->type == DATA_FLOAT) {
		row_bytes = region.w * sizeof(float);
		total_bytes = row_bytes * fit->naxes[2] * region.h;
	} else {
		row_bytes = region.w * sizeof(WORD);
		total_bytes = row_bytes * fit->naxes[2] * region.h;
	}

	// Generate unique name for shared memory and allocate it
	void* shm_ptr = NULL;
	char shm_name[256];
#ifdef _WIN32
	win_shm_handle_t win_handle;
	if (!siril_allocate_shm(&shm_ptr, shm_name, total_bytes, &win_handle)) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
#else
	char *shm_name_ptr = shm_name;
	int fd;
	if (!siril_allocate_shm(&shm_ptr, shm_name_ptr, total_bytes, &fd)) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
#endif

	// null check before memcpy
	if (shm_ptr == NULL) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
	if (as_preview) {
		fits stretched = {0};
		copyfits(fit, &stretched, CP_ALLOC | CP_FORMAT, -1);
		if (linked) {
			struct mtf_params params;
			find_linked_midtones_balance_default(fit, &params);
			params.do_red = params.do_green = params.do_blue = TRUE;
			apply_linked_mtf_to_fits(fit, &stretched, params, TRUE);
		} else {
			struct mtf_params params[3];
			find_unlinked_midtones_balance_default(fit, params);
			apply_unlinked_mtf_to_fits(fit, &stretched, params);
		}
		// Copy data from gfit to shared memory
		int top = region.y + region.h;
		int right = region.x + region.w;
		uint8_t *shm_byte_ptr = (uint8_t*) shm_ptr;
		if (fit->type == DATA_FLOAT) {
#pragma omp parallel for collapse(2) num_threads(com.max_thread)
			for (int chan = 0; chan < fit->naxes[2]; chan++) {
				for (int i = region.y; i < top; i++) {
					int rowindex = i * fit->rx;
					int dest_row_start = (i - region.y) * region.w;
					int dest_chan_start = chan * region.w * region.h;

					for (int j = region.x; j < right; j++) {
						int dest_index = (j - region.x) + dest_row_start + dest_chan_start;
						shm_byte_ptr[dest_index] = roundf_to_BYTE(UCHAR_MAX_SINGLE * stretched.fpdata[chan][j + rowindex]);
					}
				}
			}
		} else {
#pragma omp parallel for collapse(2) num_threads(com.max_thread)
			for (int chan = 0; chan < fit->naxes[2]; chan++) {
				for (int i = region.y; i < top; i++) {
					int rowindex = i * fit->rx;
					int dest_row_start = (i - region.y) * region.w;
					int dest_chan_start = chan * region.w * region.h;

					for (int j = region.x; j < right; j++) {
						int dest_index = (j - region.x) + dest_row_start + dest_chan_start;
						shm_byte_ptr[dest_index] = roundw_to_BYTE(stretched.pdata[chan][j + rowindex]);
					}
				}
			}
		}
		clearfits(&stretched);
	} else {
		// Copy data from gfit to shared memory
		size_t index = 0;
		int top = region.y + region.h;
		if (fit->type == DATA_FLOAT) {
			for (int chan = 0 ; chan < fit->naxes[2] ; chan++) {
				for (int i = region.y ; i < top ; i++) {
					memcpy((char*)shm_ptr + index, fit->fpdata[chan] + (i * fit->rx + region.x), region.w * sizeof(float));
					index += row_bytes;
				}
			}
		} else {
			for (int chan = 0 ; chan < fit->naxes[2] ; chan++) {
				for (int i = region.y ; i < top ; i++) {
					memcpy((char*)shm_ptr + index, fit->pdata[chan] + (i * fit->rx + region.x), region.w * sizeof(WORD));
					index += row_bytes;
				}
			}
		}
	}

	// Track this allocation
	// Both sides have to munmap, close and unlink the shm for it to be deallocated entirely.
	// We can't do this immmediately as we don't know when the python side has opened it, so we
	// track it and wait for a CMD_RELEASE_SHM with the shm_name to release
#ifdef _WIN32
	track_shm_allocation(conn, shm_name, shm_ptr, total_bytes, &win_handle);
#else
	track_shm_allocation(conn, shm_name, shm_ptr, total_bytes, fd);
#endif

	// Prepare shared memory info structure
	shared_memory_info_t *info = calloc(1, sizeof(shared_memory_info_t));
	*info = (shared_memory_info_t) {
		.size = total_bytes,
		.data_type = (fit->type == DATA_FLOAT) ? 1 : 0,
		.width = region.w,
		.height = region.h,
		.channels = fit->naxes[2]
	};
	memcpy(info->shm_name, shm_name, strlen(shm_name)); // Safe copy with implicit null termination

	return info;
}

shared_memory_info_t* handle_rawdata_request(Connection *conn, void* data, size_t total_bytes) {
	if (total_bytes == 0) {
		const char* error_msg = _("Incorrect memory region specification");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}

	// Generate unique name for shared memory and allocate it
	void* shm_ptr = NULL;
	char shm_name[256];
#ifdef _WIN32
	win_shm_handle_t win_handle = { NULL, NULL };
	if (!siril_allocate_shm(&shm_ptr, shm_name, total_bytes, &win_handle)) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
#else
	int fd;
	if (!siril_allocate_shm(&shm_ptr, shm_name, total_bytes, &fd)) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}
#endif

	// null check before memcpy
	if (shm_ptr == NULL) {
		const char* error_msg = _("Failed to allocate shared memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return NULL;
	}

	// Copy data to shared memory
	if (data)
		memcpy(shm_ptr, data, total_bytes);
	else // for where Siril just requests the shm, provide it zeroed
		memset(shm_ptr, 0, total_bytes);

	// Track this allocation
#ifdef _WIN32
	track_shm_allocation(conn, shm_name, shm_ptr, total_bytes, &win_handle);
#else
	track_shm_allocation(conn, shm_name, shm_ptr, total_bytes, fd);
#endif

	// Prepare shared memory info structure
	shared_memory_info_t *info = calloc(1, sizeof(shared_memory_info_t));
	*info = (shared_memory_info_t) {
		.size = total_bytes,
		.data_type = 0,
		.width = 0,
		.height = 0,
		.channels = 0
	};
	memcpy(info->shm_name, shm_name, strlen(shm_name));

	// Send shared memory info to Python
	return info;
}

/* If answer_success is FALSE only the failures are answered, the caller has something
 * else to do before. */
gboolean handle_set_pixeldata_request(Connection *conn, fits *fit, const char* payload, size_t payload_length, gboolean answer_success) {
	if (fit == gfit && !conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the current image. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	if (!single_image_is_loaded() && !sequence_is_loaded()) {
		const char* error_msg = _("No image or sequence loaded: set_pixel_data() can only be used to update a loaded image, not to create a new one");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	if (payload_length != sizeof(incoming_image_info_t)) {
		const char* error_msg = _("Invalid image info size");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	incoming_image_info_t* info = (incoming_image_info_t*)payload;
	info->shm_name[sizeof(info->shm_name) - 1] = '\0';
	info->width = GUINT32_FROM_BE(info->width);
	info->height = GUINT32_FROM_BE(info->height);
	info->channels = GUINT32_FROM_BE(info->channels);
	info->size = GUINT64_FROM_BE(info->size);
	if (info->size > get_available_memory() / 2) {
		const char* error_msg = _("Invalid image size: exceeds memory limit");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}
	info->data_type = GUINT32_FROM_BE(info->data_type);
	// Validate image dimensions and format. The width/height cap is deliberately
	// far larger than any real image (100000 x 100000 = 1e10 px) but bounds the
	// untrusted dimensions so width*height*channels cannot overflow below.
	if (info->width == 0 || info->height == 0 || info->channels == 0 ||
		info->channels > 3 || info->size == 0 ||
		info->width > 100000 || info->height > 100000) {
		gchar size_str[32];
		g_snprintf(size_str, sizeof(size_str), "%" G_GUINT64_FORMAT, info->size);
		gchar *error_msg = g_strdup_printf(_("Invalid image dimensions or format: w = %u, h = %u, c = %u, size = %s"), info->width, info->height, info->channels, size_str);

		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		g_free(error_msg);
		return FALSE;
	}
	if (info->channels == 2) {
		const char* error_msg = _("An image has 1 or 3 channels, not 2");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}
	// Compute in 64-bit: the bare uint32 product would wrap before reaching size_t.
	size_t ncpixels = (size_t)info->width * info->height * info->channels;
	siril_log_debug("received w x h x c: %d x %d x %d\n", info->width, info->height, info->channels);
	size_t expected_size = ncpixels * (info->data_type == 0 ? sizeof(WORD) : sizeof(float));
	if (info->size != expected_size) {
		const char* error_msg = _("Error: image pixelbuffer does not match expected size");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error(_("Error in send_response: size mismatch\n"));
		return FALSE;
	}
	if (expected_size > get_available_memory() / 2) {
		const char* error_msg = _("Error: image dimensions exceed available memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error(_("Error in send_response: image exceeds available memory\n"));
		return FALSE;
	}

	if (fit == gfit && (fit->rx != info->width || fit->ry != info->height)
	    && is_current_image_flis() && !processing_is_reserved_for_replay()) {
		const flis_layer_t *lay = flis_layer_get_by_fit(fit);
		if (lay && !undo_keep_lmask(lay)) {
			undo_storage_refused(_("Changing the pixels"));
			const char *error_msg = _("The layer mask cannot be stored for undo. The disk of the swap folder may be full");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
		win_shm_handle_t win_handle = {NULL, NULL};
		HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
		if (mapping == NULL) {
			const char* error_msg = "Failed to open shared memory mapping";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
		if (shm_ptr == NULL) {
			CloseHandle(mapping);
			const char* error_msg = "Failed to map shared memory view";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		{
			MEMORY_BASIC_INFORMATION _shmmbi;
			if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
				UnmapViewOfFile(shm_ptr);
				CloseHandle(mapping);
				const char* error_msg = "Shared memory object is smaller than the declared size";
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		win_handle.mapping = mapping;
		win_handle.ptr = shm_ptr;
	#else
		int fd = shm_open(info->shm_name, O_RDONLY, 0);
		if (fd == -1) {
			const char* error_msg = _("Failed to open shared memory");
			siril_log_debug("SHM ERROR: %s\n", error_msg);
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		{
			struct stat _shmst;
			if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
				close(fd);
				const char* error_msg = _("Shared memory object is smaller than the declared size");
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
		if (shm_ptr == MAP_FAILED) {
			close(fd);
			const char* error_msg = _("Failed to map shared memory");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	#endif

	/* The new pixels come first: if there is no memory for them the image stays as
	 * it is.  Until the old ones are freed below there are both in memory. */
	void *pixels = malloc(expected_size);
	if (!pixels) {
		#ifdef _WIN32
			UnmapViewOfFile(shm_ptr);
			CloseHandle(win_handle.mapping);
		#else
			munmap(shm_ptr, info->size);
			close(fd);
		#endif
		const char* error_msg = _("Failed to allocate image buffer");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	/* NDE baseline: a script is about to overwrite the document's
	 * pixels — snapshot the pre-op pixels NOW, before the free below wipes
	 * them.  Only for the document image (fit == gfit).  The record captured
	 * further down is Tier B (opaque), so this baseline is never used for
	 * replay of the python step itself, but it seeds the item's checkpoint
	 * for any Tier-A op captured after it.  A script has it already. */
	if (fit == gfit && !nde_script_is_origin())
		nde_checkpoint_baseline_ensure(fit, nde_checkpoint_active_item_id());

	fit->type = DATA_UNSUPPORTED; // prevents a potential crash in on_drawingarea_motion_notify_event while we are messing with gfit
	free(fit->data);
	free(fit->fdata);
	fit->data = NULL;
	fit->fdata = NULL;
	const size_t plane = (size_t)info->width * info->height;
	const gboolean colour = info->channels == 3;
	if (info->data_type == 0) { // WORD data
		fit->data = pixels;
		for (int i = 0; i < 3; i++) {
			fit->pdata[i] = fit->data + (colour ? i * plane : 0);
			fit->fpdata[i] = NULL;
		}
	} else { // FLOAT data
		fit->fdata = pixels;
		for (int i = 0; i < 3; i++) {
			fit->fpdata[i] = fit->fdata + (colour ? i * plane : 0);
			fit->pdata[i] = NULL;
		}
	}

	memcpy(pixels, shm_ptr, expected_size);
	invalidate_stats_from_fit(fit);

	if (info->channels != fit->naxes[2])
		full_stats_invalidation_from_fit(fit);	// allocated again with the new number of channels
	// Update gfit metadata
	fit->type = info->data_type ? DATA_FLOAT : DATA_USHORT;
	if (info->data_type)
		fit->bitpix = FLOAT_IMG;
	const gboolean resized = fit->rx != info->width || fit->ry != info->height;
	fit->rx = fit->naxes[0] = info->width;
	fit->ry = fit->naxes[1] = info->height;
	fit->naxis = (info->channels == 3) ? 3 : 2;
	fit->naxes[2] = info->channels;
	/* The masks describe the replaced pixels.  A processing mask does not even
	 * carry its dimensions: kept, it would be read past its end. */
	if (resized && fit->mask) {
		siril_log_warning(_("The image was replaced by one of a different size: its mask has been removed\n"));
		free_mask(fit->mask);
		fit->mask = NULL;
		set_mask_active(fit, FALSE);
	}
	/* A replay runs the script on pixels lent to the image; what it does to
	 * the layer is settled when its result is committed. */
	if (resized && fit == gfit && is_current_image_flis() &&
	    !processing_is_reserved_for_replay()) {
		flis_stack_writer_lock();
		flis_layer_t *lay = flis_layer_get_by_fit(fit);
		if (lay)
			undo_layer_resized(lay, 0, 0);
		/* it fits the later pixels while steps are inserted */
		if (nde_true_image(fit) == fit)
			flis_layer_drop_unfitting_lmask(lay);
		flis_stack_writer_unlock();
	}
	/* Only a mono layer has a tint */
	const flis_layer_t *lost_tint = NULL;
	if (info->channels == 3 && fit == gfit && is_current_image_flis() &&
	    !processing_is_reserved_for_replay()) {
		flis_stack_writer_lock();
		flis_layer_t *lay = flis_layer_get_by_fit(fit);
		if (lay && lay->has_tint) {
			lay->has_tint = FALSE;
			lay->layer_tint = (flis_tint_t){ 1.0, 1.0, 1.0 };
			lost_tint = lay;
		}
		flis_stack_writer_unlock();
	}
	if (lost_tint && !nde_script_step_note_lost_tint())
		nde_compositing_record_lost_tint(lost_tint);
	// Cleanup shared memory
	#ifdef _WIN32
		UnmapViewOfFile(shm_ptr);
		CloseHandle(win_handle.mapping);
	#else
		munmap(shm_ptr, info->size);
		close(fd);
	#endif

	/* NDE provenance: a script rewrote the document's pixels.
	 * Only capture for the document image (fit == gfit); the handlers can also
	 * write to non-gfit fits, which carry no provenance log.  Tier B (opaque):
	 * no replayable params exist and no script name is on the Connection.
	 * Runs on the python-comm worker thread while thread_claimed; the append
	 * is leaf-mutex-safe from any thread. */
	if (fit == gfit) {
		if (processing_is_reserved_for_replay()) {
			/* A Tier-C replay re-run reproduces an existing record */
		} else if (!nde_script_is_origin()) {
			/* else it is in the step opened before the write: never one
			 * record per set_pixeldata call */
			nde_capture_opaque("python.set_pixeldata", NDE_SCOPE_LAYER,
			                   nde_capture_target_item(),
			                   _("Python script pixel update"), fit);
		} else {
			nde_script_add_card(fit, NULL);
		}
	}

	// In all cases we have now finished with the shm and closed and unlinked it.
	// On receipt of the response, python will also close and unlink the shm in its
	// finally: block.
	return !answer_success || send_response(conn, STATUS_OK, NULL, 0);
}

/* NDE provenance: a script set/updated the document's mask.
 * Only for the document image (fit == gfit); Tier B (opaque). */
static void record_mask_change(const fits *fit) {
	if (fit != gfit)
		return;
	if (processing_is_reserved_for_replay()) {
		/* Replay re-runs reproduce an existing record */
	} else if (nde_script_is_origin()) {
		/* In the step opened before the write.  The comparison of the
		 * pixels does not see a mask. */
		nde_script_step_note_mask();
		nde_script_add_card(NULL, NULL);
	} else {
		nde_capture_opaque("python.set_mask", NDE_SCOPE_LAYER,
		                   nde_capture_target_item(),
		                   _("Python script mask update"), fit);
	}
}

gboolean handle_set_image_mask_request(Connection *conn, fits *fit, incoming_image_info_t* info) {
	if (fit == gfit && !conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the current image mask. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	if (!single_image_is_loaded()) {
		const char* error_msg = _("No image loaded: set_image_mask() can only be used to create or update the mask of a loaded single image");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Convert from network byte order to host byte order
	info->width = GUINT32_FROM_BE(info->width);
	info->height = GUINT32_FROM_BE(info->height);
	// info->size already converted in the switch case, so skip here

	if (info->size > get_available_memory() / 2) {
		const char* error_msg = _("Invalid mask size: exceeds memory limit");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}
	info->data_type = GUINT32_FROM_BE(info->data_type);
	uint8_t bitpix = (uint8_t) info->data_type;
	// Validate image dimensions and format
	if (info->width != fit->rx || info->height != fit->ry || info->size == 0 ||
	(bitpix != 8 && bitpix != 16 && bitpix != 32)) {
		gchar size_str[32];
		g_snprintf(size_str, sizeof(size_str), "%" G_GUINT64_FORMAT, info->size);
		gchar *error_msg = g_strdup_printf(_("Invalid mask dimensions or format: w = %u, h = %u, bitpix = %u, size = %s"), info->width, info->height, info->data_type, size_str);

		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		g_free(error_msg);
		return FALSE;
	}
	// Compute and sanitize ncpixels
	size_t npixels = info->width * info->height;
	siril_log_debug("received w x h: %d x %d\n", info->width, info->height);
	size_t expected_size = npixels * (bitpix >> 3); // divide by 8
	if (info->size != expected_size) {
		const char* error_msg = _("Error: mask buffer does not match expected size");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error(_("Error in send_response: size mismatch\n"));
		return FALSE;
	}
	if (expected_size > get_available_memory() / 2) {
		const char* error_msg = _("Error: mask exceeds available memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error(_("Error in send_response: mask exceeds available memory\n"));
		return FALSE;
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
		win_shm_handle_t win_handle = {NULL, NULL};
		HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
		if (mapping == NULL) {
			const char* error_msg = "Failed to open shared memory mapping";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
		if (shm_ptr == NULL) {
			CloseHandle(mapping);
			const char* error_msg = "Failed to map shared memory view";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		{
			MEMORY_BASIC_INFORMATION _shmmbi;
			if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
				UnmapViewOfFile(shm_ptr);
				CloseHandle(mapping);
				const char* error_msg = "Shared memory object is smaller than the declared size";
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		win_handle.mapping = mapping;
		win_handle.ptr = shm_ptr;
	#else
		int fd = shm_open(info->shm_name, O_RDONLY, 0);
		if (fd == -1) {
			const char* error_msg = _("Failed to open shared memory");
			siril_log_debug("SHM ERROR: %s\n", error_msg);
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
		{
			struct stat _shmst;
			if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
				close(fd);
				const char* error_msg = _("Shared memory object is smaller than the declared size");
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
		if (shm_ptr == MAP_FAILED) {
			close(fd);
			const char* error_msg = _("Failed to map shared memory");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	#endif

	gboolean alloc_err = FALSE;
	// Allocate new image buffer
	if (!fit->mask) {
		fit->mask = calloc(1, sizeof(mask_t));
		if (!fit->mask) {
			PRINT_ALLOC_ERR;
			alloc_err = TRUE;
		}
	}
	if (!alloc_err) {
		if (fit->mask->data)
			free(fit->mask->data);
		fit->mask->data = malloc(fit->rx * fit->ry * (bitpix >> 3));
		if (!fit->mask->data) {
			PRINT_ALLOC_ERR;
			alloc_err = TRUE;
		}
	}
	if (alloc_err) {
		#ifdef _WIN32
			UnmapViewOfFile(shm_ptr);
			CloseHandle(win_handle.mapping);
		#else
			munmap(shm_ptr, info->size);
			close(fd);
		#endif
		const char* error_msg = _("Failed to allocate image buffer");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Copy data from shared memory to gfit
	size_t total_bytes = expected_size;

	memcpy(fit->mask->data, (char*) shm_ptr, total_bytes);
	fit->mask->bitpix = bitpix;

	// Cleanup shared memory
	#ifdef _WIN32
		UnmapViewOfFile(shm_ptr);
		CloseHandle(win_handle.mapping);
	#else
		munmap(shm_ptr, info->size);
		close(fd);
	#endif

	set_mask_active(fit, TRUE);

	record_mask_change(fit);

	// In all cases we have now finished with the shm and closed and unlinked it.
	// On receipt of the response, python will also close and unlink the shm in its
	// finally: block.
	return send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_save_image_file_request(Connection *conn, const char* payload, size_t payload_length) {
	if (payload_length != sizeof(save_image_info_t)) {
		const char* error_msg = _("Invalid save image info size");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		return FALSE;
	}

	save_image_info_t* info = (save_image_info_t*)payload;
	info->image_shm_name[sizeof(info->image_shm_name) - 1] = '\0';
	info->header_shm_name[sizeof(info->header_shm_name) - 1] = '\0';
	info->filename[sizeof(info->filename) - 1] = '\0';

	// Convert from network byte order
	info->width = GUINT32_FROM_BE(info->width);
	info->height = GUINT32_FROM_BE(info->height);
	info->channels = GUINT32_FROM_BE(info->channels);
	info->data_type = GUINT32_FROM_BE(info->data_type);
	info->image_size = GUINT64_FROM_BE(info->image_size);
	info->header_size = GUINT64_FROM_BE(info->header_size);

	// Validate image dimensions and format. The width/height cap is far larger
	// than any real image but bounds the untrusted dimensions so the pixel-count
	// products below cannot overflow.
	if (info->width == 0 || info->height == 0 || info->channels == 0 ||
		info->channels > 3 || info->image_size == 0 ||
		info->width > 100000 || info->height > 100000) {
		gchar size_str[32];
		g_snprintf(size_str, sizeof(size_str), "%" G_GUINT64_FORMAT, info->image_size);
		gchar *error_msg = g_strdup_printf(_("Invalid image dimensions or format: w = %u, h = %u, c = %u, size = %s"),
										info->width, info->height, info->channels, size_str);
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		g_free(error_msg);
		return FALSE;
	}

	// Validate size; compute in 64-bit (the bare uint32 product would wrap).
	size_t ncpixels = (size_t)info->width * info->height * info->channels;
	size_t expected_size = ncpixels * (info->data_type == 0 ? sizeof(WORD) : sizeof(float));

	if (info->image_size != expected_size) {
		const char* error_msg = _("Error: image pixelbuffer does not match expected size");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		return FALSE;
	}

	if (expected_size > get_available_memory() / 2) {
		const char* error_msg = _("Error: image dimensions exceed available memory");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		return FALSE;
	}

	// Open shared memory for image data
	void* shm_data_ptr = NULL;
	#ifdef _WIN32
		win_shm_handle_t win_data_handle = {NULL, NULL};
		HANDLE data_mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->image_shm_name);
		if (data_mapping == NULL) {
			const char* error_msg = "Failed to open shared memory mapping for image data";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		shm_data_ptr = MapViewOfFile(data_mapping, FILE_MAP_READ, 0, 0, info->image_size);
		if (shm_data_ptr == NULL) {
			CloseHandle(data_mapping);
			const char* error_msg = "Failed to map shared memory view for image data";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		{
			MEMORY_BASIC_INFORMATION _shmmbi;
			if (VirtualQuery(shm_data_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->image_size) {
				UnmapViewOfFile(shm_data_ptr);
				CloseHandle(data_mapping);
				const char* error_msg = "Shared memory object is smaller than the declared size";
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		win_data_handle.mapping = data_mapping;
		win_data_handle.ptr = shm_data_ptr;
	#else
		int data_fd = shm_open(info->image_shm_name, O_RDONLY, 0);
		if (data_fd == -1) {
			const char* error_msg = _("Failed to open shared memory for image data");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		{
			struct stat _shmst;
			if (fstat(data_fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->image_size) {
				close(data_fd);
				const char* error_msg = _("Shared memory object is smaller than the declared size");
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		shm_data_ptr = mmap(NULL, info->image_size, PROT_READ, MAP_SHARED, data_fd, 0);
		if (shm_data_ptr == MAP_FAILED) {
			close(data_fd);
			const char* error_msg = _("Failed to map shared memory for image data");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
	#endif

	// Open shared memory for header
	void* shm_header_ptr = NULL;
	#ifdef _WIN32
		win_shm_handle_t win_header_handle = {NULL, NULL};
		HANDLE header_mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->header_shm_name);
		if (header_mapping == NULL) {
			#ifdef _WIN32
				UnmapViewOfFile(shm_data_ptr);
				CloseHandle(win_data_handle.mapping);
			#else
				munmap(shm_data_ptr, info->image_size);
				close(data_fd);
			#endif
			const char* error_msg = "Failed to open shared memory mapping for header";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		shm_header_ptr = MapViewOfFile(header_mapping, FILE_MAP_READ, 0, 0, info->header_size);
		if (shm_header_ptr == NULL) {
			CloseHandle(header_mapping);
			#ifdef _WIN32
				UnmapViewOfFile(shm_data_ptr);
				CloseHandle(win_data_handle.mapping);
			#else
				munmap(shm_data_ptr, info->image_size);
				close(data_fd);
			#endif
			const char* error_msg = "Failed to map shared memory view for header";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		{
			MEMORY_BASIC_INFORMATION _shmmbi;
			if (VirtualQuery(shm_header_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->header_size) {
				UnmapViewOfFile(shm_header_ptr);
				CloseHandle(header_mapping);
				const char* error_msg = "Shared memory object is smaller than the declared size";
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		win_header_handle.mapping = header_mapping;
		win_header_handle.ptr = shm_header_ptr;
	#else
		int header_fd = shm_open(info->header_shm_name, O_RDONLY, 0);
		if (header_fd == -1) {
			munmap(shm_data_ptr, info->image_size);
			close(data_fd);
			const char* error_msg = _("Failed to open shared memory for header");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
		{
			struct stat _shmst;
			if (fstat(header_fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->header_size) {
				close(header_fd);
				const char* error_msg = _("Shared memory object is smaller than the declared size");
				if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
					siril_log_error("Error in send_response\n");
				return FALSE;
			}
		}
		shm_header_ptr = mmap(NULL, info->header_size, PROT_READ, MAP_SHARED, header_fd, 0);
		if (shm_header_ptr == MAP_FAILED) {
			close(header_fd);
			munmap(shm_data_ptr, info->image_size);
			close(data_fd);
			const char* error_msg = _("Failed to map shared memory for header");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
			return FALSE;
		}
	#endif

	// Allocate stack-based fits structure
	fits fit = { 0 };
	gboolean alloc_err = FALSE;

	// Allocate image buffer
	if (info->data_type == 0) { // WORD data
		fit.pdata[2] = fit.pdata[1] = fit.pdata[0] = fit.data = calloc(ncpixels, sizeof(WORD));
		if (!fit.data) {
			alloc_err = TRUE;
		} else {
			for (int i = 0; i < info->channels; i++) {
				fit.pdata[i] = fit.data + (size_t)i * info->width * info->height;
			}
		}
	} else { // FLOAT data
		fit.fpdata[2] = fit.fpdata[1] = fit.fpdata[0] = fit.fdata = calloc(ncpixels, sizeof(float));
		if (!fit.fdata) {
			alloc_err = TRUE;
		} else {
			for (int i = 0; i < info->channels; i++) {
				fit.fpdata[i] = fit.fdata + (size_t)i * info->width * info->height;
			}
		}
	}

	if (alloc_err) {
		#ifdef _WIN32
			UnmapViewOfFile(shm_header_ptr);
			CloseHandle(win_header_handle.mapping);
			UnmapViewOfFile(shm_data_ptr);
			CloseHandle(win_data_handle.mapping);
		#else
			munmap(shm_header_ptr, info->header_size);
			close(header_fd);
			munmap(shm_data_ptr, info->image_size);
			close(data_fd);
		#endif
		const char* error_msg = _("Failed to allocate image buffer");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		clearfits(&fit);
		return FALSE;
	}

	// Copy data from shared memory to fit
	if (info->data_type == 0) {  // WORD data
		memcpy(fit.data, (char*)shm_data_ptr, info->image_size);
	} else {  // float data
		memcpy(fit.fdata, (char*)shm_data_ptr, info->image_size);
	}

	// Parse and apply header
	char *header = (char*)shm_header_ptr;
	if (fits_parse_header_str(&fit, header)) {
		clearfits(&fit);
		// Cleanup shared memory
#ifdef _WIN32
		UnmapViewOfFile(shm_header_ptr);
		CloseHandle(win_header_handle.mapping);
		UnmapViewOfFile(shm_data_ptr);
		CloseHandle(win_data_handle.mapping);
#else
		munmap(shm_header_ptr, info->header_size);
		close(header_fd);
		munmap(shm_data_ptr, info->image_size);
		close(data_fd);
#endif
		siril_log_debug("Error parsing FITS header in save_image_to_file()\n");
		const char* error_msg = _("Error: could not parse FITS header string");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		return FALSE;
	}

	// Set fit metadata
	fit.type = info->data_type ? DATA_FLOAT : DATA_USHORT;
	fit.rx = fit.naxes[0] = info->width;
	fit.ry = fit.naxes[1] = info->height;
	fit.naxis = (info->channels == 3) ? 3 : 2;
	fit.naxes[2] = info->channels;
	fit.bitpix = fit.type == DATA_FLOAT ? FLOAT_IMG : USHORT_IMG;


	// Save the fit structure to disk using info->filename
	siril_log_debug("Saving image to file: %s\n", info->filename);
	int save_failed = savefits(info->filename, &fit);

	// Cleanup shared memory
#ifdef _WIN32
	UnmapViewOfFile(shm_header_ptr);
	CloseHandle(win_header_handle.mapping);
	UnmapViewOfFile(shm_data_ptr);
	CloseHandle(win_data_handle.mapping);
#else
	munmap(shm_header_ptr, info->header_size);
	close(header_fd);
	munmap(shm_data_ptr, info->image_size);
	close(data_fd);
#endif

	// Cleanup fit structure
	clearfits(&fit);

	if (save_failed) {
		const char* error_msg = _("Error: could not save the image");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response\n");
		return FALSE;
	}
	return send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_plot_request(Connection* conn, const incoming_image_info_t* info) {
	// Extract save flag from width field
	gboolean save = (info->width != 0);
	gboolean display = (info->height != 0);

	// Open shared memory
	void* shm_ptr = NULL;
#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
#endif
	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Unpack the plot data
	siril_plot_data* plot_data = unpack_plot_data((uint8_t*) shm_ptr, info->size);

	// Cleanup shared memory
#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
#else
	munmap(shm_ptr, info->size);
	close(fd);
#endif

	// Plot the data in a siril_plot_window
	if (plot_data) {
		// Generate the plot window
		if (display)
			gui_iface.show_siril_plot(plot_data);

		// Handle save functionality
		if (save) {
			const char *ext = get_filename_ext(plot_data->savename);
			gchar *lext = NULL;
			if (ext)
				lext = g_utf8_strdown(ext, -1);
			else
				lext = g_strdup("png");
			gchar *basepath = remove_extension_from_path(plot_data->savename);
			gchar *filename = NULL;
			int width = plot_data->width != 0 ? plot_data->width : SIRIL_PLOT_DISPLAY_WIDTH;
			int height = plot_data->height != 0 ? plot_data->height : SIRIL_PLOT_DISPLAY_HEIGHT;
			if (!g_strcmp0(lext, "png")) {
				// No timestamps are added: since this is for use with python, if timestamps are
				// required they must be added programatically in python. We just save what we
				// are given.
				filename = build_save_filename(basepath, ".png", plot_data->forsequence, FALSE);
				siril_plot_save_png(plot_data, filename, width, height);
			} else if (!g_strcmp0(lext, "dat")) {
				filename = build_save_filename(basepath, ".dat", plot_data->forsequence, FALSE);
				siril_plot_save_dat(plot_data, filename, FALSE);
			} else if (!g_strcmp0(lext, "cb")) {
				gui_iface.save_siril_plot_to_clipboard(plot_data, width, height);
			}
			else if (!g_strcmp0(lext, "svg")) {
#ifdef CAIRO_HAS_SVG_SURFACE
				filename = build_save_filename(basepath, ".svg", plot_data->forsequence, FALSE);
				siril_plot_save_svg(plot_data, filename, width, height);
#else
				siril_log_error(_("Error: Siril has been compiled with a version of Cairo "
					"that does not provide SVG surface support. Saving plots as SVG is not "
					"possible with this build.\n"));
#endif
			}
			siril_log_message(_("Saved plot to %s\n"), filename);
			g_free(basepath);
			g_free(filename);
			g_free(lext);
		}
	}
	if (!display) { // if we are displaying, we mustn't free the plot data here
		free_siril_plot_data(plot_data);
	}
	return send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_set_bgsamples_request(Connection* conn, const incoming_image_info_t* info, gboolean show_samples, gboolean recalculate) {
	if (!conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the background samples. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Open shared memory
	void* shm_ptr = NULL;
#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
#endif
	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Unpack the plot data
	size_t total_bytes = info->size;
	size_t nb_samples = total_bytes / sizeof(background_sample);
	background_sample* samples = (background_sample*) shm_ptr;

	// Build a list of the coords
	GSList *pts = NULL;

	// Reset the list in com.
	sample_mutex_lock();
	free_background_sample_list(com.grad_samples);
	com.grad_samples = NULL;
	// If we need to recalculate, build samples from the positions and call
	// add_background_samples
	if (recalculate) {
		for (int i = 0 ; i < nb_samples ; i++) {
			point* p = malloc(sizeof(point));
			memcpy(p, &samples[i].position, sizeof(point));
			pts = g_slist_append(pts, p);
		}
		com.grad_samples = add_background_samples(com.grad_samples, gfit, pts);
	}
	// Otherwise, create copies of each individual sample and add them directly
	// to com.grad_samples
	else {
		for (int i = 0 ; i < nb_samples ; i++) {
			background_sample *s = malloc(sizeof(background_sample));
			memcpy(s, (background_sample*) (samples + i), sizeof(background_sample));
			// protect against zero sample size
			s->size = s->size ? s->size : SAMPLE_SIZE;
			com.grad_samples = g_slist_append(com.grad_samples, s);
		}
	}
	sample_mutex_unlock();

	// Redraw if necessary
	if (show_samples && !com.headless) {
		gui_iface.redraw_image_sync(REDRAW_OVERLAY);
	}

	// Free the positions list
	g_slist_free_full(pts, free);

	// Cleanup shared memory
	#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
	#else
	munmap(shm_ptr, info->size);
	close(fd);
	#endif

	return send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_set_image_header_request(Connection* conn, fits *fit, const incoming_image_info_t* info) {
	if (!conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the image header. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
	#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	#endif
	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Unpack the FITS header string. The shared memory is not guaranteed to
	// contain a NUL within info->size bytes, so make a bounded, NUL-terminated
	// copy rather than scanning shm_ptr directly (which could over-read).
	char *header = g_strndup((const char*) shm_ptr, info->size);
	int header_parse_failed = fits_parse_header_str(fit, header);
	g_free(header);
	if (header_parse_failed) {
		const char* error_msg = _("Error: could not parse FITS header string");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_debug("Error in send_response()\n");
		goto cleanup;
	}
	update_fits_header(fit);

	gui_iface.update_menu_item();

cleanup:
	// Cleanup shared memory
	#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
	#else
	munmap(shm_ptr, info->size);
	close(fd);
	#endif

	return header_parse_failed ? FALSE : send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_set_iccprofile_request(Connection* conn, const incoming_image_info_t* info) {
	if (!conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the ICC profile. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
	#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	#endif
	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// install the bytes as the current image's ICC profile via the accessor
	current_image_set_icc_profile(cmsOpenProfileFromMem(shm_ptr, info->size));
	current_image_color_manage(current_icc_profile() != NULL);

	// Cleanup shared memory
	#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
	#else
	munmap(shm_ptr, info->size);
	close(fd);
	#endif

	return send_response(conn, STATUS_OK, NULL, 0);
}

gboolean handle_add_user_polygon_request(Connection* conn, const incoming_image_info_t* info) {
	// Check if image is loaded first
	if (!(single_image_is_loaded() || sequence_is_loaded())) {
		siril_log_debug("Failed to add user polygon: no image loaded\n");
		const char* error_msg = _("Failed to add user polygon: no image loaded");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		CloseHandle(mapping);
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
	#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	#endif

	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		#ifdef _WIN32
		UnmapViewOfFile(shm_ptr);
		CloseHandle(win_handle.mapping);
		#else
		munmap(shm_ptr, info->size);
		close(fd);
		#endif
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Deserialize the polygon from shared memory
	UserPolygon *polygon = deserialize_polygon((const uint8_t*) shm_ptr, info->size);

	// Cleanup shared memory
#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
#else
	munmap(shm_ptr, info->size);
	close(fd);
#endif

	gboolean result = FALSE;
	if (polygon) {
		int id = get_unused_polygon_id();
		polygon->id = id;
		/* the list is on the canvas, scripts use coordinates of the active layer */
		gint ox, oy;
		flis_active_layer_offset(&ox, &oy);
		for (int i = 0; i < polygon->n_points; i++) {
			polygon->points[i].x += ox;
			polygon->points[i].y += oy;
		}
		gui_iface.add_user_polygon_to_list(polygon);
		gui_iface.redraw_image(REDRAW_OVERLAY);
		int id_be = GINT32_TO_BE(id);
		result = send_response(conn, STATUS_OK, &id_be, 4);
	} else {
		siril_log_debug("Failed to deserialize user polygon\n");
		const char* error_msg = _("Failed to add user polygon");
		result = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	return result;
}

gboolean handle_mask_update_polygon_request(Connection* conn, const incoming_image_info_t* info) {
	if (!conn->thread_claimed) {
		const char* error_msg = _("Processing thread is not claimed: unable to update the current image mask. "
								"This is a script error: claim_thread() has either not been called or has failed, or "
								"the thread has been released too early.");
		if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
			siril_log_error("Error in send_response\n");
		return FALSE;
	}

	// Check if image is loaded first
	if (!(single_image_is_loaded() || sequence_is_loaded())) {
		siril_log_debug("Failed to modify mask with user polygon: no image loaded\n");
		const char* error_msg = _("Failed to modify mask with user polygon: no image loaded");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Open shared memory
	void* shm_ptr = NULL;
	#ifdef _WIN32
	win_shm_handle_t win_handle = {NULL, NULL};
	HANDLE mapping = OpenFileMapping(FILE_MAP_READ, FALSE, info->shm_name);
	if (mapping == NULL) {
		const char* error_msg = "Failed to open shared memory mapping";
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	shm_ptr = MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, info->size);
	if (shm_ptr == NULL) {
		CloseHandle(mapping);
		const char* error_msg = "Failed to map shared memory view";
		CloseHandle(mapping);
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		MEMORY_BASIC_INFORMATION _shmmbi;
		if (VirtualQuery(shm_ptr, &_shmmbi, sizeof(_shmmbi)) == 0 || _shmmbi.RegionSize < info->size) {
			UnmapViewOfFile(shm_ptr);
			CloseHandle(mapping);
			const char* error_msg = "Shared memory object is smaller than the declared size";
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	win_handle.mapping = mapping;
	win_handle.ptr = shm_ptr;
	#else
	int fd = shm_open(info->shm_name, O_RDONLY, 0);
	if (fd == -1) {
		const char* error_msg = _("Failed to open shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	{
		struct stat _shmst;
		if (fstat(fd, &_shmst) == -1 || (size_t)_shmst.st_size < info->size) {
			close(fd);
			const char* error_msg = _("Shared memory object is smaller than the declared size");
			if (!send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg)))
				siril_log_error("Error in send_response\n");
			return FALSE;
		}
	}
	shm_ptr = mmap(NULL, info->size, PROT_READ, MAP_SHARED, fd, 0);
	if (shm_ptr == MAP_FAILED) {
		close(fd);
		const char* error_msg = _("Failed to map shared memory");
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}
	#endif

	if (!shm_ptr) {
		const char* error_msg = _("Error: could not open shared memory");
		#ifdef _WIN32
		UnmapViewOfFile(shm_ptr);
		CloseHandle(win_handle.mapping);
		#else
		munmap(shm_ptr, info->size);
		close(fd);
		#endif
		return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	// Deserialize the polygon from shared memory
	UserPolygon *polygon = deserialize_polygon((const uint8_t*) shm_ptr, info->size);

	// Cleanup shared memory
#ifdef _WIN32
	UnmapViewOfFile(shm_ptr);
	CloseHandle(win_handle.mapping);
#else
	munmap(shm_ptr, info->size);
	close(fd);
#endif

	// Are we adding or subtracting?
	gboolean adding = (gboolean) info->width;

	gboolean result = FALSE;
	if (polygon) {
		/* a part of the step of the script, like a mask that it sets */
		if (single_image_is_loaded()
		    && nde_script_step_begin(nde_capture_target_item(), FALSE)
		    && !nde_script_step_store_start(_("Changing the mask"))) {
			free_user_polygon(polygon);
			const char *error_msg = _("The mask is not changed, because what the edit history needs could not be stored. "
					"The disk of the swap folder may be full");
			return send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
		}
		gui_iface.set_suppress_redraws(TRUE);
		fits *fit = gfit_writer_lock();
		if (!fit->mask) { // we need something to add the polygon to, so create a zeroes-like mask
			mask_create_zeroes_like(fit, get_default_mask_bitpix());
		}
		set_poly_in_mask(polygon, fit, adding);
		record_mask_change(fit);
		g_rw_lock_writer_unlock(&fit->rwlock);
		gui_iface.set_suppress_redraws(FALSE);
		free_user_polygon(polygon);
		gui_iface.queue_redraw_mask(TRUE); // mask data changed: tints are stale
		result = send_response(conn, STATUS_OK, NULL, 0);
	} else {
		siril_log_debug("Failed to deserialize user polygon\n");
		const char* error_msg = _("Failed to update mask with user polygon");
		result = send_response(conn, STATUS_ERROR, error_msg, strlen(error_msg));
	}

	return result;
}

// Monitor stdout stream
static gpointer monitor_stream_stdout(GDataInputStream *data_input) {

	gsize length = 0;
	gchar *buffer;
	GError *error = NULL;

	while ((buffer = g_data_input_stream_read_line_utf8(data_input, &length, NULL, &error))) {
		siril_log_message("%s\n", buffer);
		g_free(buffer);
	}

	if (error) {
		siril_log_error(_("Error reading stdout: %s\n"), error->message);
		g_error_free(error);
	}

	g_object_unref(data_input);
	return NULL;
}

// Monitor stderr stream
static gpointer monitor_stream_stderr(GDataInputStream *data_input) {

	gsize length = 0;
	gchar *buffer;
	GError *error = NULL;

	while ((buffer = g_data_input_stream_read_line_utf8(data_input, &length, NULL, &error))) {
//#ifdef __APPLE__
//		if (!g_strrstr(buffer, "resource_tracker"))
//#endif
			siril_log_error("%s\n", buffer);
		g_free(buffer);
	}

	if (error) {
		siril_log_error(_("Error reading stderr: %s\n"), error->message);
		g_error_free(error);
	}

	g_object_unref(data_input);
	return NULL;
}

// Function to get Python version from venv (could be called during venv activation)
gchar* get_venv_python_version(const gchar* venv_path) {
	gchar* python_path;
#ifdef _WIN32
	python_path = g_build_filename(venv_path, "Scripts", PYTHON_EXE, NULL);
#else
	python_path = g_build_filename(venv_path, "bin", PYTHON_EXE, NULL);
#endif

	gchar* argv[] = { python_path, "-c", "import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}')", NULL };
	gchar* output = NULL;
	gint status;

	gboolean ok = g_spawn_sync(NULL, argv, NULL, G_SPAWN_SEARCH_PATH,
				NULL, NULL, &output, NULL, &status, NULL);

	g_free(python_path);

	if (ok && output) {
		g_strchomp(output);  // Remove trailing newline
		return output;
	}
	g_free(output);
	return NULL;
}

#ifdef _WIN32
static Connection* create_connection(const gchar *pipe_name) {
	Connection *conn = g_new0(Connection, 1);
	g_mutex_init(&conn->mutex);
	g_cond_init(&conn->condition);

	conn->pipe_handle = CreateNamedPipe(
		pipe_name,
		PIPE_ACCESS_DUPLEX,
		PIPE_TYPE_BYTE | PIPE_READMODE_BYTE | PIPE_WAIT,
		1,
		BUFFER_SIZE,
		BUFFER_SIZE,
		0,
		NULL
	);

	if (conn->pipe_handle == INVALID_HANDLE_VALUE) {
		siril_log_debug("Failed to create pipe: %lu\n", GetLastError());
		g_free(conn);
		return NULL;
	}

	return conn;
}

static gboolean wait_for_client(Connection *conn) {
	g_mutex_lock(&conn->mutex);
	conn->is_connected = FALSE;
	g_mutex_unlock(&conn->mutex);

	BOOL result = ConnectNamedPipe(conn->pipe_handle, NULL);
	if (!result && GetLastError() != ERROR_PIPE_CONNECTED) {
		siril_log_debug("Failed to connect to client: %lu\n", GetLastError());
		return FALSE;
	}

	g_mutex_lock(&conn->mutex);
	conn->is_connected = TRUE;
	g_mutex_unlock(&conn->mutex);

	return TRUE;
}

#else  // POSIX implementation

static Connection* create_connection(const gchar *socket_path) {
	Connection *conn = g_new0(Connection, 1);
	g_mutex_init(&conn->mutex);
	g_cond_init(&conn->condition);

	conn->server_fd = socket(AF_UNIX, SOCK_STREAM, 0);
	if (conn->server_fd == -1) {
		siril_log_debug("Failed to create socket: %s\n", g_strerror(errno));
		g_free(conn);
		return NULL;
	}

	struct sockaddr_un addr;
	memset(&addr, 0, sizeof(addr));
	addr.sun_family = AF_UNIX;
	strncpy(addr.sun_path, socket_path, sizeof(addr.sun_path) - 1);

	unlink(socket_path);  // Remove existing socket file if it exists

	if (bind(conn->server_fd, (struct sockaddr*)&addr, sizeof(addr)) == -1) {
		siril_log_debug("Failed to bind socket: %s\n", g_strerror(errno));
		close(conn->server_fd);
		g_free(conn);
		return NULL;
	}

	if (listen(conn->server_fd, 1) == -1) {
		siril_log_debug("Failed to listen on socket: %s\n", g_strerror(errno));
		close(conn->server_fd);
		unlink(socket_path);
		g_free(conn);
		return NULL;
	}

	conn->socket_path = g_strdup(socket_path);
	return conn;
}

static gboolean wait_for_client(Connection *conn) {
	g_mutex_lock(&conn->mutex);
	conn->is_connected = FALSE;
	g_mutex_unlock(&conn->mutex);

	conn->client_fd = accept(conn->server_fd, NULL, NULL);
	if (conn->client_fd == -1) {
		siril_log_debug("Failed to accept connection: %s\n", g_strerror(errno));
		return FALSE;
	}

	g_mutex_lock(&conn->mutex);
	conn->is_connected = TRUE;
	g_mutex_unlock(&conn->mutex);

	return TRUE;
}

#endif  // _WIN32

/**
* handle_client_communication function with message processing
*/
static gboolean handle_client_communication(Connection *conn) {
	gchar buffer[BUFFER_SIZE];

#ifdef _WIN32
	DWORD bytes_read = 0;

	while (!conn->should_stop) {
		if (!ReadFile(conn->pipe_handle, buffer, BUFFER_SIZE, &bytes_read, NULL) ||
			bytes_read == 0) {
			g_mutex_lock(&conn->mutex);
			conn->is_connected = FALSE;
			g_mutex_unlock(&conn->mutex);

			/* A client disconnect is not necessarily the end of the script:
			 * a single Python process may disconnect and reconnect on the same
			 * socket (e.g. an early CLI-mode probe).  Loop back into
			 * wait_for_client() and only stop when the process actually exits
			 * (signalled via should_stop by the teardown path). */
			DisconnectNamedPipe(conn->pipe_handle);
			return TRUE;
		}

		process_connection(conn, buffer, bytes_read);
	}

#else
	gssize bytes_read;

	while (!conn->should_stop) {
		bytes_read = read(conn->client_fd, buffer, BUFFER_SIZE - 1);
		buffer[BUFFER_SIZE - 1] = '\0'; // Explicitly NULL terminate the buffer for safety

		if (bytes_read <= 0) {
			if (bytes_read < 0) {
				siril_log_debug("Error reading from socket: %s\n", g_strerror(errno));
			}

			g_mutex_lock(&conn->mutex);
			conn->is_connected = FALSE;
			g_mutex_unlock(&conn->mutex);

			/* A client disconnect is not necessarily the end of the script:
			 * a single Python process may disconnect and reconnect on the same
			 * socket (e.g. an early CLI-mode probe).  Loop back into
			 * wait_for_client() and only stop when the process actually exits
			 * (signalled via should_stop by the teardown path). */
			close(conn->client_fd);
			conn->client_fd = -1;
			return TRUE;
		}
		process_connection(conn, buffer, bytes_read);
	}
#endif

	return !conn->should_stop;
}

static void cleanup_connection(Connection *conn) {
	if (!conn) return;

	g_mutex_lock(&conn->mutex);
	conn->should_stop = TRUE;
	conn->is_connected = FALSE;
	g_mutex_unlock(&conn->mutex);

#ifdef _WIN32
	if (conn->pipe_handle != INVALID_HANDLE_VALUE) {
		CloseHandle(conn->pipe_handle);
	}
#else
	if (conn->client_fd > 0) {
		close(conn->client_fd);
	}
	if (conn->server_fd > 0) {
		close(conn->server_fd);
	}
	if (conn->socket_path) {
		unlink(conn->socket_path);
		g_free(conn->socket_path);
	}
#endif

	g_mutex_clear(&conn->mutex);
	g_cond_clear(&conn->condition);
	g_free(conn);
}

/* Ask a running connection_worker to exit.  Does NOT free conn — that is done
 * by teardown_connection() once the worker has been joined.  Sets should_stop
 * and breaks a blocking wait_for_client()/read() so the worker leaves its loop.
 * Safe to call concurrently with the worker because the teardown owner holds
 * conn alive until after it joins the worker. */
static void signal_connection_stop(Connection *conn) {
	if (!conn)
		return;
	g_mutex_lock(&conn->mutex);
	conn->should_stop = TRUE;
	conn->is_connected = FALSE;
	g_mutex_unlock(&conn->mutex);
	/* a command of the script may be waiting for another one to release the image */
	processing_script_has_ended(conn, FALSE);
#ifdef _WIN32
	/* Cancel a blocking ConnectNamedPipe()/ReadFile() so the worker wakes. */
	if (conn->pipe_handle != INVALID_HANDLE_VALUE)
		CancelIoEx(conn->pipe_handle, NULL);
#else
	/* Break a blocking accept() on the listening socket, and a blocking read()
	 * on a still-connected client, so the worker re-checks should_stop. */
	if (conn->server_fd > 0)
		shutdown(conn->server_fd, SHUT_RDWR);
	if (conn->client_fd > 0)
		shutdown(conn->client_fd, SHUT_RDWR);
#endif
}

/* Final teardown of conn.  MUST be called only after the connection_worker
 * thread has been joined, so this is the sole remaining user of conn.  Releases
 * the processing thread if the script died holding it, frees shm and frees conn.
 */
static void teardown_connection(Connection *conn) {
	if (!conn)
		return;
	/* What the script changed last goes in the history, now that no command of
	 * it can be running any more and before anyone else gets the thread. */
	nde_script_end(conn);
	if (conn->thread_claimed) {
		/* Script exited/was killed without releasing the processing thread;
		 * release it now so the queue can drain and the busy state clears. */
		python_releases_thread();
		conn->thread_claimed = FALSE;
		gui_iface.set_progress(PROGRESS_RESET, PROGRESS_TEXT_RESET);
	}
	processing_script_has_ended(conn, TRUE);
	cleanup_shm_resources(conn);
	cleanup_connection(conn);  /* closes sockets, unlinks, clears mutex/cond, frees conn */
}

typedef struct {
	Connection *conn;
	GThread *worker;
} python_teardown_data;

/* Detached helper: stop the worker, join it, then tear conn down.  Used when
 * teardown is triggered from the GTK main loop (the child-watch), where joining
 * inline would deadlock a worker blocked in execute_idle_and_wait_for_it. */
static gpointer python_teardown_worker(gpointer p) {
	python_teardown_data *d = (python_teardown_data*)p;
	signal_connection_stop(d->conn);
	if (d->worker)
		g_thread_join(d->worker);
	teardown_connection(d->conn);
	g_free(d);
	return NULL;
}

/* Tear down a connection + its worker thread.  conn is never freed by the
 * worker itself; this is the single owner of the free, and it always joins the
 * worker first so nothing can use conn afterwards.  When called on the GTK main
 * thread the join is deferred to a detached helper to avoid deadlocking against
 * a processing job that needs the main loop. */
static void teardown_connection_and_worker(Connection *conn, GThread *worker) {
	if (!conn)
		return;
	if (g_main_context_is_owner(g_main_context_default())) {
		python_teardown_data *d = g_new0(python_teardown_data, 1);
		d->conn = conn;
		d->worker = worker;
		g_thread_unref(g_thread_new("python-teardown", python_teardown_worker, d));
	} else {
		signal_connection_stop(conn);
		if (worker)
			g_thread_join(worker);
		teardown_connection(conn);
	}
}

static gpointer connection_worker(gpointer data) {
	Connection *conn = (Connection*)data;
	/* Job submissions from this thread (a script's cmd()/IPC requests) must
	 * be attributed to the script, not the user — see the scope-suppression
	 * gates in processing.c. */
	processing_mark_python_comm_thread_of(conn);
	processing_set_script_kind(conn->script_kind);
	siril_log_debug("Python communication initialized...\n");
	while (!conn->should_stop) {
		if (wait_for_client(conn)) {
			handle_client_communication(conn);
		} else if (!conn->should_stop) {
			// Wait before retrying
			g_usleep(1000000);  // 1 second
		}
	}
	/* Do NOT free conn here: a single owner (teardown_connection_and_worker)
	 * frees it after joining this thread.  The worker keeps looping back into
	 * wait_for_client() across client disconnects (reconnection is supported)
	 * and only leaves the loop when should_stop is set by the teardown path on
	 * process exit. */
	siril_log_message(_("Python communication worker finished...\n"));
	return NULL;
}

typedef struct {
	gchar *venv_path;
	gchar *python_version;
	GHashTable *env_vars;
} PythonVenvInfo;

static gchar* build_venv_subdir_path(const gchar *venv_path, const gchar *subdir) {
#ifdef _WIN32
	// Windows: try Scripts first, then bin as fallback
	gchar *path = g_build_filename(venv_path, "Scripts", subdir, NULL);
	if (!g_file_test(path, G_FILE_TEST_EXISTS)) {
		g_free(path);
		path = g_build_filename(venv_path, "bin", subdir, NULL);
		if (!g_file_test(path, G_FILE_TEST_EXISTS)) {
			g_free(path);
			return NULL;
		}
	}
	return path;
#else
	// Unix: only bin directory
	gchar *path = g_build_filename(venv_path, "bin", subdir, NULL);
	if (!g_file_test(path, G_FILE_TEST_EXISTS)) {
		g_free(path);
		return NULL;
	}
	return path;
#endif
}

static gchar* find_venv_bin_dir(const gchar *venv_path) {
	return build_venv_subdir_path(venv_path, "");
}

static gchar* find_venv_python_exe(const gchar *venv_path, const gboolean verbose) {
	gchar *python_exe = build_venv_subdir_path(venv_path, PYTHON_EXE);
	if (!python_exe) {
		if (verbose) siril_log_debug("Error: python executable not found in the venv\n");
		return NULL;
	}
	return python_exe;
}

static gchar* get_setup_path(const gchar* module_dir) {
	return g_build_filename(module_dir, "pyproject.toml", NULL);
}

static version_number get_module_version(const gchar* filename, GError** error) {
	gchar* content = NULL;
	gsize length;
	gchar* version = NULL;
	version_number ver = { 0 };
	gboolean is_metadata;

	// Check if this is a METADATA file
	is_metadata = g_str_has_suffix(filename, "METADATA");

	// Read the entire file content
	if (!g_file_get_contents(filename, &content, &length, error)) {
		return ver;
	}

	// Create appropriate pattern based on file type
	const gchar* pattern = is_metadata ?
		"^Version:\\s*([^\\s]+)" :          // METADATA pattern
		"\\bversion\\s*=\\s*[\"']([^\"']+)[\"']"; // setup.py pattern

	GRegex* regex = g_regex_new(pattern,
							is_metadata ? 0 : G_REGEX_MULTILINE,
							0,
							error);
	if (regex == NULL) {
		g_free(content);
		return ver;
	}

	// Try to find the version match
	GMatchInfo* match_info;
	if (g_regex_match(regex, content, 0, &match_info)) {
		version = g_match_info_fetch(match_info, 1);
	} else {
		g_set_error(error,
				G_FILE_ERROR,
				G_FILE_ERROR_FAILED,
				"Version number not found in %s",
				is_metadata ? "METADATA" : "setup.py");
	}

	if (version) {
		ver = get_version_number_from_string(version);
	}

	// Clean up
	g_match_info_free(match_info);
	g_regex_unref(regex);
	g_free(content);
	g_free(version);

	return ver;
}

static version_number get_installed_module_version(const gchar* python_path, GError **error) {
	gchar *cmd = g_strdup(python_path);
	version_number ver = { 0 };
	gchar *stdout_data = NULL;
	gchar *stderr_data = NULL;
	gint exit_status;

	gchar *argv[] = { cmd, "-m", "pip", "show", "sirilpy", NULL };

	// Execute pip show command
	GError *spawn_error = NULL;
	if (!g_spawn_sync(NULL,  // Working directory (NULL = current)
					argv,
					NULL,  // Environment variables (NULL = inherit)
					G_SPAWN_SEARCH_PATH,
					NULL,  // Child setup function
					NULL,  // User data for child setup
					&stdout_data,
					&stderr_data,
					&exit_status,
					&spawn_error)) {
		g_set_error(error,
				G_FILE_ERROR,
				G_FILE_ERROR_FAILED,
				"Failed to execute pip: %s",
				spawn_error ? spawn_error->message : "Unknown error");
		g_clear_error(&spawn_error);
		g_free(cmd);
		return ver;
	}

	// Check if pip command was successful
	if (exit_status != 0) {
		g_set_error(error,
				G_FILE_ERROR,
				G_FILE_ERROR_FAILED,
				"pip command failed: %s",
				stderr_data ? stderr_data : "Unknown error");
		g_free(stdout_data);
		g_free(stderr_data);
		g_free(cmd);
		return ver;
	}

	// Create regex pattern for version
	GRegex *regex = g_regex_new("^Version:\\s*([^\\s]+)",
							G_REGEX_MULTILINE,
							0,
							error);
	if (regex == NULL) {
		g_free(stdout_data);
		g_free(stderr_data);
		g_free(cmd);
		return ver;
	}

	// Try to find the version match
	GMatchInfo *match_info = NULL;
	gchar *version = NULL;

	if (g_regex_match(regex, stdout_data, 0, &match_info)) {
		version = g_match_info_fetch(match_info, 1);
		g_match_info_free(match_info);
	} else {
		g_set_error(error,
				G_FILE_ERROR,
				G_FILE_ERROR_FAILED,
				"Version number not found in pip output");
	}

	if (version) {
		ver = get_version_number_from_string(version);
	}

	// Clean up
	g_regex_unref(regex);
	g_free(stdout_data);
	g_free(stderr_data);
	g_free(cmd);
	g_free(version);

	return ver;
}

static gboolean validate_python_version(const gchar *python_exe, GError **error) {
	gchar *argv[] = {
		(gchar *)python_exe,
		"-c",
		"import sys; print(f'{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}')",
		NULL
	};

	gchar *stdout_data = NULL;
	gchar *stderr_data = NULL;
	gint exit_status;
	GError *local_error = NULL;

	if (!g_spawn_sync(NULL, argv, NULL,
					G_SPAWN_SEARCH_PATH | G_SPAWN_STDERR_TO_DEV_NULL,
					NULL, NULL,
					&stdout_data, NULL,
					&exit_status, &local_error)) {
		if (local_error) {
			g_propagate_error(error, local_error);
		} else {
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
					"Failed to execute Python");
		}
		g_free(stdout_data);
		g_free(stderr_data);
		return FALSE;
	}

	if (exit_status != 0) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Python version check failed");
		g_free(stdout_data);
		g_free(stderr_data);
		return FALSE;
	}

	if (stdout_data)
		g_strstrip(stdout_data);

	// Validate we got some output
	if (!stdout_data || strlen(stdout_data) == 0) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Python version check returned empty output");
		g_free(stdout_data);
		g_free(stderr_data);
		return FALSE;
	}

	version_number ver = get_version_number_from_string(stdout_data);
	g_free(stdout_data);
	g_free(stderr_data);

	// Require Python >= 3.9
	if (ver.major_version < 3 || (ver.major_version == 3 && ver.minor_version < 9)) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Python version %d.%d.%d is too old (minimum required: 3.9)",
				ver.major_version, ver.minor_version, ver.micro_version);
		return FALSE;
	}

	return TRUE;
}

static gboolean validate_system_python(const gchar *python_exe, GError **error) {
	if (!python_exe || !g_file_test(python_exe, G_FILE_TEST_EXISTS)) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_NOENT,
				"Python executable not found");
		return FALSE;
	}

	// Check version
	GError *version_error = NULL;
	if (!validate_python_version(python_exe, &version_error)) {
		g_propagate_error(error, version_error);
		return FALSE;
	}

	// Check for venv and ensurepip modules
	gchar *argv[] = {
		(gchar *)python_exe,
		"-c",
		"import venv; import ensurepip",
		NULL
	};

	gchar *stderr_data = NULL;
	gint exit_status;
	GError *spawn_error = NULL;

	if (!g_spawn_sync(NULL, argv, NULL,
					G_SPAWN_SEARCH_PATH | G_SPAWN_STDOUT_TO_DEV_NULL,
					NULL, NULL,
					NULL, &stderr_data,
					&exit_status, &spawn_error)) {
		if (spawn_error) {
			g_propagate_error(error, spawn_error);
		} else {
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
					"Failed to execute Python to check for venv and ensurepip modules");
		}
		g_free(stderr_data);
		return FALSE;
	}

	if (exit_status != 0) {
		// Provide helpful error messages based on platform
		gchar *helpful_msg = NULL;

#if (defined(_WIN32) || defined(__APPLE__))
		helpful_msg = g_strdup(
			"Python venv module is not available.\n\n"
			"This should not happen as it is included in the installation bundle "
			"for this operatng system.\nYou may need to reinstall Siril."
		);
#else
		// Linux - check for common error patterns
		if (stderr_data && g_strrstr(stderr_data, "ensurepip")) {
			helpful_msg = g_strdup(
				"Python venv / ensurepip modules are not available.\n\n"
				"Please install the required packages:\n"
				"  Debian/Ubuntu:  sudo apt install python3-venv python3-pip\n"
				"  Fedora/RHEL:    sudo dnf install python3-pip\n"
				"  Arch Linux:     sudo pacman -S python-pip\n"
				"  openSUSE:       sudo zypper install python3-pip"
			);
		} else {
			helpful_msg = g_strdup(
				"Python venv and / or pip module is not available.\n\n"
				"Please install your distribution's python3-venv and python3-pip "
				"packages.\n"
				"Common package names: python3-venv, python3-pip"
			);
		}
#endif

		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"%s", helpful_msg);
		g_free(helpful_msg);
		g_free(stderr_data);
		return FALSE;
	}

	g_free(stderr_data);
	return TRUE;
}

static gboolean validate_venv_health(const gchar *venv_path, GError **error) {
	gchar *python_exe = find_venv_python_exe(venv_path, FALSE);
	if (!python_exe) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_NOENT,
				"Python executable not found in venv. "
				"The venv may be corrupted and need rebuilding.");
		return FALSE;
	}

	gboolean result = TRUE;
	GError *local_error = NULL;

	// 1. Check Python version
	if (!validate_python_version(python_exe, &local_error)) {
		if (local_error) {
			g_propagate_error(error, local_error);
		} else {
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
					"Python version validation failed");
		}
		result = FALSE;
		goto cleanup;
	}

	// 2. Check required modules: pip, venv, ensurepip
	const gchar *modules[] = {"pip", "venv", "ensurepip", NULL};
	for (int i = 0; modules[i] != NULL; i++) {
		gchar *check_cmd = g_strdup_printf(
			"import sys; import %s; sys.exit(0)",
			modules[i]
		);

		gchar *argv[] = {
			python_exe,
			"-c",
			check_cmd,
			NULL
		};

		gint exit_status;
		GError *spawn_error = NULL;
		if (!g_spawn_sync(NULL, argv, NULL,
						G_SPAWN_SEARCH_PATH | G_SPAWN_STDOUT_TO_DEV_NULL | G_SPAWN_STDERR_TO_DEV_NULL,
						NULL, NULL,
						NULL, NULL,
						&exit_status, &spawn_error)) {
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
					"Failed to check for module '%s': %s",
					modules[i],
					spawn_error ? spawn_error->message : "unknown error");
			g_clear_error(&spawn_error);
			g_free(check_cmd);
			result = FALSE;
			goto cleanup;
		}

		g_free(check_cmd);

		if (exit_status != 0) {
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
					"Required Python module '%s' is not available in venv",
					modules[i]);
			result = FALSE;
			goto cleanup;
		}
	}

	// 3. Test that pip is actually functional
	gchar *pip_argv[] = {
		python_exe,
		"-m",
		"pip",
		"--version",
		"--timeout",
		"10",
		NULL
	};

	gint exit_status;
	GError *spawn_error = NULL;
	if (!g_spawn_sync(NULL, pip_argv, NULL,
					G_SPAWN_SEARCH_PATH | G_SPAWN_STDOUT_TO_DEV_NULL | G_SPAWN_STDERR_TO_DEV_NULL,
					NULL, NULL,
					NULL, NULL,
					&exit_status, &spawn_error)) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Failed to execute pip: %s",
				spawn_error ? spawn_error->message : "unknown error");
		g_clear_error(&spawn_error);
		result = FALSE;
		goto cleanup;
	}

	if (exit_status != 0) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"pip is not functional in venv");
		result = FALSE;
		goto cleanup;
	}

cleanup:
	g_free(python_exe);
	return result;
}

gboolean install_module_with_pip(const gchar* module_path, const gchar* user_module_path,
							const gchar* venv_path, GError** error) {
	g_return_val_if_fail(module_path != NULL, FALSE);
	g_return_val_if_fail(user_module_path != NULL, FALSE);
	g_return_val_if_fail(venv_path != NULL, FALSE);

	gchar *python_path = find_venv_python_exe(venv_path, TRUE);
	siril_log_debug("Python path: %s\n", python_path ? python_path : "null");
	g_return_val_if_fail(python_path != NULL, FALSE);

	// Verify the python executable is actually executable
	if (!g_file_test(python_path, G_FILE_TEST_IS_EXECUTABLE)) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_ACCES,
				"Python executable found but is not executable: %s", python_path);
		g_free(python_path);
		return FALSE;
	}

	gboolean needs_install = FALSE;
	gchar* module_setup_path = get_setup_path(module_path);
	GError* modver_error = NULL;
	version_number module_version = get_module_version(module_setup_path, &modver_error);

	if (modver_error) {
		g_propagate_error(error, modver_error);
		g_free(module_setup_path);
		g_free(python_path);
		return FALSE;
	}

	// Check if temp module directory exists
	if (!g_file_test(user_module_path, G_FILE_TEST_EXISTS)) {
		needs_install = TRUE;
	} else {
		GError* ver_error = NULL;
		version_number user_version = get_installed_module_version(python_path, &ver_error);
		if (ver_error) {
			siril_log_debug("Module version check status (harmless): %s\n", ver_error->message);
			g_clear_error(&ver_error);
			needs_install = TRUE;
		}
		siril_log_debug("User version: %d.%d.%d\n", user_version.major_version,
						user_version.minor_version, user_version.micro_version);
		siril_log_debug("System version: %d.%d.%d\n", module_version.major_version,
						module_version.minor_version, module_version.micro_version);

		// Check if module version is higher than temp version
		if (compare_version(module_version, user_version) > 0) {
			needs_install = TRUE;
		} else if (compare_version(module_version, user_version) < 0) {
			// Downgrading: attempt uninstall first
			gint uninstall_status;
			GError *uninstall_error = NULL;
			gchar *argv[] = {
				python_path,
				"-m",
				"pip",
				"uninstall",
				"-y",
				"sirilpy",
				NULL
			};

			if (!g_spawn_sync(NULL, argv, NULL, G_SPAWN_DEFAULT,
							NULL, NULL, NULL, NULL,
							&uninstall_status, &uninstall_error)) {
				// Uninstall failed, try to delete venv
				siril_log_debug("Uninstall failed: %s. Attempting venv deletion.\n",
								uninstall_error ? uninstall_error->message : "unknown error");

				GError *del_error = NULL;
				if (!delete_directory(user_module_path, &del_error)) {
					// Preserve both error contexts
					gchar *combined_error = g_strdup_printf(
						"Failed to uninstall module: %s. Also failed to delete venv: %s",
						uninstall_error ? uninstall_error->message : "unknown error",
						del_error ? del_error->message : "unknown error"
					);
					g_set_error_literal(error, G_FILE_ERROR, G_FILE_ERROR_FAILED, combined_error);
					g_free(combined_error);
					g_clear_error(&uninstall_error);
					g_clear_error(&del_error);
					g_free(module_setup_path);
					g_free(python_path);
					return FALSE;
				}
				g_clear_error(&del_error);
				g_clear_error(&uninstall_error);
			}
			needs_install = TRUE;
		}
	}

	g_free(module_setup_path);

	if (needs_install) {
		siril_log_message(_("Installing / updating python module in the background. This may take a few seconds...\n"));

		// ATOMIC INSTALLATION: Create a uniquely-named temporary installation
		// directory. g_mkdtemp() creates it atomically with a random suffix and
		// 0700 permissions, avoiding the predictable "<path>.tmp.<pid>" name and
		// its check-then-create race with a pre-existing/symlinked directory.
		gchar *temp_install_path = g_strdup_printf("%s.tmp.XXXXXX", user_module_path);
		if (!g_mkdtemp(temp_install_path)) {
			g_set_error(error, G_FILE_ERROR, g_file_error_from_errno(errno),
						"Failed to create temporary directory %s: %s",
						temp_install_path, g_strerror(errno));
			g_free(temp_install_path);
			g_free(python_path);
			return FALSE;
		}

		// Copy module to temporary directory
		GError* copy_error = NULL;
		if (!copy_directory_recursive(module_path, temp_install_path, &copy_error)) {
			g_propagate_error(error, copy_error);
			delete_directory(temp_install_path, NULL);
			g_free(temp_install_path);
			g_free(python_path);
			return FALSE;
		}

		// RETRY LOGIC: Install with pip with timeout and retry
		gboolean install_success = FALSE;
		GError *last_error = NULL;

		for (gint retry = 0; retry < PIP_MAX_RETRIES && !install_success; retry++) {
			if (retry > 0) {
				siril_log_message(_("Retrying pip installation (attempt %d/%d)...\n"),
								retry + 1, PIP_MAX_RETRIES);
				g_usleep(2000000);  // Wait 2 seconds between retries
			}

			gchar timeout_str[32];
			int written = g_snprintf(timeout_str, sizeof(timeout_str), "%d", PIP_TIMEOUT_SECONDS);
			if (written < 0 || written >= sizeof(timeout_str)) {
				g_clear_error(&last_error);
				g_set_error(&last_error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
						"Failed to format timeout string");
				continue;
			}

			gchar *argv[] = {
				python_path,
				"-m",
				"pip",
				"install",
				"--timeout",
				timeout_str,
				"--no-cache-dir",
				temp_install_path,
				NULL
			};

			gint exit_status;
			gchar *stdout_data = NULL;
			gchar *stderr_data = NULL;
			GError *spawn_error = NULL;

			if (!g_spawn_sync(NULL, argv, NULL, G_SPAWN_DEFAULT,
							NULL, NULL,
							&stdout_data, &stderr_data,
							&exit_status, &spawn_error)) {
				g_clear_error(&last_error);
				if (spawn_error) {
					last_error = spawn_error;
				} else {
					g_set_error(&last_error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
							"Failed to execute pip");
				}
				g_free(stdout_data);
				g_free(stderr_data);
				continue;
			}

			if (exit_status == 0) {
				install_success = TRUE;
				g_free(stdout_data);
				g_free(stderr_data);
			} else {
				// Classify error to determine if retry is worthwhile
				gboolean should_retry = FALSE;
				if (stderr_data) {
					// Network/timeout errors are retriable
					if (g_strstr_len(stderr_data, -1, "timeout") ||
						g_strstr_len(stderr_data, -1, "timed out") ||
						g_strstr_len(stderr_data, -1, "Connection") ||
						g_strstr_len(stderr_data, -1, "Network") ||
						g_strstr_len(stderr_data, -1, "Unable to connect")) {
						should_retry = TRUE;
					}
					// Permission/dependency errors are not retriable
					if (g_strstr_len(stderr_data, -1, "Permission denied") ||
						g_strstr_len(stderr_data, -1, "No module named") ||
						g_strstr_len(stderr_data, -1, "METADATA") ||
						g_strstr_len(stderr_data, -1, "Could not find a version")) {
						should_retry = FALSE;
					}
				}
				g_clear_error(&last_error);
				g_set_error(&last_error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
						"Pip installation failed with exit status %d%s%s",
						exit_status,
						stderr_data ? ": " : "",
						stderr_data ? stderr_data : "");
				g_free(stdout_data);
				g_free(stderr_data);

				// Break early if error is not retriable
				if (!should_retry && retry < PIP_MAX_RETRIES - 1) {
					siril_log_debug("Non-retriable error detected, stopping retry attempts\n");
					break;
				}
			}
		}

		if (!install_success) {
			g_propagate_error(error, last_error);
			delete_directory(temp_install_path, NULL);
			g_free(temp_install_path);
			g_free(python_path);
			return FALSE;
		}

		// ATOMIC MOVE: Remove old installation if it exists
		if (g_file_test(user_module_path, G_FILE_TEST_EXISTS)) {
			GError *del_error = NULL;
			if (!delete_directory(user_module_path, &del_error)) {
				g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
						"Failed to remove old installation: %s",
						del_error ? del_error->message : "unknown error");
				g_clear_error(&del_error);
				delete_directory(temp_install_path, NULL);
				g_free(temp_install_path);
				g_free(python_path);
				return FALSE;
			}
		}

		// ATOMIC MOVE: Rename temp directory to final location
		if (g_rename(temp_install_path, user_module_path) != 0) {
			g_set_error(error, G_FILE_ERROR, g_file_error_from_errno(errno),
					"Failed to finalize installation: %s", g_strerror(errno));
			delete_directory(temp_install_path, NULL);
			g_free(temp_install_path);
			g_free(python_path);
			return FALSE;
		}

		g_free(temp_install_path);
	}

	g_free(python_path);
	memcpy(&com.python_version, &module_version, sizeof(version_number));
	return TRUE;
}

gboolean get_python_magic_number(char *out_buf, gsize out_buf_size) {
	gchar* venv_path = g_build_filename(g_get_user_data_dir(), "siril", "venv", NULL);
	gchar *python_path = find_venv_python_exe(venv_path, TRUE);
	gchar *argv[] = {
		python_path,
		"-c",
		"import importlib.util; print(importlib.util.MAGIC_NUMBER.hex())",
		NULL
	};

	gchar *stdout_str = NULL;
	gint exit_status = 0;

	gboolean success = g_spawn_sync(
		NULL,       // working directory
		argv,
		NULL,       // env
		G_SPAWN_STDERR_TO_DEV_NULL,
		NULL, NULL, // child setup
		&stdout_str,
		NULL,
		&exit_status,
		NULL
	);

	if (!success || exit_status != 0) {
		siril_log_warning(_("Error checking python magic number: pyc files will not work"));
		g_free(stdout_str);
		return FALSE;
	}

	// Trim output (remove trailing newline)
	g_strstrip(stdout_str);
	g_strlcpy(out_buf, stdout_str, out_buf_size);

	g_free(stdout_str);
	g_free(python_path);
	g_free(venv_path);
	return TRUE;
}

static PythonVenvInfo* prepare_venv_environment(const gchar *venv_path, GError **error) {
	PythonVenvInfo *info = g_new0(PythonVenvInfo, 1);
	info->venv_path = g_strdup(venv_path);
	info->env_vars = g_hash_table_new_full(g_str_hash, g_str_equal, g_free, g_free);

	siril_log_message(_("Preparing python virtual environment: %s.\n"), venv_path);
	// Copy current environment
	gchar **current_env = g_get_environ();
	for (gchar **env = current_env; env && *env; env++) {
		gchar **parts = g_strsplit(*env, "=", 2);
		if (parts && parts[0] && parts[1]) {
			g_hash_table_insert(info->env_vars, g_strdup(parts[0]), g_strdup(parts[1]));
		}
		g_strfreev(parts);
	}
	g_strfreev(current_env);

	// Get Python version
	info->python_version = get_venv_python_version(venv_path);
	if (!info->python_version) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Failed to determine Python version in venv");
		goto cleanup;
	}

	// Set VIRTUAL_ENV
	g_hash_table_insert(info->env_vars, g_strdup("VIRTUAL_ENV"), g_strdup(venv_path));

	// Update PATH
	gchar *bin_dir = find_venv_bin_dir(venv_path);
	if (!bin_dir) {
	g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Failed to locate virtual environment binary directory");
		goto cleanup;
	}
	gchar *old_path = g_hash_table_lookup(info->env_vars, "PATH");
	gchar *new_path = old_path ?
		g_strjoin(G_SEARCHPATH_SEPARATOR_S, bin_dir, old_path, NULL) :
		g_strdup(bin_dir);
	g_hash_table_insert(info->env_vars, g_strdup("PATH"), new_path);
	g_free(bin_dir);

	// Remove PYTHONPATH and PYTHONHOME to allow natural path discovery
	g_hash_table_remove(info->env_vars, "PYTHONPATH");
	g_hash_table_remove(info->env_vars, "PYTHONHOME");

	// Check the sirilpy python module is the latest version and install or
	// update it using the venv pip if not.
	siril_log_message(_("Checking the python module is up-to-date...\n"));
	gchar *module_path = g_build_filename(siril_get_system_data_dir(), MODULE_DIR, NULL);
	gchar *user_module_path = g_build_filename(g_get_user_data_dir(), "siril", ".python_module", NULL);
	GError *install_error = NULL;
	if (!install_module_with_pip(module_path, user_module_path, venv_path, &install_error)) {
		siril_log_warning(_("Warning: unable to install or update the "
					"Siril python module.\n"));
		g_warning("Failed to install Python module: %s",
				install_error ? install_error->message : "Unknown error");
		// Propagate as a critical failure.  Read the message before
		// freeing install_error to avoid a use-after-free in the %s
		// argument below.
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
				"Failed to install Python module: %s",
				install_error ? install_error->message : "Unknown error");
		g_clear_error(&install_error);
		goto cleanup;
	} else {
		siril_log_info(_("Python module is up-to-date\n"));
		get_python_magic_number(com.python_magic, 9);
		// this repopulates gui.repo_scripts and updates the script menu
		// the reason for doing it on completion of python installation is that pyscript_version_check
		// cannot check python script versions until it knows what module version is installed.
		// Headless runs have no script menu and nothing else reads com.repo_scripts, so
		// don't leave a detached git thread running there for nothing.
#ifdef HAVE_LIBGIT2
		// If the repository is disabled, core scripts are still listed when it exists locally.
		if (!com.headless && (com.pref.use_scripts_repository ||
					g_file_test(siril_get_scripts_repo_path(), G_FILE_TEST_IS_DIR)))
			g_thread_unref(g_thread_new("update_scripts_list", update_repo_scripts_list_and_menu_in_thread, NULL));
#endif
	}
	g_free(module_path);

	return info;

cleanup:
	// No need to NULL check info, it can't be NULL here as it is never freed before
	// and if the g_new0 alloc fails the program will abort.
	g_free(info->venv_path);
	g_free(info->python_version);
	if (info->env_vars)
		g_hash_table_destroy(info->env_vars);
	g_free(info);
	return NULL;
}

/* The venv initialisation runs on its own thread, and anything that wants to run
 * a python script — or to delete the venv from under it — has to know whether
 * that initialisation has finished.  The handle and that readiness are both
 * shared state, so both live behind this mutex: the unlocked test-then-join this
 * replaces raced the initialisation releasing the handle itself, which in
 * headless mode happens on the venv thread rather than from the GTK main loop.
 *
 * Readiness is published as a flag rather than as the liveness of the handle,
 * because a GThread can only be joined once and only by one caller: handing the
 * handle to the first waiter would leave every other one free to run ahead of an
 * initialisation that is still in flight.  The flag releases all of them, and
 * python_init_cond is broadcast when it clears.  com.python_init_thread is then
 * bookkeeping only — it holds the reference g_thread_new() returned until
 * python_init_finished() drops it. */
static GMutex python_init_mutex;
static GCond python_init_cond;
static gboolean python_init_in_flight = FALSE;
/* Set once the first initialisation is started and never cleared, so that
 * start_python_init_once() does not retry an initialisation that failed: the
 * caller then gets the usual "python not ready" error instead of a fresh
 * venv check on every pyscript. */
static gboolean python_init_started = FALSE;
static gboolean python_exit_wait_registered = FALSE;

/* Upper bound on how long process exit waits for an initialisation in flight.
 * The common case (venv already healthy) takes well under a second; this only
 * bites when the venv is being created or packages installed, and then it
 * stops a hung pip from wedging the exit forever.  The signal handler lowers
 * it through python_init_limit_exit_wait(). */
#define PYTHON_INIT_EXIT_WAIT_SECONDS 60
static gint python_exit_wait_seconds = PYTHON_INIT_EXIT_WAIT_SECONDS;

/* Block until no venv initialisation is in flight.  A no-op when none is
 * running, and safe from any thread — including the initialisation thread
 * itself, which reaches this through execute_startup_scripts() and by then has
 * already cleared the flag.  waiting_message, when given, is logged only if
 * there is actually something to wait for. */
static void wait_for_python_init(const gchar *waiting_message) {
	g_mutex_lock(&python_init_mutex);
	if (python_init_in_flight && waiting_message)
		siril_log_warning("%s", waiting_message);
	while (python_init_in_flight)
		g_cond_wait(&python_init_cond, &python_init_mutex);
	g_mutex_unlock(&python_init_mutex);
}

/* atexit() handler, registered when the first initialisation starts.
 *
 * The initialisation thread launches python several times in a row with
 * g_spawn_sync().  If the process exits while one of those children is still
 * starting, the child is re-parented to init/launchd before it execs.  On macOS
 * the bundled Python.app carries a parent launch constraint (CVE-2025-15523,
 * #1957) that then kills it at launch and pops a "Python quit unexpectedly"
 * crash report on the user's screen (#2021).  Waiting here covers every exit
 * path at once: return from main(), exit() from the CLI's error paths, and the
 * GUI quit handler. */
static void wait_for_python_init_at_exit(void) {
	gint seconds = g_atomic_int_get(&python_exit_wait_seconds);
	if (seconds <= 0)
		return;
	gint64 deadline = g_get_monotonic_time() + seconds * G_TIME_SPAN_SECOND;
	gboolean announced = FALSE;
	/* This can run from exit() in the signal handler, on whichever thread the
	 * signal interrupted.  That thread may hold python_init_mutex, so take it
	 * with a trylock polled against the deadline rather than g_mutex_lock(),
	 * which could deadlock; and if it is the initialisation thread itself there
	 * is nothing to wait for, since it cannot finish while it is here. */
	while (TRUE) {
		if (g_mutex_trylock(&python_init_mutex)) {
			if (com.python_init_thread && com.python_init_thread == g_thread_self()) {
				g_mutex_unlock(&python_init_mutex);
				return;
			}
			if (python_init_in_flight && !announced) {
				g_printerr("%s", _("Waiting for the Python initialization to finish before exiting...\n"));
				announced = TRUE;
			}
			if (python_init_in_flight)
				g_cond_wait_until(&python_init_cond, &python_init_mutex, deadline);
			gboolean in_flight = python_init_in_flight;
			g_mutex_unlock(&python_init_mutex);
			if (!in_flight)
				return;
		} else {
			g_usleep(10 * G_TIME_SPAN_MILLISECOND);
		}
		if (g_get_monotonic_time() >= deadline) {
			g_printerr("%s", _("Python initialization still running, exiting anyway.\n"));
			return;
		}
	}
}

/* Called from the signal handler before it exits, to bound or skip the exit
 * wait: 0 skips it, for a crash, where the initialisation thread may be the
 * one that crashed and will never clear the flag. */
void python_init_limit_exit_wait(guint seconds) {
	g_atomic_int_set(&python_exit_wait_seconds, (gint) MIN(seconds, (guint) PYTHON_INIT_EXIT_WAIT_SECONDS));
}

//***********************************************************************************
// WARNING: the following function will IMMEDIATELY kill all running python scripts,
// delete the siril venv directory and rebuild it. Any call to this MUST be
// preceded by a siril_confirm_dialog(). On success a completely fresh venv will
// exist containing the current sirilpy python module, but any other modules that
// have been installed by scripts will require reinstallation.
//***********************************************************************************

void rebuild_venv() {
	// The venv directory is about to be deleted, so an initialisation still
	// building it has to be waited out, not just noticed.
	wait_for_python_init(_("Warning: Python initialization in progress. "
				"Waiting for it to complete...\n"));
	gchar* venv_path = g_build_filename(g_get_user_data_dir(), "siril", "venv", NULL);
	gchar *user_module_path = g_build_filename(g_get_user_data_dir(), "siril", ".python_module", NULL);
	GError *error = NULL, *error2 = NULL;
	kill_all_python_scripts();
	delete_directory(venv_path, &error);
	delete_directory(user_module_path, &error2);
	g_free(venv_path);
	g_free(user_module_path);
	if (error) {
		siril_log_error("%s", error->message);
		g_error_free(error);
	}
	if (error2) {
		siril_log_error(error2->message);
		g_error_free(error2);
	}
	initialize_python_venv_in_thread();
}

// Updated check_or_create_venv function with health validation
static gboolean check_or_create_venv(const gchar *project_path, GError **error) {
	gchar *venv_path = g_build_filename(project_path, "venv", NULL);
	siril_log_debug("venv path: %s\n", venv_path);

	// First check if venv exists and is healthy
	gchar *python_exe = find_venv_python_exe(venv_path, FALSE);
	if (python_exe) {
		siril_log_debug("Found python executable in venv: %s\n", python_exe);
		g_free(python_exe);

		// Validate venv health
		GError *health_error = NULL;
		if (validate_venv_health(venv_path, &health_error)) {
			siril_log_debug("Venv health check passed\n");
			g_free(venv_path);
			return TRUE;
		} else {
			siril_log_warning(_("Virtual environment health check failed: %s\n"),
				health_error ? health_error->message : "unknown error");
			siril_log_message(_("Venv exists but is unhealthy. Recreating the venv...\n"));
			g_clear_error(&health_error);

			// Delete the unhealthy venv
			GError *del_error = NULL;
			if (!delete_directory(venv_path, &del_error)) {
				g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
						"Failed to remove unhealthy venv: %s",
						del_error ? del_error->message : "unknown error");
				g_clear_error(&del_error);
				g_free(venv_path);
				return FALSE;
			}
			// Fall through to recreation
			python_exe = NULL;
		}
	} else {
		siril_log_debug("Did not find python executable in venv. Creating new venv...\n");
#ifdef _WIN32
		/* Check we aren't in a msys2 environment for the first init */
		gchar **env = g_get_environ();
		const gchar *msys = g_environ_getenv(env, "MSYSTEM");
		g_strfreev(env);
		if (msys) {
			siril_log_error(_("Error: msys2 environment detected. Siril Python support cannot be correctly initialized.\n"));
			siril_log_error(_("To complete the process, first make sure you have a Python installation (>=3.9) on your computer.\n"));
			siril_log_error(_("Locate siril.exe (usually located in C:\\msys64\\mingw64\\bin) and start it from there.\n"));
			siril_log_error(_("Next time you need to start siril, you can go back to starting it from msys2 terminal.\n"));
			g_free(venv_path);
			return FALSE;
		}
#endif
	}

	gboolean success = FALSE;
	GError *local_error = NULL;
	gchar *sys_python_exe = NULL;
	gchar **argv = NULL;

	if (!python_exe) {
#ifdef _WIN32
		gchar *bundle_python_exe = NULL;
		const gchar *sirilrootpath = get_siril_bundle_path();
		siril_log_debug("Siril bundle path: %s\n", sirilrootpath);
		bundle_python_exe = g_build_filename(sirilrootpath, "python", PYTHON_EXE, NULL);
		siril_log_debug("Bundle python path: %s\n", bundle_python_exe);
		if (!g_file_test(bundle_python_exe, G_FILE_TEST_IS_EXECUTABLE)) {
			g_free(bundle_python_exe);
			bundle_python_exe = NULL;
		}

		if (!bundle_python_exe)
			sys_python_exe = find_executable_in_path(PYTHON_EXE, NULL);

		if (!sys_python_exe && !bundle_python_exe) {
			siril_log_error(
				_("ERROR: No Python installation found.\n\n"
				  "Siril requires Python 3.9 or later for advanced features.\n"
				  "Please install Python from https://www.python.org/downloads/\n\n"
				  "During installation, ensure you check:\n"
				  "  - 'Add Python to PATH'\n"
				  "  - 'Install pip'\n"
				  "  - 'Install py launcher'\n\n"
				  "After installing Python, restart Siril.\n"));
			success = FALSE;
			goto cleanup;
		}

		if (!sys_python_exe) {
			/* transfer ownership */
			sys_python_exe = bundle_python_exe;
			bundle_python_exe = NULL;
		}

		siril_log_debug("Python executable: %s\n", sys_python_exe);
		g_free(bundle_python_exe);  /* safe if NULL */
#else
		sys_python_exe = g_find_program_in_path(PYTHON_EXE);

		if (!sys_python_exe) {
			siril_log_error(
				_("ERROR: Python not found in system PATH.\n\n"
				  "Siril requires Python 3.9 or later.\n"
				  "Please install Python using your system package manager:\n\n"
				  "  Debian/Ubuntu:  sudo apt install python3 python3-venv python3-pip\n"
				  "  Fedora/RHEL:    sudo dnf install python3 python3-pip\n"
				  "  Arch Linux:     sudo pacman -S python python-pip\n"
				  "  openSUSE:       sudo zypper install python3 python3-pip\n"
				  "  macOS:          brew install python@3.9\n\n"
				  "After installing Python, restart Siril.\n"));
			success = FALSE;
			goto cleanup;
		}
#endif

		// VALIDATE SYSTEM PYTHON before attempting venv creation
		GError *validation_error = NULL;
		if (!validate_system_python(sys_python_exe, &validation_error)) {
			siril_log_error(_("ERROR: Python validation failed.\n\n%s\n"),
				validation_error ? validation_error->message : "Unknown error");
			g_propagate_error(error, validation_error);
			success = FALSE;
			goto cleanup;
		}

		argv = g_new0(gchar*, 5);
		argv[0] = sys_python_exe;
		argv[1] = g_strdup("-m");
		argv[2] = g_strdup("venv");
		argv[3] = g_strdup(venv_path);
		argv[4] = NULL;

		siril_log_debug("Trying venv creation command: %s %s %s %s\n",
						argv[0] ? argv[0] : "(null)",
						argv[1], argv[2], argv[3]);

		gchar *std_out = NULL;
		gchar *std_err = NULL;
		gint exit_status;

		if (!g_spawn_sync(NULL, argv, NULL,
						G_SPAWN_SEARCH_PATH,
						NULL, NULL,
						&std_out, &std_err,
						&exit_status, &local_error)) {
			siril_log_error(_("ERROR: Failed to execute venv creation command.\n%s\n"), local_error ? local_error->message : "Unknown error");
			g_propagate_error(error, local_error);
			success = FALSE;
			goto cleanup;
		}

		if (!g_spawn_check_wait_status(exit_status, &local_error)) {
			siril_log_error(_("ERROR: Failed to create virtual environment.\n%s\n"), local_error ? local_error->message : "Unknown error");

			if (std_err && *std_err) {
				siril_log_error(_("Python error output:\n%s\n"), std_err);
			}

			g_propagate_error(error, local_error);
			success = FALSE;
			g_free(std_out);
			g_free(std_err);
			goto cleanup;
		}

		success = TRUE;
		g_free(std_out);
		g_free(std_err);
	}

cleanup:
	if (argv) {
		g_strfreev(argv);
		argv = NULL;
		sys_python_exe = NULL;  /* freed by g_strfreev */
	} else {
		g_free(sys_python_exe);
		sys_python_exe = NULL;
	}

	/* The 'venv already existed and is healthy' case returns TRUE early above,
	 * and the unhealthy / not-found paths set python_exe to NULL before
	 * reaching here, so python_exe is always NULL at this point. The former
	 * 'if (python_exe) success = TRUE' cleanup branch was dead code. */

	g_free(venv_path);
	return success;
}

static void execute_startup_scripts(void) {
	if (!com.pref.startup_scripts)
		return;

	gui_iface.switch_to_tab(OUTPUT_LOGS);

	for (GSList *iter = com.pref.startup_scripts; iter; iter = iter->next) {
		const gchar *script_path = (const gchar *)iter->data;
		if (!script_path)
			continue;

		/* Defensive: only execute Python scripts. The preference list should
		* only ever contain Python scripts (enforced at toggle time), but this
		* guard makes the function safe if the list is ever populated by other
		* means, e.g. a future config-file import. */
		if (!g_str_has_suffix(script_path, PYSCRIPT_EXT) &&
			!g_str_has_suffix(script_path, PYCSCRIPT_EXT)) {
			siril_log_warning(_("Startup script skipped (not a Python script): %s\n"), script_path);
			continue;
		}

		siril_log_message(_("Running startup script: %s\n"), script_path);

		/* execute_python_script() takes ownership of script_name and may free
		* it in both success and error paths, so pass a private copy rather
		* than the GSList's own pointer. */
		execute_python_script(g_strdup(script_path),
							TRUE,                    /* from_file    */
							FALSE,                   /* sync         */
							NULL,                    /* argv_script  */
							FALSE,                   /* is_temp_file */
							FALSE,                   /* from_cli     */
							FALSE,                   /* debug_mode   */
							FALSE);                  /* for_replay   */
	}
}

/* Called by the initialisation thread at each of its exit points, once the venv
 * is either prepared or known to have failed.  Clearing the flag here — before
 * execute_startup_scripts() runs, and on the failure returns as well as the
 * successful one — is what makes "not in flight" mean "com.python_version, the
 * python magic number and the venv's environment variables are final", which is
 * the property execute_python_script() relies on.
 *
 * It takes the same mutex that initialize_python_venv_in_thread() holds across
 * g_thread_new(), so it cannot run ahead of the assignment it is releasing. */
static void python_init_finished(void) {
	g_mutex_lock(&python_init_mutex);
	GThread *thread = com.python_init_thread;
	com.python_init_thread = NULL;
	python_init_in_flight = FALSE;
	g_cond_broadcast(&python_init_cond);
	g_mutex_unlock(&python_init_mutex);
	/* Drop the reference g_thread_new() returned.  It used to be leaked — the
	 * g_thread_unref() was commented out — and dropping it from the thread
	 * itself is safe: a running thread holds a reference of its own. */
	if (thread)
		g_thread_unref(thread);
}

/*
 * Ensures that the venv is created and valid, and that the siril python module
 * is correctly installed in it along with its dependencies
 */
static gpointer initialize_python_venv(gpointer user_data) {
	GError *error = NULL;
	gchar* project_path = g_build_filename(g_get_user_data_dir(), "siril", NULL);

	// Check/create venv
	if (!check_or_create_venv(project_path, &error)) {
		siril_log_error(_("Failed to initialize Python virtual environment: %s\n"),
				error ? error->message : "Unknown error");
		g_clear_error(&error);
		g_free(project_path);
		python_init_finished();
		return GINT_TO_POINTER(1);
	}

	// Prepare venv environment
	gchar *venv_path = g_build_filename(project_path, "venv", NULL);
	GError *prep_error = NULL;
	PythonVenvInfo *venv_info = prepare_venv_environment(venv_path, &prep_error);
	if (!venv_info) {
		siril_log_error(_("Failed to prepare virtual environment: %s\n"),
				prep_error ? prep_error->message : "Unknown error");
		g_clear_error(&prep_error);		g_free(venv_path);
		g_free(project_path);
		python_init_finished();
		return GINT_TO_POINTER(1);
	}

	// Set up environment for connection
	GHashTableIter iter;
	gpointer key, value;
	g_hash_table_iter_init(&iter, venv_info->env_vars);
	// Pre-build array of environment changes to minimize mutex hold time
	GPtrArray *env_changes = g_ptr_array_new_full(
		g_hash_table_size(venv_info->env_vars),
		(GDestroyNotify)g_strfreev);

	g_hash_table_iter_init(&iter, venv_info->env_vars);
	while (g_hash_table_iter_next(&iter, &key, &value)) {
		gchar **pair = g_new(gchar*, 3);
		pair[0] = g_strdup((const gchar*)key);
		pair[1] = g_strdup((const gchar*)value);
		pair[2] = NULL;
		g_ptr_array_add(env_changes, pair);
	}
	// Lock the mutex
	g_mutex_lock(&com.env_mutex);
	for (guint i = 0; i < env_changes->len; i++) {
		gchar **pair = g_ptr_array_index(env_changes, i);
		if (!g_setenv(pair[0], pair[1], TRUE))
			siril_log_debug("Error in g_setenv: key = %s, value = %s\n", pair[0], pair[1]);
	}
	g_mutex_unlock(&com.env_mutex);
	g_ptr_array_free(env_changes, TRUE);

	// Clean up
	if (venv_info) {
		g_free(venv_info->venv_path);
		g_free(venv_info->python_version);
		g_hash_table_destroy(venv_info->env_vars);
		g_free(venv_info);
	}
	g_free(venv_path);
	g_free(project_path);
	/* The venv is ready: release the waiters before running the startup
	 * scripts, which go through execute_python_script() on this very thread and
	 * would otherwise wait for an initialisation that is already done. */
	python_init_finished();
	if (!com.headless)
		execute_startup_scripts(); // execute any scripts marked as execute-at-startup
	return GINT_TO_POINTER(0);
}

/* Start an initialisation unless one is in flight.  Called with
 * python_init_mutex held: holding it across the assignment orders it before the
 * new thread's own call to python_init_finished(), which takes the same lock. */
static void start_python_init_locked(void) {
	if (python_init_in_flight) {
		siril_log_debug("Python initialization already in progress\n");
		return;
	}
	if (!python_exit_wait_registered) {
		atexit(wait_for_python_init_at_exit);
		python_exit_wait_registered = TRUE;
	}
	python_init_started = TRUE;
	python_init_in_flight = TRUE;
	com.python_init_thread = g_thread_new("initialize python venv", initialize_python_venv, NULL);
}

void initialize_python_venv_in_thread() {
	/* Blocking rather than a trylock: the critical section is a flag check and
	 * a g_thread_new(), and a caller that lost the trylock used to return
	 * having neither started an initialisation nor waited for one. */
	g_mutex_lock(&python_init_mutex);
	start_python_init_locked();
	g_mutex_unlock(&python_init_mutex);
}

/* Start the initialisation if it has never been started.  The GUI starts it at
 * launch; headless runs (siril-cli, siril -s, pipe mode) leave it until the first
 * Python script needs it, which saves the five or six python launches of the
 * venv check on every call that never runs Python. */
static void start_python_init_once(void) {
	g_mutex_lock(&python_init_mutex);
	if (!python_init_started)
		start_python_init_locked();
	g_mutex_unlock(&python_init_mutex);
}

void shutdown_python_communication(CommunicationState *commstate) {
	/* Single-owner teardown: stop the worker, join it, then free conn.  When
	 * called on the GTK main thread the join is deferred to a detached helper
	 * to avoid deadlocking against a processing job that needs the main loop. */
	teardown_connection_and_worker(commstate->python_conn, commstate->worker_thread);
	commstate->python_conn = NULL;
	commstate->worker_thread = NULL;
}

typedef struct {
    gchar *temp_filename;  // Path to temporary file
    GPid child_pid;        // Process ID of the spawned Python process
    gboolean is_temp_file; // Flag indicating if file should be deleted after execution
    gboolean for_replay;   // NDE replay re-run: no capture scope was opened
    Connection *python_conn; // Python connection for cleanup
    GThread *worker_thread;  // Comm worker to join before freeing python_conn
} python_cleanup_info;

static void python_process_cleanup(GPid pid, gint status, gpointer user_data) {
	python_cleanup_info *cleanup = (python_cleanup_info *)user_data;

	// Log process exit status
#ifdef G_OS_WIN32
	if (status == 0) {
		siril_log_debug("Python process (PID: %d) exited normally\n", pid);
	} else {
		siril_log_warning(_("Python process (PID: %d) exited with status %d\n"),
			pid, status);
	}
#else
	if (WIFEXITED(status)) {
		if (WEXITSTATUS(status) == 0)
			siril_log_debug("Python process (PID: %d) exited normally\n", pid);
		else
			siril_log_warning(_("Python process (PID: %d) exited with status %d\n"),
				pid, WEXITSTATUS(status));
	} else if (WIFSIGNALED(status)) {
		siril_log_warning(_("Python process (PID: %d) terminated by signal %d\n"),
				pid, WTERMSIG(status));
	}
#endif

	if (cleanup) {
		// Only delete if it's a temporary file
		if (cleanup->is_temp_file && cleanup->temp_filename) {
			// Check if file exists before attempting removal
			if (g_file_test(cleanup->temp_filename, G_FILE_TEST_EXISTS)) {
				if (g_unlink(cleanup->temp_filename) != 0) {
					siril_log_debug("Failed to delete temporary script file: %s\n",
									cleanup->temp_filename);
				} else {
					siril_log_debug("Temporary script file deleted: %s\n",
									cleanup->temp_filename);
				}
			}
		}

		/* The Python process has exited, so the comm worker can be stopped and
		 * conn torn down.  teardown_connection_and_worker() joins the worker
		 * before freeing conn (deferred to a helper thread when we are on the
		 * GTK main loop, as we are here in the async child-watch), so no command
		 * still executing on the worker can use freed memory. */
		teardown_connection_and_worker(cleanup->python_conn, cleanup->worker_thread);
		cleanup->python_conn = NULL;
		cleanup->worker_thread = NULL;

		// Remove from children list
		remove_child_from_children(cleanup->child_pid);

		// Close the process handle
		g_spawn_close_pid(cleanup->child_pid);

		// Check if it's OK to clear com.python_script
		check_python_flag();

		// Re-enable widgets
		gui_iface.script_widgets_async(TRUE);

		// Free the cleanup structure
		if (cleanup->temp_filename && g_unlink(cleanup->temp_filename)) {
			siril_log_debug("g_unlink() failed in python_process_cleanup()\n");
		}
		g_free(cleanup->temp_filename);
		g_free(cleanup);
	}
}

gboolean pyc_matches_magic(const char *pyc_path, const char *expected_hex_magic) {
	if (!pyc_path || !expected_hex_magic) {
		return FALSE;
	}

	// Validate expected_hex_magic length (should be exactly 8 hex chars)
	if (strlen(expected_hex_magic) != 8) {
		siril_log_debug("Invalid magic number length: %zu (expected 8)\n",
				strlen(expected_hex_magic));
		return FALSE;
	}

	FILE *f = g_fopen(pyc_path, "rb");
	if (!f) return FALSE;

	unsigned char buf[4];
	if (fread(buf, 1, 4, f) != 4) {
		fclose(f);
		return FALSE;
	}
	fclose(f);

	char actual_hex[9]; // 8 chars + null terminator
	snprintf(actual_hex, sizeof(actual_hex), "%02x%02x%02x%02x",
			buf[0], buf[1], buf[2], buf[3]);

	return g_strcmp0(actual_hex, expected_hex_magic) == 0;
}

int execute_python_script(gchar* script_name, gboolean from_file, gboolean sync,
						gchar** argv_script, gboolean is_temp_file, gboolean from_cli,
						gboolean debug_mode, gboolean for_replay) {
	/* for_replay launches are always synchronous: the NDE replay conductor
	 * blocks on the script and re-runs a Tier-C history step against gfit while
	 * holding the SLOT_REPLAY reservation. */
	g_return_val_if_fail(!for_replay || sync, -1);

	/* Wait for the initialisation whenever one is in flight, rather than only
	 * when com.python_version is still unset: the version is assigned early in
	 * the venv setup, while the venv's environment variables are only exported
	 * at the end of it, so testing the version alone let a script launch python
	 * against a half-prepared environment.  Headless runs start it lazily, so
	 * the first script to get here kicks it off. */
	start_python_init_once();
	wait_for_python_init(NULL);

	version_number none = { 0 };
	if (compare_version(none, com.python_version) >= 0) {
		siril_log_error(_("Error: python not ready yet. This may happen at first run "
				"if the python venv and module setup has not yet completed. Please wait a short "
				"time for a completion message in the log and try again.\n"));
		// Clean up the temporary file if it's one; script_name is owned by this
		// function either way, so it is freed on every path
		if (is_temp_file && script_name)
			g_unlink(script_name);
		g_free(script_name);
		return -1;
	}

	// Generate a unique connection path for the pipe or socket for this script
	gchar *connection_path = NULL;
	gchar *uuid = g_uuid_string_random();
	#ifdef _WIN32
	connection_path = g_strdup_printf("\\\\.\\pipe\\%s", uuid);
	#else
	connection_path = g_strdup_printf("/tmp/%s.sock", uuid);
	#endif
	g_free(uuid);

	// Create connection
	CommunicationState commstate = {0};
	commstate.python_conn = create_connection(connection_path);

	if (!commstate.python_conn) {
		siril_log_error(_("Error: failed to create Python connection.\n"));
		// Clean up the temporary file if it's one
		if (is_temp_file && script_name) {
			if (g_unlink(script_name))
				siril_log_debug("g_unlink() failed in execute_python_script()\n");
			g_free(script_name);
		}
		g_free(connection_path);
		return -1;
	}

	// Create worker thread
	commstate.python_conn->script_kind = processing_script_kind();
	processing_script_has_started(commstate.python_conn);
	commstate.worker_thread = g_thread_new("python-comm",
										connection_worker,
										commstate.python_conn);

	if (!commstate.worker_thread) {
		siril_log_error(_("Error: Python worker thread not available.\n"));
		cleanup_connection(commstate.python_conn);
		// Clean up the temporary file if it's one
		if (is_temp_file && script_name) {
			g_unlink(script_name);
			g_free(script_name);
		}
		g_free(connection_path);
		return -1;
	}
	init_shm_tracking(commstate.python_conn);

	// Get base environment
	gchar** env = g_get_environ();
	if (!env) {
		siril_log_error(_("Error: failed to get environment variables.\n"));
		/* The worker thread is running (idle in accept(), no command in
		 * flight); stop it, join it and free conn.  Safe to join inline even on
		 * the main thread since the worker is not executing a command. */
		teardown_connection_and_worker(commstate.python_conn, commstate.worker_thread);
		if (is_temp_file && script_name) {
			g_unlink(script_name);
		}
		g_free(script_name);
		g_free(connection_path);
		return -1;
	}

	// Handle virtual environment if active
	const gchar* venv_path = g_getenv("VIRTUAL_ENV");
	if (venv_path != NULL) {
		// Get the specific Python version for the site-packages path
		gchar* python_version = get_venv_python_version(venv_path);
		if (python_version) {
			gchar* site_packages = NULL;
#ifdef _WIN32
			site_packages = g_build_filename(venv_path, "Lib", "site-packages", NULL);
#else
			gchar *python_dir = g_strdup_printf("python%s", python_version);
			site_packages = g_build_filename(venv_path, "lib", python_dir, "site-packages", NULL);
			g_free(python_dir);
#endif
			// Update PYTHONPATH to include site-packages
			const gchar* current_pythonpath = g_environ_getenv(env, "PYTHONPATH");
			if (current_pythonpath != NULL) {
				gchar* new_pythonpath = g_strjoin(G_SEARCHPATH_SEPARATOR_S, site_packages, current_pythonpath, NULL);
				env = g_environ_setenv(env, "PYTHONPATH", new_pythonpath, TRUE);
				g_free(new_pythonpath);
			} else {
				env = g_environ_setenv(env, "PYTHONPATH", site_packages, TRUE);
			}
			g_free(site_packages);
			g_free(python_version);
		}
	}

	// Set up connection information in environment
#ifdef _WIN32
	env = g_environ_setenv(env, "MY_PIPE", connection_path, TRUE);
#else
	env = g_environ_setenv(env, "MY_SOCKET", commstate.python_conn->socket_path, TRUE);
#endif
	// Finished with connection_path regardless of OS now, so we can free it
	g_free(connection_path);

	// Set from_cli env
	if (from_cli)
		env = g_environ_setenv(env, "SIRIL_PYTHON_CLI", "1", TRUE);

	//Set siril_headless env
	if (com.headless)
		env = g_environ_setenv(env, "SIRIL_HEADLESS", "1", TRUE);

	// Set from_cli env
	if (debug_mode)
		env = g_environ_setenv(env, "SIRIL_PYTHON_DEBUG", "1", TRUE);

	// Set PYTHONUNBUFFERED in environment
	env = g_environ_setenv(env, "PYTHONUNBUFFERED", "1", TRUE);

	// Force UTF8 mode
	env = g_environ_setenv(env, "PYTHONUTF8", "1", TRUE);

	gchar *python_path = find_venv_python_exe(venv_path, TRUE);
	gboolean success = FALSE;
	gchar *working_dir = NULL;
	GError* error = NULL;
	GPid child_pid;
	gint stdout_fd, stderr_fd;
	if (!python_path) {
		siril_log_error(_("Error finding venv python path, unable to spawn python.\n"));
		// Clean up on error.  The worker thread is running (idle in accept(),
		// no command in flight); stop it, join it and free conn.
		teardown_connection_and_worker(commstate.python_conn, commstate.worker_thread);
		g_strfreev(env);
		if (is_temp_file && script_name) {
			g_unlink(script_name);
		}
		g_free(script_name);
		return -1;
	} else {
		// Clear any ROI that is set
		gui_iface.clear_roi();

		// Basic argv to spawn python to run the script
		GPtrArray* python_argv = g_ptr_array_new();
		g_ptr_array_add(python_argv, python_path);
		g_ptr_array_add(python_argv, "-u");  // Set unbuffered mode

		if (from_file) {
			g_ptr_array_add(python_argv, script_name);
		} else {
			g_ptr_array_add(python_argv, "-c");
			g_ptr_array_add(python_argv, script_name);
		}

		// Add delimiter and script arguments if script arguments are provided
		if (argv_script != NULL) {
			// Add all script arguments
			for (int i = 0; argv_script[i] != NULL; i++) {
				g_ptr_array_add(python_argv, argv_script[i]);
			}
		}

		// Null-terminate the array
		g_ptr_array_add(python_argv, NULL);

		// Use the GPtrArray for spawning
		GSpawnFlags spawn_flags = G_SPAWN_SEARCH_PATH | G_SPAWN_DO_NOT_REAP_CHILD;

		/* What the script changes goes in the history under its name, from
		 * its first command on; teardown_connection() ends this.  Not when it
		 * runs again for the history: it reproduces a record that exists.
		 * Only a real file can be run again later, so pass the path only for
		 * a non-temp from_file launch. */
		if (!for_replay)
			nde_script_open(commstate.python_conn, (from_file && !is_temp_file) ? script_name : NULL);

		success = g_spawn_async_with_pipes(
			working_dir,
			(gchar**)python_argv->pdata,
			env,
			spawn_flags,
			NULL,
			NULL,
			&child_pid,
			NULL,
			&stdout_fd,
			&stderr_fd,
			&error
		);
		// Free the GPtrArray (but not its contents - the caller must free argv_script)
		g_ptr_array_free(python_argv, FALSE);
		g_free(python_path);

		if (success) {
			// Set the flag that a python script is running
			com.python_script = TRUE;
			siril_log_debug("***** com.python_script flag set\n");
			/* Register this script's comm thread as an admitted identity for
			 * the replay reservation.  Done only after a successful spawn (the
			 * error paths below join the comm thread and return), and before
			 * the subprocess can connect and issue any command. */
			if (for_replay)
				processing_register_replay_script(commstate.worker_thread);
			// Prepend this process to the list of child processes
			gchar *script_basename = g_path_get_basename(script_name);
			gchar *childname = g_strdup_printf("%s %s", PYTHON_EXE, from_file ? script_basename : "script");
			if (!add_child(child_pid, EXT_PYTHON, childname)) {
				siril_log_warning(_("Warning: failed to add %s to child process list\n"), childname);
			}
			g_free(script_basename);
			g_free(childname);
		} else {
			// Log spawn failure details
			siril_log_error(_("Failed to spawn Python process: %s\n"),
					error ? error->message : "Unknown error");
		}
	}

	if (!success) {
		// Clean up on error.  The worker thread is running (idle in accept(),
		// no command in flight); stop it, join it and free conn.
		teardown_connection_and_worker(commstate.python_conn, commstate.worker_thread);
		g_strfreev(env);
		if (is_temp_file && script_name) {
			g_unlink(script_name);
		}
		g_free(script_name);
		g_free(working_dir);

		if (error) {
			siril_log_error(_("Failed to execute Python script: %s\n"), error->message);
			g_error_free(error);
		}

		// Re-enable widgets
		gui_iface.script_widgets_async(TRUE);
		return -1;
	}

	// Create cleanup info structure for either synchronous or async operation
	python_cleanup_info *cleanup = g_malloc0(sizeof(python_cleanup_info));
	cleanup->temp_filename = is_temp_file ? g_strdup(script_name) : NULL;
	/* execute_python_script() owns script_name (all error paths g_free it). On
	 * the success path it was only borrowed by python_argv (freed with
	 * free_segment=FALSE) and copied into cleanup->temp_filename, so the
	 * original must be freed here; the temp file itself is unlinked later by
	 * python_process_cleanup via temp_filename. */
	g_free(script_name);
	cleanup->child_pid = child_pid;
	cleanup->is_temp_file = is_temp_file;
	cleanup->for_replay = for_replay;
	cleanup->python_conn = commstate.python_conn;
	cleanup->worker_thread = commstate.worker_thread;

	int ret = 0;
	if (sync) {
		/* sync mode only ever runs on the dedicated pyscript_thread or the NDE
		 * replay conductor (see execute_python_script_wrapper), never on the
		 * GTK main thread, so the teardown join inside python_process_cleanup()
		 * runs inline and cannot deadlock the main loop. */
		// Cross-platform process waiting
		gint child_status = 0;
#ifdef _WIN32
		// Use Windows-specific waiting
		HANDLE process_handle = (HANDLE) child_pid;
		DWORD exit_code = 1;
		if (process_handle != NULL) {
			WaitForSingleObject(process_handle, INFINITE);
			if (!GetExitCodeProcess(process_handle, &exit_code))
				exit_code = 1;
			CloseHandle(process_handle);
		}
		child_status = (gint)exit_code;
		ret = (exit_code == 0) ? 0 : 1;
#else
		// Use POSIX waitpid
		gint status = 0;
		waitpid(child_pid, &status, 0);
		child_status = status;
		ret = (WIFEXITED(status) && WEXITSTATUS(status) == 0) ? 0 : 1;
#endif
		// Handle cleanup directly (joins the worker and frees conn inline).
		python_process_cleanup(child_pid, child_status, cleanup);
		/* Clear the admitted-script identity now the comm thread is joined,
		 * before its GThread address could be reused by another thread. */
		if (for_replay)
			processing_unregister_replay_script();
	} else {
		/* Async: the child-watch fires python_process_cleanup() on the GTK main
		 * loop when the process exits; it tears the worker + conn down via a
		 * detached helper.  The worker GThread is joined there, so we must NOT
		 * unref it here. */
		g_child_watch_add(child_pid, python_process_cleanup, cleanup);
	}

	// Create input streams with appropriate flags
	GInputStream *stdout_stream = NULL;
	GInputStream *stderr_stream = NULL;

#ifdef _WIN32
	stdout_stream = g_win32_input_stream_new((HANDLE)_get_osfhandle(stdout_fd), FALSE);
	stderr_stream = g_win32_input_stream_new((HANDLE)_get_osfhandle(stderr_fd), FALSE);
#else
	stdout_stream = g_unix_input_stream_new(stdout_fd, TRUE);
	g_unix_set_fd_nonblocking(stdout_fd, TRUE, &error);
	stderr_stream = g_unix_input_stream_new(stderr_fd, TRUE);
	g_unix_set_fd_nonblocking(stderr_fd, TRUE, &error);
#endif

	// Create unbuffered data input streams
	GDataInputStream *stdout_data = g_data_input_stream_new(stdout_stream);
	GDataInputStream *stderr_data = g_data_input_stream_new(stderr_stream);

	// Set smaller buffer size for more responsive output
	g_object_set(stdout_data, "buffer-size", 1024, NULL);
	g_object_set(stderr_data, "buffer-size", 1024, NULL);

	// Start monitoring threads
	GThread *stdout_thread = g_thread_new("stdout-monitor",
		(GThreadFunc)monitor_stream_stdout,
		g_object_ref(stdout_data));
	GThread *stderr_thread = g_thread_new("stderr-monitor",
		(GThreadFunc)monitor_stream_stderr,
		g_object_ref(stderr_data));

	// Clean up references. The monitor threads each hold their own g_object_ref
	// on the data stream and unref it when they finish, so we must drop our
	// creation ref here too (the thread keeps the object alive meanwhile);
	// otherwise the GDataInputStream and its underlying fd leak.
	g_object_unref(stdout_stream);
	g_object_unref(stderr_stream);
	g_object_unref(stdout_data);
	g_object_unref(stderr_data);
	g_thread_unref(stdout_thread);
	g_thread_unref(stderr_thread);

	siril_log_debug("Python script launched asynchronously with PID %d\n", child_pid);
	g_free(working_dir);
	g_strfreev(env);
	return ret;
}
