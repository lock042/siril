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

#include <errno.h>
#include <sys/types.h>
#include <unistd.h>
#ifdef _WIN32
#include <windows.h>
#include <io.h>
#endif

#include "core/swap_io.h"

/* Largest single transfer: Linux moves less than 2 GiB per call, and Windows
 * takes the size as an unsigned int. */
#define SWAP_IO_CHUNK ((size_t)1 << 30)
static size_t io_chunk = SWAP_IO_CHUNK;

void swap_set_io_chunk_for_tests(size_t chunk) {
	io_chunk = chunk ? MIN(chunk, SWAP_IO_CHUNK) : SWAP_IO_CHUNK;
}

gboolean swap_write_all(int fd, const void *buf, size_t bytes) {
	const char *p = buf;
	while (bytes > 0) {
		errno = 0;
		ssize_t n = write(fd, p, MIN(bytes, io_chunk));
		if (n < 0 && errno == EINTR)
			continue;
		if (n <= 0) {
			if (!errno)
				errno = ENOSPC;
			return FALSE;
		}
		p += n;
		bytes -= (size_t)n;
	}
	return TRUE;
}

gboolean swap_read_all(int fd, void *buf, size_t bytes) {
	char *p = buf;
#ifdef _WIN32
	/* No pread(), but a synchronous handle honours the OVERLAPPED offset,
	 * which makes ReadFile() a positional read. */
	HANDLE h = (HANDLE)_get_osfhandle(fd);
	if (h == INVALID_HANDLE_VALUE) {
		errno = EBADF;
		return FALSE;
	}
	guint64 offset = 0;
	while (bytes > 0) {
		OVERLAPPED ov = { 0 };
		ov.Offset     = (DWORD)(offset & 0xffffffffu);
		ov.OffsetHigh = (DWORD)(offset >> 32);
		DWORD n = 0;
		if (!ReadFile(h, p, (DWORD)MIN(bytes, io_chunk), &n, &ov) || n == 0) {
			errno = EIO;
			return FALSE;
		}
		p += n;
		offset += n;
		bytes -= n;
	}
	return TRUE;
#else
	off_t offset = 0;
	while (bytes > 0) {
		errno = 0;
		ssize_t n = pread(fd, p, MIN(bytes, io_chunk), offset);
		if (n < 0 && errno == EINTR)
			continue;
		if (n <= 0) {
			if (!errno)
				errno = EIO;	/* the file is shorter than expected */
			return FALSE;
		}
		p += n;
		offset += n;
		bytes -= (size_t)n;
	}
	return TRUE;
#endif
}
