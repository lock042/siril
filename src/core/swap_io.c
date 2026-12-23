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
#include <io.h>
#endif

#include "core/swap_io.h"

#define SWAP_IO_CHUNK ((size_t)1 << 30)

gboolean swap_write_all(int fd, const void *buf, size_t bytes) {
	const char *p = buf;
	while (bytes > 0) {
		errno = 0;
		ssize_t n = write(fd, p, MIN(bytes, SWAP_IO_CHUNK));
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
	/* No pread(): make the seek and the reads one step. */
	static GMutex offset_mutex;
	g_mutex_lock(&offset_mutex);
	gboolean ok = _lseeki64(fd, 0, SEEK_SET) == 0;
	while (ok && bytes > 0) {
		int n = read(fd, p, (unsigned int)MIN(bytes, SWAP_IO_CHUNK));
		if (n <= 0) {
			ok = FALSE;
		} else {
			p += n;
			bytes -= (size_t)n;
		}
	}
	g_mutex_unlock(&offset_mutex);
	return ok;
#else
	off_t offset = 0;
	while (bytes > 0) {
		errno = 0;
		ssize_t n = pread(fd, p, MIN(bytes, SWAP_IO_CHUNK), offset);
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
