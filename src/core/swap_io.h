#ifndef SRC_CORE_SWAP_IO_H
#define SRC_CORE_SWAP_IO_H

#include <glib.h>
#include <stddef.h>

/* Whole-buffer I/O for the undo and edit-history swap files.
 *
 * One write() or read() may transfer less than it was asked to: a full disk
 * gives a short write, not an error, and Linux never transfers more than about
 * 2 GB per call.  These loop until everything has been transferred, so TRUE
 * means the data is really there.  On failure errno holds the reason. */
gboolean swap_write_all(int fd, const void *buf, size_t bytes);

/* Reads @bytes from the START of the file.  Does not depend on the file offset,
 * so several threads can read through one descriptor. */
gboolean swap_read_all(int fd, void *buf, size_t bytes);

/* Tests only: cap one transfer at @chunk bytes (0 restores the default) so the
 * loops run on a small payload. */
void swap_set_io_chunk_for_tests(size_t chunk);

#endif
