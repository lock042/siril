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

/**
*
* \file utils.c
* \brief Misc. function utilities.
*
*/

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
#include <errno.h>

#include <glib.h>

#include "core/arithm.h"
#include "core/gui_iface.h"
#include "core/proto.h"
#include "core/siril.h"
#include "core/siril_log.h"
#include "io/conversion.h"
#include "io/sequence.h"
#include "io/single_image.h"

#if GLIB_CHECK_VERSION(2,68,0)
#define g_memdup g_memdup2
#endif

/**
* convert a float type buffer into a WORD buffer
* @param buffer in float
* @param ndata
* @return
*/
WORD *float_buffer_to_ushort(const float *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	WORD *buf = malloc(ndata * sizeof(WORD));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = float_to_ushort_range(buffer[i]);
		}
	}
	return buf;
}

/**
* convert a float type buffer into a signed short buffer
* @param buffer in float
* @param ndata
* @return
*/
signed short *float_buffer_to_short(const float *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	signed short *buf = malloc(ndata * sizeof(signed short));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = float_to_short_range(buffer[i]);
		}
	}
	return buf;
}

/**
* convert a ushort type buffer into a signed short buffer
* @param buffer in WORD
* @param ndata
* @return
*/
signed short *ushort_buffer_to_short(const WORD *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	signed short *buf = malloc(ndata * sizeof(signed short));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = (buffer[i] - SHRT_MAX_SINGLE - 1);
		}
	}
	return buf;
}

/**
* convert a BYTE type buffer into a float buffer
* @param buffer in BYTE
* @param ndata
* @return
*/
float *uchar_buffer_to_float(BYTE *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	float *buf = malloc(ndata * sizeof(float));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = uchar_to_float_range(buffer[i]);
		}
	}
	return buf;
}

/**
* convert a WORD type buffer into a float buffer
* @param buffer in WORD
* @param ndata
* @return
*/
float *ushort_buffer_to_float(WORD *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	float *buf = malloc(ndata * sizeof(float));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = ushort_to_float_range(buffer[i]);
		}
	}
	return buf;
}

/**
* convert a WORD type buffer representing 8bit data into a float buffer
* @param buffer in WORD
* @param ndata
* @return
*/
float *ushort8_buffer_to_float(WORD *buffer, size_t ndata) {
	if (!buffer) { siril_log_debug("buffer is NULL in data format conversion\n"); return NULL; }
	float *buf = malloc(ndata * sizeof(float));
	if (!buf) {
		PRINT_ALLOC_ERR;
	} else {
		for (size_t i = 0; i < ndata; i++) {
			buf[i] = uchar_to_float_range((BYTE) buffer[i]);
		}
	}
	return buf;
}

/**
* Converts a channel number from a color image to its name.
* @param channel the channel number [0, 2]
* @return the string containing the name of the channel's color
*/
const char *channel_number_to_name(int channel) {
	switch (channel) {
		case 0:
			return _("red");
		case 1:
			return _("green");
		case 2:
			return _("blue");
		default:
			g_warning("unknown channel number %d\n", channel);
			return "";
	}
}

/**
*  Searches for an extension '.something' in filename from the end
*  @param filename input filename or path
*  @return the index of the first '.' found
*/
int get_extension_index(const char *filename) {
	if (!filename) // handle NULL filename
		return -1;
	if (filename[0] == '\0') // handle empty string
		return -1;
	if (strlen(filename) > 4096)
		return -1; // sanitize against excessive filename lengths

	for (int i = strlen(filename) - 1; i > 0; i--) {
		if (filename[i] == '\\' || filename[i] == '/')
			break;
		if (filename[i] == '.')
			return i;
	}
	return -1;
}

/**
* Get the extension of a file, without the dot.
* @param filename input filename or path
* @return extension pointed from the filename itself or NULL
*/
const char *get_filename_ext(const char *filename) {
	gchar *basename;
	int len;
	const char *dot, *p;

	basename = g_path_get_basename(filename);
	len = strlen(filename) - strlen(basename);
	g_free(basename);

	p = filename + len;
	if (g_str_has_suffix(p, ".fz")) {
		int l = strlen(p);
		for (int i = l - 1 - 3; i >= 0; i--) {
			if ((p[i] == '.')) {
				return (p + i + 1);
			}
		}
	}
	dot = strrchr(p, '.');
	if (!dot || dot == p) {
		return NULL;
	}
	return dot + 1;
}

/**
*
* @param filename
* @return the type of the file from its filename
*/
image_type get_type_from_filename(const gchar *filename) {
	const char *extension = get_filename_ext(filename);
	if (!extension)
		return TYPEUNDEF;
	return get_type_for_extension(extension);
}

/**
* Removes extension of the filename or path
* @param filename file path with extension
* @return newly allocated filename without extension
*/
char *remove_ext_from_filename(const char *filename) {
	char *file = NULL;
	int ext_index = -1;

	for (int i = strlen(filename) - 1; i > 0; i--) {
		if (filename[i] == '\\' || filename[i] == '/')
			break;
		if (filename[i] == '.') {
			ext_index = i;
			break;
		}
	}
	if (ext_index == -1)
		return strdup(filename);

	file = malloc(ext_index + 1);
	strncpy(file, filename, ext_index);
	file[ext_index] = '\0';
	return file;
}

char *remove_all_ext_from_filename(const char *filename) {
	char *file = NULL;
	int ext_index = -1;

	// Find the first dot after the last path separator
	for (int i = strlen(filename) - 1; i > 0; i--) {
		if (filename[i] == '\\' || filename[i] == '/')
			break;
		if (filename[i] == '.') {
			ext_index = i;  // Keep updating to find the first dot, not the last
		}
	}

	if (ext_index == -1)
		return strdup(filename);

	file = malloc(ext_index + 1);
	strncpy(file, filename, ext_index);
	file[ext_index] = '\0';
	return file;
}

/**
* Replaces the extension of a file name or path
* @param path the original path
* @param new_ext the next extension to put
* @return a new string with the new extension
*/
gchar *replace_ext(const char *path, const char *new_ext) {
	int idx = get_extension_index(path);
	gchar *retval = g_strdup(path);
	if (idx != -1)
		retval[idx] = '\0';
	return str_append(&retval, new_ext);
}

/**
* Check is a string contains directory separators and thus represent a path
* @param file the string to test
* @return true if it contains a separator
*/
gboolean string_is_a_path(const char *file) {
	int len = strlen(file);
	for (int i = 0; i < len; i++) {
		if (file[i] == '\\' || file[i] == '/')
			return TRUE;
	}
	return FALSE;
}

#ifdef _WIN32
/* Returns TRUE if filename is a reparse point (symlink/junction). Uses the
 * wide API so that non-ASCII (UTF-8) paths are handled correctly; GetFileAttributesA
 * would interpret the path in the legacy ANSI code page and fail on national
 * characters. Also returns FALSE on error rather than misreading
 * INVALID_FILE_ATTRIBUTES as a reparse point. */
static gboolean win32_is_reparse_point(const char *filename) {
	wchar_t *wfilename = g_utf8_to_utf16(filename, -1, NULL, NULL, NULL);
	if (!wfilename)
		return FALSE;
	DWORD attrs = GetFileAttributesW(wfilename);
	g_free(wfilename);
	return (attrs != INVALID_FILE_ATTRIBUTES) && (attrs & FILE_ATTRIBUTE_REPARSE_POINT);
}
#endif

/**
* Tests whether the given file is either regular or a symlink
* @param filename input
* @return 1 if file is readable (not actually opened to verify)
*/
int is_readable_file(const char *filename) {
	GStatBuf sts;
	if (g_lstat(filename, &sts))
		return 0;
	return S_ISREG (sts.st_mode) ||
#ifndef _WIN32
		S_ISLNK(sts.st_mode);
#else
		win32_is_reparse_point(filename);
#endif
}

/**
* Tests whether the given file is a symlink
* @param filename input
* @return 1 if file is symlink
*/
int is_symlink_file(const char *filename) {
	GStatBuf sts;
	if (g_lstat(filename, &sts))
		return 0;
#ifndef _WIN32
	if (S_ISLNK(sts.st_mode))
#else
	if (win32_is_reparse_point(filename))
#endif
		return 1;
	return 0;
}

/*
* Wrapper around g_mkdir_with_parents that displays a readable error if it fails
*/
gint siril_mkdir_with_parents(const gchar* pathname, gint mode) {
	gint result = g_mkdir_with_parents(pathname, mode);
	if (result != 0) {
		int saved_errno = errno;
		siril_log_error(_("Failed to create directory '%s': %s\n"), pathname, g_strerror(saved_errno));
	}
	return result;
}


// https://en.wikipedia.org/wiki/Filename#Reserved_characters_and_words
// we still allow for '.' though
static gchar forbidden_char[] = { '/', '\\', '"', '\'' , '?', '%', '*', ':', '|', '<', '>', ';', '='};

gboolean is_forbiden_in_filename(gchar c) {
	for (int i = 0; i < G_N_ELEMENTS(forbidden_char); i++) {
		if (c == forbidden_char[i])
			return TRUE;
	}
	return FALSE;
}

gboolean file_name_has_invalid_chars(const char *name) {
	if (!name)
		return TRUE;	// NULL is kind of invalid
	int l = strlen(name);
	for (int i = 0; i < l; i++)
		if (is_forbiden_in_filename(name[i]))
			return TRUE;
	return FALSE;
}

void replace_invalid_chars(char *name, char repl) {
	if (!name)
		return;	// NULL is kind of invalid
	int l = strlen(name);
	for (int i = 0; i < l; i++)
		if (is_forbiden_in_filename(name[i]))
			name[i] = repl;
	return;
}

/**
* Replace non-ASCII characters with their ASCII equivalents if possible.
*
* This function normalizes the input UTF-8 string by decomposing
* accented characters into their base characters plus accent marks.
* It then filters out non-ASCII characters and retains only printable ASCII characters.
*
* @param str The input UTF-8 string to be processed.
* @return A newly allocated UTF-8 string where non-ASCII characters are replaced
*         with their ASCII equivalents or removed if no equivalent exists.
*         The caller is responsible for freeing the returned string.
*/
gchar* replace_wide_char(const gchar *str) {
	// Normalize the input string to NFD (Normalization Form Decomposition)
	// This separates combined characters into their base and accent components
	gchar *normalized_str = g_utf8_normalize(str, -1, G_NORMALIZE_NFD);
	if (normalized_str == NULL) {
		// If normalization fails, return NULL
		return NULL;
	}

	// Create a new GString to accumulate the ASCII result
	GString *ascii_str = g_string_new(NULL);

	for (const gchar *p = normalized_str; *p != '\0'; p = g_utf8_next_char(p)) {
		// Get the Unicode code point for the current character
		gunichar ch = g_utf8_get_char(p);

		// Check if the character is printable
		if (g_unichar_isprint(ch)) {
			// If the character is an ASCII character (code points 0x00 to 0x7F)
			if (ch <= 0x7F) {
				// Append the ASCII character directly to the result string
				g_string_append_unichar(ascii_str, ch);
			} else {
				// For non-ASCII characters, decompose them into their UTF-8 representation
				gchar decomposed[5] = { 0 }; // Buffer to hold the decomposed UTF-8 characters
				gint decomposed_len = g_unichar_to_utf8(ch, decomposed);

				// Iterate over each decomposed character
				for (gint i = 0; i < decomposed_len; i++) {
					// Append only printable ASCII characters (code points 0x20 to 0x7E) to the result string
					if (decomposed[i] >= 0x20 && decomposed[i] <= 0x7E) {
						g_string_append_c(ascii_str, decomposed[i]);
					}
				}
			}
		}
	}

	g_free(normalized_str);

	return g_string_free(ascii_str, FALSE);
}

static image_type determine_image_type_from_magic(const uint8_t *magic, size_t bytes_read) {
	if (bytes_read < 2) return TYPEUNDEF;

	if (magic[0] == 'B' && magic[1] == 'M')
		return TYPEBMP;
	if (bytes_read >= 9 && memcmp(magic, "SIMPLE  =", 9) == 0)
		return TYPEFITS;
	if (bytes_read >= 4 && magic[0] == 0xFC && magic[1] == 0x31 && magic[2] == 0x22 && magic[3] == 0x01)
		return TYPEPIC;
	if (bytes_read >= 3 && magic[0] == 0xFF && magic[1] == 0xD8 && magic[2] == 0xFF)
		return TYPEJPG;
	if (bytes_read >= 8 && memcmp(magic, "\x89PNG\r\n\x1A\n", 8) == 0)
		return TYPEPNG;
	if (bytes_read >= 4 && ((memcmp(magic, "II*\0", 4) == 0) || (memcmp(magic, "MM\0*", 4) == 0)))
		return TYPETIFF;
	if (bytes_read >= 3 && (memcmp(magic, "P5\n", 3) == 0 || memcmp(magic, "P6\n", 3) == 0))
		return TYPEPNM;
	if (bytes_read >= 14 && memcmp(magic, "LUCAM-RECORDER", 14) == 0)
		return TYPESER;
	if (bytes_read >= 4 && memcmp(magic, "XISF", 4) == 0)
		return TYPEXISF;
	if (bytes_read >= 12 && ((memcmp(magic + 4, "ftypheic", 8) == 0) || (memcmp(magic + 4, "ftypmif1", 8) == 0)))
		return TYPEHEIF;
	if (bytes_read >= 12 && memcmp(magic + 4, "ftypavif", 8) == 0)
		return TYPEAVIF;
	// JPEG XL comes in two flavours: a raw codestream starting with the
	// 2-byte marker FF 0A, or an ISO/IEC 18181-2 container whose first box
	// is the 12-byte signature box 00 00 00 0C "JXL " 0D 0A 87 0A. libjxl
	// decodes both, but only the codestream was recognised here, so
	// containerised files (e.g. saved by GIMP or libjxl >= 0.12 for high
	// bit-depth images) were rejected before reaching the decoder.
	if (bytes_read >= 2 && magic[0] == 0xFF && magic[1] == 0x0A)
		return TYPEJXL;
	if (bytes_read >= 12 && memcmp(magic, "\x00\x00\x00\x0C\x4A\x58\x4C\x20\x0D\x0A\x87\x0A", 12) == 0)
		return TYPEJXL;
#ifdef HAVE_FFMS2
	// Film containers — all routed to TYPEAVI since films.c handles every flavor via FFMS2.
	// The image-bearing ISOBMFF variants (HEIF/AVIF) are matched above, so any remaining
	// "ftyp" at offset 4 is a video MP4/MOV/M4V.
	if (bytes_read >= 12 && memcmp(magic, "RIFF", 4) == 0 && memcmp(magic + 8, "AVI ", 4) == 0)
		return TYPEAVI;
	if (bytes_read >= 8 && memcmp(magic + 4, "ftyp", 4) == 0)
		return TYPEAVI;
	if (bytes_read >= 4 && magic[0] == 0x1A && magic[1] == 0x45 && magic[2] == 0xDF && magic[3] == 0xA3)
		return TYPEAVI;
	if (bytes_read >= 4 && magic[0] == 0x00 && magic[1] == 0x00 && magic[2] == 0x01 &&
			(magic[3] == 0xBA || magic[3] == 0xB3))
		return TYPEAVI;
#endif
	return TYPEUNDEF;
}


/** Tests if filename is the canonical name of a known file type
*  If filename contains an extension, only this file name is tested, else all
*  extensions are tested for the file name until one is found.
* @param[in] filename the filename to test for.
* @param[in] type is set according to the result of the test.
* @param[out] realname (optional) is set according to the found file name: it
*  must be freed with when no longer needed.
* @return 0 if success, 1 if error
*/

int stat_file(const char *filename, image_type *type, char **realname) {
	if (!filename || !type) return 1;
	*type = TYPEUNDEF;
	if (filename[0] == '\0') return 1;

	const char *extension = get_filename_ext(filename);

	// Case 1: File has an extension
	if (extension) {
		if (!is_readable_file(filename)) return 1;

		*type = get_type_for_extension(extension);
		if (*type == TYPEFITS || *type == TYPERAW) {
			// Fast path: FITS files validated via extension + lstat only
			// RAW are also validated via extension. If not it opens the image already processed.
			if (realname) *realname = strdup(filename);
			return 0;
		}

		// files that require magic number verification
		FILE *file = g_fopen(filename, "rb");
		if (!file) return 1;

		uint8_t magic[16];
		size_t bytes_read = fread(magic, 1, sizeof(magic), file);
		fclose(file);

		// Magic wins when it gives a definite answer (handles renamed files),
		// but a TYPEUNDEF result must not clobber a valid extension-derived
		// type — otherwise any container we don't sniff (e.g. an old MOV with
		// no ftyp atom at the head) would be rejected despite a known extension.
		image_type magic_type = determine_image_type_from_magic(magic, bytes_read);
		if (magic_type != TYPEUNDEF)
			*type = magic_type;
		else if (*type == TYPEUNDEF)
			return 1;
		if (realname) *realname = strdup(filename);
		return 0;
	}

	// Case 2: No extension - test candidates
	for (int k = 0; k < 2; k++) {
		for (int i = 0; supported_extensions[i]; i++) {
			GString *testName = g_string_new(filename);
			const char *ext = supported_extensions[i];

			// Case 2a: Generate uppercase/lowercase variants
			if (k == 1) {
				gchar *upper_ext = g_ascii_strup(ext, -1);
				g_string_append(testName, upper_ext);
				g_free(upper_ext);
			} else {
				g_string_append(testName, ext);
			}

			gchar *candidate = g_string_free(testName, FALSE);

			// Fast check first
			if (!is_readable_file(candidate)) {
				g_free(candidate);
				continue;
			}

			image_type candidate_type = get_type_for_extension(ext + 1);
			if (candidate_type != TYPEJPG) {
				// Non-JPEG: trust extension + lstat
				*type = candidate_type;
				if (realname) *realname = strdup(candidate);
				g_free(candidate);
				return 0;
			}

			// JPEG candidate: verify with magic
			FILE *file = g_fopen(candidate, "rb");
			if (!file) {
				g_free(candidate);
				continue;
			}

			uint8_t magic[16];
			size_t bytes_read = fread(magic, 1, sizeof(magic), file);
			fclose(file);

			image_type magic_type = determine_image_type_from_magic(magic, bytes_read);
			if (magic_type != TYPEUNDEF) {
				*type = magic_type;
				if (realname) *realname = strdup(candidate);
				g_free(candidate);
				return 0;
			}
			g_free(candidate);
		}
	}
	return 1;
}

static gchar* siril_canonicalize_filename(const gchar *filename,
		const gchar *relative_to)
{
#if GLIB_CHECK_VERSION(2,58,0)
	return g_canonicalize_filename(filename, relative_to);
}
#else
/**
* g_canonicalize_filename:
* @filename: (type filename): the name of the file
* @relative_to: (type filename) (nullable): the relative directory, or %NULL
* to use the current working directory
*
* Gets the canonical file name from @filename. All triple slashes are turned into
* single slashes, and all `..` and `.`s resolved against @relative_to.
*
* Symlinks are not followed, and the returned path is guaranteed to be absolute.
*
* If @filename is an absolute path, @relative_to is ignored. Otherwise,
* @relative_to will be prepended to @filename to make it absolute. @relative_to
* must be an absolute path, or %NULL. If @relative_to is %NULL, it'll fallback
* to g_get_current_dir().
*
* This function never fails, and will canonicalize file paths even if they don't
* exist.
*
* No file system I/O is done.
*
* Returns: (type filename) (transfer full): a newly allocated string with the
* canonical file path
* Since: 2.58
*/
gchar *canon, *start, *p, *q;
guint i;

g_return_val_if_fail (relative_to == NULL || g_path_is_absolute (relative_to), NULL);

if (!g_path_is_absolute (filename))
	{
	gchar *cwd_allocated = NULL;
	const gchar  *cwd;

	if (relative_to != NULL)
		cwd = relative_to;
	else
		cwd = cwd_allocated = g_get_current_dir ();

	canon = g_build_filename (cwd, filename, NULL);
	g_free (cwd_allocated);
	}
else
	{
	canon = g_strdup (filename);
	}

start = (char *)g_path_skip_root (canon);

if (start == NULL)
	{
	/* This shouldn't really happen, as g_get_current_dir() should
		return an absolute pathname, but bug 573843 shows this is
		not always happening */
	g_free (canon);
	return g_build_filename (G_DIR_SEPARATOR_S, filename, NULL);
	}

/* POSIX allows double slashes at the start to
* mean something special (as does windows too).
* So, "//" != "/", but more than two slashes
* is treated as "/".
*/
i = 0;
for (p = start - 1;
	(p >= canon) &&
		G_IS_DIR_SEPARATOR (*p);
	p--)
	i++;
if (i > 2)
	{
	i -= 1;
	start -= i;
	memmove (start, start+i, strlen (start+i) + 1);
	}

/* Make sure we're using the canonical dir separator */
p++;
while (p < start && G_IS_DIR_SEPARATOR (*p))
	*p++ = G_DIR_SEPARATOR;

p = start;
while (*p != 0)
	{
	if (p[0] == '.' && (p[1] == 0 || G_IS_DIR_SEPARATOR (p[1])))
		{
		memmove (p, p+1, strlen (p+1)+1);
		}
	else if (p[0] == '.' && p[1] == '.' && (p[2] == 0 || G_IS_DIR_SEPARATOR (p[2])))
		{
		q = p + 2;
		/* Skip previous separator */
		p = p - 2;
		if (p < start)
			p = start;
		while (p > start && !G_IS_DIR_SEPARATOR (*p))
			p--;
		if (G_IS_DIR_SEPARATOR (*p))
			*p++ = G_DIR_SEPARATOR;
		memmove (p, q, strlen (q)+1);
		}
	else
		{
		/* Skip until next separator */
		while (*p != 0 && !G_IS_DIR_SEPARATOR (*p))
			p++;

		if (*p != 0)
			{
			/* Canonicalize one separator */
			*p++ = G_DIR_SEPARATOR;
			}
		}

	/* Remove additional separators */
	q = p;
	while (*q && G_IS_DIR_SEPARATOR (*q))
		q++;

	if (p != q)
		memmove (p, q, strlen (q) + 1);
	}

/* Remove trailing slashes */
if (p > start && G_IS_DIR_SEPARATOR (*(p-1)))
	*(p-1) = 0;

return canon;
}
#endif

/** Try to change the CWD to the argument, absolute or relative.
*  If success, the new CWD is written to com.wd
*  @param[in] dir absolute or relative path we want to set as cwd
*  @param[out] err error message when return value is different of 1. Can be NULL if message is not needed.
*  @return 0 if success, any other values for error
*/
int siril_change_dir(const char *dir, gchar **err) {
	gchar *error = NULL;
	int retval = 0;
	char *new_dir = NULL;

	if (dir == NULL || dir[0] == '\0') {
		error = siril_log_message(_("Unknown error\n"));
		retval = -1;
	} else if (!g_file_test(dir, G_FILE_TEST_EXISTS)) {
		error = siril_log_message(_("'%s' No such file or directory\n"), dir);
		retval = 2;
	} else if (!g_file_test(dir, G_FILE_TEST_IS_DIR)) {
		error = siril_log_message(_("'%s' is not a directory\n"), dir);
		retval = 3;
	} else if (g_access(dir, W_OK)) {
		error = siril_log_error(_("You don't have permission "
				"to write in this directory: '%s'\n"), dir);
		retval = 4;
	} else {
		/* sequences are invalidate when cwd is changed */
		close_sequence(FALSE);
		if (!g_chdir(dir)) {
			/* do we need to search for sequences in the directory now? We still need to
			* press the check seq button to display the list, and this is also done there. */
			/* check_seq();
			update_sequence_list();*/
			// Always canonicalise so com.wd has a consistent form (native
			// separators, no trailing slash, resolved '.'/'..'); this keeps later
			// byte-wise comparisons of com.wd against other paths reliable. For a
			// relative dir, com.wd is the base it is resolved against. Note
			// g_canonicalize_filename does no I/O and does not resolve symbolic
			// links, so the "don't follow symbolic links" intent is preserved.
			new_dir = siril_canonicalize_filename(dir, com.wd);
			g_free(com.wd);
			com.wd = new_dir;

		siril_log_message(_("Setting CWD (Current Working Directory) to '%s'\n"), com.wd);
		retval = 0;
		} else {
			int saved_errno = errno;
			error = siril_log_error(_("Could not change directory to '%s'(error code %d: %s).\n"), dir, saved_errno, g_strerror(saved_errno));
			retval = 1;
		}
	}
	if (err) {
		*err = error;
	}
	return retval;
}


/**
* Expands the ~ in filenames
* @param[in] filename input filename
* @param[in] size maximum size of the filename
*/
void expand_home_in_filename(char *filename, int size) {
	if (filename[0] == '~' && filename[1] == '\0')
		strcat(filename, G_DIR_SEPARATOR_S);
	int len = strlen(filename);
	if (len < 2)
		return;		// not very necessary now with the first line
	if (filename[0] == '~' && filename[1] == G_DIR_SEPARATOR) {
		const gchar *homepath = g_get_home_dir();
		int j, homelen = strlen(homepath);
		if (len + homelen > size - 1) {
			siril_log_message(_("Filename is too long, not expanding it\n"));
			return;
		}
		for (j = len; j > 0; j--)		// edit in place
			filename[j + homelen - 1] = filename[j];
		// the -1 above is tricky: it's the removal of the ~ character from
		// the original string
		memcpy(filename, homepath, homelen);
	}
}

/**
* Tries to get normalized value of a fit image. Make assumption that
* an image with no values greater than 2^8 comes from 8-bit images
* @param fit input FITS image
* @return 255 or 65535 if 8- or 16-bit image
*/
double get_normalized_value(fits *fit) {
	if (fit->type == DATA_USHORT) {
		image_find_minmax(fit);
		if (fit->maxi <= UCHAR_MAX_DOUBLE)
			return UCHAR_MAX_DOUBLE;
		return USHRT_MAX_DOUBLE;
	}
	if (fit->type == DATA_FLOAT) {
		return 1.0;
	}
	return -1.0;
}

/**
* append a string to the end of an existing string
* @param data original string
* @param newdata suffix to add
* @return a new string that should be freed when no longer needed
*/
gchar* str_append(gchar** data, const gchar* newdata) {
	gchar* p;
	int len = (*data ? strlen(*data) : 0);
	if ((p = g_try_realloc(*data, len + strlen(newdata) + 1)) == NULL) {
		g_free(p);
		PRINT_ALLOC_ERR;
		return NULL;
	}
	*data = p;
	gsize destsize = len + strlen(newdata);
	if (g_strlcpy(*data + len, newdata, destsize) >= destsize) {
		siril_log_debug("FIXME: truncation occurred in str_append()\n");
	}
	return *data;
}

/**
* Cut a base name to 120 characters and add a trailing underscore if needed.
* WARNING: may return a newly allocated string and free the argument
* @param root the original base name
* @param can_free allow root to be freed in case a new string is allocated
* @return a string ending with trailing underscore
*/
char *format_basename(char *root, gboolean can_free) {
	int len = strlen(root);
	if (len > 120) {
		root[120] = '\0';
		len = 120;
	}
	if (root[len - 1] == '-' || root[len - 1] == '_') {
		return root;
	}

	char *appended = malloc(len + 2);
	if (!appended)
		return NULL;
	sprintf(appended, "%s_", root);
	if (can_free)
		free(root);
	return appended;
}

/**
* Computes slope using low and high values
* @param lo low value
* @param hi high value
* @return the computed slope
*/
float compute_slope(WORD *lo, WORD *hi) {
	int ilo, ihi;
	gui_iface.get_display_lo_hi(&ilo, &ihi);
	*lo = (WORD)ilo;
	*hi = (WORD)ihi;
	return UCHAR_MAX_SINGLE / (float) (*hi - *lo);
}

/**
* Truncate a string str to not exceed an length of size
* @param str the string to be truncated
* @param size maximum size of the string
* @return the truncated size starting by "..." and followed by "/"
* if possible
*/
gchar *siril_truncate_str(gchar *str, gint size) {
	GString *trunc_str = g_string_new(str);
	gint len = strlen(str);

	if (len > size) {
		gint pos = len - size;
		/* locate first "/" */
		const char *ptr = strchr(str + pos, G_DIR_SEPARATOR);
		if (ptr != NULL) {
			pos = ptr - str;
		}
		trunc_str = g_string_erase(trunc_str, 0, pos);
		trunc_str = g_string_prepend(trunc_str, "...");
	}
	return g_string_free(trunc_str, FALSE);
}

/**
*
* @param list
* @param arg_count
* @return
*/
gchar **glist_to_array(GList *list, int *arg_count) {
	int count;
	if (arg_count && *arg_count > 0)
		count = *arg_count;
	else {
		count = g_list_length(list);
		if (arg_count)
			*arg_count = count;
	}
	char **array = g_malloc((count + 1) * sizeof(char *));
	if (!array) {
		PRINT_ALLOC_ERR;
		return NULL;
	}
	GList *orig_list = list;
	for (int i = 0; i < count && list; list = list->next, i++)
		array[i] = g_strdup(list->data);
	array[count] = NULL;
	g_list_free_full(orig_list, g_free);
	return array;
}

/**
*
* @param uri_string
* @return a new allocated string
*/
gchar* url_cleanup(const gchar *uri_string) {
	GString *copy;
	const gchar *end;

	/* Skip leading whitespace */
	while (g_ascii_isspace(*uri_string))
		uri_string++;

	/* Ignore trailing whitespace */
	end = uri_string + strlen(uri_string);
	while (end > uri_string && g_ascii_isspace(*(end - 1)))
		end--;

	/* Copy the rest, encoding unencoded spaces and stripping other whitespace */
	copy = g_string_sized_new(end - uri_string);
	while (uri_string < end) {
		if (*uri_string == ' ')
			g_string_append(copy, "%20");
		else if (g_ascii_isspace(*uri_string))
			; // @suppress("Suspicious semicolon")
		else
			g_string_append_c(copy, *uri_string);
		uri_string++;
	}

	return g_string_free(copy, FALSE);
}

/**
* Deblanks a string
* @param s string to be deblanked
*/
void remove_spaces_from_str(gchar *s) {
	gchar *d = s;
	do {
		while (g_ascii_isspace(*d)) {
			++d;
		}
	} while((*s++ = *d++));
}

/**
* Checks if the given UTF-8 encoded string contains any whitespace characters.
* @param str The UTF-8 encoded string to check.
* @return TRUE if the string contains at least one whitespace character; FALSE otherwise.
*/
gboolean string_has_space(const gchar *str) {
	if (str == NULL) {
		return FALSE;
	}

	const gchar *p = str;

	while (*p) {
		gunichar c = g_utf8_get_char(p);
		if (g_unichar_isspace(c)) {
			return TRUE;
		}
		p = g_utf8_next_char(p);
	}

	return FALSE;
}


/**
* Removing trailing carriage return and newline characters in-place
* @param the string that will be modified, allocation unchanged
*/
void remove_trailing_eol(char *str) {
	int i = strlen(str) - 1;
	while (i >= 0 && (str[i] == '\r' || str[i] == '\n'))
		str[i--] = '\0';
}

gboolean string_is_a_number(const char *str) {
	/* the first character check rejects leading spaces, inf and nan */
	if (!str || (str[0] != '-' && str[0] != '+' && str[0] != '.' && !g_ascii_isdigit(str[0])))
		return FALSE;
	gchar *end;
	double value = g_ascii_strtod(str, &end);
	return end != str && *end == '\0' && isfinite(value);
}

#if !GLIB_CHECK_VERSION(2,68,0)
/**
* g_string_replace:
* @string: a #GString
* @find: the string to find in @string
* @replace: the string to insert in place of @find
* @limit: the maximum instances of @find to replace with @replace, or `0` for
* no limit
*
* Replaces the string @find with the string @replace in a #GString up to
* @limit times. If the number of instances of @find in the #GString is
* less than @limit, all instances are replaced. If the number of
* instances is `0`, all instances of @find are replaced.
*
* If @find is the empty string, since versions 2.69.1 and 2.68.4 the
* replacement will be inserted no more than once per possible position
* (beginning of string, end of string and between characters). This did
* not work correctly in earlier versions.
*
* Returns: the number of find and replace operations performed.
*
* Since: 2.68
*/
guint
g_string_replace (GString     *string,
				const gchar *find,
				const gchar *replace,
				guint        limit)
{
gsize f_len, r_len, pos;
gchar *cur, *next;
gint n = 0;

g_return_val_if_fail (string != NULL, 0);
g_return_val_if_fail (find != NULL, 0);
g_return_val_if_fail (replace != NULL, 0);

f_len = strlen (find);
r_len = strlen (replace);
cur = string->str;

while ((next = strstr (cur, find)) != NULL)
	{
	pos = next - string->str;
	g_string_erase (string, pos, f_len);
	g_string_insert (string, pos, replace);
	cur = string->str + pos + r_len;
	n++;
	/* Only match the empty string once at any given position, to
	* avoid infinite loops */
	if (f_len == 0)
		{
		if (cur[0] == '\0')
			break;
		else
			cur++;
		}
	if (n == limit)
		break;
	}

return n;
}
#endif

/*
* str_replace()
*
* Substring replacement utility function for use with basic null
* terminated char* strings that can't be handled with the glib
* functions of similar purpose.
*
* Calling function must initialize a char* to hold the result.
* result is malloc()ed here and is the responsibility of the calling
* function to free.
*/

char *str_replace(char *orig, const char *rep, char *with) {
	char *result; // the return string
	char *ins;    // the next insert point
	char *tmp;    // varies
	int len_rep;  // length of rep (the string to remove)
	int len_with; // length of with (the string to replace rep with)
	int len_front; // distance between rep and end of last rep
	int count;    // number of replacements


	// sanity checks and initialization
	if (!orig || !rep)
		return NULL;
	len_rep = strlen(rep);
	if (len_rep == 0)
		return NULL; // empty rep causes infinite loop during count
	if (!with)
		with = "";
	len_with = strlen(with);

	// count the number of replacements needed
	ins = orig;
	for (count = 0; (tmp = strstr(ins, rep)); ++count) {
		ins = tmp + len_rep;
	}

	tmp = result = malloc(strlen(orig) + (len_with - len_rep) * count + 1);

	if (!result)
		return NULL;

	// first time through the loop, all the variable are set correctly
	// from here on,
	//    tmp points to the end of the result string
	//    ins points to the next occurrence of rep in orig
	//    orig points to the remainder of orig after "end of rep"
	while (count--) {
		ins = strstr(orig, rep);
		len_front = ins - orig;
		tmp = strncpy(tmp, orig, len_front) + len_front;
		tmp = strcpy(tmp, with) + len_with;
		orig += len_front + len_rep; // move to next "end of rep"
	}
	strcpy(tmp, orig);
	return result;
}

/**
* Deblanks a string and replace spaces with char c
* Multiple adjacent spaces are replaced only once
* @param s string to be deblanked
* @param c character to replace spaces
*/
void replace_spaces_from_str(gchar *s, gchar c) {
	gchar *d = s;
	do {
		while (g_ascii_isspace(*d)) {
			++d;
		}
		if ((d > s) && g_ascii_isspace(*(d - 1))) {
			*(d-1) = c;
			--d;
		}
	} while((*s++ = *d++));
}

void replace_char_from_str(gchar *s, gchar in, gchar out) {
	gchar *d = s;
	while (*d) {
		if (*d == in) {
			*d = out;
		}
		d++;
	}
}

/**
* Recomposes a string from words, with a space between each.
* @param words a NULL-terminated array of words
* @return a string to be freed with g_free()
*/
gchar *build_string_from_words(char **words) {
	GString *str = g_string_new(words[0]);
	int i = 1;
	while (words[i]) {
		g_string_append_printf(str, " %s", words[i]);
		i++;
	}
	return g_string_free(str, FALSE);
}

/**
* Appends elements to an existing array.
* @param array an NULL-terminated array sufficiently allocated to contain the
* extra elements at its end. It will be NULL-terminated after append.
* @param elements a NULL-terminated array of elements to add to array
*/
void append_elements_to_array(char **array, char **elements) {
	int i = 0, j = 0;
	while (array[i]) i++;
	while (elements[j])
		array[i++] = elements[j++];
	array[i] = NULL;
}

/**
* siril_any_to_utf8()
* @str: (array length=len): The string to be converted to UTF-8.
* @len:            The length of the string, or -1 if the string
*                  is nul-terminated.
* @warning_format: The message format for the warning message if conversion
*                  to UTF-8 fails. See the <function>printf()</function>
*                  documentation.
* @...:            The parameters to insert into the format string.
*
* This function takes any string (UTF-8 or not) and always returns a valid
* UTF-8 string.
*
* If @str is valid UTF-8, a copy of the string is returned.
*
* If UTF-8 validation fails, g_locale_to_utf8() is tried and if it
* succeeds the resulting string is returned.
*
* Otherwise, the portion of @str that is UTF-8, concatenated
* with "(invalid UTF-8 string)" is returned. If not even the start
* of @str is valid UTF-8, only "(invalid UTF-8 string)" is returned.
*
* Returns: The UTF-8 string as described above.
**/

gchar * siril_any_to_utf8 (const gchar *str, gssize len, const gchar *warning_format, ...) {
	const gchar *start_invalid;
	gchar *utf8;

	if (g_utf8_validate (str, len, &start_invalid)) {
		if (len < 0)
			utf8 = g_strdup (str);
		else
			utf8 = g_strndup (str, len);
	} else {
		utf8 = g_locale_to_utf8 (str, len, NULL, NULL, NULL);
	}

	if (! utf8) {
		if (warning_format) {
			va_list warning_args;

			va_start (warning_args, warning_format);

			g_logv (G_LOG_DOMAIN, G_LOG_LEVEL_MESSAGE,
					warning_format, warning_args);

			va_end (warning_args);
		}

		if (start_invalid > str) {
			gchar *tmp;

			tmp = g_strndup (str, start_invalid - str);
			utf8 = g_strconcat (tmp, " ", _("(invalid UTF-8 string)"), NULL);
			g_free (tmp);
		} else {
			utf8 = g_strdup (_("(invalid UTF-8 string)"));
		}
	}
	return utf8;
}

/**
* Get the file extension following the fz flag. If the file is
* compressed, fz is appended to the file extension.
* @param fz flag to know if the fz extension must be appended.
* @return a string that must not be freed
*/
static const gchar *ext_fz[] = { ".fit.fz", ".fits.fz", ".fts.fz" };
const gchar *get_com_ext(gboolean fz) {
	if (fz) {
		for (int i = 0; i < G_N_ELEMENTS(ext_fz); i++) {
			if (g_str_has_prefix(ext_fz[i], com.pref.ext)) return ext_fz[i];
		}
	}
	return com.pref.ext;
}

/* com.pref.ext ends up in the name of every FITS file we write, it can only be
 * one of the extensions we know how to read back, in lower case and with its
 * leading dot */
gboolean is_valid_fits_extension(const gchar *extension) {
	static const gchar *ext[] = { ".fit", ".fits", ".fts" };
	if (!extension)
		return FALSE;
	for (int i = 0; i < G_N_ELEMENTS(ext); i++) {
		if (!strcmp(extension, ext[i])) return TRUE;
	}
	return FALSE;
}

/*
We have 4 conventions to handle:
- siril: origin bottom left, y up, (0,0) at the corner of first bottom left pixel
- display/cairo: origin top left, y down, (0,0) at the corner of first top left pixel
- WCS/FITS: origin bottom left, y up, (1,1) at the center point of first bottom left pixel (https://www.atnf.csiro.au/people/mcalabre/WCS/Intro/WCS04.html, that is a pixel-one-based (FORTRAN) system)
- OPENCV: origin top left, y down, (0,0) at the center point of first top left pixel
(Both WCS/FITS and OPENCV are pixel-based while Siril and display/cairo are grid-based)
*/

/* converts Siril coordinates to display coordinates */
int siril_to_display(double sx, double sy, double *dx, double *dy, int ry) {
	// if (sx < 0.0 || sy < 0.0 || sy > ry)
	// 		return 1;
	*dx = sx;
	*dy = ry - sy;
	return 0;
}

/* converts display coordinates to Siril */
int display_to_siril(double dx, double dy, double *sx, double *sy, int ry) {
	// if (dx < 0.0 || dy < 0.0 || dy > ry)
	// 		return 1;
	*sx = dx;
	*sy = ry - dy;
	return 0;
}

/* converts FITS/WCS coordinates to display coordinates */
int fits_to_display(double fx, double fy, double *dx, double *dy, int ry) {
	*dx = fx - 0.5;
	*dy = ry - fy + 0.5;
	return 0;
}

// This function turns planar data into interleaved RGB or RRGGBB depending on the max_bitdepth passed.
// It returns 0 on success and a non-zero value on failure.
int interleave(fits *fit, int max_bitdepth, void **interleaved_buffer, int *bit_depth, gboolean force_even) {
	if (max_bitdepth < 8 || (fit->type == DATA_USHORT && max_bitdepth > 16) || (fit->type == DATA_FLOAT && (!(max_bitdepth == 32 || max_bitdepth < 17)))) {
		siril_log_debug("Error: inappropriate max_bitdepth. Setting max_bitdepth to 8 for safety. Report this as a bug.\n");
		max_bitdepth = 8;
	}
	uint8_t *image_buffer = NULL;
	WORD *image_bufferW = NULL;
	float *image_bufferf = NULL;
	void *buffer = NULL;
	size_t datalength;
	int bitdepth;
	WORD *gbuf[3] = { fit->pdata[RLAYER], fit->pdata[GLAYER], fit->pdata[BLAYER] };
	float *gbuff[3] = { fit->fpdata[RLAYER], fit->fpdata[GLAYER], fit->fpdata[BLAYER] };
	size_t width = fit->rx, height = fit->ry;
	if (force_even) {
		if (width % 2) width--;
		if (height % 2) height--;
	}

	if (fit->type == DATA_USHORT) {
		if (fit->orig_bitpix == BYTE_IMG || max_bitdepth == 8) {
			datalength = width * height * fit->naxes[2] * sizeof(BYTE);
			buffer = malloc(datalength);
			image_buffer = (uint8_t*) buffer;
			if (!image_buffer) {
				PRINT_ALLOC_ERR;
				return 1;
			}
			int rshift = fit->orig_bitpix == BYTE_IMG ? 0 : 8;
			for (int i = (height - 1); i >= 0; i--) {
				for (int j = 0; j < width; j++) {
					int pixelIdx = ((i * fit->rx) + j) * fit->naxes[2]; // fit->rx is correct here, it refers to original data full width
					WORD red = *gbuf[RLAYER]++;
					image_buffer[pixelIdx + 0] = truncate_to_BYTE(red >> rshift); // r |-- Set r,g,b components to
					if (fit->naxes[2] == 3) {
						WORD green = *gbuf[GLAYER]++;
						WORD blue = *gbuf[BLAYER]++;
						image_buffer[pixelIdx + 1] = truncate_to_BYTE(green >> rshift); // g |   make this pixel
						image_buffer[pixelIdx + 2] = truncate_to_BYTE(blue >> rshift); // b |
					}
				}
			}
			bitdepth = 8;
		} else {
			datalength = width * height * fit->naxes[2] * sizeof(WORD);
			buffer = malloc(datalength);
			image_bufferW = (uint16_t*) buffer;
			if (!image_bufferW) {
				PRINT_ALLOC_ERR;
				return 1;
			}
			for (int i = (height - 1); i >= 0; i--) {
				for (int j = 0; j < width; j++) {
					int pixelIdx = ((i * fit->rx) + j) * fit->naxes[2]; // fit->rx correct here as above
					WORD red = *gbuf[RLAYER]++;
					image_bufferW[pixelIdx + 0] = red; // r |-- Set r,g,b components to
					if (fit->naxes[2] == 3) {
						WORD green = *gbuf[GLAYER]++;
						WORD blue = *gbuf[BLAYER]++;
						image_bufferW[pixelIdx + 1] = green; // g |   make this pixel
						image_bufferW[pixelIdx + 2] = blue; // b |
					}
				}
			}
			bitdepth = min(max_bitdepth, 16);
		}
	} else {
		if (max_bitdepth == 8) {
			datalength = width * height * fit->naxes[2];
			buffer = malloc(datalength);
			image_buffer = (uint8_t*) buffer;
			if (!image_buffer) {
				PRINT_ALLOC_ERR;
				return 1;
			}
			for (int i = (height - 1); i >= 0; i--) {
				for (int j = 0; j < width; j++) {
					int pixelIdx = ((i * fit->rx) + j) * fit->naxes[2];
					float red = *gbuff[RLAYER]++;
					image_buffer[pixelIdx + 0] = roundf_to_BYTE(red * UCHAR_MAX_SINGLE); // r |-- Set r,g,b components to
					if (fit->naxes[2] == 3) {
						float green = *gbuff[GLAYER]++;
						float blue = *gbuff[BLAYER]++;
						image_buffer[pixelIdx + 1] = roundf_to_BYTE(green * UCHAR_MAX_SINGLE); // g |   make this pixel
						image_buffer[pixelIdx + 2] = roundf_to_BYTE(blue * UCHAR_MAX_SINGLE); // b |
					}
				}
			}
			bitdepth = 8;
		} else if (max_bitdepth < 17) {
			datalength = width * height * fit->naxes[2] * 2;
			buffer = malloc(datalength);
			image_bufferW = (uint16_t*) buffer;
			if (!image_bufferW) {
				PRINT_ALLOC_ERR;
				return 1;
			}
			for (int i = (height - 1); i >= 0; i--) {
				for (int j = 0; j < width; j++) {
					int pixelIdx = ((i * fit->rx) + j) * fit->naxes[2];
					float red = *gbuff[RLAYER]++;
					image_bufferW[pixelIdx + 0] = roundf_to_WORD(red * USHRT_MAX_SINGLE); // r |-- Set r,g,b components to
					if (fit->naxes[2] == 3) {
						float green = *gbuff[GLAYER]++;
						float blue = *gbuff[BLAYER]++;
						image_bufferW[pixelIdx + 1] = roundf_to_WORD(green * USHRT_MAX_SINGLE); // g |   make this pixel
						image_bufferW[pixelIdx + 2] = roundf_to_WORD(blue * USHRT_MAX_SINGLE); // b |
					}
				}
			}
			bitdepth = max_bitdepth;
		} else {
			datalength = width * height * fit->naxes[2] * sizeof(float);
			buffer = malloc(datalength);
			image_bufferf = (float*) buffer;
			if (!image_bufferf) {
				PRINT_ALLOC_ERR;
				return 1;
			}
			for (int i = (height - 1); i >= 0; i--) {
				for (int j = 0; j < width; j++) {
					int pixelIdx = ((i * fit->rx) + j) * fit->naxes[2];
					float red = *gbuff[RLAYER]++;
					image_bufferf[pixelIdx + 0] = red; // r |-- Set r,g,b components to
					if (fit->naxes[2] == 3) {
						float green = *gbuff[GLAYER]++;
						float blue = *gbuff[BLAYER]++;
						image_bufferf[pixelIdx + 1] = green; // g |   make this pixel
						image_bufferf[pixelIdx + 2] = blue; // b |
					}
				}
			}
			bitdepth = 32;
		}
	}
	*interleaved_buffer = buffer;
	*bit_depth = bitdepth;
	return 0;
}

int count_lines_in_textfile(const gchar *filename) {
	GError *error = NULL;
	gchar *contents;
	gsize length;
	gint line_count = 0;

	// Read the contents of the file
	if (!g_file_get_contents(filename, &contents, &length, &error)) {
		g_printerr("Error reading file: %s\n", error->message);
		g_error_free(error);
		return -1;
	}

	// Count the lines in the CSV file
	gchar **lines = g_strsplit_set(contents, "\n", 0);
	for (gchar **line = lines; *line; ++line) {
		if (**line != '\0')  // Non-empty line
			++line_count;
	}

	// Free allocated memory
	g_strfreev(lines);
	g_free(contents);

	return line_count;
}

void copy_filename(const char *filename, char *truncated_filename, size_t max_length) {
	size_t filename_length = strlen(filename);

	if (filename_length <= max_length) {
		strncpy(truncated_filename, filename, max_length);
		truncated_filename[filename_length] = '\0';
		return;
	}

	size_t prefix_length = (max_length - 3) / 2;
	size_t suffix_length = max_length - 3 - prefix_length;

	strncpy(truncated_filename, filename, prefix_length);
	strcpy(truncated_filename + prefix_length, "...");
	strncpy(truncated_filename + prefix_length + 3, filename + filename_length - suffix_length, suffix_length);

	truncated_filename[max_length] = '\0';
}

gboolean is_string_numeric(const gchar *str) {
	// Check if the string is NULL or empty
	if (str == NULL || *str == '\0') {
		return FALSE;
	}

	gboolean has_decimal_point = FALSE;
	const gchar *p = str;

	// Check for an optional leading sign
	if (*p == '-' || *p == '+') {
		p++;
	}

	// Check each character in the string
	for (; *p != '\0'; p++) {
		if (*p == '.') {
			if (has_decimal_point) {
				// More than one decimal point
				return FALSE;
			}
			has_decimal_point = TRUE;
		} else if (!g_ascii_isdigit(*p)) {
			return FALSE;
		}
	}

	return (p > str && (g_ascii_isdigit(*(p - 1)) || has_decimal_point));
}

const gchar* find_first_numeric(const gchar *string) {
	if (string == NULL) {
		return NULL;
	}
	for (const gchar *ptr = string; *ptr != '\0'; ptr++) {
		if (g_ascii_isdigit(*ptr)) {
			return ptr;
		}
	}
	return NULL;
}

const gchar* find_first_nonnumeric(const gchar *string) {
	if (string == NULL) {
		return NULL;
	}
	for (const gchar *ptr = string; *ptr != '\0'; ptr++) {
		if (!g_ascii_isdigit(*ptr)) {
			return ptr;
		}
	}
	return NULL;
}

int count_pattern_occurence(const gchar *string, const gchar *pattern) {
	GRegex *regex;
	GMatchInfo *match_info;
	int count = 0;

	regex = g_regex_new(pattern, G_REGEX_RAW, 0, NULL);
	g_regex_match(regex, string, 0, &match_info);

	// Loop through the matches
	while (g_match_info_matches(match_info)) {
		count++;
		g_match_info_next(match_info, NULL);
	}

	g_match_info_free(match_info);
	g_regex_unref(regex);
	return count;
}

static gboolean is_in_gtk_main_thread(void) {
	return g_main_context_is_owner(g_main_context_default());
}

guint gui_function(GSourceFunc idle_function, gpointer data) {
	if (com.headless) {
		return 0;
	} else if (is_in_gtk_main_thread()) {
		// it is safe to call the function directly
		idle_function(data);
	} else {
		// we aren't in the GTK main thread or a script, so we add an idle
		siril_add_pythonsafe_idle(idle_function, data);
	}
	return 0;
}

gchar *find_file_in_directory(gchar *basename, const gchar *path) {
	gchar *full_path;
	GStatBuf stat_buf;

	// Validate input
	if (!basename || !path) {
		return NULL;
	}

	// Build the full path
	full_path = g_build_filename(path, basename, NULL);

	// Check if file exists and is a regular file
	if (g_stat(full_path, &stat_buf) == 0 &&
		S_ISREG(stat_buf.st_mode)) {
		return full_path;
	}

	// Clean up and return NULL if file not found
	g_free(full_path);
	return NULL;
}

gchar *find_file_recursively(gchar *basename, const gchar *top_path) {
	GDir *dir;
	const gchar *filename;
	gchar *full_path, *file_result = NULL;

	// First, check the current directory
	file_result = find_file_in_directory(basename, top_path);
	if (file_result) {
		return file_result;
	}

	// Open the directory
	dir = g_dir_open(top_path, 0, NULL);
	if (!dir) {
		return NULL;
	}

	// Iterate through directory entries
	while ((filename = g_dir_read_name(dir)) != NULL) {
		// Construct full path
		full_path = g_build_filename(top_path, filename, NULL);

		// Check if it's a directory
		if (g_file_test(full_path, G_FILE_TEST_IS_DIR)) {
			// Ignore . and .. directories
			if (g_strcmp0(filename, ".") != 0 && g_strcmp0(filename, "..") != 0) {
				// Recursively search this subdirectory
				file_result = find_file_recursively(basename, full_path);

				// If file found, free the full path and return

				if (file_result) {
					g_free(full_path);
					g_dir_close(dir);
					return file_result;
				}
			}
		}
		g_free(full_path);
	}

	// Close the directory
	g_dir_close(dir);

	// File not found in this directory tree
	return NULL;
}

char *strdupnullok(char *data) {
	return (data) ? strdup(data) : NULL;
}

// Returns the full path minus the extension
gchar* remove_extension_from_path(const gchar* filepath) {
	if (!filepath) return NULL;

	// Find the last dot in the entire path
	gchar* last_dot = g_strrstr(filepath, ".");

	// Find the last directory separator to ensure the dot is in the filename part
	gchar* last_sep = g_strrstr(filepath, G_DIR_SEPARATOR_S);

	// Only remove extension if:
	// 1. There is a dot
	// 2. The dot comes after the last directory separator (or there's no separator)
	// 3. The dot is not at the end of the string
	if (last_dot &&
		(!last_sep || last_dot > last_sep) &&
		*(last_dot + 1) != '\0') {

		// Create new string up to (but not including) the dot
		return g_strndup(filepath, last_dot - filepath);
	}

	// No extension found, return copy of original
	return g_strdup(filepath);
}

/* ------------------------------------------------------------ */
/* Safe recursive directory deletion                            */
/* ------------------------------------------------------------ */
/*
* Trust model:
* - Safe against accidental symlink traversal and path escape.
* - Mitigates (but does not eliminate) TOCTOU via:
*   - filesystem boundary checks
*   - type re-validation
*   - inode/device consistency checks
* - Not fully hardened against a malicious actor with concurrent write access.
*/

/* Attributes we request during enumeration */
#define DELETE_DIR_ENUM_ATTRS \
	G_FILE_ATTRIBUTE_STANDARD_NAME "," \
	G_FILE_ATTRIBUTE_STANDARD_TYPE "," \
	G_FILE_ATTRIBUTE_ID_FILESYSTEM "," \
	G_FILE_ATTRIBUTE_UNIX_DEVICE "," \
	G_FILE_ATTRIBUTE_UNIX_INODE

typedef struct {
	/* filesystem::id (portable, best effort) */
	gchar    *fs_id;
	gboolean  have_fs_id;

	/* unix::device (when available) */
	guint64   dev;
	gboolean  have_dev;
} DeleteDirContext;

/* Initialize deletion context from the root directory */
static gboolean init_delete_dir_context (GFile *root, DeleteDirContext *ctx, GError **error) {
	g_autoptr(GFileInfo) fs_info = NULL;
	g_autoptr(GFileInfo) stat_info = NULL;

	memset(ctx, 0, sizeof(*ctx));

	/* filesystem::id (portable) */
	fs_info = g_file_query_filesystem_info(
		root,
		G_FILE_ATTRIBUTE_ID_FILESYSTEM,
		NULL,
		NULL
	);

	if (fs_info &&
		g_file_info_get_attribute_type(
			fs_info, G_FILE_ATTRIBUTE_ID_FILESYSTEM)
			== G_FILE_ATTRIBUTE_TYPE_STRING) {

		ctx->fs_id = g_strdup(
			g_file_info_get_attribute_string(
				fs_info, G_FILE_ATTRIBUTE_ID_FILESYSTEM));
		ctx->have_fs_id = TRUE;
	}

	/* unix::device (best effort, Unix-like systems) */
	stat_info = g_file_query_info(
		root,
		G_FILE_ATTRIBUTE_UNIX_DEVICE,
		G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
		NULL,
		NULL
	);

	if (stat_info &&
		g_file_info_get_attribute_type(
			stat_info, G_FILE_ATTRIBUTE_UNIX_DEVICE)
			== G_FILE_ATTRIBUTE_TYPE_UINT64) {

		ctx->dev = g_file_info_get_attribute_uint64(
			stat_info, G_FILE_ATTRIBUTE_UNIX_DEVICE);
		ctx->have_dev = TRUE;
	}

	return TRUE;
}

/* Enforce filesystem boundary conservatively */
static gboolean check_same_filesystem (GFileInfo *info, const DeleteDirContext *ctx) {
	/* Prefer filesystem::id if available on both sides */
	if (ctx->have_fs_id &&
		g_file_info_get_attribute_type(
			info, G_FILE_ATTRIBUTE_ID_FILESYSTEM)
			== G_FILE_ATTRIBUTE_TYPE_STRING) {

		const gchar *child_fs_id =
			g_file_info_get_attribute_string(
				info, G_FILE_ATTRIBUTE_ID_FILESYSTEM);

		if (g_strcmp0(ctx->fs_id, child_fs_id) != 0)
			return FALSE;
	}

	/* Fallback to unix::device if available on both sides */
	if (ctx->have_dev &&
		g_file_info_get_attribute_type(
			info, G_FILE_ATTRIBUTE_UNIX_DEVICE)
			== G_FILE_ATTRIBUTE_TYPE_UINT64) {

		guint64 dev =
			g_file_info_get_attribute_uint64(
				info, G_FILE_ATTRIBUTE_UNIX_DEVICE);

		if (dev != ctx->dev)
			return FALSE;
	}

	return TRUE;
}

/* Internal recursive helper */
static gboolean delete_directory_file (GFile *root,
					const DeleteDirContext *ctx,
					GError **error) {
	g_autoptr(GFileEnumerator) enumerator = NULL;

	/* Ensure root is a real directory at time of entry */
	if (g_file_query_file_type(
			root,
			G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
			NULL) != G_FILE_TYPE_DIRECTORY) {

		g_autofree gchar *path = g_file_get_path(root);
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Path '%s' is not a directory",
					path ? path : "(unknown)");
		return FALSE;
	}

	enumerator = g_file_enumerate_children(
		root,
		DELETE_DIR_ENUM_ATTRS,
		G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
		NULL,
		error
	);

	if (!enumerator)
		return FALSE;

	while (TRUE) {
		GFileInfo *info = NULL;
		GFile     *child = NULL;

		if (!g_file_enumerator_iterate(
				enumerator, &info, &child, NULL, error))
			return FALSE;

		if (!info)
			break; /* end of enumeration */

		/* No g_autoptr here – enumerator owns info/child */

		if (!check_same_filesystem(info, ctx)) {
			g_autofree gchar *path = g_file_get_path(child);
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
						"Refusing to delete '%s' (different filesystem)",
						path ? path : "(unknown)");
			return FALSE;
		}

		GFileType type = g_file_info_get_file_type(info);

		switch (type) {
		case G_FILE_TYPE_DIRECTORY:
			if (!delete_directory_file(child, ctx, error))
				return FALSE;
			break;

		case G_FILE_TYPE_SYMBOLIC_LINK:
			if (g_file_query_file_type(
					child,
					G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
					NULL) != G_FILE_TYPE_SYMBOLIC_LINK) {

				g_autofree gchar *path = g_file_get_path(child);
				g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
							"Refusing to delete '%s' (type changed)",
							path ? path : "(unknown)");
				return FALSE;
			}

			if (!g_file_delete(child, NULL, error))
				return FALSE;
			break;

		default:
			if (g_file_query_file_type(
					child,
					G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
					NULL) == G_FILE_TYPE_DIRECTORY) {

				g_autofree gchar *path = g_file_get_path(child);
				g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
							"Refusing to delete '%s' (became directory)",
							path ? path : "(unknown)");
				return FALSE;
			}

			if (!g_file_delete(child, NULL, error))
				return FALSE;
			break;
		}
	}

	/* Final re-check before deleting root */
	if (g_file_query_file_type(
			root,
			G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
			NULL) != G_FILE_TYPE_DIRECTORY) {

		g_autofree gchar *path = g_file_get_path(root);
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Path '%s' changed type during deletion",
					path ? path : "(unknown)");
		return FALSE;
	}

	return g_file_delete(root, NULL, error);
}

/* Public API */
gboolean delete_directory (const gchar *dir_path, GError **error) {
	g_autoptr(GFile) root = NULL;
	DeleteDirContext ctx;

	if (!dir_path || !*dir_path) {
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Empty directory path");
		return FALSE;
	}

	root = g_file_new_for_path(dir_path);

	if (g_file_query_file_type(
			root,
			G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
			NULL) != G_FILE_TYPE_DIRECTORY) {

		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Path '%s' is not a directory", dir_path);
		return FALSE;
	}

	if (!init_delete_dir_context(root, &ctx, error))
		return FALSE;

	/* Try to delete recursively */
	gboolean ok = delete_directory_file(root, &ctx, error);

	if (!ok) {
		/* Best-effort quarantine: move the broken directory aside so the
		* original name can be reused safely.
		*/
		g_autoptr(GFile) parent = g_file_get_parent(root);
		if (parent) {
			g_autofree gchar *basename = g_file_get_basename(root);
			gint64 now_us = g_get_real_time();
			g_autofree gchar *suffix =
				g_strdup_printf(".error-%" G_GINT64_FORMAT, now_us);
			g_autofree gchar *newname =
				g_strconcat(basename ? basename : "dir", suffix, NULL);
			g_autoptr(GFile) quarantine =
				g_file_get_child(parent, newname);

			/* Ignore errors from the move: we don't want to mask the
			* original deletion error.
			*/
			(void) g_file_move(root,
						quarantine,
						G_FILE_COPY_NOFOLLOW_SYMLINKS,
						NULL, NULL, NULL, NULL);
		}
	}

	g_free(ctx.fs_id);
	return ok;
}

/* ------------------------------------------------------------ */
/* Safe recursive directory copy                                */
/* ------------------------------------------------------------ */
/*
* Safety properties:
* - Never follows symlinks (copies them as symlinks).
* - Never crosses filesystem boundaries (optional but recommended).
* - Re-validates type before copying to narrow TOCTOU windows.
* - Uses GFileEnumerator instead of GDir.
* - Recurses via GFile children, not paths.
* - Ensures destination directories exist.
*/

#define COPY_ENUM_ATTRS \
	G_FILE_ATTRIBUTE_STANDARD_NAME "," \
	G_FILE_ATTRIBUTE_STANDARD_TYPE "," \
	G_FILE_ATTRIBUTE_ID_FILESYSTEM "," \
	G_FILE_ATTRIBUTE_STANDARD_SYMLINK_TARGET

typedef struct {
	gchar   *fs_id;
	gboolean have_fs_id;
} SirilCopyContext;

/* Initialise context: capture filesystem::id of source root */
static gboolean
init_copy_context (GFile *src_root, SirilCopyContext *ctx, GError **error)
{
	g_autoptr(GFileInfo) fsinfo = NULL;

	memset(ctx, 0, sizeof(*ctx));

	fsinfo = g_file_query_filesystem_info(
		src_root,
		G_FILE_ATTRIBUTE_ID_FILESYSTEM,
		NULL,
		error
	);
	if (!fsinfo)
		return FALSE;

	if (g_file_info_get_attribute_type(fsinfo, G_FILE_ATTRIBUTE_ID_FILESYSTEM)
			== G_FILE_ATTRIBUTE_TYPE_STRING) {

		ctx->fs_id = g_strdup(
			g_file_info_get_attribute_string(
				fsinfo, G_FILE_ATTRIBUTE_ID_FILESYSTEM));
		ctx->have_fs_id = TRUE;
	}

	return TRUE;
}

/* Enforce filesystem boundary */
static gboolean
check_same_fs (GFileInfo *info, const SirilCopyContext *ctx)
{
	if (!ctx->have_fs_id)
		return TRUE;

	if (g_file_info_get_attribute_type(info, G_FILE_ATTRIBUTE_ID_FILESYSTEM)
			!= G_FILE_ATTRIBUTE_TYPE_STRING)
		return TRUE;

	const gchar *child_fs =
		g_file_info_get_attribute_string(info, G_FILE_ATTRIBUTE_ID_FILESYSTEM);

	return g_strcmp0(ctx->fs_id, child_fs) == 0;
}

/* Internal recursive helper */
static gboolean
copy_directory_file (GFile *src,
					GFile *dst,
					const SirilCopyContext *ctx,
					GError **error)
{
	/* Ensure src is a directory */
	if (g_file_query_file_type(src, G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS, NULL)
			!= G_FILE_TYPE_DIRECTORY) {

		g_autofree gchar *p = g_file_get_path(src);
		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Source '%s' is not a directory",
					p ? p : "(unknown)");
		return FALSE;
	}

	/* Ensure destination directory exists */
	if (!g_file_make_directory_with_parents(dst, NULL, error)) {
		if (!g_error_matches(*error, G_IO_ERROR, G_IO_ERROR_EXISTS))
			return FALSE;
		g_clear_error(error);
	}

	/* Enumerate children */
	g_autoptr(GFileEnumerator) en = g_file_enumerate_children(
		src,
		COPY_ENUM_ATTRS,
		G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS,
		NULL,
		error
	);
	if (!en)
		return FALSE;

	while (TRUE) {
		GFileInfo *info = NULL;
		GFile     *child = NULL;

		if (!g_file_enumerator_iterate(en, &info, &child, NULL, error))
			return FALSE;

		if (!info)
			break; /* end */

		/* Filesystem boundary enforcement */
		if (!check_same_fs(info, ctx)) {
			g_autofree gchar *p = g_file_get_path(child);
			g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
						"Refusing to copy '%s' (different filesystem)",
						p ? p : "(unknown)");
			return FALSE;
		}

		const gchar *name = g_file_info_get_name(info);
		g_autoptr(GFile) dst_child = g_file_get_child(dst, name);

		GFileType type = g_file_info_get_file_type(info);

		switch (type) {

		case G_FILE_TYPE_DIRECTORY:
			/* Recurse */
			if (!copy_directory_file(child, dst_child, ctx, error))
				return FALSE;
			break;

		case G_FILE_TYPE_SYMBOLIC_LINK: {
			/* Copy symlink as symlink */
			const gchar *target =
				g_file_info_get_attribute_string(
					info, G_FILE_ATTRIBUTE_STANDARD_SYMLINK_TARGET);

			if (!target) {
				g_autofree gchar *p = g_file_get_path(child);
				g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_FAILED,
							"Symlink '%s' has no target", p ? p : "(unknown)");
				return FALSE;
			}

			if (!g_file_make_symbolic_link(dst_child, target, NULL, error))
				return FALSE;

			break;
		}

		case G_FILE_TYPE_REGULAR: {
			GFileCopyFlags flags =
				G_FILE_COPY_OVERWRITE |
				G_FILE_COPY_NOFOLLOW_SYMLINKS |
				G_FILE_COPY_ALL_METADATA;

			if (!g_file_copy(child, dst_child, flags,
							NULL, NULL, NULL, error))
				return FALSE;

			break;
		}

		default:
			/* Ignore FIFOs, sockets, devices, etc. */
			break;
		}
	}

	return TRUE;
}

/* Public function */
gboolean copy_directory_recursive (const gchar *src_dir,
						const gchar *dst_dir,
						GError **error) {
	g_return_val_if_fail(src_dir && dst_dir, FALSE);

	g_autoptr(GFile) src = g_file_new_for_path(src_dir);
	g_autoptr(GFile) dst = g_file_new_for_path(dst_dir);

	/* Validate source */
	if (g_file_query_file_type(src, G_FILE_QUERY_INFO_NOFOLLOW_SYMLINKS, NULL)
			!= G_FILE_TYPE_DIRECTORY) {

		g_set_error(error, G_FILE_ERROR, G_FILE_ERROR_INVAL,
					"Source '%s' is not a directory", src_dir);
		return FALSE;
	}

	SirilCopyContext ctx;
	if (!init_copy_context(src, &ctx, error))
		return FALSE;

	gboolean ok = copy_directory_file(src, dst, &ctx, error);

	g_free(ctx.fs_id);
	return ok;
}

gchar *posix_path_separators(const gchar *path) {
	gchar *normalized = g_strdup(path);
	gchar *p = normalized;

	while (*p) {
		if (*p == '\\') {
			*p = '/';
		}
		p++;
	}
	return normalized;
}

#define ELLIPSIS "…"

gchar *
ellipsize (const gchar *str, int n_chars, EllipsizePosition position) {
	gsize len_chars;

	g_return_val_if_fail (str != NULL, NULL);
	g_return_val_if_fail (n_chars > 0, g_strdup (""));

	len_chars = g_utf8_strlen (str, -1);

	/* No ellipsizing needed */
	if ((int) len_chars <= n_chars)
		return g_strdup (str);

	/* Only room for the ellipsis itself */
	if (n_chars == 1)
		return g_strdup (ELLIPSIS);

	switch (position) {
		case ELLIPSIZE_START: {
			/* … + last (n_chars - 1) chars */
			const gchar *start =
				g_utf8_offset_to_pointer (str, len_chars - (n_chars - 1));
			return g_strconcat (ELLIPSIS, start, NULL);
		}

		case ELLIPSIZE_MIDDLE: {
			/* first k chars + … + last m chars */
			int left = (n_chars - 1) / 2;
			int right = (n_chars - 1) - left;

			const gchar *left_cut =
				g_utf8_offset_to_pointer (str, left);
			const gchar *right_start =
				g_utf8_offset_to_pointer (str, len_chars - right);

			gchar *tmp = g_strndup(str, left_cut - str);
			gchar *result = g_strconcat(tmp, ELLIPSIS, right_start, NULL);
			g_free(tmp);
			return result;
		}

		case ELLIPSIZE_END:
		default: {
			/* first (n_chars - 1) chars + … */
			const gchar *cut =
				g_utf8_offset_to_pointer (str, n_chars - 1);

			gchar *tmp = g_strndup(str, cut - str);
			gchar *result = g_strconcat(tmp, ELLIPSIS, NULL);
			g_free(tmp);
			return result;
		}
	}
}

/* Apply pixel range correction and notify the GUI.
 * Pixel operations are done in core; gfit_modified_update_gui() dispatches
 * the display-refresh idle callback through gui_iface. */
OverrangeResponse apply_limits(fits *fit, double minval, double maxval, OverrangeResponse method) {
	switch (method) {
		case RESPONSE_CLIP:;
			siril_log_message(_("Significantly out of range pixels detected: clipping outliers\n"));
			clip(fit);
			break;
		case RESPONSE_RESCALE_CLIPNEG:;
			siril_log_message(_("Negative-valued pixels detected: clipping and scaling to [0,1]\n"));
			clipneg(fit);
			if (maxval > 1.0)
				soper(fit, (1.0 / maxval), OPER_MUL, TRUE);
			break;
		case RESPONSE_RESCALE_ALL:;
			siril_log_message(_("Marginally out of range pixels detected: scaling to [0,1]\n"));
			double range = maxval - minval;
			if (minval < 0.0)
				soper(fit, minval, OPER_SUB, TRUE);
			if (range > 1.0)
				soper(fit, (1.0 / range), OPER_MUL, TRUE);
			break;
		default:
			method = RESPONSE_CANCEL;
	}
	if (fit == gfit)
		gfit_modified_update_gui();
	return method;
}
