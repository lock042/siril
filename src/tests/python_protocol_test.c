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

/* Each request of a Python script gets one answer, complete: with another one, or
 * without the data that is announced, the script and siril are out of step. */

#include <criterion/criterion.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/socket.h>
#include <unistd.h>

#include "core/siril.h"
#include "algos/siril_random.h"
#include "io/image_format_fits.h"
#include "io/siril_pythoncommands.h"
#include "io/siril_pythonmodule.h"

cominfo com;	// the core data struct
fits *gfit;	// currently loaded image

static fits image;
static single uniq;
static Connection conn;
static int script_fd;

static void setup(void) {
	com.max_thread = 1;
	com.headless = TRUE;
	siril_initialize_rng();
	gfit = &image;
	fits *fit = gfit;
	cr_assert_eq(new_fit_image(&fit, 8, 6, 1, DATA_USHORT), 0);
	g_rw_lock_init(&gfit->rwlock);
	uniq.fit = gfit;
	uniq.nb_layers = 1;
	uniq.filename = "test";
	com.uniq = &uniq;
	int fd[2];
	cr_assert_eq(socketpair(AF_UNIX, SOCK_STREAM, 0, fd), 0);
	conn.client_fd = fd[0];
	script_fd = fd[1];
	fcntl(script_fd, F_SETFL, O_NONBLOCK);
	g_mutex_init(&conn.g_shm_mutex);
	conn.g_shm_initialized = TRUE;
}

/* Send a request and return the status of the answer, checking it's alone */
static int request(uint8_t command, const void *payload, uint32_t length, void *data, size_t size) {
	char buffer[4096];
	CommandHeader header = { .command = command, .length = GUINT32_TO_BE(length) };
	memcpy(buffer, &header, sizeof(header));
	memcpy(buffer + sizeof(header), payload, length);
	process_connection(&conn, buffer, sizeof(header) + length);

	char answer[4096];
	ssize_t n = read(script_fd, answer, sizeof(answer));
	cr_assert_geq(n, (ssize_t)sizeof(ResponseHeader), "no answer");
	ResponseHeader *response = (ResponseHeader *)answer;
	cr_assert_eq((size_t)n, sizeof(ResponseHeader) + GUINT32_FROM_BE(response->length),
			"%zd bytes instead of a complete answer", n);
	if (response->status == STATUS_ERROR)
		cr_log_info("%.*s", (int)GUINT32_FROM_BE(response->length), answer + sizeof(ResponseHeader));
	if (data) {
		cr_assert_eq(GUINT32_FROM_BE(response->length), size);
		memcpy(data, answer + sizeof(ResponseHeader), size);
	}
	return response->status;
}

static int request_region(int x, int y, int w, int h, void *data, size_t size) {
	char payload[18] = { 0 };
	uint32_t region[4] = { GUINT32_TO_BE(x), GUINT32_TO_BE(y), GUINT32_TO_BE(w), GUINT32_TO_BE(h) };
	memcpy(payload + 2, region, sizeof(region));
	return request(CMD_GET_PIXELDATA_REGION, payload, sizeof(payload), data, size);
}

TestSuite(python_protocol, .init = setup);

Test(python_protocol, a_failed_request_has_one_answer) {
	cr_assert_eq(request_region(5, 0, 8, 6, NULL, 0), STATUS_ERROR);
	cr_assert_eq(request_region(0, 0, 0, 0, NULL, 0), STATUS_ERROR);
}

Test(python_protocol, a_wrong_payload_is_answered) {
	cr_assert_eq(request(CMD_GET_PIXELDATA, "a", 1, NULL, 0), STATUS_ERROR);
	cr_assert_eq(request(CMD_GET_PIXELDATA_REGION, "a", 1, NULL, 0), STATUS_ERROR);
}

Test(python_protocol, a_valid_request_gets_the_pixels) {
	shared_memory_info_t info = { 0 };
	cr_assert_eq(request_region(1, 2, 4, 3, &info, sizeof(info)), STATUS_OK);
	cr_assert_eq(info.width, 4);
	cr_assert_eq(info.height, 3);
	cleanup_shm_allocation(&conn, info.shm_name);
}

/* A shared memory made by the script */
static void share(char *name, const void *data, size_t size) {
	snprintf(name, 256, "/siril_test_%d_%zu", (int)getpid(), size);
	int fd = shm_open(name, O_CREAT | O_RDWR, 0600);
	cr_assert_geq(fd, 0);
	cr_assert_eq(ftruncate(fd, size), 0);
	void *ptr = mmap(NULL, size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
	cr_assert_neq(ptr, MAP_FAILED);
	memcpy(ptr, data, size);
	munmap(ptr, size);
	close(fd);
}

static int request_save(const char *filename) {
	WORD pixels[20] = { 1, 2, 3 };
	const char header[] = "SIMPLE  =                    T\n"
		"BITPIX  =                   16\n"
		"NAXIS   =                    2\n"
		"NAXIS1  =                    5\n"
		"NAXIS2  =                    4\n";
	save_image_info_t info = { 0 };
	info.width = GUINT32_TO_BE(5);
	info.height = GUINT32_TO_BE(4);
	info.channels = GUINT32_TO_BE(1);
	info.image_size = GUINT64_TO_BE(sizeof(pixels));
	info.header_size = GUINT64_TO_BE(sizeof(header));
	share(info.image_shm_name, pixels, sizeof(pixels));
	share(info.header_shm_name, header, sizeof(header));
	g_strlcpy(info.filename, filename, sizeof(info.filename));
	int status = request(CMD_SAVE_IMAGE_FILE, &info, sizeof(info), NULL, 0);
	shm_unlink(info.image_shm_name);
	shm_unlink(info.header_shm_name);
	return status;
}

Test(python_protocol, a_failed_save_is_reported) {
	gchar *filename = g_strdup_printf("%s/siril_test_%d.fit", g_get_tmp_dir(), (int)getpid());
	cr_assert_eq(request_save(filename), STATUS_OK);
	cr_assert_eq(unlink(filename), 0);
	cr_assert_eq(request_save("/nonexistent/folder/file.fit"), STATUS_ERROR);
	g_free(filename);
}
