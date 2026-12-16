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

#define ANSI_COLOR_RED     "\e[1m\x1b[31m"
#define ANSI_COLOR_RESET   "\x1b[0m\e[0m"

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#include <signal.h>
#ifdef _WIN32
#include <windows.h>
#include <dbghelp.h>
#elif HAVE_EXECINFO_H
#include <execinfo.h>
#endif

#include "core/gui_iface.h"
#include "core/signals.h"
#include "core/siril.h"
#include "io/siril_pythonmodule.h"

#define STACK_DEPTH 256

static void signal_handled(int s) {
#ifdef _OPENMP
#pragma omp single
#endif
	{
		g_printf("Error, signal %d:\n", s);
		const gchar *visit = _("Please report this bug to: " PACKAGE_BUGREPORT);
		switch (s) {
#ifndef _WIN32
		case SIGINT: // useful for devs who often use CTRL+C
			gui_iface.quit_application();
			break;
#endif
		case SIGSEGV:
		case SIGFPE:
		case SIGABRT:
		case SIGILL:
			g_printf(ANSI_COLOR_RED"%s"ANSI_COLOR_RESET"\n", visit);
		}

#ifdef _WIN32
		unsigned int i;
		void *stack[STACK_DEPTH];
		unsigned short size;
		SYMBOL_INFO *symbol;
		HANDLE process;

		process = GetCurrentProcess();

		SymInitialize(process, NULL, TRUE);

		size = CaptureStackBackTrace(0, sizeof(stack) / sizeof(void*), stack, NULL);
		symbol = (SYMBOL_INFO*) calloc(sizeof(SYMBOL_INFO) + 256 * sizeof(char), 1);
		symbol->MaxNameLen = 255;
		symbol->SizeOfStruct = sizeof(SYMBOL_INFO);

		for (i = 0; i < size; i++) {
			SymFromAddr(process, (DWORD64)(stack[i]), 0, symbol);

			g_printf("[#%i]: in %s\n", i, symbol->Name);
		}

		free(symbol);
#elif HAVE_EXECINFO_H
		void *stack[STACK_DEPTH];

		size_t size = backtrace(stack, sizeof(stack) / sizeof(void*));

		backtrace_symbols_fd(stack, size, fileno((FILE*) stdout));
#endif
	}
//	undo_flush(); // don't want to add code here. It will freeze on it and never exit.
	/* On a crash the python venv initialisation may be the thread that
	 * crashed, and waiting for it in the atexit() handler would turn the crash
	 * into a hang, so skip the wait.  For a termination request (SIGINT,
	 * SIGTERM, SIGHUP, SIGQUIT) keep a short wait: exiting with a python child
	 * mid-launch is what produces the macOS launch-constraint crash reports
	 * (#2021), and a healthy venv check finishes in about a second. */
	switch (s) {
		case SIGSEGV:
		case SIGFPE:
		case SIGABRT:
		case SIGILL:
#ifndef _WIN32
		case SIGBUS:
		case SIGTRAP:
#endif
			python_init_limit_exit_wait(0);
			break;
		default:
			python_init_limit_exit_wait(5);
			break;
	}
	exit(EXIT_FAILURE);
}

void signals_init() {
#ifndef _WIN32
	signal(SIGHUP, signal_handled);
	signal(SIGQUIT, signal_handled);
	signal(SIGBUS, signal_handled);
	signal(SIGINT, signal_handled);
	signal(SIGTRAP, signal_handled);
#endif
	signal(SIGABRT, signal_handled);
	signal(SIGFPE, signal_handled);
	signal(SIGSEGV, signal_handled);
	signal(SIGTERM, signal_handled);
	signal(SIGILL, signal_handled);
}
