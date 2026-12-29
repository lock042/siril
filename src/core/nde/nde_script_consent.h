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

#ifndef SIRIL_CORE_NDE_SCRIPT_CONSENT_H
#define SIRIL_CORE_NDE_SCRIPT_CONSENT_H

#include <glib.h>

/*
 * The user's agreement to run scripts that a history names.
 *
 * A Tier-C record holds a script path, a checksum and arguments, and all three
 * are read from the image file: whoever wrote the file chose them.  A checksum
 * that matches says that the script on disk is the one the FILE means, nothing
 * about whether the user wants it to run.
 *
 * So a replay runs a script only when the user agreed to it.  The agreement is
 * for one path with one content, hashed here and not taken from the file, and
 * covers every step of the document that uses it, whatever its arguments: the
 * question lists them all.  It belongs to the loaded image (com.uniq), lasts
 * until nde_history_attach() replaces the history, and is stored nowhere else.
 *
 * The question is asked before a replay starts (nde_script_consent_ask), on the
 * thread that requests it: no lock is held, no slot is reserved, and a refusal
 * finds nothing to put back.  The replay itself never asks.  A script without
 * an agreement is a barrier for it, and is not run; nde_tier_c_refusal() is the
 * one gate every run goes through.
 */

/** Remember the agreement for the loaded image.  @sha256: of the content. */
void nde_script_consent_grant(const gchar *script, const gchar *sha256);

gboolean nde_script_consent_given(const gchar *script, const gchar *sha256);

/**
 * The user has started @script: that is an agreement too, unless the history
 * already has steps that use it.  Those may have come with the file, and their
 * arguments are not the ones the user has just run it with, so they are shown
 * once before they are used.
 */
void nde_script_consent_launched(const gchar *script, const gchar *sha256);

/** Forget everything: the image or its history is replaced. */
void nde_script_consent_purge(void);

/**
 * Ask about every script that a replay caused by editing @record_id may run and
 * the user has not agreed to yet, once each.  Returns FALSE when the replay
 * must not start.
 *
 * @other_id      a second position the edit touches (reorder), or 0
 * @runs_itself   @record_id is itself run again (FALSE for a delete)
 */
gboolean nde_script_consent_ask(gint64 record_id, gint64 other_id,
                                gboolean runs_itself);

/** The same for a replay of @item_id's whole history. */
gboolean nde_script_consent_ask_item(gint item_id);

#endif /* SIRIL_CORE_NDE_SCRIPT_CONSENT_H */
