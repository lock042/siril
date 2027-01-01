#ifndef _GITSCRIPTS_H_
#define _GITSCRIPTS_H_

#include <config.h>

#include <glib.h>

#ifdef HAVE_LIBGIT2
typedef struct git_repository git_repository;

/* A remote git repository and its local clone */
typedef struct {
	const gchar *name;	// for messages
	const gchar *url;
	const gchar *path;	// local directory
} git_repo_spec;

int git_repo_sync(const git_repo_spec *spec, gboolean sync, gboolean *available);
int auto_update_gitspcc(gboolean sync);
int siril_repository_open(git_repository **out, const gchar *path);
gboolean fill_spcc_widgets_in_thread(gpointer user_data);
gchar *get_script_content_string_from_file_revision(const char *filepath,
													int file_revisions_to_backtrack,
													size_t *content_size,
													gchar **commit_message,
													size_t *message_size);
#else
void hide_git_widgets();
#endif

#endif

