#define _GNU_SOURCE
#include <ide/ide.h>
#include <data/types.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

static void getSessionFilePath(char *out, size_t maxlen)
{
    const char *home = getenv("HOME");
    if (!home) home = ".";
    char dir[1024];
    snprintf(dir, sizeof(dir), "%s/.config/mathy", home);
    mkdir(dir, 0755);
    snprintf(out, maxlen, "%s/ide_session.txt", dir);
}

void saveSession(IDEApp *app)
{
    if (!app) return;
    char path[1024];
    getSessionFilePath(path, sizeof(path));

    FILE *f = fopen(path, "w");
    if (!f) return;

    // Line 1: Opened Folder
    fprintf(f, "FOLDER:%s\n", app->open_folder);

    // Line 2: Active Tab Index
    int active_idx = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    fprintf(f, "ACTIVE:%d\n", active_idx);

    // Lines: Opened Files
    for (int i = 0; i < app->tab_count; i++)
    {
        if (app->tabs[i].filepath)
        {
            fprintf(f, "FILE:%s\n", app->tabs[i].filepath);
        }
    }

    fclose(f);
}

void loadSession(IDEApp *app)
{
    if (!app) return;
    char path[1024];
    getSessionFilePath(path, sizeof(path));

    FILE *f = fopen(path, "r");
    if (!f) return;

    char line[1024];
    int active_idx = 0;
    while (fgets(line, sizeof(line), f))
    {
        // Strip newline
        char *nl = strchr(line, '\r');
        if (nl) *nl = '\0';
        nl = strchr(line, '\n');
        if (nl) *nl = '\0';

        if (strncmp(line, "FOLDER:", 7) == 0)
        {
            const char *folder = line + 7;
            if (strlen(folder) > 0)
            {
                strncpy(app->open_folder, folder, sizeof(app->open_folder) - 1);
                populateFolderTree(app, folder);
            }
        }
        else if (strncmp(line, "ACTIVE:", 7) == 0)
        {
            active_idx = atoi(line + 7);
        }
        else if (strncmp(line, "FILE:", 5) == 0)
        {
            const char *filepath = line + 5;
            if (strlen(filepath) > 0)
            {
                openFileInTab(app, filepath);
            }
        }
    }

    fclose(f);

    if (active_idx >= 0 && active_idx < app->tab_count)
    {
        gtk_notebook_set_current_page(GTK_NOTEBOOK(app->notebook), active_idx);
    }
}
