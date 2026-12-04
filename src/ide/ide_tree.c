#define _GNU_SOURCE
#include <ide/ide.h>
#include <data/types.h>
#include <dirent.h>
#include <sys/stat.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

enum
{
    COL_MARKUP,
    COL_PATH,
    COL_IS_DIR,
    NUM_COLS
};

static void populateDirRecursive(GtkTreeStore *store, GtkTreeIter *parent, const char *dir_path)
{
    DIR *d = opendir(dir_path);
    if (!d) return;

    struct dirent *entry;
    while ((entry = readdir(d)) != NULL)
    {
        // Skip hidden files/directories and . / ..
        if (entry->d_name[0] == '.') continue;
        if (strcmp(entry->d_name, "build") == 0) continue; // Skip build directory clutter

        char full_path[1024];
        snprintf(full_path, sizeof(full_path), "%s/%s", dir_path, entry->d_name);

        struct stat st;
        if (stat(full_path, &st) != 0) continue;

        GtkTreeIter iter;
        char markup[512];

        if (S_ISDIR(st.st_mode))
        {
            snprintf(markup, sizeof(markup),
                "<span foreground=\"#F59E0B\" font_weight=\"bold\">📁</span>  <span foreground=\"#E2E8F0\" font_weight=\"600\">%s</span>",
                entry->d_name);

            gtk_tree_store_append(store, &iter, parent);
            gtk_tree_store_set(store, &iter,
                COL_MARKUP, markup,
                COL_PATH, full_path,
                COL_IS_DIR, TRUE,
                -1);

            populateDirRecursive(store, &iter, full_path);
        }
        else if (S_ISREG(st.st_mode))
        {
            if (strstr(entry->d_name, ".mtyc"))
            {
                snprintf(markup, sizeof(markup),
                    "<span foreground=\"#38BDF8\" font_weight=\"bold\">✦</span>  <span foreground=\"#38BDF8\" font_weight=\"500\">%s</span>",
                    entry->d_name);
            }
            else if (strstr(entry->d_name, ".mty"))
            {
                snprintf(markup, sizeof(markup),
                    "<span foreground=\"#A855F7\" font_weight=\"bold\">⚙</span>  <span foreground=\"#C084FC\">%s</span>",
                    entry->d_name);
            }
            else if (strstr(entry->d_name, ".c") || strstr(entry->d_name, ".h"))
            {
                snprintf(markup, sizeof(markup),
                    "<span foreground=\"#64748B\">📄</span>  <span foreground=\"#94A3B8\">%s</span>",
                    entry->d_name);
            }
            else
            {
                snprintf(markup, sizeof(markup),
                    "<span foreground=\"#475569\">·</span>  <span foreground=\"#64748B\">%s</span>",
                    entry->d_name);
            }

            gtk_tree_store_append(store, &iter, parent);
            gtk_tree_store_set(store, &iter,
                COL_MARKUP, markup,
                COL_PATH, full_path,
                COL_IS_DIR, FALSE,
                -1);
        }
    }

    closedir(d);
}

static void onTreeRowActivated(GtkTreeView *tree_view, GtkTreePath *path, GtkTreeViewColumn *col, gpointer user_data)
{
    (void)col;
    IDEApp *app = (IDEApp *) user_data;
    GtkTreeModel *model = gtk_tree_view_get_model(tree_view);
    GtkTreeIter iter;

    if (gtk_tree_model_get_iter(model, &iter, path))
    {
        gboolean is_dir;
        char *file_path = NULL;
        gtk_tree_model_get(model, &iter, COL_IS_DIR, &is_dir, COL_PATH, &file_path, -1);

        if (!is_dir && file_path)
        {
            openFileInTab(app, file_path);
        }
        else if (is_dir)
        {
            if (gtk_tree_view_row_expanded(tree_view, path))
            {
                gtk_tree_view_collapse_row(tree_view, path);
            }
            else
            {
                gtk_tree_view_expand_row(tree_view, path, FALSE);
            }
        }

        if (file_path) g_free(file_path);
    }
}

void populateFolderTree(IDEApp *app, const char *folder_path)
{
    if (!app || !app->tree_store || !folder_path) return;

    gtk_tree_store_clear(app->tree_store);

    const char *basename = strrchr(folder_path, '/');
    basename = basename ? basename + 1 : folder_path;

    char root_markup[512];
    snprintf(root_markup, sizeof(root_markup),
        "<span foreground=\"#06B6D4\" font_weight=\"bold\">📂</span>  <span foreground=\"#38BDF8\" font_weight=\"bold\">%s</span>",
        basename);

    GtkTreeIter root;
    gtk_tree_store_append(app->tree_store, &root, NULL);
    gtk_tree_store_set(app->tree_store, &root,
        COL_MARKUP, root_markup,
        COL_PATH, folder_path,
        COL_IS_DIR, TRUE,
        -1);

    populateDirRecursive(app->tree_store, &root, folder_path);

    GtkTreePath *root_path = gtk_tree_model_get_path(GTK_TREE_MODEL(app->tree_store), &root);
    gtk_tree_view_expand_row(GTK_TREE_VIEW(app->folder_tree), root_path, TRUE);
    gtk_tree_path_free(root_path);

    g_signal_handlers_disconnect_by_func(app->folder_tree, G_CALLBACK(onTreeRowActivated), app);
    g_signal_connect(app->folder_tree, "row-activated", G_CALLBACK(onTreeRowActivated), app);
}
