#define _GNU_SOURCE
#include <ide/ide.h>
#include <data/types.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

static const char *s_futuristic_css =
"window, dialog {"
"   background-color: #090b10;"
"   color: #e2e8f0;"
"   font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif;"
"}"
"#toolbar-box {"
"   background: linear-gradient(180deg, #131726 0%, #0e111d 100%);"
"   border-bottom: 1px solid #1c233a;"
"   padding: 8px 14px;"
"}"
"button {"
"   background: rgba(255, 255, 255, 0.04);"
"   color: #cbd5e1;"
"   border: 1px solid #232a42;"
"   border-radius: 8px;"
"   padding: 7px 14px;"
"   font-size: 12.5px;"
"   font-weight: 500;"
"   transition: all 180ms ease;"
"}"
"button:hover {"
"   background: rgba(56, 189, 248, 0.12);"
"   border-color: #38bdf8;"
"   color: #ffffff;"
"}"
"#btn-run {"
"   background: linear-gradient(135deg, #00d2ff 0%, #3a7bd5 100%);"
"   color: #ffffff;"
"   font-weight: 700;"
"   font-size: 13px;"
"   border: none;"
"   border-radius: 20px;"
"   padding: 7px 22px;"
"   box-shadow: 0 0 15px rgba(0, 210, 255, 0.45);"
"}"
"#btn-run:hover {"
"   background: linear-gradient(135deg, #00f5ff 0%, #0088ff 100%);"
"   box-shadow: 0 0 25px rgba(0, 245, 255, 0.75);"
"}"
"#sidebar-header {"
"   background-color: #0b0d16;"
"   border-bottom: 1px solid #1c233a;"
"   padding: 10px 14px;"
"}"
"treeview {"
"   background-color: #0a0c14;"
"   color: #cbd5e1;"
"   font-size: 13px;"
"   border: none;"
"}"
"treeview:selected {"
"   background-color: #1a2238;"
"   color: #38bdf8;"
"   border-radius: 6px;"
"}"
"notebook > header {"
"   background-color: #0b0d16;"
"   border-bottom: 1px solid #1c233a;"
"   padding: 4px 6px 0 6px;"
"}"
"notebook > header tab {"
"   background-color: #0e111d;"
"   color: #64748b;"
"   border: 1px solid #1c233a;"
"   border-bottom: none;"
"   border-radius: 8px 8px 0 0;"
"   padding: 7px 16px;"
"   margin-right: 4px;"
"   font-size: 12.5px;"
"}"
"notebook > header tab:checked {"
"   background-color: #171d30;"
"   color: #38bdf8;"
"   border-color: #283354;"
"   border-top: 2px solid #38bdf8;"
"   font-weight: 600;"
"}"
"notebook > header tab:hover:not(:checked) {"
"   background-color: #121626;"
"   color: #e2e8f0;"
"}"
"textview text {"
"   background-color: #0f121e;"
"   color: #f8fafc;"
"   font-family: 'JetBrains Mono', 'Fira Code', 'Cascadia Code', 'Ubuntu Mono', 'Consolas', monospace;"
"   font-size: 14px;"
"   line-height: 1.6;"
"   padding: 12px;"
"}"
"#terminal-box {"
"   background-color: #07080e;"
"   border-top: 1px solid #1c233a;"
"}"
"#terminal-header {"
"   background-color: #0b0d16;"
"   border-bottom: 1px solid #1c233a;"
"   padding: 7px 14px;"
"}"
"#terminal-view text {"
"   background-color: #06070d;"
"   color: #38bdf8;"
"   font-family: 'JetBrains Mono', 'Fira Code', 'Ubuntu Mono', monospace;"
"   font-size: 12.5px;"
"   line-height: 1.5;"
"   padding: 10px 14px;"
"}"
"#welcome-card {"
"   background: #101424;"
"   border: 1px solid #1e2642;"
"   border-radius: 16px;"
"   padding: 32px 40px;"
"   box-shadow: 0 8px 32px rgba(0, 0, 0, 0.4);"
"}"
"#welcome-cheatsheet {"
"   background: #090b12;"
"   border: 1px solid #192036;"
"   border-radius: 10px;"
"   padding: 16px 20px;"
"}"
"paned separator {"
"   background-color: #181f33;"
"   min-width: 2px;"
"   min-height: 2px;"
"}"
"paned separator:hover {"
"   background-color: #38bdf8;"
"}"
"scrollbar slider {"
"   background-color: #232b44;"
"   border-radius: 4px;"
"   min-width: 6px;"
"   min-height: 6px;"
"}"
"scrollbar slider:hover {"
"   background-color: #38bdf8;"
"}";

static void applyCustomTheme()
{
    GtkCssProvider *provider = gtk_css_provider_new();
    gtk_css_provider_load_from_data(provider, s_futuristic_css, -1, NULL);
    gtk_style_context_add_provider_for_screen(
        gdk_screen_get_default(),
        GTK_STYLE_PROVIDER(provider),
        GTK_STYLE_PROVIDER_PRIORITY_APPLICATION
    );
    g_object_unref(provider);
}

void updateWelcomeVisibility(IDEApp *app)
{
    if (app->tab_count == 0)
    {
        gtk_widget_show(app->welcome_box);
        gtk_widget_hide(app->notebook);
    }
    else
    {
        gtk_widget_hide(app->welcome_box);
        gtk_widget_show(app->notebook);
    }
}

static void onBufferChanged(GtkTextBuffer *buffer, gpointer user_data)
{
    IDEApp *app = (IDEApp *) user_data;
    int page = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    if (page >= 0 && page < app->tab_count)
    {
        app->tabs[page].is_modified = true;
        rehighlightBuffer(buffer, app->tabs[page].filepath, app);
    }
}

static gboolean onEditorKeyPress(GtkWidget *widget, GdkEventKey *event, gpointer user_data)
{
    (void)widget;
    IDEApp *app = (IDEApp *) user_data;
    int page = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    if (page < 0 || page >= app->tab_count) return FALSE;

    GtkTextBuffer *buffer = app->tabs[page].buffer;

    // Trigger math symbol replacement on Space or Enter
    if (event->keyval == GDK_KEY_space || event->keyval == GDK_KEY_Return)
    {
        if (replaceMathSymbolAtCursor(buffer))
        {
            rehighlightBuffer(buffer, app->tabs[page].filepath, app);
        }
    }
    // Tab key: auto-completion
    else if (event->keyval == GDK_KEY_Tab)
    {
        GtkTextMark *insert_mark = gtk_text_buffer_get_insert(buffer);
        GtkTextIter cursor;
        gtk_text_buffer_get_iter_at_mark(buffer, &cursor, insert_mark);

        GtkTextIter start = cursor;
        while (gtk_text_iter_backward_char(&start))
        {
            gunichar ch = gtk_text_iter_get_char(&start);
            if (!g_unichar_isalnum(ch) && ch != '_' && ch != '\\' && ch != '%')
            {
                gtk_text_iter_forward_char(&start);
                break;
            }
        }

        char *prefix = gtk_text_buffer_get_text(buffer, &start, &cursor, FALSE);
        if (prefix && strlen(prefix) > 0)
        {
            if (prefix[0] == '\\')
            {
                int count = 0;
                const MathSymbol *syms = getMathSymbols(&count);
                for (int i = 0; i < count; i++)
                {
                    if (strncmp(syms[i].command, prefix, strlen(prefix)) == 0)
                    {
                        gtk_text_buffer_delete(buffer, &start, &cursor);
                        gtk_text_buffer_insert(buffer, &start, syms[i].symbol, -1);
                        free(prefix);
                        return TRUE;
                    }
                }
            }
            else if (prefix[0] == '%')
            {
                const char *directives[] = {"%%include ", "%%func ", "%%ret "};
                for (int i = 0; i < 3; i++)
                {
                    if (strncmp(directives[i], prefix, strlen(prefix)) == 0)
                    {
                        gtk_text_buffer_delete(buffer, &start, &cursor);
                        gtk_text_buffer_insert(buffer, &start, directives[i], -1);
                        free(prefix);
                        return TRUE;
                    }
                }
            }
            else
            {
                const char *funcs[] = {"diff(", "integrate(", "sin(", "cos(", "sqrt("};
                for (int i = 0; i < 5; i++)
                {
                    if (strncmp(funcs[i], prefix, strlen(prefix)) == 0)
                    {
                        gtk_text_buffer_delete(buffer, &start, &cursor);
                        gtk_text_buffer_insert(buffer, &start, funcs[i], -1);
                        free(prefix);
                        return TRUE;
                    }
                }
            }
            free(prefix);
        }
    }

    return FALSE;
}

static void onTabCloseClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    int page = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    if (page >= 0)
    {
        closeTabByIndex(app, page);
    }
}

int openFileInTab(IDEApp *app, const char *filepath)
{
    if (!app || !filepath) return -1;

    for (int i = 0; i < app->tab_count; i++)
    {
        if (app->tabs[i].filepath && strcmp(app->tabs[i].filepath, filepath) == 0)
        {
            gtk_notebook_set_current_page(GTK_NOTEBOOK(app->notebook), i);
            updateWelcomeVisibility(app);
            return i;
        }
    }

    if (app->tab_count >= MAX_TABS)
    {
        fprintf(stderr, "Max tabs reached.\n");
        return -1;
    }

    FILE *f = fopen(filepath, "r");
    char *content = NULL;
    long sz = 0;
    if (f)
    {
        fseek(f, 0, SEEK_END);
        sz = ftell(f);
        rewind(f);
        if (sz > 0)
        {
            content = (char *) malloc(sz + 1);
            size_t rb = fread(content, 1, sz, f);
            content[rb] = '\0';
        }
        fclose(f);
    }
    if (!content)
    {
        content = strdup("");
    }

    int idx = app->tab_count;
    EditorTab *tab = &app->tabs[idx];
    tab->filepath = strdup(filepath);

    const char *slash = strrchr(filepath, '/');
    tab->filename = strdup(slash ? slash + 1 : filepath);
    tab->is_modified = false;

    tab->scroll = gtk_scrolled_window_new(NULL, NULL);
    tab->text_view = gtk_text_view_new();
    gtk_text_view_set_monospace(GTK_TEXT_VIEW(tab->text_view), TRUE);
    gtk_text_view_set_left_margin(GTK_TEXT_VIEW(tab->text_view), 16);
    gtk_text_view_set_right_margin(GTK_TEXT_VIEW(tab->text_view), 16);
    gtk_text_view_set_top_margin(GTK_TEXT_VIEW(tab->text_view), 12);
    gtk_text_view_set_bottom_margin(GTK_TEXT_VIEW(tab->text_view), 12);

    tab->buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(tab->text_view));
    gtk_text_buffer_set_text(tab->buffer, content, -1);
    free(content);

    setupHighlightTags(tab->buffer, app);
    rehighlightBuffer(tab->buffer, filepath, app);

    g_signal_connect(tab->buffer, "changed", G_CALLBACK(onBufferChanged), app);
    g_signal_connect(tab->text_view, "key-press-event", G_CALLBACK(onEditorKeyPress), app);

    gtk_container_add(GTK_CONTAINER(tab->scroll), tab->text_view);

    // Styled tab header
    tab->tab_label_box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    char tab_markup[256];
    snprintf(tab_markup, sizeof(tab_markup), "<span foreground=\"#38BDF8\">✦</span> %s", tab->filename);
    tab->tab_label = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(tab->tab_label), tab_markup);
    gtk_box_pack_start(GTK_BOX(tab->tab_label_box), tab->tab_label, TRUE, TRUE, 0);

    GtkWidget *close_btn = gtk_button_new_with_label("✕");
    gtk_button_set_relief(GTK_BUTTON(close_btn), GTK_RELIEF_NONE);
    g_signal_connect(close_btn, "clicked", G_CALLBACK(onTabCloseClicked), app);
    gtk_box_pack_start(GTK_BOX(tab->tab_label_box), close_btn, FALSE, FALSE, 0);
    gtk_widget_show_all(tab->tab_label_box);

    gtk_notebook_append_page(GTK_NOTEBOOK(app->notebook), tab->scroll, tab->tab_label_box);
    gtk_widget_show_all(tab->scroll);

    app->tab_count++;
    gtk_notebook_set_current_page(GTK_NOTEBOOK(app->notebook), idx);

    updateWelcomeVisibility(app);
    saveSession(app);
    return idx;
}

void createNewUntitledTab(IDEApp *app)
{
    static int untitled_counter = 1;
    char path[128];
    snprintf(path, sizeof(path), "untitled_%d.mtyc", untitled_counter++);

    FILE *f = fopen(path, "w");
    if (f)
    {
        // Completely empty file (blank text input)
        fclose(f);
    }
    openFileInTab(app, path);
}

void closeTabByIndex(IDEApp *app, int index)
{
    if (!app || index < 0 || index >= app->tab_count) return;

    gtk_notebook_remove_page(GTK_NOTEBOOK(app->notebook), index);

    if (app->tabs[index].filepath) free(app->tabs[index].filepath);
    if (app->tabs[index].filename) free(app->tabs[index].filename);

    for (int i = index; i < app->tab_count - 1; i++)
    {
        app->tabs[i] = app->tabs[i + 1];
    }
    app->tab_count--;

    if (app->tab_count == 0)
    {
        createNewUntitledTab(app);
    }
    else
    {
        updateWelcomeVisibility(app);
        saveSession(app);
    }
}

void saveCurrentTab(IDEApp *app)
{
    int page = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    if (page < 0 || page >= app->tab_count) return;

    EditorTab *tab = &app->tabs[page];
    if (!tab->filepath) return;

    GtkTextIter start, end;
    gtk_text_buffer_get_start_iter(tab->buffer, &start);
    gtk_text_buffer_get_end_iter(tab->buffer, &end);
    char *text = gtk_text_buffer_get_text(tab->buffer, &start, &end, FALSE);

    FILE *f = fopen(tab->filepath, "w");
    if (f)
    {
        fputs(text, f);
        fclose(f);
        tab->is_modified = false;
        char msg[256];
        snprintf(msg, sizeof(msg), "[Mathy IDE] Saved '%s'\n", tab->filename);
        appendTerminalOutput(app, msg, "#38bdf8");
    }
    free(text);
}

void appendTerminalOutput(IDEApp *app, const char *text, const char *color)
{
    (void)color;
    GtkTextIter end;
    gtk_text_buffer_get_end_iter(app->terminal_buffer, &end);
    gtk_text_buffer_insert(app->terminal_buffer, &end, text, -1);

    GtkTextMark *mark = gtk_text_buffer_get_insert(app->terminal_buffer);
    gtk_text_view_scroll_to_mark(GTK_TEXT_VIEW(app->terminal_view), mark, 0.0, FALSE, 0, 0);
}

void runCurrentCode(IDEApp *app)
{
    int page = gtk_notebook_get_current_page(GTK_NOTEBOOK(app->notebook));
    if (page < 0 || page >= app->tab_count)
    {
        appendTerminalOutput(app, "Error: No active formula tab to run.\n", "#f87171");
        return;
    }

    saveCurrentTab(app);
    EditorTab *tab = &app->tabs[page];

    char cmd[1024];
    snprintf(cmd, sizeof(cmd), "./build/mathyc \"%s\" /tmp/mathy_ide_run.mty && ./build/mathy /tmp/mathy_ide_run.mty", tab->filepath);

    appendTerminalOutput(app, "────────────────────────────────────────────────────────────\n", "#232a42");
    char run_header[512];
    snprintf(run_header, sizeof(run_header), "▶ COMPILING & EXECUTING: %s\n", tab->filepath);
    appendTerminalOutput(app, run_header, "#06b6d4");
    appendTerminalOutput(app, "────────────────────────────────────────────────────────────\n", "#232a42");

    FILE *pipe = popen(cmd, "r");
    if (!pipe)
    {
        appendTerminalOutput(app, "Failed to launch mathyc / mathy runner.\n", "#f87171");
        return;
    }

    char buffer[512];
    while (fgets(buffer, sizeof(buffer), pipe))
    {
        appendTerminalOutput(app, buffer, "#e2e8f0");
    }
    int code = pclose(pipe);

    if (code == 0)
    {
        appendTerminalOutput(app, "✔ Execution finished successfully.\n\n", "#50fa7b");
    }
    else
    {
        char err[64];
        snprintf(err, sizeof(err), "✘ Process exited with code %d.\n\n", code);
        appendTerminalOutput(app, err, "#f87171");
    }
}

static void onOpenFolderClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    GtkWidget *dialog = gtk_file_chooser_dialog_new(
        "Open Project Folder",
        GTK_WINDOW(app->window),
        GTK_FILE_CHOOSER_ACTION_SELECT_FOLDER,
        "_Cancel", GTK_RESPONSE_CANCEL,
        "_Open", GTK_RESPONSE_ACCEPT,
        NULL
    );

    if (gtk_dialog_run(GTK_DIALOG(dialog)) == GTK_RESPONSE_ACCEPT)
    {
        char *folder = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dialog));
        if (folder)
        {
            strncpy(app->open_folder, folder, sizeof(app->open_folder) - 1);
            populateFolderTree(app, folder);
            saveSession(app);
            g_free(folder);
        }
    }
    gtk_widget_destroy(dialog);
}

static void onOpenFileClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    GtkWidget *dialog = gtk_file_chooser_dialog_new(
        "Open Mathy File",
        GTK_WINDOW(app->window),
        GTK_FILE_CHOOSER_ACTION_OPEN,
        "_Cancel", GTK_RESPONSE_CANCEL,
        "_Open", GTK_RESPONSE_ACCEPT,
        NULL
    );

    GtkFileFilter *filter = gtk_file_filter_new();
    gtk_file_filter_set_name(filter, "Mathy Files (*.mtyc, *.mty)");
    gtk_file_filter_add_pattern(filter, "*.mtyc");
    gtk_file_filter_add_pattern(filter, "*.mty");
    gtk_file_chooser_add_filter(GTK_FILE_CHOOSER(dialog), filter);

    GtkFileFilter *all = gtk_file_filter_new();
    gtk_file_filter_set_name(all, "All Files");
    gtk_file_filter_add_pattern(all, "*");
    gtk_file_chooser_add_filter(GTK_FILE_CHOOSER(dialog), all);

    if (gtk_dialog_run(GTK_DIALOG(dialog)) == GTK_RESPONSE_ACCEPT)
    {
        char *file = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dialog));
        if (file)
        {
            openFileInTab(app, file);
            g_free(file);
        }
    }
    gtk_widget_destroy(dialog);
}

static void onNewFileClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    createNewUntitledTab(app);
}

static void onSaveClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    saveCurrentTab(app);
}

static void onRunClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    runCurrentCode(app);
}

static void onClearTerminalClicked(GtkWidget *btn, gpointer user_data)
{
    (void)btn;
    IDEApp *app = (IDEApp *) user_data;
    gtk_text_buffer_set_text(app->terminal_buffer, "", 0);
}

static void onWelcomeExampleClicked(GtkWidget *btn, gpointer user_data)
{
    IDEApp *app = (IDEApp *) user_data;
    const char *example = g_object_get_data(G_OBJECT(btn), "example_path");
    if (example)
    {
        openFileInTab(app, example);
    }
}

static GtkWidget *buildWelcomeDashboard(IDEApp *app)
{
    GtkWidget *align = gtk_alignment_new(0.5, 0.5, 0, 0);
    GtkWidget *card = gtk_box_new(GTK_ORIENTATION_VERTICAL, 16);
    gtk_widget_set_name(card, "welcome-card");
    gtk_container_add(GTK_CONTAINER(align), card);

    // Glowing Header
    GtkWidget *lbl_logo = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(lbl_logo),
        "<span font_desc=\"18\" foreground=\"#38BDF8\" font_weight=\"bold\">✦  M A T H Y   I D E  ✦</span>");
    gtk_box_pack_start(GTK_BOX(card), lbl_logo, FALSE, FALSE, 0);

    GtkWidget *lbl_sub = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(lbl_sub),
        "<span font_desc=\"10.5\" foreground=\"#94A3B8\" letter_spacing=\"1000\">MATHEMATICAL EXECUTION ENGINE &amp; COMPUTER ALGEBRA SYSTEM</span>");
    gtk_box_pack_start(GTK_BOX(card), lbl_sub, FALSE, FALSE, 0);

    // Separator line
    GtkWidget *sep = gtk_separator_new(GTK_ORIENTATION_HORIZONTAL);
    gtk_box_pack_start(GTK_BOX(card), sep, FALSE, FALSE, 8);

    // Action Buttons
    GtkWidget *btn_box = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
    gtk_box_pack_start(GTK_BOX(card), btn_box, FALSE, FALSE, 0);

    GtkWidget *b_new = gtk_button_new_with_label("✦ New Formula");
    g_signal_connect(b_new, "clicked", G_CALLBACK(onNewFileClicked), app);
    gtk_box_pack_start(GTK_BOX(btn_box), b_new, TRUE, TRUE, 0);

    GtkWidget *b_unify = gtk_button_new_with_label("🌌 String Theory & Relativity");
    g_object_set_data(G_OBJECT(b_unify), "example_path", "examples/unification_string_relativity.mtyc");
    g_signal_connect(b_unify, "clicked", G_CALLBACK(onWelcomeExampleClicked), app);
    gtk_box_pack_start(GTK_BOX(btn_box), b_unify, TRUE, TRUE, 0);

    GtkWidget *b_navier = gtk_button_new_with_label("🌊 Navier-Stokes Singularity");
    g_object_set_data(G_OBJECT(b_navier), "example_path", "examples/navier_stokes_blowup.mtyc");
    g_signal_connect(b_navier, "clicked", G_CALLBACK(onWelcomeExampleClicked), app);
    gtk_box_pack_start(GTK_BOX(btn_box), b_navier, TRUE, TRUE, 0);

    GtkWidget *b_poincare = gtk_button_new_with_label("📐 Poincaré Ricci Flow");
    g_object_set_data(G_OBJECT(b_poincare), "example_path", "examples/poincare_ricci_flow.mtyc");
    g_signal_connect(b_poincare, "clicked", G_CALLBACK(onWelcomeExampleClicked), app);
    gtk_box_pack_start(GTK_BOX(btn_box), b_poincare, TRUE, TRUE, 0);

    // Cheatsheet Card
    GtkWidget *cheatsheet = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
    gtk_widget_set_name(cheatsheet, "welcome-cheatsheet");
    gtk_box_pack_start(GTK_BOX(card), cheatsheet, FALSE, FALSE, 12);

    GtkWidget *cs_title = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(cs_title),
        "<span font_desc=\"10\" foreground=\"#38BDF8\" font_weight=\"bold\">MATH SYMBOL CONVERSION SHORTCUTS</span>");
    gtk_box_pack_start(GTK_BOX(cheatsheet), cs_title, FALSE, FALSE, 0);

    GtkWidget *cs_text = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(cs_text),
        "<span font_desc=\"10.5\" foreground=\"#CBD5E1\" font_family=\"monospace\">"
        "\\integral → ∫   \\diff → ∂   \\sum → ∑   \\sqrt → √   \\infty → ∞   \\pi → π   \\alpha → α\n"
        "&lt;Tab&gt; Autocomplete Symbols &amp; Directives   •   [▶ Run Mathy] Compile to Binary &amp; Solve"
        "</span>");
    gtk_box_pack_start(GTK_BOX(cheatsheet), cs_text, FALSE, FALSE, 2);

    return align;
}

int main(int argc, char **argv)
{
    if (!gtk_init_check(&argc, &argv))
    {
        fprintf(stderr, "[Mathy IDE] Error: Could not open display. Ensure DISPLAY or WAYLAND_DISPLAY is set.\n");
        return 1;
    }
    applyCustomTheme();

    IDEApp *app = (IDEApp *) calloc(1, sizeof(IDEApp));

    app->window = gtk_window_new(GTK_WINDOW_TOPLEVEL);
    gtk_window_set_title(GTK_WINDOW(app->window), "Mathy IDE — Mathematical Execution Engine");
    gtk_window_set_default_size(GTK_WINDOW(app->window), 1280, 840);
    g_signal_connect(app->window, "destroy", G_CALLBACK(gtk_main_quit), NULL);

    GtkWidget *vbox = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_container_add(GTK_CONTAINER(app->window), vbox);

    // ---------------------------------------------------------
    // Top Floating Glass Toolbar
    // ---------------------------------------------------------
    GtkWidget *toolbar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    gtk_widget_set_name(toolbar, "toolbar-box");
    gtk_box_pack_start(GTK_BOX(vbox), toolbar, FALSE, FALSE, 0);

    GtkWidget *lbl_brand = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(lbl_brand),
        "<span font_desc=\"13\" foreground=\"#38BDF8\" font_weight=\"bold\">✦ MATHY</span> <span font_desc=\"11\" foreground=\"#64748B\" font_weight=\"bold\">IDE</span>   ");
    gtk_box_pack_start(GTK_BOX(toolbar), lbl_brand, FALSE, FALSE, 0);

    GtkWidget *btn_new = gtk_button_new_with_label("✦ New File");
    g_signal_connect(btn_new, "clicked", G_CALLBACK(onNewFileClicked), app);
    gtk_box_pack_start(GTK_BOX(toolbar), btn_new, FALSE, FALSE, 0);

    GtkWidget *btn_folder = gtk_button_new_with_label("📂 Open Folder");
    g_signal_connect(btn_folder, "clicked", G_CALLBACK(onOpenFolderClicked), app);
    gtk_box_pack_start(GTK_BOX(toolbar), btn_folder, FALSE, FALSE, 0);

    GtkWidget *btn_open = gtk_button_new_with_label("📄 Open File");
    g_signal_connect(btn_open, "clicked", G_CALLBACK(onOpenFileClicked), app);
    gtk_box_pack_start(GTK_BOX(toolbar), btn_open, FALSE, FALSE, 0);

    GtkWidget *btn_save = gtk_button_new_with_label("💾 Save");
    g_signal_connect(btn_save, "clicked", G_CALLBACK(onSaveClicked), app);
    gtk_box_pack_start(GTK_BOX(toolbar), btn_save, FALSE, FALSE, 0);

    // Spacer
    GtkWidget *spacer = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 0);
    gtk_box_pack_start(GTK_BOX(toolbar), spacer, TRUE, TRUE, 0);

    // Futuristic Glowing Run Button
    GtkWidget *btn_run = gtk_button_new_with_label("▶ Run Mathy");
    gtk_widget_set_name(btn_run, "btn-run");
    g_signal_connect(btn_run, "clicked", G_CALLBACK(onRunClicked), app);
    gtk_box_pack_end(GTK_BOX(toolbar), btn_run, FALSE, FALSE, 0);

    // ---------------------------------------------------------
    // Main Split Pane: Left Sidebar + Right Center Paned
    // ---------------------------------------------------------
    app->main_paned = gtk_paned_new(GTK_ORIENTATION_HORIZONTAL);
    gtk_box_pack_start(GTK_BOX(vbox), app->main_paned, TRUE, TRUE, 0);

    // Sidebar: Styled Explorer Tree
    app->sidebar_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_set_size_request(app->sidebar_box, 230, -1);

    GtkWidget *sidebar_header = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 4);
    gtk_widget_set_name(sidebar_header, "sidebar-header");
    GtkWidget *lbl_explorer = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(lbl_explorer),
        "<span font_desc=\"10\" foreground=\"#38BDF8\" font_weight=\"bold\" letter_spacing=\"1000\">✦ EXPLORER</span>");
    gtk_box_pack_start(GTK_BOX(sidebar_header), lbl_explorer, FALSE, FALSE, 4);
    gtk_box_pack_start(GTK_BOX(app->sidebar_box), sidebar_header, FALSE, FALSE, 0);

    GtkWidget *tree_scroll = gtk_scrolled_window_new(NULL, NULL);
    app->tree_store = gtk_tree_store_new(3, G_TYPE_STRING, G_TYPE_STRING, G_TYPE_BOOLEAN);
    app->folder_tree = gtk_tree_view_new_with_model(GTK_TREE_MODEL(app->tree_store));
    gtk_tree_view_set_headers_visible(GTK_TREE_VIEW(app->folder_tree), FALSE);

    GtkCellRenderer *renderer_markup = gtk_cell_renderer_text_new();
    GtkTreeViewColumn *col = gtk_tree_view_column_new();
    gtk_tree_view_column_pack_start(col, renderer_markup, TRUE);
    gtk_tree_view_column_set_attributes(col, renderer_markup, "markup", 0, NULL);
    gtk_tree_view_append_column(GTK_TREE_VIEW(app->folder_tree), col);

    gtk_container_add(GTK_CONTAINER(tree_scroll), app->folder_tree);
    gtk_box_pack_start(GTK_BOX(app->sidebar_box), tree_scroll, TRUE, TRUE, 0);
    gtk_paned_pack1(GTK_PANED(app->main_paned), app->sidebar_box, FALSE, FALSE);

    // Right Paned: Editor / Welcome Box + Terminal Output
    app->editor_paned = gtk_paned_new(GTK_ORIENTATION_VERTICAL);
    gtk_paned_pack2(GTK_PANED(app->main_paned), app->editor_paned, TRUE, FALSE);

    // Center Box: holds welcome dashboard and notebook
    app->center_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_paned_pack1(GTK_PANED(app->editor_paned), app->center_box, TRUE, FALSE);

    app->welcome_box = buildWelcomeDashboard(app);
    gtk_box_pack_start(GTK_BOX(app->center_box), app->welcome_box, TRUE, TRUE, 0);

    app->notebook = gtk_notebook_new();
    gtk_notebook_set_scrollable(GTK_NOTEBOOK(app->notebook), TRUE);
    gtk_box_pack_start(GTK_BOX(app->center_box), app->notebook, TRUE, TRUE, 0);

    // Terminal Panel
    GtkWidget *term_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_set_name(term_box, "terminal-box");
    gtk_widget_set_size_request(term_box, -1, 190);

    GtkWidget *term_header = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    gtk_widget_set_name(term_header, "terminal-header");

    GtkWidget *lbl_status = gtk_label_new(NULL);
    gtk_label_set_markup(GTK_LABEL(lbl_status),
        "<span foreground=\"#10B981\" font_weight=\"bold\">●</span> <span font_desc=\"10\" foreground=\"#94A3B8\" font_weight=\"bold\">READY</span>   "
        "<span font_desc=\"10\" foreground=\"#38BDF8\" font_weight=\"bold\" letter_spacing=\"1000\">EXECUTION CONSOLE</span>");
    gtk_box_pack_start(GTK_BOX(term_header), lbl_status, FALSE, FALSE, 4);

    GtkWidget *btn_clear = gtk_button_new_with_label("🗑 Clear");
    g_signal_connect(btn_clear, "clicked", G_CALLBACK(onClearTerminalClicked), app);
    gtk_box_pack_end(GTK_BOX(term_header), btn_clear, FALSE, FALSE, 4);
    gtk_box_pack_start(GTK_BOX(term_box), term_header, FALSE, FALSE, 0);

    GtkWidget *term_scroll = gtk_scrolled_window_new(NULL, NULL);
    app->terminal_view = gtk_text_view_new();
    gtk_widget_set_name(app->terminal_view, "terminal-view");
    gtk_text_view_set_editable(GTK_TEXT_VIEW(app->terminal_view), FALSE);
    gtk_text_view_set_monospace(GTK_TEXT_VIEW(app->terminal_view), TRUE);
    app->terminal_buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(app->terminal_view));
    gtk_container_add(GTK_CONTAINER(term_scroll), app->terminal_view);
    gtk_box_pack_start(GTK_BOX(term_box), term_scroll, TRUE, TRUE, 0);

    gtk_paned_pack2(GTK_PANED(app->editor_paned), term_box, FALSE, FALSE);

    // Initial splitter positions
    gtk_paned_set_position(GTK_PANED(app->main_paned), 240);
    gtk_paned_set_position(GTK_PANED(app->editor_paned), 530);

    // Load previous session
    loadSession(app);

    if (strlen(app->open_folder) == 0)
    {
        strncpy(app->open_folder, ".", sizeof(app->open_folder) - 1);
        populateFolderTree(app, ".");
    }

    updateWelcomeVisibility(app);

    appendTerminalOutput(app, "╔════════════════════════════════════════════════════════════╗\n", "#38bdf8");
    appendTerminalOutput(app, "║             MATHY IDE v2.0 — CYBERPUNK EDITION             ║\n", "#38bdf8");
    appendTerminalOutput(app, "║  Ready to compile and solve mathematical execution trees   ║\n", "#38bdf8");
    appendTerminalOutput(app, "╚════════════════════════════════════════════════════════════╝\n\n", "#38bdf8");

    gtk_widget_show_all(app->window);
    updateWelcomeVisibility(app);

    gtk_main();

    return 0;
}
