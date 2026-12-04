#ifndef __IDE_H__
#define __IDE_H__

#include <gtk/gtk.h>
#include <stdbool.h>

#define MAX_TABS 32
#define MAX_PATH_LEN 1024

typedef struct
{
    char *filepath;
    char *filename;
    GtkWidget *scroll;
    GtkWidget *text_view;
    GtkTextBuffer *buffer;
    GtkWidget *tab_label_box;
    GtkWidget *tab_label;
    bool is_modified;
} EditorTab;

typedef struct
{
    GtkWidget *window;
    GtkWidget *main_paned;
    GtkWidget *editor_paned;
    GtkWidget *sidebar_box;
    GtkWidget *center_box;
    GtkWidget *welcome_box;
    GtkWidget *notebook;
    GtkWidget *terminal_view;
    GtkTextBuffer *terminal_buffer;
    GtkWidget *folder_tree;
    GtkTreeStore *tree_store;

    EditorTab tabs[MAX_TABS];
    int tab_count;
    char open_folder[MAX_PATH_LEN];

    // Highlighting tags
    GtkTextTag *tag_defined_var;    // Green
    GtkTextTag *tag_undefined_var;  // Purple
    GtkTextTag *tag_imported_var;   // Bright Blue
    GtkTextTag *tag_number;         // Orange
    GtkTextTag *tag_directive;      // Pink/Coral
    GtkTextTag *tag_function;       // Gold/Yellow
    GtkTextTag *tag_operator;       // Silver
    GtkTextTag *tag_comment;        // Slate
} IDEApp;

// Math symbols & TeX conversion
typedef struct
{
    const char *command;
    const char *symbol;
} MathSymbol;

const MathSymbol *getMathSymbols(int *count);
const char *lookupMathSymbol(const char *command);
bool replaceMathSymbolAtCursor(GtkTextBuffer *buffer);

// Highlighting
void setupHighlightTags(GtkTextBuffer *buffer, IDEApp *app);
void rehighlightBuffer(GtkTextBuffer *buffer, const char *filepath, IDEApp *app);

// Session persistence
void loadSession(IDEApp *app);
void saveSession(IDEApp *app);

// Sidebar Tree
void populateFolderTree(IDEApp *app, const char *folder_path);

// Editor operations
int openFileInTab(IDEApp *app, const char *filepath);
void closeTabByIndex(IDEApp *app, int index);
void saveCurrentTab(IDEApp *app);
void createNewUntitledTab(IDEApp *app);
void runCurrentCode(IDEApp *app);
void appendTerminalOutput(IDEApp *app, const char *text, const char *color);
void updateWelcomeVisibility(IDEApp *app);

#endif
