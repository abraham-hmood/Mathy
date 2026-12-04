#define _GNU_SOURCE
#include <ide/ide.h>
#include <data/types.h>
#include <ctype.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#define MAX_VAR_ENTRIES 512

typedef struct
{
    char names[MAX_VAR_ENTRIES][64];
    int count;
} VarTable;

static void varTableAdd(VarTable *vt, const char *name)
{
    if (!name || vt->count >= MAX_VAR_ENTRIES) return;
    for (int i = 0; i < vt->count; i++)
    {
        if (strcmp(vt->names[i], name) == 0) return;
    }
    strncpy(vt->names[vt->count], name, 63);
    vt->names[vt->count][63] = '\0';
    vt->count++;
}

static bool varTableContains(const VarTable *vt, const char *name)
{
    if (!name) return false;
    for (int i = 0; i < vt->count; i++)
    {
        if (strcmp(vt->names[i], name) == 0) return true;
    }
    return false;
}

static void extractDefinedVarsFromContent(const char *content, VarTable *vt)
{
    if (!content) return;
    const char *p = content;
    while (*p)
    {
        // Skip whitespace
        while (*p && isspace((unsigned char)*p)) p++;
        if (!*p) break;

        // Skip comment line
        if (*p == '#' || (*p == '/' && *(p + 1) == '/'))
        {
            while (*p && *p != '\n') p++;
            continue;
        }

        // Check if line starts with an identifier
        if (isalpha((unsigned char)*p) || *p == '_')
        {
            const char *start = p;
            while (*p && (isalnum((unsigned char)*p) || *p == '_')) p++;
            size_t len = p - start;
            char ident[64];
            if (len < 64)
            {
                memcpy(ident, start, len);
                ident[len] = '\0';

                // Skip spaces
                while (*p && isspace((unsigned char)*p) && *p != '\n') p++;
                if (*p == '=')
                {
                    // It's a definition: var = ...
                    varTableAdd(vt, ident);
                }
            }
        }

        // Advance to next line
        while (*p && *p != '\n') p++;
        if (*p == '\n') p++;
    }
}

static void extractImportedVars(const char *content, const char *base_dir, VarTable *vt)
{
    if (!content) return;
    const char *p = content;
    while ((p = strstr(p, "%%include")) != NULL)
    {
        p += 9;
        while (*p && isspace((unsigned char)*p) && *p != '\n') p++;
        char filepath[256];
        int i = 0;
        while (*p && !isspace((unsigned char)*p) && i < 255)
        {
            filepath[i++] = *p++;
        }
        filepath[i] = '\0';

        char fullpath[1024];
        if (base_dir && filepath[0] != '/')
        {
            snprintf(fullpath, sizeof(fullpath), "%s/%s", base_dir, filepath);
        }
        else
        {
            strncpy(fullpath, filepath, sizeof(fullpath) - 1);
            fullpath[sizeof(fullpath) - 1] = '\0';
        }

        FILE *f = fopen(fullpath, "r");
        if (f)
        {
            fseek(f, 0, SEEK_END);
            long sz = ftell(f);
            rewind(f);
            if (sz > 0 && sz < 1024 * 1024)
            {
                char *subcontent = (char *) malloc(sz + 1);
                size_t read_bytes = fread(subcontent, 1, sz, f);
                subcontent[read_bytes] = '\0';
                extractDefinedVarsFromContent(subcontent, vt);
                free(subcontent);
            }
            fclose(f);
        }
    }
}

void setupHighlightTags(GtkTextBuffer *buffer, IDEApp *app)
{
    // Define Futuristic Color Palette
    // Defined: Vibrant Emerald Green
    app->tag_defined_var = gtk_text_buffer_create_tag(buffer, "defined_var",
        "foreground", "#50FA7B",
        "weight", PANGO_WEIGHT_BOLD,
        NULL);

    // Undefined: Cyber Purple
    app->tag_undefined_var = gtk_text_buffer_create_tag(buffer, "undefined_var",
        "foreground", "#BD93F9",
        "weight", PANGO_WEIGHT_SEMIBOLD,
        NULL);

    // Imported: Electric Sky Blue
    app->tag_imported_var = gtk_text_buffer_create_tag(buffer, "imported_var",
        "foreground", "#38BDF8",
        "weight", PANGO_WEIGHT_BOLD,
        NULL);

    // Numbers: Solar Gold / Amber
    app->tag_number = gtk_text_buffer_create_tag(buffer, "number",
        "foreground", "#FFB86C",
        NULL);

    // Directives: Neon Pink
    app->tag_directive = gtk_text_buffer_create_tag(buffer, "directive",
        "foreground", "#FF79C6",
        "weight", PANGO_WEIGHT_BOLD,
        NULL);

    // Functions: Bright Yellow
    app->tag_function = gtk_text_buffer_create_tag(buffer, "function",
        "foreground", "#F1FA8C",
        "style", PANGO_STYLE_ITALIC,
        NULL);

    // Operators: Clean Silver
    app->tag_operator = gtk_text_buffer_create_tag(buffer, "operator",
        "foreground", "#ABB2BF",
        NULL);

    // Comments: Muted Slate
    app->tag_comment = gtk_text_buffer_create_tag(buffer, "comment",
        "foreground", "#6272A4",
        "style", PANGO_STYLE_ITALIC,
        NULL);
}

void rehighlightBuffer(GtkTextBuffer *buffer, const char *filepath, IDEApp *app)
{
    GtkTextIter start, end;
    gtk_text_buffer_get_start_iter(buffer, &start);
    gtk_text_buffer_get_end_iter(buffer, &end);

    // Remove all previous highlight tags
    gtk_text_buffer_remove_all_tags(buffer, &start, &end);

    char *text = gtk_text_buffer_get_text(buffer, &start, &end, FALSE);
    if (!text || strlen(text) == 0)
    {
        if (text) free(text);
        return;
    }

    // Determine base directory of file for includes
    char base_dir[1024] = ".";
    if (filepath)
    {
        const char *last_slash = strrchr(filepath, '/');
        if (last_slash)
        {
            size_t dirlen = last_slash - filepath;
            if (dirlen < sizeof(base_dir))
            {
                memcpy(base_dir, filepath, dirlen);
                base_dir[dirlen] = '\0';
            }
        }
    }

    VarTable imported_vars = {0};
    VarTable local_defined_vars = {0};

    extractImportedVars(text, base_dir, &imported_vars);
    extractDefinedVarsFromContent(text, &local_defined_vars);

    // Lex and highlight tokens
    const char *p = text;
    while (*p)
    {
        int offset = (int)(p - text);

        // Directives %%...
        if (*p == '%' && *(p + 1) == '%')
        {
            const char *tok_start = p;
            p += 2;
            while (*p && (isalnum((unsigned char)*p) || *p == '_')) p++;
            int tok_len = (int)(p - tok_start);

            GtkTextIter tok_i_start, tok_i_end;
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_start, offset);
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_end, offset + tok_len);
            gtk_text_buffer_apply_tag_by_name(buffer, "directive", &tok_i_start, &tok_i_end);
            continue;
        }

        // Comments (# or //)
        if (*p == '#' || (*p == '/' && *(p + 1) == '/'))
        {
            const char *tok_start = p;
            while (*p && *p != '\n') p++;
            int tok_len = (int)(p - tok_start);

            GtkTextIter tok_i_start, tok_i_end;
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_start, offset);
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_end, offset + tok_len);
            gtk_text_buffer_apply_tag_by_name(buffer, "comment", &tok_i_start, &tok_i_end);
            continue;
        }

        // Numbers
        if (isdigit((unsigned char)*p) || (*p == '.' && isdigit((unsigned char)*(p + 1))))
        {
            const char *tok_start = p;
            while (*p && (isdigit((unsigned char)*p) || *p == '.')) p++;
            int tok_len = (int)(p - tok_start);

            GtkTextIter tok_i_start, tok_i_end;
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_start, offset);
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_end, offset + tok_len);
            gtk_text_buffer_apply_tag_by_name(buffer, "number", &tok_i_start, &tok_i_end);
            continue;
        }

        // Variables and Functions
        if (isalpha((unsigned char)*p) || *p == '_')
        {
            const char *tok_start = p;
            while (*p && (isalnum((unsigned char)*p) || *p == '_')) p++;
            int tok_len = (int)(p - tok_start);

            char word[64];
            if (tok_len < 64)
            {
                memcpy(word, tok_start, tok_len);
                word[tok_len] = '\0';

                GtkTextIter tok_i_start, tok_i_end;
                gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_start, offset);
                gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_end, offset + tok_len);

                // Built-in functions
                if (strcmp(word, "diff") == 0 || strcmp(word, "integrate") == 0 ||
                    strcmp(word, "int") == 0 || strcmp(word, "d") == 0 ||
                    strcmp(word, "sin") == 0 || strcmp(word, "cos") == 0 ||
                    strcmp(word, "tan") == 0 || strcmp(word, "sqrt") == 0)
                {
                    gtk_text_buffer_apply_tag_by_name(buffer, "function", &tok_i_start, &tok_i_end);
                }
                // Defined in current file: Green
                else if (varTableContains(&local_defined_vars, word))
                {
                    gtk_text_buffer_apply_tag_by_name(buffer, "defined_var", &tok_i_start, &tok_i_end);
                }
                // Defined only in imported file: Bright Blue
                else if (varTableContains(&imported_vars, word))
                {
                    gtk_text_buffer_apply_tag_by_name(buffer, "imported_var", &tok_i_start, &tok_i_end);
                }
                // Undefined variable: Purple
                else
                {
                    gtk_text_buffer_apply_tag_by_name(buffer, "undefined_var", &tok_i_start, &tok_i_end);
                }
            }
            continue;
        }

        // Operators
        if (strchr("+-*/%=^()[]", *p))
        {
            GtkTextIter tok_i_start, tok_i_end;
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_start, offset);
            gtk_text_buffer_get_iter_at_offset(buffer, &tok_i_end, offset + 1);
            gtk_text_buffer_apply_tag_by_name(buffer, "operator", &tok_i_start, &tok_i_end);
            p++;
            continue;
        }

        p++;
    }

    free(text);
}
