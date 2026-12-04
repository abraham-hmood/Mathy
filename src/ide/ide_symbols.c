#include <ide/ide.h>
#include <string.h>
#include <ctype.h>
#include <stdlib.h>

static const MathSymbol s_math_symbols[] = {
    // Calculus & Analysis
    {"\\integral", "∫"},
    {"\\int", "∫"},
    {"\\iint", "∬"},
    {"\\iiint", "∭"},
    {"\\oint", "∮"},
    {"\\differential", "∂"},
    {"\\diff", "∂"},
    {"\\partial", "∂"},
    {"\\nabla", "∇"},
    {"\\sum", "∑"},
    {"\\prod", "∏"},
    {"\\infty", "∞"},
    {"\\infinity", "∞"},
    {"\\sqrt", "√"},
    {"\\cbrt", "∛"},

    // Algebra & Arithmetic Relations
    {"\\pm", "±"},
    {"\\times", "×"},
    {"\\div", "÷"},
    {"\\cdot", "·"},
    {"\\approx", "≈"},
    {"\\neq", "≠"},
    {"\\leq", "≤"},
    {"\\le", "≤"},
    {"\\geq", "≥"},
    {"\\ge", "≥"},
    {"\\equiv", "≡"},
    {"\\prop", "∝"},

    // Greek Alphabet (Lowercase & Uppercase)
    {"\\alpha", "α"},
    {"\\beta", "β"},
    {"\\gamma", "γ"},
    {"\\Gamma", "Γ"},
    {"\\delta", "δ"},
    {"\\Delta", "Δ"},
    {"\\epsilon", "ε"},
    {"\\zeta", "ζ"},
    {"\\eta", "η"},
    {"\\theta", "θ"},
    {"\\Theta", "Θ"},
    {"\\iota", "ι"},
    {"\\kappa", "κ"},
    {"\\lambda", "λ"},
    {"\\Lambda", "Λ"},
    {"\\mu", "μ"},
    {"\\nu", "ν"},
    {"\\xi", "ξ"},
    {"\\Xi", "Ξ"},
    {"\\pi", "π"},
    {"\\Pi", "Π"},
    {"\\rho", "ρ"},
    {"\\sigma", "σ"},
    {"\\Sigma", "Σ"},
    {"\\tau", "τ"},
    {"\\phi", "φ"},
    {"\\Phi", "Φ"},
    {"\\chi", "χ"},
    {"\\psi", "ψ"},
    {"\\Psi", "Ψ"},
    {"\\omega", "ω"},
    {"\\Omega", "Ω"},

    // Set Theory & Logic
    {"\\in", "∈"},
    {"\\notin", "∉"},
    {"\\subset", "⊂"},
    {"\\supset", "⊃"},
    {"\\subseteq", "⊆"},
    {"\\supseteq", "⊇"},
    {"\\cup", "∪"},
    {"\\cap", "∩"},
    {"\\emptyset", "∅"},
    {"\\forall", "∀"},
    {"\\exists", "∃"},
    {"\\nexists", "∄"},
    {"\\to", "→"},
    {"\\rightarrow", "→"},
    {"\\leftarrow", "←"},
    {"\\iff", "⇔"},
    {"\\implies", "⇒"},

    // Exponents
    {"\\squared", "²"},
    {"\\cubed", "³"}
};

static const int s_num_symbols = sizeof(s_math_symbols) / sizeof(s_math_symbols[0]);

const MathSymbol *getMathSymbols(int *count)
{
    if (count) *count = s_num_symbols;
    return s_math_symbols;
}

const char *lookupMathSymbol(const char *command)
{
    if (!command) return NULL;
    for (int i = 0; i < s_num_symbols; i++)
    {
        if (strcmp(s_math_symbols[i].command, command) == 0)
        {
            return s_math_symbols[i].symbol;
        }
    }
    return NULL;
}

bool replaceMathSymbolAtCursor(GtkTextBuffer *buffer)
{
    GtkTextMark *insert_mark = gtk_text_buffer_get_insert(buffer);
    GtkTextIter cursor;
    gtk_text_buffer_get_iter_at_mark(buffer, &cursor, insert_mark);

    GtkTextIter start = cursor;
    // Step backwards to find a '\'
    int steps = 0;
    while (steps < 32 && gtk_text_iter_backward_char(&start))
    {
        gunichar ch = gtk_text_iter_get_char(&start);
        if (ch == '\\')
        {
            // Found start of command
            char *word = gtk_text_buffer_get_text(buffer, &start, &cursor, FALSE);
            const char *sym = lookupMathSymbol(word);
            if (sym)
            {
                // Delete the \command text and insert the Unicode symbol
                gtk_text_buffer_delete(buffer, &start, &cursor);
                gtk_text_buffer_insert(buffer, &start, sym, -1);
                free(word);
                return true;
            }
            free(word);
            break;
        }
        else if (g_unichar_isspace(ch) || ch == '\n')
        {
            break;
        }
        steps++;
    }

    return false;
}

