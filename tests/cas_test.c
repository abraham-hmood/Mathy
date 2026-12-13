#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cas/cas.h>
#include <sym/sym.h>

static int failures = 0;
static int checks = 0;

#define CHECK(cond, msg) do { \
    checks++; \
    if (!(cond)) { failures++; printf("FAIL: %s\n", msg); } \
    else printf("ok: %s\n", msg); \
} while (0)

static Sym *X(void) { return sym_var("x"); }
static Sym *N(int64_t n) { return sym_int(n); }
static Sym *S(const char *name, Sym *a) { return sym_func1(name, a); }

// ∫ f dx, printing the result; returns NULL when the integrator refuses.
static Sym *I(Sym *f, const char *label, bool expect_success)
{
    char *notes = NULL;
    Sym *F = sym_integrate(f, "x", &notes);
    char *fs = sym_to_str(f);
    printf("  ∫ %s dx = %s%s%s\n", fs, F ? sym_to_str(F) : "(none)",
           notes ? "   [" : "", notes ? notes : "");
    if (!F) printf("%s\n", notes ? "" : "");
    free(fs);
    free(notes);
    checks++;
    if (expect_success && !F) { failures++; printf("FAIL: %s: expected an elementary antiderivative\n", label); }
    if (!expect_success && F)
    {
        failures++;
        printf("FAIL: %s: expected refusal with a Liouville obstruction\n", label);
        sym_free(F);
    }
    return F;
}

static void check_equal(Sym *got, Sym *want, const char *msg)
{
    bool ok = got && want && sym_equal(got, want);
    checks++;
    if (!ok)
    {
        failures++;
        char *g = got ? sym_to_str(got) : strdup("(null)");
        char *w = sym_to_str(want);
        printf("FAIL: %s (got %s, want %s)\n", msg, g, w);
        free(g); free(w);
    }
    else printf("ok: %s\n", msg);
}

int main(void)
{
    printf("== integration ==\n");

    // ∫ x e^x dx = (x-1) e^x
    {
        Sym *f = sym_mul(X(), S("exp", X()));
        Sym *F = I(f, "x exp(x)", true);
        if (F)
        {
            Sym *want = sym_mul(sym_sub(X(), N(1)), S("exp", X()));
            check_equal(F, want, "∫x e^x = (x-1)e^x");
            sym_free(want);
            sym_free(F);
        }
    }

    // ∫ x^2 e^{2x} dx
    {
        Sym *f = sym_mul(sym_pow(X(), N(2)), S("exp", sym_mul(N(2), X())));
        Sym *F = I(f, "x^2 exp(2x)", true);
        if (F) sym_free(F);
    }

    // ∫ e^{-x^2} dx — no elementary antiderivative
    {
        Sym *f = S("exp", sym_neg(sym_pow(X(), N(2))));
        Sym *F = I(f, "exp(-x^2)", false);
        if (F) sym_free(F);
    }

    // ∫ 1/(1+x^2) dx = atan x
    {
        Sym *f = sym_div(N(1), sym_add(N(1), sym_pow(X(), N(2))));
        Sym *F = I(f, "1/(1+x^2)", true);
        if (F) { check_equal(F, S("atan", X()), "∫1/(1+x²) = atan x"); sym_free(F); }
    }

    // ∫ x/(1+x^2) dx = log(1+x^2)/2
    {
        Sym *f = sym_div(X(), sym_add(N(1), sym_pow(X(), N(2))));
        Sym *F = I(f, "x/(1+x^2)", true);
        if (F) sym_free(F);
    }

    // ∫ 1/(x^2-1) dx
    {
        Sym *f = sym_div(N(1), sym_sub(sym_pow(X(), N(2)), N(1)));
        Sym *F = I(f, "1/(x^2-1)", true);
        if (F) sym_free(F);
    }

    // ∫ x cos x dx
    {
        Sym *f = sym_mul(X(), S("cos", X()));
        Sym *F = I(f, "x cos x", true);
        if (F) sym_free(F);
    }

    // ∫ log x dx = x log x - x
    {
        Sym *f = S("log", X());
        Sym *F = I(f, "log x", true);
        if (F) sym_free(F);
    }

    // ∫ sin^2 x dx
    {
        Sym *f = sym_pow(S("sin", X()), N(2));
        Sym *F = I(f, "sin^2 x", true);
        if (F) sym_free(F);
    }

    // ∫ 2x cos(x^2) dx = sin(x^2)
    {
        Sym *f = sym_mul(sym_mul(N(2), X()), S("cos", sym_pow(X(), N(2))));
        Sym *F = I(f, "2x cos(x^2)", true);
        if (F)
        {
            check_equal(F, S("sin", sym_pow(X(), N(2))), "∫2x cos(x²) = sin(x²)");
            sym_free(F);
        }
    }

    // ∫ 1/(1+sin x) dx via Weierstrass
    {
        Sym *f = sym_div(N(1), sym_add(N(1), S("sin", X())));
        Sym *F = I(f, "1/(1+sin x)", true);
        if (F) sym_free(F);
    }

    // ∫ sqrt(1-x^2) dx refused (outside the table) but must not crash
    {
        Sym *f = sym_sqrt(sym_sub(N(1), sym_pow(X(), N(2))));
        Sym *F = I(f, "sqrt(1-x^2)", false);
        if (F) sym_free(F);
    }

    printf("== solving ==\n");
    {
        // x^2 - 5x + 6 = 0
        Sym *poly = sym_add(sym_pow(X(), N(2)), sym_add(sym_mul(N(-5), X()), N(6)));
        char *notes = NULL;
        Sym *roots = cas_solve_univariate(poly, "x", &notes);
        char *rs = roots ? sym_to_str(roots) : strdup("(none)");
        printf("  roots: %s %s\n", rs, notes ? notes : "");
        free(rs); free(notes);
        CHECK(roots != NULL, "x^2-5x+6 has roots");
        if (roots) sym_free(roots);
    }
    {
        // {x^2+y^2=1, x=y} solved by lex Gröbner
        Sym **eqv = (Sym **) malloc(2 * sizeof(Sym *));
        eqv[0] = sym_rel("=", sym_add(sym_pow(sym_var("x"), N(2)), sym_pow(sym_var("y"), N(2))), N(1));
        eqv[1] = sym_rel("=", sym_var("x"), sym_var("y"));
        Sym *eqs = sym_list(eqv, 2);
        Sym **varv = (Sym **) malloc(2 * sizeof(Sym *));
        varv[0] = sym_var("x");
        varv[1] = sym_var("y");
        Sym *vars = sym_list(varv, 2);
        char *notes = NULL;
        Sym *sol = cas_solve(eqs, vars, &notes);
        char *ss = sol ? sym_to_str(sol) : strdup("(none)");
        printf("  solution: %s %s\n", ss, notes ? notes : "");
        free(ss); free(notes);
        CHECK(sol != NULL, "circle ∩ line has a solution");
        if (sol) sym_free(sol);
        sym_free(eqs); sym_free(vars);
    }

    printf("\n%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
