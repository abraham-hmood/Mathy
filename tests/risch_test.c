#define _GNU_SOURCE
#include <cas/risch.h>
#include <sym/sym.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static int failures = 0;

static Sym *xvar(void) { return sym_var("x"); }

// Direct numeric evaluation (for a sanity check independent of the algebra).
static bool eval_double(const Sym *s, double x, double *out)
{
    switch (s->kind)
    {
        case SYM_NUM: *out = ex_to_double(s->num); return true;
        case SYM_VAR: *out = x; return true;
        case SYM_ADD:
        {
            double acc = 0;
            for (size_t i = 0; i < s->nargs; i++)
            {
                double v;
                if (!eval_double(s->args[i], x, &v)) return false;
                acc += v;
            }
            *out = acc;
            return true;
        }
        case SYM_MUL:
        {
            double acc = 1;
            for (size_t i = 0; i < s->nargs; i++)
            {
                double v;
                if (!eval_double(s->args[i], x, &v)) return false;
                acc *= v;
            }
            *out = acc;
            return true;
        }
        case SYM_POW:
        {
            double b, e;
            if (!eval_double(s->args[0], x, &b) || !eval_double(s->args[1], x, &e)) return false;
            *out = pow(b, e);
            return true;
        }
        case SYM_FUNC:
        {
            if (s->nargs != 1) return false;
            double a;
            if (!eval_double(s->args[0], x, &a)) return false;
            const char *n = s->name;
            if (!strcmp(n, "log")) *out = log(a);
            else if (!strcmp(n, "exp")) *out = exp(a);
            else if (!strcmp(n, "atan")) *out = atan(a);
            else if (!strcmp(n, "asin")) *out = asin(a);
            else if (!strcmp(n, "acos")) *out = acos(a);
            else if (!strcmp(n, "sin")) *out = sin(a);
            else if (!strcmp(n, "cos")) *out = cos(a);
            else if (!strcmp(n, "tan")) *out = tan(a);
            else if (!strcmp(n, "asinh")) *out = asinh(a);
            else if (!strcmp(n, "acosh")) *out = acosh(a);
            else if (!strcmp(n, "atanh")) *out = atanh(a);
            else if (!strcmp(n, "sqrt")) *out = sqrt(a);
            else if (!strcmp(n, "abs")) *out = fabs(a);
            else return false;
            return true;
        }
        default: return false;
    }
}

// Numeric sanity check: compare (F(x+h)-F(x-h))/(2h) with f(x).
static bool numeric_ok(const Sym *F, const Sym *f, double at)
{
    double h = 1e-4;
    double lo, hi, fv;
    if (!eval_double(F, at - h, &lo)) return false;
    if (!eval_double(F, at + h, &hi)) return false;
    if (!eval_double(f, at, &fv)) return false;
    if (!isfinite(lo) || !isfinite(hi) || !isfinite(fv)) return false;
    double d = (hi - lo) / (2 * h);
    return fabs(d - fv) < 1e-3 * (1.0 + fabs(fv));
}

static void check(const char *label, const Sym *f, bool expect_elementary, double at)
{
    bool elem = true;
    Sym *F = risch_integrate(f, "x", &elem);
    if (!F)
    {
        if (expect_elementary)
        {
            printf("FAIL %-34s risch_integrate returned NULL\n", label);
            failures++;
        }
        else
        {
            printf("  ok %-34s non-elementary (proved)\n", label);
            if (elem)
            {
                printf("FAIL %-34s NULL but elementary flag not cleared\n", label);
                failures++;
            }
        }
        return;
    }
    char *str = sym_to_str(F);
    if (!expect_elementary)
    {
        printf("FAIL %-34s expected non-elementary, got %s\n", label, str);
        failures++;
        free(str);
        sym_free(F);
        return;
    }
    if (!risch_verify(F, f, "x"))
    {
        printf("FAIL %-34s derivative does not verify: %s\n", label, str);
        failures++;
        free(str);
        sym_free(F);
        return;
    }
    if (!numeric_ok(F, f, at))
    {
        printf("FAIL %-34s numeric check at x=%.3f failed: %s\n", label, at, str);
        failures++;
        free(str);
        sym_free(F);
        return;
    }
    printf("  ok %-34s %s\n", label, str);
    free(str);
    sym_free(F);
}

int main(void)
{
    // 1. log derivative: 2x/(x^2+1)
    Sym *x = xvar();
    Sym *f1 = sym_div(sym_mul(sym_int(2), sym_ref(x)),
                      sym_add(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)));
    check("int 2x/(x^2+1)", f1, true, 1.3);
    sym_free(f1);

    // 2. 1/(x(x+1)) -> log x - log(x+1)
    Sym *f2 = sym_div(sym_int(1), sym_mul(sym_ref(x), sym_add(sym_ref(x), sym_int(1))));
    check("int 1/(x(x+1))", f2, true, 0.7);
    sym_free(f2);

    // 3. Hermite: x/(x+1)^2 -> log(x+1) + 1/(x+1)
    Sym *f3 = sym_div(sym_ref(x), sym_pow(sym_add(sym_ref(x), sym_int(1)), sym_int(2)));
    check("int x/(x+1)^2 (Hermite)", f3, true, 0.4);
    sym_free(f3);

    // 3b. repeated quadratic factor: 2x/(x^2+1)^2 -> -1/(x^2+1)
    Sym *f3b = sym_div(sym_mul(sym_int(2), sym_ref(x)),
                       sym_pow(sym_add(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)), sym_int(2)));
    check("int 2x/(x^2+1)^2 (Hermite)", f3b, true, 0.6);
    sym_free(f3b);

    // 4. exponential Risch RDE: (x+1)e^x -> x e^x
    Sym *f4 = sym_mul(sym_add(sym_ref(x), sym_int(1)), sym_func1("exp", sym_ref(x)));
    check("int (x+1)e^x (Risch RDE)", f4, true, 0.9);
    sym_free(f4);

    // 4b. e^{2x}
    Sym *f4b = sym_func1("exp", sym_mul(sym_int(2), sym_ref(x)));
    check("int e^(2x)", f4b, true, 0.3);
    sym_free(f4b);

    // 5. e^{x^2}: provably non-elementary
    Sym *f5 = sym_func1("exp", sym_pow(sym_ref(x), sym_int(2)));
    check("int e^(x^2)", f5, false, 0.5);
    sym_free(f5);

    // 6. 1/sqrt(1-x^2) -> asin(x) (Euler chart, c square)
    Sym *f6 = sym_div(sym_int(1), sym_sqrt(sym_sub(sym_int(1), sym_pow(sym_ref(x), sym_int(2)))));
    check("int 1/sqrt(1-x^2)", f6, true, 0.4);
    sym_free(f6);

    // 7. sqrt(1+x^2) (Euler chart, a square)
    Sym *f7 = sym_sqrt(sym_add(sym_int(1), sym_pow(sym_ref(x), sym_int(2))));
    check("int sqrt(1+x^2)", f7, true, 0.8);
    sym_free(f7);

    // 8. (3x^2+2x+1)/(x^3+x^2+x+1) = log(x+1)+log(x^2+1)
    Sym *f8 = sym_div(sym_add(sym_add(sym_mul(sym_int(3), sym_pow(sym_ref(x), sym_int(2))),
                                      sym_mul(sym_int(2), sym_ref(x))), sym_int(1)),
                      sym_add(sym_add(sym_pow(sym_ref(x), sym_int(3)), sym_pow(sym_ref(x), sym_int(2))),
                              sym_add(sym_ref(x), sym_int(1))));
    check("int (3x^2+2x+1)/(x^3+x^2+x+1)", f8, true, 0.5);
    sym_free(f8);

    // 9. 1/(1+x^2) -> atan(x)
    Sym *f9 = sym_div(sym_int(1), sym_add(sym_int(1), sym_pow(sym_ref(x), sym_int(2))));
    check("int 1/(1+x^2)", f9, true, 0.7);
    sym_free(f9);

    // 10. (x^2+1)/(x^2-1) = 1 + 1/(x-1) - 1/(x+1): polynomial part + logs
    Sym *f10 = sym_div(sym_add(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)),
                       sym_sub(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)));
    check("int (x^2+1)/(x^2-1)", f10, true, 2.0);
    sym_free(f10);

    // 10b. irreducible quadratic, negative discriminant: arctangent
    Sym *f10b = sym_div(sym_int(1), sym_add(sym_pow(sym_ref(x), sym_int(2)),
                                           sym_add(sym_ref(x), sym_int(1))));
    check("int 1/(x^2+x+1)", f10b, true, 0.4);
    sym_free(f10b);

    // 10c. Hermite with multiplicity 3: 1/(x+1)^3 -> -1/(2(x+1)^2)
    Sym *f10c = sym_div(sym_int(1), sym_pow(sym_add(sym_ref(x), sym_int(1)), sym_int(3)));
    check("int 1/(x+1)^3", f10c, true, 0.3);
    sym_free(f10c);

    // 10d. log shortcut with algebraic roots: x/(x^2-2) -> (1/2) log(x^2-2)
    Sym *f10d = sym_div(sym_ref(x), sym_sub(sym_pow(sym_ref(x), sym_int(2)), sym_int(2)));
    check("int x/(x^2-2)", f10d, true, 1.7);
    sym_free(f10d);

    // 11. non-elementary: e^{x^3} (exponential Risch decision)
    Sym *f11 = sym_func1("exp", sym_pow(sym_ref(x), sym_int(3)));
    check("int e^(x^3)", f11, false, 0.5);
    sym_free(f11);

    sym_free(x);

    printf(failures ? "\nRISCH: %d failures\n" : "\nRISCH: all checks passed\n", failures);
    return failures ? 1 : 0;
}
