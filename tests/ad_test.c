#define _GNU_SOURCE
#include <sym/sym.h>
#include <sym/ad.h>
#include <sym/lower.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void ok_true(bool cond, const char *what)
{
    if (!cond) { printf("FAIL %s\n", what); failures++; }
}

static void same(const Sym *got, const Sym *want, const char *what)
{
    if (!sym_equal(got, want))
    {
        char *g = sym_to_str(got), *w = sym_to_str(want);
        printf("FAIL %-40s got '%s' want '%s'\n", what, g, w);
        free(g);
        free(w);
        failures++;
    }
}

int main(void)
{
    const char *vars[3] = { "x", "y", "z" };

    // ---- reverse mode matches sym_diff exactly -------------------------
    Sym *f = sym_add(sym_mul(sym_var("x"), sym_pow(sym_var("y"), sym_int(2))),
                     sym_pow(sym_var("z"), sym_int(3)));
    Sym **grads = (Sym **) malloc(3 * sizeof(Sym *));
    Sym *lst = sym_ad_grad(f, vars, 3, grads);
    ok_true(lst != NULL, "ad_grad returns a list");
    for (size_t i = 0; i < 3; i++)
    {
        Sym *want = sym_diff(f, vars[i]);
        same(grads[i], want, vars[i]);
        same(sym_arg(lst, i), want, "list entry matches");
        sym_free(want);
    }
    // forward mode cross-check
    Sym **fwd = (Sym **) malloc(3 * sizeof(Sym *));
    Sym *flst = sym_ad_forward(f, vars, 3, fwd);
    ok_true(flst != NULL, "ad_forward returns a list");
    for (size_t i = 0; i < 3; i++)
    {
        Sym *want = sym_diff(f, vars[i]);
        same(fwd[i], want, "forward mode matches diff");
        sym_free(want);
        sym_free(fwd[i]);
        sym_free(grads[i]);
    }
    free(fwd);
    free(grads);
    sym_free(flst);
    sym_free(lst);
    sym_free(f);

    // ---- Hessian of x^2 y + sin(x) --------------------------------------
    {
        Sym *x = sym_var("x"), *y = sym_var("y");
        Sym *g = sym_add(sym_mul(sym_pow(sym_ref(x), sym_int(2)), sym_ref(y)),
                         sym_func1("sin", sym_ref(x)));
        const char *v2[2] = { "x", "y" };
        Sym *H = sym_ad_hessian(g, v2, 2);
        ok_true(H != NULL && H->kind == SYM_MATRIX && H->nargs == 4, "hessian is 2x2");
        Sym *want[4];
        // d2/dx2 = 2y - sin x, d2/dxdy = 2x, d2/dydx = 2x, d2/dy2 = 0
        want[0] = sym_sub(sym_mul(sym_int(2), sym_ref(y)), sym_func1("sin", sym_ref(x)));
        want[1] = sym_mul(sym_int(2), sym_ref(x));
        want[2] = sym_mul(sym_int(2), sym_ref(x));
        want[3] = sym_int(0);
        for (int i = 0; i < 4; i++)
        {
            same(sym_arg(H, (size_t) i), want[i], "hessian entry");
            sym_free(want[i]);
        }
        sym_free(H);
        sym_free(g);
        sym_free(x);
        sym_free(y);
    }

    // ---- nested exp/log/tan ---------------------------------------------
    {
        Sym *x = sym_var("x");
        // log(exp(x) * tan(x)^2 + 1)
        Sym *inner = sym_add(sym_mul(sym_func1("exp", sym_ref(x)),
                                     sym_pow(sym_func1("tan", sym_ref(x)), sym_int(2))),
                             sym_int(1));
        Sym *h = sym_func1("log", inner);
        const char *v1[1] = { "x" };
        Sym *gl = sym_ad_grad(h, v1, 1, NULL);
        Sym *raw = sym_diff(h, "x");
        Sym *want = sym_simplify(raw);
        sym_free(raw);
        raw = sym_arg(gl, 0);
        Sym *got = sym_simplify(raw);
        same(got, want, "nested exp/log/tan gradient");
        sym_free(got);
        sym_free(want);
        sym_free(gl);
        sym_free(h);
        sym_free(x);
    }

    // ---- numeric lowering of the gradient -------------------------------
    {
        Sym *x = sym_var("x"), *y = sym_var("y");
        Sym *e = sym_add(sym_mul(sym_func1("exp", sym_ref(x)), sym_func1("sin", sym_ref(y))),
                         sym_mul(sym_ref(x), sym_ref(y)));
        const char *v2[2] = { "x", "y" };
        double vals[2] = { 0.3, 0.7 };
        bool ok = false;
        double fv = lower_eval(e, v2, vals, 2, &ok);
        ok_true(ok, "lower_eval ok");
        double want_f = exp(vals[0]) * sin(vals[1]) + vals[0] * vals[1];
        ok_true(fabs(fv - want_f) <= 1e-9, "lower_eval matches hand value");

        Sym **g = (Sym **) malloc(2 * sizeof(Sym *));
        Sym *gl = sym_ad_grad(e, v2, 2, g);
        ok_true(gl != NULL, "grad list for numeric check");
        double gx = lower_eval(g[0], v2, vals, 2, &ok);
        ok_true(ok, "lower grad x ok");
        double want_gx = exp(vals[0]) * sin(vals[1]) + vals[1];
        ok_true(fabs(gx - want_gx) <= 1e-9, "d/dx at point");
        double gy = lower_eval(g[1], v2, vals, 2, &ok);
        ok_true(ok, "lower grad y ok");
        double want_gy = exp(vals[0]) * cos(vals[1]) + vals[0];
        ok_true(fabs(gy - want_gy) <= 1e-9, "d/dy at point");
        for (int i = 0; i < 2; i++) sym_free(g[i]);
        free(g);
        sym_free(gl);
        sym_free(e);
        sym_free(x);
        sym_free(y);
    }

    // ---- lower_run against a hand value ---------------------------------
    {
        Sym *x = sym_var("x");
        Sym *q = sym_add(sym_pow(sym_ref(x), sym_int(2)),
                         sym_mul(sym_int(3), sym_ref(x)));
        const char *v1[1] = { "x" };
        Lowered *prog = lower_compile(q, v1, 1);
        ok_true(prog != NULL, "compile x^2+3x");
        double at[1] = { 2.0 };
        bool ok = false;
        double r = lower_run(prog, at, &ok);
        ok_true(ok && fabs(r - 10.0) <= 1e-12, "x^2+3x at 2 = 10");
        lower_free(prog);
        sym_free(q);
        sym_free(x);
    }

    // ---- error paths -----------------------------------------------------
    {
        Sym *x = sym_var("x"), *y = sym_var("y");
        const char *v1[1] = { "x" };
        // y is not in vars
        Sym *e = sym_add(sym_ref(x), sym_ref(y));
        Lowered *bad = lower_compile(e, v1, 1);
        ok_true(bad == NULL, "unknown variable refuses to compile");
        sym_free(e);

        // 1/x at x = 0
        Sym *inv = sym_div(sym_int(1), sym_ref(x));
        double zero[1] = { 0.0 };
        bool ok = true;
        double r = lower_eval(inv, v1, zero, 1, &ok);
        ok_true(!ok && isnan(r), "division by zero reports failure");
        sym_free(inv);

        // log(-1) is outside the real domain
        Sym *lg = sym_func1("log", sym_int(-1));
        ok = true;
        r = lower_eval(lg, v1, zero, 1, &ok);
        ok_true(!ok && isnan(r), "log(-1) reports failure");
        sym_free(lg);
        sym_free(x);
        sym_free(y);
    }

    printf(failures ? "\nAD: %d failures\n" : "\nAD: all checks passed\n", failures);
    return failures ? 1 : 0;
}
