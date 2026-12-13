#define _GNU_SOURCE
#include <sym/sym.h>
#include <algebra/algebra.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void expect(const Sym *s, const char *want, const char *what)
{
    char *got = sym_to_str(s);
    if (strcmp(got, want) != 0)
    {
        printf("FAIL %-38s got '%s' want '%s'\n", what, got, want);
        failures++;
    }
    free(got);
}

static void expect_true(bool cond, const char *what)
{
    if (!cond) { printf("FAIL %s\n", what); failures++; }
}

int main(void)
{
    // ---- exact rational arithmetic inside the symbolic engine ----
    Sym *a = sym_add(sym_rat(1, 3), sym_rat(1, 6));
    expect(a, "1/2", "1/3 + 1/6");

    Sym *d = sym_add(sym_rat(1, 10), sym_rat(2, 10));
    expect(d, "3/10", "0.1 + 0.2 exact");

    // ---- like term collection ----
    Sym *x = sym_var("x"), *y = sym_var("y");
    Sym *e = sym_add(sym_mul(sym_int(2), sym_ref(x)), sym_mul(sym_int(3), sym_ref(x)));
    expect(e, "5*x", "2x + 3x");

    // ---- power merging ----
    Sym *p = sym_mul(sym_ref(x), sym_ref(x));
    expect(p, "x^2", "x*x");
    Sym *q = sym_mul(sym_pow(sym_ref(x), sym_rat(1, 2)), sym_pow(sym_ref(x), sym_rat(1, 2)));
    expect(q, "x", "sqrt(x)*sqrt(x)");

    // ---- expansion ----
    Sym *sq = sym_pow(sym_add(sym_ref(x), sym_ref(y)), sym_int(2));
    Sym *ex = sym_expand(sq);
    expect(ex, "x^2 + y^2 + 2*x*y", "(x+y)^2 expanded");
    sym_free(sq);

    // ---- simplify to zero ----
    Sym *lhs = sym_pow(sym_add(sym_ref(x), sym_int(1)), sym_int(2));
    Sym *rhs = sym_add(sym_pow(sym_ref(x), sym_int(2)),
                       sym_add(sym_mul(sym_int(2), sym_ref(x)), sym_int(1)));
    Sym *zero = sym_simplify(sym_sub(lhs, rhs));
    expect(zero, "0", "(x+1)^2 - x^2-2x-1 = 0");
    sym_free(zero);

    // ---- cancellation ----
    Sym *frac = sym_div(sym_sub(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)), sym_add(sym_ref(x), sym_int(1)));
    Sym *cancel = sym_cancel(frac);
    expect(cancel, "-1 + x", "(x^2-1)/(x+1)");
    sym_free(cancel);

    // ---- factoring ----
    Sym *poly = sym_sub(sym_pow(sym_ref(x), sym_int(2)), sym_int(1));
    Sym *fact = sym_factor(poly);
    printf("  factor(x^2-1) = %s\n", (char *) (char *) ({ static char *t; t = sym_to_str(fact); t; }));
    Sym *expanded_back = sym_expand(fact);
    expect_true(sym_equal(expanded_back, poly), "factored form multiplies back");
    sym_free(expanded_back);
    sym_free(fact);

    // ---- differentiation ----
    Sym *f = sym_add(sym_pow(sym_ref(x), sym_int(3)), sym_func1("sin", sym_ref(x)));
    Sym *df = sym_diff(f, "x");
    expect(df, "cos(x) + 3*x^2", "d/dx(x^3 + sin x)");
    sym_free(df);
    sym_free(f);

    Sym *g = sym_func1("exp", sym_mul(sym_int(2), sym_ref(x)));
    Sym *dg = sym_diff(g, "x");
    expect(dg, "2*exp(2*x)", "d/dx exp(2x)");
    sym_free(dg);
    sym_free(g);

    // ---- exponential identities ----
    Sym *ee = sym_mul(sym_func1("exp", sym_ref(x)), sym_func1("exp", sym_neg(sym_ref(x))));
    Sym *es = sym_simplify(ee);
    expect(es, "1", "exp(x)*exp(-x) = 1");
    sym_free(es);

    // ---- trig identity ----
    Sym *tr = sym_add(sym_pow(sym_func1("sin", sym_ref(x)), sym_int(2)),
                      sym_pow(sym_func1("cos", sym_ref(x)), sym_int(2)));
    Sym *trs = sym_simplify(tr);
    expect(trs, "1", "sin^2 + cos^2 = 1");
    sym_free(trs);

    // ---- polynomial bridge ----
    bool ok = false;
    Sym *up = sym_add(sym_pow(sym_ref(x), sym_int(2)), sym_mul(sym_int(3), sym_ref(x)));
    QPoly *qp = sym_to_qpoly(up, "x", &ok);
    expect_true(ok && qp && qp->deg == 2, "sym -> QPoly x^2+3x");
    if (qp)
    {
        Sym *back = qpoly_to_sym(qp, "x");
        expect(back, "x^2 + 3*x", "QPoly -> sym");
        sym_free(back);
        qp_free(qp);
    }
    sym_free(up);

    // ---- multivariate polynomial + Groebner ----
    const char vars[2][32] = { "x", "y" };
    MPoly *f1 = mp_zero(2, vars, MONO_LEX);
    uint32_t e20[16] = {2, 0}, e02[16] = {0, 2}, e00[16] = {0, 0};
    BigRat *one = bq_from_i64(1, 1), *mone = bq_from_i64(-1, 1);
    mp_add_term(f1, one, e20);
    mp_add_term(f1, one, e02);
    mp_add_term(f1, mone, e00);
    mp_normalize(f1);

    MPoly *f2 = mp_zero(2, vars, MONO_LEX);
    uint32_t e10[16] = {1, 0}, e01[16] = {0, 1};
    mp_add_term(f2, one, e10);
    mp_add_term(f2, mone, e01);
    mp_normalize(f2);

    MPolyList *gens = mp_list_new();
    mp_list_push(gens, f1);
    mp_list_push(gens, f2);
    MPolyList *gb = groebner_basis(gens);
    expect_true(gb->count == 2, "Groebner basis of {x^2+y^2=1, x=y} has 2 elements");
    for (size_t i = 0; i < gb->count; i++)
        printf("  GB[%zu] = %s\n", i, (char *) ({ static char *t; t = mp_to_str(gb->polys[i]); t; }));

    // y^2 - 1/2 must be in the basis
    bool found = false;
    for (size_t i = 0; i < gb->count; i++)
    {
        bool uni = false;
        QPoly *qpy = mp_to_qpoly(gb->polys[i], 1, &uni);
        if (uni && qpy && qpy->deg == 2)
        {
            BigRat *c0 = qpy->coeffs[0];
            BigRat *want = bq_from_i64(-1, 2);
            if (bq_cmp(c0, want) == 0) found = true;
            bq_free(want);
        }
        if (qpy) qp_free(qpy);
    }
    expect_true(found, "Groebner yields y^2 - 1/2");

    // Ideal membership: x^2 - y^2 reduces to zero.
    MPoly *m = mp_zero(2, vars, MONO_LEX);
    mp_add_term(m, one, e20);
    mp_add_term(m, mone, e02);
    mp_normalize(m);
    MPoly *nf = NULL;
    mp_divmod(m, gb->polys, gb->count, NULL, &nf);
    expect_true(nf->count == 0, "x^2-y^2 is in the ideal");
    mp_free(nf);
    mp_free(m);

    mp_list_free(gb);
    mp_list_free(gens);
    bq_free(one); bq_free(mone);

    // ---- rational roots ----
    BigRat *c[3] = { bq_from_i64(-2, 1), bq_from_i64(-1, 1), bq_from_i64(1, 1) }; // x^2 - x - 2
    QPoly *rp = qp_from_coeffs(c, 3);
    size_t nr = 0;
    BigRat **roots = qpoly_rational_roots(rp, &nr);
    expect_true(nr == 2, "x^2-x-2 has two rational roots");
    qp_free(rp);

    // ---- substitution ----
    Sym *sub = sym_substitute(sym_pow(sym_ref(x), sym_int(2)), "x", sym_int(4));
    expect(sub, "16", "x^2[x:=4]");
    sym_free(sub);

    // ---- limit ----
    Sym *lim = sym_limit(sym_div(sym_sub(sym_pow(sym_ref(x), sym_int(2)), sym_int(1)),
                                 sym_sub(sym_ref(x), sym_int(1))), "x", sym_int(1));
    expect(lim, "2", "lim x->1 (x^2-1)/(x-1) = 2");
    sym_free(lim);

    sym_free(x); sym_free(y);

    printf(failures ? "\nSYM: %d failures\n" : "\nSYM: all checks passed\n", failures);
    return failures ? 1 : 0;
}
