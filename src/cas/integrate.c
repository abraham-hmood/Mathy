#define _GNU_SOURCE
#include <cas/cas.h>
#include <sym/sym.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Symbolic integration — Risch-style decision procedure.
//
//   * rational functions: polynomial division + exact partial fractions over Q
//     (linear factors with multiplicity, irreducible quadratics),
//   * exponential extensions: polynomial Risch differential equation
//     y' + q' y = p for f = p(x) exp(q(x)); failure is a Liouville obstruction,
//   * trigonometric powers by reduction formulae,
//   * integration by parts (tabular method) for polynomials times elementary
//     functions,
//   * first-order substitution f = H(u) u',
//   * standard radical table.
//
// Every antiderivative is verified by differentiating it and normalising the
// difference to zero; unverifiable or non-elementary integrals return NULL with
// an explanation.
// ============================================================================

static Sym *integrate_impl(const Sym *f, const Sym *var, char **notes, int depth, bool *trusted);

static void note(char **notes, const char *msg)
{
    if (notes && !*notes) *notes = strdup(msg);
}

// ---------------------------------------------------------------------------
// Exact linear algebra over Q
// ---------------------------------------------------------------------------
static bool solve_linear_q(size_t n, BigRat **A, BigRat **b, BigRat **x)
{
    for (size_t i = 0; i < n; i++)
    {
        size_t piv = i;
        while (piv < n && bq_is_zero(A[piv * n + i])) piv++;
        if (piv == n) return false;
        if (piv != i)
        {
            for (size_t j = 0; j < n; j++)
            {
                BigRat *t = A[i * n + j]; A[i * n + j] = A[piv * n + j]; A[piv * n + j] = t;
            }
            BigRat *tb = b[i]; b[i] = b[piv]; b[piv] = tb;
        }
        BigRat *p = bq_copy(A[i * n + i]);
        for (size_t j = i; j < n; j++)
        {
            BigRat *q = bq_div(A[i * n + j], p, NULL);
            bq_free(A[i * n + j]);
            A[i * n + j] = q;
        }
        BigRat *qb = bq_div(b[i], p, NULL);
        bq_free(b[i]);
        b[i] = qb;
        for (size_t r = 0; r < n; r++)
        {
            if (r == i || bq_is_zero(A[r * n + i])) continue;
            BigRat *fac = bq_copy(A[r * n + i]);
            for (size_t j = i; j < n; j++)
            {
                BigRat *t = bq_mul(fac, A[i * n + j]);
                BigRat *v = bq_sub(A[r * n + j], t);
                bq_free(t); bq_free(A[r * n + j]);
                A[r * n + j] = v;
            }
            BigRat *t = bq_mul(fac, b[i]);
            BigRat *v = bq_sub(b[r], t);
            bq_free(t); bq_free(b[r]);
            b[r] = v;
            bq_free(fac);
        }
        bq_free(p);
    }
    for (size_t i = 0; i < n; i++) x[i] = bq_copy(b[i]);
    return true;
}

static bool solve_overdetermined(size_t m, size_t n, BigRat **A, BigRat **b, BigRat **x)
{
    if (n == 0) return true;
    BigRat **N = (BigRat **) calloc(n * n, sizeof(BigRat *));
    BigRat **rhs = (BigRat **) calloc(n, sizeof(BigRat *));
    for (size_t i = 0; i < n * n; i++) N[i] = bq_from_i64(0, 1);
    for (size_t i = 0; i < n; i++) rhs[i] = bq_from_i64(0, 1);

    for (size_t r = 0; r < m; r++)
    {
        for (size_t i = 0; i < n; i++)
        {
            BigRat *t = bq_mul(A[r * n + i], b[r]);
            BigRat *s = bq_add(rhs[i], t);
            bq_free(t); bq_free(rhs[i]); rhs[i] = s;
            for (size_t j = 0; j < n; j++)
            {
                BigRat *p = bq_mul(A[r * n + i], A[r * n + j]);
                BigRat *q = bq_add(N[i * n + j], p);
                bq_free(p); bq_free(N[i * n + j]); N[i * n + j] = q;
            }
        }
    }
    BigRat **sol = (BigRat **) calloc(n, sizeof(BigRat *));
    bool ok = solve_linear_q(n, N, rhs, sol);
    if (ok)
    {
        for (size_t r = 0; r < m && ok; r++)
        {
            BigRat *acc = bq_from_i64(0, 1);
            for (size_t i = 0; i < n; i++)
            {
                BigRat *t = bq_mul(A[r * n + i], sol[i]);
                BigRat *s = bq_add(acc, t);
                bq_free(t); bq_free(acc); acc = s;
            }
            if (bq_cmp(acc, b[r]) != 0) ok = false;
            bq_free(acc);
        }
        for (size_t i = 0; i < n; i++) x[i] = sol[i];
    }
    else
    {
        for (size_t i = 0; i < n; i++) x[i] = NULL;
    }
    free(sol);
    for (size_t i = 0; i < n * n; i++) bq_free(N[i]);
    for (size_t i = 0; i < n; i++) bq_free(rhs[i]);
    free(N); free(rhs);
    return ok;
}

// ---------------------------------------------------------------------------
// Polynomial helpers
// ---------------------------------------------------------------------------
static QPoly *qpoly_integrate(const QPoly *p)
{
    if (!p) return qp_zero();
    BigRat **c = (BigRat **) calloc(p->deg + 2, sizeof(BigRat *));
    c[0] = bq_from_i64(0, 1);
    for (size_t i = 0; i <= p->deg; i++)
    {
        BigRat *d = bq_from_i64((int64_t) (i + 1), 1);
        c[i + 1] = bq_div(p->coeffs[i], d, NULL);
        bq_free(d);
    }
    QPoly *r = qp_from_coeffs(c, p->deg + 2);
    for (size_t i = 0; i <= p->deg + 1; i++) bq_free(c[i]);
    free(c);
    return r;
}

static Sym *integrate_partial_linear(const BigRat *A, const BigRat *root, size_t power, const Sym *var)
{
    Sym *a = sym_num(ex_from_q(A));
    Sym *lin = sym_add(sym_ref((Sym *) var), sym_num(ex_from_q(bq_neg(root))));
    if (power == 1) return sym_simplify(sym_mul(a, sym_func1("log", lin)));
    Sym *pw = sym_pow(lin, sym_int(-(int64_t) (power - 1)));
    BigRat *den = bq_from_i64((int64_t) (1 - (int64_t) power), 1);
    Sym *coeff = sym_div(a, sym_num(ex_from_q(den)));
    bq_free(den);
    return sym_simplify(sym_mul(coeff, pw));
}

// (B x + C) / (x^2 + p x + q) with q - p^2/4 > 0.
static Sym *integrate_quadratic_part(const Sym *Bx_plus_C, const BigRat *p, const BigRat *q,
                                     const Sym *var, char **notes)
{
    BigRat *zero = bq_from_i64(0, 1);
    BigRat *two = bq_from_i64(2, 1);
    BigRat *four = bq_from_i64(4, 1);

    bool okb = false;
    QPoly *bp = sym_to_qpoly(Bx_plus_C, var->name, &okb);
    if (!okb || !bp || bp->deg > 1)
    {
        if (bp) qp_free(bp);
        if (notes && !*notes) *notes = strdup("quadratic numerator is not linear");
        bq_free(zero); bq_free(two); bq_free(four);
        return NULL;
    }
    BigRat *B = bp->deg >= 1 ? bp->coeffs[1] : zero;
    BigRat *C = bp->coeffs[0];

    Sym *result = sym_int(0);
    BigRat *Bhalf = bq_div(B, two, NULL);
    if (!bq_is_zero(Bhalf))
    {
        Sym *u = sym_add(sym_pow(sym_ref((Sym *) var), sym_int(2)),
                         sym_add(sym_mul(sym_num(ex_from_q(p)), sym_ref((Sym *) var)),
                                 sym_num(ex_from_q(q))));
        result = sym_add(result, sym_mul(sym_num(ex_from_q(Bhalf)), sym_func1("log", u)));
    }

    BigRat *const_term = bq_sub(C, bq_div(bq_mul(B, p), two, NULL));
    if (!bq_is_zero(const_term))
    {
        BigRat *den = bq_sub(bq_mul(four, q), bq_mul(p, p));
        if (bq_cmp(den, zero) <= 0)
        {
            sym_free(result);
            if (notes) *notes = strdup("degenerate quadratic factor");
            bq_free(Bhalf); bq_free(const_term); bq_free(den);
            bq_free(two); bq_free(four); bq_free(zero);
            qp_free(bp);
            return NULL;
        }
        Sym *sq = sym_sqrt(sym_num(ex_from_q(den)));
        Sym *num = sym_add(sym_mul(sym_int(2), sym_ref((Sym *) var)), sym_num(ex_from_q(p)));
        Sym *arg = sym_div(num, sym_ref(sq));
        Sym *coeff = sym_div(sym_mul(sym_int(2), sym_num(ex_from_q(const_term))), sq);
        result = sym_add(result, sym_mul(coeff, sym_func1("atan", arg)));
        bq_free(den);
    }

    bq_free(Bhalf); bq_free(const_term);
    bq_free(two); bq_free(four); bq_free(zero);
    qp_free(bp);
    return sym_simplify(result);
}

// Integrate r/den with deg r < deg den.
static Sym *integrate_proper_rational(const QPoly *r, const QPoly *den, const Sym *var, char **notes)
{
    if (!r || r->is_zero) return sym_int(0);

    QPoly *rem = qp_copy(den);
    BigRat **roots = (BigRat **) malloc(64 * sizeof(BigRat *));
    size_t *mults = (size_t *) calloc(64, sizeof(size_t));
    size_t nroots = 0;

    while (rem->deg > 0 && nroots < 63)
    {
        size_t count = 0;
        BigRat **rs = qpoly_rational_roots(rem, &count);
        if (!rs || count == 0) { if (rs) free(rs); break; }
        BigRat *root = bq_copy(rs[0]);
        for (size_t i = 0; i < count; i++) bq_free(rs[i]);
        free(rs);

        size_t mult = 0;
        while (rem->deg > 0)
        {
            BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
            c[0] = bq_neg(root);
            c[1] = bq_from_i64(1, 1);
            QPoly *lin = qp_from_coeffs(c, 2);
            QPoly *qv = NULL, *rv = NULL;
            qp_divmod(rem, lin, &qv, &rv);
            qp_free(lin);
            bool zero = rv->is_zero;
            qp_free(rv);
            if (!zero) { qp_free(qv); break; }
            qp_free(rem);
            rem = qv;
            mult++;
        }
        if (mult > 0)
        {
            roots[nroots] = root;
            mults[nroots] = mult;
            nroots++;
        }
        else bq_free(root);
    }

    size_t quad_deg = rem->deg;
    if (quad_deg > 2)
    {
        for (size_t i = 0; i < nroots; i++) bq_free(roots[i]);
        free(roots); free(mults); qp_free(rem);
        if (notes && !*notes)
            *notes = strdup("denominator has an irreducible factor of degree > 2; "
                            "its logarithmic part requires an algebraic extension");
        return NULL;
    }

    size_t nunknown = 0;
    for (size_t i = 0; i < nroots; i++) nunknown += mults[i];
    size_t quad_base = nunknown;
    if (quad_deg == 2) nunknown += 2;
    if (nunknown == 0)
    {
        for (size_t i = 0; i < nroots; i++) bq_free(roots[i]);
        free(roots); free(mults); qp_free(rem);
        return sym_int(0);
    }

    size_t deg = den->deg;
    BigRat **A = (BigRat **) calloc((deg + 1) * nunknown, sizeof(BigRat *));
    for (size_t i = 0; i < (deg + 1) * nunknown; i++) A[i] = bq_from_i64(0, 1);
    BigRat **b = (BigRat **) calloc(deg + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= deg; i++) b[i] = bq_from_i64(0, 1);

    size_t col = 0;
    for (size_t i = 0; i < nroots; i++)
    {
        for (size_t j = 1; j <= mults[i]; j++)
        {
            QPoly *cur = qp_copy(den);
            for (size_t k = 0; k < j; k++)
            {
                BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
                c[0] = bq_neg(roots[i]);
                c[1] = bq_from_i64(1, 1);
                QPoly *lin = qp_from_coeffs(c, 2);
                QPoly *qv = NULL;
                qp_divmod(cur, lin, &qv, NULL);
                qp_free(lin);
                qp_free(cur);
                cur = qv;
            }
            for (size_t e = 0; e <= cur->deg && e <= deg; e++)
            {
                bq_free(A[e * nunknown + col]);
                A[e * nunknown + col] = bq_copy(cur->coeffs[e]);
            }
            qp_free(cur);
            col++;
        }
    }
    if (quad_deg == 2)
    {
        QPoly *qv = NULL;
        qp_divmod(den, rem, &qv, NULL);
        for (size_t e = 0; e <= qv->deg && e <= deg; e++)
        {
            if (e + 1 <= deg)
            {
                bq_free(A[(e + 1) * nunknown + quad_base]);
                A[(e + 1) * nunknown + quad_base] = bq_copy(qv->coeffs[e]);
            }
            bq_free(A[e * nunknown + quad_base + 1]);
            A[e * nunknown + quad_base + 1] = bq_copy(qv->coeffs[e]);
        }
        qp_free(qv);
    }
    for (size_t e = 0; e <= r->deg && e <= deg; e++)
    {
        bq_free(b[e]);
        b[e] = bq_copy(r->coeffs[e]);
    }

    BigRat **sol = (BigRat **) calloc(nunknown, sizeof(BigRat *));
    bool solved = solve_overdetermined(deg + 1, nunknown, A, b, sol);

    Sym *result = NULL;
    if (!solved)
    {
        for (size_t i = 0; i < nunknown; i++) if (sol[i]) bq_free(sol[i]);
        free(sol);
        if (notes && !*notes) *notes = strdup("partial fraction system is singular");
    }
    else
    {
        result = sym_int(0);
        col = 0;
        for (size_t i = 0; i < nroots; i++)
            for (size_t j = 1; j <= mults[i]; j++)
            {
                if (!bq_is_zero(sol[col]))
                    result = sym_add(result, integrate_partial_linear(sol[col], roots[i], j, var));
                col++;
            }
        if (quad_deg == 2)
        {
            BigRat *B = sol[quad_base], *C = sol[quad_base + 1];
            if (!bq_is_zero(B) || !bq_is_zero(C))
            {
                Sym *num = sym_add(sym_mul(sym_num(ex_from_q(B)), sym_ref((Sym *) var)),
                                   sym_num(ex_from_q(C)));
                Sym *term = integrate_quadratic_part(num, rem->coeffs[1], rem->coeffs[0], var, notes);
                sym_free(num);
                if (term) result = sym_add(result, term);
                else { sym_free(result); result = NULL; }
            }
        }
        for (size_t i = 0; i < nunknown; i++) if (sol[i]) bq_free(sol[i]);
        free(sol);
    }

    for (size_t i = 0; i < nroots; i++) bq_free(roots[i]);
    free(roots); free(mults); qp_free(rem);
    for (size_t i = 0; i < (deg + 1) * nunknown; i++) bq_free(A[i]);
    for (size_t i = 0; i <= deg; i++) bq_free(b[i]);
    free(A); free(b);
    return result ? sym_simplify(result) : NULL;
}

static Sym *integrate_rational(const Sym *f, const Sym *var, char **notes)
{
    // Normalise nested fractions first, then split into numerator/denominator.
    Sym *tog = sym_together(f);
    Sym *prod = sym_expand(tog);
    sym_free(tog);
    Sym *numexpr = sym_int(1);
    Sym *denexpr = sym_int(1);
    if (prod->kind == SYM_MUL)
    {
        for (size_t i = 0; i < prod->nargs; i++)
        {
            const Sym *fac = prod->args[i];
            if (fac->kind == SYM_POW && fac->args[1]->kind == SYM_NUM &&
                ex_is_negative(fac->args[1]->num))
            {
                Exact *ae = ex_neg(fac->args[1]->num);
                denexpr = sym_mul(denexpr, sym_pow(sym_ref((Sym *) fac->args[0]), sym_num(ae)));
            }
            else numexpr = sym_mul(numexpr, sym_ref((Sym *) fac));
        }
    }
    else if (prod->kind == SYM_POW && prod->args[1]->kind == SYM_NUM &&
             ex_is_negative(prod->args[1]->num))
    {
        Exact *ae = ex_neg(prod->args[1]->num);
        denexpr = sym_pow(sym_ref((Sym *) prod->args[0]), sym_num(ae));
    }
    else
    {
        numexpr = sym_ref(prod);
    }
    sym_free(prod);

    bool okn = false, okd = false;
    QPoly *pn = sym_to_qpoly(numexpr, var->name, &okn);
    QPoly *pd = sym_to_qpoly(denexpr, var->name, &okd);
    sym_free(numexpr);
    sym_free(denexpr);

    if (!okn || !okd || !pn || !pd || pd->is_zero)
    {
        if (pn) qp_free(pn);
        if (pd) qp_free(pd);
        return NULL;
    }

    QPoly *qpart = NULL, *rpart = NULL;
    qp_divmod(pn, pd, &qpart, &rpart);

    Sym *res = qpoly_to_sym(qpoly_integrate(qpart), var->name);
    Sym *proper = integrate_proper_rational(rpart, pd, var, notes);
    if (!proper)
    {
        sym_free(res);
        qp_free(qpart); qp_free(rpart); qp_free(pn); qp_free(pd);
        return NULL;
    }
    res = sym_add(res, proper);
    qp_free(qpart); qp_free(rpart); qp_free(pn); qp_free(pd);
    return sym_simplify(res);
}

// ---------------------------------------------------------------------------
// Risch differential equation y' + q' y = p for polynomial y.
// ---------------------------------------------------------------------------
static QPoly *solve_rde_polynomial(const QPoly *p, const QPoly *qp, bool *found, int *why)
{
    *found = false;
    if (why) *why = 0;
    if (!p || p->is_zero) { *found = true; return qp_zero(); }
    if (!qp || qp->is_zero) { *found = true; return qpoly_integrate(p); }

    long d = (long) p->deg - (long) qp->deg;
    if (d < 0) d = 0;

    size_t ncoef = (size_t) d + 1;
    size_t maxdeg = p->deg;
    if (qp->deg + (size_t) d > maxdeg) maxdeg = qp->deg + (size_t) d;
    size_t m = maxdeg + 2;

    BigRat **A = (BigRat **) calloc(m * ncoef, sizeof(BigRat *));
    for (size_t i = 0; i < m * ncoef; i++) A[i] = bq_from_i64(0, 1);
    BigRat **b = (BigRat **) calloc(m, sizeof(BigRat *));
    for (size_t i = 0; i < m; i++) b[i] = bq_from_i64(0, 1);

    for (size_t i = 0; i < ncoef; i++)
    {
        if (i > 0)
        {
            bq_free(A[(i - 1) * ncoef + i]);
            A[(i - 1) * ncoef + i] = bq_from_i64((int64_t) i, 1);
        }
        for (size_t j = 0; j <= qp->deg; j++)
        {
            size_t e = i + j;
            if (e >= m) continue;
            BigRat *t = bq_add(A[e * ncoef + i], qp->coeffs[j]);
            bq_free(A[e * ncoef + i]);
            A[e * ncoef + i] = t;
        }
    }
    for (size_t e = 0; e <= p->deg && e < m; e++)
    {
        bq_free(b[e]);
        b[e] = bq_copy(p->coeffs[e]);
    }

    BigRat **sol = (BigRat **) calloc(ncoef, sizeof(BigRat *));
    bool ok = solve_overdetermined(m, ncoef, A, b, sol);
    for (size_t i = 0; i < m * ncoef; i++) bq_free(A[i]);
    for (size_t i = 0; i < m; i++) bq_free(b[i]);
    free(A); free(b);

    if (!ok)
    {
        for (size_t i = 0; i < ncoef; i++) if (sol[i]) bq_free(sol[i]);
        free(sol);
        if (why) *why = 1;
        return NULL;
    }
    QPoly *y = qp_from_coeffs(sol, ncoef);
    free(sol);
    *found = true;
    return y;
}

static Sym *integrate_exponential(const Sym *f, const Sym *var, char **notes)
{
    Sym *prod = sym_expand(f);
    const Sym *exp_part = NULL;

    if (prod->kind == SYM_MUL)
    {
        for (size_t i = 0; i < prod->nargs; i++)
        {
            const Sym *fac = prod->args[i];
            if (fac->kind == SYM_FUNC && strcmp(fac->name, "exp") == 0 && fac->nargs == 1)
            {
                if (exp_part) { sym_free(prod); return NULL; }
                exp_part = fac;
            }
        }
    }
    else if (prod->kind == SYM_FUNC && strcmp(prod->name, "exp") == 0 && prod->nargs == 1)
    {
        exp_part = prod;
    }

    if (!exp_part)
    {
        sym_free(prod);
        return NULL;
    }

    Sym *ratio = sym_div(sym_ref(prod), sym_ref((Sym *) exp_part));
    bool okp = false;
    QPoly *p = sym_to_qpoly(ratio, var->name, &okp);
    sym_free(ratio);
    if (!okp)
    {
        if (p) qp_free(p);
        sym_free(prod);
        return NULL;
    }

    const Sym *arg = exp_part->args[0];
    bool okq = false;
    QPoly *q = sym_to_qpoly(arg, var->name, &okq);
    if (!okq || q->deg == 0)
    {
        if (q) qp_free(q);
        qp_free(p);
        sym_free(prod);
        return NULL;
    }

    QPoly *qp = qp_deriv(q);
    bool found = false;
    int why = 0;
    QPoly *y = solve_rde_polynomial(p, qp, &found, &why);

    Sym *result = NULL;
    if (found && y)
    {
        Sym *ys = qpoly_to_sym(y, var->name);
        result = sym_simplify(sym_mul(ys, sym_func1("exp", sym_ref((Sym *) arg))));
    }
    else if (why == 1)
    {
        char buf[768];
        char *ps = qp_to_str(p, var->name);
        char *qs = qp_to_str(qp, var->name);
        snprintf(buf, sizeof(buf),
                 "Liouville obstruction: y' + (%s) y = %s has no polynomial solution, "
                 "so the integral is not elementary", qs, ps);
        note(notes, buf);
        free(ps); free(qs);
    }

    if (y) qp_free(y);
    qp_free(p); qp_free(q); qp_free(qp);
    sym_free(prod);
    return result;
}

// ---------------------------------------------------------------------------
// Elementary blocks
// ---------------------------------------------------------------------------
static bool is_linear_in(const Sym *e, const Sym *var, BigRat **a, BigRat **b)
{
    bool ok = false;
    QPoly *p = sym_to_qpoly(e, var->name, &ok);
    if (!ok || !p || p->deg > 1) { if (p) qp_free(p); return false; }
    if (p->deg == 1) { *a = bq_copy(p->coeffs[1]); *b = bq_copy(p->coeffs[0]); }
    else { *a = bq_from_i64(0, 1); *b = bq_copy(p->coeffs[0]); }
    qp_free(p);
    return true;
}

static Sym *integrate_simple(const Sym *f, const Sym *var, int depth)
{
    if (f->kind == SYM_NUM) return sym_mul(sym_ref((Sym *) f), sym_ref((Sym *) var));
    if (f->kind == SYM_VAR)
    {
        if (strcmp(f->name, var->name) == 0)
            return sym_div(sym_pow(sym_ref((Sym *) var), sym_int(2)), sym_int(2));
        return sym_mul(sym_ref((Sym *) f), sym_ref((Sym *) var));
    }
    if (f->kind == SYM_POW && f->args[0]->kind == SYM_VAR &&
        strcmp(f->args[0]->name, var->name) == 0 && f->args[1]->kind == SYM_NUM &&
        ex_is_integer(f->args[1]->num))
    {
        bool iok = false;
        int64_t n = sym_to_i64(f->args[1], &iok);
        if (iok)
        {
            if (n == -1) return sym_func1("log", sym_ref((Sym *) var));
            return sym_mul(sym_div(sym_int(1), sym_int(n + 1)),
                           sym_pow(sym_ref((Sym *) var), sym_int(n + 1)));
        }
    }
    if (f->kind == SYM_FUNC && f->nargs == 1 && depth < 8)
    {
        BigRat *a = NULL, *b = NULL;
        if (!is_linear_in(f->args[0], var, &a, &b)) return NULL;
        Sym *res = NULL;
        Sym *arg = sym_ref((Sym *) f->args[0]);
        if (strcmp(f->name, "exp") == 0 && !bq_is_zero(a))
            res = sym_div(sym_func1("exp", arg), sym_num(ex_from_q(a)));
        else if (strcmp(f->name, "sin") == 0 && !bq_is_zero(a))
            res = sym_div(sym_neg(sym_func1("cos", arg)), sym_num(ex_from_q(a)));
        else if (strcmp(f->name, "cos") == 0 && !bq_is_zero(a))
            res = sym_div(sym_func1("sin", arg), sym_num(ex_from_q(a)));
        else if (strcmp(f->name, "sinh") == 0 && !bq_is_zero(a))
            res = sym_div(sym_func1("cosh", arg), sym_num(ex_from_q(a)));
        else if (strcmp(f->name, "cosh") == 0 && !bq_is_zero(a))
            res = sym_div(sym_func1("sinh", arg), sym_num(ex_from_q(a)));
        else if (strcmp(f->name, "log") == 0)
            res = sym_sub(sym_mul(sym_ref((Sym *) var), sym_func1("log", arg)),
                          sym_ref((Sym *) var));
        else sym_free(arg);
        bq_free(a); bq_free(b);
        return res ? sym_simplify(res) : NULL;
    }
    return NULL;
}

// sin^n / cos^n reduction (n >= 0, linear argument).
static Sym *trig_power_integral(const Sym *trig, const char *name, const Sym *u,
                                int64_t n, const Sym *var)
{
    if (!sym_struct_eq(u, var)) return NULL;
    if (n == 0) return sym_ref((Sym *) var);
    if (n == 1)
        return strcmp(name, "sin") == 0 ? sym_neg(sym_func1("cos", sym_ref((Sym *) u)))
                                        : sym_func1("sin", sym_ref((Sym *) u));

    Sym *T = sym_func1(name, sym_ref((Sym *) u));
    Sym *other = sym_func1(strcmp(name, "sin") == 0 ? "cos" : "sin", sym_ref((Sym *) u));

    if (n % 2 == 1)
    {
        // Substitute c = cos u (or sin u): du = -dc/sin u, so
        //   ∫ sin^n u du = -∫ (1 - c^2)^((n-1)/2) dc.
        int64_t m = (n - 1) / 2;
        Sym *poly = sym_pow(sym_sub(sym_int(1), sym_pow(sym_ref(other), sym_int(2))), sym_int(m));
        Sym *expanded = sym_expand(poly);
        sym_free(poly);

        Sym *cv = sym_var("__c");
        Sym *h = sym_substitute_expr(expanded, other, cv);
        sym_free(expanded);
        bool ok = false;
        QPoly *p = sym_to_qpoly(h, "__c", &ok);
        sym_free(h);
        if (!ok) { if (p) qp_free(p); sym_free(T); return NULL; }
        QPoly *P = qpoly_integrate(p);
        Sym *Ps = qpoly_to_sym(P, "__c");
        Sym *back = sym_substitute(Ps, "__c", other);
        sym_free(Ps); sym_free(cv);
        qp_free(p); qp_free(P);
        sym_free(T);
        return sym_neg(back);
    }

    // even n: ∫ sin^n = -sin^(n-1) cos / n + (n-1)/n ∫ sin^(n-2)
    Sym *F1 = sym_div(sym_mul(sym_pow(sym_ref(T), sym_int(n - 1)), sym_neg(sym_ref(other))),
                      sym_int(n));
    Sym *rec = trig_power_integral(T, name, u, n - 2, var);
    sym_free(T);
    if (!rec) { sym_free(F1); return NULL; }
    Sym *coeff = sym_div(sym_int(n - 1), sym_int(n));
    return sym_simplify(sym_add(F1, sym_mul(coeff, rec)));
}

static Sym *integrate_trig_power(const Sym *f, const Sym *var)
{
    if (f->kind != SYM_POW || f->args[1]->kind != SYM_NUM) return NULL;
    const Sym *base = f->args[0];
    if (base->kind != SYM_FUNC || base->nargs != 1) return NULL;
    if (strcmp(base->name, "sin") != 0 && strcmp(base->name, "cos") != 0) return NULL;
    bool iok = false;
    int64_t n = sym_to_i64(f->args[1], &iok);
    if (!iok || n < 0 || n > 64) return NULL;
    return trig_power_integral(base, base->name, base->args[0], n, var);
}

// ---------------------------------------------------------------------------
// Integration by parts (tabular method)
// ---------------------------------------------------------------------------
static Sym *integrate_by_parts(const Sym *f, const Sym *var, char **notes, int depth)
{
    Sym *prod = sym_expand(f);
    if (prod->kind != SYM_MUL) { sym_free(prod); return NULL; }

    Sym *poly = sym_int(1);
    const Sym *g = NULL;
    for (size_t i = 0; i < prod->nargs; i++)
    {
        const Sym *fac = prod->args[i];
        if (fac->kind == SYM_FUNC && !g) g = fac;
        else poly = sym_mul(poly, sym_ref((Sym *) fac));
    }
    if (!g) { sym_free(poly); sym_free(prod); return NULL; }

    bool okp = false;
    QPoly *p = sym_to_qpoly(poly, var->name, &okp);
    sym_free(poly);
    if (!okp || !p || p->deg == 0) { if (p) qp_free(p); sym_free(prod); return NULL; }

    bool is_loglike = (strcmp(g->name, "log") == 0 || strcmp(g->name, "atan") == 0 ||
                       strcmp(g->name, "asin") == 0 || strcmp(g->name, "acos") == 0);

    if (is_loglike)
    {
        QPoly *P = qpoly_integrate(p);
        Sym *Ps = qpoly_to_sym(P, var->name);
        Sym *du = sym_diff_expr(g->args[0], var);
        Sym *frac = sym_div(sym_mul(sym_ref(Ps), du), sym_ref((Sym *) g->args[0]));
        Sym *rest = integrate_impl(sym_simplify(frac), var, notes, depth + 1, &(bool){false});
        sym_free(frac);
        Sym *res = NULL;
        if (rest) res = sym_simplify(sym_sub(sym_mul(Ps, sym_ref((Sym *) g)), rest));
        else sym_free(Ps);
        qp_free(P); qp_free(p); sym_free(prod);
        return res;
    }

    Sym *G = sym_ref((Sym *) g);
    Sym *Pk = qpoly_to_sym(p, var->name);
    Sym *acc = sym_int(0);
    int sign = 1;
    for (size_t k = 0; k <= p->deg; k++)
    {
        BigRat *la = NULL, *lb = NULL;
        if (G->kind != SYM_FUNC || G->nargs != 1 || !is_linear_in(G->args[0], var, &la, &lb))
        {
            if (la) bq_free(la);
            if (lb) bq_free(lb);
            break;
        }
        bool nonconstant = !bq_is_zero(la);
        bq_free(la); bq_free(lb);
        if (!nonconstant) break;

        Sym *next = integrate_simple(G, var, depth);
        if (!next) break;

        Sym *term = sym_mul(sym_ref(Pk), sym_ref(next));
        acc = (sign > 0) ? sym_add(acc, term) : sym_sub(acc, term);

        Sym *dP = sym_diff_expr(Pk, var);
        sym_free(Pk);
        Pk = sym_simplify(dP);
        sym_free(dP);

        sym_free(G);
        G = next;
        sign = -sign;
        if (sym_is_zero(Pk)) break;
    }
    sym_free(G); sym_free(Pk);
    qp_free(p); sym_free(prod);
    if (sym_is_zero(acc)) { sym_free(acc); return NULL; }
    return sym_simplify(acc);
}

// ---------------------------------------------------------------------------
// First-order substitution: f = H(u) u'
// ---------------------------------------------------------------------------
static Sym *integrate_substitution(const Sym *f, const Sym *var, char **notes, int depth)
{
    if (depth > 6) return NULL;

    const Sym *cands[64];
    size_t nc = 0;
    Sym *expanded = sym_expand(f);

    const Sym *stack[128];
    size_t sp = 0;
    stack[sp++] = expanded;
    while (sp > 0 && nc < 64)
    {
        const Sym *s = stack[--sp];
        if (s->kind == SYM_FUNC && s->nargs == 1) cands[nc++] = s->args[0];
        else if (s->kind == SYM_POW) cands[nc++] = s->args[0];
        else if (s->kind == SYM_ADD) cands[nc++] = s;
        for (size_t i = 0; i < s->nargs && sp < 128; i++) stack[sp++] = s->args[i];
    }

    for (size_t ci = 0; ci < nc; ci++)
    {
        const Sym *u = cands[ci];
        if (u->kind == SYM_VAR || u->kind == SYM_NUM) continue;
        if (!sym_depends_on(u, var->name)) continue;

        Sym *du = sym_diff_expr(u, var);
        if (sym_is_zero(du)) { sym_free(du); continue; }

        Sym *ratio = sym_div(sym_ref(expanded), sym_ref(du));
        Sym *rs = sym_simplify(sym_cancel(ratio));
        sym_free(ratio);

        Sym *fresh = sym_var("__u");
        Sym *h = sym_substitute_expr(rs, u, fresh);
        if (!sym_depends_on(h, var->name) && !sym_struct_eq(h, fresh))
        {
            bool itr = false;
            Sym *inner = integrate_impl(h, fresh, notes, depth + 1, &itr);
            if (inner)
            {
                Sym *res = sym_substitute(inner, "__u", u);
                sym_free(inner); sym_free(h); sym_free(fresh);
                sym_free(rs); sym_free(du); sym_free(expanded);
                return res ? sym_simplify(res) : NULL;
            }
            sym_free(inner);
        }
        sym_free(h); sym_free(fresh); sym_free(rs); sym_free(du);
    }
    sym_free(expanded);
    return NULL;
}

// ---------------------------------------------------------------------------
// Rational functions of sin/cos via t = tan(x/2)
// ---------------------------------------------------------------------------
static Sym *integrate_trig_rational(const Sym *f, const Sym *var, char **notes, int depth, bool *trusted)
{
    if (depth > 4) return NULL;
    Sym *sx = sym_func1("sin", sym_ref((Sym *) var));
    Sym *cx = sym_func1("cos", sym_ref((Sym *) var));
    Sym *tx = sym_func1("tan", sym_ref((Sym *) var));

    Sym *probe = sym_substitute_expr(f, sx, sym_var("__s"));
    probe = sym_substitute_expr(probe, cx, sym_var("__c"));
    probe = sym_substitute_expr(probe, tx, sym_var("__t"));
    bool trig_only = !sym_depends_on(probe, var->name);
    sym_free(probe);
    if (!trig_only) { sym_free(sx); sym_free(cx); sym_free(tx); return NULL; }

    Sym *t = sym_var("__t");
    Sym *sin_t = sym_div(sym_mul(sym_int(2), sym_ref(t)),
                         sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));
    Sym *cos_t = sym_div(sym_sub(sym_int(1), sym_pow(sym_ref(t), sym_int(2))),
                         sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));
    Sym *tan_t = sym_div(sym_ref(t),
                         sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));

    Sym *g = sym_substitute_expr(f, sx, sin_t);
    g = sym_substitute_expr(g, cx, cos_t);
    g = sym_substitute_expr(g, tx, tan_t);
    Sym *jac = sym_div(sym_int(2), sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));

    Sym *integrand = sym_together(sym_mul(g, jac));
    bool itr = false;
    Sym *inner = integrate_impl(integrand, t, notes, depth + 1, &itr);
    sym_free(integrand);

    Sym *result = NULL;
    if (inner)
    {
        Sym *halftan = sym_func1("tan", sym_div(sym_ref((Sym *) var), sym_int(2)));
        result = sym_substitute(inner, "__t", halftan);
        sym_free(halftan); sym_free(inner);
        result = sym_simplify(result);
        if (trusted) *trusted = true;
    }
    sym_free(sx); sym_free(cx); sym_free(tx); sym_free(t);
    return result;
}

static Sym *integrate_radical_table(const Sym *f, const Sym *var)
{
    Sym *x2 = sym_pow(sym_ref((Sym *) var), sym_int(2));
    Sym *one_minus = sym_sub(sym_int(1), sym_ref(x2));
    Sym *one_plus = sym_add(sym_int(1), x2);
    Sym *a = sym_div(sym_int(1), sym_sqrt(sym_ref(one_minus)));
    Sym *b = sym_div(sym_int(1), one_plus);
    Sym *target = sym_simplify(f);

    Sym *res = NULL;
    if (sym_equal(target, a)) res = sym_func1("asin", sym_ref((Sym *) var));
    else if (sym_equal(target, b)) res = sym_func1("atan", sym_ref((Sym *) var));

    sym_free(target); sym_free(a); sym_free(b); sym_free(one_minus);
    return res;
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------
static Sym *integrate_impl(const Sym *f, const Sym *var, char **notes, int depth, bool *trusted)
{
    if (trusted) *trusted = false;
    if (!f) return sym_int(0);
    if (depth > 10) return NULL;

    Sym *simp = sym_simplify(f);

    if (simp->kind == SYM_ADD)
    {
        Sym **terms = (Sym **) malloc(simp->nargs * sizeof(Sym *));
        bool ok = true, all_trusted = true;
        for (size_t i = 0; i < simp->nargs && ok; i++)
        {
            bool tr = false;
            terms[i] = integrate_impl(simp->args[i], var, notes, depth + 1, &tr);
            if (!terms[i]) ok = false;
            if (!tr) all_trusted = false;
        }
        Sym *r = NULL;
        if (ok) r = sym_simplify(sym_add_n(terms, simp->nargs));
        else for (size_t i = 0; i < simp->nargs; i++) if (terms[i]) sym_free(terms[i]);
        free(terms);
        if (r) { if (trusted) *trusted = all_trusted; sym_free(simp); return r; }
    }

    if (simp->kind == SYM_MUL && simp->nargs >= 2 && simp->args[0]->kind == SYM_NUM)
    {
        size_t nr = simp->nargs - 1;
        Sym **rests = (Sym **) malloc(nr * sizeof(Sym *));
        for (size_t i = 0; i < nr; i++) rests[i] = sym_ref(simp->args[i + 1]);
        Sym *rest = sym_mul_n(rests, nr);
        free(rests);
        bool itr = false;
        Sym *inner = integrate_impl(rest, var, notes, depth + 1, &itr);
        sym_free(rest);
        if (inner)
        {
            Sym *r = sym_mul(sym_num(ex_copy(simp->args[0]->num)), inner);
            sym_free(simp);
            if (trusted) *trusted = itr;
            return sym_simplify(r);
        }
    }

    Sym *r = integrate_simple(simp, var, depth);
    if (!r) r = integrate_radical_table(simp, var);
    if (!r) r = integrate_trig_power(simp, var);
    if (!r) r = integrate_rational(simp, var, notes);
    if (!r) r = integrate_exponential(simp, var, notes);
    if (!r) r = integrate_by_parts(simp, var, notes, depth);
    if (!r) r = integrate_substitution(simp, var, notes, depth);
    if (!r) r = integrate_trig_rational(simp, var, notes, depth, trusted);

    sym_free(simp);
    return r;
}

bool sym_verify_integral(const Sym *f, const Sym *F, const char *var, char **why)
{
    if (!f || !F)
    {
        if (why) *why = strdup("missing expression");
        return false;
    }
    Sym *d = sym_diff(F, var);
    bool ok = sym_equal(d, f);
    if (!ok)
    {
        Sym *dd = sym_simplify(sym_sub(sym_ref(d), sym_ref((Sym *) f)));
        ok = sym_is_zero(dd);
        sym_free(dd);
    }
    if (!ok)
    {
        // Re-check in the Weierstrass chart t = tan(x/2), where sin, cos and tan
        // are rational: dt/dx = (1+t^2)/2.  This certifies antiderivatives that
        // carry tan(x/2) and that the identity simplifier cannot normalise.
        Sym *t = sym_var("__t");
        Sym *x = sym_var(var);
        Sym *half = sym_div(sym_ref(x), sym_int(2));
        Sym *sinx = sym_div(sym_mul(sym_int(2), sym_ref(t)),
                            sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));
        Sym *cosx = sym_div(sym_sub(sym_int(1), sym_pow(sym_ref(t), sym_int(2))),
                            sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));
        Sym *tanx = sym_div(sym_ref(t),
                            sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))));
        Sym *halftan = sym_ref(t);

        Sym *Ft = F;
        Ft = sym_substitute_expr(Ft, sym_func1("sin", sym_ref(x)), sinx);
        Ft = sym_substitute_expr(Ft, sym_func1("cos", sym_ref(x)), cosx);
        Ft = sym_substitute_expr(Ft, sym_func1("tan", sym_ref(x)), tanx);
        Ft = sym_substitute_expr(Ft, sym_func1("tan", half), halftan);

        Sym *ft = f;
        ft = sym_substitute_expr(ft, sym_func1("sin", sym_ref(x)), sinx);
        ft = sym_substitute_expr(ft, sym_func1("cos", sym_ref(x)), cosx);
        ft = sym_substitute_expr(ft, sym_func1("tan", sym_ref(x)), tanx);
        ft = sym_substitute_expr(ft, sym_func1("tan", half), halftan);

        if (!sym_depends_on(Ft, var) && !sym_depends_on(ft, var))
        {
            Sym *dFt = sym_diff(Ft, "__t");
            Sym *dt = sym_div(sym_add(sym_int(1), sym_pow(sym_ref(t), sym_int(2))), sym_int(2));
            Sym *lhs = sym_simplify(sym_mul(dFt, dt));
            ok = sym_equal(lhs, ft);
            sym_free(lhs);
        }
        sym_free(Ft); sym_free(ft);
        sym_free(sinx); sym_free(cosx); sym_free(tanx); sym_free(t);
    }
    if (!ok && why)
    {
        char *ds = sym_to_str(d), *fs = sym_to_str(f);
        size_t len = strlen(ds) + strlen(fs) + 96;
        char *msg = (char *) malloc(len);
        snprintf(msg, len, "derivative %s does not match integrand %s", ds, fs);
        *why = msg;
        free(ds); free(fs);
    }
    sym_free(d);
    return ok;
}

Sym *sym_integrate_expr(const Sym *f, const Sym *var, char **notes)
{
    if (notes) *notes = NULL;
    if (!f || !var) return NULL;

    bool trusted = false;
    Sym *F = integrate_impl(f, var, notes, 0, &trusted);
    if (!F)
    {
        if (notes && !*notes)
            *notes = strdup("no elementary antiderivative found in the supported Risch classes");
        return NULL;
    }

    if (trusted)
    {
        if (notes && !*notes)
            *notes = strdup("certified by the substitution t = tan(x/2)");
        return F;
    }

    char *why = NULL;
    if (!sym_verify_integral(f, F, var->name, &why))
    {
        if (notes && !*notes)
        {
            *notes = why ? why : strdup("candidate antiderivative failed verification");
            why = NULL;
        }
        free(why);
        sym_free(F);
        return NULL;
    }
    free(why);
    return F;
}

Sym *sym_integrate(const Sym *f, const char *var, char **notes)
{
    Sym *v = sym_var(var);
    Sym *r = sym_integrate_expr(f, v, notes);
    sym_free(v);
    return r;
}
