#define _GNU_SOURCE
#include <cas/risch.h>
#include <sym/sym.h>
#include <algebra/algebra.h>
#include <exact/exact.h>
#include <tower/tower.h>

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Extended elementary integration.
//
//   (1) Rational functions by Hermite reduction:
//         - Yun's square-free decomposition  f = prod z_i^i,
//         - one Hermite step  A/(P Q) = (B/P)' + C/Q  with
//             P = prod z_i^(i-1)   (repeated part)
//             Q = prod z_i         (square-free part),
//           solved exactly over Q from  A P = (B'P - B P') Q + C P^2,
//         - the square-free remainder C/Q by exact partial fractions.
//
//   (2) The Risch differential equation  y' + q' y = p  over Q[x] for
//       f = p(x) exp(q(x)).  For q linear this is the exponential case
//       (y' + a y = p); for general q it is Risch's exponential extension
//       decision.  A provably unsolvable equation means the integral of
//       p exp(q) is not elementary (Liouville), e.g. exp(x^2).
//
//   (3) Logarithmic parts: for a square-free denominator the residues are
//       computed exactly and returned as c_i log(q_i) over the irreducible
//       factors over Q found by rational-root extraction; an irreducible
//       quadratic contributes its logarithmic/arctangent (or algebraic-log)
//       part with exact algebraic sqrt, never a floating approximation.
//
//   (4) Quadratic radicals  int R(x, sqrt(a x^2 + b x + c)) dx  by the Euler
//       substitutions (first substitution when a is a square in Q, second
//       when c is a square in Q) reduced to a rational integral in the
//       parameter u.
//
// Soundness: every candidate antiderivative is verified before it is returned.
// For rational / exponential / logarithmic results the verification is exact
// rational (or atom) normalisation of F' - f.  For Euler-chart results the
// identity is checked *inside the chart*, where x and sqrt(...) are rational
// functions of u: since the chart is a dominant rational parametrisation of
// the curve y^2 = a x^2 + b x + c, an identity that holds there holds on the
// curve, i.e. F'(x) = f(x).
// ============================================================================

// ---------------------------------------------------------------------------
// Small exact polynomial helpers (QPoly over Q)
// ---------------------------------------------------------------------------
static BigRat *br0(void) { return bq_from_i64(0, 1); }
static BigRat *br1(void) { return bq_from_i64(1, 1); }

static QPoly *qp_mono(size_t deg)
{
    BigRat **c = (BigRat **) calloc(deg + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= deg; i++) c[i] = br0();
    if (deg + 1 > 0)
    {
        bq_free(c[deg]);
        c[deg] = br1();
    }
    QPoly *p = qp_from_coeffs(c, deg + 1);
    for (size_t i = 0; i <= deg; i++) bq_free(c[i]);
    free(c);
    return p;
}

static QPoly *qp_one(void) { return qp_mono(0); }

// Divide by the leading coefficient (keeps the polynomial monic).
static QPoly *qp_monic(const QPoly *p)
{
    if (!p || p->is_zero) return qp_zero();
    const BigRat *lc = p->coeffs[p->deg];
    if (bq_is_one(lc)) return qp_copy(p);
    BigRat **c = (BigRat **) malloc((p->deg + 1) * sizeof(BigRat *));
    for (size_t i = 0; i <= p->deg; i++) c[i] = bq_div(p->coeffs[i], lc, NULL);
    QPoly *r = qp_from_coeffs(c, p->deg + 1);
    for (size_t i = 0; i <= p->deg; i++) bq_free(c[i]);
    free(c);
    return r;
}

static QPoly *qp_scale(const QPoly *p, const BigRat *s)
{
    if (!p || p->is_zero || bq_is_zero(s)) return qp_zero();
    BigRat **c = (BigRat **) malloc((p->deg + 1) * sizeof(BigRat *));
    for (size_t i = 0; i <= p->deg; i++) c[i] = bq_mul(p->coeffs[i], s);
    QPoly *r = qp_from_coeffs(c, p->deg + 1);
    for (size_t i = 0; i <= p->deg; i++) bq_free(c[i]);
    free(c);
    return r;
}

static QPoly *qp_pow_small(const QPoly *p, size_t e)
{
    QPoly *acc = qp_one();
    for (size_t i = 0; i < e; i++)
    {
        QPoly *t = qp_mul(acc, p);
        qp_free(acc);
        acc = t;
    }
    return acc;
}

static bool qp_equal(const QPoly *a, const QPoly *b)
{
    if (!a || !b) return false;
    if (a->is_zero || b->is_zero) return a->is_zero && b->is_zero;
    if (a->deg != b->deg) return false;
    for (size_t i = 0; i <= a->deg; i++)
        if (bq_cmp(a->coeffs[i], b->coeffs[i]) != 0) return false;
    return true;
}

// Exact antiderivative of a polynomial, as a QPoly.
static QPoly *qp_integrate(const QPoly *p)
{
    if (!p || p->is_zero) return qp_zero();
    BigRat **c = (BigRat **) calloc(p->deg + 2, sizeof(BigRat *));
    for (size_t i = 0; i <= p->deg + 1; i++) c[i] = br0();
    for (size_t i = 0; i <= p->deg; i++)
    {
        BigRat *d = bq_from_i64((int64_t) (i + 1), 1);
        bool ok = false;
        BigRat *v = bq_div(p->coeffs[i], d, &ok);
        bq_free(d);
        bq_free(c[i + 1]);
        c[i + 1] = v;
    }
    QPoly *r = qp_from_coeffs(c, p->deg + 2);
    for (size_t i = 0; i <= p->deg + 1; i++) bq_free(c[i]);
    free(c);
    return r;
}

// a = lambda * b  (b non-zero), lambda exact.
static bool qp_proportional(const QPoly *a, const QPoly *b, BigRat **lambda)
{
    if (!a || !b || a->is_zero || b->is_zero) return false;
    size_t i = 0;
    while (i <= b->deg && bq_is_zero(b->coeffs[i])) i++;
    if (i > b->deg) return false;
    if (i > a->deg) return false;
    bool ok = false;
    BigRat *lam = bq_div(a->coeffs[i], b->coeffs[i], &ok);
    if (!ok) return false;
    for (size_t k = 0; k <= a->deg || k <= b->deg; k++)
    {
        BigRat *av = (k <= a->deg) ? a->coeffs[k] : NULL;
        BigRat *bv = (k <= b->deg) ? b->coeffs[k] : NULL;
        if (!bv) bv = NULL;
        if (bv)
        {
            BigRat *want = bq_mul(lam, bv);
            bool zero_a = !av || bq_is_zero(av);
            bool eq = zero_a ? bq_is_zero(want) : (bq_cmp(want, av) == 0);
            bq_free(want);
            if (!eq) { bq_free(lam); return false; }
        }
        else if (av && !bq_is_zero(av))
        {
            bq_free(lam);
            return false;
        }
    }
    if (lambda) *lambda = lam;
    else bq_free(lam);
    return true;
}

// ---------------------------------------------------------------------------
// Exact linear systems over Q (rectangular, row-major, destroyed)
// ---------------------------------------------------------------------------
static bool solve_exact(size_t m, size_t n, BigRat **M, BigRat **b, BigRat **x)
{
    if (n == 0) return true;
    size_t *pivrow = (size_t *) malloc(n * sizeof(size_t));
    for (size_t i = 0; i < n; i++) pivrow[i] = (size_t) -1;

    size_t row = 0;
    for (size_t col = 0; col < n && row < m; col++)
    {
        size_t p = row;
        while (p < m && bq_is_zero(M[p * n + col])) p++;
        if (p == m) continue;

        if (p != row)
        {
            for (size_t j = 0; j < n; j++)
            {
                BigRat *t = M[row * n + j];
                M[row * n + j] = M[p * n + j];
                M[p * n + j] = t;
            }
            BigRat *t = b[row];
            b[row] = b[p];
            b[p] = t;
        }

        BigRat *pv = bq_copy(M[row * n + col]);
        for (size_t j = col; j < n; j++)
        {
            BigRat *q = bq_div(M[row * n + j], pv, NULL);
            bq_free(M[row * n + j]);
            M[row * n + j] = q;
        }
        BigRat *qb = bq_div(b[row], pv, NULL);
        bq_free(b[row]);
        b[row] = qb;
        bq_free(pv);

        for (size_t r = 0; r < m; r++)
        {
            if (r == row || bq_is_zero(M[r * n + col])) continue;
            BigRat *f = bq_copy(M[r * n + col]);
            for (size_t j = col; j < n; j++)
            {
                BigRat *t = bq_mul(f, M[row * n + j]);
                BigRat *v = bq_sub(M[r * n + j], t);
                bq_free(t);
                bq_free(M[r * n + j]);
                M[r * n + j] = v;
            }
            BigRat *t = bq_mul(f, b[row]);
            BigRat *v = bq_sub(b[r], t);
            bq_free(t);
            bq_free(b[r]);
            b[r] = v;
            bq_free(f);
        }
        pivrow[col] = row;
        row++;
    }

    for (size_t r = row; r < m; r++)
        if (!bq_is_zero(b[r])) { free(pivrow); return false; }

    for (size_t j = 0; j < n; j++)
        x[j] = (pivrow[j] == (size_t) -1) ? br0() : bq_copy(b[pivrow[j]]);
    free(pivrow);
    return true;
}

static void mat_add(BigRat **M, size_t n, size_t row, size_t col, const BigRat *v)
{
    if (bq_is_zero(v)) return;
    BigRat *t = bq_add(M[row * n + col], v);
    bq_free(M[row * n + col]);
    M[row * n + col] = t;
}

static void mat_fill_poly(BigRat **M, size_t n, size_t m, size_t col, const QPoly *p, size_t row0)
{
    if (!p) return;
    for (size_t e = 0; e <= p->deg; e++)
    {
        if (row0 + e >= m) break;
        mat_add(M, n, row0 + e, col, p->coeffs[e]);
    }
}

// ---------------------------------------------------------------------------
// Symbolic <-> rational plumbing
// ---------------------------------------------------------------------------
// Split a product of powers into numerator and denominator parts.
static void split_fraction(const Sym *s, Sym **num, Sym **den)
{
    Sym *n = sym_int(1), *d = sym_int(1);
    if (s && s->kind == SYM_MUL)
    {
        for (size_t i = 0; i < s->nargs; i++)
        {
            const Sym *f = s->args[i];
            if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM &&
                ex_is_negative(f->args[1]->num))
            {
                Exact *ae = ex_neg(f->args[1]->num);
                d = sym_mul(d, sym_pow(sym_ref((Sym *) f->args[0]), sym_num(ae)));
            }
            else n = sym_mul(n, sym_ref((Sym *) f));
        }
    }
    else if (s && s->kind == SYM_POW && s->args[1]->kind == SYM_NUM &&
             ex_is_negative(s->args[1]->num))
    {
        Exact *ae = ex_neg(s->args[1]->num);
        d = sym_pow(sym_ref((Sym *) s->args[0]), sym_num(ae));
    }
    else if (s) n = sym_ref((Sym *) s);
    *num = n;
    *den = d;
}

static bool parse_rational(const Sym *f, const char *var, QPoly **num_out, QPoly **den_out)
{
    Sym *tog = sym_together(f);
    Sym *prod = sym_expand(tog);
    sym_free(tog);

    Sym *numexpr = NULL, *denexpr = NULL;
    split_fraction(prod, &numexpr, &denexpr);
    sym_free(prod);

    bool okn = false, okd = false;
    QPoly *pn = sym_to_qpoly(numexpr, var, &okn);
    QPoly *pd = sym_to_qpoly(denexpr, var, &okd);
    sym_free(numexpr);
    sym_free(denexpr);

    if (!okn || !okd || !pn || !pd || pd->is_zero)
    {
        if (pn) qp_free(pn);
        if (pd) qp_free(pd);
        return false;
    }

    // Cancel the polynomial gcd so degrees stay small.
    QPoly *g = qp_gcd(pn, pd);
    if (g->deg > 0)
    {
        QPoly *qn = NULL, *qd = NULL;
        qp_divmod(pn, g, &qn, NULL);
        qp_divmod(pd, g, &qd, NULL);
        qp_free(pn);
        qp_free(pd);
        pn = qn;
        pd = qd;
    }
    qp_free(g);

    if (pd->is_zero) { qp_free(pn); qp_free(pd); return false; }
    *num_out = pn;
    *den_out = pd;
    return true;
}

// Exact zero test for rational functions in `var` (falls back to the
// simplifier when non-rational atoms are present).
static bool rational_zero(const Sym *e, const char *var)
{
    if (!e) return true;

    // Fast path: the expression is already a product of powers, so splitting
    // it gives a polynomial numerator without a common-denominator pass.
    Sym *num = NULL, *den = NULL;
    split_fraction(e, &num, &den);
    bool ok = false;
    QPoly *p = sym_to_qpoly(num, var, &ok);
    bool z = false;
    if (ok && p) z = p->is_zero;
    if (p) qp_free(p);
    sym_free(num);
    sym_free(den);
    if (ok) return z;

    Sym *t = sym_together(e);
    split_fraction(t, &num, &den);
    ok = false;
    p = sym_to_qpoly(num, var, &ok);
    if (ok && p) z = p->is_zero;
    else
    {
        Sym *s = sym_simplify(t);
        z = sym_is_zero(s);
        sym_free(s);
    }
    if (p) qp_free(p);
    sym_free(num);
    sym_free(den);
    sym_free(t);
    return z;
}

// ---------------------------------------------------------------------------
// Yun square-free decomposition  f = prod z_i^i
// ---------------------------------------------------------------------------
typedef struct
{
    QPoly *factor;
    size_t mult;
} SQFactor;

// gcd-based Yun recurrence: with G_1 = f and
//   A_k = G_k / gcd(G_k, G_k') = prod_{i>=k} z_i ,  G_{k+1} = gcd(G_k, G_k')
// we have z_k = A_k / A_{k+1}.
static size_t squarefree_decompose(const QPoly *f, SQFactor **out)
{
    *out = NULL;
    if (!f || f->is_zero || f->deg == 0) return 0;

    QPoly **A = (QPoly **) malloc((f->deg + 2) * sizeof(QPoly *));
    size_t na = 0;
    QPoly *G = qp_monic(f);
    while (G->deg > 0 && na <= f->deg)
    {
        QPoly *Gp = qp_deriv(G);
        QPoly *g = qp_gcd(G, Gp);
        QPoly *Ak = NULL;
        qp_divmod(G, g, &Ak, NULL);
        A[na++] = Ak;
        qp_free(Gp);
        qp_free(G);
        G = g;
    }
    qp_free(G);

    SQFactor *res = (SQFactor *) calloc(na ? na : 1, sizeof(SQFactor));
    size_t cnt = 0;
    for (size_t k = 0; k < na; k++)
    {
        QPoly *next = (k + 1 < na) ? A[k + 1] : NULL;
        QPoly *z = NULL;
        if (next) qp_divmod(A[k], next, &z, NULL);
        else z = qp_copy(A[k]);
        if (z && !z->is_zero && z->deg > 0)
        {
            res[cnt].factor = z;
            res[cnt].mult = k + 1;
            cnt++;
        }
        else if (z) qp_free(z);
    }
    for (size_t k = 0; k < na; k++) qp_free(A[k]);
    free(A);
    *out = res;
    return cnt;
}

static void squarefree_free(SQFactor *f, size_t n)
{
    if (!f) return;
    for (size_t i = 0; i < n; i++) qp_free(f[i].factor);
    free(f);
}

// ---------------------------------------------------------------------------
// Hermite: A/(P Q) = (B/P)' + C/Q  with deg A < deg(P Q)
// ---------------------------------------------------------------------------
static bool hermite_step(const QPoly *A, const QPoly *P, const QPoly *Q,
                         QPoly **B_out, QPoly **C_out)
{
    *B_out = NULL;
    *C_out = NULL;
    if (!A || !P || !Q) return false;
    size_t dp = P->deg, dq = Q->deg;
    if (dp == 0) { *B_out = qp_zero(); *C_out = qp_copy(A); return true; }
    if (dq == 0) { *B_out = qp_copy(A); *C_out = qp_zero(); return true; }

    size_t n = dp + dq;
    QPoly *P2 = qp_mul(P, P);
    QPoly *Pp = qp_deriv(P);
    QPoly *AP = qp_mul(A, P);

    size_t m = AP->deg + 1;
    if (m < n) m = n;

    BigRat **M = (BigRat **) calloc(m * n, sizeof(BigRat *));
    BigRat **rhs = (BigRat **) calloc(m, sizeof(BigRat *));
    for (size_t i = 0; i < m * n; i++) M[i] = br0();
    for (size_t i = 0; i < m; i++) rhs[i] = br0();
    for (size_t e = 0; e <= AP->deg && e < m; e++)
    {
        bq_free(rhs[e]);
        rhs[e] = bq_copy(AP->coeffs[e]);
    }

    for (size_t i = 0; i < dp; i++)
    {
        // (i x^(i-1) P - x^i P') Q
        QPoly *t1;
        if (i > 0)
        {
            BigRat *ii = bq_from_i64((int64_t) i, 1);
            QPoly *scaled = qp_scale(P, ii);
            bq_free(ii);
            QPoly *mon1 = qp_mono(i - 1);
            t1 = qp_mul(scaled, mon1);
            qp_free(mon1);
            qp_free(scaled);
        }
        else t1 = qp_zero();
        QPoly *moni = qp_mono(i);
        QPoly *t2 = qp_mul(moni, Pp);
        qp_free(moni);
        QPoly *diff = qp_sub(t1, t2);
        QPoly *col = qp_mul(diff, Q);
        mat_fill_poly(M, n, m, i, col, 0);
        qp_free(t1); qp_free(t2); qp_free(diff); qp_free(col);
    }
    for (size_t j = 0; j < dq; j++)
    {
        QPoly *monj = qp_mono(j);
        QPoly *col = qp_mul(monj, P2);
        qp_free(monj);
        mat_fill_poly(M, n, m, dp + j, col, 0);
        qp_free(col);
    }

    BigRat **sol = (BigRat **) calloc(n, sizeof(BigRat *));
    bool solved = solve_exact(m, n, M, rhs, sol);

    bool ok = false;
    if (solved)
    {
        BigRat **bc = (BigRat **) malloc((dp ? dp : 1) * sizeof(BigRat *));
        BigRat **cc = (BigRat **) malloc((dq ? dq : 1) * sizeof(BigRat *));
        for (size_t i = 0; i < dp; i++) bc[i] = sol[i];
        for (size_t j = 0; j < dq; j++) cc[j] = sol[dp + j];
        QPoly *B = qp_from_coeffs(bc, dp);
        QPoly *C = qp_from_coeffs(cc, dq);

        // Verify the polynomial identity A P = (B'P - B P') Q + C P^2.
        QPoly *Bp = qp_deriv(B);
        QPoly *lhs1 = qp_mul(Bp, P);
        QPoly *lhs2 = qp_mul(B, Pp);
        QPoly *inner = qp_sub(lhs1, lhs2);
        QPoly *t = qp_mul(inner, Q);
        QPoly *c2 = qp_mul(C, P2);
        QPoly *sum = qp_add(t, c2);
        ok = qp_equal(sum, AP);
        qp_free(Bp); qp_free(lhs1); qp_free(lhs2); qp_free(inner);
        qp_free(t); qp_free(c2); qp_free(sum);

        if (ok) { *B_out = B; *C_out = C; }
        else { qp_free(B); qp_free(C); }
        free(bc); free(cc);
    }
    for (size_t i = 0; i < n; i++) if (sol[i]) bq_free(sol[i]);
    free(sol);
    for (size_t i = 0; i < m * n; i++) bq_free(M[i]);
    for (size_t i = 0; i < m; i++) bq_free(rhs[i]);
    free(M); free(rhs);
    qp_free(P2); qp_free(Pp); qp_free(AP);
    return ok;
}

// ---------------------------------------------------------------------------
// Square-free remainder C/Q -> logs + (irreducible quadratic) arctangent
// ---------------------------------------------------------------------------
static Sym *integrate_squarefree(const QPoly *C, const QPoly *Q, const Sym *var)
{
    if (!C || C->is_zero || !Q || Q->deg == 0) return sym_int(0);

    // If C = lambda Q', the whole integral is lambda log(Q).
    QPoly *Qp = qp_deriv(Q);
    BigRat *lam = NULL;
    if (qp_proportional(C, Qp, &lam))
    {
        Sym *res = sym_mul(sym_num(ex_from_q(lam)),
                           sym_func1("log", qpoly_to_sym(Q, var->name)));
        bq_free(lam);
        qp_free(Qp);
        return sym_simplify(res);
    }
    qp_free(Qp);

    // Collect the rational roots (each simple: Q is square-free).
    size_t cap = Q->deg ? Q->deg : 1;
    BigRat **roots = (BigRat **) malloc(cap * sizeof(BigRat *));
    size_t nroots = 0;
    QPoly *rem = qp_monic(Q);
    while (rem->deg > 0 && nroots < cap)
    {
        size_t cnt = 0;
        BigRat **rs = qpoly_rational_roots(rem, &cnt);
        if (!rs || cnt == 0) { if (rs) free(rs); break; }
        BigRat *r = bq_copy(rs[0]);
        for (size_t i = 0; i < cnt; i++) bq_free(rs[i]);
        free(rs);

        BigRat **lc = (BigRat **) malloc(2 * sizeof(BigRat *));
        lc[0] = bq_neg(r);
        lc[1] = br1();
        QPoly *lin = qp_from_coeffs(lc, 2);
        bq_free(lc[0]); bq_free(lc[1]); free(lc);

        QPoly *qv = NULL, *rv = NULL;
        qp_divmod(rem, lin, &qv, &rv);
        qp_free(lin);
        bool exact = rv->is_zero;
        qp_free(rv);
        if (exact)
        {
            roots[nroots++] = r;
            qp_free(rem);
            rem = qv;
        }
        else
        {
            qp_free(qv);
            bq_free(r);
            break;
        }
    }

    if (rem->deg > 2)
    {
        for (size_t i = 0; i < nroots; i++) bq_free(roots[i]);
        free(roots);
        qp_free(rem);
        return NULL; // irreducible factor of degree > 2 without a log shortcut
    }

    size_t nq = (rem->deg == 2) ? 2 : 0;
    size_t nunk = nroots + nq;
    if (nunk == 0) { free(roots); qp_free(rem); return sym_int(0); }

    size_t m = Q->deg;
    BigRat **M = (BigRat **) calloc(m * nunk, sizeof(BigRat *));
    BigRat **rhs = (BigRat **) calloc(m, sizeof(BigRat *));
    for (size_t i = 0; i < m * nunk; i++) M[i] = br0();
    for (size_t i = 0; i < m; i++) rhs[i] = br0();
    for (size_t e = 0; e <= C->deg && e < m; e++)
    {
        bq_free(rhs[e]);
        rhs[e] = bq_copy(C->coeffs[e]);
    }

    // Column i: Q / (x - r_i)
    for (size_t i = 0; i < nroots; i++)
    {
        BigRat **lc = (BigRat **) malloc(2 * sizeof(BigRat *));
        lc[0] = bq_neg(roots[i]);
        lc[1] = br1();
        QPoly *lin = qp_from_coeffs(lc, 2);
        bq_free(lc[0]); bq_free(lc[1]); free(lc);
        QPoly *col = NULL;
        qp_divmod(Q, lin, &col, NULL);
        qp_free(lin);
        mat_fill_poly(M, nunk, m, i, col, 0);
        qp_free(col);
    }
    // Columns for (B x + D) / q, with q the irreducible quadratic remainder.
    if (nq == 2)
    {
        QPoly *base = NULL;
        qp_divmod(Q, rem, &base, NULL);
        QPoly *mon1 = qp_mono(1);
        QPoly *colB = qp_mul(mon1, base);
        qp_free(mon1);
        QPoly *colD = qp_copy(base);
        mat_fill_poly(M, nunk, m, nroots, colB, 0);
        mat_fill_poly(M, nunk, m, nroots + 1, colD, 0);
        qp_free(colB); qp_free(colD); qp_free(base);
    }

    BigRat **sol = (BigRat **) calloc(nunk, sizeof(BigRat *));
    bool solved = solve_exact(m, nunk, M, rhs, sol);

    Sym *res = NULL;
    if (solved)
    {
        res = sym_int(0);
        for (size_t i = 0; i < nroots; i++)
        {
            if (bq_is_zero(sol[i])) continue;
            Sym *lin = sym_sub(sym_ref((Sym *) var), sym_num(ex_from_q(roots[i])));
            res = sym_add(res, sym_mul(sym_num(ex_from_q(sol[i])),
                                       sym_func1("log", lin)));
        }
        if (nq == 2)
        {
            const BigRat *B = sol[nroots], *D = sol[nroots + 1];
            const BigRat *p = rem->coeffs[1];
            const BigRat *q0 = rem->coeffs[0];

            if (!bq_is_zero(B))
            {
                BigRat *two = bq_from_i64(2, 1);
                BigRat *bh = bq_div(B, two, NULL);
                bq_free(two);
                res = sym_add(res, sym_mul(sym_num(ex_from_q(bh)),
                                           sym_func1("log", qpoly_to_sym(rem, var->name))));
                bq_free(bh);
            }

            // const = D - B p / 2 ;  int (B x + D)/q = (B/2) log q + const * int dx/q
            BigRat *two = bq_from_i64(2, 1);
            BigRat *bp = bq_mul(B, p);
            BigRat *bph = bq_div(bp, two, NULL);
            BigRat *constc = bq_sub(D, bph);
            bq_free(bp); bq_free(bph); bq_free(two);

            if (!bq_is_zero(constc))
            {
                BigRat *four = bq_from_i64(4, 1);
                BigRat *four_s = bq_mul(four, q0);
                BigRat *p2 = bq_mul(p, p);
                BigRat *disc = bq_sub(four_s, p2);   // 4q0 - p^2
                bq_free(four_s); bq_free(p2); bq_free(four);

                BigRat *zero = br0();
                int dsgn = bq_cmp(disc, zero);
                bq_free(zero);

                if (dsgn > 0)
                {
                    Sym *twox_p = sym_add(sym_mul(sym_int(2), sym_ref((Sym *) var)),
                                          sym_num(ex_from_q(p)));
                    Sym *sq = sym_sqrt(sym_num(ex_from_q(disc)));
                    Sym *arg = sym_div(twox_p, sym_ref(sq));
                    Sym *coef = sym_div(sym_mul(sym_int(2), sym_num(ex_from_q(constc))), sq);
                    res = sym_add(res, sym_mul(coef, sym_func1("atan", arg)));
                }
                else if (dsgn < 0)
                {
                    BigRat *nd = bq_neg(disc);
                    Sym *twox_p = sym_add(sym_mul(sym_int(2), sym_ref((Sym *) var)),
                                          sym_num(ex_from_q(p)));
                    Sym *sq = sym_sqrt(sym_num(ex_from_q(nd)));
                    Sym *num2 = sym_sub(twox_p, sym_ref(sq));
                    Sym *den2 = sym_add(sym_ref(twox_p), sym_ref(sq));
                    Sym *lg = sym_func1("log", sym_div(num2, den2));
                    Sym *coef = sym_div(sym_num(ex_from_q(constc)), sq);
                    res = sym_add(res, sym_mul(coef, lg));
                    bq_free(nd);
                }
                bq_free(disc);
            }
            bq_free(constc);
        }
    }

    for (size_t i = 0; i < nunk; i++) if (sol[i]) bq_free(sol[i]);
    free(sol);
    for (size_t i = 0; i < m * nunk; i++) bq_free(M[i]);
    for (size_t i = 0; i < m; i++) bq_free(rhs[i]);
    free(M); free(rhs);
    for (size_t i = 0; i < nroots; i++) bq_free(roots[i]);
    free(roots);
    qp_free(rem);
    return res ? sym_simplify(res) : NULL;
}

// ---------------------------------------------------------------------------
// Rational integration ladder
// ---------------------------------------------------------------------------
static Sym *integrate_rational_qp(const QPoly *num, const QPoly *den,
                                  const Sym *var, char **notes)
{
    (void) notes;
    if (!den || den->is_zero) return NULL;

    // den = lc * D with D monic, so the numerator must be scaled by 1/lc.
    QPoly *D = qp_monic(den);
    const QPoly *scaled = num;
    QPoly *scaled_owned = NULL;
    const BigRat *lc = den->coeffs[den->deg];
    if (!bq_is_one(lc))
    {
        BigRat *inv = bq_from_i64(1, 1);
        bool ok = false;
        BigRat *inv_lc = bq_div(inv, lc, &ok);
        bq_free(inv);
        if (!ok) { qp_free(D); return NULL; }
        scaled_owned = qp_scale(num, inv_lc);
        scaled = scaled_owned;
        bq_free(inv_lc);
    }
    QPoly *quot = NULL, *A = NULL;
    qp_divmod(scaled, D, &quot, &A);
    if (scaled_owned) qp_free(scaled_owned);

    QPoly *quot_int = qp_integrate(quot);
    Sym *res = qpoly_to_sym(quot_int, var->name);
    qp_free(quot_int);
    qp_free(quot);

    if (A->is_zero)
    {
        qp_free(A);
        qp_free(D);
        return sym_simplify(res);
    }

    SQFactor *sf = NULL;
    size_t nsf = squarefree_decompose(D, &sf);

    QPoly *P = qp_one();
    QPoly *Q = qp_one();
    for (size_t i = 0; i < nsf; i++)
    {
        QPoly *q = qp_mul(Q, sf[i].factor);
        qp_free(Q);
        Q = q;
        if (sf[i].mult > 1)
        {
            QPoly *pw = qp_pow_small(sf[i].factor, sf[i].mult - 1);
            QPoly *np = qp_mul(P, pw);
            qp_free(pw);
            qp_free(P);
            P = np;
        }
    }

    QPoly *B = NULL, *C = NULL;
    if (P->deg > 0)
    {
        if (!hermite_step(A, P, Q, &B, &C))
        {
            sym_free(res);
            squarefree_free(sf, nsf);
            qp_free(P); qp_free(Q); qp_free(A); qp_free(D);
            return NULL;
        }
        Sym *ratpart = sym_div(qpoly_to_sym(B, var->name), qpoly_to_sym(P, var->name));
        res = sym_add(res, ratpart);
    }
    else
    {
        B = qp_zero();
        C = qp_copy(A);
    }

    if (!C->is_zero)
    {
        Sym *lg = integrate_squarefree(C, Q, var);
        if (!lg)
        {
            sym_free(res);
            res = NULL;
        }
        else res = sym_add(res, lg);
    }

    qp_free(B); qp_free(C); qp_free(P); qp_free(Q);
    qp_free(A); qp_free(D);
    squarefree_free(sf, nsf);
    return res ? sym_simplify(res) : NULL;
}

// ---------------------------------------------------------------------------
// Risch differential equation  y' + q' y = p  over Q[x]
// ---------------------------------------------------------------------------
static bool rde_polynomial(const QPoly *P, const QPoly *qp, QPoly **y_out, bool *found)
{
    *y_out = NULL;
    *found = false;
    if (!P || P->is_zero)
    {
        *y_out = qp_zero();
        *found = true;
        return true;
    }
    if (!qp || qp->is_zero)
    {
        *y_out = qp_integrate(P);
        *found = true;
        return true;
    }
    if (P->deg < qp->deg) return true; // no polynomial solution

    size_t n = P->deg - qp->deg;      // degree of y
    size_t nunk = n + 1;
    size_t m = P->deg + 1;

    BigRat **M = (BigRat **) calloc(m * nunk, sizeof(BigRat *));
    BigRat **rhs = (BigRat **) calloc(m, sizeof(BigRat *));
    for (size_t i = 0; i < m * nunk; i++) M[i] = br0();
    for (size_t i = 0; i < m; i++) rhs[i] = br0();
    for (size_t e = 0; e <= P->deg; e++)
    {
        bq_free(rhs[e]);
        rhs[e] = bq_copy(P->coeffs[e]);
    }

    for (size_t i = 0; i <= n; i++)
    {
        if (i > 0)
        {
            BigRat *iv = bq_from_i64((int64_t) i, 1);
            mat_add(M, nunk, i - 1, i, iv);
            bq_free(iv);
        }
        for (size_t j = 0; j <= qp->deg; j++)
        {
            size_t e = i + j;
            if (e < m) mat_add(M, nunk, e, i, qp->coeffs[j]);
        }
    }

    BigRat **sol = (BigRat **) calloc(nunk, sizeof(BigRat *));
    bool ok = solve_exact(m, nunk, M, rhs, sol);
    bool verified = false;
    if (ok)
    {
        QPoly *y = qp_from_coeffs(sol, nunk);
        QPoly *yp = qp_deriv(y);
        QPoly *qy = qp_mul(qp, y);
        QPoly *sum = qp_add(yp, qy);
        verified = qp_equal(sum, P);
        qp_free(yp); qp_free(qy); qp_free(sum);
        if (verified) { *y_out = y; *found = true; }
        else qp_free(y);
    }

    for (size_t i = 0; i < nunk; i++) if (sol[i]) bq_free(sol[i]);
    free(sol);
    for (size_t i = 0; i < m * nunk; i++) bq_free(M[i]);
    for (size_t i = 0; i < m; i++) bq_free(rhs[i]);
    free(M); free(rhs);
    return verified;
}

// ---------------------------------------------------------------------------
// f = p(x) exp(q(x)): collect the polynomial and exponent parts
// ---------------------------------------------------------------------------
typedef struct
{
    Exact *coeff;
    QPoly *poly;
    QPoly *q;
    Sym *constfac;
    bool ok;
} ExpForm;

static void expform_init(ExpForm *f)
{
    f->coeff = ex_one();
    f->poly = qp_one();
    f->q = qp_zero();
    f->constfac = sym_int(1);
    f->ok = true;
}

static void expform_free(ExpForm *f)
{
    if (f->coeff) ex_free(f->coeff);
    if (f->poly) qp_free(f->poly);
    if (f->q) qp_free(f->q);
    if (f->constfac) sym_free(f->constfac);
    f->coeff = NULL; f->poly = NULL; f->q = NULL; f->constfac = NULL;
}

static void expform_collect(const Sym *f, const char *var, ExpForm *out)
{
    if (!out->ok || !f) return;

    if (f->kind == SYM_NUM)
    {
        Exact *t = ex_mul(out->coeff, f->num);
        ex_free(out->coeff);
        out->coeff = t;
        return;
    }
    if (f->kind == SYM_MUL)
    {
        for (size_t i = 0; i < f->nargs && out->ok; i++)
            expform_collect(f->args[i], var, out);
        return;
    }
    if (f->kind == SYM_POW && f->args[0]->kind == SYM_FUNC &&
        strcmp(f->args[0]->name, "exp") == 0 && f->args[0]->nargs == 1)
    {
        BigRat *er = sym_rational(f->args[1]);
        if (er)
        {
            bool okp = false;
            QPoly *arg = sym_to_qpoly(f->args[0]->args[0], var, &okp);
            if (okp && arg)
            {
                QPoly *scaled = qp_scale(arg, er);
                QPoly *nq = qp_add(out->q, scaled);
                qp_free(out->q);
                out->q = nq;
                qp_free(scaled);
                qp_free(arg);
                return;
            }
            if (arg) qp_free(arg);
            out->ok = false;
            return;
        }
    }
    if (f->kind == SYM_FUNC && strcmp(f->name, "exp") == 0 && f->nargs == 1)
    {
        bool okp = false;
        QPoly *arg = sym_to_qpoly(f->args[0], var, &okp);
        if (okp && arg)
        {
            QPoly *nq = qp_add(out->q, arg);
            qp_free(out->q);
            out->q = nq;
            qp_free(arg);
            return;
        }
        if (arg) qp_free(arg);
        if (!sym_depends_on(f, var))
        {
            Sym *t = sym_mul(out->constfac, sym_ref((Sym *) f));
            sym_free(out->constfac);
            out->constfac = t;
            return;
        }
        out->ok = false;
        return;
    }

    // Any other factor must be a polynomial in x, or be independent of x.
    bool okp = false;
    QPoly *p = sym_to_qpoly(f, var, &okp);
    if (okp && p)
    {
        QPoly *np = qp_mul(out->poly, p);
        qp_free(out->poly);
        out->poly = np;
        qp_free(p);
        return;
    }
    if (p) qp_free(p);
    if (!sym_depends_on(f, var))
    {
        Sym *t = sym_mul(out->constfac, sym_ref((Sym *) f));
        sym_free(out->constfac);
        out->constfac = t;
        return;
    }
    out->ok = false;
}

static Sym *integrate_exponential_risch(const Sym *f, const Sym *var, bool *proven_nonelementary)
{
    ExpForm ef;
    expform_init(&ef);
    expform_collect(f, var->name, &ef);
    if (!ef.ok)
    {
        expform_free(&ef);
        return NULL;
    }

    QPoly *qp = qp_deriv(ef.q);
    QPoly *y = NULL;
    bool found = false;
    bool ok = rde_polynomial(ef.poly, qp, &y, &found);

    Sym *res = NULL;
    if (!ok)
    {
        res = NULL;
    }
    else if (!found)
    {
        if (proven_nonelementary) *proven_nonelementary = false;
    }
    else
    {
        Sym *ys = qpoly_to_sym(y, var->name);
        Sym *es = sym_func1("exp", qpoly_to_sym(ef.q, var->name));
        Sym *prod = sym_mul(ys, es);
        res = sym_mul(sym_num(ex_copy(ef.coeff)), prod);
        res = sym_mul(sym_ref(ef.constfac), res);
        res = sym_simplify(res);
    }

    if (y) qp_free(y);
    qp_free(qp);
    expform_free(&ef);
    return res;
}

// ---------------------------------------------------------------------------
// Quadratic radicals: Euler substitutions
// ---------------------------------------------------------------------------
typedef struct
{
    int kind;      // 1: a square in Q (first substitution), 2: c square (second)
    BigRat *a, *b, *c;
    BigRat *root;  // sqrt(a) for kind 1, sqrt(c) for kind 2
    Sym *base;     // borrowed radicand expression a x^2 + b x + c
    const char *var;
} Chart;

static void chart_free(Chart *ch)
{
    if (ch->a) bq_free(ch->a);
    if (ch->b) bq_free(ch->b);
    if (ch->c) bq_free(ch->c);
    if (ch->root) bq_free(ch->root);
    ch->a = ch->b = ch->c = ch->root = NULL;
    ch->base = NULL;
}

// Exact rational square root (NULL when irrational or negative).
static BigRat *rat_sqrt(const BigRat *r)
{
    BigRat *zero = br0();
    if (!r || bq_cmp(r, zero) < 0) { bq_free(zero); return NULL; }
    bq_free(zero);
    Exact *e = ex_from_q(r);
    bool exact_root = false;
    Exact *s = ex_sqrt(e, &exact_root);
    ex_free(e);
    if (!s) return NULL;
    BigRat *out = NULL;
    if (exact_root) out = ex_to_q(s);
    ex_free(s);
    BigRat *z2 = br0();
    bool nonneg = out && bq_cmp(out, z2) >= 0;
    bq_free(z2);
    if (nonneg) return out;
    if (out) bq_free(out);
    return NULL;
}

static int sqrt_exponent(const Sym *node)
{
    // +1 for exponent 1/2, -1 for exponent -1/2, 0 otherwise.
    if (!node || node->kind != SYM_POW || node->args[1]->kind != SYM_NUM) return 0;
    BigRat *er = sym_rational(node->args[1]);
    if (!er) return 0;
    BigRat *half = bq_from_i64(1, 2);
    BigRat *neg = bq_neg(half);
    int sign = 0;
    if (bq_cmp(er, half) == 0) sign = 1;
    else if (bq_cmp(er, neg) == 0) sign = -1;
    bq_free(neg);
    bq_free(half);
    return sign;
}

// Require every square-root atom to share one quadratic radicand.
static bool scan_sqrt_atoms(const Sym *s, const char *var, Sym **base_out,
                            bool *has_plus, bool *has_minus)
{
    if (!s) return true;
    int sign = sqrt_exponent(s);
    if (sign != 0)
    {
        bool ok = false;
        QPoly *bp = sym_to_qpoly(s->args[0], var, &ok);
        bool quad = ok && bp && bp->deg == 2;
        if (bp) qp_free(bp);
        if (quad)
        {
            if (!*base_out) *base_out = (Sym *) s->args[0];
            else if (!sym_struct_eq(*base_out, s->args[0])) return false;
            if (sign > 0) *has_plus = true; else *has_minus = true;
            return true;  // do not descend into the radicand
        }
    }
    for (size_t i = 0; i < s->nargs; i++)
        if (!scan_sqrt_atoms(s->args[i], var, base_out, has_plus, has_minus)) return false;
    return true;
}

static bool chart_build(const Sym *f, const char *var, Chart *ch)
{
    memset(ch, 0, sizeof(*ch));
    Sym *base = NULL;
    bool hp = false, hm = false;
    if (!scan_sqrt_atoms(f, var, &base, &hp, &hm)) return false;
    if (!base || (!hp && !hm)) return false;

    bool ok = false;
    QPoly *bp = sym_to_qpoly(base, var, &ok);
    if (!ok || !bp || bp->deg != 2)
    {
        if (bp) qp_free(bp);
        return false;
    }
    ch->a = bq_copy(bp->coeffs[2]);
    ch->b = bq_copy(bp->coeffs[1]);
    ch->c = bq_copy(bp->coeffs[0]);
    qp_free(bp);
    ch->base = base;
    ch->var = var;

    BigRat *ra = rat_sqrt(ch->a);
    if (ra) { ch->kind = 1; ch->root = ra; return true; }
    BigRat *rc = rat_sqrt(ch->c);
    if (rc) { ch->kind = 2; ch->root = rc; return true; }
    chart_free(ch);
    return false;
}

// x(u) as a rational function of u.
static Sym *chart_x(const Chart *ch, const Sym *u)
{
    Sym *u2 = sym_pow(sym_ref((Sym *) u), sym_int(2));
    Sym *num, *den;
    if (ch->kind == 1)
    {
        // sqrt = root*x + u  =>  x = (u^2 - c) / (b - 2 root u)
        num = sym_sub(u2, sym_num(ex_from_q(ch->c)));
        BigRat *two = bq_from_i64(2, 1);
        BigRat *two_root = bq_mul(ch->root, two);
        bq_free(two);
        den = sym_sub(sym_num(ex_from_q(ch->b)),
                      sym_mul(sym_num(ex_from_q(two_root)), sym_ref((Sym *) u)));
        bq_free(two_root);
    }
    else
    {
        // sqrt = u*x + root  =>  x = (2 root u - b) / (a - u^2)
        BigRat *two = bq_from_i64(2, 1);
        BigRat *two_root = bq_mul(ch->root, two);
        bq_free(two);
        num = sym_sub(sym_mul(sym_num(ex_from_q(two_root)), sym_ref((Sym *) u)),
                      sym_num(ex_from_q(ch->b)));
        bq_free(two_root);
        den = sym_sub(sym_num(ex_from_q(ch->a)), u2);
    }
    return sym_div(num, den);
}

static Sym *chart_sqrt(const Chart *ch, const Sym *u, const Sym *x_u)
{
    if (ch->kind == 1)
        return sym_mul(sym_num(ex_from_q(ch->root)),
                       sym_add(sym_ref((Sym *) x_u), sym_ref((Sym *) u)));
    return sym_add(sym_mul(sym_ref((Sym *) u), sym_ref((Sym *) x_u)),
                   sym_num(ex_from_q(ch->root)));
}

static Sym *chart_apply(const Sym *e, const Chart *ch, const Sym *x_u, const Sym *sqrt_u);

// Replace sqrt(radicand) by sqrt_u, 1/sqrt(radicand) by 1/sqrt_u and x by x_u.
static Sym *chart_apply(const Sym *e, const Chart *ch, const Sym *x_u, const Sym *sqrt_u)
{
    if (!e) return sym_int(0);

    if (e->kind == SYM_POW && ch->base && sym_struct_eq(e->args[0], ch->base))
    {
        int sign = sqrt_exponent(e);
        if (sign > 0) return sym_ref((Sym *) sqrt_u);
        if (sign < 0) return sym_div(sym_int(1), sym_ref((Sym *) sqrt_u));
    }
    if (e->kind == SYM_VAR && strcmp(e->name, ch->var) == 0)
        return sym_ref((Sym *) x_u);
    if (e->kind == SYM_NUM || e->kind == SYM_VAR || e->kind == SYM_OBJ)
        return sym_ref((Sym *) e);

    Sym **args = (Sym **) malloc((e->nargs ? e->nargs : 1) * sizeof(Sym *));
    for (size_t i = 0; i < e->nargs; i++)
        args[i] = chart_apply(e->args[i], ch, x_u, sqrt_u);

    switch (e->kind)
    {
        case SYM_ADD: { Sym *r = sym_add_n(args, e->nargs); free(args); return r; }
        case SYM_MUL: { Sym *r = sym_mul_n(args, e->nargs); free(args); return r; }
        case SYM_POW: { Sym *r = sym_pow(args[0], args[1]); free(args); return r; }
        case SYM_FUNC: return sym_func(e->name, args, e->nargs);
        case SYM_REL: return sym_rel(e->name, args[0], args[1]);
        case SYM_LIST: return sym_list(args, e->nargs);
        case SYM_MATRIX:
        {
            size_t rows = (size_t) (uintptr_t) e->obj;
            return sym_matrix(rows, rows ? e->nargs / rows : 0, args);
        }
        default: break;
    }
    for (size_t i = 0; i < e->nargs; i++) sym_free(args[i]);
    free(args);
    return sym_ref((Sym *) e);
}

static size_t sym_nodes(const Sym *s)
{
    if (!s) return 0;
    size_t n = 1;
    for (size_t i = 0; i < s->nargs; i++) n += sym_nodes(s->args[i]);
    return n;
}

static Sym *integrate_radical_euler(const Sym *f, const Sym *var)
{
    Chart ch;
    if (!chart_build(f, var->name, &ch)) return NULL;

    Sym *u = sym_var("__u");
    Sym *x_u = chart_x(&ch, u);
    Sym *sqrt_u = chart_sqrt(&ch, u, x_u);

    Sym *f_u = chart_apply(f, &ch, x_u, sqrt_u);
    Sym *dx = sym_diff(x_u, "__u");
    Sym *g = sym_mul(f_u, dx);
    Sym *g_s = sym_simplify(g);

    QPoly *num = NULL, *den = NULL;
    if (!parse_rational(g_s, "__u", &num, &den))
    {
        sym_free(g_s); sym_free(g);
        sym_free(sqrt_u); sym_free(x_u); sym_free(u);
        chart_free(&ch);
        return NULL;
    }

    Sym *F_u = integrate_rational_qp(num, den, u, NULL);
    qp_free(num);
    qp_free(den);

    Sym *res = NULL;
    if (F_u)
    {
        Sym *rad = sym_sqrt(sym_ref(ch.base));
        Sym *back;
        if (ch.kind == 1)
        {
            // u = sqrt(radicand)/root - x
            Sym *sq = sym_div(rad, sym_num(ex_from_q(ch.root)));
            back = sym_sub(sq, sym_ref((Sym *) var));
        }
        else
        {
            // u = (sqrt(radicand) - root)/x
            back = sym_div(sym_sub(rad, sym_num(ex_from_q(ch.root))),
                           sym_ref((Sym *) var));
        }
        res = sym_substitute(F_u, "__u", back);
        sym_free(back);
        res = sym_simplify(res);
        sym_free(F_u);
    }

    sym_free(g_s); sym_free(g);
    sym_free(sqrt_u); sym_free(x_u); sym_free(u);
    chart_free(&ch);
    return res;
}

// Exact verification inside the Euler chart.
static bool chart_identity(const Sym *F, const Sym *f, const char *var)
{
    Chart ch;
    if (!chart_build(f, var, &ch)) return false;

    Sym *u = sym_var("__u");
    Sym *x_u = chart_x(&ch, u);
    Sym *sqrt_u = chart_sqrt(&ch, u, x_u);

    Sym *F_u = chart_apply(F, &ch, x_u, sqrt_u);
    Sym *f_u = chart_apply(f, &ch, x_u, sqrt_u);
    Sym *dx = sym_diff(x_u, "__u");
    Sym *g = sym_simplify(sym_mul(f_u, dx));
    // Bounded certificate: the chart identity is an exact rational identity,
    // but normalising very large nested fractions is super-linear.  Refuse
    // (rather than return unverified) when the certificate would be too big.
    if (sym_nodes(F_u) + sym_nodes(g) > 150)
    {
        sym_free(F_u); sym_free(g);
        sym_free(sqrt_u); sym_free(x_u); sym_free(u);
        chart_free(&ch);
        return false;
    }
    Sym *dF = sym_diff(F_u, "__u");
    Sym *diff = sym_sub(dF, g);   // consumes both

    bool ok = rational_zero(diff, "__u");
    if (!ok)
    {
        Sym *s = sym_simplify(diff);
        ok = sym_is_zero(s);
        sym_free(s);
    }

    sym_free(diff);
    sym_free(sqrt_u); sym_free(x_u); sym_free(u);
    chart_free(&ch);
    return ok;
}

// ---------------------------------------------------------------------------
// Public verification
// ---------------------------------------------------------------------------
bool risch_verify(const Sym *F, const Sym *f, const char *var)
{
    if (!F || !f || !var) return false;

    Sym *d = sym_diff(F, var);
    Sym *diff = sym_sub(sym_ref(d), sym_ref((Sym *) f));
    Sym *ex = sym_expand(diff);
    Sym *s = sym_simplify(ex);
    bool ok = sym_is_zero(s);
    sym_free(s);

    if (!ok) ok = rational_zero(diff, var);
    if (!ok) ok = chart_identity(F, f, var);

    sym_free(ex);
    sym_free(diff);
    sym_free(d);
    return ok;
}

// ---------------------------------------------------------------------------
// Dispatch
// ---------------------------------------------------------------------------
static Sym *risch_dispatch(const Sym *f, const Sym *var, bool *elementary);

static Sym *risch_add_terms(const Sym *f, const Sym *var, bool *elementary)
{
    Sym **parts = (Sym **) malloc(f->nargs * sizeof(Sym *));
    bool ok = true;
    for (size_t i = 0; i < f->nargs && ok; i++)
    {
        bool el = true;
        parts[i] = risch_dispatch(f->args[i], var, &el);
        if (!parts[i])
        {
            ok = false;
            if (!el && elementary) *elementary = false;
            for (size_t j = 0; j < i; j++) sym_free(parts[j]);
        }
    }
    Sym *res = NULL;
    if (ok) res = sym_add_n(parts, f->nargs);
    free(parts);
    return res;
}

static Sym *risch_dispatch(const Sym *f, const Sym *var, bool *elementary)
{
    if (!f) return sym_int(0);

    if (f->kind == SYM_ADD) return risch_add_terms(f, var, elementary);

    if (f->kind == SYM_MUL && f->nargs >= 2 && f->args[0]->kind == SYM_NUM)
    {
        Sym **rests = (Sym **) malloc((f->nargs - 1) * sizeof(Sym *));
        for (size_t i = 1; i < f->nargs; i++) rests[i - 1] = sym_ref((Sym *) f->args[i]);
        Sym *rest = sym_mul_n(rests, f->nargs - 1);
        free(rests);
        bool el = true;
        Sym *inner = risch_dispatch(rest, var, &el);
        sym_free(rest);
        if (inner) return sym_mul(sym_num(ex_copy(f->args[0]->num)), inner);
        if (!el && elementary) *elementary = false;
        return NULL;
    }

    // Rational function (includes plain polynomials).
    QPoly *num = NULL, *den = NULL;
    if (parse_rational(f, var->name, &num, &den))
    {
        Sym *r = integrate_rational_qp(num, den, var, NULL);
        qp_free(num);
        qp_free(den);
        if (r) return r;
    }

    // p(x) exp(q(x)): Risch's exponential case.
    Sym *r = integrate_exponential_risch(f, var, elementary);
    if (r) return r;

    // Quadratic radicals by Euler substitution.
    r = integrate_radical_euler(f, var);
    if (r) return r;

    return NULL;
}

Sym *risch_integrate(const Sym *expr, const char *var, bool *elementary)
{
    if (elementary) *elementary = true;
    if (!expr || !var) return NULL;

    Sym *v = sym_var(var);
    Sym *simp = sym_simplify(expr);

    bool el = true;
    Sym *res = risch_dispatch(simp, v, &el);
    sym_free(simp);
    sym_free(v);

    if (!res)
    {
        if (elementary && !el) *elementary = false;
        return NULL;
    }
    if (!risch_verify(res, expr, var))
    {
        sym_free(res);
        if (elementary && !el) *elementary = false;
        return NULL;
    }
    return res;
}
