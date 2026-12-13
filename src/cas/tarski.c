#define _GNU_SOURCE
#include <cas/tarski.h>

#include <stdlib.h>
#include <string.h>

// ============================================================================
// Exact decision procedure for quantifier-free formulas over (R,+,*,<)
// in one variable.  See src/include/cas/tarski.h for the algorithm outline.
// All arithmetic is rational; no floating point is used anywhere.
// ============================================================================

typedef struct
{
    BigRat *lo;
    BigRat *hi;
} RootInterval;

typedef struct
{
    RootInterval *v;
    size_t n;
    size_t cap;
} RootList;

static BigRat *rat(long n, long d)
{
    return bq_from_i64(n, d);
}

static BigRat *midpoint(const BigRat *a, const BigRat *b)
{
    BigRat *sum = bq_add(a, b);
    BigRat *two = rat(2, 1);
    bool ok = false;
    BigRat *m = bq_div(sum, two, &ok);
    bq_free(sum);
    bq_free(two);
    return ok ? m : rat(0, 1);
}

// Sign of p at the rational point x: -1, 0, +1.  A null polynomial is 0.
static int poly_sign_at(const QPoly *p, const BigRat *x)
{
    BigRat *v = qp_eval_rat(p, x);
    int s = bi_is_zero(v->num) ? 0 : v->num->sign;
    bq_free(v);
    return s;
}

static QPoly *poly_one(void)
{
    BigRat **c = (BigRat **) malloc(sizeof(BigRat *));
    c[0] = rat(1, 1);
    QPoly *p = qp_from_coeffs(c, 1);
    bq_free(c[0]);
    free(c);
    return p;
}

// Cauchy bound: every real root r of a monic p satisfies |r| < 1 + max|a_i|.
static BigRat *root_bound(const QPoly *p)
{
    BigRat *maxv = rat(0, 1);
    for (size_t i = 0; i < p->deg; i++)
    {
        BigRat *a = bq_abs(p->coeffs[i]);
        if (bq_cmp(a, maxv) > 0)
        {
            bq_free(maxv);
            maxv = a;
        }
        else
        {
            bq_free(a);
        }
    }
    BigRat *one = rat(1, 1);
    BigRat *b = bq_add(one, maxv);
    bq_free(one);
    bq_free(maxv);
    return b;
}

static void roots_push(RootList *list, const BigRat *lo, const BigRat *hi)
{
    if (list->n == list->cap)
    {
        list->cap = list->cap ? list->cap * 2 : 8;
        list->v = (RootInterval *) realloc(list->v, list->cap * sizeof(RootInterval));
        if (!list->v) abort();
    }
    list->v[list->n].lo = bq_copy(lo);
    list->v[list->n].hi = bq_copy(hi);
    list->n++;
}

static void roots_free(RootList *list)
{
    for (size_t i = 0; i < list->n; i++)
    {
        bq_free(list->v[i].lo);
        bq_free(list->v[i].hi);
    }
    free(list->v);
    list->v = NULL;
    list->n = list->cap = 0;
}

// Isolate the real roots of the square-free polynomial `sqf` inside (lo, hi).
// Endpoints are never roots (guaranteed by the construction below), so a
// Sturm count is the number of distinct roots in the open interval.  The left
// and right halves are visited in order, so `out` ends up sorted.
static void isolate_roots(const QPoly *sqf, const BigRat *lo, const BigRat *hi,
                          RootList *out)
{
    int count = qp_sturm_count(sqf, lo, hi);
    if (count <= 0) return;
    if (count == 1)
    {
        roots_push(out, lo, hi);
        return;
    }

    BigRat *mid = midpoint(lo, hi);
    // A split point that is itself a root would make the half-open Sturm count
    // ambiguous; move it towards lo, which is never a root.
    while (poly_sign_at(sqf, mid) == 0)
    {
        BigRat *next = midpoint(lo, mid);
        bq_free(mid);
        mid = next;
    }

    isolate_roots(sqf, lo, mid, out);
    isolate_roots(sqf, mid, hi, out);
    bq_free(mid);
}

static bool rel_holds(TarskiRel rel, int sign)
{
    switch (rel)
    {
        case TARSKI_LT: return sign < 0;
        case TARSKI_LE: return sign <= 0;
        case TARSKI_GT: return sign > 0;
        case TARSKI_GE: return sign >= 0;
        case TARSKI_EQ: return sign == 0;
        case TARSKI_NE: return sign != 0;
    }
    return false;
}

// Truth value of every constraint at an exact rational point.
static bool all_hold_at_point(const TarskiSystem *sys, const BigRat *x)
{
    for (size_t i = 0; i < sys->n; i++)
    {
        const TarskiConstraint *c = &sys->cons[i];
        if (!rel_holds(c->rel, poly_sign_at(c->poly, x))) return false;
    }
    return true;
}

// Truth value of every constraint at the single root alpha of U isolated by
// [lo, hi].  A constraint polynomial vanishes at alpha iff alpha is one of its
// roots, which a Sturm count on the square-free part decides; otherwise its
// sign is constant on the isolating interval.
static bool all_hold_at_root(const TarskiSystem *sys, QPoly **sqf,
                             const BigRat *lo, const BigRat *hi)
{
    BigRat *probe = midpoint(lo, hi);
    bool holds = true;
    for (size_t i = 0; i < sys->n && holds; i++)
    {
        const TarskiConstraint *c = &sys->cons[i];
        int sign;
        if (sqf[i] && !sqf[i]->is_zero && sqf[i]->deg > 0 &&
            qp_sturm_count(sqf[i], lo, hi) == 1)
            sign = 0;
        else
            sign = poly_sign_at(c->poly, probe);
        holds = rel_holds(c->rel, sign);
    }
    bq_free(probe);
    return holds;
}

bool tarski_decide(const TarskiSystem *sys)
{
    if (!sys || sys->n == 0) return true; // empty conjunction is true
    if (!sys->cons) return false;

    size_t n = sys->n;
    QPoly **sqf = (QPoly **) calloc(n, sizeof(QPoly *));
    if (!sqf) abort();

    // U = square-free lcm of all constraint polynomials: every root that can
    // change any constraint's sign is a root of U, exactly once.
    QPoly *u = poly_one();
    for (size_t i = 0; i < n; i++)
    {
        sqf[i] = qp_squarefree(sys->cons[i].poly);
        if (!sqf[i] || sqf[i]->is_zero || sqf[i]->deg == 0) continue;
        QPoly *g = qp_gcd(u, sqf[i]);
        QPoly *q = NULL;
        qp_divmod(sqf[i], g, &q, NULL);
        QPoly *next = qp_mul(u, q);
        qp_free(u);
        qp_free(g);
        qp_free(q);
        u = next;
    }

    bool result = false;

    if (u->is_zero || u->deg == 0)
    {
        // No constraint has a real root: the whole line is one cell.
        BigRat *x = rat(0, 1);
        result = all_hold_at_point(sys, x);
        bq_free(x);
    }
    else
    {
        BigRat *bound = root_bound(u);
        BigRat *neg_bound = bq_neg(bound);
        RootList roots = {0};
        isolate_roots(u, neg_bound, bound, &roots);

        if (roots.n == 0)
        {
            BigRat *x = rat(0, 1);
            result = all_hold_at_point(sys, x);
            bq_free(x);
        }
        else
        {
            // Open cells: (-B, r1), (r1, r2), ..., (rk, B).
            BigRat *sample = midpoint(neg_bound, roots.v[0].lo);
            result = all_hold_at_point(sys, sample);
            bq_free(sample);
            for (size_t i = 1; i < roots.n && !result; i++)
            {
                sample = midpoint(roots.v[i - 1].hi, roots.v[i].lo);
                result = all_hold_at_point(sys, sample);
                bq_free(sample);
            }
            if (!result)
            {
                sample = midpoint(roots.v[roots.n - 1].hi, bound);
                result = all_hold_at_point(sys, sample);
                bq_free(sample);
            }

            // Point cells: the roots themselves.
            for (size_t i = 0; i < roots.n && !result; i++)
                result = all_hold_at_root(sys, sqf, roots.v[i].lo, roots.v[i].hi);
        }

        roots_free(&roots);
        bq_free(neg_bound);
        bq_free(bound);
    }

    for (size_t i = 0; i < n; i++) qp_free(sqf[i]);
    free(sqf);
    qp_free(u);
    return result;
}

bool tarski_satisfiable(const TarskiConstraint *cons, size_t n)
{
    TarskiSystem sys = { cons, n };
    return tarski_decide(&sys);
}

static TarskiRel negate_rel(TarskiRel rel)
{
    switch (rel)
    {
        case TARSKI_LT: return TARSKI_GE;
        case TARSKI_LE: return TARSKI_GT;
        case TARSKI_GT: return TARSKI_LE;
        case TARSKI_GE: return TARSKI_LT;
        case TARSKI_EQ: return TARSKI_NE;
        case TARSKI_NE: return TARSKI_EQ;
    }
    return TARSKI_NE;
}

bool tarski_implies(const TarskiConstraint *premise, size_t np,
                    const TarskiConstraint *conclusion, size_t nc)
{
    size_t n = np + nc;
    if (n == 0) return true;
    TarskiConstraint *all = (TarskiConstraint *) malloc(n * sizeof(TarskiConstraint));
    if (!all) abort();
    for (size_t i = 0; i < np; i++) all[i] = premise[i];
    for (size_t i = 0; i < nc; i++)
    {
        all[np + i].poly = conclusion[i].poly;
        all[np + i].rel = negate_rel(conclusion[i].rel);
    }
    TarskiSystem sys = { all, n };
    bool unsat = !tarski_decide(&sys);
    free(all);
    return unsat;
}
