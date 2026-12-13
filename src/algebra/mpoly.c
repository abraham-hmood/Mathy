#define _GNU_SOURCE
#include <algebra/algebra.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Multivariate polynomials over Q with monomial orders, division, S-polynomials
// and Buchberger's algorithm producing a reduced Gröbner basis.
// ============================================================================

static MPoly *mp_new(size_t num_vars, const char vars[][32], MonomialOrder order)
{
    MPoly *p = (MPoly *) calloc(1, sizeof(MPoly));
    p->num_vars = num_vars > MPOLY_MAX_VARS ? MPOLY_MAX_VARS : num_vars;
    p->order = order;
    for (size_t i = 0; i < p->num_vars; i++)
        snprintf(p->var_names[i], sizeof(p->var_names[i]), "%s", vars ? vars[i] : "x");
    return p;
}

MPoly *mp_zero(size_t num_vars, const char vars[][32], MonomialOrder order)
{
    return mp_new(num_vars, vars, order);
}

MPoly *mp_const(const BigRat *c, size_t num_vars, const char vars[][32], MonomialOrder order)
{
    MPoly *p = mp_new(num_vars, vars, order);
    if (c && !bq_is_zero(c))
    {
        p->terms = (MTerm *) calloc(1, sizeof(MTerm));
        p->cap = 1;
        p->count = 1;
        p->terms[0].coeff = bq_copy(c);
        memset(p->terms[0].exp, 0, sizeof(p->terms[0].exp));
    }
    return p;
}

MPoly *mp_var(size_t var_idx, size_t num_vars, const char vars[][32], MonomialOrder order)
{
    MPoly *p = mp_new(num_vars, vars, order);
    BigRat *one = bq_from_i64(1, 1);
    p->terms = (MTerm *) calloc(1, sizeof(MTerm));
    p->cap = 1;
    p->count = 1;
    p->terms[0].coeff = one;
    memset(p->terms[0].exp, 0, sizeof(p->terms[0].exp));
    if (var_idx < MPOLY_MAX_VARS) p->terms[0].exp[var_idx] = 1;
    return p;
}

MPoly *mp_copy(const MPoly *p)
{
    if (!p) return NULL;
    MPoly *r = mp_new(p->num_vars, p->var_names, p->order);
    if (p->count)
    {
        r->terms = (MTerm *) calloc(p->count, sizeof(MTerm));
        r->cap = p->count;
        r->count = p->count;
        for (size_t i = 0; i < p->count; i++)
        {
            r->terms[i].coeff = bq_copy(p->terms[i].coeff);
            memcpy(r->terms[i].exp, p->terms[i].exp, sizeof(p->terms[i].exp));
        }
    }
    return r;
}

void mp_free(MPoly *p)
{
    if (!p) return;
    for (size_t i = 0; i < p->count; i++) bq_free(p->terms[i].coeff);
    free(p->terms);
    free(p);
}

bool mp_is_zero(const MPoly *p) { return !p || p->count == 0; }

bool mp_is_const(const MPoly *p)
{
    if (!p || p->count == 0) return true;
    if (p->count > 1) return false;
    for (size_t i = 0; i < MPOLY_MAX_VARS; i++) if (p->terms[0].exp[i]) return false;
    return true;
}

static void mp_ensure(MPoly *p, size_t need)
{
    if (p->cap >= need) return;
    size_t cap = p->cap ? p->cap * 2 : 4;
    while (cap < need) cap *= 2;
    p->terms = (MTerm *) realloc(p->terms, cap * sizeof(MTerm));
    if (!p->terms) abort();
    p->cap = cap;
}

void mp_add_term(MPoly *p, const BigRat *c, const uint32_t *exp)
{
    if (!p || !c || bq_is_zero(c)) return;
    mp_ensure(p, p->count + 1);
    MTerm *t = &p->terms[p->count++];
    t->coeff = bq_copy(c);
    if (exp) memcpy(t->exp, exp, sizeof(t->exp));
    else memset(t->exp, 0, sizeof(t->exp));
}

// Compare monomials: >0 when a is greater than b in the ring's order.
static int exp_cmp(const MPoly *ring, const uint32_t *a, const uint32_t *b)
{
    size_t n = ring->num_vars;
    switch (ring->order)
    {
        case MONO_LEX:
            for (size_t i = 0; i < n; i++)
                if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
            return 0;
        case MONO_GRLEX:
        {
            uint64_t da = 0, db = 0;
            for (size_t i = 0; i < n; i++) { da += a[i]; db += b[i]; }
            if (da != db) return da > db ? 1 : -1;
            for (size_t i = 0; i < n; i++)
                if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
            return 0;
        }
        case MONO_GREVLEX:
        {
            uint64_t da = 0, db = 0;
            for (size_t i = 0; i < n; i++) { da += a[i]; db += b[i]; }
            if (da != db) return da > db ? 1 : -1;
            for (size_t i = n; i-- > 0;)
                if (a[i] != b[i]) return a[i] < b[i] ? 1 : -1;
            return 0;
        }
    }
    return 0;
}

void mp_normalize(MPoly *p)
{
    if (!p) return;
    // Insertion sort descending by monomial.
    for (size_t i = 1; i < p->count; i++)
    {
        MTerm key = p->terms[i];
        size_t j = i;
        while (j > 0 && exp_cmp(p, p->terms[j - 1].exp, key.exp) < 0)
        {
            p->terms[j] = p->terms[j - 1];
            j--;
        }
        p->terms[j] = key;
    }
    // Combine equal monomials.
    size_t out = 0;
    for (size_t i = 0; i < p->count;)
    {
        size_t j = i + 1;
        BigRat *sum = p->terms[i].coeff;
        while (j < p->count && memcmp(p->terms[i].exp, p->terms[j].exp, sizeof(p->terms[i].exp)) == 0)
        {
            BigRat *t = bq_add(sum, p->terms[j].coeff);
            bq_free(sum);
            bq_free(p->terms[j].coeff);
            sum = t;
            j++;
        }
        if (bq_is_zero(sum))
        {
            bq_free(sum);
        }
        else
        {
            p->terms[out].coeff = sum;
            memcpy(p->terms[out].exp, p->terms[i].exp, sizeof(p->terms[i].exp));
            out++;
        }
        i = j;
    }
    p->count = out;
}

char *mp_to_str(const MPoly *p)
{
    if (!p || p->count == 0) return strdup("0");
    size_t cap = 128 + p->count * (p->num_vars * 64 + 48);
    char *out = (char *) malloc(cap);
    out[0] = '\0';
    size_t len = 0;
    for (size_t i = 0; i < p->count; i++)
    {
        const MTerm *t = &p->terms[i];
        char *cs = bq_to_str(t->coeff);
        bool neg = cs[0] == '-';
        const char *abs_cs = neg ? cs + 1 : cs;
        bool unit = strcmp(abs_cs, "1") == 0;
        char term[512];
        term[0] = '\0';
        size_t tl = 0;
        if (!unit)
        {
            tl += (size_t) snprintf(term + tl, sizeof(term) - tl, "%s", abs_cs);
        }
        for (size_t v = 0; v < p->num_vars; v++)
        {
            if (!t->exp[v]) continue;
            const char *sep = tl > 0 ? "*" : "";
            if (t->exp[v] == 1)
                tl += (size_t) snprintf(term + tl, sizeof(term) - tl, "%s%s", sep, p->var_names[v]);
            else
                tl += (size_t) snprintf(term + tl, sizeof(term) - tl, "%s%s^%u", sep, p->var_names[v], t->exp[v]);
        }
        if (tl == 0) snprintf(term, sizeof(term), "1");

        const char *op = i == 0 ? (neg ? "-" : "") : (neg ? " - " : " + ");
        len += (size_t) snprintf(out + len, cap - len, "%s%s", op, term);
        free(cs);
    }
    return out;
}

MPoly *mp_neg(const MPoly *p)
{
    MPoly *r = mp_copy(p);
    for (size_t i = 0; i < r->count; i++)
    {
        BigRat *n = bq_neg(r->terms[i].coeff);
        bq_free(r->terms[i].coeff);
        r->terms[i].coeff = n;
    }
    return r;
}

MPoly *mp_add(const MPoly *a, const MPoly *b)
{
    if (!a) return mp_copy(b);
    if (!b) return mp_copy(a);
    MPoly *r = mp_copy(a);
    for (size_t i = 0; i < b->count; i++)
        mp_add_term(r, b->terms[i].coeff, b->terms[i].exp);
    mp_normalize(r);
    return r;
}

MPoly *mp_sub(const MPoly *a, const MPoly *b)
{
    MPoly *nb = mp_neg(b);
    MPoly *r = mp_add(a, nb);
    mp_free(nb);
    return r;
}

MPoly *mp_mul(const MPoly *a, const MPoly *b)
{
    if (!a || !b || a->count == 0 || b->count == 0) return mp_zero(a ? a->num_vars : 0, NULL, MONO_LEX);
    MPoly *r = mp_new(a->num_vars, a->var_names, a->order);
    mp_ensure(r, a->count * b->count + 1);
    for (size_t i = 0; i < a->count; i++)
    {
        for (size_t j = 0; j < b->count; j++)
        {
            BigRat *c = bq_mul(a->terms[i].coeff, b->terms[j].coeff);
            uint32_t exp[MPOLY_MAX_VARS];
            for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
                exp[v] = a->terms[i].exp[v] + b->terms[j].exp[v];
            mp_add_term(r, c, exp);
            bq_free(c);
        }
    }
    mp_normalize(r);
    return r;
}

MPoly *mp_pow_u32(const MPoly *a, uint32_t e)
{
    MPoly *r = mp_const(NULL, a->num_vars, a->var_names, a->order);
    BigRat *one = bq_from_i64(1, 1);
    MPoly *acc = mp_const(one, a->num_vars, a->var_names, a->order);
    bq_free(one);
    mp_free(r);

    MPoly *base = mp_copy(a);
    // Special case: exponent 0 -> 1
    MPoly *res = acc;
    uint32_t n = e;
    while (n > 0)
    {
        if (n & 1)
        {
            MPoly *t = mp_mul(res, base);
            mp_free(res);
            res = t;
        }
        n >>= 1;
        if (n)
        {
            MPoly *t = mp_mul(base, base);
            mp_free(base);
            base = t;
        }
    }
    mp_free(base);
    return res;
}

MPoly *mp_monic(const MPoly *p)
{
    MPoly *r = mp_copy(p);
    if (r->count == 0) return r;
    BigRat *lc = bq_copy(r->terms[0].coeff);
    if (bq_is_one(lc)) { bq_free(lc); return r; }
    for (size_t i = 0; i < r->count; i++)
    {
        bool ok = false;
        BigRat *q = bq_div(r->terms[i].coeff, lc, &ok);
        bq_free(r->terms[i].coeff);
        r->terms[i].coeff = (q && ok) ? q : bq_from_i64(0, 1);
    }
    bq_free(lc);
    mp_normalize(r);
    return r;
}

// ---------------------------------------------------------------------------
// Leading-term helpers
// ---------------------------------------------------------------------------

static bool monomial_divides(const MPoly *ring, const uint32_t *a, const uint32_t *b)
{
    for (size_t i = 0; i < ring->num_vars; i++) if (a[i] > b[i]) return false;
    return true;
}

static void monomial_lcm(const MPoly *ring, const uint32_t *a, const uint32_t *b, uint32_t *out)
{
    for (size_t i = 0; i < MPOLY_MAX_VARS; i++) out[i] = a[i] > b[i] ? a[i] : b[i];
    (void) ring;
}

static bool monomials_coprime(const MPoly *ring, const uint32_t *a, const uint32_t *b)
{
    for (size_t i = 0; i < ring->num_vars; i++) if (a[i] && b[i]) return false;
    return true;
}

void mp_divmod(const MPoly *f, MPoly *const *divisors, size_t ndiv,
               MPoly ***quotients_out, MPoly **rem_out)
{
    if (!f)
    {
        if (quotients_out) *quotients_out = NULL;
        if (rem_out) *rem_out = NULL;
        return;
    }
    MPoly **q = (MPoly **) calloc(ndiv ? ndiv : 1, sizeof(MPoly *));
    for (size_t i = 0; i < ndiv; i++)
        q[i] = mp_zero(f->num_vars, f->var_names, f->order);
    MPoly *r = mp_zero(f->num_vars, f->var_names, f->order);
    MPoly *p = mp_copy(f);

    while (p->count > 0)
    {
        bool divided = false;
        for (size_t i = 0; i < ndiv; i++)
        {
            if (divisors[i]->count == 0) continue;
            if (!monomial_divides(p, divisors[i]->terms[0].exp, p->terms[0].exp)) continue;

            // LT(p) / LT(g_i)
            MPoly *t = mp_new(f->num_vars, f->var_names, f->order);
            bool ok = false;
            BigRat *c = bq_div(p->terms[0].coeff, divisors[i]->terms[0].coeff, &ok);
            uint32_t exp[MPOLY_MAX_VARS];
            for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
                exp[v] = p->terms[0].exp[v] - divisors[i]->terms[0].exp[v];
            mp_add_term(t, c, exp);
            bq_free(c);

            MPoly *qadd = mp_add(q[i], t);
            mp_free(q[i]);
            q[i] = qadd;

            MPoly *prod = mp_mul(t, divisors[i]);
            MPoly *next = mp_sub(p, prod);
            mp_free(prod);
            mp_free(p);
            p = next;
            mp_free(t);
            divided = true;
            break;
        }
        if (!divided)
        {
            MPoly *lt = mp_new(f->num_vars, f->var_names, f->order);
            mp_add_term(lt, p->terms[0].coeff, p->terms[0].exp);
            MPoly *nrem = mp_add(r, lt);
            mp_free(r);
            r = nrem;
            MPoly *next = mp_sub(p, lt);
            mp_free(lt);
            mp_free(p);
            p = next;
        }
    }
    mp_free(p);
    if (quotients_out) *quotients_out = q;
    else { for (size_t i = 0; i < ndiv; i++) mp_free(q[i]); free(q); }
    if (rem_out) *rem_out = r;
    else mp_free(r);
}

MPoly *mp_spoly(const MPoly *f, const MPoly *g)
{
    if (!f || !g || f->count == 0 || g->count == 0) return mp_zero(0, NULL, MONO_LEX);
    uint32_t lcm[MPOLY_MAX_VARS];
    monomial_lcm(f, f->terms[0].exp, g->terms[0].exp, lcm);

    MPoly *a = mp_new(f->num_vars, f->var_names, f->order);
    MPoly *b = mp_new(f->num_vars, f->var_names, f->order);
    BigRat *one = bq_from_i64(1, 1);
    BigRat *ca = bq_div(one, f->terms[0].coeff, NULL);
    BigRat *cb = bq_div(one, g->terms[0].coeff, NULL);
    bq_free(one);

    uint32_t ea[MPOLY_MAX_VARS], eb[MPOLY_MAX_VARS];
    for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
    {
        ea[v] = lcm[v] - f->terms[0].exp[v];
        eb[v] = lcm[v] - g->terms[0].exp[v];
    }
    mp_add_term(a, ca, ea);
    mp_add_term(b, cb, eb);
    bq_free(ca);
    bq_free(cb);

    MPoly *ma = mp_mul(a, f);
    MPoly *mb = mp_mul(b, g);
    MPoly *r = mp_sub(ma, mb);
    mp_free(a); mp_free(b); mp_free(ma); mp_free(mb);
    mp_normalize(r);
    return r;
}

// ---------------------------------------------------------------------------
// Buchberger with the product criterion and full interreduction
// ---------------------------------------------------------------------------

MPolyList *mp_list_new(void)
{
    return (MPolyList *) calloc(1, sizeof(MPolyList));
}

void mp_list_push(MPolyList *list, MPoly *p)
{
    if (!list) return;
    if (list->count >= list->cap)
    {
        list->cap = list->cap ? list->cap * 2 : 8;
        list->polys = (MPoly **) realloc(list->polys, list->cap * sizeof(MPoly *));
    }
    list->polys[list->count++] = p;
}

void mp_list_free(MPolyList *list)
{
    if (!list) return;
    for (size_t i = 0; i < list->count; i++) mp_free(list->polys[i]);
    free(list->polys);
    free(list);
}

// Reduce f modulo the basis, returning the normal form.
static MPoly *reduce_by(const MPoly *f, MPoly *const *basis, size_t n)
{
    MPoly *rem = NULL;
    mp_divmod(f, basis, n, NULL, &rem);
    return rem;
}

MPolyList *groebner_basis(const MPolyList *generators)
{
    MPolyList *basis = mp_list_new();
    if (!generators || generators->count == 0) return basis;

    // Drop zero generators and make the rest monic.
    for (size_t i = 0; i < generators->count; i++)
    {
        if (generators->polys[i]->count == 0) continue;
        MPoly *m = mp_monic(generators->polys[i]);
        // Drop duplicates modulo the current basis.
        MPoly *nf = reduce_by(m, basis->polys, basis->count);
        mp_free(m);
        if (nf->count != 0)
        {
            MPoly *mon = mp_monic(nf);
            mp_free(nf);
            mp_list_push(basis, mon);
        }
        else mp_free(nf);
    }

    typedef struct { size_t i, j; } Pair;
    size_t np = 0, capp = 0;
    Pair *pairs = NULL;

    for (size_t i = 0; i < basis->count; i++)
        for (size_t j = i + 1; j < basis->count; j++)
        {
            if (np >= capp)
            {
                capp = capp ? capp * 2 : 16;
                pairs = (Pair *) realloc(pairs, capp * sizeof(Pair));
            }
            pairs[np].i = i;
            pairs[np].j = j;
            np++;
        }

    size_t head = 0;
    while (head < np)
    {
        Pair pr = pairs[head++];
        MPoly *fi = basis->polys[pr.i];
        MPoly *fj = basis->polys[pr.j];
        if (!fi || !fj || fi->count == 0 || fj->count == 0) continue;
        if (monomials_coprime(fi, fi->terms[0].exp, fj->terms[0].exp)) continue;

        MPoly *s = mp_spoly(fi, fj);
        MPoly *nf = reduce_by(s, basis->polys, basis->count);
        mp_free(s);
        if (nf->count != 0)
        {
            MPoly *mon = mp_monic(nf);
            mp_free(nf);
            size_t newi = basis->count;
            mp_list_push(basis, mon);
            for (size_t k = 0; k < newi; k++)
            {
                if (np >= capp)
                {
                    capp = capp ? capp * 2 : 16;
                    pairs = (Pair *) realloc(pairs, capp * sizeof(Pair));
                }
                pairs[np].i = k;
                pairs[np].j = newi;
                np++;
            }
        }
        else mp_free(nf);
    }
    free(pairs);

    // Interreduce: every element reduced by all the others.
    for (size_t i = 0; i < basis->count; i++)
    {
        MPoly **others = (MPoly **) malloc((basis->count ? basis->count : 1) * sizeof(MPoly *));
        size_t n = 0;
        for (size_t j = 0; j < basis->count; j++)
            if (j != i && basis->polys[j]->count) others[n++] = basis->polys[j];
        MPoly *nf = reduce_by(basis->polys[i], others, n);
        free(others);
        if (nf->count == 0)
        {
            mp_free(nf);
            mp_free(basis->polys[i]);
            for (size_t k = i + 1; k < basis->count; k++) basis->polys[k - 1] = basis->polys[k];
            basis->count--;
            i--;
            continue;
        }
        MPoly *mon = mp_monic(nf);
        mp_free(nf);
        mp_free(basis->polys[i]);
        basis->polys[i] = mon;
    }

    return basis;
}

// ---------------------------------------------------------------------------
// Univariate extraction and rational roots
// ---------------------------------------------------------------------------

QPoly *mp_to_qpoly(const MPoly *p, size_t var_idx, bool *is_univariate)
{
    if (is_univariate) *is_univariate = true;
    if (!p) return qp_zero();
    size_t deg = 0;
    for (size_t i = 0; i < p->count; i++)
    {
        for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
        {
            if (v == var_idx) continue;
            if (p->terms[i].exp[v] != 0)
            {
                if (is_univariate) *is_univariate = false;
                return NULL;
            }
        }
        if (p->terms[i].exp[var_idx] > deg) deg = p->terms[i].exp[var_idx];
    }
    BigRat **c = (BigRat **) calloc(deg + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= deg; i++) c[i] = bq_from_i64(0, 1);
    for (size_t i = 0; i < p->count; i++)
    {
        size_t e = p->terms[i].exp[var_idx];
        BigRat *sum = bq_add(c[e], p->terms[i].coeff);
        bq_free(c[e]);
        c[e] = sum;
    }
    QPoly *q = qp_from_coeffs(c, deg + 1);
    for (size_t i = 0; i <= deg; i++) bq_free(c[i]);
    free(c);
    return q;
}

static size_t divisors_i64(uint64_t n, uint64_t *out, size_t max)
{
    size_t cnt = 0;
    if (n == 0) return 0;
    for (uint64_t d = 1; d * d <= n && cnt + 2 <= max; d++)
    {
        if (n % d == 0)
        {
            out[cnt++] = d;
            if (d != n / d) out[cnt++] = n / d;
        }
    }
    return cnt;
}

BigRat **qpoly_rational_roots(const QPoly *p, size_t *out_count)
{
    if (out_count) *out_count = 0;
    if (!p || p->is_zero || p->deg == 0) return NULL;

    // Clear denominators to integers.
    BigInt *den_lcm = bi_from_i64(1);
    for (size_t i = 0; i <= p->deg; i++)
    {
        BigRat *cc = bq_copy(p->coeffs[i]);
        BigInt *d = bi_copy(cc->den);
        bq_free(cc);
        BigInt *g = bi_gcd(den_lcm, d);
        BigInt *l = bi_mul(den_lcm, bi_div(d, g));
        // lcm(a,b) = a / gcd(a,b) * b
        bi_free(den_lcm);
        den_lcm = l;
        bi_free(g);
        bi_free(d);
    }

    BigInt **ai = (BigInt **) calloc(p->deg + 1, sizeof(BigInt *));
    bool fits = true;
    for (size_t i = 0; i <= p->deg; i++)
    {
        BigInt *l = bi_div(den_lcm, p->coeffs[i]->den);
        ai[i] = bi_mul(p->coeffs[i]->num, l);
        bi_free(l);
        if (!bi_to_i64(ai[i], NULL)) { /* may still fit through abs */ }
    }

    // a0 = 0 -> 0 is a root; factor out x.
    size_t max_roots = p->deg;
    BigRat **roots = (BigRat **) calloc(max_roots ? max_roots : 1, sizeof(BigRat *));
    size_t cnt = 0;

    int64_t a0 = 0, an = 0;
    bool ok0 = false, okn = false;
    a0 = bi_to_i64(ai[0], &ok0);
    an = bi_to_i64(ai[p->deg], &okn);
    if (!ok0 || !okn) fits = false;

    if (fits)
    {
        uint64_t ps[1024], qs[1024];
        size_t np = divisors_i64((uint64_t) (a0 < 0 ? -a0 : a0), ps, 1024);
        size_t nq = divisors_i64((uint64_t) (an < 0 ? -an : an), qs, 1024);
        if (a0 == 0)
        {
            ps[np++] = 0;
        }
        for (size_t i = 0; i < np; i++)
        {
            for (size_t j = 0; j < nq; j++)
            {
                if (qs[j] == 0) continue;
                for (int s = 0; s < 2; s++)
                {
                    int64_t num = (int64_t) ps[i] * (s ? -1 : 1);
                    BigRat *cand = bq_from_i64(num, (int64_t) qs[j]);
                    BigRat *val = qp_eval_rat(p, cand);
                    bool zero = bq_is_zero(val);
                    bq_free(val);
                    if (zero)
                    {
                        bool dup = false;
                        for (size_t k = 0; k < cnt; k++)
                            if (bq_cmp(roots[k], cand) == 0) { dup = true; break; }
                        if (!dup && cnt < max_roots) roots[cnt++] = bq_copy(cand);
                    }
                    bq_free(cand);
                }
            }
        }
    }

    for (size_t i = 0; i <= p->deg; i++) bi_free(ai[i]);
    free(ai);
    bi_free(den_lcm);

    if (cnt == 0) { free(roots); return NULL; }
    if (out_count) *out_count = cnt;
    return roots;
}
