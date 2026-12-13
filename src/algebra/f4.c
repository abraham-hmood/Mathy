#define _GNU_SOURCE
#include <algebra/f4.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// F4 / F5 Groebner basis engines over Q.
//
// Everything here works on the MPoly representation from mpoly.c: terms are
// kept sorted descending in the polynomial's monomial order and normalized.
// All arithmetic is exact rational arithmetic (BigRat).
// ============================================================================

// ---------------------------------------------------------------------------
// Monomial order helpers (kept in sync with mpoly.c's exp_cmp).
// ---------------------------------------------------------------------------

static int exp_cmp_order(MonomialOrder order, size_t nv, const uint32_t *a, const uint32_t *b)
{
    switch (order)
    {
        case MONO_LEX:
            for (size_t i = 0; i < nv; i++)
                if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
            return 0;
        case MONO_GRLEX:
        {
            uint64_t da = 0, db = 0;
            for (size_t i = 0; i < nv; i++) { da += a[i]; db += b[i]; }
            if (da != db) return da > db ? 1 : -1;
            for (size_t i = 0; i < nv; i++)
                if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
            return 0;
        }
        case MONO_GREVLEX:
        {
            uint64_t da = 0, db = 0;
            for (size_t i = 0; i < nv; i++) { da += a[i]; db += b[i]; }
            if (da != db) return da > db ? 1 : -1;
            for (size_t i = nv; i-- > 0;)
                if (a[i] != b[i]) return a[i] < b[i] ? 1 : -1;
            return 0;
        }
    }
    return 0;
}

static bool exp_divides(size_t nv, const uint32_t *a, const uint32_t *b)
{
    // a divides b  <=>  a[i] <= b[i] for every variable.
    for (size_t i = 0; i < nv; i++) if (a[i] > b[i]) return false;
    return true;
}

static void exp_lcm(size_t nv, const uint32_t *a, const uint32_t *b, uint32_t *out)
{
    for (size_t i = 0; i < nv; i++) out[i] = a[i] > b[i] ? a[i] : b[i];
    for (size_t i = nv; i < MPOLY_MAX_VARS; i++) out[i] = 0;
}

static void exp_quot(size_t nv, const uint32_t *a, const uint32_t *b, uint32_t *out)
{
    // Requires b | a: out = a / b.
    for (size_t i = 0; i < nv; i++) out[i] = a[i] - b[i];
    for (size_t i = nv; i < MPOLY_MAX_VARS; i++) out[i] = 0;
}

static bool exp_coprime(size_t nv, const uint32_t *a, const uint32_t *b)
{
    for (size_t i = 0; i < nv; i++) if (a[i] && b[i]) return false;
    return true;
}

static uint64_t exp_total(size_t nv, const uint32_t *a)
{
    uint64_t d = 0;
    for (size_t i = 0; i < nv; i++) d += a[i];
    return d;
}

static bool exp_equal(size_t nv, const uint32_t *a, const uint32_t *b)
{
    for (size_t i = 0; i < nv; i++) if (a[i] != b[i]) return false;
    return true;
}

static const uint32_t *poly_lm(const MPoly *p)
{
    static const uint32_t zero[MPOLY_MAX_VARS] = { 0 };
    if (!p || p->count == 0) return zero;
    return p->terms[0].exp;
}

static MPoly *mono_poly(size_t nv, const char vars[][32], MonomialOrder ord, const uint32_t *e)
{
    MPoly *m = mp_zero(nv, vars, ord);
    BigRat *one = bq_from_i64(1, 1);
    mp_add_term(m, one, e);
    bq_free(one);
    return m;
}

static MPoly *mul_monomial(const MPoly *p, const uint32_t *e)
{
    if (!p) return NULL;
    MPoly *m = mono_poly(p->num_vars, p->var_names, p->order, e);
    MPoly *r = mp_mul(p, m);
    mp_free(m);
    return r;
}

static bool poly_eq(const MPoly *a, const MPoly *b)
{
    if (a->count != b->count) return false;
    for (size_t i = 0; i < a->count; i++)
        if (!exp_equal(a->num_vars, a->terms[i].exp, b->terms[i].exp)) return false;
    for (size_t i = 0; i < a->count; i++)
        if (bq_cmp(a->terms[i].coeff, b->terms[i].coeff) != 0) return false;
    return true;
}

// Normal form of f modulo the basis (exact division).
static MPoly *normal_form(const MPoly *f, MPoly *const *basis, size_t n)
{
    if (!f || f->count == 0) return mp_zero(f ? f->num_vars : 0, f ? f->var_names : NULL,
                                             f ? f->order : MONO_LEX);
    MPoly *rem = NULL;
    mp_divmod(f, basis, n, NULL, &rem);
    if (!rem) rem = mp_zero(f->num_vars, f->var_names, f->order);
    return rem;
}

// ---------------------------------------------------------------------------
// Input handling and reduction to a reduced basis.
// ---------------------------------------------------------------------------

static MPolyList *basis_from_generators(const MPolyList *gens, MonomialOrder ord)
{
    MPolyList *work = mp_list_new();
    if (!gens) return work;
    for (size_t i = 0; i < gens->count; i++)
    {
        const MPoly *g = gens->polys[i];
        if (!g || g->count == 0) continue;
        MPoly *c = mp_copy(g);
        c->order = ord;
        mp_normalize(c);
        if (c->count == 0) { mp_free(c); continue; }
        MPoly *m = mp_monic(c);
        mp_free(c);
        mp_list_push(work, m);
    }
    return work;
}

static void basis_drop(MPolyList *b, size_t idx)
{
    mp_free(b->polys[idx]);
    for (size_t k = idx + 1; k < b->count; k++) b->polys[k - 1] = b->polys[k];
    b->count--;
}

// Iterated interreduction: every element is reduced by all the others, until
// the set is a reduced Groebner basis (monic, no term divisible by another
// leading term).  Terminates because every reduction strictly lowers the
// leading monomial in a well-founded order.
static void interreduce(MPolyList *basis)
{
    bool changed = true;
    while (changed)
    {
        changed = false;
        for (size_t i = 0; i < basis->count;)
        {
            MPoly **others = (MPoly **) malloc((basis->count ? basis->count : 1) * sizeof(MPoly *));
            size_t n = 0;
            for (size_t j = 0; j < basis->count; j++)
                if (j != i && basis->polys[j]->count) others[n++] = basis->polys[j];

            MPoly *nf = normal_form(basis->polys[i], others, n);
            free(others);

            if (nf->count == 0)
            {
                mp_free(nf);
                basis_drop(basis, i);
                changed = true;
                continue;
            }
            MPoly *mon = mp_monic(nf);
            mp_free(nf);
            if (!poly_eq(mon, basis->polys[i]))
            {
                mp_free(basis->polys[i]);
                basis->polys[i] = mon;
                changed = true;
            }
            else
            {
                mp_free(mon);
            }
            i++;
        }
    }
}

// ---------------------------------------------------------------------------
// Verification
// ---------------------------------------------------------------------------

static bool poly_is_monic(const MPoly *p)
{
    return p && p->count > 0 && bq_is_one(p->terms[0].coeff);
}

bool f4_verify_groebner(MPolyList *gb, MPolyList *gens)
{
    if (!gb) return false;

    size_t nv = gb->count ? gb->polys[0]->num_vars : (gens && gens->count ? gens->polys[0]->num_vars : 0);
    MonomialOrder ord = gb->count ? gb->polys[0]->order :
                        (gens && gens->count ? gens->polys[0]->order : MONO_LEX);

    // (a) Every generator reduces to zero.
    if (gens)
    {
        for (size_t i = 0; i < gens->count; i++)
        {
            const MPoly *g = gens->polys[i];
            if (!g || g->count == 0) continue;
            MPoly *c = mp_copy(g);
            c->order = ord;
            mp_normalize(c);
            MPoly *r = normal_form(c, gb->polys, gb->count);
            mp_free(c);
            bool ok = (r->count == 0);
            mp_free(r);
            if (!ok) return false;
        }
    }

    // (c1) No zero elements, every element monic, leading monomials distinct.
    for (size_t i = 0; i < gb->count; i++)
    {
        if (!poly_is_monic(gb->polys[i])) return false;
        for (size_t j = i + 1; j < gb->count; j++)
            if (exp_equal(nv, poly_lm(gb->polys[i]), poly_lm(gb->polys[j]))) return false;
    }

    // (c2) Reduced: no term of p (other than the leading term of p itself) is
    // divisible by the leading term of any basis element.
    for (size_t i = 0; i < gb->count; i++)
    {
        const MPoly *p = gb->polys[i];
        for (size_t t = 0; t < p->count; t++)
        {
            for (size_t j = 0; j < gb->count; j++)
            {
                if (j == i && t == 0) continue; // p's own leading term is allowed
                if (exp_divides(nv, poly_lm(gb->polys[j]), p->terms[t].exp)) return false;
            }
        }
    }

    // (b) Buchberger's criterion: every S-polynomial reduces to zero.
    if (gb->count < 2) return true;
    for (size_t i = 0; i < gb->count; i++)
    {
        for (size_t j = i + 1; j < gb->count; j++)
        {
            MPoly *s = mp_spoly(gb->polys[i], gb->polys[j]);
            MPoly *r = normal_form(s, gb->polys, gb->count);
            mp_free(s);
            bool ok = (r->count == 0);
            mp_free(r);
            if (!ok) return false;
        }
    }
    return true;
}

// ---------------------------------------------------------------------------
// F4
// ---------------------------------------------------------------------------

typedef struct
{
    size_t i, j;
    uint32_t lcm[MPOLY_MAX_VARS];
    uint64_t deg;
    bool used;
} F4Pair;

typedef struct
{
    F4Pair *items;
    size_t count, cap;
} PairQueue;

static void pairq_push(PairQueue *q, size_t i, size_t j, size_t nv)
{
    (void) nv;
    if (q->count >= q->cap)
    {
        q->cap = q->cap ? q->cap * 2 : 32;
        q->items = (F4Pair *) realloc(q->items, q->cap * sizeof(F4Pair));
    }
    F4Pair *p = &q->items[q->count++];
    p->i = i < j ? i : j;
    p->j = i < j ? j : i;
    memset(p->lcm, 0, sizeof(p->lcm));
    p->deg = 0;
    p->used = false;
}

// Add the critical pairs (k, n) for the newly inserted basis element n.
// `processed` holds pairs whose S-polynomial has already been handled; the
// chain criterion uses it.
typedef struct { size_t i, j; } IndexPair;
typedef struct { IndexPair *items; size_t count, cap; } ProcessedSet;

static bool processed_has(const ProcessedSet *ps, size_t i, size_t j)
{
    if (i > j) { size_t t = i; i = j; j = t; }
    for (size_t k = 0; k < ps->count; k++)
        if (ps->items[k].i == i && ps->items[k].j == j) return true;
    return false;
}

static void processed_add(ProcessedSet *ps, size_t i, size_t j)
{
    if (i > j) { size_t t = i; i = j; j = t; }
    if (processed_has(ps, i, j)) return;
    if (ps->count >= ps->cap)
    {
        ps->cap = ps->cap ? ps->cap * 2 : 64;
        ps->items = (IndexPair *) realloc(ps->items, ps->cap * sizeof(IndexPair));
    }
    ps->items[ps->count].i = i;
    ps->items[ps->count].j = j;
    ps->count++;
}

// Gebauer-Moeller chain criterion: the pair (i,j) with lcm L is redundant when
// some other element k has LM(k) | L and both (i,k) and (j,k) are processed.
static bool chain_criterion(const PairQueue *q, const ProcessedSet *ps,
                            MPolyList *basis, size_t i, size_t j,
                            const uint32_t *L, size_t nv)
{
    (void) q;
    for (size_t k = 0; k < basis->count; k++)
    {
        if (k == i || k == j) continue;
        if (!exp_divides(nv, poly_lm(basis->polys[k]), L)) continue;
        if (processed_has(ps, i, k) && processed_has(ps, j, k)) return true;
    }
    return false;
}

static void f4_update_pairs(PairQueue *q, ProcessedSet *ps, MPolyList *basis,
                            size_t n, size_t nv)
{
    const uint32_t *lm_n = poly_lm(basis->polys[n]);
    for (size_t k = 0; k < n; k++)
    {
        const uint32_t *lm_k = poly_lm(basis->polys[k]);
        // Buchberger's product criterion: coprime leading monomials.
        if (exp_coprime(nv, lm_n, lm_k)) continue;

        uint32_t L[MPOLY_MAX_VARS];
        exp_lcm(nv, lm_n, lm_k, L);
        if (chain_criterion(q, ps, basis, k, n, L, nv)) continue;

        pairq_push(q, k, n, nv);
        F4Pair *p = &q->items[q->count - 1];
        memcpy(p->lcm, L, sizeof(uint32_t) * MPOLY_MAX_VARS);
        p->deg = exp_total(nv, L);
    }
}

static MPolyList *f4_run(MPolyList *work, size_t nv)
{
    MPolyList *basis = mp_list_new();
    PairQueue q = { 0 };
    ProcessedSet ps = { 0 };

    // Initial generators: reduce each modulo the earlier ones.
    for (size_t i = 0; i < work->count; i++)
    {
        MPoly *nf = normal_form(work->polys[i], basis->polys, basis->count);
        if (nf->count == 0) { mp_free(nf); continue; }
        MPoly *mon = mp_monic(nf);
        mp_free(nf);
        size_t n = basis->count;
        mp_list_push(basis, mon);
        f4_update_pairs(&q, &ps, basis, n, nv);
        if (mp_is_const(basis->polys[n]))
        {
            // Unit ideal: stop immediately.
            break;
        }
    }

    while (1)
    {
        // Select the minimal total degree among the unused pairs.
        int64_t d = -1;
        for (size_t k = 0; k < q.count; k++)
        {
            if (q.items[k].used) continue;
            if (d < 0 || (int64_t) q.items[k].deg < d) d = (int64_t) q.items[k].deg;
        }
        if (d < 0) break;

        // Form the rows of the matrix for this degree: all pairs of that
        // degree, each contributing the two multiples of its basis elements.
        size_t cap = 16, nr = 0;
        MPoly **rows = (MPoly **) malloc(cap * sizeof(MPoly *));
        for (size_t k = 0; k < q.count; k++)
        {
            if (q.items[k].used || (int64_t) q.items[k].deg != d) continue;
            q.items[k].used = true;
            processed_add(&ps, q.items[k].i, q.items[k].j);

            MPoly *fi = basis->polys[q.items[k].i];
            MPoly *fj = basis->polys[q.items[k].j];
            uint32_t mi[MPOLY_MAX_VARS], mj[MPOLY_MAX_VARS];
            exp_quot(nv, q.items[k].lcm, poly_lm(fi), mi);
            exp_quot(nv, q.items[k].lcm, poly_lm(fj), mj);

            if (nr + 2 > cap)
            {
                cap = (cap + 2) * 2;
                rows = (MPoly **) realloc(rows, cap * sizeof(MPoly *));
            }
            rows[nr++] = mul_monomial(fi, mi);
            rows[nr++] = mul_monomial(fj, mj);
        }

        // Exact Gaussian-style elimination: reduce each row by the current
        // basis, then by the rows already kept for this batch.
        size_t keep_cap = nr ? nr : 1, nk = 0;
        MPoly **keep = (MPoly **) malloc(keep_cap * sizeof(MPoly *));
        for (size_t r = 0; r < nr; r++)
        {
            MPoly *nf = normal_form(rows[r], basis->polys, basis->count);
            mp_free(rows[r]);
            if (nf->count == 0) { mp_free(nf); continue; }

            MPoly *nf2 = normal_form(nf, keep, nk);
            mp_free(nf);
            if (nf2->count == 0) { mp_free(nf2); continue; }

            MPoly *mon = mp_monic(nf2);
            mp_free(nf2);
            keep[nk++] = mon;
        }
        free(rows);

        // Every surviving row with a new leading monomial is a new basis
        // element.  Rows whose leading monomial is already represented are
        // redundant and dropped (they are in the ideal of the current basis).
        for (size_t r = 0; r < nk; r++)
        {
            MPoly *cand = keep[r];
            bool dup = false;
            for (size_t b = 0; b < basis->count && !dup; b++)
                if (exp_divides(nv, poly_lm(basis->polys[b]), poly_lm(cand))) dup = true;
            if (dup) { mp_free(cand); continue; }

            size_t n = basis->count;
            mp_list_push(basis, cand);
            f4_update_pairs(&q, &ps, basis, n, nv);
            if (mp_is_const(cand))
            {
                // Remaining rows are irrelevant once the ideal is the ring.
                for (size_t rr = r + 1; rr < nk; rr++) mp_free(keep[rr]);
                nk = r + 1;
                break;
            }
        }
        free(keep);

        // A constant element means the ideal is the whole ring.
        bool unit = false;
        for (size_t b = 0; b < basis->count; b++)
            if (mp_is_const(basis->polys[b])) unit = true;
        if (unit) break;
    }

    free(q.items);
    free(ps.items);

    interreduce(basis);
    return basis;
}

MPolyList *f4_groebner(MPolyList *gens, MonomialOrder ord)
{
    MPolyList *work = basis_from_generators(gens, ord);
    size_t nv = work->count ? work->polys[0]->num_vars :
                (gens && gens->count ? gens->polys[0]->num_vars : 0);

    MPolyList *gb = f4_run(work, nv);
    bool ok = f4_verify_groebner(gb, work);
    if (!ok)
    {
        // Never return an unverified basis: fall back to Buchberger.
        mp_list_free(gb);
        gb = groebner_basis(work);
        interreduce(gb);
        if (!f4_verify_groebner(gb, work))
        {
            // The reference engine failed its own check: report an empty
            // basis rather than an unverified one.
            mp_list_free(gb);
            gb = mp_list_new();
        }
    }
    mp_list_free(work);
    return gb;
}

// ---------------------------------------------------------------------------
// F5
// ---------------------------------------------------------------------------

typedef struct
{
    MPoly *poly;
    uint32_t sig[MPOLY_MAX_VARS]; // multiplier of the original generator
    size_t idx;                   // original generator index
} F5Elem;

typedef struct
{
    F5Elem *items;
    size_t count, cap;
} F5Basis;

typedef struct
{
    size_t i, j;
    uint32_t sig[MPOLY_MAX_VARS];
    size_t sig_idx;
    bool used;
} F5Pair;
typedef struct { F5Pair *items; size_t count, cap; } F5Queue;

static void f5_basis_push(F5Basis *b, MPoly *poly, const uint32_t *sig, size_t idx)
{
    if (b->count >= b->cap)
    {
        b->cap = b->cap ? b->cap * 2 : 16;
        b->items = (F5Elem *) realloc(b->items, b->cap * sizeof(F5Elem));
    }
    F5Elem *e = &b->items[b->count++];
    e->poly = poly;
    memcpy(e->sig, sig, sizeof(uint32_t) * MPOLY_MAX_VARS);
    e->idx = idx;
}

static void f5_queue_push(F5Queue *q, size_t i, size_t j,
                          const uint32_t *sig, size_t sig_idx)
{
    if (q->count >= q->cap)
    {
        q->cap = q->cap ? q->cap * 2 : 32;
        q->items = (F5Pair *) realloc(q->items, q->cap * sizeof(F5Pair));
    }
    F5Pair *p = &q->items[q->count++];
    p->i = i;
    p->j = j;
    memcpy(p->sig, sig, sizeof(uint32_t) * MPOLY_MAX_VARS);
    p->sig_idx = sig_idx;
    p->used = false;
}

// Signature comparison: monomial order first, then generator index.
static int f5_sig_cmp(MonomialOrder ord, size_t nv,
                      const uint32_t *ma, size_t ia, const uint32_t *mb, size_t ib)
{
    int c = exp_cmp_order(ord, nv, ma, mb);
    if (c) return c;
    if (ia == ib) return 0;
    return ia > ib ? 1 : -1;
}

// Larger signature of the two components of the critical pair (i,j).
// Returns false when both components have the same signature (the
// S-polynomial is then a syzygy and the pair can be skipped).
static bool f5_pair_signature(const F5Basis *B, size_t nv, MonomialOrder ord,
                              size_t i, size_t j,
                              uint32_t *out, size_t *out_idx)
{
    const MPoly *fi = B->items[i].poly, *fj = B->items[j].poly;
    const uint32_t *li = fi->terms[0].exp, *lj = fj->terms[0].exp;
    uint32_t L[MPOLY_MAX_VARS], mi[MPOLY_MAX_VARS], mj[MPOLY_MAX_VARS];
    exp_lcm(nv, li, lj, L);
    exp_quot(nv, L, li, mi);
    exp_quot(nv, L, lj, mj);

    uint32_t si[MPOLY_MAX_VARS], sj[MPOLY_MAX_VARS];
    for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
    {
        si[v] = B->items[i].sig[v] + mi[v];
        sj[v] = B->items[j].sig[v] + mj[v];
    }
    int c = f5_sig_cmp(ord, nv, si, B->items[i].idx, sj, B->items[j].idx);
    if (c == 0) return false;
    if (c > 0) { memcpy(out, si, sizeof(si)); *out_idx = B->items[i].idx; }
    else { memcpy(out, sj, sizeof(sj)); *out_idx = B->items[j].idx; }
    return true;
}


// A recorded syzygy signature (u, idx): a polynomial u * e_idx that lies in
// the module of syzygies, i.e. its normal form is zero.
typedef struct { uint32_t sig[MPOLY_MAX_VARS]; size_t idx; } F5Sig;
typedef struct { F5Sig *items; size_t count, cap; } F5Syzygies;

static void f5_record_syzygy(F5Syzygies *z, const uint32_t *sig, size_t idx)
{
    if (z->count >= z->cap)
    {
        z->cap = z->cap ? z->cap * 2 : 32;
        z->items = (F5Sig *) realloc(z->items, z->cap * sizeof(F5Sig));
    }
    memcpy(z->items[z->count].sig, sig, sizeof(uint32_t) * MPOLY_MAX_VARS);
    z->items[z->count].idx = idx;
    z->count++;
}

// The syzygy criterion: a pair whose signature is a multiple of an already
// known syzygy signature has a zero normal form and can be discarded.
static bool f5_is_known_syzygy(const F5Syzygies *z, size_t nv,
                               const uint32_t *sig, size_t idx)
{
    for (size_t k = 0; k < z->count; k++)
        if (z->items[k].idx == idx && exp_divides(nv, z->items[k].sig, sig)) return true;
    return false;
}

// Divide f by the basis with the F5 signature restriction: a reducer g may be
// used only when sig(g) * m < limit, m = LM(f)/LM(g).
static MPoly *f5_reduce(const MPoly *f, const F5Basis *B, size_t nv,
                        MonomialOrder ord, const uint32_t *limit, size_t limit_idx)
{
    MPoly *rem = mp_zero(f->num_vars, f->var_names, f->order);
    MPoly *p = mp_copy(f);
    mp_normalize(p);

    while (p->count > 0)
    {
        bool reduced = false;
        const uint32_t *lm = p->terms[0].exp;

        for (size_t k = 0; k < B->count; k++)
        {
            const MPoly *g = B->items[k].poly;
            if (!g || g->count == 0) continue;
            if (!exp_divides(nv, g->terms[0].exp, lm)) continue;

            uint32_t m[MPOLY_MAX_VARS];
            exp_quot(nv, lm, g->terms[0].exp, m);

            uint32_t cand[MPOLY_MAX_VARS];
            for (size_t v = 0; v < MPOLY_MAX_VARS; v++) cand[v] = B->items[k].sig[v] + m[v];
            // Signatures must strictly decrease.
            if (f5_sig_cmp(ord, nv, cand, B->items[k].idx, limit, limit_idx) >= 0) continue;

            bool ok = false;
            BigRat *c = bq_div(p->terms[0].coeff, g->terms[0].coeff, &ok);
            if (!c || !ok) { if (c) bq_free(c); continue; }

            MPoly *mon = mono_poly(nv, p->var_names, p->order, m);
            MPoly *prod = mp_mul(mon, g);
            MPoly *scaled = mp_copy(prod);
            for (size_t t = 0; t < scaled->count; t++)
            {
                BigRat *nc = bq_mul(scaled->terms[t].coeff, c);
                bq_free(scaled->terms[t].coeff);
                scaled->terms[t].coeff = nc;
            }
            mp_free(mon);
            mp_free(prod);
            bq_free(c);

            MPoly *next = mp_sub(p, scaled);
            mp_free(scaled);
            mp_free(p);
            p = next;
            mp_normalize(p);
            reduced = true;
            break;
        }

        if (!reduced)
        {
            // Move the leading term to the remainder.
            MPoly *lt = mp_zero(p->num_vars, p->var_names, p->order);
            mp_add_term(lt, p->terms[0].coeff, p->terms[0].exp);
            MPoly *nrem = mp_add(rem, lt);
            mp_free(rem);
            rem = nrem;
            MPoly *next = mp_sub(p, lt);
            mp_free(lt);
            mp_free(p);
            p = next;
        }
    }
    mp_free(p);
    return rem;
}

static MPolyList *f5_run(MPolyList *work, size_t nv, MonomialOrder ord)
{
    F5Basis B = { 0 };
    F5Queue q = { 0 };
    F5Syzygies zyz = { 0 };

    // Every generator is inserted with signature e_i, reduced modulo the
    // elements already present.
    for (size_t i = 0; i < work->count; i++)
    {
        uint32_t sig[MPOLY_MAX_VARS] = { 0 };
        MPoly *g = mp_monic(work->polys[i]);

        // Reduce by the current basis with the full signature e_i.
        MPoly *nf = f5_reduce(g, &B, nv, ord, sig, i);
        mp_free(g);
        if (nf->count == 0) { mp_free(nf); continue; }
        MPoly *mon = mp_monic(nf);
        mp_free(nf);

        size_t n = B.count;
        f5_basis_push(&B, mon, sig, i);
        for (size_t k = 0; k < n; k++)
        {
            uint32_t ps[MPOLY_MAX_VARS];
            size_t pidx = 0;
            if (!f5_pair_signature(&B, nv, ord, k, n, ps, &pidx)) continue;
            f5_queue_push(&q, k, n, ps, pidx);
        }
        if (mp_is_const(mon)) break;
    }

    // F5 requires the critical pairs to be handled in increasing signature
    // order: the rewrite/syzygy criterion is only sound for signatures that
    // divide the current one and have already been processed.
    while (1)
    {
        size_t best = (size_t) -1;
        for (size_t k = 0; k < q.count; k++)
        {
            if (q.items[k].used) continue;
            if (best == (size_t) -1)
            {
                best = k;
                continue;
            }
            int c = f5_sig_cmp(ord, nv,
                               q.items[k].sig, q.items[k].sig_idx,
                               q.items[best].sig, q.items[best].sig_idx);
            if (c < 0) best = k;
        }
        if (best == (size_t) -1) break;

        q.items[best].used = true;
        size_t i = q.items[best].i, j = q.items[best].j;
        if (i >= B.count || j >= B.count) continue;

        MPoly *fi = B.items[i].poly;
        MPoly *fj = B.items[j].poly;
        if (fi->count == 0 || fj->count == 0) continue;

        // Buchberger's product criterion.
        if (exp_coprime(nv, fi->terms[0].exp, fj->terms[0].exp)) continue;

        // The signature of the S-polynomial: the larger of the two components.
        uint32_t L[MPOLY_MAX_VARS], mi[MPOLY_MAX_VARS], mj[MPOLY_MAX_VARS];
        exp_lcm(nv, fi->terms[0].exp, fj->terms[0].exp, L);
        exp_quot(nv, L, fi->terms[0].exp, mi);
        exp_quot(nv, L, fj->terms[0].exp, mj);

        uint32_t si[MPOLY_MAX_VARS], sj[MPOLY_MAX_VARS];
        for (size_t v = 0; v < MPOLY_MAX_VARS; v++)
        {
            si[v] = B.items[i].sig[v] + mi[v];
            sj[v] = B.items[j].sig[v] + mj[v];
        }
        int sc = f5_sig_cmp(ord, nv, si, B.items[i].idx, sj, B.items[j].idx);
        uint32_t sig[MPOLY_MAX_VARS];
        size_t sig_idx;
        if (sc == 0)
        {
            // Equal signatures: S(fi,fj) is a syzygy.
            f5_record_syzygy(&zyz, si, B.items[i].idx);
            continue;
        }
        if (sc > 0) { memcpy(sig, si, sizeof(si)); sig_idx = B.items[i].idx; }
        else { memcpy(sig, sj, sizeof(sj)); sig_idx = B.items[j].idx; }

        // Syzygy criterion.
        if (f5_is_known_syzygy(&zyz, nv, sig, sig_idx)) continue;

        // Rewrite criterion: when the signature is divisible by the signature
        // of another basis element, replace the S-polynomial by the
        // corresponding multiple of that element (same signature, and it
        // already lies in the ideal).
        bool rewritten = false;
        for (size_t k = 0; k < B.count && !rewritten; k++)
        {
            if (k == i || k == j) continue;
            if (B.items[k].idx != sig_idx) continue;
            if (!exp_divides(nv, B.items[k].sig, sig)) continue;

            uint32_t m[MPOLY_MAX_VARS];
            exp_quot(nv, sig, B.items[k].sig, m);
            MPoly *mult = mul_monomial(B.items[k].poly, m);
            MPoly *rnf = f5_reduce(mult, &B, nv, ord, sig, sig_idx);
            mp_free(mult);

            if (rnf->count == 0)
            {
                // The rewritten multiple reduces to zero: the signature is a
                // syzygy and the pair is redundant.
                f5_record_syzygy(&zyz, sig, sig_idx);
                mp_free(rnf);
                rewritten = true;
            }
            else
            {
                bool divisible = false;
                for (size_t b = 0; b < B.count && !divisible; b++)
                    if (exp_divides(nv, B.items[b].poly->terms[0].exp, rnf->terms[0].exp))
                        divisible = true;
                if (divisible)
                {
                    // Redundant multiple: remember the signature and move on.
                    f5_record_syzygy(&zyz, sig, sig_idx);
                    mp_free(rnf);
                }
                else
                {
                    MPoly *mon = mp_monic(rnf);
                    mp_free(rnf);
                    size_t n = B.count;
                    f5_basis_push(&B, mon, sig, sig_idx);
                    for (size_t kk = 0; kk < n; kk++)
                    {
                        uint32_t ps[MPOLY_MAX_VARS];
                        size_t pidx = 0;
                        if (!f5_pair_signature(&B, nv, ord, kk, n, ps, &pidx)) continue;
                        f5_queue_push(&q, kk, n, ps, pidx);
                    }
                    if (mp_is_const(mon)) { rewritten = true; break; }
                }
                rewritten = true;
            }
        }
        if (rewritten) continue;

        MPoly *s = mp_spoly(fi, fj);
        MPoly *nf = f5_reduce(s, &B, nv, ord, sig, sig_idx);
        mp_free(s);
        if (nf->count == 0)
        {
            f5_record_syzygy(&zyz, sig, sig_idx);
            mp_free(nf);
            continue;
        }

        MPoly *mon = mp_monic(nf);
        mp_free(nf);
        size_t n = B.count;
        f5_basis_push(&B, mon, sig, sig_idx);
        for (size_t k = 0; k < n; k++)
        {
            uint32_t ps[MPOLY_MAX_VARS];
            size_t pidx = 0;
            if (!f5_pair_signature(&B, nv, ord, k, n, ps, &pidx)) continue;
            f5_queue_push(&q, k, n, ps, pidx);
        }
        if (mp_is_const(mon)) break;
    }

    MPolyList *basis = mp_list_new();
    for (size_t k = 0; k < B.count; k++)
    {
        if (B.items[k].poly->count == 0) { mp_free(B.items[k].poly); continue; }
        mp_list_push(basis, B.items[k].poly);
        B.items[k].poly = NULL;
    }
    free(B.items);
    free(q.items);
    free(zyz.items);
    return basis;
}

MPolyList *f5_groebner(MPolyList *gens, MonomialOrder ord)
{
    MPolyList *work = basis_from_generators(gens, ord);
    size_t nv = work->count ? work->polys[0]->num_vars :
                (gens && gens->count ? gens->polys[0]->num_vars : 0);

    MPolyList *gb = f5_run(work, nv, ord);
    interreduce(gb);
    if (!f4_verify_groebner(gb, work))
    {
        // Fall back to F4 (which itself verifies and can fall back to
        // Buchberger).
        mp_list_free(gb);
        gb = f4_groebner(work, ord);
        if (!f4_verify_groebner(gb, work))
        {
            mp_list_free(gb);
            gb = mp_list_new();
        }
    }
    mp_list_free(work);
    return gb;
}
