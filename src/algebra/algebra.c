#include <algebra/algebra.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

// ============================================================================
// Abstract Algebraic Hierarchy & Traits
// ============================================================================

bool alg_kind_satisfies(AlgKind actual, AlgKind required)
{
    if (actual == required) return true;
    // Inclusion chain: Field -> CommRing -> Ring -> AbelianGroup -> Group -> Monoid -> Magma
    if (required == ALG_MAGMA) return actual >= ALG_MAGMA && actual <= ALG_FIELD;
    if (required == ALG_MONOID) return actual >= ALG_MONOID && actual <= ALG_FIELD;
    if (required == ALG_GROUP) return actual >= ALG_GROUP && actual <= ALG_FIELD;
    if (required == ALG_ABELIAN_GROUP) return actual >= ALG_ABELIAN_GROUP && actual <= ALG_FIELD;
    if (required == ALG_RING) return actual >= ALG_RING && actual <= ALG_FIELD;
    if (required == ALG_COMM_RING) return actual >= ALG_COMM_RING && actual <= ALG_FIELD;
    return false;
}

const char *alg_kind_name(AlgKind kind)
{
    switch (kind)
    {
        case ALG_MAGMA: return "Magma";
        case ALG_MONOID: return "Monoid";
        case ALG_GROUP: return "Group";
        case ALG_ABELIAN_GROUP: return "AbelianGroup";
        case ALG_RING: return "Ring";
        case ALG_COMM_RING: return "CommutativeRing";
        case ALG_FIELD: return "Field";
        case ALG_VECTOR_SPACE: return "VectorSpace";
        case ALG_LIE_ALGEBRA: return "LieAlgebra";
        case ALG_MANIFOLD: return "Manifold";
        default: return "Unknown";
    }
}

// --- Traits for Q ---
static void *q_zero(const void *c) { (void)c; return bq_from_i64(0, 1); }
static void *q_one(const void *c) { (void)c; return bq_from_i64(1, 1); }
static void *q_copy(const void *c, const void *a) { (void)c; return bq_copy((const BigRat *)a); }
static void q_free(const void *c, void *a) { (void)c; bq_free((BigRat *)a); }
static bool q_eq(const void *c, const void *a, const void *b) { (void)c; return bq_cmp((const BigRat *)a, (const BigRat *)b) == 0; }
static void *q_add(const void *c, const void *a, const void *b) { (void)c; return bq_add((const BigRat *)a, (const BigRat *)b); }
static void *q_neg(const void *c, const void *a) { (void)c; return bq_neg((const BigRat *)a); }
static void *q_sub(const void *c, const void *a, const void *b) { (void)c; return bq_sub((const BigRat *)a, (const BigRat *)b); }
static void *q_mul(const void *c, const void *a, const void *b) { (void)c; return bq_mul((const BigRat *)a, (const BigRat *)b); }
static void *q_inv(const void *c, const void *a, bool *ok)
{
    (void)c;
    BigRat *one = bq_from_i64(1, 1);
    BigRat *res = bq_div(one, (const BigRat *)a, ok);
    bq_free(one);
    return res;
}
static char *q_str(const void *c, const void *a) { (void)c; return bq_to_str((const BigRat *)a); }

static const AlgTraits s_traits_Q = {
    "Rationals (Q)", ALG_FIELD, true, true, NULL,
    q_zero, q_one, q_copy, q_free, q_eq, q_add, q_neg, q_sub, q_mul, q_inv, NULL, NULL, q_str
};

const AlgTraits *traits_Q(void) { return &s_traits_Q; }

// --- Traits for C ---
static void *c_zero(const void *c) { (void)c; return cx_new(NULL, NULL); }
static void *c_one(const void *c) { (void)c; BigRat *o = bq_from_i64(1, 1); ExactComplex *r = cx_new(o, NULL); bq_free(o); return r; }
static void *c_copy(const void *c, const void *a) { (void)c; return cx_copy((const ExactComplex *)a); }
static void c_free(const void *c, void *a) { (void)c; cx_free((ExactComplex *)a); }
static bool c_eq(const void *c, const void *a, const void *b)
{
    (void)c;
    const ExactComplex *ca = (const ExactComplex *)a, *cb = (const ExactComplex *)b;
    return bq_cmp(ca->re, cb->re) == 0 && bq_cmp(ca->im, cb->im) == 0;
}
static void *c_add(const void *c, const void *a, const void *b) { (void)c; return cx_add((const ExactComplex *)a, (const ExactComplex *)b); }
static void *c_neg(const void *c, const void *a)
{
    (void)c;
    const ExactComplex *ca = (const ExactComplex *)a;
    BigRat *nr = bq_neg(ca->re), *ni = bq_neg(ca->im);
    ExactComplex *r = cx_new(nr, ni);
    bq_free(nr); bq_free(ni);
    return r;
}
static void *c_sub(const void *c, const void *a, const void *b) { (void)c; return cx_sub((const ExactComplex *)a, (const ExactComplex *)b); }
static void *c_mul(const void *c, const void *a, const void *b) { (void)c; return cx_mul((const ExactComplex *)a, (const ExactComplex *)b); }
static void *c_inv(const void *c, const void *a, bool *ok)
{
    (void)c;
    void *one = c_one(NULL);
    ExactComplex *r = cx_div((const ExactComplex *)one, (const ExactComplex *)a, ok);
    cx_free((ExactComplex *)one);
    return r;
}
static char *c_str(const void *c, const void *a) { (void)c; return cx_to_str((const ExactComplex *)a); }

static const AlgTraits s_traits_C = {
    "Complex (C)", ALG_FIELD, true, true, NULL,
    c_zero, c_one, c_copy, c_free, c_eq, c_add, c_neg, c_sub, c_mul, c_inv, NULL, NULL, c_str
};

const AlgTraits *traits_C(void) { return &s_traits_C; }

// --- Traits for Quaternions H (Non-commutative division ring!) ---
static void *h_zero(const void *c) { (void)c; return qt_new(NULL, NULL, NULL, NULL); }
static void *h_one(const void *c) { (void)c; BigRat *o = bq_from_i64(1, 1); ExactQuaternion *r = qt_new(o, NULL, NULL, NULL); bq_free(o); return r; }
static void *h_copy(const void *c, const void *a) { (void)c; return qt_copy((const ExactQuaternion *)a); }
static void h_free(const void *c, void *a) { (void)c; qt_free((ExactQuaternion *)a); }
static bool h_eq(const void *c, const void *a, const void *b)
{
    (void)c;
    const ExactQuaternion *qa = (const ExactQuaternion *)a, *qb = (const ExactQuaternion *)b;
    return bq_cmp(qa->w, qb->w) == 0 && bq_cmp(qa->x, qb->x) == 0 &&
           bq_cmp(qa->y, qb->y) == 0 && bq_cmp(qa->z, qb->z) == 0;
}
static void *h_add(const void *c, const void *a, const void *b) { (void)c; return qt_add((const ExactQuaternion *)a, (const ExactQuaternion *)b); }
static void *h_neg(const void *c, const void *a)
{
    (void)c;
    const ExactQuaternion *q = (const ExactQuaternion *)a;
    BigRat *nw = bq_neg(q->w), *nx = bq_neg(q->x), *ny = bq_neg(q->y), *nz = bq_neg(q->z);
    ExactQuaternion *r = qt_new(nw, nx, ny, nz);
    bq_free(nw); bq_free(nx); bq_free(ny); bq_free(nz);
    return r;
}
static void *h_sub(const void *c, const void *a, const void *b) { (void)c; return qt_sub((const ExactQuaternion *)a, (const ExactQuaternion *)b); }
static void *h_mul(const void *c, const void *a, const void *b) { (void)c; return qt_mul((const ExactQuaternion *)a, (const ExactQuaternion *)b); }
static void *h_inv(const void *c, const void *a, bool *ok) { (void)c; return qt_inv((const ExactQuaternion *)a, ok); }
static char *h_str(const void *c, const void *a) { (void)c; return qt_to_str((const ExactQuaternion *)a); }

static const AlgTraits s_traits_H = {
    "Quaternions (H)", ALG_RING, false, true, NULL,
    h_zero, h_one, h_copy, h_free, h_eq, h_add, h_neg, h_sub, h_mul, h_inv, NULL, NULL, h_str
};

const AlgTraits *traits_H(void) { return &s_traits_H; }

// --- Traits for F_p (ctx = const BigInt *p) ---
static void *fp_t_zero(const void *ctx) { BigInt *z = bi_new(); FpElem *r = fp_new(z, (const BigInt *)ctx); bi_free(z); return r; }
static void *fp_t_one(const void *ctx) { BigInt *o = bi_from_i64(1); FpElem *r = fp_new(o, (const BigInt *)ctx); bi_free(o); return r; }
static void *fp_t_copy(const void *ctx, const void *a) { (void)ctx; return fp_copy((const FpElem *)a); }
static void fp_t_free(const void *ctx, void *a) { (void)ctx; fp_free((FpElem *)a); }
static bool fp_t_eq(const void *ctx, const void *a, const void *b)
{
    (void)ctx;
    const FpElem *fa = (const FpElem *)a, *fb = (const FpElem *)b;
    return bi_cmp(fa->val, fb->val) == 0 && bi_cmp(fa->p, fb->p) == 0;
}
static void *fp_t_add(const void *ctx, const void *a, const void *b) { (void)ctx; bool ok; return fp_add((const FpElem *)a, (const FpElem *)b, &ok); }
static void *fp_t_neg(const void *ctx, const void *a)
{
    (void)ctx;
    const FpElem *fa = (const FpElem *)a;
    BigInt *nv = bi_neg(fa->val);
    FpElem *r = fp_new(nv, fa->p);
    bi_free(nv);
    return r;
}
static void *fp_t_sub(const void *ctx, const void *a, const void *b) { (void)ctx; bool ok; return fp_sub((const FpElem *)a, (const FpElem *)b, &ok); }
static void *fp_t_mul(const void *ctx, const void *a, const void *b) { (void)ctx; bool ok; return fp_mul((const FpElem *)a, (const FpElem *)b, &ok); }
static void *fp_t_inv(const void *ctx, const void *a, bool *ok) { (void)ctx; return fp_inv((const FpElem *)a, ok); }
static char *fp_t_str(const void *ctx, const void *a) { (void)ctx; return fp_to_str((const FpElem *)a); }

static const AlgTraits s_traits_Fp = {
    "FiniteField (F_p)", ALG_FIELD, true, true, NULL,
    fp_t_zero, fp_t_one, fp_t_copy, fp_t_free, fp_t_eq, fp_t_add, fp_t_neg, fp_t_sub, fp_t_mul, fp_t_inv, NULL, NULL, fp_t_str
};

const AlgTraits *traits_Fp(void) { return &s_traits_Fp; }

// --- Permutation Group S_n ---
PermElem *perm_identity(size_t n)
{
    PermElem *p = (PermElem *) malloc(sizeof(PermElem));
    p->n = n;
    p->perm = (size_t *) malloc(n * sizeof(size_t));
    for (size_t i = 0; i < n; i++) p->perm[i] = i;
    return p;
}

PermElem *perm_from_array(size_t n, const size_t *arr)
{
    PermElem *p = perm_identity(n);
    for (size_t i = 0; i < n; i++) p->perm[i] = arr[i] % n;
    return p;
}

PermElem *perm_compose(const PermElem *a, const PermElem *b)
{
    size_t n = a->n;
    PermElem *r = perm_identity(n);
    for (size_t i = 0; i < n; i++) r->perm[i] = a->perm[b->perm[i]];
    return r;
}

PermElem *perm_inverse(const PermElem *a)
{
    PermElem *r = perm_identity(a->n);
    for (size_t i = 0; i < a->n; i++) r->perm[a->perm[i]] = i;
    return r;
}

PermElem *perm_commutator(const PermElem *a, const PermElem *b)
{
    PermElem *ia = perm_inverse(a), *ib = perm_inverse(b);
    PermElem *ab = perm_compose(a, b);
    PermElem *ab_ia = perm_compose(ab, ia);
    PermElem *res = perm_compose(ab_ia, ib);
    perm_free(ia); perm_free(ib); perm_free(ab); perm_free(ab_ia);
    return res;
}

bool perm_eq(const PermElem *a, const PermElem *b)
{
    if (a->n != b->n) return false;
    for (size_t i = 0; i < a->n; i++) if (a->perm[i] != b->perm[i]) return false;
    return true;
}

size_t perm_order(const PermElem *a)
{
    PermElem *id = perm_identity(a->n);
    PermElem *cur = perm_from_array(a->n, a->perm);
    size_t ord = 1;
    while (!perm_eq(cur, id) && ord < 100000)
    {
        PermElem *next = perm_compose(cur, a);
        perm_free(cur);
        cur = next;
        ord++;
    }
    perm_free(id); perm_free(cur);
    return ord;
}

void perm_free(PermElem *a) { if (a) { free(a->perm); free(a); } }

char *perm_to_str(const PermElem *a)
{
    char *out = (char *) malloc(a->n * 12 + 8);
    strcpy(out, "[");
    for (size_t i = 0; i < a->n; i++)
    {
        char buf[16];
        snprintf(buf, sizeof(buf), i + 1 < a->n ? "%zu, " : "%zu", a->perm[i]);
        strcat(out, buf);
    }
    strcat(out, "]");
    return out;
}

// Traits for S_n (ctx = const size_t *n)
static void *sn_id(const void *ctx) { return perm_identity(*(const size_t *)ctx); }
static void *sn_copy(const void *ctx, const void *a) { (void)ctx; const PermElem *p = (const PermElem *)a; return perm_from_array(p->n, p->perm); }
static void sn_free(const void *ctx, void *a) { (void)ctx; perm_free((PermElem *)a); }
static bool sn_eq(const void *ctx, const void *a, const void *b) { (void)ctx; return perm_eq((const PermElem *)a, (const PermElem *)b); }
static void *sn_mul(const void *ctx, const void *a, const void *b) { (void)ctx; return perm_compose((const PermElem *)a, (const PermElem *)b); }
static void *sn_inv(const void *ctx, const void *a, bool *ok) { (void)ctx; if (ok) *ok = true; return perm_inverse((const PermElem *)a); }
static char *sn_str(const void *ctx, const void *a) { (void)ctx; return perm_to_str((const PermElem *)a); }

static const AlgTraits s_traits_Sn = {
    "SymmetricGroup (S_n)", ALG_GROUP, false, true, NULL,
    sn_id, sn_id, sn_copy, sn_free, sn_eq, sn_mul, NULL, NULL, sn_mul, sn_inv, NULL, NULL, sn_str
};

const AlgTraits *traits_Sn(void) { return &s_traits_Sn; }

// Traits for Z/nZ (ctx = const int64_t *n)
static void *zn_zero(const void *ctx) { (void)ctx; return bi_new(); }
static void *zn_copy(const void *ctx, const void *a) { (void)ctx; return bi_copy((const BigInt *)a); }
static void zn_free(const void *ctx, void *a) { (void)ctx; bi_free((BigInt *)a); }
static bool zn_eq(const void *ctx, const void *a, const void *b) { (void)ctx; return bi_cmp((const BigInt *)a, (const BigInt *)b) == 0; }
static void *zn_add(const void *ctx, const void *a, const void *b)
{
    BigInt *m = bi_from_i64(*(const int64_t *)ctx);
    BigInt *s = bi_add((const BigInt *)a, (const BigInt *)b);
    BigInt *r = bi_mod(s, m);
    if (r->sign < 0) { BigInt *nr = bi_add(r, m); bi_free(r); r = nr; }
    bi_free(m); bi_free(s);
    return r;
}
static void *zn_neg(const void *ctx, const void *a)
{
    BigInt *m = bi_from_i64(*(const int64_t *)ctx);
    BigInt *na = bi_neg((const BigInt *)a);
    BigInt *r = bi_mod(na, m);
    if (r->sign < 0) { BigInt *nr = bi_add(r, m); bi_free(r); r = nr; }
    bi_free(m); bi_free(na);
    return r;
}
static void *zn_inv(const void *ctx, const void *a, bool *ok) { if (ok) *ok = true; return zn_neg(ctx, a); }
static char *zn_str(const void *ctx, const void *a) { (void)ctx; return bi_to_str((const BigInt *)a); }

static const AlgTraits s_traits_Zn = {
    "CyclicGroup (Z/nZ)", ALG_ABELIAN_GROUP, true, true, NULL,
    zn_zero, zn_zero, zn_copy, zn_free, zn_eq, zn_add, zn_neg, NULL, zn_add, zn_inv, NULL, NULL, zn_str
};

const AlgTraits *traits_Zn(void) { return &s_traits_Zn; }

// --- Lie Algebra so(3) ---
LieSO3 *so3_new(const BigRat *x, const BigRat *y, const BigRat *z)
{
    LieSO3 *l = (LieSO3 *) malloc(sizeof(LieSO3));
    l->v[0] = x ? bq_copy(x) : bq_from_i64(0, 1);
    l->v[1] = y ? bq_copy(y) : bq_from_i64(0, 1);
    l->v[2] = z ? bq_copy(z) : bq_from_i64(0, 1);
    return l;
}

void so3_free(LieSO3 *a)
{
    if (!a) return;
    bq_free(a->v[0]); bq_free(a->v[1]); bq_free(a->v[2]);
    free(a);
}

static LieSO3 *so3_add(const LieSO3 *a, const LieSO3 *b)
{
    BigRat *x = bq_add(a->v[0], b->v[0]);
    BigRat *y = bq_add(a->v[1], b->v[1]);
    BigRat *z = bq_add(a->v[2], b->v[2]);
    LieSO3 *r = so3_new(x, y, z);
    bq_free(x); bq_free(y); bq_free(z);
    return r;
}

LieSO3 *so3_bracket(const LieSO3 *a, const LieSO3 *b)
{
    // [a, b] = a x b
    BigRat *p1 = bq_mul(a->v[1], b->v[2]), *p2 = bq_mul(a->v[2], b->v[1]);
    BigRat *cx = bq_sub(p1, p2);
    bq_free(p1); bq_free(p2);

    p1 = bq_mul(a->v[2], b->v[0]); p2 = bq_mul(a->v[0], b->v[2]);
    BigRat *cy = bq_sub(p1, p2);
    bq_free(p1); bq_free(p2);

    p1 = bq_mul(a->v[0], b->v[1]); p2 = bq_mul(a->v[1], b->v[0]);
    BigRat *cz = bq_sub(p1, p2);
    bq_free(p1); bq_free(p2);

    LieSO3 *r = so3_new(cx, cy, cz);
    bq_free(cx); bq_free(cy); bq_free(cz);
    return r;
}

bool so3_verify_jacobi(const LieSO3 *a, const LieSO3 *b, const LieSO3 *c)
{
    LieSO3 *bc = so3_bracket(b, c), *a_bc = so3_bracket(a, bc);
    LieSO3 *ca = so3_bracket(c, a), *b_ca = so3_bracket(b, ca);
    LieSO3 *ab = so3_bracket(a, b), *c_ab = so3_bracket(c, ab);
    LieSO3 *s1 = so3_add(a_bc, b_ca);
    LieSO3 *tot = so3_add(s1, c_ab);
    bool ok = bq_is_zero(tot->v[0]) && bq_is_zero(tot->v[1]) && bq_is_zero(tot->v[2]);
    so3_free(bc); so3_free(a_bc); so3_free(ca); so3_free(b_ca);
    so3_free(ab); so3_free(c_ab); so3_free(s1); so3_free(tot);
    return ok;
}

char *so3_to_str(const LieSO3 *a)
{
    char *s0 = bq_to_str(a->v[0]), *s1 = bq_to_str(a->v[1]), *s2 = bq_to_str(a->v[2]);
    size_t len = strlen(s0) + strlen(s1) + strlen(s2) + 16;
    char *out = (char *) malloc(len);
    snprintf(out, len, "(%s, %s, %s)", s0, s1, s2);
    free(s0); free(s1); free(s2);
    return out;
}

static void *so3_t_zero(const void *ctx) { (void)ctx; return so3_new(NULL, NULL, NULL); }
static void *so3_t_copy(const void *ctx, const void *a) { (void)ctx; const LieSO3 *l = (const LieSO3 *)a; return so3_new(l->v[0], l->v[1], l->v[2]); }
static void so3_t_free(const void *ctx, void *a) { (void)ctx; so3_free((LieSO3 *)a); }
static bool so3_t_eq(const void *ctx, const void *a, const void *b)
{
    (void)ctx;
    const LieSO3 *la = (const LieSO3 *)a, *lb = (const LieSO3 *)b;
    return bq_cmp(la->v[0], lb->v[0]) == 0 && bq_cmp(la->v[1], lb->v[1]) == 0 && bq_cmp(la->v[2], lb->v[2]) == 0;
}
static void *so3_t_add(const void *ctx, const void *a, const void *b) { (void)ctx; return so3_add((const LieSO3 *)a, (const LieSO3 *)b); }
static void *so3_t_neg(const void *ctx, const void *a)
{
    (void)ctx;
    const LieSO3 *l = (const LieSO3 *)a;
    BigRat *nx = bq_neg(l->v[0]), *ny = bq_neg(l->v[1]), *nz = bq_neg(l->v[2]);
    LieSO3 *r = so3_new(nx, ny, nz);
    bq_free(nx); bq_free(ny); bq_free(nz);
    return r;
}
static void *so3_t_bracket(const void *ctx, const void *a, const void *b) { (void)ctx; return so3_bracket((const LieSO3 *)a, (const LieSO3 *)b); }
static void *so3_t_scale(const void *ctx, const BigRat *s, const void *v)
{
    (void)ctx;
    const LieSO3 *l = (const LieSO3 *)v;
    BigRat *x = bq_mul(s, l->v[0]), *y = bq_mul(s, l->v[1]), *z = bq_mul(s, l->v[2]);
    LieSO3 *r = so3_new(x, y, z);
    bq_free(x); bq_free(y); bq_free(z);
    return r;
}
static char *so3_t_str(const void *ctx, const void *a) { (void)ctx; return so3_to_str((const LieSO3 *)a); }

static const AlgTraits s_traits_so3 = {
    "LieAlgebra so(3)", ALG_LIE_ALGEBRA, false, false, NULL,
    so3_t_zero, NULL, so3_t_copy, so3_t_free, so3_t_eq, so3_t_add, so3_t_neg, NULL, NULL, NULL, so3_t_bracket, so3_t_scale, so3_t_str
};

const AlgTraits *traits_so3(void) { return &s_traits_so3; }

// ============================================================================
// Axiom Verification over Sample Sets
// ============================================================================

bool alg_verify_group_axioms(const AlgTraits *t, const void *ctx, void *const *samples, size_t count)
{
    if (!t || !alg_kind_satisfies(t->kind, ALG_GROUP) || count == 0) return false;
    void *id = t->one ? t->one(ctx) : t->zero(ctx);
    bool ok = true;

    // 1. Identity & Inverse check for each sample
    for (size_t i = 0; i < count && ok; i++)
    {
        void *a = samples[i];
        void *ai = t->mul(ctx, a, id);
        void *ia = t->mul(ctx, id, a);
        if (!t->eq(ctx, ai, a) || !t->eq(ctx, ia, a)) ok = false;
        t->free_elem(ctx, ai);
        t->free_elem(ctx, ia);

        bool inv_ok = false;
        void *inv_a = t->inv(ctx, a, &inv_ok);
        if (!inv_ok) { ok = false; break; }
        void *a_inv = t->mul(ctx, a, inv_a);
        if (!t->eq(ctx, a_inv, id)) ok = false;
        t->free_elem(ctx, inv_a);
        t->free_elem(ctx, a_inv);
    }

    // 2. Associativity check over triples
    size_t limit = count > 8 ? 8 : count;
    for (size_t i = 0; i < limit && ok; i++)
    {
        for (size_t j = 0; j < limit && ok; j++)
        {
            for (size_t k = 0; k < limit && ok; k++)
            {
                void *ab = t->mul(ctx, samples[i], samples[j]);
                void *ab_c = t->mul(ctx, ab, samples[k]);
                void *bc = t->mul(ctx, samples[j], samples[k]);
                void *a_bc = t->mul(ctx, samples[i], bc);
                if (!t->eq(ctx, ab_c, a_bc)) ok = false;
                t->free_elem(ctx, ab); t->free_elem(ctx, ab_c);
                t->free_elem(ctx, bc); t->free_elem(ctx, a_bc);
            }
        }
    }

    t->free_elem(ctx, id);
    return ok;
}

bool alg_verify_ring_axioms(const AlgTraits *t, const void *ctx, void *const *samples, size_t count)
{
    if (!t || !alg_kind_satisfies(t->kind, ALG_RING) || count == 0) return false;
    void *z = t->zero(ctx);
    bool ok = true;

    for (size_t i = 0; i < count && ok; i++)
    {
        void *a = samples[i];
        void *az = t->add(ctx, a, z);
        if (!t->eq(ctx, az, a)) ok = false;
        t->free_elem(ctx, az);
    }

    size_t limit = count > 6 ? 6 : count;
    for (size_t i = 0; i < limit && ok; i++)
    {
        for (size_t j = 0; j < limit && ok; j++)
        {
            // Additive commutativity
            void *ab = t->add(ctx, samples[i], samples[j]);
            void *ba = t->add(ctx, samples[j], samples[i]);
            if (!t->eq(ctx, ab, ba)) ok = false;
            t->free_elem(ctx, ab); t->free_elem(ctx, ba);

            for (size_t k = 0; k < limit && ok; k++)
            {
                // Left distributivity: a*(b+c) == a*b + a*c
                void *bc = t->add(ctx, samples[j], samples[k]);
                void *lhs = t->mul(ctx, samples[i], bc);
                void *ab_m = t->mul(ctx, samples[i], samples[j]);
                void *ac_m = t->mul(ctx, samples[i], samples[k]);
                void *rhs = t->add(ctx, ab_m, ac_m);
                if (!t->eq(ctx, lhs, rhs)) ok = false;
                t->free_elem(ctx, bc); t->free_elem(ctx, lhs);
                t->free_elem(ctx, ab_m); t->free_elem(ctx, ac_m); t->free_elem(ctx, rhs);
            }
        }
    }

    t->free_elem(ctx, z);
    return ok;
}

