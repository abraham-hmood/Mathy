#ifndef __MATHY_ALGEBRA_H__
#define __MATHY_ALGEBRA_H__

#include <tower/tower.h>
#include <stdbool.h>
#include <stddef.h>

// ============================================================================
// 1. Abstract Algebraic Hierarchy (Typeclasses / Traits)
// ============================================================================
typedef enum
{
    ALG_MAGMA = 0,
    ALG_MONOID,
    ALG_GROUP,
    ALG_ABELIAN_GROUP,
    ALG_RING,
    ALG_COMM_RING,
    ALG_FIELD,
    ALG_VECTOR_SPACE,
    ALG_LIE_ALGEBRA,
    ALG_MANIFOLD
} AlgKind;

typedef struct AlgTraits AlgTraits;
struct AlgTraits
{
    const char *name;
    AlgKind kind;
    bool is_commutative;
    bool is_associative;
    void *ctx; // e.g., prime modulus p, dimension n, etc.

    void *(*zero)(const void *ctx);
    void *(*one)(const void *ctx);
    void *(*copy)(const void *ctx, const void *a);
    void (*free_elem)(const void *ctx, void *a);
    bool (*eq)(const void *ctx, const void *a, const void *b);
    void *(*add)(const void *ctx, const void *a, const void *b);
    void *(*neg)(const void *ctx, const void *a);
    void *(*sub)(const void *ctx, const void *a, const void *b);
    void *(*mul)(const void *ctx, const void *a, const void *b);
    void *(*inv)(const void *ctx, const void *a, bool *ok);
    void *(*bracket)(const void *ctx, const void *a, const void *b); // Lie bracket [a, b]
    void *(*scale)(const void *ctx, const BigRat *s, const void *v);
    char *(*to_str)(const void *ctx, const void *a);
};

// Prebuilt algebraic structure traits
const AlgTraits *traits_Q(void);
const AlgTraits *traits_C(void);
const AlgTraits *traits_H(void);
const AlgTraits *traits_Fp(void);
const AlgTraits *traits_Zn(void);   // Additive group Z/nZ (ctx = &n)
const AlgTraits *traits_Sn(void);   // Symmetric group S_n (ctx = &n)
const AlgTraits *traits_so3(void);  // Lie algebra so(3) with cross-product bracket

bool alg_kind_satisfies(AlgKind actual, AlgKind required);
const char *alg_kind_name(AlgKind kind);

// Permutation element for Symmetric Group S_n
typedef struct
{
    size_t n;
    size_t *perm;
} PermElem;

PermElem *perm_identity(size_t n);
PermElem *perm_from_array(size_t n, const size_t *arr);
PermElem *perm_compose(const PermElem *a, const PermElem *b);
PermElem *perm_inverse(const PermElem *a);
PermElem *perm_commutator(const PermElem *a, const PermElem *b);
size_t perm_order(const PermElem *a);
bool perm_eq(const PermElem *a, const PermElem *b);
void perm_free(PermElem *a);
char *perm_to_str(const PermElem *a);

// Lie algebra so(3) element (3-vector over Q with [u, v] = u x v)
typedef struct
{
    BigRat *v[3];
} LieSO3;

LieSO3 *so3_new(const BigRat *x, const BigRat *y, const BigRat *z);
LieSO3 *so3_bracket(const LieSO3 *a, const LieSO3 *b);
bool so3_verify_jacobi(const LieSO3 *a, const LieSO3 *b, const LieSO3 *c);
void so3_free(LieSO3 *a);
char *so3_to_str(const LieSO3 *a);

// Axiom verification helpers
bool alg_verify_group_axioms(const AlgTraits *t, const void *ctx, void *const *samples, size_t count);
bool alg_verify_ring_axioms(const AlgTraits *t, const void *ctx, void *const *samples, size_t count);

// ============================================================================
// 2. Multivariate Polynomials over Q & Buchberger's Gröbner Basis Engine
// ============================================================================
#define MPOLY_MAX_VARS 16

typedef enum
{
    MONO_LEX = 0,
    MONO_GRLEX,
    MONO_GREVLEX
} MonomialOrder;

typedef struct
{
    BigRat *coeff;
    uint32_t exp[MPOLY_MAX_VARS];
} MTerm;

typedef struct
{
    MTerm *terms; // sorted descending by monomial order
    size_t count;
    size_t cap;
    size_t num_vars;
    char var_names[MPOLY_MAX_VARS][32];
    MonomialOrder order;
} MPoly;

typedef struct
{
    MPoly **polys;
    size_t count;
    size_t cap;
} MPolyList;

MPoly *mp_zero(size_t num_vars, const char vars[][32], MonomialOrder order);
MPoly *mp_const(const BigRat *c, size_t num_vars, const char vars[][32], MonomialOrder order);
MPoly *mp_var(size_t var_idx, size_t num_vars, const char vars[][32], MonomialOrder order);
MPoly *mp_copy(const MPoly *p);
void mp_free(MPoly *p);
bool mp_is_zero(const MPoly *p);
bool mp_is_const(const MPoly *p);
void mp_add_term(MPoly *p, const BigRat *c, const uint32_t *exp);
void mp_normalize(MPoly *p);
char *mp_to_str(const MPoly *p);

MPoly *mp_neg(const MPoly *p);
MPoly *mp_add(const MPoly *a, const MPoly *b);
MPoly *mp_sub(const MPoly *a, const MPoly *b);
MPoly *mp_mul(const MPoly *a, const MPoly *b);
MPoly *mp_pow_u32(const MPoly *a, uint32_t e);
MPoly *mp_monic(const MPoly *p);

// Multivariate polynomial division with proof quotients: f = sum(q_i * g_i) + r
void mp_divmod(const MPoly *f, MPoly *const *divisors, size_t num_divisors,
               MPoly ***quotients_out, MPoly **rem_out);
MPoly *mp_spoly(const MPoly *f, const MPoly *g);

// Buchberger's Algorithm -> Reduced Gröbner Basis
MPolyList *mp_list_new(void);
void mp_list_push(MPolyList *list, MPoly *p);
void mp_list_free(MPolyList *list);
MPolyList *groebner_basis(const MPolyList *generators);

// Root extraction from univariate polynomial in a Gröbner basis
QPoly *mp_to_qpoly(const MPoly *p, size_t var_idx, bool *is_univariate);
BigRat **qpoly_rational_roots(const QPoly *p, size_t *out_count);

#endif

