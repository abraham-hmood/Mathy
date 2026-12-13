#ifndef __MATHY_EXACT_H__
#define __MATHY_EXACT_H__

// ============================================================================
// Exact number tower — unified dispatch over Z, Q, Qbar, C, H, F_p, R(approx).
//
// Every scalar inside the symbolic engine is an `Exact`.  Double precision is
// only produced when the caller explicitly asks for an approximation
// (ex_to_double) or when an operation genuinely cannot stay exact (mixing a
// transcendental approximation with an algebraic value).
// ============================================================================

#include <tower/tower.h>
#include <stdbool.h>
#include <stddef.h>

typedef enum
{
    EXACT_Q = 0,      // exact rational  (contains Z)
    EXACT_ALG,        // real algebraic number (Qbar)
    EXACT_CX,         // exact complex over Q
    EXACT_QUAT,       // exact quaternion over Q
    EXACT_FP,         // finite field element F_p
    EXACT_DOUBLE      // numerical approximation (double) — opt-in only
} ExactKind;

typedef struct Exact Exact;
struct Exact
{
    ExactKind kind;
    union
    {
        BigRat *q;
        AlgNum *alg;
        ExactComplex *cx;
        ExactQuaternion *quat;
        FpElem *fp;
        double dbl;
    } u;
};

const char *ex_kind_name(ExactKind kind);

// Constructors (take ownership-free copies of their arguments).
Exact *ex_zero(void);
Exact *ex_one(void);
Exact *ex_from_i64(int64_t n);
Exact *ex_from_q(const BigRat *q);
Exact *ex_from_q_nd(int64_t n, int64_t d);
Exact *ex_from_alg(const AlgNum *a);
Exact *ex_from_cx(const ExactComplex *c);
Exact *ex_from_quat(const ExactQuaternion *h);
Exact *ex_from_double(double d);
Exact *ex_from_fp(const FpElem *e);

// Parse "3", "-7", "3/4", "0.125", "1e-3" exactly (decimals become rationals).
Exact *ex_from_str(const char *s);
// Parse a decimal literal that the language lexer produced.
Exact *ex_from_literal(const char *text);

Exact *ex_copy(const Exact *a);
void ex_free(Exact *a);

bool ex_is_zero(const Exact *a);
bool ex_is_one(const Exact *a);
bool ex_is_negative(const Exact *a);
bool ex_is_rational(const Exact *a);
bool ex_is_integer(const Exact *a);
bool ex_is_real(const Exact *a);
bool ex_eq(const Exact *a, const Exact *b);
int ex_cmp(const Exact *a, const Exact *b);

Exact *ex_neg(const Exact *a);
Exact *ex_abs(const Exact *a);
Exact *ex_add(const Exact *a, const Exact *b);
Exact *ex_sub(const Exact *a, const Exact *b);
Exact *ex_mul(const Exact *a, const Exact *b);
Exact *ex_div(const Exact *a, const Exact *b, bool *ok);
Exact *ex_inv(const Exact *a, bool *ok);
Exact *ex_pow(const Exact *a, const Exact *b, bool *ok);

// Exact square/nth root when possible, otherwise an algebraic number.
Exact *ex_sqrt(const Exact *a, bool *exact_root);
Exact *ex_nth_root(const Exact *a, uint64_t n, bool *exact_root);

BigRat *ex_to_q(const Exact *a);       // exact rationalisation or NULL
double ex_to_double(const Exact *a);
Exact *ex_approx(const Exact *a);      // force EXACT_DOUBLE
char *ex_to_str(const Exact *a);

// Numeric comparison helper used by root isolation / sorting.
int ex_sign(const Exact *a);

#endif
