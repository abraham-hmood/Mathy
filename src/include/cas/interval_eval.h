#ifndef __MATHY_INTERVAL_EVAL_H__
#define __MATHY_INTERVAL_EVAL_H__

// ============================================================================
// Certified evaluation of symbolic expressions over exact rational intervals.
//
// The tower's `Interval` type is double-based (it rounds in binary floating
// point), so it cannot certify a bound over Q.  This module carries its own
// interval type whose endpoints are exact BigRat values; every operation is
// rounded outward in Q, therefore every enclosure it returns is a theorem
// about the real value of the expression, not a sampled estimate.
//
// Proven (rigorous) enclosures are available for:
//     +, -, *            (four-corner interval arithmetic)
//     /                  (only when the divisor interval excludes 0)
//     ^n, n in Z         (including negative n when the base excludes 0)
//     sqrt               (only on intervals with lo >= 0)
//     abs
//     exp, log           (exp on |x| <= 50, log on lo > 0)
//     sin, cos, tan      (tan only when the cosine enclosure excludes 0)
//     sinh, cosh, tanh   (via certified exp)
//     atan
//     pi is certified by Machin's formula  pi = 16 atan(1/5) - 4 atan(1/239)
//     with the alternating-series remainder; no floating point is used.
//
// Refused (returns false) rather than approximated:
//     free variables other than the one bound; constants that are not
//     rational (non-rational algebraic numbers, complex values); asin/acos
//     and any other function without a proof here; division by an interval
//     containing 0; even roots of negative intervals; exp of arguments with
//     |x| > 50; and any series that does not reach the internal tolerance
//     within its term budget.
//
// A refusal is never a "maybe": it means this module will not claim a bound.
// ============================================================================

#include <sym/sym.h>
#include <tower/tower.h>
#include <stdbool.h>

// Exact closed interval [lo, hi], lo <= hi, endpoints reduced BigRats.  The
// struct is opaque so endpoints can only be built through the rounding-exact
// constructors below.
typedef struct QIv QIv;

// Takes ownership of both endpoints; returns NULL on allocation failure.
QIv *qiv_from_rats(BigRat *lo, BigRat *hi);
QIv *qiv_point_rat(const BigRat *x);          // copies x
void qiv_free(QIv *iv);
bool qiv_endpoints(const QIv *iv, BigRat **lo, BigRat **hi);  // copies out
char *qiv_to_str(const QIv *iv);

// Rigorous enclosure of `expr` under the binding var = x.
// On success *out is owned by the caller.  Returns false when no proof is
// available (see the list above).
bool ive_eval(const Sym *expr, const char *var, const QIv *x, QIv **out);

// Sign certificate: +1 when the enclosure is strictly positive, -1 when it is
// strictly negative, 0 when the enclosure is exactly the point zero.
// Returns false when the enclosure straddles zero.
bool ive_sign(const Sym *expr, const char *var, const QIv *x, int *sign);

bool ive_certify_positive(const Sym *expr, const char *var, const QIv *x);
bool ive_certify_nonnegative(const Sym *expr, const char *var, const QIv *x);

// Decides a relation over the box: 1 = proved true, 0 = proved false,
// -1 = not decided by the enclosures (unknown, not an error).
int ive_rel(const Sym *rel, const char *var, const QIv *x);

// Releases the cached certified bounds of pi (also done by a destructor).
void ive_cleanup(void);

#endif
