#ifndef __MATHY_TARSKI_H__
#define __MATHY_TARSKI_H__

#include <stdbool.h>
#include <stddef.h>
#include <tower/tower.h>

// ============================================================================
// Quantifier-free decision procedure for the real closed field R, one variable.
//
// A system is a conjunction of polynomial (in)equalities in a single variable
// with rational coefficients.  The procedure is exact (no floating point) and
// is a decision procedure, not an approximation:
//
//   1. every constraint polynomial is replaced by its square-free part to
//      obtain the finite set of real roots that can change any sign;
//   2. the union U of all roots is built as the square-free least common
//      multiple, so every root of every constraint is a root of U;
//   3. the real roots of U are isolated into disjoint rational intervals by
//      Sturm sequences (qp_sturm_count) plus bisection; split points are
//      chosen to avoid roots, so all interval endpoints are root-free;
//   4. the real line is partitioned into the finitely many cells
//      (-inf,r1), {r1}, (r1,r2), {r2}, ..., (rk,+inf);
//   5. on an open cell every polynomial has constant sign, checked at an
//      exact rational sample point; at a root ri of U the sign of a
//      constraint p is 0 exactly when p has a root inside ri's isolating
//      interval (a Sturm count), otherwise it is p's (constant) sign on that
//      interval.
//
// Every cell is tested, so `true` means a real solution exists and `false`
// means none does.  Constants and the zero polynomial are handled without
// special cases leaking through: a zero polynomial is exactly 0 everywhere.
// ============================================================================

typedef enum
{
    TARSKI_LT, // p(x) <  0
    TARSKI_LE, // p(x) <= 0
    TARSKI_GT, // p(x) >  0
    TARSKI_GE, // p(x) >= 0
    TARSKI_EQ, // p(x) == 0
    TARSKI_NE  // p(x) != 0
} TarskiRel;

typedef struct
{
    const QPoly *poly; // borrowed, not owned
    TarskiRel rel;
} TarskiConstraint;

typedef struct
{
    const TarskiConstraint *cons; // borrowed array
    size_t n;
} TarskiSystem;

// True iff the conjunction has a real solution.
bool tarski_decide(const TarskiSystem *sys);

// Convenience wrapper for an array of constraints.
bool tarski_satisfiable(const TarskiConstraint *cons, size_t n);

// True iff every real solution of `premise` satisfies `conclusion`, i.e. the
// system premise AND NOT conclusion is unsatisfiable.
bool tarski_implies(const TarskiConstraint *premise, size_t np,
                    const TarskiConstraint *conclusion, size_t nc);

#endif
