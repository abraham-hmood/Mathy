#define _GNU_SOURCE
#include <cas/tarski.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void check(bool cond, const char *what)
{
    if (!cond)
    {
        printf("FAIL %s\n", what);
        failures++;
    }
}

// Build p(x) = coeffs[0] + coeffs[1]*x + ...
static QPoly *mkpoly(size_t n, const char *const *coeffs)
{
    BigRat **c = (BigRat **) malloc(n * sizeof(BigRat *));
    for (size_t i = 0; i < n; i++) c[i] = bq_from_str(coeffs[i]);
    QPoly *p = qp_from_coeffs(c, n);
    for (size_t i = 0; i < n; i++) bq_free(c[i]);
    free(c);
    return p;
}

#define MK(...) mkpoly(sizeof((const char *[]){ __VA_ARGS__ }) / sizeof(const char *), \
                        (const char *[]){ __VA_ARGS__ })

static TarskiConstraint con(const QPoly *p, TarskiRel r)
{
    TarskiConstraint c = { p, r };
    return c;
}

static bool sat(const TarskiConstraint *cs, size_t n)
{
    return tarski_satisfiable(cs, n);
}

int main(void)
{
    // ---- x^2 + 1 > 0 is true; < 0 is false --------------------------------
    QPoly *p1 = MK("1", "0", "1");
    check(sat(&(TarskiConstraint){ p1, TARSKI_GT }, 1), "x^2+1 > 0");
    check(!sat(&(TarskiConstraint){ p1, TARSKI_LT }, 1), "not x^2+1 < 0");
    check(!sat(&(TarskiConstraint){ p1, TARSKI_EQ }, 1), "x^2+1 = 0 has no real root");

    // ---- x^2 - 2 ----------------------------------------------------------
    QPoly *p2 = MK("-2", "0", "1");
    check(sat(&(TarskiConstraint){ p2, TARSKI_LT }, 1), "x^2-2 < 0 (e.g. x=0)");
    check(sat(&(TarskiConstraint){ p2, TARSKI_EQ }, 1),
          "x^2-2 = 0 over R (roots +-sqrt(2)); rational-root-only would be false");
    check(sat(&(TarskiConstraint){ p2, TARSKI_NE }, 1), "x^2-2 != 0");
    // x^2 < 2  and  x > 3  is contradictory
    QPoly *p3 = MK("-3", "1");
    {
        TarskiConstraint cs[2] = { { p2, TARSKI_LT }, { p3, TARSKI_GT } };
        check(!sat(cs, 2), "x^2<2 and x>3 unsatisfiable");
    }

    // ---- (x-1)(x-2) > 0 and x < 1.5 --------------------------------------
    QPoly *a1 = MK("-1", "1"), *a2 = MK("-2", "1");
    QPoly *prod = qp_mul(a1, a2);
    {
        TarskiConstraint cs[2] = { { prod, TARSKI_GT }, { a1, TARSKI_LT } };
        check(sat(cs, 2), "(x-1)(x-2)>0 and x<1");
        TarskiConstraint cs2[3] = { { prod, TARSKI_GT }, { a1, TARSKI_GT }, { a2, TARSKI_LT } };
        check(!sat(cs2, 3), "(x-1)(x-2)>0 with 1<x<2 is unsat");
    }

    // ---- x^2 < 0 is false; x >= 0 <= x and x != 0 ------------------------
    QPoly *x = MK("0", "1");
    QPoly *xsq = MK("0", "0", "1");
    check(!sat(&(TarskiConstraint){ xsq, TARSKI_LT }, 1), "x^2 < 0");
    {
        TarskiConstraint cs[3] = { { x, TARSKI_GE }, { x, TARSKI_LE }, { x, TARSKI_NE } };
        check(!sat(cs, 3), "x>=0, x<=0, x!=0");
    }

    // ---- repeated roots ---------------------------------------------------
    QPoly *sq = qp_mul(a1, a1); // (x-1)^2
    check(sat(&(TarskiConstraint){ sq, TARSKI_LE }, 1), "(x-1)^2 <= 0 at x=1");
    check(!sat(&(TarskiConstraint){ sq, TARSKI_LT }, 1), "(x-1)^2 < 0");
    check(sat(&(TarskiConstraint){ sq, TARSKI_EQ }, 1), "(x-1)^2 = 0");

    // ---- zero polynomial and constants ------------------------------------
    QPoly *zero = qp_zero();
    QPoly *c0 = MK("0");
    QPoly *c5 = MK("5");
    check(sat(&(TarskiConstraint){ zero, TARSKI_EQ }, 1), "0 = 0");
    check(sat(&(TarskiConstraint){ c0, TARSKI_EQ }, 1), "constant 0 = 0");
    check(!sat(&(TarskiConstraint){ zero, TARSKI_LT }, 1), "0 < 0 false");
    check(sat(&(TarskiConstraint){ zero, TARSKI_GE }, 1), "0 >= 0 true");
    check(sat(&(TarskiConstraint){ c5, TARSKI_GT }, 1), "5 > 0");
    check(!sat(&(TarskiConstraint){ c5, TARSKI_EQ }, 1), "5 = 0 false");

    // ---- degree six: (x^2-1)(x^2-4)(x^2-9) > 0 ---------------------------
    QPoly *q1 = MK("-1", "0", "1"), *q4 = MK("-4", "0", "1"), *q9 = MK("-9", "0", "1");
    QPoly *tmp = qp_mul(q1, q4);
    QPoly *deg6 = qp_mul(tmp, q9);
    check(sat(&(TarskiConstraint){ deg6, TARSKI_GT }, 1), "deg 6 > 0 at x=1.5");
    check(sat(&(TarskiConstraint){ deg6, TARSKI_LT }, 1), "deg 6 < 0 at x=0");

    // ---- implication ------------------------------------------------------
    {
        TarskiConstraint pre = { x, TARSKI_GT };
        TarskiConstraint happy = { x, TARSKI_GE };
        TarskiConstraint sad = { a2, TARSKI_GT }; // x > 2
        check(tarski_implies(&pre, 1, &happy, 1), "x>0 implies x>=0");
        check(!tarski_implies(&pre, 1, &sad, 1), "x>0 does not imply x>2");
        TarskiConstraint pre2[2] = { { xsq, TARSKI_EQ }, { x, TARSKI_GT } };
        TarskiConstraint conc = { a1, TARSKI_EQ };
        check(tarski_implies(pre2, 2, &conc, 1), "x^2=1 and x>0 implies x=1");
    }

    qp_free(p1);
    qp_free(p2);
    qp_free(p3);
    qp_free(a1);
    qp_free(a2);
    qp_free(prod);
    qp_free(x);
    qp_free(xsq);
    qp_free(sq);
    qp_free(zero);
    qp_free(c0);
    qp_free(c5);
    qp_free(q1);
    qp_free(q4);
    qp_free(q9);
    qp_free(tmp);
    qp_free(deg6);

    printf(failures ? "\nTARSKI: %d failures\n" : "\nTARSKI: all checks passed\n", failures);
    return failures ? 1 : 0;
}
