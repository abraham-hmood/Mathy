// Self-test for the exact number tower (Z, Q, Qbar, C, H, Fp, Fp^n, K[[x]], intervals).
#include <tower/tower.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

static int failures = 0;

static void check(bool cond, const char *what)
{
    if (!cond)
    {
        printf("FAIL: %s\n", what);
        failures++;
    }
}

static void check_str(const char *got, const char *want, const char *what)
{
    if (!got || strcmp(got, want) != 0)
    {
        printf("FAIL: %s (got '%s', want '%s')\n", what, got ? got : "(null)", want);
        failures++;
    }
}

int main(void)
{
    // ---------------- Z ----------------
    BigInt *a = bi_from_str("123456789012345678901234567890");
    BigInt *b = bi_from_str("987654321098765432109876543210");
    BigInt *prod = bi_mul(a, b);
    char *ps = bi_to_str(prod);
    check_str(ps, "121932631137021795226185032733622923332237463801111263526900", "bigint multiply");
    free(ps);

    BigInt *q = NULL, *r = NULL;
    check(bi_divmod(prod, a, &q, &r), "bigint divmod ok");
    check(bi_is_zero(r), "bigint divmod remainder");
    check(bi_cmp(q, b) == 0, "bigint divmod quotient");
    bi_free(q); bi_free(r);

    BigInt *g = bi_gcd(bi_from_str("1071"), bi_from_str("462"));
    check_str((char *) (ps = bi_to_str(g)), "21", "bigint gcd");
    free(ps);
    bi_free(g);

    BigInt *m = bi_from_str("1000000007");
    bool ok = false;
    BigInt *inv = bi_modinv(bi_from_str("3"), m, &ok);
    check(ok, "modinv exists");
    BigInt *chk = bi_mod(bi_mul(inv, bi_from_i64(3)), m);
    check_str((char *) (ps = bi_to_str(chk)), "1", "modinv 3 * 3^-1 = 1");
    free(ps);

    BigInt *mp = bi_modpow(bi_from_i64(2), bi_from_i64(100), m);
    check_str((char *) (ps = bi_to_str(mp)), "976371285", "2^100 mod 1e9+7");
    free(ps);

    // ---------------- Q ----------------
    BigRat *x = bq_from_str("1/3");
    BigRat *y = bq_from_str("1/6");
    BigRat *s = bq_add(x, y);
    check_str((char *) (ps = bq_to_str(s)), "1/2", "1/3 + 1/6 = 1/2 exact");
    free(ps);

    BigRat *d = bq_from_str("0.25");
    check_str((char *) (ps = bq_to_str(d)), "1/4", "decimal 0.25 -> 1/4");
    free(ps);

    BigRat *third = bq_from_str("1/3");
    BigRat *three = bq_from_i64(3, 1);
    BigRat *one = bq_mul(third, three);
    check(bq_is_one(one), "(1/3)*3 = 1 exact");

    BigRat *big = bq_from_str("1/100000000000000000000000000000000000001");
    BigRat *big2 = bq_add(big, bq_from_str("1/100000000000000000000000000000000000001"));
    check_str((char *) (ps = bq_to_str(big2)), "2/100000000000000000000000000000000000001", "tiny rational add");
    free(ps);

    // ---------------- Q[x] ----------------
    BigRat *c[3] = { bq_from_i64(-1, 1), bq_from_i64(0, 1), bq_from_i64(1, 1) }; // x^2 - 1
    QPoly *p = qp_from_coeffs(c, 3);
    QPoly *dp = qp_deriv(p);
    char *ds = qp_to_str(dp, "x");
    check_str(ds, "2*x", "d/dx (x^2 - 1) = 2x");
    free(ds);

    BigRat *x1[2] = { bq_from_i64(1, 1), bq_from_i64(1, 1) }; // x + 1
    QPoly *div = qp_from_coeffs(x1, 2);
    QPoly *quo = NULL, *rem = NULL;
    qp_divmod(p, div, &quo, &rem);
    char *qs = qp_to_str(quo, "x");
    check_str(qs, "x - 1", "(x^2-1)/(x+1) = x-1");
    free(qs);
    check(rem->is_zero, "remainder zero");

    // ---------------- Qbar ----------------
    bool aok = false;
    BigRat *two = bq_from_i64(2, 1);
    AlgNum *sqrt2 = alg_sqrt_rat(two, &aok);
    check(aok && sqrt2, "sqrt(2) is algebraic");
    if (sqrt2)
    {
        AlgNum *sq = alg_mul(sqrt2, sqrt2);
        check(alg_cmp(sq, alg_from_rat(two)) == 0, "sqrt(2)^2 = 2");
        double approx = alg_to_double(sqrt2);
        check(fabs(approx - 1.41421356237) < 1e-9, "sqrt(2) numeric");
        alg_free(sq);
    }

    // ---------------- C / H ----------------
    BigRat *zero = bq_from_i64(0, 1);
    BigRat *img = bq_from_i64(1, 1);
    ExactComplex *i = cx_new(zero, img);
    ExactComplex *i2 = cx_mul(i, i);
    check(bq_cmp(i2->re, bq_from_i64(-1, 1)) == 0 && bq_is_zero(i2->im), "i^2 = -1");
    char *cs = cx_to_str(i2);
    check_str(cs, "-1", "i^2 prints -1");
    free(cs);

    ExactQuaternion *qi = qt_new(NULL, bq_from_i64(1, 1), NULL, NULL);
    ExactQuaternion *qj = qt_new(NULL, NULL, bq_from_i64(1, 1), NULL);
    ExactQuaternion *qk = qt_mul(qi, qj);
    check(bq_cmp(qk->z, bq_from_i64(1, 1)) == 0, "i*j = k");
    ExactQuaternion *qji = qt_mul(qj, qi);
    check(bq_cmp(qji->z, bq_from_i64(-1, 1)) == 0, "j*i = -k (non-commutative)");
    ExactQuaternion *nrm = qt_mul(qi, qt_conj(qi));
    check(bq_cmp(nrm->w, bq_from_i64(1, 1)) == 0, "i * conj(i) = 1");

    // ---------------- F_p / F_p^n ----------------
    BigInt *p7 = bi_from_i64(7);
    FpElem *f3 = fp_new(bi_from_i64(3), p7);
    FpElem *f5 = fp_new(bi_from_i64(5), p7);
    FpElem *fp = fp_mul(f3, f5, &ok);
    check_str((char *) (ps = fp_to_str(fp)), "1 (mod 7)", "3*5 = 1 in F_7");
    free(ps);
    FpElem *finv = fp_inv(f3, &ok);
    check(ok, "3 invertible mod 7");
    fp_free(finv);

    // F_4 = F_2[x]/(x^2+x+1)
    BigInt *p2 = bi_from_i64(2);
    BigInt *mod4[3] = { bi_from_i64(1), bi_from_i64(1), bi_from_i64(1) };
    BigInt *alpha[2] = { bi_from_i64(0), bi_from_i64(1) };
    FpnElem *e = fpn_new(p2, alpha, 2, mod4, 3);
    FpnElem *e2 = fpn_mul(e, e, &ok);
    check(ok, "F_4 multiply ok");
    FpnElem *e3 = fpn_mul(e2, e, &ok);
    check_str((char *) (ps = fpn_to_str(e3, "a")), "1", "alpha^3 = 1 in F_4");
    free(ps);

    // ---------------- K[[x]] ----------------
    PowerSeries *sv = ps_var(8);
    PowerSeries *s2 = ps_mul(sv, sv);
    char *ss = ps_to_str(s2, "x");
    check_str(ss, "x^2 + O(x^8)", "x*x = x^2 + O(x^8)");
    free(ss);

    PowerSeries *ex = ps_exp(7);
    char *es = ps_to_str(ex, "x");
    printf("  exp series: %s\n", es);
    free(es);

    // exp(x) * exp(-x) = 1 + O(x^n)
    PowerSeries *neg = ps_zero(7);
    for (size_t i = 0; i < 7; i++)
    {
        bq_free(neg->coeffs[i]);
        BigRat *c2 = bq_copy(ex->coeffs[i]);
        if (i % 2 == 1)
        {
            BigRat *n = bq_neg(c2);
            bq_free(c2);
            c2 = n;
        }
        neg->coeffs[i] = c2;
    }
    PowerSeries *prod2 = ps_mul(ex, neg);
    check(bq_is_one(prod2->coeffs[0]) && bq_is_zero(prod2->coeffs[1]) && bq_is_zero(prod2->coeffs[6]),
          "exp(x)*exp(-x) = 1 mod x^7");

    // ---------------- Intervals ----------------
    Interval iv = iv_make(1.0, 1.0);
    Interval sq = iv_sqrt(iv, &ok);
    check(ok && iv_contains(sq, 1.0), "sqrt([1,1]) contains 1");
    Interval third_iv = iv_div(iv_make(1, 1), iv_make(3, 3), &ok);
    check(iv_contains(third_iv, 1.0 / 3.0), "1/3 interval contains 1/3");

    printf(failures == 0 ? "\nTOWER: all checks passed\n" : "\nTOWER: %d failures\n", failures);
    return failures ? 1 : 0;
}
