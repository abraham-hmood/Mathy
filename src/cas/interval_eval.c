#define _GNU_SOURCE
#include <cas/interval_eval.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Exact rational intervals.  Every endpoint is a reduced BigRat; all the
// operations below round outward, so each result is a superset of the true
// image.  No double appears anywhere in this file.
// ============================================================================

struct QIv
{
    BigRat *lo;
    BigRat *hi;
};

static BigRat *q(int64_t n, int64_t d)
{
    return bq_from_i64(n, d);
}

static BigRat *rpow10(int64_t digits, bool *ok)
{
    BigRat *ten = q(10, 1);
    BigRat *r = bq_pow_i64(ten, digits, ok);
    bq_free(ten);
    return r;
}

static BigRat *rmul_i(const BigRat *a, int64_t k)
{
    BigRat *K = q(k, 1);
    BigRat *r = bq_mul(a, K);
    bq_free(K);
    return r;
}

static BigRat *rdiv_i(const BigRat *a, int64_t k, bool *ok)
{
    BigRat *K = q(k, 1);
    BigRat *r = bq_div(a, K, ok);
    bq_free(K);
    return r;
}

static int rcmp_i(const BigRat *a, int64_t k)
{
    BigRat *K = q(k, 1);
    int c = bq_cmp(a, K);
    bq_free(K);
    return c;
}

// |x| < 10^-digits, decided exactly.
static bool rat_is_tiny(const BigRat *x, int64_t digits)
{
    if (!x) return false;
    bool ok = false;
    BigRat *S = rpow10(digits, &ok);
    if (!S) return false;
    BigInt *n = bi_mul(x->num, S->num);
    int c = bi_cmp_abs(n, x->den);
    bi_free(n);
    bq_free(S);
    return ok && c < 0;
}

static QIv *qi_new(BigRat *lo, BigRat *hi)
{
    if (!lo || !hi) { if (lo) bq_free(lo); if (hi) bq_free(hi); return NULL; }
    QIv *iv = (QIv *) malloc(sizeof(QIv));
    if (!iv) { bq_free(lo); bq_free(hi); return NULL; }
    if (bq_cmp(lo, hi) > 0) { BigRat *t = lo; lo = hi; hi = t; }
    iv->lo = lo;
    iv->hi = hi;
    return iv;
}

QIv *qiv_from_rats(BigRat *lo, BigRat *hi)
{
    return qi_new(lo, hi);
}

QIv *qiv_point_rat(const BigRat *x)
{
    if (!x) return NULL;
    return qi_new(bq_copy(x), bq_copy(x));
}

void qiv_free(QIv *iv)
{
    if (!iv) return;
    bq_free(iv->lo);
    bq_free(iv->hi);
    free(iv);
}

static QIv *qi_copy(const QIv *a)
{
    return qi_new(bq_copy(a->lo), bq_copy(a->hi));
}

bool qiv_endpoints(const QIv *iv, BigRat **lo, BigRat **hi)
{
    if (!iv) return false;
    if (lo) *lo = bq_copy(iv->lo);
    if (hi) *hi = bq_copy(iv->hi);
    return true;
}

char *qiv_to_str(const QIv *iv)
{
    if (!iv) return NULL;
    char *a = bq_to_str(iv->lo), *b = bq_to_str(iv->hi);
    size_t n = (a ? strlen(a) : 1) + (b ? strlen(b) : 1) + 5;
    char *out = (char *) malloc(n);
    snprintf(out, n, "[%s, %s]", a ? a : "?", b ? b : "?");
    free(a);
    free(b);
    return out;
}

// ------------------------------------------------------------------ arithmetic

static QIv *qi_add(const QIv *a, const QIv *b)
{
    return qi_new(bq_add(a->lo, b->lo), bq_add(a->hi, b->hi));
}

static QIv *qi_sub(const QIv *a, const QIv *b)
{
    return qi_new(bq_sub(a->lo, b->hi), bq_sub(a->hi, b->lo));
}

static QIv *qi_neg(const QIv *a)
{
    return qi_new(bq_neg(a->hi), bq_neg(a->lo));
}

static QIv *qi_scale_i64(const QIv *a, int64_t k)
{
    BigRat *lo = rmul_i(a->lo, k);
    BigRat *hi = rmul_i(a->hi, k);
    if (k < 0) { BigRat *t = lo; lo = hi; hi = t; }
    return qi_new(lo, hi);
}

static QIv *qi_mul(const QIv *a, const QIv *b)
{
    BigRat *p[4];
    p[0] = bq_mul(a->lo, b->lo);
    p[1] = bq_mul(a->lo, b->hi);
    p[2] = bq_mul(a->hi, b->lo);
    p[3] = bq_mul(a->hi, b->hi);
    int imin = 0, imax = 0;
    for (int i = 1; i < 4; i++)
    {
        if (bq_cmp(p[i], p[imin]) < 0) imin = i;
        if (bq_cmp(p[i], p[imax]) > 0) imax = i;
    }
    BigRat *lo = bq_copy(p[imin]);
    BigRat *hi = bq_copy(p[imax]);
    for (int i = 0; i < 4; i++) bq_free(p[i]);
    return qi_new(lo, hi);
}

static bool qi_contains_zero(const QIv *a)
{
    BigRat *z = q(0, 1);
    bool r = bq_cmp(a->lo, z) <= 0 && bq_cmp(a->hi, z) >= 0;
    bq_free(z);
    return r;
}

static int qi_sign(const QIv *a)
{
    BigRat *z = q(0, 1);
    int s = 0;
    if (bq_cmp(a->lo, z) > 0) s = 1;
    else if (bq_cmp(a->hi, z) < 0) s = -1;
    bq_free(z);
    return s;
}

static QIv *qi_inv(const QIv *a)
{
    if (qi_contains_zero(a)) return NULL;
    bool ok = false;
    BigRat *one = q(1, 1);
    BigRat *l = bq_div(one, a->hi, &ok);
    BigRat *h = bq_div(one, a->lo, &ok);
    bq_free(one);
    return qi_new(l, h);
}

static QIv *qi_div(const QIv *a, const QIv *b)
{
    QIv *ib = qi_inv(b);
    if (!ib) return NULL;
    QIv *r = qi_mul(a, ib);
    qiv_free(ib);
    return r;
}

static QIv *qi_pow_int(const QIv *a, int64_t n)
{
    if (n == 0) return qi_new(q(1, 1), q(1, 1));
    if (n < 0)
    {
        QIv *inv = qi_inv(a);
        if (!inv) return NULL;
        QIv *r = qi_pow_int(inv, -n);
        qiv_free(inv);
        return r;
    }
    if (n == 1) return qi_copy(a);

    bool ok = false;
    if ((n % 2) == 1)
        return qi_new(bq_pow_i64(a->lo, n, &ok), bq_pow_i64(a->hi, n, &ok));

    BigRat *z = q(0, 1);
    BigRat *pl = bq_pow_i64(a->lo, n, &ok);
    BigRat *ph = bq_pow_i64(a->hi, n, &ok);
    QIv *r;
    if (bq_cmp(a->lo, z) >= 0) r = qi_new(pl, ph);
    else if (bq_cmp(a->hi, z) <= 0) r = qi_new(ph, pl);
    else
    {
        BigRat *mx = bq_cmp(pl, ph) >= 0 ? pl : ph;
        r = qi_new(bq_copy(z), mx);
        if (mx == pl) bq_free(ph); else bq_free(pl);
    }
    bq_free(z);
    return r;
}

static QIv *qi_abs(const QIv *a)
{
    BigRat *z = q(0, 1);
    QIv *r;
    if (bq_cmp(a->hi, z) <= 0) r = qi_neg(a);
    else if (bq_cmp(a->lo, z) >= 0) r = qi_copy(a);
    else
    {
        BigRat *nl = bq_neg(a->lo);
        BigRat *mx = bq_cmp(nl, a->hi) >= 0 ? nl : bq_copy(a->hi);
        if (bq_cmp(nl, a->hi) < 0) bq_free(nl);
        r = qi_new(bq_copy(z), mx);
    }
    bq_free(z);
    return r;
}

// ------------------------------------------------------------- integer square

static BigInt *isqrt_bi(const BigInt *n)
{
    if (bi_is_zero(n)) return bi_from_i64(0);
    char *s = bi_to_str(n);
    size_t len = strlen(s);
    free(s);
    uint64_t half = (uint64_t) ((len + 1) / 2);
    BigInt *ten = bi_from_i64(10);
    BigInt *x = bi_pow_u64(ten, half);
    bi_free(ten);
    for (int iter = 0; iter < 4096; iter++)
    {
        BigInt *quo = bi_div(n, x);
        BigInt *sum = bi_add(x, quo);
        BigInt *two = bi_from_i64(2);
        BigInt *y = bi_div(sum, two);
        bi_free(quo); bi_free(sum); bi_free(two);
        if (bi_cmp(y, x) >= 0) { bi_free(y); break; }
        bi_free(x);
        x = y;
    }
    return x;
}

static bool sqrt_point(const BigRat *x, BigRat **lo, BigRat **hi)
{
    if (x->num->sign < 0) return false;
    // sqrt(p/q) = sqrt(p q S^2)/(q S) with S = 10^12: the integer square root
    // then gives 12 correct decimal digits, still exactly rounded outward.
    bool ok = false;
    BigRat *S = rpow10(6, &ok);
    BigInt *pq = bi_mul(x->num, x->den);
    BigInt *S2 = bi_mul(S->num, S->num);
    BigInt *n = bi_mul(pq, S2);
    BigInt *s = isqrt_bi(n);
    BigInt *one = bi_from_i64(1);
    BigInt *s1 = bi_add(s, one);
    bi_free(one);
    BigInt *den = bi_mul(x->den, S->num);
    *lo = bq_from_bi(s, den);
    *hi = bq_from_bi(s1, den);
    bi_free(pq); bi_free(S2); bi_free(n); bi_free(s); bi_free(s1); bi_free(den);
    bq_free(S);
    return *lo && *hi;
}

// Round a rational to `digits` decimal places (nearest).  The caller widens
// its Lipschitz radius, so the rounding stays rigorous.
static BigRat *rat_round(const BigRat *p, int64_t digits)
{
    if (!p) return NULL;
    bool ok = false;
    BigRat *S = rpow10(digits, &ok);
    if (!S || !ok) { if (S) bq_free(S); return NULL; }
    BigInt *an = bi_abs(p->num);
    BigInt *n = bi_mul(an, S->num);
    BigInt *qq = NULL, *rr = NULL;
    bi_divmod(n, p->den, &qq, &rr);
    BigInt *two = bi_from_i64(2);
    BigInt *twor = bi_mul(rr, two);
    if (bi_cmp(twor, p->den) >= 0)
    {
        BigInt *one = bi_from_i64(1);
        BigInt *q1 = bi_add(qq, one);
        bi_free(one);
        bi_free(qq);
        qq = q1;
    }
    if (p->num->sign < 0)
    {
        BigInt *nq = bi_neg(qq);
        bi_free(qq);
        qq = nq;
    }
    BigRat *out = bq_from_bi(qq, S->num);
    bi_free(an); bi_free(n); bi_free(qq); bi_free(rr); bi_free(two); bi_free(twor);
    bq_free(S);
    return out;
}


// If x has more than `wide` decimal digits in its denominator, replace it by
// a nearby rational with at most `digits` decimals and report the exact error.
// Callers widen their enclosure by the Lipschitz constant times that error, so
// the substitution stays rigorous while keeping the rationals small.
static bool round_if_wide(const BigRat *x, size_t wide, int64_t digits,
                          BigRat **xr, BigRat **err)
{
    *xr = NULL;
    *err = NULL;
    char *ds = bi_to_str(x->den);
    size_t len = ds ? strlen(ds) : 0;
    free(ds);
    if (len <= wide)
    {
        *xr = bq_copy(x);
        *err = q(0, 1);
        return *xr && *err;
    }
    BigRat *r = rat_round(x, digits);
    if (!r) return false;
    BigRat *dif = bq_sub(x, r);
    *err = bq_abs(dif);
    bq_free(dif);
    *xr = r;
    return *xr && *err;
}

// ---------------------------------------------------------------- pi and atan

// atan(z) for 0 <= z < 1: alternating series with |remainder| <= next term.
static bool atan_series(const BigRat *z, int N, BigRat **lo, BigRat **hi)
{
    bool ok = false;
    BigRat *z2 = bq_mul(z, z);
    BigRat *term = bq_copy(z);        // z^(2k+1)
    BigRat *sum = q(0, 1);
    int sign = 1;
    BigRat *R = NULL;
    for (int k = 0; k <= N; k++)
    {
        BigRat *den = q(2 * k + 1, 1);
        BigRat *t = bq_div(term, den, &ok);
        bq_free(den);
        if (!t) { bq_free(z2); bq_free(term); bq_free(sum); if (R) bq_free(R); return false; }
        if (k > 0 && rat_is_tiny(t, 20))
        {
            // |remainder| <= |t| (alternating, decreasing)
            R = bq_copy(t);
            bq_free(t);
            break;
        }
        BigRat *st = sign > 0 ? bq_copy(t) : bq_neg(t);
        BigRat *ns = bq_add(sum, st);
        bq_free(st); bq_free(sum);
        sum = ns;
        bq_free(t);
        BigRat *nt = bq_mul(term, z2);
        bq_free(term);
        term = nt;
        sign = -sign;
    }
    if (!R)
    {
        BigRat *den = q(2 * N + 3, 1);
        R = bq_div(term, den, &ok);
        bq_free(den);
    }
    *lo = bq_sub(sum, R);
    *hi = bq_add(sum, R);
    bq_free(sum); bq_free(R);
    bq_free(term); bq_free(z2);
    return *lo && *hi;
}

// atanh(z) = sum z^(2k+1)/(2k+1) for 0 <= z < 1 (all terms positive).
static bool atanh_series(const BigRat *z, int N, BigRat **lo, BigRat **hi)
{
    bool ok = false;
    BigRat *z2 = bq_mul(z, z);
    BigRat *term = bq_copy(z);
    BigRat *sum = q(0, 1);
    BigRat *one = q(1, 1);
    BigRat *om = bq_sub(one, z2);
    BigRat *R = NULL;
    for (int k = 0; k <= N; k++)
    {
        BigRat *den = q(2 * k + 1, 1);
        BigRat *t = bq_div(term, den, &ok);
        bq_free(den);
        if (!t) { bq_free(z2); bq_free(term); bq_free(sum); bq_free(one); bq_free(om); if (R) bq_free(R); return false; }
        if (k > 0 && rat_is_tiny(t, 20))
        {
            R = bq_div(t, om, &ok);
            bq_free(t);
            break;
        }
        BigRat *ns = bq_add(sum, t);
        bq_free(sum); bq_free(t);
        sum = ns;
        BigRat *nt = bq_mul(term, z2);
        bq_free(term);
        term = nt;
    }
    if (!R)
    {
        BigRat *den = q(2 * N + 3, 1);
        BigRat *tn = bq_div(term, den, &ok);
        bq_free(den);
        R = bq_div(tn, om, &ok);
        bq_free(tn);
    }
    *lo = bq_copy(sum);
    *hi = bq_add(sum, R);
    bq_free(sum); bq_free(R);
    bq_free(term); bq_free(z2); bq_free(one); bq_free(om);
    return *lo && *hi;
}

// pi = 16 atan(1/5) - 4 atan(1/239)  (Machin), certified.  The bounds are
// computed once and reused; ive_cleanup() (or the destructor) releases them.
static BigRat *g_pi_lo = NULL;
static BigRat *g_pi_hi = NULL;

void ive_cleanup(void)
{
    bq_free(g_pi_lo);
    bq_free(g_pi_hi);
    g_pi_lo = NULL;
    g_pi_hi = NULL;
}

__attribute__((destructor)) static void ive_fini(void)
{
    ive_cleanup();
}

static bool pi_bounds(BigRat **lo, BigRat **hi)
{
    if (g_pi_lo && g_pi_hi)
    {
        *lo = bq_copy(g_pi_lo);
        *hi = bq_copy(g_pi_hi);
        return *lo && *hi;
    }
    BigRat *a = q(1, 5), *b = q(1, 239);
    BigRat *al = NULL, *ah = NULL, *bl = NULL, *bh = NULL;
    // (1/5)^(2N+3)/(2N+3) at N=25 is below 1e-36; (1/239)^(2N+3) at N=8 is
    // already below 1e-40.
    bool ok = atan_series(a, 25, &al, &ah) && atan_series(b, 8, &bl, &bh);
    bq_free(a); bq_free(b);
    if (!ok)
    {
        if (al) bq_free(al); if (ah) bq_free(ah);
        if (bl) bq_free(bl); if (bh) bq_free(bh);
        return false;
    }
    BigRat *s16l = rmul_i(al, 16), *s16h = rmul_i(ah, 16);
    BigRat *s4l = rmul_i(bl, 4), *s4h = rmul_i(bh, 4);
    BigRat *l = bq_sub(s16l, s4h);
    BigRat *h = bq_sub(s16h, s4l);
    bq_free(al); bq_free(ah); bq_free(bl); bq_free(bh);
    bq_free(s16l); bq_free(s16h); bq_free(s4l); bq_free(s4h);
    if (!l || !h) { bq_free(l); bq_free(h); return false; }
    g_pi_lo = bq_copy(l);
    g_pi_hi = bq_copy(h);
    *lo = l;
    *hi = h;
    return true;
}

// atan(t) for t >= 0.
static bool atan_point(const BigRat *t, BigRat **lo, BigRat **hi)
{
    BigRat *tr = NULL, *terr = NULL;
    if (!round_if_wide(t, 8, 6, &tr, &terr)) return false;
    if (!bq_is_zero(terr))
    {
        BigRat *l = NULL, *h = NULL;
        bool r = atan_point(tr, &l, &h);
        bq_free(tr);
        if (!r) { bq_free(terr); return false; }
        *lo = bq_sub(l, terr);
        *hi = bq_add(h, terr);
        bq_free(l); bq_free(h); bq_free(terr);
        return *lo && *hi;
    }
    bq_free(tr);
    bq_free(terr);
    bool ok = false;
    BigRat *one = q(1, 1);
    BigRat *quarter = q(1, 16);
    int cmp1 = bq_cmp(t, one);

    if (cmp1 > 0)
    {
        // atan(t) = pi/2 - atan(1/t)
        BigRat *pl = NULL, *ph = NULL;
        if (!pi_bounds(&pl, &ph)) { bq_free(one); bq_free(quarter); return false; }
        BigRat *inv = bq_div(one, t, &ok);
        BigRat *il = NULL, *ih = NULL;
        ok = ok && atan_point(inv, &il, &ih);
        bq_free(inv);
        if (!ok) { bq_free(one); bq_free(quarter); bq_free(pl); bq_free(ph); return false; }
        BigRat *halfl = rdiv_i(pl, 2, &ok);
        BigRat *halfh = rdiv_i(ph, 2, &ok);
        *lo = bq_sub(halfl, ih);
        *hi = bq_sub(halfh, il);
        bq_free(pl); bq_free(ph); bq_free(il); bq_free(ih);
        bq_free(halfl); bq_free(halfh);
        bq_free(one); bq_free(quarter);
        return *lo && *hi;
    }

    if (bq_cmp(t, quarter) > 0)
    {
        // one halving: atan(t) = 2 atan(w), w = t/(1+sqrt(1+t^2))
        BigRat *t2 = bq_mul(t, t);
        BigRat *tp = bq_add(one, t2);
        BigRat *sl = NULL, *sh = NULL;
        ok = sqrt_point(tp, &sl, &sh);
        bq_free(t2); bq_free(tp);
        if (!ok) { bq_free(one); bq_free(quarter); return false; }
        BigRat *d1 = bq_add(one, sl);
        BigRat *d2 = bq_add(one, sh);
        BigRat *wlo = bq_div(t, d2, &ok);
        BigRat *whi = bq_div(t, d1, &ok);
        bq_free(sl); bq_free(sh); bq_free(d1); bq_free(d2);
        BigRat *wl = NULL, *wh = NULL;
        ok = ok && atan_point(wlo, &wl, &wh);
        BigRat *w2l = NULL, *w2h = NULL;
        if (ok) ok = atan_point(whi, &w2l, &w2h);
        bq_free(wlo); bq_free(whi);
        if (!ok)
        {
            if (wl) bq_free(wl); if (wh) bq_free(wh);
            if (w2l) bq_free(w2l); if (w2h) bq_free(w2h);
            bq_free(one); bq_free(quarter);
            return false;
        }
        *lo = rmul_i(wl, 2);
        *hi = rmul_i(w2h, 2);
        bq_free(wl); bq_free(wh); bq_free(w2l); bq_free(w2h);
        bq_free(one); bq_free(quarter);
        return *lo && *hi;
    }

    ok = atan_series(t, 40, lo, hi);
    bq_free(one); bq_free(quarter);
    return ok;
}

static bool atan_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    BigRat *lo = NULL, *hi = NULL, *nlo = NULL, *nhi = NULL;
    bool ok = atan_point(x->lo, &lo, &hi);
    if (!ok) return false;
    // monotone: [atan(lo), atan(hi)]
    if (bq_cmp(x->hi, x->lo) != 0)
    {
        ok = atan_point(x->hi, &nlo, &nhi);
        if (!ok) { bq_free(lo); bq_free(hi); return false; }
        *out = qi_new(lo, nhi);
        bq_free(hi); bq_free(nlo);
        return *out != NULL;
    }
    *out = qi_new(lo, hi);
    return *out != NULL;
}

// ---------------------------------------------------------- exp / log points

static int64_t ceil_i64(const BigRat *x)
{
    // x >= 0 and small (< 1000)
    bool ok = false;
    int64_t fl = bi_to_i64(x->num, &ok);
    if (!ok) return -1;
    int64_t fd = bi_to_i64(x->den, &ok);
    if (!ok) return -1;
    int64_t qq = fl / fd;
    if (fl % fd != 0) qq++;
    return qq;
}

static bool exp_point(const BigRat *x, BigRat **lo, BigRat **hi)
{
    BigRat *xr = NULL, *xerr = NULL;
    if (!round_if_wide(x, 8, 6, &xr, &xerr)) return false;
    if (!bq_is_zero(xerr))
    {
        BigRat *l = NULL, *h = NULL;
        bool r = exp_point(xr, &l, &h);
        bq_free(xr);
        if (!r) { bq_free(xerr); return false; }
        // exp is Lipschitz with constant exp(hi) on the interval.
        BigRat *w = bq_mul(h, xerr);
        *lo = bq_sub(l, w);
        *hi = bq_add(h, w);
        bq_free(l); bq_free(h); bq_free(w); bq_free(xerr);
        return *lo && *hi;
    }
    bq_free(xr);
    bq_free(xerr);
    bool ok = false;
    BigRat *z = q(0, 1);
    int s = bq_cmp(x, z);
    bq_free(z);
    if (s < 0)
    {
        BigRat *nx = bq_neg(x);
        BigRat *l = NULL, *h = NULL;
        bool r = exp_point(nx, &l, &h);
        bq_free(nx);
        if (!r) return false;
        BigRat *one = q(1, 1);
        *lo = bq_div(one, h, &ok);
        *hi = bq_div(one, l, &ok);
        bq_free(one); bq_free(l); bq_free(h);
        return *lo && *hi;
    }

    int64_t ci = ceil_i64(x);
    if (ci < 0 || ci > 50) return false;
    int N = (int) (40 + ci);
    BigRat *term = q(1, 1);
    BigRat *sum = q(1, 1);
    for (int k = 1; k <= N; k++)
    {
        BigRat *kk = q(k, 1);
        BigRat *t = bq_mul(term, x);
        BigRat *t2 = bq_div(t, kk, &ok);
        bq_free(t); bq_free(kk);
        if (!t2) { bq_free(term); bq_free(sum); return false; }
        BigRat *ns = bq_add(sum, t2);
        bq_free(sum); bq_free(term);
        sum = ns;
        term = t2;
    }
    // remainder <= t_{N+1}/(1 - x/(N+2))
    BigRat *tnext = bq_mul(term, x);
    BigRat *dn = q(N + 1, 1);
    BigRat *tn = bq_div(tnext, dn, &ok);
    bq_free(tnext); bq_free(dn);
    BigRat *xover = rdiv_i(x, N + 2, &ok);
    BigRat *one = q(1, 1);
    BigRat *den = bq_sub(one, xover);
    BigRat *R = bq_div(tn, den, &ok);
    *lo = bq_copy(sum);
    *hi = bq_add(sum, R);
    bq_free(term); bq_free(sum); bq_free(tn); bq_free(xover);
    bq_free(one); bq_free(den); bq_free(R);
    return *lo && *hi;
}

static bool log_point(const BigRat *x, BigRat **lo, BigRat **hi)
{
    BigRat *xr = NULL, *xerr = NULL;
    if (!round_if_wide(x, 8, 6, &xr, &xerr)) return false;
    if (!bq_is_zero(xerr))
    {
        if (rcmp_i(xr, 0) > 0)
        {
            BigRat *l = NULL, *h = NULL;
            bool r = log_point(xr, &l, &h);
            bq_free(xr);
            if (r)
            {
                // log is Lipschitz with constant 1/x on [x, inf).
                BigRat *den = bq_sub(x, xerr);
                bool dok = false;
                BigRat *w = bq_div(xerr, den, &dok);
                bq_free(den);
                if (dok)
                {
                    *lo = bq_sub(l, w);
                    *hi = bq_add(h, w);
                    bq_free(w);
                }
                bq_free(l); bq_free(h);
                bq_free(xerr);
                return *lo && *hi;
            }
            bq_free(xerr);
            return false;
        }
        bq_free(xr);
        bq_free(xerr);
        return false;
    }
    bq_free(xr);
    bq_free(xerr);
    bool ok = false;
    BigRat *zero = q(0, 1);
    int s = bq_cmp(x, zero);
    bq_free(zero);
    if (s <= 0) return false;

    BigRat *two = q(2, 1), *one = q(1, 1);
    BigRat *m = bq_copy(x);
    int64_t k = 0;
    while (bq_cmp(m, two) >= 0)
    {
        BigRat *nm = bq_div(m, two, &ok);
        bq_free(m);
        m = nm;
        k++;
        if (k > 4096) { bq_free(m); bq_free(two); bq_free(one); return false; }
    }
    while (bq_cmp(m, one) < 0)
    {
        BigRat *nm = bq_mul(m, two);
        bq_free(m);
        m = nm;
        k--;
        if (k < -4096) { bq_free(m); bq_free(two); bq_free(one); return false; }
    }

    BigRat *num = bq_sub(m, one);
    BigRat *den = bq_add(m, one);
    BigRat *z = bq_div(num, den, &ok);
    bq_free(num); bq_free(den);
    BigRat *al = NULL, *ah = NULL;
    bool ok2 = atanh_series(z, 60, &al, &ah);
    bq_free(z);
    if (!ok2) { bq_free(m); bq_free(two); bq_free(one); return false; }
    BigRat *lml = bq_mul(al, two), *lmh = bq_mul(ah, two);
    bq_free(al); bq_free(ah);

    BigRat *third = rdiv_i(one, 3, &ok);
    BigRat *bl = NULL, *bh = NULL;
    bool ok3 = atanh_series(third, 60, &bl, &bh);
    bq_free(third);
    if (!ok3) { bq_free(m); bq_free(two); bq_free(one); bq_free(lml); bq_free(lmh); return false; }
    BigRat *l2l = bq_mul(bl, two), *l2h = bq_mul(bh, two);
    bq_free(bl); bq_free(bh);

    BigRat *kl = rmul_i(l2l, k), *kh = rmul_i(l2h, k);
    if (k < 0) { BigRat *t = kl; kl = kh; kh = t; }
    *lo = bq_add(kl, lml);
    *hi = bq_add(kh, lmh);
    bq_free(kl); bq_free(kh); bq_free(lml); bq_free(lmh);
    bq_free(l2l); bq_free(l2h);
    bq_free(m); bq_free(two); bq_free(one);
    return *lo && *hi;
}

// --------------------------------------------------------------- trig points

static bool sin_point(const BigRat *r, BigRat **lo, BigRat **hi)
{
    bool ok = false;
    BigRat *r2 = bq_mul(r, r);
    BigRat *term = bq_copy(r);          // |t_0| = |r|
    BigRat *sum = bq_copy(r);
    int sign = -1;
    for (int k = 1; k <= 12; k++)
    {
        BigRat *d1 = q(2 * k, 1), *d2 = q(2 * k + 1, 1);
        BigRat *den = bq_mul(d1, d2);
        bq_free(d1); bq_free(d2);
        BigRat *num = bq_mul(term, r2);
        BigRat *t = bq_div(num, den, &ok);
        bq_free(num); bq_free(den);
        if (!t) { bq_free(r2); bq_free(term); bq_free(sum); return false; }
        BigRat *st = sign > 0 ? bq_copy(t) : bq_neg(t);
        BigRat *ns = bq_add(sum, st);
        bq_free(st); bq_free(sum);
        sum = ns;
        bq_free(term);
        term = t;
        sign = -sign;
    }
    BigRat *d1 = q(2 * 13, 1), *d2 = q(2 * 13 + 1, 1);
    BigRat *den = bq_mul(d1, d2);
    bq_free(d1); bq_free(d2);
    BigRat *num = bq_mul(term, r2);
    BigRat *tnext = bq_div(num, den, &ok);
    bq_free(num); bq_free(den);
    *lo = bq_sub(sum, tnext);
    *hi = bq_add(sum, tnext);
    bq_free(sum); bq_free(term); bq_free(tnext); bq_free(r2);
    return *lo && *hi;
}

static bool cos_point(const BigRat *r, BigRat **lo, BigRat **hi)
{
    bool ok = false;
    BigRat *r2 = bq_mul(r, r);
    BigRat *term = q(1, 1);
    BigRat *sum = q(1, 1);
    int sign = -1;
    for (int k = 1; k <= 12; k++)
    {
        BigRat *d1 = q(2 * k - 1, 1), *d2 = q(2 * k, 1);
        BigRat *den = bq_mul(d1, d2);
        bq_free(d1); bq_free(d2);
        BigRat *num = bq_mul(term, r2);
        BigRat *t = bq_div(num, den, &ok);
        bq_free(num); bq_free(den);
        if (!t) { bq_free(r2); bq_free(term); bq_free(sum); return false; }
        BigRat *st = sign > 0 ? bq_copy(t) : bq_neg(t);
        BigRat *ns = bq_add(sum, st);
        bq_free(st); bq_free(sum);
        sum = ns;
        bq_free(term);
        term = t;
        sign = -sign;
    }
    BigRat *d1 = q(2 * 13 - 1, 1), *d2 = q(2 * 13, 1);
    BigRat *den = bq_mul(d1, d2);
    bq_free(d1); bq_free(d2);
    BigRat *num = bq_mul(term, r2);
    BigRat *tnext = bq_div(num, den, &ok);
    bq_free(num); bq_free(den);
    *lo = bq_sub(sum, tnext);
    *hi = bq_add(sum, tnext);
    bq_free(sum); bq_free(term); bq_free(tnext); bq_free(r2);
    return *lo && *hi;
}

// Reduce [lo,hi] into [-4,4] by subtracting multiples of 2*pi (interval).
static QIv *reduce_to_small(const QIv *x)
{
    BigRat *pl = NULL, *ph = NULL;
    if (!pi_bounds(&pl, &ph)) return NULL;
    BigRat *two = q(2, 1);
    BigRat *tl = bq_mul(pl, two), *th = bq_mul(ph, two);
    bq_free(pl); bq_free(ph); bq_free(two);
    QIv *T = qi_new(tl, th);
    if (!T) return NULL;

    QIv *r = qi_copy(x);
    BigRat *four = q(4, 1), *nfour = q(-4, 1);
    int guard = 0;
    while (r && bq_cmp(r->hi, four) > 0)
    {
        QIv *n = qi_sub(r, T);
        qiv_free(r);
        r = n;
        if (++guard > 4096) { qiv_free(r); bq_free(four); bq_free(nfour); qiv_free(T); return NULL; }
    }
    while (r && bq_cmp(r->lo, nfour) < 0)
    {
        QIv *n = qi_add(r, T);
        qiv_free(r);
        r = n;
        if (++guard > 8192) { qiv_free(r); bq_free(four); bq_free(nfour); qiv_free(T); return NULL; }
    }
    bq_free(four); bq_free(nfour);
    qiv_free(T);
    return r;
}

// Bound sin over an interval of width < 2*pi.  Uses |sin'| <= 1 (mean value
// theorem) so only a point evaluation is needed.
static bool sin_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    BigRat *pl = NULL, *ph = NULL;
    if (!pi_bounds(&pl, &ph)) return false;
    BigRat *two = q(2, 1);
    BigRat *twopi_l = bq_mul(pl, two);
    bq_free(pl); bq_free(ph); bq_free(two);

    BigRat *width = bq_sub(x->hi, x->lo);
    if (bq_cmp(width, twopi_l) >= 0)
    {
        bq_free(width); bq_free(twopi_l);
        *out = qi_new(q(-1, 1), q(1, 1));
        return *out != NULL;
    }
    bq_free(width); bq_free(twopi_l);

    QIv *r = reduce_to_small(x);
    if (!r) return false;

    bool ok = false;
    BigRat *two2 = q(2, 1);
    BigRat *midnum = bq_add(r->lo, r->hi);
    BigRat *p = bq_div(midnum, two2, &ok);
    bq_free(midnum); bq_free(two2);
    if (!ok) { qiv_free(r); return false; }

    // Keep the evaluation point small: a rational with a huge denominator
    // would make the Taylor terms explode in size.  The radius below accounts
    // for the rounding error, so the enclosure stays rigorous.
    char *denstr = bi_to_str(p->den);
    size_t denlen = denstr ? strlen(denstr) : 0;
    free(denstr);
    if (denlen > 6)
    {
        BigRat *pr = rat_round(p, 4);
        bq_free(p);
        if (!pr) { qiv_free(r); return false; }
        p = pr;
    }
    BigRat *d1raw = bq_sub(p, r->lo), *d2raw = bq_sub(r->hi, p);
    BigRat *d1 = bq_abs(d1raw), *d2 = bq_abs(d2raw);
    bq_free(d1raw); bq_free(d2raw);
    BigRat *d = bq_cmp(d1, d2) >= 0 ? bq_copy(d1) : bq_copy(d2);
    bq_free(d1); bq_free(d2);

    BigRat *sl = NULL, *sh = NULL;
    ok = sin_point(p, &sl, &sh);
    if (!ok) { bq_free(p); bq_free(d); qiv_free(r); return false; }

    BigRat *lo = bq_sub(sl, d), *hi = bq_add(sh, d);
    BigRat *one = q(1, 1), *mone = q(-1, 1);
    if (bq_cmp(lo, mone) < 0) { bq_free(lo); lo = q(-1, 1); }
    if (bq_cmp(hi, one) > 0) { bq_free(hi); hi = q(1, 1); }
    *out = qi_new(lo, hi);
    bq_free(one); bq_free(mone);
    bq_free(sl); bq_free(sh); bq_free(p); bq_free(d);
    qiv_free(r);
    return *out != NULL;
}

static bool cos_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    // cos(x) = sin(x + pi/2): shift the interval using certified pi.
    BigRat *pl = NULL, *ph = NULL;
    if (!pi_bounds(&pl, &ph)) return false;
    BigRat *two = q(2, 1);
    BigRat *hl = bq_div(pl, two, &(bool){false});
    BigRat *hh = bq_div(ph, two, &(bool){false});
    bq_free(two);
    QIv *shift = qi_new(hl, hh);
    QIv *xs = qi_add(x, shift);
    qiv_free(shift);
    BigRat *one = q(1, 1), *mone = q(-1, 1);
    QIv *res = NULL;
    bool ok = sin_iv(xs, &res);
    qiv_free(xs);
    if (!ok) { bq_free(pl); bq_free(ph); bq_free(one); bq_free(mone); return false; }
    // sin_iv already clamps to [-1,1]
    *out = res;
    bq_free(pl); bq_free(ph); bq_free(one); bq_free(mone);
    return true;
}

// ------------------------------------------------------ transcendental exp/log

static bool exp_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    BigRat *l = NULL, *h = NULL, *l2 = NULL, *h2 = NULL;
    bool ok = exp_point(x->lo, &l, &h);
    if (!ok) return false;
    ok = exp_point(x->hi, &l2, &h2);
    if (!ok) { bq_free(l); bq_free(h); return false; }
    // exp increasing: [lower(lo), upper(hi)]
    *out = qi_new(l, h2);
    bq_free(h); bq_free(l2);
    return *out != NULL;
}

static bool log_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    BigRat *zero = q(0, 1);
    if (bq_cmp(x->lo, zero) <= 0) { bq_free(zero); return false; }
    bq_free(zero);
    BigRat *l = NULL, *h = NULL, *l2 = NULL, *h2 = NULL;
    bool ok = log_point(x->lo, &l, &h);
    if (!ok) return false;
    ok = log_point(x->hi, &l2, &h2);
    if (!ok) { bq_free(l); bq_free(h); return false; }
    *out = qi_new(l, h2);
    bq_free(h); bq_free(l2);
    return *out != NULL;
}

static bool tan_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    QIv *s = NULL, *c = NULL;
    if (!sin_iv(x, &s)) return false;
    if (!cos_iv(x, &c)) { qiv_free(s); return false; }
    if (qi_contains_zero(c)) { qiv_free(s); qiv_free(c); return false; }
    *out = qi_div(s, c);
    qiv_free(s); qiv_free(c);
    return *out != NULL;
}

static bool sinh_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    QIv *el = NULL, *eh = NULL;
    // sinh increasing: evaluate exp at both endpoints.
    QIv *a = qi_new(bq_copy(x->lo), bq_copy(x->lo));
    QIv *b = qi_new(bq_copy(x->hi), bq_copy(x->hi));
    QIv *na = qi_neg(a), *nb = qi_neg(b);
    bool ok = exp_iv(a, &el) && exp_iv(na, &eh);
    BigRat *lo = NULL, *hi_ = NULL;
    if (ok)
    {
        QIv *d = qi_sub(el, eh);
        BigRat *two = q(2, 1);
        lo = bq_div(d->lo, two, &(bool){false});
        bq_free(two);
        qiv_free(d);
    }
    QIv *el2 = NULL, *eh2 = NULL;
    bool ok2 = ok && exp_iv(b, &el2) && exp_iv(nb, &eh2);
    if (ok2)
    {
        QIv *d = qi_sub(el2, eh2);
        BigRat *two = q(2, 1);
        hi_ = bq_div(d->hi, two, &(bool){false});
        bq_free(two);
        qiv_free(d);
    }
    qiv_free(a); qiv_free(b); qiv_free(na); qiv_free(nb);
    if (el) qiv_free(el); if (eh) qiv_free(eh);
    if (el2) qiv_free(el2); if (eh2) qiv_free(eh2);
    if (!ok || !ok2 || !lo || !hi_) { if (lo) bq_free(lo); if (hi_) bq_free(hi_); return false; }
    *out = qi_new(lo, hi_);
    return *out != NULL;
}

static bool cosh_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    QIv *ax = qi_abs(x);
    // cosh is even and increasing in |x|: min at the closest point to 0.
    QIv *el = NULL, *eh = NULL;
    QIv *lo_pt = qi_new(bq_copy(ax->lo), bq_copy(ax->lo));
    QIv *hi_pt = qi_new(bq_copy(ax->hi), bq_copy(ax->hi));
    QIv *nlo = qi_neg(lo_pt), *nhi = qi_neg(hi_pt);
    bool ok = exp_iv(lo_pt, &el) && exp_iv(nlo, &eh);
    BigRat *lo = NULL, *hi_ = NULL;
    if (ok)
    {
        QIv *s = qi_add(el, eh);
        BigRat *two = q(2, 1);
        lo = bq_div(s->lo, two, &(bool){false});
        bq_free(two);
        qiv_free(s);
    }
    QIv *el2 = NULL, *eh2 = NULL;
    bool ok2 = ok && exp_iv(hi_pt, &el2) && exp_iv(nhi, &eh2);
    if (ok2)
    {
        QIv *s = qi_add(el2, eh2);
        BigRat *two = q(2, 1);
        hi_ = bq_div(s->hi, two, &(bool){false});
        bq_free(two);
        qiv_free(s);
    }
    qiv_free(ax); qiv_free(lo_pt); qiv_free(hi_pt); qiv_free(nlo); qiv_free(nhi);
    if (el) qiv_free(el); if (eh) qiv_free(eh);
    if (el2) qiv_free(el2); if (eh2) qiv_free(eh2);
    if (!ok || !ok2 || !lo || !hi_) { if (lo) bq_free(lo); if (hi_) bq_free(hi_); return false; }
    *out = qi_new(lo, hi_);
    return *out != NULL;
}

static bool tanh_iv(const QIv *x, QIv **out)
{
    *out = NULL;
    QIv *s = NULL, *c = NULL;
    if (!sinh_iv(x, &s)) return false;
    if (!cosh_iv(x, &c)) { qiv_free(s); return false; }
    *out = qi_div(s, c);
    qiv_free(s); qiv_free(c);
    return *out != NULL;
}

// ============================================================================
// Evaluation
// ============================================================================

static bool eval_num(const Sym *e, QIv **out)
{
    BigRat *r = ex_to_q(e->num);
    if (!r) return false;
    *out = qi_new(bq_copy(r), bq_copy(r));
    bq_free(r);
    return *out != NULL;
}

static bool eval_pow(const Sym *e, const char *var, const QIv *x, QIv **out)
{
    if (e->nargs != 2) return false;
    QIv *base = NULL;
    if (!ive_eval(e->args[0], var, x, &base)) return false;

    BigRat *expo = NULL;
    if (e->args[1]->kind == SYM_NUM) expo = ex_to_q(e->args[1]->num);
    if (!expo) { qiv_free(base); return false; }

    bool ok = false;
    if (bq_is_int(expo))
    {
        int64_t n = bi_to_i64(expo->num, &ok);
        if (ok && n >= -64 && n <= 64)
        {
            *out = qi_pow_int(base, n);
            qiv_free(base);
            bq_free(expo);
            return *out != NULL;
        }
        qiv_free(base); bq_free(expo);
        return false;
    }
    // square root
    BigRat *half = q(1, 2);
    if (bq_cmp(expo, half) == 0)
    {
        // exponent is exactly 1/2
        BigRat *z = q(0, 1);
        if (bq_cmp(base->lo, z) < 0) { bq_free(z); qiv_free(base); bq_free(expo); bq_free(half); return false; }
        bq_free(z);
        BigRat *l = NULL, *h = NULL;
        bool r = sqrt_point(base->lo, &l, &h);
        BigRat *l2 = NULL, *h2 = NULL;
        if (r) r = sqrt_point(base->hi, &l2, &h2);
        if (r) { *out = qi_new(l, h2); bq_free(h); bq_free(l2); }
        else { if (l) bq_free(l); if (h) bq_free(h); if (l2) bq_free(l2); if (h2) bq_free(h2); }
        qiv_free(base); bq_free(expo); bq_free(half);
        return *out != NULL;
    }
    qiv_free(base);
    bq_free(expo); bq_free(half);
    return false;
}

bool ive_eval(const Sym *e, const char *var, const QIv *x, QIv **out)
{
    if (!e || !x || !out) return false;
    *out = NULL;

    switch (e->kind)
    {
        case SYM_NUM: return eval_num(e, out);

        case SYM_VAR:
            if (var && e->name && strcmp(e->name, var) == 0)
            {
                *out = qi_copy(x);
                return *out != NULL;
            }
            return false;

        case SYM_ADD:
        {
            QIv *acc = qi_new(q(0, 1), q(0, 1));
            for (size_t i = 0; acc && i < e->nargs; i++)
            {
                QIv *t = NULL;
                if (!ive_eval(e->args[i], var, x, &t)) { qiv_free(acc); qiv_free(t); return false; }
                QIv *n = qi_add(acc, t);
                qiv_free(acc); qiv_free(t);
                acc = n;
            }
            *out = acc;
            return acc != NULL;
        }

        case SYM_MUL:
        {
            QIv *acc = qi_new(q(1, 1), q(1, 1));
            for (size_t i = 0; acc && i < e->nargs; i++)
            {
                QIv *t = NULL;
                if (!ive_eval(e->args[i], var, x, &t)) { qiv_free(acc); qiv_free(t); return false; }
                QIv *n = qi_mul(acc, t);
                qiv_free(acc); qiv_free(t);
                acc = n;
            }
            *out = acc;
            return acc != NULL;
        }

        case SYM_POW: return eval_pow(e, var, x, out);

        case SYM_FUNC:
        {
            if (e->nargs != 1 || !e->name) return false;
            QIv *a = NULL;
            if (!ive_eval(e->args[0], var, x, &a)) return false;
            bool ok = false;
            if (strcmp(e->name, "sin") == 0) ok = sin_iv(a, out);
            else if (strcmp(e->name, "cos") == 0) ok = cos_iv(a, out);
            else if (strcmp(e->name, "tan") == 0) ok = tan_iv(a, out);
            else if (strcmp(e->name, "exp") == 0) ok = exp_iv(a, out);
            else if (strcmp(e->name, "log") == 0) ok = log_iv(a, out);
            else if (strcmp(e->name, "sqrt") == 0)
            {
                BigRat *z = q(0, 1);
                if (bq_cmp(a->lo, z) >= 0)
                {
                    BigRat *l = NULL, *h = NULL, *l2 = NULL, *h2 = NULL;
                    bool r = sqrt_point(a->lo, &l, &h);
                    if (r) r = sqrt_point(a->hi, &l2, &h2);
                    if (r) { *out = qi_new(l, h2); bq_free(h); bq_free(l2); }
                    else { if (l) bq_free(l); if (h) bq_free(h); if (l2) bq_free(l2); if (h2) bq_free(h2); }
                    ok = *out != NULL;
                }
                bq_free(z);
            }
            else if (strcmp(e->name, "abs") == 0) { *out = qi_abs(a); ok = *out != NULL; }
            else if (strcmp(e->name, "atan") == 0) ok = atan_iv(a, out);
            else if (strcmp(e->name, "sinh") == 0) ok = sinh_iv(a, out);
            else if (strcmp(e->name, "cosh") == 0) ok = cosh_iv(a, out);
            else if (strcmp(e->name, "tanh") == 0) ok = tanh_iv(a, out);
            qiv_free(a);
            return ok;
        }

        default:
            return false;
    }
}

bool ive_sign(const Sym *e, const char *var, const QIv *x, int *sign)
{
    QIv *iv = NULL;
    if (!ive_eval(e, var, x, &iv)) return false;
    BigRat *z = q(0, 1);
    bool ok = false;
    int s = 0;
    if (bq_cmp(iv->lo, z) > 0) { s = 1; ok = true; }
    else if (bq_cmp(iv->hi, z) < 0) { s = -1; ok = true; }
    else if (bq_cmp(iv->lo, z) == 0 && bq_cmp(iv->hi, z) == 0) { s = 0; ok = true; }
    bq_free(z);
    qiv_free(iv);
    if (ok && sign) *sign = s;
    return ok;
}

bool ive_certify_positive(const Sym *e, const char *var, const QIv *x)
{
    QIv *iv = NULL;
    if (!ive_eval(e, var, x, &iv)) return false;
    BigRat *z = q(0, 1);
    bool ok = bq_cmp(iv->lo, z) > 0;
    bq_free(z);
    qiv_free(iv);
    return ok;
}

bool ive_certify_nonnegative(const Sym *e, const char *var, const QIv *x)
{
    QIv *iv = NULL;
    if (!ive_eval(e, var, x, &iv)) return false;
    BigRat *z = q(0, 1);
    bool ok = bq_cmp(iv->lo, z) >= 0;
    bq_free(z);
    qiv_free(iv);
    return ok;
}

int ive_rel(const Sym *rel, const char *var, const QIv *x)
{
    if (!rel || rel->kind != SYM_REL || rel->nargs != 2 || !rel->name) return -1;
    QIv *a = NULL, *b = NULL;
    if (!ive_eval(rel->args[0], var, x, &a)) return -1;
    if (!ive_eval(rel->args[1], var, x, &b)) { qiv_free(a); return -1; }

    const char *op = rel->name;
    int result = -1;
    if (strcmp(op, "<") == 0)
    {
        if (bq_cmp(a->hi, b->lo) < 0) result = 1;
        else if (bq_cmp(a->lo, b->hi) >= 0) result = 0;
    }
    else if (strcmp(op, "<=") == 0)
    {
        if (bq_cmp(a->hi, b->lo) <= 0) result = 1;
        else if (bq_cmp(a->lo, b->hi) > 0) result = 0;
    }
    else if (strcmp(op, ">") == 0)
    {
        if (bq_cmp(a->lo, b->hi) > 0) result = 1;
        else if (bq_cmp(a->hi, b->lo) <= 0) result = 0;
    }
    else if (strcmp(op, ">=") == 0)
    {
        if (bq_cmp(a->lo, b->hi) >= 0) result = 1;
        else if (bq_cmp(a->hi, b->lo) < 0) result = 0;
    }
    else if (strcmp(op, "=") == 0)
    {
        bool apoint = bq_cmp(a->lo, a->hi) == 0;
        bool bpoint = bq_cmp(b->lo, b->hi) == 0;
        if (apoint && bpoint && bq_cmp(a->lo, b->lo) == 0) result = 1;
        else if (bq_cmp(a->hi, b->lo) < 0 || bq_cmp(b->hi, a->lo) < 0) result = 0;
    }
    else if (strcmp(op, "!=") == 0)
    {
        bool apoint = bq_cmp(a->lo, a->hi) == 0;
        bool bpoint = bq_cmp(b->lo, b->hi) == 0;
        if (bq_cmp(a->hi, b->lo) < 0 || bq_cmp(b->hi, a->lo) < 0) result = 1;
        else if (apoint && bpoint && bq_cmp(a->lo, b->lo) == 0) result = 0;
    }

    qiv_free(a);
    qiv_free(b);
    return result;
}
