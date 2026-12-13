#define _GNU_SOURCE
#include <exact/exact.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

const char *ex_kind_name(ExactKind kind)
{
    switch (kind)
    {
        case EXACT_Q: return "Q";
        case EXACT_ALG: return "Qbar";
        case EXACT_CX: return "C";
        case EXACT_QUAT: return "H";
        case EXACT_FP: return "Fp";
        case EXACT_DOUBLE: return "R(approx)";
        default: return "?";
    }
}

// ---------------------------------------------------------------------------
// Constructors
// ---------------------------------------------------------------------------

static Exact *ex_new(ExactKind kind)
{
    Exact *e = (Exact *) calloc(1, sizeof(Exact));
    e->kind = kind;
    return e;
}

Exact *ex_zero(void) { return ex_from_i64(0); }
Exact *ex_one(void) { return ex_from_i64(1); }

Exact *ex_from_i64(int64_t n)
{
    Exact *e = ex_new(EXACT_Q);
    e->u.q = bq_from_i64(n, 1);
    return e;
}

Exact *ex_from_q(const BigRat *q)
{
    Exact *e = ex_new(EXACT_Q);
    e->u.q = bq_copy(q);
    return e;
}

Exact *ex_from_q_nd(int64_t n, int64_t d)
{
    Exact *e = ex_new(EXACT_Q);
    e->u.q = bq_from_i64(n, d);
    return e;
}

Exact *ex_from_alg(const AlgNum *a)
{
    Exact *e = ex_new(EXACT_ALG);
    e->u.alg = a ? alg_copy(a) : alg_from_rat(bq_from_i64(0, 1));
    return e;
}

Exact *ex_from_cx(const ExactComplex *c)
{
    Exact *e = ex_new(EXACT_CX);
    e->u.cx = c ? cx_copy(c) : cx_new(NULL, NULL);
    return e;
}

Exact *ex_from_quat(const ExactQuaternion *h)
{
    Exact *e = ex_new(EXACT_QUAT);
    e->u.quat = h ? qt_copy(h) : qt_new(NULL, NULL, NULL, NULL);
    return e;
}

Exact *ex_from_double(double d)
{
    Exact *e = ex_new(EXACT_DOUBLE);
    e->u.dbl = d;
    return e;
}

Exact *ex_from_fp(const FpElem *f)
{
    Exact *e = ex_new(EXACT_FP);
    e->u.fp = fp_copy(f);
    return e;
}

// Wrap a freshly computed BigRat, releasing the temporary.
static Exact *ex_from_q_take(BigRat *t)
{
    if (!t) return ex_zero();
    Exact *e = ex_from_q(t);
    bq_free(t);
    return e;
}

Exact *ex_copy(const Exact *a)
{
    if (!a) return ex_zero();
    switch (a->kind)
    {
        case EXACT_Q: return ex_from_q(a->u.q);
        case EXACT_ALG: return ex_from_alg(a->u.alg);
        case EXACT_CX: return ex_from_cx(a->u.cx);
        case EXACT_QUAT: return ex_from_quat(a->u.quat);
        case EXACT_FP: return ex_from_fp(a->u.fp);
        case EXACT_DOUBLE: return ex_from_double(a->u.dbl);
    }
    return ex_zero();
}

void ex_free(Exact *a)
{
    if (!a) return;
    switch (a->kind)
    {
        case EXACT_Q: bq_free(a->u.q); break;
        case EXACT_ALG: alg_free(a->u.alg); break;
        case EXACT_CX: cx_free(a->u.cx); break;
        case EXACT_QUAT: qt_free(a->u.quat); break;
        case EXACT_FP: fp_free(a->u.fp); break;
        case EXACT_DOUBLE: break;
    }
    free(a);
}

// ---------------------------------------------------------------------------
// Parsing
// ---------------------------------------------------------------------------

Exact *ex_from_str(const char *s)
{
    if (!s) return ex_zero();
    while (*s == ' ' || *s == '\t') s++;
    if (!*s) return ex_zero();

    // scientific notation / decimal: route through the rational parser, which
    // understands '.' exactly, then apply the exponent as a power of ten.
    const char *ep = strchr(s, 'e');
    if (!ep) ep = strchr(s, 'E');
    if (ep)
    {
        size_t n = (size_t)(ep - s);
        char *mant = (char *) malloc(n + 1);
        memcpy(mant, s, n);
        mant[n] = '\0';
        long exp = strtol(ep + 1, NULL, 10);
        BigRat *m = bq_from_str(mant);
        free(mant);
        Exact *base = ex_from_q(m);
        bq_free(m);
        Exact *e = ex_from_i64(exp);
        Exact *ten = ex_from_i64(10);
        Exact *p10 = ex_pow(ten, e, NULL);
        Exact *res = ex_mul(base, p10);
        ex_free(base); ex_free(e); ex_free(ten); ex_free(p10);
        return res;
    }

    Exact *e = ex_new(EXACT_Q);
    e->u.q = bq_from_str(s);
    return e;
}

Exact *ex_from_literal(const char *text)
{
    return ex_from_str(text);
}

// ---------------------------------------------------------------------------
// Predicates and comparison
// ---------------------------------------------------------------------------

bool ex_is_zero(const Exact *a)
{
    if (!a) return true;
    switch (a->kind)
    {
        case EXACT_Q: return bq_is_zero(a->u.q);
        case EXACT_ALG: return alg_is_zero(a->u.alg);
        case EXACT_CX: return bq_is_zero(a->u.cx->re) && bq_is_zero(a->u.cx->im);
        case EXACT_QUAT: return bq_is_zero(a->u.quat->w) && bq_is_zero(a->u.quat->x) &&
                                bq_is_zero(a->u.quat->y) && bq_is_zero(a->u.quat->z);
        case EXACT_FP: return bi_is_zero(a->u.fp->val);
        case EXACT_DOUBLE: return a->u.dbl == 0.0;
    }
    return true;
}

bool ex_is_one(const Exact *a)
{
    if (!a) return false;
    switch (a->kind)
    {
        case EXACT_Q: return bq_is_one(a->u.q);
        case EXACT_ALG: return ex_cmp(a, ex_one()) == 0;
        case EXACT_CX: return bq_is_one(a->u.cx->re) && bq_is_zero(a->u.cx->im);
        case EXACT_QUAT: return bq_is_one(a->u.quat->w) && bq_is_zero(a->u.quat->x) &&
                                bq_is_zero(a->u.quat->y) && bq_is_zero(a->u.quat->z);
        case EXACT_FP: return bi_is_one(a->u.fp->val);
        case EXACT_DOUBLE: return a->u.dbl == 1.0;
    }
    return false;
}

bool ex_is_negative(const Exact *a)
{
    if (!a) return false;
    switch (a->kind)
    {
        case EXACT_Q: return a->u.q->num->sign < 0;
        case EXACT_ALG: return a->u.alg->lo->num->sign < 0 && a->u.alg->hi->num->sign < 0;
        case EXACT_CX: return a->u.cx->im->num->sign == 0 && a->u.cx->re->num->sign < 0;
        case EXACT_DOUBLE: return a->u.dbl < 0.0;
        case EXACT_FP: return a->u.fp->val->sign < 0;
        case EXACT_QUAT: return false;
    }
    return false;
}

bool ex_is_rational(const Exact *a)
{
    if (!a) return true;
    if (a->kind == EXACT_Q) return true;
    if (a->kind == EXACT_ALG) return a->u.alg->min_poly->deg <= 1;
    if (a->kind == EXACT_CX) return bq_is_zero(a->u.cx->im);
    return false;
}

bool ex_is_integer(const Exact *a)
{
    if (!a) return true;
    if (a->kind == EXACT_Q) return bq_is_int(a->u.q);
    if (a->kind == EXACT_DOUBLE)
    {
        double d = a->u.dbl;
        return d == floor(d) && fabs(d) < 9e15;
    }
    if (a->kind == EXACT_CX) return bq_is_zero(a->u.cx->im) && bq_is_int(a->u.cx->re);
    return ex_is_rational(a);
}

bool ex_is_real(const Exact *a)
{
    if (!a) return true;
    switch (a->kind)
    {
        case EXACT_Q:
        case EXACT_ALG:
        case EXACT_DOUBLE:
        case EXACT_FP: return true;
        case EXACT_CX: return bq_is_zero(a->u.cx->im);
        case EXACT_QUAT: return bq_is_zero(a->u.quat->x) && bq_is_zero(a->u.quat->y) && bq_is_zero(a->u.quat->z);
    }
    return true;
}

int ex_sign(const Exact *a)
{
    if (ex_is_zero(a)) return 0;
    return ex_is_negative(a) ? -1 : 1;
}

bool ex_eq(const Exact *a, const Exact *b)
{
    if (!a || !b) return ex_is_zero(a) && ex_is_zero(b);
    if (a->kind == EXACT_FP && b->kind == EXACT_FP)
    {
        return bi_cmp(a->u.fp->val, b->u.fp->val) == 0 && bi_cmp(a->u.fp->p, b->u.fp->p) == 0;
    }
    if (a->kind == EXACT_DOUBLE || b->kind == EXACT_DOUBLE)
    {
        return ex_to_double(a) == ex_to_double(b);
    }
    if (a->kind == EXACT_Q && b->kind == EXACT_Q) return bq_cmp(a->u.q, b->u.q) == 0;
    return ex_cmp(a, b) == 0;
}

static int cmp_double(double d, const Exact *b)
{
    double o = ex_to_double(b);
    return (d < o) ? -1 : (d > o ? 1 : 0);
}

int ex_cmp(const Exact *a, const Exact *b)
{
    if (!a && !b) return 0;
    if (!a) return ex_is_zero(b) ? 0 : -ex_sign(b);
    if (!b) return ex_sign(a);

    // Exact same-kind comparisons first: these are the ones that carry
    // mathematical meaning (signs, isolating intervals, field residues).
    if (a->kind == EXACT_Q && b->kind == EXACT_Q) return bq_cmp(a->u.q, b->u.q);

    if (a->kind == EXACT_FP && b->kind == EXACT_FP && bi_cmp(a->u.fp->p, b->u.fp->p) == 0)
        return bi_cmp(a->u.fp->val, b->u.fp->val);

    if (a->kind == EXACT_QUAT && b->kind == EXACT_QUAT)
    {
        const ExactQuaternion *x = a->u.quat, *y = b->u.quat;
        int c = bq_cmp(x->w, y->w);
        if (c == 0) c = bq_cmp(x->x, y->x);
        if (c == 0) c = bq_cmp(x->y, y->y);
        if (c == 0) c = bq_cmp(x->z, y->z);
        return c;
    }

    if (a->kind == EXACT_CX && b->kind == EXACT_CX)
    {
        int c = bq_cmp(a->u.cx->re, b->u.cx->re);
        if (c == 0) c = bq_cmp(a->u.cx->im, b->u.cx->im);
        return c;
    }

    if (a->kind == EXACT_ALG || b->kind == EXACT_ALG)
    {
        if (a->kind == EXACT_Q)
        {
            AlgNum *tmp = alg_from_rat(a->u.q);
            int c = alg_cmp(tmp, b->u.alg);
            alg_free(tmp);
            return c;
        }
        if (b->kind == EXACT_Q)
        {
            AlgNum *tmp = alg_from_rat(b->u.q);
            int c = alg_cmp(a->u.alg, tmp);
            alg_free(tmp);
            return c;
        }
        return alg_cmp(a->u.alg, b->u.alg);
    }

    // Mixed kinds: total order by real approximation (printing / sorting only).
    if (a->kind == EXACT_DOUBLE) return cmp_double(a->u.dbl, b);
    if (b->kind == EXACT_DOUBLE) return -cmp_double(b->u.dbl, a);
    return cmp_double(ex_to_double(a), b);
}

BigRat *ex_to_q(const Exact *a)
{
    if (!a) return bq_from_i64(0, 1);
    switch (a->kind)
    {
        case EXACT_Q: return bq_copy(a->u.q);
        case EXACT_ALG:
            if (a->u.alg->min_poly->deg == 1)
            {
                bool ok = false;
                BigRat *neg0 = bq_neg(a->u.alg->min_poly->coeffs[0]);
                BigRat *r = bq_div(neg0, a->u.alg->min_poly->coeffs[1], &ok);
                bq_free(neg0);
                return r;
            }
            return NULL;
        case EXACT_CX:
            if (bq_is_zero(a->u.cx->im)) return bq_copy(a->u.cx->re);
            return NULL;
        case EXACT_QUAT:
            if (bq_is_zero(a->u.quat->x) && bq_is_zero(a->u.quat->y) && bq_is_zero(a->u.quat->z))
                return bq_copy(a->u.quat->w);
            return NULL;
        case EXACT_DOUBLE:
        {
            if (a->u.dbl != a->u.dbl) return NULL;
            char buf[64];
            snprintf(buf, sizeof(buf), "%.17g", a->u.dbl);
            return bq_from_str(buf);
        }
        case EXACT_FP: return NULL;
    }
    return NULL;
}

double ex_to_double(const Exact *a)
{
    if (!a) return 0.0;
    switch (a->kind)
    {
        case EXACT_Q: return bq_to_double(a->u.q);
        case EXACT_ALG: return alg_to_double(a->u.alg);
        case EXACT_CX: return bq_to_double(a->u.cx->re);
        case EXACT_QUAT: return bq_to_double(a->u.quat->w);
        case EXACT_FP: return bi_to_double(a->u.fp->val);
        case EXACT_DOUBLE: return a->u.dbl;
    }
    return 0.0;
}

Exact *ex_approx(const Exact *a)
{
    if (!a) return ex_from_double(0.0);
    if (a->kind == EXACT_DOUBLE) return ex_copy(a);
    return ex_from_double(ex_to_double(a));
}

char *ex_to_str(const Exact *a)
{
    if (!a) return strdup("0");
    switch (a->kind)
    {
        case EXACT_Q: return bq_to_str(a->u.q);
        case EXACT_ALG: return alg_to_str(a->u.alg);
        case EXACT_CX: return cx_to_str(a->u.cx);
        case EXACT_QUAT: return qt_to_str(a->u.quat);
        case EXACT_FP: return fp_to_str(a->u.fp);
        case EXACT_DOUBLE:
        {
            char *s = (char *) malloc(40);
            snprintf(s, 40, "%.12g", a->u.dbl);
            return s;
        }
    }
    return strdup("0");
}

// ---------------------------------------------------------------------------
// Promotion helpers
// ---------------------------------------------------------------------------

// Convert to a complex value when possible (exactly for rationals).
static ExactComplex *to_cx_exact(const Exact *a)
{
    if (!a) return cx_new(NULL, NULL);
    switch (a->kind)
    {
        case EXACT_Q: return cx_new(a->u.q, NULL);
        case EXACT_CX: return cx_copy(a->u.cx);
        case EXACT_ALG: return NULL; // not representable over Q without extension
        case EXACT_DOUBLE: return cx_new(bq_from_str("0"), NULL);
        case EXACT_QUAT:
            if (ex_is_real(a)) return cx_new(a->u.quat->w, NULL);
            return NULL;
        case EXACT_FP: return NULL;
    }
    return NULL;
}

static ExactQuaternion *to_quat_exact(const Exact *a)
{
    if (!a) return qt_new(NULL, NULL, NULL, NULL);
    switch (a->kind)
    {
        case EXACT_Q: return qt_new(a->u.q, NULL, NULL, NULL);
        case EXACT_QUAT: return qt_copy(a->u.quat);
        case EXACT_CX:
            if (bq_is_zero(a->u.cx->im)) return qt_new(a->u.cx->re, NULL, NULL, NULL);
            return NULL;
        case EXACT_ALG:
            if (a->u.alg->min_poly->deg == 1)
            {
                BigRat *q = ex_to_q(a);
                ExactQuaternion *r = qt_new(q, NULL, NULL, NULL);
                bq_free(q);
                return r;
            }
            return NULL;
        case EXACT_DOUBLE: return qt_new(bq_from_str("0"), NULL, NULL, NULL);
        case EXACT_FP: return NULL;
    }
    return NULL;
}

static Exact *fallback_double2(const Exact *a, const Exact *b, char op)
{
    double x = ex_to_double(a), y = ex_to_double(b), r = 0.0;
    switch (op)
    {
        case '+': r = x + y; break;
        case '-': r = x - y; break;
        case '*': r = x * y; break;
        case '/': r = y != 0.0 ? x / y : NAN; break;
    }
    return ex_from_double(r);
}

// ---------------------------------------------------------------------------
// Arithmetic
// ---------------------------------------------------------------------------

Exact *ex_neg(const Exact *a)
{
    if (!a) return ex_zero();
    switch (a->kind)
    {
        case EXACT_Q: return ex_from_q_take(bq_neg(a->u.q));
        case EXACT_ALG: return ex_from_alg(alg_neg(a->u.alg));
        case EXACT_CX:
        {
            BigRat *re = bq_neg(a->u.cx->re), *im = bq_neg(a->u.cx->im);
            ExactComplex *c = cx_new(re, im);
            bq_free(re); bq_free(im);
            Exact *e = ex_from_cx(c);
            cx_free(c);
            return e;
        }
        case EXACT_QUAT:
        {
            const ExactQuaternion *q = a->u.quat;
            BigRat *w = bq_neg(q->w), *x = bq_neg(q->x), *y = bq_neg(q->y), *z = bq_neg(q->z);
            ExactQuaternion *r = qt_new(w, x, y, z);
            bq_free(w); bq_free(x); bq_free(y); bq_free(z);
            Exact *e = ex_from_quat(r);
            qt_free(r);
            return e;
        }
        case EXACT_FP:
        {
            BigInt *nv = bi_neg(a->u.fp->val);
            FpElem *f = fp_new(nv, a->u.fp->p);
            bi_free(nv);
            Exact *e = ex_from_fp(f);
            fp_free(f);
            return e;
        }
        case EXACT_DOUBLE: return ex_from_double(-a->u.dbl);
    }
    return ex_zero();
}

Exact *ex_abs(const Exact *a)
{
    if (ex_sign(a) >= 0) return ex_copy(a);
    return ex_neg(a);
}

Exact *ex_add(const Exact *a, const Exact *b)
{
    if (!a) a = b, b = NULL;
    if (!a) return ex_zero();
    if (!b) return ex_copy(a);

    if (a->kind == EXACT_FP || b->kind == EXACT_FP)
    {
        if (a->kind == EXACT_FP && b->kind == EXACT_FP)
        {
            bool ok = false;
            FpElem *r = fp_add(a->u.fp, b->u.fp, &ok);
            if (ok)
            {
                Exact *e = ex_from_fp(r);
                fp_free(r);
                return e;
            }
        }
        return fallback_double2(a, b, '+');
    }

    if (a->kind == EXACT_QUAT || b->kind == EXACT_QUAT)
    {
        ExactQuaternion *qa = to_quat_exact(a), *qb = to_quat_exact(b);
        if (qa && qb)
        {
            ExactQuaternion *r = qt_add(qa, qb);
            Exact *e = ex_from_quat(r);
            qt_free(qa); qt_free(qb); qt_free(r);
            return e;
        }
        if (qa) qt_free(qa);
        if (qb) qt_free(qb);
        return fallback_double2(a, b, '+');
    }

    if (a->kind == EXACT_CX || b->kind == EXACT_CX)
    {
        ExactComplex *ca = to_cx_exact(a), *cb = to_cx_exact(b);
        if (ca && cb)
        {
            ExactComplex *r = cx_add(ca, cb);
            Exact *e = ex_from_cx(r);
            cx_free(ca); cx_free(cb); cx_free(r);
            return e;
        }
        if (ca) cx_free(ca);
        if (cb) cx_free(cb);
        return fallback_double2(a, b, '+');
    }

    if (a->kind == EXACT_ALG || b->kind == EXACT_ALG)
    {
        AlgNum *aa = a->kind == EXACT_ALG ? a->u.alg : alg_from_rat(a->u.q);
        AlgNum *bb = b->kind == EXACT_ALG ? b->u.alg : alg_from_rat(b->u.q);
        AlgNum *sum = alg_add(aa, bb);
        Exact *e = ex_from_alg(sum);
        alg_free(sum);
        if (a->kind != EXACT_ALG) alg_free(aa);
        if (b->kind != EXACT_ALG) alg_free(bb);
        return e;
    }

    if (a->kind == EXACT_DOUBLE || b->kind == EXACT_DOUBLE) return fallback_double2(a, b, '+');

    return ex_from_q_take(bq_add(a->u.q, b->u.q));
}

Exact *ex_sub(const Exact *a, const Exact *b)
{
    Exact *nb = ex_neg(b);
    Exact *r = ex_add(a, nb);
    ex_free(nb);
    return r;
}

Exact *ex_mul(const Exact *a, const Exact *b)
{
    if (!a) return ex_zero();
    if (!b) return ex_copy(a);

    if (a->kind == EXACT_FP || b->kind == EXACT_FP)
    {
        if (a->kind == EXACT_FP && b->kind == EXACT_FP)
        {
            bool ok = false;
            FpElem *r = fp_mul(a->u.fp, b->u.fp, &ok);
            if (ok)
            {
                Exact *e = ex_from_fp(r);
                fp_free(r);
                return e;
            }
        }
        return fallback_double2(a, b, '*');
    }

    if (a->kind == EXACT_QUAT || b->kind == EXACT_QUAT)
    {
        ExactQuaternion *qa = to_quat_exact(a), *qb = to_quat_exact(b);
        if (qa && qb)
        {
            ExactQuaternion *r = qt_mul(qa, qb);
            Exact *e = ex_from_quat(r);
            qt_free(qa); qt_free(qb); qt_free(r);
            return e;
        }
        if (qa) qt_free(qa);
        if (qb) qt_free(qb);
        return fallback_double2(a, b, '*');
    }

    if (a->kind == EXACT_CX || b->kind == EXACT_CX)
    {
        ExactComplex *ca = to_cx_exact(a), *cb = to_cx_exact(b);
        if (ca && cb)
        {
            ExactComplex *r = cx_mul(ca, cb);
            Exact *e = ex_from_cx(r);
            cx_free(ca); cx_free(cb); cx_free(r);
            return e;
        }
        if (ca) cx_free(ca);
        if (cb) cx_free(cb);
        return fallback_double2(a, b, '*');
    }

    if (a->kind == EXACT_ALG || b->kind == EXACT_ALG)
    {
        AlgNum *aa = a->kind == EXACT_ALG ? a->u.alg : alg_from_rat(a->u.q);
        AlgNum *bb = b->kind == EXACT_ALG ? b->u.alg : alg_from_rat(b->u.q);
        AlgNum *prod = alg_mul(aa, bb);
        Exact *e = ex_from_alg(prod);
        alg_free(prod);
        if (a->kind != EXACT_ALG) alg_free(aa);
        if (b->kind != EXACT_ALG) alg_free(bb);
        return e;
    }

    if (a->kind == EXACT_DOUBLE || b->kind == EXACT_DOUBLE) return fallback_double2(a, b, '*');

    return ex_from_q_take(bq_mul(a->u.q, b->u.q));
}

Exact *ex_div(const Exact *a, const Exact *b, bool *ok)
{
    if (ex_is_zero(b))
    {
        if (ok) *ok = false;
        return NULL;
    }
    Exact *inv = ex_inv(b, ok);
    if (!inv) return NULL;
    Exact *r = ex_mul(a, inv);
    ex_free(inv);
    return r;
}

Exact *ex_inv(const Exact *a, bool *ok)
{
    if (ex_is_zero(a))
    {
        if (ok) *ok = false;
        return NULL;
    }
    if (ok) *ok = true;
    switch (a->kind)
    {
        case EXACT_Q:
        {
            bool dok = false;
            BigRat *r = bq_div(bq_from_i64(1, 1), a->u.q, &dok);
            Exact *e = ex_from_q(r);
            bq_free(r);
            return e;
        }
        case EXACT_ALG:
        {
            bool aok = false;
            AlgNum *r = alg_inv(a->u.alg, &aok);
            if (!r) { if (ok) *ok = false; return NULL; }
            Exact *e = ex_from_alg(r);
            alg_free(r);
            return e;
        }
        case EXACT_CX:
        {
            bool cok = false;
            ExactComplex *num = cx_new(bq_from_i64(1, 1), NULL);
            ExactComplex *r = cx_div(num, a->u.cx, &cok);
            cx_free(num);
            if (!r) { if (ok) *ok = false; return NULL; }
            Exact *e = ex_from_cx(r);
            cx_free(r);
            return e;
        }
        case EXACT_QUAT:
        {
            bool qok = false;
            ExactQuaternion *r = qt_inv(a->u.quat, &qok);
            if (!r) { if (ok) *ok = false; return NULL; }
            Exact *e = ex_from_quat(r);
            qt_free(r);
            return e;
        }
        case EXACT_FP:
        {
            bool fok = false;
            FpElem *r = fp_inv(a->u.fp, &fok);
            if (!fok) { if (ok) *ok = false; fp_free(r); return NULL; }
            Exact *e = ex_from_fp(r);
            fp_free(r);
            return e;
        }
        case EXACT_DOUBLE: return ex_from_double(1.0 / a->u.dbl);
    }
    if (ok) *ok = false;
    return NULL;
}

// Exact integer nth root of a non-negative big integer.
static BigInt *bi_root_exact(const BigInt *n, uint64_t k, bool *exact)
{
    if (exact) *exact = false;
    if (bi_is_zero(n)) { if (exact) *exact = true; return bi_new(); }
    if (k == 0) return NULL;
    if (k == 1) { if (exact) *exact = true; return bi_copy(n); }

    // Binary search on the root.
    BigInt *lo = bi_from_i64(1), *hi = bi_copy(n);
    BigInt *one = bi_from_i64(1);
    while (bi_cmp(hi, lo) >= 0)
    {
        BigInt *sum = bi_add(lo, hi);
        BigInt *two = bi_from_i64(2);
        BigInt *mid = bi_div(sum, two);
        bi_free(sum); bi_free(two);
        BigInt *pw = bi_pow_u64(mid, k);
        int c = bi_cmp(pw, n);
        bi_free(pw);
        if (c == 0) { bi_free(lo); bi_free(hi); bi_free(one); if (exact) *exact = true; return mid; }
        if (c < 0)
        {
            BigInt *nl = bi_add(mid, one);
            bi_free(lo); lo = nl;
            bi_free(mid);
        }
        else
        {
            BigInt *nh = bi_sub(mid, one);
            bi_free(hi); hi = nh;
            bi_free(mid);
        }
    }
    bi_free(lo); bi_free(hi); bi_free(one);
    return NULL;
}

static Exact *ex_exact_nth_root(const BigRat *q, uint64_t k, bool *exact)
{
    bool nok = false, dok = false;
    BigInt *rn = bi_root_exact(bi_abs(q->num), k, &nok);
    BigInt *rd = bi_root_exact(q->den, k, &dok);
    if (!nok || !dok || !rn || !rd)
    {
        bi_free(rn); bi_free(rd);
        if (exact) *exact = false;
        return NULL;
    }
    if (q->num->sign < 0 && (k % 2 == 0))
    {
        bi_free(rn); bi_free(rd);
        if (exact) *exact = false;
        return NULL;
    }
    if (q->num->sign < 0) rn->sign = -1;
    BigRat *root = bq_from_bi(rn, rd);
    bi_free(rn); bi_free(rd);
    if (exact) *exact = true;
    return ex_from_q(root);
}

Exact *ex_nth_root(const Exact *a, uint64_t k, bool *exact_root)
{
    if (exact_root) *exact_root = false;
    if (!a) return ex_zero();
    if (a->kind == EXACT_Q)
    {
        Exact *r = ex_exact_nth_root(a->u.q, k, exact_root);
        if (r) return r;
        if (a->u.q->num->sign < 0 && k % 2 == 0) return NULL;
        bool ok = false;
        AlgNum *alg = alg_nth_root_rat(a->u.q, k, &ok);
        if (ok && alg)
        {
            Exact *e = ex_from_alg(alg);
            alg_free(alg);
            return e;
        }
        return NULL;
    }
    if (a->kind == EXACT_ALG)
    {
        // Only exact for rational algebraic values.
        BigRat *q = ex_to_q(a);
        if (q)
        {
            bool ok = false;
            AlgNum *alg = alg_nth_root_rat(q, k, &ok);
            bq_free(q);
            if (!ok || !alg) return NULL;
            Exact *e = ex_from_alg(alg);
            alg_free(alg);
            return e;
        }
        return NULL;
    }
    double d = ex_to_double(a);
    if (d < 0 && k % 2 == 0) return NULL;
    double r = (d < 0) ? -pow(-d, 1.0 / (double)k) : pow(d, 1.0 / (double)k);
    Exact *approx = ex_from_double(r);
    // exact only if re-raising the root reproduces the input
    Exact *back = ex_from_i64(1);
    for (uint64_t i = 0; i < k; i++)
    {
        Exact *t = ex_mul(back, approx);
        ex_free(back);
        back = t;
    }
    if (exact_root) *exact_root = ex_eq(back, a);
    ex_free(back);
    return approx;
}

Exact *ex_sqrt(const Exact *a, bool *exact_root)
{
    return ex_nth_root(a, 2, exact_root);
}

Exact *ex_pow(const Exact *a, const Exact *b, bool *ok)
{
    if (ok) *ok = true;
    if (!a) return ex_zero();
    if (!b) return ex_one();
    if (ex_is_zero(b)) return ex_one();

    BigRat *rq = ex_to_q(b);
    if (!rq) return ex_from_double(pow(ex_to_double(a), ex_to_double(b)));

    bool integer = bq_is_int(rq);
    if (integer)
    {
        bool iok = false;
        int64_t e = bi_to_i64(rq->num, &iok);
        if (iok && e >= -4096 && e <= 4096)
        {
            if (a->kind == EXACT_Q)
            {
                bool pok = false;
                BigRat *p = bq_pow_i64(a->u.q, e, &pok);
                bq_free(rq);
                if (pok) return ex_from_q(p);
                if (ok) *ok = false;
                return NULL;
            }
            // exponentiation by squaring through ex_mul keeps every tower kind
            Exact *base = ex_copy(a);
            Exact *result = ex_one();
            int64_t exp = e < 0 ? -e : e;
            while (exp > 0)
            {
                if (exp & 1) { Exact *t = ex_mul(result, base); ex_free(result); result = t; }
                exp >>= 1;
                if (exp) { Exact *t = ex_mul(base, base); ex_free(base); base = t; }
            }
            ex_free(base);
            if (e < 0)
            {
                Exact *inv = ex_inv(result, ok);
                ex_free(result);
                bq_free(rq);
                return inv;
            }
            bq_free(rq);
            return result;
        }
    }

    // Rational exponent p/q with exact q-th root available.
    BigInt *pn = bi_copy(rq->num), *pd = bi_copy(rq->den);
    int64_t p = bi_to_i64(pn, NULL), q = bi_to_i64(pd, NULL);
    bi_free(pn); bi_free(pd);
    bq_free(rq);
    if (!integer && p && q && q > 0 && q < 64)
    {
        bool rooted = false;
        Exact *root = ex_nth_root(a, (uint64_t)q, &rooted);
        if (rooted && root)
        {
            Exact *e = ex_from_i64(p);
            Exact *res = ex_pow(root, e, ok);
            ex_free(root); ex_free(e);
            return res;
        }
        if (root) ex_free(root);
    }
    return ex_from_double(pow(ex_to_double(a), ex_to_double(b)));
}
