#define _GNU_SOURCE
#include <tower/tower.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <fenv.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2 1.57079632679489661923
#endif

// ============================================================================
// 3. Univariate Polynomial over Q (QPoly)
// ============================================================================

static void qp_trim(QPoly *p)
{
    while (p->deg > 0 && bq_is_zero(p->coeffs[p->deg]))
    {
        bq_free(p->coeffs[p->deg]);
        p->coeffs[p->deg] = NULL;
        p->deg--;
    }
    if (p->deg == 0 && bq_is_zero(p->coeffs[0]))
    {
        p->is_zero = true;
    }
    else
    {
        p->is_zero = false;
    }
}

QPoly *qp_zero(void)
{
    QPoly *p = (QPoly *) calloc(1, sizeof(QPoly));
    p->coeffs = (BigRat **) calloc(1, sizeof(BigRat *));
    p->coeffs[0] = bq_from_i64(0, 1);
    p->deg = 0;
    p->is_zero = true;
    return p;
}

QPoly *qp_from_coeffs(BigRat **c, size_t count)
{
    if (!c || count == 0) return qp_zero();
    QPoly *p = (QPoly *) calloc(1, sizeof(QPoly));
    p->coeffs = (BigRat **) calloc(count, sizeof(BigRat *));
    for (size_t i = 0; i < count; i++)
    {
        p->coeffs[i] = c[i] ? bq_copy(c[i]) : bq_from_i64(0, 1);
    }
    p->deg = count - 1;
    qp_trim(p);
    return p;
}

QPoly *qp_copy(const QPoly *p)
{
    if (!p) return qp_zero();
    return qp_from_coeffs(p->coeffs, p->deg + 1);
}

void qp_free(QPoly *p)
{
    if (!p) return;
    for (size_t i = 0; i <= p->deg; i++)
    {
        bq_free(p->coeffs[i]);
    }
    free(p->coeffs);
    free(p);
}

static QPoly *qp_make_monic(const QPoly *p)
{
    if (!p || p->is_zero) return qp_zero();
    BigRat *lc = p->coeffs[p->deg];
    if (bq_is_one(lc)) return qp_copy(p);
    QPoly *r = qp_copy(p);
    for (size_t i = 0; i <= r->deg; i++)
    {
        bool ok = false;
        BigRat *q = bq_div(r->coeffs[i], lc, &ok);
        bq_free(r->coeffs[i]);
        r->coeffs[i] = q;
    }
    return r;
}

char *qp_to_str(const QPoly *p, const char *var)
{
    if (!p || p->is_zero) return strdup("0");
    if (!var) var = "x";
    size_t cap = (p->deg + 1) * 48 + 16;
    char *out = (char *) malloc(cap);
    out[0] = '\0';
    bool first = true;
    for (size_t i = p->deg + 1; i-- > 0;)
    {
        if (bq_is_zero(p->coeffs[i])) continue;
        char *cs = bq_to_str(p->coeffs[i]);
        bool neg = (cs[0] == '-');
        const char *abs_cs = neg ? (cs + 1) : cs;

        char term[256];
        if (i == 0)
        {
            snprintf(term, sizeof(term), "%s", abs_cs);
        }
        else if (i == 1)
        {
            if (strcmp(abs_cs, "1") == 0) snprintf(term, sizeof(term), "%s", var);
            else snprintf(term, sizeof(term), "%s*%s", abs_cs, var);
        }
        else
        {
            if (strcmp(abs_cs, "1") == 0) snprintf(term, sizeof(term), "%s^%zu", var, i);
            else snprintf(term, sizeof(term), "%s*%s^%zu", abs_cs, var, i);
        }

        if (strlen(out) + strlen(term) + 8 >= cap)
        {
            cap *= 2;
            out = (char *) realloc(out, cap);
        }

        if (first)
        {
            if (neg) strcat(out, "-");
            first = false;
        }
        else
        {
            strcat(out, neg ? " - " : " + ");
        }
        strcat(out, term);
        free(cs);
    }
    return out;
}

QPoly *qp_add(const QPoly *a, const QPoly *b)
{
    size_t md = (a->deg > b->deg) ? a->deg : b->deg;
    BigRat **c = (BigRat **) calloc(md + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= md; i++)
    {
        BigRat *ca = (i <= a->deg) ? a->coeffs[i] : NULL;
        BigRat *cb = (i <= b->deg) ? b->coeffs[i] : NULL;
        if (ca && cb) c[i] = bq_add(ca, cb);
        else if (ca) c[i] = bq_copy(ca);
        else c[i] = bq_copy(cb);
    }
    QPoly *r = qp_from_coeffs(c, md + 1);
    for (size_t i = 0; i <= md; i++) bq_free(c[i]);
    free(c);
    return r;
}

QPoly *qp_sub(const QPoly *a, const QPoly *b)
{
    size_t md = (a->deg > b->deg) ? a->deg : b->deg;
    BigRat **c = (BigRat **) calloc(md + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= md; i++)
    {
        BigRat *ca = (i <= a->deg) ? a->coeffs[i] : NULL;
        BigRat *cb = (i <= b->deg) ? b->coeffs[i] : NULL;
        if (ca && cb) c[i] = bq_sub(ca, cb);
        else if (ca) c[i] = bq_copy(ca);
        else c[i] = bq_neg(cb);
    }
    QPoly *r = qp_from_coeffs(c, md + 1);
    for (size_t i = 0; i <= md; i++) bq_free(c[i]);
    free(c);
    return r;
}

QPoly *qp_mul(const QPoly *a, const QPoly *b)
{
    if (a->is_zero || b->is_zero) return qp_zero();
    size_t rd = a->deg + b->deg;
    BigRat **c = (BigRat **) calloc(rd + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= rd; i++) c[i] = bq_from_i64(0, 1);
    for (size_t i = 0; i <= a->deg; i++)
    {
        if (bq_is_zero(a->coeffs[i])) continue;
        for (size_t j = 0; j <= b->deg; j++)
        {
            if (bq_is_zero(b->coeffs[j])) continue;
            BigRat *prod = bq_mul(a->coeffs[i], b->coeffs[j]);
            BigRat *sum = bq_add(c[i + j], prod);
            bq_free(prod);
            bq_free(c[i + j]);
            c[i + j] = sum;
        }
    }
    QPoly *r = qp_from_coeffs(c, rd + 1);
    for (size_t i = 0; i <= rd; i++) bq_free(c[i]);
    free(c);
    return r;
}

bool qp_divmod(const QPoly *a, const QPoly *b, QPoly **q_out, QPoly **r_out)
{
    if (!b || b->is_zero) return false;
    QPoly *rem = qp_copy(a);
    if (a->is_zero || a->deg < b->deg)
    {
        if (q_out) *q_out = qp_zero();
        if (r_out) *r_out = rem; else qp_free(rem);
        return true;
    }

    size_t qdeg = a->deg - b->deg;
    BigRat **qcoeffs = (BigRat **) calloc(qdeg + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= qdeg; i++) qcoeffs[i] = bq_from_i64(0, 1);

    BigRat *lc_b = b->coeffs[b->deg];
    while (!rem->is_zero && rem->deg >= b->deg)
    {
        size_t shift = rem->deg - b->deg;
        bool ok = false;
        BigRat *factor = bq_div(rem->coeffs[rem->deg], lc_b, &ok);
        bq_free(qcoeffs[shift]);
        qcoeffs[shift] = bq_copy(factor);

        for (size_t i = 0; i <= b->deg; i++)
        {
            BigRat *sub = bq_mul(factor, b->coeffs[i]);
            BigRat *nv = bq_sub(rem->coeffs[i + shift], sub);
            bq_free(sub);
            bq_free(rem->coeffs[i + shift]);
            rem->coeffs[i + shift] = nv;
        }
        bq_free(factor);
        qp_trim(rem);
    }

    QPoly *q = qp_from_coeffs(qcoeffs, qdeg + 1);
    for (size_t i = 0; i <= qdeg; i++) bq_free(qcoeffs[i]);
    free(qcoeffs);

    if (q_out) *q_out = q; else qp_free(q);
    if (r_out) *r_out = rem; else qp_free(rem);
    return true;
}

QPoly *qp_gcd(const QPoly *a, const QPoly *b)
{
    QPoly *x = qp_copy(a);
    QPoly *y = qp_copy(b);
    while (!y->is_zero)
    {
        QPoly *rem = NULL;
        qp_divmod(x, y, NULL, &rem);
        qp_free(x);
        x = y;
        y = rem;
    }
    qp_free(y);
    QPoly *monic = qp_make_monic(x);
    qp_free(x);
    return monic;
}

QPoly *qp_deriv(const QPoly *a)
{
    if (!a || a->is_zero || a->deg == 0) return qp_zero();
    BigRat **c = (BigRat **) calloc(a->deg, sizeof(BigRat *));
    for (size_t i = 1; i <= a->deg; i++)
    {
        BigRat *k = bq_from_i64((int64_t)i, 1);
        c[i - 1] = bq_mul(k, a->coeffs[i]);
        bq_free(k);
    }
    QPoly *d = qp_from_coeffs(c, a->deg);
    for (size_t i = 0; i < a->deg; i++) bq_free(c[i]);
    free(c);
    return d;
}

QPoly *qp_squarefree(const QPoly *a)
{
    if (!a || a->is_zero) return qp_zero();
    if (a->deg <= 1) return qp_make_monic(a);
    QPoly *da = qp_deriv(a);
    QPoly *g = qp_gcd(a, da);
    QPoly *sf = NULL;
    qp_divmod(a, g, &sf, NULL);
    qp_free(da);
    qp_free(g);
    QPoly *monic = qp_make_monic(sf);
    qp_free(sf);
    return monic;
}

BigRat *qp_eval_rat(const QPoly *p, const BigRat *x)
{
    if (!p || p->is_zero) return bq_from_i64(0, 1);
    BigRat *acc = bq_copy(p->coeffs[p->deg]);
    for (size_t i = p->deg; i-- > 0;)
    {
        BigRat *mul = bq_mul(acc, x);
        BigRat *add = bq_add(mul, p->coeffs[i]);
        bq_free(mul);
        bq_free(acc);
        acc = add;
    }
    return acc;
}

QPoly *qp_reciprocal(const QPoly *p)
{
    if (!p || p->is_zero) return qp_zero();
    BigRat **c = (BigRat **) calloc(p->deg + 1, sizeof(BigRat *));
    for (size_t i = 0; i <= p->deg; i++)
    {
        c[i] = bq_copy(p->coeffs[p->deg - i]);
    }
    QPoly *r = qp_from_coeffs(c, p->deg + 1);
    for (size_t i = 0; i <= p->deg; i++) bq_free(c[i]);
    free(c);
    return qp_make_monic(r);
}

QPoly *qp_neg_arg(const QPoly *p)
{
    if (!p || p->is_zero) return qp_zero();
    QPoly *r = qp_copy(p);
    for (size_t i = 1; i <= r->deg; i += 2)
    {
        BigRat *n = bq_neg(r->coeffs[i]);
        bq_free(r->coeffs[i]);
        r->coeffs[i] = n;
    }
    return r;
}

// Polynomial ring Q[x] determinant via Gaussian elimination on Q[x] entries!
// Used for exact Sylvester resultant for composed sum/product of algebraic numbers.
typedef QPoly ***QPolyMat;

static QPoly *qp_bareiss_det(QPoly ***mat, size_t n)
{
    if (n == 0)
    {
        BigRat *one = bq_from_i64(1, 1);
        QPoly *p = qp_from_coeffs(&one, 1);
        bq_free(one);
        return p;
    }
    if (n == 1) return qp_copy(mat[0][0]);

    // Copy matrix
    QPoly ***A = (QPoly ***) malloc(n * sizeof(QPoly **));
    for (size_t i = 0; i < n; i++)
    {
        A[i] = (QPoly **) malloc(n * sizeof(QPoly *));
        for (size_t j = 0; j < n; j++) A[i][j] = qp_copy(mat[i][j]);
    }

    int sign = 1;
    BigRat *one = bq_from_i64(1, 1);
    QPoly *prev = qp_from_coeffs(&one, 1);
    bq_free(one);

    for (size_t k = 0; k < n - 1; k++)
    {
        if (A[k][k]->is_zero)
        {
            size_t swap_r = k;
            for (size_t r = k + 1; r < n; r++)
            {
                if (!A[r][k]->is_zero) { swap_r = r; break; }
            }
            if (swap_r == k)
            {
                for (size_t i = 0; i < n; i++) { for (size_t j = 0; j < n; j++) qp_free(A[i][j]); free(A[i]); }
                free(A);
                qp_free(prev);
                return qp_zero();
            }
            QPoly **tmp = A[k]; A[k] = A[swap_r]; A[swap_r] = tmp;
            sign = -sign;
        }

        for (size_t i = k + 1; i < n; i++)
        {
            for (size_t j = k + 1; j < n; j++)
            {
                QPoly *t1 = qp_mul(A[i][j], A[k][k]);
                QPoly *t2 = qp_mul(A[i][k], A[k][j]);
                QPoly *diff = qp_sub(t1, t2);
                qp_free(t1); qp_free(t2);
                QPoly *div = NULL;
                qp_divmod(diff, prev, &div, NULL);
                qp_free(diff);
                qp_free(A[i][j]);
                A[i][j] = div;
            }
            qp_free(A[i][k]);
            A[i][k] = qp_zero();
        }
        qp_free(prev);
        prev = qp_copy(A[k][k]);
    }

    QPoly *det = qp_copy(A[n - 1][n - 1]);
    if (sign < 0)
    {
        QPoly *z = qp_zero();
        QPoly *nd = qp_sub(z, det);
        qp_free(z); qp_free(det);
        det = nd;
    }

    for (size_t i = 0; i < n; i++) { for (size_t j = 0; j < n; j++) qp_free(A[i][j]); free(A[i]); }
    free(A);
    qp_free(prev);
    return det;
}

// Composed sum resultant: Res_y(p(y), q(x - y)) in Q[x]
QPoly *qp_resultant_sum(const QPoly *p, const QPoly *q)
{
    size_t dp = p->deg;
    size_t dq = q->deg;
    size_t n = dp + dq;
    if (n == 0) return qp_zero();

    // Build q_shifted(y) = q(x - y) as polynomial in y with coefficients in Q[x]
    // (x - y)^k = sum_{j=0}^k C(k,j) * (-1)^j * x^(k-j) * y^j
    QPoly **q_y = (QPoly **) malloc((dq + 1) * sizeof(QPoly *));
    for (size_t j = 0; j <= dq; j++) q_y[j] = qp_zero();

    BigRat *one = bq_from_i64(1, 1);
    BigRat *neg_one = bq_from_i64(-1, 1);

    // Compute powers (x - y)^k iteratively
    QPoly **pow_y = (QPoly **) malloc((dq + 1) * sizeof(QPoly *));
    QPoly **next_pow = (QPoly **) malloc((dq + 1) * sizeof(QPoly *));
    for (size_t j = 0; j <= dq; j++) { pow_y[j] = qp_zero(); next_pow[j] = qp_zero(); }

    // pow_y = 1
    qp_free(pow_y[0]);
    pow_y[0] = qp_from_coeffs(&one, 1);

    // Helper polynomial x in Q[x]
    BigRat *x_c[2];
    x_c[0] = bq_from_i64(0, 1);
    x_c[1] = bq_from_i64(1, 1);
    QPoly *poly_x = qp_from_coeffs(x_c, 2);
    bq_free(x_c[0]); bq_free(x_c[1]);

    for (size_t k = 0; k <= dq; k++)
    {
        // Add q->coeffs[k] * pow_y to q_y
        QPoly *ck = qp_from_coeffs(&q->coeffs[k], 1);
        for (size_t j = 0; j <= k; j++)
        {
            QPoly *term = qp_mul(ck, pow_y[j]);
            QPoly *sum = qp_add(q_y[j], term);
            qp_free(term);
            qp_free(q_y[j]);
            q_y[j] = sum;
        }
        qp_free(ck);

        if (k < dq)
        {
            for (size_t j = 0; j <= dq; j++) { qp_free(next_pow[j]); next_pow[j] = qp_zero(); }
            for (size_t j = 0; j <= k; j++)
            {
                // x * pow_y[j] -> j
                QPoly *tx = qp_mul(poly_x, pow_y[j]);
                QPoly *sx = qp_add(next_pow[j], tx);
                qp_free(tx); qp_free(next_pow[j]); next_pow[j] = sx;
                // -y * pow_y[j] -> j+1
                QPoly *sy = qp_sub(next_pow[j + 1], pow_y[j]);
                qp_free(next_pow[j + 1]); next_pow[j + 1] = sy;
            }
            for (size_t j = 0; j <= dq; j++) { qp_free(pow_y[j]); pow_y[j] = qp_copy(next_pow[j]); }
        }
    }
    qp_free(poly_x);
    for (size_t j = 0; j <= dq; j++) { qp_free(pow_y[j]); qp_free(next_pow[j]); }
    free(pow_y); free(next_pow);
    bq_free(one); bq_free(neg_one);

    // Construct Sylvester matrix of size (dp + dq) x (dp + dq)
    QPoly ***S = (QPoly ***) malloc(n * sizeof(QPoly **));
    for (size_t i = 0; i < n; i++)
    {
        S[i] = (QPoly **) malloc(n * sizeof(QPoly *));
        for (size_t j = 0; j < n; j++) S[i][j] = qp_zero();
    }

    // First dq rows: shifts of p(y)
    for (size_t r = 0; r < dq; r++)
    {
        for (size_t j = 0; j <= dp; j++)
        {
            qp_free(S[r][r + j]);
            S[r][r + j] = qp_from_coeffs(&p->coeffs[dp - j], 1);
        }
    }
    // Next dp rows: shifts of q_y(y)
    for (size_t r = 0; r < dp; r++)
    {
        for (size_t j = 0; j <= dq; j++)
        {
            qp_free(S[dq + r][r + j]);
            S[dq + r][r + j] = qp_copy(q_y[dq - j]);
        }
    }

    QPoly *res = qp_bareiss_det(S, n);
    QPoly *sf = qp_squarefree(res);

    for (size_t i = 0; i < n; i++) { for (size_t j = 0; j < n; j++) qp_free(S[i][j]); free(S[i]); }
    free(S);
    for (size_t j = 0; j <= dq; j++) qp_free(q_y[j]);
    free(q_y);
    qp_free(res);
    return sf;
}

// Composed product resultant: Res_y(p(y), y^dq * q(x / y)) in Q[x]
QPoly *qp_resultant_mul(const QPoly *p, const QPoly *q)
{
    size_t dp = p->deg;
    size_t dq = q->deg;
    size_t n = dp + dq;
    if (n == 0) return qp_zero();

    // y^dq * q(x / y) = sum_{j=0}^dq (q_j * x^j) * y^(dq - j)
    QPoly **q_y = (QPoly **) malloc((dq + 1) * sizeof(QPoly *));
    for (size_t j = 0; j <= dq; j++)
    {
        size_t pow_x = dq - j; // coefficient of y^j is q_{dq - j} * x^{dq - j}
        BigRat **xc = (BigRat **) calloc(pow_x + 1, sizeof(BigRat *));
        for (size_t t = 0; t < pow_x; t++) xc[t] = bq_from_i64(0, 1);
        xc[pow_x] = bq_copy(q->coeffs[pow_x]);
        q_y[j] = qp_from_coeffs(xc, pow_x + 1);
        for (size_t t = 0; t <= pow_x; t++) bq_free(xc[t]);
        free(xc);
    }

    QPoly ***S = (QPoly ***) malloc(n * sizeof(QPoly **));
    for (size_t i = 0; i < n; i++)
    {
        S[i] = (QPoly **) malloc(n * sizeof(QPoly *));
        for (size_t j = 0; j < n; j++) S[i][j] = qp_zero();
    }

    for (size_t r = 0; r < dq; r++)
    {
        for (size_t j = 0; j <= dp; j++)
        {
            qp_free(S[r][r + j]);
            S[r][r + j] = qp_from_coeffs(&p->coeffs[dp - j], 1);
        }
    }
    for (size_t r = 0; r < dp; r++)
    {
        for (size_t j = 0; j <= dq; j++)
        {
            qp_free(S[dq + r][r + j]);
            S[dq + r][r + j] = qp_copy(q_y[dq - j]);
        }
    }

    QPoly *res = qp_bareiss_det(S, n);
    QPoly *sf = qp_squarefree(res);

    for (size_t i = 0; i < n; i++) { for (size_t j = 0; j < n; j++) qp_free(S[i][j]); free(S[i]); }
    free(S);
    for (size_t j = 0; j <= dq; j++) qp_free(q_y[j]);
    free(q_y);
    qp_free(res);
    return sf;
}

static int sign_variations(const BigRat **vals, size_t n)
{
    int vars = 0;
    int last_sign = 0;
    for (size_t i = 0; i < n; i++)
    {
        if (bq_is_zero(vals[i])) continue;
        int s = vals[i]->num->sign;
        if (last_sign != 0 && s != last_sign) vars++;
        last_sign = s;
    }
    return vars;
}

// Sturm root count in (lo, hi] for square-free polynomial p
int qp_sturm_count(const QPoly *p, const BigRat *lo, const BigRat *hi)
{
    if (!p || p->is_zero || p->deg == 0) return 0;
    size_t max_len = p->deg + 2;
    QPoly **chain = (QPoly **) malloc(max_len * sizeof(QPoly *));
    size_t len = 0;
    chain[len++] = qp_copy(p);
    chain[len++] = qp_deriv(p);

    while (!chain[len - 1]->is_zero && chain[len - 1]->deg > 0)
    {
        QPoly *rem = NULL;
        qp_divmod(chain[len - 2], chain[len - 1], NULL, &rem);
        if (rem->is_zero) { qp_free(rem); break; }
        QPoly *z = qp_zero();
        QPoly *neg_rem = qp_sub(z, rem);
        qp_free(z); qp_free(rem);
        chain[len++] = neg_rem;
    }

    BigRat **vals_lo = (BigRat **) malloc(len * sizeof(BigRat *));
    BigRat **vals_hi = (BigRat **) malloc(len * sizeof(BigRat *));
    for (size_t i = 0; i < len; i++)
    {
        vals_lo[i] = qp_eval_rat(chain[i], lo);
        vals_hi[i] = qp_eval_rat(chain[i], hi);
    }

    int v_lo = sign_variations((const BigRat **)vals_lo, len);
    int v_hi = sign_variations((const BigRat **)vals_hi, len);

    for (size_t i = 0; i < len; i++)
    {
        bq_free(vals_lo[i]);
        bq_free(vals_hi[i]);
        qp_free(chain[i]);
    }
    free(vals_lo); free(vals_hi); free(chain);
    return v_lo - v_hi;
}

// ============================================================================
// 4. Real Algebraic Numbers (Q_bar)
// ============================================================================

AlgNum *alg_from_rat(const BigRat *r)
{
    AlgNum *a = (AlgNum *) malloc(sizeof(AlgNum));
    BigRat *c[2];
    c[0] = bq_neg(r);
    c[1] = bq_from_i64(1, 1);
    a->min_poly = qp_from_coeffs(c, 2);
    bq_free(c[0]); bq_free(c[1]);
    a->lo = bq_copy(r);
    a->hi = bq_copy(r);
    return a;
}

AlgNum *alg_from_poly_interval(const QPoly *p, const BigRat *lo, const BigRat *hi, bool *ok)
{
    QPoly *sf = qp_squarefree(p);
    BigRat *v_lo = qp_eval_rat(sf, lo);
    if (bq_is_zero(v_lo))
    {
        bq_free(v_lo);
        qp_free(sf);
        if (ok) *ok = true;
        return alg_from_rat(lo);
    }
    bq_free(v_lo);

    int roots = qp_sturm_count(sf, lo, hi);
    if (roots != 1)
    {
        qp_free(sf);
        if (ok) *ok = false;
        return NULL;
    }

    AlgNum *a = (AlgNum *) malloc(sizeof(AlgNum));
    a->min_poly = sf;
    a->lo = bq_copy(lo);
    a->hi = bq_copy(hi);
    if (ok) *ok = true;
    return a;
}

AlgNum *alg_nth_root_rat(const BigRat *r, uint64_t n, bool *ok)
{
    if (n == 0) { if (ok) *ok = false; return NULL; }
    if (bq_is_zero(r)) { if (ok) *ok = true; return alg_from_rat(r); }
    if (r->num->sign < 0 && (n % 2 == 0)) { if (ok) *ok = false; return NULL; }
    if (n == 1) { if (ok) *ok = true; return alg_from_rat(r); }

    // Polynomial x^n - r
    BigRat **c = (BigRat **) calloc(n + 1, sizeof(BigRat *));
    c[0] = bq_neg(r);
    for (size_t i = 1; i < n; i++) c[i] = bq_from_i64(0, 1);
    c[n] = bq_from_i64(1, 1);
    QPoly *p = qp_from_coeffs(c, n + 1);
    for (size_t i = 0; i <= n; i++) bq_free(c[i]);
    free(c);

    // Choose isolating interval covering the unique real root of sign(r)
    BigRat *one = bq_from_i64(1, 1);
    BigRat *zero = bq_from_i64(0, 1);
    BigRat *abs_r = bq_abs(r);
    BigRat *bound = (bq_cmp(abs_r, one) > 0) ? bq_copy(abs_r) : bq_copy(one);
    bq_free(abs_r); bq_free(one);

    BigRat *lo, *hi;
    if (r->num->sign > 0)
    {
        lo = zero;
        hi = bound;
    }
    else
    {
        lo = bq_neg(bound);
        hi = zero;
        bq_free(bound);
    }

    AlgNum *res = alg_from_poly_interval(p, lo, hi, ok);
    if (res) alg_refine(res, 16);
    qp_free(p); bq_free(lo); bq_free(hi);
    return res;
}

AlgNum *alg_sqrt_rat(const BigRat *r, bool *ok)
{
    return alg_nth_root_rat(r, 2, ok);
}

AlgNum *alg_copy(const AlgNum *a)
{
    if (!a) return NULL;
    AlgNum *r = (AlgNum *) malloc(sizeof(AlgNum));
    r->min_poly = qp_copy(a->min_poly);
    r->lo = bq_copy(a->lo);
    r->hi = bq_copy(a->hi);
    return r;
}

void alg_free(AlgNum *a)
{
    if (!a) return;
    qp_free(a->min_poly);
    bq_free(a->lo);
    bq_free(a->hi);
    free(a);
}

void alg_refine(AlgNum *a, int steps)
{
    if (!a || bq_cmp(a->lo, a->hi) == 0) return;
    BigRat *two = bq_from_i64(2, 1);
    for (int s = 0; s < steps; s++)
    {
        BigRat *sum = bq_add(a->lo, a->hi);
        bool ok = false;
        BigRat *mid = bq_div(sum, two, &ok);
        bq_free(sum);

        BigRat *vmid = qp_eval_rat(a->min_poly, mid);
        if (bq_is_zero(vmid))
        {
            bq_free(vmid);
            bq_free(a->lo); bq_free(a->hi);
            a->lo = bq_copy(mid);
            a->hi = mid;
            break;
        }
        bq_free(vmid);

        if (qp_sturm_count(a->min_poly, a->lo, mid) == 1)
        {
            bq_free(a->hi);
            a->hi = mid;
        }
        else
        {
            bq_free(a->lo);
            a->lo = mid;
        }
    }
    bq_free(two);
}

double alg_to_double(const AlgNum *a)
{
    AlgNum *tmp = alg_copy(a);
    alg_refine(tmp, 56);
    double res = 0.5 * (bq_to_double(tmp->lo) + bq_to_double(tmp->hi));
    alg_free(tmp);
    return res;
}

char *alg_to_str(const AlgNum *a)
{
    if (!a) return strdup("0");
    if (bq_cmp(a->lo, a->hi) == 0 || a->min_poly->deg == 1)
    {
        if (a->min_poly->deg == 1)
        {
            bool ok = false;
            BigRat *neg_c0 = bq_neg(a->min_poly->coeffs[0]);
            BigRat *root = bq_div(neg_c0, a->min_poly->coeffs[1], &ok);
            bq_free(neg_c0);
            char *s = bq_to_str(root);
            bq_free(root);
            return s;
        }
        return bq_to_str(a->lo);
    }
    char *ps = qp_to_str(a->min_poly, "x");
    char *ls = bq_to_str(a->lo);
    char *hs = bq_to_str(a->hi);
    size_t len = strlen(ps) + strlen(ls) + strlen(hs) + 32;
    char *out = (char *) malloc(len);
    snprintf(out, len, "Root(%s, [%s, %s])", ps, ls, hs);
    free(ps); free(ls); free(hs);
    return out;
}

bool alg_is_zero(const AlgNum *a)
{
    BigRat *z = bq_from_i64(0, 1);
    BigRat *v = qp_eval_rat(a->min_poly, z);
    bool at_zero = bq_is_zero(v) && (bq_cmp(a->lo, z) <= 0 && bq_cmp(a->hi, z) >= 0);
    bq_free(z); bq_free(v);
    return at_zero && (bq_cmp(a->lo, a->hi) == 0 || qp_sturm_count(a->min_poly, a->lo, a->hi) == 1);
}

int alg_cmp(const AlgNum *a, const AlgNum *b)
{
    AlgNum *ac = alg_copy(a);
    AlgNum *bc = alg_copy(b);
    for (int iter = 0; iter < 128; iter++)
    {
        if (bq_cmp(ac->hi, bc->lo) < 0) { alg_free(ac); alg_free(bc); return -1; }
        if (bq_cmp(ac->lo, bc->hi) > 0) { alg_free(ac); alg_free(bc); return 1; }
        if (bq_cmp(ac->lo, ac->hi) == 0 && bq_cmp(bc->lo, bc->hi) == 0 &&
            bq_cmp(ac->lo, bc->lo) == 0)
        {
            alg_free(ac); alg_free(bc); return 0;
        }
        // Check if same minimal polynomial and overlapping isolating intervals
        QPoly *g = qp_gcd(ac->min_poly, bc->min_poly);
        if (g->deg >= 1)
        {
            BigRat *max_lo = (bq_cmp(ac->lo, bc->lo) > 0) ? ac->lo : bc->lo;
            BigRat *min_hi = (bq_cmp(ac->hi, bc->hi) < 0) ? ac->hi : bc->hi;
            if (bq_cmp(max_lo, min_hi) <= 0)
            {
                BigRat *v_lo = qp_eval_rat(g, max_lo);
                int cnt = qp_sturm_count(g, max_lo, min_hi);
                if (cnt == 1 || (bq_is_zero(v_lo) && bq_cmp(max_lo, min_hi) == 0))
                {
                    bq_free(v_lo); qp_free(g);
                    alg_free(ac); alg_free(bc);
                    return 0;
                }
                bq_free(v_lo);
            }
        }
        qp_free(g);
        alg_refine(ac, 4);
        alg_refine(bc, 4);
    }
    alg_free(ac); alg_free(bc);
    return 0;
}

AlgNum *alg_neg(const AlgNum *a)
{
    AlgNum *r = (AlgNum *) malloc(sizeof(AlgNum));
    r->min_poly = qp_neg_arg(a->min_poly);
    r->lo = bq_neg(a->hi);
    r->hi = bq_neg(a->lo);
    return r;
}

static AlgNum *alg_isolate_in_sum(const QPoly *sf, const AlgNum *a_in, const AlgNum *b_in, bool is_mul)
{
    AlgNum *a = alg_copy(a_in);
    AlgNum *b = alg_copy(b_in);

    for (int iter = 0; iter < 64; iter++)
    {
        BigRat *lo = NULL, *hi = NULL;
        if (!is_mul)
        {
            lo = bq_add(a->lo, b->lo);
            hi = bq_add(a->hi, b->hi);
        }
        else
        {
            BigRat *p1 = bq_mul(a->lo, b->lo);
            BigRat *p2 = bq_mul(a->lo, b->hi);
            BigRat *p3 = bq_mul(a->hi, b->lo);
            BigRat *p4 = bq_mul(a->hi, b->hi);
            lo = bq_copy(p1); hi = bq_copy(p1);
            BigRat *arr[3] = {p2, p3, p4};
            for (int k = 0; k < 3; k++)
            {
                if (bq_cmp(arr[k], lo) < 0) { bq_free(lo); lo = bq_copy(arr[k]); }
                if (bq_cmp(arr[k], hi) > 0) { bq_free(hi); hi = bq_copy(arr[k]); }
            }
            bq_free(p1); bq_free(p2); bq_free(p3); bq_free(p4);
        }

        // Handle exact endpoint root
        BigRat *v_lo = qp_eval_rat(sf, lo);
        if (bq_is_zero(v_lo) && bq_cmp(lo, hi) == 0)
        {
            bq_free(v_lo); bq_free(hi);
            AlgNum *exact = alg_from_rat(lo);
            bq_free(lo); alg_free(a); alg_free(b);
            return exact;
        }
        bq_free(v_lo);

        // Nudge lo slightly left if root sits right on lo so (lo, hi] counts it
        BigRat *eps = bq_from_i64(1, 1000000);
        BigRat *n_lo = bq_sub(lo, eps);
        bq_free(eps);

        int cnt = qp_sturm_count(sf, n_lo, hi);
        if (cnt == 1)
        {
            AlgNum *res = (AlgNum *) malloc(sizeof(AlgNum));
            res->min_poly = qp_copy(sf);
            res->lo = n_lo;
            res->hi = hi;
            bq_free(lo);
            alg_refine(res, 16);
            alg_free(a); alg_free(b);
            return res;
        }
        bq_free(n_lo); bq_free(lo); bq_free(hi);
        alg_refine(a, 4);
        alg_refine(b, 4);
    }

    alg_free(a); alg_free(b);
    BigRat *zfallback = bq_from_i64(0, 1);
    AlgNum *fallback = alg_from_rat(zfallback);
    bq_free(zfallback);
    return fallback;
}

AlgNum *alg_add(const AlgNum *a, const AlgNum *b)
{
    QPoly *sf = qp_resultant_sum(a->min_poly, b->min_poly);
    AlgNum *res = alg_isolate_in_sum(sf, a, b, false);
    qp_free(sf);
    return res;
}

AlgNum *alg_sub(const AlgNum *a, const AlgNum *b)
{
    AlgNum *nb = alg_neg(b);
    AlgNum *res = alg_add(a, nb);
    alg_free(nb);
    return res;
}

AlgNum *alg_mul(const AlgNum *a, const AlgNum *b)
{
    QPoly *sf = qp_resultant_mul(a->min_poly, b->min_poly);
    AlgNum *res = alg_isolate_in_sum(sf, a, b, true);
    qp_free(sf);
    return res;
}

AlgNum *alg_inv(const AlgNum *a, bool *ok)
{
    if (alg_is_zero(a))
    {
        if (ok) *ok = false;
        return NULL;
    }
    AlgNum *ac = alg_copy(a);
    BigRat *zero = bq_from_i64(0, 1);
    while (bq_cmp(ac->lo, zero) <= 0 && bq_cmp(ac->hi, zero) >= 0)
    {
        alg_refine(ac, 4);
    }
    bq_free(zero);

    QPoly *rec = qp_reciprocal(ac->min_poly);
    BigRat *one = bq_from_i64(1, 1);
    bool dummy = false;
    BigRat *r1 = bq_div(one, ac->hi, &dummy);
    BigRat *r2 = bq_div(one, ac->lo, &dummy);
    bq_free(one);

    BigRat *lo = (bq_cmp(r1, r2) < 0) ? r1 : r2;
    BigRat *hi = (bq_cmp(r1, r2) < 0) ? r2 : r1;
    AlgNum *res = alg_from_poly_interval(rec, lo, hi, ok);
    qp_free(rec); bq_free(r1); bq_free(r2); alg_free(ac);
    return res;
}

AlgNum *alg_div(const AlgNum *a, const AlgNum *b, bool *ok)
{
    AlgNum *inv_b = alg_inv(b, ok);
    if (!inv_b) return NULL;
    AlgNum *res = alg_mul(a, inv_b);
    alg_free(inv_b);
    if (ok) *ok = true;
    return res;
}

// ============================================================================
// 5. Exact Complex (C) & Quaternion (H)
// ============================================================================

ExactComplex *cx_new(const BigRat *re, const BigRat *im)
{
    ExactComplex *c = (ExactComplex *) malloc(sizeof(ExactComplex));
    c->re = re ? bq_copy(re) : bq_from_i64(0, 1);
    c->im = im ? bq_copy(im) : bq_from_i64(0, 1);
    return c;
}

ExactComplex *cx_copy(const ExactComplex *c) { return cx_new(c->re, c->im); }

void cx_free(ExactComplex *c)
{
    if (!c) return;
    bq_free(c->re); bq_free(c->im);
    free(c);
}

ExactComplex *cx_add(const ExactComplex *a, const ExactComplex *b)
{
    BigRat *re = bq_add(a->re, b->re);
    BigRat *im = bq_add(a->im, b->im);
    ExactComplex *r = cx_new(re, im);
    bq_free(re); bq_free(im);
    return r;
}

ExactComplex *cx_sub(const ExactComplex *a, const ExactComplex *b)
{
    BigRat *re = bq_sub(a->re, b->re);
    BigRat *im = bq_sub(a->im, b->im);
    ExactComplex *r = cx_new(re, im);
    bq_free(re); bq_free(im);
    return r;
}

ExactComplex *cx_mul(const ExactComplex *a, const ExactComplex *b)
{
    BigRat *ac = bq_mul(a->re, b->re);
    BigRat *bd = bq_mul(a->im, b->im);
    BigRat *ad = bq_mul(a->re, b->im);
    BigRat *bc = bq_mul(a->im, b->re);
    BigRat *re = bq_sub(ac, bd);
    BigRat *im = bq_add(ad, bc);
    ExactComplex *r = cx_new(re, im);
    bq_free(ac); bq_free(bd); bq_free(ad); bq_free(bc); bq_free(re); bq_free(im);
    return r;
}

ExactComplex *cx_conj(const ExactComplex *a)
{
    BigRat *ni = bq_neg(a->im);
    ExactComplex *r = cx_new(a->re, ni);
    bq_free(ni);
    return r;
}

BigRat *cx_norm2(const ExactComplex *a)
{
    BigRat *r2 = bq_mul(a->re, a->re);
    BigRat *i2 = bq_mul(a->im, a->im);
    BigRat *s = bq_add(r2, i2);
    bq_free(r2); bq_free(i2);
    return s;
}

ExactComplex *cx_div(const ExactComplex *a, const ExactComplex *b, bool *ok)
{
    BigRat *n2 = cx_norm2(b);
    if (bq_is_zero(n2)) { bq_free(n2); if (ok) *ok = false; return NULL; }
    ExactComplex *bc = cx_conj(b);
    ExactComplex *num = cx_mul(a, bc);
    bool dummy = false;
    BigRat *re = bq_div(num->re, n2, &dummy);
    BigRat *im = bq_div(num->im, n2, &dummy);
    ExactComplex *r = cx_new(re, im);
    bq_free(n2); cx_free(bc); cx_free(num); bq_free(re); bq_free(im);
    if (ok) *ok = true;
    return r;
}

char *cx_to_str(const ExactComplex *a)
{
    char *rs = bq_to_str(a->re);
    char *is = bq_to_str(a->im);
    if (bq_is_zero(a->im)) { free(is); return rs; }
    size_t len = strlen(rs) + strlen(is) + 16;
    char *out = (char *) malloc(len);
    if (bq_is_zero(a->re)) snprintf(out, len, "%s*i", is);
    else if (is[0] == '-') snprintf(out, len, "%s - %s*i", rs, is + 1);
    else snprintf(out, len, "%s + %s*i", rs, is);
    free(rs); free(is);
    return out;
}

ExactQuaternion *qt_new(const BigRat *w, const BigRat *x, const BigRat *y, const BigRat *z)
{
    ExactQuaternion *q = (ExactQuaternion *) malloc(sizeof(ExactQuaternion));
    q->w = w ? bq_copy(w) : bq_from_i64(0, 1);
    q->x = x ? bq_copy(x) : bq_from_i64(0, 1);
    q->y = y ? bq_copy(y) : bq_from_i64(0, 1);
    q->z = z ? bq_copy(z) : bq_from_i64(0, 1);
    return q;
}

ExactQuaternion *qt_copy(const ExactQuaternion *q) { return qt_new(q->w, q->x, q->y, q->z); }

void qt_free(ExactQuaternion *q)
{
    if (!q) return;
    bq_free(q->w); bq_free(q->x); bq_free(q->y); bq_free(q->z);
    free(q);
}

ExactQuaternion *qt_add(const ExactQuaternion *a, const ExactQuaternion *b)
{
    BigRat *w = bq_add(a->w, b->w), *x = bq_add(a->x, b->x), *y = bq_add(a->y, b->y), *z = bq_add(a->z, b->z);
    ExactQuaternion *r = qt_new(w, x, y, z);
    bq_free(w); bq_free(x); bq_free(y); bq_free(z);
    return r;
}

ExactQuaternion *qt_sub(const ExactQuaternion *a, const ExactQuaternion *b)
{
    BigRat *w = bq_sub(a->w, b->w), *x = bq_sub(a->x, b->x), *y = bq_sub(a->y, b->y), *z = bq_sub(a->z, b->z);
    ExactQuaternion *r = qt_new(w, x, y, z);
    bq_free(w); bq_free(x); bq_free(y); bq_free(z);
    return r;
}

ExactQuaternion *qt_mul(const ExactQuaternion *a, const ExactQuaternion *b)
{
    // Non-commutative Hamilton product
    BigRat *t1, *t2, *t3, *t4, *s1, *s2;
    // w = aw*bw - ax*bx - ay*by - az*bz
    t1 = bq_mul(a->w, b->w); t2 = bq_mul(a->x, b->x);
    t3 = bq_mul(a->y, b->y); t4 = bq_mul(a->z, b->z);
    s1 = bq_sub(t1, t2); s2 = bq_add(t3, t4);
    BigRat *w = bq_sub(s1, s2);
    bq_free(t1); bq_free(t2); bq_free(t3); bq_free(t4); bq_free(s1); bq_free(s2);

    // x = aw*bx + ax*bw + ay*bz - az*by
    t1 = bq_mul(a->w, b->x); t2 = bq_mul(a->x, b->w);
    t3 = bq_mul(a->y, b->z); t4 = bq_mul(a->z, b->y);
    s1 = bq_add(t1, t2); s2 = bq_sub(t3, t4);
    BigRat *x = bq_add(s1, s2);
    bq_free(t1); bq_free(t2); bq_free(t3); bq_free(t4); bq_free(s1); bq_free(s2);

    // y = aw*by - ax*bz + ay*bw + az*bx
    t1 = bq_mul(a->w, b->y); t2 = bq_mul(a->x, b->z);
    t3 = bq_mul(a->y, b->w); t4 = bq_mul(a->z, b->x);
    s1 = bq_sub(t1, t2); s2 = bq_add(t3, t4);
    BigRat *y = bq_add(s1, s2);
    bq_free(t1); bq_free(t2); bq_free(t3); bq_free(t4); bq_free(s1); bq_free(s2);

    // z = aw*bz + ax*by - ay*bx + az*bw
    t1 = bq_mul(a->w, b->z); t2 = bq_mul(a->x, b->y);
    t3 = bq_mul(a->y, b->x); t4 = bq_mul(a->z, b->w);
    s1 = bq_add(t1, t2); s2 = bq_sub(t4, t3);
    BigRat *z = bq_add(s1, s2);
    bq_free(t1); bq_free(t2); bq_free(t3); bq_free(t4); bq_free(s1); bq_free(s2);

    ExactQuaternion *r = qt_new(w, x, y, z);
    bq_free(w); bq_free(x); bq_free(y); bq_free(z);
    return r;
}

ExactQuaternion *qt_conj(const ExactQuaternion *a)
{
    BigRat *nx = bq_neg(a->x), *ny = bq_neg(a->y), *nz = bq_neg(a->z);
    ExactQuaternion *r = qt_new(a->w, nx, ny, nz);
    bq_free(nx); bq_free(ny); bq_free(nz);
    return r;
}

BigRat *qt_norm2(const ExactQuaternion *a)
{
    BigRat *w2 = bq_mul(a->w, a->w), *x2 = bq_mul(a->x, a->x);
    BigRat *y2 = bq_mul(a->y, a->y), *z2 = bq_mul(a->z, a->z);
    BigRat *s1 = bq_add(w2, x2), *s2 = bq_add(y2, z2);
    BigRat *tot = bq_add(s1, s2);
    bq_free(w2); bq_free(x2); bq_free(y2); bq_free(z2); bq_free(s1); bq_free(s2);
    return tot;
}

ExactQuaternion *qt_inv(const ExactQuaternion *a, bool *ok)
{
    BigRat *n2 = qt_norm2(a);
    if (bq_is_zero(n2)) { bq_free(n2); if (ok) *ok = false; return NULL; }
    ExactQuaternion *c = qt_conj(a);
    bool dummy = false;
    BigRat *w = bq_div(c->w, n2, &dummy), *x = bq_div(c->x, n2, &dummy);
    BigRat *y = bq_div(c->y, n2, &dummy), *z = bq_div(c->z, n2, &dummy);
    ExactQuaternion *r = qt_new(w, x, y, z);
    bq_free(n2); qt_free(c); bq_free(w); bq_free(x); bq_free(y); bq_free(z);
    if (ok) *ok = true;
    return r;
}

ExactQuaternion *qt_div(const ExactQuaternion *a, const ExactQuaternion *b, bool *ok)
{
    ExactQuaternion *ib = qt_inv(b, ok);
    if (!ib) return NULL;
    ExactQuaternion *r = qt_mul(a, ib);
    qt_free(ib);
    return r;
}

char *qt_to_str(const ExactQuaternion *a)
{
    char *ws = bq_to_str(a->w), *xs = bq_to_str(a->x), *ys = bq_to_str(a->y), *zs = bq_to_str(a->z);
    size_t len = strlen(ws) + strlen(xs) + strlen(ys) + strlen(zs) + 32;
    char *out = (char *) malloc(len);
    snprintf(out, len, "(%s) + (%s)*i + (%s)*j + (%s)*k", ws, xs, ys, zs);
    free(ws); free(xs); free(ys); free(zs);
    return out;
}

// ============================================================================
// 6. Finite Fields: F_p and F_{p^n}
// ============================================================================

static BigInt *bi_mod_pos(const BigInt *a, const BigInt *p)
{
    BigInt *r = bi_mod(a, p);
    if (r->sign < 0)
    {
        BigInt *nr = bi_add(r, p);
        bi_free(r);
        return nr;
    }
    return r;
}

FpElem *fp_new(const BigInt *val, const BigInt *p)
{
    FpElem *e = (FpElem *) malloc(sizeof(FpElem));
    e->p = bi_abs(p);
    e->val = bi_mod_pos(val, e->p);
    return e;
}

FpElem *fp_copy(const FpElem *a) { return fp_new(a->val, a->p); }

void fp_free(FpElem *a)
{
    if (!a) return;
    bi_free(a->val); bi_free(a->p);
    free(a);
}

FpElem *fp_add(const FpElem *a, const FpElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0) { if (ok) *ok = false; return NULL; }
    BigInt *s = bi_add(a->val, b->val);
    FpElem *r = fp_new(s, a->p);
    bi_free(s);
    if (ok) *ok = true;
    return r;
}

FpElem *fp_sub(const FpElem *a, const FpElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0) { if (ok) *ok = false; return NULL; }
    BigInt *d = bi_sub(a->val, b->val);
    FpElem *r = fp_new(d, a->p);
    bi_free(d);
    if (ok) *ok = true;
    return r;
}

FpElem *fp_mul(const FpElem *a, const FpElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0) { if (ok) *ok = false; return NULL; }
    BigInt *m = bi_mul(a->val, b->val);
    FpElem *r = fp_new(m, a->p);
    bi_free(m);
    if (ok) *ok = true;
    return r;
}

FpElem *fp_inv(const FpElem *a, bool *ok)
{
    BigInt *inv = bi_modinv(a->val, a->p, ok);
    if (ok && !*ok) { bi_free(inv); return NULL; }
    FpElem *r = fp_new(inv, a->p);
    bi_free(inv);
    return r;
}

FpElem *fp_div(const FpElem *a, const FpElem *b, bool *ok)
{
    FpElem *ib = fp_inv(b, ok);
    if (!ib) return NULL;
    FpElem *r = fp_mul(a, ib, ok);
    fp_free(ib);
    return r;
}

FpElem *fp_pow(const FpElem *a, const BigInt *e)
{
    BigInt *v = bi_modpow(a->val, e, a->p);
    FpElem *r = fp_new(v, a->p);
    bi_free(v);
    return r;
}

char *fp_to_str(const FpElem *a)
{
    char *vs = bi_to_str(a->val), *ps = bi_to_str(a->p);
    size_t len = strlen(vs) + strlen(ps) + 16;
    char *out = (char *) malloc(len);
    snprintf(out, len, "%s (mod %s)", vs, ps);
    free(vs); free(ps);
    return out;
}

// Polynomial helpers over F_p for F_{p^n}
static size_t fppoly_trim(BigInt **c, size_t len)
{
    while (len > 1 && bi_is_zero(c[len - 1])) len--;
    return len;
}

static void fppoly_divmod(const BigInt *p, BigInt *const *a, size_t alen, BigInt *const *b, size_t blen,
                          BigInt ***q_out, size_t *qlen_out, BigInt ***r_out, size_t *rlen_out)
{
    size_t bt = fppoly_trim((BigInt **)b, blen);
    BigInt **rem = (BigInt **) malloc(alen * sizeof(BigInt *));
    for (size_t i = 0; i < alen; i++) rem[i] = bi_mod_pos(a[i], p);
    size_t rlen = fppoly_trim(rem, alen);

    if (rlen < bt || (rlen == 1 && bi_is_zero(rem[0])))
    {
        if (q_out) { *q_out = (BigInt **) malloc(sizeof(BigInt *)); (*q_out)[0] = bi_new(); *qlen_out = 1; }
        if (r_out) { *r_out = rem; *rlen_out = rlen; }
        else { for (size_t i = 0; i < alen; i++) bi_free(rem[i]); free(rem); }
        return;
    }

    size_t qlen = rlen - bt + 1;
    BigInt **q = (BigInt **) malloc(qlen * sizeof(BigInt *));
    for (size_t i = 0; i < qlen; i++) q[i] = bi_new();

    bool ok = false;
    BigInt *lc_inv = bi_modinv(b[bt - 1], p, &ok);

    while (rlen >= bt && !(rlen == 1 && bi_is_zero(rem[0])))
    {
        size_t shift = rlen - bt;
        BigInt *tmp = bi_mul(rem[rlen - 1], lc_inv);
        BigInt *fac = bi_mod_pos(tmp, p);
        bi_free(tmp);
        bi_free(q[shift]);
        q[shift] = bi_copy(fac);

        for (size_t i = 0; i < bt; i++)
        {
            BigInt *prod = bi_mul(fac, b[i]);
            BigInt *diff = bi_sub(rem[i + shift], prod);
            BigInt *nr = bi_mod_pos(diff, p);
            bi_free(prod); bi_free(diff);
            bi_free(rem[i + shift]);
            rem[i + shift] = nr;
        }
        bi_free(fac);
        rlen = fppoly_trim(rem, rlen);
    }
    bi_free(lc_inv);
    for (size_t i = rlen; i < alen; i++) { bi_free(rem[i]); rem[i] = NULL; }

    if (q_out) { *q_out = q; *qlen_out = fppoly_trim(q, qlen); }
    else { for (size_t i = 0; i < qlen; i++) bi_free(q[i]); free(q); }
    if (r_out) { *r_out = rem; *rlen_out = rlen; }
    else { for (size_t i = 0; i < rlen; i++) bi_free(rem[i]); free(rem); }
}

FpnElem *fpn_new(const BigInt *p, BigInt **coeffs, size_t len, BigInt **mod_poly, size_t mod_len)
{
    FpnElem *e = (FpnElem *) calloc(1, sizeof(FpnElem));
    e->p = bi_abs(p);
    e->mod_len = mod_len;
    e->mod_poly = (BigInt **) malloc(mod_len * sizeof(BigInt *));
    for (size_t i = 0; i < mod_len; i++) e->mod_poly[i] = bi_mod_pos(mod_poly[i], e->p);

    BigInt **rem = NULL;
    size_t rlen = 0;
    fppoly_divmod(e->p, coeffs, len, e->mod_poly, mod_len, NULL, NULL, &rem, &rlen);

    size_t n = mod_len > 1 ? mod_len - 1 : 1;
    e->len = n;
    e->coeffs = (BigInt **) malloc(n * sizeof(BigInt *));
    for (size_t i = 0; i < n; i++)
    {
        e->coeffs[i] = (i < rlen) ? bi_copy(rem[i]) : bi_new();
    }
    for (size_t i = 0; i < rlen; i++) bi_free(rem[i]);
    free(rem);
    return e;
}

FpnElem *fpn_copy(const FpnElem *a)
{
    return fpn_new(a->p, a->coeffs, a->len, a->mod_poly, a->mod_len);
}

void fpn_free(FpnElem *a)
{
    if (!a) return;
    bi_free(a->p);
    for (size_t i = 0; i < a->len; i++) bi_free(a->coeffs[i]);
    for (size_t i = 0; i < a->mod_len; i++) bi_free(a->mod_poly[i]);
    free(a->coeffs); free(a->mod_poly);
    free(a);
}

FpnElem *fpn_add(const FpnElem *a, const FpnElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0 || a->mod_len != b->mod_len) { if (ok) *ok = false; return NULL; }
    BigInt **c = (BigInt **) malloc(a->len * sizeof(BigInt *));
    for (size_t i = 0; i < a->len; i++) c[i] = bi_add(a->coeffs[i], b->coeffs[i]);
    FpnElem *r = fpn_new(a->p, c, a->len, a->mod_poly, a->mod_len);
    for (size_t i = 0; i < a->len; i++) bi_free(c[i]);
    free(c);
    if (ok) *ok = true;
    return r;
}

FpnElem *fpn_sub(const FpnElem *a, const FpnElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0 || a->mod_len != b->mod_len) { if (ok) *ok = false; return NULL; }
    BigInt **c = (BigInt **) malloc(a->len * sizeof(BigInt *));
    for (size_t i = 0; i < a->len; i++) c[i] = bi_sub(a->coeffs[i], b->coeffs[i]);
    FpnElem *r = fpn_new(a->p, c, a->len, a->mod_poly, a->mod_len);
    for (size_t i = 0; i < a->len; i++) bi_free(c[i]);
    free(c);
    if (ok) *ok = true;
    return r;
}

FpnElem *fpn_mul(const FpnElem *a, const FpnElem *b, bool *ok)
{
    if (bi_cmp(a->p, b->p) != 0 || a->mod_len != b->mod_len) { if (ok) *ok = false; return NULL; }
    size_t plen = a->len + b->len;
    BigInt **c = (BigInt **) malloc(plen * sizeof(BigInt *));
    for (size_t i = 0; i < plen; i++) c[i] = bi_new();
    for (size_t i = 0; i < a->len; i++)
    {
        for (size_t j = 0; j < b->len; j++)
        {
            BigInt *m = bi_mul(a->coeffs[i], b->coeffs[j]);
            BigInt *s = bi_add(c[i + j], m);
            bi_free(m); bi_free(c[i + j]);
            c[i + j] = s;
        }
    }
    FpnElem *r = fpn_new(a->p, c, plen, a->mod_poly, a->mod_len);
    for (size_t i = 0; i < plen; i++) bi_free(c[i]);
    free(c);
    if (ok) *ok = true;
    return r;
}

static void fppoly_mul_raw(const BigInt *p, BigInt *const *a, size_t alen, BigInt *const *b, size_t blen,
                           BigInt ***out, size_t *out_len)
{
    size_t n = alen + blen;
    BigInt **c = (BigInt **) malloc(n * sizeof(BigInt *));
    for (size_t i = 0; i < n; i++) c[i] = bi_new();
    for (size_t i = 0; i < alen; i++)
    {
        for (size_t j = 0; j < blen; j++)
        {
            BigInt *m = bi_mul(a[i], b[j]);
            BigInt *s = bi_add(c[i + j], m);
            BigInt *nr = bi_mod_pos(s, p);
            bi_free(m); bi_free(s); bi_free(c[i + j]);
            c[i + j] = nr;
        }
    }
    size_t t = fppoly_trim(c, n);
    for (size_t i = t; i < n; i++) bi_free(c[i]);
    *out = c; *out_len = t;
}

static void fppoly_sub_raw(const BigInt *p, BigInt *const *a, size_t alen, BigInt *const *b, size_t blen,
                           BigInt ***out, size_t *out_len)
{
    size_t n = (alen > blen) ? alen : blen;
    BigInt **c = (BigInt **) malloc(n * sizeof(BigInt *));
    for (size_t i = 0; i < n; i++)
    {
        BigInt *av = (i < alen) ? a[i] : NULL;
        BigInt *bv = (i < blen) ? b[i] : NULL;
        BigInt *d = av ? (bv ? bi_sub(av, bv) : bi_copy(av)) : bi_neg(bv);
        c[i] = bi_mod_pos(d, p);
        bi_free(d);
    }
    size_t t = fppoly_trim(c, n);
    for (size_t i = t; i < n; i++) bi_free(c[i]);
    *out = c; *out_len = t;
}

FpnElem *fpn_inv(const FpnElem *a, bool *ok)
{
    // Extended Euclidean Algorithm in F_p[x]
    size_t r0_len = a->mod_len, r1_len = fppoly_trim(a->coeffs, a->len);
    if (r1_len == 1 && bi_is_zero(a->coeffs[0])) { if (ok) *ok = false; return NULL; }

    BigInt **r0 = (BigInt **) malloc(r0_len * sizeof(BigInt *));
    for (size_t i = 0; i < r0_len; i++) r0[i] = bi_copy(a->mod_poly[i]);
    BigInt **r1 = (BigInt **) malloc(r1_len * sizeof(BigInt *));
    for (size_t i = 0; i < r1_len; i++) r1[i] = bi_copy(a->coeffs[i]);

    BigInt **t0 = (BigInt **) malloc(sizeof(BigInt *)); t0[0] = bi_new(); size_t t0_len = 1;
    BigInt **t1 = (BigInt **) malloc(sizeof(BigInt *)); t1[0] = bi_from_i64(1); size_t t1_len = 1;

    while (!(r1_len == 1 && bi_is_zero(r1[0])))
    {
        BigInt **q = NULL, **rem = NULL;
        size_t qlen = 0, remlen = 0;
        fppoly_divmod(a->p, r0, r0_len, r1, r1_len, &q, &qlen, &rem, &remlen);

        for (size_t i = 0; i < r0_len; i++) bi_free(r0[i]);
        free(r0);
        r0 = r1; r0_len = r1_len;
        r1 = rem; r1_len = remlen;

        BigInt **qt = NULL, **nt = NULL;
        size_t qt_len = 0, nt_len = 0;
        fppoly_mul_raw(a->p, q, qlen, t1, t1_len, &qt, &qt_len);
        fppoly_sub_raw(a->p, t0, t0_len, qt, qt_len, &nt, &nt_len);

        for (size_t i = 0; i < qlen; i++) bi_free(q[i]); free(q);
        for (size_t i = 0; i < qt_len; i++) bi_free(qt[i]); free(qt);
        for (size_t i = 0; i < t0_len; i++) bi_free(t0[i]); free(t0);
        t0 = t1; t0_len = t1_len;
        t1 = nt; t1_len = nt_len;
    }

    for (size_t i = 0; i < r1_len; i++) bi_free(r1[i]); free(r1);
    for (size_t i = 0; i < t1_len; i++) bi_free(t1[i]); free(t1);

    if (r0_len != 1 || bi_is_zero(r0[0]))
    {
        for (size_t i = 0; i < r0_len; i++) bi_free(r0[i]); free(r0);
        for (size_t i = 0; i < t0_len; i++) bi_free(t0[i]); free(t0);
        if (ok) *ok = false;
        return NULL;
    }

    bool inv_ok = false;
    BigInt *c_inv = bi_modinv(r0[0], a->p, &inv_ok);
    for (size_t i = 0; i < r0_len; i++) bi_free(r0[i]); free(r0);
    if (!inv_ok)
    {
        bi_free(c_inv);
        for (size_t i = 0; i < t0_len; i++) bi_free(t0[i]); free(t0);
        if (ok) *ok = false;
        return NULL;
    }

    for (size_t i = 0; i < t0_len; i++)
    {
        BigInt *m = bi_mul(t0[i], c_inv);
        bi_free(t0[i]);
        t0[i] = bi_mod_pos(m, a->p);
        bi_free(m);
    }
    bi_free(c_inv);

    FpnElem *res = fpn_new(a->p, t0, t0_len, a->mod_poly, a->mod_len);
    for (size_t i = 0; i < t0_len; i++) bi_free(t0[i]); free(t0);
    if (ok) *ok = true;
    return res;
}

FpnElem *fpn_div(const FpnElem *a, const FpnElem *b, bool *ok)
{
    FpnElem *ib = fpn_inv(b, ok);
    if (!ib) return NULL;
    FpnElem *r = fpn_mul(a, ib, ok);
    fpn_free(ib);
    return r;
}

char *fpn_to_str(const FpnElem *a, const char *var)
{
    if (!var) var = "a";
    size_t cap = a->len * 32 + 32;
    char *out = (char *) malloc(cap);
    out[0] = '\0';
    bool first = true;
    for (size_t i = 0; i < a->len; i++)
    {
        if (bi_is_zero(a->coeffs[i])) continue;
        char *cs = bi_to_str(a->coeffs[i]);
        char term[128];
        if (i == 0) snprintf(term, sizeof(term), "%s", cs);
        else if (i == 1) snprintf(term, sizeof(term), "%s*%s", cs, var);
        else snprintf(term, sizeof(term), "%s*%s^%zu", cs, var, i);
        free(cs);
        if (!first) strcat(out, " + ");
        strcat(out, term);
        first = false;
    }
    if (first) strcpy(out, "0");
    return out;
}

// ============================================================================
// 7. Formal Power Series K[[x]]
// ============================================================================

PowerSeries *ps_zero(size_t order)
{
    if (order == 0) order = 1;
    PowerSeries *s = (PowerSeries *) malloc(sizeof(PowerSeries));
    s->order = order;
    s->coeffs = (BigRat **) malloc(order * sizeof(BigRat *));
    for (size_t i = 0; i < order; i++) s->coeffs[i] = bq_from_i64(0, 1);
    return s;
}

PowerSeries *ps_from_rat(const BigRat *c, size_t order)
{
    PowerSeries *s = ps_zero(order);
    bq_free(s->coeffs[0]);
    s->coeffs[0] = bq_copy(c);
    return s;
}

PowerSeries *ps_var(size_t order)
{
    PowerSeries *s = ps_zero(order);
    if (order > 1)
    {
        bq_free(s->coeffs[1]);
        s->coeffs[1] = bq_from_i64(1, 1);
    }
    return s;
}

PowerSeries *ps_copy(const PowerSeries *s)
{
    PowerSeries *c = ps_zero(s->order);
    for (size_t i = 0; i < s->order; i++)
    {
        bq_free(c->coeffs[i]);
        c->coeffs[i] = bq_copy(s->coeffs[i]);
    }
    return c;
}

void ps_free(PowerSeries *s)
{
    if (!s) return;
    for (size_t i = 0; i < s->order; i++) bq_free(s->coeffs[i]);
    free(s->coeffs);
    free(s);
}

PowerSeries *ps_add(const PowerSeries *a, const PowerSeries *b)
{
    size_t ord = (a->order < b->order) ? a->order : b->order;
    PowerSeries *r = ps_zero(ord);
    for (size_t i = 0; i < ord; i++)
    {
        bq_free(r->coeffs[i]);
        r->coeffs[i] = bq_add(a->coeffs[i], b->coeffs[i]);
    }
    return r;
}

PowerSeries *ps_sub(const PowerSeries *a, const PowerSeries *b)
{
    size_t ord = (a->order < b->order) ? a->order : b->order;
    PowerSeries *r = ps_zero(ord);
    for (size_t i = 0; i < ord; i++)
    {
        bq_free(r->coeffs[i]);
        r->coeffs[i] = bq_sub(a->coeffs[i], b->coeffs[i]);
    }
    return r;
}

PowerSeries *ps_mul(const PowerSeries *a, const PowerSeries *b)
{
    size_t ord = (a->order < b->order) ? a->order : b->order;
    PowerSeries *r = ps_zero(ord);
    for (size_t i = 0; i < ord; i++)
    {
        if (bq_is_zero(a->coeffs[i])) continue;
        for (size_t j = 0; i + j < ord; j++)
        {
            if (bq_is_zero(b->coeffs[j])) continue;
            BigRat *p = bq_mul(a->coeffs[i], b->coeffs[j]);
            BigRat *s = bq_add(r->coeffs[i + j], p);
            bq_free(p); bq_free(r->coeffs[i + j]);
            r->coeffs[i + j] = s;
        }
    }
    return r;
}

PowerSeries *ps_inv(const PowerSeries *a, bool *ok)
{
    if (bq_is_zero(a->coeffs[0])) { if (ok) *ok = false; return NULL; }
    PowerSeries *r = ps_zero(a->order);
    BigRat *one = bq_from_i64(1, 1);
    bool dummy = false;
    bq_free(r->coeffs[0]);
    r->coeffs[0] = bq_div(one, a->coeffs[0], &dummy);
    bq_free(one);

    for (size_t k = 1; k < a->order; k++)
    {
        BigRat *acc = bq_from_i64(0, 1);
        for (size_t j = 1; j <= k; j++)
        {
            BigRat *p = bq_mul(a->coeffs[j], r->coeffs[k - j]);
            BigRat *s = bq_add(acc, p);
            bq_free(p); bq_free(acc);
            acc = s;
        }
        BigRat *neg_acc = bq_neg(acc);
        bq_free(acc);
        bq_free(r->coeffs[k]);
        r->coeffs[k] = bq_div(neg_acc, a->coeffs[0], &dummy);
        bq_free(neg_acc);
    }
    if (ok) *ok = true;
    return r;
}

PowerSeries *ps_div(const PowerSeries *a, const PowerSeries *b, bool *ok)
{
    PowerSeries *ib = ps_inv(b, ok);
    if (!ib) return NULL;
    PowerSeries *r = ps_mul(a, ib);
    ps_free(ib);
    return r;
}

PowerSeries *ps_deriv(const PowerSeries *a)
{
    size_t ord = a->order > 1 ? a->order - 1 : 1;
    PowerSeries *r = ps_zero(ord);
    for (size_t i = 1; i < a->order; i++)
    {
        BigRat *k = bq_from_i64((int64_t)i, 1);
        bq_free(r->coeffs[i - 1]);
        r->coeffs[i - 1] = bq_mul(k, a->coeffs[i]);
        bq_free(k);
    }
    return r;
}

PowerSeries *ps_integ(const PowerSeries *a)
{
    PowerSeries *r = ps_zero(a->order + 1);
    for (size_t i = 0; i < a->order; i++)
    {
        BigRat *k = bq_from_i64(1, (int64_t)(i + 1));
        bq_free(r->coeffs[i + 1]);
        r->coeffs[i + 1] = bq_mul(k, a->coeffs[i]);
        bq_free(k);
    }
    return r;
}

PowerSeries *ps_exp(size_t order)
{
    PowerSeries *r = ps_zero(order);
    bq_free(r->coeffs[0]);
    r->coeffs[0] = bq_from_i64(1, 1);
    for (size_t i = 1; i < order; i++)
    {
        BigRat *inv_i = bq_from_i64(1, (int64_t)i);
        bq_free(r->coeffs[i]);
        r->coeffs[i] = bq_mul(r->coeffs[i - 1], inv_i);
        bq_free(inv_i);
    }
    return r;
}

PowerSeries *ps_sin(size_t order)
{
    PowerSeries *r = ps_zero(order);
    if (order <= 1) return r;
    BigRat *term = bq_from_i64(1, 1);
    bq_free(r->coeffs[1]); r->coeffs[1] = bq_copy(term);
    for (size_t k = 1; 2 * k + 1 < order; k++)
    {
        int64_t d = (int64_t)(2 * k) * (int64_t)(2 * k + 1);
        BigRat *f = bq_from_i64(-1, d);
        BigRat *nt = bq_mul(term, f);
        bq_free(f); bq_free(term);
        term = nt;
        bq_free(r->coeffs[2 * k + 1]);
        r->coeffs[2 * k + 1] = bq_copy(term);
    }
    bq_free(term);
    return r;
}

PowerSeries *ps_cos(size_t order)
{
    PowerSeries *r = ps_zero(order);
    BigRat *term = bq_from_i64(1, 1);
    bq_free(r->coeffs[0]); r->coeffs[0] = bq_copy(term);
    for (size_t k = 1; 2 * k < order; k++)
    {
        int64_t d = (int64_t)(2 * k - 1) * (int64_t)(2 * k);
        BigRat *f = bq_from_i64(-1, d);
        BigRat *nt = bq_mul(term, f);
        bq_free(f); bq_free(term);
        term = nt;
        bq_free(r->coeffs[2 * k]);
        r->coeffs[2 * k] = bq_copy(term);
    }
    bq_free(term);
    return r;
}

PowerSeries *ps_ln1p(size_t order)
{
    PowerSeries *r = ps_zero(order);
    for (size_t i = 1; i < order; i++)
    {
        int64_t sign = (i % 2 == 1) ? 1 : -1;
        bq_free(r->coeffs[i]);
        r->coeffs[i] = bq_from_i64(sign, (int64_t)i);
    }
    return r;
}

PowerSeries *ps_compose(const PowerSeries *f, const PowerSeries *g, bool *ok)
{
    if (!bq_is_zero(g->coeffs[0])) { if (ok) *ok = false; return NULL; }
    size_t ord = (f->order < g->order) ? f->order : g->order;
    PowerSeries *res = ps_from_rat(f->coeffs[0], ord);
    PowerSeries *g_pow = ps_copy(g);
    g_pow->order = ord;

    for (size_t k = 1; k < ord; k++)
    {
        if (!bq_is_zero(f->coeffs[k]))
        {
            PowerSeries *ck = ps_from_rat(f->coeffs[k], ord);
            PowerSeries *term = ps_mul(ck, g_pow);
            PowerSeries *sum = ps_add(res, term);
            ps_free(ck); ps_free(term); ps_free(res);
            res = sum;
        }
        if (k + 1 < ord)
        {
            PowerSeries *np = ps_mul(g_pow, g);
            ps_free(g_pow);
            g_pow = np;
        }
    }
    ps_free(g_pow);
    if (ok) *ok = true;
    return res;
}

char *ps_to_str(const PowerSeries *s, const char *var)
{
    if (!var) var = "x";
    size_t cap = s->order * 32 + 32;
    char *out = (char *) malloc(cap);
    out[0] = '\0';
    bool first = true;
    for (size_t i = 0; i < s->order; i++)
    {
        if (bq_is_zero(s->coeffs[i])) continue;
        char *cs = bq_to_str(s->coeffs[i]);
        bool neg = (cs[0] == '-');
        const char *ac = neg ? (cs + 1) : cs;
        char term[128];
        if (i == 0)
        {
            snprintf(term, sizeof(term), "%s", ac);
        }
        else if (i == 1)
        {
            if (strcmp(ac, "1") == 0) snprintf(term, sizeof(term), "%s", var);
            else snprintf(term, sizeof(term), "%s*%s", ac, var);
        }
        else
        {
            if (strcmp(ac, "1") == 0) snprintf(term, sizeof(term), "%s^%zu", var, i);
            else snprintf(term, sizeof(term), "%s*%s^%zu", ac, var, i);
        }

        if (strlen(out) + strlen(term) + 32 >= cap) { cap *= 2; out = (char *) realloc(out, cap); }
        if (first) { if (neg) strcat(out, "-"); first = false; }
        else strcat(out, neg ? " - " : " + ");
        strcat(out, term);
        free(cs);
    }
    char tail[64];
    snprintf(tail, sizeof(tail), first ? "0 + O(%s^%zu)" : " + O(%s^%zu)", var, s->order);
    strcat(out, tail);
    return out;
}

// ============================================================================
// 8. Certified Interval / Ball Arithmetic (Directed Rounding)
// ============================================================================

Interval iv_point(double x) { Interval iv = {x, x}; return iv; }
Interval iv_make(double lo, double hi)
{
    Interval iv = {lo < hi ? lo : hi, lo < hi ? hi : lo};
    return iv;
}

Interval iv_add(Interval a, Interval b)
{
    int old = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double lo = a.lo + b.lo;
    fesetround(FE_UPWARD);
    volatile double hi = a.hi + b.hi;
    fesetround(old);
    return iv_make(lo, hi);
}

Interval iv_sub(Interval a, Interval b)
{
    int old = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double lo = a.lo - b.hi;
    fesetround(FE_UPWARD);
    volatile double hi = a.hi - b.lo;
    fesetround(old);
    return iv_make(lo, hi);
}

Interval iv_mul(Interval a, Interval b)
{
    int old = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double d1 = a.lo * b.lo, d2 = a.lo * b.hi, d3 = a.hi * b.lo, d4 = a.hi * b.hi;
    double lo = fmin(fmin(d1, d2), fmin(d3, d4));
    fesetround(FE_UPWARD);
    volatile double u1 = a.lo * b.lo, u2 = a.lo * b.hi, u3 = a.hi * b.lo, u4 = a.hi * b.hi;
    double hi = fmax(fmax(u1, u2), fmax(u3, u4));
    fesetround(old);
    return iv_make(lo, hi);
}

Interval iv_div(Interval a, Interval b, bool *ok)
{
    if (b.lo <= 0.0 && b.hi >= 0.0)
    {
        if (ok) *ok = false;
        return iv_make(-INFINITY, INFINITY);
    }
    if (ok) *ok = true;
    int old = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double inv_lo = 1.0 / b.hi;
    fesetround(FE_UPWARD);
    volatile double inv_hi = 1.0 / b.lo;
    fesetround(old);
    return iv_mul(a, iv_make(inv_lo, inv_hi));
}

Interval iv_pow_int(Interval a, int n)
{
    if (n == 0) return iv_point(1.0);
    if (n < 0)
    {
        bool ok = false;
        Interval inv = iv_div(iv_point(1.0), iv_pow_int(a, -n), &ok);
        return inv;
    }
    Interval res = iv_point(1.0);
    if (n % 2 == 0 && a.lo <= 0.0 && a.hi >= 0.0)
    {
        // Even power spanning zero: lower bound is 0
        Interval p = iv_pow_int(iv_make(0.0, fmax(fabs(a.lo), fabs(a.hi))), n);
        p.lo = 0.0;
        return p;
    }
    for (int i = 0; i < n; i++) res = iv_mul(res, a);
    return res;
}

Interval iv_sqrt(Interval a, bool *ok)
{
    if (a.hi < 0.0) { if (ok) *ok = false; return iv_point(NAN); }
    if (ok) *ok = true;
    double l = a.lo < 0.0 ? 0.0 : a.lo;
    int old = fegetround();
    fesetround(FE_DOWNWARD);
    volatile double lo = sqrt(l);
    fesetround(FE_UPWARD);
    volatile double hi = sqrt(a.hi);
    fesetround(old);
    return iv_make(lo, hi);
}

Interval iv_exp(Interval a)
{
    // Monotonic increasing; widen by 1 ulp for libm safety
    return iv_make(nextafter(exp(a.lo), -INFINITY), nextafter(exp(a.hi), INFINITY));
}

Interval iv_log(Interval a, bool *ok)
{
    if (a.hi <= 0.0 || a.lo <= 0.0) { if (ok) *ok = false; return iv_point(NAN); }
    if (ok) *ok = true;
    return iv_make(nextafter(log(a.lo), -INFINITY), nextafter(log(a.hi), INFINITY));
}

Interval iv_sin(Interval a)
{
    if (a.hi - a.lo >= 2.0 * M_PI) return iv_make(-1.0, 1.0);
    double s1 = sin(a.lo), s2 = sin(a.hi);
    double lo = fmin(s1, s2), hi = fmax(s1, s2);
    // Check critical points pi/2 + 2k*pi and 3pi/2 + 2k*pi
    double k_max = ceil((a.lo - M_PI_2) / (2.0 * M_PI));
    if (M_PI_2 + k_max * 2.0 * M_PI <= a.hi) hi = 1.0;
    double k_min = ceil((a.lo - 1.5 * M_PI) / (2.0 * M_PI));
    if (1.5 * M_PI + k_min * 2.0 * M_PI <= a.hi) lo = -1.0;
    return iv_make(lo == -1.0 ? -1.0 : nextafter(lo, -1.0), hi == 1.0 ? 1.0 : nextafter(hi, 1.0));
}

Interval iv_cos(Interval a)
{
    return iv_sin(iv_add(a, iv_point(M_PI_2)));
}

double iv_mid(Interval a) { return 0.5 * (a.lo + a.hi); }
double iv_rad(Interval a) { return 0.5 * (a.hi - a.lo); }
bool iv_contains(Interval a, double x) { return x >= a.lo && x <= a.hi; }
