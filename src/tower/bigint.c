#define _GNU_SOURCE
#include <tower/tower.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>
#include <math.h>

// ============================================================================
// Arbitrary-Precision Integer (Z) Implementation
// ============================================================================

static void bi_ensure(BigInt *a, size_t cap)
{
    if (a->cap < cap)
    {
        size_t new_cap = a->cap ? a->cap : 4;
        while (new_cap < cap) new_cap *= 2;
        uint32_t *p = (uint32_t *) realloc(a->limbs, new_cap * sizeof(uint32_t));
        if (!p) abort();
        memset(p + a->cap, 0, (new_cap - a->cap) * sizeof(uint32_t));
        a->limbs = p;
        a->cap = new_cap;
    }
}

static void bi_trim(BigInt *a)
{
    while (a->len > 0 && a->limbs[a->len - 1] == 0)
    {
        a->len--;
    }
    if (a->len == 0)
    {
        a->sign = 0;
    }
}

BigInt *bi_new(void)
{
    BigInt *a = (BigInt *) calloc(1, sizeof(BigInt));
    if (!a) abort();
    return a;
}

BigInt *bi_from_u64(uint64_t v)
{
    BigInt *a = bi_new();
    if (v == 0) return a;
    bi_ensure(a, 2);
    a->sign = 1;
    a->limbs[0] = (uint32_t)(v & 0xFFFFFFFFULL);
    a->len = 1;
    if (v >> 32)
    {
        a->limbs[1] = (uint32_t)(v >> 32);
        a->len = 2;
    }
    return a;
}

BigInt *bi_from_i64(int64_t v)
{
    if (v == 0) return bi_new();
    uint64_t mag = (v < 0) ? (uint64_t)(-(v + 1)) + 1ULL : (uint64_t)v;
    BigInt *a = bi_from_u64(mag);
    a->sign = (v < 0) ? -1 : 1;
    return a;
}

BigInt *bi_copy(const BigInt *a)
{
    if (!a) return bi_new();
    BigInt *r = bi_new();
    r->sign = a->sign;
    if (a->len > 0)
    {
        bi_ensure(r, a->len);
        memcpy(r->limbs, a->limbs, a->len * sizeof(uint32_t));
        r->len = a->len;
    }
    return r;
}

void bi_free(BigInt *a)
{
    if (!a) return;
    free(a->limbs);
    free(a);
}

static void bi_mul_u32_add(BigInt *a, uint32_t mul, uint32_t add)
{
    uint64_t carry = add;
    for (size_t i = 0; i < a->len; i++)
    {
        uint64_t prod = (uint64_t)a->limbs[i] * mul + carry;
        a->limbs[i] = (uint32_t)(prod & 0xFFFFFFFFULL);
        carry = prod >> 32;
    }
    if (carry > 0)
    {
        bi_ensure(a, a->len + 1);
        a->limbs[a->len++] = (uint32_t)carry;
    }
    if (a->len > 0 && a->sign == 0) a->sign = 1;
    bi_trim(a);
}

static uint32_t bi_divmod_u32(BigInt *a, uint32_t d)
{
    uint64_t rem = 0;
    for (size_t i = a->len; i-- > 0;)
    {
        uint64_t cur = (rem << 32) | a->limbs[i];
        a->limbs[i] = (uint32_t)(cur / d);
        rem = cur % d;
    }
    bi_trim(a);
    return (uint32_t)rem;
}

BigInt *bi_from_str(const char *s)
{
    if (!s || !*s) return bi_new();
    int sign = 1;
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '-') { sign = -1; s++; }
    else if (*s == '+') { s++; }

    BigInt *a = bi_new();
    while (*s && isdigit((unsigned char)*s))
    {
        bi_mul_u32_add(a, 10, (uint32_t)(*s - '0'));
        s++;
    }
    if (!bi_is_zero(a)) a->sign = sign;
    return a;
}

bool bi_is_zero(const BigInt *a)
{
    return !a || a->sign == 0 || a->len == 0;
}

bool bi_is_one(const BigInt *a)
{
    return a && a->sign == 1 && a->len == 1 && a->limbs[0] == 1;
}

int bi_cmp_abs(const BigInt *a, const BigInt *b)
{
    size_t alen = a ? a->len : 0;
    size_t blen = b ? b->len : 0;
    if (alen != blen) return (alen > blen) ? 1 : -1;
    for (size_t i = alen; i-- > 0;)
    {
        if (a->limbs[i] != b->limbs[i])
        {
            return (a->limbs[i] > b->limbs[i]) ? 1 : -1;
        }
    }
    return 0;
}

int bi_cmp(const BigInt *a, const BigInt *b)
{
    int sa = bi_is_zero(a) ? 0 : a->sign;
    int sb = bi_is_zero(b) ? 0 : b->sign;
    if (sa != sb) return (sa > sb) ? 1 : -1;
    if (sa == 0) return 0;
    return sa * bi_cmp_abs(a, b);
}

int64_t bi_to_i64(const BigInt *a, bool *ok)
{
    if (bi_is_zero(a))
    {
        if (ok) *ok = true;
        return 0;
    }
    if (a->len > 2)
    {
        if (ok) *ok = false;
        return 0;
    }
    uint64_t mag = a->limbs[0];
    if (a->len == 2) mag |= ((uint64_t)a->limbs[1] << 32);
    if (a->sign > 0 && mag <= (uint64_t)INT64_MAX)
    {
        if (ok) *ok = true;
        return (int64_t)mag;
    }
    if (a->sign < 0 && mag <= (uint64_t)INT64_MAX + 1ULL)
    {
        if (ok) *ok = true;
        if (mag == (uint64_t)INT64_MAX + 1ULL) return INT64_MIN;
        return -(int64_t)mag;
    }
    if (ok) *ok = false;
    return 0;
}

double bi_to_double(const BigInt *a)
{
    if (bi_is_zero(a)) return 0.0;
    double res = 0.0;
    for (size_t i = a->len; i-- > 0;)
    {
        res = res * 4294967296.0 + (double)a->limbs[i];
    }
    return a->sign < 0 ? -res : res;
}

char *bi_to_str(const BigInt *a)
{
    if (bi_is_zero(a)) return strdup("0");
    BigInt *tmp = bi_copy(a);
    tmp->sign = 1;

    size_t cap = tmp->len * 10 + 4;
    char *buf = (char *) malloc(cap);
    size_t pos = 0;

    while (!bi_is_zero(tmp))
    {
        uint32_t rem = bi_divmod_u32(tmp, 1000000000U);
        for (int k = 0; k < 9; k++)
        {
            if (bi_is_zero(tmp) && rem == 0 && k > 0) break;
            buf[pos++] = (char)('0' + (rem % 10));
            rem /= 10;
        }
    }
    if (a->sign < 0) buf[pos++] = '-';
    buf[pos] = '\0';

    // Reverse
    for (size_t i = 0; i < pos / 2; i++)
    {
        char ch = buf[i];
        buf[i] = buf[pos - 1 - i];
        buf[pos - 1 - i] = ch;
    }

    bi_free(tmp);
    return buf;
}

BigInt *bi_neg(const BigInt *a)
{
    BigInt *r = bi_copy(a);
    r->sign = -r->sign;
    return r;
}

BigInt *bi_abs(const BigInt *a)
{
    BigInt *r = bi_copy(a);
    if (r->sign < 0) r->sign = 1;
    return r;
}

static BigInt *bi_add_abs(const BigInt *a, const BigInt *b)
{
    size_t n = (a->len > b->len) ? a->len : b->len;
    BigInt *r = bi_new();
    bi_ensure(r, n + 1);
    uint64_t carry = 0;
    for (size_t i = 0; i < n; i++)
    {
        uint64_t av = (i < a->len) ? a->limbs[i] : 0;
        uint64_t bv = (i < b->len) ? b->limbs[i] : 0;
        uint64_t sum = av + bv + carry;
        r->limbs[i] = (uint32_t)(sum & 0xFFFFFFFFULL);
        carry = sum >> 32;
    }
    r->len = n;
    if (carry) r->limbs[r->len++] = (uint32_t)carry;
    r->sign = 1;
    bi_trim(r);
    return r;
}

// Assumes |a| >= |b|
static BigInt *bi_sub_abs(const BigInt *a, const BigInt *b)
{
    BigInt *r = bi_new();
    bi_ensure(r, a->len);
    int64_t borrow = 0;
    for (size_t i = 0; i < a->len; i++)
    {
        int64_t av = (int64_t)a->limbs[i];
        int64_t bv = (i < b->len) ? (int64_t)b->limbs[i] : 0;
        int64_t diff = av - bv - borrow;
        if (diff < 0)
        {
            diff += 4294967296LL;
            borrow = 1;
        }
        else
        {
            borrow = 0;
        }
        r->limbs[i] = (uint32_t)diff;
    }
    r->len = a->len;
    r->sign = 1;
    bi_trim(r);
    return r;
}

BigInt *bi_add(const BigInt *a, const BigInt *b)
{
    if (bi_is_zero(a)) return bi_copy(b);
    if (bi_is_zero(b)) return bi_copy(a);
    if (a->sign == b->sign)
    {
        BigInt *r = bi_add_abs(a, b);
        if (!bi_is_zero(r)) r->sign = a->sign;
        return r;
    }
    int c = bi_cmp_abs(a, b);
    if (c == 0) return bi_new();
    if (c > 0)
    {
        BigInt *r = bi_sub_abs(a, b);
        r->sign = a->sign;
        return r;
    }
    else
    {
        BigInt *r = bi_sub_abs(b, a);
        r->sign = b->sign;
        return r;
    }
}

BigInt *bi_sub(const BigInt *a, const BigInt *b)
{
    BigInt *nb = bi_neg(b);
    BigInt *r = bi_add(a, nb);
    bi_free(nb);
    return r;
}

static BigInt *bi_mul_schoolbook(const BigInt *a, const BigInt *b)
{
    BigInt *r = bi_new();
    if (bi_is_zero(a) || bi_is_zero(b)) return r;
    bi_ensure(r, a->len + b->len);
    for (size_t i = 0; i < a->len; i++)
    {
        uint64_t carry = 0;
        for (size_t j = 0; j < b->len; j++)
        {
            uint64_t cur = (uint64_t)r->limbs[i + j] + (uint64_t)a->limbs[i] * b->limbs[j] + carry;
            r->limbs[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        if (carry) r->limbs[i + b->len] += (uint32_t)carry;
    }
    r->len = a->len + b->len;
    r->sign = a->sign * b->sign;
    bi_trim(r);
    return r;
}

static BigInt *bi_shift_limbs(const BigInt *a, size_t k)
{
    if (bi_is_zero(a)) return bi_new();
    BigInt *r = bi_new();
    bi_ensure(r, a->len + k);
    memset(r->limbs, 0, k * sizeof(uint32_t));
    memcpy(r->limbs + k, a->limbs, a->len * sizeof(uint32_t));
    r->len = a->len + k;
    r->sign = a->sign;
    return r;
}

static BigInt *bi_slice(const BigInt *a, size_t lo, size_t hi)
{
    if (lo >= a->len || lo >= hi) return bi_new();
    if (hi > a->len) hi = a->len;
    BigInt *r = bi_new();
    size_t n = hi - lo;
    bi_ensure(r, n);
    memcpy(r->limbs, a->limbs + lo, n * sizeof(uint32_t));
    r->len = n;
    r->sign = 1;
    bi_trim(r);
    return r;
}

BigInt *bi_mul(const BigInt *a, const BigInt *b)
{
    if (bi_is_zero(a) || bi_is_zero(b)) return bi_new();
    size_t min_len = (a->len < b->len) ? a->len : b->len;
    if (min_len < 32)
    {
        return bi_mul_schoolbook(a, b);
    }

    // Karatsuba multiplication
    size_t max_len = (a->len > b->len) ? a->len : b->len;
    size_t m = max_len / 2;

    BigInt *a0 = bi_slice(a, 0, m);
    BigInt *a1 = bi_slice(a, m, a->len);
    BigInt *b0 = bi_slice(b, 0, m);
    BigInt *b1 = bi_slice(b, m, b->len);

    BigInt *z0 = bi_mul(a0, b0);
    BigInt *z2 = bi_mul(a1, b1);

    BigInt *sa = bi_add(a0, a1);
    BigInt *sb = bi_add(b0, b1);
    BigInt *z1_raw = bi_mul(sa, sb);
    BigInt *z0z2 = bi_add(z0, z2);
    BigInt *z1 = bi_sub(z1_raw, z0z2);

    BigInt *t2 = bi_shift_limbs(z2, 2 * m);
    BigInt *t1 = bi_shift_limbs(z1, m);
    BigInt *t12 = bi_add(t2, t1);
    BigInt *res = bi_add(t12, z0);

    if (!bi_is_zero(res)) res->sign = a->sign * b->sign;

    bi_free(a0); bi_free(a1); bi_free(b0); bi_free(b1);
    bi_free(z0); bi_free(z2); bi_free(sa); bi_free(sb);
    bi_free(z1_raw); bi_free(z0z2); bi_free(z1);
    bi_free(t2); bi_free(t1); bi_free(t12);
    return res;
}

static size_t bi_bitlen(const BigInt *a)
{
    if (bi_is_zero(a)) return 0;
    size_t bits = (a->len - 1) * 32;
    uint32_t top = a->limbs[a->len - 1];
    while (top) { bits++; top >>= 1; }
    return bits;
}

static int bi_get_bit(const BigInt *a, size_t idx)
{
    size_t limb = idx / 32;
    if (limb >= a->len) return 0;
    return (int)((a->limbs[limb] >> (idx % 32)) & 1U);
}

static void bi_set_bit(BigInt *a, size_t idx)
{
    size_t limb = idx / 32;
    bi_ensure(a, limb + 1);
    if (a->len <= limb) a->len = limb + 1;
    a->limbs[limb] |= (1U << (idx % 32));
    a->sign = 1;
}

static void bi_shl1_add_bit(BigInt *a, int bit)
{
    uint32_t carry = (uint32_t)bit;
    for (size_t i = 0; i < a->len; i++)
    {
        uint32_t next_carry = (a->limbs[i] >> 31) & 1U;
        a->limbs[i] = (a->limbs[i] << 1) | carry;
        carry = next_carry;
    }
    if (carry)
    {
        bi_ensure(a, a->len + 1);
        a->limbs[a->len++] = carry;
    }
    if (a->len > 0) a->sign = 1;
    bi_trim(a);
}

bool bi_divmod(const BigInt *a, const BigInt *b, BigInt **q_out, BigInt **r_out)
{
    if (bi_is_zero(b)) return false;

    if (bi_is_zero(a))
    {
        if (q_out) *q_out = bi_new();
        if (r_out) *r_out = bi_new();
        return true;
    }

    int cmp = bi_cmp_abs(a, b);
    if (cmp < 0)
    {
        if (q_out) *q_out = bi_new();
        if (r_out) *r_out = bi_copy(a);
        return true;
    }

    BigInt *abs_b = bi_abs(b);
    BigInt *q = bi_new();
    BigInt *r = bi_new();

    size_t nbits = bi_bitlen(a);
    for (size_t i = nbits; i-- > 0;)
    {
        bi_shl1_add_bit(r, bi_get_bit(a, i));
        if (bi_cmp_abs(r, abs_b) >= 0)
        {
            BigInt *nr = bi_sub_abs(r, abs_b);
            bi_free(r);
            r = nr;
            bi_set_bit(q, i);
        }
    }

    bi_trim(q);
    bi_trim(r);
    if (!bi_is_zero(q)) q->sign = a->sign * b->sign;
    if (!bi_is_zero(r)) r->sign = a->sign;

    bi_free(abs_b);
    if (q_out) *q_out = q; else bi_free(q);
    if (r_out) *r_out = r; else bi_free(r);
    return true;
}

BigInt *bi_div(const BigInt *a, const BigInt *b)
{
    BigInt *q = NULL;
    if (!bi_divmod(a, b, &q, NULL)) return bi_new();
    return q;
}

BigInt *bi_mod(const BigInt *a, const BigInt *b)
{
    BigInt *r = NULL;
    if (!bi_divmod(a, b, NULL, &r)) return bi_new();
    return r;
}

BigInt *bi_pow_u64(const BigInt *base, uint64_t exp)
{
    BigInt *res = bi_from_i64(1);
    BigInt *b = bi_copy(base);
    while (exp > 0)
    {
        if (exp & 1ULL)
        {
            BigInt *nr = bi_mul(res, b);
            bi_free(res);
            res = nr;
        }
        exp >>= 1;
        if (exp > 0)
        {
            BigInt *nb = bi_mul(b, b);
            bi_free(b);
            b = nb;
        }
    }
    bi_free(b);
    return res;
}

BigInt *bi_gcd(const BigInt *a, const BigInt *b)
{
    BigInt *x = bi_abs(a);
    BigInt *y = bi_abs(b);
    while (!bi_is_zero(y))
    {
        BigInt *r = bi_mod(x, y);
        bi_free(x);
        x = y;
        y = r;
    }
    bi_free(y);
    return x;
}

BigInt *bi_extgcd(const BigInt *a, const BigInt *b, BigInt **x_out, BigInt **y_out)
{
    BigInt *old_r = bi_copy(a);
    BigInt *r = bi_copy(b);
    BigInt *old_s = bi_from_i64(1);
    BigInt *s = bi_new();
    BigInt *old_t = bi_new();
    BigInt *t = bi_from_i64(1);

    while (!bi_is_zero(r))
    {
        BigInt *q = NULL, *rem = NULL;
        bi_divmod(old_r, r, &q, &rem);

        bi_free(old_r);
        old_r = r;
        r = rem;

        BigInt *qs = bi_mul(q, s);
        BigInt *ns = bi_sub(old_s, qs);
        bi_free(qs);
        bi_free(old_s);
        old_s = s;
        s = ns;

        BigInt *qt = bi_mul(q, t);
        BigInt *nt = bi_sub(old_t, qt);
        bi_free(qt);
        bi_free(old_t);
        old_t = t;
        t = nt;

        bi_free(q);
    }

    if (old_r->sign < 0)
    {
        BigInt *nr = bi_neg(old_r); bi_free(old_r); old_r = nr;
        BigInt *ns = bi_neg(old_s); bi_free(old_s); old_s = ns;
        BigInt *nt = bi_neg(old_t); bi_free(old_t); old_t = nt;
    }

    bi_free(r); bi_free(s); bi_free(t);
    if (x_out) *x_out = old_s; else bi_free(old_s);
    if (y_out) *y_out = old_t; else bi_free(old_t);
    return old_r;
}

BigInt *bi_modinv(const BigInt *a, const BigInt *m, bool *ok)
{
    if (bi_is_zero(m))
    {
        if (ok) *ok = false;
        return bi_new();
    }
    BigInt *x = NULL;
    BigInt *g = bi_extgcd(a, m, &x, NULL);
    if (!bi_is_one(g))
    {
        bi_free(g);
        bi_free(x);
        if (ok) *ok = false;
        return bi_new();
    }
    bi_free(g);
    BigInt *res = bi_mod(x, m);
    bi_free(x);
    if (res->sign < 0)
    {
        BigInt *abs_m = bi_abs(m);
        BigInt *pos = bi_add(res, abs_m);
        bi_free(res);
        bi_free(abs_m);
        res = pos;
    }
    if (ok) *ok = true;
    return res;
}

BigInt *bi_modpow(const BigInt *base, const BigInt *exp, const BigInt *mod)
{
    if (bi_is_zero(mod)) return bi_new();
    BigInt *res = bi_from_i64(1);
    BigInt *b = bi_mod(base, mod);
    if (b->sign < 0)
    {
        BigInt *nb = bi_add(b, mod);
        bi_free(b);
        b = nb;
    }
    size_t nbits = bi_bitlen(exp);
    for (size_t i = 0; i < nbits; i++)
    {
        if (bi_get_bit(exp, i))
        {
            BigInt *prod = bi_mul(res, b);
            BigInt *rem = bi_mod(prod, mod);
            bi_free(prod);
            bi_free(res);
            res = rem;
        }
        BigInt *sq = bi_mul(b, b);
        BigInt *rem_b = bi_mod(sq, mod);
        bi_free(sq);
        bi_free(b);
        b = rem_b;
    }
    bi_free(b);
    return res;
}

// ============================================================================
// Exact Rational (Q) Implementation
// ============================================================================

static BigRat *bq_normalize(BigInt *n, BigInt *d)
{
    if (bi_is_zero(d))
    {
        bi_free(n); bi_free(d);
        return NULL;
    }
    if (bi_is_zero(n))
    {
        bi_free(n); bi_free(d);
        BigRat *z = (BigRat *) malloc(sizeof(BigRat));
        z->num = bi_new();
        z->den = bi_from_i64(1);
        return z;
    }
    if (d->sign < 0)
    {
        BigInt *nn = bi_neg(n); bi_free(n); n = nn;
        BigInt *nd = bi_neg(d); bi_free(d); d = nd;
    }
    BigInt *g = bi_gcd(n, d);
    BigInt *qn = bi_div(n, g);
    BigInt *qd = bi_div(d, g);
    bi_free(n); bi_free(d); bi_free(g);
    BigRat *r = (BigRat *) malloc(sizeof(BigRat));
    r->num = qn;
    r->den = qd;
    return r;
}

BigRat *bq_from_i64(int64_t n, int64_t d)
{
    return bq_normalize(bi_from_i64(n), bi_from_i64(d));
}

BigRat *bq_from_bi(const BigInt *n, const BigInt *d)
{
    return bq_normalize(bi_copy(n), bi_copy(d));
}

BigRat *bq_from_str(const char *s)
{
    if (!s || !*s) return bq_from_i64(0, 1);
    const char *slash = strchr(s, '/');
    if (slash)
    {
        size_t nlen = (size_t)(slash - s);
        char *nbuf = (char *) malloc(nlen + 1);
        memcpy(nbuf, s, nlen);
        nbuf[nlen] = '\0';
        BigInt *n = bi_from_str(nbuf);
        BigInt *d = bi_from_str(slash + 1);
        free(nbuf);
        return bq_normalize(n, d);
    }

    const char *dot = strchr(s, '.');
    if (dot)
    {
        int sign = 1;
        if (*s == '-') { sign = -1; s++; }
        else if (*s == '+') { s++; }
        size_t frac_digits = 0;
        const char *p = dot + 1;
        while (*p && isdigit((unsigned char)*p)) { frac_digits++; p++; }

        char *digits = (char *) malloc(strlen(s) + 2);
        size_t pos = 0;
        for (const char *q = s; *q && (isdigit((unsigned char)*q) || *q == '.'); q++)
        {
            if (*q != '.') digits[pos++] = *q;
        }
        digits[pos] = '\0';
        BigInt *n = bi_from_str(digits);
        if (sign < 0 && !bi_is_zero(n)) n->sign = -1;
        free(digits);
        BigInt *ten = bi_from_i64(10);
        BigInt *d = bi_pow_u64(ten, frac_digits);
        bi_free(ten);
        return bq_normalize(n, d);
    }

    return bq_normalize(bi_from_str(s), bi_from_i64(1));
}

BigRat *bq_copy(const BigRat *a)
{
    if (!a) return bq_from_i64(0, 1);
    BigRat *r = (BigRat *) malloc(sizeof(BigRat));
    r->num = bi_copy(a->num);
    r->den = bi_copy(a->den);
    return r;
}

void bq_free(BigRat *a)
{
    if (!a) return;
    bi_free(a->num);
    bi_free(a->den);
    free(a);
}

bool bq_is_zero(const BigRat *a)
{
    return !a || bi_is_zero(a->num);
}

bool bq_is_one(const BigRat *a)
{
    return a && bi_is_one(a->num) && bi_is_one(a->den);
}

bool bq_is_int(const BigRat *a)
{
    return a && bi_is_one(a->den);
}

int bq_cmp(const BigRat *a, const BigRat *b)
{
    BigInt *lhs = bi_mul(a->num, b->den);
    BigInt *rhs = bi_mul(b->num, a->den);
    int c = bi_cmp(lhs, rhs);
    bi_free(lhs); bi_free(rhs);
    return c;
}

double bq_to_double(const BigRat *a)
{
    if (bq_is_zero(a)) return 0.0;
    return bi_to_double(a->num) / bi_to_double(a->den);
}

char *bq_to_str(const BigRat *a)
{
    if (bq_is_zero(a)) return strdup("0");
    char *ns = bi_to_str(a->num);
    if (bi_is_one(a->den)) return ns;
    char *ds = bi_to_str(a->den);
    size_t len = strlen(ns) + strlen(ds) + 2;
    char *out = (char *) malloc(len);
    snprintf(out, len, "%s/%s", ns, ds);
    free(ns); free(ds);
    return out;
}

BigRat *bq_neg(const BigRat *a)
{
    return bq_normalize(bi_neg(a->num), bi_copy(a->den));
}

BigRat *bq_abs(const BigRat *a)
{
    return bq_normalize(bi_abs(a->num), bi_copy(a->den));
}

BigRat *bq_add(const BigRat *a, const BigRat *b)
{
    BigInt *ad = bi_mul(a->num, b->den);
    BigInt *bc = bi_mul(b->num, a->den);
    BigInt *num = bi_add(ad, bc);
    BigInt *den = bi_mul(a->den, b->den);
    bi_free(ad); bi_free(bc);
    return bq_normalize(num, den);
}

BigRat *bq_sub(const BigRat *a, const BigRat *b)
{
    BigInt *ad = bi_mul(a->num, b->den);
    BigInt *bc = bi_mul(b->num, a->den);
    BigInt *num = bi_sub(ad, bc);
    BigInt *den = bi_mul(a->den, b->den);
    bi_free(ad); bi_free(bc);
    return bq_normalize(num, den);
}

BigRat *bq_mul(const BigRat *a, const BigRat *b)
{
    return bq_normalize(bi_mul(a->num, b->num), bi_mul(a->den, b->den));
}

BigRat *bq_div(const BigRat *a, const BigRat *b, bool *ok)
{
    if (bq_is_zero(b))
    {
        if (ok) *ok = false;
        return NULL;
    }
    if (ok) *ok = true;
    return bq_normalize(bi_mul(a->num, b->den), bi_mul(a->den, b->num));
}

BigRat *bq_pow_i64(const BigRat *a, int64_t exp, bool *ok)
{
    if (exp == 0)
    {
        if (ok) *ok = true;
        return bq_from_i64(1, 1);
    }
    if (exp < 0)
    {
        if (bq_is_zero(a))
        {
            if (ok) *ok = false;
            return NULL;
        }
        uint64_t e = (uint64_t)(-exp);
        if (ok) *ok = true;
        return bq_normalize(bi_pow_u64(a->den, e), bi_pow_u64(a->num, e));
    }
    if (ok) *ok = true;
    return bq_normalize(bi_pow_u64(a->num, (uint64_t)exp), bi_pow_u64(a->den, (uint64_t)exp));
}

