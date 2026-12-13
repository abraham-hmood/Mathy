#ifndef __MATHY_TOWER_H__
#define __MATHY_TOWER_H__

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

// ============================================================================
// 1. Arbitrary-Precision Integer (Z)
// ============================================================================
typedef struct
{
    int sign;           // 1, -1, or 0
    uint32_t *limbs;    // little-endian base 2^32
    size_t len;
    size_t cap;
} BigInt;

BigInt *bi_new(void);
BigInt *bi_from_i64(int64_t v);
BigInt *bi_from_u64(uint64_t v);
BigInt *bi_from_str(const char *s);
BigInt *bi_copy(const BigInt *a);
void bi_free(BigInt *a);

bool bi_is_zero(const BigInt *a);
bool bi_is_one(const BigInt *a);
int bi_cmp_abs(const BigInt *a, const BigInt *b);
int bi_cmp(const BigInt *a, const BigInt *b);
int64_t bi_to_i64(const BigInt *a, bool *ok);
double bi_to_double(const BigInt *a);
char *bi_to_str(const BigInt *a);

BigInt *bi_neg(const BigInt *a);
BigInt *bi_abs(const BigInt *a);
BigInt *bi_add(const BigInt *a, const BigInt *b);
BigInt *bi_sub(const BigInt *a, const BigInt *b);
BigInt *bi_mul(const BigInt *a, const BigInt *b);
bool bi_divmod(const BigInt *a, const BigInt *b, BigInt **q_out, BigInt **r_out);
BigInt *bi_div(const BigInt *a, const BigInt *b);
BigInt *bi_mod(const BigInt *a, const BigInt *b);
BigInt *bi_pow_u64(const BigInt *base, uint64_t exp);
BigInt *bi_gcd(const BigInt *a, const BigInt *b);
BigInt *bi_extgcd(const BigInt *a, const BigInt *b, BigInt **x_out, BigInt **y_out);
BigInt *bi_modinv(const BigInt *a, const BigInt *m, bool *ok);
BigInt *bi_modpow(const BigInt *base, const BigInt *exp, const BigInt *mod);

// ============================================================================
// 2. Exact Rational (Q)
// ============================================================================
typedef struct
{
    BigInt *num;
    BigInt *den; // always > 0, gcd(|num|, den) == 1
} BigRat;

BigRat *bq_from_i64(int64_t n, int64_t d);
BigRat *bq_from_bi(const BigInt *n, const BigInt *d);
BigRat *bq_from_str(const char *s);
BigRat *bq_copy(const BigRat *a);
void bq_free(BigRat *a);

bool bq_is_zero(const BigRat *a);
bool bq_is_one(const BigRat *a);
bool bq_is_int(const BigRat *a);
int bq_cmp(const BigRat *a, const BigRat *b);
double bq_to_double(const BigRat *a);
char *bq_to_str(const BigRat *a);

BigRat *bq_neg(const BigRat *a);
BigRat *bq_abs(const BigRat *a);
BigRat *bq_add(const BigRat *a, const BigRat *b);
BigRat *bq_sub(const BigRat *a, const BigRat *b);
BigRat *bq_mul(const BigRat *a, const BigRat *b);
BigRat *bq_div(const BigRat *a, const BigRat *b, bool *ok);
BigRat *bq_pow_i64(const BigRat *a, int64_t exp, bool *ok);

// ============================================================================
// 3. Univariate Polynomial over Q (used for Qbar, Series, and Fp[x])
// ============================================================================
typedef struct
{
    BigRat **coeffs; // coeffs[i] * x^i
    size_t deg;      // degree (0 if zero poly)
    bool is_zero;
} QPoly;

QPoly *qp_zero(void);
QPoly *qp_from_coeffs(BigRat **c, size_t count);
QPoly *qp_copy(const QPoly *p);
void qp_free(QPoly *p);
char *qp_to_str(const QPoly *p, const char *var);

QPoly *qp_add(const QPoly *a, const QPoly *b);
QPoly *qp_sub(const QPoly *a, const QPoly *b);
QPoly *qp_mul(const QPoly *a, const QPoly *b);
bool qp_divmod(const QPoly *a, const QPoly *b, QPoly **q_out, QPoly **r_out);
QPoly *qp_gcd(const QPoly *a, const QPoly *b);
QPoly *qp_deriv(const QPoly *a);
QPoly *qp_squarefree(const QPoly *a);
BigRat *qp_eval_rat(const QPoly *p, const BigRat *x);
QPoly *qp_resultant_sum(const QPoly *p, const QPoly *q);
QPoly *qp_resultant_mul(const QPoly *p, const QPoly *q);
QPoly *qp_reciprocal(const QPoly *p);
QPoly *qp_neg_arg(const QPoly *p);
int qp_sturm_count(const QPoly *p, const BigRat *lo, const BigRat *hi);

// ============================================================================
// 4. Real Algebraic Numbers (Q_bar)
// ============================================================================
typedef struct
{
    QPoly *min_poly; // square-free polynomial over Q
    BigRat *lo;      // isolating interval [lo, hi]
    BigRat *hi;
} AlgNum;

AlgNum *alg_from_rat(const BigRat *r);
AlgNum *alg_from_poly_interval(const QPoly *p, const BigRat *lo, const BigRat *hi, bool *ok);
AlgNum *alg_sqrt_rat(const BigRat *r, bool *ok);
AlgNum *alg_nth_root_rat(const BigRat *r, uint64_t n, bool *ok);
AlgNum *alg_copy(const AlgNum *a);
void alg_free(AlgNum *a);
void alg_refine(AlgNum *a, int steps);
double alg_to_double(const AlgNum *a);
char *alg_to_str(const AlgNum *a);

bool alg_is_zero(const AlgNum *a);
int alg_cmp(const AlgNum *a, const AlgNum *b);
AlgNum *alg_neg(const AlgNum *a);
AlgNum *alg_add(const AlgNum *a, const AlgNum *b);
AlgNum *alg_sub(const AlgNum *a, const AlgNum *b);
AlgNum *alg_mul(const AlgNum *a, const AlgNum *b);
AlgNum *alg_inv(const AlgNum *a, bool *ok);
AlgNum *alg_div(const AlgNum *a, const AlgNum *b, bool *ok);

// ============================================================================
// 5. Exact Complex (C) & Quaternion (H) over Q
// ============================================================================
typedef struct
{
    BigRat *re;
    BigRat *im;
} ExactComplex;

typedef struct
{
    BigRat *w;
    BigRat *x;
    BigRat *y;
    BigRat *z;
} ExactQuaternion;

ExactComplex *cx_new(const BigRat *re, const BigRat *im);
ExactComplex *cx_copy(const ExactComplex *c);
void cx_free(ExactComplex *c);
ExactComplex *cx_add(const ExactComplex *a, const ExactComplex *b);
ExactComplex *cx_sub(const ExactComplex *a, const ExactComplex *b);
ExactComplex *cx_mul(const ExactComplex *a, const ExactComplex *b);
ExactComplex *cx_div(const ExactComplex *a, const ExactComplex *b, bool *ok);
ExactComplex *cx_conj(const ExactComplex *a);
BigRat *cx_norm2(const ExactComplex *a);
char *cx_to_str(const ExactComplex *a);

ExactQuaternion *qt_new(const BigRat *w, const BigRat *x, const BigRat *y, const BigRat *z);
ExactQuaternion *qt_copy(const ExactQuaternion *q);
void qt_free(ExactQuaternion *q);
ExactQuaternion *qt_add(const ExactQuaternion *a, const ExactQuaternion *b);
ExactQuaternion *qt_sub(const ExactQuaternion *a, const ExactQuaternion *b);
ExactQuaternion *qt_mul(const ExactQuaternion *a, const ExactQuaternion *b);
ExactQuaternion *qt_conj(const ExactQuaternion *a);
ExactQuaternion *qt_inv(const ExactQuaternion *a, bool *ok);
ExactQuaternion *qt_div(const ExactQuaternion *a, const ExactQuaternion *b, bool *ok);
BigRat *qt_norm2(const ExactQuaternion *a);
char *qt_to_str(const ExactQuaternion *a);

// ============================================================================
// 6. Finite Fields: F_p and F_{p^n} = F_p[x] / <modulus>
// ============================================================================
typedef struct
{
    BigInt *val;
    BigInt *p;
} FpElem;

typedef struct
{
    BigInt *p;
    BigInt **coeffs;   // coeffs[0..deg-1] in F_p
    size_t len;
    BigInt **mod_poly; // monic irreducible modulus of degree n (len = n + 1)
    size_t mod_len;
} FpnElem;

FpElem *fp_new(const BigInt *val, const BigInt *p);
FpElem *fp_copy(const FpElem *a);
void fp_free(FpElem *a);
FpElem *fp_add(const FpElem *a, const FpElem *b, bool *ok);
FpElem *fp_sub(const FpElem *a, const FpElem *b, bool *ok);
FpElem *fp_mul(const FpElem *a, const FpElem *b, bool *ok);
FpElem *fp_inv(const FpElem *a, bool *ok);
FpElem *fp_div(const FpElem *a, const FpElem *b, bool *ok);
FpElem *fp_pow(const FpElem *a, const BigInt *e);
char *fp_to_str(const FpElem *a);

FpnElem *fpn_new(const BigInt *p, BigInt **coeffs, size_t len, BigInt **mod_poly, size_t mod_len);
FpnElem *fpn_copy(const FpnElem *a);
void fpn_free(FpnElem *a);
FpnElem *fpn_add(const FpnElem *a, const FpnElem *b, bool *ok);
FpnElem *fpn_sub(const FpnElem *a, const FpnElem *b, bool *ok);
FpnElem *fpn_mul(const FpnElem *a, const FpnElem *b, bool *ok);
FpnElem *fpn_inv(const FpnElem *a, bool *ok);
FpnElem *fpn_div(const FpnElem *a, const FpnElem *b, bool *ok);
char *fpn_to_str(const FpnElem *a, const char *var);

// ============================================================================
// 7. Formal Power Series K[[x]] up to order N (over Q)
// ============================================================================
typedef struct
{
    BigRat **coeffs; // c[0..order-1]
    size_t order;    // truncation order O(x^order)
} PowerSeries;

PowerSeries *ps_zero(size_t order);
PowerSeries *ps_from_rat(const BigRat *c, size_t order);
PowerSeries *ps_var(size_t order);
PowerSeries *ps_copy(const PowerSeries *s);
void ps_free(PowerSeries *s);
PowerSeries *ps_add(const PowerSeries *a, const PowerSeries *b);
PowerSeries *ps_sub(const PowerSeries *a, const PowerSeries *b);
PowerSeries *ps_mul(const PowerSeries *a, const PowerSeries *b);
PowerSeries *ps_inv(const PowerSeries *a, bool *ok);
PowerSeries *ps_div(const PowerSeries *a, const PowerSeries *b, bool *ok);
PowerSeries *ps_deriv(const PowerSeries *a);
PowerSeries *ps_integ(const PowerSeries *a);
PowerSeries *ps_exp(size_t order);
PowerSeries *ps_sin(size_t order);
PowerSeries *ps_cos(size_t order);
PowerSeries *ps_ln1p(size_t order);
PowerSeries *ps_compose(const PowerSeries *f, const PowerSeries *g, bool *ok);
char *ps_to_str(const PowerSeries *s, const char *var);

// ============================================================================
// 8. Certified Interval / Ball Arithmetic (Directed Rounding)
// ============================================================================
typedef struct
{
    double lo;
    double hi;
} Interval;

Interval iv_point(double x);
Interval iv_make(double lo, double hi);
Interval iv_add(Interval a, Interval b);
Interval iv_sub(Interval a, Interval b);
Interval iv_mul(Interval a, Interval b);
Interval iv_div(Interval a, Interval b, bool *ok);
Interval iv_pow_int(Interval a, int n);
Interval iv_sqrt(Interval a, bool *ok);
Interval iv_exp(Interval a);
Interval iv_log(Interval a, bool *ok);
Interval iv_sin(Interval a);
Interval iv_cos(Interval a);
double iv_mid(Interval a);
double iv_rad(Interval a);
bool iv_contains(Interval a, double x);

#endif
