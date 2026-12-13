#define _GNU_SOURCE
#include <linalg/linalg.h>
#include <algebra/algebra.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Small helpers over the symbolic scalar layer.
// ============================================================================

static Sym *S(int64_t v) { return sym_int(v); }

static Sym *ssimp(Sym *s)
{
    if (!s) return S(0);
    Sym *r = sym_simplify(s);
    sym_free(s);
    return r;
}

static bool zed(const Sym *s) { return sym_is_zero(s); }

static double dbl(const Sym *s)
{
    if (!s) return 0.0;
    if (sym_is_num(s)) return sym_double(s);
    Sym *a = sym_approx(s);
    double d = sym_double(a);
    sym_free(a);
    return d;
}

static Sym *num_neg(Sym *s) { return sym_neg(s); }

// Safe mathematical equivalence: avoids sym_equal's ownership fallback.
static bool equiv(const Sym *a, const Sym *b)
{
    if (sym_struct_eq(a, b)) return true;
    Sym *sa = sym_simplify(a);
    Sym *sb = sym_simplify(b);
    bool eq = sym_struct_eq(sa, sb);
    if (!eq)
    {
        Sym *d = sym_sub(sym_ref(sa), sym_ref(sb));
        Sym *ds = sym_simplify(d);
        eq = sym_is_zero(ds);
        sym_free(ds);
        sym_free(d);
    }
    if (!eq)
    {
        char *ta = sym_to_str(sa), *tb = sym_to_str(sb);
        eq = strcmp(ta, tb) == 0;
        free(ta);
        free(tb);
    }
    sym_free(sa);
    sym_free(sb);
    return eq;
}

// ============================================================================
// Matrix lifecycle
// ============================================================================

Matrix *matrix_new(size_t rows, size_t cols)
{
    Matrix *m = (Matrix *) calloc(1, sizeof(Matrix));
    m->rows = rows;
    m->cols = cols;
    size_t n = rows * cols;
    m->e = (Sym **) calloc(n ? n : 1, sizeof(Sym *));
    for (size_t i = 0; i < n; i++) m->e[i] = S(0);
    return m;
}

Matrix *matrix_identity(size_t n)
{
    Matrix *m = matrix_new(n, n);
    for (size_t i = 0; i < n; i++)
    {
        sym_free(m->e[i * n + i]);
        m->e[i * n + i] = S(1);
    }
    return m;
}

Matrix *matrix_copy(const Matrix *m)
{
    if (!m) return NULL;
    Matrix *r = matrix_new(m->rows, m->cols);
    for (size_t i = 0; i < m->rows * m->cols; i++)
    {
        sym_free(r->e[i]);
        r->e[i] = sym_ref(m->e[i]);
    }
    return r;
}

void matrix_free(Matrix *m)
{
    if (!m) return;
    for (size_t i = 0; i < m->rows * m->cols; i++) sym_free(m->e[i]);
    free(m->e);
    free(m);
}

Sym *matrix_get(const Matrix *m, size_t i, size_t j)
{
    if (!m || i >= m->rows || j >= m->cols) return NULL;
    return m->e[i * m->cols + j];
}

void matrix_set(Matrix *m, size_t i, size_t j, Sym *v)
{
    if (!m || i >= m->rows || j >= m->cols) { sym_free(v); return; }
    size_t k = i * m->cols + j;
    sym_free(m->e[k]);
    m->e[k] = v ? v : S(0);
}

// ============================================================================
// Conversions
// ============================================================================

Matrix *matrix_from_sym(const Sym *s, bool *ok)
{
    if (ok) *ok = false;
    if (!s) return NULL;

    if (s->kind == SYM_MATRIX)
    {
        size_t rows = (size_t) (uintptr_t) s->obj;
        size_t cols = rows ? s->nargs / rows : 0;
        Matrix *m = matrix_new(rows, cols);
        for (size_t i = 0; i < rows * cols; i++)
        {
            sym_free(m->e[i]);
            m->e[i] = sym_ref(s->args[i]);
        }
        if (ok) *ok = true;
        return m;
    }

    if (s->kind == SYM_LIST)
    {
        bool all_lists = s->nargs > 0;
        for (size_t i = 0; i < s->nargs; i++)
            if (s->args[i]->kind != SYM_LIST) { all_lists = false; break; }

        if (all_lists)
        {
            size_t rows = s->nargs;
            size_t cols = s->args[0]->nargs;
            for (size_t i = 1; i < rows; i++)
                if (s->args[i]->nargs != cols) return NULL;
            Matrix *m = matrix_new(rows, cols);
            for (size_t i = 0; i < rows; i++)
                for (size_t j = 0; j < cols; j++)
                {
                    sym_free(m->e[i * cols + j]);
                    m->e[i * cols + j] = sym_ref(s->args[i]->args[j]);
                }
            if (ok) *ok = true;
            return m;
        }

        // Flat list: treat as a column vector.
        Matrix *m = matrix_new(s->nargs, 1);
        for (size_t i = 0; i < s->nargs; i++)
        {
            sym_free(m->e[i]);
            m->e[i] = sym_ref(s->args[i]);
        }
        if (ok) *ok = true;
        return m;
    }

    if (s->kind == SYM_NUM)
    {
        Matrix *m = matrix_new(1, 1);
        sym_free(m->e[0]);
        m->e[0] = sym_ref((Sym *) s);
        if (ok) *ok = true;
        return m;
    }

    return NULL;
}

Sym *matrix_to_sym(const Matrix *m)
{
    if (!m) return sym_int(0);
    size_t total = m->rows * m->cols;
    Sym **entries = (Sym **) malloc((total ? total : 1) * sizeof(Sym *));
    for (size_t i = 0; i < m->rows * m->cols; i++) entries[i] = sym_ref(m->e[i]);
    // sym_matrix takes ownership of the entry array.
    return sym_matrix(m->rows, m->cols, entries);
}

// ============================================================================
// Basic arithmetic
// ============================================================================

Matrix *matrix_add(const Matrix *a, const Matrix *b)
{
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix *r = matrix_new(a->rows, a->cols);
    for (size_t i = 0; i < a->rows * a->cols; i++)
    {
        sym_free(r->e[i]);
        r->e[i] = ssimp(sym_add(sym_ref(a->e[i]), sym_ref(b->e[i])));
    }
    return r;
}

Matrix *matrix_sub(const Matrix *a, const Matrix *b)
{
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix *r = matrix_new(a->rows, a->cols);
    for (size_t i = 0; i < a->rows * a->cols; i++)
    {
        sym_free(r->e[i]);
        r->e[i] = ssimp(sym_sub(sym_ref(a->e[i]), sym_ref(b->e[i])));
    }
    return r;
}

Matrix *matrix_scale(const Sym *s, const Matrix *a)
{
    if (!a) return NULL;
    Matrix *r = matrix_new(a->rows, a->cols);
    for (size_t i = 0; i < a->rows * a->cols; i++)
    {
        sym_free(r->e[i]);
        r->e[i] = ssimp(sym_mul(sym_ref((Sym *) s), sym_ref(a->e[i])));
    }
    return r;
}

Matrix *matrix_mul(const Matrix *a, const Matrix *b)
{
    if (!a || !b || a->cols != b->rows) return NULL;
    Matrix *r = matrix_new(a->rows, b->cols);
    for (size_t i = 0; i < a->rows; i++)
    {
        for (size_t j = 0; j < b->cols; j++)
        {
            Sym **terms = (Sym **) malloc((a->cols ? a->cols : 1) * sizeof(Sym *));
            for (size_t k = 0; k < a->cols; k++)
                terms[k] = sym_mul(sym_ref(a->e[i * a->cols + k]),
                                   sym_ref(b->e[k * b->cols + j]));
            Sym *sum = a->cols ? sym_add_n(terms, a->cols) : S(0);
            free(terms);
            sym_free(r->e[i * b->cols + j]);
            r->e[i * b->cols + j] = ssimp(sum);
        }
    }
    return r;
}

Matrix *matrix_transpose(const Matrix *a)
{
    if (!a) return NULL;
    Matrix *r = matrix_new(a->cols, a->rows);
    for (size_t i = 0; i < a->rows; i++)
        for (size_t j = 0; j < a->cols; j++)
        {
            size_t k = j * a->rows + i;
            sym_free(r->e[k]);
            r->e[k] = sym_ref(a->e[i * a->cols + j]);
        }
    return r;
}

Sym *matrix_trace(const Matrix *a)
{
    if (!a) return S(0);
    size_t n = a->rows < a->cols ? a->rows : a->cols;
    Sym **terms = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
    for (size_t i = 0; i < n; i++) terms[i] = sym_ref(a->e[i * a->cols + i]);
    Sym *r = n ? sym_add_n(terms, n) : S(0);
    free(terms);
    return ssimp(r);
}

// ============================================================================
// Determinant (fraction-free Bareiss)
// ============================================================================

Sym *matrix_det(const Matrix *a)
{
    if (!a || a->rows != a->cols) return S(0);
    size_t n = a->rows;
    if (n == 0) return S(1);
    if (n == 1) return sym_ref(a->e[0]);

    Matrix *m = matrix_copy(a);
    Sym *prev = S(1);
    int sign = 1;
    bool singular = false;

    for (size_t k = 0; k + 1 < n && !singular; k++)
    {
        if (zed(m->e[k * n + k]))
        {
            size_t swap = k + 1;
            while (swap < n && zed(m->e[swap * n + k])) swap++;
            if (swap >= n)
            {
                singular = true;
                break;
            }
            for (size_t j = 0; j < n; j++)
            {
                Sym *tmp = m->e[k * n + j];
                m->e[k * n + j] = m->e[swap * n + j];
                m->e[swap * n + j] = tmp;
            }
            sign = -sign;
        }

        for (size_t i = k + 1; i < n; i++)
        {
            for (size_t j = k + 1; j < n; j++)
            {
                Sym *t1 = sym_mul(sym_ref(m->e[i * n + j]), sym_ref(m->e[k * n + k]));
                Sym *t2 = sym_mul(sym_ref(m->e[i * n + k]), sym_ref(m->e[k * n + j]));
                Sym *num = sym_sub(t1, t2);
                Sym *q = sym_div(num, sym_ref(prev));
                sym_free(m->e[i * n + j]);
                m->e[i * n + j] = ssimp(q);
            }
            sym_free(m->e[i * n + k]);
            m->e[i * n + k] = S(0);
        }
        sym_free(prev);
        prev = sym_ref(m->e[k * n + k]);
    }

    Sym *det;
    if (singular) det = S(0);
    else
    {
        // Bareiss already divides the final entry by the previous pivot.
        det = sym_ref(m->e[(n - 1) * n + (n - 1)]);
        if (sign < 0) det = ssimp(num_neg(det));
    }
    sym_free(prev);
    matrix_free(m);
    return det;
}

// ============================================================================
// Row reduction
// ============================================================================

static Matrix *rref_pivots(const Matrix *a, size_t **pivots_out, size_t *npiv_out, int *sign_out)
{
    Matrix *m = matrix_copy(a);
    size_t rows = m->rows, cols = m->cols;
    size_t *pivots = (size_t *) calloc(cols ? cols : 1, sizeof(size_t));
    size_t npiv = 0;
    int sign = 1;
    size_t row = 0;

    for (size_t col = 0; col < cols && row < rows; col++)
    {
        size_t pivot = row;
        while (pivot < rows && zed(m->e[pivot * cols + col])) pivot++;
        if (pivot >= rows) continue;

        if (pivot != row)
        {
            for (size_t j = 0; j < cols; j++)
            {
                Sym *tmp = m->e[row * cols + j];
                m->e[row * cols + j] = m->e[pivot * cols + j];
                m->e[pivot * cols + j] = tmp;
            }
            sign = -sign;
        }

        Sym *pv = sym_ref(m->e[row * cols + col]);
        for (size_t j = 0; j < cols; j++)
        {
            Sym *v = sym_div(sym_ref(m->e[row * cols + j]), sym_ref(pv));
            sym_free(m->e[row * cols + j]);
            m->e[row * cols + j] = ssimp(v);
        }
        sym_free(pv);

        for (size_t i = 0; i < rows; i++)
        {
            if (i == row) continue;
            Sym *factor = sym_ref(m->e[i * cols + col]);
            if (zed(factor)) { sym_free(factor); continue; }
            for (size_t j = 0; j < cols; j++)
            {
                Sym *prod = sym_mul(sym_ref(factor), sym_ref(m->e[row * cols + j]));
                Sym *v = sym_sub(sym_ref(m->e[i * cols + j]), prod);
                sym_free(m->e[i * cols + j]);
                m->e[i * cols + j] = ssimp(v);
            }
            sym_free(factor);
        }

        pivots[npiv++] = col;
        row++;
    }

    if (pivots_out) *pivots_out = pivots;
    else free(pivots);
    if (npiv_out) *npiv_out = npiv;
    if (sign_out) *sign_out = sign;
    return m;
}

Matrix *matrix_rref(const Matrix *a, Sym **det_out)
{
    if (!a) return NULL;
    if (det_out) *det_out = matrix_det(a);
    return rref_pivots(a, NULL, NULL, NULL);
}

size_t matrix_rank(const Matrix *a)
{
    if (!a) return 0;
    size_t npiv = 0;
    Matrix *r = rref_pivots(a, NULL, &npiv, NULL);
    matrix_free(r);
    return npiv;
}

Matrix *matrix_inverse(const Matrix *a, bool *ok)
{
    if (ok) *ok = false;
    if (!a || a->rows != a->cols) return NULL;
    size_t n = a->rows;
    Matrix *aug = matrix_new(n, 2 * n);
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < n; j++) matrix_set(aug, i, j, sym_ref(a->e[i * n + j]));
        matrix_set(aug, i, n + i, S(1));
    }
    Matrix *r = rref_pivots(aug, NULL, NULL, NULL);
    matrix_free(aug);

    Matrix *inv = matrix_new(n, n);
    for (size_t i = 0; i < n; i++)
    {
        // The left half must be the identity.
        for (size_t j = 0; j < n; j++)
        {
            bool want = (i == j);
            Sym *v = r->e[i * (2 * n) + j];
            if (want ? !sym_is_one(v) : !zed(v))
            {
                matrix_free(r);
                matrix_free(inv);
                return NULL;
            }
        }
        for (size_t j = 0; j < n; j++)
            matrix_set(inv, i, j, sym_ref(r->e[i * (2 * n) + n + j]));
    }
    matrix_free(r);
    if (ok) *ok = true;
    return inv;
}

// ============================================================================
// Characteristic polynomial (Faddeev–LeVerrier)
// ============================================================================

Sym *matrix_charpoly(const Matrix *a, const char *var)
{
    if (!a || a->rows != a->cols) return sym_int(0);
    size_t n = a->rows;
    const char *v = var ? var : "x";

    if (n == 0) return S(1);

    Sym **c = (Sym **) calloc(n + 1, sizeof(Sym *));
    c[0] = S(1);
    Matrix *M = matrix_new(n, n); // zero

    for (size_t k = 1; k <= n; k++)
    {
        Matrix *AM = matrix_mul(a, M);
        // M_k = A M_{k-1} + c_{k-1} I
        for (size_t i = 0; i < n; i++)
        {
            Sym *diag = sym_add(sym_ref(AM->e[i * n + i]), sym_ref(c[k - 1]));
            matrix_set(AM, i, i, ssimp(diag));
        }
        matrix_free(M);
        M = AM;

        Matrix *AM2 = matrix_mul(a, M);
        Sym *tr = matrix_trace(AM2);
        Sym *ck = sym_div(sym_neg(tr), S((int64_t) k));
        c[k] = ssimp(ck);
        matrix_free(AM2);
    }
    matrix_free(M);

    // charpoly = v^n + c[1] v^(n-1) + ... + c[n]
    Sym **terms = (Sym **) malloc((n + 1) * sizeof(Sym *));
    size_t nt = 0;
    for (size_t k = 0; k <= n; k++)
    {
        size_t power = n - k;
        if (zed(c[k])) continue;
        Sym *p = (power == 0) ? S(1) : (power == 1 ? sym_var(v) : sym_pow(sym_var(v), S((int64_t) power)));
        terms[nt++] = ssimp(sym_mul(sym_ref(c[k]), p));
    }
    Sym *res = nt ? sym_add_n(terms, nt) : S(0);
    free(terms);
    for (size_t k = 0; k <= n; k++) sym_free(c[k]);
    free(c);
    return ssimp(res);
}

// ============================================================================
// Decompositions
// ============================================================================

bool matrix_lu(const Matrix *a, Matrix **L, Matrix **U, Matrix **P)
{
    if (L) *L = NULL;
    if (U) *U = NULL;
    if (P) *P = NULL;
    if (!a || a->rows != a->cols) return false;
    size_t n = a->rows;

    Matrix *m = matrix_copy(a);
    Matrix *l = matrix_identity(n);
    Matrix *perm = matrix_identity(n);
    int sign = 1;

    for (size_t k = 0; k < n; k++)
    {
        if (zed(m->e[k * n + k]))
        {
            size_t swap = k + 1;
            while (swap < n && zed(m->e[swap * n + k])) swap++;
            if (swap >= n) { matrix_free(m); matrix_free(l); matrix_free(perm); return false; }
            for (size_t j = 0; j < n; j++)
            {
                Sym *t = m->e[k * n + j]; m->e[k * n + j] = m->e[swap * n + j]; m->e[swap * n + j] = t;
                t = perm->e[k * n + j]; perm->e[k * n + j] = perm->e[swap * n + j]; perm->e[swap * n + j] = t;
            }
            sign = -sign;
        }
        for (size_t i = k + 1; i < n; i++)
        {
            Sym *factor = sym_div(sym_ref(m->e[i * n + k]), sym_ref(m->e[k * n + k]));
            factor = ssimp(factor);
            matrix_set(l, i, k, sym_ref(factor));
            for (size_t j = k; j < n; j++)
            {
                Sym *prod = sym_mul(sym_ref(factor), sym_ref(m->e[k * n + j]));
                Sym *v = sym_sub(sym_ref(m->e[i * n + j]), prod);
                matrix_set(m, i, j, ssimp(v));
            }
        }
    }
    (void) sign;

    Matrix *u = matrix_new(n, n);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            matrix_set(u, i, j, sym_ref(m->e[i * n + j]));
    matrix_free(m);
    if (L) *L = l; else matrix_free(l);
    if (U) *U = u; else matrix_free(u);
    if (P) *P = perm; else matrix_free(perm);
    return true;
}

bool matrix_qr(const Matrix *a, Matrix **Q, Matrix **R)
{
    if (Q) *Q = NULL;
    if (R) *R = NULL;
    if (!a) return false;
    size_t m = a->rows, n = a->cols;
    if (n == 0) return false;

    Matrix *q = matrix_new(m, n);
    Matrix *r = matrix_new(n, n);
    bool ok = true;

    for (size_t j = 0; j < n && ok; j++)
    {
        size_t mlen = m;
        Sym **comp = (Sym **) malloc((mlen ? mlen : 1) * sizeof(Sym *));
        for (size_t i = 0; i < mlen; i++) comp[i] = sym_ref(a->e[i * n + j]);

        for (size_t k = 0; k < j; k++)
        {
            // r_kj = <q_k, a_j>
            Sym **terms = (Sym **) malloc(mlen * sizeof(Sym *));
            for (size_t i = 0; i < mlen; i++)
                terms[i] = sym_mul(sym_ref(q->e[i * n + k]), sym_ref(a->e[i * n + j]));
            Sym *dot = mlen ? sym_add_n(terms, mlen) : S(0);
            free(terms);
            dot = ssimp(dot);
            matrix_set(r, k, j, sym_ref(dot));
            for (size_t i = 0; i < mlen; i++)
            {
                Sym *prod = sym_mul(sym_ref(dot), sym_ref(q->e[i * n + k]));
                Sym *nv = sym_sub(comp[i], prod); // consumes comp[i]
                comp[i] = ssimp(nv);
            }
            sym_free(dot);
        }

        Sym **nterms = (Sym **) malloc(mlen * sizeof(Sym *));
        for (size_t i = 0; i < mlen; i++)
            nterms[i] = sym_mul(sym_ref(comp[i]), sym_ref(comp[i]));
        Sym *norm2 = mlen ? sym_add_n(nterms, mlen) : S(0);
        free(nterms);
        norm2 = ssimp(norm2);
        if (zed(norm2))
        {
            ok = false;
            for (size_t i = 0; i < mlen; i++) sym_free(comp[i]);
            free(comp);
            sym_free(norm2);
            break;
        }
        Sym *norm = ssimp(sym_sqrt(norm2));
        matrix_set(r, j, j, sym_ref(norm));
        for (size_t i = 0; i < mlen; i++)
        {
            Sym *qv = sym_div(comp[i], sym_ref(norm));
            matrix_set(q, i, j, ssimp(qv));
        }
        sym_free(norm);
        free(comp);
    }

    if (!ok)
    {
        matrix_free(q);
        matrix_free(r);
        return false;
    }
    if (Q) *Q = q; else matrix_free(q);
    if (R) *R = r; else matrix_free(r);
    return true;
}

Matrix *matrix_solve(const Matrix *A, const Matrix *b, bool *ok)
{
    if (ok) *ok = false;
    if (!A || !b || A->rows != b->rows) return NULL;
    size_t n = A->cols;
    size_t rhs = b->cols;
    Matrix *aug = matrix_new(A->rows, n + rhs);
    for (size_t i = 0; i < A->rows; i++)
    {
        for (size_t j = 0; j < n; j++)
            matrix_set(aug, i, j, j < A->cols ? sym_ref(A->e[i * A->cols + j]) : S(0));
        for (size_t j = 0; j < rhs; j++)
            matrix_set(aug, i, n + j, sym_ref(b->e[i * rhs + j]));
    }
    Matrix *r = rref_pivots(aug, NULL, NULL, NULL);
    matrix_free(aug);

    // Inconsistent when a row is 0...0 | nonzero.
    for (size_t i = 0; i < r->rows; i++)
    {
        bool all_zero = true;
        for (size_t j = 0; j < n; j++) if (!zed(r->e[i * r->cols + j])) { all_zero = false; break; }
        if (all_zero)
        {
            for (size_t j = 0; j < rhs; j++)
                if (!zed(r->e[i * r->cols + n + j]))
                {
                    matrix_free(r);
                    return NULL;
                }
        }
    }

    Matrix *x = matrix_new(n, rhs);
    for (size_t i = 0; i < n && i < r->rows; i++)
    {
        // Find the pivot column of row i.
        size_t pc = n;
        for (size_t j = 0; j < n; j++)
            if (!zed(r->e[i * r->cols + j])) { pc = j; break; }
        if (pc == n) continue;
        for (size_t j = 0; j < rhs; j++)
            matrix_set(x, pc, j, sym_ref(r->e[i * r->cols + n + j]));
    }
    matrix_free(r);
    if (ok) *ok = true;
    return x;
}

// ============================================================================
// Nullspace
// ============================================================================

static Matrix *nullspace(const Matrix *A, bool *ok)
{
    if (ok) *ok = false;
    size_t cols = A->cols;
    size_t *pivots = NULL;
    size_t npiv = 0;
    Matrix *r = rref_pivots(A, &pivots, &npiv, NULL);

    bool *is_pivot = (bool *) calloc(cols ? cols : 1, sizeof(bool));
    for (size_t i = 0; i < npiv; i++) if (pivots[i] < cols) is_pivot[pivots[i]] = true;

    Matrix *basis = matrix_new(cols, cols ? cols - npiv : 0);
    size_t col = 0;
    for (size_t f = 0; f < cols; f++)
    {
        if (is_pivot[f]) continue;
        // free variable f = 1
        matrix_set(basis, f, col, S(1));
        for (size_t i = 0; i < npiv; i++)
        {
            size_t pc = pivots[i];
            Sym *val = r->e[i * cols + f];
            matrix_set(basis, pc, col, ssimp(sym_neg(sym_ref(val))));
        }
        col++;
    }
    free(is_pivot);
    free(pivots);
    matrix_free(r);
    if (ok) *ok = true;
    return basis;
}

// ============================================================================
// Spectral theory
// ============================================================================

static void push_sym(Sym ***arr, size_t *n, size_t *cap, Sym *v)
{
    if (*n >= *cap)
    {
        *cap = *cap ? *cap * 2 : 8;
        *arr = (Sym **) realloc(*arr, *cap * sizeof(Sym *));
    }
    (*arr)[(*n)++] = v;
}

static void durand_kerner(const double *coeff, size_t deg, double *re, double *im)
{
    // coeff[0..deg], coeff[0] = leading (assumed nonzero)
    for (size_t i = 0; i < deg; i++)
    {
        double ang = 2.0 * M_PI * (double) i / (double) deg + 0.4;
        double rad = 0.4 + 0.9 * fabs(coeff[deg] / coeff[0]);
        re[i] = rad * cos(ang);
        im[i] = rad * sin(ang);
    }

    for (int iter = 0; iter < 500; iter++)
    {
        double maxdelta = 0.0;
        for (size_t i = 0; i < deg; i++)
        {
            double zr = re[i], zi = im[i];
            double pr = coeff[0], pi = 0.0;
            for (size_t j = 1; j <= deg; j++)
            {
                double nr = pr * zr - pi * zi + coeff[j];
                double ni = pr * zi + pi * zr;
                pr = nr; pi = ni;
            }
            double dr = 1.0, di = 0.0;
            for (size_t j = 0; j < deg; j++)
            {
                if (j == i) continue;
                double ar = zr - re[j], ai = zi - im[j];
                double nr = dr * ar - di * ai;
                double ni = dr * ai + di * ar;
                dr = nr; di = ni;
            }
            double den = dr * dr + di * di;
            if (den < 1e-300) continue;
            double qr = (pr * dr + pi * di) / den;
            double qi = (pi * dr - pr * di) / den;
            double delta = sqrt(qr * qr + qi * qi);
            if (delta > maxdelta) maxdelta = delta;
            re[i] = zr - qr;
            im[i] = zi - qi;
        }
        if (maxdelta < 1e-13) break;
    }
}

Sym *matrix_eigenvalues(const Matrix *a)
{
    if (!a || a->rows != a->cols) return sym_list(NULL, 0);
    size_t n = a->rows;
    Sym **vals = NULL;
    size_t nv = 0, cap = 0;

    Sym *cp = matrix_charpoly(a, "x");
    bool ok = false;
    QPoly *p = sym_to_qpoly(cp, "x", &ok);
    sym_free(cp);

    if (ok && p)
    {
        QPoly *cur = qp_copy(p);
        // Rational roots with multiplicity.
        bool progress = true;
        while (progress && cur->deg > 0)
        {
            progress = false;
            size_t nr = 0;
            BigRat **roots = qpoly_rational_roots(cur, &nr);
            if (roots && nr > 0)
            {
                BigRat *r = bq_copy(roots[0]);
                for (size_t i = 0; i < nr; i++) bq_free(roots[i]);
                free(roots);
                BigRat *neg = bq_neg(r);
                BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
                c[0] = neg;
                c[1] = bq_from_i64(1, 1);
                QPoly *lin = qp_from_coeffs(c, 2);
                bq_free(c[0]); bq_free(c[1]); free(c);
                bool divided = true;
                while (divided && cur->deg > 0)
                {
                    QPoly *q = NULL, *rem = NULL;
                    qp_divmod(cur, lin, &q, &rem);
                    if (rem->is_zero)
                    {
                        push_sym(&vals, &nv, &cap, sym_num(ex_from_q(r)));
                        qp_free(cur);
                        cur = q;
                        divided = true;
                        progress = true;
                    }
                    else
                    {
                        qp_free(q);
                        divided = false;
                    }
                    qp_free(rem);
                }
                qp_free(lin);
                bq_free(r);
            }
        }
        if (cur->deg == 2)
        {
            BigRat *aa = cur->coeffs[2], *bb = cur->coeffs[1], *cc = cur->coeffs[0];
            Sym *A = sym_num(ex_from_q(aa));
            Sym *B = sym_num(ex_from_q(bb));
            Sym *C = sym_num(ex_from_q(cc));
            Sym *disc = sym_sub(sym_mul(sym_ref(B), sym_ref(B)),
                                sym_mul(sym_mul(S(4), sym_ref(A)), sym_ref(C)));
            disc = ssimp(disc);
            Sym *sq = sym_sqrt(sym_ref(disc));
            Sym *den1 = sym_mul(S(2), sym_ref(A));
            Sym *den2 = sym_mul(S(2), A);
            Sym *nb1 = sym_neg(sym_ref(B));
            Sym *nb2 = sym_neg(B);
            Sym *r1 = ssimp(sym_div(sym_add(nb1, sym_ref(sq)), den1));
            Sym *r2 = ssimp(sym_div(sym_sub(nb2, sq), den2));
            push_sym(&vals, &nv, &cap, r1);
            push_sym(&vals, &nv, &cap, r2);
            sym_free(disc);
            qp_free(cur);
        }
        else if (cur->deg > 0)
        {
            // Remaining factor: numerical roots (explicitly approximate).
            size_t deg = cur->deg;
            double *co = (double *) malloc((deg + 1) * sizeof(double));
            for (size_t i = 0; i <= deg; i++) co[i] = bq_to_double(cur->coeffs[deg - i]);
            double *re = (double *) malloc(deg * sizeof(double));
            double *im = (double *) malloc(deg * sizeof(double));
            durand_kerner(co, deg, re, im);
            for (size_t i = 0; i < deg; i++)
            {
                if (fabs(im[i]) < 1e-9) push_sym(&vals, &nv, &cap, sym_float(re[i]));
                else
                {
                    BigRat *rr = NULL;
                    char buf[64];
                    snprintf(buf, sizeof(buf), "%.17g", re[i]);
                    rr = bq_from_str(buf);
                    char buf2[64];
                    snprintf(buf2, sizeof(buf2), "%.17g", im[i]);
                    BigRat *ii = bq_from_str(buf2);
                    ExactComplex *cx = cx_new(rr, ii);
                    push_sym(&vals, &nv, &cap, sym_num(ex_from_cx(cx)));
                    cx_free(cx);
                    bq_free(rr);
                    bq_free(ii);
                }
            }
            free(co); free(re); free(im);
            qp_free(cur);
        }
        else qp_free(cur);
        qp_free(p);
    }
    else
    {
        if (p) qp_free(p);
        // Non-rational coefficients: numerical eigenvalues.
        size_t deg = n;
        Matrix *A = matrix_new(n, n);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                matrix_set(A, i, j, sym_ref(a->e[i * n + j]));
        double *co = (double *) malloc((deg + 1) * sizeof(double));
        // Build charpoly numerically via Faddeev on doubles is overkill; use
        // characteristic polynomial coefficients from the symbolic expression
        // evaluated numerically with a polynomial fit through det(A - t I).
        // Simpler: power iteration-free QR algorithm is unnecessary here; use
        // the symbolic charpoly evaluated at points and interpolate.
        Sym *cp2 = matrix_charpoly(a, "x");
        bool ok2 = false;
        QPoly *qp2 = sym_to_qpoly(cp2, "x", &ok2);
        sym_free(cp2);
        if (ok2 && qp2)
        {
            for (size_t i = 0; i <= deg; i++) co[i] = bq_to_double(qp2->coeffs[deg - i]);
            double *re = (double *) malloc(deg * sizeof(double));
            double *im = (double *) malloc(deg * sizeof(double));
            durand_kerner(co, deg, re, im);
            for (size_t i = 0; i < deg; i++) push_sym(&vals, &nv, &cap, sym_float(re[i]));
            free(re); free(im);
            qp_free(qp2);
        }
        else if (qp2) qp_free(qp2);
        free(co);
        matrix_free(A);
    }

    // sym_list takes ownership of the array.
    return sym_list(vals, nv);
}

Matrix *matrix_eigenvectors(const Matrix *a, bool *ok)
{
    if (ok) *ok = false;
    if (!a || a->rows != a->cols) return NULL;
    size_t n = a->rows;

    Sym *ev = matrix_eigenvalues(a);
    size_t cols = 0;
    Matrix *result = matrix_new(n, 0);

    for (size_t k = 0; k < ev->nargs; k++)
    {
        Sym *lambda = ev->args[k];
        Matrix *shifted = matrix_new(n, n);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
            {
                Sym *v = sym_ref(a->e[i * n + j]);
                if (i == j) v = ssimp(sym_sub(v, sym_ref(lambda)));
                matrix_set(shifted, i, j, v);
            }
        bool nok = false;
        Matrix *ns = nullspace(shifted, &nok);
        matrix_free(shifted);
        if (nok)
        {
            size_t add = ns->cols;
            Matrix *grown = matrix_new(n, cols + add);
            for (size_t i = 0; i < n; i++)
            {
                for (size_t j = 0; j < cols; j++)
                    matrix_set(grown, i, j, sym_ref(result->e[i * cols + j]));
                for (size_t j = 0; j < add; j++)
                    matrix_set(grown, i, cols + j, sym_ref(ns->e[i * add + j]));
            }
            matrix_free(result);
            result = grown;
            cols += add;
        }
        matrix_free(ns);
    }
    sym_free(ev);

    if (cols == n && ok) *ok = true;
    return result;
}

Sym *matrix_minimal_polynomial(const Matrix *a, const char *var)
{
    const char *v = var ? var : "x";
    if (!a || a->rows != a->cols) return sym_int(0);
    size_t n = a->rows;
    if (n == 0) return S(1);

    // Vectorise powers of A and find the first linear dependence.
    size_t N = n * n;
    Matrix *powers[32];
    if (n > 32) return matrix_charpoly(a, v);
    powers[0] = matrix_identity(n);
    for (size_t k = 1; k <= n; k++) powers[k] = matrix_mul(a, powers[k - 1]);

    for (size_t k = 1; k <= n; k++)
    {
        // Columns: vec(A^0) ... vec(A^{k-1}), RHS: -vec(A^k)
        Matrix *M = matrix_new(N, k);
        Matrix *b = matrix_new(N, 1);
        for (size_t i = 0; i < N; i++)
        {
            for (size_t j = 0; j < k; j++)
                matrix_set(M, i, j, sym_ref(powers[j]->e[i]));
            matrix_set(b, i, 0, ssimp(sym_neg(sym_ref(powers[k]->e[i]))));
        }
        bool okc = false;
        Matrix *sol = matrix_solve(M, b, &okc);
        matrix_free(M);
        matrix_free(b);
        if (okc && sol)
        {
            // Check the solution actually satisfies the system.
            bool good = true;
            for (size_t i = 0; i < N && good; i++)
            {
                Sym **terms = (Sym **) malloc((k + 1) * sizeof(Sym *));
                size_t nt = 0;
                for (size_t j = 0; j < k; j++)
                    terms[nt++] = sym_mul(sym_ref(powers[j]->e[i]), sym_ref(sol->e[j]));
                terms[nt++] = sym_ref(powers[k]->e[i]);
                Sym *sum = sym_add_n(terms, nt);
                free(terms);
                Sym *s2 = ssimp(sum);
                if (!zed(s2)) good = false;
                sym_free(s2);
            }
            if (good)
            {
                Sym **terms = (Sym **) malloc((k + 1) * sizeof(Sym *));
                for (size_t j = 0; j < k; j++)
                {
                    size_t pw = j; // coefficient of x^j
                    Sym *p = (pw == 0) ? S(1) : (pw == 1 ? sym_var(v) : sym_pow(sym_var(v), S((int64_t) pw)));
                    terms[j] = ssimp(sym_mul(sym_ref(sol->e[j]), p));
                }
                Sym *lead = (k == 1) ? sym_var(v) : sym_pow(sym_var(v), S((int64_t) k));
                terms[k] = lead;
                Sym *poly = sym_add_n(terms, k + 1);
                free(terms);
                matrix_free(sol);
                for (size_t j = 0; j <= n; j++) matrix_free(powers[j]);
                return ssimp(poly);
            }
            matrix_free(sol);
        }
    }

    for (size_t j = 0; j <= n; j++) matrix_free(powers[j]);
    return matrix_charpoly(a, v);
}

bool matrix_jordan(const Matrix *a, const char *var, Matrix **J, Matrix **P)
{
    const char *v = var ? var : "x";
    if (J) *J = NULL;
    if (P) *P = NULL;
    if (!a || a->rows != a->cols) return false;
    size_t n = a->rows;
    if (n == 0) { if (J) *J = matrix_new(0, 0); if (P) *P = matrix_new(0, 0); return true; }

    Sym *cp = matrix_charpoly(a, v);
    bool ok = false;
    QPoly *p = sym_to_qpoly(cp, "x", &ok);
    sym_free(cp);
    if (!ok || !p) { if (p) qp_free(p); return false; }

    // Rational roots with multiplicities.
    Sym **roots = NULL;
    size_t nr = 0, capr = 0;
    QPoly *cur = qp_copy(p);
    bool progress = true;
    while (progress && cur->deg > 0)
    {
        progress = false;
        size_t cnt = 0;
        BigRat **rs = qpoly_rational_roots(cur, &cnt);
        if (rs && cnt > 0)
        {
            BigRat *r = bq_copy(rs[0]);
            for (size_t i = 0; i < cnt; i++) bq_free(rs[i]);
            free(rs);
            BigRat *neg = bq_neg(r);
            BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
            c[0] = neg; c[1] = bq_from_i64(1, 1);
            QPoly *lin = qp_from_coeffs(c, 2);
            bq_free(c[0]); bq_free(c[1]); free(c);
            bool divided = true;
            while (divided && cur->deg > 0)
            {
                QPoly *q = NULL, *rem = NULL;
                qp_divmod(cur, lin, &q, &rem);
                if (rem->is_zero)
                {
                    push_sym(&roots, &nr, &capr, sym_num(ex_from_q(r)));
                    qp_free(cur);
                    cur = q;
                    divided = true;
                    progress = true;
                }
                else { qp_free(q); divided = false; }
                qp_free(rem);
            }
            qp_free(lin);
            bq_free(r);
        }
    }
    bool split = (cur->deg == 0);
    qp_free(cur);
    qp_free(p);
    if (!split) { for (size_t i = 0; i < nr; i++) sym_free(roots[i]); free(roots); return false; }

    // Build the Jordan matrix from distinct roots and their nullities.
    size_t *used = (size_t *) calloc(nr ? nr : 1, sizeof(size_t));
    Matrix *jmat = matrix_new(n, n);
    size_t row = 0;
    for (size_t i = 0; i < nr; i++)
    {
        if (used[i]) continue;
        Sym *lambda = roots[i];
        size_t mult = 0;
        for (size_t j = i; j < nr; j++)
            if (equiv(roots[j], lambda)) { used[j] = 1; mult++; }

        // nullities of (A - lambda I)^k, k = 1..mult
        Matrix *N = matrix_new(n, n);
        for (size_t r = 0; r < n; r++)
            for (size_t c = 0; c < n; c++)
            {
                Sym *e = sym_ref(a->e[r * n + c]);
                if (r == c) e = ssimp(sym_sub(e, sym_ref(lambda)));
                matrix_set(N, r, c, e);
            }
        size_t *nullity = (size_t *) calloc(mult + 1, sizeof(size_t));
        Matrix *powers[64];
        powers[0] = matrix_identity(n);
        for (size_t k = 1; k <= mult && k < 64; k++) powers[k] = matrix_mul(N, powers[k - 1]);
        for (size_t k = 1; k <= mult && k < 64; k++) nullity[k] = n - matrix_rank(powers[k]);

        // Number of blocks of size exactly k.
        for (size_t k = mult; k >= 1; k--)
        {
            size_t prev = k >= 2 ? nullity[k - 1] : 0;
            size_t cur_ = nullity[k];
            size_t next = (k + 1 <= mult) ? nullity[k + 1] : cur_;
            long count = (long) (cur_ - prev) - (long) (next - cur_);
            if (count < 0) count = 0;
            for (long b = 0; b < count; b++)
            {
                for (size_t t = 0; t < k; t++)
                {
                    matrix_set(jmat, row + t, row + t, sym_ref(lambda));
                    if (t + 1 < k) matrix_set(jmat, row + t, row + t + 1, S(1));
                }
                row += k;
            }
        }
        free(nullity);
        for (size_t k = 0; k <= mult && k < 64; k++) matrix_free(powers[k]);
        matrix_free(N);
    }
    free(used);
    for (size_t i = 0; i < nr; i++) sym_free(roots[i]);
    free(roots);

    // Solve A P = P J for P, then pick an invertible solution.
    size_t N = n * n;
    Matrix *sys = matrix_new(N, N);
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < n; j++)
        {
            size_t eq = i * n + j;
            for (size_t k = 0; k < n; k++)
            {
                // coefficient of P[k][j] from (A P)[i][j]
                Sym *aij = sym_ref(a->e[i * n + k]);
                Sym *old = matrix_get(sys, eq, k * n + j);
                matrix_set(sys, eq, k * n + j, ssimp(sym_add(sym_ref(old), aij)));
                // coefficient of P[i][k] from (P J)[i][j]
                Sym *jval = sym_ref(jmat->e[k * n + j]);
                if (!zed(jval))
                {
                    Sym *prev = matrix_get(sys, eq, i * n + k);
                    Sym *nv = sym_sub(sym_ref(prev), jval);
                    matrix_set(sys, eq, i * n + k, ssimp(nv));
                }
                else sym_free(jval);
            }
        }
    }

    bool nsok = false;
    Matrix *ns = nullspace(sys, &nsok);
    matrix_free(sys);
    if (!nsok || ns->cols == 0)
    {
        matrix_free(ns);
        matrix_free(jmat);
        return false;
    }

    // Try deterministic linear combinations of the nullspace basis.
    Matrix *Pmat = NULL;
    for (int attempt = 0; attempt < 12 && !Pmat; attempt++)
    {
        Matrix *cand = matrix_new(n, n);
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
            {
                Sym **terms = (Sym **) malloc(ns->cols * sizeof(Sym *));
                for (size_t b = 0; b < ns->cols; b++)
                {
                    long w = 1;
                    for (size_t e = 0; e < b; e++) w = w * (attempt + 2) % 997;
                    terms[b] = sym_mul(S((int64_t) w), sym_ref(ns->e[(i * n + j) * ns->cols + b]));
                }
                Sym *v = ns->cols ? sym_add_n(terms, ns->cols) : S(0);
                free(terms);
                matrix_set(cand, i, j, ssimp(v));
            }
        Sym *det = matrix_det(cand);
        if (!zed(det))
        {
            // verify A P = P J
            Matrix *AP = matrix_mul(a, cand);
            Matrix *PJ = matrix_mul(cand, jmat);
            bool eq = true;
            for (size_t i = 0; i < n * n && eq; i++)
                if (!equiv(AP->e[i], PJ->e[i])) eq = false;
            matrix_free(AP);
            matrix_free(PJ);
            if (eq) Pmat = cand;
        }
        sym_free(det);
        if (!Pmat) matrix_free(cand);
    }
    matrix_free(ns);
    if (!Pmat)
    {
        matrix_free(jmat);
        return false;
    }

    if (J) *J = jmat; else matrix_free(jmat);
    if (P) *P = Pmat; else matrix_free(Pmat);
    return true;
}

// ============================================================================
// Numerical decompositions
// ============================================================================

Sym *matrix_svd_values(const Matrix *a)
{
    Matrix *U = NULL, *Sm = NULL, *V = NULL;
    bool ok = false;
    matrix_svd(a, &U, &Sm, &V, &ok);
    if (U) matrix_free(U);
    if (V) matrix_free(V);
    Sym **vals = NULL;
    size_t nv = 0, cap = 0;
    if (Sm)
    {
        for (size_t i = 0; i < Sm->rows && i < Sm->cols; i++)
            push_sym(&vals, &nv, &cap, sym_ref(Sm->e[i * Sm->cols + i]));
        matrix_free(Sm);
    }
    // sym_list takes ownership of the array.
    return sym_list(vals, nv);
}

static void svd_dense(const double *A, size_t m, size_t n, double **Uout, double **Sout, double **Vout)
{
    // One-sided Jacobi on A (m >= n) or on A^T (m < n).
    bool transposed = (m < n);
    size_t rows = transposed ? n : m;
    size_t cols = transposed ? m : n;

    double *B = (double *) malloc(rows * cols * sizeof(double));
    for (size_t i = 0; i < rows; i++)
        for (size_t j = 0; j < cols; j++)
            B[i * cols + j] = transposed ? A[j * n + i] : A[i * n + j];

    double *V = (double *) calloc(cols * cols, sizeof(double));
    for (size_t i = 0; i < cols; i++) V[i * cols + i] = 1.0;

    for (int sweep = 0; sweep < 80; sweep++)
    {
        double off = 0.0;
        for (size_t p = 0; p < cols; p++)
        {
            for (size_t q = p + 1; q < cols; q++)
            {
                double alpha = 0, beta = 0, gamma = 0;
                for (size_t i = 0; i < rows; i++)
                {
                    double x = B[i * cols + p], y = B[i * cols + q];
                    alpha += x * x; beta += y * y; gamma += x * y;
                }
                if (fabs(gamma) < 1e-15 * sqrt(alpha * beta) || alpha == 0 || beta == 0) continue;
                off += fabs(gamma);
                double zeta = (beta - alpha) / (2.0 * gamma);
                double t = (zeta >= 0 ? 1.0 : -1.0) / (fabs(zeta) + sqrt(1.0 + zeta * zeta));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = c * t;
                for (size_t i = 0; i < rows; i++)
                {
                    double x = B[i * cols + p], y = B[i * cols + q];
                    B[i * cols + p] = c * x - s * y;
                    B[i * cols + q] = s * x + c * y;
                }
                for (size_t i = 0; i < cols; i++)
                {
                    double x = V[i * cols + p], y = V[i * cols + q];
                    V[i * cols + p] = c * x - s * y;
                    V[i * cols + q] = s * x + c * y;
                }
            }
        }
        if (off < 1e-14) break;
    }

    // Singular values = column norms, sorted descending.
    double *sigma = (double *) malloc(cols * sizeof(double));
    size_t *order = (size_t *) malloc(cols * sizeof(size_t));
    for (size_t j = 0; j < cols; j++)
    {
        double s = 0;
        for (size_t i = 0; i < rows; i++) s += B[i * cols + j] * B[i * cols + j];
        sigma[j] = sqrt(s);
        order[j] = j;
    }
    for (size_t i = 0; i < cols; i++)
        for (size_t j = i + 1; j < cols; j++)
            if (sigma[order[j]] > sigma[order[i]])
            {
                size_t t = order[i]; order[i] = order[j]; order[j] = t;
            }

    // U columns = B columns normalised; keep the original orientation.
    double *U = (double *) calloc(rows * cols, sizeof(double));
    for (size_t k = 0; k < cols; k++)
    {
        size_t j = order[k];
        double s = sigma[j];
        for (size_t i = 0; i < rows; i++)
            U[i * cols + k] = s > 1e-14 ? B[i * cols + j] / s : 0.0;
    }
    double *V2 = (double *) calloc(cols * cols, sizeof(double));
    for (size_t k = 0; k < cols; k++)
    {
        size_t j = order[k];
        for (size_t i = 0; i < cols; i++) V2[i * cols + k] = V[i * cols + j];
    }
    double *S = (double *) calloc(cols * cols, sizeof(double));
    for (size_t k = 0; k < cols; k++) S[k * cols + k] = sigma[order[k]];

    free(B); free(V); free(sigma); free(order);

    if (!transposed)
    {
        *Uout = U;       // rows x cols = m x n
        *Sout = S;
        *Vout = V2;
    }
    else
    {
        // A^T = U2 S V2^T  =>  A = V2 S U2^T
        *Uout = V2;      // m x m
        *Sout = S;
        *Vout = U;       // n x n (rows x cols with rows=n)
    }
}

Matrix *matrix_svd(const Matrix *a, Matrix **U, Matrix **S, Matrix **V, bool *ok)
{
    if (ok) *ok = false;
    if (U) *U = NULL;
    if (S) *S = NULL;
    if (V) *V = NULL;
    if (!a) return NULL;

    size_t m = a->rows, n = a->cols;
    double *A = (double *) malloc(m * n * sizeof(double));
    for (size_t i = 0; i < m * n; i++) A[i] = dbl(a->e[i]);

    double *Ud = NULL, *Sd = NULL, *Vd = NULL;
    svd_dense(A, m, n, &Ud, &Sd, &Vd);
    free(A);

    size_t k = m < n ? m : n;
    Matrix *Um = matrix_new(m, k);
    Matrix *Sm = matrix_new(k, k);
    Matrix *Vm = matrix_new(n, k);

    // svd_dense always reports thin factors with column stride k:
    //   m >= n: U (m x n), S (n x n), V (n x n)
    //   m <  n: U (m x m), S (m x m), V (n x m)
    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < k; j++)
            matrix_set(Um, i, j, sym_float(Ud[i * k + j]));
    for (size_t i = 0; i < k; i++)
        matrix_set(Sm, i, i, sym_float(Sd[i * k + i]));
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < k; j++)
            matrix_set(Vm, i, j, sym_float(Vd[i * k + j]));

    free(Ud); free(Sd); free(Vd);
    if (U) *U = Um; else matrix_free(Um);
    if (S) *S = Sm; else matrix_free(Sm);
    if (V) *V = Vm; else matrix_free(Vm);
    if (ok) *ok = true;
    return Sm; // convenience: return S
}

Matrix *matrix_conjugate_gradient(const Matrix *A, const Matrix *b, int max_iter)
{
    if (!A || !b || A->rows != A->cols || b->rows != A->rows || b->cols != 1) return NULL;
    size_t n = A->rows;

    double *a = (double *) malloc(n * n * sizeof(double));
    double *rhs = (double *) malloc(n * sizeof(double));
    for (size_t i = 0; i < n * n; i++) a[i] = dbl(A->e[i]);
    for (size_t i = 0; i < n; i++) rhs[i] = dbl(b->e[i]);

    double *x = (double *) calloc(n, sizeof(double));
    double *r = (double *) malloc(n * sizeof(double));
    double *p = (double *) malloc(n * sizeof(double));
    double *Ap = (double *) malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) { r[i] = rhs[i]; p[i] = r[i]; }
    double rsold = 0;
    for (size_t i = 0; i < n; i++) rsold += r[i] * r[i];

    for (int it = 0; it < max_iter && rsold > 1e-24; it++)
    {
        for (size_t i = 0; i < n; i++)
        {
            double s = 0;
            for (size_t j = 0; j < n; j++) s += a[i * n + j] * p[j];
            Ap[i] = s;
        }
        double pAp = 0;
        for (size_t i = 0; i < n; i++) pAp += p[i] * Ap[i];
        if (fabs(pAp) < 1e-300) break;
        double alpha = rsold / pAp;
        for (size_t i = 0; i < n; i++)
        {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }
        double rsnew = 0;
        for (size_t i = 0; i < n; i++) rsnew += r[i] * r[i];
        double beta = rsnew / rsold;
        for (size_t i = 0; i < n; i++) p[i] = r[i] + beta * p[i];
        rsold = rsnew;
    }

    Matrix *res = matrix_new(n, 1);
    for (size_t i = 0; i < n; i++) matrix_set(res, i, 0, sym_float(x[i]));
    free(a); free(rhs); free(x); free(r); free(p); free(Ap);
    return res;
}
