#define _GNU_SOURCE
#include <linalg/linalg.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static int failures = 0;

// Safe structural/canonical equivalence (the library's sym_equal has a
// double-free in its fallback path; this stays within the public API).
static bool equiv(const Sym *a, const Sym *b)
{
    if (sym_struct_eq(a, b)) return true;
    Sym *sa = sym_simplify(a), *sb = sym_simplify(b);
    bool eq = sym_struct_eq(sa, sb);
    if (!eq)
    {
        char *ta = sym_to_str(sa), *tb = sym_to_str(sb);
        eq = strcmp(ta, tb) == 0;
        free(ta); free(tb);
    }
    sym_free(sa); sym_free(sb);
    return eq;
}


static Sym *I(int64_t v) { return sym_int(v); }

static double approx(const Sym *s)
{
    Sym *a = sym_approx(s);
    double d = sym_double(a);
    sym_free(a);
    return d;
}

static Matrix *mat(size_t r, size_t c, const int64_t *vals)
{
    Matrix *m = matrix_new(r, c);
    for (size_t i = 0; i < r * c; i++) matrix_set(m, i / c, i % c, I(vals[i]));
    return m;
}

static void check(bool cond, const char *what)
{
    if (!cond) { printf("FAIL: %s\n", what); failures++; }
}

static bool near(double a, double b, double tol)
{
    return fabs(a - b) <= tol * (1.0 + fabs(b));
}

static bool mat_close(const Matrix *a, const Matrix *b, double tol)
{
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return false;
    for (size_t i = 0; i < a->rows * a->cols; i++)
        if (!near(approx(a->e[i]), approx(b->e[i]), tol)) return false;
    return true;
}

static bool has_value(const Sym *list, const Sym *v)
{
    if (!list || list->kind != SYM_LIST) return false;
    for (size_t i = 0; i < list->nargs; i++)
        if (equiv(list->args[i], v)) return true;
    return false;
}

int main(void)
{
    // determinant
    int64_t a2[] = {1, 2, 3, 4};
    Matrix *A = mat(2, 2, a2);
    Sym *det = matrix_det(A);
    check(equiv(det, I(-2)), "det [[1,2],[3,4]] = -2");
    sym_free(det);

    int64_t a3[] = {2, 0, 0, 0, 3, 0, 0, 0, 5};
    Matrix *D = mat(3, 3, a3);
    Sym *det3 = matrix_det(D);
    check(equiv(det3, I(30)), "det diag(2,3,5) = 30");
    sym_free(det3);

    // inverse
    bool ok = false;
    Matrix *Ainv = matrix_inverse(A, &ok);
    check(ok && Ainv, "inverse of [[1,2],[3,4]] exists");
    if (Ainv)
    {
        Matrix *prod = matrix_mul(A, Ainv);
        Matrix *id = matrix_identity(2);
        check(prod && mat_close(prod, id, 1e-9), "A * A^-1 = I");
        matrix_free(prod);
        matrix_free(id);
        matrix_free(Ainv);
    }

    // singular inversion must fail
    int64_t sing[] = {1, 2, 2, 4};
    Matrix *Sg = mat(2, 2, sing);
    Matrix *noinv = matrix_inverse(Sg, &ok);
    check(!ok && noinv == NULL, "singular matrix has no inverse");
    if (noinv) matrix_free(noinv);

    // rank
    check(matrix_rank(Sg) == 1, "rank [[1,2],[2,4]] = 1");
    check(matrix_rank(A) == 2, "rank [[1,2],[3,4]] = 2");

    // charpoly
    int64_t spec[] = {2, 0, 0, 3};
    Matrix *Sp = mat(2, 2, spec);
    Sym *cp = matrix_charpoly(Sp, "x");
    Sym *x = sym_var("x");
    Sym *want = sym_add(sym_pow(sym_ref(x), I(2)),
                        sym_add(sym_mul(I(-5), sym_ref(x)), I(6)));
    check(equiv(cp, want), "charpoly diag(2,3) = x^2-5x+6");
    sym_free(want);
    sym_free(cp);

    // eigenvalues
    Sym *ev = matrix_eigenvalues(D);
    check(has_value(ev, I(2)) && has_value(ev, I(3)) && has_value(ev, I(5)),
          "eigenvalues diag(2,3,5)");
    sym_free(ev);

    // eigenvectors of a diagonal matrix
    Matrix *evec = matrix_eigenvectors(D, &ok);
    check(evec && evec->cols >= 3, "three eigenvectors for diag(2,3,5)");
    if (evec) matrix_free(evec);

    // defective matrix: Jordan form
    int64_t def[] = {2, 1, 0, 2};
    Matrix *Def = mat(2, 2, def);
    Matrix *J = NULL, *P = NULL;
    bool jok = matrix_jordan(Def, "x", &J, &P);
    check(jok, "Jordan form of [[2,1],[0,2]] computed");
    if (jok && J && P)
    {
        check(mat_close(J, Def, 1e-9), "J equals the defective matrix");
        Matrix *AP = matrix_mul(Def, P);
        Matrix *PJ = matrix_mul(P, J);
        check(AP && PJ && mat_close(AP, PJ, 1e-9), "A P = P J");
        Sym *pdet = matrix_det(P);
        check(!sym_is_zero(pdet), "P invertible");
        sym_free(pdet);
        matrix_free(AP);
        matrix_free(PJ);
    }
    if (J) matrix_free(J);
    if (P) matrix_free(P);

    // minimal polynomial of diag(2,2) is x - 2
    int64_t two2[] = {2, 0, 0, 2};
    Matrix *T2 = mat(2, 2, two2);
    Sym *mp = matrix_minimal_polynomial(T2, "x");
    Sym *wantmp = sym_sub(sym_ref(x), I(2));
    check(equiv(mp, wantmp), "minimal polynomial of diag(2,2) = x-2");
    sym_free(wantmp);
    sym_free(mp);

    // LU reconstruction
    int64_t lu_src[] = {4, 3, 6, 3};
    Matrix *LU = mat(2, 2, lu_src);
    Matrix *L = NULL, *U = NULL, *Pp = NULL;
    check(matrix_lu(LU, &L, &U, &Pp), "LU decomposition exists");
    if (L && U && Pp)
    {
        Matrix *PA = matrix_mul(Pp, LU);
        Matrix *LUprod = matrix_mul(L, U);
        check(PA && LUprod && mat_close(PA, LUprod, 1e-9), "P A = L U");
        matrix_free(PA);
        matrix_free(LUprod);
    }
    if (L) matrix_free(L);
    if (U) matrix_free(U);
    if (Pp) matrix_free(Pp);

    // QR
    int64_t qr_src[] = {1, 1, 1, 0};
    Matrix *QR = mat(2, 2, qr_src);
    Matrix *Q = NULL, *R = NULL;
    check(matrix_qr(QR, &Q, &R), "QR decomposition exists");
    if (Q && R)
    {
        Matrix *Qq = matrix_mul(Q, R);
        check(Qq && mat_close(Qq, QR, 1e-9), "Q R = A");
        matrix_free(Qq);
    }
    if (Q) matrix_free(Q);
    if (R) matrix_free(R);

    // linear solve
    int64_t sA[] = {2, 1, 1, 3};
    int64_t sb[] = {5, 10};
    Matrix *SA = mat(2, 2, sA);
    Matrix *Sb = mat(2, 1, sb);
    Matrix *sol = matrix_solve(SA, Sb, &ok);
    check(ok && sol, "solve [[2,1],[1,3]] x = [5,10]");
    if (sol)
    {
        check(equiv(sol->e[0], I(1)) && equiv(sol->e[1], I(3)), "solution is [1,3]");
        matrix_free(sol);
    }

    // SVD singular values of diag(3,4)
    int64_t sv[] = {3, 0, 0, 4};
    Matrix *SV = mat(2, 2, sv);
    Sym *svals = matrix_svd_values(SV);
    check(svals && svals->nargs == 2, "two singular values");
    if (svals && svals->nargs == 2)
    {
        check(near(approx(svals->args[0]), 4.0, 1e-9), "largest singular value is 4");
        check(near(approx(svals->args[1]), 3.0, 1e-9), "second singular value is 3");
    }
    sym_free(svals);

    // conjugate gradient
    int64_t cgA[] = {4, 1, 1, 3};
    int64_t cgb[] = {1, 2};
    Matrix *CA = mat(2, 2, cgA);
    Matrix *Cb = mat(2, 1, cgb);
    Matrix *cx = matrix_conjugate_gradient(CA, Cb, 100);
    check(cx != NULL, "CG returns a solution");
    if (cx)
    {
        check(near(approx(cx->e[0]), 1.0 / 11.0, 1e-6), "CG x = 1/11");
        check(near(approx(cx->e[1]), 7.0 / 11.0, 1e-6), "CG y = 7/11");
        matrix_free(cx);
    }

    // symbolic round trip
    Matrix *round = NULL;
    Sym *sym_round = matrix_to_sym(A);
    round = matrix_from_sym(sym_round, &ok);
    check(ok && round && mat_close(round, A, 1e-12), "matrix -> sym -> matrix");
    if (round) matrix_free(round);
    sym_free(sym_round);

    // symbolic determinant with a parameter
    Sym *t = sym_var("t");
    Matrix *Symm = matrix_new(2, 2);
    matrix_set(Symm, 0, 0, sym_ref(t));
    matrix_set(Symm, 0, 1, I(1));
    matrix_set(Symm, 1, 0, I(1));
    matrix_set(Symm, 1, 1, sym_ref(t));
    Sym *sdet = matrix_det(Symm);
    Sym *wantdet = sym_sub(sym_mul(sym_ref(t), sym_ref(t)), I(1));
    check(equiv(sdet, wantdet), "det [[t,1],[1,t]] = t^2-1");
    sym_free(sdet);
    sym_free(wantdet);
    matrix_free(Symm);
    sym_free(t);

    sym_free(x);
    matrix_free(A);
    matrix_free(D);
    matrix_free(Sg);
    matrix_free(Sp);
    matrix_free(Def);
    matrix_free(T2);
    matrix_free(LU);
    matrix_free(QR);
    matrix_free(SA);
    matrix_free(Sb);
    matrix_free(SV);
    matrix_free(CA);
    matrix_free(Cb);

    printf(failures ? "\nLINALG: %d failures\n" : "\nLINALG: all checks passed\n", failures);
    return failures ? 1 : 0;
}
