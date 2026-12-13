#ifndef __MATHY_LINALG_H__
#define __MATHY_LINALG_H__

// Exact symbolic linear algebra and spectral theory over Sym expressions.
// Matrices are dense, row-major, entries are Sym (usually exact rationals).

#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct
{
    size_t rows, cols;
    Sym **e; // row-major, owns entries
} Matrix;

Matrix *matrix_new(size_t rows, size_t cols);
Matrix *matrix_identity(size_t n);
Matrix *matrix_copy(const Matrix *m);
void matrix_free(Matrix *m);
Sym *matrix_get(const Matrix *m, size_t i, size_t j); // borrowed
void matrix_set(Matrix *m, size_t i, size_t j, Sym *v); // consumes v

// Convert to/from the language representation ([[..],[..]] or flat list).
Matrix *matrix_from_sym(const Sym *s, bool *ok);
Sym *matrix_to_sym(const Matrix *m);

Matrix *matrix_add(const Matrix *a, const Matrix *b);
Matrix *matrix_sub(const Matrix *a, const Matrix *b);
Matrix *matrix_scale(const Sym *s, const Matrix *a);
Matrix *matrix_mul(const Matrix *a, const Matrix *b);
Matrix *matrix_transpose(const Matrix *a);
Sym *matrix_trace(const Matrix *a);
Sym *matrix_det(const Matrix *a);              // fraction-free Bareiss
size_t matrix_rank(const Matrix *a);
Matrix *matrix_inverse(const Matrix *a, bool *ok);
Matrix *matrix_rref(const Matrix *a, Sym **det_out);
Sym *matrix_charpoly(const Matrix *a, const char *var); // Faddeev-LeVerrier

// Decompositions
bool matrix_lu(const Matrix *a, Matrix **L, Matrix **U, Matrix **P);
bool matrix_qr(const Matrix *a, Matrix **Q, Matrix **R);
Matrix *matrix_solve(const Matrix *A, const Matrix *b, bool *ok); // one solution

// Spectral theory
Sym *matrix_eigenvalues(const Matrix *a);          // exact list when possible
Matrix *matrix_eigenvectors(const Matrix *a, bool *ok);
Sym *matrix_minimal_polynomial(const Matrix *a, const char *var);
bool matrix_jordan(const Matrix *a, const char *var, Matrix **J, Matrix **P);

// Numerical helpers (explicitly approximate)
Sym *matrix_svd_values(const Matrix *a);
Matrix *matrix_svd(const Matrix *a, Matrix **U, Matrix **S, Matrix **V, bool *ok);
Matrix *matrix_conjugate_gradient(const Matrix *A, const Matrix *b, int max_iter);

#endif
