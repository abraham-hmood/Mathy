#ifndef __MATHY_SYM_AD_H__
#define __MATHY_SYM_AD_H__

// ============================================================================
// Automatic differentiation over the symbolic expression DAG.
//
// Reverse mode: one tape is built for the expression, every local partial is
// recorded from the canonical Sym constructors, and a single reverse sweep
// accumulates symbolic adjoints.  This computes all partial derivatives of a
// scalar expression in O(size of expression) symbolic operations instead of
// calling sym_diff once per variable.
//
// Forward mode: dual numbers carry one symbolic gradient vector through the
// tree; used to cross-check the reverse sweep.
//
// Hessians are nested reverse-over-reverse sweeps: the gradient expressions
// produced by the tape are themselves taped.  Every result is an exact Sym
// expression, so it can be compared with sym_diff()/sym_hessian() by
// sym_equal() and, when wanted, evaluated numerically with lower_eval().
// ============================================================================

#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

// Reverse mode.  Returns a LIST of `nvars` owned partial derivatives (in the
// order of `vars`), or NULL if the expression is not differentiable (a
// relation, list, matrix or opaque object at the top level).  When `out_grads`
// is non-NULL it receives the same `nvars` owned derivatives; the caller then
// owns both the list and the array entries and must free both.
Sym *sym_ad_grad(const Sym *expr, const char *const *vars, size_t nvars, Sym **out_grads);

// Forward mode, same contract.
Sym *sym_ad_forward(const Sym *expr, const char *const *vars, size_t nvars, Sym **out_grads);

// Hessian: an nvars x nvars MATRIX whose (i,j) entry is d^2 expr / d(var_i)d(var_j).
Sym *sym_ad_hessian(const Sym *expr, const char *const *vars, size_t nvars);

#endif
