#ifndef __MATHY_KERNEL_H__
#define __MATHY_KERNEL_H__

// ============================================================================
// A minimal trusted proof kernel: dependent type theory with
//   * propositions as types (Curry–Howard),
//   * Pi and Sigma types, universes, equality with J,
//   * natural numbers and booleans,
// normalisation by evaluation, definitional equality, and a proof checker.
//
// Every theorem the CAS proves is emitted as a term that this kernel checks.
// ============================================================================

#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct Term Term;
typedef struct Proof Proof;

// Core term constructors (all consume their arguments).
Term *term_var(const char *name);
Term *term_sort(int level);
Term *term_pi(const char *binder, Term *dom, Term *cod);
Term *term_lam(const char *binder, Term *dom, Term *body);
Term *term_app(Term *fn, Term *arg);
Term *term_sigma(const char *binder, Term *dom, Term *cod);
Term *term_pair(Term *a, Term *b);
Term *term_fst(Term *p);
Term *term_snd(Term *p);
Term *term_eq(Term *type, Term *lhs, Term *rhs);
Term *term_refl(Term *value);
Term *term_j(Term *motive, Term *base, Term *lhs, Term *rhs, Term *proof);
Term *term_nat(void);
Term *term_zero(void);
Term *term_succ(Term *n);
Term *term_natrec(Term *motive, Term *base, Term *step, Term *n);
Term *term_bool(void);
Term *term_true(void);
Term *term_false(void);
Term *term_boolrec(Term *motive, Term *iftrue, Term *iffalse, Term *b);

// ---------------------------------------------------------------------------
// Cubical fragment: path types, univalence and transport.
//
// What is implemented here, as a genuine extension of the intensional kernel
// above (it is *not* full cubical type theory):
//
//   Path  : Type -> A -> A -> Type          (non-dependent path type)
//   plam  : A -> Path A a a                 (constant path introduction)
//   papp  : Path A a b -> I -> A            (path application)
//   ua    : Equiv A B -> Path Type A B      (univalence, as an axiom/constant)
//   transport : Path Type A B -> A -> B     (transport along a type path)
//
// Computation (definitional, checked by the kernel's NbE):
//   transport (ua e) x      ==  e.fst x
//   papp (plam a) i         ==  a
//   papp (ua e) i0          ==  A
//   papp (ua e) i1          ==  B
//   transport (plam a) x    ==  x        (with type A)
//
// Equiv A B is the Sigma type (f : A -> B) (Sigma (g : B -> A) True):
// bi-invertible map data.  `ua` is a postulated constant with the beta rule
// above, not a derived theorem.
//
// Deliberately absent: dimension variables (plam bodies are closed), Glue
// types, composition/hcomp/coe, Kan filling, the univalence eta/coherence
// laws, and higher inductive types.  Transport is only for paths in a
// universe; transport in a general family (the Path eliminator) is absent.
// ---------------------------------------------------------------------------
Term *term_path(Term *type, Term *lhs, Term *rhs);
Term *term_plam(Term *body);
Term *term_papp(Term *path, Term *dim);
Term *term_ua(Term *type_a, Term *type_b, Term *equiv);
Term *term_transport(Term *path, Term *element);
Term *term_triv(void);
Term *term_i0(void);
Term *term_i1(void);
Term *term_equiv(Term *type_a, Term *type_b);

Term *term_copy(const Term *t);
void term_free(Term *t);
char *term_to_str(const Term *t);

// Logic as types
Term *prop_and(Term *a, Term *b);
Term *prop_or(Term *a, Term *b);
Term *prop_implies(Term *a, Term *b);
Term *prop_not(Term *a);
Term *prop_true(void);
Term *prop_false(void);
Term *prop_iff(Term *a, Term *b);
Term *prop_forall(const char *binder, Term *dom, Term *body);
Term *prop_exists(const char *binder, Term *dom, Term *body);
Term *prop_equal(Term *type, Term *lhs, Term *rhs);

// Kernel operations
Term *kernel_normalize(const Term *t);
bool kernel_defeq(const Term *a, const Term *b);
bool kernel_has_type(const Term *t, Term *expected, char **error);
Term *kernel_infer(const Term *t, char **error); // NULL on failure

// Proof checking and search
Proof *proof_check(const Term *statement, const Term *proof, char **error);
bool proof_is_valid(const Proof *p);
char *proof_to_str(const Proof *p);
void proof_free(Proof *p);

// A complete certificate bundles the statement, the proof term and the
// verification result.
Term *proof_statement(const Proof *p);

// Find a proof of a propositional goal (intuitionistic tableau + ring
// normalisation for arithmetic atoms).  Returns NULL with a reason on failure.
Term *kernel_prove(const Term *goal, char **error);

// Convert between kernel terms and symbolic relations.
Term *kernel_of_relation(const Sym *rel);   // x + y = y + x  ->  Eq
Term *kernel_of_sym_prop(const Sym *s);     // and/or/implies/forall/exists forms
Sym *kernel_to_sym(const Term *t);          // for printing proofs in Mathy

// A verified arithmetic fact: prove l == r by exact polynomial normalisation.
Term *kernel_prove_arithmetic(const Sym *lhs, const Sym *rhs, char **error);

#endif
