#ifndef __MATHY_SYM_H__
#define __MATHY_SYM_H__

// ============================================================================
// Canonical symbolic expressions.
//
// Representation invariants (maintained by every constructor):
//   NUM    — an exact scalar (Exact); doubles appear only via approximation.
//   VAR    — a free symbol.
//   ADD    — flattened, at most one numeric term (first), like terms merged,
//            no zeros, args in canonical order.
//   MUL    — flattened, at most one numeric coefficient (first), equal bases
//            merged by adding exponents, no ones, zero absorbs.
//   POW    — base^exponent with an exact exponent when available.
//   FUNC   — name(args...) e.g. sin(x), log(x), exp(x), sqrt handled by POW.
//   REL    — relation/proposition: "=", "<", ">", "<=", ">=", "!=".
//   LIST   — ordered collection (also used for matrices and index lists).
//   MATRIX — rows x cols row-major entries.
//   OBJ    — opaque payload (tensors, kernels, proofs) with print/free hooks.
//
// All constructors CONSUME the references passed to them.  Use sym_ref() when
// you need to keep or reuse a node.
// ============================================================================

#include <exact/exact.h>
#include <stdbool.h>
#include <stddef.h>

typedef enum
{
    SYM_NUM = 0,
    SYM_VAR,
    SYM_ADD,
    SYM_MUL,
    SYM_POW,
    SYM_FUNC,
    SYM_REL,
    SYM_LIST,
    SYM_MATRIX,
    SYM_OBJ
} SymKind;

typedef struct Sym Sym;
struct Sym
{
    int refs;
    SymKind kind;
    Exact *num;        // SYM_NUM
    char *name;        // SYM_VAR / SYM_FUNC / SYM_REL / SYM_OBJ
    Sym **args;
    size_t nargs;
    size_t cap;
    void *obj;                 // SYM_OBJ
    void (*obj_free)(void *);  // SYM_OBJ
    char *(*obj_str)(const void *); // SYM_OBJ
};

// ---------------------------------------------------------------- constructors
Sym *sym_num(Exact *value);                 // consumes value
Sym *sym_int(int64_t v);
Sym *sym_rat(int64_t n, int64_t d);
Sym *sym_float(double d);
Sym *sym_var(const char *name);
Sym *sym_add(Sym *a, Sym *b);               // consumes a,b
Sym *sym_add_n(Sym **args, size_t n);       // consumes elements (not the array)
Sym *sym_sub(Sym *a, Sym *b);
Sym *sym_neg(Sym *a);
Sym *sym_mul(Sym *a, Sym *b);
Sym *sym_mul_n(Sym **args, size_t n);
Sym *sym_div(Sym *a, Sym *b);
Sym *sym_pow(Sym *base, Sym *exp);
Sym *sym_pow_i(Sym *base, int64_t e);
Sym *sym_sqrt(Sym *a);
Sym *sym_func(const char *name, Sym **args, size_t nargs); // consumes args
Sym *sym_func1(const char *name, Sym *a);
Sym *sym_func2(const char *name, Sym *a, Sym *b);
Sym *sym_rel(const char *op, Sym *lhs, Sym *rhs);
Sym *sym_list(Sym **items, size_t n);
Sym *sym_matrix(size_t rows, size_t cols, Sym **entries);
Sym *sym_obj(const char *name, void *obj, void (*fn)(void *), char *(*str)(const void *));

Sym *sym_ref(Sym *s);
void sym_free(Sym *s);

// ------------------------------------------------------------------ inspection
SymKind sym_kind(const Sym *s);
bool sym_is_num(const Sym *s);
bool sym_is_var(const Sym *s);
bool sym_is_add(const Sym *s);
bool sym_is_mul(const Sym *s);
bool sym_is_pow(const Sym *s);
bool sym_is_func(const Sym *s);
bool sym_is_func_named(const Sym *s, const char *name);
bool sym_is_rel(const Sym *s);
bool sym_is_list(const Sym *s);
bool sym_is_matrix(const Sym *s);
bool sym_is_obj(const Sym *s);

bool sym_is_zero(const Sym *s);
bool sym_is_one(const Sym *s);
bool sym_is_integer(const Sym *s);
bool sym_is_negative(const Sym *s);
bool sym_is_rational_number(const Sym *s);
bool sym_is_constant(const Sym *s);         // no free variables and no OBJ

const char *sym_name(const Sym *s);
size_t sym_nargs(const Sym *s);
Sym *sym_arg(const Sym *s, size_t i);
Exact *sym_number(const Sym *s);            // borrowed
BigRat *sym_rational(const Sym *s);         // borrowed, NULL if not rational
double sym_double(const Sym *s);
int64_t sym_to_i64(const Sym *s, bool *ok);

int sym_cmp(const Sym *a, const Sym *b);    // total order, canonical sorting
bool sym_struct_eq(const Sym *a, const Sym *b);
bool sym_depends_on(const Sym *s, const char *var);
bool sym_equal(const Sym *a, const Sym *b); // mathematical equality decision

// --------------------------------------------------------------- transformations
Sym *sym_expand(const Sym *s);      // distribute products and integer powers
Sym *sym_cancel(const Sym *s);      // reduce polynomial fractions by GCD
Sym *sym_together(const Sym *s);    // common denominator + cancel
Sym *sym_simplify(const Sym *s);    // expand + cancel + function/log/trig identities
Sym *sym_factor(const Sym *s);      // factor over Q where possible
Sym *sym_substitute(const Sym *s, const char *var, const Sym *repl);
Sym *sym_substitute_expr(const Sym *s, const Sym *atom, const Sym *repl);
Sym *sym_diff(const Sym *s, const char *var);
Sym *sym_diff_expr(const Sym *s, const Sym *var);
Sym *sym_limit(const Sym *s, const char *var, const Sym *at);
Sym *sym_series(const Sym *s, const char *var, const Sym *at, int order);
Sym *sym_approx(const Sym *s);      // numerically approximate every exact leaf
Sym *sym_grad(const Sym *s, const char **vars, size_t n);
Sym *sym_hessian(const Sym *s, const char **vars, size_t n);
Sym *sym_jacobian(const Sym **exprs, size_t n, const char **vars, size_t nv);

// Symbolic integration: returns the antiderivative, or NULL when the integral
// provably has no elementary closed form.  `notes`, when non-NULL, receives a
// human-readable explanation (method used, or the Liouville obstruction).
Sym *sym_integrate(const Sym *f, const char *var, char **notes);
Sym *sym_integrate_expr(const Sym *f, const Sym *var, char **notes);
bool sym_verify_integral(const Sym *f, const Sym *F, const char *var, char **why);

// Univariate polynomial bridge (exact rational coefficients).
QPoly *sym_to_qpoly(const Sym *s, const char *var, bool *ok);
Sym *qpoly_to_sym(const QPoly *p, const char *var);

// ------------------------------------------------------------------- printing
char *sym_to_str(const Sym *s);
void sym_print(const Sym *s);
void sym_println(const Sym *s);

#endif
