#define _GNU_SOURCE
#include <vm/vm.h>
#include <sym/sym.h>
#include <math.h>
#include <cas/cas.h>
#include <linalg/linalg.h>
#include <tensor/tensor.h>
#include <discover/discover.h>
#include <cas/tarski.h>
#include <cas/risch.h>
#include <cas/interval_eval.h>
#include <sym/ad.h>
#include <sym/lower.h>
#include <exact/exact.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Builtin table for the Mathy VM.  Every entry is a thin, exact wrapper around
// the CAS / linear algebra / tensor / discovery engines.
// ============================================================================

static char *arg_name(const Sym *s)
{
    if (s && s->kind == SYM_VAR) return strdup(s->name);
    return NULL;
}

static size_t list_names(const Sym *list, char names[][64], size_t max)
{
    size_t n = 0;
    if (!list || list->kind != SYM_LIST) return 0;
    for (size_t i = 0; i < list->nargs && n < max; i++)
        if (list->args[i]->kind == SYM_VAR)
            snprintf(names[n++], 64, "%s", list->args[i]->name);
    return n;
}

static void collect_names(const Sym *s, char names[][64], size_t *n, size_t max)
{
    if (!s || *n >= max) return;
    if (s->kind == SYM_VAR)
    {
        for (size_t i = 0; i < *n; i++) if (strcmp(names[i], s->name) == 0) return;
        snprintf(names[*n], 64, "%s", s->name);
        (*n)++;
        return;
    }
    for (size_t i = 0; i < s->nargs; i++) collect_names(s->args[i], names, n, max);
}

static Sym *err(const char *what)
{
    return sym_func1("error", sym_var(what));
}

// ---------------------------------------------------------------- calculus
static Sym *b_simplify(Sym **a, size_t n) { (void) n; return sym_simplify(a[0]); }
static Sym *b_expand(Sym **a, size_t n) { (void) n; return sym_expand(a[0]); }
static Sym *b_factor(Sym **a, size_t n) { (void) n; return sym_factor(a[0]); }
static Sym *b_cancel(Sym **a, size_t n) { (void) n; return sym_cancel(a[0]); }
static Sym *b_together(Sym **a, size_t n) { (void) n; return sym_together(a[0]); }
static Sym *b_approx(Sym **a, size_t n) { (void) n; return sym_approx(a[0]); }

static Sym *b_diff(Sym **a, size_t n)
{
    char *v = arg_name(a[1]);
    if (!v) return err("diff needs a variable");
    long order = 1;
    if (n > 2)
    {
        bool ok = false;
        order = (long) sym_to_i64(a[2], &ok);
        if (!ok || order < 0) order = 1;
    }
    Sym *r = sym_ref(a[0]);
    for (long i = 0; i < order; i++)
    {
        Sym *d = sym_diff(r, v);
        sym_free(r);
        r = sym_simplify(d);
    }
    free(v);
    return r;
}

static Sym *b_integrate(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    if (!v) return err("integrate needs a variable");
    char *notes = NULL;
    Sym *F = sym_integrate(a[0], v, &notes);
    if (!F)
    {
        bool elementary = true;
        Sym *R = risch_integrate(a[0], v, &elementary);
        if (R)
        {
            free(notes);
            free(v);
            return R;
        }
    }
    if (!F)
    {
        if (notes) fprintf(stderr, "[integrate] %s\n", notes);
        free(notes);
        free(v);
        return sym_func2("integral", sym_ref(a[0]), sym_ref(a[1]));
    }
    free(notes);
    free(v);
    return F;
}

static Sym *b_limit(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    if (!v) return err("limit needs a variable");
    Sym *r = sym_limit(a[0], v, a[2]);
    free(v);
    return r;
}

static Sym *b_series(Sym **a, size_t n)
{
    char *v = arg_name(a[1]);
    if (!v) return err("series needs a variable");
    bool ok = false;
    int order = n > 3 ? (int) sym_to_i64(a[3], &ok) : 6;
    if (!ok || order <= 0) order = 6;
    Sym *r = sym_series(a[0], v, a[2], order);
    free(v);
    return r;
}

static Sym *b_substitute(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    if (!v) return err("substitute needs a variable");
    Sym *r = sym_substitute(a[0], v, a[2]);
    free(v);
    return sym_simplify(r);
}

// ---------------------------------------------------------------- solving
static Sym *b_solve(Sym **a, size_t n)
{
    (void) n;
    char *notes = NULL;
    Sym *r = cas_solve(a[0], a[1], &notes);
    if (notes)
    {
        fprintf(stderr, "[solve] %s\n", notes);
        free(notes);
    }
    return r;
}

static Sym *b_groebner(Sym **a, size_t n)
{
    char *notes = NULL;
    const char *order = n > 2 ? (a[2]->kind == SYM_VAR ? a[2]->name : "lex") : "lex";
    Sym *r = cas_groebner(a[0], a[1], order, &notes);
    if (notes)
    {
        fprintf(stderr, "[groebner] %s\n", notes);
        free(notes);
    }
    return r;
}

static Sym *b_roots(Sym **a, size_t n)
{
    char *v = n > 1 ? arg_name(a[1]) : NULL;
    char *notes = NULL;
    Sym *r = cas_solve_univariate(a[0], v ? v : "x", &notes);
    free(v);
    free(notes);
    return r;
}

static Sym *b_ideal_member(Sym **a, size_t n)
{
    (void) n;
    bool m = cas_ideal_member(a[0], a[1], a[2]);
    return sym_int(m ? 1 : 0);
}

// ---------------------------------------------------------------- linear algebra
static Sym *b_det(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("det: not a matrix");
    Sym *r = matrix_det(m);
    matrix_free(m);
    return r;
}

static Sym *b_inv(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("inv: not a matrix");
    Matrix *r = matrix_inverse(m, &ok);
    matrix_free(m);
    if (!ok) return err("inv: singular matrix");
    Sym *s = matrix_to_sym(r);
    matrix_free(r);
    return s;
}

static Sym *b_rank(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("rank: not a matrix");
    size_t r = matrix_rank(m);
    matrix_free(m);
    return sym_int((int64_t) r);
}

static Sym *b_trace(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("trace: not a matrix");
    Sym *r = matrix_trace(m);
    matrix_free(m);
    return r;
}

static Sym *b_transpose(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("transpose: not a matrix");
    Matrix *t = matrix_transpose(m);
    matrix_free(m);
    Sym *r = matrix_to_sym(t);
    matrix_free(t);
    return r;
}

static Sym *b_eigen(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("eigen: not a matrix");
    Sym *r = matrix_eigenvalues(m);
    matrix_free(m);
    return r;
}

static Sym *b_eigenvectors(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("eigenvectors: not a matrix");
    Matrix *v = matrix_eigenvectors(m, &ok);
    matrix_free(m);
    if (!ok) return err("eigenvectors: not diagonalisable");
    Sym *r = matrix_to_sym(v);
    matrix_free(v);
    return r;
}

static Sym *b_charpoly(Sym **a, size_t n)
{
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("charpoly: not a matrix");
    const char *v = (n > 1 && a[1]->kind == SYM_VAR) ? a[1]->name : "lambda";
    Sym *r = matrix_charpoly(m, v);
    matrix_free(m);
    return r;
}

static Sym *b_jordan(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("jordan: not a matrix");
    Matrix *J = NULL, *P = NULL;
    bool done = matrix_jordan(m, "lambda", &J, &P);
    matrix_free(m);
    if (!done) return err("jordan: not diagonalisable");
    Sym *rj = matrix_to_sym(J);
    Sym *rp = matrix_to_sym(P);
    Sym **pair = (Sym **) malloc(2 * sizeof(Sym *));
    pair[0] = rj;
    pair[1] = rp;
    Sym *r = sym_list(pair, 2);
    matrix_free(J);
    matrix_free(P);
    return r;
}

static Sym *b_svd(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("svd: not a matrix");
    Sym *r = matrix_svd_values(m);
    matrix_free(m);
    return r;
}

static Sym *b_lu(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("lu: not a matrix");
    Matrix *L = NULL, *U = NULL, *P = NULL;
    bool done = matrix_lu(m, &L, &U, &P);
    matrix_free(m);
    if (!done) return err("lu: failed");
    Sym **parts = (Sym **) malloc(3 * sizeof(Sym *));
    parts[0] = matrix_to_sym(L);
    parts[1] = matrix_to_sym(U);
    parts[2] = matrix_to_sym(P);
    Sym *r = sym_list(parts, 3);
    matrix_free(L); matrix_free(U); matrix_free(P);
    return r;
}

static Sym *b_qr(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    Matrix *m = matrix_from_sym(a[0], &ok);
    if (!ok) return err("qr: not a matrix");
    Matrix *Q = NULL, *R = NULL;
    bool done = matrix_qr(m, &Q, &R);
    matrix_free(m);
    if (!done) return err("qr: failed");
    Sym **parts = (Sym **) malloc(2 * sizeof(Sym *));
    parts[0] = matrix_to_sym(Q);
    parts[1] = matrix_to_sym(R);
    Sym *r = sym_list(parts, 2);
    matrix_free(Q); matrix_free(R);
    return r;
}

// ---------------------------------------------------------------- number theory
static Sym *b_nmul(Sym **a, size_t n) { (void) n; return discover_nmul(sym_ref(a[0]), sym_ref(a[1])); }
static Sym *b_nadd(Sym **a, size_t n) { (void) n; return discover_nadd(sym_ref(a[0]), sym_ref(a[1])); }
static Sym *b_npow(Sym **a, size_t n) { (void) n; return discover_npow(sym_ref(a[0]), sym_ref(a[1])); }

static Sym *b_gcd(Sym **a, size_t n) { (void) n; return cas_integer_gcd(a[0], a[1]); }
static Sym *b_factorint(Sym **a, size_t n) { (void) n; return cas_integer_factor(a[0]); }
static Sym *b_isprime(Sym **a, size_t n) { (void) n; return sym_int(cas_is_prime(a[0]) ? 1 : 0); }

// ---------------------------------------------------------------- gradients
static Sym *b_grad(Sym **a, size_t n)
{
    (void) n;
    char names[16][64];
    size_t nv = list_names(a[1], names, 16);
    if (nv == 0) collect_names(a[0], names, &nv, 16);
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    return sym_grad(a[0], vp, nv);
}

static Sym *b_hessian(Sym **a, size_t n)
{
    (void) n;
    char names[16][64];
    size_t nv = list_names(a[1], names, 16);
    if (nv == 0) collect_names(a[0], names, &nv, 16);
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    return sym_hessian(a[0], vp, nv);
}

static Sym *b_jacobian(Sym **a, size_t n)
{
    (void) n;
    if (a[0]->kind != SYM_LIST) return err("jacobian needs a list of functions");
    char names[16][64];
    size_t nv = list_names(a[1], names, 16);
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    return sym_jacobian((const Sym **) a[0]->args, a[0]->nargs, vp, nv);
}

// ---------------------------------------------------------------- tensors
static Tensor *as_metric(const Sym *s)
{
    if (!s) return NULL;
    if (s->kind == SYM_OBJ) return tensor_from_sym(s);
    if (s->kind != SYM_LIST) return NULL;

    size_t dim = s->nargs;
    // Accept both [[g00,g01],[g10,g11]] and a flat list of dim^2 entries.
    bool nested = dim > 0 && s->args[0]->kind == SYM_LIST;
    if (nested)
    {
        size_t n = s->args[0]->nargs;
        if (n != dim) return NULL;                 // must be square
        for (size_t i = 0; i < dim; i++)
            if (s->args[i]->kind != SYM_LIST || s->args[i]->nargs != n) return NULL;
    }
    else
    {
        size_t n = (size_t) (sqrt((double) dim) + 0.5);
        if (n * n != dim) return NULL;
        dim = n;
    }

    Sym **comp = (Sym **) malloc(dim * dim * sizeof(Sym *));
    char names[8][64];
    size_t nv = 0;
    for (size_t i = 0; i < dim; i++)
    {
        for (size_t j = 0; j < dim; j++)
        {
            const Sym *e = nested ? s->args[i]->args[j] : s->args[i * dim + j];
            comp[i * dim + j] = sym_ref((Sym *) e);
            collect_names(e, names, &nv, 8);
        }
    }
    const char *coords[8];
    for (size_t i = 0; i < dim; i++) coords[i] = i < nv ? names[i] : "x";
    Tensor *g = tensor_metric_full(dim, comp, coords);
    return g;
}

static Sym *tensor_result(Tensor *t)
{
    if (!t) return err("tensor operation failed");
    return tensor_as_sym(t);
}

static Sym *b_metric(Sym **a, size_t n)
{
    (void) n;
    Tensor *g = as_metric(a[0]);
    return tensor_result(g);
}

static Sym *b_christoffel(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_result(tensor_christoffel(g)) : err("christoffel: needs a metric"); }
static Sym *b_riemann(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_result(tensor_riemann(g)) : err("riemann: needs a metric"); }
static Sym *b_riemann_lower(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_result(tensor_riemann_lower(g)) : err("riemann_lower: needs a metric"); }
static Sym *b_ricci(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_result(tensor_ricci(g)) : err("ricci: needs a metric"); }
static Sym *b_einstein(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_result(tensor_einstein(g)) : err("einstein: needs a metric"); }
static Sym *b_ricci_scalar(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_ricci_scalar(g) : err("ricci_scalar: needs a metric"); }
static Sym *b_kretschmann(Sym **a, size_t n) { (void) n; Tensor *g = as_metric(a[0]); return g ? tensor_kretschmann(g) : err("kretschmann: needs a metric"); }

static Sym *b_curvature(Sym **a, size_t n)
{
    (void) n;
    Tensor *g = as_metric(a[0]);
    if (!g) return err("curvature: needs a metric");
    Tensor *ch = tensor_christoffel(g);
    Tensor *ri = tensor_riemann(g);
    Tensor *rc = tensor_ricci(g);
    Tensor *ei = tensor_einstein(g);
    Sym *kr = tensor_kretschmann(g);
    Sym **parts = (Sym **) malloc(5 * sizeof(Sym *));
    parts[0] = ch ? tensor_as_sym(ch) : sym_func("christoffel_failed", NULL, 0);
    parts[1] = ri ? tensor_as_sym(ri) : sym_func("riemann_failed", NULL, 0);
    parts[2] = rc ? tensor_as_sym(rc) : sym_func("ricci_failed", NULL, 0);
    parts[3] = ei ? tensor_as_sym(ei) : sym_func("einstein_failed", NULL, 0);
    parts[4] = kr ? kr : sym_func("kretschmann_failed", NULL, 0);
    return sym_list(parts, 5);
}

static Sym *b_wedge(Sym **a, size_t n)
{
    (void) n;
    Tensor *x = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *y = a[1]->kind == SYM_OBJ ? tensor_from_sym(a[1]) : NULL;
    return (x && y) ? tensor_result(tensor_wedge(x, y)) : err("wedge: needs two forms");
}

static Sym *b_exterior_d(Sym **a, size_t n)
{
    (void) n;
    Tensor *f = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *g = as_metric(a[1]);
    return (f && g) ? tensor_result(tensor_exterior_derivative(f, g)) : err("exterior_d: needs a form and a metric");
}

static Sym *b_lie_derivative(Sym **a, size_t n)
{
    (void) n;
    Tensor *f = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *v = a[1]->kind == SYM_OBJ ? tensor_from_sym(a[1]) : NULL;
    Tensor *g = as_metric(a[2]);
    return (f && v && g) ? tensor_result(tensor_lie_derivative(f, v, g))
                         : err("lie_derivative: needs field, vector, metric");
}

static Sym *b_covariant_derivative(Sym **a, size_t n)
{
    (void) n;
    Tensor *f = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *g = as_metric(a[1]);
    return (f && g) ? tensor_result(tensor_covariant_derivative(f, g))
                    : err("covariant_derivative: needs a field and a metric");
}

static Sym *b_contract(Sym **a, size_t n)
{
    (void) n;
    Tensor *t = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    if (!t) return err("contract: needs a tensor");
    bool o1 = false, o2 = false;
    size_t i = (size_t) sym_to_i64(a[1], &o1);
    size_t j = (size_t) sym_to_i64(a[2], &o2);
    if (!o1 || !o2) return err("contract: indices must be integers");
    return tensor_result(tensor_contract(t, i, j));
}

static Sym *b_raise(Sym **a, size_t n)
{
    (void) n;
    Tensor *t = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *g = as_metric(a[2]);
    bool ok = false;
    size_t i = (size_t) sym_to_i64(a[1], &ok);
    return (t && g && ok) ? tensor_result(tensor_raise(t, i, g)) : err("raise: bad arguments");
}

static Sym *b_lower(Sym **a, size_t n)
{
    (void) n;
    Tensor *t = a[0]->kind == SYM_OBJ ? tensor_from_sym(a[0]) : NULL;
    Tensor *g = as_metric(a[2]);
    bool ok = false;
    size_t i = (size_t) sym_to_i64(a[1], &ok);
    return (t && g && ok) ? tensor_result(tensor_lower(t, i, g)) : err("lower: bad arguments");
}

// ---------------------------------------------------------------- discovery
static char *discovery_str_hook(const void *p)
{
    return discovery_to_str((const Discovery *) p);
}

static Sym *discovery_obj(Discovery *d)
{
    return sym_obj("discovery", d, (void (*)(void *)) discovery_free, discovery_str_hook);
}

static Sym *b_falsify(Sym **a, size_t n)
{
    char names[16][64];
    size_t nv = 0;
    collect_names(a[0], names, &nv, 16);
    collect_names(a[1], names, &nv, 16);
    long bound = 12;
    if (n > 2)
    {
        bool ok = false;
        long b = (long) sym_to_i64(a[2], &ok);
        if (ok && b > 0) bound = b;
    }
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    Discovery *d = discover_counterexample(a[0], a[1], vp, nv, bound);
    if (!d) return err("falsify failed");
    return discovery_obj(d);
}

static Sym *b_discover(Sym **a, size_t n)
{
    char names[16][64];
    size_t nv = 0;
    collect_names(a[0], names, &nv, 16);
    collect_names(a[1], names, &nv, 16);
    const char *kind = n > 2 && a[2]->kind == SYM_VAR ? a[2]->name : "Z_n";
    bool ok = false;
    int size = n > 3 ? (int) sym_to_i64(a[3], &ok) : 0;
    if (!ok || size <= 0) size = 5;
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    Discovery *d = discover_test_identity(a[0], a[1], vp, nv, kind, size);
    if (!d) return err("discover failed");
    return discovery_obj(d);
}

static Sym *b_saturate(Sym **a, size_t n)
{
    if (a[0]->kind != SYM_LIST) return err("saturate needs a list");
    bool ok = false;
    int depth = n > 1 ? (int) sym_to_i64(a[1], &ok) : 4;
    if (!ok || depth <= 0) depth = 4;
    return discover_saturate((const Sym **) a[0]->args, a[0]->nargs, depth);
}

static Sym *b_group_laws(Sym **a, size_t n)
{
    (void) n;
    bool ok = false;
    int order = (int) sym_to_i64(a[0], &ok);
    if (!ok || order <= 0) order = 6;
    return discover_group_laws(order);
}

static Sym *b_relations(Sym **a, size_t n)
{
    if (a[0]->kind != SYM_LIST) return err("relations needs a list of expressions");
    char names[16][64];
    size_t nv = list_names(a[1], names, 16);
    long bound = 6;
    if (n > 2)
    {
        bool ok = false;
        long b = (long) sym_to_i64(a[2], &ok);
        if (ok && b > 0) bound = b;
    }
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    return discover_relations((const Sym **) a[0]->args, a[0]->nargs, vp, nv, bound);
}

// ---------------------------------------------------------------- proving
// Propositions are built from relations with and/or/not/implies.  We decide
// them by exhaustive evaluation over the atoms, which is a complete proof
// method for propositional logic, and equations are proved by exact
// normalisation (a certificate, not a numerical check).
static bool eval_prop(const Sym *p, Sym **atoms, bool *vals, size_t na, bool *ok)
{
    if (!p) { *ok = false; return false; }
    if (p->kind == SYM_REL)
    {
        for (size_t i = 0; i < na; i++)
            if (sym_struct_eq(atoms[i], p)) return vals[i];
        *ok = false;
        return false;
    }
    if (p->kind == SYM_FUNC)
    {
        if (strcmp(p->name, "not") == 0 && p->nargs == 1)
            return !eval_prop(p->args[0], atoms, vals, na, ok);
        if (strcmp(p->name, "and") == 0)
        {
            for (size_t i = 0; i < p->nargs; i++)
                if (!eval_prop(p->args[i], atoms, vals, na, ok)) return false;
            return true;
        }
        if (strcmp(p->name, "or") == 0)
        {
            for (size_t i = 0; i < p->nargs; i++)
                if (eval_prop(p->args[i], atoms, vals, na, ok)) return true;
            return false;
        }
        if (strcmp(p->name, "implies") == 0 && p->nargs == 2)
            return !eval_prop(p->args[0], atoms, vals, na, ok) ||
                   eval_prop(p->args[1], atoms, vals, na, ok);
    }
    *ok = false;
    return false;
}

static void collect_atoms(const Sym *p, Sym **atoms, size_t *n, size_t max)
{
    if (!p || *n >= max) return;
    if (p->kind == SYM_REL)
    {
        for (size_t i = 0; i < *n; i++) if (sym_struct_eq(atoms[i], p)) return;
        atoms[(*n)++] = (Sym *) p;
        return;
    }
    for (size_t i = 0; i < p->nargs; i++) collect_atoms(p->args[i], atoms, n, max);
}

static Sym *b_prove(Sym **a, size_t n)
{
    (void) n;
    const Sym *p = a[0];
    if (!p) return err("prove needs a proposition");

    if (p->kind == SYM_REL && strcmp(p->name, "=") == 0)
    {
        if (sym_equal(p->args[0], p->args[1]))
            return sym_func1("proved", sym_ref((Sym *) p));

        char names[16][64];
        size_t nv = 0;
        collect_names(p->args[0], names, &nv, 16);
        collect_names(p->args[1], names, &nv, 16);
        const char *vp[16];
        for (size_t i = 0; i < nv; i++) vp[i] = names[i];
        Discovery *d = discover_counterexample(p->args[0], p->args[1], vp, nv, 12);
        if (d && !d->holds)
        {
            char *wit = d->witness ? strdup(d->witness) : strdup("counterexample");
            Sym *out = sym_func2("unproved", sym_ref((Sym *) p), sym_var(wit));
            free(wit);
            discovery_free(d);
            return out;
        }
        if (d) discovery_free(d);
        return sym_func1("unproved", sym_ref((Sym *) p));
    }

    // Propositional combination: complete truth-table check.
    Sym *atoms[10];
    size_t na = 0;
    collect_atoms(p, atoms, &na, 10);
    if (na == 0) return sym_func1("unproved", sym_ref((Sym *) p));

    bool vals[10];
    for (uint32_t m = 0; m < (1u << na); m++)
    {
        for (size_t i = 0; i < na; i++) vals[i] = ((m >> i) & 1u) != 0;
        bool ok = true;
        bool v = eval_prop(p, atoms, vals, na, &ok);
        if (!ok) return sym_func1("unproved", sym_ref((Sym *) p));
        if (!v)
        {
            Sym *cex = sym_int(0);
            for (size_t i = 0; i < na; i++)
                cex = sym_add(cex, sym_func2("assign", sym_ref(atoms[i]),
                                             sym_int(vals[i] ? 1 : 0)));
            Sym *out = sym_func2("unproved", sym_ref((Sym *) p), cex);
            return out;
        }
    }
    return sym_func1("proved", sym_ref((Sym *) p));
}

// ---------------------------------------------------------------- misc
static Sym *b_disp(Sym **a, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        sym_println(a[i]);
    }
    return sym_ref(a[n ? n - 1 : 0]);
}

static Sym *b_version(Sym **a, size_t n)
{
    (void) a; (void) n;
    return sym_var("mathy-1.0-exact-cas-adt");
}


// ------------------------------------------------- real-inequality decision
// `decide(p)` decides a quantifier-free proposition over one real variable.
// The proposition is put in disjunctive normal form; every disjunct is a
// conjunction of polynomial (in)equalities, decided jointly by the exact
// Sturm/CAD procedure in cas/tarski.c.  Negations are pushed to the atoms by
// dualising the relation, so `not (x > 1)` becomes `x <= 1`.
typedef struct
{
    QPoly *poly;
} Atom;

typedef struct
{
    int *atom;
    TarskiRel *rel;
    size_t n, cap;
} Clause;

typedef struct
{
    Atom *atoms;
    size_t natoms, aCap;
    Clause *clauses;
    size_t nclauses, cCap;
    const char *var;
    bool failed;
} Dnf;

static int dnf_atom(Dnf *d, const Sym *rel, bool neg)
{
    const char *op = rel->name;
    TarskiRel r;
    if (strcmp(op, "<") == 0) r = TARSKI_LT;
    else if (strcmp(op, "<=") == 0) r = TARSKI_LE;
    else if (strcmp(op, ">") == 0) r = TARSKI_GT;
    else if (strcmp(op, ">=") == 0) r = TARSKI_GE;
    else if (strcmp(op, "=") == 0) r = TARSKI_EQ;
    else if (strcmp(op, "!=") == 0) r = TARSKI_NE;
    else return -1;
    if (neg)
    {
        switch (r)
        {
            case TARSKI_LT: r = TARSKI_GE; break;
            case TARSKI_LE: r = TARSKI_GT; break;
            case TARSKI_GT: r = TARSKI_LE; break;
            case TARSKI_GE: r = TARSKI_LT; break;
            case TARSKI_EQ: r = TARSKI_NE; break;
            case TARSKI_NE: r = TARSKI_EQ; break;
        }
    }
    Sym *diff = sym_sub(sym_ref((Sym *) rel->args[0]), sym_ref((Sym *) rel->args[1]));
    bool ok = false;
    QPoly *q = sym_to_qpoly(diff, d->var, &ok);
    sym_free(diff);
    if (!ok || !q) { if (q) qp_free(q); return -1; }
    if (d->natoms == d->aCap)
    {
        d->aCap = d->aCap ? d->aCap * 2 : 8;
        d->atoms = (Atom *) realloc(d->atoms, d->aCap * sizeof(Atom));
    }
    d->atoms[d->natoms].poly = q;
    int idx = (int) d->natoms++;
    // one clause holding this single atom
    if (d->nclauses == d->cCap)
    {
        d->cCap = d->cCap ? d->cCap * 2 : 8;
        d->clauses = (Clause *) realloc(d->clauses, d->cCap * sizeof(Clause));
    }
    Clause *c = &d->clauses[d->nclauses++];
    c->atom = (int *) malloc(sizeof(int));
    c->rel = (TarskiRel *) malloc(sizeof(TarskiRel));
    c->atom[0] = idx;
    c->rel[0] = r;
    c->n = 1;
    c->cap = 1;
    return (int) (d->nclauses - 1);
}

static bool dnf_build(Dnf *d, const Sym *p, bool neg);

static bool clause_append(Clause *dst, const Clause *src)
{
    if (dst->n + src->n > dst->cap)
    {
        dst->cap = (dst->n + src->n) * 2;
        dst->atom = (int *) realloc(dst->atom, dst->cap * sizeof(int));
        dst->rel = (TarskiRel *) realloc(dst->rel, dst->cap * sizeof(TarskiRel));
    }
    memcpy(dst->atom + dst->n, src->atom, src->n * sizeof(int));
    memcpy(dst->rel + dst->n, src->rel, src->n * sizeof(TarskiRel));
    dst->n += src->n;
    return true;
}

static Clause clause_copy(const Clause *c)
{
    Clause r;
    r.n = r.cap = c->n;
    r.atom = (int *) malloc((c->n ? c->n : 1) * sizeof(int));
    r.rel = (TarskiRel *) malloc((c->n ? c->n : 1) * sizeof(TarskiRel));
    memcpy(r.atom, c->atom, c->n * sizeof(int));
    memcpy(r.rel, c->rel, c->n * sizeof(TarskiRel));
    return r;
}

static void clause_free(Clause *c)
{
    free(c->atom);
    free(c->rel);
    c->atom = NULL;
    c->rel = NULL;
    c->n = c->cap = 0;
}

// Append all clauses of `src` (copied) to `dst`.
static void dnf_union(Dnf *dst, Dnf *src)
{
    for (size_t i = 0; i < src->nclauses; i++)
    {
        if (dst->nclauses == dst->cCap)
        {
            dst->cCap = dst->cCap ? dst->cCap * 2 : 8;
            dst->clauses = (Clause *) realloc(dst->clauses, dst->cCap * sizeof(Clause));
        }
        dst->clauses[dst->nclauses++] = clause_copy(&src->clauses[i]);
    }
}

// Cross-product the clauses of `a` and `b` into `dst`.
static void dnf_product(Dnf *dst, Dnf *a, Dnf *b)
{
    for (size_t i = 0; i < a->nclauses; i++)
    {
        for (size_t j = 0; j < b->nclauses; j++)
        {
            if (dst->nclauses == dst->cCap)
            {
                dst->cCap = dst->cCap ? dst->cCap * 2 : 8;
                dst->clauses = (Clause *) realloc(dst->clauses, dst->cCap * sizeof(Clause));
            }
            Clause c = clause_copy(&a->clauses[i]);
            clause_append(&c, &b->clauses[j]);
            dst->clauses[dst->nclauses++] = c;
        }
    }
}

static void dnf_free(Dnf *d)
{
    for (size_t i = 0; i < d->natoms; i++) if (d->atoms[i].poly) qp_free(d->atoms[i].poly);
    free(d->atoms);
    for (size_t i = 0; i < d->nclauses; i++) clause_free(&d->clauses[i]);
    free(d->clauses);
    memset(d, 0, sizeof(*d));
}

// Build: if `neg` is false, a DNF of p; if true, a DNF of not p.
static bool dnf_build(Dnf *d, const Sym *p, bool neg)
{
    if (!p) return false;
    if (p->kind == SYM_REL)
    {
        int ci = dnf_atom(d, p, neg);
        return ci >= 0;
    }
    if (p->kind != SYM_FUNC) return false;
    const char *n = p->name;
    if (strcmp(n, "not") == 0 && p->nargs == 1) return dnf_build(d, p->args[0], !neg);

    bool is_and = (strcmp(n, "and") == 0);
    bool is_or = (strcmp(n, "or") == 0);
    bool is_imp = (strcmp(n, "implies") == 0);

    if (is_imp && p->nargs == 2)
    {
        // (a -> b) = (!a or b); its negation is (a and !b).
        if (!neg) return dnf_build(d, p->args[0], true) && dnf_build(d, p->args[1], false);
        // (a and !b): build both and combine by product.
        Dnf left = {0}, right = {0};
        left.var = right.var = d->var;
        if (!dnf_build(&left, p->args[0], false) || !dnf_build(&right, p->args[1], true))
        {
            dnf_free(&left); dnf_free(&right);
            return false;
        }
        // move atoms from left/right pools into d's pool
        size_t base = d->natoms;
        d->atoms = (Atom *) realloc(d->atoms, (d->natoms + left.natoms + right.natoms) * sizeof(Atom));
        for (size_t i = 0; i < left.natoms; i++) d->atoms[d->natoms++] = left.atoms[i];
        free(left.atoms);
        for (size_t i = 0; i < right.natoms; i++) d->atoms[d->natoms++] = right.atoms[i];
        free(right.atoms);
        // re-index the copied clauses
        for (size_t i = 0; i < left.nclauses; i++)
            for (size_t k = 0; k < left.clauses[i].n; k++) left.clauses[i].atom[k] += (int) base;
        for (size_t i = 0; i < right.nclauses; i++)
            for (size_t k = 0; k < right.clauses[i].n; k++)
                right.clauses[i].atom[k] += (int) (base + left.natoms);
        dnf_product(d, &left, &right);
        for (size_t i = 0; i < left.nclauses; i++) clause_free(&left.clauses[i]);
        free(left.clauses);
        for (size_t i = 0; i < right.nclauses; i++) clause_free(&right.clauses[i]);
        free(right.clauses);
        return true;
    }

    bool conjunctive = (is_and && !neg) || (is_or && neg);
    bool disjunctive = (is_or && !neg) || (is_and && neg);
    if (!conjunctive && !disjunctive) return false;

    if (disjunctive)
    {
        bool ok = true;
        for (size_t i = 0; i < p->nargs && ok; i++) ok = dnf_build(d, p->args[i], neg);
        return ok;
    }

    // Conjunction: build each child separately and take the product.
    Dnf acc = {0};
    acc.var = d->var;
    for (size_t i = 0; i < p->nargs; i++)
    {
        Dnf term = {0};
        term.var = d->var;
        if (!dnf_build(&term, p->args[i], neg))
        {
            dnf_free(&acc); dnf_free(&term);
            return false;
        }
        if (acc.nclauses == 0)
        {
            acc = term;
            continue;
        }
        size_t base = acc.natoms;
        acc.atoms = (Atom *) realloc(acc.atoms, (acc.natoms + term.natoms) * sizeof(Atom));
        for (size_t k = 0; k < term.natoms; k++) acc.atoms[acc.natoms++] = term.atoms[k];
        free(term.atoms);
        for (size_t k = 0; k < term.nclauses; k++)
            for (size_t j = 0; j < term.clauses[k].n; j++)
                term.clauses[k].atom[j] += (int) base;
        Dnf merged = {0};
        merged.var = d->var;
        // product of acc and term
        dnf_product(&merged, &acc, &term);
        for (size_t k = 0; k < acc.nclauses; k++) clause_free(&acc.clauses[k]);
        free(acc.clauses);
        acc.clauses = NULL;
        acc.nclauses = acc.cCap = 0;
        for (size_t k = 0; k < term.nclauses; k++) clause_free(&term.clauses[k]);
        free(term.clauses);
        dnf_union(&acc, &merged);
        for (size_t k = 0; k < merged.nclauses; k++) clause_free(&merged.clauses[k]);
        free(merged.clauses);
    }

    // Hand the accumulated atoms to `d` and shift the clause indices.
    size_t base = d->natoms;
    d->atoms = (Atom *) realloc(d->atoms, (d->natoms + acc.natoms) * sizeof(Atom));
    for (size_t i = 0; i < acc.natoms; i++) d->atoms[d->natoms++] = acc.atoms[i];
    free(acc.atoms);
    acc.atoms = NULL;
    acc.natoms = 0;
    for (size_t i = 0; i < acc.nclauses; i++)
        for (size_t k = 0; k < acc.clauses[i].n; k++)
            acc.clauses[i].atom[k] += (int) base;
    dnf_union(d, &acc);
    dnf_free(&acc);
    return true;
}

static Sym *b_decide(Sym **a, size_t n)
{
    (void) n;
    char names[16][64];
    size_t nv = 0;
    collect_names(a[0], names, &nv, 16);
    if (nv > 1) return sym_var("unknown");
    Dnf d;
    memset(&d, 0, sizeof(d));
    d.var = nv == 1 ? names[0] : "x";
    if (!dnf_build(&d, a[0], false) || d.nclauses == 0)
    {
        dnf_free(&d);
        return sym_var("unknown");
    }
    bool sat = false;
    for (size_t i = 0; i < d.nclauses && !sat; i++)
    {
        Clause *c = &d.clauses[i];
        TarskiConstraint *cons = (TarskiConstraint *) malloc((c->n ? c->n : 1) * sizeof(TarskiConstraint));
        for (size_t k = 0; k < c->n; k++)
        {
            cons[k].poly = d.atoms[c->atom[k]].poly;
            cons[k].rel = c->rel[k];
        }
        sat = tarski_satisfiable(cons, c->n);
        free(cons);
    }
    dnf_free(&d);
    return sym_var(sat ? "proved" : "refuted");
}

static Sym *b_risch(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    if (!v) return err("risch needs a variable");
    bool elementary = true;
    Sym *F = risch_integrate(a[0], v, &elementary);
    free(v);
    if (F) return F;
    if (!elementary) return sym_func1("nonelementary", sym_ref(a[0]));
    return sym_func1("unresolved", sym_ref(a[0]));
}

static BigRat *rat_of_sym(const Sym *s)
{
    if (!s || s->kind != SYM_NUM) return NULL;
    return ex_to_q(s->num);
}

static Sym *b_bounds(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    BigRat *lo = v ? rat_of_sym(a[2]) : NULL;
    BigRat *hi = v ? rat_of_sym(a[3]) : NULL;
    if (!v || !lo || !hi)
    {
        free(v);
        if (lo) bq_free(lo);
        if (hi) bq_free(hi);
        return err("bounds needs a variable and rational endpoints");
    }
    QIv *box = qiv_from_rats(lo, hi);
    QIv *out = NULL;
    bool ok = box && ive_eval(a[0], v, box, &out);
    qiv_free(box);
    free(v);
    if (!ok)
    {
        qiv_free(out);
        return sym_var("unproved");
    }
    BigRat *l = NULL, *h = NULL;
    if (!qiv_endpoints(out, &l, &h))
    {
        qiv_free(out);
        return err("bounds: malformed enclosure");
    }
    qiv_free(out);
    Sym **items = (Sym **) malloc(2 * sizeof(Sym *));
    items[0] = sym_num(ex_from_q(l));
    items[1] = sym_num(ex_from_q(h));
    bq_free(l);
    bq_free(h);
    return sym_list(items, 2); // adopts the array
}

static Sym *b_sign_on(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    BigRat *lo = v ? rat_of_sym(a[2]) : NULL;
    BigRat *hi = v ? rat_of_sym(a[3]) : NULL;
    if (!v || !lo || !hi)
    {
        free(v);
        if (lo) bq_free(lo);
        if (hi) bq_free(hi);
        return err("sign_on needs a variable and rational endpoints");
    }
    QIv *box = qiv_from_rats(lo, hi);
    int s = 0;
    bool ok = box && ive_sign(a[0], v, box, &s);
    qiv_free(box);
    free(v);
    return ok ? sym_int(s) : sym_var("unknown");
}

static Sym *b_gradrev(Sym **a, size_t n)
{
    char names[16][64];
    size_t nv = list_names(n > 1 ? a[1] : NULL, names, 16);
    if (nv == 0) collect_names(a[0], names, &nv, 16);
    const char *vp[16];
    for (size_t i = 0; i < nv; i++) vp[i] = names[i];
    Sym *r = sym_ad_grad(a[0], vp, nv, NULL);
    return r ? r : err("gradrev needs a scalar expression");
}

static Sym *b_fastval(Sym **a, size_t n)
{
    (void) n;
    char *v = arg_name(a[1]);
    if (!v) return err("fastval needs a variable");
    if (a[2]->kind != SYM_NUM)
    {
        free(v);
        return err("fastval needs a numeric point");
    }
    double x = ex_to_double(a[2]->num);
    const char *vp[1] = { v };
    bool ok = true;
    double y = lower_eval(a[0], vp, &x, 1, &ok);
    free(v);
    if (!ok) return err("fastval: numeric domain error");
    return sym_num(ex_from_double(y));
}

// ---------------------------------------------------------------- table
typedef struct
{
    const char *name;
    size_t min_args;
    size_t max_args;
    Sym *(*fn)(Sym **args, size_t n);
} Builtin;

static const Builtin g_builtins[] = {
    {"simplify", 1, 1, b_simplify},
    {"expand", 1, 1, b_expand},
    {"factor", 1, 1, b_factor},
    {"cancel", 1, 1, b_cancel},
    {"together", 1, 1, b_together},
    {"approx", 1, 1, b_approx},
    {"evalf", 1, 1, b_approx},
    {"diff", 2, 3, b_diff},
    {"d", 2, 3, b_diff},
    {"integrate", 2, 2, b_integrate},
    {"int", 2, 2, b_integrate},
    {"limit", 3, 3, b_limit},
    {"series", 3, 4, b_series},
    {"substitute", 3, 3, b_substitute},
    {"solve", 2, 2, b_solve},
    {"groebner", 2, 3, b_groebner},
    {"decide", 1, 1, b_decide},
    {"risch", 2, 2, b_risch},
    {"bounds", 4, 4, b_bounds},
    {"sign_on", 4, 4, b_sign_on},
    {"gradrev", 1, 2, b_gradrev},
    {"fastval", 3, 3, b_fastval},
    {"roots", 1, 2, b_roots},
    {"ideal_member", 3, 3, b_ideal_member},
    {"det", 1, 1, b_det},
    {"inv", 1, 1, b_inv},
    {"rank", 1, 1, b_rank},
    {"trace", 1, 1, b_trace},
    {"transpose", 1, 1, b_transpose},
    {"eigen", 1, 1, b_eigen},
    {"eigenvalues", 1, 1, b_eigen},
    {"eigenvectors", 1, 1, b_eigenvectors},
    {"charpoly", 1, 2, b_charpoly},
    {"jordan", 1, 2, b_jordan},
    {"svd", 1, 1, b_svd},
    {"lu", 1, 1, b_lu},
    {"qr", 1, 1, b_qr},
    {"nmul", 2, 2, b_nmul},
    {"nadd", 2, 2, b_nadd},
    {"npow", 2, 2, b_npow},
    {"gcd", 2, 2, b_gcd},
    {"factorint", 1, 1, b_factorint},
    {"isprime", 1, 1, b_isprime},
    {"grad", 1, 2, b_grad},
    {"hessian", 1, 2, b_hessian},
    {"jacobian", 2, 2, b_jacobian},
    {"metric", 1, 1, b_metric},
    {"christoffel", 1, 1, b_christoffel},
    {"riemann", 1, 1, b_riemann},
    {"riemann_lower", 1, 1, b_riemann_lower},
    {"ricci", 1, 1, b_ricci},
    {"einstein", 1, 1, b_einstein},
    {"ricci_scalar", 1, 1, b_ricci_scalar},
    {"kretschmann", 1, 1, b_kretschmann},
    {"curvature", 1, 1, b_curvature},
    {"wedge", 2, 2, b_wedge},
    {"exterior_d", 2, 2, b_exterior_d},
    {"lie_derivative", 3, 3, b_lie_derivative},
    {"covariant_derivative", 2, 2, b_covariant_derivative},
    {"contract", 3, 3, b_contract},
    {"raise", 3, 3, b_raise},
    {"lower", 3, 3, b_lower},
    {"falsify", 2, 3, b_falsify},
    {"discover", 2, 4, b_discover},
    {"saturate", 1, 2, b_saturate},
    {"group_laws", 1, 1, b_group_laws},
    {"relations", 2, 3, b_relations},
    {"prove", 1, 1, b_prove},
    {"disp", 1, 8, b_disp},
    {"version", 0, 0, b_version},
};

Sym *vm_builtin_call(const char *name, Sym **args, size_t nargs, bool *handled)
{
    *handled = false;
    if (!name) return NULL;
    for (size_t i = 0; i < sizeof(g_builtins) / sizeof(g_builtins[0]); i++)
    {
        const Builtin *b = &g_builtins[i];
        if (strcmp(b->name, name) != 0) continue;
        *handled = true;
        if (nargs < b->min_args || nargs > b->max_args)
        {
            fprintf(stderr, "[%s] expects %zu..%zu arguments, got %zu\n",
                    name, b->min_args, b->max_args, nargs);
            return err("arity");
        }
        return b->fn(args, nargs);
    }
    return NULL;
}
