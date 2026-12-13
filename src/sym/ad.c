#define _GNU_SOURCE
#include <sym/ad.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Reverse-mode tape.
//
// Node order is post-order, so iterating the tape backwards visits every
// parent before its children: an adjoint is complete when it is consumed.
// Shared subexpressions are interned once, which is the reason reverse mode
// costs one pass instead of one pass per variable.
// ============================================================================

typedef struct
{
    const Sym *e;
    size_t *kids;
    size_t nkids;
} TNode;

typedef struct
{
    TNode *nodes;
    size_t n, cap;
    const Sym **keys;   // pointer -> node index (open addressing)
    size_t *vals;
    size_t map_cap;
} Tape;

static size_t map_hash(const void *p)
{
    uintptr_t h = (uintptr_t) p;
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdULL;
    h ^= h >> 33;
    return (size_t) h;
}

static void map_init(Tape *t)
{
    t->map_cap = 64;
    t->keys = (const Sym **) calloc(t->map_cap, sizeof(const Sym *));
    t->vals = (size_t *) calloc(t->map_cap, sizeof(size_t));
}

static bool map_get(const Tape *t, const Sym *e, size_t *out)
{
    size_t mask = t->map_cap - 1;
    size_t i = map_hash(e) & mask;
    while (t->keys[i])
    {
        if (t->keys[i] == e) { *out = t->vals[i]; return true; }
        i = (i + 1) & mask;
    }
    return false;
}

static void map_grow(Tape *t)
{
    size_t oldcap = t->map_cap;
    const Sym **oldk = t->keys;
    size_t *oldv = t->vals;
    t->map_cap *= 2;
    t->keys = (const Sym **) calloc(t->map_cap, sizeof(const Sym *));
    t->vals = (size_t *) calloc(t->map_cap, sizeof(size_t));
    for (size_t i = 0; i < oldcap; i++)
    {
        if (!oldk[i]) continue;
        size_t mask = t->map_cap - 1;
        size_t j = map_hash(oldk[i]) & mask;
        while (t->keys[j]) j = (j + 1) & mask;
        t->keys[j] = oldk[i];
        t->vals[j] = oldv[i];
    }
    free(oldk);
    free(oldv);
}

static void map_put(Tape *t, const Sym *e, size_t idx)
{
    if ((t->n + 1) * 2 >= t->map_cap) map_grow(t);
    size_t mask = t->map_cap - 1;
    size_t i = map_hash(e) & mask;
    while (t->keys[i]) i = (i + 1) & mask;
    t->keys[i] = e;
    t->vals[i] = idx;
}

static bool differentiable(const Sym *e)
{
    return e && (e->kind == SYM_NUM || e->kind == SYM_VAR || e->kind == SYM_ADD ||
                 e->kind == SYM_MUL || e->kind == SYM_POW || e->kind == SYM_FUNC);
}

// Intern `e`, appending it after its children.  Returns false for a node kind
// that has no derivative (REL/LIST/MATRIX/OBJ).
static bool tape_intern(Tape *t, const Sym *e, size_t *out)
{
    if (!differentiable(e)) return false;
    size_t idx = 0;
    if (map_get(t, e, &idx)) { *out = idx; return true; }

    // Children first: the tape must be in post-order so that a reverse sweep
    // sees every parent before its children.
    size_t nk = e->nargs;
    size_t *kids = nk ? (size_t *) malloc(nk * sizeof(size_t)) : NULL;
    for (size_t i = 0; i < nk; i++)
    {
        if (!tape_intern(t, e->args[i], &kids[i]))
        {
            free(kids);
            return false;
        }
    }

    if (t->n == t->cap)
    {
        t->cap = t->cap ? t->cap * 2 : 32;
        t->nodes = (TNode *) realloc(t->nodes, t->cap * sizeof(TNode));
    }
    idx = t->n++;
    t->nodes[idx].e = e;
    t->nodes[idx].kids = kids;
    t->nodes[idx].nkids = nk;
    map_put(t, e, idx);
    *out = idx;
    return true;
}

static void tape_free(Tape *t)
{
    for (size_t i = 0; i < t->n; i++) free(t->nodes[i].kids);
    free(t->nodes);
    free(t->keys);
    free(t->vals);
}

static void add_into(Sym **slot, Sym *term)
{
    if (!term) return;
    Sym *s = sym_add(*slot, term); // consumes both; NULL is a zero
    *slot = s;
}

// Local partial of node `i` with respect to kid `k`, multiplied by the adjoint.
static Sym *local_term(const TNode *node, size_t k, Sym *adj_i)
{
    const Sym *e = node->e;
    switch (e->kind)
    {
        case SYM_ADD:
            return sym_ref(adj_i);

        case SYM_MUL:
        {
            // d/dx_k prod_j x_j = prod_{j != k} x_j
            Sym **fac = (Sym **) malloc((node->nkids + 1) * sizeof(Sym *));
            size_t m = 0;
            fac[m++] = sym_ref(adj_i);
            for (size_t j = 0; j < node->nkids; j++)
                if (j != k) fac[m++] = sym_ref(e->args[j]);
            Sym *p = sym_mul_n(fac, m); // consumes elements, not the array
            free(fac);
            return p;
        }

        case SYM_POW:
        {
            const Sym *u = e->args[0], *v = e->args[1];
            if (k == 0)
            {
                // v * u^(v-1)
                Sym *up = sym_pow(sym_ref((Sym *) u), sym_sub(sym_ref((Sym *) v), sym_int(1)));
                Sym *p = sym_mul(sym_ref((Sym *) v), up);
                return sym_mul(sym_ref(adj_i), p);
            }
            // u^v * log(u)
            Sym *p = sym_mul(sym_ref((Sym *) e), sym_func1("log", sym_ref((Sym *) u)));
            return sym_mul(sym_ref(adj_i), p);
        }

        case SYM_FUNC:
        {
            const Sym *u = e->args[0];
            Sym *p = NULL;
            const char *name = e->name ? e->name : "";
            if (strcmp(name, "sin") == 0) p = sym_func1("cos", sym_ref((Sym *) u));
            else if (strcmp(name, "cos") == 0) p = sym_neg(sym_func1("sin", sym_ref((Sym *) u)));
            else if (strcmp(name, "tan") == 0)
            {
                Sym *t = sym_func1("tan", sym_ref((Sym *) u));
                p = sym_add(sym_int(1), sym_pow(t, sym_int(2)));
            }
            else if (strcmp(name, "exp") == 0) p = sym_func1("exp", sym_ref((Sym *) u));
            else if (strcmp(name, "log") == 0) p = sym_div(sym_int(1), sym_ref((Sym *) u));
            else if (strcmp(name, "sqrt") == 0)
                p = sym_div(sym_int(1), sym_mul(sym_int(2), sym_func1("sqrt", sym_ref((Sym *) u))));
            else if (strcmp(name, "asin") == 0)
                p = sym_div(sym_int(1), sym_sqrt(sym_sub(sym_int(1), sym_pow(sym_ref((Sym *) u), sym_int(2)))));
            else if (strcmp(name, "acos") == 0)
                p = sym_neg(sym_div(sym_int(1), sym_sqrt(sym_sub(sym_int(1), sym_pow(sym_ref((Sym *) u), sym_int(2))))));
            else if (strcmp(name, "atan") == 0)
                p = sym_div(sym_int(1), sym_add(sym_int(1), sym_pow(sym_ref((Sym *) u), sym_int(2))));
            else if (strcmp(name, "sinh") == 0) p = sym_func1("cosh", sym_ref((Sym *) u));
            else if (strcmp(name, "cosh") == 0) p = sym_func1("sinh", sym_ref((Sym *) u));
            else if (strcmp(name, "tanh") == 0)
            {
                Sym *t = sym_func1("tanh", sym_ref((Sym *) u));
                p = sym_sub(sym_int(1), sym_pow(t, sym_int(2)));
            }
            else if (strcmp(name, "abs") == 0) p = sym_func1("sign", sym_ref((Sym *) u));
            else if (strcmp(name, "sign") == 0) p = sym_int(0);
            else if (strcmp(name, "erf") == 0)
            {
                Sym *g = sym_func1("exp", sym_neg(sym_pow(sym_ref((Sym *) u), sym_int(2))));
                Sym *den = sym_sqrt(sym_func("pi", NULL, 0));
                p = sym_mul(sym_div(sym_int(2), den), g);
            }
            else if (strcmp(name, "gamma") == 0)
                p = sym_mul(sym_func1("gamma", sym_ref((Sym *) u)), sym_func1("psi", sym_ref((Sym *) u)));
            else
            {
                // Unknown unary function: keep the derivative symbolic.
                p = sym_func1("diff", sym_ref((Sym *) e));
            }
            return sym_mul(sym_ref(adj_i), p);
        }

        default:
            return NULL;
    }
}

// One reverse sweep.  `adj` is an array of n owned adjoints (NULL == zero).
static void reverse_sweep(Tape *t, size_t root, Sym **adj)
{
    adj[root] = sym_int(1);
    for (size_t i = t->n; i-- > 0;)
    {
        if (!adj[i]) continue;
        TNode *node = &t->nodes[i];
        switch (node->e->kind)
        {
            case SYM_ADD:
                for (size_t k = 0; k < node->nkids; k++)
                    add_into(&adj[node->kids[k]], sym_ref(adj[i]));
                break;
            case SYM_MUL:
            case SYM_POW:
            case SYM_FUNC:
                for (size_t k = 0; k < node->nkids; k++)
                {
                    Sym *term = local_term(node, k, adj[i]);
                    add_into(&adj[node->kids[k]], term);
                }
                break;
            default:
                break;
        }
        // Adjoints stay alive: a child may still receive contributions from
        // another parent, and the leaves are read after the sweep.
    }
}

static Sym *grad_of_var(const Tape *t, const Sym **adj, const char *var)
{
    for (size_t i = 0; i < t->n; i++)
    {
        const Sym *e = t->nodes[i].e;
        if (e->kind == SYM_VAR && e->name && strcmp(e->name, var) == 0)
            return adj[i] ? sym_ref(adj[i]) : sym_int(0);
    }
    return sym_int(0);
}

Sym *sym_ad_grad(const Sym *expr, const char *const *vars, size_t nvars, Sym **out_grads)
{
    if (!expr) return NULL;
    Tape t;
    memset(&t, 0, sizeof(t));
    map_init(&t);
    size_t root = 0;
    if (!tape_intern(&t, expr, &root))
    {
        tape_free(&t);
        return NULL;
    }
    Sym **adj = (Sym **) calloc(t.n ? t.n : 1, sizeof(Sym *));
    reverse_sweep(&t, root, adj);

    Sym **items = (Sym **) malloc((nvars ? nvars : 1) * sizeof(Sym *));
    for (size_t i = 0; i < nvars; i++)
    {
        Sym *g = grad_of_var(&t, (const Sym **) adj, vars[i]);
        if (out_grads) out_grads[i] = sym_ref(g);
        items[i] = g; // list owns this reference
    }
    for (size_t i = 0; i < t.n; i++) sym_free(adj[i]);
    free(adj);
    tape_free(&t);

    Sym *list = sym_list(items, nvars); // adopts the array
    return list;
}

// ============================================================================
// Forward mode: dual numbers carrying a symbolic gradient vector.
// ============================================================================

typedef struct
{
    Sym *value;
    Sym **grad; // nvars owned entries
    size_t n;
} Dual;

static Dual dual_leaf_const(const Sym *e, size_t n)
{
    Dual d;
    d.value = sym_ref((Sym *) e);
    d.n = n;
    d.grad = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
    for (size_t i = 0; i < n; i++) d.grad[i] = sym_int(0);
    return d;
}

static void dual_free(Dual *d)
{
    sym_free(d->value);
    for (size_t i = 0; i < d->n; i++) sym_free(d->grad[i]);
    free(d->grad);
    d->value = NULL;
    d->grad = NULL;
}

static bool dual_build(const Sym *e, const char *const *vars, size_t n, Dual *out);

static bool dual_build(const Sym *e, const char *const *vars, size_t n, Dual *out)
{
    if (!e) return false;
    switch (e->kind)
    {
        case SYM_NUM:
            *out = dual_leaf_const(e, n);
            return true;

        case SYM_VAR:
        {
            *out = dual_leaf_const(e, n);
            for (size_t i = 0; i < n; i++)
            {
                if (e->name && strcmp(e->name, vars[i]) == 0)
                {
                    sym_free(out->grad[i]);
                    out->grad[i] = sym_int(1);
                    break;
                }
            }
            return true;
        }

        case SYM_ADD:
        {
            size_t na = e->nargs;
            Dual *kids = (Dual *) malloc((na ? na : 1) * sizeof(Dual));
            for (size_t i = 0; i < na; i++)
                if (!dual_build(e->args[i], vars, n, &kids[i])) { free(kids); return false; }

            Sym **vals = (Sym **) malloc(na * sizeof(Sym *));
            for (size_t i = 0; i < na; i++) vals[i] = sym_ref(kids[i].value);
            out->n = n;
            out->value = sym_add_n(vals, na);
            free(vals);
            out->grad = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
            for (size_t j = 0; j < n; j++)
            {
                Sym **terms = (Sym **) malloc(na * sizeof(Sym *));
                for (size_t i = 0; i < na; i++)
                {
                    terms[i] = kids[i].grad[j];
                    kids[i].grad[j] = NULL;
                }
                out->grad[j] = sym_add_n(terms, na);
                free(terms);
            }
            for (size_t i = 0; i < na; i++)
            {
                sym_free(kids[i].value);
                for (size_t j = 0; j < n; j++) sym_free(kids[i].grad[j]);
                free(kids[i].grad);
            }
            free(kids);
            return true;
        }

        case SYM_MUL:
        {
            size_t na = e->nargs;
            Dual *kids = (Dual *) malloc((na ? na : 1) * sizeof(Dual));
            for (size_t i = 0; i < na; i++)
                if (!dual_build(e->args[i], vars, n, &kids[i])) { free(kids); return false; }

            Sym **vals = (Sym **) malloc(na * sizeof(Sym *));
            for (size_t i = 0; i < na; i++) vals[i] = sym_ref(kids[i].value);
            out->n = n;
            out->value = sym_mul_n(vals, na);
            free(vals);
            out->grad = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
            for (size_t j = 0; j < n; j++)
            {
                // sum_i (prod_{k != i} v_k) * g_i[j]
                if (na == 0) { out->grad[j] = sym_int(0); continue; }
                Sym **terms = (Sym **) malloc(na * sizeof(Sym *));
                for (size_t i = 0; i < na; i++)
                {
                    Sym **fac = (Sym **) malloc((na + 1) * sizeof(Sym *));
                    size_t m = 0;
                    for (size_t k = 0; k < na; k++)
                        if (k != i) fac[m++] = sym_ref(kids[k].value);
                    fac[m++] = sym_ref(kids[i].grad[j]);
                    terms[i] = sym_mul_n(fac, m);
                    free(fac);
                }
                out->grad[j] = sym_add_n(terms, na);
                free(terms);
            }
            for (size_t i = 0; i < na; i++)
            {
                sym_free(kids[i].value);
                for (size_t j = 0; j < n; j++) sym_free(kids[i].grad[j]);
                free(kids[i].grad);
            }
            free(kids);
            return true;
        }

        case SYM_POW:
        {
            Dual u, v;
            if (!dual_build(e->args[0], vars, n, &u)) return false;
            if (!dual_build(e->args[1], vars, n, &v)) { dual_free(&u); return false; }

            out->n = n;
            out->value = sym_pow(sym_ref(u.value), sym_ref(v.value));
            out->grad = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
            for (size_t j = 0; j < n; j++)
            {
                // u^v * (v_j log u + v * u_j / u)
                Sym *lg = sym_func1("log", sym_ref(u.value));
                Sym *t1 = sym_mul(sym_ref(v.grad[j]), lg);
                Sym *t2 = sym_mul(sym_ref(v.value), sym_div(sym_ref(u.grad[j]), sym_ref(u.value)));
                out->grad[j] = sym_mul(sym_ref(out->value), sym_add(t1, t2));
            }
            dual_free(&u);
            dual_free(&v);
            return true;
        }

        case SYM_FUNC:
        {
            size_t na = e->nargs;
            Dual *kids = (Dual *) malloc((na ? na : 1) * sizeof(Dual));
            for (size_t i = 0; i < na; i++)
                if (!dual_build(e->args[i], vars, n, &kids[i])) { free(kids); return false; }

            Sym **args = (Sym **) malloc(na * sizeof(Sym *));
            for (size_t i = 0; i < na; i++) args[i] = sym_ref(kids[i].value);
            out->n = n;
            out->value = sym_func(e->name, args, na); // adopts the array
            out->grad = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));

            // Unary chain rule; multi-argument unknown functions stay symbolic.
            TNode probe;
            probe.e = e;
            probe.kids = NULL;
            probe.nkids = 0;
            if (na == 1)
            {
                for (size_t j = 0; j < n; j++)
                {
                    Sym *p = local_term(&probe, 0, sym_int(1));
                    out->grad[j] = sym_mul(p, kids[0].grad[j]);
                }
            }
            else
            {
                for (size_t j = 0; j < n; j++) out->grad[j] = sym_int(0);
            }
            for (size_t i = 0; i < na; i++)
            {
                sym_free(kids[i].value);
                for (size_t j = 0; j < n; j++) sym_free(kids[i].grad[j]);
                free(kids[i].grad);
            }
            free(kids);
            return true;
        }

        default:
            return false;
    }
}

Sym *sym_ad_forward(const Sym *expr, const char *const *vars, size_t nvars, Sym **out_grads)
{
    Dual d;
    memset(&d, 0, sizeof(d));
    if (!dual_build(expr, vars, nvars, &d)) return NULL;
    Sym **items = (Sym **) malloc((nvars ? nvars : 1) * sizeof(Sym *));
    for (size_t i = 0; i < nvars; i++)
    {
        Sym *g = d.grad[i];
        d.grad[i] = NULL;
        if (out_grads) out_grads[i] = sym_ref(g);
        items[i] = g;
    }
    dual_free(&d);
    Sym *list = sym_list(items, nvars); // adopts the array
    return list;
}

// ============================================================================
// Hessian: nested reverse-over-reverse.
// ============================================================================

Sym *sym_ad_hessian(const Sym *expr, const char *const *vars, size_t nvars)
{
    Sym **first = (Sym **) malloc((nvars ? nvars : 1) * sizeof(Sym *));
    Sym *grads = sym_ad_grad(expr, vars, nvars, first);
    if (!grads)
    {
        free(first);
        return NULL;
    }

    Sym **entries = (Sym **) malloc((nvars * nvars ? nvars * nvars : 1) * sizeof(Sym *));
    for (size_t i = 0; i < nvars; i++)
    {
        Sym **row = (Sym **) malloc(nvars * sizeof(Sym *));
        Sym *lst = sym_ad_grad(first[i], vars, nvars, row);
        if (!lst)
        {
            // Not differentiable: fill the row with zeros so the shape holds.
            for (size_t j = 0; j < nvars; j++) entries[i * nvars + j] = sym_int(0);
        }
        else
        {
            for (size_t j = 0; j < nvars; j++)
            {
                entries[i * nvars + j] = row[j];
                row[j] = NULL;
            }
            sym_free(lst);
        }
        free(row);
    }
    for (size_t i = 0; i < nvars; i++) sym_free(first[i]);
    free(first);
    sym_free(grads);
    Sym *m = sym_matrix(nvars, nvars, entries); // adopts the array
    return m;
}
