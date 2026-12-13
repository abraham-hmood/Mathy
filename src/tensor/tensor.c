#define _GNU_SOURCE
#include <tensor/tensor.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Tensor storage
// ============================================================================

struct Tensor
{
    char *name;
    size_t dim;
    size_t rank;
    bool *upper;      // rank flags
    char **coords;    // dim coordinate names (owned)
    Sym **comp;       // dim^rank components, row-major
    size_t ncomp;
};

static size_t dim_pow(size_t d, size_t r)
{
    size_t p = 1;
    for (size_t i = 0; i < r; i++) p *= d;
    return p;
}

static void free_coords(char **coords, size_t dim)
{
    if (!coords) return;
    for (size_t i = 0; i < dim; i++) free(coords[i]);
    free(coords);
}

static char **copy_coords(const char **coords, size_t dim)
{
    if (!coords) return NULL;
    char **c = (char **) calloc(dim, sizeof(char *));
    for (size_t i = 0; i < dim; i++) c[i] = strdup(coords[i] ? coords[i] : "");
    return c;
}

static char **copy_coords_from(const Tensor *t)
{
    if (!t || !t->coords) return NULL;
    char **c = (char **) calloc(t->dim, sizeof(char *));
    for (size_t i = 0; i < t->dim; i++) c[i] = strdup(t->coords[i]);
    return c;
}

Tensor *tensor_new(const char *name, size_t dim, size_t rank, const bool *upper, Sym **components)
{
    Tensor *t = (Tensor *) calloc(1, sizeof(Tensor));
    t->name = strdup(name ? name : "T");
    t->dim = dim;
    t->rank = rank;
    t->ncomp = dim_pow(dim, rank);
    t->upper = (bool *) calloc(rank ? rank : 1, sizeof(bool));
    if (upper) memcpy(t->upper, upper, rank * sizeof(bool));
    t->comp = components;
    return t;
}

Tensor *tensor_metric_diag(size_t dim, Sym **components, const char **coords)
{
    Tensor *t = (Tensor *) calloc(1, sizeof(Tensor));
    t->name = strdup("g");
    t->dim = dim;
    t->rank = 2;
    t->ncomp = dim * dim;
    t->upper = (bool *) calloc(2, sizeof(bool));
    t->coords = copy_coords(coords, dim);
    t->comp = (Sym **) calloc(dim * dim, sizeof(Sym *));
    for (size_t i = 0; i < dim; i++)
    {
        for (size_t j = 0; j < dim; j++)
        {
            if (i == j) t->comp[i * dim + j] = components[i];
            else t->comp[i * dim + j] = sym_int(0);
        }
    }
    free(components);
    return t;
}

Tensor *tensor_metric_full(size_t dim, Sym **components, const char **coords)
{
    Tensor *t = (Tensor *) calloc(1, sizeof(Tensor));
    t->name = strdup("g");
    t->dim = dim;
    t->rank = 2;
    t->ncomp = dim * dim;
    t->upper = (bool *) calloc(2, sizeof(bool));
    t->coords = copy_coords(coords, dim);
    t->comp = components;
    return t;
}

Tensor *tensor_copy(const Tensor *t)
{
    if (!t) return NULL;
    Tensor *r = (Tensor *) calloc(1, sizeof(Tensor));
    r->name = strdup(t->name);
    r->dim = t->dim;
    r->rank = t->rank;
    r->ncomp = t->ncomp;
    r->upper = (bool *) calloc(t->rank ? t->rank : 1, sizeof(bool));
    memcpy(r->upper, t->upper, t->rank * sizeof(bool));
    r->coords = copy_coords_from(t);
    r->comp = (Sym **) calloc(t->ncomp ? t->ncomp : 1, sizeof(Sym *));
    for (size_t i = 0; i < t->ncomp; i++) r->comp[i] = sym_ref(t->comp[i]);
    return r;
}

void tensor_free(Tensor *t)
{
    if (!t) return;
    free(t->name);
    free(t->upper);
    free_coords(t->coords, t->dim);
    for (size_t i = 0; i < t->ncomp; i++) sym_free(t->comp[i]);
    free(t->comp);
    free(t);
}

const char *tensor_name(const Tensor *t) { return t ? t->name : NULL; }
size_t tensor_dim(const Tensor *t) { return t ? t->dim : 0; }
size_t tensor_rank(const Tensor *t) { return t ? t->rank : 0; }

const char *tensor_coord(const Tensor *t, size_t i)
{
    if (!t || !t->coords || i >= t->dim) return NULL;
    return t->coords[i];
}

bool tensor_is_upper(const Tensor *t, size_t i)
{
    if (!t || i >= t->rank) return false;
    return t->upper[i];
}

size_t tensor_index(const Tensor *t, const size_t *idx)
{
    if (!t) return (size_t) -1;
    size_t index = 0;
    for (size_t i = 0; i < t->rank; i++)
    {
        if (idx[i] >= t->dim) return (size_t) -1;
        index = index * t->dim + idx[i];
    }
    return index;
}

Sym *tensor_component(const Tensor *t, const size_t *idx)
{
    size_t i = tensor_index(t, idx);
    if (i == (size_t) -1) return NULL;
    return t->comp[i];
}

// ============================================================================
// Language bridge
// ============================================================================

static char *tensor_obj_str(const void *p)
{
    return tensor_to_str((const Tensor *) p);
}

Sym *tensor_as_sym(Tensor *t)
{
    return sym_obj("tensor", t, (void (*)(void *)) tensor_free, tensor_obj_str);
}

Tensor *tensor_from_sym(const Sym *s)
{
    if (!s || s->kind != SYM_OBJ) return NULL;
    if (!s->name || strcmp(s->name, "tensor") != 0) return NULL;
    return (Tensor *) s->obj;
}

// ============================================================================
// Simplification helpers: combine rational terms over a common denominator so
// that multivariate cancellations (Ricci = 0) actually happen.
// ============================================================================

static void split_term(const Sym *term, Sym **num_out, Sym **den_out)
{
    if (!term)
    {
        *num_out = sym_int(1);
        *den_out = sym_int(1);
        return;
    }
    size_t nf = (term->kind == SYM_MUL) ? term->nargs : 1;
    Sym **nums = (Sym **) malloc((nf + 1) * sizeof(Sym *));
    Sym **dens = (Sym **) malloc((nf + 1) * sizeof(Sym *));
    size_t nn = 0, nd = 0;

    for (size_t i = 0; i < nf; i++)
    {
        const Sym *f = (term->kind == SYM_MUL) ? term->args[i] : term;
        if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM && ex_is_negative(f->args[1]->num))
        {
            Exact *positive = ex_neg(f->args[1]->num);
            dens[nd++] = sym_pow(sym_ref(f->args[0]), sym_num(positive));
        }
        else
        {
            nums[nn++] = sym_ref((Sym *) f);
        }
    }
    *num_out = nn ? sym_mul_n(nums, nn) : sym_int(1);
    *den_out = nd ? sym_mul_n(dens, nd) : sym_int(1);
    free(nums);
    free(dens);
}

// --------------------------------------------------------------------------
// Multivariate rational simplification: polynomial GCD in one variable with
// symbolic coefficients, used to cancel common factors of num/den.
// --------------------------------------------------------------------------

typedef struct
{
    Sym **c;        // c[i] * v^i, owned
    size_t n;       // number of coefficients (0 = zero polynomial)
    const char *name; // variable name (set by spoly_to_sym callers)
} SPoly;

static void spoly_free(SPoly *p)
{
    for (size_t i = 0; i < p->n; i++) sym_free(p->c[i]);
    free(p->c);
    p->c = NULL;
    p->n = 0;
}

static void spoly_trim(SPoly *p)
{
    while (p->n > 0 && sym_is_zero(p->c[p->n - 1]))
    {
        sym_free(p->c[p->n - 1]);
        p->n--;
    }
}

static bool spoly_from_sym(const Sym *s, const char *v, SPoly *out)
{
    out->c = NULL;
    out->n = 0;
    out->name = v;
    Sym *e = sym_expand(s);
    size_t nterms = (e->kind == SYM_ADD) ? e->nargs : 1;

    size_t cap = 4;
    Sym **acc = (Sym **) calloc(cap, sizeof(Sym *));
    for (size_t i = 0; i < cap; i++) acc[i] = sym_int(0);

    for (size_t t = 0; t < nterms; t++)
    {
        const Sym *term = (e->kind == SYM_ADD) ? e->args[t] : e;
        size_t nf = (term->kind == SYM_MUL) ? term->nargs : 1;
        size_t exp = 0;
        Sym *coeff = sym_int(1);
        bool ok = true;

        for (size_t i = 0; i < nf; i++)
        {
            const Sym *f = (term->kind == SYM_MUL) ? term->args[i] : term;
            if (f->kind == SYM_VAR && strcmp(f->name, v) == 0)
            {
                exp += 1;
            }
            else if (f->kind == SYM_POW && f->args[0]->kind == SYM_VAR &&
                     strcmp(f->args[0]->name, v) == 0)
            {
                bool iok = false;
                int64_t p = (f->args[1]->kind == SYM_NUM) ? sym_to_i64(f->args[1], &iok) : 0;
                if (!iok || p < 0) { ok = false; break; }
                exp += (size_t) p;
            }
            else if (sym_depends_on(f, v))
            {
                ok = false;
                break;
            }
            else
            {
                coeff = sym_mul(coeff, sym_ref((Sym *) f));
            }
        }
        if (!ok)
        {
            sym_free(coeff);
            for (size_t z = 0; z < cap; z++) sym_free(acc[z]);
            free(acc);
            sym_free(e);
            out->c = NULL;
            out->n = 0;
            return false;
        }

        while (exp >= cap)
        {
            size_t ncap = cap * 2;
            acc = (Sym **) realloc(acc, ncap * sizeof(Sym *));
            for (size_t i = cap; i < ncap; i++) acc[i] = sym_int(0);
            cap = ncap;
        }
        Sym *sum = sym_add(acc[exp], coeff);
        acc[exp] = sum;
    }
    sym_free(e);

    while (cap > 0 && sym_is_zero(acc[cap - 1]))
    {
        sym_free(acc[cap - 1]);
        cap--;
    }
    out->c = acc;
    out->n = cap;
    return true;
}

static Sym *spoly_to_sym(const SPoly *p)
{
    if (p->n == 0) return sym_int(0);
    Sym **terms = (Sym **) malloc(p->n * sizeof(Sym *));
    size_t k = 0;
    for (size_t i = 0; i < p->n; i++)
    {
        if (sym_is_zero(p->c[i])) continue;
        if (i == 0) terms[k++] = sym_ref(p->c[i]);
        else
        {
            Sym *mon = sym_pow(sym_var(p->name ? p->name : "x"), sym_int((int64_t) i));
            terms[k++] = sym_mul(sym_ref(p->c[i]), mon);
        }
    }
    if (k == 0) { free(terms); return sym_int(0); }
    Sym *r = sym_add_n(terms, k);
    free(terms);
    return r;
}

static bool spoly_divmod(const SPoly *a, const SPoly *b, SPoly *q, SPoly *r, const char *var)
{
    (void) var;
    if (b->n == 0) return false;
    SPoly rem;
    rem.c = (Sym **) malloc(a->n * sizeof(Sym *));
    rem.n = a->n;
    for (size_t i = 0; i < a->n; i++) rem.c[i] = sym_ref(a->c[i]);

    q->n = (a->n >= b->n) ? a->n - b->n + 1 : 0;
    q->c = q->n ? (Sym **) calloc(q->n, sizeof(Sym *)) : NULL;
    for (size_t i = 0; i < q->n; i++) q->c[i] = sym_int(0);

    while (rem.n >= b->n && rem.n > 0)
    {
        size_t shift = rem.n - b->n;
        Sym *factor = sym_div(sym_ref(rem.c[rem.n - 1]), sym_ref(b->c[b->n - 1]));
        factor = sym_simplify(factor);

        Sym *qadd = sym_add(sym_ref(q->c[shift]), sym_ref(factor));
        sym_free(q->c[shift]);
        q->c[shift] = sym_simplify(qadd);
        sym_free(qadd);

        for (size_t i = 0; i < b->n; i++)
        {
            Sym *prod = sym_mul(sym_ref(factor), sym_ref(b->c[i]));
            Sym *nv = sym_sub(sym_ref(rem.c[i + shift]), prod); // consumes prod
            sym_free(rem.c[i + shift]);
            rem.c[i + shift] = sym_simplify(nv);
            sym_free(nv);
        }
        sym_free(factor);
        spoly_trim(&rem);
    }
    *r = rem;
    spoly_trim(q);
    return true;
}

static bool spoly_gcd(const SPoly *a, const SPoly *b, SPoly *g)
{
    SPoly x = {0}, y = {0};
    x.c = (Sym **) malloc(a->n * sizeof(Sym *));
    x.n = a->n;
    for (size_t i = 0; i < a->n; i++) x.c[i] = sym_ref(a->c[i]);
    y.c = (Sym **) malloc(b->n * sizeof(Sym *));
    y.n = b->n;
    for (size_t i = 0; i < b->n; i++) y.c[i] = sym_ref(b->c[i]);

    size_t guard = 0;
    while (y.n > 0 && guard++ < 256)
    {
        SPoly q = {0}, r = {0};
        if (!spoly_divmod(&x, &y, &q, &r, "v")) { spoly_free(&q); spoly_free(&r); break; }
        spoly_free(&q);
        spoly_free(&x);
        x = y;
        y = r;
    }
    spoly_free(&y);

    if (x.n == 0) { g->c = NULL; g->n = 0; return false; }
    // Keep an independent reference to the leading coefficient: the last
    // loop iteration frees the slot it came from.
    Sym *lc = sym_ref(x.c[x.n - 1]);
    for (size_t i = 0; i < x.n; i++)
    {
        Sym *q = sym_div(sym_ref(x.c[i]), sym_ref(lc));
        sym_free(x.c[i]);
        Sym *qs = sym_simplify(q);
        sym_free(q);
        x.c[i] = qs;
    }
    sym_free(lc);
    spoly_trim(&x);
    *g = x;
    return g->n > 0;
}

static size_t collect_varnames(const Sym *s, char names[][64], size_t n, size_t max)
{
    if (!s || n >= max) return n;
    if (s->kind == SYM_VAR)
    {
        for (size_t i = 0; i < n; i++) if (strcmp(names[i], s->name) == 0) return n;
        snprintf(names[n], 64, "%s", s->name);
        return n + 1;
    }
    for (size_t i = 0; i < s->nargs && n < max; i++) n = collect_varnames(s->args[i], names, n, max);
    return n;
}

// Cancel the polynomial GCD between numerator and denominator (multivariate).
static void reduce_fraction(Sym **num, Sym **den)
{
    char names[8][64];
    size_t nv = collect_varnames(*num, names, 0, 8);
    nv = collect_varnames(*den, names, nv, 8);

    for (int pass = 0; pass < 3; pass++)
    {
        bool changed = false;
        for (size_t vi = 0; vi < nv; vi++)
        {
            SPoly pn, pd;
            if (!spoly_from_sym(*num, names[vi], &pn)) { spoly_free(&pn); continue; }
            if (!spoly_from_sym(*den, names[vi], &pd)) { spoly_free(&pn); spoly_free(&pd); continue; }
            if (pn.n == 0 || pd.n == 0)
            {
                spoly_free(&pn);
                spoly_free(&pd);
                continue;
            }
            SPoly g;
            if (!spoly_gcd(&pn, &pd, &g) || g.n == 0)
            {
                spoly_free(&pn); spoly_free(&pd);
                continue;
            }
            bool trivial = (g.n == 1 && sym_is_one(g.c[0]));
            if (!trivial)
            {
                SPoly qn = {0}, rn = {0}, qd = {0}, rd = {0};
                spoly_divmod(&pn, &g, &qn, &rn, names[vi]);
                spoly_divmod(&pd, &g, &qd, &rd, names[vi]);
                qn.name = names[vi];
                qd.name = names[vi];
                if (rn.n == 0 && rd.n == 0)
                {
                    Sym *new_num = spoly_to_sym(&qn);
                    Sym *new_den = spoly_to_sym(&qd);
                    if (!sym_is_zero(new_den))
                    {
                        sym_free(*num);
                        sym_free(*den);
                        *num = new_num;
                        *den = new_den;
                        changed = true;
                    }
                    else
                    {
                        sym_free(new_num);
                        sym_free(new_den);
                    }
                }
                spoly_free(&qn); spoly_free(&rn);
                spoly_free(&qd); spoly_free(&rd);
            }
            spoly_free(&g);
            spoly_free(&pn);
            spoly_free(&pd);
            if (changed) break;
        }
        if (!changed) break;
    }
}

// Simplify an expression, then force a common denominator across its terms.
static Sym *simplify_deep(const Sym *s)
{
    Sym *e = sym_simplify(s);
    if (!e) return sym_int(0);

    if (e->kind != SYM_ADD)
    {
        Sym *num = NULL, *den = NULL;
        split_term(e, &num, &den);
        sym_free(e);
        if (sym_is_one(den))
        {
            sym_free(den);
            Sym *r = sym_simplify(num);
            sym_free(num);
            return r;
        }
        Sym *nexp = sym_expand(num);
        Sym *dexp = sym_expand(den);
        sym_free(num);
        sym_free(den);
        if (sym_is_zero(nexp))
        {
            sym_free(dexp);
            return nexp;
        }
        reduce_fraction(&nexp, &dexp);
        Sym *frac = sym_div(nexp, dexp);
        Sym *r = sym_simplify(frac);
        sym_free(frac);
        return r;
    }

    size_t n = e->nargs;
    Sym **nums = (Sym **) malloc(n * sizeof(Sym *));
    Sym **dens = (Sym **) malloc(n * sizeof(Sym *));
    bool any_den = false;
    for (size_t i = 0; i < n; i++)
    {
        split_term(e->args[i], &nums[i], &dens[i]);
        if (!sym_is_one(dens[i])) any_den = true;
    }
    sym_free(e);

    if (!any_den)
    {
        Sym *sum = sym_add_n(nums, n);
        free(nums);
        for (size_t i = 0; i < n; i++) sym_free(dens[i]);
        free(dens);
        Sym *r = sym_simplify(sum);
        sym_free(sum);
        return r;
    }

    // Common denominator: N = sum_i num_i * prod_{j != i} den_j, D = prod_j den_j.
    Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
    for (size_t i = 0; i < n; i++)
    {
        Sym **fac = (Sym **) malloc(n * sizeof(Sym *));
        size_t k = 0;
        fac[k++] = sym_ref(nums[i]);
        for (size_t j = 0; j < n; j++)
            if (j != i) fac[k++] = sym_ref(dens[j]);
        terms[i] = sym_mul_n(fac, k);
        free(fac);
    }
    Sym *Dfac = sym_mul_n(dens, n); // consumes dens
    free(dens);
    Sym *N = sym_add_n(terms, n);
    free(terms);
    for (size_t i = 0; i < n; i++) sym_free(nums[i]);
    free(nums);

    Sym *Nexp = sym_expand(N);
    sym_free(N);
    Sym *Ns = sym_simplify(Nexp);
    sym_free(Nexp);
    if (sym_is_zero(Ns))
    {
        sym_free(Dfac);
        return Ns;
    }
    Sym *Dexp = sym_expand(Dfac);
    sym_free(Dfac);
    Sym *Ds = sym_simplify(Dexp);
    sym_free(Dexp);
    if (sym_is_one(Ds))
    {
        sym_free(Ds);
        return Ns;
    }
    reduce_fraction(&Ns, &Ds);
    Sym *frac = sym_div(Ns, Ds);
    Sym *r = sym_simplify(frac);
    sym_free(frac);
    return r;
}

// ============================================================================
// Index helpers
// ============================================================================

static Sym *comp2(const Tensor *t, size_t i, size_t j)
{
    size_t idx[2] = { i, j };
    return tensor_component(t, idx);
}

static Sym *comp3(const Tensor *t, size_t i, size_t j, size_t k)
{
    size_t idx[3] = { i, j, k };
    return tensor_component(t, idx);
}

static Sym *comp4(const Tensor *t, size_t i, size_t j, size_t k, size_t l)
{
    size_t idx[4] = { i, j, k, l };
    return tensor_component(t, idx);
}

static Tensor *new_like(const Tensor *src, const char *name, size_t rank, const bool *upper)
{
    Tensor *t = (Tensor *) calloc(1, sizeof(Tensor));
    t->name = strdup(name ? name : "T");
    t->dim = src->dim;
    t->rank = rank;
    t->ncomp = dim_pow(src->dim, rank);
    t->upper = (bool *) calloc(rank ? rank : 1, sizeof(bool));
    if (upper) memcpy(t->upper, upper, rank * sizeof(bool));
    t->coords = copy_coords_from(src);
    t->comp = (Sym **) calloc(t->ncomp, sizeof(Sym *));
    for (size_t i = 0; i < t->ncomp; i++) t->comp[i] = sym_int(0);
    return t;
}

static bool has_coords(const Tensor *t)
{
    return t && t->coords;
}

// ============================================================================
// Inverse metric
// ============================================================================

Tensor *tensor_inverse_metric(const Tensor *g)
{
    if (!g || g->rank != 2 || g->dim == 0) return NULL;
    size_t n = g->dim;

    Sym **M = (Sym **) malloc(n * n * sizeof(Sym *));
    Sym **Inv = (Sym **) malloc(n * n * sizeof(Sym *));
    for (size_t i = 0; i < n; i++)
    {
        for (size_t j = 0; j < n; j++)
        {
            M[i * n + j] = sym_ref(comp2(g, i, j));
            Inv[i * n + j] = (i == j) ? sym_int(1) : sym_int(0);
        }
    }

    for (size_t col = 0; col < n; col++)
    {
        size_t pivot = (size_t) -1;
        for (size_t r = col; r < n; r++)
        {
            if (!sym_is_zero(M[r * n + col])) { pivot = r; break; }
        }
        if (pivot == (size_t) -1)
        {
            for (size_t i = 0; i < n * n; i++) { sym_free(M[i]); sym_free(Inv[i]); }
            free(M); free(Inv);
            return NULL;
        }
        if (pivot != col)
        {
            for (size_t j = 0; j < n; j++)
            {
                Sym *t = M[col * n + j]; M[col * n + j] = M[pivot * n + j]; M[pivot * n + j] = t;
                t = Inv[col * n + j]; Inv[col * n + j] = Inv[pivot * n + j]; Inv[pivot * n + j] = t;
            }
        }

        Sym *pv = sym_ref(M[col * n + col]);
        for (size_t j = 0; j < n; j++)
        {
            Sym *a = sym_div(sym_ref(M[col * n + j]), sym_ref(pv));
            sym_free(M[col * n + j]);
            M[col * n + j] = sym_simplify(a);
            sym_free(a);
            Sym *b = sym_div(sym_ref(Inv[col * n + j]), sym_ref(pv));
            sym_free(Inv[col * n + j]);
            Inv[col * n + j] = sym_simplify(b);
            sym_free(b);
        }
        sym_free(pv);

        for (size_t r = 0; r < n; r++)
        {
            if (r == col) continue;
            Sym *factor = sym_ref(M[r * n + col]);
            if (sym_is_zero(factor)) { sym_free(factor); continue; }
            for (size_t j = 0; j < n; j++)
            {
                Sym *prod = sym_mul(sym_ref(factor), sym_ref(M[col * n + j]));
                Sym *val = sym_sub(sym_ref(M[r * n + j]), prod); // consumes prod
                sym_free(M[r * n + j]);
                M[r * n + j] = sym_simplify(val);
                sym_free(val);

                Sym *prod2 = sym_mul(sym_ref(factor), sym_ref(Inv[col * n + j]));
                Sym *val2 = sym_sub(sym_ref(Inv[r * n + j]), prod2); // consumes prod2
                sym_free(Inv[r * n + j]);
                Inv[r * n + j] = sym_simplify(val2);
                sym_free(val2);
            }
            sym_free(factor);
        }
    }

    Tensor *inv = (Tensor *) calloc(1, sizeof(Tensor));
    inv->name = strdup("g_inv");
    inv->dim = n;
    inv->rank = 2;
    inv->ncomp = n * n;
    inv->upper = (bool *) calloc(2, sizeof(bool));
    inv->upper[0] = inv->upper[1] = true;
    inv->coords = copy_coords_from(g);
    inv->comp = (Sym **) calloc(n * n, sizeof(Sym *));
    for (size_t i = 0; i < n * n; i++)
    {
        inv->comp[i] = simplify_deep(Inv[i]);
        sym_free(Inv[i]);
        sym_free(M[i]);
    }
    free(Inv);
    free(M);
    return inv;
}

// ============================================================================
// Christoffel symbols
// ============================================================================

static Tensor *christoffel_from(const Tensor *g, const Tensor *ginv)
{
    size_t n = g->dim;
    bool upper[3] = { true, false, false };
    Tensor *gamma = new_like(g, "Gamma", 3, upper);

    for (size_t a = 0; a < n; a++)
    {
        for (size_t b = 0; b < n; b++)
        {
            for (size_t c = 0; c < n; c++)
            {
                Sym **dsum = (Sym **) malloc(n * sizeof(Sym *));
                size_t dn = 0;
                for (size_t d = 0; d < n; d++)
                {
                    Sym *gbc = comp2(g, b, c);
                    Sym *gdc = comp2(g, d, c);
                    Sym *gdb = comp2(g, d, b);
                    Sym *t1 = (!has_coords(g)) ? sym_int(0) : sym_diff(gdc, g->coords[b]);
                    Sym *t2 = (!has_coords(g)) ? sym_int(0) : sym_diff(gdb, g->coords[c]);
                    Sym *t3 = (!has_coords(g)) ? sym_int(0) : sym_diff(gbc, g->coords[d]);
                    Sym *inner = sym_add(t1, sym_sub(t2, t3));
                    Sym *term = sym_mul(sym_ref(comp2(ginv, a, d)), inner);
                    dsum[dn++] = term;
                }
                Sym *sum = sym_add_n(dsum, dn);
                free(dsum);
                Sym *half = sym_div(sum, sym_int(2));
                gamma->comp[a * n * n + b * n + c] = simplify_deep(half);
                sym_free(half);
            }
        }
    }
    return gamma;
}

Tensor *tensor_christoffel(const Tensor *g)
{
    Tensor *ginv = tensor_inverse_metric(g);
    if (!ginv) return NULL;
    Tensor *gamma = christoffel_from(g, ginv);
    tensor_free(ginv);
    return gamma;
}

// ============================================================================
// Riemann and Ricci curvature
// ============================================================================

static Tensor *riemann_from(const Tensor *g, const Tensor *gamma)
{
    size_t n = g->dim;
    bool upper[4] = { true, false, false, false };
    Tensor *R = new_like(g, "Riemann", 4, upper);
    bool coords_ok = has_coords(g);

    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
            for (size_t c = 0; c < n; c++)
                for (size_t d = 0; d < n; d++)
                {
                    Sym *term1 = coords_ok ? sym_diff(comp3(gamma, a, b, d), g->coords[c]) : sym_int(0);
                    Sym *term2 = coords_ok ? sym_diff(comp3(gamma, a, b, c), g->coords[d]) : sym_int(0);
                    Sym *t = sym_sub(term1, term2);

                    Sym **p1 = (Sym **) malloc(n * sizeof(Sym *));
                    Sym **p2 = (Sym **) malloc(n * sizeof(Sym *));
                    size_t k = 0;
                    for (size_t e = 0; e < n; e++)
                    {
                        Sym *ace = comp3(gamma, a, c, e);
                        Sym *ebd = comp3(gamma, e, b, d);
                        p1[k] = sym_mul(sym_ref(ace), sym_ref(ebd));

                        Sym *ade = comp3(gamma, a, d, e);
                        Sym *ebc = comp3(gamma, e, b, c);
                        p2[k] = sym_mul(sym_ref(ade), sym_ref(ebc));
                        k++;
                    }
                    Sym *s1 = sym_add_n(p1, k);
                    Sym *s2 = sym_add_n(p2, k);
                    free(p1); free(p2);
                    Sym *total = sym_add(t, sym_sub(s1, s2));
                    R->comp[a * n * n * n + b * n * n + c * n + d] = simplify_deep(total);
                    sym_free(total);
                }
    return R;
}

Tensor *tensor_riemann(const Tensor *g)
{
    Tensor *ginv = tensor_inverse_metric(g);
    if (!ginv) return NULL;
    Tensor *gamma = christoffel_from(g, ginv);
    Tensor *R = riemann_from(g, gamma);
    tensor_free(gamma);
    tensor_free(ginv);
    return R;
}

Tensor *tensor_riemann_lower(const Tensor *g)
{
    Tensor *R = tensor_riemann(g);
    if (!R) return NULL;
    size_t n = g->dim;
    bool lower[4] = { false, false, false, false };
    Tensor *Rlow = new_like(g, "Riemann_lower", 4, lower);
    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
            for (size_t c = 0; c < n; c++)
                for (size_t d = 0; d < n; d++)
                {
                    Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
                    size_t k = 0;
                    for (size_t e = 0; e < n; e++)
                    {
                        Sym *gae = comp2(g, a, e);
                        if (sym_is_zero(gae)) continue;
                        terms[k++] = sym_mul(sym_ref(gae), sym_ref(comp4(R, e, b, c, d)));
                    }
                    Sym *sum = sym_add_n(terms, k);
                    free(terms);
                    Rlow->comp[a * n * n * n + b * n * n + c * n + d] = simplify_deep(sum);
                    sym_free(sum);
                }
    tensor_free(R);
    return Rlow;
}

Tensor *tensor_ricci(const Tensor *g)
{
    Tensor *ginv = tensor_inverse_metric(g);
    if (!ginv) return NULL;
    Tensor *gamma = christoffel_from(g, ginv);
    Tensor *R = riemann_from(g, gamma);
    size_t n = g->dim;
    bool lower[2] = { false, false };
    Tensor *Ric = new_like(g, "Ricci", 2, lower);

    for (size_t b = 0; b < n; b++)
        for (size_t d = 0; d < n; d++)
        {
            Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
            size_t k = 0;
            for (size_t a = 0; a < n; a++)
                terms[k++] = sym_ref(comp4(R, a, b, a, d));
            Sym *sum = sym_add_n(terms, k);
            free(terms);
            Ric->comp[b * n + d] = simplify_deep(sum);
            sym_free(sum);
        }
    tensor_free(R);
    tensor_free(gamma);
    tensor_free(ginv);
    return Ric;
}

Sym *tensor_ricci_scalar(const Tensor *g)
{
    Tensor *gingv = tensor_inverse_metric(g);
    Tensor *Ric = tensor_ricci(g);
    if (!gingv || !Ric)
    {
        if (gingv) tensor_free(gingv);
        if (Ric) tensor_free(Ric);
        return sym_int(0);
    }
    size_t n = g->dim;
    Sym **terms = (Sym **) malloc(n * n * sizeof(Sym *));
    size_t k = 0;
    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
        {
            Sym *gab = comp2(gingv, a, b);
            if (sym_is_zero(gab)) continue;
            Sym *rab = comp2(Ric, a, b);
            if (sym_is_zero(rab)) continue;
            terms[k++] = sym_mul(sym_ref(gab), sym_ref(rab));
        }
    Sym *sum = sym_add_n(terms, k);
    free(terms);
    Sym *r = simplify_deep(sum);
    sym_free(sum);
    tensor_free(Ric);
    tensor_free(gingv);
    return r;
}

Tensor *tensor_einstein(const Tensor *g)
{
    Tensor *ginv = tensor_inverse_metric(g);
    Tensor *Ric = tensor_ricci(g);
    if (!ginv || !Ric)
    {
        if (ginv) tensor_free(ginv);
        if (Ric) tensor_free(Ric);
        return NULL;
    }
    size_t n = g->dim;
    Sym *R = tensor_ricci_scalar(g);
    bool lower[2] = { false, false };
    Tensor *G = new_like(g, "Einstein", 2, lower);
    Sym *halfR = sym_div(sym_ref(R), sym_int(2));

    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
        {
            Sym *rab = sym_ref(comp2(Ric, a, b));
            Sym *term = sym_mul(sym_ref(halfR), sym_ref(comp2(g, a, b)));
            Sym *val = sym_sub(rab, term); // consumes term
            G->comp[a * n + b] = simplify_deep(val);
            sym_free(val);
        }
    sym_free(halfR);
    sym_free(R);
    tensor_free(Ric);
    tensor_free(ginv);
    return G;
}

Sym *tensor_kretschmann(const Tensor *g)
{
    Tensor *Rlow = tensor_riemann_lower(g);
    Tensor *ginv = tensor_inverse_metric(g);
    if (!Rlow || !ginv)
    {
        if (Rlow) tensor_free(Rlow);
        if (ginv) tensor_free(ginv);
        return sym_int(0);
    }
    size_t n = g->dim;

    // Raise indices one at a time: R^{abcd}.
    Tensor *cur = tensor_copy(Rlow);
    for (size_t pos = 0; pos < 4; pos++)
    {
        bool upper[4];
        for (size_t i = 0; i < 4; i++) upper[i] = (i <= pos);
        Tensor *next = new_like(g, "Riemann_up", 4, upper);
        size_t idx[4];
        for (size_t a = 0; a < n; a++)
            for (size_t b = 0; b < n; b++)
                for (size_t c = 0; c < n; c++)
                    for (size_t d = 0; d < n; d++)
                    {
                        idx[0] = a; idx[1] = b; idx[2] = c; idx[3] = d;
                        Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
                        size_t k = 0;
                        for (size_t e = 0; e < n; e++)
                        {
                            idx[pos] = e;
                            Sym *src = tensor_component(cur, idx);
                            if (!src || sym_is_zero(src)) continue;
                            Sym *gfac = (pos == 0) ? comp2(ginv, a, e)
                                      : (pos == 1) ? comp2(ginv, b, e)
                                      : (pos == 2) ? comp2(ginv, c, e)
                                      : comp2(ginv, d, e);
                            if (!gfac || sym_is_zero(gfac)) continue;
                            terms[k++] = sym_mul(sym_ref(gfac), sym_ref(src));
                        }
                        idx[pos] = pos == 0 ? a : (pos == 1 ? b : (pos == 2 ? c : d));
                        Sym *sum = sym_add_n(terms, k);
                        free(terms);
                        Sym *simp = simplify_deep(sum);
                        sym_free(sum);
                        next->comp[a * n * n * n + b * n * n + c * n + d] = simp;
                    }
        tensor_free(cur);
        cur = next;
    }

    Sym *acc = sym_int(0);
    for (size_t i = 0; i < Rlow->ncomp; i++)
    {
        if (sym_is_zero(Rlow->comp[i]) || sym_is_zero(cur->comp[i])) continue;
        Sym *term = sym_mul(sym_ref(Rlow->comp[i]), sym_ref(cur->comp[i]));
        Sym *st = simplify_deep(term);
        sym_free(term);
        Sym *sum = sym_add(sym_ref(acc), st);
        Sym *simp = simplify_deep(sum);
        sym_free(sum);
        sym_free(acc);
        acc = simp;
    }
    Sym *K = acc;
    tensor_free(cur);
    tensor_free(Rlow);
    tensor_free(ginv);
    return K;
}

// ============================================================================
// Covariant derivative
// ============================================================================

Tensor *tensor_covariant_derivative(const Tensor *field, const Tensor *g)
{
    if (!field || !g) return NULL;
    Tensor *ginv = tensor_inverse_metric(g);
    if (!ginv) return NULL;
    Tensor *Gamma = christoffel_from(g, ginv);
    size_t n = g->dim;
    size_t nr = field->rank;
    size_t newrank = nr + 1;

    bool *upper = (bool *) calloc(newrank, sizeof(bool));
    upper[0] = false; // derivative index is covariant
    for (size_t i = 0; i < nr; i++) upper[i + 1] = field->upper[i];

    Tensor *out = new_like(g, "nabla", newrank, upper);
    free(upper);

    size_t total = dim_pow(n, newrank);
    size_t *idx = (size_t *) malloc(newrank * sizeof(size_t));
    size_t *fidx = (size_t *) malloc((nr ? nr : 1) * sizeof(size_t));

    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t i = newrank; i-- > 0;)
        {
            idx[i] = rem % n;
            rem /= n;
        }
        size_t c = idx[0];
        for (size_t i = 0; i < nr; i++) fidx[i] = idx[i + 1];

        Sym *base = tensor_component(field, fidx);
        Sym *value = (!has_coords(g)) ? sym_int(0) : sym_diff(base, g->coords[c]);

        // Upper indices: + Gamma^a_{c e} T(... e ...)
        for (size_t i = 0; i < nr; i++)
        {
            if (!field->upper[i]) continue;
            Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
            size_t k = 0;
            for (size_t e = 0; e < n; e++)
            {
                size_t save = fidx[i];
                fidx[i] = e;
                Sym *comp = tensor_component(field, fidx);
                fidx[i] = save;
                if (!comp || sym_is_zero(comp)) continue;
                Sym *gam = comp3(Gamma, idx[i + 1], c, e);
                if (!gam || sym_is_zero(gam)) continue;
                terms[k++] = sym_mul(sym_ref(gam), sym_ref(comp));
            }
            Sym *s = sym_add_n(terms, k);
            free(terms);
            Sym *nv = sym_add(value, s); // consumes value
            value = nv;
        }

        // Lower indices: - Gamma^e_{c a} T(... e ...)
        for (size_t i = 0; i < nr; i++)
        {
            if (field->upper[i]) continue;
            Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
            size_t k = 0;
            for (size_t e = 0; e < n; e++)
            {
                size_t save = fidx[i];
                fidx[i] = e;
                Sym *comp = tensor_component(field, fidx);
                fidx[i] = save;
                if (!comp || sym_is_zero(comp)) continue;
                Sym *gam = comp3(Gamma, e, c, idx[i + 1]);
                if (!gam || sym_is_zero(gam)) continue;
                Sym *term = sym_mul(sym_ref(gam), sym_ref(comp));
                terms[k++] = sym_neg(term);
            }
            Sym *s = sym_add_n(terms, k);
            free(terms);
            Sym *nv = sym_add(value, s); // consumes value
            value = nv;
        }

        out->comp[flat] = simplify_deep(value);
        sym_free(value);
    }

    free(idx);
    free(fidx);
    tensor_free(Gamma);
    tensor_free(ginv);
    return out;
}

// ============================================================================
// Lie derivative
// ============================================================================

Tensor *tensor_lie_derivative(const Tensor *field, const Tensor *vector, const Tensor *g)
{
    if (!field || !vector || !g || vector->rank != 1) return NULL;
    size_t n = g->dim;
    Tensor *v_up = NULL;
    const Tensor *v = vector;
    if (!vector->upper[0])
    {
        v_up = tensor_raise(vector, 0, g);
        v = v_up;
    }

    Tensor *out = new_like(field, "Lie", field->rank, field->upper);
    size_t nr = field->rank;
    size_t total = dim_pow(n, nr);
    size_t *idx = (size_t *) malloc((nr ? nr : 1) * sizeof(size_t));

    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t i = nr; i-- > 0;)
        {
            idx[i] = rem % n;
            rem /= n;
        }
        Sym *value = sym_int(0);
        if (has_coords(g))
        {
            // v^c d_c T
            Sym **derivs = (Sym **) malloc(n * sizeof(Sym *));
            size_t k = 0;
            for (size_t c = 0; c < n; c++)
            {
                Sym *vc = comp2(v, c, 0);
                if (sym_is_zero(vc)) continue;
                Sym *dT = sym_diff(tensor_component(field, idx), g->coords[c]);
                derivs[k++] = sym_mul(sym_ref(vc), dT);
            }
            sym_free(value);
            value = sym_add_n(derivs, k);
            free(derivs);

            for (size_t i = 0; i < nr; i++)
            {
                if (field->upper[i])
                {
                    size_t save = idx[i];
                    Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
                    size_t kk = 0;
                    for (size_t c = 0; c < n; c++)
                    {
                        idx[i] = c;
                        Sym *comp = tensor_component(field, idx);
                        idx[i] = save;
                        if (!comp || sym_is_zero(comp)) continue;
                        Sym *dv = sym_diff(comp2(v, save, 0), g->coords[c]);
                        terms[kk++] = sym_neg(sym_mul(sym_ref(comp), dv));
                    }
                    Sym *s = sym_add_n(terms, kk);
                    free(terms);
                    Sym *nv = sym_add(value, s); // consumes value
                    value = nv;
                }
                else
                {
                    size_t save = idx[i];
                    Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
                    size_t kk = 0;
                    for (size_t c = 0; c < n; c++)
                    {
                        idx[i] = c;
                        Sym *comp = tensor_component(field, idx);
                        idx[i] = save;
                        if (!comp || sym_is_zero(comp)) continue;
                        Sym *dv = sym_diff(comp2(v, c, 0), g->coords[save]);
                        terms[kk++] = sym_mul(sym_ref(comp), dv);
                    }
                    Sym *s = sym_add_n(terms, kk);
                    free(terms);
                    Sym *nv = sym_add(value, s); // consumes value
                    value = nv;
                }
            }
        }
        out->comp[flat] = simplify_deep(value);
        sym_free(value);
    }

    free(idx);
    if (v_up) tensor_free(v_up);
    return out;
}

// ============================================================================
// Exterior calculus
// ============================================================================

static void permute(size_t *a, size_t k, size_t n,
                    void (*cb)(const size_t *, void *), void *ctx)
{
    if (k == n)
    {
        cb(a, ctx);
        return;
    }
    for (size_t i = k; i < n; i++)
    {
        size_t t = a[k]; a[k] = a[i]; a[i] = t;
        permute(a, k + 1, n, cb, ctx);
        t = a[k]; a[k] = a[i]; a[i] = t;
    }
}

static int perm_sign(const size_t *p, size_t n)
{
    int sign = 1;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (p[i] > p[j]) sign = -sign;
    return sign;
}

typedef struct
{
    const Tensor *a;
    const Tensor *b;
    const size_t *out_idx;
    Sym *acc;
    size_t p;
    size_t n;
    size_t dim;
    size_t ai[4], bi[4];
} WedgeCtx;

static void wedge_perm(const size_t *perm, void *vctx)
{
    WedgeCtx *ctx = (WedgeCtx *) vctx;
    size_t idx[8];
    for (size_t i = 0; i < ctx->p; i++) idx[i] = ctx->out_idx[perm[i]];
    for (size_t i = ctx->p; i < ctx->n; i++) idx[i] = ctx->out_idx[perm[i]];

    size_t aidx[4], bidx[4];
    for (size_t i = 0; i < ctx->p; i++) aidx[i] = idx[i];
    for (size_t i = 0; i < ctx->n - ctx->p; i++) bidx[i] = idx[ctx->p + i];

    Sym *ca = tensor_component(ctx->a, aidx);
    Sym *cb = tensor_component(ctx->b, bidx);
    if (!ca || !cb) return;
    if (sym_is_zero(ca) || sym_is_zero(cb)) return;

    Sym *term = sym_mul(sym_ref(ca), sym_ref(cb));
    if (perm_sign(perm, ctx->n) < 0) term = sym_neg(term);
    Sym *sum = sym_add(ctx->acc, term);
    ctx->acc = sum;
}

Tensor *tensor_wedge(const Tensor *a, const Tensor *b)
{
    if (!a || !b || a->dim != b->dim) return NULL;
    if (a->rank + b->rank > 4) return NULL; // keep permutation enumeration bounded
    size_t n = a->dim;
    size_t p = a->rank, q = b->rank, r = p + q;
    bool *upper = (bool *) calloc(r ? r : 1, sizeof(bool));
    Tensor *out = new_like(a, "wedge", r, upper);
    free(upper);

    size_t total = dim_pow(n, r);
    size_t *idx = (size_t *) malloc((r ? r : 1) * sizeof(size_t));
    size_t *perm = (size_t *) malloc((r ? r : 1) * sizeof(size_t));
    for (size_t i = 0; i < r; i++) perm[i] = i;

    // (p+q)!/(p!q!) normalisation.
    long fact = 1;
    for (size_t i = 2; i <= r; i++) fact *= (long) i;
    long fp = 1;
    for (size_t i = 2; i <= p; i++) fp *= (long) i;
    long fq = 1;
    for (size_t i = 2; i <= q; i++) fq *= (long) i;
    long norm = fact / (fp * fq);

    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t i = r; i-- > 0;)
        {
            idx[i] = rem % n;
            rem /= n;
        }
        WedgeCtx ctx;
        ctx.a = a;
        ctx.b = b;
        ctx.out_idx = idx;
        ctx.acc = NULL;
        Sym *zero = sym_int(0);
        ctx.acc = zero;
        ctx.p = p;
        ctx.n = r;
        ctx.dim = n;
        permute(perm, 0, r, wedge_perm, &ctx);

        Sym *scaled = sym_div(ctx.acc, sym_int(norm));
        out->comp[flat] = simplify_deep(scaled);
        sym_free(scaled);
    }

    free(idx);
    free(perm);
    return out;
}

Tensor *tensor_exterior_derivative(const Tensor *form, const Tensor *g)
{
    if (!form || !g || !g->coords) return NULL;
    size_t n = g->dim;
    size_t p = form->rank;
    size_t r = p + 1;
    bool *upper = (bool *) calloc(r, sizeof(bool));
    Tensor *out = new_like(g, "d", r, upper);
    free(upper);

    size_t total = dim_pow(n, r);
    size_t *idx = (size_t *) malloc(r * sizeof(size_t));
    size_t *fidx = (size_t *) malloc((p ? p : 1) * sizeof(size_t));

    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t i = r; i-- > 0;)
        {
            idx[i] = rem % n;
            rem /= n;
        }
        Sym **terms = (Sym **) malloc(r * sizeof(Sym *));
        size_t k = 0;
        for (size_t skip = 0; skip < r; skip++)
        {
            size_t m = 0;
            for (size_t i = 0; i < r; i++)
                if (i != skip) fidx[m++] = idx[i];
            Sym *comp = tensor_component(form, fidx);
            if (!comp || sym_is_zero(comp)) continue;
            Sym *deriv = sym_diff(comp, g->coords[idx[skip]]);
            if (skip % 2 == 1) deriv = sym_neg(deriv);
            terms[k++] = deriv;
        }
        Sym *sum = sym_add_n(terms, k);
        free(terms);
        out->comp[flat] = simplify_deep(sum);
        sym_free(sum);
    }

    free(idx);
    free(fidx);
    return out;
}

static bool tensor_all_zero(const Tensor *t)
{
    for (size_t i = 0; i < t->ncomp; i++)
        if (!sym_is_zero(t->comp[i])) return false;
    return true;
}

bool tensor_is_closed(const Tensor *form, const Tensor *g, char **why)
{
    Tensor *d = tensor_exterior_derivative(form, g);
    if (!d)
    {
        if (why) *why = strdup("could not differentiate form");
        return false;
    }
    bool closed = tensor_all_zero(d);
    if (!closed && why)
    {
        for (size_t i = 0; i < d->ncomp; i++)
        {
            if (!sym_is_zero(d->comp[i]))
            {
                char *s = sym_to_str(d->comp[i]);
                size_t len = strlen(s) + 64;
                *why = (char *) malloc(len);
                snprintf(*why, len, "d(omega) has nonzero component: %s", s);
                free(s);
                break;
            }
        }
    }
    tensor_free(d);
    return closed;
}

bool tensor_exterior_derivative_squared_zero(const Tensor *form, const Tensor *g, char **why)
{
    Tensor *d1 = tensor_exterior_derivative(form, g);
    if (!d1)
    {
        if (why) *why = strdup("first derivative failed");
        return false;
    }
    Tensor *d2 = tensor_exterior_derivative(d1, g);
    tensor_free(d1);
    if (!d2)
    {
        if (why) *why = strdup("second derivative failed");
        return false;
    }
    bool zero = tensor_all_zero(d2);
    if (!zero && why)
    {
        for (size_t i = 0; i < d2->ncomp; i++)
        {
            if (!sym_is_zero(d2->comp[i]))
            {
                char *s = sym_to_str(d2->comp[i]);
                size_t len = strlen(s) + 64;
                *why = (char *) malloc(len);
                snprintf(*why, len, "d(d(omega)) != 0: component %s", s);
                free(s);
                break;
            }
        }
    }
    tensor_free(d2);
    return zero;
}

// ============================================================================
// Index gymnastics
// ============================================================================

Tensor *tensor_contract(const Tensor *a, size_t i, size_t j)
{
    if (!a || i >= a->rank || j >= a->rank || i == j) return NULL;
    if (a->upper[i] == a->upper[j]) return NULL;
    size_t n = a->dim;
    size_t r = a->rank - 2;
    bool *upper = (bool *) calloc(r ? r : 1, sizeof(bool));
    size_t m = 0;
    for (size_t k = 0; k < a->rank; k++)
        if (k != i && k != j) upper[m++] = a->upper[k];

    Tensor *out = new_like(a, "contract", r, upper);
    free(upper);

    size_t total = dim_pow(n, r);
    size_t *idx = (size_t *) malloc((r ? r : 1) * sizeof(size_t));
    size_t *full = (size_t *) malloc(a->rank * sizeof(size_t));

    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t k = r; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        size_t m2 = 0;
        for (size_t k = 0; k < a->rank; k++)
        {
            if (k == i || k == j) continue;
            full[k] = idx[m2++];
        }
        Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
        size_t cnt = 0;
        for (size_t e = 0; e < n; e++)
        {
            full[i] = e;
            full[j] = e;
            Sym *c = tensor_component(a, full);
            if (c && !sym_is_zero(c)) terms[cnt++] = sym_ref(c);
        }
        Sym *sum = sym_add_n(terms, cnt);
        free(terms);
        out->comp[flat] = simplify_deep(sum);
        sym_free(sum);
    }

    free(idx);
    free(full);
    return out;
}

Tensor *tensor_raise(const Tensor *a, size_t i, const Tensor *g)
{
    if (!a || i >= a->rank) return NULL;
    Tensor *ginv = tensor_inverse_metric(g);
    if (!ginv) return NULL;
    size_t n = a->dim;
    Tensor *out = new_like(a, "raised", a->rank, a->upper);
    out->upper[i] = true;

    size_t total = dim_pow(n, a->rank);
    size_t *idx = (size_t *) malloc(a->rank * sizeof(size_t));
    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t k = a->rank; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
        size_t cnt = 0;
        for (size_t e = 0; e < n; e++)
        {
            size_t save = idx[i];
            idx[i] = e;
            Sym *c = tensor_component(a, idx);
            idx[i] = save;
            if (!c || sym_is_zero(c)) continue;
            size_t gidx[2] = { idx[i], e };
            Sym *gval = tensor_component(ginv, gidx);
            if (!gval || sym_is_zero(gval)) continue;
            terms[cnt++] = sym_mul(sym_ref(gval), sym_ref(c));
        }
        Sym *sum = sym_add_n(terms, cnt);
        free(terms);
        out->comp[flat] = simplify_deep(sum);
        sym_free(sum);
    }
    free(idx);
    tensor_free(ginv);
    return out;
}

Tensor *tensor_lower(const Tensor *a, size_t i, const Tensor *g)
{
    if (!a || i >= a->rank) return NULL;
    size_t n = a->dim;
    Tensor *out = new_like(a, "lowered", a->rank, a->upper);
    out->upper[i] = false;

    size_t total = dim_pow(n, a->rank);
    size_t *idx = (size_t *) malloc(a->rank * sizeof(size_t));
    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t k = a->rank; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
        size_t cnt = 0;
        for (size_t e = 0; e < n; e++)
        {
            size_t save = idx[i];
            idx[i] = e;
            Sym *c = tensor_component(a, idx);
            idx[i] = save;
            if (!c || sym_is_zero(c)) continue;
            size_t gidx[2] = { idx[i], e };
            Sym *gval = comp2(g, gidx[0], gidx[1]);
            if (!gval || sym_is_zero(gval)) continue;
            terms[cnt++] = sym_mul(sym_ref(gval), sym_ref(c));
        }
        Sym *sum = sym_add_n(terms, cnt);
        free(terms);
        out->comp[flat] = simplify_deep(sum);
        sym_free(sum);
    }
    free(idx);
    return out;
}

Tensor *tensor_symmetrize(const Tensor *a, size_t i, size_t j)
{
    if (!a || i >= a->rank || j >= a->rank || i == j) return NULL;
    if (a->upper[i] != a->upper[j]) return tensor_copy(a);
    size_t n = a->dim;
    Tensor *out = tensor_copy(a);
    size_t *idx = (size_t *) malloc(a->rank * sizeof(size_t));

    for (size_t flat = 0; flat < a->ncomp; flat++)
    {
        size_t rem = flat;
        for (size_t k = a->rank; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        size_t orig_i = idx[i], orig_j = idx[j];
        idx[i] = orig_j;
        idx[j] = orig_i;
        Sym *swapped = tensor_component(a, idx);
        Sym *sum = sym_add(sym_ref(a->comp[flat]), sym_ref(swapped));
        Sym *val = sym_div(sum, sym_int(2));
        Sym *simp = simplify_deep(val);
        sym_free(val);
        if (sym_is_zero(simp))
        {
            sym_free(simp);
            continue;
        }
        sym_free(out->comp[flat]);
        out->comp[flat] = simp;
    }
    free(idx);
    return out;
}

Tensor *tensor_antisymmetrize(const Tensor *a, size_t i, size_t j)
{
    if (!a || i >= a->rank || j >= a->rank || i == j) return NULL;
    if (a->upper[i] != a->upper[j]) return tensor_copy(a);
    size_t n = a->dim;
    Tensor *out = tensor_copy(a);
    size_t *idx = (size_t *) malloc(a->rank * sizeof(size_t));

    for (size_t flat = 0; flat < a->ncomp; flat++)
    {
        size_t rem = flat;
        for (size_t k = a->rank; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        size_t orig_i = idx[i], orig_j = idx[j];
        idx[i] = orig_j;
        idx[j] = orig_i;
        Sym *swapped = tensor_component(a, idx);
        Sym *diff = sym_sub(sym_ref(a->comp[flat]), sym_ref(swapped));
        Sym *val = sym_div(diff, sym_int(2));
        Sym *simp = simplify_deep(val);
        sym_free(val);
        if (sym_is_zero(simp))
        {
            sym_free(simp);
            continue;
        }
        sym_free(out->comp[flat]);
        out->comp[flat] = simp;
    }
    free(idx);
    return out;
}

Tensor *tensor_simplify(const Tensor *a)
{
    if (!a) return NULL;
    Tensor *out = tensor_copy(a);
    for (size_t i = 0; i < out->ncomp; i++)
    {
        Sym *s = simplify_deep(out->comp[i]);
        sym_free(out->comp[i]);
        out->comp[i] = s;
    }
    return out;
}

bool tensor_equal(const Tensor *a, const Tensor *b)
{
    if (!a || !b) return a == b;
    if (a->dim != b->dim || a->rank != b->rank) return false;
    for (size_t i = 0; i < a->rank; i++)
        if (a->upper[i] != b->upper[i]) return false;
    for (size_t i = 0; i < a->ncomp; i++)
        if (!sym_equal(a->comp[i], b->comp[i])) return false;
    return true;
}

// ============================================================================
// Rendering
// ============================================================================

typedef struct { char *p; size_t len, cap; } TBuf;

static void tbuf_put(TBuf *b, const char *s)
{
    size_t n = strlen(s);
    if (b->len + n + 1 > b->cap)
    {
        b->cap = (b->len + n + 1) * 2 + 64;
        b->p = (char *) realloc(b->p, b->cap);
    }
    memcpy(b->p + b->len, s, n + 1);
    b->len += n;
}

char *tensor_to_str(const Tensor *t)
{
    if (!t) return strdup("<tensor: null>");
    TBuf b = { strdup(""), 0, 1 };
    char head[256];
    snprintf(head, sizeof(head), "%s (rank %zu, dim %zu", t->name, t->rank, t->dim);
    tbuf_put(&b, head);
    if (t->coords)
    {
        tbuf_put(&b, ", coords [");
        for (size_t i = 0; i < t->dim; i++)
        {
            if (i) tbuf_put(&b, ", ");
            tbuf_put(&b, t->coords[i]);
        }
        tbuf_put(&b, "]");
    }
    tbuf_put(&b, ")\n");

    size_t shown = 0;
    for (size_t i = 0; i < t->ncomp; i++)
    {
        if (sym_is_zero(t->comp[i])) continue;
        if (shown >= 64)
        {
            tbuf_put(&b, "  ...\n");
            break;
        }
        char label[128] = "";
        size_t rem = i;
        size_t *idx = (size_t *) malloc((t->rank ? t->rank : 1) * sizeof(size_t));
        for (size_t k = t->rank; k-- > 0;)
        {
            idx[k] = rem % t->dim;
            rem /= t->dim;
        }
        size_t off = 0;
        off += (size_t) snprintf(label + off, sizeof(label) - off, "  [");
        for (size_t k = 0; k < t->rank; k++)
        {
            off += (size_t) snprintf(label + off, sizeof(label) - off, "%s%zu",
                                     k ? "," : "", idx[k]);
        }
        snprintf(label + off, sizeof(label) - off, "] = ");
        free(idx);
        tbuf_put(&b, label);
        char *s = sym_to_str(t->comp[i]);
        tbuf_put(&b, s);
        free(s);
        tbuf_put(&b, "\n");
        shown++;
    }
    if (shown == 0) tbuf_put(&b, "  (all components zero)\n");
    return b.p;
}

Sym *tensor_to_matrix_sym(const Tensor *t)
{
    if (!t || t->rank != 2) return NULL;
    size_t n = t->dim;
    Sym **entries = (Sym **) malloc(n * n * sizeof(Sym *));
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            entries[i * n + j] = sym_ref(comp2(t, i, j));
    return sym_matrix(n, n, entries);
}
