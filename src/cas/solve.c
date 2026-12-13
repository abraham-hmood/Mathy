#define _GNU_SOURCE
#include <cas/cas.h>
#include <algebra/f4.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Symbolic <-> multivariate polynomial conversion
// ============================================================================

static int var_index(const char *const *vars, size_t n, const char *name)
{
    for (size_t i = 0; i < n; i++) if (strcmp(vars[i], name) == 0) return (int) i;
    return -1;
}

static MPoly *convert_expr(const Sym *s, const char *const *vars, size_t nvars, MonomialOrder order)
{
    if (!s) return NULL;

    // MPoly stores names inline as char[N][32]; copy the pointer array in.
    char names[MPOLY_MAX_VARS][32];
    size_t nvn = nvars > MPOLY_MAX_VARS ? MPOLY_MAX_VARS : nvars;
    for (size_t i = 0; i < nvn; i++) snprintf(names[i], sizeof(names[i]), "%s", vars[i]);
    switch (s->kind)
    {
        case SYM_NUM:
        {
            if (!ex_is_rational(s->num)) return NULL;
            BigRat *q = ex_to_q(s->num);
            MPoly *p = mp_const(q, nvars, names, order);
            bq_free(q);
            return p;
        }
        case SYM_VAR:
        {
            int idx = var_index(vars, nvars, s->name);
            if (idx < 0) return NULL;
            return mp_var((size_t) idx, nvars, names, order);
        }
        case SYM_ADD:
        {
            MPoly *acc = mp_zero(nvars, names, order);
            for (size_t i = 0; i < s->nargs; i++)
            {
                MPoly *t = convert_expr(s->args[i], vars, nvars, order);
                if (!t) { mp_free(acc); return NULL; }
                MPoly *sum = mp_add(acc, t);
                mp_free(acc); mp_free(t);
                acc = sum;
            }
            return acc;
        }
        case SYM_MUL:
        {
            BigRat *one = bq_from_i64(1, 1);
            MPoly *acc = mp_const(one, nvars, names, order);
            bq_free(one);
            for (size_t i = 0; i < s->nargs; i++)
            {
                MPoly *t = convert_expr(s->args[i], vars, nvars, order);
                if (!t) { mp_free(acc); return NULL; }
                MPoly *prod = mp_mul(acc, t);
                mp_free(acc); mp_free(t);
                acc = prod;
            }
            return acc;
        }
        case SYM_POW:
        {
            if (s->args[1]->kind != SYM_NUM || !ex_is_integer(s->args[1]->num)) return NULL;
            bool ok = false;
            int64_t e = sym_to_i64(s->args[1], &ok);
            if (!ok || e < 0 || e > 512) return NULL;
            MPoly *base = convert_expr(s->args[0], vars, nvars, order);
            if (!base) return NULL;
            MPoly *r = mp_pow_u32(base, (uint32_t) e);
            mp_free(base);
            return r;
        }
        default:
            return NULL;
    }
}

MPoly *cas_sym_to_mpoly(const Sym *s, const char *const *vars, size_t nvars, MonomialOrder order)
{
    Sym *e = sym_expand(s);
    MPoly *p = convert_expr(e, vars, nvars, order);
    sym_free(e);
    return p;
}

MPoly *cas_relation_to_mpoly(const Sym *rel, const char *const *vars, size_t nvars, MonomialOrder order)
{
    if (!rel) return NULL;
    Sym *diff = NULL;
    if (rel->kind == SYM_REL)
    {
        diff = sym_sub(sym_ref((Sym *) rel->args[0]), sym_ref((Sym *) rel->args[1]));
    }
    else diff = sym_ref((Sym *) rel);
    MPoly *p = cas_sym_to_mpoly(diff, vars, nvars, order);
    sym_free(diff);
    return p;
}

Sym *cas_mpoly_to_sym(const MPoly *p)
{
    if (!p || p->count == 0) return sym_int(0);
    Sym **terms = (Sym **) malloc(p->count * sizeof(Sym *));
    size_t n = 0;
    for (size_t i = 0; i < p->count; i++)
    {
        Sym *term = sym_num(ex_from_q(p->terms[i].coeff));
        for (size_t v = 0; v < p->num_vars; v++)
        {
            uint32_t e = p->terms[i].exp[v];
            if (!e) continue;
            Sym *base = sym_var(p->var_names[v]);
            Sym *pw = (e == 1) ? base : sym_pow(base, sym_int((int64_t) e));
            term = sym_mul(term, pw);
        }
        terms[n++] = term;
    }
    Sym *r = sym_add_n(terms, n);
    free(terms);
    return r;
}

// ============================================================================
// Variable extraction
// ============================================================================

static size_t collect_vars(const Sym *s, char names[][64], size_t max)
{
    size_t n = 0;
    if (!s) return 0;
    if (s->kind == SYM_VAR)
    {
        for (size_t i = 0; i < n && i < max; i++) if (strcmp(names[i], s->name) == 0) return 0;
        if (n < max) snprintf(names[n], 64, "%s", s->name);
        return n < max ? 1 : 0;
    }
    for (size_t i = 0; i < s->nargs; i++)
    {
        size_t got = collect_vars(s->args[i], names + n, max - n);
        n += got;
    }
    return n;
}

static size_t list_items(const Sym *s, const Sym ***items)
{
    if (!s) { *items = NULL; return 0; }
    if (s->kind == SYM_LIST) { *items = (const Sym **) s->args; return s->nargs; }
    static const Sym *single[1];
    single[0] = s;
    *items = single;
    return 1;
}

// ============================================================================
// Univariate roots
// ============================================================================

static void dk_roots(const QPoly *p, double *roots, size_t n)
{
    // Durand-Kerner for the remaining (non-rational) roots.
    double *co = (double *) malloc((p->deg + 1) * sizeof(double));
    for (size_t i = 0; i <= p->deg; i++) co[i] = bq_to_double(p->coeffs[i]);
    double lead = co[p->deg];
    for (size_t i = 0; i <= p->deg; i++) co[i] /= lead;

    double cr = 0.4, ci = 0.9;
    double zr[64], zi[64];
    size_t deg = p->deg > 63 ? 63 : p->deg;
    for (size_t i = 0; i < deg; i++)
    {
        zr[i] = pow(cr, (double) (i + 1));
        zi[i] = pow(ci, (double) (i + 1));
    }
    for (int iter = 0; iter < 200; iter++)
    {
        double maxd = 0;
        for (size_t i = 0; i < deg; i++)
        {
            double pr = co[deg], pi = 0;
            for (size_t k = deg; k-- > 0;)
            {
                double nr = pr * zr[i] - pi * zi[i] + co[k];
                double ni = pr * zi[i] + pi * zr[i];
                pr = nr; pi = ni;
            }
            double dr = 1, di = 0;
            for (size_t j = 0; j < deg; j++)
            {
                if (j == i) continue;
                double ar = zr[i] - zr[j], ai = zi[i] - zi[j];
                double nr = dr * ar - di * ai;
                double ni = dr * ai + di * ar;
                dr = nr; di = ni;
            }
            if (dr == 0 && di == 0) continue;
            double den = dr * dr + di * di;
            double qr = (pr * dr + pi * di) / den;
            double qi = (pi * dr - pr * di) / den;
            zr[i] -= qr; zi[i] -= qi;
            double mag = sqrt(qr * qr + qi * qi);
            if (mag > maxd) maxd = mag;
        }
        if (maxd < 1e-13) break;
    }
    for (size_t i = 0; i < n && i < deg; i++)
    {
        roots[i] = fabs(zi[i]) < 1e-9 ? zr[i] : zr[i];
    }
    free(co);
}

Sym *cas_solve_univariate(const Sym *poly, const char *var, char **notes)
{
    bool ok = false;
    QPoly *p = sym_to_qpoly(poly, var, &ok);
    if (!ok || !p || p->is_zero)
    {
        if (p) qp_free(p);
        if (notes && !*notes) *notes = strdup("not a univariate polynomial");
        return sym_list(NULL, 0);
    }

    Sym **roots = (Sym **) malloc(128 * sizeof(Sym *));
    size_t nr = 0;
    QPoly *cur = qp_copy(p);

    // Exact rational roots, with multiplicity.
    for (int guard = 0; guard < 128 && cur->deg > 0; guard++)
    {
        size_t count = 0;
        BigRat **rs = qpoly_rational_roots(cur, &count);
        if (!rs || count == 0) { if (rs) free(rs); break; }
        BigRat *r = bq_copy(rs[0]);
        for (size_t i = 0; i < count; i++) bq_free(rs[i]);
        free(rs);

        roots[nr++] = sym_num(ex_from_q(r));

        BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
        c[0] = bq_neg(r);
        c[1] = bq_from_i64(1, 1);
        QPoly *lin = qp_from_coeffs(c, 2);
        QPoly *q = NULL, *rem = NULL;
        qp_divmod(cur, lin, &q, &rem);
        qp_free(lin);
        qp_free(rem);
        qp_free(cur);
        cur = q;
        bq_free(r);
    }

    if (cur->deg == 2)
    {
        BigRat *a = cur->coeffs[2], *b = cur->coeffs[1], *c = cur->coeffs[0];
        BigRat *b2 = bq_mul(b, b);
        BigRat *four = bq_from_i64(4, 1);
        BigRat *ac = bq_mul(a, c);
        BigRat *four_ac = bq_mul(four, ac);
        BigRat *disc = bq_sub(b2, four_ac);
        Sym *D = sym_num(ex_from_q(disc));
        Sym *sq = sym_sqrt(sym_ref(D));
        Sym *negb = sym_num(ex_from_q(bq_neg(b)));
        Sym *den = sym_num(ex_from_q(bq_mul(bq_from_i64(2, 1), a)));
        Sym *x1 = sym_div(sym_add(sym_ref(negb), sym_ref(sq)), sym_ref(den));
        Sym *x2 = sym_div(sym_sub(negb, sq), den);
        roots[nr++] = sym_simplify(x1);
        roots[nr++] = sym_simplify(x2);
        sym_free(x1); sym_free(x2);
        bq_free(b2); bq_free(four); bq_free(ac); bq_free(four_ac); bq_free(disc);
    }
    else if (cur->deg > 2)
    {
        double approx[64];
        dk_roots(cur, approx, cur->deg);
        for (size_t i = 0; i < cur->deg && nr < 128; i++)
            roots[nr++] = sym_float(approx[i]);
        if (notes && !*notes)
        {
            char buf[256];
            snprintf(buf, sizeof(buf),
                     "degree %zu factor has no rational/quadratic closed form; roots approximated numerically",
                     cur->deg);
            *notes = strdup(buf);
        }
    }

    qp_free(cur);
    qp_free(p);
    Sym *r = sym_list(roots, nr);
    return r;
}

// ============================================================================
// Exact linear systems
// ============================================================================

static char *join_note(char *notes, const char *msg)
{
    if (!notes) return strdup(msg);
    size_t len = strlen(notes) + strlen(msg) + 4;
    char *r = (char *) malloc(len);
    snprintf(r, len, "%s; %s", notes, msg);
    free(notes);
    return r;
}

Sym *cas_linear_system(const Sym **eqs, size_t n, const char *const *vars, size_t nv, char **notes)
{
    size_t m = n;
    BigRat ***A = (BigRat ***) calloc(m, sizeof(BigRat **));
    BigRat **b = (BigRat **) calloc(m, sizeof(BigRat *));
    size_t rows = 0;

    for (size_t i = 0; i < m; i++)
    {
        MPoly *p = cas_relation_to_mpoly(eqs[i], vars, nv, MONO_LEX);
        if (!p) continue;

        BigRat **row = (BigRat **) calloc(nv, sizeof(BigRat *));
        for (size_t j = 0; j < nv; j++) row[j] = bq_from_i64(0, 1);
        BigRat *rhs = bq_from_i64(0, 1);
        bool linear = true;
        for (size_t t = 0; t < p->count; t++)
        {
            uint32_t total = 0;
            int which = -1;
            for (size_t v = 0; v < p->num_vars; v++)
            {
                total += p->terms[t].exp[v];
                if (p->terms[t].exp[v]) which = (int) v;
            }
            if (total > 1) { linear = false; break; }
            if (total == 0)
            {
                BigRat *sum = bq_add(rhs, p->terms[t].coeff);
                bq_free(rhs);
                rhs = sum;
            }
            else
            {
                BigRat *sum = bq_add(row[which], p->terms[t].coeff);
                bq_free(row[which]);
                row[which] = sum;
            }
        }
        mp_free(p);
        if (!linear)
        {
            for (size_t j = 0; j < nv; j++) bq_free(row[j]);
            free(row);
            bq_free(rhs);
            continue;
        }
        A[rows] = row;
        b[rows] = bq_neg(rhs);
        bq_free(rhs);
        rows++;
    }

    // Gauss-Jordan with exact rationals.
    size_t *pivot_row = (size_t *) calloc(nv, sizeof(size_t));
    for (size_t j = 0; j < nv; j++) pivot_row[j] = (size_t) -1;

    size_t r = 0;
    bool inconsistent = false;
    for (size_t c = 0; c < nv && r < rows; c++)
    {
        size_t sel = (size_t) -1;
        for (size_t i = r; i < rows; i++)
            if (!bq_is_zero(A[i][c])) { sel = i; break; }
        if (sel == (size_t) -1) continue;

        BigRat **tmp = A[r]; A[r] = A[sel]; A[sel] = tmp;
        BigRat *tb = b[r]; b[r] = b[sel]; b[sel] = tb;

        BigRat *piv = bq_copy(A[r][c]);
        for (size_t j = 0; j < nv; j++)
        {
            BigRat *q = bq_div(A[r][j], piv, NULL);
            bq_free(A[r][j]);
            A[r][j] = q;
        }
        BigRat *qb = bq_div(b[r], piv, NULL);
        bq_free(b[r]);
        b[r] = qb;
        bq_free(piv);

        for (size_t i = 0; i < rows; i++)
        {
            if (i == r || bq_is_zero(A[i][c])) continue;
            BigRat *fac = bq_copy(A[i][c]);
            for (size_t j = 0; j < nv; j++)
            {
                BigRat *t = bq_mul(fac, A[r][j]);
                BigRat *nv2 = bq_sub(A[i][j], t);
                bq_free(t); bq_free(A[i][j]);
                A[i][j] = nv2;
            }
            BigRat *t = bq_mul(fac, b[r]);
            BigRat *nb = bq_sub(b[i], t);
            bq_free(t); bq_free(b[i]);
            b[i] = nb;
            bq_free(fac);
        }
        pivot_row[c] = r;
        r++;
    }

    for (size_t i = r; i < rows; i++)
    {
        bool all_zero = true;
        for (size_t j = 0; j < nv; j++) if (!bq_is_zero(A[i][j])) { all_zero = false; break; }
        if (all_zero && !bq_is_zero(b[i])) inconsistent = true;
    }

    if (inconsistent)
    {
        for (size_t i = 0; i < rows; i++) { for (size_t j = 0; j < nv; j++) bq_free(A[i][j]); free(A[i]); }
        free(A); free(b); free(pivot_row);
        Sym *args[1] = { sym_int(0) };
        (void) args;
        return sym_func("no_solution", NULL, 0);
    }

    // Build x_j = b_row - sum_{free k} A[row][k] x_k
    Sym **eqsOut = (Sym **) malloc(nv * sizeof(Sym *));
    size_t ne = 0;
    for (size_t j = 0; j < nv; j++)
    {
        Sym *rhs = NULL;
        if (pivot_row[j] != (size_t) -1)
        {
            rhs = sym_num(ex_from_q(b[pivot_row[j]]));
            for (size_t k = 0; k < nv; k++)
            {
                if (k == j || pivot_row[k] != (size_t) -1) continue;
                if (bq_is_zero(A[pivot_row[j]][k])) continue;
                Sym *coeff = sym_num(ex_from_q(bq_neg(A[pivot_row[j]][k])));
                Sym *term = sym_mul(coeff, sym_var(vars[k]));
                rhs = sym_add(rhs, term);
            }
            rhs = sym_simplify(rhs);
        }
        else
        {
            rhs = sym_var(vars[j]);
            if (notes) *notes = join_note(notes ? *notes : strdup(""), "underdetermined system");
        }
        eqsOut[ne++] = sym_rel("=", sym_var(vars[j]), rhs);
    }

    for (size_t i = 0; i < rows; i++) { for (size_t j = 0; j < nv; j++) bq_free(A[i][j]); free(A[i]); }
    free(A); free(b); free(pivot_row);

    Sym *solution = sym_list(eqsOut, ne); // owns eqsOut
    Sym **outer = (Sym **) malloc(sizeof(Sym *));
    outer[0] = solution;
    return sym_list(outer, 1); // owns outer
}

// ============================================================================
// Nonlinear systems: lexicographic Gröbner basis + triangular back-substitution
// ============================================================================

typedef struct { Sym **assign; size_t nv; } Partial;

static void solution_free(Partial *p, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        for (size_t v = 0; v < p[i].nv; v++) sym_free(p[i].assign[v]);
        free(p[i].assign);
    }
    free(p);
}

static void solution_push(Partial **arr, size_t *n, size_t *cap, Sym **assign, size_t nv)
{
    if (*n >= *cap)
    {
        *cap = *cap ? *cap * 2 : 8;
        *arr = (Partial *) realloc(*arr, *cap * sizeof(Partial));
    }
    (*arr)[*n].assign = assign;
    (*arr)[*n].nv = nv;
    (*n)++;
}

static Sym **assign_clone(Sym **assign, size_t nv)
{
    Sym **a = (Sym **) calloc(nv ? nv : 1, sizeof(Sym *));
    if (!assign) return a;
    for (size_t v = 0; v < nv; v++) a[v] = assign[v] ? sym_ref(assign[v]) : NULL;
    return a;
}

Sym *cas_solve(const Sym *equations, const Sym *variables, char **notes)
{
    const Sym **eqs = NULL;
    size_t ne = list_items(equations, &eqs);

    char vars[16][64];
    size_t nvv = 0;
    if (variables && variables->kind == SYM_LIST)
    {
        for (size_t i = 0; i < variables->nargs && i < 16; i++)
        {
            const Sym *v = variables->args[i];
            if (v->kind != SYM_VAR) { sym_free(sym_func("error", NULL, 0)); return sym_func("error", NULL, 0); }
            snprintf(vars[nvv++], 64, "%s", v->name);
        }
    }
    else if (variables && variables->kind == SYM_VAR)
    {
        snprintf(vars[nvv++], 64, "%s", variables->name);
    }
    else
    {
        for (size_t i = 0; i < ne && nvv < 16; i++)
            nvv += collect_vars(eqs[i], vars + nvv, 16 - nvv);
    }
    if (nvv == 0)
    {
        if (notes) *notes = strdup("no variables to solve for");
        return sym_func("error", NULL, 0);
    }

    const char *varp[16];
    for (size_t i = 0; i < nvv; i++) varp[i] = vars[i];

    // Convert every equation to a polynomial; fall back to the linear solver
    // when the system is affine.
    MPoly **polys = (MPoly **) malloc((ne ? ne : 1) * sizeof(MPoly *));
    size_t np = 0;
    for (size_t i = 0; i < ne; i++)
    {
        MPoly *p = cas_relation_to_mpoly(eqs[i], varp, nvv, MONO_LEX);
        if (!p)
        {
            for (size_t k = 0; k < np; k++) mp_free(polys[k]);
            free(polys);
            if (notes) *notes = strdup("system is not polynomial in the given variables");
            return sym_func("no_solution", NULL, 0);
        }
        polys[np++] = p;
    }

    bool linear = true;
    for (size_t i = 0; i < np && linear; i++)
    {
        for (size_t t = 0; t < polys[i]->count; t++)
        {
            uint32_t total = 0;
            for (size_t v = 0; v < polys[i]->num_vars; v++) total += polys[i]->terms[t].exp[v];
            if (total > 1) { linear = false; break; }
        }
    }
    if (linear && np > 0)
    {
        for (size_t i = 0; i < np; i++) mp_free(polys[i]);
        free(polys);
        return cas_linear_system(eqs, ne, varp, nvv, notes);
    }

    // Nonlinear: reduced lexicographic Gröbner basis (elimination order).
    MPolyList *gens = mp_list_new();
    for (size_t i = 0; i < np; i++) mp_list_push(gens, polys[i]);
    free(polys);
    MPolyList *gb = groebner_basis(gens);
    mp_list_free(gens);

    if (gb->count == 0)
    {
        mp_list_free(gb);
        if (notes) *notes = strdup("ideal is trivial: every assignment is a solution");
        return sym_func("no_solution", NULL, 0);
    }

    Partial *parts = NULL;
    size_t npart = 0, capp = 0;
    solution_push(&parts, &npart, &capp, assign_clone(NULL, nvv), nvv);

    for (size_t kk = nvv; kk-- > 0;)
    {
        Partial *next = NULL;
        size_t nnext = 0, capnext = 0;

        for (size_t pi = 0; pi < npart; pi++)
        {
            // A basis polynomial involving only var[kk] and the assigned vars.
            MPoly *chosen = NULL;
            for (size_t gi = 0; gi < gb->count && !chosen; gi++)
            {
                MPoly *g = gb->polys[gi];
                bool involves_k = false, okpoly = true;
                for (size_t t = 0; t < g->count; t++)
                {
                    if (g->terms[t].exp[kk]) involves_k = true;
                    for (size_t v = 0; v < kk; v++)
                        if (g->terms[t].exp[v]) { okpoly = false; break; }
                    if (!okpoly) break;
                }
                if (okpoly && involves_k) chosen = g;
            }

            Sym *roots = NULL;
            if (chosen)
            {
                Sym *poly_sym = cas_mpoly_to_sym(chosen);
                for (size_t v = kk + 1; v < nvv; v++)
                {
                    if (!parts[pi].assign[v]) continue;
                    Sym *s2 = sym_substitute(poly_sym, vars[v], parts[pi].assign[v]);
                    sym_free(poly_sym);
                    poly_sym = sym_simplify(s2);
                    sym_free(s2);
                }
                roots = cas_solve_univariate(poly_sym, vars[kk], NULL);

                // Coefficients may already be algebraic (from earlier pivots);
                // cas_solve_univariate only handles rational coefficients, so
                // solve an affine equation a*x + b = 0 directly when possible.
                if ((!roots || roots->nargs == 0) && sym_depends_on(poly_sym, vars[kk]))
                {
                    Sym *a = sym_diff(poly_sym, vars[kk]);
                    Sym *b = sym_substitute(poly_sym, vars[kk], sym_int(0));
                    if (!sym_depends_on(a, vars[kk]) && !sym_is_zero(a))
                    {
                        Sym *root = sym_simplify(sym_div(sym_neg(b), a));
                        if (roots) sym_free(roots);
                        Sym **one = (Sym **) malloc(sizeof(Sym *));
                        one[0] = root;
                        roots = sym_list(one, 1);
                    }
                    else sym_free(b);
                    sym_free(a);
                }
                sym_free(poly_sym);
            }

            if (roots && roots->nargs > 0)
            {
                for (size_t ri = 0; ri < roots->nargs; ri++)
                {
                    Sym **a = assign_clone(parts[pi].assign, nvv);
                    a[kk] = sym_ref(roots->args[ri]);
                    solution_push(&next, &nnext, &capnext, a, nvv);
                }
                sym_free(roots);
            }
            else
            {
                if (roots) sym_free(roots);
                Sym **a = assign_clone(parts[pi].assign, nvv);
                a[kk] = sym_var(vars[kk]); // free parameter
                solution_push(&next, &nnext, &capnext, a, nvv);
            }
        }

        solution_free(parts, npart);
        parts = next;
        npart = nnext;
        capp = capnext;
        if (npart == 0) break;
    }

    // Verify each candidate against the original equations; keep sound ones.
    Sym **solutions = (Sym **) malloc((npart ? npart : 1) * sizeof(Sym *));
    size_t nsol = 0;
    for (size_t pi = 0; pi < npart; pi++)
    {
        bool valid = true;
        for (size_t ei = 0; ei < ne && valid; ei++)
        {
            const Sym *eq = eqs[ei];
            Sym *lhs = eq->kind == SYM_REL ? sym_ref((Sym *) eq->args[0]) : sym_ref((Sym *) eq);
            Sym *rhs = eq->kind == SYM_REL ? sym_ref((Sym *) eq->args[1]) : sym_int(0);
            for (size_t v = 0; v < nvv; v++)
            {
                if (!parts[pi].assign[v]) continue;
                Sym *t = sym_substitute(lhs, vars[v], parts[pi].assign[v]);
                sym_free(lhs); lhs = t;
                t = sym_substitute(rhs, vars[v], parts[pi].assign[v]);
                sym_free(rhs); rhs = t;
            }
            Sym *resid = sym_simplify(sym_sub(lhs, rhs));
            if (!sym_is_zero(resid)) valid = false;
            sym_free(resid);
        }
        if (!valid) continue;

        Sym **assigns = (Sym **) malloc(nvv * sizeof(Sym *));
        for (size_t v = 0; v < nvv; v++)
        {
            Sym *val = parts[pi].assign[v] ? parts[pi].assign[v] : sym_var(vars[v]);
            assigns[v] = sym_rel("=", sym_var(vars[v]), sym_simplify(val));
        }
        solutions[nsol++] = sym_list(assigns, nvv); // owns assigns
    }
    solution_free(parts, npart);
    mp_list_free(gb);

    if (nsol == 0)
    {
        free(solutions);
        if (notes) *notes = join_note(notes ? *notes : strdup(""), "no exact solutions found");
        return sym_func("no_solution", NULL, 0);
    }
    return sym_list(solutions, nsol); // owns solutions
}

// ============================================================================
// Gröbner basis entry point
// ============================================================================

Sym *cas_groebner(const Sym *polys, const Sym *vars, const char *order, char **notes)
{
    const Sym **items = NULL;
    size_t n = list_items(polys, &items);

    char names[16][64];
    size_t nv = 0;
    bool okvars = false;
    if (vars && vars->kind == SYM_LIST)
    {
        for (size_t i = 0; i < vars->nargs && i < 16; i++)
        {
            if (vars->args[i]->kind != SYM_VAR) { okvars = false; break; }
            snprintf(names[nv++], 64, "%s", vars->args[i]->name);
            okvars = true;
        }
    }
    else if (vars && vars->kind == SYM_VAR)
    {
        snprintf(names[0], 64, "%s", vars->name);
        nv = 1;
        okvars = true;
    }
    if (!okvars)
    {
        for (size_t i = 0; i < n; i++) nv += collect_vars(items[i], names + nv, 16 - nv);
    }
    if (nv == 0) return sym_list(NULL, 0);

    const char *varp[16];
    for (size_t i = 0; i < nv; i++) varp[i] = names[i];

    MonomialOrder mo = MONO_LEX;
    if (order)
    {
        if (strcmp(order, "grlex") == 0) mo = MONO_GRLEX;
        else if (strcmp(order, "grevlex") == 0) mo = MONO_GREVLEX;
    }

    MPolyList *gens = mp_list_new();
    for (size_t i = 0; i < n; i++)
    {
        MPoly *p = NULL;
        if (items[i]->kind == SYM_REL) p = cas_relation_to_mpoly(items[i], varp, nv, mo);
        else p = cas_sym_to_mpoly(items[i], varp, nv, mo);
        if (!p)
        {
            if (notes) *notes = strdup("expression is not a polynomial in the chosen variables");
            mp_list_free(gens);
            return sym_func("error", NULL, 0);
        }
        mp_list_push(gens, p);
    }

    MPolyList *gb = NULL;
    if (order && strcmp(order, "f4") == 0) gb = f4_groebner(gens, mo);
    else if (order && strcmp(order, "f5") == 0) gb = f5_groebner(gens, mo);
    if (!gb) gb = groebner_basis(gens);
    mp_list_free(gens);

    Sym **out = (Sym **) malloc((gb->count ? gb->count : 1) * sizeof(Sym *));
    for (size_t i = 0; i < gb->count; i++) out[i] = cas_mpoly_to_sym(gb->polys[i]);
    Sym *r = sym_list(out, gb->count); // takes ownership of the array
    mp_list_free(gb);
    return r;
}

bool cas_ideal_member(const Sym *poly, const Sym *polys, const Sym *vars)
{
    const Sym **items = NULL;
    size_t n = list_items(polys, &items);
    char names[16][64];
    size_t nv = 0;
    if (vars && vars->kind == SYM_LIST)
        for (size_t i = 0; i < vars->nargs && i < 16; i++)
            if (vars->args[i]->kind == SYM_VAR) snprintf(names[nv++], 64, "%s", vars->args[i]->name);
    if (nv == 0) nv = collect_vars(poly, names, 16);

    const char *varp[16];
    for (size_t i = 0; i < nv; i++) varp[i] = names[i];

    MPolyList *gens = mp_list_new();
    for (size_t i = 0; i < n; i++)
    {
        MPoly *p = items[i]->kind == SYM_REL ? cas_relation_to_mpoly(items[i], varp, nv, MONO_LEX)
                                             : cas_sym_to_mpoly(items[i], varp, nv, MONO_LEX);
        if (p) mp_list_push(gens, p);
    }
    MPolyList *gb = groebner_basis(gens);
    MPoly *target = cas_sym_to_mpoly(poly, varp, nv, MONO_LEX);
    bool member = false;
    if (target)
    {
        MPoly *nf = NULL;
        mp_divmod(target, gb->polys, gb->count, NULL, &nf);
        member = nf && nf->count == 0;
        if (nf) mp_free(nf);
        mp_free(target);
    }
    mp_list_free(gens);
    mp_list_free(gb);
    return member;
}

// ============================================================================
// Integer helpers
// ============================================================================

Sym *cas_integer_gcd(const Sym *a, const Sym *b)
{
    BigRat *qa = sym_rational(a), *qb = sym_rational(b);
    if (!qa || !qb) return sym_int(0);
    BigInt *g = bi_gcd(qa->num, qb->num);
    Sym *r = sym_num(ex_from_q(bq_from_bi(g, qa->den)));
    bi_free(g);
    return r;
}

bool cas_is_prime(const Sym *n)
{
    BigRat *q = sym_rational(n);
    if (!q || !bi_is_one(q->den)) return false;
    bool ok = false;
    int64_t v = bi_to_i64(q->num, &ok);
    if (!ok || v < 2) return false;
    if (v < 4) return true;
    if (v % 2 == 0) return false;
    for (int64_t d = 3; d * d <= v; d += 2) if (v % d == 0) return false;
    return true;
}

Sym *cas_integer_factor(const Sym *n)
{
    BigRat *q = sym_rational(n);
    if (!q || !bi_is_one(q->den))
    {
        Sym *args[1] = { sym_int(0) };
        (void) args;
        return sym_func("error", NULL, 0);
    }
    bool ok = false;
    int64_t v = bi_to_i64(q->num, &ok);
    if (!ok) return sym_func("error", NULL, 0);
    int neg = v < 0;
    if (neg) v = -v;

    Sym **factors = (Sym **) malloc(64 * sizeof(Sym *));
    size_t nf = 0;
    for (int64_t d = 2; d * d <= v && nf < 63; d++)
    {
        while (v % d == 0)
        {
            factors[nf++] = sym_int(d);
            v /= d;
        }
    }
    if (v > 1) factors[nf++] = sym_int(v);
    if (neg) factors[nf++] = sym_int(-1);

    Sym *r = sym_list(factors, nf);
    free(factors);
    return r;
}
