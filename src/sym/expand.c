#define _GNU_SOURCE
#include <sym/sym.h>
#include <algebra/algebra.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Expansion — distribute products over sums, expand integer powers.
// ============================================================================

// Borrows both operands and returns a new reference; safe when a == b.
static Sym *distribute(const Sym *a, const Sym *b)
{
    if (!a || !b) return sym_int(0);
    if (a->kind != SYM_ADD && b->kind != SYM_ADD)
        return sym_mul(sym_ref((Sym *) a), sym_ref((Sym *) b));

    if (a->kind == SYM_ADD)
    {
        size_t n = a->nargs;
        Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
        for (size_t i = 0; i < n; i++) terms[i] = distribute(a->args[i], b);
        Sym *r = sym_add_n(terms, n);
        free(terms);
        return r;
    }

    size_t n = b->nargs;
    Sym **terms = (Sym **) malloc(n * sizeof(Sym *));
    for (size_t i = 0; i < n; i++) terms[i] = distribute(a, b->args[i]);
    Sym *r = sym_add_n(terms, n);
    free(terms);
    return r;
}

Sym *sym_expand(const Sym *s)
{
    if (!s) return sym_int(0);

    switch (s->kind)
    {
        case SYM_NUM:
        case SYM_VAR:
            return sym_ref((Sym *) s);

        case SYM_OBJ:
            return sym_ref((Sym *) s);

        case SYM_ADD:
        {
            Sym **terms = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) terms[i] = sym_expand(s->args[i]);
            Sym *r = sym_add_n(terms, s->nargs);
            free(terms);
            return r;
        }

        case SYM_MUL:
        {
            // Distribute the numerator, but keep denominator factors intact so
            // that (a+b)/c stays a single fraction instead of a/c + b/c.
            Sym *acc = sym_int(1);
            Sym **den = (Sym **) malloc((s->nargs + 1) * sizeof(Sym *));
            size_t nden = 0;
            for (size_t i = 0; i < s->nargs; i++)
            {
                Sym *f = sym_expand(s->args[i]);
                if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM &&
                    ex_is_negative(f->args[1]->num))
                {
                    den[nden++] = f;
                    continue;
                }
                Sym *next = distribute(acc, f);
                sym_free(acc);
                sym_free(f);
                acc = next;
                if (sym_is_zero(acc)) break;
            }
            if (nden > 0 && !sym_is_zero(acc))
            {
                den[nden++] = acc;
                acc = sym_mul_n(den, nden);
            }
            else
            {
                for (size_t i = 0; i < nden; i++) sym_free(den[i]);
            }
            free(den);
            return acc;
        }

        case SYM_POW:
        {
            Sym *base = sym_expand(s->args[0]);
            Sym *exp = sym_ref(s->args[1]);
            if (exp->kind == SYM_NUM && ex_is_integer(exp->num) && ex_is_rational(exp->num))
            {
                bool iok = false;
                int64_t n = sym_to_i64(exp, &iok);
                if (iok && n > 1 && n <= 64)
                {
                    Sym *acc = sym_int(1);
                    Sym *cur = base;
                    int64_t e = n;
                    while (e > 0)
                    {
                        if (e & 1)
                        {
                            Sym *t = distribute(acc, cur);
                            sym_free(acc);
                            acc = t;
                        }
                        e >>= 1;
                        if (e)
                        {
                            Sym *t = distribute(cur, cur);
                            sym_free(cur);
                            cur = t;
                        }
                    }
                    sym_free(cur);
                    sym_free(exp);
                    return acc;
                }
            }
            return sym_pow(base, exp);
        }

        case SYM_FUNC:
        case SYM_REL:
        case SYM_LIST:
        {
            Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) args[i] = sym_expand(s->args[i]);
            if (s->kind == SYM_FUNC) return sym_func(s->name, args, s->nargs);
            if (s->kind == SYM_REL) return sym_rel(s->name, args[0], args[1]);
            return sym_list(args, s->nargs);
        }

        case SYM_MATRIX:
        {
            Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
            size_t rows = (size_t) (uintptr_t) s->obj;
            for (size_t i = 0; i < s->nargs; i++) args[i] = sym_expand(s->args[i]);
            return sym_matrix(rows, rows ? s->nargs / rows : 0, args);
        }
    }
    return sym_ref((Sym *) s);
}

// ============================================================================
// Univariate polynomial bridge
// ============================================================================

QPoly *sym_to_qpoly(const Sym *s, const char *var, bool *ok)
{
    if (ok) *ok = false;
    Sym *e = sym_expand(s);
    size_t max_deg = 0;

    // First pass: determine degree.
    size_t cap = 8;
    BigRat **coeffs = (BigRat **) calloc(cap, sizeof(BigRat *));
    for (size_t i = 0; i < cap; i++) coeffs[i] = bq_from_i64(0, 1);

    size_t nterms = (e->kind == SYM_ADD) ? e->nargs : 1;
    for (size_t t = 0; t < nterms; t++)
    {
        const Sym *term = (e->kind == SYM_ADD) ? e->args[t] : e;
        BigRat *c = NULL;
        long deg = 0;

        const Sym *factors[64];
        size_t nf = 0;
        if (term->kind == SYM_MUL)
        {
            for (size_t i = 0; i < term->nargs && nf < 64; i++) factors[nf++] = term->args[i];
        }
        else factors[nf++] = term;

        for (size_t i = 0; i < nf; i++)
        {
            const Sym *f = factors[i];
            if (f->kind == SYM_NUM)
            {
                if (!ex_is_rational(f->num)) { goto fail; }
                BigRat *q = ex_to_q(f->num);
                if (!c) c = q;
                else { BigRat *m = bq_mul(c, q); bq_free(c); bq_free(q); c = m; }
            }
            else if (f->kind == SYM_VAR && strcmp(f->name, var) == 0)
            {
                deg += 1;
            }
            else if (f->kind == SYM_POW && f->args[0]->kind == SYM_VAR &&
                     strcmp(f->args[0]->name, var) == 0 && f->args[1]->kind == SYM_NUM &&
                     ex_is_integer(f->args[1]->num))
            {
                bool iok = false;
                int64_t p = sym_to_i64(f->args[1], &iok);
                if (!iok || p < 0 || p > 4096) goto fail;
                deg += (long) p;
            }
            else if (f->kind == SYM_VAR || f->kind == SYM_FUNC || f->kind == SYM_POW ||
                     f->kind == SYM_ADD || f->kind == SYM_REL)
            {
                // Contains another symbol: not a polynomial in var.
                goto fail;
            }
            else goto fail;
        }
        if (!c) c = bq_from_i64(1, 1);

        while ((size_t) deg >= cap)
        {
            size_t ncap = cap * 2;
            coeffs = (BigRat **) realloc(coeffs, ncap * sizeof(BigRat *));
            for (size_t i = cap; i < ncap; i++) coeffs[i] = bq_from_i64(0, 1);
            cap = ncap;
        }
        BigRat *nv = bq_add(coeffs[deg], c);
        bq_free(coeffs[deg]);
        bq_free(c);
        coeffs[deg] = nv;
        if ((size_t) deg > max_deg) max_deg = (size_t) deg;
    }

    {
        QPoly *p = qp_from_coeffs(coeffs, max_deg + 1);
        for (size_t i = 0; i < cap; i++) bq_free(coeffs[i]);
        free(coeffs);
        sym_free(e);
        if (ok) *ok = true;
        return p;
    }

fail:
    for (size_t i = 0; i < cap; i++) bq_free(coeffs[i]);
    free(coeffs);
    sym_free(e);
    return NULL;
}

Sym *qpoly_to_sym(const QPoly *p, const char *var)
{
    if (!p || p->is_zero) return sym_int(0);
    Sym **terms = (Sym **) malloc((p->deg + 1) * sizeof(Sym *));
    size_t n = 0;
    for (size_t i = 0; i <= p->deg; i++)
    {
        if (bq_is_zero(p->coeffs[i])) continue;
        Sym *c = sym_num(ex_from_q(p->coeffs[i]));
        Sym *v = (i == 0) ? NULL : (i == 1 ? sym_var(var) : sym_pow(sym_var(var), sym_int((int64_t) i)));
        terms[n++] = v ? sym_mul(c, v) : c;
    }
    if (n == 0) { free(terms); return sym_int(0); }
    Sym *r = sym_add_n(terms, n);
    free(terms);
    return r;
}

// ============================================================================
// Rational function cancellation
// ============================================================================

// Does the expression contain a negative power (a fraction) anywhere?
static bool has_fraction(const Sym *s)
{
    if (!s) return false;
    if (s->kind == SYM_POW && s->args[1]->kind == SYM_NUM && ex_is_negative(s->args[1]->num))
        return true;
    for (size_t i = 0; i < s->nargs; i++)
        if (has_fraction(s->args[i])) return true;
    return false;
}

static void split_num_den_d(const Sym *s, Sym **num_out, Sym **den_out, int depth)
{
    if (!s) { *num_out = sym_int(0); *den_out = sym_int(1); return; }
    if (depth > 8) { *num_out = sym_ref((Sym *) s); *den_out = sym_int(1); return; }

    if (s->kind == SYM_ADD)
    {
        if (!has_fraction(s)) { *num_out = sym_ref((Sym *) s); *den_out = sym_int(1); return; }
        Sym *tg = sym_together(s);
        split_num_den_d(tg, num_out, den_out, depth + 1);
        sym_free(tg);
        return;
    }

    if (s->kind == SYM_POW && s->args[1]->kind == SYM_NUM && ex_is_negative(s->args[1]->num))
    {
        Exact *abs_exp = ex_neg(s->args[1]->num);
        Sym *base = sym_pow(sym_ref((Sym *) s->args[0]), sym_num(abs_exp));
        Sym *bn = NULL, *bd = NULL;
        split_num_den_d(base, &bn, &bd, depth + 1);
        sym_free(base);
        *num_out = bd;
        *den_out = bn;
        return;
    }

    if (s->kind != SYM_MUL)
    {
        *num_out = sym_ref((Sym *) s);
        *den_out = sym_int(1);
        return;
    }

    Sym **num = (Sym **) malloc((s->nargs + 1) * sizeof(Sym *));
    Sym **den = (Sym **) malloc((s->nargs + 1) * sizeof(Sym *));
    size_t nn = 0, nd = 0;
    for (size_t i = 0; i < s->nargs; i++)
    {
        Sym *fn = NULL, *fd = NULL;
        split_num_den_d(s->args[i], &fn, &fd, depth + 1);
        if (sym_is_one(fn)) sym_free(fn);
        else num[nn++] = fn;
        if (sym_is_one(fd)) sym_free(fd);
        else den[nd++] = fd;
    }
    *num_out = nn ? sym_mul_n(num, nn) : sym_int(1);
    *den_out = nd ? sym_mul_n(den, nd) : sym_int(1);
    free(num);
    free(den);
}

static void split_num_den(const Sym *s, Sym **num_out, Sym **den_out)
{
    split_num_den_d(s, num_out, den_out, 0);
}

// Collect the free variables of an expression (max 16).
static size_t collect_vars(const Sym *s, char names[][64], size_t max)
{
    size_t n = 0;
    if (!s) return 0;
    if (s->kind == SYM_VAR)
    {
        for (size_t i = 0; i < n; i++) if (strcmp(names[i], s->name) == 0) return 0;
        if (n < max && n < 16) { snprintf(names[n], 64, "%s", s->name); n++; }
        return n;
    }
    for (size_t i = 0; i < s->nargs; i++) n += collect_vars(s->args[i], names + n, max - n);
    return n;
}

Sym *sym_cancel(const Sym *s)
{
    if (!s) return sym_int(0);

    // Recurse into sub-expressions first.
    if (s->kind == SYM_FUNC || s->kind == SYM_REL || s->kind == SYM_LIST || s->kind == SYM_MATRIX)
    {
        Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
        for (size_t i = 0; i < s->nargs; i++) args[i] = sym_cancel(s->args[i]);
        if (s->kind == SYM_FUNC) return sym_func(s->name, args, s->nargs);
        if (s->kind == SYM_REL) return sym_rel(s->name, args[0], args[1]);
        if (s->kind == SYM_LIST) return sym_list(args, s->nargs);
        size_t rows = (size_t) (uintptr_t) s->obj;
        return sym_matrix(rows, rows ? s->nargs / rows : 0, args);
    }
    if (s->kind != SYM_MUL && !(s->kind == SYM_POW && s->args[1]->kind == SYM_NUM &&
                                ex_is_negative(s->args[1]->num)))
    {
        if (s->kind == SYM_ADD) return sym_expand(s);
        return sym_ref((Sym *) s);
    }

    Sym *num = NULL, *den = NULL;
    split_num_den(s, &num, &den);
    Sym *ne = sym_expand(num);
    Sym *de = sym_expand(den);
    sym_free(num);
    sym_free(den);

    if (sym_is_one(de))
    {
        sym_free(de);
        return ne;
    }

    // Univariate polynomial fraction: divide out the polynomial GCD.
    char vars[16][64];
    size_t nv = collect_vars(ne, vars, 16);
    size_t nvd = collect_vars(de, vars + (nv < 16 ? nv : 0), nv < 16 ? 16 - nv : 0);
    (void) nvd;

    if (nv == 1)
    {
        bool okn = false, okd = false;
        QPoly *pn = sym_to_qpoly(ne, vars[0], &okn);
        QPoly *pd = sym_to_qpoly(de, vars[0], &okd);
        if (okn && okd && !pd->is_zero)
        {
            QPoly *g = qp_gcd(pn, pd);
            if (g->deg >= 1 || !bq_is_one(g->coeffs[0]))
            {
                QPoly *qn = NULL, *rn = NULL, *qd = NULL, *rd = NULL;
                qp_divmod(pn, g, &qn, &rn);
                qp_divmod(pd, g, &qd, &rd);
                if (rn->is_zero && rd->is_zero)
                {
                    Sym *sn = qpoly_to_sym(qn, vars[0]);
                    Sym *sd = qpoly_to_sym(qd, vars[0]);
                    Sym *res;
                    if (sym_is_one(sd)) { sym_free(sd); res = sn; }
                    else res = sym_div(sn, sd);
                    qp_free(qn); qp_free(qd); qp_free(rn); qp_free(rd);
                    qp_free(g); qp_free(pn); qp_free(pd);
                    sym_free(ne); sym_free(de);
                    return res;
                }
                qp_free(qn); qp_free(qd); qp_free(rn); qp_free(rd);
            }
            qp_free(g);
        }
        if (pn) qp_free(pn);
        if (pd) qp_free(pd);
    }

    // Multivariate: if the denominator is a monomial, fold it into each term.
    if (!sym_is_one(ne))
    {
        // nothing further without a multivariate GCD
    }

    Sym *res = sym_div(ne, de);
    return res;
}

// ============================================================================
// Factoring over Q
// ============================================================================

Sym *sym_factor(const Sym *s)
{
    if (!s) return sym_int(0);
    Sym *e = sym_expand(s);

    if (e->kind != SYM_ADD)
    {
        return e;
    }

    char vars[16][64];
    size_t nv = collect_vars(e, vars, 16);

    // Univariate: extract rational roots into linear factors.
    if (nv == 1)
    {
        bool ok = false;
        QPoly *p = sym_to_qpoly(e, vars[0], &ok);
        if (!ok || p->is_zero) { if (p) qp_free(p); return e; }

        // Content and sign normalisation.
        Sym **factors = (Sym **) malloc(64 * sizeof(Sym *));
        size_t nf = 0;
        QPoly *cur = qp_copy(p);

        bool found = true;
        while (found && cur->deg > 0)
        {
            found = false;
            size_t nroots = 0;
            BigRat **rs = qpoly_rational_roots(cur, &nroots);
            if (rs && nroots > 0)
            {
                BigRat *r = bq_copy(rs[0]);
                for (size_t i = 0; i < nroots; i++) bq_free(rs[i]);
                free(rs);

                // (x - r)
                Sym *lin = sym_sub(sym_var(vars[0]), sym_num(ex_from_q(r)));
                factors[nf++] = lin;

                BigRat *neg = bq_neg(r);
                BigRat **c = (BigRat **) malloc(2 * sizeof(BigRat *));
                c[0] = neg;
                c[1] = bq_from_i64(1, 1);
                // divide cur by (x - r)
                QPoly *div = NULL, *rem = NULL;
                QPoly *linp = qp_from_coeffs(c, 2);
                qp_divmod(cur, linp, &div, &rem);
                qp_free(linp);
                if (rem->is_zero)
                {
                    qp_free(cur);
                    cur = div;
                    bq_free(r);
                    qp_free(rem);
                    found = true;
                    continue;
                }
                qp_free(div); qp_free(rem);
                bq_free(r);
            }
        }

        Sym *rest = qpoly_to_sym(cur, vars[0]);
        if (!sym_is_one(rest) || nf == 0) factors[nf++] = rest;
        else sym_free(rest);

        Sym *r = sym_mul_n(factors, nf);
        free(factors);
        qp_free(cur);
        qp_free(p);
        sym_free(e);
        return r;
    }

    // Difference of squares in two variables: x^2 - y^2
    if (nv == 2 && e->nargs == 2)
    {
        const Sym *t0 = e->args[0], *t1 = e->args[1];
        bool negt1 = sym_is_num(t1) ? ex_is_negative(t1->num) : false;
        if (negt1)
        {
            Sym *a = sym_ref((Sym *) t0);
            Sym *neg1 = sym_neg(sym_ref((Sym *) t1));
            // a - b with both perfect squares -> (sqrt a - sqrt b)(sqrt a + sqrt b)
            Sym *sa = sym_sqrt(a);
            Sym *sb = sym_sqrt(neg1);
            if (!sym_is_pow(sa) && !sym_is_pow(sb))
            {
                Sym *f1 = sym_sub(sym_ref(sa), sym_ref(sb));
                Sym *f2 = sym_add(sa, sb);
                Sym *r = sym_mul(f1, f2);
                sym_free(e);
                if (sym_equal(r, s)) return r;
                sym_free(r);
            }
            else
            {
            }
        }
    }

    return e;
}

// ============================================================================
// Substitution and equality
// ============================================================================

Sym *sym_substitute(const Sym *s, const char *var, const Sym *repl)
{
    if (!s) return sym_int(0);
    if (s->kind == SYM_VAR)
    {
        if (strcmp(s->name, var) == 0) return sym_ref((Sym *) repl);
        return sym_ref((Sym *) s);
    }
    if (s->kind == SYM_NUM || s->kind == SYM_OBJ) return sym_ref((Sym *) s);

    Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
    for (size_t i = 0; i < s->nargs; i++) args[i] = sym_substitute(s->args[i], var, repl);
    switch (s->kind)
    {
        case SYM_ADD: { Sym *r = sym_add_n(args, s->nargs); free(args); return r; }
        case SYM_MUL: { Sym *r = sym_mul_n(args, s->nargs); free(args); return r; }
        case SYM_POW: { Sym *r = sym_pow(args[0], args[1]); free(args); return r; }
        case SYM_FUNC: return sym_func(s->name, args, s->nargs);
        case SYM_REL: return sym_rel(s->name, args[0], args[1]);
        case SYM_LIST: return sym_list(args, s->nargs);
        case SYM_MATRIX:
        {
            size_t rows = (size_t) (uintptr_t) s->obj;
            return sym_matrix(rows, rows ? s->nargs / rows : 0, args);
        }
        default: break;
    }
    free(args);
    return sym_ref((Sym *) s);
}

Sym *sym_substitute_expr(const Sym *s, const Sym *atom, const Sym *repl)
{
    if (!s) return sym_int(0);
    if (sym_struct_eq(s, atom)) return sym_ref((Sym *) repl);
    if (s->kind == SYM_NUM || s->kind == SYM_VAR || s->kind == SYM_OBJ) return sym_ref((Sym *) s);

    Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
    for (size_t i = 0; i < s->nargs; i++) args[i] = sym_substitute_expr(s->args[i], atom, repl);
    switch (s->kind)
    {
        case SYM_ADD: { Sym *r = sym_add_n(args, s->nargs); free(args); return r; }
        case SYM_MUL: { Sym *r = sym_mul_n(args, s->nargs); free(args); return r; }
        case SYM_POW: { Sym *r = sym_pow(args[0], args[1]); free(args); return r; }
        case SYM_FUNC: return sym_func(s->name, args, s->nargs);
        case SYM_REL: return sym_rel(s->name, args[0], args[1]);
        case SYM_LIST: return sym_list(args, s->nargs);
        case SYM_MATRIX:
        {
            size_t rows = (size_t) (uintptr_t) s->obj;
            return sym_matrix(rows, rows ? s->nargs / rows : 0, args);
        }
        default: break;
    }
    free(args);
    return sym_ref((Sym *) s);
}

// --------------------------------------------------------------- together
static void frac_of(const Sym *s, Sym **num, Sym **den);

// Put an expression over a single common denominator and cancel the result.
Sym *sym_together(const Sym *s)
{
    if (!s) return sym_int(0);

    if (s->kind == SYM_ADD)
    {
        if (!has_fraction(s)) return sym_ref((Sym *) s);
        Sym *an = sym_int(0);
        Sym *ad = sym_int(1);
        for (size_t i = 0; i < s->nargs; i++)
        {
            Sym *tn = NULL, *td = NULL;
            frac_of(s->args[i], &tn, &td);
            Sym *t1 = sym_mul(an, sym_ref(td));
            Sym *t2 = sym_mul(sym_ref(tn), sym_ref(ad));
            Sym *nn = sym_add(t1, t2);
            Sym *dd = sym_mul(ad, td);
            an = sym_expand(nn);
            ad = sym_expand(dd);
            sym_free(nn);
            sym_free(dd);
            sym_free(tn);
        }
        Sym *frac = sym_div(an, ad);
        Sym *res = sym_cancel(frac);
        sym_free(frac);
        return res;
    }

    Sym *n = NULL, *d = NULL;
    frac_of(s, &n, &d);
    Sym *frac = sym_div(n, d);
    Sym *res = sym_cancel(frac);
    sym_free(frac);
    return res;
}

static void frac_of(const Sym *s, Sym **num, Sym **den)
{
    if (s->kind == SYM_ADD)
    {
        Sym *t = sym_together(s);
        frac_of(t, num, den);
        sym_free(t);
        return;
    }
    if (s->kind == SYM_MUL ||
        (s->kind == SYM_POW && s->args[1]->kind == SYM_NUM && ex_is_negative(s->args[1]->num)))
    {
        split_num_den(s, num, den);
        return;
    }
    *num = sym_ref((Sym *) s);
    *den = sym_int(1);
}

// Normalise a relation to canonical difference form for equality testing.
static Sym *normalize_both(const Sym *a, const Sym *b)
{
    Sym *diff = sym_sub(sym_ref((Sym *) a), sym_ref((Sym *) b));
    Sym *ex = sym_expand(diff);
    sym_free(diff);
    Sym *t = sym_together(ex);
    sym_free(ex);
    Sym *res = sym_simplify(t);
    sym_free(t);
    return res;
}

bool sym_equal(const Sym *a, const Sym *b)
{
    if (!a || !b) return (!a && (!b || sym_is_zero(b))) || (!b && sym_is_zero(a));
    if (sym_struct_eq(a, b)) return true;

    if (a->kind == SYM_REL && b->kind == SYM_REL)
    {
        if (strcmp(a->name, b->name) != 0) return false;
        return sym_equal(a->args[0], b->args[0]) && sym_equal(a->args[1], b->args[1]);
    }

    Sym *d = normalize_both(a, b);
    bool eq = sym_is_zero(d);
    // Functions can still be identical after function-level simplification.
    if (!eq)
    {
        Sym *sa = sym_simplify(a), *sb = sym_simplify(b);
        Sym *d2 = sym_sub(sa, sb); // consumes sa, sb
        Sym *s2 = sym_simplify(d2);
        sym_free(d2);
        eq = sym_is_zero(s2);
        sym_free(s2);
    }
    sym_free(d);
    return eq;
}
