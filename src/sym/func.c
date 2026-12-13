#define _GNU_SOURCE
#include <sym/sym.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Function identities, differentiation, limits, series, approximation.
// ============================================================================

static bool is_func1(const Sym *s, const char *name)
{
    return s && s->kind == SYM_FUNC && strcmp(s->name, name) == 0 && s->nargs == 1;
}

// Unwrap a product term into (coefficient, base, exponent) for pattern rules.
static bool trig_power(const Sym *term, const char *name, Sym **arg_out, const Sym **coeff_out)
{
    const Sym *t = term;
    const Sym *coeff = NULL;
    if (t->kind == SYM_MUL && t->nargs >= 1 && t->args[0]->kind == SYM_NUM)
    {
        coeff = t->args[0];
        if (t->nargs != 2) return false;
        t = t->args[1];
    }
    if (t->kind != SYM_POW || t->nargs != 2) return false;
    if (t->args[1]->kind != SYM_NUM) return false;
    Exact *two = ex_from_i64(2);
    bool sq = ex_eq(t->args[1]->num, two);
    ex_free(two);
    if (!sq) return false;
    if (!is_func1(t->args[0], name)) return false;
    *arg_out = t->args[0]->args[0];
    *coeff_out = coeff;
    return true;
}

static Sym *pythagorean_pass(const Sym *s)
{
    size_t n = s->nargs;
    bool *used = (bool *) calloc(n, sizeof(bool));
    Sym **matched = (Sym **) malloc(n * sizeof(Sym *));
    size_t nmatched = 0;

    // Find sin^2(u) / cos^2(u) pairs (in any order) and collapse to 1.
    for (size_t i = 0; i < n; i++)
    {
        if (used[i]) continue;
        Sym *arg_s = NULL;
        const Sym *coeff_s = NULL;
        if (!trig_power(s->args[i], "sin", &arg_s, &coeff_s)) continue;
        for (size_t j = 0; j < n; j++)
        {
            if (used[j] || j == i) continue;
            Sym *arg_c = NULL;
            const Sym *coeff_c = NULL;
            if (!trig_power(s->args[j], "cos", &arg_c, &coeff_c)) continue;
            if (!sym_struct_eq(arg_s, arg_c)) { sym_free(arg_c); continue; }
            bool coeff_ok = (coeff_s == NULL && coeff_c == NULL) ||
                            (coeff_s && coeff_c && sym_struct_eq(coeff_s, coeff_c));
            if (!coeff_ok) { sym_free(arg_c); continue; }

            used[i] = used[j] = true;
            matched[nmatched++] = coeff_s ? sym_ref((Sym *) coeff_s) : sym_int(1);
            sym_free(arg_c);
            break;
        }
        sym_free(arg_s);
    }

    Sym **out = (Sym **) malloc((n + nmatched + 1) * sizeof(Sym *));
    size_t outn = 0;
    for (size_t i = 0; i < nmatched; i++) out[outn++] = matched[i];
    for (size_t i = 0; i < n; i++)
        if (!used[i]) out[outn++] = sym_ref((Sym *) s->args[i]);

    Sym *r = outn == 0 ? sym_int(0) : sym_add_n(out, outn);
    free(out);
    free(matched);
    free(used);
    return r;
}

static Sym *merge_exponentials(const Sym *s)
{
    // exp(a)^p * exp(b)^q * ... = exp(p a + q b + ...)
    Sym **args = (Sym **) malloc((s->nargs + 1) * sizeof(Sym *));
    size_t nargs = 0;
    Sym **expsum = (Sym **) malloc((s->nargs + 1) * sizeof(Sym *));
    size_t nexpsum = 0;
    bool changed = false;

    for (size_t i = 0; i < s->nargs; i++)
    {
        const Sym *f = s->args[i];
        const Sym *base = f;
        Exact *exp = NULL;
        if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM)
        {
            base = f->args[0];
            exp = f->args[1]->num;
        }
        if (base->kind == SYM_FUNC && strcmp(base->name, "exp") == 0 && base->nargs == 1)
        {
            Sym *a = sym_ref(base->args[0]);
            if (exp)
            {
                Sym *e = sym_num(ex_copy(exp));
                a = sym_mul(sym_num(ex_copy(exp)), a);
                sym_free(e);
            }
            expsum[nexpsum++] = a;
            changed = true;
        }
        else
        {
            args[nargs++] = sym_ref((Sym *) f);
        }
    }

    if (!changed)
    {
        for (size_t i = 0; i < nargs; i++) sym_free(args[i]);
        free(args);
        free(expsum);
        return sym_ref((Sym *) s);
    }

    Sym *total = sym_add_n(expsum, nexpsum);
    free(expsum);
    args[nargs++] = sym_func1("exp", total);
    Sym *r = sym_mul_n(args, nargs);
    free(args);
    return r;
}

static Sym *apply_rules(const Sym *s)
{
    if (!s) return sym_int(0);
    if (s->kind == SYM_NUM || s->kind == SYM_VAR || s->kind == SYM_OBJ) return sym_ref((Sym *) s);

    Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
    for (size_t i = 0; i < s->nargs; i++) args[i] = apply_rules(s->args[i]);

    Sym *e = NULL;
    switch (s->kind)
    {
        case SYM_ADD: e = sym_add_n(args, s->nargs); break;
        case SYM_MUL: e = sym_mul_n(args, s->nargs); break;
        case SYM_POW: e = sym_pow(args[0], args[1]); break;
        case SYM_FUNC: e = sym_func(s->name, args, s->nargs); break;
        case SYM_REL: e = sym_rel(s->name, args[0], args[1]); break;
        case SYM_LIST: e = sym_list(args, s->nargs); break;
        case SYM_MATRIX:
        {
            size_t rows = (size_t) (uintptr_t) s->obj;
            e = sym_matrix(rows, rows ? s->nargs / rows : 0, args);
            break;
        }
        default: e = sym_ref((Sym *) s); break;
    }

    // Specific identities.
    if (e->kind == SYM_FUNC && e->nargs >= 1)
    {
        const char *name = e->name;
        if (strcmp(name, "exp") == 0)
        {
            const Sym *a = e->args[0];
            if (a->kind == SYM_ADD)
            {
                Sym **factors = (Sym **) malloc(a->nargs * sizeof(Sym *));
                for (size_t i = 0; i < a->nargs; i++)
                    factors[i] = sym_func1("exp", sym_ref(a->args[i]));
                Sym *r = sym_mul_n(factors, a->nargs);
                free(factors);
                sym_free(e);
                return r;
            }
            if (is_func1(a, "log"))
            {
                Sym *r = sym_ref(a->args[0]);
                sym_free(e);
                return r;
            }
        }
        if (strcmp(name, "log") == 0)
        {
            const Sym *a = e->args[0];
            if (is_func1(a, "exp"))
            {
                Sym *r = sym_ref(a->args[0]);
                sym_free(e);
                return r;
            }
            if (a->kind == SYM_MUL)
            {
                Sym **terms = (Sym **) malloc(a->nargs * sizeof(Sym *));
                for (size_t i = 0; i < a->nargs; i++)
                    terms[i] = sym_func1("log", sym_ref(a->args[i]));
                Sym *r = sym_add_n(terms, a->nargs);
                free(terms);
                sym_free(e);
                return r;
            }
            if (a->kind == SYM_POW && a->args[1]->kind == SYM_NUM &&
                ex_is_rational(a->args[1]->num))
            {
                Sym *r = sym_mul(sym_num(ex_copy(a->args[1]->num)),
                                 sym_func1("log", sym_ref(a->args[0])));
                sym_free(e);
                return r;
            }
        }
        if (strcmp(name, "sin") == 0 && e->args[0]->kind == SYM_MUL)
        {
            // sin(-x) = -sin(x)
            const Sym *a = e->args[0];
            if (a->args[0]->kind == SYM_NUM && ex_is_negative(a->args[0]->num))
            {
                Exact *absv = ex_neg(a->args[0]->num);
                Sym *inner = sym_mul(sym_num(absv), sym_ref(a->args[1]));
                Sym *r = sym_neg(sym_func1("sin", inner));
                sym_free(e);
                return r;
            }
        }
        if (strcmp(name, "cos") == 0 && e->args[0]->kind == SYM_MUL)
        {
            const Sym *a = e->args[0];
            if (a->args[0]->kind == SYM_NUM && ex_is_negative(a->args[0]->num))
            {
                Exact *absv = ex_neg(a->args[0]->num);
                Sym *inner = sym_mul(sym_num(absv), sym_ref(a->args[1]));
                Sym *r = sym_func1("cos", inner);
                sym_free(e);
                return r;
            }
        }
        if (strcmp(name, "tan") == 0)
        {
            Sym *s1 = sym_func1("sin", sym_ref(e->args[0]));
            Sym *c1 = sym_func1("cos", sym_ref(e->args[0]));
            Sym *r = sym_div(s1, c1);
            sym_free(e);
            Sym *out = sym_simplify(r);
            sym_free(r);
            return out;
        }
        if ((strcmp(name, "sin") == 0 || strcmp(name, "cos") == 0 || strcmp(name, "tan") == 0))
        {
            const Sym *a = e->args[0];
            if (is_func1(a, name)) { /* asin(sin(x)) is not always x; keep */ }
        }
    }

    if (e->kind == SYM_POW && e->nargs == 2)
    {
        const Sym *base = e->args[0];
        if (base->kind == SYM_FUNC && strcmp(base->name, "exp") == 0 && base->nargs == 1 &&
            e->args[1]->kind == SYM_NUM)
        {
            Sym *arg = sym_mul(sym_num(ex_copy(e->args[1]->num)), sym_ref(base->args[0]));
            Sym *r = sym_func1("exp", arg);
            sym_free(e);
            free(args);
            return r;
        }
    }

    if (e->kind == SYM_MUL)
    {
        Sym *m = merge_exponentials(e);
        sym_free(e);
        e = m;
    }
    if (e->kind == SYM_ADD)
    {
        Sym *m = pythagorean_pass(e);
        sym_free(e);
        e = m;
    }
    // sym_func, sym_list and sym_matrix adopt the array; add/mul/pow copy.
    if (s->kind != SYM_FUNC && s->kind != SYM_LIST && s->kind != SYM_MATRIX) free(args);
    return e;
}

Sym *sym_simplify(const Sym *s)
{
    if (!s) return sym_int(0);
    Sym *e = sym_cancel(s);
    {
        Sym *t = sym_expand(e);
        sym_free(e);
        e = t;
    }
    e = sym_cancel(e);
    for (int pass = 0; pass < 3; pass++)
    {
        Sym *next = apply_rules(e);
        sym_free(e);
        e = sym_cancel(next);
        sym_free(next);
        if (sym_is_zero(e)) break;
    }
    return e;
}

// ============================================================================
// Differentiation
// ============================================================================

static Sym *diff_func(const Sym *f, const Sym *var)
{
    // f is FUNC with one argument u.
    const char *name = f->name;
    Sym *u = f->args[0];
    Sym *du = sym_diff_expr(u, var);
    Sym *r = NULL;

    if (strcmp(name, "sin") == 0)
        r = sym_mul(sym_func1("cos", sym_ref(u)), du);
    else if (strcmp(name, "cos") == 0)
        r = sym_mul(sym_neg(sym_func1("sin", sym_ref(u))), du);
    else if (strcmp(name, "tan") == 0)
    {
        Sym *sec2 = sym_add(sym_int(1), sym_pow(sym_func1("tan", sym_ref(u)), sym_int(2)));
        r = sym_mul(sec2, du);
    }
    else if (strcmp(name, "exp") == 0)
        r = sym_mul(sym_func1("exp", sym_ref(u)), du);
    else if (strcmp(name, "log") == 0)
        r = sym_div(du, sym_ref(u));
    else if (strcmp(name, "sqrt") == 0)
        r = sym_div(du, sym_mul(sym_int(2), sym_func1("sqrt", sym_ref(u))));
    else if (strcmp(name, "asin") == 0)
        r = sym_div(du, sym_sqrt(sym_sub(sym_int(1), sym_pow(sym_ref(u), sym_int(2)))));
    else if (strcmp(name, "acos") == 0)
        r = sym_neg(sym_div(du, sym_sqrt(sym_sub(sym_int(1), sym_pow(sym_ref(u), sym_int(2))))));
    else if (strcmp(name, "atan") == 0)
        r = sym_div(du, sym_add(sym_int(1), sym_pow(sym_ref(u), sym_int(2))));
    else if (strcmp(name, "sinh") == 0)
        r = sym_mul(sym_func1("cosh", sym_ref(u)), du);
    else if (strcmp(name, "cosh") == 0)
        r = sym_mul(sym_func1("sinh", sym_ref(u)), du);
    else if (strcmp(name, "tanh") == 0)
    {
        Sym *t = sym_func1("tanh", sym_ref(u));
        r = sym_mul(sym_sub(sym_int(1), sym_pow(t, sym_int(2))), du);
    }
    else if (strcmp(name, "asinh") == 0)
        r = sym_div(du, sym_sqrt(sym_add(sym_pow(sym_ref(u), sym_int(2)), sym_int(1))));
    else if (strcmp(name, "acosh") == 0)
        r = sym_div(du, sym_sqrt(sym_sub(sym_pow(sym_ref(u), sym_int(2)), sym_int(1))));
    else if (strcmp(name, "atanh") == 0)
        r = sym_div(du, sym_sub(sym_int(1), sym_pow(sym_ref(u), sym_int(2))));
    else if (strcmp(name, "abs") == 0)
        r = sym_mul(sym_func1("sign", sym_ref(u)), du);
    else if (strcmp(name, "sign") == 0)
    {
        sym_free(du);
        r = sym_int(0);
    }
    else if (strcmp(name, "erf") == 0)
    {
        Sym *e = sym_func1("exp", sym_neg(sym_pow(sym_ref(u), sym_int(2))));
        Sym *den = sym_sqrt(sym_func("pi", NULL, 0));
        r = sym_mul(sym_div(sym_mul(sym_int(2), e), den), du);
    }
    else if (strcmp(name, "gamma") == 0)
    {
        // d/dx Gamma(u) = Gamma(u) psi(u); psi stays symbolic.
        Sym *psi = sym_func1("psi", sym_ref(u));
        r = sym_mul(sym_mul(sym_func1("gamma", sym_ref(u)), psi), du);
    }
    else
    {
        // Unknown function: derivative stays symbolic as D(f)(u) * u'.
        Sym *df = sym_func1("diff", sym_ref((Sym *) f));
        r = sym_mul(df, du);
    }
    return r;
}

Sym *sym_diff_expr(const Sym *s, const Sym *var)
{
    if (!s) return sym_int(0);
    switch (s->kind)
    {
        case SYM_NUM: return sym_int(0);
        case SYM_VAR:
            return sym_struct_eq(s, var) ? sym_int(1) : sym_int(0);
        case SYM_OBJ: return sym_int(0);

        case SYM_ADD:
        {
            Sym **terms = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) terms[i] = sym_diff_expr(s->args[i], var);
            Sym *r = sym_add_n(terms, s->nargs);
            free(terms);
            return r;
        }

        case SYM_MUL:
        {
            // Product rule over n factors.
            Sym **terms = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++)
            {
                Sym **fac = (Sym **) malloc(s->nargs * sizeof(Sym *));
                for (size_t j = 0; j < s->nargs; j++)
                    fac[j] = (i == j) ? sym_diff_expr(s->args[j], var) : sym_ref(s->args[j]);
                terms[i] = sym_mul_n(fac, s->nargs);
                free(fac);
            }
            Sym *r = sym_add_n(terms, s->nargs);
            free(terms);
            return r;
        }

        case SYM_POW:
        {
            const Sym *u = s->args[0], *v = s->args[1];
            if (v->kind == SYM_NUM)
            {
                // v * u^(v-1) * u'
                Exact *vm1 = ex_sub(v->num, ex_one());
                Sym *p = sym_pow(sym_ref((Sym *) u), sym_num(vm1));
                Sym *coeff = sym_num(ex_copy(v->num));
                Sym *du = sym_diff_expr(u, var);
                return sym_mul(sym_mul(coeff, p), du);
            }
            if (u->kind == SYM_NUM)
            {
                // u^v * log(u) * v'
                Sym *pow = sym_ref((Sym *) s);
                Sym *lg = sym_func1("log", sym_ref((Sym *) u));
                Sym *dv = sym_diff_expr(v, var);
                return sym_mul(sym_mul(pow, lg), dv);
            }
            // General: u^v (v' log u + v u'/u)
            Sym *pow = sym_ref((Sym *) s);
            Sym *dv = sym_diff_expr(v, var);
            Sym *du = sym_diff_expr(u, var);
            Sym *t1 = sym_mul(dv, sym_func1("log", sym_ref((Sym *) u)));
            Sym *t2 = sym_mul(sym_ref((Sym *) v), sym_div(du, sym_ref((Sym *) u)));
            return sym_mul(pow, sym_add(t1, t2));
        }

        case SYM_FUNC:
        {
            if (s->nargs == 1) return diff_func(s, var);
            Sym **args = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) args[i] = sym_diff_expr(s->args[i], var);
            Sym *r = sym_func(s->name, args, s->nargs);
            return sym_func1("diff", r);
        }

        case SYM_REL:
        {
            Sym *l = sym_diff_expr(s->args[0], var);
            Sym *r = sym_diff_expr(s->args[1], var);
            return sym_rel(s->name, l, r);
        }

        case SYM_LIST:
        {
            Sym **args = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) args[i] = sym_diff_expr(s->args[i], var);
            return sym_list(args, s->nargs);
        }

        case SYM_MATRIX:
        {
            Sym **args = (Sym **) malloc(s->nargs * sizeof(Sym *));
            for (size_t i = 0; i < s->nargs; i++) args[i] = sym_diff_expr(s->args[i], var);
            size_t rows = (size_t) (uintptr_t) s->obj;
            return sym_matrix(rows, rows ? s->nargs / rows : 0, args);
        }
    }
    return sym_int(0);
}

Sym *sym_diff(const Sym *s, const char *var)
{
    Sym *v = sym_var(var);
    Sym *d = sym_diff_expr(s, v);
    sym_free(v);
    Sym *r = sym_simplify(d);
    sym_free(d);
    return r;
}

// ============================================================================
// Limits
// ============================================================================

static bool split_fraction(const Sym *s, Sym **num, Sym **den)
{
    if (s->kind == SYM_MUL)
    {
        size_t nn = 0, nd = 0;
        Sym **n = (Sym **) malloc(s->nargs * sizeof(Sym *));
        Sym **d = (Sym **) malloc(s->nargs * sizeof(Sym *));
        bool has_den = false;
        for (size_t i = 0; i < s->nargs; i++)
        {
            const Sym *f = s->args[i];
            if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM && ex_is_negative(f->args[1]->num))
            {
                Exact *ae = ex_neg(f->args[1]->num);
                d[nd++] = sym_pow(sym_ref(f->args[0]), sym_num(ae));
                has_den = true;
            }
            else n[nn++] = sym_ref((Sym *) f);
        }
        *num = nn ? sym_mul_n(n, nn) : sym_int(1);
        *den = nd ? sym_mul_n(d, nd) : sym_int(1);
        free(n); free(d);
        return has_den;
    }
    if (s->kind == SYM_POW && s->args[1]->kind == SYM_NUM && ex_is_negative(s->args[1]->num))
    {
        Exact *ae = ex_neg(s->args[1]->num);
        *num = sym_int(1);
        *den = sym_pow(sym_ref(s->args[0]), sym_num(ae));
        return true;
    }
    *num = sym_ref((Sym *) s);
    *den = sym_int(1);
    return false;
}

static bool is_infinity(const Sym *s)
{
    if (!s) return false;
    if (s->kind == SYM_VAR && (strcmp(s->name, "inf") == 0 || strcmp(s->name, "infinity") == 0))
        return true;
    if (s->kind == SYM_FUNC && strcmp(s->name, "inf") == 0) return true;
    if (s->kind == SYM_NUM && isinf(ex_to_double(s->num))) return true;
    return false;
}

Sym *sym_limit(const Sym *s, const char *var, const Sym *at)
{
    Sym *v = sym_var(var);

    // Limits at infinity for rational functions: compare degrees.
    if (is_infinity(at))
    {
        Sym *num = NULL, *den = NULL;
        split_fraction(sym_simplify(s), &num, &den);
        bool okn = false, okd = false;
        QPoly *pn = sym_to_qpoly(num, var, &okn);
        QPoly *pd = sym_to_qpoly(den, var, &okd);
        if (okn && okd && !pd->is_zero)
        {
            Sym *r = NULL;
            if (pn->deg < pd->deg) r = sym_int(0);
            else if (pn->deg == pd->deg)
            {
                BigRat *ratio = bq_div(pn->coeffs[pn->deg], pd->coeffs[pd->deg], NULL);
                r = sym_num(ex_from_q(ratio));
                bq_free(ratio);
            }
            else r = sym_var("infinity");
            if (pn) qp_free(pn);
            if (pd) qp_free(pd);
            sym_free(num); sym_free(den);
            sym_free(v);
            return r;
        }
        if (pn) qp_free(pn);
        if (pd) qp_free(pd);
        sym_free(num); sym_free(den);
    }

    Sym *cur = sym_simplify(s);
    for (int iter = 0; iter < 12; iter++)
    {
        Sym *num = NULL, *den = NULL;
        bool frac = split_fraction(cur, &num, &den);

        Sym *nval = sym_simplify(sym_substitute(num, var, at));
        Sym *dval = sym_simplify(sym_substitute(den, var, at));

        if (frac && sym_is_zero(nval) && sym_is_zero(dval))
        {
            Sym *dn = sym_diff(num, var);
            Sym *dd = sym_diff(den, var);
            Sym *next = sym_div(dn, dd);
            sym_free(num); sym_free(den);
            sym_free(nval); sym_free(dval);
            sym_free(cur);
            cur = sym_simplify(next);
            sym_free(next);
            continue;
        }
        if (frac)
        {
            Sym *r = sym_div(sym_ref(nval), sym_ref(dval));
            Sym *rs = sym_simplify(r);
            sym_free(r);
            sym_free(nval); sym_free(dval); sym_free(num); sym_free(den); sym_free(cur);
            sym_free(v);
            return rs;
        }
        sym_free(dval); sym_free(num); sym_free(den);
        sym_free(cur);
        sym_free(v);
        return nval;
    }
    sym_free(cur);
    sym_free(v);
    return sym_simplify(sym_substitute(s, var, at));
}

// ============================================================================
// Taylor series
// ============================================================================

Sym *sym_series(const Sym *s, const char *var, const Sym *at, int order)
{
    if (order < 0) order = 0;
    Sym *v = sym_var(var);
    if (order > 63) order = 63;

    Sym *deriv = sym_ref((Sym *) s);
    Sym **terms = (Sym **) malloc((order + 1) * sizeof(Sym *));
    long fact = 1;
    for (int k = 0; k <= order; k++)
    {
        if (k > 0) fact *= k;
        Sym *val = sym_simplify(sym_substitute(deriv, var, at));
        Sym *xv = sym_sub(sym_ref(v), sym_ref((Sym *) at));
        Sym *power = (k == 0) ? sym_int(1) : sym_pow(xv, sym_int(k));
        if (k > 0) sym_free(xv);
        Sym *coeff = sym_div(val, sym_int(fact));
        terms[k] = sym_mul(coeff, power);
        if (k < order)
        {
            Sym *d = sym_diff(deriv, var);
            sym_free(deriv);
            deriv = d;
        }
    }
    sym_free(deriv);
    Sym *r = sym_add_n(terms, order + 1);
    free(terms);
    sym_free(v);
    return sym_simplify(r);
}

// ============================================================================
// Approximation
// ============================================================================

Sym *sym_approx(const Sym *s)
{
    if (!s) return sym_int(0);
    if (s->kind == SYM_NUM) return sym_float(ex_to_double(s->num));
    if (s->kind == SYM_VAR || s->kind == SYM_OBJ) return sym_ref((Sym *) s);
    Sym **args = (Sym **) malloc((s->nargs ? s->nargs : 1) * sizeof(Sym *));
    for (size_t i = 0; i < s->nargs; i++) args[i] = sym_approx(s->args[i]);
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

// ============================================================================
// Vector calculus helpers
// ============================================================================

Sym *sym_grad(const Sym *s, const char **vars, size_t n)
{
    Sym **items = (Sym **) malloc((n ? n : 1) * sizeof(Sym *));
    for (size_t i = 0; i < n; i++) items[i] = sym_diff(s, vars[i]);
    Sym *r = sym_list(items, n);
    free(items);
    return r;
}

Sym *sym_hessian(const Sym *s, const char **vars, size_t n)
{
    Sym **entries = (Sym **) malloc(n * n * sizeof(Sym *));
    for (size_t i = 0; i < n; i++)
    {
        Sym *di = sym_diff(s, vars[i]);
        for (size_t j = 0; j < n; j++)
        {
            entries[i * n + j] = sym_diff(di, vars[j]);
        }
        sym_free(di);
    }
    Sym *r = sym_matrix(n, n, entries); // takes ownership of the array
    return r;
}

Sym *sym_jacobian(const Sym **exprs, size_t n, const char **vars, size_t nv)
{
    Sym **entries = (Sym **) malloc(n * nv * sizeof(Sym *));
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < nv; j++)
            entries[i * nv + j] = sym_diff(exprs[i], vars[j]);
    Sym *r = sym_matrix(n, nv, entries); // takes ownership of the array
    return r;
}
