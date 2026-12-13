#define _GNU_SOURCE
#include <sym/sym.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// ============================================================================
// Node lifecycle
// ============================================================================

static Sym *sym_new(SymKind kind)
{
    Sym *s = (Sym *) calloc(1, sizeof(Sym));
    if (!s) abort();
    s->refs = 1;
    s->kind = kind;
    return s;
}

Sym *sym_ref(Sym *s)
{
    if (s) s->refs++;
    return s;
}

void sym_free(Sym *s)
{
    if (!s) return;
    if (--s->refs > 0) return;
    ex_free(s->num);
    free(s->name);
    for (size_t i = 0; i < s->nargs; i++) sym_free(s->args[i]);
    free(s->args);
    if (s->obj_free) s->obj_free(s->obj);
    free(s);
}

static void sym_push_arg(Sym *s, Sym *arg)
{
    if (s->nargs >= s->cap)
    {
        s->cap = s->cap ? s->cap * 2 : 4;
        s->args = (Sym **) realloc(s->args, s->cap * sizeof(Sym *));
        if (!s->args) abort();
    }
    s->args[s->nargs++] = arg;
}

// ============================================================================
// Primitive constructors
// ============================================================================

Sym *sym_num(Exact *value)
{
    if (!value) return sym_int(0);
    Sym *s = sym_new(SYM_NUM);
    s->num = value;
    return s;
}

Sym *sym_int(int64_t v) { return sym_num(ex_from_i64(v)); }
Sym *sym_rat(int64_t n, int64_t d) { return sym_num(ex_from_q_nd(n, d)); }
Sym *sym_float(double d) { return sym_num(ex_from_double(d)); }

Sym *sym_var(const char *name)
{
    Sym *s = sym_new(SYM_VAR);
    s->name = strdup(name ? name : "");
    return s;
}

// ============================================================================
// Ordering
// ============================================================================

static int kind_rank(SymKind k)
{
    switch (k)
    {
        case SYM_NUM: return 0;
        case SYM_VAR: return 1;
        case SYM_POW: return 2;
        case SYM_FUNC: return 3;
        case SYM_MUL: return 4;
        case SYM_ADD: return 5;
        case SYM_REL: return 6;
        case SYM_LIST: return 7;
        case SYM_MATRIX: return 8;
        case SYM_OBJ: return 9;
    }
    return 10;
}

int sym_cmp(const Sym *a, const Sym *b)
{
    if (a == b) return 0;
    if (!a) return b ? -1 : 0;
    if (!b) return 1;
    int ra = kind_rank(a->kind), rb = kind_rank(b->kind);
    if (ra != rb) return ra < rb ? -1 : 1;

    switch (a->kind)
    {
        case SYM_NUM:
        {
            int c = ex_cmp(a->num, b->num);
            if (c != 0) return c;
            char *sa = ex_to_str(a->num), *sb = ex_to_str(b->num);
            c = strcmp(sa, sb);
            free(sa); free(sb);
            return c;
        }
        case SYM_VAR:
        case SYM_FUNC:
        case SYM_REL:
        case SYM_OBJ:
        {
            int c = strcmp(a->name ? a->name : "", b->name ? b->name : "");
            if (c != 0) return c;
            break;
        }
        default:
            break;
    }

    if (a->nargs != b->nargs) return a->nargs < b->nargs ? -1 : 1;
    for (size_t i = 0; i < a->nargs; i++)
    {
        int c = sym_cmp(a->args[i], b->args[i]);
        if (c != 0) return c;
    }
    return 0;
}

bool sym_struct_eq(const Sym *a, const Sym *b)
{
    if (a == b) return true;
    if (!a || !b) return false;
    if (a->kind != b->kind) return false;
    if (a->kind == SYM_NUM) return ex_eq(a->num, b->num);
    if (a->kind != SYM_LIST && a->kind != SYM_MATRIX)
    {
        const char *na = a->name ? a->name : "";
        const char *nb = b->name ? b->name : "";
        if (strcmp(na, nb) != 0) return false;
    }
    if (a->nargs != b->nargs) return false;
    for (size_t i = 0; i < a->nargs; i++)
        if (!sym_struct_eq(a->args[i], b->args[i])) return false;
    return true;
}

bool sym_depends_on(const Sym *s, const char *var)
{
    if (!s) return false;
    if (s->kind == SYM_VAR) return strcmp(s->name, var) == 0;
    if (s->kind == SYM_OBJ) return false;
    for (size_t i = 0; i < s->nargs; i++)
        if (sym_depends_on(s->args[i], var)) return true;
    return false;
}

// ============================================================================
// Inspection
// ============================================================================

SymKind sym_kind(const Sym *s) { return s ? s->kind : SYM_NUM; }
bool sym_is_num(const Sym *s) { return s && s->kind == SYM_NUM; }
bool sym_is_var(const Sym *s) { return s && s->kind == SYM_VAR; }
bool sym_is_add(const Sym *s) { return s && s->kind == SYM_ADD; }
bool sym_is_mul(const Sym *s) { return s && s->kind == SYM_MUL; }
bool sym_is_pow(const Sym *s) { return s && s->kind == SYM_POW; }
bool sym_is_rel(const Sym *s) { return s && s->kind == SYM_REL; }
bool sym_is_list(const Sym *s) { return s && s->kind == SYM_LIST; }
bool sym_is_matrix(const Sym *s) { return s && s->kind == SYM_MATRIX; }
bool sym_is_obj(const Sym *s) { return s && s->kind == SYM_OBJ; }

bool sym_is_func(const Sym *s) { return s && s->kind == SYM_FUNC; }

bool sym_is_func_named(const Sym *s, const char *name)
{
    return s && s->kind == SYM_FUNC && strcmp(s->name, name) == 0;
}

bool sym_is_zero(const Sym *s) { return s && s->kind == SYM_NUM && ex_is_zero(s->num); }
bool sym_is_one(const Sym *s) { return s && s->kind == SYM_NUM && ex_is_one(s->num); }

bool sym_is_integer(const Sym *s)
{
    return s && s->kind == SYM_NUM && ex_is_integer(s->num);
}

bool sym_is_negative(const Sym *s)
{
    return s && s->kind == SYM_NUM && ex_is_negative(s->num);
}

bool sym_is_rational_number(const Sym *s)
{
    return s && s->kind == SYM_NUM && ex_is_rational(s->num);
}

bool sym_is_constant(const Sym *s)
{
    if (!s) return true;
    if (s->kind == SYM_VAR || s->kind == SYM_OBJ) return false;
    for (size_t i = 0; i < s->nargs; i++)
        if (!sym_is_constant(s->args[i])) return false;
    return true;
}

const char *sym_name(const Sym *s) { return s ? s->name : NULL; }
size_t sym_nargs(const Sym *s) { return s ? s->nargs : 0; }

Sym *sym_arg(const Sym *s, size_t i)
{
    if (!s || i >= s->nargs) return NULL;
    return s->args[i];
}

Exact *sym_number(const Sym *s) { return (s && s->kind == SYM_NUM) ? s->num : NULL; }

BigRat *sym_rational(const Sym *s)
{
    if (!s || s->kind != SYM_NUM) return NULL;
    if (s->num->kind == EXACT_Q) return s->num->u.q;
    if (s->num->kind == EXACT_ALG && s->num->u.alg->min_poly->deg == 1)
        return s->num->u.alg->min_poly->coeffs[0];
    return NULL;
}

double sym_double(const Sym *s) { return (s && s->kind == SYM_NUM) ? ex_to_double(s->num) : NAN; }

int64_t sym_to_i64(const Sym *s, bool *ok)
{
    if (ok) *ok = false;
    if (!s || s->kind != SYM_NUM) return 0;
    BigRat *q = ex_to_q(s->num);
    if (!q) return 0;
    bool iok = false;
    int64_t v = bi_to_i64(q->num, &iok);
    if (iok && !bi_is_one(q->den)) iok = (bi_to_i64(q->den, NULL) == 1);
    bq_free(q);
    if (ok) *ok = iok;
    return v;
}

static void sort_syms(Sym **a, size_t n)
{
    for (size_t i = 1; i < n; i++)
    {
        Sym *key = a[i];
        size_t j = i;
        while (j > 0 && sym_cmp(a[j - 1], key) > 0)
        {
            a[j] = a[j - 1];
            j--;
        }
        a[j] = key;
    }
}

// Split a term into a numeric coefficient and the remaining symbolic part.
static Exact *term_coeff(const Sym *t, Sym **rest)
{
    *rest = NULL;
    if (!t) return ex_one();
    if (t->kind == SYM_NUM) return ex_copy(t->num);
    if (t->kind == SYM_MUL && t->nargs > 0 && t->args[0]->kind == SYM_NUM)
    {
        Exact *c = ex_copy(t->args[0]->num);
        if (t->nargs == 2) *rest = sym_ref(t->args[1]);
        else
        {
            Sym **items = (Sym **) malloc((t->nargs - 1) * sizeof(Sym *));
            for (size_t i = 1; i < t->nargs; i++) items[i - 1] = sym_ref(t->args[i]);
            *rest = sym_mul_n(items, t->nargs - 1);
            free(items);
        }
        return c;
    }
    *rest = sym_ref((Sym *) t);
    return ex_one();
}

static Sym *make_term(Exact *coeff, Sym *rest /* consumed */)
{
    if (!coeff) coeff = ex_one();
    if (ex_is_zero(coeff))
    {
        ex_free(coeff);
        sym_free(rest);
        return sym_int(0);
    }
    if (!rest) return sym_num(coeff);
    if (ex_is_one(coeff))
    {
        ex_free(coeff);
        return rest;
    }
    return sym_mul(sym_num(coeff), rest);
}

// ============================================================================
// Addition
// ============================================================================

Sym *sym_add_n(Sym **args, size_t n)
{
    if (!args || n == 0) return sym_int(0);

    Sym **flat = NULL;
    size_t count = 0, cap = 0;

    for (size_t i = 0; i < n; i++)
    {
        Sym *a = args[i];
        if (!a) continue;
        size_t add = (a->kind == SYM_ADD) ? a->nargs : 1;
        if (count + add > cap)
        {
            cap = (count + add) * 2 + 4;
            flat = (Sym **) realloc(flat, cap * sizeof(Sym *));
            if (!flat) abort();
        }
        if (a->kind == SYM_ADD)
        {
            for (size_t j = 0; j < a->nargs; j++) flat[count++] = sym_ref(a->args[j]);
            sym_free(a);
        }
        else
        {
            flat[count++] = a;
        }
    }

    if (count == 0)
    {
        free(flat);
        return sym_int(0);
    }

    // Split coefficients, group like terms.
    Exact **coeffs = (Exact **) malloc(count * sizeof(Exact *));
    Sym **rests = (Sym **) malloc(count * sizeof(Sym *));
    for (size_t i = 0; i < count; i++)
    {
        coeffs[i] = term_coeff(flat[i], &rests[i]);
        sym_free(flat[i]);
    }
    free(flat);

    // Insertion sort by rest, carrying coefficients.
    for (size_t i = 1; i < count; i++)
    {
        Exact *ck = coeffs[i];
        Sym *rk = rests[i];
        size_t j = i;
        while (j > 0 && sym_cmp(rests[j - 1], rk) > 0)
        {
            coeffs[j] = coeffs[j - 1];
            rests[j] = rests[j - 1];
            j--;
        }
        coeffs[j] = ck;
        rests[j] = rk;
    }

    Sym **out = (Sym **) malloc(count * sizeof(Sym *));
    size_t outn = 0;
    for (size_t i = 0; i < count;)
    {
        size_t j = i + 1;
        Exact *sum = coeffs[i];
        while (j < count && sym_struct_eq(rests[i], rests[j]))
        {
            Exact *t = ex_add(sum, coeffs[j]);
            ex_free(sum);
            ex_free(coeffs[j]);
            sum = t;
            sym_free(rests[j]);
            j++;
        }
        Sym *term = make_term(sum, rests[i]); // consumes rests[i]
        if (!sym_is_zero(term)) out[outn++] = term;
        else sym_free(term);
        i = j;
    }
    free(coeffs);
    free(rests);

    if (outn == 0)
    {
        free(out);
        return sym_int(0);
    }
    if (outn == 1)
    {
        Sym *r = out[0];
        free(out);
        return r;
    }

    sort_syms(out, outn);
    Sym *s = sym_new(SYM_ADD);
    for (size_t i = 0; i < outn; i++) sym_push_arg(s, out[i]);
    free(out);
    return s;
}

Sym *sym_add(Sym *a, Sym *b)
{
    Sym *args[2] = { a, b };
    return sym_add_n(args, 2);
}

Sym *sym_neg(Sym *a)
{
    if (!a) return sym_int(0);
    if (a->kind == SYM_NUM)
    {
        Exact *n = ex_neg(a->num);
        sym_free(a);
        return sym_num(n);
    }
    return sym_mul(sym_int(-1), a);
}

Sym *sym_sub(Sym *a, Sym *b)
{
    return sym_add(a, sym_neg(b));
}

// ============================================================================
// Multiplication
// ============================================================================

Sym *sym_mul_n(Sym **args, size_t n)
{
    if (!args || n == 0) return sym_int(1);

    Sym **flat = NULL;
    size_t count = 0, cap = 0;
    for (size_t i = 0; i < n; i++)
    {
        Sym *a = args[i];
        if (!a) continue;
        size_t add = (a->kind == SYM_MUL) ? a->nargs : 1;
        if (count + add > cap)
        {
            cap = (count + add) * 2 + 4;
            flat = (Sym **) realloc(flat, cap * sizeof(Sym *));
            if (!flat) abort();
        }
        if (a->kind == SYM_MUL)
        {
            for (size_t j = 0; j < a->nargs; j++) flat[count++] = sym_ref(a->args[j]);
            sym_free(a);
        }
        else
        {
            flat[count++] = a;
        }
    }

    Exact *coeff = ex_one();
    Sym **bases = (Sym **) malloc((count + 1) * sizeof(Sym *));
    Exact **exps = (Exact **) malloc((count + 1) * sizeof(Exact *));
    size_t nf = 0;

    for (size_t i = 0; i < count; i++)
    {
        Sym *f = flat[i];
        if (f->kind == SYM_NUM)
        {
            Exact *t = ex_mul(coeff, f->num);
            ex_free(coeff);
            coeff = t;
            sym_free(f);
            continue;
        }
        if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM)
        {
            bases[nf] = sym_ref(f->args[0]);
            exps[nf] = ex_copy(f->args[1]->num);
            nf++;
            sym_free(f);
            continue;
        }
        bases[nf] = f;
        exps[nf] = ex_one();
        nf++;
    }
    free(flat);

    // Sort bases, merging exponents of identical bases.
    for (size_t i = 1; i < nf; i++)
    {
        Sym *bk = bases[i];
        Exact *ek = exps[i];
        size_t j = i;
        while (j > 0 && sym_cmp(bases[j - 1], bk) > 0)
        {
            bases[j] = bases[j - 1];
            exps[j] = exps[j - 1];
            j--;
        }
        bases[j] = bk;
        exps[j] = ek;
    }

    Sym **out = (Sym **) malloc((nf + 1) * sizeof(Sym *));
    size_t outn = 0;
    for (size_t i = 0; i < nf;)
    {
        size_t j = i + 1;
        Exact *e = exps[i];
        while (j < nf && sym_struct_eq(bases[i], bases[j]) &&
               exps[j]->kind != EXACT_DOUBLE)
        {
            Exact *t = ex_add(e, exps[j]);
            ex_free(e);
            ex_free(exps[j]);
            e = t;
            sym_free(bases[j]);
            j++;
        }

        if (!ex_is_zero(e))
        {
            Sym *base = bases[i];
            if (base->kind == SYM_NUM)
            {
                bool exactish = true;
                BigRat *eq = ex_to_q(e);
                if (!eq) exactish = false;
                else bq_free(eq);
                if (exactish)
                {
                    bool ok = false;
                    Exact *v = ex_pow(base->num, e, &ok);
                    if (ok && v && (v->kind == EXACT_Q || v->kind == EXACT_CX || v->kind == EXACT_ALG))
                    {
                        Exact *t = ex_mul(coeff, v);
                        ex_free(coeff);
                        ex_free(v);
                        coeff = t;
                        ex_free(e);
                        sym_free(base);
                        i = j;
                        continue;
                    }
                    ex_free(v);
                }
            }
            if (ex_is_one(e))
            {
                ex_free(e);
                out[outn++] = base;
            }
            else
            {
                Sym *p = sym_new(SYM_POW);
                sym_push_arg(p, base);
                sym_push_arg(p, sym_num(e));
                out[outn++] = p;
            }
        }
        else
        {
            ex_free(e);
            sym_free(bases[i]);
        }
        i = j;
    }
    free(bases);
    free(exps);

    if (ex_is_zero(coeff))
    {
        for (size_t i = 0; i < outn; i++) sym_free(out[i]);
        free(out);
        ex_free(coeff);
        return sym_int(0);
    }

    if (outn == 0)
    {
        free(out);
        return sym_num(coeff);
    }

    size_t total = outn + (ex_is_one(coeff) ? 0 : 1);
    if (total == 1)
    {
        Sym *r = out[0];
        ex_free(coeff);
        free(out);
        return r;
    }

    Sym *s = sym_new(SYM_MUL);
    if (!ex_is_one(coeff)) sym_push_arg(s, sym_num(coeff));
    else ex_free(coeff);
    for (size_t i = 0; i < outn; i++) sym_push_arg(s, out[i]);
    free(out);
    return s;
}

Sym *sym_mul(Sym *a, Sym *b)
{
    Sym *args[2] = { a, b };
    return sym_mul_n(args, 2);
}

// ============================================================================
// Powers and division
// ============================================================================

Sym *sym_pow(Sym *base, Sym *exp)
{
    if (!base || !exp) { sym_free(base); sym_free(exp); return sym_int(0); }

    if (exp->kind == SYM_NUM && ex_is_zero(exp->num))
    {
        sym_free(base);
        sym_free(exp);
        return sym_int(1);
    }
    if (exp->kind == SYM_NUM && ex_is_one(exp->num))
    {
        sym_free(exp);
        return base;
    }

    if (base->kind == SYM_NUM && exp->kind == SYM_NUM)
    {
        BigRat *eq = ex_to_q(exp->num);
        bool exact_exp = eq != NULL;
        if (eq) bq_free(eq);
        if (exact_exp)
        {
            bool ok = false;
            Exact *v = ex_pow(base->num, exp->num, &ok);
            if (ok && v && (v->kind == EXACT_Q || v->kind == EXACT_CX))
            {
                sym_free(base);
                sym_free(exp);
                return sym_num(v);
            }
            ex_free(v);
        }
        // Keep a symbolic radical such as 2^(1/2) instead of approximating.
        Sym *s = sym_new(SYM_POW);
        sym_push_arg(s, base);
        sym_push_arg(s, exp);
        return s;
    }

    if (base->kind == SYM_POW && exp->kind == SYM_NUM &&
        base->args[1]->kind == SYM_NUM)
    {
        Exact *e1 = base->args[1]->num, *e2 = exp->num;
        bool safe = ex_is_integer(e2) || ex_is_integer(e1);
        if (safe)
        {
            Exact *prod = ex_mul(e1, e2);
            Sym *nb = sym_ref(base->args[0]);
            sym_free(base);
            return sym_pow(nb, sym_num(prod));
        }
    }

    if (base->kind == SYM_MUL && exp->kind == SYM_NUM && ex_is_integer(exp->num))
    {
        bool iok = false;
        int64_t e = sym_to_i64(exp, &iok);
        if (iok && e >= -64 && e <= 64)
        {
            Sym **items = (Sym **) malloc(base->nargs * sizeof(Sym *));
            for (size_t i = 0; i < base->nargs; i++)
                items[i] = sym_pow(sym_ref(base->args[i]), sym_ref(exp));
            Sym *r = sym_mul_n(items, base->nargs);
            free(items);
            sym_free(base);
            sym_free(exp);
            return r;
        }
    }

    Sym *s = sym_new(SYM_POW);
    sym_push_arg(s, base);
    sym_push_arg(s, exp);
    return s;
}

Sym *sym_pow_i(Sym *base, int64_t e)
{
    return sym_pow(base, sym_int(e));
}

Sym *sym_sqrt(Sym *a)
{
    return sym_pow(a, sym_rat(1, 2));
}

Sym *sym_div(Sym *a, Sym *b)
{
    if (!b) return a;
    if (b->kind == SYM_NUM)
    {
        if (ex_is_zero(b->num))
        {
            sym_free(a);
            sym_free(b);
            return sym_int(0);
        }
        bool ok = false;
        Exact *inv = ex_inv(b->num, &ok);
        sym_free(b);
        if (!ok) { sym_free(a); return sym_int(0); }
        return sym_mul(a, sym_num(inv));
    }
    return sym_mul(a, sym_pow(b, sym_int(-1)));
}

// ============================================================================
// Functions and relations
// ============================================================================

static Sym *func_fold(const char *name, Sym **args, size_t n)
{
    if (n == 1 && args[0]->kind == SYM_NUM)
    {
        Exact *x = args[0]->num;
        if (ex_is_zero(x))
        {
            if (strcmp(name, "sin") == 0 || strcmp(name, "tan") == 0 || strcmp(name, "atan") == 0 ||
                strcmp(name, "asinh") == 0 || strcmp(name, "sinh") == 0) return sym_int(0);
            if (strcmp(name, "cos") == 0 || strcmp(name, "exp") == 0 || strcmp(name, "cosh") == 0)
                return sym_int(1);
            if (strcmp(name, "log") == 0)
                return NULL; // log(0) undefined
        }
        if (ex_is_one(x))
        {
            if (strcmp(name, "log") == 0 || strcmp(name, "atan") == 0 || strcmp(name, "asinh") == 0)
                return sym_int(0);
            if (strcmp(name, "exp") == 0) return sym_int(1);
            if (strcmp(name, "cos") == 0 || strcmp(name, "cosh") == 0) return sym_int(1);
            if (strcmp(name, "sin") == 0) return NULL;
        }
        if (strcmp(name, "abs") == 0)
        {
            Exact *v = ex_abs(x);
            return sym_num(v);
        }
        if (strcmp(name, "sign") == 0) return sym_int(ex_sign(x));
        if (strcmp(name, "floor") == 0 || strcmp(name, "ceil") == 0 || strcmp(name, "round") == 0)
        {
            double d = ex_to_double(x);
            double r = strcmp(name, "floor") == 0 ? floor(d) : (strcmp(name, "ceil") == 0 ? ceil(d) : round(d));
            if (ex_is_integer(x)) return sym_ref(args[0]);
            return sym_int((int64_t) r);
        }
        if (strcmp(name, "re") == 0 && x->kind == EXACT_CX) return sym_num(ex_from_q(x->u.cx->re));
        if (strcmp(name, "im") == 0 && x->kind == EXACT_CX) return sym_num(ex_from_q(x->u.cx->im));
    }
    if (n == 2 && args[0]->kind == SYM_NUM && args[1]->kind == SYM_NUM)
    {
        if (strcmp(name, "min") == 0) return sym_num(ex_copy(ex_cmp(args[0]->num, args[1]->num) <= 0 ? args[0]->num : args[1]->num));
        if (strcmp(name, "max") == 0) return sym_num(ex_copy(ex_cmp(args[0]->num, args[1]->num) >= 0 ? args[0]->num : args[1]->num));
    }
    return NULL;
}

Sym *sym_func(const char *name, Sym **args, size_t nargs)
{
    if (!name) name = "f";
    Sym *folded = func_fold(name, args, nargs);
    if (folded)
    {
        for (size_t i = 0; i < nargs; i++) sym_free(args[i]);
        free(args);
        return folded;
    }
    Sym *s = sym_new(SYM_FUNC);
    s->name = strdup(name);
    s->args = args;
    s->nargs = nargs;
    s->cap = nargs;
    return s;
}

Sym *sym_func1(const char *name, Sym *a)
{
    Sym **args = (Sym **) malloc(sizeof(Sym *));
    args[0] = a;
    return sym_func(name, args, 1);
}

Sym *sym_func2(const char *name, Sym *a, Sym *b)
{
    Sym **args = (Sym **) malloc(2 * sizeof(Sym *));
    args[0] = a;
    args[1] = b;
    return sym_func(name, args, 2);
}

Sym *sym_rel(const char *op, Sym *lhs, Sym *rhs)
{
    Sym *s = sym_new(SYM_REL);
    s->name = strdup(op ? op : "=");
    sym_push_arg(s, lhs);
    sym_push_arg(s, rhs);
    return s;
}

Sym *sym_list(Sym **items, size_t n)
{
    Sym *s = sym_new(SYM_LIST);
    s->args = items;
    s->nargs = n;
    s->cap = n;
    return s;
}

Sym *sym_matrix(size_t rows, size_t cols, Sym **entries)
{
    Sym *s = sym_new(SYM_MATRIX);
    s->args = entries;
    s->nargs = rows * cols;
    s->cap = rows * cols;
    s->obj = (void *) (uintptr_t) rows;
    s->obj_free = NULL;
    s->obj_str = NULL;
    // cols stored in a side field via name to avoid widening the struct
    char buf[64];
    snprintf(buf, sizeof(buf), "%zux%zu", rows, cols);
    s->name = strdup(buf);
    return s;
}

Sym *sym_obj(const char *name, void *obj, void (*fn)(void *), char *(*str)(const void *))
{
    Sym *s = sym_new(SYM_OBJ);
    s->name = strdup(name ? name : "object");
    s->obj = obj;
    s->obj_free = fn;
    s->obj_str = str;
    return s;
}

// ============================================================================
// Printing
// ============================================================================

typedef struct
{
    char *p;
    size_t len, cap;
} Buf;

static void buf_put(Buf *b, const char *s)
{
    if (!s) return;
    size_t n = strlen(s);
    if (b->len + n + 1 > b->cap)
    {
        b->cap = (b->len + n + 1) * 2 + 64;
        b->p = (char *) realloc(b->p, b->cap);
        if (!b->p) abort();
    }
    memcpy(b->p + b->len, s, n + 1);
    b->len += n;
}

static void buf_printf(Buf *b, const char *fmt, ...)
{
    char tmp[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(tmp, sizeof(tmp), fmt, ap);
    va_end(ap);
    buf_put(b, tmp);
}

static void print_expr(Buf *b, const Sym *s, int prec);

static bool term_sign_split(const Sym *t, const Sym **body)
{
    // Returns true when the term prints with a leading '-'.
    if (!t) return false;
    if (t->kind == SYM_NUM) return ex_is_negative(t->num);
    if (t->kind == SYM_MUL && t->nargs > 0 && t->args[0]->kind == SYM_NUM && ex_is_negative(t->args[0]->num))
    {
        *body = t;
        return true;
    }
    return false;
}

static void print_term_abs(Buf *b, const Sym *t, int prec)
{
    if (!t) { buf_put(b, "0"); return; }
    if (t->kind == SYM_NUM)
    {
        Exact *absv = ex_abs(t->num);
        char *str = ex_to_str(absv);
        buf_put(b, str);
        free(str);
        ex_free(absv);
        return;
    }
    if (t->kind == SYM_MUL && t->nargs > 0 && t->args[0]->kind == SYM_NUM && ex_is_negative(t->args[0]->num))
    {
        Exact *absv = ex_abs(t->args[0]->num);
        bool unit = ex_is_one(absv);
        char *str = ex_to_str(absv);
        Buf tmp = {0};
        buf_put(&tmp, unit ? "" : str);
        free(str);
        ex_free(absv);
        bool need = !unit;
        for (size_t i = 1; i < t->nargs; i++)
        {
            if (need) buf_put(&tmp, "*");
            print_expr(&tmp, t->args[i], 3);
            need = true;
        }
        if (prec > 2 && t->nargs > 1) buf_put(b, "(");
        buf_put(b, tmp.p ? tmp.p : "");
        if (prec > 2 && t->nargs > 1) buf_put(b, ")");
        free(tmp.p);
        return;
    }
    print_expr(b, t, prec);
}

static void print_add(Buf *b, const Sym *s, int prec)
{
    bool first = true;
    if (prec > 1) buf_put(b, "(");
    for (size_t i = 0; i < s->nargs; i++)
    {
        const Sym *t = s->args[i];
        const Sym *body = NULL;
        bool neg = term_sign_split(t, &body);
        if (first)
        {
            if (neg) buf_put(b, "-");
        }
        else
        {
            buf_put(b, neg ? " - " : " + ");
        }
        print_term_abs(b, t, 2);
        first = false;
    }
    if (prec > 1) buf_put(b, ")");
}

static void print_mul(Buf *b, const Sym *s, int prec)
{
    // Partition into numerator and denominator.
    size_t nnum = 0, nden = 0;
    for (size_t i = 0; i < s->nargs; i++)
    {
        const Sym *f = s->args[i];
        if (f->kind == SYM_POW && f->args[1]->kind == SYM_NUM && ex_is_negative(f->args[1]->num)) nden++;
        else nnum++;
    }

    if (prec > 2) buf_put(b, "(");

    bool wrote = false;
    for (size_t i = 0; i < s->nargs; i++)
    {
        const Sym *f = s->args[i];
        bool is_den = f->kind == SYM_POW && f->args[1]->kind == SYM_NUM && ex_is_negative(f->args[1]->num);
        if (is_den) continue;
        if (wrote) buf_put(b, "*");
        if (f->kind == SYM_NUM)
        {
            char *str = ex_to_str(f->num);
            bool simple = str[0] != '-';
            if (!simple) { buf_put(b, "("); }
            buf_put(b, str);
            if (!simple) { buf_put(b, ")"); }
            free(str);
        }
        else print_expr(b, f, 3);
        wrote = true;
    }
    if (!wrote) buf_put(b, "1");
    if (wrote && nnum > 0) buf_put(b, "");

    (void) nnum;
    if (nden > 0)
    {
        buf_put(b, "/");
        if (nden > 1) buf_put(b, "(");
        bool first = true;
        for (size_t i = 0; i < s->nargs; i++)
        {
            const Sym *f = s->args[i];
            if (!(f->kind == SYM_POW && f->args[1]->kind == SYM_NUM && ex_is_negative(f->args[1]->num))) continue;
            if (!first) buf_put(b, "*");
            Sym *abs_exp = sym_num(ex_neg(f->args[1]->num));
            if (sym_is_one(abs_exp))
            {
                print_expr(b, f->args[0], 3);
                sym_free(abs_exp);
            }
            else
            {
                Sym *t = sym_pow(sym_ref(f->args[0]), abs_exp); // consumes abs_exp
                print_expr(b, t, 3);
                sym_free(t);
            }
            first = false;
        }
        if (nden > 1) buf_put(b, ")");
    }
    if (prec > 2) buf_put(b, ")");
}

static void print_pow(Buf *b, const Sym *s, int prec)
{
    const Sym *base = s->args[0], *ex = s->args[1];
    if (ex->kind == SYM_NUM)
    {
        if (sym_is_one(ex)) { print_expr(b, base, prec); return; }
        Exact *half = ex_from_q_nd(1, 2);
        bool is_half = ex_eq(ex->num, half);
        ex_free(half);
        if (is_half)
        {
            buf_put(b, "sqrt(");
            print_expr(b, base, 0);
            buf_put(b, ")");
            return;
        }
        bool neg_one = false;
        (void) neg_one;
        if (ex_is_negative(ex->num))
        {
            // x^(-n) prints as 1/x^n outside products
            buf_put(b, "1/(");
            Exact *abs_exp = ex_neg(ex->num);
            Sym *inner = sym_pow(sym_ref((Sym *) base), sym_num(abs_exp));
            print_expr(b, inner, 0);
            sym_free(inner);
            buf_put(b, ")");
            return;
        }
    }
    bool paren_base = base->kind == SYM_ADD || base->kind == SYM_MUL || base->kind == SYM_POW || base->kind == SYM_REL;
    if (paren_base) buf_put(b, "(");
    print_expr(b, base, 4);
    if (paren_base) buf_put(b, ")");
    buf_put(b, "^");
    bool paren_exp = ex->kind == SYM_ADD || (ex->kind == SYM_MUL) ||
                     (ex->kind == SYM_NUM && ex_is_negative(ex->num)) || ex->kind == SYM_REL;
    if (paren_exp) buf_put(b, "(");
    print_expr(b, ex, 4);
    if (paren_exp) buf_put(b, ")");
}

static void print_matrix(Buf *b, const Sym *s)
{
    size_t rows = (size_t) (uintptr_t) s->obj;
    size_t cols = rows > 0 ? s->nargs / rows : 0;
    buf_put(b, "[");
    for (size_t r = 0; r < rows; r++)
    {
        if (r) buf_put(b, ", ");
        buf_put(b, "[");
        for (size_t c = 0; c < cols; c++)
        {
            if (c) buf_put(b, ", ");
            print_expr(b, s->args[r * cols + c], 0);
        }
        buf_put(b, "]");
    }
    buf_put(b, "]");
}

static void print_expr(Buf *b, const Sym *s, int prec)
{
    if (!s) { buf_put(b, "0"); return; }
    switch (s->kind)
    {
        case SYM_NUM:
        {
            char *str = ex_to_str(s->num);
            bool need_paren = (str[0] == '-') && prec > 1;
            if (need_paren) buf_put(b, "(");
            buf_put(b, str);
            if (need_paren) buf_put(b, ")");
            free(str);
            break;
        }
        case SYM_VAR:
            buf_put(b, s->name ? s->name : "?");
            break;
        case SYM_ADD:
            print_add(b, s, prec);
            break;
        case SYM_MUL:
            print_mul(b, s, prec);
            break;
        case SYM_POW:
            print_pow(b, s, prec);
            break;
        case SYM_FUNC:
        {
            buf_put(b, s->name);
            buf_put(b, "(");
            for (size_t i = 0; i < s->nargs; i++)
            {
                if (i) buf_put(b, ", ");
                print_expr(b, s->args[i], 0);
            }
            buf_put(b, ")");
            break;
        }
        case SYM_REL:
            buf_put(b, "(");
            print_expr(b, s->args[0], 0);
            buf_printf(b, " %s ", s->name);
            print_expr(b, s->args[1], 0);
            buf_put(b, ")");
            break;
        case SYM_LIST:
            buf_put(b, "[");
            for (size_t i = 0; i < s->nargs; i++)
            {
                if (i) buf_put(b, ", ");
                print_expr(b, s->args[i], 0);
            }
            buf_put(b, "]");
            break;
        case SYM_MATRIX:
            print_matrix(b, s);
            break;
        case SYM_OBJ:
            if (s->obj_str)
            {
                char *str = s->obj_str(s->obj);
                buf_put(b, str);
                free(str);
            }
            else buf_printf(b, "<%s>", s->name ? s->name : "object");
            break;
    }
}

char *sym_to_str(const Sym *s)
{
    Buf b = {0};
    buf_put(&b, "");
    print_expr(&b, s, 0);
    if (!b.p) return strdup("");
    return b.p;
}

void sym_print(const Sym *s)
{
    char *str = sym_to_str(s);
    fputs(str, stdout);
    free(str);
}

void sym_println(const Sym *s)
{
    char *str = sym_to_str(s);
    printf("%s\n", str);
    free(str);
}
