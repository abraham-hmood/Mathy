#define _GNU_SOURCE
#include <kernel/kernel.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Trusted proof kernel — dependent type theory with propositions as types.
//
// Surface terms use named binders.  Compilation resolves names to de Bruijn
// *levels* and produces `Core` terms, which the evaluator, normaliser and
// convertibility checker operate on.  The checker is bidirectional
// (infer/check) and the kernel rejects anything it cannot type.
// ============================================================================

// ---------------------------------------------------------------------------
// Errors and arena
// ---------------------------------------------------------------------------

static void seterr(char **err, const char *fmt, ...)
{
    if (!err) return;
    char buf[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    free(*err);
    *err = strdup(buf);
}

typedef struct
{
    void **ptr;
    size_t n, cap;
} Arena;

static void *ar_alloc(Arena *a, size_t sz)
{
    void *p = calloc(1, sz ? sz : 1);
    if (!p) abort();
    if (a)
    {
        if (a->n >= a->cap)
        {
            a->cap = a->cap ? a->cap * 2 : 64;
            a->ptr = (void **) realloc(a->ptr, a->cap * sizeof(void *));
            if (!a->ptr) abort();
        }
        a->ptr[a->n++] = p;
    }
    return p;
}

static char *ar_str(Arena *a, const char *s)
{
    size_t n = strlen(s ? s : "") + 1;
    char *p = (char *) ar_alloc(a, n);
    memcpy(p, s ? s : "", n);
    return p;
}

static void arena_free(Arena *a)
{
    if (!a) return;
    for (size_t i = 0; i < a->n; i++) free(a->ptr[i]);
    free(a->ptr);
}

// ============================================================================
// Surface terms
// ============================================================================

typedef enum
{
    T_VAR = 0,
    T_SORT,
    T_PI,
    T_LAM,
    T_APP,
    T_SIGMA,
    T_PAIR,
    T_FST,
    T_SND,
    T_EQ,
    T_REFL,
    T_J,
    T_NAT,
    T_ZERO,
    T_SUCC,
    T_NATREC,
    T_BOOL,
    T_TRUE,
    T_FALSE,
    T_BOOLREC,
    T_OR,
    T_INL,
    T_INR,
    T_ORREC,
    T_UNIT,
    T_STAR,
    T_VOID,
    T_VOIDREC,
    T_CARRIER,
    T_PATH,
    T_PLAM,
    T_PAPP,
    T_UA,
    T_TRANSPORT,
    T_I0,
    T_I1,
    T_ATOM,
    T_PROP
} TermKind;

struct Term
{
    TermKind kind;
    char *name;   // variable / binder / atom / proposition name
    int level;    // universe level for T_SORT
    Term **args;
    size_t nargs;
    size_t cap;
};

static Term *term_new(TermKind k)
{
    Term *t = (Term *) calloc(1, sizeof(Term));
    if (!t) abort();
    t->kind = k;
    return t;
}

static Term *term_push(Term *t, Term *arg)
{
    if (t->nargs >= t->cap)
    {
        t->cap = t->cap ? t->cap * 2 : 4;
        t->args = (Term **) realloc(t->args, t->cap * sizeof(Term *));
        if (!t->args) abort();
    }
    t->args[t->nargs++] = arg;
    return t;
}

Term *term_var(const char *name)
{
    Term *t = term_new(T_VAR);
    t->name = strdup(name ? name : "_");
    return t;
}

Term *term_sort(int level)
{
    Term *t = term_new(T_SORT);
    t->level = level < 0 ? 0 : level;
    return t;
}

Term *term_nat(void) { return term_new(T_NAT); }
Term *term_zero(void) { return term_new(T_ZERO); }
Term *term_bool(void) { return term_new(T_BOOL); }
Term *term_true(void) { return term_new(T_TRUE); }
Term *term_false(void) { return term_new(T_FALSE); }

Term *term_pi(const char *binder, Term *dom, Term *cod)
{
    Term *t = term_new(T_PI);
    t->name = strdup(binder ? binder : "_");
    term_push(t, dom);
    term_push(t, cod);
    return t;
}

Term *term_lam(const char *binder, Term *dom, Term *body)
{
    Term *t = term_new(T_LAM);
    t->name = strdup(binder ? binder : "_");
    term_push(t, dom);
    term_push(t, body);
    return t;
}

Term *term_app(Term *fn, Term *arg)
{
    Term *t = term_new(T_APP);
    term_push(t, fn);
    term_push(t, arg);
    return t;
}

Term *term_sigma(const char *binder, Term *dom, Term *cod)
{
    Term *t = term_new(T_SIGMA);
    t->name = strdup(binder ? binder : "_");
    term_push(t, dom);
    term_push(t, cod);
    return t;
}

Term *term_pair(Term *a, Term *b)
{
    Term *t = term_new(T_PAIR);
    term_push(t, a);
    term_push(t, b);
    return t;
}

Term *term_fst(Term *p) { Term *t = term_new(T_FST); term_push(t, p); return t; }
Term *term_snd(Term *p) { Term *t = term_new(T_SND); term_push(t, p); return t; }

Term *term_eq(Term *type, Term *lhs, Term *rhs)
{
    Term *t = term_new(T_EQ);
    term_push(t, type);
    term_push(t, lhs);
    term_push(t, rhs);
    return t;
}

Term *term_refl(Term *value) { Term *t = term_new(T_REFL); term_push(t, value); return t; }

Term *term_j(Term *motive, Term *base, Term *lhs, Term *rhs, Term *proof)
{
    Term *t = term_new(T_J);
    term_push(t, motive);
    term_push(t, base);
    term_push(t, lhs);
    term_push(t, rhs);
    term_push(t, proof);
    return t;
}

Term *term_succ(Term *n) { Term *t = term_new(T_SUCC); term_push(t, n); return t; }

Term *term_natrec(Term *motive, Term *base, Term *step, Term *n)
{
    Term *t = term_new(T_NATREC);
    term_push(t, motive);
    term_push(t, base);
    term_push(t, step);
    term_push(t, n);
    return t;
}

Term *term_path(Term *type, Term *lhs, Term *rhs)
{
    Term *t = term_new(T_PATH);
    term_push(t, type);
    term_push(t, lhs);
    term_push(t, rhs);
    return t;
}

Term *term_plam(Term *body)
{
    Term *t = term_new(T_PLAM);
    term_push(t, body);
    return t;
}

Term *term_papp(Term *path, Term *dim)
{
    Term *t = term_new(T_PAPP);
    term_push(t, path);
    term_push(t, dim);
    return t;
}

Term *term_ua(Term *type_a, Term *type_b, Term *equiv)
{
    Term *t = term_new(T_UA);
    term_push(t, type_a);
    term_push(t, type_b);
    term_push(t, equiv);
    return t;
}

Term *term_transport(Term *path, Term *element)
{
    Term *t = term_new(T_TRANSPORT);
    term_push(t, path);
    term_push(t, element);
    return t;
}

Term *term_triv(void) { return term_new(T_STAR); }
Term *term_i0(void) { return term_new(T_I0); }
Term *term_i1(void) { return term_new(T_I1); }

// Sigma (f : A -> B) (Sigma (g : B -> A) True): bi-invertible map data.
Term *term_equiv(Term *type_a, Term *type_b)
{
    Term *pi_ab = term_pi("_", term_copy(type_a), term_copy(type_b));
    Term *pi_ba = term_pi("_", term_copy(type_b), term_copy(type_a));
    Term *inner = term_sigma("g", pi_ba, term_new(T_UNIT));
    return term_sigma("f", pi_ab, inner);
}

Term *term_boolrec(Term *motive, Term *iftrue, Term *iffalse, Term *b)
{
    Term *t = term_new(T_BOOLREC);
    term_push(t, motive);
    term_push(t, iftrue);
    term_push(t, iffalse);
    term_push(t, b);
    return t;
}

// ---- logic as types ----

Term *prop_and(Term *a, Term *b) { return term_sigma("_", a, b); }
Term *prop_or(Term *a, Term *b)
{
    Term *t = term_new(T_OR);
    term_push(t, a);
    term_push(t, b);
    return t;
}
Term *prop_implies(Term *a, Term *b) { return term_pi("_", a, b); }
Term *prop_not(Term *a) { return term_pi("_", a, prop_false()); }
Term *prop_true(void) { return term_new(T_UNIT); }
Term *prop_false(void) { return term_new(T_VOID); }
Term *prop_iff(Term *a, Term *b) { return prop_and(prop_implies(a, b), prop_implies(b, a)); }
Term *prop_forall(const char *binder, Term *dom, Term *body) { return term_pi(binder, dom, body); }
Term *prop_exists(const char *binder, Term *dom, Term *body) { return term_sigma(binder, dom, body); }
Term *prop_equal(Term *type, Term *lhs, Term *rhs) { return term_eq(type, lhs, rhs); }

// Internal constructors for proofs produced by the kernel itself.
static Term *mk_star(void) { return term_new(T_STAR); }
static Term *mk_carrier(void) { return term_new(T_CARRIER); }
static Term *mk_atom(const char *name)
{
    Term *t = term_new(T_ATOM);
    t->name = strdup(name ? name : "");
    return t;
}
static Term *mk_prop_atom(const char *name)
{
    Term *t = term_new(T_PROP);
    t->name = strdup(name ? name : "");
    return t;
}
static Term *mk_inl(Term *a, Term *b, Term *p)
{
    Term *t = term_new(T_INL);
    term_push(t, a);
    term_push(t, b);
    term_push(t, p);
    return t;
}
static Term *mk_inr(Term *a, Term *b, Term *p)
{
    Term *t = term_new(T_INR);
    term_push(t, a);
    term_push(t, b);
    term_push(t, p);
    return t;
}
static Term *mk_orrec(Term *a, Term *b, Term *motive, Term *cl, Term *cr, Term *scrut)
{
    Term *t = term_new(T_ORREC);
    term_push(t, a);
    term_push(t, b);
    term_push(t, motive);
    term_push(t, cl);
    term_push(t, cr);
    term_push(t, scrut);
    return t;
}
static Term *mk_voidrec(Term *motive, Term *p)
{
    Term *t = term_new(T_VOIDREC);
    term_push(t, motive);
    term_push(t, p);
    return t;
}

Term *term_copy(const Term *t)
{
    if (!t) return NULL;
    Term *c = term_new(t->kind);
    c->level = t->level;
    if (t->name) c->name = strdup(t->name);
    for (size_t i = 0; i < t->nargs; i++) term_push(c, term_copy(t->args[i]));
    return c;
}

void term_free(Term *t)
{
    if (!t) return;
    free(t->name);
    for (size_t i = 0; i < t->nargs; i++) term_free(t->args[i]);
    free(t->args);
    free(t);
}

// ============================================================================
// Pretty printing
// ============================================================================

typedef struct
{
    char *p;
    size_t len, cap;
} TBuf;

static void tb_put(TBuf *b, const char *s)
{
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

static void tb_printf(TBuf *b, const char *fmt, ...)
{
    char tmp[512];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(tmp, sizeof(tmp), fmt, ap);
    va_end(ap);
    tb_put(b, tmp);
}

static void pp_expr(TBuf *b, const Term *t, int prec);

// Does `name` occur free in `t` (accounting for shadowing)?
static bool term_uses_binder(const Term *t, const char *name)
{
    if (!t || !name) return false;
    if (t->kind == T_VAR) return strcmp(t->name, name) == 0;
    if (t->kind == T_PI || t->kind == T_LAM || t->kind == T_SIGMA)
    {
        if (term_uses_binder(t->args[0], name)) return true;
        if (t->name && strcmp(t->name, name) == 0) return false;
        return term_uses_binder(t->args[1], name);
    }
    for (size_t i = 0; i < t->nargs; i++)
        if (term_uses_binder(t->args[i], name)) return true;
    return false;
}

static void pp_expr(TBuf *b, const Term *t, int prec)
{
    if (!t) { tb_put(b, "?"); return; }
    switch (t->kind)
    {
        case T_VAR:
            tb_put(b, t->name ? t->name : "_");
            break;
        case T_SORT:
            if (t->level == 0) tb_put(b, "Type");
            else tb_printf(b, "Type%d", t->level);
            break;
        case T_PI:
        {
            const char *x = t->name ? t->name : "_";
            if (!term_uses_binder(t->args[1], x))
            {
                if (prec > 1) tb_put(b, "(");
                pp_expr(b, t->args[0], 2);
                tb_put(b, " -> ");
                pp_expr(b, t->args[1], 1);
                if (prec > 1) tb_put(b, ")");
            }
            else
            {
                if (prec > 0) tb_put(b, "(");
                tb_printf(b, "(%s : ", x);
                pp_expr(b, t->args[0], 0);
                tb_put(b, ") -> ");
                pp_expr(b, t->args[1], 0);
                if (prec > 0) tb_put(b, ")");
            }
            break;
        }
        case T_LAM:
            if (prec > 0) tb_put(b, "(");
            tb_printf(b, "fun %s : ", t->name ? t->name : "_");
            pp_expr(b, t->args[0], 0);
            tb_put(b, " => ");
            pp_expr(b, t->args[1], 0);
            if (prec > 0) tb_put(b, ")");
            break;
        case T_APP:
            if (prec > 2) tb_put(b, "(");
            pp_expr(b, t->args[0], 2);
            tb_put(b, " ");
            pp_expr(b, t->args[1], 3);
            if (prec > 2) tb_put(b, ")");
            break;
        case T_SIGMA:
            if (!term_uses_binder(t->args[1], t->name ? t->name : "_"))
            {
                if (prec > 1) tb_put(b, "(");
                pp_expr(b, t->args[0], 2);
                tb_put(b, " * ");
                pp_expr(b, t->args[1], 1);
                if (prec > 1) tb_put(b, ")");
            }
            else
            {
                if (prec > 0) tb_put(b, "(");
                tb_printf(b, "(%s : ", t->name ? t->name : "_");
                pp_expr(b, t->args[0], 0);
                tb_put(b, "), ");
                pp_expr(b, t->args[1], 0);
                if (prec > 0) tb_put(b, ")");
            }
            break;
        case T_PAIR:
            tb_put(b, "(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ")");
            break;
        case T_FST:
            tb_put(b, "fst ");
            pp_expr(b, t->args[0], 3);
            break;
        case T_SND:
            tb_put(b, "snd ");
            pp_expr(b, t->args[0], 3);
            break;
        case T_EQ:
            if (prec > 1) tb_put(b, "(");
            pp_expr(b, t->args[1], 2);
            tb_put(b, " = ");
            pp_expr(b, t->args[2], 2);
            if (prec > 1) tb_put(b, ")");
            break;
        case T_REFL:
            tb_put(b, "refl");
            break;
        case T_J:
            tb_put(b, "J(");
            for (size_t i = 0; i < t->nargs; i++)
            {
                if (i) tb_put(b, ", ");
                pp_expr(b, t->args[i], 0);
            }
            tb_put(b, ")");
            break;
        case T_NAT: tb_put(b, "Nat"); break;
        case T_ZERO: tb_put(b, "0"); break;
        case T_SUCC:
            tb_put(b, "S ");
            pp_expr(b, t->args[0], 3);
            break;
        case T_NATREC:
            tb_put(b, "natrec(");
            for (size_t i = 0; i < t->nargs; i++)
            {
                if (i) tb_put(b, ", ");
                pp_expr(b, t->args[i], 0);
            }
            tb_put(b, ")");
            break;
        case T_BOOL: tb_put(b, "Bool"); break;
        case T_TRUE: tb_put(b, "true"); break;
        case T_FALSE: tb_put(b, "false"); break;
        case T_BOOLREC:
            tb_put(b, "boolrec(");
            for (size_t i = 0; i < t->nargs; i++)
            {
                if (i) tb_put(b, ", ");
                pp_expr(b, t->args[i], 0);
            }
            tb_put(b, ")");
            break;
        case T_OR:
            if (prec > 1) tb_put(b, "(");
            pp_expr(b, t->args[0], 2);
            tb_put(b, " \\/ ");
            pp_expr(b, t->args[1], 2);
            if (prec > 1) tb_put(b, ")");
            break;
        case T_INL:
            tb_put(b, "inl(");
            pp_expr(b, t->args[2], 0);
            tb_put(b, ")");
            break;
        case T_INR:
            tb_put(b, "inr(");
            pp_expr(b, t->args[2], 0);
            tb_put(b, ")");
            break;
        case T_ORREC:
            tb_put(b, "orrec(");
            for (size_t i = 0; i < t->nargs; i++)
            {
                if (i) tb_put(b, ", ");
                pp_expr(b, t->args[i], 0);
            }
            tb_put(b, ")");
            break;
        case T_UNIT: tb_put(b, "True"); break;
        case T_STAR: tb_put(b, "triv"); break;
        case T_VOID: tb_put(b, "False"); break;
        case T_VOIDREC:
            tb_put(b, "absurd(");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ")");
            break;
        case T_CARRIER: tb_put(b, "Num"); break;
        case T_PATH:
            tb_put(b, "Path(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[2], 0);
            tb_put(b, ")");
            break;
        case T_PLAM:
            tb_put(b, "plam(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ")");
            break;
        case T_PAPP:
            tb_put(b, "papp(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ")");
            break;
        case T_UA:
            tb_put(b, "ua(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[2], 0);
            tb_put(b, ")");
            break;
        case T_TRANSPORT:
            tb_put(b, "transport(");
            pp_expr(b, t->args[0], 0);
            tb_put(b, ", ");
            pp_expr(b, t->args[1], 0);
            tb_put(b, ")");
            break;
        case T_I0: tb_put(b, "i0"); break;
        case T_I1: tb_put(b, "i1"); break;
        case T_ATOM:
            tb_put(b, t->name ? t->name : "atom");
            break;
        case T_PROP:
            tb_put(b, t->name ? t->name : "P");
            break;
    }
}

char *term_to_str(const Term *t)
{
    TBuf b = {0};
    tb_put(&b, "");
    pp_expr(&b, t, 0);
    return b.p ? b.p : strdup("");
}

// ============================================================================
// Core terms (de Bruijn levels)
// ============================================================================

typedef enum
{
    K_FREE = 0,
    K_IX,
    K_SORT,
    K_PI,
    K_LAM,
    K_APP,
    K_SIGMA,
    K_PAIR,
    K_FST,
    K_SND,
    K_EQ,
    K_REFL,
    K_J,
    K_NAT,
    K_ZERO,
    K_SUCC,
    K_NATREC,
    K_BOOL,
    K_TRUE,
    K_FALSE,
    K_BOOLREC,
    K_OR,
    K_INL,
    K_INR,
    K_ORREC,
    K_UNIT,
    K_STAR,
    K_VOID,
    K_VOIDREC,
    K_CARRIER,
    K_PATH,
    K_PLAM,
    K_PAPP,
    K_UA,
    K_TRANSPORT,
    K_I0,
    K_I1,
    K_ATOM,
    K_PROP
} CoreKind;

typedef struct Core Core;
struct Core
{
    CoreKind k;
    char *name;
    int level;
    Core **ch;
    size_t n;
};

static Core *core_new(Arena *a, CoreKind k)
{
    Core *c = (Core *) ar_alloc(a, sizeof(Core));
    c->k = k;
    return c;
}

static Core *core1(Arena *a, CoreKind k, Core *x)
{
    Core *c = core_new(a, k);
    c->ch = (Core **) ar_alloc(a, sizeof(Core *));
    c->ch[0] = x;
    c->n = 1;
    return c;
}

static Core *core2(Arena *a, CoreKind k, Core *x, Core *y)
{
    Core *c = core_new(a, k);
    c->ch = (Core **) ar_alloc(a, 2 * sizeof(Core *));
    c->ch[0] = x;
    c->ch[1] = y;
    c->n = 2;
    return c;
}

static Core *core3(Arena *a, CoreKind k, Core *x, Core *y, Core *z)
{
    Core *c = core_new(a, k);
    c->ch = (Core **) ar_alloc(a, 3 * sizeof(Core *));
    c->ch[0] = x;
    c->ch[1] = y;
    c->ch[2] = z;
    c->n = 3;
    return c;
}

static Core *core_binder(Arena *a, CoreKind k, const char *name, Core *dom, Core *body)
{
    Core *c = core_new(a, k);
    c->name = ar_str(a, name ? name : "_");
    c->ch = (Core **) ar_alloc(a, 2 * sizeof(Core *));
    c->ch[0] = dom;
    c->ch[1] = body;
    c->n = 2;
    return c;
}

typedef struct
{
    const char **names;
    size_t n;
    Arena *a;
} Comp;

static Core *compile(Comp *c, const Term *t)
{
    Arena *a = c->a;
    switch (t->kind)
    {
        case T_VAR:
        {
            for (size_t i = c->n; i-- > 0;)
            {
                if (strcmp(c->names[i], t->name) == 0)
                {
                    Core *x = core_new(a, K_IX);
                    x->level = (int) i;
                    return x;
                }
            }
            Core *x = core_new(a, K_FREE);
            x->name = ar_str(a, t->name);
            return x;
        }
        case T_SORT:
        {
            Core *x = core_new(a, K_SORT);
            x->level = t->level;
            return x;
        }
        case T_PI:
        case T_LAM:
        case T_SIGMA:
        {
            Core *dom = compile(c, t->args[0]);
            c->names[c->n++] = t->name;
            Core *body = compile(c, t->args[1]);
            c->n--;
            return core_binder(a, t->kind == T_PI ? K_PI : (t->kind == T_LAM ? K_LAM : K_SIGMA),
                               t->name, dom, body);
        }
        case T_APP:
            return core2(a, K_APP, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_PAIR:
            return core2(a, K_PAIR, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_FST:
            return core1(a, K_FST, compile(c, t->args[0]));
        case T_SND:
            return core1(a, K_SND, compile(c, t->args[0]));
        case T_EQ:
            return core3(a, K_EQ, compile(c, t->args[0]), compile(c, t->args[1]), compile(c, t->args[2]));
        case T_REFL:
            return core1(a, K_REFL, compile(c, t->args[0]));
        case T_J:
        {
            Core *x = core_new(a, K_J);
            x->ch = (Core **) ar_alloc(a, 5 * sizeof(Core *));
            x->n = 5;
            for (size_t i = 0; i < 5; i++) x->ch[i] = compile(c, t->args[i]);
            return x;
        }
        case T_NAT: return core_new(a, K_NAT);
        case T_ZERO: return core_new(a, K_ZERO);
        case T_SUCC: return core1(a, K_SUCC, compile(c, t->args[0]));
        case T_NATREC:
        {
            Core *x = core_new(a, K_NATREC);
            x->ch = (Core **) ar_alloc(a, 4 * sizeof(Core *));
            x->n = 4;
            for (size_t i = 0; i < 4; i++) x->ch[i] = compile(c, t->args[i]);
            return x;
        }
        case T_BOOL: return core_new(a, K_BOOL);
        case T_TRUE: return core_new(a, K_TRUE);
        case T_FALSE: return core_new(a, K_FALSE);
        case T_BOOLREC:
        {
            Core *x = core_new(a, K_BOOLREC);
            x->ch = (Core **) ar_alloc(a, 4 * sizeof(Core *));
            x->n = 4;
            for (size_t i = 0; i < 4; i++) x->ch[i] = compile(c, t->args[i]);
            return x;
        }
        case T_OR:
            return core2(a, K_OR, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_INL:
        case T_INR:
        {
            Core *x = core_new(a, t->kind == T_INL ? K_INL : K_INR);
            x->ch = (Core **) ar_alloc(a, 3 * sizeof(Core *));
            x->n = 3;
            for (size_t i = 0; i < 3; i++) x->ch[i] = compile(c, t->args[i]);
            return x;
        }
        case T_ORREC:
        {
            Core *x = core_new(a, K_ORREC);
            x->ch = (Core **) ar_alloc(a, 6 * sizeof(Core *));
            x->n = 6;
            for (size_t i = 0; i < 6; i++) x->ch[i] = compile(c, t->args[i]);
            return x;
        }
        case T_UNIT: return core_new(a, K_UNIT);
        case T_STAR: return core_new(a, K_STAR);
        case T_VOID: return core_new(a, K_VOID);
        case T_VOIDREC:
            return core2(a, K_VOIDREC, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_CARRIER: return core_new(a, K_CARRIER);
        case T_PATH:
            return core3(a, K_PATH, compile(c, t->args[0]), compile(c, t->args[1]),
                         compile(c, t->args[2]));
        case T_PLAM: return core1(a, K_PLAM, compile(c, t->args[0]));
        case T_PAPP:
            return core2(a, K_PAPP, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_UA:
            return core3(a, K_UA, compile(c, t->args[0]), compile(c, t->args[1]),
                         compile(c, t->args[2]));
        case T_TRANSPORT:
            return core2(a, K_TRANSPORT, compile(c, t->args[0]), compile(c, t->args[1]));
        case T_I0: return core_new(a, K_I0);
        case T_I1: return core_new(a, K_I1);
        case T_ATOM:
        {
            Core *x = core_new(a, K_ATOM);
            x->name = ar_str(a, t->name ? t->name : "");
            return x;
        }
        case T_PROP:
        {
            Core *x = core_new(a, K_PROP);
            x->name = ar_str(a, t->name ? t->name : "");
            return x;
        }
    }
    return core_new(a, K_VOID);
}

// ============================================================================
// Values
// ============================================================================

#define MAX_DEPTH 128

typedef struct Value Value;

typedef struct
{
    Value *v[MAX_DEPTH];
    size_t n;
} Env;

typedef struct
{
    Core *body;
    Env env;
} Closure;

typedef enum
{
    V_SORT = 0,
    V_PI,
    V_LAM,
    V_SIGMA,
    V_PAIR,
    V_FST,
    V_SND,
    V_NAT,
    V_ZERO,
    V_SUCC,
    V_NATREC,
    V_BOOL,
    V_TRUE,
    V_FALSE,
    V_BOOLREC,
    V_EQ,
    V_REFL,
    V_J,
    V_OR,
    V_INL,
    V_INR,
    V_ORREC,
    V_UNIT,
    V_STAR,
    V_VOID,
    V_VOIDREC,
    V_CARRIER,
    V_PATH,
    V_PLAM,
    V_PAPP,
    V_UA,
    V_TRANSPORT,
    V_I0,
    V_I1,
    V_ATOM,
    V_PROP,
    V_FREE,
    V_NEUTRAL
} VTag;

struct Value
{
    VTag tag;
    int level;      // sort level
    char *name;     // binder / atom / prop / free name
    Value *a, *b, *c;
    Value *d, *e;   // extra components for eliminators
    Closure clo;
    Core *head;     // neutral head (K_IX / K_FREE / K_ATOM / K_PROP)
    Value **spine;
    size_t nspine;
};

static Value *value_new(Arena *a, VTag tag)
{
    Value *v = (Value *) ar_alloc(a, sizeof(Value));
    v->tag = tag;
    return v;
}

static Value *v_sort(Arena *a, int level)
{
    Value *v = value_new(a, V_SORT);
    v->level = level;
    return v;
}

static Value *v_neutral(Arena *a, Core *head)
{
    Value *v = value_new(a, V_NEUTRAL);
    v->head = head;
    return v;
}

static Value *v_neutral_spine(Arena *a, Core *head, Value **spine, size_t n)
{
    Value *v = v_neutral(a, head);
    v->spine = (Value **) ar_alloc(a, n * sizeof(Value *));
    for (size_t i = 0; i < n; i++) v->spine[i] = spine[i];
    v->nspine = n;
    return v;
}

static Value *eval(Arena *a, Core *t, Env *env);

static Value *apply_val(Arena *a, Value *f, Value *arg)
{
    if (!f) return NULL;
    if (f->tag == V_LAM || f->tag == V_PI || f->tag == V_SIGMA)
    {
        Env e = f->clo.env;
        if (e.n >= MAX_DEPTH) return NULL;
        e.v[e.n++] = arg;
        return eval(a, f->clo.body, &e);
    }
    if (f->tag == V_NEUTRAL)
    {
        Value **sp = (Value **) ar_alloc(a, (f->nspine + 1) * sizeof(Value *));
        for (size_t i = 0; i < f->nspine; i++) sp[i] = f->spine[i];
        sp[f->nspine] = arg;
        return v_neutral_spine(a, f->head, sp, f->nspine + 1);
    }
    return NULL;
}

static Value *eval(Arena *a, Core *t, Env *env)
{
    switch (t->k)
    {
        case K_IX:
            if (t->level < 0 || (size_t) t->level >= env->n) return NULL;
            return env->v[t->level];
        case K_FREE:
        {
            Value *v = value_new(a, V_FREE);
            v->name = t->name;
            return v;
        }
        case K_ATOM:
        {
            Value *v = value_new(a, V_ATOM);
            v->name = t->name;
            return v;
        }
        case K_PROP:
        {
            Value *v = value_new(a, V_PROP);
            v->name = t->name;
            return v;
        }
        case K_SORT: return v_sort(a, t->level);
        case K_CARRIER: return value_new(a, V_CARRIER);
        case K_NAT: return value_new(a, V_NAT);
        case K_ZERO: return value_new(a, V_ZERO);
        case K_BOOL: return value_new(a, V_BOOL);
        case K_TRUE: return value_new(a, V_TRUE);
        case K_FALSE: return value_new(a, V_FALSE);
        case K_UNIT: return value_new(a, V_UNIT);
        case K_STAR: return value_new(a, V_STAR);
        case K_VOID: return value_new(a, V_VOID);
        case K_PI:
        case K_LAM:
        case K_SIGMA:
        {
            Value *v = value_new(a, t->k == K_PI ? V_PI : (t->k == K_LAM ? V_LAM : V_SIGMA));
            v->a = eval(a, t->ch[0], env);
            v->name = t->name;
            v->clo.body = t->ch[1];
            v->clo.env = *env;
            return v;
        }
        case K_APP:
        {
            Value *f = eval(a, t->ch[0], env);
            Value *x = eval(a, t->ch[1], env);
            return apply_val(a, f, x);
        }
        case K_PAIR:
        {
            Value *v = value_new(a, V_PAIR);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            return v;
        }
        case K_FST:
        {
            Value *p = eval(a, t->ch[0], env);
            if (p && p->tag == V_PAIR) return p->a;
            Value *v = value_new(a, V_FST);
            v->a = p;
            return v;
        }
        case K_SND:
        {
            Value *p = eval(a, t->ch[0], env);
            if (p && p->tag == V_PAIR) return p->b;
            Value *v = value_new(a, V_SND);
            v->a = p;
            return v;
        }
        case K_EQ:
        {
            Value *v = value_new(a, V_EQ);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            return v;
        }
        case K_REFL:
        {
            Value *v = value_new(a, V_REFL);
            v->a = eval(a, t->ch[0], env);
            return v;
        }
        case K_J:
        {
            Value *proof = eval(a, t->ch[4], env);
            if (proof && proof->tag == V_REFL) return eval(a, t->ch[1], env);
            Value *v = value_new(a, V_J);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            v->d = eval(a, t->ch[3], env);
            v->e = proof;
            return v;
        }
        case K_SUCC:
        {
            Value *v = value_new(a, V_SUCC);
            v->a = eval(a, t->ch[0], env);
            return v;
        }
        case K_NATREC:
        {
            Value *motive = eval(a, t->ch[0], env);
            Value *base = eval(a, t->ch[1], env);
            Value *step = eval(a, t->ch[2], env);
            Value *n = eval(a, t->ch[3], env);
            if (n && n->tag == V_ZERO) return base;
            if (n && n->tag == V_SUCC)
            {
                Value *rec = value_new(a, V_NATREC);
                rec->a = motive;
                rec->b = base;
                rec->c = step;
                rec->d = n->a;
                Value *r1 = apply_val(a, step, n->a);
                if (!r1) return rec;
                return apply_val(a, r1, rec);
            }
            Value *v = value_new(a, V_NATREC);
            v->a = motive;
            v->b = base;
            v->c = step;
            v->d = n;
            return v;
        }
        case K_BOOLREC:
        {
            Value *motive = eval(a, t->ch[0], env);
            Value *ift = eval(a, t->ch[1], env);
            Value *iff = eval(a, t->ch[2], env);
            Value *b = eval(a, t->ch[3], env);
            if (b && b->tag == V_TRUE) return ift;
            if (b && b->tag == V_FALSE) return iff;
            Value *v = value_new(a, V_BOOLREC);
            v->a = motive;
            v->b = ift;
            v->c = iff;
            v->d = b;
            return v;
        }
        case K_OR:
        {
            Value *v = value_new(a, V_OR);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            return v;
        }
        case K_INL:
        {
            Value *v = value_new(a, V_INL);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            return v;
        }
        case K_INR:
        {
            Value *v = value_new(a, V_INR);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            return v;
        }
        case K_ORREC:
        {
            Value *motive = eval(a, t->ch[2], env);
            Value *cl = eval(a, t->ch[3], env);
            Value *cr = eval(a, t->ch[4], env);
            Value *p = eval(a, t->ch[5], env);
            if (p && p->tag == V_INL) return apply_val(a, cl, p->c);
            if (p && p->tag == V_INR) return apply_val(a, cr, p->c);
            Value *res = value_new(a, V_ORREC);
            res->a = eval(a, t->ch[0], env);
            res->b = eval(a, t->ch[1], env);
            res->c = motive;
            res->d = cl;
            res->e = cr;
            /* stuck scrutinee is carried in the one-element spine */
            res->spine = (Value **) ar_alloc(a, sizeof(Value *));
            res->spine[0] = p;
            res->nspine = 1;
            return res;
        }
        case K_VOIDREC:
        {
            Value *v = value_new(a, V_VOIDREC);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            return v;
        }
        case K_PATH:
        {
            Value *v = value_new(a, V_PATH);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            return v;
        }
        case K_PLAM:
        {
            Value *v = value_new(a, V_PLAM);
            v->a = eval(a, t->ch[0], env);
            return v;
        }
        case K_PAPP:
        {
            Value *p = eval(a, t->ch[0], env);
            Value *d = eval(a, t->ch[1], env);
            // Constant paths: the path lambda does not depend on the dimension.
            if (p && p->tag == V_PLAM) return p->a;
            // A univalent path in a universe has its endpoints as dimensions.
            if (p && p->tag == V_UA)
            {
                if (d && d->tag == V_I0) return p->a;
                if (d && d->tag == V_I1) return p->b;
            }
            Value *v = value_new(a, V_PAPP);
            v->a = p;
            v->b = d;
            return v;
        }
        case K_UA:
        {
            Value *v = value_new(a, V_UA);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            v->c = eval(a, t->ch[2], env);
            return v;
        }
        case K_TRANSPORT:
        {
            Value *p = eval(a, t->ch[0], env);
            Value *x = eval(a, t->ch[1], env);
            // Transport along a constant path is the identity.
            if (p && p->tag == V_PLAM) return x;
            // The univalence computation rule:
            //   transport(ua(e), x)  ==  e.fst x
            if (p && p->tag == V_UA && p->c && p->c->tag == V_PAIR)
            {
                Value *fx = apply_val(a, p->c->a, x);
                if (fx) return fx;
            }
            Value *v = value_new(a, V_TRANSPORT);
            v->a = p;
            v->b = x;
            return v;
        }
        case K_I0: return value_new(a, V_I0);
        case K_I1: return value_new(a, V_I1);
    }
    return NULL;
}



// ============================================================================
// Reification (quote) and convertibility
// ============================================================================

static Core *core_sort(Arena *a, int level)
{
    Core *c = core_new(a, K_SORT);
    c->level = level;
    return c;
}

static Core *core_ix(Arena *a, int level)
{
    Core *c = core_new(a, K_IX);
    c->level = level;
    return c;
}

static Core *quote(Arena *a, int depth, Value *v)
{
    if (!v) return core_new(a, K_VOID);
    switch (v->tag)
    {
        case V_SORT: return core_sort(a, v->level);
        case V_CARRIER: return core_new(a, K_CARRIER);
        case V_NAT: return core_new(a, K_NAT);
        case V_ZERO: return core_new(a, K_ZERO);
        case V_BOOL: return core_new(a, K_BOOL);
        case V_TRUE: return core_new(a, K_TRUE);
        case V_FALSE: return core_new(a, K_FALSE);
        case V_UNIT: return core_new(a, K_UNIT);
        case V_STAR: return core_new(a, K_STAR);
        case V_VOID: return core_new(a, K_VOID);
        case V_ATOM:
        {
            Core *c = core_new(a, K_ATOM);
            c->name = v->name;
            return c;
        }
        case V_PROP:
        {
            Core *c = core_new(a, K_PROP);
            c->name = v->name;
            return c;
        }
        case V_FREE:
        {
            Core *c = core_new(a, K_FREE);
            c->name = v->name;
            return c;
        }
        case V_NEUTRAL:
        {
            Core *body = v->head;
            for (size_t i = 0; i < v->nspine; i++)
                body = core2(a, K_APP, body, quote(a, depth, v->spine[i]));
            return body;
        }
        case V_PI:
        case V_LAM:
        case V_SIGMA:
        {
            Value *var = v_neutral(a, core_ix(a, depth));
            Value *body = apply_val(a, v, var);
            CoreKind k = v->tag == V_PI ? K_PI : (v->tag == V_LAM ? K_LAM : K_SIGMA);
            return core_binder(a, k, v->name, quote(a, depth, v->a), quote(a, depth + 1, body));
        }
        case V_PAIR:
        {
            Core *c = core_new(a, K_PAIR);
            c->ch = (Core **) ar_alloc(a, 2 * sizeof(Core *));
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->n = 2;
            return c;
        }
        case V_FST:
            return core1(a, K_FST, quote(a, depth, v->a));
        case V_SND:
            return core1(a, K_SND, quote(a, depth, v->a));
        case V_SUCC:
            return core1(a, K_SUCC, quote(a, depth, v->a));
        case V_EQ:
        {
            Core *c = core_new(a, K_EQ);
            c->ch = (Core **) ar_alloc(a, 3 * sizeof(Core *));
            c->n = 3;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            return c;
        }
        case V_REFL:
            return core1(a, K_REFL, quote(a, depth, v->a));
        case V_J:
        {
            Core *c = core_new(a, K_J);
            c->ch = (Core **) ar_alloc(a, 5 * sizeof(Core *));
            c->n = 5;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            c->ch[3] = quote(a, depth, v->d);
            c->ch[4] = quote(a, depth, v->e);
            return c;
        }
        case V_NATREC:
        {
            Core *c = core_new(a, K_NATREC);
            c->ch = (Core **) ar_alloc(a, 4 * sizeof(Core *));
            c->n = 4;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            c->ch[3] = quote(a, depth, v->d);
            return c;
        }
        case V_BOOLREC:
        {
            Core *c = core_new(a, K_BOOLREC);
            c->ch = (Core **) ar_alloc(a, 4 * sizeof(Core *));
            c->n = 4;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            c->ch[3] = quote(a, depth, v->d);
            return c;
        }
        case V_OR:
            return core2(a, K_OR, quote(a, depth, v->a), quote(a, depth, v->b));
        case V_INL:
        case V_INR:
        {
            Core *c = core_new(a, v->tag == V_INL ? K_INL : K_INR);
            c->ch = (Core **) ar_alloc(a, 3 * sizeof(Core *));
            c->n = 3;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            return c;
        }
        case V_ORREC:
        {
            Core *c = core_new(a, K_ORREC);
            c->ch = (Core **) ar_alloc(a, 6 * sizeof(Core *));
            c->n = 6;
            c->ch[0] = quote(a, depth, v->a);
            c->ch[1] = quote(a, depth, v->b);
            c->ch[2] = quote(a, depth, v->c);
            c->ch[3] = quote(a, depth, v->d);
            c->ch[4] = quote(a, depth, v->e);
            c->ch[5] = v->nspine ? quote(a, depth, v->spine[0]) : core_new(a, K_VOID);
            return c;
        }
        case V_VOIDREC:
            return core2(a, K_VOIDREC, quote(a, depth, v->a), quote(a, depth, v->b));
        case V_PATH:
            return core3(a, K_PATH, quote(a, depth, v->a), quote(a, depth, v->b),
                         quote(a, depth, v->c));
        case V_PLAM:
            return core1(a, K_PLAM, quote(a, depth, v->a));
        case V_PAPP:
            return core2(a, K_PAPP, quote(a, depth, v->a), quote(a, depth, v->b));
        case V_UA:
            return core3(a, K_UA, quote(a, depth, v->a), quote(a, depth, v->b),
                         quote(a, depth, v->c));
        case V_TRANSPORT:
            return core2(a, K_TRANSPORT, quote(a, depth, v->a), quote(a, depth, v->b));
        case V_I0: return core_new(a, K_I0);
        case V_I1: return core_new(a, K_I1);
    }
    return core_new(a, K_VOID);
}

static bool conv(Arena *a, int depth, Value *x, Value *y)
{
    if (!x || !y) return x == y;
    if (x->tag != y->tag) return false;
    switch (x->tag)
    {
        case V_SORT: return x->level == y->level;
        case V_CARRIER:
        case V_NAT: case V_ZERO:
        case V_BOOL: case V_TRUE: case V_FALSE:
        case V_UNIT: case V_STAR: case V_VOID:
            return true;
        case V_ATOM:
        case V_PROP:
        case V_FREE:
            return x->name && y->name && strcmp(x->name, y->name) == 0;
        case V_NEUTRAL:
        {
            if (x->nspine != y->nspine) return false;
            if (x->head->k != y->head->k) return false;
            if (x->head->k == K_IX && x->head->level != y->head->level) return false;
            if ((x->head->k == K_FREE || x->head->k == K_ATOM || x->head->k == K_PROP) &&
                strcmp(x->head->name ? x->head->name : "", y->head->name ? y->head->name : "") != 0)
                return false;
            for (size_t i = 0; i < x->nspine; i++)
                if (!conv(a, depth, x->spine[i], y->spine[i])) return false;
            return true;
        }
        case V_PI:
        case V_LAM:
        case V_SIGMA:
        {
            if (!conv(a, depth, x->a, y->a)) return false;
            Value *var = v_neutral(a, core_ix(a, depth));
            Value *bx = apply_val(a, x, var);
            Value *by = apply_val(a, y, var);
            return conv(a, depth + 1, bx, by);
        }
        case V_PAIR:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b);
        case V_FST:
        case V_SND:
        case V_SUCC:
            return conv(a, depth, x->a, y->a);
        case V_EQ:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c);
        case V_REFL:
            return conv(a, depth, x->a, y->a);
        case V_J:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c) && conv(a, depth, x->d, y->d) &&
                   conv(a, depth, x->e, y->e);
        case V_NATREC:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c) && conv(a, depth, x->d, y->d);
        case V_BOOLREC:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c) && conv(a, depth, x->d, y->d);
        case V_OR:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b);
        case V_INL:
        case V_INR:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c);
        case V_ORREC:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c) && conv(a, depth, x->d, y->d) &&
                   conv(a, depth, x->e, y->e) &&
                   conv(a, depth, x->spine ? x->spine[0] : NULL, y->spine ? y->spine[0] : NULL);
        case V_VOIDREC:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b);
        case V_PATH:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c);
        case V_PLAM:
            return conv(a, depth, x->a, y->a);
        case V_PAPP:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b);
        case V_UA:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b) &&
                   conv(a, depth, x->c, y->c);
        case V_TRANSPORT:
            return conv(a, depth, x->a, y->a) && conv(a, depth, x->b, y->b);
        case V_I0:
        case V_I1:
            return true;
    }
    return false;
}

// ============================================================================
// Bidirectional type checker
// ============================================================================

typedef struct
{
    const char *names[MAX_DEPTH];
    Value *types[MAX_DEPTH];
    size_t len;
} Ctx;

static Value *infer(Arena *a, Ctx *ctx, Env *env, Core *t, char **err);
static bool check(Arena *a, Ctx *ctx, Env *env, Core *t, Value *expected, char **err);

static Value *push_binder2(Arena *a, Ctx *ctx, Env *env, const char *name, Value *type)
{
    size_t lvl = ctx->len;
    if (lvl >= MAX_DEPTH) return NULL;
    ctx->names[lvl] = name;
    ctx->types[lvl] = type;
    ctx->len = lvl + 1;
    Value *var = v_neutral(a, core_ix(a, (int) lvl));
    env->v[lvl] = var;
    env->n = lvl + 1;
    return var;
}

static void pop_binder(Ctx *ctx, Env *env)
{
    if (ctx->len > 0) ctx->len--;
    env->n = ctx->len;
}

static bool is_sort(Value *v) { return v && v->tag == V_SORT; }

static Value *infer(Arena *a, Ctx *ctx, Env *env, Core *t, char **err)
{
    if (!t) { seterr(err, "null term"); return NULL; }

    switch (t->k)
    {
        case K_SORT:
            return v_sort(a, t->level + 1);

        case K_IX:
            if (t->level < 0 || (size_t) t->level >= ctx->len)
            {
                seterr(err, "unbound de Bruijn level %d", t->level);
                return NULL;
            }
            return ctx->types[t->level];

        case K_FREE:
            seterr(err, "unbound variable '%s'", t->name ? t->name : "?");
            return NULL;

        case K_ATOM:
            return value_new(a, V_CARRIER);

        case K_PROP:
        case K_CARRIER:
        case K_NAT:
        case K_BOOL:
        case K_UNIT:
        case K_VOID:
            return v_sort(a, 0);

        case K_ZERO:
        {
            Value *nat = value_new(a, V_NAT);
            return nat;
        }

        case K_TRUE:
        case K_FALSE:
            return value_new(a, V_BOOL);

        case K_STAR:
            return value_new(a, V_UNIT);

        case K_SUCC:
        {
            Value *nat = value_new(a, V_NAT);
            if (!check(a, ctx, env, t->ch[0], nat, err)) return NULL;
            return value_new(a, V_NAT);
        }

        case K_PI:
        case K_SIGMA:
        {
            Value *td = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(td)) { seterr(err, "domain is not a type"); return NULL; }
            int level = td->level;
            Value *dom = eval(a, t->ch[0], env);
            if (!push_binder2(a, ctx, env, t->name, dom)) { seterr(err, "context too deep"); return NULL; }
            Value *tb = infer(a, ctx, env, t->ch[1], err);
            pop_binder(ctx, env);
            if (!is_sort(tb)) { seterr(err, "codomain is not a type"); return NULL; }
            return v_sort(a, tb->level > level ? tb->level : level);
        }

        case K_LAM:
            seterr(err, "cannot infer a lambda type; check it against an expected type");
            return NULL;

        case K_APP:
        {
            Value *tf = infer(a, ctx, env, t->ch[0], err);
            if (!tf) return NULL;
            if (tf->tag != V_PI)
            {
                seterr(err, "application of a term whose type is not a function");
                return NULL;
            }
            if (!check(a, ctx, env, t->ch[1], tf->a, err)) return NULL;
            Value *arg = eval(a, t->ch[1], env);
            Value *res = apply_val(a, tf, arg);
            if (!res)
            {
                seterr(err, "cannot evaluate function body");
                return NULL;
            }
            return res;
        }

        case K_PAIR:
            seterr(err, "cannot infer a pair type; check it against an expected Sigma type");
            return NULL;

        case K_FST:
        {
            Value *tp = infer(a, ctx, env, t->ch[0], err);
            if (!tp) return NULL;
            if (tp->tag != V_SIGMA)
            {
                seterr(err, "fst applied to a term that is not a pair");
                return NULL;
            }
            return tp->a;
        }

        case K_SND:
        {
            Value *tp = infer(a, ctx, env, t->ch[0], err);
            if (!tp) return NULL;
            if (tp->tag != V_SIGMA)
            {
                seterr(err, "snd applied to a term that is not a pair");
                return NULL;
            }
            Value *pv = eval(a, t->ch[0], env);
            if (!pv || pv->tag != V_PAIR)
            {
                seterr(err, "cannot reduce the pair whose second component is projected");
                return NULL;
            }
            Value *res = apply_val(a, tp, pv->a);
            if (!res) { seterr(err, "bad Sigma codomain"); return NULL; }
            return res;
        }

        case K_EQ:
        {
            Value *tt = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(tt)) { seterr(err, "equality type is not a type"); return NULL; }
            Value *ty = eval(a, t->ch[0], env);
            if (!check(a, ctx, env, t->ch[1], ty, err)) return NULL;
            if (!check(a, ctx, env, t->ch[2], ty, err)) return NULL;
            return v_sort(a, 0);
        }

        case K_REFL:
            seterr(err, "cannot infer the type of refl; check it against an expected equality");
            return NULL;

        case K_J:
        {
            Value *A = infer(a, ctx, env, t->ch[2], err);
            if (!A) return NULL;
            Core *Acore = quote(a, (int) ctx->len, A);
            Core *xvar = core_ix(a, (int) ctx->len);
            Core *eqTy = core3(a, K_EQ, Acore, t->ch[2], xvar);
            Core *inner = core_binder(a, K_PI, "e", eqTy, core_sort(a, 0));
            Core *motiveTy = core_binder(a, K_PI, "x", Acore, inner);
            Value *mtv = eval(a, motiveTy, env);
            if (!check(a, ctx, env, t->ch[0], mtv, err)) return NULL;

            Core *baseTy = core2(a, K_APP, core2(a, K_APP, t->ch[0], t->ch[2]),
                                 core1(a, K_REFL, t->ch[2]));
            if (!check(a, ctx, env, t->ch[1], eval(a, baseTy, env), err)) return NULL;

            // The proof must inhabit Eq(A, lhs, rhs); checking (rather than
            // inferring) lets refl be used directly.
            Core *proofTy = core3(a, K_EQ, Acore, t->ch[2], t->ch[3]);
            if (!check(a, ctx, env, t->ch[4], eval(a, proofTy, env), err)) return NULL;
            Core *resTy = core2(a, K_APP, core2(a, K_APP, t->ch[0], t->ch[3]), t->ch[4]);
            return eval(a, resTy, env);
        }

        case K_NATREC:
        {
            Value *nat = value_new(a, V_NAT);
            if (!check(a, ctx, env, t->ch[3], nat, err)) return NULL;
            Core *motiveTy = core_binder(a, K_PI, "_", core_new(a, K_NAT), core_sort(a, 0));
            if (!check(a, ctx, env, t->ch[0], eval(a, motiveTy, env), err)) return NULL;
            Core *baseTy = core2(a, K_APP, t->ch[0], core_new(a, K_ZERO));
            if (!check(a, ctx, env, t->ch[1], eval(a, baseTy, env), err)) return NULL;
            Core *kvar = core_ix(a, (int) ctx->len);
            Core *inner = core2(a, K_APP, t->ch[0], core1(a, K_SUCC, kvar));
            Core *pTy = core2(a, K_APP, t->ch[0], kvar);
            Core *stepTy = core_binder(a, K_PI, "k", core_new(a, K_NAT),
                                       core_binder(a, K_PI, "_", pTy, inner));
            if (!check(a, ctx, env, t->ch[2], eval(a, stepTy, env), err)) return NULL;
            Core *resTy = core2(a, K_APP, t->ch[0], t->ch[3]);
            return eval(a, resTy, env);
        }

        case K_BOOLREC:
        {
            Value *b = value_new(a, V_BOOL);
            if (!check(a, ctx, env, t->ch[3], b, err)) return NULL;
            Core *motiveTy = core_binder(a, K_PI, "_", core_new(a, K_BOOL), core_sort(a, 0));
            if (!check(a, ctx, env, t->ch[0], eval(a, motiveTy, env), err)) return NULL;
            Core *tTy = core2(a, K_APP, t->ch[0], core_new(a, K_TRUE));
            if (!check(a, ctx, env, t->ch[1], eval(a, tTy, env), err)) return NULL;
            Core *fTy = core2(a, K_APP, t->ch[0], core_new(a, K_FALSE));
            if (!check(a, ctx, env, t->ch[2], eval(a, fTy, env), err)) return NULL;
            Core *resTy = core2(a, K_APP, t->ch[0], t->ch[3]);
            return eval(a, resTy, env);
        }

        case K_OR:
        {
            Value *ta = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(ta)) { seterr(err, "left disjunct is not a proposition"); return NULL; }
            Value *tb = infer(a, ctx, env, t->ch[1], err);
            if (!is_sort(tb)) { seterr(err, "right disjunct is not a proposition"); return NULL; }
            return v_sort(a, 0);
        }

        case K_INL:
        case K_INR:
        {
            Value *ta = infer(a, ctx, env, t->ch[0], err);
            Value *tb = infer(a, ctx, env, t->ch[1], err);
            if (!is_sort(ta) || !is_sort(tb)) { seterr(err, "disjunction of non-propositions"); return NULL; }
            Value *payload = eval(a, t->ch[0], env);
            if (!check(a, ctx, env, t->ch[2], payload, err)) return NULL;
            Value *v = value_new(a, V_OR);
            v->a = eval(a, t->ch[0], env);
            v->b = eval(a, t->ch[1], env);
            return v;
        }

        case K_ORREC:
        {
            Value *ta = infer(a, ctx, env, t->ch[0], err);
            Value *tb = infer(a, ctx, env, t->ch[1], err);
            if (!is_sort(ta) || !is_sort(tb)) { seterr(err, "orrec over non-propositions"); return NULL; }
            Core *orTy = core2(a, K_OR, t->ch[0], t->ch[1]);
            Value *orVal = eval(a, orTy, env);
            Core *motiveTy = core_binder(a, K_PI, "_", orTy, core_sort(a, 0));
            if (!check(a, ctx, env, t->ch[2], eval(a, motiveTy, env), err)) return NULL;

            Core *x = core_ix(a, (int) ctx->len);
            Core *inl = core3(a, K_INL, t->ch[0], t->ch[1], x);
            Core *clTy = core_binder(a, K_PI, "x", t->ch[0],
                                     core2(a, K_APP, t->ch[2], inl));
            if (!check(a, ctx, env, t->ch[3], eval(a, clTy, env), err)) return NULL;

            Core *y = core_ix(a, (int) ctx->len);
            Core *inr = core3(a, K_INR, t->ch[0], t->ch[1], y);
            Core *crTy = core_binder(a, K_PI, "y", t->ch[1],
                                     core2(a, K_APP, t->ch[2], inr));
            if (!check(a, ctx, env, t->ch[4], eval(a, crTy, env), err)) return NULL;

            if (!check(a, ctx, env, t->ch[5], orVal, err)) return NULL;
            Core *resTy = core2(a, K_APP, t->ch[2], t->ch[5]);
            return eval(a, resTy, env);
        }

        case K_VOIDREC:
        {
            Value *m = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(m)) { seterr(err, "absurd elimination motive is not a type"); return NULL; }
            Value *voidv = value_new(a, V_VOID);
            if (!check(a, ctx, env, t->ch[1], voidv, err)) return NULL;
            return eval(a, t->ch[0], env);
        }

        case K_PATH:
        {
            Value *ta = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(ta)) { seterr(err, "path type is not a type"); return NULL; }
            Value *ty = eval(a, t->ch[0], env);
            if (!check(a, ctx, env, t->ch[1], ty, err)) return NULL;
            if (!check(a, ctx, env, t->ch[2], ty, err)) return NULL;
            return v_sort(a, ta->level);
        }

        case K_PLAM:
            seterr(err, "cannot infer a path lambda; check it against a path type");
            return NULL;

        case K_PAPP:
        {
            Value *tp = infer(a, ctx, env, t->ch[0], err);
            if (!tp) return NULL;
            if (tp->tag != V_PATH)
            {
                seterr(err, "path application applied to a term that is not a path");
                return NULL;
            }
            // Dimension arguments are not typed terms in this fragment.
            return tp->a;
        }

        case K_UA:
        {
            Value *ta = infer(a, ctx, env, t->ch[0], err);
            if (!is_sort(ta)) { seterr(err, "left endpoint of a type path is not a type"); return NULL; }
            Value *tb = infer(a, ctx, env, t->ch[1], err);
            if (!is_sort(tb)) { seterr(err, "right endpoint of a type path is not a type"); return NULL; }
            if (ta->level != tb->level)
            {
                seterr(err, "endpoints of a type path must inhabit the same universe");
                return NULL;
            }
            Value *va = eval(a, t->ch[0], env);
            Value *vb = eval(a, t->ch[1], env);
            Core *ca = quote(a, (int) ctx->len, va);
            Core *cb = quote(a, (int) ctx->len, vb);
            Core *pi_ab = core_binder(a, K_PI, "_", ca, cb);
            Core *pi_ba = core_binder(a, K_PI, "_", cb, ca);
            Core *inner = core_binder(a, K_SIGMA, "g", pi_ba, core_new(a, K_UNIT));
            Core *equiv = core_binder(a, K_SIGMA, "f", pi_ab, inner);
            Value *expected = eval(a, equiv, env);
            if (!check(a, ctx, env, t->ch[2], expected, err)) return NULL;
            Value *v = value_new(a, V_PATH);
            v->a = v_sort(a, ta->level);
            v->b = va;
            v->c = vb;
            return v;
        }

        case K_TRANSPORT:
        {
            // Transport along a constant path is the identity at the path's type.
            if (t->ch[0]->k == K_PLAM)
            {
                Value *body_ty = infer(a, ctx, env, t->ch[0]->ch[0], err);
                if (!body_ty || !is_sort(body_ty))
                {
                    seterr(err, "constant path body is not an element of a type");
                    return NULL;
                }
                Value *body = eval(a, t->ch[0]->ch[0], env);
                if (!check(a, ctx, env, t->ch[1], body, err)) return NULL;
                return body;
            }
            Value *tp = infer(a, ctx, env, t->ch[0], err);
            if (!tp) return NULL;
            if (tp->tag != V_PATH)
            {
                seterr(err, "transport requires a path");
                return NULL;
            }
            if (!tp->a || tp->a->tag != V_SORT)
            {
                seterr(err, "transport in this fragment requires a path in a universe");
                return NULL;
            }
            if (!check(a, ctx, env, t->ch[1], tp->b, err)) return NULL;
            return tp->c;
        }

        case K_I0:
        case K_I1:
            seterr(err, "interval endpoints are not typed terms");
            return NULL;
    }
    seterr(err, "unhandled term");
    return NULL;
}

static bool check(Arena *a, Ctx *ctx, Env *env, Core *t, Value *expected, char **err)
{
    if (!t || !expected) { seterr(err, "null term or type"); return false; }

    if (t->k == K_LAM)
    {
        if (expected->tag != V_PI)
        {
            seterr(err, "lambda checked against a non-function type");
            return false;
        }
        Value *var = push_binder2(a, ctx, env, t->name, expected->a);
        if (!var) { seterr(err, "context too deep"); return false; }
        Value *bodyTy = apply_val(a, expected, var);
        bool ok = bodyTy && check(a, ctx, env, t->ch[1], bodyTy, err);
        pop_binder(ctx, env);
        return ok;
    }

    if (t->k == K_PAIR)
    {
        if (expected->tag != V_SIGMA)
        {
            seterr(err, "pair checked against a non-Sigma type");
            return false;
        }
        if (!check(a, ctx, env, t->ch[0], expected->a, err)) return false;
        Value *first = eval(a, t->ch[0], env);
        Value *secondTy = apply_val(a, expected, first);
        if (!secondTy) { seterr(err, "bad Sigma codomain"); return false; }
        return check(a, ctx, env, t->ch[1], secondTy, err);
    }

    if (t->k == K_REFL)
    {
        if (expected->tag != V_EQ)
        {
            seterr(err, "refl checked against a non-equality type");
            return false;
        }
        if (!conv(a, (int) ctx->len, expected->b, expected->c))
        {
            seterr(err, "refl requires both sides of the equality to be convertible");
            return false;
        }
        return check(a, ctx, env, t->ch[0], expected->a, err);
    }

    if (t->k == K_PLAM)
    {
        if (expected->tag != V_PATH)
        {
            seterr(err, "path lambda checked against a non-path type");
            return false;
        }
        if (!check(a, ctx, env, t->ch[0], expected->a, err)) return false;
        Value *body = eval(a, t->ch[0], env);
        if (!conv(a, (int) ctx->len, body, expected->b) ||
            !conv(a, (int) ctx->len, body, expected->c))
        {
            seterr(err, "a constant path must have convertible endpoints");
            return false;
        }
        return true;
    }

    if (t->k == K_INL)
    {
        if (expected->tag != V_OR) { seterr(err, "inl checked against a non-disjunction"); return false; }
        return check(a, ctx, env, t->ch[2], expected->a, err);
    }

    if (t->k == K_INR)
    {
        if (expected->tag != V_OR) { seterr(err, "inr checked against a non-disjunction"); return false; }
        return check(a, ctx, env, t->ch[2], expected->b, err);
    }

    if (t->k == K_STAR)
    {
        if (expected->tag != V_UNIT) { seterr(err, "triv checked against a non-True type"); return false; }
        return true;
    }

    Value *actual = infer(a, ctx, env, t, err);
    if (!actual) return false;
    if (!conv(a, (int) ctx->len, actual, expected))
    {
        seterr(err, "type mismatch");
        return false;
    }
    return true;
}

// ============================================================================
// Core back to surface terms
// ============================================================================

typedef struct
{
    const char *names[MAX_DEPTH];
    size_t n;
} NameStack;

static Term *core_to_term(Core *c, NameStack *ns)
{
    if (!c) return term_var("?");
    switch (c->k)
    {
        case K_IX:
            return term_var((c->level >= 0 && (size_t) c->level < ns->n) ? ns->names[c->level] : "_");
        case K_FREE: return term_var(c->name ? c->name : "_");
        case K_SORT: return term_sort(c->level);
        case K_PI:
        case K_LAM:
        case K_SIGMA:
        {
            Term *dom = core_to_term(c->ch[0], ns);
            ns->names[ns->n++] = c->name ? c->name : "_";
            Term *body = core_to_term(c->ch[1], ns);
            ns->n--;
            if (c->k == K_PI) return term_pi(c->name, dom, body);
            if (c->k == K_LAM) return term_lam(c->name, dom, body);
            return term_sigma(c->name, dom, body);
        }
        case K_APP: return term_app(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_PAIR: return term_pair(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_FST: return term_fst(core_to_term(c->ch[0], ns));
        case K_SND: return term_snd(core_to_term(c->ch[0], ns));
        case K_EQ: return term_eq(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                                  core_to_term(c->ch[2], ns));
        case K_REFL: return term_refl(core_to_term(c->ch[0], ns));
        case K_J:
            return term_j(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                          core_to_term(c->ch[2], ns), core_to_term(c->ch[3], ns),
                          core_to_term(c->ch[4], ns));
        case K_NAT: return term_nat();
        case K_ZERO: return term_zero();
        case K_SUCC: return term_succ(core_to_term(c->ch[0], ns));
        case K_NATREC:
            return term_natrec(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                               core_to_term(c->ch[2], ns), core_to_term(c->ch[3], ns));
        case K_BOOL: return term_bool();
        case K_TRUE: return term_true();
        case K_FALSE: return term_false();
        case K_BOOLREC:
            return term_boolrec(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                                core_to_term(c->ch[2], ns), core_to_term(c->ch[3], ns));
        case K_OR: return prop_or(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_INL:
            return mk_inl(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                          core_to_term(c->ch[2], ns));
        case K_INR:
            return mk_inr(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                          core_to_term(c->ch[2], ns));
        case K_ORREC:
            return mk_orrec(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                            core_to_term(c->ch[2], ns), core_to_term(c->ch[3], ns),
                            core_to_term(c->ch[4], ns), core_to_term(c->ch[5], ns));
        case K_UNIT: return prop_true();
        case K_STAR: return mk_star();
        case K_VOID: return prop_false();
        case K_VOIDREC:
            return mk_voidrec(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_CARRIER: return mk_carrier();
        case K_PATH:
            return term_path(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                             core_to_term(c->ch[2], ns));
        case K_PLAM: return term_plam(core_to_term(c->ch[0], ns));
        case K_PAPP:
            return term_papp(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_UA:
            return term_ua(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns),
                           core_to_term(c->ch[2], ns));
        case K_TRANSPORT:
            return term_transport(core_to_term(c->ch[0], ns), core_to_term(c->ch[1], ns));
        case K_I0: return term_i0();
        case K_I1: return term_i1();
        case K_ATOM: return mk_atom(c->name);
        case K_PROP: return mk_prop_atom(c->name);
    }
    return term_var("?");
}

// ============================================================================
// Public kernel operations
// ============================================================================

struct Proof
{
    Term *statement;
    Term *proof;
    bool valid;
    char *error;
};

static Core *compile_surface(Arena *a, const Term *t)
{
    const char *names[MAX_DEPTH];
    Comp c = { names, 0, a };
    return compile(&c, t);
}

Term *kernel_normalize(const Term *t)
{
    if (!t) return NULL;
    Arena a = {0};
    Core *c = compile_surface(&a, t);
    Env env = {{0}, 0};
    Value *v = eval(&a, c, &env);
    Core *nf = quote(&a, 0, v);
    NameStack ns = {{0}, 0};
    Term *res = core_to_term(nf, &ns);
    arena_free(&a);
    return res;
}

bool kernel_defeq(const Term *a, const Term *b)
{
    if (!a || !b) return false;
    Arena ar = {0};
    Core *ca = compile_surface(&ar, a);
    Core *cb = compile_surface(&ar, b);
    Env env = {{0}, 0};
    Value *va = eval(&ar, ca, &env);
    Value *vb = eval(&ar, cb, &env);
    bool eq = conv(&ar, 0, va, vb);
    arena_free(&ar);
    return eq;
}

Term *kernel_infer(const Term *t, char **error)
{
    if (!t) { seterr(error, "null term"); return NULL; }
    Arena a = {0};
    Core *c = compile_surface(&a, t);
    Ctx ctx = {{0}, {0}, 0};
    Env env = {{0}, 0};
    char *err = NULL;
    Value *ty = infer(&a, &ctx, &env, c, &err);
    if (!ty)
    {
        seterr(error, "%s", err ? err : "type inference failed");
        free(err);
        arena_free(&a);
        return NULL;
    }
    Core *q = quote(&a, 0, ty);
    NameStack ns = {{0}, 0};
    Term *res = core_to_term(q, &ns);
    free(err);
    arena_free(&a);
    return res;
}

bool kernel_has_type(const Term *t, Term *expected, char **error)
{
    if (!t || !expected) { seterr(error, "null term"); return false; }
    Arena a = {0};
    Core *ct = compile_surface(&a, t);
    Core *ce = compile_surface(&a, expected);
    Ctx ctx = {{0}, {0}, 0};
    Env env = {{0}, 0};
    char *err = NULL;

    Value *et = infer(&a, &ctx, &env, ce, &err);
    if (!et || et->tag != V_SORT)
    {
        seterr(error, "expected type is not a type: %s", err ? err : "");
        free(err);
        arena_free(&a);
        return false;
    }
    Value *ty = eval(&a, ce, &env);
    bool ok = check(&a, &ctx, &env, ct, ty, &err);
    if (!ok) seterr(error, "%s", err ? err : "type mismatch");
    free(err);
    arena_free(&a);
    return ok;
}

Proof *proof_check(const Term *statement, const Term *proof, char **error)
{
    Proof *p = (Proof *) calloc(1, sizeof(Proof));
    p->statement = statement ? term_copy(statement) : NULL;
    p->proof = proof ? term_copy(proof) : NULL;
    p->valid = false;

    if (!statement || !proof)
    {
        p->error = strdup("missing statement or proof");
        seterr(error, "%s", p->error);
        return p;
    }

    Arena a = {0};
    Core *sc = compile_surface(&a, statement);
    Core *pc = compile_surface(&a, proof);
    Ctx ctx = {{0}, {0}, 0};
    Env env = {{0}, 0};
    char *err = NULL;

    Value *st = infer(&a, &ctx, &env, sc, &err);
    if (!st || st->tag != V_SORT)
    {
        p->error = strdup(err ? err : "statement is not a proposition");
        seterr(error, "%s", p->error);
        free(err);
        arena_free(&a);
        return p;
    }

    Value *prop = eval(&a, sc, &env);
    bool ok = check(&a, &ctx, &env, pc, prop, &err);
    if (!ok)
    {
        p->error = strdup(err ? err : "proof rejected");
        seterr(error, "%s", p->error);
        free(err);
        arena_free(&a);
        return p;
    }

    p->valid = true;
    free(err);
    arena_free(&a);
    return p;
}

bool proof_is_valid(const Proof *p) { return p && p->valid; }
Term *proof_statement(const Proof *p) { return p ? p->statement : NULL; }

char *proof_to_str(const Proof *p)
{
    if (!p) return strdup("(no proof)");
    char *st = p->statement ? term_to_str(p->statement) : strdup("?");
    size_t cap = strlen(st) + 256;
    char *out = (char *) malloc(cap);
    snprintf(out, cap, "%s\n  %s%s%s", st,
             p->valid ? "\xE2\x9C\x93 verified" : "\xE2\x9C\x97 rejected",
             p->valid ? "" : ": ", p->valid ? "" : (p->error ? p->error : "invalid"));
    free(st);
    return out;
}

void proof_free(Proof *p)
{
    if (!p) return;
    term_free(p->statement);
    term_free(p->proof);
    free(p->error);
    free(p);
}

// ============================================================================
// Symbolic bridge
// ============================================================================

static char *canon_atom(const Sym *s)
{
    Sym *simp = sym_simplify(s);
    char *str = sym_to_str(simp);
    sym_free(simp);
    return str;
}

Term *kernel_of_relation(const Sym *rel)
{
    if (rel && rel->kind == SYM_REL && strcmp(rel->name, "=") == 0)
    {
        char *l = canon_atom(sym_arg(rel, 0));
        char *r = canon_atom(sym_arg(rel, 1));
        Term *eq = term_eq(mk_carrier(), mk_atom(l), mk_atom(r));
        free(l);
        free(r);
        return eq;
    }
    char *str = rel ? sym_to_str(rel) : strdup("?");
    Term *p = mk_prop_atom(str);
    free(str);
    return p;
}

Term *kernel_of_sym_prop(const Sym *s)
{
    if (!s) return prop_true();
    if (s->kind == SYM_REL) return kernel_of_relation(s);
    if (s->kind == SYM_VAR) return mk_prop_atom(s->name);
    if (s->kind == SYM_FUNC)
    {
        const char *n = s->name;
        size_t a = s->nargs;
        if (strcmp(n, "and") == 0 && a == 2)
            return prop_and(kernel_of_sym_prop(s->args[0]), kernel_of_sym_prop(s->args[1]));
        if (strcmp(n, "or") == 0 && a == 2)
            return prop_or(kernel_of_sym_prop(s->args[0]), kernel_of_sym_prop(s->args[1]));
        if ((strcmp(n, "implies") == 0 || strcmp(n, "=>") == 0) && a == 2)
            return prop_implies(kernel_of_sym_prop(s->args[0]), kernel_of_sym_prop(s->args[1]));
        if (strcmp(n, "not") == 0 && a == 1)
            return prop_not(kernel_of_sym_prop(s->args[0]));
        if (strcmp(n, "iff") == 0 && a == 2)
            return prop_iff(kernel_of_sym_prop(s->args[0]), kernel_of_sym_prop(s->args[1]));
        if (strcmp(n, "true") == 0) return prop_true();
        if (strcmp(n, "false") == 0) return prop_false();
        if ((strcmp(n, "forall") == 0 || strcmp(n, "exists") == 0) && a == 2)
        {
            Term *dom = kernel_of_sym_prop(s->args[0]);
            Term *body = kernel_of_sym_prop(s->args[1]);
            if (strcmp(n, "forall") == 0) return prop_forall("x", dom, body);
            return prop_exists("x", dom, body);
        }
    }
    char *str = sym_to_str(s);
    Term *p = mk_prop_atom(str);
    free(str);
    return p;
}

Sym *kernel_to_sym(const Term *t)
{
    if (!t) return sym_var("?");
    switch (t->kind)
    {
        case T_VAR: return sym_var(t->name);
        case T_SORT: return sym_func1("Type", sym_int(t->level));
        case T_PI:
        {
            Sym *args[3] = { sym_var(t->name), kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]) };
            return sym_func("Pi", args, 3);
        }
        case T_LAM:
        {
            Sym *args[3] = { sym_var(t->name), kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]) };
            return sym_func("fun", args, 3);
        }
        case T_APP: return sym_func2("ap", kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]));
        case T_SIGMA:
        {
            Sym *args[3] = { sym_var(t->name), kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]) };
            return sym_func("Sigma", args, 3);
        }
        case T_PAIR: return sym_func2("pair", kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]));
        case T_FST: return sym_func1("fst", kernel_to_sym(t->args[0]));
        case T_SND: return sym_func1("snd", kernel_to_sym(t->args[0]));
        case T_EQ: return sym_rel("=", kernel_to_sym(t->args[1]), kernel_to_sym(t->args[2]));
        case T_REFL: return sym_func1("refl", kernel_to_sym(t->args[0]));
        case T_J: return sym_func("J", NULL, 0);
        case T_NAT: return sym_var("Nat");
        case T_ZERO: return sym_int(0);
        case T_SUCC: return sym_func1("S", kernel_to_sym(t->args[0]));
        case T_NATREC: return sym_func("natrec", NULL, 0);
        case T_BOOL: return sym_var("Bool");
        case T_TRUE: return sym_var("true");
        case T_FALSE: return sym_var("false");
        case T_BOOLREC: return sym_func("boolrec", NULL, 0);
        case T_OR: return sym_func2("or", kernel_to_sym(t->args[0]), kernel_to_sym(t->args[1]));
        case T_INL: return sym_func1("inl", kernel_to_sym(t->args[2]));
        case T_INR: return sym_func1("inr", kernel_to_sym(t->args[2]));
        case T_ORREC: return sym_func("orrec", NULL, 0);
        case T_UNIT: return sym_func("true", NULL, 0);
        case T_STAR: return sym_func("triv", NULL, 0);
        case T_VOID: return sym_func("false", NULL, 0);
        case T_VOIDREC: return sym_func1("absurd", kernel_to_sym(t->args[1]));
        case T_CARRIER: return sym_var("Num");
        case T_ATOM: return sym_var(t->name);
        case T_PROP: return sym_var(t->name);
    }
    return sym_var("?");
}

// ============================================================================
// Proof search (intuitionistic propositional sequent calculus)
// ============================================================================

typedef struct
{
    Term *term;    // proof term inhabiting `type`
    Term *type;
    bool spent;    // already decomposed / used by a left rule
} Hyp;

static bool core_eq(Core *a, Core *b)
{
    if (a == b) return true;
    if (!a || !b || a->k != b->k) return false;
    if (a->k == K_IX || a->k == K_SORT) return a->level == b->level;
    if (a->k == K_FREE || a->k == K_ATOM || a->k == K_PROP)
        return strcmp(a->name ? a->name : "", b->name ? b->name : "") == 0;
    if (a->n != b->n) return false;
    for (size_t i = 0; i < a->n; i++)
        if (!core_eq(a->ch[i], b->ch[i])) return false;
    return true;
}

static bool alpha_eq(const Term *a, const Term *b)
{
    if (a == b) return true;
    if (!a || !b) return false;
    Arena ar = {0};
    const char *names_a[MAX_DEPTH] = {0};
    const char *names_b[MAX_DEPTH] = {0};
    Comp ca = { names_a, 0, &ar };
    Comp cb = { names_b, 0, &ar };
    Core *x = compile(&ca, a);
    Core *y = compile(&cb, b);
    bool eq = core_eq(x, y);
    arena_free(&ar);
    return eq;
}

static bool non_dependent(const Term *t)
{
    if (!t) return false;
    if (t->kind != T_PI && t->kind != T_SIGMA) return true;
    return !term_uses_binder(t->args[1], t->name);
}

static bool is_and(const Term *t) { return t && t->kind == T_SIGMA && non_dependent(t); }
static bool is_arrow(const Term *t) { return t && t->kind == T_PI && non_dependent(t); }

static void fresh_name(const char *base, Hyp *hyps, size_t n, const Term *goal,
                       char *buf, size_t bufsz)
{
    char cand[128];
    snprintf(cand, sizeof(cand), "%s", (base && *base && strcmp(base, "_") != 0) ? base : "h");
    int attempt = 0;
    for (;;)
    {
        bool clash = term_uses_binder(goal, cand);
        for (size_t i = 0; i < n && !clash; i++)
            clash = term_uses_binder(hyps[i].term, cand) || term_uses_binder(hyps[i].type, cand);
        if (!clash) break;
        attempt++;
        snprintf(cand, sizeof(cand), "%s_%d", (base && *base && strcmp(base, "_") != 0) ? base : "h", attempt);
        if (attempt > 200) break;
    }
    snprintf(buf, bufsz, "%s", cand);
}

#define PROVE_MAX_HYPS 128

static Term *prove_rec(Hyp *hyps, size_t nhyps, Term *goal, int depth, int *budget);

// Case-split a disjunctive hypothesis.  Returns a proof of `goal` or NULL; on
// failure every term allocated for the attempt is released.
static Term *or_elim(Hyp *hyps, size_t nhyps, Term *goal, size_t idx, int depth, int *budget)
{
    Term *h = hyps[idx].type;
    if (!h || h->kind != T_OR || hyps[idx].spent) return NULL;
    if (nhyps + 1 >= PROVE_MAX_HYPS) return NULL;

    char xn[160], yn[160];
    fresh_name("x", hyps, nhyps, goal, xn, sizeof(xn));
    fresh_name("y", hyps, nhyps, goal, yn, sizeof(yn));

    Hyp n1[PROVE_MAX_HYPS], n2[PROVE_MAX_HYPS];
    for (size_t j = 0; j < nhyps; j++) { n1[j] = hyps[j]; n2[j] = hyps[j]; }
    n1[idx].spent = true;
    n2[idx].spent = true;

    Term *vx = term_var(xn);
    Term *vy = term_var(yn);
    n1[nhyps].term = vx;
    n1[nhyps].type = h->args[0];
    n1[nhyps].spent = false;
    n2[nhyps].term = vy;
    n2[nhyps].type = h->args[1];
    n2[nhyps].spent = false;

    Term *p1 = prove_rec(n1, nhyps + 1, goal, depth - 1, budget);
    if (!p1) { term_free(vx); term_free(vy); return NULL; }
    Term *p2 = prove_rec(n2, nhyps + 1, goal, depth - 1, budget);
    if (!p2) { term_free(vx); term_free(vy); term_free(p1); return NULL; }

    // Proofs copy hypothesis terms, so the two variable nodes are now free.
    term_free(vx);
    term_free(vy);

    Term *motive = term_lam("_", term_copy(h), term_copy(goal));
    Term *cl = term_lam(xn, term_copy(h->args[0]), p1);
    Term *cr = term_lam(yn, term_copy(h->args[1]), p2);
    return mk_orrec(term_copy(h->args[0]), term_copy(h->args[1]), motive, cl, cr,
                    term_copy(hyps[idx].term));
}

static Term *prove_rec(Hyp *hyps, size_t nhyps, Term *goal, int depth, int *budget)
{
    if (!goal || depth <= 0 || *budget <= 0) return NULL;
    (*budget)--;

    // 1. True
    if (goal->kind == T_UNIT) return mk_star();

    // 2. Equality: identical atoms are reflexively equal.
    if (goal->kind == T_EQ)
    {
        Term *l = goal->args[1], *r = goal->args[2];
        if (alpha_eq(l, r)) return term_refl(term_copy(l));
        if (l->kind == T_ATOM && r->kind == T_ATOM && l->name && r->name &&
            strcmp(l->name, r->name) == 0)
            return term_refl(term_copy(l));
        for (size_t i = 0; i < nhyps; i++)
            if (alpha_eq(hyps[i].type, goal)) return term_copy(hyps[i].term);
        return NULL;
    }

    // 3. Conjunction: prove both components.
    if (is_and(goal))
    {
        Term *a = prove_rec(hyps, nhyps, goal->args[0], depth - 1, budget);
        if (!a) return NULL;
        Term *b = prove_rec(hyps, nhyps, goal->args[1], depth - 1, budget);
        if (!b) { term_free(a); return NULL; }
        return term_pair(a, b);
    }

    // 4. Implication / universal: introduction.
    if (goal->kind == T_PI)
    {
        char name[160];
        fresh_name(goal->name, hyps, nhyps, goal, name, sizeof(name));
        if (nhyps + 1 >= PROVE_MAX_HYPS) return NULL;
        Hyp nh[PROVE_MAX_HYPS];
        for (size_t i = 0; i < nhyps; i++) nh[i] = hyps[i];
        Term *var = term_var(name);
        nh[nhyps].term = var;
        nh[nhyps].type = goal->args[0];
        nh[nhyps].spent = false;
        Term *body = prove_rec(nh, nhyps + 1, goal->args[1], depth - 1, budget);
        term_free(var); // the body holds copies only
        if (!body) return NULL;
        return term_lam(name, term_copy(goal->args[0]), body);
    }

    // 5. Disjunction: eliminate a disjunctive hypothesis first, then inject.
    if (goal->kind == T_OR)
    {
        for (size_t i = 0; i < nhyps; i++)
        {
            Term *r = or_elim(hyps, nhyps, goal, i, depth, budget);
            if (r) return r;
        }
        Term *a = prove_rec(hyps, nhyps, goal->args[0], depth - 1, budget);
        if (a) return mk_inl(term_copy(goal->args[0]), term_copy(goal->args[1]), a);
        Term *b = prove_rec(hyps, nhyps, goal->args[1], depth - 1, budget);
        if (b) return mk_inr(term_copy(goal->args[0]), term_copy(goal->args[1]), b);
        return NULL;
    }

    // 6. Atomic goal: use the hypotheses.
    for (size_t i = 0; i < nhyps; i++)
        if (alpha_eq(hyps[i].type, goal)) return term_copy(hyps[i].term);

    for (size_t i = 0; i < nhyps; i++)
    {
        Term *h = hyps[i].type;
        if (!h || hyps[i].spent) continue;

        // Conjunction elimination
        if (is_and(h))
        {
            if (nhyps + 2 >= PROVE_MAX_HYPS) continue;
            Hyp nh[PROVE_MAX_HYPS];
            for (size_t j = 0; j < nhyps; j++) nh[j] = hyps[j];
            Term *pf = term_fst(term_copy(hyps[i].term));
            Term *ps = term_snd(term_copy(hyps[i].term));
            nh[i].spent = true;
            nh[nhyps].term = pf;
            nh[nhyps].type = h->args[0];
            nh[nhyps].spent = false;
            nh[nhyps + 1].term = ps;
            nh[nhyps + 1].type = h->args[1];
            nh[nhyps + 1].spent = false;
            Term *r = prove_rec(nh, nhyps + 2, goal, depth - 1, budget);
            if (r) return r;
            term_free(pf);
            term_free(ps);
        }

        // Disjunction elimination (case split)
        if (h->kind == T_OR)
        {
            Term *r = or_elim(hyps, nhyps, goal, i, depth, budget);
            if (r) return r;
        }

        // Modus ponens on a non-dependent implication
        if (is_arrow(h))
        {
            Term *pa = prove_rec(hyps, nhyps, h->args[0], depth - 1, budget);
            if (!pa) continue;
            if (nhyps + 1 >= PROVE_MAX_HYPS) { term_free(pa); continue; }
            Hyp nh[PROVE_MAX_HYPS];
            for (size_t j = 0; j < nhyps; j++) nh[j] = hyps[j];
            Term *app = term_app(term_copy(hyps[i].term), pa);
            nh[i].spent = true;
            nh[nhyps].term = app;
            nh[nhyps].type = h->args[1];
            nh[nhyps].spent = false;
            Term *r = prove_rec(nh, nhyps + 1, goal, depth - 1, budget);
            if (r) return r;
            term_free(app);
        }

        // Ex falso
        if (h->kind == T_VOID) return mk_voidrec(term_copy(goal), term_copy(hyps[i].term));
    }

    return NULL;
}

Term *kernel_prove(const Term *goal, char **error)
{
    if (!goal) { seterr(error, "no goal"); return NULL; }
    Hyp hyps[PROVE_MAX_HYPS];
    int budget = 4000;
    Term *pf = prove_rec(hyps, 0, (Term *) goal, 24, &budget);
    if (!pf)
    {
        seterr(error, "no proof found within the search bounds");
        return NULL;
    }

    char *err = NULL;
    Proof *chk = proof_check(goal, pf, &err);
    if (!chk->valid)
    {
        seterr(error, "internal: candidate proof failed verification: %s", err ? err : "?");
        free(err);
        proof_free(chk);
        term_free(pf);
        return NULL;
    }
    proof_free(chk);
    free(err);
    return pf;
}

Term *kernel_prove_arithmetic(const Sym *lhs, const Sym *rhs, char **error)
{
    if (!lhs || !rhs) { seterr(error, "missing operands"); return NULL; }

    // The mathematical decision: exact polynomial/rational normalisation.
    bool math_equal = sym_equal(lhs, rhs);
    char *l = canon_atom(lhs);
    char *r = canon_atom(rhs);
    if (!math_equal)
    {
        seterr(error, "not equal: %s vs %s", l, r);
        free(l);
        free(r);
        return NULL;
    }
    if (strcmp(l, r) != 0)
    {
        // Mathematically equal, but not syntactically identical after
        // canonicalisation: the kernel can only certify atom identity here.
        seterr(error, "equal but not syntactically normalised: %s vs %s", l, r);
        free(l);
        free(r);
        return NULL;
    }

    Term *atom = mk_atom(l);
    Term *stmt = term_eq(mk_carrier(), term_copy(atom), term_copy(atom));
    Term *pf = term_refl(atom);
    char *err = NULL;
    Proof *chk = proof_check(stmt, pf, &err);
    term_free(stmt);
    if (!chk->valid)
    {
        seterr(error, "internal: arithmetic certificate failed verification: %s", err ? err : "?");
        free(err);
        proof_free(chk);
        term_free(pf);
        free(l);
        free(r);
        return NULL;
    }
    proof_free(chk);
    free(err);
    free(l);
    free(r);
    return pf;
}
