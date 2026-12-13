#define _GNU_SOURCE
#include <sym/lower.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef enum
{
    LOP_CONST = 0,
    LOP_VAR,
    LOP_ADD,
    LOP_SUB,
    LOP_MUL,
    LOP_DIV,
    LOP_NEG,
    LOP_POWK,   // stack, exponent in `k`
    LOP_POW,    // stack, stack
    LOP_CALL
} LOp;

typedef enum
{
    FN_SIN = 0, FN_COS, FN_TAN, FN_EXP, FN_LOG, FN_SQRT,
    FN_ASIN, FN_ACOS, FN_ATAN, FN_SINH, FN_COSH, FN_TANH,
    FN_ABS, FN_SIGN, FN_ERF, FN_ERFC, FN_UNKNOWN
} FnId;

typedef struct
{
    LOp op;
    double k;
    int idx;
    FnId fn;
} LIns;

struct Lowered
{
    LIns *code;
    size_t n, cap;
    size_t nvars;
};

static bool push_ins(Lowered *lo, LIns ins)
{
    if (lo->n == lo->cap)
    {
        lo->cap = lo->cap ? lo->cap * 2 : 32;
        LIns *c = (LIns *) realloc(lo->code, lo->cap * sizeof(LIns));
        if (!c) return false;
        lo->code = c;
    }
    lo->code[lo->n++] = ins;
    return true;
}

static int var_index(const char *const *vars, size_t n, const char *name)
{
    if (!name) return -1;
    for (size_t i = 0; i < n; i++)
        if (vars[i] && strcmp(vars[i], name) == 0) return (int) i;
    return -1;
}

static FnId fn_id(const char *name)
{
    if (!name) return FN_UNKNOWN;
    if (strcmp(name, "sin") == 0) return FN_SIN;
    if (strcmp(name, "cos") == 0) return FN_COS;
    if (strcmp(name, "tan") == 0) return FN_TAN;
    if (strcmp(name, "exp") == 0) return FN_EXP;
    if (strcmp(name, "log") == 0) return FN_LOG;
    if (strcmp(name, "sqrt") == 0) return FN_SQRT;
    if (strcmp(name, "asin") == 0) return FN_ASIN;
    if (strcmp(name, "acos") == 0) return FN_ACOS;
    if (strcmp(name, "atan") == 0) return FN_ATAN;
    if (strcmp(name, "sinh") == 0) return FN_SINH;
    if (strcmp(name, "cosh") == 0) return FN_COSH;
    if (strcmp(name, "tanh") == 0) return FN_TANH;
    if (strcmp(name, "abs") == 0) return FN_ABS;
    if (strcmp(name, "sign") == 0) return FN_SIGN;
    if (strcmp(name, "erf") == 0) return FN_ERF;
    return FN_UNKNOWN;
}

static bool emit(Lowered *lo, const Sym *e, const char *const *vars, size_t n);
static bool emit(Lowered *lo, const Sym *e, const char *const *vars, size_t n)
{
    if (!e) return false;

    switch (e->kind)
    {
        case SYM_NUM:
        {
            LIns ins = { LOP_CONST, ex_to_double(e->num), 0, FN_UNKNOWN };
            return push_ins(lo, ins);
        }

        case SYM_VAR:
        {
            int i = var_index(vars, n, e->name);
            if (i < 0) return false;
            LIns ins = { LOP_VAR, 0.0, i, FN_UNKNOWN };
            return push_ins(lo, ins);
        }

        case SYM_ADD:
            for (size_t i = 0; i < e->nargs; i++)
                if (!emit(lo, e->args[i], vars, n)) return false;
            for (size_t i = 1; i < e->nargs; i++)
            {
                LIns add = { LOP_ADD, 0.0, 0, FN_UNKNOWN };
                if (!push_ins(lo, add)) return false;
            }
            return true;

        case SYM_MUL:
            for (size_t i = 0; i < e->nargs; i++)
                if (!emit(lo, e->args[i], vars, n)) return false;
            for (size_t i = 1; i < e->nargs; i++)
            {
                LIns mul = { LOP_MUL, 0.0, 0, FN_UNKNOWN };
                if (!push_ins(lo, mul)) return false;
            }
            return true;

        case SYM_POW:
            if (e->nargs != 2) return false;
            if (!emit(lo, e->args[0], vars, n)) return false;
            if (e->args[1]->kind == SYM_NUM)
            {
                LIns pk = { LOP_POWK, ex_to_double(e->args[1]->num), 0, FN_UNKNOWN };
                return push_ins(lo, pk);
            }
            if (!emit(lo, e->args[1], vars, n)) return false;
            {
                LIns pw = { LOP_POW, 0.0, 0, FN_UNKNOWN };
                return push_ins(lo, pw);
            }

        case SYM_FUNC:
        {
            // pi and e are nullary constants.
            if (e->nargs == 0)
            {
                if (e->name && strcmp(e->name, "pi") == 0)
                {
                    LIns ins = { LOP_CONST, 3.14159265358979323846, 0, FN_UNKNOWN };
                    return push_ins(lo, ins);
                }
                return false;
            }
            if (e->nargs != 1) return false; // only unary functions are lowered
            FnId fn = fn_id(e->name);
            if (fn == FN_UNKNOWN) return false;
            if (!emit(lo, e->args[0], vars, n)) return false;
            LIns call = { LOP_CALL, 0.0, 0, fn };
            return push_ins(lo, call);
        }

        default:
            return false;
    }
}

Lowered *lower_compile(const Sym *expr, const char *const *vars, size_t nvars)
{
    Lowered *lo = (Lowered *) calloc(1, sizeof(Lowered));
    if (!lo) return NULL;
    lo->nvars = nvars;
    if (!expr || !emit(lo, expr, vars, nvars))
    {
        lower_free(lo);
        return NULL;
    }
    return lo;
}

static bool apply_fn(FnId fn, double x, double *out)
{
    switch (fn)
    {
        case FN_SIN: *out = sin(x); return true;
        case FN_COS: *out = cos(x); return true;
        case FN_TAN: *out = tan(x); return isfinite(*out);
        case FN_EXP: *out = exp(x); return isfinite(*out);
        case FN_LOG:
            if (!(x > 0.0)) return false;
            *out = log(x);
            return true;
        case FN_SQRT:
            if (x < 0.0) return false;
            *out = sqrt(x);
            return true;
        case FN_ASIN:
            if (x < -1.0 || x > 1.0) return false;
            *out = asin(x);
            return true;
        case FN_ACOS:
            if (x < -1.0 || x > 1.0) return false;
            *out = acos(x);
            return true;
        case FN_ATAN: *out = atan(x); return true;
        case FN_SINH: *out = sinh(x); return isfinite(*out);
        case FN_COSH: *out = cosh(x); return isfinite(*out);
        case FN_TANH: *out = tanh(x); return true;
        case FN_ABS: *out = fabs(x); return true;
        case FN_SIGN: *out = (x > 0) - (x < 0); return true;
        case FN_ERF: *out = erf(x); return true;
        default: return false;
    }
}

double lower_run(const Lowered *prog, const double *vals, bool *ok)
{
    if (ok) *ok = true;
    if (!prog || prog->n == 0) { if (ok) *ok = false; return NAN; }

    double *st = (double *) malloc(prog->n * sizeof(double));
    if (!st) { if (ok) *ok = false; return NAN; }
    size_t sp = 0;
    bool good = true;

    for (size_t i = 0; i < prog->n && good; i++)
    {
        const LIns *ins = &prog->code[i];
        switch (ins->op)
        {
            case LOP_CONST:
                st[sp++] = ins->k;
                break;
            case LOP_VAR:
                if ((size_t) ins->idx >= prog->nvars) { good = false; break; }
                st[sp++] = vals[ins->idx];
                break;
            case LOP_ADD:
                if (sp < 2) { good = false; break; }
                st[sp - 2] += st[sp - 1];
                sp--;
                break;
            case LOP_SUB:
                if (sp < 2) { good = false; break; }
                st[sp - 2] -= st[sp - 1];
                sp--;
                break;
            case LOP_MUL:
                if (sp < 2) { good = false; break; }
                st[sp - 2] *= st[sp - 1];
                sp--;
                break;
            case LOP_DIV:
                if (sp < 2) { good = false; break; }
                if (st[sp - 1] == 0.0) { good = false; break; }
                st[sp - 2] /= st[sp - 1];
                sp--;
                break;
            case LOP_NEG:
                if (sp < 1) { good = false; break; }
                st[sp - 1] = -st[sp - 1];
                break;
            case LOP_POWK:
                if (sp < 1) { good = false; break; }
                st[sp - 1] = pow(st[sp - 1], ins->k);
                if (!isfinite(st[sp - 1])) good = false;
                break;
            case LOP_POW:
                if (sp < 2) { good = false; break; }
                if (st[sp - 2] == 0.0 && st[sp - 1] < 0.0) { good = false; break; }
                st[sp - 2] = pow(st[sp - 2], st[sp - 1]);
                if (!isfinite(st[sp - 2])) good = false;
                sp--;
                break;
            case LOP_CALL:
                if (sp < 1) { good = false; break; }
                if (!apply_fn(ins->fn, st[sp - 1], &st[sp - 1])) good = false;
                break;
        }
    }

    double result = good ? st[sp - 1] : NAN;
    if (good && !isfinite(result)) good = false;
    free(st);
    if (ok) *ok = good;
    return good ? result : NAN;
}

void lower_free(Lowered *prog)
{
    if (!prog) return;
    free(prog->code);
    free(prog);
}

double lower_eval(const Sym *expr, const char *const *vars, const double *vals,
                  size_t nvars, bool *ok)
{
    Lowered *lo = lower_compile(expr, vars, nvars);
    if (!lo) { if (ok) *ok = false; return NAN; }
    double r = lower_run(lo, vals, ok);
    lower_free(lo);
    return r;
}
