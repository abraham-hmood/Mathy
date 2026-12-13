#define _GNU_SOURCE
#include <vm/vm.h>
#include <cas/cas.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// The Mathy virtual machine.  All values are exact symbolic expressions (Sym);
// doubles only appear through an explicit approx().
// ============================================================================

static void stackInit(VMStack *s)
{
    s->capacity = 64;
    s->top = 0;
    s->items = (Sym **) malloc(sizeof(Sym *) * s->capacity);
}

static void stackFree(VMStack *s)
{
    if (s && s->items)
    {
        for (size_t i = 0; i < s->top; i++) sym_free(s->items[i]);
        free(s->items);
    }
}

static void push(VMStack *s, Sym *val)
{
    if (!val) val = sym_func("nil", NULL, 0);
    if (s->top >= s->capacity)
    {
        s->capacity *= 2;
        s->items = (Sym **) realloc(s->items, sizeof(Sym *) * s->capacity);
    }
    s->items[s->top++] = val;
}

static Sym *pop(VMStack *s)
{
    if (s->top == 0)
    {
        fprintf(stderr, "VM Error: stack underflow\n");
        return NULL;
    }
    return s->items[--s->top];
}

static Sym *envGet(VM *vm, const char *name)
{
    for (size_t i = vm->nvars; i-- > 0;)
        if (strcmp(vm->vars[i].name, name) == 0) return vm->vars[i].value;
    return NULL;
}

static void envSet(VM *vm, const char *name, Sym *value)
{
    for (size_t i = vm->nvars; i-- > 0;)
    {
        if (strcmp(vm->vars[i].name, name) == 0)
        {
            sym_free(vm->vars[i].value);
            vm->vars[i].value = value;
            return;
        }
    }
    if (vm->nvars == vm->capvars)
    {
        vm->capvars = vm->capvars ? vm->capvars * 2 : 16;
        vm->vars = (VMBinding *) realloc(vm->vars, vm->capvars * sizeof(VMBinding));
    }
    vm->vars[vm->nvars].name = strdup(name);
    vm->vars[vm->nvars].value = value;
    vm->nvars++;
}

static void addEquation(VM *vm, Sym *lhs, Sym *rhs)
{
    if (vm->neqs == vm->capeqs)
    {
        vm->capeqs = vm->capeqs ? vm->capeqs * 2 : 8;
        vm->eqs = (Sym **) realloc(vm->eqs, vm->capeqs * sizeof(Sym *));
    }
    vm->eqs[vm->neqs++] = sym_rel("=", lhs, rhs);
}

VM *newVM()
{
    VM *vm = (VM *) calloc(1, sizeof(VM));
    stackInit(&vm->stack);
    return vm;
}

void freeVM(VM *vm)
{
    if (!vm) return;
    stackFree(&vm->stack);
    for (size_t i = 0; i < vm->nvars; i++)
    {
        free(vm->vars[i].name);
        sym_free(vm->vars[i].value);
    }
    free(vm->vars);
    for (size_t i = 0; i < vm->neqs; i++) sym_free(vm->eqs[i]);
    free(vm->eqs);
    free(vm);
}

Sym *vm_builtin_call(const char *name, Sym **args, size_t nargs, bool *handled);

static uint16_t readU16(const uint8_t *bytes, size_t *ip)
{
    uint16_t v = 0;
    memcpy(&v, bytes + *ip, sizeof(uint16_t));
    *ip += sizeof(uint16_t);
    return v;
}

static void collectVars(const Sym *s, char names[][64], size_t *n, size_t max)
{
    if (!s || *n >= max) return;
    if (s->kind == SYM_VAR)
    {
        for (size_t i = 0; i < *n; i++) if (strcmp(names[i], s->name) == 0) return;
        snprintf(names[*n], 64, "%s", s->name);
        (*n)++;
        return;
    }
    for (size_t i = 0; i < s->nargs; i++) collectVars(s->args[i], names, n, max);
}

bool runBytecode(VM *vm, const ByteBuffer *bb)
{
    if (!vm || !bb || !bb->bytes) return false;

    size_t ip = 0;
    while (ip < bb->size)
    {
        uint8_t op = readByte(bb->bytes, &ip);

        switch (op)
        {
            case OP_NOP:
                break;

            case OP_PUSH_NUM:
            {
                double val = readDouble(bb->bytes, &ip);
                push(&vm->stack, sym_num(ex_from_double(val)));
                break;
            }

            case OP_PUSH_EXACT:
            {
                char *text = readString(bb->bytes, &ip);
                Exact *e = ex_from_literal(text);
                if (!e) e = ex_from_str(text);
                push(&vm->stack, sym_num(e ? e : ex_zero()));
                free(text);
                break;
            }

            case OP_LOAD_VAR:
            {
                char *name = readString(bb->bytes, &ip);
                Sym *bound = envGet(vm, name);
                push(&vm->stack, bound ? sym_ref(bound) : sym_var(name));
                free(name);
                break;
            }

            case OP_STORE_VAR:
            {
                char *name = readString(bb->bytes, &ip);
                Sym *val = pop(&vm->stack);
                if (val)
                {
                    // Store values in simplified form, except for opaque
                    // objects (tensors, proofs) and collections.
                    if (val->kind != SYM_OBJ && val->kind != SYM_LIST && val->kind != SYM_MATRIX)
                        val = sym_simplify(val);
                    envSet(vm, name, val);
                }
                free(name);
                break;
            }

            case OP_ADD:
            case OP_SUB:
            case OP_MUL:
            case OP_DIV:
            case OP_POW:
            {
                Sym *b = pop(&vm->stack);
                Sym *a = pop(&vm->stack);
                Sym *r = NULL;
                switch (op)
                {
                    case OP_ADD: r = sym_add(a, b); break;
                    case OP_SUB: r = sym_sub(a, b); break;
                    case OP_MUL: r = sym_mul(a, b); break;
                    case OP_DIV:
                        if (sym_is_zero(b)) { sym_free(a); sym_free(b); r = sym_func("division_by_zero", NULL, 0); }
                        else r = sym_div(a, b);
                        break;
                    case OP_POW: r = sym_pow(a, b); break;
                    default: break;
                }
                push(&vm->stack, r);
                break;
            }

            case OP_MOD:
            {
                Sym *b = pop(&vm->stack);
                Sym *a = pop(&vm->stack);
                bool ok = false;
                int64_t ia = sym_to_i64(a, &ok);
                bool ok2 = false;
                int64_t ib = ok ? sym_to_i64(b, &ok2) : 0;
                sym_free(a);
                sym_free(b);
                push(&vm->stack, (ok && ok2 && ib != 0) ? sym_int(ia % ib)
                                                       : sym_func("mod", NULL, 0));
                break;
            }

            case OP_NEG:
            {
                Sym *a = pop(&vm->stack);
                push(&vm->stack, sym_neg(a));
                break;
            }

            case OP_EQUATE:
            {
                Sym *rhs = pop(&vm->stack);
                Sym *lhs = pop(&vm->stack);
                addEquation(vm, lhs, rhs);
                break;
            }

            case OP_DIFF:
            {
                char *var = readString(bb->bytes, &ip);
                Sym *expr = pop(&vm->stack);
                Sym *d = sym_diff(expr, var);
                sym_free(expr);
                push(&vm->stack, sym_simplify(d));
                free(var);
                break;
            }

            case OP_INTEG:
            {
                char *var = readString(bb->bytes, &ip);
                Sym *expr = pop(&vm->stack);
                char *notes = NULL;
                Sym *F = sym_integrate(expr, var, &notes);
                if (!F)
                {
                    if (notes) fprintf(stderr, "[integrate] %s\n", notes);
                    F = sym_func2("integral", expr, sym_var(var));
                }
                else sym_free(expr);
                free(notes);
                free(var);
                push(&vm->stack, F ? sym_simplify(F) : NULL);
                break;
            }

            case OP_MAKE_LIST:
            {
                uint16_t count = readU16(bb->bytes, &ip);
                if (vm->stack.top < count)
                {
                    fprintf(stderr, "VM Error: list underflow\n");
                    break;
                }
                Sym **items = (Sym **) malloc((count ? count : 1) * sizeof(Sym *));
                for (size_t i = count; i-- > 0;) items[i] = pop(&vm->stack);
                push(&vm->stack, sym_list(items, count));
                break;
            }

            case OP_CALL:
            {
                char *name = readString(bb->bytes, &ip);
                uint8_t argc = readByte(bb->bytes, &ip);
                Sym **args = (Sym **) malloc((argc ? argc : 1) * sizeof(Sym *));
                size_t got = 0;
                for (size_t i = argc; i-- > 0;) args[i] = pop(&vm->stack), got++;
                if (got < argc) fprintf(stderr, "VM Error: call underflow for %s\n", name);
                bool handled = false;
                Sym *r = vm_builtin_call(name, args, argc, &handled);
                if (!handled)
                {
                    // Unknown names build a symbolic application, so sin(x),
                    // exp(x), f(x) all stay symbolic.
                    r = sym_func(name, args, argc); // consumes the array
                }
                else
                {
                    for (size_t i = 0; i < argc; i++) sym_free(args[i]);
                    free(args);
                }
                push(&vm->stack, r);
                free(name);
                break;
            }

            case OP_MAKE_REL:
            {
                Sym *rhs = pop(&vm->stack);
                Sym *lhs = pop(&vm->stack);
                push(&vm->stack, sym_rel("=", lhs, rhs));
                break;
            }

            case OP_MAKE_REL_OP:
            {
                char *op = readString(bb->bytes, &ip);
                Sym *rhs = pop(&vm->stack);
                Sym *lhs = pop(&vm->stack);
                push(&vm->stack, sym_rel(op ? op : "=", lhs, rhs));
                if (op) free(op);
                break;
            }

            case OP_PRINT:
            {
                Sym *v = pop(&vm->stack);
                if (v)
                {
                    sym_println(v);
                    sym_free(v);
                }
                break;
            }

            case OP_POP:
            {
                Sym *v = pop(&vm->stack);
                sym_free(v);
                break;
            }

            case OP_SOLVE_ALL:
            {
                if (vm->neqs == 0) break;
                char names[32][64];
                size_t nv = 0;
                for (size_t i = 0; i < vm->neqs && nv < 32; i++)
                    collectVars(vm->eqs[i], names, &nv, 32);
                if (nv == 0) break;

                Sym **eqs = (Sym **) malloc(vm->neqs * sizeof(Sym *));
                for (size_t i = 0; i < vm->neqs; i++) eqs[i] = sym_ref(vm->eqs[i]);
                Sym *eqlist = sym_list(eqs, vm->neqs);

                Sym **vars = (Sym **) malloc(nv * sizeof(Sym *));
                for (size_t i = 0; i < nv; i++) vars[i] = sym_var(names[i]);
                Sym *varlist = sym_list(vars, nv);

                char *notes = NULL;
                Sym *sol = cas_solve(eqlist, varlist, &notes);
                printf("solutions: ");
                if (sol) sym_println(sol);
                else printf("(none)\n");
                if (notes) printf("  note: %s\n", notes);
                free(notes);
                if (sol) sym_free(sol);
                sym_free(eqlist);
                sym_free(varlist);
                break;
            }

            case OP_PRINT_ENV:
            {
                if (vm->nvars == 0) break;
                for (size_t i = 0; i < vm->nvars; i++)
                {
                    printf("%s = ", vm->vars[i].name);
                    sym_println(vm->vars[i].value);
                }
                break;
            }

            case OP_HALT:
                return true;

            default:
                fprintf(stderr, "VM Error: Unknown opcode 0x%02X at ip %zu\n", op, ip - 1);
                return false;
        }
    }

    return true;
}

bool runBinaryFile(const char *binaryFile)
{
    ByteBuffer *bb = loadBytecode(binaryFile);
    if (!bb) return false;

    VM *vm = newVM();
    bool ok = runBytecode(vm, bb);

    freeVM(vm);
    freeByteBuffer(bb);
    return ok;
}
