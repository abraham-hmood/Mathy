#include <vm/vm.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void stackInit(VMStack *s)
{
    s->capacity = 64;
    s->top = 0;
    s->items = (SymExpr **) malloc(sizeof(SymExpr *) * s->capacity);
}

static void stackFree(VMStack *s)
{
    if (s && s->items)
    {
        for (size_t i = 0; i < s->top; i++)
        {
            symFree(s->items[i]);
        }
        free(s->items);
    }
}

static void push(VMStack *s, SymExpr *val)
{
    if (s->top >= s->capacity)
    {
        s->capacity *= 2;
        s->items = (SymExpr **) realloc(s->items, sizeof(SymExpr *) * s->capacity);
    }
    s->items[s->top++] = val;
}

static SymExpr *pop(VMStack *s)
{
    if (s->top == 0)
    {
        fprintf(stderr, "VM Error: Stack underflow\n");
        return NULL;
    }
    return s->items[--s->top];
}

VM *newVM()
{
    VM *vm = (VM *) malloc(sizeof(VM));
    stackInit(&vm->stack);
    vm->env = newEnvironment();
    vm->eqs = newEquationList();
    return vm;
}

void freeVM(VM *vm)
{
    if (!vm) return;
    stackFree(&vm->stack);
    freeEnvironment(vm->env);
    freeEquationList(vm->eqs);
    free(vm);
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
                push(&vm->stack, symNum(val));
                break;
            }

            case OP_LOAD_VAR:
            {
                char *name = readString(bb->bytes, &ip);
                SymExpr *bound = getEnv(vm->env, name);
                if (bound)
                {
                    push(&vm->stack, symCopy(bound));
                }
                else
                {
                    // Undefined variable pushed as a symbolic variable
                    push(&vm->stack, symVar(name));
                }
                free(name);
                break;
            }

            case OP_STORE_VAR:
            {
                char *name = readString(bb->bytes, &ip);
                SymExpr *val = pop(&vm->stack);
                setEnv(vm->env, name, val);
                free(name);
                break;
            }

            case OP_ADD:
            case OP_SUB:
            case OP_MUL:
            case OP_DIV:
            case OP_MOD:
            case OP_POW:
            {
                SymExpr *b = pop(&vm->stack);
                SymExpr *a = pop(&vm->stack);
                SymType st;
                switch (op)
                {
                    case OP_ADD: st = SYM_ADD; break;
                    case OP_SUB: st = SYM_SUB; break;
                    case OP_MUL: st = SYM_MUL; break;
                    case OP_DIV: st = SYM_DIV; break;
                    case OP_MOD: st = SYM_MOD; break;
                    case OP_POW: st = SYM_POW; break;
                    default: st = SYM_ADD; break;
                }
                push(&vm->stack, symBinary(st, a, b));
                break;
            }

            case OP_NEG:
            {
                SymExpr *a = pop(&vm->stack);
                push(&vm->stack, symNeg(a));
                break;
            }

            case OP_EQUATE:
            {
                SymExpr *rhs = pop(&vm->stack);
                SymExpr *lhs = pop(&vm->stack);
                addEquation(vm->eqs, lhs, rhs);
                break;
            }

            case OP_DIFF:
            {
                char *var = readString(bb->bytes, &ip);
                SymExpr *expr = pop(&vm->stack);
                SymExpr *diffExpr = symDiff(expr, var);
                symFree(expr);
                push(&vm->stack, symSimplify(diffExpr));
                free(var);
                break;
            }

            case OP_INTEG:
            {
                char *var = readString(bb->bytes, &ip);
                SymExpr *expr = pop(&vm->stack);
                SymExpr *integExpr = symIntegrate(expr, var);
                symFree(expr);
                push(&vm->stack, symSimplify(integExpr));
                free(var);
                break;
            }

            case OP_SOLVE_ALL:
            {
                solveSystem(vm->env, vm->eqs);
                break;
            }

            case OP_PRINT_ENV:
            {
                printEnvironment(vm->env);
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
    if (!bb)
    {
        return false;
    }

    VM *vm = newVM();
    bool ok = runBytecode(vm, bb);

    freeVM(vm);
    freeByteBuffer(bb);
    return ok;
}

