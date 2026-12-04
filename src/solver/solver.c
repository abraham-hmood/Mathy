#include <solver/solver.h>
#include <data/types.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

SymExpr *symNum(double val)
{
    SymExpr *e = (SymExpr *) calloc(1, sizeof(SymExpr));
    e->type = SYM_NUM;
    e->numValue = val;
    return e;
}

SymExpr *symVar(const char *name)
{
    SymExpr *e = (SymExpr *) calloc(1, sizeof(SymExpr));
    e->type = SYM_VAR;
    e->varName = strdup(name ? (char *)name : "");
    return e;
}

SymExpr *symBinary(SymType type, SymExpr *left, SymExpr *right)
{
    SymExpr *e = (SymExpr *) calloc(1, sizeof(SymExpr));
    e->type = type;
    e->left = left;
    e->right = right;
    return symSimplify(e);
}

SymExpr *symNeg(SymExpr *expr)
{
    if (expr != NULL && expr->type == SYM_NUM)
    {
        expr->numValue = -expr->numValue;
        return expr;
    }
    SymExpr *e = (SymExpr *) calloc(1, sizeof(SymExpr));
    e->type = SYM_NEG;
    e->left = expr;
    return symSimplify(e);
}

SymExpr *symCopy(const SymExpr *expr)
{
    if (!expr) return NULL;
    SymExpr *c = (SymExpr *) calloc(1, sizeof(SymExpr));
    c->type = expr->type;
    c->numValue = expr->numValue;
    if (expr->varName)
    {
        c->varName = strdup(expr->varName);
    }
    c->left = symCopy(expr->left);
    c->right = symCopy(expr->right);
    return c;
}

void symFree(SymExpr *expr)
{
    if (!expr) return;
    if (expr->varName) free(expr->varName);
    symFree(expr->left);
    symFree(expr->right);
    free(expr);
}

bool symIsConstant(const SymExpr *expr)
{
    if (!expr) return false;
    return expr->type == SYM_NUM;
}

bool symContainsVar(const SymExpr *expr, const char *name)
{
    if (!expr || !name) return false;
    if (expr->type == SYM_VAR && strcmp(expr->varName, name) == 0) return true;
    return symContainsVar(expr->left, name) || symContainsVar(expr->right, name);
}

SymExpr *symSimplify(SymExpr *expr)
{
    if (!expr) return NULL;

    if (expr->type == SYM_NUM || expr->type == SYM_VAR)
    {
        return expr;
    }

    if (expr->type == SYM_NEG)
    {
        expr->left = symSimplify(expr->left);
        if (expr->left && expr->left->type == SYM_NUM)
        {
            double val = -expr->left->numValue;
            symFree(expr);
            return symNum(val);
        }
        return expr;
    }

    expr->left = symSimplify(expr->left);
    expr->right = symSimplify(expr->right);

    // Constant Folding: If both left and right are numeric
    if (expr->left && expr->right && expr->left->type == SYM_NUM && expr->right->type == SYM_NUM)
    {
        double a = expr->left->numValue;
        double b = expr->right->numValue;
        double result = 0.0;
        bool evaluated = true;

        switch (expr->type)
        {
            case SYM_ADD: result = a + b; break;
            case SYM_SUB: result = a - b; break;
            case SYM_MUL: result = a * b; break;
            case SYM_DIV:
                if (b != 0.0) result = a / b;
                else evaluated = false;
                break;
            case SYM_MOD:
                if ((long)b != 0) result = (double)((long)a % (long)b);
                else evaluated = false;
                break;
            case SYM_POW: result = pow(a, b); break;
            default: evaluated = false; break;
        }

        if (evaluated)
        {
            symFree(expr);
            return symNum(result);
        }
    }

    // Algebraic identity simplifications
    if (expr->type == SYM_ADD)
    {
        if (expr->left && expr->left->type == SYM_NUM && expr->left->numValue == 0.0)
        {
            SymExpr *r = expr->right;
            expr->right = NULL;
            symFree(expr);
            return r;
        }
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 0.0)
        {
            SymExpr *l = expr->left;
            expr->left = NULL;
            symFree(expr);
            return l;
        }
    }
    else if (expr->type == SYM_SUB)
    {
        if (expr->left && expr->left->type == SYM_NUM && expr->left->numValue == 0.0)
        {
            SymExpr *r = expr->right;
            expr->right = NULL;
            symFree(expr);
            return symNeg(r);
        }
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 0.0)
        {
            SymExpr *l = expr->left;
            expr->left = NULL;
            symFree(expr);
            return l;
        }
    }
    else if (expr->type == SYM_MUL)
    {
        if ((expr->left && expr->left->type == SYM_NUM && expr->left->numValue == 0.0) ||
            (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 0.0))
        {
            symFree(expr);
            return symNum(0.0);
        }
        if (expr->left && expr->left->type == SYM_NUM && expr->left->numValue == 1.0)
        {
            SymExpr *r = expr->right;
            expr->right = NULL;
            symFree(expr);
            return r;
        }
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 1.0)
        {
            SymExpr *l = expr->left;
            expr->left = NULL;
            symFree(expr);
            return l;
        }

        // Associative coefficient folding: a * (b * c) ==> (a * b) * c
        if (expr->left && expr->left->type == SYM_NUM &&
            expr->right && expr->right->type == SYM_MUL &&
            expr->right->left && expr->right->left->type == SYM_NUM)
        {
            double combined = expr->left->numValue * expr->right->left->numValue;
            SymExpr *rem = expr->right->right;
            expr->right->right = NULL;
            symFree(expr);
            return symBinary(SYM_MUL, symNum(combined), rem);
        }

        // Cross-term coefficient folding: (c * u) * (d * v) ==> (c * d) * (u * v)
        if (expr->left && expr->left->type == SYM_MUL &&
            expr->left->left && expr->left->left->type == SYM_NUM &&
            expr->right && expr->right->type == SYM_MUL &&
            expr->right->left && expr->right->left->type == SYM_NUM)
        {
            double combined = expr->left->left->numValue * expr->right->left->numValue;
            SymExpr *u = expr->left->right;
            SymExpr *v = expr->right->right;
            expr->left->right = NULL;
            expr->right->right = NULL;
            symFree(expr);
            SymExpr *uv = symBinary(SYM_MUL, u, v);
            if (combined == 1.0)
            {
                return uv;
            }
            return symBinary(SYM_MUL, symNum(combined), uv);
        }

        // Simplify c * (u / d) ==> (c / d) * u
        if (expr->left && expr->left->type == SYM_NUM &&
            expr->right && expr->right->type == SYM_DIV &&
            expr->right->right && expr->right->right->type == SYM_NUM && expr->right->right->numValue != 0.0)
        {
            double c = expr->left->numValue;
            double d = expr->right->right->numValue;
            SymExpr *u = expr->right->left;
            expr->right->left = NULL;
            symFree(expr);
            double ratio = c / d;
            if (ratio == 1.0)
            {
                return u;
            }
            return symBinary(SYM_MUL, symNum(ratio), u);
        }
    }
    else if (expr->type == SYM_DIV)
    {
        if (expr->left && expr->left->type == SYM_NUM && expr->left->numValue == 0.0)
        {
            symFree(expr);
            return symNum(0.0);
        }
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 1.0)
        {
            SymExpr *l = expr->left;
            expr->left = NULL;
            symFree(expr);
            return l;
        }

        // Simplify (c * u) / d ==> (c / d) * u
        if (expr->left && expr->left->type == SYM_MUL &&
            expr->left->left && expr->left->left->type == SYM_NUM &&
            expr->right && expr->right->type == SYM_NUM && expr->right->numValue != 0.0)
        {
            double c = expr->left->left->numValue;
            double d = expr->right->numValue;
            SymExpr *u = expr->left->right;
            expr->left->right = NULL;
            symFree(expr);
            double ratio = c / d;
            if (ratio == 1.0)
            {
                return u;
            }
            return symBinary(SYM_MUL, symNum(ratio), u);
        }
    }
    else if (expr->type == SYM_POW)
    {
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 0.0)
        {
            symFree(expr);
            return symNum(1.0);
        }
        if (expr->right && expr->right->type == SYM_NUM && expr->right->numValue == 1.0)
        {
            SymExpr *l = expr->left;
            expr->left = NULL;
            symFree(expr);
            return l;
        }
    }

    return expr;
}

// -------------------------------------------------------------
// Calculus: Symbolic Differentiation
// -------------------------------------------------------------

SymExpr *symDiff(const SymExpr *expr, const char *var)
{
    if (!expr) return symNum(0.0);

    switch (expr->type)
    {
        case SYM_NUM:
            return symNum(0.0);

        case SYM_VAR:
            if (strcmp(expr->varName, var) == 0)
            {
                return symNum(1.0);
            }
            return symNum(0.0);

        case SYM_NEG:
            return symNeg(symDiff(expr->left, var));

        case SYM_ADD:
            return symBinary(SYM_ADD, symDiff(expr->left, var), symDiff(expr->right, var));

        case SYM_SUB:
            return symBinary(SYM_SUB, symDiff(expr->left, var), symDiff(expr->right, var));

        case SYM_MUL:
            // Product rule: (u * v)' = u' * v + u * v'
            return symBinary(SYM_ADD,
                symBinary(SYM_MUL, symDiff(expr->left, var), symCopy(expr->right)),
                symBinary(SYM_MUL, symCopy(expr->left), symDiff(expr->right, var))
            );

        case SYM_DIV:
            // Quotient rule: (u / v)' = (u' * v - u * v') / (v ^ 2)
            return symBinary(SYM_DIV,
                symBinary(SYM_SUB,
                    symBinary(SYM_MUL, symDiff(expr->left, var), symCopy(expr->right)),
                    symBinary(SYM_MUL, symCopy(expr->left), symDiff(expr->right, var))
                ),
                symBinary(SYM_POW, symCopy(expr->right), symNum(2.0))
            );

        case SYM_POW:
            // Power / Chain rule: (u ^ n)' = n * u^(n - 1) * u' (when n is constant)
            if (expr->right && expr->right->type == SYM_NUM)
            {
                double n = expr->right->numValue;
                return symBinary(SYM_MUL,
                    symBinary(SYM_MUL,
                        symNum(n),
                        symBinary(SYM_POW, symCopy(expr->left), symNum(n - 1.0))
                    ),
                    symDiff(expr->left, var)
                );
            }
            return symNum(0.0);

        default:
            return symNum(0.0);
    }
}

// -------------------------------------------------------------
// Calculus: Symbolic Integration
// -------------------------------------------------------------

SymExpr *symIntegrate(const SymExpr *expr, const char *var)
{
    if (!expr) return symNum(0.0);

    switch (expr->type)
    {
        case SYM_NUM:
            // Integral of c dx = c * x
            return symBinary(SYM_MUL, symNum(expr->numValue), symVar(var));

        case SYM_VAR:
            if (strcmp(expr->varName, var) == 0)
            {
                // Integral of x dx = (x ^ 2) / 2
                return symBinary(SYM_DIV,
                    symBinary(SYM_POW, symVar(var), symNum(2.0)),
                    symNum(2.0)
                );
            }
            // Constant variable: Integral of y dx = y * x
            return symBinary(SYM_MUL, symVar(expr->varName), symVar(var));

        case SYM_NEG:
            return symNeg(symIntegrate(expr->left, var));

        case SYM_ADD:
            return symBinary(SYM_ADD, symIntegrate(expr->left, var), symIntegrate(expr->right, var));

        case SYM_SUB:
            return symBinary(SYM_SUB, symIntegrate(expr->left, var), symIntegrate(expr->right, var));

        case SYM_MUL:
            // If one factor is a constant: c * Integral(u dx)
            if (expr->left && expr->left->type == SYM_NUM)
            {
                return symBinary(SYM_MUL, symNum(expr->left->numValue), symIntegrate(expr->right, var));
            }
            if (expr->right && expr->right->type == SYM_NUM)
            {
                return symBinary(SYM_MUL, symNum(expr->right->numValue), symIntegrate(expr->left, var));
            }
            return symBinary(SYM_MUL, symCopy(expr), symVar(var));

        case SYM_POW:
            // Integral of x^n dx = x^(n + 1) / (n + 1)
            if (expr->left && expr->left->type == SYM_VAR && strcmp(expr->left->varName, var) == 0 &&
                expr->right && expr->right->type == SYM_NUM)
            {
                double n = expr->right->numValue;
                if (n != -1.0)
                {
                    return symBinary(SYM_DIV,
                        symBinary(SYM_POW, symVar(var), symNum(n + 1.0)),
                        symNum(n + 1.0)
                    );
                }
            }
            return symBinary(SYM_MUL, symCopy(expr), symVar(var));

        default:
            return symBinary(SYM_MUL, symCopy(expr), symVar(var));
    }
}

// -------------------------------------------------------------
// Environment (Symbol Table)
// -------------------------------------------------------------

Environment *newEnvironment()
{
    return (Environment *) calloc(1, sizeof(Environment));
}

void freeEnvironment(Environment *env)
{
    if (!env) return;
    EnvEntry *curr = env->head;
    while (curr)
    {
        EnvEntry *next = curr->next;
        free(curr->name);
        symFree(curr->value);
        free(curr);
        curr = next;
    }
    free(env);
}

void setEnv(Environment *env, const char *name, SymExpr *expr)
{
    if (!env || !name) return;
    EnvEntry *curr = env->head;
    while (curr)
    {
        if (strcmp(curr->name, name) == 0)
        {
            symFree(curr->value);
            curr->value = symSimplify(expr);
            return;
        }
        curr = curr->next;
    }

    EnvEntry *entry = (EnvEntry *) malloc(sizeof(EnvEntry));
    entry->name = strdup(name);
    entry->value = symSimplify(expr);
    entry->next = env->head;
    env->head = entry;
}

SymExpr *getEnv(Environment *env, const char *name)
{
    if (!env || !name) return NULL;
    EnvEntry *curr = env->head;
    while (curr)
    {
        if (strcmp(curr->name, name) == 0)
        {
            return curr->value;
        }
        curr = curr->next;
    }
    return NULL;
}

EquationList *newEquationList()
{
    EquationList *list = (EquationList *) malloc(sizeof(EquationList));
    list->capacity = 8;
    list->count = 0;
    list->items = (Equation *) malloc(sizeof(Equation) * list->capacity);
    return list;
}

void freeEquationList(EquationList *list)
{
    if (!list) return;
    for (size_t i = 0; i < list->count; i++)
    {
        symFree(list->items[i].lhs);
        symFree(list->items[i].rhs);
    }
    free(list->items);
    free(list);
}

void addEquation(EquationList *list, SymExpr *lhs, SymExpr *rhs)
{
    if (!list) return;
    if (list->count >= list->capacity)
    {
        list->capacity *= 2;
        list->items = (Equation *) realloc(list->items, sizeof(Equation) * list->capacity);
    }
    list->items[list->count].lhs = symSimplify(lhs);
    list->items[list->count].rhs = symSimplify(rhs);
    list->count++;
}

SymExpr *symSubstitute(const SymExpr *expr, Environment *env)
{
    if (!expr) return NULL;

    if (expr->type == SYM_VAR)
    {
        SymExpr *val = getEnv(env, expr->varName);
        if (val)
        {
            return symSubstitute(val, env);
        }
        return symVar(expr->varName);
    }

    if (expr->type == SYM_NUM)
    {
        return symNum(expr->numValue);
    }

    if (expr->type == SYM_NEG)
    {
        return symNeg(symSubstitute(expr->left, env));
    }

    SymExpr *newLeft = symSubstitute(expr->left, env);
    SymExpr *newRight = symSubstitute(expr->right, env);
    return symBinary(expr->type, newLeft, newRight);
}

// -------------------------------------------------------------
// Solver: Resolving Systems and Linear Equations
// -------------------------------------------------------------

void solveSystem(Environment *env, EquationList *eqs)
{
    if (!env) return;

    // Pass 1: Topological/Iterative substitution of environment variables
    bool changed = true;
    int maxIterations = 32;
    while (changed && maxIterations-- > 0)
    {
        changed = false;
        EnvEntry *curr = env->head;
        while (curr)
        {
            SymExpr *substituted = symSubstitute(curr->value, env);
            substituted = symSimplify(substituted);

            // If it simplified to something different, update
            if (substituted && (substituted->type != curr->value->type ||
                (substituted->type == SYM_NUM && curr->value->type == SYM_NUM && substituted->numValue != curr->value->numValue)))
            {
                symFree(curr->value);
                curr->value = substituted;
                changed = true;
            }
            else
            {
                symFree(substituted);
            }
            curr = curr->next;
        }
    }

    // Pass 2: General equation solving (e.g., A * x + B = C)
    if (eqs)
    {
        for (size_t i = 0; i < eqs->count; i++)
        {
            SymExpr *lhs = symSubstitute(eqs->items[i].lhs, env);
            SymExpr *rhs = symSubstitute(eqs->items[i].rhs, env);

            // Case: (x + B) = C  ==>  x = C - B
            if (lhs && lhs->type == SYM_ADD && lhs->left && lhs->left->type == SYM_VAR && lhs->right && lhs->right->type == SYM_NUM && rhs && rhs->type == SYM_NUM)
            {
                double sol = rhs->numValue - lhs->right->numValue;
                setEnv(env, lhs->left->varName, symNum(sol));
            }
            // Case: (A * x) = C  ==>  x = C / A
            else if (lhs && lhs->type == SYM_MUL && lhs->left && lhs->left->type == SYM_NUM && lhs->right && lhs->right->type == SYM_VAR && rhs && rhs->type == SYM_NUM)
            {
                if (lhs->left->numValue != 0.0)
                {
                    double sol = rhs->numValue / lhs->left->numValue;
                    setEnv(env, lhs->right->varName, symNum(sol));
                }
            }
            // Case: (A * x + B) = C  ==>  x = (C - B) / A
            else if (lhs && lhs->type == SYM_ADD && lhs->left && lhs->left->type == SYM_MUL &&
                     lhs->left->left && lhs->left->left->type == SYM_NUM &&
                     lhs->left->right && lhs->left->right->type == SYM_VAR &&
                     lhs->right && lhs->right->type == SYM_NUM && rhs && rhs->type == SYM_NUM)
            {
                double A = lhs->left->left->numValue;
                double B = lhs->right->numValue;
                double C = rhs->numValue;
                if (A != 0.0)
                {
                    double sol = (C - B) / A;
                    setEnv(env, lhs->left->right->varName, symNum(sol));
                }
            }

            symFree(lhs);
            symFree(rhs);
        }

        // Run one final substitution pass to propagate any new solutions
        EnvEntry *curr = env->head;
        while (curr)
        {
            SymExpr *sub = symSubstitute(curr->value, env);
            symFree(curr->value);
            curr->value = symSimplify(sub);
            curr = curr->next;
        }
    }
}

// -------------------------------------------------------------
// Printing & Formatting
// -------------------------------------------------------------

void symPrint(const SymExpr *expr)
{
    if (!expr)
    {
        printf("null");
        return;
    }

    switch (expr->type)
    {
        case SYM_NUM:
            if (floor(expr->numValue) == expr->numValue)
            {
                printf("%.0f", expr->numValue);
            }
            else
            {
                printf("%.4g", expr->numValue);
            }
            break;

        case SYM_VAR:
            printf("%s", expr->varName ? expr->varName : "?");
            break;

        case SYM_NEG:
            printf("-(");
            symPrint(expr->left);
            printf(")");
            break;

        case SYM_ADD:
            symPrint(expr->left);
            printf(" + ");
            symPrint(expr->right);
            break;

        case SYM_SUB:
            symPrint(expr->left);
            printf(" - ");
            if (expr->right && (expr->right->type == SYM_ADD || expr->right->type == SYM_SUB))
            {
                printf("(");
                symPrint(expr->right);
                printf(")");
            }
            else
            {
                symPrint(expr->right);
            }
            break;

        case SYM_MUL:
            if (expr->left && (expr->left->type == SYM_ADD || expr->left->type == SYM_SUB))
            {
                printf("(");
                symPrint(expr->left);
                printf(")");
            }
            else
            {
                symPrint(expr->left);
            }
            printf(" * ");
            if (expr->right && (expr->right->type == SYM_ADD || expr->right->type == SYM_SUB))
            {
                printf("(");
                symPrint(expr->right);
                printf(")");
            }
            else
            {
                symPrint(expr->right);
            }
            break;

        case SYM_DIV:
            if (expr->left && (expr->left->type == SYM_ADD || expr->left->type == SYM_SUB))
            {
                printf("(");
                symPrint(expr->left);
                printf(")");
            }
            else
            {
                symPrint(expr->left);
            }
            printf(" / ");
            if (expr->right && expr->right->type != SYM_NUM && expr->right->type != SYM_VAR)
            {
                printf("(");
                symPrint(expr->right);
                printf(")");
            }
            else
            {
                symPrint(expr->right);
            }
            break;

        case SYM_POW:
            if (expr->left && expr->left->type != SYM_VAR && expr->left->type != SYM_NUM)
            {
                printf("(");
                symPrint(expr->left);
                printf(")");
            }
            else
            {
                symPrint(expr->left);
            }
            printf("^");
            if (expr->right && expr->right->type != SYM_NUM && expr->right->type != SYM_VAR)
            {
                printf("(");
                symPrint(expr->right);
                printf(")");
            }
            else
            {
                symPrint(expr->right);
            }
            break;

        default:
            printf("?");
            break;
    }
}

void printEnvironment(const Environment *env)
{
    if (!env || !env->head)
    {
        printf("Environment is empty.\n");
        return;
    }

    printf("╔════════════════════════════════════════════════════════════╗\n");
    printf("║                    SOLVED VARIABLES / STATE               ║\n");
    printf("╠════════════════════════════════════════════════════════════╣\n");

    EnvEntry *curr = env->head;
    while (curr)
    {
        printf("║  %-12s = ", curr->name);
        symPrint(curr->value);
        printf("\n");
        curr = curr->next;
    }
    printf("╚════════════════════════════════════════════════════════════╝\n");
}
