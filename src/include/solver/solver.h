#ifndef __SOLVER_H__
#define __SOLVER_H__

#include <stdbool.h>
#include <stddef.h>

typedef enum
{
    SYM_NUM,
    SYM_VAR,
    SYM_ADD,
    SYM_SUB,
    SYM_MUL,
    SYM_DIV,
    SYM_MOD,
    SYM_POW,
    SYM_NEG
} SymType;

typedef struct SymExprStructure SymExpr;
struct SymExprStructure
{
    SymType type;
    double numValue;
    char *varName;
    SymExpr *left;
    SymExpr *right;
};

typedef struct
{
    SymExpr *lhs;
    SymExpr *rhs;
} Equation;

typedef struct
{
    Equation *items;
    size_t count;
    size_t capacity;
} EquationList;

typedef struct EnvEntry
{
    char *name;
    SymExpr *value;
    struct EnvEntry *next;
} EnvEntry;

typedef struct
{
    EnvEntry *head;
} Environment;

// Expression constructors
SymExpr *symNum(double val);
SymExpr *symVar(const char *name);
SymExpr *symBinary(SymType type, SymExpr *left, SymExpr *right);
SymExpr *symNeg(SymExpr *expr);
SymExpr *symCopy(const SymExpr *expr);
void symFree(SymExpr *expr);

// Simplification & Evaluation
SymExpr *symSimplify(SymExpr *expr);
bool symIsConstant(const SymExpr *expr);
bool symContainsVar(const SymExpr *expr, const char *name);

// Calculus: Differentiation & Integration
SymExpr *symDiff(const SymExpr *expr, const char *var);
SymExpr *symIntegrate(const SymExpr *expr, const char *var);

// Environment & Equation Solving
Environment *newEnvironment();
void freeEnvironment(Environment *env);
void setEnv(Environment *env, const char *name, SymExpr *expr);
SymExpr *getEnv(Environment *env, const char *name);

EquationList *newEquationList();
void freeEquationList(EquationList *list);
void addEquation(EquationList *list, SymExpr *lhs, SymExpr *rhs);

SymExpr *symSubstitute(const SymExpr *expr, Environment *env);
void solveSystem(Environment *env, EquationList *eqs);

// Formatting & Printing
void symPrint(const SymExpr *expr);
void printEnvironment(const Environment *env);

#endif

