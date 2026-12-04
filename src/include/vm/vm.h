#ifndef __VM_H__
#define __VM_H__

#include <bytecode/bytecode.h>
#include <solver/solver.h>
#include <stdbool.h>

typedef struct
{
    SymExpr **items;
    size_t top;
    size_t capacity;
} VMStack;

typedef struct
{
    VMStack stack;
    Environment *env;
    EquationList *eqs;
} VM;

VM *newVM();
void freeVM(VM *vm);
bool runBytecode(VM *vm, const ByteBuffer *bb);
bool runBinaryFile(const char *binaryFile);

#endif

