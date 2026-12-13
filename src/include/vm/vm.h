#ifndef __VM_H__
#define __VM_H__

#include <bytecode/bytecode.h>
#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct
{
    Sym **items;
    size_t top;
    size_t capacity;
} VMStack;

typedef struct
{
    char *name;
    Sym *value;
} VMBinding;

typedef struct
{
    VMStack stack;
    VMBinding *vars;
    size_t nvars;
    size_t capvars;
    Sym **eqs;      // relations collected by OP_EQUATE
    size_t neqs;
    size_t capeqs;
} VM;

VM *newVM();
void freeVM(VM *vm);
bool runBytecode(VM *vm, const ByteBuffer *bb);
bool runBinaryFile(const char *binaryFile);

// Builtin dispatch (src/vm/builtins.c).  Arguments are borrowed; the result is
// owned by the caller.  Returns NULL for an unknown name and sets *handled.
Sym *vm_builtin_call(const char *name, Sym **args, size_t nargs, bool *handled);

#endif
