#ifndef __MATHY_SYM_LOWER_H__
#define __MATHY_SYM_LOWER_H__

// ============================================================================
// Lowering of a symbolic expression to a numeric stack machine.
//
// This is an executable bytecode form: the symbolic tree is compiled once into
// a flat instruction array (constants, variable slots, arithmetic, elemental
// function calls) and then run as often as wanted with different numeric
// inputs.  It is the JIT-able representation of the engine.
//
// Scope, stated honestly: this lowers to an interpreter's instruction stream,
// not to machine code, and there is no GPU backend.  Those would be separate
// backends over this instruction set; none is claimed here.
// ============================================================================

#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct Lowered Lowered;

// Compile `expr` for numeric evaluation over `vars`.  Returns NULL on failure
// (unknown node kind, relation, list, matrix, or a variable not in `vars`).
Lowered *lower_compile(const Sym *expr, const char *const *vars, size_t nvars);

// Run the compiled program.  `vals` holds one value per variable, in the order
// used at compile time.  Sets *ok=false (when ok is non-NULL) for a domain
// error: division by zero, log/sqrt of a non-positive value, asin/acos outside
// [-1,1], or a non-finite result.
double lower_run(const Lowered *prog, const double *vals, bool *ok);

void lower_free(Lowered *prog);

// Compile, run and release in one call.
double lower_eval(const Sym *expr, const char *const *vars, const double *vals,
                  size_t nvars, bool *ok);

#endif
