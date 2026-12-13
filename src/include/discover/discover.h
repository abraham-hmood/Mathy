#ifndef __MATHY_DISCOVER_H__
#define __MATHY_DISCOVER_H__

// Automated conjecture discovery and counterexample falsification:
//   * finite-structure enumeration (groups, rings, graphs, matrices over F_p),
//   * equality saturation over an e-graph to discover new identities,
//   * fast falsification of candidate laws.

#include <sym/sym.h>
#include <algebra/algebra.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct
{
    char *statement;
    bool holds;
    char *witness;   // counterexample description, or NULL
    char *explanation;
} Discovery;

void discovery_free(Discovery *d);
char *discovery_to_str(const Discovery *d);

// Ordered (non-commutative) constructors.  The canonical symbolic engine
// sorts the operands of * and +, which is correct for rings but silently makes
// laws such as x*y == y*x look true.  Use these to state laws over groups and
// matrices where operand order matters.
Sym *discover_nmul(Sym *a, Sym *b);
Sym *discover_nadd(Sym *a, Sym *b);
Sym *discover_npow(Sym *base, Sym *exp);

// Test an identity over a finite structure. `kind` is one of
// "Z_n", "S_n", "F_p", "matrices", "graphs". `size` is n or p.
Discovery *discover_test_identity(const Sym *lhs, const Sym *rhs, const char *const *vars,
                                  size_t nvars, const char *kind, int size);

// Search for any counterexample to lhs == rhs over integer/rational samples.
Discovery *discover_counterexample(const Sym *lhs, const Sym *rhs, const char *const *vars,
                                   size_t nvars, long bound);

// E-graph equality saturation: given expressions and rewrite depth, return a
// list of equalities discovered that were not syntactically present.
Sym *discover_saturate(const Sym **exprs, size_t n, int depth);

// Enumerate small groups (Z_n and S_n) and report which laws hold.
Sym *discover_group_laws(int max_order);

// Look for conservation laws / identities relating the given expressions by
// mining linear relations with small integer coefficients over samples.
Sym *discover_relations(const Sym **exprs, size_t n, const char *const *vars, size_t nvars, long bound);

#endif
