#ifndef __MATHY_TENSOR_H__
#define __MATHY_TENSOR_H__

// Tensor calculus and differential geometry with exact symbolic components.
//
// A Tensor stores dim^rank symbolic components with an index variance pattern.
// Coordinates are symbolic variables; all curvature objects are derived from
// the metric by symbolic differentiation and simplification.

#include <sym/sym.h>
#include <stdbool.h>
#include <stddef.h>

typedef struct Tensor Tensor;

// Constructors
Tensor *tensor_new(const char *name, size_t dim, size_t rank, const bool *upper, Sym **components);
Tensor *tensor_metric_diag(size_t dim, Sym **components, const char **coords);
Tensor *tensor_metric_full(size_t dim, Sym **components, const char **coords);
Tensor *tensor_copy(const Tensor *t);
void tensor_free(Tensor *t);

const char *tensor_name(const Tensor *t);
size_t tensor_dim(const Tensor *t);
size_t tensor_rank(const Tensor *t);
const char *tensor_coord(const Tensor *t, size_t i);
bool tensor_is_upper(const Tensor *t, size_t i);
Sym *tensor_component(const Tensor *t, const size_t *idx); // borrowed, NULL if out of range
size_t tensor_index(const Tensor *t, const size_t *idx);

// Language bridge (SYM_OBJ payload).
Sym *tensor_as_sym(Tensor *t);           // takes ownership
Tensor *tensor_from_sym(const Sym *s);   // borrowed, NULL if not a tensor

// Differential geometry
Tensor *tensor_inverse_metric(const Tensor *g);
Tensor *tensor_christoffel(const Tensor *g);          // Gamma^a_{bc}
Tensor *tensor_riemann(const Tensor *g);              // R^a_{bcd}
Tensor *tensor_riemann_lower(const Tensor *g);        // R_{abcd}
Tensor *tensor_ricci(const Tensor *g);                // R_{bd}
Sym *tensor_ricci_scalar(const Tensor *g);
Tensor *tensor_einstein(const Tensor *g);             // G_{ab}
Sym *tensor_kretschmann(const Tensor *g);             // R_{abcd} R^{abcd}
Tensor *tensor_covariant_derivative(const Tensor *field, const Tensor *g);
Tensor *tensor_lie_derivative(const Tensor *field, const Tensor *vector, const Tensor *g);

// Exterior calculus
Tensor *tensor_wedge(const Tensor *a, const Tensor *b);
Tensor *tensor_exterior_derivative(const Tensor *form, const Tensor *g);
bool tensor_is_closed(const Tensor *form, const Tensor *g, char **why);
bool tensor_exterior_derivative_squared_zero(const Tensor *form, const Tensor *g, char **why);

// Index gymnastics
Tensor *tensor_contract(const Tensor *a, size_t i, size_t j);
Tensor *tensor_raise(const Tensor *a, size_t i, const Tensor *g);
Tensor *tensor_lower(const Tensor *a, size_t i, const Tensor *g);
Tensor *tensor_symmetrize(const Tensor *a, size_t i, size_t j);
Tensor *tensor_antisymmetrize(const Tensor *a, size_t i, size_t j);
Tensor *tensor_simplify(const Tensor *a);            // canonicalise every component
bool tensor_equal(const Tensor *a, const Tensor *b);

// Rendering / reporting
char *tensor_to_str(const Tensor *t);
Sym *tensor_to_matrix_sym(const Tensor *t); // rank-2 as a SYM_MATRIX

#endif
