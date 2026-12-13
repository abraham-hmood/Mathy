#ifndef __MATHY_CAS_RISCH_H__
#define __MATHY_CAS_RISCH_H__

// ============================================================================
// Extended elementary integration (Hermite reduction, Risch differential
// equations, logarithmic parts and Euler substitutions for quadratic
// radicals).
//
// `risch_integrate(expr, var, &elementary)` returns an owned antiderivative.
// It never returns an unverified result: every candidate is differentiated and
// the difference is proved to be zero exactly (rational normalisation, or the
// Euler chart for quadratic radicals).  When the exponential Risch decision
// procedure proves that no elementary antiderivative exists (e.g. exp(x^2)),
// the function returns NULL and stores false in *elementary.
//
// *elementary is set to false ONLY when non-elementarity has been established.
// A NULL result with *elementary left true means "no method in this module
// applies" (the caller may still try a wider integrator).
// ============================================================================

#include <sym/sym.h>
#include <stdbool.h>

Sym *risch_integrate(const Sym *expr, const char *var, bool *elementary);

// True when F' = f, proved exactly (rational normalisation, atom normalisation,
// or the exact Euler-chart certificate for quadratic radicals).
bool risch_verify(const Sym *F, const Sym *f, const char *var);

#endif
