# Mathy

An exact-arithmetic computer algebra system, differential-geometry engine and
proof kernel, in one compiled language. Nothing in the core uses IEEE doubles:
floating point appears only when you explicitly ask for `approx(...)`.

```
mathyc file.mtyc [out.mty]     # compile
mathy  file.mty                 # run
mathy-ide                       # terminal front-end
```

## 1. Exact number tower

Every scalar inside the symbolic engine is an `Exact` (`src/exact/exact.c`).

| Kind | Type | Notes |
|------|------|-------|
| ℤ | arbitrary precision `BigInt` | schoolbook/Karatsuba, exact division |
| ℚ | `BigRat` | normalised, exact `+ - * /` |
| ℚ̄ | `AlgNum` | exact real algebraic numbers, `sqrt`, minimal polynomials |
| ℂ | `ExactComplex` | exact complex over ℚ |
| ℍ | `ExactQuaternion` | exact quaternions, non-commutative multiplication |
| 𝔽_p | `FpElem` | prime fields, modular inverse |
| 𝔽_{p^n} | `Fpn` | polynomial-basis extension fields |
| ℚ[[x]] | `PowerSeries` | formal power series with exact coefficients |
| ℝ | `EXACT_DOUBLE` | **opt-in only**, produced solely by `approx` |

Decimal and scientific literals are parsed exactly: `0.1` is the rational
`1/10`, `1e-3` is `1/1000`. `1/3 + 1/6` prints `1/2`.

Interval arithmetic (`Interval`) is available for certified bounds; see
§9 for what is and is not certified.

## 2. Abstract algebraic hierarchy

`src/algebra/algebra.c` provides an explicit trait table over
Magma → Monoid → Group → Abelian group → Ring → Commutative ring → Field →
Vector space → Lie algebra → Manifold, with `add`/`mul`/`inv`/`scale`/`bracket`
operations and concrete models (ℚ, ℂ, ℍ, ℤ_n, 𝔽_p, symmetric groups, so(3)).
`alg_verify_group_axioms`, `alg_verify_ring_axioms` and `so3_verify_jacobi`
check the axioms on samples, and `alg_kind_satisfies` decides trait
inclusion.

## 3. Symbolic engine (`src/sym`)

Canonical, reference-counted, n-ary `Sym` nodes with the invariants

* `ADD`/`MUL` flattened, like terms merged, one exact numeric coefficient,
* equal bases merged by adding exponents,
* `(x+y)^n` kept as `POW` until explicitly expanded.

Operations: `expand`, `cancel`, `together` (common denominator), `factor`,
`simplify` (trig/exp/log identities, `sin²+cos²=1` with arbitrary
coefficients), `substitute`, `diff`, `limit` (including ∞ and L'Hôpital),
`series`, `grad`/`hessian`/`jacobian`, `approx`.

`sym_equal` proves mathematical equality by normalising `a-b` to a single
cancelled fraction, never by sampling.

## 4. Computer algebra (`src/cas`, `src/algebra/mpoly.c`)

* **Gröbner bases** — Buchberger with the product criterion and
  interreduction, monomial orders `lex`, `grlex`, `grevlex`, reduced output.
* **Polynomial system solving** — lexicographic elimination plus triangular
  back-substitution. Exact rational roots, exact quadratic radicals, exact
  `±sqrt(q)` for algebraic coefficients, and a Durand–Kerner fallback for
  certified numeric roots. Every returned solution is substituted back into
  the original equations and kept only if the residual is exactly zero.
* **Rational integration** — polynomial division, exact partial fractions
  over ℚ with multiplicities, irreducible quadratics (`log` + `atan`).
* **Exponential extensions** — the polynomial Risch differential equation
  `y' + q'y = p`, solved exactly; failure is reported as a Liouville
  obstruction (e.g. `∫exp(-x²)dx`).
* **Trigonometric powers** — reduction formulae for `sin^n`, `cos^n`
  (both parities) and Weierstrass `t = tan(x/2)` for rational functions of
  `sin`/`cos`.
* **Integration by parts** — tabular method for polynomials times elementary
  functions, including the logarithmic part.
* **Substitution** — first-order `f = H(u)u'` detection with exact
  cancellation.
* Every antiderivative is verified by differentiating it and proving the
  difference zero; Weierstrass results are certified in the `t` chart where
  `dt/dx = (1+t²)/2`. Unverifiable or non-elementary integrals return
  `integral(f, x)` with an explanation, never a wrong answer.
* Number theory: exact `gcd`, primality, integer factorisation.

## 5. Linear algebra and spectral theory (`src/linalg`)

Fraction-free Bareiss determinant, inverse, rank, RREF, LU with pivoting, QR,
characteristic and minimal polynomials, exact eigenvalues/eigenvectors where
they exist, Jordan form, SVD values, conjugate gradients. All entries are
exact `Sym` nodes, so `det([[1,2],[3,4]])` is exactly `-2`.

## 6. Differential geometry (`src/tensor`)

Metric tensors, inverse metric, Christoffel symbols, Riemann and
Riemann-lowered curvature, Ricci tensor and scalar, Einstein tensor,
Kretschmann scalar, covariant and Lie derivatives, wedge products, exterior
derivative with `d² = 0`, contraction, index raising/lowering and
symmetrisation. Everything is derived symbolically from the metric:

```
g = metric([[1, 0], [0, sin(theta)^2]])   # round 2-sphere
ricci_scalar(g)                            # 2
kretschmann(g)                             # 4
```

## 7. Proof kernel (`src/kernel`)

Dependent type theory with propositions-as-types: Π, Σ, equality with J,
`Nat`, `Bool`, `Or`, universes, normalisation by evaluation, definitional
equality, bidirectional type checking, a bounded sequent prover and
arithmetic reflection. `tests/kernel_test.c` checks the reduction rules and
the rejection of ill-typed terms.

The language exposes `prove`:

* equations are proved by exact normalisation (a certificate, not a numeric
  check), and refuted with a concrete counterexample when possible;
* propositional combinations (`and`, `or`, `not`, `implies` over relations)
  are decided by exhaustive evaluation, which is a complete proof method for
  propositional logic.

```
prove((x + y)^2 = x^2 + 2*x*y + y^2)   # proved(...)
prove(x^2 = x)                          # unproved((x^2 = x), x=-12; ...)
```

## 8. Conjecture discovery (`src/discover`)

E-graph equality saturation with rewrite rules, finite-structure enumeration
(ℤ_n, S_n, 𝔽_p, 2×2 matrices), sample-based counterexample search and linear
relation mining. Ordered constructors `nmul`, `nadd`, `npow` keep operand
order so non-commutative laws are testable:

```
discover(nmul(x, y), nmul(y, x), matrices, 2)
# verdict: FALSIFIED
# witness: x=[[0,1],[0,0]], y=[[1,0],[0,0]]
```

## 9. Language

Programs are `.mtyc` source files compiled to `.mty` bytecode.

```
a = 1/3 + 1/6            # exact
f = x^3 + sin(x)
diff(f, x)               # cos(x) + 3*x^2
integrate(x*exp(x), x)   # -exp(x) + x*exp(x)
solve([x^2 + y^2 = 1, x = y], [x, y])
groebner([x^2 + y^2 - 1, x - y], [x, y])
det([[1, 2], [3, 4]])    # -2
prove(sin(x)^2 + cos(x)^2 = 1)
```

* `[a, b, c]` builds lists; matrices are nested lists.
* `=` inside an expression builds a relation; at statement level between two
  expressions it feeds the solver, and `name = expr` assigns.
* Unknown function names stay symbolic (`sin`, `exp`, `f(x)`), so expressions
  are never silently approximated.
* Assignments are stored simplified; `OP_PRINT` displays expression
  statements and `OP_PRINT_ENV` the final environment.

Builtins: `simplify expand factor cancel together approx diff d integrate int
limit series substitute solve groebner roots ideal_member det inv rank trace
transpose eigen eigenvalues eigenvectors charpoly jordan svd lu qr gcd
factorint isprime grad hessian jacobian metric christoffel riemann
riemann_lower ricci einstein ricci_scalar kretschmann curvature wedge
exterior_d lie_derivative covariant_derivative contract raise lower nmul nadd
npow falsify discover saturate group_laws relations prove decide risch bounds
sign_on gradrev fastval disp version`.

Relations use the ordinary operators: `decide(and(x^2 - 2 < 0, x > 0))`,
`decide(implies(x > 1, x^2 > 1))`. `bounds`/`sign_on` return a rigorous
enclosure or a proved sign, and `unproved`/`unknown` rather than a guess.

## 10. Build and test

```
./build.sh                                   # libmathy.a, mathyc, mathy, mathy-ide
gcc -std=c11 -w -Isrc/include tests/sym_test.c build/libmathy.a -lm -o /tmp/sym && /tmp/sym
```

`tests/`: `tower`, `sym`, `cas`, `linalg`, `tensor`, `kernel`, `discover`,
`vm`, `tarski`, `cubical`, `f4`, `risch`, `ad`, `interval` — all passing.
Examples live in `examples/`. For leak checking compile with
`-fsanitize=address` and run with `ASAN_OPTIONS=detect_leaks=1`.

## 11. Status and limits

Implemented and tested: the exact tower, canonical symbolic engine, Gröbner
bases, exact solving (including algebraic coefficients), the integrator classes
above with Liouville refusals, spectral linear algebra, tensor calculus, the
MLTT kernel, e-graph/falsification discovery, and the compiled language with
exact literals.

What each of the previously-missing subsystems now does, and its exact limit:

* **Real-inequality decision (CAD/Tarski).** `src/cas/tarski.c` decides
  quantifier-free systems of polynomial (in)equalities in **one** variable over
  R: square-free reduction, Sturm root isolation with rational endpoints,
  complete cell decomposition, and exact sample/root tests. `decide(p)` in the
  language puts a proposition in DNF and decides every conjunct jointly, so
  conjunctions, disjunctions, negations and implications are all handled. Limit:
  one variable; a multivariate CAD projection is not implemented (multi-variable
  atoms make `decide` answer `unknown`).
* **Cubical fragment.** The kernel now has `Path`, `plam`, `papp`, `ua` and
  `transport`, and the NbE evaluator computes `transport (ua e) x ≡ e x`,
  `papp (plam t) i ≡ t`, `transport (plam t) x ≡ x`. Limit: no dimension
  variables, Glue types, `coe`/`hcomp`/composition, Kan filling, higher inductive
  types or a general path eliminator; `ua` is a postulated constant with the
  computation rule above.
* **F4/F5.** `src/algebra/f4.c` implements both: F4 with Gebauer–Möller
  criteria, degree-batched matrix reduction over Q, and F5 with module
  signatures, signature-restricted reduction, rewrite and recorded-syzygy
  criteria. `groebner(polys, vars, f4)` / `f5` select them; both verify the
  result with the Buchberger criterion and fall back to Buchberger rather than
  return an unverified basis.
* **Risch extensions.** `src/cas/risch.c` adds Yun square-free decomposition
  with full Hermite reduction, the rational Risch differential equation for
  `p(x) e^{q(x)}` (proving non-elementarity otherwise), exact logarithmic parts,
  and Euler substitutions for `∫R(x, √(ax²+bx+c))`. `risch(f, x)` is a builtin
  and `integrate` falls back to it. Limit: one distinct quadratic radicand whose
  `√a` or `√c` is rational, and no general elementary towers.
* **AD and lowering.** `src/sym/ad.c` provides reverse-mode tape AD
  (`gradrev(f, [x, y])`), forward-mode dual numbers and Hessians;
  `src/sym/lower.c` compiles an expression to a stack-machine instruction
  stream (`fastval(f, x, 2)`). Limit: this is bytecode lowering, not machine
  code, and there is no GPU backend.
* **Certified interval bounds.** `src/cas/interval_eval.c` evaluates over exact
  rational intervals with outward rounding and proven remainder bounds for
  `exp`, `log`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `atan` (π by
  Machin's formula). `bounds(f, x, lo, hi)` returns a rigorous enclosure and
  `sign_on(f, x, lo, hi)` a proven sign; both answer `unproved`/`unknown`
  instead of guessing when a proof is unavailable.

Still absent, and stated rather than faked: multivariate CAD, the full Kan
cubical operations, general Risch towers, and machine-code/GPU code generation.

Leak status: the systemic leaks found by LeakSanitizer are fixed (exact-arithmetic
temporaries in `ex_add/ex_mul/ex_neg`, the scratch arrays in `apply_rules`, the
`args` arrays in `sym_substitute`/`sym_approx`/`distribute`, and the factoring
temporaries). The new modules (`tarski`, `cubical`, `f4`, `interval`) and the
`kernel` are clean. Residual allocations remain in the shared symbolic engine
when it is driven by the tensor and solver paths — LeakSanitizer still reports
them (largest: tensor and CAS tests), and they are the next cleanup target; they
are not hidden behind suppressions.
