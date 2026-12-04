<div align="center">

# ✦ MATHY ✦

**A Compiled Mathematical Execution Engine, Symbolic Computer Algebra System, and Cyberpunk IDE in C11**

`[.mtyc source]` ──▶ `mathyc` ──▶ `[.mty binary bytecode]` ──▶ `mathy VM` ──▶ `[solved symbolic & numeric state]`

[![Language](https://img.shields.io/badge/C-C11-38BDF8?style=flat-square)](src/)
[![UI](https://img.shields.io/badge/IDE-GTK%2B%203.0-BD93F9?style=flat-square)](src/ide/ide_main.c)
[![Bytecode](https://img.shields.io/badge/Bytecode-MTY%20v1-50FA7B?style=flat-square)](src/include/bytecode/bytecode.h)

</div>

---

## Overview

**Mathy** bridges the gap between a **bytecode-compiled virtual machine** and a **symbolic Computer Algebra System (CAS)**.  
Formulas written in `.mtyc` source files are lexed, parsed into an Abstract Syntax Tree (AST), and compiled by `mathyc` into standalone `.mty` binary bytecode files. The `mathy` stack VM executes that bytecode on a **dual-mode symbolic/numeric stack**—evaluating concrete arithmetic at runtime while preserving undefined symbols, performing symbolic differential and integral calculus, resolving out-of-order variable dependencies, and solving linear algebraic constraints.

```mermaid
flowchart LR
    A[".mtyc Source + %%include"] --> B["Preprocessor & Lexer"]
    B --> C["Recursive-Descent AST"]
    C --> D["mathyc Compiler"]
    D --> E[".mty Binary Bytecode"]
    E --> F["mathy Stack VM"]
    F --> G["Symbolic Simplifier & Calculus Engine"]
    G --> H["Solved Variables & Expressions"]
```

---

## Key Capabilities

| Subsystem | Capabilities | Implementation |
| :--- | :--- | :--- |
| **Compiler (`mathyc`)** | Compiles `.mtyc` programs (with `%%include` expansion) into compact binary `.mty` bytecode | [`src/compiler/`](src/compiler/compiler.c) |
| **Stack VM (`mathy`)** | Executes `.mty` binaries (or `.mtyc` directly) with a dual numeric/symbolic `SymExpr` stack | [`src/vm/`](src/vm/vm.c) |
| **Differential Calculus** | Symbolic `diff(expr, var)` / `d(expr, var)` via sum, product, quotient, power, and chain rules | [`symDiff`](src/solver/solver.c) |
| **Integral Calculus** | Symbolic `integrate(expr, var)` / `int(expr, var)` for constants, polynomials, and power terms | [`symIntegrate`](src/solver/solver.c) |
| **Algebraic Solver** | Fixed-point dependency substitution across files + linear constraint solving (`A * x + B = C`) | [`solveSystem`](src/solver/solver.c) |
| **Futuristic IDE (`mathy-ide`)** | Native GTK3 dark-glass IDE with live semantic variable coloring, TeX math symbol conversion, `<Tab>` completion, session persistence, and integrated output console | [`src/ide/`](src/ide/ide_main.c) |

---

## Quickstart

### Prerequisites
- `gcc` (or `clang` via `CC=...`) with C11 support and `libm`
- `gtk+-3.0` and `pkg-config` *(optional — required only for `mathy-ide`; core CLI tools build without it)*

### Build Everything
```bash
./build.sh
```
This compiles:
- `build/libmathy.a` — Core lexer, AST parser, bytecode I/O, compiler, VM, and CAS solver library
- `build/mathyc` — Compiler (`source.mtyc` → `output.mty`)
- `build/mathy` — Bytecode Virtual Machine & execution engine
- `build/mathy-ide` — Native GUI IDE *(built automatically when `gtk+-3.0` is detected)*

### Compile & Execute Mathy Code
```bash
# 1. Compile .mtyc source to .mty binary bytecode
./build/mathyc examples/problem1.mtyc examples/problem1.mty

# 2. Execute the compiled .mty binary on the VM
./build/mathy examples/problem1.mty

# Or compile & run a .mtyc file in one step
./build/mathy examples/differential_calculus.mtyc
```

### Launch the IDE
```bash
./build/mathy-ide
```

---

## Language & Syntax

Mathy `.mtyc` files consist of newline-separated statements:

```text
%%include examples/problem2.mtyc

# Comments start with '#' or '//'
// Powers, decimals, and parentheses
E = (p * c)^2 + (m_0 * c^2)^2

// Differential & Integral Calculus (differentiation variable must be symbolic)
f = x^3 + 5 * x^2 + 12
df_dx = diff(f, x)
antideriv = integrate(3 * x^2 + 10 * x, x)

// Linear algebraic constraint (solved automatically)
3 * x_sol + 6 = 21
```

### Operator Precedence & Rules
1. **Primary**: Integer/decimal literals (express powers of 10 explicitly as `10^(-34)`), ASCII identifiers (`[A-Za-z_][A-Za-z0-9_]*`), function calls (`diff`, `d`, `integrate`, `int`), parenthesized expressions `( ... )`
2. **Unary**: `+`, `-`
3. **Exponentiation**: `^` *(right-associative; negate powers explicitly as `-(x^2)` or `0 - x^2`)*
4. **Multiplicative**: `*`, `/`, `%`
5. **Additive**: `+`, `-`
6. **Assignment / Equation**: `=` *(binds variable if LHS is a single identifier; emits `OP_EQUATE` constraint if LHS is an expression)*

---

## Supported Mathematics

Based directly on the execution and symbolic engine in [`src/solver/solver.c`](src/solver/solver.c), [`src/compiler/compiler.c`](src/compiler/compiler.c), and [`src/vm/vm.c`](src/vm/vm.c), Mathy currently supports the following mathematical domains:

### 1. Arithmetic & Real Numerical Evaluation
- **Floating-Point & Integer Operations**: Evaluates `double`-precision addition (`+`), subtraction (`-`), multiplication (`*`), division (`/`, guarded against zero), unary negation (`-`), integer-cast modulo (`%`), and real exponentiation (`^` via `pow`, including negative and fractional powers such as `x^0.5` for square roots).
- **Constant Folding**: Automatically collapses purely numeric sub-expressions at runtime during stack evaluation and simplification.

### 2. Symbolic Algebra & Simplification
- **Symbolic Expression Trees**: Expressions containing undefined variables (`SYM_VAR`) do not fail—they remain symbolic and simplify algebraically (`symSimplify`).
- **Algebraic Identities & Coefficient Folding**:
  - Additive identities (`0 + u → u`, `u + 0 → u`, `u - 0 → u`, `0 - u → -u`)
  - Multiplicative identities & zero annihilation (`0 * u → 0`, `1 * u → u`)
  - Division identities (`0 / u → 0`, `u / 1 → u`) and exponent identities (`u^0 → 1`, `u^1 → u`)
  - Associative & rational coefficient folding (`a * (b * c) → (a * b) * c`, `(c * u) * (d * v) → (c * d) * (u * v)`, `(c * u) / d → (c / d) * u`, `c * (u / d) → (c / d) * u`)
- **Out-of-Order Dependency Resolution**: `solveSystem` runs iterative fixed-point substitution (`symSubstitute`, up to 32 passes) so variables can be defined in any order or imported via `%%include`.
- **Linear Equation Solving**: Solves registered constraint equations (`OP_EQUATE`) matching:
  - `x + B = C` → `x = C - B`
  - `A * x = C` → `x = C / A` ($A \neq 0$)
  - `A * x + B = C` → `x = (C - B) / A` ($A \neq 0$)

### 3. Differential Calculus (`diff(expr, var)` / `d(expr, var)`)
Implemented recursively in [`symDiff`](src/solver/solver.c#L303-L363):
- **Constants & Variables**: $\frac{d}{dx}(c) = 0$, $\frac{d}{dx}(x) = 1$, $\frac{d}{dx}(y) = 0$ ($y \neq x$)
- **Linearity**: Sum rule $(u + v)' = u' + v'$, difference rule $(u - v)' = u' - v'$, negation $(-u)' = -u'$
- **Product Rule**: $(u \cdot v)' = u'v + uv'$
- **Quotient Rule**: $(u / v)' = \frac{u'v - uv'}{v^2}$
- **Power & Chain Rule**: $(u^n)' = n \cdot u^{n - 1} \cdot u'$ for constant numeric exponents $n$ (positive, negative, and fractional)
- **Higher-Order Derivatives**: Supports nested or chained differentiation (e.g., `diff(diff(f, x), x)`).

### 4. Integral Calculus (`integrate(expr, var)` / `int(expr, var)`)
Implemented recursively in [`symIntegrate`](src/solver/solver.c#L369-L431):
- **Constants & Variables**: $\int c\, dx = c x$, $\int y\, dx = y x$ ($y \neq x$), $\int x\, dx = \frac{x^2}{2}$
- **Linearity**: Sum rule, difference rule, and negation
- **Constant Multiple Rule**: Factors numeric constants out of products ($\int c \cdot u\, dx = c \int u\, dx$)
- **Power Rule**: $\int x^n\, dx = \frac{x^{n + 1}}{n + 1}$ for numeric exponents $n \neq -1$ (positive, negative, and fractional)
- **Definite Integrals**: Evaluated via antiderivatives and boundary substitution ($F(b) - F(a)$).

> [!NOTE]
> **Current Engine Boundaries**: Transcendental functions (`sin`, `cos`, `tan`, `exp`, `ln`), logarithmic integration ($\int x^{-1}\, dx$), general symbolic $u$-substitution/integration by parts, and nonlinear/coupled-matrix equation isolation are not yet implemented in [`src/compiler/compiler.c`](src/compiler/compiler.c) and [`src/solver/solver.c`](src/solver/solver.c).

---

## Binary Bytecode Architecture (`.mty`)

`mathyc` serializes the AST into a little-endian binary stream prefixed with a 4-byte magic header (`0x4D545901`, `"MTY\x01"`) and a `uint32_t` payload size:

| Opcode | Mnemonic | Payload | Semantics |
| :--- | :--- | :--- | :--- |
| `0x00` | `OP_NOP` | — | No operation |
| `0x01` | `OP_PUSH_NUM` | `double` | Push numeric `SYM_NUM` onto stack |
| `0x02` | `OP_LOAD_VAR` | `uint16_t len, char[]` | Push bound value from env, or symbolic `SYM_VAR` if undefined |
| `0x03` | `OP_STORE_VAR` | `uint16_t len, char[]` | Pop stack value and bind to variable in env |
| `0x04`–`0x09` | `OP_ADD` … `OP_POW` | — | Pop two `SymExpr` operands, fold constants or build simplified AST |
| `0x0A` | `OP_NEG` | — | Negate top of stack |
| `0x0B` | `OP_EQUATE` | — | Pop LHS & RHS and register equation constraint |
| `0x0C` | `OP_DIFF` | `uint16_t len, char[]` | Differentiate top of stack w.r.t. named variable |
| `0x0D` | `OP_INTEG` | `uint16_t len, char[]` | Integrate top of stack w.r.t. named variable |
| `0x0E` | `OP_SOLVE_ALL` | — | Run fixed-point substitution and equation solver |
| `0x0F` | `OP_PRINT_ENV` | — | Render solved variable table to stdout |
| `0xFF` | `OP_HALT` | — | Terminate VM execution |

---

## Mathy IDE (`mathy-ide`)

Designed with a dark obsidian & electric-cyan glass aesthetic (`src/ide/`):

- **Semantic Variable Highlighting**:
  - **Defined Variables** (assigned in current file): Emerald Green (`#50FA7B`)
  - **Undefined / Symbolic Variables**: Cyber Purple (`#BD93F9`)
  - **Imported Variables** (resolved from `%%include` targets): Electric Sky Blue (`#38BDF8`)
  - **Numbers / Directives / Built-in Functions**: Amber (`#FFB86C`), Neon Pink (`#FF79C6`), Yellow (`#F1FA8C`)
- **TeX-to-Unicode Math Conversion**: Type `\integral`, `\diff`, `\nabla`, `\sum`, `\sqrt`, `\infty`, `\alpha`–`\Omega`, `\in`, `\implies`, etc. followed by <kbd>Space</kbd> or <kbd>Enter</kbd> to convert directly into Unicode math symbols.
- **Built-in Autocompletion**: Press <kbd>Tab</kbd> to complete `\` symbol commands, `%%include` / `%%func` / `%%ret` directives, and math functions.
- **One-Click Compile & Run**: Clicking **▶ Run Mathy** saves the active tab, compiles it via `build/mathyc`, executes it via `build/mathy`, and streams output into the embedded console.
- **Persistent Workspace Session**: Restores your open folder tree, file tabs, and active page from `~/.config/mathy/ide_session.txt`.

---

## Examples Included

| Example | Focus | Link |
| :--- | :--- | :--- |
| **Multi-File Dependency Resolution** | `%%include` imports and out-of-order variable resolution | [`examples/problem1.mtyc`](examples/problem1.mtyc) |
| **Algebra & Equation Systems** | Linear constraints (`A * x + B = C`), quadratic roots, symbolic unknowns | [`examples/algebra_equations.mtyc`](examples/algebra_equations.mtyc) |
| **Differential Calculus** | Repeated derivatives, product/quotient/chain rules, critical-point optimization | [`examples/differential_calculus.mtyc`](examples/differential_calculus.mtyc) |
| **Integral Calculus** | Polynomial & inverse-square integration, FTC verification, definite integrals | [`examples/integral_calculus.mtyc`](examples/integral_calculus.mtyc) |
| **Euler–Bernoulli Beam Analysis** | Combined differential calculus, integral calculus, and equilibrium algebra | [`examples/beam_calculus_algebra.mtyc`](examples/beam_calculus_algebra.mtyc) |
| **Superfluid Spacetime & Tachyonic Gravitons** | Theoretical model treating spacetime as a quantum superfluid to compute the superluminal threshold speed of an imaginary-mass graviton for micro-black-hole formation via radiative release | [`examples/superfluid_graviton_microbh.mtyc`](examples/superfluid_graviton_microbh.mtyc) |

---

## Project Layout

```text
Mathy/
├── build.sh                     # Unified build script (libmathy.a, mathyc, mathy, mathy-ide)
├── examples/                    # Sample .mtyc programs and compiled .mty binaries
└── src/
    ├── include/                 # Public headers (bytecode, compiler, data, ide, io, lexicon, solver, tree, vm)
    ├── io/                      # File I/O and %%include preprocessor
    ├── data/                    # Core types and doubly-linked token list
    ├── lexicon/                 # Tokenizer / lexer
    ├── tree/                    # AST constructors and recursive-descent parser
    ├── bytecode/                # Binary .mty serialization and deserialization
    ├── compiler/                # AST-to-bytecode compiler and mathyc CLI
    ├── solver/                  # Symbolic simplifier, diff/integrate engine, and equation solver
    ├── vm/                      # Dual-mode stack VM and mathy CLI
    └── ide/                     # GTK3 IDE (highlighting, symbol conversion, tree, session, UI)
```

