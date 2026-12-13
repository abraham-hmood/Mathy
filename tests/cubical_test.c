#define _GNU_SOURCE
#include <kernel/kernel.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// Cubical fragment checks: path types, univalence, transport.
// The computation rules must hold definitionally (checked by normalisation),
// not by an extra axiom applied afterwards.
// ============================================================================

static int failures = 0;

static void ok(bool cond, const char *what, const char *detail)
{
    if (!cond)
    {
        printf("FAIL: %s%s%s\n", what, detail && *detail ? " — " : "", detail ? detail : "");
        failures++;
    }
}

// Bool -> Bool negation.
static Term *mk_not(void)
{
    Term *motive = term_lam("_", term_bool(), term_bool());
    return term_lam("b", term_bool(),
                    term_boolrec(motive, term_false(), term_true(), term_var("b")));
}

// Bool -> Nat: true |-> 0, false |-> 1.
static Term *mk_bool_to_nat(void)
{
    Term *motive = term_lam("_", term_bool(), term_nat());
    return term_lam("b", term_bool(),
                    term_boolrec(motive, term_zero(), term_succ(term_zero()), term_var("b")));
}

// Nat -> Bool: 0 |-> true, S _ |-> false.
static Term *mk_nat_to_bool(void)
{
    Term *motive = term_lam("_", term_nat(), term_bool());
    Term *step = term_lam("k", term_nat(), term_lam("acc", term_bool(), term_false()));
    return term_lam("n", term_nat(),
                    term_natrec(motive, term_true(), step, term_var("n")));
}

// Consumes `t`; normalises it and compares the printed normal form.
static void expect_nf(Term *t, const char *want, const char *what)
{
    Term *nf = kernel_normalize(t);
    char *s = nf ? term_to_str(nf) : NULL;
    ok(s && strcmp(s, want) == 0, what, s ? s : "(no normal form)");
    free(s);
    term_free(nf);
    term_free(t);
}

static bool typed(Term *t, Term *expected, const char *what)
{
    char *err = NULL;
    bool yes = kernel_has_type(t, expected, &err);
    ok(yes, what, err);
    free(err);
    term_free(t);
    term_free(expected);
    return yes;
}

static void not_typed(Term *t, Term *expected, const char *what)
{
    char *err = NULL;
    bool yes = kernel_has_type(t, expected, &err);
    ok(!yes, what, NULL);
    free(err);
    term_free(t);
    term_free(expected);
}

int main(void)
{
    // ------------------------------------------------------------------ (1)
    // Univalence computation: transport(ua(not), true) == not true == false.
    {
        Term *notf = mk_not();
        typed(term_copy(notf), term_pi("_", term_bool(), term_bool()),
              "not : Bool -> Bool");

        Term *equiv = term_pair(term_copy(notf),
                                term_pair(term_copy(notf), term_triv()));
        Term *path = term_ua(term_bool(), term_bool(), equiv);

        typed(term_copy(path), term_path(term_sort(0), term_bool(), term_bool()),
              "ua(not) : Path(Type, Bool, Bool)");

        typed(term_transport(term_copy(path), term_true()), term_bool(),
              "transport(ua(not), true) : Bool");
        expect_nf(term_transport(term_copy(path), term_true()),
                  "false", "transport(ua(not), true) computes to false");
        expect_nf(term_transport(term_copy(path), term_false()),
                  "true", "transport(ua(not), false) computes to true");

        // The type at the endpoint is Bool, not Nat.
        not_typed(term_transport(term_copy(path), term_true()), term_nat(),
                  "transport along Path(Type,Bool,Bool) is not a Nat");

        term_free(notf);
        term_free(path);
    }

    // ------------------------------------------------------------------ (2)
    // Regularity: transport along a constant path is the identity.
    {
        typed(term_transport(term_plam(term_bool()), term_true()), term_bool(),
              "transport along a constant path : Bool");
        expect_nf(term_transport(term_plam(term_bool()), term_true()),
                  "true", "transport(plam Bool, true) computes to true");

        typed(term_plam(term_true()), term_path(term_bool(), term_true(), term_true()),
              "plam(true) : Path(Bool, true, true)");
    }

    // ------------------------------------------------------------------ (3)
    // A real type-changing path: Bool = Nat. Transporting gives Nat, and using
    // the result at Bool must be rejected by the checker.
    {
        Term *equiv = term_pair(mk_bool_to_nat(),
                                term_pair(mk_nat_to_bool(), term_triv()));
        Term *path = term_ua(term_bool(), term_nat(), equiv);

        typed(term_transport(term_copy(path), term_true()), term_nat(),
              "transport along Bool=Nat gives Nat");
        not_typed(term_transport(term_copy(path), term_true()), term_bool(),
                  "the same transported element is rejected at Bool");
        expect_nf(term_transport(term_copy(path), term_true()),
                  "0", "transport(ua(Bool->Nat), true) computes to 0");

        // Endpoints of the univalent path.
        expect_nf(term_papp(term_copy(path), term_i0()), "Bool",
                  "papp(ua(Bool,Nat,e), i0) is Bool");
        expect_nf(term_papp(term_copy(path), term_i1()), "Nat",
                  "papp(ua(Bool,Nat,e), i1) is Nat");

        term_free(path);
    }

    // ------------------------------------------------------------------ (4)
    // Path application: constant paths and ill-typed uses.
    {
        Term *p = term_plam(term_true());
        expect_nf(term_papp(term_copy(p), term_i0()), "true", "papp(plam(true), i0) == true");
        expect_nf(term_papp(term_copy(p), term_i1()), "true", "papp(plam(true), i1) == true");
        term_free(p);

        not_typed(term_papp(term_true(), term_i0()), term_bool(),
                  "path application on a non-path is rejected");

        // Wrong endpoint type for a path type.
        not_typed(term_plam(term_true()), term_path(term_bool(), term_true(), term_zero()),
                  "Path(Bool, true, 0) is rejected");
    }

    printf(failures ? "\nCUBICAL: %d failures\n" : "\nCUBICAL: all checks passed\n", failures);
    return failures ? 1 : 0;
}
