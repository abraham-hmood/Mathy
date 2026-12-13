#define _GNU_SOURCE
#include <kernel/kernel.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void ok(bool cond, const char *what)
{
    if (!cond) { printf("FAIL: %s\n", what); failures++; }
}

static void okf(bool cond, const char *what, const char *detail)
{
    if (!cond) { printf("FAIL: %s (%s)\n", what, detail ? detail : ""); failures++; }
}

int main(void)
{
    char *err = NULL;

    // ---------------------------------------------------------------- (a)
    // Identity function type-checks and application reduces.
    Term *id = term_lam("x", term_nat(), term_var("x"));
    Term *idTy = term_pi("x", term_nat(), term_nat());
    okf(kernel_has_type(id, idTy, &err), "identity has type Nat -> Nat", err);
    free(err); err = NULL;

    Term *app = term_app(term_copy(id), term_succ(term_zero()));
    Term *nf = kernel_normalize(app);
    char *nfs = term_to_str(nf);
    okf(strcmp(nfs, "S 0") == 0, "identity application reduces", nfs);
    free(nfs);

    // Wrong type must be rejected.
    ok(!kernel_has_type(term_zero(), term_pi("x", term_nat(), term_nat()), &err),
       "zero is not a function");
    free(err); err = NULL;

    // ---------------------------------------------------------------- Sigma/Nat
    Term *sig = term_sigma("_", term_nat(), term_nat());
    Term *pair = term_pair(term_zero(), term_succ(term_zero()));
    okf(kernel_has_type(pair, sig, &err), "pair inhabits Nat * Nat", err);
    free(err); err = NULL;
    Term *fstnf = kernel_normalize(term_fst(term_copy(pair)));
    char *fs = term_to_str(fstnf);
    okf(strcmp(fs, "0") == 0, "fst of pair reduces", fs);
    free(fs);

    Term *motiveN = term_lam("_", term_nat(), term_nat());
    Term *step = term_lam("k", term_nat(), term_lam("_", term_nat(), term_succ(term_var("k"))));
    Term *rec = term_natrec(term_copy(motiveN), term_zero(), step, term_succ(term_zero()));
    okf(kernel_has_type(rec, term_nat(), &err), "natrec is well typed", err);
    free(err); err = NULL;
    Term *recnf = kernel_normalize(rec);
    char *rs = term_to_str(recnf);
    okf(strcmp(rs, "S 0") == 0, "natrec computes successor", rs);
    free(rs);

    // ---- J (equality elimination) and boolrec ----
    {
        // motive x e = Nat, base : Nat, proof : 0 = 0  =>  J : Nat, reducing to base.
        Term *motive = term_lam("x", term_nat(),
                                term_lam("e", term_eq(term_nat(), term_zero(), term_var("x")),
                                         term_nat()));
        Term *j = term_j(motive, term_zero(), term_zero(), term_zero(),
                         term_refl(term_zero()));
        okf(kernel_has_type(j, term_nat(), &err), "J is well typed", err);
        free(err); err = NULL;
        Term *jn = kernel_normalize(j);
        char *jns = term_to_str(jn);
        okf(strcmp(jns, "0") == 0, "J on refl reduces to the base case", jns);
        free(jns);
        term_free(jn);
        term_free(j);
    }
    {
        Term *mb = term_lam("_", term_bool(), term_nat());
        Term *br = term_boolrec(mb, term_zero(), term_succ(term_zero()), term_true());
        okf(kernel_has_type(br, term_nat(), &err), "boolrec is well typed", err);
        free(err); err = NULL;
        Term *bn = kernel_normalize(br);
        char *bns = term_to_str(bn);
        okf(strcmp(bns, "0") == 0, "boolrec on true selects the true branch", bns);
        free(bns);
        term_free(bn);
        term_free(br);
    }

    // ---------------------------------------------------------------- (b)-(e)
    Term *A = kernel_of_sym_prop(sym_var("A"));
    Term *B = kernel_of_sym_prop(sym_var("B"));

    // A -> A
    Term *goal = prop_implies(term_copy(A), term_copy(A));
    Term *pf = kernel_prove(goal, &err);
    okf(pf != NULL, "A -> A is provable", err);
    free(err); err = NULL;
    if (pf)
    {
        Proof *p = proof_check(goal, pf, &err);
        okf(proof_is_valid(p), "A -> A proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // A -> B -> A
    Term *goal2 = prop_implies(term_copy(A), prop_implies(term_copy(B), term_copy(A)));
    Term *pf2 = kernel_prove(goal2, &err);
    okf(pf2 != NULL, "A -> B -> A is provable", err);
    free(err); err = NULL;
    if (pf2)
    {
        Proof *p = proof_check(goal2, pf2, &err);
        okf(proof_is_valid(p), "A -> B -> A proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // (A and B) -> A
    Term *goal3 = prop_implies(prop_and(term_copy(A), term_copy(B)), term_copy(A));
    Term *pf3 = kernel_prove(goal3, &err);
    okf(pf3 != NULL, "(A and B) -> A is provable", err);
    free(err); err = NULL;
    if (pf3)
    {
        Proof *p = proof_check(goal3, pf3, &err);
        okf(proof_is_valid(p), "(A and B) -> A proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // A -> (A or B)
    Term *goal4 = prop_implies(term_copy(A), prop_or(term_copy(A), term_copy(B)));
    Term *pf4 = kernel_prove(goal4, &err);
    okf(pf4 != NULL, "A -> A or B is provable", err);
    free(err); err = NULL;
    if (pf4)
    {
        Proof *p = proof_check(goal4, pf4, &err);
        okf(proof_is_valid(p), "A -> A or B proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // A distribution law that needs case analysis: (A or B) -> (B or A)
    Term *goal5 = prop_implies(prop_or(term_copy(A), term_copy(B)),
                               prop_or(term_copy(B), term_copy(A)));
    Term *pf5 = kernel_prove(goal5, &err);
    okf(pf5 != NULL, "(A or B) -> (B or A) is provable", err);
    free(err); err = NULL;
    if (pf5)
    {
        Proof *p = proof_check(goal5, pf5, &err);
        okf(proof_is_valid(p), "(A or B) -> (B or A) proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // Ex falso: False -> A
    Term *goal6 = prop_implies(prop_false(), term_copy(A));
    Term *pf6 = kernel_prove(goal6, &err);
    okf(pf6 != NULL, "False -> A is provable", err);
    free(err); err = NULL;
    if (pf6)
    {
        Proof *p = proof_check(goal6, pf6, &err);
        okf(proof_is_valid(p), "False -> A proof verifies", err);
        proof_free(p);
        free(err); err = NULL;
    }

    // Universal instantiation: forall x:Nat, x = x
    {
        Term *g = prop_forall("x", term_nat(), prop_equal(term_nat(), term_var("x"), term_var("x")));
        Term *q = kernel_prove(g, &err);
        okf(q != NULL, "forall x, x = x is provable", err);
        free(err); err = NULL;
        if (q)
        {
            Proof *pp = proof_check(g, q, &err);
            okf(proof_is_valid(pp), "forall x, x = x verifies", err);
            free(err); err = NULL;
            proof_free(pp);
            term_free(q);
        }
        term_free(g);
    }

    // Modus ponens through a hypothesis: A -> (A -> False) -> False
    {
        Term *g = prop_implies(term_copy(A),
                               prop_implies(prop_implies(term_copy(A), prop_false()), prop_false()));
        Term *q = kernel_prove(g, &err);
        okf(q != NULL, "A -> (A -> False) -> False is provable", err);
        free(err); err = NULL;
        if (q)
        {
            Proof *pp = proof_check(g, q, &err);
            okf(proof_is_valid(pp), "modus ponens proof verifies", err);
            free(err); err = NULL;
            proof_free(pp);
            term_free(q);
        }
        term_free(g);
    }

    // Inference of an application type.
    {
        Term *t = kernel_infer(term_succ(term_zero()), &err);
        okf(t != NULL, "successor type can be inferred", err);
        free(err); err = NULL;
        if (t)
        {
            char *ts = term_to_str(t);
            okf(strcmp(ts, "Nat") == 0, "inferred type is Nat", ts);
            free(ts);
            term_free(t);
        }
        // Lambdas are checked, not inferred, in a bidirectional kernel.
        ok(kernel_infer(term_lam("x", term_nat(), term_var("x")), &err) == NULL,
           "unannotated lambda cannot be inferred");
        free(err); err = NULL;
    }

    // Relational atoms: (x < y) -> (x < y) is provable by assumption.
    {
        Sym *lt = sym_rel("<", sym_var("x"), sym_var("y"));
        Term *P = kernel_of_relation(lt);
        Term *g = prop_implies(term_copy(P), term_copy(P));
        Term *q = kernel_prove(g, &err);
        okf(q != NULL, "(x < y) -> (x < y) is provable", err);
        free(err); err = NULL;
        if (q)
        {
            Proof *pp = proof_check(g, q, &err);
            okf(proof_is_valid(pp), "relational assumption proof verifies", err);
            free(err); err = NULL;
            proof_free(pp);
            term_free(q);
        }
        term_free(g);
        term_free(P);
        sym_free(lt);
    }

    // ---------------------------------------------------------------- (f)
    // Invalid proof: apply a proof of A -> A to itself (needs an A).
    Term *idA = term_lam("x", term_copy(A), term_var("x"));
    Term *bad = term_app(term_copy(idA), term_copy(idA));
    Proof *badcheck = proof_check(goal, bad, &err);
    ok(!proof_is_valid(badcheck), "ill-typed proof is rejected");
    free(err); err = NULL;
    proof_free(badcheck);
    term_free(bad);
    term_free(idA);

    // Also: proving A from no hypotheses must fail.
    Term *unprovable = kernel_of_sym_prop(sym_var("Z"));
    Term *nope = kernel_prove(unprovable, &err);
    ok(nope == NULL, "an atomic goal with no hypotheses is not provable");
    free(err); err = NULL;
    if (nope) term_free(nope);
    term_free(unprovable);

    // ---------------------------------------------------------------- (g)
    Sym *lhs = sym_add(sym_int(2), sym_int(2));
    Sym *rhs = sym_int(4);
    Term *arith = kernel_prove_arithmetic(lhs, rhs, &err);
    okf(arith != NULL, "2+2=4 certificate is produced", err);
    free(err); err = NULL;
    if (arith)
    {
        Term *stmt = kernel_of_relation(sym_rel("=", sym_add(sym_int(2), sym_int(2)), sym_int(4)));
        Proof *p = proof_check(stmt, arith, &err);
        okf(proof_is_valid(p), "2+2=4 certificate verifies", err);
        free(err); err = NULL;
        proof_free(p);
        term_free(stmt);
    }

    Term *wrong = kernel_prove_arithmetic(sym_add(sym_int(2), sym_int(2)), sym_int(5), &err);
    ok(wrong == NULL, "2+2=5 is not certifiable");
    free(err); err = NULL;
    if (wrong) term_free(wrong);

    // Symbolic identity x + y = y + x reduces to the same canonical atom.
    Sym *x = sym_var("x");
    Sym *y = sym_var("y");
    Sym *suml = sym_add(sym_ref(x), sym_ref(y));
    Sym *sumr = sym_add(sym_ref(y), sym_ref(x));
    Term *comm = kernel_prove_arithmetic(suml, sumr, &err);
    okf(comm != NULL, "x+y = y+x certificate is produced", err);
    free(err); err = NULL;
    if (comm)
    {
        Term *stmt = kernel_of_relation(sym_rel("=", sym_add(sym_ref(x), sym_ref(y)),
                                                sym_add(sym_ref(y), sym_ref(x))));
        Proof *p = proof_check(stmt, comm, &err);
        okf(proof_is_valid(p), "x+y = y+x verifies", err);
        free(err); err = NULL;
        proof_free(p);
        term_free(stmt);
        term_free(comm);
    }
    sym_free(suml);
    sym_free(sumr);

    // ---------------------------------------------------------------- (h)
    // Malformed / ill-formed terms are rejected without crashing.
    ok(kernel_infer(term_app(term_zero(), term_zero()), &err) == NULL,
       "applying a numeral is rejected");
    free(err); err = NULL;

    Term *malformed = term_fst(term_zero());
    ok(kernel_infer(malformed, &err) == NULL, "fst of a numeral is rejected");
    free(err); err = NULL;

    Proof *nop = proof_check(term_nat(), term_pair(term_zero(), term_zero()), &err);
    ok(!proof_is_valid(nop), "pair is not a proof of Nat, rejected");
    free(err); err = NULL;
    proof_free(nop);

    // Unbound variable must be rejected.
    Term *unbound = term_var("nowhere");
    ok(kernel_infer(unbound, &err) == NULL, "unbound variable rejected");
    free(err); err = NULL;

    // ---------------------------------------------------------------- printing
    if (pf)
    {
        Proof *p = proof_check(goal, pf, &err);
        char *s = proof_to_str(p);
        ok(strstr(s, "verified") != NULL, "proof_to_str reports verification");
        free(s);
        proof_free(p);
        free(err); err = NULL;
        term_free(pf);
    }

    term_free(id);
    term_free(idTy);
    term_free(nf);
    term_free(pair);
    term_free(fstnf);
    term_free(motiveN);
    term_free(rec);
    term_free(recnf);
    term_free(A);
    term_free(B);
    term_free(goal);
    term_free(goal2);
    term_free(pf2);
    term_free(goal3);
    term_free(pf3);
    term_free(goal4);
    term_free(pf4);
    term_free(goal5);
    term_free(pf5);
    term_free(goal6);
    term_free(pf6);
    term_free(malformed);
    term_free(unbound);

    printf(failures ? "\nKERNEL: %d failures\n" : "\nKERNEL: all checks passed\n", failures);
    return failures ? 1 : 0;
}
