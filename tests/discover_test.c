#define _GNU_SOURCE
#include <discover/discover.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void check(bool cond, const char *what)
{
    if (!cond)
    {
        printf("FAIL: %s\n", what);
        failures++;
    }
}

static void print_sym_line(const char *label, const Sym *s)
{
    char *str = sym_to_str(s);
    printf("  %-22s %s\n", label, str);
    free(str);
}

static bool holds_entry_value(const Sym *laws, const char *label, int expected)
{
    for (size_t i = 0; i < sym_nargs(laws); i++)
    {
        const Sym *e = sym_arg(laws, i);
        if (!e || !sym_is_func_named(e, "holds") || sym_nargs(e) != 2) continue;
        const Sym *name = sym_arg(e, 0);
        if (!name || !sym_is_var(name) || strcmp(sym_name(name), label) != 0) continue;
        bool ok = false;
        int64_t v = sym_to_i64(sym_arg(e, 1), &ok);
        return ok && (int) v == expected;
    }
    printf("FAIL: missing group law entry '%s'\n", label);
    failures++;
    return false;
}

int main(void)
{
    Sym *x = sym_var("x"), *y = sym_var("y"), *z = sym_var("z");

    // ---------------------------------------------------------------- saturation
    {
        const Sym *pair[2] = {
            discover_nadd(sym_ref(x), sym_ref(y)),
            discover_nadd(sym_ref(y), sym_ref(x))
        };
        Sym *eqs = discover_saturate(pair, 2, 4);
        print_sym_line("commutativity:", eqs);
        check(sym_nargs(eqs) >= 1, "saturation discovers x+y = y+x");
        sym_free(eqs);
    }
    {
        Sym *l = discover_nadd(discover_nadd(sym_ref(x), sym_ref(y)), sym_ref(z));
        Sym *r = discover_nadd(sym_ref(x), discover_nadd(sym_ref(y), sym_ref(z)));
        const Sym *pair[2] = { l, r };
        Sym *eqs = discover_saturate(pair, 2, 4);
        print_sym_line("associativity:", eqs);
        check(sym_nargs(eqs) >= 1, "saturation discovers (x+y)+z = x+(y+z)");
        sym_free(eqs);
    }
    {
        Sym *l = sym_mul(sym_ref(x), sym_add(sym_ref(y), sym_ref(z)));
        Sym *r = sym_add(sym_mul(sym_ref(x), sym_ref(y)), sym_mul(sym_ref(x), sym_ref(z)));
        const Sym *pair[2] = { l, r };
        Sym *eqs = discover_saturate(pair, 2, 4);
        print_sym_line("distributivity:", eqs);
        check(sym_nargs(eqs) >= 1, "saturation discovers x*(y+z) = x*y + x*z");
        sym_free(eqs);
    }

    // -------------------------------------------------- falsification: S_3 is not abelian
    {
        Sym *a = sym_var("a"), *b = sym_var("b");
        Sym *lhs = discover_nmul(sym_ref(a), sym_ref(b));
        Sym *rhs = discover_nmul(sym_ref(b), sym_ref(a));
        const char *vars[2] = { "a", "b" };
        Discovery *d = discover_test_identity(lhs, rhs, vars, 2, "S_n", 3);
        char *txt = discovery_to_str(d);
        printf("S_3 commutativity test:\n%s", txt);
        free(txt);
        check(!d->holds, "x*y == y*x is FALSIFIED in S_3");
        check(d->witness != NULL, "S_3 counterexample carries a witness");
        discovery_free(d);
        sym_free(lhs);
        sym_free(rhs);
        sym_free(a);
        sym_free(b);
    }

    // --------------------------------------- true laws in Z_7 and F_5
    {
        Sym *a = sym_var("a"), *b = sym_var("b"), *c = sym_var("c");
        const char *vars[3] = { "a", "b", "c" };

        Sym *lhs = sym_mul(sym_ref(a), sym_add(sym_ref(b), sym_ref(c)));
        Sym *rhs = sym_add(sym_mul(sym_ref(a), sym_ref(b)), sym_mul(sym_ref(a), sym_ref(c)));
        Discovery *d = discover_test_identity(lhs, rhs, vars, 3, "Z_n", 7);
        char *txt = discovery_to_str(d);
        printf("distributivity in Z_7:\n%s", txt);
        free(txt);
        check(d->holds, "distributivity HOLDS in Z_7");
        discovery_free(d);

        Sym *lhs2 = sym_mul(sym_ref(a), sym_add(sym_ref(b), sym_ref(c)));
        Sym *rhs2 = sym_add(sym_mul(sym_ref(a), sym_ref(b)), sym_mul(sym_ref(a), sym_ref(c)));
        Discovery *d2 = discover_test_identity(lhs2, rhs2, vars, 3, "F_p", 5);
        check(d2->holds, "distributivity HOLDS in F_5");
        discovery_free(d2);

        // x^2 == x fails in Z_5 (take x = 2)
        Sym *sq = sym_pow(sym_ref(a), sym_int(2));
        const char *one[1] = { "a" };
        Discovery *d3 = discover_test_identity(sq, sym_ref(a), one, 1, "Z_n", 5);
        char *txt3 = discovery_to_str(d3);
        printf("idempotence in Z_5:\n%s", txt3);
        free(txt3);
        check(!d3->holds, "x^2 == x is FALSIFIED in Z_5");
        discovery_free(d3);

        // Matrices do not commute over F_2.
        Sym *A = sym_var("A"), *B = sym_var("B");
        Sym *ml = discover_nmul(sym_ref(A), sym_ref(B));
        Sym *mr = discover_nmul(sym_ref(B), sym_ref(A));
        const char *mv[2] = { "A", "B" };
        Discovery *dm = discover_test_identity(ml, mr, mv, 2, "matrices", 2);
        char *tm = discovery_to_str(dm);
        printf("matrix commutativity over F_2:\n%s", tm);
        free(tm);
        check(!dm->holds, "AB == BA is FALSIFIED for 2x2 matrices over F_2");
        discovery_free(dm);

        // Boolean lattice idempotence holds.
        Discovery *db = discover_test_identity(sym_mul(sym_ref(x), sym_ref(x)),
                                               sym_ref(x), one, 1, "graphs", 2);
        check(db->holds, "x*x == x HOLDS in a boolean lattice");
        discovery_free(db);

        sym_free(A); sym_free(B);
        sym_free(a); sym_free(b); sym_free(c);
    }

    // ------------------------------------------------------ integer counterexample
    {
        Sym *lhs = sym_pow(sym_ref(x), sym_int(2));
        const char *vars[1] = { "x" };
        Discovery *d = discover_counterexample(lhs, sym_ref(x), vars, 1, 3);
        char *txt = discovery_to_str(d);
        printf("integer falsification of x^2 == x:\n%s", txt);
        free(txt);
        check(!d->holds, "x^2 == x falsified over integers");
        discovery_free(d);
    }

    // ------------------------------------------------------------- group laws
    {
        Sym *laws = discover_group_laws(4);
        printf("group law enumeration (%zu facts):\n", sym_nargs(laws));
        for (size_t i = 0; i < sym_nargs(laws); i++)
        {
            char *s = sym_to_str(sym_arg(laws, i));
            printf("  %s\n", s);
            free(s);
        }
        check(holds_entry_value(laws, "Z_4.associativity", 1), "Z_4 is associative");
        check(holds_entry_value(laws, "Z_4.commutativity", 1), "Z_4 is commutative");
        check(holds_entry_value(laws, "S_3.commutativity", 0), "S_3 is not commutative");
        check(holds_entry_value(laws, "S_3.associativity", 1), "S_3 is associative");
        check(holds_entry_value(laws, "S_4.inverses", 1), "S_4 has inverses");
        sym_free(laws);
    }

    // ---------------------------------------------------------- relation mining
    {
        Sym *e0 = sym_add(sym_ref(x), sym_ref(y));
        const Sym *ex[3] = { e0, x, y };
        const char *vars[2] = { "x", "y" };
        Sym *rels = discover_relations(ex, 3, vars, 2, 2);
        printf("mined relations (%zu):\n", sym_nargs(rels));
        for (size_t i = 0; i < sym_nargs(rels); i++)
        {
            char *s = sym_to_str(sym_arg(rels, i));
            printf("  %s\n", s);
            free(s);
        }
        check(sym_nargs(rels) >= 1, "relation mining finds x+y-x-y = 0");
        sym_free(rels);

        // A genuine identity: (x+1)^2 and x^2+2x+1 are linearly dependent.
        Sym *e1 = sym_pow(sym_add(sym_ref(x), sym_int(1)), sym_int(2));
        Sym *e2 = sym_add(sym_pow(sym_ref(x), sym_int(2)),
                          sym_add(sym_mul(sym_int(2), sym_ref(x)), sym_int(1)));
        const Sym *ex2[2] = { e1, e2 };
        Sym *rels2 = discover_relations(ex2, 2, vars, 1, 2);
        printf("mined relations for (x+1)^2 vs expanded (%zu):\n", sym_nargs(rels2));
        for (size_t i = 0; i < sym_nargs(rels2); i++)
        {
            char *s = sym_to_str(sym_arg(rels2, i));
            printf("  %s\n", s);
            free(s);
        }
        check(sym_nargs(rels2) >= 1, "relation mining finds (x+1)^2 = x^2+2x+1");
        sym_free(rels2);
    }

    // -------------------------------------------------------------- identity check
    {
        Sym *e = sym_simplify(sym_sub(sym_add(sym_ref(x), sym_ref(y)),
                                      sym_add(sym_ref(x), sym_ref(y))));
        check(sym_is_zero(e), "x+y-(x+y) simplifies to 0");
        sym_free(e);
    }

    sym_free(x);
    sym_free(y);
    sym_free(z);

    printf(failures ? "\nDISCOVER: %d failures\n" : "\nDISCOVER: all checks passed\n", failures);
    return failures ? 1 : 0;
}
