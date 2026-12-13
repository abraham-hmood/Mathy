#define _GNU_SOURCE
#include <algebra/algebra.h>
#include <algebra/f4.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void term(MPoly *p, int64_t num, int64_t den, const uint32_t *exp)
{
    BigRat *c = bq_from_i64(num, den);
    mp_add_term(p, c, exp);
    bq_free(c);
}

static int cmp_str(const void *a, const void *b)
{
    return strcmp(*(char *const *) a, *(char *const *) b);
}

static char **as_set(MPolyList *l)
{
    char **s = (char **) malloc((l->count ? l->count : 1) * sizeof(char *));
    for (size_t i = 0; i < l->count; i++) s[i] = mp_to_str(l->polys[i]);
    qsort(s, l->count, sizeof(char *), cmp_str);
    return s;
}

static void free_set(char **s, size_t n)
{
    for (size_t i = 0; i < n; i++) free(s[i]);
    free(s);
}

static bool same_set(MPolyList *a, MPolyList *b)
{
    if (a->count != b->count) return false;
    char **sa = as_set(a), **sb = as_set(b);
    bool ok = true;
    for (size_t i = 0; i < a->count; i++)
        if (strcmp(sa[i], sb[i]) != 0) ok = false;
    free_set(sa, a->count);
    free_set(sb, b->count);
    return ok;
}

// Same ideal: every element of a reduces to zero modulo b and vice versa.
static bool same_ideal(MPolyList *a, MPolyList *b)
{
    for (size_t i = 0; i < a->count; i++)
    {
        MPoly *r = NULL;
        mp_divmod(a->polys[i], b->polys, b->count, NULL, &r);
        bool zero = (r->count == 0);
        mp_free(r);
        if (!zero) return false;
    }
    for (size_t i = 0; i < b->count; i++)
    {
        MPoly *r = NULL;
        mp_divmod(b->polys[i], a->polys, a->count, NULL, &r);
        bool zero = (r->count == 0);
        mp_free(r);
        if (!zero) return false;
    }
    return true;
}

static void print_basis(const char *label, MPolyList *gb)
{
    printf("  %s:", label);
    if (gb->count == 0) printf(" {}");
    for (size_t i = 0; i < gb->count; i++)
    {
        char *s = mp_to_str(gb->polys[i]);
        printf(" [%s]", s);
        free(s);
    }
    printf("\n");
}

// Runs F4 and F5 on the same generators and checks:
//   * both verify as reduced Groebner bases against the generators,
//   * both equal the Buchberger reference as sets.
static void check_system(const char *name, MPolyList *gens, MonomialOrder ord)
{
    // Reference basis must be computed in the *same* monomial order.
    MPolyList *conv = mp_list_new();
    for (size_t i = 0; i < gens->count; i++)
    {
        MPoly *c = mp_copy(gens->polys[i]);
        c->order = ord;
        mp_normalize(c);
        mp_list_push(conv, c);
    }
    MPolyList *ref = groebner_basis(conv);
    MPolyList *f4 = f4_groebner(gens, ord);
    MPolyList *f5 = f5_groebner(gens, ord);

    bool v4 = f4_verify_groebner(f4, gens);
    bool v5 = f4_verify_groebner(f5, gens);
    bool vref = f4_verify_groebner(ref, gens);
    // A reduced Groebner basis is unique for a fixed ideal and order, so when
    // both sides are reduced the bases must agree verbatim.  If the reference
    // Buchberger output is not fully reduced (it interreduces in a single pass)
    // the sets differ but the ideals still coincide.
    bool m4 = (vref ? same_set(f4, ref) : same_ideal(f4, ref));
    bool m5 = (vref ? same_set(f5, ref) : same_ideal(f5, ref));

    printf("%s (%s): f4=%zu f5=%zu ref=%zu verify4=%d verify5=%d verifyRef=%d match4=%d match5=%d\n",
           name,
           ord == MONO_LEX ? "lex" : (ord == MONO_GRLEX ? "grlex" : "grevlex"),
           f4->count, f5->count, ref->count, (int) v4, (int) v5, (int) vref, (int) m4, (int) m5);
    if (!v4) { printf("  FAIL f4 basis does not verify\n"); failures++; }
    if (!v5) { printf("  FAIL f5 basis does not verify\n"); failures++; }
    if (!m4) { printf("  FAIL f4 ideal differs from Buchberger\n"); failures++; }
    if (!m5) { printf("  FAIL f5 ideal differs from Buchberger\n"); failures++; }
    if (!same_set(f4, f5))
    {
        printf("  FAIL f4 and f5 reduced bases differ\n");
        failures++;
        print_basis("f4", f4);
        print_basis("f5", f5);
    }
    if (!v4 || !m4) print_basis("f4", f4);
    if (!v5 || !m5) print_basis("f5", f5);
    if (!vref) print_basis("ref (not reduced)", ref);

    mp_list_free(ref);
    mp_list_free(conv);
    mp_list_free(f4);
    mp_list_free(f5);
}

int main(void)
{
    const char xy[2][32] = { "x", "y" };
    const char xyz[3][32] = { "x", "y", "z" };

    // ---- 1. circle and line: {x^2 + y^2 - 1, x - y} -------------------
    {
        MPolyList *gens = mp_list_new();
        MPoly *f = mp_zero(2, xy, MONO_LEX);
        term(f, 1, 1, (uint32_t[16]) { 2, 0 });
        term(f, 1, 1, (uint32_t[16]) { 0, 2 });
        term(f, -1, 1, (uint32_t[16]) { 0, 0 });
        mp_normalize(f);
        MPoly *g = mp_zero(2, xy, MONO_LEX);
        term(g, 1, 1, (uint32_t[16]) { 1, 0 });
        term(g, -1, 1, (uint32_t[16]) { 0, 1 });
        mp_normalize(g);
        mp_list_push(gens, f);
        mp_list_push(gens, g);
        check_system("circle-line", gens, MONO_LEX);
        check_system("circle-line", gens, MONO_GREVLEX);
        mp_list_free(gens);
    }

    // ---- 2. cyclic-3: {x+y+z, xy+yz+zx, xyz-1} ------------------------
    {
        MPolyList *gens = mp_list_new();
        MPoly *f1 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f1, 1, 1, (uint32_t[16]) { 1, 0, 0 });
        term(f1, 1, 1, (uint32_t[16]) { 0, 1, 0 });
        term(f1, 1, 1, (uint32_t[16]) { 0, 0, 1 });
        mp_normalize(f1);

        MPoly *f2 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f2, 1, 1, (uint32_t[16]) { 1, 1, 0 });
        term(f2, 1, 1, (uint32_t[16]) { 0, 1, 1 });
        term(f2, 1, 1, (uint32_t[16]) { 1, 0, 1 });
        mp_normalize(f2);

        MPoly *f3 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f3, 1, 1, (uint32_t[16]) { 1, 1, 1 });
        term(f3, -1, 1, (uint32_t[16]) { 0, 0, 0 });
        mp_normalize(f3);

        mp_list_push(gens, f1);
        mp_list_push(gens, f2);
        mp_list_push(gens, f3);
        check_system("cyclic-3", gens, MONO_LEX);
        check_system("cyclic-3", gens, MONO_GREVLEX);
        mp_list_free(gens);
    }

    // ---- 3. unit ideal: {x*y - 1, x*y} -------------------------------
    {
        MPolyList *gens = mp_list_new();
        MPoly *f = mp_zero(2, xy, MONO_LEX);
        term(f, 1, 1, (uint32_t[16]) { 1, 1 });
        term(f, -1, 1, (uint32_t[16]) { 0, 0 });
        mp_normalize(f);
        MPoly *g = mp_zero(2, xy, MONO_LEX);
        term(g, 1, 1, (uint32_t[16]) { 1, 1 });
        mp_normalize(g);
        mp_list_push(gens, f);
        mp_list_push(gens, g);
        check_system("unit-ideal", gens, MONO_LEX);
        mp_list_free(gens);
    }

    // ---- 4. a system whose Buchberger run creates many pairs ----------
    {
        MPolyList *gens = mp_list_new();
        MPoly *f1 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f1, 1, 1, (uint32_t[16]) { 2, 0, 0 });
        term(f1, 1, 1, (uint32_t[16]) { 0, 2, 0 });
        term(f1, 1, 1, (uint32_t[16]) { 0, 0, 2 });
        term(f1, -1, 1, (uint32_t[16]) { 0, 0, 0 });
        mp_normalize(f1);

        MPoly *f2 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f2, 1, 1, (uint32_t[16]) { 2, 0, 0 });
        term(f2, 1, 1, (uint32_t[16]) { 0, 1, 0 });
        term(f2, -1, 1, (uint32_t[16]) { 0, 0, 1 });
        mp_normalize(f2);

        MPoly *f3 = mp_zero(3, xyz, MONO_GREVLEX);
        term(f3, 1, 1, (uint32_t[16]) { 1, 0, 0 });
        term(f3, -1, 1, (uint32_t[16]) { 0, 2, 0 });
        mp_normalize(f3);

        mp_list_push(gens, f1);
        mp_list_push(gens, f2);
        mp_list_push(gens, f3);
        check_system("pairs", gens, MONO_GREVLEX);
        check_system("pairs", gens, MONO_LEX);
        mp_list_free(gens);
    }

    // ---- 5. univariate + a redundant generator ------------------------
    {
        MPolyList *gens = mp_list_new();
        const char xx[1][32] = { "x" };

        MPoly *f1 = mp_zero(1, xx, MONO_LEX);
        term(f1, 1, 1, (uint32_t[16]) { 2, 0 });
        term(f1, -2, 1, (uint32_t[16]) { 0, 0 });
        mp_normalize(f1);

        MPoly *f2 = mp_zero(1, xx, MONO_LEX);
        term(f2, 1, 1, (uint32_t[16]) { 3, 0 });
        term(f2, -2, 1, (uint32_t[16]) { 1, 0 });
        mp_normalize(f2);

        MPoly *f3 = mp_zero(1, xx, MONO_LEX);
        term(f3, 1, 1, (uint32_t[16]) { 4, 0 });
        term(f3, -4, 1, (uint32_t[16]) { 0, 0 });
        mp_normalize(f3);

        mp_list_push(gens, f1);
        mp_list_push(gens, f2);
        mp_list_push(gens, f3);
        check_system("univariate", gens, MONO_LEX);
        mp_list_free(gens);
    }

    printf("\nF4: %s\n", failures ? "FAILURES" : "all checks passed");
    return failures ? 1 : 0;
}
