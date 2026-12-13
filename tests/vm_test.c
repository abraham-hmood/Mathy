#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sym/sym.h>
#include <vm/vm.h>
#include <lexicon/lexicon.h>
#include <tree/tree.h>
#include <compiler/compiler.h>

static int checks = 0, failures = 0;

static void check(bool cond, const char *what)
{
    checks++;
    if (!cond) { failures++; printf("FAIL: %s\n", what); }
    else printf("ok: %s\n", what);
}

static Sym *lookup(VM *vm, const char *name)
{
    for (size_t i = 0; i < vm->nvars; i++)
        if (strcmp(vm->vars[i].name, name) == 0) return vm->vars[i].value;
    return NULL;
}

int main(void)
{
    const char *src =
        "a = 1/3 + 1/6\n"
        "b = 0.25 + 0.75\n"
        "c = diff(x^3 + sin(x), x)\n"
        "d = (x + y)^2 - x^2 - 2*x*y - y^2\n"
        "e = [1, 2, 3]\n"
        "f = integrate(x*exp(x), x)\n"
        "g = prove((x + 1)^2 = x^2 + 2*x + 1)\n";

    Lexer *lexer = newLexer((String) src);
    ASTNode *ast = parseProgram(lexer);
    check(ast != NULL, "program parses");

    ByteBuffer *bb = compileAST(ast);
    check(bb && bb->size > 0, "program compiles");

    VM *vm = newVM();
    check(runBytecode(vm, bb), "program runs");

    Sym *a = lookup(vm, "a");
    Sym *want_a = sym_rat(1, 2);
    check(a && sym_equal(a, want_a), "1/3 + 1/6 = 1/2 exactly");
    sym_free(want_a);

    Sym *b = lookup(vm, "b");
    Sym *want_b = sym_int(1);
    check(b && sym_equal(b, want_b), "0.25 + 0.75 = 1 exactly (decimal literals are rational)");
    sym_free(want_b);

    Sym *c = lookup(vm, "c");
    check(c && sym_depends_on(c, "x"), "diff(x^3 + sin x, x) is non-constant");
    {
        Sym *df = sym_diff(c, "x");
        Sym *want = sym_add(sym_mul(sym_int(6), sym_var("x")), sym_neg(sym_func1("sin", sym_var("x"))));
        check(sym_equal(df, want), "second derivative is 6x - sin x");
        sym_free(df);
        sym_free(want);
    }

    Sym *d = lookup(vm, "d");
    check(d && sym_is_zero(d), "(x+y)^2 - x^2 - 2xy - y^2 simplifies to 0");

    Sym *e = lookup(vm, "e");
    check(e && e->kind == SYM_LIST && e->nargs == 3, "list literal builds a 3-element list");

    Sym *f = lookup(vm, "f");
    check(f != NULL, "integration returns a value");

    Sym *g = lookup(vm, "g");
    check(g && g->kind == SYM_FUNC && strcmp(g->name, "proved") == 0,
          "prove accepts the binomial identity");

    freeVM(vm);
    freeByteBuffer(bb);
    printf("\nVM: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
