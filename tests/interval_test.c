#define _GNU_SOURCE
#include <cas/interval_eval.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;

static void ok(bool cond, const char *what)
{
    if (!cond) { printf("FAIL %s\n", what); failures++; }
}

static BigRat *q(int64_t n, int64_t d) { return bq_from_i64(n, d); }

static QIv *iv_i(int64_t a, int64_t b)
{
    return qiv_from_rats(q(a, 1), q(b, 1));
}

static void expect_inside(const QIv *inner, const QIv *outer, const char *what)
{
    BigRat *il = NULL, *ih = NULL, *ol = NULL, *oh = NULL;
    qiv_endpoints(inner, &il, &ih);
    qiv_endpoints(outer, &ol, &oh);
    bool c = bq_cmp(ol, il) <= 0 && bq_cmp(oh, ih) >= 0;
    if (!c)
    {
        char *a = qiv_to_str(inner), *b = qiv_to_str(outer);
        printf("FAIL %s: %s not inside %s\n", what, a, b);
        free(a); free(b);
        failures++;
    }
    bq_free(il); bq_free(ih); bq_free(ol); bq_free(oh);
}

static void inside_ints(const QIv *inner, int64_t a, int64_t b, const char *what)
{
    QIv *box = iv_i(a, b);
    expect_inside(inner, box, what);
    qiv_free(box);
}

static int cmp_q(const BigRat *a, int64_t n, int64_t d)
{
    BigRat *b = q(n, d);
    int c = bq_cmp(a, b);
    bq_free(b);
    return c;
}

static Sym *vx(void) { return sym_var("x"); }

int main(void)
{
    QIv *x12 = iv_i(1, 2);
    QIv *x01 = iv_i(0, 1);
    QIv *xm11 = iv_i(-1, 1);
    QIv *x02 = iv_i(0, 2);
    QIv *wide = iv_i(-10, 10);
    QIv *p0 = iv_i(0, 0);
    QIv *p1 = iv_i(1, 1);
    QIv *p2 = iv_i(2, 2);
    QIv *p3 = iv_i(3, 3);
    QIv *half = qiv_from_rats(q(1, 2), q(1, 2));

    // x^2 on [1,2] = [1,4], positive.
    Sym *sq = sym_pow(vx(), sym_int(2));
    QIv *r = NULL;
    ok(ive_eval(sq, "x", x12, &r), "eval x^2 on [1,2]");
    if (r)
    {
        inside_ints(r, 1, 4, "x^2 [1,2] <= [1,4]");
        BigRat *lo = NULL, *hi = NULL;
        qiv_endpoints(r, &lo, &hi);
        ok(cmp_q(lo, 1, 1) == 0 && cmp_q(hi, 4, 1) == 0, "x^2 [1,2] is exactly [1,4]");
        bq_free(lo); bq_free(hi);
    }
    int s = 0;
    ok(ive_sign(sq, "x", x12, &s) && s == 1, "x^2 positive on [1,2]");
    qiv_free(r);

    // 1/x on [1,2] = [1/2, 1].
    Sym *inv = sym_div(sym_int(1), vx());
    r = NULL;
    ok(ive_eval(inv, "x", x12, &r), "eval 1/x on [1,2]");
    if (r)
    {
        QIv *box = qiv_from_rats(q(1, 2), q(1, 1));
        expect_inside(r, box, "1/x [1,2] <= [1/2,1]");
        qiv_free(box);
    }
    qiv_free(r);

    // x^2 - 2 straddles zero on [1,2].
    Sym *sq2 = sym_sub(sym_pow(vx(), sym_int(2)), sym_int(2));
    ok(!ive_sign(sq2, "x", x12, &s), "x^2-2 sign undecided on [1,2]");

    // sin point evaluation is contained in the interval enclosure.
    Sym *sn = sym_func1("sin", vx());
    QIv *si = NULL;
    ok(ive_eval(sn, "x", x01, &si), "eval sin on [0,1]");
    QIv *sp = NULL;
    ok(ive_eval(sn, "x", half, &sp), "eval sin at 1/2");
    if (si && sp) expect_inside(sp, si, "sin(1/2) inside sin([0,1])");
    if (sp) inside_ints(sp, 0, 1, "sin(1/2) in [0,1]");
    qiv_free(si); qiv_free(sp);

    // exp on [0,1] contains 5/2.
    Sym *ex = sym_func1("exp", vx());
    QIv *ei = NULL;
    ok(ive_eval(ex, "x", x01, &ei), "eval exp on [0,1]");
    if (ei)
    {
        BigRat *pt = q(5, 2);
        QIv *p5 = qiv_point_rat(pt);
        expect_inside(p5, ei, "exp([0,1]) contains 5/2");
        qiv_free(p5);
        bq_free(pt);
    }
    qiv_free(ei);

    // log refuses an interval containing 0.
    Sym *lg = sym_func1("log", vx());
    QIv *bad = NULL;
    ok(!ive_eval(lg, "x", xm11, &bad), "log refused on [-1,1]");
    ok(!ive_eval(lg, "x", x01, &bad), "log refused on [0,1]");
    ok(ive_eval(lg, "x", x12, &bad), "log accepted on [1,2]");
    qiv_free(bad);
    bad = NULL;

    // Division by an interval containing 0 is refused.
    ok(!ive_eval(inv, "x", xm11, &bad), "1/x refused on [-1,1]");

    // x^2 + 1 > 0 on [-10, 10].
    Sym *pos = sym_add(sym_pow(vx(), sym_int(2)), sym_int(1));
    ok(ive_certify_positive(pos, "x", wide), "x^2+1 > 0 on [-10,10]");
    ok(ive_certify_nonnegative(pos, "x", wide), "x^2+1 >= 0 on [-10,10]");

    // sqrt(2) enclosure: 1.4 < sqrt(2) < 1.42.
    Sym *rt = sym_pow(vx(), sym_rat(1, 2));
    QIv *rs = NULL;
    ok(ive_eval(rt, "x", p2, &rs), "eval sqrt at 2");
    if (rs)
    {
        BigRat *lo = NULL, *hi = NULL;
        qiv_endpoints(rs, &lo, &hi);
        ok(cmp_q(lo, 14, 10) > 0 && cmp_q(hi, 142, 100) < 0, "sqrt(2) in (1.4, 1.42)");
        bq_free(lo); bq_free(hi);
    }
    qiv_free(rs);

    // tan is refused across its pole and accepted away from it.
    Sym *tn = sym_func1("tan", vx());
    QIv *ti = NULL;
    ok(!ive_eval(tn, "x", x02, &ti), "tan refused across pi/2");
    ok(ive_eval(tn, "x", x01, &ti), "tan accepted on [0,1]");
    qiv_free(ti);
    ti = NULL;

    // atan(1) = pi/4: 0.78 < atan(1) < 0.79.
    Sym *at = sym_func1("atan", vx());
    QIv *ai = NULL;
    ok(ive_eval(at, "x", p1, &ai), "eval atan at 1");
    if (ai)
    {
        BigRat *lo = NULL, *hi = NULL;
        qiv_endpoints(ai, &lo, &hi);
        ok(cmp_q(lo, 78, 100) > 0 && cmp_q(hi, 79, 100) < 0, "atan(1) in (0.78, 0.79)");
        bq_free(lo); bq_free(hi);
    }
    qiv_free(ai);

    // Relation decision.
    Sym *lt = sym_rel("<", sym_pow(vx(), sym_int(2)), sym_int(5));
    ok(ive_rel(lt, "x", x02) == 1, "x^2 < 5 proved on [0,2]");
    Sym *lt3 = sym_rel("<", sym_pow(vx(), sym_int(2)), sym_int(3));
    ok(ive_rel(lt3, "x", x02) == -1, "x^2 < 3 undecided on [0,2]");
    Sym *eq = sym_rel("=", sym_pow(vx(), sym_int(2)), sym_int(4));
    ok(ive_rel(eq, "x", p2) == 1, "x^2 = 4 true at x=2");
    ok(ive_rel(eq, "x", p3) == 0, "x^2 = 4 false at x=3");

    // A free variable other than the bound is refused.
    Sym *other = sym_add(vx(), sym_var("y"));
    QIv *o = NULL;
    ok(!ive_eval(other, "x", x12, &o), "free variable y refused");

    // cos enclosure contains cos(0) = 1.
    Sym *cs = sym_func1("cos", vx());
    QIv *ci = NULL;
    ok(ive_eval(cs, "x", p0, &ci), "eval cos at 0");
    if (ci)
    {
        BigRat *pt = q(1, 1);
        QIv *one = qiv_point_rat(pt);
        expect_inside(one, ci, "cos(0) = 1");
        qiv_free(one);
        bq_free(pt);
    }
    qiv_free(ci);

    // sinh/tanh sanity: sinh(1) in (1,2); tanh(1) in (0,1).
    Sym *sh = sym_func1("sinh", vx());
    Sym *th = sym_func1("tanh", vx());
    QIv *one_iv = p1;
    QIv *shv = NULL, *thv = NULL;
    ok(ive_eval(sh, "x", one_iv, &shv), "eval sinh at 1");
    ok(ive_eval(th, "x", one_iv, &thv), "eval tanh at 1");
    if (shv) inside_ints(shv, 1, 2, "sinh(1) in (1,2)");
    if (thv) inside_ints(thv, 0, 1, "tanh(1) in (0,1)");
    qiv_free(shv); qiv_free(thv);

    sym_free(sq); sym_free(inv); sym_free(sq2); sym_free(sn); sym_free(ex);
    sym_free(lg); sym_free(pos); sym_free(rt); sym_free(tn); sym_free(at);
    sym_free(lt); sym_free(lt3); sym_free(eq); sym_free(other); sym_free(cs);
    sym_free(sh); sym_free(th);
    qiv_free(x12); qiv_free(x01); qiv_free(xm11); qiv_free(x02);
    qiv_free(wide); qiv_free(p0); qiv_free(p1); qiv_free(p2); qiv_free(p3); qiv_free(half);
    ive_cleanup();

    printf(failures ? "\nINTERVAL: %d failures\n" : "\nINTERVAL: all checks passed\n", failures);
    return failures ? 1 : 0;
}
