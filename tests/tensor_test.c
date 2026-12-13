#define _GNU_SOURCE
#include <tensor/tensor.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int failures = 0;

static void check(bool cond, const char *what)
{
    if (!cond) { printf("FAIL: %s\n", what); failures++; }
    else printf("ok: %s\n", what);
}

static Sym *s(const char *n) { return sym_var(n); }
static Sym *num(int v) { return sym_int(v); }

static bool tensor_is_zero(const Tensor *t)
{
    for (size_t i = 0; i < tensor_dim(t); i++)
        (void) i;
    // components are private; probe through the public index API
    size_t n = tensor_dim(t);
    size_t rank = tensor_rank(t);
    size_t total = 1;
    for (size_t i = 0; i < rank; i++) total *= n;
    size_t idx[4] = {0, 0, 0, 0};
    for (size_t flat = 0; flat < total; flat++)
    {
        size_t rem = flat;
        for (size_t k = rank; k-- > 0;)
        {
            idx[k] = rem % n;
            rem /= n;
        }
        Sym *c = tensor_component(t, idx);
        if (c && !sym_is_zero(c)) return false;
    }
    return true;
}

static Sym *at(const Tensor *t, size_t a, size_t b, size_t c)
{
    size_t idx[3] = { a, b, c };
    return tensor_component(t, idx);
}

static Sym *at2(const Tensor *t, size_t a, size_t b)
{
    size_t idx[2] = { a, b };
    return tensor_component(t, idx);
}

static double seconds_since(clock_t start)
{
    return (double) (clock() - start) / CLOCKS_PER_SEC;
}

int main(void)
{
    // ------------------------------------------------------------------
    // 1. Euclidean plane
    // ------------------------------------------------------------------
    {
        Sym **gcomp = (Sym **) malloc(2 * sizeof(Sym *));
        gcomp[0] = num(1);
        gcomp[1] = num(1);
        const char *coords[2] = { "x", "y" };
        Tensor *g = tensor_metric_diag(2, gcomp, coords);
        Tensor *gamma = tensor_christoffel(g);
        check(gamma != NULL && tensor_is_zero(gamma), "Euclidean Christoffel symbols vanish");
        Tensor *R = tensor_riemann(g);
        check(R != NULL && tensor_is_zero(R), "Euclidean Riemann tensor vanishes");
        Tensor *Ric = tensor_ricci(g);
        check(Ric != NULL && tensor_is_zero(Ric), "Euclidean Ricci tensor vanishes");
        Sym *scalar = tensor_ricci_scalar(g);
        check(scalar && sym_is_zero(scalar), "Euclidean Ricci scalar vanishes");
        tensor_free(gamma);
        tensor_free(R);
        tensor_free(Ric);
        sym_free(scalar);
        tensor_free(g);
    }

    // ------------------------------------------------------------------
    // 2. Polar coordinates: diag(1, r^2)
    // ------------------------------------------------------------------
    {
        Sym *r = s("r");
        Sym **gcomp = (Sym **) malloc(2 * sizeof(Sym *));
        gcomp[0] = num(1);
        gcomp[1] = sym_pow(sym_ref(r), num(2));
        const char *coords[2] = { "r", "phi" };
        Tensor *g = tensor_metric_diag(2, gcomp, coords);
        Tensor *gamma = tensor_christoffel(g);

        Sym *g_r_phiphi = at(gamma, 0, 1, 1);
        Sym *g_phi_rphi = at(gamma, 1, 0, 1);
        char *a = sym_to_str(g_r_phiphi);
        char *b = sym_to_str(g_phi_rphi);
        printf("  Gamma^r_phiphi = %s, Gamma^phi_rphi = %s\n", a, b);
        Sym *neg_r = sym_neg(sym_ref(r));
        Sym *expect_phi = sym_div(num(1), sym_ref(r));
        check(sym_equal(g_r_phiphi, neg_r), "polar Gamma^r_phiphi = -r");
        check(sym_equal(g_phi_rphi, expect_phi), "polar Gamma^phi_rphi = 1/r");
        free(a); free(b);
        sym_free(neg_r);
        sym_free(expect_phi);

        Tensor *R = tensor_riemann(g);
        check(R != NULL && tensor_is_zero(R), "polar Riemann tensor vanishes (flat plane)");
        tensor_free(R);
        tensor_free(gamma);
        tensor_free(g);
        sym_free(r);
    }

    // ------------------------------------------------------------------
    // 3. Schwarzschild: Ricci flat, Kretschmann = 48 rs^2 / r^6
    // ------------------------------------------------------------------
    {
        Sym *rs = s("rs"), *r = s("r"), *theta = s("theta"), *phi = s("phi");
        Sym *tt = sym_sub(num(1), sym_div(sym_ref(rs), sym_ref(r)));
        Sym *rr = sym_div(num(-1), sym_sub(num(1), sym_div(sym_ref(rs), sym_ref(r))));
        Sym *thth = sym_neg(sym_pow(sym_ref(r), num(2)));
        Sym *phiphi = sym_neg(sym_mul(sym_pow(sym_ref(r), num(2)),
                                      sym_pow(sym_func1("sin", sym_ref(theta)), num(2))));
        Sym **gcomp = (Sym **) malloc(4 * sizeof(Sym *));
        gcomp[0] = tt; gcomp[1] = rr; gcomp[2] = thth; gcomp[3] = phiphi;
        const char *coords[4] = { "t", "r", "theta", "phi" };
        Tensor *g = tensor_metric_diag(4, gcomp, coords);

        clock_t t0 = clock();
        Tensor *Ric = tensor_ricci(g);
        printf("  Ricci computed in %.2fs\n", seconds_since(t0));
        check(Ric != NULL && tensor_is_zero(Ric), "Schwarzschild Ricci tensor is exactly zero");

        Tensor *E = tensor_einstein(g);
        check(E != NULL && tensor_is_zero(E), "Schwarzschild Einstein tensor is zero");
        tensor_free(E);

        t0 = clock();
        Sym *scalar = tensor_ricci_scalar(g);
        printf("  Ricci scalar computed in %.2fs: %s\n", seconds_since(t0),
               (char *) (char *) ({ static char *tmp; tmp = sym_to_str(scalar); tmp; }));
        check(scalar && sym_is_zero(scalar), "Schwarzschild Ricci scalar is zero");

        t0 = clock();
        Sym *K = tensor_kretschmann(g);
        printf("  Kretschmann computed in %.2fs\n", seconds_since(t0));
        // Standard result: K = 48 M^2 / r^6 with M = rs/2, i.e. 12 rs^2/r^6.
        Sym *expectK = sym_div(sym_mul(num(12), sym_pow(sym_ref(rs), num(2))),
                               sym_pow(sym_ref(r), num(6)));
        check(K && sym_equal(K, expectK), "Kretschmann scalar = 12 rs^2 / r^6 (= 48 M^2/r^6)");

        tensor_free(Ric);
        sym_free(scalar);
        sym_free(K);
        sym_free(expectK);
        tensor_free(g);
        sym_free(rs); sym_free(r); sym_free(theta); sym_free(phi);
    }

    // ------------------------------------------------------------------
    // 4. Exterior calculus: d(d omega) = 0 and wedge antisymmetry
    // ------------------------------------------------------------------
    {
        Sym *x = s("x"), *y = s("y"), *z = s("z");
        Sym **gcomp = (Sym **) malloc(3 * sizeof(Sym *));
        gcomp[0] = num(1); gcomp[1] = num(1); gcomp[2] = num(1);
        const char *coords[3] = { "x", "y", "z" };
        Tensor *g = tensor_metric_diag(3, gcomp, coords);

        bool lower[1] = { false };
        Sym **acomp = (Sym **) malloc(3 * sizeof(Sym *));
        acomp[0] = sym_mul(sym_ref(y), sym_ref(z));   // A_x = y z
        acomp[1] = sym_mul(sym_ref(z), sym_ref(x));   // A_y = z x
        acomp[2] = sym_mul(sym_ref(x), sym_ref(y));   // A_z = x y
        Tensor *A = tensor_new("A", 3, 1, lower, acomp);

        char *why = NULL;
        bool d2 = tensor_exterior_derivative_squared_zero(A, g, &why);
        printf("  d^2 check: %s\n", why ? why : "(exactly zero)");
        check(d2, "d(d(omega)) = 0 for a 1-form");
        free(why);

        bool lower1[1] = { false };
        Sym **alpha_c = (Sym **) malloc(3 * sizeof(Sym *));
        alpha_c[0] = num(1); alpha_c[1] = num(0); alpha_c[2] = num(0);
        Tensor *alpha = tensor_new("alpha", 3, 1, lower1, alpha_c);
        Sym **beta_c = (Sym **) malloc(3 * sizeof(Sym *));
        beta_c[0] = num(0); beta_c[1] = num(1); beta_c[2] = num(0);
        Tensor *beta = tensor_new("beta", 3, 1, lower1, beta_c);

        Tensor *w1 = tensor_wedge(alpha, beta);
        Tensor *w2 = tensor_wedge(beta, alpha);
        bool anti = true;
        for (size_t i = 0; i < 3; i++)
            for (size_t j = 0; j < 3; j++)
            {
                Sym *a1 = at2(w1, i, j);
                Sym *a2 = at2(w2, i, j);
                Sym *sum = sym_add(sym_ref(a1), sym_ref(a2));
                if (!sym_is_zero(sym_simplify(sum))) anti = false;
                sym_free(sum);
            }
        check(anti, "wedge antisymmetry: dx^dy = -dy^dx");

        // d of the 2-form dx^dy is zero (constant coefficients)
        char *why2 = NULL;
        check(tensor_is_closed(w1, g, &why2), "d(dx ^ dy) = 0");
        free(why2);

        tensor_free(w1); tensor_free(w2);
        tensor_free(alpha); tensor_free(beta);
        tensor_free(A); tensor_free(g);
        sym_free(x); sym_free(y); sym_free(z);
    }

    // ------------------------------------------------------------------
    // 4b. Metric compatibility, sphere curvature, Einstein tensor
    // ------------------------------------------------------------------
    {
        Sym *th = s("theta");
        Sym **gcomp = (Sym **) malloc(2 * sizeof(Sym *));
        gcomp[0] = num(1);
        gcomp[1] = sym_pow(sym_func1("sin", sym_ref(th)), num(2));
        const char *coords[2] = { "theta", "phi" };
        Tensor *g = tensor_metric_diag(2, gcomp, coords);

        // Unit 2-sphere: Ricci scalar R = 2, Ricci = (R/2) g, Einstein = 0.
        Sym *Rscalar = tensor_ricci_scalar(g);
        check(Rscalar && sym_equal(Rscalar, num(2)), "unit S^2 has Ricci scalar 2");
        Tensor *G = tensor_einstein(g);
        check(G != NULL && tensor_is_zero(G), "Einstein tensor vanishes in 2D");
        tensor_free(G);
        sym_free(Rscalar);

        // Metric compatibility: nabla g = 0.
        Tensor *nabla = tensor_covariant_derivative(g, g);
        check(nabla != NULL && tensor_is_zero(nabla), "covariant derivative of the metric is zero");
        tensor_free(nabla);
        tensor_free(g);
        sym_free(th);
    }

    // ------------------------------------------------------------------
    // 4c. Index gymnastics
    // ------------------------------------------------------------------
    {
        Sym *r = s("r");
        Sym **gcomp = (Sym **) malloc(2 * sizeof(Sym *));
        gcomp[0] = num(1);
        gcomp[1] = sym_pow(sym_ref(r), num(2));
        const char *coords[2] = { "r", "phi" };
        Tensor *g = tensor_metric_diag(2, gcomp, coords);

        bool lower[2] = { false, false };
        Sym **tcomp = (Sym **) malloc(4 * sizeof(Sym *));
        tcomp[0] = num(0); tcomp[1] = num(1);
        tcomp[2] = num(0); tcomp[3] = num(0);
        Tensor *T = tensor_new("T", 2, 2, lower, tcomp);

        Tensor *S = tensor_symmetrize(T, 0, 1);
        Tensor *A = tensor_antisymmetrize(T, 0, 1);
        Sym *half = sym_rat(1, 2);
        check(sym_equal(at2(S, 0, 1), half) && sym_equal(at2(S, 1, 0), half),
              "symmetrisation of e01 is (e01+e10)/2");
        Sym *neghalf = sym_rat(-1, 2);
        check(sym_equal(at2(A, 0, 1), half) && sym_equal(at2(A, 1, 0), neghalf),
              "antisymmetrisation of e01 is (e01-e10)/2");
        sym_free(half);
        sym_free(neghalf);

        // raise then lower round-trips a covector
        bool low1[1] = { false };
        Sym **vcomp = (Sym **) malloc(2 * sizeof(Sym *));
        vcomp[0] = num(1);
        vcomp[1] = sym_ref(r);
        Tensor *v = tensor_new("v", 2, 1, low1, vcomp);
        Tensor *vu = tensor_raise(v, 0, g);
        Tensor *vl = tensor_lower(vu, 0, g);
        check(tensor_equal(v, vl), "raising then lowering a covector is the identity");

        tensor_free(v); tensor_free(vu); tensor_free(vl);
        tensor_free(S); tensor_free(A); tensor_free(T); tensor_free(g);
        sym_free(r);
    }

    // ------------------------------------------------------------------
    // 4d. Lie derivative, contraction, lowered Riemann
    // ------------------------------------------------------------------
    {
        Sym *rs = s("rs"), *r = s("r"), *theta = s("theta");
        Sym **gcomp = (Sym **) malloc(4 * sizeof(Sym *));
        gcomp[0] = sym_sub(num(1), sym_div(sym_ref(rs), sym_ref(r)));
        gcomp[1] = sym_div(num(-1), sym_sub(num(1), sym_div(sym_ref(rs), sym_ref(r))));
        gcomp[2] = sym_neg(sym_pow(sym_ref(r), num(2)));
        gcomp[3] = sym_neg(sym_mul(sym_pow(sym_ref(r), num(2)),
                                  sym_pow(sym_func1("sin", sym_ref(theta)), num(2))));
        const char *coords[4] = { "t", "r", "theta", "phi" };
        Tensor *g = tensor_metric_diag(4, gcomp, coords);

        // d/dt is a Killing vector: the metric does not depend on t.
        bool up[1] = { true };
        Sym **vcomp = (Sym **) malloc(4 * sizeof(Sym *));
        vcomp[0] = num(1); vcomp[1] = num(0); vcomp[2] = num(0); vcomp[3] = num(0);
        Tensor *v = tensor_new("dt", 4, 1, up, vcomp);
        Tensor *Lv = tensor_lie_derivative(g, v, g);
        check(Lv != NULL && tensor_is_zero(Lv), "Lie derivative of Schwarzschild metric along d/dt vanishes");
        tensor_free(Lv);
        tensor_free(v);

        // R^a_bad contracted over the first and third slots is the Ricci tensor.
        Tensor *R = tensor_riemann(g);
        Tensor *C = tensor_contract(R, 0, 2);
        Tensor *Ric = tensor_ricci(g);
        check(C != NULL && Ric != NULL && tensor_equal(C, Ric),
              "contracting Riemann gives the Ricci tensor");
        tensor_free(C);
        tensor_free(Ric);

        // Lowered Riemann R_trtr = rs/r^3.
        Tensor *Rlow = tensor_riemann_lower(g);
        size_t idx[4] = { 0, 1, 0, 1 };
        Sym *trtr = tensor_component(Rlow, idx);
        Sym *expect = sym_div(sym_ref(rs), sym_pow(sym_ref(r), num(3)));
        check(trtr && sym_equal(trtr, expect), "lowered Riemann R_trtr = rs/r^3");
        sym_free(expect);
        tensor_free(Rlow);
        tensor_free(R);
        tensor_free(g);
        sym_free(rs); sym_free(r); sym_free(theta);
    }

    // ------------------------------------------------------------------
    // 5. Language bridge: OBJ round-trip and contraction
    // ------------------------------------------------------------------
    {
        Sym *r = s("r");
        Sym **gcomp = (Sym **) malloc(2 * sizeof(Sym *));
        gcomp[0] = num(1);
        gcomp[1] = sym_pow(sym_ref(r), num(2));
        const char *coords[2] = { "r", "phi" };
        Tensor *g = tensor_metric_diag(2, gcomp, coords);
        Sym *wrapped = tensor_as_sym(g); // takes ownership
        check(sym_is_obj(wrapped), "tensor wraps into a SYM_OBJ");
        Tensor *back = tensor_from_sym(wrapped);
        check(back != NULL && tensor_dim(back) == 2, "tensor unwraps from SYM_OBJ");
        char *desc = sym_to_str(wrapped);
        check(desc != NULL && strlen(desc) > 0, "tensor prints through the symbol layer");
        free(desc);
        sym_free(wrapped);
        sym_free(r);
    }

    printf(failures ? "\nTENSOR: %d failures\n" : "\nTENSOR: all checks passed\n", failures);
    return failures ? 1 : 0;
}
