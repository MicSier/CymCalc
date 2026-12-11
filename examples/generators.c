// Generators of diffusions acting on polynomials.
//
// For dX = A(X) dt + B(X) dW the generator is
//     L f = A . grad f + 1/2 tr(D hess f),   D = B B^T,
// and E[f(X_t) | X_0 = x] = sum_k t^k / k! L^k f(x) for short times. When L
// maps polynomials of degree <= n into themselves (A of degree <= 1, D of
// degree <= 2), its matrix G on the monomials H(x) of degree <= n gives every
// moment exactly: E[p(X_t)] = H(x)^T exp(t G) p. For a Levy process L acts on
// x^n through the cumulants, L x^n = sum_k C(n, k) kappa_k x^(n-k).
//
// The models: CIR dX = (alpha - beta X) dt + sigma sqrt(X) dW, with Y = int X
// dt for bond prices; GBM; normal and lognormal SABR; Heston in log-price x
// and variance v; Merton's log-price with Gaussian jumps. The checks are the
// second milestone of the stochastic-algebra roadmap.

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION

#ifdef _WIN32
#include <windows.h>
#include "..\cymcalc.h"
#else
#include "../cymcalc.h"
#endif

void setup_utf8_console(void) {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
}

static ExprArena a;
static int checks = 0, failures = 0;

static ExprIndex sym(const char* name) { return expr_symbol(&a, name); }
static ExprIndex num(const char* value) { return expr_number(&a, value); }

static ExprIndex num_l(long v) {
    char s[32];
    snprintf(s, sizeof s, "%ld", v);
    return expr_number(&a, s);
}

// Pushes name^p.
static ExprIndex power(const char* name, long p) {
    sym(name);
    num_l(p);
    return expr_pow(&a);
}

static ExprIndex sub(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_sub(&a);
}

static void show(const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(&a, e);
    printf("\n");
}

static void report(const char* what, bool ok) {
    checks++;
    if (!ok) failures++;
    printf("check %s: %s\n", what, ok ? "ok" : "FAILED");
}

static bool is_zero(ExprIndex e) {
    size_t mark = expr_mark(&a);
    ExprIndex d = expr_expand(&a, e);
    bool ok = d != INVALID_INDEX && expr_type(&a, d) == EXPR_NUMBER && mpq_sgn(*expr_value(&a, d)) == 0;
    expr_reset(&a, mark);
    return ok;
}

static void check_equal(const char* what, ExprIndex x, ExprIndex y) {
    size_t mark = expr_mark(&a);
    report(what, is_zero(sub(x, y)));
    expr_reset(&a, mark);
}

// Entries of a generator matrix are expanded, so a zero entry is the number 0.
// The entries are walked from the last one back, one slice at a time.
static uint32_t nonzeros(ExprIndex M) {
    uint32_t n = expr_arity(&a, M), nz = 0;
    ExprIndex e = M - 1;
    for (uint32_t k = 0; k < n; k++) {
        if (expr_type(&a, e) != EXPR_NUMBER || mpq_sgn(*expr_value(&a, e)) != 0) nz++;
        if (k + 1 < n) e = expr_start(&a, e) - 1;
    }
    return nz;
}

// A model is pushed as vars, drift A and diffusion matrix D = B B^T.
typedef struct {
    ExprIndex vars, A, D;
} Model;

// CIR: A = alpha - beta x, D = sigma^2 x
static Model cir(void) {
    Model m;
    m.vars = sym("x");
    sym("alpha");
    num("-1");
    sym("beta");
    sym("x");
    expr_mul(&a, 3);
    m.A = expr_add(&a, 2);
    power("sigma", 2);
    sym("x");
    m.D = expr_mul(&a, 2);
    return m;
}

// CIR with Y = int X dt: A = [alpha - beta x; x], D = [sigma^2 x, 0; 0, 0]
static Model cir_integrated(void) {
    Model m;
    sym("x");
    sym("y");
    m.vars = expr_vector(&a, 2);
    sym("alpha");
    num("-1");
    sym("beta");
    sym("x");
    expr_mul(&a, 3);
    expr_add(&a, 2);
    sym("x");
    m.A = expr_vector(&a, 2);
    power("sigma", 2);
    sym("x");
    expr_mul(&a, 2);
    num("0");
    num("0");
    num("0");
    m.D = expr_matrix(&a, 2, 2);
    return m;
}

// GBM: A = mu S, D = sigma^2 S^2
static Model gbm(void) {
    Model m;
    m.vars = sym("S");
    sym("mu");
    sym("S");
    m.A = expr_mul(&a, 2);
    power("sigma", 2);
    power("S", 2);
    m.D = expr_mul(&a, 2);
    return m;
}

// rho nu al^2 F^b
static ExprIndex sabr_cross(int b) {
    sym("rho");
    sym("nu");
    power("al", 2);
    if (!b) return expr_mul(&a, 3);
    sym("F");
    return expr_mul(&a, 4);
}

// SABR in (F, al): dF = al F^b dW1, dal = nu al dW2, d<W1, W2> = rho dt
static Model sabr(int b) {
    Model m;
    sym("F");
    sym("al");
    m.vars = expr_vector(&a, 2);
    num("0");
    num("0");
    m.A = expr_vector(&a, 2);
    power("al", 2); // D = [al^2 F^2b, rho nu al^2 F^b; rho nu al^2 F^b, nu^2 al^2]
    if (b) {
        power("F", 2);
        expr_mul(&a, 2);
    }
    sabr_cross(b);
    sabr_cross(b);
    power("nu", 2);
    power("al", 2);
    expr_mul(&a, 2);
    m.D = expr_matrix(&a, 2, 2);
    return m;
}

// Heston in log-price x and variance v: A = [r - v/2; alpha - beta v],
// D = [v, rho sigma v; rho sigma v, sigma^2 v]
static Model heston(void) {
    Model m;
    sym("x");
    sym("v");
    m.vars = expr_vector(&a, 2);
    sym("r");
    num("-1/2");
    sym("v");
    expr_mul(&a, 2);
    expr_add(&a, 2);
    sym("alpha");
    num("-1");
    sym("beta");
    sym("v");
    expr_mul(&a, 3);
    expr_add(&a, 2);
    m.A = expr_vector(&a, 2);
    sym("v");
    sym("rho");
    sym("sigma");
    sym("v");
    expr_mul(&a, 3);
    sym("rho");
    sym("sigma");
    sym("v");
    expr_mul(&a, 3);
    power("sigma", 2);
    sym("v");
    expr_mul(&a, 2);
    m.D = expr_matrix(&a, 2, 2);
    return m;
}

// Is M[i][j] equal to the expression on top of the stack? Pops it.
static bool entry_is(ExprIndex M, uint32_t i, uint32_t j, size_t mark) {
    bool ok = is_zero(sub(expr_mat_entry(&a, M, i, j), a.used - 1));
    expr_reset(&a, mark);
    return ok;
}

static long binom(long n, long k) {
    long r = 1;
    for (long j = 1; j <= k; j++) r = r * (n - k + j) / j;
    return r;
}

int main(void) {
    setup_utf8_console();

    printf("----------------------------------------------------\n");
    printf(" The generator on monomials\n");
    printf("----------------------------------------------------\n");
    {
        Model m = cir();
        show("CIR drift A", m.A);
        show("CIR diffusion D", m.D);
        ExprIndex L3 = expr_generator(&a, power("x", 3), m.vars, m.A, m.D);
        show("L x^3", L3);
        num("3"); sym("alpha"); power("x", 2); expr_mul(&a, 3);
        num("3"); power("sigma", 2); power("x", 2); expr_mul(&a, 3);
        num("-3"); sym("beta"); power("x", 3); expr_mul(&a, 3);
        check_equal("CIR L x^3 = 3 alpha x^2 + 3 sigma^2 x^2 - 3 beta x^3", L3, expr_add(&a, 3));

        ExprIndex H = expr_monomials(&a, m.vars, 3);
        show("monomials of degree <= 3", H);
        ExprIndex c = expr_poly_coeffs(&a, L3, m.vars, H);
        show("coefficients of L x^3", c);
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 3);
        show("CIR G_3", G);
        bool col = true, shape = true;
        for (uint32_t i = 0; i < 4; i++) {
            size_t mark = expr_mark(&a);
            expr_copy(&a, expr_mat_entry(&a, c, i, 0));
            col = col && entry_is(G, i, 3, mark);
            for (uint32_t j = 0; j < 4; j++) {
                mark = expr_mark(&a);
                if (j == i) { // -j beta
                    num_l(-(long)j);
                    sym("beta");
                    expr_mul(&a, 2);
                } else if (j != i + 1) {
                    num("0");
                } else {
                    continue;
                }
                shape = shape && entry_is(G, i, j, mark);
            }
        }
        report("CIR G_3, column 3 = coefficients of L x^3", col);
        report("CIR G_3 is upper bidiagonal with diagonal -n beta", shape);

        Model mi = cir_integrated();
        expr_copy(&a, power("x", 2));
        power("y", 3);
        ExprIndex f = expr_mul(&a, 2);
        ExprIndex L = expr_generator(&a, f, mi.vars, mi.A, mi.D);
        show("integrated CIR: L x^2 y^3", L);
        num("3"); power("x", 3); power("y", 2); expr_mul(&a, 3);
        num("2"); sym("alpha"); sym("x"); power("y", 3); expr_mul(&a, 4);
        power("sigma", 2); sym("x"); power("y", 3); expr_mul(&a, 3);
        num("-2"); sym("beta"); power("x", 2); power("y", 3); expr_mul(&a, 4);
        check_equal("L x^2 y^3 = 3 x^3 y^2 + 2 alpha x y^3 + sigma^2 x y^3 - 2 beta x^2 y^3", L,
                    expr_add(&a, 4));
    }

    printf("\n----------------------------------------------------\n");
    printf(" Generator matrices\n");
    printf("----------------------------------------------------\n");
    {
        Model m = gbm();
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 6);
        bool ok = expr_mat_rows(&a, G) == 7;
        for (uint32_t i = 0; ok && i < 7; i++)
            for (uint32_t j = 0; j < 7; j++) {
                size_t mark = expr_mark(&a);
                if (i == j) { // n mu + n (n - 1) / 2 sigma^2
                    num_l((long)i);
                    sym("mu");
                    expr_mul(&a, 2);
                    num_l((long)(i * (i - 1) / 2));
                    power("sigma", 2);
                    expr_mul(&a, 2);
                    expr_add(&a, 2);
                } else {
                    num("0");
                }
                ok = ok && entry_is(G, i, j, mark);
            }
        printf("GBM G_6 diagonal: ");
        for (uint32_t n = 0; n < 7; n++) {
            expr_print(&a, expr_mat_entry(&a, G, n, n));
            printf(n < 6 ? ", " : "\n");
        }
        report("GBM G_6 is diagonal with entries n mu + n(n-1)/2 sigma^2", ok);
    }
    {
        Model m = cir_integrated();
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 16);
        uint32_t r = expr_mat_rows(&a, G), nz = nonzeros(G);
        printf("integrated CIR G_16: %u x %u, %u nonzero entries\n", r, expr_mat_cols(&a, G), nz);
        report("integrated CIR G_16 has 153 rows and 408 nonzeros", r == 153 && nz == 408);
    }
    {
        Model m = heston();
        ExprIndex L = expr_generator(&a, power("x", 2), m.vars, m.A, m.D);
        show("Heston: L x^2", L);
        num("2"); sym("r"); sym("x"); expr_mul(&a, 3);
        num("-1"); sym("v"); sym("x"); expr_mul(&a, 3);
        sym("v");
        check_equal("Heston L x^2 = 2 r x - v x + v", L, expr_add(&a, 3));
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 2);
        report("Heston is polynomial: G_2 is 6 x 6", G != INVALID_INDEX && expr_mat_rows(&a, G) == 6);
    }
    {
        Model m = sabr(0);
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 4);
        report("normal SABR is polynomial: G_4 is 15 x 15", G != INVALID_INDEX && expr_mat_rows(&a, G) == 15);
    }
    {
        Model m = sabr(1);
        ExprIndex L = expr_generator(&a, power("F", 2), m.vars, m.A, m.D);
        show("lognormal SABR: L F^2", L);
        report("lognormal SABR: L F^2 has degree 4", expr_degree(&a, L, m.vars) == 4);
        fflush(stdout);
        ExprIndex G = expr_generator_matrix(&a, m.vars, m.A, m.D, 2);
        report("lognormal SABR is refused (message on stderr)", G == INVALID_INDEX);
    }
    {
        sym("sigma");
        sym("x");
        num("1/2");
        expr_pow(&a);
        ExprIndex B = expr_mul(&a, 2);
        report("CIR's B = sigma x^(1/2) is not a polynomial: degree -2", expr_degree(&a, B, sym("x")) == -2);
    }

    printf("\n----------------------------------------------------\n");
    printf(" Merton: L acts on x^n through the cumulants\n");
    printf("----------------------------------------------------\n");
    {
        // psi(u) = mu u + sg^2 u^2 / 2 + lam (exp(mJ u + qJ u^2 / 2) - 1)
        sym("mu"); sym("u"); expr_mul(&a, 2);
        num("1/2"); power("sg", 2); power("u", 2); expr_mul(&a, 3);
        sym("lam");
        sym("mJ"); sym("u"); expr_mul(&a, 2);
        num("1/2"); sym("qJ"); power("u", 2); expr_mul(&a, 3);
        expr_add(&a, 2);
        expr_func(&a, FUNC_EXP);
        num("-1");
        expr_add(&a, 2);
        expr_mul(&a, 2);
        ExprIndex psi = expr_add(&a, 3);
        ExprIndex kappa = expr_egf_coeffs(&a, psi, "u", 6);
        ExprIndex x = sym("x"), mu = sym("mu"), D = power("sg", 2);
        ExprIndex lam = sym("lam"), mJ = sym("mJ"), qJ = sym("qJ");
        bool ok = true;
        for (long n = 1; n <= 6; n++) {
            size_t mark = expr_mark(&a);
            ExprIndex xn = power("x", n);
            expr_generator(&a, xn, x, mu, D);
            expr_generator_jumps(&a, xn, "x", lam, mJ, qJ);
            ExprIndex L = expr_add(&a, 2);
            if (n == 2) show("L x^2", expr_expand(&a, L));
            for (long k = 1; k <= n; k++) {
                num_l(binom(n, k));
                expr_copy(&a, expr_mat_entry(&a, kappa, (uint32_t)k, 0));
                power("x", n - k);
                expr_mul(&a, 3);
            }
            ExprIndex expected = expr_add(&a, (uint32_t)n);
            ok = ok && is_zero(sub(L, expected));
            expr_reset(&a, mark);
        }
        report("Merton L x^n = sum_k C(n,k) kappa_k x^(n-k), n <= 6, kappa_k from psi", ok);
    }

    printf("\n----------------------------------------------------\n");
    printf(" Short-time series sum_k t^k/k! L^k f\n");
    printf("----------------------------------------------------\n");
    {
        Model m = cir();
        ExprIndex S = expr_generator_series(&a, sym("x"), m.vars, m.A, m.D, "t", 6);
        show("CIR E[X_t] to t^6", S);
        // exact mean x exp(-beta t) + alpha/beta (1 - exp(-beta t)) and its Taylor series
        num("-1"); sym("beta"); sym("t"); expr_mul(&a, 3);
        ExprIndex decay = expr_func(&a, FUNC_EXP);
        sym("x");
        expr_copy(&a, decay);
        expr_mul(&a, 2);
        sym("alpha");
        sym("beta"); num("-1"); expr_pow(&a);
        num("1");
        num("-1");
        expr_copy(&a, decay);
        expr_mul(&a, 2);
        expr_add(&a, 2);
        expr_mul(&a, 3);
        ExprIndex mean = expr_add(&a, 2);
        show("exact mean", mean);
        ExprIndex c = expr_egf_coeffs(&a, mean, "t", 6);
        long fact = 1;
        for (long k = 0; k <= 6; k++) {
            if (k > 0) fact *= k;
            char inv[32];
            snprintf(inv, sizeof inv, "1/%ld", fact);
            expr_copy(&a, expr_mat_entry(&a, c, (uint32_t)k, 0));
            num(inv);
            power("t", k);
            expr_mul(&a, 3);
        }
        ExprIndex taylor = expr_add(&a, 7);
        check_equal("CIR series of E[X_t] = Taylor series of the exact mean to t^6", S, taylor);

        Model mi = cir_integrated();
        ExprIndex S2 = expr_generator_series(&a, power("y", 2), mi.vars, mi.A, mi.D, "t", 4);
        ExprIndex at0 = expr_expand(&a, expr_replace(&a, S2, "y", num("0")));
        show("integrated CIR: E[Y_t^2] to t^4, Y_0 = 0", at0);
    }

    printf("\n%d checks, %d failed\n", checks, failures);
    expr_arena_destroy(&a);
    return failures == 0 ? 0 : 1;
}
