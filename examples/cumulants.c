// Moments and cumulants: exp and log of one exponential generating function.
//
// For a random variable X, M(t) = E[exp(t X)] = sum_n m_n t^n / n! and
// K(t) = log M(t) = sum_n kappa_n t^n / n!. From M' = K' M,
//     m_n = sum_{k=1}^{n} C(n-1, k-1) kappa_k m_{n-k},
// which unrolled is the sum over set partitions of {1..n} of products of
// cumulants (the complete Bell polynomial). For a Levy process X_t the
// cumulant function is t psi(u), so the cumulants of X_1 are the derivatives
// of psi at 0, and a Gaussian has only kappa_1 and kappa_2. Wick powers :x^n:
// divide the Gaussian part out of exp(u x): their generating function is
// exp(u x - q u^2 / 2).
//
// The checks are the first milestone of the stochastic-algebra roadmap.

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

static ExprIndex sub(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_sub(&a);
}

static ExprIndex entry(ExprIndex v, uint32_t k) { return expr_mat_entry(&a, v, k, 0); }

static void show(const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(&a, e);
    printf("\n");
}

// Prints name_k for k = from .. n.
static void show_sequence(const char* name, ExprIndex v, uint32_t from) {
    uint32_t n = expr_mat_rows(&a, v);
    for (uint32_t k = from; k < n; k++) {
        printf("  %s_%u = ", name, k);
        expr_print(&a, entry(v, k));
        printf("\n");
    }
}

// A check passes when the expanded expression is the number 0.
static void check_zero(const char* what, ExprIndex e) {
    size_t mark = expr_mark(&a);
    ExprIndex d = expr_expand(&a, e);
    bool ok = d != INVALID_INDEX && expr_type(&a, d) == EXPR_NUMBER && mpq_sgn(*expr_value(&a, d)) == 0;
    checks++;
    if (ok) {
        printf("check %s: ok\n", what);
    } else {
        failures++;
        printf("check %s: FAILED, difference ", what);
        expr_print(&a, d);
        printf("\n");
    }
    expr_reset(&a, mark);
}

static void check_equal(const char* what, ExprIndex x, ExprIndex y) {
    size_t mark = expr_mark(&a);
    check_zero(what, sub(x, y));
    expr_reset(&a, mark);
}

// Two sequences agree entry by entry.
static void check_sequences(const char* what, ExprIndex x, ExprIndex y) {
    uint32_t n = expr_mat_rows(&a, x);
    bool ok = n == expr_mat_rows(&a, y);
    for (uint32_t k = 0; ok && k < n; k++) {
        size_t mark = expr_mark(&a);
        ExprIndex d = expr_expand(&a, sub(entry(x, k), entry(y, k)));
        ok = expr_type(&a, d) == EXPR_NUMBER && mpq_sgn(*expr_value(&a, d)) == 0;
        expr_reset(&a, mark);
    }
    checks++;
    if (!ok) failures++;
    printf("check %s: %s\n", what, ok ? "ok" : "FAILED");
}

// Pushes a column vector [first, s_1, ..., s_n] of symbols named prefix1 .. prefixn.
static ExprIndex symbol_sequence(const char* first, const char* prefix, uint32_t n) {
    num(first);
    for (uint32_t k = 1; k <= n; k++) {
        char name[16];
        snprintf(name, sizeof name, "%s%u", prefix, k);
        sym(name);
    }
    return expr_vector(&a, n + 1);
}

int main(void) {
    setup_utf8_console();

    printf("----------------------------------------------------\n");
    printf(" Cumulants from the cumulant function psi(u)\n");
    printf("----------------------------------------------------\n");
    {
        // Poisson: psi = lam (exp(u) - 1), every cumulant is lam
        sym("lam");
        sym("u");
        expr_func(&a, FUNC_EXP);
        num("-1");
        expr_add(&a, 2);
        ExprIndex psi = expr_mul(&a, 2);
        show("psi_Poisson", psi);
        ExprIndex k = expr_egf_coeffs(&a, psi, "u", 6);
        show_sequence("kappa", k, 1);
        for (uint32_t n = 1; n <= 6; n++) {
            char what[64];
            snprintf(what, sizeof what, "Poisson kappa_%u = lam", n);
            check_equal(what, entry(k, n), sym("lam"));
        }
    }
    {
        // Gamma with shape s and scale th: psi = -s log(1 - th u), kappa_n = s th^n (n-1)!
        num("-1");
        sym("s");
        num("1");
        num("-1");
        sym("th");
        sym("u");
        expr_mul(&a, 3);
        expr_add(&a, 2);
        expr_func(&a, FUNC_LOG);
        ExprIndex psi = expr_mul(&a, 3);
        show("psi_Gamma", psi);
        ExprIndex k = expr_egf_coeffs(&a, psi, "u", 6);
        show_sequence("kappa", k, 1);
        long fact = 1;
        for (uint32_t n = 1; n <= 6; n++) {
            if (n > 1) fact *= (long)(n - 1);
            char what[64], f[32], p[16];
            snprintf(f, sizeof f, "%ld", fact);
            snprintf(p, sizeof p, "%u", n);
            num(f);
            sym("s");
            sym("th");
            num(p);
            expr_pow(&a);
            ExprIndex expected = expr_mul(&a, 3);
            snprintf(what, sizeof what, "Gamma kappa_%u = %u! s th^%u", n, n - 1, n);
            check_equal(what, entry(k, n), expected);
        }
    }
    {
        // Variance Gamma: psi = -(1/nu) log(1 - th nu u - sg^2 nu u^2 / 2)
        num("1");
        num("-1");
        sym("th");
        sym("nu");
        sym("u");
        expr_mul(&a, 4);
        num("-1/2");
        sym("sg");
        num("2");
        expr_pow(&a);
        sym("nu");
        sym("u");
        num("2");
        expr_pow(&a);
        expr_mul(&a, 4);
        expr_add(&a, 3);
        expr_func(&a, FUNC_LOG);
        num("-1");
        sym("nu");
        num("-1");
        expr_pow(&a);
        ExprIndex psi = expr_mul(&a, 3);
        show("psi_VG", psi);
        ExprIndex k = expr_egf_coeffs(&a, psi, "u", 4);
        show_sequence("kappa", k, 1);

        // kappa_2 = sg^2 + nu th^2
        sym("sg"); num("2"); expr_pow(&a);
        sym("nu"); sym("th"); num("2"); expr_pow(&a); expr_mul(&a, 2);
        check_equal("VG kappa_2 = sg^2 + nu th^2", entry(k, 2), expr_add(&a, 2));
        // kappa_3 = 3 nu sg^2 th + 2 nu^2 th^3
        num("3"); sym("nu"); sym("sg"); num("2"); expr_pow(&a); sym("th"); expr_mul(&a, 4);
        num("2"); sym("nu"); num("2"); expr_pow(&a); sym("th"); num("3"); expr_pow(&a); expr_mul(&a, 3);
        check_equal("VG kappa_3 = 3 nu sg^2 th + 2 nu^2 th^3", entry(k, 3), expr_add(&a, 2));
        // kappa_4 = 3 nu sg^4 + 12 nu^2 sg^2 th^2 + 6 nu^3 th^4
        num("3"); sym("nu"); sym("sg"); num("4"); expr_pow(&a); expr_mul(&a, 3);
        num("12"); sym("nu"); num("2"); expr_pow(&a); sym("sg"); num("2"); expr_pow(&a);
        sym("th"); num("2"); expr_pow(&a); expr_mul(&a, 4);
        num("6"); sym("nu"); num("3"); expr_pow(&a); sym("th"); num("4"); expr_pow(&a); expr_mul(&a, 3);
        check_equal("VG kappa_4 = 3 nu sg^4 + 12 nu^2 sg^2 th^2 + 6 nu^3 th^4", entry(k, 4),
                    expr_add(&a, 3));

        // The moments are the derivatives of M = exp(psi), and log of them gives psi back.
        expr_copy(&a, psi);
        ExprIndex M = expr_func(&a, FUNC_EXP);
        ExprIndex m = expr_egf_coeffs(&a, M, "u", 4);
        printf("moments of the VG law:\n");
        show_sequence("m", m, 1);
        check_sequences("VG cumulants of exp(psi)'s moments = derivatives of psi",
                        expr_moments_to_cumulants(&a, m), k);
    }
    {
        // Merton log-return over unit time: Brownian part plus jumps J ~ N(mJ, qJ) at rate lam
        //   psi = mu u + sg^2 u^2 / 2 + lam (exp(mJ u + qJ u^2 / 2) - 1)
        sym("mu");
        sym("u");
        expr_mul(&a, 2);
        num("1/2");
        sym("sg");
        num("2");
        expr_pow(&a);
        sym("u");
        num("2");
        expr_pow(&a);
        expr_mul(&a, 3);
        sym("lam");
        sym("mJ");
        sym("u");
        expr_mul(&a, 2);
        num("1/2");
        sym("qJ");
        sym("u");
        num("2");
        expr_pow(&a);
        expr_mul(&a, 3);
        expr_add(&a, 2);
        expr_func(&a, FUNC_EXP);
        num("-1");
        expr_add(&a, 2);
        expr_mul(&a, 2);
        ExprIndex psi = expr_add(&a, 3);
        show("psi_Merton", psi);
        ExprIndex k = expr_egf_coeffs(&a, psi, "u", 6);
        show_sequence("kappa", k, 1);

        // kappa_1 = mu + lam mJ, kappa_2 = sg^2 + lam (mJ^2 + qJ)
        sym("mu"); sym("lam"); sym("mJ"); expr_mul(&a, 2);
        check_equal("Merton kappa_1 = mu + lam mJ", entry(k, 1), expr_add(&a, 2));
        sym("sg"); num("2"); expr_pow(&a);
        sym("lam"); sym("mJ"); num("2"); expr_pow(&a); sym("qJ"); expr_add(&a, 2); expr_mul(&a, 2);
        check_equal("Merton kappa_2 = sg^2 + lam (mJ^2 + qJ)", entry(k, 2), expr_add(&a, 2));
        // kappa_n = lam E[J^n] for n >= 3, with E[J^n] from the Gaussian expectation over z = J - mJ
        for (uint32_t n = 3; n <= 6; n++) {
            char p[16], what[64];
            snprintf(p, sizeof p, "%u", n);
            sym("mJ");
            sym("z");
            expr_add(&a, 2);
            num(p);
            ExprIndex Jn = expr_pow(&a);
            ExprIndex qJ = sym("qJ");
            expr_expectation(&a, Jn, "z", qJ);
            sym("lam");
            ExprIndex expected = expr_mul(&a, 2);
            snprintf(what, sizeof what, "Merton kappa_%u = lam E[J^%u]", n, n);
            check_equal(what, entry(k, n), expected);
        }
    }

    printf("\n----------------------------------------------------\n");
    printf(" Moments and cumulants are exp and log of one EGF\n");
    printf("----------------------------------------------------\n");
    {
        // Bell form: m_n from symbolic cumulants
        ExprIndex k = symbol_sequence("0", "k", 4);
        ExprIndex m = expr_cumulants_to_moments(&a, k);
        printf("moments in terms of cumulants (kappa_0 = 0):\n");
        show_sequence("m", m, 0);
        // m_4 = k4 + 4 k3 k1 + 3 k2^2 + 6 k2 k1^2 + k1^4
        sym("k4");
        num("4"); sym("k3"); sym("k1"); expr_mul(&a, 3);
        num("3"); sym("k2"); num("2"); expr_pow(&a); expr_mul(&a, 2);
        num("6"); sym("k2"); sym("k1"); num("2"); expr_pow(&a); expr_mul(&a, 3);
        sym("k1"); num("4"); expr_pow(&a);
        check_equal("m_4 = k4 + 4 k3 k1 + 3 k2^2 + 6 k2 k1^2 + k1^4", entry(m, 4), expr_add(&a, 5));
    }
    {
        // Cumulants from symbolic moments, and the round trip back
        ExprIndex m = symbol_sequence("1", "m", 8);
        ExprIndex k = expr_moments_to_cumulants(&a, m);
        printf("cumulants in terms of moments (m_0 = 1):\n");
        show_sequence("kappa", k, 1);
        // kappa_3 = m3 - 3 m2 m1 + 2 m1^3
        sym("m3");
        num("-3"); sym("m2"); sym("m1"); expr_mul(&a, 3);
        num("2"); sym("m1"); num("3"); expr_pow(&a); expr_mul(&a, 2);
        check_equal("kappa_3 = m3 - 3 m2 m1 + 2 m1^3", entry(k, 3), expr_add(&a, 3));
        check_sequences("round trip m_0 .. m_8 -> cumulants -> moments", expr_cumulants_to_moments(&a, k), m);
    }

    printf("\n----------------------------------------------------\n");
    printf(" Gaussian laws: only kappa_1 and kappa_2 survive\n");
    printf("----------------------------------------------------\n");
    {
        // Moments of mu + z, z ~ N(0, q), from the Gaussian expectation
        for (uint32_t n = 0; n <= 8; n++) {
            char p[16];
            snprintf(p, sizeof p, "%u", n);
            sym("mu");
            sym("z");
            expr_add(&a, 2);
            num(p);
            ExprIndex f = expr_pow(&a);
            ExprIndex e = expr_expectation(&a, f, "z", sym("q"));
            expr_keep(&a, expr_start(&a, f), expr_expand(&a, e)); // the moment replaces its scratch
        }
        ExprIndex m = expr_vector(&a, 9);
        ExprIndex k = expr_moments_to_cumulants(&a, m);
        show_sequence("kappa", k, 1);
        check_zero("Gaussian kappa_1 = mu", sub(entry(k, 1), sym("mu")));
        check_zero("Gaussian kappa_2 = q", sub(entry(k, 2), sym("q")));
        for (uint32_t n = 3; n <= 8; n++) {
            char what[64];
            snprintf(what, sizeof what, "Gaussian kappa_%u = 0", n);
            check_zero(what, entry(k, n));
        }
    }

    printf("\n----------------------------------------------------\n");
    printf(" Wick powers :z^n: for z ~ N(0, q)\n");
    printf("----------------------------------------------------\n");
    {
        ExprIndex H[7];
        for (uint32_t n = 0; n <= 6; n++) {
            H[n] = expr_hermite(&a, n, sym("z"), sym("q"));
            char label[16];
            snprintf(label, sizeof label, ":z^%u:", n);
            show(label, H[n]);
        }
        // E[:z^m: :z^n:] = delta_mn n! q^n
        bool ok = true;
        long fact = 1;
        for (uint32_t m = 0; m <= 6; m++) {
            if (m > 0) fact *= (long)m;
            for (uint32_t n = 0; n <= 6; n++) {
                size_t mark = expr_mark(&a);
                expr_copy(&a, H[m]);
                expr_copy(&a, H[n]);
                ExprIndex f = expr_mul(&a, 2);
                ExprIndex e = expr_expectation(&a, f, "z", sym("q"));
                if (m == n) {
                    char c[32], p[16];
                    snprintf(c, sizeof c, "%ld", fact);
                    snprintf(p, sizeof p, "%u", n);
                    num(c);
                    sym("q");
                    num(p);
                    expr_pow(&a);
                    e = sub(e, expr_mul(&a, 2));
                }
                ExprIndex d = expr_expand(&a, e);
                ok = ok && expr_type(&a, d) == EXPR_NUMBER && mpq_sgn(*expr_value(&a, d)) == 0;
                expr_reset(&a, mark);
            }
        }
        checks++;
        if (!ok) failures++;
        printf("check E[:z^m: :z^n:] = delta_mn n! q^n for m, n <= 6: %s\n", ok ? "ok" : "FAILED");
    }

    printf("\n----------------------------------------------------\n");
    printf(" Gram-Charlier coefficients of a standardised law\n");
    printf("----------------------------------------------------\n");
    {
        // For Z with kappa_1 = 0 and kappa_2 = 1, E[exp(u Z - u^2/2)] = exp(sum_{n>=3} kappa_n u^n / n!),
        // so E[He_n(Z)] = E[:Z^n:] (q = 1) are the moments of the cumulants with kappa_1 = kappa_2 = 0.
        num("0");
        num("0");
        num("0");
        sym("k3");
        sym("k4");
        sym("k5");
        sym("k6");
        ExprIndex k = expr_vector(&a, 7);
        ExprIndex c = expr_cumulants_to_moments(&a, k);
        printf("c_n = E[He_n(Z)]:\n");
        show_sequence("c", c, 3);
        sym("k6");
        num("10");
        sym("k3");
        num("2");
        expr_pow(&a);
        expr_mul(&a, 2);
        check_equal("E[He_6(Z)] = k6 + 10 k3^2", entry(c, 6), expr_add(&a, 2));
    }

    printf("\n%d checks, %d failed\n", checks, failures);
    expr_arena_destroy(&a);
    return failures == 0 ? 0 : 1;
}
