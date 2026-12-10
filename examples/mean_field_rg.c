// Signal propagation through a deep network at infinite width, read as a
// renormalization group in depth: the continuous-activation analogue of the
// Ising chain in rsrg_ising.ipynb (github.com/MicSier/RG), with the trace
// over spins replaced by Gaussian expectations.
//
// Pre-activations of layer l are Gaussian, z ~ N(0, q), and one layer is one
// RG step of the kernel:
//     q' = V(q) = sw2 E[phi(z)^2] + sb2
// Two inputs with correlation c flow by the correlation map
//     c' = (sw2 E[phi(z1) phi(z2)] + sb2) / q*,   cov(z1, z2) = q* [[1, c], [c, 1]]
// with slope chi_c(c) = sw2 E[phi'(z1) phi'(z2)], which at c = 1 is
// chi = sw2 E[phi'(z)^2]. For chi < 1 correlations flow to the fixed point
// c* = 1 (order); for chi > 1 it is unstable and they flow to some c* < 1
// (chaos). chi = 1 is the critical line, where the depth scale
// xi_c = -1 / ln chi_c(c*) diverges.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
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
static const double pi = 3.14159265358979323846;

static void show(const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(&a, e);
    printf("\n");
}

static ExprIndex S(ExprIndex e) {
    return expr_simplify(&a, e);
}

static ExprIndex sym(const char* name) {
    return expr_symbol(&a, name);
}

static ExprIndex mul(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_mul(&a, 2);
}

static ExprIndex add(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_add(&a, 2);
}

static ExprIndex sub(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_sub(&a);
}

static ExprIndex divide(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return expr_div(&a);
}

static ExprIndex square(ExprIndex x) {
    expr_copy(&a, x);
    expr_number(&a, "2");
    return expr_pow(&a);
}

static ExprIndex apply(FuncType f, ExprIndex x) {
    expr_copy(&a, x);
    return expr_func(&a, f);
}

// e evaluated with up to three symbols bound
static double at(ExprIndex e, const char* n1, double v1, const char* n2, double v2, const char* n3, double v3) {
    const char* names[3] = {n1, n2, n3};
    double vals[3] = {v1, v2, v3};
    size_t n = n3 ? 3 : n2 ? 2 : n1 ? 1 : 0;
    return expr_eval_numeric_vars(&a, e, names, vals, n);
}

typedef struct {
    const char* name;
    FuncType f;
    ExprIndex phi2, dphi2;   // phi(z)^2, phi'(z)^2
    ExprIndex Ephi2, Edphi2; // their expectations over z ~ N(0, q)
    ExprIndex V, dV, chi;    // kernel map, its slope, chi
    ExprIndex B;             // critical line: sb2 = B(q*), sw2 = 1 / E[phi'^2]
    ExprIndex corr;          // E[phi(z1) phi(z2)] at cov = q [[1, c], [c, 1]]
    ExprIndex cmap, chic;    // c' - c and chi_c(c)
} Activation;

static Activation activation(const char* name, FuncType f) {
    Activation act;
    memset(&act, 0, sizeof(act));
    act.name = name;
    act.f = f;
    return act;
}

static void derive(Activation* act) {
    ExprIndex z = sym("z"), q = sym("q");
    ExprIndex phi = apply(act->f, z);
    ExprIndex dphi = S(expr_differentiate(&a, phi, "z"));
    act->phi2 = square(phi);
    act->dphi2 = square(dphi);
    act->Ephi2 = expr_expectation(&a, act->phi2, "z", q);
    act->Edphi2 = expr_expectation(&a, act->dphi2, "z", q);
    act->V = S(add(mul(sym("sw2"), act->Ephi2), sym("sb2")));
    act->chi = S(mul(sym("sw2"), act->Edphi2));
    act->B = S(sub(q, divide(act->Ephi2, act->Edphi2)));
    // dV/dq of the unevaluated expectation: Price's theorem
    expr_copy(&a, q);
    expr_copy(&a, act->phi2);
    ExprIndex node = expr_gauss(&a, "z");
    act->dV = S(mul(sym("sw2"), expr_differentiate(&a, node, "q")));
    ExprIndex pp = mul(apply(act->f, sym("z1")), apply(act->f, sym("z2")));
    act->corr = expr_expectation2(&a, pp, "z1", "z2", q, mul(sym("c"), q), q);
    act->cmap = S(sub(divide(add(mul(sym("sw2"), act->corr), sym("sb2")), q), sym("c")));
    ExprIndex dd = mul(expr_replace(&a, dphi, "z", sym("z1")), expr_replace(&a, dphi, "z", sym("z2")));
    act->chic = S(mul(sym("sw2"), expr_expectation2(&a, dd, "z1", "z2", q, mul(sym("c"), q), q)));

    printf("phi'(z) = ");
    expr_print(&a, dphi);
    printf("\n");
    show("E[phi^2]", act->Ephi2);
    show("E[phi'^2]", act->Edphi2);
    show("dV/dq (Price)", act->dV);
    show("B(q) = q - E[phi^2]/E[phi'^2]", act->B);
}

// Correlation map c -> c' at the fixed point q*
static double corr_map(const Activation* act, double qs, double sw2, double sb2, double c) {
    return (sw2 * at(act->corr, "q", qs, "c", c, NULL, 0) + sb2) / qs;
}

static void phase_point(const Activation* act, double sw2, double sb2) {
    // fixed point of the kernel map: V(q) - q = 0
    ExprIndex F = S(sub(act->V, sym("q")));
    const char* names[3] = {"sw2", "sb2", "q"};
    double vals[3] = {sw2, sb2, 0.0};
    double qs = expr_nsolve(&a, F, "q", 1e-9, 100.0, names, vals, 2);
    double chi = at(act->chi, "q", qs, "sw2", sw2, NULL, 0);
    double chiq = at(act->dV, "q", qs, "sw2", sw2, NULL, 0);
    // slope of the correlation map at c = 1, second-order one-sided difference
    double h = 1e-4;
    double slope = (3 * corr_map(act, qs, sw2, sb2, 1.0) - 4 * corr_map(act, qs, sw2, sb2, 1.0 - h) +
                    corr_map(act, qs, sw2, sb2, 1.0 - 2 * h)) / (2 * h);
    // stable correlation fixed point: 1 when ordered, else the root below 1
    vals[2] = qs;
    double cs = chi <= 1.0 ? 1.0 : expr_nsolve(&a, act->cmap, "c", 0.0, 1.0 - 1e-6, names, vals, 3);
    double chic = at(act->chic, "q", qs, "c", cs, "sw2", sw2);
    printf("  %6.4f %13.10f %13.10f %9.6f %13.10f %13.10f %9.4f %13.10f %8.4f\n", sw2, qs, chi, slope, cs, chic,
           -1.0 / log(chic), chiq, -1.0 / log(chiq));
}

int main(void) {

    setup_utf8_console();
    expr_arena_init(&a);

    Activation acts[2];
    acts[0] = activation("erf", FUNC_ERF);
    acts[1] = activation("tanh", FUNC_TANH);

    for (int k = 0; k < 2; k++) {
        Activation* act = &acts[k];
        printf("----------------------------------------------------\n");
        printf(" phi = %s\n", act->name);
        printf("----------------------------------------------------\n");
        derive(act);

        // Price's theorem against differentiating the expectation's value
        ExprIndex direct = S(mul(sym("sw2"), expr_differentiate(&a, act->Ephi2, "q")));
        printf("dV/dq at q = 0.37, sw2 = 1: Price %.12f, direct %.12f\n",
               at(act->dV, "q", 0.37, "sw2", 1.0, NULL, 0), at(direct, "q", 0.37, "sw2", 1.0, NULL, 0));

        printf("\nCritical line chi = 1, parametrised by the fixed point q*:\n");
        printf("  %8s %14s %14s\n", "q*", "sw2", "sb2");
        const double qstars[6] = {1e-4, 0.1, 0.5, 1.0, 2.0, 5.0};
        for (int j = 0; j < 6; j++) {
            double qs = qstars[j];
            printf("  %8g %14.10f %14.10f\n", qs, 1.0 / at(act->Edphi2, "q", qs, NULL, 0, NULL, 0),
                   at(act->B, "q", qs, NULL, 0, NULL, 0));
        }

        printf("\nCritical sw2 for a given sb2 (root of B(q) = sb2):\n");
        const double sb2s[3] = {0.01, 0.05, 0.2};
        double sw2_crit = 0.0; // at sb2 = 0.05
        for (int j = 0; j < 3; j++) {
            ExprIndex G = S(sub(act->B, sym("sb2")));
            const char* names[1] = {"sb2"};
            double qs = expr_nsolve(&a, G, "q", 1e-6, 100.0, names, &sb2s[j], 1);
            double sw2 = 1.0 / at(act->Edphi2, "q", qs, NULL, 0, NULL, 0);
            printf("  sb2 = %.2f: q* = %.10f, sw2 = %.10f\n", sb2s[j], qs, sw2);
            if (j == 1) sw2_crit = sw2;
        }

        printf("\nAcross the transition at sb2 = 0.05, sw2 = sw2_crit * (0.7 ... 2);\n");
        printf("chi < 1 ordered, chi > 1 chaotic; slope = slope of the correlation map at c = 1:\n");
        printf("  %6s %13s %13s %9s %13s %13s %9s %13s %8s\n", "sw2", "q*", "chi", "slope", "c*", "chi_c(c*)",
               "xi_c", "chi_q", "xi_q");
        const double factors[7] = {0.7, 0.95, 0.995, 1.005, 1.05, 1.5, 2.0};
        for (int j = 0; j < 7; j++) phase_point(act, sw2_crit * factors[j], 0.05);

        // a few RG steps of the kernel from q = 3 at sw2 = 1.6, sb2 = 0.05
        printf("\nKernel flow q -> V(q) from q = 3 (sw2 = 1.6, sb2 = 0.05):\n ");
        double ql = 3.0;
        for (int l = 0; l < 8; l++) {
            printf(" %.6f", ql);
            ql = at(act->V, "q", ql, "sw2", 1.6, "sb2", 0.05);
        }
        printf("\n");
        printf("\n");

        const char* csv = getenv("MFRG_CSV");
        if (csv) { // the critical line on a fine grid, for plotting
            FILE* out = fopen(csv, k == 0 ? "w" : "a");
            if (out) {
                if (k == 0) fprintf(out, "activation,qstar,sw2,sb2\n");
                for (int j = 1; j <= 200; j++) {
                    double qs = 0.025 * j;
                    fprintf(out, "%s,%.6f,%.12f,%.12f\n", act->name, qs,
                            1.0 / at(act->Edphi2, "q", qs, NULL, 0, NULL, 0), at(act->B, "q", qs, NULL, 0, NULL, 0));
                }
                fclose(out);
            }
        }
    }

    printf("----------------------------------------------------\n");
    printf(" phi = relu\n");
    printf("----------------------------------------------------\n");
    Activation relu = activation("relu", FUNC_RELU);
    derive(&relu);
    printf("B vanishes: chi = sw2/2 = 1 only at sb2 = 0, sw2 = 2, where every q is a fixed point.\n");
    // arc-cosine kernel: E[relu(z1) relu(z2)] = q (sqrt(1 - c^2) + (pi - acos c) c) / (2 pi)
    printf("Correlation map against the arc-cosine kernel at q = 1.3:\n");
    for (int j = 0; j <= 4; j++) {
        double c = -0.9 + 0.45 * j, th = acos(c);
        double exact = 1.3 * (sqrt(1 - c * c) + (pi - th) * c) / (2 * pi);
        printf("  c = %5.2f: quadrature %.12f, closed form %.12f\n", c, at(relu.corr, "q", 1.3, "c", c, NULL, 0),
               exact);
    }

    expr_arena_destroy(&a);
    return 0;
}
