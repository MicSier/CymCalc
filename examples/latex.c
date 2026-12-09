// expr_to_latex: each case prints expr_to_string, then the LaTeX below it.
// Expressions are pushed in postfix order, so a line such as
//     x(); y(); show(expr_sub(&a));
// builds x - y.

#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION

#ifdef _WIN32
#include <windows.h>
#include "..\cymcalc.h"
#else
#include "../cymcalc.h"
#endif

static ExprArena a;

static ExprIndex S(const char* name) { return expr_symbol(&a, name); }
static ExprIndex N(const char* value) { return expr_number(&a, value); }
static ExprIndex x(void) { return S("x"); }
static ExprIndex y(void) { return S("y"); }
static ExprIndex F(FuncType f) { return expr_func(&a, f); }

static void show(ExprIndex e) {
    char* s = expr_to_string(&a, e);
    char* t = expr_to_latex(&a, e);
    printf("%s\n    %s\n", s, t);
    free(s);
    free(t);
    expr_arena_clear(&a);
}

static void section(const char* title) {
    printf("\n-- %s\n", title);
}

int main(void) {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    expr_arena_init(&a);
    printf("--------------------------------------------\n");
    printf(" Example: LaTeX output\n");
    printf("--------------------------------------------\n");

    section("sums: a negative term turns + into -");
    x(); y(); show(expr_sub(&a));
    x(); show(expr_neg(&a));
    N("3"); x(); N("-2"); y(); expr_mul(&a, 2); show(expr_add(&a, 3));
    x(); N("-1/2"); show(expr_add(&a, 2));
    x(); S("a"); S("b"); expr_add(&a, 2); show(expr_sub(&a));
    S("a"); S("b"); expr_add(&a, 2); show(expr_neg(&a));
    S("a"); S("b"); S("c"); expr_add(&a, 2); show(expr_add(&a, 2));
    y(); x(); N("3"); expr_add(&a, 2); show(expr_simplify(&a, expr_add(&a, 2)));

    section("products and quotients");
    N("3/2"); y(); show(expr_mul(&a, 2));
    x(); y(); show(expr_div(&a));
    N("1"); x(); expr_add(&a, 2); N("2"); y(); expr_mul(&a, 2); show(expr_div(&a));
    N("2"); N("1"); x(); expr_add(&a, 2); show(expr_mul(&a, 2));
    N("-1/2"); x(); y(); N("-2"); expr_pow(&a); show(expr_mul(&a, 3));
    N("2"); x(); N("3"); show(expr_mul(&a, 3));
    x(); N("2"); y(); expr_pow(&a); show(expr_mul(&a, 2));
    S("a"); S("b"); expr_add(&a, 2); S("c"); S("d"); expr_add(&a, 2); show(expr_mul(&a, 2));
    x(); N("2"); x(); expr_mul(&a, 2); show(expr_div(&a));
    x(); N("1/2"); show(expr_div(&a));

    section("powers and roots");
    x(); N("2"); show(expr_pow(&a));
    x(); N("1/2"); show(expr_pow(&a));
    x(); N("1/3"); show(expr_pow(&a));
    x(); N("3/2"); show(expr_pow(&a));
    x(); N("-1"); show(expr_pow(&a));
    N("1"); x(); expr_add(&a, 2); N("-1/2"); show(expr_pow(&a));
    x(); N("-1"); S("n"); expr_mul(&a, 2); show(expr_pow(&a));
    x(); N("2"); expr_pow(&a); N("3"); show(expr_pow(&a));
    N("-1"); S("n"); show(expr_pow(&a));
    N("1/2"); S("n"); show(expr_pow(&a));
    N("2"); N("1"); x(); expr_add(&a, 2); expr_pow(&a); N("-1"); show(expr_pow(&a));
    x(); F(FUNC_SIN); N("2"); show(expr_pow(&a));
    x(); F(FUNC_EXP); N("2"); show(expr_pow(&a));
    N("-1/2"); x(); N("2"); expr_pow(&a); expr_mul(&a, 2); show(F(FUNC_EXP));
    x(); y(); expr_div(&a); N("1"); S("n"); expr_div(&a); show(expr_pow(&a));

    section("functions");
    for (int f = FUNC_SIN; f <= FUNC_DELTA; f++) { x(); show(F((FuncType)f)); }
    x(); N("2"); expr_div(&a); show(F(FUNC_SIN));
    x(); expr_neg(&a); show(F(FUNC_TANH));
    S("T"); N("-2"); expr_pow(&a); N("1"); S("T"); N("-1"); expr_pow(&a); F(FUNC_TANH); N("2"); expr_pow(&a);
    expr_sub(&a); show(expr_mul(&a, 2));

    section("names");
    S("alpha"); S("theta"); S("Omega"); show(expr_mul(&a, 3));
    S("x1"); S("x_12"); S("T_c"); S("sigma_w"); show(expr_add(&a, 4));
    S("eps"); S("j1"); S("K'"); show(expr_mul(&a, 3));
    S("\\hbar"); S("\\omega"); expr_pi(&a); show(expr_mul(&a, 3));

    section("calculus");
    x(); N("3"); expr_pow(&a); x(); F(FUNC_SIN); ExprIndex f = expr_add(&a, 2);
    show(expr_diff(&a, "x"));
    x(); N("3"); expr_pow(&a); x(); F(FUNC_SIN); f = expr_add(&a, 2);
    show(expr_simplify(&a, expr_differentiate(&a, f, "x")));
    x(); N("3"); expr_pow(&a); x(); F(FUNC_SIN); expr_add(&a, 2);
    show(expr_int(&a, "x"));
    x(); N("3"); expr_pow(&a); x(); F(FUNC_SIN); expr_add(&a, 2);
    show(expr_simplify(&a, expr_int(&a, "x")));
    S("q"); S("z"); F(FUNC_ERF); N("2"); expr_pow(&a); show(expr_gauss(&a, "z"));
    S("z"); F(FUNC_ERF); N("2"); ExprIndex phi2 = expr_pow(&a);
    show(expr_expectation(&a, phi2, "z", S("q")));

    section("matrices and geometric algebra");
    S("a"); S("b"); S("c"); S("d"); show(expr_matrix(&a, 2, 2));
    N("1/2"); S("a"); S("b"); S("c"); S("d"); expr_matrix(&a, 2, 2); show(expr_mul(&a, 2));
    S("a"); S("b"); S("c"); S("d"); expr_matrix(&a, 2, 2); N("-1"); show(expr_pow(&a));
    N("2"); N("1"); N("0"); N("1"); N("3"); N("1"); N("0"); N("1"); N("4");
    show(expr_inverse(&a, expr_matrix(&a, 3, 3)));
    expr_ga_algebra(&a, "+++", 1);
    x(); expr_ga_basis(&a, 1); expr_mul(&a, 2); N("-1"); y(); expr_ga_blade(&a, 3); expr_mul(&a, 3);
    show(expr_add(&a, 2));
    N("1/2"); expr_ga_blade(&a, 7); show(expr_mul(&a, 2));

    expr_arena_destroy(&a);
    return 0;
}
