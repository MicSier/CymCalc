#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION

#ifdef _WIN32
#include <windows.h>
#include "..\cymcalc.h"
#else
#include "../cymcalc.h"
#endif

void setup_utf8_console() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
}

static ExprArena a;

static void show(const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(&a, e);
    printf("\n");
}

static ExprIndex S(ExprIndex e) {
    return expr_simplify(&a, e);
}

// Geometric product of two expressions already on the stack.
static ExprIndex gp(ExprIndex x, ExprIndex y) {
    expr_copy(&a, x);
    expr_copy(&a, y);
    return S(expr_mul(&a, 2));
}

// x e1 + y e2 + z e3 from three symbol names
static ExprIndex vec3(const char* x, const char* y, const char* z) {
    expr_symbol(&a, x);
    expr_symbol(&a, y);
    expr_symbol(&a, z);
    return expr_ga_from_vector(&a, expr_vector(&a, 3));
}

// 2D PGA point x e20 + y e01 + e12
static ExprIndex point(const char* x, const char* y) {
    expr_number(&a, x);
    expr_ga_basis(&a, 2);
    expr_ga_basis(&a, 0);
    expr_mul(&a, 3);
    expr_number(&a, y);
    expr_ga_basis(&a, 0);
    expr_ga_basis(&a, 1);
    expr_mul(&a, 3);
    expr_ga_basis(&a, 1);
    expr_ga_basis(&a, 2);
    expr_mul(&a, 2);
    return S(expr_add(&a, 3));
}

static const char* truth(int b) {
    return b ? "TRUE" : "FALSE";
}

int main() {

    setup_utf8_console();
    expr_arena_init(&a);

    printf("----------------------------------------------------\n");
    printf(" Example: Basis blades in 3D\n");
    printf("----------------------------------------------------\n");
    {
        expr_ga_algebra(&a, "+++", 1);
        expr_ga_basis(&a, 1);
        expr_ga_basis(&a, 2);
        show("e1 e2", S(expr_mul(&a, 2)));
        expr_ga_basis(&a, 2);
        expr_ga_basis(&a, 1);
        show("e2 e1", S(expr_mul(&a, 2)));
        expr_ga_basis(&a, 3);
        expr_ga_basis(&a, 3);
        show("e3 e3", S(expr_mul(&a, 2)));
        expr_ga_blade(&a, 3);
        expr_number(&a, "2");
        show("e12^2", S(expr_pow(&a)));
        ExprIndex I = expr_ga_pseudoscalar(&a);
        show("I", I);
        expr_copy(&a, I);
        expr_number(&a, "2");
        show("I^2", S(expr_pow(&a)));

        // M = 1 + 2 e1 + 3 e12 + 4 e123
        expr_number(&a, "1");
        expr_number(&a, "2");
        expr_ga_basis(&a, 1);
        expr_mul(&a, 2);
        expr_number(&a, "3");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 2);
        expr_number(&a, "4");
        expr_ga_pseudoscalar(&a);
        expr_mul(&a, 2);
        ExprIndex M = S(expr_add(&a, 4));
        show("M", M);
        show("reverse(M)", expr_ga_reverse(&a, M));
        show("involute(M)", expr_ga_involute(&a, M));
        show("conjugate(M)", expr_ga_conjugate(&a, M));
        show("grade(M, 2)", expr_ga_grade(&a, M, 2));
        show("component(M, e12)", expr_ga_component(&a, M, 3));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Vectors\n");
    printf("----------------------------------------------------\n");
    {
        ExprIndex u = vec3("u1", "u2", "u3"), v = vec3("v1", "v2", "v3"), w = vec3("w1", "w2", "w3");
        show("u", u);
        show("u v", gp(u, v));
        show("u . v", expr_ga_lcontract(&a, u, v));
        show("u ^ v", expr_ga_wedge(&a, u, v));
        ExprIndex uvw = expr_ga_wedge(&a, expr_ga_wedge(&a, u, v), w);
        show("u ^ v ^ w", uvw);

        // the e123 coefficient of u ^ v ^ w is det[u; v; w]
        const char* names[] = {"u1", "u2", "u3", "v1", "v2", "v3", "w1", "w2", "w3"};
        for (int k = 0; k < 9; k++) expr_symbol(&a, names[k]);
        ExprIndex D = expr_det(&a, expr_matrix(&a, 3, 3));
        printf("u ^ v ^ w == det[u; v; w] e123: %s\n",
               truth(expr_equal(&a, expr_ga_component(&a, uvw, 7), D)));

        // the dual of u ^ v is the cross product
        ExprIndex U = expr_ga_to_vector(&a, u), V = expr_ga_to_vector(&a, v);
        ExprIndex d = expr_ga_dual(&a, expr_ga_wedge(&a, u, v));
        show("dual(u ^ v)", d);
        printf("dual(u ^ v) == cross(u, v): %s\n",
               truth(expr_equal(&a, expr_ga_to_vector(&a, d), expr_cross(&a, U, V))));

        show("norm2(u)", expr_ga_norm2(&a, u));
        show("u^-1", expr_ga_inverse(&a, u));

        // reflection of v in the plane orthogonal to e1: -e1 v e1^-1
        expr_number(&a, "-1");
        expr_ga_basis(&a, 1);
        expr_copy(&a, v);
        expr_ga_basis(&a, 1);
        expr_number(&a, "-1");
        expr_pow(&a);
        show("-e1 v e1^-1", S(expr_mul(&a, 4)));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Rotors\n");
    printf("----------------------------------------------------\n");
    {
        // R = exp(-theta/2 e12) rotates e1 towards e2 by theta
        expr_number(&a, "-1/2");
        expr_symbol(&a, "theta");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 3);
        ExprIndex R = S(expr_func(&a, FUNC_EXP));
        show("R = exp(-theta/2 e12)", R);
        ExprIndex e1 = expr_ga_basis(&a, 1);
        ExprIndex r1 = expr_ga_sandwich(&a, R, e1);
        show("R e1 ~R", r1);
        ExprIndex r1n = expr_substitute(&a, r1, "theta", "1");
        printf("at theta = 1: e1 -> %.6f e1 + %.6f e2 (cos 1 = %.6f, sin 1 = %.6f)\n",
               expr_eval_numeric(&a, expr_ga_component(&a, r1n, 1)),
               expr_eval_numeric(&a, expr_ga_component(&a, r1n, 2)), cos(1.0), sin(1.0));

        // R = c + s e12 acting on x e1 + y e2
        expr_symbol(&a, "c");
        expr_symbol(&a, "s");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 2);
        ExprIndex Q = S(expr_add(&a, 2));
        expr_symbol(&a, "x");
        expr_ga_basis(&a, 1);
        expr_mul(&a, 2);
        expr_symbol(&a, "y");
        expr_ga_basis(&a, 2);
        expr_mul(&a, 2);
        ExprIndex p = S(expr_add(&a, 2));
        show("(c + s e12) (x e1 + y e2) ~(c + s e12)", expr_ga_sandwich(&a, Q, p));
        show("norm2(c + s e12)", expr_ga_norm2(&a, Q));

        // a bivector with a numeric square: (3 e12 + 4 e23)^2 = -25
        expr_number(&a, "3");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 2);
        expr_number(&a, "4");
        expr_ga_blade(&a, 6);
        expr_mul(&a, 2);
        ExprIndex Bv = S(expr_add(&a, 2));
        expr_copy(&a, Bv);
        expr_number(&a, "2");
        show("(3 e12 + 4 e23)^2", S(expr_pow(&a)));
        expr_copy(&a, Bv);
        show("exp(3 e12 + 4 e23)", S(expr_func(&a, FUNC_EXP)));

        // dR/dt = -1/2 e12 R for R(t) = exp(-t/2 e12)
        expr_number(&a, "-1/2");
        expr_symbol(&a, "t");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 3);
        ExprIndex Rt = S(expr_func(&a, FUNC_EXP));
        expr_copy(&a, Rt);
        ExprIndex dR = S(expr_diff(&a, "t"));
        show("d/dt exp(-t/2 e12)", dR);
        expr_number(&a, "-1/2");
        expr_ga_blade(&a, 3);
        expr_copy(&a, Rt);
        printf("d/dt R == -1/2 e12 R: %s\n", truth(expr_equal(&a, dR, S(expr_mul(&a, 3)))));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Spacetime algebra\n");
    printf("----------------------------------------------------\n");
    {
        expr_ga_algebra(&a, "+---", 0);
        expr_ga_basis(&a, 0);
        expr_number(&a, "2");
        show("e0^2", S(expr_pow(&a)));
        expr_ga_basis(&a, 1);
        expr_number(&a, "2");
        show("e1^2", S(expr_pow(&a)));
        expr_ga_blade(&a, 3);
        expr_number(&a, "2");
        show("e01^2", S(expr_pow(&a)));
        expr_ga_pseudoscalar(&a);
        expr_number(&a, "2");
        show("I^2", S(expr_pow(&a)));
        expr_number(&a, "1/2");
        expr_symbol(&a, "phi");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 3);
        show("boost exp(phi/2 e01)", S(expr_func(&a, FUNC_EXP)));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Plane projective geometric algebra\n");
    printf("----------------------------------------------------\n");
    {
        // points x e20 + y e01 + e12, lines a e1 + b e2 + c e0 for a x + b y + c = 0
        expr_ga_algebra(&a, "0++", 0);
        ExprIndex P = point("1", "0"), Q = point("0", "1");
        show("P = (1, 0)", P);
        show("Q = (0, 1)", Q);
        ExprIndex L = expr_ga_regressive(&a, P, Q);
        show("line P v Q", L);
        expr_ga_basis(&a, 1);
        expr_ga_basis(&a, 2);
        expr_neg(&a);
        ExprIndex M = S(expr_add(&a, 2));
        show("line x - y = 0", M);
        ExprIndex X = expr_ga_wedge(&a, L, M);
        show("meet (P v Q) ^ (x - y = 0)", X);
        // normalised coordinates: x = -[e02] / [e12], y = [e01] / [e12]
        expr_number(&a, "-1");
        expr_ga_component(&a, X, 5);
        expr_ga_component(&a, X, 6);
        expr_number(&a, "-1");
        expr_pow(&a);
        show("x", S(expr_mul(&a, 3)));
        expr_ga_component(&a, X, 3);
        expr_ga_component(&a, X, 6);
        expr_number(&a, "-1");
        expr_pow(&a);
        show("y", S(expr_mul(&a, 2)));

        // a translator is exp of a null bivector; this one moves points by d along x
        expr_number(&a, "-1/2");
        expr_symbol(&a, "d");
        expr_ga_blade(&a, 3);
        expr_mul(&a, 3);
        ExprIndex T = S(expr_func(&a, FUNC_EXP));
        show("T = exp(-d/2 e01)", T);
        show("T P ~T", expr_ga_sandwich(&a, T, P));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Multivector calculus\n");
    printf("----------------------------------------------------\n");
    {
        expr_ga_algebra(&a, "+++", 1);
        expr_symbol(&a, "t");
        expr_func(&a, FUNC_COS);
        expr_ga_basis(&a, 1);
        expr_mul(&a, 2);
        expr_symbol(&a, "t");
        expr_func(&a, FUNC_SIN);
        expr_ga_basis(&a, 2);
        expr_mul(&a, 2);
        expr_symbol(&a, "t");
        expr_ga_basis(&a, 3);
        expr_mul(&a, 2);
        ExprIndex h = S(expr_add(&a, 3));
        show("helix r(t)", h);
        expr_copy(&a, h);
        ExprIndex dh = S(expr_diff(&a, "t"));
        show("r'(t)", dh);
        expr_copy(&a, dh);
        show("r''(t)", S(expr_diff(&a, "t")));
        expr_copy(&a, h);
        show("∫ r dt", S(expr_int(&a, "t")));
        show("r ^ r'", expr_ga_wedge(&a, h, dh));
        expr_arena_clear(&a);
    }

    expr_arena_destroy(&a);
    return 0;
}
