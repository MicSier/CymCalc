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

static void show(ExprArena* a, const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(a, e);
    printf("\n");
}

// Push a number if the string parses as one, a symbol otherwise.
static ExprIndex leaf(ExprArena* a, const char* s) {
    if ((s[0] >= '0' && s[0] <= '9') || (s[0] == '-' && s[1] >= '0' && s[1] <= '9')) return expr_number(a, s);
    return expr_symbol(a, s);
}

// Push a matrix from leaves given row by row.
static ExprIndex matrix(ExprArena* a, uint32_t rows, uint32_t cols, const char** entries) {
    for (uint32_t k = 0; k < rows * cols; k++) leaf(a, entries[k]);
    return expr_matrix(a, rows, cols);
}

int main() {

    setup_utf8_console();

    ExprArena a;
    expr_arena_init(&a);

    printf("----------------------------------------------------\n");
    printf(" Example: Matrix algebra\n");
    printf("----------------------------------------------------\n");
    {
        const char* m[] = {"a", "b",
                           "c", "d"};
        ExprIndex M = matrix(&a, 2, 2, m);
        const char* v[] = {"x", "y"};
        for (int k = 0; k < 2; k++) leaf(&a, v[k]);
        ExprIndex V = expr_vector(&a, 2);
        show(&a, "M", M);
        show(&a, "v", V);

        expr_copy(&a, M);
        expr_copy(&a, V);
        show(&a, "M * v", expr_simplify(&a, expr_mul(&a, 2)));

        expr_copy(&a, M);
        expr_copy(&a, M);
        show(&a, "M + M", expr_simplify(&a, expr_add(&a, 2)));

        expr_copy(&a, M);
        expr_copy(&a, M);
        show(&a, "M - M", expr_simplify(&a, expr_sub(&a)));

        // scalars commute, matrices keep their order: 2 * M * k * v
        expr_number(&a, "2");
        expr_copy(&a, M);
        expr_symbol(&a, "k");
        expr_copy(&a, V);
        show(&a, "2 * M * k * v", expr_simplify(&a, expr_mul(&a, 4)));

        expr_copy(&a, M);
        expr_number(&a, "2");
        show(&a, "M^2", expr_simplify(&a, expr_pow(&a)));
        expr_copy(&a, M);
        expr_number(&a, "0");
        show(&a, "M^0", expr_simplify(&a, expr_pow(&a)));

        show(&a, "transpose(M)", expr_transpose(&a, M));
        show(&a, "trace(M)", expr_trace(&a, M));
        show(&a, "det(M)", expr_det(&a, M));
        ExprIndex Mi = expr_inverse(&a, M);
        show(&a, "inverse(M)", Mi);

        // M * M^-1 at a = 2, b = 1, c = 1, d = 1
        expr_copy(&a, M);
        expr_copy(&a, Mi);
        ExprIndex P = expr_mul(&a, 2);
        P = expr_substitute(&a, P, "a", "2");
        P = expr_substitute(&a, P, "b", "1");
        P = expr_substitute(&a, P, "c", "1");
        P = expr_substitute(&a, P, "d", "1");
        show(&a, "(M * inverse(M)) at a=2, b=1, c=1, d=1", expr_simplify(&a, P));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Exact numeric matrices\n");
    printf("----------------------------------------------------\n");
    {
        const char* t[] = {"2", "1", "0",
                           "1", "3", "1",
                           "0", "1", "4"};
        ExprIndex A = matrix(&a, 3, 3, t);
        show(&a, "A", A);
        show(&a, "det(A)", expr_det(&a, A));
        ExprIndex Ai = expr_inverse(&a, A);
        show(&a, "inverse(A)", Ai);
        expr_copy(&a, A);
        expr_copy(&a, Ai);
        show(&a, "A * inverse(A)", expr_simplify(&a, expr_mul(&a, 2)));
        expr_copy(&a, A);
        expr_number(&a, "-1");
        show(&a, "A^-1 via expr_pow", expr_simplify(&a, expr_pow(&a)));

        const char* s[] = {"2", "0", "1",
                           "1", "3", "2",
                           "1", "1", "1"};
        ExprIndex S = matrix(&a, 3, 3, s);
        show(&a, "det(S)", expr_det(&a, S));
        printf("inverse(S): %s\n", expr_inverse(&a, S) == INVALID_INDEX ? "singular" : "exists");

        double out[9];
        expr_eval_numeric_matrix(&a, Ai, out);
        printf("inverse(A) numerically: [%.4f %.4f %.4f; %.4f %.4f %.4f; %.4f %.4f %.4f]\n",
               out[0], out[1], out[2], out[3], out[4], out[5], out[6], out[7], out[8]);
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Determinants and characteristic polynomials\n");
    printf("----------------------------------------------------\n");
    {
        // Vandermonde: det = (y - x) * (z - x) * (z - y)
        const char* vm[] = {"1", "x", "x",
                            "1", "y", "y",
                            "1", "z", "z"};
        for (int k = 0; k < 9; k++) {
            leaf(&a, vm[k]);
            if (k % 3 == 2) {
                expr_number(&a, "2");
                expr_pow(&a);
            }
        }
        ExprIndex Vm = expr_matrix(&a, 3, 3);
        show(&a, "V", Vm);
        ExprIndex dv = expr_det(&a, Vm);
        show(&a, "det(V)", dv);
        expr_symbol(&a, "y");
        expr_symbol(&a, "x");
        expr_sub(&a);
        expr_symbol(&a, "z");
        expr_symbol(&a, "x");
        expr_sub(&a);
        expr_symbol(&a, "z");
        expr_symbol(&a, "y");
        expr_sub(&a);
        ExprIndex f = expr_expand(&a, expr_mul(&a, 3));
        printf("det(V) == expand((y - x)(z - x)(z - y)): %s\n", expr_equal(&a, dv, f) ? "TRUE" : "FALSE");

        // generic 4x4: 4! = 24 terms
        const char* g[] = {"a11", "a12", "a13", "a14",
                           "a21", "a22", "a23", "a24",
                           "a31", "a32", "a33", "a34",
                           "a41", "a42", "a43", "a44"};
        ExprIndex G = matrix(&a, 4, 4, g);
        ExprIndex dg = expr_det(&a, G);
        printf("det of a generic 4x4 has %u terms\n", expr_arity(&a, dg));

        // two-band Hamiltonian H = [eps, g*k; g*k, -eps]
        expr_symbol(&a, "eps");
        expr_symbol(&a, "g");
        expr_symbol(&a, "k");
        expr_mul(&a, 2);
        expr_symbol(&a, "g");
        expr_symbol(&a, "k");
        expr_mul(&a, 2);
        expr_symbol(&a, "eps");
        expr_neg(&a);
        ExprIndex H = expr_simplify(&a, expr_matrix(&a, 2, 2));
        show(&a, "H", H);
        show(&a, "charpoly(H, E)", expr_charpoly(&a, H, "E"));

        const char* m[] = {"a", "b",
                           "c", "d"};
        show(&a, "charpoly([a, b; c, d], t)", expr_charpoly(&a, matrix(&a, 2, 2, m), "t"));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Vectors\n");
    printf("----------------------------------------------------\n");
    {
        const char* u[] = {"x", "y", "z"};
        const char* w[] = {"1", "2", "3"};
        ExprIndex U = matrix(&a, 3, 1, u);
        ExprIndex W = matrix(&a, 3, 1, w);
        show(&a, "u", U);
        show(&a, "w", W);
        show(&a, "dot(u, w)", expr_dot(&a, U, W));
        show(&a, "dot(u, u)", expr_dot(&a, U, U));
        ExprIndex c = expr_cross(&a, U, W);
        show(&a, "cross(u, w)", c);
        ExprIndex uc = expr_dot(&a, U, c);
        show(&a, "dot(u, cross(u, w))", uc);
        show(&a, "  expanded", expr_expand(&a, uc));
        show(&a, "cross(u, u)", expr_cross(&a, U, U));
        show(&a, "transpose(u)", expr_transpose(&a, U));
        expr_copy(&a, U);
        expr_transpose(&a, U);
        show(&a, "u * transpose(u)", expr_simplify(&a, expr_mul(&a, 2)));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Matrix calculus\n");
    printf("----------------------------------------------------\n");
    {
        // polar coordinates: F(r, t) = [r cos t; r sin t]
        expr_symbol(&a, "r");
        expr_symbol(&a, "t");
        expr_func(&a, FUNC_COS);
        expr_mul(&a, 2);
        expr_symbol(&a, "r");
        expr_symbol(&a, "t");
        expr_func(&a, FUNC_SIN);
        expr_mul(&a, 2);
        ExprIndex F = expr_vector(&a, 2);
        expr_symbol(&a, "r");
        expr_symbol(&a, "t");
        ExprIndex rt = expr_vector(&a, 2);
        ExprIndex J = expr_jacobian(&a, F, rt);
        show(&a, "F", F);
        show(&a, "J = jacobian(F, [r; t])", J);
        show(&a, "det(J)", expr_det(&a, J));

        // f(x, y) = x^2 y + sin(y)
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_symbol(&a, "y");
        expr_mul(&a, 2);
        expr_symbol(&a, "y");
        expr_func(&a, FUNC_SIN);
        ExprIndex f = expr_add(&a, 2);
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        ExprIndex xy = expr_vector(&a, 2);
        show(&a, "f", f);
        show(&a, "gradient(f)", expr_gradient(&a, f, xy));
        show(&a, "hessian(f)", expr_hessian(&a, f, xy));

        // elementwise d/dt and ∫ dt
        expr_symbol(&a, "t");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_symbol(&a, "t");
        expr_func(&a, FUNC_SIN);
        ExprIndex R = expr_vector(&a, 2);
        show(&a, "R(t)", R);
        expr_copy(&a, R);
        show(&a, "d/dt R", expr_simplify(&a, expr_diff(&a, "t")));
        expr_copy(&a, R);
        show(&a, "∫ R dt", expr_simplify(&a, expr_int(&a, "t")));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Linear systems and elementwise operations\n");
    printf("----------------------------------------------------\n");
    {
        // a x + b y = e, c x + d y = f
        const char* sys[] = {"a", "b", "c", "d"};
        ExprIndex M = matrix(&a, 2, 2, sys);
        const char* xy[] = {"x", "y"};
        ExprIndex X = matrix(&a, 2, 1, xy);
        const char* ef[] = {"e", "f"};
        ExprIndex R = matrix(&a, 2, 1, ef);
        expr_copy(&a, M);
        expr_copy(&a, X);
        expr_mul(&a, 2);
        expr_copy(&a, R);
        ExprIndex eqs = expr_sub(&a); // M x - r = 0
        show(&a, "solve(M [x; y] = [e; f])", expr_solve_linear(&a, eqs, X));

        // x + 2 y - z = 1, 2 x - y + 3 z = 7, -x + y + z = 2
        const char* xyz[] = {"x", "y", "z"};
        const char* rows[][4] = {{"1", "2", "-1", "1"}, {"2", "-1", "3", "7"}, {"-1", "1", "1", "2"}};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                leaf(&a, rows[i][j]);
                leaf(&a, xyz[j]);
                expr_mul(&a, 2);
            }
            leaf(&a, rows[i][3]);
            expr_neg(&a);
            expr_add(&a, 4);
        }
        ExprIndex E3 = expr_vector(&a, 3);
        show(&a, "solve 3x3", expr_solve_linear(&a, E3, matrix(&a, 3, 1, xyz)));

        // 3 t - 6 = 0
        expr_number(&a, "3");
        expr_symbol(&a, "t");
        expr_mul(&a, 2);
        expr_number(&a, "-6");
        ExprIndex lin = expr_add(&a, 2);
        show(&a, "solve(3 t - 6 = 0, t)", expr_solve_linear(&a, lin, expr_symbol(&a, "t")));

        // x + y = 1, 2 x + 2 y = 3 has no unique solution
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        expr_number(&a, "-1");
        expr_add(&a, 3);
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        expr_number(&a, "2");
        expr_symbol(&a, "y");
        expr_mul(&a, 2);
        expr_number(&a, "-3");
        expr_add(&a, 3);
        ExprIndex sing = expr_vector(&a, 2);
        printf("solve(x + y = 1, 2x + 2y = 3): %s\n",
               expr_solve_linear(&a, sing, matrix(&a, 2, 1, xy)) == INVALID_INDEX ? "singular" : "solved");

        // entrywise operations
        const char* p[] = {"a", "b", "c"};
        const char* q[] = {"x", "2", "0"};
        ExprIndex Pv = matrix(&a, 3, 1, p), Qv = matrix(&a, 3, 1, q);
        show(&a, "hadamard([a; b; c], [x; 2; 0])", expr_hadamard(&a, Pv, Qv));
        show(&a, "elementwise(exp, [x; 2; 0])", expr_elementwise(&a, Qv, FUNC_EXP));
        show(&a, "total([a; b; c])", expr_total(&a, Pv));
        show(&a, "total(hadamard(p, exp(q)))", expr_total(&a, expr_hadamard(&a, Pv, expr_elementwise(&a, Qv, FUNC_EXP))));
        expr_arena_clear(&a);
    }

    expr_arena_destroy(&a);
    return 0;
}
