// Real-space renormalization of the 1D Ising chain with nearest (j1) and
// next-nearest (j2) neighbour couplings: a cymcalc port of the Mathematica
// notebook rsrg1dissing.nb, cell by cell.
//
// Seven spins s1..s7 are kept as 128-entry vectors over all configurations,
// so the Hamiltonian and the block-spin projector are built with entrywise
// (Listable) arithmetic, as in the notebook.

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

static void show(const char* label, ExprIndex e) {
    printf("%s = ", label);
    expr_print(&a, e);
    printf("\n");
}

static ExprIndex S(ExprIndex e) {
    return expr_simplify(&a, e);
}

// e /. {S1 -> x1, S2 -> x2, S3 -> x3}
static ExprIndex at_blocks(ExprIndex e, const char* x1, const char* x2, const char* x3) {
    const char* names[3] = {"S1", "S2", "S3"};
    ExprIndex vals[3];
    vals[0] = expr_number(&a, x1);
    vals[1] = expr_number(&a, x2);
    vals[2] = expr_number(&a, x3);
    return S(expr_replace_all(&a, e, names, vals, 3));
}

// Heat capacity per spin from the notebook's Out[39] (Mathematica 13).
static const double mathematica_cw[30] = {
    0.038441719455809924, 0.08236232696356985, 0.13690220645419993, 0.19661193418248532,
    0.2561679956425422,   0.3110223998070704,  0.3577953082730308,  0.39440306329852065,
    0.4199743428578979,   0.43463359359896453, 0.43922879360280725, 0.4350620999597291,
    0.4236588251638183,   0.4065899341376676,  0.38534931358450664, 0.36127851577620007,
    0.33552912992007444,  0.3090518073434177,  0.28260328062875223, 0.256763584614016,
    0.2319586745821065,   0.20848445164848572, 0.18653052052286426, 0.1662013975519305,
    0.1475356032483899,   0.13052183310158164, 0.11511215344484015, 0.10123306469396877,
    0.08879436919073624,  0.07769555478098727};

int main(void) {

    setup_utf8_console();
    expr_arena_init(&a);

    printf("----------------------------------------------------\n");
    printf(" BASIS, PROJECTOR, HAMILTONIAN\n");
    printf("----------------------------------------------------\n");
    // s[i] = spin i over all 2^7 configurations: -2 * (bit i-1 of j) + 1
    const int n = 7, nk = 1 << 7;
    ExprIndex s[8];
    for (int i = 1; i <= n; i++) {
        for (int j = 0; j < nk; j++) expr_number(&a, ((j >> (i - 1)) & 1) ? "-1" : "1");
        s[i] = expr_vector(&a, nk);
    }
    for (int j = 0; j < nk; j++) expr_number(&a, "1");
    ExprIndex e = expr_vector(&a, nk);

    // P = (e + s[1] S1)(e + s[4] S2)(e + s[7] S3) / 32, entrywise
    const int site[3] = {1, 4, 7};
    const char* block[3] = {"S1", "S2", "S3"};
    ExprIndex f[3];
    for (int k = 0; k < 3; k++) {
        expr_copy(&a, e);
        expr_copy(&a, s[site[k]]);
        expr_symbol(&a, block[k]);
        expr_mul(&a, 2);
        f[k] = S(expr_add(&a, 2));
    }
    expr_hadamard(&a, expr_hadamard(&a, f[0], f[1]), f[2]);
    expr_number(&a, "1/32");
    ExprIndex P = S(expr_mul(&a, 2));

    // h = j1 Sum[s[i] s[i+1], {i, 6}] + j2 Sum[s[i] s[i+2], {i, 5}]
    expr_symbol(&a, "j1");
    for (int i = 1; i <= 6; i++) expr_hadamard(&a, s[i], s[i + 1]);
    expr_add(&a, 6);
    expr_mul(&a, 2);
    expr_symbol(&a, "j2");
    for (int i = 1; i <= 5; i++) expr_hadamard(&a, s[i], s[i + 2]);
    expr_add(&a, 5);
    expr_mul(&a, 2);
    ExprIndex h = S(expr_add(&a, 2));
    printf("configurations: %u, first entries of h: ", expr_mat_rows(&a, h));
    for (uint32_t j = 0; j < 3; j++) {
        expr_print(&a, expr_mat_entry(&a, h, j, 0));
        printf(j < 2 ? ", " : "\n");
    }

    printf("----------------------------------------------------\n");
    printf(" DECIMATION\n");
    printf("----------------------------------------------------\n");
    // Z = trace[P, h] = Sum[P[[i]] Exp[h[[i]]], {i, nk}]
    ExprIndex Z = expr_expand(&a, expr_total(&a, expr_hadamard(&a, P, expr_elementwise(&a, h, FUNC_EXP))));
    printf("Z has %u terms\n", expr_arity(&a, Z));
    ExprIndex Z0 = at_blocks(Z, "0", "0", "0");
    expr_copy(&a, Z);
    expr_copy(&a, Z0);
    ExprIndex dZ = S(expr_sub(&a));
    ExprIndex Z1 = at_blocks(dZ, "1", "1", "0");
    ExprIndex Z2 = at_blocks(dZ, "1", "0", "1");
    show("Z0", Z0);
    show("Z1", Z1);
    show("Z2", Z2);

    // Z - Z0 - Z1 (S1 S2 + S2 S3) - Z2 S1 S3
    expr_copy(&a, Z);
    expr_copy(&a, Z0);
    expr_neg(&a);
    expr_copy(&a, Z1);
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S2");
    expr_mul(&a, 2);
    expr_symbol(&a, "S2");
    expr_symbol(&a, "S3");
    expr_mul(&a, 2);
    expr_add(&a, 2);
    expr_mul(&a, 2);
    expr_neg(&a);
    expr_copy(&a, Z2);
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S3");
    expr_mul(&a, 3);
    expr_neg(&a);
    show("expand(Z - Z0 - Z1 (S1 S2 + S2 S3) - Z2 S1 S3)", expr_expand(&a, expr_add(&a, 4)));

    printf("----------------------------------------------------\n");
    printf(" SOLVING RESULTING EQUATION\n");
    printf("----------------------------------------------------\n");
    // lhs = Log[aZ0 + aZ1 (S1 S2 + S2 S3) + aZ2 S1 S3]
    // rhs = A0 + J1 (S1 S2 + S2 S3) + J2 S1 S3
    expr_symbol(&a, "aZ0");
    expr_symbol(&a, "aZ1");
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S2");
    expr_mul(&a, 2);
    expr_symbol(&a, "S2");
    expr_symbol(&a, "S3");
    expr_mul(&a, 2);
    expr_add(&a, 2);
    expr_mul(&a, 2);
    expr_symbol(&a, "aZ2");
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S3");
    expr_mul(&a, 3);
    expr_add(&a, 3);
    expr_func(&a, FUNC_LOG);
    expr_symbol(&a, "A0");
    expr_symbol(&a, "J1");
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S2");
    expr_mul(&a, 2);
    expr_symbol(&a, "S2");
    expr_symbol(&a, "S3");
    expr_mul(&a, 2);
    expr_add(&a, 2);
    expr_mul(&a, 2);
    expr_symbol(&a, "J2");
    expr_symbol(&a, "S1");
    expr_symbol(&a, "S3");
    expr_mul(&a, 3);
    expr_add(&a, 3);
    ExprIndex eq = expr_sub(&a); // lhs - rhs = 0

    ExprIndex eq1 = at_blocks(eq, "1", "1", "1");
    ExprIndex eq2 = at_blocks(eq, "1", "1", "-1");
    ExprIndex eq3 = at_blocks(eq, "1", "-1", "1");
    show("eq1 (= 0)", eq1);
    show("eq2 (= 0)", eq2);
    show("eq3 (= 0)", eq3);

    expr_copy(&a, eq1);
    expr_copy(&a, eq2);
    expr_copy(&a, eq3);
    ExprIndex eqs = expr_vector(&a, 3);
    expr_symbol(&a, "A0");
    expr_symbol(&a, "J1");
    expr_symbol(&a, "J2");
    ExprIndex unknowns = expr_vector(&a, 3);
    ExprIndex sol = expr_solve_linear(&a, eqs, unknowns);
    show("A0", expr_mat_entry(&a, sol, 0, 0));
    show("J1", expr_mat_entry(&a, sol, 1, 0));
    show("J2", expr_mat_entry(&a, sol, 2, 0));

    // A0 /. {aZ0 -> Z0, aZ1 -> Z1, aZ2 -> Z2}, and the same for J1, J2
    const char* az[3] = {"aZ0", "aZ1", "aZ2"};
    ExprIndex zs[3] = {Z0, Z1, Z2};
    ExprIndex A0 = S(expr_replace_all(&a, expr_mat_entry(&a, sol, 0, 0), az, zs, 3));
    ExprIndex J1 = S(expr_replace_all(&a, expr_mat_entry(&a, sol, 1, 0), az, zs, 3));
    ExprIndex J2 = S(expr_replace_all(&a, expr_mat_entry(&a, sol, 2, 0), az, zs, 3));
    printf("A0(j1, j2), J1(j1, j2), J2(j1, j2): %zu, %zu, %zu nodes\n",
           expr_size(&a, A0), expr_size(&a, J1), expr_size(&a, J2));
    const char* jj[2] = {"j1", "j2"};
    double one_zero[2] = {1.0, 0.0};
    double j2_10 = expr_eval_numeric_vars(&a, J2, jj, one_zero, 2);
    printf("at j1 = 1, j2 = 0: A0 = %.10f, J1 = %.10f (exact chain: atanh(tanh(1)^3) = %.10f), J2 = %.10f\n",
           expr_eval_numeric_vars(&a, A0, jj, one_zero, 2), expr_eval_numeric_vars(&a, J1, jj, one_zero, 2),
           atanh(pow(tanh(1.0), 3)), fabs(j2_10) < 1e-12 ? 0.0 : j2_10);

    printf("----------------------------------------------------\n");
    printf(" CALCULATING HEAT CAPACITY\n");
    printf("----------------------------------------------------\n");
    // Exact chain: ln Z / N = log(exp(b) + exp(-b)), C = b^2 d^2/db^2 of it.
    expr_symbol(&a, "b");
    expr_func(&a, FUNC_EXP);
    expr_number(&a, "-1");
    expr_symbol(&a, "b");
    expr_mul(&a, 2);
    expr_func(&a, FUNC_EXP);
    expr_add(&a, 2);
    expr_func(&a, FUNC_LOG);
    expr_diff(&a, "b");
    expr_diff(&a, "b");
    expr_symbol(&a, "b");
    expr_number(&a, "2");
    expr_pow(&a);
    ExprIndex C_exact = S(expr_mul(&a, 2));
    show("exact C(b)", C_exact);

    // The notebook's loop, step for step.
    double ds = 0.001, t0 = 0.2, j1x = 1, j2x = 0;
    double cw[30][2];
    double max_mma = 0, max_exact = 0;
    const char* bname[1] = {"b"};
    // The finite differences amplify rounding to about 1e-7 at low T, so the
    // table shows 4 decimals; the checks below state the precise agreement.
    FILE* csv = getenv("RSRG_CSV") ? fopen(getenv("RSRG_CSV"), "w") : NULL;
    if (csv) fprintf(csv, "T,C_rg,C_exact,C_mathematica\n");
    printf("     T        C (RG)   C (exact)\n");
    for (int i = 0; i < 30; i++) {
        double em0[5] = {0, 0, 0, 0, 0}, em = 0;
        for (int k = 0; k < 5; k++) {
            double nj[2] = {j1x * t0, j2x * t0};
            em = 0;
            for (int it = 1; it <= 45; it++) {
                double nA0 = expr_eval_numeric_vars(&a, A0, jj, nj, 2);
                double nJ1 = expr_eval_numeric_vars(&a, J1, jj, nj, 2);
                double nJ2 = expr_eval_numeric_vars(&a, J2, jj, nj, 2);
                em = em + nA0 / pow(3.0, it);
                nj[0] = nJ1;
                nj[1] = nJ2;
            }
            em0[k] = em;
            t0 = t0 + ds;
        }
        t0 = t0 - 5 * ds;
        double d20 = em0[2] - 2 * em0[1] + em0[0];
        double d30 = em0[3] - 3 * em0[2] + 3 * em0[1] - em0[0];
        double d40 = em0[4] - 4 * em0[3] + 6 * em0[2] - 4 * em0[1] + em0[0];
        double cm = t0 * t0 * (d20 - d30 + 11.0 / 12.0 * d40) / (ds * ds);
        double t1 = 1 / t0;
        cw[i][0] = t1;
        cw[i][1] = cm / 2;
        double exact = expr_eval_numeric_vars(&a, C_exact, bname, &t0, 1);
        printf("%10.6f %10.4f %11.4f\n", cw[i][0], cw[i][1], exact);
        if (csv) fprintf(csv, "%.17g,%.17g,%.17g,%.17g\n", cw[i][0], cw[i][1], exact, mathematica_cw[i]);
        if (fabs(cw[i][1] - mathematica_cw[i]) > max_mma) max_mma = fabs(cw[i][1] - mathematica_cw[i]);
        if (fabs(cw[i][1] - exact) > max_exact) max_exact = fabs(cw[i][1] - exact);
        t0 = t0 + 0.1;
    }
    if (csv) fclose(csv);
    printf("matches Mathematica's cw to 1e-6: %s\n", max_mma < 1e-6 ? "TRUE" : "FALSE");
    printf("matches the exact solution to 1e-6: %s\n", max_exact < 1e-6 ? "TRUE" : "FALSE");
    if (getenv("RSRG_VERBOSE"))
        fprintf(stderr, "max |C - Mathematica| = %.3g, max |C - exact| = %.3g\n", max_mma, max_exact);

    expr_arena_destroy(&a);
    return 0;
}
