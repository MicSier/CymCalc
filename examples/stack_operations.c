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

// Operations must push exactly their result: nothing left behind, nothing consumed.
static void check_clean(ExprArena* a, const char* op, size_t before, ExprIndex r) {
    size_t grew = a->used - before;
    size_t size = (r == INVALID_INDEX) ? 0 : expr_size(a, r);
    printf("  %s: pushed %zu nodes, result has %zu, result on top: %s\n",
           op, grew, size, (r == INVALID_INDEX || r == a->used - 1) ? "yes" : "NO");
}

static ExprArena a;

int main() {

    setup_utf8_console();
    expr_arena_init(&a);

    printf("----------------------------------------------------\n");
    printf(" Example: Postfix layout\n");
    printf("----------------------------------------------------\n");
    {
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_pow(&a);
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        ExprIndex f = expr_add(&a, 2);
        show(&a, "f", f);
        expr_print_stack(&a);
        printf("root %zu spans [%zu, %zu], operands at %zu and %zu\n",
               f, expr_start(&a, f), f, expr_child(&a, f, 0), expr_child(&a, f, 1));
        expr_print_tree(&a, f);
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: n-ary nodes\n");
    printf("----------------------------------------------------\n");
    {
        // 1/2 + 1/3 + 1/6 + 1/4
        expr_number(&a, "1/2");
        expr_number(&a, "1/3");
        expr_number(&a, "1/6");
        expr_number(&a, "1/4");
        ExprIndex s = expr_add(&a, 4);
        show(&a, "s", s);
        size_t before = a.used;
        ExprIndex ss = expr_simplify(&a, s);
        show(&a, "simplify(s)", ss);
        check_clean(&a, "simplify", before, ss);

        // 2 * x * 3
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        ExprIndex p = expr_mul(&a, 3);
        show(&a, "p", p);
        before = a.used;
        ExprIndex ps = expr_simplify(&a, p);
        show(&a, "simplify(p)", ps);
        check_clean(&a, "simplify", before, ps);

        // eval of an n-ary expression after substitution: x + 2*x + 3 at x = 1/2
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        expr_number(&a, "3");
        ExprIndex q = expr_add(&a, 3);
        show(&a, "q", q);
        ExprIndex q_half = expr_substitute(&a, q, "x", "1/2");
        show(&a, "q(1/2)", q_half);
        printf("q(1/2) ~ %f\n", expr_eval_numeric(&a, q_half));

        // empty sum and product
        ExprIndex e0 = expr_add(&a, 0);
        ExprIndex e1 = expr_mul(&a, 0);
        printf("empty sum = %f, empty product = %f\n",
               expr_eval_numeric(&a, e0), expr_eval_numeric(&a, e1));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: copy, equality, marks\n");
    printf("----------------------------------------------------\n");
    {
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        ExprIndex g = expr_func(&a, FUNC_EXP);
        ExprIndex g2 = expr_copy(&a, g);
        printf("copy equal: %s, same index: %s\n",
               expr_equal(&a, g, g2) ? "TRUE" : "FALSE", g == g2 ? "TRUE" : "FALSE");

        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_pow(&a);
        ExprIndex g3 = expr_func(&a, FUNC_EXP);
        printf("exp(x^2) == exp(x^3): %s\n", expr_equal(&a, g, g3) ? "TRUE" : "FALSE");

        // Scratch work above a mark, keeping only the answer.
        size_t mark = expr_mark(&a);
        expr_number(&a, "100");  // scratch
        expr_symbol(&a, "y");    // scratch
        expr_copy(&a, g);
        ExprIndex dg = expr_diff(&a, "x");
        ExprIndex kept = expr_keep(&a, mark, expr_simplify(&a, dg));
        show(&a, "kept", kept);
        printf("  kept starts at mark: %s, stack size now %zu\n",
               expr_start(&a, kept) == mark ? "yes" : "NO", a.used);

        expr_reset(&a, mark);
        printf("  after reset: stack size %zu, numbers %zu, names %zu\n",
               a.used, a.nums.used, a.syms.used);
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Derived constructors\n");
    printf("----------------------------------------------------\n");
    {
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        ExprIndex d = expr_sub(&a);
        show(&a, "x - 3", d);
        show(&a, "  simplified", expr_simplify(&a, d));

        expr_symbol(&a, "x");
        expr_number(&a, "4");
        ExprIndex q = expr_div(&a);
        show(&a, "x / 4", q);
        show(&a, "  simplified", expr_simplify(&a, q));

        expr_number(&a, "2/3");
        ExprIndex n = expr_neg(&a);
        show(&a, "-(2/3)", n);
        show(&a, "  simplified", expr_simplify(&a, n));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Calculus on the stack\n");
    printf("----------------------------------------------------\n");
    {
        // generalized product rule: d/dx (x * sin(x) * exp(x))
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_EXP);
        ExprIndex p = expr_mul(&a, 3);
        show(&a, "p", p);
        size_t before = a.used;
        ExprIndex dp = expr_differentiate(&a, p, "x");
        show(&a, "p'", dp);
        check_clean(&a, "differentiate", before, dp);
        show(&a, "p' simplified", expr_simplify(&a, dp));

        // leading constant pulled out of an n-ary product: ∫ 1/2 * 4 * x^2 dx
        expr_number(&a, "1/2");
        expr_number(&a, "4");
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        ExprIndex k = expr_mul(&a, 3);
        before = a.used;
        ExprIndex Sk = expr_integrate(&a, k, "x");
        show(&a, "∫k dx", Sk);
        check_clean(&a, "integrate", before, Sk);
        show(&a, "  simplified", expr_simplify(&a, Sk));

        // ∫ x^-1 dx and ∫ log(x) dx
        expr_symbol(&a, "x");
        expr_number(&a, "-1");
        expr_pow(&a);
        ExprIndex r = expr_int(&a, "x");
        show(&a, "∫x^-1 dx", expr_simplify(&a, r));
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_LOG);
        ExprIndex l = expr_int(&a, "x");
        show(&a, "∫log(x) dx", expr_simplify(&a, l));

        // general power rule
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        ExprIndex xx = expr_pow(&a);
        show(&a, "d/dx x^x", expr_simplify(&a, expr_differentiate(&a, xx, "x")));
        expr_symbol(&a, "y");
        expr_number(&a, "3");
        expr_pow(&a);
        show(&a, "d/dx y^3", expr_simplify(&a, expr_diff(&a, "x")));

        // a failed operation leaves the stack untouched
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        ExprIndex xs = expr_mul(&a, 2);
        before = a.used;
        ExprIndex bad = expr_integrate(&a, xs, "x");
        printf("∫ x*sin(x) dx: %s\n", bad == INVALID_INDEX ? "not supported" : "supported");
        check_clean(&a, "failed integrate", before, bad);
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Canonical form\n");
    printf("----------------------------------------------------\n");
    {
        // operand order and grouping do not matter
        expr_symbol(&a, "y");
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_add(&a, 2);
        ExprIndex u = expr_add(&a, 2);                     // y + (x + 3)
        expr_number(&a, "3");
        expr_symbol(&a, "y");
        expr_add(&a, 2);
        expr_symbol(&a, "x");
        ExprIndex v = expr_add(&a, 2);                     // (3 + y) + x
        show(&a, "u", u);
        show(&a, "v", v);
        ExprIndex us = expr_simplify(&a, u);
        ExprIndex vs = expr_simplify(&a, v);
        show(&a, "simplify(u)", us);
        printf("simplify(u) == simplify(v): %s\n", expr_equal(&a, us, vs) ? "TRUE" : "FALSE");

        // like terms and like factors
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        show(&a, "x + x + 3*x", expr_simplify(&a, expr_add(&a, 3)));
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        show(&a, "x * x * x", expr_simplify(&a, expr_mul(&a, 3)));
        expr_symbol(&a, "x");
        expr_symbol(&a, "x");
        expr_number(&a, "-1");
        expr_pow(&a);
        show(&a, "x * x^-1", expr_simplify(&a, expr_mul(&a, 2)));
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        expr_mul(&a, 2);
        expr_symbol(&a, "y");
        expr_symbol(&a, "x");
        expr_number(&a, "-1");
        expr_mul(&a, 3);
        show(&a, "x*y + (y * x * -1)", expr_simplify(&a, expr_add(&a, 2)));

        // sorted: numbers, then symbols and their powers, then functions
        expr_symbol(&a, "y");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        show(&a, "y^2 + sin(x) + x + 3 + x^2", expr_simplify(&a, expr_add(&a, 5)));

        // numeric content of sums
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_number(&a, "1");
        expr_add(&a, 2);
        show(&a, "2 * (x + 1)", expr_simplify(&a, expr_mul(&a, 2)));
        expr_number(&a, "2");
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        expr_add(&a, 2);
        expr_symbol(&a, "y");
        show(&a, "(2 + 2*x) * y", expr_simplify(&a, expr_mul(&a, 2)));
        expr_number(&a, "1");
        expr_symbol(&a, "x");
        expr_sub(&a);
        expr_symbol(&a, "y");
        expr_mul(&a, 2);
        expr_number(&a, "-1");
        show(&a, "((1 - x) * y) * -1", expr_simplify(&a, expr_mul(&a, 2)));

        // powers
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        expr_number(&a, "2");
        show(&a, "(2*x)^2", expr_simplify(&a, expr_pow(&a)));
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_number(&a, "3");
        show(&a, "(x^2)^3", expr_simplify(&a, expr_pow(&a)));
        expr_number(&a, "2");
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_mul(&a, 2);
        expr_add(&a, 2);
        expr_number(&a, "-2");
        show(&a, "(2 + 2*x)^-2", expr_simplify(&a, expr_pow(&a)));
        expr_symbol(&a, "x");
        expr_number(&a, "1/2");
        expr_pow(&a);
        expr_symbol(&a, "x");
        expr_number(&a, "1/2");
        expr_pow(&a);
        show(&a, "x^(1/2) * x^(1/2)", expr_simplify(&a, expr_mul(&a, 2)));

        // functions
        expr_symbol(&a, "y");
        expr_func(&a, FUNC_LOG);
        expr_func(&a, FUNC_EXP);
        expr_number(&a, "0");
        expr_func(&a, FUNC_SIN);
        show(&a, "exp(log(y)) + sin(0)", expr_simplify(&a, expr_add(&a, 2)));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Expansion\n");
    printf("----------------------------------------------------\n");
    {
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        expr_add(&a, 2);
        expr_number(&a, "2");
        ExprIndex sq = expr_pow(&a);
        show(&a, "simplify((x + y)^2)", expr_simplify(&a, sq));
        show(&a, "expand((x + y)^2)", expr_expand(&a, sq));

        // (x + y)^2 - x^2 - 2*x*y - y^2
        expr_copy(&a, sq);
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_neg(&a);
        expr_number(&a, "-2");
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        expr_mul(&a, 3);
        expr_symbol(&a, "y");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_neg(&a);
        show(&a, "expand((x+y)^2 - x^2 - 2xy - y^2)", expr_expand(&a, expr_add(&a, 4)));

        expr_symbol(&a, "a");
        expr_symbol(&a, "b");
        expr_sub(&a);
        expr_symbol(&a, "a");
        expr_symbol(&a, "b");
        expr_add(&a, 2);
        show(&a, "expand((a - b) * (a + b))", expr_expand(&a, expr_mul(&a, 2)));

        expr_number(&a, "1");
        expr_symbol(&a, "x");
        expr_add(&a, 2);
        expr_number(&a, "-2");
        show(&a, "expand((1 + x)^-2)", expr_expand(&a, expr_pow(&a)));

        expr_symbol(&a, "x");
        expr_number(&a, "1");
        expr_add(&a, 2);
        expr_func(&a, FUNC_SIN);
        expr_number(&a, "2");
        expr_symbol(&a, "y");
        expr_add(&a, 2);
        show(&a, "expand(sin(x + 1) * (2 + y))", expr_expand(&a, expr_mul(&a, 2)));
        expr_arena_clear(&a);
    }

    printf("----------------------------------------------------\n");
    printf(" Example: Substitution and exponentials\n");
    printf("----------------------------------------------------\n");
    {
        // exp(x) exp(y) exp(-x) -> exp(y), exp(x)^3 -> exp(3 x)
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_EXP);
        expr_symbol(&a, "y");
        expr_func(&a, FUNC_EXP);
        expr_symbol(&a, "x");
        expr_neg(&a);
        expr_func(&a, FUNC_EXP);
        show(&a, "exp(x) exp(y) exp(-x)", expr_simplify(&a, expr_mul(&a, 3)));
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_EXP);
        expr_number(&a, "3");
        show(&a, "exp(x)^3", expr_simplify(&a, expr_pow(&a)));
        expr_number(&a, "2");
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_EXP);
        expr_symbol(&a, "y");
        expr_func(&a, FUNC_LOG);
        expr_func(&a, FUNC_EXP);
        show(&a, "2 exp(x) exp(log(y))", expr_simplify(&a, expr_mul(&a, 3)));

        // f /. x -> y + 1
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_symbol(&a, "x");
        ExprIndex f = expr_add(&a, 2);
        expr_symbol(&a, "y");
        expr_number(&a, "1");
        ExprIndex y1 = expr_add(&a, 2);
        ExprIndex g = expr_replace(&a, f, "x", y1);
        show(&a, "x^2 + x /. x -> y + 1", g);
        show(&a, "  expanded", expr_expand(&a, g));

        // simultaneous replacement swaps x and y
        expr_symbol(&a, "x");
        expr_symbol(&a, "y");
        expr_number(&a, "2");
        expr_pow(&a);
        ExprIndex xy = expr_mul(&a, 2);
        const char* names[2] = {"x", "y"};
        ExprIndex vals[2];
        vals[0] = expr_symbol(&a, "y");
        vals[1] = expr_symbol(&a, "x");
        show(&a, "x y^2 /. {x -> y, y -> x}", expr_simplify(&a, expr_replace_all(&a, xy, names, vals, 2)));

        // numeric evaluation with bound symbols
        double v[2] = {0.5, 2.0};
        printf("x y^2 at x = 0.5, y = 2: %.6f\n", expr_eval_numeric_vars(&a, xy, names, v, 2));
        expr_arena_clear(&a);
    }

    expr_arena_destroy(&a);
    return 0;
}
