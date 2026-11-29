#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION
#ifdef _WIN32
#include "..\cymcalc.h"
#else
#include "../cymcalc.h"
#endif

#ifdef _WIN32
#include <windows.h>
#endif

void setup_utf8_console() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
}

int main() {

    setup_utf8_console();

    ExprArena a;
    expr_arena_init(&a);
    printf("----------------------------------------------------\n");
    printf(" Example: Number arithmetic\n");
    printf("----------------------------------------------------\n");
    {
        expr_number(&a, "3");
        expr_number(&a, "5");
        ExprIndex r = expr_add(&a, 2);                       // (3 + 5)
        expr_print(&a, r);
        printf(" = ");
        ExprIndex rs = expr_simplify(&a, r);
        expr_print(&a, rs);
        printf("\n");
    }
    {
        expr_number(&a, "3");
        expr_number(&a, "-7/20");
        expr_add(&a, 2);
        expr_number(&a, "5");
        ExprIndex t = expr_mul(&a, 2);                       // ((3 + -7/20) * 5)
        expr_print(&a, t);
        printf(" = ");
        ExprIndex ts = expr_simplify(&a, t);
        expr_print(&a, ts);
        printf("\n");
    }
    {
        expr_number(&a, "3");
        expr_number(&a, "-7/20");
        expr_mul(&a, 2);
        expr_number(&a, "5");
        ExprIndex t = expr_mul(&a, 2);                       // ((3 * -7/20) * 5)
        expr_print(&a, t);
        printf(" = ");
        ExprIndex ts = expr_simplify(&a, t);
        expr_print(&a, ts);
        printf("\n");
    }

    expr_arena_destroy(&a);
    return 0;
}
