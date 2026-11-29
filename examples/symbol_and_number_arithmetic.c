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

int main() {

    setup_utf8_console();

    ExprArena a;
    expr_arena_init(&a);
    printf("----------------------------------------------------\n");
    printf(" Example: Number and symbol arithmetic\n");
    printf("----------------------------------------------------\n");
    {
        expr_symbol(&a, "x");
        expr_number(&a, "-7/20");
        expr_add(&a, 2);
        expr_number(&a, "5");
        ExprIndex m = expr_mul(&a, 2);                       // ((x + -7/20) * 5)
        expr_print(&a, m);
        printf(" = ");

        ExprIndex ms = expr_simplify(&a, m);
        expr_print(&a, ms);
        printf("\n");
    }
    {
        expr_symbol(&a, "x");
        expr_number(&a, "-7/20");
        expr_mul(&a, 2);
        expr_number(&a, "5");
        ExprIndex m = expr_mul(&a, 2);                       // ((x * -7/20) * 5)
        expr_print(&a, m);
        printf(" = ");
        ExprIndex ms = expr_simplify(&a, m);
        expr_print(&a, ms);
        printf("\n");
    }

    expr_arena_destroy(&a);
    return 0;
}
