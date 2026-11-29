#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION
////#include "..\cymcalc.h"

#ifdef _WIN32
#include <windows.h>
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
    printf("--------------------------------------------\n");
    printf(" Example: Evaluation\n");
    printf("--------------------------------------------\n");

    // g(y) = 3/2 * y + log(y), pushed in postfix order
    expr_number(&a, "3/2");
    expr_symbol(&a, "y");
    expr_mul(&a, 2);
    expr_symbol(&a, "y");
    expr_func(&a, FUNC_LOG);
    ExprIndex g = expr_add(&a, 2);

    printf("g(y) = ");
    expr_print(&a,g);
    printf("\n");

    // Evaluate g(y) at y = 4
    ExprIndex g_val = expr_simplify(&a,expr_substitute(&a, g, "y", "4"));
    printf("g(4) = ");
    expr_print(&a,g_val);
    printf("= %f \n", expr_eval_numeric(&a,g_val));

    expr_arena_destroy(&a);
    return 0;
}
