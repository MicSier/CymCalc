#include <stdio.h>
#include <stdlib.h>
#define CYMCALC_IMPLEMENTATION
//#include "..\cymcalc.h"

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
    printf("----------------------------------------------------\n");
    printf(" Example: Symbolic differentiation and integration\n");
    printf("----------------------------------------------------\n");
    {
        // f(x) = x^3 + sin(x), pushed in postfix order
        expr_symbol(&a, "x");
        expr_number(&a, "3");
        expr_pow(&a);
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        ExprIndex f = expr_add(&a, 2);

        printf("f(x) = ");
        expr_print(&a, f);
        printf("\n");
        expr_copy(&a, f);                      // operators consume their operand,
        ExprIndex df = expr_diff(&a, "x");     // so wrap a copy and keep f intact
        ExprIndex df_sim = expr_simplify(&a, df); 

        printf("f'(x) = ");
        expr_print(&a, df);
        printf(" = ");
        expr_print(&a, df_sim);
        printf("\n");
        
        
        expr_copy(&a, f);
        ExprIndex Sf = expr_int(&a, "x");
        ExprIndex Sf_sim = expr_simplify(&a,Sf); 
        
        printf("∫f(x)dx = ");
        expr_print(&a, Sf);
        printf(" = ");
        expr_print(&a, Sf_sim);
        printf("\n");

        expr_copy(&a, df);
        ExprIndex Sdf = expr_int(&a, "x");
        ExprIndex Sdf_sim = expr_simplify(&a,Sdf);   
        expr_print(&a,Sdf);
        printf(" = ");
        expr_print(&a,Sdf_sim);
        char* comp_str = (expr_equal(&a,f,Sdf_sim))?"TRUE":"FALSE";
        printf(", so we have f(x)==∫f'(x)dx being %s\n", comp_str);
    }

    printf("--------------------------------------------\n");
    printf(" Nested expressions\n");
    printf("--------------------------------------------\n");
    {
        // h(x) = sin(x) * exp(x^2)
        expr_symbol(&a, "x");
        expr_func(&a, FUNC_SIN);
        expr_symbol(&a, "x");
        expr_number(&a, "2");
        expr_pow(&a);
        expr_func(&a, FUNC_EXP);
        ExprIndex h = expr_mul(&a, 2);

        printf("h(x) = ");
        expr_print(&a, h);
        printf("\n");

        expr_copy(&a, h);
        ExprIndex dh = expr_simplify(&a, expr_diff(&a, "x"));
        
        printf("h'(x) = ");
        expr_print(&a, dh);
        printf("\n");

        expr_copy(&a, h);
        ExprIndex Sh = expr_simplify(&a, expr_int(&a, "x"));

        printf("∫h(x)dx = ");
        expr_print(&a, Sh);
        printf("\n");
        


    }

    expr_arena_destroy(&a);
    return 0;
}
