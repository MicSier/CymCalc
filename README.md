# CymCalc
A simple header only C library for symbolic computations. It is not ment to be feature full though I plan to improve over time. Main motivation behind the project is to replace Symbolic++ library with this in my other toy projects becouse I find Symbolic++ to be bothersome.

# How to run
Just include in your source file like this:
```c
#define CYMCALC_IMPLEMENTATION
#include "cymcalc.h"
```

since this depends on GMP you will need to include and link with it. For example you can build an example with gcc like this:
```sh
gcc examples/calculus.c -lgmp -lm                                                   # Linux (libgmp-dev)
gcc examples/calculus.c -I <insert-path-to-GMP>\include -L<insert-path-to-GMP>\lib -lgmp -static   # Windows
```

Building and regression testing use nob.h. Switch gcc to your preferred C compiler and adjust the GMP paths in nob.c if needed, then:
```sh
gcc nob.c -o nob.a
./nob.a build    # compile examples
./nob.a run      # run them
./nob.a test     # compare output against examples/*.regression.txt (diff on Linux, fc on Windows)
./nob.a record   # re-record the regression baselines
```

# How it works
Expressions are not trees of pointers. They live on a stack (`ExprArena`) in postfix, reverse Polish, order: every operator node comes right after its operands. An expression is a contiguous slice of the stack, identified by the index of its root, which is the last node of the slice.

Constructors push. Leaves push one node, and operators consume what is on top of the stack:
```c
ExprArena a;                    // grows on demand
expr_arena_init(&a);

expr_symbol(&a, "x");           // [x]
expr_number(&a, "3");           // [x 3]
expr_pow(&a);                   // [x 3 ^]              x^3
expr_symbol(&a, "x");           // [x 3 ^ x]
expr_func(&a, FUNC_SIN);        // [x 3 ^ x sin]
ExprIndex f = expr_add(&a, 2);  // [x 3 ^ x sin +]      x^3 + sin(x)
```
`expr_add` and `expr_mul` take an arity, so `expr_add(&a, 4)` sums the four expressions on top. `expr_sub`, `expr_div` and `expr_neg` are shorthands built from add, mul and pow.

Operations read an expression anywhere on the stack and push their result on top. Inputs are never modified, and no scratch nodes are left behind:
```c
ExprIndex df = expr_differentiate(&a, f, "x");   // pushes ((3 * (x ^ 2)) + (cos(x) * 1))
ExprIndex s  = expr_simplify(&a, df);           // pushes ((3 * (x ^ 2)) + cos(x))
```
Since operators consume their operands, push a copy when you want to keep an expression around:
```c
expr_copy(&a, f);
ExprIndex Sf = expr_int(&a, "x");               // unevaluated ∫(f)dx, f itself is untouched
expr_print(&a, expr_simplify(&a, Sf));          // ((1/4 * (x ^ 4)) + (-1 * cos(x)))
```
The arena grows in fixed-size chunks that never move, so pointers from `expr_at` and `expr_value` stay valid until their node is popped. `expr_arena_clear` pops everything and keeps the memory; `expr_arena_destroy` releases it.

Use marks to throw away work you no longer need:
```c
size_t m = expr_mark(&a);
/* ... */
ExprIndex r = expr_keep(&a, m, result);         // drop everything above m except result
expr_reset(&a, m);                              // or drop everything above m
```

`expr_simplify` returns a canonical form. Sums and products are flattened, numbers are folded into one constant or coefficient, like terms and like factors are combined, and operands are sorted (numbers, then symbols and their powers, then functions). So inputs that differ only in the order or grouping of `+` and `*` simplify to identical expressions:
```
y + (x + 3)        -> (3 + x + y)
x + x + 3*x        -> (5 * x)
x * x^-1           -> 1
2 * (x + 1)        -> (2 + (2 * x))
(2 + 2*x) * y      -> (2 * (1 + x) * y)      sums inside products keep their content outside
(2*x)^2            -> (4 * (x ^ 2))
```
Products of sums are not expanded.

Available operations: `expr_simplify`, `expr_compare` (the canonical order), `expr_differentiate`, `expr_integrate`, `expr_substitute`, `expr_eval_numeric`, `expr_equal`, `expr_print`, `expr_to_string`, `expr_print_tree` and `expr_print_stack`. `expr_differentiate` and `expr_integrate` return `INVALID_INDEX` and leave the stack unchanged when no rule applies. See `examples/` for more.
