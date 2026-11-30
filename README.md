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

`expr_expand` simplifies and then multiplies out products and integer powers of sums, giving a polynomial normal form:
```
(x + y)^2                    -> ((x ^ 2) + (2 * x * y) + (y ^ 2))
(x + y)^2 - x^2 - 2xy - y^2  -> 0
```

# Vectors and matrices
A matrix is one more node on the stack, consuming its entries row by row. Vectors are `n x 1` matrices:
```c
expr_symbol(&a, "a"); expr_symbol(&a, "b");
expr_symbol(&a, "c"); expr_symbol(&a, "d");
ExprIndex M = expr_matrix(&a, 2, 2);            // [a, b; c, d]
expr_symbol(&a, "x"); expr_symbol(&a, "y");
ExprIndex v = expr_vector(&a, 2);               // [x; y]

expr_copy(&a, M); expr_copy(&a, v);
expr_simplify(&a, expr_mul(&a, 2));             // [((a * x) + (b * y)); ((c * x) + (d * y))]
```
Sums, products, scalar multiples and integer powers (including `M^-1` and `M^0`) are built with `expr_add`, `expr_mul` and `expr_pow` and evaluated by `expr_simplify`. Scalars commute, matrix factors keep their order, and shape mismatches stop with an error naming both shapes. Derivatives and integrals of matrices are taken entry by entry.

| | |
|---|---|
| `expr_transpose`, `expr_trace` | |
| `expr_det` | expanded polynomial in the entries; division-free Laplace expansion with cached minors |
| `expr_inverse` | adjugate / determinant; `INVALID_INDEX` when the determinant is 0 |
| `expr_charpoly(m, "t")` | `det(t*I - m)`, expanded |
| `expr_dot`, `expr_cross` | |
| `expr_jacobian`, `expr_gradient`, `expr_hessian` | with respect to a symbol or a vector of symbols |
| `expr_identity`, `expr_mat_entry`, `expr_eval_numeric_matrix` | |

```
inverse([2, 1, 0; 1, 3, 1; 0, 1, 4])  -> [11/18, -2/9, 1/18; -2/9, 4/9, -1/9; 1/18, -1/9, 5/18]
charpoly([eps, g*k; g*k, -eps], E)   -> ((E ^ 2) + (-1 * (eps ^ 2)) + (-1 * (g ^ 2) * (k ^ 2)))
hessian(x^2 y + sin(y), [x; y])       -> [(2 * y), (2 * x); (2 * x), (-1 * sin(y))]
```
Entries of a symbolic inverse are not reduced to a common denominator, so `M * inverse(M)` only becomes the identity once numbers are substituted. See `examples/linear_algebra.c`.

# Geometric algebra
Basis blades are leaves on the stack, so a multivector is an ordinary expression such as `x*e1 + y*e12`. Pick the algebra with a metric string, one character per basis vector, and the index of the first one:
```c
expr_ga_algebra(&a, "+++", 1);    // 3D Euclidean: e1, e2, e3
expr_ga_algebra(&a, "0++", 0);    // 2D projective (PGA): e0^2 = 0
expr_ga_algebra(&a, "+---", 0);   // spacetime algebra
expr_ga_algebra(&a, "++++-", 1);  // 3D conformal
```
`expr_mul` + `expr_simplify` is the geometric product: scalars commute, blades multiply in order. The result has one term per blade, with expanded coefficients:
```c
expr_ga_basis(&a, 2); expr_ga_basis(&a, 1);
expr_simplify(&a, expr_mul(&a, 2));   // (-1 * e12)
```
`expr_pow` takes integer powers, negative ones through the inverse. `exp` works on a scalar plus one blade multiple, or on any multivector whose non-scalar part squares to a number, which covers rotors, boosts and translators. `d/dx` and `∫ dx` act on each coefficient.

| | |
|---|---|
| `expr_ga_wedge`, `expr_ga_lcontract`, `expr_ga_scalar_product` | outer product, left contraction, scalar part of the product |
| `expr_ga_regressive` | `A v B` through complements, so it needs no metric and works in PGA |
| `expr_ga_grade`, `expr_ga_reverse`, `expr_ga_involute`, `expr_ga_conjugate` | |
| `expr_ga_dual` | `A I^-1`, for non-degenerate metrics |
| `expr_ga_norm2`, `expr_ga_inverse`, `expr_ga_sandwich` | `<A ~A>`, `~A / (A ~A)`, `R X ~R` |
| `expr_ga_component`, `expr_ga_from_vector`, `expr_ga_to_vector` | read a coefficient; convert to and from matrix vectors |

```
u ^ v ^ w                        -> det[u; v; w] * e123
dual(u ^ v)                      -> the cross product u x v
exp(-theta/2 e12) e1 ~(...)      -> ((cos(theta/2)^2 - sin(theta/2)^2) e1 + 2 cos(theta/2) sin(theta/2) e2)
(1, 0) v (0, 1) in 2D PGA        -> (e0 + (-1 * e1) + (-1 * e2))     the line x + y = 1
```
See `examples/geometric_algebra.c`.

# Coming from Mathematica
`examples/rsrg_ising.c` ports a Mathematica notebook cell by cell: a real-space renormalization of the 1D Ising chain, from the decimation and the solved recursion relations down to the heat capacity. The pieces it uses:

| Mathematica | cymcalc |
|---|---|
| `e /. x -> v`, `e /. {x -> v, y -> w}` | `expr_replace`, `expr_replace_all` (simultaneous; then `expr_simplify`) |
| `N[e /. {x -> 0.2, y -> 0}]` | `expr_eval_numeric_vars` |
| `Solve[{eq1, eq2}, {x, y}]` for linear equations | `expr_solve_linear`, with each equation written as `lhs - rhs` |
| Listable `v w`, `Exp[v]`, `Total[v]` | `expr_hadamard`, `expr_elementwise`, `expr_total` |
| `Simplify[a - b] == 0` for polynomials | `expr_expand(a - b)` gives `0` |
| `E^a E^b` | `exp(a) * exp(b)` simplifies to `exp(a + b)` |

The port reproduces the notebook's heat capacity table to within 1e-7 (median 3e-9). That is the size of the finite-difference noise in the original, which differs from the exact `sech(1/T)^2 / T^2` by as much.

Other operations: `expr_simplify`, `expr_expand`, `expr_compare` (the canonical order), `expr_differentiate`, `expr_integrate`, `expr_substitute`, `expr_eval_numeric`, `expr_equal`, `expr_print`, `expr_to_string`, `expr_print_tree` and `expr_print_stack`. `expr_differentiate` and `expr_integrate` return `INVALID_INDEX` and leave the stack unchanged when no rule applies. See `examples/` for more.
