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

# Notebooks
[notebooks/](notebooks/README.md) has Jupyter notebooks that walk through the examples cell by cell, with typeset output, tables and plots, for the C kernel of [HJKernel](https://github.com/MicSier/HJKernel).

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
The notebook `rsrg_ising.ipynb` in [RG](https://github.com/MicSier/RG) ports a Mathematica notebook cell by cell, in C with [HJKernel](https://github.com/MicSier/HJKernel): a real-space renormalization of the 1D Ising chain, from the decimation and the solved recursion relations down to the heat capacity. The pieces it uses:

| Mathematica | cymcalc |
|---|---|
| `e /. x -> v`, `e /. {x -> v, y -> w}` | `expr_replace`, `expr_replace_all` (simultaneous; then `expr_simplify`) |
| `N[e /. {x -> 0.2, y -> 0}]` | `expr_eval_numeric_vars` |
| `Solve[{eq1, eq2}, {x, y}]` for linear equations | `expr_solve_linear`, with each equation written as `lhs - rhs` |
| Listable `v w`, `Exp[v]`, `Total[v]` | `expr_hadamard`, `expr_elementwise`, `expr_total` |
| `Simplify[a - b] == 0` for polynomials | `expr_expand(a - b)` gives `0` |
| `E^a E^b` | `exp(a) * exp(b)` simplifies to `exp(a + b)` |

The port reproduces the notebook's heat capacity table to within 1e-7 (median 3e-9). That is the size of the finite-difference noise in the original, which differs from the exact `sech(1/T)^2 / T^2` by as much.

# Gaussian expectations
The continuous-spin analogue of a trace. `expr_gauss(arena, "z")` takes `[q f]` from the stack and pushes the unevaluated expectation `E[z ~ N(0, q)](f)`, a node that binds `z` inside `f`. `expr_expectation(arena, f, "z", q)` builds it and evaluates it like `expr_simplify` does. `expr_simplify` uses closed forms where a rule applies:

- linearity: sums split, and factors free of `z` come out
- moments: `E[z^n] = (n-1)!! q^(n/2)`, and 0 for odd `n`
- reweighting: `exp` of a quadratic in `z` shifts the mean and changes the variance of what remains
- `erf(a + b z)`, `erf(b1 z) erf(b2 z)` and `erf(b z)^2` (the `asin` kernel)
- `relu` and `step` of `c z` with `c` a number (half-line moments), and of any `c0 + c1 z` alone
- `delta(c0 + c1 z)` times anything
- odd integrands give 0
- Stein's lemma, `E[z g] = q E[g']`, when the right side closes

Anything else stays an expectation node: `expr_eval_numeric` integrates it with adaptive Gauss–Kronrod quadrature, starting with breakpoints at the kinks of `relu` and `step`. Nodes nest, so `expr_expectation2(arena, f, "z1", "z2", q11, q12, q22)` writes a bivariate Gaussian as `z2 = (q12/q11) z1 + w`, with `w` independent of `z1`.

```c
expr_symbol(&a, "z");
expr_func(&a, FUNC_ERF);
expr_number(&a, "2");
ExprIndex phi2 = expr_pow(&a);                                    // erf(z)^2
ExprIndex k = expr_expectation(&a, phi2, "z", expr_symbol(&a, "q"));
// (2 * (pi ^ -1) * asin((2 * q * ((1 + (2 * q)) ^ -1))))
```

`expr_differentiate` treats an expectation as a function of everything free in it. The variance enters through Price's theorem in its Stein form, `d/dq E[f] = E[z f'] / (2q)`, which needs one derivative of `f` fewer than `E[f''] / 2` and so is exact for `relu`. `step` differentiates to `delta`. `expr_nsolve(arena, e, "q", lo, hi, names, values, n)` finds a root by Brent's method, as `FindRoot` does, for fixed points and critical lines.

The new functions are `tanh`, `erf`, `asin`, `acos`, `relu`, `step` and `delta`, plus the symbol `pi` (`expr_pi`), which numeric evaluation reads as π.

`examples/mean_field_rg.c` uses these for signal propagation through a deep network at infinite width, read as a renormalization group in depth. One layer maps the kernel `q -> sw2 E[phi(z)^2] + sb2`. Correlations follow the correlation map, whose slope at `c = 1` is `chi = sw2 E[phi'(z)^2]`. The example derives these for erf, tanh and ReLU. It also finds the order-to-chaos line `chi = 1` and shows the depth scale diverging across it. Its checks include `sw2 = pi/4` at `sb2 = 0` for erf and `sw2 = 2` for ReLU, and the slope of the correlation map against `chi`. It also compares ReLU's correlation map with the arc-cosine kernel.

| Mathematica | cymcalc |
|---|---|
| `Expectation[f, z \[Distributed] NormalDistribution[0, Sqrt[q]]]` | `expr_expectation(a, f, "z", q)` |
| the same over `BinormalDistribution` | `expr_expectation2` |
| `FindRoot[e == 0, {q, lo, hi}]` | `expr_nsolve` |
| `Erf`, `Tanh`, `ArcSin`, `Ramp`, `HeavisideTheta`, `DiracDelta`, `Pi` | `FUNC_ERF`, `FUNC_TANH`, `FUNC_ASIN`, `FUNC_RELU`, `FUNC_STEP`, `FUNC_DELTA`, `expr_pi` |

# Moments and cumulants
A sequence `c_0, ..., c_n` is a column vector, read as the coefficients of an exponential generating function `sum_k c_k t^k / k!`. The moments `m_k = E[X^k]` are those of `M(t) = E[exp(t X)]`, the cumulants `kappa_k` those of `K(t) = log M(t)`. Results are expanded.

- `expr_egf_coeffs(arena, f, "u", n)` pushes `[f(0); f'(0); ...; f^(n)(0)]`. On a cumulant function `psi(u)` it gives the cumulants, on `exp(psi(u))` the moments. It returns `INVALID_INDEX` when a derivative has no rule.
- `expr_moments_to_cumulants` and `expr_cumulants_to_moments` convert one sequence into the other with `m_n = sum_{k=1}^n C(n-1, k-1) kappa_k m_{n-k}`, which is `M' = K' M` read coefficient by coefficient. Entries may be symbols, so the conversion writes out the Bell-polynomial formulas themselves. `m_0` may be any expression, and `kappa_0 = log m_0`.
- `expr_hermite(arena, n, x, q)` pushes the Wick power `:x^n:` for variance `q`, from `:x^(n+1): = x :x^n: - n q :x^(n-1):`. With `q = 1` it is the probabilists' Hermite polynomial `He_n(x)`.

```c
// psi(u) = -(1/nu) log(1 - th nu u - sg^2 nu u^2 / 2), the Variance Gamma cumulant function
ExprIndex k = expr_egf_coeffs(&a, psi, "u", 4);   // [0; th; (sg^2 + nu th^2); ...]
ExprIndex m = expr_cumulants_to_moments(&a, k);   // [1; th; (sg^2 + th^2 + nu th^2); ...]
```
```
m_4 from cumulants      ((k1 ^ 4) + (6 * (k1 ^ 2) * k2) + (3 * (k2 ^ 2)) + (4 * k1 * k3) + k4)
kappa_3 from moments    ((2 * (m1 ^ 3)) + (-3 * m1 * m2) + m3)
:z^4: for variance q    ((3 * (q ^ 2)) + (-6 * q * (z ^ 2)) + (z ^ 4))
```
`examples/cumulants.c` derives the cumulants of the Poisson, Gamma, Variance Gamma and Merton jump-diffusion laws from their cumulant functions, and checks Merton's jump cumulants against `expr_expectation`. It also round-trips eight symbolic moments, shows that a Gaussian has no cumulants past the second, checks `E[:z^m: :z^n:] = delta_mn n! q^n` and writes out the Gram–Charlier coefficients `E[He_n(Z)]` of a standardised law.

| Mathematica | cymcalc |
|---|---|
| `Table[D[f, {u, k}] /. u -> 0, {k, 0, n}]` | `expr_egf_coeffs(a, f, "u", n)` |
| `MomentConvert[Cumulant[n], "Moment"]` | `expr_moments_to_cumulants` |
| `MomentConvert[Moment[n], "Cumulant"]` | `expr_cumulants_to_moments` |
| `2^(-n/2) HermiteH[n, x/Sqrt[2]]` | `expr_hermite(a, n, x, 1)` |

# Generators of diffusions
For `dX = A(X) dt + B(X) dW` in the variables `vars` (a symbol or a vector of symbols), give the drift `A` (a vector, or a scalar for one variable) and the diffusion matrix `D = B B^T` (a matrix, or a scalar). `B` itself is never needed, so its square roots never appear: CIR's `sigma sqrt(x)` enters as `D = sigma^2 x`.

- `expr_generator(arena, f, vars, A, D)` pushes `L f = A . grad f + 1/2 tr(D hess f)`, expanded.
- `expr_generator_jumps(arena, f, "x", lambda, mJ, qJ)` pushes the jump part `lambda (E[f(x + J)] - f)` for jumps `J ~ N(mJ, qJ)` in `x` at rate `lambda`, through `expr_expectation`. Added to `expr_generator`, it gives the generator of a jump-diffusion.
- `expr_generator_matrix(arena, vars, A, D, n)` pushes the matrix `G` of `L` on `expr_monomials(vars, n)`. Column `j` holds the coefficients of `L` applied to monomial `j`, so that `E[p(X_t) | X_0 = x] = H(x)^T exp(t G) p` for every polynomial `p` of degree `<= n`. When `L` raises a degree, the model is not polynomial: it returns `INVALID_INDEX` and names the term on stderr.
- `expr_generator_series(arena, f, vars, A, D, "t", K)` pushes `sum_{k<=K} t^k/k! L^k f`, the short-time series of `E[f(X_t) | X_0 = vars]`.

Three helpers do the polynomial bookkeeping. `expr_monomials(arena, vars, n)` lists the monomials of degree `<= n` by degree, then by falling powers of the first variable: `1, x, y, x^2, x y, y^2, ...`. `expr_poly_coeffs(arena, e, vars, basis)` reads coefficients on such a list, and `expr_degree(arena, e, vars)` gives the total degree (`-1` for 0, `-2` if `e` is not a polynomial in `vars`).

```c
// CIR: dX = (alpha - beta X) dt + sigma sqrt(X) dW
ExprIndex x = expr_symbol(&a, "x");
expr_symbol(&a, "alpha"); expr_number(&a, "-1"); expr_symbol(&a, "beta"); expr_symbol(&a, "x");
expr_mul(&a, 3);
ExprIndex A = expr_add(&a, 2);                                  // alpha - beta x
expr_symbol(&a, "sigma"); expr_number(&a, "2"); expr_pow(&a); expr_symbol(&a, "x");
ExprIndex D = expr_mul(&a, 2);                                  // sigma^2 x
ExprIndex G = expr_generator_matrix(&a, x, A, D, 3);
ExprIndex m = expr_generator_series(&a, x, x, A, D, "t", 2);   // E[X_t] for small t
```
```
G   [0, alpha, 0, 0; 0, (-1 * beta), ((2 * alpha) + (sigma ^ 2)), 0; 0, 0, (-2 * beta), ((3 * alpha) + (3 * (sigma ^ 2))); 0, 0, 0, (-3 * beta)]
m   ((alpha * t) + (-1/2 * alpha * beta * (t ^ 2)) + x + (-1 * beta * t * x) + (1/2 * (beta ^ 2) * (t ^ 2) * x))
```
`examples/generators.c` builds the generators of CIR, CIR with `Y = int X dt` (for bond prices), GBM, Heston and SABR. It checks GBM's diagonal matrix and the 153 x 153 matrix of CIR with `Y` at degree 16, which has 408 nonzero entries. Heston and normal SABR are accepted and lognormal SABR is refused. For Merton's jump-diffusion it checks `L x^n = sum_k C(n, k) kappa_k x^(n-k)`, with the cumulants from `expr_egf_coeffs`. Last, it checks CIR's short-time series of `E[X_t]` against the Taylor series of the exact mean.

| Mathematica | cymcalc |
|---|---|
| `CoefficientRules[e, {x, y}]` | `expr_poly_coeffs(a, e, vars, expr_monomials(a, vars, n))` |
| `Exponent[e /. {x -> s x, y -> s y}, s]` | `expr_degree(a, e, vars)` |

# LaTeX output
`expr_to_latex` writes an expression the way you would typeset it by hand. It changes the notation, not the expression: terms and factors keep their order and nothing is simplified.
```
(x + (y * -1))                   x - y
(-1/2 * x * (y ^ -2))            -\frac{x}{2 y^{2}}
((1 + x) ^ -1/2)                 \frac{1}{\sqrt{1 + x}}
exp((-1/2 * (x ^ 2)))            e^{-x^{2}/2}
(sin(x) ^ 2)                     \sin^{2}(x)
(x1 + T_c + sigma_w + eps)       x_{1} + T_{c} + \sigma_{w} + \mathit{eps}
```
- A negative term turns `+` into `-`. The numbers of a product become one coefficient, and factors with a negative exponent go under a fraction bar, except powers of matrices and blades: `M^{-1}`, `\frac{1}{2} e_{12}`.
- Exponents write fractions with a slash: `x^{3/2}`, `e^{x/(2 y)}`.
- Brackets appear only where they are needed, and grow (`\left( \right)`) around fractions.
- In symbol names, a Greek letter name becomes its command, trailing digits or what follows `_` become a subscript, and longer names are set as one word. A name that starts with a backslash is LaTeX already: `expr_symbol(&a, "\\hbar")`.

The string has no math delimiters, so it can go inside a larger formula; the caller frees it. HJKernel's `hj_latex` wants `$$ ... $$` around it:
```c
char *t = expr_to_latex(&a, e), *m = malloc(strlen(t) + 5);
sprintf(m, "$$%s$$", t);
hj_latex(m);
free(m);
free(t);
```
See `examples/latex.c` for every form.

Other operations: `expr_simplify`, `expr_expand`, `expr_compare` (the canonical order), `expr_differentiate`, `expr_integrate`, `expr_substitute`, `expr_eval_numeric`, `expr_equal`, `expr_print`, `expr_to_string`, `expr_to_latex`, `expr_print_tree` and `expr_print_stack`. `expr_differentiate` and `expr_integrate` return `INVALID_INDEX` and leave the stack unchanged when no rule applies. See `examples/` for more.
