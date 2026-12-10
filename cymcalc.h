#ifndef CYMCALC_H
#define CYMCALC_H

#include <gmp.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

//-----------------------------------------------
// Representation
//-----------------------------------------------
//
// Every expression lives in an ExprArena, which is a *stack* of nodes stored
// in postfix (reverse Polish) order: an operator node comes directly after its
// operands. An expression is therefore a contiguous slice of the stack and is
// identified by the index of its root, which is the LAST node of that slice.
//
// Constructors push onto the top of the stack. Leaves push a single node;
// operators consume the expressions currently on top of the stack:
//
//     expr_symbol(a, "x");        // [x]
//     expr_number(a, "3");        // [x 3]
//     expr_pow(a);                // [x 3 ^]              x^3
//     expr_symbol(a, "x");        // [x 3 ^ x]
//     expr_func(a, FUNC_SIN);     // [x 3 ^ x sin]
//     expr_add(a, 2);             // [x 3 ^ x sin +]      x^3 + sin(x)
//
// Operations (simplify, differentiate, ...) read an expression anywhere in the
// arena and push their result on top of the stack, returning its root index.
// Inputs are never modified, results never share nodes with their inputs, and
// no scratch nodes are left behind.
//
// Nodes are 8 bytes: a type tag and one 32-bit context word. Numbers and
// symbol names live in side pools (nums, syms) that grow and shrink in
// lock-step with the node stack. All three grow on demand.

typedef enum {
    EXPR_NUMBER, // ctx = slot in arena->nums
    EXPR_SYMBOL, // ctx = slot in arena->syms
    EXPR_ADD,    // ctx = arity (number of operands)
    EXPR_MUL,    // ctx = arity (number of operands)
    EXPR_POW,    // 2 operands: base, exponent
    EXPR_FUNC,   // ctx = FuncType, 1 operand
    EXPR_DIFF,   // ctx = slot in arena->syms (variable), 1 operand
    EXPR_INT,    // ctx = slot in arena->syms (variable), 1 operand
    EXPR_MATRIX, // ctx = rows << 16 | cols, rows*cols operands in row-major order
    EXPR_BLADE,  // ctx = bitmask of basis vectors (geometric algebra), no operands
    EXPR_GAUSS   // ctx = slot in arena->syms (bound variable z), 2 operands [q f]:
                 // the expectation of f over z ~ N(0, q)
} ExprType;

// Supported functions
typedef enum {
    FUNC_SIN,
    FUNC_COS,
    FUNC_EXP,
    FUNC_LOG,
    FUNC_TANH,
    FUNC_ERF,
    FUNC_ASIN,
    FUNC_ACOS,
    FUNC_RELU, // max(0, x)
    FUNC_STEP, // Heaviside step, 1/2 at 0; d/dx relu = step
    FUNC_DELTA // Dirac delta, d/dx step = delta; integrated only in closed form
} FuncType;

typedef size_t ExprIndex;

typedef struct {
    ExprType type;
    uint32_t ctx;
} Expr;

#define INVALID_INDEX ((ExprIndex)-1)

// Pools are split into fixed-size chunks that are never moved, so the arena
// grows on demand while pointers into it (expr_at, expr_value) stay valid.
#define CYMCALC_CHUNK_BITS 12
#define CYMCALC_CHUNK_SIZE ((size_t)1 << CYMCALC_CHUNK_BITS)

typedef struct {
    mpq_t** chunks;
    size_t nchunks;
    size_t used;
} NumArena;

typedef struct {
    char*** chunks;
    size_t nchunks;
    size_t used;
} SymArena;

typedef struct {
    Expr** chunks;
    size_t nchunks;
    NumArena nums;
    SymArena syms;
    size_t used;
    // Geometric algebra metric, set with expr_ga_algebra. All zero means
    // Euclidean with basis vectors e1, e2, ...
    uint32_t ga_neg;  // basis vectors squaring to -1
    uint32_t ga_null; // basis vectors squaring to 0
    uint32_t ga_dim;  // number of basis vectors, 0 if not set
    int32_t ga_first; // index of the first basis vector when ga_dim > 0
} ExprArena;


//-----------------------------------------------
// Constructors (push onto the stack)
//-----------------------------------------------

// Leaves
ExprIndex expr_number(ExprArena* arena, const char* num_str);
ExprIndex expr_number_mpq(ExprArena* arena, const mpq_t value);
ExprIndex expr_symbol(ExprArena* arena, const char* name);
ExprIndex expr_pi(ExprArena* arena); // the symbol "pi", which numeric evaluation reads as 3.14159...

// Operators: consume operands from the top of the stack
ExprIndex expr_add(ExprArena* arena, uint32_t arity);
ExprIndex expr_mul(ExprArena* arena, uint32_t arity);
ExprIndex expr_pow(ExprArena* arena);                 // [base exponent]
ExprIndex expr_func(ExprArena* arena, FuncType f);    // [arg]
ExprIndex expr_div(ExprArena* arena);                 // [num den] -> num * den^-1
ExprIndex expr_sub(ExprArena* arena);                 // [a b]     -> a + b * -1
ExprIndex expr_neg(ExprArena* arena);                 // [a]       -> a * -1

// Calculus operators (unevaluated until simplified)
ExprIndex expr_diff(ExprArena* arena, const char* var); // [f] -> d/dvar(f)
ExprIndex expr_int(ExprArena* arena, const char* var);  // [f] -> ∫(f)dvar
// [q f] -> E[var ~ N(0, q)](f), the Gaussian expectation of f over var, which
// is bound inside f. The continuous analogue of a trace over spins.
ExprIndex expr_gauss(ExprArena* arena, const char* var);

//-----------------------------------------------
// Vectors and matrices
//-----------------------------------------------
// A matrix is a node consuming rows*cols scalar entries, row-major:
//     expr_symbol(a, "a"); expr_symbol(a, "b");
//     expr_symbol(a, "c"); expr_symbol(a, "d");
//     ExprIndex M = expr_matrix(a, 2, 2);            // [a, b; c, d]
// Vectors are n x 1 (or 1 x n) matrices. Matrix sums, products, scalar
// multiples and integer powers are built with expr_add / expr_mul / expr_pow
// and evaluated by expr_simplify, which keeps matrix factors in their order.
// The operations below accept any matrix-valued expression.

ExprIndex expr_matrix(ExprArena* arena, uint32_t rows, uint32_t cols); // rows, cols in 1..65535
ExprIndex expr_vector(ExprArena* arena, uint32_t n);                   // n x 1 column vector
ExprIndex expr_identity(ExprArena* arena, uint32_t n);                 // pushes the n x n identity

bool expr_is_matrix(const ExprArena* arena, ExprIndex e);              // explicit MATRIX node
uint32_t expr_mat_rows(const ExprArena* arena, ExprIndex m);
uint32_t expr_mat_cols(const ExprArena* arena, ExprIndex m);
ExprIndex expr_mat_entry(const ExprArena* arena, ExprIndex m, uint32_t i, uint32_t j); // 0-based

ExprIndex expr_transpose(ExprArena* arena, ExprIndex m);
ExprIndex expr_trace(ExprArena* arena, ExprIndex m);
ExprIndex expr_det(ExprArena* arena, ExprIndex m);          // expanded polynomial in the entries
ExprIndex expr_inverse(ExprArena* arena, ExprIndex m);      // INVALID_INDEX if the determinant is 0
ExprIndex expr_charpoly(ExprArena* arena, ExprIndex m, const char* var); // det(var*I - m), expanded
ExprIndex expr_dot(ExprArena* arena, ExprIndex u, ExprIndex v);
ExprIndex expr_cross(ExprArena* arena, ExprIndex u, ExprIndex v);       // 3-vectors
// vars: a symbol or a vector of symbols
ExprIndex expr_jacobian(ExprArena* arena, ExprIndex f, ExprIndex vars); // m x n, f scalar or m-vector
ExprIndex expr_gradient(ExprArena* arena, ExprIndex f, ExprIndex vars); // n x 1, f scalar
ExprIndex expr_hessian(ExprArena* arena, ExprIndex f, ExprIndex vars);  // n x n, f scalar
void expr_eval_numeric_matrix(const ExprArena* arena, ExprIndex m, double* out); // row-major
// Elementwise operations (Mathematica's Listable arithmetic)
ExprIndex expr_hadamard(ExprArena* arena, ExprIndex A, ExprIndex B);       // entrywise product
ExprIndex expr_elementwise(ExprArena* arena, ExprIndex m, FuncType f);     // f applied to each entry
ExprIndex expr_total(ExprArena* arena, ExprIndex m);                       // sum of the entries

//-----------------------------------------------
// Geometric algebra
//-----------------------------------------------
// Basis blades are leaves; a multivector is an ordinary expression such as
// x*e1 + y*e12. expr_simplify turns products into geometric products (scalars
// commute, blades multiply in order) and returns one term per blade with
// expanded coefficients, scalars first, then blades by grade and index:
//     expr_ga_algebra(a, "+++", 1);                  // 3D Euclidean: e1, e2, e3
//     expr_ga_basis(a, 1); expr_ga_basis(a, 2);
//     expr_simplify(a, expr_mul(a, 2));              // e12
// The operations below simplify their arguments first.

// metric: one of '+', '-', '0' per basis vector, e.g. "+++" (3D), "0++" (2D PGA),
// "+---" (spacetime), "++++-" (CGA). first_index names the first basis vector.
void expr_ga_algebra(ExprArena* arena, const char* metric, int first_index);
ExprIndex expr_ga_basis(ExprArena* arena, int index);       // pushes e_index
ExprIndex expr_ga_blade(ExprArena* arena, uint32_t mask);   // bit k = (k+1)-th basis vector; 0 pushes 1
ExprIndex expr_ga_pseudoscalar(ExprArena* arena);
bool expr_is_multivector(const ExprArena* arena, ExprIndex e); // simplified expression with blades

ExprIndex expr_ga_wedge(ExprArena* arena, ExprIndex A, ExprIndex B);          // A ^ B
ExprIndex expr_ga_lcontract(ExprArena* arena, ExprIndex A, ExprIndex B);      // A _| B
ExprIndex expr_ga_scalar_product(ExprArena* arena, ExprIndex A, ExprIndex B); // <A B>_0
ExprIndex expr_ga_regressive(ExprArena* arena, ExprIndex A, ExprIndex B);     // A v B, metric-free
ExprIndex expr_ga_grade(ExprArena* arena, ExprIndex A, uint32_t k);           // <A>_k
ExprIndex expr_ga_reverse(ExprArena* arena, ExprIndex A);
ExprIndex expr_ga_involute(ExprArena* arena, ExprIndex A);
ExprIndex expr_ga_conjugate(ExprArena* arena, ExprIndex A);
ExprIndex expr_ga_dual(ExprArena* arena, ExprIndex A);       // A I^-1, non-degenerate metrics
ExprIndex expr_ga_norm2(ExprArena* arena, ExprIndex A);      // <A ~A>_0
ExprIndex expr_ga_inverse(ExprArena* arena, ExprIndex A);    // ~A / (A ~A); INVALID_INDEX unless A ~A is a nonzero scalar
ExprIndex expr_ga_sandwich(ExprArena* arena, ExprIndex R, ExprIndex X); // R X ~R
ExprIndex expr_ga_component(ExprArena* arena, ExprIndex A, uint32_t mask); // coefficient of a blade
ExprIndex expr_ga_from_vector(ExprArena* arena, ExprIndex v); // [x; y; z] -> x e1 + y e2 + z e3
ExprIndex expr_ga_to_vector(ExprArena* arena, ExprIndex A);   // grade-1 coefficients as a column

//-----------------------------------------------
// Stack management
//-----------------------------------------------

void expr_arena_init(ExprArena* arena);     // an all-zero ExprArena is also ready to use
void expr_arena_clear(ExprArena* arena);    // pop everything, keep the memory for reuse
void expr_arena_destroy(ExprArena* arena);  // pop everything and release all memory

ExprIndex expr_copy(ExprArena* arena, ExprIndex e);  // push a copy of e
void expr_pop(ExprArena* arena);                      // pop the top node

// Marks let you discard scratch work:
//     size_t m = expr_mark(a);  ...  expr_reset(a, m);       // drop everything above m
//     size_t m = expr_mark(a);  ...  r = expr_keep(a, m, r); // drop everything above m except r
size_t expr_mark(const ExprArena* arena);
void expr_reset(ExprArena* arena, size_t mark);
ExprIndex expr_keep(ExprArena* arena, size_t mark, ExprIndex e);

//-----------------------------------------------
// Inspection
//-----------------------------------------------

Expr* expr_at(ExprArena* arena, ExprIndex idx); // stays valid until the node is popped
ExprType expr_type(const ExprArena* arena, ExprIndex idx);
uint32_t expr_arity(const ExprArena* arena, ExprIndex idx);
ExprIndex expr_start(const ExprArena* arena, ExprIndex idx);           // first node of the slice
size_t expr_size(const ExprArena* arena, ExprIndex idx);               // nodes in the slice
ExprIndex expr_child(const ExprArena* arena, ExprIndex idx, uint32_t k); // k-th operand
mpq_t* expr_value(ExprArena* arena, ExprIndex idx);                    // EXPR_NUMBER only
const char* expr_name(const ExprArena* arena, ExprIndex idx);          // SYMBOL / DIFF / INT
FuncType expr_ftype(const ExprArena* arena, ExprIndex idx);            // EXPR_FUNC only

int expr_equal(const ExprArena* arena, ExprIndex a_idx, ExprIndex b_idx);
// Canonical total order (<0, 0, >0); this is the order simplify sorts operands in.
int expr_compare(const ExprArena* arena, ExprIndex a_idx, ExprIndex b_idx);

//-----------------------------------------------
// Core Operations (push result, return its root)
//-----------------------------------------------

ExprIndex expr_simplify(ExprArena* arena, ExprIndex e);
// Simplify, then multiply out products and integer powers of sums.
ExprIndex expr_expand(ExprArena* arena, ExprIndex e);
// Return INVALID_INDEX (and leave the stack unchanged) when no rule applies.
ExprIndex expr_differentiate(ExprArena* arena, ExprIndex e, const char* var);
ExprIndex expr_integrate(ExprArena* arena, ExprIndex e, const char* var);

// Gaussian expectations, evaluated like expr_simplify does: in closed form
// where a rule applies, otherwise kept as an expectation node (which
// expr_eval_numeric integrates by quadrature).
//   expr_expectation:  E[var ~ N(0, q)](f)
//   expr_expectation2: E over (z1, z2) jointly Gaussian with mean 0 and
//                      covariance [[q11, q12], [q12, q22]] (q11 != 0), written
//                      as nested one-dimensional expectations:
//                      z2 = (q12/q11) z1 + w, w ~ N(0, q22 - q12^2/q11).
ExprIndex expr_expectation(ExprArena* arena, ExprIndex f, const char* var, ExprIndex q);
ExprIndex expr_expectation2(ExprArena* arena, ExprIndex f, const char* z1, const char* z2,
                            ExprIndex q11, ExprIndex q12, ExprIndex q22);

// Moments and cumulants. A sequence c_0, ..., c_n is the column vector of the
// coefficients of an exponential generating function sum_k c_k t^k / k!: the
// moments m_k = E[X^k] of M(t) = E[exp(t X)], the cumulants kappa_k of
// K(t) = log M(t). Results are expanded.
//   expr_egf_coeffs:           [f(0), f'(0), ..., f^(n)(0)] for f a function of
//                              var; INVALID_INDEX if a derivative has no rule.
//   expr_moments_to_cumulants: K = log M, with kappa_0 = log m_0 and
//                              kappa_n = (m_n - sum_{k<n} C(n-1,k-1) kappa_k m_{n-k}) / m_0.
//   expr_cumulants_to_moments: M = exp K, with m_0 = exp kappa_0 and
//                              m_n = sum_{k=1}^n C(n-1,k-1) kappa_k m_{n-k}.
//   expr_hermite:              the Wick power :x^n: for variance q (the Hermite
//                              polynomial q^(n/2) He_n(x/sqrt(q))), from
//                              :x^(n+1): = x :x^n: - n q :x^(n-1):.
ExprIndex expr_egf_coeffs(ExprArena* arena, ExprIndex f, const char* var, uint32_t n);
ExprIndex expr_moments_to_cumulants(ExprArena* arena, ExprIndex m);
ExprIndex expr_cumulants_to_moments(ExprArena* arena, ExprIndex kappa);
ExprIndex expr_hermite(ExprArena* arena, uint32_t n, ExprIndex x, ExprIndex q);

// Polynomials in the variables vars (a symbol or a vector of symbols).
//   expr_monomials:  column vector of the monomials of total degree <= n, by
//                    degree, then by falling powers of the first variable:
//                    1, x, y, x^2, x y, y^2, ...
//   expr_poly_coeffs: coefficients of e on a vector of monomials (expanded);
//                    INVALID_INDEX, with a message, if e has a term that is
//                    not a basis monomial times a factor free of vars.
//   expr_degree:     total degree of e in vars; -1 for 0, -2 if e is not a
//                    polynomial in vars.
ExprIndex expr_monomials(ExprArena* arena, ExprIndex vars, uint32_t n);
ExprIndex expr_poly_coeffs(ExprArena* arena, ExprIndex e, ExprIndex vars, ExprIndex basis);
long expr_degree(ExprArena* arena, ExprIndex e, ExprIndex vars);

// Generators of diffusions dX = A(X) dt + B(X) dW in the variables vars,
// given the drift A (a vector, or a scalar for one variable) and the
// diffusion matrix D = B B^T (a matrix, or a scalar), so that B itself, with
// its square roots, is never needed.
//   expr_generator:        L f = A . grad f + 1/2 tr(D hess f), expanded.
//   expr_generator_jumps:  lambda (E[f(var + J)] - f) for jumps J ~ N(mJ, qJ)
//                          in var at rate lambda, the jump part of L f.
//   expr_generator_matrix: the matrix G of L on expr_monomials(vars, n):
//                          column j holds the coefficients of L applied to
//                          monomial j, so E[p(X_t)] = H(x)^T exp(t G) p for p
//                          of degree <= n. INVALID_INDEX, with a message, when
//                          L takes a monomial out of degree <= n (the model is
//                          not polynomial).
//   expr_generator_series: sum_{k=0}^K t^k / k! L^k f, the short-time series
//                          of E[f(X_t) | X_0 = vars], expanded.
ExprIndex expr_generator(ExprArena* arena, ExprIndex f, ExprIndex vars, ExprIndex A, ExprIndex D);
ExprIndex expr_generator_jumps(ExprArena* arena, ExprIndex f, const char* var, ExprIndex lambda,
                               ExprIndex mJ, ExprIndex qJ);
ExprIndex expr_generator_matrix(ExprArena* arena, ExprIndex vars, ExprIndex A, ExprIndex D, uint32_t n);
ExprIndex expr_generator_series(ExprArena* arena, ExprIndex f, ExprIndex vars, ExprIndex A, ExprIndex D,
                                const char* t, uint32_t K);

// Substitute symbol -> number.
ExprIndex expr_substitute(ExprArena* arena, ExprIndex e, const char* symbol, const char* value_str);
// Replace symbols by expressions (like Mathematica's /.). expr_replace_all
// substitutes simultaneously, so values may mention the replaced symbols.
// The result is not simplified.
ExprIndex expr_replace(ExprArena* arena, ExprIndex e, const char* symbol, ExprIndex value);
ExprIndex expr_replace_all(ExprArena* arena, ExprIndex e, const char** symbols, const ExprIndex* values, size_t n);

// Solve a square linear system. eqs: one expression or a vector of
// expressions, each meaning "= 0"; vars: a symbol or a vector of symbols.
// Returns the solution vector (a scalar for one equation in one symbol), or
// INVALID_INDEX if the system is singular. Stops if an equation is not linear.
ExprIndex expr_solve_linear(ExprArena* arena, ExprIndex eqs, ExprIndex vars);

double expr_eval_numeric(const ExprArena* arena, ExprIndex e);
// Evaluate with symbols bound to doubles, like N[e /. {x -> 0.2}].
double expr_eval_numeric_vars(const ExprArena* arena, ExprIndex e,
                              const char** symbols, const double* values, size_t n);
// A root of e in var on [lo, hi], where e changes sign, by Brent's method;
// other symbols are bound as in expr_eval_numeric_vars. Like FindRoot.
// Returns NAN (with a message) when e does not change sign on the bracket.
double expr_nsolve(const ExprArena* arena, ExprIndex e, const char* var, double lo, double hi,
                   const char** symbols, const double* values, size_t n);

//-----------------------------------------------
// Printing
//-----------------------------------------------

void expr_print(const ExprArena* arena, ExprIndex idx);
void expr_fprint(FILE* f, const ExprArena* arena, ExprIndex idx);
// Infix notation; the returned string is heap-allocated. Caller must free it.
char* expr_to_string(const ExprArena* arena, ExprIndex idx);
// LaTeX as a formula is written by hand: x - \frac{y}{2} for (x + (-1/2 * y)).
// No math delimiters; heap-allocated, caller must free it.
char* expr_to_latex(const ExprArena* arena, ExprIndex idx);
void expr_print_tree(const ExprArena* arena, ExprIndex idx);
// Raw postfix dump of the whole stack, for debugging.
void expr_print_stack(const ExprArena* arena);

#ifdef __cplusplus
}
#endif

#endif // CYMCALC_H

#ifdef CYMCALC_IMPLEMENTATION

//-----------------------------------------------
// Internals
//-----------------------------------------------

static void cc_die(const char* msg) {
    fprintf(stderr, "cymcalc: %s\n", msg);
    exit(1);
}

static bool cc_has_sym(ExprType t) {
    return t == EXPR_SYMBOL || t == EXPR_DIFF || t == EXPR_INT || t == EXPR_GAUSS;
}

#define CC_CHUNK_MASK (CYMCALC_CHUNK_SIZE - 1)

static inline Expr* cc_node(const ExprArena* a, size_t i) {
    return &a->chunks[i >> CYMCALC_CHUNK_BITS][i & CC_CHUNK_MASK];
}

static inline mpq_ptr cc_numslot(const ExprArena* a, size_t k) {
    return a->nums.chunks[k >> CYMCALC_CHUNK_BITS][k & CC_CHUNK_MASK];
}

static inline char** cc_symslot(const ExprArena* a, size_t k) {
    return &a->syms.chunks[k >> CYMCALC_CHUNK_BITS][k & CC_CHUNK_MASK];
}

// Make sure the chunk holding element `next` exists. Only the small table of
// chunk pointers is ever reallocated; chunks themselves never move.
static void* cc_reserve(void* table, size_t* nchunks, size_t next, size_t ptr_size, size_t chunk_bytes) {
    if (next > UINT32_MAX) cc_die("arena too large");
    size_t need = (next >> CYMCALC_CHUNK_BITS) + 1;
    if (need <= *nchunks) return table;
    char* t = (char*)realloc(table, need * ptr_size);
    void* chunk = malloc(chunk_bytes);
    if (!t || !chunk) cc_die("out of memory");
    memcpy(t + *nchunks * ptr_size, &chunk, ptr_size);
    *nchunks = need;
    return t;
}

static uint32_t cc_new_num(ExprArena* a) {
    a->nums.chunks = (mpq_t**)cc_reserve(a->nums.chunks, &a->nums.nchunks, a->nums.used,
                                         sizeof(mpq_t*), CYMCALC_CHUNK_SIZE * sizeof(mpq_t));
    mpq_init(cc_numslot(a, a->nums.used));
    return (uint32_t)a->nums.used++;
}

static uint32_t cc_new_sym(ExprArena* a, const char* s) {
    a->syms.chunks = (char***)cc_reserve(a->syms.chunks, &a->syms.nchunks, a->syms.used,
                                         sizeof(char**), CYMCALC_CHUNK_SIZE * sizeof(char*));
    size_t n = strlen(s) + 1;
    char* copy = (char*)malloc(n);
    if (!copy) cc_die("out of memory");
    memcpy(copy, s, n);
    (*cc_symslot(a, a->syms.used)) = copy;
    return (uint32_t)a->syms.used++;
}

static ExprIndex cc_push_node(ExprArena* a, ExprType type, uint32_t ctx) {
    a->chunks = (Expr**)cc_reserve(a->chunks, &a->nchunks, a->used, sizeof(Expr*),
                                   CYMCALC_CHUNK_SIZE * sizeof(Expr));
    Expr* e = cc_node(a, a->used);
    e->type = type;
    e->ctx = ctx;
    return a->used++;
}

static ExprIndex cc_push_num_si(ExprArena* a, long n, unsigned long d) {
    uint32_t slot = cc_new_num(a);
    mpq_set_si(cc_numslot(a, slot), n, d);
    mpq_canonicalize(cc_numslot(a, slot));
    return cc_push_node(a, EXPR_NUMBER, slot);
}

static const mpq_t* cc_num(const ExprArena* a, ExprIndex i) {
    return (const mpq_t*)cc_numslot(a, cc_node(a, i)->ctx);
}

static const char* cc_sym(const ExprArena* a, ExprIndex i) {
    return (*cc_symslot(a, cc_node(a, i)->ctx));
}

static bool cc_is(const ExprArena* a, ExprIndex i, ExprType t) {
    return cc_node(a, i)->type == t;
}

// Is node i the number n?
static bool cc_is_num_si(const ExprArena* a, ExprIndex i, long n) {
    return cc_is(a, i, EXPR_NUMBER) && mpq_cmp_si(*cc_num(a, i), n, 1) == 0;
}

static bool cc_is_var(const ExprArena* a, ExprIndex i, const char* var) {
    return cc_is(a, i, EXPR_SYMBOL) && strcmp(cc_sym(a, i), var) == 0;
}

// Does the slice of i contain a node of type t (named `name`, if given)?
static bool cc_contains(const ExprArena* a, ExprIndex i, ExprType t, const char* name) {
    for (ExprIndex k = expr_start(a, i); k <= i; k++)
        if (cc_is(a, k, t) && (!name || strcmp(cc_sym(a, k), name) == 0)) return true;
    return false;
}

// Is the slice of i free of the symbol var? Occurrences bound by an
// expectation over var don't count; an indefinite integral over var does.
static bool cc_free_of(const ExprArena* a, ExprIndex i, const char* var) {
    ExprIndex s = expr_start(a, i);
    for (ExprIndex k = i;;) {
        const Expr* e = cc_node(a, k);
        bool named = cc_has_sym(e->type) && strcmp(cc_sym(a, k), var) == 0;
        if (named && (e->type == EXPR_SYMBOL || e->type == EXPR_INT)) return false;
        ExprIndex from = named && e->type == EXPR_GAUSS ? expr_start(a, k - 1) : k; // skip the body
        if (from == s) return true;
        k = from - 1;
    }
}

// Operand roots of node i, in order. Uses `buf` when it fits, else the heap;
// release with cc_kids_free.
#define CC_KIDS_INLINE 8
static ExprIndex* cc_kids(const ExprArena* a, ExprIndex i, uint32_t* n_out, ExprIndex* buf) {
    uint32_t n = expr_arity(a, i);
    ExprIndex* kids = buf;
    if (n > CC_KIDS_INLINE) {
        kids = (ExprIndex*)malloc(n * sizeof(ExprIndex));
        if (!kids) cc_die("out of memory");
    }
    ExprIndex c = i - 1;
    for (uint32_t k = n; k-- > 0;) {
        kids[k] = c;
        if (k > 0) c = expr_start(a, c) - 1;
    }
    *n_out = n;
    return kids;
}

static void cc_kids_free(ExprIndex* kids, ExprIndex* buf) {
    if (kids != buf) free(kids);
}

static void* cc_alloc(size_t n, size_t size) {
    void* p = malloc((n ? n : 1) * size);
    if (!p) cc_die("out of memory");
    return p;
}

#define CC_MAT_CTX(r, c) (((uint32_t)(r) << 16) | (uint32_t)(c))

static uint32_t cc_rows(const ExprArena* a, ExprIndex m) {
    return cc_node(a, m)->ctx >> 16;
}

static uint32_t cc_cols(const ExprArena* a, ExprIndex m) {
    return cc_node(a, m)->ctx & 0xFFFFu;
}

// A canonical multivector term: a blade, or a product ending in a blade.
static bool cc_is_mv_term(const ExprArena* a, ExprIndex t) {
    return cc_is(a, t, EXPR_BLADE) || (cc_is(a, t, EXPR_MUL) && cc_is(a, t - 1, EXPR_BLADE));
}

// Is the simplified expression i multivector-valued (does it carry blades)?
static bool cc_is_mv(const ExprArena* a, ExprIndex i) {
    if (cc_is_mv_term(a, i)) return true;
    if (!cc_is(a, i, EXPR_ADD)) return false;
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, i, &n, buf);
    bool found = false;
    for (uint32_t k = 0; k < n && !found; k++) found = cc_is_mv_term(a, kids[k]);
    cc_kids_free(kids, buf);
    return found;
}

static uint32_t cc_popcount(size_t x);

// Blade order: by grade, then by index list (e1 < e2 < e12 < e13 < e23 < e123).
static int cc_blade_cmp(uint32_t m1, uint32_t m2) {
    uint32_t g1 = cc_popcount(m1), g2 = cc_popcount(m2);
    if (g1 != g2) return g1 < g2 ? -1 : 1;
    while (m1 != m2) {
        uint32_t l1 = m1 & (~m1 + 1), l2 = m2 & (~m2 + 1);
        if (l1 != l2) return l1 < l2 ? -1 : 1;
        m1 ^= l1;
        m2 ^= l2;
    }
    return 0;
}

// Entries of a MATRIX node in row-major order; release with free().
static ExprIndex* cc_entries(const ExprArena* a, ExprIndex m) {
    uint32_t n = expr_arity(a, m);
    ExprIndex* e = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    ExprIndex c = m - 1;
    for (uint32_t k = n; k-- > 0;) {
        e[k] = c;
        if (k > 0) c = expr_start(a, c) - 1;
    }
    return e;
}

// Dies unless `n` complete expressions sit on top of the stack.
static void cc_require_operands(const ExprArena* a, uint32_t n, const char* who) {
    size_t top = a->used; // one past the next operand's root
    for (uint32_t k = 0; k < n; k++) {
        if (top == 0) {
            fprintf(stderr, "%s: expected %u operands on the stack\n", who, n);
            exit(1);
        }
        top = expr_start(a, top - 1);
    }
}

// Push an operator node whose operands are kids[0..n). Operands that already
// sit contiguously on top of the stack are used in place, otherwise they are
// copied to the top first.
static ExprIndex cc_push_op(ExprArena* a, ExprType t, uint32_t ctx, const ExprIndex* kids, uint32_t n) {
    bool in_place = true;
    size_t end = a->used; // one past where kids[k] must end
    for (uint32_t k = n; k-- > 0;) {
        if (end == 0 || kids[k] != end - 1) {
            in_place = false;
            break;
        }
        end = expr_start(a, kids[k]);
    }
    if (!in_place)
        for (uint32_t k = 0; k < n; k++) expr_copy(a, kids[k]);
    return cc_push_node(a, t, ctx);
}

static ExprIndex cc_push_op2(ExprArena* a, ExprType t, uint32_t ctx, ExprIndex x, ExprIndex y) {
    ExprIndex kids[2] = {x, y};
    return cc_push_op(a, t, ctx, kids, 2);
}

// Finish a public operation started at `mark`: the result must be a fresh,
// independent slice beginning exactly at `mark`.
static ExprIndex cc_finish(ExprArena* a, size_t mark, ExprIndex r) {
    if (r == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    if (r >= mark && expr_start(a, r) < mark) r = expr_copy(a, r);
    return expr_keep(a, mark, r);
}

//-----------------------------------------------
// Stack management
//-----------------------------------------------

void expr_arena_init(ExprArena* a) {
    memset(a, 0, sizeof(*a));
}

void expr_pop(ExprArena* a) {
    if (a->used == 0) return;
    const Expr* e = cc_node(a, a->used - 1);
    // Side pools grow in lock-step with the node stack, so the top node owns
    // the top slot.
    if (e->type == EXPR_NUMBER) {
        mpq_clear(cc_numslot(a, --a->nums.used));
    } else if (cc_has_sym(e->type)) {
        free((*cc_symslot(a, --a->syms.used)));
    }
    a->used--;
}

void expr_reset(ExprArena* a, size_t mark) {
    while (a->used > mark) expr_pop(a);
}

void expr_arena_clear(ExprArena* a) {
    expr_reset(a, 0);
}

void expr_arena_destroy(ExprArena* a) {
    expr_reset(a, 0);
    for (size_t k = 0; k < a->nchunks; k++) free(a->chunks[k]);
    for (size_t k = 0; k < a->nums.nchunks; k++) free(a->nums.chunks[k]);
    for (size_t k = 0; k < a->syms.nchunks; k++) free(a->syms.chunks[k]);
    free(a->chunks);
    free(a->nums.chunks);
    free(a->syms.chunks);
    memset(a, 0, sizeof(*a));
}

size_t expr_mark(const ExprArena* a) {
    return a->used;
}

ExprIndex expr_copy(ExprArena* a, ExprIndex root) {
    if (root == INVALID_INDEX) return INVALID_INDEX;
    ExprIndex s = expr_start(a, root);
    for (ExprIndex i = s; i <= root; i++) {
        Expr e = (*cc_node(a, i));
        if (e.type == EXPR_NUMBER) {
            uint32_t slot = cc_new_num(a);
            mpq_set(cc_numslot(a, slot), cc_numslot(a, e.ctx));
            e.ctx = slot;
        } else if (cc_has_sym(e.type)) {
            e.ctx = cc_new_sym(a, (*cc_symslot(a, e.ctx)));
        }
        cc_push_node(a, e.type, e.ctx);
    }
    return a->used - 1;
}

ExprIndex expr_keep(ExprArena* a, size_t mark, ExprIndex root) {
    if (root == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    if (root < mark) {
        // Result predates the mark: drop the scratch, then copy it to the top.
        expr_reset(a, mark);
        return expr_copy(a, root);
    }
    ExprIndex s = expr_start(a, root);
    if (s <= mark) {
        // Already in place; only scratch above the root has to go.
        expr_reset(a, root + 1);
        return root;
    }

    // Slide [s, root] down to `mark`. Number and symbol slots owned by nodes
    // above the mark form the tail of their pools, in node order, so we can
    // compact them by swapping as we go.
    size_t nbase = a->nums.used, sbase = a->syms.used;
    for (size_t i = mark; i < a->used; i++) {
        if (cc_node(a, i)->type == EXPR_NUMBER) nbase--;
        else if (cc_has_sym(cc_node(a, i)->type)) sbase--;
    }
    size_t dst = mark, nd = nbase, sd = sbase;
    for (ExprIndex i = s; i <= root; i++) {
        Expr e = (*cc_node(a, i));
        if (e.type == EXPR_NUMBER) {
            if (e.ctx != nd) mpq_swap(cc_numslot(a, nd), cc_numslot(a, e.ctx));
            e.ctx = (uint32_t)nd++;
        } else if (cc_has_sym(e.type)) {
            if (e.ctx != sd) {
                char* t = (*cc_symslot(a, sd));
                (*cc_symslot(a, sd)) = (*cc_symslot(a, e.ctx));
                (*cc_symslot(a, e.ctx)) = t;
            }
            e.ctx = (uint32_t)sd++;
        }
        (*cc_node(a, dst++)) = e;
    }
    while (a->nums.used > nd) mpq_clear(cc_numslot(a, --a->nums.used));
    while (a->syms.used > sd) free((*cc_symslot(a, --a->syms.used)));
    a->used = dst;
    return dst - 1;
}

//-----------------------------------------------
// Inspection
//-----------------------------------------------

Expr* expr_at(ExprArena* a, ExprIndex index) {
    if (index == INVALID_INDEX || index >= a->used) {
        fprintf(stderr, "error out of range expr index %zu\n", index);
        exit(1);
    }
    return cc_node(a, index);
}

ExprType expr_type(const ExprArena* a, ExprIndex idx) {
    return cc_node(a, idx)->type;
}

uint32_t expr_arity(const ExprArena* a, ExprIndex idx) {
    const Expr* e = cc_node(a, idx);
    switch (e->type) {
        case EXPR_NUMBER:
        case EXPR_SYMBOL:
        case EXPR_BLADE:  return 0;
        case EXPR_ADD:
        case EXPR_MUL:    return e->ctx;
        case EXPR_POW:    return 2;
        case EXPR_FUNC:
        case EXPR_DIFF:
        case EXPR_INT:    return 1;
        case EXPR_GAUSS:  return 2;
        case EXPR_MATRIX: return (e->ctx >> 16) * (e->ctx & 0xFFFFu);
    }
    return 0;
}

ExprIndex expr_start(const ExprArena* a, ExprIndex root) {
    // Walk backwards until every pending operand has been accounted for.
    size_t need = 1;
    ExprIndex i = root;
    for (;;) {
        need += expr_arity(a, i);
        need -= 1;
        if (need == 0) return i;
        if (i == 0) cc_die("malformed expression stack");
        i--;
    }
}

size_t expr_size(const ExprArena* a, ExprIndex idx) {
    return idx - expr_start(a, idx) + 1;
}

ExprIndex expr_child(const ExprArena* a, ExprIndex idx, uint32_t k) {
    uint32_t n = expr_arity(a, idx);
    if (k >= n) cc_die("expr_child: operand index out of range");
    ExprIndex c = idx - 1;
    for (uint32_t j = n - 1; j > k; j--) c = expr_start(a, c) - 1;
    return c;
}

mpq_t* expr_value(ExprArena* a, ExprIndex idx) {
    Expr* e = expr_at(a, idx);
    if (e->type != EXPR_NUMBER) cc_die("expr_value: not a number");
    return (mpq_t*)cc_numslot(a, e->ctx);
}

const char* expr_name(const ExprArena* a, ExprIndex idx) {
    if (!cc_has_sym(cc_node(a, idx)->type)) cc_die("expr_name: node has no name");
    return cc_sym(a, idx);
}

FuncType expr_ftype(const ExprArena* a, ExprIndex idx) {
    if (cc_node(a, idx)->type != EXPR_FUNC) cc_die("expr_ftype: not a function");
    return (FuncType)cc_node(a, idx)->ctx;
}

int expr_equal(const ExprArena* a, ExprIndex x, ExprIndex y) {
    if (x == y) return 1;
    if (x == INVALID_INDEX || y == INVALID_INDEX) return 0;

    // Postfix order plus arities determines the tree uniquely, so two
    // expressions are equal exactly when their slices match node by node.
    ExprIndex xs = expr_start(a, x), ys = expr_start(a, y);
    if (x - xs != y - ys) return 0;
    for (size_t k = 0; k <= x - xs; k++) {
        const Expr* p = cc_node(a, xs + k);
        const Expr* q = cc_node(a, ys + k);
        if (p->type != q->type) return 0;
        if (p->type == EXPR_NUMBER) {
            if (!mpq_equal(cc_numslot(a, p->ctx), cc_numslot(a, q->ctx))) return 0;
        } else if (cc_has_sym(p->type)) {
            if (strcmp((*cc_symslot(a, p->ctx)), (*cc_symslot(a, q->ctx))) != 0) return 0;
        } else if (p->ctx != q->ctx) {
            return 0;
        }
    }
    return 1;
}

//-----------------------------------------------
// Constructors
//-----------------------------------------------

ExprIndex expr_number(ExprArena* a, const char* num_str) {
    uint32_t slot = cc_new_num(a);
    if (mpq_set_str(cc_numslot(a, slot), num_str, 10) != 0) {
        fprintf(stderr, "Invalid rational string: %s\n", num_str);
        exit(1);
    }
    mpq_canonicalize(cc_numslot(a, slot));
    return cc_push_node(a, EXPR_NUMBER, slot);
}

ExprIndex expr_number_mpq(ExprArena* a, const mpq_t value) {
    uint32_t slot = cc_new_num(a);
    mpq_set(cc_numslot(a, slot), value);
    return cc_push_node(a, EXPR_NUMBER, slot);
}

ExprIndex expr_pi(ExprArena* a) {
    return expr_symbol(a, "pi");
}

ExprIndex expr_symbol(ExprArena* a, const char* name) {
    return cc_push_node(a, EXPR_SYMBOL, cc_new_sym(a, name));
}

ExprIndex expr_add(ExprArena* a, uint32_t arity) {
    cc_require_operands(a, arity, "expr_add");
    return cc_push_node(a, EXPR_ADD, arity);
}

ExprIndex expr_mul(ExprArena* a, uint32_t arity) {
    cc_require_operands(a, arity, "expr_mul");
    return cc_push_node(a, EXPR_MUL, arity);
}

ExprIndex expr_pow(ExprArena* a) {
    cc_require_operands(a, 2, "expr_pow");
    return cc_push_node(a, EXPR_POW, 0);
}

ExprIndex expr_func(ExprArena* a, FuncType f) {
    switch (f) {
        case FUNC_SIN:
        case FUNC_COS:
        case FUNC_EXP:
        case FUNC_LOG:
        case FUNC_TANH:
        case FUNC_ERF:
        case FUNC_ASIN:
        case FUNC_ACOS:
        case FUNC_RELU:
        case FUNC_STEP:
        case FUNC_DELTA: break;
        default:
            fprintf(stderr, "Unknown function type: %d\n", (int)f);
            exit(1);
    }
    cc_require_operands(a, 1, "expr_func");
    return cc_push_node(a, EXPR_FUNC, (uint32_t)f);
}

ExprIndex expr_div(ExprArena* a) {
    cc_require_operands(a, 2, "expr_div");
    cc_push_num_si(a, -1, 1);
    cc_push_node(a, EXPR_POW, 0);
    return cc_push_node(a, EXPR_MUL, 2);
}

ExprIndex expr_neg(ExprArena* a) {
    cc_require_operands(a, 1, "expr_neg");
    cc_push_num_si(a, -1, 1);
    return cc_push_node(a, EXPR_MUL, 2);
}

ExprIndex expr_sub(ExprArena* a) {
    cc_require_operands(a, 2, "expr_sub");
    cc_push_num_si(a, -1, 1);
    cc_push_node(a, EXPR_MUL, 2);
    return cc_push_node(a, EXPR_ADD, 2);
}

ExprIndex expr_diff(ExprArena* a, const char* var) {
    cc_require_operands(a, 1, "expr_diff");
    return cc_push_node(a, EXPR_DIFF, cc_new_sym(a, var));
}

ExprIndex expr_int(ExprArena* a, const char* var) {
    cc_require_operands(a, 1, "expr_int");
    return cc_push_node(a, EXPR_INT, cc_new_sym(a, var));
}

ExprIndex expr_gauss(ExprArena* a, const char* var) {
    cc_require_operands(a, 2, "expr_gauss");
    return cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, var));
}

//-----------------------------------------------
// Printing
//-----------------------------------------------

typedef struct {
    char* data;
    size_t len;
    size_t cap;
} CcStr;

static void cc_str_put(CcStr* s, const char* t) {
    size_t n = strlen(t);
    if (s->len + n + 1 > s->cap) {
        size_t cap = s->cap ? s->cap : 64;
        while (s->len + n + 1 > cap) cap *= 2;
        char* data = (char*)realloc(s->data, cap);
        if (!data) cc_die("out of memory");
        s->data = data;
        s->cap = cap;
    }
    memcpy(s->data + s->len, t, n + 1);
    s->len += n;
}

static void cc_str_mpq(CcStr* s, const mpq_t q) {
    char* t = mpq_get_str(NULL, 10, q);
    cc_str_put(s, t);
    void (*gmp_free)(void*, size_t);
    mp_get_memory_functions(NULL, NULL, &gmp_free);
    gmp_free(t, strlen(t) + 1);
}

static const char* func_type_name(FuncType f) {
    switch (f) {
        case FUNC_SIN: return "sin";
        case FUNC_COS: return "cos";
        case FUNC_EXP: return "exp";
        case FUNC_LOG: return "log";
        case FUNC_TANH: return "tanh";
        case FUNC_ERF: return "erf";
        case FUNC_ASIN: return "asin";
        case FUNC_ACOS: return "acos";
        case FUNC_RELU: return "relu";
        case FUNC_STEP: return "step";
        case FUNC_DELTA: return "delta";
        default:       return "unknown_func";
    }
}

static void cc_write(const ExprArena* a, ExprIndex i, CcStr* s) {
    const Expr* e = cc_node(a, i);
    switch (e->type) {
        case EXPR_NUMBER:
            cc_str_mpq(s, cc_numslot(a, e->ctx));
            break;
        case EXPR_SYMBOL:
            cc_str_put(s, (*cc_symslot(a, e->ctx)));
            break;
        case EXPR_ADD:
        case EXPR_MUL: {
            if (e->ctx == 0) { // empty sum / product
                cc_str_put(s, e->type == EXPR_ADD ? "0" : "1");
                break;
            }
            const char* op = e->type == EXPR_ADD ? " + " : " * ";
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            cc_str_put(s, "(");
            for (uint32_t k = 0; k < n; k++) {
                if (k) cc_str_put(s, op);
                cc_write(a, kids[k], s);
            }
            cc_str_put(s, ")");
            cc_kids_free(kids, buf);
            break;
        }
        case EXPR_POW: {
            ExprIndex exponent = i - 1;
            ExprIndex base = expr_start(a, exponent) - 1;
            cc_str_put(s, "(");
            cc_write(a, base, s);
            cc_str_put(s, " ^ ");
            cc_write(a, exponent, s);
            cc_str_put(s, ")");
            break;
        }
        case EXPR_FUNC:
            cc_str_put(s, func_type_name((FuncType)e->ctx));
            cc_str_put(s, "(");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")");
            break;
        case EXPR_DIFF:
            cc_str_put(s, "d/d");
            cc_str_put(s, (*cc_symslot(a, e->ctx)));
            cc_str_put(s, "(");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")");
            break;
        case EXPR_INT:
            cc_str_put(s, "∫(");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")d");
            cc_str_put(s, (*cc_symslot(a, e->ctx)));
            break;
        case EXPR_GAUSS: // E[z ~ N(0, q)](f)
            cc_str_put(s, "E[");
            cc_str_put(s, (*cc_symslot(a, e->ctx)));
            cc_str_put(s, " ~ N(0, ");
            cc_write(a, expr_start(a, i - 1) - 1, s);
            cc_str_put(s, ")](");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")");
            break;
        case EXPR_BLADE: { // e12, or e1_10 when an index is outside 0..9
            int first = a->ga_dim ? a->ga_first : 1;
            bool digits = true;
            for (uint32_t k = 0; k < 32; k++)
                if (((e->ctx >> k) & 1) && (first + (int)k < 0 || first + (int)k > 9)) digits = false;
            cc_str_put(s, "e");
            bool sep = false;
            for (uint32_t k = 0; k < 32; k++) {
                if (!((e->ctx >> k) & 1)) continue;
                char buf[16];
                snprintf(buf, sizeof(buf), "%s%d", (sep && !digits) ? "_" : "", first + (int)k);
                cc_str_put(s, buf);
                sep = true;
            }
            break;
        }
        case EXPR_MATRIX: { // [a, b; c, d]
            ExprIndex* ent = cc_entries(a, i);
            uint32_t r = cc_rows(a, i), c = cc_cols(a, i);
            cc_str_put(s, "[");
            for (uint32_t row = 0; row < r; row++) {
                if (row) cc_str_put(s, "; ");
                for (uint32_t col = 0; col < c; col++) {
                    if (col) cc_str_put(s, ", ");
                    cc_write(a, ent[row * c + col], s);
                }
            }
            cc_str_put(s, "]");
            free(ent);
            break;
        }
        default: {
            char buf[32];
            snprintf(buf, sizeof(buf), "<expr_type_%d>", (int)e->type);
            cc_str_put(s, buf);
        }
    }
}

char* expr_to_string(const ExprArena* a, ExprIndex idx) {
    CcStr s = {NULL, 0, 0};
    cc_str_put(&s, "");
    if (idx == INVALID_INDEX || idx >= a->used) cc_str_put(&s, "<null>");
    else cc_write(a, idx, &s);
    return s.data;
}

void expr_fprint(FILE* f, const ExprArena* a, ExprIndex idx) {
    char* s = expr_to_string(a, idx);
    fputs(s, f);
    free(s);
}

void expr_print(const ExprArena* a, ExprIndex idx) {
    expr_fprint(stdout, a, idx);
}

static void cc_label(const ExprArena* a, ExprIndex i, char* buf, size_t n) {
    const Expr* e = cc_node(a, i);
    switch (e->type) {
        case EXPR_NUMBER: gmp_snprintf(buf, n, "NUMBER: %Qd", cc_numslot(a, e->ctx)); break;
        case EXPR_SYMBOL: snprintf(buf, n, "SYMBOL: %s", (*cc_symslot(a, e->ctx))); break;
        case EXPR_ADD:    snprintf(buf, n, "ADD/%u", e->ctx); break;
        case EXPR_MUL:    snprintf(buf, n, "MUL/%u", e->ctx); break;
        case EXPR_POW:    snprintf(buf, n, "POW"); break;
        case EXPR_FUNC:   snprintf(buf, n, "FUNC: %s", func_type_name((FuncType)e->ctx)); break;
        case EXPR_DIFF:   snprintf(buf, n, "DIFF w.r.t. %s", (*cc_symslot(a, e->ctx))); break;
        case EXPR_MATRIX: snprintf(buf, n, "MATRIX %ux%u", e->ctx >> 16, e->ctx & 0xFFFFu); break;
        case EXPR_BLADE:  snprintf(buf, n, "BLADE mask 0x%x", e->ctx); break;
        case EXPR_INT:    snprintf(buf, n, "INTEGRAL w.r.t. %s", (*cc_symslot(a, e->ctx))); break;
        case EXPR_GAUSS:  snprintf(buf, n, "EXPECTATION over %s ~ N(0, q)", (*cc_symslot(a, e->ctx))); break;
        default:          snprintf(buf, n, "???"); break;
    }
}

static void cc_print_tree(const ExprArena* a, ExprIndex i, int indent, const char* prefix) {
    char label[256];
    cc_label(a, i, label, sizeof(label));
    printf("%*s%s%s\n", indent, "", prefix, label);

    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, i, &n, buf);
    for (uint32_t k = 0; k < n; k++)
        cc_print_tree(a, kids[k], indent + 4, k + 1 == n ? "└── " : "├── ");
    cc_kids_free(kids, buf);
}

void expr_print_tree(const ExprArena* a, ExprIndex idx) {
    if (idx == INVALID_INDEX || idx >= a->used) {
        printf("(NULL)\n");
        return;
    }
    cc_print_tree(a, idx, 0, "");
}

void expr_print_stack(const ExprArena* a) {
    char label[256];
    for (size_t i = 0; i < a->used; i++) {
        cc_label(a, i, label, sizeof(label));
        printf("%4zu: %s\n", i, label);
    }
}

//-----------------------------------------------
// Substitution and numeric evaluation
//-----------------------------------------------

static ExprIndex cc_replace(ExprArena* a, ExprIndex root, const char** names, const ExprIndex* values, size_t n);

ExprIndex expr_substitute(ExprArena* a, ExprIndex root, const char* symbol, const char* value_str) {
    if (root == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex v = expr_number(a, value_str);
    return cc_finish(a, mark, cc_replace(a, root, &symbol, &v, 1));
}

// For the slice [s, root]: table[i - s] = g when node i is the first node of
// the body of the expectation g, else INVALID_INDEX. NULL when the slice has no
// expectations. Lets a forward pass over the slice step into binders.
static ExprIndex* cc_binder_table(const ExprArena* a, ExprIndex s, ExprIndex root) {
    ExprIndex* t = NULL;
    for (ExprIndex g = s; g <= root; g++) {
        if (cc_node(a, g)->type != EXPR_GAUSS) continue;
        if (!t) {
            t = (ExprIndex*)cc_alloc(root - s + 1, sizeof(ExprIndex));
            for (ExprIndex k = 0; k <= root - s; k++) t[k] = INVALID_INDEX;
        }
        t[expr_start(a, g - 1) - s] = g;
    }
    return t;
}

static double cc_eval_numeric(const ExprArena* a, ExprIndex root, const char** names,
                              const double* bound, size_t nbound);
static double cc_eval_gauss(const ExprArena* a, ExprIndex g, double q, const char** names,
                            const double* bound, size_t nbound);

// Push a copy of root with symbols replaced by expressions, or INVALID_INDEX
// (stack unchanged) when a replaced symbol is bound by a derivative or integral.
// Inside an expectation over z the bound z is left alone; a value that would be
// captured by that z is refused.
static ExprIndex cc_replace(ExprArena* a, ExprIndex root, const char** names, const ExprIndex* values, size_t n) {
    size_t mark = expr_mark(a);
    ExprIndex s = expr_start(a, root);
    ExprIndex* binders = cc_binder_table(a, s, root);
    for (ExprIndex i = s; i <= root; i++) {
        if (binders && binders[i - s] != INVALID_INDEX) {
            ExprIndex g = binders[i - s];
            const char* z = cc_sym(a, g);
            const char** inner = (const char**)cc_alloc(n, sizeof(const char*));
            ExprIndex* vals = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
            size_t m = 0;
            bool captured = false;
            for (size_t k = 0; k < n; k++) {
                if (strcmp(names[k], z) == 0) continue;
                if (!cc_free_of(a, values[k], z) && !cc_free_of(a, g - 1, names[k])) captured = true;
                inner[m] = names[k];
                vals[m++] = values[k];
            }
            ExprIndex body = INVALID_INDEX;
            if (captured)
                fprintf(stderr, "Cannot replace into an expectation over %s: the value mentions %s; "
                                "rename the bound variable first.\n", z, z);
            else
                body = m ? cc_replace(a, g - 1, inner, vals, m) : expr_copy(a, g - 1);
            free(inner);
            free(vals);
            if (body == INVALID_INDEX) {
                free(binders);
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z));
            i = g;
            continue;
        }
        Expr e = *cc_node(a, i);
        size_t k = n;
        if (e.type == EXPR_SYMBOL || e.type == EXPR_DIFF || e.type == EXPR_INT)
            for (k = 0; k < n && strcmp(names[k], cc_sym(a, i)) != 0; k++) {}
        if (k < n && e.type == EXPR_SYMBOL) {
            expr_copy(a, values[k]);
        } else if (k < n) {
            fprintf(stderr, "Cannot replace %s inside an unevaluated %s over %s; simplify first.\n",
                    names[k], e.type == EXPR_DIFF ? "derivative" : "integral", names[k]);
            free(binders);
            expr_reset(a, mark);
            return INVALID_INDEX;
        } else {
            if (e.type == EXPR_NUMBER) {
                uint32_t slot = cc_new_num(a);
                mpq_set(cc_numslot(a, slot), cc_numslot(a, e.ctx));
                e.ctx = slot;
            } else if (cc_has_sym(e.type)) {
                e.ctx = cc_new_sym(a, cc_sym(a, i));
            }
            cc_push_node(a, e.type, e.ctx);
        }
    }
    free(binders);
    return a->used - 1;
}

ExprIndex expr_replace_all(ExprArena* a, ExprIndex e, const char** symbols, const ExprIndex* values, size_t n) {
    if (e == INVALID_INDEX) return INVALID_INDEX;
    for (size_t k = 0; k < n; k++)
        if (values[k] == INVALID_INDEX) return INVALID_INDEX;
    return cc_replace(a, e, symbols, values, n);
}

ExprIndex expr_replace(ExprArena* a, ExprIndex e, const char* symbol, ExprIndex value) {
    return expr_replace_all(a, e, &symbol, &value, 1);
}

double expr_eval_numeric(const ExprArena* a, ExprIndex root) {
    return cc_eval_numeric(a, root, NULL, NULL, 0);
}

double expr_eval_numeric_vars(const ExprArena* a, ExprIndex root, const char** names,
                              const double* values, size_t n) {
    return cc_eval_numeric(a, root, names, values, n);
}

static double cc_eval_rpn(const ExprArena* a, ExprIndex s, ExprIndex root, const ExprIndex* binders,
                          const char** names, const double* bound, size_t nbound);

static double cc_eval_numeric(const ExprArena* a, ExprIndex root, const char** names,
                              const double* bound, size_t nbound) {
    if (root == INVALID_INDEX || root >= a->used) {
        fprintf(stderr, "expr_eval_numeric called with NULL expression.\n");
        exit(1);
    }
    ExprIndex s = expr_start(a, root);
    ExprIndex* binders = cc_binder_table(a, s, root);
    double r = cc_eval_rpn(a, s, root, binders, names, bound, nbound);
    free(binders);
    return r;
}

// Classic RPN evaluation of the slice [s, root] with a value stack. An
// expectation's body is integrated as a unit: by the time the pass reaches it,
// the variance is on top of the value stack.
static double cc_eval_rpn(const ExprArena* a, ExprIndex s, ExprIndex root, const ExprIndex* binders,
                          const char** names, const double* bound, size_t nbound) {
    double small[64]; // integrands are evaluated many times: skip the heap for small ones
    double* vals = root - s < 64 ? small : (double*)cc_alloc(root - s + 1, sizeof(double));
    size_t top = 0;

    for (ExprIndex i = s; i <= root; i++) {
        if (binders && binders[i - s] != INVALID_INDEX) {
            ExprIndex g = binders[i - s];
            vals[top - 1] = cc_eval_gauss(a, g, vals[top - 1], names, bound, nbound);
            i = g;
            continue;
        }
        const Expr* e = cc_node(a, i);
        switch (e->type) {
            case EXPR_NUMBER:
                vals[top++] = mpq_get_d(cc_numslot(a, e->ctx));
                break;
            case EXPR_SYMBOL: {
                const char* name = *cc_symslot(a, e->ctx);
                size_t k = 0;
                while (k < nbound && strcmp(names[k], name) != 0) k++;
                if (k == nbound && strcmp(name, "pi") == 0) {
                    vals[top++] = 3.14159265358979323846;
                    break;
                }
                if (k == nbound) {
                    fprintf(stderr, "Cannot evaluate expression with free symbol: %s\n", name);
                    exit(1);
                }
                vals[top++] = bound[k];
                break;
            }
            case EXPR_ADD:
            case EXPR_MUL: {
                uint32_t n = e->ctx;
                double acc = e->type == EXPR_ADD ? 0.0 : 1.0;
                if (n > 0) {
                    acc = vals[top - n];
                    for (uint32_t k = 1; k < n; k++) {
                        if (e->type == EXPR_ADD) acc += vals[top - n + k];
                        else acc *= vals[top - n + k];
                    }
                }
                top -= n;
                vals[top++] = acc;
                break;
            }
            case EXPR_POW: {
                double exponent = vals[--top];
                double base = vals[--top];
                vals[top++] = pow(base, exponent);
                break;
            }
            case EXPR_FUNC: {
                double x = vals[top - 1];
                switch ((FuncType)e->ctx) {
                    case FUNC_SIN: x = sin(x); break;
                    case FUNC_COS: x = cos(x); break;
                    case FUNC_EXP: x = exp(x); break;
                    case FUNC_LOG: x = log(x); break;
                    case FUNC_TANH: x = tanh(x); break;
                    case FUNC_ERF: x = erf(x); break;
                    case FUNC_ASIN: x = asin(x); break;
                    case FUNC_ACOS: x = acos(x); break;
                    case FUNC_RELU: x = x > 0 ? x : 0; break;
                    case FUNC_STEP: x = x > 0 ? 1 : (x < 0 ? 0 : 0.5); break;
                    case FUNC_DELTA: x = x == 0 ? INFINITY : 0.0; break;
                    default:
                        fprintf(stderr, "Unknown function in expr_eval_numeric.\n");
                        exit(1);
                }
                vals[top - 1] = x;
                break;
            }
            case EXPR_MATRIX:
                fprintf(stderr, "expr_eval_numeric: expression is a matrix; use expr_eval_numeric_matrix.\n");
                exit(1);
            case EXPR_BLADE:
                fprintf(stderr, "expr_eval_numeric: expression is a multivector; use expr_ga_component.\n");
                exit(1);
            case EXPR_DIFF:
            case EXPR_INT:
                fprintf(stderr, "Cannot numerically evaluate an unevaluated %s; simplify first.\n",
                        e->type == EXPR_DIFF ? "derivative" : "integral");
                exit(1);
            default:
                fprintf(stderr, "Unknown expression type in expr_eval_numeric.\n");
                exit(1);
        }
    }
    double result = vals[0];
    if (vals != small) free(vals);
    return result;
}

// Gauss-Kronrod 7/15 nodes and weights (QUADPACK).
static const double cc_gk_x[8] = {
    0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
    0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
    0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
    0.207784955007898467600689403773245, 0.0};
static const double cc_gk_wk[8] = {
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
static const double cc_gk_wg[4] = {
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

typedef struct {
    const ExprArena* a;
    ExprIndex body, start; // the body's slice
    ExprIndex* binders;    // its binder table
    const char** names;    // names[0] is the integration variable
    double* vals;
    size_t n;
    double sd; // standard deviation
} CcQuad;

// The Gaussian integral over z = sd * t, t >= 0 folded with t <= 0, mapped
// to s in [0, 1) by t = s / (1 - s).
static double cc_quad_f(CcQuad* c, double s) {
    double t = s / (1.0 - s);
    double w = exp(-0.5 * t * t) * 0.398942280401432677939946059934 / ((1.0 - s) * (1.0 - s));
    if (w == 0.0) return 0.0;
    c->vals[0] = c->sd * t;
    double fp = cc_eval_rpn(c->a, c->start, c->body, c->binders, c->names, c->vals, c->n);
    c->vals[0] = -c->sd * t;
    double fm = cc_eval_rpn(c->a, c->start, c->body, c->binders, c->names, c->vals, c->n);
    return w * (fp + fm);
}

static double cc_gk15(CcQuad* c, double l, double r, double* err) {
    double mid = 0.5 * (l + r), h = 0.5 * (r - l);
    double fc = cc_quad_f(c, mid);
    double k = fc * cc_gk_wk[7], g = fc * cc_gk_wg[3];
    for (int j = 0; j < 7; j++) {
        double x = h * cc_gk_x[j];
        double f = cc_quad_f(c, mid - x) + cc_quad_f(c, mid + x);
        k += cc_gk_wk[j] * f;
        if (j % 2 == 1) g += cc_gk_wg[j / 2] * f;
    }
    *err = fabs((k - g) * h);
    return k * h;
}

// Points s in (0, 1) where a relu or step in the body (outside nested
// expectations) has its kink, when the argument is linear in the variable.
// A kink just inside an interval, before its first node, is invisible to any
// error estimate, so the quadrature starts with breakpoints at the kinks.
static int cc_quad_kinks(CcQuad* c, double* cuts, int max) {
    const ExprArena* a = c->a;
    int n = 0;
    ExprIndex s = expr_start(a, c->body);
    for (ExprIndex k = c->body;;) {
        const Expr* e = cc_node(a, k);
        ExprIndex from = e->type == EXPR_GAUSS ? expr_start(a, k - 1) : k; // skip nested bodies
        if (e->type == EXPR_FUNC && (e->ctx == FUNC_RELU || e->ctx == FUNC_STEP) && n < max) {
            double f[3];
            for (int j = 0; j < 3; j++) {
                c->vals[0] = j - 1.0;
                f[j] = cc_eval_numeric(a, k - 1, c->names, c->vals, c->n);
            }
            double slope = 0.5 * (f[2] - f[0]);
            double size = fabs(f[0]) + fabs(f[1]) + fabs(f[2]);
            if (slope != 0.0 && fabs(f[2] - 2.0 * f[1] + f[0]) <= 1e-12 * size) {
                double t = fabs(f[1] / slope) / c->sd;
                if (t > 0.0 && isfinite(t)) cuts[n++] = t / (1.0 + t);
            }
        }
        if (from == s) break;
        k = from - 1;
    }
    return n;
}

static int cc_cmp_double(const void* x, const void* y) {
    double u = *(const double*)x, v = *(const double*)y;
    return (u > v) - (u < v);
}

// Globally adaptive: bisect the piece with the largest error estimate. A
// piece's value is the Kronrod sum over its two halves, and its error bounds
// both the Gauss-Kronrod estimates of the halves and the change from the
// whole-piece rule, so a kink that both rules happen to agree on in one
// interval still shows.
typedef struct {
    double l, r;   // the piece
    double kl, kr; // Kronrod values on its halves
    double err;
} CcQuadPiece;

static void cc_quad_piece(CcQuad* c, double l, double r, double whole, CcQuadPiece* p) {
    double el, er, m = 0.5 * (l + r);
    p->l = l;
    p->r = r;
    p->kl = cc_gk15(c, l, m, &el);
    p->kr = cc_gk15(c, m, r, &er);
    p->err = fmax(fabs(whole - p->kl - p->kr), el + er);
}

#define CC_QUAD_LIMIT 400
#define CC_QUAD_KINKS 32
static double cc_quad(CcQuad* c) {
    double cuts[CC_QUAD_KINKS + 5] = {0.0, 0.25, 0.5, 0.75, 1.0};
    int ncut = 5 + cc_quad_kinks(c, cuts + 5, CC_QUAD_KINKS);
    qsort(cuts, (size_t)ncut, sizeof(double), cc_cmp_double);
    CcQuadPiece* ps = (CcQuadPiece*)cc_alloc(CC_QUAD_LIMIT, sizeof(CcQuadPiece));
    int n = 0;
    for (int k = 0; k + 1 < ncut; k++) {
        double l = cuts[k], r = cuts[k + 1], e;
        if (r - l < 1e-12) continue;
        cc_quad_piece(c, l, r, cc_gk15(c, l, r, &e), &ps[n++]);
    }
    double total;
    for (;;) {
        double etot = 0.0;
        int worst = 0;
        total = 0.0;
        for (int k = 0; k < n; k++) {
            total += ps[k].kl + ps[k].kr;
            etot += ps[k].err;
            if (ps[k].err > ps[worst].err) worst = k;
        }
        if (!(etot > fmax(1e-14, 1e-12 * fabs(total))) || n == CC_QUAD_LIMIT) break;
        CcQuadPiece w = ps[worst];
        double m = 0.5 * (w.l + w.r);
        if (!(m > w.l && m < w.r) || w.r - w.l < 1e-13) { // too small to split: accept it
            ps[worst].err = 0.0;
            continue;
        }
        cc_quad_piece(c, w.l, m, w.kl, &ps[worst]);
        cc_quad_piece(c, m, w.r, w.kr, &ps[n++]);
    }
    free(ps);
    return total;
}

static double cc_eval_gauss(const ExprArena* a, ExprIndex g, double q, const char** names,
                            const double* bound, size_t nbound) {
    if (!(q >= 0.0)) return NAN;
    for (ExprIndex k = expr_start(a, g - 1); k < g; k++) {
        if (cc_node(a, k)->type == EXPR_FUNC && cc_node(a, k)->ctx == FUNC_DELTA && !cc_free_of(a, k - 1, cc_sym(a, g))) {
            fprintf(stderr, "Cannot integrate a delta over %s by quadrature: its argument must be linear in %s "
                            "for the closed form.\n", cc_sym(a, g), cc_sym(a, g));
            return NAN;
        }
    }
    CcQuad c;
    c.a = a;
    c.body = g - 1;
    c.start = expr_start(a, c.body);
    c.binders = cc_binder_table(a, c.start, c.body);
    c.n = nbound + 1;
    c.names = (const char**)cc_alloc(c.n, sizeof(const char*));
    c.vals = (double*)cc_alloc(c.n, sizeof(double));
    c.names[0] = cc_sym(a, g); // shadows outer bindings of the same name
    for (size_t k = 0; k < nbound; k++) {
        c.names[k + 1] = names[k];
        c.vals[k + 1] = bound[k];
    }
    c.sd = sqrt(q);
    double r;
    if (q == 0.0) {
        c.vals[0] = 0.0;
        r = cc_eval_numeric(a, c.body, c.names, c.vals, c.n);
    } else {
        r = cc_quad(&c);
    }
    free(c.names);
    free(c.vals);
    free(c.binders);
    return r;
}

// Brent's method.
double expr_nsolve(const ExprArena* a, ExprIndex e, const char* var, double lo, double hi,
                   const char** symbols, const double* values, size_t n) {
    const char** names = (const char**)cc_alloc(n + 1, sizeof(const char*));
    double* vals = (double*)cc_alloc(n + 1, sizeof(double));
    names[0] = var;
    for (size_t k = 0; k < n; k++) {
        names[k + 1] = symbols[k];
        vals[k + 1] = values[k];
    }
#define CC_F(x) (vals[0] = (x), cc_eval_numeric(a, e, names, vals, n + 1))
    double xa = lo, xb = hi, xc, d, m, fa = CC_F(xa), fb = CC_F(xb), fc;
    double root = NAN;
    if ((fa > 0 && fb > 0) || (fa < 0 && fb < 0) || isnan(fa) || isnan(fb)) {
        fprintf(stderr, "expr_nsolve: no sign change of the expression in %s on [%g, %g]\n", var, lo, hi);
        goto done;
    }
    xc = xb;
    fc = fb;
    d = m = xb - xa;
    for (int it = 0; it < 200; it++) {
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
            xc = xa;
            fc = fa;
            d = m = xb - xa;
        }
        if (fabs(fc) < fabs(fb)) {
            xa = xb; xb = xc; xc = xa;
            fa = fb; fb = fc; fc = fa;
        }
        double tol = 2.0 * DBL_EPSILON * fabs(xb) + 1e-300;
        double xm = 0.5 * (xc - xb);
        if (fabs(xm) <= tol || fb == 0.0) {
            root = xb;
            goto done;
        }
        if (fabs(m) >= tol && fabs(fa) > fabs(fb)) {
            double p, q, r, t = fb / fa;
            if (xa == xc) {
                p = 2.0 * xm * t;
                q = 1.0 - t;
            } else {
                q = fa / fc;
                r = fb / fc;
                p = t * (2.0 * xm * q * (q - r) - (xb - xa) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (t - 1.0);
            }
            if (p > 0) q = -q;
            p = fabs(p);
            double min1 = 3.0 * xm * q - fabs(tol * q), min2 = fabs(m * q);
            if (2.0 * p < (min1 < min2 ? min1 : min2)) {
                m = d;
                d = p / q;
            } else {
                d = xm;
                m = d;
            }
        } else {
            d = xm;
            m = d;
        }
        xa = xb;
        fa = fb;
        xb += fabs(d) > tol ? d : (xm >= 0 ? tol : -tol);
        fb = CC_F(xb);
    }
    root = xb;
done:
#undef CC_F
    free(names);
    free(vals);
    return root;
}

//-----------------------------------------------
// Differentiation
//-----------------------------------------------
// Each cc_* routine below pushes exactly its result on top of the stack, or
// returns INVALID_INDEX with the stack restored.

static ExprIndex cc_diff(ExprArena* a, ExprIndex i, const char* var) {
    size_t mark = expr_mark(a);
    Expr e = (*cc_node(a, i));

    switch (e.type) {
        case EXPR_NUMBER:
        case EXPR_BLADE:
            return cc_push_num_si(a, 0, 1);

        case EXPR_SYMBOL:
            return cc_push_num_si(a, cc_is_var(a, i, var) ? 1 : 0, 1);

        case EXPR_ADD: {
            // (f + g + ...)' = f' + g' + ...
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            for (uint32_t k = 0; k < n; k++) {
                if (cc_diff(a, kids[k], var) == INVALID_INDEX) {
                    cc_kids_free(kids, buf);
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
            }
            cc_kids_free(kids, buf);
            return cc_push_node(a, EXPR_ADD, n);
        }

        case EXPR_MUL: {
            // (f * g * ...)' = f' * g * ... + f * g' * ... + ...
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            for (uint32_t k = 0; k < n; k++) {
                for (uint32_t j = 0; j < n; j++) {
                    if (j != k) {
                        expr_copy(a, kids[j]);
                    } else if (cc_diff(a, kids[j], var) == INVALID_INDEX) {
                        cc_kids_free(kids, buf);
                        expr_reset(a, mark);
                        return INVALID_INDEX;
                    }
                }
                cc_push_node(a, EXPR_MUL, n);
            }
            cc_kids_free(kids, buf);
            return cc_push_node(a, EXPR_ADD, n);
        }

        case EXPR_POW: {
            ExprIndex exponent = i - 1;
            ExprIndex base = expr_start(a, exponent) - 1;
            if (cc_is(a, exponent, EXPR_NUMBER) && cc_is_var(a, base, var)) {
                // d/dx x^n = n * x^(n-1)
                expr_number_mpq(a, *cc_num(a, exponent));
                expr_copy(a, base);
                ExprIndex nm1 = expr_number_mpq(a, *cc_num(a, exponent));
                mpq_t one;
                mpq_init(one);
                mpq_set_ui(one, 1, 1);
                mpq_sub(cc_numslot(a, cc_node(a, nm1)->ctx), cc_numslot(a, cc_node(a, nm1)->ctx), one);
                mpq_clear(one);
                cc_push_node(a, EXPR_POW, 0);
                return cc_push_node(a, EXPR_MUL, 2);
            }
            // Matrix powers do not commute with their derivative: (M^2)' = M'M + MM'.
            // simplify evaluates them first, so only unevaluated forms end up here.
            if (cc_contains(a, base, EXPR_MATRIX, NULL)) return INVALID_INDEX;
            bool db = cc_contains(a, base, EXPR_SYMBOL, var), de = cc_contains(a, exponent, EXPR_SYMBOL, var);
            if (!db && !de) return cc_push_num_si(a, 0, 1);
            if (!de) {
                // (u^n)' = n * u^(n-1) * u'
                expr_copy(a, exponent);
                expr_copy(a, base);
                expr_copy(a, exponent);
                cc_push_num_si(a, -1, 1);
                cc_push_node(a, EXPR_ADD, 2);
                cc_push_node(a, EXPR_POW, 0);
                if (cc_diff(a, base, var) == INVALID_INDEX) {
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
                return cc_push_node(a, EXPR_MUL, 3);
            }
            if (!db) {
                // (c^v)' = c^v * log(c) * v'
                expr_copy(a, i);
                expr_copy(a, base);
                cc_push_node(a, EXPR_FUNC, FUNC_LOG);
                if (cc_diff(a, exponent, var) == INVALID_INDEX) {
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
                return cc_push_node(a, EXPR_MUL, 3);
            }
            // (u^v)' = u^v * (v' * log(u) + v * u' * u^-1)
            expr_copy(a, i);
            if (cc_diff(a, exponent, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            expr_copy(a, base);
            cc_push_node(a, EXPR_FUNC, FUNC_LOG);
            cc_push_node(a, EXPR_MUL, 2);
            expr_copy(a, exponent);
            if (cc_diff(a, base, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            expr_copy(a, base);
            cc_push_num_si(a, -1, 1);
            cc_push_node(a, EXPR_POW, 0);
            cc_push_node(a, EXPR_MUL, 3);
            cc_push_node(a, EXPR_ADD, 2);
            return cc_push_node(a, EXPR_MUL, 2);
        }

        case EXPR_FUNC: {
            // Chain rule: f(u)' = f'(u) * u'
            ExprIndex u = i - 1;
            switch ((FuncType)e.ctx) {
                case FUNC_SIN:
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_COS);
                    break;
                case FUNC_COS:
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_SIN);
                    cc_push_node(a, EXPR_MUL, 2);
                    break;
                case FUNC_EXP:
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_EXP);
                    break;
                case FUNC_LOG:
                    expr_copy(a, u);
                    cc_push_num_si(a, -1, 1);
                    cc_push_node(a, EXPR_POW, 0);
                    break;
                case FUNC_TANH: // 1 - tanh(u)^2
                    cc_push_num_si(a, 1, 1);
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_TANH);
                    cc_push_num_si(a, 2, 1);
                    cc_push_node(a, EXPR_POW, 0);
                    cc_push_node(a, EXPR_MUL, 2);
                    cc_push_node(a, EXPR_ADD, 2);
                    break;
                case FUNC_ERF: // 2 pi^(-1/2) exp(-u^2)
                    cc_push_num_si(a, 2, 1);
                    expr_symbol(a, "pi");
                    cc_push_num_si(a, -1, 2);
                    cc_push_node(a, EXPR_POW, 0);
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_num_si(a, 2, 1);
                    cc_push_node(a, EXPR_POW, 0);
                    cc_push_node(a, EXPR_MUL, 2);
                    cc_push_node(a, EXPR_FUNC, FUNC_EXP);
                    cc_push_node(a, EXPR_MUL, 3);
                    break;
                case FUNC_ASIN: // (1 - u^2)^(-1/2), negated for acos
                case FUNC_ACOS:
                    if (e.ctx == FUNC_ACOS) cc_push_num_si(a, -1, 1);
                    cc_push_num_si(a, 1, 1);
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_num_si(a, 2, 1);
                    cc_push_node(a, EXPR_POW, 0);
                    cc_push_node(a, EXPR_MUL, 2);
                    cc_push_node(a, EXPR_ADD, 2);
                    cc_push_num_si(a, -1, 2);
                    cc_push_node(a, EXPR_POW, 0);
                    if (e.ctx == FUNC_ACOS) cc_push_node(a, EXPR_MUL, 2);
                    break;
                case FUNC_RELU: // step(u)
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_STEP);
                    break;
                case FUNC_STEP: // delta(u)
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_DELTA);
                    break;
                case FUNC_DELTA: // derivatives of delta are not represented
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                default:
                    fprintf(stderr, "Unknown function in differentiation.\n");
                    exit(1);
            }
            if (cc_diff(a, u, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            return cc_push_node(a, EXPR_MUL, 2);
        }

        case EXPR_MATRIX: { // elementwise
            ExprIndex* ent = cc_entries(a, i);
            uint32_t n = expr_arity(a, i);
            for (uint32_t k = 0; k < n; k++) {
                if (cc_diff(a, ent[k], var) == INVALID_INDEX) {
                    free(ent);
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
            }
            free(ent);
            return cc_push_node(a, EXPR_MATRIX, e.ctx);
        }

        case EXPR_DIFF:
        case EXPR_INT:
            // Nested unevaluated operators: simplify evaluates the inner one first.
            return INVALID_INDEX;

        case EXPR_GAUSS: {
            // d/dx E[z ~ N(0,q)](f) = E[df/dx] + dq/dx * E[z df/dz] / (2q).
            // The last term is Price's theorem dE/dq = E[d2f/dz2] / 2 in its Stein
            // form, which needs one derivative of f less and so survives kinks
            // like relu's.
            const char* z = cc_sym(a, i);
            if (strcmp(z, var) == 0) return cc_push_num_si(a, 0, 1); // z is bound
            ExprIndex f = i - 1, q = expr_start(a, f) - 1;
            expr_copy(a, q);
            if (cc_diff(a, f, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            ExprIndex r = cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z));
            if (cc_free_of(a, q, var)) return r;
            if (cc_diff(a, q, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            cc_push_num_si(a, 1, 2);
            expr_copy(a, q);
            cc_push_num_si(a, -1, 1);
            cc_push_node(a, EXPR_POW, 0);
            expr_copy(a, q);
            expr_symbol(a, z);
            if (cc_diff(a, f, z) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            cc_push_node(a, EXPR_MUL, 2);
            cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z));
            cc_push_node(a, EXPR_MUL, 4);
            return cc_push_node(a, EXPR_ADD, 2);
        }

        default:
            fprintf(stderr, "Unknown expression type in differentiation.\n");
            expr_print_tree(a, i);
            exit(1);
    }
}

ExprIndex expr_differentiate(ExprArena* a, ExprIndex e, const char* var) {
    if (e == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    return cc_finish(a, mark, cc_diff(a, e, var));
}

//-----------------------------------------------
// Integration
//-----------------------------------------------

static ExprIndex cc_int_fail(const ExprArena* a, ExprIndex i) {
    fprintf(stderr, "Couldn't resolve integration for expression: ");
    expr_fprint(stderr, a, i);
    fprintf(stderr, "\n");
    return INVALID_INDEX;
}

static ExprIndex cc_int(ExprArena* a, ExprIndex i, const char* var) {
    size_t mark = expr_mark(a);
    Expr e = (*cc_node(a, i));

    switch (e.type) {
        case EXPR_NUMBER:
            // ∫c dx = c * x
            expr_copy(a, i);
            expr_symbol(a, var);
            return cc_push_node(a, EXPR_MUL, 2);

        case EXPR_BLADE:
            // ∫B dx = x * B
            expr_symbol(a, var);
            expr_copy(a, i);
            return cc_push_node(a, EXPR_MUL, 2);

        case EXPR_SYMBOL:
            if (cc_is_var(a, i, var)) {
                // ∫x dx = 1/2 * x^2
                cc_push_num_si(a, 1, 2);
                expr_symbol(a, var);
                cc_push_num_si(a, 2, 1);
                cc_push_node(a, EXPR_POW, 0);
                return cc_push_node(a, EXPR_MUL, 2);
            }
            // ∫y dx = y * x
            expr_copy(a, i);
            expr_symbol(a, var);
            return cc_push_node(a, EXPR_MUL, 2);

        case EXPR_ADD: {
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            for (uint32_t k = 0; k < n; k++) {
                if (cc_int(a, kids[k], var) == INVALID_INDEX) {
                    cc_kids_free(kids, buf);
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
            }
            cc_kids_free(kids, buf);
            return cc_push_node(a, EXPR_ADD, n);
        }

        case EXPR_MUL: {
            // ∫c * f dx = c * ∫f dx, for a leading numeric factor c
            uint32_t n = e.ctx;
            if (n == 0) { // empty product = 1
                expr_symbol(a, var);
                return a->used - 1;
            }
            if (n == 1) return cc_int(a, i - 1, var);
            if (!cc_is(a, expr_child(a, i, 0), EXPR_NUMBER))
                return cc_int_fail(a, i); // product rule not implemented

            ExprIndex buf[CC_KIDS_INLINE];
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            expr_copy(a, kids[0]);
            size_t rest_mark = expr_mark(a);
            ExprIndex rest = kids[1];
            if (n > 2) {
                for (uint32_t k = 1; k < n; k++) expr_copy(a, kids[k]);
                rest = cc_push_node(a, EXPR_MUL, n - 1);
            }
            cc_kids_free(kids, buf);
            ExprIndex inner = expr_keep(a, rest_mark, cc_int(a, rest, var));
            if (inner == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            return cc_push_node(a, EXPR_MUL, 2);
        }

        case EXPR_POW: {
            ExprIndex exponent = i - 1;
            ExprIndex base = expr_start(a, exponent) - 1;
            if (cc_is(a, exponent, EXPR_NUMBER) && cc_is_var(a, base, var)) {
                mpq_t np1;
                mpq_init(np1);
                mpq_set_ui(np1, 1, 1);
                mpq_add(np1, np1, *cc_num(a, exponent));
                if (mpq_sgn(np1) == 0) {
                    // ∫x^-1 dx = log(x)
                    mpq_clear(np1);
                    expr_copy(a, base);
                    return cc_push_node(a, EXPR_FUNC, FUNC_LOG);
                }
                // ∫x^n dx = 1/(n+1) * x^(n+1)
                ExprIndex coeff = expr_number_mpq(a, np1);
                mpq_inv(cc_numslot(a, cc_node(a, coeff)->ctx), np1);
                expr_copy(a, base);
                expr_number_mpq(a, np1);
                mpq_clear(np1);
                cc_push_node(a, EXPR_POW, 0);
                return cc_push_node(a, EXPR_MUL, 2);
            }
            fprintf(stderr, "Power rule for general expressions not implemented yet.\n");
            return INVALID_INDEX;
        }

        case EXPR_FUNC: {
            ExprIndex u = i - 1;
            if (!cc_is_var(a, u, var)) return cc_int_fail(a, i); // substitution not implemented
            switch ((FuncType)e.ctx) {
                case FUNC_SIN: // -1 * cos(x)
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_COS);
                    return cc_push_node(a, EXPR_MUL, 2);
                case FUNC_COS: // sin(x)
                    expr_copy(a, u);
                    return cc_push_node(a, EXPR_FUNC, FUNC_SIN);
                case FUNC_EXP: // exp(x)
                    expr_copy(a, u);
                    return cc_push_node(a, EXPR_FUNC, FUNC_EXP);
                case FUNC_LOG: // x * log(x) + -1 * x
                    expr_copy(a, u);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_LOG);
                    cc_push_node(a, EXPR_MUL, 2);
                    cc_push_num_si(a, -1, 1);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_MUL, 2);
                    return cc_push_node(a, EXPR_ADD, 2);
                case FUNC_RELU: // 1/2 * x * relu(x)
                    cc_push_num_si(a, 1, 2);
                    expr_copy(a, u);
                    expr_copy(a, u);
                    cc_push_node(a, EXPR_FUNC, FUNC_RELU);
                    return cc_push_node(a, EXPR_MUL, 3);
                case FUNC_STEP: // relu(x)
                    expr_copy(a, u);
                    return cc_push_node(a, EXPR_FUNC, FUNC_RELU);
                case FUNC_DELTA: // step(x)
                    expr_copy(a, u);
                    return cc_push_node(a, EXPR_FUNC, FUNC_STEP);
                default:
                    return cc_int_fail(a, i);
            }
        }

        case EXPR_MATRIX: { // elementwise
            ExprIndex* ent = cc_entries(a, i);
            uint32_t n = expr_arity(a, i);
            for (uint32_t k = 0; k < n; k++) {
                if (cc_int(a, ent[k], var) == INVALID_INDEX) {
                    free(ent);
                    expr_reset(a, mark);
                    return INVALID_INDEX;
                }
            }
            free(ent);
            return cc_push_node(a, EXPR_MATRIX, e.ctx);
        }

        case EXPR_DIFF:
        case EXPR_INT:
            // Nested unevaluated operators: simplify evaluates the inner one first.
            return INVALID_INDEX;

        case EXPR_GAUSS: {
            const char* z = cc_sym(a, i);
            ExprIndex f = i - 1, q = expr_start(a, f) - 1;
            if (cc_free_of(a, i, var)) { // a constant: c * x
                expr_copy(a, i);
                expr_symbol(a, var);
                return cc_push_node(a, EXPR_MUL, 2);
            }
            if (!cc_free_of(a, q, var)) return cc_int_fail(a, i);
            // ∫ E[f] dx = E[∫ f dx] when the variance does not depend on x
            expr_copy(a, q);
            if (cc_int(a, f, var) == INVALID_INDEX) {
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
            return cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z));
        }

        default:
            fprintf(stderr, "Unknown expression type in Integration.\n");
            expr_print_tree(a, i);
            exit(1);
    }
}

ExprIndex expr_integrate(ExprArena* a, ExprIndex e, const char* var) {
    if (e == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    return cc_finish(a, mark, cc_int(a, e, var));
}

//-----------------------------------------------
// Canonical ordering
//-----------------------------------------------
// A total order on simplified expressions. It follows the ordering in Cohen,
// "Computer Algebra and Symbolic Computation", except that symbols always sort
// before function applications, so polynomial parts print first:
//   - numbers come first, by value; symbols by name
//   - functions by name, then argument
//   - sums and products compare operands from the last one backwards, and
//     when one runs out the shorter one is smaller
//   - powers compare bases, then exponents
//   - a product is compared with a non-product v as if v were the product (v),
//     a power with a non-power v as if v were v^1, a sum with v as the sum (v)

static int cc_sign(int c) {
    return (c > 0) - (c < 0);
}

static int cc_cmp_lists(const ExprArena* a, const ExprIndex* us, uint32_t nu,
                        const ExprIndex* vs, uint32_t nv) {
    while (nu > 0 && nv > 0) {
        int c = expr_compare(a, us[--nu], vs[--nv]);
        if (c) return c;
    }
    return (nu > nv) - (nu < nv);
}

// n-ary node u against v viewed as a one-operand node of the same kind
static int cc_cmp_nary_vs(const ExprArena* a, ExprIndex u, ExprIndex v) {
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, u, &n, buf);
    int c = cc_cmp_lists(a, kids, n, &v, 1);
    cc_kids_free(kids, buf);
    return c;
}

// power u against v^1
static int cc_cmp_pow_vs(const ExprArena* a, ExprIndex u, ExprIndex v) {
    int c = expr_compare(a, expr_child(a, u, 0), v);
    if (c) return c;
    ExprIndex ex = u - 1;
    if (cc_is(a, ex, EXPR_NUMBER)) return cc_sign(mpq_cmp_si(*cc_num(a, ex), 1, 1));
    return 1; // symbolic exponents sort after numeric ones
}

static int cc_kind_rank(ExprType t) {
    switch (t) {
        case EXPR_SYMBOL: return 0;
        case EXPR_FUNC:   return 1;
        case EXPR_DIFF:   return 2;
        case EXPR_INT:    return 3;
        case EXPR_GAUSS:  return 4;
        case EXPR_BLADE:  return 6;
        default:          return 5;
    }
}

int expr_compare(const ExprArena* a, ExprIndex u, ExprIndex v) {
    if (u == v) return 0;
    ExprType tu = cc_node(a, u)->type, tv = cc_node(a, v)->type;

    if (tu == EXPR_NUMBER && tv == EXPR_NUMBER) return cc_sign(mpq_cmp(*cc_num(a, u), *cc_num(a, v)));
    if (tu == EXPR_NUMBER) return -1;
    if (tv == EXPR_NUMBER) return 1;

    if (tu == tv) {
        switch (tu) {
            case EXPR_SYMBOL:
                return cc_sign(strcmp(cc_sym(a, u), cc_sym(a, v)));
            case EXPR_ADD:
            case EXPR_MUL: {
                ExprIndex ubuf[CC_KIDS_INLINE], vbuf[CC_KIDS_INLINE];
                uint32_t nu, nv;
                ExprIndex* us = cc_kids(a, u, &nu, ubuf);
                ExprIndex* vs = cc_kids(a, v, &nv, vbuf);
                int c = cc_cmp_lists(a, us, nu, vs, nv);
                cc_kids_free(us, ubuf);
                cc_kids_free(vs, vbuf);
                return c;
            }
            case EXPR_POW: {
                int c = expr_compare(a, expr_child(a, u, 0), expr_child(a, v, 0));
                return c ? c : expr_compare(a, u - 1, v - 1);
            }
            case EXPR_FUNC: {
                int c = strcmp(func_type_name((FuncType)cc_node(a, u)->ctx),
                               func_type_name((FuncType)cc_node(a, v)->ctx));
                return c ? cc_sign(c) : expr_compare(a, u - 1, v - 1);
            }
            case EXPR_DIFF:
            case EXPR_INT: {
                int c = strcmp(cc_sym(a, u), cc_sym(a, v));
                return c ? cc_sign(c) : expr_compare(a, u - 1, v - 1);
            }
            case EXPR_GAUSS: { // variable, then body, then variance
                int c = strcmp(cc_sym(a, u), cc_sym(a, v));
                if (!c) c = expr_compare(a, u - 1, v - 1);
                return c ? cc_sign(c) : expr_compare(a, expr_child(a, u, 0), expr_child(a, v, 0));
            }
            case EXPR_BLADE:
                return cc_blade_cmp(cc_node(a, u)->ctx, cc_node(a, v)->ctx);
            case EXPR_MATRIX: {
                uint32_t cu = cc_node(a, u)->ctx, cv = cc_node(a, v)->ctx;
                if (cu != cv) return cu < cv ? -1 : 1;
                ExprIndex* eu = cc_entries(a, u);
                ExprIndex* ev = cc_entries(a, v);
                int c = cc_cmp_lists(a, eu, expr_arity(a, u), ev, expr_arity(a, v));
                free(eu);
                free(ev);
                return c;
            }
            default:
                return 0;
        }
    }

    if (tu == EXPR_MUL) return cc_cmp_nary_vs(a, u, v);
    if (tv == EXPR_MUL) return -cc_cmp_nary_vs(a, v, u);
    if (tu == EXPR_POW) return cc_cmp_pow_vs(a, u, v);
    if (tv == EXPR_POW) return -cc_cmp_pow_vs(a, v, u);
    if (tu == EXPR_ADD) return cc_cmp_nary_vs(a, u, v);
    if (tv == EXPR_ADD) return -cc_cmp_nary_vs(a, v, u);
    return cc_sign(cc_kind_rank(tu) - cc_kind_rank(tv));
}

//-----------------------------------------------
// Simplification
//-----------------------------------------------
// expr_simplify produces a canonical form:
//   - sums and products are flattened; numbers are folded into one constant
//     (first operand of a sum) or one coefficient (first operand of a product)
//   - like terms combine:   c1*t + c2*t   -> (c1+c2)*t
//   - like factors combine: b^e1 * b^e2   -> b^(e1+e2)
//   - operands are sorted by expr_compare
//   - sums inside products are made primitive (coprime integer coefficients,
//     leading term positive) and their content joins the coefficient:
//     (2 + 2*x) * y -> 2 * y * (1 + x); likewise (2 + 2*x)^n -> 2^n * (1 + x)^n
//   - a coefficient times a lone sum is distributed: 2*(1 + x) -> 2 + 2*x
//   - x^0 -> 1, x^1 -> x, 1^x -> 1, 0^c -> 0 for c > 0, c^n folded for rational
//     c and integer n, c^(p/q) folded when c is an exact q-th power, and for integer n: (x^a)^n -> x^(a*n), (x*y)^n -> x^n * y^n
//   - sin(0), cos(0), exp(0), log(1) fold; exp(log(u)) -> u, log(exp(u)) -> u;
//     exp(u) * exp(v) -> exp(u + v) and exp(u)^n -> exp(n u) for integer n
// Two inputs that differ only in the order of operands of sums and products
// simplify to identical expressions.

typedef struct {
    ExprIndex* items;
    size_t n;
    size_t cap;
} CcList;

static void cc_list_push(CcList* l, ExprIndex x) {
    if (l->n == l->cap) {
        size_t cap = l->cap ? 2 * l->cap : 8;
        ExprIndex* items = (ExprIndex*)realloc(l->items, cap * sizeof(ExprIndex));
        if (!items) cc_die("out of memory");
        l->items = items;
        l->cap = cap;
    }
    l->items[l->n++] = x;
}

static void cc_list_free(CcList* l) {
    free(l->items);
    l->items = NULL;
    l->n = l->cap = 0;
}

// Append the operands of i if it is a node of type t, otherwise i itself.
static void cc_list_flatten(const ExprArena* a, CcList* l, ExprIndex i, ExprType t) {
    if (cc_node(a, i)->type != t) {
        cc_list_push(l, i);
        return;
    }
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, i, &n, buf);
    for (uint32_t k = 0; k < n; k++) cc_list_push(l, kids[k]);
    cc_kids_free(kids, buf);
}

// Stable merge sort of ids[0..n) by key[ids[i]] under expr_compare.
static void cc_sort_ids(const ExprArena* a, size_t* ids, size_t n, const ExprIndex* key) {
    if (n < 2) return;
    size_t* tmp = (size_t*)cc_alloc(n, sizeof(size_t));
    for (size_t width = 1; width < n; width *= 2) {
        for (size_t lo = 0; lo < n; lo += 2 * width) {
            size_t mid = lo + width < n ? lo + width : n;
            size_t hi = lo + 2 * width < n ? lo + 2 * width : n;
            size_t i = lo, j = mid, k = lo;
            while (i < mid && j < hi)
                tmp[k++] = expr_compare(a, key[ids[j]], key[ids[i]]) < 0 ? ids[j++] : ids[i++];
            while (i < mid) tmp[k++] = ids[i++];
            while (j < hi) tmp[k++] = ids[j++];
        }
        memcpy(ids, tmp, n * sizeof(size_t));
    }
    free(tmp);
}

static ExprIndex cc_simplify(ExprArena* a, ExprIndex i);

// A number below 0, or a product with a negative leading coefficient.
static bool cc_is_negative(const ExprArena* a, ExprIndex i) {
    if (cc_is(a, i, EXPR_NUMBER)) return mpq_sgn(*cc_num(a, i)) < 0;
    return cc_is(a, i, EXPR_MUL) && cc_is(a, expr_child(a, i, 0), EXPR_NUMBER) &&
           mpq_sgn(*cc_num(a, expr_child(a, i, 0))) < 0;
}

static ExprIndex cc_mat_sum(ExprArena* a, const ExprIndex* ops, size_t n);
static ExprIndex cc_mat_product(ExprArena* a, const ExprIndex* ops, size_t n);
static ExprIndex cc_mat_power(ExprArena* a, ExprIndex B, ExprIndex X);
static ExprIndex cc_mv_sum(ExprArena* a, const ExprIndex* ops, size_t n);
static ExprIndex cc_mv_product(ExprArena* a, const ExprIndex* ops, size_t n);
static ExprIndex cc_mv_power(ExprArena* a, ExprIndex B, ExprIndex X);
static ExprIndex cc_mv_exp(ExprArena* a, ExprIndex A);
static ExprIndex cc_mv_calculus(ExprArena* a, ExprIndex A, const char* var, bool diff);
static ExprIndex cc_canon_add(ExprArena* a, const ExprIndex* ops, size_t n_ops);
static ExprIndex cc_canon_mul(ExprArena* a, const ExprIndex* ops, size_t n_ops);
static ExprIndex cc_simplify_pow(ExprArena* a, ExprIndex B, ExprIndex X);
static ExprIndex cc_gauss(ExprArena* a, ExprIndex Q, ExprIndex F, const char* var, int depth, bool strict);

// Push c * r for a canonical non-numeric term r.
static ExprIndex cc_push_term(ExprArena* a, const mpq_t c, ExprIndex r) {
    if (mpq_cmp_si(c, 1, 1) == 0) return expr_copy(a, r);
    expr_number_mpq(a, c);
    if (cc_is(a, r, EXPR_MUL)) {
        ExprIndex buf[CC_KIDS_INLINE];
        uint32_t n;
        ExprIndex* kids = cc_kids(a, r, &n, buf);
        for (uint32_t k = 0; k < n; k++) expr_copy(a, kids[k]);
        cc_kids_free(kids, buf);
        return cc_push_node(a, EXPR_MUL, n + 1);
    }
    expr_copy(a, r);
    return cc_push_node(a, EXPR_MUL, 2);
}

// Numeric coefficient of a canonical term: its value for a number, the leading
// number of a product, 1 otherwise.
static void cc_term_coeff(const ExprArena* a, ExprIndex t, mpq_t c) {
    if (cc_is(a, t, EXPR_NUMBER)) {
        mpq_set(c, *cc_num(a, t));
    } else if (cc_is(a, t, EXPR_MUL) && cc_is(a, expr_child(a, t, 0), EXPR_NUMBER)) {
        mpq_set(c, *cc_num(a, expr_child(a, t, 0)));
    } else {
        mpq_set_ui(c, 1, 1);
    }
}

// Push f * t as a canonical term, for a canonical term t and f != 0.
static ExprIndex cc_push_scaled(ExprArena* a, ExprIndex t, const mpq_t f) {
    if (cc_is(a, t, EXPR_NUMBER)) {
        uint32_t slot = cc_new_num(a);
        mpq_mul(cc_numslot(a, slot), *cc_num(a, t), f);
        return cc_push_node(a, EXPR_NUMBER, slot);
    }
    mpq_t c;
    mpq_init(c);
    cc_term_coeff(a, t, c);
    mpq_mul(c, c, f);
    uint32_t count = 0;
    if (mpq_cmp_si(c, 1, 1) != 0) {
        expr_number_mpq(a, c);
        count++;
    }
    if (cc_is(a, t, EXPR_MUL)) {
        ExprIndex buf[CC_KIDS_INLINE];
        uint32_t n;
        ExprIndex* kids = cc_kids(a, t, &n, buf);
        for (uint32_t k = cc_is(a, kids[0], EXPR_NUMBER) ? 1 : 0; k < n; k++, count++) expr_copy(a, kids[k]);
        cc_kids_free(kids, buf);
    } else {
        expr_copy(a, t);
        count++;
    }
    mpq_clear(c);
    return count == 1 ? a->used - 1 : cc_push_node(a, EXPR_MUL, count);
}

// Push f * S distributed over the canonical sum S, for f != 0. Scaling every
// coefficient keeps the terms distinct and in canonical order.
static ExprIndex cc_push_scaled_sum(ExprArena* a, ExprIndex S, const mpq_t f) {
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, S, &n, buf);
    for (uint32_t k = 0; k < n; k++) cc_push_scaled(a, kids[k], f);
    cc_kids_free(kids, buf);
    return cc_push_node(a, EXPR_ADD, n);
}

// Rational content of a canonical sum: S = content * S' where S' has coprime
// integer coefficients and a positive coefficient on its last (leading) term.
static void cc_sum_content(const ExprArena* a, ExprIndex S, mpq_t content) {
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, S, &n, buf);
    mpz_t g, l;
    mpz_init(g);
    mpz_init_set_ui(l, 1);
    mpq_t c;
    mpq_init(c);
    for (uint32_t k = 0; k < n; k++) {
        cc_term_coeff(a, kids[k], c);
        mpz_gcd(g, g, mpq_numref(c));
        mpz_lcm(l, l, mpq_denref(c));
    }
    mpq_set_num(content, g);
    mpq_set_den(content, l);
    mpq_canonicalize(content);
    cc_term_coeff(a, kids[n - 1], c);
    if (mpq_sgn(c) < 0) mpq_neg(content, content);
    mpq_clear(c);
    mpz_clear(g);
    mpz_clear(l);
    cc_kids_free(kids, buf);
}

// Canonical sum of already simplified operands.
static ExprIndex cc_canon_add(ExprArena* a, const ExprIndex* ops, size_t n_ops) {
    size_t mark = expr_mark(a);
    CcList terms = {NULL, 0, 0};
    for (size_t k = 0; k < n_ops; k++) cc_list_flatten(a, &terms, ops[k], EXPR_ADD);

    // Split every term into numeric coefficient * rest.
    size_t nt = terms.n, m = 0;
    ExprIndex* rest = (ExprIndex*)cc_alloc(nt, sizeof(ExprIndex));
    mpq_t* coeff = (mpq_t*)cc_alloc(nt, sizeof(mpq_t));
    size_t* ids = (size_t*)cc_alloc(nt, sizeof(size_t));
    mpq_t constant;
    mpq_init(constant);

    for (size_t k = 0; k < nt; k++) {
        ExprIndex t = terms.items[k];
        if (cc_is(a, t, EXPR_NUMBER)) {
            mpq_add(constant, constant, *cc_num(a, t));
            continue;
        }
        mpq_init(coeff[m]);
        mpq_set_ui(coeff[m], 1, 1);
        rest[m] = t;
        if (cc_is(a, t, EXPR_MUL)) {
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, t, &n, buf);
            if (n >= 2 && cc_is(a, kids[0], EXPR_NUMBER)) {
                mpq_set(coeff[m], *cc_num(a, kids[0]));
                if (n == 2) {
                    rest[m] = kids[1];
                } else {
                    for (uint32_t j = 1; j < n; j++) expr_copy(a, kids[j]);
                    rest[m] = cc_push_node(a, EXPR_MUL, n - 1);
                }
            }
            cc_kids_free(kids, buf);
        }
        ids[m] = m;
        m++;
    }
    cc_list_free(&terms);
    cc_sort_ids(a, ids, m, rest);

    // Merge like terms and push the result operands contiguously.
    CcList items = {NULL, 0, 0};
    if (mpq_sgn(constant) != 0) cc_list_push(&items, expr_number_mpq(a, constant));
    mpq_t c;
    mpq_init(c);
    for (size_t j = 0; j < m;) {
        size_t first = ids[j], k = j + 1;
        mpq_set(c, coeff[first]);
        while (k < m && expr_equal(a, rest[first], rest[ids[k]])) mpq_add(c, c, coeff[ids[k++]]);
        if (mpq_sgn(c) != 0) cc_list_push(&items, cc_push_term(a, c, rest[first]));
        j = k;
    }

    ExprIndex r;
    if (items.n == 0) r = cc_push_num_si(a, 0, 1);
    else if (items.n == 1) r = items.items[0];
    else r = cc_push_op(a, EXPR_ADD, (uint32_t)items.n, items.items, (uint32_t)items.n);

    cc_list_free(&items);
    mpq_clear(c);
    mpq_clear(constant);
    for (size_t k = 0; k < m; k++) mpq_clear(coeff[k]);
    free(coeff);
    free(rest);
    free(ids);
    return expr_keep(a, mark, r);
}

// Canonical product of already simplified operands.
static ExprIndex cc_canon_mul(ExprArena* a, const ExprIndex* ops, size_t n_ops) {
    size_t mark = expr_mark(a);
    CcList fs = {NULL, 0, 0};
    for (size_t k = 0; k < n_ops; k++) cc_list_flatten(a, &fs, ops[k], EXPR_MUL);

    // Split every factor into base ^ exponent (INVALID_INDEX = implicit 1).
    size_t nf = fs.n, m = 0;
    ExprIndex* base = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
    ExprIndex* ex = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
    ExprIndex* orig = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
    size_t* ids = (size_t*)cc_alloc(nf, sizeof(size_t));
    mpq_t coeff;
    mpq_init(coeff);
    mpq_set_ui(coeff, 1, 1);
    CcList expf = {NULL, 0, 0}; // exp(u) factors, merged into one below
    bool again = false;

#define CC_ADD_FACTOR(F)                         \
    do {                                         \
        ExprIndex f_ = (F);                      \
        orig[m] = f_;                            \
        if (cc_is(a, f_, EXPR_POW)) {            \
            base[m] = expr_child(a, f_, 0);      \
            ex[m] = f_ - 1;                      \
        } else {                                 \
            base[m] = f_;                        \
            ex[m] = INVALID_INDEX;               \
        }                                        \
        ids[m] = m;                              \
        m++;                                     \
    } while (0)

    for (size_t k = 0; k < nf; k++) {
        ExprIndex f = fs.items[k];
        if (cc_is(a, f, EXPR_NUMBER)) {
            mpq_mul(coeff, coeff, *cc_num(a, f));
            continue;
        }
        if (cc_is(a, f, EXPR_FUNC) && cc_node(a, f)->ctx == FUNC_EXP) {
            cc_list_push(&expf, f);
            continue;
        }
        if (cc_is(a, f, EXPR_ADD)) {
            // Make sum factors primitive so the coefficient collects all
            // numeric content: (2 + 2*x) * y -> 2 * y * (1 + x).
            mpq_t content;
            mpq_init(content);
            cc_sum_content(a, f, content);
            if (mpq_cmp_si(content, 1, 1) != 0) {
                mpq_mul(coeff, coeff, content);
                mpq_inv(content, content);
                f = cc_push_scaled_sum(a, f, content);
            }
            mpq_clear(content);
        }
        CC_ADD_FACTOR(f);
    }
    cc_list_free(&fs);

    // exp(u) * exp(v) -> exp(u + v)
    if (expf.n == 1) {
        CC_ADD_FACTOR(expf.items[0]);
    } else if (expf.n > 1) {
        for (size_t k = 0; k < expf.n; k++) expf.items[k] -= 1; // the arguments
        cc_canon_add(a, expf.items, expf.n);
        ExprIndex e = cc_simplify(a, cc_push_node(a, EXPR_FUNC, FUNC_EXP));
        if (cc_is(a, e, EXPR_NUMBER)) {
            mpq_mul(coeff, coeff, *cc_num(a, e));
        } else {
            if (!(cc_is(a, e, EXPR_FUNC) && cc_node(a, e)->ctx == FUNC_EXP)) again = true; // exp(log u) -> u
            CC_ADD_FACTOR(e);
        }
    }
    cc_list_free(&expf);
#undef CC_ADD_FACTOR

    // Merge like bases by adding exponents.
    CcList R = {NULL, 0, 0};
    if (mpq_sgn(coeff) != 0) {
        cc_sort_ids(a, ids, m, base);
        for (size_t j = 0; j < m;) {
            size_t first = ids[j], k = j + 1;
            while (k < m && expr_equal(a, base[first], base[ids[k]])) k++;
            if (k == j + 1) {
                cc_list_push(&R, orig[first]);
            } else {
                CcList exps = {NULL, 0, 0};
                for (size_t q = j; q < k; q++) {
                    ExprIndex e = ex[ids[q]];
                    cc_list_push(&exps, e == INVALID_INDEX ? cc_push_num_si(a, 1, 1) : e);
                }
                ExprIndex sum = cc_canon_add(a, exps.items, exps.n);
                cc_list_free(&exps);
                ExprIndex p = cc_simplify_pow(a, base[first], sum);
                if (cc_is(a, p, EXPR_NUMBER)) {
                    mpq_mul(coeff, coeff, *cc_num(a, p));
                } else {
                    // Regroup when the merged power is a product, e.g. (x*y)^1, or
                    // has a new base, e.g. (x^y)^(1/2) * (x^y)^(1/2) -> x^y.
                    ExprIndex pb = cc_is(a, p, EXPR_POW) ? expr_child(a, p, 0) : p;
                    if (cc_is(a, p, EXPR_MUL) || !expr_equal(a, pb, base[first])) again = true;
                    cc_list_push(&R, p);
                }
            }
            j = k;
        }
    }

    ExprIndex r;
    if (mpq_sgn(coeff) == 0) {
        r = cc_push_num_si(a, 0, 1);
    } else if (again) {
        CcList all = {NULL, 0, 0};
        cc_list_push(&all, expr_number_mpq(a, coeff));
        for (size_t k = 0; k < R.n; k++) cc_list_push(&all, R.items[k]);
        r = cc_canon_mul(a, all.items, all.n);
        cc_list_free(&all);
    } else {
        // Merged powers may have moved, so sort the final factors once more.
        size_t* rid = (size_t*)cc_alloc(R.n, sizeof(size_t));
        for (size_t k = 0; k < R.n; k++) rid[k] = k;
        cc_sort_ids(a, rid, R.n, R.items);

        if (mpq_cmp_si(coeff, 1, 1) != 0 && R.n == 1 && cc_is(a, R.items[0], EXPR_ADD)) {
            // c * (t1 + t2 + ...) -> c*t1 + c*t2 + ...
            r = cc_push_scaled_sum(a, R.items[0], coeff);
        } else {
            CcList items = {NULL, 0, 0};
            if (mpq_cmp_si(coeff, 1, 1) != 0 || R.n == 0) cc_list_push(&items, expr_number_mpq(a, coeff));
            for (size_t k = 0; k < R.n; k++) cc_list_push(&items, R.items[rid[k]]);
            r = items.n == 1 ? items.items[0]
                             : cc_push_op(a, EXPR_MUL, (uint32_t)items.n, items.items, (uint32_t)items.n);
            cc_list_free(&items);
        }
        free(rid);
    }

    cc_list_free(&R);
    mpq_clear(coeff);
    free(base);
    free(ex);
    free(orig);
    free(ids);
    return expr_keep(a, mark, r);
}

static bool cc_sum_is_primitive(const ExprArena* a, ExprIndex S) {
    mpq_t content;
    mpq_init(content);
    cc_sum_content(a, S, content);
    bool primitive = mpq_cmp_si(content, 1, 1) == 0;
    mpq_clear(content);
    return primitive;
}

// Push c^(p/q) and return true when the rational number c != 0 is an exact
// q-th power (q > 1).
static bool cc_rational_root(ExprArena* a, ExprIndex B, ExprIndex X, ExprIndex* out) {
    const mpq_t* x = cc_num(a, X);
    const mpq_t* c = cc_num(a, B);
    if (mpz_cmp_ui(mpq_denref(*x), 1) == 0 || !mpz_fits_ulong_p(mpq_denref(*x)) ||
        !mpz_fits_slong_p(mpq_numref(*x)) || mpq_sgn(*c) == 0)
        return false;
    unsigned long q = mpz_get_ui(mpq_denref(*x));
    long p = mpz_get_si(mpq_numref(*x));
    if (mpq_sgn(*c) < 0 && q % 2 == 0) return false;
    mpz_t rn, rd;
    mpz_init(rn);
    mpz_init(rd);
    bool exact = mpz_root(rn, mpq_numref(*c), q) && mpz_root(rd, mpq_denref(*c), q);
    if (exact) {
        unsigned long m = p < 0 ? 0UL - (unsigned long)p : (unsigned long)p;
        uint32_t slot = cc_new_num(a);
        mpq_ptr r = cc_numslot(a, slot);
        mpz_pow_ui(mpq_numref(r), rn, m);
        mpz_pow_ui(mpq_denref(r), rd, m);
        mpq_canonicalize(r);
        if (p < 0) mpq_inv(r, r);
        *out = cc_push_node(a, EXPR_NUMBER, slot);
    }
    mpz_clear(rn);
    mpz_clear(rd);
    return exact;
}

// Canonical B ^ X for already simplified B and X.
static ExprIndex cc_simplify_pow(ExprArena* a, ExprIndex B, ExprIndex X) {
    size_t mark = expr_mark(a);
    bool x_int = cc_is(a, X, EXPR_NUMBER) && mpz_cmp_ui(mpq_denref(*cc_num(a, X)), 1) == 0;
    ExprIndex r;

    if (cc_is_num_si(a, X, 0) || cc_is_num_si(a, B, 1)) {
        r = cc_push_num_si(a, 1, 1);                       // x^0, 1^x
    } else if (cc_is_num_si(a, X, 1)) {
        r = B;                                             // x^1
    } else if (cc_is_num_si(a, B, 0)) {
        bool positive = cc_is(a, X, EXPR_NUMBER) && mpq_sgn(*cc_num(a, X)) > 0;
        r = positive ? cc_push_num_si(a, 0, 1)             // 0^c, c > 0
                     : cc_push_op2(a, EXPR_POW, 0, B, X);  // 0^-1, 0^x stay
    } else if (cc_is(a, B, EXPR_NUMBER) && x_int && mpz_fits_slong_p(mpq_numref(*cc_num(a, X)))) {
        // c^n for rational c != 0 and integer n
        long n = mpz_get_si(mpq_numref(*cc_num(a, X)));
        unsigned long m = n < 0 ? 0UL - (unsigned long)n : (unsigned long)n;
        uint32_t slot = cc_new_num(a);
        mpq_ptr q = cc_numslot(a, slot);
        mpz_pow_ui(mpq_numref(q), mpq_numref(*cc_num(a, B)), m);
        mpz_pow_ui(mpq_denref(q), mpq_denref(*cc_num(a, B)), m);
        if (n < 0) mpq_inv(q, q);
        r = cc_push_node(a, EXPR_NUMBER, slot);
    } else if (cc_is(a, B, EXPR_NUMBER) && cc_is(a, X, EXPR_NUMBER) && cc_rational_root(a, B, X, &r)) {
        // c^(p/q) for rational c that is a perfect q-th power, e.g. 8^(-2/3) -> 1/4
    } else if (x_int && cc_is(a, B, EXPR_ADD) && !cc_sum_is_primitive(a, B)) {
        // (c * S)^n -> c^n * S^n for the primitive part S
        mpq_t content;
        mpq_init(content);
        cc_sum_content(a, B, content);
        ExprIndex parts[2];
        parts[0] = cc_simplify_pow(a, expr_number_mpq(a, content), X);
        mpq_inv(content, content);
        parts[1] = cc_simplify_pow(a, cc_push_scaled_sum(a, B, content), X);
        mpq_clear(content);
        r = cc_canon_mul(a, parts, 2);
    } else if (x_int && cc_is(a, B, EXPR_FUNC) && cc_node(a, B)->ctx == FUNC_EXP) {
        // exp(u)^n -> exp(n u)
        ExprIndex prod[2];
        prod[0] = X;
        prod[1] = B - 1;
        cc_canon_mul(a, prod, 2);
        r = cc_simplify(a, cc_push_node(a, EXPR_FUNC, FUNC_EXP));
    } else if (x_int && cc_is(a, B, EXPR_POW)) {
        // (x^e)^n -> x^(e*n)
        ExprIndex prod[2];
        prod[0] = B - 1;
        prod[1] = X;
        ExprIndex e = cc_canon_mul(a, prod, 2);
        r = cc_simplify_pow(a, expr_child(a, B, 0), e);
    } else if (x_int && cc_is(a, B, EXPR_MUL)) {
        // (x*y)^n -> x^n * y^n
        ExprIndex buf[CC_KIDS_INLINE];
        uint32_t n;
        ExprIndex* kids = cc_kids(a, B, &n, buf);
        CcList ps = {NULL, 0, 0};
        for (uint32_t k = 0; k < n; k++) cc_list_push(&ps, cc_simplify_pow(a, kids[k], X));
        cc_kids_free(kids, buf);
        r = cc_canon_mul(a, ps.items, ps.n);
        cc_list_free(&ps);
    } else {
        r = cc_push_op2(a, EXPR_POW, 0, B, X);
    }
    return expr_keep(a, mark, r);
}

static ExprIndex cc_simplify(ExprArena* a, ExprIndex i) {
    size_t mark = expr_mark(a);
    Expr e = (*cc_node(a, i));

    switch (e.type) {
        case EXPR_NUMBER:
        case EXPR_SYMBOL:
        case EXPR_BLADE:
            return expr_copy(a, i);

        case EXPR_ADD:
        case EXPR_MUL: {
            bool is_add = e.type == EXPR_ADD;
            uint32_t n = e.ctx;
            if (n == 0) return cc_push_num_si(a, is_add ? 0 : 1, 1);
            ExprIndex buf[CC_KIDS_INLINE];
            ExprIndex* ops = cc_kids(a, i, &n, buf);
            bool matrices = false, mvs = false;
            for (uint32_t k = 0; k < n; k++) {
                ops[k] = cc_simplify(a, ops[k]);
                matrices |= cc_is(a, ops[k], EXPR_MATRIX);
                mvs |= cc_is_mv(a, ops[k]);
            }
            if (matrices && mvs) cc_die("cannot combine matrices and multivectors");
            ExprIndex r;
            if (matrices) r = is_add ? cc_mat_sum(a, ops, n) : cc_mat_product(a, ops, n);
            else if (mvs) r = is_add ? cc_mv_sum(a, ops, n) : cc_mv_product(a, ops, n);
            else r = is_add ? cc_canon_add(a, ops, n) : cc_canon_mul(a, ops, n);
            cc_kids_free(ops, buf);
            return expr_keep(a, mark, r);
        }

        case EXPR_POW: {
            ExprIndex B = cc_simplify(a, expr_child(a, i, 0));
            ExprIndex X = cc_simplify(a, i - 1);
            if (cc_is(a, B, EXPR_MATRIX) || cc_is(a, X, EXPR_MATRIX))
                return expr_keep(a, mark, cc_mat_power(a, B, X));
            if (cc_is_mv(a, B) || cc_is_mv(a, X))
                return expr_keep(a, mark, cc_mv_power(a, B, X));
            return expr_keep(a, mark, cc_simplify_pow(a, B, X));
        }

        case EXPR_FUNC: {
            ExprIndex A = cc_simplify(a, i - 1);
            FuncType f = (FuncType)e.ctx;
            if (cc_is(a, A, EXPR_MATRIX)) {
                fprintf(stderr, "cymcalc: %s of a matrix is not supported; apply it to the entries\n",
                        func_type_name(f));
                exit(1);
            }
            if (cc_is_mv(a, A)) {
                if (f != FUNC_EXP) {
                    fprintf(stderr, "cymcalc: %s of a multivector is not supported\n", func_type_name(f));
                    exit(1);
                }
                return expr_keep(a, mark, cc_mv_exp(a, A));
            }
            bool odd = f == FUNC_SIN || f == FUNC_TANH || f == FUNC_ERF || f == FUNC_ASIN;
            if ((odd || f == FUNC_COS || f == FUNC_DELTA) && cc_is_negative(a, A)) {
                // cos and delta are even; sin, tanh, erf, asin are odd
                ExprIndex pair[2];
                pair[0] = cc_push_num_si(a, -1, 1);
                pair[1] = A;
                cc_canon_mul(a, pair, 2); // u is on top
                ExprIndex fu = cc_simplify(a, cc_push_node(a, EXPR_FUNC, e.ctx));
                if (odd) {
                    pair[0] = cc_push_num_si(a, -1, 1);
                    pair[1] = fu;
                    fu = cc_canon_mul(a, pair, 2);
                }
                return expr_keep(a, mark, fu);
            }
            bool inner_log = cc_is(a, A, EXPR_FUNC) && cc_node(a, A)->ctx == FUNC_LOG;
            bool inner_exp = cc_is(a, A, EXPR_FUNC) && cc_node(a, A)->ctx == FUNC_EXP;
            ExprIndex r;
            bool zero_at_0 = f == FUNC_SIN || f == FUNC_TANH || f == FUNC_ERF || f == FUNC_ASIN || f == FUNC_RELU;
            if (zero_at_0 && cc_is_num_si(a, A, 0)) r = cc_push_num_si(a, 0, 1);
            else if (f == FUNC_ACOS && cc_is_num_si(a, A, 1)) r = cc_push_num_si(a, 0, 1);
            else if (f == FUNC_RELU && cc_is(a, A, EXPR_NUMBER)) r = mpq_sgn(*cc_num(a, A)) > 0 ? A : cc_push_num_si(a, 0, 1);
            else if (f == FUNC_DELTA && cc_is(a, A, EXPR_NUMBER) && mpq_sgn(*cc_num(a, A)) != 0)
                r = cc_push_num_si(a, 0, 1);
            else if (f == FUNC_STEP && cc_is(a, A, EXPR_NUMBER)) {
                int sg = mpq_sgn(*cc_num(a, A));
                r = sg > 0 ? cc_push_num_si(a, 1, 1) : sg < 0 ? cc_push_num_si(a, 0, 1) : cc_push_num_si(a, 1, 2);
            }
            else if ((f == FUNC_COS || f == FUNC_EXP) && cc_is_num_si(a, A, 0)) r = cc_push_num_si(a, 1, 1);
            else if (f == FUNC_LOG && cc_is_num_si(a, A, 1)) r = cc_push_num_si(a, 0, 1);
            else if ((f == FUNC_EXP && inner_log) || (f == FUNC_LOG && inner_exp)) r = A - 1;
            else r = cc_push_node(a, EXPR_FUNC, e.ctx); // A is on top
            return expr_keep(a, mark, r);
        }

        case EXPR_DIFF:
        case EXPR_INT: {
            // Evaluate the operator if we can, otherwise keep it symbolic.
            const char* var = (*cc_symslot(a, e.ctx));
            ExprIndex inner = cc_simplify(a, i - 1);
            if (cc_is_mv(a, inner)) // coefficient by coefficient
                return expr_keep(a, mark, cc_mv_calculus(a, inner, var, e.type == EXPR_DIFF));
            size_t inner_mark = expr_mark(a);
            ExprIndex done = e.type == EXPR_DIFF ? cc_diff(a, inner, var) : cc_int(a, inner, var);
            if (done != INVALID_INDEX)
                return expr_keep(a, mark, cc_simplify(a, done));
            expr_reset(a, inner_mark);
            return cc_push_node(a, e.type, cc_new_sym(a, var));
        }

        case EXPR_MATRIX: {
            ExprIndex* ent = cc_entries(a, i);
            uint32_t n = expr_arity(a, i);
            for (uint32_t k = 0; k < n; k++) {
                ExprIndex r = cc_simplify(a, ent[k]);
                if (cc_is(a, r, EXPR_MATRIX) || cc_is_mv(a, r)) cc_die("matrix entries must be scalars");
            }
            free(ent);
            return cc_push_node(a, EXPR_MATRIX, e.ctx); // entries sit right below
        }

        case EXPR_GAUSS: {
            const char* z = cc_sym(a, i);
            ExprIndex Q = cc_simplify(a, expr_child(a, i, 0));
            ExprIndex F = cc_simplify(a, i - 1);
            if (cc_is(a, Q, EXPR_MATRIX) || cc_is_mv(a, Q) || cc_is_mv(a, F))
                cc_die("expectations need a scalar variance and a scalar or matrix body");
            if (!cc_is(a, F, EXPR_MATRIX)) return expr_keep(a, mark, cc_gauss(a, Q, F, z, 0, false));
            ExprIndex* ent = cc_entries(a, F); // entry by entry
            uint32_t n = expr_arity(a, F);
            for (uint32_t k = 0; k < n; k++) cc_gauss(a, Q, ent[k], z, 0, false);
            free(ent);
            return expr_keep(a, mark, cc_push_node(a, EXPR_MATRIX, cc_node(a, F)->ctx));
        }

        default:
            fprintf(stderr, "Unknown expression type in expr_simplify.\n");
            exit(1);
    }
}

ExprIndex expr_simplify(ExprArena* a, ExprIndex e) {
    if (e == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    return cc_finish(a, mark, cc_simplify(a, e));
}

//-----------------------------------------------
// Expansion
//-----------------------------------------------
// Works on canonical input. A partial product is kept as the operands of a
// scratch ADD node; each factor multiplies every term of it, and the new
// partial product slides down over the old one.

static bool cc_mul_has_sum(const ExprArena* a, ExprIndex p) {
    if (!cc_is(a, p, EXPR_MUL)) return false;
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, p, &n, buf);
    bool found = false;
    for (uint32_t k = 0; k < n && !found; k++) found = cc_is(a, kids[k], EXPR_ADD);
    cc_kids_free(kids, buf);
    return found;
}

// Product of already expanded factors, multiplied out over every sum factor.
static ExprIndex cc_expand_product(ExprArena* a, const ExprIndex* fs, size_t n) {
    size_t mark = expr_mark(a);
    cc_push_num_si(a, 1, 1);
    ExprIndex acc = cc_push_node(a, EXPR_ADD, 1);

    for (size_t f = 0; f < n; f++) {
        size_t round = expr_start(a, acc);
        ExprIndex abuf[CC_KIDS_INLINE], fbuf[CC_KIDS_INLINE];
        uint32_t na, nf = 1;
        ExprIndex* ts = cc_kids(a, acc, &na, abuf);
        ExprIndex* ss = fbuf;
        if (cc_is(a, fs[f], EXPR_ADD)) ss = cc_kids(a, fs[f], &nf, fbuf);
        else fbuf[0] = fs[f];

        uint32_t count = 0;
        for (uint32_t i = 0; i < na; i++) {
            for (uint32_t j = 0; j < nf; j++) {
                size_t pmark = expr_mark(a);
                ExprIndex pair[2];
                pair[0] = ts[i];
                pair[1] = ss[j];
                ExprIndex p = cc_canon_mul(a, pair, 2);
                if (cc_mul_has_sum(a, p)) {
                    // merged powers produced a sum factor, e.g. (1+x)^(1/2) * (1+x)^(1/2)
                    ExprIndex kbuf[CC_KIDS_INLINE];
                    uint32_t nk;
                    ExprIndex* ks = cc_kids(a, p, &nk, kbuf);
                    p = expr_keep(a, pmark, cc_expand_product(a, ks, nk));
                    cc_kids_free(ks, kbuf);
                }
                if (cc_is(a, p, EXPR_ADD)) {
                    count += cc_node(a, p)->ctx;
                    expr_pop(a); // splice: its terms stay on the stack
                } else {
                    count++;
                }
            }
        }
        cc_kids_free(ts, abuf);
        if (ss != fbuf) cc_kids_free(ss, fbuf);
        acc = expr_keep(a, round, cc_push_node(a, EXPR_ADD, count));
    }

    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t nt;
    ExprIndex* terms = cc_kids(a, acc, &nt, buf);
    ExprIndex r = cc_canon_add(a, terms, nt);
    cc_kids_free(terms, buf);
    return expr_keep(a, mark, r);
}

static bool cc_small_int(const ExprArena* a, ExprIndex x, long* n) {
    if (!cc_is(a, x, EXPR_NUMBER)) return false;
    const mpq_t* q = cc_num(a, x);
    if (mpz_cmp_ui(mpq_denref(*q), 1) != 0 || !mpz_fits_slong_p(mpq_numref(*q))) return false;
    *n = mpz_get_si(mpq_numref(*q));
    return true;
}

static ExprIndex cc_expand(ExprArena* a, ExprIndex i) {
    if (cc_is_mv(a, i)) return expr_copy(a, i); // coefficients are already expanded
    size_t mark = expr_mark(a);
    Expr e = *cc_node(a, i);
    ExprIndex r;

    switch (e.type) {
        case EXPR_ADD:
        case EXPR_MUL: {
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* ops = cc_kids(a, i, &n, buf);
            for (uint32_t k = 0; k < n; k++) ops[k] = cc_expand(a, ops[k]);
            r = e.type == EXPR_ADD ? cc_canon_add(a, ops, n) : cc_expand_product(a, ops, n);
            cc_kids_free(ops, buf);
            break;
        }
        case EXPR_POW: {
            ExprIndex B = cc_expand(a, expr_child(a, i, 0));
            ExprIndex X = cc_expand(a, i - 1);
            long n;
            if (cc_is(a, B, EXPR_ADD) && cc_small_int(a, X, &n) && n > 0) {
                // (a + b)^n as an n-fold product. Negative powers stay as they
                // are so they keep merging; cc_expand_denoms handles them last.
                ExprIndex* fs = (ExprIndex*)cc_alloc((size_t)n, sizeof(ExprIndex));
                for (long k = 0; k < n; k++) fs[k] = B;
                r = cc_expand_product(a, fs, (size_t)n);
                free(fs);
            } else {
                r = cc_simplify_pow(a, B, X);
            }
            break;
        }
        case EXPR_FUNC:
            cc_expand(a, i - 1);
            r = cc_simplify(a, cc_push_node(a, EXPR_FUNC, e.ctx));
            break;
        case EXPR_DIFF:
        case EXPR_INT:
            cc_expand(a, i - 1);
            r = cc_push_node(a, e.type, cc_new_sym(a, cc_sym(a, i)));
            break;
        case EXPR_GAUSS: // linearity splits the expanded body
            cc_expand(a, expr_child(a, i, 0));
            cc_expand(a, i - 1);
            r = cc_simplify(a, cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, cc_sym(a, i))));
            break;
        case EXPR_MATRIX: {
            ExprIndex* ent = cc_entries(a, i);
            uint32_t n = expr_arity(a, i);
            for (uint32_t k = 0; k < n; k++) cc_expand(a, ent[k]);
            free(ent);
            r = cc_push_node(a, EXPR_MATRIX, e.ctx);
            break;
        }
        default:
            return expr_copy(a, i);
    }
    return expr_keep(a, mark, r);
}

static bool cc_is_big_denom(const ExprArena* a, ExprIndex i) {
    long n;
    return cc_is(a, i, EXPR_POW) && cc_is(a, expr_child(a, i, 0), EXPR_ADD) &&
           cc_small_int(a, i - 1, &n) && n <= -2;
}

// Rewrite every S^-n (S a sum, n >= 2) as (S^n multiplied out)^-1.
static ExprIndex cc_expand_denoms(ExprArena* a, ExprIndex i) {
    size_t mark = expr_mark(a);
    Expr e = *cc_node(a, i);
    if (cc_is_big_denom(a, i)) {
        long n;
        cc_small_int(a, i - 1, &n);
        ExprIndex S = expr_child(a, i, 0);
        ExprIndex* fs = (ExprIndex*)cc_alloc((size_t)-n, sizeof(ExprIndex));
        for (long k = 0; k < -n; k++) fs[k] = S;
        ExprIndex P = cc_expand_product(a, fs, (size_t)-n);
        free(fs);
        // multiplying out can create new denominators, e.g. (x^-1 + (5+x)^-2)^2
        cc_expand_denoms(a, P);
        cc_push_num_si(a, -1, 1);
        return expr_keep(a, mark, cc_push_node(a, EXPR_POW, 0)); // re-sorted by the caller
    }
    uint32_t n = expr_arity(a, i);
    if (n == 0) return expr_copy(a, i);
    ExprIndex buf[CC_KIDS_INLINE];
    ExprIndex* kids = cc_kids(a, i, &n, buf);
    for (uint32_t k = 0; k < n; k++) cc_expand_denoms(a, kids[k]);
    cc_kids_free(kids, buf);
    uint32_t ctx = cc_has_sym(e.type) ? cc_new_sym(a, cc_sym(a, i)) : e.ctx;
    return cc_push_node(a, e.type, ctx);
}

ExprIndex expr_expand(ExprArena* a, ExprIndex e) {
    if (e == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex x = cc_expand(a, cc_simplify(a, e));
    bool denoms = false;
    for (ExprIndex i = expr_start(a, x); i <= x && !denoms; i++) denoms = cc_is_big_denom(a, i);
    if (denoms) x = cc_simplify(a, cc_expand_denoms(a, x)); // re-sort the rewritten factors
    return cc_finish(a, mark, x);
}

//-----------------------------------------------
// Gaussian expectations
//-----------------------------------------------
// E[z ~ N(0, q)](f) replaces the trace over a spin by an integral over a
// continuous variable against its Gaussian density. expr_simplify evaluates
// it with the rules below and keeps an expectation node where none applies;
// expr_eval_numeric integrates such nodes by quadrature.
//   - linearity: sums split and factors free of z come out
//   - Wick moments:   E[z^n] = (n-1)!! q^(n/2), 0 for odd n
//   - reweighting:    E[exp(c0 + c1 z + c2 z^2) g(z)]
//                       = (1 - 2 c2 q)^(-1/2) exp(c0 + c1^2 q'/2) E[z ~ N(0, q')](g(z + c1 q')),
//                     q' = q / (1 - 2 c2 q)
//   - erf:            E[erf(a + b z)] = erf(a / sqrt(1 + 2 b^2 q))
//                     E[erf(b1 z) erf(b2 z)] = (2/pi) asin(2 b1 b2 q / sqrt((1 + 2 b1^2 q)(1 + 2 b2^2 q)))
//   - half line:      relu(c z) and step(c z), c a number, restrict z to one
//                     side, and E[step(z) z^m] = E[|z|^m] / 2
//                     and E[step(c0 + c1 z)], E[relu(c0 + c1 z)] by the normal CDF
//   - delta:          E[g(z) delta(c0 + c1 z)] = g(z0) p(z0) / |c1|, z0 = -c0/c1
//   - odd integrands: E[f] = 0 when f(-z) = -f(z)
//   - Stein's lemma:  E[z g(z)] = q E[g'(z)], used when the right side closes
// Variances are assumed to keep the expectations finite (1 - 2 c2 q > 0).

#define CC_GAUSS_DEPTH 8
#define CC_GAUSS_SIZE 300 // bodies larger than this are not expanded or differentiated

// Does f hold an expectation that depends on var? No rule sees inside one.
static bool cc_has_open_gauss(const ExprArena* a, ExprIndex f, const char* var) {
    for (ExprIndex k = expr_start(a, f); k <= f; k++)
        if (cc_is(a, k, EXPR_GAUSS) && !cc_free_of(a, k, var)) return true;
    return false;
}

static ExprIndex cc_mul2(ExprArena* a, ExprIndex x, ExprIndex y) {
    ExprIndex p[2];
    p[0] = x;
    p[1] = y;
    return cc_canon_mul(a, p, 2);
}

static ExprIndex cc_mul3(ExprArena* a, ExprIndex x, ExprIndex y, ExprIndex z) {
    ExprIndex p[3];
    p[0] = x;
    p[1] = y;
    p[2] = z;
    return cc_canon_mul(a, p, 3);
}

static ExprIndex cc_add2(ExprArena* a, ExprIndex x, ExprIndex y) {
    ExprIndex p[2];
    p[0] = x;
    p[1] = y;
    return cc_canon_add(a, p, 2);
}

// x^(n/d) for simplified x
static ExprIndex cc_powq(ExprArena* a, ExprIndex x, long n, unsigned long d) {
    size_t mark = expr_mark(a);
    ExprIndex e = cc_push_num_si(a, n, d);
    return expr_keep(a, mark, cc_simplify_pow(a, x, e));
}

// f(x), simplified, for simplified x
static ExprIndex cc_apply(ExprArena* a, FuncType f, ExprIndex x) {
    size_t mark = expr_mark(a);
    expr_copy(a, x);
    return expr_keep(a, mark, cc_simplify(a, cc_push_node(a, EXPR_FUNC, f)));
}

// Power of var in the factor f: n for var^n (n >= 1), 0 when f is free of var,
// -1 otherwise.
static long cc_var_power(const ExprArena* a, ExprIndex f, const char* var) {
    long n;
    if (cc_is_var(a, f, var)) return 1;
    if (cc_is(a, f, EXPR_POW) && cc_is_var(a, expr_child(a, f, 0), var) && cc_small_int(a, f - 1, &n) && n >= 1)
        return n;
    return cc_free_of(a, f, var) ? 0 : -1;
}

// Coefficients c[0..deg] of u as a polynomial in var of degree at most deg
// (deg <= 2), pushed on the stack. False, with the stack unchanged, if u is not
// such a polynomial.
static bool cc_poly_coeffs(ExprArena* a, ExprIndex u, const char* var, int deg, ExprIndex* c) {
    size_t mark = expr_mark(a);
    ExprIndex X = expr_expand(a, u);
    ExprIndex tbuf[CC_KIDS_INLINE];
    uint32_t nt = 1;
    ExprIndex* terms = tbuf;
    if (cc_is(a, X, EXPR_ADD)) terms = cc_kids(a, X, &nt, tbuf);
    else tbuf[0] = X;
    ExprIndex* by[3] = {NULL, NULL, NULL};
    uint32_t cnt[3] = {0, 0, 0};
    for (int d = 0; d <= deg; d++) by[d] = (ExprIndex*)cc_alloc(nt, sizeof(ExprIndex));
    bool ok = true;
    for (uint32_t k = 0; k < nt && ok; k++) {
        ExprIndex fbuf[CC_KIDS_INLINE];
        uint32_t nf = 1;
        ExprIndex* fs = fbuf;
        if (cc_is(a, terms[k], EXPR_MUL)) fs = cc_kids(a, terms[k], &nf, fbuf);
        else fbuf[0] = terms[k];
        ExprIndex* coef = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
        uint32_t nc = 0;
        long d = 0;
        for (uint32_t j = 0; j < nf && ok; j++) {
            long p = cc_var_power(a, fs[j], var);
            if (p < 0) ok = false;
            else if (p == 0) coef[nc++] = fs[j];
            else d += p;
        }
        if (ok && d > deg) ok = false;
        if (ok) by[d][cnt[d]++] = nc == 0 ? cc_push_num_si(a, 1, 1) : nc == 1 ? coef[0] : cc_canon_mul(a, coef, nc);
        free(coef);
        cc_kids_free(fs, fbuf);
    }
    cc_kids_free(terms, tbuf);
    for (int d = 0; d <= deg; d++) {
        if (ok) c[d] = cnt[d] == 0 ? cc_push_num_si(a, 0, 1) : cnt[d] == 1 ? by[d][0] : cc_canon_add(a, by[d], cnt[d]);
        free(by[d]);
    }
    if (!ok) expr_reset(a, mark);
    return ok;
}

// Is f odd in var, f(-var) = -f(var)?
static bool cc_is_odd(ExprArena* a, ExprIndex f, const char* var) {
    size_t mark = expr_mark(a);
    ExprIndex neg = cc_mul2(a, cc_push_num_si(a, -1, 1), expr_symbol(a, var));
    ExprIndex r = cc_replace(a, f, &var, &neg, 1);
    bool odd = r != INVALID_INDEX && cc_is_num_si(a, cc_add2(a, f, cc_simplify(a, r)), 0);
    expr_reset(a, mark);
    return odd;
}

// E[z^n] = (n-1)!! Q^(n/2), 0 for odd n
static ExprIndex cc_moment(ExprArena* a, long n, ExprIndex Q) {
    if (n % 2) return cc_push_num_si(a, 0, 1);
    size_t mark = expr_mark(a);
    mpq_t c;
    mpq_init(c);
    mpq_set_ui(c, 1, 1);
    for (long k = n - 1; k > 1; k -= 2) mpz_mul_ui(mpq_numref(c), mpq_numref(c), (unsigned long)k);
    ExprIndex cn = expr_number_mpq(a, c);
    mpq_clear(c);
    return expr_keep(a, mark, cc_mul2(a, cn, cc_powq(a, Q, n, 2)));
}

// E[|z|^m]: the even moments, and 2^j j! sqrt(2/pi) Q^(m/2) for m = 2j + 1
static ExprIndex cc_abs_moment(ExprArena* a, long m, ExprIndex Q) {
    if (m % 2 == 0) return cc_moment(a, m, Q);
    size_t mark = expr_mark(a);
    mpq_t c;
    mpq_init(c);
    mpq_set_ui(c, 1, 1);
    for (long k = 1; 2 * k < m; k++) mpz_mul_ui(mpq_numref(c), mpq_numref(c), (unsigned long)(2 * k));
    ExprIndex ops[4];
    ops[0] = expr_number_mpq(a, c);
    mpq_clear(c);
    ops[1] = cc_powq(a, cc_push_num_si(a, 2, 1), 1, 2);
    ops[2] = cc_powq(a, expr_pi(a), -1, 2);
    ops[3] = cc_powq(a, Q, m, 2);
    return expr_keep(a, mark, cc_canon_mul(a, ops, 4));
}

typedef struct {
    ExprIndex arg; // argument of the function
    long k;        // power of the factor
    FuncType f;
    uint32_t at;   // position among the factors
} CcGaussFactor;

// Reweighting by the factor exp(u), u quadratic in var; rest = the other factors.
static ExprIndex cc_gauss_reweight(ExprArena* a, ExprIndex Q, ExprIndex u, const ExprIndex* rest, uint32_t nrest,
                                   const char* var, int depth) {
    ExprIndex c[3];
    if (!cc_poly_coeffs(a, u, var, 2, c)) return INVALID_INDEX;
    ExprIndex sc = cc_add2(a, cc_push_num_si(a, 1, 1), cc_mul3(a, cc_push_num_si(a, -2, 1), c[2], Q));
    ExprIndex q2 = cc_mul2(a, Q, cc_powq(a, sc, -1, 1));
    ExprIndex expo = cc_add2(a, c[0], cc_mul3(a, cc_push_num_si(a, 1, 2), cc_powq(a, c[1], 2, 1), q2));
    ExprIndex pre = cc_mul2(a, cc_powq(a, sc, -1, 2), cc_apply(a, FUNC_EXP, expo));
    if (nrest == 0) return pre;
    ExprIndex R = nrest == 1 ? rest[0] : cc_canon_mul(a, rest, nrest);
    ExprIndex shift = cc_add2(a, expr_symbol(a, var), cc_mul2(a, c[1], q2));
    ExprIndex Rs = cc_replace(a, R, &var, &shift, 1);
    if (Rs == INVALID_INDEX) return INVALID_INDEX;
    ExprIndex e = cc_gauss(a, q2, cc_simplify(a, Rs), var, depth + 1, true);
    return e == INVALID_INDEX ? INVALID_INDEX : cc_mul2(a, pre, e);
}

// var^n times relu and step factors of c var, c a number
static ExprIndex cc_gauss_half(ExprArena* a, ExprIndex Q, long n, const CcGaussFactor* h, uint32_t nh, const char* var) {
    int side = 0;
    bool mixed = false;
    long m = n;
    mpq_t scale;
    mpq_init(scale);
    mpq_set_ui(scale, 1, 1);
    ExprIndex r = INVALID_INDEX;
    uint32_t k;
    for (k = 0; k < nh; k++) {
        ExprIndex c[2];
        if (!cc_poly_coeffs(a, h[k].arg, var, 1, c) || !cc_is_num_si(a, c[0], 0) || !cc_is(a, c[1], EXPR_NUMBER))
            break;
        int sg = mpq_sgn(*cc_num(a, c[1]));
        if (side && sg != side) mixed = true;
        side = sg;
        if (h[k].f == FUNC_RELU) { // relu(c z)^p = |c|^p |z|^p on its side
            mpq_t p;
            mpq_init(p);
            mpq_abs(p, *cc_num(a, c[1]));
            for (long j = 0; j < h[k].k; j++) mpq_mul(scale, scale, p);
            mpq_clear(p);
            m += h[k].k;
        }
    }
    if (k < nh && nh == 1 && n == 0 && (h[0].f == FUNC_STEP || h[0].k == 1)) {
        // one step or relu of c0 + c1 z, which is N(c0, s^2) with s^2 = c1^2 Q:
        // E[step] = (1 + erf(c0 / sqrt(2 s^2))) / 2, E[relu] = c0 E[step] + sqrt(s^2 / (2 pi)) exp(-c0^2 / (2 s^2))
        // Square roots are taken factor by factor, |c1| = (c1^2)^(1/2), so that
        // terms from different rules combine.
        ExprIndex c[2];
        if (cc_poly_coeffs(a, h[0].arg, var, 1, c) && !cc_is_num_si(a, c[1], 0)) {
            ExprIndex c1sq = cc_powq(a, c[1], 2, 1);
            ExprIndex ops[4];
            ops[0] = c[0];
            ops[1] = cc_powq(a, c1sq, -1, 2);
            ops[2] = cc_powq(a, cc_push_num_si(a, 2, 1), -1, 2);
            ops[3] = cc_powq(a, Q, -1, 2);
            ExprIndex x = cc_canon_mul(a, ops, 4);
            r = cc_mul2(a, cc_push_num_si(a, 1, 2), cc_add2(a, cc_push_num_si(a, 1, 1), cc_apply(a, FUNC_ERF, x)));
            if (h[0].f == FUNC_RELU) {
                ExprIndex e = cc_mul3(a, cc_push_num_si(a, -1, 2), cc_powq(a, c[0], 2, 1),
                                      cc_mul2(a, cc_powq(a, c1sq, -1, 1), cc_powq(a, Q, -1, 1)));
                ExprIndex g[5];
                g[0] = cc_powq(a, c1sq, 1, 2);
                g[1] = cc_powq(a, cc_push_num_si(a, 2, 1), -1, 2);
                g[2] = cc_powq(a, expr_pi(a), -1, 2);
                g[3] = cc_powq(a, Q, 1, 2);
                g[4] = cc_apply(a, FUNC_EXP, e);
                r = cc_add2(a, cc_mul2(a, c[0], r), cc_canon_mul(a, g, 5));
            }
        }
    }
    if (k == nh) {
        if (mixed) { // the two half lines only meet at 0
            r = cc_push_num_si(a, 0, 1);
        } else { // left side: substitute z -> -z, which flips z^n
            mpq_t half;
            mpq_init(half);
            mpq_set_si(half, side < 0 && n % 2 ? -1 : 1, 2);
            mpq_mul(scale, scale, half);
            mpq_clear(half);
            r = cc_mul2(a, expr_number_mpq(a, scale), cc_abs_moment(a, m, Q));
        }
    }
    mpq_clear(scale);
    return r;
}

// The factors fs with fs[at] = delta(c0 + c1 var), c1 != 0: the other factors at
// z0 = -c0/c1, times the density there over |c1|.
static ExprIndex cc_gauss_delta(ExprArena* a, ExprIndex Q, const ExprIndex* fs, uint32_t nf, uint32_t at,
                                const char* var) {
    ExprIndex c[2];
    if (!cc_poly_coeffs(a, fs[at] - 1, var, 1, c) || cc_is_num_si(a, c[1], 0)) return INVALID_INDEX;
    ExprIndex z0 = cc_mul3(a, cc_push_num_si(a, -1, 1), c[0], cc_powq(a, c[1], -1, 1));
    ExprIndex ops[6];
    ops[0] = cc_powq(a, cc_powq(a, c[1], 2, 1), -1, 2); // 1/|c1|
    ops[1] = cc_powq(a, cc_push_num_si(a, 2, 1), -1, 2);
    ops[2] = cc_powq(a, expr_pi(a), -1, 2);
    ops[3] = cc_powq(a, Q, -1, 2);
    ops[4] = cc_apply(a, FUNC_EXP, cc_mul3(a, cc_push_num_si(a, -1, 2), cc_powq(a, z0, 2, 1), cc_powq(a, Q, -1, 1)));
    ops[5] = cc_push_num_si(a, 1, 1);
    if (nf > 1) {
        ExprIndex* rest = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
        uint32_t nr = 0;
        for (uint32_t k = 0; k < nf; k++)
            if (k != at) rest[nr++] = fs[k];
        ExprIndex R = nr == 1 ? rest[0] : cc_canon_mul(a, rest, nr);
        free(rest);
        ExprIndex Rz = cc_replace(a, R, &var, &z0, 1);
        if (Rz == INVALID_INDEX) return INVALID_INDEX;
        ops[5] = cc_simplify(a, Rz);
    }
    return cc_canon_mul(a, ops, 6);
}

// Products of erf factors with arguments linear in var
static ExprIndex cc_gauss_erf(ExprArena* a, ExprIndex Q, const CcGaussFactor* e, uint32_t ne, const char* var) {
    ExprIndex c[2], d[2];
    if (ne == 1 && e[0].k == 1) { // erf(c0 / sqrt(1 + 2 c1^2 Q))
        if (!cc_poly_coeffs(a, e[0].arg, var, 1, c)) return INVALID_INDEX;
        ExprIndex s = cc_add2(a, cc_push_num_si(a, 1, 1), cc_mul3(a, cc_push_num_si(a, 2, 1), cc_powq(a, c[1], 2, 1), Q));
        return cc_apply(a, FUNC_ERF, cc_mul2(a, c[0], cc_powq(a, s, -1, 2)));
    }
    bool square = ne == 1 && e[0].k == 2, pair = ne == 2 && e[0].k == 1 && e[1].k == 1;
    if (!square && !pair) return INVALID_INDEX;
    if (!cc_poly_coeffs(a, e[0].arg, var, 1, c) || !cc_is_num_si(a, c[0], 0)) return INVALID_INDEX;
    if (pair) {
        if (!cc_poly_coeffs(a, e[1].arg, var, 1, d) || !cc_is_num_si(a, d[0], 0)) return INVALID_INDEX;
    } else {
        d[1] = c[1];
    }
    ExprIndex ops[5];
    ops[0] = cc_push_num_si(a, 2, 1);
    ops[1] = c[1];
    ops[2] = d[1];
    ops[3] = Q;
    ops[4] = cc_powq(a, cc_add2(a, cc_push_num_si(a, 1, 1),
                                cc_mul3(a, cc_push_num_si(a, 2, 1), cc_powq(a, c[1], 2, 1), Q)), -1, 2);
    ExprIndex x = cc_canon_mul(a, ops, 5);
    x = cc_mul2(a, x, cc_powq(a, cc_add2(a, cc_push_num_si(a, 1, 1),
                                         cc_mul3(a, cc_push_num_si(a, 2, 1), cc_powq(a, d[1], 2, 1), Q)), -1, 2));
    return cc_mul3(a, cc_push_num_si(a, 2, 1), cc_powq(a, expr_pi(a), -1, 1), cc_apply(a, FUNC_ASIN, x));
}

// Closed form of E[D] for D a product of factors that all depend on var, or
// INVALID_INDEX (stack unchanged).
static ExprIndex cc_gauss_closed(ExprArena* a, ExprIndex Q, ExprIndex D, const char* var, int depth) {
    if (depth > CC_GAUSS_DEPTH) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex fbuf[CC_KIDS_INLINE];
    uint32_t nf = 1;
    ExprIndex* fs = fbuf;
    if (cc_is(a, D, EXPR_MUL)) fs = cc_kids(a, D, &nf, fbuf);
    else fbuf[0] = D;

    long n = 0;            // power of var
    long iexp = -1;        // position of the exp factor
    uint32_t nother = 0;   // factors no rule knows
    CcGaussFactor* erfs = (CcGaussFactor*)cc_alloc(nf, sizeof(CcGaussFactor));
    CcGaussFactor* halves = (CcGaussFactor*)cc_alloc(nf, sizeof(CcGaussFactor));
    uint32_t nerf = 0, nhalf = 0;
    long idelta = -1, ndelta = 0;
    for (uint32_t k = 0; k < nf; k++) {
        ExprIndex base = fs[k];
        long p = 1;
        if (cc_is(a, base, EXPR_POW) && cc_small_int(a, base - 1, &p) && p >= 1) base = expr_child(a, base, 0);
        else p = 1;
        FuncType f = cc_is(a, base, EXPR_FUNC) ? (FuncType)cc_node(a, base)->ctx : FUNC_SIN;
        CcGaussFactor g;
        g.arg = base - 1;
        g.k = p;
        g.f = f;
        g.at = k;
        if (cc_is_var(a, base, var)) n += p;
        else if (!cc_is(a, base, EXPR_FUNC)) nother++;
        else if (f == FUNC_EXP && p == 1 && iexp < 0) iexp = k;
        else if (f == FUNC_ERF) erfs[nerf++] = g;
        else if (f == FUNC_RELU || f == FUNC_STEP) halves[nhalf++] = g;
        else if (f == FUNC_DELTA) {
            ndelta++;
            if (p == 1) idelta = k;
        } else nother++;
    }

    ExprIndex r = INVALID_INDEX;
    bool small = expr_size(a, D) <= CC_GAUSS_SIZE;
    if (cc_has_open_gauss(a, D, var)) {
        if (cc_is_odd(a, D, var)) r = cc_push_num_si(a, 0, 1);
    } else if (ndelta) {
        if (ndelta == 1 && idelta >= 0) r = cc_gauss_delta(a, Q, fs, nf, (uint32_t)idelta, var);
    } else if (iexp >= 0) {
        ExprIndex* rest = (ExprIndex*)cc_alloc(nf, sizeof(ExprIndex));
        uint32_t nrest = 0;
        for (uint32_t k = 0; k < nf; k++)
            if ((long)k != iexp) rest[nrest++] = fs[k];
        if (small || nrest == 0) r = cc_gauss_reweight(a, Q, fs[iexp] - 1, rest, nrest, var, depth);
        free(rest);
    } else if (nerf == 0 && nhalf == 0 && nother == 0) {
        r = cc_moment(a, n, Q);
    } else {
        if (nhalf && !nerf && !nother) r = cc_gauss_half(a, Q, n, halves, nhalf, var);
        if (r == INVALID_INDEX && nerf && !nhalf && !nother && n == 0) r = cc_gauss_erf(a, Q, erfs, nerf, var);
        if (r == INVALID_INDEX && cc_is_odd(a, D, var)) r = cc_push_num_si(a, 0, 1);
        if (r == INVALID_INDEX && n >= 1 && small) { // Stein: E[z g] = Q E[g']
            ExprIndex g = cc_mul2(a, D, cc_powq(a, expr_symbol(a, var), -1, 1));
            ExprIndex dg = cc_diff(a, g, var);
            ExprIndex e = dg == INVALID_INDEX ? INVALID_INDEX
                                              : cc_gauss(a, Q, cc_simplify(a, dg), var, depth + 1, true);
            if (e != INVALID_INDEX) r = cc_mul2(a, Q, e);
        }
    }
    free(erfs);
    free(halves);
    cc_kids_free(fs, fbuf);
    if (r == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    return expr_keep(a, mark, r);
}

// E[var ~ N(0, Q)](F) for simplified Q and F, simplified. Parts without a
// closed form stay expectation nodes, or make the result INVALID_INDEX (stack
// unchanged) when strict.
static ExprIndex cc_gauss(ExprArena* a, ExprIndex Q, ExprIndex F, const char* var, int depth, bool strict) {
    size_t mark = expr_mark(a);
    if (cc_free_of(a, F, var)) return expr_copy(a, F);
    if (cc_is_num_si(a, Q, 0)) { // a point mass at 0
        ExprIndex zero = cc_push_num_si(a, 0, 1);
        ExprIndex r = cc_replace(a, F, &var, &zero, 1);
        if (r != INVALID_INDEX) return expr_keep(a, mark, cc_simplify(a, r));
        expr_reset(a, mark);
    }
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    if (cc_is(a, F, EXPR_ADD)) {
        ExprIndex* ts = cc_kids(a, F, &n, buf);
        ExprIndex* rs = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
        bool ok = true;
        for (uint32_t k = 0; k < n && ok; k++) {
            rs[k] = cc_gauss(a, Q, ts[k], var, depth, strict);
            ok = rs[k] != INVALID_INDEX;
        }
        ExprIndex r = ok ? cc_canon_add(a, rs, n) : INVALID_INDEX;
        free(rs);
        cc_kids_free(ts, buf);
        if (!ok) {
            expr_reset(a, mark);
            return INVALID_INDEX;
        }
        return expr_keep(a, mark, r);
    }
    if (cc_is(a, F, EXPR_MUL)) { // factors free of var come out
        ExprIndex* fs = cc_kids(a, F, &n, buf);
        ExprIndex* out = (ExprIndex*)cc_alloc(n + 1, sizeof(ExprIndex));
        ExprIndex* dep = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
        uint32_t nfree = 0, ndep = 0;
        for (uint32_t k = 0; k < n; k++) {
            if (cc_free_of(a, fs[k], var)) out[nfree++] = fs[k];
            else dep[ndep++] = fs[k];
        }
        ExprIndex r = INVALID_INDEX;
        if (nfree) {
            ExprIndex D = ndep == 1 ? dep[0] : cc_canon_mul(a, dep, ndep);
            out[nfree] = cc_gauss(a, Q, D, var, depth, strict);
            if (out[nfree] != INVALID_INDEX) r = cc_canon_mul(a, out, nfree + 1);
        }
        free(out);
        free(dep);
        cc_kids_free(fs, buf);
        if (nfree) {
            if (r == INVALID_INDEX) expr_reset(a, mark);
            return r == INVALID_INDEX ? INVALID_INDEX : expr_keep(a, mark, r);
        }
    }
    ExprIndex r = cc_gauss_closed(a, Q, F, var, depth);
    if (r != INVALID_INDEX) return expr_keep(a, mark, r);
    if (depth < CC_GAUSS_DEPTH && expr_size(a, F) <= CC_GAUSS_SIZE && !cc_has_open_gauss(a, F, var)) {
        // a polynomial hidden in powers of sums
        ExprIndex X = expr_expand(a, F);
        if (expr_compare(a, X, F) != 0) {
            r = cc_gauss(a, Q, X, var, depth + 1, strict);
            if (r != INVALID_INDEX) return expr_keep(a, mark, r);
        }
    }
    expr_reset(a, mark);
    if (strict) return INVALID_INDEX;
    expr_copy(a, Q);
    expr_copy(a, F);
    return cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, var));
}

ExprIndex expr_expectation(ExprArena* a, ExprIndex f, const char* var, ExprIndex q) {
    if (f == INVALID_INDEX || q == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    expr_copy(a, q);
    expr_copy(a, f);
    ExprIndex g = cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, var));
    return cc_finish(a, mark, cc_simplify(a, g));
}

ExprIndex expr_expectation2(ExprArena* a, ExprIndex f, const char* z1, const char* z2,
                            ExprIndex q11, ExprIndex q12, ExprIndex q22) {
    if (f == INVALID_INDEX || q11 == INVALID_INDEX || q12 == INVALID_INDEX || q22 == INVALID_INDEX)
        return INVALID_INDEX;
    size_t mark = expr_mark(a);
    // z2 = (q12/q11) z1 + w with w ~ N(0, q22 - q12^2/q11) independent of z1;
    // w reuses the name z2.
    expr_copy(a, q12);
    expr_copy(a, q11);
    cc_push_num_si(a, -1, 1);
    cc_push_node(a, EXPR_POW, 0);
    expr_symbol(a, z1);
    cc_push_node(a, EXPR_MUL, 3);
    expr_symbol(a, z2);
    ExprIndex shift = cc_push_node(a, EXPR_ADD, 2);
    ExprIndex root = expr_copy(a, q11);
    expr_copy(a, q22);
    cc_push_num_si(a, -1, 1);
    expr_copy(a, q12);
    cc_push_num_si(a, 2, 1);
    cc_push_node(a, EXPR_POW, 0);
    expr_copy(a, q11);
    cc_push_num_si(a, -1, 1);
    cc_push_node(a, EXPR_POW, 0);
    cc_push_node(a, EXPR_MUL, 3);
    cc_push_node(a, EXPR_ADD, 2);
    if (cc_replace(a, f, &z2, &shift, 1) == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z2));
    root = cc_push_node(a, EXPR_GAUSS, cc_new_sym(a, z1));
    return cc_finish(a, mark, cc_simplify(a, root));
}

//-----------------------------------------------
// Moments and cumulants
//-----------------------------------------------

static ExprIndex cc_matrix_arg(ExprArena* a, ExprIndex M, const char* who);
static uint32_t cc_vector_len(const ExprArena* a, ExprIndex v, const char* who);

// Pushes the number sign * C(n, k).
static ExprIndex cc_push_binom(ExprArena* a, unsigned long n, unsigned long k, int sign) {
    uint32_t slot = cc_new_num(a);
    mpq_ptr q = cc_numslot(a, slot);
    mpz_bin_uiui(mpq_numref(q), n, k);
    if (sign < 0) mpq_neg(q, q);
    return cc_push_node(a, EXPR_NUMBER, slot);
}

ExprIndex expr_egf_coeffs(ExprArena* a, ExprIndex f, const char* var, uint32_t n) {
    if (f == INVALID_INDEX) return INVALID_INDEX;
    if (n >= 0xFFFFu) cc_die("expr_egf_coeffs: n must be below 65535");
    size_t mark = expr_mark(a);
    ExprIndex d = cc_simplify(a, f);
    if (cc_is(a, d, EXPR_MATRIX)) cc_die("expr_egf_coeffs: expected a scalar");
    ExprIndex* c = (ExprIndex*)cc_alloc((size_t)n + 1, sizeof(ExprIndex));
    for (uint32_t k = 0; k <= n; k++) {
        if (k > 0) d = expr_simplify(a, expr_differentiate(a, d, var));
        ExprIndex zero = cc_push_num_si(a, 0, 1);
        ExprIndex at0 = d == INVALID_INDEX ? INVALID_INDEX : cc_replace(a, d, &var, &zero, 1);
        c[k] = expr_expand(a, at0);
        if (c[k] == INVALID_INDEX) {
            free(c);
            expr_reset(a, mark);
            return INVALID_INDEX;
        }
    }
    for (uint32_t k = 0; k <= n; k++) expr_copy(a, c[k]);
    free(c);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n + 1, 1)));
}

// Both directions of M = exp K on EGF coefficients, from M' = K' M:
//     m_j = sum_{k=1}^{j} C(j-1, k-1) kappa_k m_{j-k}.
// Towards cumulants the k = j term, kappa_j m_0, is solved for.
static ExprIndex cc_egf_convert(ExprArena* a, ExprIndex v, bool to_cumulants, const char* who) {
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, v, who);
    uint32_t n = cc_vector_len(a, s, who) - 1;
    ExprIndex* in = cc_entries(a, s);
    ExprIndex* out = (ExprIndex*)cc_alloc((size_t)n + 1, sizeof(ExprIndex));
    expr_copy(a, in[0]);
    out[0] = cc_simplify(a, cc_push_node(a, EXPR_FUNC, to_cumulants ? FUNC_LOG : FUNC_EXP));
    const ExprIndex* m = to_cumulants ? in : out;
    const ExprIndex* kappa = to_cumulants ? out : in;
    for (uint32_t j = 1; j <= n; j++) {
        uint32_t terms = 0;
        if (to_cumulants) {
            expr_copy(a, in[j]);
            terms++;
        }
        uint32_t kmax = to_cumulants ? j - 1 : j;
        for (uint32_t k = 1; k <= kmax; k++) {
            cc_push_binom(a, j - 1, k - 1, to_cumulants ? -1 : 1);
            expr_copy(a, kappa[k]);
            expr_copy(a, m[j - k]);
            cc_push_node(a, EXPR_MUL, 3);
            terms++;
        }
        ExprIndex sum = terms == 1 ? a->used - 1 : cc_push_node(a, EXPR_ADD, terms);
        if (to_cumulants) { // divide by m_0
            expr_copy(a, m[0]);
            cc_push_num_si(a, -1, 1);
            cc_push_node(a, EXPR_POW, 0);
            sum = cc_push_node(a, EXPR_MUL, 2);
        }
        out[j] = expr_expand(a, sum);
    }
    for (uint32_t j = 0; j <= n; j++) expr_copy(a, out[j]);
    free(in);
    free(out);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n + 1, 1)));
}

ExprIndex expr_moments_to_cumulants(ExprArena* a, ExprIndex m) {
    if (m == INVALID_INDEX) return INVALID_INDEX;
    return cc_egf_convert(a, m, true, "expr_moments_to_cumulants");
}

ExprIndex expr_cumulants_to_moments(ExprArena* a, ExprIndex kappa) {
    if (kappa == INVALID_INDEX) return INVALID_INDEX;
    return cc_egf_convert(a, kappa, false, "expr_cumulants_to_moments");
}

ExprIndex expr_hermite(ExprArena* a, uint32_t n, ExprIndex x, ExprIndex q) {
    if (x == INVALID_INDEX || q == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex prev = cc_push_num_si(a, 1, 1); // :x^0:
    if (n == 0) return cc_finish(a, mark, prev);
    ExprIndex cur = expr_expand(a, x);        // :x^1:
    for (uint32_t k = 1; k < n; k++) {        // :x^(k+1): = x :x^k: - k q :x^(k-1):
        expr_copy(a, x);
        expr_copy(a, cur);
        cc_push_node(a, EXPR_MUL, 2);
        cc_push_num_si(a, -(long)k, 1);
        expr_copy(a, q);
        expr_copy(a, prev);
        cc_push_node(a, EXPR_MUL, 3);
        ExprIndex next = expr_expand(a, cc_push_node(a, EXPR_ADD, 2));
        prev = cur;
        cur = next;
    }
    return cc_finish(a, mark, cur);
}

//-----------------------------------------------
// Vectors and matrices
//-----------------------------------------------

static void cc_die_shapes(const char* what, const ExprArena* a, ExprIndex x, ExprIndex y) {
    fprintf(stderr, "cymcalc: %s: %ux%u and %ux%u\n", what,
            cc_rows(a, x), cc_cols(a, x), cc_rows(a, y), cc_cols(a, y));
    exit(1);
}

static ExprIndex cc_push_identity(ExprArena* a, uint32_t n) {
    for (uint32_t i = 0; i < n; i++)
        for (uint32_t j = 0; j < n; j++) cc_push_num_si(a, i == j, 1);
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n, n));
}

// Sum of simplified operands, all of them matrices of one shape.
static ExprIndex cc_mat_sum(ExprArena* a, const ExprIndex* ops, size_t n) {
    for (size_t k = 0; k < n; k++)
        if (!cc_is(a, ops[k], EXPR_MATRIX)) cc_die("cannot add a scalar and a matrix");
    for (size_t k = 1; k < n; k++)
        if (cc_node(a, ops[k])->ctx != cc_node(a, ops[0])->ctx)
            cc_die_shapes("matrix sum shape mismatch", a, ops[0], ops[k]);
    uint32_t r = cc_rows(a, ops[0]), c = cc_cols(a, ops[0]);
    ExprIndex** ent = (ExprIndex**)cc_alloc(n, sizeof(ExprIndex*));
    ExprIndex* list = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    for (size_t k = 0; k < n; k++) ent[k] = cc_entries(a, ops[k]);
    for (size_t idx = 0; idx < (size_t)r * c; idx++) {
        for (size_t k = 0; k < n; k++) list[k] = ent[k][idx];
        cc_canon_add(a, list, n); // each entry lands right after the previous one
    }
    for (size_t k = 0; k < n; k++) free(ent[k]);
    free(ent);
    free(list);
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(r, c));
}

static ExprIndex cc_mat_mul2(ExprArena* a, ExprIndex A, ExprIndex B) {
    if (cc_cols(a, A) != cc_rows(a, B)) cc_die_shapes("matrix product shape mismatch", a, A, B);
    uint32_t ra = cc_rows(a, A), ca = cc_cols(a, A), cb = cc_cols(a, B);
    ExprIndex* ea = cc_entries(a, A);
    ExprIndex* eb = cc_entries(a, B);
    ExprIndex* terms = (ExprIndex*)cc_alloc(ca, sizeof(ExprIndex));
    for (uint32_t i = 0; i < ra; i++) {
        for (uint32_t j = 0; j < cb; j++) {
            size_t m = expr_mark(a);
            for (uint32_t l = 0; l < ca; l++) {
                ExprIndex pair[2];
                pair[0] = ea[(size_t)i * ca + l];
                pair[1] = eb[(size_t)l * cb + j];
                terms[l] = cc_canon_mul(a, pair, 2);
            }
            expr_keep(a, m, cc_canon_add(a, terms, ca));
        }
    }
    free(ea);
    free(eb);
    free(terms);
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(ra, cb));
}

static ExprIndex cc_mat_scale(ExprArena* a, ExprIndex s, ExprIndex M) {
    ExprIndex* ent = cc_entries(a, M);
    uint32_t n = expr_arity(a, M);
    for (uint32_t k = 0; k < n; k++) {
        ExprIndex pair[2];
        pair[0] = s;
        pair[1] = ent[k];
        cc_canon_mul(a, pair, 2);
    }
    free(ent);
    return cc_push_node(a, EXPR_MATRIX, cc_node(a, M)->ctx);
}

// Product of simplified operands, some of them matrices. Scalars commute;
// matrices are multiplied in the order they appear.
static ExprIndex cc_mat_product(ExprArena* a, const ExprIndex* ops, size_t n) {
    CcList scalars = {NULL, 0, 0}, mats = {NULL, 0, 0};
    for (size_t k = 0; k < n; k++) cc_list_push(cc_is(a, ops[k], EXPR_MATRIX) ? &mats : &scalars, ops[k]);
    ExprIndex M = mats.items[0];
    for (size_t k = 1; k < mats.n; k++) M = cc_mat_mul2(a, M, mats.items[k]);
    if (scalars.n) {
        ExprIndex s = cc_canon_mul(a, scalars.items, scalars.n);
        if (!cc_is_num_si(a, s, 1)) M = cc_mat_scale(a, s, M);
    }
    cc_list_free(&scalars);
    cc_list_free(&mats);
    return M;
}

static ExprIndex cc_inverse(ExprArena* a, ExprIndex M);

static ExprIndex cc_mat_power(ExprArena* a, ExprIndex B, ExprIndex X) {
    if (cc_is(a, X, EXPR_MATRIX)) cc_die("cannot raise to a matrix power");
    long n;
    if (!cc_small_int(a, X, &n)) cc_die("matrix powers need an integer exponent");
    if (cc_rows(a, B) != cc_cols(a, B)) cc_die_shapes("power of a non-square matrix", a, B, B);
    if (n == 0) return cc_push_identity(a, cc_rows(a, B));
    if (n < 0) {
        B = cc_inverse(a, B);
        if (B == INVALID_INDEX) cc_die("negative power of a singular matrix");
        n = -n;
    }
    ExprIndex result = INVALID_INDEX, base = B;
    while (n > 0) { // binary powering
        if (n & 1) result = result == INVALID_INDEX ? base : cc_mat_mul2(a, result, base);
        n >>= 1;
        if (n) base = cc_mat_mul2(a, base, base);
    }
    return result;
}

static uint32_t cc_popcount(size_t x) {
    uint32_t c = 0;
    for (; x; x &= x - 1) c++;
    return c;
}

// Determinant of a square matrix with expanded entries, by Laplace expansion
// with every minor cached by its column set: D(S) is the determinant of the
// last |S| rows restricted to the columns in S. Division-free, O(n 2^n) steps,
// and the result is expanded.
static ExprIndex cc_det(ExprArena* a, ExprIndex E) {
    size_t mark = expr_mark(a);
    uint32_t n = cc_rows(a, E);
    if (n > 24) cc_die("determinant: matrix too large");
    ExprIndex* ent = cc_entries(a, E);
    size_t N = (size_t)1 << n;
    ExprIndex* D = (ExprIndex*)cc_alloc(N, sizeof(ExprIndex));
    ExprIndex* terms = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    D[0] = cc_push_num_si(a, 1, 1);
    for (size_t S = 1; S < N; S++) {
        size_t m = expr_mark(a);
        uint32_t row = n - cc_popcount(S), nt = 0, pos = 0;
        for (uint32_t j = 0; j < n; j++) {
            if (!((S >> j) & 1)) continue;
            ExprIndex x = ent[(size_t)row * n + j], sub = D[S ^ ((size_t)1 << j)];
            if (!cc_is_num_si(a, x, 0) && !cc_is_num_si(a, sub, 0)) {
                ExprIndex fs[3];
                size_t nf = 0;
                if (pos & 1) fs[nf++] = cc_push_num_si(a, -1, 1);
                fs[nf++] = x;
                fs[nf++] = sub;
                terms[nt++] = cc_expand_product(a, fs, nf);
            }
            pos++;
        }
        D[S] = expr_keep(a, m, nt ? cc_canon_add(a, terms, nt) : cc_push_num_si(a, 0, 1));
    }
    ExprIndex r = D[N - 1];
    free(ent);
    free(D);
    free(terms);
    return expr_keep(a, mark, r);
}

// Inverse as adjugate / determinant; INVALID_INDEX when the determinant is 0.
static ExprIndex cc_inverse(ExprArena* a, ExprIndex M) {
    size_t mark = expr_mark(a);
    uint32_t n = cc_rows(a, M);
    if (n != cc_cols(a, M)) cc_die_shapes("inverse of a non-square matrix", a, M, M);
    ExprIndex E = cc_expand(a, M);
    ExprIndex d = cc_det(a, E);
    if (cc_is_num_si(a, d, 0)) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    ExprIndex dinv = cc_simplify_pow(a, d, cc_push_num_si(a, -1, 1));
    ExprIndex* ent = cc_entries(a, E);
    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t j = 0; j < n; j++) {
            // (M^-1)_ij = (-1)^(i+j) * minor_ji / det
            size_t m = expr_mark(a);
            ExprIndex minor = cc_push_num_si(a, 1, 1);
            if (n > 1) {
                for (uint32_t r = 0; r < n; r++)
                    for (uint32_t c = 0; c < n; c++)
                        if (r != j && c != i) expr_copy(a, ent[(size_t)r * n + c]);
                minor = cc_det(a, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n - 1, n - 1)));
            }
            ExprIndex fs[3];
            size_t nf = 0;
            if ((i + j) & 1) fs[nf++] = cc_push_num_si(a, -1, 1);
            fs[nf++] = minor;
            fs[nf++] = dinv;
            expr_keep(a, m, cc_canon_mul(a, fs, nf));
        }
    }
    free(ent);
    return expr_keep(a, mark, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n, n)));
}

// Simplify an argument that must be matrix-valued.
static ExprIndex cc_matrix_arg(ExprArena* a, ExprIndex M, const char* who) {
    ExprIndex s = cc_simplify(a, M);
    if (!cc_is(a, s, EXPR_MATRIX)) {
        fprintf(stderr, "cymcalc: %s: expected a matrix\n", who);
        exit(1);
    }
    return s;
}

static void cc_require_square(const ExprArena* a, ExprIndex M, const char* who) {
    if (cc_rows(a, M) != cc_cols(a, M)) {
        fprintf(stderr, "cymcalc: %s: expected a square matrix, got %ux%u\n", who, cc_rows(a, M), cc_cols(a, M));
        exit(1);
    }
}

static uint32_t cc_vector_len(const ExprArena* a, ExprIndex v, const char* who) {
    if (cc_rows(a, v) != 1 && cc_cols(a, v) != 1) {
        fprintf(stderr, "cymcalc: %s: expected a vector, got %ux%u\n", who, cc_rows(a, v), cc_cols(a, v));
        exit(1);
    }
    return cc_rows(a, v) * cc_cols(a, v);
}

// Names of the variables in a symbol or a vector of symbols (simplified).
// The strings belong to the arena; release the array with free().
static const char** cc_var_names(const ExprArena* a, ExprIndex X, uint32_t* n, const char* who) {
    ExprIndex* ent = NULL;
    ExprIndex single = X;
    if (cc_is(a, X, EXPR_MATRIX)) {
        *n = cc_vector_len(a, X, who);
        ent = cc_entries(a, X);
    } else {
        *n = 1;
    }
    const char** names = (const char**)cc_alloc(*n, sizeof(char*));
    for (uint32_t k = 0; k < *n; k++) {
        ExprIndex v = ent ? ent[k] : single;
        if (!cc_is(a, v, EXPR_SYMBOL)) {
            fprintf(stderr, "cymcalc: %s: variables must be symbols\n", who);
            exit(1);
        }
        names[k] = cc_sym(a, v);
    }
    free(ent);
    return names;
}

// Matrix of d f_i / d x_j for a simplified scalar or vector f.
static ExprIndex cc_jacobian(ExprArena* a, ExprIndex F, const char** names, uint32_t n, bool column) {
    uint32_t m = 1;
    ExprIndex* fe = NULL;
    if (cc_is(a, F, EXPR_MATRIX)) {
        m = cc_vector_len(a, F, "expr_jacobian");
        fe = cc_entries(a, F);
    }
    for (uint32_t i = 0; i < m; i++) {
        for (uint32_t j = 0; j < n; j++) {
            size_t mark = expr_mark(a);
            expr_copy(a, fe ? fe[i] : F);
            ExprIndex d = cc_push_node(a, EXPR_DIFF, cc_new_sym(a, names[j]));
            expr_keep(a, mark, cc_simplify(a, d)); // stays d/dx(...) if no rule applies
        }
    }
    free(fe);
    return cc_push_node(a, EXPR_MATRIX, column ? CC_MAT_CTX(n * m, 1) : CC_MAT_CTX(m, n));
}

//-----------------------------------------------
// Public matrix API
//-----------------------------------------------

ExprIndex expr_matrix(ExprArena* a, uint32_t rows, uint32_t cols) {
    if (rows == 0 || cols == 0 || rows > 0xFFFFu || cols > 0xFFFFu)
        cc_die("expr_matrix: rows and cols must be in 1..65535");
    uint32_t n = rows * cols;
    size_t top = a->used;
    for (uint32_t k = 0; k < n; k++) {
        if (top == 0) {
            fprintf(stderr, "expr_matrix: expected %u entries on the stack\n", n);
            exit(1);
        }
        if (cc_is(a, top - 1, EXPR_MATRIX)) cc_die("expr_matrix: matrix entries must be scalars");
        top = expr_start(a, top - 1);
    }
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(rows, cols));
}

ExprIndex expr_vector(ExprArena* a, uint32_t n) {
    return expr_matrix(a, n, 1);
}

ExprIndex expr_identity(ExprArena* a, uint32_t n) {
    if (n == 0 || n > 0xFFFFu) cc_die("expr_identity: size must be in 1..65535");
    return cc_push_identity(a, n);
}

bool expr_is_matrix(const ExprArena* a, ExprIndex e) {
    return e != INVALID_INDEX && e < a->used && cc_is(a, e, EXPR_MATRIX);
}

uint32_t expr_mat_rows(const ExprArena* a, ExprIndex m) {
    if (!expr_is_matrix(a, m)) cc_die("expr_mat_rows: not a matrix");
    return cc_rows(a, m);
}

uint32_t expr_mat_cols(const ExprArena* a, ExprIndex m) {
    if (!expr_is_matrix(a, m)) cc_die("expr_mat_cols: not a matrix");
    return cc_cols(a, m);
}

ExprIndex expr_mat_entry(const ExprArena* a, ExprIndex m, uint32_t i, uint32_t j) {
    if (!expr_is_matrix(a, m)) cc_die("expr_mat_entry: not a matrix");
    if (i >= cc_rows(a, m) || j >= cc_cols(a, m)) cc_die("expr_mat_entry: index out of range");
    return expr_child(a, m, i * cc_cols(a, m) + j);
}

ExprIndex expr_transpose(ExprArena* a, ExprIndex M) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_transpose");
    uint32_t r = cc_rows(a, s), c = cc_cols(a, s);
    ExprIndex* ent = cc_entries(a, s);
    for (uint32_t j = 0; j < c; j++)
        for (uint32_t i = 0; i < r; i++) expr_copy(a, ent[(size_t)i * c + j]);
    free(ent);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(c, r)));
}

ExprIndex expr_trace(ExprArena* a, ExprIndex M) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_trace");
    cc_require_square(a, s, "expr_trace");
    uint32_t n = cc_rows(a, s);
    ExprIndex* ent = cc_entries(a, s);
    ExprIndex* diag = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    for (uint32_t i = 0; i < n; i++) diag[i] = ent[(size_t)i * n + i];
    ExprIndex r = cc_canon_add(a, diag, n);
    free(ent);
    free(diag);
    return cc_finish(a, mark, r);
}

ExprIndex expr_det(ExprArena* a, ExprIndex M) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_det");
    cc_require_square(a, s, "expr_det");
    return cc_finish(a, mark, cc_det(a, cc_expand(a, s)));
}

ExprIndex expr_inverse(ExprArena* a, ExprIndex M) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_inverse");
    cc_require_square(a, s, "expr_inverse");
    return cc_finish(a, mark, cc_inverse(a, s));
}

ExprIndex expr_charpoly(ExprArena* a, ExprIndex M, const char* var) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_charpoly");
    cc_require_square(a, s, "expr_charpoly");
    uint32_t n = cc_rows(a, s);
    ExprIndex* ent = cc_entries(a, s);
    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t j = 0; j < n; j++) { // var * I - M
            size_t m = expr_mark(a);
            ExprIndex pair[2];
            pair[0] = cc_push_num_si(a, -1, 1);
            pair[1] = ent[(size_t)i * n + j];
            ExprIndex neg = cc_canon_mul(a, pair, 2);
            if (i == j) {
                pair[0] = expr_symbol(a, var);
                pair[1] = neg;
                neg = cc_canon_add(a, pair, 2);
            }
            expr_keep(a, m, neg);
        }
    }
    free(ent);
    ExprIndex L = cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n, n));
    return cc_finish(a, mark, cc_det(a, cc_expand(a, L)));
}

ExprIndex expr_dot(ExprArena* a, ExprIndex u, ExprIndex v) {
    if (u == INVALID_INDEX || v == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex su = cc_matrix_arg(a, u, "expr_dot");
    ExprIndex sv = cc_matrix_arg(a, v, "expr_dot");
    uint32_t n = cc_vector_len(a, su, "expr_dot");
    if (cc_vector_len(a, sv, "expr_dot") != n) cc_die_shapes("expr_dot: length mismatch", a, su, sv);
    ExprIndex* eu = cc_entries(a, su);
    ExprIndex* ev = cc_entries(a, sv);
    ExprIndex* terms = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    for (uint32_t k = 0; k < n; k++) {
        ExprIndex pair[2];
        pair[0] = eu[k];
        pair[1] = ev[k];
        terms[k] = cc_canon_mul(a, pair, 2);
    }
    ExprIndex r = cc_canon_add(a, terms, n);
    free(eu);
    free(ev);
    free(terms);
    return cc_finish(a, mark, r);
}

ExprIndex expr_cross(ExprArena* a, ExprIndex u, ExprIndex v) {
    if (u == INVALID_INDEX || v == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex su = cc_matrix_arg(a, u, "expr_cross");
    ExprIndex sv = cc_matrix_arg(a, v, "expr_cross");
    if (cc_vector_len(a, su, "expr_cross") != 3 || cc_vector_len(a, sv, "expr_cross") != 3)
        cc_die_shapes("expr_cross: expected 3-vectors", a, su, sv);
    ExprIndex* eu = cc_entries(a, su);
    ExprIndex* ev = cc_entries(a, sv);
    for (uint32_t k = 0; k < 3; k++) { // (u x v)_k = u_i v_j - u_j v_i
        uint32_t i = (k + 1) % 3, j = (k + 2) % 3;
        size_t m = expr_mark(a);
        ExprIndex p[3], terms[2];
        p[0] = eu[i];
        p[1] = ev[j];
        terms[0] = cc_canon_mul(a, p, 2);
        p[0] = cc_push_num_si(a, -1, 1);
        p[1] = eu[j];
        p[2] = ev[i];
        terms[1] = cc_canon_mul(a, p, 3);
        expr_keep(a, m, cc_canon_add(a, terms, 2));
    }
    free(eu);
    free(ev);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, cc_node(a, su)->ctx));
}

ExprIndex expr_jacobian(ExprArena* a, ExprIndex f, ExprIndex vars) {
    if (f == INVALID_INDEX || vars == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sf = cc_simplify(a, f);
    uint32_t n;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &n, "expr_jacobian");
    ExprIndex r = cc_jacobian(a, sf, names, n, false);
    free((void*)names);
    return cc_finish(a, mark, r);
}

ExprIndex expr_gradient(ExprArena* a, ExprIndex f, ExprIndex vars) {
    if (f == INVALID_INDEX || vars == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sf = cc_simplify(a, f);
    if (cc_is(a, sf, EXPR_MATRIX)) cc_die("expr_gradient: expected a scalar function");
    uint32_t n;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &n, "expr_gradient");
    ExprIndex r = cc_jacobian(a, sf, names, n, true);
    free((void*)names);
    return cc_finish(a, mark, r);
}

ExprIndex expr_hessian(ExprArena* a, ExprIndex f, ExprIndex vars) {
    if (f == INVALID_INDEX || vars == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sf = cc_simplify(a, f);
    if (cc_is(a, sf, EXPR_MATRIX)) cc_die("expr_hessian: expected a scalar function");
    uint32_t n;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &n, "expr_hessian");
    ExprIndex g = cc_jacobian(a, sf, names, n, true);
    ExprIndex r = cc_jacobian(a, g, names, n, false);
    free((void*)names);
    return cc_finish(a, mark, r);
}

void expr_eval_numeric_matrix(const ExprArena* a, ExprIndex M, double* out) {
    if (!expr_is_matrix(a, M)) cc_die("expr_eval_numeric_matrix: not a matrix (simplify first?)");
    ExprIndex* ent = cc_entries(a, M);
    uint32_t n = expr_arity(a, M);
    for (uint32_t k = 0; k < n; k++) out[k] = expr_eval_numeric(a, ent[k]);
    free(ent);
}

ExprIndex expr_hadamard(ExprArena* a, ExprIndex A, ExprIndex B) {
    if (A == INVALID_INDEX || B == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sa = cc_matrix_arg(a, A, "expr_hadamard"), sb = cc_matrix_arg(a, B, "expr_hadamard");
    if (cc_node(a, sa)->ctx != cc_node(a, sb)->ctx) cc_die_shapes("expr_hadamard shape mismatch", a, sa, sb);
    ExprIndex* ea = cc_entries(a, sa);
    ExprIndex* eb = cc_entries(a, sb);
    uint32_t n = expr_arity(a, sa);
    for (uint32_t k = 0; k < n; k++) {
        ExprIndex pair[2];
        pair[0] = ea[k];
        pair[1] = eb[k];
        cc_canon_mul(a, pair, 2); // each entry lands right after the previous one
    }
    free(ea);
    free(eb);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, cc_node(a, sa)->ctx));
}

ExprIndex expr_elementwise(ExprArena* a, ExprIndex M, FuncType f) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_elementwise");
    ExprIndex* ent = cc_entries(a, s);
    uint32_t n = expr_arity(a, s);
    for (uint32_t k = 0; k < n; k++) {
        size_t m = expr_mark(a);
        expr_copy(a, ent[k]);
        expr_keep(a, m, cc_simplify(a, cc_push_node(a, EXPR_FUNC, (uint32_t)f)));
    }
    free(ent);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, cc_node(a, s)->ctx));
}

ExprIndex expr_total(ExprArena* a, ExprIndex M) {
    if (M == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex s = cc_matrix_arg(a, M, "expr_total");
    ExprIndex* ent = cc_entries(a, s);
    ExprIndex r = cc_canon_add(a, ent, expr_arity(a, s));
    free(ent);
    return cc_finish(a, mark, r);
}

ExprIndex expr_solve_linear(ExprArena* a, ExprIndex eqs, ExprIndex vars) {
    if (eqs == INVALID_INDEX || vars == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex se = cc_simplify(a, eqs), sv = cc_simplify(a, vars);
    bool scalar = !cc_is(a, se, EXPR_MATRIX) && !cc_is(a, sv, EXPR_MATRIX);
    uint32_t n, neq = 1;
    const char** names = cc_var_names(a, sv, &n, "expr_solve_linear");
    ExprIndex* eq = &se;
    if (cc_is(a, se, EXPR_MATRIX)) {
        neq = cc_vector_len(a, se, "expr_solve_linear");
        eq = cc_entries(a, se);
    }
    if (neq != n) cc_die("expr_solve_linear: need as many equations as unknowns");

    // Coefficients d eq_i / d x_j, which must not depend on any unknown.
    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t j = 0; j < n; j++) {
            size_t m = expr_mark(a);
            expr_copy(a, eq[i]);
            ExprIndex c = cc_simplify(a, cc_push_node(a, EXPR_DIFF, cc_new_sym(a, names[j])));
            for (uint32_t k = 0; k < n; k++) {
                if (cc_contains(a, c, EXPR_SYMBOL, names[k])) {
                    fprintf(stderr, "cymcalc: expr_solve_linear: equation %u is not linear in %s\n", i + 1, names[k]);
                    exit(1);
                }
            }
            expr_keep(a, m, c);
        }
    }
    ExprIndex A = cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n, n));

    // Right-hand side: -eq_i with every unknown set to 0.
    for (uint32_t i = 0; i < n; i++) {
        size_t m = expr_mark(a);
        ExprIndex* zeros = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
        ExprIndex z = cc_push_num_si(a, 0, 1);
        for (uint32_t k = 0; k < n; k++) zeros[k] = z;
        ExprIndex r0 = cc_simplify(a, cc_replace(a, eq[i], names, zeros, n));
        free(zeros);
        ExprIndex pair[2];
        pair[0] = cc_push_num_si(a, -1, 1);
        pair[1] = r0;
        expr_keep(a, m, cc_canon_mul(a, pair, 2));
    }
    ExprIndex b = cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(n, 1));

    if (eq != &se) free(eq);
    free((void*)names);
    ExprIndex Ai = cc_inverse(a, A);
    if (Ai == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    ExprIndex x = cc_mat_mul2(a, Ai, b);
    if (scalar) x = x - 1; // the single entry
    return cc_finish(a, mark, x);
}

//-----------------------------------------------
// Polynomial bases and generators
//-----------------------------------------------

static void cc_die_who(const char* who, const char* msg) {
    fprintf(stderr, "cymcalc: %s: %s\n", who, msg);
    exit(1);
}

// Index of x in names if x is one of the variables, else -1.
static int cc_var_index(const ExprArena* a, ExprIndex x, const char** names, uint32_t n) {
    if (!cc_is(a, x, EXPR_SYMBOL)) return -1;
    for (uint32_t k = 0; k < n; k++)
        if (strcmp(cc_sym(a, x), names[k]) == 0) return (int)k;
    return -1;
}

// Splits a term of an expanded expression into a monomial in names, whose
// exponents go to e[], and a coefficient free of names, which is pushed
// (unsimplified). Returns INVALID_INDEX, pushing nothing, when the term is
// not of that form.
static ExprIndex cc_term_split(ExprArena* a, ExprIndex t, const char** names, uint32_t n, long* e) {
    size_t mark = expr_mark(a);
    for (uint32_t k = 0; k < n; k++) e[k] = 0;
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t nf = 1;
    ExprIndex* fs = buf;
    if (cc_is(a, t, EXPR_MUL)) fs = cc_kids(a, t, &nf, buf);
    else buf[0] = t;
    uint32_t ncoef = 0;
    for (uint32_t k = 0; k < nf; k++) {
        ExprIndex g = fs[k];
        int v = cc_var_index(a, g, names, n);
        long p = 1;
        if (v < 0 && cc_is(a, g, EXPR_POW) && cc_small_int(a, g - 1, &p) && p >= 1)
            v = cc_var_index(a, expr_child(a, g, 0), names, n);
        if (v >= 0) {
            e[v] += p;
            continue;
        }
        for (uint32_t j = 0; j < n; j++) {
            if (!cc_free_of(a, g, names[j])) {
                cc_kids_free(fs, buf);
                expr_reset(a, mark);
                return INVALID_INDEX;
            }
        }
        expr_copy(a, g);
        ncoef++;
    }
    cc_kids_free(fs, buf);
    if (ncoef == 0) return cc_push_num_si(a, 1, 1);
    return ncoef == 1 ? a->used - 1 : cc_push_node(a, EXPR_MUL, ncoef);
}

// Terms of an expanded expression x: its operands if it is a sum, x itself
// otherwise, none for 0. Release with free().
static ExprIndex* cc_terms(const ExprArena* a, ExprIndex x, uint32_t* nt) {
    if (cc_is_num_si(a, x, 0)) {
        *nt = 0;
        return NULL;
    }
    if (cc_is(a, x, EXPR_ADD)) {
        ExprIndex* t = (ExprIndex*)cc_alloc(expr_arity(a, x), sizeof(ExprIndex));
        uint32_t n;
        ExprIndex buf[CC_KIDS_INLINE];
        ExprIndex* k = cc_kids(a, x, &n, buf);
        memcpy(t, k, n * sizeof(ExprIndex));
        cc_kids_free(k, buf);
        *nt = n;
        return t;
    }
    ExprIndex* t = (ExprIndex*)cc_alloc(1, sizeof(ExprIndex));
    t[0] = x;
    *nt = 1;
    return t;
}

// Pushes the column vector of monomials of degree <= deg in names, graded,
// then by falling powers of the earlier variables.
static ExprIndex cc_monomials(ExprArena* a, const char** names, uint32_t n, uint32_t deg, const char* who) {
    // C(deg + n, n) monomials
    mpz_t count;
    mpz_init(count);
    mpz_bin_uiui(count, deg + n, n);
    if (mpz_cmp_ui(count, 0xFFFFu) > 0) cc_die_who(who, "too many monomials for one vector");
    uint32_t nb = (uint32_t)mpz_get_ui(count);
    mpz_clear(count);
    long* e = (long*)cc_alloc(n, sizeof(long));
    for (uint32_t d = 0; d <= deg; d++) {
        // compositions of d into n parts, first parts largest first
        for (uint32_t k = 0; k < n; k++) e[k] = 0;
        e[0] = (long)d;
        for (;;) {
            size_t m = expr_mark(a);
            uint32_t nf = 0;
            for (uint32_t k = 0; k < n; k++) {
                if (e[k] == 0) continue;
                expr_symbol(a, names[k]);
                if (e[k] > 1) {
                    cc_push_num_si(a, e[k], 1);
                    cc_push_node(a, EXPR_POW, 0);
                }
                nf++;
            }
            if (nf == 0) cc_push_num_si(a, 1, 1);
            else if (nf > 1) cc_push_node(a, EXPR_MUL, nf);
            expr_keep(a, m, cc_simplify(a, a->used - 1));
            // next composition: move one unit from the last nonzero part before
            // the final one to its right neighbour, gathering the rest there
            int j = (int)n - 2;
            while (j >= 0 && e[j] == 0) j--;
            if (j < 0) break;
            e[j]--;
            long rest = e[n - 1];
            e[n - 1] = 0;
            e[j + 1] = rest + 1;
        }
    }
    free(e);
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(nb, 1));
}

// Exponent vectors of a vector of monomials (nb * n longs, row by row).
static long* cc_basis_exps(ExprArena* a, ExprIndex basis, const char** names, uint32_t n, uint32_t* nb,
                           const char* who) {
    ExprIndex B = cc_matrix_arg(a, basis, who);
    *nb = cc_vector_len(a, B, who);
    ExprIndex* ent = cc_entries(a, B);
    long* e = (long*)cc_alloc((size_t)*nb * n, sizeof(long));
    for (uint32_t j = 0; j < *nb; j++) {
        size_t m = expr_mark(a);
        ExprIndex x = expr_expand(a, ent[j]);
        ExprIndex c = cc_is(a, x, EXPR_ADD) ? INVALID_INDEX : cc_term_split(a, x, names, n, e + (size_t)j * n);
        if (c == INVALID_INDEX || !cc_is_num_si(a, cc_simplify(a, c), 1))
            cc_die_who(who, "basis entries must be monomials in the variables");
        expr_reset(a, m);
    }
    free(ent);
    return e;
}

// Coefficients of e on the basis with exponents be (nb monomials); pushes a
// column vector, or returns INVALID_INDEX (leaving scratch for the caller to
// reset) with the offending term in *bad.
static ExprIndex cc_basis_coeffs(ExprArena* a, ExprIndex e, const char** names, uint32_t n, const long* be,
                                uint32_t nb, ExprIndex* bad) {
    ExprIndex x = expr_expand(a, e);
    uint32_t nt;
    ExprIndex* terms = cc_terms(a, x, &nt);
    ExprIndex* coef = (ExprIndex*)cc_alloc(nt ? nt : 1, sizeof(ExprIndex));
    uint32_t* slot = (uint32_t*)cc_alloc(nt ? nt : 1, sizeof(uint32_t));
    long* ex = (long*)cc_alloc(n, sizeof(long));
    for (uint32_t t = 0; t < nt; t++) {
        coef[t] = cc_term_split(a, terms[t], names, n, ex);
        uint32_t j = nb;
        if (coef[t] != INVALID_INDEX)
            for (j = 0; j < nb; j++)
                if (memcmp(be + (size_t)j * n, ex, n * sizeof(long)) == 0) break;
        if (j == nb) {
            *bad = terms[t];
            free(terms);
            free(coef);
            free(slot);
            free(ex);
            return INVALID_INDEX;
        }
        slot[t] = j;
    }
    ExprIndex* out = (ExprIndex*)cc_alloc(nb, sizeof(ExprIndex));
    for (uint32_t j = 0; j < nb; j++) {
        uint32_t cnt = 0;
        for (uint32_t t = 0; t < nt; t++)
            if (slot[t] == j) {
                expr_copy(a, coef[t]);
                cnt++;
            }
        if (cnt == 0) out[j] = cc_push_num_si(a, 0, 1);
        else out[j] = expr_expand(a, cnt == 1 ? a->used - 1 : cc_push_node(a, EXPR_ADD, cnt));
    }
    for (uint32_t j = 0; j < nb; j++) expr_copy(a, out[j]);
    free(out);
    free(terms);
    free(coef);
    free(slot);
    free(ex);
    return cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(nb, 1));
}

ExprIndex expr_monomials(ExprArena* a, ExprIndex vars, uint32_t n) {
    if (vars == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    uint32_t nv;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &nv, "expr_monomials");
    ExprIndex r = cc_monomials(a, names, nv, n, "expr_monomials");
    free((void*)names);
    return cc_finish(a, mark, r);
}

ExprIndex expr_poly_coeffs(ExprArena* a, ExprIndex e, ExprIndex vars, ExprIndex basis) {
    if (e == INVALID_INDEX || vars == INVALID_INDEX || basis == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    uint32_t nv, nb;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &nv, "expr_poly_coeffs");
    long* be = cc_basis_exps(a, basis, names, nv, &nb, "expr_poly_coeffs");
    ExprIndex bad = INVALID_INDEX;
    ExprIndex r = cc_basis_coeffs(a, e, names, nv, be, nb, &bad);
    if (r == INVALID_INDEX) {
        fprintf(stderr, "cymcalc: expr_poly_coeffs: term ");
        expr_fprint(stderr, a, bad);
        fprintf(stderr, " is not on the basis\n");
    }
    free(be);
    free((void*)names);
    return cc_finish(a, mark, r);
}

long expr_degree(ExprArena* a, ExprIndex e, ExprIndex vars) {
    if (e == INVALID_INDEX || vars == INVALID_INDEX) return -2;
    size_t mark = expr_mark(a);
    uint32_t nv;
    const char** names = cc_var_names(a, cc_simplify(a, vars), &nv, "expr_degree");
    ExprIndex x = expr_expand(a, e);
    uint32_t nt;
    ExprIndex* terms = cc_terms(a, x, &nt);
    long* ex = (long*)cc_alloc(nv, sizeof(long));
    long deg = -1;
    for (uint32_t t = 0; t < nt && deg != -2; t++) {
        if (cc_term_split(a, terms[t], names, nv, ex) == INVALID_INDEX) {
            deg = -2;
            break;
        }
        long d = 0;
        for (uint32_t k = 0; k < nv; k++) d += ex[k];
        if (d > deg) deg = d;
    }
    free(ex);
    free(terms);
    free((void*)names);
    expr_reset(a, mark);
    return deg;
}

// A model: variable names, drift entries A[i] and diffusion entries D[i*n+j].
typedef struct {
    const char** names;
    uint32_t n;
    ExprIndex* A;
    ExprIndex* D;
} CcModel;

static void cc_model_args(ExprArena* a, ExprIndex vars, ExprIndex A, ExprIndex D, CcModel* m, const char* who) {
    m->names = cc_var_names(a, cc_simplify(a, vars), &m->n, who);
    ExprIndex sA = cc_simplify(a, A), sD = cc_simplify(a, D);
    if (cc_is(a, sA, EXPR_MATRIX)) {
        if (cc_vector_len(a, sA, who) != m->n) cc_die_who(who, "the drift needs one entry per variable");
        m->A = cc_entries(a, sA);
    } else {
        if (m->n != 1) cc_die_who(who, "the drift must be a vector");
        m->A = (ExprIndex*)cc_alloc(1, sizeof(ExprIndex));
        m->A[0] = sA;
    }
    if (cc_is(a, sD, EXPR_MATRIX)) {
        if (cc_rows(a, sD) != m->n || cc_cols(a, sD) != m->n)
            cc_die_who(who, "the diffusion matrix must be n x n for n variables");
        m->D = cc_entries(a, sD);
    } else {
        if (m->n != 1) cc_die_who(who, "the diffusion matrix must be a matrix");
        m->D = (ExprIndex*)cc_alloc(1, sizeof(ExprIndex));
        m->D[0] = sD;
    }
}

static void cc_model_free(CcModel* m) {
    free((void*)m->names);
    free(m->A);
    free(m->D);
}

// L f = A . grad f + 1/2 tr(D hess f), expanded.
static ExprIndex cc_generator(ExprArena* a, ExprIndex f, const CcModel* m) {
    size_t mark = expr_mark(a);
    ExprIndex sf = cc_simplify(a, f);
    if (cc_is(a, sf, EXPR_MATRIX)) cc_die("expr_generator: expected a scalar function");
    uint32_t terms = 0;
    for (uint32_t i = 0; i < m->n; i++) {
        if (cc_is_num_si(a, m->A[i], 0)) continue;
        expr_copy(a, m->A[i]);
        expr_copy(a, sf);
        cc_push_node(a, EXPR_DIFF, cc_new_sym(a, m->names[i]));
        cc_push_node(a, EXPR_MUL, 2);
        terms++;
    }
    for (uint32_t i = 0; i < m->n; i++) {
        for (uint32_t j = 0; j < m->n; j++) {
            ExprIndex Dij = m->D[(size_t)i * m->n + j];
            if (cc_is_num_si(a, Dij, 0)) continue;
            cc_push_num_si(a, 1, 2);
            expr_copy(a, Dij);
            expr_copy(a, sf);
            cc_push_node(a, EXPR_DIFF, cc_new_sym(a, m->names[i]));
            cc_push_node(a, EXPR_DIFF, cc_new_sym(a, m->names[j]));
            cc_push_node(a, EXPR_MUL, 3);
            terms++;
        }
    }
    ExprIndex sum = terms == 0   ? cc_push_num_si(a, 0, 1)
                    : terms == 1 ? a->used - 1
                                 : cc_push_node(a, EXPR_ADD, terms);
    return expr_keep(a, mark, expr_expand(a, sum));
}

ExprIndex expr_generator(ExprArena* a, ExprIndex f, ExprIndex vars, ExprIndex A, ExprIndex D) {
    if (f == INVALID_INDEX || vars == INVALID_INDEX || A == INVALID_INDEX || D == INVALID_INDEX)
        return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcModel m;
    cc_model_args(a, vars, A, D, &m, "expr_generator");
    ExprIndex r = cc_generator(a, f, &m);
    cc_model_free(&m);
    return cc_finish(a, mark, r);
}

ExprIndex expr_generator_jumps(ExprArena* a, ExprIndex f, const char* var, ExprIndex lambda, ExprIndex mJ,
                               ExprIndex qJ) {
    if (f == INVALID_INDEX || lambda == INVALID_INDEX || mJ == INVALID_INDEX || qJ == INVALID_INDEX)
        return INVALID_INDEX;
    static const char* z = "cc_jump_z"; // the jump's Gaussian part, bound by the expectation
    size_t mark = expr_mark(a);
    expr_symbol(a, var); // var + mJ + z
    expr_copy(a, mJ);
    expr_symbol(a, z);
    ExprIndex shift = cc_push_node(a, EXPR_ADD, 3);
    ExprIndex fs = cc_replace(a, f, &var, &shift, 1);
    ExprIndex Ef = fs == INVALID_INDEX ? INVALID_INDEX : expr_expectation(a, fs, z, qJ);
    if (Ef == INVALID_INDEX) {
        expr_reset(a, mark);
        return INVALID_INDEX;
    }
    expr_copy(a, lambda); // lambda (E[f(var + J)] - f)
    expr_copy(a, Ef);
    cc_push_num_si(a, -1, 1);
    expr_copy(a, f);
    cc_push_node(a, EXPR_MUL, 2);
    cc_push_node(a, EXPR_ADD, 2);
    ExprIndex r = cc_push_node(a, EXPR_MUL, 2);
    return cc_finish(a, mark, expr_expand(a, r));
}

ExprIndex expr_generator_matrix(ExprArena* a, ExprIndex vars, ExprIndex A, ExprIndex D, uint32_t n) {
    if (vars == INVALID_INDEX || A == INVALID_INDEX || D == INVALID_INDEX) return INVALID_INDEX;
    static const char* who = "expr_generator_matrix";
    size_t mark = expr_mark(a);
    CcModel m;
    cc_model_args(a, vars, A, D, &m, who);
    ExprIndex B = cc_monomials(a, m.names, m.n, n, who);
    uint32_t nb;
    long* be = cc_basis_exps(a, B, m.names, m.n, &nb, who);
    ExprIndex* basis = cc_entries(a, B);
    ExprIndex** cols = (ExprIndex**)cc_alloc(nb, sizeof(ExprIndex*));
    uint32_t done = 0;
    bool ok = true;
    for (; done < nb; done++) {
        ExprIndex Lb = cc_generator(a, basis[done], &m);
        ExprIndex bad = INVALID_INDEX;
        ExprIndex c = cc_basis_coeffs(a, Lb, m.names, m.n, be, nb, &bad);
        if (c == INVALID_INDEX) {
            fprintf(stderr, "cymcalc: %s: L(", who);
            expr_fprint(stderr, a, basis[done]);
            fprintf(stderr, ") has the term ");
            expr_fprint(stderr, a, bad);
            fprintf(stderr, ", not a polynomial of degree <= %u: the model is not polynomial\n", n);
            ok = false;
            break;
        }
        cols[done] = cc_entries(a, c);
    }
    ExprIndex r = INVALID_INDEX;
    if (ok) {
        for (uint32_t i = 0; i < nb; i++)
            for (uint32_t j = 0; j < nb; j++) expr_copy(a, cols[j][i]);
        r = cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(nb, nb));
    }
    for (uint32_t j = 0; j < done; j++) free(cols[j]);
    free(cols);
    free(basis);
    free(be);
    cc_model_free(&m);
    return cc_finish(a, mark, r);
}

ExprIndex expr_generator_series(ExprArena* a, ExprIndex f, ExprIndex vars, ExprIndex A, ExprIndex D,
                                const char* t, uint32_t K) {
    if (f == INVALID_INDEX || vars == INVALID_INDEX || A == INVALID_INDEX || D == INVALID_INDEX)
        return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcModel m;
    cc_model_args(a, vars, A, D, &m, "expr_generator_series");
    ExprIndex* terms = (ExprIndex*)cc_alloc((size_t)K + 1, sizeof(ExprIndex));
    ExprIndex Lk = expr_expand(a, f);
    terms[0] = Lk;
    for (uint32_t k = 1; k <= K; k++) {
        Lk = cc_generator(a, Lk, &m);
        uint32_t slot = cc_new_num(a); // t^k / k! L^k f
        mpz_fac_ui(mpq_denref(cc_numslot(a, slot)), k);
        mpz_set_ui(mpq_numref(cc_numslot(a, slot)), 1);
        cc_push_node(a, EXPR_NUMBER, slot);
        expr_symbol(a, t);
        cc_push_num_si(a, (long)k, 1);
        cc_push_node(a, EXPR_POW, 0);
        expr_copy(a, Lk);
        terms[k] = cc_push_node(a, EXPR_MUL, 3);
    }
    ExprIndex sum = cc_push_op(a, EXPR_ADD, K + 1, terms, K + 1);
    free(terms);
    cc_model_free(&m);
    return cc_finish(a, mark, expr_expand(a, sum));
}

//-----------------------------------------------
// Geometric algebra
//-----------------------------------------------
// A canonical multivector is a sum of terms coefficient * blade with one term
// per blade and expanded scalar coefficients: scalar terms first, then blade
// terms in blade order. Internally a multivector is handled as parallel lists
// of coefficient roots and blade masks.

enum { CC_GEOMETRIC, CC_WEDGE, CC_LCONTRACT, CC_SCALAR };
enum { CC_REVERSE, CC_INVOLUTE, CC_CONJUGATE, CC_GRADE };

typedef struct {
    ExprIndex* c;
    uint32_t* m;
    size_t n;
    size_t cap;
} CcTerms;

static void cc_terms_push(CcTerms* T, ExprIndex c, uint32_t m) {
    if (T->n == T->cap) {
        size_t cap = T->cap ? 2 * T->cap : 8;
        ExprIndex* nc = (ExprIndex*)realloc(T->c, cap * sizeof(ExprIndex));
        uint32_t* nm = (uint32_t*)realloc(T->m, cap * sizeof(uint32_t));
        if (!nc || !nm) cc_die("out of memory");
        T->c = nc;
        T->m = nm;
        T->cap = cap;
    }
    T->c[T->n] = c;
    T->m[T->n] = m;
    T->n++;
}

static void cc_terms_free(CcTerms* T) {
    free(T->c);
    free(T->m);
    T->c = NULL;
    T->m = NULL;
    T->n = T->cap = 0;
}

static uint32_t cc_ga_full(const ExprArena* a, const char* who) {
    if (!a->ga_dim) {
        fprintf(stderr, "cymcalc: %s: set the algebra with expr_ga_algebra first\n", who);
        exit(1);
    }
    return a->ga_dim == 32 ? 0xFFFFFFFFu : ((1u << a->ga_dim) - 1);
}

// Sign of reordering the basis vectors of x followed by those of y into
// increasing order.
static int cc_reorder_sign(uint32_t x, uint32_t y) {
    uint32_t swaps = 0;
    for (x >>= 1; x; x >>= 1) swaps += cc_popcount(x & y);
    return (swaps & 1) ? -1 : 1;
}

// Product of basis blades m1 and m2 under `rule`. Returns +1, -1, or 0 when the
// product vanishes, and the resulting blade in *out.
static int cc_blade_mul(const ExprArena* a, uint32_t m1, uint32_t m2, int rule, uint32_t* out) {
    if (rule == CC_WEDGE && (m1 & m2)) return 0;
    if (rule == CC_LCONTRACT && (m1 & m2) != m1) return 0;
    if (rule == CC_SCALAR && m1 != m2) return 0;
    uint32_t common = m1 & m2;
    if (common & a->ga_null) return 0;
    int s = cc_reorder_sign(m1, m2);
    if (cc_popcount(common & a->ga_neg) & 1) s = -s;
    *out = m1 ^ m2;
    return s;
}

// Append the terms of a simplified scalar or multivector.
static void cc_mv_split(ExprArena* a, ExprIndex A, CcTerms* T) {
    if (!cc_is_mv(a, A)) {
        cc_terms_push(T, cc_expand(a, A), 0);
        return;
    }
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n = 1;
    ExprIndex* ts = buf;
    if (cc_is(a, A, EXPR_ADD)) ts = cc_kids(a, A, &n, buf);
    else buf[0] = A;
    for (uint32_t k = 0; k < n; k++) {
        ExprIndex t = ts[k];
        if (cc_is(a, t, EXPR_BLADE)) {
            cc_terms_push(T, cc_push_num_si(a, 1, 1), cc_node(a, t)->ctx);
        } else if (!cc_is_mv_term(a, t)) {
            cc_terms_push(T, cc_expand(a, t), 0);
        } else {
            uint32_t mask = cc_node(a, t - 1)->ctx, nk = cc_node(a, t)->ctx;
            ExprIndex coef;
            if (nk < 2) {
                coef = cc_push_num_si(a, 1, 1);
            } else if (nk == 2) {
                coef = expr_child(a, t, 0);
            } else {
                ExprIndex kb[CC_KIDS_INLINE];
                uint32_t m;
                ExprIndex* ks = cc_kids(a, t, &m, kb);
                for (uint32_t j = 0; j + 1 < m; j++) expr_copy(a, ks[j]);
                cc_kids_free(ks, kb);
                coef = cc_push_node(a, EXPR_MUL, m - 1);
            }
            cc_terms_push(T, cc_expand(a, coef), mask);
        }
    }
    cc_kids_free(ts, buf);
}

// Sort by blade, add coefficients of equal blades, drop zeros.
static CcTerms cc_mv_collect(ExprArena* a, const CcTerms* T) {
    size_t n = T->n;
    size_t* ids = (size_t*)cc_alloc(n, sizeof(size_t));
    ExprIndex* list = (ExprIndex*)cc_alloc(n, sizeof(ExprIndex));
    for (size_t k = 0; k < n; k++) ids[k] = k;
    for (size_t k = 1; k < n; k++) { // stable insertion sort
        size_t id = ids[k], j = k;
        while (j > 0 && cc_blade_cmp(T->m[ids[j - 1]], T->m[id]) > 0) {
            ids[j] = ids[j - 1];
            j--;
        }
        ids[j] = id;
    }
    CcTerms R = {NULL, NULL, 0, 0};
    for (size_t j = 0; j < n;) {
        size_t k = j, nl = 0;
        while (k < n && T->m[ids[k]] == T->m[ids[j]]) list[nl++] = T->c[ids[k++]];
        ExprIndex c = nl == 1 ? list[0] : cc_canon_add(a, list, nl);
        if (!cc_is_num_si(a, c, 0)) cc_terms_push(&R, c, T->m[ids[j]]);
        j = k;
    }
    free(ids);
    free(list);
    return R;
}

static CcTerms cc_mv_terms(ExprArena* a, ExprIndex A) {
    CcTerms T = {NULL, NULL, 0, 0};
    cc_mv_split(a, A, &T);
    CcTerms R = cc_mv_collect(a, &T);
    cc_terms_free(&T);
    return R;
}

// Push the canonical multivector of collected terms.
static ExprIndex cc_mv_build(ExprArena* a, const CcTerms* T) {
    uint32_t count = 0;
    for (size_t k = 0; k < T->n; k++) {
        ExprIndex c = T->c[k];
        uint32_t m = T->m[k];
        if (m == 0 && cc_is(a, c, EXPR_ADD)) { // scalar terms join the top-level sum
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, c, &n, buf);
            for (uint32_t j = 0; j < n; j++) expr_copy(a, kids[j]);
            cc_kids_free(kids, buf);
            count += n;
            continue;
        }
        if (m == 0) {
            expr_copy(a, c);
        } else if (cc_is_num_si(a, c, 1)) {
            cc_push_node(a, EXPR_BLADE, m);
        } else if (cc_is(a, c, EXPR_MUL)) {
            ExprIndex buf[CC_KIDS_INLINE];
            uint32_t n;
            ExprIndex* kids = cc_kids(a, c, &n, buf);
            for (uint32_t j = 0; j < n; j++) expr_copy(a, kids[j]);
            cc_kids_free(kids, buf);
            cc_push_node(a, EXPR_BLADE, m);
            cc_push_node(a, EXPR_MUL, n + 1);
        } else {
            expr_copy(a, c);
            cc_push_node(a, EXPR_BLADE, m);
            cc_push_node(a, EXPR_MUL, 2);
        }
        count++;
    }
    if (count == 0) return cc_push_num_si(a, 0, 1);
    return count == 1 ? a->used - 1 : cc_push_node(a, EXPR_ADD, count);
}

static CcTerms cc_mv_mul_terms(ExprArena* a, const CcTerms* T, const CcTerms* U, int rule) {
    CcTerms V = {NULL, NULL, 0, 0};
    for (size_t i = 0; i < T->n; i++) {
        for (size_t j = 0; j < U->n; j++) {
            uint32_t m;
            int s = cc_blade_mul(a, T->m[i], U->m[j], rule, &m);
            if (!s) continue;
            ExprIndex fs[3];
            size_t nf = 0;
            if (s < 0) fs[nf++] = cc_push_num_si(a, -1, 1);
            fs[nf++] = T->c[i];
            fs[nf++] = U->c[j];
            cc_terms_push(&V, cc_expand_product(a, fs, nf), m);
        }
    }
    CcTerms R = cc_mv_collect(a, &V);
    cc_terms_free(&V);
    return R;
}

static CcTerms cc_terms_map(ExprArena* a, const CcTerms* T, int op, uint32_t grade) {
    CcTerms R = {NULL, NULL, 0, 0};
    for (size_t k = 0; k < T->n; k++) {
        uint32_t g = cc_popcount(T->m[k]);
        int s = 1;
        if (op == CC_GRADE) {
            if (g != grade) continue;
        } else {
            int rev = ((g * (g - 1) / 2) & 1) ? -1 : 1, inv = (g & 1) ? -1 : 1;
            s = op == CC_REVERSE ? rev : op == CC_INVOLUTE ? inv : rev * inv;
        }
        ExprIndex c = T->c[k];
        if (s < 0) {
            ExprIndex fs[2];
            fs[0] = cc_push_num_si(a, -1, 1);
            fs[1] = c;
            c = cc_expand_product(a, fs, 2);
        }
        cc_terms_push(&R, c, T->m[k]);
    }
    return R;
}

static ExprIndex cc_mv_sum(ExprArena* a, const ExprIndex* ops, size_t n) {
    CcTerms T = {NULL, NULL, 0, 0};
    for (size_t k = 0; k < n; k++) cc_mv_split(a, ops[k], &T);
    CcTerms R = cc_mv_collect(a, &T);
    ExprIndex r = cc_mv_build(a, &R);
    cc_terms_free(&T);
    cc_terms_free(&R);
    return r;
}

// Geometric product of simplified operands, in order.
static ExprIndex cc_mv_product(ExprArena* a, const ExprIndex* ops, size_t n) {
    CcTerms T = {NULL, NULL, 0, 0};
    cc_terms_push(&T, cc_push_num_si(a, 1, 1), 0);
    for (size_t k = 0; k < n; k++) {
        CcTerms U = cc_mv_terms(a, ops[k]);
        CcTerms P = cc_mv_mul_terms(a, &T, &U, CC_GEOMETRIC);
        cc_terms_free(&T);
        cc_terms_free(&U);
        T = P;
    }
    ExprIndex r = cc_mv_build(a, &T);
    cc_terms_free(&T);
    return r;
}

// ~A / (A ~A) when A ~A is a nonzero scalar, else INVALID_INDEX.
static ExprIndex cc_mv_inverse(ExprArena* a, ExprIndex A) {
    size_t mark = expr_mark(a);
    CcTerms T = cc_mv_terms(a, A);
    CcTerms Rv = cc_terms_map(a, &T, CC_REVERSE, 0);
    CcTerms N = cc_mv_mul_terms(a, &T, &Rv, CC_GEOMETRIC);
    ExprIndex r = INVALID_INDEX;
    if (N.n == 1 && N.m[0] == 0) {
        ExprIndex ninv = cc_simplify_pow(a, N.c[0], cc_push_num_si(a, -1, 1));
        CcTerms R = {NULL, NULL, 0, 0};
        for (size_t k = 0; k < Rv.n; k++) {
            ExprIndex fs[2];
            fs[0] = Rv.c[k];
            fs[1] = ninv;
            cc_terms_push(&R, cc_expand_product(a, fs, 2), Rv.m[k]);
        }
        r = cc_mv_build(a, &R);
        cc_terms_free(&R);
    }
    cc_terms_free(&T);
    cc_terms_free(&Rv);
    cc_terms_free(&N);
    return expr_keep(a, mark, r);
}

static ExprIndex cc_mv_power(ExprArena* a, ExprIndex B, ExprIndex X) {
    if (cc_is_mv(a, X)) cc_die("cannot raise to a multivector power");
    long n;
    if (!cc_small_int(a, X, &n)) cc_die("multivector powers need an integer exponent");
    if (n < 0) {
        B = cc_mv_inverse(a, B);
        if (B == INVALID_INDEX) cc_die("negative power of a multivector without a scalar A ~A");
        n = -n;
    }
    CcTerms base = cc_mv_terms(a, B), acc = {NULL, NULL, 0, 0};
    cc_terms_push(&acc, cc_push_num_si(a, 1, 1), 0);
    while (n > 0) { // binary powering
        if (n & 1) {
            CcTerms t = cc_mv_mul_terms(a, &acc, &base, CC_GEOMETRIC);
            cc_terms_free(&acc);
            acc = t;
        }
        n >>= 1;
        if (n) {
            CcTerms t = cc_mv_mul_terms(a, &base, &base, CC_GEOMETRIC);
            cc_terms_free(&base);
            base = t;
        }
    }
    ExprIndex r = cc_mv_build(a, &acc);
    cc_terms_free(&acc);
    cc_terms_free(&base);
    return r;
}

// Push f(c) simplified and expanded.
static ExprIndex cc_fn(ExprArena* a, FuncType f, ExprIndex c) {
    expr_copy(a, c);
    return cc_expand(a, cc_simplify(a, cc_push_node(a, EXPR_FUNC, f)));
}

// Push (exp(c) + sign * exp(-c)) / 2, i.e. cosh (sign = 1) or sinh (sign = -1).
static ExprIndex cc_cosh_sinh(ExprArena* a, ExprIndex c, long sign) {
    cc_push_num_si(a, 1, 2);
    expr_copy(a, c);
    cc_push_node(a, EXPR_FUNC, FUNC_EXP);
    cc_push_node(a, EXPR_MUL, 2);
    cc_push_num_si(a, sign, 2);
    cc_push_num_si(a, -1, 1);
    expr_copy(a, c);
    cc_push_node(a, EXPR_MUL, 2);
    cc_push_node(a, EXPR_FUNC, FUNC_EXP);
    cc_push_node(a, EXPR_MUL, 2);
    return cc_expand(a, cc_simplify(a, cc_push_node(a, EXPR_ADD, 2)));
}

// exp(s + A) = exp(s) exp(A) for scalar s, when A squares to a scalar:
// A = c B for one blade B, or A^2 a number.
static ExprIndex cc_mv_exp(ExprArena* a, ExprIndex X) {
    CcTerms T = cc_mv_terms(a, X), O = {NULL, NULL, 0, 0}, R = {NULL, NULL, 0, 0};
    ExprIndex s0 = INVALID_INDEX;
    for (size_t k = 0; k < T.n; k++) {
        if (T.m[k] == 0) s0 = T.c[k];
        else cc_terms_push(&O, T.c[k], T.m[k]);
    }
    if (O.n == 1) {
        ExprIndex c = O.c[0];
        uint32_t B = O.m[0], o;
        int sq = cc_blade_mul(a, B, B, CC_GEOMETRIC, &o);
        if (sq < 0) { // B^2 = -1: rotation
            cc_terms_push(&R, cc_fn(a, FUNC_COS, c), 0);
            cc_terms_push(&R, cc_fn(a, FUNC_SIN, c), B);
        } else if (sq == 0) { // B^2 = 0: translation
            cc_terms_push(&R, cc_push_num_si(a, 1, 1), 0);
            cc_terms_push(&R, c, B);
        } else { // B^2 = 1: boost
            cc_terms_push(&R, cc_cosh_sinh(a, c, 1), 0);
            cc_terms_push(&R, cc_cosh_sinh(a, c, -1), B);
        }
    } else {
        CcTerms A2 = cc_mv_mul_terms(a, &O, &O, CC_GEOMETRIC);
        if (A2.n > 1 || (A2.n == 1 && A2.m[0] != 0))
            cc_die("exp(): the non-scalar part must square to a scalar");
        if (A2.n == 0) { // nilpotent: exp(A) = 1 + A
            cc_terms_push(&R, cc_push_num_si(a, 1, 1), 0);
            for (size_t k = 0; k < O.n; k++) cc_terms_push(&R, O.c[k], O.m[k]);
        } else {
            ExprIndex sg = A2.c[0];
            if (!cc_is(a, sg, EXPR_NUMBER)) {
                fprintf(stderr, "cymcalc: exp(): cannot tell the sign of A^2 = ");
                expr_fprint(stderr, a, sg);
                fprintf(stderr, "\n");
                exit(1);
            }
            int sign = mpq_sgn(*cc_num(a, sg));
            uint32_t slot = cc_new_num(a);
            mpq_abs(cc_numslot(a, slot), *cc_num(a, sg));
            ExprIndex absg = cc_push_node(a, EXPR_NUMBER, slot);
            ExprIndex theta = cc_simplify_pow(a, absg, cc_push_num_si(a, 1, 2));
            ExprIndex c0 = sign < 0 ? cc_fn(a, FUNC_COS, theta) : cc_cosh_sinh(a, theta, 1);
            ExprIndex fs[2];
            fs[0] = sign < 0 ? cc_fn(a, FUNC_SIN, theta) : cc_cosh_sinh(a, theta, -1);
            fs[1] = cc_simplify_pow(a, theta, cc_push_num_si(a, -1, 1));
            ExprIndex k0 = cc_expand_product(a, fs, 2); // sin(t)/t or sinh(t)/t
            cc_terms_push(&R, c0, 0);
            for (size_t k = 0; k < O.n; k++) {
                fs[0] = k0;
                fs[1] = O.c[k];
                cc_terms_push(&R, cc_expand_product(a, fs, 2), O.m[k]);
            }
        }
        cc_terms_free(&A2);
    }
    if (s0 != INVALID_INDEX) {
        ExprIndex e = cc_fn(a, FUNC_EXP, s0);
        for (size_t k = 0; k < R.n; k++) {
            ExprIndex fs[2];
            fs[0] = e;
            fs[1] = R.c[k];
            R.c[k] = cc_expand_product(a, fs, 2);
        }
    }
    CcTerms C = cc_mv_collect(a, &R);
    ExprIndex r = cc_mv_build(a, &C);
    cc_terms_free(&T);
    cc_terms_free(&O);
    cc_terms_free(&R);
    cc_terms_free(&C);
    return r;
}

// d/dx or ∫ dx coefficient by coefficient; a coefficient without a rule stays
// as an unevaluated d/dx(...) or ∫(...)dx.
static ExprIndex cc_mv_calculus(ExprArena* a, ExprIndex A, const char* var, bool diff) {
    CcTerms T = cc_mv_terms(a, A), R = {NULL, NULL, 0, 0};
    for (size_t k = 0; k < T.n; k++) {
        size_t m = expr_mark(a);
        ExprIndex d = diff ? cc_diff(a, T.c[k], var) : cc_int(a, T.c[k], var);
        if (d == INVALID_INDEX) {
            expr_reset(a, m);
            expr_copy(a, T.c[k]);
            d = cc_push_node(a, diff ? EXPR_DIFF : EXPR_INT, cc_new_sym(a, var));
        } else {
            d = cc_expand(a, cc_simplify(a, d));
        }
        cc_terms_push(&R, d, T.m[k]);
    }
    CcTerms C = cc_mv_collect(a, &R);
    ExprIndex r = cc_mv_build(a, &C);
    cc_terms_free(&T);
    cc_terms_free(&R);
    cc_terms_free(&C);
    return r;
}

//-----------------------------------------------
// Public geometric algebra API
//-----------------------------------------------

void expr_ga_algebra(ExprArena* a, const char* metric, int first_index) {
    size_t n = strlen(metric);
    if (n == 0 || n > 32) cc_die("expr_ga_algebra: between 1 and 32 basis vectors");
    uint32_t neg = 0, null = 0;
    for (size_t k = 0; k < n; k++) {
        if (metric[k] == '-') neg |= 1u << k;
        else if (metric[k] == '0') null |= 1u << k;
        else if (metric[k] != '+') cc_die("expr_ga_algebra: metric characters are '+', '-' and '0'");
    }
    a->ga_neg = neg;
    a->ga_null = null;
    a->ga_dim = (uint32_t)n;
    a->ga_first = first_index;
}

ExprIndex expr_ga_blade(ExprArena* a, uint32_t mask) {
    if (a->ga_dim && a->ga_dim < 32 && (mask >> a->ga_dim)) cc_die("expr_ga_blade: blade outside the algebra");
    if (!mask) return cc_push_num_si(a, 1, 1);
    return cc_push_node(a, EXPR_BLADE, mask);
}

ExprIndex expr_ga_basis(ExprArena* a, int index) {
    int first = a->ga_dim ? a->ga_first : 1;
    long k = (long)index - first;
    if (k < 0 || k >= (a->ga_dim ? (long)a->ga_dim : 32)) cc_die("expr_ga_basis: index outside the algebra");
    return expr_ga_blade(a, 1u << k);
}

ExprIndex expr_ga_pseudoscalar(ExprArena* a) {
    return expr_ga_blade(a, cc_ga_full(a, "expr_ga_pseudoscalar"));
}

bool expr_is_multivector(const ExprArena* a, ExprIndex e) {
    return e != INVALID_INDEX && e < a->used && cc_is_mv(a, e);
}

// Simplify an argument that must be a scalar or a multivector.
static ExprIndex cc_ga_arg(ExprArena* a, ExprIndex A, const char* who) {
    ExprIndex s = cc_simplify(a, A);
    if (cc_is(a, s, EXPR_MATRIX)) {
        fprintf(stderr, "cymcalc: %s: expected a multivector, got a matrix\n", who);
        exit(1);
    }
    return s;
}

static ExprIndex cc_ga_binary(ExprArena* a, ExprIndex A, ExprIndex B, int rule, const char* who) {
    if (A == INVALID_INDEX || B == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sa = cc_ga_arg(a, A, who), sb = cc_ga_arg(a, B, who);
    CcTerms T = cc_mv_terms(a, sa), U = cc_mv_terms(a, sb);
    CcTerms R = cc_mv_mul_terms(a, &T, &U, rule);
    ExprIndex r = cc_mv_build(a, &R);
    cc_terms_free(&T);
    cc_terms_free(&U);
    cc_terms_free(&R);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_wedge(ExprArena* a, ExprIndex A, ExprIndex B) {
    return cc_ga_binary(a, A, B, CC_WEDGE, "expr_ga_wedge");
}

ExprIndex expr_ga_lcontract(ExprArena* a, ExprIndex A, ExprIndex B) {
    return cc_ga_binary(a, A, B, CC_LCONTRACT, "expr_ga_lcontract");
}

ExprIndex expr_ga_scalar_product(ExprArena* a, ExprIndex A, ExprIndex B) {
    return cc_ga_binary(a, A, B, CC_SCALAR, "expr_ga_scalar_product");
}

// Right complement: B ^ comp(B) = I for every basis blade B.
static CcTerms cc_complement(ExprArena* a, const CcTerms* T, uint32_t full, bool inverse) {
    CcTerms R = {NULL, NULL, 0, 0};
    for (size_t k = 0; k < T->n; k++) {
        uint32_t m = T->m[k], u = full ^ m;
        int s = inverse ? cc_reorder_sign(u, m) : cc_reorder_sign(m, u);
        ExprIndex c = T->c[k];
        if (s < 0) {
            ExprIndex fs[2];
            fs[0] = cc_push_num_si(a, -1, 1);
            fs[1] = c;
            c = cc_expand_product(a, fs, 2);
        }
        cc_terms_push(&R, c, u);
    }
    CcTerms C = cc_mv_collect(a, &R); // re-sort: complements reverse the blade order
    cc_terms_free(&R);
    return C;
}

ExprIndex expr_ga_regressive(ExprArena* a, ExprIndex A, ExprIndex B) {
    if (A == INVALID_INDEX || B == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    uint32_t full = cc_ga_full(a, "expr_ga_regressive");
    ExprIndex sa = cc_ga_arg(a, A, "expr_ga_regressive"), sb = cc_ga_arg(a, B, "expr_ga_regressive");
    CcTerms T = cc_mv_terms(a, sa), U = cc_mv_terms(a, sb);
    CcTerms Tc = cc_complement(a, &T, full, false), Uc = cc_complement(a, &U, full, false);
    CcTerms W = cc_mv_mul_terms(a, &Tc, &Uc, CC_WEDGE);
    CcTerms R = cc_complement(a, &W, full, true);
    ExprIndex r = cc_mv_build(a, &R);
    cc_terms_free(&T);
    cc_terms_free(&U);
    cc_terms_free(&Tc);
    cc_terms_free(&Uc);
    cc_terms_free(&W);
    cc_terms_free(&R);
    return cc_finish(a, mark, r);
}

static ExprIndex cc_ga_map(ExprArena* a, ExprIndex A, int op, uint32_t grade, const char* who) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, A, who));
    CcTerms R = cc_terms_map(a, &T, op, grade);
    ExprIndex r = cc_mv_build(a, &R);
    cc_terms_free(&T);
    cc_terms_free(&R);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_grade(ExprArena* a, ExprIndex A, uint32_t k) {
    return cc_ga_map(a, A, CC_GRADE, k, "expr_ga_grade");
}

ExprIndex expr_ga_reverse(ExprArena* a, ExprIndex A) {
    return cc_ga_map(a, A, CC_REVERSE, 0, "expr_ga_reverse");
}

ExprIndex expr_ga_involute(ExprArena* a, ExprIndex A) {
    return cc_ga_map(a, A, CC_INVOLUTE, 0, "expr_ga_involute");
}

ExprIndex expr_ga_conjugate(ExprArena* a, ExprIndex A) {
    return cc_ga_map(a, A, CC_CONJUGATE, 0, "expr_ga_conjugate");
}

ExprIndex expr_ga_dual(ExprArena* a, ExprIndex A) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    uint32_t full = cc_ga_full(a, "expr_ga_dual"), o;
    int sq = cc_blade_mul(a, full, full, CC_GEOMETRIC, &o);
    if (!sq) cc_die("expr_ga_dual: degenerate metric (I^2 = 0); use expr_ga_regressive for joins");
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, A, "expr_ga_dual")), U = {NULL, NULL, 0, 0};
    cc_terms_push(&U, cc_push_num_si(a, sq, 1), full); // I^-1 = I / I^2
    CcTerms R = cc_mv_mul_terms(a, &T, &U, CC_GEOMETRIC);
    ExprIndex r = cc_mv_build(a, &R);
    cc_terms_free(&T);
    cc_terms_free(&U);
    cc_terms_free(&R);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_norm2(ExprArena* a, ExprIndex A) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, A, "expr_ga_norm2"));
    CcTerms Rv = cc_terms_map(a, &T, CC_REVERSE, 0);
    CcTerms N = cc_mv_mul_terms(a, &T, &Rv, CC_SCALAR);
    ExprIndex r = cc_mv_build(a, &N);
    cc_terms_free(&T);
    cc_terms_free(&Rv);
    cc_terms_free(&N);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_inverse(ExprArena* a, ExprIndex A) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    return cc_finish(a, mark, cc_mv_inverse(a, cc_ga_arg(a, A, "expr_ga_inverse")));
}

ExprIndex expr_ga_sandwich(ExprArena* a, ExprIndex R, ExprIndex X) {
    if (R == INVALID_INDEX || X == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, R, "expr_ga_sandwich"));
    CcTerms U = cc_mv_terms(a, cc_ga_arg(a, X, "expr_ga_sandwich"));
    CcTerms Rv = cc_terms_map(a, &T, CC_REVERSE, 0);
    CcTerms P = cc_mv_mul_terms(a, &T, &U, CC_GEOMETRIC);
    CcTerms Q = cc_mv_mul_terms(a, &P, &Rv, CC_GEOMETRIC);
    ExprIndex r = cc_mv_build(a, &Q);
    cc_terms_free(&T);
    cc_terms_free(&U);
    cc_terms_free(&Rv);
    cc_terms_free(&P);
    cc_terms_free(&Q);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_component(ExprArena* a, ExprIndex A, uint32_t mask) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, A, "expr_ga_component"));
    ExprIndex r = INVALID_INDEX;
    for (size_t k = 0; k < T.n && r == INVALID_INDEX; k++)
        if (T.m[k] == mask) r = T.c[k];
    if (r == INVALID_INDEX) r = cc_push_num_si(a, 0, 1);
    cc_terms_free(&T);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_from_vector(ExprArena* a, ExprIndex v) {
    if (v == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    ExprIndex sv = cc_matrix_arg(a, v, "expr_ga_from_vector");
    uint32_t n = cc_vector_len(a, sv, "expr_ga_from_vector");
    if (n > (a->ga_dim ? a->ga_dim : 32)) cc_die("expr_ga_from_vector: vector longer than the algebra");
    ExprIndex* ent = cc_entries(a, sv);
    CcTerms T = {NULL, NULL, 0, 0};
    for (uint32_t k = 0; k < n; k++) cc_terms_push(&T, cc_expand(a, ent[k]), 1u << k);
    CcTerms R = cc_mv_collect(a, &T);
    ExprIndex r = cc_mv_build(a, &R);
    free(ent);
    cc_terms_free(&T);
    cc_terms_free(&R);
    return cc_finish(a, mark, r);
}

ExprIndex expr_ga_to_vector(ExprArena* a, ExprIndex A) {
    if (A == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    cc_ga_full(a, "expr_ga_to_vector");
    CcTerms T = cc_mv_terms(a, cc_ga_arg(a, A, "expr_ga_to_vector"));
    for (uint32_t k = 0; k < a->ga_dim; k++) {
        ExprIndex c = INVALID_INDEX;
        for (size_t j = 0; j < T.n && c == INVALID_INDEX; j++)
            if (T.m[j] == (1u << k)) c = T.c[j];
        if (c == INVALID_INDEX) cc_push_num_si(a, 0, 1);
        else expr_copy(a, c);
    }
    cc_terms_free(&T);
    return cc_finish(a, mark, cc_push_node(a, EXPR_MATRIX, CC_MAT_CTX(a->ga_dim, 1)));
}

//-----------------------------------------------
// LaTeX
//-----------------------------------------------
// expr_to_latex changes notation, never the expression: terms and factors
// keep their order. Nested sums and products are written flat, the numbers of
// a product are multiplied into one coefficient, factors with a negative
// exponent go under a fraction bar, and a negative term turns + into -.

static void cc_tex(const ExprArena* a, ExprIndex i, CcStr* s, int neg, bool inl);

static const char* const cc_greek[] = {
    "alpha", "beta", "gamma", "delta", "epsilon", "varepsilon", "zeta", "eta", "theta", "vartheta",
    "iota", "kappa", "lambda", "mu", "nu", "xi", "pi", "varpi", "rho", "varrho", "sigma", "varsigma",
    "tau", "upsilon", "phi", "varphi", "chi", "psi", "omega",
    "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi", "Psi", "Omega", NULL
};

// n characters of a name: a Greek letter becomes its command; other names
// longer than a letter are one word in italics when `word` is set.
static void cc_tex_word(CcStr* s, const char* w, size_t n, bool word) {
    bool greek = false;
    for (const char* const* g = cc_greek; *g && !greek; g++) greek = strlen(*g) == n && strncmp(*g, w, n) == 0;
    bool italic = word && !greek && n > 1;
    cc_str_put(s, greek ? "\\" : italic ? "\\mathit{" : "");
    for (size_t k = 0; k < n; k++) {
        char c[3] = {'\\', w[k], 0};
        cc_str_put(s, strchr("#$%&{}_", w[k]) ? c : c + 1);
    }
    if (italic) cc_str_put(s, "}");
}

// x, \alpha, \mathit{eps}; x1 and x_1 -> x_{1}, sigma_w -> \sigma_{w}, K' -> K'.
// A name that starts with a backslash is LaTeX already.
static void cc_tex_name(CcStr* s, const char* name) {
    if (name[0] == '\\') {
        cc_str_put(s, name);
        return;
    }
    size_t n = strlen(name), base = 0;
    while (n > 0 && name[n - 1] == '\'') n--;
    while (base < n && name[base] != '_') base++;
    if (base == n) // no underscore: trailing digits are the subscript
        while (base > 0 && name[base - 1] >= '0' && name[base - 1] <= '9') base--;
    if (base == 0) base = n;
    cc_tex_word(s, name, base, true);
    size_t sub = base < n && name[base] == '_' ? base + 1 : base;
    if (sub < n) {
        cc_str_put(s, "_{");
        cc_tex_word(s, name + sub, n - sub, false);
        cc_str_put(s, "}");
    }
    cc_str_put(s, name + n); // primes
}

static const char* cc_tex_func(FuncType f) {
    switch (f) {
        case FUNC_SIN: return "\\sin";
        case FUNC_COS: return "\\cos";
        case FUNC_LOG: return "\\log";
        case FUNC_TANH: return "\\tanh";
        case FUNC_ERF: return "\\operatorname{erf}";
        case FUNC_ASIN: return "\\arcsin";
        case FUNC_ACOS: return "\\arccos";
        case FUNC_RELU: return "\\operatorname{relu}";
        case FUNC_STEP: return "\\Theta";
        case FUNC_DELTA: return "\\delta";
        default: return "\\operatorname{unknown}";
    }
}

static void cc_tex_mpz(CcStr* s, mpz_srcptr z) {
    char* t = mpz_get_str(NULL, 10, z);
    cc_str_put(s, t);
    void (*gmp_free)(void*, size_t);
    mp_get_memory_functions(NULL, NULL, &gmp_free);
    gmp_free(t, strlen(t) + 1);
}

// Fractions are \frac{p}{q}, or p/q in a superscript or subscript (inl).
static void cc_tex_number(CcStr* s, mpq_srcptr q, bool neg, bool inl) {
    if (mpq_sgn(q) != 0 && (mpq_sgn(q) < 0) != neg) cc_str_put(s, "-");
    mpz_t p;
    mpz_init(p);
    mpz_abs(p, mpq_numref(q));
    bool whole = mpz_cmp_ui(mpq_denref(q), 1) == 0;
    if (!whole && !inl) cc_str_put(s, "\\frac{");
    cc_tex_mpz(s, p);
    if (!whole) {
        cc_str_put(s, inl ? "/" : "}{");
        cc_tex_mpz(s, mpq_denref(q));
        if (!inl) cc_str_put(s, "}");
    }
    mpz_clear(p);
}

static void cc_tex_flatten(const ExprArena* a, CcList* l, ExprIndex i, ExprType t) {
    if (!cc_is(a, i, t)) {
        cc_list_push(l, i);
        return;
    }
    ExprIndex buf[CC_KIDS_INLINE];
    uint32_t n;
    ExprIndex* kids = cc_kids(a, i, &n, buf);
    for (uint32_t k = 0; k < n; k++) cc_tex_flatten(a, l, kids[k], t);
    cc_kids_free(kids, buf);
}

// Is i written with a leading minus: a negative number or a product with a
// negative coefficient?
static bool cc_tex_negative(const ExprArena* a, ExprIndex i) {
    if (cc_is(a, i, EXPR_NUMBER)) return mpq_sgn(*cc_num(a, i)) < 0;
    if (!cc_is(a, i, EXPR_MUL)) return false;
    CcList f = {NULL, 0, 0};
    cc_tex_flatten(a, &f, i, EXPR_MUL);
    int sign = 1;
    for (size_t k = 0; k < f.n; k++)
        if (cc_is(a, f.items[k], EXPR_NUMBER)) sign *= mpq_sgn(*cc_num(a, f.items[k]));
    cc_list_free(&f);
    return sign < 0;
}

// Does the power i go under a fraction bar? Not when its base holds matrices
// or blades, which don't commute: M^{-1} stays.
static bool cc_tex_over(const ExprArena* a, ExprIndex i) {
    if (!cc_is(a, i, EXPR_POW) || !cc_tex_negative(a, i - 1)) return false;
    ExprIndex base = expr_start(a, i - 1) - 1;
    return !cc_contains(a, base, EXPR_MATRIX, NULL) && !cc_contains(a, base, EXPR_BLADE, NULL);
}

// i in brackets, with \left \right around anything taller than a line.
static void cc_tex_group(const ExprArena* a, ExprIndex i, CcStr* s, bool inl, const char* open, const char* close) {
    CcStr t = {NULL, 0, 0};
    cc_str_put(&t, "");
    cc_tex(a, i, &t, 0, inl);
    bool tall = strstr(t.data, "\\frac") || strstr(t.data, "\\begin") || strstr(t.data, "\\int") || strstr(t.data, "\\left");
    cc_str_put(s, tall ? "\\left" : "");
    cc_str_put(s, open);
    cc_str_put(s, t.data);
    cc_str_put(s, tall ? "\\right" : "");
    cc_str_put(s, close);
    free(t.data);
}

// b^e, or b^{-e} when flip: \sqrt{b} and \sqrt[n]{b} for e = 1/n, \sin^{2}(x).
static void cc_tex_power(const ExprArena* a, ExprIndex b, ExprIndex e, bool flip, CcStr* s, bool inl) {
    if (cc_is(a, e, EXPR_NUMBER)) {
        mpq_t r;
        mpq_init(r);
        mpq_set(r, *cc_num(a, e));
        if (flip) mpq_neg(r, r);
        bool root = mpz_cmp_ui(mpq_numref(r), 1) == 0 && mpz_cmp_ui(mpq_denref(r), 1) > 0 && mpz_fits_ulong_p(mpq_denref(r));
        unsigned long n = root ? mpz_get_ui(mpq_denref(r)) : 0;
        FuncType f = cc_is(a, b, EXPR_FUNC) ? (FuncType)cc_node(a, b)->ctx : FUNC_EXP;
        bool fpow = (f == FUNC_SIN || f == FUNC_COS || f == FUNC_TANH || f == FUNC_LOG || f == FUNC_ERF) &&
                    mpz_cmp_ui(mpq_denref(r), 1) == 0 && mpq_sgn(r) > 0;
        mpq_clear(r);
        if (root) {
            char buf[32] = "\\sqrt{";
            if (n > 2) snprintf(buf, sizeof(buf), "\\sqrt[%lu]{", n);
            cc_str_put(s, buf);
            cc_tex(a, b, s, 0, inl);
            cc_str_put(s, "}");
            return;
        }
        if (fpow) {
            cc_str_put(s, cc_tex_func(f));
            cc_str_put(s, "^{");
            cc_tex(a, e, s, flip ? 2 : 0, true);
            cc_str_put(s, "}");
            cc_tex_group(a, b - 1, s, inl, "(", ")");
            return;
        }
    }
    bool bare = cc_is(a, b, EXPR_SYMBOL) || cc_is(a, b, EXPR_MATRIX) || cc_is(a, b, EXPR_BLADE) ||
                (cc_is(a, b, EXPR_NUMBER) && mpq_sgn(*cc_num(a, b)) >= 0 && mpz_cmp_ui(mpq_denref(*cc_num(a, b)), 1) == 0);
    if (bare) cc_tex(a, b, s, 0, inl);
    else cc_tex_group(a, b, s, inl, "(", ")");
    cc_str_put(s, "^{");
    cc_tex(a, e, s, flip ? 2 : 0, true);
    cc_str_put(s, "}");
}

// One side of a fraction (or a whole product): the number n unless it is 1,
// then the factors side by side, with \cdot before one that starts with a
// digit. Factors of the denominator (over) are powers written with -e.
// `alone`: nothing else stands next to these parts, so a lone sum needs no brackets.
static void cc_tex_side(const ExprArena* a, CcStr* s, mpz_srcptr n, const CcList* l, bool over, bool alone, bool inl) {
    bool num = mpz_cmp_ui(n, 1) != 0 || l->n == 0;
    size_t parts = num + l->n;
    bool wrap = inl && over && parts > 1; // 1/(2 x)
    cc_str_put(s, wrap ? "(" : "");
    if (num) cc_tex_mpz(s, n);
    for (size_t k = 0; k < l->n; k++) {
        ExprIndex x = l->items[k];
        CcStr t = {NULL, 0, 0};
        cc_str_put(&t, "");
        if (over && !cc_is_num_si(a, x - 1, -1)) {
            cc_tex_power(a, expr_start(a, x - 1) - 1, x - 1, true, &t, inl);
        } else {
            if (over) x = expr_start(a, x - 1) - 1; // b^-1 -> b
            bool sum = cc_is(a, x, EXPR_ADD) || cc_is(a, x, EXPR_MUL) || cc_tex_negative(a, x);
            bool op = cc_is(a, x, EXPR_INT) || cc_is(a, x, EXPR_DIFF) || cc_is(a, x, EXPR_GAUSS);
            if ((sum && (!alone || parts > 1)) || (op && k + 1 < l->n)) cc_tex_group(a, x, &t, inl, "(", ")");
            else cc_tex(a, x, &t, 0, inl);
        }
        if (num || k > 0) cc_str_put(s, t.data[0] >= '0' && t.data[0] <= '9' ? " \\cdot " : " ");
        cc_str_put(s, t.data);
        free(t.data);
    }
    cc_str_put(s, wrap ? ")" : "");
}

// A product, or a power that goes under a fraction bar: -\frac{3 x}{2 y^{2}}.
// neg: write -i; 1 when the caller already wrote the minus, 2 when it shows nowhere.
static void cc_tex_product(const ExprArena* a, ExprIndex i, CcStr* s, int neg, bool inl) {
    CcList f = {NULL, 0, 0}, num = {NULL, 0, 0}, den = {NULL, 0, 0};
    cc_tex_flatten(a, &f, i, EXPR_MUL);
    mpq_t c;
    mpq_init(c);
    mpq_set_si(c, neg ? -1 : 1, 1);
    bool keep = false; // matrices and blades keep a fraction in front: \frac{1}{2} e_{12}
    for (size_t k = 0; k < f.n; k++) {
        ExprIndex x = f.items[k];
        if (cc_is(a, x, EXPR_NUMBER)) mpq_mul(c, c, *cc_num(a, x));
        else cc_list_push(cc_tex_over(a, x) ? &den : &num, x);
        keep |= cc_is(a, x, EXPR_MATRIX) || cc_is(a, x, EXPR_BLADE);
    }
    bool minus = mpq_sgn(c) < 0;
    if (minus) {
        cc_str_put(s, "-");
        mpq_neg(c, c);
    }
    if (keep && den.n == 0 && mpz_cmp_ui(mpq_denref(c), 1) != 0) {
        cc_tex_number(s, c, false, inl);
        cc_str_put(s, " ");
        mpq_set_ui(c, 1, 1);
    }
    if (den.n == 0 && mpz_cmp_ui(mpq_denref(c), 1) == 0) {
        cc_tex_side(a, s, mpq_numref(c), &num, false, !minus && neg != 1, inl);
    } else { // with a slash, sums need brackets: (1 + x)/2
        cc_str_put(s, inl ? "" : "\\frac{");
        cc_tex_side(a, s, mpq_numref(c), &num, false, !inl, inl);
        cc_str_put(s, inl ? "/" : "}{");
        cc_tex_side(a, s, mpq_denref(c), &den, true, !inl, inl);
        cc_str_put(s, inl ? "" : "}");
    }
    mpq_clear(c);
    cc_list_free(&f);
    cc_list_free(&num);
    cc_list_free(&den);
}

static void cc_tex(const ExprArena* a, ExprIndex i, CcStr* s, int neg, bool inl) {
    const Expr* e = cc_node(a, i);
    if (e->type == EXPR_NUMBER) {
        cc_tex_number(s, *cc_num(a, i), neg != 0, inl);
        return;
    }
    if (e->type == EXPR_MUL || cc_tex_over(a, i)) {
        cc_tex_product(a, i, s, neg, inl);
        return;
    }
    if (neg) { // not reached: callers negate only numbers and products
        cc_str_put(s, neg == 2 ? "-" : "");
        cc_tex_group(a, i, s, inl, "(", ")");
        return;
    }
    switch (e->type) {
        case EXPR_SYMBOL:
            cc_tex_name(s, cc_sym(a, i));
            break;
        case EXPR_ADD: {
            CcList t = {NULL, 0, 0};
            cc_tex_flatten(a, &t, i, EXPR_ADD);
            if (t.n == 0) cc_str_put(s, "0");
            for (size_t k = 0; k < t.n; k++) {
                bool m = cc_tex_negative(a, t.items[k]);
                cc_str_put(s, m ? (k ? " - " : "-") : (k ? " + " : ""));
                cc_tex(a, t.items[k], s, m, inl);
            }
            cc_list_free(&t);
            break;
        }
        case EXPR_POW:
            cc_tex_power(a, expr_start(a, i - 1) - 1, i - 1, false, s, inl);
            break;
        case EXPR_FUNC:
            if (e->ctx == FUNC_EXP) {
                cc_str_put(s, "e^{");
                cc_tex(a, i - 1, s, 0, true);
                cc_str_put(s, "}");
            } else {
                cc_str_put(s, cc_tex_func((FuncType)e->ctx));
                cc_tex_group(a, i - 1, s, inl, "(", ")");
            }
            break;
        case EXPR_DIFF:
            cc_str_put(s, "\\frac{d}{d");
            cc_tex_name(s, cc_sym(a, i));
            cc_str_put(s, "}");
            cc_tex_group(a, i - 1, s, inl, "(", ")");
            break;
        case EXPR_INT:
            cc_str_put(s, "\\int ");
            if (cc_is(a, i - 1, EXPR_ADD)) cc_tex_group(a, i - 1, s, inl, "(", ")");
            else cc_tex(a, i - 1, s, 0, inl);
            cc_str_put(s, " \\, d");
            cc_tex_name(s, cc_sym(a, i));
            break;
        case EXPR_GAUSS: // E[z ~ N(0, q)](f)
            cc_str_put(s, "\\mathbb{E}_{");
            cc_tex_name(s, cc_sym(a, i));
            cc_str_put(s, " \\sim \\mathcal{N}(0,\\, ");
            cc_tex(a, expr_start(a, i - 1) - 1, s, 0, true);
            cc_str_put(s, ")}");
            cc_tex_group(a, i - 1, s, inl, "[", "]");
            break;
        case EXPR_BLADE: { // e_{12}, or e_{1,10} when an index is outside 0..9
            int first = a->ga_dim ? a->ga_first : 1;
            bool digits = true;
            for (uint32_t k = 0; k < 32; k++)
                if (((e->ctx >> k) & 1) && (first + (int)k < 0 || first + (int)k > 9)) digits = false;
            cc_str_put(s, "e_{");
            bool sep = false;
            for (uint32_t k = 0; k < 32; k++) {
                if (!((e->ctx >> k) & 1)) continue;
                char buf[16];
                snprintf(buf, sizeof(buf), "%s%d", (sep && !digits) ? "," : "", first + (int)k);
                cc_str_put(s, buf);
                sep = true;
            }
            cc_str_put(s, "}");
            break;
        }
        case EXPR_MATRIX: {
            ExprIndex* ent = cc_entries(a, i);
            uint32_t r = cc_rows(a, i), c = cc_cols(a, i);
            cc_str_put(s, "\\begin{pmatrix}");
            for (uint32_t k = 0; k < r * c; k++) {
                cc_str_put(s, k == 0 ? " " : k % c ? " & " : " \\\\ ");
                cc_tex(a, ent[k], s, 0, inl);
            }
            cc_str_put(s, " \\end{pmatrix}");
            free(ent);
            break;
        }
        default:
            cc_str_put(s, "\\text{?}");
    }
}

char* expr_to_latex(const ExprArena* a, ExprIndex idx) {
    CcStr s = {NULL, 0, 0};
    cc_str_put(&s, "");
    if (idx == INVALID_INDEX || idx >= a->used) cc_str_put(&s, "\\mathrm{null}");
    else cc_tex(a, idx, &s, 0, false);
    return s.data;
}

#endif // CYMCALC_IMPLEMENTATION
