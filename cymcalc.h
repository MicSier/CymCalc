#ifndef CYMCALC_H
#define CYMCALC_H

#include <gmp.h>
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
// lock-step with the node stack.

typedef enum {
    EXPR_NUMBER, // ctx = slot in arena->nums
    EXPR_SYMBOL, // ctx = slot in arena->syms
    EXPR_ADD,    // ctx = arity (number of operands)
    EXPR_MUL,    // ctx = arity (number of operands)
    EXPR_POW,    // 2 operands: base, exponent
    EXPR_FUNC,   // ctx = FuncType, 1 operand
    EXPR_DIFF,   // ctx = slot in arena->syms (variable), 1 operand
    EXPR_INT     // ctx = slot in arena->syms (variable), 1 operand
} ExprType;

// Supported functions
typedef enum {
    FUNC_SIN,
    FUNC_COS,
    FUNC_EXP,
    FUNC_LOG
} FuncType;

typedef size_t ExprIndex;

typedef struct {
    ExprType type;
    uint32_t ctx;
} Expr;

#define MAX_EXPR_COUNT 10000
#define INVALID_INDEX ((ExprIndex)-1)

typedef struct {
    mpq_t pool[MAX_EXPR_COUNT];
    size_t used;
} NumArena;

typedef struct {
    char* pool[MAX_EXPR_COUNT];
    size_t used;
} SymArena;

typedef struct {
    Expr pool[MAX_EXPR_COUNT];
    NumArena nums;
    SymArena syms;
    size_t used;
} ExprArena;

//-----------------------------------------------
// Constructors (push onto the stack)
//-----------------------------------------------

// Leaves
ExprIndex expr_number(ExprArena* arena, const char* num_str);
ExprIndex expr_number_mpq(ExprArena* arena, const mpq_t value);
ExprIndex expr_symbol(ExprArena* arena, const char* name);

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

//-----------------------------------------------
// Stack management
//-----------------------------------------------

void expr_arena_init(ExprArena* arena);
void expr_arena_clear(ExprArena* arena);   // pop everything, release numbers and names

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

Expr* expr_at(ExprArena* arena, ExprIndex idx);
ExprType expr_type(const ExprArena* arena, ExprIndex idx);
uint32_t expr_arity(const ExprArena* arena, ExprIndex idx);
ExprIndex expr_start(const ExprArena* arena, ExprIndex idx);           // first node of the slice
size_t expr_size(const ExprArena* arena, ExprIndex idx);               // nodes in the slice
ExprIndex expr_child(const ExprArena* arena, ExprIndex idx, uint32_t k); // k-th operand
mpq_t* expr_value(ExprArena* arena, ExprIndex idx);                    // EXPR_NUMBER only
const char* expr_name(const ExprArena* arena, ExprIndex idx);          // SYMBOL / DIFF / INT
FuncType expr_ftype(const ExprArena* arena, ExprIndex idx);            // EXPR_FUNC only

int expr_equal(const ExprArena* arena, ExprIndex a_idx, ExprIndex b_idx);

//-----------------------------------------------
// Core Operations (push result, return its root)
//-----------------------------------------------

ExprIndex expr_simplify(ExprArena* arena, ExprIndex e);
// Return INVALID_INDEX (and leave the stack unchanged) when no rule applies.
ExprIndex expr_differentiate(ExprArena* arena, ExprIndex e, const char* var);
ExprIndex expr_integrate(ExprArena* arena, ExprIndex e, const char* var);

// Substitute symbol -> number.
ExprIndex expr_substitute(ExprArena* arena, ExprIndex e, const char* symbol, const char* value_str);

double expr_eval_numeric(const ExprArena* arena, ExprIndex e);

//-----------------------------------------------
// Printing
//-----------------------------------------------

void expr_print(const ExprArena* arena, ExprIndex idx);
void expr_fprint(FILE* f, const ExprArena* arena, ExprIndex idx);
// Infix notation; the returned string is heap-allocated. Caller must free it.
char* expr_to_string(const ExprArena* arena, ExprIndex idx);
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
    return t == EXPR_SYMBOL || t == EXPR_DIFF || t == EXPR_INT;
}

static uint32_t cc_new_num(ExprArena* a) {
    if (a->nums.used >= MAX_EXPR_COUNT) cc_die("number pool out of memory");
    mpq_init(a->nums.pool[a->nums.used]);
    return (uint32_t)a->nums.used++;
}

static uint32_t cc_new_sym(ExprArena* a, const char* s) {
    if (a->syms.used >= MAX_EXPR_COUNT) cc_die("symbol pool out of memory");
    size_t n = strlen(s) + 1;
    char* copy = (char*)malloc(n);
    if (!copy) cc_die("out of memory");
    memcpy(copy, s, n);
    a->syms.pool[a->syms.used] = copy;
    return (uint32_t)a->syms.used++;
}

static ExprIndex cc_push_node(ExprArena* a, ExprType type, uint32_t ctx) {
    if (a->used >= MAX_EXPR_COUNT) {
        fprintf(stderr, "ExprArena out of memory!\n");
        exit(1);
    }
    a->pool[a->used].type = type;
    a->pool[a->used].ctx = ctx;
    return a->used++;
}

static ExprIndex cc_push_num_si(ExprArena* a, long n, unsigned long d) {
    uint32_t slot = cc_new_num(a);
    mpq_set_si(a->nums.pool[slot], n, d);
    mpq_canonicalize(a->nums.pool[slot]);
    return cc_push_node(a, EXPR_NUMBER, slot);
}

static const mpq_t* cc_num(const ExprArena* a, ExprIndex i) {
    return (const mpq_t*)&a->nums.pool[a->pool[i].ctx];
}

static const char* cc_sym(const ExprArena* a, ExprIndex i) {
    return a->syms.pool[a->pool[i].ctx];
}

static bool cc_is(const ExprArena* a, ExprIndex i, ExprType t) {
    return a->pool[i].type == t;
}

// Is node i the number n?
static bool cc_is_num_si(const ExprArena* a, ExprIndex i, long n) {
    return cc_is(a, i, EXPR_NUMBER) && mpq_cmp_si(*cc_num(a, i), n, 1) == 0;
}

static bool cc_is_var(const ExprArena* a, ExprIndex i, const char* var) {
    return cc_is(a, i, EXPR_SYMBOL) && strcmp(cc_sym(a, i), var) == 0;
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
    a->used = 0;
    a->nums.used = 0;
    a->syms.used = 0;
}

void expr_pop(ExprArena* a) {
    if (a->used == 0) return;
    const Expr* e = &a->pool[a->used - 1];
    // Side pools grow in lock-step with the node stack, so the top node owns
    // the top slot.
    if (e->type == EXPR_NUMBER) {
        mpq_clear(a->nums.pool[--a->nums.used]);
    } else if (cc_has_sym(e->type)) {
        free(a->syms.pool[--a->syms.used]);
    }
    a->used--;
}

void expr_reset(ExprArena* a, size_t mark) {
    while (a->used > mark) expr_pop(a);
}

void expr_arena_clear(ExprArena* a) {
    expr_reset(a, 0);
}

size_t expr_mark(const ExprArena* a) {
    return a->used;
}

ExprIndex expr_copy(ExprArena* a, ExprIndex root) {
    if (root == INVALID_INDEX) return INVALID_INDEX;
    ExprIndex s = expr_start(a, root);
    for (ExprIndex i = s; i <= root; i++) {
        Expr e = a->pool[i];
        if (e.type == EXPR_NUMBER) {
            uint32_t slot = cc_new_num(a);
            mpq_set(a->nums.pool[slot], a->nums.pool[e.ctx]);
            e.ctx = slot;
        } else if (cc_has_sym(e.type)) {
            e.ctx = cc_new_sym(a, a->syms.pool[e.ctx]);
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
        if (a->pool[i].type == EXPR_NUMBER) nbase--;
        else if (cc_has_sym(a->pool[i].type)) sbase--;
    }
    size_t dst = mark, nd = nbase, sd = sbase;
    for (ExprIndex i = s; i <= root; i++) {
        Expr e = a->pool[i];
        if (e.type == EXPR_NUMBER) {
            if (e.ctx != nd) mpq_swap(a->nums.pool[nd], a->nums.pool[e.ctx]);
            e.ctx = (uint32_t)nd++;
        } else if (cc_has_sym(e.type)) {
            if (e.ctx != sd) {
                char* t = a->syms.pool[sd];
                a->syms.pool[sd] = a->syms.pool[e.ctx];
                a->syms.pool[e.ctx] = t;
            }
            e.ctx = (uint32_t)sd++;
        }
        a->pool[dst++] = e;
    }
    while (a->nums.used > nd) mpq_clear(a->nums.pool[--a->nums.used]);
    while (a->syms.used > sd) free(a->syms.pool[--a->syms.used]);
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
    return &a->pool[index];
}

ExprType expr_type(const ExprArena* a, ExprIndex idx) {
    return a->pool[idx].type;
}

uint32_t expr_arity(const ExprArena* a, ExprIndex idx) {
    const Expr* e = &a->pool[idx];
    switch (e->type) {
        case EXPR_NUMBER:
        case EXPR_SYMBOL: return 0;
        case EXPR_ADD:
        case EXPR_MUL:    return e->ctx;
        case EXPR_POW:    return 2;
        case EXPR_FUNC:
        case EXPR_DIFF:
        case EXPR_INT:    return 1;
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
    return &a->nums.pool[e->ctx];
}

const char* expr_name(const ExprArena* a, ExprIndex idx) {
    if (!cc_has_sym(a->pool[idx].type)) cc_die("expr_name: node has no name");
    return cc_sym(a, idx);
}

FuncType expr_ftype(const ExprArena* a, ExprIndex idx) {
    if (a->pool[idx].type != EXPR_FUNC) cc_die("expr_ftype: not a function");
    return (FuncType)a->pool[idx].ctx;
}

int expr_equal(const ExprArena* a, ExprIndex x, ExprIndex y) {
    if (x == y) return 1;
    if (x == INVALID_INDEX || y == INVALID_INDEX) return 0;

    // Postfix order plus arities determines the tree uniquely, so two
    // expressions are equal exactly when their slices match node by node.
    ExprIndex xs = expr_start(a, x), ys = expr_start(a, y);
    if (x - xs != y - ys) return 0;
    for (size_t k = 0; k <= x - xs; k++) {
        const Expr* p = &a->pool[xs + k];
        const Expr* q = &a->pool[ys + k];
        if (p->type != q->type) return 0;
        if (p->type == EXPR_NUMBER) {
            if (!mpq_equal(a->nums.pool[p->ctx], a->nums.pool[q->ctx])) return 0;
        } else if (cc_has_sym(p->type)) {
            if (strcmp(a->syms.pool[p->ctx], a->syms.pool[q->ctx]) != 0) return 0;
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
    if (mpq_set_str(a->nums.pool[slot], num_str, 10) != 0) {
        fprintf(stderr, "Invalid rational string: %s\n", num_str);
        exit(1);
    }
    mpq_canonicalize(a->nums.pool[slot]);
    return cc_push_node(a, EXPR_NUMBER, slot);
}

ExprIndex expr_number_mpq(ExprArena* a, const mpq_t value) {
    uint32_t slot = cc_new_num(a);
    mpq_set(a->nums.pool[slot], value);
    return cc_push_node(a, EXPR_NUMBER, slot);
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
        case FUNC_LOG: break;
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
        default:       return "unknown_func";
    }
}

static void cc_write(const ExprArena* a, ExprIndex i, CcStr* s) {
    const Expr* e = &a->pool[i];
    switch (e->type) {
        case EXPR_NUMBER:
            cc_str_mpq(s, a->nums.pool[e->ctx]);
            break;
        case EXPR_SYMBOL:
            cc_str_put(s, a->syms.pool[e->ctx]);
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
            cc_str_put(s, a->syms.pool[e->ctx]);
            cc_str_put(s, "(");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")");
            break;
        case EXPR_INT:
            cc_str_put(s, "∫(");
            cc_write(a, i - 1, s);
            cc_str_put(s, ")d");
            cc_str_put(s, a->syms.pool[e->ctx]);
            break;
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
    const Expr* e = &a->pool[i];
    switch (e->type) {
        case EXPR_NUMBER: gmp_snprintf(buf, n, "NUMBER: %Qd", a->nums.pool[e->ctx]); break;
        case EXPR_SYMBOL: snprintf(buf, n, "SYMBOL: %s", a->syms.pool[e->ctx]); break;
        case EXPR_ADD:    snprintf(buf, n, "ADD/%u", e->ctx); break;
        case EXPR_MUL:    snprintf(buf, n, "MUL/%u", e->ctx); break;
        case EXPR_POW:    snprintf(buf, n, "POW"); break;
        case EXPR_FUNC:   snprintf(buf, n, "FUNC: %s", func_type_name((FuncType)e->ctx)); break;
        case EXPR_DIFF:   snprintf(buf, n, "DIFF w.r.t. %s", a->syms.pool[e->ctx]); break;
        case EXPR_INT:    snprintf(buf, n, "INTEGRAL w.r.t. %s", a->syms.pool[e->ctx]); break;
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

ExprIndex expr_substitute(ExprArena* a, ExprIndex root, const char* symbol, const char* value_str) {
    if (root == INVALID_INDEX) return INVALID_INDEX;
    size_t mark = expr_mark(a);
    // Leaves map to leaves, so the postfix layout is preserved node for node.
    ExprIndex s = expr_start(a, root);
    for (ExprIndex i = s; i <= root; i++) {
        ExprType t = a->pool[i].type;
        if (t == EXPR_SYMBOL && strcmp(cc_sym(a, i), symbol) == 0) {
            expr_number(a, value_str);
        } else if ((t == EXPR_DIFF || t == EXPR_INT) && strcmp(cc_sym(a, i), symbol) == 0) {
            fprintf(stderr, "Cannot substitute %s into an unevaluated %s operator over %s; simplify first.\n",
                    symbol, t == EXPR_DIFF ? "derivative" : "integral", symbol);
            expr_reset(a, mark);
            return INVALID_INDEX;
        } else {
            Expr e = a->pool[i];
            if (t == EXPR_NUMBER) {
                uint32_t slot = cc_new_num(a);
                mpq_set(a->nums.pool[slot], a->nums.pool[e.ctx]);
                e.ctx = slot;
            } else if (cc_has_sym(t)) {
                e.ctx = cc_new_sym(a, a->syms.pool[e.ctx]);
            }
            cc_push_node(a, e.type, e.ctx);
        }
    }
    return a->used - 1;
}

double expr_eval_numeric(const ExprArena* a, ExprIndex root) {
    if (root == INVALID_INDEX || root >= a->used) {
        fprintf(stderr, "expr_eval_numeric called with NULL expression.\n");
        exit(1);
    }
    // Classic RPN evaluation with a value stack.
    ExprIndex s = expr_start(a, root);
    double* vals = (double*)malloc((root - s + 1) * sizeof(double));
    if (!vals) cc_die("out of memory");
    size_t top = 0;

    for (ExprIndex i = s; i <= root; i++) {
        const Expr* e = &a->pool[i];
        switch (e->type) {
            case EXPR_NUMBER:
                vals[top++] = mpq_get_d(a->nums.pool[e->ctx]);
                break;
            case EXPR_SYMBOL:
                fprintf(stderr, "Cannot evaluate expression with free symbol: %s\n", a->syms.pool[e->ctx]);
                exit(1);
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
                    default:
                        fprintf(stderr, "Unknown function in expr_eval_numeric.\n");
                        exit(1);
                }
                vals[top - 1] = x;
                break;
            }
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
    free(vals);
    return result;
}

//-----------------------------------------------
// Differentiation
//-----------------------------------------------
// Each cc_* routine below pushes exactly its result on top of the stack, or
// returns INVALID_INDEX with the stack restored.

static ExprIndex cc_diff(ExprArena* a, ExprIndex i, const char* var) {
    size_t mark = expr_mark(a);
    Expr e = a->pool[i];

    switch (e.type) {
        case EXPR_NUMBER:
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
                mpq_sub(a->nums.pool[a->pool[nm1].ctx], a->nums.pool[a->pool[nm1].ctx], one);
                mpq_clear(one);
                cc_push_node(a, EXPR_POW, 0);
                return cc_push_node(a, EXPR_MUL, 2);
            }
            fprintf(stderr, "Power rule for general expressions not implemented yet.\n");
            return INVALID_INDEX;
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

        case EXPR_DIFF:
        case EXPR_INT:
            // Nested unevaluated operators: simplify evaluates the inner one first.
            return INVALID_INDEX;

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
    Expr e = a->pool[i];

    switch (e.type) {
        case EXPR_NUMBER:
            // ∫c dx = c * x
            expr_copy(a, i);
            expr_symbol(a, var);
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
                mpq_inv(a->nums.pool[a->pool[coeff].ctx], np1);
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
                default:
                    fprintf(stderr, "Unknown function in Integration.\n");
                    exit(1);
            }
        }

        case EXPR_DIFF:
        case EXPR_INT:
            // Nested unevaluated operators: simplify evaluates the inner one first.
            return INVALID_INDEX;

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
// Simplification
//-----------------------------------------------

static ExprIndex cc_simplify(ExprArena* a, ExprIndex i);

static ExprIndex cc_push_num_binop(ExprArena* a, ExprIndex x, ExprIndex y, bool mul) {
    uint32_t slot = cc_new_num(a);
    if (mul) mpq_mul(a->nums.pool[slot], *cc_num(a, x), *cc_num(a, y));
    else mpq_add(a->nums.pool[slot], *cc_num(a, x), *cc_num(a, y));
    return cc_push_node(a, EXPR_NUMBER, slot);
}

// Left operand types that get swapped behind a numeric right operand.
static bool cc_swappable(const ExprArena* a, ExprIndex i) {
    ExprType t = a->pool[i].type;
    return t == EXPR_SYMBOL || t == EXPR_FUNC || t == EXPR_MUL || t == EXPR_ADD;
}

static bool cc_is_binary(const ExprArena* a, ExprIndex i, ExprType t) {
    return a->pool[i].type == t && a->pool[i].ctx == 2;
}

// L + R for already simplified L and R.
static ExprIndex cc_simplify_add2(ExprArena* a, ExprIndex L, ExprIndex R) {
    size_t mark = expr_mark(a);

    // number + number -> number
    if (cc_is(a, L, EXPR_NUMBER) && cc_is(a, R, EXPR_NUMBER))
        return cc_push_num_binop(a, L, R, false);

    // 0 + x -> x,  x + 0 -> x
    if (cc_is_num_si(a, L, 0)) return cc_simplify(a, R);
    if (cc_is_num_si(a, R, 0)) return cc_simplify(a, L);

    // x + c -> c + x
    if (cc_swappable(a, L) && cc_is(a, R, EXPR_NUMBER)) {
        ExprIndex swapped = cc_push_op2(a, EXPR_ADD, 2, R, L);
        return expr_keep(a, mark, cc_simplify(a, swapped));
    }

    // a*x + b*x -> (a+b)*x
    if (cc_is_binary(a, L, EXPR_MUL) && cc_is_binary(a, R, EXPR_MUL)) {
        ExprIndex c = expr_child(a, L, 0), x1 = expr_child(a, L, 1);
        ExprIndex b = expr_child(a, R, 0), x2 = expr_child(a, R, 1);
        if (expr_equal(a, x1, x2)) {
            ExprIndex sum = cc_simplify(a, cc_push_op2(a, EXPR_ADD, 2, c, b));
            return expr_keep(a, mark, cc_push_op2(a, EXPR_MUL, 2, sum, x1));
        }
    }

    return cc_push_op2(a, EXPR_ADD, 2, L, R);
}

// L * R for already simplified L and R.
static ExprIndex cc_simplify_mul2(ExprArena* a, ExprIndex L, ExprIndex R) {
    size_t mark = expr_mark(a);

    // number * number -> number
    if (cc_is(a, L, EXPR_NUMBER) && cc_is(a, R, EXPR_NUMBER))
        return cc_push_num_binop(a, L, R, true);

    // 1 * x -> x,  0 * x -> 0
    if (cc_is_num_si(a, L, 1)) return cc_simplify(a, R);
    if (cc_is_num_si(a, L, 0)) return cc_push_num_si(a, 0, 1);

    // x * c -> c * x
    if (cc_swappable(a, L) && cc_is(a, R, EXPR_NUMBER)) {
        ExprIndex swapped = cc_push_op2(a, EXPR_MUL, 2, R, L);
        return expr_keep(a, mark, cc_simplify(a, swapped));
    }

    // c * (d * x) -> (c*d) * x
    if (cc_is(a, L, EXPR_NUMBER) && cc_is_binary(a, R, EXPR_MUL)) {
        ExprIndex rl = expr_child(a, R, 0), rr = expr_child(a, R, 1);
        ExprIndex merged = cc_is(a, rl, EXPR_NUMBER) ? cc_push_num_binop(a, L, rl, true)
                                                     : cc_push_op2(a, EXPR_MUL, 2, L, rl);
        ExprIndex prod = cc_push_op2(a, EXPR_MUL, 2, merged, rr);
        return expr_keep(a, mark, cc_simplify(a, prod));
    }

    // c * (d + x) -> (c*d) + (c * x)
    if (cc_is(a, L, EXPR_NUMBER) && cc_is_binary(a, R, EXPR_ADD)) {
        ExprIndex rl = expr_child(a, R, 0), rr = expr_child(a, R, 1);
        ExprIndex merged = cc_is(a, rl, EXPR_NUMBER) ? cc_push_num_binop(a, L, rl, true)
                                                     : cc_push_op2(a, EXPR_MUL, 2, L, rl);
        ExprIndex rest = cc_push_op2(a, EXPR_MUL, 2, L, rr);
        ExprIndex sum = cc_push_op2(a, EXPR_ADD, 2, merged, rest);
        return expr_keep(a, mark, cc_simplify(a, sum));
    }

    // x * x -> x^2
    if (expr_equal(a, L, R)) {
        expr_copy(a, L);
        cc_push_num_si(a, 2, 1);
        ExprIndex sq = cc_push_node(a, EXPR_POW, 0);
        return expr_keep(a, mark, cc_simplify(a, sq));
    }

    // x^a * x^b -> x^(a+b)
    if (cc_is(a, L, EXPR_POW) && cc_is(a, R, EXPR_POW)) {
        ExprIndex base1 = expr_child(a, L, 0), base2 = expr_child(a, R, 0);
        if (expr_equal(a, base1, base2)) {
            ExprIndex exp_sum = cc_simplify(a, cc_push_op2(a, EXPR_ADD, 2, L - 1, R - 1));
            return expr_keep(a, mark, cc_push_op2(a, EXPR_POW, 0, base1, exp_sum));
        }
    }

    return cc_push_op2(a, EXPR_MUL, 2, L, R);
}

static ExprIndex cc_simplify(ExprArena* a, ExprIndex i) {
    size_t mark = expr_mark(a);
    Expr e = a->pool[i];

    switch (e.type) {
        case EXPR_NUMBER:
        case EXPR_SYMBOL:
            return expr_copy(a, i);

        case EXPR_ADD:
        case EXPR_MUL: {
            bool is_add = e.type == EXPR_ADD;
            uint32_t n = e.ctx;
            if (n == 0) return cc_push_num_si(a, is_add ? 0 : 1, 1);

            // Fold operands left to right with the binary rules; each partial
            // result is kept at the mark so the next operand lands next to it.
            ExprIndex buf[CC_KIDS_INLINE];
            ExprIndex* kids = cc_kids(a, i, &n, buf);
            ExprIndex acc = cc_simplify(a, kids[0]);
            for (uint32_t k = 1; k < n; k++) {
                ExprIndex r = cc_simplify(a, kids[k]);
                ExprIndex m = is_add ? cc_simplify_add2(a, acc, r) : cc_simplify_mul2(a, acc, r);
                acc = expr_keep(a, mark, m);
            }
            cc_kids_free(kids, buf);
            return acc;
        }

        case EXPR_POW: {
            ExprIndex B = cc_simplify(a, expr_child(a, i, 0));
            ExprIndex X = cc_simplify(a, i - 1);

            if (cc_is_num_si(a, X, 0)) { // x^0 -> 1
                expr_reset(a, mark);
                return cc_push_num_si(a, 1, 1);
            }
            if (cc_is_num_si(a, X, 1))   // x^1 -> x
                return expr_keep(a, mark, cc_simplify(a, B));
            if (cc_is_num_si(a, B, 0)) { // 0^x -> 0
                expr_reset(a, mark);
                return cc_push_num_si(a, 0, 1);
            }
            if (cc_is_num_si(a, B, 1)) { // 1^x -> 1
                expr_reset(a, mark);
                return cc_push_num_si(a, 1, 1);
            }
            // c^n -> number, for rational c and integer n
            if (cc_is(a, B, EXPR_NUMBER) && cc_is(a, X, EXPR_NUMBER) &&
                mpz_cmp_ui(mpq_denref(*cc_num(a, X)), 1) == 0 &&
                mpz_fits_slong_p(mpq_numref(*cc_num(a, X)))) {
                long n = mpz_get_si(mpq_numref(*cc_num(a, X)));
                unsigned long m = n < 0 ? 0UL - (unsigned long)n : (unsigned long)n;
                uint32_t slot = cc_new_num(a);
                mpq_ptr r = a->nums.pool[slot];
                mpz_pow_ui(mpq_numref(r), mpq_numref(*cc_num(a, B)), m);
                mpz_pow_ui(mpq_denref(r), mpq_denref(*cc_num(a, B)), m);
                if (n < 0) mpq_inv(r, r); // base is nonzero here: 0^x was handled above
                ExprIndex c = cc_push_node(a, EXPR_NUMBER, slot);
                return expr_keep(a, mark, c);
            }
            return cc_push_node(a, EXPR_POW, 0); // B, X are already on top
        }

        case EXPR_FUNC:
            cc_simplify(a, i - 1);
            return cc_push_node(a, EXPR_FUNC, e.ctx);

        case EXPR_DIFF:
        case EXPR_INT: {
            // Evaluate the operator if we can, otherwise keep it symbolic.
            const char* var = a->syms.pool[e.ctx];
            ExprIndex inner = cc_simplify(a, i - 1);
            size_t inner_mark = expr_mark(a);
            ExprIndex done = e.type == EXPR_DIFF ? cc_diff(a, inner, var) : cc_int(a, inner, var);
            if (done != INVALID_INDEX)
                return expr_keep(a, mark, cc_simplify(a, done));
            expr_reset(a, inner_mark);
            return cc_push_node(a, e.type, cc_new_sym(a, var));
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

#endif // CYMCALC_IMPLEMENTATION
