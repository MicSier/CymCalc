# Notebooks

Jupyter notebooks that show CymCalc at work, cell by cell, with their outputs stored. They run in the C kernel
of [HJKernel](https://github.com/MicSier/HJKernel), and each one follows one or more of the programs in
`examples/`.

| notebook | shows | follows |
|---|---|---|
| `01_basics.ipynb` | exact numbers and symbols, the postfix expression stack, canonical form, expansion, substitution and evaluation | `number_arithmetic.c`, `symbol_and_number_arithmetic.c`, `stack_operations.c`, `evaluation.c` |
| `02_calculus.ipynb` | derivatives and integrals, nested expressions, unevaluated derivative and integral nodes | `calculus.c`, `stack_operations.c` |
| `03_linear_algebra.ipynb` | matrix algebra, determinants and characteristic polynomials, vectors, matrix calculus, linear systems | `linear_algebra.c` |
| `04_geometric_algebra.ipynb` | basis blades, rotors, spacetime algebra, plane projective geometric algebra, multivector calculus | `geometric_algebra.c` |
| `05_latex.ipynb` | `expr_to_latex` on every kind of expression, typeset | `latex.c` |
| `06_mean_field_rg.ipynb` | Gaussian expectations: signal propagation in deep networks, the critical line plotted | `mean_field_rg.c` |
| `07_cumulants.ipynb` | moments and cumulants of Lévy laws, Wick powers, Gram–Charlier coefficients | `cumulants.c` |
| `08_generators.ipynb` | generators of diffusions on polynomials, generator matrices, short-time series | `generators.c` |

In `07_cumulants.ipynb` and `08_generators.ipynb` the examples' acceptance checks are recorded as HJKernel checks, so a
cell fails if one of them does.

## Running the notebooks

You need Jupyter, a C compiler and GMP (on Linux `apt install libgmp-dev`), on Linux: the notebooks'
`//%use:` lines work only there for now. TinyCC (`tcc`) makes cells build faster. Build and register
HJKernel's C kernel (its `main` from December 2026 on, which has `hj_plot.h`):

```sh
git clone https://github.com/MicSier/HJKernel && cd HJKernel
cc -o nob nob.c && ./nob && ./nob install
```

Then open a notebook in JupyterLab from this folder and choose the C kernel. In the first code cell,
`//%cflags: -I..` lets cells find `cymcalc.h` one folder up, `//%use: gmp` loads GMP, and
`//%use: cymcalc.h impl=CYMCALC_IMPLEMENTATION` builds CymCalc's implementation once (kept in
`~/.cache/hjkernel`, and rebuilt when `cymcalc.h` changes).

## Checking them

HJKernel's `tools/hj_test.py` runs notebooks headless, each in a fresh kernel, and compares every cell's output
with the stored one:

```sh
pip install nbclient
python path/to/HJKernel/tools/hj_test.py notebooks/*.ipynb
```

After a change to `cymcalc.h` that changes an output on purpose, rerun the notebook (Kernel > Restart Kernel and
Run All Cells) and save it, as you would re-record a regression baseline.
