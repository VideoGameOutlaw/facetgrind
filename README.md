# Facetgrind

[Open the live demo](https://videogameoutlaw.github.io/facetgrind/)

Facetgrind is a linear and mixed-integer optimisation solver in dependency-free C++20 that can prove its integer answers with certificates, together with a checker for them and a page where a polytope can be cut by hand.

![The bench: a simplex path on a five-sided stone, cuts ground down to the lattice, and a stone cleaved by branch and bound](docs/plate.svg)

> Built by Claude Opus 5.5, published as an experiment.

## What is in it

- **Input:** free and fixed MPS, LP format, and a small [modelling language](docs/language.md) with sets, parameters, indexed constraints, lazy tour constraints and column generation. Error messages give line and column. Output as text, JSON, solution files and basis files.
- **Linear programs:** dual and primal simplex with LU factors and Forrest-Tomlin updates, a homogeneous self-dual interior point method with crossover, presolve with postsolve of primal and dual values, scaling, ranging, Farkas proofs, unbounded rays, irreducible infeasible subsystems.
- **Exact mode:** own big integers and rationals. The final basis is verified, or repaired by exact pivots, so the printed fraction is the optimum.
- **Integer programs:** branch and cut with Gomory, MIR, cover, flow cover, clique and zero-half cuts, reliability branching, propagation, probing, conflict rows, orbital fixing, diving, feasibility pump, RINS and local branching. Up to four threads; the run is the same for any number of them.
- **Certificates:** in the manner of VIPR. `facetgrind-check` verifies them in exact arithmetic and compares them with the model file. The page does it again in TypeScript with separate code.
- **Also:** network simplex for minimum cost flow, and convex QP with an exact final answer.
- **The page:** drag constraints and watch the simplex path, the cuts and the branch tree; check or spoil recorded certificates. Strict TypeScript and SVG, no runtime dependencies, usable with a mouse, a finger or the keyboard.

## How it works

The [algorithms](docs/algorithms.md) and the [certificates](docs/certificates.md) have their own pages. In short:

The floating point simplex keeps a sparse LU of the basis. A pivot replaces one column; the Forrest-Tomlin update repairs U with one row eta instead of refactoring, and each triangular solve visits only the entries that a depth-first search can reach. The dual ratio test passes breakpoints of boxed variables by flipping them to their other bound as long as that still pays.

Cuts are not trusted to floating point. A tableau row supplies multipliers, which are rounded to fractions over a common denominator. From there on the aggregation, the rounding and the resulting inequality are rational, and the routine that makes the cut also writes its derivation: assume the integral form behind the rounding is at most k, or at least k + 1, and show that the cut follows in both cases.

When the search is done, every leaf of the tree is proved again. The node's dual values are rounded to short fractions, the combination is recomputed exactly, and variable bounds absorb what does not cancel. If the bound is still too weak, the leaf's LP is solved in rationals, and if even that falls short, the leaf is branched further. So a certified optimum does not depend on any tolerance.

## Build and run

C++20 compiler, nothing else.

```
cmake -S . -B build && cmake --build build -j 4     # or: ./build.sh
build/facetgrind solve examples/blending.fgm --exact --ranging
build/facetgrind solve examples/lotsizing.fgm --proof lot.vipr
build/facetgrind-check lot.vipr --model examples/lotsizing.fgm
build/facetgrind iis examples/conflict.lp
build/facetgrind flow examples/network.min
build/facetgrind --help
```

The examples cover crew rostering, cutting stock by column generation, a travelling salesman tour with lazy rows, lot sizing, sudoku, facility location, bin packing, a portfolio QP and blending.

A model looks like this:

```
set ITEMS := 1..12;
set BINS := 1..6;
param size {ITEMS} := 1 42, 2 33, 3 33, 4 27, 5 27, 6 24, 7 21, 8 18, 9 18, 10 15, 11 12, 12 9;
var put {ITEMS, BINS} binary;
var used {BINS} binary;
minimize bins: sum{b in BINS} used[b];
subject to placed {i in ITEMS}: sum{b in BINS} put[i, b] = 1;
subject to capacity {b in BINS}: sum{i in ITEMS} size[i] * put[i, b] <= 60 * used[b];
```

The page: `cd web && npm ci && npm test && npm run build`, then serve `web/dist`.

## Tests

`ctest --test-dir build`, or run the `test_*` programs. `FACETGRIND_TEST_SCALE=5` makes the random tests five times longer.

- `tools/oracle.py` compares every LP method, the exact mode and the MILP solver with an independent rational tableau simplex and plain enumeration in Python, and checks every certificate.
- `test_mip` enumerates every point of its random integer programs.
- `tools/blackbox.py` drives the command line from outside, `tools/fixtures.py --check` compares the solver with the answers the page was tested against, `tools/mutants.py` plants bugs and expects the tests to notice.

Measured with Apple clang 17 at `-O2` on an Intel Mac, 2026-12-01:

- 20,003 random LPs (3,429 optimal, 11,206 infeasible, 5,368 unbounded), each by six LP runs and the exact mode: no disagreement with the oracle, worst KKT residual 5e-13.
- 30,000 random integer programs against enumeration with varying settings: no disagreement.
- 2,003 random mixed-integer programs against enumeration with exact LPs: no disagreement, and the checker accepted all 2,003 certificates.
- 28 planted bugs, 28 caught. Two real defects turned up on the way: wrong duals from postsolve of forcing rows, and certificates that the checker refused when an infeasible leaf met a negative optimum. Both are fixed and have regression tests.
- All test programs and a sample of the oracle pass under the address and undefined behaviour sanitizers.

`tools/bench.py build` on generated instances (seconds, one run; answers of all methods are compared):

| LP | rows x columns | dual s | primal s | barrier + crossover s | exact check s | objective |
|---|---|---|---|---|---|---|
| sparse-300x500 | 300 x 500 | 0.04 | 0.05 | 0.08 | 0.11 | 6180.523019 |
| sparse-1000x1500 | 1000 x 1500 | 0.21 | 0.52 | 0.96 | 0.95 | 19392.83941 |
| transport-40x60 | 100 x 2400 | 0.00 | 0.04 | 0.01 | 0.00 | 2117 |
| production-40x20 | 840 x 1600 | 0.02 | 0.05 | 0.04 | 0.02 | 100333.75 |
| sparse-3000x5000 | 3000 x 5000 | 1.50 | 5.50 | 19.23 | 8.19 | 61557.67561 |
| transport-80x120 | 200 x 9600 | 0.01 | 0.42 | 0.05 | 0.02 | 2730 |
| production-120x40 | 4920 x 9600 | 0.59 | 1.50 | 0.35 | 0.59 | 595180.5365 |

| MILP | nodes | seconds | 4 threads s | no cuts: nodes | objective |
|---|---|---|---|---|---|
| knapsack-5x30 | 1 | 0.04 | 0.04 | 5 | 724 |
| setcover-60x80 | 7 | 1.38 | 1.40 | 5 | 46 |
| fixedcharge-4x8 | 1 | 0.01 | 0.01 | 375 | 351 |
| knapsack-8x40 | 263 | 0.52 | 0.51 | 265 | 915 |
| setcover-120x150 | 1 | 1.63 | 1.64 | 9 | 70 |
| fixedcharge-5x12 | 33 | 0.13 | 0.12 | 2969 | 471 |

On trees this small the batches rarely fill, so four threads gain nothing here.

## Limitations

- It is not competitive with production solvers. Think of LPs with thousands of rows and MILPs with a few hundred variables. There is no parallelism inside a single LP.
- Cuts are separated at the root only. Presolve is for pure LPs; integer programs get propagation and probing instead.
- Without `--proof`, integer optimality rests on floating point bounds with small tolerances, unless a row of integer variables has coefficients beyond ten million (as coprime integers): then the leaves are proved exactly as with `--proof`. The reported solution itself is always exactly feasible. With `--proof` the search is exact but orbital fixing is off, because the certificate format has no rule for symmetry.
- A certificate of a column generation model covers the final restricted master. That no other column can help is decided in rationals by the program and not written into the certificate.
- Exact LPs use plain rational LU factors. Numbers can grow long, and beyond a few thousand rows this gets slow.
- The objective of a QP must be convex, its constraints linear and its variables continuous. The method is dense and meant for small problems; answers are exact up to 60 variables and rows and usually up to 160.
- General integer variables beyond 1e15 are not handled.
- Symmetry detection gives up on models with more than 600 rows and columns together.
- The LP format writer rounds fractions that are not integers to double precision. MPS keeps every finite decimal.

## Licence

MIT
