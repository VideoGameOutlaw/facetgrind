# Algorithms

## Numbers

`src/num`: sign-magnitude integers with Karatsuba multiplication, Knuth's algorithm D and Lehmer's gcd; rationals
that stay in two 64-bit words while they fit. Models are stored as rationals. Floating point code works on a copy.

## Linear programming (`src/lp`)

Rows get logical variables: `A x - r = 0` with bounds on `x` and `r`.

- **Basis matrix** (`lu.cpp`). Markowitz ordering with threshold 0.1, searching at most four rows or columns.
  Forrest-Tomlin updates: the leaving row of U is eliminated by a row eta whose entries come from a triangular solve.
  The new diagonal is compared with the pivot predicted by the ratio test; a mismatch forces refactorisation.
  Every triangular solve first finds the reachable entries by depth-first search (Gilbert and Peierls) and falls back
  to a full sweep when more than a fifth of the matrix is reached.
- **Dual simplex** (`dual.cpp`). Dual steepest edge. The ratio test walks the breakpoints in groups, flipping boxed
  variables while the slope stays positive, and takes the largest pivot in the last group (Harris with a tolerance).
  Costs are perturbed at the start; reduced costs that end on the wrong side are shifted. Afterwards the true costs
  return and the primal simplex cleans up.
- **Primal simplex** (`primal.cpp`). Phase 1 minimises the sum of infeasibilities with a piecewise linear ratio test.
  Devex pricing. Bounds are perturbed when progress stalls, and the dual simplex repairs what that cost. Bland's rule
  is the last resort.
- **Interior point** (`ipm.cpp`). The homogeneous self-dual model with Mehrotra's predictor and corrector, so
  infeasible and unbounded problems end with a certificate. Normal equations by sparse Cholesky with an approximate
  minimum degree ordering on the quotient graph; dense columns go through a Woodbury correction.
- **Crossover.** A basis is chosen by distance from the bounds; every other interior variable is pushed to a bound and
  enters the basis if something blocks it; the primal simplex finishes.
- **Presolve** (`presolve.cpp`). Empty, singleton, redundant and forcing rows, fixed and dual-fixed columns, implied
  free column singletons, doubleton equations. Postsolve restores primal and dual values; the basis comes from
  crossover at the restored point.
- **Scaling.** Geometric, then equilibration, in powers of two.
- **Ranging.** Cost and right-hand side intervals in which the final basis stays optimal.
- **IIS** (`iis.cpp`). The support of an exact Farkas proof, then a deletion filter. Each "still infeasible" and each
  "feasible without it" is decided in rationals.

## Exact mode (`src/exact`)

The final basis is refactored in rationals (only the rows whose logical is nonbasic matter). If the basic solution is
primal and dual feasible it is optimal. Otherwise an exact primal simplex with Bland's rule continues from there. The
result is checked again by plain substitution: feasibility, and equality of primal and dual objective. Farkas proofs
and rays are checked the same way.

## Integer programming (`src/mip`)

- **Root.** Propagation, probing on at most 150 binaries, cutting planes, diving, feasibility pump, RINS.
- **Cuts.** One routine (`mirCut`) takes rows and multipliers, writes everything over variables shifted to a bound,
  and rounds. Gomory cuts feed it tableau rows, MIR cuts aggregate along continuous variables and try several divisors,
  flow covers substitute variable upper bounds, zero-half cuts add rows whose odd coefficients cancel. Covers are lifted
  sequentially with the LP bound of the knapsack. Cliques come from the conflict graph of literals. All of them are
  computed in rationals together with their derivation; long coefficients are moved to a binary grid with the help of
  bounds. Cuts are separated at the root only; conflict rows and lazy rows are added in the tree.
- **Branching.** Reliability branching: strong branching of 60 iterations until a variable has four observations on each
  side, pseudo-costs afterwards.
- **Node selection.** Batches of eight nodes, part by bound and part by depth. A batch is solved by up to four threads
  from the same snapshot and merged in order, so the run does not depend on the number of threads.
- **Conflicts.** The Farkas combination of an infeasible node over global rows is a valid row and is kept for propagation.
- **Symmetry.** Colour refinement finds automorphisms; each is verified on the data. Orbital fixing at a node uses the
  generators that fix every variable branched to one. It is off when a certificate is requested.
- **Exactness.** A solution counts only if it satisfies the rational model; continuous variables are recomputed by an exact
  LP. Without `--proof`, nodes are pruned with floating point bounds. With `--proof` every leaf is certified.
- **Column generation.** The linear master is solved in rationals, so "no column prices out" is a fact. If the integer
  master leaves a gap, all columns with reduced cost within the gap are enumerated and the master is solved again.

## Network simplex (`src/net`)

A strongly feasible spanning tree with block search. Optimal answers are checked by potentials, infeasible ones by a
cut, unbounded ones by a cycle.

## Quadratic programming (`src/qp`)

Convexity is decided by a rational LDL' factorisation. Feasibility and recession directions are settled by LPs. A
primal-dual interior point method on the dense augmented system finds the active set, whose KKT system is then solved in
rationals. When that does not check out, an exact primal active set method takes over for small problems.
