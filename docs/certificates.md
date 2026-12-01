# Certificates

`facetgrind solve model --proof file.vipr` writes a certificate in the manner of VIPR 1.0 (Cheung, Gleixner and
Steffy). `facetgrind-check file.vipr --model model` verifies it. The page verifies the same files with separate
TypeScript code on `BigInt`.

The file lists the variables, the integer ones, the objective (always minimised; a maximisation is negated and the
constant left out), the constraints including bounds, the claim (`RTP infeas` or `RTP range v v`), a solution, and
the derivations. A derivation is a constraint and a reason:

| Reason | Meaning | What the checker does |
|---|---|---|
| `lin k i m ...` | combination of earlier lines | adds them up in rationals, checks multiplier signs, and that the sum implies the line |
| `rnd k i m ...` | the same, then rounding | additionally: all coefficients integral, on integer variables |
| `asm` | an assumption | marks the line as depending on itself |
| `uns i1 l1 i2 l2` | join two branches | `l1`, `l2` are assumptions `a x <= k` and `a x >= k + 1` with integral `a` on integer variables; both `i1` and `i2` imply the line; each loses its own assumption |

The claim holds when a line without assumptions implies it and the listed solution satisfies every constraint.
A line `0 >= 1` (or any other contradiction) implies everything.

How the solver produces them:

- **LP bounds and infeasible nodes:** the dual values of the node are rounded to short fractions and the
  combination is recomputed exactly. What does not cancel is absorbed by variable bounds. If the result is too weak
  the node's LP is solved exactly; if its exact optimum is still below the target, the node is branched further.
- **Mixed-integer rounding, Gomory, flow cover and zero-half cuts:** a split on the integral form behind the
  rounding. In each branch the cut is a linear combination of the base rows, the bounds and the assumption.
- **Covers and cliques:** one rounding for the minimal cover or the edge, then one split per lifted variable.
- **Propagated bounds, probing:** one combination and rounding per bound, one split per probe.
- **Branching:** one split per node.
- **Conflict rows:** one combination.

Lazy rows of a tour are listed with the constraints. `--model` accepts them only when the row is a cut set of the
declared tour. A certificate may leave constraints of the model out, which only weakens its bounds; with `--model`
the solutions are checked against the whole model, tours included. The certificate of a column generation model is for the restricted master, not for the claim that
the columns suffice; that argument is made in rational arithmetic by the program but not written down.
