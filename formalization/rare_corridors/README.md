# Lean verification layer for rare corridors

This directory is an intentionally separate formalization layer for
`paper/rare_corridors_theorem.md`.

## What is proved by Lean

- existence and uniqueness of the crossover zero from continuity, endpoint
  signs, and strict decrease;
- interiority of the zero and the identity of the two rates there;
- uniqueness of a balance equation `a * tau p = 1`;
- matching-graph complement arithmetic;
- the factor-three conversion from a primitive triangular height to the
  macroscopic height;
- the deduction of the transverse quotient upper bound from its named
  duplicate-exit estimate;
- the squeeze step turning matching lower and upper coarse-graining barriers
  into convergence of the finite threshold;
- the exact rational identity in the T405 local check.

## What is still an explicit input

The full probabilistic proof is not present in Mathlib. The bridge estimate,
pure-graph exponential decay, supercritical crossing theorem, LSS
coarse-graining, matching-graph geometric representation, and duplicate-exit
estimate are represented by named structures in `RareCorridors/Inputs.lean`.
They are not hidden behind `sorry`: the structures and their fields are
printed explicitly by `RareCorridors/Main.lean`. The `#print axioms` output is
used separately to verify that no `sorryAx` or custom axiom enters the
theorems; structure fields are explicit theorem parameters, so Lean does not
list them as axioms.

Thus a successful build verifies all deductions in the formalized interface.
It does not claim that the current paper has become a complete formal proof of
infinite-plane percolation. Closing that gap requires formalizing the
probability and lattice geometry from first principles or importing verified
libraries for those results.

## Build

From this directory:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File build.ps1
```

The project is pinned to Lean 4.37.1 and uses Mathlib from the current
`v4.37.1` dependency declaration. No `sorry` is used in the source.
