import RareCorridors.Basic
import RareCorridors.Inputs
import RareCorridors.LocalChecks

set_option autoImplicit false

namespace RareCorridors

open Set Filter
open scoped Topology

/-!
This file is the formalization entry point. The `#print axioms` commands are
intentional: they make the remaining percolation inputs auditable in CI logs.
-/

theorem crossover_core
    (C : CrossoverProfile) :
    ∃! p, p ∈ Ioo C.lo C.hi ∧ C.difference p = 0 := by
  obtain ⟨p, hp, hpzero⟩ := C.exists_zero
  have hpi := C.zero_is_interior hp hpzero
  refine ⟨p, ⟨hpi, hpzero⟩, ?_⟩
  intro q hq
  exact C.unique_zero
    ⟨le_of_lt hq.1.1, le_of_lt hq.1.2⟩ hp hq.2 hpzero

theorem matching_core (M : MatchingPair) :
    M.matching = 1 - M.original := M.matching_eq_one_sub

theorem cylinder_core (C : CylinderInput) {W : ℕ} (hW : 2 ≤ W) :
    0 ≤ C.quotient_rate W - C.tau ∧
      C.quotient_rate W - C.tau ≤ (W : ℝ)^3 * Real.exp (-C.tau * W) :=
  C.upper_bound hW

theorem bridge_core
    (B : BridgeInput) {p w b : ℝ}
    (hp : p ∈ Icc B.occupation_lo B.occupation_hi)
    (hw : 0 ≤ w) (hb : 0 ≤ b)
    (hsmall : b * Real.exp (-B.tau p * w) ≤ B.rho) :
    B.c * b * Real.exp (-B.tau p * w) ≤ B.bridge_probability p w b :=
  B.nonnegative_bridge hp hw hb hsmall

theorem coarse_graining_limit_core
    (C : CoarseGrainingInput) {a : ℝ} {w : ℕ → ℕ}
    (hwidth :
      Tendsto (fun n => (w n : ℝ) / Real.log (n : ℝ)) atTop (𝓝 a)) :
    Tendsto (fun n => C.threshold n (w n)) atTop (𝓝 (C.limiting_curve a)) :=
  C.logarithmic_limit hwidth

theorem coarse_graining_core (S : SandwichInput) :
    Tendsto S.middle atTop (𝓝 S.limit) :=
  S.middle_tendsto

theorem balance_core
    (R : PureRate) {a : ℝ} (ha : 0 < a)
    (hlo : 1 ≤ corridorBalance a R.tau R.lo)
    (hhi : corridorBalance a R.tau R.hi ≤ 1) :
    ∃! p, p ∈ Icc R.lo R.hi ∧ corridorBalance a R.tau p = 1 :=
  R.exists_unique_balanced ha hlo hhi

theorem critical_curve_core
    (R : CriticalRate) {a : ℝ} (ha : 0 < a)
    (hlarge : 1 < corridorBalance a R.tau R.lo) :
    R.curve a ∈ Ioo R.lo R.hi ∧
      corridorBalance a R.tau (R.curve a) = 1 :=
  R.curve_balanced ha hlarge

#print axioms crossover_core
#print axioms matching_core
#print axioms cylinder_core
#print axioms bridge_core
#print axioms coarse_graining_limit_core
#print axioms coarse_graining_core
#print axioms balance_core
#print axioms critical_curve_core
#print axioms t405_alpha_exact

/- Explicit input audit: these are parameters/fields, not hidden axioms. -/
#print BridgeInput
#print CoarseGrainingInput
#print CylinderInput
#print SandwichInput

end RareCorridors
