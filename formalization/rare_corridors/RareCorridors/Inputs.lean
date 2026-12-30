import RareCorridors.Matching

set_option autoImplicit false

namespace RareCorridors

open Set Filter
open scoped Topology

noncomputable section

/-!
Named assumptions for the genuinely percolative part of the manuscript.

These are not hidden in definitions: the theorem names and structure fields
make every external input explicit. A Lean proof using one of these
assumptions is a formal verification of the deduction from that input, not a
formalization of the corresponding probabilistic theorem. The entry point
prints the structures themselves; `#print axioms` separately checks for
hidden unresolved-proof axioms.
-/

structure BridgeInput where
  tau : ℝ → ℝ
  occupation_lo : ℝ
  occupation_hi : ℝ
  bridge_probability : ℝ → ℝ → ℝ → ℝ
  c : ℝ
  rho : ℝ
  c_positive : 0 < c
  rho_positive : 0 < rho
  bridge_lower :
    ∀ {p : ℝ}, p ∈ Icc occupation_lo occupation_hi →
      ∀ {w : ℝ}, 0 ≤ w →
      ∀ {b : ℝ}, 0 ≤ b →
        b * Real.exp (-tau p * w) ≤ rho →
        c * b * Real.exp (-tau p * w) ≤ bridge_probability p w b

structure CoarseGrainingInput where
  threshold : ℕ → ℕ → ℝ
  limiting_curve : ℝ → ℝ
  limit :
    ∀ {a : ℝ} {w : ℕ → ℕ},
      Tendsto (fun n => (w n : ℝ) / Real.log (n : ℝ)) atTop (𝓝 a) →
      Tendsto (fun n => threshold n (w n)) atTop (𝓝 (limiting_curve a))

structure CylinderInput where
  tau : ℝ
  quotient_rate : ℕ → ℝ
  nonnegative : ∀ W : ℕ, 0 ≤ quotient_rate W - tau
  duplicate_exit :
    ∀ {W : ℕ}, 2 ≤ W →
      quotient_rate W - tau ≤
        1 * (W : ℝ)^3 * Real.exp (-tau * W)

theorem BridgeInput.nonnegative_bridge
    (B : BridgeInput) {p w b : ℝ}
    (hp : p ∈ Icc B.occupation_lo B.occupation_hi)
    (hw : 0 ≤ w) (hb : 0 ≤ b)
    (hsmall : b * Real.exp (-B.tau p * w) ≤ B.rho) :
    B.c * b * Real.exp (-B.tau p * w) ≤ B.bridge_probability p w b :=
  B.bridge_lower hp hw hb hsmall

theorem CoarseGrainingInput.logarithmic_limit
    (C : CoarseGrainingInput) {a : ℝ} {w : ℕ → ℕ}
    (hwidth :
      Tendsto (fun n => (w n : ℝ) / Real.log (n : ℝ)) atTop (𝓝 a)) :
    Tendsto (fun n => C.threshold n (w n)) atTop (𝓝 (C.limiting_curve a)) :=
  C.limit hwidth

theorem CylinderInput.upper_bound
    (C : CylinderInput) {W : ℕ} (hW : 2 ≤ W) :
    0 ≤ C.quotient_rate W - C.tau ∧
      C.quotient_rate W - C.tau ≤ (W : ℝ)^3 * Real.exp (-C.tau * W) :=
  ⟨C.nonnegative W, by simpa using C.duplicate_exit hW⟩

structure SandwichInput where
  lower : ℕ → ℝ
  middle : ℕ → ℝ
  upper : ℕ → ℝ
  limit : ℝ
  lower_le_middle : ∀ n, lower n ≤ middle n
  middle_le_upper : ∀ n, middle n ≤ upper n
  lower_tendsto : Tendsto lower atTop (𝓝 limit)
  upper_tendsto : Tendsto upper atTop (𝓝 limit)

theorem SandwichInput.middle_tendsto (S : SandwichInput) :
    Tendsto S.middle atTop (𝓝 S.limit) :=
  tendsto_of_tendsto_of_tendsto_of_le_of_le
    S.lower_tendsto S.upper_tendsto
    S.lower_le_middle S.middle_le_upper

end
end RareCorridors
