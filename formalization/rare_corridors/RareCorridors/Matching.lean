import RareCorridors.Basic

set_option autoImplicit false

namespace RareCorridors

/-!
The matching-graph and primitive-height conversions used in the site branch.
The geometric statements that identify a concrete graph with its matching
graph remain inputs; the algebraic consequences are proved here.
-/

structure MatchingPair where
  original : ℝ
  matching : ℝ
  complement : original + matching = 1

theorem MatchingPair.matching_eq_one_sub (M : MatchingPair) :
    M.matching = 1 - M.original := by
  linarith [M.complement]

theorem MatchingPair.original_eq_one_sub (M : MatchingPair) :
    M.original = 1 - M.matching := by
  linarith [M.complement]

def primitiveToMacroscopic (primitive : ℝ) : ℝ := 3 * primitive

theorem primitiveToMacroscopic_spec (primitive : ℝ) :
    primitiveToMacroscopic primitive = 3 * primitive := rfl

theorem primitiveToMacroscopic_inverse
    {primitive macroscopic : ℝ}
    (hmacro : macroscopic = primitiveToMacroscopic primitive) :
    primitive = macroscopic / 3 := by
  dsimp [primitiveToMacroscopic] at hmacro
  linarith

theorem matching_scale_balance
    {a primitive : ℝ}
    (hbal : a * primitiveToMacroscopic primitive = 1) :
    a * (3 * primitive) = 1 := by
  simpa [primitiveToMacroscopic] using hbal

end RareCorridors
