import Mathlib

set_option autoImplicit false

namespace RareCorridors

/-!
Exact finite arithmetic used by the T405 local check. The enumeration of the
424 paths is an external finite computation in the repository; this theorem
checks the exact rational identity recorded by that computation.
-/

theorem t405_alpha_exact :
    ((81 : ℚ) / 200)^3 / (1 + ((81 : ℚ) / 200)^2) =
      (531441 : ℚ) / 9312200 := by
  norm_num

theorem t405_alpha_positive :
    0 < ((81 : ℚ) / 200)^3 / (1 + ((81 : ℚ) / 200)^2) := by
  positivity

end RareCorridors
