import Mathlib

set_option autoImplicit false

namespace RareCorridors

open Set

noncomputable section

/-!
This file contains the formal interface for the pure-rate part of the paper.
The percolation-specific construction is deliberately represented by named
hypotheses in `CorridorInput` (see `Inputs.lean`); the consequences proved
below are ordinary Lean theorems.
-/

def corridorBalance (a : ℝ) (τ : ℝ → ℝ) (p : ℝ) : ℝ := a * τ p

structure PureRate where
  lo : ℝ
  hi : ℝ
  lo_lt_hi : lo < hi
  tau : ℝ → ℝ
  positive : ∀ {p : ℝ}, p ∈ Icc lo hi → 0 < tau p
  continuous : ContinuousOn tau (Icc lo hi)
  strict_decreasing : StrictAntiOn tau (Icc lo hi)

theorem PureRate.lo_le_hi (R : PureRate) : R.lo ≤ R.hi :=
  R.lo_lt_hi.le

theorem PureRate.unique_balanced
    (R : PureRate) {a p q : ℝ} (ha : 0 < a)
    (hp : p ∈ Icc R.lo R.hi) (hq : q ∈ Icc R.lo R.hi)
    (hp_eq : corridorBalance a R.tau p = 1)
    (hq_eq : corridorBalance a R.tau q = 1) :
    p = q := by
  by_contra hpq
  rcases lt_or_gt_of_ne hpq with hpq | hqp
  · have hrate : R.tau q < R.tau p :=
      R.strict_decreasing hp hq hpq
    have hrate' := mul_lt_mul_of_pos_left hrate ha
    dsimp [corridorBalance] at hp_eq hq_eq
    linarith [hrate']
  · have hrate : R.tau p < R.tau q :=
      R.strict_decreasing hq hp hqp
    have hrate' := mul_lt_mul_of_pos_left hrate ha
    dsimp [corridorBalance] at hp_eq hq_eq
    linarith [hrate']

theorem PureRate.exists_balanced
    (R : PureRate) {a : ℝ} (ha : 0 < a)
    (hlo : 1 ≤ corridorBalance a R.tau R.lo)
    (hhi : corridorBalance a R.tau R.hi ≤ 1) :
    ∃ p ∈ Icc R.lo R.hi, corridorBalance a R.tau p = 1 := by
  have hcont :
      ContinuousOn (fun p => corridorBalance a R.tau p) (Icc R.lo R.hi) := by
    exact continuousOn_const.mul R.continuous
  have himage :=
    intermediate_value_Icc' R.lo_le_hi hcont (show
      1 ∈ Icc (corridorBalance a R.tau R.hi)
        (corridorBalance a R.tau R.lo) from ⟨hhi, hlo⟩)
  rcases himage with ⟨p, hp, hp_eq⟩
  exact ⟨p, hp, hp_eq⟩

theorem PureRate.exists_unique_balanced
    (R : PureRate) {a : ℝ} (ha : 0 < a)
    (hlo : 1 ≤ corridorBalance a R.tau R.lo)
    (hhi : corridorBalance a R.tau R.hi ≤ 1) :
    ∃! p, p ∈ Icc R.lo R.hi ∧ corridorBalance a R.tau p = 1 := by
  obtain ⟨p, hp, hp_eq⟩ := R.exists_balanced ha hlo hhi
  refine ⟨p, ⟨hp, hp_eq⟩, ?_⟩
  intro q hq
  exact R.unique_balanced ha hq.1 hp hq.2 hp_eq

structure CriticalRate where
  lo : ℝ
  hi : ℝ
  lo_lt_hi : lo < hi
  tau : ℝ → ℝ
  continuous : ContinuousOn tau (Icc lo hi)
  strict_decreasing : StrictAntiOn tau (Icc lo hi)
  nonnegative : ∀ {p : ℝ}, p ∈ Icc lo hi → 0 ≤ tau p
  critical_value : tau hi = 0
  subcritical_value : 0 < tau lo

theorem CriticalRate.lo_le_hi (R : CriticalRate) : R.lo ≤ R.hi :=
  R.lo_lt_hi.le

theorem CriticalRate.exists_unique_interior_balanced
    (R : CriticalRate) {a : ℝ} (ha : 0 < a)
    (hlo : 1 < corridorBalance a R.tau R.lo) :
    ∃! p, p ∈ Ioo R.lo R.hi ∧ corridorBalance a R.tau p = 1 := by
  have hhi : corridorBalance a R.tau R.hi ≤ 1 := by
    rw [corridorBalance, R.critical_value]
    norm_num
  have hcont :
      ContinuousOn (fun p => corridorBalance a R.tau p) (Icc R.lo R.hi) := by
    exact continuousOn_const.mul R.continuous
  have himage :=
    intermediate_value_Icc' R.lo_le_hi hcont (show
      1 ∈ Icc (corridorBalance a R.tau R.hi)
        (corridorBalance a R.tau R.lo) from ⟨hhi, le_of_lt hlo⟩)
  rcases himage with ⟨p, hp, hp_eq⟩
  have hplo : R.lo < p := by
    by_contra h
    have hpeq : p = R.lo := le_antisymm (le_of_not_gt h) hp.1
    subst p
    linarith
  have hphi : p < R.hi := by
    by_contra h
    have hpeq : p = R.hi := le_antisymm hp.2 (le_of_not_gt h)
    subst p
    dsimp [corridorBalance] at hp_eq
    rw [R.critical_value] at hp_eq
    norm_num at hp_eq
  refine ⟨p, ⟨⟨hplo, hphi⟩, hp_eq⟩, ?_⟩
  intro q hq
  have hqcc : q ∈ Icc R.lo R.hi := ⟨hq.1.1.le, hq.1.2.le⟩
  have hpcc : p ∈ Icc R.lo R.hi := ⟨hplo.le, hphi.le⟩
  by_contra hpq
  rcases lt_or_gt_of_ne hpq with hpq | hqp
  · have hrate := R.strict_decreasing hqcc hpcc hpq
    have hq_eq := hq.2
    have hrate' := mul_lt_mul_of_pos_left hrate ha
    dsimp [corridorBalance] at hrate hq_eq hp_eq
    linarith [hrate']
  · have hrate := R.strict_decreasing hpcc hqcc hqp
    have hq_eq := hq.2
    have hrate' := mul_lt_mul_of_pos_left hrate ha
    dsimp [corridorBalance] at hrate hq_eq hp_eq
    linarith [hrate']

noncomputable def CriticalRate.curve (R : CriticalRate) (a : ℝ) : ℝ :=
  if ha : 0 < a then
    if hsmall : corridorBalance a R.tau R.lo ≤ 1 then
      R.lo
    else
      Classical.choose ((R.exists_unique_interior_balanced ha (lt_of_not_ge hsmall)).exists)
  else
    R.lo

theorem CriticalRate.curve_eq_lo
    (R : CriticalRate) {a : ℝ} (ha : 0 < a)
    (hsmall : corridorBalance a R.tau R.lo ≤ 1) :
    R.curve a = R.lo := by
  simp [CriticalRate.curve, ha, hsmall]

theorem CriticalRate.curve_balanced
    (R : CriticalRate) {a : ℝ} (ha : 0 < a)
    (hlarge : 1 < corridorBalance a R.tau R.lo) :
    R.curve a ∈ Ioo R.lo R.hi ∧
      corridorBalance a R.tau (R.curve a) = 1 := by
  have hsmall : ¬ corridorBalance a R.tau R.lo ≤ 1 := by
    exact not_le_of_gt hlarge
  simp only [CriticalRate.curve, dif_pos ha, dif_neg hsmall]
  exact Classical.choose_spec
    ((R.exists_unique_interior_balanced ha hlarge).exists)

theorem StrictAntiOn.complement_difference
    {lo hi tlo thi : ℝ} {h t : ℝ → ℝ}
    (hh : StrictAntiOn h (Icc lo hi))
    (ht : StrictAntiOn t (Icc tlo thi))
    (hcomp : ∀ {p : ℝ}, p ∈ Icc lo hi → 1 - p ∈ Icc tlo thi) :
    StrictAntiOn (fun p => h p - t (1 - p)) (Icc lo hi) := by
  intro p hp q hq hpq
  have htp : 1 - p ∈ Icc tlo thi := hcomp hp
  have htq : 1 - q ∈ Icc tlo thi := hcomp hq
  have hq_lt_p_complement : 1 - q < 1 - p := by linarith
  have hh' : h q < h p := hh hp hq hpq
  have ht' : t (1 - p) < t (1 - q) :=
    ht htq htp hq_lt_p_complement
  linarith

theorem ContinuousOn.complement_difference
    {lo hi tlo thi : ℝ} {h t : ℝ → ℝ}
    (hh : ContinuousOn h (Icc lo hi))
    (ht : ContinuousOn t (Icc tlo thi))
    (hcomp : ∀ {p : ℝ}, p ∈ Icc lo hi → 1 - p ∈ Icc tlo thi) :
    ContinuousOn (fun p => h p - t (1 - p)) (Icc lo hi) := by
  have hcom_cont : ContinuousOn (fun p => 1 - p) (Icc lo hi) :=
    continuousOn_const.sub continuousOn_id
  have ht_comp : ContinuousOn (fun p => t (1 - p)) (Icc lo hi) :=
    ht.comp hcom_cont (fun p hp => hcomp hp)
  exact hh.sub ht_comp

structure CrossoverProfile where
  lo : ℝ
  hi : ℝ
  lo_lt_hi : lo < hi
  tau_left : ℝ → ℝ
  tau_right : ℝ → ℝ
  difference_continuous :
    ContinuousOn (fun p => tau_left p - tau_right (1 - p)) (Icc lo hi)
  difference_strict_decreasing :
    StrictAntiOn (fun p => tau_left p - tau_right (1 - p)) (Icc lo hi)
  left_sign :
    0 < tau_left lo - tau_right (1 - lo)
  right_sign :
    tau_left hi - tau_right (1 - hi) < 0

theorem CrossoverProfile.lo_le_hi (C : CrossoverProfile) : C.lo ≤ C.hi :=
  C.lo_lt_hi.le

def CrossoverProfile.difference (C : CrossoverProfile) (p : ℝ) : ℝ :=
  C.tau_left p - C.tau_right (1 - p)

theorem CrossoverProfile.exists_zero (C : CrossoverProfile) :
    ∃ p ∈ Icc C.lo C.hi, C.difference p = 0 := by
  have hzero :
      0 ∈ Icc (C.difference C.hi) (C.difference C.lo) := by
    exact ⟨le_of_lt C.right_sign, le_of_lt C.left_sign⟩
  have himage :=
    intermediate_value_Icc' C.lo_le_hi C.difference_continuous hzero
  rcases himage with ⟨p, hp, hpzero⟩
  exact ⟨p, hp, hpzero⟩

theorem CrossoverProfile.unique_zero
    (C : CrossoverProfile) {p q : ℝ}
    (hp : p ∈ Icc C.lo C.hi) (hq : q ∈ Icc C.lo C.hi)
    (hpzero : C.difference p = 0) (hqzero : C.difference q = 0) :
    p = q := by
  dsimp [CrossoverProfile.difference] at hpzero hqzero
  by_contra hpq
  rcases lt_or_gt_of_ne hpq with hpq | hqp
  · have h := C.difference_strict_decreasing hp hq hpq
    linarith
  · have h := C.difference_strict_decreasing hq hp hqp
    linarith

theorem CrossoverProfile.exists_unique_zero (C : CrossoverProfile) :
    ∃! p, p ∈ Icc C.lo C.hi ∧ C.difference p = 0 := by
  obtain ⟨p, hp, hpzero⟩ := C.exists_zero
  refine ⟨p, ⟨hp, hpzero⟩, ?_⟩
  intro q hq
  exact C.unique_zero hq.1 hp hq.2 hpzero

theorem CrossoverProfile.zero_is_interior
    (C : CrossoverProfile) {p : ℝ}
    (hp : p ∈ Icc C.lo C.hi) (hpzero : C.difference p = 0) :
    p ∈ Ioo C.lo C.hi := by
  dsimp [CrossoverProfile.difference] at hpzero
  constructor
  · by_contra h
    have hple : p ≤ C.lo := le_of_not_gt h
    have hpeq : p = C.lo := le_antisymm hple hp.1
    subst p
    linarith [C.left_sign]
  · by_contra h
    have hhile : C.hi ≤ p := le_of_not_gt h
    have hpeq : p = C.hi := le_antisymm hp.2 hhile
    subst p
    linarith [C.right_sign]

theorem CrossoverProfile.rate_equal_at_zero
    (C : CrossoverProfile) {p : ℝ}
    (hp : p ∈ Icc C.lo C.hi) (hpzero : C.difference p = 0) :
    C.tau_left p = C.tau_right (1 - p) := by
  dsimp [CrossoverProfile.difference] at hpzero
  linarith

def crossoverScale (τ : ℝ) : ℝ := τ⁻¹

theorem crossoverScale_positive {τ : ℝ} (hτ : 0 < τ) :
    0 < crossoverScale τ := by
  dsimp [crossoverScale]
  positivity

theorem balanced_scale {a τ : ℝ} (ha : 0 < a) (hτ : 0 < τ)
    (hbal : a * τ = 1) :
    crossoverScale τ = a := by
  dsimp [crossoverScale]
  field_simp
  linarith

end
end RareCorridors
