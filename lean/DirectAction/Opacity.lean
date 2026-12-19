/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Ieso Dutra Junior. Released under the MIT license (see LICENSE).

Section 2.18: the boundary condition P4 and the absorption of the real universe.

With optical depths `τ_f` (future) and `τ_p` (past), the absorbed fractions are
`f = 1 - e^{-τ_f}` and `p = 1 - e^{-τ_p}`, and the weight of the material
absorber is `w = (f - p)/(2 - f - p) = tanh((τ_f - τ_p)/2)`. It never reaches 1
(so matter cannot realize P4) and is ≤ 0 whenever the past is at least as opaque
as the future.
-/
import Mathlib

namespace DirectAction

open Real

/-- Section 2.18: the weight of the material absorber in terms of optical depths. -/
theorem weight_tanh (τf τp : ℝ) :
    ((1 - exp (-τf)) - (1 - exp (-τp))) / (2 - (1 - exp (-τf)) - (1 - exp (-τp)))
      = tanh ((τf - τp) / 2) := by
  rw [tanh_eq]
  have hf : exp (-τf) = exp (-(τf + τp) / 2) * exp (-((τf - τp) / 2)) := by
    rw [← exp_add]; ring_nf
  have hp : exp (-τp) = exp (-(τf + τp) / 2) * exp ((τf - τp) / 2) := by
    rw [← exp_add]; ring_nf
  have hpos : 0 < exp (-(τf + τp) / 2) := exp_pos _
  rw [hf, hp]
  generalize exp (-(τf + τp) / 2) = A at hpos ⊢
  generalize exp ((τf - τp) / 2) = u
  generalize exp (-((τf - τp) / 2)) = v
  rw [show 1 - A * v - (1 - A * u) = A * (u - v) by ring,
    show 2 - (1 - A * v) - (1 - A * u) = A * (u + v) by ring, mul_div_mul_left _ _ hpos.ne']

/-- Section 2.18: the weight never reaches 1 for finite optical depths. -/
theorem weight_lt_one (τf τp : ℝ) :
    ((1 - exp (-τf)) - (1 - exp (-τp))) / (2 - (1 - exp (-τf)) - (1 - exp (-τp))) < 1 := by
  rw [weight_tanh]; exact tanh_lt_one _

/-- Section 2.18: the weight is ≤ 0 exactly when the past is at least as opaque
as the future, `τ_f ≤ τ_p`. -/
theorem weight_nonpos_iff (τf τp : ℝ) :
    ((1 - exp (-τf)) - (1 - exp (-τp))) / (2 - (1 - exp (-τf)) - (1 - exp (-τp))) ≤ 0
      ↔ τf ≤ τp := by
  have hden : 0 < 2 - (1 - exp (-τf)) - (1 - exp (-τp)) := by
    have := exp_pos (-τf); have := exp_pos (-τp); linarith
  rw [div_nonpos_iff]
  constructor
  · rintro (⟨_, h⟩ | ⟨h, _⟩)
    · linarith
    · have : exp (-τp) ≤ exp (-τf) := by linarith
      have := exp_le_exp.mp this; linarith
  · intro h
    right
    refine ⟨?_, hden.le⟩
    have : exp (-τp) ≤ exp (-τf) := exp_le_exp.mpr (by linarith)
    linarith

/-- Section 2.18: a slab of optical depth τ lets the fraction `e^{-τ}` escape; the
escaping fraction falls strictly as the depth grows. -/
theorem escape_strictAnti : StrictAnti (fun τ : ℝ => exp (-τ)) := by
  intro a b hab; simp only; exact exp_lt_exp.mpr (by linarith)

end DirectAction
