/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Iêso Dutra Júnior. Released under the MIT license (see LICENSE).

Section 2.7 and Table 5.16: incomplete coverage and Narlikar's weight
`w = (f - p)/(2 - f - p)`, with `f`, `p` the absorption of the distant future
and past along a direction.
-/
import Mathlib

namespace DirectAction

/-- Narlikar's weight of the radiation reaction. -/
noncomputable def weight (f p : ℝ) : ℝ := (f - p) / (2 - f - p)

/-- A static, time-symmetric local cover with energy transmission `T ≠ 0`
multiplies `1 - f` and `1 - p` by `T` and leaves the weight unchanged
(Heron and Pegg, 1974, eq. 5): Partridge's null result is expected
whatever the distant coverage. -/
theorem weight_static_cover (f p T : ℝ) (hT : T ≠ 0) :
    weight (1 - T * (1 - f)) (1 - T * (1 - p)) = weight f p := by
  unfold weight
  have h' : 2 - (1 - T * (1 - f)) - (1 - T * (1 - p)) = T * (2 - f - p) := by ring
  rw [h', show (1 - T * (1 - f)) - (1 - T * (1 - p)) = T * (f - p) by ring]
  rw [mul_div_mul_left _ _ hT]

/-- Complete future absorption gives the fully retarded reaction. -/
theorem weight_complete (p : ℝ) (hp : p ≠ 1) : weight 1 p = 1 := by
  unfold weight
  have : (2 : ℝ) - 1 - p = 1 - p := by ring
  rw [this, div_self (sub_ne_zero.mpr (Ne.symm hp))]

/-- Transparent past. -/
theorem weight_transparent_past (f : ℝ) : weight f 0 = f / (2 - f) := by
  unfold weight; ring_nf

/-- Example of the text: `f = 1/2`, `p = 0` gives `w = 1/3`. -/
theorem weight_example : weight (1 / 2) 0 = 1 / 3 := by
  unfold weight; norm_num

/-- Opaque cover: if the transmissions to the past and to the future vanish in
a fixed ratio `r`, the weight is `(r v - u)/(r v + u)` with `u = 1 - f`,
`v = 1 - p`, for every nonzero transmission `t`. -/
theorem weight_opaque_ratio (u v r t : ℝ) (ht : t ≠ 0) :
    weight (1 - t * u) (1 - r * t * v) = (r * v - u) / (r * v + u) := by
  unfold weight
  have h1 : (1 - t * u) - (1 - r * t * v) = t * (r * v - u) := by ring
  have h2 : 2 - (1 - t * u) - (1 - r * t * v) = t * (r * v + u) := by ring
  rw [h1, h2, mul_div_mul_left _ _ ht]

/-- The three limits of the text for `f = 1/2`, `p = 0`: `0`, `1/3`, `3/5`. -/
theorem opaque_limits :
    ((2⁻¹ : ℝ) * 1 - 1 / 2) / (2⁻¹ * 1 + 1 / 2) = 0 ∧
    ((1 : ℝ) * 1 - 1 / 2) / (1 * 1 + 1 / 2) = 1 / 3 ∧
    ((2 : ℝ) * 1 - 1 / 2) / (2 * 1 + 1 / 2) = 3 / 5 := by
  norm_num

/-- Reading a local absorber as a term that closes transactions gives
`w (1 - a) + a`, which differs from `w` by `a (1 - w)`: only `w = 1` is unaffected. -/
theorem rejected_reading (w a : ℝ) : (w * (1 - a) + a) - w = a * (1 - w) := by ring

theorem rejected_reading_example : (1 / 3 : ℝ) * (1 - 1 / 2) + 1 / 2 = 2 / 3 := by norm_num

/-- Caps of distant future coverage about `z` (Table 5.16):
`M_xx = (3/8) ∫_u^1 (1 + v²) dv = (4 - 3u - u³)/8`. -/
theorem cap_Mxx (u : ℝ) :
    (3 / 8 : ℝ) * ∫ v in u..1, (1 + v ^ 2) = (4 - 3 * u - u ^ 3) / 8 := by
  rw [intervalIntegral.integral_add intervalIntegrable_const
      (intervalIntegral.intervalIntegrable_pow 2)]
  simp only [intervalIntegral.integral_const, integral_pow, smul_eq_mul]
  ring

/-- `M_zz = (3/4) ∫_u^1 (1 - v²) dv = (2 - 3u + u³)/4`. -/
theorem cap_Mzz (u : ℝ) :
    (3 / 4 : ℝ) * ∫ v in u..1, (1 - v ^ 2) = (2 - 3 * u + u ^ 3) / 4 := by
  rw [intervalIntegral.integral_sub intervalIntegrable_const
      (intervalIntegral.intervalIntegrable_pow 2)]
  simp only [intervalIntegral.integral_const, integral_pow, smul_eq_mul]
  ring

/-- Hemisphere (`u = 0`) gives `M = 1/2`, and a 60° cap (`u = 1/2`) gives
`M_xx = 0.296875`, `M_zz = 0.15625`. -/
theorem cap_values :
    (4 - 3 * (0 : ℝ) - 0 ^ 3) / 8 = 1 / 2 ∧ (2 - 3 * (0 : ℝ) + 0 ^ 3) / 4 = 1 / 2 ∧
    (4 - 3 * (1 / 2 : ℝ) - (1 / 2) ^ 3) / 8 = 0.296875 ∧
    (2 - 3 * (1 / 2 : ℝ) + (1 / 2) ^ 3) / 4 = 0.15625 := by
  norm_num

/-- Planar environment: for a dipole `p = (sin θ cos φ, sin θ sin φ, cos θ)`,
`pᵀ M p = M∥ sin²θ + M⊥ cos²θ` with `M = M∥ (I - n nᵀ) + M⊥ n nᵀ`, `n = z`. -/
theorem planar_tensor (θ φ Mpar Mperp : ℝ) :
    let p₁ := Real.sin θ * Real.cos φ
    let p₂ := Real.sin θ * Real.sin φ
    let p₃ := Real.cos θ
    Mpar * (p₁ ^ 2 + p₂ ^ 2) + Mperp * p₃ ^ 2
      = Mpar * Real.sin θ ^ 2 + Mperp * Real.cos θ ^ 2 := by
  intro p₁ p₂ p₃
  simp only [p₁, p₂, p₃]
  linear_combination (Mpar * Real.sin θ ^ 2) * Real.sin_sq_add_cos_sq φ

end DirectAction
