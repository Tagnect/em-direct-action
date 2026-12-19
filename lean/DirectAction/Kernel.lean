/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Ieso Dutra Junior. Released under the MIT license (see LICENSE).

Section 2.16: instantaneous (Coulomb) and transverse parts of the Fokker kernel,
and the near-zone corrections.

In Fourier space, with wave vector `k` (|k|² = K ≠ 0) and frequency `ω`, the
time-symmetric Fokker interaction of two conserved currents is
`(ρ₁ρ₂ - J₁·J₂)/(K - ω²)`. Charge conservation, `ω ρ = k·J`, splits it exactly
into the instantaneous Coulomb term `ρ₁ρ₂/K` and the interaction of the
transverse currents `J_T = J - (k·J/K) k` with the light-cone kernel.
-/
import Mathlib

namespace DirectAction

open Finset Real

/-- Section 2.16: the Coulomb–transverse split in Fourier space, written for
scalars. `K = |k|²`, `B = J₁·J₂`, `c₁ = k·J₁`, `c₂ = k·J₂`; the transverse
product is `J₁T·J₂T = B - c₁c₂/K` (see `transverse_dot`). -/
theorem coulomb_transverse_split (ρ₁ ρ₂ ω K B c₁ c₂ : ℝ)
    (hK : K ≠ 0) (hD : K - ω ^ 2 ≠ 0)
    (h₁ : ω * ρ₁ = c₁) (h₂ : ω * ρ₂ = c₂) :
    (ρ₁ * ρ₂ - B) / (K - ω ^ 2)
      = ρ₁ * ρ₂ / K - (B - c₁ * c₂ / K) / (K - ω ^ 2) := by
  subst h₁ h₂
  field_simp
  ring

/-- Section 2.16: the transverse parts `J - (k·J/|k|²) k` of two vectors in
`n` dimensions have scalar product `J₁·J₂ - (k·J₁)(k·J₂)/|k|²`. -/
theorem transverse_dot {n : ℕ} (k J₁ J₂ : Fin n → ℝ) (hK : ∑ i, k i ^ 2 ≠ 0) :
    ∑ i, (J₁ i - (∑ j, k j * J₁ j) / (∑ j, k j ^ 2) * k i)
        * (J₂ i - (∑ j, k j * J₂ j) / (∑ j, k j ^ 2) * k i)
      = ∑ i, J₁ i * J₂ i
        - (∑ j, k j * J₁ j) * (∑ j, k j * J₂ j) / (∑ j, k j ^ 2) := by
  set K := ∑ j, k j ^ 2 with hKdef
  set c₁ := ∑ j, k j * J₁ j
  set c₂ := ∑ j, k j * J₂ j
  have e : ∀ i, (J₁ i - c₁ / K * k i) * (J₂ i - c₂ / K * k i)
      = J₁ i * J₂ i - c₁ / K * (k i * J₂ i) - c₂ / K * (k i * J₁ i)
        + c₁ * c₂ / K ^ 2 * k i ^ 2 := by
    intro i; field_simp; ring
  simp_rw [e]
  rw [sum_add_distrib, sum_sub_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum]
  field_simp
  ring

/-- Section 2.16: the longitudinal part `(k·J/|k|²) k` is orthogonal to the
transverse part. -/
theorem transverse_orthogonal {n : ℕ} (k J : Fin n → ℝ) (hK : ∑ i, k i ^ 2 ≠ 0) :
    ∑ i, k i * (J i - (∑ j, k j * J j) / (∑ j, k j ^ 2) * k i) = 0 := by
  simp_rw [mul_sub, sum_sub_distrib]
  have : ∑ i, k i * ((∑ j, k j * J j) / (∑ j, k j ^ 2) * k i)
      = (∑ j, k j * J j) / (∑ j, k j ^ 2) * ∑ i, k i ^ 2 := by
    rw [mul_sum]; refine sum_congr rfl ?_; intro i _; ring
  rw [this]; field_simp; ring

/-- Section 2.16: the near-zone factor `1 - i kr` of the dipole field has
squared modulus `1 + (kr)²`: the received power changes by `(kr)²`. -/
theorem near_zone_power (x : ℝ) : Complex.normSq (1 - Complex.I * x) = 1 + x ^ 2 := by
  rw [Complex.normSq_apply]; simp; ring

/-- Section 2.16: the field amplitude `√(1 + x²)` exceeds 1 by at most `x²/2`
(so the field correction is at most `(kr)²/2`). -/
theorem near_zone_amplitude (x : ℝ) :
    1 ≤ √(1 + x ^ 2) ∧ √(1 + x ^ 2) ≤ 1 + x ^ 2 / 2 := by
  constructor
  · calc (1 : ℝ) = √1 := Real.sqrt_one.symm
      _ ≤ √(1 + x ^ 2) := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg x])
  · rw [Real.sqrt_le_left (by positivity)]
    nlinarith [sq_nonneg x, sq_nonneg (x ^ 2)]

/-- Section 2.16: the phase lag of the near-zone field behind the source,
`x - arctan x` with `x = kr ≥ 0`, lies between 0 and `x³/3`: the exchange is in
phase with the source to order `(kr)³`. -/
theorem near_zone_phase {x : ℝ} (hx : 0 ≤ x) :
    0 ≤ x - arctan x ∧ x - arctan x ≤ x ^ 3 / 3 := by
  refine ⟨by linarith [arctan_le_self hx], ?_⟩
  -- g(y) = y³/3 - y + arctan y has g' = y⁴/(1 + y²) ≥ 0 and g(0) = 0
  let g : ℝ → ℝ := fun y => y ^ 3 / 3 - y + arctan y
  have hd : ∀ y, HasDerivAt g (y ^ 2 - 1 + 1 / (1 + y ^ 2)) y := by
    intro y
    have := (((hasDerivAt_pow 3 y).div_const 3).sub (hasDerivAt_id y)).add (hasDerivAt_arctan y)
    convert this using 1
    · funext t; simp only [g, Pi.add_apply, Pi.sub_apply, id]
    · norm_num
  have hmono : Monotone g := by
    apply monotone_of_deriv_nonneg (fun y => (hd y).differentiableAt)
    intro y
    rw [(hd y).deriv]
    have h1 : 0 < 1 + y ^ 2 := by positivity
    have : y ^ 2 - 1 + 1 / (1 + y ^ 2) = y ^ 4 / (1 + y ^ 2) := by field_simp; ring
    rw [this]; positivity
  have := hmono hx
  simp only [g, arctan_zero] at this
  nlinarith [this]

end DirectAction
