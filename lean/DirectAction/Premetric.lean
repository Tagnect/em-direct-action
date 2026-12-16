/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Iêso Dutra Júnior. Released under the MIT license (see LICENSE).

Sections 2.9 and 2.10 (premetric electrodynamics): the Fresnel quartic of
local, linear constitutive laws, written for diagonal media as the
determinant of the wave matrix `W(k, ω) = k kᵀ - |k|² I + ω² ε` (with `μ = 1`).
-/
import Mathlib

namespace DirectAction

open Matrix

/-- Wave matrix of a diagonal medium `ε = diag(a, b, c)`, `μ = 1`. -/
def waveMatrix (a b c ω k₁ k₂ k₃ : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![k₁ * k₁ - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2) + ω ^ 2 * a, k₁ * k₂, k₁ * k₃;
     k₂ * k₁, k₂ * k₂ - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2) + ω ^ 2 * b, k₂ * k₃;
     k₃ * k₁, k₃ * k₂, k₃ * k₃ - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2) + ω ^ 2 * c]

/-- Vacuum (`ε = I`): `det W = ω² (ω² - |k|²)²`, the doubly degenerate light
cone plus the gauge factor `ω²`. -/
theorem fresnel_vacuum (ω k₁ k₂ k₃ : ℝ) :
    (waveMatrix 1 1 1 ω k₁ k₂ k₃).det
      = ω ^ 2 * (ω ^ 2 - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2)) ^ 2 := by
  rw [det_fin_three]
  simp [waveMatrix]
  ring

/-- Isotropic medium `ε = n² I`: `det W = n² ω² (n² ω² - |k|²)²`. -/
theorem fresnel_isotropic (n2 ω k₁ k₂ k₃ : ℝ) :
    (waveMatrix n2 n2 n2 ω k₁ k₂ k₃).det
      = n2 * ω ^ 2 * (n2 * ω ^ 2 - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2)) ^ 2 := by
  rw [det_fin_three]
  simp [waveMatrix]
  ring

/-- Uniaxial medium `ε = diag(a, a, c)`: the quartic factorizes into the
ordinary cone `a ω² = |k|²` and the extraordinary ellipsoid
`c a ω² = a (k₁² + k₂²) + c k₃²` (birefringence, Section 2.11). -/
theorem fresnel_uniaxial (a c ω k₁ k₂ k₃ : ℝ) :
    (waveMatrix a a c ω k₁ k₂ k₃).det
      = ω ^ 2 * (a * ω ^ 2 - (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2))
          * (c * a * ω ^ 2 - (a * (k₁ ^ 2 + k₂ ^ 2) + c * k₃ ^ 2)) := by
  rw [det_fin_three]
  simp [waveMatrix]
  ring

/-- Biaxial medium `ε = diag(a, b, c)`: `det W = ω² · F(k, ω)`, with Fresnel's
quartic `F = abc ω⁴ - ω² Σᵢ εᵢ (εⱼ + εₖ) kᵢ² + (Σᵢ εᵢ kᵢ²) |k|²`. -/
theorem fresnel_biaxial (a b c ω k₁ k₂ k₃ : ℝ) :
    (waveMatrix a b c ω k₁ k₂ k₃).det
      = ω ^ 2 * (a * b * c * ω ^ 4
          - ω ^ 2 * (a * (b + c) * k₁ ^ 2 + b * (c + a) * k₂ ^ 2 + c * (a + b) * k₃ ^ 2)
          + (a * k₁ ^ 2 + b * k₂ ^ 2 + c * k₃ ^ 2) * (k₁ ^ 2 + k₂ ^ 2 + k₃ ^ 2)) := by
  rw [det_fin_three]
  simp [waveMatrix]
  ring

/-- Lorentz invariance of the vacuum quartic: under a boost of rapidity
`(γ, βγ)` with `γ² - (βγ)² = 1`, `(ω² - k²)²` is unchanged. -/
theorem boost_invariant (ω k γ g : ℝ) (h : γ ^ 2 - g ^ 2 = 1) :
    ((γ * ω - g * k) ^ 2 - (γ * k - g * ω) ^ 2) ^ 2 = (ω ^ 2 - k ^ 2) ^ 2 := by
  have : (γ * ω - g * k) ^ 2 - (γ * k - g * ω) ^ 2 = (γ ^ 2 - g ^ 2) * (ω ^ 2 - k ^ 2) := by
    ring
  rw [this, h, one_mul]

/-- Section 2.10: a Euclidean-signature quartic `(ω² + k²)²` vanishes only at
the origin, so it admits no propagation (the `(4,0)` case). -/
theorem euclidean_no_cone (ω k : ℝ) (h : (ω ^ 2 + k ^ 2) ^ 2 = 0) : ω = 0 ∧ k = 0 := by
  have h1 : ω ^ 2 + k ^ 2 = 0 := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h
  constructor <;> nlinarith [sq_nonneg ω, sq_nonneg k]

/-- The `(4,0)` form of the text, `-(k² + ω²)²` for `ε = -1`, is never
positive. -/
theorem negative_eps_sign (ω k : ℝ) : -(k ^ 2 + ω ^ 2) ^ 2 ≤ 0 := by
  nlinarith [sq_nonneg (k ^ 2 + ω ^ 2)]

end DirectAction
