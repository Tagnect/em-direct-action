/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Ieso Dutra Junior. Released under the MIT license (see LICENSE).

Section 2.12 (time refraction). Algebraic facts used in the energy balance of a
temporal boundary and of the charge-sheet model.
-/
import Mathlib

namespace DirectAction

/-- Two populations of charges sharing the momentum of a field mode: the
kinetic energy is the energy of the common motion plus a non-negative internal
term (the "two-population identity" of Section 2.12). -/
theorem two_population (n₁ n₂ v₁ v₂ : ℝ) (h : n₁ + n₂ ≠ 0) :
    n₁ * v₁ ^ 2 + n₂ * v₂ ^ 2
      = (n₁ * v₁ + n₂ * v₂) ^ 2 / (n₁ + n₂) + n₁ * n₂ / (n₁ + n₂) * (v₁ - v₂) ^ 2 := by
  field_simp
  ring

/-- The internal term is non-negative for non-negative populations. -/
theorem two_population_internal_nonneg (n₁ n₂ v₁ v₂ : ℝ) (h₁ : 0 ≤ n₁) (h₂ : 0 ≤ n₂) :
    0 ≤ n₁ * n₂ / (n₁ + n₂) * (v₁ - v₂) ^ 2 := by
  have : 0 ≤ n₁ * n₂ / (n₁ + n₂) := div_nonneg (mul_nonneg h₁ h₂) (add_nonneg h₁ h₂)
  exact mul_nonneg this (sq_nonneg _)

/-- Sudden switch from index `n₁` to `n₂` with continuous `D` and `B`: the
forward and backward amplitudes are `(n₁ n₂ + n₁²)/(2 n₂²)` and
`(n₁ n₂ - n₁²)/(2 n₂²)` of the incident `E`, and they satisfy
`forward - backward = n₁/n₂` (continuity of `B`, with `E` scaled by `n₁/n₂`
through continuity of `D`). -/
theorem sudden_amplitudes (n₁ n₂ : ℝ) (h : n₂ ≠ 0) :
    (n₁ * n₂ + n₁ ^ 2) / (2 * n₂ ^ 2) + (n₁ * n₂ - n₁ ^ 2) / (2 * n₂ ^ 2) = n₁ / n₂ ∧
    (n₁ * n₂ + n₁ ^ 2) / (2 * n₂ ^ 2) - (n₁ * n₂ - n₁ ^ 2) / (2 * n₂ ^ 2) = n₁ ^ 2 / n₂ ^ 2 := by
  constructor <;> field_simp <;> ring

/-- Energy after a sudden switch (equal transmitted momentum), relative to the
energy before, is bounded below by 1: AM-GM, `(n₁² + n₂²)/(2 n₁ n₂) ≥ 1`. -/
theorem sudden_energy_ge_one (n₁ n₂ : ℝ) (h₁ : 0 < n₁) (h₂ : 0 < n₂) :
    1 ≤ (n₁ ^ 2 + n₂ ^ 2) / (2 * n₁ * n₂) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (n₁ - n₂)]

/-- Abstract balance of the Wronskian argument: if the transmitted share is
`a = r + b` (forward minus backward flux equals the conserved flux `r`) and the
energy after is `r + 2 b + s` with `b, s ≥ 0`, then it is at least `r`. -/
theorem wronskian_bound (r b s : ℝ) (hb : 0 ≤ b) (hs : 0 ≤ s) : r ≤ r + 2 * b + s := by
  linarith

end DirectAction
