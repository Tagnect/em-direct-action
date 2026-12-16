/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Iêso Dutra Júnior. Released under the MIT license (see LICENSE).

Sections 2.5, 2.8 and 2.15: integrals and identities behind radiated power,
the two-shell example and the static kernel.
-/
import Mathlib

namespace DirectAction

open Real intervalIntegral

/-- Angular integral of the dipole pattern: `∫₀^π sin³θ dθ = 4/3`, which gives
Larmor's `2/3` after `2π/(4π)` normalisation (Section 2.5). -/
theorem dipole_angular : ∫ θ in (0 : ℝ)..π, sin θ ^ 3 = 4 / 3 := by
  have h := integral_sin_pow (a := 0) (b := π) 1
  simp only [show 1 + 2 = 3 by rfl, sin_zero, sin_pi] at h
  rw [h]
  simp only [pow_one, integral_sin, cos_zero, cos_pi]
  norm_num

/-- Average of `sin²` and of `cos²` over a period: `π` each over `[0, 2π]`
(time average of a harmonic dipole, Section 2.5). -/
theorem period_averages :
    (∫ t in (0 : ℝ)..2 * π, sin t ^ 2) = π ∧ (∫ t in (0 : ℝ)..2 * π, cos t ^ 2) = π := by
  constructor
  · rw [integral_sin_sq]; simp
  · rw [integral_cos_sq]; simp

/-- Section 2.8, two-shell example: the flux identity used to show that the
energy carried between the shells is a square plus a total derivative: the
bracket is `d/du [f'²/r + f f'/r² + f²/(2r³)]` at fixed `r`, with `fp = f'`,
`fpp = f''`. -/
theorem two_shell_flux (r f fp fpp : ℝ) (hr : r ≠ 0) :
    (fpp + fp / r) * (fpp + fp / r + f / r ^ 2)
      = fpp ^ 2 + (2 * fpp * fp / r + fp ^ 2 / r ^ 2 + fpp * f / r ^ 2 + fp * f / r ^ 3) := by
  field_simp
  ring

/-- Section 2.15, static kernel: `|1 - e^{iθ}|² = 4 sin²(θ/2)`, the stable form
of `2(1 - cos θ)` used in the numerical kernel. -/
theorem one_sub_cos (θ : ℝ) : 2 * (1 - cos θ) = 4 * sin (θ / 2) ^ 2 := by
  have h := cos_sq (θ / 2)
  rw [show 2 * (θ / 2) = θ by ring] at h
  have h2 := sin_sq_add_cos_sq (θ / 2)
  linarith

/-- Section 2.15: the separation `ℓ² = a² + b² - 2ab cos θ` rewritten in the
cancellation-free form `(a - b)² + 4ab sin²(θ/2)`. -/
theorem separation_stable (a b θ : ℝ) :
    a ^ 2 + b ^ 2 - 2 * a * b * cos θ = (a - b) ^ 2 + 4 * a * b * sin (θ / 2) ^ 2 := by
  have := one_sub_cos θ
  linear_combination (a * b) * this

/-- Frank–Tamm threshold (Section 2.11): Cherenkov emission `cos θ_c = 1/(nβ)`
is possible only if `nβ ≥ 1`. -/
theorem cherenkov_threshold (n β : ℝ) (hn : 0 < n) (hβ : 0 < β)
    (h : ∃ θ : ℝ, cos θ = 1 / (n * β)) : 1 ≤ n * β := by
  obtain ⟨θ, hθ⟩ := h
  have hpos : 0 < n * β := mul_pos hn hβ
  have hle : 1 / (n * β) ≤ 1 := hθ ▸ cos_le_one θ
  rwa [div_le_one hpos] at hle

end DirectAction
