/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Iêso Dutra Júnior. Released under the MIT license (see LICENSE).

Section 2.6: transversality theorem.

On the null cone, `k = ω (1, n)` with `|n| = 1`, charge conservation gives
`ρ = n·J`, and the Minkowski product of two conserved currents reduces to minus
the product of their components transverse to `n`. Off the cone, with
`|k| = κ` and `κ (n·J) = ω ρ`, an extra term `-(ω² - κ²)/κ² ρ_a ρ_b` appears
(written here multiplied by `κ²`); in the static limit `ω = 0` it is `+ρ_a ρ_b`.
-/
import Mathlib

namespace DirectAction

/-- On the cone: `ρ_a ρ_b - J_a·J_b = -(J⊥_a · J⊥_b)` for `ρ = n·J`, `|n| = 1`. -/
theorem transversality_on_cone (n₁ n₂ n₃ a₁ a₂ a₃ b₁ b₂ b₃ : ℝ)
    (hn : n₁ ^ 2 + n₂ ^ 2 + n₃ ^ 2 = 1) :
    let ρa := n₁ * a₁ + n₂ * a₂ + n₃ * a₃
    let ρb := n₁ * b₁ + n₂ * b₂ + n₃ * b₃
    ρa * ρb - (a₁ * b₁ + a₂ * b₂ + a₃ * b₃)
      = -((a₁ - ρa * n₁) * (b₁ - ρb * n₁) + (a₂ - ρa * n₂) * (b₂ - ρb * n₂)
          + (a₃ - ρa * n₃) * (b₃ - ρb * n₃)) := by
  intro ρa ρb
  simp only [ρa, ρb]
  linear_combination
    ((n₁ * a₁ + n₂ * a₂ + n₃ * a₃) * (n₁ * b₁ + n₂ * b₂ + n₃ * b₃)) * hn

/-- Off the cone (multiplied by `κ² = |k|²`), with `κ (n·J) = ω ρ` for each current. -/
theorem transversality_off_cone (n₁ n₂ n₃ a₁ a₂ a₃ b₁ b₂ b₃ ω κ ρa ρb : ℝ)
    (hn : n₁ ^ 2 + n₂ ^ 2 + n₃ ^ 2 = 1)
    (hA : κ * (n₁ * a₁ + n₂ * a₂ + n₃ * a₃) = ω * ρa)
    (hB : κ * (n₁ * b₁ + n₂ * b₂ + n₃ * b₃) = ω * ρb) :
    let na := n₁ * a₁ + n₂ * a₂ + n₃ * a₃
    let nb := n₁ * b₁ + n₂ * b₂ + n₃ * b₃
    κ ^ 2 * (ρa * ρb - (a₁ * b₁ + a₂ * b₂ + a₃ * b₃))
      = -κ ^ 2 * ((a₁ - na * n₁) * (b₁ - nb * n₁) + (a₂ - na * n₂) * (b₂ - nb * n₂)
          + (a₃ - na * n₃) * (b₃ - nb * n₃)) - (ω ^ 2 - κ ^ 2) * ρa * ρb := by
  intro na nb
  simp only [na, nb]
  linear_combination
    (κ ^ 2 * (n₁ * a₁ + n₂ * a₂ + n₃ * a₃) * (n₁ * b₁ + n₂ * b₂ + n₃ * b₃)) * hn
    - (κ * (n₁ * b₁ + n₂ * b₂ + n₃ * b₃)) * hA - (ω * ρa) * hB

/-- Static limit `ω = 0`: the extra term is `+ρ_a ρ_b` (Coulomb). -/
theorem static_limit_term (κ ρa ρb : ℝ) (hκ : κ ≠ 0) :
    -((0 : ℝ) ^ 2 - κ ^ 2) / κ ^ 2 * ρa * ρb = ρa * ρb := by
  field_simp
  ring

/-- Dipole pattern: `|n × p|² = |p|² - (n·p)²` for a unit vector `n`. -/
theorem cross_norm_sq (n₁ n₂ n₃ p₁ p₂ p₃ : ℝ) (hn : n₁ ^ 2 + n₂ ^ 2 + n₃ ^ 2 = 1) :
    (n₂ * p₃ - n₃ * p₂) ^ 2 + (n₃ * p₁ - n₁ * p₃) ^ 2 + (n₁ * p₂ - n₂ * p₁) ^ 2
      = (p₁ ^ 2 + p₂ ^ 2 + p₃ ^ 2) - (n₁ * p₁ + n₂ * p₂ + n₃ * p₃) ^ 2 := by
  linear_combination (p₁ ^ 2 + p₂ ^ 2 + p₃ ^ 2) * hn

end DirectAction
