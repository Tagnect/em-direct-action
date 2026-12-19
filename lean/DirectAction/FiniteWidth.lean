/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Ieso Dutra Junior. Released under the MIT license (see LICENSE).

Section 2.17: a light cone of small nonzero width, δ(s²) → h(s²/ε)/ε.

The coefficient of Q² in the form factor is -∫₀^∞ W(r) dr, with W the second time
moment of the subtracted kernel. Integrated up to a distance R before the limit,
each value u = s²/ε of the interval contributes u/4 + (u/2) ln(2R/√|u|) + O(u²/R²),
which is odd in u. For a profile symmetric about the cone with a finite second
moment (the box and the Gaussian used in the manuscript), these terms average to
zero and the form factor has no term in Q². Symmetry alone is not enough: the
Cauchy profile 1/(π(1 + u²)) is even and normalized but gives ∫₀^∞ W dr = π/8, so
its form factor keeps a term in Q² (checked numerically in matlab/s17). A profile
on one side of the cone (Feynman's choice) has a nonzero first moment, and the
cancellation does not occur. The theorems below prove the moment identities used
in that argument; the analytic limit itself is not formalized here.

For the box, the infimum of the time of transfer |Δt| over the support of the
kernel between events at distance L is √(max(0, L² - ε))/c; it vanishes for
L ≤ √ε. Real.sqrt returns 0 for a negative argument, so √(L² - ε) below has
exactly that meaning. The Gaussian profile has no cut, and its infimum is zero
for every finite L.
-/
import Mathlib

namespace DirectAction

open Real intervalIntegral

/-- Section 2.17: any profile symmetric about the cone, `h (-u) = h u`, has zero
first moment on `[-a, a]`. This is the cancellation that removes the term in Q²
from the form factor; the removal also needs a finite second moment of the profile
(true for the box and the Gaussian, false for the Cauchy profile). -/
theorem symmetric_first_moment (h : ℝ → ℝ) (hsym : ∀ u, h (-u) = h u) (a : ℝ) :
    ∫ u in (-a)..a, u * h u = 0 := by
  have e : ∫ u in (-a)..a, u * h u = ∫ u in (-a)..a, (-u) * h (-u) := by
    rw [intervalIntegral.integral_comp_neg (fun u => u * h u)]; simp
  have e2 : ∫ u in (-a)..a, (-u) * h (-u) = -∫ u in (-a)..a, u * h u := by
    simp_rw [hsym, neg_mul, intervalIntegral.integral_neg]
  linarith

/-- Section 2.17: the box profile `h = 1/2` on `[-1, 1]` is normalized. -/
theorem box_normalized : ∫ _u in (-1 : ℝ)..1, (1 / 2 : ℝ) = 1 := by
  simp; norm_num

/-- Section 2.17: the box profile has zero first moment. -/
theorem box_first_moment : ∫ u in (-1 : ℝ)..1, u * (1 / 2) = 0 :=
  symmetric_first_moment (fun _ => 1 / 2) (fun _ => rfl) 1

/-- Section 2.17: the box profile has second moment `⟨u²⟩ = 1/3`, which sets the
large-distance correction `3⟨u²⟩/(8ρ⁴)` of the static potential. Being finite,
it also secures the absence of the term in Q² for the box. -/
theorem box_second_moment : ∫ u in (-1 : ℝ)..1, u ^ 2 * (1 / 2) = 1 / 3 := by
  rw [intervalIntegral.integral_mul_const, integral_pow]; norm_num

/-- Section 2.17: a box on the timelike side only (`h = 1` on `[0, 1]`) has first
moment `1/2`, so the cancellation of the symmetric profiles does not occur and its
form factor keeps a term in Q² (Feynman's one-sided choice). -/
theorem timelike_box_first_moment : ∫ u in (0 : ℝ)..1, u * 1 = 1 / 2 := by
  simp only [mul_one, integral_id]; norm_num

/-- Section 2.17: the minimum time of transfer of the box, `√(max(0, L² - ε))`
(in units with c = 1; `Real.sqrt` returns 0 for a negative argument), never
exceeds `L`. -/
theorem min_transfer_le (L ε : ℝ) (hL : 0 ≤ L) (hε : 0 ≤ ε) : √(L ^ 2 - ε) ≤ L := by
  rw [Real.sqrt_le_left hL]; linarith

/-- Section 2.17: the minimum time of transfer vanishes exactly when the events
lie within the width of the cone, `L ≤ √ε`. -/
theorem min_transfer_zero_iff (L ε : ℝ) (hL : 0 ≤ L) (hε : 0 ≤ ε) :
    √(L ^ 2 - ε) = 0 ↔ L ≤ √ε := by
  rw [Real.sqrt_eq_zero', Real.le_sqrt hL hε]; constructor <;> intro h <;> linarith

/-- Section 2.17: for the null cone (ε = 0) the minimum time is exactly `L`. -/
theorem min_transfer_null (L : ℝ) (hL : 0 ≤ L) : √(L ^ 2 - 0) = L := by
  rw [sub_zero, Real.sqrt_sq hL]

end DirectAction
