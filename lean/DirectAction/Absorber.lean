/-
Copyright (c) 2026 Tagnect L.L.C., Research and Development Department.
Author: Iêso Dutra Júnior. Released under the MIT license (see LICENSE).

Section 2.3: the absorber identity of Wheeler and Feynman.

For charges indexed by a finite type, let `r b` and `a b` be the retarded and
advanced fields of charge `b` (one component, at one event). If the free field
vanishes, `∑ b, (r b - a b) = 0`, then the time-symmetric field acting on charge
`j` equals the retarded fields of the others plus half the difference of its own
retarded and advanced fields (and, equivalently, the advanced fields of the
others minus that term). This is the algebraic step behind the radiation
reaction (Sections 2.3, 2.4 and 2.15).
-/
import Mathlib

namespace DirectAction

open Finset

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Retarded reading of the absorber identity. -/
theorem absorber_retarded (r a : ι → ℝ) (j : ι)
    (hR : ∑ b, (r b - a b) = 0) :
    ∑ b ∈ univ.erase j, (r b + a b) / 2
      = ∑ b ∈ univ.erase j, r b + (r j - a j) / 2 := by
  have hsplit : ∑ b, (r b - a b) = (r j - a j) + ∑ b ∈ univ.erase j, (r b - a b) :=
    (add_sum_erase univ (fun b => r b - a b) (mem_univ j)).symm
  have h1 : ∑ b ∈ univ.erase j, (r b + a b) / 2
      = ∑ b ∈ univ.erase j, r b - (∑ b ∈ univ.erase j, (r b - a b)) / 2 := by
    rw [sum_div, ← sum_sub_distrib]
    refine sum_congr rfl ?_
    intro b _
    ring
  rw [h1]
  linarith

/-- Advanced reading of the same identity: the same field, written with the
advanced fields of the other charges (Section 2.3). -/
theorem absorber_advanced (r a : ι → ℝ) (j : ι)
    (hR : ∑ b, (r b - a b) = 0) :
    ∑ b ∈ univ.erase j, (r b + a b) / 2
      = ∑ b ∈ univ.erase j, a b - (r j - a j) / 2 := by
  have hsplit : ∑ b, (r b - a b) = (r j - a j) + ∑ b ∈ univ.erase j, (r b - a b) :=
    (add_sum_erase univ (fun b => r b - a b) (mem_univ j)).symm
  have h1 : ∑ b ∈ univ.erase j, (r b + a b) / 2
      = ∑ b ∈ univ.erase j, a b + (∑ b ∈ univ.erase j, (r b - a b)) / 2 := by
    rw [sum_div, ← sum_add_distrib]
    refine sum_congr rfl ?_
    intro b _
    ring
  rw [h1]
  linarith

/-- Section 2.15: for charges `q`, the pair sum over `a ≠ b` equals
`Q² - ∑ q²`, the factor that multiplies the cross force in direct action. -/
theorem pair_sum (q : ι → ℝ) :
    ∑ i, ∑ j ∈ univ.erase i, q i * q j = (∑ i, q i) ^ 2 - ∑ i, q i ^ 2 := by
  rw [sq, sum_mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl ?_
  intro i _
  rw [← add_sum_erase univ (fun j => q i * q j) (mem_univ i)]
  ring

/-- Table 5.14: a body of `N` equal charges `e`, ratio `(Q² - ∑ q²)/Q² = 1 - 1/N`. -/
theorem equal_charges_ratio (N : ℕ) (hN : 0 < N) (e : ℝ) (he : e ≠ 0) :
    (((N : ℝ) * e) ^ 2 - (N : ℝ) * e ^ 2) / ((N : ℝ) * e) ^ 2 = 1 - 1 / (N : ℝ) := by
  have hN' : (N : ℝ) ≠ 0 := by exact_mod_cast hN.ne'
  field_simp

end DirectAction
