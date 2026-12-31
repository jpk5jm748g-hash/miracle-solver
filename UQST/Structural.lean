import Mathlib

/-!
# Structural lemmas used across the book
-/

namespace UQST

open Finset

/-- §3.11, Theorem 56 (preparation recipe), Step 1: the parity-split binomial
counts `Z r q`, defined by the recurrence of the book, satisfy
`Z r 0 + Z r 1 = 3^r` and `Z r 0 - Z r 1 = (-1)^r`. -/
def Z : ℕ → Bool → ℤ
  | 0, false => 1
  | 0, true => 0
  | r+1, q => Z r q + 2 * Z r (!q)

theorem Z_sum (r : ℕ) : Z r false + Z r true = 3^r := by
  induction r with
  | zero => simp [Z]
  | succ r ih => simp only [Z, Bool.not_false, Bool.not_true]; rw [pow_succ]; linarith

theorem Z_diff (r : ℕ) : Z r false - Z r true = (-1)^r := by
  induction r with
  | zero => simp [Z]
  | succ r ih => simp only [Z, Bool.not_false, Bool.not_true]; rw [pow_succ]; linarith

/-- §3.11, Theorem 48: the Pell–Lucas sequence `a_1 = 1`, `a_2 = 3`,
`a_{m+2} = 2 a_{m+1} + a_m`. -/
def a : ℕ → ℤ
  | 0 => 1
  | 1 => 1
  | (m+2) => 2 * a (m+1) + a m

theorem a_two : a 2 = 3 := by rfl

/-- Every `a_m` is odd (used for the parity of the reflection index). -/
theorem a_odd_pair (m : ℕ) : Odd (a m) ∧ Odd (a (m+1)) := by
  induction m with
  | zero => exact ⟨⟨0, by simp [a]⟩, ⟨0, by simp [a]⟩⟩
  | succ m ih =>
    refine ⟨ih.2, ?_⟩
    obtain ⟨k, hk⟩ := ih.1
    show Odd (2 * a (m+1) + a m)
    exact ⟨a (m+1) + k, by rw [hk]; ring⟩

theorem a_odd (m : ℕ) : Odd (a m) := (a_odd_pair m).1

/-- §16.6, Theorem 16.6.4 (twirl cancellation), Step 2: a nontrivial character
of a finite group sums to zero. -/
theorem character_sum_zero {G : Type*} [Group G] [Fintype G]
    (χ : G →* ℂ) (hχ : χ ≠ 1) : ∑ g, χ g = 0 :=
  sum_hom_units_eq_zero χ hχ

/-- §16.6, Theorem 16.6.1, Step 2: the scalar inequality `cos x ≥ 1 - x^2/2`. -/
theorem cos_lower (x : ℝ) : 1 - x^2/2 ≤ Real.cos x := Real.one_sub_sq_div_two_le_cos

/-- §13.4, Propositions 13.4.50.2 and (13.4b.36): in any commutative ring with
`J*J = n*J`, `(d I + J)/(d+1)` has inverse `((d+1)/d) I - J/d^2` when `n = d^2`. -/
theorem gram_inverse {R : Type*} [Field R] (d J : R) (hd : d ≠ 0) (hd1 : d + 1 ≠ 0)
    (hJ : J * J = d^2 * J) :
    ((d + J) / (d + 1)) * ((d + 1) / d - J / d^2) = 1 := by
  have key : (d + J) * ((d + 1) * d - J) = (d + 1) * d^2 := by
    linear_combination (-1 : R) * hJ
  have e1 : (d + 1) / d - J / d^2 = ((d + 1) * d - J) / d^2 := by
    field_simp; ring
  rw [e1, div_mul_div_comm, key]
  exact div_self (mul_ne_zero hd1 (pow_ne_zero 2 hd))

/-- §3.11, Theorem 58, Step 4: if fifteen signs `s_i ∈ {±1}` with `s_0 = 1`
satisfy `E[s_i s_j] = -t₀/T` for all pairs, then `T ≥ 15 t₀`.
Abstract form: `1 ≤ 15 - 210 t₀/T` with `T > 0` implies `T ≥ 15 t₀`. -/
theorem thm58_exposure (t0 T : ℝ) (hT : 0 < T) (h : 1 ≤ 15 - 210 * t0 / T) :
    15 * t0 ≤ T := by
  have : 210 * t0 / T ≤ 14 := by linarith
  rw [div_le_iff₀ hT] at this; linarith

/-- §16.6, Theorem 16.6.5, Step 2: the contraction comparison
`e ≤ q e + w ν` with `q < 1` gives `e ≤ w ν/(1-q)`. -/
theorem contraction_bound (e q wν : ℝ) (hq : q < 1) (h : e ≤ q * e + wν) :
    e ≤ wν / (1 - q) := by
  rw [le_div_iff₀ (by linarith)]; linarith

/-- §16.6, Theorem 16.6.2, Step 4: the fidelity bound `1 - ε^2` from a
distance bound, in scalar form. -/
theorem fidelity_from_distance (F ε : ℝ) (h : 1 - F ≤ ε^2) : 1 - ε^2 ≤ F := by linarith

end UQST
