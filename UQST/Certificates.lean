import Mathlib

/-!
# Exact rational certificates of Unified Quantum Science and Technology

Each lemma checks, in exact rational arithmetic, a numerical step that a proof
in the book uses. The section and theorem are named in the docstring.
-/

namespace UQST

/-- §3.11, Theorem 58: `1 - (142/5) x^2 = 0.999077284` exactly at `x = (57/5)/2000`,
so the printed bound `F ≥ 0.999077284` holds with equality in its last step. -/
theorem thm58_fidelity :
    (1 : ℚ) - 142/5 * ((57/5)/2000)^2 = 999077284/1000000000 := by norm_num

/-- §3.11, Theorem 52: every edge coupling at `γ = 20` exceeds `18.55 g`. -/
theorem thm52_edge : (20 : ℚ) * 100^6 / 10254^3 > 1855/100 := by norm_num

/-- §3.11, Theorem 53: the distance ratio lies in `(3.915, 3.916)`. -/
theorem thm53_ratio :
    (3915/1000 : ℚ) < (16162/10254)^3 ∧ (16162/10254 : ℚ)^3 < 3916/1000 := by
  constructor <;> norm_num

/-- §3.11, Theorem 25: strict edge/nonedge length separation without square roots. -/
theorem thm25_lengths :
    (10254 : ℚ)/10^4 < (51/50)^2 ∧ (16162 : ℚ)/10^4 > (127/100)^2 := by
  constructor <;> norm_num

/-- §3.11, Theorem 32: the collective-vacuum error `ε_col` gives fidelity above `0.996`. -/
theorem thm32_vacuum :
    1 - ((51/10 : ℚ) * (2 + 51/10 * (7100/4181)) / 882)^2 > 996/1000 := by norm_num

/-- §3.11, Theorem 32: the rational bounds used for `√26`, `√14`. -/
theorem thm32_sqrt_bounds : (26 : ℚ) < (51/10)^2 ∧ (37/10 : ℚ)^2 < 14 := by
  constructor <;> norm_num

/-- §3.11, Theorem 24: the finite-blockade error at `U_min = 400 g`, `t = π/g`,
using `√18 < 4.24266` and `π < 3.1416`. -/
theorem thm24_eps :
    6 * (2 + 424266/100000 * (31416/10000 : ℚ))^2 / 386^2 < 95/10000 := by norm_num

theorem sqrt18_lt : Real.sqrt 18 < 424266/100000 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- §3.11, Theorem 24: the full bound `F(π/g) > 0.9905` at `U_min/g = 400`. -/
theorem thm24_full :
    6 * (2 + Real.sqrt 18 * Real.pi)^2 / 386^2 < 95/10000 := by
  have h1 := sqrt18_lt
  have h2 := Real.pi_lt_d4
  have h3 : 0 ≤ Real.sqrt 18 := Real.sqrt_nonneg _
  have h4 : 0 < Real.pi := Real.pi_pos
  have h5 : Real.sqrt 18 * Real.pi < 424266/100000 * 3.1416 := by
    have := mul_lt_mul'' h1 h2 h3 h4.le; linarith
  have h6 : 0 ≤ 2 + Real.sqrt 18 * Real.pi := by positivity
  have h7 : (2 + Real.sqrt 18 * Real.pi)^2 < (2 + 424266/100000 * 3.1416)^2 := by
    apply pow_lt_pow_left₀ (by linarith) h6 (by norm_num)
  have : (6:ℝ) * (2 + 424266/100000 * 3.1416)^2 / 386^2 < 95/10000 := by norm_num
  calc 6 * (2 + Real.sqrt 18 * Real.pi)^2 / 386^2
      < 6 * (2 + 424266/100000 * 3.1416)^2 / 386^2 := by
        apply div_lt_div_of_pos_right _ (by norm_num); linarith
    _ < 95/10000 := this

/-- §3.11, Theorem 22: rung-count probabilities sum to one. -/
theorem thm22_mass : 3 * (16/140 : ℚ) + 3 * (28/140) + 8/140 = 1 := by norm_num

/-- §3.11, Theorem 22: the quantum metric entries and spectrum. -/
theorem thm22_metric :
    (4/7 : ℚ) - (4/7)^2 = 60/245 ∧ (9/35 : ℚ) - (4/7)^2 = -17/245 ∧
    (60 : ℚ)/245 + 2 * (-17/245) = 26/245 ∧ (60 : ℚ)/245 - (-17/245) = 77/245 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

/-- §3.11, Theorem 23: Hamming-distance weights and the small-σ coefficient. -/
theorem thm23_weights :
    let p1 : ℚ := 4/35; let p2 : ℚ := 1/5; let p3 : ℚ := 2/35
    3*p1^2 + 3*p2^2 + p3^2 = 199/1225 ∧
    12*p1*p2 + 6*p2*p3 = 12/35 ∧ 6*p1^2 + 6*p2^2 + 6*p1*p3 = 438/1225 ∧ 6*p1*p2 = 24/175 ∧
    199/1225 + 12/35 + 438/1225 + 24/175 = (1 : ℚ) ∧
    ((12/35 : ℚ) + 2*(438/1225) + 3*(24/175))/2 = 36/49 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

/-- §3.11, Theorem 35: weights for perfectly correlated phase velocities. -/
theorem thm35_common :
    let P1 : ℚ := 12/35; let P2 : ℚ := 3/5; let P3 : ℚ := 2/35
    P1^2 + P2^2 + P3^2 = 589/1225 ∧ 2*(P1*P2 + P2*P3) = 588/1225 ∧ 2*P1*P3 = 48/1225 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

/-- §3.11, Theorems 43–44: reduced Taylor coefficients of the moment envelopes. -/
theorem thm43_coeffs :
    (122/5 : ℚ)/24 = 61/60 ∧ (796/5 : ℚ)/720 = 199/900 ∧ (7936/5 : ℚ)/40320 = 62/1575 ∧
    (22887 : ℚ)/3628800 = 2543/403200 ∧ (2120327/5 : ℚ)/479001600 = 192757/217728000 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

/-- §3.11, Theorems 18 and 20: occupation trace and thermal comparison. -/
theorem thm18_occupation :
    (14 : ℚ) * (2/7 * (1 - 2/7)) = 20/7 ∧ (2/7 : ℚ) - 120/479 = 118/3353 := by
  constructor <;> norm_num

/-- §3.11, Theorem 21–23: `Σ (n_i - 2/7)^2 = (3/7) N + 8/7` evaluated at `N = 4`. -/
theorem thm41_mu0 : (3/7 : ℚ) * 4 + 8/7 = 20/7 := by norm_num

/-- §3.11, Theorem 41: `μ₂ = 14·60/140`, `μ₄ = 14·244/140`. -/
theorem thm41_moments : (14 : ℚ) * 60 / 140 = 6 ∧ (14 : ℚ) * 244 / 140 = 122/5 := by
  constructor <;> norm_num

/-- §3.11, Theorem 42: Wick fourth moment of the equicorrelated Gaussian vector. -/
theorem thm42_wick (ρ : ℚ) :
    (14 : ℚ)^2 + 2 * (14 * (1 - ρ)^2 + 2 * ρ * (1 - ρ) * 14 + ρ^2 * 196) = 224 + 364 * ρ^2 := by
  ring

/-- §13.4, Proposition 13.4.50.2: entanglement of the Hoggar fiducial,
`det ρ₁ = 1/6` for `ρ₁ = (1/12)[[8, 2+2i],[2-2i, 4]]`. -/
theorem hoggar_det : (8 * 4 - (2^2 + 2^2) : ℚ) / 144 = 1/6 := by norm_num

end UQST
