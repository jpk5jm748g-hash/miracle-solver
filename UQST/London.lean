import Mathlib

/-! Theorem N.1: London length bound `λ < 6.10 μm` for `ℓ = 1 Å`.
`λ² = ħ² ℓ /(μ₀ e² K)` with `ħ = h/(2π)`, `K = 5.8e-6 eV = 5.8e-6 · e J`, so
`λ² = h² ℓ /(4 π² μ₀ e³ · 5.8e-6)`. Here `h`, `e` are exact SI values and
`μ₀ ≥ 1.2566370621e-6` (CODATA lower value). We prove `λ² < (6.1e-6)²`. -/

theorem london_bound (p m : ℝ) (hp : (3.141592:ℝ) < p) (hm : (1.2566370621e-6:ℝ) ≤ m) :
    (6.62607015e-34:ℝ)^2 * (1e-10) / (4 * p^2 * m * (1.602176634e-19:ℝ)^3 * (5.8e-6)) < (6.1e-6:ℝ)^2 := by
  have hp0 : (0:ℝ) < p := by linarith
  have hm0 : (0:ℝ) < m := by linarith
  have hp' : (3.141592:ℝ) ≤ p := hp.le
  have hd : (0:ℝ) < 4 * p^2 * m * (1.602176634e-19:ℝ)^3 * (5.8e-6) := by positivity
  rw [div_lt_iff hd]
  have key : (6.62607015e-34:ℝ)^2 * (1e-10) <
      (6.1e-6:ℝ)^2 * (4 * (3.141592:ℝ)^2 * (1.2566370621e-6) * (1.602176634e-19:ℝ)^3 * (5.8e-6)) := by
    norm_num
  have mono : (6.1e-6:ℝ)^2 * (4 * (3.141592:ℝ)^2 * (1.2566370621e-6) * (1.602176634e-19:ℝ)^3 * (5.8e-6))
      ≤ (6.1e-6:ℝ)^2 * (4 * p^2 * m * (1.602176634e-19:ℝ)^3 * (5.8e-6)) := by
    gcongr
  linarith

theorem london_bound_pi :
    (6.62607015e-34:ℝ)^2 * (1e-10) / (4 * Real.pi^2 * (1.25663706212e-6:ℝ) * (1.602176634e-19:ℝ)^3 * (5.8e-6))
      < (6.1e-6:ℝ)^2 :=
  london_bound Real.pi _ Real.pi_gt_3141592 (by norm_num)
