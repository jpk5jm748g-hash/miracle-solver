import Mathlib

/-! Printed statements whose automatic extraction lost a square root, a minus sign
or a superscript. Each is stated here in the form printed on its page; square-root
comparisons are proved through `Real.sqrt_lt'` and `Real.lt_sqrt`. -/

namespace UQST.Batch4

theorem p_sqrt8_lower : (2828427 : ℝ) / 10^6 < Real.sqrt 8 := by
  rw [Real.lt_sqrt (by norm_num)]; norm_num
theorem p_sqrt8_upper : Real.sqrt 8 < 283/100 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt3 : Real.sqrt 3 < 7/4 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt2 : Real.sqrt 2 < 3/2 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt5 : Real.sqrt 5 < 9/4 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt7 : Real.sqrt 7 < 53/20 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt11half : Real.sqrt (11/2) < 47/20 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt181 : Real.sqrt 181 / 20 < 673/1000 := by
  rw [div_lt_iff (by norm_num), Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt59999 : Real.sqrt 59999 < 244947/1000 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt65 : Real.sqrt (6/5) < 11/10 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt23 : (4/5 : ℝ) < Real.sqrt (2/3) := by rw [Real.lt_sqrt (by norm_num)]; norm_num
theorem p_sqrt8div4 : Real.sqrt 8 / 4 < 3/4 := by
  rw [div_lt_iff (by norm_num), Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt2div10 : Real.sqrt 2 / 10 < 1/6 := by
  rw [div_lt_iff (by norm_num), Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_sqrt13 : (27735 : ℝ)/10^5 < 1 / Real.sqrt 13 := by
  rw [lt_div_iff (Real.sqrt_pos.mpr (by norm_num))]
  have : Real.sqrt 13 < 10^5/27735 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have h0 : 0 ≤ Real.sqrt 13 := Real.sqrt_nonneg _
  nlinarith
theorem p_sqrt17 : (11 : ℝ)/4 + Real.sqrt 17 < 6874/1000 := by
  have : Real.sqrt 17 < 6874/1000 - 11/4 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith
theorem p_sqrt_1_17sq : -1 + Real.sqrt (1 + (17/10)^2) < 1 := by
  have : Real.sqrt (1 + (17/10)^2) < 2 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith
theorem p_sqrt_1_39sq : Real.sqrt (1 + (39/10)^2) < 41/10 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num
theorem p_6_21 : (6:ℚ)^2 + 21^2 < 22^2 := by norm_num
theorem p_119 : (119:ℤ)^2 - 169^2 + 120^2 = 0 := by norm_num
theorem p_96 : (96:ℚ)/6^4 = 2/27 := by norm_num
theorem p_3_4_7 : 1 - (3/4:ℚ)^7 > 3/4 := by norm_num
theorem p_125_104 : (125/104 : ℚ)^6 > 3 := by norm_num
theorem p_75_4 : (12:ℚ)/(4/5)^2 = 75/4 := by norm_num
theorem p_297 : 1 - (5:ℚ)/7 - 11/100 - 6/1000 = 297/1750 := by norm_num
theorem p_12_14 : 1 - (12/14:ℚ)^2 = 13/49 := by norm_num
theorem p_37_64 : 1 - (3/4:ℚ)^3 = 37/64 := by norm_num
theorem p_41_45 : 1 - (2/3:ℚ)^2/5 = 41/45 := by norm_num
theorem p_4_9 : (4:ℚ) * 9^2 = 324 := by norm_num
theorem p_04_03 : (4/10:ℚ)^2 + (3/10)^2 = 1/4 := by norm_num
theorem p_4619 : (103/1000:ℚ) - (164/1000)^2/2 - 12/404 = 377797/6312500 := by norm_num
theorem p_127_50 : (19 + 3*(9/4:ℚ))/4 < (127/50)^2 := by norm_num
theorem p_6_7 : 1 - (6/7:ℚ)^4 > (9/10)^8 := by norm_num
theorem p_4_25 : (4/25:ℚ)^2/(16/25) = 1/25 := by norm_num
theorem p_2_20 : (2:ℕ)^20 = 1048576 := by norm_num
theorem p_exp48 : (14500:ℚ) < ∑ n in Finset.range 18, (48/5:ℚ)^n / (Nat.factorial n) := by
  simp [Finset.sum_range_succ, Nat.factorial]; norm_num

end UQST.Batch4
