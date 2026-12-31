import Mathlib

/-! Arithmetic claims extracted from pages 5001–10000 of the book (physical page index),
checked exactly. Labels are printed page numbers. -/

namespace UQST.Batch2

/-- page 4941: `1/25 > 0` -/
theorem p4941_0 : (1:ℚ)/(25:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 5232: `9/8 = 1.125` -/
theorem p5232_1 : (9:ℚ)/(8:ℚ) = (1.125:ℚ) := by norm_num [abs_le]

/-- page 5460: `25/96 > 1/4` -/
theorem p5460_2 : (25:ℚ)/(96:ℚ) > (1:ℚ)/(4:ℚ) := by norm_num [abs_le]

/-- page 5567: `9/2 > 1` -/
theorem p5567_3 : (9:ℚ)/(2:ℚ) > (1:ℚ) := by norm_num [abs_le]

/-- page 6454: `16/76 = 4/19` -/
theorem p6454_4 : (16:ℚ)/(76:ℚ) = (4:ℚ)/(19:ℚ) := by norm_num [abs_le]

/-- page 6523: `1/ 2 < 3/4` -/
theorem p6523_5 : (1:ℚ)/ (2:ℚ) < (3:ℚ)/(4:ℚ) := by norm_num [abs_le]

/-- page 6857: `7^{3} = 343` -/
theorem p6857_6 : (7:ℚ)^3 = (343:ℚ) := by norm_num [abs_le]

/-- page 6991: `7 · 16 + 8 = 120` -/
theorem p6991_7 : (7:ℚ) * (16:ℚ) + (8:ℚ) = (120:ℚ) := by norm_num [abs_le]

/-- page 7072: `0.6/3 = 1/5` -/
theorem p7072_8 : (0.6:ℚ)/(3:ℚ) = (1:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 7088: `4999999/3996000 < 63/50` -/
theorem p7088_9 : (4999999:ℚ)/(3996000:ℚ) < (63:ℚ)/(50:ℚ) := by norm_num [abs_le]

/-- page 7093: `5/50000 = 1/10000` -/
theorem p7093_10 : (5:ℚ)/(50000:ℚ) = (1:ℚ)/(10000:ℚ) := by norm_num [abs_le]

/-- page 7097: `1 − 1/1200 > 0` -/
theorem p7097_11 : (1:ℚ) - (1:ℚ)/(1200:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 7115: `12 · 5/1200 = 1/20` -/
theorem p7115_12 : (12:ℚ) * (5:ℚ)/(1200:ℚ) = (1:ℚ)/(20:ℚ) := by norm_num [abs_le]

/-- page 7160: `(1−3/20000000) > 0.999999` -/
theorem p7160_13 : ((1:ℚ)-(3:ℚ)/(20000000:ℚ)) > (0.999999:ℚ) := by norm_num [abs_le]

/-- page 7178: `1/8 + 3/80 = 13/80` -/
theorem p7178_14 : (1:ℚ)/(8:ℚ) + (3:ℚ)/(80:ℚ) = (13:ℚ)/(80:ℚ) := by norm_num [abs_le]

/-- page 7178: `2/17 > 1/16` -/
theorem p7178_15 : (2:ℚ)/(17:ℚ) > (1:ℚ)/(16:ℚ) := by norm_num [abs_le]

/-- page 7821: `2559744009599840001/2560000000000000000 > 0` -/
theorem p7821_16 : (2559744009599840001:ℚ)/(2560000000000000000:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 8046: `121/99 = 11/9` -/
theorem p8046_17 : (121:ℚ)/(99:ℚ) = (11:ℚ)/(9:ℚ) := by norm_num [abs_le]

/-- page 8436a: `9/16 = 0.5625` -/
theorem p8436a_18 : (9:ℚ)/(16:ℚ) = (0.5625:ℚ) := by norm_num [abs_le]

/-- page 8669: `1 + 9 = 10` -/
theorem p8669_19 : (1:ℚ) + (9:ℚ) = (10:ℚ) := by norm_num [abs_le]

/-- page 9089: `853553 > 3/4` -/
theorem p9089_20 : (853553:ℚ) > (3:ℚ)/(4:ℚ) := by norm_num [abs_le]

/-- page 9241: `1/ 3 < 578/10` -/
theorem p9241_21 : (1:ℚ)/ (3:ℚ) < (578:ℚ)/(10:ℚ) := by norm_num [abs_le]

end UQST.Batch2