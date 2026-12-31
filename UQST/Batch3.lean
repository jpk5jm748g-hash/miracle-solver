import Mathlib

/-! Arithmetic claims extracted from pages 10001–16259 of the book (physical page index),
checked exactly. Labels are printed page numbers. -/

namespace UQST.Batch3

/-- page 9683: `10+6+5 = 21` -/
theorem p9683_0 : (10:ℚ)+(6:ℚ)+(5:ℚ) = (21:ℚ) := by norm_num [abs_le]

/-- page 9720: `1/45 + 8/9 + 256/45 = 33/5` -/
theorem p9720_1 : (1:ℚ)/(45:ℚ) + (8:ℚ)/(9:ℚ) + (256:ℚ)/(45:ℚ) = (33:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 9722: `4 · 3 · 4 = 48` -/
theorem p9722_2 : (4:ℚ) * (3:ℚ) * (4:ℚ) = (48:ℚ) := by norm_num [abs_le]

/-- page 10116: `32 + 144 + 64 + 12 + 12 + 20 = 284` -/
theorem p10116_3 : (32:ℚ) + (144:ℚ) + (64:ℚ) + (12:ℚ) + (12:ℚ) + (20:ℚ) = (284:ℚ) := by norm_num [abs_le]

/-- page 10505: `5/256 > 0` -/
theorem p10505_4 : (5:ℚ)/(256:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 10565: `15244997/5625000 > 2` -/
theorem p10565_5 : (15244997:ℚ)/(5625000:ℚ) > (2:ℚ) := by norm_num [abs_le]

/-- page 10613: `1 + 1 + 4 = 6` -/
theorem p10613_6 : (1:ℚ) + (1:ℚ) + (4:ℚ) = (6:ℚ) := by norm_num [abs_le]

/-- page 10864: `00515505 > 1/200` -/
theorem p10864_7 : (00515505:ℚ) > (1:ℚ)/(200:ℚ) := by norm_num [abs_le]

/-- page 11185: `3 + 7 + 11 = 21` -/
theorem p11185_8 : (3:ℚ) + (7:ℚ) + (11:ℚ) = (21:ℚ) := by norm_num [abs_le]

/-- page 11185: `5 + 9 = 14` -/
theorem p11185_9 : (5:ℚ) + (9:ℚ) = (14:ℚ) := by norm_num [abs_le]

/-- page 11185: `21 + 14 = 35` -/
theorem p11185_10 : (21:ℚ) + (14:ℚ) = (35:ℚ) := by norm_num [abs_le]

/-- page 11194: `10 + 3 = 13` -/
theorem p11194_11 : (10:ℚ) + (3:ℚ) = (13:ℚ) := by norm_num [abs_le]

/-- page 11215: `3 + 5 + 7 + 9 + 11 = 35` -/
theorem p11215_12 : (3:ℚ) + (5:ℚ) + (7:ℚ) + (9:ℚ) + (11:ℚ) = (35:ℚ) := by norm_num [abs_le]

/-- page 11313: `8/3 < 10` -/
theorem p11313_13 : (8:ℚ)/(3:ℚ) < (10:ℚ) := by norm_num [abs_le]

/-- page 11313: `8/3 < 7` -/
theorem p11313_14 : (8:ℚ)/(3:ℚ) < (7:ℚ) := by norm_num [abs_le]

/-- page 11323: `96/(21/40) < 183` -/
theorem p11323_15 : (96:ℚ)/((21:ℚ)/(40:ℚ)) < (183:ℚ) := by norm_num [abs_le]

/-- page 11365: `5018975726 > 1/2` -/
theorem p11365_16 : (5018975726:ℚ) > (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 11385: `5/11 > 2/5` -/
theorem p11385_17 : (5:ℚ)/(11:ℚ) > (2:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 11715: `64/128 = 1/2` -/
theorem p11715_18 : (64:ℚ)/(128:ℚ) = (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 11835: `3/8 + 1/2 < 1` -/
theorem p11835_19 : (3:ℚ)/(8:ℚ) + (1:ℚ)/(2:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 11836: `6 > 12/5` -/
theorem p11836_20 : (6:ℚ) > (12:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 12140: `1/35840 < 10` -/
theorem p12140_21 : (1:ℚ)/(35840:ℚ) < (10:ℚ) := by norm_num [abs_le]

/-- page 13306: `10 > (11/4)` -/
theorem p13306_22 : (10:ℚ) > ((11:ℚ)/(4:ℚ)) := by norm_num [abs_le]

/-- page 13319: `1/ 6 < 41/100` -/
theorem p13319_23 : (1:ℚ)/ (6:ℚ) < (41:ℚ)/(100:ℚ) := by norm_num [abs_le]

/-- page 13647: `(1 + 3/5)/2 = 4/5` -/
theorem p13647_24 : ((1:ℚ) + (3:ℚ)/(5:ℚ))/(2:ℚ) = (4:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 14036: `5794 > 1/2` -/
theorem p14036_25 : (5794:ℚ) > (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 14118: `3.6/2.7 = 4/3` -/
theorem p14118_26 : (3.6:ℚ)/(2.7:ℚ) = (4:ℚ)/(3:ℚ) := by norm_num [abs_le]

/-- page 14199: `155 > 2/ 3` -/
theorem p14199_27 : (155:ℚ) > (2:ℚ)/ (3:ℚ) := by norm_num [abs_le]

/-- page 15007: `7/16 < 2` -/
theorem p15007_28 : (7:ℚ)/(16:ℚ) < (2:ℚ) := by norm_num [abs_le]

/-- page 15018: `(7/50)/24 = 7/1200` -/
theorem p15018_29 : ((7:ℚ)/(50:ℚ))/(24:ℚ) = (7:ℚ)/(1200:ℚ) := by norm_num [abs_le]

/-- page 15207: `7603.2794 − 7602.6202 = 0.6592` -/
theorem p15207_30 : (7603.2794:ℚ) - (7602.6202:ℚ) = (0.6592:ℚ) := by norm_num [abs_le]

/-- page 15207: `7603.3450 − 7602.6858 = 0.6592` -/
theorem p15207_31 : (7603.3450:ℚ) - (7602.6858:ℚ) = (0.6592:ℚ) := by norm_num [abs_le]

/-- page 15456: `5/4 < 10000` -/
theorem p15456_32 : (5:ℚ)/(4:ℚ) < (10000:ℚ) := by norm_num [abs_le]

/-- page 15460: `509/ 99 < 10` -/
theorem p15460_33 : (509:ℚ)/ (99:ℚ) < (10:ℚ) := by norm_num [abs_le]

/-- page 15583: `1357 − 602 − 606 = 149` -/
theorem p15583_34 : (1357:ℚ) - (602:ℚ) - (606:ℚ) = (149:ℚ) := by norm_num [abs_le]

/-- page 15626: `14/1875 = 0.007466` -/
theorem p15626_35 : |((14:ℚ)/(1875:ℚ)) - ((0.007466:ℚ))| ≤ (1:ℚ)/100000000 := by norm_num [abs_le]

/-- page 15665: `20 · 100^{6}/10254^{3} > 18.55` -/
theorem p15665_36 : (20:ℚ) * (100:ℚ)^6/(10254:ℚ)^3 > (18.55:ℚ) := by norm_num [abs_le]

/-- page 15665: `2/7 − 120/479 = 118/3353` -/
theorem p15665_37 : (2:ℚ)/(7:ℚ) - (120:ℚ)/(479:ℚ) = (118:ℚ)/(3353:ℚ) := by norm_num [abs_le]

end UQST.Batch3