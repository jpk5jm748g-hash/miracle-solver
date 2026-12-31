import Mathlib

/-! Arithmetic claims extracted from pages 1–5000 of the book (physical page index),
checked exactly. Labels are printed page numbers. -/

namespace UQST.Batch1

/-- page 129: `75/1600 = 3/64` -/
theorem p129_0 : (75:ℚ)/(1600:ℚ) = (3:ℚ)/(64:ℚ) := by norm_num [abs_le]

/-- page 144: `29/64 > 109/256` -/
theorem p144_1 : (29:ℚ)/(64:ℚ) > (109:ℚ)/(256:ℚ) := by norm_num [abs_le]

/-- page 149: `16571/5000 < 10/3` -/
theorem p149_2 : (16571:ℚ)/(5000:ℚ) < (10:ℚ)/(3:ℚ) := by norm_num [abs_le]

/-- page 300: `7/5 > 1` -/
theorem p300_3 : (7:ℚ)/(5:ℚ) > (1:ℚ) := by norm_num [abs_le]

/-- page 300: `16/25 + 9/25 = 1` -/
theorem p300_4 : (16:ℚ)/(25:ℚ) + (9:ℚ)/(25:ℚ) = (1:ℚ) := by norm_num [abs_le]

/-- page 300: `10657/10000 > 1` -/
theorem p300_5 : (10657:ℚ)/(10000:ℚ) > (1:ℚ) := by norm_num [abs_le]

/-- page 300: `91817/100000 < 1` -/
theorem p300_6 : (91817:ℚ)/(100000:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 302: `19/20 < 1` -/
theorem p302_7 : (19:ℚ)/(20:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 302: `9801/10000 + 9604/10000 = 19405/10000` -/
theorem p302_8 : (9801:ℚ)/(10000:ℚ) + (9604:ℚ)/(10000:ℚ) = (19405:ℚ)/(10000:ℚ) := by norm_num [abs_le]

/-- page 399a: `0 < 1/2` -/
theorem p399a_9 : (0:ℚ) < (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 399a: `3263/10 > 0` -/
theorem p399a_10 : (3263:ℚ)/(10:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 700: `3/4 < 4/5` -/
theorem p700_11 : (3:ℚ)/(4:ℚ) < (4:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 700: `1/2 > 2/5` -/
theorem p700_12 : (1:ℚ)/(2:ℚ) > (2:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 779: `1/28 > 1/30` -/
theorem p779_13 : (1:ℚ)/(28:ℚ) > (1:ℚ)/(30:ℚ) := by norm_num [abs_le]

/-- page 807a: `1/60 < 1/50` -/
theorem p807a_14 : (1:ℚ)/(60:ℚ) < (1:ℚ)/(50:ℚ) := by norm_num [abs_le]

/-- page 807a: `(3 − 2.25)/2 = 3/8` -/
theorem p807a_15 : ((3:ℚ) - (2.25:ℚ))/(2:ℚ) = (3:ℚ)/(8:ℚ) := by norm_num [abs_le]

/-- page 821: `1/64 < 1/50` -/
theorem p821_16 : (1:ℚ)/(64:ℚ) < (1:ℚ)/(50:ℚ) := by norm_num [abs_le]

/-- page 849: `39/800 < 1/20` -/
theorem p849_17 : (39:ℚ)/(800:ℚ) < (1:ℚ)/(20:ℚ) := by norm_num [abs_le]

/-- page 849: `(1/4+11/16)/10 = 3/32` -/
theorem p849_18 : ((1:ℚ)/(4:ℚ)+(11:ℚ)/(16:ℚ))/(10:ℚ) = (3:ℚ)/(32:ℚ) := by norm_num [abs_le]

/-- page 903: `(5/8 + 1/64 + 1/16) = 45 /64` -/
theorem p903_19 : ((5:ℚ)/(8:ℚ) + (1:ℚ)/(64:ℚ) + (1:ℚ)/(16:ℚ)) = (45:ℚ) /(64:ℚ) := by norm_num [abs_le]

/-- page 906: `17/130 < 5/32` -/
theorem p906_20 : (17:ℚ)/(130:ℚ) < (5:ℚ)/(32:ℚ) := by norm_num [abs_le]

/-- page 906: `81/130 < 5/8` -/
theorem p906_21 : (81:ℚ)/(130:ℚ) < (5:ℚ)/(8:ℚ) := by norm_num [abs_le]

/-- page 914: `2 + 1 = 3` -/
theorem p914_22 : (2:ℚ) + (1:ℚ) = (3:ℚ) := by norm_num [abs_le]

/-- page 960: `1/1404104661094367232000 < 1/8192` -/
theorem p960_23 : (1:ℚ)/(1404104661094367232000:ℚ) < (1:ℚ)/(8192:ℚ) := by norm_num [abs_le]

/-- page 968a: `1 + 2 + 2 = 5` -/
theorem p968a_24 : (1:ℚ) + (2:ℚ) + (2:ℚ) = (5:ℚ) := by norm_num [abs_le]

/-- page 997: `30/128 = 15/64` -/
theorem p997_25 : (30:ℚ)/(128:ℚ) = (15:ℚ)/(64:ℚ) := by norm_num [abs_le]

/-- page 1011: `3 > 3/2` -/
theorem p1011_26 : (3:ℚ) > (3:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 1945: `6/6 = 1` -/
theorem p1945_27 : (6:ℚ)/(6:ℚ) = (1:ℚ) := by norm_num [abs_le]

/-- page 2151: `5/4 > 0` -/
theorem p2151_28 : (5:ℚ)/(4:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 2219: `3/2 < 2` -/
theorem p2219_29 : (3:ℚ)/(2:ℚ) < (2:ℚ) := by norm_num [abs_le]

/-- page 2351: `10.08/6 > 1.296` -/
theorem p2351_30 : (10.08:ℚ)/(6:ℚ) > (1.296:ℚ) := by norm_num [abs_le]

/-- page 2753b: `9914902961547/1695557682122500000000000 > 0` -/
theorem p2753b_31 : (9914902961547:ℚ)/(1695557682122500000000000:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 2753c: `14 > 37/10` -/
theorem p2753c_32 : (14:ℚ) > (37:ℚ)/(10:ℚ) := by norm_num [abs_le]

/-- page 2768a: `8/140 = 2/35` -/
theorem p2768a_33 : (8:ℚ)/(140:ℚ) = (2:ℚ)/(35:ℚ) := by norm_num [abs_le]

/-- page 2768a: `28/140 = 1/5` -/
theorem p2768a_34 : (28:ℚ)/(140:ℚ) = (1:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 2768b: `14·60/140 = 6` -/
theorem p2768b_35 : (14:ℚ)*(60:ℚ)/(140:ℚ) = (6:ℚ) := by norm_num [abs_le]

/-- page 2768b: `14·244/140 = 122/5` -/
theorem p2768b_36 : (14:ℚ)*(244:ℚ)/(140:ℚ) = (122:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 2835: `(60 − 34)/245 = 26/245` -/
theorem p2835_37 : ((60:ℚ) - (34:ℚ))/(245:ℚ) = (26:ℚ)/(245:ℚ) := by norm_num [abs_le]

/-- page 2845: `6 < 244949/10` -/
theorem p2845_38 : (6:ℚ) < (244949:ℚ)/(10:ℚ) := by norm_num [abs_le]

/-- page 2845: `18 < 424265/10` -/
theorem p2845_39 : (18:ℚ) < (424265:ℚ)/(10:ℚ) := by norm_num [abs_le]

/-- page 2941: `8 · 181 = 1448` -/
theorem p2941_40 : (8:ℚ) * (181:ℚ) = (1448:ℚ) := by norm_num [abs_le]

/-- page 3041: `4 · 18 − 25 = 47` -/
theorem p3041_41 : (4:ℚ) * (18:ℚ) - (25:ℚ) = (47:ℚ) := by norm_num [abs_le]

/-- page 3257: `10 /82797 < 5252` -/
theorem p3257_42 : (10:ℚ) /(82797:ℚ) < (5252:ℚ) := by norm_num [abs_le]

/-- page 3258: `000002 > 3/20` -/
theorem p3258_43 : (000002:ℚ) > (3:ℚ)/(20:ℚ) := by norm_num [abs_le]

/-- page 3306: `217/512 < 1` -/
theorem p3306_44 : (217:ℚ)/(512:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 3317: `65214/101250 = 3623/5625` -/
theorem p3317_45 : (65214:ℚ)/(101250:ℚ) = (3623:ℚ)/(5625:ℚ) := by norm_num [abs_le]

/-- page 3614: `2+2+1 = 5` -/
theorem p3614_46 : (2:ℚ)+(2:ℚ)+(1:ℚ) = (5:ℚ) := by norm_num [abs_le]

/-- page 3627: `991/1000 < 1` -/
theorem p3627_47 : (991:ℚ)/(1000:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 3679d: `2 · 324 · 24 = 15552` -/
theorem p3679d_48 : (2:ℚ) * (324:ℚ) * (24:ℚ) = (15552:ℚ) := by norm_num [abs_le]

/-- page 3865: `12871/65537 < 1/5` -/
theorem p3865_49 : (12871:ℚ)/(65537:ℚ) < (1:ℚ)/(5:ℚ) := by norm_num [abs_le]

/-- page 3886: `5/9 > 1/2` -/
theorem p3886_50 : (5:ℚ)/(9:ℚ) > (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 3909: `200997681353/207340882500 < 1` -/
theorem p3909_51 : (200997681353:ℚ)/(207340882500:ℚ) < (1:ℚ) := by norm_num [abs_le]

/-- page 3927: `591682898016/582622237229761 < 1/2` -/
theorem p3927_52 : (591682898016:ℚ)/(582622237229761:ℚ) < (1:ℚ)/(2:ℚ) := by norm_num [abs_le]

/-- page 4133: `(2001/1999) > 99/100` -/
theorem p4133_53 : ((2001:ℚ)/(1999:ℚ)) > (99:ℚ)/(100:ℚ) := by norm_num [abs_le]

/-- page 4457: `27/256 < 1/8` -/
theorem p4457_54 : (27:ℚ)/(256:ℚ) < (1:ℚ)/(8:ℚ) := by norm_num [abs_le]

/-- page 4608: `18259/500250 > 0` -/
theorem p4608_55 : (18259:ℚ)/(500250:ℚ) > (0:ℚ) := by norm_num [abs_le]

/-- page 4742: `8911/3000 > 17/100` -/
theorem p4742_56 : (8911:ℚ)/(3000:ℚ) > (17:ℚ)/(100:ℚ) := by norm_num [abs_le]

/-- page 4758: `8911/3000 > 9/50` -/
theorem p4758_57 : (8911:ℚ)/(3000:ℚ) > (9:ℚ)/(50:ℚ) := by norm_num [abs_le]

/-- page 4767: `32 /2 > 1` -/
theorem p4767_58 : (32:ℚ) /(2:ℚ) > (1:ℚ) := by norm_num [abs_le]

/-- page 4775: `7/6500 < 1/500` -/
theorem p4775_59 : (7:ℚ)/(6500:ℚ) < (1:ℚ)/(500:ℚ) := by norm_num [abs_le]

/-- page 4783: `2 + 14/3 = 20/3` -/
theorem p4783_60 : (2:ℚ) + (14:ℚ)/(3:ℚ) = (20:ℚ)/(3:ℚ) := by norm_num [abs_le]

/-- page 4783: `51/26000 < 1/500` -/
theorem p4783_61 : (51:ℚ)/(26000:ℚ) < (1:ℚ)/(500:ℚ) := by norm_num [abs_le]

/-- page 4793: `1 + 39/10 = 49/10` -/
theorem p4793_62 : (1:ℚ) + (39:ℚ)/(10:ℚ) = (49:ℚ)/(10:ℚ) := by norm_num [abs_le]

end UQST.Batch1