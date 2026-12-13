import Lean

-- Generic integer lemmas, unrelated to any unpublished manuscript.
theorem integerCrossGap (a b c d : Int) (h : a*d ≠ c*b) :
    1 ≤ a*d-c*b ∨ 1 ≤ c*b-a*d := by
  omega

theorem integerOrderedRoots (x y z : Int) (hxy : y ≤ x) :
    z ≤ x ↔ z ≤ y ∨ 0 ≤ (x-z)*(z-y) := by
  constructor
  · intro hz
    by_cases hzy : z ≤ y
    · exact Or.inl hzy
    · exact Or.inr (Int.mul_nonneg (by omega) (by omega))
  · intro h
    rcases h with h | h
    · omega
    · by_cases hzx : z ≤ x
      · exact hzx
      · have hneg : x-z < 0 := by omega
        have hpos : 0 < z-y := by omega
        have hbad := Int.mul_neg_of_neg_of_pos hneg hpos
        omega

#print axioms integerCrossGap
#print axioms integerOrderedRoots
