# Certifies, in exact rational arithmetic, the hypotheses of Theorem 12.4.30.1 (p. 12130)
# for the synthetic example on p. 12131: A=diag(0,5), C=3, B=(1/4,0), e=0, r=1/4.
from fractions import Fraction as F
e, other, C, b, r = F(0), F(5), F(3), F(1,4), F(1,4)
Delta = abs(other - e)                      # gap of e in spec(A)
delta = min(abs(C - (e - r)), abs(C - (e + r))) if not (e - r <= C <= e + r) else F(0)
assert Delta > 2*r, "Delta > 2r"
assert delta == F(11,4) and delta > 0
shift = b*b/delta
assert shift == F(1,44) and shift < r, "b^2/delta < r"
# exact eigenvalue of the 2x2 block [[0,1/4],[1/4,3]] (other block decouples): E=(3-sqrt(37/4))/2
# check |E-e|<=1/44 exactly: E in [-1/44,0]  <=>  sqrt(37/4) in [3, 3+1/22]  <=> 37/4 in [9,(67/22)^2]
assert F(9) <= F(37,4) <= F(67,22)**2
print("certified: Delta=5>1/2, delta=11/4, b^2/delta=1/44<1/4, E in [-1/44,0]")
