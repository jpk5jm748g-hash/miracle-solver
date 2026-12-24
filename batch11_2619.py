# Certifies (exact rational arithmetic) the box-hypothesis check quoted on p. 6198 (Sec. 7.2):
#   4 * (10100)^2 < (20814.75)^2   (Hz units)
from fractions import Fraction as F
lhs = 4 * F(10100) ** 2
rhs = F(2081475, 100) ** 2
assert lhs < rhs, (lhs, rhs)
print("4*10100^2 =", lhs, " < 20814.75^2 =", rhs, " margin =", rhs - lhs)
