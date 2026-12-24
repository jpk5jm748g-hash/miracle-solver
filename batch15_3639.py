# Certifies (book p. 9274, eq. 9.7.447): 3 - h2(0.01) - 0.01*log2(63) > 2.8594,
# and that f(e) = h2(e) + e*log2(63) is increasing on (0, 63/64), so the hashing
# bound 3 - f(e) at the worst admissible error e = 0.01 is the minimum over 0 <= e <= 0.01.
# Standard library only: decimal at 60 digits (ln is correctly rounded per the
# General Decimal Arithmetic spec); a margin of 1e-50 per operation is far larger
# than the accumulated rounding error, and the certified gap is ~3e-5.
from decimal import Decimal as D, getcontext
from fractions import Fraction
getcontext().prec = 60
e = D(1)/D(100)
L2 = D(2).ln()
h2 = -e*e.ln()/L2 - (1-e)*(1-e).ln()/L2
val = 3 - h2 - e*D(63).ln()/L2
margin = D('1e-50')
print("value:", val)
assert val - margin > D('2.8594'), "bound not certified"
# f'(e) = log2((1-e)/e) + log2(63) > 0  iff  63(1-e) > e  iff  e < 63/64.
assert Fraction(1, 100) < Fraction(63, 64)
print("CERTIFIED: 3 - h2(0.01) - 0.01 log2 63 > 2.8594, and the bound is decreasing in e on [0, 63/64)")
