"""Batch 17, item 4268 (p. 11146, Sec. 11.3, Table 11.3.1).
Certifies with exact rational arithmetic only (standard library), using the
rational enclosure 314159265358979e-14 < pi < 314159265358980e-14, that the
Table 11.3.1 parameters satisfy the hypotheses of Theorem 11.3.4.1 (p. 11142):
    b = Ib/(2 Ic) > 1,   Leff = LS - M^2/LT > 0,   0 < l = Leff*Ic/Phi0 < 1/(2*pi),
and that the Floquet bound (11.3.23),
    m <= exp(-(1/(pi l) - 2) * 2 pi/(b+1)),
gives m <= 0.52223 (table value).  Phi0 = h/(2e) with exact SI-2019 h, e.
Also certifies the robust statement: for ANY LT > 0, l < LS*Ic/Phi0 < 1/(2 pi).
Runtime: well under one second.
"""
from fractions import Fraction as F

h = F('6.62607015e-34'); e = F('1.602176634e-19'); Phi0 = h / (2 * e)
LS = F('30e-12'); M = F('150e-12'); LT = F('49.97514e-9')
Ic = F('10e-6'); Ib = F('24e-6')
PI_LO, PI_HI = F(314159265358979, 10**14), F(314159265358980, 10**14)

b = Ib / (2 * Ic)
Leff = LS - M * M / LT
l = Leff * Ic / Phi0
l_robust = LS * Ic / Phi0
assert b > 1
assert Leff > 0
assert 0 < l and l * 2 * PI_HI < 1          # l < 1/(2 pi)
assert l_robust * 2 * PI_HI < 1             # holds for every LT > 0

# exponent x = (1/(pi l) - 2) * 2 pi/(b+1) = 2/(l (b+1)) - 4 pi/(b+1); rational lower bound:
x_lo = F(2) / (l * (b + 1)) - 4 * PI_HI / (b + 1)
assert x_lo > 0
# exp(x_lo) >= partial Taylor sum S (all terms positive), so m <= exp(-x) <= exp(-x_lo) <= 1/S.
S, term = F(0), F(1)
for k in range(0, 40):
    S += term
    term = term * x_lo / (k + 1)
assert 1 / S <= F('0.52223'), float(1 / S)
print('b =', b, ' Leff (pH) =', float(Leff * 10**12), ' l =', float(l))
print('1/(2 pi) >', float(1 / (2 * PI_HI)), '; robust l bound (any LT>0) =', float(l_robust))
print('certified Floquet bound m <=', float(1 / S), '<= 0.52223')
print('CERTIFIED')
