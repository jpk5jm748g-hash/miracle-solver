"""Exact rational enclosure of the extrema of Omega_z / partial_y E."""
from fractions import Fraction as F
from math import isqrt

def root_bounds(x, scale=10**40):
    z=isqrt(x.numerator*scale**2//x.denominator)
    lo,hi=F(z,scale),F(z+1,scale)
    assert lo*lo<=x<hi*hi
    return lo,hi
l,u=root_bounds(F(2))
slo,shi=(l+F(1,500))**2,(u+F(1,500))**2
assert 2<slo<shi<3
zlo=root_bounds(slo-1)[0]; zhi=root_bounds(shi-1)[1]
minlo,minhi=(4-shi)/(4*shi),(4-slo)/(4*slo)
maxlo,maxhi=1/(2*shi*zhi),1/(2*slo*zlo)
assert F('0.24858878079075')<minlo<=minhi< F('0.24858878079076')
assert F('0.24859176249309')<maxlo<=maxhi< F('0.24859176249310')
for label,a,b in [('s=mu^2',slo,shi),('r_min',minlo,minhi),('r_max',maxlo,maxhi)]:
    print(label, '\n  exact lower',a,'\n  exact upper',b,'\n  display',float(a),float(b))
print('PASS: 0.24858878079075 < ratio < 0.24859176249310')
