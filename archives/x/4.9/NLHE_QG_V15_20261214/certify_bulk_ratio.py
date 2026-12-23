"""Exact-rational material-scale normalized Hall/Drude ratio enclosure.
R = (t0/(e*a)) chi_xyy^(av,RTA) / sigma_yy^(RTA)
for a clean T=0 Fermi pocket with a positive momentum-dependent lifetime.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

def square_root_bounds(q,scale=10**25):
    low=isqrt((q.numerator*scale*scale)//q.denominator)
    return Q(low,scale), Q(low+1,scale)

t=Q(1,10)
cos_lo=1-t*t/2+t**4/24-t**6/720
cos_hi=1-t*t/2+t**4/24
rt2lo,rt2hi=square_root_bounds(Q(2))
mu2lo=(rt2lo+Q(1,500))**2
mu2hi=(rt2hi+Q(1,500))**2
bound_lo=(2*cos_lo-1)/(2*mu2hi*(3-2*cos_lo))
bound_hi=Q(1)/(2*mu2lo)
assert 0<bound_lo<bound_hi
out=Path(__file__).parent/'bulk_ratio_certificate.txt'
out.write_text('Exact rational normalized Hall/Drude conversion factor, all tau(k)>0\n'
               f'lower={bound_lo.numerator}/{bound_lo.denominator}\n'
               f'upper={bound_hi.numerator}/{bound_hi.denominator}\n'
               f'display_lo={float(bound_lo):.16g}\n'
               f'display_hi={float(bound_hi):.16g}\n')
print('CERTIFIED dimensionless ratio',float(bound_lo),float(bound_hi))
