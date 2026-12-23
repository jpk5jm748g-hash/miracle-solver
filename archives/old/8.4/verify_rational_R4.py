"""Exact rational postprocessing of the external finite-inertia certificate.
Does not rerun Arb or MPB. All numbers are Fractions, no floats in assertions.
"""
from fractions import Fraction as Q
lo,hi=Q(295,1000),Q(365,1000)
root2_upper=Q(1415,1000)
assert root2_upper**2>2
h=root2_upper/80
s=hi**4*Q(11,2)**2/(Q(7,2)**2-12*hi**2)
assert 0<s<Q(51,1000)
# The displayed six-digit nominal bounds use a tighter rational bound on sqrt(2).
rt=Q(14142135624,10**10)
assert rt**2>2
assert lo+rt/80<Q(312678,10**6)
assert hi-rt/80>Q(347322,10**6)
a,b,rho=Q(99,100),Q(101,100),Q(1,20)
# Avoid taking square roots; compare squared positive upper/lower estimates.
upper2=(lo+h)**2*(b/a)/(a*a*(1-rho))
lower2=(hi-h)**2*(a/b)/(b*b*(1+rho))
assert upper2<Q(328,1000)**2
assert lower2>Q(332,1000)**2
assert (lo+rt/80)**2*(b/a)/(a*a*(1-rho))<Q(32730,100000)**2
assert (hi-rt/80)**2*(a/b)/(b*b*(1+rho))>Q(33225,100000)**2
print('PASS: exact rational Fourier-tail and robust common-gap endpoints')
print('nominal gap contains [0.312678, 0.347322]')
print('robust periodic TM gap contains [0.328, 0.332]')
