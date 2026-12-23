"""Exact-rational constants for V8. No experimental data or random draws."""
from fractions import Fraction as Q
from math import isqrt, factorial
import json
from pathlib import Path
# Elementary pi enclosure, e<3, Gaussian constants at beta=m=M=sigma=1.
pilo,pihi=Q(314159,100000),Q(314160,100000)
assert Q(1,2*pihi)**3 > Q(63,1000)**2
assert Q(1,2*pilo)**3 < Q(64,1000)**2
assert Q(1,4*pilo)**3 < Q(23,1000)**2
assert Q(1,2*pilo)<Q(2,5)**2
C=Q(1,8); R=Q(1,5); z=Q(1,1000); q=3*R; g=50
B=C*q/(1-q); assert B<1
saddle_tail=2*(z/R)**2*B
assert saddle_tail<Q(63,1000)*z/2
error=g*B*(z/R)**2
lower=z*Q(63,1000)*g/(1+g*Q(23,1000))-error
upper=z*Q(64,1000)*g+error
assert lower>0
# Pair splitting: p1^2+p2^2+p1.p2 >= (p1^2+p2^2)/2.
# For h=-Delta-2 lambda exp(-r^2/2), phi=exp(-a sqrt(r^2+b^2)),
# certify local energy >= -0.59 by interval arithmetic in s=r^2.
a,b,lam=Q(755,1000),Q(722,1000),Q(134027255,100000000)
scale=10**9

def sqrt_up(x):
    return Q(isqrt((x.numerator*scale**2)//x.denominator)+1,scale)

def exp_neg_up(x):
    term=Q(1); accum=term
    for j in range(1,21):
        term*=x/j; accum+=term
    return 1/accum
min_bound=Q(100); n=5000
for i in range(n):
    lo,hi=Q(i,200),Q(i+1,200)
    lb=a*(2*lo+3*b*b)/((hi+b*b)*sqrt_up(hi+b*b))-a*a*hi/(hi+b*b)-2*lam*exp_neg_up(lo/2)
    min_bound=min(min_bound,lb)
    assert lb>=-Q(59,100), (i,float(lb))
tail=-a*a-2*lam*exp_neg_up(Q(25,2))
assert tail>=-Q(59,100)
result={'cluster_bound_B':str(B),'saddle_tail_bound':str(saddle_tail),'free_energy_lower_exact':str(lower),'free_energy_upper_exact':str(upper),'free_energy_lower':float(lower),'free_energy_upper':float(upper),'density_bounds':[float(Q(63,1000)*z-saddle_tail),float(Q(64,1000)*z+saddle_tail)],'trimer_lower_bound':'-59/100','trimer_grid_bins':n,'trimer_min_grid_bound':float(min_bound),'trimer_tail_bound':float(tail),'all_assertions':'PASS'}
print(json.dumps(result,indent=2))
Path('verification/v8/V8_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
