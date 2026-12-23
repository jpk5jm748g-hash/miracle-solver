"""Exact rational two-level effect-tomography calibration regression.
No laboratory data; six synthetic expectation values and all error-box vertices.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]
# E = [[a, c+id], [c-id,b]]; use E that is strictly between 0 and I.
a,b,c,d=F(2,5),F(3,5),F(1,8),F(1,16)
base=[a,b,(a+b)/2+c,(a+b)/2-c,(a+b)/2-d,(a+b)/2+d]
def reconstruct(p):return p[0],p[1],(p[2]-p[3])/2,(p[5]-p[4])/2
assert reconstruct(base)==(a,b,c,d)
def psd(t):
    a,b,c,d=t;return min(a,b,a*b-c*c-d*d)>=0
assert psd((a,b,c,d)) and psd((1-a,1-b,-c,-d))
eps=F(1,10**6);norm_bound=F(5,2)*eps
for signs in product([-1,1],repeat=6):
    p=[x+eps*s for x,s in zip(base,signs)];r=reconstruct(p);q=[u-v for u,v in zip(r,(a,b,c,d))];a0,b0,c0,d0=q
    assert psd((norm_bound-a0,norm_bound-b0,-c0,-d0))
    assert psd((norm_bound+a0,norm_bound+b0,c0,d0))
res=dict(provenance='synthetic arithmetic check; not physical measurement',preparations=6,vertices=64,uniform_expectation_error=str(eps),rational_spectral_error_bound=str(norm_bound),effect=[str(x) for x in (a,b,c,d)],expectations=[str(x) for x in base],all_pass=True)
(R/'results/effect_metrology_v12.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
