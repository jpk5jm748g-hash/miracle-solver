#!/usr/bin/env python3
"""Exact discrete-time lossy ring projector, synthetic bin weights only."""
from fractions import Fraction as F
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import json
M=100; ell=F(999999,1000000); R=F(1,2)
raw=[(j*(M+1-j))**2 for j in range(1,M+1)]
w=[F(x,sum(raw)) for x in raw]
# y_j is the survival of the post-coupler intracavity amplitude squared
# through all subsequent encounters; loss is applied after each capture coupler.
S=F(0); D=[]
for j in range(M,0,-1):
    weighted=w[j-1]/ell**(M-j+1)
    D.append(S+weighted/R);S+=weighted
p=1/max(D); y=F(1); controls=[]
for j in range(M,0,-1):
    r=p*w[j-1]/(ell*y)
    assert 0<=r<=R and ell*r*y==p*w[j-1]
    controls.append(r);y=ell*(1-r)*y
    assert y>0
assert max(controls)==R and sum(w)==1
# Release uses reverse encounter order, with attenuation before the coupler.
# The loss-free captured component followed by matched release is p^2.
def dec(v,up):
    with localcontext() as c:
        c.prec=70;c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str((Decimal(v.numerator)/Decimal(v.denominator)).quantize(Decimal('1e-24'),rounding=c.rounding))
result={'scope':'Exact finite-step passive beam-splitter and attenuation model; polynomial bin weights, not a Meep model or the R9 sine pulse. No intra-bin Maxwell/dispersion approximation is certified.', 'bins':M,'per_encounter_internal_survival':str(ell),'power_coupling_ceiling':str(R),'p_optimal_interval':[dec(p,False),dec(p,True)],'capture_release_probability_interval':[dec(p*p,False),dec(p*p,True)],'max_coupling':str(max(controls)),'active_bin':M-D.index(max(D)),'y0_interval':[dec(y,False),dec(y,True)],'all_100_exact_kernel_identities':'PASS','controls':[{'bin':j,'coupling_interval':[dec(r,False),dec(r,True)]} for j,r in zip(range(1,M+1),reversed(controls))]}
print(json.dumps(result,indent=2))
