#!/usr/bin/env python3
"""Positive ground-state Gaussian electric weak-work coefficient and certified cube contact.
The electric Gaussian has nonzero area; no claim for laser cyclic vector drive or dc."""
from fractions import Fraction as F
from pathlib import Path
import json,math
O=Path('results'); U=12; g=F('.01'); n=g*g; s=10**12
def sqlo(x):return F(math.isqrt(x.numerator*s*s//x.denominator),s)
def sqhi(x):return sqlo(x)+F(1,s)
d=(sqlo(F(U*U+16))-U)/4;m0=d/3
C2=2304+64*U+128*g*sqhi(4*n+2)
rows=[]
for tau in map(F,['.0025','.005','.01','.02','.4']):
    X=tau*tau*C2/m0
    # e^-X >= (1-X/N)^N when X<N; exact positive rational example at small widths.
    N=32; lo=3*tau*tau*m0*(1-X/N)**N if X<N else None
    rows.append(dict(tau=float(tau),exponent_upper=float(X),log10_analytic_lower_approx=math.log10(math.pi*float(tau*tau*m0))-float(X)/math.log(10),rational_lower=None if lo is None else str(lo),rational_lower_float=None if lo is None else float(lo)))
assert m0>F('.05409')
# Refine full instantaneous impulse contact from independently replayed endpoint states.
z=json.loads((O/'r16_cube_contact.json').read_text()); old=json.loads((O/'r9_ground.json').read_text());
p=F('.000599');a=F('.028285');b=F('.04');T=F(2);init=F('.00007034');assert p>old['initial_one_phonon_norm_bound'] and init>old['ground_state_distance_bound'] and a*a>F('.0008')
q=b*(p*T+a*T*T/2);r=b*b*(p*T*T/2+a*T**3/6);obs=8*r+4*q*q
# O=K/V has norm <=4. Initial error <=8 init per arm. Projected endpoint error uses existing R9 model.
ep=F('.00005360');e0=F('.000001452');assert ep>z['pump']['state_error_upper'] and e0>z['no_pump']['state_error_upper']
E=2*obs+16*init+4*((2+ep)*ep+(2+e0)*e0)+F('0.0000002')
center=F(str(z['pump']['K_center']))-F(str(z['no_pump']['K_center']));lo,hi=center-E,center+E
assert hi<F('-.06') and lo>F('-.07')
out=dict(scope='open-box ground weak work for noncyclic Gaussian electric field; actual gated Gaussian finite twisted cube instantaneous contact only; no bulk dc',m0_lower=float(m0),C2_upper=float(C2),weak_work_examples=rows,contact_cutoff_each=float(obs),contact_difference_lower=float(lo),contact_difference_upper=float(hi),exact_contact_interval=[str(lo),str(hi)],error_upper=float(E),all_assertions_passed=True)
(O/'r16_response.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='weak_work_examples'});print([(x['tau'],x['rational_lower_float'],x['log10_analytic_lower_approx']) for x in rows])
