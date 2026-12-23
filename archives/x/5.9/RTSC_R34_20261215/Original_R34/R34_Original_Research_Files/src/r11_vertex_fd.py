#!/usr/bin/env python3
"""Finite-difference check of the R09 dynamically screened propagator derivative.
This is a screening feedback sensitivity, NOT the many-body electromagnetic vertex.
"""
import json,math
from pathlib import Path
R=Path(__file__).resolve().parent.parent/'results'
data=json.loads((R/'r11_moment_vertex.json').read_text())
nu=data['bosonic_nu1_eV'];A=.112**2+nu**2
h=1e-5;out=[]
for row in data['finite_q']:
 ratio=row['screened_to_Einstein_exact_grid'];p=row['delta_chi_lindhard']
 # parameter s rescales the density response, not the electron band itself
 c=A*(1/ratio-1)/p
 def logD(s):return -math.log(A+c*s*p)
 num=(logD(1+h)-logD(1-h))/(math.log(1+h)-math.log(1-h))
 exact=-(1-ratio)
 assert abs(num-exact)<5e-11,(num,exact)
 out.append({'q_theta_grid':row['q_grid_theta'],'analytic_dlogD_dlogP':exact,'finite_diff':num,'absolute_difference':abs(num-exact)})
print('sensitivity tested',len(out),'max_abs_difference',max(z['absolute_difference'] for z in out))
(R/'r11_vertex_feedback_check.json').write_text(json.dumps({'finite_difference_relative_step':h,'data':out,'explanation':'Only the exact derivative of the static-screening denominator; not yet a gauge-covariant vertex solution.'},indent=2))
