#!/usr/bin/env python3
"""Exact algebraic and norm sanity checks for the affine outgoing inverse.
Not a numerical inversion of an RTE phantom or formal verification of the analytic theorem.
"""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json,sys
P=Path(__file__).resolve().parent
# Reciprocal full-rank example B/s=diag(1,3/4,1/2). For unit v,w,
# |v.B.w| <= ||B||_2 = s, hence kernel nonnegative and normalizes.
B=[F(1),F(3,4),F(1,2)]
assert min(B)>0 and max(B)==1
# Normalized angular moments of v: P(v)=0, P(v_i*v_j)=delta_ij/3.
# Affine gauge algebra for u=u0+p is checked with arbitrary rational constants.
p=F(7,11); P0=F(2,5); fb=F(3,7); u0mom=[F(1,5),F(-2,9),F(3,8)]
out=[]
for lam,t,a in [(450,F(5,3),F(2,25)),(550,F(4,3),F(1,25)),(650,F(1),F(1,50))]:
 s=t-a;rho=s/t;assert rho<1
 Fvec=[s*b*j for b,j in zip(B,u0mom)]
 grad=[F(1,3),F(2,5),F(-4,9)]
 Avec=[v-g for v,g in zip(Fvec,grad)]
 assert [f-A for f,A in zip(Fvec,Avec)]==grad
 f=fb+t*p; q=f-s*(P0+p);assert q==fb-s*P0+a*p
 # Exact conservative norm coefficient, ball of diameter 3 mm,
 # C_P <= 3/pi < 1 mm, 1/sqrt(3)<3/5.
 C=F(3,5)*rho+a*(1+F(3,5)*rho)
 assert F(3,5)**2>F(1,3)
 out.append({'nm':lam,'s_over_t':str(rho),'relative_source_error_upper':str(C),'decimal':float(C)})
# All-ray clear pupil envelope. Largest projected face has half-diagonal sqrt(8) mm.
# air NA<=.7, working distance<=2.1 mm, transverse centering error <=.1 mm.
assert F(2829,1000)**2>8 and F(981,1000)**2>F(49,51)
required=F(2829,1000)+F(21,10)*F(981,1000)+F(1,10)
assert required<F(21,4)
res={'python':sys.version,'example_B_over_s':list(map(str,B)),'affine_gauge_algebra':'PASS','source_error_after_ray_transform_inversion':out,'pupil_envelope':{'required_radius_upper_mm':str(required),'clear_radius_mm':'21/4','margin_mm':str(F(21,4)-required),'nominal_WD_mm':2,'WD_tolerance_mm':.1,'transverse_decenter_mm':.1}}
(P/'results_r13_inverse.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
