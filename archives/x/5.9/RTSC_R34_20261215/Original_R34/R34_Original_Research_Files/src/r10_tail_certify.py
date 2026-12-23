#!/usr/bin/env python3
"""R10 mathematical tail/cross frequency inequalities and conservative PF-Schur spatial bound.
Numerical input finite-block spectral maximum is NOT certified by Ritz residual alone.
"""
from pathlib import Path
import math,json
B=Path(__file__).resolve().parent.parent;R=B/'results'
rows=json.loads((R/'r10_frequency_convergence.json').read_text())
r=.112/(2*math.pi*300*8.617333262145e-5)
A=math.pi*r/math.tanh(math.pi*r)
out=[]
for v in rows:
 S=v['Z0_max']-1  # exact Collatz-Wielandt bound ||sqrt w lambda H sqrt w|| <= sup lambda H*w
 f=S/v['spatial_positive_operator_norm'];t=v['tail_upper']*f;c=v['cross_upper']*f
 rho=v['eigenvalue'];margin=(1-rho)*(1-t)-c*c
 d={'N':v['N'],'M':v['M'],'S_schur_upper_numeric':S,'S_ritz':v['spatial_positive_operator_norm'],
 'tail_upper_using_S_schur':t,'cross_upper_using_S_schur':c,'finite_Ritz_max':rho,
 'conditional_Schur_margin':margin,'Ritz_residual':v['ritz_residual'],
 'interpretation':'The infinite-frequency tail and cross bounds are theorem-level for the discretized model. The positive margin only implies an infinite-frequency subcritical theorem if an independently verified upper enclosure of the FINITE frequency largest eigenvalue is supplied. Ritz residual alone is not such an enclosure.'}
 out.append(d)
 print(d['N'],d['M'],'rho',round(rho,9),'S-upper',round(S,7),'tail',round(t,7),'cross',round(c,7),'margin',round(margin,7))
(R/'r10_tail_bounds.json').write_text(json.dumps({'bosonic_ratio':r,'full_a_frequency_sum':A,'rows':out},indent=2))
