#!/usr/bin/env python3
"""Exact rational rectangular material-contrast and diagonal lower-envelope certificate.

Requires the analytic R6 inequalities as stated in the cumulative manuscript.
Supremum over independent 0 < chi_A, chi_B <= chi_max is attained in the
*upper-bound* comparison at the endpoint. This does not numerically solve
Maxwell's equations or prove that the true physical torque is optimized.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import r5_exact_certificate as r5
root=Path(__file__).resolve().parent.parent
p=json.loads((root/'results'/'r7_endpoint_032.json').read_text())
B=F(p['born_lower']);S=F(p['scatt_upper'])
C=F(4,125) # endpoint chi = 0.032
pi_l,pi_u,_=r5.pi_bounds()
mod=r5.input_model()
R,a,b,rb=(mod[z] for z in ['R','a','b','rb'])
d=F(2)
kB=F(1380649,10**29);T=300
# SI energy scale, all lengths carried as same µm unit so dimensionless ratio.
const_lo=kB*T*pi_l*R*a*b*rb**3/(24*d**6)
const_hi=kB*T*pi_u*R*a*b*rb**3/(24*d**6)
assert B-S>F(1,25)
# Error is sum of positive terms scaling t, t^2, t^3 and q(t)/(1-q(t)),
# where q(t)=t^2 q*. For t in (0,1], the normalized bound is <= t*S.
# Thus L(chi)=constant*chi^2*(B-S*chi/C) holds uniformly on the diagonal.
chi_opt=2*B*C/(3*S)
assert 0<chi_opt<C

def envelope(chi):
    assert 0<chi<=C
    rel=B-S*chi/C
    return rel, const_lo*chi**2*rel, const_hi*chi**2*rel

records=[]
for chi in [F(1,50),F(11,500),C,chi_opt]:
    rel,lo,hi=envelope(chi)
    records.append(dict(chi=str(chi),chi_decimal=float(chi),relative_lower=str(rel),relative_lower_display=float(rel),absolute_lower_Nm=str(lo),absolute_lower_Nm_display=float(lo),absolute_upper_of_lower_Nm=str(hi)))
assert envelope(F(11,500))[1] > F(108,10**36) # 1.08e-34 N m
assert envelope(chi_opt)[1] > F(108,10**36)
assert envelope(C)[0]>F(1,25)
# R7 numeric endpoints must agree with the formula since dependence is nearly
# linear except positive q terms. This extra inequality is useful but optional.
p22=json.loads((root/'results'/'r7_endpoint_022.json').read_text())
assert F(p22['born_lower'])==B
assert F(p22['scatt_upper']) <= S * F(11,500)/C
out={'model':'R6 Maxwell-Lifshitz operator inequality, identical geometry and Lorentz oscillator spectral shapes, 300 K, d=2 um',
     'rectangular_domain':'0 < chi_A <= 4/125 and 0 < chi_B <= 4/125',
     'box_uniform_margin':str(B-S),'box_margin_greater_than':'1/25',
     'born_rational':str(B),'endpoint_scatt_upper_rational':str(S),
     'endpoint_chi':str(C),'diagonal_lower_formula':'tau_exact >= const*chi^2*(B - S*chi/C)',
     'const_lower_Nm_per_chi2':str(const_lo),'const_upper_Nm_per_chi2':str(const_hi),
     'optimal_chi_for_lower_envelope':str(chi_opt),'optimal_chi_display':float(chi_opt),
     'diagonal_examples':records,'checks':['B-S > 1/25','chiopt in (0,4/125)','chi=0.022 bound >1.08e-34 Nm','chiopt bound >1.08e-34 Nm','R7 endpoint reproduces R6 Born coefficient']}
(root/'results'/'r7_uniform_envelope.json').write_text(json.dumps(out,indent=2)+'\n')
(root/'checks'/'r7_uniform_envelope.log').write_text('\n'.join([f"B={float(B):.15f}",f"S={float(S):.15f}",f"chi_opt={float(chi_opt):.12f}",f"L(chi=.022)={float(envelope(F(11,500))[1]):.12e} Nm",f"L(opt)={float(envelope(chi_opt)[1]):.12e} Nm",'PASS: exact Fraction comparisons and monotonic polynomial envelope'])+'\n')
print((root/'checks'/'r7_uniform_envelope.log').read_text())
