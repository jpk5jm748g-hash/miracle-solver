"""V8 exact rational global finite-bias certificate and inherited V7 reexecution.
The numerical inverse in V7 is only a candidate; its residual is exact.
No sampling of the gate polytope is used.
"""
from fractions import Fraction as F
from pathlib import Path
import json, runpy
P=Path(__file__).parent
# V7 recomputes the rational weight enclosures, equilibrium slopes and bias point.
d=runpy.run_path(str(P/'verify_v7_device.py'))
bb=d['bb']; c=d['c0']; weights=d['weights']
assert all(x.absmax()<F(1,10) for x in bb[2:])
assert c.h < -F(2262,10**8)
wmin=min(min(abs(w.l),abs(w.h)) for w in weights)
assert wmin>F(88,100000)
r=F(1,250); t=F(1,10**6); e=F(9,4)*r; dG=e/(1-e)
B=8*F(3,5)*dG+12*dG*dG
J=2*B+F(3,2)*8*3*r/(1-e)**2*(F(3,5)+3*dG)
q=2*J; center=2*B
assert q<F(363,1000) and center<(1-q)/4
# Cauchy bounds for normalized even voltage and single simplex transfer derivative.
err=t*t/r**3/(1-(t/r)**2)
assert err<F(1563,10**8)
assert err < F(2,5)*wmin
assert err < -2*c.h
opt=d['optabs']
lo=opt.l-err/2; hi=opt.h+err/2
assert lo>F('0.33153059') and hi<F('0.33154623')
result={'radius':str(r),'t_max':str(t),'complex_matrix_perturbation':str(e),'contraction_upper':str(q),'center_displacement_upper':str(center),'min_weight_lower':str(wmin),'equilibrium_slope_intervals':[x.out() for x in bb],'quadratic_offset':c.out(),'uniform_derivative_remainder_upper':str(err),'uniform_value_remainder_upper':str(err/2),'optimal_normalized_even_abs_interval':[str(lo),str(hi)],'decimal_interval':[float(lo),float(hi)],'site_gate':d['site_gate']}
(P/'certificate_v8.json').write_text(json.dumps(result,indent=2)+'\n')
print('V8 PASS: all simplex directions and all nonzero |t|<=1e-6')
print('complex contraction',float(q),'derivative error',float(err),'minimum signed transfer margin',float(F(2,5)*wmin))
print('global absolute even voltage / t^2',float(lo),float(hi))
