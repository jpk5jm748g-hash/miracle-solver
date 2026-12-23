"""Exact rational sufficient error budgets for a passive two-port; not a continuum FEM certificate."""
from fractions import Fraction as F
import json
from pathlib import Path
# For passive B, inverse(B+iI) norm <=1. At B0=[[0,-1],[-1,0]], inverse norm=1/sqrt(2).
# |r| <= sqrt(2)*eps; absorption <= 4*eps (conservative). Improved: ||p|| <= sqrt(2)/(1-eps/sqrt(2)).
# use rational sqrt(2) upper 99/70 and lower 140/99.
rows=[]
for target in [F(99,100),F(999,1000),F(9999,10000)]:
 # separate Hermitian detuning eps and dissipative norm d, total eps+d.
 # bound reflection 2*(eps+d)^2, absorption 4*d (since ||inverse||<=1).
 e=F(1,1000); d=(1-target-2*e*e)/4
 # instead allocate half loss to reflection, choose conservative rational e via search
 e=next(F(k,100000) for k in range(1,10000) if 4*F(k,100000)**2>=1-target)-F(1,100000)
 d=(1-target-2*e*e)/4
 assert d>=0 and 1-2*e*e-4*d==target
 rows.append(dict(target=str(target),total_normalized_error=str(e),dissipative_norm=str(d),stiffness_error_N_m=float(e*F('0.0017823460158173914')*10**7)))
out={'scope':__doc__,'rows':rows}
Path(__file__).resolve().parents[1].joinpath('results/r36_budget.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
