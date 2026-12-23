"""Universal triplet-origin upper bound and illustrative independent two-level checks.
No measured cage loss or mixing rate is asserted. Dimensionless model, not process settings.
"""
from pathlib import Path
from fractions import Fraction as F
import json,math,sys
import numpy as np
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parents[1]
def cap(r):return 2*(1+math.exp(-r*math.pi/2))/(r*r+4)
rows=[dict(c_over_epsilon=r,upper=cap(r)) for r in [0,1e-6,1e-5,1e-4,1e-3,.01,.1,1,10]]
# monotonicity follows directly from the nonnegative integral over [0,pi/2].
thresholds=[]
for delta in [1e-2,1e-3,1e-4,1e-6]:
 l,u=0.,1.
 for _ in range(60):
  m=(l+u)/2
  if cap(m)>1-delta:l=m
  else:u=m
 thresholds.append(dict(target=1-delta,c_over_epsilon_approx=(l+u)/2))
# Two-level unitary rotation for an arbitrary piecewise target rate. No competing spin jump.
# x=real triplet amplitude, y=-imag singlet amplitude; dot x=-y-c*x/2; dot y=x-(k+c)*y/2.
# Integrate target and uniform competing product probabilities and norm ledger.
checks=[]
for c in [.001,.01,.1,1.]:
 for k in [.1,1.,10.,100.]:
  def fun(t,v):
   x,y,Y,L=v
   return [-y-c*x/2,x-(k+c)*y/2,k*y*y,c*(x*x+y*y)]
  sol=solve_ivp(fun,[0,30],[1.,0.,0.,0.],rtol=2e-10,atol=2e-12,method='DOP853')
  assert sol.success
  x,y,Y,L=sol.y
  err=float(np.max(np.abs(x*x+y*y+Y+L-1)))
  assert err<1e-7 and Y[-1]<=cap(c)+1e-8
  checks.append(dict(c=c,k=k,T=30,final_yield=float(Y[-1]),upper=cap(c),ledger_error=err))
# NIST neutral molecular masses (g/mol), rounded values as listed. Exactly sum in this decimal convention.
ma,mb,mc=F('142.2386'),F('86.1323'),F('56.1063');assert ma==mb+mc
out=dict(scope='Pathwise bounded spin mixing; uniform competing hazard; target-only singlet sink; initial triplet; no spin-changing dissipation. Numerical samples are illustrative.',dimensionless_upper_rows=rows,approximate_thresholds=thresholds,independent_two_level_cases=checks,max_ledger_error=max(v['ledger_error'] for v in checks),atom_economy_target_exact=str(mb/ma),atom_economy_target=float(mb/ma),coproduct_mass_fraction=float(mc/ma),mass_data_g_mol={'ketone':float(ma),'aldehyde':float(mb),'isobutene':float(mc)},python=sys.version)
(root/'results/loss_speed_v15.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='independent_two_level_cases'},indent=2))
