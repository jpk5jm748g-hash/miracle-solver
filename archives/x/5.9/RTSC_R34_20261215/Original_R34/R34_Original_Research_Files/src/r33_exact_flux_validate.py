#!/usr/bin/env python3
"""R33 independent analytic-minimax + quadrature tests. Writes macros and test JSON."""
from pathlib import Path
import json,math
import numpy as np
from scipy.optimize import minimize_scalar,brentq
from scipy.integrate import quad
from scipy.constants import Boltzmann,electron_volt
ROOT=Path(__file__).resolve().parent.parent

def amplitude(a,b,c,x):
 dplus=abs(x-round(x)); dminus=abs(x-.5-round(x-.5))
 return max(a*math.exp(-c*dplus*dplus),b*math.exp(-c*dminus*dminus))

def analytic_min(a,b,c):
 x=max(0.,min(.5,.25+math.log(a/b)/c))
 return x,max(a*math.exp(-c*x*x),b*math.exp(-c*(.5-x)**2))

rng=np.random.default_rng(33132026)
max_err=0
for _ in range(500):
 a,b=np.exp(rng.uniform(-2.5,2.5,2)); c=float(np.exp(rng.uniform(-5.,1.5)))
 x,lo=analytic_min(a,b,c)
 num=minimize_scalar(lambda xx:amplitude(a,b,c,xx),bounds=(0,.5),method='bounded',options={'xatol':1e-14})
 extrem=min(amplitude(a,b,c,0),amplitude(a,b,c,.5),num.fun)
 # Scalar minimization is approximate near a sharp corner; supplement it with
 # independent signed-root bracketing of the two monotone branches.
 def branch_gap(xx):return a*math.exp(-c*xx*xx)-b*math.exp(-c*(.5-xx)**2)
 if branch_gap(0)*branch_gap(.5)<0:
  x_numeric=brentq(branch_gap,0,.5,xtol=1e-14)
 elif branch_gap(0)<=0:
  x_numeric=0
 else:
  x_numeric=.5
 root_value=amplitude(a,b,c,x_numeric)
 err=abs(root_value-lo)/max(1.,lo)
 assert err<2e-13,(a,b,c,x,lo,root_value,err)
 assert abs(extrem-lo)/max(1.,lo)<1e-6,(a,b,c,lo,extrem)
 max_err=max(err,max_err)
 for phi in rng.uniform(-5,5,5):
  aa=amplitude(a,b,c,float(phi))
  assert aa>=lo-2e-13*max(1.,lo)
  assert aa<=max(a,b)+2e-13

a=max(2.5-.12,2.5*math.exp(-.25*.25/2))
b=max(2.51-.12,2.51*math.exp(-.25*.25/2))
rho=.2;c=rho*rho/2;Ec=.025*electron_volt
x,Am=analytic_min(a,b,c)
Astar=max(a,b)
def chi(T):
 y=Ec/(2*Boltzmann*T)
 return quad(lambda u:math.tanh(u)/u if u else 1,0,y,epsabs=1e-12)[0]
def Tof(A):return brentq(lambda T:A*chi(T)-1,1e-6,1e5,xtol=1e-11)
Ts=Tof(Astar);Tm=Tof(Am)
tanh=math.tanh(Ec/(2*Boltzmann*Ts))
old=(math.exp(rho*rho/8)-1)/(Astar*tanh)
new=(Astar/Am-1)/(Astar*tanh)
actual=math.log(Ts/Tm)
assert actual<=new<=old
assert abs(amplitude(a,b,c,x)-Am)<1e-12
for phi in np.linspace(-2,2,91):
 assert Tm-1e-9<=Tof(amplitude(a,b,c,float(phi)))<=Ts+1e-9
# balanced quarters exact
for r in [.001,.1,1.0,2.]:
 u=2.76; y,L=analytic_min(u,u,.5*r*r)
 assert abs(y-.25)<1e-13
 assert abs(L/u-math.exp(-r*r/32))<2e-14
num={
 'random_minimax_cases':500,'max_normalized_optimization_difference':max_err,
 'sigma':.25,'rho':rho,'Ec_eV':.025,'Aplus':a,'Aminus':b,'Astar':Astar,
 'flux_minimizer':x,'Amin':Am,'Tstar_K':Ts,'Tmin_K':Tm,
 'old_R32_bound':old,'new_R33_bound':new,'actual_log_loss':actual,
 'new_vs_old_bound_fraction':new/old,
 'physical_300K_material_proof':False,
}
(ROOT/'results/R33_EXACT_FLUX_MINIMAX.json').write_text(json.dumps(num,indent=2)+'\n')
macros={
 'RThirtyThreeXstar':f'{x:.9f}',
 'RThirtyThreeAmin':f'{Am:.9f}',
 'RThirtyThreeTmin':f'{Tm:.6f}',
 'RThirtyThreeOldBound':f'{old:.9f}',
 'RThirtyThreeNewBound':f'{new:.9f}',
 'RThirtyThreeActualDrop':f'{actual:.9f}',
}
(ROOT/'src/r33_numbers.tex').write_text(''.join(f'\\newcommand{{\\{k}}}{{{v}}}\n' for k,v in macros.items()))
print(json.dumps(num,indent=2))
