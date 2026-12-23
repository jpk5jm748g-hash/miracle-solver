"""Reproduce the numerical nominal trajectory check and sampled SPICE input.
This numerical check is independent of the exact trajectory and stochastic proof.
"""
import json
from pathlib import Path
from scipy.integrate import solve_ivp
import numpy as np
from scipy.constants import h,e
ROOT=Path(__file__).resolve().parents[1]
S=.5; beta=.5; Ic=1e-4; R=.5; a=h/(4*np.pi*e); tau=a/(Ic*R); C=beta*a/(Ic*R**2)
def phi(s):return 2*np.pi*(3*(s/S)**2-2*(s/S)**3)
def v(s):return 2*np.pi*(6*s/S**2-6*s*s/S**3)
def acc(s):return 2*np.pi*(6/S**2-12*s/S**3)
def curr(s):return beta*acc(s)+v(s)+np.sin(phi(s))
def f(s,z):
 p,w,Q,W=z; i=curr(s);return [w,(i-w-np.sin(p))/beta,w*w,i*w]
sol=solve_ivp(f,(0,S),[0,0,0,0],method='DOP853',rtol=1e-12,atol=1e-13,max_step=.005,dense_output=True);assert sol.success
t=np.linspace(0,S,1001);p,w,Q,W=sol.sol(t);H=.25*w*w+1-np.cos(p);err=np.max(np.abs(p-phi(t)));res=np.max(np.abs(W-Q-H));assert err<1e-10 and res<1e-9
out={'phase_max_abs_error':float(err),'energy_max_dimensionless_residual':float(res),'deterministic_heat_J':float(Q[-1]*a*Ic),'note':'Numerical check only; analytic shaped solution and rigorous stochastic certificate independent.'};(ROOT/'data/shaped_ode_check.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
lines=['* R02 shaped single-junction source; sampled PWL approximation, deterministic only.',f'.param ALPHA={a:.17g} IC={Ic:.17g} RSH={R:.17g} CJ={C:.17g}','Bphase 0 phase I=V(a)/{ALPHA}','Cphase phase 0 1 IC=0','Bsuper a 0 I={IC}*sin(V(phase))','Rsh a 0 {RSH}','Cj a 0 {CJ} IC=0','Idrive 0 a PWL(']
for s in np.linspace(0,S,501):lines.append(f'+ {s*tau:.17g} {Ic*curr(s):.17g}')
lines.extend([f'+ {S*tau+1e-16:.17g} 0 {63.5*tau:.17g} 0)',f'.tran {tau/500:.17g} {63.5*tau:.17g} 0 {tau/500:.17g} UIC','.control','run','wrdata shaped_ngspice.dat time v(a) v(phase)','quit','.endc','.end']);(ROOT/'code/shaped_jj.cir').write_text('\n'.join(lines)+'\n')
