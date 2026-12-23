#!/usr/bin/env python3
"""Independent numeric regression of an exact reduced-model flux-onset bound."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.constants import Boltzmann, electron_volt
from pathlib import Path
sigma=.25;rho=.2; E_c=.025*electron_volt
Aplus=max(2.50-.12,2.50*np.exp(-sigma*sigma/2)); Aminus=max(2.51-.12,2.51*np.exp(-sigma*sigma/2))
Astar=max(Aplus,Aminus)
def susceptibility(T):
    y=E_c/(2*Boltzmann*T)
    return quad(lambda t: 1 if abs(t)<1.e-14 else np.tanh(t)/t,0,y,epsabs=1e-12,epsrel=1e-12)[0]
def d(phi,shift):
    return abs(phi-shift-round(phi-shift))
def Aflux(phi):
    return max(Aplus*np.exp(-.5*rho*rho*d(phi,0)**2),Aminus*np.exp(-.5*rho*rho*d(phi,.5)**2))
def tc(A):
    return brentq(lambda T:A*susceptibility(T)-1,1e-4,100000,xtol=1e-9)
Tmax=tc(Astar); Tmin_bound=tc(Astar*np.exp(-rho*rho/8))
rows=[]
for phi in np.linspace(0,1,21):
    A=Aflux(phi);T=tc(A)
    integ=quad(lambda x:np.tanh(E_c/(2*Boltzmann*np.exp(x))),np.log(T),np.log(Tmax),epsabs=1e-12)[0]
    rows.append(dict(flux=float(phi),A=float(A),Tc_K=float(T),integral=float(integ),chi_increment=float(1/A-1/Astar)))
    assert Tmin_bound -1e-6 <=T <=Tmax+1e-6
    assert abs(integ-(1/A-1/Astar))<1e-9
bound_log=(np.exp(rho*rho/8)-1)/(Astar*np.tanh(E_c/(2*Boltzmann*Tmax)))
assert np.log(Tmax/min(row['Tc_K'] for row in rows))<=bound_log+1e-11
out=dict(Ec_eV=.025,rho=rho,Aplus=float(Aplus),Aminus=float(Aminus),Astar=float(Astar),Tmax_K=Tmax,Tmin_global_lower_K=Tmin_bound,log_ratio_upper=bound_log,rows=rows)
p=Path(__file__).parent.parent/'results/R32_TRANSITION_BOUNDS.json';p.write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
