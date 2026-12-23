#!/usr/bin/env python3
"""R12 continuum electron-momentum quadrature guarantee for the three-band R07/R09
noninteracting Lindhard response at fixed chemical potential, T>0.
The theorem is a conservative analytic uniform-in-real-q trapezoidal bound,
not an observed numerical convergence rate or an eigenvalue certificate.
"""
import json,math
import numpy as np
from scipy.special import expit
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
REF=json.loads((ROOT/'results/r09_static_screen.json').read_text())
t=.8;B=3;KT=300*8.617333262145e-5;mu=REF['mu_eV'];nu=2*math.pi*KT
alpha=math.asinh(math.pi*KT/(12*t))
Cstatic=6*B/KT;Cdyn=4*Cstatic

def bound(N,C):
 z=math.exp(-alpha*N)
 return C*z/(1-z)

def n_required(tolerance,C):
 return math.ceil(math.log1p(C/tolerance)/alpha)

def sample(N,q=math.pi/8):
 k=2*math.pi*np.arange(N)/N
 cx=np.cos(k);cy=np.cos(k+q)
 e=-2*t*(cx[:,None,None]+cx[None,:,None]+cx[None,None,:])-mu
 ep=-2*t*(cx[:,None,None]+cy[None,:,None]+cx[None,None,:])-mu
 de=ep-e
 f=expit(-e/KT);fp=expit(-ep/KT)
 # exact divided difference, with symmetric removable limit
 dd=np.divide(f-fp,de,out=np.zeros_like(de),where=abs(de)>1e-9)
 ff=expit(-(ep+e)/(2*KT));dd=np.where(abs(de)<=1e-9,ff*(1-ff)/KT,dd)
 chi=float(2*B*np.mean(dd))
 delta=float(2*B*np.mean(dd*nu**2/(de*de+nu**2)))
 return {'N':N,'chi_static':chi,'dynamic_correction':delta,
         'analytic_chi_error_bound':bound(N,Cstatic),
         'analytic_dynamic_error_bound':bound(N,Cdyn)}

out={'band_eV':t,'temperature_K':300,'kBT_eV':KT,'chemical_potential_fixed_eV':mu,
     'strip_width_rad':alpha,'gaussian_momentum_q_theta': [0,math.pi/8,0],
     'static_prefactor_eV_inv':Cstatic,'dynamic_prefactor_eV_inv':Cdyn,
     'N_guaranteed_for_static_abs_error':{str(e):n_required(e,Cstatic) for e in [.1,.01,.001,.0001]},
     'N_guaranteed_for_dynamic_abs_error':{str(e):n_required(e,Cdyn) for e in [.1,.01,.001,.0001]},
     'finite_N': [sample(n) for n in (32,48,64,96,128)],
     'statement':'Both bounds are uniform for all REAL q in transformed momentum torus at fixed mu, using an independent electron k cubature with N nodes per transformed dimension. The bounds are analytically rigorous but conservative, and the displayed quadrature values are floating-point. A self-consistent chemical potential and outer q quadrature require additional validation.'}
(ROOT/'results/r12_continuum_certificate.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
