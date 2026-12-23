#!/usr/bin/env python3
"""R09: exact integral representation for static three-band Lindhard function;
numerical exploration, not rigorous interval arithmetic on the continuum maximum.
"""
import json, math, time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import j0,expit
from scipy.optimize import brentq,differential_evolution,minimize
from scipy.integrate import quad
BASE=Path(__file__).resolve().parent.parent
OUT=BASE/'results'
T=300.0; kBT=8.617333262145e-5*T; B=3;hop=0.8;occ=3.84
sx=.4;sy=2.6;sz=2.6; Om=.112; lam=5.2
# Independent theta-coordinate quadrature, removing the 4*kx-aliasing of standard k grids.
def fermi_grid(N):
  a=2*np.pi*np.arange(N)/N-np.pi
  eps=-2*hop*(np.cos(a)[:,None,None]+np.cos(a)[None,:,None]+np.cos(a)[None,None,:])
  mu=brentq(lambda m:float(expit((m-eps)/kBT).mean()-occ/(2*B)),-5,5,xtol=1e-13)
  v=expit((mu-eps)/kBT);nf=float(B*(v*(1-v)/kBT).mean())
  return mu,nf
mesh_values=[dict(N=N,mu=fermi_grid(N)[0],N_F=fermi_grid(N)[1]) for N in (64,96,128,160,192,256)]
mu=mesh_values[-1]['mu'];NF=mesh_values[-1]['N_F']
def theta(q, width):
  return 1+2*sum(math.exp(-.5*width**2*n*n)*math.cos(n*q) for n in range(1, max(25,int(math.ceil(16/width)))))
def gauss(q):return theta(q[0],sx)*theta(q[1],sy)*theta(q[2],sz)
# Use a sine/cosine transform of the logistic pdf and three arcsine bands.
class StaticChi:
 def __init__(self, nt=36,ds=.20,smax=240.):
  tt,ww=leggauss(nt);self.t=(tt+1)/2;self.w=ww/2
  self.s=np.arange(0,smax+ds/2,ds)
  a=np.pi*kBT*self.s
  v=np.ones(len(a));v[1:]=a[1:]/np.sinh(a[1:])
  self.z=v*np.cos(mu*self.s)*ds
  self.z[0]*=.5;self.z[-1]*=.5
  self.a=self.t*(1-self.t)
 def __call__(self,q):
  q=np.array(q); phase=np.array([4,1,1])*q
  R=np.sqrt(np.maximum(0,1-4*self.a[:,None]*np.sin(phase[None,:]/2)**2))
  G=j0(2*hop*R[:,0,None]*self.s[None,:])*j0(2*hop*R[:,1,None]*self.s[None,:])*j0(2*hop*R[:,2,None]*self.s[None,:])
  return float(2*B/math.pi * self.w@(G@self.z))
chi_fast=StaticChi(36,.20,240)
chi_high=StaticChi(192,.10,360)
def bare(q,C=chi_fast):
  return Om*math.sqrt(1+lam/NF*C(q)*gauss(q))
# The normalized momentum-domain volume is (2pi)^3; symmetric y/z and x 4-period.
search=differential_evolution(lambda x:-bare(x),bounds=[(0,math.pi/4),(0,math.pi),(0,math.pi)],tol=3e-7,popsize=8,maxiter=18,polish=True,seed=20261011,workers=1)
qstar=search.x.tolist()
high_static=chi_high(qstar)
# Compare forward, R08 64-grid peak, and optimized q point using convergent Bessel integrals.
points={'forward':[0.,0.,0.],'old_sampled_peak':[0.,20*2*math.pi/64,0.],
        'antiferro_corner':[0.,math.pi,math.pi],'optimized_from_1d_integral':qstar}
result={}
for name,q in points.items():
 c=chi_high(q); H=gauss(q)
 result[name]={'q_rad':q,'chi_static_eV_inverse':c,'H':H,'Omega_b_eV':Om*math.sqrt(1+lam*c*H/NF),'chi_ratio_to_forward':c/(2*NF)}
# The strict continuum enclosure uses -f' <= (4 k_B T)^{-1} and H(q) <= H(0).
chi_bound=B/(2*kBT)
Hmax=gauss([0.,0.,0.]);Omega_bound=Om*math.sqrt(1+lam/NF*chi_bound*Hmax)
# Stronger uniform exact finite band upper bound: electronic band width maximum 4.8 eV, but not needed here.
res={'scope':'R09 exact susceptibility integral and exploratory 3D continuous optimizer; optimizer not a certified global maximum',
     'inputs':{'T':T,'kBT':kBT,'threebands':B,'hopping_eV':hop,'target_occupancy':occ,
               'lambda':lam,'Omega_eV':Om,'sigma':[sx,sy,sz]},
     'fermi_mesh':mesh_values,'mu_eV':mu,'NF_eV_inverse':NF,
     'basis_reduction':'kx map theta_x=4kx preserves Haar and avoids factor-four x grid aliasing',
     'static_bessel_integral':{'integrator_fast':{'nt':36,'ds':.20,'smax':240},
                               'integrator_check':{'nt':192,'ds':.10,'smax':360},
                               'formula':'chi=2B/pi integral_0^1 dt integral_0^infty ds [pi kBT s/sinh(pi kBT s)] cos(mu s) product_j J0(2 hop sqrt(1-4t(1-t)sin^2(nj qj/2))s)'},
     'points':result,'coarse_continuum_certified_upper_eV':Omega_bound,
     'optimization_success':bool(search.success),'opt_fun_initial_eV':-float(search.fun),
     'caveat':'Not a certified global q optimum and not a material stiffness.'}
OUT.mkdir(exist_ok=True)
(OUT/'r09_static_screen.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
