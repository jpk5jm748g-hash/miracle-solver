#!/usr/bin/env python3
"""Exact harmonic scattering and passive bandpass examples; ordinary numerical quadrature.
No ab-initio material data, external solver, or claim of full Maxwell geometry.
"""
import json, sys, platform
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq
from scipy.special import comb
from scipy.constants import h,hbar,k,e
import scipy, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
# Two continuum reservoirs: diagonal 3, hopping -1, coupling 0.8.
omega0=1e14; c=.8; diag=3.; g=.35; v=.6
K=np.array([[3,g,v],[g,3,v],[v,v,3]],float)
def surface(z):
    t=z-3
    return (t-1j*np.sqrt(max(0.,4-t*t)))/2

def tau(x,mode='both'):
    # x=omega/omega0; all entries of K and lead couplings in omega0^2 units
    z=x*x; sig=c*c*surface(z); gam=-2*sig.imag
    k0=K.copy()
    if mode=='direct':k0[0,2]=k0[2,0]=k0[1,2]=k0[2,1]=0
    if mode=='mediated':k0[0,1]=k0[1,0]=0
    if mode=='direct':G=np.linalg.inv(z*np.eye(2)-k0[:2,:2]-np.diag([sig,sig]))
    else:G=np.linalg.inv(z*np.eye(3)-k0-np.diag([sig,sig,0]))
    return gam*gam*abs(G[1,0])**2

def current(mode):
    def f(x):
        E=hbar*omega0*x
        return omega0/(2*np.pi)*E*(1/np.expm1(E/(k*400))-1/np.expm1(E/(k*300)))*tau(x,mode)
    val,err=quad(f,1,np.sqrt(5),epsabs=1e-18,epsrel=1e-10,points=[np.sqrt(3),np.sqrt(3-v*v/g)],limit=400)
    return {'W_per_channel':val,'quad_estimated_error_W':err}
# Causal two-port comparison: tau(E)=1/(1+((E^2-E0^2)/(b E))^(2N))/scaled by rho.
# For N=1, tau=rho*b^2*E^2/((E^2-E0^2)^2+b^2 E^2). Exactly rational spectral factor.
# Global log budget over E>0: integral -ln(1-tau) = pi*b*(1-sqrt(1-rho)).
# Choose b from this identity. The energy band defines the useful spectral objective only.
B=.8; lo=.30; hi=.35; width=hi-lo; E0=.325; Th=1000; Tc=300; Kc=1e7
k_ev=k/e; norm=e*e*Kc**2/(2*np.pi*h)*width
xg,wg=np.polynomial.legendre.leggauss(512); E=lo+width*(xg+1)/2; W=wg/2
nh=1/np.expm1(E/(k_ev*Th))
def resp(E,rho):
    b=B*width/(np.pi*(1-np.sqrt(1-rho)))
    return rho*(b*E)**2/((E*E-E0*E0)**2+(b*E)**2)
def eval_power(mu,rho):
    spec=resp(E,rho); j=nh-1/np.expm1((E-mu)/(k_ev*Tc)); R=1e-6*np.expm1(mu/(k_ev*Tc))
    P=norm*mu*(np.dot(W,j*spec)-R)-500
    Q=norm*np.dot(W,E*j*spec)+1e4
    return P,Q
# Restrict voltage to all-forward region, sufficient for the constructed feasible comparator.
def opt_mu(rho):
    r=minimize_scalar(lambda m:-eval_power(m,rho)[0],bounds=(0,.21),method='bounded',options={'xatol':1e-14})
    return r.x,-r.fun
r=minimize_scalar(lambda r:-opt_mu(r)[1],bounds=(.01,.999),method='bounded',options={'xatol':1e-12})
rho=r.x; mu,P=opt_mu(rho); _,Q=eval_power(mu,rho); b=B*width/(np.pi*(1-np.sqrt(1-rho)))
# independent log-budget quadrature and scattering check at representative frequencies
budget=quad(lambda E:-np.log1p(-resp(E,rho)),0,np.inf,epsabs=1e-10,points=None,limit=500)[0]/width
s=1j*np.linspace(0,2,2001); d=s*s+b*s+E0**2; aa=s*s+b*np.sqrt(1-rho)*s+E0**2; bb=np.sqrt(rho)*b*s
# b(-s)=-b(s); S symmetric: [a,b;b,a(-s)]/d.
maxdef=0.
for a,t,den,ss in zip(aa,bb,d,s):
    S=np.array([[a,t],[t,ss*ss-b*np.sqrt(1-rho)*ss+E0**2]])/den
    maxdef=max(maxdef,np.linalg.norm(S.conj().T@S-np.eye(2),2))
xx=np.linspace(1+1e-8,np.sqrt(5)-1e-8,1800); tauc=np.array([tau(x) for x in xx]); direct=np.array([tau(x,'direct') for x in xx]); mediated=np.array([tau(x,'mediated') for x in xx]); xzero=np.sqrt(3-v*v/g)
assert max(tauc)<=1+1e-12 and tau(xzero)<1e-25 and maxdef<1e-12
results={'scope':'exact harmonic scattering model and rational passive two-port; numerical integrations/optimization are not interval certificates','environment':{'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform()},'harmonic':{'zero_omega_over_omega0':xzero,'tau_at_zero':tau(xzero),'direct_at_zero':tau(xzero,'direct'),'mediated_at_zero':tau(xzero,'mediated'),'sampled_max_transmission':float(max(tauc)),'currents':{m:current(m) for m in ['both','direct','mediated']}},'filter':{'rho':rho,'b_eV':b,'center_eV':E0,'mu_eV':mu,'power_W_m2':P,'heat_W_m2':Q,'efficiency':P/Q,'log_budget_numeric':budget,'log_budget_exact':B,'ratio_to_V4_relaxed_upper':P/57425,'sampled_unitarity_defect':maxdef}}
(ROOT/'v5_results.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
fig,ax=plt.subplots(figsize=(7,3.5)); ax.plot(xx,tauc,label='Coherent combined');ax.plot(xx,direct,'--',label='Direct only');ax.plot(xx,mediated,':',label='Mediated only');ax.axvline(xzero,color='0.45',ls='--',lw=.8);ax.set(xlabel=r'$\omega/\omega_0$',ylabel='Transmission',ylim=(-.03,1.05));ax.legend(frameon=False,ncol=3,fontsize=8);fig.tight_layout();fig.savefig(ROOT/'coherent_v5.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.5));ee=np.linspace(.15,.50,1200);ax.plot(ee,resp(ee,rho));ax.axvspan(lo,hi,alpha=.12,label='Useful band');ax.set(xlabel='Energy (eV)',ylabel='Transmission',ylim=(0,1));ax.legend(frameon=False);fig.tight_layout();fig.savefig(ROOT/'filter_v5.png',dpi=180);plt.close(fig)
