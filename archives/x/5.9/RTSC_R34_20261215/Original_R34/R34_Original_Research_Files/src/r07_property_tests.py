#!/usr/bin/env python3
"""Independent random smooth positive 3-torus Fermi weights with exact
kx pi/2 periodicity; verify the R07 weighted-Gaussian spectral identity
and its all-weight lower bound, along with continuum bare-cost inequalities.
"""
import numpy as np, math, json
from pathlib import Path
from numpy.random import default_rng
from scipy.optimize import brentq
from scipy.constants import Boltzmann, elementary_charge
ROOT=Path(__file__).resolve().parent.parent
A=json.loads((ROOT/'results/r07_results.json').read_text())
ref=A['input']; gg0=np.array(ref['gamma_R05']); E=np.array(ref['phonon_energy_meV'])/1000
kb=Boltzmann/elementary_charge;nu=2*math.pi*kb*300
rng=default_rng(20261011)
N=32
k=np.linspace(-np.pi,np.pi,N,endpoint=False)
x=k[:,None,None];y=k[None,:,None];z=k[None,None,:]
idx=np.fft.fftfreq(N)*N
m2=idx[:,None,None]**2+idx[None,:,None]**2+idx[None,None,:]**2
u=np.cos(x)
log=[]
for jj in range(150):
    cs=rng.normal(size=6)*.65
    w=np.exp(cs[0]*np.cos(4*x)+cs[1]*np.cos(y)+cs[2]*np.cos(z)+cs[3]*np.cos(8*x+y)+cs[4]*np.cos(4*x-z)+cs[5]*np.cos(y+z))
    w=w/w.mean()
    for sigma in [.25,.5,.55]:
        fftmult=np.exp(-.5*sigma*sigma*m2)
        gw=np.fft.ifftn(np.fft.fftn(w)*fftmult).real
        f=w*u
        gf=np.fft.ifftn(np.fft.fftn(f)*fftmult).real
        S=np.mean(w*gw)
        norm=np.mean(w*u*u)
        ix=np.mean(w*u*u*gw)
        e2=np.mean(f*gf)
        b=math.exp(-sigma*sigma/2)
        gamma=gg0*np.exp((sigma*sigma-.25*.25)/2)
        L0=gamma.sum();L1=sum(float(a*e*e/(e*e+nu*nu)) for a,e in zip(gamma,E))
        Q=(L0+L1)*e2/(norm+L0*ix)
        qlower=b*(L0+L1)/(1+L0)
        assert abs(norm-.5)<2e-13,(jj,sigma,norm)
        assert abs(ix-S*.5)<2e-13,(jj,sigma,ix,S)
        assert S>1-1e-12 and e2>=b*S/2-1e-12
        assert Q>=qlower-1e-12
        log.append([jj,sigma,S,Q,qlower])

from scipy.special import erf
# The baseline exact formula for sigma critical and Poisson lower bound.
l0=sum(gg0);lnu=sum(float(a*e*e/(e*e+nu*nu)) for a,e in zip(gg0,E))
scrit=math.sqrt(.25*.25+2*math.log((math.exp(-.25*.25/2)*(l0+lnu)-1)/l0))
assert abs(scrit-A['theorem']['sigma_300K_witness_critical'])<1e-12
vv=E*np.sqrt(gg0)
def h_analytic(s):
    z=np.arange(-100,101)
    return float(np.exp(-.5*(s*z)**2).sum()**3)
for s in np.linspace(.12,scrit,181):
    h=h_analytic(s)
    K=np.diag(E**2)+2*h*math.exp((s*s-.25*.25)/2)*np.outer(vv,vv)
    Em=math.sqrt(np.linalg.eigvalsh(K)[-1])
    assert Em>A['theorem']['rigorous_uniform_lower_bound_bare_max_eV']-2e-11
save={'random_nonuniform_weights':150,'sigma_values':3,'total_random_weight_checks':len(log),
      'min_gap_Rayleigh_minus_lower_bound':min(t[3]-t[4] for t in log),
      'min_S':min(t[2] for t in log),'continuum_cost_check_points':181,
      'independent_critical_sigma':scrit,'passed':True,
      'interpretation':'Finite tests check the analytic proof; they are not themselves a proof of all weights.'}
(ROOT/'results/r07_property_tests.json').write_text(json.dumps(save,indent=2))
print(json.dumps(save,indent=2))
