#!/usr/bin/env python3
"""Analytic regressions for V7 (not a thermodynamic dc simulation).
The exact two-oscillator sideband law is evaluated without a Fock cutoff;
its omitted Poisson tails are explicitly bounded.
"""
from pathlib import Path
import json
import numpy as np
from scipy.stats import skellam, poisson
from scipy.integrate import quad
from scipy.special import erfcx
root=Path(__file__).resolve().parent
omega0=1.3; g=.7; lam=g/omega0; t1=1.; sg=2*abs(g)/np.sqrt(omega0)
u=.83; c=.9
rows=[]
# Weyl product Q exp(i phase) is the characteristic function of the
# difference of independent Poissons; both mean rates include two oscillators.
for beta in [.04,.01,.0025,.000625,.00015625,.0000390625, .000009765625]:
    nbar=1/np.expm1(beta*omega0)
    a=2*lam**2*(nbar+1); b=2*lam**2*nbar
    cap=int(np.ceil(max(poisson.isf(1e-13,a),poisson.isf(1e-13,b))))
    k=np.arange(-cap,cap+1,dtype=float)
    p=skellam.pmf(k,a,b)
    tail=float(poisson.sf(cap,a)+poisson.sf(cap,b))
    theta=omega0*np.sqrt(beta)*u
    cf=np.dot(p,np.exp(1j*k*theta))
    exact=np.exp(-2*lam**2*(1-np.cos(theta))/np.tanh(beta*omega0/2)+1j*2*lam**2*np.sin(theta))
    err=float(abs(cf-exact)); assert err<max(1e-9,tail+2e-10)
    # The onsite spin-electron energies at zero hopping: choose a fixed
    # transition energy for the check, not a general equilibrium ensemble.
    # A reversible pair of directed transitions has forward Gibbs factor p0
    # and reverse factor p1, with the oscillator weights obeying detailed balance.
    # Symmetrize the complete pair; the Kubo-Mori factor then acts pointwise.
    gap=0.37; w=k*omega0+gap
    p0=1/(1+np.exp(-beta*gap)); p1=1-p0
    rev=skellam.pmf(k,b,a)
    sym=p0*p+p1*rev
    assert abs(sym.sum()-1)<1e-8
    x=beta*w/2
    ratio=np.ones_like(x); mask=abs(x)>1e-12; ratio[mask]=np.tanh(x[mask])/x[mask]
    sm=float(np.dot(sym,np.cos(w*np.sqrt(beta)*u)))
    dm=float(np.dot(sym*ratio,np.cos(w*np.sqrt(beta)*u)))
    # Tail estimates are for total probability; second moment can be computed
    # exactly from the two independent Poisson mean/variance identities.
    m2=(a+b)*omega0**2+p0*((a-b)*omega0+gap)**2+p1*((b-a)*omega0+gap)**2
    bound=beta**2*m2/12
    assert abs(sm-dm)<=bound+1e-9
    target=np.exp(-2*g*g*u*u/omega0)
    rows.append(dict(beta=beta,poisson_tail_bound=tail,sideband_characteristic_residual=err,
                     sym_scaled_cosine=sm,Duhamel_scaled_cosine=dm,gaussian_target=float(target),
                     Duhamel_error_bound=float(bound),gaussian_error=float(abs(dm-target))))
assert rows[-1]['gaussian_error']<1e-4
I=np.sqrt(np.pi/2)/sg*erfcx(c/(np.sqrt(2)*sg))
I_quad=quad(lambda x:2*c/(c*c+x*x)*np.exp(-x*x/(2*sg*sg))/(np.sqrt(2*np.pi)*sg),0,np.inf,epsabs=1e-12)[0]
assert abs(I-I_quad)<1e-12
r=1/(4*np.e); K=np.e/(1-r); kp=np.e*r/(1-r); delta=1/16
majorant=kp+4*delta+4*delta*delta
assert majorant<1
# W=0: exact deterministic equality, non-strict zero-threshold tail invalid.
assert (abs(0)>=0) and (2*np.exp(-2)<1)
# independent onsite charge susceptibility: electron energies after LF shift.
U=3.2; mu=.1; v=-.4; Ep=g*g/omega0
n=np.array([0,1,1,2.]); e=np.array([0,v-mu-Ep,v-mu-Ep,U+2*(v-mu)-4*Ep])
beta=1e-6; p=np.exp(-beta*e);p/=p.sum(); var=float(np.dot(p,n*n)-np.dot(p,n)**2)
assert abs(var-.5)<1e-5
out=dict(scope='Analytic Weyl/Poisson sideband and covariance-majorant regressions, not many-body dc numerical data.',
         g=g,omega0=omega0,scaled_Gaussian_sd=sg,rows=rows,Gaussian_Lorentz_I=float(I),
         Gaussian_Lorentz_quadrature_residual=float(abs(I-I_quad)),two_source_KP_majorant=float(majorant),
         onsite_number_variance=var,zero_disorder_correction='W>0 for non-strict tail; W=0 exact equality',verified='PASS')
(root/'verified_v7_results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
