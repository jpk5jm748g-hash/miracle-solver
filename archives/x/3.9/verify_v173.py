#!/usr/bin/env python3
"""V173 rigorous-algebra plus independent numerical spectral cross-checks.

All tests are on finite positive measures or explicit scalar kernels. They are
NOT a proof of the infinite-volume g>0 low-frequency spectral law.
"""
from __future__ import annotations
import json, math
import numpy as np
import scipy.integrate as sint
import sympy as sp
from pathlib import Path

checks = 0
worst = {}
def near(tag, a, b, rel=5e-10, abs_=1e-12):
    global checks
    a=float(a);b=float(b)
    r=abs(a-b)
    worst[tag]=max(worst.get(tag,0.),r)
    assert math.isclose(a,b,rel_tol=rel,abs_tol=abs_), (tag, a,b,r)
    checks+=1

def expect(tag, condition):
    global checks
    assert bool(condition), tag
    checks+=1

# Independent computer algebra, under eta>0 and x=w^2>=0.
e,x=sp.symbols('e x',positive=True)
k=lambda z:z/(z*z+x)
w=sp.factor(2*k(2*e)-k(e))
expect('positive factor',sp.simplify(w-(3*e*x/((e*e+x)*(4*e*e+x))))==0)
# Genuine force spectral integrand: A_G(eta) = eta*x/(g^2(eta^2+x)); g^2 eta^-2 [A_G(eta)-A_G(2eta)/2].
expect('force identity',sp.simplify((e*x/(e*e+x)-e*x/(4*e*e+x))/e**2-w)==0)
anti=sp.Rational(1,2)*sp.log((4*e**2+x)/(e**2+x))
expect('antiderivative',sp.simplify(sp.diff(anti,e)-w)==0)
expect('upper rational kernel',sp.factor(3*e*x/((e**2+x)*(4*e**2+x))-w)==0)
expect('sharp maximum',sp.simplify(w.subs(x,2*e*e)-1/(3*e))==0)

rng=np.random.default_rng(17320261106)
for z in range(700):
    # Positive atom at zero permitted (a genuinely conserved current component).
    n=int(rng.integers(2,12))
    omega=rng.uniform(0.08,5.0,size=n)
    weights=rng.uniform(0.01,2.0,size=n)
    D=float(rng.choice([0.0, 0.0, 0.25, 1.0, 2.0]))
    eta=float(np.exp(rng.uniform(-4,3)))
    mass=D+sum(weights)
    K=lambda eta: D/eta+float(np.sum(weights*eta/(eta**2+omega**2)))
    W=lambda eta: 2*K(2*eta)-K(eta)
    kernel=float(np.sum(weights*3*eta*omega**2/((eta**2+omega**2)*(4*eta**2+omega**2))))
    near('positive_kernel',W(eta),kernel,rel=5e-10)
    expect('nonnegative',W(eta)>-1e-10)
    expect('sharp_ceiling',W(eta)<=sum(weights)/(3*eta)+1e-10)
    # Dyadic residual is the exact positive single-scale remainder.
    M=40
    dyad=D/eta+sum(2.0**(-j)*W(eta/(2.0**j)) for j in range(1,M+1))
    exact_remainder=(eta/(2**M)*K(eta/(2**M))-D)/eta
    near('dyadic',dyad+exact_remainder,K(eta),rel=1e-7,abs_=2e-9)
    # Closed form for integrated two-scale filter on any finite interval.
    a=float(np.exp(rng.uniform(-4,-1)))
    b=float(np.exp(rng.uniform(0,3)))
    val=float(np.sum(weights*0.5*np.log(((4*b*b+omega*omega)*(a*a+omega*omega))/((b*b+omega*omega)*(4*a*a+omega*omega)))))
    val_q=sint.quad(W,a,b,epsabs=2e-8,epsrel=2e-10,limit=120)[0]
    near('positive_integrated',val,val_q,rel=1e-8,abs_=5e-9)
    expect('partial_drude',-1e-10<=mass-val/math.log(2)-D+1e-10)
    # Jensen positive spectral-moment certificate.
    m2=float(np.dot(weights,omega**2));m4=float(np.dot(weights,omega**4))
    low=3*eta*m2**3/(4*eta**2*m2+m4)**2
    expect('jensen',W(eta)+1e-10>=low)
    # Uniform log-scale positive-kernel ratio bound.
    et2=float(eta*np.exp(rng.uniform(-1,1)))
    R=max(eta/et2,et2/eta)
    expect('log_scale',R**(-3)*W(eta)-1e-9<=W(et2)<=R**3*W(eta)+1e-9)

# Direct integral of the exact scalar kernel, choosing a wide scale range.
for z in range(50):
    omega=float(np.exp(rng.uniform(-2,2)))
    integrand=lambda ell:3*np.exp(2*ell)*omega**2/((np.exp(2*ell)+omega**2)*(4*np.exp(2*ell)+omega**2))
    # Integrate w(e^ell)*e^ell d ell over a window sufficiently wide to approximate ln2.
    val=sint.quad(integrand,-22,22,epsabs=1e-12)[0]
    near('log_two',val,math.log(2),rel=1e-8,abs_=2e-9)

# Gaussian continuous spectral density at zero; W->pi*r(0), even if D>0.
from scipy.special import roots_hermitenorm
for eta in [1e-3,2e-3,5e-3,1e-2]:
    # For the centered, normalized Gaussian spectrum, compare direct quadrature
    # and Poisson transform from its analytic autocorrelation exp(-t^2/2).
    density=lambda w:np.exp(-w*w/2)/math.sqrt(2*math.pi)
    fn=lambda z:2*sint.quad(lambda w: density(w)*z/(z*z+w*w),0,40,epsabs=2e-11,epsrel=2e-11,points=[0,z])[0]
    wd=2*fn(2*eta)-fn(eta)
    wc=2*sint.quad(lambda w:density(w)*3*eta*w*w/((eta*eta+w*w)*(4*eta*eta+w*w)),0,40,epsabs=2e-11,epsrel=2e-11,points=[0,eta,2*eta])[0]
    near('gaussian_direct',wd,wc,rel=2e-9,abs_=1e-9)
    # This density is continuous at zero, so the limit is sqrt(pi/2).
    expect('gaussian_limit_approach',abs(wc-math.sqrt(math.pi/2))<0.03)

out={'version':'V173','date_kst':'2026-11-06','checks':checks,'status':'PASS for symbolic identities and auxiliary positive spectral numerical tests','max_absolute_residuals':worst,
     'actual_fixed_g_positive_DC':'NOT CLOSED', 'actual_fixed_g_Drude_zero':'NOT CLOSED', 'N2_nonlinear_Fourier':'NOT CLOSED',
     'proof_scope':'Positive-measure spectral identities and original-genuine-Hamiltonian consequences of inherited V04,V05,V81,V92,V155,V156, V172; no true long-time evolution test or infrared-law claim.'}
Path(__file__).with_name('V173_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(out,indent=2,ensure_ascii=False))
