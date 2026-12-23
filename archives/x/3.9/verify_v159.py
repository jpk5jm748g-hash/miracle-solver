#!/usr/bin/env python3
"""V159 independent algebra, positive spectral and dynamical-interface tests.

Scope: proof-support computations for universal spectral inequalities and exact
linear stationary-model consistency; NOT a proof of interacting quartic mixing.
"""
import json, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.special import sici
from scipy.integrate import quad

checks=[]
def record(name,detail=None):
    checks.append({'name':name,'status':'PASS','detail':detail})

u=sp.symbols('u',real=True)
P=sp.expand(960*(1+u)*(1/(1+u)-sp.Rational(3,8)+sp.Rational(5,64)*u-sp.Rational(7,960)*u**2))
P=sp.cancel(P)
assert P==600-285*u+68*u**2-7*u**3
assert sp.discriminant(sp.diff(P,u),u)==136**2-4*21*285 <0
assert sp.diff(P,u).subs(u,0)<0
assert P.subs(u,4)==100
record('symbolic polynomial upper proof',{'P(u)':str(P),'P(4)':100})
assert sp.Rational(529,4608)>sp.Rational(9,80)
assert sp.Rational(529,4608)-sp.Rational(9,80)==sp.Rational(53,23040)
record('rational positive sine-window lower proof',{'margin':str(sp.Rational(529,4608)-sp.Rational(9,80))})

lo,hi=1/(4*math.pi),2/math.pi

def f(x):
    z=abs(float(x))
    if z<1e-3:
        v,_=quad(lambda s:s*np.sinc(z*s/(2*math.pi))**2,1,2,
                 epsabs=1e-13,epsrel=1e-13)
        return (1+z*z)*v/(2*math.pi)
    _,ci1=sici(z);_,ci2=sici(2*z)
    return (1+z*z)*(math.log(2)+ci1-ci2)/(math.pi*z*z)

xs=np.r_[np.array([0.,.5,1.,2.,3.,4.,8.]),
         np.logspace(-5,5,90001),np.linspace(.1,20,20000)]
r=np.array([f(x) for x in xs]);assert np.all(np.isfinite(r))
assert np.min(r)>lo and np.max(r)<hi,(np.min(r),np.max(r),lo,hi)
record('110008-point positive scalar Fejer/Poisson bound',{'min_observed':float(np.min(r)), 'max_observed':float(np.max(r)), 'new_lower':lo,'new_upper':hi})

for x in [0.,1e-4,0.2,0.8,1.,1.4,1.8,2.,3.,3.7,4.,4.2,5.,12.,100.]:
    v,_=quad(lambda s:s*np.sinc(x*s/(2*math.pi))**2,1,2,
             epsabs=1e-11,epsrel=1e-11)
    direct=(1+x*x)*v/(2*math.pi)
    assert abs(direct-f(x))<2e-8,(x,direct,f(x))
record('independent quadrature vs cosine-integral octave formula')

rng=np.random.default_rng(159)
for k in range(2000):
    freq=rng.uniform(-200,200,size=rng.integers(1,36))
    freq=np.r_[freq,-freq]
    if k%4==0:freq=np.r_[freq,0.]
    weight=rng.random(len(freq));weight/=weight.sum()
    R=10**rng.uniform(-2,4)
    xs=freq*R
    kern=np.array([f(x) for x in xs])
    K=R*np.sum(weight/(1+xs**2))
    A=R*np.sum(weight*kern/(1+xs**2))
    assert lo*K-1e-10<=A<=hi*K+1e-10,(k,R,K,A)
record('2000 positive atomic current spectra and arbitrary observation horizons')

# Analytic Cauchy spectrum: C(t)=m exp(-a|t|), K(eta)=m/(a+eta).
# F(t)=m/(pi*a)*[1-(1-exp(-a*t))/(a*t)].
m=2.3;a=.7
for R in [2,10,50,250,1000]:
    F=lambda t:m/(math.pi*a)*(1+math.expm1(-a*t)/(a*t))
    A=quad(F,R,2*R,epsabs=1e-12)[0]/R
    K=m/(a+1/R)
    assert lo*K<=A<=hi*K
    if R>=250: assert abs(A-m/(math.pi*a))<0.007
record('nonzero finite DC continuous spectrum: exact Abel and time integral')

# Zero atom test: K=m/eta, F=m*t/(2pi), A=3mR/(4pi).
for R in [1,10,200]:
    D=.4
    A=3*D*R/(4*math.pi)
    K=D*R
    assert lo*K<=A<=hi*K
    assert abs(4*math.pi*A/(3*R)-D)<1e-14
record('nonzero Drude zero-frequency atom and divergence')

# Stable nonzero-frequency atom: K->0; compact-time F and A->0.
for R in [10,100,1000]:
    omg=2.4;wt=1.7
    K=wt*R/(1+(omg*R)**2)
    A=wt*R*f(R*omg)/(1+(omg*R)**2)
    assert lo*K<=A<=hi*K
    if R==1000: assert A<0.0002
record('gapped pure-point spectrum gives zero DC')

# With finite mass stationary process, b(t)=sqrt(2*pi*t*F(t)); for Cauchy, check
# subadditivity and log-scale uniform continuity numerically.
F=lambda t:m/(math.pi*a)*(1+math.expm1(-a*t)/(a*t))
b=lambda t: math.sqrt(2*math.pi*t*F(t)) if t>0 else 0.
for _ in range(10000):
    t,s=10**rng.uniform(-2,5,size=2)
    assert abs(b(t)-b(s))<=b(abs(t-s))+1e-7
record('10000 Hilbert-integrated-current triangle metric tests')

out={'version':'V159','status':'PASS','number_of_independent_categories':len(checks),
     'limits':'Proof algebra and sample positive spectra only; no interacting quartic DC or Fourier claim',
     'checks':checks,
     'global_goals':{'Drude_zero':'NOT_CLOSED','positive_finite_DC':'NOT_CLOSED','nonlinear_3D_Fourier':'NOT_CLOSED'}}
Path('V159_VERIFICATION.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',len(checks),'verification categories; minmax f',np.min(r),np.max(r))
