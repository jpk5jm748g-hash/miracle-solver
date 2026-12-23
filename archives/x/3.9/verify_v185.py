#!/usr/bin/env python3
"""V185 independent finite-arithmetic/functional-calculus audit.
Verifies exact constants in V05-to-Gevrey-2 conversion, the scaled
variable-order Gauss estimate, parity, and finite-dimensional Koopman models.
No numerical check is a proof of bulk Drude disappearance.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

rng=np.random.default_rng(20261116)
checks=0
worst_log_gap=float('inf')

def check(x,msg):
    global checks
    if not bool(x):
        raise AssertionError(msg)
    checks+=1

def log_ball(s):
    return math.log((6**(s+1)-1)/5) if s<150 else (s+1)*math.log(6)-math.log(5)

def norm_bound_logs(k,g,T,nu,Omega):
    tau=max(1,math.sqrt(T)/nu,math.sqrt(T))
    Ap=1+nu*nu+12*Omega*Omega+48*g
    F=g*(8*nu*nu+192*Omega*Omega+12)+384*g*g
    P=max(1,math.sqrt(T/(nu*nu)+T))
    r2=math.sqrt(2*T)/nu
    r6=math.sqrt(120)*(T**1.5)/(nu**3)
    mstar=T*(Omega*Omega*r2+g*r6)**2
    A=max(math.sqrt(mstar),7776*F*P*tau**4)
    B=6912*Ap*tau*tau
    if k==0:
        return math.log(math.sqrt(mstar)),math.log(A)
    d=2*k+4
    logW=.5*(math.lgamma(2*d+1)-d*math.log(2)-math.lgamma(d+1))+d*math.log(tau)
    # L_k=F A_p^(k-1) 2^(k-2)(k+1)!
    logL=math.log(F)+(k-1)*math.log(Ap)+(k-2)*math.log(2)+math.lgamma(k+2)
    if k%2==0:
        logC=.5*log_ball(2*(k+1))+logL+logW
    else:
        logC=log_ball(k+1)+.5*math.log(T/(nu*nu)+T)+math.log(d)+logL+logW
    logG=math.log(A)+k*math.log(B)+2*math.lgamma(k+1)
    return logC,logG

# Check the actual piecewise V05 constants for diverse exact model parameters.
for (g,T,nu,Omega) in [(.001,.07,2.,.9),(.41,1.,.8,1.3),(4.,8.,.3,.21),(.00001,3.,3.,.9),(20.,.14,.7,5.)]:
    for k in range(0,201):
        c,growth=norm_bound_logs(k,g,T,nu,Omega)
        gap=growth-c
        worst_log_gap=min(worst_log_gap,gap)
        check(gap>=-2e-9,f'Gevrey majorant k={k}, params={(g,T,nu,Omega)}: {gap}')

# Independently verify elementary factorial and mesh inequalities, including m=ceil(2 log n).
for k in range(1,300):
    check(k+1<=2**k, 'factorial factor')
    check(k**3<=8**k, 'cubic power factor')
    check(2*k+4<=6*k, 'degree bound')
    check((4*k+8)<=12*k, 'Gaussian moment degree')

for n in [3,4,7,10,20,40,80,400,1000,10**4,10**8]:
    m=math.ceil(2*math.log(n))
    check(2*math.log(16)>5,'log exponent')
    check(16**(-m)<=n**(-2*math.log(16))*(1+1e-12),'superexponential order effect')
    check(n*16**(-m)<=n**(-4)*(1+1e-12),'polynomial rate domination')
    D=3.0
    dt=1/(8*D*m)
    r=1/n
    J=math.ceil(6*n*math.log(n)/dt)
    check(J*dt>=6*n*math.log(n),'time cutoff')
    check(2*m*dt*D<=.25,'factorial compensation')
    check(2*m*J <=96*D*n*m*m*math.log(n)+2*m+1e-7,'sample count algebra')

# A real two-coordinate Koopman rotation supplies a nontrivial parity and
# exact optimizer example; it does not inject noise or invent a scattering rate.
for _ in range(500):
    om=float(rng.uniform(-6,6))
    r=float(rng.uniform(.3,2))
    # U_t j = (cos wt,sin wt), j=(1,0) is odd in parity diag(-1,+1).
    t=float(rng.uniform(0,3))
    Ut=np.array([math.cos(om*t),math.sin(om*t)])
    Uminus=np.array([math.cos(om*t),-math.sin(om*t)])
    theta=np.array([-Ut[0],Ut[1]])
    check(np.linalg.norm((Ut-Uminus)-(Ut+theta))<1e-12,'forward parity identity')
    trial=-om/(r*r+om*om)
    opt=r*r/(r*r+om*om)
    loss=(1+om*trial)**2+(r*trial)**2
    check(abs(loss-opt)<2e-12,'physical skew generator resolvent minimum')

# Test positive high-order quadrature against an exact spectrally regularized
# rotation at moderate n and sane surrogate constants (not the huge V05 ones).
for n in [3,4,6]:
    m=math.ceil(2*math.log(n))
    D=3
    dt=1/(8*D*m)
    J=math.ceil(6*n*math.log(n)/dt)
    nodes,weights=leggauss(m)
    t=(np.arange(J)[:,None]+(nodes[None,:]+1)/2)*dt
    w=weights/2
    r=1/n
    for om in [.0,.37,1.04,2.4]:
        trial=-dt*np.sum(np.exp(-r*t)*np.sin(om*t)*w[None,:])
        opt=-om/(r*r+om*om)
        err=(r*r+om*om)*(trial-opt)**2
        C=lambda k:abs(om)**k
        A=1.;B=2.
        E=(C(1)/r+C(0))*math.exp(-r*J*dt)
        E+=4*A/r*math.factorial(2*m)*(dt*D)**(2*m)*(D*(2*m+1)**2+r)
        check(err<=E*E+1e-15,'positive Gauss spectral error certificate')

report={
 'version':'V185',
 'date_kst':'2026-11-16',
 'checks_passed':checks,
 'min_numeric_log_margin_of_gevrey_bound':worst_log_gap,
 'new_proven_interfaces':['V05 explicit all-order constants -> Gevrey-2 norm bound',
  'V184 pointwise Gauss error -> logarithmically growing quadrature order',
  'exact time reversal -> forward-only parity sampling'],
 'quantitative_error':'O(n^-8 (1+log n)^4) squared graph loss above optimum',
 'sampling':'O(n (log n)^3) physical time samples; full system solve cost excluded',
 'D_g_zero':'NOT CLOSED', 'positive_finite_DC':'NOT CLOSED',
 'nonlinear_N2_Fourier':'NOT CLOSED',
 'note':'Numerical checks are secondary. Theorems rely on proven V05/V155/V156/V184 identities; no asymptotic mixing or zero-frequency law is assumed.'}
Path(__file__).with_name('V185_VERIFICATION.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,indent=2,ensure_ascii=False))
