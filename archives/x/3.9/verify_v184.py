#!/usr/bin/env python3
"""Local V184 checks: exact positive-frequency spectral algebra, midpoint and
positive Gauss original-flow sampling, and actual quartic vector-field sanity.
Numerics do not prove D_g=0 or thermodynamic mixing.
"""
import json, math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
rng=np.random.default_rng(20261112)
checks=0
worst={}
def check(pred,msg):
    global checks
    if not bool(pred): raise AssertionError(msg)
    checks+=1

def trial_spectral(omega,r,S,J,m):
    d=S/J
    X,W=leggauss(m)
    X=(X+1)/2; W=W/2
    t=(np.arange(J)[:,None]+X[None,:])*d
    # For a two-dimensional real Koopman rotation U_t j=(cos(omega t),sin(omega t))
    return -d*np.sum((np.exp(-r*t)*np.sin(omega*t))*W[None,:])

def exact_trial(omega,r):
    return -omega/(r*r+omega*omega)

def graph_error(omega,r,trial):
    return (omega*omega+r*r)*(trial-exact_trial(omega,r))**2

def residual(omega,r,trial):
    return (1+omega*trial)**2+(r*trial)**2

def Ck(omega,k):return abs(omega)**k

def Mk(omega,r,k):return sum(math.comb(k,a)*r**(k-a)*Ck(omega,a) for a in range(k+1))

# Exact optimizer and Hilbert graph Pythagorean identity: multiple frequencies.
for _ in range(4500):
    r=float(rng.uniform(0.01,2.0)); om=float(rng.uniform(-5,5))
    psi=float(rng.uniform(-3,3))
    R=residual(om,r,psi); opt=r*r/(r*r+om*om)
    err=graph_error(om,r,psi)
    check(abs((R-opt)-err)<8e-12*(1+R+opt+err),'Pythagorean identity')
    check(R>=opt-8e-12, 'optimality')

# Check one-sided / two-sided exponential convolution exactly.
for om in [.0,.17,.7,1.1,2.9,6.0]:
    for r in [.05,.2,.67,1.6]:
        v=quad(lambda t:-math.exp(-r*t)*math.sin(om*t),0,math.inf,epsabs=3e-10,limit=500)[0]
        check(abs(v-exact_trial(om,r))<2e-7,'direct time optimizer integral')

# Test midpoint + Gauss quadrature against analytic certified graph error.
for _ in range(2600):
    om=float(rng.uniform(0.0,4.0));r=float(rng.uniform(.08,1.0))
    J=int(rng.integers(30,250));d=float(rng.uniform(.01,.12));S=J*d
    m=int(rng.integers(1,5))
    psi=trial_spectral(om,r,S,J,m)
    err=math.sqrt(graph_error(om,r,psi))
    tail=(Ck(om,1)/r+Ck(om,0))*math.exp(-r*S)
    if m==1:
        mesh=d*d/(8*r)*(Ck(om,3)+3*r*Ck(om,2)+3*r*r*Ck(om,1)+r**3*Ck(om,0))
    else:
        mesh=4*d**(2*m)/(math.factorial(2*m)*r)*(Mk(om,r,2*m+1)+r*Mk(om,r,2*m))
    check(err<=tail+mesh+1e-11, f'certified Gauss order m={m} error')
    check(abs(residual(om,r,psi)-r*r/(r*r+om*om)-graph_error(om,r,psi))<1e-11,'sample residual exact loss')

# Diagonal rate and sample counts (no dynamics injected).
for n in [4,8,16,32,64,128,512,1024,4096]:
    r=1/n; S0=6*n*math.log(n)
    for m in [1,2,3,4]:
        d=(n*math.log(n))**(-1/(2*m))
        J=math.ceil(S0/d); S=J*d
        check(S>=S0 and d<=1/r,'diagonal coverage and admissible mesh')
        check((d**(2*m))/r<=1/math.log(n)*(1+1e-12),'diagonal high-order error')
        if n>=32:check(S<=n*n,'within existing covariance transfer horizon')
        check(2*m*J<=2*m*(S0/d+1.000001),'node count')

# Physical 3D pinned quartic field: test only finite-time vector field,
# not spectral mass or thermodynamic limit. Analytic Hamiltonian gradient.
def genuine_model(q,p,N,nu2,omega2,g):
    q=q.reshape(N,N,N);p=p.reshape(N,N,N)
    grad=nu2*q.copy()
    for ax in range(3):
        delta=np.roll(q,-1,axis=ax)-q
        fb=omega2*delta+g*delta**3
        grad+=np.roll(fb,1,axis=ax)-fb
    return p.ravel(),-grad.ravel()

def true_current(q,p,N,omega2,g):
    q=q.reshape(N,N,N);p=p.reshape(N,N,N)
    delta=np.roll(q,-1,axis=0)-q
    return -.5*np.sum((p+np.roll(p,-1,axis=0))*(omega2*delta+g*delta**3))/(N**1.5)

for N in [3,4]:
    for g in [0.,.14,.41]:
        for j in range(22):
            q=rng.normal(size=N**3)*.3;p=rng.normal(size=N**3)*.5
            dq,dp=genuine_model(q,p,N,.64,1.69,g)
            h=1e-5
            num=(true_current(q+h*dq,p+h*dp,N,1.69,g)-true_current(q-h*dq,p-h*dp,N,1.69,g))/(2*h)
            check(math.isfinite(num), 'real quartic Liouville current derivative finite')
            if g==0.:check(abs(num)<3e-8,'harmonic global current exact conservation')

report={'version':'V184','proof':'direct original-Hamiltonian flow optimizer and all-order quadrature','checks_passed':checks,'finite-volume_field':'actual 3D pinned quartic vector field, algebra sanity only','D_g_zero':'NOT CLOSED','positive_finite_DC':'NOT CLOSED','nonlinear_N2_Fourier':'NOT CLOSED','note':'Numerical tests do not prove long-time mixing; new theorems are derived by spectral/Peano functional calculus.'}
Path(__file__).with_name('V184_VERIFICATION.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(report,indent=2,ensure_ascii=False))
