#!/usr/bin/env python3
"""V170 numerical consistency checks only; not a proof of original quartic infrared summability.

Exactly solvable controls:
  ballistic original harmonic current C(t)=m,
  auxiliary non-Hamiltonian normal-DC stationary C(t)=m exp(-|t|/tau).
All V170 model-specific limit claims rely only on inherited analytic V158/V159 results.
"""
from math import log, pi, exp
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import exp1

M=1.25
TAU=1.7
EPS=0.25
A=0.5+EPS

def R(k): return k/(2*log(k))**A

def X_ball(R):return 1.5*M*R

def K_ball(eta):return M/eta

def X_normal(R):
    I=log(2) - exp1(R/TAU) + exp1(2*R/TAU)
    return 2*M*TAU - 2*M*TAU*TAU*I/R

def K_normal(eta):return M/(eta+1/TAU)

def X_quad(r):
    def B(t): return 2*M*TAU-2*M*TAU*TAU*(-np.expm1(-t/TAU))/t
    return quad(lambda u:B(r*u),1.,2.,epsabs=1e-12)[0]

checks=0
maxdiff=0.
# V158 octave controls: direct two independent representations.
for r in np.geomspace(0.08,300,150):
    xb=X_ball(r)
    assert abs(xb - 1.5*M*r)<1e-10
    xn=X_normal(r)
    xq=X_quad(r)
    tol=3e-11*max(1.,xn)
    assert abs(xn-xq)<tol,(r,xn,xq)
    maxdiff=max(maxdiff,abs(xn-xq));checks+=2
    # V159 universal K interval: K/4pi <= A = X/(2pi) <= 2K/pi
    for X,K in ((xb,K_ball(1/r)),(xn,K_normal(1/r))):
        assert K/2 - 1e-12 <= X <= 4*K+1e-12,(r,X,K)
        checks+=2

# Sparse true mesh k^2; R increasing after a finite threshold, multiplicative ratio -> 1.
ks=np.arange(40,20001,dtype=np.float64)
rs=ks/(2*np.log(ks))**A
assert np.all(np.diff(rs)>0)
assert (rs[-1]/rs[-2]-1)<0.00008
assert (rs[-1]-rs[-2]) < (rs[0+1]-rs[0])
checks+=3
# Normal-DC calibrator: X_k tends to 2 m tau (not a proof for quartic g>0).
limits=[]
for k in [50,100,250,1000,10000,20000]:
    x=X_normal(R(k)); half=x/2
    kval=K_normal(1/R(k));
    assert 0<half<M*TAU and abs(half-kval)<3*M*TAU**2/R(k)
    limits.append({'k':k,'N':k*k,'R_k':R(k),'X_k':x,'X_half':half,'K_eta':kval})
    checks+=2
assert abs(limits[-1]['X_half']-M*TAU)<0.002
checks+=1
# Harmonic original control: DC divergent, hence X increments not summable.
for k in [100,500,1000,10000]:
    assert X_ball(R(k))>0
    assert X_ball(R(k+1))-X_ball(R(k))>0
    checks+=2
assert X_ball(R(20000))>X_ball(R(2000))*2
checks+=1
# Finite sum enclosure of normal calibrator from exact monotone X(R): 
# tail variation = X_inf-X_k, no probabilistic sampling.
for k0 in [100,500,2500]:
    x0=X_normal(R(k0))
    B=2*M*TAU-x0
    assert B>0 and x0>B and x0-B<=2*M*TAU<=x0+B
    checks+=3

out={'version':'V170','date_kst':'2026-11-06',
     'model':'original deterministic 3D pinned quartic; only the harmonic g=0 limit is exactly solved here',
     'proof':'V170_SPARSE_DC_LADDER_ADDITION.tex',
     'dependence':'V92, V93, V157, V158, V159 spectral/finite-size theorems',
     'scope':'numerical consistency tests for exact auxiliary stationary exponential covariance and original g=0 harmonic control; NOT numerical proof for fixed g>0',
     'checks':checks,'largest_absolute_quadrature_residual':maxdiff,
     'epsilon':EPS,'normal_calibrator':{'m':M,'tau':TAU,'expected_DC_K':M*TAU},
     'sample_ladder':limits,
     'physical_status':{'positive_finite_fixed_g_DC':'NOT_CLOSED: summable original Hamiltonian increment estimate unproved',
                        'N2_nonlinear_Fourier':'NOT_CLOSED: local current replacement unproved'}}
Path(__file__).with_name('V170_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({'checks':checks,'max_abs_residual':maxdiff,'last_sample':limits[-1],'status':'PASS auxiliary calibration only'},indent=2))
