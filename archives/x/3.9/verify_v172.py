#!/usr/bin/env python3
"""V172 independent consistency tests (not an interacting infinite-time DC proof).
Checks kernel inequalities, two-graph admissible observation clocks and
absolute-summability envelope algebra inherited from V155/V156.
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
rng=np.random.default_rng(172)
checks=0
residuals={}
# Exact Poisson comparison needed to pass from eta=1/k to all positive eta.
for trial in range(800):
    om = rng.uniform(0,18,size=rng.integers(2,100))
    mass = rng.uniform(0.01,3,size=len(om))
    a = 10.0**rng.uniform(-5,1)
    b = 10.0**rng.uniform(-5,1)
    Ka = float(np.sum(mass*a/(a*a+om*om)))
    Kb = float(np.sum(mass*b/(b*b+om*om)))
    lo = min(a/b,b/a)*Kb
    hi = max(a/b,b/a)*Kb
    assert lo-1e-12 <= Ka <= hi+1e-12
    checks+=1
# Verify the exact Abel splitting on explicit finite positive even spectral measures;
# C(t) = sum_i m_i cos(w_i t) is not claimed to be the real quartic spectrum.
for trial in range(42):
    omega = rng.uniform(0,4,size=5)
    mu = rng.uniform(0.01,1,size=5)
    nu = rng.uniform(0.01,1,size=5)
    eta=float(10**rng.uniform(-1,1))
    S=float(10**rng.uniform(-1,1.5))
    KA=np.sum(mu*eta/(eta*eta+omega*omega))
    KB=np.sum(nu*eta/(eta*eta+omega*omega))
    assert abs(KA-KB) <= np.sum(abs(mu-nu))/eta + (np.sum(mu)+np.sum(nu))*math.exp(-eta*S)/eta+1e-12
    checks+=1
# Envelopes: periodic k / N^h + k^{1-b}; reflected k^2 log(k)^2/N.
# All checks are only algebraic/summability calibrations, not model verification.
eps=.35; b=3.25
samples=[10,30,100,1000,10000,100000]
prev_rel=None; prev_per=None
for k in samples:
    l=math.log(k)
    NT=k*l**(2+eps)
    NM=k**3*l**(3+eps)
    S=b*k*l
    # periodic admissibility ratio tends to 0 and is eventually decreasing
    per=S*math.log(NT)/NT
    # reflected V156 u at N=F(k)
    u=NM/(S*math.log(NM))
    rel= (k*S*math.log(NM)/NM)
    target=1/(k*l**(1+eps))
    ratio=rel/target
    assert 0<ratio<25 # logarithmic constant ratio converges to 3b
    assert u>2 and u/(NM/math.log(NM)) == 1/S or math.isclose(u/(NM/math.log(NM)),1/S,rel_tol=1e-13)
    if prev_rel is not None:
        assert rel<prev_rel
        assert per<prev_per
    prev_rel=rel;prev_per=per
    checks+=5
# Numeric finite partial sums lie below explicit decreasing-integral tails.
for eps in [.1,.4,1.]:
    for start in [6,20,100]:
        partial=sum(1/(k*math.log(k)**(1+eps)) for k in range(start,200000))
        integral=1/(eps*(math.log(start-1)**eps))
        assert partial<integral,(start,eps,partial,integral)
        checks+=1
# k^(1-b) tail criterion for b>2.
for b in [2.1,2.5,3,4]:
    for start in [10,30,100]:
        partial=sum(k**(1-b) for k in range(start,50000))
        integral=(start-1)**(2-b)/(b-2)
        assert partial<integral
        checks+=1
# Independently compute one test of Abel's positive spectral formula by quadrature.
for eta in [0.05,0.3,1,4]:
    w = np.array([0,.21,2.,5.])
    m = np.array([.1, .4, .5, .2])
    theory = np.sum(m*eta/(eta*eta+w*w))
    integral=quad(lambda t: math.exp(-eta*t)*float(np.dot(m,np.cos(w*t))),0,math.inf,epsabs=1e-8,limit=800)[0]
    # oscillatory numerical integration accurate enough for these frequencies
    assert abs(integral-theory)<1e-5,(eta,integral,theory)
    residuals[f'abel_quadrature_eta_{eta}']=float(abs(integral-theory))
    checks+=1
result={
 'version':'V172','date_kst':'2026-11-06','checks':checks,
 'status':'PASS (auxiliary algebra, kernel and summability checks only)',
 'max_residuals':residuals,
 'inherited_inputs':['V155.3 periodic physical covariance comparison','V156.2 reflected physical covariance comparison','V92 common bulk spectral law'],
 'proved_new':'summable direct Abel finite-box transfer on periodic and reflected sequences, conditional only on inherited exact covariance theorems',
 'true_g_pos_zero_frequency_Dc':'NOT CLOSED: no Cauchy convergence/positive lower limit for actual physical Abel diagonal',
 'N2_nonlinear_Fourier':'NOT CLOSED: nonequilibrium local current replacement unproved',
 'numerical_scope':'These tests do not simulate long-time Gibbs dynamics or certify the spectral slope of the actual interacting Hamiltonian.'
}
Path(__file__).with_name('V172_VERIFICATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,ensure_ascii=False,indent=2))
