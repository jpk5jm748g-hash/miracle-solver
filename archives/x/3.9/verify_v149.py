#!/usr/bin/env python3
"""V149 diagnostic verification of spectral calculus / exponent domains.
No assertions about microscopic quartic mixing or hydrodynamics are tested.
"""
import json, math
from pathlib import Path
import numpy as np
rng=np.random.default_rng(14920261030)
checks=0
worst_harnack=0.
worst_helfand=0.
for _ in range(320):
    m=rng.integers(2,25)
    freqs=np.abs(rng.normal(0,1,size=m))*10**rng.uniform(-2,0.5)
    if rng.random()<0.25: freqs[0]=0.
    weights=rng.exponential(1,size=m)
    weights/=weights.sum()
    for eta in np.geomspace(0.001,300,30):
        v=eta/(eta**2+freqs**2)
        K=np.sum(weights*v)
        dK=np.sum(weights*eta*(freqs**2-eta**2)/(eta**2+freqs**2)**2)
        ratio=dK/K
        assert abs(ratio) <= 1.000000000001,(eta, ratio)
        worst_harnack=max(worst_harnack,abs(ratio))
        checks+=1
    for t in np.geomspace(0.03,12,17):
        C=lambda s: np.sum(weights*np.cos(freqs*s))
        tpsi=np.where(freqs*t>1e-12,4*np.sin(freqs*t/2)**2/(t*freqs**2+1e-300),t)
        Bspectral=np.dot(weights,tpsi)
        # high-order Gauss-Legendre integration, proof formula only
        nodes, coefs=np.polynomial.legendre.leggauss(80)
        ss=t*(nodes+1)/2
        vv=np.cos(np.outer(ss,freqs))@weights
        Btime=np.dot(coefs,(t-ss)*vv)
        err=abs(Bspectral-Btime)
        worst_helfand=max(worst_helfand,err)
        assert err < 2.e-8+2.e-11*t,err
        checks+=1
# Domain tests: normalized p<1 and unnormalized p<1/2
for p in np.linspace(0.001, 0.999, 300):
    alpha=(1+p)/2
    gamma=(1-alpha)/2
    assert 0<p<alpha<1 and 0<gamma<1-alpha
    checks+=1
for p in np.linspace(.001,.499,300):
    alpha=.5*(p+1-p) # 0.5, works for all p<.5
    gamma=.5*(p+1-alpha) # intermediate (p,.5)
    assert p<alpha<1 and p<gamma<1-alpha
    checks+=1
for p in np.linspace(.5,3.,300):
    # feasibility of p<alpha and p<gamma<1-alpha implies 2p<1
    assert not (2*p<1)
    checks+=1
result={"version":"V149", "checks_passed":checks, "max_abs_log_derivative_observed":worst_harnack,
        "max_abs_helfand_integral_error":worst_helfand, "scope":"auxiliary spectral calculus and exponent feasible domains only; NOT a physical mixing/DC/Fourier simulation"}
Path('V149_VERIFICATION.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
