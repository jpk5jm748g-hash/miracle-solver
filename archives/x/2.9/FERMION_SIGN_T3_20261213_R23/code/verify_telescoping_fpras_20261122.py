#!/usr/bin/env python3
"""Numerical, finite-precision demonstration of positive partition telescope.
The rigorous FPRAS proof and time bound are in extension_20261122.tex.
This script does not assert an empirical TV error certificate.
"""
import json
from pathlib import Path
import numpy as np
from verify_falicov_dobrushin_20261122 import logw,exact_static

rng=np.random.default_rng(20261122)
beta=.51; t=.18
K=np.array([[0,-t*np.exp(.29j),-t*np.exp(-.44j)],
            [-t*np.exp(-.29j),0,-t*np.exp(.23j)],
            [-t*np.exp(.44j),-t*np.exp(-.23j),0]],dtype=complex)
U=np.array([1.30,1.12,1.42]);v=np.array([-.12,.08,.15]);N=len(U)
states,Z,probs=exact_static(K,U,v,beta)
w=np.array([np.exp(logw(K,U,v,np.asarray(s),beta)) for s in states]);
truepartials=[]; estimates=[]; truep=[]; observed=[]
for i in range(N+1):
    truepartials.append(float(sum(w[j] for j,s in enumerate(states) if all(s[a]==0 for a in range(i,N)))))
for i in range(1,N+1):
    q0=truepartials[i-1]/truepartials[i]
    truep.append(q0)
    # independent restarts from deterministic all-zero state, with 100 random-scan warm-up updates
    # per sample (conservative for N=3, not an exact sample or universal TV certificate)
    num=260
    results=[]
    for it in range(num):
        s=np.zeros(N,dtype=int)
        for _ in range(100):
            x=int(rng.integers(0,i))
            s1=s.copy();s0=s.copy();s1[x]=1;s0[x]=0
            a=logw(K,U,v,s1,beta)-logw(K,U,v,s0,beta)
            s[x]=int(rng.random()<1/(1+np.exp(-a)))
        results.append(int(s[i-1]==0))
    observed.append(float(np.mean(results)))
    estimates.append(observed[-1])
approx=truepartials[0]/np.prod(estimates)
output={'reference_Z':Z,'telescope_Z_exact':truepartials[0]/np.prod(truep),
        'telescope_Z_MC':float(approx), 'relative_error':float(abs(approx-Z)/Z),
        'prob_exact':truep,'prob_empirical':observed,
        'num_independent_restarts_each_stage':num,'steps_each_restart':100,
        'note':'Finite test only; theorem supplies worst-case mixing and FPRAS sample size.'}
assert abs(output['telescope_Z_exact']-Z)/Z<1e-12
assert output['relative_error'] < .16
path=Path(__file__).resolve().parent.parent/'results'/'telescope_fpras_demo_20261122.json'
path.write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
