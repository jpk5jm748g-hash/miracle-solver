#!/usr/bin/env python3
"""Independent finite-dimensional checks for V164; NOT a proof of long-time transport.
Exact proof is in V164_PARITY_PROJECTION_ADDITION.tex.
"""
import json
import math
import numpy as np
from scipy.linalg import expm
from scipy.special import ndtr

rng = np.random.default_rng(164)
results = {}

def check(name, condition):
    results[name] = bool(condition)
    if not condition:
        raise AssertionError(name)

# A momentum-reversal involution pairs first-half and second-half states.
# Finite probability arrays are arbitrary and not asserted to be phase-space Gibbs.
max_tv_err = 0.
max_h_err = 0.
for _ in range(2500):
    m = int(rng.integers(1,15))
    p = rng.gamma(shape=1.15,scale=1.,size=2*m)
    p /= p.sum()
    rev = np.roll(p,m)
    even = (p+rev)/2
    affinity = np.sqrt(p*rev).sum()
    h_opt = (np.sqrt(p)+np.sqrt(rev))**2/(2*(1+affinity))
    tv = lambda x,y: np.abs(x-y).sum()/2
    hsq = lambda x,y: np.square(np.sqrt(x)-np.sqrt(y)).sum()/2
    tv_gap = abs(tv(p,even)-tv(p,rev)/2)
    h_gap = abs(hsq(p,h_opt)-(1-math.sqrt((1+affinity)/2)))
    max_tv_err = max(max_tv_err,tv_gap)
    max_h_err = max(max_h_err,h_gap)
    for _ in range(8):
        q = rng.gamma(shape=0.3+4*rng.random(),scale=1.,size=m)
        q = np.r_[q,q]
        q /= q.sum()
        check('random_even_tv_lower',tv(p,q)+3e-14 >= tv(p,even))
        check('random_even_h_lower',hsq(p,q)+3e-14 >= hsq(p,h_opt))
check('tv_exact_pair_projection',max_tv_err < 3e-14)
check('hellinger_exact_pair_projection',max_h_err < 3e-14)
results['max_tv_residual'] = max_tv_err
results['max_h_residual'] = max_h_err

# Exact Gaussian mean-shift benchmark of inherited LAN limit.
# In the limit the likelihoods are normal mean ±s, variance one.
for s in [0.,0.125,0.5,1.,2.,3.]:
    affinity = math.exp(-s*s/2)
    expected_tv = ndtr(abs(s))-0.5
    expected_h = 1-math.sqrt((1+affinity)/2)
    check('gaussian_lan_nonnegative_tv',0 <= expected_tv < 0.5+1e-12)
    check('gaussian_lan_nonnegative_h',0 <= expected_h < 1+1e-12)
    check('gaussian_lan_zero_iff_zero', (expected_h<1e-14) == (s == 0.))

# Actual original 3x3x3 periodic H at g=0, exactly Gaussian.
# This verifies finite-lattice time-reversal, affinity and short-time curvature.
N=3
V=N**3
nu=0.8
Om=1.1
coords=[(a,b,c) for a in range(N) for b in range(N) for c in range(N)]
idx={co:i for i,co in enumerate(coords)}
beta=np.array([1.3+0.12*math.sin(2*math.pi*a/N)+0.08*math.cos(2*math.pi*b/N) for a,b,c in coords])
K=nu**2*np.eye(V)
Kb=nu**2*np.diag(beta)
for x,(a,b,c) in enumerate(coords):
    for direction in range(3):
        nex=[a,b,c]
        nex[direction]=(nex[direction]+1)%N
        y=idx[tuple(nex)]
        d=np.zeros(V)
        d[x]=-1.
        d[y]=1.
        K+=Om**2*np.outer(d,d)
        Kb+=Om**2*(beta[x]+beta[y])/2*np.outer(d,d)
Bp=np.diag(beta)
Sigma0=np.zeros((2*V,2*V))
Sigma0[:V,:V]=np.linalg.inv(Kb)
Sigma0[V:,V:]=np.linalg.inv(Bp)
L=np.zeros((2*V,2*V))
L[:V,V:]=np.eye(V)
L[V:,:V]=-K
P=np.diag(np.r_[np.ones(V),-np.ones(V)])
A=Kb-Bp@K
m2=float(np.trace(A@Sigma0[:V,:V]@A.T@Sigma0[V:,V:]))
check('actual_graph_mpositive',m2 > 1e-4)

def flow_cov(t):
    Mt=expm(t*L)
    return Mt@Sigma0@Mt.T

def affinity_cov(X,Y):
    detx=np.linalg.slogdet(X)[1]
    dety=np.linalg.slogdet(Y)[1]
    detm=np.linalg.slogdet((X+Y)/2)[1]
    return math.exp((detx+dety)/4-detm/2)

for t in [0.003,0.01,0.025]:
    Sp=flow_cov(t)
    Sm=flow_cov(-t)
    S2=flow_cov(2*t)
    check('actual_harmonic_reversibility',np.linalg.norm(Sm-P@Sp@P)/np.linalg.norm(Sm)<3e-13)
    a_pm=affinity_cov(Sp,Sm)
    a_02=affinity_cov(Sigma0,S2)
    check('actual_harmonic_hamiltonian_affinity_identity',abs(a_pm-a_02)<1e-11)
    check('actual_harmonic_affinity_curvature',abs(a_pm-(1-t*t*m2/2)) < (3*m2*m2 + 1e4)*t**4)

results['actual_harmonic_3d_graph']={'N':N,'sites':V,'edges':3*V,'m2':m2,'coupling_g':0,
                                     'explanation':'algebraic regression only; theorem covers g>0 analytically'}
results['all_checks_passed']=True
with open('V164_VERIFICATION.json','w',encoding='utf-8') as f:
    json.dump(results,f,indent=2,ensure_ascii=False)
print(json.dumps(results,indent=2,ensure_ascii=False))
