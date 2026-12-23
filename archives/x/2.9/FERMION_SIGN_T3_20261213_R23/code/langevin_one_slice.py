#!/usr/bin/env python3
"""Certified-parameter one-slice Gaussian-field Langevin sampler.

The displayed W2 inequality is proved in the manuscript. It bounds the law
of one output relative to the target M=1 auxiliary-field law in the ideal
real-arithmetic/Gaussian model, not M->infinity or arbitrary Trotter slices.
"""
import argparse
import json
import math
import numpy as np
from scipy.linalg import expm
from signfree_qmc import ring_hopping


def choose_parameters(n, m, lam_max, eps):
    h = min(1., (m*eps/(6*np.sqrt(n)))**2)
    initial = np.sqrt(n)*(lam_max/m + 1/np.sqrt(m))
    k = max(0, math.ceil(math.log(max(1., 2*initial/eps))/(m*h)))
    bound = (1-m*h)**k*initial+3*np.sqrt(n*h)/m
    assert bound <= eps*(1+1e-12)
    return h,k,bound


def sampler(kmat, beta, U, eps, seed):
    n = len(U)
    lam = np.sqrt(beta*U)
    m = 1-beta*np.max(U)
    if m<=0:
        raise ValueError('Requires beta*U_max < 1 for the curvature certificate.')
    E = expm(-beta*kmat)
    h,steps,bound = choose_parameters(n,m,max(lam),eps)
    rng = np.random.default_rng(seed)
    phi=np.zeros(n)
    I=np.eye(n)
    for _ in range(steps):
        half = np.exp(.5*lam*phi)
        L = half[:,None]*E*half[None,:]
        L=(L+L.conj().T)/2
        # Marginal of exact L-ensemble of site occupation subsets.
        G=np.linalg.solve(I+L,L)
        grad=phi+lam-2*lam*np.diag(G).real
        phi=phi-h*grad+np.sqrt(2*h)*rng.standard_normal(n)
    return {'seed':seed,'N':n,'beta':beta,'U':U.tolist(),
            'm':float(m),'epsilon_W':eps,'step_h':h,'steps':steps,
            'theorem_W2_upper_bound':float(bound),
            'sample_phi':phi.tolist(),
            'note':'The guarantee is for M=1; no continuum-QMC mixing claim.'}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--epsilon-W',type=float,default=1.5)
    p.add_argument('--seed',type=int,default=20261109)
    p.add_argument('--output',default=None)
    args=p.parse_args()
    result=sampler(ring_hopping(),0.65,np.full(3,.8),args.epsilon_W,args.seed)
    print(json.dumps(result,indent=2))
    if args.output:
        with open(args.output,'w') as f: json.dump(result,f,indent=2)
