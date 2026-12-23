#!/usr/bin/env python3
"""Independent two-time-slice positive-minor and Hessian verification.

Uses explicit subsets and Hermitian matrix minors, not Fock operator
identity, to verify convexity and its finite-difference Hessian.
"""
from __future__ import annotations
from pathlib import Path
import json
from itertools import combinations
import numpy as np
from scipy.linalg import expm
from signfree_qmc import ring_hopping, t3_hopping

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'results'


def subset_pairs(E, beta, U, phi):
    n=len(U)
    lam=np.sqrt(beta*U/2)
    d1=np.exp(lam*phi[0]); d2=np.exp(lam*phi[1])
    B=E@(d2[:,None]*E)@np.diag(d1)
    det=float(np.linalg.det(np.eye(n)+B).real)
    states=[]; weights=[]
    for r in range(n+1):
        for S in combinations(range(n),r):
            for T in combinations(range(n),r):
                val=float(abs(np.linalg.det(E[np.ix_(S,T)]))**2)
                val*=float(np.prod(d1[list(S)])*np.prod(d2[list(T)]))
                vec=np.zeros(2*n)
                vec[list(S)]=1
                vec[n+np.array(T,dtype=int)]=1
                states.append(vec)
                weights.append(val)
    X=np.stack(states)
    w=np.array(weights)
    assert np.all(w>=0)
    assert abs(w.sum()-det)<3e-10*max(1,det)
    p=w/w.sum()
    mu=p@X
    center=X-mu
    C=(center*p[:,None]).T@center
    return det,C,mu,float(np.max(np.abs(C-C.T)))


def V_eval(E,beta,U,phi):
    lam=np.sqrt(beta*U/2)
    d1=np.exp(lam*phi[0]); d2=np.exp(lam*phi[1])
    B=E@(d2[:,None]*E)@np.diag(d1)
    sign,logabs=np.linalg.slogdet(np.eye(len(U))+B)
    assert abs(sign-1)<1e-9
    return 0.5*np.dot(phi.ravel(),phi.ravel())+np.sum(phi*lam[None,:])-2*logabs


def fd_hessian(fun,z,h=0.002):
    z=z.copy()
    d=len(z)
    H=np.empty((d,d))
    f0=fun(z)
    for i in range(d):
        x=z.copy();x[i]+=h;fp=fun(x)
        x[i]-=2*h;fm=fun(x)
        H[i,i]=(fp-2*f0+fm)/h**2
        for j in range(i):
            cur=[]
            for a,b in ((1,1),(1,-1),(-1,1),(-1,-1)):
                x=z.copy();x[i]+=a*h;x[j]+=b*h
                cur.append(fun(x))
            H[i,j]=H[j,i]=(cur[0]-cur[1]-cur[2]+cur[3])/(4*h*h)
    return H


def demo():
    rng=np.random.default_rng(20261110)
    beta=.65
    U=np.array([.8,.9,1.1])
    K=ring_hopping(n=3,t=.8,theta=.37,mobius_twist=True,mu=.15)
    E=expm(-beta/2*K)
    max_minor_error=0.
    max_fd_error=0.
    min_eig=2.
    max_eig=-2.
    max_cov=0.
    max_block_cov=0.
    for _ in range(6):
        phi=rng.normal(size=(2,3))
        det,C,means,symerr=subset_pairs(E,beta,U,phi)
        lam=np.sqrt(beta*U/2)
        M=np.diag(np.concatenate([lam,lam]))
        H=np.eye(6)-2*M@C@M
        numeric=fd_hessian(lambda z:V_eval(E,beta,U,z.reshape(2,3)),phi.ravel())
        mine=float(np.linalg.eigvalsh(H).min());maxe=float(np.linalg.eigvalsh(H).max())
        max_fd_error=max(max_fd_error,float(np.max(np.abs(H-numeric))))
        min_eig=min(min_eig,mine);max_eig=max(max_eig,maxe)
        max_cov=max(max_cov,float(np.linalg.eigvalsh(C).max()))
        max_block_cov=max(max_block_cov,float(max(np.linalg.eigvalsh(C[:3,:3]).max(),np.linalg.eigvalsh(C[3:,3:]).max())))
    theoretical_m=1-beta*max(U)
    assert min_eig >= theoretical_m-1e-10, (min_eig,theoretical_m)
    assert max_eig <= 1+1e-10
    assert max_block_cov <= .5+1e-10
    assert max_cov <= 1+1e-10
    assert max_fd_error<8e-6, max_fd_error
    # Check 27-site T3 positive finite-slice determinant directly
    ht=t3_hopping(dims=(3,3,3))
    ut=np.full(27,.8)
    Et=expm(-.65/2*ht)
    t3_trials=[]
    for _ in range(5):
        phi=rng.normal(size=(2,27))
        lam=np.sqrt(.65*ut/2)
        d1=np.exp(lam*phi[0]);d2=np.exp(lam*phi[1])
        B=Et@(d2[:,None]*Et)@np.diag(d1)
        det=np.linalg.det(np.eye(27)+B)
        t3_trials.append({'relative_imag_part':float(abs(det.imag)/abs(det)),
            'real_det':float(det.real), 'positive':bool(det.real>0)})
    assert all(x['positive'] and x['relative_imag_part']<1e-12 for x in t3_trials)
    out={'model':'attractive spin-conjugate flux Hubbard, M=2, positive minor expansion',
         'ring_beta':beta,'ring_U':U.tolist(), 'ring_sites':3,
         'ring_sample_count':6, 'theoretical_min_hessian':theoretical_m,
         'observed_min_hessian':min_eig, 'observed_max_hessian':max_eig,
         'observed_max_covariance_norm':max_cov,
         'observed_max_time_block_covariance_norm':max_block_cov,
         'finite_difference_max_abs_error':max_fd_error,
         't3_27site_determinant_tests':t3_trials}
    (OUT/'two_slice_convexity.json').write_text(json.dumps(out,indent=2),encoding='utf8')
    print(json.dumps(out,indent=2))
    print('TWO-SLICE POSITIVE MINOR EXPANSION + HESSIAN CHECKS PASSED')

if __name__=='__main__':
    demo()
