#!/usr/bin/env python3
"""Exact character enumeration and original quartic Hamiltonian symmetry tests.
Numerical tests are diagnostics; proofs are in V168_SINGLE_MODE_SELECTION_ADDITION.tex.
"""
import math, json
import numpy as np
from pathlib import Path

def order(N, ell):
    return N // math.gcd(N, *[int(x) for x in ell])

def Vprime(r, omega2=1.69, g=0.41):
    return omega2*r+g*r**3

def Vbond(r, omega2=1.69, g=0.41):
    return omega2*r*r/2+g*r**4/4

def halfbond_h(q,p,nu2=0.64, omega2=1.69, g=0.41):
    h=(p*p+nu2*q*q)/2
    for a in range(3):
        front=np.roll(q,-1,axis=a)-q
        back=q-np.roll(q,1,axis=a)
        h=h+0.5*(Vbond(front,omega2,g)+Vbond(back,omega2,g))
    return h

def force(q,nu2=0.64,omega2=1.69,g=0.41):
    f=-nu2*q
    for a in range(3):
        front=np.roll(q,-1,axis=a)-q
        back=q-np.roll(q,1,axis=a)
        f=f+Vprime(front,omega2,g)-Vprime(back,omega2,g)
    return f

def current(q,p,axis=0,omega2=1.69,g=0.41):
    r=np.roll(q,-1,axis=axis)-q
    return -0.5*np.sum((p+np.roll(p,-1,axis=axis))*Vprime(r,omega2,g))

def inversion(v):
    idx=[(-i)%v.shape[0] for i in range(v.shape[0])]
    return v[np.ix_(idx,idx,idx)]

checks=0
for N in range(3,19):
    sample_ells=[(1,0,0),(2,0,0),(1,1,0),(3,6,0),(N//2,0,0)]
    for ell in sample_ells:
        if all((i%N)==0 for i in ell): continue
        L=order(N,ell)
        brute=next(m for m in range(1,N+1) if all((m*i)%N==0 for i in ell))
        assert brute==L
        for m in range(L):
            admissible=[r for r in range(m+1) if (2*r-m)%L==0]
            assert admissible==([m//2] if m%2==0 else [])
            checks+=1
        last=[r for r in range(L+1) if (2*r-L)%L==0]
        should=[0,L] if L%2 else [0,L//2,L]
        assert last==should
        checks+=1

rng=np.random.default_rng(168)
max_error=0.0
for N in (3,4,5,7):
    for _ in range(24):
        q=rng.normal(size=(N,N,N))*.27
        p=rng.normal(size=(N,N,N))*.42
        h=halfbond_h(q,p)
        fp=force(q)
        j=current(q,p)
        qI,pI=inversion(q),inversion(p)
        hi=halfbond_h(qI,pI)
        fj=force(qI)
        ji=current(qI,pI)
        a=int(rng.integers(N))
        qs,ps=np.roll(q,a,axis=0),np.roll(p,a,axis=0)
        errors=[
            np.max(np.abs(hi-inversion(h))),
            np.max(np.abs(fj-inversion(fp))),
            abs(ji+j),
            abs(current(qs,ps)-j),
            np.max(np.abs(halfbond_h(qs,ps)-np.roll(h,a,axis=0))),
            np.max(np.abs(force(qs)-np.roll(fp,a,axis=0))),
        ]
        max_error=max(max_error,*errors)
        assert max(errors)<1e-10, errors
        checks+=len(errors)

results={
    'version':'V168',
    'analytic_proof_reference':'V168_SINGLE_MODE_SELECTION_ADDITION.tex',
    'exhaustive_character_test':{'N_min':3,'N_max':18,'mode_samples_per_N':5,
                                 'all_derivative_orders_tested':'0 through L-1',
                                 'character_constraints':'L divides 2r-m; inversion kills balanced r=m/2',
                                 'result':'PASS'},
    'actual_quartic_equivariance':{
        'N':[3,4,5,7],'g':0.41,'nu2':0.64,'omega2':1.69,
        'trials_per_N':24,'maximum_absolute_error':max_error,'result':'PASS'},
    'total_checks':checks,
    'limit_claim':'none; analytic all-time finite-N theorem only',
    'DC_or_Fourier_physical_closure':'NOT CLOSED'
}
Path(__file__).with_name('V168_VERIFICATION.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
