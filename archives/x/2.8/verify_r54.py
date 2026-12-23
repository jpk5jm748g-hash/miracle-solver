#!/usr/bin/env python3
"""Reproducible ancillary checks for the exact analytic R54 theorem.
No finite experiment is a proof of the general SDP or complexity claims.
"""
import json
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
import numpy as np

I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)

def kron_all(mats):
    out=np.array([[1.]],complex)
    for a in mats: out=np.kron(out,a)
    return out

def embed(a,S,n):
    """Embedding for named supports using a basis-index definition, n<=6."""
    S=tuple(sorted(S)); d=2**n; out=np.zeros((d,d),complex)
    for i in range(d):
        for j in range(d):
            if any(((i>>(n-1-t))&1)!=((j>>(n-1-t))&1) for t in range(n) if t not in S):
                continue
            a_i=sum(((i>>(n-1-t))&1)<<(len(S)-1-k) for k,t in enumerate(S))
            a_j=sum(((j>>(n-1-t))&1)<<(len(S)-1-k) for k,t in enumerate(S))
            out[i,j]=a[a_i,a_j]
    return out

def partial_trace(A,S,n):
    S=tuple(sorted(S)); d=2**len(S); result=np.zeros((d,d),complex)
    for i in range(2**n):
        for j in range(2**n):
            if any(((i>>(n-1-t))&1)!=((j>>(n-1-t))&1) for t in range(n) if t not in S): continue
            is_=sum(((i>>(n-1-t))&1)<<(len(S)-1-k) for k,t in enumerate(S))
            js_=sum(((j>>(n-1-t))&1)<<(len(S)-1-k) for k,t in enumerate(S))
            result[is_,js_]+=A[i,j]
    return result

def pos_mass(A):
    e=np.linalg.eigvalsh((A+A.conj().T)/2)
    return float(np.maximum(e,0).sum())

def random_local_effect(rng,n,S):
    d=2**len(S)
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    B=A.conj().T@A
    return embed(B/(np.linalg.eigvalsh(B).max()+0.01),S,n)

rng=np.random.default_rng(20261117)
parity_checks=0
pair_checks=0
maximum_error=0.
for n in range(2,7):
    d=2**n
    Zall=kron_all([Z]*n)
    F=(np.eye(d)-Zall)/2
    rho_odd=F/(2**(n-1)); rho_even=(np.eye(d)-F)/(2**(n-1))
    C=3/32*np.eye(d)+F/2
    U=5/32*np.eye(d)+F/2
    K=5/32*np.eye(d)
    t_actual=np.linalg.eigvalsh(K-C).min()
    primal_upper=np.linalg.eigvalsh(U-K).min()
    dual_value=float(np.trace(rho_even@U).real-np.trace(rho_odd@C).real)
    diff=np.abs(t_actual-dual_value)+abs(t_actual+7/16)
    maximum_error=max(maximum_error,diff)
    assert diff<1e-12 and primal_upper>-1e-12
    for _ in range(20):
        r=int(rng.integers(1,n))
        S=tuple(sorted(rng.choice(n,size=r,replace=False).tolist()))
        part1=partial_trace(rho_odd,S,n)
        part2=partial_trace(rho_even,S,n)
        maxd=np.max(np.abs(part1-part2))
        assert maxd<1e-12
        E=random_local_effect(rng,n,S)
        x=float(np.trace(E@rho_odd).real)
        y=float(np.trace(E@rho_even).real)
        assert abs(x-y)<1e-11
        parity_checks+=1

# A numerical dual weak-certificate test for randomly selected local effects in n=2.
n=2;d=4
Slist=[(0,),(1,)]
for _ in range(160):
    r=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); R=r@r.conj().T; Xw=R/np.trace(R)
    y=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); Yw=(y@y.conj().T)/10
    F=kron_all([Z,Z]); F=(np.eye(d)-F)/2
    C=3/32*np.eye(d)+F/2;U=5/32*np.eye(d)+F/2
    H=Xw-Yw
    sup=max(pos_mass(partial_trace(H,S,n)) for S in Slist)
    dual=sup-np.trace(Xw@C).real+np.trace(Yw@U).real
    loc=[random_local_effect(rng,n,S) for S in Slist]
    K=sum(loc)/(8*len(loc))
    # K often violates completeness. General weak duality only applies if feasible.
    if np.linalg.eigvalsh(U-K).min()>-1e-10:
        margin=np.linalg.eigvalsh(K-C).min()
        assert margin<=dual+1e-9
        pair_checks+=1

# Noncommuting one-local fully certified positive example.
R=(X+Z)/sqrt(2)
F=(I2+R)/2
K=5/32*I2+F/2
eps=1/64
Gp=K+eps*X
Gm=K-eps*X
C=3/32*I2+F/2
U=5/32*I2+F/2
assert np.linalg.eigvalsh(Gp).min()>0 and np.linalg.eigvalsh(Gm).min()>0
assert np.linalg.eigvalsh(I2-Gp).min()>0 and np.linalg.eigvalsh(I2-Gm).min()>0
assert np.linalg.norm(Gp@Gm-Gm@Gp)>0.0001
assert np.linalg.norm((Gp+Gm)/2-K)<1e-14
assert np.linalg.norm(K-C-I2/16)<1e-14
assert np.linalg.norm(U-K)<1e-14

# Nontrivial entangling CNOT isometry, and a CPTP unitary-decoding interface.
UU=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
V=UU@np.array([[1,0],[0,0],[0,1],[0,0]],complex)
L=lambda A:UU@np.kron(A,I2)@UU.conj().T
Kbig=L(K)
Cp=3/32*np.eye(4)+L(F)/2
assert np.linalg.norm(Kbig-Cp-np.eye(4)/16)<1e-14
assert np.linalg.norm(V.conj().T@Kbig@V-U)<1e-14
assert np.linalg.norm(L(Gp)@L(Gm)-L(Gm)@L(Gp))>0.0001

# Exact rational certificates are checked without floating point.
assert Q(5,32)-Q(19,32)==-Q(7,16)
assert Q(5,32)-Q(3,32)==Q(1,16)
assert Q(5,32)+Q(1,2)==Q(21,32)

result={
  'program':'R54 simultaneous QG soundness/completeness dual checks',
  'date_kst':'2026-11-17',
  'analytic_primal_dual': 'proven in R54_ADDITION.tex; tests only ancillary',
  'parity_family_n':[2,3,4,5,6],
  'parity_proper_subset_random_checks':parity_checks,
  'parity_margin_exact':'-7/16',
  'noncommuting_one_local_margin_exact':'1/16',
  'encoded_cnot_margin_exact':'1/16',
  'random_dual_weak_tests_with_feasible_K':pair_checks,
  'maximum_parity_primal_dual_error':maximum_error,
  'conclusion':'PASS',
  'quantum_pcp_qma_hard_constant_gap':'NOT CLOSED'
}
Path(__file__).with_name('R54_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
