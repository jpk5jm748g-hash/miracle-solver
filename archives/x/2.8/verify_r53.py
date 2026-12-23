#!/usr/bin/env python3
"""R53 finite independent operator tests. Proofs are analytic; this is ancillary verification."""
import json
from itertools import combinations
from pathlib import Path
import numpy as np

I = np.eye(2, dtype=complex)
PX = np.array([[0,1],[1,0]], dtype=complex)
PY = np.array([[0,-1j],[1j,0]], dtype=complex)
PZ = np.diag([1.,-1.]).astype(complex)

def kron_all(ops):
    a = np.array([[1.]], dtype=complex)
    for b in ops: a = np.kron(a,b)
    return a

def partial_trace(X, n, keep):
    keep = tuple(sorted(keep)); drop = tuple(i for i in range(n) if i not in keep)
    T = X.reshape([2]*n*2).transpose(keep+drop+tuple(i+n for i in keep)+tuple(i+n for i in drop))
    return np.trace(T.reshape(2**len(keep),2**len(drop),2**len(keep),2**len(drop)),axis1=1,axis2=3)

def herm_norm(X):
    return np.max(np.abs(np.linalg.eigvalsh((X+X.conj().T)/2)))

def trace_norm(X):
    return np.sum(np.abs(np.linalg.eigvalsh((X+X.conj().T)/2)))

def pos_mass(X):
    return np.sum(np.maximum(np.linalg.eigvalsh((X+X.conj().T)/2),0))

def pad_local(A, subset, n):
    """Insert a local operator on arbitrary subset via tensor-index reshaping."""
    subset=tuple(subset); k=len(subset)
    out=np.zeros((2**n,2**n),dtype=complex)
    for x in range(2**n):
        bits=[(x>>(n-1-i))&1 for i in range(n)]
        subx=sum(bits[i] << (k-1-j) for j,i in enumerate(subset))
        for y in range(2**n):
            ybits=[(y>>(n-1-i))&1 for i in range(n)]
            if any(bits[i]!=ybits[i] for i in range(n) if i not in subset): continue
            suby=sum(ybits[i] << (k-1-j) for j,i in enumerate(subset))
            out[x,y]=A[subx,suby]
    return out

rng=np.random.default_rng(20261116)
pauli_checks=[]
for n in range(2,8):
    P=kron_all([PX]*n)
    Q=kron_all([PY]+[PX]*(n-1))
    T=(P+Q)/np.sqrt(2)
    F=(np.eye(2**n)+T)/2
    W=T/(2**n)
    assert herm_norm(P@Q+Q@P)<1e-12
    assert herm_norm(T@T-np.eye(2**n))<1e-12
    assert herm_norm(F@F-F)<1e-12
    assert abs(trace_norm(W)-1)<1e-12
    assert abs(np.trace(W@F).real-0.5)<1e-12
    assert abs(herm_norm(F-0.5*np.eye(2**n))-0.5)<1e-12
    proper=0
    for k in range(n):
        for S in combinations(range(n), k):
            Xs=partial_trace(W,n,S)
            assert herm_norm(Xs)<2e-13
            assert abs(pos_mass(Xs))<3e-13
            proper+=1
    tau=2.3
    eig,U=np.linalg.eigh(F)
    G=U@np.diag((1-np.exp(-tau*eig**2))/(1-np.exp(-tau)))@U.conj().T
    assert herm_norm(G-F)<2e-12
    pauli_checks.append({'n':n,'proper_supports':proper,'error':0.5})

# Independent random 2- and 3-qubit tests of the distinguishability certificate.
random_checks=0
max_violation=-1e30
for n in (2,3):
    for _ in range(60):
        Z=rng.normal(size=(2**n,2**n))+1j*rng.normal(size=(2**n,2**n))
        U,_=np.linalg.qr(Z)
        u,v=U[:,0],U[:,1]
        rp=np.outer(u,u.conj()); rm=np.outer(v,v.conj())
        F=rp  # eigenvalue one on u and zero on v
        supports=[(i,) for i in range(n)]
        Dmax=max(0.5*trace_norm(partial_trace(rp-rm,n,S)) for S in supports)
        lb=0.5-0.5*Dmax
        A=np.zeros_like(F)
        for S in supports:
            w,V=np.linalg.eigh(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))) if False else (None,None)
            R=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
            B=R.conj().T@R
            B/=max(np.linalg.eigvalsh(B))
            A+=pad_local(B,S,n)/n
        actual=herm_norm(F-A)
        margin=actual-lb
        max_violation=max(max_violation,lb-actual)
        assert actual+5e-12>=lb
        random_checks+=1

report={
 'version':'R53', 'date_kst':'2026-11-16',
 'sharp_anticommuting_pauli_families': pauli_checks,
 'proper_support_witnesses_total': sum(t['proper_supports'] for t in pauli_checks),
 'random_quantitative_trace_distance_checks':random_checks,
 'maximum_numeric_violation': max(0.0,max_violation),
 'analytic_status': 'Theorem proofs in R53_ADDITION.tex; finite tests do not constitute universal proofs.',
 'qma_hard_constant_relative_gap':'NOT CLOSED'
}
Path('R53_FINITE_CHECKS.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
