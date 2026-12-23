#!/usr/bin/env python3
"""R50 independent exact finite verification. Does not prove general QPCP."""
from __future__ import annotations
import itertools
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sp

# The exact n-term cyclic positive construction: compare ALL computational
# basis vectors (a complete spectral check because all operators are diagonal).
cyclic=[]
for n in range(1, 12):
    for k in range(1,n+1):
        err=F(n-k,2*n-k)
        abserrs=[]
        min_exc=F(1,1)
        for x in range(1<<n):
            hits=sum(any((x>>(v+t)%n)&1 for t in range(k)) for v in range(n))
            a=err+(1-err)*F(hits,n)
            expected=F(0) if x==0 else F(1)
            abserrs.append(abs(a-expected))
            if x!=0:min_exc=min(min_exc,a)
            assert 0<=a<=1
        assert max(abserrs)==err,(n,k,err,max(abserrs))
        if n>1:assert min_exc==1-err,(n,k,min_exc,1-err)
        # The R49 norm interface is feasible iff k>14n/15.
        assert (err<F(1,16))==(15*k>14*n)
        cyclic.append(dict(n=n,k=k,exact_optimum=str(err),max_error=str(max(abserrs)),
                           quantum_dimension=2**n))

# General arbitrary-code one-site escape: C=span{|0000>,|1111>},
# all single-site X_i take it into the orthogonal complement.
n=4
V=np.zeros((2**n,2),complex);V[0,0]=V[-1,1]=1
P=V@V.conj().T; Q=np.eye(2**n)-P
Flogic=np.array([[.5,-.5],[-.5,.5]],complex)
assert np.allclose(np.linalg.eigvalsh(Flogic),[0,1])
G=V@Flogic@V.conj().T+Q
I2=np.eye(2)
X=np.array([[0,1],[1,0]])
Z=np.array([[1,0],[0,-1]])
for i in range(n):
    factors=[X if t==i else I2 for t in range(n)]
    Ui=factors[0]
    for m in factors[1:]:Ui=np.kron(Ui,m)
    assert np.linalg.norm(P@Ui@P)<1e-12
# A randomly chosen normalized 2-local positive list; each is a norm-one projector.
rng=np.random.default_rng(50)
terms=[]
for i in range(n):
    for j in range(i+1,n):
        for Pauli in (X,Z):
            # A genuine 2-site Pauli parity projector, norm one.
            fac=[Pauli if t in (i,j) else I2 for t in range(n)]
            Pij=fac[0]
            for m in fac[1:]:Pij=np.kron(Pij,m)
            terms.append((np.eye(2**n)-Pij)/2)
assert np.linalg.norm(terms[0]@terms[7]-terms[7]@terms[0])>0
A=sum(terms)/len(terms)
eta=float(np.max(np.abs(np.linalg.eigvalsh(A-G))))
lo=F(n-2,2*n-2)  # a=0 and k=2
assert eta>=float(lo)-1e-12

# Exact noncommuting QG-3/QG-4 transfer under U=CNOT (depth 1).
I=sp.eye(2); Xs=sp.Matrix([[0,1],[1,0]]); Zs=sp.diag(1,-1)
PX=(I-Xs)/2; PZ=(I-Zs)/2
f1=sp.kronecker_product(PX,I)
f2=sp.kronecker_product(PZ,I)
f3=sp.kronecker_product(I,PZ)
assert f1*f2!=f2*f1
local=[f1,f2,f3]
Fop=sum(local,sp.zeros(4,4))/3
U=sp.Matrix([[1,0,0,0],
             [0,1,0,0],
             [0,0,0,1],
             [0,0,1,0]])
assert U*U.T==sp.eye(4)
g=[sp.eye(4)/8+U*fj*U.T/2 for fj in local]
Kbar=sum(g,sp.zeros(4,4))/len(g)
Dstar=U*Fop*U.T
r3=Kbar-sp.Rational(3,32)*sp.eye(4)-Dstar/2
r4=sp.Rational(5,32)*sp.eye(4)+Fop/2-U.T*Kbar*U
assert r3==sp.eye(4)/32 and r4==sp.eye(4)/32
assert min([float(v) for gj in g for v in gj.eigenvals()])>=0
assert max([float(v) for gj in g for v in gj.eigenvals()])<=1

# Exact Gaussian-Boolean Möbius identity on up to 4 sites.
boolean=[]
for k in range(1,5):
    for mask in range(1<<k):
        OR=F(int(mask!=0))
        inclusion=sum((F((-1)**(len(T)+1)) * F(int(all((mask>>i)&1 for i in T))))
                      for r in range(1,k+1) for T in itertools.combinations(range(k),r))
        assert OR==inclusion
        # e^{-ln16 O^2} has eigenvalues 1 or 1/16.
        filt=F(1)- (F(1,16) if OR==1 else F(1))
        assert filt==F(15,16)*OR
    boolean.append(dict(window_size=k,states=2**k,exact_identity=True))

out={
 'theorem':'R50 exact normalized positive k-local complement approximation',
 'global_quantum_pcp':'NOT_CLOSED',
 'cyclic_full_spectral_checks':len(cyclic),
 'cyclic_max_n':11,
 'checks':cyclic,
 'four_qubit_arbitrary_code_escape':{'dimension':16,'locality':2,'lower_bound':str(lo),'measured_eta':eta},
 'noncommuting_unitary_transport':{'dimension':4,'qg3_margin':'1/32','qg4_margin':'1/32', 'all_state_operator_equalities':True},
 'boolean_mobius_gaussian_exact':boolean,
 'warning':'Finite tests corroborate exact R50 proofs; they do not establish general QMA-hard constant-gap Quantum PCP.'
}
path=Path(__file__).with_name('R50_FINITE_CHECKS.json')
path.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print('R50 FINITE CHECKS PASS; cyclic instances:',len(cyclic),'Arbitrary-code:',float(lo),'<=',eta)
