#!/usr/bin/env python3
"""Finite independent checks for the Dec 13 collective-localization audit.
Uses Python fractions and NumPy only; no external solver. Exact tests and
floating-point cross-checks are reported separately. No QMA oracle is called.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json, math, platform, sys
import numpy as np

OUT=Path(__file__).parent
ZERO=Q(0); ONE=Q(1); HALF=Q(1,2)
def clock(T,t): return (1,)*t+(0,)*(T-t)
def add(d,key,v): d[key]=d.get(key,ZERO)+v

def gate(t,w,adj=False):
    a,b=w
    if t==1:
        U=((Q(4,5),Q(-3,5)),(Q(3,5),Q(4,5)))
        return [((s,b), U[a][s] if adj else U[s][a]) for s in (0,1)]
    if t==2: return [((a,b^a),ONE)]
    return [(w,ONE)]

def advance(t,state):
    out={}
    for w,x in state.items():
        for v,c in gate(t,w): add(out,v,c*x)
    return out

def physical_trial(T):
    """Unnormalized sparse state, in the actual physical computational basis."""
    out={}; work={(0,0):ONE}
    for t in range(T+1):
        if t: work=advance(t,work)
        for w,x in work.items():
            if x and min(t,T-t): out[clock(T,t)+w]=x*min(t,T-t)
    return out

def energy_prop(T,t,psi):
    """Apply physical clock projector with classical boundary sentinels.
    Does not use the unwound vector-difference formula being checked.
    """
    out={}
    for key,x in psi.items():
        c=key[:T]; w=key[T:]
        left=1 if t==1 else c[t-2]
        right=0 if t==T else c[t]
        if left!=1 or right!=0: continue
        add(out,key,HALF*x)
        nxt=list(c); nxt[t-1]^=1; nxt=tuple(nxt)
        for work,amp in gate(t,w,adj=(c[t-1]==1)):
            add(out,nxt+work,-HALF*x*amp)
    return sum(x*out.get(key,ZERO) for key,x in psi.items())

clock_count=0; clock_records=[]
for T in range(2,33):
    psi=physical_trial(T)
    S=sum(x*x for x in psi.values())
    formula=Q(T*(T*T+(2 if T%2==0 else -1)),12)
    assert S==formula
    prop=[]
    for t in range(1,T+1):
        actual=energy_prop(T,t,psi)/S
        expected=Q((min(t,T-t)-min(t-1,T-t+1))**2,2)/S
        assert actual==expected
        prop.append(actual); clock_count+=1
    for j in range(T-1):
        assert sum(x*x for key,x in psi.items() if key[j:j+2]==(0,1))==0
        clock_count+=1
    for a in (0,1):
        assert sum(x*x for key,x in psi.items() if key[0]==0 and key[T+a]==1)==0
        clock_count+=1
    assert sum(x*x for key,x in psi.items() if key[T-1]==1 and key[-1]==0)==0
    clock_count+=1
    assert max(prop)==Q(1,2)/S and max(prop)<=Q(8,T**3)
    M=2*T+2; g=8; R=16*g*(g+1)*M*T*(T+1)
    ell=Q(1,16*T*(T+1)*M); delta=2*ell/(g*(g+1))
    assert R*delta==2
    clock_records.append(dict(T=T,S=str(S),maximum_per_term=str(max(prop)),normalized_R62_lower=str(ell),certified_copies=R,amplified_lower='1/256'))
for T in range(2,1001):
    S=sum(min(t,T-t)**2 for t in range(T+1))
    assert 12*S==T*(T*T+(2 if T%2==0 else -1))
    assert 16*S>=T**3

# Exact local-support projector arithmetic.
def eye(n): return np.array([[ONE if i==j else ZERO for j in range(n)] for i in range(n)],dtype=object)
def zmat(n,m): return np.full((n,m),ZERO,dtype=object)
def eq(a,b): return np.array_equal(a,b)
def inverse(A):
    n=A.shape[0]; M=[list(A[i])+list(eye(n)[i]) for i in range(n)]
    for j in range(n):
        p=next(i for i in range(j,n) if M[i][j])
        M[p],M[j]=M[j],M[p]
        x=M[j][j]; M[j]=[v/x for v in M[j]]
        for i in range(n):
            if i==j: continue
            x=M[i][j]
            if x: M[i]=[v-x*w for v,w in zip(M[i],M[j])]
    return np.array([row[n:] for row in M],dtype=object)
def rank(A):
    M=[list(row) for row in A]; r=0
    for j in range(A.shape[1]):
        p=next((i for i in range(r,A.shape[0]) if M[i][j]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        x=M[r][j]; M[r]=[v/x for v in M[r]]
        for i in range(r+1,A.shape[0]):
            x=M[i][j]
            if x: M[i]=[v-x*w for v,w in zip(M[i],M[r])]
        r+=1
        if r==A.shape[0]: break
    return r

def support(A):
    ids=[]; r=0
    for j in range(A.shape[1]):
        new=rank(A[:,ids+[j]])
        if new>r: ids.append(j); r=new
    if not ids: return zmat(A.shape[0],A.shape[0])
    C=A[:,ids]; return C@inverse(C.T@C)@C.T

def bits(n): return list(product((0,1),repeat=n))
def index(x): return sum(b<<(len(x)-1-j) for j,b in enumerate(x))
def trace_out(P,n,S):
    S=tuple(S); C=tuple(i for i in range(n) if i not in S)
    ans=zmat(2**len(S),2**len(S))
    for x in bits(n):
        for y in bits(n):
            if any(x[i]!=y[i] for i in C): continue
            ans[index(tuple(x[i] for i in S)),index(tuple(y[i] for i in S))]+=P[index(x),index(y)]
    return ans

def embed(A,n,S):
    S=tuple(S); C=tuple(i for i in range(n) if i not in S); ans=zmat(2**n,2**n)
    for x in bits(n):
        for y in bits(n):
            if any(x[i]!=y[i] for i in C): continue
            ans[index(x),index(y)]=A[index(tuple(x[i] for i in S)),index(tuple(y[i] for i in S))]
    return ans

def outer(v):
    a=np.array(v,dtype=object); return np.outer(a,a)
P0=outer([ONE,ZERO]); P1=outer([Q(3,5),Q(4,5)])
Bell=outer([ONE,ZERO,ZERO,ONE])/2
Parity=np.diag(np.array([ONE,ZERO,ZERO,ONE],dtype=object))
Ent=outer([Q(3,5),ZERO,ZERO,Q(4,5)])
contexts=[[(2,Bell),(1,P1),(1,P0)],[(2,Parity),(2,Ent)],[(1,P0),(1,P1),(2,Parity)]]
support_count=0; partial_count=0; floating_count=0; min_float=0.0
for factors in contexts:
    n=sum(f[0] for f in factors); P=np.array([[ONE]],dtype=object); blocks=[]; pos=0
    for length,Pi in factors:
        assert eq(Pi@Pi,Pi); P=np.kron(P,Pi); blocks.append(tuple(range(pos,pos+length))); pos+=length
    for size in range(1,n+1):
      for S in combinations(range(n),size):
        # Direct reduction of the complete product, independent of factorized formula.
        R=support(trace_out(P,n,S)); A=eye(2**n)-embed(R,n,S)
        assert eq(A@A,A) and eq(A.T,A) and eq(A@P,zmat(2**n,2**n))
        R_factor=eye(2**n); upper=zmat(2**n,2**n)
        for (length,Pi),block in zip(factors,blocks):
            touched=tuple(i for i in block if i in S)
            if not touched: continue
            sub=tuple(block.index(i) for i in touched)
            Ri=support(trace_out(Pi,length,sub))
            diff=eye(2**length)-embed(Ri,length,sub)
            assert eq(diff@diff,diff) and eq(diff@Pi,zmat(2**length,2**length))
            partial_count+=1
            R_factor=R_factor@embed(Ri,n,touched)
            upper+=embed(eye(2**length)-Pi,n,block)
        assert eq(A,eye(2**n)-R_factor)
        support_count+=1
        # Floating-point check only; analytic inequality follows from commuting projections.
        smallest=float(np.linalg.eigvalsh(np.asarray(upper-A,dtype=float))[0])
        min_float=min(min_float,smallest); assert smallest>=-1e-10; floating_count+=1

# Exact one-qubit approximate completeness inequality with coherent off-diagonal effects.
robust_count=0
vecs=[(Q(1-i*i,1+i*i),Q(2*i,1+i*i)) for i in range(-8,9)]
for a,b in vecs:
    for c,d in vecs:
        assert a*a+b*b==1 and c*c+d*d==1
        xi=a*a; u=d*d; lhs=(a*c+b*d)**2
        remainder=lhs-xi-u
        assert remainder<=0 or remainder**2<=4*xi*u
        robust_count+=1

# Rank-one tensor-product amplification: exact rational ground energy from overlap.
rankone=[]; dense_count=0; max_dense_error=0.0
for n in range(2,41):
    c=Q(n*n-1,n*n+1); s=Q(2*n,n*n+1)
    assert c*c+s*s==1
    R=n*n; amplified=(1-c**R)/2
    assert amplified>=Q(1,4)
    rankone.append(dict(n=n,copies=R,amplified_energy_float=float(amplified),raw_bound_k1=str(1-c*c)))
    if n<=6:
        for r in range(1,5):
            A=np.array([[ONE]],dtype=object); B=A.copy()
            for _ in range(r): A=np.kron(A,P0); B=np.kron(B,outer([c,s]))
            F=eye(2**r)-(A+B)/2
            actual=float(np.linalg.eigvalsh(np.asarray(F,dtype=float))[0]); exact=float((1-c**r)/2)
            err=abs(actual-exact); assert err<1e-12; max_dense_error=max(max_dense_error,err); dense_count+=1

report=dict(status='PASS',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()),exact=dict(physical_clock_term_expectations=clock_count,history_norm_formula_T2_to_1000=999,reduced_support_factorization=support_count,partial_support_projection_inclusions=partial_count,approximate_completeness_scalar=robust_count,rank_one_amplification_certificates=len(rankone)),floating_crosschecks=dict(local_operator_inequalities=floating_count,minimum_eigenvalue_observed=min_float,rank_one_dense_spectra=dense_count,max_abs_energy_error=max_dense_error,tolerance_local=1e-10,tolerance_spectra=1e-12),physical_clock_records=clock_records,rank_one_records=rankone,limitations=['Finite exact tests are not a general Quantum PCP proof.','No dense matrix was constructed at the enormous polynomial-copy FK amplification sizes; their bounds are analytic.','No GitHub actions or external specialist solvers used.','No historical manuscript proof re-certification.'])
(OUT/'collective_checks.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({key:report[key] for key in ['status','exact','floating_crosschecks']},indent=2))
