#!/usr/bin/env python3
"""R56 deterministic rational support aggregation and full-state audit.
Analytic all-N proof: R56_ADDITION.tex. Finite tests are ancillary.
"""
from __future__ import annotations
from fractions import Fraction as Q
from collections import defaultdict
from pathlib import Path
import json, math, random
import numpy as np

I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1,-1]).astype(complex)


def tensor(*ops):
    out=np.array([[1.]],complex)
    for op in ops: out=np.kron(out,op)
    return out

def eigmin(A):
    A=(A+A.conj().T)/2
    return float(np.linalg.eigvalsh(A)[0])

def local_embed(mat, sites, N):
    """Place 2^|sites| local matrix in global tensor order. Small tests only."""
    sites=tuple(sites)
    k=len(sites)
    if k==0:
        return complex(mat[0,0])*np.eye(2**N)
    assert k<=N
    dim=2**N
    out=np.zeros((dim,dim),complex)
    non=tuple(i for i in range(N) if i not in sites)
    for a in range(dim):
        for b in range(dim):
            if any(((a >> (N-1-i))&1) != ((b >> (N-1-i))&1) for i in non):
                continue
            ai=sum(((a>>(N-1-i))&1)<<(k-1-j) for j,i in enumerate(sites))
            bi=sum(((b>>(N-1-i))&1)<<(k-1-j) for j,i in enumerate(sites))
            out[a,b]=mat[ai,bi]
    return out

def aggregate(terms):
    """terms: (rational weight, tuple(sites), local complex ndarray)."""
    sums={}
    weights=defaultdict(lambda:Q(0))
    for weight,S,mat in terms:
        assert weight>=0
        weights[S]+=weight
        if S not in sums: sums[S]=np.zeros_like(mat)
        sums[S]+=float(weight)*mat
    assert sum(weights.values(),Q(0))==Q(1)
    return [(S,weights[S],sums[S]/float(weights[S])) for S in sorted(weights) if weights[S]>0]

def allocate(weights,M):
    q=[(M*w).numerator//(M*w).denominator for w in weights]
    residues=[M*w-qx for w,qx in zip(weights,q)]
    r=M-sum(q)
    rank=sorted(range(len(weights)),key=lambda i:(-residues[i],i))
    for j in rank[:r]: q[j]+=1
    assert sum(q)==M
    rho=sum((abs(Q(c,M)-w) for c,w in zip(q,weights)),Q(0))
    assert rho<=Q(len(weights),M)
    return q,rho

def scenario(N, w0, w1):
    """Two genuinely noncommuting 2-local effects; F nonconstant."""
    assert N>=3 and w0+w1==1
    P1=(I2-Z)/2
    PX=(I2+X)/2
    PZ=(I2+Z)/2
    fullI=np.eye(2**N,dtype=complex)
    Ffull=local_embed(P1,(0,),N)
    Qa=local_embed(P1,(1,),N)
    Qb=local_embed(P1,(2,),N)
    Xp=local_embed(PX,(0,),N)
    Zp=local_embed(PZ,(0,),N)
    Ba=5/32*fullI+.5*Ffull+(1/32)*Qa@Xp
    Bb=5/32*fullI+.5*Ffull+(1/32)*Qb@Zp
    assert eigmin(Ba)>-1e-10 and eigmin(fullI-Ba)>-1e-10
    assert eigmin(Bb)>-1e-10 and eigmin(fullI-Bb)>-1e-10
    comm=np.linalg.norm(Ba@Bb-Bb@Ba)
    assert comm>1e-5
    # Explicit *local* matrices and multiple terms per support.
    Ba_local=5/32*np.eye(4)+.5*np.kron(P1,I2)+(1/32)*np.kron(PX,P1)
    Bb_local=5/32*np.eye(4)+.5*np.kron(P1,I2)+(1/32)*np.kron(PZ,P1)
    assert np.linalg.norm(local_embed(Ba_local,(0,1),N)-Ba)<1e-12
    assert np.linalg.norm(local_embed(Bb_local,(0,2),N)-Bb)<1e-12
    terms=[(w0*Q(1,7),(0,1),Ba_local),
           (w0*Q(6,7),(0,1),Ba_local),
           (w1*Q(1,4),(0,2),Bb_local),
           (w1*Q(3,4),(0,2),Bb_local)]
    grouped=aggregate(terms)
    assert len(grouped)==2
    K=sum(float(w)*local_embed(B,( *S, ),N) for S,w,B in grouped)
    assert np.linalg.norm(K-(float(w0)*Ba+float(w1)*Bb))<1e-12
    # V: append |0> on all ancillas, tau=|0> on logical;
    # exact decoder D_tau has dual D_tau^*(F)=V F V^dagger.
    V=np.zeros((2**N,2),complex)
    V[0,0]=V[2**(N-1),1]=1
    Flog=P1
    dualF=V@Flog@V.conj().T
    C=3/32*fullI+.5*dualF
    Ulog=5/32*I2+.5*Flog
    delta=Q(1,16)
    assert eigmin(K-C)>=float(delta)-1e-10
    assert eigmin(Ulog-V.conj().T@K@V)>-1e-10
    h=len(grouped)
    M=math.ceil(16*h/float(delta))
    counts,rho=allocate([w for _,w,_ in grouped],M)
    eta=Q(32,5)*rho
    assert eta<=Q(1,40)
    Kint=sum(float(Q(c,M))*local_embed(B,S,N) for c,(S,w,B) in zip(counts,grouped))
    assert np.linalg.norm(Kint-K,ord=2)<=float(rho)+1e-11
    Km=(1-float(eta))*Kint
    bound=delta-Q(37,5)*rho
    assert bound>=Q(43,80)*delta
    s_margin=eigmin(Km-C)
    c_margin=eigmin(Ulog-V.conj().T@Km@V)
    assert s_margin>=float(bound)-1e-10,(s_margin,float(bound))
    assert c_margin>=-1e-10
    return {'N':N,'unique_supports':h,'M':M,'weights':[str(w) for _,w,_ in grouped],
            'counts':counts,'rational_rho':str(rho),'eta':str(eta),
            'noncommutative_commutator_norm':comm,
            'certified_rational_margin':str(bound),
            'soundness_margin_numeric':s_margin,'completeness_margin_numeric':c_margin,
            'input_completeness_saturated':bool(abs(eigmin(Ulog-V.conj().T@K@V))<1e-10)}

random.seed(56)
results=[]
for N in (3,4,5):
    for w in ((Q(7,19),Q(12,19)),(Q(1,2),Q(1,2)),(Q(11,31),Q(20,31))):
        results.append(scenario(N,*w))
# Exact largest-remainder combinatorial coverage.
count=0
for h in range(1,11):
    for _ in range(70):
        ws=[Q(random.randint(1,100),random.randint(1,17)) for i in range(h)]
        sm=sum(ws,Q(0));ws=[w/sm for w in ws]
        M=random.randint(1,500)
        counts,rho=allocate(ws,M)
        assert rho<=Q(h,M)
        for c,w in zip(counts,ws): assert abs(Q(c,M)-w)<=Q(1,M)
        count+=1
# R55 target-constant equality.
assert Q(1,16)-Q(1,16)*Q(1,16)-Q(2,5)*Q(1,16)==Q(43,80)*Q(1,16)
assert Q(2,5)*Q(5,32)==Q(1,16)
report={'version':'R56','date_kst':'2026-11-19',
        'theorem':'deterministic exact-rational support grouping and quota allocation',
        'term_count':'ceil(16 h / delta)',
        'input_delta':'1/16','target_soundness_fraction':'43/80',
        'randomized_requirement':'none',
        'full_matrix_scenarios':results,
        'rational_quota_random_finite_tests':count,
        'genuinely_noncommuting':'verified >0 commutator, each local effect 2-local',
        'full_state_soundness_verification':'PASS',
        'saturated_completeness_verification':'PASS',
        'general_quantum_pcp':'NOT CLOSED'}
Path(__file__).with_name('R56_FINITE_CHECKS.json').write_text(json.dumps(report,indent=2))
print('R56 PASS: %d full-matrix scenarios, %d exact quota allocations' % (len(results),count))
for t in results[:3]: print(t)
