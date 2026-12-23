#!/usr/bin/env python3
"""R57 independent rational allocation and finite full-Hilbert-space checks.
The analytic proof for all N is R57_ADDITION.tex; tests are complementary.
"""
from fractions import Fraction as Q
from pathlib import Path
import json, random, math
import numpy as np
from r57_compile import compile_effects
from r56_compile import parse

I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1,-1]).astype(complex)
P1=(I2-Z)/2;PX=(I2+X)/2;PZ=(I2+Z)/2

def eigmin(A):
    return float(np.linalg.eigvalsh((A+A.conj().T)/2)[0])

def embed(mat,S,N):
    S=tuple(S);ns=tuple(i for i in range(N) if i not in S)
    dim=2**N;k=len(S)
    out=np.zeros((dim,dim),complex)
    for a in range(dim):
        for b in range(dim):
            if any(((a>>(N-1-i))&1)!=((b>>(N-1-i))&1) for i in ns):continue
            i=sum(((a>>(N-1-s))&1)<<(k-1-j) for j,s in enumerate(S))
            j=sum(((b>>(N-1-s))&1)<<(k-1-t) for t,s in enumerate(S))
            out[a,b]=mat[i,j]
    return out

def matrix_from_json(effect):
    return np.array([[float(Q(z[0]))+1j*float(Q(z[1])) for z in row] for row in effect['matrix']],complex)

def physical_instance(N,w0,w1):
    Ba_local=5/32*np.eye(4)+.5*np.kron(P1,I2)+(1/32)*np.kron(PX,P1)
    Bb_local=5/32*np.eye(4)+.5*np.kron(P1,I2)+(1/32)*np.kron(PZ,P1)
    Ba=embed(Ba_local,(0,1),N)
    Bb=embed(Bb_local,(0,2),N)
    K=float(w0)*Ba+float(w1)*Bb
    V=np.zeros((2**N,2),complex);V[0,0]=V[2**(N-1),1]=1
    C=3/32*np.eye(2**N)+.5*(V@P1@V.conj().T)
    Ulog=5/32*I2+.5*P1
    assert eigmin(K-C)>=1/16-1e-10
    assert eigmin(Ulog-V.conj().T@K@V)>=-1e-10
    assert np.linalg.norm(Ba@Bb-Bb@Ba)>1e-5
    terms=[]
    for support,w,A in (((0,1),w0,Ba_local),((0,2),w1,Bb_local)):
        terms.append({'support':list(support),'weight':str(w),
                      'matrix':[[[str(Q(str(float(z.real))).limit_denominator(10**6)),
                                  str(Q(str(float(z.imag))).limit_denominator(10**6))]
                                 for z in row] for row in A]})
    return {'N':N,'delta':'1/16','effects':terms},K,C,Ulog,V

report=[]
for N in (3,4,5):
    for w0 in (Q(7,19),Q(1,2),Q(11,31)):
        w1=1-w0
        src,K,C,Ulog,V=physical_instance(N,w0,w1)
        out=compile_effects(src)
        M=out['M'];R=out['fractional_remainder_integer']
        compiled=sum((e['multiplicity']/M)*embed(matrix_from_json(e),e['support'],N) for e in out['effects'])
        error=K-compiled
        loss=Q(R,M)
        assert eigmin(error)>=-1e-11
        assert eigmin(float(loss)*np.eye(2**N)-error)>=-1e-11
        assert eigmin(compiled-C)>=float(Q(out['certified_full_state_soundness_margin']))-1e-10
        assert eigmin(Ulog-V.conj().T@compiled@V)>=-1e-10
        assert all(np.linalg.norm(matrix_from_json(e))>1e-12 for e in out['effects'])
        if w0==Q(7,19) and N==3:
            assert M==256 and R==1
            assert out['floor_counts']==[94,161]
            assert Q(out['certified_full_state_soundness_margin'])==Q(15,256)
        report.append({'N':N,'weights':[str(w0),str(w1)],'M':M,'R':R,
                       'floor_counts':out['floor_counts'],
                       'certificate_margin':out['certified_full_state_soundness_margin'],
                       'full_state_min_eigen':eigmin(compiled-C),
                       'encoded_completeness_min_eigen':eigmin(Ulog-V.conj().T@compiled@V),
                       'noncommutative':True})
# Pure combinatorial/all-N rational checks, independent of floating matrices.
rng=random.Random(57)
quota=0
for h in range(1,15):
    for _ in range(90):
        raw=[Q(rng.randint(1,100),rng.randint(1,50)) for _ in range(h)]
        total=sum(raw,Q(0));w=[v/total for v in raw]
        M=rng.randint(1,1200)
        q=[(M*x).__floor__() for x in w]
        R=M-sum(q)
        assert 0<=R<=h-1
        assert sum((M*x-v for x,v in zip(w,q)),Q(0))==R
        assert Q(R,M)<=Q(h-1,M)
        quota+=1
# Exact sharpness of norm loss in a diagonal one-local family.
sharp=[]
for h in range(2,13):
    for r in range(1,h):
        M=4*h+r
        w=Q(1,h)
        q=(M*w).__floor__()
        R=M-h*q
        assert R==r
        assert sum((w-Q(q,M) for _ in range(h)),Q(0))==Q(R,M)
        sharp.append((h,r))
result={'version':'R57','date_kst':'2026-11-19',
        'full_matrix_noncommuting_scenarios':report,
        'exact_rational_quota_tests':quota,
        'exact_sharpness_parameter_cases':len(sharp),
        'new_margin_fraction':'15/16',
        'old_R56_margin_fraction':'43/80',
        'general_quantum_pcp':'NOT CLOSED'}
Path(__file__).with_name('R57_FINITE_CHECKS.json').write_text(json.dumps(result,indent=2)+'\n')
print('R57 PASS:',len(report),'noncommuting full-space cases;',quota,'rational allocations;',len(sharp),'sharp cases')
print('R57 3q (7/19,12/19):',report[0])
