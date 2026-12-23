"""Independent saved-certificate checker. No SDP search or numerical eigensolver.
Uses rational Fourier coefficients and rational LDL on the strict Gram margin.
"""
from r006_ifc import *
from fractions import Fraction as F
from itertools import product
from math import sqrt as math_sqrt
from collections import defaultdict
zero=(0,0,0); B=[]
for j in range(6):
    for e in E:
        if j<3 and e==zero:continue
        B.append((j,[(e,1)] if j>=3 else [(e,1),(zero,-1)]))
N=len(B); pairs=[(i,j) for i in range(N) for j in range(i,N)]
rows=json.loads((ROOT/'r006_gram_certificates.json').read_text()); assert len(rows)==2
results=[]
for row in rows:
    co,res=parse(row['artifact'],row['sha256']); assert row['asr_residual']==str(res)
    Q=np.zeros((N,N),dtype=object)
    assert row['gram_size']==N and len(row['Q_upper'])==len(pairs)
    for (i,j),v in zip(pairs,row['Q_upper']): Q[i,j]=Q[j,i]=F(v)
    calc=defaultdict(lambda:np.zeros((6,6),object))
    for a,(j,L) in enumerate(B):
        for b,(k,U) in enumerate(B):
            for e,s in L:
                for f,t in U:calc[tuple(v-u for u,v in zip(e,f))][j,k]+=s*t*Q[a,b]
    assert set(calc)<=set(R)
    assert all(np.array_equal(calc[r],S.T@co[r]@S) for r in R)
    eps=F(row['exact_lower_bound']); assert eps>0
    p=ldlt(Q-eps*np.eye(N,dtype=int)); assert len(p)==N and all(x>0 for x in p)
    norm=max(sum(abs(x) for x in line) for line in Q)
    # |D(q)| <= ||Q||*||B||^2/2; B acoustic squared norm <= 7*4, optical=8.
    # Exact coarser upper bound uses max Fourier row sum, usually much tighter.
    upper=max(sum(abs(c[i,j]) for c in co.values() for j in range(6)) for i in range(6))
    trace=sum(co[zero][i,i] for i in range(6)); assert trace>0
    # ZPE bounds (dimensionless trace sqrt of force matrix).  M=upper, sqrt(x)>=x/sqrt(M), Cauchy upper.
    lower=float(trace)/math_sqrt(float(upper)); high=math_sqrt(6*float(trace))
    result={'artifact':row['artifact'],'coefficient_equalities':27*36,'positive_LDL_pivots':len(p),'eps':str(eps),'min_pivot_approx':float(min(p)),'Q_rowsum_bound':str(norm),'force_matrix_upper':str(upper),'average_trace':str(trace),'ZPE_force_trace_sqrt_interval_approx':[lower,high]}
    results.append(result);print(result)
(ROOT/'r006_gram_verification.json').write_text(json.dumps(results,indent=2)+'\n')
