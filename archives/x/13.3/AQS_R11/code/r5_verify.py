#!/usr/bin/env python3
"""Exact local generator tomography and finite-design certificates (not hardware fits)."""
from itertools import product, combinations
from fractions import Fraction as F
from pathlib import Path
import json, platform
import sympy as s

ROOT=Path(__file__).resolve().parents[1]
I=s.I; P={'I':s.eye(2),'X':s.Matrix([[0,1],[1,0]]),'Y':s.Matrix([[0,-I],[I,0]]),'Z':s.diag(1,-1)}
def kronword(w): return s.kronecker_product(*(P[c] for c in w)) if len(w)>1 else P[w]
N=3; D=2**N
words=[''.join(w) for w in product('IXYZ',repeat=N) if 1<=sum(c!='I' for c in w)<=2]
h={w:s.Rational(((-1)**i)*(i+1),100) for i,w in enumerate(words)}
H=sum((v*kronword(w) for w,v in h.items()),s.zeros(D))
z=[kronword('I'*i+'Z'+'I'*(N-1-i)) for i in range(N)]
C=s.Matrix([[5,1+I,-1+I],[1-I,6,2-I],[-1-I,2+I,7]])/100
# Strict diagonal dominance certificate by |a+ib| <= |a|+|b|.
assert all(C[i,i]>sum(abs(s.re(C[i,j]))+abs(s.im(C[i,j])) for j in range(N) if j!=i) for i in range(N))
K=sum((C[i,j]*z[j]*z[i] for i,j in product(range(N),repeat=2)),s.zeros(D))
def L(r):
    return (-I*(H*r-r*H)+sum((C[i,j]*z[i]*r*z[j] for i,j in product(range(N),repeat=2)),s.zeros(D))-(K*r+r*K)/2).applyfunc(s.expand)

def reduced_choi(S):
    R=tuple(i for i in range(N) if i not in S); d=2**len(S); q=2**len(R)
    def joint(a,b):
        bits=[0]*N
        for k,i in enumerate(S):bits[i]=(a>>(len(S)-1-k))&1
        for k,i in enumerate(R):bits[i]=(b>>(len(R)-1-k))&1
        return sum(v<<(N-1-i) for i,v in enumerate(bits))
    J=s.zeros(d*d)
    for a,b in product(range(d),repeat=2):
        E=s.zeros(D)
        for r in range(q):E[joint(a,r),joint(b,r)]=s.Rational(1,q)
        M=L(E)
        for x,y in product(range(d),repeat=2):
            J[x*d+a,y*d+b]=sum(M[joint(x,r),joint(y,r)] for r in range(q))/d
    J=J.applyfunc(s.expand)
    assert J==J.H
    assert all(sum(J[x*d+a,x*d+b] for x in range(d))==0 for a,b in product(range(d),repeat=2))
    def vec(w):
        M=kronword(w)
        return s.Matrix([M[x,a] for x,a in product(range(d),repeat=2)]) # no sqrt; divide d in inner product
    def elt(w,v):return s.expand((vec(w).H*J*vec(v))[0]/d)
    ident='I'*len(S); hcount=ccount=0
    for w in product('IXYZ',repeat=len(S)):
        w=''.join(w)
        if w==ident:continue
        full=['I']*N
        for j,i in enumerate(S):full[i]=w[j]
        assert -s.im(elt(w,ident))==h[''.join(full)]
        hcount+=1
    for i,j in product(range(len(S)),repeat=2):
        a=list(ident);b=list(ident);a[i]='Z';b[j]='Z'
        assert elt(''.join(a),''.join(b))==C[S[i],S[j]]
        ccount+=1
    return {'sites_0_based':list(S),'hamiltonian_checks':hcount,'kossakowski_complex_entries':ccount,'choi_trace_preserving':True}

# Deterministic absolute-loss design. Every pair of nonadaptive binary tests
# has at least one indistinguishable pair. Uniform-prior Bayes lower bound.
T=[(0,0,1,1),(0,1,0,0),(0,0,0,1)]
risks=[]
for a,b in product(range(3),repeat=2):
    groups={}
    for h0 in range(4):groups.setdefault((T[a][h0],T[b][h0]),[]).append(h0)
    risk=sum((sum(abs(F(x)-F(g[(len(g)-1)//2])) for x in g) for g in groups.values()),F(0))/4
    assert risk>=F(1,4)
    risks.append({'tests':[a,b],'uniform_prior_min_abs_risk':str(risk)})
# Randomize AB / AC; exact risk 1/4 in each of four hypotheses.
for h0 in range(4):
    es=[]
    for b in [1,2]:
        g=[x for x in range(4) if (T[0][x],T[b][x])==(T[0][h0],T[b][h0])]
        es.append(abs(F(h0)-F(min(g)+max(g),2)))
    assert sum(es,F(0))/2==F(1,4)
    b=1 if T[0][h0]==0 else 2
    assert len([x for x in range(4) if (T[0][x],T[b][x])==(T[0][h0],T[b][h0])])==1

# Sharp two-sample derivative radius: exact adversarial pair, identical data y=0.
t=F(1,10);d0=F(1,100);dt=F(1,50);M=F(3)
r=(d0+dt)/t+M*t/2
f=lambda x:-d0+r*x-M*x*x/2
assert f(0)==-d0 and f(t)==dt and r==F(9,20)

# Archived real-data R4 batch totals (not a new raw decode). No axis or independence inferred.
a=json.loads((ROOT/'data/r4_experimental_aggregates.json').read_text());batch=[]
for row,bs in zip(a['rows'],a['batch_staggered_sums']):
    assert len(bs)==20 and sum(bs)==row[2]
    vals=[F(x,2550) for x in bs];mu=sum(vals,F(0))/20
    # sample variance is descriptive only
    variance=sum((x-mu)**2 for x in vals)/19
    batch.append({'time_ms':row[0],'mean':str(mu),'batch_min':str(min(vals)),'batch_max':str(max(vals)),'sample_variance':str(variance)})

out={'provenance':'Local SymPy exact rational/complex matrix operations; archived R4 public aggregates only; synthetic generator and tests are not apparatus estimates.',
'python':platform.python_version(),'sympy':s.__version__,'generator_N':N,'independent_real_parameters':len(h)+N*N,
'local_choi':[reduced_choi(S) for k in [1,2] for S in combinations(range(N),k)],
'51_ion_parameter_counts':{'H':3*51+9*51*50//2,'C':51**2,'total':3*51+9*51*50//2+51**2},
'nonadaptive_design':risks,'optimal_nonadaptive_risk':'1/4','optimal_adaptive_risk':'0','two_sample_derivative_radius':str(r),'batch_descriptive':batch}
(ROOT/'data/r5_exact_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['batch_descriptive','nonadaptive_design']},indent=2))
