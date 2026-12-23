"""Exact finite algebra checks, not a proof of arbitrary-size QPCP.
Requires numpy, sympy. No external solver. Run from any directory.
"""
import itertools as it
from fractions import Fraction as F
from pathlib import Path
import json, math
import numpy as np
import sympy as s

rng=np.random.default_rng(271126)
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Z=s.diag(1,-1)
kron=s.kronecker_product
P=[(I+X)/2,(I+Z)/2,(I-X)/2,(I-Z)/2]
counts={}; minima=[]
def inc(k,n=1): counts[k]=counts.get(k,0)+n

def embed(A, i, m): return kron(*[A if j==i else s.eye(A.rows) for j in range(m)]) if m>1 else A

def swap(d,m,i,j):
    out=s.zeros(d**m)
    for z in range(d**m):
        v=[]; x=z
        for _ in range(m): v.append(x%d); x//=d
        v=v[::-1]; v[i],v[j]=v[j],v[i]
        y=0
        for t in v: y=y*d+t
        out[y,z]=1
    return out

def psd(M):
    # Exact positive semidefinite Schur elimination, including zero pivots.
    M=s.Matrix(M)
    assert M==M.conjugate().T
    while M.rows:
        p=s.simplify(M[0,0]); assert p.is_nonnegative is True, p
        if p==0:
            assert all(x==0 for x in M[1:,0]); M=M[1:,1:]
        else:
            v=M[1:,0]; M=M[1:,1:]-v*v.conjugate().T/p
    return True

# Integer-vector exact statewise test: multiply U, B, decoder pullback by
# their denominators to avoid any floating arithmetic in inequalities.
def int_repr(M):
    den=s.ilcm(*[s.denom(x) for x in M]) if len(M)>1 else s.denom(M[0]);
    return np.array(M*den,dtype=np.int64),int(den)
def expectation(rep,re,im):
    a,den=rep; num=int(re @ a @ re + im @ a @ im)
    return F(num, den*int(re@re+im@im))
for m,edges,gamma in [(2,[(0,1)],F(2)),(3,list(it.combinations(range(3),2)),F(3,2)),(4,[(0,1),(1,2),(2,3),(0,3)],F(1)),(4,list(it.combinations(range(4),2)),F(4,3)),(6,[(i,(i+1)%6) for i in range(6)],F(1,2))]:
    d=2; D=d**m; ident=s.eye(D)
    terms=[P[j%4] for j in range(m)]
    source=sum(terms,s.zeros(d))/m
    U=sum((embed(A,i,m) for i,A in enumerate(terms)),s.zeros(D))/m
    B=sum(((ident-swap(d,m,i,j))/2 for i,j in edges),s.zeros(D))/len(edges)
    pull=sum((embed(source,i,m) for i in range(m)),s.zeros(D))/m
    reps=[int_repr(M) for M in (U,B,pull)]
    # Check the polynomialized nonlinear bound for genuinely complex vectors.
    for _ in range(300):
        re=rng.integers(-5,6,D); im=rng.integers(-5,6,D)
        if not (re@re+im@im): continue
        u,e,f=(expectation(r,re,im) for r in reps)
        assert u>=0 and 0<=e<=1 and 0<=f<=1
        assert f<=u or (f-u)**2<=8*e/gamma
        inc('exact_complex_state_inequalities')
    # Source b=1/8 works for every chosen case; prove by exact elimination.
    b=s.Rational(1,8); assert psd(source-b*s.eye(d)); inc('exact_source_psd')
    bound=s.Rational(gamma.numerator,gamma.denominator)*b*b/16
    K=(U+B)/2
    assert psd(K-bound*ident); inc('exact_full_register_psd')
    # Young-linearized all-state decoder inequality, not just a sample check.
    tau=s.Rational(1,8)
    assert psd(U+2/(s.Rational(gamma.numerator,gamma.denominator)*tau)*B-pull+tau*ident)
    inc('exact_linear_decoder_psd')
    # numerical spectra are only illustrations
    minima.append(dict(registers=m,dimension=D,edges=len(edges),gamma=str(gamma),
        source_min=float(np.linalg.eigvalsh(np.array(source,dtype=float))[0]),
        register_min=float(np.linalg.eigvalsh(np.array(K,dtype=float))[0]),bound=str(bound)))

# Exact flagged clipping for noncommuting contexts with disjoint factors.
sets=[[(I-Z)/2,(I-Z)/2],[(I+X)/2,(I+X)/2]]
S=[]; R=[]
for a,b in sets:
    S.append(kron(a,I)+kron(I,b)); R.append(s.eye(4)-kron(I-a,I-b))
    assert psd(S[-1]-R[-1]) and psd(2*R[-1]-S[-1]); inc('exact_or_order',2)
assert R[0]*R[1]!=R[1]*R[0]
source=(R[0]+R[1])/2
for flags in it.product(range(2),repeat=2):
    K=sum((S[j] if f==0 else s.eye(4) for j,f in enumerate(flags)),s.zeros(4))/4
    assert psd(K-source/2); inc('exact_flag_sectors')
    if flags==(0,0): assert psd(source-K); inc('exact_clean_flag_upper')
# For a single context, all nonzero patterns have exact minimum flag energy 1/L.
for L in range(1,12):
    for v in range(L+1):
        assert min(F(v,L),F(1,L))==F(int(v>0),L)
        inc('exact_single_context_clipping')

# Global coordinate parity, and honest entangled-state cost.
for n in range(2,6):
    for keep in it.chain.from_iterable(it.combinations(range(n),r) for r in range(n)):
        counts_by_parity=[{},{}]
        for bits in it.product(range(2),repeat=n):
            k=tuple(bits[i] for i in keep); dd=counts_by_parity[sum(bits)%2]
            dd[k]=dd.get(k,0)+1
        assert counts_by_parity[0]==counts_by_parity[1]; inc('exact_parity_marginals')
# Bell state on each register, two copies. 1/2 amplitude on four strings.
psi=s.zeros(16,1)
for bits in [(0,0,0,0),(0,0,1,1),(1,1,0,0),(1,1,1,1)]:
    idx=sum(b*2**(3-i) for i,b in enumerate(bits)); psi[idx]=s.Rational(1,2)
S0=swap(2,4,0,2); S1=swap(2,4,1,3)
assert S0*S1==S1*S0
assert (psi.T*(s.eye(16)-S0*S1)*psi)[0]==0
for A in (S0,S1): assert (psi.T*(s.eye(16)-A)*psi)[0]/2==s.Rational(1,4); inc('exact_bell_swap_checks')

# The three-qubit swap pair: identify the reducing 2D subspace exactly.
P12=(s.eye(8)-swap(2,3,0,1))/2; P23=(s.eye(8)-swap(2,3,1,2))/2
v=s.zeros(8,1); w=s.zeros(8,1)
v[4]=1/s.sqrt(2);v[2]=-1/s.sqrt(2);w[2]=1/s.sqrt(2);w[1]=-1/s.sqrt(2)
assert (v.T*w)[0]==-s.Rational(1,2)
z=s.simplify((w+v/2)*2/s.sqrt(3)); V=v.row_join(z)
assert s.simplify(V.T*V)==s.eye(2)
A=s.simplify(V.T*P12*V); C=s.simplify(V.T*P23*V)
assert s.simplify(P12*V-V*A)==s.zeros(8,2); assert s.simplify(P23*V-V*C)==s.zeros(8,2)
assert s.simplify(s.trace(A*C))==s.Rational(1,4)
# Construct the optimal two-observable POVM in the reducing span.
Ap=2*A-I; Cp=2*C-I; c=s.Rational(1,2); sn=s.sqrt(3)/2
Us=s.simplify((Ap+Cp)/(2*c)); Vs=s.simplify((Ap-Cp)/(2*sn))
assert s.simplify(Us*Us)==I and s.simplify(Vs*Vs)==I
assert s.simplify(Us*Vs+Vs*Us)==s.zeros(2)
d0=(c+sn-1)/2; p=s.simplify(c-d0); q=s.simplify(sn-d0)
G={(a,b):s.simplify((p*(I+a*Us)/2) if a==b else (q*(I+a*Vs)/2)) for a,b in it.product((-1,1),repeat=2)}
assert s.simplify(sum(G.values(),s.zeros(2)))==I
for E in G.values():
    assert s.simplify(E.det())==0 and s.trace(E).is_positive; inc('exact_joint_record_psd')
Ahat=s.simplify(sum((G[1,b] for b in (-1,1)),s.zeros(2))); Chat=s.simplify(sum((G[a,1] for a in (-1,1)),s.zeros(2)))
eta=(s.sqrt(3)-1)/(4*s.sqrt(2))
for E,T in [(Ahat,A),(Chat,C)]:
    assert s.simplify((E-T)**2-eta**2*I)==s.zeros(2);inc('exact_record_error')
assert (eta-s.Rational(1,64)).is_positive
out={'status':'PASS','seed':271126,'counts':counts,'register_spectra':minima,'optimal_overlapping_swap_record_error':str(eta),'optimal_error_decimal':float(eta),'scope':'Finite exact arithmetic checks and illustrative numerical spectra only. General quantum PCP NOT CLOSED.'}
Path(__file__).with_name('REGISTER_FINITE_CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
