"""Verify exact primal/dual recovery certificate from Deepnote candidates.
No local optimization. All certificate arithmetic uses fractions.Fraction.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data'
raw=json.loads((D/'r04_deepnote_sdp.json').read_text(),parse_float=Q)
Z=Q(0); O=Q(1)
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Z)
def matmul(a,b):return [[dot(row,col) for col in zip(*b)] for row in a]
def transpose(a):return list(map(list,zip(*a)))
def trace(a):return sum((a[i][i] for i in range(len(a))),Z)
def flatten(a):return sum(a,[])
def inner(a,b):return sum((a[i][j]*b[j][i] for i in range(len(a)) for j in range(len(a))),Z)
def eye(n):return [[Q(i==j) for j in range(n)] for i in range(n)]
def det(a):
    if not a:return O
    return sum(((-1)**j*a[0][j]*det([[row[k] for k in range(len(a)) if k!=j] for row in a[1:]]) for j in range(len(a))),Z)
def minors(a):return [det([row[:k] for row in a[:k]]) for k in range(1,len(a)+1)]
def rnd(q,den=10**9):return Q(round(q*den),den)
K0=[[[O,Z],[Z,Q(4,5)]],[[Z,Q(3,5)],[Z,Z]]]
R=[[Q(3,5),Q(-4,5)],[Q(4,5),Q(3,5)]]
K1=[matmul(R,k) for k in [[[O,Z],[Z,Q(3,5)]],[[Z,Q(4,5)],[Z,Z]]]]
for Ks in (K0,K1):
    assert [[sum(matmul(transpose(k),k)[i][j] for k in Ks) for j in range(2)] for i in range(2)]==eye(2)
C=[[[sum((flatten(k)[i]*flatten(k)[j] for k in Ks),Z)/4 for j in range(4)] for i in range(4)] for Ks in (K0,K1)]
J=[[rnd(x) for x in row] for row in raw['J']]
assert J==transpose(J)
# Exact partial-trace repair, then mix a small depolarizing Choi matrix.
J[1][1]=1-J[0][0];J[3][3]=1-J[2][2];J[1][3]=J[3][1]=-J[0][2]
eps=Q(1,10**7)
J=[[(1-eps)*J[i][j]+eps*Q(i==j,2) for j in range(4)] for i in range(4)]
assert [[sum(J[2*i+k][2*j+k] for k in range(2)) for j in range(2)] for i in range(2)]==eye(2)
mp=minors(J); assert min(mp)>0
lam=rnd(raw['lambda']); assert 0<=lam<=1
shift=Q(1,10**8)
Y=[[rnd(x)+shift*Q(i==j) for j,x in enumerate(row)] for i,row in enumerate(raw['Y'])]
S=[[Y[i//2][j//2]*Q(i%2==j%2)-lam*C[0][i][j]-(1-lam)*C[1][i][j] for j in range(4)] for i in range(4)]
md=minors(S); assert min(md)>0
v=[inner(c,J) for c in C];lo=min(v);hi=trace(Y);gap=hi-lo;assert 0<=gap<Q(1,10**6)
result={'primal_feasible':True,'dual_feasible':True,'J':[[str(x) for x in row] for row in J],'Y':[[str(x) for x in row] for row in Y],'lambda':str(lam),'primal_leading_minors':[str(x) for x in mp],'dual_leading_minors':[str(x) for x in md],'scenario_values_exact':[str(x) for x in v],'lower_exact':str(lo),'upper_exact':str(hi),'gap_exact':str(gap),'lower_decimal':float(lo),'upper_decimal':float(hi),'gap_decimal':float(gap),'primal_mixing':str(eps),'dual_shift':str(shift)}
(D/'r04_sdp_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
