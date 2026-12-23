"""Independent integer/rational checks, no floating-point eigenvalue assumptions."""
import json, math
from itertools import product
from fractions import Fraction as Q
sites=list(product(range(2),repeat=3)); ix={x:i for i,x in enumerate(sites)}
bonds=sorted({tuple(sorted((i,ix[tuple((x[k]+(k==a))%2 for k in range(3))]))) for i,x in enumerate(sites) for a in range(3)})
N=len(sites); d=2**N; mask=d-1
A=[[0]*d for _ in range(d)]
for z in range(d):
    A[z][z]=7*sum(1-2*((z>>i)&1) for i in range(N))
    for i,j in bonds: A[z^(1<<i)^(1<<j)][z]+=3
# R|z> = sign(z)|~z>; R is a signed permutation, R^2=I.
sub=[i for i,x in enumerate(sites) if sum(x)%2==0]
sign=[(-1)**sum((z>>i)&1 for i in sub) for z in range(d)]
res=max(abs(sign[z]*sign[w]*A[z^mask][w^mask]+A[z][w]) for z in range(d) for w in range(d))
assert res==0 and all(sign[z]*sign[z^mask]==1 for z in range(d))
assert all(A[i][j]==A[j][i] for i in range(d) for j in range(d))
rowbound=max(sum(abs(v) for v in row) for row in A)
assert rowbound==92
tr2=sum(A[i][j]**2 for i in range(d) for j in range(d))
assert Q(tr2,100*d)==5
# Exact rational collision bookkeeping.
a,b,alpha=Q(4,5),Q(1,5),Q(37,100); q=alpha*(a-b)
assert a-q+b+q==a+b and q==Q(111,500)
# Finite spin-shell ratio check and exact Stirling-free counting.
counts=[math.comb(20,k) for k in range(21)]
assert sum(counts)==2**20 and Q(counts[16],counts[15])==Q(5,16)
print(json.dumps({'integer_anticommutation_residual':res,'dimension':d,'operator_norm_upper_bound':str(Q(rowbound,10)),'infinite_temperature_variance':str(Q(tr2,100*d)),'exact_collision_transfer':str(q),'shell_ratio_16_to_15':str(Q(counts[16],counts[15]))},indent=2))
