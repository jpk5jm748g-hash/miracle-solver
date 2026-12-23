"""Verify stored R04 exact witnesses without NumPy, SciPy or any optimizer."""
from fractions import Fraction as Q
from pathlib import Path
import json
r=json.loads((Path(__file__).resolve().parent/'results_r04.json').read_text())['exact_qutrit']
d=9; pairs=[(j,i) for j in range(d) for i in range(d)]; p=[Q([4,2,1][i//3]*[16,4,1][i%3],147) for i in range(d)]
w=[3*(i//3-j//3)+(i%3-j%3) for j,i in pairs]; sigma=[j//3-i//3+2*(j%3-i%3) for j,i in pairs]
work=[p[i]*a for (j,i),a in zip(pairs,w)]; m=[p[i]*a*a for (j,i),a in zip(pairs,w)]; s=[p[i]*a for (j,i),a in zip(pairs,sigma)]
A=[[Q(j==k) for j,i in pairs] for k in range(d)]+[[Q(i==k) for j,i in pairs] for k in range(d-1)]+[work]; mu=Q(1,7); h=[Q(1)]*17+[mu]
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def check(c,cert,cap=None):
    x=list(map(Q,cert['x']));y=list(map(Q,cert['dual_y']));z=Q(cert['dual_z']);assert len(x)==81 and len(y)==18 and min(x)>=0 and z<=0
    assert all(dot(a,x)==b for a,b in zip(A,h))
    if cap is None:assert z==0
    else:assert dot(m,x)<=cap+mu*mu
    assert all(c[k]>=sum(A[l][k]*y[l] for l in range(18))+z*m[k] for k in range(81))
    val=dot(c,x); assert val==dot(h,y)+(0 if cap is None else z*(cap+mu*mu))==Q(cert['objective'])
    assert dot(work,x)==Q(cert['mean']) and dot(m,x)-mu*mu==Q(cert['variance']) and dot(s,x)==Q(cert['sigma_over_ln2'])
    return x,val
bp=list(map(Q,r['breakpoints'])); vals=[Q(3,7),Q(19,56),Q(3,14),Q(29,266),Q(1,14)]
for cap,expected,cert in zip(bp,vals,r['endpoints']):
    x,val=check(s,cert,cap);assert val==expected
    rec=[Q(0)]*81; mass=Q(0)
    for a in cert['mixture']:
        wt=Q(a['weight']);perm=a['perm_input_to_output'];assert wt>=0 and sorted(perm)==list(range(9));mass+=wt
        for i,j in enumerate(perm):rec[j*9+i]+=wt
    assert rec==x and mass==1
for k,line in enumerate(r['segments']):
    lo,hi=map(Q,line['interval']);assert (lo,hi)==(bp[k],bp[k+1]);cap=(lo+hi)/2
    cert=line['dual_witness'];_,val=check(s,cert,cap);a,b=Q(line['slope']),Q(line['intercept']);assert a==Q(cert['dual_z']) and val==a*cap+b and a*lo+b==vals[k] and a*hi+b==vals[k+1]
assert check(m,r['minvar_witness'])[1]-mu*mu==bp[0]
assert check(s,r['unconstrained_entropy_witness'])[1]==vals[-1]
# Exact 2x2 norm-angle representative: cos(alpha)=3/5, sin(alpha)=4/5.
U=[[Q(3,5),-Q(4,5)],[Q(4,5),Q(3,5)]];assert all(sum(U[k][i]*U[k][j] for k in range(2))==Q(i==j) for i in range(2) for j in range(2));assert all((U[i][j]+U[j][i])/2==Q(3,5)*(i==j) for i in range(2) for j in range(2));assert U[1][0]**2==Q(16,25)
print('PASS: 11 exact rational primal-dual certificates, 5 exact permutation decompositions, 1 exact algebraic two-level action witness. No optimizer imported.')
