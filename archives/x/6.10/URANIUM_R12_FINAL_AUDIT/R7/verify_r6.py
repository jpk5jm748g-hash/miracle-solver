#!/usr/bin/env python3
"""Exact arithmetic regression for abstract heat operators, not material models."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json

# Rank truncation: eigenvalues of synthetic heat multiplier at t=log(2).
lam=(0,1,1,3,4,4)
s=tuple(Q(1,2**j) for j in lam)
checks=0
for r in range(len(s)):
    omitted=[max(s[i] for i in range(len(s)) if i not in keep)
             for keep in combinations(range(len(s)),r)]
    assert min(omitted)==s[r]
    checks+=len(omitted)
for eta in sorted(set(s+(Q(1,3),Q(1,5),Q(1,32)))):
    count=sum(v>eta for v in s)
    assert count==next(r for r in range(len(s)+1)
                       if (s[r] if r<len(s) else 0)<=eta)
# Finite-time ambiguity at k*log(2); all arithmetic exact.
p=(Q(1,15),Q(0),Q(14,15),Q(0))
q=(Q(0),Q(7,15),Q(0),Q(8,15))
assert sum(p)==sum(q)==1 and all(a>=0 and b>=0 and a*b==0 for a,b in zip(p,q))
def moment(w,k): return sum(a*Q(1,2**(j*k)) for j,a in enumerate(w))
mp=[moment(p,k) for k in range(4)]
mq=[moment(q,k) for k in range(4)]
assert mp[:3]==mq[:3]==[1,Q(3,10),Q(1,8)] and mp[3]!=mq[3]
# Gram checks: permuting eigenvectors leaves each scalar inner product unchanged.
lam1=(0,1,3); u=(Q(1,3),Q(2,3),Q(2,3)); perm=(2,0,1)
assert sum(a*a for a in u)==1
lam2=tuple(lam1[i] for i in perm); v=tuple(u[i] for i in perm)
def evol(lam,w,k): return tuple(a*Q(1,2**(j*k)) for j,a in zip(lam,w))
def inner(a,b): return sum(x*y for x,y in zip(a,b))
for a in range(6):
    for b in range(6):
        assert inner(evol(lam1,u,a),evol(lam1,u,b))==inner(evol(lam2,v,a),evol(lam2,v,b))
# C^2 and coefficient of defect at every t, using an algebraic eigenvalue family.
family=[]
for n in (2,4,16,64,256,1024):
    w=Q(1,n*n); c2=n**4*w*(1-w); coeff=w*(1-w)
    assert c2==n*n-1 and 0<coeff<w
    family.append({'N':n,'coupling_squared':str(c2),'defect_uniform_bound':str(w)})
assert all(int(b['coupling_squared'])>int(a['coupling_squared']) for a,b in zip(family,family[1:]))
result={'scope':'Dimensionless abstract diagonal operators and probability measures; no material data',
        'rank_subsets_checked':checks,'positive_measure_moments':[str(a) for a in mp],
        'negative_measure_moments':[str(a) for a in mq], 'gram_entries_checked':36,
        'coupling_counterexamples':family,'all_assertions':'PASS'}
Path(__file__).with_name('verification_r6.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
