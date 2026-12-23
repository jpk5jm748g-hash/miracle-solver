#!/usr/bin/env python3
"""Exact half-line strong-zero-mode truncations, independent local Pauli algebra."""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def comm(a,b):
    phase=0;t=[]
    for u,v in zip(a,b):
        if not u or not v:t.append(u or v)
        elif u==v:t.append(0)
        else:t.append(6-u-v);phase+=1 if (u,v) in ((1,2),(2,3),(3,1)) else -1
    return (tuple(t),0 if phase%2==0 else (-2 if phase%4==1 else 2))

def check(N,r):
    # N+1 sites with the rightmost site as a buffer; no artificial left bond.
    M=N+1;terms=[]
    for j in range(M):
        w=[0]*M;w[j]=1;terms.append((tuple(w),r))
        if j+1<M:
            w=[0]*M;w[j:j+2]=[3,3];terms.append((tuple(w),F(1)))
    a=lambda n: (1,)*(n-1)+(3,)+(0,)*(M-n)
    b=lambda n: (1,)*(n-1)+(2,)+(0,)*(M-n)
    R=defaultdict(F)
    for n in range(1,N+1):
        for h,c in terms:
            t,k=comm(h,a(n));R[t]+=c*k*r**(n-1)
    R={s:c for s,c in R.items() if c}
    assert R=={b(N):2*r**N}
    norm2=sum(r**(2*j) for j in range(N))
    assert norm2==(1-r**(2*N))/(1-r*r)
    return {'N':N,'h_over_J':str(r),'residual_norm_squared':str(4*r**(2*N)),'trial_norm_squared':str(norm2),'edge_atom_lower_infinite':str(1-r*r)}
rows=[check(N,r) for N in range(1,13) for r in (F(1,3),F(1,2),F(3,4))]
(ROOT/'edge_r8.json').write_text(json.dumps({'status':'PASS','checks':rows},indent=2)+'\n')
print('PASS',len(rows),'exact half-line commutator checks')
