#!/usr/bin/env python3
"""Independent exact-rational certificate replay; Python standard library only."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json
certs=json.loads((Path(__file__).resolve().parents[1]/'data/v4_rational_certificates.json').read_text())
maxgap=Q(0)
for key,c in certs.items():
    eta,mu,lam=map(Q,(c['eta'],c['budget'],c['lambda'])); p=list(map(Q,c['p'])); a=list(map(Q,c['a'])); N=len(p)-1
    assert len(a)==N+1 and 0<eta<1 and sum(p)==1 and min(p)>=0 and lam>=0
    assert sum(n*p[n] for n in range(N+1))<=mu
    B=[[Q(comb(n,k))*(1-eta)**k*eta**(n-k) if k<=n else Q(0) for n in range(N+1)] for k in range(N+1)]
    P=[sum(B[k][n]*p[n] for n in range(N+1)) for k in range(N+1)]
    v=[sum(n*B[k][n]*p[n] for n in range(N+1)) for k in range(N+1)]
    assert sum(P)==1
    L=4*(sum(n*n*p[n] for n in range(N+1))-sum(vv*vv/pp for vv,pp in zip(v,P) if pp))
    U=4*(lam*mu+max(sum(B[k][n]*(n-a[k])**2 for k in range(n+1))-lam*n for n in range(N+1)))
    assert L==Q(c['lower_exact']) and U==Q(c['upper_exact']) and 0<L<=U
    gap=(U-L)/L; maxgap=max(maxgap,gap)
    assert gap<Q(4,10**7)
    print(key, 'verified', 'relative gap', float(gap))
print('All',len(certs),'certificates verified; maximum relative gap',float(maxgap))
