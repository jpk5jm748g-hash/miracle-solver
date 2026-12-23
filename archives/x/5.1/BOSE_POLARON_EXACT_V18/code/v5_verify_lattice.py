#!/usr/bin/env python3
"""Independent saved-trial verifier, no floating point or SciPy dependency."""
from itertools import combinations_with_replacement,product
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import json
p=Path(__file__).resolve().parents[1]/'verification/v5'
rows=json.loads((p/'large_lattice.json').read_text())
pos=list(product(range(3),repeat=3)); ix={p:i for i,p in enumerate(pos)}
shift=[[ix[tuple((x[b]+(d if b==a else 0))%3 for b in range(3))] for x in pos] for a in range(3) for d in (-1,1)]
w=[64//4**sum(x!=0 for x in t) for t in pos]
for row in rows:
 n=row['N'];states=list(combinations_with_replacement(range(27),n));indices={t:i for i,t in enumerate(states)};K=len(states);assert K==row['orbit_dimension']
 vecs=[[int(s) for s in (p/f'trial_N{n}_g{g}.txt').read_text().split()] for g in (0,36)]
 assert all(len(v)==K and min(v)>0 for v in vecs)
 low=[None,None];hi=[None,None]
 for i,t in enumerate(states):
  ns=[]
  for mp in shift:
   ns.append(indices[tuple(sorted(mp[x] for x in t))])
   for a in range(n): ns.append(indices[tuple(sorted(t[:a]+(mp[t[a]],)+t[a+1:]))])
  d=36*(n+1)+18*sum(k*(k-1)//2 for k in Counter(t).values());d2=d+sum(w[x] for x in t)
  for j,(v,dd) in enumerate(zip(vecs,(d,d2))):
   r=F(dd*v[i]-6*sum(v[k] for k in ns),6*v[i]);low[j]=r if low[j] is None else min(r,low[j]);hi[j]=r if hi[j] is None else max(r,hi[j])
 a=low[1]-hi[0];b=hi[1]-low[0];assert [a,b]==list(map(F,row['exact_shift']));assert F(row['shift'][0])<=a<=b<=F(row['shift'][1]);print(f'N={n}, {K} rows: exact saved-vector energy shift PASS')
