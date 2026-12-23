#!/usr/bin/env python3
"""Occupation-orbit certificate. Floating eigensolver only proposes integer trials.
Each row checked with exact Python integers and Fraction.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from itertools import combinations_with_replacement, product
from collections import Counter
from fractions import Fraction as F
from math import factorial,prod
import json,sys
from pathlib import Path
out=Path(__file__).resolve().parents[1]/'verification/v5'
pos=list(product(range(3),repeat=3)); ix={p:i for i,p in enumerate(pos)}
sh=[]
for a in range(3):
 for d in (-1,1):
  sh.append([ix[tuple((p[b]+(d if b==a else 0))%3 for b in range(3))] for p in pos])
w=[64//4**sum(x!=0 for x in p) for p in pos]
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def dec(x):return f'{float(x):.10f}'
def solve(N):
 states=list(combinations_with_replacement(range(27),N)); index={s:i for i,s in enumerate(states)}; K=len(states)
 rows=[];cols=[];co=[]; dg=[]; dv=[]; mult=[]; neigh=[]
 for i,s in enumerate(states):
  c=Counter(s); m=factorial(N)//prod(factorial(z) for z in c.values());mult.append(m)
  dg.append(36*(N+1)+18*sum(z*(z-1)//2 for z in c.values()));dv.append(sum(w[j] for j in s))
  r=Counter()
  for mp in sh:
   for j in range(N):
    t=tuple(sorted(s[:j]+(mp[s[j]],)+s[j+1:]));r[index[t]]+=1
   t=tuple(sorted(mp[k] for k in s));r[index[t]]+=1
  assert sum(r.values())==6*(N+1)
  neigh.append(r)
  for j,k in r.items():rows.append(i);cols.append(j);co.append(-k)
 rows=np.array(rows);cols=np.array(cols);co=np.array(co);mult=np.array(mult);dg=np.array(dg);dv=np.array(dv)
 vals=co*np.sqrt(mult[rows]/mult[cols]); ii=np.arange(K)
 res=[]
 for g in (0,36):
  d=dg+(dv if g else 0)
  H=coo_matrix((np.r_[vals,d/6],(np.r_[rows,ii],np.r_[cols,ii])),shape=(K,K)).tocsr()
  diff=H-H.T;assert not diff.nnz or max(abs(diff.data))<1e-12
  E,v=eigsh(H,k=1,which='SA',tol=2e-13);v=abs(v[:,0])/np.sqrt(mult);v=v/max(v)
  v=[int(round(x*10**18)) for x in v];assert min(v)>0
  # Full quotient operator applied in exact arithmetic; all rows certified.
  ratios=[F(int(d[i])*v[i]-6*sum(k*v[j] for j,k in r.items()),6*v[i]) for i,r in enumerate(neigh)]
  a,b=min(ratios),max(ratios);res.append((a,b))
  (out/f'trial_N{N}_g{g}.txt').write_text('\n'.join(map(str,v))+'\n')
  print('N',N,'g',g,'orbit dim',K,'lower',float(a),'upper',float(b),'eigsh',E[0],flush=True)
 a=res[1][0]-res[0][1];b=res[1][1]-res[0][0];D=10**10
 def bracket(p):return [str(F(floor(p[0]*D),D)),str(F(ceil(p[1]*D),D))]
 return {'N':N,'orbit_dimension':K,'E0':bracket(res[0]),'Eg':bracket(res[1]),'shift':bracket((a,b)),'shift_decimal':[dec(F(floor(a*D),D)),dec(F(ceil(b*D),D))],'exact_shift':[str(a),str(b)]}
if __name__=='__main__':
 results=[solve(n) for n in (3,4)];(out/'large_lattice.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
