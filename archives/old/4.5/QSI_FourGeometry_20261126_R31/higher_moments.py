"""Exact third/fourth moment extension of the L=2 ring model."""
import json,csv
from fractions import Fraction
from pathlib import Path
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from collections import Counter
from qsi_core import Diamond
from exact_integer_moments import MOMENTA,AXES,IPOW,qform
P=Path(__file__).resolve().parent
D=Diamond(2); states=D.ice_enumerate(); graph=D.ring_graph(states)
rows=[i for i,nb in enumerate(graph) for j in nb]
cols=[j for i,nb in enumerate(graph) for j in nb]
_,labs=connected_components(csr_matrix(([1]*len(rows),(rows,cols)),shape=(len(states),)*2),directed=False)
largest=max(Counter(labs),key=Counter(labs).get)
ids=[i for i,l in enumerate(labs) if l==largest];lookup={v:i for i,v in enumerate(ids)}
nb=[[lookup[j] for j in graph[i]] for i in ids]
assert len(ids)==384 and all(len(x)==8 for x in nb)
def lap(v):return [tuple(8*v[i][k]-sum(v[j][k] for j in nb[i]) for k in range(6)) for i in range(384)]
def bilinear(a,b,n):
 n2=sum(t*t for t in n)
 return n2*sum(x*y for x,y in zip(a,b))-sum(n[i]*a[2*i] for i in range(3))*sum(n[i]*b[2*i] for i in range(3))-sum(n[i]*a[2*i+1] for i in range(3))*sum(n[i]*b[2*i+1] for i in range(3))
res=[]
for h in MOMENTA:
 n=(-h[0]+h[1]+h[2],h[0]-h[1]+h[2],h[0]+h[1]-h[2]);n2=sum(x*x for x in n)
 mv=[]
 for idx in ids:
  s=states[idx];z=[0]*6
  for eid,(u,v,r,a,b) in enumerate(D.edges):
   spin=1 if (s>>eid)&1 else -1
   phase=IPOW[(h[a-1] if a else 0)%4]
   sign=spin*(-1 if sum(h[k]*r[k] for k in range(3))%2 else 1)
   for j in range(3):
    z[2*j]+=sign*phase[0]*AXES[a][j];z[2*j+1]+=sign*phase[1]*AXES[a][j]
  mv.append(tuple(z))
 v1=lap(mv);v2=lap(v1)
 den=384*12*32*n2
 m3=Fraction(sum(bilinear(a,b,n) for a,b in zip(v1,v2)),den)
 m4=Fraction(sum(qform(v,n) for v in v2),den)
 assert m3>=0 and m4>=0
 res.append({'h':h,'m3_over_g3':str(m3),'m4_over_g4':str(m4)})
print(json.dumps(res,indent=2))
(P/'data'/'higher_moments.json').write_text(json.dumps(res,indent=2))
with (P/'data'/'higher_moments.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['h','m3/g^3','m4/g^4']);w.writerows([[''.join(map(str,x['h'])),x['m3_over_g3'],x['m4_over_g4']] for x in res])
